import csv
import gzip
import shutil
import sys
import tempfile
import unittest
import zlib
from pathlib import Path
from unittest.mock import patch

from IsoPrep import runner
from IsoPrep.bin.barcode_correction import EvidenceCorrection
from IsoPrep.bin.barcode_layout import BarcodeLayout, TAG1, TAG2, TAG3
from IsoPrep.bin.barcode_support import build_support, SupportLookup


PARTNER = 'AACACTCTCC'
H2 = 'CTTCGACCAA'
INDEL = 'CTTCACGTTA'
RAW = 'CTTCGACTTA'
UNIQUE = 'GAGAGGACTG'
WORDS = {PARTNER, H2, INDEL, 'CATAGGACTG', 'CACGTACCAA', 'CACTTAGCTA',
         'ATAGCAGGTA', 'ATACCACCTA', 'ATATCACGAA'}
UMIS = ('AGAGAGAGAA', 'CGCGCGCGCA', 'GAGAGAGAGA', 'CACACACACA')


def sequence(first, second, umi=UMIS[0], suffix='TTTTTTTTTTG'):
    return 'CGACATGG' + TAG1 + first + TAG2 + second + TAG3 + umi + suffix


def fastq(folder, source, rows):
    path = folder / (source + '.fq.gz')
    with gzip.open(path, 'wt') as f:
        for rid, raw, umi in rows:
            seq = sequence(raw, PARTNER, umi)
            f.write(f'@{rid}\n{seq}\n+\n{"I"*len(seq)}\n')
    return source, path


class CorrectionTests(unittest.TestCase):
    def outcome(self, raw, support=None, reverse=False, valid=None, strict=False, resolve=False, **options):
        def pair(word):
            return PARTNER + word if reverse else word + PARTNER

        calls = {pair(w): n for w, n in (support or {}).items()}
        seq = sequence(pair(raw)[:10], pair(raw)[10:], **options)
        caller = BarcodeLayout(WORDS, valid_pairs=valid)
        native = caller.call(seq)
        policy = EvidenceCorrection(caller, lambda cb, group: calls.get(cb, 0), strict, resolve)
        return native, policy.apply(seq, native, 1)

    def test_sole_substitution_in_either_half(self):
        for reverse in (False, True):
            native, out = self.outcome(UNIQUE, reverse=reverse)
            self.assertEqual(native.status, 'NO_MATCH')
            self.assertEqual(out.rule, 'SUB2_UNIQUE')
            self.assertEqual(out.cb2 if reverse else out.cb1, 'CATAGGACTG')
            self.assertEqual(out.umi, UMIS[0])
            self.assertIsNotNone(out.insert_start)
            _, broken = self.outcome(UNIQUE, reverse=reverse, suffix='TTATTTTTTTTG')
            self.assertEqual(broken.tail_class, 'ONE_BREAK')
            self.assertGreater(broken.alternate_insert_start, broken.insert_start)

    def test_indel_rival_and_substitution_tie(self):
        for reverse in (False, True):
            _, ok = self.outcome(RAW, {H2: 2}, reverse=reverse)
            self.assertEqual(ok.rule, 'SUB2_UMI_SUPPORTED')
            for support in ({}, {H2: 1}, {INDEL: 2}, {H2: 2, INDEL: 1}):
                orig, out = self.outcome(RAW, support, reverse=reverse)
                self.assertEqual(out, orig)
        for valid in (None, {'CACGTACCAA' + PARTNER}):
            orig, out = self.outcome('CACGTAACTA', {'CACGTACCAA': 2}, valid=valid)
            self.assertEqual(out, orig)
        orig, out = self.outcome(RAW, {H2: 2}, valid={H2 + PARTNER})
        self.assertEqual(out, orig)

    def test_h1_conflict(self):
        orig, kept = self.outcome('ATAGCACGTA', {'ATAGCAGGTA': 2})
        self.assertEqual(kept, orig)
        self.assertEqual(kept.cb1, 'ATAGCAGGTA')
        _, out = self.outcome('ATAGCACGTA', {'ATACCACCTA': 1})
        self.assertEqual(out.status, 'H1_CONFLICT')
        self.assertEqual((out.cb1, out.cb2, out.umi, out.insert_start), (None,)*4)

    def test_multi_h2_uses_exclusive_full_pair_evidence(self):
        a, b = 'CACGTACCAA', 'CACTTAGCTA'
        for reverse in (False, True):
            for word in (a, b):
                _, out = self.outcome('CACGTAACTA', {word: 2}, reverse=reverse, resolve=True)
                self.assertEqual(out.rule, 'SUB2_MULTI_SUPPORTED')
                self.assertEqual(out.cb2 if reverse else out.cb1, word)
            for counts in ({}, {a: 1}, {a: 2, b: 1}, {a: 2, b: 2}):
                before, after = self.outcome('CACGTAACTA', counts, reverse=reverse, resolve=True)
                self.assertEqual(after, before)
        for config in ({'valid': {a+PARTNER}}, {'strict':True,'umi':'ACGACGACGT'},
                       {'suffix':'TTTTTTTTTT'}, {'suffix':'CCCCCCCCCCCC'}):
            before, after = self.outcome('CACGTAACTA', {a:2}, resolve=True, **config)
            self.assertEqual(after, before)
        _, out = self.outcome('CACGTAACTA', {a:2}, resolve=True, suffix='TTATTTTTTTTG')
        self.assertEqual(out.tail_class, 'ONE_BREAK')
        self.assertGreater(out.alternate_insert_start,out.insert_start)

    def test_supported_indel_also_vetoes_a_multi_h2_winner(self):
        # The first two 10-mers are H2. The third is a deletion plus an insertion.
        raw = 'CTTCGACTTA'
        second_h2 = 'ATTCGACTTG'
        caller = BarcodeLayout({PARTNER, H2, second_h2, INDEL})
        seq = sequence(raw, PARTNER)
        base = caller.call(seq)
        counts = {H2+PARTNER:2}
        policy = EvidenceCorrection(caller,lambda pair,group: counts.get(pair,0),resolve_supported_ties=True)
        options,h2 = policy.edit_options(raw)
        self.assertEqual(set(h2),{H2,second_h2})
        self.assertIn(INDEL,options)
        self.assertEqual(policy.apply(seq,base,0).cb1,H2)
        counts[INDEL+PARTNER]=1
        self.assertEqual(policy.apply(seq,base,0),base)

    def test_layout_guards(self):
        for options in ({'strict': True, 'umi': 'ACGACGACGT'}, {'suffix': 'CCCCCCCCCCC'},
                        {'suffix': 'TTTTTTTTTT'}, {'valid': {PARTNER+PARTNER}}):
            orig, out = self.outcome(UNIQUE, **options)
            self.assertEqual(out, orig)


class SupportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.db = self.work / 'support.sqlite'

    def count(self, source, header='target'):
        lookup = SupportLookup(self.db, source)
        try:
            return lookup.count(H2 + PARTNER, lookup.group(header))
        finally:
            lookup.close()

    def test_outside_distinct_across_fastqs_and_atomic_rebuild(self):
        a = fastq(self.work, 'a', [('a1', H2, UMIS[0]), ('a2', H2, UMIS[1])])
        b = fastq(self.work, 'b', [('b1', H2, UMIS[2])])
        c = fastq(self.work, 'c', [('c1', H2, UMIS[2])])
        build_support([a,b,c], WORDS, None, self.db)
        self.assertEqual([self.count('a'), self.count('b')], [1,2])
        c = fastq(self.work, 'c', [('c1', H2, UMIS[2]), ('c2', H2, UMIS[3])])
        build_support([a,b,c], WORDS, None, self.db)
        self.assertEqual(self.count('a'), 2)
        c = fastq(self.work, 'c', [('b1 duplicate', RAW, UMIS[0])])
        with self.assertRaisesRegex(ValueError, 'Duplicate read ID'):
            build_support([a,b,c], WORDS, None, self.db)
        self.assertEqual(self.count('a'), 2)
        build_support([a,b,fastq(self.work, 'c', [])], WORDS, None, self.db)
        self.assertEqual(self.count('a'), 1)

    def test_opposite_crc_group(self):
        ids = [[], []]
        for i in range(20):
            rid = 'seed' + str(i)
            ids[zlib.crc32(rid.encode()) & 1].append(rid)
        a = fastq(self.work, 'a', [(ids[0][0], H2, UMIS[0]), (ids[0][1], H2, UMIS[0]),
                                   (ids[1][0], H2, UMIS[2]), (ids[1][1], H2, UMIS[3])])
        build_support([a], WORDS, None, self.db)
        self.assertEqual(self.count('a', ids[0][2] + ' comment'), 2)
        self.assertEqual(self.count('a', ids[1][2]), 1)

    def test_seed_decompression_fallback_and_concatenated_members(self):
        source, path = fastq(self.work, 'compressed sample', [('r1', H2, UMIS[0])])
        _, extra = fastq(self.work, 'part2', [('r2', H2, UMIS[1])])
        first, second = path.read_bytes(), extra.read_bytes()
        path.write_bytes(first + second)
        inputs = [(source, path)]
        build_support(inputs, WORDS, None, self.db)
        expected = self.db.read_bytes()
        with patch('IsoPrep.bin.barcode_support.shutil.which', return_value=None):
            build_support(inputs, WORDS, None, self.db, threads=2)
        self.assertEqual(self.db.read_bytes(), expected)
        if shutil.which('pigz'):
            build_support(inputs, WORDS, None, self.db, threads=2)
            self.assertEqual(self.db.read_bytes(), expected)
            path.write_bytes(first + bytes(16) + second + bytes(16))
            build_support(inputs, WORDS, None, self.db, threads=2)
            self.assertEqual(self.db.read_bytes(), expected)
            path.write_bytes(first + second[:-4])
            with self.assertRaises((OSError, EOFError, ValueError)):
                build_support(inputs, WORDS, None, self.db, threads=2)
            self.assertEqual(self.db.read_bytes(), expected)
            path.write_bytes(b'')
            build_support(inputs, WORDS, None, self.db, threads=2)
            self.assertEqual(self.count(source), 0)

    def test_cli_uses_sample_wide_support_before_alignment(self):
        a = fastq(self.work, 'a', [('rescue', RAW, UMIS[0]), ('tied', 'CACGTAACTA', UMIS[0])])[1]
        winner = 'CACGTACCAA'
        b = fastq(self.work, 'b', [('s0', H2, UMIS[0]), ('s1', H2, UMIS[1]),
                                   ('s2', winner, UMIS[0]), ('s3', winner, UMIS[1])])[1]
        wl = self.work / 'words'
        wl.write_text('\n'.join(sorted(WORDS)) + '\n')
        emitted = {}

        def orient(fq, folder, *args):
            p = folder / '01.barcode' / 'model.read1_model_trim.fq.gz'
            p.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(fq, p)
            return p

        def align(files, ref, folder, *args, output):
            self.assertEqual([fq.parent.parent.name for fq in files], ['a', 'b'])
            for fq in files:
                with gzip.open(fq, 'rt') as stream:
                    emitted[fq.parent.parent.name] = [r.rstrip() for r in list(stream)[::4]]
            output.touch()
            return output

        for sample, flag in [('default', []), ('supported', ['--supported-correction']),
                             ('resolved', ['--resolve-supported-ties'])]:
            argv = ['isoprep', '--fastqs', str(a), str(b), '--sample', sample, '--ref', str(wl),
                    '--whitelist', str(wl), '--workdir', str(self.work), '--threads', '1'] + flag
            with patch.object(sys, 'argv', argv), patch.object(runner.stages, 'cutadapt_stage', side_effect=orient), \
                    patch.object(runner.stages, 'align_reads', side_effect=align), patch.object(runner, 'run_cmd'), \
                    patch.object(runner, 'count_bam_reads', return_value=0):
                runner.main()
            with (self.work / sample / '01.data' / (sample + '.qc.tsv')).open() as f:
                qc = next(csv.DictReader(f, delimiter='\t'))
            expected = ['@rescue|||CB:Z:' + H2 + PARTNER + '|||UR:Z:' + UMIS[0]] if flag else []
            if sample == 'resolved':
                expected.append('@tied|||CB:Z:' + winner + PARTNER + '|||UR:Z:' + UMIS[0])
                report = self.work / sample / '01.data' / (sample + '.layout.qc.tsv')
                self.assertIn('RULE_SUB2_MULTI_SUPPORTED\t1\n', report.read_text())
            self.assertEqual(emitted['a'], expected)
            self.assertEqual(qc['cdna_emitted_reads'], str(4 + len(expected)))
            self.assertEqual(qc['cb_assigned_reads'], str(4 + len(expected)))
