import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
import zlib

from IsoPrep.bin.barcode_layout import BarcodeLayout, TAG1, TAG2, TAG3
from IsoPrep.bin.rescue_evidence import FIELDS, TIE_FIELDS, _candidate, _edit2_words, _unique_hamming2, write_rescue_evidence
from IsoPrep.bin.scan_layout import run


LEFT = 'GATGTAGGTC'
RAW = 'ACTGTAGGTC'
RIGHT = 'CAGCGCCTTG'
UMI = 'AACCGGTTAC'


def read(left=RAW, right=RIGHT, umi=UMI, tail='TTTTTTTTTTG'):
    return TAG1 + left + TAG2 + right + TAG3 + umi + tail


class RescueTests(unittest.TestCase):
    def test_distance_two_competitors_and_anchored_boundaries(self):
        def classify(seq, extra=(), mode='one-break', pairs=None, strict=False):
            caller = BarcodeLayout((LEFT, RIGHT, *extra), valid_pairs=pairs, tail_mode=mode)
            return _candidate(seq, caller, lambda raw: _unique_hamming2(raw, caller.index), strict)

        clean = classify(read())
        self.assertEqual((clean[2], clean[3], clean[4], clean[-2]), (LEFT+RIGHT, 1, UMI, 'EXACT10'))
        self.assertEqual(classify(read(left=RIGHT, right=RAW))[2:4], (RIGHT+LEFT, 2))
        self.assertEqual(classify(read(tail='TTCTTTTTTTT'))[-2], 'ONE_BREAK')
        self.assertIsNone(classify(read(tail='TTCTTTTTTTT'), mode='exact10'))
        self.assertIsNone(classify(read(), pairs=[RIGHT+LEFT]))
        self.assertIsNone(classify(read(umi='T'*10), strict=True))
        self.assertIsNone(classify(read(tail='T'*10)))  # Empty insert
        self.assertIsNone(classify(read(umi='N'*10)))
        self.assertIsNone(classify(read(left=RAW[1:])))
        self.assertIsNone(classify(read(left=RAW, right=RAW)))
        self.assertIsNone(classify(read(), extra=['AC' + RAW[2:8] + 'AA']))  # Another Hamming-2 candidate
        self.assertIsNone(classify(read(), extra=[RAW[1:] + 'A']))  # Indel-pair competitor
        self.assertIsNone(classify(read(), extra=[RAW[:-1]+'A']))  # Closer competitor
        self.assertIsNone(classify(read(umi='', tail='') + read()))  # Two possible three-tag layouts

    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.wl = self.root / 'whitelist'
        self.wl.write_text(LEFT + '\n' + RIGHT + '\n')

    def shard(self, source, records):
        fq = self.root / (source+'.fq')
        split = self.root / (source+'.tsv')
        with fq.open('w') as f:
            for name, seq in records:
                f.write(f'@{name} description\n{seq}\n+\n' + 'I'*len(seq) + '\n')
        run(SimpleNamespace(fastq=fq, whitelist=self.wl, valid_list=None, sample='m', threads=1,
                            strict_umi=False, tail_mode='one-break', out_tsv=split, out_cdna=self.root/(source+'.cdna')))
        return source, fq, split

    def audit(self, inputs, strict_umi=False, resolve_ties=False, valid_list=None):
        path = write_rescue_evidence(inputs, self.wl, valid_list, self.root, 'm',
                                     strict_umi=strict_umi, resolve_ties=resolve_ties)
        with gzip.open(path, 'rt') as stream:
            return list(csv.DictReader(stream, delimiter='\t'))

    def test_outside_fastqs_union_distinct_seeds_and_atomic_failure(self):
        a = self.shard('A', [('one', read()), ('own', read(LEFT, umi='T'*10))])
        b = self.shard('B', [('seed1', read(LEFT)), ('same_umi', read(LEFT))])
        c = self.shard('C', [('seed2', read(LEFT, umi='A'*10)), ('second_candidate', read())])
        one, = self.audit([a,b])
        self.assertEqual((one['outside_seed_umis_capped_at_2'], one['supported']), ('1', '0'))
        rows = self.audit([a,b,c])
        self.assertEqual([(r['source'], r['corrected_half'], r['candidate_pair'],
                           r['support_basis'], r['supported']) for r in rows],
                         [('A', '1', LEFT+RIGHT, 'other_fastq', '1'), ('C', '1', LEFT+RIGHT, 'other_fastq', '1')])
        target = self.root / 'm.rescue_evidence.tsv.gz'
        before = target.read_bytes()
        with c[2].open('a') as f:
            f.write('broken\n')
        with self.assertRaises(ValueError):
            self.audit([a,b,c])
        self.assertEqual(target.read_bytes(), before)

    def test_single_fastq_opposite_half_uses_first_id_token(self):
        names = [['r'+str(i) for i in range(50) if zlib.crc32(('r'+str(i)).encode()) & 1 == half]
                 for half in (0,1)]
        sample = self.shard('A', [(names[0][0], read()), (names[1][0], read()),
                                  (names[1][1], read(LEFT)), (names[1][2], read(LEFT, umi='A'*10))])
        rows = self.audit([sample])
        self.assertEqual([(r['support_basis'], r['outside_seed_umis_capped_at_2']) for r in rows],
                         [('opposite_read_half', '2'), ('opposite_read_half', '0')])

    def test_duplicate_contributing_ids_cannot_transfer_or_inflate_support(self):
        a = self.shard('A', [('copy', read())])
        b = self.shard('B', [('copy renamed', read(LEFT)), ('other', read(LEFT, umi='A'*10))])
        with self.assertRaisesRegex(ValueError, 'Duplicate contributing read ID'):
            self.audit([a,b])
        s = self.shard('S', [('unique', read()), ('same', read(LEFT)), ('same', read(LEFT, umi='A'*10))])
        with self.assertRaisesRegex(ValueError, 'Duplicate contributing read ID'):
            self.audit([s])

    def test_only_native_exact_seeds_count_and_strict_umi_applies_to_seeds(self):
        a = self.shard('A', [('target', read())])
        b = self.shard('B', [('risk', read(LEFT, umi='T'*10)),
                             ('one_break', read(LEFT, umi='A'*10, tail='TTCTTTTTTTT')),
                             ('one_edit', read(LEFT[:-1]+'A', umi='A'*10)),
                             ('bad_umi', read(LEFT, umi='N'*10))])
        permissive, = self.audit([a,b])
        strict, = self.audit([a,b], strict_umi=True)
        self.assertEqual((permissive['outside_seed_umis_capped_at_2'], strict['outside_seed_umis_capped_at_2']),
                         ('1', '0'))

    def test_tied_pairs_need_exclusive_support_from_outside(self):
        rival, indel = RAW[:8] + 'AA', RAW[1:] + 'A'
        self.wl.write_text('\n'.join((LEFT, RIGHT, rival, indel)) + '\n')
        caller = BarcodeLayout((LEFT, RIGHT, rival, indel))
        self.assertEqual(set(_edit2_words(RAW, caller.index)), {LEFT, rival, indel})
        self.assertEqual(_edit2_words(LEFT[:-1] + 'A', caller.index), ())  # closer word
        targets = self.shard('A', [('left', read()), ('right', read(RIGHT, RAW)),
                                   ('own1', read(rival)), ('own2', read(rival, umi='A'*10))])
        seed_records = [('left1', read(LEFT)), ('left2', read(LEFT, umi='A'*10)),
                        ('right1', read(RIGHT, LEFT)), ('right2', read(RIGHT, LEFT, umi='A'*10))]
        seeds = self.shard('B', seed_records)
        self.assertEqual(self.audit([targets, seeds]), [])
        rows = self.audit([targets, seeds], resolve_ties=True)
        self.assertEqual([r['candidate_pair'] for r in rows], [LEFT+RIGHT, RIGHT+LEFT])
        for r in rows:
            self.assertEqual(tuple(r), FIELDS + TIE_FIELDS)
            self.assertEqual([r[k] for k in ('candidate_basis', 'nearest_edit2_pairs', 'hamming2_pairs',
                                            'outside_seed_umis_capped_at_2', 'supported')],
                             ['heldout_edit2_tie','3','2','2','1'])
        # Even a single outside UMI for any rival (including an indel-only one) blocks the call.
        for other in (rival, indel):
            seeds = self.shard('B', seed_records + [('veto', read(other))])
            self.assertEqual([r['candidate_pair'] for r in self.audit([targets, seeds], resolve_ties=True)],
                             [RIGHT+LEFT])
        # Two UMIs solely supporting the indel-only rival do not produce a substitution call.
        seeds = self.shard('B', [('a', read(indel)), ('b', read(indel, umi='A'*10))])
        self.assertEqual(self.audit([targets, seeds], resolve_ties=True), [])
        seeds = self.shard('B', [('single', read(LEFT)), ('same_umi', read(LEFT))])
        self.assertEqual(self.audit([targets, seeds], resolve_ties=True), [])

    def test_unique_rows_preserved_and_valid_list_cannot_hide_competitors(self):
        target = self.shard('A', [('target', read())])
        outside = self.shard('B', [('x', read(LEFT)), ('y', read(LEFT, umi='A'*10))])
        for inputs in ([target], [target, outside]):
            original, = self.audit(inputs)
            expanded, = self.audit(inputs, resolve_ties=True)
            self.assertEqual(tuple(original), FIELDS)
            self.assertEqual({k: expanded[k] for k in original}, original)
            self.assertEqual([expanded[k] for k in TIE_FIELDS], ['unique_edit2','1','1'])
        rival = RAW[:8] + 'AA'
        self.wl.write_text('\n'.join((LEFT, RIGHT, rival)) + '\n')
        valid = self.root / 'valid.tsv'
        valid.write_text(LEFT + RIGHT + '\tcell1\n')
        self.assertEqual(self.audit([target, outside], resolve_ties=True, valid_list=valid), [])
        valid.write_text(valid.read_text() + rival + RIGHT + '\tcell2\n')
        row, = self.audit([target, outside], resolve_ties=True, valid_list=valid)
        self.assertEqual((row['candidate_pair'], row['nearest_edit2_pairs']), (LEFT+RIGHT, '2'))


if __name__ == '__main__':
    unittest.main()
