import csv
import gzip
import sys
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest import mock

from IsoPrep import runner
from IsoPrep.bin.barcode_layout import TAG1, TAG2, TAG3
from IsoPrep.bin.layout_evidence import write_pair_evidence, write_tail_audit
from IsoPrep.bin.scan_layout import run


FIRST = 'GATGTAGGTC'
RIVAL = 'GAATGTAGGC'
OBS = 'GATGTAGGC'
RIGHT = 'CAGCGCCTTG'
UMI = 'AACCGGTTAC'
RISK = 'AACCGGTTAT'


def read(left=FIRST, umi=UMI, suffix='TTTTTTTTTTGC'):
    return TAG1 + left + TAG2 + RIGHT + TAG3 + umi + suffix


def table(path):
    with gzip.open(path, 'rt') as f:
        return list(csv.DictReader(f, delimiter='\t'))


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.whitelist = self.root / 'words'
        self.whitelist.write_text('\n'.join((FIRST, RIVAL, RIGHT)) + '\n')

    def scan(self, source, records, strict=False, mode='one-break'):
        fq = self.root / (source + '.fq')
        with fq.open('w') as f:
            for rid, seq in records:
                qual = ''.join(chr(33+(i % 41)) for i in range(len(seq)))
                f.write(f'@{rid} meta\n{seq}\n+\n{qual}\n')
        split = self.root / (source+'.tsv')
        args = SimpleNamespace(threads=1, strict_umi=strict, sample='m', valid_list=None,
                               whitelist=self.whitelist, fastq=fq, tail_mode=mode, out_tsv=split,
                               out_cdna=self.root / (source+'.cdna.fq'))
        run(args)
        return source, fq, split

    def pair(self, inputs, strict=False, mode='one-break'):
        return write_pair_evidence(inputs, self.whitelist, None, self.root, 'm', mode, strict)

    def test_union_of_outside_umis_and_rival_abstention(self):
        source = self.scan('A', [('tie',read(OBS)), ('own1',read(RIVAL)), ('own2',read(RIVAL,'C'*10))])
        b = self.scan('B', [('one',read()), ('repeat',read())])
        c = self.scan('C', [('across',read()), ('two',read(umi='G'*10))])
        rows = table(self.pair([source,b,c]))
        self.assertEqual(len(rows), 2)
        lookup = {r['candidate_pair']: r for r in rows}
        win, rival = lookup[FIRST+RIGHT], lookup[RIVAL+RIGHT]
        self.assertEqual([win[k] for k in ('opposite_seed_reads','opposite_seed_umis','pair_selected',
                                            'candidate_cdna','candidate_status','umi')], ['4','2','1','1','OK',UMI])
        self.assertEqual([rival[k] for k in ('opposite_seed_umis','pair_selected','candidate_cdna')], ['0','0','0'])
        self.assertEqual({r['candidate_status'] for r in table(self.pair([source,b]))}, {'BELOW_THRESHOLD'})
        self.assertEqual({r['candidate_status'] for r in table(self.pair([source]))}, {'NO_SUPPORT'})
        d = self.scan('D', [('rival', read(RIVAL))])
        rows = table(self.pair([source,b,c,d]))
        self.assertTrue(all(r['candidate_status']=='RIVAL_SUPPORT' and r['pair_selected']=='0' for r in rows))

    def test_tail_mode_strict_umi_and_multiple_seed_geometries(self):
        tail = 'ttC' + 't'*9
        x = self.scan('A', [('tie',read(OBS,suffix=tail)),
                            ('risk',read(OBS,RISK,tail)), ('empty',read(OBS,suffix='T'*10))])
        b = self.scan('B', [('b1',read()), ('b2',read(umi='G'*10)),
                            ('twice',read(left='A'*10, umi='', suffix='') + read(umi='C'*10)),
                            ('rescued',read(umi='A'*10,suffix=tail))])
        rows = [r for r in table(self.pair([x,b], strict=True)) if r['pair_selected']=='1']
        self.assertEqual([r['opposite_seed_umis'] for r in rows], ['2']*3)
        self.assertEqual([r['candidate_status'] for r in rows], ['OK','UMI_RISK_FILTERED','NO_INSERT'])
        self.assertEqual([r['candidate_cdna'] for r in rows], ['1','0','0'])
        self.assertEqual(rows[0]['alternate_insert_start'], str(len(read(OBS,suffix=tail))))
        rows = [r for r in table(self.pair([x,b], mode='exact10')) if r['pair_selected']=='1']
        self.assertEqual([r['candidate_status'] for r in rows], ['NO_POLYT','NO_POLYT','NO_INSERT'])

    def test_tail_locations_report_filtered_and_prior_report_survives_bad_stream(self):
        tail = 't'*3 + 'c' + 'T'*10
        a = self.scan('A', [('rescued',read(suffix=tail+'G')),
                            ('risk',read(umi=RISK,suffix=tail)), ('exact',read())],strict=True)
        a[1].unlink()  # The default tail report only reads the native split TSV.
        path = write_tail_audit([a],self.root,'m')
        rows = table(path)
        self.assertEqual([r['emitted'] for r in rows], ['1','0'])
        cut = len(read(suffix=''))+3
        self.assertEqual([rows[0][k] for k in ('insert_start','alternate_insert_start','first_run','second_run',
                                                'break_base','break_phred')], list(map(str,(cut,cut+11,3,10,'C',cut%41))))
        prior = path.read_bytes()
        text = a[2].read_text()
        a[2].write_text(text.replace('\tC\t', '\tN\t'))
        with self.assertRaisesRegex(ValueError,'Invalid interrupted-tail evidence'):
            write_tail_audit([a],self.root,'m')
        self.assertEqual(path.read_bytes(),prior)
        a[2].write_text(text + 'truncated\n')
        with self.assertRaisesRegex(ValueError, 'Incomplete layout row'):
            write_tail_audit([a], self.root, 'm')
        self.assertEqual(path.read_bytes(), prior)
        a[2].write_text(text.replace('\tC\t'+str(cut%41)+'\n', '\tC\t0\n'))
        doubled = write_tail_audit([a, ('B',a[1],a[2])], self.root,'m')
        self.assertEqual(len(table(doubled)), 4)
        self.assertEqual(table(doubled)[0]['break_phred'], '0')

    def test_overlapping_read_ids_are_rejected(self):
        a = self.scan('A',[('same',read(OBS))])
        b = self.scan('B',[('same',read())])
        prior = self.pair([a]).read_bytes()
        with self.assertRaisesRegex(ValueError,'Duplicate read ID'):
            self.pair([a,b])
        self.assertEqual((self.root / 'm.pair_evidence.tsv.gz').read_bytes(), prior)

    def test_pipeline_compact_audit_and_full_read_consumers(self):
        fq = self.root / 'oriented.fq.gz'
        records = [('exact', read()), ('break', read(suffix='TTC' + 'T'*9)),
                   ('risk', read(umi=RISK, suffix='TTC' + 'T'*9)),
                   ('weak', read(suffix='CG')), ('tie', read(OBS))]
        with gzip.open(fq, 'wt') as stream:
            for name, seq in records:
                stream.write(f'@{name}\n{seq}\n+\n' + 'I'*len(seq) + '\n')
        ref, gtf = self.root / 'ref.fa', self.root / 'genes.gtf'
        ref.write_text('>chr1\nACGT\n')
        gtf.write_text('chr1\t.\texon\t1\t4\t.\t+\t.\tgene_id "g";\n')

        def use_oriented_input(source, tmp, *args):
            dst = tmp / '01.barcode' / 'model.read1_model_trim.fq.gz'
            dst.parent.mkdir(parents=True)
            dst.symlink_to(source)
            return dst

        for mode, extra in [('default', []), ('keep', ['--keep-intermediate']),
                            ('pair', ['--pair-evidence']), ('gene', ['--cb-only-gtf', str(gtf)]),
                            ('rescue', ['--rescue-evidence']), ('rescue_ties', ['--rescue-evidence-ties'])]:
            with self.subTest(mode=mode), ExitStack() as stack:
                def check_tail_input(inputs, outdir, sample):
                    with inputs[0][2].open() as f:
                        ids = [r['read_id'] for r in csv.DictReader(f, delimiter='\t')]
                    expected = ['break', 'risk'] if mode == 'default' else [rid for rid, _ in records]
                    self.assertEqual(ids, expected)
                    return write_tail_audit(inputs, outdir, sample)

                argv = ['isoprep', '--fastqs', str(fq), '--sample', mode, '--ref', str(ref),
                        '--workdir', str(self.root), '--whitelist', str(self.whitelist),
                        '--threads', '1', '--strict-umi', *extra]
                stack.enter_context(mock.patch.object(sys, 'argv', argv))
                stack.enter_context(mock.patch.object(runner.stages, 'cutadapt_stage', side_effect=use_oriented_input))
                stack.enter_context(mock.patch.object(runner.stages, 'align_reads', return_value=self.root/'unused.bam'))
                stack.enter_context(mock.patch.object(runner, 'count_bam_reads', return_value=0))
                stack.enter_context(mock.patch.object(runner, 'run_cmd'))
                stack.enter_context(mock.patch('IsoPrep.bin.layout_evidence.write_tail_audit',
                                               side_effect=check_tail_input))
                runner.main()
                final = self.root / mode / '01.data'
                tails = table(final / f'{mode}.tail_breaks.tsv.gz')
                self.assertEqual([(r['read_id'], r['emitted']) for r in tails], [('break', '1'), ('risk', '0')])
                with (final / f'{mode}.layout.qc.tsv').open() as f:
                    counts = {r['metric']: int(r['reads']) for r in csv.DictReader(f, delimiter='\t')}
                self.assertEqual((counts['INPUT'], counts['CB_ASSIGNED'], counts['FASTQ_OUTPUT']), (5, 4, 2))
                with (final / f'{mode}.qc.tsv').open() as f:
                    qc = next(csv.DictReader(f, delimiter='\t'))
                self.assertEqual((qc['cb_assigned_reads'], qc['cdna_emitted_reads'],
                                  qc['barcode_corrected_reads']), ('4', '2', '2'))
                rescue_path = final / f'{mode}.rescue_evidence.tsv.gz'
                self.assertEqual(rescue_path.exists(), mode in ('rescue', 'rescue_ties'))
                if rescue_path.exists():
                    with gzip.open(rescue_path, 'rt') as audit:
                        fields = next(csv.reader(audit, delimiter='\t'))
                    self.assertEqual('candidate_basis' in fields, mode == 'rescue_ties')
                if mode == 'pair':
                    self.assertEqual([r['read_id'] for r in table(final / f'{mode}.pair_evidence.tsv.gz')],
                                     ['tie', 'tie'])
                if mode == 'gene':
                    self.assertEqual([r['read_id'] for r in table(final / f'{mode}.cb_only.reads.tsv.gz')], ['weak'])

    def test_distinct_tied_umi_starts_allow_pair_evidence_only(self):
        ambiguous = read(left=FIRST, umi='', suffix='') + read(left=RIVAL)
        a = self.scan('A', [('two_starts', ambiguous)])
        b = self.scan('B', [('r1',read(RIVAL)), ('r2',read(RIVAL,'A'*10))])
        rows = table(self.pair([a,b]))
        chosen = [r for r in rows if r['pair_selected']=='1']
        self.assertEqual(len(chosen), 1)
        self.assertEqual([chosen[0][k] for k in ('candidate_pair','distinct_starts_all_candidates',
                                                 'candidate_status','candidate_cdna','umi')],
                         [RIVAL+RIGHT, '2', 'AMBIGUOUS_UMI', '0', ''])


if __name__ == '__main__':
    unittest.main()
