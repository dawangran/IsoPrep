import csv
import gzip
from pathlib import Path
import random
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from IsoPrep.bin import cb_only


CB1, CB2 = "TGTAATCCAT", "CAGCGCCTTG"


def shard(folder, source, records):
    fq, audit = folder / (source+".fq.gz"), folder / (source+".tsv")
    with gzip.open(fq, "wt") as raw, audit.open("w") as split:
        writer = csv.writer(split, delimiter="\t", lineterminator="\n")
        writer.writerow(("read_id", "cb1_corr", "cb2_corr", "proc_status"))
        for header, seq, status in records:
            raw.write(f"@{header}\n{seq}\n+\n{'I'*len(seq)}\n")
            writer.writerow((header, CB1, CB2, status))
    return source, fq, audit


def table(path):
    with gzip.open(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class CBOnlyTests(unittest.TestCase):
    def test_spliced_gene_fraction_ambiguity_and_locus_gate(self):
        with TemporaryDirectory() as tmp:
            gtf = Path(tmp) / "features.gtf.gz"
            exons = [(101,120,"a"), (101,120,"a"), (221,241,"a"), (111,120,"b")]
            with gzip.open(gtf, "wt") as f:
                for lo, hi, gene in exons:
                    f.write(f'1\tfixture\texon\t{lo}\t{hi}\t.\t-\t.\tgene_id "{gene}";\n')
            bins, _, _ = cb_only.exon_index(gtf)
            a = cb_only.alignment(0, "1", 100, 20, "10=10X100N20M4I", bins)
            self.assertEqual((a.gene, a.aligned_bp, a.end0), ("a",40,240))
            self.assertEqual(cb_only.decide(a, a._replace(start0=239)), "stable")
            self.assertEqual(cb_only.decide(a, a._replace(start0=240)), "different_locus")
            self.assertEqual(cb_only.decide(a, a._replace(strand="-")), "different_locus")
            self.assertEqual(cb_only.decide(a, a._replace(gene="b")), "different_gene")
            self.assertEqual(cb_only.alignment(0,"1",100,20,"40M",bins).gene, "a")
            self.assertEqual(cb_only.alignment(0,"1",100,20,"41M",bins).gene, "")
            self.assertEqual(cb_only.alignment(0,"1",100,19,"40M",bins).status, "low_mapq")
            self.assertEqual(cb_only.alignment(0,"1",100,20,"19M",bins).gene, "")
            both = {("1",0):[(100,120,"a"),(120,140,"b")]}
            self.assertEqual(cb_only.alignment(0,"1",100,20,"40M",both).status, "multi_gene")

    def test_no_candidate_and_short_reads_skip_mapper_and_failed_join_preserves_files(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            ref, gtf = d/"ref.fa", d/"exons.gtf"
            ref.touch()
            gtf.touch()
            inp = shard(d, "a", [("accepted", "A"*200, "OK")])
            with patch("IsoPrep.bin.cb_only.subprocess.Popen") as mapper:
                audits, counts = cb_only.run_cb_only([inp], ref, gtf, d, "sample", 1)
                self.assertEqual((table(audits), table(counts)), ([], []))
                inp = shard(d, "a", [("short desc", "A"*120, "NO_POLYT")])
                cb_only.run_cb_only([inp], ref, gtf, d, "sample", 1)
                self.assertEqual(table(audits)[0]["decision"], "too_short")
                self.assertEqual(table(counts), [])
                mapper.assert_not_called()
            with inp[2].open("a") as f:
                f.write(f"mismatch\t{CB1}\t{CB2}\tNO_POLYT\n")
            before = (audits.read_bytes(), counts.read_bytes())
            with self.assertRaisesRegex(ValueError, "out of sync"):
                cb_only.run_cb_only([inp], ref, gtf, d, "sample", 1)
            self.assertEqual((audits.read_bytes(), counts.read_bytes()), before)

    @unittest.skipUnless(shutil.which("minimap2"), "requires minimap2")
    def test_merge_only_real_multipart_indexes(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            ref = d/"ref.fa"
            ref.write_text(">a\n" + "ACGT"*1000 + "\n>b\n" + "CTGA"*1000 + "\n")
            for size, multipart in (("12k", False), ("1k", True)):
                mmi = d/(size + ".mmi")
                subprocess.run(["minimap2", "-I", size, "-d", str(mmi), str(ref)], capture_output=True, check=True)
                options = cb_only.index_options(mmi, d)
                self.assertEqual("--split-prefix" in options, multipart)

    @unittest.skipUnless(shutil.which("minimap2"), "requires minimap2")
    def test_native_two_shards_and_mapper_failure(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            rng = random.Random(87)
            genome = "".join(rng.choices("ACGT", k=2000))
            seq = "T"*90 + genome[100:900]
            ref, gtf = d/"ref.fa", d/"exons.gtf"
            ref.write_text(">chr\n"+genome+"\n")
            gtf.write_text('chr\t.\texon\t101\t900\t.\t+\t.\tgene_id "A"; gene_name "Alpha";\n')
            ia = shard(d, "a", [("one desc",seq,"NO_POLYT"), ("ignored",seq,"UMI_RISK_FILTERED")])
            ib = shard(d, "b", [("@two",seq,"AMBIGUOUS_UMI"), ("cut150_empty",seq[:150],"NO_POLYT")])
            with patch("IsoPrep.bin.cb_only.subprocess.Popen", wraps=subprocess.Popen) as mapper:
                audits, counts = cb_only.run_cb_only(iter([ia,ib]), ref, gtf, d, "s", 1)
                self.assertEqual(mapper.call_count, 1)
                self.assertNotIn("--split-prefix", mapper.call_args.args[0])
            read_rows = table(audits)
            self.assertEqual([r["read_id"] for r in read_rows], ["one","@two","cut150_empty"])
            self.assertEqual([r["decision"] for r in read_rows], ["stable","stable","too_short"])
            self.assertEqual(read_rows[0]["cut120_start0"], "130")
            self.assertEqual(read_rows[0]["cut150_start0"], "160")
            self.assertEqual(table(counts), [{"cb":CB1+CB2, "gene":"A", "gene_symbol":"Alpha", "reads":"2"}])
            previous = (audits.read_bytes(),counts.read_bytes())
            native = subprocess.Popen
            with patch("IsoPrep.bin.cb_only.subprocess.Popen",
                       side_effect=lambda _cmd, **kw: native(["sh","-c","exit 19"], **kw)):
                with self.assertRaises(subprocess.CalledProcessError) as failure:
                    cb_only.run_cb_only([ia], ref, gtf, d, "s", 1)
                self.assertEqual(failure.exception.returncode, 19)
            self.assertEqual((audits.read_bytes(),counts.read_bytes()), previous)


if __name__ == "__main__":
    unittest.main()
