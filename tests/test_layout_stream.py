import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from IsoPrep.bin.barcode_layout import TAG1, TAG2, TAG3
from IsoPrep.bin.scan_layout import run


class StreamingTests(unittest.TestCase):
    def test_parallel_gzip_keeps_all_batches_and_writes_a_valid_empty_stream(self):
        cb1, cb2 = "TGTAATCCAT", "CAGCGCCTTG"
        seq = TAG1 + cb1 + TAG2 + cb2 + TAG3 + "AACCGGTTAC" + "T"*10 + "GA"
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            args = SimpleNamespace(fastq=d/"in.fq", whitelist=d/"wl", valid_list=None,
                                   out_tsv=d/"out.tsv", out_cdna=d/"out.fq.gz",
                                   threads=1, strict_umi=False, sample="sample")
            args.whitelist.write_text(cb1 + "\n" + cb2 + "\n")
            args.fastq.write_text("".join(f"@r{i}\n{seq}\n+\n{'I'*len(seq)}\n" for i in range(260)))
            expected = run(args)
            expected_reads = gzip.decompress(args.out_cdna.read_bytes())
            args.threads = 2
            self.assertEqual(run(args), expected)
            self.assertEqual(gzip.decompress(args.out_cdna.read_bytes()), expected_reads)
            for fastq in ("", "@unassigned\nAAAA\n+\nIIII\n"):
                args.fastq.write_text(fastq)
                self.assertEqual(run(args)["FASTQ_OUTPUT"], 0)
                packed = args.out_cdna.read_bytes()
                self.assertTrue(packed.startswith(b"\x1f\x8b"))
                self.assertEqual(gzip.decompress(packed), b"")

    def test_interruption_sequence_quality_and_support_before_filtering(self):
        cb1, cb2, umi = "TGTAATCCAT", "CAGCGCCTTG", "AACCGGTTAC"
        prefix = "A"*55 + TAG1 + cb1 + TAG2 + cb2 + TAG3
        # The anchored confirmation window straddles the 120-base anchor search boundary.
        tail = "ttg" + "T"*8 + "tt"
        records = [("rescue", umi, tail + "AG"), ("risk", umi[:-1]+"T", tail),
                   ("exact", umi, "T"*10+"GC"), ("empty", umi, "T"*10),
                   ("bad", umi, "TTN"+"T"*11), ("badumi", "N"*10, tail)]
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            args = SimpleNamespace(fastq=d / "input.fq", whitelist=d / "wl", valid_list=d / "valid",
                                   out_tsv=d / "split.tsv", out_cdna=d / "out.fq.gz",
                                   threads=2, strict_umi=True, sample="mouse")
            args.whitelist.write_text(cb1 + "\n" + cb2 + "\n")
            args.valid_list.write_text(cb1 + cb2 + "\tc1\n")
            with args.fastq.open("w") as f:
                for rid, raw_umi, suffix in records:
                    seq = prefix + raw_umi + suffix
                    qual = "I"*(len(prefix)+10) + "0123456789ABCDE"[:len(suffix)]
                    f.write(f"@{rid} metadata\n{seq}\n+\n{qual}\n")
            counts = run(args)
            self.assertEqual((counts["CB_ASSIGNED"], counts["FASTQ_OUTPUT"]), (6, 2))
            self.assertEqual((counts["TAIL_EXACT10_SUPPORTED"], counts["TAIL_EXACT10_EMITTED"],
                              counts["TAIL_ONE_BREAK_SUPPORTED"], counts["TAIL_ONE_BREAK_EMITTED"]), (2, 1, 2, 1))
            with args.out_tsv.open() as f:
                reader = csv.DictReader(f, delimiter="\t")
                self.assertEqual(reader.fieldnames[-4:], ["tail_class", "alternate_insert_start",
                                                         "break_base", "break_phred"])
                rows = list(reader)
            self.assertEqual([r["proc_status"] for r in rows],
                             ["OK", "UMI_RISK_FILTERED", "OK", "NO_INSERT", "NO_POLYT", "INVALID_UMI"])
            self.assertEqual([r["tail_class"] for r in rows], ["ONE_BREAK", "ONE_BREAK", "EXACT10", "EXACT10", "", ""])
            self.assertEqual(rows[0]["insert_start"], str(len(prefix)+10+2))
            self.assertEqual(rows[0]["alternate_insert_start"], str(len(prefix)+10+len(tail)))
            self.assertEqual((rows[0]["break_base"], rows[0]["break_phred"]), ("G", str(ord("2")-33)))
            self.assertEqual(rows[1]["alternate_insert_start"], str(len(prefix)+10+len(tail)))
            self.assertTrue(all(not r["alternate_insert_start"] for r in rows[2:]))
            self.assertTrue(all(not r["break_base"] and not r["break_phred"] for r in rows[2:]))
            with gzip.open(args.out_cdna, "rt") as f:
                output = f.read().splitlines()
            self.assertEqual(output[:4], [f"@rescue|||CB:Z:{cb1}{cb2}|||UR:Z:{umi}|||DB:Z:mouse_c1 metadata",
                                          tail[2:]+"AG", "+", "23456789ABCDE"])
            args.tail_rows_only = True
            self.assertEqual(run(args), counts)
            with args.out_tsv.open() as f:
                self.assertEqual(list(csv.DictReader(f, delimiter="\t")), rows[:2])
            with gzip.open(args.out_cdna, "rt") as f:
                self.assertEqual(f.read().splitlines(), output)
            args.tail_mode = "exact10"
            baseline = run(args)
            self.assertEqual((baseline["FASTQ_OUTPUT"], baseline["TAIL_ONE_BREAK_SUPPORTED"]), (1, 0))
            self.assertEqual(args.out_tsv.read_text().splitlines(), ["\t".join(rows[0])])
            with gzip.open(args.out_cdna, "rt") as f:
                self.assertEqual(f.read().splitlines(), output[4:])

    def test_tail_crosses_anchor_search_window(self):
        cb1, cb2, umi = "TGTAATCCAT", "CAGCGCCTTG", "AACCGGTTAC"
        prefix = "A"*55 + TAG1 + cb1 + TAG2 + cb2 + TAG3 + umi
        self.assertLess(len(prefix), 120)
        self.assertGreater(len(prefix) + 10, 120)
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            args = SimpleNamespace(fastq=d / "input.fq", whitelist=d / "wl", valid_list=None,
                                   out_tsv=d / "split.tsv", out_cdna=d / "out.fq.gz",
                                   threads=1, strict_umi=False, sample="tail")
            args.whitelist.write_text(cb1 + "\n" + cb2 + "\n")
            with args.fastq.open("w") as f:
                for name, suffix in [("pass", "T"*10+"GC"), ("short", "T"*9+"GC"),
                                     ("truncated", "T"*9), ("empty", "T"*10)]:
                    seq = prefix + suffix
                    f.write(f"@{name}\n{seq}\n+\n{'I'*len(seq)}\n")
            counts = run(args)
            self.assertEqual((counts["CB_ASSIGNED"], counts["FASTQ_OUTPUT"]), (4, 1))
            with args.out_tsv.open() as f:
                self.assertEqual([r["proc_status"] for r in csv.DictReader(f, delimiter="\t")],
                                 ["OK", "NO_POLYT", "NO_POLYT", "NO_INSERT"])
            with gzip.open(args.out_cdna, "rt") as f:
                self.assertEqual(f.read().splitlines(), [f"@pass|||CB:Z:{cb1}{cb2}|||UR:Z:{umi}", "GC", "+", "II"])

    def test_labels_quality_strict_mode_and_no_partial_overwrite(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            cb1, cb2 = "TGTAATCCAT", "CAGCGCCTTG"
            umi, insert = "AACCGGTTAC", "GAGCCGGA"
            args = SimpleNamespace(fastq=d / "input.fq", whitelist=d / "wl", valid_list=d / "valid",
                                   out_tsv=d / "split.tsv", out_cdna=d / "out.fq.gz", threads=1,
                                   strict_umi=False, sample="zebra")
            args.whitelist.write_text(cb1 + "\n" + cb2 + "\n")
            args.valid_list.write_text(cb1 + cb2 + "\tcell1\n")
            def record(name, cb, raw_umi):
                seq = TAG1 + cb1 + TAG2 + cb + TAG3 + raw_umi + "T"*90 + insert
                return f"@{name} metadata\n{seq}\n+\n" + "I"*(len(seq)-len(insert)) + "23456789\n"
            args.fastq.write_text(record("del", cb2[:-1], umi) +
                                  record("risk", cb2, umi[:-1]+"T") +
                                  record("invalid", cb1, umi))
            counts = run(args)
            self.assertEqual((counts["INPUT"], counts["CB_ASSIGNED"], counts["FASTQ_OUTPUT"]), (3, 2, 2))
            observed = gzip.open(args.out_cdna, "rt").read().splitlines()
            self.assertEqual(observed[:4], [f"@del|||CB:Z:{cb1}{cb2}|||UR:Z:{umi}|||DB:Z:zebra_cell1 metadata",
                                            insert, "+", "23456789"])
            with args.out_tsv.open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(rows[0]["cb2_raw"], cb2[:-1])
            self.assertEqual(rows[2]["proc_status"], "INVALID_PAIR")
            args.strict_umi = True
            args.threads = 2
            self.assertEqual(run(args)["FASTQ_OUTPUT"], 1)
            original = args.out_cdna.read_bytes()
            args.fastq.write_text("@truncated\nACTG\n+\n")
            with self.assertRaises(ValueError):
                run(args)
            self.assertEqual(args.out_cdna.read_bytes(), original)
