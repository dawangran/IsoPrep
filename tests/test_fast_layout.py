"""The accelerated scanner must preserve decoded FASTQ, table and QC contents."""
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from IsoPrep.bin import scan_layout
from IsoPrep.bin.barcode_layout import TAG1, TAG2, TAG3


class ScannerCompressionTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        d = Path(temp.name)
        self.args = SimpleNamespace(
            fastq=d / "reads.fq.gz", whitelist=d / "whitelist", valid_list=None,
            out_tsv=d / "table.tsv", out_cdna=d / "cdna.fq.gz", threads=1,
            strict_umi=False, sample="example",
        )
        self.args.whitelist.write_text("TGTAATCCAT\nCAGCGCCTTG\n")
        seq = TAG1 + "TGTAATCCAT" + TAG2 + "CAGCGCCTTG" + TAG3 + "AACCGGTTAC"
        seq += "T" * 10 + "tT" * 70 + "ACGTC"
        self.record = f"@a metadata\r\n{seq}\r\n+\r\n{'I' * len(seq)}\r\n".encode()
        self.outputs = (self.args.out_tsv, self.args.out_cdna,
                        Path(str(self.args.out_tsv) + ".summary.txt"),
                        Path(str(self.args.out_cdna) + ".summary.txt"))

    def decoded(self):
        return [gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
                for p in self.outputs]

    def test_zero_padding_and_split_gzip_members_match_python(self):
        payload = self.record * 263
        cut = len(payload) // 2
        self.args.fastq.write_bytes(gzip.compress(payload[:cut]) + bytes(16)
                                    + gzip.compress(payload[cut:]) + bytes(16))
        with patch.object(scan_layout, "fast_gzip", gzip):
            expected = scan_layout.run(self.args)
            published = self.decoded()
        self.assertEqual(expected["FASTQ_OUTPUT"], 263)
        self.assertIn(b"\nACGTC\n+\nIIIII\n", published[1])
        for threads in (1, 2):
            with self.subTest(threads=threads):
                self.args.threads = threads
                self.assertEqual(scan_layout.run(self.args), expected)
                self.assertEqual(self.decoded(), published)

    def test_truncated_last_member_preserves_all_outputs(self):
        self.args.threads = 2
        self.args.fastq.write_bytes(gzip.compress(self.record))
        scan_layout.run(self.args)
        previous = [p.read_bytes() for p in self.outputs]
        self.args.fastq.write_bytes(gzip.compress(self.record * 260) + gzip.compress(self.record)[:-4])
        with self.assertRaises((OSError, EOFError, ValueError)):
            scan_layout.run(self.args)
        self.assertEqual([p.read_bytes() for p in self.outputs], previous)
