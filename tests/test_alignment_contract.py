import shutil
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import pysam

from IsoPrep.bin import add_cb_umi_db
from IsoPrep.config import ToolPaths
from IsoPrep.runner import _resources, aggregate_qc_from_tmp
from IsoPrep.stages import align_reads


class AlignmentContractTests(unittest.TestCase):
    def test_legacy_join_places_tags_before_fastq_description(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            r1, r2, out = root / "r1.fq", root / "r2.fq", root / "out.fq"
            cb, umi = "ACGTACGTAATGCATGCACC", "AACCGGTTAC"
            r1.write_text(f"@demo/1\n{cb}{umi}\n+\n{'I' * 30}\n")
            r2.write_text("@demo/2 run=one\tchannel=4\nACGT\n+\nIIII\n")
            valid = root / "cells.tsv"
            valid.write_text(f"{cb}\talpha\n")
            subprocess.run([sys.executable, add_cb_umi_db.__file__, "--r1", str(r1), "--r2", str(r2),
                            "--out", str(out), "--sample", "demo", "--valid_list", str(valid),
                            "--model", "B20U10", "--shards", "1"], cwd=root, check=True, capture_output=True)
            header, seq, plus, qual = out.read_text().splitlines()
            self.assertEqual(header.split(None, 1), [
                f"@demo/2|||CB:Z:{cb}|||UR:Z:{umi}|||DB:Z:demo_alpha", "run=one\tchannel=4"])
            self.assertEqual((seq, plus, qual), ("ACGT", "+", "IIII"))

    @unittest.skipUnless(shutil.which("samtools"), "requires samtools")
    def test_alignment_writes_clean_qnames_and_typed_bam_tags(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            mapper = root / "mapper"
            cb, umi = "ACGTACGTAATGCATGCACC", "AACCGGTTAC"
            name = f"demo_1_1|||CB:Z:{cb}|||UR:Z:{umi}|||DB:Z:demo_alpha"
            mapper.write_text(
                "#!/bin/sh\ncat <<'SAM'\n"
                "@SQ\tSN:chr1\tLN:1000\n"
                "@CO\tkeep ||| in a comment\n"
                f"{name}\t0\tchr1\t21\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\tcs:Z:=ACGT\n"
                f"{name}\t2048\tchr1\t11\t50\t4M\t*\t0\t0\tACGT\tIIII\n"
                f"other|||CB:Z:{cb}|||UR:Z:TTTTTTTTTT\t4\t*\t0\t0\t*\t*\t0\t0\tTGCA\tIIII\n"
                "SAM\n")
            mapper.chmod(0o755)
            tools = ToolPaths(minimap2=str(mapper))
            output = align_reads(root / "tagged.fq", root / "ref.fa", root, tools, 2)
            self.assertEqual(output, root / "02.align/aln.cDNA.sorted.bam")
            with pysam.AlignmentFile(output, "rb") as bam:
                self.assertEqual(bam.header["HD"]["SO"], "coordinate")
                self.assertIn("keep ||| in a comment", bam.header["CO"])
                supplementary, primary, unmapped = bam
            self.assertEqual((supplementary.flag, primary.flag, unmapped.flag), (2048, 0, 4))
            self.assertEqual(primary.get_tag("NM"), 0)
            self.assertEqual(primary.get_tag("cs"), "=ACGT")
            for read in (primary, supplementary, unmapped):
                self.assertEqual(read.query_name, "other" if read.is_unmapped else "demo_1_1")
                expected = [("CB", cb, "Z"), ("UR", "TTTTTTTTTT" if read.is_unmapped else umi, "Z")]
                if not read.is_unmapped:
                    expected.append(("DB", "demo_alpha", "Z"))
                self.assertCountEqual([tag for tag in read.get_tags(with_value_type=True)
                                       if tag[0] in {"CB", "UR", "DB"}], expected)

    def test_joint_alignment_checks_both_children_and_tags_before_publishing(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            files = [root / "one read.fq", root / "two.fq"]
            target = root / "previous.bam"
            target.write_bytes(b"previous")
            for failed in ("mapper", "sorter", "missing_umi", None):
                with self.subTest(failed=failed):
                    tools = ToolPaths(minimap2=str(root / "mapper"), samtools=str(root / "sorter"))
                    record = ("bad|||CB:Z:ACGTACGTAATGCATGCACC\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII"
                              if failed == "missing_umi" else "")
                    Path(tools.minimap2).write_text(
                        '#!/bin/sh\nprintf "@CO\\t%s\\n" "$@"\n'
                        + (f"echo '{record}'\n" if record else "")
                        + ("exit 7\n" if failed == "mapper" else "exit 0\n"))
                    Path(tools.samtools).write_text(
                        '#!/bin/sh\nfor name do :; done\ncat > "$name"\nexit %d\n' % (9 if failed == "sorter" else 0))
                    for tool in (tools.minimap2, tools.samtools):
                        Path(tool).chmod(0o755)
                    if failed == "missing_umi":
                        with self.assertRaises(ValueError):
                            align_reads(files, root / "ref.fa", root, tools, 8, output=target)
                        self.assertEqual(target.read_bytes(), b"previous")
                    elif failed:
                        with self.assertRaises(subprocess.CalledProcessError) as exc:
                            align_reads(files, root / "ref.fa", root, tools, 8, output=target)
                        self.assertEqual(exc.exception.returncode, 7 if failed == "mapper" else 9)
                        self.assertEqual(target.read_bytes(), b"previous")
                    else:
                        with mock.patch("IsoPrep.stages.subprocess.Popen", wraps=subprocess.Popen) as launch:
                            align_reads(files, root / "ref.fa", root, tools, 8, output=target)
                        mapper, sorter = launch.call_args_list
                        self.assertEqual(mapper.args[0], [
                            tools.minimap2, "-t", "8", "-ax", "splice", "-k14", "--secondary=no", "-C5",
                            "-p", "0.9", "-G", "200k", "--MD", "-Y", "--cs=long", str(root / "ref.fa"),
                            *map(str, files)])
                        self.assertEqual(sorter.args[0][:-1], [tools.samtools, "sort", "-@4", "-O", "BAM", "-o"])
                        self.assertEqual(target.read_text().splitlines()[-2:], [f"@CO\t{name}" for name in files])
                    self.assertFalse(list(root.glob("align-*")))

    def test_joint_qc_counts_once_and_ignores_stale_shards(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for shard in ("a", "b"):
                folder = root / "tmp" / shard / "02.align"
                folder.mkdir(parents=True)
                (folder / "aln.cDNA.sorted.bam").touch()
            bam = root / "sample.bam"
            with mock.patch("IsoPrep.runner.subprocess.check_output", return_value="42\n") as count:
                qc = aggregate_qc_from_tmp(root, ToolPaths(), sample_bam=bam, threads=8)
            self.assertEqual(qc[-1], 42)
            count.assert_called_once_with(["samtools", "view", "-c", "-F", "2308", "-@", "4", str(bam)], text=True)

    def test_thread_budget(self):
        self.assertEqual(_resources(40, 8, None, True), (2, 4, 8))
        self.assertEqual(_resources(40, 32, None, True), (4, 8, 32))
        self.assertEqual(_resources(1, 8, None, True), (1, 8, 8))
        self.assertEqual(_resources(4, 3, None, True), (1, 3, 3))
        self.assertEqual(_resources(4, 8, 3, True), (3, 8, 24))
        self.assertEqual(_resources(4, 8, None, False), (1, 8, 8))

    def test_pisa_is_not_a_runtime_tool(self):
        self.assertFalse(hasattr(ToolPaths(), "pisa"))


if __name__ == "__main__":
    unittest.main()
