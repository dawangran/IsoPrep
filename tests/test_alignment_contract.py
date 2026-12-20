import subprocess
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

from IsoPrep.config import ToolPaths
from IsoPrep.runner import _resources, aggregate_qc_from_tmp
from IsoPrep.stages import align_reads


class AlignmentContractTests(unittest.TestCase):
    def test_alignment_preserves_fastq_qname_without_pisa(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            fastq = root / "tagged.fastq.gz"
            reference = root / "reference.fa"
            tools = ToolPaths(minimap2="mm2", samtools="st", python="py")

            def sort(command, **kwargs):
                Path(command[-1]).touch()

            with mock.patch("IsoPrep.stages.subprocess.Popen") as mapper, \
                    mock.patch("IsoPrep.stages.subprocess.run", side_effect=sort) as sorter:
                proc = mapper.return_value.__enter__.return_value
                proc.wait.return_value = 0
                output = align_reads(fastq, reference, root, tools, threads=8)
            self.assertEqual(output, root / "02.align/aln.cDNA.sorted.bam")
            self.assertTrue(output.is_file())
            mapper.assert_called_once_with(
                ["mm2", "-t", "8", "-ax", "splice", "-k14", "--secondary=no", "-C5", "-p", "0.9",
                 "-G", "200k", "--MD", "-Y", "--cs=long", str(reference), str(fastq)],
                stdout=subprocess.PIPE)
            sorter.assert_called_once()
            self.assertEqual(sorter.call_args.args[0][:-1], ["st", "sort", "-@4", "-O", "BAM", "-o"])
            self.assertIs(sorter.call_args.kwargs["stdin"], proc.stdout)
            self.assertTrue(sorter.call_args.kwargs["check"])

    def test_joint_alignment_checks_both_children_before_publishing(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            files = [root / "one read.fq", root / "two.fq"]
            target = root / "previous.bam"
            target.write_bytes(b"previous")
            for failed in ("mapper", "sorter", None):
                with self.subTest(failed=failed):
                    tools = ToolPaths(minimap2=str(root / "mapper"), samtools=str(root / "sorter"))
                    Path(tools.minimap2).write_text(
                        '#!/bin/sh\nfor name do echo "$name"; done\nexit %d\n' % (7 if failed == "mapper" else 0))
                    Path(tools.samtools).write_text(
                        '#!/bin/sh\nfor name do :; done\ncat > "$name"\nexit %d\n' % (9 if failed == "sorter" else 0))
                    for tool in (tools.minimap2, tools.samtools):
                        Path(tool).chmod(0o755)
                    if failed:
                        with self.assertRaises(subprocess.CalledProcessError) as exc:
                            align_reads(files, root / "ref.fa", root, tools, 8, output=target)
                        self.assertEqual(exc.exception.returncode, 7 if failed == "mapper" else 9)
                        self.assertEqual(target.read_bytes(), b"previous")
                    else:
                        align_reads(files, root / "ref.fa", root, tools, 8, output=target)
                        self.assertEqual(target.read_text().splitlines()[-2:], list(map(str, files)))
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
