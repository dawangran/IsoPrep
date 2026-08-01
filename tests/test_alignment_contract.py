import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

from IsoPrep.config import ToolPaths
from IsoPrep.stages import align_reads


class AlignmentContractTests(unittest.TestCase):
    def test_alignment_preserves_fastq_qname_without_pisa(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            fastq = root / "tagged.fastq.gz"
            reference = root / "reference.fa"
            tools = ToolPaths(minimap2="mm2", samtools="st", python="py")

            with mock.patch("IsoPrep.stages.run_cmd") as run_cmd:
                output = align_reads(fastq, reference, root, tools, threads=8)

            self.assertEqual(output, root / "02.align/aln.cDNA.sorted.bam")
            run_cmd.assert_called_once()
            command = run_cmd.call_args.args[0]
            self.assertIn("mm2 -t 8 -ax splice", command)
            self.assertIn(str(fastq), command)
            self.assertIn("| st sort -@4 -O BAM -o", command)
            self.assertNotIn("PISA", command)
            self.assertNotIn("sam2bam", command)
            self.assertNotIn("samtools view", command)

    def test_pisa_is_not_a_runtime_tool(self):
        self.assertFalse(hasattr(ToolPaths(), "pisa"))


if __name__ == "__main__":
    unittest.main()
