import gzip
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from IsoPrep.config import AdapterModel, Defaults, ToolPaths
from IsoPrep.runner import parse_cutadapt_summary
from IsoPrep.stages import cutadapt_stage


class OrientationTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.input = self.root / "reads.fq"
        self.model = AdapterModel()
        prefix = self.model.model.split(";")[0].replace("N", "A")
        self.input.write_text("".join(
            f"@read{n}\n{seq}\n+\n{'I' * len(seq)}\n"
            for n, seq in enumerate((prefix + "ACGT" * 100 + self.model.tso,
                                     prefix + "TGCA" * 100))))

    def fake_tools(self, cut_code=0, clip_code=0):
        cut = self.root / "cut tool.py"
        cut.write_text(
            "import sys\n"
            "assert sys.argv[sys.argv.index('-o') + 1] == '-'\n"
            "print('Total reads processed: 2', file=sys.stderr)\n"
            "print('Reads written (passing filters): 2', file=sys.stderr)\n"
            "print('@retained\\nACGT\\n+\\nIIII')\n"
            f"sys.exit({cut_code})\n")
        clip = self.root / "clip tool.py"
        clip.write_text(
            "import sys, gzip\n"
            "args = sys.argv\n"
            "assert args[args.index('--fastq') + 1] == '-'\n"
            "assert args[args.index('--out-tsv') + 1] == '/dev/null'\n"
            "assert args[args.index('--emit-only-hit') + 1] == '1'\n"
            "with gzip.open(args[args.index('--out-trim-fastq') + 1], 'wb') as f:\n"
            "    f.write(sys.stdin.buffer.read())\n"
            "print('[STAT] reads=2, trimmed_written=1', file=sys.stderr)\n"
            f"sys.exit({clip_code})\n")
        return ToolPaths(cutadapt=shlex.join([sys.executable, str(cut)]),
                         tsoclip=shlex.join([sys.executable, str(clip)]))

    def stream(self, **codes):
        return cutadapt_stage(self.input, self.root / "working path", self.fake_tools(**codes),
                              self.model, Defaults(), 1, "only", stream=True)

    def test_pipe_keeps_qc_without_intermediate_files(self):
        fq = self.stream()
        self.assertEqual(gzip.decompress(fq.read_bytes()), b"@retained\nACGT\n+\nIIII\n")
        self.assertEqual(parse_cutadapt_summary(fq.parent), (2, 1))
        self.assertEqual({p.name for p in fq.parent.iterdir()},
                         {"model.read1_model_trim.fq.gz", "read1_model.out", "tso.out"})

    def test_each_failure_preserves_previous_outputs(self):
        folder = self.stream().parent
        for path in folder.iterdir():
            path.write_bytes(b"previous")
        for code, status in (("cut_code", 7), ("clip_code", 8)):
            with self.subTest(code=code):
                with self.assertRaises(subprocess.CalledProcessError) as error:
                    self.stream(**{code: status})
                self.assertEqual(error.exception.returncode, status)
                self.assertEqual(len(list(folder.iterdir())), 3)
                self.assertTrue(all(p.read_bytes() == b"previous" for p in folder.iterdir()))

    @unittest.skipUnless(shutil.which("cutadapt") and shutil.which("tsoclip"),
                         "requires cutadapt and TSOclip")
    def test_native_full_and_partial_reads(self):
        for mode in ("only", "all"):
            with self.subTest(mode=mode):
                args = (ToolPaths(), self.model, Defaults(), 2, mode)
                normal = cutadapt_stage(self.input, self.root / "normal", *args)
                streamed = cutadapt_stage(self.input, self.root / "streamed", *args, stream=True)
                self.assertTrue((normal.parent / "model.read1_model.fq.gz").is_file())
                self.assertTrue((normal.parent / "hits.tsv").is_file())
                self.assertEqual(gzip.decompress(normal.read_bytes()), gzip.decompress(streamed.read_bytes()))
                self.assertEqual(parse_cutadapt_summary(normal.parent),
                                 parse_cutadapt_summary(streamed.parent))
                self.assertEqual(parse_cutadapt_summary(streamed.parent), (2, 1 if mode == "only" else 2))
