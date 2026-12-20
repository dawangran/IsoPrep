import json
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from IsoPrep import reference_index as ri


class ReferenceIndexTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.ref = self.root / "reference with space.fa"
        self.ref.write_text(">synthetic\n" + "ACGT" * 50 + "\n")
        self.target = self.root / "output"
        self.exe = "minimap2"
        self.fake_mmi = struct.pack("<4sIIIII", b"MMI\x02", 5, 14, 14, 1, 0) + b"body"
        self.mock_version = patch.object(ri.subprocess, "check_output", return_value="2.24-r1122")

    def fake_build(self, command, check):
        self.assertTrue(check)
        self.assertEqual(command[:7], ["minimap2", "-t", "4", "-x", "splice", "-k14", "-w5"])
        self.assertEqual(command[-1], str(self.ref.resolve()))
        Path(command[command.index("-d")+1]).write_bytes(self.fake_mmi)

    def choose(self, **options):
        return ri.alignment_reference(self.ref, self.exe, 4, **options)

    def test_cache_reuse_and_distinct_reference(self):
        with self.mock_version, patch.object(ri.subprocess, "run", side_effect=self.fake_build) as build:
            first = self.choose(cache=self.target)
            self.assertEqual(first, self.choose(cache=self.target))
            self.assertEqual(first, self.choose(index=first))
            self.assertEqual(build.call_count, 1)
            self.ref.write_bytes(self.ref.read_bytes().replace(b"ACGT", b"TCGT", 1))
            with self.assertRaisesRegex(ValueError, "reference_sha256"):
                self.choose(index=first)
            self.assertNotEqual(first, self.choose(cache=self.target))
            self.assertEqual(build.call_count, 2)

    def test_relocated_files_version_settings_and_corruption(self):
        with self.mock_version as version, patch.object(ri.subprocess, "run", side_effect=self.fake_build):
            index = self.choose(cache=self.target)
            original = index.with_suffix(".mmi.json")
            manifest = self.root / "detached metadata.json"
            original.rename(manifest)
            self.assertEqual(self.choose(index=index, manifest=manifest), index)
            version.return_value = "2.31-r1302"
            with self.assertRaisesRegex(ValueError, "minimap2"):
                self.choose(index=index, manifest=manifest)
            version.return_value = "2.24-r1122"
            valid = manifest.read_text()
            data = json.loads(valid)
            data["options"][2] = "-k15"
            manifest.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "options"):
                self.choose(index=index, manifest=manifest)
            manifest.write_text(valid)
            index.write_bytes(self.fake_mmi[:-1] + b"X")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                self.choose(index=index, manifest=manifest)
            index.write_bytes(self.fake_mmi[:8] + struct.pack("<I", 15) + self.fake_mmi[12:])
            with self.assertRaisesRegex(ValueError, "k=14"):
                self.choose(index=index, manifest=manifest)

    def test_failed_index_build_never_publishes(self):
        with self.mock_version, patch.object(ri.subprocess, "run", side_effect=subprocess.CalledProcessError(1, "mm")):
            with self.assertRaises(subprocess.CalledProcessError):
                self.choose(cache=self.target)
        self.assertFalse(list(self.target.iterdir()))

    def test_no_cache_by_default_and_invalid_combinations(self):
        with patch.object(ri.subprocess, "check_output") as version:
            self.assertEqual(self.choose(), self.ref)
            with self.assertRaisesRegex(ValueError, "requires"):
                self.choose(manifest=self.target)
            with self.assertRaisesRegex(ValueError, "either"):
                self.choose(cache=self.target, index=self.target)
            version.assert_not_called()

    @unittest.skipUnless(shutil.which("minimap2"), "requires minimap2")
    def test_build_cli_and_read_native_index(self):
        with patch.object(sys, "argv", ["isoprep-index", "--ref", str(self.ref),
                                        "--out-dir", str(self.target), "--threads", "1"]):
            ri.main()
        path = self.target / "genome.mmi"
        self.assertEqual(path, self.choose(index=path))
        self.assertEqual(json.loads((self.target / "genome.mmi.json").read_text())["options"],
                         ["-x", "splice", "-k14", "-w5"])
