import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from IsoPrep.bin.barcode_layout import TAG1, TAG2, TAG3
from IsoPrep.bin.barcode_support import _ReadIDs, build_support


LEFT = 'AACACTCTCC'
RIGHT = 'CTTCGACCAA'
SEED = TAG1 + LEFT + TAG2 + RIGHT + TAG3 + 'AGAGAGAGAA' + 'TTTTTTTTTTG'
WORDS = {LEFT, RIGHT}


class ReadIDTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        self.db = self.work / 'index.sqlite'

    def fastq(self, source, rows):
        path = self.work / (source + '.fq')
        with path.open('w') as stream:
            for header, seq in rows:
                stream.write(f'@{header}\n{seq}\n+\n{"I" * len(seq)}\n')
        return source, path

    def test_multiple_merge_levels_and_atomic_failure(self):
        a = self.fastq('a', [('x', SEED), ('xy', 'N'), ('x1', SEED), ('a', 'N')])
        b = self.fastq('b', [('b', 'N'), ('XY', 'N'), ('z', SEED), ('xx', 'N')])
        build_support([a, b], WORDS, None, self.db)
        expected = self.db.read_bytes()
        with patch.object(_ReadIDs, 'max_rows', 1), patch.object(_ReadIDs, 'fan_in', 2):
            build_support([a, b], WORDS, None, self.db)
            self.assertEqual(self.db.read_bytes(), expected)
            c = self.fastq('c', [('unrelated', 'N'), ('xy other description', 'N')])
            with self.assertRaisesRegex(ValueError, 'Duplicate read ID in barcode evidence inputs: c'):
                build_support([a, b, c], WORDS, None, self.db)
        self.assertEqual(self.db.read_bytes(), expected)
        self.assertFalse(list(self.work.glob('barcode-evidence-*')))

    def test_single_input_only_compares_seeds_and_checks_partial_run(self):
        a = self.fastq('a', [('same', SEED), ('same', 'N'), ('same', 'N')])
        build_support([a], WORDS, None, self.db)
        a = self.fastq('a', [('same', SEED), ('two', SEED), ('same\tcomment', SEED)])
        with patch.object(_ReadIDs, 'max_rows', 2):
            with self.assertRaisesRegex(ValueError, 'Duplicate read ID in barcode evidence inputs: a'):
                build_support([a], WORDS, None, self.db)

    def test_byte_limit_and_repeated_id_without_spilling(self):
        a = self.fastq('first', [('x' * 1024, 'N')])
        b = self.fastq('second', [('x' * 1024 + ' again', SEED)])
        for limit in [128, 1 << 20]:
            with self.subTest(limit=limit), patch.object(_ReadIDs, 'max_bytes', limit):
                with self.assertRaisesRegex(ValueError, 'Duplicate read ID in barcode evidence inputs: second'):
                    build_support([a, b], WORDS, None, self.db)
                self.assertFalse(self.db.exists())
