"""Evidence builds must agree across available gzip decoders."""
import gzip
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from IsoPrep.bin import barcode_support as support
from IsoPrep.bin.barcode_layout import TAG1, TAG2, TAG3

LEFT, RIGHT = 'AACACTCTCC', 'CTTCGACCAA'
WORDS = {LEFT, RIGHT}


def block(read_id, umi):
    seq = TAG1 + LEFT + TAG2 + RIGHT + TAG3 + umi + 'TTTTTTTTTTG'
    return gzip.compress(f'@{read_id} desc\r\n{seq}\r\n+\r\n{"I" * len(seq)}\r\n'.encode())


class FastSupportTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.first = self.root / 'part 1.fq.gz'
        self.second = self.root / 'part 2.fq.gz'
        self.db = self.root / 'evidence.db'
        self.inputs = [('a', self.first), ('b', self.second)]
        self.a = block('seed1', 'AGAGAGAGAA')
        self.b = block('seed2', 'AGAGAGAGAC')
        self.first.write_bytes(self.a + bytes(16) + self.b)
        self.second.write_bytes(gzip.compress(b''))

    def build(self, threads):
        support.build_support(self.inputs, WORDS, None, self.db, threads=threads)
        return self.db.read_bytes()

    def test_decoder_selection(self):
        with patch.object(support, 'igzip_threaded') as decoder:
            decoder.open.side_effect = gzip.open
            expected = self.build(1)
            decoder.open.assert_not_called()
            self.assertEqual(self.build(2), expected)
            self.assertEqual(decoder.open.call_count, 2)

    def test_padded_members_and_atomic_failures(self):
        expected = self.build(1)
        for decoder in (support.igzip_threaded, None):
            with self.subTest(decoder=decoder), patch.object(support, 'igzip_threaded', decoder):
                self.first.write_bytes(self.a + bytes(16) + self.b)
                self.assertEqual(self.build(8), expected)
                lookup = support.SupportLookup(self.db, 'b')
                try:
                    self.assertEqual(lookup.count(LEFT + RIGHT, lookup.group('target')), 2)
                finally:
                    lookup.close()
                corrupt = bytearray(self.b)
                corrupt[-8] ^= 1
                for bad in (self.b[:-4], corrupt):
                    self.first.write_bytes(self.a + bad)
                    with self.assertRaises((EOFError, OSError, ValueError)):
                        self.build(8)
                    self.assertEqual(self.db.read_bytes(), expected)
                self.first.write_bytes(self.a + self.a)
                with self.assertRaisesRegex(ValueError, 'Duplicate read ID'):
                    self.build(8)
                self.assertEqual(self.db.read_bytes(), expected)
