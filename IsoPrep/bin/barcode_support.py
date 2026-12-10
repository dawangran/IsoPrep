"""Held-out evidence from unchanged barcode pairs and exact tails."""
import gzip
import re
import shutil
import sqlite3
import subprocess
from contextlib import closing, contextmanager
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from zlib import crc32

from .barcode_layout import TAG1, TAG2, TAG3
from .scan_layout import batches

_LAYOUT = re.compile(re.escape(TAG1) + '(.{10})' + re.escape(TAG2) + '(.{10})' + re.escape(TAG3))
_NON_T = re.compile('[^Tt]')
_BASES = frozenset('ACGT')


def _seed(sequence, words, labels, strict_umi):
    window = sequence[:120].upper()
    match = _LAYOUT.search(window)
    if match is None:
        return None
    a, b = match.groups()
    if a not in words or b not in words:
        return None
    pair = a + b
    if labels is not None and pair not in labels:
        return None
    # A second exact geometry excludes this read even when its barcode is unknown.
    if _LAYOUT.search(window, match.start() + 1) is not None:
        return None
    u = match.end()
    if u + 20 >= len(sequence) or sequence[u+10:u+20].upper() != 'TTTTTTTTTT':
        return None
    umi = sequence[u:u+10].upper()
    if not _BASES.issuperset(umi) or (strict_umi and umi.endswith('T')):
        return None
    if _NON_T.search(sequence, u+20) is None:
        return None
    return pair, umi


class SupportLookup:
    """Count distinct UMIs outside the caller's group, capped at two."""
    def __init__(self, path, source):
        uri = Path(path).resolve().as_uri() + '?mode=ro&immutable=1'
        self.db = sqlite3.connect(uri, uri=True)
        row = self.db.execute('SELECT grp FROM sources WHERE name=?', (source,)).fetchone()
        if row is None:
            self.db.close()
            raise ValueError(f"Unknown FASTQ in barcode evidence: {source}")
        self.source_group = row[0]
        self.count = lru_cache(maxsize=32768)(self._count)

    def group(self, header):
        if self.source_group != -1:
            return self.source_group
        return crc32(header.split(None, 1)[0].encode()) & 1

    def _count(self, pair, group):
        first = None
        for umi, second in self.db.execute('SELECT umi1,umi2 FROM support WHERE pair=? AND grp!=?', (pair, group)):
            if second is not None or (first is not None and first != umi):
                return 2
            first = umi
        return int(first is not None)

    def close(self):
        self.count.cache_clear()
        self.db.close()


_UPSERT = '''INSERT INTO support(pair,grp,umi1,umi2) VALUES(?,?,?,NULL)
             ON CONFLICT(pair,grp) DO UPDATE SET umi2=excluded.umi1
             WHERE support.umi2 IS NULL AND support.umi1 != excluded.umi1'''


class _RetryWithGzip(Exception):
    """An external decoder could not consume the entire input."""


@contextmanager
def _open_seed_fastq(path, threads):
    pigz = shutil.which('pigz') if threads > 1 and path.suffix == '.gz' and path.is_file() else None
    if pigz:
        # pigz also recognizes ZIP and zlib streams. Keep gzip's input contract.
        with path.open('rb') as probe:
            if probe.read(2) != b'\x1f\x8b':
                pigz = None
    if pigz is None:
        opener = gzip.open if path.suffix == '.gz' else open
        with opener(path, 'rt') as stream:
            yield stream
        return
    # One inflate process overlaps the Python seed scan within the thread budget.
    with subprocess.Popen([pigz, '-dc', '-p', '1', '--', str(path.resolve())],
                          stdout=subprocess.PIPE, text=True) as child:
        try:
            with child.stdout as stream:
                yield stream
        except BaseException:
            child.terminate()
            raise
        if child.wait():
            # Python gzip can read zero padding between concatenated members
            # that pigz reports as trailing data. Replay from a clean index.
            raise _RetryWithGzip()


def build_support(inputs, words, labels, db_path, strict_umi=False, threads=1):
    """Atomically publish the sample index after checking input read IDs."""
    inputs = list(inputs)
    if not inputs or len({name for name, _ in inputs}) != len(inputs):
        raise ValueError('Expected distinct source names for barcode evidence')
    try:
        return _build_support(inputs, words, labels, db_path, strict_umi, threads)
    except _RetryWithGzip:
        return _build_support(inputs, words, labels, db_path, strict_umi, 1)


def _build_support(inputs, words, labels, db_path, strict_umi, threads):
    dest = Path(db_path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent, prefix='barcode-evidence-') as folder:
        index = Path(folder) / 'support.sqlite'
        with closing(sqlite3.connect(str(index))) as db, closing(sqlite3.connect('')) as seen:
            # The disk-backed ID index is private to this build and discarded on close.
            for con in (db, seen):
                con.execute('PRAGMA journal_mode=OFF')
                con.execute('PRAGMA synchronous=OFF')
                con.execute('PRAGMA cache_size=-32768')
            seen.execute('CREATE TABLE ids (id TEXT PRIMARY KEY) WITHOUT ROWID')
            db.execute('CREATE TABLE sources (name TEXT PRIMARY KEY, grp INTEGER NOT NULL) WITHOUT ROWID')
            db.execute('CREATE TABLE support (pair TEXT, grp INTEGER, umi1 TEXT NOT NULL, umi2 TEXT, '
                       'PRIMARY KEY(pair,grp)) WITHOUT ROWID')
            for number, (source, fastq) in enumerate(inputs):
                group = number if len(inputs) > 1 else -1
                db.execute('INSERT INTO sources VALUES (?,?)', (source, group))
                path = Path(fastq)
                with _open_seed_fastq(path, threads) as stream:
                    for batch in batches(stream, size=1024):
                        ids = []
                        seeds = []
                        for header, seq, _ in batch:
                            seed = _seed(seq, words, labels, strict_umi)
                            # Within one FASTQ a repeated ID always stays in the
                            # same CRC group. Only duplicate seeds could inflate evidence.
                            if seed is None and group == -1:
                                continue
                            rid = header.split(None, 1)[0]
                            ids.append((rid,))
                            if seed:
                                bucket = group if group != -1 else crc32(rid.encode()) & 1
                                seeds.append((seed[0], bucket, seed[1]))
                        try:
                            seen.executemany('INSERT INTO ids VALUES (?)', ids)
                        except sqlite3.IntegrityError as exc:
                            raise ValueError(f'Duplicate read ID in barcode evidence inputs: {source}') from exc
                        db.executemany(_UPSERT, seeds)
            db.commit()
        index.replace(dest)
    return dest
