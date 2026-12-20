"""Held-out evidence from unchanged barcode pairs and exact tails."""
import gzip
import heapq
import re
import shutil
import sqlite3
import subprocess
from contextlib import ExitStack, closing, contextmanager
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from zlib import crc32

try:
    # Optional in a standalone installation, bundled with cutadapt in the image.
    from isal import igzip_threaded
except ImportError:
    igzip_threaded = None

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


class _ReadIDs:
    """Check full IDs with bounded sorted runs instead of random disk inserts."""
    max_rows = 250_000
    max_bytes = 12 << 20
    fan_in = 32

    def __init__(self, folder, inputs):
        self.folder = Path(folder)
        self.sources = [source for source, _ in inputs]
        # A FASTQ ID ends at the first whitespace, so tab and LF are unambiguous.
        # Sorting the fixed-width suffix also orders repeated IDs by input file.
        width = len(str(len(inputs)))
        self.suffix = [f'\t{i:0{width}d}\n'.encode() for i in range(len(inputs))]
        self.rows = []
        self.size = 0
        self.runs = []

    def add(self, rid, number):
        row = rid.encode() + self.suffix[number]
        self.rows.append(row)
        self.size += len(row)
        if len(self.rows) >= self.max_rows or self.size >= self.max_bytes:
            self._flush()

    def _flush(self):
        self.rows.sort()
        path = self.folder / f'ids-{len(self.runs)}'
        with path.open('wb', buffering=1 << 20) as stream:
            stream.writelines(self.rows)
        self.runs.append(path)
        self.rows.clear()
        self.size = 0

    @staticmethod
    @contextmanager
    def _merged(paths, pending=()):
        with ExitStack() as stack:
            streams = [stack.enter_context(p.open('rb', buffering=512 << 10)) for p in paths]
            yield heapq.merge(*streams, pending)

    def _check(self, rows):
        previous = None
        for row in rows:
            rid, number = row.rsplit(b'\t', 1)
            if rid == previous:
                source = self.sources[int(number)]
                raise ValueError(f'Duplicate read ID in barcode evidence inputs: {source}')
            previous = rid

    def finish(self):
        # The final partial run is already resident. Avoid writing and rereading it.
        self.rows.sort()
        if not self.runs:
            return self._check(self.rows)
        level = 0
        while len(self.runs) > self.fan_in:
            merged = []
            for i in range(0, len(self.runs), self.fan_in):
                batch = self.runs[i:i+self.fan_in]
                output = self.folder / f'merge-{level}-{i}'
                with self._merged(batch) as rows, output.open('wb', buffering=1 << 20) as stream:
                    stream.writelines(rows)
                merged.append(output)
                for path in batch:
                    path.unlink()
            self.runs = merged
            level += 1
        with self._merged(self.runs, self.rows) as rows:
            self._check(rows)


class _RetryWithGzip(Exception):
    """An external decoder could not consume the entire input."""


@contextmanager
def _open_seed_fastq(path, threads):
    """Read text FASTQ, preserving gzip validation and the single-thread replay path."""
    compressed = threads > 1 and path.suffix == '.gz' and path.is_file()
    if compressed and igzip_threaded is not None:
        with igzip_threaded.open(path, 'rt') as stream:
            yield stream
        return
    pigz = shutil.which('pigz') if compressed else None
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
    # pigz 2.6 needs verbose mode to signal ignored zero-padded gzip members.
    with subprocess.Popen([pigz, '-v', '-dc', '-p', '1', '--', str(path.resolve())],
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
        seen = _ReadIDs(folder, inputs)
        with closing(sqlite3.connect(str(index))) as db:
            db.execute('PRAGMA journal_mode=OFF')
            db.execute('PRAGMA synchronous=OFF')
            db.execute('PRAGMA cache_size=-32768')
            db.execute('CREATE TABLE sources (name TEXT PRIMARY KEY, grp INTEGER NOT NULL) WITHOUT ROWID')
            db.execute('CREATE TABLE support (pair TEXT, grp INTEGER, umi1 TEXT NOT NULL, umi2 TEXT, '
                       'PRIMARY KEY(pair,grp)) WITHOUT ROWID')
            for number, (source, fastq) in enumerate(inputs):
                group = number if len(inputs) > 1 else -1
                db.execute('INSERT INTO sources VALUES (?,?)', (source, group))
                path = Path(fastq)
                with _open_seed_fastq(path, threads) as stream:
                    for batch in batches(stream, size=1024):
                        seeds = []
                        for header, seq, _ in batch:
                            seed = _seed(seq, words, labels, strict_umi)
                            # Within one FASTQ a repeated ID always stays in the
                            # same CRC group. Only duplicate seeds could inflate evidence.
                            if seed is None and group == -1:
                                continue
                            rid = header.split(None, 1)[0]
                            seen.add(rid, number)
                            if seed:
                                bucket = group if group != -1 else crc32(rid.encode()) & 1
                                seeds.append((seed[0], bucket, seed[1]))
                        db.executemany(_UPSERT, seeds)
            seen.finish()
            db.commit()
        index.replace(dest)
    return dest
