"""Audit exact-layout two-substitution barcode candidates against held-out exact seeds."""
import csv
import sqlite3
import zlib
from contextlib import closing
from functools import lru_cache
from pathlib import Path

from .barcode_layout import BASES, TAG1, BarcodeLayout, _tail_bounds
from .layout_evidence import _exact_seed, _records, _report
from .scan_layout import load_inputs


FIELDS = ("source", "read_id", "cb1_raw", "cb2_raw", "candidate_pair", "corrected_half",
          "umi", "umi_pos", "umi_risk", "tail_class", "insert_start",
          "support_basis", "outside_seed_umis_capped_at_2", "supported")
TIE_FIELDS = ("candidate_basis", "nearest_edit2_pairs", "hamming2_pairs")


def _edit2_words(raw, index, unique_only=False):
    """Enumerate nearest two-edit whitelist words, including insertion/deletion rivals."""
    if raw in index or len(raw) != 10 or any(b not in BASES for b in raw):
        return ()
    candidates = set()
    for i, original in enumerate(raw):
        left, right = raw[:i], raw[i+1:]
        # Two length-10 words differing by an insertion and a deletion share a 9-mer.
        candidates.update(index.get(left + right, ()))
        for base in BASES:
            if base != original:
                candidates.update(index.get(left + base + right, ()))
        if unique_only and len(candidates) > 1:
            return ()
    return tuple(sorted(candidates))


def _hamming2(raw, word):
    return sum(a != b for a, b in zip(raw, word)) == 2


def _unique_hamming2(raw, index):
    """Require a single nearest word at edit distance two, reachable by substitutions."""
    words = _edit2_words(raw, index, unique_only=True)
    if words and _hamming2(raw, words[0]):
        return words[0]
    return None


def _geometry(seq, caller, strict_umi):
    window = seq[:120].upper()
    ends = []
    start = window.find(TAG1)
    while start >= 0:
        ends.append((start + len(TAG1), 0))
        start = window.find(TAG1, start + 1)
    layouts = caller._layouts(window, ends, False)
    layout = next(layouts, None)
    if layout is None or next(layouts, None) is not None:
        return None
    b1, e1, b2, e2, u, _ = layout
    first, second = window[b1:e1], window[b2:e2]
    if len(first) != 10 or len(second) != 10 or (first in caller.words) == (second in caller.words):
        return None
    umi = seq[u:u+10].upper()
    if len(umi) != 10 or any(b not in BASES for b in umi):
        return None
    risk = umi.endswith('T')  # TAG3 is exact in every eligible layout.
    if strict_umi and risk:
        return None
    tail, cut, _ = _tail_bounds(seq, u, caller.tail_mode)
    if cut is None or cut >= len(seq):
        return None
    half = 2 if first in caller.words else 1
    return first, second, half, umi, u, int(risk), tail, cut


def _candidate(seq, caller, correct, strict_umi):
    geometry = _geometry(seq, caller, strict_umi)
    if geometry is None:
        return None
    first, second, half, *rest = geometry
    word = correct(second if half == 2 else first)
    if word is None:
        return None
    pair = first + word if half == 2 else word + second
    if caller.pairs is not None and pair not in caller.pairs:
        return None
    return first, second, pair, half, *rest


def _evidence_pairs(seq, caller, correct, strict_umi):
    """Return every nearest pair if at least one can explain two substitutions."""
    geometry = _geometry(seq, caller, strict_umi)
    if geometry is None:
        return None
    first, second, half, *rest = geometry
    raw = second if half == 2 else first
    words = correct(raw)
    if not any(_hamming2(raw, word) for word in words):
        return None
    pairs = tuple(first + word if half == 2 else word + second for word in words)
    # A supplied valid-list filters native seed calls. Evidence for excluded
    # rivals would be missing, so it cannot be used to resolve this read.
    if caller.pairs is not None and any(pair not in caller.pairs for pair in pairs):
        return None
    return first, second, pairs, half, *rest


def _exclusive_h2(candidates, hamming, support):
    """Return the sole supported Hamming-2 candidate among all nearest words or pairs."""
    winner = None
    for candidate in candidates:
        count = support(candidate)
        if count:
            if count < 2 or candidate not in hamming or winner is not None:
                return None
            winner = candidate
    return winner


def _heldout_winner(pairs, observed, group, outside):
    """Select a unique Hamming-2 winner; any outside evidence for a rival vetoes it."""
    if len(pairs) == 1:
        return pairs[0], outside(pairs[0], group), ("unique_edit2", 1, 1)
    hamming = {pair for pair in pairs if _hamming2(observed, pair)}
    winner = _exclusive_h2(pairs, hamming, lambda pair: outside(pair, group))
    if winner is not None:
        return winner, 2, ("heldout_edit2_tie", len(pairs), len(hamming))
    return None


def write_rescue_evidence(inputs, whitelist, valid_list, outdir, sample, tail_mode="one-break",
                          strict_umi=False, resolve_ties=False):
    """Write proposed CBs and held-out support without changing FASTQ, BAM or native counts."""
    words, labels = load_inputs(Path(whitelist), Path(valid_list) if valid_list else None)
    caller = BarcodeLayout(words, valid_pairs=labels, tail_mode=tail_mode)
    if resolve_ties:
        classify, lookup = _evidence_pairs, _edit2_words
        fields = FIELDS + TIE_FIELDS
    else:
        classify, lookup = _candidate, _unique_hamming2
        fields = FIELDS
    correct = lru_cache(maxsize=8192)(lambda raw: lookup(raw, caller.index))
    inputs = tuple(inputs)
    groups = {str(source): i for i, (source, _, _) in enumerate(inputs)}
    single = len(inputs) == 1
    basis = "opposite_read_half" if single else "other_fastq"
    target = Path(outdir) / f'{sample}.rescue_evidence.tsv.gz'
    with _report(target, fields) as (work, writer), closing(sqlite3.connect(str(work / 'support.sqlite'))) as db:
        db.execute('CREATE TABLE contributing_ids(id TEXT PRIMARY KEY) WITHOUT ROWID')
        db.execute('CREATE TABLE wanted(pair TEXT PRIMARY KEY) WITHOUT ROWID')
        db.execute('CREATE TABLE seeds(pair TEXT, grp INTEGER, umi TEXT, PRIMARY KEY(pair,grp,umi)) WITHOUT ROWID')
        pending, seeds = work / 'candidates.tsv', work / 'seed_observations.tsv'
        # The only pass over the long FASTQ writes short candidate records and seed triples.
        with pending.open('w', newline='') as out, seeds.open('w') as seed_out:
            rows = csv.writer(out, delimiter='\t', lineterminator='\n')
            for source, row, seq, _ in _records(inputs):
                if row['proc_status'] == 'NO_MATCH' and row['rule'] == 'EXACT_TAGS':
                    candidate = classify(seq, caller, correct, strict_umi)
                    if candidate is None:
                        continue
                    seed = None
                else:
                    seed = _exact_seed(seq, row, words)
                    if seed is None:
                        continue
                    if strict_umi and seed[1].endswith('T'):
                        continue
                    if caller.pairs is not None and seed[0] not in caller.pairs:
                        continue
                rid = row['read_id']
                read_id = rid.split(None, 1)[0]
                # Reused IDs must not transfer evidence between FASTQs, or turn
                # conflicting observations of one read into two distinct UMIs.
                try:
                    db.execute('INSERT INTO contributing_ids VALUES (?)', (read_id,))
                except sqlite3.IntegrityError as exc:
                    raise ValueError(f"Duplicate contributing read ID {read_id!r} across layout inputs") from exc
                group = zlib.crc32(read_id.encode('utf-8')) & 1 if single else groups[source]
                if seed is None:
                    if resolve_ties:
                        first, second, pairs, *rest = candidate
                        rows.writerow((group, source, rid, first, second, ','.join(pairs), *rest))
                        db.executemany('INSERT OR IGNORE INTO wanted VALUES (?)', ((pair,) for pair in pairs))
                    else:
                        rows.writerow((group, source, rid, *candidate))
                        db.execute('INSERT OR IGNORE INTO wanted VALUES (?)', (candidate[2],))
                else:
                    seed_out.write(f'{seed[0]}\t{group}\t{seed[1]}\n')
        # Only evidence for potential rescues enters the index. Two distinct UMIs
        # per pair and group suffice to determine the capped union outside a group.
        @lru_cache(maxsize=8192)
        def wanted(pair):
            return db.execute('SELECT 1 FROM wanted WHERE pair=?', (pair,)).fetchone() is not None

        with seeds.open() as seed_in:
            for line in seed_in:
                pair, group, umi = line.rstrip('\n').split('\t')
                if wanted(pair):
                    db.execute('INSERT OR IGNORE INTO seeds SELECT ?,?,? WHERE NOT EXISTS '
                               '(SELECT 1 FROM seeds WHERE pair=? AND grp=? LIMIT 1 OFFSET 1)',
                               (pair, group, umi, pair, group))

        @lru_cache(maxsize=8192)
        def outside(pair, group):
            return len(db.execute('SELECT DISTINCT umi FROM seeds WHERE pair=? AND grp<>? LIMIT 2',
                                  (pair, group)).fetchall())

        with pending.open(newline='') as out:
            for group, source, rid, first, second, pair, *rest in csv.reader(out, delimiter='\t'):
                if resolve_ties:
                    decision = _heldout_winner(pair.split(','), first + second, group, outside)
                    if decision is None:
                        continue
                    pair, n, extra = decision
                else:
                    n, extra = outside(pair, group), ()
                writer.writerow((source, rid, first, second, pair, *rest, basis, n, int(n == 2), *extra))
    return target
