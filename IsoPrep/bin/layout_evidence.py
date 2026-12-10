"""Write read-level layout diagnostics from the native scanner's oriented FASTQ and audit TSV."""
import csv
import gzip
import os
import sqlite3
from collections import defaultdict
from contextlib import closing, contextmanager
from itertools import chain, zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory

from .barcode_layout import BarcodeLayout, TAG1, TAG2, TAG3
from .scan_layout import COLUMNS, batches, load_inputs


PAIR_FIELDS = ("source", "read_id", "rule", "candidate_pair", "candidate_umi_starts",
               "distinct_starts_all_candidates", "opposite_seed_reads", "opposite_seed_umis",
               "candidates_with_support", "pair_selected", "candidate_cdna", "candidate_status",
               "umi", "umi_risk", "tail_class", "insert_start", "alternate_insert_start")
TAIL_FIELDS = ("source", "read_id", "rule", "pair", "umi", "umi_pos", "umi_risk", "tail_class",
               "proc_status", "emitted", "first_run", "break_base", "break_phred", "second_run",
               "insert_start", "alternate_insert_start")


@contextmanager
def _report(target, columns):
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent) as tmp:
        work = Path(tmp)
        staged = work / 'report.tsv.gz'
        with gzip.open(staged, 'wt') as stream:
            writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
            writer.writerow(columns)
            yield work, writer
        os.replace(staged, target)


@contextmanager
def _split_rows(split, *, interrupted_only=False):
    split = Path(split)
    opener = gzip.open if split.suffix == '.gz' else open
    with opener(split, 'rt') as audit:
        reader = csv.reader(audit, delimiter='\t')
        fields = next(reader, ())
        positions = {field: index for index, field in enumerate(fields)}
        if not set(COLUMNS).issubset(positions):
            raise ValueError(f"Missing native layout columns in {split}")
        tail_index = positions['tail_class']

        def rows():
            for values in reader:
                if not values:
                    continue
                if len(values) != len(fields):
                    raise ValueError(f"Incomplete layout row in {split}")
                # A full audit can contain millions of ordinary rows; decode the
                # column names only for the records the requested report uses.
                if not interrupted_only or values[tail_index] == 'ONE_BREAK':
                    yield dict(zip(fields, values))

        yield rows()


def _records(inputs, db=None):
    sources = set()
    for source, fastq, split in inputs:
        source = str(source)
        if not source or source in sources:
            raise ValueError(f"Missing or repeated layout source {source!r}")
        sources.add(source)
        fastq, split = Path(fastq), Path(split)
        open_fastq = gzip.open if fastq.suffix == '.gz' else open
        with open_fastq(fastq, 'rt') as f, _split_rows(split) as rows:
            for record, row in zip_longest(chain.from_iterable(batches(f)), rows):
                if record is None or row is None:
                    raise ValueError(f"FASTQ and split TSV record counts differ for {source}")
                header, seq, qual = record
                if row['read_id'] != header:
                    raise ValueError(f"FASTQ and split TSV disagree at {source}/{header}")
                if db is not None:
                    rid = header.split(None, 1)[0]
                    try:
                        db.execute('INSERT INTO reads VALUES (?)', (rid,))
                    except sqlite3.IntegrityError as exc:
                        raise ValueError(f"Duplicate read ID {rid!r} across layout inputs") from exc
                yield source, row, seq, qual


def _exact_seed(seq, row, words):
    if (row['proc_status'] != 'OK' or row['tail_class'] != 'EXACT10' or row['rule'] != 'EXACT_TAGS'
            or row['cb1_status'] != 'EXACT' or row['cb2_status'] != 'EXACT'):
        return None
    window = seq[:120].upper()
    hit = window.find(TAG1)
    starts = []
    while hit >= 0:
        b1 = hit + len(TAG1)
        t2 = b1 + 10
        b2 = t2 + len(TAG2)
        t3 = b2 + 10
        if window.startswith(TAG2, t2) and window.startswith(TAG3, t3):
            starts.append((b1, b2, t3 + len(TAG3)))
        hit = window.find(TAG1, hit+1)
    if len(starts) != 1:
        return None
    b1, b2, u = starts[0]
    first, second = window[b1:b1+10], window[b2:b2+10]
    umi = seq[u:u+10].upper()
    if (first in words and second in words and row['cb1_corr'] == first and row['cb2_corr'] == second
            and (row['cb1_pos'], row['cb2_pos'], row['umi_pos']) == (str(b1), str(b2), str(u))
            and row['umi'] == umi and len(umi) == 10 and set(umi) <= set("ACGT")
            and seq[u+10:u+20].upper() == 'T'*10 and row['insert_start']
            and u+20 <= int(row['insert_start']) < len(seq)):
        return first+second, umi
    return None


def write_pair_evidence(inputs, whitelist, valid_list, outdir, sample, tail_mode, strict_umi):
    """Select a tied pair when only it has outside evidence (at least two distinct UMIs)."""
    words, labels = load_inputs(Path(whitelist), Path(valid_list) if valid_list else None)
    caller = BarcodeLayout(words, valid_pairs=None if labels is None else labels.keys(), tail_mode=tail_mode)
    original_pairs = caller.pairs
    target = Path(outdir) / f'{sample}.pair_evidence.tsv.gz'
    with _report(target, PAIR_FIELDS) as (work, writer), closing(sqlite3.connect(str(work / 'audit.sqlite'))) as db:
        db.execute('CREATE TABLE reads (id TEXT PRIMARY KEY) WITHOUT ROWID')
        db.execute('CREATE TABLE seeds (pair TEXT, source TEXT, umi TEXT, reads INTEGER, '
                   'PRIMARY KEY(pair, source, umi)) WITHOUT ROWID')
        db.execute('CREATE TABLE ties (source TEXT, id TEXT, seq TEXT, rule TEXT)')
        for source, row, seq, _ in _records(inputs, db):
            if row['proc_status'] == 'AMBIGUOUS_CB':
                db.execute('INSERT INTO ties VALUES (?,?,?,?)', (source, row['read_id'], seq, row['rule']))
                continue
            seed = _exact_seed(seq, row, words)
            if seed is not None:
                pair, umi = seed
                db.execute('INSERT INTO seeds VALUES (?,?,?,1) ON CONFLICT(pair,source,umi) '
                           'DO UPDATE SET reads=reads+1', (pair,source,umi))
        for source, rid, seq, rule in db.execute('SELECT source,id,seq,rule FROM ties ORDER BY rowid'):
            native = caller.call(seq)
            if native.status != 'AMBIGUOUS_CB' or native.rule != rule:
                raise ValueError(f"Cannot reproduce native tied call for {source}/{rid}")
            candidates = defaultdict(list)
            for pair, start in native.tied_candidates:
                candidates[pair].append(start)
            starts = {start for pair, start in native.tied_candidates}
            counts = {}
            for pair in candidates:
                counts[pair] = db.execute('SELECT coalesce(sum(reads),0), count(DISTINCT umi) '
                                          'FROM seeds WHERE pair=? AND source<>?', (pair,source)).fetchone()
            supported = [p for p, (_, n) in counts.items() if n]
            selected, candidate = None, None
            if not supported:
                reason = 'NO_SUPPORT'
            elif len(supported) > 1:
                reason = 'RIVAL_SUPPORT'
            elif counts[supported[0]][1] < 2:
                reason = 'BELOW_THRESHOLD'
            else:
                selected = supported[0]
                reason = 'AMBIGUOUS_UMI'
                if len(starts) == 1:
                    caller.pairs = {selected}
                    try:
                        candidate = caller.call(seq)
                    finally:
                        caller.pairs = original_pairs
                    if candidate.cb1 + candidate.cb2 != selected or candidate.rule != rule:
                        raise ValueError(f"Cannot reproduce selected candidate for {source}/{rid}")
                    reason = candidate.status
                    if reason == 'OK' and strict_umi and candidate.umi_risk:
                        reason = 'UMI_RISK_FILTERED'
                    elif reason == 'OK' and candidate.insert_start is None:
                        reason = 'NO_INSERT'
            for pair, positions in candidates.items():
                chosen = pair == selected
                call = candidate if chosen else None
                status = reason if chosen or selected is None else 'NOT_SELECTED'
                writer.writerow((source, rid, rule, pair, ','.join(map(str,positions)), len(starts),
                                 *counts[pair], len(supported), int(chosen), int(chosen and status == 'OK'),
                                 status, call.umi if call else None, int(call.umi_risk) if call and call.umi else None,
                                 call.tail_class if call else None, call.insert_start if call else None,
                                 call.alternate_insert_start if call else None))
    return target


def write_tail_audit(inputs, outdir, sample):
    """Report every supported interrupted tail, including reads withheld by strict UMI filtering."""
    target = Path(outdir) / f'{sample}.tail_breaks.tsv.gz'
    with _report(target, TAIL_FIELDS) as (_, writer):
        for source, _, split in inputs:
            with _split_rows(split, interrupted_only=True) as rows:
                for row in rows:
                    u, cut, alt, phred = (int(row[c]) for c in ('umi_pos','insert_start',
                                                                'alternate_insert_start','break_phred'))
                    first, second = cut-(u+10), alt-cut-1
                    if not (u >= 0 and 2 <= first <= 9 and second >= 10-first
                            and row['break_base'] in ('A','C','G') and 0 <= phred <= 93):
                        raise ValueError(f"Invalid interrupted-tail evidence for {source}/{row['read_id']}")
                    writer.writerow((source, row['read_id'], row['rule'], row['cb1_corr']+row['cb2_corr'],
                                     row['umi'], u, row['umi_risk'], row['tail_class'], row['proc_status'],
                                     int(row['proc_status']=='OK'), first, row['break_base'], phred,
                                     second, cut, alt))
    return target
