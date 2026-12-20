"""Call dual cell barcodes and write the oriented cDNA insert in a single pass."""
import argparse
import csv
import gzip
import io
import locale
import multiprocessing as mp
import os
import sys
import tempfile
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from pathlib import Path

# ISA-L is optional. It supplies standard gzip members readable by minimap2.
try:
    from isal import igzip as fast_gzip
except ImportError:
    fast_gzip = gzip


if __package__:
    from .barcode_layout import BarcodeLayout, TAIL_MODES
else:  # The pipeline can invoke the bundled script directly.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from IsoPrep.bin.barcode_layout import BarcodeLayout, TAIL_MODES


COLUMNS = ("read_id", "cb1_raw", "cb1_pos", "cb1_corr", "cb1_status",
           "cb2_raw", "cb2_pos", "cb2_corr", "cb2_status", "umi", "umi_pos",
           "umi_status", "umi_risk", "insert_start", "rule", "anchor_edits", "proc_status",
           "tail_class", "alternate_insert_start", "break_base", "break_phred")


def load_inputs(whitelist, valid_list):
    words = set()
    with whitelist.open() as stream:
        for line_no, line in enumerate(stream, 1):
            word = line.strip().upper()
            if not word:
                continue
            if len(word) != 10 or set(word) - set("ACGT"):
                raise ValueError(f"{whitelist}:{line_no}: expected one 10-base A/C/G/T barcode")
            words.add(word)
    if not words:
        raise ValueError("Empty barcode whitelist")
    if valid_list is None:
        return words, None
    labels = {}
    with valid_list.open() as stream:
        for line_no, line in enumerate(stream, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) < 2:
                raise ValueError(f"{valid_list}:{line_no}: expected barcode and cell label")
            pair, label = fields[0].upper(), fields[1]
            if len(pair) != 20 or pair[:10] not in words or pair[10:] not in words:
                raise ValueError(f"{valid_list}:{line_no}: unknown barcode pair {pair!r}")
            if pair in labels and label != labels[pair]:
                raise ValueError(f"{valid_list}:{line_no}: conflicting labels for {pair}")
            labels[pair] = label
    return words, labels


def batches(stream, size=128):
    batch = []
    for header in stream:
        name = header.rstrip("\r\n")
        seq = stream.readline().rstrip("\r\n")
        plus = stream.readline()
        qual = stream.readline().rstrip("\r\n")
        if not (name.startswith("@") and name[1:].split() and plus.startswith("+")
                and seq and len(seq) == len(qual)):
            raise ValueError(f"Malformed FASTQ record {name[:80]!r}")
        batch.append((name[1:], seq, qual))
        if len(batch) == size:
            yield batch
            batch = []
    if batch:
        yield batch


correction = support = None


def _close_support():
    global correction, support
    if support is not None:
        support.close()
    correction = support = None


def _open_support(support_db, source, resolve_supported_ties=False):
    global support, correction
    from IsoPrep.bin.barcode_correction import EvidenceCorrection
    from IsoPrep.bin.barcode_support import SupportLookup
    support = SupportLookup(support_db, source)
    correction = EvidenceCorrection(caller, support.count, strict, resolve_supported_ties)


def initialize(words, labels, sample, strict_umi, tail_mode="one-break", support_db=None, source=None,
               resolve_supported_ties=False):
    global caller, cell_labels, sample_name, strict
    _close_support()
    caller = BarcodeLayout(words, valid_pairs=None if labels is None else labels.keys(), tail_mode=tail_mode)
    cell_labels = labels
    sample_name = sample
    strict = strict_umi
    if support_db is not None:
        _open_support(support_db, source, resolve_supported_ties)


def call_batch(records, tail_rows_only=False):
    tab = io.StringIO()
    writer = csv.writer(tab, delimiter="\t", lineterminator="\n")
    output = []
    counts = Counter()
    for header, seq, qual in records:
        result = caller.call(seq)
        if correction is not None and result.rule == "EXACT_TAGS" and (
                result.status == "NO_MATCH" or
                (result.status == "OK" and "SUB1" in (result.cb1_status, result.cb2_status))):
            result = correction.apply(seq, result, support.group(header))
        status = result.status
        pair = (result.cb1 or "") + (result.cb2 or "")
        start = result.insert_start
        if status == "OK":
            if strict and result.umi_risk:
                status = "UMI_RISK_FILTERED"
            elif start is None or start >= len(seq):
                status = "NO_INSERT"
        if status == "OK":
            tokens = header.split(None, 1)
            tag = f"{tokens[0]}|||CB:Z:{pair}|||UR:Z:{result.umi}"
            if cell_labels is not None:
                tag += f"|||DB:Z:{sample_name}_{cell_labels[pair]}"
            if len(tokens) == 2:
                tag += " " + tokens[1]
            output.append(f"@{tag}\n{seq[start:]}\n+\n{qual[start:]}\n")
        counts["INPUT"] += 1
        counts["CB_ASSIGNED"] += len(pair) == 20
        counts["FASTQ_OUTPUT"] += status == "OK"
        counts["STATUS_" + status] += 1
        if result.tail_class:
            counts[f"TAIL_{result.tail_class}_SUPPORTED"] += 1
            counts[f"TAIL_{result.tail_class}_EMITTED"] += status == "OK"
        if len(pair) == 20:
            counts["RULE_" + result.rule] += 1
            counts["UMI_RISK_FLAGGED"] += bool(result.umi_risk)
        broken = result.tail_class == "ONE_BREAK"
        if tail_rows_only and not broken:
            continue
        writer.writerow((header, result.cb1_raw, result.cb1_start, result.cb1, result.cb1_status,
                         result.cb2_raw, result.cb2_start, result.cb2, result.cb2_status,
                         result.umi, result.umi_start, result.umi_status, int(bool(result.umi_risk)), start,
                         result.rule, ",".join(map(str, result.anchor_edits or ())), status,
                         result.tail_class, result.alternate_insert_start, seq[start].upper() if broken else None,
                         ord(qual[start])-33 if broken else None))
    return tab.getvalue(), "".join(output), counts


def _worker_batch(records, tail_rows_only, gzip_encoding):
    details, fastq, counts = call_batch(records, tail_rows_only)
    if gzip_encoding is not None:
        # Independent gzip members can be appended in input order. This moves
        # compression off the input reader and reduces the size of IPC results.
        if os.linesep != "\n":
            fastq = fastq.replace("\n", os.linesep)
        fastq = fast_gzip.compress(fastq.encode(gzip_encoding), compresslevel=1, mtime=0) if fastq else b""
    return details, fastq, counts


def process(stream, args, init_args, gzip_encoding=None):
    tail_rows_only = getattr(args, "tail_rows_only", False)
    if args.threads == 1:
        initialize(*init_args)
        for chunk in batches(stream):
            yield call_batch(chunk, tail_rows_only)
        return
    # Limit in-flight full reads. Executor.map can eagerly consume an entire FASTQ.
    # On fork platforms the workers can inherit the read-only index. With spawn
    # build it once per process instead of serializing it with each chunk.
    context = mp.get_context()
    if context.get_start_method() == "fork":
        initialize(*init_args[:5])
        pool_args = {"initializer": _open_support, "initargs": init_args[5:]} if init_args[5:] else {}
    else:
        pool_args = {"initializer": initialize, "initargs": init_args}
    with ProcessPoolExecutor(args.threads, mp_context=context, **pool_args) as pool:
        pending = deque()
        for chunk in batches(stream):
            pending.append(pool.submit(_worker_batch, chunk, tail_rows_only, gzip_encoding))
            if len(pending) >= 2 * args.threads:
                yield pending.popleft().result()
        for job in pending:
            yield job.result()


def run(args):
    if args.threads < 1:
        raise ValueError("--threads must be positive")
    if args.valid_list and not args.sample:
        raise ValueError("--sample is required with --valid-list")
    if args.sample and any(c.isspace() for c in args.sample):
        raise ValueError("Sample names in FASTQ tags cannot contain whitespace")
    words, labels = load_inputs(args.whitelist, args.valid_list)
    targets = (args.out_tsv, args.out_cdna, Path(str(args.out_tsv) + ".summary.txt"),
               Path(str(args.out_cdna) + ".summary.txt"))
    inputs = (args.fastq, args.whitelist, args.valid_list, getattr(args, "support_db", None))
    destinations = {p.resolve() for p in targets}
    if len(destinations) != len(targets) or destinations.intersection(v.resolve() for v in inputs if v):
        raise ValueError("Input and output paths must be distinct")
    with ExitStack() as stack:
        temp = []
        for target in targets:
            target.parent.mkdir(parents=True, exist_ok=True)
            directory = stack.enter_context(tempfile.TemporaryDirectory(dir=target.parent))
            temp.append(Path(directory) / target.name)
        counts = Counter(INPUT=0, FASTQ_OUTPUT=0, CB_ASSIGNED=0,
                         TAIL_EXACT10_SUPPORTED=0, TAIL_EXACT10_EMITTED=0,
                         TAIL_ONE_BREAK_SUPPORTED=0, TAIL_ONE_BREAK_EMITTED=0)
        init_args = (words, labels, args.sample, args.strict_umi, getattr(args, "tail_mode", "one-break"))
        db = getattr(args, "support_db", None)
        source_name = getattr(args, "support_source", None)
        resolve_ties = getattr(args, "resolve_supported_ties", False)
        supported = getattr(args, "supported_correction", False) or resolve_ties
        if (db is None) != (source_name is None) or (db is not None and not supported):
            raise ValueError("A shared support database and its source name require --supported-correction")
        if supported:
            if db is None:
                from IsoPrep.bin.barcode_support import build_support
                source_name = args.fastq.name
                db = temp[2].parent / "support.sqlite"
                build_support([(source_name, args.fastq)], words, labels, db,
                              strict_umi=args.strict_umi, threads=args.threads)
            init_args += (db, source_name, resolve_ties)
            counts.update(RULE_SUB2_UNIQUE=0, RULE_SUB2_UMI_SUPPORTED=0, STATUS_H1_CONFLICT=0)
            if resolve_ties:
                counts["RULE_SUB2_MULTI_SUPPORTED"] = 0
            if args.threads == 1:
                stack.callback(_close_support)
        open_input = fast_gzip.open if args.fastq.suffix == ".gz" else open
        gzip_encoding = None
        if targets[1].suffix == ".gz" and args.threads > 1:
            gzip_encoding = locale.getpreferredencoding(False)
            cdna = temp[1].open("wb")
        elif targets[1].suffix == ".gz":
            cdna = fast_gzip.open(temp[1], "wt", compresslevel=1)
        else:
            cdna = temp[1].open("w")
        with cdna, temp[0].open("w") as tab, open_input(args.fastq, "rt") as source:
            tab.write("\t".join(COLUMNS) + "\n")
            for details, fastq, stats in process(source, args, init_args, gzip_encoding):
                tab.write(details)
                cdna.write(fastq)
                counts.update(stats)
            if gzip_encoding is not None and not counts["FASTQ_OUTPUT"]:
                cdna.write(gzip.compress(b"", compresslevel=1, mtime=0))
        temp[2].write_text("".join(f"{key}\t{counts[key]}\n" for key in sorted(counts)))
        temp[3].write_text(f"OUT_KEPT\t{counts['FASTQ_OUTPUT']}\n")
        for source, target in zip(temp, targets):
            os.replace(source, target)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("fastq", "whitelist", "out-tsv", "out-cdna"):
        parser.add_argument("--" + flag, required=True, type=Path)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--valid-list", type=Path)
    parser.add_argument("--sample")
    parser.add_argument("--supported-correction", action="store_true",
                        help="Enable unique two-substitution correction and the held-out barcode conflict check")
    parser.add_argument("--resolve-supported-ties", action="store_true",
                        help="Apply --supported-correction and emit tied two-substitution calls with "
                             "exclusive held-out UMI support for the full pair")
    parser.add_argument("--support-db", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--support-source", help=argparse.SUPPRESS)
    parser.add_argument("--strict-umi", action="store_true", help="Withhold UMI calls flagged for boundary risk")
    parser.add_argument("--tail-rows-only", action="store_true",
                        help="Write only interrupted-tail rows to --out-tsv; still count and process every read")
    parser.add_argument("--tail-mode", choices=TAIL_MODES, default="one-break",
                        help="Require contiguous 10T (exact10) or also accept one A/C/G within "
                             "11 anchored bases beginning with TT (one-break, default)")
    counts = run(parser.parse_args())
    print(f"Input: {counts['INPUT']}, CB assigned: {counts['CB_ASSIGNED']}, cDNA output: {counts['FASTQ_OUTPUT']}")


if __name__ == "__main__":
    main()
