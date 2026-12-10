"""Count unique-CB reads with uncertain UMI/tail by agreement of two internal gene alignments."""
import argparse
from collections import Counter, defaultdict, namedtuple
import csv
from contextlib import ExitStack
import fcntl
import gzip
from itertools import chain, zip_longest
import os
from pathlib import Path
import re
import struct
import subprocess
import tempfile

if __package__:
    from .scan_layout import batches
else:
    from scan_layout import batches


CUTS = (120, 150)
BIN = 8192
BASES = frozenset("ACGT")
ATTRIBUTES = re.compile(r'(?:^|;\s*)\s*(gene_id|gene_name)\s+"([^"]+)"')
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
SAM_READ_ID = re.compile(r"[!-?A-~]{1,250}\Z")
Alignment = namedtuple("Alignment", "status mapq chrom strand start0 end0 aligned_bp gene")
READ_COLS = ("source", "read_id", "cb", "rejection", "oriented_length")
READ_HEADER = (*READ_COLS, *(f"cut{n}_{k}" for n in CUTS for k in Alignment._fields),
               "decision", "gene", "gene_symbol")
COUNT_HEADER = ("cb", "gene", "gene_symbol", "reads")


def open_text(path):
    return gzip.open(path, "rt") if path.suffix.lower() == ".gz" else path.open()


def query_id(rid, ordinal):
    # Keep valid names (minimap2 uses them to break ties). Arbitrary FASTQ IDs
    # still round-trip to the audit even when SAM cannot represent them.
    return rid if SAM_READ_ID.fullmatch(rid) else f"isoprep_cb_only_{ordinal}"


def index_options(reference, work):
    """Use minimap2's split-index merge only when a prebuilt index contains multiple parts."""
    with reference.open("rb") as f:
        magic = f.read(4)
        if magic != b"MMI\x02":
            # Build FASTA targets as one index in this invocation. Very large
            # references can use a prebuilt multipart MMI to bound mapper RAM.
            return ["-I", "1000G"]
        # mm_idx_dump (minimap2/index.c) stores contig metadata, position and
        # hash arrays per minimizer bucket, then the 4-bit reference sequence.
        try:
            _, _, bucket_bits, contigs, flags = struct.unpack("=5I", f.read(20))
            if bucket_bits > 30:
                raise ValueError(f"Invalid minimap2 bucket count in {reference}")
            if flags & 2:
                raise ValueError(f"{reference}: minimap2 index lacks the sequence needed for alignment")
            bases = 0
            for _ in range(contigs):
                name_len, = struct.unpack("B", f.read(1))
                f.seek(name_len, os.SEEK_CUR)
                size, = struct.unpack("=I", f.read(4))
                bases += size
            for _ in range(1 << bucket_bits):
                positions, = struct.unpack("=I", f.read(4))
                f.seek(8 * positions, os.SEEK_CUR)
                hashes, = struct.unpack("=I", f.read(4))
                f.seek(16 * hashes, os.SEEK_CUR)
            f.seek(4 * ((bases+7)//8), os.SEEK_CUR)
        except struct.error as exc:
            raise ValueError(f"Truncated minimap2 index: {reference}") from exc
        if f.tell() == os.fstat(f.fileno()).st_size:
            return []
        if f.read(4) != magic:
            raise ValueError(f"Invalid minimap2 index boundary in {reference}")
        return ["--split-prefix", str(work / "indexpart")]


def exon_index(gtf):
    """Index the union of each gene's annotated exons in zero-based half-open intervals."""
    spans = defaultdict(set)
    symbols = {}
    with open_text(gtf) as src:
        for line_no, line in enumerate(src, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{gtf}:{line_no}: expected nine GTF columns")
            if fields[2] != "exon":
                continue
            attrs = dict(ATTRIBUTES.findall(fields[8]))
            gene = attrs.get("gene_id")
            start, end = int(fields[3])-1, int(fields[4])
            if not gene or not 0 <= start < end:
                raise ValueError(f"{gtf}:{line_no}: expected an exon interval with a gene_id")
            spans[fields[0], gene].add((start, end))
            if "gene_name" in attrs:
                symbols.setdefault(gene, attrs["gene_name"])
    if not spans:
        raise ValueError(f"No exon records in {gtf}")
    bins = defaultdict(list)
    contigs = set()
    for (chrom, gene), exons in spans.items():
        contigs.add(chrom)
        merged = []
        for start, end in sorted(exons):
            if merged and start <= merged[-1][1]:
                merged[-1][1] = max(end, merged[-1][1])
            else:
                merged.append([start, end])
        for start, end in merged:
            for i in range(start // BIN, (end-1) // BIN + 1):
                bins[chrom, i].append((max(start, i*BIN), min(end, (i+1)*BIN), gene))
    return bins, symbols, contigs


def stage_inputs(inputs, meta, fastq, targets):
    """Stream each scanner audit with its oriented FASTQ. Only eligible suffixes go to minimap2."""
    writer = csv.writer(meta, delimiter="\t", lineterminator="\n")
    seen_sources = set()
    seen_fastq = set()
    suffixes = 0
    ordinal = 0
    for source, reads, audit in inputs:
        source, reads, audit = str(source), Path(reads), Path(audit)
        if not source or source in seen_sources or reads.resolve() in seen_fastq:
            raise ValueError(f"Empty or duplicate input shard: {source!r} ({reads})")
        seen_sources.add(source)
        seen_fastq.add(reads.resolve())
        if targets.intersection((reads.resolve(), audit.resolve())):
            raise ValueError("CB-only outputs would overwrite an input")
        with open_text(reads) as fq, open_text(audit) as tsv:
            split = csv.DictReader(tsv, delimiter="\t")
            required = {"read_id", "cb1_corr", "cb2_corr", "proc_status"}
            if not required.issubset(split.fieldnames or ()):
                raise ValueError(f"{audit}: expected native layout scanner columns")
            seen_candidates = set()
            for record, row in zip_longest(chain.from_iterable(batches(fq)), split):
                if record is None or row is None or row["read_id"] != record[0]:
                    raise ValueError(f"{source}: oriented FASTQ and barcode audit are out of sync")
                if row["proc_status"] not in ("NO_POLYT", "AMBIGUOUS_UMI"):
                    continue
                cb1, cb2 = row["cb1_corr"], row["cb2_corr"]
                if not cb1 or not cb2 or len(cb1) != 10 or len(cb2) != 10 or set(cb1+cb2) - BASES:
                    raise ValueError(f"{audit}: missing or invalid unique CB for {row['read_id']}")
                header, seq, qual = record
                rid = header.split()[0]
                if rid in seen_candidates:
                    raise ValueError(f"{source}: duplicate candidate read ID {rid}")
                seen_candidates.add(rid)
                writer.writerow((source, rid, cb1+cb2, row["proc_status"], len(seq)))
                name = query_id(rid, ordinal)
                ordinal += 1
                for cut in CUTS:
                    if len(seq) > cut:
                        fastq.write(f"@{name}/{cut}\n{seq[cut:]}\n+\n{qual[cut:]}\n")
                        suffixes += 1
    return suffixes


def alignment(flag, chrom, pos, mapq, cigar, bins):
    if flag & 4:
        return Alignment("unmapped", mapq, "", "", "", "", 0, "")
    cursor = pos
    aligned = 0
    overlaps = Counter()
    for raw_n, op in CIGAR.findall(cigar):
        n = int(raw_n)
        if op in "M=X":
            aligned += n
            if mapq >= 20:
                for i in range(cursor // BIN, (cursor+n-1) // BIN + 1):
                    for start, end, gene in bins.get((chrom, i), ()):
                        overlap = min(end, cursor+n) - max(start, cursor)
                        if overlap > 0:
                            overlaps[gene] += overlap
        if op in "M=XDN":
            cursor += n
    gene = ""
    status = "low_mapq"
    if mapq >= 20:
        passing = [g for g, bp in overlaps.items() if bp >= 20 and 2*bp >= aligned]
        if len(passing) == 1:
            status, gene = "assigned", passing[0]
        else:
            status = "multi_gene" if passing else "insufficient_exonic_overlap"
    return Alignment(status, mapq, chrom, "-" if flag & 16 else "+", pos, cursor, aligned, gene)


def primaries(proc, bins, annotation_contigs):
    contigs = set()
    for line in proc.stdout:
        if line.startswith("@"):
            if line.startswith("@SQ\t"):
                contigs.update(f[3:] for f in line.rstrip("\n").split("\t")[1:] if f.startswith("SN:"))
            continue
        name, flags, chrom, pos, mapq, cigar = line.split("\t", 6)[:6]
        flag = int(flags)
        if not flag & (256 | 2048):
            yield name, alignment(flag, chrom, int(pos)-1, int(mapq), cigar, bins)
    if proc.wait():
        raise subprocess.CalledProcessError(proc.returncode, proc.args)
    if not annotation_contigs.intersection(contigs):
        raise ValueError("The GTF and minimap2 reference share no contig names")


def decide(a, b):
    if "too_short" in (a.status, b.status):
        return "too_short"
    if "unmapped" in (a.status, b.status):
        return "unmapped"
    if min(a.mapq, b.mapq) < 20:
        return "low_mapq"
    if a.chrom != b.chrom or a.strand != b.strand or max(a.start0,b.start0) >= min(a.end0,b.end0):
        return "different_locus"
    if not a.gene or not b.gene:
        return "no_unique_gene_in_both"
    return "stable" if a.gene == b.gene else "different_gene"


def quantify(meta, calls, symbols, reads, counts):
    tally = Counter()
    read_rows = csv.writer(reads, delimiter="\t", lineterminator="\n")
    read_rows.writerow(READ_HEADER)
    for ordinal, row in enumerate(csv.reader(meta, delimiter="\t")):
        source, rid, cb, rejection, length = row
        pair = []
        for cut in CUTS:
            if int(length) <= cut:
                pair.append(Alignment("too_short", 0, "", "", "", "", 0, ""))
                continue
            record = next(calls, None)
            if record is None or record[0] != f"{query_id(rid, ordinal)}/{cut}":
                raise ValueError(f"Missing or out-of-order primary alignment for {source}/{rid}/{cut}")
            pair.append(record[1])
        decision = decide(*pair)
        gene = pair[0].gene if decision == "stable" else ""
        if gene:
            tally[cb, gene] += 1
        read_rows.writerow((*row, *pair[0], *pair[1], decision, gene, symbols.get(gene, gene)))
    if next(calls, None) is not None:
        raise ValueError("Unexpected extra primary alignment from minimap2")
    count_rows = csv.writer(counts, delimiter="\t", lineterminator="\n")
    count_rows.writerow(COUNT_HEADER)
    count_rows.writerows((cb, gene, symbols.get(gene, gene), n) for (cb, gene), n in sorted(tally.items()))


def run_cb_only(inputs, reference, gtf, outdir, sample, threads):
    """Return (read audit, gene-by-CB read counts) for the sample's oriented FASTQ/audit shards."""
    reference, gtf, outdir = Path(reference), Path(gtf), Path(outdir)
    if not sample or Path(sample).name != sample or threads < 1:
        raise ValueError("Expected a sample name without path separators and a positive thread count")
    for path in (reference, gtf):
        if not path.is_file():
            raise FileNotFoundError(path)
    outdir.mkdir(parents=True, exist_ok=True)
    targets = tuple(outdir / f"{sample}.cb_only.{suffix}.tsv.gz" for suffix in ("reads", "gene_counts"))
    resolved = {p.resolve() for p in targets}
    if resolved.intersection((reference.resolve(), gtf.resolve())) or any(p.is_dir() for p in targets):
        raise ValueError("Invalid CB-only output destination")
    with tempfile.TemporaryDirectory(prefix=".cb-only-", dir=outdir) as tmp:
        work = Path(tmp)
        meta, reads = work / "candidates.tsv", work / "suffixes.fastq"
        with meta.open("w") as manifest, reads.open("w") as fastq:
            n = stage_inputs(inputs, manifest, fastq, resolved)
        staged = [work / p.name for p in targets]
        with ExitStack() as stack:
            reader = stack.enter_context(meta.open())
            out = [stack.enter_context(gzip.open(p, "wt", compresslevel=3)) for p in staged]
            if n:
                bins, symbols, contigs = exon_index(gtf)
                cmd = ["minimap2", "-t", str(threads), "-ax", "splice", "-k14", "--secondary=no",
                       "--eqx", "-C5", "-p", "0.9", "-G", "200k", "-Y",
                       *index_options(reference, work), str(reference), str(reads)]
                with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
                    try:
                        quantify(reader, primaries(proc, bins, contigs), symbols, *out)
                    except BaseException:
                        proc.stdout.close()
                        if proc.poll() is None:
                            proc.terminate()
                        raise
            else:
                quantify(reader, iter(()), {}, *out)
        # Serialize publication of the two files if separate jobs target the same sample.
        dir_fd = os.open(outdir, os.O_RDONLY)
        try:
            fcntl.flock(dir_fd, fcntl.LOCK_EX)
            for source, target in zip(staged, targets):
                os.replace(source, target)
        finally:
            os.close(dir_fd)
    return targets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", nargs=3, action="append", required=True,
                        metavar=("SOURCE", "ORIENTED_FASTQ", "SPLIT_TSV"))
    for option in ("reference", "gtf", "outdir"):
        parser.add_argument("--"+option, type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    run_cb_only(args.input, args.reference, args.gtf, args.outdir, args.sample, args.threads)


if __name__ == "__main__":
    main()
