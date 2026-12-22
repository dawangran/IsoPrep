#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Single-sample multi-FASTQ preprocessing and coordinate-sorted BAM output."""

from __future__ import annotations

import argparse
from collections import Counter
import os
import re
import shutil
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path
from multiprocessing import Pool
from tempfile import TemporaryDirectory
from typing import Optional, Tuple

from .logging import setup_logger
from .reference_index import alignment_reference
from .utils import safe_mkdir, symlink_force, run_cmd
from .config import ToolPaths, AdapterModel, Defaults, ShardedParams
from . import stages

logger = setup_logger(__name__)

# -------------------- helpers: io / names --------------------
def _read_text(path: Path) -> str:
    if not path or not path.exists():
        return ""
    try:
        return path.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        return ""

def fastq_basename(fq_path: Path) -> str:
    """Robust FASTQ basename: *.fastq.gz / *.fq.gz / *.fastq / *.fq -> stem without extensions."""
    name = fq_path.name
    for suf in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if name.endswith(suf):
            return name[: -len(suf)]
    # fallback: strip .gz if present, then last extension
    base = os.path.splitext(name)[0]
    base = os.path.splitext(base)[0]
    return base

# -------------------- helpers: parse summaries / counters --------------------
def parse_cutadapt_summary(bc_dir: Path) -> Tuple[int, int]:
    """Parse raw/full-length read counts from cutadapt and tsoclip outputs.

    Priority:
    - `01.barcode/read1_model.out`: `Total reads processed` for raw count.
    - `01.barcode/read1_model.out`: `Reads written (...)` as first full-length fallback.
    - `01.barcode/tso.out`: `trimmed_written=<N>` as preferred retained-read source.
    """
    raw = full_len = 0

    read1_out = bc_dir / "read1_model.out"
    txt = _read_text(read1_out)
    if txt:
        m_raw = re.search(r"Total reads processed:\s+([\d,]+)", txt)
        if m_raw:
            raw = int(m_raw.group(1).replace(",", ""))

        # cutadapt summary fallback, e.g. "Reads written (passing filters): 123"
        m_written = re.search(r"Reads written(?: \([^)]*\))?:\s+([\d,]+)", txt)
        if m_written:
            full_len = int(m_written.group(1).replace(",", ""))

    retain_out = bc_dir / "tso.out"
    t2 = _read_text(retain_out)
    if t2:
        m_done = re.search(r"trimmed_written=([\d,]+)", t2)
        if m_done:
            full_len = int(m_done.group(1).replace(",", ""))

    return raw, full_len
def parse_scan_summary(bc_dir: Path, scan_name: str = "split.tsv") -> int:
    """Parse corrected barcode read count from scan summary outputs."""
    p = bc_dir / (scan_name + ".summary.txt")
    txt = _read_text(p)
    if txt:
        m = re.search(r"^FASTQ_OUTPUT\s+(\d+)", txt, flags=re.M)
        if not m:
            m = re.search(r"^CORR_BOTH_OK\s+(\d+)", txt, flags=re.M)
        if m:
            return int(m.group(1))
    else:
        # Fallback: some runs only preserve stdout logs.
        for f in (bc_dir / "scan_cb_umi.log", bc_dir / scan_name):
            if f.is_file():
                with f.open(encoding="utf-8", errors="ignore") as stream:
                    for line in stream:
                        m = re.search(r"FASTQ output:\s*([\d,]+)", line)
                        if m:
                            return int(m.group(1).replace(",", ""))
    return 0


def parse_addcb_summary(bc_dir: Path) -> int:
    """Parse kept-read count from add_cb_umi summary files."""
    # Match lines like: OUT_KEPT(joined)    399
    pat = re.compile(r"^OUT_KEPT(?:\(joined\))?\s+(\d+)", flags=re.M)

    # Try default naming first.
    candidates = [bc_dir / "model.retain.mask.drc.merge.valid.fq.gz.summary.txt"]
    # Then include wildcard candidates.
    candidates += [p for p in sorted(bc_dir.glob("*.summary.txt")) if p not in candidates]

    for p in candidates:
        txt = _read_text(p)
        if not txt:
            continue
        m = pat.search(txt)
        if m:
            return int(m.group(1))
    return 0


def count_bam_reads(bam: Path, tools: ToolPaths, unique_only: bool = True, threads: int = 1) -> int:
    """Count mapped reads with samtools.
    If unique_only=True, count only primary alignments (exclude secondary/supplementary/unmapped)."""
    # 2308 = unmapped(4) + secondary(256) + supplementary(2048)
    cmd = [tools.samtools, "view", "-c", "-F", "2308" if unique_only else "4",
           "-@", str(min(4, threads - 1)), str(bam)]
    return int(subprocess.check_output(cmd, text=True).strip())


def orient_fastq(fq, sample_dir, tools, model, df, threads, fullength, stream=False):
    tmpdir = sample_dir / "tmp" / fastq_basename(fq)
    safe_mkdir(tmpdir)
    return stages.cutadapt_stage(fq, tmpdir, tools, model, df, threads, fullength, stream)


def _run_tasks(function, tasks, procs):
    if procs > 1:
        with Pool(processes=procs) as pool:
            return pool.starmap(function, tasks)
    return [function(*task) for task in tasks]


def process_one_fastq(
    fq: Path, sample_dir: Path, sample: str, ref_fasta: Path, whitelist: Path,
    valid_list: Path, tools: ToolPaths, model: AdapterModel,
    df: Defaults, threads: int, final_dir: Path, fullength: str,
    barcode_mode: str = "layout", strict_umi: bool = False, tail_mode: str = "one-break",
    tail_rows_only: bool = False, joint_alignment: bool = False, stream: bool = False,
    retain: Optional[Path] = None, support_db: Optional[Path] = None,
    resolve_supported_ties: bool = False
) -> Path:
    """
    Return tagged cDNA for joint alignment, or a BAM link for per-file processing.
    """
    fq = fq.resolve()
    fq_basename = fastq_basename(fq)
    tmpdir = sample_dir / "tmp" / fq_basename
    safe_mkdir(tmpdir)

    if retain is None:
        logger.info(f"[{sample}/{fq.name}] 1) cutadapt")
        retain = orient_fastq(fq, sample_dir, tools, model, df, threads, fullength, stream)

    if barcode_mode == "layout":
        shared = {"support_db": support_db, "support_source": fq_basename} if support_db is not None else {}
        if resolve_supported_ties:
            shared["resolve_supported_ties"] = True
        merged_fq = stages.scan_layout(retain, tmpdir, whitelist, valid_list, sample, threads,
                                      strict_umi, tail_mode, tail_rows_only, **shared)
    else:
        logger.info(f"[{sample}/{fq.name}] legacy barcode scan and read-ID join")
        r1, r2 = stages.seqkit_slice(retain, tmpdir, tools, model, threads)
        _, r1_flt = stages.scan_cb_umi(r1, tmpdir, whitelist, threads, tools)
        merged_fq = stages.add_cb_umi(r1_flt, r2, tmpdir, sample, valid_list, model, tools)

    if joint_alignment:
        # The compact tail report reads only the decision table. Full audits
        # and CB-only analysis still need the oriented FASTQ.
        if tail_rows_only and retain == tmpdir / "01.barcode" / "model.read1_model_trim.fq.gz":
            retain.unlink()
        return merged_fq

    logger.info(f"[{sample}/{fq.name}] 5) align and write CB/UR and optional DB as BAM tags")
    aligned_bam = stages.align_reads(merged_fq, ref_fasta, tmpdir, tools, threads)

    # link per-FASTQ BAM into final_dir
    target = final_dir / f"{sample}.{fq_basename}.qname.bam"
    symlink_force(aligned_bam, target)
    run_cmd(f"{tools.samtools} index -@ {max(1, threads//2)} {target}")
    return target

# -------------------- post-hoc QC aggregator (file parsing, robust paths) --------------------
def aggregate_qc_from_tmp(sample_dir: Path, tools: ToolPaths, debug: bool = False,
                          fastq_dirs=None, scan_name: str = "split.tsv",
                          sample_bam: Optional[Path] = None, threads: int = 1) -> Tuple[int, int, int, int, int]:
    """
    Scan each FASTQ subdirectory under ``sample_dir/tmp`` and aggregate:
      raw (cutadapt #1; read1_model.out)
      full_len (cutadapt #1; read1_model.out; fallback to tso.out)
      bc_corrected (split.tsv.summary.txt: FASTQ_OUTPUT preferred, fallback CORR_BOTH_OK)
      valid (*.summary.txt: KEPT)
      aligned_mapped (samtools view -c -F 2308 on the sample or per-file BAMs)
    Compatible directory names: ``01.barcode`` or ``barcode``; ``02.align`` or ``align``;
    and fallback to ``rglob`` search when needed.
    Also logs parsed QC per FASTQ subdirectory; when ``debug=True`` it logs source file paths.
    """
    tmp_root = sample_dir / "tmp"
    if not tmp_root.exists():
        logger.warning(f"[QC] tmp directory not found: {tmp_root}")
        return 0, 0, 0, 0, 0

    total_raw = total_full = total_corr = total_valid = total_aln = 0

    directories = fastq_dirs if fastq_dirs is not None else (d for d in tmp_root.iterdir() if d.is_dir())
    for fq_dir in sorted(directories):
        # --- barcode dir ---
        bc_candidates = [fq_dir / "01.barcode", fq_dir / "barcode"]
        bc_dir = next((p for p in bc_candidates if p.exists()), None)
        if bc_dir is None:
            got = list(fq_dir.rglob("read1_model.out"))
            bc_dir = got[0].parent if got else None

        # --- align dir ---
        aln_candidates = [fq_dir / "02.align", fq_dir / "align"]
        aln_dir = next((p for p in aln_candidates if p.exists()), None)

        raw = full_len = corr = valid = aln = 0

        if bc_dir is None:
            logger.warning(f"[QC] barcode dir not found under: {fq_dir}")
        else:
            # cutadapt
            r, f = parse_cutadapt_summary(bc_dir)
            if debug:
                logger.info(f"[QC-debug] {fq_dir.name} cutadapt: {(bc_dir/'read1_model.out')} -> raw={r}, full_len={f}")
            raw += r; full_len += f

            # scan_cb_umi
            c = parse_scan_summary(bc_dir, scan_name)
            if debug:
                logger.info(f"[QC-debug] {fq_dir.name} scan: {bc_dir / (scan_name + '.summary.txt')} -> bc_corrected={c}")
            corr += c

            # add_cb_umi
            v = parse_addcb_summary(bc_dir)
            if debug:
                logger.info(f"[QC-debug] {fq_dir.name} add_cb: search in {bc_dir} -> valid={v}")
            valid += v

        # aligned BAM
        aln_bam = None
        if sample_bam is not None:
            # Ignore stale per-file alignments left by a previous debug run.
            pass
        elif aln_dir:
            cand = aln_dir / "aln.cDNA.bam"
            if cand.exists():
                aln_bam = cand
            else:
                cands = sorted(aln_dir.glob("*.bam"))
                if cands:
                    aln_bam = cands[0]
        else:
            cands = sorted(fq_dir.rglob("*.bam"))
            if cands:
                aln_bam = cands[0]

        if aln_bam:
            a = count_bam_reads(aln_bam, tools, unique_only=True)
            if debug:
                logger.info(f"[QC-debug] {fq_dir.name} align: {aln_bam} -> aligned_mapped={a}")
            aln += a
        elif sample_bam is None:
            logger.warning(f"[QC] aligned BAM not found under: {aln_dir or fq_dir}")

        # summary log: QC for each FASTQ subdirectory
        logger.info(
            f"[QC] {fq_dir.name}: raw={raw}, full_len={full_len}, "
            f"bc_corrected={corr}, valid={valid}" + (f", aligned_mapped={aln}" if sample_bam is None else "")
        )

        total_raw   += raw
        total_full  += full_len
        total_corr  += corr
        total_valid += valid
        total_aln   += aln

    if sample_bam is not None:
        total_aln = count_bam_reads(sample_bam, tools, threads=threads)
        logger.info("[QC] %s: aligned_mapped=%d", sample_bam, total_aln)
    return total_raw, total_full, total_corr, total_valid, total_aln


def _resources(nfiles, threads, procs, joint):
    """With no explicit --procs, partition a single thread budget for the frontend."""
    if procs is None:
        jobs = min(nfiles, 4, max(1, threads // 4)) if joint else 1
        return jobs, threads // jobs, threads
    jobs = min(nfiles, procs)
    return jobs, threads, threads * jobs if joint else threads

# -------------------- main --------------------
def main():
    ap = argparse.ArgumentParser(
        description="IsoPrep: preprocess one library and write a sorted BAM with QC to 01.data"
    )
    ap.add_argument("--fastqs", nargs="+", required=True, help="List of FASTQ files (all belong to the same sample)")
    ap.add_argument("--sample", required=True, help="Sample ID for this run")
    ap.add_argument("--ref", required=True, help="Reference FASTA for minimap2")
    ap.add_argument("--map-index", type=Path, default=os.getenv("ISOPREP_MAP_INDEX"),
                    help="Verified splice k14 index produced by isoprep-index")
    ap.add_argument("--map-manifest", type=Path, default=os.getenv("ISOPREP_MAP_MANIFEST"),
                    help="Index metadata (default: <index>.json)")
    ap.add_argument("--index-cache", type=Path, default=os.getenv("ISOPREP_INDEX_CACHE"),
                    help="Build or reuse a validated index in this persistent directory")
    ap.add_argument("--whitelist", required=True, help="CB whitelist for scan_cb_umi")
    ap.add_argument("--valid-list", default="", help="valid.cell.tsv (optional)")
    ap.add_argument("--barcode-mode", choices=["layout", "legacy"], default="layout",
                    help="Choose layout-aware segmentation or v0.1.1 barcode calling and fixed cDNA slicing")
    ap.add_argument("--strict-umi", action="store_true",
                    help="With layout mode, withhold otherwise callable UMIs flagged for boundary risk")
    ap.add_argument("--tail-mode", choices=("one-break", "exact10"),
                    help="Layout tail gate (default one-break). Select exact10 for the rc2 gate.")
    ap.add_argument("--cb-only-gtf", type=Path, metavar="GTF",
                    help="Write separate read counts for unique CBs with uncertain UMI/tail using this exon annotation")
    ap.add_argument("--pair-evidence", action="store_true",
                    help="Audit barcode ties using exact observations in other FASTQs of this sample")
    ap.add_argument("--rescue-evidence", action="store_true",
                    help="Report exact-layout, two-substitution barcode candidates and held-out UMI support")
    ap.add_argument("--supported-correction", action="store_true",
                    help="Apply unique two-substitution correction and check one-substitution conflicts "
                         "using held-out exact observations from this sample")
    ap.add_argument("--rescue-evidence-ties", action="store_true",
                    help="Include tied two-edit candidates when only one pair has held-out UMI support. Implies --rescue-evidence")
    ap.add_argument("--resolve-supported-ties", action="store_true",
                    help="Apply --supported-correction and emit tied two-substitution calls with "
                         "exclusive held-out UMI support for the full pair")
    ap.add_argument("--fulllength", choices=["only", "all"], default="only", help="TSO filtering mode")
    ap.add_argument("--workdir", default="work", help="Working directory")
    ap.add_argument("--threads", type=int, default=16, help="Total CPU budget, or threads per FASTQ with explicit --procs")
    ap.add_argument("--procs", type=int, help="Parallel FASTQs (default: auto within --threads for compact layout runs)")
    ap.add_argument("--keep-intermediate", action="store_true",
                    help="Keep tmp/ intermediates. If not set, only final outputs in 01.data are kept.")
    ap.add_argument("--stream-orientation", action="store_true",
                    default=os.getenv("ISOPREP_STREAM_ORIENTATION") == "1",
                    help="Pipe cutadapt to stdin-enabled TSOclip in compact layout runs")
    ap.add_argument("--qc-debug", action="store_true",
                    help="Print per-FASTQ QC file paths and parsed numbers")
    # Legacy sharding parameters (currently unused; retained for CLI compatibility).
    ap.add_argument("--shards", type=int, default=ShardedParams.shards)
    ap.add_argument("--ham", type=int, default=ShardedParams.ham)
    ap.add_argument("--ratio", type=float, default=ShardedParams.ratio)
    ap.add_argument("--jitter", type=int, default=ShardedParams.jitter)
    ap.add_argument("--locus-bin", type=int, default=ShardedParams.locus_bin)
    ap.add_argument("--no-gene", action="store_true", default=False)
    ap.add_argument("--fast-h1", action="store_true", default=False)
    args = ap.parse_args()

    args.rescue_evidence = args.rescue_evidence or args.rescue_evidence_ties
    args.supported_correction = args.supported_correction or args.resolve_supported_ties
    if args.barcode_mode != "layout" and (args.strict_umi or args.tail_mode or args.cb_only_gtf
                                          or args.pair_evidence or args.rescue_evidence or args.supported_correction):
        ap.error("UMI, tail, CB-only and barcode evidence options require --barcode-mode layout")
    args.tail_mode = args.tail_mode or "one-break"
    if args.cb_only_gtf and not args.cb_only_gtf.is_file():
        ap.error(f"GTF file does not exist: {args.cb_only_gtf}")
    if args.threads < 1 or (args.procs is not None and args.procs < 1):
        ap.error("--threads and --procs must be positive")
    fastqs = [Path(f).resolve() for f in args.fastqs]
    if len({fastq_basename(f) for f in fastqs}) != len(fastqs):
        ap.error("FASTQ basenames must be distinct within a sample")
    workdir = Path(args.workdir).resolve()
    safe_mkdir(workdir)
    sample_dir = workdir / args.sample
    safe_mkdir(sample_dir)
    final_dir = sample_dir / "01.data"
    safe_mkdir(final_dir)

    tools = ToolPaths(); model = AdapterModel(); df = Defaults()
    ref = Path(args.ref).resolve()
    wl = Path(args.whitelist).resolve()
    valid_list = Path(args.valid_list).resolve() if args.valid_list else None

    # Keep original FASTQ boundaries for held-out evidence and barcode calls.
    joint = args.barcode_mode == "layout" and not args.keep_intermediate
    jobs, per_file, mapping_threads = _resources(len(fastqs), args.threads, args.procs, joint)
    try:
        mapper_ref = alignment_reference(ref, tools.minimap2, mapping_threads, index=args.map_index,
                                         manifest=args.map_manifest, cache=args.index_cache)
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        ap.error(f"Reference index validation failed: {exc}")
    stream = joint and args.stream_orientation and per_file >= 2
    logger.info("FASTQs=%d, jobs=%d, threads/file=%d, joint_alignment=%s, mapping_threads=%d, streaming=%s",
                len(fastqs), jobs, per_file, joint, mapping_threads, stream)
    tail_rows_only = (args.barcode_mode == "layout" and not
                      (args.keep_intermediate or args.pair_evidence or args.cb_only_gtf or args.rescue_evidence))
    scan_name = stages.layout_table_name(tail_rows_only)
    tasks = [(fq, sample_dir, args.sample, mapper_ref, wl, valid_list, tools, model, df, per_file, final_dir,
              args.fulllength, args.barcode_mode, args.strict_umi, args.tail_mode, tail_rows_only, joint, stream)
             for fq in fastqs]
    with ExitStack() as stack:
        if args.supported_correction:
            from .bin.barcode_support import build_support
            from .bin.scan_layout import load_inputs

            orient_tasks = [(fq, sample_dir, tools, model, df, per_file, args.fulllength, stream) for fq in fastqs]
            oriented = _run_tasks(orient_fastq, orient_tasks, jobs)
            sources = [(fastq_basename(fq), retained) for fq, retained in zip(fastqs, oriented)]
            db = Path(stack.enter_context(TemporaryDirectory(dir=sample_dir))) / "support.sqlite"
            words, labels = load_inputs(wl, valid_list)
            build_support(sources, words, labels, db, strict_umi=args.strict_umi, threads=args.threads)
            tasks = [task + (retained, db, args.resolve_supported_ties) for task, retained in zip(tasks, oriented)]
        parts = _run_tasks(process_one_fastq, tasks, jobs)

    # Joint mode maps all independently tagged cDNAs with one minimap2 process.
    # Keep per-file BAMs and the intermediate merge for legacy/debug consumers.
    final_dedup_sorted = final_dir / f"{args.sample}.bam"
    if joint:
        stages.align_reads(parts, mapper_ref, sample_dir, tools, mapping_threads, output=final_dedup_sorted)
    else:
        merged_bam = final_dir / f"{args.sample}.merged.bam"
        run_cmd(f"{tools.samtools} merge -f -@ {args.threads} -l 1 {merged_bam} "
                + " ".join(map(str, parts)))
        run_cmd(f"{tools.samtools} sort -@ {args.threads} -o {final_dedup_sorted} {merged_bam}")
    run_cmd(f"{tools.samtools} index -@ {max(1, mapping_threads//2)} {final_dedup_sorted}")

    # 3) Aggregate QC metrics across all FASTQs.
    raw, full_len, bc_corr, valid, aligned = aggregate_qc_from_tmp(
        sample_dir, tools, debug=args.qc_debug,
        fastq_dirs=[sample_dir / "tmp" / fastq_basename(f) for f in fastqs],
        scan_name=scan_name,
        sample_bam=final_dedup_sorted if joint else None, threads=mapping_threads,
    )

    qc_columns = ["sample", "raw_fastq_reads", "model_reads", "barcode_corrected_reads", "valid_reads",
                  "aligned_mapped_reads"]
    qc_values = [args.sample, raw, full_len, bc_corr, valid, aligned]

    layout_outputs = set()
    if args.barcode_mode == "layout":
        from .bin.layout_evidence import write_pair_evidence, write_tail_audit

        inputs = []
        # Keep rejection reasons even when per-read intermediates are cleaned up.
        totals = Counter()
        for fq in fastqs:
            source = fastq_basename(fq)
            folder = sample_dir / "tmp" / source / "01.barcode"
            inputs.append((source, folder / "model.read1_model_trim.fq.gz", folder / scan_name))
            summary = folder / (scan_name + ".summary.txt")
            for line in summary.read_text().splitlines():
                metric, value = line.split("\t")
                totals[metric] += int(value)
        (final_dir / f"{args.sample}.layout.qc.tsv").write_text(
            "metric\treads\n" + "".join(f"{key}\t{totals[key]}\n" for key in sorted(totals))
        )
        layout_outputs.add(f"{args.sample}.layout.qc.tsv")
        qc_columns.extend(["cb_assigned_reads", "cdna_emitted_reads"])
        qc_values.extend([totals["CB_ASSIGNED"], totals["FASTQ_OUTPUT"]])
        layout_outputs.add(write_tail_audit(inputs, final_dir, args.sample).name)
        if args.pair_evidence:
            layout_outputs.add(write_pair_evidence(inputs, wl, valid_list, final_dir, args.sample,
                                                   args.tail_mode, args.strict_umi).name)
        if args.rescue_evidence:
            from .bin.rescue_evidence import write_rescue_evidence

            layout_outputs.add(write_rescue_evidence(inputs, wl, valid_list, final_dir, args.sample,
                                                     args.tail_mode, args.strict_umi,
                                                     resolve_ties=args.rescue_evidence_ties).name)
        if args.cb_only_gtf:
            from .bin.cb_only import run_cb_only

            outputs = run_cb_only(inputs, ref, args.cb_only_gtf.resolve(), final_dir, args.sample, args.threads)
            layout_outputs.update(path.name for path in outputs)

    qc_path = final_dir / f"{args.sample}.qc.tsv"
    qc_path.write_text("\t".join(qc_columns) + "\n" + "\t".join(map(str, qc_values)) + "\n", encoding="utf-8")
    logger.info(f"QC summary written: {qc_path}")

    # An optional report from a previous invocation must not describe this run.
    if args.keep_intermediate:
        for suffix in ("layout.qc.tsv", "tail_breaks.tsv.gz", "pair_evidence.tsv.gz", "rescue_evidence.tsv.gz",
                       "cb_only.reads.tsv.gz", "cb_only.gene_counts.tsv.gz"):
            path = final_dir / f"{args.sample}.{suffix}"
            if path.name not in layout_outputs and path.is_file():
                path.unlink()

    # 4) Cleanup (keep only final outputs unless --keep-intermediate).
    if not args.keep_intermediate:
        # Remove tmp/.
        tmp_root = sample_dir / "tmp"
        if tmp_root.exists():
            shutil.rmtree(tmp_root, ignore_errors=True)
        # Keep only final .bam/.bai and QC summary.
        keep = {
            f"{args.sample}.bam",
            f"{args.sample}.bam.bai",
            f"{args.sample}.qc.tsv",
        }
        keep.update(layout_outputs)
        for p in final_dir.iterdir():
            if p.name not in keep:
                try:
                    shutil.rmtree(p, ignore_errors=True) if p.is_dir() else p.unlink()
                except Exception:
                    pass

    logger.info(f"Final outputs: {final_dir / (args.sample + '.bam')} (.bai); QC: {qc_path}")

if __name__ == "__main__":
    main()
