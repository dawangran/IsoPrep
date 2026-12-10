#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pipeline stage wrappers.

Each function assembles and executes one stage command and returns the key
artifact path for the next stage.
"""

from pathlib import Path
from typing import Literal
import shlex
import subprocess
import sys

from .logging import setup_logger
from .config import ToolPaths, AdapterModel, Defaults
from .utils import run_cmd, safe_mkdir

logger = setup_logger(__name__)


def _bin_script(name: str) -> Path:
    """Return absolute path to a bundled executable script in ``IsoPrep/bin``."""
    return Path(__file__).resolve().parent / "bin" / name


def _python_entrypoint(module: str, script_name: str) -> str:
    """Prefer a local bundled script path; fallback to module execution if absent."""
    script = _bin_script(script_name)
    if script.exists():
        return shlex.quote(str(script))
    return f"-m {module}"

def cutadapt_stage(
    fq: Path,
    outdir: Path,
    tools: ToolPaths,
    model: AdapterModel,
    df: Defaults,
    threads: int,
    fullength: Literal["only", "all"],
) -> Path:
    """Run adapter/TSO processing and return trimmed FASTQ."""
    safe_mkdir(outdir / "01.barcode")
    fq1 = outdir / "01.barcode" / "model.read1_model.fq.gz"
    fq2 = outdir / "01.barcode" / "model.read1_model_trim.fq.gz"
    hits = outdir / "01.barcode" / "hits.tsv"
    out1 = outdir / "01.barcode" / "read1_model.out"
    out2 = outdir / "01.barcode" / "tso.out"
    cmd1 = (
        f'{tools.cutadapt} -j {threads} -g "{model.model}" -o {fq1} {fq} '
        f'--revcomp --action=retain -m {df.min_read1_len} --rename="{{header}}" --discard-untrimmed > {out1}'
    )
    run_cmd(cmd1)
    if fullength == "only":
        cmd2 = (
            f'{tools.tsoclip} --fastq {fq1} --tso {model.tso} --threads 8 --tail-window 100 --tso-max-mm 4 --tso-max-shift 4 --tso-min-overlap 18 --tso-max-mmr 0.20  --tso-max-hits 10 --min-spacing 6 --n-as-match  --batch-size 40000  --out-tsv {hits} --batch-size 40000 --no-json --gzip-level 1 --gzbuf-kb 1024 --emit-only-hit 1   --out-trim-fastq {fq2} 2> {out2}')
    elif fullength == "all":
        cmd2 = (
            f'{tools.tsoclip} --fastq {fq1} --tso {model.tso} --threads 8 --tail-window 100 --tso-max-mm 4 --tso-max-shift 4 --tso-min-overlap 18 --tso-max-mmr 0.20  --tso-max-hits 10 --min-spacing 6 --n-as-match  --batch-size 40000  --out-tsv {hits} --batch-size 40000 --no-json --gzip-level 1 --gzbuf-kb 1024 --out-trim-fastq {fq2} 2> {out2}')
    else:
        raise ValueError(f"Invalid --fulllength value: {fullength}")

    run_cmd(cmd2)
    return fq2

def seqkit_slice(fq_retain: Path, outdir: Path, tools: ToolPaths, model: AdapterModel, threads: int):
    """Slice barcode-containing windows from trimmed reads."""
    r1 = outdir / "01.barcode" / "model.retain.drc_1.fq.gz"
    r2 = outdir / "01.barcode" / "model.retain.drc_2.fq.gz"
    run_cmd(f'{tools.seqkit} subseq -j {threads} -r {model.r1_slice_1} {fq_retain} -o {r1}')
    run_cmd(f'{tools.seqkit} subseq -j {threads} -r {model.r1_slice_2} {fq_retain} -o {r2}')
    return r1, r2

def scan_cb_umi(r1_slice: Path, outdir: Path, whitelist: Path, threads: int, tools: ToolPaths):
    """Run CB/UMI scanner and return summary TSV + filtered FASTQ."""
    out_tsv = outdir / "01.barcode" / "split.tsv"
    r1_flt = outdir / "01.barcode" / "model.retain.drc_1.filter.fq.gz"
    cmd = (
        f'pigz -dc {r1_slice} | '
        f'{tools.python} {_python_entrypoint("IsoPrep.bin.scan_cb_umi", "scan_cb_umi.py")} - '
        f'--out_tsv {out_tsv} '
        f'--out_fastq {r1_flt} '
        f'--threads {threads} --mp_chunksize 256 --batch 100000 '
        f'--cb_correct --whitelist {whitelist} --cb_allow_ham2_unique'
    )
    run_cmd(cmd)
    return out_tsv, r1_flt

def add_cb_umi(r1_fq: Path, r2_fq: Path, outdir: Path, sample: str, valid_list: Path, model: AdapterModel, tools: ToolPaths):
    """Attach corrected CB/UMI tags and return merged FASTQ."""
    merged = outdir / "01.barcode" / "model.retain.mask.drc.merge.valid.fq.gz"
    cmd = (
        f'{tools.python} {_python_entrypoint("IsoPrep.bin.add_cb_umi_db", "add_cb_umi_db.py")} '
        f'--r1 {r1_fq} --r2 {r2_fq} '
        f'--out {merged} '
        f'--model {model.cb_umi_model} '
        f'{("--valid_list " + str(valid_list)) if valid_list else ""} '
        f'--sample {sample}'
    )
    run_cmd(cmd)
    return merged

def layout_table_name(tail_rows_only: bool) -> str:
    return "split.tail.tsv" if tail_rows_only else "split.tsv"


def scan_layout(retained: Path, outdir: Path, whitelist: Path, valid_list: Path,
                sample: str, threads: int, strict_umi: bool, tail_mode: str = "one-break",
                tail_rows_only: bool = False, support_db=None, support_source=None,
                resolve_supported_ties: bool = False) -> Path:
    """Extract tags and the cDNA insert from the same oriented read."""
    folder = outdir / "01.barcode"
    merged = folder / "model.retain.mask.drc.merge.valid.fq.gz"
    cmd = [sys.executable, str(_bin_script("scan_layout.py")), "--fastq", str(retained),
           "--whitelist", str(whitelist), "--out-tsv", str(folder / layout_table_name(tail_rows_only)),
           "--out-cdna", str(merged), "--threads", str(threads), "--sample", sample,
           "--tail-mode", tail_mode]
    if valid_list:
        cmd.extend(["--valid-list", str(valid_list)])
    if strict_umi:
        cmd.append("--strict-umi")
    if tail_rows_only:
        cmd.append("--tail-rows-only")
    if support_db is not None:
        cmd.extend(["--supported-correction", "--support-db", str(support_db), "--support-source", support_source])
    if resolve_supported_ties:
        cmd.append("--resolve-supported-ties")
    logger.info("Running barcode and insert segmentation: %s", shlex.join(cmd))
    subprocess.run(cmd, check=True)
    return merged


def align_reads(fq_merged: Path, ref_fasta: Path, outdir: Path, tools: ToolPaths, threads: int) -> Path:
    """Align merged reads while preserving FASTQ+ tags in the BAM QNAME."""
    bam_dir = outdir / "02.align"
    safe_mkdir(bam_dir)
    bam = bam_dir / "aln.cDNA.sorted.bam"
    run_cmd(
        f'{tools.minimap2} -t {threads} -ax splice -k14 --secondary=no -C5 -p 0.9 -G 200k --MD -Y --cs=long '
        f'{ref_fasta} {fq_merged} | {tools.samtools} sort -@{max(1, threads//2)} -O BAM -o {bam}'
    )
    return bam
