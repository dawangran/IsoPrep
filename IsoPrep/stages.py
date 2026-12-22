#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pipeline stage wrappers.

Each function assembles and executes one stage command and returns the key
artifact path for the next stage.
"""

from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from typing import BinaryIO, Literal, Optional, Sequence, Union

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
    stream: bool = False,
) -> Path:
    """Run adapter/TSO processing, optionally piping the intermediate FASTQ."""
    if fullength not in ("only", "all"):
        raise ValueError(f"Invalid --fulllength value: {fullength}")
    safe_mkdir(outdir / "01.barcode")
    fq1 = outdir / "01.barcode" / "model.read1_model.fq.gz"
    fq2 = outdir / "01.barcode" / "model.read1_model_trim.fq.gz"
    hits = outdir / "01.barcode" / "hits.tsv"
    out1 = outdir / "01.barcode" / "read1_model.out"
    out2 = outdir / "01.barcode" / "tso.out"
    clip_threads = max(1, threads // 3) if stream else threads
    cut_threads = max(1, threads - clip_threads) if stream else threads
    intermediate = "-" if stream else str(fq1)
    cut = [*shlex.split(str(tools.cutadapt)), "-j", str(cut_threads), "-g", model.model,
           "-o", intermediate, str(fq), "--revcomp", "--action=retain", "-m",
           str(df.min_read1_len), "--rename={header}", "--discard-untrimmed"]
    clip = [*shlex.split(str(tools.tsoclip)), "--fastq", intermediate, "--tso", model.tso,
            "--threads", str(clip_threads), "--tail-window", "100", "--tso-max-mm", "4",
            "--tso-max-shift", "4", "--tso-min-overlap", "18", "--tso-max-mmr", "0.20",
            "--tso-max-hits", "10", "--min-spacing", "6", "--n-as-match", "--batch-size",
            "40000", "--out-tsv", "/dev/null" if stream else str(hits), "--no-json",
            "--gzip-level", "1", "--gzbuf-kb", "1024"]
    if fullength == "only":
        clip.extend(["--emit-only-hit", "1"])
    if not stream:
        run_cmd(f"{shlex.join(cut)} > {shlex.quote(str(out1))}")
        clip.extend(["--out-trim-fastq", str(fq2)])
        run_cmd(f"{shlex.join(clip)} 2> {shlex.quote(str(out2))}")
        return fq2

    # With -o - cutadapt writes its summary to stderr. TSOclip accepts plain
    # FASTQ on stdin, so no intermediate compression or decompression is needed.
    with TemporaryDirectory(dir=fq2.parent, prefix="orient-") as folder:
        tmp = Path(folder)
        clip.extend(["--out-trim-fastq", str(tmp / fq2.name)])
        logger.info("$ %s | %s", shlex.join(cut), shlex.join(clip))
        with (tmp / out1.name).open("wb") as summary, (tmp / out2.name).open("wb") as stats:
            with subprocess.Popen(cut, stdout=subprocess.PIPE, stderr=summary) as upstream:
                try:
                    with subprocess.Popen(clip, stdin=upstream.stdout, stderr=stats) as downstream:
                        upstream.stdout.close()
                        if downstream.wait():
                            raise subprocess.CalledProcessError(downstream.returncode, clip)
                except BaseException:
                    upstream.terminate()
                    raise
                if upstream.wait():
                    raise subprocess.CalledProcessError(upstream.returncode, cut)
        # Do not replace results from an earlier run if either program fails.
        for destination in (fq2, out1, out2):
            (tmp / destination.name).replace(destination)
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


def _write_tagged_sam(source: BinaryIO, destination: BinaryIO) -> None:
    """Move IsoPrep's FASTQ+ suffix into SAM fields before BAM encoding."""
    # Keep the mapper's input names unchanged for tie breaking. Only parse
    # the first column, even for long alignments with large MD and cs tags.
    prefixes = (b"CB:Z:", b"UR:Z:", b"DB:Z:")
    for line in source:
        if line.startswith(b"@"):
            destination.write(line)
            continue
        tab = line.find(b"\t")
        qname = line[:tab]
        read_id, *tags = qname.split(b"|||")
        if (tab < 0 or not line.endswith(b"\n") or not read_id or len(tags) not in (2, 3)
                or any(not tag.startswith(prefix) or len(tag) == len(prefix)
                       for tag, prefix in zip(tags, prefixes))):
            raise ValueError(f"Invalid IsoPrep SAM record, expected CB/UR and optional DB on {qname!r}")
        destination.write(b"".join((read_id, line[tab:-1], b"\t", b"\t".join(tags), b"\n")))


def _sort_tagged_sam(source: BinaryIO, command: Sequence[str]) -> None:
    with subprocess.Popen(command, stdin=subprocess.PIPE) as sorter:
        try:
            with sorter.stdin:
                _write_tagged_sam(source, sorter.stdin)
        except BrokenPipeError:
            # Report samtools' exit status if it closed the pipe on error.
            if sorter.wait() == 0:
                raise
        except BaseException:
            sorter.terminate()
            raise
    if sorter.returncode:
        raise subprocess.CalledProcessError(sorter.returncode, command)


def align_reads(fq_merged: Union[Path, Sequence[Path]], ref_fasta: Path, outdir: Path,
                tools: ToolPaths, threads: int, *, output: Optional[Path] = None) -> Path:
    """Map independent cDNA files in order using a single splice index and coordinate sort."""
    reads = [fq_merged] if isinstance(fq_merged, Path) else list(fq_merged)
    if not reads:
        raise ValueError("Expected at least one cDNA file")
    bam = output or outdir / "02.align" / "aln.cDNA.sorted.bam"
    safe_mkdir(bam.parent)
    mapper = [tools.minimap2, "-t", str(threads), "-ax", "splice", "-k14", "--secondary=no",
              "-C5", "-p", "0.9", "-G", "200k", "--MD", "-Y", "--cs=long",
              str(ref_fasta), *map(str, reads)]
    # samtools can sort a truncated SAM when minimap2 exits early. Only publish
    # the BAM after both children succeed, including when reusing a workdir.
    with TemporaryDirectory(dir=bam.parent, prefix="align-") as folder:
        staged = Path(folder) / "sorted.bam"
        sorter = [tools.samtools, "sort", f"-@{max(1, threads//2)}", "-O", "BAM", "-o", str(staged)]
        logger.info("$ %s | move CB/UR/DB to SAM tags | %s", shlex.join(mapper), shlex.join(sorter))
        with subprocess.Popen(mapper, stdout=subprocess.PIPE) as proc:
            try:
                _sort_tagged_sam(proc.stdout, sorter)
            except BaseException:
                proc.terminate()
                raise
            finally:
                proc.stdout.close()
            if proc.wait():
                raise subprocess.CalledProcessError(proc.returncode, mapper)
        staged.replace(bam)
    return bam
