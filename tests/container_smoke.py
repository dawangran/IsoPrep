#!/usr/bin/env python3
"""Exercise the installed IsoPrep pipeline using four synthetic long reads.

Example inside the image:
    python /opt/isoprep/tests/container_smoke.py --require-numba

No network access or external reference data are required. Failed runs retain
their temporary directory for diagnosis; --keep also retains successful runs.
"""

import argparse
import csv
import gzip
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


SAMPLE = "container_smoke"
CB1 = "ACGTACGTAA"
CB2 = "TGCATGCACC"
TSO = "CCCCTCTGCGTTGATACCACTGCTT"
RECORDS = (
    ("r9", "AACCGGTTAC", 300),
    ("r100", "ATGCAGTCAC", 600),
    ("r99", "CCAGTTAGCA", 900),
    ("r1000", "GGTCAACTGA", 1200),
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def create_inputs(root):
    rng = random.Random(20261013)
    reference = "".join(rng.choice("ACGT") for _ in range(2400))
    ref = root / "reference.fa"
    ref.write_text(
        ">synthetic_chr\n"
        + "\n".join(reference[i:i + 80] for i in range(0, len(reference), 80))
        + "\n",
        encoding="ascii",
    )
    whitelist = root / "whitelist.txt"
    whitelist.write_text(f"{CB1}\n{CB2}\n", encoding="ascii")
    valid_list = root / "valid.cell.tsv"
    valid_list.write_text(f"{CB1}{CB2}\tcell1\n", encoding="ascii")

    fastqs = []
    for batch in range(2):
        fastq = root / f"reads{batch + 1}.fastq.gz"
        with gzip.open(fastq, "wt", encoding="ascii") as output:
            for name, umi, start in RECORDS[batch * 2:batch * 2 + 2]:
                # One read needs single-base whitelist correction.
                observed_cb1 = "CCGTACGTAA" if name == "r100" else CB1
                adapter = (
                    "CGACATGGCTACGATCCGACTTTCTGCG" + observed_cb1
                    + "CCTTCC" + CB2 + "CGATG" + umi + "T" * 11
                )
                sequence = adapter + reference[start:start + 600] + TSO
                output.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")
        fastqs.append(fastq)
    return ref, whitelist, valid_list, fastqs


def check_outputs(root):
    import pysam

    sample_dir = root / "work" / SAMPLE
    final_dir = sample_dir / "01.data"
    bam = final_dir / f"{SAMPLE}.bam"
    require(bam.is_file(), f"Missing final BAM: {bam}")
    require(Path(str(bam) + ".bai").is_file(), "Missing BAM index")
    subprocess.run(["samtools", "quickcheck", "-v", str(bam)], check=True)

    expected = {name: umi for name, umi, _ in RECORDS}
    with pysam.AlignmentFile(str(bam), "rb") as alignments:
        require(alignments.has_index(), "Final BAM index cannot be read")
        primary = [
            read for read in alignments.fetch("synthetic_chr")
            if not read.is_unmapped and not read.is_secondary
            and not read.is_supplementary
        ]
        require(len(primary) == 4, f"Expected 4 primary mappings, got {len(primary)}")
        observed = {read.query_name for read in primary}
        require(observed == set(expected), f"Incorrect read IDs: {observed!r}")
        for read in primary:
            for tag, value in (("CB", CB1 + CB2), ("UR", expected[read.query_name]),
                               ("DB", f"{SAMPLE}_cell1")):
                require(read.get_tag(tag, with_value_type=True) == (value, "Z"),
                        f"Incorrect {tag} tag on {read.query_name}")
        require(
            all(read.query_alignment_length >= 500 for read in primary),
            "One or more reads did not align the synthetic cDNA",
        )

    qc = final_dir / f"{SAMPLE}.qc.tsv"
    require(qc.is_file(), f"Missing QC table: {qc}")
    with qc.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    require(len(rows) == 1 and rows[0]["sample"] == SAMPLE, "Incorrect QC sample")
    for metric in (
        "raw_fastq_reads", "model_reads", "barcode_corrected_reads",
        "valid_reads", "aligned_mapped_reads",
    ):
        require(int(rows[0][metric]) == 4, f"Incorrect QC {metric}: {rows[0][metric]}")
    require(not (sample_dir / "tmp").exists(), "Default intermediate cleanup failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, help="Parent of a new temporary run directory")
    parser.add_argument("--keep", action="store_true", help="Keep successful run artifacts")
    parser.add_argument("--require-numba", action="store_true", help="Require scanner acceleration")
    args = parser.parse_args()

    required_commands = (
        "isoprep", "python", "cutadapt", "tsoclip", "seqkit", "pigz", "minimap2", "samtools",
    )
    missing = [command for command in required_commands if shutil.which(command) is None]
    require(not missing, "Missing pipeline commands: " + ", ".join(missing))
    if args.workdir:
        args.workdir.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="isoprep-smoke-", dir=args.workdir)).resolve()
    print(f"Smoke test artifacts: {root}", flush=True)

    # Numba must be able to cache kernels for an arbitrary container UID.
    os.environ.setdefault("NUMBA_CACHE_DIR", str(root / "numba-cache"))
    if args.require_numba:
        from IsoPrep.bin import scan_cb_umi
        require(scan_cb_umi.USE_NUMBA, "NumPy/Numba scanner acceleration is unavailable")

    ref, whitelist, valid_list, fastqs = create_inputs(root)
    command = [
        "isoprep", "--fastqs", *(str(path) for path in fastqs),
        "--sample", SAMPLE, "--ref", str(ref), "--whitelist", str(whitelist),
        "--valid-list", str(valid_list), "--workdir", str(root / "work"),
        "--threads", "1", "--procs", "1", "--fulllength", "only",
    ]
    subprocess.run(command, cwd=root, check=True)
    check_outputs(root)
    print("PASS: 4 reads, 2 FASTQs, CB correction, clean QNAMEs, BAM tags/index and QC", flush=True)
    if not args.keep:
        shutil.rmtree(root)


if __name__ == "__main__":
    main()
