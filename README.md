<h1 align="center">IsoPrep</h1>

<p align="center">
  <strong>A lightweight and production-friendly long-read single-cell preprocessing toolkit.</strong>
</p>

<p align="center">
  FASTQ preprocessing • CB/UMI annotation • alignment • BAM + QC delivery
</p>

---

## Why IsoPrep

IsoPrep is designed for **single-sample long-read scRNA/scISO workflows** where you need a clear, reproducible, and scriptable preprocessing path from raw FASTQ inputs to final BAM/QC artifacts.

It provides:

- **End-to-end orchestration** for multi-FASTQ single-sample processing.
- **Modular stage execution** (`cutadapt`, `tsoclip`, `seqkit`, barcode scan, alignment).
- **Consistent logging** with environment-controlled verbosity and timestamps.
- **QC aggregation** across stage summaries and alignment statistics.
- **Optional cleanup mode** for compact final deliverables.

## Installation

The [perf.4 package and benchmark results](releases/perf4/README.md) include
the tested wheel, a SHA-256 checksum, and the recall and runtime comparisons.

### From source (recommended)

```bash
git clone https://github.com/dawangran/IsoPrep.git
cd IsoPrep
pip install .
```

### Requirements

- Python `>=3.8`, available as `python` in `PATH`
- Runtime Python dependency:
  - `pysam`
- Optional barcode-scanning acceleration: `numpy` and `numba` (`pip install numpy numba`).
- External tools used by pipeline stages should be available in `PATH`: `cutadapt`, `tsoclip`, `seqkit`, `pigz`, `samtools`, and `minimap2`.

## Quick start

```bash
isoprep \
  --fastqs a.fastq.gz b.fastq.gz \
  --sample SAMPLE01 \
  --ref ref.fa \
  --whitelist whitelist.txt \
  --workdir work \
  --threads 16
```

## Layout-aware barcode and insert segmentation (0.2.0rc3)

Source installations of 0.2.0rc3 default to `--barcode-mode layout`. The published
0.1.1 images described above run the older scanner. Use `--barcode-mode legacy`
in the new installation to reproduce the original barcode call and fixed cDNA slice.

Layout mode uses the oriented 5′ read to locate TAG1, CB1, TAG2, CB2, TAG3,
the 10-base UMI and the poly(T) run. It keeps the observed length of each
barcode and compares 9-, 10- and 11-base observations with a precomputed index
of whitelist sequences within one edit. Exact tag geometry takes priority. A
tie between best cell pairs yields an unassigned read. An optional trusted
`--valid-list` (20-base concatenated CB1+CB2 and cell label, one pair per line)
can distinguish candidates whose individual halves are ambiguous.

The default `--tail-mode one-break` first checks for ten consecutive Ts immediately
after the raw 10-base UMI. It also accepts an 11-base window starting with TT
that contains ten Ts and one A, C or G. Both checks use the same fixed UMI
boundary. The first non-T begins the emitted insert. For an interrupted run
this preserves the base that may belong to the transcript. The per-read audit
also records the possible insert start beyond the second T run. Use
`--tail-mode exact10` for the contiguous-T rule from rc2.
Sample-level `<sample>.layout.qc.tsv` distinguishes reads with
a unique CB from reads with a callable UMI and a nonempty insert. With
`--keep-intermediate`, `01.barcode/split.tsv` records the raw barcode
observations, zero-based positions, corrected pair, UMI status, risk flag,
insert start and per-read outcome.
The default run writes only interrupted-tail rows to its temporary audit table.
`--keep-intermediate`, `--cb-only-gtf`, `--pair-evidence` and
`--rescue-evidence` request the full per-read table.
All runs count every scanner input in the layout QC.

`<sample>.tail_breaks.tsv.gz` preserves the interrupted-tail audit after cleanup.
The optional `--cb-only-gtf annotation.gtf.gz` produces a separate per-read
audit and a table of read counts by CB and gene for `NO_POLYT` and
`AMBIGUOUS_UMI` calls with a unique CB. Suffixes starting at positions 120
and 150 (zero-based) must both map at MAPQ ≥20 to overlapping spans on the
same strand and contig. Each must uniquely support the same gene with ≥20
exonic aligned bases covering at least half its aligned bases. These two
alignments test sensitivity to trimming within the same read.

`--pair-evidence` records the native tied barcode candidates and their support
from the other FASTQ files of the same sample. A candidate needs two distinct
exact-seed UMIs and zero support for every competitor. A candidate cDNA also
requires a common physical UMI start across the original ties and a passing
UMI, tail and insert. This audit does not assign the read to a cell in the BAM.

`--rescue-evidence` writes `<sample>.rescue_evidence.tsv.gz` for native
`NO_MATCH` reads with a unique exact-tag layout, an exact 10-base barcode
half and a second 10-base half with a unique whitelist match at two substitutions.
Tied two-edit matches are discarded. Each candidate must pass the UMI, tail,
nonempty-insert and supplied valid-pair checks. The `supported` field requires
two distinct exact-seed UMIs for the proposed pair from other input FASTQs.
For one input FASTQ, the report uses the opposite half of a deterministic
read-ID split and labels that basis explicitly. This is within-file support.
The option adds a pass over oriented reads and uses temporary disk space.
Candidate rows are for review only. The main outputs use the selected correction mode.

`--rescue-evidence-ties` includes the unique-candidate audit and can also
report a winner when several barcode pairs are equally close at two edits.
One 10-base half must match exactly. The proposed other half must be two
substitutions away, with at least two distinct exact-seed UMIs supporting the
full pair outside the current FASTQ (opposite read-ID half for one FASTQ).
Even one outside seed UMI for another nearest pair rules out the proposal.
The search includes insertion/deletion alternatives among the rivals. When
a valid-pair list is supplied, every nearest pair must be listed for a tie
to be evaluated. The audit adds `candidate_basis` (`unique_edit2` or
`heldout_edit2_tie`), `nearest_edit2_pairs` and `hamming2_pairs` to the
usual evidence table.

Use `--supported-correction` with layout mode to apply the following rules to
the emitted cDNA, its CB/UR tags and the sample QC. This option defaults to off.
With a unique exact-tag layout, one unchanged half and a valid UMI, tail and insert,
IsoPrep checks the observed 10-base half against the whitelist:

- A sole nearest word at edit distance two that explains two substitutions is accepted.
- When exactly one two-substitution word ties with insertion/deletion alternatives,
  its full pair needs two distinct exact-seed UMIs and every rival must have zero.
  With a valid-pair list, every tied pair must be listed.
- Multiple two-substitution words remain unassigned. A native one-substitution
  call is withheld when a two-substitution rival pair has outside exact evidence.

The extra pass reads oriented FASTQs and builds a temporary disk index. A seed
has unchanged halves, an unambiguous exact 10/10 layout, a canonical UMI, a
contiguous 10T tail and a nonempty insert. The same valid-pair and strict-UMI
filters apply to seeds. Multiple FASTQs use the union of distinct seed UMIs
from the other input files. One FASTQ uses the opposite CRC32 group of the
first read-ID token. Give each read a unique ID within the sample.
Inspect `RULE_SUB2_UNIQUE`, `RULE_SUB2_UMI_SUPPORTED` and `STATUS_H1_CONFLICT`
in the layout QC. With an audit enabled, its candidate table describes the
remaining eligible calls after the selected correction mode has run.

`--resolve-supported-ties` enables supported correction and applies it to
multiple equally close two-substitution candidates. A single candidate's
full pair must have at least two distinct outside exact-seed UMIs, and every
other equally close candidate, including insertion/deletion alternatives,
must have zero. These reads enter the emitted cDNA and downstream BAM with
the chosen CB and the observed UMI. Their rows carry the rule
`SUB2_MULTI_SUPPORTED`, counted in `RULE_SUB2_MULTI_SUPPORTED` in layout QC.
For compressed input and at least two requested threads, evidence indexing uses
`pigz` when installed, with one decompression process. Single-thread jobs and
installations without `pigz` use Python gzip for this step.
The caller reuses the same sample index and makes this decision during the
normal scan. Use `--keep-intermediate` for the complete per-read decision table.

A deletion near TAG3 or within the UMI can make a tail T look like part of
the UMI. `--strict-umi` additionally withholds flagged calls with an apparently
exact TAG3 and a terminal T in the observed UMI. Genuine UMIs can end in T.
A substitution interrupting poly(T) or a transcript starting with T also
limits how precisely the transcript boundary can be determined from the read.

## Output structure

Primary outputs are generated under:

```text
<workdir>/<sample>/01.data/
```

Key files:

- `<sample>.bam`
- `<sample>.bam.bai`
- `<sample>.qc.tsv`

The final BAM retains barcode metadata directly in each query name:

```text
read_id|||CB:Z:<corrected_barcode>|||UR:Z:<raw_umi>|||DB:Z:<sample_cell>
```

IsoPrep aligns this FASTQ+ name with `minimap2` and writes BAM directly through
`samtools sort`. PISA `sam2bam` is intentionally not used because it removes
the `|||` suffix while converting the values to BAM optional tags.

## Command-line interface

### Installed entry point

- `isoprep` → `IsoPrep.runner:main`

### `isoprep` parameters

| Parameter | Required | Default | Description |
|---|---|---|---|
| `--fastqs` | Yes | - | One or more FASTQ files for the same sample. |
| `--sample` | Yes | - | Sample ID used for output naming. |
| `--ref` | Yes | - | Reference FASTA for `minimap2`. |
| `--whitelist` | Yes | - | 10-base cell barcode whitelist, one sequence per line. |
| `--valid-list` | No | `""` | Trusted 20-base cell barcode pairs and their labels. |
| `--barcode-mode` | No | `layout` | Layout-aware segmentation or `legacy` (v0.1.1). |
| `--strict-umi` | No | `False` | Exclude additional UMI boundary risk calls in layout mode. |
| `--tail-mode` | No | `one-break` | Anchored tail gate in layout mode. Use `exact10` for the rc2 behavior. |
| `--cb-only-gtf` | No | — | Exon GTF matching the reference for separate CB/gene read support. |
| `--pair-evidence` | No | `False` | Report cross-file support for tied barcodes in a separate table. |
| `--rescue-evidence` | No | `False` | Audit two-substitution NO_MATCH candidates and held-out exact-seed support. |
| `--supported-correction` | No | `False` | Apply unique two-substitution correction and withhold supported one-substitution conflicts. |
| `--resolve-supported-ties` | No | `False` | Also emit tied two-substitution calls with exclusive outside UMI evidence. Implies `--supported-correction`. |
| `--rescue-evidence-ties` | No | `False` | Include the rescue audit and use held-out evidence to report supported two-edit ties. |
| `--fulllength` | No | `only` | TSO filter mode: `only` or `all`. |
| `--workdir` | No | `work` | Working directory root. |
| `--threads` | No | `16` | Threads per FASTQ task. |
| `--procs` | No | `1` | Number of FASTQs processed in parallel. |
| `--keep-intermediate` | No | `False` | Keep `tmp/` intermediate files. |
| `--qc-debug` | No | `False` | Print per-FASTQ QC parsing debug logs. |
| `--shards` | No | `32` | Legacy compatibility parameter (unused in no-UMI flow). |
| `--ham` | No | `1` | Legacy compatibility parameter (unused in no-UMI flow). |
| `--ratio` | No | `2.0` | Legacy compatibility parameter (unused in no-UMI flow). |
| `--jitter` | No | `10` | Legacy compatibility parameter (unused in no-UMI flow). |
| `--locus-bin` | No | `1000` | Legacy compatibility parameter (unused in no-UMI flow). |
| `--no-gene` | No | `False` | Legacy compatibility flag (unused in no-UMI flow). |
| `--fast-h1` | No | `False` | Legacy compatibility flag (unused in no-UMI flow). |

## QC metric definitions

`<sample>.qc.tsv` currently includes:

| Field | Meaning | Source | Parsing rule (priority) | Notes |
|---|---|---|---|---|
| `sample` | Sample identifier | CLI argument | `--sample` | Label only |
| `raw_fastq_reads` | Raw reads before adapter/model filtering | `tmp/<fq>/01.barcode/read1_model.out` | `Total reads processed:\s+([\d,]+)` | Summed across FASTQs |
| `model_reads` | Reads retained by model/TSO filtering | `read1_model.out` and `tso.out` | Parse `Reads written(...)`; if `tso.out` has `trimmed_written=...`, it overrides | `tso.out` has final priority |
| `barcode_corrected_reads` | Historical count of reads with successful CB correction and FASTQ emission | Per-FASTQ scan summary | Prefer `FASTQ_OUTPUT`, fallback `CORR_BOTH_OK` | Summed across FASTQs |
| `valid_reads` | Reads kept after `add_cb_umi_db` join/filter | `tmp/<fq>/01.barcode/*.summary.txt` | Prefer `model.retain.mask.drc.merge.valid.fq.gz.summary.txt`, otherwise scan `*.summary.txt` for `OUT_KEPT`/`OUT_KEPT(joined)` | Summed across FASTQs |
| `aligned_mapped_reads` | Primary mapped aligned reads | `tmp/<fq>/02.align/*.bam` (or recursive fallback) | `samtools view -c -F 2308` (exclude unmapped/secondary/supplementary) | Summed across FASTQs |
| `cb_assigned_reads` | Reads with a unique corrected 20-base CB | Layout scan summaries | Sum of `CB_ASSIGNED` | Layout mode |
| `cdna_emitted_reads` | Reads passing UMI, tail and insert checks and written to cDNA FASTQ | Layout scan summaries | Sum of `FASTQ_OUTPUT` | Layout mode |

> Note: these metrics are stage-specific and are not guaranteed to be strictly monotonic across columns.

## Logging

Environment variables:

- `SCLR_LOG_LEVEL` (default: `INFO`)
- `SCLR_LOG_TIME` (default: `1`)

Example:

```bash
SCLR_LOG_LEVEL=DEBUG SCLR_LOG_TIME=0 isoprep ...
```

## Project layout

- `IsoPrep/runner.py`: CLI orchestration logic.
- `IsoPrep/stages.py`: stage command wrappers.
- `IsoPrep/config.py`: dataclass-based defaults and executable paths.
- `IsoPrep/utils.py`: shell/filesystem helpers.
- `IsoPrep/logging.py`: centralized logger setup.
- `IsoPrep/bin/`: utility scripts used by the pipeline.

## Naming conventions

- Distribution/package name for installation: `isoprep` (lowercase).
- Python source package: `IsoPrep`.
- Main CLI entry point: `isoprep`.

## License

Released under a **Research Use Only** license. See the `LICENSE` file for full terms and commercial-use restrictions.
