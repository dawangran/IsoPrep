version 1.0

workflow IsoPrepAnalysis {
  input {
    String SampleID
    Array[File]+ FastqFile
    File WhiteFile
    File ValidFile
    File Ref
    File IsoPrepWheel
    File? MapIndex
    File? MapManifest
    Boolean StreamOrientation = true
    Boolean includeTemp = false
    String Fulllength = "all"
    Int Cpu = 8
    Int Mem = 128
    Int Procs = 4
    Boolean ResolveSupportedTies = true
    String DockerImage = "dawang02/isoflora:0.1.2"
  }

  call barcodeSplit {
    input:
      samplename = SampleID,
      fastq = FastqFile,
      whitebeads = WhiteFile,
      validbeads = ValidFile,
      ref = Ref,
      prep_wheel = IsoPrepWheel,
      map_index = MapIndex, map_manifest = MapManifest, stream = StreamOrientation,
      temp = includeTemp,
      fulllength = Fulllength,
      cpu = Cpu,
      mem = Mem,
      procs = Procs,
      resolve_ties = ResolveSupportedTies,
      image = DockerImage
  }

  output {
    File resultFile = barcodeSplit.resultData
  }
}

task barcodeSplit {
  input {
    String samplename
    Array[File]+ fastq
    File whitebeads
    File validbeads
    File ref
    File prep_wheel
    File? map_index
    File? map_manifest
    Boolean stream
    Boolean temp
    String fulllength
    Int cpu
    Int mem
    Int procs
    Boolean resolve_ties
    String image
  }

  command <<<
    set -eu
    python - "~{write_json(fastq)}" "~{write_json([whitebeads, validbeads, ref, prep_wheel])}" \
      "~{write_json([samplename, fulllength])}" "~{write_json([map_index, map_manifest])}" <<'PY'
    import csv
    import errno
    import json
    import os
    import re
    import shutil
    import subprocess
    import sys
    import hashlib
    from pathlib import Path

    reads, (white, valid, reference, wheel), (sample, full), (mmi, metadata) = [
        json.loads(Path(name).read_text()) for name in sys.argv[1:]
    ]
    if bool(mmi) != bool(metadata):
        raise SystemExit("Provide MapIndex and MapManifest together")
    for option in ("INDEX_CACHE", "MAP_INDEX", "MAP_MANIFEST", "STREAM_ORIENTATION"):
        os.environ.pop("ISOPREP_" + option, None)
    if not re.fullmatch(r"[\w][\w.-]*", sample):
        raise SystemExit("SampleID must start with a letter, number or underscore and contain only letters, numbers, underscores, dots or dashes")
    if hashlib.sha256(Path(wheel).read_bytes()).hexdigest() != "d20b1b0fc42116a6bfe81c2c93b3f8242d05d2227160a5579fce66acbfd5c196":
        raise SystemExit("IsoPrepWheel must be the bundled IsoPrep perf.7 wheel")
    package = Path("isoprep-0.2.0rc3+perf.7-py3-none-any.whl")
    package.symlink_to(Path(wheel).resolve(strict=True))
    target = Path("python").absolute()
    subprocess.run([sys.executable, "-m", "pip", "install", "--no-index", "--no-deps", "--no-cache-dir",
                    "--no-compile", "--target", str(target), str(package)], check=True)
    os.environ["PYTHONPATH"] = str(target)
    os.environ["PATH"] = str(target / "bin") + os.pathsep + os.environ["PATH"]
    if full not in ("all", "only"):
        raise SystemExit("Fulllength must be all or only")

    # Some external stages in this release interpolate resolved filenames into
    # shell commands. Only stage files which need a shell-safe resolved path.
    def stage_path(name, alias):
        src = Path(name).resolve(strict=True)
        if re.fullmatch(r"[\w/.,+=@%-]+", str(src)):
            return str(src)
        target = Path("staged_inputs") / (alias + (".gz" if src.suffix == ".gz" else ""))
        target.parent.mkdir(exist_ok=True)
        try:
            os.link(src, target)
        except OSError as exc:
            if exc.errno not in (errno.EXDEV, errno.EPERM, errno.EROFS, errno.EACCES, errno.EOPNOTSUPP):
                raise
            shutil.copyfile(src, target)
        return str(target.resolve())

    reads = [stage_path(name, f"part_{i}.fq") for i, name in enumerate(reads, 1)]
    reference = stage_path(reference, "reference.fa")
    whitelist = Path("/opt/isoprep/data/barcode10bp.txt")
    words = set(whitelist.read_text().split())

    # ValidFile column 1 selects cells. WhiteFile has a header and a final
    # column of semicolon-separated 20-base pairs for each cell in column 1.
    with open(valid, newline="", encoding="utf-8-sig") as stream:
        keep = {row[0].strip() for row in csv.reader(stream) if row and row[0].strip()}
    pairs = {}
    with open(white, newline="", encoding="utf-8-sig") as stream:
        rows = csv.reader(stream)
        next(rows, None)
        for row in rows:
            if not row or row[0].strip() not in keep:
                continue
            cell = row[0].strip()
            if any(ch.isspace() for ch in cell):
                raise SystemExit(f"Cell label contains whitespace at WhiteFile line {rows.line_num}")
            for item in row[-1].split(";"):
                pair = item.strip().upper()
                if not pair:
                    continue
                if len(pair) != 20 or pair[:10] not in words or pair[10:] not in words:
                    raise SystemExit(f"Invalid CB1+CB2 at WhiteFile line {rows.line_num}: {pair}")
                if pairs.setdefault(pair, cell) != cell:
                    raise SystemExit(f"Multiple selected cell labels for barcode {pair}")
    if not pairs:
        raise SystemExit("No barcode pairs matched. Check ValidFile column 1 and the first/last columns of WhiteFile")
    with open("valid.cell.tsv", "w") as out:
        for pair, cell in pairs.items():
            print(pair, cell, sep="\t", file=out)

    cpu, requested_procs = ~{cpu}, ~{procs}
    if min(cpu, requested_procs, ~{mem}) < 1:
        raise SystemExit("Cpu, Procs and Mem must be positive")
    # Reserve at least four threads per concurrent preprocessing job.
    jobs = min(requested_procs, len(reads), max(1, cpu // 4))
    threads = cpu // jobs
    print(f"Valid pairs: {len(pairs)}; FASTQs: {len(reads)}; --threads {threads} --procs {jobs}", flush=True)
    args = ["isoprep", "--fastqs", *reads, "--sample", sample,
            "--ref", reference, "--whitelist", str(whitelist),
            "--valid-list", "valid.cell.tsv", "--workdir", "01.data",
            "--threads", str(threads), "--procs", str(jobs), "--qc-debug",
            "--fulllength", full]
    if ~{true="True" false="False" temp}:
        args.append("--keep-intermediate")
    if ~{true="True" false="False" resolve_ties}:
        args.append("--resolve-supported-ties")
    if ~{true="True" false="False" stream}:
        args.append("--stream-orientation")
    if mmi:
        args.extend(["--map-index", mmi, "--map-manifest", metadata])
    subprocess.run(args, check=True)
    # Dereference per-FASTQ BAM symlinks when intermediates are retained.
    subprocess.run(["tar", "-chf", sample + ".isoprep.tar", "01.data"], check=True)
    PY
  >>>

  runtime {
    docker: image
    cpu: cpu
    memory: "~{mem} GiB"
    docker_url: image  # !UnknownRuntimeKey
    req_cpu: cpu  # !UnknownRuntimeKey
    req_memory: "~{mem}Gi"  # !UnknownRuntimeKey
  }

  output {
    File resultData = samplename + ".isoprep.tar"
  }
}
