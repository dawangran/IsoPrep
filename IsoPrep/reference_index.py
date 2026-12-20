"""Build or verify a reusable minimap2 index for IsoPrep's splice mapper."""

import argparse
import hashlib
import json
import logging
import struct
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

logger = logging.getLogger(__name__)
OPTIONS = ("-x", "splice", "-k14", "-w5")
FILENAME = "genome.mmi"


def _digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _spec(reference, executable):
    version = subprocess.check_output([executable, "--version"], text=True).strip()
    if not version:
        raise ValueError("Missing minimap2 version")
    return {
        "format": "isoprep-splice-v1",
        "minimap2": version,
        "options": list(OPTIONS),
        "reference_bytes": reference.stat().st_size,
        "reference_sha256": _digest(reference),
    }


def _metadata(index, spec):
    with index.open("rb") as stream:
        # MMI v2 starts with magic, window size, and k-mer size.
        if stream.read(12) != struct.pack("<4sII", b"MMI\x02", 5, 14):
            raise ValueError("Expected a minimap2 splice index with k=14 and w=5")
    return dict(spec, index_bytes=index.stat().st_size, index_sha256=_digest(index))


def _verify(index, manifest, spec):
    if manifest.stat().st_size > 65536:
        raise ValueError("Unexpectedly large minimap2 index manifest")
    data = json.loads(manifest.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError("Invalid minimap2 index manifest")
    for key, value in spec.items():
        if data.get(key) != value:
            raise ValueError(f"IsoPrep index mismatch for {key}. Rebuild for this FASTA and minimap2 version")
    if data.get("index_bytes") != index.stat().st_size or data != _metadata(index, spec):
        raise ValueError("IsoPrep index size or SHA-256 mismatch")
    logger.info("Verified splice index %s (k14, w5, minimap2 %s)", index, spec["minimap2"])
    return index


def _build(reference, target, executable, threads, spec):
    # A complete directory is published in one rename. Concurrent publishers
    # must validate the winner before using it.
    index = target / FILENAME
    manifest = target / (FILENAME + ".json")
    if target.exists():
        return _verify(index, manifest, spec)
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent, prefix=".isoprep-index-") as tmp:
        stage = Path(tmp) / "new"
        stage.mkdir()
        staged = stage / FILENAME
        subprocess.run([executable, "-t", str(threads), *OPTIONS, "-d", str(staged), str(reference)],
                       check=True)
        if _digest(reference) != spec["reference_sha256"]:
            raise ValueError("Reference changed while building the minimap2 index")
        (stage / manifest.name).write_text(
            json.dumps(_metadata(staged, spec), indent=2, sort_keys=True) + "\n", encoding="utf-8")
        try:
            stage.rename(target)
        except OSError:
            if not target.exists():
                raise
            return _verify(index, manifest, spec)
    logger.info("Built splice index %s", index)
    return index


def alignment_reference(reference, executable, threads, *, index=None, manifest=None, cache=None):
    """Keep the original FASTA for all stages other than primary mapping."""
    if manifest and not index:
        raise ValueError("--map-manifest requires --map-index")
    if cache and index:
        raise ValueError("Use either --map-index or --index-cache")
    if not (index or cache):
        return reference
    reference = Path(reference).resolve(strict=True)
    spec = _spec(reference, executable)
    if index:
        sidecar = Path(manifest) if manifest else Path(str(index) + ".json")
        return _verify(Path(index).resolve(strict=True), sidecar, spec)
    key = hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()
    return _build(reference, Path(cache).resolve() / key, executable, threads, spec)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ref", required=True, type=Path, help="Genome FASTA")
    parser.add_argument("--out-dir", required=True, type=Path, help="New directory for genome.mmi and its manifest")
    parser.add_argument("--threads", default=8, type=int)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    try:
        reference = args.ref.resolve(strict=True)
        spec = _spec(reference, "minimap2")
        index = _build(reference, args.out_dir.resolve(), "minimap2", args.threads, spec)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))
    print(index)
    print(str(index) + ".json")


if __name__ == "__main__":
    main()
