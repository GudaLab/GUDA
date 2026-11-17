#!/usr/bin/env python3
"""Prepare and validate Dfam 4.0 references for RepeatModeler 2.0.9.

Run this inside the pipeline's RepeatModeler environment. The environment supplies
FamDB 3 and makeblastdb; this helper downloads data, never installs software.
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
from datetime import datetime, timezone


DATA_FILES = {
    "dfam40.0.h5.gz": "bd36979e0500e4fce5e11f4c18ffc09ecb4511626b1028fb6da7bb005cc3fbb3",
    "dfam40.curated.consensus.0.h5.gz": "6d7452452a561e8609af3c71bc2519dcfde7bbaf504da5775df509819ede0a01",
}
DATA_URL = "https://www.dfam.org/releases/Dfam_4.0/families/FamDB"


class SetupError(Exception):
    pass


def digest(path, algorithm="sha256"):
    result = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def run(command, *, stdout=None):
    print("[FamDB setup] " + shlex.join(map(str, command)), flush=True)
    result = subprocess.run(command, stdout=stdout, stderr=subprocess.PIPE, text=stdout is None)
    stderr = result.stderr
    if isinstance(stderr, bytes):
        stderr = stderr.decode("utf-8", "replace")
    if stderr:
        print(stderr, file=sys.stderr, end="" if stderr.endswith("\n") else "\n")
    if result.returncode:
        raise SetupError(f"Command failed with exit {result.returncode}: {shlex.join(map(str, command))}")
    return result


def fasta_count(path):
    count = 0
    sequence = False
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if count and not sequence:
                    raise SetupError(f"Empty FASTA record in {path}")
                count += 1
                sequence = False
            elif not count:
                raise SetupError(f"Invalid FASTA export: {path}")
            else:
                sequence = True
    if not count or not sequence:
        raise SetupError(f"Empty or incomplete FASTA export: {path}")
    return count


def prepare(args):
    if (args.release, args.prefix) != ("Dfam_4.0", "dfam40"):
        raise SetupError(
            "RepeatModeler 2.0.9 requires the FamDB 3 interface. This pipeline prepares "
            "Dfam_4.0 / dfam40. Remove old Dfam_3.9 / dfam39_full overrides from your "
            "config and Slurm environment."
        )
    parts = {part for part in re.split(r"[,\s]+", args.parts.strip()) if part}
    if parts != {"0"}:
        raise SetupError(
            "Use --dfam_parts 0 for Dfam 4.0 root plus the complete curated consensus "
            "component. Dfam 3.9 partition numbers are not interchangeable with Dfam 4.0."
        )
    famdb = shutil.which("famdb.py")
    blast = shutil.which("makeblastdb")
    if not famdb or not blast:
        raise SetupError("The RepeatModeler environment must provide famdb.py (FamDB 3) and makeblastdb.")
    # These commands were introduced with the FamDB 3 API used by RepeatClassifier.
    for command in ("repeat_peps", "fasta_all"):
        run([famdb, command, "--help"], stdout=subprocess.DEVNULL)

    output = Path(args.output).absolute()
    if output.exists() and any(output.iterdir()):
        raise SetupError(f"Output directory is not empty: {output}. Use a new output directory.")
    data = output / "famdb"
    data.mkdir(parents=True, exist_ok=True)
    source_kind = "official-download"
    if args.data_dir:
        source = Path(args.data_dir).resolve(strict=True)
        if not source.is_dir():
            raise SetupError(f"FamDB data input is not a directory: {source}")
        for filename in DATA_FILES:
            required = source / filename.removesuffix(".gz")
            if not required.is_file() or required.stat().st_size == 0:
                raise SetupError(
                    f"Missing {required.name} in {source}. --famdb_data_dir must contain "
                    "the decompressed Dfam 4.0 root AND curated consensus HDF5 files."
                )
        # Copy rather than link: the published resources remain usable after staging.
        for filename in DATA_FILES:
            source_file = source / filename.removesuffix(".gz")
            shutil.copyfile(source_file, data / source_file.name)
        source_kind = "user-provided-data"
    else:
        wget = shutil.which("wget")
        if not wget:
            raise SetupError("wget is missing from the RepeatModeler environment.")
        extra = shlex.split(args.wget_args)
        for filename, expected_sha256 in DATA_FILES.items():
            compressed = data / filename
            partial = data / (filename + ".partial")
            run([wget, "--tries=3", "--timeout=60", "--waitretry=5", *extra,
                 "-O", str(partial), f"{DATA_URL}/{filename}"])
            actual_sha256 = digest(partial)
            if actual_sha256 != expected_sha256:
                raise SetupError(f"Checksum mismatch for {filename}: expected {expected_sha256}, got {actual_sha256}")
            partial.replace(compressed)
            destination = data / filename.removesuffix(".gz")
            with gzip.open(compressed, "rb") as source, destination.open("wb") as target:
                shutil.copyfileobj(source, target, length=1024 * 1024)
            compressed.unlink()

    info = subprocess.run([famdb, "-i", str(data), "info"], capture_output=True, text=True)
    (output / "famdb_info.txt").write_text(info.stdout + info.stderr)
    if info.returncode:
        raise SetupError(f"FamDB could not read the data:\n{info.stdout}{info.stderr}")
    version_match = re.search(r"^Version\s*:\s*(\S+)", info.stdout, re.MULTILINE)
    format_match = re.search(r"^FamDB Creation Format Version\s*:\s*(\S+)", info.stdout, re.MULTILINE)
    if not version_match or version_match.group(1) != "4.0":
        raise SetupError(f"Expected Dfam data version 4.0; famdb.py info returned:\n{info.stdout}")
    if not format_match or format_match.group(1) != "3.0.0":
        raise SetupError(f"Expected FamDB format 3.0.0; famdb.py info returned:\n{info.stdout}")
    print(info.stdout, end="", flush=True)

    references = output / "reference_cache"
    counts = {}
    reference_files = []
    for label, filename, query, dbtype, suffixes, count_key in (
        ("PROT-Dfam_4.0", "repeatpeps.lib", "repeat_peps", "prot", ("phr", "pin", "psq"), "protein_count"),
        ("CONS-Dfam_4.0", "reference.fa", "fasta_all", "nucl", ("nhr", "nin", "nsq"), "consensus_count"),
    ):
        library = references / label / filename
        library.parent.mkdir(parents=True)
        with library.open("wb") as target:
            run([famdb, "-i", str(data), query], stdout=target)
        counts[count_key] = fasta_count(library)
        with (output / f"makeblastdb_{dbtype}.log").open("wb") as log:
            run([blast, "-dbtype", dbtype, "-in", str(library), "-out", str(library),
                 "-blastdb_version", "4"], stdout=log)
        for suffix in suffixes:
            index = Path(f"{library}.{suffix}")
            if not index.is_file() or not index.stat().st_size:
                raise SetupError(f"makeblastdb did not create {index}")
        reference_files.append({"name": str(library.relative_to(output)),
                                "sha256": digest(library), "size_bytes": library.stat().st_size})

    manifest = {
        "schema_version": 1,
        "dfam_release": "Dfam_4.0",
        "dfam_version": "4.0",
        "famdb_format_version": format_match.group(1),
        "famdb_data": "famdb",
        "reference_cache": "reference_cache",
        "source_kind": source_kind,
        "source_url": DATA_URL if source_kind == "official-download" else None,
        "official_compressed_sha256": DATA_FILES if source_kind == "official-download" else None,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "data_files": [{"name": p.name, "size_bytes": p.stat().st_size, "sha256": digest(p)}
                       for p in sorted(data.glob("*.h5"))],
        "reference_files": reference_files,
        **counts,
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (output / ".dfam_setup_done").write_text(manifest["created_utc"] + "\n")
    print(f"[FamDB setup] Ready: {counts['protein_count']} proteins, "
          f"{counts['consensus_count']} curated consensus sequences", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True)
    parser.add_argument("--data-dir", default="", help="Optional existing directory of decompressed Dfam 4.0 HDF5 files")
    parser.add_argument("--release", default="Dfam_4.0")
    parser.add_argument("--prefix", default="dfam40")
    parser.add_argument("--parts", default="0")
    parser.add_argument("--wget-args", default="")
    args = parser.parse_args()
    try:
        prepare(args)
    except (SetupError, OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 78
    return 0


if __name__ == "__main__":
    sys.exit(main())
