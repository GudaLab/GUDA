#!/usr/bin/env python3
"""Run RepeatModeler with prepared FamDB references and checked final outputs.

RepeatModeler 2.0.9 can return zero when RepeatClassifier fails.  This wrapper
checks configuration before discovery and verifies the classified FASTA and
Stockholm output afterwards.  It never changes the installed tools or HOME.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone

EX_CONFIG = 78
EXPECTED_DFAM = "4.0"
EXPECTED_FORMAT = "3.0.0"


class ConfigurationError(RuntimeError):
    pass


class ChildFailure(RuntimeError):
    def __init__(self, program, code):
        super().__init__(f"{program} failed with exit status {code}; see its full log.")
        self.code = code if code >= 0 else 128 - code


def require_file(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise ConfigurationError(f"Required file is missing or empty: {path}")
    return path


def fasta_records(path, classified=False):
    """Validate a FASTA and retain only identifiers and lengths, not sequences."""
    require_file(path)
    records = {}
    current = None
    length = 0
    with path.open(encoding="utf-8") as stream:
        for number, raw in enumerate(stream, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    if not length:
                        raise ConfigurationError(f"Empty FASTA record {current} in {path}")
                    records[current] = length
                words = line[1:].split()
                if not words:
                    raise ConfigurationError(f"Empty FASTA identifier at {path}:{number}")
                identifier = words[0]
                if classified and not re.fullmatch(r"[^#]+#[^#\s]+", identifier):
                    raise ConfigurationError(
                        f"Output lacks a valid #classification at {path}:{number}: {identifier}. "
                        "Unclassified consensus sequences cannot substitute for classifier output."
                    )
                current = identifier.split("#", 1)[0]
                if current in records:
                    raise ConfigurationError(f"Duplicate FASTA identifier {current} in {path}")
                length = 0
            else:
                if current is None or not re.fullmatch(r"[A-Za-z*.-]+", line):
                    raise ConfigurationError(f"Invalid FASTA sequence at {path}:{number}")
                length += len(line)
    if current is None or not length:
        raise ConfigurationError(f"FASTA contains no complete sequence records: {path}")
    if current in records:
        raise ConfigurationError(f"Duplicate FASTA identifier {current} in {path}")
    records[current] = length
    return records


def read_manifest(resources):
    if not (resources / ".dfam_setup_done").is_file():
        raise ConfigurationError("Prepared Dfam resource completion marker is missing.")
    manifest_path = require_file(resources / "manifest.json")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (ValueError, UnicodeError) as exc:
        raise ConfigurationError(f"Invalid resource manifest: {manifest_path}: {exc}") from exc
    if not isinstance(manifest, dict) or manifest.get("schema_version") != 1:
        raise ConfigurationError("Prepared Dfam resources require manifest schema_version 1.")
    for key, expected in (("dfam_version", EXPECTED_DFAM),
                          ("dfam_release", "Dfam_4.0"),
                          ("famdb_format_version", EXPECTED_FORMAT),
                          ("reference_cache", "reference_cache"),
                          ("famdb_data", "famdb")):
        if manifest.get(key) != expected:
            raise ConfigurationError(
                f"Resource manifest {key} must be {expected!r}; found {manifest.get(key)!r}. "
                "Regenerate the prepared classification resources."
            )
    data_files = manifest.get("data_files")
    if not isinstance(data_files, list) or not data_files:
        raise ConfigurationError("Resource manifest has no FamDB data-file inventory.")
    for item in data_files:
        if not isinstance(item, dict):
            raise ConfigurationError("Invalid data-file entry in resource manifest.")
        name = item.get("name", "")
        if not name or Path(name).name != name or not name.endswith(".h5"):
            raise ConfigurationError(f"Invalid FamDB data-file name in manifest: {name!r}")
        path = require_file(resources / "famdb" / name)
        if path.stat().st_size != item.get("size_bytes"):
            raise ConfigurationError(f"FamDB file size differs from the prepared manifest: {path}")
    if not any(item["name"].endswith(".0.h5") for item in data_files):
        raise ConfigurationError("Prepared FamDB resources do not include root partition 0.")
    cache = resources / "reference_cache"
    references = ((cache / "PROT-Dfam_4.0" / "repeatpeps.lib", "protein_count", ("psq", "pin", "phr")),
                  (cache / "CONS-Dfam_4.0" / "reference.fa", "consensus_count", ("nsq", "nin", "nhr")))
    for reference, count_key, extensions in references:
        expected_count = manifest.get(count_key)
        if type(expected_count) is not int or expected_count < 1:
            raise ConfigurationError(f"Invalid {count_key} in prepared resource manifest.")
        require_file(reference)
        with reference.open(encoding="utf-8") as stream:
            actual_count = sum(line.startswith(">") for line in stream)
        if actual_count != expected_count:
            raise ConfigurationError(
                f"Prepared {count_key} is {expected_count}, but {reference} contains {actual_count} records."
            )
        for extension in extensions:
            require_file(Path(str(reference) + "." + extension))
    return manifest


def installed_program(name):
    located = shutil.which(name)
    if located is None:
        raise ConfigurationError(f"Cannot find {name} on PATH inside the selected runtime.")
    return require_file(Path(located).resolve())


def run_logged(command, cwd, environment, log_path):
    print("[GUDA] " + shlex.join([str(value) for value in command]), flush=True)
    with log_path.open("x", encoding="utf-8") as logfile:
        try:
            with subprocess.Popen([str(value) for value in command], cwd=cwd,
                                  env=environment, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, text=True,
                                  encoding="utf-8", errors="replace", bufsize=1) as child:
                for line in child.stdout:
                    logfile.write(line)
                    logfile.flush()
                    sys.stdout.write(line)
                    sys.stdout.flush()
                code = child.wait()
        except OSError as exc:
            raise ConfigurationError(f"Cannot execute {command[0]}: {exc}") from exc
    if code:
        raise ChildFailure(Path(command[0]).name, code)


def prepare_runtime(resources, output, environment):
    # Resolve the real executable before creating the proxy.  Bioconda famdb.py
    # is a launcher which knows its own package location and Python modules.
    famdb = installed_program("famdb.py")
    modeler = installed_program("RepeatModeler")
    install_dir = modeler.parent
    classifier = require_file(install_dir / "RepeatClassifier")
    build_database = installed_program("BuildDatabase")
    require_file(install_dir / "RepModelConfig.pm")
    runtime = Path(tempfile.mkdtemp(prefix=".guda_repeatmodeler_", dir=output.parent))
    # Upstream scripts interpolate their installation paths into shell strings.
    # Keep a clear early diagnostic rather than fail after hours of discovery.
    if not re.fullmatch(r"[A-Za-z0-9_./-]+", str(runtime)):
        raise ConfigurationError("RepeatModeler requires a task work path without spaces or shell metacharacters.")
    for source in install_dir.iterdir():
        if source.name in {"RepeatModeler", "RepeatClassifier", "Libraries"}:
            continue
        (runtime / source.name).symlink_to(source, target_is_directory=source.is_dir())
    for source in (modeler, classifier):
        destination = runtime / source.name
        shutil.copyfile(source, destination)
        destination.chmod(0o755)
    # RepeatClassifier checks <its RealBin>/Libraries before ~/.RepeatModelerCache.
    # A complete prepared cache satisfies that first lookup without shared writes
    # or a HOME override.  Only the two entrypoint files are copied; support files
    # remain symlinks to the same installed version.  Runtime is outside published output.
    (runtime / "Libraries").symlink_to(resources / "reference_cache", target_is_directory=True)
    proxy_dir = runtime / "guda_famdb_proxy"
    proxy_dir.mkdir()
    proxy = proxy_dir / "famdb.py"
    proxy.write_text(
        "#!/usr/bin/env python3\nimport os, sys\n"
        f"program = {str(famdb)!r}\n"
        f"data_dir = {str(resources / 'famdb')!r}\n"
        "os.execv(program, [program, '-i', data_dir, *sys.argv[1:]])\n", encoding="utf-8")
    proxy.chmod(0o755)
    environment["FAMDB_DIR"] = str(proxy_dir)
    environment["BLAST_USAGE_REPORT"] = "false"
    try:
        run_logged([proxy, "info"], output, environment, output / "famdb_preflight.log")
    except ChildFailure as exc:
        raise ConfigurationError(
            f"FamDB preflight failed before discovery: {exc}. See famdb_preflight.log."
        ) from exc
    info = (output / "famdb_preflight.log").read_text(encoding="utf-8")
    database_version = re.search(r"^Version\s*:\s*(\S+)", info, re.MULTILINE)
    format_version = re.search(r"^FamDB Creation Format Version\s*:\s*(\S+)", info, re.MULTILINE)
    if not database_version or database_version.group(1) != EXPECTED_DFAM:
        raise ConfigurationError("FamDB info did not report Dfam Version 4.0; discovery was not started.")
    if not format_version or format_version.group(1) != EXPECTED_FORMAT:
        raise ConfigurationError("FamDB info did not report creation format 3.0.0; discovery was not started.")
    return runtime, build_database, modeler


def checked_outputs(output, database):
    fasta = output / f"{database}-families.fa"
    stockholm = output / f"{database}-families.stk"
    if not (fasta.is_file() and stockholm.is_file()):
        candidates = [folder for folder in output.glob("RM_*") if folder.is_dir()
                      and (folder / "consensi.fa.classified").is_file()
                      and (folder / "families-classified.stk").is_file()]
        if len(candidates) != 1:
            raise ConfigurationError(
                "RepeatModeler returned success but did not produce one complete classified library. "
                "See repeatmodeler.log for RepeatClassifier errors. Raw consensus files have been preserved."
            )
        fasta = candidates[0] / "consensi.fa.classified"
        stockholm = candidates[0] / "families-classified.stk"
    records = fasta_records(fasta, classified=True)
    require_file(stockholm)
    with stockholm.open(encoding="utf-8") as stream:
        first = next((line.strip() for line in stream if line.strip()), "")
        completed_alignments = sum(line.strip() == "//" for line in stream)
    if not first.startswith("# STOCKHOLM") or not completed_alignments:
        raise ConfigurationError(f"Missing or invalid classified Stockholm alignments: {stockholm}")
    # Classification can reverse-complement a consensus, but must preserve IDs
    # and lengths.  Comparing when available detects truncated classifier output.
    raw_candidates = [path for path in output.glob("RM_*/consensi.fa") if path.is_file()]
    if len(raw_candidates) == 1 and fasta_records(raw_candidates[0]) != records:
        raise ConfigurationError("Classified FASTA identifiers/lengths differ from the discovered consensus set.")
    shutil.copy2(fasta, output / "consensi.fa.classified")
    shutil.copy2(stockholm, output / "families-classified.stk")
    return len(records)


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--database", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--resources", required=True, type=Path)
    parser.add_argument("--output", default=Path("repeatmodeler_out"), type=Path)
    parser.add_argument("--ltrstruct", action="store_true")
    parser.add_argument("--repeatmodeler-args", default="")
    return parser.parse_args()


def main():
    args = parse_arguments()
    output = None
    metadata = {"started_at": datetime.now(timezone.utc).isoformat(), "status": "failed"}
    exit_code = 0
    try:
        if args.threads < 1:
            raise ConfigurationError("--threads must be a positive integer.")
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.database):
            raise ConfigurationError("--database must be a basename using letters, digits, '.', '_' or '-'.")
        try:
            extra = shlex.split(args.repeatmodeler_args)
        except ValueError as exc:
            raise ConfigurationError(f"Cannot parse --repeatmodeler-args: {exc}") from exc
        managed = {"database", "threads", "pa", "dir", "recoverdir", "famdb_dir"}
        if any(item.lstrip("-").split("=", 1)[0].lower() in managed for item in extra if item.startswith("-")):
            raise ConfigurationError("--repeatmodeler-args cannot override database, threads, dir, recoverDir or famdb_dir.")
        assembly = require_file(args.assembly.resolve())
        resources = args.resources.resolve()
        manifest = read_manifest(resources)
        requested_output = args.output.absolute()
        if requested_output.is_symlink() or (requested_output.exists() and any(requested_output.iterdir())):
            raise ConfigurationError(f"Output must be a fresh directory; existing files are preserved: {requested_output}")
        requested_output.mkdir(parents=True, exist_ok=True)
        output = requested_output.resolve()
        environment = os.environ.copy()
        runtime, build_database, installed_modeler = prepare_runtime(resources, output, environment)
        metadata.update({"assembly": str(assembly), "database": args.database,
                         "threads": args.threads, "resources": str(resources),
                         "dfam_version": manifest["dfam_version"],
                         "resource_manifest_sha256": hashlib.sha256((resources / "manifest.json").read_bytes()).hexdigest(),
                         "installed_repeatmodeler": str(installed_modeler), "runtime": str(runtime)})
        run_logged([build_database, "-name", args.database, assembly], output, environment,
                   output / "builddb.log")
        command = [runtime / "RepeatModeler", "-database", args.database, "-threads", str(args.threads)]
        if args.ltrstruct:
            command.append("-LTRStruct")
        command.extend(extra)
        command.extend(["-famdb_dir", environment["FAMDB_DIR"]])
        run_logged(command, output, environment, output / "repeatmodeler.log")
        metadata["classified_family_count"] = checked_outputs(output, args.database)
        metadata["status"] = "complete"
        print(f"[GUDA] Verified {metadata['classified_family_count']} classified repeat families.", flush=True)
    except ConfigurationError as exc:
        exit_code = EX_CONFIG
        metadata["error"] = str(exc)
        print(f"ERROR: {exc}", file=sys.stderr, flush=True)
    except ChildFailure as exc:
        exit_code = exc.code
        metadata["error"] = str(exc)
        print(f"ERROR: {exc}", file=sys.stderr, flush=True)
    except (OSError, UnicodeError, ValueError) as exc:
        exit_code = EX_CONFIG
        metadata["error"] = str(exc)
        print(f"ERROR: RepeatModeler runner configuration/output error: {exc}", file=sys.stderr, flush=True)
    finally:
        if output is not None:
            metadata["exit_code"] = exit_code
            metadata["finished_at"] = datetime.now(timezone.utc).isoformat()
            try:
                (output / "runner.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
            except OSError as exc:
                print(f"ERROR: Could not save runner metadata: {exc}", file=sys.stderr)
                if exit_code == 0:
                    exit_code = EX_CONFIG
    return exit_code


if __name__ == "__main__":
    sys.exit(main())
