#!/usr/bin/env python3
"""make_samplesheet.py

Create/update GUDA samplesheet.csv.

Samplesheet columns (v30+):
  genome_name,read_type,fastq_1,fastq_2,genome_size

- read_type: long | short
- For long reads (ONT/PacBio): use fastq_1 and leave fastq_2 blank.
- For short reads (Illumina): fastq_2 is optional; if omitted, GUDA can infer R2 from R1
  using these patterns (in order):
    _R1 -> _R2
    _1  -> _2
    -R1 -> -R2
    .R1. -> .R2.

This script helps generate the samplesheet from a directory or explicit FASTQ list.
"""

import argparse
from pathlib import Path
from typing import List, Optional, Tuple, Dict

FASTQ_EXTS = (".fastq", ".fq", ".fastq.gz", ".fq.gz")

R2_PATTERNS = [
    ("_R1", "_R2"),
    ("_1", "_2"),
    ("-R1", "-R2"),
    (".R1.", ".R2."),
]


def is_fastq(p: Path) -> bool:
    n = p.name.lower()
    return any(n.endswith(ext) for ext in FASTQ_EXTS)


def find_fastqs(fastq_dir: Path) -> List[Path]:
    return sorted([p for p in fastq_dir.rglob("*") if p.is_file() and is_fastq(p)])


def infer_r2_from_r1(r1: Path) -> Optional[Path]:
    name = r1.name
    for a, b in R2_PATTERNS:
        if a in name:
            cand = r1.with_name(name.replace(a, b, 1))
            if cand.exists():
                return cand
    return None


def looks_like_r2(p: Path) -> bool:
    n = p.name
    return any(tag in n for tag in ("_R2", "_2", "-R2", ".R2."))


def generate_short_rows(files: List[Path]) -> List[Tuple[Path, Optional[Path]]]:
    """Return list of (R1, R2|None). Pairing is best-effort.

    - If a file looks like R2 and a corresponding R1 exists, it will be skipped.
    - If a file looks like R1, we try to infer R2 using the allowed patterns.
    - Otherwise we treat it as single-end.
    """
    files = sorted({p.resolve() for p in files})
    files_set = {p for p in files}

    # Build reverse lookup: possible R2->R1 mapping
    r1_for_r2: Dict[Path, Path] = {}
    for p in files:
        # Try to see if p is an R1 with an inferred R2
        r2 = infer_r2_from_r1(p)
        if r2 and r2 in files_set:
            r1_for_r2[r2] = p

    rows: List[Tuple[Path, Optional[Path]]] = []
    for p in files:
        # Skip R2 if it has a mapped R1
        if p in r1_for_r2:
            continue

        r2 = infer_r2_from_r1(p)
        if r2 and r2 in files_set:
            rows.append((p, r2))
        else:
            # If it looks like an R2 but we didn't find R1, keep as single-end
            rows.append((p, None))

    return rows


def main() -> None:
    ap = argparse.ArgumentParser(
        description=(
            "Create/update GUDA samplesheet.csv (columns: genome_name,read_type,fastq_1,fastq_2,genome_size). "
            "Supports multiple rows per genome (multiple FASTQs / lanes)."
        )
    )
    ap.add_argument("--genome_name", required=True, help="Genome/sample name (used for grouping).")
    ap.add_argument("--read_type", required=True, choices=["long", "short"], help="Read type: long or short")
    ap.add_argument("--genome_size", required=True, help="Estimated genome size (e.g. 200m, 2.7g, 900k).")
    ap.add_argument("--out", required=True, help="Output CSV path (e.g. samplesheet.csv).")

    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--fastq_dir", help="Directory containing FASTQ/FASTQ.GZ files (searched recursively).")
    src.add_argument("--fastq", action="append", help="FASTQ file path (repeatable).")

    ap.add_argument("--append", action="store_true", help="Append to --out if it exists (otherwise overwrite).")
    args = ap.parse_args()

    genome_name = args.genome_name.strip()
    if not genome_name:
        raise SystemExit("ERROR: --genome_name is empty")

    out = Path(args.out).expanduser().resolve()
    out.parent.mkdir(parents=True, exist_ok=True)

    files: List[Path] = []
    if args.fastq_dir:
        d = Path(args.fastq_dir).expanduser().resolve()
        if not d.exists():
            raise SystemExit(f"ERROR: fastq_dir not found: {d}")
        files = find_fastqs(d)
        if not files:
            raise SystemExit(f"ERROR: no FASTQ files found under {d} (extensions: {FASTQ_EXTS})")
    else:
        for f in args.fastq or []:
            p = Path(f).expanduser().resolve()
            if not p.exists():
                raise SystemExit(f"ERROR: FASTQ not found: {p}")
            if not is_fastq(p):
                raise SystemExit(f"ERROR: Not a FASTQ/FASTQ.GZ: {p}")
            files.append(p)

    write_header = True
    mode = "w"
    if args.append and out.exists():
        write_header = False
        mode = "a"

    with out.open(mode, encoding="utf-8") as fh:
        if write_header:
            fh.write("genome_name,read_type,fastq_1,fastq_2,genome_size\n")

        if args.read_type == "long":
            for fq in sorted(files):
                fh.write(f"{genome_name},long,{fq},,{args.genome_size}\n")
        else:
            rows = generate_short_rows(files)
            for r1, r2 in rows:
                if r2:
                    fh.write(f"{genome_name},short,{r1},{r2},{args.genome_size}\n")
                else:
                    fh.write(f"{genome_name},short,{r1},,{args.genome_size}\n")


if __name__ == "__main__":
    main()
