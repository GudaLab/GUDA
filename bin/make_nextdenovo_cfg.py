#!/usr/bin/env python3
import argparse
from pathlib import Path

TEMPLATE = """[General]
job_type = local
job_prefix = nextDenovo
task = all
rewrite = yes
deltmp = yes
parallel_jobs = 1
input_type = raw
read_type = ont
input_fofn = {fofn}
workdir = {workdir}

[correct_option]
read_cutoff = 1k
genome_size = {genome_size}
sort_options = -m 50g -t {threads}
minimap2_options_raw = -t {threads}
pa_correction = 1
correction_options = -p {threads}

[assemble_option]
minimap2_options_cns = -t {threads}
nextgraph_options = -a 1
"""

def main():
    ap = argparse.ArgumentParser(description="Generate a NextDenovo config for GUDA.")
    ap.add_argument("--fofn", required=True, help="FOFN file listing raw reads (one FASTQ path per line).")
    ap.add_argument("--genome_size", required=True, help="Genome size string (e.g. 200m, 2.7g).")
    ap.add_argument("--workdir", required=True, help="Working directory for NextDenovo.")
    ap.add_argument("--threads", type=int, default=32, help="Threads.")
    ap.add_argument("--mem", default="1000g", help="Memory string for sort_options (e.g. 1000g).")
    ap.add_argument("--out", required=True, help="Output config filename.")
    args = ap.parse_args()

    fofn = Path(args.fofn).resolve()
    if not fofn.exists():
        raise SystemExit(f"ERROR: fofn not found: {fofn}")

    workdir = Path(args.workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)

    cfg = TEMPLATE.format(
        fofn=str(fofn),
        workdir=str(workdir),
        genome_size=args.genome_size,
        threads=args.threads
    )
    # patch mem in sort_options (keep default 50g unless user overrides)
    cfg = cfg.replace("sort_options = -m 50g", f"sort_options = -m {args.mem}")

    out = Path(args.out)
    out.write_text(cfg, encoding="utf-8")

if __name__ == "__main__":
    main()
