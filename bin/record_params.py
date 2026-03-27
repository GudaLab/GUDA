#!/usr/bin/env python3
import argparse, json, time
from pathlib import Path

def main():
    ap = argparse.ArgumentParser(description="(Legacy) Record pipeline parameters.")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--genome_size", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    data = {
        "timestamp_unix": int(time.time()),
        "samplesheet": str(Path(args.samplesheet).resolve()),
        "genome_size": args.genome_size,
        "outdir": args.outdir,
    }
    Path(args.out).write_text(json.dumps(data, indent=2), encoding="utf-8")

if __name__ == "__main__":
    main()
