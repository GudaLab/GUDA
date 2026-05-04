#!/usr/bin/env bash
set -euo pipefail
export GUDA_PROFILE="docker"
exec "$(cd "$(dirname "$0")" && pwd)/run_GUDA.slurm" "$@"
