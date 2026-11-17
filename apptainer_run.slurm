#!/usr/bin/env bash
set -euo pipefail
export GUDA_PROFILE="apptainer"
exec "$(cd "$(dirname "$0")" && pwd)/run_GUDA.slurm" "$@"
