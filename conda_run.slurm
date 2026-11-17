#!/usr/bin/bash
#SBATCH -J DM_GUDA_conda
#SBATCH -c 20
#SBATCH --mem=100G
#SBATCH -t 25-23:00:00
#SBATCH -o DM_GUDA_conda%j.out
#SBATCH -e DM_GUDA_conda%j.err
export NXF_OPTS='-Xms16g -Xmx80g'
set -euo pipefail
export NXF_VER="${NXF_VER:-26.10.4}"
if type module >/dev/null 2>&1; then
  module load "${GUDA_GRAPHVIZ_MODULE:-graphviz/14.1.2}" || true
  module load "${GUDA_CONDA_MODULE:-anaconda/24.5.0}"
  module load "${GUDA_NEXTFLOW_MODULE:-nextflow/26.10.4}"
fi
command -v nextflow >/dev/null 2>&1 || { echo "ERROR: nextflow is unavailable." >&2; exit 3; }
command -v conda >/dev/null 2>&1 || { echo "ERROR: conda is unavailable." >&2; exit 3; }
nextflow -version


# Paths
PIPELINE_DIR="$PWD/GUDA_nextflow_pipeline"

# Java memory for Nextflow itself
export NXF_OPTS='-Xms16g -Xmx80g'

# Keep Nextflow/cache/work local to the submit directory
export NXF_HOME="${NXF_HOME:-$PWD/.nextflow}"
export NXF_WORK="$PWD/work"

# Conda package/env/tmp directories
export TMPDIR="$PWD/conda_tmp"
export CONDA_PKGS_DIRS="$PWD/conda_pkgs"
export CONDA_ENV_ROOT="$PWD/conda/tool_envs"
export CONDA_ENVS_PATH="$CONDA_ENV_ROOT"
export NXF_CONDA_CACHEDIR="$CONDA_ENV_ROOT"

mkdir -p \
  "$NXF_HOME" \
  "$NXF_WORK" \
  "$TMPDIR" \
  "$CONDA_PKGS_DIRS" \
  "$CONDA_ENV_ROOT"

# Activate conda shell support for the runtime bootstrap step
eval "$(conda shell.bash hook)"

# Pre-create reusable named tool environments so tasks do not fail looking for:
#   conda/tool_envs/<tool>-<version>
bash "$PIPELINE_DIR/bin/prepare_runtime_assets.sh" \
  conda \
  "$PIPELINE_DIR" \
  "$PWD" \
  "$CONDA_ENV_ROOT"

# No extra config is used by default. Set GUDA_CONFIG_FILE=/path/name.config,
# or pass --config /path/name.config after the script name, to use any .config file.
CONFIG_FILE="${GUDA_CONFIG_FILE:-none}"
while [[ $# -gt 0 ]]; do
  case "$1" in
    -c|--config)
      [[ $# -ge 2 ]] || { echo "ERROR: $1 requires a .config file path" >&2; exit 2; }
      CONFIG_FILE="$2"
      shift 2
      ;;
    --config=*)
      CONFIG_FILE="${1#*=}"
      shift
      ;;
    --no-config)
      CONFIG_FILE="none"
      shift
      ;;
    *)
      echo "ERROR: unknown argument: $1" >&2
      exit 2
      ;;
  esac
done
CONFIG_ARGS=()
case "${CONFIG_FILE,,}" in
  ''|none|false|off|-)
    CONFIG_FILE=""
    echo "[GUDA] Runtime config: built-in nextflow.config only"
    ;;
  *)
    [[ -f "$CONFIG_FILE" ]] || { echo "ERROR: runtime config not found: $CONFIG_FILE" >&2; exit 4; }
    CONFIG_ARGS=(-c "$CONFIG_FILE")
    echo "[GUDA] Runtime config: $CONFIG_FILE"
    ;;
esac

nextflow run "$PIPELINE_DIR/main.nf" \
  -profile slurm,conda \
  "${CONFIG_ARGS[@]}" \
  --samplesheet samplesheet.csv \
  --outdir DM_assembly_result_conda \
  --busco_lineage diptera_odb10 \
  --augustus_species fly \
  --run_repeats true \
  --dfam_parts 0 \
  --conda_env_root "$CONDA_ENV_ROOT" \
  -resume
