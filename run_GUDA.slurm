#!/usr/bin/env bash
#SBATCH -J GUDA_nf
#SBATCH -c 10
#SBATCH --mem=100G
#SBATCH -t 29-04:00:00
#SBATCH -o GUDA_nf_%j.out
#SBATCH -e GUDA_nf_%j.err

set -euo pipefail
GUDA_LAUNCHER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
cd "${SLURM_SUBMIT_DIR:-$PWD}"

export NXF_OPTS="${NXF_OPTS:--Xms2g -Xmx16g}"

PROFILE="${GUDA_PROFILE:-}"
if [[ $# -gt 0 ]]; then
  case "$1" in
    apptainer|conda|docker)
      PROFILE="$1"
      shift
      ;;
  esac
fi
PROFILE="${PROFILE:-conda}"

CONFIG_FILE="${GUDA_CONFIG_FILE:-none}"
POSITIONAL_ARGS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --profile)
      [[ $# -ge 2 && -n "$2" ]] || { echo "ERROR: --profile requires apptainer, conda, or docker" >&2; exit 2; }
      PROFILE="$2"
      shift 2
      ;;
    --profile=*)
      PROFILE="${1#*=}"
      shift
      ;;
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
      POSITIONAL_ARGS+=( "$1" )
      shift
      ;;
  esac
done
set -- "${POSITIONAL_ARGS[@]}"

case "$PROFILE" in
  apptainer|conda|docker) ;;
  *)
    echo "ERROR: unsupported profile '$PROFILE'. Use apptainer, conda, or docker." >&2
    exit 2
    ;;
esac

# A fresh extracted checkout can be launched without a positional path. Resolve
# the script directory before cd above, while preserving explicit path overrides.
DEFAULT_PIPELINE_DIR="$GUDA_LAUNCHER_DIR"
if [[ -f "$PWD/main.nf" ]]; then DEFAULT_PIPELINE_DIR="$PWD"; fi
PIPELINE_DIR="${1:-$DEFAULT_PIPELINE_DIR}"
SAMPLESHEET="${2:-samplesheet.csv}"
OUTDIR="${3:-assembly_result_${PROFILE}}"
BUSCO_LINEAGE="${4:-diptera_odb10}"
AUGUSTUS_SPECIES="${5:-fly}"
RUN_ROOT="${GUDA_RUN_ROOT:-$PWD}"
WORKDIR="${GUDA_WORKDIR:-${RUN_ROOT}/work_${PROFILE}}"
CONDA_ENV_ROOT="${GUDA_CONDA_ENV_ROOT:-${RUN_ROOT}/conda/tool_envs}"
BOOTSTRAP_RUNTIME_ASSETS="${BOOTSTRAP_RUNTIME_ASSETS:-${GUDA_BOOTSTRAP_RUNTIME_ASSETS:-true}}"
mkdir -p "$WORKDIR" "$OUTDIR/pipeline_info" "$CONDA_ENV_ROOT"
export NXF_HOME="${NXF_HOME:-${RUN_ROOT}/.nextflow_${PROFILE}}"
mkdir -p "$NXF_HOME"

# Override these module names if your cluster uses different names. A preloaded
# executable is also supported on systems without environment modules.
export NXF_VER="${NXF_VER:-26.10.4}"
if type module >/dev/null 2>&1; then
  module load "${GUDA_GRAPHVIZ_MODULE:-graphviz/4.0}" || true
  module load "${GUDA_NEXTFLOW_MODULE:-nextflow/26.10.4}"
fi

case "$PROFILE" in
  conda)
    if type module >/dev/null 2>&1; then
      module load "${GUDA_CONDA_MODULE:-anaconda/25.3}" || module load anaconda/24.5.0 || module load anaconda || true
    fi
    command -v conda >/dev/null 2>&1 || { echo "ERROR: conda profile selected but conda is unavailable." >&2; exit 3; }
    export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-${RUN_ROOT}/conda_cache}"
    export CONDA_TMPDIR="${CONDA_TMPDIR:-${RUN_ROOT}/conda_tmp}"
    CONDA_CACHE_DIR="${GUDA_CONDA_CACHE:-${NXF_CONDA_CACHEDIR:-${RUN_ROOT}/conda_env_cache}}"
    export NXF_CONDA_CACHEDIR="$CONDA_CACHE_DIR"
    export CONDA_ENVS_PATH="$CONDA_ENV_ROOT"
    mkdir -p "$CONDA_PKGS_DIRS" "$CONDA_TMPDIR" "$NXF_CONDA_CACHEDIR" "$CONDA_ENV_ROOT"
    eval "$(conda shell.bash hook)"
    ;;
  apptainer)
    if type module >/dev/null 2>&1; then
      module load "${GUDA_APPTAINER_MODULE:-apptainer/1.5.4}"
    fi
    command -v apptainer >/dev/null 2>&1 || { echo "ERROR: apptainer profile selected but apptainer is unavailable." >&2; exit 3; }
    export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-${RUN_ROOT}/apptainer_cache}"
    export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-${RUN_ROOT}/apptainer_tmp}"
    export NXF_APPTAINER_CACHEDIR="${NXF_APPTAINER_CACHEDIR:-$APPTAINER_CACHEDIR}"
    mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR" "$NXF_APPTAINER_CACHEDIR"
    apptainer --version
    ;;
  docker)
    if type module >/dev/null 2>&1; then module load "${GUDA_DOCKER_MODULE:-docker}" || true; fi
    command -v docker >/dev/null 2>&1 || { echo "ERROR: docker profile selected but docker is unavailable." >&2; exit 3; }
    ;;
esac

command -v nextflow >/dev/null 2>&1 || { echo "ERROR: nextflow is unavailable." >&2; exit 3; }
nextflow -version
[[ -f "$PIPELINE_DIR/main.nf" ]] || { echo "ERROR: pipeline script not found: $PIPELINE_DIR/main.nf" >&2; exit 4; }
[[ -f "$SAMPLESHEET" ]] || { echo "ERROR: samplesheet not found: $SAMPLESHEET" >&2; exit 4; }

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

EXTRA_ARGS="${EXTRA_ARGS:-}"
RUN_REPEATS="${RUN_REPEATS:-true}"
SKIP_REPEATMODELER="${SKIP_REPEATMODELER:-false}"
SKIP_REPEATMASKER="${SKIP_REPEATMASKER:-false}"
REPEATMASKER_ENGINE="${REPEATMASKER_ENGINE:-rmblast}"
DFAM_RELEASE="${DFAM_RELEASE:-Dfam_4.0}"
DFAM_PREFIX="${DFAM_PREFIX:-dfam40}"
DFAM_PARTS="${DFAM_PARTS:-0}"
REPEATMODELER_LOCAL="${REPEATMODELER_LOCAL:-false}"

cleanup() {
  echo "[GUDA] Caught termination signal - attempting to cancel workflow" >&2
  local sid
  sid=$(grep -m1 'Session UUID' .nextflow.log 2>/dev/null | awk '{print $NF}' || true)
  if [[ -n "${sid:-}" ]]; then
    nextflow kill "$sid" || true
  fi
}
trap cleanup INT TERM

# Validate before spending time downloading container images or Conda packages.
# Nextflow 26.10 sends diagnostics to stderr; keep stderr separate from this
# machine-readable effective configuration.
nextflow config "$PIPELINE_DIR" \
  -profile "slurm,${PROFILE}" \
  "${CONFIG_ARGS[@]}" \
  > "$OUTDIR/pipeline_info/effective_config.txt"

if [[ "$BOOTSTRAP_RUNTIME_ASSETS" == "true" || "$BOOTSTRAP_RUNTIME_ASSETS" == "1" ]]; then
  bash "$PIPELINE_DIR/bin/prepare_runtime_assets.sh" "$PROFILE" "$PIPELINE_DIR" "$RUN_ROOT" "$CONDA_ENV_ROOT"
fi

cmd=(
  nextflow run "$PIPELINE_DIR/main.nf"
  -profile "slurm,${PROFILE}"
  "${CONFIG_ARGS[@]}"
  --samplesheet "$SAMPLESHEET"
  --outdir "$OUTDIR"
  --conda_env_root "$CONDA_ENV_ROOT"
  -work-dir "$WORKDIR"
  --workdir "$WORKDIR"
  --run_id "${SLURM_JOB_ID:-manual}"
  --busco_lineage "$BUSCO_LINEAGE"
  --augustus_species "$AUGUSTUS_SPECIES"
  --run_repeats "$RUN_REPEATS"
  --skip_repeatmodeler "$SKIP_REPEATMODELER"
  --skip_repeatmasker "$SKIP_REPEATMASKER"
  --repeatmasker_engine "$REPEATMASKER_ENGINE"
  --dfam_release "$DFAM_RELEASE"
  --dfam_prefix "$DFAM_PREFIX"
  --dfam_parts "$DFAM_PARTS"
  --repeatmodeler_local "$REPEATMODELER_LOCAL"
  -resume
)

if [[ -n "$EXTRA_ARGS" ]]; then
  # EXTRA_ARGS is intentionally word-split so users can pass normal CLI fragments.
  # shellcheck disable=SC2206
  extra_parts=( $EXTRA_ARGS )
  cmd+=( "${extra_parts[@]}" )
fi

"${cmd[@]}"
