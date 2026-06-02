#!/usr/bin/bash
#SBATCH -J GG_GUDA
#SBATCH -c 10
#SBATCH --mem=50G
#SBATCH -t 06-23:00:00
#SBATCH -o GG_GUDA_%j.out
#SBATCH -e GG_GUDA_%j.err
export NXF_OPTS='-Xms16g -Xmx100g'
set -euo pipefail
module load graphviz/14.1.2
module load apptainer/1.4.5
module load nextflow/25.10.4


# Keep Nextflow work + cache local to the directory where you submit the job
export NXF_HOME="${NXF_HOME:-$PWD/.nextflow}"

# Ensure these directories exist and are writable (prevents Apptainer cache/tmp path errors)
mkdir -p "$PWD/work" "$PWD/apptainer_cache" "$PWD/apptainer_tmp"

# Apptainer-native env vars
export APPTAINER_CACHEDIR="$PWD/apptainer_cache"
export APPTAINER_TMPDIR="$PWD/apptainer_tmp"

# Nextflow also honors apptainer.cacheDir in nextflow.config, but setting these makes the behavior explicit
export NXF_APPTAINER_CACHEDIR="$PWD/apptainer_cache"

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


nextflow run GUDA/main.nf \
  -profile slurm,apptainer \
  "${CONFIG_ARGS[@]}" \
  --samplesheet samplesheet.csv \
  --outdir GG_assembly_result \
  --busco_lineage aves_odb10 \
  --augustus_species chicken \
  --run_repeats true \
  --dfam_parts 0,2 \
  -resume
