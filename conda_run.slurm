#!/usr/bin/bash
#SBATCH -J DM_GUDA_conda
#SBATCH -c 20
#SBATCH --mem=100G
#SBATCH -t 25-23:00:00
#SBATCH -o DM_GUDA_conda%j.out
#SBATCH -e DM_GUDA_conda%j.err
export NXF_OPTS='-Xms16g -Xmx80g'
set -euo pipefail
module load graphviz/14.1.2
module load anaconda/24.5.0
module load nextflow/25.10.4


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

nextflow run "$PIPELINE_DIR/main.nf" \
  -profile conda \
  -c "$PIPELINE_DIR/custom_conda.config" \
  --samplesheet samplesheet.csv \
  --outdir DM_assembly_result_conda \
  --busco_lineage diptera_odb10 \
  --augustus_species fly \
  --run_repeats true \
  --dfam_parts '0,1' \
  --conda_env_root "$CONDA_ENV_ROOT" \
  -resume