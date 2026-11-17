#!/usr/bin/bash
#SBATCH -J DM_GUDA
#SBATCH -c 10
#SBATCH --mem=50G
#SBATCH -t 06-23:00:00
#SBATCH -o DM_GUDA_%j.out
#SBATCH -e DM_GUDA_%j.err
export NXF_OPTS='-Xms16g -Xmx80g'
set -euo pipefail
module load graphviz/4.0
module load apptainer/1.5.4
#module load anaconda
module load nextflow/26.10.4


# Keep Nextflow work + cache local to the directory where you submit the job
export NXF_HOME="${NXF_HOME:-$PWD/.nextflow}"

# Ensure these directories exist and are writable (prevents Apptainer cache/tmp path errors)
mkdir -p "$PWD/work" "$PWD/apptainer_cache" "$PWD/apptainer_tmp"

# Apptainer-native env vars
export APPTAINER_CACHEDIR="$PWD/apptainer_cache"
export APPTAINER_TMPDIR="$PWD/apptainer_tmp"

# Nextflow also honors apptainer.cacheDir in nextflow.config, but setting these makes the behavior explicit
export NXF_APPTAINER_CACHEDIR="$PWD/apptainer_cache"


nextflow run GUDA/main.nf -profile apptainer -c custom_apptainer.config --samplesheet samplesheet.csv --outdir DM_assembly_result --busco_lineage diptera_odb12 --augustus_species fly --run_repeats true --dfam_parts 0 -resume