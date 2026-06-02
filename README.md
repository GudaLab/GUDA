# GUDA - Genome Unified De novo Assembly & Annotation

GUDA is a Nextflow DSL2 pipeline for de novo assembly, repeat masking, annotation, and QC from both long-read and short-read data. The runtime is selectable at launch time: **conda**, **apptainer**, or **docker**.

## What the pipeline does

### Long reads (`read_type=long`)
1. NanoPlot QC before trimming
2. Long-read trimming/filtering with chopper
3. NanoPlot QC after trimming
4. Assembly with Flye, Raven, Shasta, NextDenovo, and Canu

### Short reads (`read_type=short`)
1. FastQC before trimming
2. Trimming and filtering with fastp
3. FastQC after trimming
4. Assembly with SPAdes, SOAPdenovo2, ABySS, MaSuRCA, and Velvet

### Shared downstream steps
1. QUAST on raw assemblies
2. Optional RepeatModeler2 + RepeatMasker soft-masking
3. QUAST on masked assemblies
4. BUSCO on raw and masked assemblies
5. AUGUSTUS + gffread on raw and masked assemblies
6. MultiQC summary
7. `pipeline_info/` run metadata, trace, report, timeline, DAG, parameters, and software versions

## Runtime selection and cache reuse

GUDA supports three runtime profiles:

- `-profile conda`
- `-profile apptainer`
- `-profile docker`

On Slurm clusters, combine the Slurm profile with one runtime profile:

- `-profile slurm,conda`
- `-profile slurm,apptainer`
- `-profile slurm,docker`

Use `-profile slurm,<runtime>` when each pipeline process should be submitted as its own Slurm child job. Use only `-profile conda`, `-profile apptainer`, or `-profile docker` for local/non-Slurm execution, or only when a user config deliberately sets the executor.

The package is set up so existing runtime assets are reused instead of downloaded again:

- **Conda**: each tool gets a named reusable environment under `--conda_env_root`, such as `fastqc-0.12.1`, `busco-6.0.0`, and `repeatmasker-4.2.2`.
- **Docker**: images are pulled only if `docker image inspect` does not already find them locally.
- **Apptainer**: images are cached under `APPTAINER_CACHEDIR` / `NXF_APPTAINER_CACHEDIR`. GUDA warms that cache once and skips repeated warming on later runs.

Key runtime paths:

- `--conda_env_root /path/to/conda/tool_envs`
- `NXF_CONDA_CACHEDIR=/path/to/conda/env_cache`
- `APPTAINER_CACHEDIR=/path/to/apptainer_cache`
- `NXF_APPTAINER_CACHEDIR=/path/to/apptainer_cache`


## Requirements
- Linux is recommended for full HPC assembly runs.
- Practical large-genome runs commonly need about 56 to 72 CPUs and at least 250 GB RAM for the heaviest assemblers.
- Smaller genomes or QC-only runs can use fewer resources, but long-read assembly, hybrid SPAdes, Canu, Flye, and repeat annotation often need more memory and time.

## Included Slurm launchers

The package contains one generic Slurm launcher and compatibility wrappers:

- `example_slurm_files/apptainer/apptainer_run.slurm` and `example_slurm_files/apptainer/custom_apptainer.config`
- `example_slurm_files/conda/conda_run.slurm` and `example_slurm_files/conda/custom_conda.config`
- `run_GUDA_conda.slurm`, `run_GUDA_apptainer.slurm`, and `run_GUDA_docker.slurm` wrappers around the generic `run_GUDA.slurm`

The launcher scripts do not add an extra config file by default. To use any Nextflow config file, pass any file name ending in `.config`; it does not need to be named `custom_*.config`:

```bash
sbatch run_GUDA.slurm --profile apptainer --config my_cluster.config
sbatch run_GUDA_apptainer.slurm --config lab_hpc.config
GUDA_CONFIG_FILE=my_cluster.config sbatch run_GUDA_conda.slurm
```

To force the built-in `nextflow.config` only:

```bash
sbatch run_GUDA.slurm --profile docker --no-config
```

You can also pass a config file directly to Nextflow:

```bash
nextflow run main.nf -profile slurm,apptainer -c my_cluster.config --samplesheet samplesheet.csv --outdir assembly_result
```

### Launcher environment variables

- `GUDA_PROFILE`: `conda`, `apptainer`, or `docker`
- `GUDA_CONFIG_FILE`: optional config file with any `.config` name; leave unset, or set to `none`, `false`, `off`, or `-`, to run with only the built-in `nextflow.config`
- `GUDA_RUN_ROOT`: base directory for `.nextflow`, work, caches, and reusable assets
- `GUDA_WORKDIR`: explicit Nextflow work directory
- `GUDA_CONDA_ENV_ROOT`: named reusable Conda env directory
- `GUDA_CONDA_CACHE`: Nextflow Conda cache directory
- `BOOTSTRAP_RUNTIME_ASSETS` or `GUDA_BOOTSTRAP_RUNTIME_ASSETS`: `true` or `false`
- `EXTRA_ARGS`: extra Nextflow CLI fragments appended to the launch command

### Slurm resource behavior

By default, GUDA does not copy the parent `sbatch` CPU and memory allocation into every process:

```groovy
params.use_slurm_allocation = false
```

With the default setting, `#SBATCH -c` and `#SBATCH --mem` reserve resources for the Nextflow driver job only. Child tool jobs use the resource values from `nextflow.config`, command-line parameters, or the supplied `.config` file.

This default is defined in the base `nextflow.config`, so it applies whether or not a custom `-c *.config` file is used, unless the custom config explicitly overrides it.

To intentionally run all tools inside the current parent `sbatch` allocation, enable allocation mode:

```bash
nextflow run main.nf -profile slurm,apptainer --use_slurm_allocation true --samplesheet samplesheet.csv --outdir assembly_result
```

In allocation mode, GUDA uses the parent Slurm allocation CPU/RAM values for processes and runs the workflow inside that allocation instead of creating separate child Slurm jobs. Leave `--use_slurm_allocation false` for normal Slurm child-job execution.

### Custom config files

Custom config files are optional and can have any name ending in `.config`, such as `my_cluster.config`, `lab_hpc.config`, or `gpu_partition.config`. Put only the site-specific changes in the custom config:

```groovy
params {
  use_slurm_allocation = false
  max_cpus_per_node = 78
  max_mem_per_node = '480 GB'
}

process {
  queueSize = 20

  withName: 'SPADES' {
    cpus = 78
    memory = '480 GB'
    time = '20d'
  }
}
```

Do not add `useSlurmAllocationResources` as a `process` directive in a config file. It is not a Nextflow directive; use `params.use_slurm_allocation = false` or the command-line flag `--use_slurm_allocation false` instead.

## Samplesheet format

Required columns:

- `genome_name`
- `read_type` (`long` or `short`)
- `fastq_1`
- `fastq_2` (optional; used for short paired-end data)
- `genome_size` (examples: `200m`, `2.7g`, `900k`)

Example:

```csv
genome_name,read_type,fastq_1,fastq_2,genome_size
GenomeA,long,/path/to/ont.fastq.gz,,200m
GenomeB,short,/path/to/sample_R1.fastq.gz,/path/to/sample_R2.fastq.gz,200m
GenomeC,short,/path/to/sample.fastq.gz,,200m
```

If `fastq_2` is blank for short reads, GUDA tries to infer R2 from `_R1`, `_1`, `-R1`, or `.R1.` naming patterns.

You can also generate a samplesheet automatically:

```bash
python3 bin/make_samplesheet.py --genome_name GenomeA --read_type long --fastq_dir /path/to/long_fastqs --genome_size 200m --out samplesheet.csv
# Adding multiple samples
python3 bin/make_samplesheet.py --genome_name GenomeB --read_type short --fastq_dir /path/to/illumina_fastqs --genome_size 200m --out samplesheet.csv --append
```

## Important workflow notes
- Choose valid names from the AUGUSTUS species list: https://github.com/GudaLab/GUDA/blob/main/docs/augustus_species.txt, default is `generic` 
- Choose valid names BUSCO lineages: https://github.com/GudaLab/GUDA/blob/main/docs/busco_lineages.txt, and  BUSCO lineage default is `diptera_odb12`
- Choose valid dfam_parts family database documentation: https://www.dfam.org/releases/current/families/FamDB/README.txt, default is 0
- `-resume` only resumes runs that share the same Nextflow work directory/cache. If Nextflow says the project has never run before, the previous work directory or `.nextflow` cache was not found from the current launch location.
- If temporary storage is limited on your server, assign a larger location through Slurm or a custom `.config` file.
```groovy
env {
  TMPDIR = '/path/to/TMPDir'
}
```

## Minimal CLI examples

These examples use normal Slurm child-job mode. For local/non-Slurm runs, remove `slurm,` from the profile.

### Conda

```bash
export NXF_HOME="${NXF_HOME:-$PWD/.nextflow}"
export NXF_WORK="$PWD/work"
export TMPDIR="$PWD/conda_tmp"
export CONDA_PKGS_DIRS="$PWD/conda_pkgs"
export CONDA_ENV_ROOT="$PWD/conda/tool_envs"
export CONDA_ENVS_PATH="$CONDA_ENV_ROOT"
export NXF_CONDA_CACHEDIR="$CONDA_ENV_ROOT"

# With any user config file
nextflow run main.nf -profile slurm,conda -c my_cluster.config --samplesheet samplesheet.csv --outdir assembly_result_conda --conda_env_root "$PWD/conda/tool_envs"

# Without an extra config file
nextflow run main.nf -profile slurm,conda --samplesheet samplesheet.csv --outdir assembly_result_conda --conda_env_root "$PWD/conda/tool_envs"
```

### Apptainer

```bash
mkdir -p apptainer_cache apptainer_tmp
export APPTAINER_CACHEDIR="$PWD/apptainer_cache"
export APPTAINER_TMPDIR="$PWD/apptainer_tmp"
export NXF_APPTAINER_CACHEDIR="$APPTAINER_CACHEDIR"

# With any user config file
nextflow run main.nf -profile slurm,apptainer -c my_cluster.config --samplesheet samplesheet.csv --outdir assembly_result_apptainer

# Without an extra config file
nextflow run main.nf -profile slurm,apptainer --samplesheet samplesheet.csv --outdir assembly_result_apptainer
```

### Docker

```bash
# With any user config file
nextflow run main.nf -profile slurm,docker -c my_cluster.config --samplesheet samplesheet.csv --outdir assembly_result_docker

# Without an extra config file
nextflow run main.nf -profile slurm,docker --samplesheet samplesheet.csv --outdir assembly_result_docker
```


## Common runs

The commands below use `-profile slurm,apptainer`. Replace this with `-profile slurm,conda`, `-profile slurm,docker`, or a local runtime profile as needed.

### Minimal run
```bash
nextflow run main.nf -profile slurm,apptainer --samplesheet samplesheet.csv --outdir assembly_result
```

### Skip QC and trimming
```bash
nextflow run main.nf -profile slurm,apptainer --samplesheet samplesheet.csv --outdir assembly_result --skip_qc --skip_trimming
```

### Run only assembly and skip downstream steps
```bash
nextflow run main.nf -profile slurm,apptainer --samplesheet samplesheet.csv --outdir assembly_result --assembly_only
```

### Skip a specific assembler, for example SPAdes
```bash
nextflow run main.nf -profile slurm,apptainer --samplesheet samplesheet.csv --outdir assembly_result --skip_spades
```

### Run annotation and repeat masking
```bash
nextflow run main.nf -profile slurm,apptainer --samplesheet samplesheet.csv --outdir assembly_result --busco_lineage aves_odb10 --augustus_species chicken --run_repeats true --dfam_parts 0,2
```

### Skip repeats and annotation
```bash
nextflow run main.nf -profile slurm,apptainer --samplesheet samplesheet.csv --outdir assembly_result --skip_repeatmodeler --skip_repeatmasker --skip_busco --skip_augustus
```

### Resume a stopped run
```bash
nextflow run main.nf -profile slurm,apptainer --samplesheet samplesheet.csv --outdir assembly_result --assembly_only -resume
```

## Important extra-argument parameters

These parameters let users pass important tool-specific options without editing the workflow:

- QC and trimming: `--nanoplot_args`, `--chopper_args`, `--fastqc_args`, `--fastp_args`
- Short-read assembly: `--spades_args`, `--soapdenovo2_args`, `--abyss_args`, `--velveth_args`, `--velvetg_args`
- Long-read assembly: `--flye_args`, `--raven_args`, `--shasta_args`, `--nextdenovo_args`, `--canu_args`
- Evaluation and annotation: `--busco_prefetch_args`, `--busco_args`, `--augustus_args`, `--gffread_args`, `--quast_args`, `--multiqc_args`
- Repeat workflow: `--repeatmodeler_args`, `--repeatmasker_args`, `--dfam_wget_args`

Examples:

```bash
--fastp_args "--detect_adapter_for_pe --trim_poly_g"
--quast_args "--min-contig 500"
--busco_args "--offline"
--flye_args "--meta"
```

## High-value toggles

```bash
--run_repeats false
--skip_repeatmodeler true
--skip_repeatmasker true
--skip_busco true
--skip_augustus true
--skip_multiqc true
--skip_qc true
--skip_trimming true
--assembly_only true
```

Assembler-specific skip flags:

```bash
--skip_flye true
--skip_raven true
--skip_shasta true
--skip_nextdenovo true
--skip_canu true
--skip_spades true
--skip_abyss true
--skip_soapdenovo2 true
--skip_masurca true
--skip_velvet true
```

## Output locations

Important output directories under `--outdir`:

- `QC/before_trimming/`
- `QC/after_trimming/`
- `Assembly/`
- `quast_befor_masking/`
- `RepeatModeler_result/`
- `RepeatMasker_resources/`
- `RepeatMasker_result/`
- `quast_after_masking/`
- `Busco_lineage/`
- `Busco_masked/`
- `Annotation_result/`
- `MultiQC/`
- `pipeline_info/`

## Complete CLI parameter reference

The following tables are synchronized with `nextflow.config` defaults in this package.

### Workflow and runtime

| Parameter | Default |
|---|---|
| `--run_id` | `null` |
| `--slurm_queue` | `null` |
| `--slurm_extra` | `null` |
| `--use_slurm_allocation` | `false` |
| `--slurm_allocation_cpus` | Slurm allocation CPUs, else `null` |
| `--slurm_allocation_mem` | Slurm allocation memory, else `null` |
| `--max_cpus_per_node` | `64` |
| `--max_mem_per_node` | `'250 GB'` |
| `--slurm_cancel_on_exit` | `false` |
| `--workdir` | `null` |
| `--state_dir` | `null` |
| `--outdir` | `'assembly_result'` |
| `--max_memory` | `'1000 GB'` |
| `--max_cpus` | `80` |
| `--max_time` | `'700h'` |
| `--retry_add_cpus` | `16` |
| `--retry_add_mem` | `'64 GB'` |
| `--serial` | `true` |
| `--conda_cache` | `null` |
| `--conda_env_root` | `"${launchDir}/conda/tool_envs"` |
| `--bootstrap_runtime_assets` | `true` |

`--slurm_allocation_cpus` and `--slurm_allocation_mem` are detected from Slurm environment variables, but they are only applied when `--use_slurm_allocation true` is set.

### Input and samplesheet

| Parameter | Default |
|---|---|
| `--samplesheet` | `null` |
| `--fastq_dir` | `null` |
| `--genome_size` | `null` |
| `--genome_name` | `null` |
### QC, trimming, and general extra-argument controls

| Parameter | Default |
|---|---|
| `--check_inputs_cpus` | `1` |
| `--check_inputs_mem` | `'1 GB'` |
| `--check_inputs_time` | `'1h'` |
| `--prepare_reads_cpus` | `1` |
| `--prepare_reads_mem` | `'1 GB'` |
| `--prepare_reads_time` | `'1h'` |
| `--nanoplot_cpus` | `8` |
| `--nanoplot_mem` | `'24 GB'` |
| `--nanoplot_time` | `'8h'` |
| `--chopper_cpus` | `8` |
| `--chopper_mem` | `'32 GB'` |
| `--chopper_time` | `'24h'` |
| `--chopper_minqual` | `10` |
| `--chopper_minlen` | `1000` |
| `--chopper_args` | `""` |
| `--nanoplot_args` | `""` |
| `--fastqc_args` | `""` |
| `--fastp_args` | `""` |
| `--fastqc_cpus` | `8` |
| `--fastqc_mem` | `'24 GB'` |
| `--fastqc_time` | `'24h'` |
| `--fastp_cpus` | `8` |
| `--fastp_mem` | `'32 GB'` |
| `--fastp_time` | `'24h'` |
| `--assembly_stats_cpus` | `1` |
| `--assembly_stats_mem` | `'4 GB'` |
| `--assembly_stats_time` | `'2h'` |
| `--record_params_cpus` | `1` |
| `--record_params_mem` | `'1 GB'` |
| `--record_params_time` | `'1h'` |
### Short-read assemblers

| Parameter | Default |
|---|---|
| `--spades_cpus` | `24` |
| `--spades_mem` | `'250 GB'` |
| `--spades_time` | `'167h'` |
| `--soapdenovo2_cpus` | `24` |
| `--soapdenovo2_mem` | `'120 GB'` |
| `--soapdenovo2_time` | `'167h'` |
| `--abyss_cpus` | `24` |
| `--abyss_mem` | `'120 GB'` |
| `--abyss_time` | `'167h'` |
| `--masurca_cpus` | `24` |
| `--masurca_mem` | `'120 GB'` |
| `--masurca_time` | `'167h'` |
| `--masurca_ulimit_n` | `65535` |
| `--masurca_jf_size` | `1500000000` |
| `--masurca_pe_mean` | `500` |
| `--masurca_pe_stdev` | `50` |
| `--masurca_ca_mem_frac` | `0.75` |
| `--masurca_ca_parameters_extra` | `""` |
| `--masurca_allow_partial` | `false` |
| `--velvet_cpus` | `24` |
| `--velvet_mem` | `'120 GB'` |
| `--velvet_time` | `'167h'` |
| `--spades_args` | `""` |
| `--soapdenovo2_args` | `""` |
| `--abyss_args` | `""` |
| `--velveth_args` | `""` |
| `--velvetg_args` | `""` |
### Long-read assemblers

| Parameter | Default |
|---|---|
| `--flye_cpus` | `24` |
| `--flye_mem` | `'120 GB'` |
| `--flye_time` | `'167h'` |
| `--raven_cpus` | `24` |
| `--raven_mem` | `'120 GB'` |
| `--raven_time` | `'167h'` |
| `--shasta_cpus` | `24` |
| `--shasta_mem` | `'120 GB'` |
| `--shasta_time` | `'167h'` |
| `--shasta_config` | `'Nanopore-May2022'` |
| `--nextdenovo_cpus` | `24` |
| `--nextdenovo_mem` | `'120 GB'` |
| `--nextdenovo_time` | `'167h'` |
| `--nextdenovo_mem_cfg` | `'120g'` |
| `--canu_cpus` | `24` |
| `--canu_mem` | `'120 GB'` |
| `--canu_time` | `'167h'` |
| `--flye_args` | `""` |
| `--raven_args` | `""` |
| `--shasta_args` | `""` |
| `--nextdenovo_args` | `""` |
| `--canu_args` | `""` |
### Assembly evaluation and annotation

| Parameter | Default |
|---|---|
| `--quast_cpus` | `16` |
| `--quast_mem` | `'64 GB'` |
| `--quast_time` | `'24h'` |
| `--quast_reference` | `null` |
| `--busco_cpus` | `16` |
| `--busco_mem` | `'64 GB'` |
| `--busco_time` | `'72h'` |
| `--busco_lineage` | `'diptera_odb10'` |
| `--augustus_cpus` | `16` |
| `--augustus_mem` | `'64 GB'` |
| `--augustus_time` | `'84h'` |
| `--augustus_species` | `'generic'` |
| `--gffread_cpus` | `4` |
| `--gffread_mem` | `'16 GB'` |
| `--gffread_time` | `'8h'` |
| `--multiqc_cpus` | `8` |
| `--multiqc_mem` | `'32 GB'` |
| `--multiqc_time` | `'16h'` |
| `--busco_prefetch_args` | `""` |
| `--busco_args` | `""` |
| `--augustus_args` | `""` |
| `--gffread_args` | `""` |
| `--quast_args` | `""` |
| `--multiqc_args` | `""` |
### Repeat masking and Dfam

| Parameter | Default |
|---|---|
| `--run_repeats` | `true` |
| `--skip_repeatmodeler` | `false` |
| `--skip_repeatmasker` | `false` |
| `--repeatmodeler_local` | `false` |
| `--repeatmodeler_cpus` | `24` |
| `--repeatmodeler_mem` | `'120 GB'` |
| `--repeatmodeler_time` | `'167h'` |
| `--repeatmodeler_ltrstruct` | `false` |
| `--repeatmodeler_maxRetries` | `3` |
| `--repeatmasker_maxRetries` | `3` |
| `--repeatmasker_cpus` | `24` |
| `--repeatmasker_mem` | `'120 GB'` |
| `--repeatmasker_time` | `'167h'` |
| `--repeatmasker_species` | `'Tursiops truncatus'` |
| `--repeatmasker_engine` | `'rmblast'` |
| `--repeatmasker_use_uncurated` | `true` |
| `--dfam_setup_cpus` | `4` |
| `--dfam_setup_mem` | `'16 GB'` |
| `--dfam_setup_time` | `'48h'` |
| `--dfam_release` | `'Dfam_3.9'` |
| `--dfam_prefix` | `'dfam39_full'` |
| `--dfam_parts` | `'0'` |
| `--repeatmodeler_args` | `""` |
| `--repeatmasker_args` | `""` |
| `--dfam_wget_args` | `""` |
### Skip flags and workflow shortcuts

| Parameter | Default |
|---|---|
| `--skip_flye` | `false` |
| `--skip_raven` | `false` |
| `--skip_raveen` | `false` |
| `--skip_shasta` | `false` |
| `--skip_nextdenovo` | `false` |
| `--skip_canu` | `false` |
| `--skip_spades` | `false` |
| `--skip_abyss` | `false` |
| `--skip_soapdenovo2` | `false` |
| `--skip_masurca` | `false` |
| `--skip_velvet` | `false` |
| `--skip_busco` | `false` |
| `--skip_augustus` | `false` |
| `--assembly_only` | `false` |
| `--skip_qc` | `false` |
| `--skip_trimming` | `false` |
| `--skip_multiqc` | `false` |
### Container overrides

| Parameter | Default |
|---|---|
| `--container_nanoplot` | `'docker://quay.io/biocontainers/nanoplot:1.46.2--pyhdfd78af_0'` |
| `--container_quast` | `'docker://quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2'` |
| `--container_fastqc` | `'docker://quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'` |
| `--container_fastp` | `'docker://quay.io/biocontainers/fastp:1.1.0--heae3180_0'` |
| `--container_spades` | `'docker://quay.io/biocontainers/spades:4.2.0--h8d6e82b_2'` |
| `--container_soapdenovo2` | `'docker://quay.io/biocontainers/soapdenovo2:2.40--0'` |
| `--container_abyss` | `'docker://quay.io/biocontainers/abyss:2.3.10--hf316886_2'` |
| `--container_masurca` | `'docker://quay.io/biocontainers/masurca:4.1.4--h6b3f7d6_0'` |
| `--container_velvet` | `'docker://quay.io/biocontainers/velvet:1.2.10--h577a1d6_9'` |
| `--container_chopper` | `'docker://quay.io/biocontainers/chopper:0.9.0--hdcf5f25_1'` |
| `--container_gffread` | `'docker://quay.io/biocontainers/gffread:0.12.7--h077b44d_6'` |
| `--container_raven` | `'docker://quay.io/biocontainers/raven-assembler:1.8.3--h5ca1c30_3'` |
| `--container_canu` | `'docker://quay.io/biocontainers/canu:2.3--h3fb4750_2'` |
| `--container_busco` | `'docker://quay.io/biocontainers/busco:6.0.0--pyhdfd78af_0'` |
| `--container_augustus` | `'docker://quay.io/biocontainers/augustus:3.5.0--pl5321h9716f88_9'` |
| `--container_multiqc` | `'docker://quay.io/biocontainers/multiqc:1.33--pyhdfd78af_0'` |
| `--container_repeatmodeler` | `'docker://quay.io/biocontainers/repeatmodeler:2.0.7--pl5321hdfd78af_0'` |
| `--container_repeatmasker` | `'docker://quay.io/biocontainers/repeatmasker:4.2.2--pl5321hdfd78af_0'` |
| `--container_flye` | `'docker://quay.io/biocontainers/flye:2.9.6--py310h275bdba_0'` |
| `--container_shasta` | `'docker://quay.io/biocontainers/shasta:0.14.0--h9948957_0'` |
| `--container_nextdenovo` | `'docker://quay.io/biocontainers/nextdenovo:2.5.2--py310h0ceaa1d_6'` |
