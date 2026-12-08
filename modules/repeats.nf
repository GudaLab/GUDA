

// Local scaling helpers for this module (additive retry scaling; no doubling)
def useSlurmAllocationResources() {
  return params.use_slurm_allocation != null && params.use_slurm_allocation.toString().toBoolean()
}

def slurmAllocationCpus() {
  return params.slurm_allocation_cpus ? (params.slurm_allocation_cpus as int) : null
}

def slurmAllocationMem() {
  return params.slurm_allocation_mem ? nextflow.util.MemoryUnit.of(params.slurm_allocation_mem.toString()) : null
}

def scaleCpus(int base, int attempt) {
  if( useSlurmAllocationResources() ) {
    def allocationCpus = slurmAllocationCpus()
    if( allocationCpus ) {
      return allocationCpus
    }
  }
  def maxC = (params.max_cpus ?: base) as int
  def perNode = params.max_cpus_per_node ? (params.max_cpus_per_node as int) : null
  def addC = (params.retry_add_cpus ?: 16) as int
  def inc = Math.max((attempt ?: 1) - 1, 0)
  def scaled = base + (addC * inc)
  def capped = Math.min(scaled, maxC)
  if( perNode ) capped = Math.min(capped, perNode)
  return capped
}

def scaleMem(def base, int attempt) {
  if( useSlurmAllocationResources() ) {
    def allocationMem = slurmAllocationMem()
    if( allocationMem ) {
      return allocationMem
    }
  }
  def m = (base instanceof nextflow.util.MemoryUnit) ? base : nextflow.util.MemoryUnit.of(base.toString())
  def addM = params.retry_add_mem ?: '64 GB'
  def inc = Math.max((attempt ?: 1) - 1, 0)
  def scaled = m + (nextflow.util.MemoryUnit.of(addM.toString()) * inc)
  def maxM = params.max_memory ? nextflow.util.MemoryUnit.of(params.max_memory.toString()) : scaled
  def capped = (scaled < maxM) ? scaled : maxM
  if( params.max_mem_per_node ) {
    def perNodeM = nextflow.util.MemoryUnit.of(params.max_mem_per_node.toString())
    capped = (capped < perNodeM) ? capped : perNodeM
  }
  return capped
}

def scaleTime(def base, int _attempt) {
  return (base instanceof nextflow.util.Duration) ? base : nextflow.util.Duration.of(base.toString())
}
// Quote paths and free-form arguments before embedding them in a task shell.
def repeatShellQuote(def value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process DFAM_SETUP {
  tag { "dfam_setup:${dfam_release}" }
  publishDir path: { "${params.outdir}/RepeatMasker_resources" }, mode: 'copy', overwrite: true, failOnError: false

  // Configuration/data validation failures cannot be fixed by another download.
  errorStrategy { [78, 126, 127].contains(task.exitStatus) ? 'terminate' : 'retry' }
  maxRetries 2
  cpus   { scaleCpus((params.dfam_setup_cpus ?: 4) as int, task.attempt) }
  memory { scaleMem(params.dfam_setup_mem ?: '16 GB', task.attempt) }
  time   { scaleTime(params.dfam_setup_time ?: '48h', task.attempt) }

  // Build the classification references with the same environment as their consumer.
  conda "${params.conda_env_root}/repeatmodeler-2.0.9-pl5321hdfd78af_0"
  container "${params.container_repeatmodeler ?: null}"

  input:
  val dfam_release
  val dfam_prefix
  val dfam_parts
  path famdb_data_input, stageAs: 'famdb_input'
  path prepare_helper, stageAs: 'guda_prepare_famdb.py'

  output:
  path 'RM_Libraries', emit: libdir
  path 'RM_Libraries/.dfam_setup_done', emit: done

  // A staged helper is tracked as a task input and does not need executable permissions.
  script:
  def dataOption = famdb_data_input ? "--data-dir ${repeatShellQuote(famdb_data_input)}" : ''
  """
  set -euo pipefail
  # Dfam TE Tools 2.00 (apptainer/docker) ships FamDB 3.0.0 as /opt/FamDB/famdb.py but does not
  # put it on PATH. Append it so the helper finds famdb.py. No effect for conda/biocontainers:
  # the directory does not exist there and their own famdb.py stays first on PATH.
  if [[ -x /opt/FamDB/famdb.py ]]; then export PATH="\$PATH:/opt/FamDB"; fi
  python3 ${repeatShellQuote(prepare_helper)} \\
    --output RM_Libraries \\
    --release ${repeatShellQuote(dfam_release)} \\
    --prefix ${repeatShellQuote(dfam_prefix)} \\
    --parts ${repeatShellQuote(dfam_parts)} \\
    --wget-args=${repeatShellQuote(params.dfam_wget_args ?: '')} \\
    ${dataOption}
  """
}

process REPEATMODELER2 {
  tag { "${genome_name}:${assembler}:repeatmodeler" }
  publishDir path: { "${params.outdir}/RepeatModeler_result/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  // Fail immediately for missing/invalid classification resources or output.
  // Standard Nextflow -resume reruns failed tasks; it does not resume an internal round.
  errorStrategy { [78, 126, 127].contains(task.exitStatus) ? 'terminate' : 'retry' }
  maxRetries { (params.repeatmodeler_maxRetries == null ? 3 : params.repeatmodeler_maxRetries) as int }
  cpus   { scaleCpus((params.repeatmodeler_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.repeatmodeler_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.repeatmodeler_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/repeatmodeler-2.0.9-pl5321hdfd78af_0"
  container "${params.container_repeatmodeler ?: null}"

  input:
  tuple val(genome_name), val(assembler), path(assembly)
  path libdir
  path dfam_done
  path modeler_helper, stageAs: 'guda_repeatmodeler.py'

  output:
  tuple val(genome_name), val(assembler), path('repeatmodeler_out'), emit: outdir
  tuple val(genome_name), val(assembler), path('repeatmodeler_out/consensi.fa.classified'), emit: library

  // Run the staged Python input even when ZIP extraction removes executable permissions.
  script:
  def ltrOption = (params.repeatmodeler_ltrstruct != null && params.repeatmodeler_ltrstruct.toString().toBoolean()) ? '--ltrstruct' : ''
  """
  set -euo pipefail
  # Dfam TE Tools 2.00 (apptainer/docker) ships FamDB 3.0.0 as /opt/FamDB/famdb.py but does not
  # put it on PATH. Append it so the helper finds famdb.py. No effect for conda/biocontainers:
  # the directory does not exist there and their own famdb.py stays first on PATH.
  if [[ -x /opt/FamDB/famdb.py ]]; then export PATH="\$PATH:/opt/FamDB"; fi
  python3 ${repeatShellQuote(modeler_helper)} \\
    --assembly ${repeatShellQuote(assembly)} \\
    --database ${repeatShellQuote("${genome_name}.${assembler}.db")} \\
    --threads ${task.cpus} \\
    --resources ${repeatShellQuote(libdir)} \\
    --output repeatmodeler_out \\
    --repeatmodeler-args=${repeatShellQuote(params.repeatmodeler_args ?: '')} \\
    ${ltrOption}
  """
}

process REPEATMASKER_SOFTMASK {
  tag { "${genome_name}:${assembler}:repeatmasker" }
  publishDir path: { "${params.outdir}/RepeatMasker_result/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  // Retry with increasing resources (scaleCpus/scaleMem depend on task.attempt)
  errorStrategy 'retry'
  maxRetries { (params.repeatmasker_maxRetries ?: 3) as int }

  cpus   { scaleCpus((params.repeatmasker_cpus ?: 32) as int, task.attempt) }
  memory { scaleMem(params.repeatmasker_mem ?: '150 GB', task.attempt) }
  time   { scaleTime(params.repeatmasker_time ?: '168h', task.attempt) }

  conda "${params.conda_env_root}/repeatmasker-4.2.4-pl5321hdfd78af_0"
  container "${params.container_repeatmasker ?: null}"

  input:
  tuple val(genome_name), val(assembler), path(assembly), path(custom_lib)
  val species
  val engine
  val use_uncurated
  each path(libdir)
  each path(dfam_done)

  output:
  tuple val(genome_name), val(assembler), path('masked.fa'), emit: masked
  tuple val(genome_name), val(assembler), path('repeatmasker_out'), emit: outdir

  shell:
  '''
  set -euo pipefail
  mkdir -p repeatmasker_out

  # RepeatMasker parallelization: -pa counts parallel jobs, not threads
  case "!{engine}" in
    rmblast|abblast) ENGINE_CORES_PER_JOB=4 ;;
    hmmer)           ENGINE_CORES_PER_JOB=2 ;;
    crossmatch)      ENGINE_CORES_PER_JOB=1 ;;
    *) echo "ERROR: Unknown repeatmasker_engine='!{engine}'. Use rmblast|hmmer|crossmatch|abblast." >&2; exit 2 ;;
  esac
  # Use arithmetic *expansion* (not an arithmetic command): `(( PA = 0 ))` returns
  # exit status 1 and would abort the task under `set -e`.
  PA=$(( !{task.cpus} / ENGINE_CORES_PER_JOB ))
  if [[ "${PA}" -lt 1 ]]; then PA=1; fi
  echo "[$(date)] RepeatMasker: cpus=!{task.cpus} engine=!{engine} -> -pa ${PA} (${ENGINE_CORES_PER_JOB} cores per job)"

  # RepeatMasker 4.2.4 no longer accepts -libdir. This process masks against
  # the explicit RepeatModeler custom library (-lib), so no species/FamDB
  # library is used. The supported environment override disables FamDB setup.
  # DFAM_SETUP is retained as a resource export/completion prerequisite; its
  # staged H5 files are not consumed by this custom-library masking command.
  export FAMDB_DIR=''

  # Be conservative with options for maximum compatibility across RepeatMasker builds.
  # When using a custom library (-lib), do NOT pass -species/-uncurated.
  # (Species-specific libraries can be concatenated with the custom library if desired.)
  ENGINE_OPT="-engine"
  set +o pipefail
  RepeatMasker -help 2>&1 | grep -q -- "-engine" || ENGINE_OPT="-e"
  set -o pipefail

  echo "[$(date)] Starting RepeatMasker on !{assembly} (log: repeatmasker_out/repeatmasker.log)"
  set +e
  RepeatMasker \
    "${ENGINE_OPT}" "!{engine}" \
    -pa "${PA}" \
    -lib "!{custom_lib}" \
    -xsmall \
    -gff \
    -dir repeatmasker_out \
    !{params.repeatmasker_args ?: ""} \
    "!{assembly}" \
    2>&1 | tee repeatmasker_out/repeatmasker.log
  status=${PIPESTATUS[0]}
  set -e
  echo "[$(date)] RepeatMasker finished with exit=${status}"
  if [[ $status -ne 0 ]]; then
    echo "ERROR: RepeatMasker failed (exit=$status). Showing last 200 lines of repeatmasker.log:" >&2
    tail -n 200 repeatmasker_out/repeatmasker.log >&2 || true
    exit $status
  fi

  IN_BN="$(basename "!{assembly}")"
  if [[ ! -s "repeatmasker_out/${IN_BN}.masked" ]]; then
    echo "ERROR: Masked FASTA not found: repeatmasker_out/${IN_BN}.masked" >&2
    ls -lh repeatmasker_out || true
    exit 3
  fi
  cp "repeatmasker_out/${IN_BN}.masked" masked.fa
  '''
}
