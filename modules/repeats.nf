nextflow.enable.dsl = 2

import nextflow.util.Duration
import nextflow.util.MemoryUnit

// Local scaling helpers for this module (additive retry scaling; no doubling)
def useSlurmAllocationResources() {
  return params.use_slurm_allocation != null && params.use_slurm_allocation.toString().toBoolean()
}

def slurmAllocationCpus() {
  return params.slurm_allocation_cpus ? (params.slurm_allocation_cpus as int) : null
}

def slurmAllocationMem() {
  return params.slurm_allocation_mem ? MemoryUnit.of(params.slurm_allocation_mem.toString()) : null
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
  def m = (base instanceof MemoryUnit) ? base : MemoryUnit.of(base.toString())
  def addM = params.retry_add_mem ?: '64 GB'
  def inc = Math.max((attempt ?: 1) - 1, 0)
  def scaled = m + (MemoryUnit.of(addM.toString()) * inc)
  def maxM = params.max_memory ? MemoryUnit.of(params.max_memory.toString()) : scaled
  def capped = (scaled < maxM) ? scaled : maxM
  if( params.max_mem_per_node ) {
    def perNodeM = MemoryUnit.of(params.max_mem_per_node.toString())
    capped = (capped < perNodeM) ? capped : perNodeM
  }
  return capped
}

def scaleTime(def base, int attempt) {
  return (base instanceof Duration) ? base : Duration.of(base.toString())
}
process DFAM_SETUP {
  tag { "dfam_setup:${dfam_release}" }
  publishDir path: { "${params.outdir}/RepeatMasker_resources" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.dfam_setup_cpus ?: 4) as int, task.attempt) }
  memory { scaleMem(params.dfam_setup_mem ?: '16 GB', task.attempt) }
  time   { scaleTime(params.dfam_setup_time ?: '48h', task.attempt) }

  conda "${params.conda_env_root}/repeatmasker-4.2.2"
  container "${params.container_repeatmasker ?: null}"

  input:
  val dfam_release
  val dfam_prefix
  val dfam_parts

  output:
  path 'RM_Libraries', emit: libdir
  path 'RM_Libraries/.dfam_setup_done', emit: done

  shell:
  '''
  set -euo pipefail

  mkdir -p RM_Libraries/famdb

  # Locate the RepeatMasker Libraries directory inside the active environment/container.
  # Conda installs are often under $CONDA_PREFIX/share/RepeatMasker/Libraries, whereas
  # container images may place the directory under /opt/conda/share or /usr/local/share.
  BASE_LIBDIR=""
  RM_BIN="$(command -v RepeatMasker || true)"
  declare -a CANDIDATES=()

  if [[ -n "${CONDA_PREFIX:-}" ]]; then
    CANDIDATES+=(
      "${CONDA_PREFIX}/share/RepeatMasker/Libraries"
      "${CONDA_PREFIX}/share/repeatmasker/Libraries"
      "${CONDA_PREFIX}/RepeatMasker/Libraries"
    )
  fi

  if [[ -n "$RM_BIN" ]]; then
    RM_PREFIX="$(cd "$(dirname "$RM_BIN")/.." && pwd -P)"
    CANDIDATES+=(
      "${RM_PREFIX}/share/RepeatMasker/Libraries"
      "${RM_PREFIX}/share/repeatmasker/Libraries"
      "${RM_PREFIX}/RepeatMasker/Libraries"
      "${RM_PREFIX}/Libraries"
    )
  fi

  CANDIDATES+=(
    /opt/conda/share/RepeatMasker/Libraries
    /usr/local/share/RepeatMasker/Libraries
    /usr/share/RepeatMasker/Libraries
  )

  for d in "${CANDIDATES[@]}"; do
    [[ -d "$d" ]] || continue
    BASE_LIBDIR="$d"
    break
  done

  if [[ -z "$BASE_LIBDIR" && -n "$RM_BIN" ]]; then
    RM_PREFIX="$(cd "$(dirname "$RM_BIN")/.." && pwd -P)"
    BASE_LIBDIR="$(find "$RM_PREFIX" -maxdepth 5 -type d -path '*/RepeatMasker/Libraries' | head -n 1 || true)"
  fi

  if [[ -z "$BASE_LIBDIR" ]]; then
    echo "ERROR: Could not locate RepeatMasker Libraries directory in this environment." >&2
    echo "RepeatMasker binary: ${RM_BIN:-not found}" >&2
    echo "CONDA_PREFIX: ${CONDA_PREFIX:-unset}" >&2
    printf 'Tried candidates:\n' >&2
    for d in "${CANDIDATES[@]}"; do printf '  %s\n' "$d" >&2; done
    exit 2
  fi

  echo "[$(date)] BASE_LIBDIR=$BASE_LIBDIR"

  # Copy base Libraries files into our local RM_Libraries/ (avoid symlinks to container-only paths)
  shopt -s nullglob dotglob
  for f in "$BASE_LIBDIR"/*; do
    b="$(basename "$f")"
    [[ "$b" == "famdb" ]] && continue
    cp -aL "$f" "RM_Libraries/$b"
  done
  shopt -u nullglob dotglob

  # Download required FamDB partitions
  DFAM_BASE_URL="https://www.dfam.org/releases/!{dfam_release}/families/FamDB"

  # Parse list like: 0 or 0,2 or "0 2" (commas and whitespace are both accepted)
  PARTS_STR="!{dfam_parts}"
  PARTS_STR="${PARTS_STR//,/ }"
  read -ra PARTS <<< "$PARTS_STR"

  for p in "${PARTS[@]}"; do
    p="$(echo "$p" | tr -d '[:space:]')"
    [[ -z "$p" ]] && continue
    OUT_H5="RM_Libraries/famdb/!{dfam_prefix}.${p}.h5"
    OUT_GZ="${OUT_H5}.gz"
    URL="${DFAM_BASE_URL}/!{dfam_prefix}.${p}.h5.gz"
    if [[ -s "$OUT_H5" ]]; then
      echo "[$(date)] FamDB partition already present: $OUT_H5"
      continue
    fi
    echo "[$(date)] Downloading partition $p from $URL"
    wget !{params.dfam_wget_args ?: ""} -c -O "$OUT_GZ" "$URL"
    gunzip -f "$OUT_GZ"
    if [[ ! -s "$OUT_H5" ]]; then
      echo "ERROR: Partition $p missing after download: $OUT_H5" >&2
      exit 3
    fi
  done

  date > RM_Libraries/.dfam_setup_done
  '''
}

process REPEATMODELER2 {
  tag { "${genome_name}:${assembler}:repeatmodeler" }
  // Follows the selected global executor. In no-config sbatch mode this runs inside
  // the current allocation; with a user config, that config can override executor.
  publishDir path: { "${params.outdir}/RepeatModeler_result/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  // Retry with increasing resources (scaleCpus/scaleMem depend on task.attempt)
  errorStrategy 'retry'
  maxRetries { (params.repeatmodeler_maxRetries ?: 3) as int }

  cpus   { scaleCpus((params.repeatmodeler_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.repeatmodeler_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.repeatmodeler_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/repeatmodeler-2.0.7"
  container "${params.container_repeatmodeler ?: null}"

  input:
  tuple val(genome_name), val(assembler), path(assembly)

  output:
  tuple val(genome_name), val(assembler), path('repeatmodeler_out'), emit: outdir
  tuple val(genome_name), val(assembler), path('repeatmodeler_out/consensi.fa.classified'), emit: library

  shell:
  '''
  set -euo pipefail

  # The staged input FASTA is placed in the task work directory root.
  # Because we run RepeatModeler inside a subdirectory, convert it to an absolute path first.
  ASM_PATH="$(realpath "!{assembly}")"

  mkdir -p repeatmodeler_out
  cd repeatmodeler_out

  DBNAME="!{genome_name}.!{assembler}.db"
  BuildDatabase -name "$DBNAME" "$ASM_PATH" > builddb.log 2>&1
  LTRSTRUCT="!{params.repeatmodeler_ltrstruct ?: false}"
  EXTRA=""
  if [[ "\$LTRSTRUCT" == "true" || "\$LTRSTRUCT" == "1" ]]; then
    EXTRA="-LTRStruct"
  fi
  # RepeatModeler v2 (Dfam consortium) uses -threads. The older -pa option is deprecated.
  # Disable BLAST usage reporting (can stall on some clusters without outbound network).
  # Capture the log and print the tail on failure to make debugging easier.
  set +e
  export BLAST_USAGE_REPORT=false
  RepeatModeler -database "$DBNAME" -threads !{task.cpus} $EXTRA !{params.repeatmodeler_args ?: ""} > repeatmodeler.log 2>&1
  status=$?
  set -e
  if [[ $status -ne 0 ]]; then
    echo "ERROR: RepeatModeler failed (exit=$status). Showing last 200 lines of repeatmodeler.log:" >&2
    tail -n 200 repeatmodeler.log >&2 || true
    exit $status
  fi

  # RepeatModeler output file name/location differs across versions.
  # Prefer consensi.fa.classified in the current dir, otherwise rescue it from the RM_* folder,
  # or fall back to the *-families.fa output and copy it to consensi.fa.classified for downstream steps.
  if [[ ! -s consensi.fa.classified ]]; then
    found="$(find . -maxdepth 2 -type f -name 'consensi.fa.classified' | head -n 1 || true)"
    if [[ -n "$found" && -s "$found" ]]; then
      cp -f "$found" ./consensi.fa.classified
    elif [[ -s "${DBNAME}-families.fa" ]]; then
      cp -f "${DBNAME}-families.fa" ./consensi.fa.classified
    else
      fam="$(ls -1 *-families.fa 2>/dev/null | head -n 1 || true)"
      if [[ -n "$fam" && -s "$fam" ]]; then
        cp -f "$fam" ./consensi.fa.classified
      fi
    fi
  fi

  if [[ ! -s consensi.fa.classified ]]; then
    echo "ERROR: RepeatModeler did not produce consensi.fa.classified (or equivalent *-families.fa)" >&2
    ls -lh . || true
    exit 3
  fi
  '''
}

process REPEATMASKER_SOFTMASK {
  tag { "${genome_name}:${assembler}:repeatmasker" }
  publishDir path: { "${params.outdir}/RepeatMasker_result/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  // Retry with increasing resources (scaleCpus/scaleMem depend on task.attempt)
  errorStrategy 'retry'
  maxRetries { (params.repeatmasker_maxRetries ?: 3) as int }

  cpus   { scaleCpus((params.repeatmasker_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.repeatmasker_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.repeatmasker_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/repeatmasker-4.2.2"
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
  PA=0
  (( PA = !{task.cpus} / ENGINE_CORES_PER_JOB ))
  (( PA < 1 )) && PA=1

  # Be conservative with options for maximum compatibility across RepeatMasker builds.
  # When using a custom library (-lib), do NOT pass -species/-uncurated or any library-dir override.
  # (Species-specific libraries can be concatenated with the custom library if desired.)
  ENGINE_OPT="-engine"
  if ! RepeatMasker -help 2>&1 | grep -q -- "-engine"; then
    ENGINE_OPT="-e"
  fi

  set +e
  RepeatMasker \
    \$ENGINE_OPT "!{engine}" \
    -pa "\$PA" \
    -lib "!{custom_lib}" \
    -xsmall \
    -gff \
    -dir repeatmasker_out \
    !{params.repeatmasker_args ?: ""} \
    "!{assembly}" \
    > repeatmasker_out/repeatmasker.log 2>&1
  status=$?
  set -e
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
