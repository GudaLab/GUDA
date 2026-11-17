#!/usr/bin/env nextflow

/*
GUDA - Genome Unified De novo Assembly & Annotation

Features
  - samplesheet.csv columns: genome_name,read_type,fastq_1,fastq_2,genome_size
  - Multiple FASTQs per genome (grouped by genome_name)
  - NanoPlot QC BEFORE trimming  -> QC/before_trimming/
  - Long-read trimming: all long reads -> chopper -> QC/after_trimming/trimmed_fastq/
  - NanoPlot QC AFTER trimming   -> QC/after_trimming/
  - Assemblers: Flye, Raven, Shasta, NextDenovo, wtdbg2 (skippable)
  - BUSCO per assembly (optional)
  - Augustus prediction + gffread extraction per assembly
  - QUAST per genome (runs after all assemblies for that genome complete; optional reference)
  - REPEATMODELER2 + REPEATMASKER
  - BUSCO per assembly (After Repeatmask)
  - Augustus prediction + gffread extraction (After Repeatmask)
  - QUAST per genome (runs after all assemblies for that genome complete after Repeatmask)
  - MultiQC at the end

Notes
  - Designed for SLURM parallelism (like nf-core pipelines): many tasks can run concurrently.
  - If a task fails, it is retried with additive resource scaling (default +15 CPUs / +64 GB RAM per retry), capped by params.max_*.
*/


// Optional: set --run_id (and/or use `-name`) if you want a stable identifier for logs/job cleanup.
// NOTE: We do NOT auto-generate run IDs here, because changing params between runs can reduce Nextflow cache reuse.

// A helper to create a clean sample/read id from a FASTQ filename.
// For .fastq.gz files, Nextflow baseName becomes '*.fastq' (it strips only .gz), so we strip .fastq/.fq too.
def readId(f) {
  def bn = f.baseName.toString()
  return bn.replaceAll(/(\.fastq|\.fq)$/,'')
}



//////////////////////////////
// Helpers
//////////////////////////////

// Accept both config booleans and explicit CLI values such as --skip_qc false.
def enabled(value) {
  return value != null && value.toString().trim().toBoolean()
}

def die(msg) {
  log.error(msg)
  System.exit(1)
}

def requireLocalCommand(String cmdName, String errMsg) {
  try {
    def p = ['/bin/bash', '-lc', "command -v ${cmdName} >/dev/null 2>&1"].execute()
    p.waitFor()
    if( p.exitValue() != 0 ) die(errMsg)
  }
  catch(Exception _e) {
    die(errMsg)
  }
}

// NOTE: Nextflow `-resume` only works when reusing the same `workDir`.
// Keep process configuration deterministic across runs to maximize cache reuse.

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
  // attempt is 1-based. On each retry, add a fixed increment (avoid doubling requests).
  def addC = (params.retry_add_cpus ?: 16) as int
  def inc = Math.max((attempt ?: 1) - 1, 0)
  def scaled = base + (addC * inc)
  def capped = Math.min(scaled, maxC)
  if( perNode ) capped = Math.min(capped, perNode)
  // If the user requested more than the node can provide, clamp (better than an unschedulable sbatch).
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
  // attempt is 1-based. On each retry, add a fixed increment (avoid doubling requests).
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
  // Do NOT scale time on retries; keep the base time.
  return (base instanceof nextflow.util.Duration) ? base : nextflow.util.Duration.of(base.toString())
}

//////////////////////////////
// Processes
//////////////////////////////

/*
 * Quick input validation (runs once, BEFORE any QC)
 * - checks the samplesheet exists and has required columns
 * - checks FASTQ paths exist
 * - writes an expanded/absolute-path copy of the samplesheet for downstream steps
 */
process CHECK_INPUTS {
  tag 'check_inputs'
  publishDir path: { "${params.outdir}/pipeline_info" }, mode: 'copy', overwrite: true, failOnError: false

  cpus { scaleCpus((params.check_inputs_cpus ?: 1) as int, task.attempt) }
  memory { scaleMem(params.check_inputs_mem ?: '1 GB', task.attempt) }
  time { scaleTime(params.check_inputs_time ?: '1h', task.attempt) }

  input:
  path samplesheet

  output:
  path 'inputs_check.ok', emit: ok
  path 'samplesheet.checked.csv', emit: checked_samplesheet

  shell:
  '''
  set -euo pipefail

  python3 - <<'PY'
import csv
import os
import sys

ss = "!{samplesheet}"

required = ['genome_name', 'read_type', 'fastq_1', 'fastq_2', 'genome_size']

# R2 inference patterns (in order)
PATTERNS = [
    ('_R1', '_R2'),
    ('_1',  '_2'),
    ('-R1', '-R2'),
    ('.R1.', '.R2.'),
]

def expand(p: str) -> str:
    return os.path.expandvars(os.path.expanduser(p))

def clean_lines(path):
    keep = []
    with open(path, newline='') as fh:
        for line in fh:
            stripped = line.strip().lstrip('\ufeff').strip()
            if not stripped or stripped.startswith('#'):
                continue
            keep.append(line)
    return keep

csv_lines = clean_lines(ss)
if not csv_lines:
    print(f"ERROR: samplesheet looks empty (no non-comment rows): {ss}", file=sys.stderr)
    sys.exit(1)

if True:
    reader = csv.DictReader(csv_lines)
    if reader.fieldnames is None:
        print(f"ERROR: samplesheet looks empty: {ss}", file=sys.stderr)
        sys.exit(1)

    reader.fieldnames = [h.strip().lstrip('\ufeff') for h in reader.fieldnames]

    missing = [c for c in required if c not in reader.fieldnames]
    if missing:
        print(f"ERROR: samplesheet missing required columns: {', '.join(missing)}", file=sys.stderr)
        print(f"Found columns: {reader.fieldnames}", file=sys.stderr)
        sys.exit(1)

    rows = list(reader)

if not rows:
    print('ERROR: samplesheet has no data rows', file=sys.stderr)
    sys.exit(1)

errors = []

rt_by_genome = {}
paired_by_genome = {}

def infer_r2(r1: str) -> str:
    for a, b in PATTERNS:
        if a in r1:
            return r1.replace(a, b, 1)
    return ''

for idx, row in enumerate(rows, start=2):
    g  = (row.get('genome_name') or '').strip()
    rt = (row.get('read_type') or '').strip().lower()
    f1 = (row.get('fastq_1') or '').strip()
    f2 = (row.get('fastq_2') or '').strip()
    gs = (row.get('genome_size') or '').strip()

    if not g:
        errors.append(f'line {idx}: genome_name is empty')
    if rt not in ('long','short'):
        errors.append(f"line {idx}: read_type must be 'long' or 'short' (got '{rt}')")
    if not f1:
        errors.append(f'line {idx}: fastq_1 is empty')
    if not gs:
        errors.append(f'line {idx}: genome_size is empty')

    if g and rt:
        prev = rt_by_genome.get(g)
        if prev and prev != rt:
            errors.append(f"line {idx}: genome '{g}' has mixed read_type values: {prev} vs {rt}")
        rt_by_genome[g] = rt

    if f1:
        f1e = expand(f1)
        if not os.path.exists(f1e):
            errors.append(f"line {idx}: fastq_1 path not found -> {f1}")

    if rt == 'long':
        if f2:
            print(f"WARNING: line {idx}: read_type=long but fastq_2 is set; it will be ignored", file=sys.stderr)
        row['fastq_2'] = ''

    if rt == 'short':
        if f2:
            f2e = expand(f2)
            if not os.path.exists(f2e):
                errors.append(f"line {idx}: fastq_2 path not found -> {f2}")
        else:
            cand = infer_r2(f1) if f1 else ''
            if cand:
                cande = expand(cand)
                if os.path.exists(cande):
                    row['fastq_2'] = cand

        is_paired = bool((row.get('fastq_2') or '').strip())
        prevp = paired_by_genome.get(g)
        if prevp is None:
            paired_by_genome[g] = is_paired
        else:
            if prevp != is_paired:
                errors.append(f"line {idx}: genome '{g}' has mixed paired/single short-read rows. Either provide/allow R2 for all lanes or none.")

if errors:
    print('ERROR: samplesheet validation failed', file=sys.stderr)
    for e in errors:
        print('  - ' + e, file=sys.stderr)
    sys.exit(1)

with open('samplesheet.checked.csv', 'w', newline='') as out:
    writer = csv.DictWriter(out, fieldnames=required)
    writer.writeheader()
    for row in rows:
        g  = (row.get('genome_name') or '').strip()
        rt = (row.get('read_type') or '').strip().lower()
        f1 = os.path.abspath(expand((row.get('fastq_1') or '').strip()))
        f2raw = (row.get('fastq_2') or '').strip()
        f2 = os.path.abspath(expand(f2raw)) if f2raw else ''
        gs = (row.get('genome_size') or '').strip()
        writer.writerow({
            'genome_name': g,
            'read_type': rt,
            'fastq_1': f1,
            'fastq_2': f2,
            'genome_size': gs,
        })

with open('inputs_check.ok','w') as f:
    print('OK', file=f)

print(f"Validated {len(rows)} rows from {ss}")
PY
  '''
}

process NANOPLOT_QC
 {
  tag { "${stage}:${genome_name}:${readId(fastq)}" }

  // Publish NanoPlot results into a per-run folder.
  // Notes:
  //  - publishDir failures on NFS (e.g., .nfs* 'Device or resource busy') should not abort the workflow.
  //  - overwrite=false avoids deleting any pre-existing output directory.
  publishDir path: { "${params.outdir}/QC/${stage}/${genome_name}/NanoPlot" },
    mode: 'copy', overwrite: false, failOnError: false,
    saveAs: { filename -> filename == 'nanoplot' ? "${readId(fastq)}" : null }

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.nanoplot_cpus ?: 8) as int, task.attempt) }
  memory { scaleMem(params.nanoplot_mem ?: '24 GB', task.attempt) }
  time   { scaleTime(params.nanoplot_time ?: '8h', task.attempt) }

  conda "${params.conda_env_root}/nanoplot-1.48.0-pyhdfd78af_1"
  container "${params.container_nanoplot ?: 'docker://quay.io/biocontainers/nanoplot:1.48.0--pyhdfd78af_1'}"

  input:
  tuple val(stage), val(genome_name), path(fastq), val(genome_size)

  output:
  tuple val(stage), val(genome_name), path(fastq), val(genome_size), emit: passthrough
  tuple val(stage), val(genome_name), path('nanoplot'), emit: outdir

  shell:
  '''
  set -euo pipefail
  RID=$(basename "!{fastq}")
  RID="${RID%.gz}"
  RID="${RID%.fastq}"
  RID="${RID%.fq}"
  MQC_PREFIX="!{genome_name}__long__!{stage}__${RID}."
  NanoPlot \
    --fastq "!{fastq}" \
    --threads !{task.cpus} \
    --N50 \
    --huge \
    --plots dot \
    --loglength \
    --prefix "${MQC_PREFIX}" \
    !{params.nanoplot_args ?: ""} \
    --outdir nanoplot
  '''
}

/*
 * Nextflow DSL2 does not allow invoking the same process component
 * more than once in the same workflow context.
 *
 * We need NanoPlot twice (before trimming and after trimming), therefore
 * we define a second identical process with a different name.
 */
process NANOPLOT_QC_after_trimming {
  tag { "${stage}:${genome_name}:${readId(fastq)}" }

  // Publish NanoPlot results into a per-run folder.
  publishDir path: { "${params.outdir}/QC/${stage}/${genome_name}/NanoPlot" },
    mode: 'copy', overwrite: false, failOnError: false,
    saveAs: { filename -> filename == 'nanoplot' ? "${readId(fastq)}" : null }

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.nanoplot_cpus ?: 8) as int, task.attempt) }
  memory { scaleMem(params.nanoplot_mem ?: '24 GB', task.attempt) }
  time   { scaleTime(params.nanoplot_time ?: '8h', task.attempt) }

  conda "${params.conda_env_root}/nanoplot-1.48.0-pyhdfd78af_1"
  container "${params.container_nanoplot ?: 'docker://quay.io/biocontainers/nanoplot:1.48.0--pyhdfd78af_1'}"

  input:
  tuple val(stage), val(genome_name), path(fastq), val(genome_size)

  output:
  tuple val(stage), val(genome_name), path(fastq), val(genome_size), emit: passthrough
  tuple val(stage), val(genome_name), path('nanoplot'), emit: outdir

  shell:
  '''
  set -euo pipefail
  RID=$(basename "!{fastq}")
  RID="${RID%.gz}"
  RID="${RID%.fastq}"
  RID="${RID%.fq}"
  MQC_PREFIX="!{genome_name}__long__!{stage}__${RID}."
  NanoPlot \
    --fastq "!{fastq}" \
    --threads !{task.cpus} \
    --N50 \
    --huge \
    --plots dot \
    --loglength \
    --prefix "${MQC_PREFIX}" \
    !{params.nanoplot_args ?: ""} \
    --outdir nanoplot
  '''
}



process FASTQC_QC {
  tag { "${stage}:${genome_name}:${readId(reads[0])}" }

  publishDir path: { "${params.outdir}/QC/${stage}/${genome_name}/FastQC" },
    mode: 'copy', overwrite: false, failOnError: false,
    saveAs: { fn -> fn == 'fastqc_out' ? "${readId(reads[0])}" : null }

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.fastqc_cpus ?: 8) as int, task.attempt) }
  memory { scaleMem(params.fastqc_mem ?: '24 GB', task.attempt) }
  time   { scaleTime(params.fastqc_time ?: '24h', task.attempt) }

  conda "${params.conda_env_root}/fastqc-0.13.0-hdfd78af_0"
  container "${params.container_fastqc ?: 'docker://quay.io/biocontainers/fastqc:0.13.0--hdfd78af_0'}"

  input:
  tuple val(stage), val(genome_name), path(reads, arity: '1..2'), val(genome_size)

  output:
  tuple val(stage), val(genome_name), path('fastqc_out'), emit: outdir
  tuple val(stage), val(genome_name), path(reads, arity: '1..2'), val(genome_size), emit: passthrough

  shell:
  '''
  set -euo pipefail
  mkdir -p fastqc_out
  fastqc !{params.fastqc_args ?: ""} -t !{task.cpus} --outdir fastqc_out !{reads}

  for fq in !{reads}; do
    rid=$(basename "$fq")
    rid="${rid%.gz}"
    rid="${rid%.fastq}"
    rid="${rid%.fq}"
    src_base="fastqc_out/${rid}_fastqc"
    dst_base="fastqc_out/!{genome_name}__short__!{stage}__${rid}_fastqc"
    [[ -f "${src_base}.html" ]] && mv "${src_base}.html" "${dst_base}.html"
    [[ -f "${src_base}.zip"  ]] && mv "${src_base}.zip"  "${dst_base}.zip"
  done
  '''
}


/*
 * NOTE (Nextflow 25.10.x): A process component can only be invoked once within the same workflow
 * definition. We need FastQC both before and after trimming for short reads, so we provide a
 * second identical process with a different name.
 */
process FASTQC_QC_AFTER {
  tag { "${stage}:${genome_name}:${readId(reads[0])}" }

  publishDir path: { "${params.outdir}/QC/${stage}/${genome_name}/FastQC" },
    mode: 'copy', overwrite: false, failOnError: false,
    saveAs: { fn -> fn == 'fastqc_out' ? "${readId(reads[0])}" : null }

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.fastqc_cpus ?: 8) as int, task.attempt) }
  memory { scaleMem(params.fastqc_mem ?: '24 GB', task.attempt) }
  time   { scaleTime(params.fastqc_time ?: '24h', task.attempt) }

  conda "${params.conda_env_root}/fastqc-0.13.0-hdfd78af_0"
  container "${params.container_fastqc ?: 'docker://quay.io/biocontainers/fastqc:0.13.0--hdfd78af_0'}"

  input:
  tuple val(stage), val(genome_name), path(reads, arity: '1..2'), val(genome_size)

  output:
  tuple val(stage), val(genome_name), path('fastqc_out'), emit: outdir
  tuple val(stage), val(genome_name), path(reads, arity: '1..2'), val(genome_size), emit: passthrough

  shell:
  '''
  set -euo pipefail
  mkdir -p fastqc_out
  fastqc !{params.fastqc_args ?: ""} -t !{task.cpus} --outdir fastqc_out !{reads}

  for fq in !{reads}; do
    rid=$(basename "$fq")
    rid="${rid%.gz}"
    rid="${rid%.fastq}"
    rid="${rid%.fq}"
    src_base="fastqc_out/${rid}_fastqc"
    dst_base="fastqc_out/!{genome_name}__short__!{stage}__${rid}_fastqc"
    [[ -f "${src_base}.html" ]] && mv "${src_base}.html" "${dst_base}.html"
    [[ -f "${src_base}.zip"  ]] && mv "${src_base}.zip"  "${dst_base}.zip"
  done
  '''
}



process FASTP_TRIM {
  tag { "${genome_name}:${readId(reads[0])}" }
  // Save trimmed reads and trimming reports into separate folders for clarity.
  publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/trimmed_fastq/${readId(reads[0])}" }, mode: 'copy', overwrite: false, failOnError: false, pattern: 'trimmed_R*.fastq.gz'
  publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/trimming_report/${readId(reads[0])}" }, mode: 'copy', overwrite: false, failOnError: false, pattern: 'fastp.*'

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.fastp_cpus ?: 8) as int, task.attempt) }
  memory { scaleMem(params.fastp_mem ?: '32 GB', task.attempt) }
  time   { scaleTime(params.fastp_time ?: '24h', task.attempt) }

  conda "${params.conda_env_root}/fastp-1.4.0-h43da1c4_0"
  container "${params.container_fastp ?: 'docker://quay.io/biocontainers/fastp:1.4.0--h43da1c4_0'}"

  input:
  tuple val(genome_name), path(reads, arity: '1..2'), val(genome_size)

  output:
  tuple val(genome_name), path('trimmed_R*.fastq.gz', arity: '1..2'), val(genome_size), emit: trimmed
  tuple val(genome_name), path('fastp.html'), path('fastp.json'), emit: report

  shell:
  '''
  set -euo pipefail

  READS=( !{reads} )
  THREADS="!{task.cpus}"
  RID=$(basename "${READS[0]}")
  RID="${RID%.gz}"
  RID="${RID%.fastq}"
  RID="${RID%.fq}"
  REPORT_TITLE="!{genome_name}__short__after_trimming__${RID}"

  if [[ ${#READS[@]} -eq 2 ]]; then
    fastp \
      -w "${THREADS}" \
      -i "${READS[0]}" -I "${READS[1]}" \
      -o trimmed_R1.fastq.gz -O trimmed_R2.fastq.gz \
      --report_title "${REPORT_TITLE}" \
      !{params.fastp_args ?: ""} \
      -h fastp.html -j fastp.json
  else
    fastp \
      -w "${THREADS}" \
      -i "${READS[0]}" \
      -o trimmed_R1.fastq.gz \
      --report_title "${REPORT_TITLE}" \
      !{params.fastp_args ?: ""} \
      -h fastp.html -j fastp.json
  fi
  '''
}

process MERGE_SHORT_READS {
  tag { genome_name }
  publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/prepared_reads" }, mode: 'copy', overwrite: false, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.prepare_reads_cpus ?: 1) as int, task.attempt) }
  memory { scaleMem(params.prepare_reads_mem ?: '1 GB', task.attempt) }
  time   { scaleTime(params.prepare_reads_time ?: '1h', task.attempt) }

  input:
  // fastp emits the same basenames for every lane; isolate each staged input.
  tuple val(genome_name), path(r1_list, stageAs: 'r1??/*'), path(r2_list, arity: '0..*', stageAs: 'r2??/*'), val(genome_size)

  output:
  tuple val(genome_name), path('merged_R*.fastq.gz', arity: '1..2'), val(genome_size), emit: merged

  shell:
  '''
  set -euo pipefail
  : > merged_R1.fastq.gz
  for f in !{r1_list}; do
    cat "$f" >> merged_R1.fastq.gz
  done
  if [[ "!{r2_list}" != "" ]]; then
    : > merged_R2.fastq.gz
    for f in !{r2_list}; do
      cat "$f" >> merged_R2.fastq.gz
    done
  fi
  '''
}



process SPADES {
  tag { "${genome_name}:spades" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/spades" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.spades_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.spades_mem ?: '250 GB', task.attempt) }
  time   { scaleTime(params.spades_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/spades-4.3.0-hde4eca7_2"
  container "${params.container_spades ?: 'docker://quay.io/biocontainers/spades:4.3.0--hde4eca7_2'}"

  input:
  tuple val(genome_name), path(reads, arity: '1..2'), val(genome_size)

  output:
  tuple val(genome_name), val('spades'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail
  mkdir -p spades_out
  READS=( !{reads} )
  SPADES_MEM_GB=!{ Math.max(1, task.memory.toGiga() as int) }
  if [[ ${#READS[@]} -eq 2 ]]; then
    spades.py --careful -1 "${READS[0]}" -2 "${READS[1]}" -t !{task.cpus} -m ${SPADES_MEM_GB} !{params.spades_args ?: ""} -o spades_out
  else
    spades.py --careful -s "${READS[0]}" -t !{task.cpus} -m ${SPADES_MEM_GB} !{params.spades_args ?: ""} -o spades_out
  fi
  if [[ -s spades_out/scaffolds.fasta ]]; then
    cp spades_out/scaffolds.fasta assembly.fasta
  elif [[ -s spades_out/contigs.fasta ]]; then
    cp spades_out/contigs.fasta assembly.fasta
  else
    echo "ERROR: SPAdes output not found" >&2
    ls -lh spades_out || true
    exit 3
  fi
  '''
}



process SOAPDENOVO2 {
  tag { "${genome_name}:soapdenovo2" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/soapdenovo2" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.soapdenovo2_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.soapdenovo2_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.soapdenovo2_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/soapdenovo2-2.40"
  container "${params.container_soapdenovo2 ?: 'docker://quay.io/biocontainers/soapdenovo2:2.40--0'}"

  input:
  tuple val(genome_name), path(reads, arity: '1..2'), val(genome_size)

  output:
  tuple val(genome_name), val('soapdenovo2'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail

  GENOME="!{genome_name}"

  TMPDIR="${PWD}/tmp"
  mkdir -p "${TMPDIR}"

  infer_read_len() {
    local fq="$1"
    local out="0"
    if [[ "$fq" == *.gz ]]; then
      set +o pipefail
      out=$(gzip -dc "$fq" | awk 'NR%4==2{l=length($0); if(l>m)m=l; n++; if(n>=200) exit} END{print (m?m:0)}' || true)
      set -o pipefail
      echo "${out:-0}"
    else
      awk 'NR%4==2{l=length($0); if(l>m)m=l; n++; if(n>=200) exit} END{print (m?m:0)}' "$fq"
    fi
  }

  choose_odd_kmer() {
    local read_len="$1"
    local cap="$2"
    local min_k="$3"
    local k=$(( read_len * 7 / 10 ))
    (( k > cap )) && k=$cap
    (( k > read_len - 5 )) && k=$(( read_len - 5 ))
    (( k < min_k )) && k=$min_k
    (( k % 2 == 0 )) && k=$(( k - 1 ))
    (( k < min_k )) && k=$min_k
    echo "$k"
  }

  AVG_INS=350

  READS=( !{reads} )
  LEN_R1=$(infer_read_len "${READS[0]}")
  LEN_R2=0
  if [[ ${#READS[@]} -eq 2 ]]; then
    LEN_R2=$(infer_read_len "${READS[1]}")
  fi
  MAX_READ_LEN=$(( LEN_R1 > LEN_R2 ? LEN_R1 : LEN_R2 ))
  [[ "${MAX_READ_LEN}" -gt 0 ]] || MAX_READ_LEN=150
  KMER=$(choose_odd_kmer "${MAX_READ_LEN}" 63 25)


  R1U="${TMPDIR}/${GENOME}_R1.fastq"
  gzip -dc "${READS[0]}" > "${R1U}"

  CONFIG="soap.config"

  if [[ ${#READS[@]} -eq 2 ]]; then
    R2U="${TMPDIR}/${GENOME}_R2.fastq"
    gzip -dc "${READS[1]}" > "${R2U}"

    cat > "${CONFIG}" <<EOF2
max_rd_len=${MAX_READ_LEN}

[LIB]
avg_ins=${AVG_INS}
reverse_seq=0
asm_flags=3
rank=1
pair_num_cutoff=3
map_len=32
q1=${R1U}
q2=${R2U}
EOF2
  else
    cat > "${CONFIG}" <<EOF2
max_rd_len=${MAX_READ_LEN}

[LIB]
reverse_seq=0
asm_flags=3
rank=1
q=${R1U}
EOF2
  fi

  PREFIX="${GENOME}"

  SOAPdenovo-127mer all -s "${CONFIG}" -K "${KMER}" -R !{params.soapdenovo2_args ?: ""} -o "${PREFIX}" -p !{task.cpus} 1> soap.stdout.log 2> soap.stderr.log

  if [[ -s "${PREFIX}.scafSeq" ]]; then
    cp "${PREFIX}.scafSeq" assembly.fasta
  elif [[ -s "${PREFIX}.contig" ]]; then
    cp "${PREFIX}.contig" assembly.fasta
  elif [[ -s "${PREFIX}.contig.fa" ]]; then
    cp "${PREFIX}.contig.fa" assembly.fasta
  else
    echo "ERROR: SOAPdenovo2 output not found" >&2
    ls -lh . || true
    exit 3
  fi
  '''
}



process ABYSS {
  tag { "${genome_name}:abyss" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/abyss" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.abyss_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.abyss_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.abyss_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/abyss-2.3.10-h4a2768f_3"
  container "${params.container_abyss ?: 'docker://quay.io/biocontainers/abyss:2.3.10--h4a2768f_3'}"

  input:
  tuple val(genome_name), path(reads, arity: '1..2'), val(genome_size)

  output:
  tuple val(genome_name), val('abyss'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail
  GENOME="!{genome_name}"
  infer_read_len() {
    local fq="$1"
    local out="0"
    if [[ "$fq" == *.gz ]]; then
      set +o pipefail
      out=$(gzip -dc "$fq" | awk 'NR%4==2{l=length($0); if(l>m)m=l; n++; if(n>=200) exit} END{print (m?m:0)}' || true)
      set -o pipefail
      echo "${out:-0}"
    else
      awk 'NR%4==2{l=length($0); if(l>m)m=l; n++; if(n>=200) exit} END{print (m?m:0)}' "$fq"
    fi
  }
  choose_odd_kmer() {
    local read_len="$1"
    local cap="$2"
    local min_k="$3"
    local k=$(( read_len * 7 / 10 ))
    (( k > cap )) && k=$cap
    (( k > read_len - 5 )) && k=$(( read_len - 5 ))
    (( k < min_k )) && k=$min_k
    (( k % 2 == 0 )) && k=$(( k - 1 ))
    (( k < min_k )) && k=$min_k
    echo "$k"
  }
  BLOOM=80G
  READS=( !{reads} )
  LEN_R1=$(infer_read_len "${READS[0]}")
  LEN_R2=0
  if [[ ${#READS[@]} -eq 2 ]]; then
    LEN_R2=$(infer_read_len "${READS[1]}")
  fi
  MAX_READ_LEN=$(( LEN_R1 > LEN_R2 ? LEN_R1 : LEN_R2 ))
  [[ "${MAX_READ_LEN}" -gt 0 ]] || MAX_READ_LEN=150
  KMER=$(choose_odd_kmer "${MAX_READ_LEN}" 96 25)
if [[ ${#READS[@]} -eq 2 ]]; then
  abyss-pe name="${GENOME}" k="${KMER}" in="${READS[0]} ${READS[1]}" j="!{task.cpus}" B="${BLOOM}" !{params.abyss_args ?: ""}
  CANDIDATES=( "${GENOME}-contigs.fa" "${GENOME}-unitigs.fa" )
else
  abyss-pe name="${GENOME}" k="${KMER}" se="${READS[0]}" j="!{task.cpus}" B="${BLOOM}" !{params.abyss_args ?: ""}
  CANDIDATES=( "${GENOME}-unitigs.fa" "${GENOME}-contigs.fa" )
fi

OUT=""
for f in "${CANDIDATES[@]}"; do
  if [[ -s "$f" ]]; then
    OUT="$f"
    break
  fi
done
[[ -n "${OUT}" ]] || { echo "ERROR: ABySS assembly output not found" >&2; ls -lh . || true; exit 3; }
cp "${OUT}" assembly.fasta
  '''
}



process MASURCA {
  tag { "${genome_name}:masurca" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/masurca" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.masurca_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.masurca_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.masurca_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/masurca-4.1.4-ha5bb246_2"
  container "${params.container_masurca ?: 'docker://quay.io/biocontainers/masurca:4.1.4--ha5bb246_2'}"

  input:
  tuple val(genome_name), path(reads, arity: '2'), val(genome_size)

  output:
  tuple val(genome_name), val('masurca'), path('assembly.fasta'), emit: assembly

    shell: "set -euo pipefail; bash !{projectDir}/bin/run_masurca.sh \"!{reads[0]}\" \"!{reads[1]}\" \"!{task.cpus}\" \"!{task.memory.toMega()}\" \"!{params.masurca_ulimit_n}\" \"!{params.masurca_jf_size}\" \"!{params.masurca_pe_mean}\" \"!{params.masurca_pe_stdev}\" \"!{params.masurca_ca_mem_frac}\" \"!{params.masurca_ca_parameters_extra}\" \"!{params.masurca_allow_partial}\""
}



process VELVET {
  tag { "${genome_name}:velvet" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/velvet" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.velvet_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.velvet_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.velvet_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/velvet-1.2.10"
  container "${params.container_velvet ?: 'docker://quay.io/biocontainers/velvet:1.2.10--h577a1d6_9'}"

  input:
  tuple val(genome_name), path(reads, arity: '1..2'), val(genome_size)

  output:
  tuple val(genome_name), val('velvet'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail
  infer_read_len() {
    local fq="$1"
    local out="0"
    if [[ "$fq" == *.gz ]]; then
      set +o pipefail
      out=$(gzip -dc "$fq" | awk 'NR%4==2{l=length($0); if(l>m)m=l; n++; if(n>=200) exit} END{print (m?m:0)}' || true)
      set -o pipefail
      echo "${out:-0}"
    else
      awk 'NR%4==2{l=length($0); if(l>m)m=l; n++; if(n>=200) exit} END{print (m?m:0)}' "$fq"
    fi
  }
  choose_odd_kmer() {
    local read_len="$1"
    local cap="$2"
    local min_k="$3"
    local k=$(( read_len * 7 / 10 ))
    (( k > cap )) && k=$cap
    (( k > read_len - 5 )) && k=$(( read_len - 5 ))
    (( k < min_k )) && k=$min_k
    (( k % 2 == 0 )) && k=$(( k - 1 ))
    (( k < min_k )) && k=$min_k
    echo "$k"
  }
  INS_LEN=350
  OUTDIR="velvet_out"
  READS=( !{reads} )
  LEN_R1=$(infer_read_len "${READS[0]}")
  LEN_R2=0
  if [[ ${#READS[@]} -eq 2 ]]; then
    LEN_R2=$(infer_read_len "${READS[1]}")
  fi
  MAX_READ_LEN=$(( LEN_R1 > LEN_R2 ? LEN_R1 : LEN_R2 ))
  [[ "${MAX_READ_LEN}" -gt 0 ]] || MAX_READ_LEN=150
  KMER=$(choose_odd_kmer "${MAX_READ_LEN}" 71 21)
  if [[ ${#READS[@]} -eq 2 ]]; then
    velveth "${OUTDIR}" "${KMER}" !{params.velveth_args ?: ""} -shortPaired -fastq.gz -separate "${READS[0]}" "${READS[1]}"
    velvetg "${OUTDIR}" !{params.velvetg_args ?: ""} -exp_cov auto -cov_cutoff auto -ins_length "${INS_LEN}"
  else
    velveth "${OUTDIR}" "${KMER}" !{params.velveth_args ?: ""} -short -fastq.gz "${READS[0]}"
    velvetg "${OUTDIR}" !{params.velvetg_args ?: ""} -exp_cov auto -cov_cutoff auto
  fi
  [[ -s "${OUTDIR}/contigs.fa" ]] || { echo "ERROR: Velvet contigs not found" >&2; ls -lh "${OUTDIR}" || true; exit 3; }
  cp "${OUTDIR}/contigs.fa" assembly.fasta
  '''
}


process CHOPPER_TRIM {
  tag { "${genome_name}:${readId(fastq)}" }
  // Save trimmed reads and trimming reports into separate folders for clarity.
  publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/trimmed_fastq/${readId(fastq)}" }, mode: 'copy', overwrite: false, failOnError: false, pattern: 'trimmed_*.fastq.gz'
  publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/trimming_report/${readId(fastq)}" }, mode: 'copy', overwrite: false, failOnError: false, pattern: 'chopper.*'
  publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/trimming_report/${readId(fastq)}" }, mode: 'copy', overwrite: false, failOnError: false, pattern: 'chopper.command.log'

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.chopper_cpus ?: 8) as int, task.attempt) }
  memory { scaleMem(params.chopper_mem ?: '32 GB', task.attempt) }
  time   { scaleTime(params.chopper_time ?: '24h', task.attempt) }

  conda "${params.conda_env_root}/chopper-0.15.0-h7f49ad2_0"
  // Default to chopper 0.9.0 (not the older 0.12.0 image requested to be avoided).
  container "${params.container_chopper ?: 'docker://quay.io/biocontainers/chopper:0.15.0--h7f49ad2_0'}"

  input:
  tuple val(genome_name), path(fastq), val(genome_size)

  output:
  tuple val(genome_name), path('trimmed_*.fastq.gz'), val(genome_size), emit: trimmed
  tuple val(genome_name), path('chopper.stderr.log'), path('chopper.params.txt'), path('chopper.command.log'), emit: report

  shell:
  '''
  set -euo pipefail

  IN="!{fastq}"
  IN_BASENAME="$(basename "${IN}")"
  IN_BASENAME="${IN_BASENAME%.gz}"
  IN_BASENAME="${IN_BASENAME%.fastq}"
  IN_BASENAME="${IN_BASENAME%.fq}"

  OUT="trimmed_${IN_BASENAME}_!{task.index}.fastq.gz"

  MINQ="!{params.chopper_minqual ?: 10}"
  MINL="!{params.chopper_minlen  ?: 1000}"
  EXTRA="!{params.chopper_args ?: ''}"
  if [[ "${EXTRA}" == "null" ]]; then EXTRA=""; fi

  if [[ "${IN}" == *.gz ]]; then
    {
      echo "input=${IN}";
      echo "minqual=${MINQ}";
      echo "minlen=${MINL}";
      echo "threads=!{task.cpus}";
      echo "extra=${EXTRA}";
    } > chopper.params.txt
    zcat "${IN}" | chopper -t !{task.cpus} -q "${MINQ}" -l "${MINL}" ${EXTRA} 2> chopper.stderr.log | gzip -c > "${OUT}"
  else
    {
      echo "input=${IN}";
      echo "minqual=${MINQ}";
      echo "minlen=${MINL}";
      echo "threads=!{task.cpus}";
      echo "extra=${EXTRA}";
    } > chopper.params.txt
    cat "${IN}" | chopper -t !{task.cpus} -q "${MINQ}" -l "${MINL}" ${EXTRA} 2> chopper.stderr.log | gzip -c > "${OUT}"
  fi

  # With process.scratch enabled the task runs in node-local scratch, while
  # .command.log lives in the shared task work dir - so a bare `.command.log`
  # here never resolves and the published file was always 0 bytes.
  CMD_LOG=".command.log"
  if [[ ! -f "$CMD_LOG" && -n "${NXF_TASK_WORKDIR:-}" ]]; then
    CMD_LOG="${NXF_TASK_WORKDIR}/.command.log"
  fi
  if [[ -f "$CMD_LOG" ]]; then
    cp "$CMD_LOG" chopper.command.log 2>/dev/null || : > chopper.command.log
  else
    : > chopper.command.log
  fi
  '''
}

// Legacy process retained for backwards compatibility. The workflow now trims all long reads with chopper.
// process PORECHOP_TRIM {
//   tag { "${genome_name}:${readId(fastq)}" }
  // Save trimmed reads and trimming reports into separate folders for clarity.
//   publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/trimmed_fastq/${readId(fastq)}" }, mode: 'copy', overwrite: false, failOnError: false, pattern: 'trimmed_*.fastq.gz'
//   publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/trimming_report/${readId(fastq)}" }, mode: 'copy', overwrite: false, failOnError: false, pattern: 'porechop.stderr.log'

//   errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
//   maxRetries 2

//   cpus   { scaleCpus((params.porechop_cpus ?: 8) as int, task.attempt) }

//   memory { scaleMem(params.porechop_mem ?: '32 GB', task.attempt) }
//   time   { scaleTime(params.porechop_time ?: '24h', task.attempt) }

//   conda "${params.conda_env_root}/porechop-0.2.4"
//   container "${params.container_porechop ?: null}"

//  input:
//   tuple val(genome_name), path(fastq), val(genome_size)

//   output:
  // Use a unique output name per input FASTQ to avoid filename collisions when multiple reads are grouped.
//   tuple val(genome_name), path('trimmed_*.fastq.gz'), val(genome_size), emit: trimmed

//   shell:
//   '''
//   set -euo pipefail

//   # Porechop is intended for Oxford Nanopore adapter trimming.
//   # GUDA routes PacBio/HiFi/SMRT reads to CHOPPER_TRIM by default.
//   # If PacBio reads reach this process (e.g. --force_porechop true), GUDA will pass them through unchanged.
//   FORCE_PORECHOP="!{params.force_porechop ?: 'false'}"
//   NAME_LC="$(echo "!{genome_name}" | tr '[:upper:]' '[:lower:]')"
//   PATH_LC="$(echo "!{fastq}" | tr '[:upper:]' '[:lower:]')"

//   IN_BASENAME="$(basename "!{fastq}")"
//   IN_BASENAME="${IN_BASENAME%.gz}"
//   IN_BASENAME="${IN_BASENAME%.fastq}"
//   IN_BASENAME="${IN_BASENAME%.fq}"

//   OUT="trimmed_${IN_BASENAME}_!{task.index}.fastq.gz"

//   if [[ "$FORCE_PORECHOP" != "true" && "$FORCE_PORECHOP" != "1" ]]; then
//     if [[ "$NAME_LC" == *pacbio* || "$PATH_LC" == *pacbio* || "$NAME_LC" == *smrt* || "$PATH_LC" == *smrt* ]]; then
//       echo "INFO: Detected PacBio/SMRT reads (name/path). Skipping Porechop and passing reads through unchanged." >&2
//       ln -sf "!{fastq}" "${OUT}" 2>/dev/null || cp -aL "!{fastq}" "${OUT}"
//       exit 0
//     fi
//   fi

//   THREADS=!{task.cpus}
//   if [[ "$THREADS" -gt 16 ]]; then THREADS=16; fi

//   porechop \
//     -i "!{fastq}" \
//     -o "${OUT}" \
//     --threads "${THREADS}" \
//     !{params.porechop_args ?: ""} \
//     2> porechop.stderr.log
//   '''
// }

process PREPARE_READS {
  tag { genome_name }
  publishDir path: { "${params.outdir}/QC/after_trimming/${genome_name}/prepared_reads" }, mode: 'copy', overwrite: false, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.prepare_reads_cpus ?: 1) as int, task.attempt) }
  memory { scaleMem(params.prepare_reads_mem ?: '1 GB', task.attempt) }
  time   { scaleTime(params.prepare_reads_time ?: '1h', task.attempt) }

  input:
  tuple val(genome_name), path(reads)

  output:
  tuple val(genome_name), path('all_reads.fofn'), emit: fofn
  tuple val(genome_name), path('reads_list.txt'), emit: reads_list

  script:
  """
  set -euo pipefail
  : > all_reads.fofn
  : > reads_list.txt

  resolve_path() {
    local p="\$1"
    if command -v realpath >/dev/null 2>&1; then
      realpath "\$p"
    else
      readlink -f "\$p"
    fi
  }

  # Write absolute paths so downstream assemblers (running in different work dirs)
  # can always locate the reads.
  for f in ${reads}; do
    abs="\$(resolve_path \"\$f\")"
    echo "\$abs" >> all_reads.fofn
    echo "\$abs" >> reads_list.txt
  done
  """
}

process ASSEMBLY_STATS {
  tag { "${genome_name}:${assembler}:assembly_stats" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.assembly_stats_cpus ?: 1) as int, task.attempt) }
  memory { scaleMem(params.assembly_stats_mem ?: '4 GB', task.attempt) }
  time   { scaleTime(params.assembly_stats_time ?: '2h', task.attempt) }

  input:
  tuple val(genome_name), val(assembler), path(assembly)

  output:
  tuple val(genome_name), val(assembler), path('assembly_stats.txt'), emit: summary
  tuple val(genome_name), val(assembler), path('assembly_stats.tsv'), emit: tsv

  shell:
  '''
  set -euo pipefail

  python3 - <<'PY'
from pathlib import Path

fa = Path('!{assembly}')
lengths = []
gc = 0
seq = []
with fa.open() as handle:
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if seq:
                s = ''.join(seq).upper()
                lengths.append(len(s))
                gc += s.count('G') + s.count('C')
                seq = []
        else:
            seq.append(line)
    if seq:
        s = ''.join(seq).upper()
        lengths.append(len(s))
        gc += s.count('G') + s.count('C')

lengths.sort(reverse=True)
total = sum(lengths)
contigs = len(lengths)
longest = lengths[0] if lengths else 0
shortest = lengths[-1] if lengths else 0

def nx(target):
    if total == 0:
        return 0
    cutoff = total * target
    running = 0
    for length in lengths:
        running += length
        if running >= cutoff:
            return length
    return 0

n50 = nx(0.5)
n90 = nx(0.9)
gc_pct = ((gc / total) * 100.0) if total else 0.0

rows = [
    ('genome_name', '!{genome_name}'),
    ('assembler', '!{assembler}'),
    ('assembly_file', fa.name),
    ('contigs', str(contigs)),
    ('total_bases', str(total)),
    ('longest_contig', str(longest)),
    ('shortest_contig', str(shortest)),
    ('N50', str(n50)),
    ('N90', str(n90)),
    ('GC_percent', f'{gc_pct:.2f}'),
]

with open('assembly_stats.txt', 'w') as out:
    print('GUDA assembly statistics', file=out)
    for k, v in rows:
        print(f'{k}\t{v}', file=out)

with open('assembly_stats.tsv', 'w') as out:
    print('metric\tvalue', file=out)
    for k, v in rows:
        print(f'{k}\t{v}', file=out)
PY
  '''
}

process FLYE {
  tag { "${genome_name}:flye" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/flye" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.flye_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.flye_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.flye_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/flye-2.9.6-py313h7fbb527_1"
  container "${params.container_flye ?: null}"

  input:
  tuple val(genome_name), path(reads, arity: '1..*'), val(genome_size)

  output:
  tuple val(genome_name), val('flye'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail

  READS=( !{reads} )

  # Select Flye read mode based on sample name/path heuristics.
  NAME_LC=$(echo "!{genome_name}" | tr '[:upper:]' '[:lower:]')
  FIRST_READ="${READS[0]:-}"
  PATH_LC=$(echo "$FIRST_READ" | tr '[:upper:]' '[:lower:]')

  FLYE_MODE="--nano-raw"
  if [[ "$NAME_LC" == *pacbio* || "$NAME_LC" == *smrt* || "$PATH_LC" == *pacbio* || "$PATH_LC" == *smrt* ]]; then
    FLYE_MODE="--pacbio-raw"
  fi
  if [[ "$NAME_LC" == *hifi* || "$NAME_LC" == *ccs* || "$PATH_LC" == *hifi* || "$PATH_LC" == *ccs* ]]; then
    FLYE_MODE="--pacbio-hifi"
  fi

  flye     ${FLYE_MODE} "${READS[@]}"     --genome-size "!{genome_size}"     --out-dir flye_out     --threads !{task.cpus}     !{params.flye_args ?: ""}

  [[ -s flye_out/assembly.fasta ]] || { echo "Flye output not found" >&2; ls -lh flye_out || true; exit 3; }
  cp flye_out/assembly.fasta assembly.fasta
  '''
}


process RAVEN {
  tag { "${genome_name}:raven" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/raven" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.raven_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.raven_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.raven_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/raven-1.8.3"
  container "${params.container_raven ?: null}"

  input:
  tuple val(genome_name), path(reads, arity: '1..*')

  output:
  tuple val(genome_name), val('raven'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail

  READS=( !{reads} )

  raven     -t !{task.cpus}     --polishing-rounds 2     !{params.raven_args ?: ""}     "${READS[@]}"     > assembly.fasta
  '''
}


process SHASTA {
  tag { "${genome_name}:shasta" }

  // NOTE: Do not force `executor 'local'` here.
  // When running with `-profile slurm` (or another grid executor), keeping SHASTA on the grid
  // prevents "Process requirement exceeds available CPUs" errors on the driver/login node.
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/shasta" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.shasta_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.shasta_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.shasta_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/shasta-0.14.0"
  container "${params.container_shasta ?: null}"

  input:
  tuple val(genome_name), path(reads, arity: '1..*')

  output:
  tuple val(genome_name), val('shasta'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail
  mkdir -p shasta_out
  CONFIG="!{params.shasta_config ?: 'Nanopore-May2022'}"

  READS=( !{reads} )

  INPUT_ARGS=()
  # Shasta 0.14.x does not support .gz inputs. Decompress to local .fastq/.fq files when needed.
  UNCOMP_DIR="reads_uncompressed"
  mkdir -p "${UNCOMP_DIR}"

  for f in "${READS[@]}"; do
    [[ -z "$f" ]] && continue
    [[ -f "$f" ]] || { echo "Missing read: $f" >&2; exit 1; }
    if [[ "$f" == *.gz ]]; then
      out="${UNCOMP_DIR}/$(basename "${f%.gz}")"
      if [[ ! -s "$out" ]]; then
        gzip -cd "$f" > "$out"
      fi
      INPUT_ARGS+=( --input "$out" )
    else
      INPUT_ARGS+=( --input "$f" )
    fi
  done

  shasta     "${INPUT_ARGS[@]}"     --assemblyDirectory shasta_out     --threads !{task.cpus}     --config "${CONFIG}"     !{params.shasta_args ?: ""}

  [[ -s shasta_out/Assembly.fasta ]] || { echo "Shasta output not found" >&2; ls -lh shasta_out || true; exit 3; }
  cp shasta_out/Assembly.fasta assembly.fasta
  '''
}


process NEXTDENOVO {
  tag { "${genome_name}:nextdenovo" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/nextdenovo" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.nextdenovo_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.nextdenovo_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.nextdenovo_time ?: '167h', task.attempt) }

  conda "${params.conda_env_root}/nextdenovo-2.5.2-py311hc29ee83_7"
  container "${params.container_nextdenovo ?: null}"

  input:
  tuple val(genome_name), path(reads, arity: '1..*'), val(genome_size)

  output:
  tuple val(genome_name), val('nextdenovo'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail

  READS=( !{reads} )

  # NextDenovo expects a FOFN. Write paths that are valid inside the container/executor.
  : > reads.fofn
  for f in "${READS[@]}"; do
    if [[ "$f" = /* ]]; then
      echo "$f" >> reads.fofn
    else
      echo "$PWD/$f" >> reads.fofn
    fi
  done

  ND_MEM_CFG="!{ ((params.use_slurm_allocation != null && params.use_slurm_allocation.toString().toBoolean()) || !params.nextdenovo_mem_cfg) ? ((Math.max(1, task.memory.toGiga() as int) as int).toString() + 'g') : params.nextdenovo_mem_cfg.toString() }"
  python3 !{projectDir}/bin/make_nextdenovo_cfg.py     --fofn reads.fofn     --genome_size "!{genome_size}"     --workdir nextdenovo_work     --threads !{task.cpus}     --mem "${ND_MEM_CFG}"     --out nextdenovo.cfg

  nextDenovo nextdenovo.cfg !{params.nextdenovo_args ?: ""}

  ASM=""
  if [[ -f nextdenovo_work/03.ctg_graph/nd.asm.fasta ]]; then
    ASM="nextdenovo_work/03.ctg_graph/nd.asm.fasta"
  else
    ASM=$(find nextdenovo_work -name "nd.asm.fasta" -print -quit || true)
  fi

  [[ -n "${ASM}" && -f "${ASM}" ]] || { echo "NextDenovo assembly not found" >&2; exit 1; }
  cp "${ASM}" assembly.fasta
  '''
}


process WTDBG2 {
  tag { "${genome_name}:wtdbg2" }
  publishDir path: { "${params.outdir}/Assembly/${genome_name}/wtdbg2" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.wtdbg2_cpus ?: 24) as int, task.attempt) }
  memory { scaleMem(params.wtdbg2_mem ?: '120 GB', task.attempt) }
  time   { scaleTime(params.wtdbg2_time ?: '48h', task.attempt) }

  conda "${params.conda_env_root}/wtdbg2-2.5"
  container "${params.container_wtdbg2 ?: null}"

  input:
  tuple val(genome_name), path(reads, arity: '1..*'), val(genome_size)

  output:
  tuple val(genome_name), val('wtdbg2'), path('assembly.fasta'), emit: assembly

  shell:
  '''
  set -euo pipefail
  mkdir -p wtdbg2_out

  READS=( !{reads} )

  # Pick the wtdbg2 sequencing-technology preset (same name/path heuristic the
  # FLYE process uses).
  #   -x ont : Oxford Nanopore
  #   -x sq  : PacBio Sequel (CLR)      -x rs : PacBio RS II (CLR)
  #   -x ccs : PacBio HiFi / CCS
  NAME_LC=$(echo "!{genome_name}" | tr '[:upper:]' '[:lower:]')
  FIRST_READ="${READS[0]:-}"
  PATH_LC=$(echo "$FIRST_READ" | tr '[:upper:]' '[:lower:]')

  PRESET="ont"
  if [[ "$NAME_LC" == *pacbio* || "$NAME_LC" == *smrt* || "$PATH_LC" == *pacbio* || "$PATH_LC" == *smrt* ]]; then
    PRESET="sq"
  fi
  if [[ "$NAME_LC" == *rsii* || "$NAME_LC" == *rs2* || "$PATH_LC" == *rsii* || "$PATH_LC" == *rs2* ]]; then
    PRESET="rs"
  fi
  if [[ "$NAME_LC" == *hifi* || "$NAME_LC" == *ccs* || "$PATH_LC" == *hifi* || "$PATH_LC" == *ccs* ]]; then
    PRESET="ccs"
  fi
  echo "[wtdbg2] preset=${PRESET} genome_size=!{genome_size} threads=!{task.cpus}" >&2

  # wtdbg2 takes one -i per input FASTQ.
  IN_ARGS=()
  for r in "${READS[@]}"; do IN_ARGS+=( -i "$r" ); done

  # Stage 1: fuzzy de Bruijn graph -> contig layout
  wtdbg2 -x "${PRESET}" -g "!{genome_size}" -t !{task.cpus} "${IN_ARGS[@]}" -fo wtdbg2_out/sample !{params.wtdbg2_args ?: ""}

  [[ -s wtdbg2_out/sample.ctg.lay.gz ]] || { echo "wtdbg2 layout not produced" >&2; ls -lh wtdbg2_out || true; exit 3; }

  # Stage 2: consensus over the layout (this is the step that emits bases)
  wtpoa-cns -t !{task.cpus} -i wtdbg2_out/sample.ctg.lay.gz -fo wtdbg2_out/sample.raw.fa

  [[ -s wtdbg2_out/sample.raw.fa ]] || { echo "wtpoa-cns consensus not produced" >&2; ls -lh wtdbg2_out || true; exit 3; }

  # Stage 3 (optional, --wtdbg2_polish true): one round of read-to-assembly
  # polishing. Needs minimap2 + samtools, which are in the conda env but NOT in
  # the wtdbg biocontainer, so this self-skips rather than failing the run.
  FINAL="wtdbg2_out/sample.raw.fa"
  if [[ "!{params.wtdbg2_polish}" == "true" ]]; then
    if command -v minimap2 >/dev/null 2>&1 && command -v samtools >/dev/null 2>&1; then
      case "${PRESET}" in
        ont) MM_PRESET="map-ont" ;;
        ccs) MM_PRESET="map-hifi" ;;
        *)   MM_PRESET="map-pb" ;;
      esac
      minimap2 -t !{task.cpus} -ax "${MM_PRESET}" -r2k wtdbg2_out/sample.raw.fa "${READS[@]}" \
        | samtools sort -@ 4 -o wtdbg2_out/sample.bam -
      samtools view -F 0x900 wtdbg2_out/sample.bam \
        | wtpoa-cns -t !{task.cpus} -d wtdbg2_out/sample.raw.fa -i - -fo wtdbg2_out/sample.cns.fa
      if [[ -s wtdbg2_out/sample.cns.fa ]]; then
        FINAL="wtdbg2_out/sample.cns.fa"
      else
        echo "[wtdbg2] polish produced no output; keeping raw consensus" >&2
      fi
    else
      echo "[wtdbg2] wtdbg2_polish=true but minimap2/samtools not on PATH; keeping raw consensus" >&2
    fi
  fi

  cp "${FINAL}" assembly.fasta
  [[ -s assembly.fasta ]] || { echo "wtdbg2 assembly.fasta is empty" >&2; exit 3; }
  '''
}


// ----------------------------
// Repeat masking (Dfam setup -> RepeatModeler2 -> RepeatMasker softmask)
// ----------------------------

include { DFAM_SETUP; REPEATMODELER2; REPEATMASKER_SOFTMASK } from './modules/repeats'

process BUSCO_PREFETCH {
  tag { "busco_prefetch:${lineage}" }
  publishDir path: { "${params.outdir}/Busco_lineage" }, mode: 'copy', overwrite: false, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.busco_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.busco_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.busco_time ?: '72h', task.attempt) }

  conda "${params.conda_env_root}/busco-6.1.0-pyhdfd78af_2"
  container "${params.container_busco ?: null}"

  input:
  val lineage

  output:
  path 'busco_cache', emit: cache_dir
  path 'busco_cache/.prefetch_done', emit: done

  shell:
  '''
  set -euo pipefail
  mkdir -p busco_cache
  BUSCO_BIN=$(command -v busco || true)
  if [[ -z "$BUSCO_BIN" ]]; then
    echo "ERROR: busco executable not found in the active runtime environment" >&2
    exit 127
  fi
  if [[ -f busco_cache/.prefetch_done ]]; then
    echo "BUSCO lineage cache already present; skipping download" >&2
  else
    "$BUSCO_BIN" --download_path busco_cache --download "!{lineage}" !{params.busco_prefetch_args ?: ""}
    date > busco_cache/.prefetch_done
  fi
  '''
}

process BUSCO_ASSEMBLY {
  tag { "${genome_name}:${assembler}:busco" }
  publishDir path: { "${params.outdir}/Busco_lineage/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.busco_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.busco_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.busco_time ?: '72h', task.attempt) }

  conda "${params.conda_env_root}/busco-6.1.0-pyhdfd78af_2"
  container "${params.container_busco ?: null}"

  input:
  tuple val(genome_name), val(assembler), path(assembly)
  val lineage
  each path(cache_dir)
  each path(prefetch_done)

  output:
  tuple val(genome_name), val(assembler), path('busco_out'), emit: outdir
  shell:
  '''
  set -euo pipefail
  mkdir -p busco_out
  RUN="!{genome_name}__before_masking__!{assembler}"
  busco \
    -i "!{assembly}" \
    -m genome \
    -c !{task.cpus} \
    -l "!{lineage}" \
    --out "$RUN" \
    --out_path busco_out \
    --download_path "!{cache_dir}" \
    !{params.busco_args ?: ""}
  '''
}

process BUSCO_ASSEMBLY_MASKED {
  tag { "${genome_name}:${assembler}:busco_masked" }
  publishDir path: { "${params.outdir}/Busco_masked/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.busco_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.busco_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.busco_time ?: '72h', task.attempt) }

  conda "${params.conda_env_root}/busco-6.1.0-pyhdfd78af_2"
  container "${params.container_busco ?: null}"

  input:
  tuple val(genome_name), val(assembler), path(masked_assembly)
  val lineage
  each path(cache_dir)
  each path(prefetch_done)

  output:
  tuple val(genome_name), val(assembler), path('busco_out'), emit: outdir

  shell:
  '''
  set -euo pipefail
  mkdir -p busco_out
  RUN="!{genome_name}__after_masking__!{assembler}"
  busco \
    -i "!{masked_assembly}" \
    -m genome \
    -c !{task.cpus} \
    -l "!{lineage}" \
    --out "$RUN" \
    --out_path busco_out \
    --download_path "!{cache_dir}" \
    !{params.busco_args ?: ""}
  '''
}

process AUGUSTUS_PREDICT_STAGE {
  tag { "${stage}:${genome_name}:${assembler}:augustus" }
  publishDir path: { "${params.outdir}/Annotation_result/${stage}/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.augustus_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.augustus_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.augustus_time ?: '84h', task.attempt) }

  conda "${params.conda_env_root}/augustus-3.5.0-pl5321h5653ebf_10"
  container "${params.container_augustus ?: null}"

  input:
  tuple val(stage), val(genome_name), val(assembler), path(assembly)
  val species

  output:
  tuple val(stage), val(genome_name), val(assembler), path('annotation_out/*.gff3'), path(assembly), emit: gff
  tuple val(stage), val(genome_name), val(assembler), path('annotation_out/*.gff'), emit: gff_clean

  shell:

  '''

  set -euo pipefail

  mkdir -p annotation_out


  SOFTMASK=0

  if [[ "!{stage}" == "after_mask" ]]; then

    SOFTMASK=1

  fi


  # IMPORTANT: keep all lines contiguous when using backslash continuations.
  # Blank lines would terminate the command and make options (eg --species) look like separate shell commands.
  augustus \
    --species="!{species}" \
    --softmasking="${SOFTMASK}" \
    --gff3=on \
    --stopCodonExcludedFromCDS=false \
    --strand=both \
    --UTR=off \
    !{params.augustus_args ?: ""} \
    "!{assembly}" \
    > "annotation_out/!{genome_name}.!{assembler}.augustus.gff3"


  # Also write a cleaned .gff with all comment/header lines removed (lines starting with '#')

  grep -v '^#' annotation_out/!{genome_name}.!{assembler}.augustus.gff3 > annotation_out/!{genome_name}.!{assembler}.augustus.gff

  '''
}

// NOTE: Nextflow processes must have unique names. We run AUGUSTUS twice (before and after masking),
// so we provide a second process with an identical body but a different name.
process AUGUSTUS_PREDICT_STAGE_after_masked {
  tag { "${stage}:${genome_name}:${assembler}:augustus" }
  publishDir path: { "${params.outdir}/Annotation_result/${stage}/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.augustus_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.augustus_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.augustus_time ?: '84h', task.attempt) }

  conda "${params.conda_env_root}/augustus-3.5.0-pl5321h5653ebf_10"
  container "${params.container_augustus ?: null}"

  input:
  tuple val(stage), val(genome_name), val(assembler), path(assembly)
  val species

  output:
  tuple val(stage), val(genome_name), val(assembler), path('annotation_out/*.gff3'), path(assembly), emit: gff
  tuple val(stage), val(genome_name), val(assembler), path('annotation_out/*.gff'), emit: gff_clean

  shell:

  '''

  set -euo pipefail

  mkdir -p annotation_out


  SOFTMASK=0

  if [[ "!{stage}" == "after_mask" ]]; then

    SOFTMASK=1

  fi


  # IMPORTANT: keep all lines contiguous when using backslash continuations.
  # Blank lines would terminate the command and make options (eg --species) look like separate shell commands.
  augustus \
    --species="!{species}" \
    --softmasking="${SOFTMASK}" \
    --gff3=on \
    --stopCodonExcludedFromCDS=false \
    --strand=both \
    --UTR=off \
    !{params.augustus_args ?: ""} \
    "!{assembly}" \
    > "annotation_out/!{genome_name}.!{assembler}.augustus.gff3"


  # Also write a cleaned .gff with all comment/header lines removed (lines starting with '#')

  grep -v '^#' annotation_out/!{genome_name}.!{assembler}.augustus.gff3 > annotation_out/!{genome_name}.!{assembler}.augustus.gff

  '''
}

process GFFREAD_EXTRACT_STAGE {
  tag { "${stage}:${genome_name}:${assembler}:gffread" }
  publishDir path: { "${params.outdir}/Annotation_result/${stage}/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.gffread_cpus ?: 4) as int, task.attempt) }
  memory { scaleMem(params.gffread_mem ?: '16 GB', task.attempt) }
  time   { scaleTime(params.gffread_time ?: '8h', task.attempt) }

  conda "${params.conda_env_root}/gffread-0.12.9-hf426362_0"
  container "${params.container_gffread ?: null}"

  input:
  tuple val(stage), val(genome_name), val(assembler), path(gff3), path(assembly)

  output:
  tuple val(stage), val(genome_name), val(assembler), path('annotation_out'), emit: outdir

  script:
  """
  set -euo pipefail
  mkdir -p annotation_out
  cp "${gff3}" annotation_out/
  gffread \
    -g "${assembly}" \
    -x annotation_out/${genome_name}.${assembler}.cds.fa \
    -y annotation_out/${genome_name}.${assembler}.prot.fa \
    ${params.gffread_args ?: ''} \
    "${gff3}"
  """
}


process GFFREAD_EXTRACT_STAGE_after_masked {
  tag { "${stage}:${genome_name}:${assembler}:gffread" }
  publishDir path: { "${params.outdir}/Annotation_result/${stage}/${genome_name}/${assembler}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.gffread_cpus ?: 4) as int, task.attempt) }
  memory { scaleMem(params.gffread_mem ?: '16 GB', task.attempt) }
  time   { scaleTime(params.gffread_time ?: '8h', task.attempt) }

  conda "${params.conda_env_root}/gffread-0.12.9-hf426362_0"
  container "${params.container_gffread ?: null}"

  input:
  tuple val(stage), val(genome_name), val(assembler), path(gff3), path(assembly)

  output:
  tuple val(stage), val(genome_name), val(assembler), path('annotation_out'), emit: outdir

  script:
  """
  set -euo pipefail
  mkdir -p annotation_out
  cp "${gff3}" annotation_out/
  gffread \
    -g "${assembly}" \
    -x annotation_out/${genome_name}.${assembler}.cds.fa \
    -y annotation_out/${genome_name}.${assembler}.prot.fa \
    ${params.gffread_args ?: ''} \
    "${gff3}"
  """
}


process QUAST_BEFORE_COMBINE_NOREF {
  tag { "${genome_name}:quast" }
  publishDir path: { "${params.outdir}/quast_before_masking/${genome_name}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.quast_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.quast_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.quast_time ?: '24h', task.attempt) }

  conda "${params.conda_env_root}/quast-5.3.0"
  container "${params.container_quast ?: 'docker://quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2'}"

  input:
  tuple val(genome_name), val(assembler_names), path(assembly_files, stageAs: 'assembly??.fasta')

  output:
  tuple val(genome_name), path('quast_out'), emit: outdir

  script:
  def labels = assembler_names.collect { name -> "${genome_name}__before_masking__${name}" }.join(",")
  // Declare FASTAs as path inputs so containers/scratch receive every assembly.
  def files = [assembly_files].flatten().collect { fasta -> '"' + fasta + '"' }.join(' ')
  """
  set -euo pipefail
  mkdir -p quast_out
  quast.py \
    ${files} \
    -o quast_out \
    --threads ${task.cpus} \
    --labels ${labels} \
    --large \
    --k-mer-stats \
    ${params.quast_args ?: ''}
  """
}

process QUAST_BEFORE_COMBINE_REF {
  tag { "${genome_name}:quast" }
  publishDir path: { "${params.outdir}/quast_before_masking/${genome_name}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.quast_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.quast_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.quast_time ?: '24h', task.attempt) }

  conda "${params.conda_env_root}/quast-5.3.0"
  container "${params.container_quast ?: 'docker://quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2'}"

  input:
  tuple val(genome_name), val(assembler_names), path(assembly_files, stageAs: 'assembly??.fasta'), path(quast_ref)

  output:
  tuple val(genome_name), path('quast_out'), emit: outdir

  script:
  def labels = assembler_names.collect { name -> "${genome_name}__before_masking__${name}" }.join(",")
  // Declare FASTAs as path inputs so containers/scratch receive every assembly.
  def files = [assembly_files].flatten().collect { fasta -> '"' + fasta + '"' }.join(' ')
  """
  set -euo pipefail
  mkdir -p quast_out
  quast.py \
    ${files} \
    -o quast_out \
    --threads ${task.cpus} \
    --labels ${labels} \
    --large \
    --k-mer-stats \
    ${params.quast_args ?: ''} \
    -r "${quast_ref}"
  """
}

// QUAST after repeat masking (only runs when masking is enabled)
process QUAST_AFTER_COMBINE_NOREF {
  tag { "${genome_name}:quast_after" }
  publishDir path: { "${params.outdir}/quast_after_masking/${genome_name}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.quast_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.quast_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.quast_time ?: '24h', task.attempt) }

  conda "${params.conda_env_root}/quast-5.3.0"
  container "${params.container_quast ?: 'docker://quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2'}"

  input:
  tuple val(genome_name), val(assembler_names), path(assembly_files, stageAs: 'assembly??.fasta')

  output:
  tuple val(genome_name), path('quast_out'), emit: outdir

  script:
  def labels = assembler_names.collect { name -> "${genome_name}__after_masking__${name}" }.join(",")
  // Declare FASTAs as path inputs so containers/scratch receive every assembly.
  def files = [assembly_files].flatten().collect { fasta -> '"' + fasta + '"' }.join(' ')
  """
  set -euo pipefail
  mkdir -p quast_out
  quast.py \
    ${files} \
    -o quast_out \
    --threads ${task.cpus} \
    --labels ${labels} \
    --large \
    --k-mer-stats \
    ${params.quast_args ?: ''}
  """
}

process QUAST_AFTER_COMBINE_REF {
  tag { "${genome_name}:quast_after" }
  publishDir path: { "${params.outdir}/quast_after_masking/${genome_name}" }, mode: 'copy', overwrite: true, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.quast_cpus ?: 16) as int, task.attempt) }
  memory { scaleMem(params.quast_mem ?: '64 GB', task.attempt) }
  time   { scaleTime(params.quast_time ?: '24h', task.attempt) }

  conda "${params.conda_env_root}/quast-5.3.0"
  container "${params.container_quast ?: 'docker://quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2'}"

  input:
  tuple val(genome_name), val(assembler_names), path(assembly_files, stageAs: 'assembly??.fasta'), path(quast_ref)

  output:
  tuple val(genome_name), path('quast_out'), emit: outdir

  script:
  def labels = assembler_names.collect { name -> "${genome_name}__after_masking__${name}" }.join(",")
  // Declare FASTAs as path inputs so containers/scratch receive every assembly.
  def files = [assembly_files].flatten().collect { fasta -> '"' + fasta + '"' }.join(' ')
  """
  set -euo pipefail
  mkdir -p quast_out
  quast.py \
    ${files} \
    -o quast_out \
    --threads ${task.cpus} \
    --labels ${labels} \
    --large \
    --k-mer-stats \
    ${params.quast_args ?: ''} \
    -r "${quast_ref}"
  """
}

process RECORD_PARAMS {
  tag 'record_params'
  publishDir path: { "${params.outdir}/pipeline_info" }, mode: 'copy', overwrite: true, failOnError: false

  cpus   { scaleCpus((params.record_params_cpus ?: 1) as int, task.attempt) }
  memory { scaleMem(params.record_params_mem ?: '1 GB', task.attempt) }
  time   { scaleTime(params.record_params_time ?: '1h', task.attempt) }

  input:
  path samplesheet
  val params_json
  val versions_json

  output:
  path 'run_parameters.json', emit: params_file
  path 'samplesheet.used.csv', emit: samplesheet_used
  path 'software_versions.json', emit: versions_json_file
  path 'software_versions.txt',  emit: versions_txt_file
  path 'software_versions.tsv',  emit: versions_tsv_file
  path 'software_versions.yml',   emit: versions_yml_file
  path 'guda_mqc_versions.yml', emit: mqc_versions_yml_file

  script:
  """
  set -euo pipefail
  cat > run_parameters.json <<'JSON'
${params_json}
JSON
  cat > software_versions.json <<'JSON'
${versions_json}
JSON
  # Also write a readable text summary + TSV/YAML tables
  python3 - <<'PY'
import json

with open('software_versions.json') as f:
    v = json.load(f)

def g(obj, *keys, default=''):
    for k in keys:
        if not isinstance(obj, dict) or k not in obj:
            return default
        obj = obj[k]
    return obj

lines = []
lines.append(f"Nextflow version: {g(v,'nextflow_version')}")
lines.append(f"Pipeline revision: {g(v,'pipeline_revision')}")
lines.append(f"Run name: {g(v,'run_name')}")
lines.append(f"Session ID: {g(v,'session_id')}")
lines.append(f"Profile: {g(v,'profile')}")
lines.append('')
lines.append('Containers:')
containers = g(v,'containers', default={})
if isinstance(containers, dict):
    for k in sorted(containers.keys()):
        lines.append(f"  {k}: {containers[k]}")

with open('software_versions.txt','w') as out:
    out.write('\\n'.join(lines) + '\\n')

# Extract tool versions from container tags when possible (best-effort).
def extract_version(container_uri: str) -> str:
    if not container_uri:
        return ''
    s = container_uri.split('://', 1)[-1]
    # Take tag after last ':' (e.g. flye:2.9.6--py310...)
    tag = s.rsplit(':', 1)[-1] if ':' in s else ''
    tag = tag.split('@', 1)[0]
    # Version is usually before '--' in biocontainers tags
    ver = tag.split('--', 1)[0]
    return ver

rows = []
# Add Nextflow as a row too
nf = g(v,'nextflow_version')
if isinstance(nf, dict):
    nf_ver = '.'.join([str(nf.get('major','')), str(nf.get('minor','')), str(nf.get('patch',''))]).strip('.')
else:
    nf_ver = str(nf)
rows.append(('nextflow', nf_ver, ''))

if isinstance(containers, dict):
    for tool, uri in sorted(containers.items()):
        rows.append((tool, extract_version(str(uri)), str(uri)))

# Write TSV
with open('software_versions.tsv','w') as out:
    out.write('tool\\tversion\\tcontainer\\n')
    for tool, ver, uri in rows:
        out.write(f"{tool}\\t{ver}\\t{uri}\\n")

# Write YAML with a top-level key for archival / easy inspection
with open('software_versions.yml','w') as out:
    out.write('software_versions:\\n')
    for tool, ver, _ in rows:
        if ver:
            out.write(f"  {tool}: '{ver}'\\n")
        else:
            out.write(f"  {tool}: ''\\n")

# Standalone MultiQC version files must be named *_mqc_versions.(yml|yaml)
# and should not have the top-level software_versions key.
with open('guda_mqc_versions.yml','w') as out:
    for tool, ver, _ in rows:
        if ver:
            out.write(f"{tool}: '{ver}'\\n")
        else:
            out.write(f"{tool}: ''\\n")

PY
  cp "${samplesheet}" samplesheet.used.csv
  """
}

process MULTIQC {
  tag 'multiqc'
  publishDir path: { "${params.outdir}/MultiQC" }, mode: 'copy', overwrite: false, failOnError: false

  errorStrategy { task.attempt < 3 ? 'retry' : 'terminate' }
  maxRetries 2

  cpus   { scaleCpus((params.multiqc_cpus ?: 8) as int, task.attempt) }
  memory { scaleMem(params.multiqc_mem ?: '32 GB', task.attempt) }
  time   { scaleTime(params.multiqc_time ?: '16h', task.attempt) }

  conda "${params.conda_env_root}/multiqc-1.35-pyhdfd78af_2"
  container "${params.container_multiqc ?: null}"

  input:
  val gate
  path outdir_path

  output:
  path 'multiqc_out', emit: outdir

  script:
  """
  set -euo pipefail
  mkdir -p multiqc_out
  # Use a pipeline-specific MultiQC config to keep the report sections in pipeline execution order.
  multiqc ${params.multiqc_args ?: ''} -o multiqc_out -c "${projectDir}/multiqc_config.yml" "${outdir_path}"

  # Copy run metadata into the MultiQC folder for a single place to grab everything.
  mkdir -p multiqc_out/GUDA_run_info
  cp -f "${outdir_path}/pipeline_info/run_parameters.json"  multiqc_out/GUDA_run_info/ 2>/dev/null || true
  cp -f "${outdir_path}/pipeline_info/samplesheet.used.csv" multiqc_out/GUDA_run_info/ 2>/dev/null || true
  cp -f "${outdir_path}/pipeline_info/software_versions.json" multiqc_out/GUDA_run_info/ 2>/dev/null || true
  cp -f "${outdir_path}/pipeline_info/software_versions.txt"  multiqc_out/GUDA_run_info/ 2>/dev/null || true
  cp -f "${outdir_path}/pipeline_info/software_versions.tsv"  multiqc_out/GUDA_run_info/ 2>/dev/null || true
  cp -f "${outdir_path}/pipeline_info/software_versions.yml"  multiqc_out/GUDA_run_info/ 2>/dev/null || true
  cp -f "${outdir_path}/pipeline_info/guda_mqc_versions.yml" multiqc_out/GUDA_run_info/ 2>/dev/null || true
  """
}

//////////////////////////////
// Workflow
//////////////////////////////

workflow {

  workflow.onComplete = {
    try {
      def out1 = new java.io.File(params.outdir.toString())
      def infoDir1 = new java.io.File(out1, 'pipeline_info')
      infoDir1.mkdirs()

      def traceFile = new java.io.File(infoDir1, 'trace.txt')
      def summaryTsv = new java.io.File(infoDir1, 'process_time_summary.tsv')
      if( traceFile.exists() ) {
        def header
        def rows = []
        traceFile.eachLine { line, idx ->
          if( idx == 1 ) { header = line.split('\t') as List; return }
          if( idx <= 1 ) return
          def parts = line.split('\t', -1)
          if( header && parts.size() == header.size() ) {
            def m = [:]
            header.eachWithIndex { h,i -> m[h] = parts[i] }
            rows << m
          }
        }
        def byProc = rows.groupBy{ row -> row.name }
        summaryTsv.text = "process\tcount\tsucceeded\tfailed\ttotal_realtime_ms\n"
        byProc.each { k, vals ->
          def total = 0L
          def ok = 0
          def fail = 0
          vals.each { v ->
            def rt = (v.realtime ?: '0ms').toString()
            total += (rt && rt != '-') ? nextflow.util.Duration.of(rt).toMillis() : 0L
            if( (v.status ?: '').toString() in ['COMPLETED', 'CACHED'] ) ok += 1
            else fail += 1
          }
          summaryTsv << "${k}\t${vals.size()}\t${ok}\t${fail}\t${total}\n"
        }
      }

      def nxfLog = new java.io.File(workflow.launchDir as String, '.nextflow.log')
      def dlTsv  = new java.io.File(infoDir1, 'download_events.tsv')
      dlTsv.text = "timestamp\ttype\tdetail\n"
      if( nxfLog.exists() ) {
        nxfLog.eachLine { ln ->
          if( ln.contains('CondaCache - Creating env using conda:') ) {
            dlTsv << "${ln.substring(0, Math.min(24, ln.size())).trim()}\tconda_env_create\t${ln.trim()}\n"
          }
          if( ln.contains('apptainer pull') || ln.contains('singularity pull') ) {
            dlTsv << "${ln.substring(0, Math.min(24, ln.size())).trim()}\tcontainer_pull\t${ln.trim()}\n"
          }
        }
      }

      def summaryTxt = new java.io.File(infoDir1, 'pipeline_info_summary.txt')
      summaryTxt.text = """GUDA pipeline info\n\nRun name   : ${workflow.runName}\nSession ID : ${workflow.sessionId}\nProfiles   : ${workflow.profile}\nOutdir     : ${params.outdir}\nWorkdir    : ${workflow.workDir}\n\nFiles:\n  - trace.txt (per-task resources + timing)\n  - timeline.html (workflow timeline)\n  - report.html (resource report)\n  - process_time_summary.tsv (aggregated realtime per process)\n  - download_events.tsv (conda/container download events parsed from .nextflow.log)\n"""
    }
    catch(Exception e) {
      log.warn "pipeline_info generation failed: ${e.message}"
    }
  }

  // Best-effort cleanup: when the workflow errors out (including submission errors), cancel any SLURM jobs
  // from this run_id that might still be pending/running.
  // NOTE: If the Nextflow *driver* is killed with SIGKILL, no cleanup hook can run.
  // In that case, manually cancel jobs using the job-name prefix (see nextflow.config: process.clusterOptions).
  workflow.onError = {
    if( !(enabled(params.slurm_cancel_on_exit)) ) return
    try {
      // Nextflow submits every task with `#SBATCH -D <task work dir>`, so this run's
      // child jobs are exactly the ones whose working directory sits under workDir.
      // That identifies them without needing --run_id or the `slurm` profile's job
      // naming, and it never matches another run or the driver job itself.
      def wd = workflow.workDir?.toString()
      if( !wd ) return
      def user = System.getenv('USER') ?: ''
      if( !user ) return
      def self = System.getenv('SLURM_JOB_ID') ?: '0'
      def cmd = "squeue -h -u ${user} -o '%i %Z' | awk -v d='${wd}/' -v self='${self}' '(\$1 != self) && (index(\$2, d) == 1) {print \$1}' | xargs -r scancel"
      log.warn "GUDA: cancelling SLURM jobs under workDir '${wd}'"
      def p = ['/bin/bash','-lc', cmd].execute()
      p.waitFor()
    }
    catch(Exception e) {
      log.warn "GUDA: SLURM cleanup failed: ${e.message}"
    }
  }


  def selectedProfiles = ((workflow.profile ?: '') as String)
    .split(',')
    .collect { name -> name.trim() }
    .findAll { value -> value }

  def runtimeProfiles = selectedProfiles.findAll { name -> name in ['apptainer', 'conda', 'docker'] }
  if( runtimeProfiles.isEmpty() ) {
    log.warn "No runtime profile was selected. Please provide one of: -profile apptainer, -profile conda, or -profile docker (combine with slurm if needed)."
  }
  if( selectedProfiles.contains('apptainer') ) {
    requireLocalCommand('apptainer', "Apptainer profile requested, but 'apptainer' was not found on this system. Please rerun with one of: -profile slurm,apptainer | -profile slurm,conda | -profile slurm,docker")
  }

  if( useSlurmAllocationResources() && selectedProfiles.contains('slurm') ) {
    def allocCpus = slurmAllocationCpus()
    def allocMem = slurmAllocationMem()
    if( allocCpus || allocMem ) {
      log.info "Using SLURM allocation for process resources: cpus=${allocCpus ?: 'configured defaults'}, memory=${allocMem ?: 'configured defaults'}"
      log.info "Running process tasks inside the current SLURM allocation; no nested sbatch jobs will be submitted."
    }
    else {
      log.warn "No SLURM allocation CPU/RAM environment variables were detected; using configured process resource defaults."
    }
  }

  // CLI booleans arrive as strings with the strict parser. Convert before branching.
  def flags = [
    assembly_only: enabled(params.assembly_only),
    skip_raveen: enabled(params.skip_raveen),
    skip_raven: enabled(params.skip_raven),
    skip_flye: enabled(params.skip_flye),
    skip_shasta: enabled(params.skip_shasta),
    skip_nextdenovo: enabled(params.skip_nextdenovo),
    skip_wtdbg2: enabled(params.skip_wtdbg2),
    skip_spades: enabled(params.skip_spades),
    skip_abyss: enabled(params.skip_abyss),
    skip_soapdenovo2: enabled(params.skip_soapdenovo2),
    skip_masurca: enabled(params.skip_masurca),
    skip_velvet: enabled(params.skip_velvet),
    skip_busco: enabled(params.skip_busco),
    skip_augustus: enabled(params.skip_augustus),
    run_repeats: enabled(params.run_repeats),
    skip_repeatmodeler: enabled(params.skip_repeatmodeler),
    skip_repeatmasker: enabled(params.skip_repeatmasker),
    skip_multiqc: enabled(params.skip_multiqc),
    skip_qc: enabled(params.skip_qc),
    skip_trimming: enabled(params.skip_trimming)
  ]


  // Alias flag support
  if( flags.skip_raveen && !flags.skip_raven ) {
    flags.skip_raven = true
  }

  if( !params.samplesheet ) {
    die("ERROR: --samplesheet is required (CSV with columns: genome_name,read_type,fastq_1,fastq_2,genome_size)")
  }

  // Convenience switch: assembly + QUAST only
  if( flags.assembly_only ) {
    flags.skip_busco = true
    flags.skip_augustus = true
    flags.run_repeats = false
    flags.skip_repeatmodeler = true
    flags.skip_repeatmasker = true
    flags.skip_multiqc = true
    flags.skip_qc = true
    flags.skip_trimming = true
  }

  // Create pipeline_info early
  def out0 = new java.io.File(params.outdir.toString())
  def infoDir0 = new java.io.File(out0, 'pipeline_info')
  infoDir0.mkdirs()
  new java.io.File(infoDir0, 'session_id.txt').text = "${workflow.sessionId}\n"
  new java.io.File(infoDir0, 'run_name.txt').text   = "${workflow.runName}\n"
  new java.io.File(infoDir0, 'command_line.txt').text = "${workflow.commandLine}\n"
  new java.io.File(infoDir0, 'profiles.txt').text     = "${workflow.profile}\n"
  new java.io.File(infoDir0, 'config_files.txt').text = (workflow.configFiles ?: []).join('\n') + '\n'

  log.info ""
  log.info "GUDA run summary"
  log.info "  Run name      : ${workflow.runName}"
  log.info "  Session ID    : ${workflow.sessionId}"
  log.info "  Profile(s)    : ${workflow.profile}"
  log.info "  Work dir      : ${workflow.workDir}"
  log.info "  Out dir       : ${params.outdir}"
  log.info "  Samplesheet   : ${params.samplesheet}"
  log.info "  Assembly only : ${flags.assembly_only ? 'YES' : 'NO'}"
  log.info "  QC            : ${flags.skip_qc ? 'SKIPPED' : 'ON'}"
  log.info "  Trimming      : ${flags.skip_trimming ? 'SKIPPED' : 'ON'}"
  log.info "  BUSCO lineage : ${flags.skip_busco ? 'SKIPPED' : params.busco_lineage}"
  log.info "  Augustus      : ${flags.skip_augustus ? 'SKIPPED' : params.augustus_species}"
  log.info "  Repeats       : ${flags.run_repeats ? 'ON' : 'OFF'} (skip_repeatmodeler=${flags.skip_repeatmodeler}, skip_repeatmasker=${flags.skip_repeatmasker})"
  log.info "  MultiQC       : ${flags.skip_multiqc ? 'SKIPPED' : 'ON'}"
  log.info ""

  def ss_file = file(params.samplesheet, checkIfExists: true)

  // Precompute per-genome row counts and read_type
  def genome_expected = [:].withDefault { 0 }
  def genome_read_type = [:]
  try {
    def lines = ss_file.text.readLines().findAll { line -> line && line.trim() && !line.trim().startsWith('#') }
    if( lines.size() >= 2 ) {
      def header = lines[0].split(',').collect { name -> name.trim() }
      def idxG  = header.findIndexOf{ name -> name=='genome_name' }
      def idxRT = header.findIndexOf{ name -> name=='read_type' }
      if( idxG >= 0 && idxRT >= 0 ) {
        lines.drop(1).each { ln ->
          def cols = ln.split(',', -1)
          if( cols.size() > Math.max(idxG, idxRT) ) {
            def g = (cols[idxG] ?: '').trim()
            def rt = (cols[idxRT] ?: '').trim().toLowerCase()
            if( g ) {
              genome_expected[g] = (genome_expected[g] ?: 0) + 1
              def prev = genome_read_type[g]
              if( prev && prev != rt ) {
                die("ERROR: genome '${g}' has mixed read_type values in samplesheet: ${prev} vs ${rt}")
              }
              genome_read_type[g] = rt
            }
          }
        }
      }
    }
  } catch (Exception e) {
    log.warn "Could not precompute per-genome counts/read_type from samplesheet; reason: ${e.message}"
  }

  // RepeatClassifier needs FamDB even when downstream repeat masking is skipped.
  def do_repeats = (flags.run_repeats)
  def do_repeatmodeler = do_repeats && !(flags.skip_repeatmodeler)
  def do_masking = do_repeats && !(flags.skip_repeatmasker)
  if( do_masking && !do_repeatmodeler ) {
    error "RepeatMasker requires RepeatModeler output. Please set --skip_repeatmodeler false (or disable masking with --skip_repeatmasker true)."
  }

  def dfam_parts_list = (params.dfam_parts ?: '0').toString().split(/[, \t]+/).findAll{ value -> value }.unique().sort()
  def dfam_parts_clean = dfam_parts_list.join(',')
  if( do_repeatmodeler ) {
    if( params.dfam_release != 'Dfam_4.0' || params.dfam_prefix != 'dfam40' ) {
      error "RepeatModeler 2.0.9 classification requires --dfam_release Dfam_4.0 --dfam_prefix dfam40. Remove old Dfam_3.9 / dfam39_full overrides from your config or Slurm environment."
    }
    if( dfam_parts_clean != '0' ) {
      error "Invalid --dfam_parts '${params.dfam_parts}'. Use --dfam_parts 0 for the Dfam 4.0 root plus curated consensus data; remove old partition lists such as 0,1 or 0,2 from your config or Slurm environment."
    }
  }
  log.info "DFAM parts requested: ${dfam_parts_clean}"

  // Check repeat configuration before submitting any input-check or analysis task.
  // Validate inputs and write checked samplesheet
  def checked = CHECK_INPUTS(ss_file)
  def checked_samplesheet_ch = checked.checked_samplesheet

  def dfam_setup
  if( do_repeatmodeler ) {
    def famdb_data = []
    if( params.famdb_data_dir ) {
      famdb_data = file(params.famdb_data_dir, checkIfExists: true)
      if( !(famdb_data instanceof java.nio.file.Path) || !famdb_data.isDirectory() ) {
        error "--famdb_data_dir must identify one existing directory containing FamDB H5 data files."
      }
    }
    dfam_setup = DFAM_SETUP(
      params.dfam_release, params.dfam_prefix, dfam_parts_clean, famdb_data,
      file("${projectDir}/bin/guda_prepare_famdb.py", checkIfExists: true)
    )
  }

  // Parse checked samplesheet
  def samples_all_ch = checked_samplesheet_ch
    .splitCsv(header:true)
    .map { row ->
      def g  = row.genome_name?.toString()
      def rt = row.read_type?.toString()?.toLowerCase()
      def f1 = row.fastq_1?.toString()
      def f2 = row.fastq_2?.toString()
      def gs = row.genome_size?.toString()
      if( !g ) error "Missing genome_name in samplesheet row: ${row}"
      if( !rt ) error "Missing read_type in samplesheet row: ${row}"
      if( !f1 ) error "Missing fastq_1 in samplesheet row: ${row}"
      if( !gs ) error "Missing genome_size in samplesheet row: ${row}"
      def fq1 = file(f1, checkIfExists:true)
      def fq2 = (f2 && f2.trim()) ? file(f2, checkIfExists:true) : null
      tuple(g, rt, fq1, fq2, gs)
    }

  def samples_long_ch  = samples_all_ch.filter{ _g,rt,_f1,_f2,_gs -> rt == 'long' }.map{ g,_rt,f1,_f2,gs -> tuple(g, f1, gs) }
  def samples_short_ch = samples_all_ch.filter{ _g,rt,_f1,_f2,_gs -> rt == 'short' }.map{ g,_rt,f1,f2,gs -> tuple(g, (f2 ? [f1, f2] : [f1]), gs) }

  // Determine enabled assemblers per read type
  def long_enabled = []
  if( !flags.skip_flye )       long_enabled << 'flye'
  if( !flags.skip_raven )      long_enabled << 'raven'
  if( !flags.skip_shasta )     long_enabled << 'shasta'
  if( !flags.skip_nextdenovo ) long_enabled << 'nextdenovo'
  if( !flags.skip_wtdbg2 )     long_enabled << 'wtdbg2'

  def short_enabled = []
  if( !flags.skip_spades )      short_enabled << 'spades'
  if( !flags.skip_abyss )       short_enabled << 'abyss'
  if( !flags.skip_soapdenovo2 ) short_enabled << 'soapdenovo2'
  if( !flags.skip_masurca )     short_enabled << 'masurca'
  if( !flags.skip_velvet )      short_enabled << 'velvet'

  def has_long  = genome_read_type.values().any{ read_type -> read_type == 'long' }
  def has_short = genome_read_type.values().any{ read_type -> read_type == 'short' }

  if( has_long && long_enabled.size() == 0 ) {
    die('ERROR: All long-read assemblers are skipped, but the samplesheet contains read_type=long samples.')
  }
  if( has_short && short_enabled.size() == 0 ) {
    die('ERROR: All short-read assemblers are skipped, but the samplesheet contains read_type=short samples.')
  }

  def asm_expected = [:].withDefault{ 0 }
  genome_read_type.each { g, rt ->
    asm_expected[g] = (rt == 'long') ? long_enabled.size() : short_enabled.size()
  }

  // ------------------------
  // QC / trimming
  // ------------------------
  def qc_before_long_done_ch = channel.value(true)
  def trimming_long_done_ch  = channel.value(true)
  def qc_after_long_done_ch  = channel.value(true)

  def qc_before_short_done_ch = channel.value(true)
  def trimming_short_done_ch  = channel.value(true)
  def qc_after_short_done_ch  = channel.value(true)

  // LONG READS: each process is invoked once, regardless of the skip flags.
  def reads_for_assembly_long_ch = channel.empty()
  if( has_long ) {
    reads_for_assembly_long_ch = samples_long_ch
    if( !flags.skip_qc ) {
      def qc_before_long = NANOPLOT_QC(
        reads_for_assembly_long_ch.map { g,fq,gs -> tuple('before_trimming', g, fq, gs) }
      )
      qc_before_long_done_ch = qc_before_long.outdir.collect()
      reads_for_assembly_long_ch = qc_before_long.passthrough.map { _stage,g,fq,gs -> tuple(g,fq,gs) }
    }
    if( !flags.skip_trimming ) {
      def trimmed_long = CHOPPER_TRIM(reads_for_assembly_long_ch)
      trimming_long_done_ch = trimmed_long.trimmed.collect()
      reads_for_assembly_long_ch = trimmed_long.trimmed
      if( !flags.skip_qc ) {
        def qc_after_long = NANOPLOT_QC_after_trimming(
          reads_for_assembly_long_ch.map { g,fq,gs -> tuple('after_trimming', g, fq, gs) }
        )
        qc_after_long_done_ch = qc_after_long.outdir.collect()
        reads_for_assembly_long_ch = qc_after_long.passthrough.map { _stage,g,fq,gs -> tuple(g,fq,gs) }
      }
    }
  }

  // SHORT READS: the same single-call pattern supports every QC/trimming combination.
  def reads_for_assembly_short_ch = channel.empty()
  if( has_short ) {
    reads_for_assembly_short_ch = samples_short_ch
    if( !flags.skip_qc ) {
      def qc_before_short = FASTQC_QC(
        reads_for_assembly_short_ch.map { g,reads,gs -> tuple('before_trimming', g, reads, gs) }
      )
      qc_before_short_done_ch = qc_before_short.outdir.collect()
      reads_for_assembly_short_ch = qc_before_short.passthrough.map { _stage,g,reads,gs -> tuple(g,reads,gs) }
    }
    if( !flags.skip_trimming ) {
      def trimmed_short = FASTP_TRIM(reads_for_assembly_short_ch)
      trimming_short_done_ch = trimmed_short.trimmed.collect()
      reads_for_assembly_short_ch = trimmed_short.trimmed.map { g,r,gs -> tuple(g, (r instanceof List) ? r : [r], gs) }
      if( !flags.skip_qc ) {
        def qc_after_short = FASTQC_QC_AFTER(
          reads_for_assembly_short_ch.map { g,reads,gs -> tuple('after_trimming', g, reads, gs) }
        )
        qc_after_short_done_ch = qc_after_short.outdir.collect()
      }
    }
  }

  def qc_before_done_ch = qc_before_long_done_ch.combine(qc_before_short_done_ch).map{ true }

  def trimming_done_ch  = trimming_long_done_ch.combine(trimming_short_done_ch).map{ true }
  def qc_after_done_ch  = qc_after_long_done_ch.combine(qc_after_short_done_ch).map{ true }

  // ------------------------
  // Prepare reads per genome
  // ------------------------

  // LONG: group reads and create reads_list/fofn
  def asm_long_ch = channel.empty()
  if( has_long ) {
    def genomes_long_ch = reads_for_assembly_long_ch
      .map { g, fq, gs ->
        def n = Math.max(1, (genome_expected[g] ?: 0) as int)
        tuple( groupKey(g, n), fq, gs )
      }
      .groupTuple()
      .map { gk, fq_list, gs_list ->
        def g = (gk instanceof CharSequence) ? gk.toString() : (gk?.hasProperty('key') ? gk.key : gk)
        def u = gs_list.findAll{ value -> value }.unique()
        if( u.size() != 1 ) error "genome_size must be identical for genome_name='${g}'. Found: ${u}"
        tuple(g, fq_list, u[0])
      }
  // Note: For containerized runs (apptainer/docker), long-read assemblers must receive the reads as declared
  // `path` inputs so Nextflow can stage/mount them. Therefore, we feed each assembler the read files directly
  // (instead of only a list of absolute host paths).

  if( !flags.skip_flye ) {
    def flye_in = genomes_long_ch.map { g, fqs, gs -> tuple(g, fqs, gs) }
    asm_long_ch = asm_long_ch.mix( FLYE(flye_in).assembly )
  }
  if( !flags.skip_raven ) {
    def raven_in = genomes_long_ch.map { g, fqs, _gs -> tuple(g, fqs) }
    asm_long_ch = asm_long_ch.mix( RAVEN(raven_in).assembly )
  }
  if( !flags.skip_shasta ) {
    def shasta_in = genomes_long_ch.map { g, fqs, _gs -> tuple(g, fqs) }
    asm_long_ch = asm_long_ch.mix( SHASTA(shasta_in).assembly )
  }
  if( !flags.skip_nextdenovo ) {
    def nd_in = genomes_long_ch.map { g, fqs, gs -> tuple(g, fqs, gs) }
    asm_long_ch = asm_long_ch.mix( NEXTDENOVO(nd_in).assembly )
  }
  if( !flags.skip_wtdbg2 ) {
    def wtdbg2_in = genomes_long_ch.map { g, fqs, gs -> tuple(g, fqs, gs) }
    asm_long_ch = asm_long_ch.mix( WTDBG2(wtdbg2_in).assembly )
  }
}

// SHORT: group lanes, merge, then assemble
  def asm_short_ch = channel.empty()
  if( has_short ) {
    def genomes_short_ch = reads_for_assembly_short_ch
      .map { g, reads, gs ->
        def rr = (reads instanceof List) ? reads : [reads]
        def n = Math.max(1, (genome_expected[g] ?: 0) as int)
        tuple( groupKey(g, n), rr, gs )
      }
      .groupTuple()
      .map { gk, reads_lists, gs_list ->
        def g = (gk instanceof CharSequence) ? gk.toString() : (gk?.hasProperty('key') ? gk.key : gk)
        def u = gs_list.findAll{ value -> value }.unique()
        if( u.size() != 1 ) error "genome_size must be identical for genome_name='${g}'. Found: ${u}"

        def r1s = []
        def r2s = []
        (reads_lists as List).each { rl ->
          def lst = (rl as List)
          if( lst.size() >= 1 ) r1s << lst[0]
          if( lst.size() >= 2 ) r2s << lst[1]
        }
        tuple(g, r1s, r2s, u[0])
      }

    def merged = MERGE_SHORT_READS( genomes_short_ch.map { g, r1s, r2s, gs -> tuple(g, r1s, r2s, gs) } )

    def merged_reads_ch = merged.merged.map { g, merged_files, gs ->
      def files = (merged_files instanceof List) ? merged_files : [merged_files]
      tuple(g, files, gs)
    }

    def paired_ch = merged_reads_ch.filter{ _g, files, _gs -> (files instanceof List) && files.size() == 2 }

    if( !flags.skip_spades ) {
      asm_short_ch = asm_short_ch.mix( SPADES(merged_reads_ch).assembly )
    }

    if( !flags.skip_soapdenovo2 ) {
      asm_short_ch = asm_short_ch.mix( SOAPDENOVO2(merged_reads_ch).assembly )
    }

    if( !flags.skip_abyss ) {
      asm_short_ch = asm_short_ch.mix( ABYSS(merged_reads_ch).assembly )
    }

    if( !flags.skip_masurca ) {
      asm_short_ch = asm_short_ch.mix( MASURCA(paired_ch).assembly )
    }

    if( !flags.skip_velvet ) {
      asm_short_ch = asm_short_ch.mix( VELVET(merged_reads_ch).assembly )
    }
  }

  def asm_ch = asm_long_ch.mix(asm_short_ch)

  def assembly_stats = ASSEMBLY_STATS(asm_ch)
  def assembly_stats_done_ch = assembly_stats.summary.collect()


  // ------------------------
  // QUAST grouping by genome (dynamic expected assembly count)
  // ------------------------

  def asm_pairs_ch = asm_ch.map { g, a, fa ->
    def n = Math.max(1, (asm_expected[g] ?: 1) as int)
    tuple( groupKey(g, n), tuple(a, fa) )
  }

  def asm_list_ch = asm_pairs_ch.groupTuple()
    .map { gk, pairs ->
      def g = (gk instanceof CharSequence) ? gk.toString() : (gk?.hasProperty('key') ? gk.key : gk)
      if( pairs.size() == 0 ) error "No assemblies produced for genome '${g}'"
      def sorted = pairs.sort { pair -> pair[0] as String }
      tuple(g, sorted)
    }

  def quast_before
  if( params.quast_reference ) {
    def ref = file(params.quast_reference, checkIfExists: true)
    def q_in = asm_list_ch.map { g, pairs -> tuple(g, pairs.collect { pair -> pair[0] }, pairs.collect { pair -> pair[1] }, ref) }
    quast_before = QUAST_BEFORE_COMBINE_REF(q_in)
  } else {
    def q_in = asm_list_ch.map { g, pairs -> tuple(g, pairs.collect { pair -> pair[0] }, pairs.collect { pair -> pair[1] }) }
    quast_before = QUAST_BEFORE_COMBINE_NOREF(q_in)
  }

  // RepeatModeler2 (per assembly; optional)
  def repeatmodeler_done_ch = channel.value(true)
  def rm = null
  if( do_repeatmodeler ) {
    rm = REPEATMODELER2(
      asm_ch, dfam_setup.libdir, dfam_setup.done,
      file("${projectDir}/bin/guda_repeatmodeler.py", checkIfExists: true)
    )
    repeatmodeler_done_ch = rm.outdir.collect()
  }

  // RepeatMasker softmask (per assembly; optional)
  def masked_asm_ch = channel.empty()
  def repeatmasker_done_ch = channel.value(true)
  if( do_masking ) {
    if( rm == null ) {
      error "Internal error: RepeatModeler channel missing while masking is enabled."
    }

    def asm_keyed = asm_ch.map { g, a, fa -> tuple("${g}__${a}", g, a, fa) }
    def lib_keyed = rm.library.map { g, a, lib -> tuple("${g}__${a}", lib) }
    def mask_in   = asm_keyed.join(lib_keyed).map { _key, g, a, fa, lib -> tuple(g, a, fa, lib) }

    def rmask = REPEATMASKER_SOFTMASK(
      mask_in,
      params.repeatmasker_species,
      params.repeatmasker_engine,
      params.repeatmasker_use_uncurated,
      dfam_setup.libdir,
      dfam_setup.done
    )
    masked_asm_ch = rmask.masked
    repeatmasker_done_ch = rmask.outdir.collect()
  }

  // QUAST after repeat masking
  def quast_after_done_ch = channel.value(true)
  if( do_masking ) {
    def masked_pairs_ch = masked_asm_ch.map { g, a, fa ->
      def n = Math.max(1, (asm_expected[g] ?: 1) as int)
      tuple( groupKey(g, n), tuple(a, fa) )
    }
    def masked_list_ch = masked_pairs_ch.groupTuple()
      .map { gk, pairs ->
        def g = (gk instanceof CharSequence) ? gk.toString() : (gk?.hasProperty('key') ? gk.key : gk)
        tuple(g, pairs.sort { pair -> pair[0] as String })
      }

    def quast_after
    if( params.quast_reference ) {
      def ref2 = file(params.quast_reference, checkIfExists: true)
      def q2_in = masked_list_ch.map { g, pairs -> tuple(g, pairs.collect { pair -> pair[0] }, pairs.collect { pair -> pair[1] }, ref2) }
      quast_after = QUAST_AFTER_COMBINE_REF(q2_in)
    } else {
      def q2_in = masked_list_ch.map { g, pairs -> tuple(g, pairs.collect { pair -> pair[0] }, pairs.collect { pair -> pair[1] }) }
      quast_after = QUAST_AFTER_COMBINE_NOREF(q2_in)
    }
    quast_after_done_ch = quast_after.outdir.collect()
  }

  // BUSCO lineage prefetch (once per run)
  def busco_done_ch
  def busco_masked_done_ch = channel.value(true)
  if( flags.skip_busco ) {
    busco_done_ch = channel.value(true)
  } else {
    if( !params.busco_lineage ) error 'BUSCO enabled but --busco_lineage is empty'
    def prefetch = BUSCO_PREFETCH(params.busco_lineage)
    def busco = BUSCO_ASSEMBLY( asm_ch, params.busco_lineage, prefetch.cache_dir, prefetch.done )
    busco_done_ch = busco.outdir.collect()

    if( do_masking ) {
      def busco_m = BUSCO_ASSEMBLY_MASKED( masked_asm_ch, params.busco_lineage, prefetch.cache_dir, prefetch.done )
      busco_masked_done_ch = busco_m.outdir.collect()
    }
  }

  // Annotation (Augustus -> GFFread)
  def ann_before_done_ch = channel.value(true)
  def ann_after_done_ch  = channel.value(true)
  def gff_clean_before_done_ch = channel.value(true)
  def gff_clean_after_done_ch  = channel.value(true)

  if( !flags.skip_augustus ) {
    def aug_before = AUGUSTUS_PREDICT_STAGE( asm_ch.map { g, a, fa -> tuple('before_mask', g, a, fa) }, params.augustus_species )
    def gff_before = GFFREAD_EXTRACT_STAGE( aug_before.gff )
    ann_before_done_ch = gff_before.outdir.collect()
    gff_clean_before_done_ch = aug_before.gff_clean.collect()

    if( do_masking ) {
      def aug_after = AUGUSTUS_PREDICT_STAGE_after_masked( masked_asm_ch.map { g, a, fa -> tuple('after_mask', g, a, fa) }, params.augustus_species )
      def gff_after = GFFREAD_EXTRACT_STAGE_after_masked( aug_after.gff )
      ann_after_done_ch = gff_after.outdir.collect()
      gff_clean_after_done_ch = aug_after.gff_clean.collect()
    }
  }

  // Record parameters
  def params_json = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params + flags))
  def versions_map = [
    nextflow_version: workflow.nextflow.version,
    pipeline_revision: workflow.revision,
    run_name: workflow.runName,
    session_id: workflow.sessionId,
    profile: workflow.profile,
    containers: [
      flye: params.container_flye,
      shasta: params.container_shasta,
      nextdenovo: params.container_nextdenovo,
      wtdbg2: params.container_wtdbg2,
      raven: params.container_raven,
      busco: params.container_busco,
      augustus: params.container_augustus,
      gffread: params.container_gffread,
      nanoplot: params.container_nanoplot,
    //   porechop: params.container_porechop,
      fastqc: params.container_fastqc,
      fastp: params.container_fastp,
      chopper: params.container_chopper,
      spades: params.container_spades,
      soapdenovo2: params.container_soapdenovo2,
      abyss: params.container_abyss,
      masurca: params.container_masurca,
      velvet: params.container_velvet,
      quast: params.container_quast,
      multiqc: params.container_multiqc,
      repeatmodeler: params.container_repeatmodeler,
      repeatmasker: params.container_repeatmasker
    ]
  ]
  def versions_json = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(versions_map))
  def rec = RECORD_PARAMS(checked_samplesheet_ch, params_json, versions_json)

  // MultiQC must run last
  if( !flags.skip_multiqc ) {
    def gate = qc_before_done_ch
      .combine(trimming_done_ch)
      .combine(qc_after_done_ch)
      .combine(quast_before.outdir.collect())
      .combine(quast_after_done_ch)
      .combine(repeatmodeler_done_ch)
      .combine(repeatmasker_done_ch)
      .combine(busco_done_ch)
      .combine(busco_masked_done_ch)
      .combine(ann_before_done_ch)
      .combine(ann_after_done_ch)
      .combine(gff_clean_before_done_ch)
      .combine(gff_clean_after_done_ch)
      .combine(assembly_stats_done_ch)
      .combine(rec.params_file.collect())
      .combine(rec.samplesheet_used.collect())
      .combine(rec.versions_json_file.collect())
      .combine(rec.versions_txt_file.collect())
      .combine(rec.versions_tsv_file.collect())
      .combine(rec.versions_yml_file.collect())
      .map { true }

    MULTIQC(gate, file(params.outdir))
  }

  // Pipeline info at end (best-effort)
}
