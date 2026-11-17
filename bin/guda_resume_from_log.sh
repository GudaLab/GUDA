#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  guda_resume_from_log.sh --log .nextflow.log [--run-root DIR] [--profile conda|apptainer|docker]

Reads a previous .nextflow.log and reports the resume state needed by GUDA:
session ID, Nextflow cache path, NXF_HOME, workflow work directory, and the
last failed task work directory when Nextflow reported one.

Options:
  --log PATH        Previous .nextflow.log to inspect
  --run-root DIR    Directory that contains .nextflow* cache directories
  --profile NAME    Runtime profile, used to prefer .nextflow_<profile>
  --emit-env        Print shell assignments for run_GUDA.slurm
  --advice          Print human-readable resume advice (default)
  -h, --help        Show this help
EOF
}

mode="advice"
log_file=".nextflow.log"
run_root=""
profile=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --log)
      [[ $# -ge 2 ]] || { echo "ERROR: --log requires a path" >&2; exit 2; }
      log_file="$2"
      shift 2
      ;;
    --log=*)
      log_file="${1#*=}"
      shift
      ;;
    --run-root)
      [[ $# -ge 2 ]] || { echo "ERROR: --run-root requires a directory" >&2; exit 2; }
      run_root="$2"
      shift 2
      ;;
    --run-root=*)
      run_root="${1#*=}"
      shift
      ;;
    --profile)
      [[ $# -ge 2 ]] || { echo "ERROR: --profile requires a name" >&2; exit 2; }
      profile="$2"
      shift 2
      ;;
    --profile=*)
      profile="${1#*=}"
      shift
      ;;
    --emit-env)
      mode="emit-env"
      shift
      ;;
    --advice)
      mode="advice"
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: unknown argument: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

abs_path() {
  local path="$1"
  local dir base
  if [[ "$path" == /* ]]; then
    printf '%s\n' "$path"
    return
  fi
  dir="$(dirname "$path")"
  base="$(basename "$path")"
  if [[ -d "$dir" ]]; then
    printf '%s/%s\n' "$(cd "$dir" && pwd -P)" "$base"
  else
    printf '%s/%s\n' "$PWD" "$path"
  fi
}

trim() {
  sed -E 's/^[[:space:]]+//; s/[[:space:]]+$//'
}

shell_assign() {
  local key="$1"
  local value="${2:-}"
  [[ -n "$value" ]] || return 0
  printf '%s=%q\n' "$key" "$value"
}

find_first_cache() {
  local root="$1"
  local found=""
  [[ -n "$root" && -d "$root" ]] || return 0

  if [[ -n "$profile" && -n "$session_id" ]]; then
    if [[ -e "$root/.nextflow_${profile}/cache/$session_id" ]]; then
      printf '%s\n' "$root/.nextflow_${profile}/cache/$session_id"
      return 0
    fi
  fi

  if [[ -n "$session_id" ]]; then
    found="$(find "$root" -maxdepth 3 -type d -path "*/cache/$session_id" -print -quit 2>/dev/null || true)"
    if [[ -n "$found" ]]; then
      printf '%s\n' "$found"
      return 0
    fi
  fi

  if [[ -n "$run_name" ]]; then
    found="$(find "$root" -maxdepth 3 -type d -path "*/cache/$run_name" -print -quit 2>/dev/null || true)"
    if [[ -n "$found" ]]; then
      printf '%s\n' "$found"
      return 0
    fi
  fi
}

[[ -f "$log_file" ]] || { echo "ERROR: .nextflow.log not found: $log_file" >&2; exit 1; }
log_file="$(abs_path "$log_file")"
log_dir="$(cd "$(dirname "$log_file")" && pwd -P)"
run_root="${run_root:-$log_dir}"
run_root="$(abs_path "$run_root")"

session_line="$(grep -E 'Session UUID' "$log_file" | tail -n 1 || true)"
session_id=""
if [[ -n "$session_line" ]]; then
  session_id="$(printf '%s\n' "$session_line" | sed -E 's/^.*Session UUID[[:space:]]*:?[[:space:]]*//; s/[[:space:]].*$//' | trim)"
fi

run_name_line="$(grep -E 'Run name' "$log_file" | tail -n 1 || true)"
run_name=""
if [[ -n "$run_name_line" ]]; then
  run_name="$(printf '%s\n' "$run_name_line" | sed -E 's/^.*Run name[[:space:]]*:?[[:space:]]*//; s/[[:space:]].*$//' | trim)"
fi

workdir_line="$(grep -Ei '(Work dir|work[- ]?dir)[[:space:]]*:[[:space:]]*\S' "$log_file" | tail -n 1 || true)"
workdir=""
if [[ -n "$workdir_line" ]]; then
  workdir="$(printf '%s\n' "$workdir_line" | sed -E 's/^.*[Ww]ork[- ]?[Dd]ir[[:space:]]*:[[:space:]]*//' | trim)"
fi

failed_workdir="$(awk '
  /^[[:space:]]*Work dir:[[:space:]]*$/ { want=1; next }
  want && /^[[:space:]]*\// {
    gsub(/^[[:space:]]+|[[:space:]]+$/, "")
    print
    want=0
    next
  }
  want && NF { want=0 }
' "$log_file" | tail -n 1 || true)"

cache_path="$(grep -Eo '/[^[:space:]]*\.nextflow[^[:space:]]*/cache/[^[:space:]]+' "$log_file" | sed -E 's/[][(){},";]+$//' | tail -n 1 || true)"
if [[ -z "$cache_path" ]]; then
  cache_path="$(find_first_cache "$run_root" || true)"
fi
if [[ -z "$cache_path" && "$run_root" != "$log_dir" ]]; then
  cache_path="$(find_first_cache "$log_dir" || true)"
fi

nxf_home=""
if [[ -n "$cache_path" ]]; then
  cache_parent="$(dirname "$cache_path")"
  if [[ "$(basename "$cache_parent")" == "cache" ]]; then
    nxf_home="$(dirname "$cache_parent")"
  fi
fi

resource_issue="false"
if grep -Eiq 'out[ -]?of[ -]?memory|OutOfMemory|Cannot allocate memory|exceed(ed)? memory|oom-kill|wall.?time|time limit|TIMEOUT|CPU count per node|Memory specification can not be satisfied|cpus? requested' "$log_file"; then
  resource_issue="true"
fi

if [[ "$mode" == "emit-env" ]]; then
  [[ -n "$session_id" ]] || { echo "ERROR: could not find Session UUID in $log_file" >&2; exit 1; }
  [[ -n "$workdir" ]] || { echo "ERROR: could not find workflow Work dir in $log_file" >&2; exit 1; }
  [[ -n "$nxf_home" ]] || { echo "ERROR: could not recover Nextflow cache/NXF_HOME from $log_file or $run_root" >&2; exit 1; }

  shell_assign GUDA_RESUME_SESSION "$session_id"
  shell_assign GUDA_RESUME_RUN_NAME "$run_name"
  shell_assign GUDA_RESUME_WORKDIR "$workdir"
  shell_assign GUDA_RESUME_FAILED_WORKDIR "$failed_workdir"
  shell_assign GUDA_RESUME_CACHE "$cache_path"
  shell_assign GUDA_RESUME_NXF_HOME "$nxf_home"
  shell_assign GUDA_RESUME_RESOURCE_ISSUE "$resource_issue"
  exit 0
fi

cat <<EOF
[GUDA] Resume state recovered from: $log_file
  Session ID       : ${session_id:-not found}
  Run name         : ${run_name:-not found}
  Cache path       : ${cache_path:-not found}
  NXF_HOME         : ${nxf_home:-not found}
  Workflow workdir : ${workdir:-not found}
  Failed task dir  : ${failed_workdir:-not found}
  Resource issue   : ${resource_issue}

To resume through the GUDA Slurm launcher, rerun your same sbatch command and add:
  GUDA_RESUME_LOG="$log_file"

Example:
  GUDA_RESUME_LOG="$log_file" sbatch run_GUDA.slurm ${profile:-conda} <pipeline_dir> <samplesheet.csv> <outdir>

Direct Nextflow equivalent:
  export NXF_HOME="${nxf_home:-/path/to/.nextflow}"
  nextflow run main.nf -profile slurm,${profile:-conda} --workdir "${workdir:-/path/to/work}" -resume "${session_id:-SESSION_ID}"

Nextflow resumes from cached completed tasks. The failed task directory is for inspecting
.command.log, .command.err, and .command.sh; the resumed run should be launched from the
pipeline/run directory with the same inputs and parameters.
EOF
