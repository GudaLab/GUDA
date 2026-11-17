#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# guda_cancel_jobs.sh - cancel the SLURM jobs belonging to one GUDA run.
#
# Nextflow submits every task as its own SLURM job and writes
#   #SBATCH -D <task work dir>
# into each .command.run, so every child job of a run can be identified by its
# working directory being under that run's Nextflow work dir. That is exact:
# it never touches another run of yours, and never touches the driver job
# (whose working directory is the run dir, not the work dir).
#
# Usage:
#   guda_cancel_jobs.sh                         # work dir = ./work
#   guda_cancel_jobs.sh /path/to/work           # cancel that run's jobs
#   guda_cancel_jobs.sh /path/to/work --list    # show them, cancel nothing
#   guda_cancel_jobs.sh --all-nf                # every 'nf-*' job you own (blunt)
#
# Use this after `scancel -9` on the driver, or any time the driver died
# without cleaning up (a SIGKILL leaves no chance to run a trap).
# ---------------------------------------------------------------------------

set -uo pipefail

LIST_ONLY=0
ALL_NF=0
WORK_DIR=""

for arg in "$@"; do
  case "$arg" in
    --list|-n)  LIST_ONLY=1 ;;
    --all-nf)   ALL_NF=1 ;;
    -h|--help)  sed -n '2,22p' "$0"; exit 0 ;;
    *)          WORK_DIR="$arg" ;;
  esac
done

command -v squeue >/dev/null 2>&1 || { echo "ERROR: squeue not found - run this on the cluster." >&2; exit 127; }

ME="${USER:-$(id -un)}"
SELF="${SLURM_JOB_ID:-0}"

if [[ "$ALL_NF" -eq 1 ]]; then
  MATCH_DESC="all nf-* jobs owned by ${ME}"
  IDS="$(squeue -h -u "$ME" -o '%i %j' | awk -v self="$SELF" '$2 ~ /^nf-/ && $1 != self {print $1}')"
else
  [[ -n "$WORK_DIR" ]] || WORK_DIR="$PWD/work"
  RESOLVED="$(cd "$WORK_DIR" 2>/dev/null && pwd -P)" || RESOLVED=""
  [[ -n "$RESOLVED" ]] || RESOLVED="${WORK_DIR%/}"
  MATCH_DESC="jobs whose work dir is under ${RESOLVED}/"
  # %i = job id, %Z = the job's working directory
  IDS="$(squeue -h -u "$ME" -o '%i %Z' \
        | awk -v d1="${RESOLVED}/" -v d2="${WORK_DIR%/}/" -v self="$SELF" \
              '($1 != self) && (index($2, d1) == 1 || index($2, d2) == 1) {print $1}')"
fi

if [[ -z "${IDS//[[:space:]]/}" ]]; then
  echo "No matching SLURM jobs found (${MATCH_DESC})."
  exit 0
fi

COUNT="$(printf '%s\n' "$IDS" | grep -c . || true)"
echo "Found ${COUNT} job(s): ${MATCH_DESC}"
printf '%s\n' "$IDS" | tr '\n' ' '; echo

if [[ "$LIST_ONLY" -eq 1 ]]; then
  echo "(--list given, nothing cancelled)"
  exit 0
fi

printf '%s\n' "$IDS" | xargs -r scancel
echo "scancel issued for ${COUNT} job(s)."
