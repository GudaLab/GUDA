#!/usr/bin/env bash
set -euo pipefail
PROFILE="${1:?profile required}"
PIPELINE_DIR="${2:?pipeline dir required}"
RUN_ROOT="${3:-$PWD}"
CONDA_ENV_ROOT="${4:-${RUN_ROOT}/conda/tool_envs}"
FORCE="${FORCE_REBUILD_RUNTIME_ASSETS:-false}"
MANIFEST="${PIPELINE_DIR}/assets/conda_env_manifest.tsv"

log() { printf '[prepare_runtime_assets] %s\n' "$*" >&2; }

case "$PROFILE" in
  conda)
    mkdir -p "$CONDA_ENV_ROOT"
    if command -v micromamba >/dev/null 2>&1; then
      MODE='micromamba'
    elif command -v mamba >/dev/null 2>&1; then
      MODE='mamba'
    elif command -v conda >/dev/null 2>&1; then
      MODE='conda'
    else
      echo 'ERROR: no conda/mamba/micromamba executable found for conda bootstrap' >&2
      exit 1
    fi
    tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r tool version yaml envdir; do
      [[ -n "$tool" ]] || continue
      env_path="$CONDA_ENV_ROOT/$envdir"
      yaml_path="$PIPELINE_DIR/$yaml"
      if [[ "$FORCE" == 'true' || "$FORCE" == '1' ]]; then
        rm -rf "$env_path"
      fi
      if [[ -s "$env_path/conda-meta/history" ]]; then
        log "reuse conda env $tool $version -> $env_path"
        continue
      fi
      log "create conda env $tool $version -> $env_path"
      mkdir -p "$(dirname "$env_path")"
      case "$MODE" in
        micromamba) micromamba create -y -p "$env_path" -f "$yaml_path" ;;
        mamba)      mamba env create -y -p "$env_path" -f "$yaml_path" ;;
        conda)      conda env create -y -p "$env_path" -f "$yaml_path" ;;
      esac
    done
    ;;
  docker)
    while IFS= read -r image; do
      [[ -n "$image" ]] || continue
      if docker image inspect "$image" >/dev/null 2>&1; then
        log "reuse docker image $image"
      else
        log "pull docker image $image"
        docker pull "$image"
      fi
    done < "$PIPELINE_DIR/assets/containers_docker.txt"
    ;;
  apptainer)
    cache_dir="${APPTAINER_CACHEDIR:-${RUN_ROOT}/apptainer_cache}"
    marker_dir="$cache_dir/.guda_cache_warm"
    mkdir -p "$cache_dir" "$marker_dir"
    while IFS= read -r image; do
      [[ -n "$image" ]] || continue
      marker=$(printf '%s' "$image" | sha256sum | awk '{print $1}')
      if [[ ( "$FORCE" != 'true' && "$FORCE" != '1' ) && -f "$marker_dir/$marker.ok" ]]; then
        log "reuse apptainer cache $image"
        continue
      fi
      log "warm apptainer cache $image"
      apptainer exec "$image" true >/dev/null 2>&1 || \
      apptainer exec "$image" /bin/sh -lc 'true' >/dev/null 2>&1
      : > "$marker_dir/$marker.ok"
    done < "$PIPELINE_DIR/assets/containers_apptainer.txt"
    ;;
  *)
    echo "ERROR: unsupported profile '$PROFILE'" >&2
    exit 2
    ;;
esac
