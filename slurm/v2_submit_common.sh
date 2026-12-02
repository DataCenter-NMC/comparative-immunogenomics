#!/usr/bin/env bash
# Shared V2 environment initialization, scratch cache redirection, and Slurm resource logging.
# Supports V2_ENV_MODE=r ($SCRATCH_ROOT/envs/comp-immuno-v2) and
# V2_ENV_MODE=cellanova ($SCRATCH_ROOT/envs/py-cellanova).
# All caches/tmp reside under $SCRATCH_ROOT/cache/ and V2 jobs log strictly to
# logs/v2_execution_summary.tsv (never modifying V1 logs/execution_summary.tsv).

set -euo pipefail

export REPO_ROOT="${REPO_ROOT:-/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics}"
export SCRATCH_ROOT="${SCRATCH_ROOT:-/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics}"
export V2_ENV_MODE="${V2_ENV_MODE:-r}"
export V2_R_ENV_PREFIX="${V2_R_ENV_PREFIX:-$SCRATCH_ROOT/envs/comp-immuno-v2}"
export V2_CELLANOVA_ENV_PREFIX="${V2_CELLANOVA_ENV_PREFIX:-$SCRATCH_ROOT/envs/py-cellanova}"
export UV_BIN="${UV_BIN:-/dartfs-hpc/scratch/f008hzc/uv/uv}"
export UV_PROJECT_ENVIRONMENT="${UV_PROJECT_ENVIRONMENT:-$SCRATCH_ROOT/envs/py-uv}"
export UV_CACHE_DIR="${UV_CACHE_DIR:-$SCRATCH_ROOT/cache/uv}"
export UV_PYTHON_INSTALL_DIR="${UV_PYTHON_INSTALL_DIR:-$SCRATCH_ROOT/cache/uv_python}"
export UV_TOOL_DIR="${UV_TOOL_DIR:-$SCRATCH_ROOT/cache/uv_tools}"
export UV_TOOL_BIN_DIR="${UV_TOOL_BIN_DIR:-$SCRATCH_ROOT/cache/uv_tools_bin}"

# Redirect ALL caches and temporary directories away from /dartfs-hpc/rc
export CONDA_PKGS_DIRS="$SCRATCH_ROOT/cache/conda_pkgs"
export CONDA_ENVS_DIRS="$SCRATCH_ROOT/cache/conda_envs"
export RENV_PATHS_CACHE="$SCRATCH_ROOT/cache/renv"
export RENV_PATHS_ROOT="$SCRATCH_ROOT/cache/renv"
export PIP_CACHE_DIR="$SCRATCH_ROOT/cache/pip"
export XDG_CACHE_HOME="$SCRATCH_ROOT/cache/xdg"
export XDG_DATA_HOME="$SCRATCH_ROOT/cache/xdg"
export XDG_CONFIG_HOME="$SCRATCH_ROOT/cache/xdg/config"
export R_USER_CACHE_DIR="$SCRATCH_ROOT/cache/xdg"
export MPLCONFIGDIR="$SCRATCH_ROOT/cache/xdg/matplotlib"
export DENO_DIR="$SCRATCH_ROOT/cache/xdg/deno"
export QUARTO_CACHE_DIR="$SCRATCH_ROOT/cache/xdg/quarto"
export BIOCFILECACHE_CACHE="$SCRATCH_ROOT/cache/bioconductor"
export ANNOTATIONHUB_CACHE="$SCRATCH_ROOT/cache/bioconductor"
export EXPERIMENTHUB_CACHE="$SCRATCH_ROOT/cache/bioconductor"
export TMPDIR="$SCRATCH_ROOT/cache/tmp/${SLURM_JOB_ID:-local_$$}"
export TEMP="$TMPDIR"
export TMP="$TMPDIR"

mkdir -p \
  "$SCRATCH_ROOT/data/gse137143/raw" \
  "$SCRATCH_ROOT/data/gse137143/suppl" \
  "$SCRATCH_ROOT/data/gse137143/annot" \
  "$SCRATCH_ROOT/intermediates/v2/m0/resources" \
  "$SCRATCH_ROOT/intermediates/v2/m1" \
  "$SCRATCH_ROOT/intermediates/v2/m2" \
  "$SCRATCH_ROOT/intermediates/v2/m3" \
  "$SCRATCH_ROOT/intermediates/v2/m4" \
  "$SCRATCH_ROOT/intermediates/v2/m5" \
  "$SCRATCH_ROOT/intermediates/v2/m6" \
  "$SCRATCH_ROOT/envs" \
  "$CONDA_PKGS_DIRS" \
  "$CONDA_ENVS_DIRS" \
  "$UV_CACHE_DIR" \
  "$UV_PYTHON_INSTALL_DIR" \
  "$UV_TOOL_DIR" \
  "$UV_TOOL_BIN_DIR" \
  "$RENV_PATHS_CACHE" \
  "$PIP_CACHE_DIR" \
  "$XDG_CACHE_HOME" \
  "$XDG_CONFIG_HOME" \
  "$MPLCONFIGDIR" \
  "$DENO_DIR" \
  "$QUARTO_CACHE_DIR" \
  "$BIOCFILECACHE_CACHE" \
  "$TMPDIR" \
  "$SCRATCH_ROOT/logs/slurm"

# Threading limits aligned with Slurm CPU allocation
SLURM_CPUS="${SLURM_CPUS_PER_TASK:-8}"
export OMP_NUM_THREADS="$SLURM_CPUS"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS"
export MKL_NUM_THREADS="$SLURM_CPUS"
export NUMEXPR_NUM_THREADS="$SLURM_CPUS"
export PYTHONNOUSERSITE=1

activate_v2_env() {
  local mode="${1:-$V2_ENV_MODE}"
  # shellcheck source=/dev/null
  source /optnfs/common/miniconda3/etc/profile.d/conda.sh

  if [[ "$mode" == "r" ]]; then
    if [[ -d "$V2_R_ENV_PREFIX" ]]; then
      conda activate "$V2_R_ENV_PREFIX"
      export R_LIBS_USER="$V2_R_ENV_PREFIX/lib/R/library"
    else
      echo "[v2_submit_common.sh] Conda env $V2_R_ENV_PREFIX does not exist yet." >&2
      return 1
    fi
    if [[ -d "$UV_PROJECT_ENVIRONMENT/bin" ]]; then
      export PATH="$UV_PROJECT_ENVIRONMENT/bin:$PATH"
      export VIRTUAL_ENV="$UV_PROJECT_ENVIRONMENT"
    fi
  elif [[ "$mode" == "cellanova" ]]; then
    if [[ -d "$V2_CELLANOVA_ENV_PREFIX/conda-meta" ]]; then
      conda activate "$V2_CELLANOVA_ENV_PREFIX"
    elif [[ -f "$V2_CELLANOVA_ENV_PREFIX/bin/activate" ]]; then
      # shellcheck source=/dev/null
      source "$V2_CELLANOVA_ENV_PREFIX/bin/activate"
    else
      echo "[v2_submit_common.sh] CellANOVA env $V2_CELLANOVA_ENV_PREFIX does not exist yet." >&2
      return 1
    fi
  else
    echo "[v2_submit_common.sh] Unsupported V2_ENV_MODE='$mode' (expected 'r' or 'cellanova')." >&2
    return 1
  fi
}

# Record Slurm job start/end metrics safely with flock
JOB_START_EPOCH="$(date -u +%s)"
export JOB_START_EPOCH

record_v2_slurm_job() {
  local exit_code="$1"
  local milestone="${2:-V2-UNKNOWN}"
  local dataset="${3:-BOTH}"
  local script_name="${4:-${SLURM_JOB_NAME:-unknown}}"
  local job_id="${SLURM_JOB_ID:-local_$$}"
  local partition="${SLURM_JOB_PARTITION:-standard}"
  local cpus="${SLURM_CPUS_PER_TASK:-8}"
  local req_mem_mb="${SLURM_MEM_PER_NODE:-65536}"
  local req_mem_gb
  req_mem_gb="$(awk "BEGIN {printf \"%.2f\", ${req_mem_mb}/1024}")"
  local end_epoch
  end_epoch="$(date -u +%s)"
  local wall_seconds=$(( end_epoch - JOB_START_EPOCH ))
  local state="COMPLETED"
  local target_log="$REPO_ROOT/logs/v2_execution_summary.tsv"
  if [[ "$exit_code" -ne 0 ]]; then
    state="FAILED"
    target_log="$SCRATCH_ROOT/logs/v2_failed_slurm_jobs.tsv"
  fi

  local py_exec=""
  if [[ "$V2_ENV_MODE" == "cellanova" && -x "$V2_CELLANOVA_ENV_PREFIX/bin/python" ]]; then
    py_exec="$V2_CELLANOVA_ENV_PREFIX/bin/python"
  elif [[ -x "$UV_PROJECT_ENVIRONMENT/bin/python" ]]; then
    py_exec="$UV_PROJECT_ENVIRONMENT/bin/python"
  elif [[ -x "$V2_R_ENV_PREFIX/bin/python" ]]; then
    py_exec="$V2_R_ENV_PREFIX/bin/python"
  elif command -v python3 >/dev/null 2>&1; then
    py_exec="$(command -v python3)"
  fi

  if [[ -n "$py_exec" && -f "$REPO_ROOT/python/common/record_slurm.py" ]]; then
    "$py_exec" "$REPO_ROOT/python/common/record_slurm.py" \
      --job-id "$job_id" \
      --milestone "$milestone" \
      --dataset "$dataset" \
      --script "$script_name" \
      --partition "$partition" \
      --cpus "$cpus" \
      --req-mem-gb "$req_mem_gb" \
      --wall-seconds "$wall_seconds" \
      --exit-code "$exit_code" \
      --state "$state" \
      --output "$target_log" || true
  else
    local ts_utc elapsed_hms
    ts_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    elapsed_hms="$(printf '%02d:%02d:%02d' $((wall_seconds/3600)) $(((wall_seconds%3600)/60)) $((wall_seconds%60)))"
    (
      flock -x 200
      if [[ ! -s "$target_log" ]]; then
        printf "job_id\tmilestone\tdataset\tscript\tpartition\tcpus\treq_mem_gb\tmax_rss_gb\telapsed\twall_seconds\texit_code\tstate\ttimestamp_utc\n" >> "$target_log"
      fi
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\t%s\t%s\t%s\t%s\t%s\n" \
        "$job_id" "$milestone" "$dataset" "$script_name" "$partition" "$cpus" \
        "$req_mem_gb" "$elapsed_hms" "$wall_seconds" "$exit_code" "$state" "$ts_utc" \
        >> "$target_log"
    ) 200>"$SCRATCH_ROOT/logs/.v2_execution_summary.lock"
  fi

  # Clean up per-job TMPDIR on exit
  if [[ -n "${TMPDIR:-}" && "$TMPDIR" == "$SCRATCH_ROOT/cache/tmp/"* ]]; then
    rm -rf "$TMPDIR" || true
  fi
}
