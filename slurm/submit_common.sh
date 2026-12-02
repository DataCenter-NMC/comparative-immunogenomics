#!/usr/bin/env bash
# Shared environment initialization, scratch cache redirection, and Slurm resource logging.
# All heavy caches, conda envs, renv caches, and tmp files MUST reside under $SCRATCH_ROOT.

set -euo pipefail

export REPO_ROOT="${REPO_ROOT:-/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics}"
export SCRATCH_ROOT="${SCRATCH_ROOT:-/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics}"
export ENV_PREFIX="${ENV_PREFIX:-$SCRATCH_ROOT/envs/comp-immuno}"
export UV_BIN="${UV_BIN:-/dartfs-hpc/scratch/f008hzc/uv/uv}"
export UV_PROJECT_ENVIRONMENT="${UV_PROJECT_ENVIRONMENT:-$SCRATCH_ROOT/envs/py-uv}"
export UV_CACHE_DIR="${UV_CACHE_DIR:-$SCRATCH_ROOT/cache/uv}"
export UV_PYTHON_INSTALL_DIR="${UV_PYTHON_INSTALL_DIR:-$SCRATCH_ROOT/cache/uv_python}"
export UV_TOOL_DIR="${UV_TOOL_DIR:-$SCRATCH_ROOT/cache/uv_tools}"
export UV_TOOL_BIN_DIR="${UV_TOOL_BIN_DIR:-$SCRATCH_ROOT/cache/uv_tools_bin}"

# Redirect ALL caches and temporary directories away from /dartfs-hpc/rc (~9G free)
export CONDA_PKGS_DIRS="$SCRATCH_ROOT/cache/conda_pkgs"
export CONDA_ENVS_DIRS="$SCRATCH_ROOT/cache/conda_envs"
export RENV_PATHS_CACHE="$SCRATCH_ROOT/cache/renv"
export RENV_PATHS_ROOT="$SCRATCH_ROOT/cache/renv"
export PIP_CACHE_DIR="$SCRATCH_ROOT/cache/pip"
export XDG_CACHE_HOME="$SCRATCH_ROOT/cache/xdg"
export XDG_DATA_HOME="$SCRATCH_ROOT/cache/xdg"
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
  "$SCRATCH_ROOT/data/covid" \
  "$SCRATCH_ROOT/data/ms/extracted" \
  "$SCRATCH_ROOT/intermediates/m0" \
  "$SCRATCH_ROOT/intermediates/m1" \
  "$SCRATCH_ROOT/intermediates/m2" \
  "$SCRATCH_ROOT/intermediates/m3b" \
  "$SCRATCH_ROOT/intermediates/m3c" \
  "$SCRATCH_ROOT/intermediates/m3d" \
  "$SCRATCH_ROOT/intermediates/m4" \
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

activate_comp_immuno() {
  # shellcheck source=/dev/null
  source /optnfs/common/miniconda3/etc/profile.d/conda.sh
  if [[ -d "$ENV_PREFIX" ]]; then
    conda activate "$ENV_PREFIX"
    export R_LIBS_USER="$ENV_PREFIX/lib/R/library"
  else
    echo "[submit_common.sh] Conda env $ENV_PREFIX does not exist yet." >&2
    return 1
  fi
  if [[ -d "$UV_PROJECT_ENVIRONMENT/bin" ]]; then
    export PATH="$UV_PROJECT_ENVIRONMENT/bin:$PATH"
    export VIRTUAL_ENV="$UV_PROJECT_ENVIRONMENT"
  fi
}

# Record Slurm job start/end metrics safely with flock
JOB_START_EPOCH="$(date -u +%s)"
export JOB_START_EPOCH

record_slurm_job() {
  local exit_code="$1"
  local milestone="${2:-UNKNOWN}"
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
  local target_log="$REPO_ROOT/logs/execution_summary.tsv"
  if [[ "$exit_code" -ne 0 ]]; then
    state="FAILED"
    target_log="$SCRATCH_ROOT/logs/failed_slurm_jobs.tsv"
  fi

  local py_exec=""
  if [[ -x "$UV_PROJECT_ENVIRONMENT/bin/python" ]]; then
    py_exec="$UV_PROJECT_ENVIRONMENT/bin/python"
  elif [[ -x "$ENV_PREFIX/bin/python" ]]; then
    py_exec="$ENV_PREFIX/bin/python"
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
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\t%s\t%s\t%s\t%s\t%s\n" \
        "$job_id" "$milestone" "$dataset" "$script_name" "$partition" "$cpus" \
        "$req_mem_gb" "$elapsed_hms" "$wall_seconds" "$exit_code" "$state" "$ts_utc" \
        >> "$target_log"
    ) 200>"$SCRATCH_ROOT/logs/.execution_summary.lock"
  fi

  # Clean up per-job TMPDIR on exit
  if [[ -n "${TMPDIR:-}" && "$TMPDIR" == "$SCRATCH_ROOT/cache/tmp/"* ]]; then
    rm -rf "$TMPDIR" || true
  fi
}
