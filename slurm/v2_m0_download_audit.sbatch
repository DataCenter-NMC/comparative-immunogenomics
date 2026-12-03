#!/usr/bin/env bash
#SBATCH --job-name=v2_m0_dl_audit
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"
export V2_ENV_MODE="r"
source "$REPO_ROOT/slurm/v2_submit_common.sh"

trap 'rc=$?; record_v2_slurm_job "$rc" "V2-M0" "GSE137143" "v2_m0_download_audit.sbatch"; exit "$rc"' EXIT

echo "[V2-M0-DL] Running on host: $(hostname) | Job ID: ${SLURM_JOB_ID:-local}"

# Verify outbound connectivity to NCBI GEO & EuropePMC
curl -sIf --max-time 20 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE137nnn/GSE137143/matrix/GSE137143_series_matrix.txt.gz" >/dev/null || {
  echo "ERROR: NCBI GEO unreachable from compute node" >&2
  exit 2
}

# Use py-uv if comp-immuno-v2 isn't finished yet, or activate_v2_env if ready
if [[ -x "$UV_PROJECT_ENVIRONMENT/bin/python" ]]; then
  PY_BIN="$UV_PROJECT_ENVIRONMENT/bin/python"
elif [[ -x "$V2_R_ENV_PREFIX/bin/python" ]]; then
  PY_BIN="$V2_R_ENV_PREFIX/bin/python"
else
  echo "ERROR: No Python executable found" >&2
  exit 1
fi

cd "$REPO_ROOT"
"$PY_BIN" "$REPO_ROOT/python/v2_m0_init_and_download.py"

echo "[V2-M0-DL] Completed cleanly."
