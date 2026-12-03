#!/usr/bin/env bash
#SBATCH --job-name=v2_m3_corr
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

trap 'rc=$?; record_v2_slurm_job "$rc" "V2-M3" "MS" "v2_m3_corroborate.sbatch"; exit "$rc"' EXIT

echo "[V2-M3-CORR] Host: $(hostname) | Job: ${SLURM_JOB_ID:-local}"
activate_v2_env r
cd "$REPO_ROOT"

Rscript "$REPO_ROOT/R/v2_m3_corroborate_gse137143.R"
echo "[V2-M3-CORR] Completed cleanly."
