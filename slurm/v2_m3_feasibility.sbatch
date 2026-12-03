#!/usr/bin/env bash
#SBATCH --job-name=v2_m3_feasibility
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"
export V2_ENV_MODE="cellanova"
source "$REPO_ROOT/slurm/v2_submit_common.sh"

trap 'rc=$?; record_v2_slurm_job "$rc" "V2-M3" "BOTH" "v2_m3_feasibility.sbatch"; exit "$rc"' EXIT

echo "[V2-M3-FEAS] Host: $(hostname) | Job: ${SLURM_JOB_ID:-local}"
activate_v2_env cellanova
cd "$REPO_ROOT"

python "$REPO_ROOT/python/v2_m3_run_cellanova.py" --mode feasibility
echo "[V2-M3-FEAS] Completed cleanly."
