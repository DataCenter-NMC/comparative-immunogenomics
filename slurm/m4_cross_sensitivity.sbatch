#!/usr/bin/env bash
#SBATCH --job-name=m4_cross_sensitivity
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"
source "$REPO_ROOT/slurm/submit_common.sh"

trap 'rc=$?; record_slurm_job "$rc" "M4" "BOTH" "m4_cross_sensitivity.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

# Avoid BLAS oversubscription inside parallel::mclapply LODO workers
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "[m4_cross_sensitivity] Running R/m4_cross_disease.R ..."
Rscript "$REPO_ROOT/R/m4_cross_disease.R"

echo "[m4_cross_sensitivity] Completed M4 cross-disease, LODO, and sensitivity analyses."
