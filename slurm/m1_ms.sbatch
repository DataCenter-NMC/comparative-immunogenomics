#!/usr/bin/env bash
#SBATCH --job-name=m1_ms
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

trap 'rc=$?; record_slurm_job "$rc" "M1" "MS_GSE144744" "m1_ms.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

echo "[m1_ms] Running python/m1_pseudobulk.py --dataset ms ..."
python "$REPO_ROOT/python/m1_pseudobulk.py" --dataset ms

echo "[m1_ms] Running R/m1_de.R --dataset ms ..."
Rscript "$REPO_ROOT/R/m1_de.R" --dataset ms

echo "[m1_ms] Completed MS M1 pseudobulk, primary DE, and singscore."
