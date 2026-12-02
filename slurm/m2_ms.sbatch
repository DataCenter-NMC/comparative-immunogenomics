#!/usr/bin/env bash
#SBATCH --job-name=m2_ms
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
export NUMBA_CACHE_DIR="$SCRATCH_ROOT/cache/xdg/numba"
mkdir -p "$NUMBA_CACHE_DIR"

trap 'rc=$?; record_slurm_job "$rc" "M2a" "MS" "m2_ms.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

echo "[m2_ms] Running python/m2_prepare_sc.py --dataset ms ..."
"$UV_PROJECT_ENVIRONMENT/bin/python" "$REPO_ROOT/python/m2_prepare_sc.py" --dataset ms

echo "[m2_ms] Running R/m2_composition_de.R --dataset ms ..."
Rscript "$REPO_ROOT/R/m2_composition_de.R" --dataset ms

echo "[m2_ms] Completed MS M2 preparation, Scanpy viz UMAP, CLR composition, and cell-type DE."
