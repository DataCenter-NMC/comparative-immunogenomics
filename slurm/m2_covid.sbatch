#!/usr/bin/env bash
#SBATCH --job-name=m2_covid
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

trap 'rc=$?; record_slurm_job "$rc" "M2a" "COVID19" "m2_covid.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

echo "[m2_covid] Running python/m2_prepare_sc.py --dataset covid ..."
"$UV_PROJECT_ENVIRONMENT/bin/python" "$REPO_ROOT/python/m2_prepare_sc.py" --dataset covid

echo "[m2_covid] Running R/m2_composition_de.R --dataset covid ..."
Rscript "$REPO_ROOT/R/m2_composition_de.R" --dataset covid

echo "[m2_covid] Completed COVID-19 M2 preparation, CLR composition, and cell-type DE."
