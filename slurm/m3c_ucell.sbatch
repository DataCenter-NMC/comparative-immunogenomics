#!/usr/bin/env bash
#SBATCH --job-name=m3c_ucell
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

trap 'rc=$?; record_slurm_job "$rc" "M3C" "BOTH" "m3c_ucell.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

echo "[m3c_ucell] Running python/m3c_prepare_ucell.py ..."
"$UV_PROJECT_ENVIRONMENT/bin/python" "$REPO_ROOT/python/m3c_prepare_ucell.py" --chunk-size 20000

echo "[m3c_ucell] Running R/m3c_ucell_scoring.R ..."
Rscript "$REPO_ROOT/R/m3c_ucell_scoring.R"

echo "[m3c_ucell] Cleaning temporary binary chunk directory on scratch ..."
rm -rf "$SCRATCH_ROOT/intermediates/m3c/chunks"

echo "[m3c_ucell] Completed M3C UCell scoring, donor-level testing, and pseudobulk comparison."
