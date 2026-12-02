#!/usr/bin/env bash
#SBATCH --job-name=m3d_metaneighbor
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

trap 'rc=$?; record_slurm_job "$rc" "M3D" "BOTH" "m3d_metaneighbor.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

echo "[m3d_metaneighbor] Running R/m3d_metaneighbor.R ..."
Rscript "$REPO_ROOT/R/m3d_metaneighbor.R"

echo "[m3d_metaneighbor] Completed M3D MetaNeighbor cross-cohort replicability."
