#!/usr/bin/env bash
#SBATCH --job-name=m3b_mapping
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

trap 'rc=$?; record_slurm_job "$rc" "M3B" "BOTH" "m3b_mapping.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

echo "[m3b_mapping] Running python/m3b_export_subsets.py ..."
"$UV_PROJECT_ENVIRONMENT/bin/python" "$REPO_ROOT/python/m3b_export_subsets.py"

echo "[m3b_mapping] Running R/m3b_seurat_mapping.R ..."
Rscript "$REPO_ROOT/R/m3b_seurat_mapping.R"

echo "[m3b_mapping] Completed M3B subset export and bidirectional Seurat v5 mapping."
