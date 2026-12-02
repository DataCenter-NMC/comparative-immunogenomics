#!/usr/bin/env bash
#SBATCH --job-name=m1_pathway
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

trap 'rc=$?; record_slurm_job "$rc" "M1" "BOTH" "m1_pathway.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

echo "[m1_pathway] Merging pseudobulk conservation checks ..."
python "$REPO_ROOT/python/m1_pseudobulk.py" --dataset merge-only

echo "[m1_pathway] Running R/m1_pathway.R (common universe + fgsea + summaries) ..."
Rscript "$REPO_ROOT/R/m1_pathway.R"

echo "[m1_pathway] Completed M1 barrier pathway & summary deliverables."
