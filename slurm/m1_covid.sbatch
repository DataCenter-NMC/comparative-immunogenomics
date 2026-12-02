#!/usr/bin/env bash
#SBATCH --job-name=m1_covid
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

trap 'rc=$?; record_slurm_job "$rc" "M1" "COVID19_EMTAB10026" "m1_covid.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

echo "[m1_covid] Running python/m1_pseudobulk.py --dataset covid ..."
python "$REPO_ROOT/python/m1_pseudobulk.py" --dataset covid

echo "[m1_covid] Running R/m1_de.R --dataset covid ..."
Rscript "$REPO_ROOT/R/m1_de.R" --dataset covid

echo "[m1_covid] Completed COVID-19 M1 pseudobulk, DE, and singscore."
