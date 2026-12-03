#!/usr/bin/env bash
#SBATCH --job-name=v2_m2_ms_fine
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
export V2_ENV_MODE="r"
source "$REPO_ROOT/slurm/v2_submit_common.sh"

trap 'rc=$?; record_v2_slurm_job "$rc" "V2-M2" "GSE144744" "v2_m2_ms_fine.sbatch"; exit "$rc"' EXIT

activate_v2_env r
cd "$REPO_ROOT"

echo "[v2_m2] Running python/v2_m2_prepare_ms_fine.py ..."
"$UV_PROJECT_ENVIRONMENT/bin/python" "$REPO_ROOT/python/v2_m2_prepare_ms_fine.py"

echo "[v2_m2] Running R/v2_m2_ms_fine_de_pathway.R ..."
Rscript "$REPO_ROOT/R/v2_m2_ms_fine_de_pathway.R"

echo "[v2_m2] Completed V2-M2 GSE144744 fine-grained preparation, composition, DE, pathway, and signatures."
