#!/usr/bin/env bash
#SBATCH --job-name=v2_m6_synthesis
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"
export V2_ENV_MODE="r"
source "$REPO_ROOT/slurm/v2_submit_common.sh"

trap 'rc=$?; record_v2_slurm_job "$rc" "V2-M6" "ALL_3_COHORTS" "v2_m6_synthesis.sbatch"; exit "$rc"' EXIT

activate_v2_env r
cd "$REPO_ROOT"

echo "[v2_m6] Running R/v2_m6_replication_synthesis.R ..."
Rscript "$REPO_ROOT/R/v2_m6_replication_synthesis.R"

echo "[v2_m6] Completed V2-M6 synthesis."
