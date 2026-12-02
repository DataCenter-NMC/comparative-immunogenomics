#!/usr/bin/env bash
#SBATCH --job-name=m6_remediation
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="${REPO_ROOT:-/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics}"
source "$REPO_ROOT/slurm/submit_common.sh"

trap 'rc=$?; record_slurm_job "$rc" "M6" "BOTH" "m6_remediation.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

mkdir -p "$SCRATCH_ROOT/intermediates/m6"

echo "[m6_remediation] 1/2 Running python/m6_sdrf_audit.py ..."
"$UV_PROJECT_ENVIRONMENT/bin/python" "$REPO_ROOT/python/m6_sdrf_audit.py"

echo "[m6_remediation] 2/2 Running R/m6_remediation.R ..."
Rscript "$REPO_ROOT/R/m6_remediation.R"

echo "[m6_remediation] Completed M6 scientific remediation."
