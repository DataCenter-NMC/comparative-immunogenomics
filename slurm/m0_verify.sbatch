#!/usr/bin/env bash
#SBATCH --job-name=m0_verify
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

trap 'rc=$?; record_slurm_job "$rc" "M0" "BOTH" "m0_verify.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

# Ensure envs/renv.lock captures all installed R packages cleanly (type = "all", force = TRUE)
if [[ ! -f "$REPO_ROOT/envs/renv.lock" || $(wc -l < "$REPO_ROOT/envs/renv.lock") -lt 200 ]]; then
  Rscript -e '
  lib_dir <- Sys.getenv("R_LIBS_USER", .libPaths()[1])
  renv::snapshot(library = lib_dir, lockfile = "envs/renv.lock", type = "all", force = TRUE, prompt = FALSE)
  '
  rm -rf "$REPO_ROOT/renv"
fi

echo "[M0_verify] Python executable: $(which python)"
echo "[M0_verify] Running python/m0_verify_covid.py ..."
python "$REPO_ROOT/python/m0_verify_covid.py"

echo "[M0_verify] Running python/m0_verify_ms.py ..."
python "$REPO_ROOT/python/m0_verify_ms.py"

echo "[M0_verify] Finished both dataset verifications."
