#!/usr/bin/env bash
#SBATCH --job-name=m5_figures_report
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

trap 'rc=$?; record_slurm_job "$rc" "M5" "BOTH" "m5_figures_report.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

export FONTCONFIG_PATH="/etc/fonts"

echo "[m5_figures_report] Step 1: Generating Main Figures 1-5 & Hierarchical Supplementary Figures..."
Rscript "$REPO_ROOT/R/m5_figures.R"

echo "[m5_figures_report] Step 2: Rendering Quarto HTML report..."
"$ENV_PREFIX/bin/quarto" render "$REPO_ROOT/report/report.qmd" --to html

echo "[m5_figures_report] Step 3: Rendering Quarto PDF report..."
"$ENV_PREFIX/bin/quarto" render "$REPO_ROOT/report/report.qmd" --to pdf

echo "[m5_figures_report] Step 4: Verifying generated outputs..."
ls -lh "$REPO_ROOT/figures/main/" "$REPO_ROOT/report/report.html" "$REPO_ROOT/report/report.pdf"
echo "[m5_figures_report] Completed M5 figures and Quarto HTML+PDF report."
