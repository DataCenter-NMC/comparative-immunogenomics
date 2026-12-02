#!/usr/bin/env bash
#SBATCH --job-name=m5_figures_report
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

trap 'rc=$?; record_slurm_job "$rc" "M5" "BOTH" "m5_figures_report.sbatch"; exit "$rc"' EXIT

activate_comp_immuno
cd "$REPO_ROOT"

export FONTCONFIG_PATH="/etc/fonts"

if [[ "${SKIP_FIGURES:-0}" != "1" ]]; then
  echo "[m5_figures_report] Step 1: Generating Redesigned Main Figures 1-5 & Hierarchical Supplementary Figures..."
  Rscript "$REPO_ROOT/R/m5_figures.R"
fi

if [[ "${SKIP_REPORTS:-0}" != "1" ]]; then
  echo "[m5_figures_report] Step 2: Rendering Executive Brief (HTML & PDF)..."
  (cd "$REPO_ROOT/report" && "$ENV_PREFIX/bin/quarto" render executive_brief.qmd --to html && "$ENV_PREFIX/bin/quarto" render executive_brief.qmd --to pdf)

  echo "[m5_figures_report] Step 3: Rendering Full Scientific Report (HTML & PDF)..."
  (cd "$REPO_ROOT/report" && "$ENV_PREFIX/bin/quarto" render report.qmd --to html && "$ENV_PREFIX/bin/quarto" render report.qmd --to pdf)

  echo "[m5_figures_report] Step 4: Rasterizing all PDF pages at 150 DPI for visual inspection..."
  QA_DIR="$SCRATCH_ROOT/cache/pdf_qa"
  rm -rf "$QA_DIR/brief" "$QA_DIR/report"
  mkdir -p "$QA_DIR/brief" "$QA_DIR/report"
  pdftoppm -png -r 150 "$REPO_ROOT/report/executive_brief.pdf" "$QA_DIR/brief/page"
  pdftoppm -png -r 150 "$REPO_ROOT/report/report.pdf" "$QA_DIR/report/page"
  echo "Brief PDF pages: $(ls "$QA_DIR/brief"/page*.png | wc -l)"
  echo "Report PDF pages: $(ls "$QA_DIR/report"/page*.png | wc -l)"
fi

ls -lh "$REPO_ROOT/figures/main/"
echo "[m5_figures_report] Completed M5 figures/report run."
