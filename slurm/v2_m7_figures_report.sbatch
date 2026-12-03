#!/usr/bin/env bash
#SBATCH --job-name=v2_m7_figures_report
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
export V2_ENV_MODE="r"
source "$REPO_ROOT/slurm/v2_submit_common.sh"

trap 'rc=$?; record_v2_slurm_job "$rc" "V2-M7" "ALL_3_COHORTS" "v2_m7_figures_report.sbatch"; exit "$rc"' EXIT

activate_v2_env r
cd "$REPO_ROOT"

export FONTCONFIG_PATH="/etc/fonts"

if [[ "${SKIP_FIGURES:-0}" != "1" ]]; then
  echo "[v2_m7] Step 1: Generating V2 Nature-family Main Figures 1-7 & Hierarchical Supplementary Figures..."
  Rscript "$REPO_ROOT/R/v2_m7_figures.R"
fi

if [[ "${SKIP_REPORTS:-0}" != "1" ]]; then
  echo "[v2_m7] Step 2: Rendering V2 Executive Brief (HTML & PDF)..."
  (cd "$REPO_ROOT/report" && quarto render v2_executive_brief.qmd --to html && quarto render v2_executive_brief.qmd --to pdf)

  echo "[v2_m7] Step 3: Rendering V2 Full Scientific Report (HTML & PDF)..."
  (cd "$REPO_ROOT/report" && quarto render v2_report.qmd --to html && quarto render v2_report.qmd --to pdf)

  echo "[v2_m7] Step 4: Rasterizing all PDF pages at 150 DPI for visual inspection..."
  QA_DIR="$SCRATCH_ROOT/cache/v2_pdf_qa"
  rm -rf "$QA_DIR/brief" "$QA_DIR/report"
  mkdir -p "$QA_DIR/brief" "$QA_DIR/report"
  pdftoppm -png -r 150 "$REPO_ROOT/report/v2_executive_brief.pdf" "$QA_DIR/brief/page"
  pdftoppm -png -r 150 "$REPO_ROOT/report/v2_report.pdf" "$QA_DIR/report/page"
  echo "V2 Brief PDF pages: $(ls "$QA_DIR/brief"/page*.png | wc -l)"
  echo "V2 Report PDF pages: $(ls "$QA_DIR/report"/page*.png | wc -l)"
fi

ls -lh "$REPO_ROOT/figures/v2_main/"
echo "[v2_m7] Completed V2-M7 figures and reports."
