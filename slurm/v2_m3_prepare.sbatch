#!/usr/bin/env bash
#SBATCH --job-name=v2_m3_prepare
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"
export V2_ENV_MODE="cellanova"
source "$REPO_ROOT/slurm/v2_submit_common.sh"

trap 'rc=$?; record_v2_slurm_job "$rc" "V2-M3" "BOTH" "v2_m3_prepare.sbatch"; exit "$rc"' EXIT

echo "[V2-M3-PREP] Host: $(hostname) | Job: ${SLURM_JOB_ID:-local}"
cd "$REPO_ROOT"

# Export exact V1 prespecified immune/IFN panel genes from R/common/genesets.R
"$V2_R_ENV_PREFIX/bin/Rscript" -e '
source("R/common/genesets.R")
ps <- get_prespecified_singscore_sets()
rows <- list()
for (nm in names(ps$sets)) {
  rows[[nm]] <- data.frame(
    signature_name = nm,
    gene_symbol = unique(ps$sets[[nm]]),
    geneset_source = unname(ps$sources[[nm]]),
    msigdb_version = ps$version,
    stringsAsFactors = FALSE
  )
}
out_df <- do.call(rbind, rows)
out_path <- file.path(Sys.getenv("SCRATCH_ROOT"), "intermediates", "v2", "m3", "v2_m3_panel_genes.tsv")
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write.table(out_df, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Exported panel genes:", nrow(out_df), "rows\n")
'

activate_v2_env cellanova
python "$REPO_ROOT/python/v2_m3_prepare_cellanova.py"
echo "[V2-M3-PREP] Completed cleanly."
