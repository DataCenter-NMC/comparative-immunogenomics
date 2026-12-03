#!/usr/bin/env Rscript
# V2-M3 Domain 10: Independent Corroboration of GSE144744 CellANOVA vs GSE137143.
# Strictly post-hoc independent corroboration (used_for_tuning = FALSE).

suppressPackageStartupMessages({
  library(data.table)
})

repo_root <- Sys.getenv("REPO_ROOT", unset = getwd())
source(file.path(repo_root, "R", "common", "v2_utils.R"))

m3_dir <- get_v2_intermediates_dir("m3")
results_dir <- file.path(repo_root, "results")

gse137143_files <- list(
  CD4_T = list(gse_ct = "CD4", path = file.path(results_dir, "v2_m1_gse137143_de_cd4.tsv")),
  CD8_T = list(gse_ct = "CD8", path = file.path(results_dir, "v2_m1_gse137143_de_cd8.tsv")),
  Classical_Mono = list(gse_ct = "CD14", path = file.path(results_dir, "v2_m1_gse137143_de_cd14.tsv"))
)

for (nm in names(gse137143_files)) {
  if (!file.exists(gse137143_files[[nm]]$path)) {
    stop("Missing Worker A GSE137143 DE table: ", gse137143_files[[nm]]$path)
  }
}

panel_path <- file.path(m3_dir, "v2_m3_panel_genes.tsv")
panel_df <- read_tsv_strict(panel_path)
ifn_genes <- unique(panel_df$gene_symbol[panel_df$signature_name %in% c("IFN_alpha", "IFN_gamma")])

v1_ms_pb <- read_tsv_strict(file.path(results_dir, "m2_celltype_de_ms_primary.tsv"))

read_gz_tsv <- function(path) {
  data.table::fread(
    cmd = paste("gzip -dc", shQuote(path)),
    sep = "\t",
    header = TRUE,
    data.table = FALSE,
    check.names = FALSE
  )
}

compute_corr_row <- function(scope, ct_ms, gse_ct, method_name, df_ms, df_gse) {
  if (is.null(df_ms)) {
    return(data.frame(
      ms_cohort_scope = scope,
      cell_type_matched = ct_ms,
      gse137143_cell_type = gse_ct,
      method = method_name,
      n_shared_genes = 0L,
      logfc_spearman_vs_gse137143 = NA_real_,
      top_de_direction_agreement = NA_real_,
      ifn_direction_agreement = NA_real_,
      used_for_tuning = "FALSE",
      stringsAsFactors = FALSE
    ))
  }
  merged <- merge(
    df_ms[, c("gene_symbol", "ms_effect")],
    df_gse[, c("gene_symbol", "logFC", "PValue", "FDR")],
    by = "gene_symbol",
    all = FALSE
  )
  merged <- merged[is.finite(merged$ms_effect) & is.finite(merged$logFC), , drop = FALSE]
  n_sh <- nrow(merged)
  if (n_sh < 10L) {
    return(data.frame(
      ms_cohort_scope = scope,
      cell_type_matched = ct_ms,
      gse137143_cell_type = gse_ct,
      method = method_name,
      n_shared_genes = as.integer(n_sh),
      logfc_spearman_vs_gse137143 = NA_real_,
      top_de_direction_agreement = NA_real_,
      ifn_direction_agreement = NA_real_,
      used_for_tuning = "FALSE",
      stringsAsFactors = FALSE
    ))
  }
  rho <- suppressWarnings(stats::cor(merged$ms_effect, merged$logFC, method = "spearman"))

  # Top 50 GSE137143 DE genes (by PValue) within shared universe
  ord <- order(merged$PValue)
  top_n <- min(50L, n_sh)
  top_sub <- merged[ord[seq_len(top_n)], , drop = FALSE]
  top_agree <- mean(sign(top_sub$ms_effect) == sign(top_sub$logFC))

  # IFN genes direction agreement within shared universe
  ifn_sub <- merged[merged$gene_symbol %in% ifn_genes, , drop = FALSE]
  ifn_agree <- if (nrow(ifn_sub) >= 3L) mean(sign(ifn_sub$ms_effect) == sign(ifn_sub$logFC)) else NA_real_

  data.frame(
    ms_cohort_scope = scope,
    cell_type_matched = ct_ms,
    gse137143_cell_type = gse_ct,
    method = method_name,
    n_shared_genes = as.integer(n_sh),
    logfc_spearman_vs_gse137143 = round(as.numeric(rho), 6),
    top_de_direction_agreement = round(as.numeric(top_agree), 6),
    ifn_direction_agreement = if (is.finite(ifn_agree)) round(as.numeric(ifn_agree), 6) else NA_real_,
    used_for_tuning = "FALSE",
    stringsAsFactors = FALSE
  )
}

rows <- list()
for (scope in c("primary_MS2_vs_HI2", "secondary_MS1_MS2_vs_HI1_HI2")) {
  u_path <- file.path(m3_dir, sprintf("donor_ols_GSE144744_%s_uncorrected.tsv.gz", scope))
  c_path <- file.path(m3_dir, sprintf("donor_ols_GSE144744_%s_cellanova.tsv.gz", scope))
  u_df <- read_gz_tsv(u_path)
  c_df <- read_gz_tsv(c_path)

  for (ct_ms in names(gse137143_files)) {
    gse_info <- gse137143_files[[ct_ms]]
    gse_df <- read_tsv_strict(gse_info$path)

    u_sub <- u_df[u_df$cell_type == ct_ms, c("gene_symbol", "logFC_or_beta"), drop = FALSE]
    colnames(u_sub)[2] <- "ms_effect"
    c_sub <- c_df[c_df$cell_type == ct_ms, c("gene_symbol", "logFC_or_beta"), drop = FALSE]
    colnames(c_sub)[2] <- "ms_effect"

    rows[[length(rows) + 1L]] <- compute_corr_row(scope, ct_ms, gse_info$gse_ct, "uncorrected", u_sub, gse_df)
    rows[[length(rows) + 1L]] <- compute_corr_row(scope, ct_ms, gse_info$gse_ct, "harmony", NULL, gse_df)
    rows[[length(rows) + 1L]] <- compute_corr_row(scope, ct_ms, gse_info$gse_ct, "cellanova", c_sub, gse_df)

    if (scope == "primary_MS2_vs_HI2") {
      v1_sub <- v1_ms_pb[v1_ms_pb$cell_type == ct_ms & v1_ms_pb$gene_symbol %in% c_sub$gene_symbol, c("gene_symbol", "logFC"), drop = FALSE]
      colnames(v1_sub)[2] <- "ms_effect"
      rows[[length(rows) + 1L]] <- compute_corr_row(scope, ct_ms, gse_info$gse_ct, "v1_raw_pseudobulk", v1_sub, gse_df)
    }
  }
}

out_df <- do.call(rbind, rows)
out_path <- file.path(results_dir, "v2_m3_cellanova_ms_gse137143_corroboration.tsv")
write_tsv_strict(out_df, out_path)
cat(sprintf("[v2_m3_corroborate] Wrote %d rows to %s\n", nrow(out_df), out_path))
