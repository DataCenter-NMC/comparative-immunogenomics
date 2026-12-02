#!/usr/bin/env Rscript
# Post-DE M2 barrier: merges per-dataset M2 tables cleanly and runs cell-type fgseaMultilevel
# on intersected filterByExpr gene universes (or single_cohort_only if ineligible in one cohort).

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
  library(BiocParallel)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = TRUE)))
  }
  file.path(getwd(), "R")
}

script_dir <- get_script_dir()
source(file.path(script_dir, "common", "io_schemas.R"))
source(file.path(script_dir, "common", "genesets.R"))

CANONICAL_6_POPS <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono")

merge_m2_pair <- function(m2_dir, results_dir, covid_file, ms_file, out_file, required_cols) {
  cov_df <- read_tsv_strict(file.path(m2_dir, covid_file))
  ms_df <- read_tsv_strict(file.path(m2_dir, ms_file))
  merged <- rbind(cov_df, ms_df)
  rownames(merged) <- NULL
  validate_required_cols(merged, required_cols, out_file)
  write_tsv_strict(merged, file.path(results_dir, out_file))
  message(sprintf("[m2_pathway] Merged %s (%d rows)", out_file, nrow(merged)))
  merged
}

run_fgsea_for_de <- function(de_sub, pathways_list, gs_meta, msigdb_ver, dataset_name, cell_type_name, universe_scope) {
  stats_vec <- sign(as.numeric(de_sub$logFC)) * sqrt(pmax(0, as.numeric(de_sub$F)))
  names(stats_vec) <- as.character(de_sub$gene_symbol)
  stats_vec <- stats_vec[!is.na(stats_vec) & is.finite(stats_vec) & !is.na(names(stats_vec)) & nzchar(names(stats_vec))]
  stats_vec <- sort(stats_vec, decreasing = TRUE)
  universe_size <- length(stats_vec)

  set.seed(20261202L)
  fg_res <- fgsea::fgseaMultilevel(
    pathways = pathways_list,
    stats = stats_vec,
    minSize = 15L,
    maxSize = 500L,
    BPPARAM = BiocParallel::SerialParam()
  )
  fg_df <- as.data.frame(fg_res)
  if (nrow(fg_df) == 0L) {
    return(data.frame(
      pathway_id = character(0L),
      collection = character(0L),
      msigdb_version = character(0L),
      dataset = character(0L),
      cell_type = character(0L),
      universe_scope = character(0L),
      universe_size = integer(0L),
      pval = numeric(0L),
      padj = numeric(0L),
      log2err = numeric(0L),
      ES = numeric(0L),
      NES = numeric(0L),
      size = integer(0L),
      leadingEdge = character(0L),
      stringsAsFactors = FALSE
    ))
  }

  fg_df$leadingEdge <- vapply(
    fg_df$leadingEdge,
    serialize_list_col,
    character(1L),
    empty_token = "NONE"
  )
  names(fg_df)[names(fg_df) == "pathway"] <- "pathway_id"
  fg_df <- merge(fg_df, gs_meta, by = "pathway_id", all.x = TRUE, sort = FALSE)
  fg_df$msigdb_version <- msigdb_ver
  fg_df$dataset <- dataset_name
  fg_df$cell_type <- cell_type_name
  fg_df$universe_scope <- universe_scope
  fg_df$universe_size <- as.integer(universe_size)

  req_cols <- c(
    "pathway_id", "collection", "msigdb_version", "dataset", "cell_type",
    "universe_scope", "universe_size", "pval", "padj", "log2err",
    "ES", "NES", "size", "leadingEdge"
  )
  fg_df <- fg_df[, req_cols, drop = FALSE]
  fg_df <- fg_df[order(fg_df$padj, fg_df$pval, -abs(fg_df$NES)), , drop = FALSE]
  rownames(fg_df) <- NULL
  fg_df
}

main <- function() {
  repo_root <- get_repo_root()
  scratch_root <- get_scratch_root()
  m2_dir <- file.path(scratch_root, "intermediates", "m2")
  results_dir <- file.path(repo_root, "results")

  # 1. Merge shared M2 output tables cleanly after parallel m2_covid + m2_ms barrier
  merge_m2_pair(
    m2_dir, results_dir,
    "covid_marker_verification.tsv", "ms_marker_verification.tsv",
    "m2_marker_verification.tsv",
    c("dataset", "cell_type", "marker_gene", "expected_population", "n_cells", "pct_expressing", "mean_log1p")
  )
  merge_m2_pair(
    m2_dir, results_dir,
    "covid_composition_donor.tsv", "ms_composition_donor.tsv",
    "m2_composition_donor.tsv",
    c("dataset", "donor_id", "group", "cell_type", "n_cells", "total_qualifying_cells", "proportion", "clr_value", "clr_pseudocount")
  )
  merge_m2_pair(
    m2_dir, results_dir,
    "covid_composition_clr_tests.tsv", "ms_composition_clr_tests.tsv",
    "m2_composition_clr_tests.tsv",
    c("dataset", "cell_type", "n_cases", "n_controls", "median_prop_case", "median_prop_ctrl", "clr_diff_median", "wilcox_p", "wilcox_fdr", "lm_clr_est", "lm_clr_p", "lm_clr_fdr")
  )
  elig_df <- merge_m2_pair(
    m2_dir, results_dir,
    "covid_celltype_eligibility.tsv", "ms_celltype_eligibility.tsv",
    "m2_celltype_eligibility.tsv",
    c("dataset", "cell_type", "min_cells_threshold", "min_donors_per_group", "n_cases_eligible", "n_ctrls_eligible", "is_eligible", "median_cells_per_donor")
  )
  merge_m2_pair(
    m2_dir, results_dir,
    "covid_model_diagnostics.tsv", "ms_model_diagnostics.tsv",
    "m2_model_diagnostics.tsv",
    c("dataset", "cell_type", "design_formula", "n_cases", "n_controls", "n_coef", "matrix_rank", "is_full_rank", "residual_df", "disease_contrast_estimable", "true_biological_pairing", "covariate_notes")
  )

  # 2. Load cell-type DE tables and run per-cell-type fgseaMultilevel
  de_cov <- read_tsv_strict(file.path(results_dir, "m2_celltype_de_covid.tsv"))
  de_ms <- read_tsv_strict(file.path(results_dir, "m2_celltype_de_ms_primary.tsv"))

  gs_bundle <- get_fgsea_immune_pathways()
  pathways_list <- gs_bundle$pathways
  gs_meta <- gs_bundle$meta[, c("pathway_id", "collection"), drop = FALSE]
  msigdb_ver <- gs_bundle$msigdb_version

  cov_fgsea_list <- list()
  ms_fgsea_list <- list()

  for (ct in CANONICAL_6_POPS) {
    sub_cov <- de_cov[de_cov$cell_type == ct, , drop = FALSE]
    sub_ms <- de_ms[de_ms$cell_type == ct, , drop = FALSE]
    has_cov <- nrow(sub_cov) > 0L
    has_ms <- nrow(sub_ms) > 0L

    if (has_cov && has_ms) {
      common_genes <- intersect(sub_cov$gene_symbol, sub_ms$gene_symbol)
      sub_cov_u <- sub_cov[sub_cov$gene_symbol %in% common_genes, , drop = FALSE]
      sub_ms_u <- sub_ms[sub_ms$gene_symbol %in% common_genes, , drop = FALSE]
      scope <- "common_celltype_universe"
      message(sprintf("[m2_pathway] %s: %s (n=%d genes)", ct, scope, length(common_genes)))

      cov_fgsea_list[[length(cov_fgsea_list) + 1L]] <- run_fgsea_for_de(
        sub_cov_u, pathways_list, gs_meta, msigdb_ver, "COVID19_EMTAB10026", ct, scope
      )
      ms_fgsea_list[[length(ms_fgsea_list) + 1L]] <- run_fgsea_for_de(
        sub_ms_u, pathways_list, gs_meta, msigdb_ver, "MS_GSE144744", ct, scope
      )
    } else if (has_cov) {
      scope <- "single_cohort_only"
      message(sprintf("[m2_pathway] %s: COVID only (%s, n=%d genes)", ct, scope, nrow(sub_cov)))
      cov_fgsea_list[[length(cov_fgsea_list) + 1L]] <- run_fgsea_for_de(
        sub_cov, pathways_list, gs_meta, msigdb_ver, "COVID19_EMTAB10026", ct, scope
      )
    } else if (has_ms) {
      scope <- "single_cohort_only"
      message(sprintf("[m2_pathway] %s: MS only (%s, n=%d genes)", ct, scope, nrow(sub_ms)))
      ms_fgsea_list[[length(ms_fgsea_list) + 1L]] <- run_fgsea_for_de(
        sub_ms, pathways_list, gs_meta, msigdb_ver, "MS_GSE144744", ct, scope
      )
    } else {
      message(sprintf("[m2_pathway] %s: ineligible in both cohorts", ct))
    }
  }

  cov_fgsea_df <- do.call(rbind, cov_fgsea_list)
  ms_fgsea_df <- do.call(rbind, ms_fgsea_list)
  write_tsv_strict(cov_fgsea_df, file.path(results_dir, "m2_celltype_fgsea_covid.tsv"))
  write_tsv_strict(ms_fgsea_df, file.path(results_dir, "m2_celltype_fgsea_ms_primary.tsv"))
  message(sprintf(
    "[m2_pathway] Completed cell-type fgsea: COVID=%d rows, MS=%d rows.",
    nrow(cov_fgsea_df), nrow(ms_fgsea_df)
  ))
}

main()
