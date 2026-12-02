#!/usr/bin/env Rscript
# M1 Post-DE Barrier: Merge diagnostics, define common tested gene universe,
# run deterministic fgseaMultilevel, and summarize donor singscore tests.

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
})

repo_root <- Sys.getenv("REPO_ROOT", unset = "/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics")
source(file.path(repo_root, "R", "common", "io_schemas.R"))
source(file.path(repo_root, "R", "common", "genesets.R"))

run_common_fgsea <- function(de_df, common_universe, fg_bundle, dataset_label, analysis_id) {
  sub_df <- de_df[de_df$gene_symbol %in% common_universe, , drop = FALSE]
  stats_vec <- sign(as.numeric(sub_df$logFC)) * sqrt(pmax(0, as.numeric(sub_df$F)))
  names(stats_vec) <- sub_df$gene_symbol
  stats_vec <- stats_vec[is.finite(stats_vec)]
  stats_vec <- sort(stats_vec, decreasing = TRUE)

  set.seed(20261202)
  res <- fgsea::fgseaMultilevel(
    pathways = fg_bundle$pathways,
    stats = stats_vec,
    minSize = 15,
    maxSize = 500,
    nproc = 1
  )
  res_df <- as.data.frame(res)
  if (nrow(res_df) == 0L) {
    stop("fgseaMultilevel returned zero pathways for ", dataset_label)
  }

  le_serialized <- vapply(
    res_df$leadingEdge,
    function(x) serialize_list_col(x, empty_token = "NONE"),
    FUN.VALUE = character(1)
  )

  meta_idx <- match(res_df$pathway, fg_bundle$meta$pathway_id)
  out_df <- data.frame(
    pathway_id = as.character(res_df$pathway),
    collection = as.character(fg_bundle$meta$collection[meta_idx]),
    msigdb_version = as.character(fg_bundle$msigdb_version),
    dataset = dataset_label,
    analysis_id = analysis_id,
    universe_size = as.integer(length(stats_vec)),
    pval = as.numeric(res_df$pval),
    padj = as.numeric(res_df$padj),
    log2err = as.numeric(res_df$log2err),
    ES = as.numeric(res_df$ES),
    NES = as.numeric(res_df$NES),
    size = as.integer(res_df$size),
    leadingEdge = le_serialized,
    stringsAsFactors = FALSE
  )
  out_df <- out_df[order(out_df$padj, out_df$pval, -abs(out_df$NES), out_df$pathway_id), , drop = FALSE]
  rownames(out_df) <- NULL
  out_df
}

summarize_singscore_dataset <- function(df, case_label, ctrl_label) {
  sigs <- unique(df$signature_name)
  rows <- lapply(sigs, function(sig) {
    sub <- df[df$signature_name == sig, , drop = FALSE]
    v_case <- as.numeric(sub$TotalScore[sub$group == case_label])
    v_ctrl <- as.numeric(sub$TotalScore[sub$group == ctrl_label])
    wt <- stats::wilcox.test(v_case, v_ctrl, exact = FALSE)
    med_case <- stats::median(v_case)
    med_ctrl <- stats::median(v_ctrl)
    data.frame(
      dataset = as.character(sub$dataset[1]),
      signature_name = sig,
      n_cases = as.integer(length(v_case)),
      n_controls = as.integer(length(v_ctrl)),
      median_case = med_case,
      median_ctrl = med_ctrl,
      diff_median = med_case - med_ctrl,
      wilcox_p = as.numeric(wt$p.value),
      wilcox_fdr = NA_real_,
      geneset_source = as.character(sub$geneset_source[1]),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$wilcox_fdr <- stats::p.adjust(out$wilcox_p, method = "BH")
  out
}

main <- function() {
  scratch_root <- get_scratch_root()
  m1_dir <- file.path(scratch_root, "intermediates", "m1")
  results_dir <- file.path(repo_root, "results")

  # 1. Merge model diagnostics cleanly
  diag_cov <- read_tsv_strict(file.path(m1_dir, "m1_model_diagnostics_covid.tsv"))
  diag_ms <- read_tsv_strict(file.path(m1_dir, "m1_model_diagnostics_ms.tsv"))
  diag_all <- rbind(diag_cov, diag_ms)
  write_tsv_strict(diag_all, file.path(results_dir, "m1_model_diagnostics.tsv"))

  # 2. Intersect filterByExpr-tested HGNC symbols for common_universe
  de_cov <- read_tsv_strict(file.path(m1_dir, "m1_de_covid_raw.tsv"))
  de_ms <- read_tsv_strict(file.path(m1_dir, "m1_de_ms_primary_raw.tsv"))

  common_universe <- sort(intersect(de_cov$gene_symbol, de_ms$gene_symbol))
  message("[m1_pathway] Tested genes: COVID=", nrow(de_cov), ", MS_primary=", nrow(de_ms), ", common_universe=", length(common_universe))
  if (length(common_universe) < 5000L) {
    stop("Unexpectedly small common_universe: ", length(common_universe))
  }

  de_cov$in_common_universe <- de_cov$gene_symbol %in% common_universe
  de_ms$in_common_universe <- de_ms$gene_symbol %in% common_universe
  write_tsv_strict(de_cov, file.path(results_dir, "m1_de_covid.tsv"))
  write_tsv_strict(de_ms, file.path(results_dir, "m1_de_ms_primary.tsv"))

  # 3. Common-universe fgseaMultilevel
  fg_bundle <- get_fgsea_immune_pathways()
  fg_cov <- run_common_fgsea(de_cov, common_universe, fg_bundle, "COVID19_EMTAB10026", "covid_primary")
  fg_ms <- run_common_fgsea(de_ms, common_universe, fg_bundle, "MS_GSE144744", "ms_primary")
  write_tsv_strict(fg_cov, file.path(results_dir, "m1_fgsea_covid.tsv"))
  write_tsv_strict(fg_ms, file.path(results_dir, "m1_fgsea_ms_primary.tsv"))

  # 4. Donor-level singscore Wilcoxon + BH FDR summary
  ss_cov <- read_tsv_strict(file.path(results_dir, "m1_singscore_covid.tsv"))
  ss_ms <- read_tsv_strict(file.path(results_dir, "m1_singscore_ms_primary.tsv"))
  sum_cov <- summarize_singscore_dataset(ss_cov, case_label = "COVID", ctrl_label = "CTRL")
  sum_ms <- summarize_singscore_dataset(ss_ms, case_label = "MS2", ctrl_label = "HI2")
  ss_summary <- rbind(sum_cov, sum_ms)
  write_tsv_strict(ss_summary, file.path(results_dir, "m1_singscore_summary.tsv"))

  message("[m1_pathway] Completed common-universe DE annotation, fgsea, and singscore summary.")
}

main()
