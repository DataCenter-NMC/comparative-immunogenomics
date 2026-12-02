#!/usr/bin/env Rscript
# M4: Cross-Disease Comparison on Common Universes, Targeted Leave-One-Donor-Out (LODO)
# Stability, and 4 Mandatory Sensitivity Analyses.
# NOTE:
# - Never derive logFC standard errors via abs(logFC) / sqrt(F).
# - Never infer disease specificity from sig-vs-NS or classify NS as demonstrated null.
# - Never treat correlated genes as independent observations.
# - Never describe MS1 (previously treated RRMS) as treatment-naive.

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(parallel)
})

repo_root <- Sys.getenv("REPO_ROOT", unset = "/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics")
source(file.path(repo_root, "R", "common", "io_schemas.R"))
source(file.path(repo_root, "R", "common", "edgeR_utils.R"))
source(file.path(repo_root, "R", "common", "genesets.R"))

read_pseudobulk_counts <- function(counts_path) {
  if (grepl("\\.gz$", counts_path)) {
    dt <- data.table::fread(
      cmd = paste("gzip -dc", shQuote(counts_path)),
      sep = "\t",
      header = TRUE,
      data.table = FALSE,
      check.names = FALSE
    )
  } else {
    dt <- data.table::fread(
      counts_path,
      sep = "\t",
      header = TRUE,
      data.table = FALSE,
      check.names = FALSE
    )
  }
  genes <- as.character(dt[[1]])
  stopifnot(!anyDuplicated(genes))
  mat <- as.matrix(dt[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- genes
  mat
}

classify_four_way <- function(effect_a, fdr_a, effect_b, fdr_b, alpha = 0.05) {
  sig_a <- !is.na(fdr_a) & (fdr_a < alpha)
  sig_b <- !is.na(fdr_b) & (fdr_b < alpha)
  same_dir <- (effect_a * effect_b) > 0
  cat_vec <- rep("unresolved", length(effect_a))
  both_sig <- sig_a & sig_b
  cat_vec[both_sig & same_dir] <- "supported_shared"
  cat_vec[both_sig & !same_dir] <- "supported_divergent"
  one_sig <- xor(sig_a, sig_b)
  cat_vec[one_sig] <- "condition_enriched_candidate"
  list(same_direction = same_dir, category = cat_vec)
}

run_cross_disease_comparisons <- function(results_dir, m4_dir) {
  message("[m4] 1/3 Running cross-disease gene and pathway comparisons on common universes...")

  # --- 1A. Genes on common tested universe (in_common_universe == TRUE) ---
  de_cov <- read_tsv_strict(file.path(results_dir, "m1_de_covid.tsv"))
  de_ms <- read_tsv_strict(file.path(results_dir, "m1_de_ms_primary.tsv"))

  in_cov <- tolower(as.character(de_cov$in_common_universe)) %in% c("true", "t", "1")
  in_ms <- tolower(as.character(de_ms$in_common_universe)) %in% c("true", "t", "1")
  de_cov_u <- de_cov[in_cov, , drop = FALSE]
  de_ms_u <- de_ms[in_ms, , drop = FALSE]

  common_genes <- sort(intersect(de_cov_u$gene_symbol, de_ms_u$gene_symbol))
  stopifnot(length(common_genes) == nrow(de_cov_u), length(common_genes) == nrow(de_ms_u))

  idx_c <- match(common_genes, de_cov_u$gene_symbol)
  idx_m <- match(common_genes, de_ms_u$gene_symbol)

  lfc_c <- as.numeric(de_cov_u$logFC[idx_c])
  f_c <- as.numeric(de_cov_u$F[idx_c])
  fdr_c <- as.numeric(de_cov_u$FDR[idx_c])
  lfc_m <- as.numeric(de_ms_u$logFC[idx_m])
  f_m <- as.numeric(de_ms_u$F[idx_m])
  fdr_m <- as.numeric(de_ms_u$FDR[idx_m])

  cls_g <- classify_four_way(lfc_c, fdr_c, lfc_m, fdr_m, alpha = 0.05)

  genes_df <- data.frame(
    gene_symbol = common_genes,
    logFC_covid = lfc_c,
    F_covid = f_c,
    FDR_covid = fdr_c,
    logFC_ms = lfc_m,
    F_ms = f_m,
    FDR_ms = fdr_m,
    same_direction = cls_g$same_direction,
    category = cls_g$category,
    stringsAsFactors = FALSE
  )
  genes_df <- genes_df[order(genes_df$FDR_covid, genes_df$FDR_ms, genes_df$gene_symbol), , drop = FALSE]
  rownames(genes_df) <- NULL
  write_tsv_strict(genes_df, file.path(results_dir, "m4_cross_disease_genes.tsv"))

  # Descriptive gene concordance (no gene-independence p-values)
  rho_all <- suppressWarnings(stats::cor(genes_df$logFC_covid, genes_df$logFC_ms, method = "spearman", use = "complete.obs"))
  sig_cov_mask <- genes_df$FDR_covid < 0.05
  rho_sig_cov <- if (sum(sig_cov_mask) >= 10L) {
    suppressWarnings(stats::cor(genes_df$logFC_covid[sig_cov_mask], genes_df$logFC_ms[sig_cov_mask], method = "spearman"))
  } else {
    NA_real_
  }

  # --- 1B. Pathways on common tested universe ---
  fg_cov <- read_tsv_strict(file.path(results_dir, "m1_fgsea_covid.tsv"))
  fg_ms <- read_tsv_strict(file.path(results_dir, "m1_fgsea_ms_primary.tsv"))

  pw_m <- merge(
    fg_cov[, c("pathway_id", "collection", "universe_size", "NES", "padj")],
    fg_ms[, c("pathway_id", "collection", "universe_size", "NES", "padj")],
    by = c("pathway_id", "collection"),
    suffixes = c("_covid", "_ms"),
    all = FALSE
  )
  stopifnot(nrow(pw_m) > 0L)
  stopifnot(all(pw_m$universe_size_covid == pw_m$universe_size_ms))

  cls_p <- classify_four_way(pw_m$NES_covid, pw_m$padj_covid, pw_m$NES_ms, pw_m$padj_ms, alpha = 0.05)

  pw_df <- data.frame(
    pathway_id = as.character(pw_m$pathway_id),
    collection = as.character(pw_m$collection),
    universe_size = as.integer(pw_m$universe_size_covid),
    NES_covid = as.numeric(pw_m$NES_covid),
    padj_covid = as.numeric(pw_m$padj_covid),
    NES_ms = as.numeric(pw_m$NES_ms),
    padj_ms = as.numeric(pw_m$padj_ms),
    same_direction = cls_p$same_direction,
    category = cls_p$category,
    stringsAsFactors = FALSE
  )
  pw_df <- pw_df[order(pmin(pw_df$padj_covid, pw_df$padj_ms), pw_df$pathway_id), , drop = FALSE]
  rownames(pw_df) <- NULL
  write_tsv_strict(pw_df, file.path(results_dir, "m4_cross_disease_pathways.tsv"))

  rho_pw <- suppressWarnings(stats::cor(pw_df$NES_covid, pw_df$NES_ms, method = "spearman", use = "complete.obs"))

  # Save descriptive summary table in scratch intermediates/m4
  g_tab <- table(factor(genes_df$category, levels = c("supported_shared", "supported_divergent", "condition_enriched_candidate", "unresolved")))
  p_tab <- table(factor(pw_df$category, levels = c("supported_shared", "supported_divergent", "condition_enriched_candidate", "unresolved")))
  sum_df <- data.frame(
    level = c("genes_common_universe", "pathways_common_universe"),
    n_total = c(nrow(genes_df), nrow(pw_df)),
    supported_shared = c(as.integer(g_tab["supported_shared"]), as.integer(p_tab["supported_shared"])),
    supported_divergent = c(as.integer(g_tab["supported_divergent"]), as.integer(p_tab["supported_divergent"])),
    condition_enriched_candidate = c(as.integer(g_tab["condition_enriched_candidate"]), as.integer(p_tab["condition_enriched_candidate"])),
    unresolved = c(as.integer(g_tab["unresolved"]), as.integer(p_tab["unresolved"])),
    spearman_rho_all = c(as.numeric(rho_all), as.numeric(rho_pw)),
    spearman_rho_covid_sig = c(as.numeric(rho_sig_cov), NA_real_),
    quadrant_pos_pos = c(sum(genes_df$logFC_covid > 0 & genes_df$logFC_ms > 0), sum(pw_df$NES_covid > 0 & pw_df$NES_ms > 0)),
    quadrant_pos_neg = c(sum(genes_df$logFC_covid > 0 & genes_df$logFC_ms < 0), sum(pw_df$NES_covid > 0 & pw_df$NES_ms < 0)),
    quadrant_neg_pos = c(sum(genes_df$logFC_covid < 0 & genes_df$logFC_ms > 0), sum(pw_df$NES_covid < 0 & pw_df$NES_ms > 0)),
    quadrant_neg_neg = c(sum(genes_df$logFC_covid < 0 & genes_df$logFC_ms < 0), sum(pw_df$NES_covid < 0 & pw_df$NES_ms < 0)),
    stringsAsFactors = FALSE
  )
  write_tsv_strict(sum_df, file.path(m4_dir, "m4_cross_disease_summary.tsv"))

  message(sprintf(
    "[m4] Cross-disease genes (n=%d): shared=%d, divergent=%d, candidate=%d, unresolved=%d, Spearman rho=%.3f",
    nrow(genes_df), g_tab["supported_shared"], g_tab["supported_divergent"],
    g_tab["condition_enriched_candidate"], g_tab["unresolved"], rho_all
  ))
  message(sprintf(
    "[m4] Cross-disease pathways (n=%d): shared=%d, divergent=%d, candidate=%d, unresolved=%d, Spearman rho=%.3f",
    nrow(pw_df), p_tab["supported_shared"], p_tab["supported_divergent"],
    p_tab["condition_enriched_candidate"], p_tab["unresolved"], rho_pw
  ))

  list(common_genes = common_genes, genes_df = genes_df, pw_df = pw_df)
}

compute_lodo_singscore_dataset <- function(ss_df, dataset_label, case_label, ctrl_label) {
  sigs <- unique(ss_df$signature_name)
  donors <- unique(ss_df$donor_id)
  rows <- lapply(sigs, function(sig) {
    sub <- ss_df[ss_df$signature_name == sig, , drop = FALSE]
    full_diff <- stats::median(sub$TotalScore[sub$group == case_label]) -
      stats::median(sub$TotalScore[sub$group == ctrl_label])

    fold_diffs <- vapply(donors, function(d) {
      keep <- sub$donor_id != d
      stats::median(sub$TotalScore[keep & sub$group == case_label]) -
        stats::median(sub$TotalScore[keep & sub$group == ctrl_label])
    }, FUN.VALUE = numeric(1))

    n_flips <- sum((fold_diffs * full_diff) <= 0)
    data.frame(
      dataset = dataset_label,
      signature_or_pathway = sig,
      metric_type = "singscore_diff",
      full_diff = as.numeric(full_diff),
      lodo_min_diff = min(fold_diffs),
      lodo_median_diff = stats::median(fold_diffs),
      lodo_max_diff = max(fold_diffs),
      n_donors_tested = as.integer(length(donors)),
      n_sign_flips = as.integer(n_flips),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

run_lodo_fgsea_fold <- function(
    donor_idx,
    counts_mat,
    donors_df,
    formula_obj,
    case_coef_name,
    ctrl_coef_name,
    common_universe,
    fg_bundle,
    prioritized_pathways) {
  sub_donors <- donors_df[-donor_idx, , drop = FALSE]
  sub_donors <- droplevels(sub_donors)
  # Re-standardize age_z inside fold
  sub_donors$age_z <- as.numeric(scale(sub_donors$age_num))
  sub_counts <- counts_mat[, sub_donors$donor_id, drop = FALSE]

  design <- stats::model.matrix(formula_obj, data = sub_donors)
  colnames(design) <- make.names(colnames(design))
  qr_d <- qr(design)
  if (qr_d$rank < ncol(design) || (nrow(design) - qr_d$rank) <= 0L) {
    stop("Rank deficiency in LODO fold dropping donor ", sub_donors$donor_id[1], " (idx=", donor_idx, ")")
  }

  contrast_vec <- rep(0, ncol(design))
  names(contrast_vec) <- colnames(design)
  contrast_vec[case_coef_name] <- 1
  contrast_vec[ctrl_coef_name] <- -1

  de_res <- run_edger_ql_de(
    counts_mat = sub_counts,
    design = design,
    group_vec = sub_donors$group,
    contrast_vec = contrast_vec
  )
  tab <- de_res$de_table
  tab_u <- tab[tab$gene_symbol %in% common_universe, , drop = FALSE]
  stats_vec <- sign(as.numeric(tab_u$logFC)) * sqrt(pmax(0, as.numeric(tab_u$F)))
  names(stats_vec) <- tab_u$gene_symbol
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
  nes_vec <- rep(NA_real_, length(prioritized_pathways))
  names(nes_vec) <- prioritized_pathways
  m_idx <- match(prioritized_pathways, res_df$pathway)
  ok <- !is.na(m_idx)
  nes_vec[ok] <- as.numeric(res_df$NES[m_idx[ok]])
  nes_vec
}

run_targeted_lodo <- function(m1_dir, results_dir, common_genes, n_cores) {
  message("[m4] 2/3 Running targeted Leave-One-Donor-Out (LODO) checks...")

  # A. All 10 singscore signatures in both datasets
  ss_cov <- read_tsv_strict(file.path(results_dir, "m1_singscore_covid.tsv"))
  ss_ms <- read_tsv_strict(file.path(results_dir, "m1_singscore_ms_primary.tsv"))
  lodo_ss_cov <- compute_lodo_singscore_dataset(ss_cov, "COVID19_EMTAB10026", "COVID", "CTRL")
  lodo_ss_ms <- compute_lodo_singscore_dataset(ss_ms, "MS_GSE144744", "MS2", "HI2")

  # B. Prioritized pathways across supported_shared, supported_divergent, condition_enriched_candidate
  prioritized_pathways <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_COMPLEMENT",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
    "REACTOME_NEUTROPHIL_DEGRANULATION"
  )

  fg_bundle <- get_fgsea_immune_pathways()
  fg_cov <- read_tsv_strict(file.path(results_dir, "m1_fgsea_covid.tsv"))
  fg_ms <- read_tsv_strict(file.path(results_dir, "m1_fgsea_ms_primary.tsv"))

  # MS Primary LODO (22 donors)
  ms_counts <- read_pseudobulk_counts(file.path(m1_dir, "ms_whole_pbmc_counts.tsv.gz"))
  ms_donors_all <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  is_prim <- tolower(as.character(ms_donors_all$is_primary_ms)) %in% c("true", "t", "1")
  ms_donors <- ms_donors_all[is_prim, , drop = FALSE]
  ms_counts <- ms_counts[, ms_donors$donor_id, drop = FALSE]
  ms_donors$group <- factor(ms_donors$group, levels = c("HI2", "MS2"))
  ms_donors$exp_name <- factor(ms_donors$exp_name)
  ms_donors$age_num <- as.numeric(ms_donors$age_sampling)

  message("[m4] Running MS primary LODO fgsea across ", nrow(ms_donors), " donors (cores=", n_cores, ")...")
  ms_folds <- parallel::mclapply(
    seq_len(nrow(ms_donors)),
    function(i) {
      run_lodo_fgsea_fold(
        donor_idx = i,
        counts_mat = ms_counts,
        donors_df = ms_donors,
        formula_obj = ~ 0 + group + age_z + exp_name,
        case_coef_name = "groupMS2",
        ctrl_coef_name = "groupHI2",
        common_universe = common_genes,
        fg_bundle = fg_bundle,
        prioritized_pathways = prioritized_pathways
      )
    },
    mc.cores = min(n_cores, nrow(ms_donors))
  )
  bad_ms <- vapply(ms_folds, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
  if (any(bad_ms)) stop("MS LODO fold(s) failed: ", paste(which(bad_ms), collapse = ", "))
  ms_nes_mat <- do.call(rbind, ms_folds)
  stopifnot(nrow(ms_nes_mat) == nrow(ms_donors), ncol(ms_nes_mat) == length(prioritized_pathways))

  lodo_fg_ms <- do.call(rbind, lapply(seq_along(prioritized_pathways), function(j) {
    pw <- prioritized_pathways[j]
    full_nes <- as.numeric(fg_ms$NES[match(pw, fg_ms$pathway_id)])
    vals <- as.numeric(ms_nes_mat[, j])
    vals <- vals[is.finite(vals)]
    data.frame(
      dataset = "MS_GSE144744",
      signature_or_pathway = pw,
      metric_type = "fgsea_nes",
      full_diff = full_nes,
      lodo_min_diff = min(vals),
      lodo_median_diff = stats::median(vals),
      lodo_max_diff = max(vals),
      n_donors_tested = as.integer(length(vals)),
      n_sign_flips = as.integer(sum((vals * full_nes) <= 0)),
      stringsAsFactors = FALSE
    )
  }))

  # COVID-19 LODO (104 donors)
  cov_counts <- read_pseudobulk_counts(file.path(m1_dir, "covid_whole_pbmc_counts.tsv.gz"))
  cov_donors <- read_tsv_strict(file.path(m1_dir, "covid_whole_pbmc_donors.tsv"))
  cov_counts <- cov_counts[, cov_donors$donor_id, drop = FALSE]
  cov_donors$group <- factor(cov_donors$group, levels = c("CTRL", "COVID"))
  cov_donors$sex <- factor(cov_donors$sex)
  cov_donors$site <- factor(cov_donors$site)
  cov_donors$age_num <- as.numeric(cov_donors$age_mid)

  message("[m4] Running COVID-19 LODO fgsea across ", nrow(cov_donors), " donors (cores=", n_cores, ")...")
  cov_folds <- parallel::mclapply(
    seq_len(nrow(cov_donors)),
    function(i) {
      run_lodo_fgsea_fold(
        donor_idx = i,
        counts_mat = cov_counts,
        donors_df = cov_donors,
        formula_obj = ~ 0 + group + sex + age_z + site,
        case_coef_name = "groupCOVID",
        ctrl_coef_name = "groupCTRL",
        common_universe = common_genes,
        fg_bundle = fg_bundle,
        prioritized_pathways = prioritized_pathways
      )
    },
    mc.cores = min(n_cores, nrow(cov_donors))
  )
  bad_cov <- vapply(cov_folds, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
  if (any(bad_cov)) stop("COVID LODO fold(s) failed: ", paste(which(bad_cov), collapse = ", "))
  cov_nes_mat <- do.call(rbind, cov_folds)
  stopifnot(nrow(cov_nes_mat) == nrow(cov_donors), ncol(cov_nes_mat) == length(prioritized_pathways))

  lodo_fg_cov <- do.call(rbind, lapply(seq_along(prioritized_pathways), function(j) {
    pw <- prioritized_pathways[j]
    full_nes <- as.numeric(fg_cov$NES[match(pw, fg_cov$pathway_id)])
    vals <- as.numeric(cov_nes_mat[, j])
    vals <- vals[is.finite(vals)]
    data.frame(
      dataset = "COVID19_EMTAB10026",
      signature_or_pathway = pw,
      metric_type = "fgsea_nes",
      full_diff = full_nes,
      lodo_min_diff = min(vals),
      lodo_median_diff = stats::median(vals),
      lodo_max_diff = max(vals),
      n_donors_tested = as.integer(length(vals)),
      n_sign_flips = as.integer(sum((vals * full_nes) <= 0)),
      stringsAsFactors = FALSE
    )
  }))

  lodo_all <- rbind(lodo_ss_cov, lodo_ss_ms, lodo_fg_cov, lodo_fg_ms)
  rownames(lodo_all) <- NULL
  write_tsv_strict(lodo_all, file.path(results_dir, "m4_lodo_signatures.tsv"))
  message("[m4] LODO complete: rows=", nrow(lodo_all), ", total sign flips=", sum(lodo_all$n_sign_flips))
  lodo_all
}

run_single_sensitivity <- function(
    sensitivity_id,
    dataset_label,
    comparison_id,
    counts_mat,
    donors_df,
    group_col,
    case_label,
    ctrl_label,
    formula_obj,
    design_formula_str,
    covariate_notes,
    summary_notes,
    primary_de_df,
    fg_bundle,
    m4_dir) {
  sub_df <- donors_df[donors_df[[group_col]] %in% c(ctrl_label, case_label), , drop = FALSE]
  sub_df <- droplevels(sub_df)
  sub_df$grp_sens <- factor(as.character(sub_df[[group_col]]), levels = c(ctrl_label, case_label))
  sub_counts <- counts_mat[, sub_df$donor_id, drop = FALSE]

  design <- stats::model.matrix(formula_obj, data = sub_df)
  colnames(design) <- make.names(colnames(design))

  case_col <- paste0("grp_sens", make.names(case_label))
  ctrl_col <- paste0("grp_sens", make.names(ctrl_label))
  stopifnot(case_col %in% colnames(design), ctrl_col %in% colnames(design))
  contrast_vec <- rep(0, ncol(design))
  names(contrast_vec) <- colnames(design)
  contrast_vec[case_col] <- 1
  contrast_vec[ctrl_col] <- -1

  diag_df <- check_design_diagnostics(
    design = design,
    group_vec = sub_df$grp_sens,
    dataset = dataset_label,
    analysis_id = comparison_id,
    design_formula_str = design_formula_str,
    case_label = case_label,
    ctrl_label = ctrl_label,
    contrast_vec = contrast_vec,
    true_biological_pairing = FALSE,
    covariate_notes = covariate_notes
  )

  model_row <- data.frame(
    sensitivity_id = sensitivity_id,
    dataset = diag_df$dataset,
    comparison = comparison_id,
    design_formula = diag_df$design_formula,
    n_cases = diag_df$n_cases,
    n_controls = diag_df$n_controls,
    n_coef = diag_df$n_coef,
    matrix_rank = diag_df$matrix_rank,
    is_full_rank = diag_df$is_full_rank,
    residual_df = diag_df$residual_df,
    disease_contrast_estimable = diag_df$disease_contrast_estimable,
    covariate_notes = diag_df$covariate_notes,
    stringsAsFactors = FALSE
  )

  feasible <- isTRUE(diag_df$is_full_rank) && isTRUE(diag_df$disease_contrast_estimable) && (diag_df$residual_df > 0L)
  if (!feasible) {
    stop("Sensitivity model infeasible or rank-deficient: ", comparison_id)
  }

  de_res <- run_edger_ql_de(
    counts_mat = sub_counts,
    design = design,
    group_vec = sub_df$grp_sens,
    contrast_vec = contrast_vec
  )
  de_tbl <- de_res$de_table
  write_tsv_strict(de_tbl, file.path(m4_dir, paste0(comparison_id, "_de.tsv")))

  # Also run fgsea on the sensitivity DE table for supplementary/Figure 3 use
  stats_vec <- sign(as.numeric(de_tbl$logFC)) * sqrt(pmax(0, as.numeric(de_tbl$F)))
  names(stats_vec) <- de_tbl$gene_symbol
  stats_vec <- sort(stats_vec[is.finite(stats_vec)], decreasing = TRUE)
  set.seed(20261202)
  fg_res <- as.data.frame(fgsea::fgseaMultilevel(
    pathways = fg_bundle$pathways,
    stats = stats_vec,
    minSize = 15,
    maxSize = 500,
    nproc = 1
  ))
  fg_res$leadingEdge <- vapply(fg_res$leadingEdge, serialize_list_col, FUN.VALUE = character(1))
  write_tsv_strict(fg_res, file.path(m4_dir, paste0(comparison_id, "_fgsea.tsv")))

  # Compare against primary DE
  shared_g <- intersect(de_tbl$gene_symbol, primary_de_df$gene_symbol)
  idx_s <- match(shared_g, de_tbl$gene_symbol)
  idx_p <- match(shared_g, primary_de_df$gene_symbol)
  rho <- suppressWarnings(stats::cor(de_tbl$logFC[idx_s], primary_de_df$logFC[idx_p], method = "spearman", use = "complete.obs"))

  sig_s <- de_tbl$gene_symbol[de_tbl$FDR < 0.05]
  sig_p <- primary_de_df$gene_symbol[primary_de_df$FDR < 0.05]
  union_len <- length(union(sig_s, sig_p))
  jaccard <- if (union_len > 0L) length(intersect(sig_s, sig_p)) / union_len else NA_real_

  sum_row <- data.frame(
    sensitivity_id = sensitivity_id,
    dataset = dataset_label,
    comparison = comparison_id,
    n_cases = diag_df$n_cases,
    n_controls = diag_df$n_controls,
    n_sig_fdr05 = as.integer(length(sig_s)),
    logFC_spearman_vs_primary = as.numeric(rho),
    sig_jaccard_vs_primary = as.numeric(jaccard),
    feasible = TRUE,
    notes = summary_notes,
    stringsAsFactors = FALSE
  )

  message(sprintf(
    "[m4] Sensitivity %-36s | cases=%2d ctrls=%2d | rank=%2d/%2d rdf=%3d | sig05=%4d | rho=%.3f | jaccard=%s",
    comparison_id, diag_df$n_cases, diag_df$n_controls,
    diag_df$matrix_rank, diag_df$n_coef, diag_df$residual_df,
    length(sig_s), rho, ifelse(is.na(jaccard), "NA", sprintf("%.3f", jaccard))
  ))

  list(model_row = model_row, sum_row = sum_row)
}

run_four_sensitivities <- function(m1_dir, results_dir, m4_dir) {
  message("[m4] 3/3 Running 4 mandatory sensitivity analyses...")

  fg_bundle <- get_fgsea_immune_pathways()
  prim_cov_de <- read_tsv_strict(file.path(results_dir, "m1_de_covid.tsv"))
  prim_ms_de <- read_tsv_strict(file.path(results_dir, "m1_de_ms_primary.tsv"))

  # Load COVID raw pseudobulk & donor metadata
  cov_counts <- read_pseudobulk_counts(file.path(m1_dir, "covid_whole_pbmc_counts.tsv.gz"))
  cov_donors <- read_tsv_strict(file.path(m1_dir, "covid_whole_pbmc_donors.tsv"))
  cov_counts <- cov_counts[, cov_donors$donor_id, drop = FALSE]
  cov_donors$sex <- factor(cov_donors$sex)
  cov_donors$site <- factor(cov_donors$site)
  cov_donors$age_mid_num <- as.numeric(cov_donors$age_mid)
  cov_donors$age_z <- as.numeric(scale(cov_donors$age_mid_num))

  # Load MS raw pseudobulk & donor metadata (includes MS1+MS2 and HI1+HI2)
  ms_counts <- read_pseudobulk_counts(file.path(m1_dir, "ms_whole_pbmc_counts.tsv.gz"))
  ms_donors <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  ms_counts <- ms_counts[, ms_donors$donor_id, drop = FALSE]

  ms_prim_mask <- tolower(as.character(ms_donors$is_primary_ms)) %in% c("true", "t", "1")
  ms_sec_mask <- tolower(as.character(ms_donors$is_secondary_ms)) %in% c("true", "t", "1")

  sens_results <- list()

  # --- Sensitivity 1: Adjusted vs Unadjusted (COVID + MS Primary) ---
  sens_results[[1]] <- run_single_sensitivity(
    sensitivity_id = "s1_adj_vs_unadj",
    dataset_label = "COVID19_EMTAB10026",
    comparison_id = "covid_unadjusted_vs_primary_adjusted",
    counts_mat = cov_counts,
    donors_df = cov_donors,
    group_col = "group",
    case_label = "COVID",
    ctrl_label = "CTRL",
    formula_obj = ~ 0 + grp_sens,
    design_formula_str = "~ 0 + group",
    covariate_notes = "Unadjusted COVID (81) vs CTRL (23) omitting sex, age_z, and site (contrast with primary adjusted model).",
    summary_notes = "Unadjusted COVID vs CTRL compared against covariate-adjusted covid_primary (~0+group+sex+age_z+site).",
    primary_de_df = prim_cov_de,
    fg_bundle = fg_bundle,
    m4_dir = m4_dir
  )

  ms_prim_df <- ms_donors[ms_prim_mask, , drop = FALSE]
  sens_results[[2]] <- run_single_sensitivity(
    sensitivity_id = "s1_adj_vs_unadj",
    dataset_label = "MS_GSE144744",
    comparison_id = "ms_primary_unadjusted_vs_adjusted",
    counts_mat = ms_counts,
    donors_df = ms_prim_df,
    group_col = "group",
    case_label = "MS2",
    ctrl_label = "HI2",
    formula_obj = ~ 0 + grp_sens,
    design_formula_str = "~ 0 + group",
    covariate_notes = "Unadjusted female-only treatment-naive MS2 (11) vs HI2 (11); sex excluded (constant female); contrasted with primary adjusted model (~0+group+age_z+exp_name).",
    summary_notes = "Unadjusted female-only treatment-naive MS2 vs HI2 compared against covariate-adjusted ms_primary (~0+group+age_z+exp_name).",
    primary_de_df = prim_ms_de,
    fg_bundle = fg_bundle,
    m4_dir = m4_dir
  )

  # --- Sensitivity 2: Combined RRMS (MS1+MS2 vs HI1+HI2) ---
  ms_comb_df <- ms_donors[ms_sec_mask, , drop = FALSE]
  stopifnot(nrow(ms_comb_df) == 41L)
  ms_comb_df$comb_group <- ifelse(ms_comb_df$group %in% c("MS1", "MS2"), "RRMS", "HI")
  ms_comb_df$sex <- factor(ms_comb_df$sex)
  ms_comb_df$exp_name <- factor(ms_comb_df$exp_name)
  ms_comb_df$age_z <- as.numeric(scale(as.numeric(ms_comb_df$age_sampling)))

  sens_results[[3]] <- run_single_sensitivity(
    sensitivity_id = "s2_ms_combined_rrms",
    dataset_label = "MS_GSE144744",
    comparison_id = "ms_combined_ms1_ms2_vs_hi1_hi2",
    counts_mat = ms_counts,
    donors_df = ms_comb_df,
    group_col = "comb_group",
    case_label = "RRMS",
    ctrl_label = "HI",
    formula_obj = ~ 0 + grp_sens + sex + age_z + exp_name,
    design_formula_str = "~ 0 + group + sex + age_z + exp_name",
    covariate_notes = "Combined RRMS (n=20: 11 treatment-naive MS2 + 9 previously treated MS1) vs healthy controls (n=21: 11 HI2 + 10 HI1); MS1 patients are previously treated (NEVER treatment-naive); exp_name absorbs V_10X (V2 vs V3) and cohort arm (RRMS_HI vs NAT_HI); every exp_name contains both RRMS and HI.",
    summary_notes = "Combined MS1+MS2 (n=20, including 9 previously treated MS1 patients) vs HI1+HI2 (n=21), adjusted for sex + age_z + exp_name, compared against treatment-naive female-only primary MS2 vs HI2.",
    primary_de_df = prim_ms_de,
    fg_bundle = fg_bundle,
    m4_dir = m4_dir
  )

  # --- Sensitivity 3: Female-Only COVID-19 ---
  cov_fem <- cov_donors[cov_donors$sex == "Female", , drop = FALSE]
  cov_fem$age_z <- as.numeric(scale(cov_fem$age_mid_num))
  cov_fem$site <- factor(cov_fem$site)

  sens_results[[4]] <- run_single_sensitivity(
    sensitivity_id = "s3_covid_female_only",
    dataset_label = "COVID19_EMTAB10026",
    comparison_id = "covid_female_only",
    counts_mat = cov_counts,
    donors_df = cov_fem,
    group_col = "group",
    case_label = "COVID",
    ctrl_label = "CTRL",
    formula_obj = ~ 0 + grp_sens + age_z + site,
    design_formula_str = "~ 0 + group + age_z + site",
    covariate_notes = "Female-only COVID-19 (38 COVID vs 12 CTRL); constant sex excluded; adjusted for age_z and site (Cambridge 12/6, Ncl 20/6, Sanger 6/0).",
    summary_notes = "Feasible female-only COVID-19 sensitivity (38 COVID vs 12 CTRL, sex excluded) compared against primary COVID-19 model.",
    primary_de_df = prim_cov_de,
    fg_bundle = fg_bundle,
    m4_dir = m4_dir
  )

  # --- Sensitivity 4: COVID-19 Severity Stratification ---
  cov_sev <- cov_donors
  cov_sev$sev_bin <- ifelse(
    cov_sev$status_summary %in% c("Mild", "Moderate"), "Mild_Moderate",
    ifelse(cov_sev$status_summary %in% c("Severe", "Critical"), "Severe_Critical", "CTRL")
  )

  # 4A. Mild/Moderate vs CTRL
  cov_mm <- cov_sev[cov_sev$sev_bin %in% c("Mild_Moderate", "CTRL"), , drop = FALSE]
  cov_mm$age_z <- as.numeric(scale(cov_mm$age_mid_num))
  sens_results[[5]] <- run_single_sensitivity(
    sensitivity_id = "s4_covid_severity_stratified",
    dataset_label = "COVID19_EMTAB10026",
    comparison_id = "covid_severity_mild_moderate_vs_ctrl",
    counts_mat = cov_counts,
    donors_df = cov_mm,
    group_col = "sev_bin",
    case_label = "Mild_Moderate",
    ctrl_label = "CTRL",
    formula_obj = ~ 0 + grp_sens + sex + age_z + site,
    design_formula_str = "~ 0 + group + sex + age_z + site",
    covariate_notes = "COVID-19 Mild (23) + Moderate (30) vs CTRL (23); adjusted for sex, age_z, and site (Sanger 6/0 absorbed by siteSanger).",
    summary_notes = "Feasible COVID-19 severity stratum: Mild/Moderate (53) vs CTRL (23) compared against primary COVID-19 model.",
    primary_de_df = prim_cov_de,
    fg_bundle = fg_bundle,
    m4_dir = m4_dir
  )

  # 4B. Severe/Critical vs CTRL
  cov_sc <- cov_sev[cov_sev$sev_bin %in% c("Severe_Critical", "CTRL"), , drop = FALSE]
  cov_sc$age_z <- as.numeric(scale(cov_sc$age_mid_num))
  sens_results[[6]] <- run_single_sensitivity(
    sensitivity_id = "s4_covid_severity_stratified",
    dataset_label = "COVID19_EMTAB10026",
    comparison_id = "covid_severity_severe_critical_vs_ctrl",
    counts_mat = cov_counts,
    donors_df = cov_sc,
    group_col = "sev_bin",
    case_label = "Severe_Critical",
    ctrl_label = "CTRL",
    formula_obj = ~ 0 + grp_sens + sex + age_z + site,
    design_formula_str = "~ 0 + group + sex + age_z + site",
    covariate_notes = "COVID-19 Severe (13) + Critical (15) vs CTRL (23); adjusted for sex, age_z, and site (Sanger 5/0 absorbed by siteSanger).",
    summary_notes = "Feasible COVID-19 severity stratum: Severe/Critical (28) vs CTRL (23) compared against primary COVID-19 model.",
    primary_de_df = prim_cov_de,
    fg_bundle = fg_bundle,
    m4_dir = m4_dir
  )

  # 4C. Severe/Critical vs Mild/Moderate (within-case progression)
  cov_sm <- cov_sev[cov_sev$sev_bin %in% c("Severe_Critical", "Mild_Moderate"), , drop = FALSE]
  cov_sm$age_z <- as.numeric(scale(cov_sm$age_mid_num))
  sens_results[[7]] <- run_single_sensitivity(
    sensitivity_id = "s4_covid_severity_stratified",
    dataset_label = "COVID19_EMTAB10026",
    comparison_id = "covid_severity_severe_critical_vs_mild_moderate",
    counts_mat = cov_counts,
    donors_df = cov_sm,
    group_col = "sev_bin",
    case_label = "Severe_Critical",
    ctrl_label = "Mild_Moderate",
    formula_obj = ~ 0 + grp_sens + sex + age_z + site,
    design_formula_str = "~ 0 + group + sex + age_z + site",
    covariate_notes = "COVID-19 within-case severity progression: Severe/Critical (28) vs Mild/Moderate (53); all 3 sites (Cambridge, Ncl, Sanger) contain both severity strata.",
    summary_notes = "Feasible COVID-19 within-case severity contrast: Severe/Critical (28) vs Mild/Moderate (53); Spearman rho vs primary reflects alignment of severity progression with acute COVID vs CTRL response.",
    primary_de_df = prim_cov_de,
    fg_bundle = fg_bundle,
    m4_dir = m4_dir
  )

  models_df <- do.call(rbind, lapply(sens_results, `[[`, "model_row"))
  summary_df <- do.call(rbind, lapply(sens_results, `[[`, "sum_row"))
  rownames(models_df) <- NULL
  rownames(summary_df) <- NULL

  write_tsv_strict(models_df, file.path(results_dir, "m4_sensitivity_models.tsv"))
  write_tsv_strict(summary_df, file.path(results_dir, "m4_sensitivity_summary.tsv"))
  message("[m4] 4 mandatory sensitivity analyses complete.")
}

main <- function() {
  scratch_root <- get_scratch_root()
  m1_dir <- file.path(scratch_root, "intermediates", "m1")
  m4_dir <- file.path(scratch_root, "intermediates", "m4")
  results_dir <- file.path(repo_root, "results")
  if (!dir.exists(m4_dir)) dir.create(m4_dir, recursive = TRUE, showWarnings = FALSE)

  n_cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "4")))
  if (is.na(n_cores) || n_cores < 1L) n_cores <- 4L

  cross_res <- run_cross_disease_comparisons(results_dir, m4_dir)
  run_targeted_lodo(m1_dir, results_dir, cross_res$common_genes, n_cores = n_cores)
  run_four_sensitivities(m1_dir, results_dir, m4_dir)
  message("[m4] All M4 deliverables written successfully.")
}

main()
