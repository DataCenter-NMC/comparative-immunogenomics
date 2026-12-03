#!/usr/bin/env Rscript
# V2-M2: Fine-Grained MS Cellular Characterization (GSE144744)
# Executes taxonomy verification, whole-PBMC & multi-cluster parent-lineage CLR composition,
# eligible subcluster pseudobulk DE (primary MS2 vs HI2; secondary MS1+MS2 vs HI1+HI2),
# fgseaMultilevel + CAMERA (70-pathway panel), donor-level UCell + singscore models,
# and broad-vs-fine comparison strictly following V2_PROTOCOL.md §3 and SPEC.md §4.3.

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(singscore)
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
source(file.path(script_dir, "common", "v2_utils.R"))

CLR_PSEUDOCOUNT <- 0.5
MIN_CELLS_THRESHOLD <- 30L
MIN_DONORS_PER_GROUP <- 5L

# Strictly multi-cluster parent lineages (K_parent >= 2) per SPEC.md §3.2.2
MULTI_CLUSTER_PARENT_LINEAGES <- c("CD4_T", "CD8_T", "NK", "Classical_Mono")

build_ms_safe_design <- function(meta_df, scope_id) {
  df <- as.data.frame(meta_df)
  if (scope_id == "primary") {
    # Strictly female-only MS2 vs HI2: sex MUST be excluded
    res <- build_safe_design(
      meta_df = df,
      group_col = "group_bin",
      case_label = "MS2",
      ctrl_label = "HI2",
      covariates = c("age_sampling", "exp_name"),
      numeric_cols = c("age_sampling")
    )
    if (!"exp_name" %in% res$kept_covariates || (nrow(res$design) - qr(res$design)$rank) < 2L) {
      res2 <- build_safe_design(
        meta_df = df,
        group_col = "group_bin",
        case_label = "MS2",
        ctrl_label = "HI2",
        covariates = c("age_sampling", "V_10X"),
        numeric_cols = c("age_sampling")
      )
      res2$notes <- paste("sex excluded (female-only MS2 vs HI2); exp_name fallback to V_10X;", res2$notes)
      res <- res2
    } else {
      res$notes <- paste("sex excluded (female-only MS2 vs HI2); true_biological_pairing=FALSE;", res$notes)
    }
    return(list(res = res, case_lbl = "MS2", ctrl_lbl = "HI2"))
  } else {
    # Secondary MS1+MS2 vs HI1+HI2 (MS1 explicitly labeled previously treated RRMS)
    res <- build_safe_design(
      meta_df = df,
      group_col = "group_bin",
      case_label = "RRMS_Comb",
      ctrl_label = "HI_Comb",
      covariates = c("sex", "age_sampling", "exp_name"),
      numeric_cols = c("age_sampling")
    )
    if (!"exp_name" %in% res$kept_covariates || (nrow(res$design) - qr(res$design)$rank) < 2L) {
      res2 <- build_safe_design(
        meta_df = df,
        group_col = "group_bin",
        case_label = "RRMS_Comb",
        ctrl_label = "HI_Comb",
        covariates = c("sex", "age_sampling", "V_10X"),
        numeric_cols = c("age_sampling")
      )
      res2$notes <- paste(
        "Secondary sensitivity (MS1 previously treated + MS2 naive vs HI1+HI2); exp_name fallback to V_10X;",
        res2$notes
      )
      res <- res2
    } else {
      res$notes <- paste(
        "Secondary sensitivity (MS1 previously treated + MS2 naive vs HI1+HI2); true_biological_pairing=FALSE;",
        res$notes
      )
    }
    return(list(res = res, case_lbl = "RRMS_Comb", ctrl_lbl = "HI_Comb"))
  }
}

fit_clr_lm_safe <- function(sub_df, clr_col, scope_id) {
  d <- as.data.frame(sub_df)
  d <- d[!is.na(d[[clr_col]]) & is.finite(as.numeric(d[[clr_col]])), , drop = FALSE]
  d <- droplevels(d)
  if (scope_id == "primary") {
    case_lbl <- "MS2"
    ctrl_lbl <- "HI2"
    covs <- c("age_sampling", "exp_name")
  } else {
    case_lbl <- "RRMS_Comb"
    ctrl_lbl <- "HI_Comb"
    covs <- c("sex", "age_sampling", "exp_name")
  }
  d$group_bin <- factor(as.character(d$group_bin), levels = c(ctrl_lbl, case_lbl))
  vals <- as.numeric(d[[clr_col]])
  if (length(vals) < 4L || stats::sd(vals) <= 1e-12) {
    return(list(est = 0.0, se = NA_real_, p = NA_real_))
  }

  kept <- character(0L)
  for (cv in covs) {
    if (!cv %in% colnames(d)) next
    v <- d[[cv]]
    if (cv == "age_sampling") {
      nv <- suppressWarnings(as.numeric(v))
      if (sum(is.finite(nv)) == nrow(d) && stats::sd(nv) > 1e-12) {
        d[[cv]] <- as.numeric(scale(nv))
        kept <- c(kept, cv)
      }
    } else {
      fac <- droplevels(factor(as.character(v)))
      if (nlevels(fac) >= 2L && !any(is.na(fac))) {
        d[[cv]] <- fac
        kept <- c(kept, cv)
      }
    }
  }

  repeat {
    f_str <- if (length(kept) == 0L) paste(clr_col, "~ group_bin") else paste(clr_col, "~ group_bin +", paste(kept, collapse = " + "))
    des <- stats::model.matrix(stats::as.formula(sub(paste0("^", clr_col, " "), "", f_str)), data = d)
    if (qr(des)$rank == ncol(des) && (nrow(des) - qr(des)$rank) >= 2L) {
      fit <- stats::lm(stats::as.formula(f_str), data = d)
      sm <- summary(fit)$coefficients
      c_row <- paste0("group_bin", case_lbl)
      if (c_row %in% rownames(sm) && is.finite(sm[c_row, "Estimate"])) {
        return(list(
          est = as.numeric(sm[c_row, "Estimate"]),
          se = as.numeric(sm[c_row, "Std. Error"]),
          p = as.numeric(sm[c_row, "Pr(>|t|)"])
        ))
      }
    }
    if (length(kept) == 0L) {
      return(list(est = NA_real_, se = NA_real_, p = NA_real_))
    }
    kept <- kept[-length(kept)]
  }
}

compute_clr_vec <- function(counts_vec, delta = 0.5) {
  k <- length(counts_vec)
  tot <- sum(counts_vec)
  p_prime <- (counts_vec + delta) / (tot + k * delta)
  lp <- log(p_prime)
  lp - mean(lp)
}

build_taxonomy_table <- function(cl_sum_df, markers_df, elig_df) {
  prim_elig <- stats::setNames(elig_df$is_eligible[elig_df$cohort_scope == "primary"],
                               elig_df$cluster_name[elig_df$cohort_scope == "primary"])
  sec_elig <- stats::setNames(elig_df$is_eligible[elig_df$cohort_scope == "secondary"],
                              elig_df$cluster_name[elig_df$cohort_scope == "secondary"])

  rows <- vector("list", nrow(cl_sum_df))
  for (i in seq_len(nrow(cl_sum_df))) {
    cl <- cl_sum_df$cluster_name[i]
    bt <- cl_sum_df$basictype[i]
    lin <- cl_sum_df$canonical_broad_lineage[i]
    m_sub <- markers_df[markers_df$cluster_name == cl & is.finite(markers_df$mean_log1p), , drop = FALSE]
    m_sub <- m_sub[order(-m_sub$mean_log1p, -m_sub$pct_expressing), , drop = FALSE]
    top_m <- head(m_sub[m_sub$pct_expressing >= 20, , drop = FALSE], 5L)
    if (nrow(top_m) == 0L) top_m <- head(m_sub, 4L)
    def_str <- paste(sprintf("%s(%.0f%%)", top_m$marker_gene, top_m$pct_expressing), collapse = ";")
    bio_lbl <- sprintf("Kaufmann %s [%s -> %s: %s]", cl, bt, lin, paste(head(top_m$marker_gene, 3L), collapse = "+"))

    rows[[i]] <- data.frame(
      cluster_name = cl,
      basictype = bt,
      canonical_broad_lineage = lin,
      biological_label = bio_lbl,
      defining_markers = def_str,
      n_cells_primary_ms2 = as.integer(cl_sum_df$n_cells_primary_ms2[i]),
      n_cells_primary_hi2 = as.integer(cl_sum_df$n_cells_primary_hi2[i]),
      n_cells_secondary_ms1 = as.integer(cl_sum_df$n_cells_secondary_ms1[i]),
      n_cells_secondary_hi1 = as.integer(cl_sum_df$n_cells_secondary_hi1[i]),
      included_in_pb_de_primary = isTRUE(unname(prim_elig[cl])),
      included_in_pb_de_secondary = isTRUE(unname(sec_elig[cl])),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

get_v1_70_panel <- function(repo_root) {
  fg_bundle <- get_fgsea_immune_pathways()
  m4_path <- file.path(repo_root, "results", "m4_cross_disease_pathways.tsv")
  if (file.exists(m4_path)) {
    pw_70 <- as.character(read_tsv_strict(m4_path)$pathway_id)
  } else {
    lens <- lengths(fg_bundle$pathways)
    pw_70 <- names(fg_bundle$pathways)[lens >= 15L & lens <= 500L]
  }
  stopifnot(length(pw_70) == 70L, all(pw_70 %in% names(fg_bundle$pathways)))
  list(
    pathways = fg_bundle$pathways[pw_70],
    meta = fg_bundle$meta[match(pw_70, fg_bundle$meta$pathway_id), c("pathway_id", "collection"), drop = FALSE]
  )
}

main <- function() {
  repo_root <- get_repo_root()
  m0_dir <- file.path(get_scratch_root(), "intermediates", "m0")
  m2_v2_dir <- get_v2_intermediates_dir("m2")
  results_dir <- file.path(repo_root, "results")

  donor_meta <- read_tsv_strict(file.path(m0_dir, "ms_donor_metadata.tsv"))
  donor_meta <- donor_meta[donor_meta$group %in% c("MS2", "HI2", "MS1", "HI1"), , drop = FALSE]
  donor_meta$donor_id <- as.character(donor_meta$donor)
  donor_meta$age_sampling <- suppressWarnings(as.numeric(donor_meta$age_sampling))
  donor_meta$group_bin <- ifelse(donor_meta$group %in% c("MS1", "MS2"), "RRMS_Comb", "HI_Comb")

  counts_df <- read_tsv_strict(file.path(m2_v2_dir, "ms_subcluster_donor_counts.tsv"))
  cl_sum_df <- read_tsv_strict(file.path(m2_v2_dir, "ms_subcluster_summary.tsv"))
  pb_cols <- read_tsv_strict(file.path(m2_v2_dir, "ms_subcluster_pb_cols.tsv"))
  uc_donor_df <- read_tsv_strict(file.path(m2_v2_dir, "ms_subcluster_ucell_donor.tsv"))
  markers_df <- read_tsv_strict(file.path(results_dir, "v2_m2_ms_subcluster_markers.tsv"))

  counts_df$n_cells <- as.integer(counts_df$n_cells)
  counts_df$total_qualifying_pbmc <- as.integer(counts_df$total_qualifying_pbmc)
  counts_df$parent_lineage_cells <- as.integer(counts_df$parent_lineage_cells)

  all_clusters <- sort(unique(counts_df$cluster_name))
  stopifnot(length(all_clusters) == 24L)
  cl_to_lin <- stats::setNames(cl_sum_df$canonical_broad_lineage, cl_sum_df$cluster_name)

  # 1. Eligibility across primary (MS2 vs HI2) and secondary (MS1+MS2 vs HI1+HI2)
  elig_rows <- list()
  for (scope in c("primary", "secondary")) {
    sub_cnt <- if (scope == "primary") counts_df[counts_df$group %in% c("MS2", "HI2"), , drop = FALSE] else counts_df
    case_grps <- if (scope == "primary") "MS2" else c("MS1", "MS2")
    ctrl_grps <- if (scope == "primary") "HI2" else c("HI1", "HI2")
    for (cl in all_clusters) {
      c_df <- sub_cnt[sub_cnt$cluster_name == cl, , drop = FALSE]
      c_cases <- c_df[c_df$group %in% case_grps, , drop = FALSE]
      c_ctrls <- c_df[c_df$group %in% ctrl_grps, , drop = FALSE]
      n_c_elig <- sum(c_cases$n_cells >= MIN_CELLS_THRESHOLD)
      n_h_elig <- sum(c_ctrls$n_cells >= MIN_CELLS_THRESHOLD)
      elig_rows[[length(elig_rows) + 1L]] <- data.frame(
        cohort_scope = scope,
        cluster_name = cl,
        canonical_broad_lineage = unname(cl_to_lin[cl]),
        min_cells_threshold = MIN_CELLS_THRESHOLD,
        min_donors_per_group = MIN_DONORS_PER_GROUP,
        n_cases_eligible = as.integer(n_c_elig),
        n_ctrls_eligible = as.integer(n_h_elig),
        is_eligible = (n_c_elig >= MIN_DONORS_PER_GROUP) && (n_h_elig >= MIN_DONORS_PER_GROUP),
        median_cells_per_donor_case = stats::median(c_cases$n_cells),
        median_cells_per_donor_ctrl = stats::median(c_ctrls$n_cells),
        stringsAsFactors = FALSE
      )
    }
  }
  elig_df <- do.call(rbind, elig_rows)
  write_tsv_strict(elig_df, file.path(results_dir, "v2_m2_ms_subcluster_eligibility.tsv"))

  # 2. Taxonomy table (anchored strictly to Kaufmann et al. + verified marker data)
  tax_df <- build_taxonomy_table(cl_sum_df, markers_df, elig_df)
  write_tsv_strict(tax_df, file.path(results_dir, "v2_m2_ms_subcluster_taxonomy.tsv"))
  message("[v2_m2] Wrote taxonomy & eligibility tables.")

  # 3. Composition: whole-PBMC CLR (K=24) & within-parent-lineage CLR (multi-cluster lineages only)
  comp_donor_rows <- list()
  for (scope in c("primary", "secondary")) {
    sub_cnt <- if (scope == "primary") counts_df[counts_df$group %in% c("MS2", "HI2"), , drop = FALSE] else counts_df
    donors_s <- sort(unique(sub_cnt$donor_id))
    for (d in donors_s) {
      dc <- sub_cnt[sub_cnt$donor_id == d, , drop = FALSE]
      dc <- dc[match(all_clusters, dc$cluster_name), , drop = FALSE]
      tot_q <- dc$total_qualifying_pbmc[1L]
      stopifnot(sum(dc$n_cells) == tot_q)

      prop_w <- dc$n_cells / tot_q
      clr_w <- compute_clr_vec(dc$n_cells, delta = CLR_PSEUDOCOUNT)

      prop_p <- rep(NA_real_, nrow(dc))
      clr_p <- rep(NA_real_, nrow(dc))
      for (lin in MULTI_CLUSTER_PARENT_LINEAGES) {
        idx_l <- which(dc$canonical_broad_lineage == lin)
        lin_tot <- dc$parent_lineage_cells[idx_l[1L]]
        if (lin_tot > 0L) {
          prop_p[idx_l] <- dc$n_cells[idx_l] / lin_tot
          clr_p[idx_l] <- compute_clr_vec(dc$n_cells[idx_l], delta = CLR_PSEUDOCOUNT)
        }
      }

      comp_donor_rows[[length(comp_donor_rows) + 1L]] <- data.frame(
        cohort_scope = scope,
        donor_id = d,
        group = dc$group,
        cluster_name = dc$cluster_name,
        canonical_broad_lineage = dc$canonical_broad_lineage,
        n_cells = as.integer(dc$n_cells),
        total_qualifying_pbmc = as.integer(tot_q),
        parent_lineage_cells = as.integer(dc$parent_lineage_cells),
        prop_whole_pbmc = prop_w,
        clr_whole_pbmc = clr_w,
        prop_parent_lineage = prop_p,
        clr_parent_lineage = clr_p,
        clr_pseudocount = CLR_PSEUDOCOUNT,
        stringsAsFactors = FALSE
      )
    }
  }
  comp_donor_df <- do.call(rbind, comp_donor_rows)
  write_tsv_strict(comp_donor_df, file.path(results_dir, "v2_m2_ms_subcluster_composition_donor.tsv"))

  # Composition tests (Wilcoxon + covariate-adjusted donor OLS)
  comp_test_rows <- list()
  for (scope in c("primary", "secondary")) {
    sub_cd <- comp_donor_df[comp_donor_df$cohort_scope == scope, , drop = FALSE]
    meta_use <- donor_meta[, c("donor_id", "sex", "age_sampling", "exp_name", "V_10X"), drop = FALSE]
    sub_cd <- merge(sub_cd, meta_use, by = "donor_id", all.x = TRUE, sort = FALSE)
    if (scope == "primary") {
      sub_cd$group_bin <- sub_cd$group
      case_lbl <- "MS2"
      ctrl_lbl <- "HI2"
    } else {
      sub_cd$group_bin <- ifelse(sub_cd$group %in% c("MS1", "MS2"), "RRMS_Comb", "HI_Comb")
      case_lbl <- "RRMS_Comb"
      ctrl_lbl <- "HI_Comb"
    }

    for (denom_scope in c("whole_pbmc", "parent_lineage")) {
      cl_vec <- if (denom_scope == "whole_pbmc") {
        all_clusters
      } else {
        all_clusters[unname(cl_to_lin[all_clusters]) %in% MULTI_CLUSTER_PARENT_LINEAGES]
      }
      prop_col <- if (denom_scope == "whole_pbmc") "prop_whole_pbmc" else "prop_parent_lineage"
      clr_col <- if (denom_scope == "whole_pbmc") "clr_whole_pbmc" else "clr_parent_lineage"

      fam_rows <- list()
      for (cl in cl_vec) {
        d_cl <- sub_cd[sub_cd$cluster_name == cl, , drop = FALSE]
        d_cl <- d_cl[!is.na(d_cl[[clr_col]]), , drop = FALSE]
        c_mask <- d_cl$group_bin == case_lbl
        h_mask <- d_cl$group_bin == ctrl_lbl
        wt <- suppressWarnings(stats::wilcox.test(d_cl[[clr_col]][c_mask], d_cl[[clr_col]][h_mask], exact = FALSE))
        lm_res <- fit_clr_lm_safe(d_cl, clr_col, scope)
        fam_rows[[length(fam_rows) + 1L]] <- data.frame(
          cohort_scope = scope,
          denominator_scope = denom_scope,
          cluster_name = cl,
          canonical_broad_lineage = unname(cl_to_lin[cl]),
          n_cases = sum(c_mask),
          n_controls = sum(h_mask),
          median_prop_case = stats::median(d_cl[[prop_col]][c_mask]),
          median_prop_ctrl = stats::median(d_cl[[prop_col]][h_mask]),
          clr_diff_median = stats::median(d_cl[[clr_col]][c_mask]) - stats::median(d_cl[[clr_col]][h_mask]),
          wilcox_p = as.numeric(wt$p.value),
          wilcox_fdr = NA_real_,
          lm_clr_est = lm_res$est,
          lm_clr_se = lm_res$se,
          lm_clr_p = lm_res$p,
          lm_clr_fdr = NA_real_,
          stringsAsFactors = FALSE
        )
      }
      fam_df <- do.call(rbind, fam_rows)
      fam_df$wilcox_fdr <- stats::p.adjust(fam_df$wilcox_p, method = "BH")
      fam_df$lm_clr_fdr <- stats::p.adjust(fam_df$lm_clr_p, method = "BH")
      comp_test_rows[[length(comp_test_rows) + 1L]] <- fam_df
    }
  }
  comp_tests_df <- do.call(rbind, comp_test_rows)
  write_tsv_strict(comp_tests_df, file.path(results_dir, "v2_m2_ms_subcluster_composition_tests.tsv"))
  message("[v2_m2] Wrote composition donor & test tables.")

  # 4. Load raw UMI subcluster pseudobulk matrix
  pb_mat_all <- read_tsv_matrix(file.path(m2_v2_dir, "ms_subcluster_pseudobulk.tsv.gz"))
  storage.mode(pb_mat_all) <- "integer"
  verify_raw_umi_matrix(pb_mat_all)

  pw_bundle <- get_v1_70_panel(repo_root)
  ss_bundle <- get_prespecified_singscore_sets()
  uc_bundle <- get_prespecified_ucell_sets()

  diag_rows <- list()
  de_prim_rows <- list()
  de_sec_rows <- list()
  pw_rows <- list()
  sig_rows <- list()

  for (scope in c("primary", "secondary")) {
    message(sprintf("[v2_m2] === Running subcluster DE, pathway & signatures (%s) ===", scope))
    elig_sub <- elig_df[elig_df$cohort_scope == scope & elig_df$is_eligible, , drop = FALSE]
    valid_groups <- if (scope == "primary") c("MS2", "HI2") else c("MS1", "MS2", "HI1", "HI2")

    # Export donor metadata for Worker C (V2-M4/M5)
    meta_scope <- donor_meta[donor_meta$group %in% valid_groups, , drop = FALSE]
    write_tsv_strict(meta_scope, file.path(m2_v2_dir, sprintf("ms_subcluster_%s_donor_meta.tsv", scope)))

    for (k in seq_len(nrow(elig_sub))) {
      cl <- elig_sub$cluster_name[k]
      lin <- elig_sub$canonical_broad_lineage[k]

      sub_cols <- pb_cols[
        pb_cols$cluster_name == cl &
          pb_cols$group %in% valid_groups &
          pb_cols$n_cells >= MIN_CELLS_THRESHOLD,
        ,
        drop = FALSE
      ]
      sub_cols <- sub_cols[order(sub_cols$donor_id), , drop = FALSE]
      mat_cl <- pb_mat_all[, sub_cols$col_id, drop = FALSE]
      colnames(mat_cl) <- sub_cols$donor_id
      verify_raw_umi_matrix(mat_cl)

      meta_cl <- merge(
        sub_cols[, c("donor_id", "group", "n_cells"), drop = FALSE],
        donor_meta[, setdiff(colnames(donor_meta), "group"), drop = FALSE],
        by = "donor_id",
        all.x = TRUE,
        sort = FALSE
      )
      meta_cl <- meta_cl[match(colnames(mat_cl), meta_cl$donor_id), , drop = FALSE]
      meta_cl$group_bin <- if (scope == "primary") meta_cl$group else ifelse(meta_cl$group %in% c("MS1", "MS2"), "RRMS_Comb", "HI_Comb")
      stopifnot(identical(meta_cl$donor_id, colnames(mat_cl)))

      des_wrap <- build_ms_safe_design(meta_cl, scope)
      des_info <- des_wrap$res
      case_lbl <- des_wrap$case_lbl
      ctrl_lbl <- des_wrap$ctrl_lbl

      diag_row <- check_design_diagnostics(
        design = des_info$design,
        group_vec = as.character(meta_cl$group_bin),
        dataset = "MS_GSE144744",
        analysis_id = cl,
        design_formula_str = des_info$formula_str,
        case_label = case_lbl,
        ctrl_label = ctrl_lbl,
        contrast_vec = des_info$contrast_vec,
        true_biological_pairing = FALSE,
        covariate_notes = des_info$notes
      )
      stopifnot(isTRUE(diag_row$is_full_rank), isTRUE(diag_row$disease_contrast_estimable), diag_row$residual_df > 0L)
      diag_rows[[length(diag_rows) + 1L]] <- data.frame(
        cohort_scope = scope,
        cluster_name = cl,
        design_formula = diag_row$design_formula,
        n_cases = diag_row$n_cases,
        n_controls = diag_row$n_controls,
        n_coef = diag_row$n_coef,
        matrix_rank = diag_row$matrix_rank,
        is_full_rank = diag_row$is_full_rank,
        residual_df = diag_row$residual_df,
        disease_contrast_estimable = diag_row$disease_contrast_estimable,
        true_biological_pairing = FALSE,
        covariate_notes = diag_row$covariate_notes,
        stringsAsFactors = FALSE
      )

      # edgeR QL + limma-voom
      edger_res <- run_edger_ql_de(
        counts_mat = mat_cl,
        design = des_info$design,
        group_vec = as.character(meta_cl$group_bin),
        contrast_vec = des_info$contrast_vec,
        min_count = 10,
        min_total_count = 15
      )
      voom_res <- run_limma_voom_de(
        counts_mat = mat_cl,
        design = des_info$design,
        group_vec = as.character(meta_cl$group_bin),
        contrast_vec = des_info$contrast_vec,
        keep_genes = edger_res$de_table$gene_symbol
      )

      # Export filtered TMM log2-CPM matrix to scratch (for Worker C GSVA & decoupleR)
      logcpm_cl <- edgeR::cpm(edger_res$dge_filtered, log = TRUE, prior.count = 1)
      logcpm_out <- data.frame(gene_symbol = rownames(logcpm_cl), logcpm_cl, check.names = FALSE, stringsAsFactors = FALSE)
      tmp_lc <- file.path(m2_v2_dir, sprintf("ms_subcluster_%s_%s_tmm_logcpm.tsv", scope, cl))
      data.table::fwrite(logcpm_out, file = tmp_lc, sep = "\t", quote = FALSE, na = "NA")
      system2("gzip", args = c("-f", tmp_lc))

      de_m <- merge(
        edger_res$de_table,
        voom_res$de_table[, c("gene_symbol", "logFC_voom", "ci_low_95_voom", "ci_high_95_voom", "FDR_voom")],
        by = "gene_symbol",
        all.x = TRUE,
        sort = FALSE
      )
      de_m$cluster_name <- cl
      de_m$canonical_broad_lineage <- lin
      de_m$n_cases <- diag_row$n_cases
      de_m$n_controls <- diag_row$n_controls
      de_m <- de_m[, c(
        "gene_symbol", "cluster_name", "canonical_broad_lineage", "n_cases", "n_controls",
        "logFC", "logFC_voom", "ci_low_95_voom", "ci_high_95_voom",
        "logCPM", "F", "PValue", "FDR", "FDR_voom"
      ), drop = FALSE]
      de_m <- de_m[order(de_m$FDR, de_m$PValue, -abs(de_m$logFC)), , drop = FALSE]
      rownames(de_m) <- NULL

      if (scope == "primary") {
        de_prim_rows[[length(de_prim_rows) + 1L]] <- de_m
      } else {
        de_sec_rows[[length(de_sec_rows) + 1L]] <- de_m
      }

      # fgseaMultilevel + CAMERA (70-pathway panel)
      stats_vec <- sign(as.numeric(de_m$logFC)) * sqrt(pmax(0, as.numeric(de_m$F)))
      names(stats_vec) <- as.character(de_m$gene_symbol)
      stats_vec <- sort(stats_vec[is.finite(stats_vec)], decreasing = TRUE)
      set.seed(20261202L)
      fg <- as.data.frame(fgsea::fgseaMultilevel(
        pathways = pw_bundle$pathways,
        stats = stats_vec,
        minSize = 15L,
        maxSize = 500L,
        nPermSimple = 10000L,
        eps = 0,
        BPPARAM = BiocParallel::SerialParam()
      ))
      names(fg)[names(fg) == "pathway"] <- "pathway_id"

      cam_df <- run_camera_panel(
        counts_or_voom = voom_res$voom_obj,
        design = des_info$design,
        contrast_vec = des_info$contrast_vec,
        genesets_list = pw_bundle$pathways
      )
      pw_m <- merge(pw_bundle$meta, cam_df, by = "pathway_id", all.x = TRUE, sort = FALSE)
      pw_m <- merge(
        pw_m,
        fg[, c("pathway_id", "NES", "pval", "padj")],
        by = "pathway_id",
        all.x = TRUE,
        sort = FALSE
      )
      pw_m$cohort_scope <- scope
      pw_m$cluster_name <- cl
      names(pw_m)[names(pw_m) == "NES"] <- "fgsea_NES"
      names(pw_m)[names(pw_m) == "pval"] <- "fgsea_pval"
      names(pw_m)[names(pw_m) == "padj"] <- "fgsea_padj"
      pw_m <- pw_m[, c(
        "cohort_scope", "cluster_name", "pathway_id", "collection", "universe_size",
        "fgsea_NES", "fgsea_pval", "fgsea_padj", "camera_emp_cor",
        "camera_emp_direction", "camera_emp_pval", "camera_emp_fdr", "camera_01_fdr"
      ), drop = FALSE]
      pw_rows[[length(pw_rows) + 1L]] <- pw_m

      # Donor-level singscore (10 prespecified sets) on cluster TMM log2-CPM
      rank_mat <- singscore::rankGenes(logcpm_cl)
      avail_g <- rownames(logcpm_cl)
      for (sig_nm in names(ss_bundle$sets)) {
        pres <- intersect(unique(ss_bundle$sets[[sig_nm]]), avail_g)
        if (length(pres) < 3L) next
        sc_res <- singscore::simpleScore(rankData = rank_mat, upSet = pres)
        d_sig <- meta_cl
        d_sig$score_val <- as.numeric(sc_res[d_sig$donor_id, "TotalScore"])
        v_c <- d_sig$score_val[d_sig$group_bin == case_lbl]
        v_h <- d_sig$score_val[d_sig$group_bin == ctrl_lbl]
        wt <- suppressWarnings(stats::wilcox.test(v_c, v_h, exact = FALSE))
        lm_res <- fit_standardized_donor_lm(
          df = d_sig,
          score_col = "score_val",
          group_col = "group_bin",
          case_label = case_lbl,
          ctrl_label = ctrl_lbl,
          covariates = des_info$kept_covariates,
          numeric_cols = c("age_sampling")
        )
        sig_rows[[length(sig_rows) + 1L]] <- data.frame(
          cohort_scope = scope,
          assay = "singscore",
          cluster_name = cl,
          signature_name = sig_nm,
          n_cases = length(v_c),
          n_controls = length(v_h),
          median_case = stats::median(v_c),
          median_ctrl = stats::median(v_h),
          diff_median = stats::median(v_c) - stats::median(v_h),
          wilcox_p = as.numeric(wt$p.value),
          wilcox_fdr = NA_real_,
          lm_est = lm_res$std_effect,
          ci_low_95 = lm_res$ci_low_95,
          ci_high_95 = lm_res$ci_high_95,
          lm_p = lm_res$lm_p,
          lm_fdr = NA_real_,
          stringsAsFactors = FALSE
        )
      }

      # Donor-level UCell (6 prespecified sets) on >=30 cells/donor
      uc_cl <- uc_donor_df[
        uc_donor_df$cluster_name == cl &
          uc_donor_df$group %in% valid_groups &
          as.integer(uc_donor_df$n_cells) >= MIN_CELLS_THRESHOLD,
        ,
        drop = FALSE
      ]
      for (sig_nm in names(uc_bundle$sets)) {
        uc_s <- uc_cl[uc_cl$signature_name == sig_nm, , drop = FALSE]
        d_uc <- merge(
          meta_cl,
          uc_s[, c("donor_id", "median_ucell"), drop = FALSE],
          by = "donor_id",
          all.x = FALSE,
          sort = FALSE
        )
        if (nrow(d_uc) < 4L) next
        v_c <- as.numeric(d_uc$median_ucell[d_uc$group_bin == case_lbl])
        v_h <- as.numeric(d_uc$median_ucell[d_uc$group_bin == ctrl_lbl])
        wt <- suppressWarnings(stats::wilcox.test(v_c, v_h, exact = FALSE))
        lm_res <- fit_standardized_donor_lm(
          df = d_uc,
          score_col = "median_ucell",
          group_col = "group_bin",
          case_label = case_lbl,
          ctrl_label = ctrl_lbl,
          covariates = des_info$kept_covariates,
          numeric_cols = c("age_sampling")
        )
        sig_rows[[length(sig_rows) + 1L]] <- data.frame(
          cohort_scope = scope,
          assay = "UCell",
          cluster_name = cl,
          signature_name = sig_nm,
          n_cases = length(v_c),
          n_controls = length(v_h),
          median_case = stats::median(v_c),
          median_ctrl = stats::median(v_h),
          diff_median = stats::median(v_c) - stats::median(v_h),
          wilcox_p = as.numeric(wt$p.value),
          wilcox_fdr = NA_real_,
          lm_est = lm_res$std_effect,
          ci_low_95 = lm_res$ci_low_95,
          ci_high_95 = lm_res$ci_high_95,
          lm_p = lm_res$lm_p,
          lm_fdr = NA_real_,
          stringsAsFactors = FALSE
        )
      }

      message(sprintf(
        "[v2_m2:%s] %-5s (%-16s): %2d vs %2d | tested=%5d | edgeR_FDR05=%2d | voom_FDR05=%2d | fgsea_FDR05=%2d | cam_emp_FDR05=%2d",
        scope, cl, lin, diag_row$n_cases, diag_row$n_controls, nrow(de_m),
        sum(de_m$FDR < 0.05, na.rm = TRUE),
        sum(de_m$FDR_voom < 0.05, na.rm = TRUE),
        sum(pw_m$fgsea_padj < 0.05, na.rm = TRUE),
        sum(pw_m$camera_emp_fdr < 0.05, na.rm = TRUE)
      ))
    }
  }

  de_prim_df <- do.call(rbind, de_prim_rows)
  de_sec_df <- do.call(rbind, de_sec_rows)
  diag_df <- do.call(rbind, diag_rows)
  pw_df <- do.call(rbind, pw_rows)
  sig_df <- do.call(rbind, sig_rows)

  # BH FDR within each (cohort_scope, assay) family for signatures
  fam_keys <- paste(sig_df$cohort_scope, sig_df$assay, sep = "|")
  for (fk in unique(fam_keys)) {
    idx <- which(fam_keys == fk)
    sig_df$wilcox_fdr[idx] <- stats::p.adjust(sig_df$wilcox_p[idx], method = "BH")
    sig_df$lm_fdr[idx] <- stats::p.adjust(sig_df$lm_p[idx], method = "BH")
  }

  round_de_table_sig7 <- function(df) {
    float_cols <- c(
      "logFC", "logFC_voom", "ci_low_95_voom", "ci_high_95_voom",
      "logCPM", "F", "PValue", "FDR", "FDR_voom"
    )
    out <- df
    for (fc in float_cols) {
      out[[fc]] <- signif(as.numeric(out[[fc]]), 7L)
    }
    stopifnot(all(
      out$ci_low_95_voom <= out$logFC_voom & out$logFC_voom <= out$ci_high_95_voom,
      na.rm = TRUE
    ))
    out
  }

  write_tsv_strict(round_de_table_sig7(de_prim_df), file.path(results_dir, "v2_m2_ms_subcluster_de_primary.tsv"))
  write_tsv_strict(round_de_table_sig7(de_sec_df), file.path(results_dir, "v2_m2_ms_subcluster_de_secondary.tsv"))
  write_tsv_strict(diag_df, file.path(results_dir, "v2_m2_ms_subcluster_model_diagnostics.tsv"))
  write_tsv_strict(pw_df, file.path(results_dir, "v2_m2_ms_subcluster_pathway_fgsea_camera.tsv"))
  write_tsv_strict(sig_df, file.path(results_dir, "v2_m2_ms_subcluster_signatures.tsv"))

  # 5. Broad-vs-fine comparison (primary MS2 vs HI2 against V1 broad MS tables)
  v1_de <- read_tsv_strict(file.path(results_dir, "m2_celltype_de_ms_primary.tsv"))
  v1_clr <- read_tsv_strict(file.path(results_dir, "m2_composition_clr_tests.tsv"))
  v1_clr <- v1_clr[v1_clr$dataset == "MS_GSE144744", , drop = FALSE]
  v1_fg <- read_tsv_strict(file.path(results_dir, "m2_celltype_fgsea_ms_primary.tsv"))

  prim_pw_df <- pw_df[pw_df$cohort_scope == "primary", , drop = FALSE]
  prim_ct_whole <- comp_tests_df[comp_tests_df$cohort_scope == "primary" & comp_tests_df$denominator_scope == "whole_pbmc", , drop = FALSE]
  prim_ct_parent <- comp_tests_df[comp_tests_df$cohort_scope == "primary" & comp_tests_df$denominator_scope == "parent_lineage", , drop = FALSE]

  cmp_rows <- list()
  for (cl in all_clusters) {
    lin <- unname(cl_to_lin[cl])
    b_de <- v1_de[v1_de$cell_type == lin, , drop = FALSE]
    b_fg <- v1_fg[v1_fg$cell_type == lin, , drop = FALSE]
    b_clr_idx <- match(lin, v1_clr$cell_type)
    b_clr_fdr <- if (!is.na(b_clr_idx)) as.numeric(v1_clr$lm_clr_fdr[b_clr_idx]) else NA_real_

    fw_idx <- match(cl, prim_ct_whole$cluster_name)
    fw_fdr <- if (!is.na(fw_idx)) as.numeric(prim_ct_whole$lm_clr_fdr[fw_idx]) else NA_real_
    fp_idx <- match(cl, prim_ct_parent$cluster_name)
    fp_fdr <- if (!is.na(fp_idx)) as.numeric(prim_ct_parent$lm_clr_fdr[fp_idx]) else NA_real_

    f_de <- de_prim_df[de_prim_df$cluster_name == cl, , drop = FALSE]
    f_pw <- prim_pw_df[prim_pw_df$cluster_name == cl, , drop = FALSE]

    b_sig <- if (nrow(b_de) > 0L) sum(as.numeric(b_de$FDR) < 0.05, na.rm = TRUE) else NA_integer_
    f_sig <- if (nrow(f_de) > 0L) sum(as.numeric(f_de$FDR) < 0.05, na.rm = TRUE) else NA_integer_

    rho_lfc <- NA_real_
    if (nrow(b_de) > 0L && nrow(f_de) > 0L) {
      sh_g <- intersect(b_de$gene_symbol, f_de$gene_symbol)
      if (length(sh_g) >= 20L) {
        rho_lfc <- stats::cor(
          as.numeric(b_de$logFC[match(sh_g, b_de$gene_symbol)]),
          as.numeric(f_de$logFC[match(sh_g, f_de$gene_symbol)]),
          method = "spearman",
          use = "complete.obs"
        )
      }
    }

    rho_nes <- NA_real_
    if (nrow(b_fg) > 0L && nrow(f_pw) > 0L) {
      sh_p <- intersect(b_fg$pathway_id, f_pw$pathway_id[!is.na(f_pw$fgsea_NES)])
      if (length(sh_p) >= 10L) {
        rho_nes <- stats::cor(
          as.numeric(b_fg$NES[match(sh_p, b_fg$pathway_id)]),
          as.numeric(f_pw$fgsea_NES[match(sh_p, f_pw$pathway_id)]),
          method = "spearman",
          use = "complete.obs"
        )
      }
    }

    interp <- if (is.na(f_sig)) {
      "EXCLUDED_UNDERPOWERED_IN_FINE_DE (<30 cells/donor or <5 donors/group)"
    } else if (is.na(b_sig)) {
      sprintf("Fine-only Other_PBMC subcluster (DE FDR05=%d); no broad DE comparator", f_sig)
    } else if (!is.na(fp_fdr) && fp_fdr < 0.05) {
      sprintf("Within-lineage composition shift (parent_CLR_FDR=%.3g); broad vs fine logFC rho=%.3f, NES rho=%.3f",
              fp_fdr, rho_lfc, rho_nes)
    } else {
      sprintf("Fine DE=%d vs broad DE=%d; logFC rho=%.3f, NES rho=%.3f",
              f_sig, b_sig, rho_lfc, rho_nes)
    }

    cmp_rows[[length(cmp_rows) + 1L]] <- data.frame(
      canonical_broad_lineage = lin,
      cluster_name = cl,
      broad_de_sig_fdr05 = b_sig,
      fine_de_sig_fdr05 = f_sig,
      broad_clr_fdr = b_clr_fdr,
      fine_whole_clr_fdr = fw_fdr,
      fine_parent_clr_fdr = fp_fdr,
      logfc_spearman_broad_vs_fine = rho_lfc,
      nes_spearman_broad_vs_fine = rho_nes,
      interpretation_summary = interp,
      stringsAsFactors = FALSE
    )
  }
  cmp_df <- do.call(rbind, cmp_rows)
  write_tsv_strict(cmp_df, file.path(results_dir, "v2_m2_ms_broad_vs_fine_comparison.tsv"))
  message("[v2_m2] Completed all V2-M2 tables cleanly.")
}

main()
