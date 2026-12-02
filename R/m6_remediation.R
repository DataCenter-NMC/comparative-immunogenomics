#!/usr/bin/env Rscript
# M6 Post-Primary-Analysis Scientific Remediation & Sensitivity Verification:
#   A. Correlation-aware pathway sensitivity (limma-voom + CAMERA) on whole-PBMC 12,005 common universe & 70 pathways
#   C. MS matched-stratum (batch_pair) verification and sensitivity models
#   D. COVID-19 excluding Sanger (11 cases / 0 controls) sensitivity
#   E. ARHGEF25 donor-level counts, cell-type breakdown, and targeted influence audit
#   F. Covariate-adjusted donor-level immune signature models (singscore & UCell) + zero-heavy score audit
#   Sec 3. M3B donor-level bootstrap uncertainty (matched_6pop & all_qualifying) & Other_PBMC routing
#
# Preserves all primary M0-M5 outputs intact; never derives logFC / sqrt(F) SEs.

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(fgsea)
})

repo_root <- Sys.getenv("REPO_ROOT", unset = getwd())
source(file.path(repo_root, "R", "common", "io_schemas.R"))
source(file.path(repo_root, "R", "common", "edgeR_utils.R"))
source(file.path(repo_root, "R", "common", "genesets.R"))

MAJOR_POPS <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono")

PRIORITIZED_PATHWAYS <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
  "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_SPERMATOGENESIS",
  "REACTOME_NEUTROPHIL_DEGRANULATION"
)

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

run_voom_camera_suite <- function(
    counts_mat,
    design,
    group_vec,
    contrast_vec,
    common_universe,
    fg_sets_70) {
  verify_raw_umi_matrix(counts_mat)
  y <- edgeR::DGEList(counts = counts_mat, group = factor(group_vec))
  keep <- edgeR::filterByExpr(y, design = design)
  y_filt <- y[keep, , keep.lib.sizes = FALSE]
  y_filt <- edgeR::calcNormFactors(y_filt, method = "TMM")

  # Full filtered limma-voom (used for ARHGEF25 check and full DE concordance)
  v_full <- limma::voom(y_filt, design, plot = FALSE)
  fit_full <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v_full, design), contrast_vec), robust = TRUE)
  tt_full <- limma::topTable(fit_full, number = Inf, sort.by = "none")
  tt_full$gene_symbol <- rownames(tt_full)

  # Subset strictly to common_universe while preserving TMM lib.sizes & norm.factors
  genes_avail <- intersect(common_universe, rownames(y_filt))
  y_common <- y_filt[genes_avail, , keep.lib.sizes = TRUE]
  v_common <- limma::voom(y_common, design, plot = FALSE)

  idx_list <- limma::ids2indices(fg_sets_70, identifiers = rownames(v_common))
  # Ensure exact order matching names(fg_sets_70)
  idx_list <- idx_list[names(fg_sets_70)]

  cam_emp <- limma::camera(
    v_common,
    index = idx_list,
    design = design,
    contrast = contrast_vec,
    inter.gene.cor = NA,
    sort = FALSE
  )
  cam_01 <- limma::camera(
    v_common,
    index = idx_list,
    design = design,
    contrast = contrast_vec,
    inter.gene.cor = 0.01,
    sort = FALSE
  )

  fit_comm <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v_common, design), contrast_vec), robust = TRUE)
  tt_comm <- limma::topTable(fit_comm, number = Inf, sort.by = "none")
  tt_comm$gene_symbol <- rownames(tt_comm)

  list(
    cam_emp = cam_emp,
    cam_01 = cam_01,
    tt_common = tt_comm,
    tt_full = tt_full,
    n_common_used = nrow(v_common)
  )
}

run_fgsea_on_de <- function(de_tbl, common_universe, fg_bundle) {
  sub_df <- de_tbl[de_tbl$gene_symbol %in% common_universe, , drop = FALSE]
  stats_vec <- sign(as.numeric(sub_df$logFC)) * sqrt(pmax(0, as.numeric(sub_df$F)))
  names(stats_vec) <- sub_df$gene_symbol
  stats_vec <- sort(stats_vec[is.finite(stats_vec)], decreasing = TRUE)

  set.seed(20261202)
  res <- as.data.frame(fgsea::fgseaMultilevel(
    pathways = fg_bundle$pathways,
    stats = stats_vec,
    minSize = 15,
    maxSize = 500,
    nproc = 1
  ))
  res$leadingEdge <- vapply(res$leadingEdge, serialize_list_col, FUN.VALUE = character(1))
  res
}

# ==============================================================================
# MODULE A: Correlation-aware pathway sensitivity (limma-voom + CAMERA)
# ==============================================================================
run_module_a_camera <- function(m1_dir, results_dir, m6_dir) {
  message("[m6-A] Running limma-voom + CAMERA sensitivity on whole-PBMC 12,005 common universe & 70 pathways...")

  de_cov <- read_tsv_strict(file.path(results_dir, "m1_de_covid.tsv"))
  de_ms <- read_tsv_strict(file.path(results_dir, "m1_de_ms_primary.tsv"))
  fg_cov <- read_tsv_strict(file.path(results_dir, "m1_fgsea_covid.tsv"))
  fg_ms <- read_tsv_strict(file.path(results_dir, "m1_fgsea_ms_primary.tsv"))
  m4_pw <- read_tsv_strict(file.path(results_dir, "m4_cross_disease_pathways.tsv"))

  common_universe <- sort(de_cov$gene_symbol[tolower(as.character(de_cov$in_common_universe)) %in% c("true", "t", "1")])
  stopifnot(length(common_universe) == 12005L)

  fg_bundle <- get_fgsea_immune_pathways()
  pw_ids_70 <- as.character(m4_pw$pathway_id)
  stopifnot(length(pw_ids_70) == 70L, all(pw_ids_70 %in% names(fg_bundle$pathways)))
  fg_sets_70 <- fg_bundle$pathways[pw_ids_70]

  # 1. COVID-19 primary design
  cov_counts <- read_pseudobulk_counts(file.path(m1_dir, "covid_whole_pbmc_counts.tsv.gz"))
  cov_donors <- read_tsv_strict(file.path(m1_dir, "covid_whole_pbmc_donors.tsv"))
  cov_counts <- cov_counts[, cov_donors$donor_id, drop = FALSE]
  cov_donors$group <- factor(cov_donors$group, levels = c("CTRL", "COVID"))
  cov_donors$sex <- factor(cov_donors$sex)
  cov_donors$site <- factor(cov_donors$site)
  cov_donors$age_z <- as.numeric(scale(as.numeric(cov_donors$age_mid)))
  des_cov <- stats::model.matrix(~ 0 + group + sex + age_z + site, data = cov_donors)
  colnames(des_cov) <- make.names(colnames(des_cov))
  con_cov <- setNames(rep(0, ncol(des_cov)), colnames(des_cov))
  con_cov["groupCOVID"] <- 1
  con_cov["groupCTRL"] <- -1

  cam_cov_res <- run_voom_camera_suite(cov_counts, des_cov, cov_donors$group, con_cov, common_universe, fg_sets_70)

  # 2. MS primary design
  ms_counts <- read_pseudobulk_counts(file.path(m1_dir, "ms_whole_pbmc_counts.tsv.gz"))
  ms_donors_all <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  ms_donors <- ms_donors_all[tolower(as.character(ms_donors_all$is_primary_ms)) %in% c("true", "t", "1"), , drop = FALSE]
  ms_counts_prim <- ms_counts[, ms_donors$donor_id, drop = FALSE]
  ms_donors$group <- factor(ms_donors$group, levels = c("HI2", "MS2"))
  ms_donors$exp_name <- factor(ms_donors$exp_name)
  ms_donors$age_z <- as.numeric(scale(as.numeric(ms_donors$age_sampling)))
  des_ms <- stats::model.matrix(~ 0 + group + age_z + exp_name, data = ms_donors)
  colnames(des_ms) <- make.names(colnames(des_ms))
  con_ms <- setNames(rep(0, ncol(des_ms)), colnames(des_ms))
  con_ms["groupMS2"] <- 1
  con_ms["groupHI2"] <- -1

  cam_ms_res <- run_voom_camera_suite(ms_counts_prim, des_ms, ms_donors$group, con_ms, common_universe, fg_sets_70)

  # Log limma-voom vs edgeR QL DE concordance
  idx_c <- match(common_universe, de_cov$gene_symbol)
  idx_m <- match(common_universe, de_ms$gene_symbol)
  rho_voom_cov <- stats::cor(cam_cov_res$tt_common[common_universe, "logFC"], as.numeric(de_cov$logFC[idx_c]), method = "spearman")
  rho_voom_ms <- stats::cor(cam_ms_res$tt_common[common_universe, "logFC"], as.numeric(de_ms$logFC[idx_m]), method = "spearman")
  message(sprintf(
    "[m6-A] limma-voom vs edgeR QL logFC Spearman: COVID=%.4f (voom FDR<0.05=%d), MS=%.4f (voom FDR<0.05=%d)",
    rho_voom_cov, sum(cam_cov_res$tt_full$adj.P.Val < 0.05),
    rho_voom_ms, sum(cam_ms_res$tt_full$adj.P.Val < 0.05)
  ))

  # Save full limma-voom tables to intermediates/m6
  write_tsv_strict(cam_cov_res$tt_full, file.path(m6_dir, "covid_primary_limma_voom_de.tsv"))
  write_tsv_strict(cam_ms_res$tt_full, file.path(m6_dir, "ms_primary_limma_voom_de.tsv"))

  assemble_cam_df <- function(dataset_label, analysis_id, fg_df, cam_res) {
    ce <- cam_res$cam_emp
    c01 <- cam_res$cam_01
    fg_idx <- match(pw_ids_70, fg_df$pathway_id)
    meta_idx <- match(pw_ids_70, fg_bundle$meta$pathway_id)

    fg_nes <- as.numeric(fg_df$NES[fg_idx])
    fg_pval <- as.numeric(fg_df$pval[fg_idx])
    fg_padj <- as.numeric(fg_df$padj[fg_idx])
    fg_size <- as.integer(fg_df$size[fg_idx])

    emp_dir <- as.character(ce[pw_ids_70, "Direction"])
    emp_pval <- as.numeric(ce[pw_ids_70, "PValue"])
    emp_fdr <- as.numeric(ce[pw_ids_70, "FDR"])
    emp_cor <- as.numeric(ce[pw_ids_70, "Correlation"])
    cam_ngenes <- as.integer(ce[pw_ids_70, "NGenes"])

    c01_dir <- as.character(c01[pw_ids_70, "Direction"])
    c01_pval <- as.numeric(c01[pw_ids_70, "PValue"])
    c01_fdr <- as.numeric(c01[pw_ids_70, "FDR"])

    same_dir <- (fg_nes > 0 & emp_dir == "Up") | (fg_nes < 0 & emp_dir == "Down")
    fg_sig <- !is.na(fg_padj) & fg_padj < 0.05
    cam_sig <- !is.na(emp_fdr) & emp_fdr < 0.05

    status <- ifelse(
      fg_sig & cam_sig & same_dir, "concordant_supported",
      ifelse(
        fg_sig & cam_sig & !same_dir, "discordant_direction",
        ifelse(
          fg_sig & !cam_sig, "fgsea_only_method_dependent",
          ifelse(!fg_sig & cam_sig, "camera_only", "ns_both")
        )
      )
    )

    data.frame(
      dataset = dataset_label,
      analysis_id = analysis_id,
      pathway_id = pw_ids_70,
      collection = as.character(fg_bundle$meta$collection[meta_idx]),
      msigdb_version = as.character(fg_bundle$msigdb_version),
      universe_size = as.integer(cam_res$n_common_used),
      fgsea_size = fg_size,
      fgsea_NES = fg_nes,
      fgsea_pval = fg_pval,
      fgsea_padj = fg_padj,
      camera_ngenes = cam_ngenes,
      camera_emp_cor = emp_cor,
      camera_emp_direction = emp_dir,
      camera_emp_pval = emp_pval,
      camera_emp_fdr = emp_fdr,
      camera_01_direction = c01_dir,
      camera_01_pval = c01_pval,
      camera_01_fdr = c01_fdr,
      same_direction_fgsea_camera = same_dir,
      support_status = status,
      stringsAsFactors = FALSE
    )
  }

  cam_all <- rbind(
    assemble_cam_df("COVID19_EMTAB10026", "covid_primary", fg_cov, cam_cov_res),
    assemble_cam_df("MS_GSE144744", "ms_primary", fg_ms, cam_ms_res)
  )
  write_tsv_strict(cam_all, file.path(results_dir, "m6_camera_whole_pbmc.tsv"))

  prio_df <- cam_all[cam_all$pathway_id %in% PRIORITIZED_PATHWAYS, , drop = FALSE]
  prio_df$pathway_id <- factor(prio_df$pathway_id, levels = PRIORITIZED_PATHWAYS)
  prio_df <- prio_df[order(prio_df$dataset, prio_df$pathway_id), , drop = FALSE]
  prio_df$pathway_id <- as.character(prio_df$pathway_id)
  rownames(prio_df) <- NULL
  write_tsv_strict(prio_df, file.path(results_dir, "m6_camera_prioritized_summary.tsv"))

  for (ds in unique(cam_all$dataset)) {
    sub <- cam_all[cam_all$dataset == ds, ]
    tab <- table(sub$support_status)
    message(sprintf(
      "[m6-A] %s: same_dir=%d/70, fgsea_sig=%d, camera_emp_sig=%d (median rho_ig=%.4f), camera_01_sig=%d | %s",
      ds, sum(sub$same_direction_fgsea_camera), sum(sub$fgsea_padj < 0.05),
      sum(sub$camera_emp_fdr < 0.05), stats::median(sub$camera_emp_cor, na.rm = TRUE),
      sum(sub$camera_01_fdr < 0.05),
      paste(names(tab), as.integer(tab), sep = "=", collapse = ", ")
    ))
  }

  list(
    common_universe = common_universe,
    fg_bundle = fg_bundle,
    fg_sets_70 = fg_sets_70,
    voom_ms_full = cam_ms_res$tt_full,
    cam_all = cam_all
  )
}

# ==============================================================================
# MODULES C & D: MS matched-stratum (batch_pair) & COVID-19 excluding Sanger
# ==============================================================================
run_modules_cd_sensitivities <- function(m1_dir, results_dir, m6_dir, common_universe, fg_bundle, fg_sets_70) {
  message("[m6-C/D] Running MS matched-stratum (batch_pair) and COVID-19 excluding Sanger sensitivities...")

  prim_cov_de <- read_tsv_strict(file.path(results_dir, "m1_de_covid.tsv"))
  prim_ms_de <- read_tsv_strict(file.path(results_dir, "m1_de_ms_primary.tsv"))
  prim_cov_fg <- read_tsv_strict(file.path(results_dir, "m1_fgsea_covid.tsv"))
  prim_ms_fg <- read_tsv_strict(file.path(results_dir, "m1_fgsea_ms_primary.tsv"))

  # --- C1: Audit MS2 vs HI2 matched strata ---
  ms_counts <- read_pseudobulk_counts(file.path(m1_dir, "ms_whole_pbmc_counts.tsv.gz"))
  ms_donors_all <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  ms_prim <- ms_donors_all[tolower(as.character(ms_donors_all$is_primary_ms)) %in% c("true", "t", "1"), , drop = FALSE]
  stopifnot(nrow(ms_prim) == 22L)

  pairs <- sort(unique(as.character(ms_prim$batch_pair)))
  stopifnot(length(pairs) == 11L)
  pair_rows <- lapply(pairs, function(bp) {
    sub <- ms_prim[ms_prim$batch_pair == bp, , drop = FALSE]
    stopifnot(nrow(sub) == 2L, setequal(sub$group, c("MS2", "HI2")))
    m_row <- sub[sub$group == "MS2", , drop = FALSE]
    h_row <- sub[sub$group == "HI2", , drop = FALSE]
    data.frame(
      batch_pair = bp,
      exp_name = as.character(m_row$exp_name[1]),
      V_10X = as.character(m_row$V_10X[1]),
      ms2_donor = as.character(m_row$donor_id[1]),
      hi2_donor = as.character(h_row$donor_id[1]),
      ms2_age = as.numeric(m_row$age_sampling[1]),
      hi2_age = as.numeric(h_row$age_sampling[1]),
      age_diff_ms_minus_hi = as.numeric(m_row$age_sampling[1]) - as.numeric(h_row$age_sampling[1]),
      reciprocal_match = (as.character(m_row$match[1]) == as.character(h_row$donor_id[1])) &&
        (as.character(h_row$match[1]) == as.character(m_row$donor_id[1])),
      distinct_individuals = as.character(m_row$donor_id[1]) != as.character(h_row$donor_id[1]),
      same_sex = as.character(m_row$sex[1]) == as.character(h_row$sex[1]),
      same_exp_name = as.character(m_row$exp_name[1]) == as.character(h_row$exp_name[1]),
      ms2_cells = as.integer(m_row$n_cells[1]),
      hi2_cells = as.integer(h_row$n_cells[1]),
      stringsAsFactors = FALSE
    )
  })
  pair_audit <- do.call(rbind, pair_rows)
  write_tsv_strict(pair_audit, file.path(results_dir, "m6_ms_matched_stratum_audit.tsv"))

  # Helper to run one sensitivity with edgeR QL + common-universe fgsea + CAMERA
  run_sens <- function(
      sensitivity_id, dataset_label, comparison_id, counts_mat, donors_df,
      case_label, ctrl_label, formula_obj, design_formula_str,
      covariate_notes, summary_notes, primary_de_df, primary_fg_df) {
    sub_df <- droplevels(donors_df)
    sub_df$group <- factor(as.character(sub_df$group), levels = c(ctrl_label, case_label))
    sub_counts <- counts_mat[, sub_df$donor_id, drop = FALSE]

    design <- stats::model.matrix(formula_obj, data = sub_df)
    colnames(design) <- make.names(colnames(design))
    case_col <- paste0("group", make.names(case_label))
    ctrl_col <- paste0("group", make.names(ctrl_label))
    contrast_vec <- setNames(rep(0, ncol(design)), colnames(design))
    contrast_vec[case_col] <- 1
    contrast_vec[ctrl_col] <- -1

    diag_df <- check_design_diagnostics(
      design = design, group_vec = sub_df$group, dataset = dataset_label,
      analysis_id = comparison_id, design_formula_str = design_formula_str,
      case_label = case_label, ctrl_label = ctrl_label,
      contrast_vec = contrast_vec, true_biological_pairing = FALSE,
      covariate_notes = covariate_notes
    )
    stopifnot(diag_df$is_full_rank, diag_df$disease_contrast_estimable, diag_df$residual_df > 0L)

    de_res <- run_edger_ql_de(sub_counts, design, sub_df$group, contrast_vec = contrast_vec)
    de_tbl <- de_res$de_table
    write_tsv_strict(de_tbl, file.path(m6_dir, paste0(comparison_id, "_de.tsv")))

    fg_tbl <- run_fgsea_on_de(de_tbl, common_universe, fg_bundle)
    write_tsv_strict(fg_tbl, file.path(m6_dir, paste0(comparison_id, "_fgsea.tsv")))

    cam_res <- run_voom_camera_suite(sub_counts, design, sub_df$group, contrast_vec, common_universe, fg_sets_70)

    # Concordance vs primary
    shared_g <- intersect(de_tbl$gene_symbol, primary_de_df$gene_symbol)
    rho_lfc <- stats::cor(
      de_tbl$logFC[match(shared_g, de_tbl$gene_symbol)],
      as.numeric(primary_de_df$logFC[match(shared_g, primary_de_df$gene_symbol)]),
      method = "spearman"
    )
    sig_s <- de_tbl$gene_symbol[de_tbl$FDR < 0.05]
    sig_p <- primary_de_df$gene_symbol[as.numeric(primary_de_df$FDR) < 0.05]
    u_len <- length(union(sig_s, sig_p))
    jacc <- if (u_len > 0L) length(intersect(sig_s, sig_p)) / u_len else NA_real_

    shared_pw <- intersect(fg_tbl$pathway, primary_fg_df$pathway_id)
    rho_nes <- stats::cor(
      fg_tbl$NES[match(shared_pw, fg_tbl$pathway)],
      as.numeric(primary_fg_df$NES[match(shared_pw, primary_fg_df$pathway_id)]),
      method = "spearman"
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

    sum_row <- data.frame(
      sensitivity_id = sensitivity_id,
      dataset = dataset_label,
      comparison = comparison_id,
      n_cases = diag_df$n_cases,
      n_controls = diag_df$n_controls,
      n_sig_fdr05 = as.integer(length(sig_s)),
      logFC_spearman_vs_primary = as.numeric(rho_lfc),
      sig_jaccard_vs_primary = as.numeric(jacc),
      fgsea_nes_spearman_vs_primary = as.numeric(rho_nes),
      fgsea_sig_count = as.integer(sum(fg_tbl$padj < 0.05, na.rm = TRUE)),
      camera_emp_sig_count = as.integer(sum(cam_res$cam_emp$FDR < 0.05, na.rm = TRUE)),
      feasible = TRUE,
      notes = summary_notes,
      stringsAsFactors = FALSE
    )

    # Prioritized pathways comparison
    pw_idx_fg <- match(PRIORITIZED_PATHWAYS, fg_tbl$pathway)
    pw_idx_prim <- match(PRIORITIZED_PATHWAYS, primary_fg_df$pathway_id)
    pw_rows <- data.frame(
      sensitivity_id = sensitivity_id,
      dataset = dataset_label,
      comparison = comparison_id,
      pathway_id = PRIORITIZED_PATHWAYS,
      primary_fgsea_NES = as.numeric(primary_fg_df$NES[pw_idx_prim]),
      primary_fgsea_padj = as.numeric(primary_fg_df$padj[pw_idx_prim]),
      sens_fgsea_NES = as.numeric(fg_tbl$NES[pw_idx_fg]),
      sens_fgsea_padj = as.numeric(fg_tbl$padj[pw_idx_fg]),
      sens_camera_emp_cor = as.numeric(cam_res$cam_emp[PRIORITIZED_PATHWAYS, "Correlation"]),
      sens_camera_emp_dir = as.character(cam_res$cam_emp[PRIORITIZED_PATHWAYS, "Direction"]),
      sens_camera_emp_pval = as.numeric(cam_res$cam_emp[PRIORITIZED_PATHWAYS, "PValue"]),
      sens_camera_emp_fdr = as.numeric(cam_res$cam_emp[PRIORITIZED_PATHWAYS, "FDR"]),
      stringsAsFactors = FALSE
    )

    message(sprintf(
      "[m6-C/D] %-34s | %2d vs %2d | rank=%2d/%2d rdf=%2d | DE=%4d | rho_lfc=%.3f | rho_nes=%.3f | fgsea_sig=%2d | cam_sig=%2d",
      comparison_id, diag_df$n_cases, diag_df$n_controls,
      diag_df$matrix_rank, diag_df$n_coef, diag_df$residual_df,
      length(sig_s), rho_lfc, rho_nes,
      sum(fg_tbl$padj < 0.05, na.rm = TRUE),
      sum(cam_res$cam_emp$FDR < 0.05, na.rm = TRUE)
    ))

    list(model_row = model_row, sum_row = sum_row, pw_rows = pw_rows, de_tbl = de_tbl)
  }

  # --- C2: MS matched-stratum sensitivities (strictly omitting constant female sex) ---
  ms_prim$batch_pair <- factor(ms_prim$batch_pair)
  ms_prim$age_z <- as.numeric(scale(as.numeric(ms_prim$age_sampling)))

  res_ms_pair <- run_sens(
    sensitivity_id = "s5_ms_matched_stratum",
    dataset_label = "MS_GSE144744",
    comparison_id = "ms_primary_matched_stratum",
    counts_mat = ms_counts,
    donors_df = ms_prim,
    case_label = "MS2",
    ctrl_label = "HI2",
    formula_obj = ~ 0 + group + batch_pair,
    design_formula_str = "~ 0 + group + batch_pair",
    covariate_notes = "11 age- and sex-matched MS2-HI2 case-control pairs (distinct unrelated individuals; true_biological_pairing=FALSE, matched_case_control_strata=TRUE); batch_pair strictly nested inside exp_name and V_10X; constant female sex excluded.",
    summary_notes = "Matched-stratum fixed-block sensitivity (~0+group+batch_pair, df=10) compared against primary ~0+group+age_z+exp_name (df=14).",
    primary_de_df = prim_ms_de,
    primary_fg_df = prim_ms_fg
  )

  res_ms_pair_age <- run_sens(
    sensitivity_id = "s5_ms_matched_stratum",
    dataset_label = "MS_GSE144744",
    comparison_id = "ms_primary_matched_stratum_age",
    counts_mat = ms_counts,
    donors_df = ms_prim,
    case_label = "MS2",
    ctrl_label = "HI2",
    formula_obj = ~ 0 + group + batch_pair + age_z,
    design_formula_str = "~ 0 + group + batch_pair + age_z",
    covariate_notes = "11 matched MS2-HI2 strata plus residual within-pair age_z adjustment (distinct individuals; constant female sex excluded).",
    summary_notes = "Matched-stratum + residual age sensitivity (~0+group+batch_pair+age_z, df=9) compared against primary ~0+group+age_z+exp_name (df=14).",
    primary_de_df = prim_ms_de,
    primary_fg_df = prim_ms_fg
  )

  # --- D: COVID-19 excluding Sanger (11 COVID / 0 CTRL) ---
  cov_counts <- read_pseudobulk_counts(file.path(m1_dir, "covid_whole_pbmc_counts.tsv.gz"))
  cov_donors <- read_tsv_strict(file.path(m1_dir, "covid_whole_pbmc_donors.tsv"))
  cov_nosanger <- cov_donors[cov_donors$site != "Sanger", , drop = FALSE]
  stopifnot(nrow(cov_nosanger) == 93L, sum(cov_nosanger$group == "COVID") == 70L, sum(cov_nosanger$group == "CTRL") == 23L)
  cov_nosanger$sex <- factor(cov_nosanger$sex)
  cov_nosanger$site <- factor(cov_nosanger$site)
  cov_nosanger$age_z <- as.numeric(scale(as.numeric(cov_nosanger$age_mid)))

  res_cov_nosanger <- run_sens(
    sensitivity_id = "s6_covid_excl_sanger",
    dataset_label = "COVID19_EMTAB10026",
    comparison_id = "covid_excl_sanger",
    counts_mat = cov_counts,
    donors_df = cov_nosanger,
    case_label = "COVID",
    ctrl_label = "CTRL",
    formula_obj = ~ 0 + group + sex + age_z + site,
    design_formula_str = "~ 0 + group + sex + age_z + site",
    covariate_notes = "Excludes Sanger (11 COVID / 0 CTRL), retaining 70 COVID vs 23 CTRL across Cambridge (28/11) and Ncl (42/12), adjusted for sex, age_z, and site (2 levels).",
    summary_notes = "COVID-19 excluding Sanger (70 vs 23 across sites with case-control overlap) compared against primary adjusted COVID-19 model (81 vs 23).",
    primary_de_df = prim_cov_de,
    primary_fg_df = prim_cov_fg
  )

  models_df <- rbind(res_ms_pair$model_row, res_ms_pair_age$model_row, res_cov_nosanger$model_row)
  summary_df <- rbind(res_ms_pair$sum_row, res_ms_pair_age$sum_row, res_cov_nosanger$sum_row)
  pathways_df <- rbind(res_ms_pair$pw_rows, res_ms_pair_age$pw_rows, res_cov_nosanger$pw_rows)

  write_tsv_strict(models_df, file.path(results_dir, "m6_additional_sensitivity_models.tsv"))
  write_tsv_strict(summary_df, file.path(results_dir, "m6_additional_sensitivity_summary.tsv"))
  write_tsv_strict(pathways_df, file.path(results_dir, "m6_additional_sensitivity_pathways.tsv"))

  list(de_ms_pair = res_ms_pair$de_tbl)
}

# ==============================================================================
# MODULE E: ARHGEF25 donor-level profile & targeted influence audit
# ==============================================================================
run_module_e_arhgef25 <- function(m1_dir, m2_dir, m4_dir, results_dir, voom_ms_full, de_ms_pair) {
  message("[m6-E] Running ARHGEF25 donor-level distribution and influence audit...")

  ms_counts <- read_pseudobulk_counts(file.path(m1_dir, "ms_whole_pbmc_counts.tsv.gz"))
  ms_donors <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  ms_counts <- ms_counts[, ms_donors$donor_id, drop = FALSE]
  lib_sizes <- colSums(ms_counts)

  # Cell-type counts for ARHGEF25
  ct_pb <- read_pseudobulk_counts(file.path(m2_dir, "ms_celltype_pseudobulk.tsv.gz"))
  ar_ct_vec <- if ("ARHGEF25" %in% rownames(ct_pb)) ct_pb["ARHGEF25", ] else numeric(0)

  raw_vec <- as.numeric(ms_counts["ARHGEF25", ms_donors$donor_id])
  cpm_vec <- raw_vec / as.numeric(lib_sizes[ms_donors$donor_id]) * 1e6

  prof <- data.frame(
    donor_id = as.character(ms_donors$donor_id),
    group = as.character(ms_donors$group),
    cohort_role = ifelse(ms_donors$group %in% c("MS2", "HI2"), "primary", "secondary"),
    sex = as.character(ms_donors$sex),
    age_sampling = as.numeric(ms_donors$age_sampling),
    exp_name = as.character(ms_donors$exp_name),
    V_10X = as.character(ms_donors$V_10X),
    batch_pair = as.character(ms_donors$batch_pair),
    n_cells = as.integer(ms_donors$n_cells),
    lib_size = as.numeric(lib_sizes[ms_donors$donor_id]),
    arhgef25_raw_count = as.integer(raw_vec),
    arhgef25_cpm = cpm_vec,
    arhgef25_log2_cpm1 = log2(cpm_vec + 1),
    stringsAsFactors = FALSE
  )

  for (ct in MAJOR_POPS) {
    col_keys <- paste0(prof$donor_id, "__", ct)
    vals <- rep(0L, nrow(prof))
    hit <- col_keys %in% names(ar_ct_vec)
    vals[hit] <- as.integer(ar_ct_vec[col_keys[hit]])
    prof[[paste0("ct_", ct)]] <- vals
  }

  prof <- prof[order(prof$cohort_role, prof$group, -prof$arhgef25_raw_count, prof$exp_name, prof$donor_id), , drop = FALSE]
  rownames(prof) <- NULL
  write_tsv_strict(prof, file.path(results_dir, "m6_arhgef25_donor_profile.tsv"))

  # Influence assessments
  prim_de <- read_tsv_strict(file.path(results_dir, "m1_de_ms_primary.tsv"))
  unadj_de <- read_tsv_strict(file.path(m4_dir, "ms_primary_unadjusted_vs_adjusted_de.tsv"))
  comb_de <- read_tsv_strict(file.path(m4_dir, "ms_combined_ms1_ms2_vs_hi1_hi2_de.tsv"))

  extract_gene_row <- function(tbl, g = "ARHGEF25") {
    idx <- match(g, tbl$gene_symbol)
    if (is.na(idx)) return(list(passed = FALSE, logFC = NA_real_, pval = NA_real_, fdr = NA_real_))
    p_col <- if ("PValue" %in% colnames(tbl)) "PValue" else "P.Value"
    f_col <- if ("FDR" %in% colnames(tbl)) "FDR" else "adj.P.Val"
    list(
      passed = TRUE,
      logFC = as.numeric(tbl$logFC[idx]),
      pval = as.numeric(tbl[[p_col]][idx]),
      fdr = as.numeric(tbl[[f_col]][idx])
    )
  }

  run_ms_subset_check <- function(drop_donors, label, desc) {
    sub_d <- ms_donors[tolower(as.character(ms_donors$is_primary_ms)) %in% c("true", "t", "1"), , drop = FALSE]
    sub_d <- sub_d[!(sub_d$donor_id %in% drop_donors), , drop = FALSE]
    sub_d <- droplevels(sub_d)
    sub_d$group <- factor(sub_d$group, levels = c("HI2", "MS2"))
    sub_d$exp_name <- factor(sub_d$exp_name)
    sub_d$age_z <- as.numeric(scale(as.numeric(sub_d$age_sampling)))
    sub_c <- ms_counts[, sub_d$donor_id, drop = FALSE]

    ar_c <- as.numeric(sub_c["ARHGEF25", ])
    nz_case <- sum(ar_c[sub_d$group == "MS2"] > 0)
    nz_ctrl <- sum(ar_c[sub_d$group == "HI2"] > 0)

    des <- stats::model.matrix(~ 0 + group + age_z + exp_name, data = sub_d)
    colnames(des) <- make.names(colnames(des))
    con <- setNames(rep(0, ncol(des)), colnames(des))
    con["groupMS2"] <- 1
    con["groupHI2"] <- -1

    de_r <- run_edger_ql_de(sub_c, des, sub_d$group, contrast_vec = con)
    ext <- extract_gene_row(de_r$de_table)
    data.frame(
      analysis_model = label,
      n_cases = as.integer(sum(sub_d$group == "MS2")),
      n_controls = as.integer(sum(sub_d$group == "HI2")),
      n_nonzero_cases = as.integer(nz_case),
      n_nonzero_controls = as.integer(nz_ctrl),
      passed_filterByExpr = ext$passed,
      logFC = ext$logFC,
      PValue = ext$pval,
      FDR = ext$fdr,
      assessment = desc,
      stringsAsFactors = FALSE
    )
  }

  e_prim <- extract_gene_row(prim_de)
  e_voom <- extract_gene_row(voom_ms_full)
  e_unadj <- extract_gene_row(unadj_de)
  e_pair <- extract_gene_row(de_ms_pair)
  e_comb <- extract_gene_row(comb_de)

  infl_rows <- list(
    data.frame(
      analysis_model = "primary_edger_ql",
      n_cases = 11L, n_controls = 11L, n_nonzero_cases = 0L, n_nonzero_controls = 2L,
      passed_filterByExpr = e_prim$passed, logFC = e_prim$logFC, PValue = e_prim$pval, FDR = e_prim$fdr,
      assessment = "Only FDR<0.05 gene in primary MS; 100% of counts in 2 HI2 controls (HH-OX-10, HH-OX-14) in batch HE-MK-003; absent from common universe.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      analysis_model = "primary_limma_voom",
      n_cases = 11L, n_controls = 11L, n_nonzero_cases = 0L, n_nonzero_controls = 2L,
      passed_filterByExpr = e_voom$passed, logFC = e_voom$logFC, PValue = e_voom$pval, FDR = e_voom$fdr,
      assessment = "limma-voom sensitivity on identical primary design (~0+group+age_z+exp_name).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      analysis_model = "unadjusted_edger_ql",
      n_cases = 11L, n_controls = 11L, n_nonzero_cases = 0L, n_nonzero_controls = 2L,
      passed_filterByExpr = e_unadj$passed, logFC = e_unadj$logFC, PValue = e_unadj$pval, FDR = e_unadj$fdr,
      assessment = "Unadjusted model (~0+group): fails filterByExpr because min group size=11 requires >=11 expressing donors rather than 2.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      analysis_model = "matched_stratum_edger_ql",
      n_cases = 11L, n_controls = 11L, n_nonzero_cases = 0L, n_nonzero_controls = 2L,
      passed_filterByExpr = e_pair$passed, logFC = e_pair$logFC, PValue = e_pair$pval, FDR = e_pair$fdr,
      assessment = "Matched-stratum sensitivity (~0+group+batch_pair, df=10).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      analysis_model = "combined_ms1_ms2_edger_ql",
      n_cases = 20L, n_controls = 21L, n_nonzero_cases = 0L, n_nonzero_controls = 2L,
      passed_filterByExpr = e_comb$passed, logFC = e_comb$logFC, PValue = e_comb$pval, FDR = e_comb$fdr,
      assessment = "Combined RRMS sensitivity (20 vs 21): 0/19 MS1+HI1 donors express ARHGEF25.",
      stringsAsFactors = FALSE
    ),
    run_ms_subset_check(c("HH-OX-10"), "drop_HH_OX_10", "Dropping 1 of 2 expressing HI2 donors (HH-OX-10, 2,593 UMIs): leaves only 1 expressing donor."),
    run_ms_subset_check(c("HH-OX-14"), "drop_HH_OX_14", "Dropping 1 of 2 expressing HI2 donors (HH-OX-14, 1,128 UMIs): leaves only 1 expressing donor."),
    run_ms_subset_check(c("HH-OX-10", "HH-OX-14"), "drop_HH_OX_10_and_14", "Dropping both expressing HI2 donors: 0 total UMIs across remaining 20 donors."),
    run_ms_subset_check(c("HH-OX-09", "HH-OX-10", "HH-OX-13", "HH-OX-14"), "drop_batch_HE_MK_003", "Dropping entire HE-MK-003 batch (4 donors): 0 total UMIs across remaining 18 donors.")
  )

  infl_df <- do.call(rbind, infl_rows)
  write_tsv_strict(infl_df, file.path(results_dir, "m6_arhgef25_influence.tsv"))
  message("[m6-E] ARHGEF25 influence audit complete: non-zero donors = ", sum(prof$arhgef25_raw_count > 0), "/", nrow(prof))
}

# ==============================================================================
# MODULE F: Covariate-adjusted donor-level immune signature sensitivity & zero-heavy audit
# ==============================================================================
run_module_f_signatures <- function(m1_dir, results_dir) {
  message("[m6-F] Running covariate-adjusted donor-level immune signature models...")

  cov_donors <- read_tsv_strict(file.path(m1_dir, "covid_whole_pbmc_donors.tsv"))
  cov_donors$group <- factor(cov_donors$group, levels = c("CTRL", "COVID"))
  cov_donors$sex <- factor(cov_donors$sex)
  cov_donors$site <- factor(cov_donors$site)
  cov_donors$age_z <- as.numeric(scale(as.numeric(cov_donors$age_mid)))

  ms_donors_all <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  ms_prim <- ms_donors_all[tolower(as.character(ms_donors_all$is_primary_ms)) %in% c("true", "t", "1"), , drop = FALSE]
  ms_prim$group <- factor(ms_prim$group, levels = c("HI2", "MS2"))
  ms_prim$exp_name <- factor(ms_prim$exp_name)
  ms_prim$batch_pair <- factor(ms_prim$batch_pair)
  ms_prim$age_z <- as.numeric(scale(as.numeric(ms_prim$age_sampling)))

  ss_cov <- read_tsv_strict(file.path(results_dir, "m1_singscore_covid.tsv"))
  ss_ms <- read_tsv_strict(file.path(results_dir, "m1_singscore_ms_primary.tsv"))
  ss_sum <- read_tsv_strict(file.path(results_dir, "m1_singscore_summary.tsv"))
  uc_dc <- read_tsv_strict(file.path(results_dir, "m3c_ucell_donor_celltype.tsv"))
  uc_tests <- read_tsv_strict(file.path(results_dir, "m3c_ucell_donor_tests.tsv"))

  fit_one_lm <- function(df, score_col, formula_str, case_coef_name, case_label, ctrl_label,
                         dataset_label, assay_name, cell_type_label, sig_name, model_label,
                         unadj_diff = NA_real_, unadj_p = NA_real_, unadj_fdr = NA_real_) {
    d <- droplevels(df[!is.na(df[[score_col]]), , drop = FALSE])
    vals <- as.numeric(d[[score_col]])
    n_c <- sum(as.character(d$group) == case_label)
    n_h <- sum(as.character(d$group) == ctrl_label)
    pct_zero <- mean(vals == 0)
    sd_val <- stats::sd(vals)
    iqr_val <- stats::IQR(vals)
    is_zero_inv <- (pct_zero >= 0.5) || (!is.finite(sd_val) || sd_val < 1e-8)

    if (is.na(sd_val) || sd_val < 1e-12 || n_c < 2L || n_h < 2L) {
      return(data.frame(
        dataset = dataset_label, assay = assay_name, cell_type = cell_type_label,
        signature_name = sig_name, score_summary = score_col, model_type = model_label,
        design_formula = formula_str, n_cases = as.integer(n_c), n_controls = as.integer(n_h),
        lm_est = 0.0, lm_se = NA_real_, ci_low_95 = NA_real_, ci_high_95 = NA_real_,
        lm_t = NA_real_, lm_p = NA_real_, lm_fdr = NA_real_,
        unadj_diff_median = unadj_diff, unadj_wilcox_p = unadj_p, unadj_wilcox_fdr = unadj_fdr,
        pct_donors_zero = pct_zero, sd_score = sd_val, iqr_score = iqr_val,
        is_zero_heavy_or_invariant = is_zero_inv,
        stringsAsFactors = FALSE
      ))
    }

    # Re-standardize age_z on subset if present
    if ("age_mid" %in% colnames(d)) {
      d$age_z <- as.numeric(scale(as.numeric(d$age_mid)))
    } else if ("age_sampling" %in% colnames(d)) {
      d$age_z <- as.numeric(scale(as.numeric(d$age_sampling)))
    }

    fit <- stats::lm(stats::as.formula(paste(score_col, formula_str)), data = d)
    sm <- summary(fit)$coefficients
    ci <- suppressMessages(stats::confint(fit))
    est <- as.numeric(sm[case_coef_name, "Estimate"])
    se <- as.numeric(sm[case_coef_name, "Std. Error"])
    tval <- as.numeric(sm[case_coef_name, "t value"])
    pval <- as.numeric(sm[case_coef_name, "Pr(>|t|)"])
    cil <- as.numeric(ci[case_coef_name, 1])
    cih <- as.numeric(ci[case_coef_name, 2])

    data.frame(
      dataset = dataset_label, assay = assay_name, cell_type = cell_type_label,
      signature_name = sig_name, score_summary = score_col, model_type = model_label,
      design_formula = formula_str, n_cases = as.integer(n_c), n_controls = as.integer(n_h),
      lm_est = est, lm_se = se, ci_low_95 = cil, ci_high_95 = cih,
      lm_t = tval, lm_p = pval, lm_fdr = NA_real_,
      unadj_diff_median = unadj_diff, unadj_wilcox_p = unadj_p, unadj_wilcox_fdr = unadj_fdr,
      pct_donors_zero = pct_zero, sd_score = sd_val, iqr_score = iqr_val,
      is_zero_heavy_or_invariant = is_zero_inv,
      stringsAsFactors = FALSE
    )
  }

  rows <- list()

  # 1. Prioritized whole-PBMC singscore signatures (6 axes)
  ss_sigs <- c("IFN_alpha", "IFN_gamma", "Inflammatory", "TNF_NFkB", "IL6_JAK_STAT3", "Antigen_Presentation")
  for (sig in ss_sigs) {
    # COVID primary & excl Sanger
    sc_sub <- merge(ss_cov[ss_cov$signature_name == sig, c("donor_id", "TotalScore")], cov_donors, by = "donor_id")
    u_row <- ss_sum[ss_sum$dataset == "COVID19_EMTAB10026" & ss_sum$signature_name == sig, ]
    rows[[length(rows) + 1L]] <- fit_one_lm(
      sc_sub, "TotalScore", "~ group + sex + age_z + site", "groupCOVID", "COVID", "CTRL",
      "COVID19_EMTAB10026", "singscore", "Whole_PBMC", sig, "primary_adjusted",
      as.numeric(u_row$diff_median[1]), as.numeric(u_row$wilcox_p[1]), as.numeric(u_row$wilcox_fdr[1])
    )
    sc_nosang <- droplevels(sc_sub[sc_sub$site != "Sanger", , drop = FALSE])
    rows[[length(rows) + 1L]] <- fit_one_lm(
      sc_nosang, "TotalScore", "~ group + sex + age_z + site", "groupCOVID", "COVID", "CTRL",
      "COVID19_EMTAB10026", "singscore", "Whole_PBMC", sig, "excl_sanger_adjusted",
      as.numeric(u_row$diff_median[1]), as.numeric(u_row$wilcox_p[1]), as.numeric(u_row$wilcox_fdr[1])
    )

    # MS primary & matched-stratum
    sm_sub <- merge(ss_ms[ss_ms$signature_name == sig, c("donor_id", "TotalScore")], ms_prim, by = "donor_id")
    um_row <- ss_sum[ss_sum$dataset == "MS_GSE144744" & ss_sum$signature_name == sig, ]
    rows[[length(rows) + 1L]] <- fit_one_lm(
      sm_sub, "TotalScore", "~ group + age_z + exp_name", "groupMS2", "MS2", "HI2",
      "MS_GSE144744", "singscore", "Whole_PBMC", sig, "primary_adjusted",
      as.numeric(um_row$diff_median[1]), as.numeric(um_row$wilcox_p[1]), as.numeric(um_row$wilcox_fdr[1])
    )
    rows[[length(rows) + 1L]] <- fit_one_lm(
      sm_sub, "TotalScore", "~ group + batch_pair", "groupMS2", "MS2", "HI2",
      "MS_GSE144744", "singscore", "Whole_PBMC", sig, "matched_stratum",
      as.numeric(um_row$diff_median[1]), as.numeric(um_row$wilcox_p[1]), as.numeric(um_row$wilcox_fdr[1])
    )
  }

  # 2. Prioritized UCell signatures across All_PBMC + 6 canonical populations
  uc_sigs <- c("Type_I_IFN", "Type_II_IFN", "Inflammatory", "Antigen_Presentation", "Immune_Regulatory")
  uc_cts <- c("All_PBMC", MAJOR_POPS)

  for (ct in uc_cts) {
    for (sig in uc_sigs) {
      # Determine score summary metrics to fit (always median_ucell; plus mean_ucell for Immune_Regulatory)
      score_cols <- if (sig == "Immune_Regulatory" && ct %in% c("All_PBMC", "CD4_T", "CD8_T", "NK")) {
        c("median_ucell", "mean_ucell")
      } else {
        c("median_ucell")
      }

      for (sc_col in score_cols) {
        # COVID (All_PBMC retains all 104 donors matching M3C donor tests; individual cell types require >=30 cells)
        sub_c <- uc_dc[uc_dc$dataset == "COVID19_EMTAB10026" & uc_dc$cell_type == ct & uc_dc$signature_name == sig &
                         (ct == "All_PBMC" | as.integer(uc_dc$n_cells) >= 30L), c("donor_id", "median_ucell", "mean_ucell"), drop = FALSE]
        sub_c <- merge(sub_c, cov_donors, by = "donor_id")
        ut_c <- uc_tests[uc_tests$dataset == "COVID19_EMTAB10026" & uc_tests$cell_type == ct & uc_tests$signature_name == sig, ]
        u_diff <- if (nrow(ut_c) == 1L && sc_col == "median_ucell") as.numeric(ut_c$diff_median[1]) else NA_real_
        u_p <- if (nrow(ut_c) == 1L && sc_col == "median_ucell") as.numeric(ut_c$wilcox_p[1]) else NA_real_
        u_fdr <- if (nrow(ut_c) == 1L && sc_col == "median_ucell") as.numeric(ut_c$wilcox_fdr[1]) else NA_real_
        if (sc_col == "mean_ucell" && nrow(sub_c) >= 4L) {
          xc <- sub_c[[sc_col]][sub_c$group == "COVID"]
          xh <- sub_c[[sc_col]][sub_c$group == "CTRL"]
          u_diff <- stats::median(xc) - stats::median(xh)
          u_p <- stats::wilcox.test(xc, xh, exact = FALSE)$p.value
        }
        rows[[length(rows) + 1L]] <- fit_one_lm(
          sub_c, sc_col, "~ group + sex + age_z + site", "groupCOVID", "COVID", "CTRL",
          "COVID19_EMTAB10026", "UCell", ct, sig, "primary_adjusted",
          u_diff, u_p, u_fdr
        )

        # MS primary (All_PBMC retains all 22 primary donors; individual cell types require >=30 cells)
        sub_m <- uc_dc[uc_dc$dataset == "MS_GSE144744" & uc_dc$cell_type == ct & uc_dc$signature_name == sig &
                         uc_dc$group %in% c("MS2", "HI2") & (ct == "All_PBMC" | as.integer(uc_dc$n_cells) >= 30L),
                       c("donor_id", "median_ucell", "mean_ucell"), drop = FALSE]
        sub_m <- merge(sub_m, ms_prim, by = "donor_id")
        ut_m <- uc_tests[uc_tests$dataset == "MS_GSE144744" & uc_tests$cell_type == ct & uc_tests$signature_name == sig, ]
        um_diff <- if (nrow(ut_m) == 1L && sc_col == "median_ucell") as.numeric(ut_m$diff_median[1]) else NA_real_
        um_p <- if (nrow(ut_m) == 1L && sc_col == "median_ucell") as.numeric(ut_m$wilcox_p[1]) else NA_real_
        um_fdr <- if (nrow(ut_m) == 1L && sc_col == "median_ucell") as.numeric(ut_m$wilcox_fdr[1]) else NA_real_
        if (sc_col == "mean_ucell" && nrow(sub_m) >= 4L) {
          xm <- sub_m[[sc_col]][sub_m$group == "MS2"]
          xh <- sub_m[[sc_col]][sub_m$group == "HI2"]
          um_diff <- stats::median(xm) - stats::median(xh)
          um_p <- stats::wilcox.test(xm, xh, exact = FALSE)$p.value
        }
        rows[[length(rows) + 1L]] <- fit_one_lm(
          sub_m, sc_col, "~ group + age_z + exp_name", "groupMS2", "MS2", "HI2",
          "MS_GSE144744", "UCell", ct, sig, "primary_adjusted",
          um_diff, um_p, um_fdr
        )
        # Also fit matched-stratum on All_PBMC where all 11 pairs are complete
        if (ct == "All_PBMC") {
          rows[[length(rows) + 1L]] <- fit_one_lm(
            sub_m, sc_col, "~ group + batch_pair", "groupMS2", "MS2", "HI2",
            "MS_GSE144744", "UCell", ct, sig, "matched_stratum",
            um_diff, um_p, um_fdr
          )
        }
      }
    }
  }

  sig_df <- do.call(rbind, rows)
  # BH adjust within (dataset, assay, score_summary, model_type)
  fam_key <- paste(sig_df$dataset, sig_df$assay, sig_df$score_summary, sig_df$model_type, sep = "|")
  for (fk in unique(fam_key)) {
    idx <- which(fam_key == fk)
    sig_df$lm_fdr[idx] <- stats::p.adjust(sig_df$lm_p[idx], method = "BH")
  }
  rownames(sig_df) <- NULL
  write_tsv_strict(sig_df, file.path(results_dir, "m6_signature_adjusted_models.tsv"))

  n_inv <- sum(sig_df$is_zero_heavy_or_invariant, na.rm = TRUE)
  message(sprintf("[m6-F] Signature adjusted models complete: rows=%d, zero_heavy_or_invariant=%d", nrow(sig_df), n_inv))
}

# ==============================================================================
# SECTION 3: M3B Donor-Level Bootstrap Uncertainty & Other_PBMC Routing
# ==============================================================================
run_m3b_donor_uncertainty <- function(m3b_dir, results_dir) {
  message("[m6-M3B] Computing donor-level bootstrap uncertainty (matched_6pop & all_qualifying) & Other_PBMC routing...")

  read_gz_tsv <- function(p) {
    data.table::fread(cmd = paste("gzip -dc", shQuote(p)), sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
  }

  boot_donor_summary <- function(vec, B = 2000L) {
    v <- as.numeric(vec)
    v <- v[is.finite(v)]
    n <- length(v)
    if (n < 2L) {
      return(c(
        n = n, med = if (n == 1L) v[1] else NA_real_, q25 = NA_real_, q75 = NA_real_,
        mean = if (n == 1L) v[1] else NA_real_, sd = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_
      ))
    }
    set.seed(20261202)
    b_means <- replicate(B, mean(sample(v, size = n, replace = TRUE)))
    qs <- stats::quantile(b_means, probs = c(0.025, 0.975), names = FALSE)
    c(
      n = n,
      med = stats::median(v),
      q25 = as.numeric(stats::quantile(v, 0.25, names = FALSE)),
      q75 = as.numeric(stats::quantile(v, 0.75, names = FALSE)),
      mean = mean(v),
      sd = stats::sd(v),
      ci_lo = qs[1],
      ci_hi = qs[2]
    )
  }

  configs <- list(
    list(
      direction = "covid_ref_to_ms",
      proj = file.path(m3b_dir, "covid_ref_to_ms_query_projected.tsv.gz"),
      eval = file.path(m3b_dir, "ms_query_eval_labels.tsv"),
      subsets = list(
        MS2_vs_HI2 = c("MS2", "HI2"),
        MS1_vs_HI1 = c("MS1", "HI1"),
        `MS1+MS2_vs_HI1+HI2` = c("MS1", "MS2", "HI1", "HI2")
      )
    ),
    list(
      direction = "ms_ref_to_covid",
      proj = file.path(m3b_dir, "ms_ref_to_covid_query_projected.tsv.gz"),
      eval = file.path(m3b_dir, "covid_query_eval_labels.tsv"),
      subsets = list(
        COVID_vs_CTRL = c("COVID", "CTRL")
      )
    )
  )

  unc_rows <- list()
  route_rows <- list()

  for (cfg in configs) {
    proj <- read_gz_tsv(cfg$proj)
    ev <- read_tsv_strict(cfg$eval)
    # Remove any pre-merged eval column from proj before joining authoritative eval key
    proj$true_canonical_cell_type <- NULL
    df <- merge(proj, ev[, c("cell_id", "true_canonical_cell_type")], by = "cell_id", all.x = TRUE)
    stopifnot(!any(is.na(df$true_canonical_cell_type)))

    for (cs_name in names(cfg$subsets)) {
      grps <- cfg$subsets[[cs_name]]
      sub_cs <- df[df$group %in% grps, , drop = FALSE]

      # Other_PBMC routing at threshold 0.50
      oth <- sub_cs[sub_cs$true_canonical_cell_type == "Other_PBMC", , drop = FALSE]
      if (nrow(oth) > 0L) {
        pred_call <- ifelse(oth$prediction_score_max >= 0.50, oth$predicted_raw, "rejected_unassigned")
        for (pc in c(MAJOR_POPS, "rejected_unassigned")) {
          idx <- pred_call == pc
          n_c <- sum(idx)
          route_rows[[length(route_rows) + 1L]] <- data.frame(
            direction = cfg$direction,
            cohort_subset = cs_name,
            predicted_cell_type = pc,
            n_cells = as.integer(n_c),
            total_other_pbmc = as.integer(nrow(oth)),
            prop_of_other_pbmc = n_c / nrow(oth),
            median_pred_score = if (n_c > 0L) stats::median(oth$prediction_score_max[idx]) else NA_real_,
            stringsAsFactors = FALSE
          )
        }
      }

      for (qs_name in c("matched_6pop", "all_qualifying")) {
        sub_q <- if (qs_name == "matched_6pop") {
          sub_cs[sub_cs$true_canonical_cell_type %in% MAJOR_POPS, , drop = FALSE]
        } else {
          sub_cs
        }
        donors <- sort(unique(sub_q$donor_id))

        for (thr in c(0.50, 0.60)) {
          per_d <- lapply(donors, function(d) {
            sd_df <- sub_q[sub_q$donor_id == d, , drop = FALSE]
            acc <- sd_df$prediction_score_max >= thr
            data.frame(
              donor_id = d,
              agreement_accepted = if (any(acc)) mean(sd_df$predicted_raw[acc] == sd_df$true_canonical_cell_type[acc]) else NA_real_,
              agreement_raw = mean(sd_df$predicted_raw == sd_df$true_canonical_cell_type),
              coverage_rate = mean(acc),
              rejection_rate = 1.0 - mean(acc),
              median_pred_score = stats::median(sd_df$prediction_score_max),
              stringsAsFactors = FALSE
            )
          })
          per_d_df <- do.call(rbind, per_d)

          for (m_name in c("agreement_accepted", "agreement_raw", "coverage_rate", "rejection_rate", "median_pred_score")) {
            st <- boot_donor_summary(per_d_df[[m_name]])
            unc_rows[[length(unc_rows) + 1L]] <- data.frame(
              direction = cfg$direction,
              cohort_subset = cs_name,
              query_subset = qs_name,
              rejection_threshold = thr,
              metric = m_name,
              n_donors = as.integer(st["n"]),
              donor_median = as.numeric(st["med"]),
              donor_iqr_q25 = as.numeric(st["q25"]),
              donor_iqr_q75 = as.numeric(st["q75"]),
              donor_mean = as.numeric(st["mean"]),
              donor_sd = as.numeric(st["sd"]),
              boot_ci_low_95 = as.numeric(st["ci_lo"]),
              boot_ci_high_95 = as.numeric(st["ci_hi"]),
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
  }

  unc_df <- do.call(rbind, unc_rows)
  route_df <- do.call(rbind, route_rows)
  write_tsv_strict(unc_df, file.path(results_dir, "m6_m3b_donor_uncertainty.tsv"))
  write_tsv_strict(route_df, file.path(results_dir, "m6_m3b_other_pbmc_routing.tsv"))
  message(sprintf("[m6-M3B] Donor uncertainty rows=%d, Other_PBMC routing rows=%d", nrow(unc_df), nrow(route_df)))
}

main <- function() {
  scratch_root <- get_scratch_root()
  m1_dir <- file.path(scratch_root, "intermediates", "m1")
  m2_dir <- file.path(scratch_root, "intermediates", "m2")
  m3b_dir <- file.path(scratch_root, "intermediates", "m3b")
  m4_dir <- file.path(scratch_root, "intermediates", "m4")
  m6_dir <- file.path(scratch_root, "intermediates", "m6")
  results_dir <- file.path(repo_root, "results")
  if (!dir.exists(m6_dir)) dir.create(m6_dir, recursive = TRUE, showWarnings = FALSE)

  mod_a <- run_module_a_camera(m1_dir, results_dir, m6_dir)
  mod_cd <- run_modules_cd_sensitivities(
    m1_dir, results_dir, m6_dir,
    mod_a$common_universe, mod_a$fg_bundle, mod_a$fg_sets_70
  )
  run_module_e_arhgef25(m1_dir, m2_dir, m4_dir, results_dir, mod_a$voom_ms_full, mod_cd$de_ms_pair)
  run_module_f_signatures(m1_dir, results_dir)
  run_m3b_donor_uncertainty(m3b_dir, results_dir)

  message("[m6_remediation] All M6 scientific remediation analyses completed successfully.")
}

main()
