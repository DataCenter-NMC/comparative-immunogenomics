#!/usr/bin/env Rscript
# V2-M1: Independent MS Sorted-Cell Bulk RNA-seq (GSE137143) DE & Pathway Analysis.
# Strictly executes independently within CD4_T, CD8_T, and CD14_Mono (never combining
# compartments from the same donor or synthesizing artificial whole-PBMC profiles).
# Follows frozen rules in V2_PROTOCOL.md §2 and SPEC.md §4.2.

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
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
source(file.path(script_dir, "common", "v2_utils.R"))

COMPARTMENTS <- list(
  list(short = "CD4_T", file_tag = "cd4", ms_sc_match = "CD4_T", de_out = "v2_m1_gse137143_de_cd4.tsv"),
  list(short = "CD8_T", file_tag = "cd8", ms_sc_match = "CD8_T", de_out = "v2_m1_gse137143_de_cd8.tsv"),
  list(short = "CD14_Mono", file_tag = "cd14", ms_sc_match = "Classical_Mono", de_out = "v2_m1_gse137143_de_cd14.tsv")
)

NEDDYLATION_GENES <- c(
  "NAE1", "UBA3", "NEDD8", "UBE2M", "UBE2F", "RBX1", "RNF7",
  "CUL1", "CUL2", "CUL3", "CUL4A", "CUL4B", "CUL5", "COPS5", "SENP8", "DCUN1D1"
)

build_v2_m1_pathway_panel <- function(repo_root) {
  fg_bundle <- get_fgsea_immune_pathways()
  m4_path <- file.path(repo_root, "results", "m4_cross_disease_pathways.tsv")
  if (file.exists(m4_path)) {
    m4_df <- read_tsv_strict(m4_path)
    pw_70 <- as.character(m4_df$pathway_id)
  } else {
    # Fallback: deterministic size filter [15, 500] matching V1 70-pathway panel
    lens <- lengths(fg_bundle$pathways)
    pw_70 <- names(fg_bundle$pathways)[lens >= 15L & lens <= 500L]
  }
  stopifnot(length(pw_70) == 70L, all(pw_70 %in% names(fg_bundle$pathways)))

  reactome_all <- get_reactome_list()
  if (!"REACTOME_NEDDYLATION" %in% names(reactome_all)) {
    stop("REACTOME_NEDDYLATION missing from msigdbr Reactome collection.")
  }

  pw_list <- c(
    fg_bundle$pathways[pw_70],
    list(REACTOME_NEDDYLATION = reactome_all[["REACTOME_NEDDYLATION"]])
  )
  meta_70 <- fg_bundle$meta[match(pw_70, fg_bundle$meta$pathway_id), c("pathway_id", "collection"), drop = FALSE]
  meta_ned <- data.frame(
    pathway_id = "REACTOME_NEDDYLATION",
    collection = "C2:CP:REACTOME_NEDDYLATION",
    stringsAsFactors = FALSE
  )
  meta_df <- rbind(meta_70, meta_ned)
  rownames(meta_df) <- NULL

  list(
    pathways = pw_list,
    meta = meta_df,
    msigdb_version = fg_bundle$msigdb_version
  )
}

run_edger_with_group_filter <- function(counts_mat, design, group_vec, contrast_vec) {
  verify_raw_umi_matrix(counts_mat)
  qr_des <- qr(design)
  if (qr_des$rank < ncol(design) || (nrow(design) - qr_des$rank) <= 0L) {
    stop("Invalid design matrix rank or residual df.")
  }
  y <- edgeR::DGEList(counts = counts_mat, group = factor(group_vec))
  keep <- edgeR::filterByExpr(y, group = y$samples$group, min.count = 10, min.total.count = 15)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, contrast = contrast_vec)

  tab <- qlf$table
  tab$gene_symbol <- rownames(tab)
  tab$FDR <- stats::p.adjust(tab$PValue, method = "BH")
  tab <- tab[, c("gene_symbol", "logFC", "logCPM", "F", "PValue", "FDR"), drop = FALSE]
  tab <- tab[order(tab$FDR, tab$PValue, -abs(tab$logFC)), , drop = FALSE]
  rownames(tab) <- NULL

  list(de_table = tab, dge_filtered = y, fit = fit, n_genes_tested = nrow(tab))
}

run_fgsea_v2 <- function(de_tbl, pw_bundle) {
  stats_vec <- sign(as.numeric(de_tbl$logFC)) * sqrt(pmax(0, as.numeric(de_tbl$F)))
  names(stats_vec) <- as.character(de_tbl$gene_symbol)
  stats_vec <- stats_vec[!is.na(stats_vec) & is.finite(stats_vec)]
  stats_vec <- sort(stats_vec, decreasing = TRUE)

  set.seed(20261202L)
  fg <- fgsea::fgseaMultilevel(
    pathways = pw_bundle$pathways,
    stats = stats_vec,
    minSize = 15L,
    maxSize = 500L,
    nPermSimple = 10000L,
    eps = 0,
    BPPARAM = BiocParallel::SerialParam()
  )
  fg_df <- as.data.frame(fg)
  fg_df$leadingEdge <- vapply(fg_df$leadingEdge, serialize_list_col, character(1L), empty_token = "NONE")
  names(fg_df)[names(fg_df) == "pathway"] <- "pathway_id"
  fg_df
}

main <- function() {
  repo_root <- get_repo_root()
  m1_dir <- get_v2_intermediates_dir("m1")
  results_dir <- file.path(repo_root, "results")

  gene_annot <- read_tsv_strict(file.path(m1_dir, "gse137143_gene_annotation.tsv"))
  entrez_map <- stats::setNames(as.character(gene_annot$entrez_ids), as.character(gene_annot$gene_symbol))
  is_pc_map <- stats::setNames(tolower(as.character(gene_annot$is_protein_coding)) %in% c("true", "t", "1"), as.character(gene_annot$gene_symbol))
  gtype_map <- stats::setNames(as.character(gene_annot$gene_types), as.character(gene_annot$gene_symbol))

  ms_sc_de_path <- file.path(results_dir, "m2_celltype_de_ms_primary.tsv")
  ms_sc_de <- if (file.exists(ms_sc_de_path)) read_tsv_strict(ms_sc_de_path) else NULL

  pw_bundle <- build_v2_m1_pathway_panel(repo_root)

  diag_rows <- list()
  summary_rows <- list()
  pw_all_rows <- list()
  kim_rows <- list()
  donor_expr_rows <- list()

  for (cfg in COMPARTMENTS) {
    ct_short <- cfg$short
    ftag <- cfg$file_tag
    message(sprintf("[v2_m1_de] === Processing %s ===", ct_short))

    # 1. Load primary NCBI counts & metadata
    counts_mat <- read_tsv_matrix(file.path(m1_dir, sprintf("gse137143_%s_ncbi_counts.tsv.gz", ftag)))
    meta_df <- read_tsv_strict(file.path(m1_dir, sprintf("gse137143_%s_metadata.tsv", ftag)))
    stopifnot(identical(meta_df$gsm_id, colnames(counts_mat)))
    stopifnot(length(unique(meta_df$donor_id)) == nrow(meta_df))
    verify_raw_umi_matrix(counts_mat)

    # Primary design: ~ 0 + group + gender (retaining 100% of eligible RR & HC donors)
    des_prim <- build_safe_design(
      meta_df = meta_df,
      group_col = "group",
      case_label = "RR",
      ctrl_label = "HC",
      covariates = c("gender"),
      numeric_cols = character(0L)
    )
    # Note: meta_df uses column 'sex' from prepare script; harmonize to 'gender' if needed
    if (!"gender" %in% colnames(meta_df) && "sex" %in% colnames(meta_df)) {
      meta_df$gender <- meta_df$sex
      des_prim <- build_safe_design(
        meta_df = meta_df,
        group_col = "group",
        case_label = "RR",
        ctrl_label = "HC",
        covariates = c("gender"),
        numeric_cols = character(0L)
      )
    }

    diag_prim <- check_design_diagnostics(
      design = des_prim$design,
      group_vec = as.character(meta_df$group),
      dataset = "MS_GSE137143",
      analysis_id = ct_short,
      design_formula_str = des_prim$formula_str,
      case_label = "RR",
      ctrl_label = "HC",
      contrast_vec = des_prim$contrast_vec,
      true_biological_pairing = FALSE,
      covariate_notes = paste("Primary NCBI counts; 1 profile/donor; *rep sole profiles retained;", des_prim$notes)
    )
    stopifnot(isTRUE(diag_prim$is_full_rank), isTRUE(diag_prim$disease_contrast_estimable), diag_prim$residual_df > 0L)
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      cell_type = ct_short,
      model_id = "ncbi_primary",
      quantification_source = "NCBI_GRCh38.p13_raw_counts",
      design_formula = diag_prim$design_formula,
      n_cases = diag_prim$n_cases,
      n_controls = diag_prim$n_controls,
      n_coef = diag_prim$n_coef,
      matrix_rank = diag_prim$matrix_rank,
      is_full_rank = diag_prim$is_full_rank,
      residual_df = diag_prim$residual_df,
      disease_contrast_estimable = diag_prim$disease_contrast_estimable,
      true_biological_pairing = FALSE,
      covariate_notes = diag_prim$covariate_notes,
      stringsAsFactors = FALSE
    )

    # edgeR QL + limma-voom on identical filtered gene universe
    edger_prim <- run_edger_with_group_filter(
      counts_mat = counts_mat,
      design = des_prim$design,
      group_vec = as.character(meta_df$group),
      contrast_vec = des_prim$contrast_vec
    )
    tested_genes <- edger_prim$de_table$gene_symbol

    voom_prim <- run_limma_voom_de(
      counts_mat = counts_mat,
      design = des_prim$design,
      group_vec = as.character(meta_df$group),
      contrast_vec = des_prim$contrast_vec,
      keep_genes = tested_genes
    )

    # Export TMM log2-CPM matrix to scratch for Worker C (V2-M4/M5)
    tmm_logcpm <- edgeR::cpm(edger_prim$dge_filtered, log = TRUE, prior.count = 1)
    colnames(tmm_logcpm) <- meta_df$donor_id
    tmm_out_df <- data.frame(gene_symbol = rownames(tmm_logcpm), tmm_logcpm, check.names = FALSE, stringsAsFactors = FALSE)
    tmp_cpm <- file.path(m1_dir, sprintf("gse137143_%s_tmm_logcpm.tsv", ftag))
    data.table::fwrite(tmm_out_df, file = tmp_cpm, sep = "\t", quote = FALSE, na = "NA")
    system2("gzip", args = c("-f", tmp_cpm))

    # Merge edgeR + voom DE table
    de_merged <- merge(
      edger_prim$de_table,
      voom_prim$de_table[, c("gene_symbol", "logFC_voom", "ci_low_95_voom", "ci_high_95_voom", "PValue_voom", "FDR_voom")],
      by = "gene_symbol",
      all.x = TRUE,
      sort = FALSE
    )

    sc_genes <- if (!is.null(ms_sc_de)) {
      unique(ms_sc_de$gene_symbol[ms_sc_de$cell_type == cfg$ms_sc_match])
    } else {
      character(0L)
    }

    de_merged$entrez_ids <- unname(entrez_map[de_merged$gene_symbol])
    de_merged$entrez_ids[is.na(de_merged$entrez_ids)] <- "NA"
    de_merged$dataset <- "MS_GSE137143"
    de_merged$cell_type <- ct_short
    de_merged$n_cases <- diag_prim$n_cases
    de_merged$n_controls <- diag_prim$n_controls
    de_merged$in_common_ms_universe <- de_merged$gene_symbol %in% sc_genes

    de_cols_order <- c(
      "gene_symbol", "entrez_ids", "dataset", "cell_type", "n_cases", "n_controls",
      "logFC", "logFC_voom", "ci_low_95_voom", "ci_high_95_voom",
      "logCPM", "F", "PValue", "FDR", "PValue_voom", "FDR_voom", "in_common_ms_universe"
    )
    de_merged <- de_merged[, de_cols_order, drop = FALSE]
    de_merged <- de_merged[order(de_merged$FDR, de_merged$PValue, -abs(de_merged$logFC)), , drop = FALSE]
    rownames(de_merged) <- NULL
    write_tsv_strict(de_merged, file.path(results_dir, cfg$de_out))

    # 2. Age-adjusted complete-case sensitivity (~ 0 + group + gender + age_z)
    meta_df$age_num <- suppressWarnings(as.numeric(meta_df$age_at_exam))
    age_keep <- is.finite(meta_df$age_num)
    meta_age <- droplevels(meta_df[age_keep, , drop = FALSE])
    counts_age <- counts_mat[, meta_age$gsm_id, drop = FALSE]
    meta_age$age_z <- as.numeric(scale(meta_age$age_num))

    des_age <- build_safe_design(
      meta_df = meta_age,
      group_col = "group",
      case_label = "RR",
      ctrl_label = "HC",
      covariates = c("gender", "age_z"),
      numeric_cols = c("age_z")
    )
    diag_age <- check_design_diagnostics(
      design = des_age$design,
      group_vec = as.character(meta_age$group),
      dataset = "MS_GSE137143",
      analysis_id = ct_short,
      design_formula_str = des_age$formula_str,
      case_label = "RR",
      ctrl_label = "HC",
      contrast_vec = des_age$contrast_vec,
      true_biological_pairing = FALSE,
      covariate_notes = paste("Complete-case age-adjusted sensitivity;", des_age$notes)
    )
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      cell_type = ct_short,
      model_id = "ncbi_age_adjusted",
      quantification_source = "NCBI_GRCh38.p13_raw_counts",
      design_formula = diag_age$design_formula,
      n_cases = diag_age$n_cases,
      n_controls = diag_age$n_controls,
      n_coef = diag_age$n_coef,
      matrix_rank = diag_age$matrix_rank,
      is_full_rank = diag_age$is_full_rank,
      residual_df = diag_age$residual_df,
      disease_contrast_estimable = diag_age$disease_contrast_estimable,
      true_biological_pairing = FALSE,
      covariate_notes = diag_age$covariate_notes,
      stringsAsFactors = FALSE
    )
    edger_age <- run_edger_with_group_filter(
      counts_mat = counts_age,
      design = des_age$design,
      group_vec = as.character(meta_age$group),
      contrast_vec = des_age$contrast_vec
    )
    write_tsv_strict(edger_age$de_table, file.path(m1_dir, sprintf("gse137143_%s_age_adjusted_de.tsv", ftag)))

    # 3. RSEM round(expected_count) sensitivity (~ 0 + group + gender)
    rsem_mat <- read_tsv_matrix(file.path(m1_dir, sprintf("gse137143_%s_rsem_counts.tsv.gz", ftag)))
    rsem_meta <- read_tsv_strict(file.path(m1_dir, sprintf("gse137143_%s_rsem_metadata.tsv", ftag)))
    stopifnot(identical(rsem_meta$gsm_id, colnames(rsem_mat)))
    if (!"gender" %in% colnames(rsem_meta) && "sex" %in% colnames(rsem_meta)) {
      rsem_meta$gender <- rsem_meta$sex
    }
    des_rsem <- build_safe_design(
      meta_df = rsem_meta,
      group_col = "group",
      case_label = "RR",
      ctrl_label = "HC",
      covariates = c("gender"),
      numeric_cols = character(0L)
    )
    diag_rsem <- check_design_diagnostics(
      design = des_rsem$design,
      group_vec = as.character(rsem_meta$group),
      dataset = "MS_GSE137143",
      analysis_id = ct_short,
      design_formula_str = des_rsem$formula_str,
      case_label = "RR",
      ctrl_label = "HC",
      contrast_vec = des_rsem$contrast_vec,
      true_biological_pairing = FALSE,
      covariate_notes = paste("RSEM round(expected_count) sensitivity;", des_rsem$notes)
    )
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      cell_type = ct_short,
      model_id = "rsem_expected_count",
      quantification_source = "RSEM_round_expected_count",
      design_formula = diag_rsem$design_formula,
      n_cases = diag_rsem$n_cases,
      n_controls = diag_rsem$n_controls,
      n_coef = diag_rsem$n_coef,
      matrix_rank = diag_rsem$matrix_rank,
      is_full_rank = diag_rsem$is_full_rank,
      residual_df = diag_rsem$residual_df,
      disease_contrast_estimable = diag_rsem$disease_contrast_estimable,
      true_biological_pairing = FALSE,
      covariate_notes = diag_rsem$covariate_notes,
      stringsAsFactors = FALSE
    )
    edger_rsem <- run_edger_with_group_filter(
      counts_mat = rsem_mat,
      design = des_rsem$design,
      group_vec = as.character(rsem_meta$group),
      contrast_vec = des_rsem$contrast_vec
    )
    write_tsv_strict(edger_rsem$de_table, file.path(m1_dir, sprintf("gse137143_%s_rsem_de.tsv", ftag)))

    # Concordance metrics
    rho_edger_voom <- stats::cor(de_merged$logFC, de_merged$logFC_voom, method = "spearman", use = "complete.obs")
    shared_nr <- intersect(de_merged$gene_symbol, edger_rsem$de_table$gene_symbol)
    rho_ncbi_rsem <- stats::cor(
      de_merged$logFC[match(shared_nr, de_merged$gene_symbol)],
      edger_rsem$de_table$logFC[match(shared_nr, edger_rsem$de_table$gene_symbol)],
      method = "spearman",
      use = "complete.obs"
    )
    shared_na <- intersect(de_merged$gene_symbol, edger_age$de_table$gene_symbol)
    rho_ncbi_age <- stats::cor(
      de_merged$logFC[match(shared_na, de_merged$gene_symbol)],
      edger_age$de_table$logFC[match(shared_na, edger_age$de_table$gene_symbol)],
      method = "spearman",
      use = "complete.obs"
    )

    get_gene_stats <- function(tbl, g) {
      idx <- match(g, tbl$gene_symbol)
      if (is.na(idx)) return(list(tested = FALSE, logfc = NA_real_, pval = NA_real_, fdr = NA_real_))
      list(
        tested = TRUE,
        logfc = as.numeric(tbl$logFC[idx]),
        pval = as.numeric(tbl$PValue[idx]),
        fdr = as.numeric(tbl$FDR[idx])
      )
    }

    ar_s <- get_gene_stats(de_merged, "ARHGEF25")
    nae_s <- get_gene_stats(de_merged, "NAE1")
    nae_age <- get_gene_stats(edger_age$de_table, "NAE1")
    nae_rsem <- get_gene_stats(edger_rsem$de_table, "NAE1")

    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      cell_type = ct_short,
      n_cases = diag_prim$n_cases,
      n_controls = diag_prim$n_controls,
      n_genes_tested_edger = nrow(de_merged),
      n_sig_edger_fdr05 = sum(de_merged$FDR < 0.05, na.rm = TRUE),
      n_sig_voom_fdr05 = sum(de_merged$FDR_voom < 0.05, na.rm = TRUE),
      spearman_logfc_edger_vs_voom = rho_edger_voom,
      spearman_logfc_ncbi_vs_rsem = rho_ncbi_rsem,
      n_sig_rsem_fdr05 = sum(edger_rsem$de_table$FDR < 0.05, na.rm = TRUE),
      arhgef25_tested = ar_s$tested,
      arhgef25_logfc = ar_s$logfc,
      arhgef25_fdr = ar_s$fdr,
      nae1_logfc = nae_s$logfc,
      nae1_fdr = nae_s$fdr,
      stringsAsFactors = FALSE
    )

    message(sprintf(
      "[v2_m1_de] %s: tested=%d | edgeR FDR<0.05=%d | voom FDR<0.05=%d | rho_voom=%.4f | rho_rsem=%.4f | rho_age=%.4f | NAE1 logFC=%.3f FDR=%.3g",
      ct_short, nrow(de_merged), sum(de_merged$FDR < 0.05), sum(de_merged$FDR_voom < 0.05),
      rho_edger_voom, rho_ncbi_rsem, rho_ncbi_age,
      ifelse(is.na(nae_s$logfc), NA_real_, nae_s$logfc),
      ifelse(is.na(nae_s$fdr), NA_real_, nae_s$fdr)
    ))

    # 4. Pathway enrichment: fgseaMultilevel + limma::camera (70-panel + REACTOME_NEDDYLATION)
    fg_df <- run_fgsea_v2(de_merged, pw_bundle)
    cam_df <- run_camera_panel(
      counts_or_voom = voom_prim$voom_obj,
      design = des_prim$design,
      contrast_vec = des_prim$contrast_vec,
      genesets_list = pw_bundle$pathways
    )
    pw_m <- merge(pw_bundle$meta, cam_df, by = "pathway_id", all.x = TRUE, sort = FALSE)
    pw_m <- merge(
      pw_m,
      fg_df[, c("pathway_id", "size", "NES", "pval", "padj", "leadingEdge")],
      by = "pathway_id",
      all.x = TRUE,
      sort = FALSE
    )
    pw_m$cell_type <- ct_short
    pw_m$msigdb_version <- pw_bundle$msigdb_version
    names(pw_m)[names(pw_m) == "size"] <- "fgsea_size"
    names(pw_m)[names(pw_m) == "NES"] <- "fgsea_NES"
    names(pw_m)[names(pw_m) == "pval"] <- "fgsea_pval"
    names(pw_m)[names(pw_m) == "padj"] <- "fgsea_padj"
    pw_m$same_direction_fgsea_camera <- (
      (pw_m$fgsea_NES > 0 & pw_m$camera_emp_direction == "Up") |
        (pw_m$fgsea_NES < 0 & pw_m$camera_emp_direction == "Down")
    )
    pw_cols <- c(
      "cell_type", "pathway_id", "collection", "msigdb_version", "universe_size",
      "fgsea_size", "fgsea_NES", "fgsea_pval", "fgsea_padj", "leadingEdge",
      "camera_ngenes", "camera_emp_cor", "camera_emp_direction", "camera_emp_pval",
      "camera_emp_fdr", "camera_01_pval", "camera_01_fdr", "same_direction_fgsea_camera"
    )
    pw_m <- pw_m[, pw_cols, drop = FALSE]
    pw_m <- pw_m[order(pw_m$fgsea_padj, pw_m$fgsea_pval, pw_m$pathway_id), , drop = FALSE]
    rownames(pw_m) <- NULL
    pw_all_rows[[length(pw_all_rows) + 1L]] <- pw_m

    # 5. Selected donor-level expression (NAE1, neddylation genes, ARHGEF25, top DEGs)
    top_degs <- head(de_merged$gene_symbol, 10L)
    sel_genes <- intersect(unique(c(NEDDYLATION_GENES, "ARHGEF25", top_degs)), rownames(counts_mat))
    y_full <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts_mat), method = "TMM")
    full_logcpm <- edgeR::cpm(y_full, log = TRUE, prior.count = 1)
    for (g in sel_genes) {
      donor_expr_rows[[length(donor_expr_rows) + 1L]] <- data.frame(
        gsm_id = meta_df$gsm_id,
        donor_id = meta_df$donor_id,
        cell_type = ct_short,
        group = meta_df$group,
        gene_symbol = g,
        raw_count = as.integer(counts_mat[g, meta_df$gsm_id]),
        tmm_log2_cpm = as.numeric(full_logcpm[g, meta_df$gsm_id]),
        stringsAsFactors = FALSE
      )
    }

    # 6. Kim et al. (2021) comparison rows for this cell type
    sig_de <- de_merged[de_merged$FDR < 0.05, , drop = FALSE]
    n_sig <- nrow(sig_de)
    is_pc <- unname(is_pc_map[sig_de$gene_symbol])
    is_pc[is.na(is_pc)] <- FALSE
    n_pc <- sum(is_pc)
    n_nc <- sum(!is_pc)
    n_nc_down <- sum(!is_pc & sig_de$logFC < 0)
    n_pc_up <- sum(is_pc & sig_de$logFC > 0)

    kim_deg_str <- switch(
      ct_short,
      CD4_T = "479 DEGs in Brain 2021 main text (464 in GEO summary); CIS+RR (n=106) vs HC (n=22), RSEM+DESeq2",
      CD8_T = "54 DEGs in Brain 2021 main text (93 in GEO summary); CIS+RR (n=106) vs HC (n=22), RSEM+DESeq2",
      CD14_Mono = "435 DEGs in Brain 2021 main text (612 in GEO summary); CIS+RR (n=106) vs HC (n=22), RSEM+DESeq2"
    )
    kim_rows[[length(kim_rows) + 1L]] <- data.frame(
      cell_type = ct_short,
      feature_or_axis = "Total_DEGs_FDR05",
      feature_type = "DEG_count",
      kim2021_reported_summary = kim_deg_str,
      v2_observed_effect = sprintf("edgeR=%d; voom=%d; RSEM_edgeR=%d; age_adj_edgeR=%d",
                                   n_sig, sum(de_merged$FDR_voom < 0.05),
                                   sum(edger_rsem$de_table$FDR < 0.05),
                                   sum(edger_age$de_table$FDR < 0.05)),
      v2_pval = NA_real_,
      v2_fdr = NA_real_,
      concordance_status = ifelse(n_sig > 0L, "PARTIAL_COHORT_AND_METHOD_DIFFERENCES", "ATTENUATED_IN_STRICT_RR_ONLY"),
      notes = sprintf("V2 restricts to treatment-naive RRMS only (excluding 39 CIS); age_adj rho=%.3f, RSEM rho=%.3f", rho_ncbi_age, rho_ncbi_rsem),
      stringsAsFactors = FALSE
    )

    kim_rows[[length(kim_rows) + 1L]] <- data.frame(
      cell_type = ct_short,
      feature_or_axis = "Noncoding_and_ProteinCoding_Direction",
      feature_type = "RNA_biotype_bias",
      kim2021_reported_summary = "~39% ncRNA/pseudogene DEGs (91.9% downregulated in MS); ~63% protein-coding upregulated in CD4/CD14 (32% in CD8)",
      v2_observed_effect = sprintf("ncRNA_DEGs=%d/%d (%.1f%%), ncRNA_down=%d/%d; protein_coding_up=%d/%d",
                                   n_nc, n_sig, ifelse(n_sig > 0, 100 * n_nc / n_sig, 0),
                                   n_nc_down, n_nc, n_pc_up, n_pc),
      v2_pval = NA_real_,
      v2_fdr = NA_real_,
      concordance_status = ifelse(n_nc == 0L, "NOT_EVALUABLE_ZERO_NCRNA_DEGS",
                                  ifelse(n_nc_down / max(1, n_nc) >= 0.7, "DIRECTIONALLY_CONCORDANT", "DISCORDANT_OR_MIXED")),
      notes = "GeneType classified via Human.GRCh38.p13.annot.tsv.gz",
      stringsAsFactors = FALSE
    )

    nae_note <- sprintf("age_adj: logFC=%.3f FDR=%.3g; RSEM: logFC=%.3f FDR=%.3g",
                        ifelse(is.na(nae_age$logfc), NA_real_, nae_age$logfc),
                        ifelse(is.na(nae_age$fdr), NA_real_, nae_age$fdr),
                        ifelse(is.na(nae_rsem$logfc), NA_real_, nae_rsem$logfc),
                        ifelse(is.na(nae_rsem$fdr), NA_real_, nae_rsem$fdr))
    nae_status <- if (is.na(nae_s$fdr)) {
      "NOT_TESTED"
    } else if (nae_s$fdr < 0.05 && nae_s$logfc > 0) {
      "REPLICATED_FDR05_UP"
    } else if (nae_s$pval < 0.05 && nae_s$logfc > 0) {
      "NOMINAL_SAME_DIRECTION_UP"
    } else if (nae_s$logfc > 0) {
      "SAME_DIRECTION_NS"
    } else {
      "NOT_REPLICATED_OR_OPPOSITE"
    }
    kim_rows[[length(kim_rows) + 1L]] <- data.frame(
      cell_type = ct_short,
      feature_or_axis = "NAE1",
      feature_type = "gene",
      kim2021_reported_summary = ifelse(ct_short == "CD4_T", "Significantly upregulated in MS CD4+ T cells (headline finding)", "Not highlighted as primary CD4 NAE1 target"),
      v2_observed_effect = ifelse(is.na(nae_s$logfc), "NOT_TESTED", sprintf("logFC=%.4f", nae_s$logfc)),
      v2_pval = nae_s$pval,
      v2_fdr = nae_s$fdr,
      concordance_status = nae_status,
      notes = nae_note,
      stringsAsFactors = FALSE
    )

    for (ng in c("UBA3", "NEDD8", "UBE2M", "RBX1", "CUL1", "ARHGEF25")) {
      gs <- get_gene_stats(de_merged, ng)
      st <- if (!gs$tested) "NOT_TESTED_FILTERED" else if (gs$fdr < 0.05) "SIGNIFICANT_FDR05" else if (gs$pval < 0.05) "NOMINAL_P05" else "NULL_NS"
      kim_rows[[length(kim_rows) + 1L]] <- data.frame(
        cell_type = ct_short,
        feature_or_axis = ng,
        feature_type = "gene",
        kim2021_reported_summary = ifelse(ng == "ARHGEF25", "Not reported as DEG in Kim et al. 2021", "Neddylation pathway component (Kim et al. Fig. 3)"),
        v2_observed_effect = ifelse(is.na(gs$logfc), "FILTERED_LOW_EXPR", sprintf("logFC=%.4f", gs$logfc)),
        v2_pval = gs$pval,
        v2_fdr = gs$fdr,
        concordance_status = st,
        notes = sprintf("GeneType=%s", ifelse(ng %in% names(gtype_map), gtype_map[[ng]], "NA")),
        stringsAsFactors = FALSE
      )
    }

    ned_pw <- pw_m[pw_m$pathway_id == "REACTOME_NEDDYLATION", , drop = FALSE]
    kim_rows[[length(kim_rows) + 1L]] <- data.frame(
      cell_type = ct_short,
      feature_or_axis = "REACTOME_NEDDYLATION",
      feature_type = "pathway",
      kim2021_reported_summary = ifelse(ct_short == "CD4_T", "Neddylation pathway highlighted as dysregulated/activated in MS CD4+ T cells", "Pathway sensitivity comparator"),
      v2_observed_effect = sprintf("fgsea_NES=%.4f; camera_dir=%s (rho_ig=%.4f)",
                                   ned_pw$fgsea_NES[1L], ned_pw$camera_emp_direction[1L], ned_pw$camera_emp_cor[1L]),
      v2_pval = ned_pw$fgsea_pval[1L],
      v2_fdr = ned_pw$fgsea_padj[1L],
      concordance_status = ifelse(!is.na(ned_pw$fgsea_padj[1L]) && ned_pw$fgsea_padj[1L] < 0.05,
                                  "FGSEA_FDR05",
                                  ifelse(!is.na(ned_pw$fgsea_pval[1L]) && ned_pw$fgsea_pval[1L] < 0.05, "FGSEA_NOMINAL_ONLY", "NULL_NS")),
      notes = sprintf("camera_emp_p=%.4g, camera_emp_fdr=%.4g, camera_01_fdr=%.4g",
                      ned_pw$camera_emp_pval[1L], ned_pw$camera_emp_fdr[1L], ned_pw$camera_01_fdr[1L]),
      stringsAsFactors = FALSE
    )
  }

  write_tsv_strict(do.call(rbind, diag_rows), file.path(results_dir, "v2_m1_gse137143_model_diagnostics.tsv"))
  write_tsv_strict(do.call(rbind, summary_rows), file.path(results_dir, "v2_m1_gse137143_de_summary.tsv"))
  write_tsv_strict(do.call(rbind, pw_all_rows), file.path(results_dir, "v2_m1_gse137143_pathway_fgsea_camera.tsv"))
  write_tsv_strict(do.call(rbind, kim_rows), file.path(results_dir, "v2_m1_gse137143_kim2021_comparison.tsv"))
  write_tsv_strict(do.call(rbind, donor_expr_rows), file.path(results_dir, "v2_m1_gse137143_selected_donor_expr.tsv"))

  message("[v2_m1_de] All V2-M1 DE, pathway, donor expression, and Kim et al. 2021 comparison tables written cleanly.")
}

main()
