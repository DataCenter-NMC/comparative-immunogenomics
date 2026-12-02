#!/usr/bin/env Rscript
# M1 Whole-PBMC Model Diagnostics, edgeR Quasi-Likelihood DE, and Donor singscore.
# Runs per-dataset in parallel Slurm jobs (--dataset covid | ms).
# NOTE: Never derive logFC standard errors via abs(logFC) / sqrt(F).

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(singscore)
})

repo_root <- Sys.getenv("REPO_ROOT", unset = "/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics")
source(file.path(repo_root, "R", "common", "io_schemas.R"))
source(file.path(repo_root, "R", "common", "edgeR_utils.R"))
source(file.path(repo_root, "R", "common", "genesets.R"))

parse_dataset_arg <- function(args) {
  idx <- match("--dataset", args)
  if (is.na(idx) || idx >= length(args)) {
    stop("Usage: Rscript R/m1_de.R --dataset <covid|ms>")
  }
  ds <- tolower(args[idx + 1L])
  if (!ds %in% c("covid", "ms")) {
    stop("Invalid --dataset: ", ds, ". Expected 'covid' or 'ms'.")
  }
  ds
}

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

run_donor_singscore <- function(dge_filtered, donor_ids, group_vec, dataset_label) {
  cpm_log2_mat <- edgeR::cpm(dge_filtered, log = TRUE, prior.count = 1)
  rank_mat <- singscore::rankGenes(cpm_log2_mat)
  gs_bundle <- get_prespecified_singscore_sets()
  sets <- gs_bundle$sets
  sources <- gs_bundle$sources

  out_list <- vector("list", length(sets))
  names(out_list) <- names(sets)
  avail_genes <- rownames(cpm_log2_mat)

  for (i in seq_along(sets)) {
    sig_name <- names(sets)[i]
    sig_genes <- unique(sets[[sig_name]])
    present_genes <- intersect(sig_genes, avail_genes)
    if (length(present_genes) < 3L) {
      stop("Too few genes present for singscore signature ", sig_name, ": ", length(present_genes))
    }
    sc <- singscore::simpleScore(rankData = rank_mat, upSet = present_genes)
    out_list[[i]] <- data.frame(
      donor_id = donor_ids,
      dataset = dataset_label,
      group = as.character(group_vec),
      signature_name = sig_name,
      geneset_source = unname(sources[[sig_name]]),
      n_genes_total = as.integer(length(sig_genes)),
      n_genes_present = as.integer(length(present_genes)),
      TotalScore = as.numeric(sc[donor_ids, "TotalScore"]),
      TotalDispersion = as.numeric(sc[donor_ids, "TotalDispersion"]),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out_list)
}

run_covid_m1 <- function(m1_dir, results_dir) {
  dataset_label <- "COVID19_EMTAB10026"
  analysis_id <- "covid_primary"
  counts_mat <- read_pseudobulk_counts(file.path(m1_dir, "covid_whole_pbmc_counts.tsv.gz"))
  donors_df <- read_tsv_strict(file.path(m1_dir, "covid_whole_pbmc_donors.tsv"))

  stopifnot(all(donors_df$donor_id %in% colnames(counts_mat)))
  counts_mat <- counts_mat[, donors_df$donor_id, drop = FALSE]
  verify_raw_umi_matrix(counts_mat)

  donors_df$group <- factor(donors_df$group, levels = c("CTRL", "COVID"))
  donors_df$sex <- factor(donors_df$sex)
  donors_df$site <- factor(donors_df$site)
  age_num <- as.numeric(donors_df$age_mid)
  if (any(is.na(age_num))) stop("Missing age_mid in COVID donor metadata")
  donors_df$age_z <- as.numeric(scale(age_num))

  design_formula_str <- "~ 0 + group + sex + age_z + site"
  design <- stats::model.matrix(~ 0 + group + sex + age_z + site, data = donors_df)
  colnames(design) <- make.names(colnames(design))

  contrast_vec <- rep(0, ncol(design))
  names(contrast_vec) <- colnames(design)
  contrast_vec["groupCOVID"] <- 1
  contrast_vec["groupCTRL"] <- -1

  cov_notes <- paste(
    "81 symptomatic acute COVID vs 23 unstimulated CTRL (1 sample/donor);",
    "adjusted for sex, age_z (numeric interval midpoint), and site (Cambridge, Ncl, Sanger);",
    "Sanger has 11 COVID / 0 CTRL so absorbed by siteSanger with contrast estimated from Cambridge + Ncl;",
    "true_biological_pairing=FALSE"
  )

  diag_df <- check_design_diagnostics(
    design = design,
    group_vec = donors_df$group,
    dataset = dataset_label,
    analysis_id = analysis_id,
    design_formula_str = design_formula_str,
    case_label = "COVID",
    ctrl_label = "CTRL",
    contrast_vec = contrast_vec,
    true_biological_pairing = FALSE,
    covariate_notes = cov_notes
  )
  write_tsv_strict(diag_df, file.path(m1_dir, "m1_model_diagnostics_covid.tsv"))

  de_res <- run_edger_ql_de(
    counts_mat = counts_mat,
    design = design,
    group_vec = donors_df$group,
    contrast_vec = contrast_vec
  )

  de_tbl <- de_res$de_table
  de_out <- data.frame(
    gene_symbol = de_tbl$gene_symbol,
    dataset = dataset_label,
    analysis_id = analysis_id,
    n_cases = as.integer(sum(donors_df$group == "COVID")),
    n_controls = as.integer(sum(donors_df$group == "CTRL")),
    logFC = de_tbl$logFC,
    logCPM = de_tbl$logCPM,
    F = de_tbl$F,
    PValue = de_tbl$PValue,
    FDR = de_tbl$FDR,
    in_common_universe = NA,
    stringsAsFactors = FALSE
  )
  write_tsv_strict(de_out, file.path(m1_dir, "m1_de_covid_raw.tsv"))

  sing_df <- run_donor_singscore(
    dge_filtered = de_res$dge_filtered,
    donor_ids = donors_df$donor_id,
    group_vec = donors_df$group,
    dataset_label = dataset_label
  )
  write_tsv_strict(sing_df, file.path(results_dir, "m1_singscore_covid.tsv"))
  message("[m1_de] COVID-19 complete: tested=", nrow(de_out), ", FDR<0.05=", sum(de_out$FDR < 0.05))
}

run_ms_m1 <- function(m1_dir, results_dir) {
  dataset_label <- "MS_GSE144744"
  analysis_id <- "ms_primary"
  counts_mat <- read_pseudobulk_counts(file.path(m1_dir, "ms_whole_pbmc_counts.tsv.gz"))
  donors_all <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))

  is_prim <- tolower(as.character(donors_all$is_primary_ms)) %in% c("true", "t", "1")
  donors_df <- donors_all[is_prim, , drop = FALSE]
  stopifnot(nrow(donors_df) == 22L)
  stopifnot(all(donors_df$group %in% c("MS2", "HI2")))
  stopifnot(length(unique(donors_df$sex)) == 1L)

  counts_mat <- counts_mat[, donors_df$donor_id, drop = FALSE]
  verify_raw_umi_matrix(counts_mat)

  donors_df$group <- factor(donors_df$group, levels = c("HI2", "MS2"))
  donors_df$exp_name <- factor(donors_df$exp_name)
  age_num <- as.numeric(donors_df$age_sampling)
  if (any(is.na(age_num))) stop("Missing age_sampling in MS primary donor metadata")
  donors_df$age_z <- as.numeric(scale(age_num))

  # Female-only primary cohort: omit constant female indicator; V_10X is collinear with exp_name (HE-MK-007=V3)
  design_formula_str <- "~ 0 + group + age_z + exp_name"
  design <- stats::model.matrix(~ 0 + group + age_z + exp_name, data = donors_df)
  colnames(design) <- make.names(colnames(design))

  contrast_vec <- rep(0, ncol(design))
  names(contrast_vec) <- colnames(design)
  contrast_vec["groupMS2"] <- 1
  contrast_vec["groupHI2"] <- -1

  cov_notes <- paste(
    "11 treatment-naive female MS2 vs 11 female HI2 (technical sample_10X lanes summed per donor);",
    "constant female factor excluded from primary MS design;",
    "V_10X collinear with exp_name (HE-MK-007=V3 vs HE-MK-002..006=V2) so adjusted for age_z + exp_name;",
    "true_biological_pairing=FALSE (match/batch_pair link distinct unrelated individuals)"
  )

  diag_df <- check_design_diagnostics(
    design = design,
    group_vec = donors_df$group,
    dataset = dataset_label,
    analysis_id = analysis_id,
    design_formula_str = design_formula_str,
    case_label = "MS2",
    ctrl_label = "HI2",
    contrast_vec = contrast_vec,
    true_biological_pairing = FALSE,
    covariate_notes = cov_notes
  )
  write_tsv_strict(diag_df, file.path(m1_dir, "m1_model_diagnostics_ms.tsv"))

  de_res <- run_edger_ql_de(
    counts_mat = counts_mat,
    design = design,
    group_vec = donors_df$group,
    contrast_vec = contrast_vec
  )

  de_tbl <- de_res$de_table
  de_out <- data.frame(
    gene_symbol = de_tbl$gene_symbol,
    dataset = dataset_label,
    analysis_id = analysis_id,
    n_cases = as.integer(sum(donors_df$group == "MS2")),
    n_controls = as.integer(sum(donors_df$group == "HI2")),
    logFC = de_tbl$logFC,
    logCPM = de_tbl$logCPM,
    F = de_tbl$F,
    PValue = de_tbl$PValue,
    FDR = de_tbl$FDR,
    in_common_universe = NA,
    stringsAsFactors = FALSE
  )
  write_tsv_strict(de_out, file.path(m1_dir, "m1_de_ms_primary_raw.tsv"))

  sing_df <- run_donor_singscore(
    dge_filtered = de_res$dge_filtered,
    donor_ids = donors_df$donor_id,
    group_vec = donors_df$group,
    dataset_label = dataset_label
  )
  write_tsv_strict(sing_df, file.path(results_dir, "m1_singscore_ms_primary.tsv"))
  message("[m1_de] MS primary complete: tested=", nrow(de_out), ", FDR<0.05=", sum(de_out$FDR < 0.05))
}

main <- function() {
  ds <- parse_dataset_arg(commandArgs(trailingOnly = TRUE))
  scratch_root <- get_scratch_root()
  m1_dir <- file.path(scratch_root, "intermediates", "m1")
  results_dir <- file.path(repo_root, "results")
  if (!dir.exists(m1_dir)) dir.create(m1_dir, recursive = TRUE, showWarnings = FALSE)

  if (ds == "covid") {
    run_covid_m1(m1_dir, results_dir)
  } else {
    run_ms_m1(m1_dir, results_dir)
  }
}

main()
