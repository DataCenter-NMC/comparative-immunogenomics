#!/usr/bin/env Rscript
# M3C Individual-Cell UCell Immune Signature Scoring & Pseudobulk Comparison.
# Scores ALL qualifying PBMC cells (COVID-19 553,807; MS primary 122,806 + secondary 71,484)
# in <=20k-cell sparse dgCMatrix chunks on the shared HGNC gene universe using
# UCell::ScoreSignatures_UCell(..., maxRank = 1500, BPPARAM = SerialParam()).
# Strictly preserves donor-level independence for all disease-vs-control inference.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(UCell)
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

MAX_RANK <- 1500L
MIN_CELLS_DONOR_TEST <- 30L
MIN_DONORS_PER_GROUP <- 5L
CANONICAL_6_POPS <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono")
CANONICAL_7_POPS <- c(CANONICAL_6_POPS, "Other_PBMC")
ALL_LEVELS_SUMMARY <- c(CANONICAL_7_POPS, "All_PBMC")
TEST_CELL_TYPES <- c("All_PBMC", CANONICAL_6_POPS)

read_bin_dgc_chunk <- function(chunk_dir, shared_genes, n_genes, n_cells, nnz, barcodes) {
  p_vec <- readBin(file.path(chunk_dir, "p.bin"), what = "integer", n = n_cells + 1L, size = 4L)
  i_vec <- readBin(file.path(chunk_dir, "i.bin"), what = "integer", n = nnz, size = 4L)
  x_vec <- readBin(file.path(chunk_dir, "x.bin"), what = "double", n = nnz, size = 8L)

  stopifnot(length(p_vec) == n_cells + 1L)
  stopifnot(length(i_vec) == nnz, length(x_vec) == nnz)

  mat <- methods::new(
    "dgCMatrix",
    i = i_vec,
    p = p_vec,
    x = x_vec,
    Dim = c(as.integer(n_genes), as.integer(n_cells)),
    Dimnames = list(shared_genes, as.character(barcodes))
  )
  methods::validObject(mat)
  mat
}

build_provenance_table <- function(ucell_bundle, covid_genes, ms_genes, shared_genes) {
  sets <- ucell_bundle$sets
  axes <- ucell_bundle$axes
  sources <- ucell_bundle$sources
  ver <- ucell_bundle$version

  rows <- lapply(names(sets), function(sig) {
    def <- unique(sets[[sig]])
    cov_p <- intersect(def, covid_genes)
    ms_p <- intersect(def, ms_genes)
    shr_p <- intersect(def, shared_genes)
    miss_cov <- setdiff(def, covid_genes)
    miss_ms <- setdiff(def, ms_genes)

    data.frame(
      signature_name = sig,
      axis = unname(axes[[sig]]),
      source_collection = unname(sources[[sig]]),
      source_version = ver,
      n_genes_defined = as.integer(length(def)),
      n_genes_covid = as.integer(length(cov_p)),
      n_genes_ms = as.integer(length(ms_p)),
      n_genes_shared = as.integer(length(shr_p)),
      missing_genes_covid = serialize_list_col(miss_cov, empty_token = "NONE"),
      missing_genes_ms = serialize_list_col(miss_ms, empty_token = "NONE"),
      maxRank = MAX_RANK,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

run_donor_wilcox_tests <- function(donor_agg_dt, dataset_name, case_groups, ctrl_groups) {
  sub_dt <- donor_agg_dt[
    dataset == dataset_name &
      group %in% c(case_groups, ctrl_groups) &
      cell_type %in% TEST_CELL_TYPES
  ]

  sigs <- unique(sub_dt$signature_name)
  out_list <- list()

  for (ct in TEST_CELL_TYPES) {
    ct_dt <- sub_dt[cell_type == ct]
    if (ct != "All_PBMC") {
      ct_dt <- ct_dt[n_cells >= MIN_CELLS_DONOR_TEST]
    }
    for (sig in sigs) {
      s_dt <- ct_dt[signature_name == sig]
      v_case <- s_dt[group %in% case_groups, median_ucell]
      v_ctrl <- s_dt[group %in% ctrl_groups, median_ucell]
      n_case <- length(v_case)
      n_ctrl <- length(v_ctrl)
      if (n_case < MIN_DONORS_PER_GROUP || n_ctrl < MIN_DONORS_PER_GROUP) {
        next
      }
      wt <- stats::wilcox.test(v_case, v_ctrl, exact = FALSE)
      med_case <- stats::median(v_case)
      med_ctrl <- stats::median(v_ctrl)
      out_list[[length(out_list) + 1L]] <- data.frame(
        dataset = dataset_name,
        cell_type = ct,
        signature_name = sig,
        n_cases = as.integer(n_case),
        n_controls = as.integer(n_ctrl),
        median_case = med_case,
        median_ctrl = med_ctrl,
        diff_median = med_case - med_ctrl,
        wilcox_p = as.numeric(wt$p.value),
        wilcox_fdr = NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }

  out_df <- do.call(rbind, out_list)
  out_df$wilcox_fdr <- stats::p.adjust(out_df$wilcox_p, method = "BH")
  out_df
}

aggregate_dataset_scores <- function(scores_dt, sig_names, dataset_name) {
  long_dt <- data.table::melt(
    scores_dt,
    id.vars = c("barcode", "donor_id", "group", "cohort_arm", "is_primary", "cell_type"),
    measure.vars = sig_names,
    variable.name = "signature_name",
    value.name = "ucell_score",
    variable.factor = FALSE
  )

  # 1. Donor-by-cell-type (7 populations) + All_PBMC
  donor_ct <- long_dt[, .(
    n_cells = .N,
    mean_ucell = mean(ucell_score),
    median_ucell = stats::median(ucell_score),
    iqr_ucell = stats::IQR(ucell_score)
  ), by = .(donor_id, group, cohort_arm, cell_type, signature_name)]

  donor_all <- long_dt[, .(
    cell_type = "All_PBMC",
    n_cells = .N,
    mean_ucell = mean(ucell_score),
    median_ucell = stats::median(ucell_score),
    iqr_ucell = stats::IQR(ucell_score)
  ), by = .(donor_id, group, cohort_arm, signature_name)]

  donor_dt <- data.table::rbindlist(list(donor_ct, donor_all), use.names = TRUE)
  donor_dt[, dataset := dataset_name]
  data.table::setcolorder(
    donor_dt,
    c("dataset", "donor_id", "group", "cohort_arm", "cell_type", "signature_name",
      "n_cells", "mean_ucell", "median_ucell", "iqr_ucell")
  )

  # 2. Group-by-cell-type summary across cells & donors (7 populations + All_PBMC)
  grp_ct <- long_dt[, .(
    n_cells = .N,
    n_donors = data.table::uniqueN(donor_id),
    mean_ucell = mean(ucell_score),
    median_ucell = stats::median(ucell_score),
    iqr_ucell = stats::IQR(ucell_score)
  ), by = .(group, cohort_arm, cell_type, signature_name)]

  grp_all <- long_dt[, .(
    cell_type = "All_PBMC",
    n_cells = .N,
    n_donors = data.table::uniqueN(donor_id),
    mean_ucell = mean(ucell_score),
    median_ucell = stats::median(ucell_score),
    iqr_ucell = stats::IQR(ucell_score)
  ), by = .(group, cohort_arm, signature_name)]

  summary_dt <- data.table::rbindlist(list(grp_ct, grp_all), use.names = TRUE)
  summary_dt[, dataset := dataset_name]
  data.table::setcolorder(
    summary_dt,
    c("dataset", "group", "cohort_arm", "cell_type", "signature_name",
      "n_cells", "n_donors", "mean_ucell", "median_ucell", "iqr_ucell")
  )

  list(donor_dt = donor_dt, summary_dt = summary_dt)
}

build_pseudobulk_comparison <- function(donor_tests_df, results_dir, sig_names) {
  fg_m1_cov <- read_tsv_strict(file.path(results_dir, "m1_fgsea_covid.tsv"))
  fg_m1_ms <- read_tsv_strict(file.path(results_dir, "m1_fgsea_ms_primary.tsv"))
  fg_m2_cov <- read_tsv_strict(file.path(results_dir, "m2_celltype_fgsea_covid.tsv"))
  fg_m2_ms <- read_tsv_strict(file.path(results_dir, "m2_celltype_fgsea_ms_primary.tsv"))
  ss_sum <- read_tsv_strict(file.path(results_dir, "m1_singscore_summary.tsv"))

  pathway_map <- list(
    Type_I_IFN = "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    Type_II_IFN = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    Inflammatory = "HALLMARK_INFLAMMATORY_RESPONSE",
    Antigen_Presentation = c(
      "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
      "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION"
    ),
    Cytotoxicity = character(0L),
    Immune_Regulatory = character(0L)
  )

  sing_map <- c(
    Type_I_IFN = "IFN_alpha",
    Type_II_IFN = "IFN_gamma",
    Inflammatory = "Inflammatory",
    Antigen_Presentation = "Antigen_Presentation",
    Cytotoxicity = "Cytotoxicity",
    Immune_Regulatory = NA_character_
  )

  rows <- list()
  for (ds in c("COVID19_EMTAB10026", "MS_GSE144744")) {
    fg_m1 <- if (ds == "COVID19_EMTAB10026") fg_m1_cov else fg_m1_ms
    fg_m2 <- if (ds == "COVID19_EMTAB10026") fg_m2_cov else fg_m2_ms

    for (ct in TEST_CELL_TYPES) {
      for (sig in sig_names) {
        u_row <- donor_tests_df[
          donor_tests_df$dataset == ds &
            donor_tests_df$cell_type == ct &
            donor_tests_df$signature_name == sig,
          ,
          drop = FALSE
        ]
        u_diff <- if (nrow(u_row) == 1L) as.numeric(u_row$diff_median) else NA_real_

        # Lookup pseudobulk fgsea NES
        pws <- pathway_map[[sig]]
        pb_nes <- NA_real_
        if (length(pws) > 0L) {
          if (ct == "All_PBMC") {
            sub_fg <- fg_m1[fg_m1$pathway_id %in% pws, , drop = FALSE]
          } else {
            sub_fg <- fg_m2[fg_m2$cell_type == ct & fg_m2$pathway_id %in% pws, , drop = FALSE]
          }
          if (nrow(sub_fg) > 0L) {
            pb_nes <- mean(as.numeric(sub_fg$NES), na.rm = TRUE)
          }
        }

        # Lookup whole-PBMC singscore diff_median
        ss_diff <- NA_real_
        if (ct == "All_PBMC" && !is.na(sing_map[[sig]])) {
          ss_row <- ss_sum[
            ss_sum$dataset == ds & ss_sum$signature_name == sing_map[[sig]],
            ,
            drop = FALSE
          ]
          if (nrow(ss_row) == 1L) {
            ss_diff <- as.numeric(ss_row$diff_median)
          }
        }

        concordant <- NA
        if (!is.na(u_diff) && !is.na(pb_nes)) {
          concordant <- (u_diff * pb_nes) > 0
        } else if (!is.na(u_diff) && !is.na(ss_diff)) {
          concordant <- (u_diff * ss_diff) > 0
        }

        rows[[length(rows) + 1L]] <- data.frame(
          dataset = ds,
          cell_type_or_bulk = ct,
          signature_name = sig,
          ucell_diff_median = u_diff,
          pseudobulk_nes = pb_nes,
          singscore_diff = ss_diff,
          concordant_direction = concordant,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  do.call(rbind, rows)
}

export_umap_joined <- function(umap_path, scores_dt, barcode_col_umap, out_path, sig_names) {
  umap_dt <- data.table::fread(
    cmd = sprintf("gzip -dc %s", shQuote(umap_path)),
    sep = "\t",
    header = TRUE
  )
  keep_cols <- c("barcode", sig_names)
  sc_sub <- scores_dt[, ..keep_cols]
  data.table::setnames(sc_sub, "barcode", barcode_col_umap)

  merged <- merge(
    umap_dt,
    sc_sub,
    by = barcode_col_umap,
    all.x = FALSE,
    all.y = FALSE,
    sort = FALSE
  )
  if (nrow(merged) != nrow(umap_dt)) {
    stop(sprintf(
      "UMAP join count mismatch for %s: expected %d, got %d",
      umap_path, nrow(umap_dt), nrow(merged)
    ))
  }
  tmp_tsv <- sub("\\.gz$", "", out_path)
  data.table::fwrite(merged, file = tmp_tsv, sep = "\t", quote = FALSE, na = "NA")
  rc <- system2("gzip", args = c("-f", tmp_tsv))
  if (rc != 0L) stop("gzip failed for ", tmp_tsv)
  message(sprintf("[m3c_ucell] Exported UMAP+UCell (%d rows): %s", nrow(merged), out_path))
}

main <- function() {
  repo_root <- get_repo_root()
  scratch_root <- get_scratch_root()
  m2_dir <- file.path(scratch_root, "intermediates", "m2")
  m3c_dir <- file.path(scratch_root, "intermediates", "m3c")
  results_dir <- file.path(repo_root, "results")

  covid_genes <- readLines(file.path(m3c_dir, "covid_hgnc_genes.txt"), warn = FALSE)
  ms_genes <- readLines(file.path(m3c_dir, "ms_hgnc_genes.txt"), warn = FALSE)
  shared_genes <- readLines(file.path(m3c_dir, "shared_hgnc_genes.txt"), warn = FALSE)
  covid_genes <- covid_genes[nzchar(covid_genes)]
  ms_genes <- ms_genes[nzchar(ms_genes)]
  shared_genes <- shared_genes[nzchar(shared_genes)]

  ucell_bundle <- get_prespecified_ucell_sets()
  sig_names <- names(ucell_bundle$sets)

  # 1. Gene-set provenance & missing gene documentation
  prov_df <- build_provenance_table(ucell_bundle, covid_genes, ms_genes, shared_genes)
  write_tsv_strict(prov_df, file.path(results_dir, "m3c_ucell_geneset_provenance.tsv"))
  message("[m3c_ucell] Wrote results/m3c_ucell_geneset_provenance.tsv")

  # Restrict scoring features strictly to shared_genes so both cohorts share identical universe
  ucell_sets_shared <- lapply(ucell_bundle$sets, function(g) intersect(unique(g), shared_genes))

  # 2. Score chunks sequentially with BiocParallel::SerialParam()
  manifest_df <- read_tsv_strict(file.path(m3c_dir, "chunks_manifest.tsv"))
  scores_by_ds <- list(covid = list(), ms = list())

  for (r in seq_len(nrow(manifest_df))) {
    ds_key <- manifest_df$dataset_key[r]
    cid <- manifest_df$chunk_id[r]
    n_c <- as.integer(manifest_df$n_cells[r])
    n_g <- as.integer(manifest_df$n_genes[r])
    nnz <- as.integer(manifest_df$nnz[r])
    cdir <- manifest_df$chunk_dir[r]
    stopifnot(n_g == length(shared_genes))

    cells_dt <- data.table::fread(file.path(cdir, "cells.tsv"), sep = "\t", header = TRUE)
    stopifnot(nrow(cells_dt) == n_c)

    mat <- read_bin_dgc_chunk(cdir, shared_genes, n_g, n_c, nnz, cells_dt$barcode)
    t0 <- proc.time()[3]
    uc_mat <- UCell::ScoreSignatures_UCell(
      matrix = mat,
      features = ucell_sets_shared,
      maxRank = MAX_RANK,
      chunk.size = 1000L,
      BPPARAM = BiocParallel::SerialParam(),
      force.gc = FALSE
    )
    elapsed <- proc.time()[3] - t0

    colnames(uc_mat) <- sub("_UCell$", "", colnames(uc_mat))
    uc_mat <- uc_mat[, sig_names, drop = FALSE]
    stopifnot(all(is.finite(uc_mat)), all(uc_mat >= 0 & uc_mat <= 1))

    chunk_scores <- cbind(cells_dt, data.table::as.data.table(uc_mat))
    scores_by_ds[[ds_key]][[length(scores_by_ds[[ds_key]]) + 1L]] <- chunk_scores

    rm(mat, uc_mat, chunk_scores)
    gc(FALSE)
    message(sprintf("[m3c_ucell] Scored %s (%d cells) in %.1fs", cid, n_c, elapsed))
  }

  cov_scores <- data.table::rbindlist(scores_by_ds$covid, use.names = TRUE)
  ms_scores <- data.table::rbindlist(scores_by_ds$ms, use.names = TRUE)
  message(sprintf(
    "[m3c_ucell] Total scored cells: COVID=%d, MS=%d (primary=%d, secondary=%d)",
    nrow(cov_scores), nrow(ms_scores),
    sum(ms_scores$cohort_arm == "primary"),
    sum(ms_scores$cohort_arm == "secondary")
  ))

  # Save full per-cell UCell scores to scratch for downstream plotting
  for (pair in list(
    list(dt = cov_scores, fname = "covid_cell_ucell.tsv.gz"),
    list(dt = ms_scores, fname = "ms_cell_ucell.tsv.gz")
  )) {
    out_gz <- file.path(m3c_dir, pair$fname)
    tmp_tsv <- sub("\\.gz$", "", out_gz)
    data.table::fwrite(pair$dt, file = tmp_tsv, sep = "\t", quote = FALSE, na = "NA")
    rc <- system2("gzip", args = c("-f", tmp_tsv))
    if (rc != 0L) stop("gzip failed for ", tmp_tsv)
  }

  # 3. Export UMAP + UCell tables
  export_umap_joined(
    file.path(m2_dir, "covid_umap_viz.tsv.gz"),
    cov_scores,
    "barcode",
    file.path(m3c_dir, "covid_umap_ucell.tsv.gz"),
    sig_names
  )
  export_umap_joined(
    file.path(m2_dir, "ms_umap_viz.tsv.gz"),
    ms_scores,
    "barcode_orig",
    file.path(m3c_dir, "ms_umap_ucell.tsv.gz"),
    sig_names
  )

  # 4. Aggregate donor-by-cell-type and cell-type summaries
  cov_agg <- aggregate_dataset_scores(cov_scores, sig_names, "COVID19_EMTAB10026")
  ms_agg <- aggregate_dataset_scores(ms_scores, sig_names, "MS_GSE144744")

  donor_all_dt <- data.table::rbindlist(list(cov_agg$donor_dt, ms_agg$donor_dt), use.names = TRUE)
  summary_all_dt <- data.table::rbindlist(list(cov_agg$summary_dt, ms_agg$summary_dt), use.names = TRUE)

  write_tsv_strict(donor_all_dt, file.path(results_dir, "m3c_ucell_donor_celltype.tsv"))
  write_tsv_strict(summary_all_dt, file.path(results_dir, "m3c_ucell_celltype_summary.tsv"))
  message("[m3c_ucell] Wrote donor_celltype and celltype_summary TSVs.")

  # 5. Strictly donor-level disease-vs-control tests (primary cohorts only)
  cov_tests <- run_donor_wilcox_tests(donor_all_dt, "COVID19_EMTAB10026", "COVID", "CTRL")
  ms_prim_tests <- run_donor_wilcox_tests(donor_all_dt, "MS_GSE144744", "MS2", "HI2")
  donor_tests_df <- rbind(cov_tests, ms_prim_tests)
  rownames(donor_tests_df) <- NULL
  write_tsv_strict(donor_tests_df, file.path(results_dir, "m3c_ucell_donor_tests.tsv"))

  # Secondary MS sensitivity donor tests saved on scratch (never pooled into primary table)
  ms_comb_tests <- run_donor_wilcox_tests(donor_all_dt, "MS_GSE144744", c("MS1", "MS2"), c("HI1", "HI2"))
  ms_comb_tests$comparison <- "MS1_plus_MS2_vs_HI1_plus_HI2"
  ms_sec_only <- run_donor_wilcox_tests(donor_all_dt, "MS_GSE144744", "MS1", "HI1")
  ms_sec_only$comparison <- "MS1_vs_HI1"
  write_tsv_strict(rbind(ms_comb_tests, ms_sec_only), file.path(m3c_dir, "ms_secondary_ucell_donor_tests.tsv"))
  message("[m3c_ucell] Wrote donor-level Wilcoxon tests (primary -> results/, secondary -> scratch).")

  # 6. Comparison against M1/M2 pseudobulk fgsea NES and M1 singscore shifts
  cmp_df <- build_pseudobulk_comparison(donor_tests_df, results_dir, sig_names)
  write_tsv_strict(cmp_df, file.path(results_dir, "m3c_ucell_vs_pseudobulk.tsv"))
  message("[m3c_ucell] Wrote results/m3c_ucell_vs_pseudobulk.tsv. M3C complete.")
}

main()
