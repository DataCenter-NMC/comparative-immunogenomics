#!/usr/bin/env Rscript
# Optional M3D: MetaNeighbor Cross-Cohort Cell-Type Replicability (AUROC)
# Runs MetaNeighborUS(..., fast_version = TRUE) on the harmonized balanced
# healthy-control subsets (COVID19_EMTAB10026 CTRL vs MS_GSE144744 HI2) across
# the 6 canonical major PBMC populations.

suppressPackageStartupMessages({
  library(Matrix)
  library(SummarizedExperiment)
  library(MetaNeighbor)
  library(data.table)
})

source(file.path(Sys.getenv("REPO_ROOT", "/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"), "R", "common", "io_schemas.R"))

MAJOR_POPS <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono")

read_mtx_gz_named <- function(mtx_gz_path, gene_names, cell_ids) {
  con <- gzfile(mtx_gz_path, open = "rt")
  on.exit(close(con), add = TRUE)
  mat <- Matrix::readMM(con)
  mat <- as(mat, "CsparseMatrix")
  rownames(mat) <- gene_names
  colnames(mat) <- cell_ids
  mat
}

log_normalize_sparse <- function(mat_dgC, scale_factor = 10000) {
  lib <- Matrix::colSums(mat_dgC)
  lib[lib <= 0] <- 1
  # Scale columns by scale_factor / lib then log1p, preserving dimnames
  inv_lib <- scale_factor / lib
  scaled <- mat_dgC %*% Matrix::Diagonal(x = inv_lib)
  rownames(scaled) <- rownames(mat_dgC)
  colnames(scaled) <- colnames(mat_dgC)
  scaled@x <- log1p(scaled@x)
  scaled
}

main <- function() {
  repo_root <- get_repo_root()
  scratch_root <- get_scratch_root()
  m3b_dir <- file.path(scratch_root, "intermediates", "m3b")
  m3d_dir <- file.path(scratch_root, "intermediates", "m3d")
  dir.create(m3d_dir, recursive = TRUE, showWarnings = FALSE)
  out_tsv <- file.path(repo_root, "results", "m3d_metaneighbor_auroc.tsv")

  shared_genes <- readLines(file.path(m3b_dir, "shared_hgnc_genes.tsv"), warn = FALSE)
  shared_genes <- shared_genes[nzchar(shared_genes)]

  cov_meta <- read_tsv_strict(file.path(m3b_dir, "covid_ctrl_ref_metadata.tsv"))
  cov_mat <- read_mtx_gz_named(
    file.path(m3b_dir, "covid_ctrl_ref_counts.mtx.gz"),
    shared_genes,
    paste0("COVID__", cov_meta$cell_id)
  )

  ms_meta <- read_tsv_strict(file.path(m3b_dir, "ms_hi2_ref_metadata.tsv"))
  ms_mat <- read_mtx_gz_named(
    file.path(m3b_dir, "ms_hi2_ref_counts.mtx.gz"),
    shared_genes,
    paste0("MS__", ms_meta$cell_id)
  )

  comb_counts <- cbind(cov_mat, ms_mat)
  comb_log <- log_normalize_sparse(comb_counts, scale_factor = 10000)
  rm(cov_mat, ms_mat, comb_counts); gc(verbose = FALSE)

  study_id <- c(
    rep("COVID19_EMTAB10026", nrow(cov_meta)),
    rep("MS_GSE144744", nrow(ms_meta))
  )
  cell_type <- c(cov_meta$canonical_cell_type, ms_meta$canonical_cell_type)

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(logcounts = comb_log),
    colData = S4Vectors::DataFrame(
      study_id = study_id,
      cell_type = cell_type,
      row.names = colnames(comb_log)
    )
  )

  set.seed(20261202L)
  message(sprintf("[m3d] Identifying recurrent variable genes across %d cells x %d shared genes...", ncol(se), nrow(se)))
  vgenes <- MetaNeighbor::variableGenes(
    dat = se,
    i = 1,
    exp_labels = se$study_id,
    min_recurrence = 2L
  )
  message(sprintf("[m3d] Selected %d recurrent variable genes. Running MetaNeighborUS(fast_version = TRUE)...", length(vgenes)))

  auroc_mat <- MetaNeighbor::MetaNeighborUS(
    var_genes = vgenes,
    dat = se,
    i = 1,
    study_id = se$study_id,
    cell_type = se$cell_type,
    fast_version = TRUE,
    symmetric_output = TRUE
  )

  full_df <- data.frame(label = rownames(auroc_mat), as.data.frame(auroc_mat), check.names = FALSE)
  write_tsv_strict(full_df, file.path(m3d_dir, "metaneighbor_full_auroc_matrix.tsv"))

  # Extract 6x6 cross-cohort pairs (COVID19_EMTAB10026|<ct1> vs MS_GSE144744|<ct2>)
  rows <- list()
  note_str <- sprintf(
    "MetaNeighborUS(fast_version=TRUE, symmetric=TRUE) on %d recurrent variable genes across %d COVID CTRL and %d MS HI2 balanced cells",
    length(vgenes), nrow(cov_meta), nrow(ms_meta)
  )
  for (ct_cov in MAJOR_POPS) {
    rn <- paste0("COVID19_EMTAB10026|", ct_cov)
    for (ct_ms in MAJOR_POPS) {
      cn <- paste0("MS_GSE144744|", ct_ms)
      val <- as.numeric(auroc_mat[rn, cn])
      rows[[length(rows) + 1L]] <- data.frame(
        ref_dataset_cell_type = rn,
        query_dataset_cell_type = cn,
        auroc = val,
        status = "completed",
        notes = note_str,
        stringsAsFactors = FALSE
      )
    }
  }

  out_df <- do.call(rbind, rows)
  write_tsv_strict(out_df, out_tsv)
  diag_vals <- sapply(MAJOR_POPS, function(ct) auroc_mat[paste0("COVID19_EMTAB10026|", ct), paste0("MS_GSE144744|", ct)])
  message("[m3d] Diagonal cross-cohort AUROC: ", paste(names(diag_vals), sprintf("%.4f", diag_vals), sep = "=", collapse = ", "))
}

main()
