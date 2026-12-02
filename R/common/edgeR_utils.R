# Shared edgeR quasi-likelihood DE utilities and model-matrix diagnostics.
# NOTE: Never derive logFC standard errors via abs(logFC) / sqrt(F).

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

check_design_diagnostics <- function(
    design,
    group_vec,
    dataset,
    analysis_id,
    design_formula_str,
    case_label,
    ctrl_label,
    contrast_vec = NULL,
    coef_idx = NULL,
    true_biological_pairing = FALSE,
    covariate_notes = "") {
  stopifnot(nrow(design) == length(group_vec))
  n_cases <- sum(as.character(group_vec) == case_label)
  n_controls <- sum(as.character(group_vec) == ctrl_label)
  n_coef <- ncol(design)
  qr_des <- qr(design)
  matrix_rank <- qr_des$rank
  is_full_rank <- (matrix_rank == n_coef)
  residual_df <- nrow(design) - matrix_rank

  contrast_estimable <- FALSE
  if (is_full_rank && residual_df > 0L) {
    if (!is.null(contrast_vec)) {
      # Contrast c is estimable iff it lies in the row space of X (always true when X is full column rank)
      contrast_estimable <- (length(contrast_vec) == n_coef) && any(abs(contrast_vec) > 0)
    } else if (!is.null(coef_idx)) {
      contrast_estimable <- (coef_idx >= 1L && coef_idx <= n_coef)
    }
  }

  data.frame(
    dataset = dataset,
    analysis_id = analysis_id,
    design_formula = design_formula_str,
    n_cases = as.integer(n_cases),
    n_controls = as.integer(n_controls),
    n_coef = as.integer(n_coef),
    matrix_rank = as.integer(matrix_rank),
    is_full_rank = is_full_rank,
    residual_df = as.integer(residual_df),
    disease_contrast_estimable = contrast_estimable,
    true_biological_pairing = isTRUE(true_biological_pairing),
    covariate_notes = covariate_notes,
    stringsAsFactors = FALSE
  )
}

verify_raw_umi_matrix <- function(counts_mat) {
  if (!is.matrix(counts_mat) && !inherits(counts_mat, "Matrix")) {
    stop("counts_mat must be a matrix or Matrix object.")
  }
  vals <- as.numeric(counts_mat)
  if (any(!is.finite(vals))) stop("Non-finite values detected in raw count matrix.")
  if (any(vals < 0)) stop("Negative values detected in raw count matrix.")
  if (any(vals != floor(vals))) stop("Non-integer values detected in raw count matrix.")
  TRUE
}

run_edger_ql_de <- function(
    counts_mat,
    design,
    group_vec,
    contrast_vec = NULL,
    coef_idx = NULL,
    min_count = 10,
    min_total_count = 15) {
  verify_raw_umi_matrix(counts_mat)
  qr_des <- qr(design)
  if (qr_des$rank < ncol(design)) {
    stop("Design matrix is rank-deficient (rank=", qr_des$rank, ", ncol=", ncol(design), ").")
  }
  if ((nrow(design) - qr_des$rank) <= 0L) {
    stop("Non-positive residual degrees of freedom.")
  }
  if (is.null(contrast_vec) && is.null(coef_idx)) {
    stop("Either contrast_vec or coef_idx must be provided.")
  }

  y <- edgeR::DGEList(counts = counts_mat, group = factor(group_vec))
  keep <- edgeR::filterByExpr(
    y,
    design = design,
    min.count = min_count,
    min.total.count = min_total_count
  )
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)

  if (!is.null(contrast_vec)) {
    qlf <- edgeR::glmQLFTest(fit, contrast = contrast_vec)
  } else {
    qlf <- edgeR::glmQLFTest(fit, coef = coef_idx)
  }

  tab <- qlf$table
  tab$gene_symbol <- rownames(tab)
  tab$FDR <- stats::p.adjust(tab$PValue, method = "BH")
  tab <- tab[, c("gene_symbol", "logFC", "logCPM", "F", "PValue", "FDR"), drop = FALSE]
  tab <- tab[order(tab$FDR, tab$PValue, -abs(tab$logFC)), , drop = FALSE]
  rownames(tab) <- NULL

  list(
    de_table = tab,
    dge_filtered = y,
    fit = fit,
    n_genes_tested = nrow(tab)
  )
}
