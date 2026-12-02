testthat::test_that("test_full_rank_and_no_sex_in_primary_ms", {
  # 1. Mathematical / QR rank & estimability contract on synthetic cohorts
  set.seed(42)
  # Full-rank female-only primary MS design (~ 0 + group + age_z)
  df_ms_ok <- data.frame(
    group = factor(c(rep("HI2", 11), rep("MS2", 11)), levels = c("HI2", "MS2")),
    age_z = rnorm(22),
    sex = factor(rep("F", 22))
  )
  X_ok <- stats::model.matrix(~ 0 + group + age_z, data = df_ms_ok)
  rk_ok <- qr(X_ok)$rank
  expect_equal(rk_ok, ncol(X_ok))
  expect_equal(nrow(X_ok) - rk_ok, 19L)

  # Single-level sex in female-only cohort cannot form a valid contrast if included
  expect_error(stats::model.matrix(~ 0 + group + sex, data = df_ms_ok))

  # Collinear batch covariate causes rank deficiency
  df_collinear <- data.frame(
    group = factor(c(rep("CTRL", 6), rep("CASE", 6))),
    batch = factor(c(rep("B1", 6), rep("B2", 6)))
  )
  X_col <- stats::model.matrix(~ 0 + group + batch, data = df_collinear)
  expect_lt(qr(X_col)$rank, ncol(X_col))

  # 2. Check R/common/edgeR_utils.R if present
  edger_utils_path <- file.path(REPO_ROOT, "R", "common", "edgeR_utils.R")
  if (!file.exists(edger_utils_path)) {
    testthat::skip("R/common/edgeR_utils.R not yet created (pending M0)")
  }

  src <- paste(readLines(edger_utils_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("rank", src, ignore.case = TRUE),
              info = "edgeR_utils.R must check design matrix rank")
  expect_true(grepl("glmQLFit", src) && grepl("glmQLFTest", src),
              info = "edgeR_utils.R must use edgeR quasi-likelihood (glmQLFit/glmQLFTest)")
  expect_true(grepl("calcNormFactors", src) && grepl("TMM", src),
              info = "edgeR_utils.R must use TMM normalization")
  expect_true(grepl("filterByExpr", src),
              info = "edgeR_utils.R must use filterByExpr")

  # Check primary MS script excludes sex from design formula
  m1_de_path <- file.path(REPO_ROOT, "R", "m1_de.R")
  if (file.exists(m1_de_path)) {
    m1_src <- paste(readLines(m1_de_path, warn = FALSE), collapse = "\n")
    expect_false(grepl("ms_primary.*~[^\\n]*\\bsex\\b", m1_src),
                 info = "R/m1_de.R must NOT include sex in female-only primary MS model")
  }
})

testthat::test_that("test_no_logfc_over_sqrtF_se", {
  # Static audit across R scripts: never derive SE = logFC / sqrt(F)
  r_files <- c(
    file.path(REPO_ROOT, "R", "common", "edgeR_utils.R"),
    file.path(REPO_ROOT, "R", "m1_de.R"),
    file.path(REPO_ROOT, "R", "m2_composition_de.R"),
    file.path(REPO_ROOT, "R", "m4_cross_disease.R")
  )
  existing <- r_files[file.exists(r_files)]
  if (length(existing) == 0L) {
    testthat::skip("DE R scripts not yet created")
  }

  forbidden_re <- "logFC\\s*/\\s*sqrt\\s*\\(\\s*F|abs\\s*\\(\\s*logFC\\s*\\)\\s*/\\s*sqrt\\s*\\(\\s*F"
  for (f in existing) {
    lines_no_comments <- sub("#.*$", "", readLines(f, warn = FALSE))
    txt <- paste(lines_no_comments, collapse = "\n")
    expect_false(
      grepl(forbidden_re, txt, perl = TRUE),
      info = paste("Forbidden logFC/sqrt(F) SE calculation detected in", basename(f))
    )
  }

  # Also check generated DE tables if present: no SE column derived as abs(logFC)/sqrt(F)
  for (rel in c("results/m1_de_covid.tsv", "results/m1_de_ms_primary.tsv")) {
    p <- file.path(REPO_ROOT, rel)
    if (file.exists(p)) {
      df <- read_tsv_strict(p)
      expect_false("SE" %in% colnames(df) || "logFC_SE" %in% colnames(df),
                   info = paste("Unexpected edgeR QL SE column in", rel))
    }
  }
})

testthat::test_that("test_primary_de_uses_raw_umi_pseudobulk", {
  # 1. Static check on M1/M2 DE scripts: no Seurat integrated/imputed/SCT counts in primary DE
  for (rel in c("R/m1_de.R", "R/m2_composition_de.R")) {
    p <- file.path(REPO_ROOT, rel)
    if (file.exists(p)) {
      lines_no_comments <- sub("#.*$", "", readLines(p, warn = FALSE))
      txt <- paste(lines_no_comments, collapse = "\n")
      expect_false(
        grepl("integrated|imputed|magic|alra|logcounts|norm_counts", txt, ignore.case = TRUE),
        info = paste("Prohibited integrated/imputed/normalized expression reference in", rel)
      )
    }
  }

  # 2. Direct unit tests on R/common/edgeR_utils.R helpers if present and edgeR is installed
  edger_utils_path <- file.path(REPO_ROOT, "R", "common", "edgeR_utils.R")
  if (file.exists(edger_utils_path) && requireNamespace("edgeR", quietly = TRUE)) {
    env <- new.env(parent = globalenv())
    sys.source(edger_utils_path, envir = env)
    if (exists("verify_raw_umi_matrix", envir = env)) {
      ok_mat <- matrix(c(0, 1, 5, 10), nrow = 2)
      expect_true(env$verify_raw_umi_matrix(ok_mat))
      expect_error(env$verify_raw_umi_matrix(matrix(c(-1, 2, 3, 4), nrow = 2)))
      expect_error(env$verify_raw_umi_matrix(matrix(c(1.5, 2, 3, 4), nrow = 2)))
    }
    if (exists("check_design_diagnostics", envir = env)) {
      grp <- factor(c(rep("HI2", 5), rep("MS2", 5)), levels = c("HI2", "MS2"))
      des_ok <- stats::model.matrix(~ 0 + grp)
      d_ok <- env$check_design_diagnostics(
        des_ok, grp, "ms_primary", "ms_primary", "~ 0 + grp", "MS2", "HI2",
        contrast_vec = c(-1, 1)
      )
      expect_true(d_ok$is_full_rank)
      expect_true(d_ok$disease_contrast_estimable)
      expect_equal(d_ok$residual_df, 8L)
    }
  }

  # 3. Synthetic edgeR check if edgeR is installed in active R environment
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    testthat::skip("edgeR package not installed in active R environment (runs inside comp-immuno)")
  }

  set.seed(123)
  n_genes <- 80
  n_samples <- 10
  raw_counts <- matrix(
    stats::rpois(n_genes * n_samples, lambda = 50),
    nrow = n_genes, ncol = n_samples,
    dimnames = list(paste0("G", seq_len(n_genes)), paste0("D", seq_len(n_samples)))
  )
  # Ensure nonnegative integers
  expect_true(all(raw_counts >= 0))
  expect_true(all(raw_counts == floor(raw_counts)))

  grp <- factor(c(rep("CTRL", 5), rep("CASE", 5)), levels = c("CTRL", "CASE"))
  design <- stats::model.matrix(~ 0 + grp)
  y <- edgeR::DGEList(counts = raw_counts, group = grp)
  keep <- edgeR::filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design = design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design = design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, contrast = c(-1, 1))
  tt <- qlf$table
  tt$FDR <- stats::p.adjust(tt$PValue, method = "BH")
  expect_true(all(c("logFC", "logCPM", "F", "PValue", "FDR") %in% colnames(tt)))
  expect_true(all(is.finite(tt$logFC)))
  expect_true(all(tt$FDR >= 0 & tt$FDR <= 1))
})
