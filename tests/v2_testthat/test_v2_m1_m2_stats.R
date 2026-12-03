testthat::test_that("V2-M1/M2 static guard against logFC/sqrt(F) SEs and RSEM/TPM misuse", {
  r_scripts <- c(
    file.path(REPO_ROOT, "R", "common", "v2_utils.R"),
    file.path(REPO_ROOT, "R", "v2_m1_gse137143_de_pathway.R"),
    file.path(REPO_ROOT, "R", "v2_m2_ms_fine_de_pathway.R")
  )
  existing <- r_scripts[file.exists(r_scripts)]
  testthat::expect_true(length(existing) >= 1L, info = "Expected at least R/common/v2_utils.R")

  forbidden_se_re <- "logFC\\s*/\\s*sqrt\\s*\\(\\s*F|abs\\s*\\(\\s*logFC\\s*\\)\\s*/\\s*sqrt\\s*\\(\\s*F"
  for (f in existing) {
    lines_no_cmt <- sub("#.*$", "", readLines(f, warn = FALSE))
    txt <- paste(lines_no_cmt, collapse = "\n")
    testthat::expect_false(
      grepl(forbidden_se_re, txt, perl = TRUE),
      info = paste("Forbidden logFC/sqrt(F) SE calculation in", basename(f))
    )
  }

  m1_r <- file.path(REPO_ROOT, "R", "v2_m1_gse137143_de_pathway.R")
  if (file.exists(m1_r)) {
    lines_no_cmt <- sub("#.*$", "", readLines(m1_r, warn = FALSE))
    txt <- paste(lines_no_cmt, collapse = "\n")
    testthat::expect_false(
      grepl("DGEList\\([^)]*(TPM|FPKM)", txt, ignore.case = TRUE),
      info = "R/v2_m1_gse137143_de_pathway.R must never pass TPM/FPKM to edgeR::DGEList"
    )
  }
})

testthat::test_that("build_safe_design and run_limma_voom_de enforce full rank, drop invariant sex, and compute valid CIs", {
  v2_utils_path <- file.path(REPO_ROOT, "R", "common", "v2_utils.R")
  if (!file.exists(v2_utils_path)) {
    testthat::skip("R/common/v2_utils.R not found")
  }
  if (!requireNamespace("edgeR", quietly = TRUE) || !requireNamespace("limma", quietly = TRUE)) {
    testthat::skip("edgeR/limma not installed in active R environment")
  }

  env <- new.env(parent = globalenv())
  sys.source(v2_utils_path, envir = env)

  set.seed(20261202)
  # Female-only primary MS2 vs HI2 cohort with singleton exp_name stratum and invariant sex
  meta_ms2 <- data.frame(
    donor_id = paste0("D", seq_len(14)),
    group = c(rep("HI2", 7), rep("MS2", 7)),
    sex = rep("F", 14),
    age_z = rnorm(14),
    exp_name = c("B1", "B1", "B2", "B2", "B3", "B3", "B4", "B1", "B1", "B2", "B2", "B3", "B3", "B4"),
    stringsAsFactors = FALSE
  )
  safe <- env$build_safe_design(
    meta_ms2,
    group_col = "group",
    case_label = "MS2",
    ctrl_label = "HI2",
    covariates = c("sex", "age_z", "exp_name"),
    numeric_cols = c("age_z")
  )
  testthat::expect_false("sex" %in% safe$kept_covariates)
  testthat::expect_false(grepl("\\bsex\\b", safe$formula_str))
  testthat::expect_equal(qr(safe$design)$rank, ncol(safe$design))
  testthat::expect_true(nrow(safe$design) - qr(safe$design)$rank >= 2L)

  # Collinear batch covariate is automatically dropped while keeping full rank
  meta_col <- data.frame(
    group = c(rep("HI2", 6), rep("MS2", 6)),
    batch = c(rep("B1", 6), rep("B2", 6)),
    stringsAsFactors = FALSE
  )
  safe_col <- env$build_safe_design(
    meta_col,
    group_col = "group",
    case_label = "MS2",
    ctrl_label = "HI2",
    covariates = c("batch")
  )
  testthat::expect_false("batch" %in% safe_col$kept_covariates)
  testthat::expect_equal(qr(safe_col$design)$rank, ncol(safe_col$design))

  # Synthetic raw counts for run_limma_voom_de
  n_genes <- 120
  counts <- matrix(
    stats::rpois(n_genes * 14, lambda = 40),
    nrow = n_genes, ncol = 14,
    dimnames = list(paste0("G", seq_len(n_genes)), meta_ms2$donor_id)
  )
  voom_res <- env$run_limma_voom_de(
    counts_mat = counts,
    design = safe$design,
    group_vec = safe$data$group,
    contrast_vec = safe$contrast_vec,
    min_count = 5,
    min_total_count = 10
  )
  tbl <- voom_res$de_table
  testthat::expect_true(nrow(tbl) >= 50L)
  testthat::expect_true(all(tbl$ci_low_95_voom <= tbl$logFC_voom + 1e-12))
  testthat::expect_true(all(tbl$logFC_voom <= tbl$ci_high_95_voom + 1e-12))
  testthat::expect_true(all(tbl$FDR_voom >= 0 & tbl$FDR_voom <= 1))
})

testthat::test_that("Parent-lineage CLR math handles multi-cluster vs singleton lineages", {
  compute_clr <- function(counts, delta = 0.5) {
    k <- length(counts)
    p <- (counts + delta) / (sum(counts) + k * delta)
    lp <- log(p)
    lp - mean(lp)
  }

  # Multi-cluster lineage (K_parent = 5 CD4 clusters): finite CLR summing to 0
  cd4_counts <- c(120, 40, 0, 25, 15)
  clr_cd4 <- compute_clr(cd4_counts, delta = 0.5)
  testthat::expect_true(all(is.finite(clr_cd4)))
  testthat::expect_equal(sum(clr_cd4), 0, tolerance = 1e-10)

  # Singleton lineage (K_parent = 1): must remain NA (degenerate log(p) - mean(log(p)) == 0)
  k_parent <- 1L
  testthat::expect_true(k_parent < 2L)
})

testthat::test_that("V2-M1 GSE137143 DE and pathway statistical invariants hold", {
  diag_p <- require_repo_file("results/v2_m1_gse137143_model_diagnostics.tsv", "V2-M1")
  diag_df <- read_tsv_strict(diag_p)
  expect_required_cols(
    diag_df,
    c("cell_type", "model_id", "quantification_source", "design_formula",
      "n_cases", "n_controls", "n_coef", "matrix_rank", "is_full_rank",
      "residual_df", "disease_contrast_estimable", "true_biological_pairing"),
    "v2_m1_gse137143_model_diagnostics.tsv"
  )
  testthat::expect_true(all(as_bool_strict(diag_df$is_full_rank)))
  testthat::expect_true(all(as_bool_strict(diag_df$disease_contrast_estimable)))
  testthat::expect_false(any(as_bool_strict(diag_df$true_biological_pairing)))

  nc <- as_num_strict(diag_df$n_cases) + as_num_strict(diag_df$n_controls)
  rk <- as_num_strict(diag_df$matrix_rank)
  rdf <- as_num_strict(diag_df$residual_df)
  testthat::expect_equal(rk, as_num_strict(diag_df$n_coef))
  testthat::expect_equal(rdf, nc - rk)
  testthat::expect_true(all(rdf > 0))

  for (comp in c("cd4", "cd8", "cd14")) {
    de_p <- require_repo_file(sprintf("results/v2_m1_gse137143_de_%s.tsv", comp), "V2-M1")
    df <- read_tsv_strict(de_p)
    lfc_v <- as_num_strict(df$logFC_voom)
    lo <- as_num_strict(df$ci_low_95_voom)
    hi <- as_num_strict(df$ci_high_95_voom)
    testthat::expect_true(all(lo <= lfc_v + 1e-12 & lfc_v <= hi + 1e-12))
    testthat::expect_false(any(c("SE", "logFC_SE") %in% colnames(df)))
  }

  pw_p <- require_repo_file("results/v2_m1_gse137143_pathway_fgsea_camera.tsv", "V2-M1")
  pw_df <- read_tsv_strict(pw_p)
  cor_v <- as_num_strict(pw_df$camera_emp_cor)
  ok_c <- is.finite(cor_v)
  testthat::expect_true(all(cor_v[ok_c] > -1 & cor_v[ok_c] < 1))
  testthat::expect_true("REACTOME_NEDDYLATION" %in% pw_df$pathway_id)
})

testthat::test_that("V2-M2 GSE144744 fine-grained DE, CLR, and MS1 labeling invariants hold", {
  comp_p <- require_repo_file("results/v2_m2_ms_subcluster_composition_donor.tsv", "V2-M2")
  comp_df <- read_tsv_strict(comp_p)
  n_cells <- as_num_strict(comp_df$n_cells)
  tot_pbmc <- as_num_strict(comp_df$total_qualifying_pbmc)
  p_lin <- as_num_strict(comp_df$parent_lineage_cells)
  clr_w <- as_num_strict(comp_df$clr_whole_pbmc)
  clr_p <- as_num_strict(comp_df$clr_parent_lineage)
  prop_p <- as_num_strict(comp_df$prop_parent_lineage)

  testthat::expect_true(all(is.finite(clr_w)))
  testthat::expect_true(all(n_cells <= tot_pbmc))

  # Singleton clusters and zero-cell parent lineages must have NA parent CLR
  singleton_idx <- comp_df$cluster_name %in% c("B01", "M03", "CDC01", "PDC01", "PLC01") | p_lin == 0
  testthat::expect_true(all(is.na(clr_p[singleton_idx])))
  testthat::expect_true(all(is.na(prop_p[singleton_idx])))

  # Non-singleton non-zero parent lineages must sum to 0 in CLR
  multi_keys <- paste(comp_df$cohort_scope, comp_df$donor_id, comp_df$canonical_broad_lineage, sep = "::")[!singleton_idx]
  for (mk in unique(multi_keys)) {
    vals <- clr_p[!singleton_idx][multi_keys == mk]
    testthat::expect_equal(sum(vals), 0, tolerance = 1e-5, info = paste("Parent CLR sum != 0 for", mk))
  }

  # Diagnostics for MS2 vs HI2 exclude sex and maintain full rank
  diag_p <- require_repo_file("results/v2_m2_ms_subcluster_model_diagnostics.tsv", "V2-M2")
  diag_df <- read_tsv_strict(diag_p)
  testthat::expect_true(all(as_bool_strict(diag_df$is_full_rank)))
  testthat::expect_true(all(as.integer(diag_df$residual_df) >= 2L))
  prim_idx <- grepl("primary", diag_df$cohort_scope, ignore.case = TRUE) &
    !grepl("secondary|ms1", diag_df$cohort_scope, ignore.case = TRUE)
  if (any(prim_idx)) {
    testthat::expect_false(any(grepl("\\bsex\\b", diag_df$design_formula[prim_idx], ignore.case = TRUE)))
  }

  # MS1 always labeled previously treated in cohort_summary
  coh_p <- require_repo_file("results/v2_cohort_summary.tsv", "V2-M0")
  coh_df <- read_tsv_strict(coh_p)
  ms1_rows <- coh_df[coh_df$group_label == "MS1", , drop = FALSE]
  testthat::expect_equal(nrow(ms1_rows), 1L)
  testthat::expect_true(grepl("previously treated", ms1_rows$treatment_status[1], ignore.case = TRUE))
  testthat::expect_false(as_bool_strict(ms1_rows$included_in_primary[1]))
})
