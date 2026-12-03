testthat::test_that("fit_standardized_donor_lm and GSVA 2.0.0 API work on synthetic raw donor counts", {
  v2_utils_path <- file.path(REPO_ROOT, "R", "common", "v2_utils.R")
  if (!file.exists(v2_utils_path)) {
    testthat::skip("R/common/v2_utils.R not found")
  }
  env <- new.env(parent = globalenv())
  sys.source(v2_utils_path, envir = env)

  set.seed(101)
  df <- data.frame(
    donor_id = paste0("D", seq_len(20)),
    group = c(rep("CTRL", 10), rep("CASE", 10)),
    sex = rep(c("F", "M"), 10),
    age_z = rnorm(20),
    score = c(rnorm(10, mean = -0.3, sd = 0.2), rnorm(10, mean = 0.5, sd = 0.2)),
    stringsAsFactors = FALSE
  )
  fit_res <- env$fit_standardized_donor_lm(
    df,
    score_col = "score",
    group_col = "group",
    case_label = "CASE",
    ctrl_label = "CTRL",
    covariates = c("sex", "age_z"),
    numeric_cols = c("age_z")
  )
  testthat::expect_equal(nrow(fit_res), 1L)
  testthat::expect_true(is.finite(fit_res$std_effect))
  testthat::expect_true(fit_res$std_se > 0)
  testthat::expect_true(fit_res$ci_low_95 <= fit_res$std_effect && fit_res$std_effect <= fit_res$ci_high_95)
  testthat::expect_true(fit_res$std_effect > 0)

  if (requireNamespace("GSVA", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    mat <- matrix(
      stats::rpois(100 * 20, lambda = 30),
      nrow = 100, ncol = 20,
      dimnames = list(paste0("G", seq_len(100)), df$donor_id)
    )
    y <- edgeR::DGEList(counts = mat, group = factor(df$group))
    y <- edgeR::calcNormFactors(y, method = "TMM")
    lcpm <- edgeR::cpm(y, log = TRUE, prior.count = 1)
    gsets <- list(SetA = paste0("G", 1:15), SetSmall = paste0("G", 1:5))
    gp <- GSVA::gsvaParam(lcpm, gsets, minSize = 10, maxSize = 500, kcdf = "Gaussian", maxDiff = TRUE)
    gs_out <- GSVA::gsva(gp, verbose = FALSE)
    testthat::expect_true("SetA" %in% rownames(gs_out))
    testthat::expect_false("SetSmall" %in% rownames(gs_out))
    testthat::expect_equal(ncol(gs_out), 20L)
  }
})

testthat::test_that("V2-M3 CellANOVA audit, Harmony NA, and non-tuning invariants hold", {
  aud_p <- require_repo_file("results/v2_m3_cellanova_batch_audit.tsv", "V2-M3")
  aud <- read_tsv_strict(aud_p)
  sanger <- aud[tolower(trimws(aud$level_name)) == "sanger", , drop = FALSE]
  testthat::expect_equal(nrow(sanger), 1L)
  testthat::expect_equal(as.integer(sanger$n_controls), 0L)
  testthat::expect_false(as_bool_strict(sanger$has_control_pool))
  testthat::expect_false(as_bool_strict(sanger$control_pool_eligible))

  runs_p <- require_repo_file("results/v2_m3_cellanova_feasibility_and_runs.tsv", "V2-M3")
  runs <- read_tsv_strict(runs_p)
  testthat::expect_false(any(grepl("covid", runs$dataset, ignore.case = TRUE) & grepl("ms", runs$dataset, ignore.case = TRUE)))

  ex_p <- require_repo_file("results/v2_m3_cellanova_eval_expression_signatures.tsv", "V2-M3")
  ex <- read_tsv_strict(ex_p)
  harm <- ex[tolower(trimws(ex$method)) == "harmony", , drop = FALSE]
  if (nrow(harm) > 0L) {
    testthat::expect_true(all(is.na(as_num_strict(harm$spearman_vs_v1_raw_pb))))
    testthat::expect_true(all(is.na(as_num_strict(harm$sign_agreement_vs_v1_raw_pb))))
  }

  cor_p <- require_repo_file("results/v2_m3_cellanova_ms_gse137143_corroboration.tsv", "V2-M3")
  cor <- read_tsv_strict(cor_p)
  testthat::expect_false(any(as_bool_strict(cor$used_for_tuning)))
})

testthat::test_that("V2-M4 GSVA standardized effect CIs and FDR bounds hold", {
  prov_p <- require_repo_file("results/v2_m4_gsva_geneset_provenance.tsv", "V2-M4")
  prov <- read_tsv_strict(prov_p)
  testthat::expect_true(all(as.integer(prov$min_size) == 10L))
  testthat::expect_true("REACTOME_NEDDYLATION" %in% prov$pathway_id)

  eff_p <- require_repo_file("results/v2_m4_gsva_disease_effects.tsv", "V2-M4")
  eff <- read_tsv_strict(eff_p)
  est <- as_num_strict(eff$std_effect)
  lo <- as_num_strict(eff$ci_low_95)
  hi <- as_num_strict(eff$ci_high_95)
  fdr <- as_num_strict(eff$lm_fdr)
  ok <- is.finite(est) & is.finite(lo) & is.finite(hi)
  testthat::expect_true(sum(ok) >= 100L)
  testthat::expect_true(all(lo[ok] <= est[ok] + 1e-10 & est[ok] <= hi[ok] + 1e-10))
  ok_f <- is.finite(fdr)
  testthat::expect_true(all(fdr[ok_f] >= 0 & fdr[ok_f] <= 1))
})

testthat::test_that("V2-M5 PROGENy, CollecTRI, and signed network invariants hold", {
  pe_p <- require_repo_file("results/v2_m5_progeny_disease_effects.tsv", "V2-M5")
  pe <- read_tsv_strict(pe_p)
  testthat::expect_true(all(as.integer(pe$n_targets_covered) >= 5L))
  est <- as_num_strict(pe$std_effect)
  lo <- as_num_strict(pe$ci_low_95)
  hi <- as_num_strict(pe$ci_high_95)
  ok <- is.finite(est) & is.finite(lo) & is.finite(hi)
  testthat::expect_true(all(lo[ok] <= est[ok] + 1e-10 & est[ok] <= hi[ok] + 1e-10))

  ct_p <- require_repo_file("results/v2_m5_collectri_tf_activities.tsv", "V2-M5")
  ct <- read_tsv_strict(ct_p)
  testthat::expect_true(all(as.integer(ct$n_targets_covered) >= 5L))
  donor_idx <- ct$inference_mode == "donor_ulm"
  est_c <- as_num_strict(ct$std_effect_or_score[donor_idx])
  lo_c <- as_num_strict(ct$ci_low_95[donor_idx])
  hi_c <- as_num_strict(ct$ci_high_95[donor_idx])
  ok_c <- is.finite(est_c) & is.finite(lo_c) & is.finite(hi_c)
  testthat::expect_true(sum(ok_c) >= 50L)
  testthat::expect_true(all(lo_c[ok_c] <= est_c[ok_c] + 1e-10 & est_c[ok_c] <= hi_c[ok_c] + 1e-10))

  ed_p <- require_repo_file("results/v2_m5_regulatory_network_edges.tsv", "V2-M5")
  ed <- read_tsv_strict(ed_p)
  testthat::expect_true(all(ed$mor %in% c("1", "-1")))
  testthat::expect_true(all(nzchar(trimws(ed$edge_provenance))))
})
