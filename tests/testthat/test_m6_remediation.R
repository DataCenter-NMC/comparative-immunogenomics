test_that("M6 CAMERA whole-PBMC correlation-aware sensitivity tables are valid", {
  cam_p <- require_repo_file("results/m6_camera_whole_pbmc.tsv", "M5")
  prio_p <- require_repo_file("results/m6_camera_prioritized_summary.tsv", "M5")

  cam <- read_tsv_strict(cam_p)
  prio <- read_tsv_strict(prio_p)

  expect_required_cols(
    cam,
    c(
      "dataset", "pathway_id", "camera_ngenes", "fgsea_NES", "fgsea_padj",
      "camera_emp_direction", "camera_emp_cor", "camera_emp_pval", "camera_emp_fdr",
      "camera_01_direction", "camera_01_pval", "camera_01_fdr",
      "same_direction_fgsea_camera"
    ),
    "m6_camera_whole_pbmc.tsv"
  )
  expect_equal(nrow(cam), 140L)
  expect_equal(nrow(prio), 22L)
  expect_setequal(unique(cam$dataset), c("COVID19_EMTAB10026", "MS_GSE144744"))

  emp_cor <- as_num_strict(cam$camera_emp_cor)
  emp_fdr <- as_num_strict(cam$camera_emp_fdr)
  f01_fdr <- as_num_strict(cam$camera_01_fdr)
  expect_true(all(is.finite(emp_cor) & emp_cor > -1 & emp_cor < 1))
  expect_true(all(is.finite(emp_fdr) & emp_fdr >= 0 & emp_fdr <= 1))
  expect_true(all(is.finite(f01_fdr) & f01_fdr >= 0 & f01_fdr <= 1))

  same_dir <- as_bool_strict(cam$same_direction_fgsea_camera)
  for (ds in c("COVID19_EMTAB10026", "MS_GSE144744")) {
    expect_true(sum(same_dir[cam$dataset == ds]) >= 60L)
  }
})

test_that("M6 MS matched-stratum audit and additional sensitivity models are full-rank and valid", {
  aud_p <- require_repo_file("results/m6_ms_matched_stratum_audit.tsv", "M5")
  mod_p <- require_repo_file("results/m6_additional_sensitivity_models.tsv", "M5")
  sum_p <- require_repo_file("results/m6_additional_sensitivity_summary.tsv", "M5")

  aud <- read_tsv_strict(aud_p)
  mod <- read_tsv_strict(mod_p)
  sm <- read_tsv_strict(sum_p)

  expect_required_cols(
    aud,
    c("batch_pair", "exp_name", "V_10X", "ms2_donor", "hi2_donor", "reciprocal_match", "distinct_individuals", "same_exp_name"),
    "m6_ms_matched_stratum_audit.tsv"
  )
  expect_equal(nrow(aud), 11L)
  expect_equal(length(unique(aud$ms2_donor)), 11L)
  expect_equal(length(unique(aud$hi2_donor)), 11L)
  expect_equal(length(intersect(aud$ms2_donor, aud$hi2_donor)), 0L)
  expect_true(all(as_bool_strict(aud$reciprocal_match)))
  expect_true(all(as_bool_strict(aud$distinct_individuals)))
  expect_true(all(as_bool_strict(aud$same_exp_name)))

  expect_required_cols(
    mod,
    c("dataset", "comparison", "design_formula", "is_full_rank", "residual_df", "disease_contrast_estimable"),
    "m6_additional_sensitivity_models.tsv"
  )
  expect_true(all(as_bool_strict(mod$is_full_rank)))
  expect_true(all(as_bool_strict(mod$disease_contrast_estimable)))
  expect_true(all(as.integer(mod$residual_df) > 0L))

  ms_mods <- mod[mod$dataset == "MS_GSE144744", , drop = FALSE]
  expect_true(nrow(ms_mods) >= 2L)
  expect_true(all(nzchar(ms_mods$design_formula)))
  expect_false(any(grepl("\\bsex\\b", ms_mods$design_formula)))

  sanger_row <- sm[sm$comparison == "covid_excl_sanger", , drop = FALSE]
  expect_equal(nrow(sanger_row), 1L)
  expect_equal(as.integer(sanger_row$n_cases), 70L)
  expect_equal(as.integer(sanger_row$n_controls), 23L)
  expect_true(as_num_strict(sanger_row$logFC_spearman_vs_primary) > 0.99)
})

test_that("M6 ARHGEF25 donor-level audit confirms 2-donor HE-MK-003 outlier behavior", {
  prof_p <- require_repo_file("results/m6_arhgef25_donor_profile.tsv", "M5")
  infl_p <- require_repo_file("results/m6_arhgef25_influence.tsv", "M5")

  prof <- read_tsv_strict(prof_p)
  infl <- read_tsv_strict(infl_p)

  expect_equal(nrow(prof), 41L)
  raw_cnt <- as.integer(prof$arhgef25_raw_count)
  nz <- prof[raw_cnt > 0L, , drop = FALSE]
  expect_equal(nrow(nz), 2L)
  expect_true(all(nz$group == "HI2"))
  expect_true(all(nz$exp_name == "HE-MK-003"))

  voom_row <- infl[infl$analysis_model == "primary_limma_voom", , drop = FALSE]
  expect_equal(nrow(voom_row), 1L)
  expect_true(as_num_strict(voom_row$FDR) > 0.05)

  drop_rows <- infl[infl$analysis_model %in% c("drop_HH_OX_10", "drop_HH_OX_14", "drop_HH_OX_10_and_14", "drop_batch_HE_MK_003"), , drop = FALSE]
  expect_equal(nrow(drop_rows), 4L)
  expect_true(all(!as_bool_strict(drop_rows$passed_filterByExpr)))
})

test_that("M6 covariate-adjusted signature models have valid CIs and zero-heavy Immune_Regulatory audit", {
  sig_p <- require_repo_file("results/m6_signature_adjusted_models.tsv", "M5")
  sig <- read_tsv_strict(sig_p)

  expect_true(nrow(sig) >= 100L)
  est <- as_num_strict(sig$lm_est)
  lo <- as_num_strict(sig$ci_low_95)
  hi <- as_num_strict(sig$ci_high_95)
  ok <- is.finite(est) & is.finite(lo) & is.finite(hi)
  expect_true(sum(ok) > 50L)
  expect_true(all(lo[ok] <= est[ok] + 1e-12 & est[ok] <= hi[ok] + 1e-12))

  cov_all_uc <- sig[sig$dataset == "COVID19_EMTAB10026" & sig$assay == "UCell" &
                    sig$cell_type == "All_PBMC" & sig$model_type == "primary_adjusted", , drop = FALSE]
  expect_true(nrow(cov_all_uc) >= 1L)
  expect_true(all(as.integer(cov_all_uc$n_cases) == 81L & as.integer(cov_all_uc$n_controls) == 23L))

  ir_med <- sig[sig$signature_name == "Immune_Regulatory" & sig$score_summary == "median_ucell", , drop = FALSE]
  expect_true(nrow(ir_med) >= 2L)
  expect_true(any(as_num_strict(ir_med$pct_donors_zero) >= 0.85))
})

test_that("M6 M3B donor uncertainty CIs and Other_PBMC open-set routing tables are valid", {
  unc_p <- require_repo_file("results/m6_m3b_donor_uncertainty.tsv", "M5")
  rt_p <- require_repo_file("results/m6_m3b_other_pbmc_routing.tsv", "M5")

  unc <- read_tsv_strict(unc_p)
  rt <- read_tsv_strict(rt_p)

  expect_true(all(c("matched_6pop", "all_qualifying") %in% unc$query_subset))
  dm <- as_num_strict(unc$donor_mean)
  lo <- as_num_strict(unc$boot_ci_low_95)
  hi <- as_num_strict(unc$boot_ci_high_95)
  ok <- is.finite(dm) & is.finite(lo) & is.finite(hi)
  expect_true(all(lo[ok] >= 0 & hi[ok] <= 1))
  expect_true(all(lo[ok] <= dm[ok] + 1e-9 & dm[ok] <= hi[ok] + 1e-9))

  expect_setequal(unique(rt$direction), c("covid_ref_to_ms", "ms_ref_to_covid"))
  for (d in c("covid_ref_to_ms", "ms_ref_to_covid")) {
    sub_rt <- rt[rt$direction == d & rt$cohort_subset %in% c("MS2_vs_HI2", "COVID_vs_CTRL"), , drop = FALSE]
    rej <- sub_rt[sub_rt$predicted_cell_type == "rejected_unassigned", , drop = FALSE]
    expect_equal(nrow(rej), 1L)
    # Empirical finding: >90% of Other_PBMC accepted (rejection rate < 10%)
    expect_true(as_num_strict(rej$prop_of_other_pbmc) < 0.10)
  }
})
