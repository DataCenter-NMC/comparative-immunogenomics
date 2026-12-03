resolve_v2_1_scratch_root <- function() {
  env_scratch <- trimws(Sys.getenv("SCRATCH_ROOT", ""))
  if (nzchar(env_scratch)) return(env_scratch)
  user <- trimws(Sys.getenv("USER", ""))
  cand <- file.path("/dartfs-hpc/scratch", user, "comparative-immunogenomics")
  if (dir.exists(cand)) return(cand)
  file.path(REPO_ROOT, "work")
}

testthat::test_that("V2.1 nonoverlapping unique donor accounting invariants hold", {
  da_p <- require_repo_file("results/v2_donor_accounting_reconciled.tsv", "V2-M6")
  da <- read_tsv_strict(da_p)
  expect_required_cols(
    da,
    c(
      "dataset", "cohort_label", "total_unique_donors_audited",
      "primary_unique_donors", "secondary_only_unique_donors",
      "purely_excluded_unique_donors", "repeat_biological_samples",
      "total_biological_samples", "technical_libraries_or_lanes",
      "compartment_profiles_eligible", "multi_compartment_donors_3_2_1",
      "cross_study_independence_note"
    ),
    "v2_donor_accounting_reconciled.tsv"
  )
  testthat::expect_equal(nrow(da), 3L)

  tot_u <- as.integer(da$total_unique_donors_audited)
  prim_u <- as.integer(da$primary_unique_donors)
  sec_u <- as.integer(da$secondary_only_unique_donors)
  excl_u <- as.integer(da$purely_excluded_unique_donors)
  rep_s <- as.integer(da$repeat_biological_samples)
  bio_s <- as.integer(da$total_biological_samples)
  tech_l <- as.integer(da$technical_libraries_or_lanes)

  testthat::expect_equal(prim_u + sec_u + excl_u, tot_u)
  testthat::expect_equal(sum(tot_u), 336L)
  testthat::expect_equal(sum(prim_u), 215L)
  testthat::expect_equal(sum(sec_u), 19L)
  testthat::expect_equal(sum(excl_u), 102L)

  rownames(da) <- da$dataset
  testthat::expect_equal(as.integer(da["COVID19_EMTAB10026", "total_unique_donors_audited"]), 130L)
  testthat::expect_equal(as.integer(da["COVID19_EMTAB10026", "primary_unique_donors"]), 104L)
  testthat::expect_equal(as.integer(da["COVID19_EMTAB10026", "secondary_only_unique_donors"]), 0L)
  testthat::expect_equal(as.integer(da["COVID19_EMTAB10026", "purely_excluded_unique_donors"]), 26L)
  testthat::expect_equal(as.integer(da["COVID19_EMTAB10026", "repeat_biological_samples"]), 10L)
  testthat::expect_equal(as.integer(da["COVID19_EMTAB10026", "technical_libraries_or_lanes"]), 143L)

  testthat::expect_equal(as.integer(da["MS_GSE144744", "total_unique_donors_audited"]), 62L)
  testthat::expect_equal(as.integer(da["MS_GSE144744", "primary_unique_donors"]), 22L)
  testthat::expect_equal(as.integer(da["MS_GSE144744", "secondary_only_unique_donors"]), 19L)
  testthat::expect_equal(as.integer(da["MS_GSE144744", "purely_excluded_unique_donors"]), 21L)
  testthat::expect_equal(as.integer(da["MS_GSE144744", "repeat_biological_samples"]), 9L)
  testthat::expect_equal(as.integer(da["MS_GSE144744", "total_biological_samples"]), 71L)
  testthat::expect_equal(as.integer(da["MS_GSE144744", "technical_libraries_or_lanes"]), 204L)

  testthat::expect_equal(as.integer(da["MS_GSE137143", "total_unique_donors_audited"]), 144L)
  testthat::expect_equal(as.integer(da["MS_GSE137143", "primary_unique_donors"]), 89L)
  testthat::expect_equal(as.integer(da["MS_GSE137143", "secondary_only_unique_donors"]), 0L)
  testthat::expect_equal(as.integer(da["MS_GSE137143", "purely_excluded_unique_donors"]), 55L)
  testthat::expect_equal(as.integer(da["MS_GSE137143", "repeat_biological_samples"]), 0L)
  testthat::expect_equal(as.integer(da["MS_GSE137143", "technical_libraries_or_lanes"]), 427L)
  testthat::expect_equal(as.integer(da["MS_GSE137143", "compartment_profiles_eligible"]), 247L)
  testthat::expect_true(all(nzchar(trimws(da$cross_study_independence_note))))

  # Reconcile against GSE137143 sample audit table
  sa_p <- require_repo_file("results/v2_m1_gse137143_sample_audit.tsv", "V2-M1")
  sa <- read_tsv_strict(sa_p)
  testthat::expect_equal(nrow(sa), 427L)
  testthat::expect_equal(length(unique(sa$donor_id)), 144L)
  elig <- sa[as_bool_strict(sa$included_primary_rrms_vs_hc), , drop = FALSE]
  testthat::expect_equal(nrow(elig), 247L)
  testthat::expect_equal(length(unique(elig$donor_id)), 89L)
  comp_per_donor <- table(tapply(elig$cell_type, elig$donor_id, function(x) length(unique(x))))
  testthat::expect_equal(as.integer(comp_per_donor[["3"]]), 76L)
  testthat::expect_equal(as.integer(comp_per_donor[["2"]]), 6L)
  testthat::expect_equal(as.integer(comp_per_donor[["1"]]), 7L)

  # Reconcile against ms_donor_metadata.tsv if present on scratch or repo
  ms_meta_p <- file.path(resolve_v2_1_scratch_root(), "intermediates", "m0", "ms_donor_metadata.tsv")
  if (!file.exists(ms_meta_p)) {
    ms_meta_p <- file.path(REPO_ROOT, "m0", "ms_donor_metadata.tsv")
  }
  if (file.exists(ms_meta_p)) {
    ms_m <- read_tsv_strict(ms_meta_p)
    testthat::expect_equal(length(unique(ms_m$donor)), 62L)
    testthat::expect_equal(length(unique(ms_m$sample)), 71L)
    prim_d <- unique(ms_m$donor[ms_m$group %in% c("MS2", "HI2")])
    sec_d <- setdiff(unique(ms_m$donor[ms_m$group %in% c("MS1", "HI1")]), prim_d)
    excl_d <- setdiff(unique(ms_m$donor[!ms_m$group %in% c("MS2", "HI2", "MS1", "HI1")]), c(prim_d, sec_d))
    testthat::expect_equal(c(length(prim_d), length(sec_d), length(excl_d)), c(22L, 19L, 21L))
  }
})

testthat::test_that("V2.1 Figure 3a correlation scope and exploratory candidate invariants hold", {
  fig_r <- require_repo_file("R/v2_m7_figures.R", "V2-M7")
  fig_txt <- paste(readLines(fig_r, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  testthat::expect_true(grepl("m2_celltype_de_ms_primary\\.tsv", fig_txt))
  testthat::expect_true(grepl("gse144744_broad_secondary_de\\.tsv", fig_txt))
  testthat::expect_true(grepl("primary_MS2_vs_HI2", fig_txt))
  testthat::expect_true(grepl("secondary_MS1_MS2_vs_HI1_HI2", fig_txt))
  testthat::expect_true(grepl("facet_grid\\(scope ~ comp\\)", fig_txt))

  hl_p <- require_repo_file("results/v2_m6_exploratory_candidate_highlights.tsv", "V2-M6")
  hl <- read_tsv_strict(hl_p)
  expect_required_cols(
    hl,
    c(
      "gene_symbol", "matched_cell_type", "gse144744_scope",
      "candidate_definition_cohort", "target_cohort", "replication_tier",
      "n_candidates_tested", "disc_logFC", "disc_PValue", "disc_FDR",
      "targ_logFC", "targ_PValue", "targ_cohort_BH_FDR", "same_direction",
      "multiplicity_and_independence_note"
    ),
    "v2_m6_exploratory_candidate_highlights.tsv"
  )

  exp_sub <- hl[hl$replication_tier == "exploratory_top50_p05", , drop = FALSE]
  testthat::expect_equal(nrow(exp_sub), 6L)
  testthat::expect_true(all(as.integer(exp_sub$n_candidates_tested) <= 50L))
  testthat::expect_true(all(as_bool_strict(exp_sub$same_direction)))
  testthat::expect_true(all(as_num_strict(exp_sub$targ_cohort_BH_FDR) < 0.05))

  hl_keys <- paste(exp_sub$gene_symbol, exp_sub$matched_cell_type, exp_sub$gse144744_scope, sep = "::")
  testthat::expect_setequal(
    hl_keys,
    c(
      "BRD4::CD4_T_vs_CD4_T::primary_MS2_vs_HI2",
      "BRD4::CD8_T_vs_CD8_T::primary_MS2_vs_HI2",
      "TNFRSF9::CD8_T_vs_CD8_T::secondary_MS1_MS2_vs_HI1_HI2",
      "RNF26::CD8_T_vs_CD8_T::secondary_MS1_MS2_vs_HI1_HI2",
      "FBXO7::CD8_T_vs_CD8_T::secondary_MS1_MS2_vs_HI1_HI2",
      "DAG1::Classical_Mono_vs_CD14_Mono::secondary_MS1_MS2_vs_HI1_HI2"
    )
  )

  # ARHGEF25: CD4/CD8 tested vs CD14 filtered/not formally tested
  arh <- hl[hl$gene_symbol == "ARHGEF25", , drop = FALSE]
  testthat::expect_equal(nrow(arh), 3L)
  arh_cd14 <- arh[arh$matched_cell_type == "Classical_Mono_vs_CD14_Mono", , drop = FALSE]
  testthat::expect_equal(arh_cd14$replication_tier[1L], "not_tested_filterByExpr")
  testthat::expect_equal(as.integer(arh_cd14$n_candidates_tested[1L]), 0L)
  testthat::expect_true(is.na(as_num_strict(arh_cd14$targ_cohort_BH_FDR[1L])))

  gr_p <- require_repo_file("results/v2_m6_ms_cross_modality_gene_replication.tsv", "V2-M6")
  gr <- read_tsv_strict(gr_p)
  for (i in seq_len(nrow(exp_sub))) {
    hit <- gr[
      gr$matched_cell_type == exp_sub$matched_cell_type[i] &
        gr$gse144744_scope == exp_sub$gse144744_scope[i] &
        gr$replication_tier == "exploratory_top50_p05" &
        gr$candidate_definition_cohort == "GSE144744",
      , drop = FALSE
    ]
    testthat::expect_equal(nrow(hit), 1L)
    testthat::expect_equal(as.integer(hit$n_candidates_tested[1L]), as.integer(exp_sub$n_candidates_tested[i]))
    testthat::expect_true(exp_sub$gene_symbol[i] %in% strsplit(hit$replicated_genes_list[1L], ";", fixed = TRUE)[[1]])
  }
})

testthat::test_that("V2.1 CellANOVA equivalence, scale-matched IFN, synthesis, and brief invariants hold", {
  eq_p <- require_repo_file("results/v2_m3_cellanova_equivalence_check.tsv", "V2-M3")
  eq <- read_tsv_strict(eq_p)
  testthat::expect_setequal(eq$dataset, c("E-MTAB-10026", "GSE144744"))
  testthat::expect_true(all(eq$equivalence_verdict == "PASS_EQUIVALENT"))
  testthat::expect_true(all(as_num_strict(eq$main_effect_pearson) >= 0.999))
  testthat::expect_true(all(as_num_strict(eq$denoised_pearson) >= 0.999))
  testthat::expect_true(all(as_num_strict(eq$cmat_max_sin_theta) < 1e-3))
  testthat::expect_true(all(as_num_strict(eq$v_be_max_sin_theta) < 1e-3))
  testthat::expect_true(all(as_num_strict(eq$w_te_max_sin_theta) < 1e-3))

  ifn_p <- require_repo_file("results/v2_m3_cellanova_scale_matched_ifn.tsv", "V2-M3")
  ifn <- read_tsv_strict(ifn_p)
  testthat::expect_true(all(c("lognorm", "scale", "denoised") %in% ifn$expr_space))
  testthat::expect_true(all(is.finite(as_num_strict(ifn$std_ols_beta))))
  testthat::expect_true(all(is.finite(as_num_strict(ifn$raw_ols_beta))))
  testthat::expect_true(all(as_num_strict(ifn$donor_pooled_sd) > 0))
  gdir <- as_num_strict(ifn$gene_dir_concordance_vs_uncorr)
  testthat::expect_true(all(is.finite(gdir) & gdir >= 0 & gdir <= 1))

  ft_p <- require_repo_file("results/v2_m6_five_tier_evidence_synthesis.tsv", "V2-M6")
  ft <- read_tsv_strict(ft_p)
  expect_required_cols(ft, c("within_cohort_support", "cross_cohort_corroboration"), "five_tier_synthesis")
  testthat::expect_true(all(nzchar(trimws(ft$within_cohort_support))))
  testthat::expect_true(all(nzchar(trimws(ft$cross_cohort_corroboration))))
  f07 <- ft[ft$finding_id == "F07_GSE137143_CD14_Myeloid_Inflammatory_NFkB_IL6_Footprint", , drop = FALSE]
  f11 <- ft[ft$finding_id == "F11_GSE137143_Sorted_Compartment_Bulk_DE_Robustness", , drop = FALSE]
  testthat::expect_equal(nrow(f07), 1L)
  testthat::expect_equal(nrow(f11), 1L)
  testthat::expect_false(f07$evidence_tier[1L] == "Tier_4_Preliminary")
  testthat::expect_false(f11$evidence_tier[1L] == "Tier_4_Preliminary")

  brief_pdf <- require_repo_file("report/v2_executive_brief.pdf", "V2-M7")
  pdfinfo_bin <- Sys.which("pdfinfo")
  testthat::expect_true(nzchar(pdfinfo_bin))
  info_out <- system2(pdfinfo_bin, shQuote(brief_pdf), stdout = TRUE, stderr = TRUE)
  page_line <- grep("^Pages:", info_out, value = TRUE)
  testthat::expect_length(page_line, 1L)
  n_pages <- as.integer(sub("^Pages:\\s+", "", page_line))
  testthat::expect_true(n_pages >= 3L && n_pages <= 4L)
})
