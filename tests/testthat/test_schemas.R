REQUIRED_10_SINGSCORE <- c(
  "IFN_alpha", "IFN_gamma", "Inflammatory", "TNF_NFkB", "IL6_JAK_STAT3",
  "Antigen_Presentation", "Complement", "T_Cell_Activation", "B_Cell_Signaling", "Cytotoxicity"
)

REQUIRED_6_UCELL <- c(
  "Type_I_IFN", "Type_II_IFN", "Inflammatory",
  "Antigen_Presentation", "Cytotoxicity", "Immune_Regulatory"
)

testthat::test_that("test_m3c_provenance_schema", {
  p <- require_repo_file("results/m3c_ucell_geneset_provenance.tsv", "M3")
  df <- read_tsv_strict(p)
  expect_required_cols(
    df,
    c("signature_name", "axis", "source_collection", "source_version",
      "n_genes_defined", "n_genes_covid", "n_genes_ms", "n_genes_shared",
      "missing_genes_covid", "missing_genes_ms", "maxRank"),
    "m3c_ucell_geneset_provenance.tsv"
  )
  expect_equal(nrow(df), 6L)
  expect_true(all(REQUIRED_6_UCELL %in% df$signature_name),
              info = "m3c_ucell_geneset_provenance.tsv must contain all 6 prespecified UCell signatures")

  n_def <- as_num_strict(df$n_genes_defined)
  n_cov <- as_num_strict(df$n_genes_covid)
  n_ms <- as_num_strict(df$n_genes_ms)
  n_shr <- as_num_strict(df$n_genes_shared)
  mr <- as_num_strict(df$maxRank)

  expect_true(all(n_def > 0 & n_cov > 0 & n_ms > 0 & n_shr > 0))
  expect_true(all(n_shr <= pmin(n_cov, n_ms) & pmin(n_cov, n_ms) <= n_def))
  expect_true(all(mr == 1500))
  expect_true(all(nzchar(trimws(df$missing_genes_covid))))
  expect_true(all(nzchar(trimws(df$missing_genes_ms))))

  # Verify shared Antigen_Presentation and Cytotoxicity definitions in R/common/genesets.R if present
  gs_path <- file.path(REPO_ROOT, "R", "common", "genesets.R")
  if (file.exists(gs_path)) {
    gs_txt <- paste(readLines(gs_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION", gs_txt))
    expect_true(grepl("REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION", gs_txt))
    for (g in c("PRF1", "GZMA", "GZMB", "GZMH", "GZMK", "GNLY", "NKG7", "FASLG", "CTSW")) {
      expect_true(grepl(g, gs_txt), info = paste("Missing cytotoxicity gene in genesets.R:", g))
    }
  }
})

testthat::test_that("test_m1_m2_m4_diagnostics_valid", {
  diag_specs <- list(
    list(
      rel = "results/m1_model_diagnostics.tsv",
      ms = "M1",
      cols = c("dataset", "analysis_id", "design_formula", "n_cases", "n_controls",
               "n_coef", "matrix_rank", "is_full_rank", "residual_df",
               "disease_contrast_estimable", "true_biological_pairing", "covariate_notes")
    ),
    list(
      rel = "results/m2_model_diagnostics.tsv",
      ms = "M2",
      cols = c("dataset", "cell_type", "design_formula", "n_cases", "n_controls",
               "n_coef", "matrix_rank", "is_full_rank", "residual_df",
               "disease_contrast_estimable", "true_biological_pairing", "covariate_notes")
    ),
    list(
      rel = "results/m4_sensitivity_models.tsv",
      ms = "M4",
      cols = c("sensitivity_id", "dataset", "comparison", "design_formula",
               "n_cases", "n_controls", "n_coef", "matrix_rank", "is_full_rank",
               "residual_df", "disease_contrast_estimable", "covariate_notes")
    )
  )

  for (sp in diag_specs) {
    p <- require_repo_file(sp$rel, sp$ms)
    df <- read_tsv_strict(p)
    expect_required_cols(df, sp$cols, sp$rel)
    expect_true(nrow(df) >= 1L)

    full_rk <- as_bool_strict(df$is_full_rank)
    est <- as_bool_strict(df$disease_contrast_estimable)
    nc <- as_num_strict(df$n_cases) + as_num_strict(df$n_controls)
    rk <- as_num_strict(df$matrix_rank)
    rdf <- as_num_strict(df$residual_df)
    ncoef <- as_num_strict(df$n_coef)

    expect_true(all(full_rk), info = paste("Non-full-rank model in", sp$rel))
    expect_true(all(est), info = paste("Non-estimable contrast in", sp$rel))
    expect_true(all(rk == ncoef), info = paste("matrix_rank != n_coef in", sp$rel))
    expect_true(all(rdf > 0), info = paste("Non-positive residual_df in", sp$rel))
    expect_equal(rdf, nc - rk, info = paste("residual_df != N - rank in", sp$rel))

    # Female-only primary MS must never include sex in design_formula
    ms_prim_idx <- grepl("ms", df$dataset, ignore.case = TRUE) &
      !grepl("ms1|combined|sensitivity", paste(df$dataset, df$design_formula), ignore.case = TRUE)
    if ("analysis_id" %in% colnames(df)) {
      ms_prim_idx <- grepl("ms_primary", df$analysis_id, ignore.case = TRUE)
    } else if ("sensitivity_id" %in% colnames(df)) {
      ms_prim_idx <- grepl("ms_primary", df$comparison, ignore.case = TRUE)
    }
    if (any(ms_prim_idx)) {
      expect_false(any(grepl("\\bsex\\b", df$design_formula[ms_prim_idx], ignore.case = TRUE)),
                   info = paste("sex must be excluded from primary MS formula in", sp$rel))
    }
  }
})

testthat::test_that("test_m1_m2_completeness", {
  # M1 DE + fgsea + singscore
  for (rel in c("results/m1_de_covid.tsv", "results/m1_de_ms_primary.tsv")) {
    df <- read_tsv_strict(require_repo_file(rel, "M1"))
    expect_required_cols(
      df,
      c("gene_symbol", "dataset", "analysis_id", "n_cases", "n_controls",
        "logFC", "logCPM", "F", "PValue", "FDR", "in_common_universe"),
      rel
    )
    expect_true(nrow(df) > 1000L)
    expect_equal(length(unique(df$gene_symbol)), nrow(df),
                 info = paste("Duplicate gene_symbol in", rel))
    expect_true(all(as_bool_strict(df$in_common_universe) %in% c(TRUE, FALSE)))
  }

  for (rel in c("results/m1_fgsea_covid.tsv", "results/m1_fgsea_ms_primary.tsv")) {
    df <- read_tsv_strict(require_repo_file(rel, "M1"))
    expect_required_cols(
      df,
      c("pathway_id", "collection", "msigdb_version", "dataset", "analysis_id",
        "universe_size", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge"),
      rel
    )
    expect_true(nrow(df) >= 10L)
  }

  ss_sum <- read_tsv_strict(require_repo_file("results/m1_singscore_summary.tsv", "M1"))
  expect_required_cols(
    ss_sum,
    c("dataset", "signature_name", "n_cases", "n_controls",
      "median_case", "median_ctrl", "diff_median", "wilcox_p", "wilcox_fdr", "geneset_source"),
    "m1_singscore_summary.tsv"
  )
  for (ds in unique(ss_sum$dataset)) {
    sigs <- ss_sum$signature_name[ss_sum$dataset == ds]
    expect_equal(length(sigs), 10L, info = paste("Expected 10 singscore signatures for", ds))
  }

  # M2 marker verification, CLR tests, cell-type DE, cell-type fgsea
  mk <- read_tsv_strict(require_repo_file("results/m2_marker_verification.tsv", "M2"))
  expect_required_cols(
    mk,
    c("dataset", "cell_type", "marker_gene", "expected_population",
      "n_cells", "pct_expressing", "mean_log1p"),
    "m2_marker_verification.tsv"
  )

  clr_t <- read_tsv_strict(require_repo_file("results/m2_composition_clr_tests.tsv", "M2"))
  expect_required_cols(
    clr_t,
    c("dataset", "cell_type", "n_cases", "n_controls", "median_prop_case",
      "median_prop_ctrl", "clr_diff_median", "wilcox_p", "wilcox_fdr",
      "lm_clr_est", "lm_clr_p", "lm_clr_fdr"),
    "m2_composition_clr_tests.tsv"
  )

  for (rel in c("results/m2_celltype_de_covid.tsv", "results/m2_celltype_de_ms_primary.tsv")) {
    df <- read_tsv_strict(require_repo_file(rel, "M2"))
    expect_required_cols(
      df,
      c("gene_symbol", "dataset", "cell_type", "n_cases", "n_controls",
        "logFC", "logCPM", "F", "PValue", "FDR"),
      rel
    )
  }

  for (rel in c("results/m2_celltype_fgsea_covid.tsv", "results/m2_celltype_fgsea_ms_primary.tsv")) {
    df <- read_tsv_strict(require_repo_file(rel, "M2"))
    expect_required_cols(
      df,
      c("pathway_id", "collection", "msigdb_version", "dataset", "cell_type",
        "universe_scope", "universe_size", "pval", "padj", "log2err",
        "ES", "NES", "size", "leadingEdge"),
      rel
    )
    expect_true(all(df$universe_scope %in% c("common_celltype_universe", "single_cohort_only")))
  }
})

testthat::test_that("test_m3c_outputs_complete", {
  ct_sum <- read_tsv_strict(require_repo_file("results/m3c_ucell_celltype_summary.tsv", "M3"))
  expect_required_cols(
    ct_sum,
    c("dataset", "group", "cell_type", "signature_name", "n_cells",
      "n_donors", "mean_ucell", "median_ucell", "iqr_ucell"),
    "m3c_ucell_celltype_summary.tsv"
  )
  mean_u <- as_num_strict(ct_sum$mean_ucell)
  med_u <- as_num_strict(ct_sum$median_ucell)
  expect_true(all(mean_u >= 0 & mean_u <= 1, na.rm = TRUE))
  expect_true(all(med_u >= 0 & med_u <= 1, na.rm = TRUE))
  expect_true(all(REQUIRED_6_UCELL %in% ct_sum$signature_name))
  expect_true("All_PBMC" %in% ct_sum$cell_type)

  dc_df <- read_tsv_strict(require_repo_file("results/m3c_ucell_donor_celltype.tsv", "M3"))
  expect_required_cols(
    dc_df,
    c("dataset", "donor_id", "group", "cell_type", "signature_name",
      "n_cells", "mean_ucell", "median_ucell", "iqr_ucell"),
    "m3c_ucell_donor_celltype.tsv"
  )

  cmp_df <- read_tsv_strict(require_repo_file("results/m3c_ucell_vs_pseudobulk.tsv", "M3"))
  expect_required_cols(
    cmp_df,
    c("dataset", "cell_type_or_bulk", "signature_name",
      "ucell_diff_median", "pseudobulk_nes", "singscore_diff", "concordant_direction"),
    "m3c_ucell_vs_pseudobulk.tsv"
  )
  expect_true(nrow(cmp_df) >= 6L)
})
