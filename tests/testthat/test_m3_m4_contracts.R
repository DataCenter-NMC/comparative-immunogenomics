classify_cross_disease_ref <- function(effect_a, fdr_a, effect_b, fdr_b, alpha = 0.05) {
  sig_a <- !is.na(fdr_a) & (fdr_a < alpha)
  sig_b <- !is.na(fdr_b) & (fdr_b < alpha)
  same_dir <- (effect_a * effect_b) > 0
  if (sig_a && sig_b) {
    if (same_dir) return("supported_shared")
    return("supported_divergent")
  }
  if (sig_a || sig_b) {
    return("condition_enriched_candidate")
  }
  "unresolved"
}

testthat::test_that("test_m3b_metrics_and_no_label_leakage", {
  # 1. Static check on M3B scripts for query label isolation & Seurat v5 constraints
  py_m3b <- file.path(REPO_ROOT, "python", "m3b_export_subsets.py")
  r_m3b <- file.path(REPO_ROOT, "R", "m3b_seurat_mapping.R")

  if (file.exists(py_m3b)) {
    py_src <- paste(readLines(py_m3b, warn = FALSE), collapse = "\n")
    expect_true(grepl("query_eval_labels", py_src),
                info = "m3b_export_subsets.py must isolate query labels into query_eval_labels.tsv")
  }
  if (file.exists(r_m3b)) {
    r_lines <- readLines(r_m3b, warn = FALSE)
    r_src <- paste(r_lines, collapse = "\n")
    r_src_nocmt <- paste(sub("#.*$", "", r_lines), collapse = "\n")
    expect_true(grepl("FindTransferAnchors", r_src_nocmt) &&
                  grepl("TransferData", r_src_nocmt) &&
                  grepl("MapQuery", r_src_nocmt),
                info = "R/m3b_seurat_mapping.R must use FindTransferAnchors, TransferData, MapQuery")
    expect_true(grepl("return\\.model\\s*=\\s*TRUE", r_src_nocmt),
                info = "R/m3b_seurat_mapping.R must preserve fixed reference UMAP (return.model = TRUE)")
    expect_false(grepl("RunHarmony|scvi|RunRPCA", r_src_nocmt, ignore.case = TRUE),
                 info = "R/m3b_seurat_mapping.R must not perform Harmony/scVI/RPCA joint integration")
    # Ensure FindTransferAnchors/TransferData/MapQuery do not reference true_cell_type or query_eval_labels
    anchor_block <- regmatches(
      r_src,
      gregexpr("FindTransferAnchors\\([^;\\}]+\\)|TransferData\\([^;\\}]+\\)|MapQuery\\([^;\\}]+\\)", r_src)
    )[[1]]
    if (length(anchor_block) > 0L) {
      joined_calls <- paste(anchor_block, collapse = "\n")
      expect_false(grepl("query_eval_labels|true_cell_type", joined_calls),
                   info = "Query author labels must NOT appear inside Seurat mapping calls")
    }
  }

  # 2. Schema and invariant checks on results/m3b_*.tsv
  metrics_p <- require_repo_file("results/m3b_mapping_metrics.tsv", "M3")
  m_df <- read_tsv_strict(metrics_p)
  expect_required_cols(
    m_df,
    c("direction", "ref_dataset", "query_dataset", "cohort_subset", "query_subset",
      "n_ref_cells", "n_query_cells", "n_shared_genes", "rejection_threshold",
      "coverage_rate", "rejection_rate", "overall_agreement_raw",
      "overall_agreement_accepted", "balanced_accuracy", "macro_f1", "status"),
    "m3b_mapping_metrics.tsv"
  )
  expect_true(nrow(m_df) >= 1L)
  cov <- as_num_strict(m_df$coverage_rate)
  rej <- as_num_strict(m_df$rejection_rate)
  agr_raw <- as_num_strict(m_df$overall_agreement_raw)
  bal_acc <- as_num_strict(m_df$balanced_accuracy)
  mf1 <- as_num_strict(m_df$macro_f1)
  expect_true(all(cov >= 0 & cov <= 1, na.rm = TRUE))
  expect_true(all(rej >= 0 & rej <= 1, na.rm = TRUE))
  expect_equal(cov + rej, rep(1, length(cov)), tolerance = 1e-4)
  expect_true(all(agr_raw >= 0 & agr_raw <= 1, na.rm = TRUE))
  expect_true(all(bal_acc >= 0 & bal_acc <= 1, na.rm = TRUE))
  expect_true(all(mf1 >= 0 & mf1 <= 1, na.rm = TRUE))

  # Confusion table: raw + score_ge_0.50 + query_subset strata
  conf_p <- require_repo_file("results/m3b_confusion.tsv", "M3")
  c_df <- read_tsv_strict(conf_p)
  expect_required_cols(
    c_df,
    c("direction", "query_subset", "threshold_applied", "true_cell_type",
      "predicted_cell_type", "n_cells", "row_prop"),
    "m3b_confusion.tsv"
  )
  expect_true("raw" %in% c_df$threshold_applied)
  expect_true("score_ge_0.50" %in% c_df$threshold_applied)
  expect_true("matched_6pop" %in% c_df$query_subset)

  # Per-celltype, donor performance, confidence comparison, held-out ref eval
  per_ct_p <- require_repo_file("results/m3b_per_celltype_metrics.tsv", "M3")
  expect_required_cols(
    read_tsv_strict(per_ct_p),
    c("direction", "query_subset", "cell_type", "n_true", "n_accepted",
      "n_rejected", "precision", "recall", "f1", "coverage_rate", "median_pred_score"),
    "m3b_per_celltype_metrics.tsv"
  )

  donor_p <- require_repo_file("results/m3b_donor_performance.tsv", "M3")
  expect_required_cols(
    read_tsv_strict(donor_p),
    c("direction", "cohort_subset", "donor_id", "group", "n_cells",
      "coverage_rate", "agreement_accepted", "median_pred_score", "iqr_pred_score"),
    "m3b_donor_performance.tsv"
  )

  conf_cmp_p <- require_repo_file("results/m3b_confidence_disease_vs_ctrl.tsv", "M3")
  cc_df <- read_tsv_strict(conf_cmp_p)
  expect_required_cols(
    cc_df,
    c("direction", "cohort_subset", "metric", "n_cases", "n_controls",
      "median_case", "median_ctrl", "wilcox_p", "wilcox_fdr"),
    "m3b_confidence_disease_vs_ctrl.tsv"
  )
  expect_true(all(nzchar(trimws(cc_df$cohort_subset))))

  held_p <- require_repo_file("results/m3b_heldout_ref_eval.tsv", "M3")
  expect_required_cols(
    read_tsv_strict(held_p),
    c("direction", "n_train_ref_donors", "n_heldout_ref_donors", "n_heldout_cells",
      "rejection_threshold", "coverage_rate", "overall_agreement_accepted",
      "balanced_accuracy", "median_pred_score"),
    "m3b_heldout_ref_eval.tsv"
  )
})

testthat::test_that("test_m3c_donor_level_replicates_only", {
  # 1. Static check on R/m3c_ucell_scoring.R
  r_m3c <- file.path(REPO_ROOT, "R", "m3c_ucell_scoring.R")
  if (file.exists(r_m3c)) {
    src <- paste(readLines(r_m3c, warn = FALSE), collapse = "\n")
    expect_true(grepl("ScoreSignatures_UCell", src),
                info = "R/m3c_ucell_scoring.R must call UCell::ScoreSignatures_UCell")
    expect_true(grepl("SerialParam", src),
                info = "R/m3c_ucell_scoring.R must use SerialParam() for bounded chunked RAM")
  }

  # 2. Check donor-level sample sizes in results/m3c_ucell_donor_tests.tsv (never cell counts!)
  tests_p <- require_repo_file("results/m3c_ucell_donor_tests.tsv", "M3")
  df <- read_tsv_strict(tests_p)
  expect_required_cols(
    df,
    c("dataset", "cell_type", "signature_name", "n_cases", "n_controls",
      "median_case", "median_ctrl", "diff_median", "wilcox_p", "wilcox_fdr"),
    "m3c_ucell_donor_tests.tsv"
  )
  n_cases <- as_num_strict(df$n_cases)
  n_ctrls <- as_num_strict(df$n_controls)
  # Donor counts must be realistic biological cohort sizes (<< 250), never thousands of cells
  expect_true(all(n_cases <= 200 & n_ctrls <= 200, na.rm = TRUE),
              info = "n_cases/n_controls appear to be cell counts rather than donor biological replicates!")

  ms_rows <- df[grepl("ms", df$dataset, ignore.case = TRUE), , drop = FALSE]
  if (nrow(ms_rows) > 0L) {
    expect_true(all(as_num_strict(ms_rows$n_cases) <= 25 & as_num_strict(ms_rows$n_controls) <= 25, na.rm = TRUE),
                info = "MS UCell tests must use donor counts (<=11 primary or <=21 combined), not cell counts")
  }
  expect_true("All_PBMC" %in% df$cell_type,
              info = "m3c_ucell_donor_tests.tsv must include All_PBMC donor-level summary")
})

testthat::test_that("test_m3d_completed_or_documented", {
  m3d_p <- require_repo_file("results/m3d_metaneighbor_auroc.tsv", "M3")
  df <- read_tsv_strict(m3d_p)
  expect_required_cols(
    df,
    c("ref_dataset_cell_type", "query_dataset_cell_type", "auroc", "status", "notes"),
    "m3d_metaneighbor_auroc.tsv"
  )
  expect_true(nrow(df) >= 1L)
  statuses <- unique(tolower(trimws(df$status)))
  expect_true(all(statuses %in% c("completed", "deferred")),
              info = paste("Invalid M3D status:", paste(statuses, collapse = ", ")))

  if ("completed" %in% statuses) {
    auroc <- as_num_strict(df$auroc[tolower(trimws(df$status)) == "completed"])
    expect_true(all(!is.na(auroc) & auroc >= 0 & auroc <= 1),
                info = "Completed M3D AUROC values must be in [0, 1]")
    expect_true(nrow(df) >= 36L, info = "Expected at least 6x6 cell-type AUROC pairs for completed M3D")
  } else {
    expect_true(all(nzchar(trimws(df$notes)) & df$notes != "NA"),
                info = "Deferred M3D must record explicit reason in notes")
    proto_p <- file.path(REPO_ROOT, "PROTOCOL.md")
    if (file.exists(proto_p)) {
      ptxt <- paste(readLines(proto_p, warn = FALSE), collapse = "\n")
      expect_true(grepl("M3D|MetaNeighbor", ptxt),
                  info = "Deferred M3D must be documented in PROTOCOL.md")
    }
  }
})

testthat::test_that("test_m4_four_way_classification_logic", {
  # 1. Synthetic unit tests of the 4-way classification rules (R6)
  expect_equal(classify_cross_disease_ref(1.5, 0.001, 1.2, 0.01), "supported_shared")
  expect_equal(classify_cross_disease_ref(-1.1, 0.02, -0.8, 0.04), "supported_shared")
  expect_equal(classify_cross_disease_ref(1.5, 0.001, -1.2, 0.01), "supported_divergent")
  # Sig in A, NS in B -> condition_enriched_candidate (NOT disease_specific, NOT null_effect)
  expect_equal(classify_cross_disease_ref(1.5, 0.001, 0.1, 0.40), "condition_enriched_candidate")
  # NS in both -> unresolved (NOT null_effect)
  expect_equal(classify_cross_disease_ref(0.2, 0.30, -0.1, 0.60), "unresolved")

  # 2. Validate actual results/m4_cross_disease_genes.tsv & pathways when present
  valid_cats <- c("supported_shared", "supported_divergent", "condition_enriched_candidate", "unresolved")

  g_p <- require_repo_file("results/m4_cross_disease_genes.tsv", "M4")
  g_df <- read_tsv_strict(g_p)
  expect_required_cols(
    g_df,
    c("gene_symbol", "logFC_covid", "F_covid", "FDR_covid",
      "logFC_ms", "F_ms", "FDR_ms", "same_direction", "category"),
    "m4_cross_disease_genes.tsv"
  )
  expect_true(all(g_df$category %in% valid_cats))
  fdr_c <- as_num_strict(g_df$FDR_covid)
  fdr_m <- as_num_strict(g_df$FDR_ms)
  lfc_c <- as_num_strict(g_df$logFC_covid)
  lfc_m <- as_num_strict(g_df$logFC_ms)
  same_d <- as_bool_strict(g_df$same_direction)

  for (i in sample(seq_len(nrow(g_df)), min(nrow(g_df), 500L))) {
    expected <- classify_cross_disease_ref(lfc_c[i], fdr_c[i], lfc_m[i], fdr_m[i])
    expect_equal(g_df$category[i], expected,
                 info = paste("Gene category mismatch for", g_df$gene_symbol[i]))
    expect_equal(same_d[i], (lfc_c[i] * lfc_m[i]) > 0)
  }

  pw_p <- require_repo_file("results/m4_cross_disease_pathways.tsv", "M4")
  pw_df <- read_tsv_strict(pw_p)
  expect_required_cols(
    pw_df,
    c("pathway_id", "collection", "universe_size", "NES_covid",
      "padj_covid", "NES_ms", "padj_ms", "same_direction", "category"),
    "m4_cross_disease_pathways.tsv"
  )
  expect_true(all(pw_df$category %in% valid_cats))
})

testthat::test_that("test_m4_sensitivity_present", {
  lodo_p <- require_repo_file("results/m4_lodo_signatures.tsv", "M4")
  lodo_df <- read_tsv_strict(lodo_p)
  expect_required_cols(
    lodo_df,
    c("dataset", "signature_or_pathway", "metric_type", "full_diff",
      "lodo_min_diff", "lodo_median_diff", "lodo_max_diff",
      "n_donors_tested", "n_sign_flips"),
    "m4_lodo_signatures.tsv"
  )
  expect_true(all(lodo_df$metric_type %in% c("singscore_diff", "fgsea_nes")))
  mn <- as_num_strict(lodo_df$lodo_min_diff)
  md <- as_num_strict(lodo_df$lodo_median_diff)
  mx <- as_num_strict(lodo_df$lodo_max_diff)
  expect_true(all(mn <= md + 1e-12 & md <= mx + 1e-12, na.rm = TRUE))
  expect_true(all(as_num_strict(lodo_df$n_sign_flips) >= 0, na.rm = TRUE))

  sm_p <- require_repo_file("results/m4_sensitivity_models.tsv", "M4")
  sm_df <- read_tsv_strict(sm_p)
  expect_required_cols(
    sm_df,
    c("sensitivity_id", "dataset", "comparison", "design_formula",
      "n_cases", "n_controls", "n_coef", "matrix_rank", "is_full_rank",
      "residual_df", "disease_contrast_estimable", "covariate_notes"),
    "m4_sensitivity_models.tsv"
  )

  ss_p <- require_repo_file("results/m4_sensitivity_summary.tsv", "M4")
  ss_df <- read_tsv_strict(ss_p)
  expect_required_cols(
    ss_df,
    c("sensitivity_id", "dataset", "comparison", "n_cases", "n_controls",
      "n_sig_fdr05", "logFC_spearman_vs_primary", "sig_jaccard_vs_primary",
      "feasible", "notes"),
    "m4_sensitivity_summary.tsv"
  )
  # Check all 4 mandatory sensitivity analyses are represented
  all_text <- tolower(paste(ss_df$sensitivity_id, ss_df$comparison, collapse = " "))
  expect_true(grepl("unadj", all_text), info = "Missing sensitivity 1: unadjusted vs adjusted")
  expect_true(grepl("ms1|combined", all_text), info = "Missing sensitivity 2: combined MS1+MS2 vs HI1+HI2")
  expect_true(grepl("female", all_text), info = "Missing sensitivity 3: female-only COVID-19")
  expect_true(grepl("sever", all_text), info = "Missing sensitivity 4: COVID-19 severity")
})
