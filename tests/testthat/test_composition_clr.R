compute_clr_ref <- function(counts_vec, delta = 0.5) {
  k <- length(counts_vec)
  total_n <- sum(counts_vec)
  p_prime <- (counts_vec + delta) / (total_n + k * delta)
  log_p <- log(p_prime)
  log_p - mean(log_p)
}

testthat::test_that("test_clr_zero_handling_includes_other_pbmc", {
  # K = 7 populations: 6 major + Other_PBMC, delta = 0.5
  pops <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono", "Other_PBMC")
  expect_equal(length(pops), 7L)

  # Donor with zero Nonclassical_Mono and non-zero Other_PBMC
  counts_d1 <- c(400, 200, 150, 100, 120, 0, 30)
  clr_d1 <- compute_clr_ref(counts_d1, delta = 0.5)
  expect_true(all(is.finite(clr_d1)))
  expect_equal(sum(clr_d1), 0, tolerance = 1e-10)

  # Verify denominator includes Other_PBMC (N_d = 1000, not 970)
  p_nonclass <- (0 + 0.5) / (1000 + 7 * 0.5)
  p_cd4 <- (400 + 0.5) / (1000 + 7 * 0.5)
  expect_equal(clr_d1[1] - clr_d1[6], log(p_cd4 / p_nonclass), tolerance = 1e-12)

  # Check R/m2_composition_de.R source if present
  m2_comp_path <- file.path(REPO_ROOT, "R", "m2_composition_de.R")
  if (file.exists(m2_comp_path)) {
    src <- paste(readLines(m2_comp_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("Other_PBMC", src), info = "m2_composition_de.R must include Other_PBMC in denominator")
    expect_true(grepl("0\\.5", src), info = "m2_composition_de.R must use prespecified delta = 0.5")
  }

  # Validate results/m2_composition_donor.tsv when generated
  comp_path <- require_repo_file("results/m2_composition_donor.tsv", "M2")
  df <- read_tsv_strict(comp_path)
  expect_required_cols(
    df,
    c("dataset", "donor_id", "group", "cell_type", "n_cells",
      "total_qualifying_cells", "proportion", "clr_value", "clr_pseudocount"),
    "m2_composition_donor.tsv"
  )

  df$n_cells_num <- as_num_strict(df$n_cells)
  df$tot_num <- as_num_strict(df$total_qualifying_cells)
  df$prop_num <- as_num_strict(df$proportion)
  df$clr_num <- as_num_strict(df$clr_value)
  df$delta_num <- as_num_strict(df$clr_pseudocount)

  expect_true(all(abs(df$delta_num - 0.5) < 1e-9))
  expect_true(all(is.finite(df$clr_num)))

  keys <- paste(df$dataset, df$donor_id, sep = "::")
  for (k in unique(keys)) {
    sub <- df[keys == k, , drop = FALSE]
    expect_equal(nrow(sub), 7L, info = paste("Expected K=7 cell types for", k))
    expect_true("Other_PBMC" %in% sub$cell_type, info = paste("Missing Other_PBMC for", k))
    expect_equal(sum(sub$n_cells_num), sub$tot_num[1], tolerance = 1e-9)
    expect_equal(sum(sub$prop_num), 1, tolerance = 1e-6)
    expect_equal(sum(sub$clr_num), 0, tolerance = 1e-6)
    expected_clr <- compute_clr_ref(sub$n_cells_num, delta = 0.5)
    expect_equal(sub$clr_num, expected_clr, tolerance = 1e-5)
  }
})
