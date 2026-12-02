#!/usr/bin/env Rscript
# Parallel per-dataset M2 composition (6-population + Other_PBMC CLR) and cell-type pseudobulk DE.

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = TRUE)))
  }
  file.path(getwd(), "R")
}

script_dir <- get_script_dir()
source(file.path(script_dir, "common", "io_schemas.R"))
source(file.path(script_dir, "common", "edgeR_utils.R"))

CANONICAL_6_POPS <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono")
CANONICAL_7_POPS <- c(CANONICAL_6_POPS, "Other_PBMC")
CLR_PSEUDOCOUNT <- 0.5
MIN_CELLS_THRESHOLD <- 30L
MIN_DONORS_PER_GROUP <- 5L

parse_cli_dataset <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  idx <- which(args == "--dataset")
  if (length(idx) == 0L || idx[1L] >= length(args)) {
    stop("Usage: Rscript R/m2_composition_de.R --dataset <covid|ms>")
  }
  ds <- tolower(trimws(args[idx[1L] + 1L]))
  if (!ds %in% c("covid", "ms")) {
    stop("--dataset must be 'covid' or 'ms', got: ", ds)
  }
  ds
}

parse_age_midpoint <- function(x) {
  s <- trimws(as.character(x))
  num <- suppressWarnings(as.numeric(s))
  out <- num
  need <- is.na(out)
  if (any(need)) {
    m <- regmatches(s[need], regexec("^\\[?\\(?\\s*([0-9.]+)\\s*,\\s*([0-9.]+)\\s*\\]?\\)?$", s[need]))
    out[need] <- vapply(m, function(tok) {
      if (length(tok) == 3L) 0.5 * (as.numeric(tok[2L]) + as.numeric(tok[3L])) else NA_real_
    }, numeric(1L))
  }
  out
}

compute_clr_7pop <- function(counts_vec, delta = 0.5) {
  stopifnot(length(counts_vec) == 7L)
  total_n <- sum(counts_vec)
  p_prime <- (counts_vec + delta) / (total_n + 7.0 * delta)
  log_p <- log(p_prime)
  log_p - mean(log_p)
}

describe_factor_overlap <- function(df, factor_col, group_col, case_lbl, ctrl_lbl) {
  tab <- table(df[[factor_col]], df[[group_col]])
  lvls <- rownames(tab)
  single_grp <- character(0L)
  for (lv in lvls) {
    nc <- if (case_lbl %in% colnames(tab)) as.integer(tab[lv, case_lbl]) else 0L
    nh <- if (ctrl_lbl %in% colnames(tab)) as.integer(tab[lv, ctrl_lbl]) else 0L
    if (nc == 0L || nh == 0L) {
      single_grp <- c(single_grp, sprintf("%s(%d %s/%d %s)", lv, nc, case_lbl, nh, ctrl_lbl))
    }
  }
  n_overlap <- length(lvls) - length(single_grp)
  list(
    n_levels = length(lvls),
    n_overlap_levels = n_overlap,
    single_group_str = if (length(single_grp) > 0L) paste(single_grp, collapse = ",") else "none"
  )
}

build_safe_design <- function(meta_df, ds_tag, case_lbl, ctrl_lbl) {
  meta <- meta_df
  meta$group <- factor(as.character(meta$group), levels = c(ctrl_lbl, case_lbl))

  notes <- character(0L)
  if (ds_tag == "covid") {
    meta$site <- droplevels(factor(as.character(meta$site)))
    meta$sex <- droplevels(factor(as.character(meta$sex)))
    meta$age_midpoint <- as.numeric(meta$age_midpoint)

    cand_terms <- character(0L)
    if (nlevels(meta$site) >= 2L) {
      ov_site <- describe_factor_overlap(meta, "site", "group", case_lbl, ctrl_lbl)
      if (ov_site$n_overlap_levels >= 1L) {
        cand_terms <- c(cand_terms, "site")
        if (ov_site$single_group_str != "none") {
          notes <- c(notes, paste0("site single-group strata absorbed: ", ov_site$single_group_str))
        }
      } else {
        notes <- c(notes, "site dropped (zero case-control overlap across levels)")
      }
    } else {
      notes <- c(notes, "site dropped (<2 levels)")
    }

    if (nlevels(meta$sex) >= 2L) {
      ov_sex <- describe_factor_overlap(meta, "sex", "group", case_lbl, ctrl_lbl)
      if (ov_sex$n_overlap_levels >= 1L) {
        cand_terms <- c(cand_terms, "sex")
      } else {
        notes <- c(notes, "sex dropped (zero case-control overlap)")
      }
    } else {
      notes <- c(notes, "sex dropped (<2 levels)")
    }

    if (sum(is.finite(meta$age_midpoint)) == nrow(meta) && stats::sd(meta$age_midpoint) > 0) {
      cand_terms <- c(cand_terms, "age_midpoint")
    } else {
      notes <- c(notes, "age_midpoint dropped (missing or zero variance)")
    }
    notes <- c("true_biological_pairing=FALSE", notes)
  } else {
    # Primary MS (MS2 vs HI2): female-only, strictly exclude sex!
    meta$exp_name <- droplevels(factor(as.character(meta$exp_name)))
    meta$V_10X <- droplevels(factor(as.character(meta$V_10X)))
    meta$age_sampling <- as.numeric(meta$age_sampling)

    cand_terms <- character(0L)
    if (sum(is.finite(meta$age_sampling)) == nrow(meta) && stats::sd(meta$age_sampling) > 0) {
      cand_terms <- c(cand_terms, "age_sampling")
    }
    if (nlevels(meta$exp_name) >= 2L) {
      ov_exp <- describe_factor_overlap(meta, "exp_name", "group", case_lbl, ctrl_lbl)
      if (ov_exp$n_overlap_levels >= 1L) {
        cand_terms <- c(cand_terms, "exp_name")
        if (ov_exp$single_group_str != "none") {
          notes <- c(notes, paste0("exp_name single-group strata absorbed: ", ov_exp$single_group_str))
        }
      } else if (nlevels(meta$V_10X) >= 2L) {
        cand_terms <- c(cand_terms, "V_10X")
        notes <- c(notes, "exp_name replaced by V_10X (zero overlap in exp_name)")
      }
    } else if (nlevels(meta$V_10X) >= 2L) {
      cand_terms <- c(cand_terms, "V_10X")
    }
    notes <- c("sex excluded (female-only MS2 vs HI2)", "true_biological_pairing=FALSE", notes)
  }

  # Iteratively verify full rank and positive residual df
  make_formula_str <- function(terms_vec) {
    if (length(terms_vec) == 0L) "~ 0 + group" else paste("~ 0 + group +", paste(terms_vec, collapse = " + "))
  }

  active_terms <- cand_terms
  repeat {
    f_str <- make_formula_str(active_terms)
    des <- stats::model.matrix(stats::as.formula(f_str), data = meta)
    rk <- qr(des)$rank
    rdf <- nrow(des) - rk
    if (rk == ncol(des) && rdf >= 2L) {
      break
    }
    if (length(active_terms) == 0L) {
      stop("Even unadjusted ~ 0 + group design failed rank/df checks.")
    }
    dropped <- active_terms[length(active_terms)]
    active_terms <- active_terms[-length(active_terms)]
    notes <- c(notes, sprintf("dropped %s to preserve full rank / positive df", dropped))
  }

  colnames(des) <- make.names(colnames(des))
  grp_case_col <- paste0("group", make.names(case_lbl))
  grp_ctrl_col <- paste0("group", make.names(ctrl_lbl))
  contrast_vec <- rep(0, ncol(des))
  names(contrast_vec) <- colnames(des)
  contrast_vec[grp_case_col] <- 1
  contrast_vec[grp_ctrl_col] <- -1

  list(
    design = des,
    formula_str = make_formula_str(active_terms),
    contrast_vec = contrast_vec,
    meta = meta,
    notes = paste(notes, collapse = "; ")
  )
}

run_dataset_m2 <- function(ds_tag) {
  repo_root <- get_repo_root()
  scratch_root <- get_scratch_root()
  m0_dir <- file.path(scratch_root, "intermediates", "m0")
  m2_dir <- file.path(scratch_root, "intermediates", "m2")
  if (!dir.exists(m2_dir)) dir.create(m2_dir, recursive = TRUE, showWarnings = FALSE)

  if (ds_tag == "covid") {
    dataset_name <- "COVID19_EMTAB10026"
    case_lbl <- "COVID"
    ctrl_lbl <- "CTRL"
    counts_path <- file.path(m2_dir, "covid_donor_celltype_counts.tsv")
    pb_cols_path <- file.path(m2_dir, "covid_celltype_pb_cols.tsv")
    pb_mat_path <- file.path(m2_dir, "covid_celltype_pseudobulk.tsv.gz")
    donor_meta_path <- file.path(m0_dir, "covid_donor_metadata.tsv")
    de_out_path <- file.path(repo_root, "results", "m2_celltype_de_covid.tsv")
  } else {
    dataset_name <- "MS_GSE144744"
    case_lbl <- "MS2"
    ctrl_lbl <- "HI2"
    counts_path <- file.path(m2_dir, "ms_donor_celltype_counts.tsv")
    pb_cols_path <- file.path(m2_dir, "ms_celltype_pb_cols.tsv")
    pb_mat_path <- file.path(m2_dir, "ms_celltype_pseudobulk.tsv.gz")
    donor_meta_path <- file.path(m0_dir, "ms_donor_metadata.tsv")
    de_out_path <- file.path(repo_root, "results", "m2_celltype_de_ms_primary.tsv")
  }

  counts_df <- read_tsv_strict(counts_path)
  pb_cols <- read_tsv_strict(pb_cols_path)
  donor_meta <- read_tsv_strict(donor_meta_path)

  # Harmonize donor metadata and restrict MS to primary cohort (MS2 vs HI2)
  if (ds_tag == "covid") {
    donor_meta$age_midpoint <- parse_age_midpoint(donor_meta$age)
  } else {
    counts_df <- counts_df[counts_df$group %in% c("MS2", "HI2"), , drop = FALSE]
    pb_cols <- pb_cols[pb_cols$group %in% c("MS2", "HI2"), , drop = FALSE]
    donor_meta <- donor_meta[donor_meta$group %in% c("MS2", "HI2"), , drop = FALSE]
    donor_meta$donor_id <- donor_meta$donor
    donor_meta$age_sampling <- as.numeric(donor_meta$age_sampling)
  }

  counts_df$n_cells <- as.integer(counts_df$n_cells)
  counts_df$total_qualifying_cells <- as.integer(counts_df$total_qualifying_cells)
  pb_cols$n_cells <- as.integer(pb_cols$n_cells)

  # 1. Composition & CLR across all K = 7 populations (explicitly including Other_PBMC)
  donors_sorted <- sort(unique(counts_df$donor_id))
  comp_list <- vector("list", length(donors_sorted))
  for (i in seq_along(donors_sorted)) {
    d <- donors_sorted[i]
    sub <- counts_df[counts_df$donor_id == d, , drop = FALSE]
    idx <- match(CANONICAL_7_POPS, sub$cell_type)
    if (any(is.na(idx))) {
      stop("Missing canonical 7-population entry for donor ", d)
    }
    sub <- sub[idx, , drop = FALSE]
    tot_q <- sum(sub$n_cells)
    if (tot_q != sub$total_qualifying_cells[1L]) {
      stop("Total qualifying cells mismatch for donor ", d)
    }
    prop_vec <- sub$n_cells / tot_q
    clr_vec <- compute_clr_7pop(sub$n_cells, delta = CLR_PSEUDOCOUNT)

    comp_list[[i]] <- data.frame(
      dataset = dataset_name,
      donor_id = d,
      group = sub$group[1L],
      cell_type = CANONICAL_7_POPS,
      n_cells = as.integer(sub$n_cells),
      total_qualifying_cells = as.integer(tot_q),
      proportion = prop_vec,
      clr_value = clr_vec,
      clr_pseudocount = CLR_PSEUDOCOUNT,
      stringsAsFactors = FALSE
    )
  }
  comp_donor_df <- do.call(rbind, comp_list)
  rownames(comp_donor_df) <- NULL
  write_tsv_strict(comp_donor_df, file.path(m2_dir, paste0(ds_tag, "_composition_donor.tsv")))

  # 2. CLR disease vs control tests (Wilcoxon + covariate-adjusted lm)
  clr_test_list <- vector("list", length(CANONICAL_7_POPS))
  for (k in seq_along(CANONICAL_7_POPS)) {
    ct <- CANONICAL_7_POPS[k]
    sub_ct <- merge(
      comp_donor_df[comp_donor_df$cell_type == ct, , drop = FALSE],
      donor_meta[, setdiff(colnames(donor_meta), c("group")), drop = FALSE],
      by = "donor_id",
      all.x = TRUE,
      sort = FALSE
    )
    sub_ct <- sub_ct[order(sub_ct$donor_id), , drop = FALSE]
    case_mask <- sub_ct$group == case_lbl
    ctrl_mask <- sub_ct$group == ctrl_lbl

    wt <- stats::wilcox.test(sub_ct$clr_value[case_mask], sub_ct$clr_value[ctrl_mask], exact = FALSE)
    des_info <- build_safe_design(sub_ct, ds_tag, case_lbl, ctrl_lbl)
    # Refit lm with intercept (group ref = ctrl_lbl) for clean covariate-adjusted case-vs-ctrl coefficient
    lm_terms <- sub("^~ 0 \\+ ", "clr_value ~ ", des_info$formula_str)
    lm_fit <- stats::lm(stats::as.formula(lm_terms), data = des_info$meta)
    sm <- summary(lm_fit)$coefficients
    coef_row <- paste0("group", case_lbl)
    if (!coef_row %in% rownames(sm)) {
      stop("Could not locate group coefficient ", coef_row, " in CLR lm for ", ct)
    }

    clr_test_list[[k]] <- data.frame(
      dataset = dataset_name,
      cell_type = ct,
      n_cases = sum(case_mask),
      n_controls = sum(ctrl_mask),
      median_prop_case = stats::median(sub_ct$proportion[case_mask]),
      median_prop_ctrl = stats::median(sub_ct$proportion[ctrl_mask]),
      clr_diff_median = stats::median(sub_ct$clr_value[case_mask]) - stats::median(sub_ct$clr_value[ctrl_mask]),
      wilcox_p = as.numeric(wt$p.value),
      wilcox_fdr = NA_real_,
      lm_clr_est = as.numeric(sm[coef_row, "Estimate"]),
      lm_clr_p = as.numeric(sm[coef_row, "Pr(>|t|)"]),
      lm_clr_fdr = NA_real_,
      stringsAsFactors = FALSE
    )
  }
  clr_tests_df <- do.call(rbind, clr_test_list)
  clr_tests_df$wilcox_fdr <- stats::p.adjust(clr_tests_df$wilcox_p, method = "BH")
  clr_tests_df$lm_clr_fdr <- stats::p.adjust(clr_tests_df$lm_clr_p, method = "BH")
  write_tsv_strict(clr_tests_df, file.path(m2_dir, paste0(ds_tag, "_composition_clr_tests.tsv")))

  # 3. Cell-type eligibility (6 major populations: >= 30 cells/donor AND >= 5 donors in BOTH groups)
  elig_list <- vector("list", length(CANONICAL_6_POPS))
  for (k in seq_along(CANONICAL_6_POPS)) {
    ct <- CANONICAL_6_POPS[k]
    sub_ct <- comp_donor_df[comp_donor_df$cell_type == ct, , drop = FALSE]
    n_cases_elig <- sum(sub_ct$group == case_lbl & sub_ct$n_cells >= MIN_CELLS_THRESHOLD)
    n_ctrls_elig <- sum(sub_ct$group == ctrl_lbl & sub_ct$n_cells >= MIN_CELLS_THRESHOLD)
    is_elig <- (n_cases_elig >= MIN_DONORS_PER_GROUP) && (n_ctrls_elig >= MIN_DONORS_PER_GROUP)

    elig_list[[k]] <- data.frame(
      dataset = dataset_name,
      cell_type = ct,
      min_cells_threshold = MIN_CELLS_THRESHOLD,
      min_donors_per_group = MIN_DONORS_PER_GROUP,
      n_cases_eligible = as.integer(n_cases_elig),
      n_ctrls_eligible = as.integer(n_ctrls_elig),
      is_eligible = is_elig,
      median_cells_per_donor = stats::median(sub_ct$n_cells),
      stringsAsFactors = FALSE
    )
  }
  elig_df <- do.call(rbind, elig_list)
  write_tsv_strict(elig_df, file.path(m2_dir, paste0(ds_tag, "_celltype_eligibility.tsv")))

  # 4. Load raw UMI cell-type pseudobulk matrix and run diagnostics + edgeR QL DE per eligible cell type
  message(sprintf("[m2_composition_de:%s] Reading %s ...", ds_tag, pb_mat_path))
  if (grepl("\\.gz$", pb_mat_path)) {
    pb_dt <- data.table::fread(
      cmd = sprintf("gzip -dc %s", shQuote(pb_mat_path)),
      sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE
    )
  } else {
    pb_dt <- data.table::fread(
      pb_mat_path,
      sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE
    )
  }
  genes <- pb_dt$gene_symbol
  pb_dt$gene_symbol <- NULL
  pb_mat_all <- as.matrix(pb_dt)
  storage.mode(pb_mat_all) <- "integer"
  rownames(pb_mat_all) <- genes
  rm(pb_dt)

  diag_list <- list()
  de_list <- list()

  for (k in seq_len(nrow(elig_df))) {
    ct <- elig_df$cell_type[k]
    if (!isTRUE(elig_df$is_eligible[k])) {
      message(sprintf("[m2_composition_de:%s] Skipping ineligible cell type %s", ds_tag, ct))
      next
    }

    sub_cols <- pb_cols[pb_cols$cell_type == ct & pb_cols$n_cells >= MIN_CELLS_THRESHOLD, , drop = FALSE]
    sub_cols <- sub_cols[order(sub_cols$donor_id), , drop = FALSE]
    missing_cols <- setdiff(sub_cols$col_id, colnames(pb_mat_all))
    if (length(missing_cols) > 0L) {
      stop("Missing pseudobulk columns for ", ct, ": ", paste(missing_cols, collapse = ", "))
    }

    mat_ct <- pb_mat_all[, sub_cols$col_id, drop = FALSE]
    colnames(mat_ct) <- sub_cols$donor_id
    verify_raw_umi_matrix(mat_ct)

    meta_ct <- merge(
      sub_cols[, c("donor_id", "group", "n_cells"), drop = FALSE],
      donor_meta[, setdiff(colnames(donor_meta), "group"), drop = FALSE],
      by = "donor_id",
      all.x = TRUE,
      sort = FALSE
    )
    meta_ct <- meta_ct[match(colnames(mat_ct), meta_ct$donor_id), , drop = FALSE]
    stopifnot(identical(meta_ct$donor_id, colnames(mat_ct)))

    des_info <- build_safe_design(meta_ct, ds_tag, case_lbl, ctrl_lbl)
    diag_row <- check_design_diagnostics(
      design = des_info$design,
      group_vec = as.character(meta_ct$group),
      dataset = dataset_name,
      analysis_id = ct,
      design_formula_str = des_info$formula_str,
      case_label = case_lbl,
      ctrl_label = ctrl_lbl,
      contrast_vec = des_info$contrast_vec,
      true_biological_pairing = FALSE,
      covariate_notes = des_info$notes
    )
    names(diag_row)[names(diag_row) == "analysis_id"] <- "cell_type"
    stopifnot(
      isTRUE(diag_row$is_full_rank),
      isTRUE(diag_row$disease_contrast_estimable),
      diag_row$residual_df > 0L
    )
    diag_list[[length(diag_list) + 1L]] <- diag_row

    de_res <- run_edger_ql_de(
      counts_mat = mat_ct,
      design = des_info$design,
      group_vec = as.character(meta_ct$group),
      contrast_vec = des_info$contrast_vec,
      min_count = 10,
      min_total_count = 15
    )

    tab <- de_res$de_table
    tab$dataset <- dataset_name
    tab$cell_type <- ct
    tab$n_cases <- diag_row$n_cases
    tab$n_controls <- diag_row$n_controls
    tab <- tab[, c(
      "gene_symbol", "dataset", "cell_type", "n_cases", "n_controls",
      "logFC", "logCPM", "F", "PValue", "FDR"
    ), drop = FALSE]
    de_list[[length(de_list) + 1L]] <- tab

    n_sig <- sum(tab$FDR < 0.05, na.rm = TRUE)
    message(sprintf(
      "[m2_composition_de:%s] %s: %d cases vs %d ctrls, tested=%d genes, FDR<0.05=%d",
      ds_tag, ct, diag_row$n_cases, diag_row$n_controls, nrow(tab), n_sig
    ))
  }

  diag_df <- do.call(rbind, diag_list)
  de_df <- do.call(rbind, de_list)
  write_tsv_strict(diag_df, file.path(m2_dir, paste0(ds_tag, "_model_diagnostics.tsv")))
  write_tsv_strict(de_df, de_out_path)
  message(sprintf("[m2_composition_de:%s] Completed successfully.", ds_tag))
}

ds_arg <- parse_cli_dataset()
run_dataset_m2(ds_arg)
