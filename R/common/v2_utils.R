# Shared V2 R utilities: sources V1 io_schemas.R, edgeR_utils.R, genesets.R,
# and provides V2 path helpers, safe design checking, limma-voom DE, CAMERA panels,
# and covariate-adjusted standardized donor OLS modeling.
# NOTE: Never derive logFC standard errors via abs(logFC) / sqrt(F).

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
})

.get_v2_common_dir <- function() {
  repo_root <- Sys.getenv("REPO_ROOT", unset = "")
  if (nzchar(repo_root) && dir.exists(file.path(repo_root, "R", "common"))) {
    return(file.path(repo_root, "R", "common"))
  }
  cur <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (i in 0:4) {
    cand <- file.path(cur, "R", "common")
    if (dir.exists(cand) && file.exists(file.path(cand, "io_schemas.R"))) {
      return(cand)
    }
    parent <- dirname(cur)
    if (parent == cur) break
    cur <- parent
  }
  file.path(getwd(), "R", "common")
}

.v2_common_dir <- .get_v2_common_dir()
source(file.path(.v2_common_dir, "io_schemas.R"))
source(file.path(.v2_common_dir, "edgeR_utils.R"))
source(file.path(.v2_common_dir, "genesets.R"))

get_v2_intermediates_dir <- function(milestone = NULL) {
  base <- file.path(get_scratch_root(), "intermediates", "v2")
  if (is.null(milestone) || !nzchar(milestone)) return(base)
  file.path(base, milestone)
}

get_v2_resources_dir <- function() {
  file.path(get_v2_intermediates_dir("m0"), "resources")
}

get_gse137143_data_dir <- function() {
  file.path(get_scratch_root(), "data", "gse137143")
}

read_tsv_matrix <- function(path) {
  if (!file.exists(path)) stop("Matrix TSV file not found: ", path)
  if (grepl("\\.gz$", path)) {
    dt <- data.table::fread(
      cmd = paste("gzip -dc", shQuote(path)),
      sep = "\t",
      header = TRUE,
      data.table = FALSE,
      check.names = FALSE
    )
  } else {
    dt <- data.table::fread(
      path,
      sep = "\t",
      header = TRUE,
      data.table = FALSE,
      check.names = FALSE
    )
  }
  genes <- as.character(dt[[1L]])
  if (anyDuplicated(genes)) {
    stop("Duplicate gene identifiers detected in matrix: ", path)
  }
  mat <- as.matrix(dt[, -1L, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- genes
  mat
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

build_safe_design <- function(
    meta_df,
    group_col = "group",
    case_label,
    ctrl_label,
    covariates = character(0L),
    numeric_cols = character(0L)) {
  df <- droplevels(as.data.frame(meta_df))
  df[[group_col]] <- factor(as.character(df[[group_col]]), levels = c(ctrl_label, case_label))
  if (any(is.na(df[[group_col]]))) {
    stop("Unexpected group labels outside [", ctrl_label, ", ", case_label, "].")
  }

  kept_terms <- character(0L)
  notes <- character(0L)

  for (cov in covariates) {
    if (!cov %in% colnames(df)) {
      notes <- c(notes, paste0(cov, " dropped (missing column)"))
      next
    }
    vals <- df[[cov]]
    if (cov %in% numeric_cols || is.numeric(vals)) {
      num_vals <- suppressWarnings(as.numeric(vals))
      if (sum(is.finite(num_vals)) < nrow(df)) {
        notes <- c(notes, paste0(cov, " dropped (missing/non-finite values)"))
        next
      }
      sd_val <- stats::sd(num_vals)
      if (!is.finite(sd_val) || sd_val <= 1e-12) {
        notes <- c(notes, paste0(cov, " dropped (zero variance)"))
        next
      }
      df[[cov]] <- as.numeric(scale(num_vals))
      kept_terms <- c(kept_terms, cov)
    } else {
      if (any(is.na(vals) | !nzchar(trimws(as.character(vals))))) {
        notes <- c(notes, paste0(cov, " dropped (contains NA/blank levels)"))
        next
      }
      fac <- droplevels(factor(as.character(vals)))
      if (nlevels(fac) < 2L) {
        notes <- c(notes, paste0(cov, " dropped (<2 levels)"))
        next
      }
      ov <- describe_factor_overlap(
        transform(df, ..tmp_fac = fac, ..tmp_grp = df[[group_col]]),
        "..tmp_fac", "..tmp_grp", case_label, ctrl_label
      )
      if (ov$n_overlap_levels < 1L) {
        notes <- c(notes, paste0(cov, " dropped (zero case-control overlap across levels)"))
        next
      }
      if (ov$single_group_str != "none") {
        notes <- c(notes, paste0(cov, " single-group strata absorbed: ", ov$single_group_str))
      }
      df[[cov]] <- fac
      kept_terms <- c(kept_terms, cov)
    }
  }

  # Drop collinear covariates sequentially if rank-deficient
  make_formula_str <- function(terms) {
    if (length(terms) == 0L) paste("~ 0 +", group_col) else paste("~ 0 +", group_col, "+", paste(terms, collapse = " + "))
  }

  while (TRUE) {
    f_str <- make_formula_str(kept_terms)
    des <- stats::model.matrix(stats::as.formula(f_str), data = df)
    qr_des <- qr(des)
    if (qr_des$rank == ncol(des) && (nrow(des) - qr_des$rank) >= 1L) {
      break
    }
    if (length(kept_terms) == 0L) {
      stop("Even unadjusted group design is rank-deficient or has 0 residual df.")
    }
    dropped <- kept_terms[length(kept_terms)]
    kept_terms <- kept_terms[-length(kept_terms)]
    notes <- c(notes, paste0(dropped, " dropped (rank deficiency / insufficient df)"))
  }

  colnames(des) <- make.names(colnames(des))
  case_col <- paste0(group_col, make.names(case_label))
  ctrl_col <- paste0(group_col, make.names(ctrl_label))
  contrast_vec <- stats::setNames(rep(0, ncol(des)), colnames(des))
  contrast_vec[case_col] <- 1
  contrast_vec[ctrl_col] <- -1

  list(
    design = des,
    contrast_vec = contrast_vec,
    formula_str = make_formula_str(kept_terms),
    kept_covariates = kept_terms,
    data = df,
    notes = if (length(notes) > 0L) paste(notes, collapse = "; ") else "all planned terms retained"
  )
}

run_limma_voom_de <- function(
    counts_mat,
    design,
    group_vec,
    contrast_vec = NULL,
    coef_idx = NULL,
    min_count = 10,
    min_total_count = 15,
    keep_genes = NULL) {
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
  if (is.null(keep_genes)) {
    keep <- edgeR::filterByExpr(
      y,
      design = design,
      min.count = min_count,
      min.total.count = min_total_count
    )
    y <- y[keep, , keep.lib.sizes = FALSE]
  } else {
    genes_use <- intersect(keep_genes, rownames(y))
    y <- y[genes_use, , keep.lib.sizes = FALSE]
  }
  y <- edgeR::calcNormFactors(y, method = "TMM")

  v <- limma::voom(y, design, plot = FALSE)
  fit <- limma::lmFit(v, design)
  if (!is.null(contrast_vec)) {
    fit <- limma::contrasts.fit(fit, contrast_vec)
  } else {
    fit <- limma::contrasts.fit(fit, coef = coef_idx)
  }
  fit <- limma::eBayes(fit, robust = TRUE)
  tt <- limma::topTable(fit, number = Inf, sort.by = "none", confint = TRUE)

  de_tbl <- data.frame(
    gene_symbol = rownames(tt),
    logFC_voom = as.numeric(tt$logFC),
    ci_low_95_voom = as.numeric(tt$CI.L),
    ci_high_95_voom = as.numeric(tt$CI.R),
    AveExpr_voom = as.numeric(tt$AveExpr),
    t_voom = as.numeric(tt$t),
    PValue_voom = as.numeric(tt$P.Value),
    FDR_voom = as.numeric(tt$adj.P.Val),
    stringsAsFactors = FALSE
  )
  rownames(de_tbl) <- NULL

  list(
    de_table = de_tbl,
    voom_obj = v,
    dge_filtered = y,
    fit = fit,
    n_genes_tested = nrow(de_tbl)
  )
}

run_camera_panel <- function(
    counts_or_voom,
    design,
    contrast_vec,
    genesets_list,
    group_vec = NULL,
    common_universe = NULL,
    min_count = 10,
    min_total_count = 15) {
  if (inherits(counts_or_voom, "EList")) {
    v_obj <- counts_or_voom
    if (!is.null(common_universe)) {
      genes_avail <- intersect(common_universe, rownames(v_obj))
      v_obj <- v_obj[genes_avail, ]
    }
  } else {
    verify_raw_umi_matrix(counts_or_voom)
    if (is.null(group_vec)) {
      group_vec <- factor(rep("G", ncol(counts_or_voom)))
    }
    y <- edgeR::DGEList(counts = counts_or_voom, group = factor(group_vec))
    keep <- edgeR::filterByExpr(
      y,
      design = design,
      min.count = min_count,
      min.total.count = min_total_count
    )
    y_filt <- y[keep, , keep.lib.sizes = FALSE]
    y_filt <- edgeR::calcNormFactors(y_filt, method = "TMM")
    if (!is.null(common_universe)) {
      genes_avail <- intersect(common_universe, rownames(y_filt))
      y_filt <- y_filt[genes_avail, , keep.lib.sizes = TRUE]
    }
    v_obj <- limma::voom(y_filt, design, plot = FALSE)
  }

  pw_ids <- names(genesets_list)
  idx_list <- limma::ids2indices(genesets_list, identifiers = rownames(v_obj))
  idx_list <- idx_list[pw_ids]

  # Keep only sets with >= 1 gene in universe for camera(); fill missing sets with NA
  non_empty <- vapply(idx_list, length, integer(1L)) > 0L
  out <- data.frame(
    pathway_id = pw_ids,
    universe_size = as.integer(nrow(v_obj)),
    camera_ngenes = vapply(idx_list, length, integer(1L)),
    camera_emp_cor = NA_real_,
    camera_emp_direction = NA_character_,
    camera_emp_pval = NA_real_,
    camera_emp_fdr = NA_real_,
    camera_01_direction = NA_character_,
    camera_01_pval = NA_real_,
    camera_01_fdr = NA_real_,
    stringsAsFactors = FALSE
  )

  if (any(non_empty)) {
    sub_ids <- pw_ids[non_empty]
    sub_idx <- idx_list[sub_ids]

    cam_emp <- limma::camera(
      v_obj,
      index = sub_idx,
      design = design,
      contrast = contrast_vec,
      inter.gene.cor = NA,
      sort = FALSE
    )
    cam_01 <- limma::camera(
      v_obj,
      index = sub_idx,
      design = design,
      contrast = contrast_vec,
      inter.gene.cor = 0.01,
      sort = FALSE
    )

    m <- match(sub_ids, out$pathway_id)
    out$camera_ngenes[m] <- as.integer(cam_emp[sub_ids, "NGenes"])
    out$camera_emp_cor[m] <- as.numeric(cam_emp[sub_ids, "Correlation"])
    out$camera_emp_direction[m] <- as.character(cam_emp[sub_ids, "Direction"])
    out$camera_emp_pval[m] <- as.numeric(cam_emp[sub_ids, "PValue"])
    out$camera_emp_fdr[m] <- stats::p.adjust(out$camera_emp_pval[m], method = "BH")

    out$camera_01_direction[m] <- as.character(cam_01[sub_ids, "Direction"])
    out$camera_01_pval[m] <- as.numeric(cam_01[sub_ids, "PValue"])
    out$camera_01_fdr[m] <- stats::p.adjust(out$camera_01_pval[m], method = "BH")
  }

  out
}

fit_standardized_donor_lm <- function(
    df,
    score_col,
    group_col = "group",
    case_label,
    ctrl_label,
    covariates = character(0L),
    numeric_cols = character(0L)) {
  d <- as.data.frame(df)
  d <- d[!is.na(d[[score_col]]) & is.finite(as.numeric(d[[score_col]])), , drop = FALSE]
  d <- droplevels(d)
  d[[group_col]] <- factor(as.character(d[[group_col]]), levels = c(ctrl_label, case_label))
  d <- d[!is.na(d[[group_col]]), , drop = FALSE]
  d <- droplevels(d)

  vals <- as.numeric(d[[score_col]])
  n_cases <- sum(as.character(d[[group_col]]) == case_label)
  n_controls <- sum(as.character(d[[group_col]]) == ctrl_label)

  raw_diff_mean <- if (n_cases > 0L && n_controls > 0L) {
    mean(vals[as.character(d[[group_col]]) == case_label]) -
      mean(vals[as.character(d[[group_col]]) == ctrl_label])
  } else {
    NA_real_
  }

  wilcox_p <- if (n_cases >= 2L && n_controls >= 2L && stats::sd(vals) > 0) {
    suppressWarnings(
      stats::wilcox.test(
        vals[as.character(d[[group_col]]) == case_label],
        vals[as.character(d[[group_col]]) == ctrl_label],
        exact = FALSE
      )$p.value
    )
  } else {
    NA_real_
  }

  sd_y <- if (length(vals) >= 2L) stats::sd(vals) else NA_real_
  if (!is.finite(sd_y) || sd_y <= 1e-12 || n_cases < 2L || n_controls < 2L) {
    return(data.frame(
      n_cases = as.integer(n_cases),
      n_controls = as.integer(n_controls),
      design_formula = "NA",
      raw_diff_mean = raw_diff_mean,
      std_effect = 0.0,
      std_se = NA_real_,
      ci_low_95 = NA_real_,
      ci_high_95 = NA_real_,
      lm_t = NA_real_,
      lm_p = NA_real_,
      wilcox_p = wilcox_p,
      residual_df = 0L,
      covariate_notes = "invariant score or insufficient donors",
      stringsAsFactors = FALSE
    ))
  }

  # Standardize outcome across modeled donors (covariate-adjusted SD units)
  d$.y_z <- as.numeric((vals - mean(vals)) / sd_y)

  kept_terms <- character(0L)
  notes <- character(0L)
  for (cov in covariates) {
    if (!cov %in% colnames(d)) {
      notes <- c(notes, paste0(cov, " dropped (missing)"))
      next
    }
    cv <- d[[cov]]
    if (cov %in% numeric_cols || is.numeric(cv)) {
      nv <- suppressWarnings(as.numeric(cv))
      if (sum(is.finite(nv)) < nrow(d) || stats::sd(nv) <= 1e-12) {
        notes <- c(notes, paste0(cov, " dropped (missing or zero variance)"))
        next
      }
      d[[cov]] <- as.numeric(scale(nv))
      kept_terms <- c(kept_terms, cov)
    } else {
      if (any(is.na(cv) | !nzchar(trimws(as.character(cv))))) {
        notes <- c(notes, paste0(cov, " dropped (NA/blank)"))
        next
      }
      fac <- droplevels(factor(as.character(cv)))
      if (nlevels(fac) < 2L) {
        notes <- c(notes, paste0(cov, " dropped (<2 levels)"))
        next
      }
      d[[cov]] <- fac
      kept_terms <- c(kept_terms, cov)
    }
  }

  make_f <- function(terms) {
    if (length(terms) == 0L) paste(".y_z ~", group_col) else paste(".y_z ~", group_col, "+", paste(terms, collapse = " + "))
  }

  fit <- NULL
  f_str <- NULL
  case_coef <- paste0(group_col, case_label)
  while (TRUE) {
    f_str <- make_f(kept_terms)
    des <- stats::model.matrix(stats::as.formula(sub("^\\.y_z ", "", f_str)), data = d)
    if (qr(des)$rank == ncol(des) && (nrow(des) - qr(des)$rank) >= 1L) {
      fit <- stats::lm(stats::as.formula(f_str), data = d)
      if (case_coef %in% names(stats::coef(fit)) && is.finite(stats::coef(fit)[case_coef])) {
        break
      }
    }
    if (length(kept_terms) == 0L) {
      return(data.frame(
        n_cases = as.integer(n_cases),
        n_controls = as.integer(n_controls),
        design_formula = f_str,
        raw_diff_mean = raw_diff_mean,
        std_effect = NA_real_,
        std_se = NA_real_,
        ci_low_95 = NA_real_,
        ci_high_95 = NA_real_,
        lm_t = NA_real_,
        lm_p = NA_real_,
        wilcox_p = wilcox_p,
        residual_df = 0L,
        covariate_notes = "unidentifiable group contrast",
        stringsAsFactors = FALSE
      ))
    }
    dropped <- kept_terms[length(kept_terms)]
    kept_terms <- kept_terms[-length(kept_terms)]
    notes <- c(notes, paste0(dropped, " dropped (collinearity/df)"))
  }

  sm <- summary(fit)$coefficients
  ci <- suppressMessages(stats::confint(fit))
  data.frame(
    n_cases = as.integer(n_cases),
    n_controls = as.integer(n_controls),
    design_formula = sub("^\\.y_z ", "", f_str),
    raw_diff_mean = raw_diff_mean,
    std_effect = as.numeric(sm[case_coef, "Estimate"]),
    std_se = as.numeric(sm[case_coef, "Std. Error"]),
    ci_low_95 = as.numeric(ci[case_coef, 1L]),
    ci_high_95 = as.numeric(ci[case_coef, 2L]),
    lm_t = as.numeric(sm[case_coef, "t value"]),
    lm_p = as.numeric(sm[case_coef, "Pr(>|t|)"]),
    wilcox_p = wilcox_p,
    residual_df = as.integer(fit$df.residual),
    covariate_notes = if (length(notes) > 0L) paste(notes, collapse = "; ") else "all planned covariates retained",
    stringsAsFactors = FALSE
  )
}
