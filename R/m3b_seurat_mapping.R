#!/usr/bin/env Rscript
# M3B: Seurat v5 Cross-Cohort Reference Mapping & Automated Label Transfer
# - Unified single-layer Assay5 (JoinLayers) + fixed reference PCA (30 PCs) & UMAP (return.model = TRUE)
# - Strict zero query label leakage: query_eval_labels.tsv is loaded ONLY post-mapping
# - Bidirectional mapping (covid_ref_to_ms + ms_ref_to_covid) + held-out reference donor evaluation

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(SeuratObject)
  library(uwot)
  library(data.table)
})

source(file.path(Sys.getenv("REPO_ROOT", "/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"), "R", "common", "io_schemas.R"))

MAJOR_POPS <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono")
ALL_POPS <- c(MAJOR_POPS, "Other_PBMC")

read_mtx_gz_named <- function(mtx_gz_path, gene_names, cell_ids) {
  con <- gzfile(mtx_gz_path, open = "rt")
  on.exit(close(con), add = TRUE)
  mat <- Matrix::readMM(con)
  mat <- as(mat, "dgCMatrix")
  if (nrow(mat) != length(gene_names)) {
    stop(sprintf("Row mismatch in %s: %d vs %d genes", mtx_gz_path, nrow(mat), length(gene_names)))
  }
  if (ncol(mat) != length(cell_ids)) {
    stop(sprintf("Col mismatch in %s: %d vs %d cells", mtx_gz_path, ncol(mat), length(cell_ids)))
  }
  rownames(mat) <- gene_names
  colnames(mat) <- cell_ids
  mat
}

build_and_map_seurat_v5 <- function(ref_counts, ref_meta, query_counts, query_meta, seed = 20261202L) {
  set.seed(seed)
  # Ensure Assay5 and unified single-layer RNA
  options(Seurat.object.assay.version = "v5")

  ref_md <- as.data.frame(ref_meta)
  rownames(ref_md) <- ref_md$cell_id
  ref <- Seurat::CreateSeuratObject(counts = ref_counts, meta.data = ref_md, min.cells = 0, min.features = 0)
  ref <- SeuratObject::JoinLayers(ref)
  ref <- Seurat::NormalizeData(ref, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  ref <- Seurat::FindVariableFeatures(ref, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  ref <- Seurat::ScaleData(ref, features = SeuratObject::VariableFeatures(ref), verbose = FALSE)
  ref <- Seurat::RunPCA(ref, features = SeuratObject::VariableFeatures(ref), npcs = 30, verbose = FALSE)
  ref <- Seurat::RunUMAP(ref, dims = 1:30, reduction = "pca", return.model = TRUE, seed.use = seed, verbose = FALSE)

  if (is.null(SeuratObject::Misc(ref[["umap"]], "model"))) {
    stop("uwot UMAP model missing from reference object after RunUMAP(..., return.model = TRUE)")
  }

  # Query object has NO cell-type labels in query_meta
  q_md <- as.data.frame(query_meta)
  rownames(q_md) <- q_md$cell_id
  query <- Seurat::CreateSeuratObject(counts = query_counts, meta.data = q_md, min.cells = 0, min.features = 0)
  query <- SeuratObject::JoinLayers(query)
  query <- Seurat::NormalizeData(query, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)

  anchors <- Seurat::FindTransferAnchors(
    reference = ref,
    query = query,
    dims = 1:30,
    reference.reduction = "pca",
    normalization.method = "LogNormalize",
    verbose = FALSE
  )

  td <- Seurat::TransferData(
    anchorset = anchors,
    refdata = ref$canonical_cell_type,
    dims = 1:30,
    verbose = FALSE
  )

  query <- Seurat::MapQuery(
    anchorset = anchors,
    reference = ref,
    query = query,
    refdata = list(cell_type = "canonical_cell_type"),
    reference.reduction = "pca",
    reduction.model = "umap",
    verbose = FALSE
  )

  ref_umap <- as.data.frame(SeuratObject::Embeddings(ref, "umap"))
  colnames(ref_umap) <- c("umap_1", "umap_2")
  ref_umap$cell_id <- rownames(ref_umap)
  ref_umap$donor_id <- ref$donor_id
  ref_umap$group <- ref$group
  ref_umap$canonical_cell_type <- ref$canonical_cell_type

  q_umap <- as.data.frame(SeuratObject::Embeddings(query, "ref.umap"))
  colnames(q_umap) <- c("ref_umap_1", "ref_umap_2")

  pred_df <- data.frame(
    cell_id = colnames(query),
    donor_id = as.character(query$donor_id),
    group = as.character(query$group),
    cohort_subset = as.character(query$cohort_subset),
    predicted_raw = as.character(td$predicted.id),
    prediction_score_max = as.numeric(td$prediction.score.max),
    mapquery_predicted = as.character(query$predicted.cell_type),
    mapquery_score = as.numeric(query$predicted.cell_type.score),
    ref_umap_1 = as.numeric(q_umap$ref_umap_1),
    ref_umap_2 = as.numeric(q_umap$ref_umap_2),
    stringsAsFactors = FALSE
  )

  list(ref_umap = ref_umap, query_pred = pred_df, n_anchors = nrow(anchors@anchors))
}

compute_multiclass_stats <- function(true_vec, pred_raw, score_vec, thresh, query_subset_name) {
  n_q <- length(true_vec)
  accepted <- !is.na(score_vec) & (score_vec >= thresh)
  coverage <- if (n_q > 0L) mean(accepted) else NA_real_
  rejection <- if (n_q > 0L) 1.0 - coverage else NA_real_
  agr_raw <- if (n_q > 0L) mean(pred_raw == true_vec) else NA_real_
  agr_acc <- if (any(accepted)) mean(pred_raw[accepted] == true_vec[accepted]) else NA_real_

  pred_thr <- ifelse(accepted, pred_raw, "rejected_unassigned")
  if (query_subset_name == "unmatched_other_pbmc") {
    return(list(
      coverage_rate = coverage,
      rejection_rate = rejection,
      overall_agreement_raw = agr_raw,
      overall_agreement_accepted = agr_acc,
      balanced_accuracy = NA_real_,
      macro_f1 = NA_real_
    ))
  }

  recalls <- numeric(0)
  f1s <- numeric(0)
  for (ct in MAJOR_POPS) {
    has_true <- any(true_vec == ct)
    if (!has_true) next
    tp <- sum(true_vec == ct & pred_thr == ct)
    fn <- sum(true_vec == ct & pred_thr != ct)
    fp <- sum(true_vec != ct & pred_thr == ct)
    rec <- if ((tp + fn) > 0L) tp / (tp + fn) else NA_real_
    prec <- if ((tp + fp) > 0L) tp / (tp + fp) else NA_real_
    f1 <- if (!is.na(prec) && !is.na(rec) && (prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0.0
    recalls <- c(recalls, rec)
    f1s <- c(f1s, f1)
  }

  list(
    coverage_rate = coverage,
    rejection_rate = rejection,
    overall_agreement_raw = agr_raw,
    overall_agreement_accepted = agr_acc,
    balanced_accuracy = if (length(recalls) > 0L) mean(recalls, na.rm = TRUE) else NA_real_,
    macro_f1 = if (length(f1s) > 0L) mean(f1s, na.rm = TRUE) else NA_real_
  )
}

build_per_celltype_rows <- function(df_eval, direction_name, thresh = 0.50) {
  subsets <- list(
    matched_6pop = df_eval[df_eval$true_canonical_cell_type %in% MAJOR_POPS, , drop = FALSE],
    unmatched_other_pbmc = df_eval[df_eval$true_canonical_cell_type == "Other_PBMC", , drop = FALSE],
    all_qualifying = df_eval
  )
  out_list <- list()
  for (sub_name in names(subsets)) {
    sub_df <- subsets[[sub_name]]
    if (nrow(sub_df) == 0L) next
    accepted <- sub_df$prediction_score_max >= thresh
    pred_thr <- ifelse(accepted, sub_df$predicted_raw, "rejected_unassigned")
    cts <- if (sub_name == "matched_6pop") MAJOR_POPS else if (sub_name == "unmatched_other_pbmc") "Other_PBMC" else ALL_POPS
    for (ct in cts) {
      idx <- sub_df$true_canonical_cell_type == ct
      n_true <- sum(idx)
      if (n_true == 0L) next
      n_acc <- sum(idx & accepted)
      n_rej <- n_true - n_acc
      cov <- n_acc / n_true
      med_sc <- stats::median(sub_df$prediction_score_max[idx], na.rm = TRUE)
      if (ct == "Other_PBMC") {
        prec <- NA_real_
        rec <- NA_real_
        f1 <- NA_real_
      } else {
        tp <- sum(sub_df$true_canonical_cell_type == ct & pred_thr == ct)
        fn <- sum(sub_df$true_canonical_cell_type == ct & pred_thr != ct)
        fp <- sum(sub_df$true_canonical_cell_type != ct & pred_thr == ct)
        prec <- if ((tp + fp) > 0L) tp / (tp + fp) else NA_real_
        rec <- if ((tp + fn) > 0L) tp / (tp + fn) else NA_real_
        f1 <- if (!is.na(prec) && !is.na(rec) && (prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0.0
      }
      out_list[[length(out_list) + 1L]] <- data.frame(
        direction = direction_name,
        query_subset = sub_name,
        cell_type = ct,
        n_true = as.integer(n_true),
        n_accepted = as.integer(n_acc),
        n_rejected = as.integer(n_rej),
        precision = prec,
        recall = rec,
        f1 = f1,
        coverage_rate = cov,
        median_pred_score = med_sc,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out_list)
}

build_confusion_rows <- function(df_eval, direction_name, thresh = 0.50) {
  subsets <- list(
    matched_6pop = df_eval[df_eval$true_canonical_cell_type %in% MAJOR_POPS, , drop = FALSE],
    unmatched_other_pbmc = df_eval[df_eval$true_canonical_cell_type == "Other_PBMC", , drop = FALSE],
    all_qualifying = df_eval
  )
  out_list <- list()
  for (sub_name in names(subsets)) {
    sub_df <- subsets[[sub_name]]
    if (nrow(sub_df) == 0L) next
    true_levels <- if (sub_name == "matched_6pop") MAJOR_POPS else if (sub_name == "unmatched_other_pbmc") "Other_PBMC" else ALL_POPS

    for (thr_mode in c("raw", "score_ge_0.50")) {
      if (thr_mode == "raw") {
        pred_vec <- sub_df$predicted_raw
        pred_levels <- MAJOR_POPS
      } else {
        pred_vec <- ifelse(sub_df$prediction_score_max >= thresh, sub_df$predicted_raw, "rejected_unassigned")
        pred_levels <- c(MAJOR_POPS, "rejected_unassigned")
      }
      for (t_ct in true_levels) {
        t_mask <- sub_df$true_canonical_cell_type == t_ct
        denom <- sum(t_mask)
        if (denom == 0L) next
        for (p_ct in pred_levels) {
          n_c <- sum(t_mask & pred_vec == p_ct)
          out_list[[length(out_list) + 1L]] <- data.frame(
            direction = direction_name,
            query_subset = sub_name,
            threshold_applied = thr_mode,
            true_cell_type = t_ct,
            predicted_cell_type = p_ct,
            n_cells = as.integer(n_c),
            row_prop = n_c / denom,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  do.call(rbind, out_list)
}

build_donor_perf_and_conf_tests <- function(df_eval, direction_name, case_groups, ctrl_groups, cohort_subsets_map, thresh = 0.50) {
  # Donor-level performance evaluated on matched_6pop cells (where agreement_accepted is defined)
  m6 <- df_eval[df_eval$true_canonical_cell_type %in% MAJOR_POPS, , drop = FALSE]
  donors <- sort(unique(m6$donor_id))
  d_rows <- list()
  for (d in donors) {
    sub <- m6[m6$donor_id == d, , drop = FALSE]
    sub_all <- df_eval[df_eval$donor_id == d, , drop = FALSE]
    acc <- sub$prediction_score_max >= thresh
    agr_acc <- if (any(acc)) mean(sub$predicted_raw[acc] == sub$true_canonical_cell_type[acc]) else NA_real_
    d_rows[[length(d_rows) + 1L]] <- data.frame(
      direction = direction_name,
      cohort_subset = sub$cohort_subset[1],
      donor_id = d,
      group = sub$group[1],
      n_cells = as.integer(nrow(sub)),
      coverage_rate = mean(acc),
      agreement_accepted = agr_acc,
      median_pred_score = stats::median(sub$prediction_score_max, na.rm = TRUE),
      iqr_pred_score = stats::IQR(sub$prediction_score_max, na.rm = TRUE),
      n_cells_all = as.integer(nrow(sub_all)),
      coverage_rate_all = mean(sub_all$prediction_score_max >= thresh),
      median_pred_score_all = stats::median(sub_all$prediction_score_max, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
  donor_full <- do.call(rbind, d_rows)

  # Disease vs control donor-level tests stratified cleanly by cohort_subset
  test_rows <- list()
  for (cs_name in names(cohort_subsets_map)) {
    allowed_groups <- cohort_subsets_map[[cs_name]]
    sub_d <- donor_full[donor_full$group %in% allowed_groups, , drop = FALSE]
    cases <- sub_d[sub_d$group %in% case_groups, , drop = FALSE]
    ctrls <- sub_d[sub_d$group %in% ctrl_groups, , drop = FALSE]
    metrics_to_test <- c(
      "median_pred_score",
      "coverage_rate",
      "agreement_accepted",
      "median_pred_score_all",
      "coverage_rate_all"
    )
    cs_rows <- list()
    for (m_col in metrics_to_test) {
      x <- cases[[m_col]]
      y <- ctrls[[m_col]]
      x <- x[!is.na(x)]
      y <- y[!is.na(y)]
      pval <- if (length(x) >= 2L && length(y) >= 2L) stats::wilcox.test(x, y, exact = FALSE)$p.value else NA_real_
      cs_rows[[length(cs_rows) + 1L]] <- data.frame(
        direction = direction_name,
        cohort_subset = cs_name,
        metric = m_col,
        n_cases = as.integer(length(x)),
        n_controls = as.integer(length(y)),
        median_case = if (length(x) > 0L) stats::median(x) else NA_real_,
        median_ctrl = if (length(y) > 0L) stats::median(y) else NA_real_,
        wilcox_p = pval,
        stringsAsFactors = FALSE
      )
    }
    cs_df <- do.call(rbind, cs_rows)
    cs_df$wilcox_fdr <- stats::p.adjust(cs_df$wilcox_p, method = "BH")
    test_rows[[length(test_rows) + 1L]] <- cs_df
  }
  conf_tests <- do.call(rbind, test_rows)

  donor_out <- donor_full[, c(
    "direction", "cohort_subset", "donor_id", "group", "n_cells",
    "coverage_rate", "agreement_accepted", "median_pred_score", "iqr_pred_score"
  ), drop = FALSE]

  list(donor_perf = donor_out, conf_tests = conf_tests)
}

run_heldout_ref_eval <- function(ref_counts, ref_meta, direction_name, n_holdout_donors, seed = 20261202L) {
  set.seed(seed)
  donors <- sort(unique(ref_meta$donor_id))
  heldout_donors <- sort(sample(donors, size = n_holdout_donors, replace = FALSE))
  train_donors <- setdiff(donors, heldout_donors)

  train_idx <- ref_meta$donor_id %in% train_donors
  hold_idx <- ref_meta$donor_id %in% heldout_donors

  train_meta <- ref_meta[train_idx, , drop = FALSE]
  hold_meta_full <- ref_meta[hold_idx, , drop = FALSE]
  # Blind query metadata for held-out donors
  hold_meta_blind <- data.frame(
    cell_id = hold_meta_full$cell_id,
    donor_id = hold_meta_full$donor_id,
    group = hold_meta_full$group,
    cohort_subset = "heldout_ref",
    stringsAsFactors = FALSE
  )

  train_counts <- ref_counts[, train_meta$cell_id, drop = FALSE]
  hold_counts <- ref_counts[, hold_meta_blind$cell_id, drop = FALSE]

  res <- build_and_map_seurat_v5(train_counts, train_meta, hold_counts, hold_meta_blind, seed = seed)
  pred <- merge(
    res$query_pred,
    hold_meta_full[, c("cell_id", "canonical_cell_type")],
    by = "cell_id",
    all.x = TRUE,
    sort = FALSE
  )
  colnames(pred)[colnames(pred) == "canonical_cell_type"] <- "true_canonical_cell_type"

  rows <- list()
  for (thr in c(0.50, 0.60)) {
    st <- compute_multiclass_stats(
      pred$true_canonical_cell_type,
      pred$predicted_raw,
      pred$prediction_score_max,
      thresh = thr,
      query_subset_name = "matched_6pop"
    )
    rows[[length(rows) + 1L]] <- data.frame(
      direction = direction_name,
      n_train_ref_donors = as.integer(length(train_donors)),
      n_heldout_ref_donors = as.integer(length(heldout_donors)),
      n_heldout_cells = as.integer(nrow(pred)),
      rejection_threshold = thr,
      coverage_rate = st$coverage_rate,
      overall_agreement_accepted = st$overall_agreement_accepted,
      balanced_accuracy = st$balanced_accuracy,
      median_pred_score = stats::median(pred$prediction_score_max, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

main <- function() {
  repo_root <- get_repo_root()
  scratch_root <- get_scratch_root()
  m3b_dir <- file.path(scratch_root, "intermediates", "m3b")
  res_dir <- file.path(repo_root, "results")

  shared_genes <- readLines(file.path(m3b_dir, "shared_hgnc_genes.tsv"), warn = FALSE)
  shared_genes <- shared_genes[nzchar(shared_genes)]
  message(sprintf("[m3b] Loaded %d shared HGNC genes", length(shared_genes)))

  # ===========================================================================
  # Direction 1: covid_ref_to_ms (COVID CTRL reference -> MS all qualifying query)
  # ===========================================================================
  message("[m3b] Running Direction 1: covid_ref_to_ms ...")
  cov_ref_meta <- read_tsv_strict(file.path(m3b_dir, "covid_ctrl_ref_metadata.tsv"))
  cov_ref_counts <- read_mtx_gz_named(
    file.path(m3b_dir, "covid_ctrl_ref_counts.mtx.gz"),
    shared_genes,
    cov_ref_meta$cell_id
  )

  ms_q_meta <- read_tsv_strict(file.path(m3b_dir, "ms_query_metadata.tsv"))
  ms_q_counts <- read_mtx_gz_named(
    file.path(m3b_dir, "ms_query_counts.mtx.gz"),
    shared_genes,
    ms_q_meta$cell_id
  )

  map1 <- build_and_map_seurat_v5(cov_ref_counts, cov_ref_meta, ms_q_counts, ms_q_meta, seed = 20261202L)
  message(sprintf("[m3b] covid_ref_to_ms mapping done (anchors=%d). Merging eval labels post-mapping...", map1$n_anchors))

  # Load query evaluation labels ONLY post-mapping
  ms_eval_labels <- read_tsv_strict(file.path(m3b_dir, "ms_query_eval_labels.tsv"))
  eval1 <- merge(
    map1$query_pred,
    ms_eval_labels[, c("cell_id", "true_canonical_cell_type", "author_cell_type")],
    by = "cell_id",
    all.x = TRUE,
    sort = FALSE
  )
  eval1$predicted_ge_0.50 <- ifelse(eval1$prediction_score_max >= 0.50, eval1$predicted_raw, "rejected_unassigned")

  data.table::fwrite(map1$ref_umap, file.path(m3b_dir, "covid_ref_to_ms_ref_umap.tsv.gz"), sep = "\t", quote = FALSE, na = "NA", compress = "gzip")
  data.table::fwrite(eval1, file.path(m3b_dir, "covid_ref_to_ms_query_projected.tsv.gz"), sep = "\t", quote = FALSE, na = "NA", compress = "gzip")

  # Metrics stratified by cohort_subset AND query_subset at 0.50 and 0.60
  ms_cohort_filters <- list(
    "MS2_vs_HI2" = c("MS2", "HI2"),
    "MS1_vs_HI1" = c("MS1", "HI1"),
    "MS1+MS2_vs_HI1+HI2" = c("MS1", "MS2", "HI1", "HI2")
  )
  m_rows <- list()
  for (cs_name in names(ms_cohort_filters)) {
    sub_cs <- eval1[eval1$group %in% ms_cohort_filters[[cs_name]], , drop = FALSE]
    q_subsets <- list(
      matched_6pop = sub_cs[sub_cs$true_canonical_cell_type %in% MAJOR_POPS, , drop = FALSE],
      unmatched_other_pbmc = sub_cs[sub_cs$true_canonical_cell_type == "Other_PBMC", , drop = FALSE],
      all_qualifying = sub_cs
    )
    for (qs_name in names(q_subsets)) {
      sub_q <- q_subsets[[qs_name]]
      for (thr in c(0.50, 0.60)) {
        st <- compute_multiclass_stats(
          sub_q$true_canonical_cell_type,
          sub_q$predicted_raw,
          sub_q$prediction_score_max,
          thresh = thr,
          query_subset_name = qs_name
        )
        m_rows[[length(m_rows) + 1L]] <- data.frame(
          direction = "covid_ref_to_ms",
          ref_dataset = "COVID19_EMTAB10026_CTRL",
          query_dataset = "MS_GSE144744",
          cohort_subset = cs_name,
          query_subset = qs_name,
          n_ref_cells = as.integer(ncol(cov_ref_counts)),
          n_query_cells = as.integer(nrow(sub_q)),
          n_shared_genes = as.integer(length(shared_genes)),
          rejection_threshold = thr,
          coverage_rate = st$coverage_rate,
          rejection_rate = st$rejection_rate,
          overall_agreement_raw = st$overall_agreement_raw,
          overall_agreement_accepted = st$overall_agreement_accepted,
          balanced_accuracy = st$balanced_accuracy,
          macro_f1 = st$macro_f1,
          status = "completed",
          stringsAsFactors = FALSE
        )
      }
    }
  }

  per_ct_1 <- build_per_celltype_rows(eval1, "covid_ref_to_ms", thresh = 0.50)
  conf_1 <- build_confusion_rows(eval1, "covid_ref_to_ms", thresh = 0.50)
  dp_1 <- build_donor_perf_and_conf_tests(
    eval1,
    direction_name = "covid_ref_to_ms",
    case_groups = c("MS1", "MS2"),
    ctrl_groups = c("HI1", "HI2"),
    cohort_subsets_map = ms_cohort_filters,
    thresh = 0.50
  )

  # Held-out COVID CTRL donors (5 of 23 donors ~22%)
  message("[m3b] Running held-out reference evaluation for covid_ref_to_ms (5 of 23 CTRL donors)...")
  held_1 <- run_heldout_ref_eval(cov_ref_counts, cov_ref_meta, "covid_ref_to_ms", n_holdout_donors = 5L, seed = 20261202L)
  rm(cov_ref_counts, ms_q_counts); gc(verbose = FALSE)

  # ===========================================================================
  # Direction 2: ms_ref_to_covid (MS HI2 reference -> COVID qualifying query)
  # ===========================================================================
  message("[m3b] Running Direction 2: ms_ref_to_covid ...")
  ms_ref_meta <- read_tsv_strict(file.path(m3b_dir, "ms_hi2_ref_metadata.tsv"))
  ms_ref_counts <- read_mtx_gz_named(
    file.path(m3b_dir, "ms_hi2_ref_counts.mtx.gz"),
    shared_genes,
    ms_ref_meta$cell_id
  )

  cov_q_meta <- read_tsv_strict(file.path(m3b_dir, "covid_query_metadata.tsv"))
  cov_q_counts <- read_mtx_gz_named(
    file.path(m3b_dir, "covid_query_counts.mtx.gz"),
    shared_genes,
    cov_q_meta$cell_id
  )

  map2 <- build_and_map_seurat_v5(ms_ref_counts, ms_ref_meta, cov_q_counts, cov_q_meta, seed = 20261203L)
  message(sprintf("[m3b] ms_ref_to_covid mapping done (anchors=%d). Merging eval labels post-mapping...", map2$n_anchors))

  cov_eval_labels <- read_tsv_strict(file.path(m3b_dir, "covid_query_eval_labels.tsv"))
  eval2 <- merge(
    map2$query_pred,
    cov_eval_labels[, c("cell_id", "true_canonical_cell_type", "author_cell_type")],
    by = "cell_id",
    all.x = TRUE,
    sort = FALSE
  )
  eval2$predicted_ge_0.50 <- ifelse(eval2$prediction_score_max >= 0.50, eval2$predicted_raw, "rejected_unassigned")

  data.table::fwrite(map2$ref_umap, file.path(m3b_dir, "ms_ref_to_covid_ref_umap.tsv.gz"), sep = "\t", quote = FALSE, na = "NA", compress = "gzip")
  data.table::fwrite(eval2, file.path(m3b_dir, "ms_ref_to_covid_query_projected.tsv.gz"), sep = "\t", quote = FALSE, na = "NA", compress = "gzip")

  cov_cohort_filters <- list("COVID_vs_CTRL" = c("COVID", "CTRL"))
  q_subsets2 <- list(
    matched_6pop = eval2[eval2$true_canonical_cell_type %in% MAJOR_POPS, , drop = FALSE],
    unmatched_other_pbmc = eval2[eval2$true_canonical_cell_type == "Other_PBMC", , drop = FALSE],
    all_qualifying = eval2
  )
  for (qs_name in names(q_subsets2)) {
    sub_q <- q_subsets2[[qs_name]]
    for (thr in c(0.50, 0.60)) {
      st <- compute_multiclass_stats(
        sub_q$true_canonical_cell_type,
        sub_q$predicted_raw,
        sub_q$prediction_score_max,
        thresh = thr,
        query_subset_name = qs_name
      )
      m_rows[[length(m_rows) + 1L]] <- data.frame(
        direction = "ms_ref_to_covid",
        ref_dataset = "MS_GSE144744_HI2",
        query_dataset = "COVID19_EMTAB10026",
        cohort_subset = "COVID_vs_CTRL",
        query_subset = qs_name,
        n_ref_cells = as.integer(ncol(ms_ref_counts)),
        n_query_cells = as.integer(nrow(sub_q)),
        n_shared_genes = as.integer(length(shared_genes)),
        rejection_threshold = thr,
        coverage_rate = st$coverage_rate,
        rejection_rate = st$rejection_rate,
        overall_agreement_raw = st$overall_agreement_raw,
        overall_agreement_accepted = st$overall_agreement_accepted,
        balanced_accuracy = st$balanced_accuracy,
        macro_f1 = st$macro_f1,
        status = "completed",
        stringsAsFactors = FALSE
      )
    }
  }

  per_ct_2 <- build_per_celltype_rows(eval2, "ms_ref_to_covid", thresh = 0.50)
  conf_2 <- build_confusion_rows(eval2, "ms_ref_to_covid", thresh = 0.50)
  dp_2 <- build_donor_perf_and_conf_tests(
    eval2,
    direction_name = "ms_ref_to_covid",
    case_groups = c("COVID"),
    ctrl_groups = c("CTRL"),
    cohort_subsets_map = cov_cohort_filters,
    thresh = 0.50
  )

  # Held-out MS HI2 donors (2 of 11 HI2 donors ~18%)
  message("[m3b] Running held-out reference evaluation for ms_ref_to_covid (2 of 11 HI2 donors)...")
  held_2 <- run_heldout_ref_eval(ms_ref_counts, ms_ref_meta, "ms_ref_to_covid", n_holdout_donors = 2L, seed = 20261203L)

  # ===========================================================================
  # Write all 6 M3B output TSVs
  # ===========================================================================
  write_tsv_strict(do.call(rbind, m_rows), file.path(res_dir, "m3b_mapping_metrics.tsv"))
  write_tsv_strict(rbind(per_ct_1, per_ct_2), file.path(res_dir, "m3b_per_celltype_metrics.tsv"))
  write_tsv_strict(rbind(conf_1, conf_2), file.path(res_dir, "m3b_confusion.tsv"))
  write_tsv_strict(rbind(dp_1$donor_perf, dp_2$donor_perf), file.path(res_dir, "m3b_donor_performance.tsv"))
  write_tsv_strict(rbind(dp_1$conf_tests, dp_2$conf_tests), file.path(res_dir, "m3b_confidence_disease_vs_ctrl.tsv"))
  write_tsv_strict(rbind(held_1, held_2), file.path(res_dir, "m3b_heldout_ref_eval.tsv"))

  message("[m3b] Successfully wrote all 6 results/m3b_*.tsv files.")
}

main()
