#!/usr/bin/env Rscript
# V2-M4: GSVA 2.0.0 Pathway-Level Characterization across:
#   1. E-MTAB-10026 (COVID-19): Whole-PBMC + 6 canonical lineages (primary: COVID vs CTRL)
#   2. GSE144744 (MS scRNA-seq): Whole-PBMC + 6 canonical lineages + 19 eligible fine subclusters
#      across primary (MS2 vs HI2) and secondary (MS1+MS2 vs HI1+HI2)
#   3. GSE137143 (MS sorted bulk RNA-seq): CD4_T, CD8_T, CD14_Mono (primary: RR vs HC)
#
# Strictly normalizes each matrix independently from verified raw integer counts via
# edgeR::DGEList -> filterByExpr(group=group) -> calcNormFactors("TMM") -> cpm(log=TRUE, prior.count=1).
# Never pools counts or compares raw GSVA scores across platforms.
# Follows V2_PROTOCOL.md §5 and SPEC.md §4.5.

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(GSVA)
  library(BiocParallel)
  library(singscore)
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
source(file.path(script_dir, "common", "v2_utils.R"))

CANONICAL_6_POPS <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono")
MIN_CELLS_THRESHOLD <- 30L
MIN_DONORS_PER_GROUP <- 5L
GSVA_MIN_SIZE <- 10L
GSVA_MAX_SIZE <- 500L

PRIORITIZED_AXIS_MAP <- c(
  HALLMARK_INTERFERON_ALPHA_RESPONSE = "Type_I_IFN",
  REACTOME_INTERFERON_ALPHA_BETA_SIGNALING = "Type_I_IFN",
  HALLMARK_INTERFERON_GAMMA_RESPONSE = "Type_II_IFN",
  REACTOME_INTERFERON_GAMMA_SIGNALING = "Type_II_IFN",
  REACTOME_INTERFERON_SIGNALING = "Type_I_II_IFN",
  HALLMARK_INFLAMMATORY_RESPONSE = "Inflammatory_Response",
  REACTOME_SIGNALING_BY_INTERLEUKINS = "Inflammatory_Cytokines",
  REACTOME_TOLL_LIKE_RECEPTOR_CASCADES = "Innate_TLR",
  REACTOME_NEUTROPHIL_DEGRANULATION = "Innate_Myeloid",
  HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNF_NFkB",
  REACTOME_TNFR1_INDUCED_NF_KAPPA_B_SIGNALING_PATHWAY = "TNF_NFkB",
  REACTOME_TNFR2_NON_CANONICAL_NF_KB_PATHWAY = "TNF_NFkB",
  HALLMARK_IL6_JAK_STAT3_SIGNALING = "IL6_JAK_STAT3",
  HALLMARK_IL2_STAT5_SIGNALING = "IL2_STAT5",
  REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION = "Antigen_Presentation",
  REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION = "Antigen_Presentation",
  REACTOME_ANTIGEN_PROCESSING_UB_ATP_INDEPENDENT_PROTEASOMAL_DEGRADATION = "Antigen_Presentation",
  REACTOME_ANTIGEN_PROCESSING_UBIQUITINATION_PROTEASOME_DEGRADATION = "Antigen_Presentation",
  HALLMARK_COMPLEMENT = "Complement",
  REACTOME_COMPLEMENT_CASCADE = "Complement",
  REACTOME_ADAPTIVE_IMMUNE_SYSTEM = "Adaptive_Immunity",
  REACTOME_TCR_SIGNALING = "Adaptive_Immunity",
  REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR = "Adaptive_Immunity",
  REACTOME_COSTIMULATION_BY_THE_CD28_FAMILY = "Adaptive_Immunity",
  REACTOME_PD_1_SIGNALING = "Adaptive_Immunity",
  REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL = "Immune_Regulatory",
  HALLMARK_ALLOGRAFT_REJECTION = "Cytotoxicity_Allograft",
  HALLMARK_APOPTOSIS = "Apoptosis",
  HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Immune_Metabolism",
  HALLMARK_GLYCOLYSIS = "Immune_Metabolism",
  HALLMARK_FATTY_ACID_METABOLISM = "Immune_Metabolism",
  HALLMARK_MTORC1_SIGNALING = "Immune_Metabolism",
  HALLMARK_MYC_TARGETS_V1 = "Proliferation_MYC",
  HALLMARK_MYC_TARGETS_V2 = "Proliferation_MYC",
  HALLMARK_E2F_TARGETS = "Cell_Cycle",
  HALLMARK_G2M_CHECKPOINT = "Cell_Cycle",
  HALLMARK_HYPOXIA = "Hypoxia_Stress",
  HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY = "Oxidative_Stress",
  REACTOME_NEDDYLATION = "Neddylation"
)

CORE_EXPORT_PATHWAYS <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "REACTOME_INTERFERON_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_COMPLEMENT",
  "REACTOME_COMPLEMENT_CASCADE",
  "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
  "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
  "REACTOME_TCR_SIGNALING",
  "REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR",
  "REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL",
  "HALLMARK_ALLOGRAFT_REJECTION",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_E2F_TARGETS",
  "REACTOME_NEUTROPHIL_DEGRANULATION",
  "REACTOME_NEDDYLATION"
)

build_v2_pathway_panel <- function(repo_root) {
  fg_bundle <- get_fgsea_immune_pathways()
  m4_path <- file.path(repo_root, "results", "m4_cross_disease_pathways.tsv")
  if (file.exists(m4_path)) {
    pw_70 <- as.character(read_tsv_strict(m4_path)$pathway_id)
  } else {
    lens <- lengths(fg_bundle$pathways)
    pw_70 <- names(fg_bundle$pathways)[lens >= 15L & lens <= 500L]
  }
  stopifnot(length(pw_70) == 70L, all(pw_70 %in% names(fg_bundle$pathways)))

  reactome_all <- get_reactome_list()
  if (!"REACTOME_NEDDYLATION" %in% names(reactome_all)) {
    stop("REACTOME_NEDDYLATION missing from msigdbr Reactome collection.")
  }

  pw_list <- c(
    fg_bundle$pathways[pw_70],
    list(REACTOME_NEDDYLATION = reactome_all[["REACTOME_NEDDYLATION"]])
  )
  meta_70 <- fg_bundle$meta[match(pw_70, fg_bundle$meta$pathway_id), c("pathway_id", "collection"), drop = FALSE]
  meta_ned <- data.frame(
    pathway_id = "REACTOME_NEDDYLATION",
    collection = "C2:CP:REACTOME_NEDDYLATION",
    stringsAsFactors = FALSE
  )
  meta_df <- rbind(meta_70, meta_ned)
  rownames(meta_df) <- NULL
  meta_df$msigdb_version <- fg_bundle$msigdb_version
  meta_df$prioritized_axis <- ifelse(
    meta_df$pathway_id %in% names(PRIORITIZED_AXIS_MAP),
    unname(PRIORITIZED_AXIS_MAP[meta_df$pathway_id]),
    "Other_Hallmark_or_Immune_Reactome"
  )

  list(
    pathways = pw_list,
    meta = meta_df,
    msigdb_version = fg_bundle$msigdb_version
  )
}

normalize_tmm_logcpm <- function(counts_mat, group_vec) {
  verify_raw_umi_matrix(counts_mat)
  y <- edgeR::DGEList(counts = counts_mat, group = factor(group_vec))
  keep <- edgeR::filterByExpr(
    y,
    group = y$samples$group,
    min.count = 10,
    min.total.count = 15
  )
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  edgeR::cpm(y, log = TRUE, prior.count = 1)
}

build_context_covariates <- function(dataset, cohort_scope, meta_df) {
  if (dataset == "COVID19_EMTAB10026") {
    list(
      case_label = "COVID",
      ctrl_label = "CTRL",
      group_col = "group",
      covariates = c("sex", "age_mid", "site"),
      numeric_cols = c("age_mid")
    )
  } else if (dataset == "MS_GSE144744" && cohort_scope == "primary") {
    # Female-only MS2 vs HI2: sex strictly excluded
    cov_vec <- c("age_sampling", "exp_name")
    # Fallback check: if exp_name has 0 overlapping levels across groups, use V_10X
    des_try <- build_safe_design(
      meta_df = meta_df,
      group_col = "group_bin",
      case_label = "MS2",
      ctrl_label = "HI2",
      covariates = cov_vec,
      numeric_cols = c("age_sampling")
    )
    if (!"exp_name" %in% des_try$kept_covariates || (nrow(des_try$design) - qr(des_try$design)$rank) < 2L) {
      cov_vec <- c("age_sampling", "V_10X")
    }
    list(
      case_label = "MS2",
      ctrl_label = "HI2",
      group_col = "group_bin",
      covariates = cov_vec,
      numeric_cols = c("age_sampling")
    )
  } else if (dataset == "MS_GSE144744" && cohort_scope == "secondary") {
    cov_vec <- c("sex", "age_sampling", "exp_name")
    des_try <- build_safe_design(
      meta_df = meta_df,
      group_col = "group_bin",
      case_label = "RRMS_Comb",
      ctrl_label = "HI_Comb",
      covariates = cov_vec,
      numeric_cols = c("age_sampling")
    )
    if (!"exp_name" %in% des_try$kept_covariates || (nrow(des_try$design) - qr(des_try$design)$rank) < 2L) {
      cov_vec <- c("sex", "age_sampling", "V_10X")
    }
    list(
      case_label = "RRMS_Comb",
      ctrl_label = "HI_Comb",
      group_col = "group_bin",
      covariates = cov_vec,
      numeric_cols = c("age_sampling")
    )
  } else if (dataset == "MS_GSE137143") {
    list(
      case_label = "RR",
      ctrl_label = "HC",
      group_col = "group",
      covariates = c("gender"),
      numeric_cols = character(0L)
    )
  } else {
    stop("Unsupported dataset/cohort_scope: ", dataset, " / ", cohort_scope)
  }
}

run_gsva_context <- function(ctx, pw_bundle, m4_inter_dir) {
  dataset <- ctx$dataset
  cohort_scope <- ctx$cohort_scope
  cell_type <- ctx$cell_type
  counts_mat <- ctx$counts_mat
  meta_df <- as.data.frame(ctx$meta_df)

  stopifnot(identical(meta_df$donor_id, colnames(counts_mat)))
  cov_cfg <- build_context_covariates(dataset, cohort_scope, meta_df)
  group_vec <- as.character(meta_df[[cov_cfg$group_col]])
  n_cases <- sum(group_vec == cov_cfg$case_label)
  n_controls <- sum(group_vec == cov_cfg$ctrl_label)
  if (n_cases < MIN_DONORS_PER_GROUP || n_controls < MIN_DONORS_PER_GROUP) {
    stop("Insufficient donors in context ", dataset, " / ", cohort_scope, " / ", cell_type)
  }

  logcpm_mat <- normalize_tmm_logcpm(counts_mat, group_vec)
  avail_genes <- rownames(logcpm_mat)

  # Save per-context pathway coverage
  pw_ids <- names(pw_bundle$pathways)
  n_genes_used <- vapply(pw_ids, function(pw) {
    length(intersect(pw_bundle$pathways[[pw]], avail_genes))
  }, integer(1L))
  names(n_genes_used) <- pw_ids

  param <- GSVA::gsvaParam(
    exprData = logcpm_mat,
    geneSets = pw_bundle$pathways,
    minSize = GSVA_MIN_SIZE,
    maxSize = GSVA_MAX_SIZE,
    kcdf = "Gaussian",
    maxDiff = TRUE
  )
  gsva_mat <- GSVA::gsva(param, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  gsva_mat <- as.matrix(gsva_mat)
  gsva_mat <- gsva_mat[, meta_df$donor_id, drop = FALSE]

  # Export full donor score matrix to scratch intermediates
  mat_fname <- sprintf("gsva_scores_%s_%s_%s.tsv", dataset, cohort_scope, cell_type)
  mat_path <- file.path(m4_inter_dir, mat_fname)
  mat_df <- data.frame(pathway_id = rownames(gsva_mat), gsva_mat, check.names = FALSE, stringsAsFactors = FALSE)
  data.table::fwrite(mat_df, file = mat_path, sep = "\t", quote = FALSE, na = "NA")
  system2("gzip", args = c("-f", mat_path))

  # Fit standardized donor LM + Wilcoxon per pathway
  eff_rows <- vector("list", length(pw_ids))
  for (i in seq_along(pw_ids)) {
    pw <- pw_ids[i]
    ng <- as.integer(n_genes_used[pw])
    if (!pw %in% rownames(gsva_mat) || ng < GSVA_MIN_SIZE) {
      flag_str <- if (ng < GSVA_MIN_SIZE) "NOT_TESTED_BELOW_MINSIZE" else "NOT_TESTED_ABOVE_MAXSIZE"
      eff_rows[[i]] <- data.frame(
        dataset = dataset,
        cohort_scope = cohort_scope,
        cell_type = cell_type,
        pathway_id = pw,
        n_cases = as.integer(n_cases),
        n_controls = as.integer(n_controls),
        n_genes_used = ng,
        design_formula = flag_str,
        raw_diff_mean = NA_real_,
        std_effect = NA_real_,
        std_se = NA_real_,
        ci_low_95 = NA_real_,
        ci_high_95 = NA_real_,
        lm_t = NA_real_,
        lm_p = NA_real_,
        lm_fdr = NA_real_,
        wilcox_p = NA_real_,
        wilcox_fdr = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      d_fit <- meta_df
      d_fit$gsva_score <- as.numeric(gsva_mat[pw, d_fit$donor_id])
      lm_res <- fit_standardized_donor_lm(
        df = d_fit,
        score_col = "gsva_score",
        group_col = cov_cfg$group_col,
        case_label = cov_cfg$case_label,
        ctrl_label = cov_cfg$ctrl_label,
        covariates = cov_cfg$covariates,
        numeric_cols = cov_cfg$numeric_cols
      )
      eff_rows[[i]] <- data.frame(
        dataset = dataset,
        cohort_scope = cohort_scope,
        cell_type = cell_type,
        pathway_id = pw,
        n_cases = as.integer(lm_res$n_cases),
        n_controls = as.integer(lm_res$n_controls),
        n_genes_used = ng,
        design_formula = lm_res$design_formula,
        raw_diff_mean = lm_res$raw_diff_mean,
        std_effect = lm_res$std_effect,
        std_se = lm_res$std_se,
        ci_low_95 = lm_res$ci_low_95,
        ci_high_95 = lm_res$ci_high_95,
        lm_t = lm_res$lm_t,
        lm_p = lm_res$lm_p,
        lm_fdr = NA_real_,
        wilcox_p = lm_res$wilcox_p,
        wilcox_fdr = NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  eff_df <- do.call(rbind, eff_rows)
  eff_df$lm_fdr <- stats::p.adjust(eff_df$lm_p, method = "BH")
  eff_df$wilcox_fdr <- stats::p.adjust(eff_df$wilcox_p, method = "BH")

  message(sprintf(
    "[v2_m4] %-18s | %-9s | %-18s: %2d vs %2d | genes=%5d | tested=%2d/%2d | lm_FDR05=%2d | wilcox_FDR05=%2d",
    dataset, cohort_scope, cell_type, n_cases, n_controls, nrow(logcpm_mat),
    sum(is.finite(eff_df$lm_p)), length(pw_ids),
    sum(eff_df$lm_fdr < 0.05, na.rm = TRUE),
    sum(eff_df$wilcox_fdr < 0.05, na.rm = TRUE)
  ))

  list(
    effects = eff_df,
    gsva_mat = gsva_mat,
    meta_df = meta_df,
    group_col = cov_cfg$group_col,
    n_genes_used = n_genes_used,
    mat_gz = paste0(mat_path, ".gz")
  )
}

assemble_contexts <- function(scratch_root, results_dir) {
  m1_dir <- file.path(scratch_root, "intermediates", "m1")
  m2_dir <- file.path(scratch_root, "intermediates", "m2")
  m2_v2_dir <- file.path(scratch_root, "intermediates", "v2", "m2")
  m1_v2_dir <- file.path(scratch_root, "intermediates", "v2", "m1")

  contexts <- list()

  # --- 1. COVID-19 Whole-PBMC ---
  cov_pb_mat <- read_tsv_matrix(file.path(m1_dir, "covid_whole_pbmc_counts.tsv.gz"))
  storage.mode(cov_pb_mat) <- "integer"
  cov_donors <- read_tsv_strict(file.path(m1_dir, "covid_whole_pbmc_donors.tsv"))
  cov_donors$donor_id <- as.character(cov_donors$donor_id)
  cov_donors$age_mid <- as.numeric(cov_donors$age_mid)
  cov_donors <- cov_donors[order(cov_donors$donor_id), , drop = FALSE]
  cov_pb_mat <- cov_pb_mat[, cov_donors$donor_id, drop = FALSE]
  contexts[[length(contexts) + 1L]] <- list(
    dataset = "COVID19_EMTAB10026",
    cohort_scope = "primary",
    cell_type = "Whole_PBMC",
    counts_mat = cov_pb_mat,
    meta_df = cov_donors
  )

  # --- 2. COVID-19 6 canonical lineages ---
  cov_ct_mat <- read_tsv_matrix(file.path(m2_dir, "covid_celltype_pseudobulk.tsv.gz"))
  storage.mode(cov_ct_mat) <- "integer"
  cov_ct_cols <- read_tsv_strict(file.path(m2_dir, "covid_celltype_pb_cols.tsv"))
  cov_ct_cols$n_cells <- as.integer(cov_ct_cols$n_cells)
  for (ct in CANONICAL_6_POPS) {
    sub_c <- cov_ct_cols[cov_ct_cols$cell_type == ct & cov_ct_cols$n_cells >= MIN_CELLS_THRESHOLD, , drop = FALSE]
    sub_c <- sub_c[order(sub_c$donor_id), , drop = FALSE]
    n_c <- sum(sub_c$group == "COVID")
    n_h <- sum(sub_c$group == "CTRL")
    if (n_c < MIN_DONORS_PER_GROUP || n_h < MIN_DONORS_PER_GROUP) next
    mat_ct <- cov_ct_mat[, sub_c$col_id, drop = FALSE]
    colnames(mat_ct) <- sub_c$donor_id
    meta_ct <- merge(
      sub_c[, c("donor_id", "n_cells"), drop = FALSE],
      cov_donors,
      by = "donor_id",
      all.x = TRUE,
      sort = FALSE
    )
    meta_ct <- meta_ct[match(colnames(mat_ct), meta_ct$donor_id), , drop = FALSE]
    contexts[[length(contexts) + 1L]] <- list(
      dataset = "COVID19_EMTAB10026",
      cohort_scope = "primary",
      cell_type = ct,
      counts_mat = mat_ct,
      meta_df = meta_ct
    )
  }
  rm(cov_ct_mat)
  gc(verbose = FALSE)

  # --- 3. MS GSE144744 Whole-PBMC (primary & secondary) ---
  ms_pb_mat <- read_tsv_matrix(file.path(m1_dir, "ms_whole_pbmc_counts.tsv.gz"))
  storage.mode(ms_pb_mat) <- "integer"
  ms_donors <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  ms_donors$donor_id <- as.character(ms_donors$donor_id)
  ms_donors$age_sampling <- as.numeric(ms_donors$age_sampling)
  ms_donors$group_bin <- ifelse(ms_donors$group %in% c("MS1", "MS2"), "MS2", "HI2")

  for (scope in c("primary", "secondary")) {
    valid_g <- if (scope == "primary") c("MS2", "HI2") else c("MS1", "MS2", "HI1", "HI2")
    d_sub <- ms_donors[ms_donors$group %in% valid_g, , drop = FALSE]
    d_sub$group_bin <- if (scope == "primary") d_sub$group else ifelse(d_sub$group %in% c("MS1", "MS2"), "RRMS_Comb", "HI_Comb")
    d_sub <- d_sub[order(d_sub$donor_id), , drop = FALSE]
    mat_sub <- ms_pb_mat[, d_sub$donor_id, drop = FALSE]
    contexts[[length(contexts) + 1L]] <- list(
      dataset = "MS_GSE144744",
      cohort_scope = scope,
      cell_type = "Whole_PBMC",
      counts_mat = mat_sub,
      meta_df = d_sub
    )
  }
  rm(ms_pb_mat)

  # --- 4. MS GSE144744 6 canonical lineages (primary & secondary) ---
  ms_ct_mat <- read_tsv_matrix(file.path(m2_dir, "ms_celltype_pseudobulk.tsv.gz"))
  storage.mode(ms_ct_mat) <- "integer"
  ms_ct_cols <- read_tsv_strict(file.path(m2_dir, "ms_celltype_pb_cols.tsv"))
  ms_ct_cols$n_cells <- as.integer(ms_ct_cols$n_cells)
  for (scope in c("primary", "secondary")) {
    valid_g <- if (scope == "primary") c("MS2", "HI2") else c("MS1", "MS2", "HI1", "HI2")
    case_grp <- if (scope == "primary") "MS2" else c("MS1", "MS2")
    ctrl_grp <- if (scope == "primary") "HI2" else c("HI1", "HI2")
    for (ct in CANONICAL_6_POPS) {
      sub_c <- ms_ct_cols[
        ms_ct_cols$cell_type == ct &
          ms_ct_cols$group %in% valid_g &
          ms_ct_cols$n_cells >= MIN_CELLS_THRESHOLD,
        ,
        drop = FALSE
      ]
      sub_c <- sub_c[order(sub_c$donor_id), , drop = FALSE]
      if (sum(sub_c$group %in% case_grp) < MIN_DONORS_PER_GROUP || sum(sub_c$group %in% ctrl_grp) < MIN_DONORS_PER_GROUP) {
        next
      }
      mat_ct <- ms_ct_mat[, sub_c$col_id, drop = FALSE]
      colnames(mat_ct) <- sub_c$donor_id
      meta_ct <- merge(
        sub_c[, c("donor_id", "n_cells"), drop = FALSE],
        ms_donors,
        by = "donor_id",
        all.x = TRUE,
        sort = FALSE
      )
      meta_ct <- meta_ct[match(colnames(mat_ct), meta_ct$donor_id), , drop = FALSE]
      meta_ct$group_bin <- if (scope == "primary") meta_ct$group else ifelse(meta_ct$group %in% c("MS1", "MS2"), "RRMS_Comb", "HI_Comb")
      contexts[[length(contexts) + 1L]] <- list(
        dataset = "MS_GSE144744",
        cohort_scope = scope,
        cell_type = ct,
        counts_mat = mat_ct,
        meta_df = meta_ct
      )
    }
  }
  rm(ms_ct_mat)
  gc(verbose = FALSE)

  # --- 5. MS GSE144744 19 eligible fine-grained subclusters (primary & secondary) ---
  elig_fine <- read_tsv_strict(file.path(results_dir, "v2_m2_ms_subcluster_eligibility.tsv"))
  elig_fine$is_eligible <- tolower(as.character(elig_fine$is_eligible)) %in% c("true", "t", "1")
  ms_fine_mat <- read_tsv_matrix(file.path(m2_v2_dir, "ms_subcluster_pseudobulk.tsv.gz"))
  storage.mode(ms_fine_mat) <- "integer"
  ms_fine_cols <- read_tsv_strict(file.path(m2_v2_dir, "ms_subcluster_pb_cols.tsv"))
  ms_fine_cols$n_cells <- as.integer(ms_fine_cols$n_cells)

  for (scope in c("primary", "secondary")) {
    valid_g <- if (scope == "primary") c("MS2", "HI2") else c("MS1", "MS2", "HI1", "HI2")
    meta_scope <- read_tsv_strict(file.path(m2_v2_dir, sprintf("ms_subcluster_%s_donor_meta.tsv", scope)))
    meta_scope$donor_id <- as.character(meta_scope$donor_id)
    meta_scope$age_sampling <- as.numeric(meta_scope$age_sampling)
    clusters_use <- elig_fine$cluster_name[elig_fine$cohort_scope == scope & elig_fine$is_eligible]
    for (cl in clusters_use) {
      sub_c <- ms_fine_cols[
        ms_fine_cols$cluster_name == cl &
          ms_fine_cols$group %in% valid_g &
          ms_fine_cols$n_cells >= MIN_CELLS_THRESHOLD,
        ,
        drop = FALSE
      ]
      sub_c <- sub_c[order(sub_c$donor_id), , drop = FALSE]
      mat_cl <- ms_fine_mat[, sub_c$col_id, drop = FALSE]
      colnames(mat_cl) <- sub_c$donor_id
      meta_cl <- merge(
        sub_c[, c("donor_id", "n_cells"), drop = FALSE],
        meta_scope,
        by = "donor_id",
        all.x = TRUE,
        sort = FALSE
      )
      meta_cl <- meta_cl[match(colnames(mat_cl), meta_cl$donor_id), , drop = FALSE]
      meta_cl$group_bin <- if (scope == "primary") meta_cl$group else ifelse(meta_cl$group %in% c("MS1", "MS2"), "RRMS_Comb", "HI_Comb")
      contexts[[length(contexts) + 1L]] <- list(
        dataset = "MS_GSE144744",
        cohort_scope = scope,
        cell_type = cl,
        counts_mat = mat_cl,
        meta_df = meta_cl
      )
    }
  }
  rm(ms_fine_mat)
  gc(verbose = FALSE)

  # --- 6. GSE137143 Sorted-Cell Bulk RNA-seq (CD4_T, CD8_T, CD14_Mono) ---
  gse_cfgs <- list(
    list(short = "CD4_T", tag = "cd4"),
    list(short = "CD8_T", tag = "cd8"),
    list(short = "CD14_Mono", tag = "cd14")
  )
  for (cfg in gse_cfgs) {
    c_mat <- read_tsv_matrix(file.path(m1_v2_dir, sprintf("gse137143_%s_ncbi_counts.tsv.gz", cfg$tag)))
    storage.mode(c_mat) <- "integer"
    m_df <- read_tsv_strict(file.path(m1_v2_dir, sprintf("gse137143_%s_metadata.tsv", cfg$tag)))
    m_df$donor_id <- as.character(m_df$donor_id)
    m_df$gsm_id <- as.character(m_df$gsm_id)
    stopifnot(identical(m_df$gsm_id, colnames(c_mat)))
    stopifnot(length(unique(m_df$donor_id)) == nrow(m_df))
    if (!"gender" %in% colnames(m_df) && "sex" %in% colnames(m_df)) {
      m_df$gender <- m_df$sex
    }
    colnames(c_mat) <- m_df$donor_id
    ord <- order(m_df$donor_id)
    m_df <- m_df[ord, , drop = FALSE]
    c_mat <- c_mat[, m_df$donor_id, drop = FALSE]
    contexts[[length(contexts) + 1L]] <- list(
      dataset = "MS_GSE137143",
      cohort_scope = "primary",
      cell_type = cfg$short,
      counts_mat = c_mat,
      meta_df = m_df
    )
  }

  contexts
}

build_cross_cohort_concordance <- function(effects_df) {
  calc_pair <- function(pair_name, ds_a, scope_a, ct_a, ds_b, scope_b, ct_b, indep_status) {
    sub_a <- effects_df[
      effects_df$dataset == ds_a & effects_df$cohort_scope == scope_a &
        effects_df$cell_type == ct_a & is.finite(effects_df$std_effect),
      ,
      drop = FALSE
    ]
    sub_b <- effects_df[
      effects_df$dataset == ds_b & effects_df$cohort_scope == scope_b &
        effects_df$cell_type == ct_b & is.finite(effects_df$std_effect),
      ,
      drop = FALSE
    ]
    sh <- intersect(sub_a$pathway_id, sub_b$pathway_id)
    if (length(sh) < 10L) return(NULL)
    a <- sub_a[match(sh, sub_a$pathway_id), , drop = FALSE]
    b <- sub_b[match(sh, sub_b$pathway_id), , drop = FALSE]
    rho <- stats::cor(a$std_effect, b$std_effect, method = "spearman", use = "complete.obs")
    same_dir <- (a$std_effect > 0 & b$std_effect > 0) | (a$std_effect < 0 & b$std_effect < 0)
    both_sig <- (!is.na(a$lm_fdr) & a$lm_fdr < 0.05) & (!is.na(b$lm_fdr) & b$lm_fdr < 0.05)
    data.frame(
      comparison_pair = pair_name,
      cell_type_a = ct_a,
      cell_type_b = ct_b,
      n_pathways = as.integer(length(sh)),
      spearman_std_effect = as.numeric(rho),
      directional_agreement_rate = mean(same_dir),
      n_concordant_fdr05 = as.integer(sum(both_sig & same_dir)),
      n_discordant_fdr05 = as.integer(sum(both_sig & !same_dir)),
      independence_status = indep_status,
      stringsAsFactors = FALSE
    )
  }

  rows <- list()

  # 1. Independent cohort: MS GSE144744 (primary) vs MS GSE137143
  ms_bulk_pairs <- list(
    c("CD4_T", "CD4_T"),
    c("CD8_T", "CD8_T"),
    c("Classical_Mono", "CD14_Mono"),
    c("Whole_PBMC", "CD4_T"),
    c("Whole_PBMC", "CD8_T"),
    c("Whole_PBMC", "CD14_Mono"),
    c("T02", "CD4_T"),
    c("T06", "CD4_T"),
    c("T07", "CD4_T"),
    c("T09", "CD4_T"),
    c("T01", "CD8_T"),
    c("T03", "CD8_T"),
    c("T04", "CD8_T"),
    c("T05", "CD8_T"),
    c("T08", "CD8_T"),
    c("M01", "CD14_Mono"),
    c("M02", "CD14_Mono"),
    c("M04", "CD14_Mono"),
    c("M06", "CD14_Mono")
  )
  for (pr in ms_bulk_pairs) {
    rows[[length(rows) + 1L]] <- calc_pair(
      "MS_GSE144744_primary_vs_MS_GSE137143",
      "MS_GSE144744", "primary", pr[1L],
      "MS_GSE137143", "primary", pr[2L],
      "independent_cohort"
    )
  }

  # 2. Independent cohort: MS GSE144744 (secondary) vs MS GSE137143
  for (pr in list(c("CD4_T", "CD4_T"), c("CD8_T", "CD8_T"), c("Classical_Mono", "CD14_Mono"))) {
    rows[[length(rows) + 1L]] <- calc_pair(
      "MS_GSE144744_secondary_vs_MS_GSE137143",
      "MS_GSE144744", "secondary", pr[1L],
      "MS_GSE137143", "primary", pr[2L],
      "independent_cohort"
    )
  }

  # 3. Independent cohort: COVID19_EMTAB10026 vs MS_GSE144744 (primary)
  for (ct in c("Whole_PBMC", CANONICAL_6_POPS)) {
    rows[[length(rows) + 1L]] <- calc_pair(
      "COVID19_EMTAB10026_vs_MS_GSE144744_primary",
      "COVID19_EMTAB10026", "primary", ct,
      "MS_GSE144744", "primary", ct,
      "independent_cohort"
    )
  }

  # 4. Independent cohort: COVID19_EMTAB10026 vs MS_GSE137143
  for (pr in list(c("CD4_T", "CD4_T"), c("CD8_T", "CD8_T"), c("Classical_Mono", "CD14_Mono"))) {
    rows[[length(rows) + 1L]] <- calc_pair(
      "COVID19_EMTAB10026_vs_MS_GSE137143",
      "COVID19_EMTAB10026", "primary", pr[1L],
      "MS_GSE137143", "primary", pr[2L],
      "independent_cohort"
    )
  }

  # 5. Same-cohort complementary: MS_GSE144744 primary vs secondary (overlapping MS2/HI2 donors)
  for (ct in c("Whole_PBMC", CANONICAL_6_POPS)) {
    rows[[length(rows) + 1L]] <- calc_pair(
      "MS_GSE144744_primary_vs_secondary",
      "MS_GSE144744", "primary", ct,
      "MS_GSE144744", "secondary", ct,
      "same_cohort_complementary"
    )
  }

  # 6. Same-cohort complementary: Whole-PBMC vs lineages within COVID and MS primary
  for (ct in CANONICAL_6_POPS) {
    rows[[length(rows) + 1L]] <- calc_pair(
      "COVID19_EMTAB10026_Whole_PBMC_vs_lineage",
      "COVID19_EMTAB10026", "primary", "Whole_PBMC",
      "COVID19_EMTAB10026", "primary", ct,
      "same_cohort_complementary"
    )
    rows[[length(rows) + 1L]] <- calc_pair(
      "MS_GSE144744_primary_Whole_PBMC_vs_lineage",
      "MS_GSE144744", "primary", "Whole_PBMC",
      "MS_GSE144744", "primary", ct,
      "same_cohort_complementary"
    )
  }

  # 7. Same-cohort complementary: GSE137143 paired sorted compartments (overlapping UCSF donors)
  for (pr in list(c("CD4_T", "CD8_T"), c("CD4_T", "CD14_Mono"), c("CD8_T", "CD14_Mono"))) {
    rows[[length(rows) + 1L]] <- calc_pair(
      "MS_GSE137143_cross_compartment",
      "MS_GSE137143", "primary", pr[1L],
      "MS_GSE137143", "primary", pr[2L],
      "same_cohort_complementary"
    )
  }

  rows <- rows[!vapply(rows, is.null, logical(1L))]
  do.call(rbind, rows)
}

build_multimethod_comparison <- function(effects_df, repo_root, results_dir) {
  # Load V1 & V2 complementary pathway/signature tables
  m6_cam <- read_tsv_strict(file.path(results_dir, "m6_camera_whole_pbmc.tsv"))
  m6_sig <- read_tsv_strict(file.path(results_dir, "m6_signature_adjusted_models.tsv"))
  m2_fg_cov <- read_tsv_strict(file.path(results_dir, "m2_celltype_fgsea_covid.tsv"))
  m2_fg_ms <- read_tsv_strict(file.path(results_dir, "m2_celltype_fgsea_ms_primary.tsv"))
  v2_m1_pw <- read_tsv_strict(file.path(results_dir, "v2_m1_gse137143_pathway_fgsea_camera.tsv"))
  v2_m2_pw <- read_tsv_strict(file.path(results_dir, "v2_m2_ms_subcluster_pathway_fgsea_camera.tsv"))
  v2_m2_sig <- read_tsv_strict(file.path(results_dir, "v2_m2_ms_subcluster_signatures.tsv"))

  # Pathway -> singscore & UCell signature mappings
  pw_to_sing <- c(
    HALLMARK_INTERFERON_ALPHA_RESPONSE = "IFN_alpha",
    HALLMARK_INTERFERON_GAMMA_RESPONSE = "IFN_gamma",
    HALLMARK_INFLAMMATORY_RESPONSE = "Inflammatory",
    HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNF_NFkB",
    HALLMARK_IL6_JAK_STAT3_SIGNALING = "IL6_JAK_STAT3",
    REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION = "Antigen_Presentation",
    REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION = "Antigen_Presentation",
    HALLMARK_COMPLEMENT = "Complement",
    REACTOME_TCR_SIGNALING = "T_Cell_Activation",
    REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR = "B_Cell_Signaling"
  )
  pw_to_ucell <- c(
    HALLMARK_INTERFERON_ALPHA_RESPONSE = "Type_I_IFN",
    HALLMARK_INTERFERON_GAMMA_RESPONSE = "Type_II_IFN",
    HALLMARK_INFLAMMATORY_RESPONSE = "Inflammatory",
    REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION = "Antigen_Presentation",
    REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION = "Antigen_Presentation"
  )

  classify_agreement <- function(g_eff, g_fdr, f_nes, f_fdr, c_dir, c_fdr, s_est, s_fdr, u_est, u_fdr) {
    dirs <- numeric(0L)
    sigs <- logical(0L)
    if (is.finite(g_eff)) {
      dirs <- c(dirs, sign(g_eff))
      sigs <- c(sigs, !is.na(g_fdr) && g_fdr < 0.05)
    }
    if (is.finite(f_nes)) {
      dirs <- c(dirs, sign(f_nes))
      sigs <- c(sigs, !is.na(f_fdr) && f_fdr < 0.05)
    }
    if (!is.na(c_dir) && nzchar(c_dir)) {
      dirs <- c(dirs, ifelse(c_dir == "Up", 1, -1))
      sigs <- c(sigs, !is.na(c_fdr) && c_fdr < 0.05)
    }
    if (is.finite(s_est)) {
      dirs <- c(dirs, sign(s_est))
      sigs <- c(sigs, !is.na(s_fdr) && s_fdr < 0.05)
    }
    if (is.finite(u_est)) {
      dirs <- c(dirs, sign(u_est))
      sigs <- c(sigs, !is.na(u_fdr) && u_fdr < 0.05)
    }

    nz_dirs <- dirs[dirs != 0]
    n_sig <- sum(sigs)
    if (n_sig == 0L) return("all_ns")
    sig_dirs <- dirs[sigs]
    sig_dirs <- sig_dirs[sig_dirs != 0]
    if (length(unique(sig_dirs)) > 1L) return("discordant_significant")
    if (n_sig >= 2L && length(unique(nz_dirs)) <= 1L) return("concordant_fdr05_multi_method")
    if (n_sig >= 2L) return("concordant_sig_mixed_ns_direction")
    if (!is.na(f_fdr) && f_fdr < 0.05 && (is.na(g_fdr) || g_fdr >= 0.05) && (is.na(c_fdr) || c_fdr >= 0.05)) {
      return("fgsea_only_method_dependent")
    }
    if (!is.na(g_fdr) && g_fdr < 0.05 && (is.na(f_fdr) || f_fdr >= 0.05)) {
      return("gsva_only_or_donor_level")
    }
    "single_method_significant"
  }

  indep_note <- "same_cohort_complementary: methods evaluated on identical donors/counts within cohort (not independent replication)"

  rows <- list()
  # Unique (dataset, cohort_scope, cell_type) present in effects_df
  ctxs <- unique(effects_df[, c("dataset", "cohort_scope", "cell_type"), drop = FALSE])
  for (i in seq_len(nrow(ctxs))) {
    ds <- ctxs$dataset[i]
    sc <- ctxs$cohort_scope[i]
    ct <- ctxs$cell_type[i]
    sub_e <- effects_df[effects_df$dataset == ds & effects_df$cohort_scope == sc & effects_df$cell_type == ct, , drop = FALSE]

    for (j in seq_len(nrow(sub_e))) {
      pw <- sub_e$pathway_id[j]
      g_eff <- sub_e$std_effect[j]
      g_fdr <- sub_e$lm_fdr[j]

      f_nes <- NA_real_
      f_fdr <- NA_real_
      c_dir <- NA_character_
      c_fdr <- NA_real_
      s_est <- NA_real_
      s_fdr <- NA_real_
      u_est <- NA_real_
      u_fdr <- NA_real_

      if (ct == "Whole_PBMC" && sc == "primary" && ds %in% c("COVID19_EMTAB10026", "MS_GSE144744")) {
        cm <- m6_cam[m6_cam$dataset == ds & m6_cam$pathway_id == pw, , drop = FALSE]
        if (nrow(cm) == 1L) {
          f_nes <- as.numeric(cm$fgsea_NES[1L])
          f_fdr <- as.numeric(cm$fgsea_padj[1L])
          c_dir <- as.character(cm$camera_emp_direction[1L])
          c_fdr <- as.numeric(cm$camera_emp_fdr[1L])
        }
        if (pw %in% names(pw_to_sing)) {
          ss <- m6_sig[
            m6_sig$dataset == ds & m6_sig$assay == "singscore" &
              m6_sig$cell_type == "Whole_PBMC" & m6_sig$model_type == "primary_adjusted" &
              m6_sig$signature_name == unname(pw_to_sing[pw]),
            ,
            drop = FALSE
          ]
          if (nrow(ss) == 1L) {
            s_est <- as.numeric(ss$lm_est[1L])
            s_fdr <- as.numeric(ss$lm_fdr[1L])
          }
        }
        if (pw %in% names(pw_to_ucell)) {
          uc <- m6_sig[
            m6_sig$dataset == ds & m6_sig$assay == "UCell" &
              m6_sig$cell_type == "All_PBMC" & m6_sig$model_type == "primary_adjusted" &
              m6_sig$signature_name == unname(pw_to_ucell[pw]),
            ,
            drop = FALSE
          ]
          if (nrow(uc) == 1L) {
            u_est <- as.numeric(uc$lm_est[1L])
            u_fdr <- as.numeric(uc$lm_fdr[1L])
          }
        }
      } else if (ct %in% CANONICAL_6_POPS && sc == "primary" && ds %in% c("COVID19_EMTAB10026", "MS_GSE144744")) {
        fg_src <- if (ds == "COVID19_EMTAB10026") m2_fg_cov else m2_fg_ms
        fg_r <- fg_src[fg_src$cell_type == ct & fg_src$pathway_id == pw, , drop = FALSE]
        if (nrow(fg_r) == 1L) {
          f_nes <- as.numeric(fg_r$NES[1L])
          f_fdr <- as.numeric(fg_r$padj[1L])
        }
        if (pw %in% names(pw_to_ucell)) {
          uc <- m6_sig[
            m6_sig$dataset == ds & m6_sig$assay == "UCell" &
              m6_sig$cell_type == ct & m6_sig$model_type == "primary_adjusted" &
              m6_sig$signature_name == unname(pw_to_ucell[pw]),
            ,
            drop = FALSE
          ]
          if (nrow(uc) == 1L) {
            u_est <- as.numeric(uc$lm_est[1L])
            u_fdr <- as.numeric(uc$lm_fdr[1L])
          }
        }
      } else if (ds == "MS_GSE137143") {
        pw_r <- v2_m1_pw[v2_m1_pw$cell_type == ct & v2_m1_pw$pathway_id == pw, , drop = FALSE]
        if (nrow(pw_r) == 1L) {
          f_nes <- as.numeric(pw_r$fgsea_NES[1L])
          f_fdr <- as.numeric(pw_r$fgsea_padj[1L])
          c_dir <- as.character(pw_r$camera_emp_direction[1L])
          c_fdr <- as.numeric(pw_r$camera_emp_fdr[1L])
        }
      } else if (ds == "MS_GSE144744" && !(ct %in% c("Whole_PBMC", CANONICAL_6_POPS))) {
        # Fine-grained MS subclusters
        pw_r <- v2_m2_pw[
          v2_m2_pw$cohort_scope == sc & v2_m2_pw$cluster_name == ct & v2_m2_pw$pathway_id == pw,
          ,
          drop = FALSE
        ]
        if (nrow(pw_r) == 1L) {
          f_nes <- as.numeric(pw_r$fgsea_NES[1L])
          f_fdr <- as.numeric(pw_r$fgsea_padj[1L])
          c_dir <- as.character(pw_r$camera_emp_direction[1L])
          c_fdr <- as.numeric(pw_r$camera_emp_fdr[1L])
        }
        if (pw %in% names(pw_to_sing)) {
          ss <- v2_m2_sig[
            v2_m2_sig$cohort_scope == sc & v2_m2_sig$assay == "singscore" &
              v2_m2_sig$cluster_name == ct & v2_m2_sig$signature_name == unname(pw_to_sing[pw]),
            ,
            drop = FALSE
          ]
          if (nrow(ss) == 1L) {
            s_est <- as.numeric(ss$lm_est[1L])
            s_fdr <- as.numeric(ss$lm_fdr[1L])
          }
        }
        if (pw %in% names(pw_to_ucell)) {
          uc <- v2_m2_sig[
            v2_m2_sig$cohort_scope == sc & v2_m2_sig$assay == "UCell" &
              v2_m2_sig$cluster_name == ct & v2_m2_sig$signature_name == unname(pw_to_ucell[pw]),
            ,
            drop = FALSE
          ]
          if (nrow(uc) == 1L) {
            u_est <- as.numeric(uc$lm_est[1L])
            u_fdr <- as.numeric(uc$lm_fdr[1L])
          }
        }
      }

      ag_cls <- classify_agreement(g_eff, g_fdr, f_nes, f_fdr, c_dir, c_fdr, s_est, s_fdr, u_est, u_fdr)
      rows[[length(rows) + 1L]] <- data.frame(
        dataset = ds,
        cohort_scope = sc,
        cell_type = ct,
        pathway_or_axis = pw,
        gsva_std_effect = g_eff,
        gsva_fdr = g_fdr,
        fgsea_nes = f_nes,
        fgsea_padj = f_fdr,
        camera_emp_dir = c_dir,
        camera_emp_fdr = c_fdr,
        singscore_adj_est = s_est,
        singscore_adj_fdr = s_fdr,
        ucell_adj_est = u_est,
        ucell_adj_fdr = u_fdr,
        agreement_class = ag_cls,
        independence_note = indep_note,
        stringsAsFactors = FALSE
      )
    }

    # Also include custom singscore/UCell axes not mapped 1:1 to a single MSigDB pathway (Cytotoxicity, Immune_Regulatory)
    if (ds %in% c("COVID19_EMTAB10026", "MS_GSE144744")) {
      extra_axes <- if (ct == "Whole_PBMC" && sc == "primary") c("Cytotoxicity", "Immune_Regulatory")
      else if (ct %in% CANONICAL_6_POPS && sc == "primary") c("Cytotoxicity", "Immune_Regulatory")
      else if (!(ct %in% c("Whole_PBMC", CANONICAL_6_POPS))) c("Cytotoxicity", "Immune_Regulatory")
      else character(0L)

      for (ax in extra_axes) {
        s_est <- NA_real_; s_fdr <- NA_real_
        u_est <- NA_real_; u_fdr <- NA_real_
        if (ct == "Whole_PBMC" && sc == "primary") {
          if (ax == "Cytotoxicity") {
            ss <- m6_sig[m6_sig$dataset == ds & m6_sig$assay == "singscore" & m6_sig$cell_type == "Whole_PBMC" & m6_sig$model_type == "primary_adjusted" & m6_sig$signature_name == "Cytotoxicity", , drop = FALSE]
            if (nrow(ss) == 1L) { s_est <- as.numeric(ss$lm_est[1L]); s_fdr <- as.numeric(ss$lm_fdr[1L]) }
          }
          uc <- m6_sig[m6_sig$dataset == ds & m6_sig$assay == "UCell" & m6_sig$cell_type == "All_PBMC" & m6_sig$model_type == "primary_adjusted" & m6_sig$signature_name == ax, , drop = FALSE]
          if (nrow(uc) == 1L) { u_est <- as.numeric(uc$lm_est[1L]); u_fdr <- as.numeric(uc$lm_fdr[1L]) }
        } else if (ct %in% CANONICAL_6_POPS && sc == "primary") {
          uc <- m6_sig[m6_sig$dataset == ds & m6_sig$assay == "UCell" & m6_sig$cell_type == ct & m6_sig$model_type == "primary_adjusted" & m6_sig$signature_name == ax, , drop = FALSE]
          if (nrow(uc) == 1L) { u_est <- as.numeric(uc$lm_est[1L]); u_fdr <- as.numeric(uc$lm_fdr[1L]) }
        } else {
          if (ax == "Cytotoxicity") {
            ss <- v2_m2_sig[v2_m2_sig$cohort_scope == sc & v2_m2_sig$assay == "singscore" & v2_m2_sig$cluster_name == ct & v2_m2_sig$signature_name == "Cytotoxicity", , drop = FALSE]
            if (nrow(ss) == 1L) { s_est <- as.numeric(ss$lm_est[1L]); s_fdr <- as.numeric(ss$lm_fdr[1L]) }
          }
          uc <- v2_m2_sig[v2_m2_sig$cohort_scope == sc & v2_m2_sig$assay == "UCell" & v2_m2_sig$cluster_name == ct & v2_m2_sig$signature_name == ax, , drop = FALSE]
          if (nrow(uc) == 1L) { u_est <- as.numeric(uc$lm_est[1L]); u_fdr <- as.numeric(uc$lm_fdr[1L]) }
        }
        if (is.finite(s_est) || is.finite(u_est)) {
          ag_cls <- classify_agreement(NA_real_, NA_real_, NA_real_, NA_real_, NA_character_, NA_real_, s_est, s_fdr, u_est, u_fdr)
          rows[[length(rows) + 1L]] <- data.frame(
            dataset = ds,
            cohort_scope = sc,
            cell_type = ct,
            pathway_or_axis = ax,
            gsva_std_effect = NA_real_,
            gsva_fdr = NA_real_,
            fgsea_nes = NA_real_,
            fgsea_padj = NA_real_,
            camera_emp_dir = NA_character_,
            camera_emp_fdr = NA_real_,
            singscore_adj_est = s_est,
            singscore_adj_fdr = s_fdr,
            ucell_adj_est = u_est,
            ucell_adj_fdr = u_fdr,
            agreement_class = ag_cls,
            independence_note = indep_note,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  do.call(rbind, rows)
}

main <- function() {
  repo_root <- get_repo_root()
  scratch_root <- get_scratch_root()
  results_dir <- file.path(repo_root, "results")
  m4_inter_dir <- get_v2_intermediates_dir("m4")
  if (!dir.exists(m4_inter_dir)) dir.create(m4_inter_dir, recursive = TRUE, showWarnings = FALSE)

  pw_bundle <- build_v2_pathway_panel(repo_root)
  contexts <- assemble_contexts(scratch_root, results_dir)
  message(sprintf("[v2_m4] Assembled %d analytical contexts for GSVA 2.0.0.", length(contexts)))

  all_eff <- vector("list", length(contexts))
  ctx_res <- vector("list", length(contexts))
  manifest_rows <- vector("list", length(contexts))

  cov_pb_n <- stats::setNames(rep(NA_integer_, length(pw_bundle$pathways)), names(pw_bundle$pathways))
  ms_pb_n <- cov_pb_n
  gse_cd4_n <- cov_pb_n
  gse_cd8_n <- cov_pb_n
  gse_cd14_n <- cov_pb_n

  for (i in seq_along(contexts)) {
    ctx <- contexts[[i]]
    res <- run_gsva_context(ctx, pw_bundle, m4_inter_dir)
    ctx_res[[i]] <- res
    all_eff[[i]] <- res$effects

    manifest_rows[[i]] <- data.frame(
      dataset = ctx$dataset,
      cohort_scope = ctx$cohort_scope,
      cell_type = ctx$cell_type,
      n_donors = ncol(res$gsva_mat),
      n_pathways_scored = nrow(res$gsva_mat),
      score_matrix_path = res$mat_gz,
      stringsAsFactors = FALSE
    )

    if (ctx$dataset == "COVID19_EMTAB10026" && ctx$cohort_scope == "primary" && ctx$cell_type == "Whole_PBMC") {
      cov_pb_n <- res$n_genes_used
    } else if (ctx$dataset == "MS_GSE144744" && ctx$cohort_scope == "primary" && ctx$cell_type == "Whole_PBMC") {
      ms_pb_n <- res$n_genes_used
    } else if (ctx$dataset == "MS_GSE137143" && ctx$cell_type == "CD4_T") {
      gse_cd4_n <- res$n_genes_used
    } else if (ctx$dataset == "MS_GSE137143" && ctx$cell_type == "CD8_T") {
      gse_cd8_n <- res$n_genes_used
    } else if (ctx$dataset == "MS_GSE137143" && ctx$cell_type == "CD14_Mono") {
      gse_cd14_n <- res$n_genes_used
    }
  }

  write_tsv_strict(do.call(rbind, manifest_rows), file.path(m4_inter_dir, "gsva_matrices_manifest.tsv"))

  effects_df <- do.call(rbind, all_eff)
  rownames(effects_df) <- NULL
  write_tsv_strict(effects_df, file.path(results_dir, "v2_m4_gsva_disease_effects.tsv"))

  # 1. Provenance table
  pw_ids <- names(pw_bundle$pathways)
  prov_df <- data.frame(
    pathway_id = pw_ids,
    collection = pw_bundle$meta$collection[match(pw_ids, pw_bundle$meta$pathway_id)],
    msigdb_version = pw_bundle$msigdb_version,
    min_size = GSVA_MIN_SIZE,
    n_genes_defined = as.integer(lengths(pw_bundle$pathways)),
    n_genes_covid_pb = as.integer(unname(cov_pb_n[pw_ids])),
    n_genes_ms_pb = as.integer(unname(ms_pb_n[pw_ids])),
    n_genes_gse137143_cd4 = as.integer(unname(gse_cd4_n[pw_ids])),
    n_genes_gse137143_cd8 = as.integer(unname(gse_cd8_n[pw_ids])),
    n_genes_gse137143_cd14 = as.integer(unname(gse_cd14_n[pw_ids])),
    prioritized_axis = pw_bundle$meta$prioritized_axis[match(pw_ids, pw_bundle$meta$pathway_id)],
    stringsAsFactors = FALSE
  )
  write_tsv_strict(prov_df, file.path(results_dir, "v2_m4_gsva_geneset_provenance.tsv"))

  # 2. Compact long-format donor scores (prioritized core pathways + any FDR<0.05 pathway)
  sig_pws <- unique(effects_df$pathway_id[!is.na(effects_df$lm_fdr) & effects_df$lm_fdr < 0.05])
  export_pws <- unique(c(CORE_EXPORT_PATHWAYS, sig_pws))
  donor_rows <- vector("list", length(contexts))
  for (i in seq_along(contexts)) {
    ctx <- contexts[[i]]
    res <- ctx_res[[i]]
    pws_here <- intersect(export_pws, rownames(res$gsva_mat))
    if (length(pws_here) == 0L) next
    sub_mat <- res$gsva_mat[pws_here, , drop = FALSE]
    dt_wide <- data.table::as.data.table(sub_mat, keep.rownames = "pathway_id")
    dt_long <- data.table::melt(
      dt_wide,
      id.vars = "pathway_id",
      variable.name = "donor_id",
      value.name = "gsva_score",
      variable.factor = FALSE
    )
    grp_map <- stats::setNames(as.character(res$meta_df[[res$group_col]]), as.character(res$meta_df$donor_id))
    dt_long[, dataset := ctx$dataset]
    dt_long[, cohort_scope := ctx$cohort_scope]
    dt_long[, cell_type := ctx$cell_type]
    dt_long[, group := unname(grp_map[donor_id])]
    data.table::setcolorder(
      dt_long,
      c("dataset", "cohort_scope", "cell_type", "donor_id", "group", "pathway_id", "gsva_score")
    )
    donor_rows[[i]] <- as.data.frame(dt_long)
  }
  donor_scores_df <- data.table::rbindlist(donor_rows, use.names = TRUE)
  write_tsv_strict(as.data.frame(donor_scores_df), file.path(results_dir, "v2_m4_gsva_donor_scores.tsv"))

  # 3. Cross-cohort concordance
  conc_df <- build_cross_cohort_concordance(effects_df)
  write_tsv_strict(conc_df, file.path(results_dir, "v2_m4_gsva_cross_cohort_concordance.tsv"))

  # 4. Multi-method comparison (GSVA vs fgsea, CAMERA, singscore, UCell)
  mm_df <- build_multimethod_comparison(effects_df, repo_root, results_dir)
  write_tsv_strict(mm_df, file.path(results_dir, "v2_m4_gsva_multimethod_comparison.tsv"))

  message(sprintf(
    "[v2_m4] Complete: %d effects rows, %d donor score rows, %d concordance rows, %d multimethod rows.",
    nrow(effects_df), nrow(donor_scores_df), nrow(conc_df), nrow(mm_df)
  ))
}

main()
