#!/usr/bin/env Rscript
# V2-M5: decoupleR 2.12.0 PROGENy, CollecTRI, and Curated Immune Regulatory Networks.
# Executes:
#   1. Donor-level PROGENy (run_mlm, top 500 targets, minsize=5) + standardized donor OLS
#   2. Donor-level CollecTRI (run_ulm, minsize=5) + standardized donor OLS (donor_ulm)
#   3. Complementary DE-statistic CollecTRI ULM (de_stat_ulm_complementary)
#   4. Complete all-regulator reporting with TF mRNA logFC/FDR vs inferred TF activity
#   5. Compact curated signed TF-target networks for prioritized immune programs
#   6. Cross-method synthesis across GSVA, PROGENy, CollecTRI, and DE/GSEA/CAMERA
#
# Uses strictly pinned offline V2-M0 snapshots in $SCRATCH_ROOT/intermediates/v2/m0/resources/.
# Strictly interprets outputs as inferred transcriptional footprints/associations without
# causal GRN or experimental binding claims. Follows V2_PROTOCOL.md §6 and SPEC.md §4.6.

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(decoupleR)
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
MIN_TARGETS <- 5L
PROGENY_TOP_N <- 500L

assign_tf_family <- function(tf_vec) {
  stat_irf <- c(
    "STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6",
    paste0("IRF", 1:9)
  )
  nfkb_ap1 <- c(
    "NFKB1", "NFKB2", "REL", "RELA", "RELB",
    "JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2",
    "ATF2", "ATF3", "ATF4", "BATF", "BATF2", "BATF3"
  )
  myeloid <- c(
    "SPI1", "CEBPA", "CEBPB", "CEBPD", "CEBPE", "CEBPG",
    "MAF", "MAFB", "MAFF", "MAFG", "KLF2", "KLF4",
    "NR4A1", "NR4A2", "NR4A3", "HIF1A", "NFE2L2", "RUNX1", "FLI1", "MEF2C"
  )
  t_cell <- c(
    "TBX21", "EOMES", "GATA3", "RORC", "RORA", "FOXP3",
    "LEF1", "TCF7", "BCL6", "PRDM1", "RUNX3", "TOX", "TOX2",
    "IKZF1", "IKZF2", "IKZF3", "ETS1", "ETV5", "BACH2",
    "FOXO1", "FOXO3", "SATB1", "ZNF683", "ID2", "ID3"
  )
  b_cell <- c("PAX5", "EBF1", "POU2F1", "POU2F2", "POU2AF1", "SPIB", "XBP1", "BACH1", "MEF2B", "BCL11A")
  cc_met <- c("E2F1", "E2F2", "E2F3", "E2F4", "MYC", "MAX", "MYCN", "TP53", "RB1", "SREBF1", "SREBF2", "PPARG", "PPARA", "DDIT3")

  out <- rep("Other_Regulator", length(tf_vec))
  out[tf_vec %in% cc_met] <- "CellCycle_Metabolism_Stress"
  out[tf_vec %in% b_cell] <- "B_Cell_Lineage"
  out[tf_vec %in% t_cell] <- "T_Cell_Lineage"
  out[tf_vec %in% myeloid] <- "Myeloid_CEBP_PU1"
  out[tf_vec %in% nfkb_ap1] <- "NFkB_AP1"
  out[tf_vec %in% stat_irf] <- "STAT_IRF"
  out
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
    cov_vec <- c("age_sampling", "exp_name")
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

assemble_contexts <- function(scratch_root, results_dir) {
  m1_dir <- file.path(scratch_root, "intermediates", "m1")
  m2_dir <- file.path(scratch_root, "intermediates", "m2")
  m2_v2_dir <- file.path(scratch_root, "intermediates", "v2", "m2")
  m1_v2_dir <- file.path(scratch_root, "intermediates", "v2", "m1")

  contexts <- list()

  # 1. COVID-19 Whole-PBMC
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

  # 2. COVID-19 6 canonical lineages
  cov_ct_mat <- read_tsv_matrix(file.path(m2_dir, "covid_celltype_pseudobulk.tsv.gz"))
  storage.mode(cov_ct_mat) <- "integer"
  cov_ct_cols <- read_tsv_strict(file.path(m2_dir, "covid_celltype_pb_cols.tsv"))
  cov_ct_cols$n_cells <- as.integer(cov_ct_cols$n_cells)
  for (ct in CANONICAL_6_POPS) {
    sub_c <- cov_ct_cols[cov_ct_cols$cell_type == ct & cov_ct_cols$n_cells >= MIN_CELLS_THRESHOLD, , drop = FALSE]
    sub_c <- sub_c[order(sub_c$donor_id), , drop = FALSE]
    if (sum(sub_c$group == "COVID") < MIN_DONORS_PER_GROUP || sum(sub_c$group == "CTRL") < MIN_DONORS_PER_GROUP) next
    mat_ct <- cov_ct_mat[, sub_c$col_id, drop = FALSE]
    colnames(mat_ct) <- sub_c$donor_id
    meta_ct <- merge(sub_c[, c("donor_id", "n_cells"), drop = FALSE], cov_donors, by = "donor_id", all.x = TRUE, sort = FALSE)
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

  # 3. MS GSE144744 Whole-PBMC (primary & secondary)
  ms_pb_mat <- read_tsv_matrix(file.path(m1_dir, "ms_whole_pbmc_counts.tsv.gz"))
  storage.mode(ms_pb_mat) <- "integer"
  ms_donors <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  ms_donors$donor_id <- as.character(ms_donors$donor_id)
  ms_donors$age_sampling <- as.numeric(ms_donors$age_sampling)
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

  # 4. MS GSE144744 6 canonical lineages (primary & secondary)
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
        ms_ct_cols$cell_type == ct & ms_ct_cols$group %in% valid_g & ms_ct_cols$n_cells >= MIN_CELLS_THRESHOLD,
        ,
        drop = FALSE
      ]
      sub_c <- sub_c[order(sub_c$donor_id), , drop = FALSE]
      if (sum(sub_c$group %in% case_grp) < MIN_DONORS_PER_GROUP || sum(sub_c$group %in% ctrl_grp) < MIN_DONORS_PER_GROUP) next
      mat_ct <- ms_ct_mat[, sub_c$col_id, drop = FALSE]
      colnames(mat_ct) <- sub_c$donor_id
      meta_ct <- merge(sub_c[, c("donor_id", "n_cells"), drop = FALSE], ms_donors, by = "donor_id", all.x = TRUE, sort = FALSE)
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

  # 5. MS GSE144744 eligible fine-grained subclusters (primary & secondary)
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
        ms_fine_cols$cluster_name == cl & ms_fine_cols$group %in% valid_g & ms_fine_cols$n_cells >= MIN_CELLS_THRESHOLD,
        ,
        drop = FALSE
      ]
      sub_c <- sub_c[order(sub_c$donor_id), , drop = FALSE]
      mat_cl <- ms_fine_mat[, sub_c$col_id, drop = FALSE]
      colnames(mat_cl) <- sub_c$donor_id
      meta_cl <- merge(sub_c[, c("donor_id", "n_cells"), drop = FALSE], meta_scope, by = "donor_id", all.x = TRUE, sort = FALSE)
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

  # 6. GSE137143 Sorted-Cell Bulk RNA-seq
  for (cfg in list(list(short = "CD4_T", tag = "cd4"), list(short = "CD8_T", tag = "cd8"), list(short = "CD14_Mono", tag = "cd14"))) {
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

load_de_lookup <- function(results_dir) {
  de_map <- list()

  add_de <- function(ds, sc, ct, df) {
    key <- paste(ds, sc, ct, sep = "|")
    sub <- df[, c("gene_symbol", "logFC", "PValue", "FDR"), drop = FALSE]
    sub$gene_symbol <- as.character(sub$gene_symbol)
    sub$logFC <- as.numeric(sub$logFC)
    sub$PValue <- as.numeric(sub$PValue)
    sub$FDR <- as.numeric(sub$FDR)
    de_map[[key]] <<- sub
  }

  m1_cov <- read_tsv_strict(file.path(results_dir, "m1_de_covid.tsv"))
  add_de("COVID19_EMTAB10026", "primary", "Whole_PBMC", m1_cov)

  m1_ms <- read_tsv_strict(file.path(results_dir, "m1_de_ms_primary.tsv"))
  add_de("MS_GSE144744", "primary", "Whole_PBMC", m1_ms)

  m2_cov <- read_tsv_strict(file.path(results_dir, "m2_celltype_de_covid.tsv"))
  for (ct in unique(m2_cov$cell_type)) {
    add_de("COVID19_EMTAB10026", "primary", ct, m2_cov[m2_cov$cell_type == ct, , drop = FALSE])
  }

  m2_ms <- read_tsv_strict(file.path(results_dir, "m2_celltype_de_ms_primary.tsv"))
  for (ct in unique(m2_ms$cell_type)) {
    add_de("MS_GSE144744", "primary", ct, m2_ms[m2_ms$cell_type == ct, , drop = FALSE])
  }

  f_prim <- read_tsv_strict(file.path(results_dir, "v2_m2_ms_subcluster_de_primary.tsv"))
  for (cl in unique(f_prim$cluster_name)) {
    add_de("MS_GSE144744", "primary", cl, f_prim[f_prim$cluster_name == cl, , drop = FALSE])
  }

  f_sec <- read_tsv_strict(file.path(results_dir, "v2_m2_ms_subcluster_de_secondary.tsv"))
  for (cl in unique(f_sec$cluster_name)) {
    add_de("MS_GSE144744", "secondary", cl, f_sec[f_sec$cluster_name == cl, , drop = FALSE])
  }

  for (cfg in list(
    list(short = "CD4_T", fn = "v2_m1_gse137143_de_cd4.tsv"),
    list(short = "CD8_T", fn = "v2_m1_gse137143_de_cd8.tsv"),
    list(short = "CD14_Mono", fn = "v2_m1_gse137143_de_cd14.tsv")
  )) {
    df <- read_tsv_strict(file.path(results_dir, cfg$fn))
    add_de("MS_GSE137143", "primary", cfg$short, df)
  }

  de_map
}

build_curated_networks <- function(coll_net, coll_ver, de_map, collectri_eff_df) {
  # Prioritized immune regulatory programs (strictly verified signed CollecTRI edges)
  programs <- list(
    Type_I_II_IFN_STAT_IRF = c("STAT1", "STAT2", "IRF1", "IRF7", "IRF9"),
    NFkB_AP1_Inflammatory = c("NFKB1", "RELA", "REL", "JUN", "FOS"),
    Myeloid_Monocyte_Program = c("SPI1", "CEBPB", "CEBPD", "IRF8", "MAFB"),
    T_Cell_Differentiation_Program = c("TBX21", "EOMES", "LEF1", "TCF7", "FOXP3")
  )

  de_cov <- de_map[["COVID19_EMTAB10026|primary|Whole_PBMC"]]
  de_ms <- de_map[["MS_GSE144744|primary|Whole_PBMC"]]
  de_cd4 <- de_map[["MS_GSE137143|primary|CD4_T"]]
  de_cd8 <- de_map[["MS_GSE137143|primary|CD8_T"]]
  de_cd14 <- de_map[["MS_GSE137143|primary|CD14_Mono"]]

  get_lfc <- function(df, genes) {
    idx <- match(genes, df$gene_symbol)
    ifelse(is.na(idx), NA_real_, as.numeric(df$logFC[idx]))
  }

  # Donor-level ULM TF activity lookup
  donor_act <- collectri_eff_df[collectri_eff_df$inference_mode == "donor_ulm", , drop = FALSE]
  get_tf_act <- function(ds, sc, ct, tf) {
    sub <- donor_act[donor_act$dataset == ds & donor_act$cohort_scope == sc & donor_act$cell_type == ct & donor_act$tf_name == tf, , drop = FALSE]
    if (nrow(sub) == 1L) as.numeric(sub$std_effect_or_score[1L]) else NA_real_
  }

  common_sc <- intersect(de_cov$gene_symbol, de_ms$gene_symbol)
  any_bulk <- unique(c(de_cd4$gene_symbol, de_cd8$gene_symbol, de_cd14$gene_symbol))
  eligible_targets <- intersect(common_sc, any_bulk)

  node_rows <- list()
  edge_rows <- list()

  for (prog_name in names(programs)) {
    tfs <- programs[[prog_name]]
    sub_e <- coll_net[coll_net$source %in% tfs & coll_net$target %in% eligible_targets, , drop = FALSE]
    sub_e <- sub_e[sub_e$mor %in% c(-1, 1), , drop = FALSE]

    # Degree across prioritized TFs within program + observed differential magnitude across cohorts
    deg_tab <- table(sub_e$target)
    cand_targets <- names(deg_tab)
    lfc_c <- get_lfc(de_cov, cand_targets)
    lfc_m <- get_lfc(de_ms, cand_targets)
    lfc_4 <- get_lfc(de_cd4, cand_targets)
    lfc_8 <- get_lfc(de_cd8, cand_targets)
    lfc_14 <- get_lfc(de_cd14, cand_targets)

    max_abs_lfc <- pmax(
      abs(ifelse(is.na(lfc_c), 0, lfc_c)),
      abs(ifelse(is.na(lfc_m), 0, lfc_m)),
      abs(ifelse(is.na(lfc_4), 0, lfc_4)),
      abs(ifelse(is.na(lfc_8), 0, lfc_8)),
      abs(ifelse(is.na(lfc_14), 0, lfc_14))
    )
    score_df <- data.frame(
      target = cand_targets,
      prog_degree = as.integer(deg_tab[cand_targets]),
      max_abs_lfc = max_abs_lfc,
      stringsAsFactors = FALSE
    )
    # Include top multi-TF hub targets + top DE-magnitude targets per TF (compact ~20 targets per program)
    selected_targets <- character(0L)
    hub_targets <- score_df[score_df$prog_degree >= 2L, , drop = FALSE]
    hub_targets <- hub_targets[order(-hub_targets$prog_degree, -hub_targets$max_abs_lfc), , drop = FALSE]
    selected_targets <- c(selected_targets, head(hub_targets$target, 10L))

    for (tf in tfs) {
      tf_t <- sub_e$target[sub_e$source == tf]
      tf_sc <- score_df[score_df$target %in% tf_t, , drop = FALSE]
      tf_sc <- tf_sc[order(-tf_sc$max_abs_lfc, -tf_sc$prog_degree), , drop = FALSE]
      selected_targets <- c(selected_targets, head(tf_sc$target, 4L))
    }
    selected_targets <- unique(selected_targets)
    if (length(selected_targets) > 22L) {
      sub_sc <- score_df[score_df$target %in% selected_targets, , drop = FALSE]
      sub_sc <- sub_sc[order(-sub_sc$prog_degree, -sub_sc$max_abs_lfc), , drop = FALSE]
      selected_targets <- head(sub_sc$target, 22L)
    }

    # Build edges
    prog_edges <- sub_e[sub_e$source %in% tfs & sub_e$target %in% selected_targets, , drop = FALSE]
    prog_edges <- prog_edges[!duplicated(prog_edges[, c("source", "target")]), , drop = FALSE]
    prog_edges <- prog_edges[order(prog_edges$source, prog_edges$target), , drop = FALSE]

    edge_rows[[length(edge_rows) + 1L]] <- data.frame(
      program_name = prog_name,
      source_tf = as.character(prog_edges$source),
      target_gene = as.character(prog_edges$target),
      mor = as.integer(prog_edges$mor),
      weight = as.numeric(prog_edges$mor),
      resource_version = coll_ver,
      edge_provenance = "CollecTRI_human_raw_verified_signed_interaction_not_experimental_binding_or_causal_GRN",
      target_logfc_covid = get_lfc(de_cov, prog_edges$target),
      target_logfc_ms_sc = get_lfc(de_ms, prog_edges$target),
      target_logfc_ms_bulk_cd4 = get_lfc(de_cd4, prog_edges$target),
      target_logfc_ms_bulk_cd8 = get_lfc(de_cd8, prog_edges$target),
      target_logfc_ms_bulk_cd14 = get_lfc(de_cd14, prog_edges$target),
      stringsAsFactors = FALSE
    )

    # Build nodes: TFs first, then Targets (avoid duplicating a node if a TF is also a target of another TF)
    tf_nodes <- data.frame(
      program_name = prog_name,
      node_id = tfs,
      node_type = "TF",
      covid_whole_logfc = get_lfc(de_cov, tfs),
      ms_primary_whole_logfc = get_lfc(de_ms, tfs),
      gse137143_cd4_logfc = get_lfc(de_cd4, tfs),
      gse137143_cd8_logfc = get_lfc(de_cd8, tfs),
      gse137143_cd14_logfc = get_lfc(de_cd14, tfs),
      inferred_tf_activity_covid = vapply(tfs, function(x) get_tf_act("COVID19_EMTAB10026", "primary", "Whole_PBMC", x), numeric(1L)),
      inferred_tf_activity_ms = vapply(tfs, function(x) get_tf_act("MS_GSE144744", "primary", "Whole_PBMC", x), numeric(1L)),
      inferred_tf_activity_gse137143_cd4 = vapply(tfs, function(x) get_tf_act("MS_GSE137143", "primary", "CD4_T", x), numeric(1L)),
      inferred_tf_activity_gse137143_cd8 = vapply(tfs, function(x) get_tf_act("MS_GSE137143", "primary", "CD8_T", x), numeric(1L)),
      inferred_tf_activity_gse137143_cd14 = vapply(tfs, function(x) get_tf_act("MS_GSE137143", "primary", "CD14_Mono", x), numeric(1L)),
      selection_criterion = "Prioritized_immune_regulatory_program_TF",
      stringsAsFactors = FALSE
    )

    tgt_only <- setdiff(sort(unique(prog_edges$target)), tfs)
    tgt_nodes <- data.frame(
      program_name = prog_name,
      node_id = tgt_only,
      node_type = "Target",
      covid_whole_logfc = get_lfc(de_cov, tgt_only),
      ms_primary_whole_logfc = get_lfc(de_ms, tgt_only),
      gse137143_cd4_logfc = get_lfc(de_cd4, tgt_only),
      gse137143_cd8_logfc = get_lfc(de_cd8, tgt_only),
      gse137143_cd14_logfc = get_lfc(de_cd14, tgt_only),
      inferred_tf_activity_covid = NA_real_,
      inferred_tf_activity_ms = NA_real_,
      inferred_tf_activity_gse137143_cd4 = NA_real_,
      inferred_tf_activity_gse137143_cd8 = NA_real_,
      inferred_tf_activity_gse137143_cd14 = NA_real_,
      selection_criterion = "Verified_CollecTRI_target_ranked_by_program_degree_and_max_abs_logFC",
      stringsAsFactors = FALSE
    )

    node_rows[[length(node_rows) + 1L]] <- rbind(tf_nodes, tgt_nodes)
  }

  list(
    nodes = do.call(rbind, node_rows),
    edges = do.call(rbind, edge_rows)
  )
}

build_pathway_tf_synthesis <- function(results_dir, prog_eff_df, coll_eff_df) {
  gsva_path <- file.path(results_dir, "v2_m4_gsva_disease_effects.tsv")
  gsva_df <- if (file.exists(gsva_path)) read_tsv_strict(gsva_path) else NULL
  cam_df <- read_tsv_strict(file.path(results_dir, "m6_camera_whole_pbmc.tsv"))
  gse_pw <- read_tsv_strict(file.path(results_dir, "v2_m1_gse137143_pathway_fgsea_camera.tsv"))
  donor_tf <- coll_eff_df[coll_eff_df$inference_mode == "donor_ulm", , drop = FALSE]

  fmt_gsva <- function(pw) {
    if (is.null(gsva_df)) return("GSVA table not yet generated")
    sub <- gsva_df[gsva_df$pathway_id == pw & gsva_df$cohort_scope == "primary" &
                     ((gsva_df$dataset %in% c("COVID19_EMTAB10026", "MS_GSE144744") & gsva_df$cell_type == "Whole_PBMC") |
                        gsva_df$dataset == "MS_GSE137143"), , drop = FALSE]
    if (nrow(sub) == 0L) return("Not tested in GSVA")
    paste(sprintf("%s[%s]:beta=%.2f(FDR=%.2g)", sub$dataset, sub$cell_type, sub$std_effect, sub$lm_fdr), collapse = "; ")
  }

  fmt_prog <- function(pw) {
    if (is.na(pw) || !nzchar(pw)) return("Not directly represented in 14-pathway PROGENy panel")
    sub <- prog_eff_df[prog_eff_df$pathway == pw & prog_eff_df$cohort_scope == "primary" &
                         ((prog_eff_df$dataset %in% c("COVID19_EMTAB10026", "MS_GSE144744") & prog_eff_df$cell_type == "Whole_PBMC") |
                            prog_eff_df$dataset == "MS_GSE137143"), , drop = FALSE]
    if (nrow(sub) == 0L) return("Not tested")
    paste(sprintf("%s[%s]:beta=%.2f(FDR=%.2g)", sub$dataset, sub$cell_type, sub$std_effect, sub$lm_fdr), collapse = "; ")
  }

  fmt_tfs <- function(tfs) {
    sub <- donor_tf[donor_tf$tf_name %in% tfs & donor_tf$cohort_scope == "primary" &
                      ((donor_tf$dataset %in% c("COVID19_EMTAB10026", "MS_GSE144744") & donor_tf$cell_type == "Whole_PBMC") |
                         donor_tf$dataset == "MS_GSE137143"), , drop = FALSE]
    sig <- sub[!is.na(sub$fdr) & sub$fdr < 0.05, , drop = FALSE]
    if (nrow(sig) > 0L) {
      sig <- sig[order(sig$fdr, -abs(sig$std_effect_or_score)), , drop = FALSE]
      top_s <- head(sig, 8L)
      paste(sprintf("%s(%s/%s):beta=%.2f(FDR=%.2g)", top_s$tf_name, top_s$dataset, top_s$cell_type, top_s$std_effect_or_score, top_s$fdr), collapse = "; ")
    } else {
      top_n <- head(sub[order(sub$pval), , drop = FALSE], 6L)
      paste("No FDR<0.05; top nominal:", paste(sprintf("%s(%s/%s):beta=%.2f(p=%.2g)", top_n$tf_name, top_n$dataset, top_n$cell_type, top_n$std_effect_or_score, top_n$pval), collapse = "; "))
    }
  }

  fmt_degsea <- function(pw) {
    c1 <- cam_df[cam_df$pathway_id == pw, , drop = FALSE]
    c2 <- gse_pw[gse_pw$pathway_id == pw, , drop = FALSE]
    s1 <- if (nrow(c1) > 0L) sprintf("WholePBMC: %s", paste(sprintf("%s NES=%.2f(fgsea_FDR=%.2g,cam_FDR=%.2g)", c1$dataset, c1$fgsea_NES, c1$fgsea_padj, c1$camera_emp_fdr), collapse = "; ")) else ""
    s2 <- if (nrow(c2) > 0L) sprintf("GSE137143: %s", paste(sprintf("%s NES=%.2f(fgsea_FDR=%.2g,cam_FDR=%.2g)", c2$cell_type, c2$fgsea_NES, c2$fgsea_padj, c2$camera_emp_fdr), collapse = "; ")) else ""
    paste(Filter(nzchar, c(s1, s2)), collapse = " | ")
  }

  axes_cfg <- list(
    list(
      axis = "Type_I_IFN_STAT_IRF",
      gsva_pw = "HALLMARK_INTERFERON_ALPHA_RESPONSE",
      prog_pw = "JAK-STAT",
      tfs = c("STAT1", "STAT2", "IRF1", "IRF7", "IRF9"),
      conv = "Convergent_COVID_Up_Attenuated_in_MS",
      cav = "Strong multi-method activation in acute COVID-19 (GSVA, PROGENy JAK-STAT, CollecTRI STAT/IRF, fgsea/CAMERA); heterogeneous or null in chronic MS cohorts"
    ),
    list(
      axis = "Type_II_IFN_Antigen_Presentation",
      gsva_pw = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
      prog_pw = "JAK-STAT",
      tfs = c("STAT1", "IRF1", "IRF8", "CIITA"),
      conv = "Convergent_COVID_Up_Method_Dependent_in_MS",
      cav = "COVID-19 shows consistent activation across GSVA/PROGENy/CollecTRI; MS scRNA-seq fgsea negative NES is attenuated under CAMERA and donor-level GSVA/ULM"
    ),
    list(
      axis = "TNF_NFkB_Inflammatory",
      gsva_pw = "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
      prog_pw = "NFkB",
      tfs = c("NFKB1", "RELA", "REL", "JUN", "FOS"),
      conv = "Compartment_Dependent_Signaling_Footprints",
      cav = "PROGENy NFkB/TNFa footprints and AP-1/NFkB TF activities diverge between myeloid and lymphoid compartments and between acute COVID-19 and MS"
    ),
    list(
      axis = "IL6_JAK_STAT3_Myeloid",
      gsva_pw = "HALLMARK_IL6_JAK_STAT3_SIGNALING",
      prog_pw = "JAK-STAT",
      tfs = c("STAT3", "SPI1", "CEBPB", "CEBPD"),
      conv = "Convergent_COVID_Myeloid_Activation_Null_or_Subtle_in_MS",
      cav = "Inferred JAK-STAT/STAT3 and CEBP/PU.1 footprints capture transcriptional targets, not direct cytokine concentration or ChIP binding"
    ),
    list(
      axis = "T_Cell_Lineage_Activation",
      gsva_pw = "REACTOME_TCR_SIGNALING",
      prog_pw = NA_character_,
      tfs = c("TBX21", "EOMES", "LEF1", "TCF7", "FOXP3"),
      conv = "Lineage_Resolved_Complementary",
      cav = "Whole-PBMC shifts partly reflect T-cell compositional depletion in COVID-19; cell-type/sorted-cell models isolate intrinsic TF footprints"
    ),
    list(
      axis = "B_Cell_Adaptive_Immunity",
      gsva_pw = "REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR",
      prog_pw = NA_character_,
      tfs = c("PAX5", "EBF1", "POU2F2", "XBP1", "IRF4"),
      conv = "Compartment_Specific_B_Cell_Footprints",
      cav = "B-cell subcluster/lineage sample sizes are smaller (e.g., MS B01 n=8 vs 9) limiting donor-level power"
    ),
    list(
      axis = "Immune_Metabolism_OXPHOS_MYC",
      gsva_pw = "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
      prog_pw = "PI3K",
      tfs = c("MYC", "MAX", "HIF1A", "SREBF1"),
      conv = "Divergent_Across_Cohorts_and_Modalities",
      cav = "GSE137143 sorted T-cell OXPHOS/MYC upregulation contrasts with MS scRNA-seq negative NES; scRNA-seq dropout vs bulk RNA-seq depth may contribute"
    ),
    list(
      axis = "Cell_Cycle_E2F_G2M",
      gsva_pw = "HALLMARK_E2F_TARGETS",
      prog_pw = "p53",
      tfs = c("E2F1", "E2F2", "E2F3", "E2F4", "TP53"),
      conv = "Method_Dependent_InterGene_Correlation",
      cav = "Strong fgsea NES in COVID-19 is substantially attenuated by CAMERA inter-gene correlation; E2F TF activities reflect proliferation-associated footprints"
    ),
    list(
      axis = "Neddylation_NAE1_Check",
      gsva_pw = "REACTOME_NEDDYLATION",
      prog_pw = NA_character_,
      tfs = c("CUL1", "RBX1", "NFE2L2", "MYC"),
      conv = "Evaluated_GSVA_DE_and_Pathway",
      cav = "REACTOME_NEDDYLATION is evaluated directly via GSVA, fgsea, CAMERA, and NAE1 gene-level DE across GSE137143 and scRNA-seq cohorts"
    )
  )

  rows <- lapply(axes_cfg, function(cfg) {
    data.frame(
      axis_or_program = cfg$axis,
      gsva_summary = fmt_gsva(cfg$gsva_pw),
      progeny_summary = fmt_prog(cfg$prog_pw),
      collectri_summary = fmt_tfs(cfg$tfs),
      de_gsea_camera_summary = fmt_degsea(cfg$gsva_pw),
      convergence_status = cfg$conv,
      contradictions_or_caveats = cfg$cav,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

main <- function() {
  repo_root <- get_repo_root()
  scratch_root <- get_scratch_root()
  results_dir <- file.path(repo_root, "results")
  res_dir <- get_v2_resources_dir()
  m5_inter_dir <- get_v2_intermediates_dir("m5")
  if (!dir.exists(m5_inter_dir)) dir.create(m5_inter_dir, recursive = TRUE, showWarnings = FALSE)

  snap_meta <- read_tsv_strict(file.path(res_dir, "resource_snapshot_meta.tsv"))
  prog_meta <- snap_meta[snap_meta$resource_name == "PROGENy_human_top500", , drop = FALSE]
  coll_meta <- snap_meta[snap_meta$resource_name == "CollecTRI_human_raw", , drop = FALSE]
  prog_ver <- sprintf("PROGENy_human_top500|decoupleR_%s|OmnipathR_%s|%s",
                      prog_meta$decoupler_version[1L], prog_meta$omnipathr_version[1L], prog_meta$retrieved_utc[1L])
  coll_ver <- sprintf("CollecTRI_human_raw|decoupleR_%s|OmnipathR_%s|%s",
                      coll_meta$decoupler_version[1L], coll_meta$omnipathr_version[1L], coll_meta$retrieved_utc[1L])

  prog_net <- readRDS(file.path(res_dir, "progeny_human_top500.rds"))
  coll_net <- readRDS(file.path(res_dir, "collectri_human_raw.rds"))
  message(sprintf("[v2_m5] Loaded PROGENy (%d rows, %d pathways) and CollecTRI (%d rows, %d TFs).",
                  nrow(prog_net), length(unique(prog_net$source)),
                  nrow(coll_net), length(unique(coll_net$source))))

  de_map <- load_de_lookup(results_dir)
  contexts <- assemble_contexts(scratch_root, results_dir)
  message(sprintf("[v2_m5] Assembled %d contexts for PROGENy & CollecTRI.", length(contexts)))

  prog_donor_rows <- list()
  prog_eff_rows <- list()
  coll_donor_rows <- list()
  coll_eff_rows <- list()

  for (ctx in contexts) {
    ds <- ctx$dataset
    sc <- ctx$cohort_scope
    ct <- ctx$cell_type
    counts_mat <- ctx$counts_mat
    meta_df <- as.data.frame(ctx$meta_df)
    stopifnot(identical(meta_df$donor_id, colnames(counts_mat)))

    cov_cfg <- build_context_covariates(ds, sc, meta_df)
    group_vec <- as.character(meta_df[[cov_cfg$group_col]])
    n_cases <- sum(group_vec == cov_cfg$case_label)
    n_controls <- sum(group_vec == cov_cfg$ctrl_label)
    if (n_cases < MIN_DONORS_PER_GROUP || n_controls < MIN_DONORS_PER_GROUP) next

    logcpm_mat <- normalize_tmm_logcpm(counts_mat, group_vec)
    avail_genes <- rownames(logcpm_mat)

    # Lookup DE table for TF mRNA logFC/FDR (compute edgeR QL if MS secondary Whole_PBMC or broad)
    de_key <- paste(ds, sc, ct, sep = "|")
    de_tbl <- de_map[[de_key]]
    if (is.null(de_tbl) && ds == "MS_GSE144744" && sc == "secondary") {
      des_sec <- build_safe_design(
        meta_df = meta_df,
        group_col = cov_cfg$group_col,
        case_label = cov_cfg$case_label,
        ctrl_label = cov_cfg$ctrl_label,
        covariates = cov_cfg$covariates,
        numeric_cols = cov_cfg$numeric_cols
      )
      ed_sec <- run_edger_ql_de(
        counts_mat = counts_mat,
        design = des_sec$design,
        group_vec = group_vec,
        contrast_vec = des_sec$contrast_vec
      )
      de_tbl <- ed_sec$de_table[, c("gene_symbol", "logFC", "PValue", "FDR"), drop = FALSE]
      de_map[[de_key]] <- de_tbl
    }

    # --- A. PROGENy run_mlm ---
    mlm_res <- as.data.frame(decoupleR::run_mlm(
      mat = logcpm_mat,
      network = prog_net,
      .source = "source",
      .target = "target",
      .mor = "weight",
      .likelihood = "likelihood",
      minsize = MIN_TARGETS
    ))
    grp_map <- stats::setNames(as.character(meta_df[[cov_cfg$group_col]]), as.character(meta_df$donor_id))
    prog_donor_rows[[length(prog_donor_rows) + 1L]] <- data.frame(
      dataset = ds,
      cohort_scope = sc,
      cell_type = ct,
      donor_id = as.character(mlm_res$condition),
      group = unname(grp_map[as.character(mlm_res$condition)]),
      pathway = as.character(mlm_res$source),
      progeny_score = as.numeric(mlm_res$score),
      resource_version = prog_ver,
      top_n_targets = PROGENY_TOP_N,
      stringsAsFactors = FALSE
    )

    mlm_wide <- data.table::dcast(
      data.table::as.data.table(mlm_res[, c("source", "condition", "score")]),
      source ~ condition,
      value.var = "score"
    )
    prog_pws <- as.character(mlm_wide$source)
    p_rows <- vector("list", length(prog_pws))
    for (j in seq_along(prog_pws)) {
      pw <- prog_pws[j]
      n_tgt <- length(intersect(prog_net$target[prog_net$source == pw], avail_genes))
      d_fit <- meta_df
      d_fit$score_val <- as.numeric(unlist(mlm_wide[j, d_fit$donor_id, with = FALSE]))
      lm_res <- fit_standardized_donor_lm(
        df = d_fit,
        score_col = "score_val",
        group_col = cov_cfg$group_col,
        case_label = cov_cfg$case_label,
        ctrl_label = cov_cfg$ctrl_label,
        covariates = cov_cfg$covariates,
        numeric_cols = cov_cfg$numeric_cols
      )
      p_rows[[j]] <- data.frame(
        dataset = ds,
        cohort_scope = sc,
        cell_type = ct,
        pathway = pw,
        n_cases = as.integer(lm_res$n_cases),
        n_controls = as.integer(lm_res$n_controls),
        n_targets_covered = as.integer(n_tgt),
        design_formula = lm_res$design_formula,
        std_effect = lm_res$std_effect,
        ci_low_95 = lm_res$ci_low_95,
        ci_high_95 = lm_res$ci_high_95,
        lm_p = lm_res$lm_p,
        lm_fdr = NA_real_,
        resource_version = prog_ver,
        stringsAsFactors = FALSE
      )
    }
    p_df <- do.call(rbind, p_rows)
    p_df$lm_fdr <- stats::p.adjust(p_df$lm_p, method = "BH")
    prog_eff_rows[[length(prog_eff_rows) + 1L]] <- p_df

    # --- B. CollecTRI donor_ulm ---
    ulm_res <- as.data.frame(decoupleR::run_ulm(
      mat = logcpm_mat,
      network = coll_net,
      .source = "source",
      .target = "target",
      .mor = "mor",
      .likelihood = "likelihood",
      minsize = MIN_TARGETS
    ))

    # Save full per-context donor TF scores to scratch intermediates
    ulm_wide <- data.table::dcast(
      data.table::as.data.table(ulm_res[, c("source", "condition", "score")]),
      source ~ condition,
      value.var = "score"
    )
    ulm_out_path <- file.path(m5_inter_dir, sprintf("collectri_donor_ulm_%s_%s_%s.tsv", ds, sc, ct))
    data.table::fwrite(ulm_wide, file = ulm_out_path, sep = "\t", quote = FALSE, na = "NA")
    system2("gzip", args = c("-f", ulm_out_path))

    # Precompute target coverage and TF mRNA DE stats
    coll_sub <- coll_net[coll_net$target %in% avail_genes, c("source", "target"), drop = FALSE]
    tgt_cov_map <- table(coll_sub$source)
    tfs <- as.character(ulm_wide$source)
    tf_fams <- assign_tf_family(tfs)

    mrna_lfc <- rep(NA_real_, length(tfs))
    mrna_fdr <- rep(NA_real_, length(tfs))
    if (!is.null(de_tbl)) {
      m_idx <- match(tfs, de_tbl$gene_symbol)
      mrna_lfc <- ifelse(is.na(m_idx), NA_real_, as.numeric(de_tbl$logFC[m_idx]))
      mrna_fdr <- ifelse(is.na(m_idx), NA_real_, as.numeric(de_tbl$FDR[m_idx]))
    }

    # Prepare wide numeric matrix ordered by meta_df$donor_id
    score_mat <- as.matrix(ulm_wide[, meta_df$donor_id, with = FALSE])
    rownames(score_mat) <- tfs

    tf_rows <- vector("list", length(tfs))
    for (j in seq_along(tfs)) {
      tf <- tfs[j]
      d_fit <- meta_df
      d_fit$tf_score <- as.numeric(score_mat[j, ])
      lm_res <- fit_standardized_donor_lm(
        df = d_fit,
        score_col = "tf_score",
        group_col = cov_cfg$group_col,
        case_label = cov_cfg$case_label,
        ctrl_label = cov_cfg$ctrl_label,
        covariates = cov_cfg$covariates,
        numeric_cols = cov_cfg$numeric_cols
      )
      tf_rows[[j]] <- data.frame(
        dataset = ds,
        cohort_scope = sc,
        cell_type = ct,
        tf_name = tf,
        tf_family = tf_fams[j],
        inference_mode = "donor_ulm",
        n_cases = as.integer(lm_res$n_cases),
        n_controls = as.integer(lm_res$n_controls),
        n_targets_covered = as.integer(unname(tgt_cov_map[tf])),
        std_effect_or_score = lm_res$std_effect,
        ci_low_95 = lm_res$ci_low_95,
        ci_high_95 = lm_res$ci_high_95,
        pval = lm_res$lm_p,
        fdr = NA_real_,
        tf_mrna_logfc = mrna_lfc[j],
        tf_mrna_fdr = mrna_fdr[j],
        resource_version = coll_ver,
        stringsAsFactors = FALSE
      )
    }
    tf_df <- do.call(rbind, tf_rows)
    tf_df$fdr <- stats::p.adjust(tf_df$pval, method = "BH")
    coll_eff_rows[[length(coll_eff_rows) + 1L]] <- tf_df

    # --- C. Complementary DE-stat ULM (for primary COVID, primary MS Whole_PBMC & broad lineages, GSE137143) ---
    if (!is.null(de_tbl) && sc == "primary" && (ds == "MS_GSE137143" || ct %in% c("Whole_PBMC", CANONICAL_6_POPS))) {
      stat_vec <- sign(as.numeric(de_tbl$logFC)) * -log10(pmax(as.numeric(de_tbl$PValue), 1e-300))
      stat_mat <- matrix(stat_vec, ncol = 1L, dimnames = list(de_tbl$gene_symbol, "de_stat"))
      stat_mat <- stat_mat[is.finite(stat_mat[, 1L]), , drop = FALSE]
      de_ulm <- as.data.frame(decoupleR::run_ulm(
        mat = stat_mat,
        network = coll_net,
        .source = "source",
        .target = "target",
        .mor = "mor",
        .likelihood = "likelihood",
        minsize = MIN_TARGETS
      ))
      de_tfs <- as.character(de_ulm$source)
      de_cov_map <- table(coll_net$source[coll_net$target %in% rownames(stat_mat)])
      m_idx2 <- match(de_tfs, de_tbl$gene_symbol)
      de_tf_df <- data.frame(
        dataset = ds,
        cohort_scope = sc,
        cell_type = ct,
        tf_name = de_tfs,
        tf_family = assign_tf_family(de_tfs),
        inference_mode = "de_stat_ulm_complementary",
        n_cases = as.integer(n_cases),
        n_controls = as.integer(n_controls),
        n_targets_covered = as.integer(unname(de_cov_map[de_tfs])),
        std_effect_or_score = as.numeric(de_ulm$score),
        ci_low_95 = NA_real_,
        ci_high_95 = NA_real_,
        pval = as.numeric(de_ulm$p_value),
        fdr = stats::p.adjust(as.numeric(de_ulm$p_value), method = "BH"),
        tf_mrna_logfc = ifelse(is.na(m_idx2), NA_real_, as.numeric(de_tbl$logFC[m_idx2])),
        tf_mrna_fdr = ifelse(is.na(m_idx2), NA_real_, as.numeric(de_tbl$FDR[m_idx2])),
        resource_version = coll_ver,
        stringsAsFactors = FALSE
      )
      coll_eff_rows[[length(coll_eff_rows) + 1L]] <- de_tf_df
    }

    message(sprintf(
      "[v2_m5] %-18s | %-9s | %-18s: PROGENy_FDR05=%2d/%2d | CollecTRI_donor_FDR05=%3d/%4d",
      ds, sc, ct,
      sum(p_df$lm_fdr < 0.05, na.rm = TRUE), nrow(p_df),
      sum(tf_df$fdr < 0.05, na.rm = TRUE), nrow(tf_df)
    ))
  }

  prog_donor_df <- data.table::rbindlist(prog_donor_rows, use.names = TRUE)
  prog_eff_df <- data.table::rbindlist(prog_eff_rows, use.names = TRUE)
  coll_eff_df <- data.table::rbindlist(coll_eff_rows, use.names = TRUE)

  write_tsv_strict(as.data.frame(prog_donor_df), file.path(results_dir, "v2_m5_progeny_donor_scores.tsv"))
  write_tsv_strict(as.data.frame(prog_eff_df), file.path(results_dir, "v2_m5_progeny_disease_effects.tsv"))
  write_tsv_strict(as.data.frame(coll_eff_df), file.path(results_dir, "v2_m5_collectri_tf_activities.tsv"))

  # Build CollecTRI cross-context summary across ALL tested regulators (donor_ulm)
  donor_only <- as.data.frame(coll_eff_df[coll_eff_df$inference_mode == "donor_ulm", ])
  all_tfs <- sort(unique(donor_only$tf_name))

  lookup_ctx <- function(ds, sc, ct) {
    sub <- donor_only[donor_only$dataset == ds & donor_only$cohort_scope == sc & donor_only$cell_type == ct, , drop = FALSE]
    list(
      eff = stats::setNames(sub$std_effect_or_score, sub$tf_name),
      fdr = stats::setNames(sub$fdr, sub$tf_name)
    )
  }
  lk_cov <- lookup_ctx("COVID19_EMTAB10026", "primary", "Whole_PBMC")
  lk_ms <- lookup_ctx("MS_GSE144744", "primary", "Whole_PBMC")
  lk_cd4 <- lookup_ctx("MS_GSE137143", "primary", "CD4_T")
  lk_cd8 <- lookup_ctx("MS_GSE137143", "primary", "CD8_T")
  lk_cd14 <- lookup_ctx("MS_GSE137143", "primary", "CD14_Mono")

  n_ctx_tested <- as.integer(table(donor_only$tf_name)[all_tfs])
  n_ctx_sig <- as.integer(tapply(!is.na(donor_only$fdr) & donor_only$fdr < 0.05, donor_only$tf_name, sum)[all_tfs])

  cov_e <- unname(lk_cov$eff[all_tfs]); cov_f <- unname(lk_cov$fdr[all_tfs])
  ms_e <- unname(lk_ms$eff[all_tfs]); ms_f <- unname(lk_ms$fdr[all_tfs])
  c4_e <- unname(lk_cd4$eff[all_tfs]); c4_f <- unname(lk_cd4$fdr[all_tfs])
  c8_e <- unname(lk_cd8$eff[all_tfs]); c8_f <- unname(lk_cd8$fdr[all_tfs])
  c14_e <- unname(lk_cd14$eff[all_tfs]); c14_f <- unname(lk_cd14$fdr[all_tfs])

  is_sig <- function(f) !is.na(f) & f < 0.05
  pat <- ifelse(
    is_sig(cov_f) & (is_sig(ms_f) | is_sig(c4_f) | is_sig(c8_f) | is_sig(c14_f)),
    "Multi_cohort_FDR05",
    ifelse(
      is_sig(cov_f) & !(is_sig(ms_f) | is_sig(c4_f) | is_sig(c8_f) | is_sig(c14_f)),
      "COVID_Whole_PBMC_FDR05_Only",
      ifelse(
        is_sig(ms_f) | is_sig(c4_f) | is_sig(c8_f) | is_sig(c14_f),
        "MS_Context_FDR05",
        ifelse(n_ctx_sig > 0L, "Subcluster_or_Lineage_FDR05_Only", "No_Context_FDR05")
      )
    )
  )

  coll_sum_df <- data.frame(
    tf_name = all_tfs,
    tf_family = assign_tf_family(all_tfs),
    n_contexts_tested = n_ctx_tested,
    n_contexts_fdr05 = n_ctx_sig,
    covid_whole_std_effect = cov_e,
    covid_whole_fdr = cov_f,
    ms_primary_whole_std_effect = ms_e,
    ms_primary_whole_fdr = ms_f,
    gse137143_cd4_std_effect = c4_e,
    gse137143_cd4_fdr = c4_f,
    gse137143_cd8_std_effect = c8_e,
    gse137143_cd8_fdr = c8_f,
    gse137143_cd14_std_effect = c14_e,
    gse137143_cd14_fdr = c14_f,
    cross_context_pattern = pat,
    stringsAsFactors = FALSE
  )
  coll_sum_df <- coll_sum_df[order(-coll_sum_df$n_contexts_fdr05, coll_sum_df$covid_whole_fdr, coll_sum_df$tf_name), , drop = FALSE]
  rownames(coll_sum_df) <- NULL
  write_tsv_strict(coll_sum_df, file.path(results_dir, "v2_m5_collectri_summary.tsv"))

  # Curated TF-target regulatory networks
  net_res <- build_curated_networks(coll_net, coll_ver, de_map, as.data.frame(coll_eff_df))
  write_tsv_strict(net_res$nodes, file.path(results_dir, "v2_m5_regulatory_network_nodes.tsv"))
  write_tsv_strict(net_res$edges, file.path(results_dir, "v2_m5_regulatory_network_edges.tsv"))

  # Pathway-TF synthesis table (reads V2-M4 if present, else notes it; we will run M4 before or alongside)
  syn_df <- build_pathway_tf_synthesis(results_dir, as.data.frame(prog_eff_df), as.data.frame(coll_eff_df))
  write_tsv_strict(syn_df, file.path(results_dir, "v2_m5_pathway_tf_synthesis.tsv"))

  message(sprintf(
    "[v2_m5] Complete: PROGENy_scores=%d, PROGENy_eff=%d, CollecTRI_act=%d, CollecTRI_sum=%d, Net_nodes=%d, Net_edges=%d, Synthesis=%d.",
    nrow(prog_donor_df), nrow(prog_eff_df), nrow(coll_eff_df), nrow(coll_sum_df),
    nrow(net_res$nodes), nrow(net_res$edges), nrow(syn_df)
  ))
}

main()
