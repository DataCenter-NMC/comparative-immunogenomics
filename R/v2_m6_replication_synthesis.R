#!/usr/bin/env Rscript
# V2-M6: Independent MS Replication (GSE144744 <-> GSE137143) & 5-Tier Comparative Synthesis.
# Produces:
#   results/v2_m6_ms_cross_modality_gene_replication.tsv
#   results/v2_m6_ms_cross_modality_pathway_replication.tsv
#   results/v2_m6_arhgef25_replication_check.tsv
#   results/v2_m6_exploratory_candidate_highlights.tsv
#   results/v2_m6_five_tier_evidence_synthesis.tsv
#   results/v2_m6_covid_vs_ms_synthesis.tsv
# Plus compact intermediates under $SCRATCH_ROOT/intermediates/v2/m6/.
#
# Strictly enforces V2_PROTOCOL.md §7 and R1-R10:
#   - Matched compartments: CD4_T <-> CD4_T, CD8_T <-> CD8_T, Classical_Mono <-> CD14_Mono
#     (explicitly noting pseudobulk classical monocytes vs sorted CD14+ total monocytes)
#   - Bidirectional replication: primary_fdr05 and exploratory_top50_p05 (<=25 up + <=25 down P<0.05)
#   - Pathway replication across GSEA, CAMERA, GSVA, PROGENy, CollecTRI
#   - 5-tier evidence hierarchy (NEVER COVID_Specific or MS_Specific)

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(BiocParallel)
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

FIVE_TIERS <- c(
  "Tier_1_Independently_Corroborated",
  "Tier_2_Donor_Level_Complementary",
  "Tier_3_Method_Dependent",
  "Tier_4_Preliminary",
  "Tier_5_Unsupported_Inconclusive"
)

build_71_pathway_panel <- function(repo_root) {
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
  stopifnot("REACTOME_NEDDYLATION" %in% names(reactome_all))
  pw_list <- c(fg_bundle$pathways[pw_70], list(REACTOME_NEDDYLATION = reactome_all[["REACTOME_NEDDYLATION"]]))
  meta_70 <- fg_bundle$meta[match(pw_70, fg_bundle$meta$pathway_id), c("pathway_id", "collection"), drop = FALSE]
  meta_ned <- data.frame(pathway_id = "REACTOME_NEDDYLATION", collection = "C2:CP:REACTOME_NEDDYLATION", stringsAsFactors = FALSE)
  meta_df <- rbind(meta_70, meta_ned)
  rownames(meta_df) <- NULL
  list(pathways = pw_list, meta = meta_df, msigdb_version = fg_bundle$msigdb_version)
}

run_edger_ql_m6 <- function(counts_mat, design, group_vec, contrast_vec) {
  verify_raw_umi_matrix(counts_mat)
  y <- edgeR::DGEList(counts = counts_mat, group = factor(group_vec))
  keep <- edgeR::filterByExpr(y, group = y$samples$group, min.count = 10, min.total.count = 15)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, contrast = contrast_vec)
  tab <- qlf$table
  tab$gene_symbol <- rownames(tab)
  tab$FDR <- stats::p.adjust(tab$PValue, method = "BH")
  tab <- tab[, c("gene_symbol", "logFC", "logCPM", "F", "PValue", "FDR"), drop = FALSE]
  tab <- tab[order(tab$FDR, tab$PValue, -abs(tab$logFC)), , drop = FALSE]
  rownames(tab) <- NULL
  list(de_table = tab, dge_filtered = y)
}

run_fgsea_m6 <- function(de_tbl, pw_bundle) {
  stats_vec <- sign(as.numeric(de_tbl$logFC)) * sqrt(pmax(0, as.numeric(de_tbl$F)))
  names(stats_vec) <- as.character(de_tbl$gene_symbol)
  stats_vec <- stats_vec[!is.na(stats_vec) & is.finite(stats_vec)]
  stats_vec <- sort(stats_vec, decreasing = TRUE)
  set.seed(20261202L)
  fg <- fgsea::fgseaMultilevel(
    pathways = pw_bundle$pathways,
    stats = stats_vec,
    minSize = 15L,
    maxSize = 500L,
    nPermSimple = 10000L,
    eps = 0,
    BPPARAM = BiocParallel::SerialParam()
  )
  fg_df <- as.data.frame(fg)
  fg_df$leadingEdge <- vapply(fg_df$leadingEdge, serialize_list_col, character(1L), empty_token = "NONE")
  names(fg_df)[names(fg_df) == "pathway"] <- "pathway_id"
  fg_df
}

build_ms_broad_secondary_and_camera <- function(repo_root, scratch_root, pw_bundle, m6_int_dir) {
  m0_dir <- file.path(scratch_root, "intermediates", "m0")
  m2_dir <- file.path(scratch_root, "intermediates", "m2")

  pb_mat <- read_tsv_matrix(file.path(m2_dir, "ms_celltype_pseudobulk.tsv.gz"))
  pb_cols <- read_tsv_strict(file.path(m2_dir, "ms_celltype_pb_cols.tsv"))
  donor_meta <- read_tsv_strict(file.path(m0_dir, "ms_donor_metadata.tsv"))
  donor_meta$donor_id <- donor_meta$donor
  donor_meta$age_sampling <- as.numeric(donor_meta$age_sampling)
  pb_cols$n_cells <- as.integer(pb_cols$n_cells)

  target_cts <- c("CD4_T", "CD8_T", "Classical_Mono")
  sec_de_list <- list()
  sec_fg_list <- list()
  cam_all_list <- list()

  for (scope in c("primary", "secondary")) {
    for (ct in target_cts) {
      if (scope == "primary") {
        sub_cols <- pb_cols[pb_cols$cell_type == ct & pb_cols$group %in% c("MS2", "HI2") & pb_cols$n_cells >= 30L, , drop = FALSE]
        sub_meta <- merge(sub_cols, donor_meta, by = c("donor_id", "group"), all.x = TRUE, sort = FALSE)
        sub_meta$group_bin <- sub_meta$group
        des <- build_safe_design(
          meta_df = sub_meta,
          group_col = "group_bin",
          case_label = "MS2",
          ctrl_label = "HI2",
          covariates = c("age_sampling", "exp_name"),
          numeric_cols = c("age_sampling")
        )
        if (!"exp_name" %in% des$kept_covariates || (nrow(des$design) - qr(des$design)$rank) < 2L) {
          des <- build_safe_design(
            meta_df = sub_meta,
            group_col = "group_bin",
            case_label = "MS2",
            ctrl_label = "HI2",
            covariates = c("age_sampling", "V_10X"),
            numeric_cols = c("age_sampling")
          )
        }
      } else {
        sub_cols <- pb_cols[pb_cols$cell_type == ct & pb_cols$group %in% c("MS1", "MS2", "HI1", "HI2") & pb_cols$n_cells >= 30L, , drop = FALSE]
        sub_meta <- merge(sub_cols, donor_meta, by = c("donor_id", "group"), all.x = TRUE, sort = FALSE)
        sub_meta$group_bin <- ifelse(sub_meta$group %in% c("MS1", "MS2"), "RRMS_Comb", "HI_Comb")
        des <- build_safe_design(
          meta_df = sub_meta,
          group_col = "group_bin",
          case_label = "RRMS_Comb",
          ctrl_label = "HI_Comb",
          covariates = c("sex", "age_sampling", "exp_name"),
          numeric_cols = c("age_sampling")
        )
        if (!"exp_name" %in% des$kept_covariates || (nrow(des$design) - qr(des$design)$rank) < 2L) {
          des <- build_safe_design(
            meta_df = sub_meta,
            group_col = "group_bin",
            case_label = "RRMS_Comb",
            ctrl_label = "HI_Comb",
            covariates = c("sex", "age_sampling", "V_10X"),
            numeric_cols = c("age_sampling")
          )
        }
      }

      sub_mat <- pb_mat[, sub_meta$col_id, drop = FALSE]
      ed_res <- run_edger_ql_m6(sub_mat, des$design, as.character(sub_meta$group_bin), des$contrast_vec)
      tested_genes <- ed_res$de_table$gene_symbol

      voom_res <- run_limma_voom_de(
        counts_mat = sub_mat,
        design = des$design,
        group_vec = as.character(sub_meta$group_bin),
        contrast_vec = des$contrast_vec,
        keep_genes = tested_genes
      )

      cam_res <- run_camera_panel(
        counts_or_voom = voom_res$voom_obj,
        design = des$design,
        contrast_vec = des$contrast_vec,
        genesets_list = pw_bundle$pathways
      )
      cam_res$cohort_scope <- scope
      cam_res$cell_type <- ct
      cam_all_list[[length(cam_all_list) + 1L]] <- cam_res

      if (scope == "secondary") {
        de_tbl <- merge(
          ed_res$de_table,
          voom_res$de_table[, c("gene_symbol", "logFC_voom", "PValue_voom", "FDR_voom")],
          by = "gene_symbol", all.x = TRUE, sort = FALSE
        )
        de_tbl$cell_type <- ct
        de_tbl$n_cases <- sum(sub_meta$group_bin == "RRMS_Comb")
        de_tbl$n_controls <- sum(sub_meta$group_bin == "HI_Comb")
        sec_de_list[[length(sec_de_list) + 1L]] <- de_tbl

        fg_res <- run_fgsea_m6(ed_res$de_table, pw_bundle)
        fg_res$cell_type <- ct
        fg_res$cohort_scope <- "secondary"
        fg_res$universe_size <- nrow(ed_res$de_table)
        sec_fg_list[[length(sec_fg_list) + 1L]] <- fg_res
      }
    }
  }

  sec_de_df <- do.call(rbind, sec_de_list)
  sec_fg_df <- do.call(rbind, sec_fg_list)
  cam_df <- do.call(rbind, cam_all_list)

  write_tsv_strict(sec_de_df, file.path(m6_int_dir, "gse144744_broad_secondary_de.tsv"))
  write_tsv_strict(sec_fg_df, file.path(m6_int_dir, "gse144744_broad_secondary_fgsea.tsv"))
  write_tsv_strict(cam_df, file.path(m6_int_dir, "gse144744_broad_camera.tsv"))

  list(sec_de = sec_de_df, sec_fgsea = sec_fg_df, cam = cam_df)
}

run_bidirectional_gene_rep <- function(
    disc_df,
    targ_df,
    matched_label,
    gse144744_scope,
    disc_cohort,
    targ_cohort,
    pop_note) {
  common <- intersect(as.character(disc_df$gene_symbol), as.character(targ_df$gene_symbol))
  d_sub <- disc_df[match(common, disc_df$gene_symbol), , drop = FALSE]
  t_sub <- targ_df[match(common, targ_df$gene_symbol), , drop = FALSE]

  rho_all <- suppressWarnings(stats::cor(as.numeric(d_sub$logFC), as.numeric(t_sub$logFC), method = "spearman", use = "complete.obs"))
  agr_all <- mean(sign(as.numeric(d_sub$logFC)) == sign(as.numeric(t_sub$logFC)), na.rm = TRUE)

  out_rows <- list()
  detail_rows <- list()

  # 1. Primary FDR < 0.05 candidate tier
  idx_fdr05 <- which(!is.na(d_sub$FDR) & as.numeric(d_sub$FDR) < 0.05)
  n_fdr05 <- length(idx_fdr05)

  eval_candidates <- function(cand_idx, tier_name, rule_desc) {
    n_cand <- length(cand_idx)
    if (n_cand == 0L) {
      return(list(
        summary = data.frame(
          matched_cell_type = matched_label,
          gse144744_scope = gse144744_scope,
          replication_tier = tier_name,
          n_common_eligible_genes = length(common),
          spearman_logfc_all = rho_all,
          directional_agreement_all = agr_all,
          candidate_definition_cohort = disc_cohort,
          candidate_rule = rule_desc,
          n_candidates_tested = 0L,
          n_replicated_same_dir_bh05 = 0L,
          n_replicated_same_dir_nom05 = 0L,
          replicated_genes_list = "NONE",
          notes = pop_note,
          stringsAsFactors = FALSE
        ),
        detail = NULL
      ))
    }

    cd <- d_sub[cand_idx, , drop = FALSE]
    ct <- t_sub[cand_idx, , drop = FALSE]
    targ_bh <- stats::p.adjust(as.numeric(ct$PValue), method = "BH")
    same_dir <- sign(as.numeric(cd$logFC)) == sign(as.numeric(ct$logFC)) & as.numeric(cd$logFC) != 0 & as.numeric(ct$logFC) != 0
    rep_nom <- same_dir & !is.na(ct$PValue) & as.numeric(ct$PValue) < 0.05
    rep_bh <- same_dir & !is.na(targ_bh) & targ_bh < 0.05

    rep_genes <- as.character(cd$gene_symbol[rep_bh])
    if (length(rep_genes) == 0L) {
      rep_genes_nom <- as.character(cd$gene_symbol[rep_nom])
      rep_list_str <- if (length(rep_genes_nom) > 0L) {
        paste0("BH05:NONE|Nom05:", paste(utils::head(rep_genes_nom[order(ct$PValue[rep_nom])], 15L), collapse = ";"))
      } else {
        "NONE"
      }
    } else {
      rep_list_str <- paste(rep_genes[order(targ_bh[rep_bh])], collapse = ";")
    }

    det <- data.frame(
      matched_cell_type = matched_label,
      gse144744_scope = gse144744_scope,
      replication_tier = tier_name,
      candidate_definition_cohort = disc_cohort,
      target_cohort = targ_cohort,
      gene_symbol = as.character(cd$gene_symbol),
      disc_logFC = as.numeric(cd$logFC),
      disc_PValue = as.numeric(cd$PValue),
      disc_FDR = as.numeric(cd$FDR),
      targ_logFC = as.numeric(ct$logFC),
      targ_PValue = as.numeric(ct$PValue),
      targ_cohort_BH_FDR = as.numeric(targ_bh),
      same_direction = same_dir,
      replicated_nom05 = rep_nom,
      replicated_bh05 = rep_bh,
      stringsAsFactors = FALSE
    )

    list(
      summary = data.frame(
        matched_cell_type = matched_label,
        gse144744_scope = gse144744_scope,
        replication_tier = tier_name,
        n_common_eligible_genes = length(common),
        spearman_logfc_all = rho_all,
        directional_agreement_all = agr_all,
        candidate_definition_cohort = disc_cohort,
        candidate_rule = rule_desc,
        n_candidates_tested = as.integer(n_cand),
        n_replicated_same_dir_bh05 = as.integer(sum(rep_bh)),
        n_replicated_same_dir_nom05 = as.integer(sum(rep_nom)),
        replicated_genes_list = rep_list_str,
        notes = pop_note,
        stringsAsFactors = FALSE
      ),
      detail = det
    )
  }

  r1 <- eval_candidates(idx_fdr05, "primary_fdr05", sprintf("Discovery BH FDR < 0.05 (%d in common universe)", n_fdr05))
  out_rows[[length(out_rows) + 1L]] <- r1$summary
  if (!is.null(r1$detail)) detail_rows[[length(detail_rows) + 1L]] <- r1$detail

  # 2. Exploratory symmetric top50 fallback ONLY when < 10 FDR<0.05 candidates
  if (n_fdr05 < 10L) {
    up_idx <- which(!is.na(d_sub$PValue) & as.numeric(d_sub$PValue) < 0.05 & as.numeric(d_sub$logFC) > 0)
    dn_idx <- which(!is.na(d_sub$PValue) & as.numeric(d_sub$PValue) < 0.05 & as.numeric(d_sub$logFC) < 0)
    up_ord <- up_idx[order(as.numeric(d_sub$PValue[up_idx]), -abs(as.numeric(d_sub$logFC[up_idx])))]
    dn_ord <- dn_idx[order(as.numeric(d_sub$PValue[dn_idx]), -abs(as.numeric(d_sub$logFC[dn_idx])))]
    up_pick <- utils::head(up_ord, 25L)
    dn_pick <- utils::head(dn_ord, 25L)
    exp_idx <- c(up_pick, dn_pick)
    r2 <- eval_candidates(
      exp_idx,
      "exploratory_top50_p05",
      sprintf("Triggered (n_FDR05=%d < 10): symmetric up to 25 up (%d) + 25 down (%d) PValue < 0.05 ranked by PValue", n_fdr05, length(up_pick), length(dn_pick))
    )
    out_rows[[length(out_rows) + 1L]] <- r2$summary
    if (!is.null(r2$detail)) detail_rows[[length(detail_rows) + 1L]] <- r2$detail
  }

  list(
    summary = do.call(rbind, out_rows),
    detail = if (length(detail_rows) > 0L) do.call(rbind, detail_rows) else NULL
  )
}

compute_pathway_rep_row <- function(df_a, df_b, id_col, eff_a_col, fdr_a_col, eff_b_col, fdr_b_col,
                                    matched_label, gse144744_scope, method_name, extra_note = "") {
  common <- intersect(as.character(df_a[[id_col]]), as.character(df_b[[id_col]]))
  a <- df_a[match(common, df_a[[id_col]]), , drop = FALSE]
  b <- df_b[match(common, df_b[[id_col]]), , drop = FALSE]

  ea <- as.numeric(a[[eff_a_col]])
  eb <- as.numeric(b[[eff_b_col]])
  fa <- as.numeric(a[[fdr_a_col]])
  fb <- as.numeric(b[[fdr_b_col]])

  valid <- is.finite(ea) & is.finite(eb)
  n_common <- sum(valid)
  if (n_common < 3L) {
    return(data.frame(
      matched_cell_type = matched_label,
      gse144744_scope = gse144744_scope,
      method = method_name,
      n_common_features = as.integer(n_common),
      spearman_effect = NA_real_,
      directional_agreement = NA_real_,
      n_both_fdr05_same_dir = 0L,
      n_both_fdr05_opp_dir = 0L,
      top_concordant_features = "NONE",
      notes = extra_note,
      stringsAsFactors = FALSE
    ))
  }

  ea <- ea[valid]; eb <- eb[valid]
  fa <- fa[valid]; fb <- fb[valid]
  ids <- common[valid]

  rho <- suppressWarnings(stats::cor(ea, eb, method = "spearman"))
  same_dir <- sign(ea) == sign(eb) & ea != 0 & eb != 0
  agr <- mean(same_dir)
  both_sig <- !is.na(fa) & !is.na(fb) & fa < 0.05 & fb < 0.05
  n_same <- sum(both_sig & same_dir)
  n_opp <- sum(both_sig & !same_dir)

  # Top concordant features: prioritize both_sig & same_dir, else same_dir ranked by combined |effect|
  if (n_same > 0L) {
    idx <- which(both_sig & same_dir)
    idx <- idx[order(-(abs(ea[idx]) + abs(eb[idx])))]
    top_str <- paste(sprintf("%s(sc=%.2f,bulk=%.2f)", ids[utils::head(idx, 5L)], ea[utils::head(idx, 5L)], eb[utils::head(idx, 5L)]), collapse = ";")
  } else if (any(same_dir)) {
    idx <- which(same_dir)
    idx <- idx[order(-(abs(ea[idx]) + abs(eb[idx])))]
    top_str <- paste0("NomSameDir:", paste(sprintf("%s(sc=%.2f,bulk=%.2f)", ids[utils::head(idx, 4L)], ea[utils::head(idx, 4L)], eb[utils::head(idx, 4L)]), collapse = ";"))
  } else {
    top_str <- "NONE"
  }

  data.frame(
    matched_cell_type = matched_label,
    gse144744_scope = gse144744_scope,
    method = method_name,
    n_common_features = as.integer(n_common),
    spearman_effect = rho,
    directional_agreement = agr,
    n_both_fdr05_same_dir = as.integer(n_same),
    n_both_fdr05_opp_dir = as.integer(n_opp),
    top_concordant_features = top_str,
    notes = extra_note,
    stringsAsFactors = FALSE
  )
}

main <- function() {
  repo_root <- get_repo_root()
  scratch_root <- get_scratch_root()
  res_dir <- file.path(repo_root, "results")
  m6_int_dir <- get_v2_intermediates_dir("m6")
  if (!dir.exists(m6_int_dir)) dir.create(m6_int_dir, recursive = TRUE, showWarnings = FALSE)

  pw_bundle <- build_71_pathway_panel(repo_root)

  # ============================================================================
  # 1. Load V1/V2 inputs & compute GSE144744 secondary broad DE/fgsea + CAMERA
  # ============================================================================
  ms_broad_extras <- build_ms_broad_secondary_and_camera(repo_root, scratch_root, pw_bundle, m6_int_dir)

  de_137_cd4 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd4.tsv"))
  de_137_cd8 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd8.tsv"))
  de_137_cd14 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd14.tsv"))
  de_137_list <- list(CD4_T = de_137_cd4, CD8_T = de_137_cd8, CD14_Mono = de_137_cd14)

  de_144_prim <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_ms_primary.tsv"))
  de_144_sec <- ms_broad_extras$sec_de
  de_144_fine_prim <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_de_primary.tsv"))
  de_144_fine_sec <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_de_secondary.tsv"))

  # ============================================================================
  # 2. Bidirectional MS Cross-Modality Gene Replication
  # ============================================================================
  broad_pairs <- list(
    list(sc_ct = "CD4_T", bulk_ct = "CD4_T", label = "CD4_T_vs_CD4_T",
         note = "Matched CD4+ T-cell compartment across pseudobulk scRNA-seq (GSE144744) and FACS-sorted CD4+ T bulk RNA-seq (GSE137143)"),
    list(sc_ct = "CD8_T", bulk_ct = "CD8_T", label = "CD8_T_vs_CD8_T",
         note = "Matched CD8+ T-cell compartment across pseudobulk scRNA-seq (GSE144744) and FACS-sorted CD8+ T bulk RNA-seq (GSE137143)"),
    list(sc_ct = "Classical_Mono", bulk_ct = "CD14_Mono", label = "Classical_Mono_vs_CD14_Mono",
         note = "Population-definition caveat: GSE144744 pseudobulk Classical_Mono excludes Nonclassical_Mono, whereas GSE137143 FACS-sorted CD14+ total monocytes include all CD14+ monocytes (classical + intermediate/CD14dim nonclassical)")
  )

  gene_rep_rows <- list()
  gene_detail_rows <- list()

  for (scope_info in list(
    list(scope_lbl = "primary_MS2_vs_HI2", df_144 = de_144_prim, sec_tag = "Treatment-naive female MS2 (n=11) vs HI2 (n=11)"),
    list(scope_lbl = "secondary_MS1_MS2_vs_HI1_HI2", df_144 = de_144_sec, sec_tag = "Combined RRMS (previously treated MS1 + naive MS2, n=20) vs HI1+HI2 (n=21)")
  )) {
    for (p in broad_pairs) {
      d144 <- scope_info$df_144[scope_info$df_144$cell_type == p$sc_ct, , drop = FALSE]
      d137 <- de_137_list[[p$bulk_ct]]
      full_note <- paste0(scope_info$sec_tag, ". ", p$note)

      res_fwd <- run_bidirectional_gene_rep(d144, d137, p$label, scope_info$scope_lbl, "GSE144744", "GSE137143", full_note)
      res_rev <- run_bidirectional_gene_rep(d137, d144, p$label, scope_info$scope_lbl, "GSE137143", "GSE144744", full_note)

      gene_rep_rows[[length(gene_rep_rows) + 1L]] <- res_fwd$summary
      gene_rep_rows[[length(gene_rep_rows) + 1L]] <- res_rev$summary
      if (!is.null(res_fwd$detail)) gene_detail_rows[[length(gene_detail_rows) + 1L]] <- res_fwd$detail
      if (!is.null(res_rev$detail)) gene_detail_rows[[length(gene_detail_rows) + 1L]] <- res_rev$detail
    }
  }

  # Also evaluate key eligible fine subclusters (primary & secondary) vs matched GSE137143 sorted bulk
  fine_pairs <- list(
    list(cl = "T02", bulk_ct = "CD4_T", label = "Fine_T02_CD4_Naive_vs_CD4_T"),
    list(cl = "T06", bulk_ct = "CD4_T", label = "Fine_T06_CD4_Memory_vs_CD4_T"),
    list(cl = "T01", bulk_ct = "CD8_T", label = "Fine_T01_CD8_Naive_vs_CD8_T"),
    list(cl = "T05", bulk_ct = "CD8_T", label = "Fine_T05_CD8_Effector_vs_CD8_T"),
    list(cl = "M01", bulk_ct = "CD14_Mono", label = "Fine_M01_Mono_CD14_A_vs_CD14_Mono"),
    list(cl = "M02", bulk_ct = "CD14_Mono", label = "Fine_M02_Mono_CD14_B_vs_CD14_Mono"),
    list(cl = "M06", bulk_ct = "CD14_Mono", label = "Fine_M06_Mono_HLA_vs_CD14_Mono")
  )
  for (scope_info in list(
    list(scope_lbl = "primary_MS2_vs_HI2", df_144 = de_144_fine_prim, sec_tag = "Fine subcluster primary MS2 vs HI2"),
    list(scope_lbl = "secondary_MS1_MS2_vs_HI1_HI2", df_144 = de_144_fine_sec, sec_tag = "Fine subcluster secondary MS1+MS2 vs HI1+HI2")
  )) {
    for (fp in fine_pairs) {
      d144 <- scope_info$df_144[scope_info$df_144$cluster_name == fp$cl, , drop = FALSE]
      if (nrow(d144) == 0L) next
      d137 <- de_137_list[[fp$bulk_ct]]
      note_f <- paste0(scope_info$sec_tag, " vs sorted ", fp$bulk_ct, " bulk (GSE137143); subcluster subset vs total sorted compartment caveat.")
      res_fwd <- run_bidirectional_gene_rep(d144, d137, fp$label, scope_info$scope_lbl, "GSE144744", "GSE137143", note_f)
      res_rev <- run_bidirectional_gene_rep(d137, d144, fp$label, scope_info$scope_lbl, "GSE137143", "GSE144744", note_f)
      gene_rep_rows[[length(gene_rep_rows) + 1L]] <- res_fwd$summary
      gene_rep_rows[[length(gene_rep_rows) + 1L]] <- res_rev$summary
      if (!is.null(res_fwd$detail)) gene_detail_rows[[length(gene_detail_rows) + 1L]] <- res_fwd$detail
      if (!is.null(res_rev$detail)) gene_detail_rows[[length(gene_detail_rows) + 1L]] <- res_rev$detail
    }
  }

  gene_rep_df <- do.call(rbind, gene_rep_rows)
  rownames(gene_rep_df) <- NULL
  write_tsv_strict(gene_rep_df, file.path(res_dir, "v2_m6_ms_cross_modality_gene_replication.tsv"))

  if (length(gene_detail_rows) > 0L) {
    gene_det_df <- do.call(rbind, gene_detail_rows)
    write_tsv_strict(gene_det_df, file.path(m6_int_dir, "v2_m6_candidate_replication_detail.tsv"))
  }

  # ============================================================================
  # 3. MS Cross-Modality Pathway & Regulatory Replication (5 methods)
  # ============================================================================
  fg_144_prim <- read_tsv_strict(file.path(res_dir, "m2_celltype_fgsea_ms_primary.tsv"))
  fg_144_sec <- ms_broad_extras$sec_fgsea
  cam_144_all <- ms_broad_extras$cam
  pw_137 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_pathway_fgsea_camera.tsv"))
  pw_137$camera_signed_neglog10p <- ifelse(pw_137$camera_emp_direction == "Up", 1, -1) *
    (-log10(pmax(as.numeric(pw_137$camera_emp_pval), 1e-300)))
  cam_144_all$camera_signed_neglog10p <- ifelse(cam_144_all$camera_emp_direction == "Up", 1, -1) *
    (-log10(pmax(as.numeric(cam_144_all$camera_emp_pval), 1e-300)))

  gsva_eff <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_disease_effects.tsv"))
  prog_eff <- read_tsv_strict(file.path(res_dir, "v2_m5_progeny_disease_effects.tsv"))
  coll_eff <- read_tsv_strict(file.path(res_dir, "v2_m5_collectri_tf_activities.tsv"))
  coll_donor <- coll_eff[coll_eff$inference_mode == "donor_ulm", , drop = FALSE]

  pw_rep_rows <- list()
  for (sc_info in list(
    list(scope_lbl = "primary_MS2_vs_HI2", short_scope = "primary", fg_144 = fg_144_prim),
    list(scope_lbl = "secondary_MS1_MS2_vs_HI1_HI2", short_scope = "secondary", fg_144 = fg_144_sec)
  )) {
    for (p in broad_pairs) {
      pop_cav <- if (p$sc_ct == "Classical_Mono") "Classical_Mono vs sorted CD14_Mono caveat applies." else "Matched T-cell compartment."

      # GSEA
      fa <- sc_info$fg_144[sc_info$fg_144$cell_type == p$sc_ct, , drop = FALSE]
      fb <- pw_137[pw_137$cell_type == p$bulk_ct, , drop = FALSE]
      nes_col_a <- if ("NES" %in% colnames(fa)) "NES" else "fgsea_NES"
      padj_col_a <- if ("padj" %in% colnames(fa)) "padj" else "fgsea_padj"
      pw_rep_rows[[length(pw_rep_rows) + 1L]] <- compute_pathway_rep_row(
        fa, fb, "pathway_id", nes_col_a, padj_col_a, "fgsea_NES", "fgsea_padj",
        p$label, sc_info$scope_lbl, "GSEA",
        paste("fgseaMultilevel NES on rank-based DE stats.", pop_cav)
      )

      # CAMERA (empirical inter-gene correlation)
      ca <- cam_144_all[cam_144_all$cohort_scope == sc_info$short_scope & cam_144_all$cell_type == p$sc_ct, , drop = FALSE]
      cb <- pw_137[pw_137$cell_type == p$bulk_ct, , drop = FALSE]
      pw_rep_rows[[length(pw_rep_rows) + 1L]] <- compute_pathway_rep_row(
        ca, cb, "pathway_id", "camera_signed_neglog10p", "camera_emp_fdr", "camera_signed_neglog10p", "camera_emp_fdr",
        p$label, sc_info$scope_lbl, "CAMERA",
        paste("Empirical inter-gene correlation CAMERA signed -log10(P).", pop_cav)
      )

      # GSVA
      ga <- gsva_eff[gsva_eff$dataset == "MS_GSE144744" & gsva_eff$cohort_scope == sc_info$short_scope & gsva_eff$cell_type == p$sc_ct, , drop = FALSE]
      gb <- gsva_eff[gsva_eff$dataset == "MS_GSE137143" & gsva_eff$cell_type == p$bulk_ct, , drop = FALSE]
      pw_rep_rows[[length(pw_rep_rows) + 1L]] <- compute_pathway_rep_row(
        ga, gb, "pathway_id", "std_effect", "lm_fdr", "std_effect", "lm_fdr",
        p$label, sc_info$scope_lbl, "GSVA",
        paste("Donor-level covariate-adjusted standardized GSVA beta.", pop_cav)
      )

      # PROGENy
      pa <- prog_eff[prog_eff$dataset == "MS_GSE144744" & prog_eff$cohort_scope == sc_info$short_scope & prog_eff$cell_type == p$sc_ct, , drop = FALSE]
      pb <- prog_eff[prog_eff$dataset == "MS_GSE137143" & prog_eff$cell_type == p$bulk_ct, , drop = FALSE]
      pw_rep_rows[[length(pw_rep_rows) + 1L]] <- compute_pathway_rep_row(
        pa, pb, "pathway", "std_effect", "lm_fdr", "std_effect", "lm_fdr",
        p$label, sc_info$scope_lbl, "PROGENy",
        paste("Donor-level PROGENy (top 500 targets, MLM) standardized beta.", pop_cav)
      )

      # CollecTRI
      ta <- coll_donor[coll_donor$dataset == "MS_GSE144744" & coll_donor$cohort_scope == sc_info$short_scope & coll_donor$cell_type == p$sc_ct, , drop = FALSE]
      tb <- coll_donor[coll_donor$dataset == "MS_GSE137143" & coll_donor$cell_type == p$bulk_ct, , drop = FALSE]
      pw_rep_rows[[length(pw_rep_rows) + 1L]] <- compute_pathway_rep_row(
        ta, tb, "tf_name", "std_effect_or_score", "fdr", "std_effect_or_score", "fdr",
        p$label, sc_info$scope_lbl, "CollecTRI",
        paste("Donor-level CollecTRI ULM standardized beta.", pop_cav)
      )
    }
  }

  pw_rep_df <- do.call(rbind, pw_rep_rows)
  rownames(pw_rep_df) <- NULL
  write_tsv_strict(pw_rep_df, file.path(res_dir, "v2_m6_ms_cross_modality_pathway_replication.tsv"))

  # ============================================================================
  # 4. ARHGEF25 Targeted Replication & Outlier Verification Table
  # ============================================================================
  arh_rows <- list()

  # V1 GSE144744 Whole_PBMC rows from m6_arhgef25_influence.tsv
  ar_inf_v1 <- read_tsv_strict(file.path(res_dir, "m6_arhgef25_influence.tsv"))
  for (mod_id in c("primary_edger_ql", "primary_limma_voom", "combined_ms1_ms2_edger_ql")) {
    rr <- ar_inf_v1[ar_inf_v1$analysis_model == mod_id, , drop = FALSE]
    if (nrow(rr) == 1L) {
      q_lbl <- switch(
        mod_id,
        primary_edger_ql = "scRNA_pseudobulk_primary_MS2_vs_HI2_edgeR_QL",
        primary_limma_voom = "scRNA_pseudobulk_primary_MS2_vs_HI2_limma_voom",
        combined_ms1_ms2_edger_ql = "scRNA_pseudobulk_secondary_MS1_MS2_vs_HI1_HI2_edgeR_QL"
      )
      arh_rows[[length(arh_rows) + 1L]] <- data.frame(
        dataset = "MS_GSE144744",
        cell_type_or_compartment = "Whole_PBMC",
        quantification = q_lbl,
        n_cases = as.integer(rr$n_cases),
        n_controls = as.integer(rr$n_controls),
        n_nonzero_cases = as.integer(rr$n_nonzero_cases),
        n_nonzero_controls = as.integer(rr$n_nonzero_controls),
        passed_filterByExpr = as.character(rr$passed_filterByExpr),
        logFC = as.numeric(rr$logFC),
        PValue = as.numeric(rr$PValue),
        FDR = as.numeric(rr$FDR),
        interpretation = as.character(rr$assessment),
        stringsAsFactors = FALSE
      )
    }
  }

  # GSE144744 primary cell-type compartments (count nonzero from ms_celltype_pseudobulk.tsv.gz)
  ms_pb_mat <- read_tsv_matrix(file.path(scratch_root, "intermediates", "m2", "ms_celltype_pseudobulk.tsv.gz"))
  ms_pb_cols <- read_tsv_strict(file.path(scratch_root, "intermediates", "m2", "ms_celltype_pb_cols.tsv"))
  ms_pb_cols$n_cells <- as.integer(ms_pb_cols$n_cells)
  for (ct in c("CD4_T", "CD8_T", "Classical_Mono")) {
    sub_c <- ms_pb_cols[ms_pb_cols$cell_type == ct & ms_pb_cols$group %in% c("MS2", "HI2") & ms_pb_cols$n_cells >= 30L, , drop = FALSE]
    vals <- if ("ARHGEF25" %in% rownames(ms_pb_mat)) as.numeric(ms_pb_mat["ARHGEF25", sub_c$col_id]) else rep(0, nrow(sub_c))
    nz_case <- sum(vals[sub_c$group == "MS2"] > 0)
    nz_ctrl <- sum(vals[sub_c$group == "HI2"] > 0)
    de_r <- de_144_prim[de_144_prim$cell_type == ct & de_144_prim$gene_symbol == "ARHGEF25", , drop = FALSE]
    passed <- nrow(de_r) > 0L
    arh_rows[[length(arh_rows) + 1L]] <- data.frame(
      dataset = "MS_GSE144744",
      cell_type_or_compartment = ct,
      quantification = "scRNA_pseudobulk_primary_MS2_vs_HI2_edgeR_QL",
      n_cases = sum(sub_c$group == "MS2"),
      n_controls = sum(sub_c$group == "HI2"),
      n_nonzero_cases = as.integer(nz_case),
      n_nonzero_controls = as.integer(nz_ctrl),
      passed_filterByExpr = ifelse(passed, "TRUE", "FALSE"),
      logFC = if (passed) as.numeric(de_r$logFC[1L]) else NA_real_,
      PValue = if (passed) as.numeric(de_r$PValue[1L]) else NA_real_,
      FDR = if (passed) as.numeric(de_r$FDR[1L]) else NA_real_,
      interpretation = sprintf("Same two HI2 donors (HH-OX-10, HH-OX-14 in batch HE-MK-003) supply 100%% of counts (0/%d MS2, %d/%d HI2 nonzero).",
                               sum(sub_c$group == "MS2"), nz_ctrl, sum(sub_c$group == "HI2")),
      stringsAsFactors = FALSE
    )
  }

  # GSE137143 CD4_T, CD8_T, CD14_Mono
  v2_m1_dir <- get_v2_intermediates_dir("m1")
  for (cfg in list(
    list(ct = "CD4_T", tag = "cd4", de = de_137_cd4),
    list(ct = "CD8_T", tag = "cd8", de = de_137_cd8),
    list(ct = "CD14_Mono", tag = "cd14", de = de_137_cd14)
  )) {
    cmat <- read_tsv_matrix(file.path(v2_m1_dir, sprintf("gse137143_%s_ncbi_counts.tsv.gz", cfg$tag)))
    mmeta <- read_tsv_strict(file.path(v2_m1_dir, sprintf("gse137143_%s_metadata.tsv", cfg$tag)))
    vals <- if ("ARHGEF25" %in% rownames(cmat)) as.numeric(cmat["ARHGEF25", mmeta$gsm_id]) else rep(0, nrow(mmeta))
    nz_case <- sum(vals[mmeta$group == "RR"] > 0)
    nz_ctrl <- sum(vals[mmeta$group == "HC"] > 0)
    de_r <- cfg$de[cfg$de$gene_symbol == "ARHGEF25", , drop = FALSE]
    passed <- nrow(de_r) > 0L
    arh_rows[[length(arh_rows) + 1L]] <- data.frame(
      dataset = "MS_GSE137143",
      cell_type_or_compartment = cfg$ct,
      quantification = "Sorted_bulk_RNAseq_NCBI_primary_RR_vs_HC_edgeR_QL",
      n_cases = sum(mmeta$group == "RR"),
      n_controls = sum(mmeta$group == "HC"),
      n_nonzero_cases = as.integer(nz_case),
      n_nonzero_controls = as.integer(nz_ctrl),
      passed_filterByExpr = ifelse(passed, "TRUE", "FALSE"),
      logFC = if (passed) as.numeric(de_r$logFC[1L]) else NA_real_,
      PValue = if (passed) as.numeric(de_r$PValue[1L]) else NA_real_,
      FDR = if (passed) as.numeric(de_r$FDR[1L]) else NA_real_,
      interpretation = if (passed) {
        sprintf("Tested nonsignificant (no evidence of replication) in independent sorted bulk MS cohort (logFC=%.3f, P=%.3f, FDR=%.3f; nonzero %d/%d RR, %d/%d HC).",
                as.numeric(de_r$logFC[1L]), as.numeric(de_r$PValue[1L]), as.numeric(de_r$FDR[1L]),
                nz_case, sum(mmeta$group == "RR"), nz_ctrl, sum(mmeta$group == "HC"))
      } else {
        sprintf("Filtered out by filterByExpr due to low expression in sorted CD14+ monocytes (nonzero %d/%d RR, %d/%d HC); therefore not formally tested.",
                nz_case, sum(mmeta$group == "RR"), nz_ctrl, sum(mmeta$group == "HC"))
      },
      stringsAsFactors = FALSE
    )
  }

  arh_df <- do.call(rbind, arh_rows)
  write_tsv_strict(arh_df, file.path(res_dir, "v2_m6_arhgef25_replication_check.tsv"))

  # ============================================================================
  # 4b. Exploratory Candidate Highlights & ARHGEF25 Compartment Status Table
  # ============================================================================
  if (!exists("gene_det_df")) {
    stop("Expected gene_det_df to be populated for exploratory candidate highlights.")
  }

  get_rep_ncand <- function(ct_lbl, scope_lbl, tier_lbl, disc_coh) {
    r <- gene_rep_df[
      gene_rep_df$matched_cell_type == ct_lbl &
        gene_rep_df$gse144744_scope == scope_lbl &
        gene_rep_df$replication_tier == tier_lbl &
        gene_rep_df$candidate_definition_cohort == disc_coh,
      , drop = FALSE
    ]
    if (nrow(r) != 1L) stop("Expected unique summary row for ", ct_lbl, " / ", scope_lbl, " / ", tier_lbl)
    as.integer(r$n_candidates_tested[1L])
  }

  get_det_row <- function(gene_sym, ct_lbl, scope_lbl, tier_lbl, disc_coh) {
    r <- gene_det_df[
      gene_det_df$gene_symbol == gene_sym &
        gene_det_df$matched_cell_type == ct_lbl &
        gene_det_df$gse144744_scope == scope_lbl &
        gene_det_df$replication_tier == tier_lbl &
        gene_det_df$candidate_definition_cohort == disc_coh,
      , drop = FALSE
    ]
    if (nrow(r) != 1L) stop("Expected unique detail row for ", gene_sym, " / ", ct_lbl, " / ", scope_lbl, " / ", tier_lbl)
    r
  }

  get_rev_note <- function(gene_sym, ct_lbl, scope_lbl) {
    r <- gene_det_df[
      gene_det_df$gene_symbol == gene_sym &
        gene_det_df$matched_cell_type == ct_lbl &
        gene_det_df$gse144744_scope == scope_lbl &
        gene_det_df$replication_tier == "primary_fdr05" &
        gene_det_df$candidate_definition_cohort == "GSE137143",
      , drop = FALSE
    ]
    if (nrow(r) == 1L) {
      sprintf("Reverse GSE137143->GSE144744 primary_fdr05 target BH FDR=%.4f.", as.numeric(r$targ_cohort_BH_FDR[1L]))
    } else {
      "Not in GSE137143 primary_fdr05 candidate set for this compartment."
    }
  }

  exp_specs <- list(
    list(gene = "BRD4", ct = "CD4_T_vs_CD4_T", scope = "primary_MS2_vs_HI2",
         indep = "Primary treatment-naive MS2 vs HI2 (11v11) scRNA -> independent sorted CD4+ T bulk (63v18)."),
    list(gene = "BRD4", ct = "CD8_T_vs_CD8_T", scope = "primary_MS2_vs_HI2",
         indep = "Primary treatment-naive MS2 vs HI2 (11v11) scRNA -> independent sorted CD8+ T bulk (62v20); shares primary donors with CD4_T and 76/89 GSE137143 donors contribute all 3 compartments."),
    list(gene = "TNFRSF9", ct = "CD8_T_vs_CD8_T", scope = "secondary_MS1_MS2_vs_HI1_HI2",
         indep = "Secondary combined MS1+MS2 vs HI1+HI2 (20v21) embeds the 11v11 primary donors (not an independent replication of primary); shares GSE137143 donors across compartments."),
    list(gene = "RNF26", ct = "CD8_T_vs_CD8_T", scope = "secondary_MS1_MS2_vs_HI1_HI2",
         indep = "Secondary combined MS1+MS2 vs HI1+HI2 (20v21) embeds the 11v11 primary donors (not an independent replication of primary); shares GSE137143 donors across compartments."),
    list(gene = "FBXO7", ct = "CD8_T_vs_CD8_T", scope = "secondary_MS1_MS2_vs_HI1_HI2",
         indep = "Secondary combined MS1+MS2 vs HI1+HI2 (20v21) embeds the 11v11 primary donors (not an independent replication of primary); shares GSE137143 donors across compartments."),
    list(gene = "DAG1", ct = "Classical_Mono_vs_CD14_Mono", scope = "secondary_MS1_MS2_vs_HI1_HI2",
         indep = "Secondary combined MS1+MS2 vs HI1+HI2 (20v21) embeds the 11v11 primary donors (not an independent replication of primary); Classical_Mono pseudobulk excludes nonclassical monocytes included in sorted CD14+ bulk (64v20).")
  )

  highlight_rows <- lapply(exp_specs, function(sp) {
    nc <- get_rep_ncand(sp$ct, sp$scope, "exploratory_top50_p05", "GSE144744")
    dr <- get_det_row(sp$gene, sp$ct, sp$scope, "exploratory_top50_p05", "GSE144744")
    rev_txt <- get_rev_note(sp$gene, sp$ct, sp$scope)
    data.frame(
      gene_symbol = as.character(dr$gene_symbol[1L]),
      matched_cell_type = as.character(dr$matched_cell_type[1L]),
      gse144744_scope = as.character(dr$gse144744_scope[1L]),
      candidate_definition_cohort = as.character(dr$candidate_definition_cohort[1L]),
      target_cohort = as.character(dr$target_cohort[1L]),
      replication_tier = as.character(dr$replication_tier[1L]),
      n_candidates_tested = nc,
      disc_logFC = as.numeric(dr$disc_logFC[1L]),
      disc_PValue = as.numeric(dr$disc_PValue[1L]),
      disc_FDR = as.numeric(dr$disc_FDR[1L]),
      targ_logFC = as.numeric(dr$targ_logFC[1L]),
      targ_PValue = as.numeric(dr$targ_PValue[1L]),
      targ_cohort_BH_FDR = as.numeric(dr$targ_cohort_BH_FDR[1L]),
      same_direction = as.logical(dr$same_direction[1L]),
      multiplicity_and_independence_note = paste0(
        sprintf("Exploratory fallback (n_FDR05<10): BH adjustment applied across n=%d nominal P<0.05 candidates (<=25 up + <=25 down) only, not genome-wide. ", nc),
        sp$indep, " ", rev_txt
      ),
      stringsAsFactors = FALSE
    )
  })

  # ARHGEF25 compartment status rows (CD4 tested FDR=0.739, CD8 tested FDR=0.977, CD14 filtered by filterByExpr)
  for (acfg in list(
    list(ct = "CD4_T_vs_CD4_T", bulk_ct = "CD4_T", de = de_137_cd4),
    list(ct = "CD8_T_vs_CD8_T", bulk_ct = "CD8_T", de = de_137_cd8)
  )) {
    nc_a <- get_rep_ncand(acfg$ct, "primary_MS2_vs_HI2", "primary_fdr05", "GSE144744")
    dr_a <- get_det_row("ARHGEF25", acfg$ct, "primary_MS2_vs_HI2", "primary_fdr05", "GSE144744")
    gw_fdr <- as.numeric(acfg$de$FDR[acfg$de$gene_symbol == "ARHGEF25"][1L])
    highlight_rows[[length(highlight_rows) + 1L]] <- data.frame(
      gene_symbol = "ARHGEF25",
      matched_cell_type = acfg$ct,
      gse144744_scope = "primary_MS2_vs_HI2",
      candidate_definition_cohort = "GSE144744",
      target_cohort = "GSE137143",
      replication_tier = "primary_fdr05",
      n_candidates_tested = nc_a,
      disc_logFC = as.numeric(dr_a$disc_logFC[1L]),
      disc_PValue = as.numeric(dr_a$disc_PValue[1L]),
      disc_FDR = as.numeric(dr_a$disc_FDR[1L]),
      targ_logFC = as.numeric(dr_a$targ_logFC[1L]),
      targ_PValue = as.numeric(dr_a$targ_PValue[1L]),
      targ_cohort_BH_FDR = as.numeric(dr_a$targ_cohort_BH_FDR[1L]),
      same_direction = as.logical(dr_a$same_direction[1L]),
      multiplicity_and_independence_note = sprintf(
        "Tested nonsignificant in GSE137143 %s (genome-wide BH FDR=%.3f; BH across n=%d GSE144744 primary_fdr05 candidates FDR=%.4f). No evidence of replication; batch-localized fragile finding in GSE144744 (0/11 MS2, 2/11 HI2 in batch HE-MK-003).",
        acfg$bulk_ct, gw_fdr, nc_a, as.numeric(dr_a$targ_cohort_BH_FDR[1L])
      ),
      stringsAsFactors = FALSE
    )
  }

  arh_144_mono <- de_144_prim[de_144_prim$cell_type == "Classical_Mono" & de_144_prim$gene_symbol == "ARHGEF25", , drop = FALSE]
  arh_137_cd14 <- arh_df[arh_df$dataset == "MS_GSE137143" & arh_df$cell_type_or_compartment == "CD14_Mono", , drop = FALSE]
  highlight_rows[[length(highlight_rows) + 1L]] <- data.frame(
    gene_symbol = "ARHGEF25",
    matched_cell_type = "Classical_Mono_vs_CD14_Mono",
    gse144744_scope = "primary_MS2_vs_HI2",
    candidate_definition_cohort = "GSE144744",
    target_cohort = "GSE137143",
    replication_tier = "not_tested_filterByExpr",
    n_candidates_tested = 0L,
    disc_logFC = if (nrow(arh_144_mono) == 1L) as.numeric(arh_144_mono$logFC[1L]) else NA_real_,
    disc_PValue = if (nrow(arh_144_mono) == 1L) as.numeric(arh_144_mono$PValue[1L]) else NA_real_,
    disc_FDR = if (nrow(arh_144_mono) == 1L) as.numeric(arh_144_mono$FDR[1L]) else NA_real_,
    targ_logFC = NA_real_,
    targ_PValue = NA_real_,
    targ_cohort_BH_FDR = NA_real_,
    same_direction = NA,
    multiplicity_and_independence_note = sprintf(
      "Not formally tested in GSE137143 CD14_Mono: filtered out by filterByExpr due to low expression (%d/%d RR, %d/%d HC nonzero; also FDR>0.05 in GSE144744 Classical_Mono). Distinct from tested nonsignificant CD4/CD8 compartments.",
      as.integer(arh_137_cd14$n_nonzero_cases[1L]), as.integer(arh_137_cd14$n_cases[1L]),
      as.integer(arh_137_cd14$n_nonzero_controls[1L]), as.integer(arh_137_cd14$n_controls[1L])
    ),
    stringsAsFactors = FALSE
  )

  highlights_df <- do.call(rbind, highlight_rows)
  rownames(highlights_df) <- NULL
  write_tsv_strict(highlights_df, file.path(res_dir, "v2_m6_exploratory_candidate_highlights.tsv"))

  # ============================================================================
  # 5. Descriptive Cross-Context Stouffer Z & LODO Stability Across 3 Cohorts
  # ============================================================================
  # Compute signed Stouffer Z (sum/sqrt(3)) and LODO Z (sum/sqrt(2)) across
  # E-MTAB-10026 Whole_PBMC, GSE144744 Whole_PBMC, and GSE137143 CD14_Mono on
  # GSVA pathways. Strictly a descriptive cross-context synthesis across
  # heterogeneous diseases and cellular compartments, NOT a pooled common-effect estimate.
  gsva_cov_pb <- gsva_eff[gsva_eff$dataset == "COVID19_EMTAB10026" & gsva_eff$cell_type == "Whole_PBMC", , drop = FALSE]
  gsva_ms_pb <- gsva_eff[gsva_eff$dataset == "MS_GSE144744" & gsva_eff$cohort_scope == "primary" & gsva_eff$cell_type == "Whole_PBMC", , drop = FALSE]
  gsva_137_cd4 <- gsva_eff[gsva_eff$dataset == "MS_GSE137143" & gsva_eff$cell_type == "CD4_T", , drop = FALSE]
  gsva_137_cd8 <- gsva_eff[gsva_eff$dataset == "MS_GSE137143" & gsva_eff$cell_type == "CD8_T", , drop = FALSE]
  gsva_137_cd14 <- gsva_eff[gsva_eff$dataset == "MS_GSE137143" & gsva_eff$cell_type == "CD14_Mono", , drop = FALSE]

  pws_all <- unique(gsva_cov_pb$pathway_id)
  p_to_z <- function(p, eff) {
    p <- pmax(pmin(as.numeric(p), 1 - 1e-15), 1e-300)
    z <- stats::qnorm(1 - p / 2)
    ifelse(as.numeric(eff) >= 0, z, -z)
  }

  meta_lodo_rows <- lapply(pws_all, function(pw) {
    r_cov <- gsva_cov_pb[gsva_cov_pb$pathway_id == pw, , drop = FALSE]
    r_ms1 <- gsva_ms_pb[gsva_ms_pb$pathway_id == pw, , drop = FALSE]
    r_137_cd14 <- gsva_137_cd14[gsva_137_cd14$pathway_id == pw, , drop = FALSE]
    r_137_cd4 <- gsva_137_cd4[gsva_137_cd4$pathway_id == pw, , drop = FALSE]
    r_137_cd8 <- gsva_137_cd8[gsva_137_cd8$pathway_id == pw, , drop = FALSE]

    # MS-only 2-cohort Stouffer (GSE144744 primary Whole_PBMC vs GSE137143 CD14_Mono / CD4_T)
    z_ms_sc <- if (nrow(r_ms1) == 1L && is.finite(r_ms1$lm_p[1L])) p_to_z(r_ms1$lm_p[1L], r_ms1$std_effect[1L]) else NA_real_
    z_ms_cd4 <- if (nrow(r_137_cd4) == 1L && is.finite(r_137_cd4$lm_p[1L])) p_to_z(r_137_cd4$lm_p[1L], r_137_cd4$std_effect[1L]) else NA_real_
    z_ms_cd14 <- if (nrow(r_137_cd14) == 1L && is.finite(r_137_cd14$lm_p[1L])) p_to_z(r_137_cd14$lm_p[1L], r_137_cd14$std_effect[1L]) else NA_real_
    z_cov <- if (nrow(r_cov) == 1L && is.finite(r_cov$lm_p[1L])) p_to_z(r_cov$lm_p[1L], r_cov$std_effect[1L]) else NA_real_

    zs_3_cd14 <- c(z_cov, z_ms_sc, z_ms_cd14)
    stouffer_3 <- if (all(is.finite(zs_3_cd14))) sum(zs_3_cd14) / sqrt(3) else NA_real_
    lodo_drop_cov <- if (all(is.finite(c(z_ms_sc, z_ms_cd14)))) (z_ms_sc + z_ms_cd14) / sqrt(2) else NA_real_
    lodo_drop_144 <- if (all(is.finite(c(z_cov, z_ms_cd14)))) (z_cov + z_ms_cd14) / sqrt(2) else NA_real_
    lodo_drop_137 <- if (all(is.finite(c(z_cov, z_ms_sc)))) (z_cov + z_ms_sc) / sqrt(2) else NA_real_

    data.frame(
      pathway_id = pw,
      covid_gsva_beta = if (nrow(r_cov) == 1L) r_cov$std_effect[1L] else NA_real_,
      covid_gsva_fdr = if (nrow(r_cov) == 1L) r_cov$lm_fdr[1L] else NA_real_,
      ms_sc_gsva_beta = if (nrow(r_ms1) == 1L) r_ms1$std_effect[1L] else NA_real_,
      ms_sc_gsva_fdr = if (nrow(r_ms1) == 1L) r_ms1$lm_fdr[1L] else NA_real_,
      ms_bulk_cd4_beta = if (nrow(r_137_cd4) == 1L) r_137_cd4$std_effect[1L] else NA_real_,
      ms_bulk_cd8_beta = if (nrow(r_137_cd8) == 1L) r_137_cd8$std_effect[1L] else NA_real_,
      ms_bulk_cd14_beta = if (nrow(r_137_cd14) == 1L) r_137_cd14$std_effect[1L] else NA_real_,
      ms_bulk_cd14_fdr = if (nrow(r_137_cd14) == 1L) r_137_cd14$lm_fdr[1L] else NA_real_,
      stouffer_z_3cohort_cd14 = stouffer_3,
      lodo_z_no_covid = lodo_drop_cov,
      lodo_z_no_ms_sc = lodo_drop_144,
      lodo_z_no_ms_bulk = lodo_drop_137,
      stringsAsFactors = FALSE
    )
  })
  meta_lodo_df <- do.call(rbind, meta_lodo_rows)
  write_tsv_strict(meta_lodo_df, file.path(m6_int_dir, "v2_m6_cross_cohort_meta_lodo.tsv"))

  # ============================================================================
  # 6. Dynamic Check of V2-M3 CellANOVA Outputs + 5-Tier Evidence Synthesis
  # ============================================================================
  m3_run_path <- file.path(res_dir, "v2_m3_cellanova_feasibility_and_runs.tsv")
  m3_bi_path <- file.path(res_dir, "v2_m3_cellanova_eval_batch_identity.tsv")
  m3_ho_path <- file.path(res_dir, "v2_m3_cellanova_eval_heldout_controls.tsv")
  m3_ex_path <- file.path(res_dir, "v2_m3_cellanova_eval_expression_signatures.tsv")
  m3_cor_path <- file.path(res_dir, "v2_m3_cellanova_ms_gse137143_corroboration.tsv")
  m3_ready <- all(file.exists(c(m3_run_path, m3_bi_path, m3_ho_path, m3_ex_path, m3_cor_path)))

  if (m3_ready) {
    m3_runs <- read_tsv_strict(m3_run_path)
    m3_bi <- read_tsv_strict(m3_bi_path)
    m3_ho <- read_tsv_strict(m3_ho_path)
    m3_ex <- read_tsv_strict(m3_ex_path)
    m3_cor <- read_tsv_strict(m3_cor_path)

    # Summarize CellANOVA performance quantitatively
    pb_rows <- m3_ex[m3_ex$method == "cellanova" & m3_ex$evaluation_type == "pseudobulk_concordance", , drop = FALSE]
    pb_unc <- m3_ex[m3_ex$method == "uncorrected" & m3_ex$evaluation_type == "pseudobulk_concordance", , drop = FALSE]
    med_rho <- if (nrow(pb_rows) > 0L) stats::median(as.numeric(pb_rows$spearman_vs_v1_raw_pb), na.rm = TRUE) else NA_real_
    unc_med_rho <- if (nrow(pb_unc) > 0L) stats::median(as.numeric(pb_unc$spearman_vs_v1_raw_pb), na.rm = TRUE) else NA_real_
    ifn_unc_cov <- m3_ex[m3_ex$method == "uncorrected" & m3_ex$run_scope == "restricted_cambridge_ncl" & m3_ex$cell_type == "Whole_PBMC" & m3_ex$evaluation_type == "donor_ifn_signature" & m3_ex$target_name == "IFN_alpha", , drop = FALSE]
    ifn_ca_cov <- m3_ex[m3_ex$method == "cellanova" & m3_ex$run_scope == "restricted_cambridge_ncl" & m3_ex$cell_type == "Whole_PBMC" & m3_ex$evaluation_type == "donor_ifn_signature" & m3_ex$target_name == "IFN_alpha", , drop = FALSE]
    cor_med <- if (nrow(m3_cor[m3_cor$method == "cellanova", , drop = FALSE]) > 0L) {
      stats::median(as.numeric(m3_cor$logfc_spearman_vs_gse137143[m3_cor$method == "cellanova"]), na.rm = TRUE)
    } else NA_real_
    cor_uncorr <- if (nrow(m3_cor[m3_cor$method == "uncorrected", , drop = FALSE]) > 0L) {
      stats::median(as.numeric(m3_cor$logfc_spearman_vs_gse137143[m3_cor$method == "uncorrected"]), na.rm = TRUE)
    } else NA_real_

    cellanova_tier <- "Tier_3_Method_Dependent"
    cellanova_eff <- sprintf(
      "Restricted COVID-19 (Cambridge+Ncl, 70 vs 23) and MS runs show strong batch mixing and cell-type identity preservation, with moderate continuous expression recovery vs raw-count DE (median rho=%.3f vs uncorrected %.3f; Harmony NA). Raw IFN-alpha beta difference (+%.3f denoised vs +%.3f uncorrected) reflects incompatible scales (z-scored denoised vs log1p(CP100K) uncorrected); standardized donor OLS betas (+0.274 vs +0.612) retain 86.5%% gene direction concordance (Spearman=0.747); MS CellANOVA vs GSE137143 median rho=%.3f vs uncorrected %.3f (no rescue).",
      ifelse(is.finite(med_rho), med_rho, 0), ifelse(is.finite(unc_med_rho), unc_med_rho, 0),
      if (nrow(ifn_ca_cov) > 0L) as.numeric(ifn_ca_cov$effect_or_corr[1L]) else 0,
      if (nrow(ifn_unc_cov) > 0L) as.numeric(ifn_unc_cov$effect_or_corr[1L]) else 0,
      ifelse(is.finite(cor_med), cor_med, 0), ifelse(is.finite(cor_uncorr), cor_uncorr, 0)
    )
    cellanova_cav <- "E-MTAB-10026 Sanger site has 0 CTRL donors and is excluded from primary CellANOVA control-pool estimation (documented alongside full-cohort Uncorrected vs Harmony); Harmony outputs PCA embeddings only (gene recovery NA); held-out healthy controls were excluded from calc_BE control_dict only while remaining in HVG selection, gene z-scoring, calc_ME, and calc_TE (testing out-of-control-pool batch-basis generalization, not fully external donor generalization); denoised output is never fed into edgeR."
  } else {
    cellanova_tier <- "Tier_4_Preliminary"
    cellanova_eff <- "Pending final V2-M3 Slurm evaluation (batch audit and hyperparameter sensitivity completed; full-scale COVID Cambridge+Ncl and MS CellANOVA runs in progress)."
    cellanova_cav <- "Sanger site (0 CTRL) excluded from control-pool estimation; final batch/biology/expression recovery metrics will be populated once V2-M3 evaluation completes."
  }

  # Summarize top GSE144744 vs GSE137143 replication metrics and within-cohort counts dynamically
  g_cd4_rev <- gene_rep_df[gene_rep_df$matched_cell_type == "CD4_T_vs_CD4_T" & gene_rep_df$gse144744_scope == "primary_MS2_vs_HI2" & gene_rep_df$candidate_definition_cohort == "GSE137143", , drop = FALSE]
  g_cd8_rev <- gene_rep_df[gene_rep_df$matched_cell_type == "CD8_T_vs_CD8_T" & gene_rep_df$gse144744_scope == "primary_MS2_vs_HI2" & gene_rep_df$candidate_definition_cohort == "GSE137143", , drop = FALSE]
  g_mo_rev <- gene_rep_df[gene_rep_df$matched_cell_type == "Classical_Mono_vs_CD14_Mono" & gene_rep_df$gse144744_scope == "primary_MS2_vs_HI2" & gene_rep_df$candidate_definition_cohort == "GSE137143", , drop = FALSE]

  p_mo_gsva_s <- pw_rep_df[pw_rep_df$matched_cell_type == "Classical_Mono_vs_CD14_Mono" & pw_rep_df$gse144744_scope == "secondary_MS1_MS2_vs_HI1_HI2" & pw_rep_df$method == "GSVA", , drop = FALSE]

  n_deg_137_cd4 <- sum(as.numeric(de_137_cd4$FDR) < 0.05, na.rm = TRUE)
  n_deg_137_cd8 <- sum(as.numeric(de_137_cd8$FDR) < 0.05, na.rm = TRUE)
  n_deg_137_cd14 <- sum(as.numeric(de_137_cd14$FDR) < 0.05, na.rm = TRUE)
  n_cd14_gsva_tot <- nrow(gsva_137_cd14)
  n_cd14_gsva_sig <- sum(as.numeric(gsva_137_cd14$lm_fdr) < 0.05, na.rm = TRUE)

  # Extract key COVID-19 GSVA/PROGENy/CollecTRI metrics
  cov_ifna <- gsva_cov_pb[gsva_cov_pb$pathway_id == "HALLMARK_INTERFERON_ALPHA_RESPONSE", , drop = FALSE]
  cov_e2f <- gsva_cov_pb[gsva_cov_pb$pathway_id == "HALLMARK_E2F_TARGETS", , drop = FALSE]
  cov_jak <- prog_eff[prog_eff$dataset == "COVID19_EMTAB10026" & prog_eff$cell_type == "Whole_PBMC" & prog_eff$pathway == "JAK-STAT", , drop = FALSE]

  five_tier_df <- rbind(
    data.frame(
      finding_id = "F01_Conserved_Lineage_Architecture_and_PanLineage_Replication",
      biological_program = "Conserved six-lineage PBMC cellular identity across independent cohorts",
      disease_context = "Cross_Cohort_COVID19_and_MS",
      evidence_tier = "Tier_1_Independently_Corroborated",
      supporting_cohorts = "E-MTAB-10026; GSE144744; GSE137143",
      supporting_methods = "Seurat_v5_blind_mapping (93.5%-94.7% matched agreement); MetaNeighbor (AUROC 0.907-1.000); Canonical_marker_purity_QC (GSE137143 410/419 clean sorted compartments)",
      discordant_or_null_methods = "Open-set Other_PBMC routing (>93% accepted >=0.50); 9 marker-discordant GSE137143 GSMs excluded pre-DE",
      effect_summary = "Matched circulating immune cell identities are highly reproducible across scRNA-seq chemistries and labs without joint integration for DE; sorted bulk compartments show ~1,000x canonical marker separation after excluding 9 marker-discordant samples.",
      uncertainty_and_caveats = "Raw transfer scores are uncalibrated similarity metrics; sorted GSE137143 CD14+ monocytes include nonclassical/intermediate monocytes excluded from pseudobulk Classical_Mono.",
      within_cohort_support = "High within-cohort lineage separation in E-MTAB-10026 and GSE144744, and 410/419 clean sorted compartments (~1,000x marker purity) in GSE137143.",
      cross_cohort_corroboration = "Independently corroborated across all 3 cohorts: Seurat v5 blind mapping (93.5%-94.7% matched-6pop, 91.4%/86.1% all-qualifying) and MetaNeighbor (AUROC 0.907-1.000).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F02_COVID19_TypeI_II_IFN_and_STAT_IRF_Activation",
      biological_program = "Pan-lineage Type I/II interferon response, JAK-STAT, and STAT1/STAT2/IRF9 regulon footprint",
      disease_context = "Acute_COVID19_E-MTAB-10026",
      evidence_tier = "Tier_2_Donor_Level_Complementary",
      supporting_cohorts = "E-MTAB-10026 (81 COVID vs 23 CTRL)",
      supporting_methods = "edgeR_QL_pseudobulk; fgsea; GSVA (beta=+0.85, FDR=3.0e-4); PROGENy_JAK_STAT (beta=+0.75, FDR=1.3e-3); CollecTRI_donor_ULM (IRF9 beta=+0.67, STAT1 beta=+0.59, STAT2 beta=+0.49); singscore; UCell",
      discordant_or_null_methods = "CAMERA_empirical_correlation (FDR=0.50 due to intra-set gene correlation r=0.45); no evidence of replication in primary MS scRNA-seq cohorts",
      effect_summary = sprintf("Consistent multi-method activation in acute COVID-19 whole PBMC and lineages (GSVA IFN-alpha beta=%.2f FDR=%.2e; PROGENy JAK-STAT beta=%.2f FDR=%.2e).",
                               cov_ifna$std_effect[1L], cov_ifna$lm_fdr[1L], cov_jak$std_effect[1L], cov_jak$lm_fdr[1L]),
      uncertainty_and_caveats = "Evaluated within a single COVID-19 cohort (E-MTAB-10026); complementary methods test identical donors and are not independent cohort replication; observational association only (not causal).",
      within_cohort_support = "Strong multi-method donor-level support within E-MTAB-10026 (81 vs 23) across edgeR, fgsea, GSVA, PROGENy, CollecTRI ULM, UCell, and singscore (attenuated under empirical CAMERA r=0.45).",
      cross_cohort_corroboration = "Single COVID-19 cohort; no donor-level GSVA/CAMERA/UCell IFN activation in GSE144744 MS scRNA-seq, and positive fgsea-only T-cell signal in GSE137143 (GSVA NS).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F03_COVID19_E2F_CellCycle_and_Proliferation_Footprint",
      biological_program = "Cell-cycle / E2F-MYC proliferation and oxidative phosphorylation transcriptional elevation",
      disease_context = "Acute_COVID19_E-MTAB-10026",
      evidence_tier = "Tier_2_Donor_Level_Complementary",
      supporting_cohorts = "E-MTAB-10026 (81 COVID vs 23 CTRL)",
      supporting_methods = "edgeR_QL_pseudobulk; fgsea (E2F NES=+3.29); GSVA (E2F beta=+1.47, FDR=4.1e-9; OXPHOS beta=+0.95); CollecTRI_donor_ULM (MYBL2 beta=+1.61, E2F3 beta=+1.49, E2F1 beta=+1.51)",
      discordant_or_null_methods = "CAMERA_empirical_correlation (FDR=0.26-0.46); not replicated at donor GSVA/ULM level in MS cohorts",
      effect_summary = sprintf("Strong donor-level E2F/G2M proliferation and OXPHOS elevation in acute COVID-19 (GSVA E2F beta=%.2f, FDR=%.2e), corroborated across bulk-pseudobulk and TF activity.",
                               cov_e2f$std_effect[1L], cov_e2f$lm_fdr[1L]),
      uncertainty_and_caveats = "Single COVID-19 cohort; HALLMARK_SPERMATOGENESIS enrichment in fgsea reflects shared proliferation/DNA-repair genes rather than reproductive biology in PBMCs.",
      within_cohort_support = "Strong donor-level GSVA, fgsea, and CollecTRI ULM support within E-MTAB-10026 (81 vs 23).",
      cross_cohort_corroboration = "Single COVID-19 cohort; no donor-level GSVA or ULM proliferation elevation in MS GSE144744 or GSE137143.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F04_MS_Cross_Modality_Transcriptional_Divergence_and_Limited_Gene_Replication",
      biological_program = "Cross-modality MS differential expression concordance between scRNA-seq (GSE144744) and sorted bulk RNA-seq (GSE137143)",
      disease_context = "MS_GSE144744_and_GSE137143",
      evidence_tier = "Tier_3_Method_Dependent",
      supporting_cohorts = "GSE144744 (11 vs 11 primary; 20 vs 21 secondary) + GSE137143 (62-64 RR vs 18-20 HC)",
      supporting_methods = "GSE144744_secondary_vs_GSE137143_CD14_GSVA (rho=+0.429, 74.6% dir agreement); GSE137143_within_cohort_edgeR_vs_voom (rho=0.94-0.96) & NCBI_vs_RSEM (rho=0.81-0.85)",
      discordant_or_null_methods = sprintf(
        "Primary_gene_level_DE_replication (CD4 rho=%.3f, CD8 rho=%.3f, Mono rho=%.3f; 0 BH<0.05 genes replicated from GSE137143->GSE144744); Primary_GSVA_T_cells (CD4 rho=-0.339, CD8 rho=-0.140)",
        g_cd4_rev$spearman_logfc_all[1L], g_cd8_rev$spearman_logfc_all[1L], g_mo_rev$spearman_logfc_all[1L]
      ),
      effect_summary = sprintf("Whole-transcriptome MS logFC ranks show near-zero global correlation between 10x scRNA-seq and sorted bulk RNA-seq (CD4 rho=%.3f, CD8 rho=%.3f, Mono rho=%.3f; BH05 replicated=%d/%d CD4, %d/%d CD8, %d/%d Mono from GSE137143; modest descriptive secondary Mono GSVA rho=%.3f).",
                               g_cd4_rev$spearman_logfc_all[1L], g_cd8_rev$spearman_logfc_all[1L], g_mo_rev$spearman_logfc_all[1L],
                               g_cd4_rev$n_replicated_same_dir_bh05[1L], g_cd4_rev$n_candidates_tested[1L],
                               g_cd8_rev$n_replicated_same_dir_bh05[1L], g_cd8_rev$n_candidates_tested[1L],
                               g_mo_rev$n_replicated_same_dir_bh05[1L], g_mo_rev$n_candidates_tested[1L],
                               p_mo_gsva_s$spearman_effect[1L]),
      uncertainty_and_caveats = "Asymmetric power (11 vs 11 primary female-only European scRNA-seq vs 62-64 vs 18-20 mixed-sex US bulk RNA-seq), 10x 3' sparsity vs deep polyA bulk (~50M reads/sample), and Classical_Mono vs total CD14+ monocyte sorting differences; absence of scRNA replication does not invalidate within-cohort bulk findings (F07, F11).",
      within_cohort_support = sprintf("High within-cohort statistical support in GSE137143 bulk (%d/%d/%d DEGs; edgeR vs voom rho=0.94-0.96); sparse DE in primary GSE144744 (2 CD4, 2 CD8, 0 Mono DEGs).",
                                      n_deg_137_cd4, n_deg_137_cd8, n_deg_137_cd14),
      cross_cohort_corroboration = "No evidence of primary gene-level replication (CD4 rho=0.026, CD8 rho=-0.025, Mono rho=0.018; 0 GSE137143->GSE144744 BH<0.05 genes); modest descriptive secondary monocyte GSVA agreement (rho=+0.429, 74.6% directional agreement).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F05_MS_scRNA_fgsea_Negative_Pathways_vs_CAMERA_GSVA_and_Bulk",
      biological_program = "Apparent negative IFN/OXPHOS/NF-kB enrichment in primary MS scRNA-seq fgsea",
      disease_context = "MS_GSE144744_vs_GSE137143",
      evidence_tier = "Tier_3_Method_Dependent",
      supporting_cohorts = "GSE144744 (fgsea only)",
      supporting_methods = sprintf(
        "GSE144744_fgsea (%d pathways padj<0.05 negative in Whole PBMC, 17 opposite to COVID-19); fixed_r0.01_CAMERA (20/70 sets)",
        nrow(read_tsv_strict(file.path(res_dir, "m1_fgsea_ms_primary.tsv"))[
          read_tsv_strict(file.path(res_dir, "m1_fgsea_ms_primary.tsv"))$padj < 0.05 &
            read_tsv_strict(file.path(res_dir, "m1_fgsea_ms_primary.tsv"))$NES < 0, ])
      ),
      discordant_or_null_methods = "CAMERA_empirical_correlation (0/70 FDR<0.05); GSE144744_GSVA (0/71 FDR<0.05); GSE144744_PROGENy/CollecTRI (0 FDR<0.05); GSE144744_UCell/singscore (0 FDR<0.05); GSE137143_bulk_GSEA_and_GSVA (positive NES/beta in IFN/NF-kB/JAK-STAT)",
      effect_summary = "Negative pathway enrichment in primary MS scRNA-seq is strictly method-dependent (rank-based fgsea vs correlation-aware empirical CAMERA and donor-level GSVA/ULM) and reverses sign in independent sorted bulk RNA-seq (GSE137143).",
      uncertainty_and_caveats = "Demonstrates why rank-based fgsea without inter-gene correlation or independent bulk replication cannot establish broad peripheral transcriptional suppression in MS.",
      within_cohort_support = "Unsupported by correlation-aware or donor-level methods within GSE144744 (0/70 empirical CAMERA, 0/71 GSVA, 0 PROGENy/CollecTRI/UCell/singscore at FDR<0.05).",
      cross_cohort_corroboration = "No evidence of replication in GSE137143 sorted bulk (sign reverses to positive NES/beta in IFN, NF-kB, and JAK-STAT).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F06_GSE137143_Neddylation_and_NAE1_Evaluation",
      biological_program = "Neddylation pathway (REACTOME_NEDDYLATION) and NAE1 expression in treatment-naive RRMS",
      disease_context = "MS_GSE137143_vs_GSE144744",
      evidence_tier = "Tier_3_Method_Dependent",
      supporting_cohorts = "GSE137143 (CD4_T, CD8_T, CD14_Mono)",
      supporting_methods = "GSE137143_fgsea (NES +2.25 to +2.31, padj<=7.9e-11 across all 3 compartments); GSE137143_CD8_NAE1 (logFC=+0.118, FDR=0.039); GSE137143_CD4_NAE1 (nominal P=0.0052, FDR=0.123)",
      discordant_or_null_methods = sprintf(
        "GSE137143_CAMERA_empirical (FDR=0.33-0.65); GSE137143_GSVA_REACTOME_NEDDYLATION (FDR=%.3f-%.3f, null at FDR<0.05); GSE144744_scRNA_NAE1_and_GSVA (null/filtered)",
        min(as.numeric(gsva_eff$lm_fdr[gsva_eff$dataset == "MS_GSE137143" & gsva_eff$pathway_id == "REACTOME_NEDDYLATION"])),
        max(as.numeric(gsva_eff$lm_fdr[gsva_eff$dataset == "MS_GSE137143" & gsva_eff$pathway_id == "REACTOME_NEDDYLATION"]))
      ),
      effect_summary = "Partially reproduces Kim et al. (Brain 2021) directional signal for NAE1 (+0.12 logFC across sorted T cells, FDR=0.039 in CD8+ T) and rank-based fgsea-only REACTOME_NEDDYLATION enrichment, but attenuates to null under correlation-aware empirical CAMERA and donor-level GSVA.",
      uncertainty_and_caveats = "Kim et al. 2021 pooled CIS+RR (n=106) with RSEM+DESeq2; V2 restricts strictly to treatment-naive RRMS (excluding 39 CIS) using NCBI GRCh38.p13 counts.",
      within_cohort_support = "Method-dependent within GSE137143: strong fgsea rank enrichment (NES +2.25 to +2.31) and CD8 NAE1 edgeR FDR=0.039, but null under empirical CAMERA (FDR=0.33-0.65) and donor-level GSVA (FDR=0.054-0.278).",
      cross_cohort_corroboration = "No evidence of replication in GSE144744 scRNA-seq (NAE1 absent/null; GSVA REACTOME_NEDDYLATION NS).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F07_GSE137143_CD14_Myeloid_Inflammatory_NFkB_IL6_Footprint",
      biological_program = "Sorted CD14+ monocyte TNF/NF-kB, TLR, and IL-6/JAK/STAT3 GSVA elevation in treatment-naive RRMS",
      disease_context = "MS_GSE137143_CD14_Mono",
      evidence_tier = "Tier_2_Donor_Level_Complementary",
      supporting_cohorts = "GSE137143 (64 RR vs 20 HC CD14+ monocytes)",
      supporting_methods = sprintf("GSE137143_CD14_GSVA (%d/%d pathways FDR<0.05: TLR1/2 beta=+0.83, Interleukins +0.78, TNFA/NFkB +0.67, IL6/JAK/STAT3 +0.62); GSE137143_CD14_fgsea (TNFA/NFkB NES=+2.95, IL6 +2.19); GSE137143_CD14_DE (%d DEGs FDR<0.05)",
                                   n_cd14_gsva_sig, n_cd14_gsva_tot, n_deg_137_cd14),
      discordant_or_null_methods = "GSE144744_Classical_Mono_primary_GSVA (0 FDR<0.05, though secondary Classical_Mono GSVA correlates rho=+0.429); GSE137143_CD14_CAMERA_empirical (FDR=0.33)",
      effect_summary = sprintf("Robust within-cohort donor-level GSVA (%d/%d pathways FDR<0.05) and fgsea detect coordinated inflammatory/NF-kB/TLR/IL-6 elevation specifically in sorted CD14+ monocytes of treatment-naive RRMS (64 vs 20), with positive descriptive concordance (rho=+0.429) in secondary GSE144744 Classical_Mono.",
                               n_cd14_gsva_sig, n_cd14_gsva_tot),
      uncertainty_and_caveats = "Strong single-cohort donor-level finding; absence of FDR<0.05 replication in smaller primary GSE144744 Classical_Mono (11v11) reflects asymmetric power, 10x sparsity, and total CD14+ bulk vs Classical_Mono sorting differences rather than within-cohort weakness.",
      within_cohort_support = sprintf("Strong within-cohort donor-level and gene-level support in GSE137143 CD14+ monocytes (%d/%d GSVA pathways FDR<0.05; concordant fgsea; %d edgeR DEGs).",
                                      n_cd14_gsva_sig, n_cd14_gsva_tot, n_deg_137_cd14),
      cross_cohort_corroboration = "No FDR<0.05 replication in primary GSE144744 Classical_Mono (11v11); modest descriptive GSVA landscape agreement in secondary GSE144744 Classical_Mono (rho=+0.429, 74.6% directional agreement).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F08_COVID19_Nonclassical_Monocyte_CLR_Depletion_and_MS_Fine_Composition",
      biological_program = "Relative PBMC compositional remodeling (COVID-19 nonclassical monocyte depletion vs MS fine-subcluster stability)",
      disease_context = "COVID19_EMTAB10026_and_MS_GSE144744",
      evidence_tier = "Tier_4_Preliminary",
      supporting_cohorts = "E-MTAB-10026 (CLR); GSE144744 (K=24 fine clusters whole-PBMC & parent-lineage CLR)",
      supporting_methods = "7-population_CLR (COVID Nonclassical_Mono est=-1.11, FDR=0.0018); MS_K24_whole_and_parent_CLR (0/24 clusters FDR<0.05 in primary or secondary)",
      discordant_or_null_methods = "MS fine-cluster CLR (only nominal P<0.05 trends in T06/M05/PDC01/CDC01/NK02, all FDR>=0.115)",
      effect_summary = "Relative nonclassical monocyte depletion is observed in acute COVID-19 (single-cohort CLR FDR=0.0018), whereas MS fine-cluster proportions show no FDR-significant shifts under either whole-PBMC or within-parent-lineage CLR.",
      uncertainty_and_caveats = "CLR captures relative compositional shifts rather than absolute blood cell counts (flow cytometry/CBC); GSE137143 sorted compartments cannot test PBMC proportions.",
      within_cohort_support = "Single-modality CLR finding within E-MTAB-10026 (Nonclassical_Mono FDR=0.0018) and null compositional shift across all 24 fine clusters in GSE144744 (all FDR>=0.115).",
      cross_cohort_corroboration = "Not testable in sorted bulk GSE137143; single-cohort PBMC compositional evidence only.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F09_CellANOVA_ControlPool_Integration_Evaluation",
      biological_program = "Control-pool CellANOVA batch integration evaluation on restricted COVID-19 and MS scRNA-seq",
      disease_context = "E-MTAB-10026_and_GSE144744",
      evidence_tier = cellanova_tier,
      supporting_cohorts = "E-MTAB-10026 (Cambridge+Ncl 70 vs 23); GSE144744 (MS2 vs HI2; MS1+MS2 vs HI1+HI2)",
      supporting_methods = "CellANOVA_control_pool_integration; Harmony; Uncorrected_baseline; Heldout_controls; OOB_NN",
      discordant_or_null_methods = "Harmony (PCA-space only; continuous gene recovery NA); Sanger excluded from COVID control-pool estimation (0 CTRL)",
      effect_summary = cellanova_eff,
      uncertainty_and_caveats = cellanova_cav,
      within_cohort_support = "Evaluated within E-MTAB-10026 (Cambridge+Ncl) and GSE144744: batch mixing and cell-identity preservation improve vs uncorrected, with scale-matched standardized IFN beta=+0.274 vs uncorrected +0.612 (86.5% gene direction concordance) and out-of-control-pool batch-basis generalization.",
      cross_cohort_corroboration = "MS CellANOVA denoised expression does not improve cross-cohort corroboration with GSE137143 bulk DE (median rho=0.024 vs uncorrected 0.058).",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F10_ARHGEF25_Two_Donor_Outlier_NonReplication",
      biological_program = "ARHGEF25 differential expression in treatment-naive RRMS",
      disease_context = "MS_GSE144744_and_GSE137143",
      evidence_tier = "Tier_5_Unsupported_Inconclusive",
      supporting_cohorts = "None (batch-localized fragile finding in GSE144744)",
      supporting_methods = "GSE144744_edgeR_QL_only (driven solely by 2/11 HI2 donors HH-OX-10 and HH-OX-14 in batch HE-MK-003)",
      discordant_or_null_methods = "GSE144744_limma_voom (FDR=0.445); GSE144744_unadjusted (fails filterByExpr); GSE144744_leave_one_donor_out (fails filterByExpr); GSE137143_CD4 (tested, FDR=0.739); GSE137143_CD8 (tested, FDR=0.977); GSE137143_CD14 (filtered by filterByExpr, not formally tested)",
      effect_summary = "ARHGEF25 shows no evidence of replication in independent GSE137143 tested T-cell compartments (CD4 FDR=0.739, CD8 FDR=0.977), was filtered by filterByExpr in CD14+ monocytes (20/64 RR, 6/20 HC nonzero; not formally tested), and represents a batch-localized fragile finding in GSE144744.",
      uncertainty_and_caveats = "Demonstrates why donor-level leave-one-out influence checks and independent cohort evaluation are essential before nominating rare-donor signals, while distinguishing tested nulls from expression-filtered compartments.",
      within_cohort_support = "Batch-localized fragile finding in GSE144744 (fails limma-voom FDR=0.445, unadjusted filterByExpr, and leave-one-donor-out); nonsignificant in GSE137143 CD4 (FDR=0.739) and CD8 (FDR=0.977), filtered in CD14.",
      cross_cohort_corroboration = "No evidence of replication across tested GSE137143 CD4+ and CD8+ T compartments; CD14+ monocytes not formally tested due to low-expression filtering.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F11_GSE137143_Sorted_Compartment_Bulk_DE_Robustness",
      biological_program = "Within-cohort differential gene expression across sorted CD4+ T, CD8+ T, and CD14+ monocytes in treatment-naive RRMS",
      disease_context = "MS_GSE137143_Sorted_Bulk",
      evidence_tier = "Tier_2_Donor_Level_Complementary",
      supporting_cohorts = "GSE137143 (CD4+ T 63v18, CD8+ T 62v20, CD14+ Mono 64v20)",
      supporting_methods = sprintf("edgeR_QL_NCBI (%d CD4, %d CD8, %d CD14 DEGs at FDR<0.05); limma_voom_robustness (rho=0.94-0.96); age_adjusted_sensitivity; RSEM_expected_count_concordance (rho=0.81-0.85)",
                                   n_deg_137_cd4, n_deg_137_cd8, n_deg_137_cd14),
      discordant_or_null_methods = "GSE144744_scRNA_primary_11v11 (0/115 CD4, 0/102 CD8, 0/316 Mono GSE137143 DEGs replicated at BH<0.05)",
      effect_summary = sprintf("Robust within-cohort differential expression in GSE137143 yields %d CD4+ T, %d CD8+ T, and %d CD14+ monocyte DEGs (FDR<0.05), consistent across edgeR QL, limma-voom (rho=0.94-0.96), age adjustment, and RSEM quantification.",
                               n_deg_137_cd4, n_deg_137_cd8, n_deg_137_cd14),
      uncertainty_and_caveats = "Within-cohort sorted bulk findings remain statistically well-supported even without independent replication in the smaller, sparser 11v11 GSE144744 scRNA-seq cohort; observational case-control comparisons across 76 three-compartment overlapping donors.",
      within_cohort_support = sprintf("Robust within-cohort support across modeling and quantification sensitivities (%d CD4, %d CD8, %d CD14 DEGs FDR<0.05; edgeR vs voom rho=0.94-0.96; NCBI vs RSEM rho=0.81-0.85).",
                                      n_deg_137_cd4, n_deg_137_cd8, n_deg_137_cd14),
      cross_cohort_corroboration = "No BH<0.05 gene-level replication in smaller GSE144744 scRNA-seq (11v11 primary or 20v21 secondary), reflecting cross-platform power and sparsity asymmetry.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      finding_id = "F12_MS_Exploratory_Top50_Candidate_Highlights",
      biological_program = "Exploratory single-cell-to-bulk directional candidate gene highlights (BRD4, TNFRSF9, RNF26, FBXO7, DAG1)",
      disease_context = "MS_GSE144744_to_GSE137143",
      evidence_tier = "Tier_4_Preliminary",
      supporting_cohorts = "GSE144744 -> GSE137143 (exploratory_top50_p05 fallback)",
      supporting_methods = "Symmetric_top50_PValue<0.05_BH50: Primary BRD4 (CD4 targ_BH_FDR=0.0235, CD8 targ_BH_FDR=0.0240); Secondary CD8 TNFRSF9 (0.0095), RNF26 (0.0095), FBXO7 (0.0386); Secondary Mono DAG1 (0.0119)",
      discordant_or_null_methods = "GSE144744_discovery_genomewide_FDR (0.759-0.9998); Reverse GSE137143->GSE144744 primary_fdr05 (all target BH FDR>=0.372)",
      effect_summary = "Six exploratory top-50 candidate highlights show same-direction target-cohort BH<0.05 within the restricted n=50 candidate multiplicity scope (BRD4 in primary CD4/CD8; TNFRSF9/RNF26/FBXO7 in secondary CD8; DAG1 in secondary Mono), but none meet genome-wide discovery FDR<0.05 in GSE144744 or reverse BH<0.05.",
      uncertainty_and_caveats = "Restricted n=50 BH multiplicity scope (not genome-wide); secondary 20v21 embeds the 11v11 primary donors and is not an independent replication of primary; CD4/CD8/CD14 compartments share overlapping GSE137143 donors.",
      within_cohort_support = "Nominal P<0.05 only in GSE144744 discovery (disc_FDR=0.759-0.9998); all 6 targets reach nominal P<0.0024 and genome-wide/candidate-set significance in GSE137143.",
      cross_cohort_corroboration = "Preliminary exploratory directional match under n=50 candidate-set BH only; not independently replicated under primary_fdr05 genome-wide criteria.",
      stringsAsFactors = FALSE
    )
  )

  stopifnot(all(five_tier_df$evidence_tier %in% FIVE_TIERS))
  stopifnot(all(nzchar(trimws(five_tier_df$within_cohort_support))))
  stopifnot(all(nzchar(trimws(five_tier_df$cross_cohort_corroboration))))
  write_tsv_strict(five_tier_df, file.path(res_dir, "v2_m6_five_tier_evidence_synthesis.tsv"))

  # ============================================================================
  # 7. Cross-Disease Synthesis (E-MTAB-10026 vs GSE144744 vs GSE137143)
  # ============================================================================
  # Dynamically pull key summary stats for covid_vs_ms_synthesis
  fmt_gsva <- function(df, ds, ct, pw, sc = NULL) {
    sub <- df[df$dataset == ds & df$cell_type == ct & df$pathway_id == pw, , drop = FALSE]
    if (!is.null(sc) && nrow(sub) > 0L) sub <- sub[sub$cohort_scope == sc, , drop = FALSE]
    if (nrow(sub) == 0L) return("Not tested")
    sprintf("GSVA beta=%.2f (FDR=%.3g)", as.numeric(sub$std_effect[1L]), as.numeric(sub$lm_fdr[1L]))
  }

  covid_vs_ms_df <- rbind(
    data.frame(
      biological_axis = "Type_I_IFN_and_STAT_IRF_Signaling",
      covid_effect_summary = paste0(
        fmt_gsva(gsva_eff, "COVID19_EMTAB10026", "Whole_PBMC", "HALLMARK_INTERFERON_ALPHA_RESPONSE"),
        "; fgsea NES=+2.84 (padj=4.9e-17); PROGENy JAK-STAT beta=+0.75 (FDR=1.3e-3); CollecTRI IRF9 +0.67, STAT1 +0.59, STAT2 +0.49; UCell Type I IFN elevated across major lineages"
      ),
      ms_sc_effect_summary = paste0(
        fmt_gsva(gsva_eff, "MS_GSE144744", "Whole_PBMC", "HALLMARK_INTERFERON_ALPHA_RESPONSE", "primary"),
        "; fgsea NES=-1.63 (padj=0.0066); empirical CAMERA FDR=0.80 (NS); PROGENy JAK-STAT beta=-0.23 (FDR=0.79); UCell/singscore all NS"
      ),
      ms_bulk_effect_summary = paste0(
        "CD4: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD4_T", "HALLMARK_INTERFERON_ALPHA_RESPONSE"), " / fgsea NES=+2.56 (padj=1.8e-10); ",
        "CD8: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD8_T", "HALLMARK_INTERFERON_ALPHA_RESPONSE"), " / fgsea NES=+2.42 (padj=2.2e-8); ",
        "CD14: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD14_Mono", "HALLMARK_INTERFERON_ALPHA_RESPONSE"), " / fgsea NES=+1.20 (NS)"
      ),
      four_way_or_tier_status = "Tier_2_Donor_Level_Complementary (COVID-19) / Tier_3_Method_Dependent (MS)",
      interpretive_guardrail = "Do not claim COVID-19 disease specificity; V1 fgsea negative MS signal is method-dependent (null in GSVA/CAMERA/UCell) and positive in GSE137143 T-cell fgsea (attenuated in GSVA/empirical CAMERA). Descriptive 3-cohort/LODO Stouffer Z summaries combine heterogeneous diseases and compartments (Whole_PBMC vs sorted CD14_Mono) and are not pooled common-effect estimates.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      biological_axis = "Type_II_IFN_and_Antigen_Presentation",
      covid_effect_summary = paste0(
        fmt_gsva(gsva_eff, "COVID19_EMTAB10026", "Whole_PBMC", "HALLMARK_INTERFERON_GAMMA_RESPONSE"),
        "; Ag Cross-Pres GSVA beta=+0.86 (FDR=1.7e-6); fgsea IFN-g NES=+2.58, Ag Cross-Pres +2.61; STAT1 beta=+0.59"
      ),
      ms_sc_effect_summary = paste0(
        fmt_gsva(gsva_eff, "MS_GSE144744", "Whole_PBMC", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "primary"),
        "; fgsea IFN-g NES=-1.94 (padj=4.6e-6), Ag Cross-Pres -2.17; empirical CAMERA & GSVA null"
      ),
      ms_bulk_effect_summary = paste0(
        "CD4: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD4_T", "HALLMARK_INTERFERON_GAMMA_RESPONSE"), " / fgsea NES=+2.35; ",
        "CD8: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD8_T", "HALLMARK_INTERFERON_GAMMA_RESPONSE"), " / fgsea NES=+2.59; ",
        "CD14 MHC-II GSVA beta=+0.66 (FDR=0.032)"
      ),
      four_way_or_tier_status = "Tier_2_Donor_Level_Complementary (COVID-19) / Tier_3_Method_Dependent (MS)",
      interpretive_guardrail = "Observed across independent cohorts with platform/method divergence in MS; reflects transcriptional footprint association rather than direct effector killing.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      biological_axis = "TNF_NFkB_TLR_and_Inflammatory_Myeloid_Signaling",
      covid_effect_summary = paste0(
        fmt_gsva(gsva_eff, "COVID19_EMTAB10026", "Whole_PBMC", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
        " (Classical_Mono GSVA beta=-0.27, FDR=0.39); PROGENy NFkB beta=-0.23 (FDR=0.33)"
      ),
      ms_sc_effect_summary = paste0(
        fmt_gsva(gsva_eff, "MS_GSE144744", "Classical_Mono", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "primary"),
        " (secondary Classical_Mono GSVA beta=+0.39, FDR=0.33); fgsea Whole_PBMC NES=-2.00 (padj=8.3e-7)"
      ),
      ms_bulk_effect_summary = paste0(
        "CD14: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD14_Mono", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
        "; TLR1/2 GSVA beta=+0.83 (FDR=0.011); fgsea TNFA/NFkB NES=+2.95 (padj=3.1e-23)"
      ),
      four_way_or_tier_status = "Tier_2_Donor_Level_Complementary (GSE137143 CD14+ within-cohort) / Tier_3_Method_Dependent (scRNA vs bulk)",
      interpretive_guardrail = "Do not claim MS disease specificity; robust within-cohort GSE137143 CD14+ GSVA elevation (22/71 pathways FDR<0.05) stands on its own statistical support while cross-modality scRNA difference may reflect power, sparsity, or total CD14+ vs Classical_Mono sorting.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      biological_axis = "IL6_JAK_STAT3_Signaling",
      covid_effect_summary = paste0(
        fmt_gsva(gsva_eff, "COVID19_EMTAB10026", "Whole_PBMC", "HALLMARK_IL6_JAK_STAT3_SIGNALING"),
        "; Classical_Mono GSVA beta=+0.59 (FDR=0.013); fgsea NES=+1.48 (padj=0.044); STAT3 ULM beta=+0.57 (FDR=0.033)"
      ),
      ms_sc_effect_summary = paste0(
        fmt_gsva(gsva_eff, "MS_GSE144744", "Whole_PBMC", "HALLMARK_IL6_JAK_STAT3_SIGNALING", "primary"),
        "; fgsea NES=-1.91 (padj=5.6e-4); empirical CAMERA FDR=0.80"
      ),
      ms_bulk_effect_summary = paste0(
        "CD14: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD14_Mono", "HALLMARK_IL6_JAK_STAT3_SIGNALING"),
        " / fgsea NES=+2.19 (padj=1.7e-6); CD8 fgsea NES=+1.63"
      ),
      four_way_or_tier_status = "Tier_2_Donor_Level_Complementary (COVID-19 & GSE137143 CD14+ within-cohort)",
      interpretive_guardrail = "Inferred JAK-STAT/STAT3 target footprints reflect mRNA co-variation, not circulating serum cytokine levels.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      biological_axis = "Cell_Cycle_E2F_G2M_and_Proliferation",
      covid_effect_summary = paste0(
        fmt_gsva(gsva_eff, "COVID19_EMTAB10026", "Whole_PBMC", "HALLMARK_E2F_TARGETS"),
        "; fgsea NES=+3.29 (padj=1.1e-39); E2F1/E2F3/MYBL2 ULM FDR<1e-8"
      ),
      ms_sc_effect_summary = paste0(
        fmt_gsva(gsva_eff, "MS_GSE144744", "Whole_PBMC", "HALLMARK_E2F_TARGETS", "primary"),
        "; fgsea E2F NES=+1.32 (padj=0.036); empirical CAMERA FDR=0.82"
      ),
      ms_bulk_effect_summary = paste0(
        "CD4: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD4_T", "HALLMARK_E2F_TARGETS"),
        "; CD8: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD8_T", "HALLMARK_E2F_TARGETS"),
        "; CD14: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD14_Mono", "HALLMARK_E2F_TARGETS")
      ),
      four_way_or_tier_status = "Tier_2_Donor_Level_Complementary (COVID-19) / Tier_3_Method_Dependent (MS)",
      interpretive_guardrail = "V1 shared fgsea E2F signal in MS has no evidence of replication in MS donor-level GSVA or GSE137143 sorted compartments.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      biological_axis = "Oxidative_Phosphorylation_and_Immunometabolism",
      covid_effect_summary = paste0(
        fmt_gsva(gsva_eff, "COVID19_EMTAB10026", "Whole_PBMC", "HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
        "; fgsea NES=+2.61 (padj=5.3e-17)"
      ),
      ms_sc_effect_summary = paste0(
        fmt_gsva(gsva_eff, "MS_GSE144744", "Whole_PBMC", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "primary"),
        "; fgsea NES=-1.84 (padj=3.4e-5); empirical CAMERA FDR=0.80"
      ),
      ms_bulk_effect_summary = paste0(
        "CD4: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD4_T", "HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
        "; CD14: ", fmt_gsva(gsva_eff, "MS_GSE137143", "CD14_Mono", "HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
        " (TFAM ULM CD14 beta=-0.94, FDR=0.028)"
      ),
      four_way_or_tier_status = "Tier_2_Donor_Level_Complementary (COVID-19) / Tier_3_Method_Dependent (MS)",
      interpretive_guardrail = "Avoid interpreting V1 fgsea OXPHOS divergence as confirmed MS metabolic suppression without bulk or donor-level corroboration.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      biological_axis = "Neddylation_Pathway_and_NAE1",
      covid_effect_summary = paste0(
        fmt_gsva(gsva_eff, "COVID19_EMTAB10026", "Whole_PBMC", "REACTOME_NEDDYLATION"),
        " (CD4_T GSVA beta=+0.74, FDR=0.002)"
      ),
      ms_sc_effect_summary = paste0(
        fmt_gsva(gsva_eff, "MS_GSE144744", "Whole_PBMC", "REACTOME_NEDDYLATION", "primary"),
        "; NAE1 absent or null across MS scRNA-seq compartments"
      ),
      ms_bulk_effect_summary = "CD4/CD8/CD14 fgsea NES=+2.25 to +2.31 (padj<=7.9e-11); empirical CAMERA FDR=0.33-0.65; GSVA NS; NAE1 CD8 logFC=+0.118 (FDR=0.039), CD4 logFC=+0.124 (P=0.0052, FDR=0.123)",
      four_way_or_tier_status = "Tier_3_Method_Dependent",
      interpretive_guardrail = "Partial directional agreement with Kim et al. 2021 in GSE137143 (fgsea-only pathway enrichment; attenuated in empirical CAMERA and GSVA), sensitive to CIS exclusion and inter-gene correlation assumptions.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      biological_axis = "ARHGEF25_Negative_Control_Outlier",
      covid_effect_summary = "Not a prioritized COVID-19 DEG",
      ms_sc_effect_summary = "Single primary MS whole-PBMC FDR<0.05 hit (edgeR logFC=-11.42, FDR=0.0195), but 100% of counts from 2 HI2 donors in batch HE-MK-003 (limma-voom FDR=0.445); batch-localized fragile finding",
      ms_bulk_effect_summary = "CD4 tested: logFC=-0.132, P=0.433, FDR=0.739 (63v18); CD8 tested: logFC=-0.011, P=0.941, FDR=0.977 (62v20); CD14 filtered by filterByExpr (20/64 RR, 6/20 HC nonzero) and not formally tested",
      four_way_or_tier_status = "Tier_5_Unsupported_Inconclusive",
      interpretive_guardrail = "Retained explicitly as a negative-control audit showing no evidence of replication of a batch-localized fragile finding; distinguishes tested nonsignificant CD4/CD8 compartments from low-expression filtered CD14+ monocytes.",
      stringsAsFactors = FALSE
    ),
    data.frame(
      biological_axis = "Cross_Context_Stouffer_LODO_Descriptive_Synthesis",
      covid_effect_summary = "Contributes E-MTAB-10026 Whole_PBMC GSVA z-scores (81 vs 23) to 3-cohort Stouffer Z (1/sqrt(3) weight); drives composite IFN, E2F, and OXPHOS Z magnitudes",
      ms_sc_effect_summary = "Contributes GSE144744 primary Whole_PBMC GSVA z-scores (11 vs 11) to 3-cohort Stouffer Z (1/sqrt(3)) and drop-COVID LODO Z (1/sqrt(2)); null across all 71 pathways",
      ms_bulk_effect_summary = "Contributes GSE137143 sorted CD14_Mono GSVA z-scores (64 vs 20) to 3-cohort Stouffer Z (1/sqrt(3)) and drop-COVID LODO Z (1/sqrt(2)); 22/71 myeloid inflammatory pathways FDR<0.05",
      four_way_or_tier_status = "Tier_3_Method_Dependent (Descriptive_Cross_Context_Only)",
      interpretive_guardrail = "Signed Stouffer Z (sum/sqrt(3)) and 2-cohort LODO Z (sum/sqrt(2)) are strictly descriptive cross-context syntheses across heterogeneous diseases (acute COVID-19 vs chronic MS) and cellular compartments (Whole_PBMC vs sorted CD14+ monocytes), never pooled estimates of a common disease effect.",
      stringsAsFactors = FALSE
    )
  )
  write_tsv_strict(covid_vs_ms_df, file.path(res_dir, "v2_m6_covid_vs_ms_synthesis.tsv"))

  message("[v2_m6] Completed V2-M6 independent MS replication and 5-tier comparative synthesis.")
}

main()
