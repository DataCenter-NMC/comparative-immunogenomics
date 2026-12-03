#!/usr/bin/env Rscript
# V2-M7: Nature-Family Scientific Figure Redesign & Complete Supplementary Atlas.
# Uses R/common/v2_plot_theme.R (7.40 in / 188 mm width, 1:1 display typography,
# colorblind-safe palettes, PDF + SVG + 400 DPI PNG exports).
#
# Main figures (figures/v2_main/):
#   fig1_v2_study_design_three_cohorts.{pdf,svg,png}
#   fig2_v2_cellular_responses_ms_fine.{pdf,svg,png}
#   fig3_v2_ms_cross_modality_replication.{pdf,svg,png}
#   fig4_v2_pathway_landscapes_gsva_progeny.{pdf,svg,png}
#   fig5_v2_cross_cohort_replicability_ucell.{pdf,svg,png}
#   fig6_v2_cellanova_recovery_evaluation.{pdf,svg,png} (or moved to v2_supplementary/cellanova/ per R9)
#   fig7_v2_tf_activity_regulatory_networks.{pdf,svg,png}
#
# Hierarchical supplementary figures (figures/v2_supplementary/<topic>/):
#   gse137143_qc/, ms_fine/, gsva_multimethod/, decoupler/, replication/, v1_preserved/, cellanova/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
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
source(file.path(script_dir, "common", "v2_plot_theme.R"))

repo_root <- get_repo_root()
scratch_root <- get_scratch_root()
res_dir <- file.path(repo_root, "results")
fig_main_dir <- file.path(repo_root, "figures", "v2_main")
fig_supp_dir <- file.path(repo_root, "figures", "v2_supplementary")

if (!dir.exists(fig_main_dir)) dir.create(fig_main_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(fig_supp_dir)) dir.create(fig_supp_dir, recursive = TRUE, showWarnings = FALSE)

PAL_LINEAGE <- c(
  PAL_CELLTYPE,
  "CD4_T" = "#2B6CB0",
  "CD8_T" = "#63B3ED",
  "B" = "#2F855A",
  "NK" = "#B83280",
  "Classical_Mono" = "#DD6B20",
  "Nonclassical_Mono" = "#9C4221",
  "Other_PBMC" = "#94A3B8"
)

read_gz_tsv <- function(p) {
  data.table::fread(
    cmd = paste("gzip -dc", shQuote(p)),
    sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE
  )
}

clean_pathway_short <- function(x) {
  mp <- c(
    HALLMARK_INTERFERON_ALPHA_RESPONSE = "IFN-alpha response (H)",
    HALLMARK_INTERFERON_GAMMA_RESPONSE = "IFN-gamma response (H)",
    REACTOME_INTERFERON_SIGNALING = "Interferon signaling (R)",
    REACTOME_INTERFERON_ALPHA_BETA_SIGNALING = "IFN-alpha/beta signaling (R)",
    REACTOME_INTERFERON_GAMMA_SIGNALING = "IFN-gamma signaling (R)",
    HALLMARK_INFLAMMATORY_RESPONSE = "Inflammatory response (H)",
    REACTOME_SIGNALING_BY_INTERLEUKINS = "Interleukin signaling (R)",
    HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNF / NF-kB signaling (H)",
    REACTOME_TNFR1_INDUCED_NF_KAPPA_B_SIGNALING_PATHWAY = "TNFR1 NF-kB signaling (R)",
    REACTOME_TNFR2_NON_CANONICAL_NF_KB_PATHWAY = "TNFR2 non-canon. NF-kB (R)",
    HALLMARK_IL6_JAK_STAT3_SIGNALING = "IL-6 / JAK / STAT3 (H)",
    HALLMARK_IL2_STAT5_SIGNALING = "IL-2 / STAT5 signaling (H)",
    REACTOME_TOLL_LIKE_RECEPTOR_CASCADES = "TLR cascades (R)",
    REACTOME_TOLL_LIKE_RECEPTOR_TLR1_TLR2_CASCADE = "TLR1/TLR2 cascade (R)",
    REACTOME_TOLL_LIKE_RECEPTOR_9_TLR9_CASCADE = "TLR9 cascade (R)",
    REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION = "Ag cross-presentation (R)",
    REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION = "MHC-II Ag presentation (R)",
    REACTOME_TCR_SIGNALING = "TCR signaling (R)",
    REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR = "BCR signaling (R)",
    HALLMARK_E2F_TARGETS = "E2F targets (H)",
    HALLMARK_G2M_CHECKPOINT = "G2M checkpoint (H)",
    HALLMARK_MYC_TARGETS_V1 = "MYC targets v1 (H)",
    HALLMARK_MTORC1_SIGNALING = "mTORC1 signaling (H)",
    HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Oxidative phos. (H)",
    HALLMARK_GLYCOLYSIS = "Glycolysis (H)",
    REACTOME_NEUTROPHIL_DEGRANULATION = "Neutrophil degran. (R)",
    REACTOME_NEDDYLATION = "Neddylation (R)",
    HALLMARK_SPERMATOGENESIS = "Spermatogenesis set* (H)",
    HALLMARK_HYPOXIA = "Hypoxia (H)",
    HALLMARK_COMPLEMENT = "Complement (H)",
    HALLMARK_TGF_BETA_SIGNALING = "TGF-beta signaling (H)",
    HALLMARK_PI3K_AKT_MTOR_SIGNALING = "PI3K / AKT / mTOR (H)",
    HALLMARK_APOPTOSIS = "Apoptosis (H)"
  )
  out <- unname(mp[as.character(x)])
  ifelse(is.na(out), gsub("_", " ", sub("^(HALLMARK|REACTOME)_", "", as.character(x))), out)
}

# ==============================================================================
# MAIN FIGURE 1: Three-Cohort Study Design & Verified Cohort Demographics
# ==============================================================================
build_fig1 <- function() {
  message("[v2_fig1] Building Three-Cohort Study Design & Demographics...")

  # Panel a: Conceptual schematic (explicitly labeled schematic!)
  cards <- data.frame(
    id   = 1:8,
    xmin = c(0.10, 0.10, 0.10, 3.65, 6.75, 6.75, 6.75, 10.95),
    xmax = c(3.15, 3.15, 3.15, 6.20, 10.40, 10.40, 10.40, 14.05),
    ymin = c(2.90, 1.55, 0.20, 1.35, 2.90, 1.55, 0.20, 1.35),
    ymax = c(4.05, 2.70, 1.35, 2.95, 4.05, 2.70, 1.35, 2.95),
    fill = c("#FEF2F2", "#F5F3FF", "#EFF6FF", "#F0FDF4", "#FFF7ED", "#ECFDF5", "#F8FAFC", "#EFF6FF"),
    col  = c("#C43E2F", "#6B4C9A", "#2B6CB0", "#1B7F6E", "#C84B31", "#1B7F6E", "#334155", "#1B365D"),
    stringsAsFactors = FALSE
  )
  accents <- data.frame(
    xmin = cards$xmin, xmax = cards$xmin + 0.10,
    ymin = cards$ymin, ymax = cards$ymax, col = cards$col, stringsAsFactors = FALSE
  )
  card_txt <- data.frame(
    x     = c(0.32, 0.32, 0.32, 4.92, 6.98, 6.98, 6.98, 12.50),
    y_t   = c(3.68, 2.33, 0.98, 2.40, 3.68, 2.33, 0.98, 2.40),
    y_s   = c(3.22, 1.87, 0.52, 1.85, 3.22, 1.87, 0.52, 1.85),
    hjust = c(0, 0, 0, 0.5, 0, 0, 0, 0.5),
    title = c(
      "COVID-19 scRNA", "MS PBMC scRNA", "MS Sorted Bulk",
      "Pre-DE QC",
      "DE & Fine MS", "GSVA & TF", "CellANOVA",
      "5-Tier Synthesis"
    ),
    sub   = c(
      "E-MTAB-10026: 81v23", "GSE144744: 11v11 (20v21)", "GSE137143: CD4/8/14",
      "Raw; 9 bulk excl.",
      "edgeR · voom · K=24", "GSVA · PROGENy · TF", "No DE feed; no Sanger",
      "Bidirectional · LODO"
    ),
    col   = c("#991B1B", "#5B21B6", "#1E40AF", "#065F46", "#9A3412", "#065F46", "#1E293B", "#0F172A"),
    stringsAsFactors = FALSE
  )
  arrows_df <- data.frame(
    x    = c(3.15, 3.15, 3.15, 6.20, 6.20, 6.20, 10.40, 10.40, 10.40),
    y    = c(3.48, 2.12, 0.78, 2.55, 2.15, 1.75, 3.48, 2.12, 0.78),
    xend = c(3.65, 3.65, 3.65, 6.75, 6.75, 6.75, 10.95, 10.95, 10.95),
    yend = c(2.45, 2.15, 1.85, 3.48, 2.12, 0.78, 2.45, 2.15, 1.85)
  )

  p_a <- ggplot() +
    geom_rect(data = cards, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col),
              linewidth = 0.55) +
    geom_rect(data = accents, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = col)) +
    scale_fill_identity() +
    scale_color_identity() +
    geom_segment(data = arrows_df, aes(x = x, y = y, xend = xend, yend = yend),
                 arrow = arrow(length = unit(0.11, "cm"), type = "closed"),
                 color = "#475569", linewidth = 0.45) +
    geom_text(data = card_txt, aes(x = x, y = y_t, label = title, hjust = hjust, color = col),
              fontface = "bold", size = 2.65) +
    geom_text(data = card_txt, aes(x = x, y = y_s, label = sub, hjust = hjust),
              color = "#334155", size = 2.10) +
    coord_fixed(ratio = 0.65, xlim = c(0, 14.2), ylim = c(0.05, 4.2), expand = FALSE) +
    labs(title = "Conceptual three-cohort analytical workflow (schematic)") +
    theme_void(base_size = 9.5) +
    theme(
      plot.title = element_text(color = "#0F172A", size = 10.0, face = "bold", margin = margin(b = 3)),
      plot.margin = margin(2, 4, 2, 4)
    )

  # Panel b: Verified cohort arm donor counts from results/v2_cohort_summary.tsv
  cs <- read_tsv_strict(file.path(res_dir, "v2_cohort_summary.tsv"))
  cs$n_donors <- as.integer(cs$n_donors)
  cs$included <- tolower(as.character(cs$included_in_primary)) == "true"
  cs$status_lbl <- ifelse(
    cs$included, "Primary",
    ifelse(grepl("MS1|HI1", cs$group_label), "Secondary", "Excluded")
  )
  cs$cohort_short <- ifelse(
    grepl("10026", cs$dataset), "E-MTAB-10026\n(COVID scRNA)",
    ifelse(grepl("144744", cs$dataset), "GSE144744\n(MS scRNA)", "GSE137143\n(MS bulk)")
  )
  cs_plot <- cs[!(grepl("137143", cs$dataset) & grepl("CD8|CD14", cs$cohort_arm)), , drop = FALSE]
  agg_b <- aggregate(n_donors ~ cohort_short + status_lbl, data = cs_plot, FUN = sum)
  agg_b$cohort_short <- factor(agg_b$cohort_short, levels = c(
    "E-MTAB-10026\n(COVID scRNA)", "GSE144744\n(MS scRNA)", "GSE137143\n(MS bulk)"
  ))
  agg_b$status_lbl <- factor(agg_b$status_lbl, levels = c("Primary", "Secondary", "Excluded"))

  p_b <- ggplot(agg_b, aes(x = cohort_short, y = n_donors, fill = status_lbl)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "#1E293B", linewidth = 0.25) +
    geom_text(aes(label = n_donors), position = position_dodge(width = 0.72), vjust = -0.35, size = 2.4, fontface = "bold") +
    scale_fill_manual(values = c("Primary" = "#1B7F6E", "Secondary" = "#D18A27", "Excluded" = "#94A3B8"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
    labs(title = "Verified donor accounting", x = NULL, y = "Unique donors (n)") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 7.6), legend.position = "bottom", legend.text = element_text(size = 7.6))

  # Panel c: Primary donor age distributions across the 3 cohorts
  m1_dir <- file.path(scratch_root, "intermediates", "m1")
  v2_m1_dir <- get_v2_intermediates_dir("m1")
  cov_d <- read_tsv_strict(file.path(m1_dir, "covid_whole_pbmc_donors.tsv"))
  ms_d <- read_tsv_strict(file.path(m1_dir, "ms_whole_pbmc_donors.tsv"))
  g137_cd4 <- read_tsv_strict(file.path(v2_m1_dir, "gse137143_cd4_metadata.tsv"))
  g137_cd8 <- read_tsv_strict(file.path(v2_m1_dir, "gse137143_cd8_metadata.tsv"))
  g137_cd14 <- read_tsv_strict(file.path(v2_m1_dir, "gse137143_cd14_metadata.tsv"))
  g137_u <- unique(rbind(
    g137_cd4[, c("donor_id", "group", "age_at_exam")],
    g137_cd8[, c("donor_id", "group", "age_at_exam")],
    g137_cd14[, c("donor_id", "group", "age_at_exam")]
  ))
  g137_u <- g137_u[!duplicated(g137_u$donor_id), , drop = FALSE]

  age_df <- rbind(
    data.frame(
      cohort = ifelse(cov_d$group == "COVID", "COV Case", "COV Ctrl"),
      arm_type = ifelse(cov_d$group == "COVID", "Case", "Control"),
      age = as.numeric(cov_d$age_mid), stringsAsFactors = FALSE
    ),
    data.frame(
      cohort = ifelse(ms_d$group == "MS2", "MS scRNA", "MS Ctrl"),
      arm_type = ifelse(ms_d$group == "MS2", "Case", "Control"),
      age = as.numeric(ms_d$age_sampling), stringsAsFactors = FALSE
    ),
    data.frame(
      cohort = ifelse(g137_u$group == "RR", "MS Bulk", "HC Bulk"),
      arm_type = ifelse(g137_u$group == "RR", "Case", "Control"),
      age = suppressWarnings(as.numeric(g137_u$age_at_exam)), stringsAsFactors = FALSE
    )
  )
  age_df <- age_df[is.finite(age_df$age), , drop = FALSE]
  age_df$cohort <- factor(age_df$cohort, levels = c(
    "COV Case", "COV Ctrl", "MS scRNA", "MS Ctrl", "MS Bulk", "HC Bulk"
  ))

  p_c <- ggplot(age_df, aes(x = cohort, y = age, fill = arm_type)) +
    geom_violin(alpha = 0.25, color = NA, trim = TRUE) +
    geom_boxplot(width = 0.38, outlier.size = 0.7, linewidth = 0.35) +
    scale_fill_manual(values = c("Case" = "#C43E2F", "Control" = "#2B6CB0"), name = NULL) +
    labs(title = "Primary donor age", x = NULL, y = "Age (years)") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 7.4, angle = 22, hjust = 1), legend.position = "bottom", legend.text = element_text(size = 7.6))

  # Panel d: Horizontal stacked PBMC composition + GSE137143 sorted note
  comp_d <- read_tsv_strict(file.path(res_dir, "m2_composition_donor.tsv"))
  comp_d$prop <- as.numeric(comp_d$prop)
  mean_prop <- aggregate(prop ~ dataset + cell_type, data = comp_d, FUN = mean)
  mean_prop$cohort <- ifelse(grepl("10026", mean_prop$dataset), "E-MTAB-10026 (scRNA)", "GSE144744 (scRNA)")
  mean_prop$cell_lbl <- factor(format_celltype(mean_prop$cell_type), levels = CELLTYPE_ORDER)

  p_d <- ggplot(mean_prop, aes(x = cohort, y = 100 * prop, fill = cell_lbl)) +
    geom_col(width = 0.56, color = "white", linewidth = 0.25) +
    coord_flip() +
    scale_fill_manual(values = PAL_CELLTYPE, name = NULL) +
    scale_y_continuous(limits = c(0, 102), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
    labs(
      title = "Mean PBMC composition (GSE137143 sorted bulk: CD4 63v18, CD8 62v20, CD14 64v20)",
      x = NULL, y = "Mean proportion (%)"
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.2), axis.text.y = element_text(size = 8.0),
          legend.position = "bottom", legend.text = element_text(size = 7.4),
          legend.key.size = unit(8.0, "pt")) +
    guides(fill = guide_legend(nrow = 1))

  fig1 <- p_a / (p_b | p_c) / p_d +
    plot_layout(heights = c(0.85, 1.05, 0.55)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig1, file.path(fig_main_dir, "fig1_v2_study_design_three_cohorts"), width = 7.40, height = 6.75)
}

# ==============================================================================
# MAIN FIGURE 2: Cellular Responses & Fine-Grained MS Subclusters
# ==============================================================================
build_fig2 <- function() {
  message("[v2_fig2] Building Cellular Responses & Fine MS Subclusters...")

  # Panel a: GSE144744 K=24 fine-cluster UMAP
  ms_umap <- read_gz_tsv(file.path(scratch_root, "intermediates", "m2", "ms_umap_viz.tsv.gz"))
  ms_umap <- ms_umap[ms_umap$group %in% c("MS2", "HI2"), , drop = FALSE]
  ms_umap$fine_cl <- sub("^[^:]+:", "", as.character(ms_umap$author_cell_type))
  set.seed(42L)
  if (nrow(ms_umap) > 12000L) {
    ms_umap <- ms_umap[sample(nrow(ms_umap), 12000L), , drop = FALSE]
  }
  cents <- aggregate(cbind(umap_1, umap_2) ~ fine_cl + canonical_cell_type, data = ms_umap, FUN = stats::median)
  # Keep top 16 major clusters for crisp non-overlapping labels
  cl_counts <- table(ms_umap$fine_cl)
  cents$n <- as.integer(cl_counts[cents$fine_cl])
  cents_lbl <- cents[cents$n >= 120L, , drop = FALSE]

  ms_umap$lin_lbl <- factor(format_celltype(ms_umap$canonical_cell_type), levels = CELLTYPE_ORDER)
  p_a <- ggplot(ms_umap, aes(x = umap_1, y = umap_2, color = lin_lbl)) +
    geom_point(size = 0.25, alpha = 0.45) +
    ggrepel::geom_text_repel(
      data = cents_lbl,
      aes(x = umap_1, y = umap_2, label = fine_cl),
      color = "#0F172A", size = 2.35, fontface = "bold",
      bg.color = "white", bg.r = 0.12, max.overlaps = 24, box.padding = 0.16, seed = 42
    ) +
    scale_color_manual(values = PAL_CELLTYPE, name = NULL) +
    labs(title = "GSE144744 fine subclusters", x = "UMAP 1", y = "UMAP 2") +
    theme_umap_pub_v2() +
    theme(plot.title = element_text(size = 9.8), legend.position = "bottom", legend.text = element_text(size = 7.0), legend.key.size = unit(7.5, "pt")) +
    guides(color = guide_legend(nrow = 2, override.aes = list(size = 2.0, alpha = 1)))

  # Panel b: Fine-cluster eligibility & broad-vs-fine logFC concordance
  bf <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_broad_vs_fine_comparison.tsv"))
  bf$rho <- suppressWarnings(as.numeric(bf$logfc_spearman_broad_vs_fine))
  bf$fine_de <- suppressWarnings(as.integer(bf$fine_de_sig_fdr05))
  bf$status <- ifelse(is.na(bf$fine_de), "Excluded (<30 cells)", ifelse(is.na(bf$rho), "Fine-only (Other PBMC)", "Eligible & matched"))
  bf_plot <- bf[order(bf$canonical_broad_lineage, bf$cluster_name), , drop = FALSE]
  bf_plot$cluster_name <- factor(bf_plot$cluster_name, levels = rev(bf_plot$cluster_name))
  bf_plot$rho_disp <- ifelse(is.na(bf_plot$rho), 0, bf_plot$rho)

  p_b <- ggplot(bf_plot, aes(x = rho_disp, y = cluster_name, fill = canonical_broad_lineage)) +
    geom_col(aes(alpha = ifelse(status == "Excluded (<30 cells)", 0.3, 0.9)), width = 0.72) +
    geom_text(
      aes(label = ifelse(is.na(fine_de), "Excl.", sprintf("DE=%d", fine_de)),
          x = pmax(rho_disp, 0.04) + 0.03),
      hjust = 0, size = 2.0, color = "#1E293B"
    ) +
    scale_fill_manual(values = PAL_LINEAGE, guide = "none") +
    scale_alpha_identity() +
    scale_x_continuous(limits = c(0, 1.28), breaks = c(0, 0.5, 1.0)) +
    labs(title = "Fine vs broad logFC", x = "Spearman rho", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.y = element_text(size = 6.5))

  # Panel c: MS fine-cluster CLR tests (whole-PBMC & parent-lineage) + COVID Nonclassical Mono benchmark
  clr_ms <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_composition_tests.tsv"))
  clr_ms_p <- clr_ms[clr_ms$cohort_scope == "primary", , drop = FALSE]
  clr_ms_p$lm_clr_est <- as.numeric(clr_ms_p$lm_clr_est)
  clr_ms_p$lm_clr_se <- as.numeric(clr_ms_p$lm_clr_se)
  clr_ms_p$lm_clr_p <- as.numeric(clr_ms_p$lm_clr_p)
  clr_ms_p$lm_clr_fdr <- as.numeric(clr_ms_p$lm_clr_fdr)
  # Pick nominal P < 0.15 or key major clusters
  top_ms_clr <- clr_ms_p[order(clr_ms_p$lm_clr_p), , drop = FALSE]
  top_ms_clr <- utils::head(top_ms_clr, 12L)
  top_ms_clr$label <- paste0(top_ms_clr$cluster_name, " (", ifelse(top_ms_clr$denominator_scope == "whole_pbmc", "Whole", "Parent"), ")")

  clr_cov <- read_tsv_strict(file.path(res_dir, "m2_composition_clr_tests.tsv"))
  cov_nc <- clr_cov[clr_cov$dataset == "COVID19_EMTAB10026" & clr_cov$cell_type == "Nonclassical_Mono", , drop = FALSE]
  clr_df <- rbind(
    data.frame(
      label = "COVID Nonclassical Mono (FDR=0.0018)",
      est = as.numeric(cov_nc$lm_clr_est[1L]),
      se = NA_real_,
      fdr = as.numeric(cov_nc$lm_clr_fdr[1L]),
      pval = as.numeric(cov_nc$lm_clr_p[1L]),
      grp = "COVID-19 (FDR<0.05)",
      stringsAsFactors = FALSE
    ),
    data.frame(
      label = paste0("MS ", top_ms_clr$label),
      est = top_ms_clr$lm_clr_est,
      se = top_ms_clr$lm_clr_se,
      fdr = top_ms_clr$lm_clr_fdr,
      pval = top_ms_clr$lm_clr_p,
      grp = ifelse(top_ms_clr$lm_clr_p < 0.05, "MS nominal P<0.05 (FDR>=0.115)", "MS NS"),
      stringsAsFactors = FALSE
    )
  )
  clr_df$label <- factor(clr_df$label, levels = rev(clr_df$label))

  p_c <- ggplot(clr_df, aes(x = est, y = label, color = grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_errorbar(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), width = 0.25, linewidth = 0.45, orientation = "y", na.rm = TRUE) +
    geom_point(size = 2.0) +
    scale_color_manual(
      values = c("COVID-19 (FDR<0.05)" = "#C43E2F", "MS nominal P<0.05 (FDR>=0.115)" = "#D18A27", "MS NS" = "#64748B"),
      name = NULL
    ) +
    labs(title = "Relative CLR (95% CI)", x = "Adjusted CLR estimate", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.y = element_text(size = 6.8), legend.position = "bottom", legend.text = element_text(size = 7.0)) +
    guides(color = guide_legend(ncol = 1))

  # Panel d: Pan-cohort FDR<0.05 DEG counts across compartments
  de_cov_ct <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_covid.tsv"))
  de_ms_ct <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_ms_primary.tsv"))
  de_137_sum <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_summary.tsv"))

  cnt_cov <- aggregate(FDR ~ cell_type, data = de_cov_ct, FUN = function(x) sum(as.numeric(x) < 0.05))
  cnt_cov$cohort <- "COVID-19 (scRNA)"
  cnt_ms <- aggregate(FDR ~ cell_type, data = de_ms_ct, FUN = function(x) sum(as.numeric(x) < 0.05))
  cnt_ms$cohort <- "MS Primary (scRNA)"
  cnt_137 <- data.frame(
    cell_type = ifelse(de_137_sum$cell_type == "CD14_Mono", "Classical_Mono", de_137_sum$cell_type),
    FDR = as.integer(de_137_sum$n_sig_edger_fdr05),
    cohort = "MS Bulk (GSE137143)",
    stringsAsFactors = FALSE
  )
  deg_df <- rbind(cnt_cov, cnt_ms, cnt_137)
  deg_df$cell_type <- factor(deg_df$cell_type, levels = c(
    "CD4_T", "CD8_T", "Classical_Mono", "Nonclassical_Mono", "NK", "B"
  ))
  deg_df$cohort <- factor(deg_df$cohort, levels = c("COVID-19 (scRNA)", "MS Bulk (GSE137143)", "MS Primary (scRNA)"))

  p_d <- ggplot(deg_df, aes(x = cell_type, y = FDR + 1, fill = cohort)) +
    geom_col(position = position_dodge(width = 0.84), width = 0.68, color = "#1E293B", linewidth = 0.22) +
    geom_text(aes(label = FDR), position = position_dodge(width = 0.84), vjust = -0.45, size = 1.85) +
    scale_y_log10(limits = c(1, 20000), breaks = c(1, 10, 100, 1000, 5000), labels = c("0", "10", "100", "1k", "5k")) +
    scale_fill_manual(values = c("COVID-19 (scRNA)" = "#C43E2F", "MS Bulk (GSE137143)" = "#2B6CB0", "MS Primary (scRNA)" = "#7C3AED"), name = NULL) +
    scale_x_discrete(labels = c("CD4 T", "CD8 T", "CD14/Cl.\nMono", "Noncl.\nMono", "NK", "B")) +
    labs(title = "Compartment DEGs (FDR < 0.05)", x = NULL, y = "Significant DEGs") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 7.0, angle = 18, hjust = 1), legend.position = "bottom", legend.text = element_text(size = 7.0)) +
    guides(fill = guide_legend(ncol = 1))

  fig2 <- (p_a | p_b) / (p_c | p_d) +
    plot_layout(widths = c(1.12, 0.98), heights = c(1.12, 1.0)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig2, file.path(fig_main_dir, "fig2_v2_cellular_responses_ms_fine"), width = 7.40, height = 6.50)
}

# ==============================================================================
# MAIN FIGURE 3: Independent MS Cross-Modality Replication & Outlier Audit
# ==============================================================================
build_fig3 <- function() {
  message("[v2_fig3] Building MS Cross-Modality Replication Figure...")

  de_137_cd4 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd4.tsv"))
  de_137_cd8 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd8.tsv"))
  de_137_cd14 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd14.tsv"))
  de_144_prim <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_ms_primary.tsv"))
  de_144_sec <- read_tsv_strict(file.path(get_v2_intermediates_dir("m6"), "gse144744_broad_secondary_de.tsv"))

  # Panel a: Global logFC scatter (secondary 20v21 vs GSE137143 across 3 compartments)
  mk_pair <- function(d144, d137, label) {
    cm <- intersect(d144$gene_symbol, d137$gene_symbol)
    a <- d144[match(cm, d144$gene_symbol), ]
    b <- d137[match(cm, d137$gene_symbol), ]
    data.frame(
      gene = cm, comp = label,
      logFC_sc = as.numeric(a$logFC),
      logFC_bulk = as.numeric(b$logFC),
      p_sc = as.numeric(a$PValue),
      fdr_bulk = as.numeric(b$FDR),
      stringsAsFactors = FALSE
    )
  }
  sc_df <- rbind(
    mk_pair(de_144_sec[de_144_sec$cell_type == "CD4_T", ], de_137_cd4, "CD4 T"),
    mk_pair(de_144_sec[de_144_sec$cell_type == "CD8_T", ], de_137_cd8, "CD8 T"),
    mk_pair(de_144_sec[de_144_sec$cell_type == "Classical_Mono", ], de_137_cd14, "Mono (Cl./CD14+)")
  )
  sc_df$comp <- factor(sc_df$comp, levels = c("CD4 T", "CD8 T", "Mono (Cl./CD14+)"))

  # Subsample background points for crisp vector rendering; keep highlight genes
  hi_genes <- c("BRD4", "TNFRSF9", "RNF26", "FBXO7", "DAG1", "NAE1", "ARHGEF25")
  sc_hi <- sc_df[sc_df$gene %in% hi_genes & (sc_df$p_sc < 0.05 | sc_df$fdr_bulk < 0.05 | sc_df$gene %in% c("NAE1", "ARHGEF25")), , drop = FALSE]
  sc_hi <- sc_hi[!duplicated(paste(sc_hi$comp, sc_hi$gene)), , drop = FALSE]
  set.seed(123L)
  sc_bg <- sc_df[sample(nrow(sc_df), min(nrow(sc_df), 7500L)), , drop = FALSE]

  rho_lbl <- aggregate(cbind(logFC_sc, logFC_bulk) ~ comp, data = sc_df, FUN = function(x) NA)
  rho_lbl$txt <- sapply(as.character(rho_lbl$comp), function(cc) {
    sub <- sc_df[sc_df$comp == cc, ]
    sprintf("rho = %.3f", stats::cor(sub$logFC_sc, sub$logFC_bulk, method = "spearman"))
  })

  p_a <- ggplot(sc_bg, aes(x = logFC_bulk, y = logFC_sc)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_point(size = 0.35, alpha = 0.20, color = "#64748B") +
    geom_point(data = sc_hi, aes(color = comp), size = 1.6) +
    ggrepel::geom_text_repel(
      data = sc_hi, aes(label = gene),
      size = 1.95, fontface = "bold", color = "#0F172A",
      max.overlaps = 15, box.padding = 0.16, seed = 123
    ) +
    geom_text(data = rho_lbl, aes(x = -Inf, y = Inf, label = txt),
              hjust = -0.08, vjust = 1.3, size = 2.25, fontface = "bold", color = "#1E293B") +
    facet_wrap(~comp, nrow = 1) +
    scale_color_manual(values = c("CD4 T" = "#2B6CB0", "CD8 T" = "#1B7F6E", "Mono (Cl./CD14+)" = "#DD6B20"), guide = "none") +
    coord_cartesian(xlim = c(-1.5, 1.5), ylim = c(-3.0, 3.0)) +
    labs(title = "MS logFC (scRNA vs bulk)", x = "GSE137143 bulk logFC", y = "GSE144744 scRNA logFC") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), strip.text = element_text(size = 7.4))

  # Panel b: Bidirectional candidate replication barplot
  gr <- read_tsv_strict(file.path(res_dir, "v2_m6_ms_cross_modality_gene_replication.tsv"))
  gr_broad <- gr[!grepl("^Fine_", gr$matched_cell_type), , drop = FALSE]
  gr_broad$dir_tier <- paste0(
    ifelse(gr_broad$candidate_definition_cohort == "GSE144744", "sc->Bulk", "Bulk->sc"),
    " (", ifelse(gr_broad$replication_tier == "primary_fdr05", "FDR<.05", "Top50 P<.05"), ")"
  )
  gr_broad$comp_short <- ifelse(grepl("CD4", gr_broad$matched_cell_type), "CD4 T",
                                ifelse(grepl("CD8", gr_broad$matched_cell_type), "CD8 T", "Mono"))
  gr_broad$scope_short <- ifelse(grepl("primary", gr_broad$gse144744_scope), "Primary (11v11)", "Secondary (20v21)")
  gr_broad$n_cand <- as.integer(gr_broad$n_candidates_tested)
  gr_broad$n_nom <- as.integer(gr_broad$n_replicated_same_dir_nom05)
  gr_broad$n_bh <- as.integer(gr_broad$n_replicated_same_dir_bh05)
  gr_broad <- gr_broad[gr_broad$n_cand > 0L, , drop = FALSE]

  p_b <- ggplot(gr_broad, aes(x = comp_short, y = n_nom, fill = dir_tier)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.70, color = "#1E293B", linewidth = 0.2) +
    geom_text(aes(label = ifelse(n_bh > 0, sprintf("%d (%d*)", n_nom, n_bh), as.character(n_nom))),
              position = position_dodge(width = 0.78), vjust = -0.35, size = 2.05) +
    facet_wrap(~scope_short, nrow = 1) +
    scale_fill_manual(values = c(
      "sc->Bulk (FDR<.05)" = "#1B7F6E",
      "sc->Bulk (Top50 P<.05)" = "#63B3ED",
      "Bulk->sc (FDR<.05)" = "#8856A7"
    ), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(title = "Bidirectional replication (* BH<.05)", x = NULL, y = "Same-dir. P < 0.05 genes") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), strip.text = element_text(size = 7.6), legend.position = "bottom", legend.text = element_text(size = 6.9)) +
    guides(fill = guide_legend(ncol = 1))

  # Panel c: 5-method pathway/TF cross-modality Spearman correlation heatmap
  pr <- read_tsv_strict(file.path(res_dir, "v2_m6_ms_cross_modality_pathway_replication.tsv"))
  pr$rho <- as.numeric(pr$spearman_effect)
  pr$agr <- 100 * as.numeric(pr$directional_agreement)
  pr$comp_short <- ifelse(grepl("CD4", pr$matched_cell_type), "CD4",
                          ifelse(grepl("CD8", pr$matched_cell_type), "CD8", "Mono"))
  pr$scope_short <- ifelse(grepl("primary", pr$gse144744_scope), "Prim.", "Sec.")
  pr$method <- factor(pr$method, levels = rev(c("GSEA", "CAMERA", "GSVA", "PROGENy", "CollecTRI")))
  pr$cell_scope <- factor(paste0(pr$comp_short, " ", pr$scope_short), levels = c(
    "CD4 Prim.", "CD8 Prim.", "Mono Prim.",
    "CD4 Sec.", "CD8 Sec.", "Mono Sec."
  ))

  p_c <- ggplot(pr, aes(x = cell_scope, y = method, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(aes(label = sprintf("%.2f\n(%.0f%%)", rho, agr)), size = 1.95, color = "#0F172A") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-0.75, 0.75), name = "rho") +
    labs(title = "5-method pathway & TF", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 6.8, angle = 28, hjust = 1),
          legend.position = "right", legend.key.width = unit(7, "pt"), panel.grid = element_blank())

  # Panel d: ARHGEF25 replication audit
  ar <- read_tsv_strict(file.path(res_dir, "v2_m6_arhgef25_replication_check.tsv"))
  ar$logFC_num <- suppressWarnings(as.numeric(ar$logFC))
  ar$fdr_num <- suppressWarnings(as.numeric(ar$FDR))
  ar$lbl <- c(
    "scRNA Whole (edgeR)", "scRNA Whole (voom)", "scRNA Whole (20v21)",
    "scRNA CD4 T", "scRNA CD8 T", "scRNA Cl. Mono",
    "Bulk CD4 T (137143)", "Bulk CD8 T (137143)", "Bulk CD14+ (filt.)"
  )
  ar$lbl <- factor(ar$lbl, levels = rev(ar$lbl))
  ar$cohort <- ifelse(grepl("144744", ar$dataset), "GSE144744 (two healthy control donors)", "GSE137143 (Independent bulk)")
  ar$disp_lfc <- ifelse(is.na(ar$logFC_num), 0, ar$logFC_num)

  p_d <- ggplot(ar, aes(x = disp_lfc, y = lbl, fill = cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_col(width = 0.65, color = "#1E293B", linewidth = 0.2) +
    geom_text(aes(
      label = ifelse(is.na(fdr_num), "Filtered (low expr.)", sprintf("FDR=%.3g (%d/%d)", fdr_num, n_nonzero_controls, n_controls)),
      x = ifelse(disp_lfc < -2, disp_lfc - 0.35, 0.35),
      hjust = ifelse(disp_lfc < -2, 1, 0)
    ), size = 1.85, color = "#0F172A") +
    scale_fill_manual(values = c("GSE144744 (two healthy control donors)" = "#D18A27", "GSE137143 (Independent bulk)" = "#2B6CB0"), name = NULL) +
    scale_x_continuous(limits = c(-19.5, 8.0), breaks = c(-15, -10, -5, 0, 5)) +
    labs(title = "ARHGEF25 non-replication", x = "log2 Fold Change", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.y = element_text(size = 6.8), legend.position = "bottom", legend.text = element_text(size = 7.0)) +
    guides(fill = guide_legend(ncol = 1))

  fig3 <- (p_a | p_b) / (p_c | p_d) +
    plot_layout(widths = c(1.18, 0.92), heights = c(1.0, 1.05)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig3, file.path(fig_main_dir, "fig3_v2_ms_cross_modality_replication"), width = 7.40, height = 6.50)
}

# ==============================================================================
# MAIN FIGURE 4: GSVA, PROGENy Landscapes, Method-Dependence & 5-Tier Synthesis
# ==============================================================================
build_fig4 <- function() {
  message("[v2_fig4] Building GSVA, PROGENy & 5-Tier Synthesis Figure...")

  gsva_eff <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_disease_effects.tsv"))
  prog_eff <- read_tsv_strict(file.path(res_dir, "v2_m5_progeny_disease_effects.tsv"))
  mm <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_multimethod_comparison.tsv"))
  ft <- read_tsv_strict(file.path(res_dir, "v2_m6_five_tier_evidence_synthesis.tsv"))

  # Panel a: GSVA prioritized pathways heatmap across 3 cohorts
  sel_pws <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION", "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "REACTOME_TOLL_LIKE_RECEPTOR_CASCADES", "REACTOME_SIGNALING_BY_INTERLEUKINS",
    "HALLMARK_E2F_TARGETS", "HALLMARK_MYC_TARGETS_V1",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_GLYCOLYSIS",
    "REACTOME_NEDDYLATION"
  )
  ctx_tbl <- data.frame(
    dataset = c(rep("COVID19_EMTAB10026", 4), rep("MS_GSE144744", 6), rep("MS_GSE137143", 3)),
    cohort_scope = c(rep("primary", 4), rep("primary", 3), rep("secondary", 3), rep("primary", 3)),
    cell_type = c("Whole_PBMC", "CD4_T", "CD8_T", "Classical_Mono",
                  "Whole_PBMC", "CD4_T", "Classical_Mono",
                  "Whole_PBMC", "CD4_T", "Classical_Mono",
                  "CD4_T", "CD8_T", "CD14_Mono"),
    ctx_lbl = c("COV PBMC", "COV CD4", "COV CD8", "COV Mono",
                "MS144 PBMC", "MS144 CD4", "MS144 Mono",
                "MS20v21 PBMC", "MS20v21 CD4", "MS20v21 Mono",
                "MS137 CD4", "MS137 CD8", "MS137 CD14"),
    stringsAsFactors = FALSE
  )
  g_sub <- merge(gsva_eff[gsva_eff$pathway_id %in% sel_pws, ], ctx_tbl, by = c("dataset", "cohort_scope", "cell_type"))
  g_sub$pw_short <- factor(clean_pathway_short(g_sub$pathway_id), levels = rev(clean_pathway_short(sel_pws)))
  g_sub$ctx_lbl <- factor(g_sub$ctx_lbl, levels = ctx_tbl$ctx_lbl)
  g_sub$beta <- pmax(pmin(as.numeric(g_sub$std_effect), 1.6), -1.6)
  g_sub$sig <- ifelse(as.numeric(g_sub$lm_fdr) < 0.05, "*", ifelse(as.numeric(g_sub$lm_p) < 0.05, ".", ""))

  p_a <- ggplot(g_sub, aes(x = ctx_lbl, y = pw_short, fill = beta)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sig), size = 2.9, fontface = "bold", color = "#0F172A") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.6, 1.6), name = "beta") +
    labs(title = "Donor GSVA (* FDR<.05)", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 6.2, angle = 42, hjust = 1),
          axis.text.y = element_text(size = 6.6), panel.grid = element_blank(), legend.key.width = unit(7, "pt"))

  # Panel b: PROGENy 14 pathways heatmap across same contexts
  p_sub <- merge(prog_eff, ctx_tbl, by = c("dataset", "cohort_scope", "cell_type"))
  p_sub$ctx_lbl <- factor(p_sub$ctx_lbl, levels = ctx_tbl$ctx_lbl)
  p_sub$beta <- pmax(pmin(as.numeric(p_sub$std_effect), 1.2), -1.2)
  p_sub$sig <- ifelse(as.numeric(p_sub$lm_fdr) < 0.05, "*", ifelse(as.numeric(p_sub$lm_p) < 0.05, ".", ""))

  p_b <- ggplot(p_sub, aes(x = ctx_lbl, y = pathway, fill = beta)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sig), size = 2.9, fontface = "bold", color = "#0F172A") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.2, 1.2), name = "beta") +
    labs(title = "PROGENy footprints", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 6.2, angle = 42, hjust = 1),
          axis.text.y = element_text(size = 6.6), panel.grid = element_blank(), legend.key.width = unit(7, "pt"))

  # Panel c: Method-dependence vs convergence (GSVA beta vs fgsea NES)
  mm_sub <- mm[
    (mm$dataset == "COVID19_EMTAB10026" & mm$cell_type == "Whole_PBMC") |
      (mm$dataset == "MS_GSE144744" & mm$cohort_scope == "primary" & mm$cell_type == "Whole_PBMC") |
      (mm$dataset == "MS_GSE137143" & mm$cell_type == "CD14_Mono"),
    , drop = FALSE
  ]
  mm_sub$cohort_lbl <- ifelse(grepl("10026", mm_sub$dataset), "COVID",
                              ifelse(grepl("144744", mm_sub$dataset), "MS scRNA", "MS CD14+"))
  mm_sub$gsva_b <- as.numeric(mm_sub$gsva_std_effect)
  mm_sub$fg_nes <- as.numeric(mm_sub$fgsea_nes)
  mm_sub$cam_fdr <- as.numeric(mm_sub$camera_emp_fdr)
  mm_sub$sig_cls <- ifelse(as.numeric(mm_sub$gsva_fdr) < 0.05 & as.numeric(mm_sub$fgsea_padj) < 0.05, "Both FDR<.05",
                           ifelse(as.numeric(mm_sub$fgsea_padj) < 0.05, "fgsea only",
                                  ifelse(as.numeric(mm_sub$gsva_fdr) < 0.05, "GSVA only", "NS")))
  mm_sub <- mm_sub[is.finite(mm_sub$gsva_b) & is.finite(mm_sub$fg_nes), , drop = FALSE]

  p_c <- ggplot(mm_sub, aes(x = fg_nes, y = gsva_b, color = sig_cls)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_point(size = 1.2, alpha = 0.80) +
    facet_wrap(~cohort_lbl, nrow = 1) +
    scale_color_manual(values = c(
      "Both FDR<.05" = "#1B7F6E",
      "fgsea only" = "#D18A27",
      "GSVA only" = "#2B6CB0",
      "NS" = "#94A3B8"
    ), name = NULL) +
    labs(title = "fgsea vs GSVA", x = "fgsea NES", y = "GSVA beta") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), strip.text = element_text(size = 7.4),
          legend.position = "bottom", legend.text = element_text(size = 7.0)) +
    guides(color = guide_legend(nrow = 2))

  # Panel d: 5-Tier Evidence Synthesis summary
  ft$short_prog <- c(
    "Conserved 6-lineage architecture",
    "COVID-19 Type I/II IFN & STAT/IRF",
    "COVID-19 E2F / MYC / OXPHOS",
    "MS scRNA vs Bulk DE divergence",
    "MS scRNA fgsea neg. pathways",
    "GSE137143 Neddylation / NAE1",
    "GSE137143 CD14+ NF-kB / IL-6",
    "PBMC relative CLR shifts",
    "CellANOVA integration eval.",
    "ARHGEF25 two-donor outlier"
  )[seq_len(nrow(ft))]
  ft$short_prog <- factor(ft$short_prog, levels = rev(ft$short_prog))
  ft$tier_num <- match(ft$evidence_tier, c(
    "Tier_1_Independently_Corroborated",
    "Tier_2_Donor_Level_Complementary",
    "Tier_3_Method_Dependent",
    "Tier_4_Preliminary",
    "Tier_5_Unsupported_Inconclusive"
  ))

  p_d <- ggplot(ft, aes(x = 6 - tier_num, y = short_prog, color = evidence_tier)) +
    geom_segment(aes(x = 0.5, xend = 6 - tier_num, y = short_prog, yend = short_prog), linewidth = 1.1) +
    geom_point(size = 2.8) +
    scale_color_manual(values = PAL_5TIER, guide = "none") +
    scale_x_continuous(breaks = 1:5, labels = c("T5", "T4", "T3", "T2", "T1"), limits = c(0.5, 5.4)) +
    labs(title = "5-tier evidence (T1=high)", x = "Evidence tier", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.5), axis.text.y = element_text(size = 6.7), axis.text.x = element_text(size = 7.8))

  fig4 <- (p_a | p_b) / (p_c | p_d) +
    plot_layout(widths = c(1.05, 1.05), heights = c(1.12, 0.98)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig4, file.path(fig_main_dir, "fig4_v2_pathway_landscapes_gsva_progeny"), width = 7.40, height = 6.60)
}

# ==============================================================================
# MAIN FIGURE 5: Cross-Cohort Replicability, Fine UCell & 3-Cohort LODO
# ==============================================================================
build_fig5 <- function() {
  message("[v2_fig5] Building Cross-Cohort Replicability, UCell & LODO Figure...")

  # Panel a: Blind Seurat v5 mapping donor CIs + MetaNeighbor AUROCs
  m3b_u <- read_tsv_strict(file.path(res_dir, "m6_m3b_donor_uncertainty.tsv"))
  m3b_sub <- m3b_u[m3b_u$rejection_threshold == 0.5 & m3b_u$metric == "agreement_accepted" &
                     m3b_u$cohort_subset %in% c("MS2_vs_HI2", "COVID_vs_CTRL"), , drop = FALSE]
  m3b_sub$label <- paste0(
    ifelse(m3b_sub$direction == "covid_ref_to_ms", "COVID -> MS", "MS -> COVID"),
    " (", ifelse(m3b_sub$query_subset == "matched_6pop", "Matched 6", "All qual."), ")"
  )
  m3b_sub$mean_pct <- 100 * as.numeric(m3b_sub$donor_mean)
  m3b_sub$lo_pct <- 100 * as.numeric(m3b_sub$boot_ci_low_95)
  m3b_sub$hi_pct <- 100 * as.numeric(m3b_sub$boot_ci_high_95)

  m3d <- read_tsv_strict(file.path(res_dir, "m3d_metaneighbor_auroc.tsv"))
  diag_mn <- m3d[sub("^[^|]+\\|", "", m3d$ref_dataset_cell_type) == sub("^[^|]+\\|", "", m3d$query_dataset_cell_type), , drop = FALSE]
  diag_mn$ct <- sub("^[^|]+\\|", "", diag_mn$ref_dataset_cell_type)
  mn_df <- aggregate(auroc ~ ct, data = diag_mn, FUN = mean)

  p_a <- ggplot(m3b_sub, aes(x = mean_pct, y = label, color = query_subset)) +
    geom_errorbar(aes(xmin = lo_pct, xmax = hi_pct), width = 0.25, linewidth = 0.65, orientation = "y") +
    geom_point(size = 2.5) +
    geom_text(aes(label = sprintf("%.1f%%", mean_pct)), vjust = -0.8, size = 2.3, fontface = "bold", show.legend = FALSE) +
    annotate("text", x = 85.0, y = 0.68,
             label = sprintf("MetaNeighbor AUROC: %.3f-%.3f", min(diag_mn$auroc), max(diag_mn$auroc)),
             hjust = 0, size = 2.15, fontface = "italic", color = "#1E293B") +
    scale_color_manual(values = c("matched_6pop" = "#1B7F6E", "all_qualifying" = "#D18A27"),
                       labels = c("matched_6pop" = "Matched 6-pop", "all_qualifying" = "All qualifying"), name = NULL) +
    scale_x_continuous(limits = c(84, 97)) +
    labs(title = "Blind Seurat v5 mapping", x = "Accepted agreement (%)", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), legend.position = "bottom", legend.text = element_text(size = 7.4))

  # Panel b: Fine MS subcluster UCell adjusted models
  ms_sig <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_signatures.tsv"))
  ms_uc <- ms_sig[ms_sig$cohort_scope == "primary" & tolower(ms_sig$assay) == "ucell" &
                    ms_sig$signature_name %in% c("Type_I_IFN", "Type_II_IFN", "Cytotoxicity", "Antigen_Presentation") &
                    ms_sig$cluster_name %in% c("T02", "T06", "T01", "T05", "M01", "M02", "NK01", "B01"), , drop = FALSE]
  ms_uc$lm_est <- as.numeric(ms_uc$lm_est)
  ms_uc$sig_lbl <- ifelse(as.numeric(ms_uc$lm_fdr) < 0.05, "*", ifelse(as.numeric(ms_uc$lm_p) < 0.05, ".", ""))
  ms_uc$sig_short <- gsub("_", " ", ms_uc$signature_name)

  p_b <- ggplot(ms_uc, aes(x = cluster_name, y = sig_short, fill = lm_est)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sprintf("%.2f%s", lm_est, sig_lbl)), size = 1.95, color = "#0F172A") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.5, 1.5), name = "UCell est.") +
    labs(title = "Fine MS UCell (all FDR>.05)", x = "GSE144744 subcluster", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.y = element_text(size = 7.2),
          axis.text.x = element_text(size = 6.8, angle = 25, hjust = 1), panel.grid = element_blank(), legend.key.width = unit(7, "pt"))

  # Panel c: GSVA cross-cohort concordance (scRNA vs bulk compartments & fine clusters)
  cc <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_cross_cohort_concordance.tsv"))
  cc_ms <- cc[grepl("MS_GSE144744_primary_vs_MS_GSE137143|MS_GSE144744_secondary_vs_MS_GSE137143", cc$comparison_pair), , drop = FALSE]
  cc_ms <- cc_ms[cc_ms$cell_type_a %in% c("CD4_T", "CD8_T", "Classical_Mono", "T02", "T06", "T01", "T05", "M01", "M02", "M06"), , drop = FALSE]
  cc_ms$lbl <- paste0(gsub("_", " ", cc_ms$cell_type_a), " vs ", gsub("_", " ", cc_ms$cell_type_b),
                      " (", ifelse(grepl("primary", cc_ms$comparison_pair), "Prim.", "Sec."), ")")
  cc_ms$rho <- as.numeric(cc_ms$spearman_std_effect)
  cc_ms$agr <- 100 * as.numeric(cc_ms$directional_agreement_rate)
  cc_ms$lbl <- factor(cc_ms$lbl, levels = cc_ms$lbl[order(cc_ms$rho)])

  p_c <- ggplot(cc_ms, aes(x = rho, y = lbl, fill = rho > 0)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_col(width = 0.68) +
    geom_text(aes(label = sprintf("%.0f%%", agr), x = ifelse(rho >= 0, rho + 0.02, rho - 0.02), hjust = ifelse(rho >= 0, 0, 1)),
              size = 2.0) +
    scale_fill_manual(values = c("TRUE" = "#1B7F6E", "FALSE" = "#2B6CB0"), guide = "none") +
    scale_x_continuous(limits = c(-0.48, 0.58)) +
    labs(title = "MS scRNA vs bulk GSVA", x = "Spearman rho (% dir. agr.)", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.y = element_text(size = 6.5))

  # Panel d: 3-Cohort LODO & Stouffer Z stability
  lodo_df <- read_tsv_strict(file.path(get_v2_intermediates_dir("m6"), "v2_m6_cross_cohort_meta_lodo.tsv"))
  sel_lodo <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_E2F_TARGETS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "REACTOME_SIGNALING_BY_INTERLEUKINS", "REACTOME_NEDDYLATION"
  )
  ld <- lodo_df[lodo_df$pathway_id %in% sel_lodo, , drop = FALSE]
  ld$pw <- clean_pathway_short(ld$pathway_id)
  ld_long <- data.table::melt(
    data.table::as.data.table(ld[, c("pw", "stouffer_z_3cohort_cd14", "lodo_z_no_covid", "lodo_z_no_ms_sc", "lodo_z_no_ms_bulk")]),
    id.vars = "pw", variable.name = "lodo_arm", value.name = "z"
  )
  ld_long$lodo_arm <- factor(ld_long$lodo_arm, levels = c(
    "stouffer_z_3cohort_cd14", "lodo_z_no_covid", "lodo_z_no_ms_sc", "lodo_z_no_ms_bulk"
  ), labels = c("All 3 cohorts", "Drop COVID", "Drop MS sc", "Drop MS bulk"))

  p_d <- ggplot(ld_long, aes(x = z, y = pw, color = lodo_arm, shape = lodo_arm)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_point(size = 2.0, position = position_dodge(width = 0.45)) +
    scale_color_manual(values = c("All 3 cohorts" = "#0F172A", "Drop COVID" = "#C43E2F", "Drop MS sc" = "#7C3AED", "Drop MS bulk" = "#2B6CB0"), name = NULL) +
    scale_shape_manual(values = c(16, 17, 15, 18), name = NULL) +
    labs(title = "3-cohort Stouffer Z & LODO", x = "Signed Stouffer Z", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.y = element_text(size = 6.8), legend.position = "bottom", legend.text = element_text(size = 7.0)) +
    guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

  fig5 <- (p_a | p_b) / (p_c | p_d) +
    plot_layout(widths = c(1.0, 1.05), heights = c(0.95, 1.1)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig5, file.path(fig_main_dir, "fig5_v2_cross_cohort_replicability_ucell"), width = 7.40, height = 6.15)
}

# ==============================================================================
# MAIN FIGURE 6 (or Supp per R9): CellANOVA Batch/Biology & Expression Recovery
# ==============================================================================
build_fig6_if_ready <- function() {
  bi_p <- file.path(res_dir, "v2_m3_cellanova_eval_batch_identity.tsv")
  ho_p <- file.path(res_dir, "v2_m3_cellanova_eval_heldout_controls.tsv")
  ex_p <- file.path(res_dir, "v2_m3_cellanova_eval_expression_signatures.tsv")
  cor_p <- file.path(res_dir, "v2_m3_cellanova_ms_gse137143_corroboration.tsv")
  if (!all(file.exists(c(bi_p, ho_p, ex_p, cor_p)))) {
    message("[v2_fig6] Skipping Figure 6 (V2-M3 evaluation TSVs not yet landed).")
    return(invisible(FALSE))
  }

  message("[v2_fig6] Building CellANOVA Recovery Evaluation Figure...")
  bi <- read_tsv_strict(bi_p)
  ho <- read_tsv_strict(ho_p)
  ex <- read_tsv_strict(ex_p)
  cor_df <- read_tsv_strict(cor_p)

  # Determine per R9 whether CellANOVA recovery is informative
  ex_ca <- ex[tolower(ex$method) == "cellanova" & ex$evaluation_type %in% c("pseudobulk_concordance", "supplementary_continuous_expression"), , drop = FALSE]
  med_rho <- suppressWarnings(stats::median(as.numeric(ex_ca$spearman_vs_v1_raw_pb), na.rm = TRUE))
  is_informative <- is.finite(med_rho) && med_rho >= 0.25

  # Panel a: Batch mixing & biological preservation (stratum == all_cells)
  bi_keep <- c("ASW_batch_abs", "ASW_celltype", "iLISI_median", "cLISI_median")
  bi_sub <- bi[bi$stratum == "all_cells" & bi$metric_name %in% bi_keep &
                 bi$run_scope %in% c("restricted_cambridge_ncl", "primary_MS2_vs_HI2"), , drop = FALSE]
  bi_sub$val <- suppressWarnings(as.numeric(bi_sub$value))
  bi_sub$method_clean <- factor(ifelse(tolower(bi_sub$method) == "uncorrected", "Uncorrected",
                                       ifelse(tolower(bi_sub$method) == "harmony", "Harmony", "CellANOVA")),
                                levels = c("Uncorrected", "Harmony", "CellANOVA"))
  bi_sub$metric_lbl <- factor(bi_sub$metric_name,
                              levels = bi_keep,
                              labels = c("|ASW batch|", "ASW celltype", "iLISI", "cLISI"))
  bi_sub$ds_lbl <- ifelse(grepl("10026", bi_sub$dataset), "COVID (Camb.+Ncl)", "MS (Prim. 11v11)")

  p_a <- ggplot(bi_sub, aes(x = metric_lbl, y = val, fill = method_clean)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.68, show.legend = FALSE) +
    facet_wrap(~ds_lbl, scales = "free_y") +
    scale_fill_manual(values = PAL_CELLANOVA, name = "Method", drop = FALSE) +
    labs(title = "Batch mixing & cell identity", x = NULL, y = "Score") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 6.8, angle = 25, hjust = 1),
          strip.text = element_text(size = 7.8))

  # Panel b: Held-out control donor recovery
  ho$silhouette_batch <- as.numeric(ho$silhouette_batch)
  ho$silhouette_celltype <- as.numeric(ho$silhouette_celltype)
  ho$method_clean <- factor(ifelse(tolower(ho$method) == "uncorrected", "Uncorrected",
                                   ifelse(tolower(ho$method) == "harmony", "Harmony", "CellANOVA")),
                            levels = c("Uncorrected", "Harmony", "CellANOVA"))
  ho$ds_lbl <- ifelse(grepl("10026", ho$dataset), "COVID-19", "MS (GSE144744)")
  p_b <- ggplot(ho, aes(x = silhouette_batch, y = silhouette_celltype, color = method_clean, shape = ds_lbl)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.4) +
    geom_point(size = 2.4, alpha = 0.88) +
    scale_color_manual(values = PAL_CELLANOVA, name = "Method", drop = FALSE) +
    scale_shape_manual(values = c("COVID-19" = 16, "MS (GSE144744)" = 17), name = "Cohort") +
    labs(title = "Held-out control donors", x = "Batch ASW", y = "Cell-type ASW") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 7.4))

  # Panel c: Expression concordance vs raw-count pseudobulk (Harmony = NA noted)
  ex_plot <- ex[ex$evaluation_type == "pseudobulk_concordance" &
                  ex$run_scope %in% c("restricted_cambridge_ncl", "primary_MS2_vs_HI2") &
                  !is.na(suppressWarnings(as.numeric(ex$spearman_vs_v1_raw_pb))), , drop = FALSE]
  ex_plot$rho <- as.numeric(ex_plot$spearman_vs_v1_raw_pb)
  ex_plot$method_clean <- factor(ifelse(tolower(ex_plot$method) == "uncorrected", "Uncorrected", "CellANOVA"),
                                 levels = c("Uncorrected", "Harmony", "CellANOVA"))
  ex_plot$ds_lbl <- ifelse(grepl("10026", ex_plot$dataset), "COVID (Camb.+Ncl)", "MS (Prim. 11v11)")
  ex_plot$ct_short <- factor(ex_plot$cell_type,
                             levels = c("Whole_PBMC", "CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono"),
                             labels = c("PBMC", "CD4 T", "CD8 T", "B", "NK", "Cl. Mono", "Noncl."))
  p_c <- ggplot(ex_plot, aes(x = ct_short, y = rho, fill = method_clean)) +
    geom_col(position = position_dodge(width = 0.74), width = 0.65, show.legend = FALSE) +
    facet_wrap(~ds_lbl) +
    scale_fill_manual(values = PAL_CELLANOVA, name = "Method", drop = FALSE) +
    scale_y_continuous(limits = c(0, 0.92)) +
    labs(title = "Expression vs raw PB (Harmony=NA)", x = NULL, y = "Spearman rho vs edgeR logFC") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.6), axis.text.x = element_text(size = 6.2, angle = 30, hjust = 1),
          strip.text = element_text(size = 7.8))

  # Panel d: Independent MS corroboration vs GSE137143 (used_for_tuning = FALSE)
  cor_sub <- cor_df[tolower(cor_df$method) %in% c("uncorrected", "cellanova") & !is.na(suppressWarnings(as.numeric(cor_df$logfc_spearman_vs_gse137143))), , drop = FALSE]
  cor_sub$rho <- as.numeric(cor_sub$logfc_spearman_vs_gse137143)
  cor_sub$method_clean <- factor(ifelse(tolower(cor_sub$method) == "uncorrected", "Uncorrected", "CellANOVA"),
                                 levels = c("Uncorrected", "Harmony", "CellANOVA"))
  cor_sub$ct_lbl <- ifelse(cor_sub$cell_type_matched == "Classical_Mono", "Cl. Mono", gsub("_", " ", cor_sub$cell_type_matched))
  cor_sub$scope_lbl <- ifelse(grepl("primary", cor_sub$ms_cohort_scope), "Primary (11v11)", "Secondary (20v21)")
  p_d <- ggplot(cor_sub, aes(x = ct_lbl, y = rho, fill = method_clean)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_col(position = position_dodge(width = 0.72), width = 0.65, show.legend = FALSE) +
    facet_wrap(~scope_lbl) +
    scale_fill_manual(values = PAL_CELLANOVA, name = "Method", drop = FALSE) +
    labs(title = "MS vs GSE137143 (zero tuning)", x = NULL, y = "Spearman rho vs GSE137143") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 6.8, angle = 22, hjust = 1),
          strip.text = element_text(size = 7.8))

  fig6 <- (p_a | p_b) / (p_c | p_d) +
    plot_layout(guides = "collect", widths = c(1.12, 0.95), heights = c(1.0, 1.05)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"), legend.position = "bottom")

  if (is_informative) {
    save_pub_figure_v2(fig6, file.path(fig_main_dir, "fig6_v2_cellanova_recovery_evaluation"), width = 7.40, height = 6.10)
  } else {
    save_pub_figure_v2(fig6, file.path(fig_supp_dir, "cellanova", "fig6_v2_cellanova_recovery_evaluation"), width = 7.40, height = 6.10)
  }
  invisible(TRUE)
}

# ==============================================================================
# MAIN FIGURE 7: CollecTRI TF Activities & Curated Prior-Knowledge Networks
# ==============================================================================
build_fig7 <- function() {
  message("[v2_fig7] Building CollecTRI TF Activity & Regulatory Networks Figure...")

  cs <- read_tsv_strict(file.path(res_dir, "v2_m5_collectri_summary.tsv"))
  ct <- read_tsv_strict(file.path(res_dir, "v2_m5_collectri_tf_activities.tsv"))
  nodes <- read_tsv_strict(file.path(res_dir, "v2_m5_regulatory_network_nodes.tsv"))
  edges <- read_tsv_strict(file.path(res_dir, "v2_m5_regulatory_network_edges.tsv"))

  # Panel a: Top TFs across COVID-19, MS scRNA, and GSE137143 compartments
  sel_tfs <- c("IRF9", "STAT1", "STAT2", "STAT3", "IRF2", "MYBL2", "E2F1", "E2F3",
               "FOSL1", "JUN", "NFKB1", "LYL1", "TFAM", "IRX1", "LEF1", "POU2F2")
  cs_sub <- cs[cs$tf_name %in% sel_tfs, , drop = FALSE]
  cs_long <- rbind(
    data.frame(tf = cs_sub$tf_name, ctx = "COVID PBMC", beta = as.numeric(cs_sub$covid_whole_std_effect), fdr = as.numeric(cs_sub$covid_whole_fdr)),
    data.frame(tf = cs_sub$tf_name, ctx = "MS scRNA PBMC", beta = as.numeric(cs_sub$ms_primary_whole_std_effect), fdr = as.numeric(cs_sub$ms_primary_whole_fdr)),
    data.frame(tf = cs_sub$tf_name, ctx = "MS Bulk CD4", beta = as.numeric(cs_sub$gse137143_cd4_std_effect), fdr = as.numeric(cs_sub$gse137143_cd4_fdr)),
    data.frame(tf = cs_sub$tf_name, ctx = "MS Bulk CD8", beta = as.numeric(cs_sub$gse137143_cd8_std_effect), fdr = as.numeric(cs_sub$gse137143_cd8_fdr)),
    data.frame(tf = cs_sub$tf_name, ctx = "MS Bulk CD14", beta = as.numeric(cs_sub$gse137143_cd14_std_effect), fdr = as.numeric(cs_sub$gse137143_cd14_fdr))
  )
  cs_long$tf <- factor(cs_long$tf, levels = rev(sel_tfs))
  cs_long$ctx <- factor(cs_long$ctx, levels = c("COVID PBMC", "MS scRNA PBMC", "MS Bulk CD4", "MS Bulk CD8", "MS Bulk CD14"))
  cs_long$beta_c <- pmax(pmin(cs_long$beta, 1.5), -1.5)
  cs_long$sig <- ifelse(!is.na(cs_long$fdr) & cs_long$fdr < 0.05, "*", "")

  p_a <- ggplot(cs_long, aes(x = ctx, y = tf, fill = beta_c)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sig), size = 3.0, fontface = "bold", color = "#0F172A") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.5, 1.5), name = "beta") +
    labs(title = "CollecTRI TF (* FDR<.05)", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 6.8, angle = 28, hjust = 1),
          axis.text.y = element_text(size = 7.0), panel.grid = element_blank(), legend.key.width = unit(7, "pt"))

  # Panel b: Inferred TF activity vs TF mRNA logFC (COVID-19 Whole PBMC & GSE137143 CD14)
  ct_sub <- ct[ct$inference_mode == "donor_ulm" & (
    (ct$dataset == "COVID19_EMTAB10026" & ct$cell_type == "Whole_PBMC") |
      (ct$dataset == "MS_GSE137143" & ct$cell_type == "CD14_Mono")
  ), , drop = FALSE]
  ct_sub$cohort_lbl <- ifelse(grepl("10026", ct_sub$dataset), "COVID-19 (Whole PBMC)", "MS Bulk (CD14+ Mono)")
  ct_sub$act <- as.numeric(ct_sub$std_effect_or_score)
  ct_sub$mrna <- as.numeric(ct_sub$tf_mrna_logfc)
  ct_sub$sig <- as.numeric(ct_sub$fdr) < 0.05
  ct_sub <- ct_sub[is.finite(ct_sub$act) & is.finite(ct_sub$mrna), , drop = FALSE]
  ct_hi <- ct_sub[ct_sub$tf_name %in% c("IRF9", "STAT1", "STAT2", "MYBL2", "E2F1", "LYL1", "TFAM"), , drop = FALSE]

  p_b <- ggplot(ct_sub, aes(x = mrna, y = act)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_point(aes(color = sig), size = 1.0, alpha = 0.55) +
    geom_point(data = ct_hi, color = "#C43E2F", size = 1.7) +
    ggrepel::geom_text_repel(
      data = ct_hi, aes(label = tf_name),
      size = 1.95, fontface = "bold", color = "#0F172A",
      max.overlaps = 25, box.padding = 0.42, point.padding = 0.30, force = 6, max.iter = 5000, min.segment.length = 0.05, seed = 99
    ) +
    facet_wrap(~cohort_lbl, scales = "free_x") +
    scale_color_manual(values = c("TRUE" = "#1B7F6E", "FALSE" = "#94A3B8"), name = "FDR < 0.05") +
    labs(title = "TF activity vs TF mRNA", x = "TF mRNA logFC", y = "Donor ULM beta") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), strip.text = element_text(size = 7.6), panel.spacing = unit(10, "pt"), legend.position = "bottom", legend.text = element_text(size = 7.2))

  # Panel c: Curated signed TF-target prior-knowledge network (IFN STAT/IRF & TNF/Myeloid)
  progs <- c("Type_I_II_IFN_STAT_IRF", "NFkB_AP1_Inflammatory")
  nd_p <- nodes[nodes$program_name %in% progs, , drop = FALSE]
  ed_p <- edges[edges$program_name %in% progs, , drop = FALSE]

  # Deterministic bipartite layout per program (TFs on top y=2, Targets on bottom y=1)
  layout_list <- list()
  for (pr in progs) {
    sub_nd <- nd_p[nd_p$program_name == pr, , drop = FALSE]
    tfs <- sub_nd[sub_nd$node_type == "TF", , drop = FALSE]
    tgs <- sub_nd[sub_nd$node_type == "Target", , drop = FALSE]
    tfs$x <- seq(1, 10, length.out = nrow(tfs))
    tfs$y <- 2.0
    tgs$x <- seq(0.5, 10.5, length.out = nrow(tgs))
    tgs$y <- 1.0
    layout_list[[pr]] <- rbind(tfs, tgs)
  }
  nd_lay <- do.call(rbind, layout_list)
  nd_lay$prog_lbl <- ifelse(nd_lay$program_name == "Type_I_II_IFN_STAT_IRF",
                            "Type I/II IFN STAT-IRF (COVID logFC)",
                            "NF-kB / AP-1 footprint (GSE137143 CD14 logFC)")
  nd_lay$val <- ifelse(nd_lay$program_name == "Type_I_II_IFN_STAT_IRF",
                       as.numeric(nd_lay$covid_whole_logfc),
                       as.numeric(nd_lay$gse137143_cd14_logfc))
  nd_lay$val <- pmax(pmin(ifelse(is.na(nd_lay$val), 0, nd_lay$val), 1.5), -1.5)

  ed_m <- merge(ed_p, nd_lay[, c("program_name", "node_id", "x", "y", "prog_lbl")],
                by.x = c("program_name", "source_tf"), by.y = c("program_name", "node_id"))
  names(ed_m)[names(ed_m) %in% c("x", "y")] <- c("x_src", "y_src")
  ed_m <- merge(ed_m, nd_lay[, c("program_name", "node_id", "x", "y")],
                by.x = c("program_name", "target_gene"), by.y = c("program_name", "node_id"))
  names(ed_m)[names(ed_m) %in% c("x", "y")] <- c("x_dst", "y_dst")
  ed_m$mor_lbl <- ifelse(as.character(ed_m$mor) == "1", "Activation (+1)", "Repression (-1)")

  p_c <- ggplot() +
    geom_segment(
      data = ed_m,
      aes(x = x_src, y = y_src, xend = x_dst, yend = y_dst, linetype = mor_lbl),
      color = "#94A3B8", linewidth = 0.40, alpha = 0.75
    ) +
    geom_point(data = nd_lay, aes(x = x, y = y, fill = val, shape = node_type), size = 3.2, color = "#1E293B") +
    geom_text(data = nd_lay[nd_lay$node_type == "TF", ], aes(x = x, y = y + 0.16, label = node_id),
              size = 2.15, fontface = "bold", color = "#0F172A") +
    geom_text(data = nd_lay[nd_lay$node_type == "Target", ], aes(x = x, y = y - 0.16, label = node_id),
              size = 1.95, angle = 32, hjust = 1, color = "#1E293B") +
    facet_wrap(~prog_lbl, nrow = 1) +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.5, 1.5), breaks = c(-1.5, 0, 1.5), name = "Node logFC",
                         guide = guide_colorbar(barwidth = unit(55, "pt"), barheight = unit(7, "pt"))) +
    scale_shape_manual(values = c("TF" = 23, "Target" = 21), name = "Node type") +
    scale_linetype_manual(values = c("Activation (+1)" = "solid", "Repression (-1)" = "dashed"), name = "CollecTRI MoR") +
    coord_cartesian(ylim = c(0.45, 2.35), xlim = c(0, 11)) +
    labs(title = "Curated CollecTRI footprints (prior knowledge, not causal GRNs)", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
          plot.title = element_text(size = 9.6), strip.text = element_text(size = 8.4),
          legend.position = "bottom", legend.box = "horizontal", legend.text = element_text(size = 7.2), legend.title = element_text(size = 8.0))

  fig7 <- (p_a | p_b) / p_c +
    plot_layout(heights = c(1.05, 1.0)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig7, file.path(fig_main_dir, "fig7_v2_tf_activity_regulatory_networks"), width = 7.40, height = 6.35)
}

# ==============================================================================
# SUPPLEMENTARY FIGURES (Hierarchical under figures/v2_supplementary/<topic>/)
# ==============================================================================
build_supp_figures <- function() {
  message("[v2_supp] Building hierarchical V2 supplementary figures...")

  # 1. gse137143_qc: Marker purity exclusions + NCBI/RSEM/Age-adj & NAE1 check
  v2_m1_dir <- get_v2_intermediates_dir("m1")
  markers <- c("CD3E", "CD4", "CD8A", "CD8B", "CD14", "LYZ")
  clean_list <- list()
  for (cfg in list(
    list(tag = "cd4", ct = "CD4+ T cells"),
    list(tag = "cd8", ct = "CD8+ T cells"),
    list(tag = "cd14", ct = "CD14+ monocytes")
  )) {
    mat <- read_tsv_matrix(file.path(v2_m1_dir, sprintf("gse137143_%s_ncbi_counts.tsv.gz", cfg$tag)))
    m_sub <- mat[intersect(markers, rownames(mat)), , drop = FALSE]
    lib <- colSums(mat)
    cpm_sub <- t(t(m_sub) / lib * 1e6)
    clean_list[[cfg$tag]] <- data.frame(
      gsm_id = colnames(cpm_sub),
      assigned = cfg$ct,
      status = "Included clean",
      CD3E = as.numeric(cpm_sub["CD3E", ]),
      CD14 = as.numeric(cpm_sub["CD14", ]),
      CD4 = as.numeric(cpm_sub["CD4", ]),
      CD8A = as.numeric(cpm_sub["CD8A", ]),
      stringsAsFactors = FALSE
    )
  }
  mk_df <- do.call(rbind, clean_list)
  # Add the 9 flagged marker-discordant GSMs from V2_PROTOCOL.md / audit JSON (raw counts -> approx CPM with 50M lib)
  audit_json <- jsonlite::fromJSON(file.path(get_v2_intermediates_dir("m0"), "gse137143_pre_de_audit.json"))
  fl <- audit_json$marker_purity_audit$flagged_samples
  if (is.data.frame(fl) && nrow(fl) > 0L) {
    sa <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_sample_audit.tsv"))
    fl_m <- merge(fl, sa[, c("gsm_id", "ncbi_total_counts")], by = "gsm_id", all.x = TRUE)
    lib_fl <- as.numeric(fl_m$ncbi_total_counts)
    fl_df <- data.frame(
      gsm_id = fl_m$gsm_id,
      assigned = fl_m$cell_type_norm,
      status = "Excluded (marker discordant)",
      CD3E = as.numeric(fl_m$CD3E) / lib_fl * 1e6,
      CD14 = as.numeric(fl_m$CD14) / lib_fl * 1e6,
      CD4 = as.numeric(fl_m$CD4) / lib_fl * 1e6,
      CD8A = as.numeric(fl_m$CD8A) / lib_fl * 1e6,
      stringsAsFactors = FALSE
    )
    mk_df <- rbind(mk_df, fl_df)
  }

  p_s1a <- ggplot(mk_df, aes(x = log10(CD14 + 0.1), y = log10(CD3E + 0.1), color = assigned, shape = status)) +
    geom_point(aes(size = status), alpha = 0.8) +
    ggrepel::geom_text_repel(
      data = mk_df[mk_df$status != "Included clean", ],
      aes(label = gsm_id), size = 1.95, color = "#0F172A", max.overlaps = 25, box.padding = 0.40, point.padding = 0.25, force = 6, min.segment.length = 0.05, seed = 42
    ) +
    scale_color_manual(values = c("CD4+ T cells" = "#2B6CB0", "CD8+ T cells" = "#1B7F6E", "CD14+ monocytes" = "#DD6B20"), name = "GEO label") +
    scale_shape_manual(values = c("Included clean" = 16, "Excluded (marker discordant)" = 17), name = "QC status") +
    scale_size_manual(values = c("Included clean" = 1.2, "Excluded (marker discordant)" = 2.8), guide = "none") +
    labs(title = "GSE137143 CD3E vs CD14 marker purity", x = "log10(CD14 CPM + 0.1)", y = "log10(CD3E CPM + 0.1)") +
    theme_pub_v2()

  p_s1b <- ggplot(mk_df, aes(x = log10(CD4 + 0.1), y = log10(CD8A + 0.1), color = assigned, shape = status)) +
    geom_point(aes(size = status), alpha = 0.8) +
    scale_color_manual(values = c("CD4+ T cells" = "#2B6CB0", "CD8+ T cells" = "#1B7F6E", "CD14+ monocytes" = "#DD6B20"), name = "GEO label") +
    scale_shape_manual(values = c("Included clean" = 16, "Excluded (marker discordant)" = 17), name = "QC status") +
    scale_size_manual(values = c("Included clean" = 1.2, "Excluded (marker discordant)" = 2.8), guide = "none") +
    labs(title = "GSE137143 CD4 vs CD8A marker purity", x = "log10(CD4 CPM + 0.1)", y = "log10(CD8A CPM + 0.1)") +
    theme_pub_v2()

  supp1 <- (p_s1a | p_s1b) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
    theme(legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 7.6), legend.title = element_text(size = 8.2), plot.tag = element_text(size = 12, face = "bold"))
  save_pub_figure_v2(supp1, file.path(fig_supp_dir, "gse137143_qc", "supp_v2_gse137143_marker_purity_exclusions"), width = 7.40, height = 3.90)

  # 1b. GSE137143 NCBI vs RSEM, edgeR vs voom, and Kim 2021 neddylation
  de_sum <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_summary.tsv"))
  kim <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_kim2021_comparison.tsv"))
  kim_g <- kim[kim$feature_type == "gene" & kim$feature_or_axis != "ARHGEF25", , drop = FALSE]
  kim_g$logfc <- as.numeric(sub("logFC=", "", kim_g$v2_observed_effect))
  kim_g$fdr <- as.numeric(kim_g$v2_fdr)
  kim_g$ct_lbl <- ifelse(kim_g$cell_type == "CD14_Mono", "CD14+", ifelse(kim_g$cell_type == "CD4_T", "CD4+ T", "CD8+ T"))
  p_s1c <- ggplot(kim_g, aes(x = feature_or_axis, y = logfc, fill = ct_lbl)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B") +
    geom_col(position = position_dodge(width = 0.72), width = 0.65) +
    geom_text(aes(label = ifelse(fdr < 0.05, "*", "")), position = position_dodge(width = 0.72), vjust = -0.3, size = 3.2) +
    scale_fill_manual(values = c("CD4+ T" = "#2B6CB0", "CD8+ T" = "#1B7F6E", "CD14+" = "#DD6B20"), name = "Compartment") +
    labs(title = "Neddylation genes in GSE137143 (* FDR<.05)", x = NULL, y = "edgeR logFC (RR vs HC)") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.6))

  de_s_long <- rbind(
    data.frame(ct = de_sum$cell_type, cmp = "edgeR vs voom", rho = as.numeric(de_sum$spearman_logfc_edger_vs_voom)),
    data.frame(ct = de_sum$cell_type, cmp = "NCBI vs RSEM", rho = as.numeric(de_sum$spearman_logfc_ncbi_vs_rsem))
  )
  de_s_long$ct_lbl <- ifelse(de_s_long$ct == "CD14_Mono", "CD14+", ifelse(de_s_long$ct == "CD4_T", "CD4+ T", "CD8+ T"))
  p_s1d <- ggplot(de_s_long, aes(x = ct_lbl, y = rho, fill = cmp)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.62) +
    geom_text(aes(label = sprintf("%.3f", rho)), position = position_dodge(width = 0.7), vjust = -0.35, size = 2.4) +
    scale_fill_manual(values = c("edgeR vs voom" = "#1B7F6E", "NCBI vs RSEM" = "#D18A27"), name = "Pipeline") +
    scale_y_continuous(limits = c(0, 1.08)) +
    labs(title = "GSE137143 pipeline concordance", x = NULL, y = "Spearman logFC rho") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.6))

  supp1b <- (p_s1d | p_s1c) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
    theme(legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 7.6), legend.title = element_text(size = 8.2), plot.tag = element_text(size = 12, face = "bold"))
  save_pub_figure_v2(supp1b, file.path(fig_supp_dir, "gse137143_qc", "supp_v2_gse137143_ncbi_rsem_neddylation"), width = 7.40, height = 4.10)

  # 2. ms_fine: Eligibility & canonical marker dotplot
  el <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_eligibility.tsv"))
  el$is_elig <- tolower(as.character(el$is_eligible)) == "true"
  el$med_c <- as.numeric(el$median_cells_per_donor_case)
  el_p <- el[el$cohort_scope == "primary", , drop = FALSE]
  p_s2a <- ggplot(el_p, aes(x = med_c, y = reorder(cluster_name, med_c), fill = is_elig)) +
    geom_vline(xintercept = 30, linetype = "dashed", color = "#C43E2F") +
    geom_col(width = 0.72) +
    scale_fill_manual(values = c("TRUE" = "#1B7F6E", "FALSE" = "#94A3B8"), name = "DE eligible") +
    labs(title = "Fine subcluster cell depth", x = "Median cells per MS2 donor", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.y = element_text(size = 6.8), legend.position = "bottom")

  mk_sc <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_markers.tsv"))
  top_mk <- c("CD3D", "CD4", "CD8A", "CCR7", "GZMB", "NKG7", "MS4A1", "CD14", "LYZ", "FCGR3A", "CLEC9A", "LILRA4")
  mk_s <- mk_sc[mk_sc$marker_gene %in% top_mk, , drop = FALSE]
  mk_s$pct <- as.numeric(mk_s$pct_expressing)
  mk_s$expr <- as.numeric(mk_s$mean_log1p)
  p_s2b <- ggplot(mk_s, aes(x = marker_gene, y = cluster_name, size = pct, color = expr)) +
    geom_point() +
    scale_color_viridis_c(option = "C", name = "Mean log1p") +
    scale_size_continuous(range = c(0.4, 3.5), name = "% expr.") +
    labs(title = "Canonical marker dotplot (K=24)", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.8), axis.text.x = element_text(size = 7.0, angle = 35, hjust = 1), axis.text.y = element_text(size = 6.6))

  supp2 <- (p_s2a | p_s2b) + plot_layout(widths = c(0.85, 1.25)) + plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold"))
  save_pub_figure_v2(supp2, file.path(fig_supp_dir, "ms_fine", "supp_v2_ms_fine_eligibility_markers"), width = 7.40, height = 5.40)

  # 3. gsva_multimethod: Fine subcluster GSVA heatmap
  gsva_eff <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_disease_effects.tsv"))
  fine_cls <- c("T02", "T06", "T07", "T09", "T01", "T03", "T04", "T05", "T08", "M01", "M02", "M04", "M06", "M03", "NK01", "NK02", "B01", "CDC01", "PDC01")
  sel_pws_f <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_E2F_TARGETS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "REACTOME_NEDDYLATION"
  )
  gf <- gsva_eff[gsva_eff$dataset == "MS_GSE144744" & gsva_eff$cohort_scope == "primary" &
                   gsva_eff$cell_type %in% fine_cls & gsva_eff$pathway_id %in% sel_pws_f, , drop = FALSE]
  gf$pw <- clean_pathway_short(gf$pathway_id)
  gf$beta <- pmax(pmin(as.numeric(gf$std_effect), 1.5), -1.5)
  p_s3 <- ggplot(gf, aes(x = factor(cell_type, levels = fine_cls), y = pw, fill = beta)) +
    geom_tile(color = "white", linewidth = 0.35) +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.5, 1.5), name = "GSVA beta") +
    labs(title = "Primary MS fine-subcluster GSVA effects (0/19 subclusters FDR < 0.05)", x = "Eligible GSE144744 subcluster", y = NULL) +
    theme_pub_v2() +
    theme(axis.text.x = element_text(size = 7.0, angle = 35, hjust = 1), panel.grid = element_blank())
  save_pub_figure_v2(p_s3, file.path(fig_supp_dir, "gsva_multimethod", "supp_v2_gsva_fine_subclusters"), width = 7.40, height = 3.60)

  # 4. decoupler: CollecTRI donor_ulm vs de_stat_ulm_complementary
  ct <- read_tsv_strict(file.path(res_dir, "v2_m5_collectri_tf_activities.tsv"))
  ct_cov_d <- ct[ct$dataset == "COVID19_EMTAB10026" & ct$cell_type == "Whole_PBMC" & ct$inference_mode == "donor_ulm", c("tf_name", "std_effect_or_score")]
  ct_cov_s <- ct[ct$dataset == "COVID19_EMTAB10026" & ct$cell_type == "Whole_PBMC" & ct$inference_mode == "de_stat_ulm_complementary", c("tf_name", "std_effect_or_score")]
  ct_m <- merge(ct_cov_d, ct_cov_s, by = "tf_name", suffixes = c("_donor", "_destat"))
  ct_m$d <- as.numeric(ct_m$std_effect_or_score_donor)
  ct_m$s <- as.numeric(ct_m$std_effect_or_score_destat)
  rho_dc <- stats::cor(ct_m$d, ct_m$s, method = "spearman", use = "complete.obs")
  p_s4 <- ggplot(ct_m, aes(x = s, y = d)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1") +
    geom_point(size = 1.1, alpha = 0.55, color = "#2B6CB0") +
    ggrepel::geom_text_repel(
      data = ct_m[abs(ct_m$d) > 1.38 | ct_m$tf_name %in% c("IRF9", "STAT1", "STAT2", "STAT3", "ZHX2", "E4F1", "HDAC4"), ],
      aes(label = tf_name), size = 2.0, box.padding = 0.35, point.padding = 0.25, force = 6, max.overlaps = 20, min.segment.length = 0.05, seed = 42
    ) +
    annotate("text", x = -Inf, y = Inf, label = sprintf("Spearman rho = %.3f", rho_dc), hjust = -0.1, vjust = 1.4, fontface = "bold", size = 3.0) +
    labs(title = "CollecTRI donor ULM vs DE-statistic ULM (COVID-19 Whole PBMC)", x = "DE-statistic ULM score", y = "Donor-level ULM beta") +
    theme_pub_v2()
  save_pub_figure_v2(p_s4, file.path(fig_supp_dir, "decoupler", "supp_v2_decoupler_collectri_donor_vs_destat"), width = 7.40, height = 4.20)

  # 5. replication: Fine-subcluster bidirectional gene replication summary
  gr <- read_tsv_strict(file.path(res_dir, "v2_m6_ms_cross_modality_gene_replication.tsv"))
  gr_f <- gr[grepl("^Fine_", gr$matched_cell_type) & gr$replication_tier == "exploratory_top50_p05", , drop = FALSE]
  gr_f$n_nom <- as.integer(gr_f$n_replicated_same_dir_nom05)
  gr_f$n_bh <- as.integer(gr_f$n_replicated_same_dir_bh05)
  gr_f$lbl <- gsub("_", " ", sub("^Fine_", "", gsub("_vs_.*$", "", gr_f$matched_cell_type)))
  gr_f$scope_s <- ifelse(grepl("primary", gr_f$gse144744_scope), "Primary (11v11)", "Secondary (20v21)")
  p_s5 <- ggplot(gr_f, aes(x = lbl, y = n_nom, fill = scope_s)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.65) +
    geom_text(aes(label = ifelse(n_bh > 0, sprintf("%d (%d*)", n_nom, n_bh), as.character(n_nom))),
              position = position_dodge(width = 0.72), vjust = -0.3, size = 2.3) +
    scale_fill_manual(values = c("Primary (11v11)" = "#2B6CB0", "Secondary (20v21)" = "#1B7F6E"), name = "MS scRNA scope") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(title = "Fine MS subcluster exploratory top-50 replication vs GSE137143 (* target BH<.05)", x = NULL, y = "Same-dir. P < 0.05 genes") +
    theme_pub_v2() +
    theme(axis.text.x = element_text(size = 7.2, angle = 22, hjust = 1), legend.position = "bottom")
  save_pub_figure_v2(p_s5, file.path(fig_supp_dir, "replication", "supp_v2_replication_fine_subclusters"), width = 7.40, height = 4.05)

  # 6. v1_preserved: V1 Sensitivity S1-S6 & Empirical CAMERA Summary
  s4 <- read_tsv_strict(file.path(res_dir, "m4_sensitivity_summary.tsv"))
  s6 <- read_tsv_strict(file.path(res_dir, "m6_additional_sensitivity_summary.tsv"))
  sens_comb <- rbind(
    data.frame(lbl = s4$comparison, rho = as.numeric(s4$logFC_spearman_vs_primary), ds = s4$dataset),
    data.frame(lbl = s6$comparison, rho = as.numeric(s6$logFC_spearman_vs_primary), ds = s6$dataset)
  )
  sens_lbl_map <- c(
    "covid_excl_sanger" = "COVID-19 excluding Sanger site",
    "covid_severity_mild_moderate_vs_ctrl" = "COVID-19 mild/moderate vs controls",
    "ms_primary_unadjusted_vs_adjusted" = "MS primary unadjusted vs adjusted",
    "ms_primary_matched_stratum" = "MS matched-stratum adjusted",
    "ms_primary_matched_stratum_age" = "MS matched-stratum + age adjusted",
    "covid_unadjusted_vs_primary_adjusted" = "COVID-19 unadjusted vs primary",
    "covid_severity_severe_critical_vs_ctrl" = "COVID-19 severe/critical vs controls",
    "covid_female_only" = "COVID-19 female-only sensitivity",
    "ms_combined_ms1_ms2_vs_hi1_hi2" = "MS combined sensitivity arm (20v21)",
    "covid_severity_severe_critical_vs_mild_moderate" = "COVID-19 severe vs mild/moderate"
  )
  sens_comb$lbl_clean <- ifelse(sens_comb$lbl %in% names(sens_lbl_map), unname(sens_lbl_map[sens_comb$lbl]), gsub("_", " ", sens_comb$lbl))
  sens_comb$ds_clean <- ifelse(grepl("10026", sens_comb$ds), "COVID-19 (E-MTAB-10026)", "MS (GSE144744)")
  p_s6 <- ggplot(sens_comb, aes(x = rho, y = reorder(lbl_clean, rho), fill = ds_clean)) +
    geom_col(width = 0.68) +
    geom_text(aes(label = sprintf("%.3f", rho)), hjust = -0.1, size = 2.3) +
    scale_fill_manual(values = c("COVID-19 (E-MTAB-10026)" = "#C43E2F", "MS (GSE144744)" = "#7C3AED"), name = "Cohort") +
    scale_x_continuous(limits = c(0, 1.12)) +
    labs(title = "Preserved V1 sensitivity logFC Spearman concordance (S1-S6)", x = "Spearman rho vs primary", y = NULL) +
    theme_pub_v2() +
    theme(axis.text.y = element_text(size = 7.2), legend.position = "bottom")
  save_pub_figure_v2(p_s6, file.path(fig_supp_dir, "v1_preserved", "supp_v2_v1_preserved_sensitivities_s1_s6"), width = 7.40, height = 4.20)

  # 7. cellanova: Batch control-pool audit + hyperparameter sensitivity (always populated)
  ba_p <- file.path(res_dir, "v2_m3_cellanova_batch_audit.tsv")
  hp_p <- file.path(res_dir, "v2_m3_cellanova_hyperparam_sensitivity.tsv")
  if (file.exists(ba_p) && file.exists(hp_p)) {
    ba <- read_tsv_strict(ba_p)
    hp <- read_tsv_strict(hp_p)
    ba_sub <- ba[(ba$dataset == "E-MTAB-10026" & ba$batch_factor == "site") |
                   (ba$dataset == "GSE144744" & ba$batch_factor == "exp_name_primary_MS2_vs_HI2"), , drop = FALSE]
    ba_sub$n_cases <- as.integer(ba_sub$n_cases)
    ba_sub$n_controls <- as.integer(ba_sub$n_controls)
    ba_sub$ds_lbl <- ifelse(ba_sub$dataset == "E-MTAB-10026", "COVID-19 sites", "MS primary pools")
    ba_long <- rbind(
      data.frame(lvl = ba_sub$level_name, ds = ba_sub$ds_lbl, group = "Case donors", n = ba_sub$n_cases, elig = ba_sub$has_control_pool),
      data.frame(lvl = ba_sub$level_name, ds = ba_sub$ds_lbl, group = "Control pool donors", n = ba_sub$n_controls, elig = ba_sub$has_control_pool)
    )
    ba_long$lvl <- factor(ba_long$lvl, levels = unique(ba_sub$level_name))
    p_s7a <- ggplot(ba_long, aes(x = lvl, y = n, fill = group)) +
      geom_col(position = position_dodge(width = 0.72), width = 0.65) +
      geom_text(aes(label = n), position = position_dodge(width = 0.72), vjust = -0.3, size = 2.2) +
      facet_wrap(~ds, scales = "free") +
      scale_fill_manual(values = c("Case donors" = "#C43E2F", "Control pool donors" = "#1B7F6E"), name = NULL) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
      labs(title = "Control-pool audit (Sanger 0 CTRL)", x = NULL, y = "Donors in stratum") +
      theme_pub_v2() +
      theme(plot.title = element_text(size = 9.6), axis.text.x = element_text(size = 6.8, angle = 24, hjust = 1), legend.position = "bottom")

    hp$rho <- as.numeric(hp$pseudobulk_logfc_spearman)
    hp$ds_lbl <- ifelse(grepl("10026", hp$dataset), "COVID-19", "MS (GSE144744)")
    hp$p_short <- gsub("pcs([0-9]+)_me([0-9]+)_be([0-9.]+)_te([0-9.]+)", "PC\\1/M\\2 (\\3/\\4)", hp$param_set_id)
    p_s7b <- ggplot(hp, aes(x = reorder(param_set_id, rho), y = rho, fill = ds_lbl)) +
      geom_col(position = position_dodge(width = 0.72), width = 0.65) +
      scale_x_discrete(labels = setNames(hp$p_short, hp$param_set_id)) +
      scale_fill_manual(values = c("COVID-19" = "#C43E2F", "MS (GSE144744)" = "#7C3AED"), name = NULL) +
      labs(title = "CellANOVA hyperparameter sweep (15k)", x = "Parameter setting", y = "Pseudobulk Spearman rho") +
      theme_pub_v2() +
      theme(plot.title = element_text(size = 9.6), axis.text.x = element_text(size = 6.2, angle = 24, hjust = 1), legend.position = "bottom")

    supp7 <- (p_s7a | p_s7b) + plot_annotation(tag_levels = "a") &
      theme(plot.tag = element_text(size = 12, face = "bold"))
    save_pub_figure_v2(supp7, file.path(fig_supp_dir, "cellanova", "supp_v2_cellanova_batch_audit_hyperparam"), width = 7.40, height = 4.00)
  }
}

main <- function() {
  build_fig1()
  build_fig2()
  build_fig3()
  build_fig4()
  build_fig5()
  build_fig6_if_ready()
  build_fig7()
  build_supp_figures()
  message("[v2_m7_figures] Completed figure generation.")
}

main()
