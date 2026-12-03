#!/usr/bin/env Rscript
# V2.1: Scientific Figure Redesign & Complete Supplementary Atlas.
# Uses R/common/v2_plot_theme.R (7.40 in / 188 mm width, 1:1 display typography,
# colorblind-safe palettes, PDF + SVG + 400 DPI PNG exports).
#
# Main figures (figures/v2_main/):
#   fig1_v2_study_design_three_cohorts.{pdf,svg,png}
#   fig2_v2_cellular_responses_ms_fine.{pdf,svg,png}
#   fig3_v2_ms_cross_modality_replication.{pdf,svg,png}
#   fig4_v2_pathway_landscapes_gsva_progeny.{pdf,svg,png}
#   fig5_v2_cross_cohort_replicability_ucell.{pdf,svg,png}
#   fig6_v2_cellanova_recovery_evaluation.{pdf,svg,png}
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

clean_pathway_full <- function(x) {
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
    REACTOME_TNFR2_NON_CANONICAL_NF_KB_PATHWAY = "TNFR2 non-canonical NF-kB (R)",
    HALLMARK_IL6_JAK_STAT3_SIGNALING = "IL-6 / JAK / STAT3 signaling (H)",
    HALLMARK_IL2_STAT5_SIGNALING = "IL-2 / STAT5 signaling (H)",
    REACTOME_TOLL_LIKE_RECEPTOR_CASCADES = "Toll-like receptor cascades (R)",
    REACTOME_TOLL_LIKE_RECEPTOR_TLR1_TLR2_CASCADE = "TLR1 / TLR2 cascade (R)",
    REACTOME_TOLL_LIKE_RECEPTOR_9_TLR9_CASCADE = "TLR9 cascade (R)",
    REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION = "Antigen cross-presentation (R)",
    REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION = "MHC class II presentation (R)",
    REACTOME_TCR_SIGNALING = "TCR signaling (R)",
    REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR = "BCR signaling (R)",
    HALLMARK_E2F_TARGETS = "E2F targets (H)",
    HALLMARK_G2M_CHECKPOINT = "G2M checkpoint (H)",
    HALLMARK_MYC_TARGETS_V1 = "MYC targets v1 (H)",
    HALLMARK_MTORC1_SIGNALING = "mTORC1 signaling (H)",
    HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Oxidative phosphorylation (H)",
    HALLMARK_GLYCOLYSIS = "Glycolysis (H)",
    REACTOME_NEUTROPHIL_DEGRANULATION = "Neutrophil degranulation (R)",
    REACTOME_NEDDYLATION = "Neddylation (R)",
    HALLMARK_SPERMATOGENESIS = "Spermatogenesis set* (H)",
    HALLMARK_HYPOXIA = "Hypoxia (H)",
    HALLMARK_COMPLEMENT = "Complement (H)",
    HALLMARK_TGF_BETA_SIGNALING = "TGF-beta signaling (H)",
    HALLMARK_PI3K_AKT_MTOR_SIGNALING = "PI3K / AKT / mTOR signaling (H)",
    HALLMARK_APOPTOSIS = "Apoptosis (H)",
    HALLMARK_HEME_METABOLISM = "Heme metabolism (H)"
  )
  out <- unname(mp[as.character(x)])
  fallback <- gsub("_", " ", sub("^(HALLMARK|REACTOME)_", "", as.character(x)))
  fallback <- paste0(toupper(substr(tolower(fallback), 1, 1)), substr(tolower(fallback), 2, nchar(fallback)))
  ifelse(is.na(out), fallback, out)
}

# ==============================================================================
# MAIN FIGURE 1: Three-Cohort Study Design & Reconciled Donor Accounting
# ==============================================================================
build_fig1 <- function() {
  message("[v2_fig1] Building Three-Cohort Study Design & Reconciled Donor Accounting...")

  # Panel a: Enlarged conceptual workflow with readable scientific terminology
  cards <- data.frame(
    id   = 1:8,
    xmin = c(0.10, 0.10, 0.10, 4.65, 7.80, 7.80, 7.80, 12.20),
    xmax = c(4.25, 4.25, 4.25, 7.35, 11.75, 11.75, 11.75, 15.30),
    ymin = c(3.25, 1.75, 0.25, 1.50, 3.25, 1.75, 0.25, 1.50),
    ymax = c(4.55, 3.05, 1.55, 3.30, 4.55, 3.05, 1.55, 3.30),
    fill = c("#FEF2F2", "#F5F3FF", "#EFF6FF", "#F0FDF4", "#FFF7ED", "#ECFDF5", "#F8FAFC", "#EFF6FF"),
    col  = c("#C43E2F", "#6B4C9A", "#2B6CB0", "#1B7F6E", "#C84B31", "#1B7F6E", "#334155", "#1B365D"),
    stringsAsFactors = FALSE
  )
  accents <- data.frame(
    xmin = cards$xmin, xmax = cards$xmin + 0.12,
    ymin = cards$ymin, ymax = cards$ymax, col = cards$col, stringsAsFactors = FALSE
  )
  card_txt <- data.frame(
    x     = c(0.32, 0.32, 0.32, 6.00, 8.02, 8.02, 8.02, 13.75),
    y_t   = c(4.15, 2.65, 1.15, 2.75, 4.15, 2.65, 1.15, 2.75),
    y_s   = c(3.62, 2.12, 0.62, 2.02, 3.62, 2.12, 0.62, 2.02),
    hjust = c(0, 0, 0, 0.5, 0, 0, 0, 0.5),
    title = c(
      "COVID-19 PBMC scRNA-seq",
      "MS PBMC scRNA-seq",
      "MS Sorted-Cell Bulk RNA-seq",
      "Donor QC &\nEligibility",
      "DE & Fine MS Subtypes",
      "Pathways & Regulators",
      "Mapping & Integration",
      "Two-Dimensional\nSynthesis"
    ),
    sub   = c(
      "81 acute COVID-19 vs 23 controls\n(553,807 cells; 130 unique donors)",
      "Primary (11v11) & secondary (20v21)\n(194,290 cells; 62 unique donors)",
      "Treatment-naive RRMS vs HC:\nCD4+ T, CD8+ T, CD14+ Mono (89)",
      "Raw donor counts;\n9 bulk GSMs excluded\n(marker QC)",
      "edgeR QL, limma-voom, 24 fine\nMS clusters, CLR composition",
      "Donor GSVA, fgsea, empirical\nCAMERA, PROGENy, CollecTRI",
      "Bidirectional Seurat mapping,\nMetaNeighbor, CellANOVA",
      "Within-cohort support\nvs cross-cohort\ncorroboration"
    ),
    col   = c("#991B1B", "#5B21B6", "#1E40AF", "#065F46", "#9A3412", "#065F46", "#1E293B", "#0F172A"),
    stringsAsFactors = FALSE
  )
  arrows_df <- data.frame(
    x    = c(4.25, 4.25, 4.25, 7.35, 7.35, 7.35, 11.75, 11.75, 11.75),
    y    = c(3.90, 2.40, 0.90, 2.80, 2.40, 2.00, 3.90, 2.40, 0.90),
    xend = c(4.65, 4.65, 4.65, 7.80, 7.80, 7.80, 12.20, 12.20, 12.20),
    yend = c(2.70, 2.40, 2.10, 3.90, 2.40, 0.90, 2.70, 2.40, 2.10)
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
              fontface = "bold", size = 2.40, lineheight = 0.92) +
    geom_text(data = card_txt, aes(x = x, y = y_s, label = sub, hjust = hjust),
              color = "#334155", size = 1.92, lineheight = 0.95) +
    coord_cartesian(xlim = c(0, 15.40), ylim = c(0.10, 4.70), expand = FALSE) +
    labs(title = "Conceptual three-cohort analytical workflow (schematic)") +
    theme_void(base_size = 9.5) +
    theme(
      plot.title = element_text(color = "#0F172A", size = 9.8, face = "bold", margin = margin(b = 3)),
      plot.margin = margin(2, 3, 2, 3)
    )

  # Panel b: Non-overlapping donor accounting from results/v2_donor_accounting_reconciled.tsv
  da <- read_tsv_strict(file.path(res_dir, "v2_donor_accounting_reconciled.tsv"))
  da$total_unique_donors_audited <- as.integer(da$total_unique_donors_audited)
  da$primary_unique_donors <- as.integer(da$primary_unique_donors)
  da$secondary_only_unique_donors <- as.integer(da$secondary_only_unique_donors)
  da$purely_excluded_unique_donors <- as.integer(da$purely_excluded_unique_donors)
  da$repeat_biological_samples <- as.integer(da$repeat_biological_samples)
  da$total_biological_samples <- as.integer(da$total_biological_samples)
  da$technical_libraries_or_lanes <- as.integer(da$technical_libraries_or_lanes)

  da$cohort_disp <- ifelse(
    grepl("10026", da$dataset), "COVID-19 PBMC\nscRNA-seq",
    ifelse(grepl("144744", da$dataset), "MS PBMC\nscRNA-seq", "MS Sorted-Cell\nBulk RNA-seq")
  )
  cohort_lvls <- c("COVID-19 PBMC\nscRNA-seq", "MS PBMC\nscRNA-seq", "MS Sorted-Cell\nBulk RNA-seq")

  da_long <- rbind(
    data.frame(cohort = da$cohort_disp, cat = "Primary analysis", n = da$primary_unique_donors, stringsAsFactors = FALSE),
    data.frame(cohort = da$cohort_disp, cat = "Secondary-only", n = da$secondary_only_unique_donors, stringsAsFactors = FALSE),
    data.frame(cohort = da$cohort_disp, cat = "Purely excluded", n = da$purely_excluded_unique_donors, stringsAsFactors = FALSE)
  )
  da_long$cohort <- factor(da_long$cohort, levels = cohort_lvls)
  da_long$cat <- factor(da_long$cat, levels = c("Purely excluded", "Secondary-only", "Primary analysis"))

  da$cohort <- factor(da$cohort_disp, levels = cohort_lvls)
  da$top_lbl <- ifelse(
    grepl("10026", da$dataset),
    sprintf("n = %d\n(%d samples;\n%d repeats)", da$total_unique_donors_audited, da$total_biological_samples, da$repeat_biological_samples),
    ifelse(
      grepl("144744", da$dataset),
      sprintf("n = %d\n(%d samples;\n%d lanes; %d rep.)", da$total_unique_donors_audited, da$total_biological_samples, da$technical_libraries_or_lanes, da$repeat_biological_samples),
      sprintf("n = %d\n(247 profiles;\n76/6/7 3/2/1-comp;\n%d libs)", da$total_unique_donors_audited, da$technical_libraries_or_lanes)
    )
  )

  p_b <- ggplot(da_long, aes(x = cohort, y = n, fill = cat)) +
    geom_col(width = 0.56, color = "#1E293B", linewidth = 0.28) +
    geom_text(
      aes(label = ifelse(n >= 15, as.character(n), ""),
          color = ifelse(cat == "Primary analysis", "white", "#0F172A")),
      position = position_stack(vjust = 0.5),
      size = 2.55, fontface = "bold"
    ) +
    scale_color_identity() +
    geom_text(
      data = da,
      aes(x = cohort, y = total_unique_donors_audited + 5, label = top_lbl),
      vjust = 0, size = 2.00, fontface = "bold", color = "#1E293B", lineheight = 0.90, inherit.aes = FALSE
    ) +
    scale_fill_manual(
      values = c("Primary analysis" = "#1B7F6E", "Secondary-only" = "#D18A27", "Purely excluded" = "#CBD5E1"),
      breaks = c("Primary analysis", "Secondary-only", "Purely excluded"),
      name = NULL
    ) +
    scale_y_continuous(limits = c(0, 215), breaks = c(0, 50, 100, 150)) +
    labs(
      title = "Reconciled unique donor accounting",
      subtitle = "336 unique donors (215 primary; 234 prim./sec.)",
      x = NULL, y = "Unique donors (n)"
    ) +
    theme_pub_v2() +
    theme(
      plot.title = element_text(size = 9.3),
      plot.subtitle = element_text(size = 7.4),
      axis.text.x = element_text(size = 7.3),
      legend.position = "bottom",
      legend.text = element_text(size = 7.2),
      legend.key.size = unit(7.8, "pt")
    ) +
    guides(fill = guide_legend(nrow = 1))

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
      cohort = ifelse(cov_d$group == "COVID", "COVID Case", "COVID Ctrl"),
      arm_type = ifelse(cov_d$group == "COVID", "Case", "Control"),
      age = as.numeric(cov_d$age_mid), stringsAsFactors = FALSE
    ),
    data.frame(
      cohort = ifelse(ms_d$group == "MS2", "MS scRNA Case", "MS scRNA Ctrl"),
      arm_type = ifelse(ms_d$group == "MS2", "Case", "Control"),
      age = as.numeric(ms_d$age_sampling), stringsAsFactors = FALSE
    ),
    data.frame(
      cohort = ifelse(g137_u$group == "RR", "MS Bulk Case", "MS Bulk Ctrl"),
      arm_type = ifelse(g137_u$group == "RR", "Case", "Control"),
      age = suppressWarnings(as.numeric(g137_u$age_at_exam)), stringsAsFactors = FALSE
    )
  )
  age_df <- age_df[is.finite(age_df$age), , drop = FALSE]
  age_df$cohort <- factor(age_df$cohort, levels = c(
    "COVID Case", "COVID Ctrl",
    "MS scRNA Case", "MS scRNA Ctrl",
    "MS Bulk Case", "MS Bulk Ctrl"
  ))

  p_c <- ggplot(age_df, aes(x = cohort, y = age, fill = arm_type)) +
    geom_violin(alpha = 0.25, color = NA, trim = TRUE) +
    geom_boxplot(width = 0.40, outlier.size = 0.7, linewidth = 0.35) +
    scale_fill_manual(values = c("Case" = "#C43E2F", "Control" = "#2B6CB0"), name = NULL) +
    labs(
      title = "Primary donor age",
      subtitle = "Older COVID-19 vs younger RRMS",
      x = NULL, y = "Age (years)"
    ) +
    theme_pub_v2() +
    theme(
      plot.title = element_text(size = 9.3),
      plot.subtitle = element_text(size = 7.4),
      axis.text.x = element_text(size = 6.9, angle = 26, hjust = 1),
      legend.position = "bottom",
      legend.text = element_text(size = 7.2),
      legend.key.size = unit(7.8, "pt")
    )

  # Panel d: Horizontal stacked PBMC composition + sorted bulk profile summary
  comp_d <- read_tsv_strict(file.path(res_dir, "m2_composition_donor.tsv"))
  comp_d$prop <- as.numeric(comp_d$prop)
  mean_prop <- aggregate(prop ~ dataset + cell_type, data = comp_d, FUN = mean)
  mean_prop$cohort <- ifelse(
    grepl("10026", mean_prop$dataset),
    "COVID-19 PBMC scRNA-seq",
    "MS PBMC scRNA-seq"
  )
  mean_prop$cell_lbl <- factor(format_celltype(mean_prop$cell_type), levels = CELLTYPE_ORDER)

  p_d <- ggplot(mean_prop, aes(x = cohort, y = 100 * prop, fill = cell_lbl)) +
    geom_col(width = 0.56, color = "white", linewidth = 0.25) +
    coord_flip() +
    scale_fill_manual(values = PAL_CELLTYPE, name = NULL) +
    scale_y_continuous(limits = c(0, 101), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
    labs(
      title = "Mean PBMC composition in single-cell cohorts",
      subtitle = "MS sorted bulk (89 primary donors, 247 profiles): CD4+ T (63v18), CD8+ T (62v20), CD14+ Mono (64v20)",
      x = NULL, y = "Mean proportion (%)"
    ) +
    theme_pub_v2() +
    theme(
      plot.title = element_text(size = 9.4),
      plot.subtitle = element_text(size = 7.3),
      axis.text.y = element_text(size = 8.0),
      legend.position = "bottom",
      legend.text = element_text(size = 7.2),
      legend.key.size = unit(7.8, "pt")
    ) +
    guides(fill = guide_legend(nrow = 1))

  fig1 <- p_a / (p_b | p_c) / p_d +
    plot_layout(heights = c(1.18, 1.25, 0.58), widths = c(1.08, 0.95)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig1, file.path(fig_main_dir, "fig1_v2_study_design_three_cohorts"), width = 7.40, height = 7.50)
}

# ==============================================================================
# MAIN FIGURE 2: Cellular Responses & Fine-Grained MS Subclusters
# ==============================================================================
build_fig2 <- function() {
  message("[v2_fig2] Building Cellular Responses & Fine MS Subclusters...")

  # Panel a: Primary MS scRNA-seq K=24 fine-cluster UMAP
  ms_umap <- read_gz_tsv(file.path(scratch_root, "intermediates", "m2", "ms_umap_viz.tsv.gz"))
  ms_umap <- ms_umap[ms_umap$group %in% c("MS2", "HI2"), , drop = FALSE]
  ms_umap$fine_cl <- sub("^[^:]+:", "", as.character(ms_umap$author_cell_type))
  set.seed(42L)
  if (nrow(ms_umap) > 12000L) {
    ms_umap <- ms_umap[sample(nrow(ms_umap), 12000L), , drop = FALSE]
  }
  cents <- aggregate(cbind(umap_1, umap_2) ~ fine_cl + canonical_cell_type, data = ms_umap, FUN = stats::median)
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
      bg.color = "white", bg.r = 0.12, max.overlaps = 24, box.padding = 0.18, seed = 42
    ) +
    scale_color_manual(values = PAL_CELLTYPE, name = NULL) +
    labs(title = "MS fine subclusters (Primary 11v11)", x = "UMAP 1", y = "UMAP 2") +
    theme_umap_pub_v2() +
    theme(plot.title = element_text(size = 9.4), legend.position = "bottom", legend.text = element_text(size = 7.0), legend.key.size = unit(7.5, "pt")) +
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
      hjust = 0, size = 2.1, color = "#1E293B"
    ) +
    scale_fill_manual(values = PAL_LINEAGE, guide = "none") +
    scale_alpha_identity() +
    scale_x_continuous(limits = c(0, 1.38), breaks = c(0, 0.5, 1.0)) +
    labs(title = "Fine vs broad logFC", x = "Spearman rho", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.4), axis.text.y = element_text(size = 6.7))

  # Panel c: MS fine-cluster CLR tests (whole-PBMC & parent-lineage) + COVID Nonclassical Mono benchmark
  clr_ms <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_composition_tests.tsv"))
  clr_ms_p <- clr_ms[clr_ms$cohort_scope == "primary", , drop = FALSE]
  clr_ms_p$lm_clr_est <- as.numeric(clr_ms_p$lm_clr_est)
  clr_ms_p$lm_clr_se <- as.numeric(clr_ms_p$lm_clr_se)
  clr_ms_p$lm_clr_p <- as.numeric(clr_ms_p$lm_clr_p)
  clr_ms_p$lm_clr_fdr <- as.numeric(clr_ms_p$lm_clr_fdr)
  top_ms_clr <- clr_ms_p[order(clr_ms_p$lm_clr_p), , drop = FALSE]
  top_ms_clr <- utils::head(top_ms_clr, 12L)
  top_ms_clr$label <- paste0(top_ms_clr$cluster_name, " (", ifelse(top_ms_clr$denominator_scope == "whole_pbmc", "Whole", "Parent"), ")")

  clr_cov <- read_tsv_strict(file.path(res_dir, "m2_composition_clr_tests.tsv"))
  cov_nc <- clr_cov[clr_cov$dataset == "COVID19_EMTAB10026" & clr_cov$cell_type == "Nonclassical_Mono", , drop = FALSE]
  clr_df <- rbind(
    data.frame(
      label = "COVID-19 Nonclassical Mono (FDR=0.0018)*",
      est = as.numeric(cov_nc$lm_clr_est[1L]),
      se = NA_real_,
      fdr = as.numeric(cov_nc$lm_clr_fdr[1L]),
      pval = as.numeric(cov_nc$lm_clr_p[1L]),
      grp = "COVID-19 (FDR < 0.05; point est.)",
      stringsAsFactors = FALSE
    ),
    data.frame(
      label = paste0("MS ", top_ms_clr$label),
      est = top_ms_clr$lm_clr_est,
      se = top_ms_clr$lm_clr_se,
      fdr = top_ms_clr$lm_clr_fdr,
      pval = top_ms_clr$lm_clr_p,
      grp = ifelse(top_ms_clr$lm_clr_p < 0.05, "MS nominal P < 0.05 (all FDR >= 0.115)", "MS nonsignificant"),
      stringsAsFactors = FALSE
    )
  )
  clr_df$label <- factor(clr_df$label, levels = rev(clr_df$label))

  p_c <- ggplot(clr_df, aes(x = est, y = label, color = grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_errorbar(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), width = 0.25, linewidth = 0.45, orientation = "y", na.rm = TRUE) +
    geom_point(aes(shape = is.na(se)), size = 2.1) +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 15), guide = "none") +
    scale_color_manual(
      values = c("COVID-19 (FDR < 0.05; point est.)" = "#C43E2F",
                 "MS nominal P < 0.05 (all FDR >= 0.115)" = "#D18A27",
                 "MS nonsignificant" = "#64748B"),
      name = NULL
    ) +
    labs(
      title = "Relative compositional CLR shifts",
      subtitle = "*Point estimate only (SE not reported in V1 table)",
      x = "Adjusted CLR estimate (95% CI)", y = NULL
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.4), plot.subtitle = element_text(size = 7.0),
          axis.text.y = element_text(size = 6.7), legend.position = "bottom", legend.text = element_text(size = 6.9)) +
    guides(color = guide_legend(ncol = 1))

  # Panel d: Pan-cohort FDR<0.05 DEG counts across compartments
  de_cov_ct <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_covid.tsv"))
  de_ms_ct <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_ms_primary.tsv"))
  de_137_sum <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_summary.tsv"))

  cnt_cov <- aggregate(FDR ~ cell_type, data = de_cov_ct, FUN = function(x) sum(as.numeric(x) < 0.05))
  cnt_cov$cohort <- "COVID-19 PBMC scRNA-seq (81 vs 23)"
  cnt_ms <- aggregate(FDR ~ cell_type, data = de_ms_ct, FUN = function(x) sum(as.numeric(x) < 0.05))
  cnt_ms$cohort <- "MS Primary PBMC scRNA-seq (11 vs 11)"
  cnt_137 <- data.frame(
    cell_type = ifelse(de_137_sum$cell_type == "CD14_Mono", "Classical_Mono", de_137_sum$cell_type),
    FDR = as.integer(de_137_sum$n_sig_edger_fdr05),
    cohort = "MS Sorted-Cell Bulk RNA-seq (62-64 vs 18-20)",
    stringsAsFactors = FALSE
  )
  deg_df <- rbind(cnt_cov, cnt_ms, cnt_137)
  deg_df$cell_type <- factor(deg_df$cell_type, levels = c(
    "CD4_T", "CD8_T", "Classical_Mono", "Nonclassical_Mono", "NK", "B"
  ))
  deg_df$cohort <- factor(deg_df$cohort, levels = c(
    "COVID-19 PBMC scRNA-seq (81 vs 23)",
    "MS Sorted-Cell Bulk RNA-seq (62-64 vs 18-20)",
    "MS Primary PBMC scRNA-seq (11 vs 11)"
  ))

  p_d <- ggplot(deg_df, aes(x = cell_type, y = FDR + 1, fill = cohort)) +
    geom_col(position = position_dodge(width = 0.84), width = 0.68, color = "#1E293B", linewidth = 0.22) +
    geom_text(aes(label = FDR), position = position_dodge(width = 0.84), vjust = -0.45, size = 1.95) +
    scale_y_log10(limits = c(1, 22000), breaks = c(1, 10, 100, 1000, 5000), labels = c("0", "10", "100", "1k", "5k")) +
    scale_fill_manual(values = c(
      "COVID-19 PBMC scRNA-seq (81 vs 23)" = "#C43E2F",
      "MS Sorted-Cell Bulk RNA-seq (62-64 vs 18-20)" = "#2B6CB0",
      "MS Primary PBMC scRNA-seq (11 vs 11)" = "#7C3AED"
    ), name = NULL) +
    scale_x_discrete(labels = c("CD4+ T", "CD8+ T", "CD14+/Cl.\nMono", "Noncl.\nMono", "NK", "B")) +
    labs(title = "Compartment DEGs (BH FDR < 0.05)", x = NULL, y = "Significant DEGs") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.4), axis.text.x = element_text(size = 7.2, angle = 18, hjust = 1), legend.position = "bottom", legend.text = element_text(size = 6.9)) +
    guides(fill = guide_legend(ncol = 1))

  fig2 <- (p_a | p_b) / (p_c | p_d) +
    plot_layout(widths = c(1.10, 1.00), heights = c(1.12, 1.0)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig2, file.path(fig_main_dir, "fig2_v2_cellular_responses_ms_fine"), width = 7.40, height = 6.75)
}

# ==============================================================================
# MAIN FIGURE 3: Independent MS Bulk Volcanos & Cross-Modality Replication
# ==============================================================================
build_fig3 <- function() {
  message("[v2_fig3] Building MS Cross-Modality Replication & Sorted-Cell Bulk Volcanos...")

  de_137_cd4 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd4.tsv"))
  de_137_cd8 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd8.tsv"))
  de_137_cd14 <- read_tsv_strict(file.path(res_dir, "v2_m1_gse137143_de_cd14.tsv"))
  de_144_prim <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_ms_primary.tsv"))
  de_144_sec <- read_tsv_strict(file.path(get_v2_intermediates_dir("m6"), "gse144744_broad_secondary_de.tsv"))
  gr <- read_tsv_strict(file.path(res_dir, "v2_m6_ms_cross_modality_gene_replication.tsv"))

  # Panel a: Global logFC scatter for BOTH Primary (11v11) and Secondary (20v21)
  mk_pair <- function(d144, d137, comp_lbl, scope_lbl, scope_key, matched_key) {
    cm <- intersect(d144$gene_symbol, d137$gene_symbol)
    a <- d144[match(cm, d144$gene_symbol), ]
    b <- d137[match(cm, d137$gene_symbol), ]
    gr_hit <- gr[gr$matched_cell_type == matched_key & gr$gse144744_scope == scope_key &
                   gr$candidate_definition_cohort == "GSE144744" & gr$replication_tier == "exploratory_top50_p05", , drop = FALSE]
    n_univ <- if (nrow(gr_hit) == 1L) as.integer(gr_hit$n_common_eligible_genes) else length(cm)
    rho_val <- stats::cor(as.numeric(a$logFC), as.numeric(b$logFC), method = "spearman")
    data.frame(
      gene = cm,
      comp = comp_lbl,
      scope = scope_lbl,
      n_univ = n_univ,
      rho_val = rho_val,
      logFC_sc = as.numeric(a$logFC),
      logFC_bulk = as.numeric(b$logFC),
      p_sc = as.numeric(a$PValue),
      fdr_bulk = as.numeric(b$FDR),
      stringsAsFactors = FALSE
    )
  }

  sc_df <- rbind(
    mk_pair(de_144_prim[de_144_prim$cell_type == "CD4_T", ], de_137_cd4, "CD4+ T", "Primary\n(11 vs 11)", "primary_MS2_vs_HI2", "CD4_T_vs_CD4_T"),
    mk_pair(de_144_prim[de_144_prim$cell_type == "CD8_T", ], de_137_cd8, "CD8+ T", "Primary\n(11 vs 11)", "primary_MS2_vs_HI2", "CD8_T_vs_CD8_T"),
    mk_pair(de_144_prim[de_144_prim$cell_type == "Classical_Mono", ], de_137_cd14, "Mono (Cl. / CD14+)", "Primary\n(11 vs 11)", "primary_MS2_vs_HI2", "Classical_Mono_vs_CD14_Mono"),
    mk_pair(de_144_sec[de_144_sec$cell_type == "CD4_T", ], de_137_cd4, "CD4+ T", "Secondary\n(20 vs 21)", "secondary_MS1_MS2_vs_HI1_HI2", "CD4_T_vs_CD4_T"),
    mk_pair(de_144_sec[de_144_sec$cell_type == "CD8_T", ], de_137_cd8, "CD8+ T", "Secondary\n(20 vs 21)", "secondary_MS1_MS2_vs_HI1_HI2", "CD8_T_vs_CD8_T"),
    mk_pair(de_144_sec[de_144_sec$cell_type == "Classical_Mono", ], de_137_cd14, "Mono (Cl. / CD14+)", "Secondary\n(20 vs 21)", "secondary_MS1_MS2_vs_HI1_HI2", "Classical_Mono_vs_CD14_Mono")
  )
  sc_df$comp <- factor(sc_df$comp, levels = c("CD4+ T", "CD8+ T", "Mono (Cl. / CD14+)"))
  sc_df$scope <- factor(sc_df$scope, levels = c("Primary\n(11 vs 11)", "Secondary\n(20 vs 21)"))

  # Highlight documented candidates strictly in their relevant scope/compartment + NAE1
  hi_rules <- data.frame(
    scope = c("Primary\n(11 vs 11)", "Primary\n(11 vs 11)",
              "Secondary\n(20 vs 21)", "Secondary\n(20 vs 21)", "Secondary\n(20 vs 21)", "Secondary\n(20 vs 21)",
              "Primary\n(11 vs 11)", "Secondary\n(20 vs 21)"),
    comp  = c("CD4+ T", "CD8+ T", "CD8+ T", "CD8+ T", "CD8+ T", "Mono (Cl. / CD14+)", "CD8+ T", "CD8+ T"),
    gene  = c("BRD4", "BRD4", "TNFRSF9", "RNF26", "FBXO7", "DAG1", "NAE1", "NAE1"),
    stringsAsFactors = FALSE
  )
  sc_hi <- merge(sc_df, hi_rules, by = c("scope", "comp", "gene"))
  sc_hi$comp <- factor(sc_hi$comp, levels = c("CD4+ T", "CD8+ T", "Mono (Cl. / CD14+)"))
  sc_hi$scope <- factor(sc_hi$scope, levels = c("Primary\n(11 vs 11)", "Secondary\n(20 vs 21)"))

  # Subsample background per facet for crisp lightweight vector rendering
  set.seed(123L)
  bg_list <- list()
  for (sp in levels(sc_df$scope)) {
    for (cp in levels(sc_df$comp)) {
      sub <- sc_df[sc_df$scope == sp & sc_df$comp == cp, , drop = FALSE]
      if (nrow(sub) > 2000L) sub <- sub[sample.int(nrow(sub), 2000L), , drop = FALSE]
      bg_list[[paste(sp, cp)]] <- sub
    }
  }
  sc_bg <- do.call(rbind, bg_list)

  anno_a <- unique(sc_df[, c("comp", "scope", "rho_val", "n_univ")])
  anno_a$txt <- sprintf("rho = %.3f\nn = %s", anno_a$rho_val, format(anno_a$n_univ, big.mark = ","))

  p_a <- ggplot(sc_bg, aes(x = logFC_bulk, y = logFC_sc)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_point(size = 0.32, alpha = 0.22, color = "#64748B") +
    geom_point(data = sc_hi, aes(color = comp), size = 1.65) +
    ggrepel::geom_text_repel(
      data = sc_hi, aes(label = gene),
      size = 2.05, fontface = "bold", color = "#0F172A",
      bg.color = "white", bg.r = 0.12, max.overlaps = 15, box.padding = 0.22, seed = 123
    ) +
    geom_text(
      data = anno_a, aes(x = -Inf, y = Inf, label = txt),
      hjust = -0.07, vjust = 1.18, size = 2.15, fontface = "bold", color = "#0F172A", lineheight = 0.90
    ) +
    facet_grid(scope ~ comp) +
    scale_color_manual(values = c("CD4+ T" = "#2B6CB0", "CD8+ T" = "#1B7F6E", "Mono (Cl. / CD14+)" = "#DD6B20"), guide = "none") +
    scale_x_continuous(breaks = c(-1.0, 0.0, 1.0)) +
    coord_cartesian(xlim = c(-1.4, 1.4), ylim = c(-2.8, 2.8)) +
    labs(
      title = "MS cross-modality log2FC concordance (scRNA-seq vs sorted bulk RNA-seq)",
      subtitle = "Primary treatment-naive (11 vs 11) shows zero global replication; secondary (20 vs 21) embeds primary donors",
      x = "Sorted-cell bulk log2FC (GSE137143)", y = "PBMC scRNA-seq log2FC (GSE144744)"
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.5), plot.subtitle = element_text(size = 7.5),
          strip.text = element_text(size = 7.8))

  # Panel b: Sorted-cell bulk MS volcano plots (CD4+ T, CD8+ T, CD14+ Mono)
  prep_volcano <- function(df, comp_title, curated_markers) {
    d <- df[, c("gene_symbol", "logFC", "PValue", "FDR", "n_cases", "n_controls")]
    d$logFC <- as.numeric(d$logFC)
    d$FDR <- as.numeric(d$FDR)
    d$neg_log10_fdr <- -log10(pmax(d$FDR, 1e-12))
    d$comp_title <- comp_title
    d$dir_cls <- ifelse(
      d$FDR < 0.05 & d$logFC > 0, "Up (FDR < 0.05)",
      ifelse(d$FDR < 0.05 & d$logFC < 0, "Down (FDR < 0.05)", "NS")
    )
    d$is_curated <- d$gene_symbol %in% curated_markers

    # Documented label selection:
    # 1) Top 2 FDR-significant named genes (excluding uncharacterized LOC*/RNR*/SNOR*/RPL*P* symbols) per direction
    # 2) Curated/exploratory markers relevant to that compartment
    is_clean_name <- !grepl("^(LOC[0-9]|RNR[0-9]|SNOR|RPL.*P[0-9]|MT-)", d$gene_symbol)
    top_up <- utils::head(d[d$FDR < 0.05 & d$logFC > 0 & is_clean_name, ][order(d[d$FDR < 0.05 & d$logFC > 0 & is_clean_name, "FDR"]), "gene_symbol"], 2L)
    top_dn <- utils::head(d[d$FDR < 0.05 & d$logFC < 0 & is_clean_name, ][order(d[d$FDR < 0.05 & d$logFC < 0 & is_clean_name, "FDR"]), "gene_symbol"], 3L)
    lbl_genes <- unique(c(top_up, top_dn, curated_markers))
    d$show_lbl <- d$gene_symbol %in% lbl_genes
    d
  }

  v_cd4 <- prep_volcano(de_137_cd4, "CD4+ T (63v18; 288 DEGs)", c("BRD4", "NAE1"))
  v_cd8 <- prep_volcano(de_137_cd8, "CD8+ T (62v20; 322 DEGs)", c("TNFRSF9", "RNF26", "FBXO7", "NAE1", "BRD4"))
  v_cd14 <- prep_volcano(de_137_cd14, "CD14+ Mono (64v20; 767 DEGs)", c("DAG1", "BRD4", "RNF26"))

  v_all <- rbind(v_cd4, v_cd8, v_cd14)
  v_all$comp_title <- factor(v_all$comp_title, levels = c(
    "CD4+ T (63v18; 288 DEGs)",
    "CD8+ T (62v20; 322 DEGs)",
    "CD14+ Mono (64v20; 767 DEGs)"
  ))
  v_all$dir_cls <- factor(v_all$dir_cls, levels = c("Down (FDR < 0.05)", "Up (FDR < 0.05)", "NS"))

  # Subsample NS background for fast clean vector rendering
  set.seed(456L)
  v_sig <- v_all[v_all$dir_cls != "NS" | v_all$show_lbl, , drop = FALSE]
  v_ns <- v_all[v_all$dir_cls == "NS" & !v_all$show_lbl, , drop = FALSE]
  if (nrow(v_ns) > 6000L) v_ns <- v_ns[sample.int(nrow(v_ns), 6000L), , drop = FALSE]
  v_plot <- rbind(v_ns, v_sig)
  v_lbl <- v_all[v_all$show_lbl, , drop = FALSE]

  p_b <- ggplot(v_plot, aes(x = logFC, y = neg_log10_fdr)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#475569", linewidth = 0.38) +
    geom_vline(xintercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = 0.35) +
    geom_point(data = v_plot[v_plot$dir_cls == "NS", ], color = "#CBD5E1", size = 0.45, alpha = 0.45) +
    geom_point(data = v_plot[v_plot$dir_cls != "NS", ], aes(color = dir_cls), size = 0.75, alpha = 0.80) +
    geom_point(data = v_lbl[v_lbl$is_curated, ], shape = 21, fill = "#F59E0B", color = "#0F172A", size = 2.0, stroke = 0.45) +
    ggrepel::geom_text_repel(
      data = v_lbl, aes(label = gene_symbol, fontface = ifelse(is_curated, "bold", "plain")),
      size = 1.90, color = "#0F172A", bg.color = "white", bg.r = 0.12,
      max.overlaps = 35, box.padding = 0.25, point.padding = 0.15, force = 6, min.segment.length = 0.04, seed = 456
    ) +
    facet_wrap(~comp_title, nrow = 1) +
    scale_color_manual(values = c("Down (FDR < 0.05)" = "#2B6CB0", "Up (FDR < 0.05)" = "#C43E2F"), name = NULL) +
    coord_cartesian(xlim = c(-2.8, 1.4), ylim = c(0, 5.0)) +
    labs(
      title = "Sorted-cell bulk MS differential expression (GSE137143; treatment-naive RRMS vs HC)",
      subtitle = "Top named FDR hits + curated markers (gold: NAE1, BRD4, TNFRSF9, RNF26, FBXO7, DAG1)",
      x = "Bulk log2 Fold Change (RRMS vs HC)", y = "-log10(BH FDR)"
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.5), plot.subtitle = element_text(size = 7.3),
          strip.text = element_text(size = 7.6), legend.position = "bottom", legend.text = element_text(size = 7.4))

  # Panel c: Exploratory scRNA -> Bulk candidate highlights (dynamic from v2_m6_exploratory_candidate_highlights.tsv)
  eh <- read_tsv_strict(file.path(res_dir, "v2_m6_exploratory_candidate_highlights.tsv"))
  eh_exp <- eh[eh$replication_tier == "exploratory_top50_p05", , drop = FALSE]
  eh_exp$comp_s <- ifelse(grepl("CD4", eh_exp$matched_cell_type), "CD4+ T",
                          ifelse(grepl("CD8", eh_exp$matched_cell_type), "CD8+ T", "Mono"))
  eh_exp$scope_s <- ifelse(grepl("primary", eh_exp$gse144744_scope), "Prim. 11v11", "Sec. 20v21")
  eh_exp$lbl <- sprintf("%s (%s, %s)", eh_exp$gene_symbol, eh_exp$comp_s, eh_exp$scope_s)
  eh_exp$lbl <- factor(eh_exp$lbl, levels = rev(eh_exp$lbl))
  eh_exp$disc_lfc <- as.numeric(eh_exp$disc_logFC)
  eh_exp$targ_lfc <- as.numeric(eh_exp$targ_logFC)
  eh_exp$targ_bh <- as.numeric(eh_exp$targ_cohort_BH_FDR)

  eh_long <- rbind(
    data.frame(lbl = eh_exp$lbl, cohort = "Discovery scRNA (GSE144744; disc. FDR >= 0.76)", lfc = eh_exp$disc_lfc, targ_bh = eh_exp$targ_bh, stringsAsFactors = FALSE),
    data.frame(lbl = eh_exp$lbl, cohort = "Target Bulk (GSE137143; BH over n=50)", lfc = eh_exp$targ_lfc, targ_bh = eh_exp$targ_bh, stringsAsFactors = FALSE)
  )
  eh_exp$anno <- sprintf("BH=%.3f (n=50)", eh_exp$targ_bh)

  p_c <- ggplot(eh_long, aes(x = lfc, y = lbl, color = cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
    geom_segment(data = eh_exp, aes(x = targ_lfc, xend = disc_lfc, y = lbl, yend = lbl),
                 color = "#CBD5E1", linewidth = 0.7, inherit.aes = FALSE) +
    geom_point(size = 2.3) +
    geom_text(data = eh_exp, aes(x = pmax(disc_lfc, targ_lfc) + 0.06, y = lbl, label = anno),
              hjust = 0, size = 2.0, color = "#0F172A", fontface = "bold", inherit.aes = FALSE) +
    scale_color_manual(values = c(
      "Discovery scRNA (GSE144744; disc. FDR >= 0.76)" = "#7C3AED",
      "Target Bulk (GSE137143; BH over n=50)" = "#1B7F6E"
    ), name = NULL) +
    scale_x_continuous(limits = c(0, 1.95)) +
    labs(
      title = "Exploratory sc->Bulk candidates",
      subtitle = "Top-50 P<0.05; overlapping donors",
      x = "log2 Fold Change", y = NULL
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.0), plot.subtitle = element_text(size = 6.8),
          axis.text.y = element_text(size = 6.9), legend.position = "bottom", legend.text = element_text(size = 6.6)) +
    guides(color = guide_legend(ncol = 1))

  # Panel d: ARHGEF25 compartment status (tested nonsignificant vs filtered/not tested)
  ar <- read_tsv_strict(file.path(res_dir, "v2_m6_arhgef25_replication_check.tsv"))
  ar$logFC_num <- suppressWarnings(as.numeric(ar$logFC))
  ar$fdr_num <- suppressWarnings(as.numeric(ar$FDR))
  ar$lbl <- c(
    "scRNA Whole (edgeR)", "scRNA Whole (voom)", "scRNA Whole (20v21)",
    "scRNA CD4+ T", "scRNA CD8+ T", "scRNA Cl. Mono",
    "Bulk CD4+ T (tested)", "Bulk CD8+ T (tested)", "Bulk CD14+ Mono (filt.)"
  )
  ar$lbl <- factor(ar$lbl, levels = rev(ar$lbl))
  ar$cohort <- ifelse(
    grepl("144744", ar$dataset), "scRNA (2/11 control donors in 1 batch)",
    ifelse(is.na(ar$fdr_num), "Bulk filtered (not formally tested)", "Bulk tested (nonsignificant)")
  )
  ar$disp_lfc <- ifelse(is.na(ar$logFC_num), 0, ar$logFC_num)
  ar$txt_lbl <- ifelse(
    is.na(ar$fdr_num),
    "Filtered (20/64, 6/20)",
    sprintf("FDR=%.3f (%d/%d)", ar$fdr_num, ar$n_nonzero_controls, ar$n_controls)
  )

  p_d <- ggplot(ar, aes(x = disp_lfc, y = lbl, fill = cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_col(width = 0.66, color = "#1E293B", linewidth = 0.2) +
    geom_text(aes(
      label = txt_lbl,
      x = ifelse(disp_lfc < -2, disp_lfc - 0.35, 0.35),
      hjust = ifelse(disp_lfc < -2, 1, 0)
    ), size = 1.80, color = "#0F172A") +
    scale_fill_manual(values = c(
      "scRNA (2/11 control donors in 1 batch)" = "#D18A27",
      "Bulk tested (nonsignificant)" = "#2B6CB0",
      "Bulk filtered (not formally tested)" = "#94A3B8"
    ), name = NULL) +
    scale_x_continuous(limits = c(-22.5, 16.5), breaks = c(-15, -10, -5, 0, 5)) +
    labs(
      title = "ARHGEF25 compartment audit",
      subtitle = "CD4/CD8 tested NS; CD14+ filtered",
      x = "log2 Fold Change", y = NULL
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.0), plot.subtitle = element_text(size = 6.8),
          axis.text.y = element_text(size = 6.8), legend.position = "bottom", legend.text = element_text(size = 6.6)) +
    guides(fill = guide_legend(ncol = 1))

  fig3 <- p_a / p_b / (p_c | p_d) +
    plot_layout(heights = c(1.25, 1.05, 0.95), widths = c(1.0, 1.05)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig3, file.path(fig_main_dir, "fig3_v2_ms_cross_modality_replication"), width = 7.40, height = 8.70)
}

# ==============================================================================
# MAIN FIGURE 4: Pathway Landscapes (GSVA, PROGENy, CD14+ Highlights & 5-Tier)
# ==============================================================================
build_fig4 <- function() {
  message("[v2_fig4] Building GSVA, PROGENy & Two-Dimensional Evidence Synthesis Figure...")

  gsva_eff <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_disease_effects.tsv"))
  prog_eff <- read_tsv_strict(file.path(res_dir, "v2_m5_progeny_disease_effects.tsv"))
  ft <- read_tsv_strict(file.path(res_dir, "v2_m6_five_tier_evidence_synthesis.tsv"))

  # Cohort headers explicitly distinguishing COVID-19 scRNA, Primary/Secondary MS scRNA, MS Sorted Bulk
  ctx_tbl <- data.frame(
    dataset = c(rep("COVID19_EMTAB10026", 4), rep("MS_GSE144744", 6), rep("MS_GSE137143", 3)),
    cohort_scope = c(rep("primary", 4), rep("primary", 3), rep("secondary", 3), rep("primary", 3)),
    cell_type = c("Whole_PBMC", "CD4_T", "CD8_T", "Classical_Mono",
                  "Whole_PBMC", "CD4_T", "Classical_Mono",
                  "Whole_PBMC", "CD4_T", "Classical_Mono",
                  "CD4_T", "CD8_T", "CD14_Mono"),
    cohort_grp = c(
      rep("COVID-19\nscRNA-seq", 4),
      rep("MS scRNA\n(Prim. 11v11)", 3),
      rep("MS scRNA\n(Sec. 20v21)", 3),
      rep("MS Sorted\nBulk RNA-seq", 3)
    ),
    ctx_col = c(
      "PBMC", "CD4+ T", "CD8+ T", "Cl. Mono",
      "PBMC ", "CD4+ T ", "Cl. Mono ",
      "PBMC  ", "CD4+ T  ", "Cl. Mono  ",
      "CD4+ T   ", "CD8+ T   ", "CD14+ Mono"
    ),
    stringsAsFactors = FALSE
  )
  ctx_tbl$cohort_grp <- factor(ctx_tbl$cohort_grp, levels = c(
    "COVID-19\nscRNA-seq", "MS scRNA\n(Prim. 11v11)", "MS scRNA\n(Sec. 20v21)", "MS Sorted\nBulk RNA-seq"
  ))

  # Panel a: Full-width GSVA heatmap with explicit cohort headers & full readable pathway names
  sel_pws <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION", "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "REACTOME_TOLL_LIKE_RECEPTOR_CASCADES", "REACTOME_TOLL_LIKE_RECEPTOR_TLR1_TLR2_CASCADE",
    "REACTOME_TOLL_LIKE_RECEPTOR_9_TLR9_CASCADE", "REACTOME_SIGNALING_BY_INTERLEUKINS",
    "HALLMARK_HYPOXIA", "HALLMARK_E2F_TARGETS",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "REACTOME_NEDDYLATION"
  )
  g_sub <- merge(gsva_eff[gsva_eff$pathway_id %in% sel_pws, ], ctx_tbl, by = c("dataset", "cohort_scope", "cell_type"))
  g_sub$pw_full <- factor(clean_pathway_full(g_sub$pathway_id), levels = rev(clean_pathway_full(sel_pws)))
  g_sub$ctx_col <- factor(g_sub$ctx_col, levels = ctx_tbl$ctx_col)
  g_sub$beta <- pmax(pmin(as.numeric(g_sub$std_effect), 1.6), -1.6)
  g_sub$sig <- ifelse(as.numeric(g_sub$lm_fdr) < 0.05, "*", ifelse(as.numeric(g_sub$lm_p) < 0.05, ".", ""))

  p_a <- ggplot(g_sub, aes(x = ctx_col, y = pw_full, fill = beta)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sig), size = 2.9, fontface = "bold", color = "#0F172A") +
    facet_grid(~ cohort_grp, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.6, 1.6), name = "GSVA beta") +
    labs(title = "Donor-level GSVA effects (* FDR < 0.05; . P < 0.05)", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.4), strip.text = element_text(size = 7.4),
          axis.text.x = element_text(size = 6.6, angle = 28, hjust = 1),
          axis.text.y = element_text(size = 6.8), panel.grid = element_blank(),
          panel.spacing = unit(4, "pt"), legend.key.width = unit(7, "pt"))

  # Panel b: Full-width PROGENy footprints across same 4 faceted cohort groups
  p_sub <- merge(prog_eff, ctx_tbl, by = c("dataset", "cohort_scope", "cell_type"))
  p_sub$ctx_col <- factor(p_sub$ctx_col, levels = ctx_tbl$ctx_col)
  p_sub$beta <- pmax(pmin(as.numeric(p_sub$std_effect), 1.2), -1.2)
  p_sub$sig <- ifelse(as.numeric(p_sub$lm_fdr) < 0.05, "*", ifelse(as.numeric(p_sub$lm_p) < 0.05, ".", ""))

  p_b <- ggplot(p_sub, aes(x = ctx_col, y = pathway, fill = beta)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sig), size = 2.8, fontface = "bold", color = "#0F172A") +
    facet_grid(~ cohort_grp, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.2, 1.2), name = "PROGENy beta") +
    labs(title = "PROGENy signaling footprints (* FDR < 0.05; . P < 0.05)", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.4), strip.text = element_text(size = 7.4),
          axis.text.x = element_text(size = 6.6, angle = 28, hjust = 1),
          axis.text.y = element_text(size = 6.8), panel.grid = element_blank(),
          panel.spacing = unit(4, "pt"), legend.key.width = unit(7, "pt"))

  # Panel c: Strongest MS Sorted CD14+ Monocyte GSVA highlights (22/71 FDR < 0.05)
  cd14_g <- gsva_eff[gsva_eff$dataset == "MS_GSE137143" & gsva_eff$cell_type == "CD14_Mono" &
                       as.numeric(gsva_eff$lm_fdr) < 0.05, , drop = FALSE]
  cd14_g$std_effect <- as.numeric(cd14_g$std_effect)
  cd14_g$ci_low_95 <- as.numeric(cd14_g$ci_low_95)
  cd14_g$ci_high_95 <- as.numeric(cd14_g$ci_high_95)
  cd14_g$lm_fdr <- as.numeric(cd14_g$lm_fdr)
  key_cd14 <- c(
    "HALLMARK_HYPOXIA",
    "HALLMARK_TGF_BETA_SIGNALING",
    "REACTOME_TOLL_LIKE_RECEPTOR_TLR1_TLR2_CASCADE",
    "REACTOME_TOLL_LIKE_RECEPTOR_9_TLR9_CASCADE",
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
    "REACTOME_SIGNALING_BY_INTERLEUKINS",
    "REACTOME_TNFR1_INDUCED_NF_KAPPA_B_SIGNALING_PATHWAY",
    "REACTOME_TOLL_LIKE_RECEPTOR_CASCADES",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING"
  )
  cd14_top <- cd14_g[cd14_g$pathway_id %in% key_cd14, , drop = FALSE]
  cd14_top$pw_full <- clean_pathway_full(cd14_top$pathway_id)
  cd14_top <- cd14_top[order(cd14_top$std_effect), , drop = FALSE]
  cd14_top$pw_full <- factor(cd14_top$pw_full, levels = cd14_top$pw_full)

  p_c <- ggplot(cd14_top, aes(x = std_effect, y = pw_full)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.38) +
    geom_errorbar(aes(xmin = ci_low_95, xmax = ci_high_95), width = 0.25, linewidth = 0.45, color = "#DD6B20", orientation = "y") +
    geom_point(size = 2.2, color = "#C43E2F") +
    geom_text(aes(x = ci_high_95 + 0.04, label = sprintf("FDR=%.3f", lm_fdr)), hjust = 0, size = 2.05, color = "#1E293B") +
    scale_x_continuous(limits = c(0, 1.75), breaks = c(0, 0.5, 1.0, 1.5)) +
    labs(
      title = "MS CD14+ monocyte GSVA highlights (22/71 FDR < 0.05; 64 vs 20)",
      subtitle = "Strong within-cohort MS myeloid elevation; single-cohort comparison (does not imply disease specificity)",
      x = "Standardized GSVA beta (95% CI)", y = NULL
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.3), plot.subtitle = element_text(size = 7.2),
          axis.text.y = element_text(size = 6.9))

  # Panel d: Dynamic 12-row Two-Dimensional Evidence Synthesis (mapped by finding_id!)
  ft_lbl_map <- c(
    "F01_Conserved_Lineage_Architecture_and_PanLineage_Replication" = "F01: Conserved 6-lineage architecture",
    "F02_COVID19_TypeI_II_IFN_and_STAT_IRF_Activation"              = "F02: COVID-19 Type I/II IFN & STAT/IRF",
    "F03_COVID19_E2F_CellCycle_and_Proliferation_Footprint"         = "F03: COVID-19 E2F / OXPHOS proliferation",
    "F04_MS_Cross_Modality_Transcriptional_Divergence_and_Limited_Gene_Replication" = "F04: MS scRNA vs bulk DE divergence",
    "F05_MS_scRNA_fgsea_Negative_Pathways_vs_CAMERA_GSVA_and_Bulk"  = "F05: MS scRNA fgsea-only neg. pathways",
    "F06_GSE137143_Neddylation_and_NAE1_Evaluation"                 = "F06: MS bulk Neddylation / NAE1",
    "F07_GSE137143_CD14_Myeloid_Inflammatory_NFkB_IL6_Footprint"    = "F07: MS bulk CD14+ TLR / NF-kB / IL-6 GSVA",
    "F08_COVID19_Nonclassical_Monocyte_CLR_Depletion_and_MS_Fine_Composition" = "F08: PBMC relative CLR composition shifts",
    "F09_CellANOVA_ControlPool_Integration_Evaluation"              = "F09: CellANOVA integration evaluation",
    "F10_ARHGEF25_Two_Donor_Outlier_NonReplication"                 = "F10: ARHGEF25 two-donor fragile finding",
    "F11_GSE137143_Sorted_Compartment_Bulk_DE_Robustness"           = "F11: MS bulk sorted-cell DE (288/322/767)",
    "F12_MS_Exploratory_Top50_Candidate_Highlights"                 = "F12: Exploratory sc->bulk top-50 highlights"
  )
  mapped_lbl <- unname(ft_lbl_map[as.character(ft$finding_id)])
  fallback_lbl <- paste0(sub("_.*$", "", ft$finding_id), ": ", substr(ft$biological_program, 1, 40))
  ft$short_prog <- ifelse(is.na(mapped_lbl), fallback_lbl, mapped_lbl)

  ft$tier_num <- match(ft$evidence_tier, c(
    "Tier_1_Independently_Corroborated",
    "Tier_2_Donor_Level_Complementary",
    "Tier_3_Method_Dependent",
    "Tier_4_Preliminary",
    "Tier_5_Unsupported_Inconclusive"
  ))
  # Classify cross-cohort vs strong within-cohort vs method-dep/prelim
  ft$within_dim <- ifelse(
    grepl("Strong|High", ft$within_cohort_support, ignore.case = TRUE) |
      grepl("Robust", ft$within_cohort_support, ignore.case = TRUE),
    "Strong within-cohort",
    ifelse(grepl("Single-modality|Evaluated|Method-dependent", ft$within_cohort_support, ignore.case = TRUE),
           "Moderate / method-dep.", "Sparse / fragile")
  )
  ft <- ft[order(ft$tier_num, ft$finding_id), , drop = FALSE]
  ft$short_prog <- factor(ft$short_prog, levels = rev(ft$short_prog))

  p_d <- ggplot(ft, aes(x = 6 - tier_num, y = short_prog, color = evidence_tier)) +
    geom_segment(aes(x = 0.6, xend = 6 - tier_num, y = short_prog, yend = short_prog), linewidth = 1.05) +
    geom_point(aes(shape = within_dim), size = 2.8) +
    geom_text(aes(x = 6 - tier_num + 0.16, label = paste0("T", tier_num)), hjust = 0, size = 2.0, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(values = PAL_5TIER, guide = "none") +
    scale_shape_manual(values = c("Strong within-cohort" = 16, "Moderate / method-dep." = 17, "Sparse / fragile" = 15), name = "Within-cohort support") +
    scale_x_continuous(breaks = 1:5, labels = c("T5\nUnsupp.", "T4\nPrelim.", "T3\nMeth.-dep.", "T2\nDonor-lvl", "T1\nCorrob."), limits = c(0.6, 5.65)) +
    labs(
      title = "Two-dimensional evidence synthesis (all 12 findings, T1 = highest)",
      subtitle = "Separates within-cohort robustness (shape) from cross-cohort corroboration (tier T1-T5)",
      x = "Evidence tier", y = NULL
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.3), plot.subtitle = element_text(size = 7.1),
          axis.text.y = element_text(size = 6.9), axis.text.x = element_text(size = 7.2),
          legend.position = "bottom", legend.text = element_text(size = 7.1), legend.title = element_text(size = 7.6))

  fig4 <- p_a / p_b / p_c / p_d +
    plot_layout(heights = c(1.05, 1.02, 0.90, 1.08)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig4, file.path(fig_main_dir, "fig4_v2_pathway_landscapes_gsva_progeny"), width = 7.40, height = 9.60)
}

# ==============================================================================
# MAIN FIGURE 5: Bidirectional Reference Mapping & MetaNeighbor Reproducibility
# (Restored V1 Seurat v5 Projected UMAPs & Row-Normalized Confusion Matrices)
# ==============================================================================
build_fig5 <- function() {
  message("[v2_fig5] Building Restored Reference-Mapping UMAPs, Confusion Matrices & MetaNeighbor Figure...")

  # Panel a: Restored V1 Bidirectional Reference-Projected UMAPs
  ref_c2m <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "covid_ref_to_ms_ref_umap.tsv.gz"))
  qry_c2m <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "covid_ref_to_ms_query_projected.tsv.gz"))
  ref_m2c <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "ms_ref_to_covid_ref_umap.tsv.gz"))
  qry_m2c <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "ms_ref_to_covid_query_projected.tsv.gz"))

  set.seed(20261202L)
  sample_df <- function(d, n = 3500L) if (nrow(d) > n) d[sample.int(nrow(d), n), , drop = FALSE] else d
  ref_c2m_s <- sample_df(ref_c2m, 3000L)
  qry_c2m_s <- sample_df(qry_c2m[qry_c2m$group %in% c("MS2", "HI2"), , drop = FALSE], 3500L)
  ref_m2c_s <- sample_df(ref_m2c, 3000L)
  qry_m2c_s <- sample_df(qry_m2c, 3500L)

  pred_levels <- c(CELLTYPE_ORDER[1:6], "Rejected (<0.50)")
  dir_a1 <- "COVID Control Ref -> MS Primary (11v11)"
  dir_a2 <- "MS Control Ref -> COVID-19"

  ref_bg <- rbind(
    data.frame(dir = dir_a1, u1 = ref_c2m_s$umap_1, u2 = ref_c2m_s$umap_2),
    data.frame(dir = dir_a2, u1 = ref_m2c_s$umap_1, u2 = ref_m2c_s$umap_2)
  )
  qry_fg <- rbind(
    data.frame(
      dir = dir_a1,
      u1 = qry_c2m_s$ref_umap_1, u2 = qry_c2m_s$ref_umap_2,
      pred = factor(format_celltype(ifelse(qry_c2m_s$prediction_score_max >= 0.50, qry_c2m_s$predicted_raw, "rejected_unassigned")), levels = pred_levels)
    ),
    data.frame(
      dir = dir_a2,
      u1 = qry_m2c_s$ref_umap_1, u2 = qry_m2c_s$ref_umap_2,
      pred = factor(format_celltype(ifelse(qry_m2c_s$prediction_score_max >= 0.50, qry_m2c_s$predicted_raw, "rejected_unassigned")), levels = pred_levels)
    )
  )
  ref_bg$dir <- factor(ref_bg$dir, levels = c(dir_a1, dir_a2))
  qry_fg$dir <- factor(qry_fg$dir, levels = c(dir_a1, dir_a2))

  p_a <- ggplot() +
    geom_point(data = ref_bg, aes(x = u1, y = u2), color = "#E2E8F0", size = 0.25, alpha = 0.55) +
    geom_point(data = qry_fg, aes(x = u1, y = u2, color = pred), size = 0.30, alpha = 0.72) +
    facet_wrap(~ dir, nrow = 1, scales = "free") +
    scale_color_manual(values = PAL_CELLTYPE, name = "Transferred label", drop = FALSE) +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 2.1, alpha = 1))) +
    labs(
      title = "Bidirectional Seurat v5 reference-projected UMAP embeddings",
      subtitle = "Grey = fixed healthy reference cells; query author labels withheld during projection",
      x = "Reference UMAP 1", y = "Reference UMAP 2"
    ) +
    theme_umap_pub_v2() +
    theme(
      plot.title = element_text(size = 9.5),
      plot.subtitle = element_text(size = 7.4),
      strip.text = element_text(size = 8.2),
      legend.position = "bottom",
      legend.text = element_text(size = 7.0),
      legend.title = element_text(size = 7.5),
      legend.key.size = unit(7.5, "pt")
    )

  # Panel b: Row-normalized confusion matrices (all_qualifying incl. Other_PBMC & Rejected <0.50)
  build_conf_df <- function(qdf, dir_lbl) {
    pred_call <- ifelse(qdf$prediction_score_max >= 0.50, qdf$predicted_raw, "rejected_unassigned")
    t_lvls <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono", "Other_PBMC")
    p_lvls <- c("CD4_T", "CD8_T", "B", "NK", "Classical_Mono", "Nonclassical_Mono", "rejected_unassigned")
    rows <- list()
    for (tl in t_lvls) {
      tm <- qdf$true_canonical_cell_type == tl
      den <- sum(tm)
      for (pl in p_lvls) {
        nc <- sum(tm & pred_call == pl)
        rows[[length(rows) + 1L]] <- data.frame(
          dir = dir_lbl,
          true_ct = format_celltype(tl),
          pred_ct = format_celltype(pl),
          prop = if (den > 0L) nc / den else 0,
          stringsAsFactors = FALSE
        )
      }
    }
    do.call(rbind, rows)
  }
  dir_b1 <- "COVID Ref -> MS Prim. (93.5% / 91.4%)"
  dir_b2 <- "MS Ref -> COVID-19 (94.7% / 86.1%)"
  conf_df <- rbind(
    build_conf_df(qry_c2m[qry_c2m$group %in% c("MS2", "HI2"), , drop = FALSE], dir_b1),
    build_conf_df(qry_m2c, dir_b2)
  )
  conf_df$dir <- factor(conf_df$dir, levels = c(dir_b1, dir_b2))
  conf_df$true_ct <- factor(conf_df$true_ct, levels = rev(CELLTYPE_ORDER))
  conf_df$pred_ct <- factor(conf_df$pred_ct, levels = pred_levels)
  conf_df$txt <- ifelse(conf_df$prop >= 0.015, sprintf("%.2f", conf_df$prop), "")
  conf_df$txt_col <- ifelse(conf_df$prop >= 0.55, "white", "#0F172A")

  p_b <- ggplot(conf_df, aes(x = pred_ct, y = true_ct, fill = prop)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(aes(label = txt, color = txt_col), size = 2.05, fontface = "bold") +
    scale_color_identity() +
    facet_wrap(~ dir, nrow = 1) +
    scale_fill_gradient(low = "#F8FAFC", high = "#1E40AF", limits = c(0, 1), name = "Row prop.") +
    labs(
      title = "Row-normalized label-transfer confusion (score >= 0.50; open-set Other PBMC behavior)",
      subtitle = "Matched 6-pop / All-qualifying %; 98.5% (MS) & 93.7% (COVID) of Other PBMC absorbed into major lineages",
      x = "Transferred label", y = "Withheld author label"
    ) +
    theme_pub_v2() +
    theme(
      plot.title = element_text(size = 9.4),
      plot.subtitle = element_text(size = 7.2),
      strip.text = element_text(size = 8.0),
      axis.text.x = element_text(angle = 30, hjust = 1, size = 7.0),
      axis.text.y = element_text(size = 7.1),
      panel.grid = element_blank(),
      legend.position = "right",
      legend.key.width = unit(7, "pt"),
      legend.key.height = unit(24, "pt")
    )

  # Panel c: Donor-weighted 95% CI agreement & coverage reconciled with pooled metrics
  met <- read_tsv_strict(file.path(res_dir, "m3b_mapping_metrics.tsv"))
  m3b_u <- read_tsv_strict(file.path(res_dir, "m6_m3b_donor_uncertainty.tsv"))
  m3b_sub <- m3b_u[m3b_u$rejection_threshold == 0.5 & m3b_u$metric %in% c("agreement_accepted", "coverage_rate") &
                     ((m3b_u$direction == "covid_ref_to_ms" & m3b_u$cohort_subset == "MS2_vs_HI2") |
                        (m3b_u$direction == "ms_ref_to_covid" & m3b_u$cohort_subset == "COVID_vs_CTRL")) &
                     m3b_u$query_subset %in% c("matched_6pop", "all_qualifying"), , drop = FALSE]
  met_sub <- met[as.numeric(met$rejection_threshold) == 0.5 &
                   ((met$direction == "covid_ref_to_ms" & met$cohort_subset == "MS2_vs_HI2") |
                      (met$direction == "ms_ref_to_covid" & met$cohort_subset == "COVID_vs_CTRL")) &
                   met$query_subset %in% c("matched_6pop", "all_qualifying"), , drop = FALSE]

  m3b_sub$pooled_pct <- sapply(seq_len(nrow(m3b_sub)), function(i) {
    hit <- met_sub[met_sub$direction == m3b_sub$direction[i] & met_sub$query_subset == m3b_sub$query_subset[i], ]
    if (m3b_sub$metric[i] == "agreement_accepted") 100 * as.numeric(hit$overall_agreement_accepted[1])
    else 100 * as.numeric(hit$coverage_rate[1])
  })
  m3b_sub$label <- paste0(
    ifelse(m3b_sub$direction == "covid_ref_to_ms", "COVID -> MS", "MS -> COVID"),
    " (", ifelse(m3b_sub$query_subset == "matched_6pop", "Matched 6-pop", "All qual."), ")"
  )
  m3b_sub$metric_lbl <- ifelse(m3b_sub$metric == "agreement_accepted", "Accepted agreement", "Coverage (>= 0.50)")
  m3b_sub$mean_pct <- 100 * as.numeric(m3b_sub$donor_mean)
  m3b_sub$lo_pct <- 100 * as.numeric(m3b_sub$boot_ci_low_95)
  m3b_sub$hi_pct <- 100 * as.numeric(m3b_sub$boot_ci_high_95)
  m3b_sub$label <- factor(m3b_sub$label, levels = c(
    "MS -> COVID (All qual.)", "COVID -> MS (All qual.)",
    "MS -> COVID (Matched 6-pop)", "COVID -> MS (Matched 6-pop)"
  ))

  p_c <- ggplot(m3b_sub, aes(x = mean_pct, y = label, color = metric_lbl)) +
    geom_errorbar(aes(xmin = lo_pct, xmax = hi_pct), width = 0.25, linewidth = 0.55,
                  position = position_dodge(width = 0.45), orientation = "y") +
    geom_point(size = 2.2, position = position_dodge(width = 0.45)) +
    geom_text(aes(label = sprintf("%.1f%% (%.1f%%)", mean_pct, pooled_pct),
                  x = ifelse(metric == "agreement_accepted", lo_pct - 0.35, hi_pct + 0.35),
                  hjust = ifelse(metric == "agreement_accepted", 1, 0)),
              position = position_dodge(width = 0.45), size = 1.85, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(values = c("Accepted agreement" = "#1B7F6E", "Coverage (>= 0.50)" = "#2B6CB0"), name = NULL) +
    scale_x_continuous(limits = c(75.5, 111.5), breaks = c(80, 85, 90, 95, 100)) +
    labs(title = "Donor 95% CI & pooled", subtitle = "Label: donor mean % (pooled %)", x = "Percentage (%)", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.0), plot.subtitle = element_text(size = 6.9),
          axis.text.y = element_text(size = 6.8), legend.position = "bottom", legend.text = element_text(size = 6.9))

  # Panel d: MetaNeighbor diagonal AUROC across 6 shared lineages
  m3d <- read_tsv_strict(file.path(res_dir, "m3d_metaneighbor_auroc.tsv"))
  diag_mn <- m3d[sub("^[^|]+\\|", "", m3d$ref_dataset_cell_type) == sub("^[^|]+\\|", "", m3d$query_dataset_cell_type), , drop = FALSE]
  diag_mn$ct <- format_celltype(sub("^[^|]+\\|", "", diag_mn$ref_dataset_cell_type))
  diag_mn$dir_lbl <- ifelse(grepl("COVID", diag_mn$ref_dataset_cell_type), "COVID -> MS", "MS -> COVID")
  diag_mn$auroc <- as.numeric(diag_mn$auroc)
  diag_mn$ct <- factor(diag_mn$ct, levels = rev(CELLTYPE_ORDER[1:6]))

  p_d <- ggplot(diag_mn, aes(x = auroc, y = ct, color = dir_lbl)) +
    geom_vline(xintercept = 0.90, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_point(size = 2.3, position = position_dodge(width = 0.45)) +
    geom_text(aes(label = sprintf("%.3f", auroc)),
              position = position_dodge(width = 0.45), hjust = -0.25, size = 1.95, show.legend = FALSE) +
    scale_color_manual(values = c("COVID -> MS" = "#C43E2F", "MS -> COVID" = "#6B4C9A"), name = NULL) +
    scale_x_continuous(limits = c(0.88, 1.035), breaks = c(0.90, 0.95, 1.00)) +
    labs(title = "MetaNeighbor diagonal AUROC", subtitle = "Range: 0.907-1.000 across 6 lineages", x = "AUROC", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.2), plot.subtitle = element_text(size = 7.0),
          axis.text.y = element_text(size = 7.0), legend.position = "bottom", legend.text = element_text(size = 7.0))

  fig5 <- p_a / p_b / (p_c | p_d) +
    plot_layout(heights = c(1.02, 1.15, 0.92), widths = c(1.12, 0.92)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig5, file.path(fig_main_dir, "fig5_v2_cross_cohort_replicability_ucell"), width = 7.40, height = 8.40)
}

# ==============================================================================
# MAIN FIGURE 6: CellANOVA UMAP Embeddings, Scale-Matched IFN & Corroboration
# ==============================================================================
build_fig6_if_ready <- function() {
  bi_p <- file.path(res_dir, "v2_m3_cellanova_eval_batch_identity.tsv")
  ho_p <- file.path(res_dir, "v2_m3_cellanova_eval_heldout_controls.tsv")
  ex_p <- file.path(res_dir, "v2_m3_cellanova_eval_expression_signatures.tsv")
  cor_p <- file.path(res_dir, "v2_m3_cellanova_ms_gse137143_corroboration.tsv")
  sm_p <- file.path(res_dir, "v2_m3_cellanova_scale_matched_ifn.tsv")
  cov_u_p <- file.path(scratch_root, "intermediates", "v2", "m3", "covid_cellanova_umap_viz.tsv.gz")
  ms_u_p <- file.path(scratch_root, "intermediates", "v2", "m3", "ms_cellanova_umap_viz.tsv.gz")

  if (!all(file.exists(c(bi_p, ho_p, ex_p, cor_p, sm_p, cov_u_p, ms_u_p)))) {
    message("[v2_fig6] Skipping Figure 6 (required CellANOVA evaluation TSVs or UMAPs missing).")
    return(invisible(FALSE))
  }

  message("[v2_fig6] Building CellANOVA UMAP Embeddings & Evaluation Figure...")
  bi <- read_tsv_strict(bi_p)
  ho <- read_tsv_strict(ho_p)
  cor_df <- read_tsv_strict(cor_p)
  sm <- read_tsv_strict(sm_p)

  # Panel a: 2 x 3 UMAP embeddings (COVID-19 Camb.+Ncl & MS Primary 11v11 across Uncorrected, Harmony, CellANOVA)
  cov_u <- read_gz_tsv(cov_u_p)
  ms_u <- read_gz_tsv(ms_u_p)
  set.seed(42L)
  if (nrow(cov_u) > 3500L) cov_u <- cov_u[sample.int(nrow(cov_u), 3500L), , drop = FALSE]
  if (nrow(ms_u) > 3500L) ms_u <- ms_u[sample.int(nrow(ms_u), 3500L), , drop = FALSE]

  mk_umap_long <- function(df, ds_lbl) {
    ct_f <- factor(format_celltype(df$canonical_cell_type), levels = CELLTYPE_ORDER)
    rbind(
      data.frame(ds = ds_lbl, method = "Uncorrected", u1 = df$umap1_uncorrected, u2 = df$umap2_uncorrected, ct = ct_f, stringsAsFactors = FALSE),
      data.frame(ds = ds_lbl, method = "Harmony",     u1 = df$umap1_harmony,     u2 = df$umap2_harmony,     ct = ct_f, stringsAsFactors = FALSE),
      data.frame(ds = ds_lbl, method = "CellANOVA",   u1 = df$umap1_cellanova,   u2 = df$umap2_cellanova,   ct = ct_f, stringsAsFactors = FALSE)
    )
  }
  umap_df <- rbind(
    mk_umap_long(cov_u, "COVID-19\n(Camb.+Ncl)"),
    mk_umap_long(ms_u,  "MS Primary\n(11 vs 11)")
  )
  umap_df$ds <- factor(umap_df$ds, levels = c("COVID-19\n(Camb.+Ncl)", "MS Primary\n(11 vs 11)"))
  umap_df$method <- factor(umap_df$method, levels = c("Uncorrected", "Harmony", "CellANOVA"))

  p_a <- ggplot(umap_df, aes(x = u1, y = u2, color = ct)) +
    geom_point(size = 0.22, alpha = 0.50) +
    facet_grid(ds ~ method, scales = "free") +
    scale_color_manual(values = PAL_CELLTYPE, name = NULL) +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 2.1, alpha = 1))) +
    labs(
      title = "Cell-type embeddings across integration methods (consistent 3,500-cell subsets per cohort)",
      x = "UMAP 1", y = "UMAP 2"
    ) +
    theme_umap_pub_v2() +
    theme(plot.title = element_text(size = 9.4), strip.text = element_text(size = 7.5),
          legend.position = "bottom", legend.text = element_text(size = 7.0), legend.key.size = unit(7.5, "pt"))

  # Panel b: Batch mixing & biological preservation (all_cells)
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

  p_b <- ggplot(bi_sub, aes(x = metric_lbl, y = val, fill = method_clean)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.68) +
    facet_wrap(~ds_lbl, scales = "free_y") +
    scale_fill_manual(values = PAL_CELLANOVA, name = NULL, drop = FALSE) +
    labs(title = "Batch mixing & cell identity", x = NULL, y = "Score") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.2), axis.text.x = element_text(size = 6.6, angle = 24, hjust = 1),
          strip.text = element_text(size = 7.4), legend.position = "bottom", legend.text = element_text(size = 7.0))

  # Panel c: Scale-matched & standardized IFN-alpha comparison (v2_m3_cellanova_scale_matched_ifn.tsv)
  sm_sub <- sm[sm$dataset == "E-MTAB-10026" & sm$signature_name == "IFN_alpha" &
                 sm$cell_type %in% c("Whole_PBMC", "Classical_Mono", "CD4_T"), , drop = FALSE]
  sm_sub$space_lbl <- ifelse(
    sm_sub$method == "uncorrected" & sm_sub$expr_space == "lognorm", "Uncorr. (lognorm)",
    ifelse(sm_sub$method == "uncorrected" & sm_sub$expr_space == "scale", "Uncorr. (scale)", "CellANOVA (denoised)")
  )
  sm_sub$space_lbl <- factor(sm_sub$space_lbl, levels = c("Uncorr. (lognorm)", "Uncorr. (scale)", "CellANOVA (denoised)"))
  sm_sub$ct_lbl <- factor(sm_sub$cell_type, levels = c("Whole_PBMC", "Classical_Mono", "CD4_T"),
                          labels = c("Whole PBMC", "Classical Mono", "CD4+ T"))
  sm_sub$std_b <- as.numeric(sm_sub$std_ols_beta)
  sm_sub$raw_b <- as.numeric(sm_sub$raw_ols_beta)
  sm_sub$dir_c <- 100 * as.numeric(sm_sub$gene_dir_concordance_vs_uncorr)
  sm_sub$lbl_txt <- ifelse(
    sm_sub$method == "cellanova",
    sprintf("%.3f\n(%.0f%%)", sm_sub$raw_b, sm_sub$dir_c),
    sprintf("%.3f", sm_sub$raw_b)
  )

  p_c <- ggplot(sm_sub, aes(x = ct_lbl, y = std_b, fill = space_lbl)) +
    geom_col(position = position_dodge(width = 0.80), width = 0.68, color = "#1E293B", linewidth = 0.2) +
    geom_text(aes(label = lbl_txt), position = position_dodge(width = 0.80), vjust = -0.25, size = 1.75, lineheight = 0.85) +
    scale_fill_manual(values = c(
      "Uncorr. (lognorm)" = "#64748B",
      "Uncorr. (scale)" = "#94A3B8",
      "CellANOVA (denoised)" = "#1B7F6E"
    ), name = NULL) +
    scale_y_continuous(limits = c(0, 1.05)) +
    labs(
      title = "Scale-matched IFN-alpha (COVID-19)",
      subtitle = "Bar labels: raw OLS beta (% gene direction concordance)",
      x = NULL, y = "Standardized OLS beta"
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.2), plot.subtitle = element_text(size = 6.9),
          axis.text.x = element_text(size = 7.0), legend.position = "bottom", legend.text = element_text(size = 6.7)) +
    guides(fill = guide_legend(nrow = 1))

  # Panel d: Held-out control donors (explicit transductive scope note)
  ho$silhouette_batch <- as.numeric(ho$silhouette_batch)
  ho$silhouette_celltype <- as.numeric(ho$silhouette_celltype)
  ho$method_clean <- factor(ifelse(tolower(ho$method) == "uncorrected", "Uncorrected",
                                   ifelse(tolower(ho$method) == "harmony", "Harmony", "CellANOVA")),
                            levels = c("Uncorrected", "Harmony", "CellANOVA"))
  ho$ds_lbl <- ifelse(grepl("10026", ho$dataset), "COVID-19", "MS (GSE144744)")
  p_d <- ggplot(ho, aes(x = silhouette_batch, y = silhouette_celltype, color = method_clean, shape = ds_lbl)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.4) +
    geom_point(size = 2.3, alpha = 0.88) +
    scale_color_manual(values = PAL_CELLANOVA, name = NULL, drop = FALSE) +
    scale_shape_manual(values = c("COVID-19" = 16, "MS (GSE144744)" = 17), name = NULL) +
    labs(
      title = "Held-out healthy control donors",
      subtitle = "Excluded from calc_BE only; transductive HVG/scaling/ME/TE",
      x = "Batch ASW", y = "Cell-type ASW"
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.2), plot.subtitle = element_text(size = 6.7),
          legend.position = "bottom", legend.box = "horizontal", legend.text = element_text(size = 6.7))

  # Panel e: Independent MS corroboration vs GSE137143 (lack of improvement clear)
  cor_sub <- cor_df[tolower(cor_df$method) %in% c("uncorrected", "cellanova") & !is.na(suppressWarnings(as.numeric(cor_df$logfc_spearman_vs_gse137143))), , drop = FALSE]
  cor_sub$rho <- as.numeric(cor_sub$logfc_spearman_vs_gse137143)
  cor_sub$method_clean <- factor(ifelse(tolower(cor_sub$method) == "uncorrected", "Uncorrected", "CellANOVA"),
                                 levels = c("Uncorrected", "Harmony", "CellANOVA"))
  cor_sub$ct_lbl <- ifelse(cor_sub$cell_type_matched == "Classical_Mono", "Cl. Mono", gsub("_", " ", cor_sub$cell_type_matched))
  cor_sub$scope_lbl <- ifelse(grepl("primary", cor_sub$ms_cohort_scope), "Primary (11v11)", "Secondary (20v21)")
  p_e <- ggplot(cor_sub, aes(x = ct_lbl, y = rho, fill = method_clean)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_col(position = position_dodge(width = 0.72), width = 0.65, show.legend = FALSE) +
    facet_wrap(~scope_lbl) +
    scale_fill_manual(values = PAL_CELLANOVA, name = NULL, drop = FALSE) +
    labs(
      title = "MS CellANOVA vs sorted bulk (zero tuning)",
      subtitle = "CellANOVA does not improve cross-modality agreement",
      x = NULL, y = "Spearman rho vs GSE137143"
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.2), plot.subtitle = element_text(size = 6.9),
          axis.text.x = element_text(size = 6.8, angle = 20, hjust = 1),
          strip.text = element_text(size = 7.4))

  fig6 <- p_a / (p_b | p_c) / (p_d | p_e) +
    plot_layout(heights = c(1.55, 0.95, 0.95), widths = c(0.95, 1.08)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig6, file.path(fig_main_dir, "fig6_v2_cellanova_recovery_evaluation"), width = 7.40, height = 8.80)
  invisible(TRUE)
}

# ==============================================================================
# MAIN FIGURE 7: CollecTRI TF Activities & Clean Curated Bipartite Networks
# ==============================================================================
# Helper: Barycenter + greedy adjacent-swap crossing minimization for bipartite layout
order_bipartite_clean <- function(tfs_df, tgs_df, edges_df) {
  # Order TFs by similarity of target sets / connectivity
  tf_ids <- tfs_df$node_id
  tg_ids <- tgs_df$node_id
  adj <- matrix(0, nrow = length(tf_ids), ncol = length(tg_ids), dimnames = list(tf_ids, tg_ids))
  for (i in seq_len(nrow(edges_df))) {
    s <- edges_df$source_tf[i]
    t <- edges_df$target_gene[i]
    if (s %in% tf_ids && t %in% tg_ids) adj[s, t] <- 1
  }
  if (length(tf_ids) >= 3L) {
    tf_ord <- stats::hclust(stats::dist(adj, method = "binary"), method = "average")$order
    tf_ids <- tf_ids[tf_ord]
    adj <- adj[tf_ids, , drop = FALSE]
  }
  tf_pos <- setNames(seq_along(tf_ids), tf_ids)

  # Barycenter ordering of targets
  bary <- sapply(tg_ids, function(tg) {
    conn <- which(adj[, tg] > 0)
    if (length(conn) == 0L) 0 else mean(conn)
  })
  deg <- colSums(adj)
  tg_ids <- tg_ids[order(bary, deg)]

  # Count edge crossings for current ordering
  count_crossings <- function(tf_seq, tg_seq) {
    tf_x <- setNames(seq_along(tf_seq), tf_seq)
    tg_x <- setNames(seq_along(tg_seq), tg_seq)
    es <- edges_df[edges_df$source_tf %in% tf_seq & edges_df$target_gene %in% tg_seq, , drop = FALSE]
    if (nrow(es) < 2L) return(0L)
    x1 <- unname(tf_x[es$source_tf])
    y1 <- unname(tg_x[es$target_gene])
    cr <- 0L
    for (i in seq_len(length(x1) - 1L)) {
      for (j in (i + 1L):length(x1)) {
        if ((x1[i] - x1[j]) * (y1[i] - y1[j]) < 0) cr <- cr + 1L
      }
    }
    cr
  }

  # Greedy adjacent swaps on targets to minimize crossings
  best_cr <- count_crossings(tf_ids, tg_ids)
  improved <- TRUE
  while (improved && length(tg_ids) >= 2L) {
    improved <- FALSE
    for (k in seq_len(length(tg_ids) - 1L)) {
      cand <- tg_ids
      cand[c(k, k + 1L)] <- cand[c(k + 1L, k)]
      cr_cand <- count_crossings(tf_ids, cand)
      if (cr_cand < best_cr) {
        tg_ids <- cand
        best_cr <- cr_cand
        improved <- TRUE
      }
    }
  }
  list(tf_order = tf_ids, tg_order = tg_ids, crossings = best_cr)
}

build_fig7 <- function() {
  message("[v2_fig7] Building CollecTRI TF Activity & Clean Bipartite Regulatory Networks...")

  cs <- read_tsv_strict(file.path(res_dir, "v2_m5_collectri_summary.tsv"))
  ct <- read_tsv_strict(file.path(res_dir, "v2_m5_collectri_tf_activities.tsv"))
  nodes <- read_tsv_strict(file.path(res_dir, "v2_m5_regulatory_network_nodes.tsv"))
  edges <- read_tsv_strict(file.path(res_dir, "v2_m5_regulatory_network_edges.tsv"))

  # Panel a: Top TFs across COVID-19, MS scRNA, and GSE137143 compartments
  sel_tfs <- c("IRF9", "STAT1", "STAT2", "STAT3", "IRF2", "MYBL2", "E2F1", "E2F3",
               "FOSL1", "JUN", "NFKB1", "LYL1", "TFAM", "IRX1", "LEF1", "POU2F2")
  cs_sub <- cs[cs$tf_name %in% sel_tfs, , drop = FALSE]
  cs_long <- rbind(
    data.frame(tf = cs_sub$tf_name, ctx = "COVID-19\nPBMC scRNA", beta = as.numeric(cs_sub$covid_whole_std_effect), fdr = as.numeric(cs_sub$covid_whole_fdr)),
    data.frame(tf = cs_sub$tf_name, ctx = "MS Primary\nPBMC scRNA", beta = as.numeric(cs_sub$ms_primary_whole_std_effect), fdr = as.numeric(cs_sub$ms_primary_whole_fdr)),
    data.frame(tf = cs_sub$tf_name, ctx = "MS Bulk\nCD4+ T", beta = as.numeric(cs_sub$gse137143_cd4_std_effect), fdr = as.numeric(cs_sub$gse137143_cd4_fdr)),
    data.frame(tf = cs_sub$tf_name, ctx = "MS Bulk\nCD8+ T", beta = as.numeric(cs_sub$gse137143_cd8_std_effect), fdr = as.numeric(cs_sub$gse137143_cd8_fdr)),
    data.frame(tf = cs_sub$tf_name, ctx = "MS Bulk\nCD14+ Mono", beta = as.numeric(cs_sub$gse137143_cd14_std_effect), fdr = as.numeric(cs_sub$gse137143_cd14_fdr))
  )
  cs_long$tf <- factor(cs_long$tf, levels = rev(sel_tfs))
  cs_long$ctx <- factor(cs_long$ctx, levels = c(
    "COVID-19\nPBMC scRNA", "MS Primary\nPBMC scRNA",
    "MS Bulk\nCD4+ T", "MS Bulk\nCD8+ T", "MS Bulk\nCD14+ Mono"
  ))
  cs_long$beta_c <- pmax(pmin(cs_long$beta, 1.5), -1.5)
  cs_long$sig <- ifelse(!is.na(cs_long$fdr) & cs_long$fdr < 0.05, "*", "")

  p_a <- ggplot(cs_long, aes(x = ctx, y = tf, fill = beta_c)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sig), size = 3.0, fontface = "bold", color = "#0F172A") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.5, 1.5), name = "ULM beta") +
    labs(title = "CollecTRI inferred TF activity (* FDR < 0.05)", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.5), axis.text.x = element_text(size = 6.8, angle = 24, hjust = 1),
          axis.text.y = element_text(size = 7.0), panel.grid = element_blank(), legend.key.width = unit(7, "pt"))

  # Panel b: Inferred TF activity vs TF mRNA logFC (clean non-overlapping labels)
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
    geom_point(aes(color = sig), size = 0.95, alpha = 0.50) +
    geom_point(data = ct_hi, color = "#C43E2F", size = 1.65) +
    ggrepel::geom_text_repel(
      data = ct_hi, aes(label = tf_name),
      size = 2.0, fontface = "bold", color = "#0F172A",
      bg.color = "white", bg.r = 0.12,
      max.overlaps = 30, box.padding = 0.55, point.padding = 0.35, force = 10, max.iter = 8000, min.segment.length = 0.04, seed = 101
    ) +
    facet_wrap(~cohort_lbl, scales = "free_x") +
    scale_color_manual(values = c("TRUE" = "#1B7F6E", "FALSE" = "#94A3B8"), name = "FDR < 0.05") +
    scale_x_continuous(expand = expansion(mult = 0.14)) +
    scale_y_continuous(expand = expansion(mult = 0.12)) +
    labs(title = "Inferred TF activity vs TF mRNA log2FC", x = "Observed TF mRNA log2FC", y = "Inferred donor ULM beta") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.5), strip.text = element_text(size = 7.6),
          panel.spacing = unit(10, "pt"), legend.position = "bottom", legend.text = element_text(size = 7.2))

  # Panel c: Compact, crossing-minimized bipartite footprints clearly distinguishing:
  #   - Inferred TF ULM beta (upper diamond, purple-white-teal color)
  #   - TF mRNA log2FC (middle square, blue-white-red fill)
  #   - Target mRNA log2FC (bottom circle, blue-white-red fill)
  #   - CollecTRI MoR (+1 Activation solid grey vs -1 Repression dashed amber)
  progs <- c("Type_I_II_IFN_STAT_IRF", "NFkB_AP1_Inflammatory")
  curated_tgs <- list(
    Type_I_II_IFN_STAT_IRF = c("STAT1", "CXCL10", "CXCL11", "IFIT1", "IFIT3", "OAS1", "IFI27", "CCL2", "CCL3", "TNFSF10", "CXCL8"),
    NFkB_AP1_Inflammatory  = c("TNF", "IL1B", "NFKBIA", "CCL20", "CCL4", "CCL2", "CXCL8", "CSF1", "IL10", "CD40LG", "CLU")
  )

  nd_list <- list()
  ed_list <- list()
  for (pr in progs) {
    sub_nd <- nodes[nodes$program_name == pr, , drop = FALSE]
    tfs <- sub_nd[sub_nd$node_type == "TF", , drop = FALSE]
    keep_tgs <- curated_tgs[[pr]]
    tgs <- sub_nd[sub_nd$node_type == "Target" & sub_nd$node_id %in% keep_tgs, , drop = FALSE]
    sub_ed <- edges[edges$program_name == pr & edges$source_tf %in% tfs$node_id & edges$target_gene %in% tgs$node_id, , drop = FALSE]

    ord <- order_bipartite_clean(tfs, tgs, sub_ed)
    tfs <- tfs[match(ord$tf_order, tfs$node_id), , drop = FALSE]
    tgs <- tgs[match(ord$tg_order, tgs$node_id), , drop = FALSE]

    tfs$x <- seq(1.5, 9.5, length.out = nrow(tfs))
    tfs$y <- 1.92
    tfs$y_act <- 2.22
    tgs$x <- seq(0.7, 10.3, length.out = nrow(tgs))
    tgs$y <- 1.00
    tgs$y_act <- NA_real_

    nd_list[[pr]] <- rbind(tfs, tgs)
    ed_list[[pr]] <- sub_ed
  }
  nd_lay <- do.call(rbind, nd_list)
  ed_p <- do.call(rbind, ed_list)

  nd_lay$prog_lbl <- ifelse(
    nd_lay$program_name == "Type_I_II_IFN_STAT_IRF",
    "Type I/II IFN STAT-IRF (COVID-19 PBMC)",
    "NF-kB / AP-1 footprint (MS Bulk CD14+ Mono)"
  )
  nd_lay$mrna_val <- ifelse(
    nd_lay$program_name == "Type_I_II_IFN_STAT_IRF",
    as.numeric(nd_lay$covid_whole_logfc),
    as.numeric(nd_lay$gse137143_cd14_logfc)
  )
  nd_lay$mrna_val <- pmax(pmin(ifelse(is.na(nd_lay$mrna_val), 0, nd_lay$mrna_val), 1.5), -1.5)

  nd_lay$tf_act_val <- ifelse(
    nd_lay$node_type == "TF",
    ifelse(
      nd_lay$program_name == "Type_I_II_IFN_STAT_IRF",
      as.numeric(nd_lay$inferred_tf_activity_covid),
      as.numeric(nd_lay$inferred_tf_activity_gse137143_cd14)
    ),
    NA_real_
  )
  nd_lay$tf_act_val <- pmax(pmin(nd_lay$tf_act_val, 0.8), -0.8)

  tf_nd <- nd_lay[nd_lay$node_type == "TF", , drop = FALSE]
  tg_nd <- nd_lay[nd_lay$node_type == "Target", , drop = FALSE]

  ed_m <- merge(ed_p, tf_nd[, c("program_name", "node_id", "x", "y", "prog_lbl")],
                by.x = c("program_name", "source_tf"), by.y = c("program_name", "node_id"))
  names(ed_m)[names(ed_m) %in% c("x", "y")] <- c("x_src", "y_src")
  ed_m <- merge(ed_m, tg_nd[, c("program_name", "node_id", "x", "y")],
                by.x = c("program_name", "target_gene"), by.y = c("program_name", "node_id"))
  names(ed_m)[names(ed_m) %in% c("x", "y")] <- c("x_dst", "y_dst")
  ed_m$mor_lbl <- ifelse(as.character(ed_m$mor) == "1", "Activation (+1)", "Repression (-1)")

  p_c <- ggplot() +
    geom_segment(
      data = ed_m[ed_m$mor_lbl == "Activation (+1)", ],
      aes(x = x_src, y = y_src, xend = x_dst, yend = y_dst, linetype = mor_lbl),
      color = "#94A3B8", linewidth = 0.38, alpha = 0.68
    ) +
    geom_segment(
      data = ed_m[ed_m$mor_lbl == "Repression (-1)", ],
      aes(x = x_src, y = y_src, xend = x_dst, yend = y_dst, linetype = mor_lbl),
      color = "#D97706", linewidth = 0.55, alpha = 0.88
    ) +
    # Short vertical connector between TF activity diamond (top) and TF mRNA square (bottom)
    geom_segment(data = tf_nd, aes(x = x, xend = x, y = y, yend = y_act), color = "#475569", linewidth = 0.45) +
    # Target nodes (circles colored by mRNA log2FC)
    geom_point(data = tg_nd, aes(x = x, y = y, fill = mrna_val), shape = 21, size = 3.1, color = "#1E293B", stroke = 0.35) +
    # TF mRNA nodes (squares colored by TF mRNA log2FC)
    geom_point(data = tf_nd, aes(x = x, y = y, fill = mrna_val), shape = 22, size = 2.9, color = "#1E293B", stroke = 0.35) +
    # TF inferred ULM activity nodes (diamonds with distinct purple-white-teal color scale + dark border)
    geom_point(data = tf_nd, aes(x = x, y = y_act), shape = 23, size = 3.8, fill = NA, color = "#1E293B", stroke = 0.55) +
    geom_point(data = tf_nd, aes(x = x, y = y_act, color = tf_act_val), shape = 18, size = 3.3) +
    geom_text(data = tf_nd, aes(x = x, y = y_act + 0.16, label = node_id),
              size = 2.25, fontface = "bold", color = "#0F172A") +
    geom_text(data = tg_nd, aes(x = x, y = y - 0.13, label = node_id),
              size = 2.05, fontface = "bold", angle = 30, hjust = 1, color = "#1E293B") +
    facet_wrap(~prog_lbl, nrow = 1) +
    scale_fill_gradient2(
      low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0,
      limits = c(-1.5, 1.5), breaks = c(-1.5, 0, 1.5),
      name = "mRNA log2FC\n(sq. / circle)",
      guide = guide_colorbar(barwidth = unit(40, "pt"), barheight = unit(6.5, "pt"))
    ) +
    scale_color_gradient2(
      low = "#7C3AED", mid = "#F1F5F9", high = "#0D9488", midpoint = 0,
      limits = c(-0.8, 0.8), breaks = c(-0.8, 0, 0.8),
      name = "TF ULM beta\n(diamond)",
      guide = guide_colorbar(barwidth = unit(40, "pt"), barheight = unit(6.5, "pt"))
    ) +
    scale_linetype_manual(
      values = c("Activation (+1)" = "solid", "Repression (-1)" = "dashed"),
      name = "CollecTRI MoR"
    ) +
    coord_cartesian(ylim = c(0.42, 2.52), xlim = c(0.1, 10.9)) +
    labs(
      title = "Curated CollecTRI prior-knowledge footprints (top 11 targets per module; crossing-minimized)",
      subtitle = "Prior-knowledge database signs only; does not establish experimental TF binding or causal GRN discovery",
      x = NULL, y = NULL
    ) +
    theme_pub_v2() +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
      plot.title = element_text(size = 9.4), plot.subtitle = element_text(size = 7.2),
      strip.text = element_text(size = 8.1),
      legend.position = "bottom", legend.box = "horizontal",
      legend.spacing.x = unit(6, "pt"),
      legend.text = element_text(size = 6.9), legend.title = element_text(size = 7.2)
    )

  fig7 <- (p_a | p_b) / p_c +
    plot_layout(heights = c(1.02, 1.12), widths = c(0.95, 1.10)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold", color = "#0F172A"))

  save_pub_figure_v2(fig7, file.path(fig_main_dir, "fig7_v2_tf_activity_regulatory_networks"), width = 7.40, height = 7.30)
}

# ==============================================================================
# SUPPLEMENTARY FIGURES (Hierarchical under figures/v2_supplementary/<topic>/)
# ==============================================================================
build_supp_figures <- function() {
  message("[v2_supp] Building hierarchical V2.1 supplementary figures...")

  # 1a. gse137143_qc: Marker purity exclusions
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
    labs(title = "Neddylation genes in GSE137143 (* FDR < 0.05)", x = NULL, y = "edgeR log2FC (RRMS vs HC)") +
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
    labs(title = "GSE137143 pipeline concordance", x = NULL, y = "Spearman log2FC rho") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.6))

  supp1b <- (p_s1d | p_s1c) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
    theme(legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 7.6), legend.title = element_text(size = 8.2), plot.tag = element_text(size = 12, face = "bold"))
  save_pub_figure_v2(supp1b, file.path(fig_supp_dir, "gse137143_qc", "supp_v2_gse137143_ncbi_rsem_neddylation"), width = 7.40, height = 4.10)

  # 2a. ms_fine: Eligibility & canonical marker dotplot
  el <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_eligibility.tsv"))
  el$is_elig <- tolower(as.character(el$is_eligible)) == "true"
  el$med_c <- as.numeric(el$median_cells_per_donor_case)
  el_p <- el[el$cohort_scope == "primary", , drop = FALSE]
  p_s2a <- ggplot(el_p, aes(x = med_c, y = reorder(cluster_name, med_c), fill = is_elig)) +
    geom_vline(xintercept = 30, linetype = "dashed", color = "#C43E2F") +
    geom_col(width = 0.72) +
    scale_fill_manual(values = c("TRUE" = "#1B7F6E", "FALSE" = "#94A3B8"), name = "DE eligible") +
    labs(title = "Fine subcluster cell depth", x = "Median cells per primary MS donor", y = NULL) +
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

  # 2b. ms_fine: Fine MS subcluster UCell adjusted models (moved from main Fig 5)
  ms_sig <- read_tsv_strict(file.path(res_dir, "v2_m2_ms_subcluster_signatures.tsv"))
  ms_uc <- ms_sig[ms_sig$cohort_scope == "primary" & tolower(ms_sig$assay) == "ucell" &
                    ms_sig$signature_name %in% c("Type_I_IFN", "Type_II_IFN", "Cytotoxicity", "Antigen_Presentation") &
                    ms_sig$cluster_name %in% c("T02", "T06", "T01", "T05", "M01", "M02", "NK01", "B01"), , drop = FALSE]
  ms_uc$lm_est <- as.numeric(ms_uc$lm_est)
  ms_uc$sig_lbl <- ifelse(as.numeric(ms_uc$lm_fdr) < 0.05, "*", ifelse(as.numeric(ms_uc$lm_p) < 0.05, ".", ""))
  ms_uc$sig_short <- gsub("_", " ", ms_uc$signature_name)
  p_s2c <- ggplot(ms_uc, aes(x = cluster_name, y = sig_short, fill = lm_est)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sprintf("%.2f%s", lm_est, sig_lbl)), size = 2.4, color = "#0F172A") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.5, 1.5), name = "UCell beta") +
    labs(title = "Primary MS fine-subcluster UCell signature models (all FDR > 0.05)", x = "GSE144744 subcluster", y = NULL) +
    theme_pub_v2() +
    theme(panel.grid = element_blank(), axis.text.x = element_text(size = 8.0))
  save_pub_figure_v2(p_s2c, file.path(fig_supp_dir, "ms_fine", "supp_v2_ms_fine_ucell_signatures"), width = 7.40, height = 3.20)

  # 3a. gsva_multimethod: Fine subcluster GSVA heatmap
  gsva_eff <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_disease_effects.tsv"))
  fine_cls <- c("T02", "T06", "T07", "T09", "T01", "T03", "T04", "T05", "T08", "M01", "M02", "M04", "M06", "M03", "NK01", "NK02", "B01", "CDC01", "PDC01")
  sel_pws_f <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_E2F_TARGETS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "REACTOME_NEDDYLATION"
  )
  gf <- gsva_eff[gsva_eff$dataset == "MS_GSE144744" & gsva_eff$cohort_scope == "primary" &
                   gsva_eff$cell_type %in% fine_cls & gsva_eff$pathway_id %in% sel_pws_f, , drop = FALSE]
  gf$pw <- clean_pathway_full(gf$pathway_id)
  gf$beta <- pmax(pmin(as.numeric(gf$std_effect), 1.5), -1.5)
  p_s3 <- ggplot(gf, aes(x = factor(cell_type, levels = fine_cls), y = pw, fill = beta)) +
    geom_tile(color = "white", linewidth = 0.35) +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-1.5, 1.5), name = "GSVA beta") +
    labs(title = "Primary MS fine-subcluster GSVA effects (0/19 subclusters FDR < 0.05)", x = "Eligible GSE144744 subcluster", y = NULL) +
    theme_pub_v2() +
    theme(axis.text.x = element_text(size = 7.0, angle = 35, hjust = 1), panel.grid = element_blank())
  save_pub_figure_v2(p_s3, file.path(fig_supp_dir, "gsva_multimethod", "supp_v2_gsva_fine_subclusters"), width = 7.40, height = 3.60)

  # 3b. gsva_multimethod: fgsea vs GSVA method-dependence (moved from main Fig 4c)
  mm <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_multimethod_comparison.tsv"))
  mm_sub <- mm[
    (mm$dataset == "COVID19_EMTAB10026" & mm$cell_type == "Whole_PBMC") |
      (mm$dataset == "MS_GSE144744" & mm$cohort_scope == "primary" & mm$cell_type == "Whole_PBMC") |
      (mm$dataset == "MS_GSE137143" & mm$cell_type == "CD14_Mono"),
    , drop = FALSE
  ]
  mm_sub$cohort_lbl <- ifelse(grepl("10026", mm_sub$dataset), "COVID-19 (Whole PBMC)",
                              ifelse(grepl("144744", mm_sub$dataset), "MS scRNA (Primary PBMC)", "MS Sorted Bulk (CD14+ Mono)"))
  mm_sub$gsva_b <- as.numeric(mm_sub$gsva_std_effect)
  mm_sub$fg_nes <- as.numeric(mm_sub$fgsea_nes)
  mm_sub$sig_cls <- ifelse(as.numeric(mm_sub$gsva_fdr) < 0.05 & as.numeric(mm_sub$fgsea_padj) < 0.05, "Both FDR < 0.05",
                           ifelse(as.numeric(mm_sub$fgsea_padj) < 0.05, "fgsea only (FDR < 0.05)",
                                  ifelse(as.numeric(mm_sub$gsva_fdr) < 0.05, "GSVA only (FDR < 0.05)", "Nonsignificant")))
  mm_sub <- mm_sub[is.finite(mm_sub$gsva_b) & is.finite(mm_sub$fg_nes), , drop = FALSE]
  p_s3b <- ggplot(mm_sub, aes(x = fg_nes, y = gsva_b, color = sig_cls)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#CBD5E1", linewidth = 0.35) +
    geom_point(size = 1.5, alpha = 0.85) +
    facet_wrap(~cohort_lbl, nrow = 1) +
    scale_color_manual(values = c(
      "Both FDR < 0.05" = "#1B7F6E",
      "fgsea only (FDR < 0.05)" = "#D18A27",
      "GSVA only (FDR < 0.05)" = "#2B6CB0",
      "Nonsignificant" = "#94A3B8"
    ), name = NULL) +
    labs(title = "Method-dependence: rank-based fgsea NES vs donor-level GSVA standardized beta", x = "fgsea NES", y = "GSVA beta") +
    theme_pub_v2() +
    theme(legend.position = "bottom")
  save_pub_figure_v2(p_s3b, file.path(fig_supp_dir, "gsva_multimethod", "supp_v2_gsva_vs_fgsea_method_dependence"), width = 7.40, height = 3.80)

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

  # 5a. replication: Fine-subcluster bidirectional gene replication summary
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
    labs(title = "Fine MS subcluster exploratory top-50 replication vs GSE137143 (* target BH < 0.05)", x = NULL, y = "Same-dir. P < 0.05 genes") +
    theme_pub_v2() +
    theme(axis.text.x = element_text(size = 7.2, angle = 22, hjust = 1), legend.position = "bottom")
  save_pub_figure_v2(p_s5, file.path(fig_supp_dir, "replication", "supp_v2_replication_fine_subclusters"), width = 7.40, height = 4.05)

  # 5b. replication: Bidirectional gene replication + 5-method pathway/TF heatmap (moved from main Fig 3b/c)
  gr_broad <- gr[!grepl("^Fine_", gr$matched_cell_type), , drop = FALSE]
  gr_broad$dir_tier <- paste0(
    ifelse(gr_broad$candidate_definition_cohort == "GSE144744", "sc->Bulk", "Bulk->sc"),
    " (", ifelse(gr_broad$replication_tier == "primary_fdr05", "FDR<.05", "Top50 P<.05"), ")"
  )
  gr_broad$comp_short <- ifelse(grepl("CD4", gr_broad$matched_cell_type), "CD4+",
                                ifelse(grepl("CD8", gr_broad$matched_cell_type), "CD8+", "Mono"))
  gr_broad$scope_short <- ifelse(grepl("primary", gr_broad$gse144744_scope), "Primary (11v11)", "Secondary (20v21)")
  gr_broad$n_cand <- as.integer(gr_broad$n_candidates_tested)
  gr_broad$n_nom <- as.integer(gr_broad$n_replicated_same_dir_nom05)
  gr_broad$n_bh <- as.integer(gr_broad$n_replicated_same_dir_bh05)
  gr_broad <- gr_broad[gr_broad$n_cand > 0L, , drop = FALSE]

  p_s5b1 <- ggplot(gr_broad, aes(x = comp_short, y = n_nom, fill = dir_tier)) +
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
    labs(title = "Bidirectional gene replication", x = NULL, y = "Same-dir. P < 0.05 genes") +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.5), strip.text = element_text(size = 7.6), legend.position = "bottom", legend.text = element_text(size = 7.0)) +
    guides(fill = guide_legend(ncol = 1))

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
  p_s5b2 <- ggplot(pr, aes(x = cell_scope, y = method, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(aes(label = sprintf("%.2f\n(%.0f%%)", rho, agr)), size = 2.0, color = "#0F172A") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-0.75, 0.75), name = "rho") +
    labs(title = "5-method pathway & TF concordance", x = NULL, y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.5), axis.text.x = element_text(size = 7.0, angle = 26, hjust = 1),
          legend.position = "right", legend.key.width = unit(7, "pt"), panel.grid = element_blank())

  supp5b <- (p_s5b1 | p_s5b2) + plot_layout(widths = c(1.0, 1.05)) + plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold"))
  save_pub_figure_v2(supp5b, file.path(fig_supp_dir, "replication", "supp_v2_replication_bidirectional_and_5method"), width = 7.40, height = 4.20)

  # 5c. replication: Stouffer Z & LODO + GSVA cross-cohort concordance (moved from main Fig 5)
  cc <- read_tsv_strict(file.path(res_dir, "v2_m4_gsva_cross_cohort_concordance.tsv"))
  cc_ms <- cc[grepl("MS_GSE144744_primary_vs_MS_GSE137143|MS_GSE144744_secondary_vs_MS_GSE137143", cc$comparison_pair), , drop = FALSE]
  cc_ms <- cc_ms[cc_ms$cell_type_a %in% c("CD4_T", "CD8_T", "Classical_Mono", "T02", "T06", "T01", "T05", "M01", "M02", "M06"), , drop = FALSE]
  cc_ms$lbl <- paste0(gsub("_", " ", cc_ms$cell_type_a), " vs ", gsub("_", " ", cc_ms$cell_type_b),
                      " (", ifelse(grepl("primary", cc_ms$comparison_pair), "Prim.", "Sec."), ")")
  cc_ms$rho <- as.numeric(cc_ms$spearman_std_effect)
  cc_ms$agr <- 100 * as.numeric(cc_ms$directional_agreement_rate)
  cc_ms$lbl <- factor(cc_ms$lbl, levels = cc_ms$lbl[order(cc_ms$rho)])

  p_s5c1 <- ggplot(cc_ms, aes(x = rho, y = lbl, fill = rho > 0)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_col(width = 0.68) +
    geom_text(aes(label = sprintf("%.0f%%", agr), x = ifelse(rho >= 0, rho + 0.02, rho - 0.02), hjust = ifelse(rho >= 0, 0, 1)),
              size = 2.0) +
    scale_fill_manual(values = c("TRUE" = "#1B7F6E", "FALSE" = "#2B6CB0"), guide = "none") +
    scale_x_continuous(limits = c(-0.48, 0.58)) +
    labs(title = "MS scRNA vs bulk GSVA", x = "Spearman rho (% dir. agr.)", y = NULL) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.4), axis.text.y = element_text(size = 6.6))

  lodo_df <- read_tsv_strict(file.path(get_v2_intermediates_dir("m6"), "v2_m6_cross_cohort_meta_lodo.tsv"))
  sel_lodo <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_E2F_TARGETS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "REACTOME_SIGNALING_BY_INTERLEUKINS", "REACTOME_NEDDYLATION"
  )
  ld <- lodo_df[lodo_df$pathway_id %in% sel_lodo, , drop = FALSE]
  ld$pw <- clean_pathway_full(ld$pathway_id)
  ld_long <- data.table::melt(
    data.table::as.data.table(ld[, c("pw", "stouffer_z_3cohort_cd14", "lodo_z_no_covid", "lodo_z_no_ms_sc", "lodo_z_no_ms_bulk")]),
    id.vars = "pw", variable.name = "lodo_arm", value.name = "z"
  )
  ld_long$lodo_arm <- factor(ld_long$lodo_arm, levels = c(
    "stouffer_z_3cohort_cd14", "lodo_z_no_covid", "lodo_z_no_ms_sc", "lodo_z_no_ms_bulk"
  ), labels = c("All 3 cohorts", "Drop COVID-19", "Drop MS scRNA", "Drop MS bulk"))

  p_s5c2 <- ggplot(ld_long, aes(x = z, y = pw, color = lodo_arm, shape = lodo_arm)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
    geom_point(size = 2.0, position = position_dodge(width = 0.45)) +
    scale_color_manual(values = c("All 3 cohorts" = "#0F172A", "Drop COVID-19" = "#C43E2F", "Drop MS scRNA" = "#7C3AED", "Drop MS bulk" = "#2B6CB0"), name = NULL) +
    scale_shape_manual(values = c(16, 17, 15, 18), name = NULL) +
    labs(
      title = "3-context Stouffer Z & LODO",
      subtitle = "Descriptive only (PBMC + CD14+ Mono)",
      x = "Signed Stouffer Z", y = NULL
    ) +
    theme_pub_v2() +
    theme(plot.title = element_text(size = 9.4), plot.subtitle = element_text(size = 6.9),
          axis.text.y = element_text(size = 6.8), legend.position = "bottom", legend.text = element_text(size = 7.0)) +
    guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

  supp5c <- (p_s5c1 | p_s5c2) + plot_layout(widths = c(1.0, 1.08)) + plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 12, face = "bold"))
  save_pub_figure_v2(supp5c, file.path(fig_supp_dir, "replication", "supp_v2_stouffer_lodo_and_gsva_concordance"), width = 7.40, height = 4.40)

  # 6. v1_preserved: V1 Sensitivity S1-S6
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
    labs(title = "Preserved V1 sensitivity log2FC Spearman concordance (S1-S6)", x = "Spearman rho vs primary", y = NULL) +
    theme_pub_v2() +
    theme(axis.text.y = element_text(size = 7.2), legend.position = "bottom")
  save_pub_figure_v2(p_s6, file.path(fig_supp_dir, "v1_preserved", "supp_v2_v1_preserved_sensitivities_s1_s6"), width = 7.40, height = 4.20)

  # 7a. cellanova: Batch control-pool audit + hyperparameter sensitivity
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

  # 7b. cellanova: Batch-colored and disease-colored UMAPs across Uncorrected, Harmony, CellANOVA
  cov_u_p <- file.path(scratch_root, "intermediates", "v2", "m3", "covid_cellanova_umap_viz.tsv.gz")
  ms_u_p <- file.path(scratch_root, "intermediates", "v2", "m3", "ms_cellanova_umap_viz.tsv.gz")
  if (file.exists(cov_u_p) && file.exists(ms_u_p)) {
    cov_u <- read_gz_tsv(cov_u_p)
    ms_u <- read_gz_tsv(ms_u_p)
    set.seed(42L)
    if (nrow(cov_u) > 2500L) cov_u <- cov_u[sample.int(nrow(cov_u), 2500L), , drop = FALSE]
    if (nrow(ms_u) > 2500L) ms_u <- ms_u[sample.int(nrow(ms_u), 2500L), , drop = FALSE]

    mk_bd_long <- function(df, ds_lbl, batch_col) {
      rbind(
        data.frame(ds = ds_lbl, method = "Uncorrected", u1 = df$umap1_uncorrected, u2 = df$umap2_uncorrected,
                   batch = as.character(df[[batch_col]]), group = as.character(df$group), stringsAsFactors = FALSE),
        data.frame(ds = ds_lbl, method = "Harmony",     u1 = df$umap1_harmony,     u2 = df$umap2_harmony,
                   batch = as.character(df[[batch_col]]), group = as.character(df$group), stringsAsFactors = FALSE),
        data.frame(ds = ds_lbl, method = "CellANOVA",   u1 = df$umap1_cellanova,   u2 = df$umap2_cellanova,
                   batch = as.character(df[[batch_col]]), group = as.character(df$group), stringsAsFactors = FALSE)
      )
    }
    cov_bd <- mk_bd_long(cov_u, "COVID-19\n(Camb.+Ncl)", "site")
    cov_bd$method <- factor(cov_bd$method, levels = c("Uncorrected", "Harmony", "CellANOVA"))
    ms_bd <- mk_bd_long(ms_u, "MS Primary\n(11 vs 11)", "exp_name")
    ms_bd$method <- factor(ms_bd$method, levels = c("Uncorrected", "Harmony", "CellANOVA"))

    p_b_cov <- ggplot(cov_bd, aes(x = u1, y = u2, color = batch)) +
      geom_point(size = 0.24, alpha = 0.52) +
      facet_wrap(~method, nrow = 1, scales = "free") +
      scale_color_manual(values = c("Cambridge" = "#2B6CB0", "Ncl" = "#DD6B20"), name = "COVID site") +
      guides(color = guide_legend(override.aes = list(size = 2.0, alpha = 1))) +
      labs(title = "COVID-19 site mixing (Cambridge vs Newcastle; 2,500 cells)", x = "UMAP 1", y = "UMAP 2") +
      theme_umap_pub_v2() +
      theme(plot.title = element_text(size = 9.2), legend.position = "bottom")

    p_b_ms <- ggplot(ms_bd, aes(x = u1, y = u2, color = batch)) +
      geom_point(size = 0.24, alpha = 0.52) +
      facet_wrap(~method, nrow = 1, scales = "free") +
      scale_color_brewer(palette = "Dark2", name = "MS pool") +
      guides(color = guide_legend(nrow = 1, override.aes = list(size = 2.0, alpha = 1))) +
      labs(title = "MS primary batch mixing (6 sequencing pools; 2,500 cells)", x = "UMAP 1", y = "UMAP 2") +
      theme_umap_pub_v2() +
      theme(plot.title = element_text(size = 9.2), legend.position = "bottom", legend.text = element_text(size = 6.8))

    all_bd_grp <- rbind(cov_bd, ms_bd)
    all_bd_grp$ds <- factor(all_bd_grp$ds, levels = c("COVID-19\n(Camb.+Ncl)", "MS Primary\n(11 vs 11)"))
    all_bd_grp$grp_lbl <- ifelse(all_bd_grp$group == "COVID", "COVID-19",
                                 ifelse(all_bd_grp$group == "CTRL", "COVID CTRL",
                                        ifelse(all_bd_grp$group == "MS", "MS Primary", "MS HI2")))
    p_d_both <- ggplot(all_bd_grp, aes(x = u1, y = u2, color = grp_lbl)) +
      geom_point(size = 0.22, alpha = 0.45) +
      facet_grid(ds ~ method, scales = "free") +
      scale_color_manual(values = PAL_DISEASE, name = "Clinical status") +
      guides(color = guide_legend(nrow = 1, override.aes = list(size = 2.0, alpha = 1))) +
      labs(title = "Clinical disease status across Uncorrected, Harmony, and CellANOVA embeddings", x = "UMAP 1", y = "UMAP 2") +
      theme_umap_pub_v2() +
      theme(plot.title = element_text(size = 9.2), legend.position = "bottom")

    supp7b <- p_b_cov / p_b_ms / p_d_both +
      plot_layout(heights = c(1.0, 1.0, 1.7)) +
      plot_annotation(tag_levels = "a") &
      theme(plot.tag = element_text(size = 12, face = "bold"))
    save_pub_figure_v2(supp7b, file.path(fig_supp_dir, "cellanova", "supp_v2_cellanova_batch_disease_umaps"), width = 7.40, height = 8.40)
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
