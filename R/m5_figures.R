#!/usr/bin/env Rscript
# Publication-style scientific figures (Nature-family aesthetic) for:
#   Shared and Distinct Immune Transcriptional Programs in COVID-19 and Multiple Sclerosis
#
# Main figures (landscape 9.4 x 6.2-6.4 in for 100% page-width PDF embedding without clipping):
#   figures/main/fig1_study_design_cohorts.{pdf,svg,png}
#   figures/main/fig2_global_celltype_responses.{pdf,svg,png}
#   figures/main/fig3_pathways_sensitivity.{pdf,svg,png}
#   figures/main/fig4_reference_mapping_replicability.{pdf,svg,png}
#   figures/main/fig5_cellular_signature_heterogeneity.{pdf,svg,png}
#
# Hierarchical supplementary figures under figures/supplementary/<topic>/:
#   qc/supp_qc_pseudobulk_conservation
#   qc/supp_qc_arhgef25_audit
#   whole_pbmc/supp_whole_pbmc_singscore_distributions
#   single_cell/supp_sc_celltype_eligibility_markers
#   reference_mapping/supp_m3b_bidirectional_metrics_confusion
#   ucell/supp_m3c_ucell_donor_celltype_tests
#   cross_disease/supp_m4_cross_disease_celltype_fgsea
#   robustness/supp_m4_lodo_and_sensitivities

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
})

repo_root <- Sys.getenv("REPO_ROOT", unset = getwd())
source(file.path(repo_root, "R", "common", "io_schemas.R"))
source(file.path(repo_root, "R", "common", "plot_theme.R"))

scratch_root <- get_scratch_root()
res_dir <- file.path(repo_root, "results")
fig_main_dir <- file.path(repo_root, "figures", "main")
fig_supp_dir <- file.path(repo_root, "figures", "supplementary")

read_gz_tsv <- function(p) {
  data.table::fread(
    cmd = paste("gzip -dc", shQuote(p)),
    sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE
  )
}

# Remove obsolete old v1 main figure files from figures/main/ if present (archived in figures/archive_v1/main/)
cleanup_old_main_and_supp <- function() {
  old_stems <- c(
    "fig1_cohort_design_whole_pbmc",
    "fig2_composition_celltype_de",
    "fig3_cross_disease_sensitivity",
    "fig4_lodo_pathway_concordance",
    "fig5_cross_cohort_mapping_ucell"
  )
  for (st in old_stems) {
    for (ext in c("pdf", "svg", "png")) {
      p <- file.path(fig_main_dir, paste0(st, ".", ext))
      if (file.exists(p)) file.remove(p)
    }
  }
  # Replace old sensitivity correlation figure with consolidated supp_m4_lodo_and_sensitivities
  for (ext in c("pdf", "svg", "png")) {
    p <- file.path(fig_supp_dir, "robustness", paste0("supp_m4_sensitivity_logfc_correlations.", ext))
    if (file.exists(p)) file.remove(p)
  }
}

# ==============================================================================
# MAIN FIGURE 1: Study Design, Analytical Workflow, and Cohort Characterization
# ==============================================================================
build_fig1 <- function() {
  message("[fig1] Building Study Design, Workflow, and Cohort Characterization...")

  # Panel a: Crisp Iconographic Study-Design & Workflow Schematic (pure vector ggplot2, minimal text)
  mk_circle <- function(cx, cy, r, n = 40, grp = "c") {
    th <- seq(0, 2 * pi, length.out = n)
    data.frame(x = cx + r * cos(th), y = cy + r * sin(th), grp = grp, stringsAsFactors = FALSE)
  }

  # 1. Card geometry (coord_fixed ratio=1 on xlim 0..14.0, ylim 0..4.0 => true circles!)
  cards <- data.frame(
    id   = 1:7,
    xmin = c(0.10, 0.10, 3.60, 6.70, 6.70, 6.70, 10.90),
    xmax = c(3.12, 3.12, 6.18, 10.38, 10.38, 10.38, 13.90),
    ymin = c(2.38, 0.72, 1.25, 2.86, 1.77, 0.68, 1.25),
    ymax = c(3.74, 2.08, 3.22, 3.76, 2.67, 1.58, 3.22),
    fill = c("#FEF2F2", "#F5F3FF", "#F0F6FC", "#FFF7ED", "#ECFDF5", "#EFF6FF", "#F8FAFC"),
    col  = c("#C43E2F", "#6B4C9A", "#2B5B84", "#C84B31", "#1B7F6E", "#2B6CB0", "#1E293B"),
    stringsAsFactors = FALSE
  )

  # Accent top/left bars on cards for clean editorial hierarchy
  accents <- data.frame(
    xmin = cards$xmin,
    xmax = cards$xmin + 0.09,
    ymin = cards$ymin,
    ymax = cards$ymax,
    col  = cards$col,
    stringsAsFactors = FALSE
  )

  # Text labels (strictly 1 crisp title + 1 concise tag line per card)
  card_txt <- data.frame(
    x     = c(1.18, 1.18, 4.89, 7.72, 7.72, 7.72, 12.40),
    y_t   = c(3.26, 1.60, 1.84, 3.47, 2.38, 1.29, 1.84),
    y_s   = c(2.86, 1.20, 1.51, 3.13, 2.04, 0.95, 1.51),
    hjust = c(0,    0,    0.5,  0,    0,    0,    0.5),
    title = c("COVID-19 PBMC", "Naive RRMS PBMC", "Raw UMI & QC",
              "DE & Pathways", "Blind Mapping", "Immune Scoring", "Cross-Disease"),
    sub   = c("81 vs 23 · 554k cells", "11 vs 11 · 123k cells", "12,005 genes · 6+1 pops",
              "edgeR · fgsea · CAMERA · CLR", "Seurat v5 · MetaNeighbor",
              "UCell · singscore · OLS", "4-way · LODO · 6 sens."),
    col   = c("#991B1B", "#5B21B6", "#1E3A8A", "#9A3412", "#065F46", "#1E40AF", "#0F172A"),
    stringsAsFactors = FALSE
  )

  # Connectors between stages
  arrows_df <- data.frame(
    x    = c(3.12, 3.12, 6.18, 6.18, 6.18, 10.38, 10.38, 10.38),
    y    = c(3.06, 1.40, 2.65, 2.24, 1.82, 3.31,  2.22,  1.13),
    xend = c(3.58, 3.58, 6.68, 6.68, 6.68, 10.88, 10.88, 10.88),
    yend = c(2.55, 1.92, 3.31, 2.22, 1.13, 2.65,  2.24,  1.82)
  )

  # --- Custom Vector Icons ---
  # Icon 1: COVID-19 Virion at (0.64, 3.06)
  vir_body  <- mk_circle(0.64, 3.06, 0.21, grp = "vir_body")
  vir_inner <- mk_circle(0.58, 3.12, 0.06, grp = "vir_in")
  sp_ang <- seq(0, 2 * pi - pi / 4, length.out = 8)
  vir_spikes <- data.frame(
    x = 0.64 + 0.20 * cos(sp_ang), y = 3.06 + 0.20 * sin(sp_ang),
    xend = 0.64 + 0.34 * cos(sp_ang), yend = 3.06 + 0.34 * sin(sp_ang)
  )
  vir_tips <- data.frame(x = 0.64 + 0.35 * cos(sp_ang), y = 3.06 + 0.35 * sin(sp_ang))

  # Icon 2: PBMC / Immune Leukocyte Cluster at (0.64, 1.40)
  ms_outer <- mk_circle(0.64, 1.40, 0.29, grp = "ms_out")
  ms_nuc1  <- mk_circle(0.57, 1.44, 0.11, grp = "ms_n1")
  ms_nuc2  <- mk_circle(0.71, 1.36, 0.09, grp = "ms_n2")
  ms_sat   <- data.frame(x = c(0.36, 0.92, 0.86), y = c(1.66, 1.62, 1.12))

  # Icon 3: 3x3 Integer Matrix + Filter Funnel at (4.89, 2.60)
  grid_xy <- expand.grid(gx = c(-0.22, 0, 0.22), gy = c(0.18, 0.02, -0.14))
  mat_tiles <- data.frame(
    xmin = 4.89 + grid_xy$gx - 0.08, xmax = 4.89 + grid_xy$gx + 0.08,
    ymin = 2.74 + grid_xy$gy - 0.06, ymax = 2.74 + grid_xy$gy + 0.06,
    fill = c("#BFDBFE", "#3B82F6", "#93C5FD", "#2563EB", "#DBEAFE", "#1D4ED8", "#60A5FA", "#93C5FD", "#2B5B84"),
    stringsAsFactors = FALSE
  )
  funnel_poly <- data.frame(
    x = c(4.55, 5.23, 4.98, 4.98, 4.80, 4.80),
    y = c(2.47, 2.47, 2.26, 2.10, 2.10, 2.26),
    grp = "funnel"
  )

  # Icon 4: Mini Volcano Plot inside (6.92..7.54, 3.01..3.61)
  volc_axes <- data.frame(
    x = c(6.95, 6.95), y = c(3.03, 3.03),
    xend = c(7.53, 6.95), yend = c(3.03, 3.59)
  )
  volc_pts <- data.frame(
    x = c(7.24, 7.20, 7.28, 7.12, 7.05, 7.02, 7.36, 7.42, 7.46, 7.49, 7.39),
    y = c(3.09, 3.14, 3.12, 3.27, 3.38, 3.50, 3.29, 3.41, 3.52, 3.35, 3.47),
    col = c("#94A3B8", "#94A3B8", "#94A3B8", "#2B6CB0", "#2B6CB0", "#2B6CB0",
            "#C43E2F", "#C43E2F", "#C43E2F", "#C43E2F", "#C43E2F"),
    stringsAsFactors = FALSE
  )

  # Icon 5: Mini Reference Mapping (2 clusters + projection arrow) inside (6.92..7.54, 1.92..2.52)
  map_pts <- data.frame(
    x = c(7.01, 7.06, 7.11, 7.04, 7.38, 7.45, 7.42, 7.49),
    y = c(2.04, 2.13, 2.02, 2.08, 2.38, 2.46, 2.33, 2.40),
    col = c("#2B6CB0", "#2B6CB0", "#56B4E9", "#2B6CB0", "#1B7F6E", "#1B7F6E", "#0F766E", "#1B7F6E"),
    stringsAsFactors = FALSE
  )

  # Icon 6: Mini Dot-Range Signature Plot inside (6.92..7.54, 0.83..1.43)
  sig_seg <- data.frame(
    x = c(7.26, 7.18, 7.04), xend = c(7.50, 7.42, 7.26),
    y = c(1.33, 1.13, 0.93), yend = c(1.33, 1.13, 0.93),
    col = c("#C43E2F", "#C43E2F", "#6B4C9A"),
    stringsAsFactors = FALSE
  )
  sig_pts <- data.frame(x = c(7.38, 7.30, 7.15), y = c(1.33, 1.13, 0.93), col = sig_seg$col, stringsAsFactors = FALSE)

  # Icon 7: Mini 4-Quadrant Cross-Disease Scatter at (12.40, 2.55)
  q_axes <- data.frame(
    x = c(11.98, 12.40), y = c(2.55, 2.15),
    xend = c(12.82, 12.40), yend = c(2.55, 2.95)
  )
  q_pts <- data.frame(
    x = c(12.62, 12.73, 12.56, 12.66, 12.75, 12.50, 12.22, 12.30, 12.14),
    y = c(2.84,  2.76,  2.34,  2.26,  2.22,  2.42,  2.48,  2.62,  2.36),
    col = c("#1B7F6E", "#1B7F6E", "#C43E2F", "#C43E2F", "#C43E2F", "#C43E2F",
            "#94A3B8", "#94A3B8", "#4B78A8"),
    stringsAsFactors = FALSE
  )

  # Compact bottom guardrail pills
  pills <- data.frame(
    xmin = c(2.20, 5.65, 8.95),
    xmax = c(5.35, 8.65, 11.80),
    ymin = 0.08, ymax = 0.44,
    lbl  = c("Donor = biological replicate", "Raw UMIs untouched for DE", "Observational & hypothesis-generating"),
    stringsAsFactors = FALSE
  )

  p1a <- ggplot() +
    # Connectors
    geom_segment(
      data = arrows_df,
      aes(x = x, y = y, xend = xend, yend = yend),
      color = "#64748B", linewidth = 0.55,
      arrow = arrow(length = unit(3.8, "pt"), type = "closed")
    ) +
    # Cards & left accent bars
    geom_rect(data = cards, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.55) +
    geom_rect(data = accents, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = col), color = NA) +
    # Icon 1: COVID Virion
    geom_segment(data = vir_spikes, aes(x = x, y = y, xend = xend, yend = yend), color = "#C43E2F", linewidth = 0.55) +
    geom_point(data = vir_tips, aes(x = x, y = y), color = "#C43E2F", size = 1.2) +
    geom_polygon(data = vir_body, aes(x = x, y = y, group = grp), fill = "#DC2626", color = "#991B1B", linewidth = 0.45) +
    geom_polygon(data = vir_inner, aes(x = x, y = y, group = grp), fill = "#FCA5A5", color = NA) +
    # Icon 2: MS PBMC Leukocyte
    geom_polygon(data = ms_outer, aes(x = x, y = y, group = grp), fill = "#DDD6FE", color = "#6B4C9A", linewidth = 0.5) +
    geom_polygon(data = ms_nuc1, aes(x = x, y = y, group = grp), fill = "#6B4C9A", color = NA) +
    geom_polygon(data = ms_nuc2, aes(x = x, y = y, group = grp), fill = "#7C3AED", color = NA) +
    geom_point(data = ms_sat, aes(x = x, y = y), color = "#6B4C9A", size = 1.35, alpha = 0.85) +
    # Icon 3: Matrix + Funnel
    geom_rect(data = mat_tiles, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill), color = "white", linewidth = 0.25) +
    geom_polygon(data = funnel_poly, aes(x = x, y = y, group = grp), fill = "#2B5B84", color = "#1E3A8A", linewidth = 0.35) +
    # Icon 4: Mini Volcano
    geom_segment(data = volc_axes, aes(x = x, y = y, xend = xend, yend = yend), color = "#64748B", linewidth = 0.4) +
    annotate("segment", x = 6.95, xend = 7.53, y = 3.22, yend = 3.22, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
    geom_point(data = volc_pts, aes(x = x, y = y, color = col), size = 1.05) +
    # Icon 5: Mini Reference Mapping
    geom_point(data = map_pts, aes(x = x, y = y, color = col), size = 1.25) +
    annotate("curve", x = 7.12, y = 2.15, xend = 7.36, yend = 2.38, curvature = -0.25,
             color = "#0F766E", linewidth = 0.55, arrow = arrow(length = unit(3.0, "pt"), type = "closed")) +
    # Icon 6: Mini Dot-Range Signatures
    annotate("segment", x = 7.18, xend = 7.18, y = 0.85, yend = 1.42, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
    geom_segment(data = sig_seg, aes(x = x, y = y, xend = xend, yend = yend, color = col), linewidth = 0.55) +
    geom_point(data = sig_pts, aes(x = x, y = y, color = col), size = 1.55) +
    # Icon 7: Mini 4-Quadrant Scatter
    geom_segment(data = q_axes, aes(x = x, y = y, xend = xend, yend = yend), color = "#64748B", linewidth = 0.4) +
    geom_point(data = q_pts, aes(x = x, y = y, color = col), size = 1.35) +
    # Card titles & compact metric tags
    geom_text(data = card_txt, aes(x = x, y = y_t, label = title, color = col, hjust = hjust), fontface = "bold", size = 2.55) +
    geom_text(data = card_txt, aes(x = x, y = y_s, label = sub, hjust = hjust), color = "#334155", size = 2.05) +
    # Bottom guardrail pills
    geom_rect(data = pills, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.35) +
    geom_text(data = pills, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = lbl), color = "#475569", size = 1.95, fontface = "italic") +
    scale_fill_identity() +
    scale_color_identity() +
    coord_fixed(ratio = 1, xlim = c(0.0, 14.0), ylim = c(0.0, 3.92), expand = FALSE) +
    labs(title = "Protocol-governed comparative workflow") +
    theme_void(base_size = 8.0) +
    theme(
      plot.title = element_text(color = "#0F172A", size = 8.8, face = "bold", margin = margin(b = 2, l = 2)),
      plot.margin = margin(2, 2, 2, 2)
    )

  # Panel b: Verified Cohort Structure (concise labels)
  coh <- read_tsv_strict(file.path(res_dir, "m0_cohort_summary.tsv"))
  coh$n_donors <- as.integer(coh$n_donors)
  coh$n_cells_qualifying <- as.integer(coh$n_cells_qualifying)
  coh$n_female <- as.integer(coh$n_female)
  coh$n_male <- as.integer(coh$n_male)
  coh$role <- ifelse(
    toupper(coh$included_in_primary) == "TRUE", "Primary",
    ifelse(coh$group_label %in% c("MS1", "HI1"), "Secondary", "Excluded")
  )
  arm_labels <- c(
    "Symptomatic_Acute_COVID19" = "COVID: Acute",
    "Unstimulated_Healthy_Control" = "COVID: CTRL",
    "Excluded_NonCOVID_LPS_Asymptomatic_RepeatSamples" = "COVID: Excluded*",
    "MS2_RRMS_TreatmentNaive_Female_Primary" = "MS: Naive MS2",
    "HI2_HealthyControl_Female_Primary" = "MS: HI2 CTRL",
    "MS1_RRMS_PreviouslyTreated_Secondary" = "MS: Treated MS1",
    "HI1_HealthyControl_Secondary" = "MS: HI1 CTRL",
    "PPMS_Excluded" = "MS: PPMS",
    "HI3_PPMS_Control_Excluded" = "MS: HI3 CTRL",
    "MS1_PostNatalizumab_Excluded" = "MS: Post-nat MS1"
  )
  coh$label <- unname(arm_labels[coh$cohort_arm])
  coh$label <- factor(coh$label, levels = rev(unname(arm_labels)))
  coh$bar_txt <- ifelse(
    coh$group_label == "EXCLUDED",
    sprintf("%d* (39 smp)", coh$n_donors),
    sprintf("%d (%dk)", coh$n_donors, round(coh$n_cells_qualifying / 1000))
  )
  pal_role_short <- c("Primary" = "#2B5B84", "Secondary" = "#D18A27", "Excluded" = "#CBD5E1")

  p1b <- ggplot(coh, aes(x = n_donors, y = label, fill = role)) +
    geom_col(width = 0.68, color = "#334155", linewidth = 0.25) +
    geom_text(aes(label = bar_txt), hjust = -0.06, size = 2.0, color = "#1E293B") +
    scale_fill_manual(values = pal_role_short, name = NULL) +
    scale_x_continuous(limits = c(0, 145), breaks = seq(0, 120, 40), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "Verified cohort arms",
      subtitle = "*130 COVID & 62 MS unique donors",
      x = "Biological donors (n)", y = NULL
    ) +
    theme_pub(base_size = 7.8) +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 6.7),
      axis.text.y = element_text(size = 6.8),
      plot.subtitle = element_text(size = 6.5)
    )

  # Panel c: Donor Age Distribution across primary cohorts (+ COVID severity color/strip)
  cov_d <- read_tsv_strict(file.path(scratch_root, "intermediates", "m1", "covid_whole_pbmc_donors.tsv"))
  ms_d <- read_tsv_strict(file.path(scratch_root, "intermediates", "m1", "ms_whole_pbmc_donors.tsv"))
  ms_p <- ms_d[tolower(as.character(ms_d$is_primary_ms)) %in% c("true", "t", "1"), , drop = FALSE]

  age_df <- rbind(
    data.frame(
      cohort = ifelse(cov_d$group == "COVID", "COVID\n(n=81)", "CTRL\n(n=23)"),
      group_key = ifelse(cov_d$group == "COVID", "COVID", "CTRL"),
      age = as.numeric(cov_d$age_mid),
      stringsAsFactors = FALSE
    ),
    data.frame(
      cohort = ifelse(ms_p$group == "MS2", "MS2\n(n=11)", "HI2\n(n=11)"),
      group_key = as.character(ms_p$group),
      age = as.numeric(ms_p$age_sampling),
      stringsAsFactors = FALSE
    )
  )
  age_df$cohort <- factor(age_df$cohort, levels = c("CTRL\n(n=23)", "COVID\n(n=81)", "HI2\n(n=11)", "MS2\n(n=11)"))

  p1c <- ggplot(age_df, aes(x = cohort, y = age, fill = group_key)) +
    geom_boxplot(width = 0.52, outlier.shape = NA, alpha = 0.72, color = "#1E293B", linewidth = 0.35) +
    geom_jitter(width = 0.16, size = 1.0, alpha = 0.65, color = "#0F172A") +
    scale_fill_manual(values = PAL_DISEASE, guide = "none") +
    scale_y_continuous(limits = c(12, 98), breaks = seq(20, 90, 20)) +
    labs(
      title = "Primary donor ages",
      subtitle = "COVID midpoint; MS female-only",
      x = NULL, y = "Age (years)"
    ) +
    theme_pub(base_size = 7.8) +
    theme(axis.text.x = element_text(size = 6.7), plot.subtitle = element_text(size = 6.5))

  # Panel d: Mean PBMC Lineage Composition (7 populations)
  comp <- read_tsv_strict(file.path(res_dir, "m2_composition_donor.tsv"))
  comp$proportion <- as.numeric(comp$proportion)
  comp$ct_label <- factor(format_celltype(comp$cell_type), levels = rev(CELLTYPE_ORDER))
  comp_grp <- aggregate(proportion ~ dataset + group + ct_label, data = comp, FUN = mean)
  comp_grp$arm <- factor(
    ifelse(comp_grp$group == "CTRL", "COVID CTRL",
      ifelse(comp_grp$group == "COVID", "COVID",
        ifelse(comp_grp$group == "HI2", "MS HI2", "MS2"))),
    levels = c("COVID CTRL", "COVID", "MS HI2", "MS2")
  )

  p1d <- ggplot(comp_grp, aes(x = arm, y = proportion * 100, fill = ct_label)) +
    geom_col(width = 0.62, color = "white", linewidth = 0.25) +
    scale_fill_manual(values = PAL_CELLTYPE, name = "PBMC Population", breaks = CELLTYPE_ORDER) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "Mean PBMC composition (K = 7)",
      subtitle = "Relative proportions incl. Other PBMC",
      x = NULL, y = "Mean proportion (%)"
    ) +
    theme_pub(base_size = 8.0) +
    theme(
      axis.text.x = element_text(size = 7.0, angle = 20, hjust = 1),
      legend.position = "right",
      legend.key.size = unit(7.5, "pt"),
      legend.text = element_text(size = 6.8),
      legend.title = element_text(size = 7.2),
      plot.subtitle = element_text(size = 6.7)
    )

  bottom_row <- p1b + p1c + p1d + plot_layout(widths = c(1.55, 0.95, 1.15))
  fig1 <- (p1a / bottom_row) +
    plot_layout(heights = c(1.02, 1.18)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 11, face = "bold", color = "#0F172A"))

  save_pub_figure(fig1, file.path(fig_main_dir, "fig1_study_design_cohorts"), width = 9.4, height = 6.2)
}

# ==============================================================================
# MAIN FIGURE 2: Global Whole-PBMC and Cell-Type-Specific Transcriptional Responses
# ==============================================================================
build_fig2 <- function() {
  message("[fig2] Building Global and Cell-Type-Specific Immune Transcriptional Responses...")

  de_cov <- read_tsv_strict(file.path(res_dir, "m1_de_covid.tsv"))
  de_ms <- read_tsv_strict(file.path(res_dir, "m1_de_ms_primary.tsv"))
  for (col in c("logFC", "FDR", "PValue")) {
    de_cov[[col]] <- as.numeric(de_cov[[col]])
    de_ms[[col]] <- as.numeric(de_ms[[col]])
  }

  # Panel a: COVID-19 Whole-PBMC Volcano
  de_cov$neglog10_fdr <- pmin(20, -log10(pmax(de_cov$FDR, 1e-300)))
  de_cov$sig_cls <- ifelse(de_cov$FDR < 0.05 & de_cov$logFC > 0, "Up (FDR<0.05)",
                    ifelse(de_cov$FDR < 0.05 & de_cov$logFC < 0, "Down (FDR<0.05)", "NS"))
  # Curated non-crowded top COVID markers (6 crisp genes)
  cov_lbl <- de_cov[de_cov$gene_symbol %in% c("GRIP1", "IGLV3-12", "MCM10", "MKI67", "HJURP", "CCNA2"), ]

  p2a <- ggplot(de_cov, aes(x = logFC, y = neglog10_fdr, color = sig_cls)) +
    geom_point(size = 0.45, alpha = 0.55) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#475569", linewidth = 0.35) +
    geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.25) +
    geom_text_repel(
      data = cov_lbl, aes(label = gene_symbol),
      size = 2.1, color = "#0F172A", fontface = "italic",
      box.padding = 0.34, point.padding = 0.22, force = 3.5, max.overlaps = 20,
      min.segment.length = 0.05, segment.color = "#64748B", segment.size = 0.25, seed = 42
    ) +
    scale_color_manual(values = c("Up (FDR<0.05)" = "#C43E2F", "Down (FDR<0.05)" = "#4B78A8", "NS" = "#CBD5E1"), name = NULL) +
    labs(
      title = "COVID-19 whole-PBMC DE",
      subtitle = "81 vs 23 donors | 5,736 / 15,218 FDR < 0.05",
      x = "log2 fold change (COVID / CTRL)", y = "-log10(BH FDR) [capped 20]"
    ) +
    theme_pub(base_size = 7.8) +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.8), plot.subtitle = element_text(size = 6.7))

  # Panel b: Primary MS Whole-PBMC Volcano (explicitly flagging ARHGEF25 2-donor outlier)
  de_ms$neglog10_fdr <- -log10(pmax(de_ms$FDR, 1e-300))
  de_ms$sig_cls <- ifelse(de_ms$gene_symbol == "ARHGEF25", "2-donor outlier (FDR<0.05)", "NS (FDR>=0.05)")
  ms_lbl <- de_ms[de_ms$gene_symbol %in% c("ARHGEF25", "GNG11", "PF4V1", "CAVIN3", "PF4"), ]
  ms_lbl$disp <- ifelse(ms_lbl$gene_symbol == "ARHGEF25", "ARHGEF25\n(2 HI2, HE-MK-003)", ms_lbl$gene_symbol)

  p2b <- ggplot(de_ms, aes(x = logFC, y = neglog10_fdr, color = sig_cls)) +
    geom_point(aes(size = sig_cls), alpha = 0.65) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#475569", linewidth = 0.35) +
    geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.25) +
    geom_text_repel(
      data = ms_lbl, aes(label = disp),
      size = 2.05, color = "#0F172A", fontface = "italic",
      box.padding = 0.32, point.padding = 0.18, max.overlaps = 20,
      segment.color = "#64748B", segment.size = 0.25, seed = 42
    ) +
    scale_color_manual(values = c("2-donor outlier (FDR<0.05)" = "#6B4C9A", "NS (FDR>=0.05)" = "#CBD5E1"), name = NULL) +
    scale_size_manual(values = c("2-donor outlier (FDR<0.05)" = 2.0, "NS (FDR>=0.05)" = 0.45), guide = "none") +
    scale_y_continuous(limits = c(0, 2.05)) +
    labs(
      title = "MS primary whole-PBMC DE",
      subtitle = "11 MS2 vs 11 HI2 | 1 / 13,930 FDR < 0.05",
      x = "log2 fold change (MS2 / HI2)", y = "-log10(BH FDR)"
    ) +
    theme_pub(base_size = 7.8) +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.8), plot.subtitle = element_text(size = 6.7))

  # Panel c: Downsampled COVID Author UMAP & MS Scanpy UMAP (unified cell-type legend)
  cov_u <- read_gz_tsv(file.path(scratch_root, "intermediates", "m2", "covid_umap_viz.tsv.gz"))
  ms_u <- read_gz_tsv(file.path(scratch_root, "intermediates", "m2", "ms_umap_viz.tsv.gz"))
  ms_u <- ms_u[tolower(as.character(ms_u$is_primary_ms)) %in% c("true", "t", "1"), , drop = FALSE]

  set.seed(20261202)
  if (nrow(cov_u) > 4500L) cov_u <- cov_u[sample.int(nrow(cov_u), 4500L), , drop = FALSE]
  if (nrow(ms_u) > 4500L) ms_u <- ms_u[sample.int(nrow(ms_u), 4500L), , drop = FALSE]

  umap_comb <- rbind(
    data.frame(
      cohort = "COVID-19 (Author UMAP)",
      u1 = as.numeric(scale(cov_u$author_umap_1)),
      u2 = as.numeric(scale(cov_u$author_umap_2)),
      ct = factor(format_celltype(cov_u$canonical_cell_type), levels = CELLTYPE_ORDER),
      stringsAsFactors = FALSE
    ),
    data.frame(
      cohort = "MS Primary (Viz-only UMAP)",
      u1 = as.numeric(scale(ms_u$umap_1)),
      u2 = as.numeric(scale(ms_u$umap_2)),
      ct = factor(format_celltype(ms_u$canonical_cell_type), levels = CELLTYPE_ORDER),
      stringsAsFactors = FALSE
    )
  )

  p2c <- ggplot(umap_comb, aes(x = u1, y = u2, color = ct)) +
    geom_point(size = 0.25, alpha = 0.65) +
    facet_wrap(~ cohort, nrow = 1, scales = "free") +
    scale_color_manual(values = PAL_CELLTYPE, name = "Cell Type") +
    guides(color = guide_legend(nrow = 2, override.aes = list(size = 2.0, alpha = 1))) +
    labs(
      title = "Harmonized single-cell landscapes",
      subtitle = "4,500 sampled qualifying PBMCs/cohort (raw counts preserved)",
      x = "UMAP 1", y = "UMAP 2"
    ) +
    theme_umap_pub(base_size = 7.8) +
    theme(
      aspect.ratio = 1,
      legend.position = "bottom",
      legend.text = element_text(size = 6.5),
      legend.title = element_text(size = 7.0),
      plot.subtitle = element_text(size = 6.7)
    )

  # Panel d: Donor-Level 7-Population Relative Composition & CLR annotation
  comp <- read_tsv_strict(file.path(res_dir, "m2_composition_donor.tsv"))
  comp$proportion <- as.numeric(comp$proportion) * 100
  comp$ct_label <- factor(format_celltype(comp$cell_type), levels = CELLTYPE_ORDER)
  comp$cohort_facet <- ifelse(comp$dataset == "COVID19_EMTAB10026", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")
  comp$group <- factor(comp$group, levels = c("CTRL", "COVID", "HI2", "MS2"))

  ann_clr <- data.frame(
    cohort_facet = "COVID-19 (81 vs 23)",
    ct_label = factor("Nonclassical Mono", levels = CELLTYPE_ORDER),
    y = 46,
    lbl = "CLR est = -1.11\nFDR = 0.0018*"
  )

  p2d <- ggplot(comp, aes(x = ct_label, y = proportion, fill = group)) +
    geom_boxplot(width = 0.66, outlier.size = 0.45, outlier.alpha = 0.5, linewidth = 0.3, color = "#1E293B", position = position_dodge(0.74)) +
    facet_wrap(~ cohort_facet, ncol = 1, scales = "free_y") +
    geom_text(data = ann_clr, aes(x = ct_label, y = y, label = lbl), inherit.aes = FALSE,
              size = 2.0, fontface = "bold", color = "#C43E2F", lineheight = 1.05) +
    geom_segment(
      data = data.frame(cohort_facet = "COVID-19 (81 vs 23)", x = 6, xend = 6, y = 34, yend = 13),
      aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
      color = "#C43E2F", linewidth = 0.4, arrow = arrow(length = unit(3.5, "pt"), type = "closed")
    ) +
    scale_fill_manual(values = PAL_DISEASE, name = "Group") +
    labs(
      title = "Relative PBMC composition (CLR tests)",
      subtitle = "Relative proportions (K = 7; not absolute counts)",
      x = NULL, y = "Donor PBMC proportion (%)"
    ) +
    theme_pub(base_size = 7.8) +
    theme(
      axis.text.x = element_text(angle = 28, hjust = 1, size = 6.8),
      legend.position = "bottom",
      legend.text = element_text(size = 6.8),
      plot.subtitle = element_text(size = 6.7)
    )

  # Panel e: Cell-Type Pseudobulk DE Counts
  ct_cov <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_covid.tsv"))
  ct_ms <- read_tsv_strict(file.path(res_dir, "m2_celltype_de_ms_primary.tsv"))
  ct_cov$FDR <- as.numeric(ct_cov$FDR)
  ct_ms$FDR <- as.numeric(ct_ms$FDR)

  sum_ct <- rbind(
    do.call(rbind, lapply(unique(ct_cov$cell_type), function(ct) {
      s <- ct_cov[ct_cov$cell_type == ct, ]
      data.frame(cohort = "COVID-19", ct = ct, n_sig = sum(s$FDR < 0.05, na.rm = TRUE), n_test = nrow(s), stringsAsFactors = FALSE)
    })),
    do.call(rbind, lapply(unique(ct_ms$cell_type), function(ct) {
      s <- ct_ms[ct_ms$cell_type == ct, ]
      data.frame(cohort = "MS Primary", ct = ct, n_sig = sum(s$FDR < 0.05, na.rm = TRUE), n_test = nrow(s), stringsAsFactors = FALSE)
    }))
  )
  sum_ct$ct_label <- factor(format_celltype(sum_ct$ct), levels = rev(CELLTYPE_ORDER[1:6]))
  sum_ct$lbl <- sprintf("%s / %s", scales::comma(sum_ct$n_sig), scales::comma(sum_ct$n_test))

  p2e <- ggplot(sum_ct, aes(x = n_sig, y = ct_label, fill = cohort)) +
    geom_col(position = position_dodge(0.72), width = 0.65, color = "#1E293B", linewidth = 0.25) +
    geom_text(aes(label = lbl), position = position_dodge(0.72), hjust = -0.06, size = 2.0, color = "#1E293B") +
    scale_fill_manual(values = c("COVID-19" = "#C43E2F", "MS Primary" = "#6B4C9A"), name = NULL) +
    scale_x_continuous(limits = c(0, 5600), breaks = seq(0, 4500, 1500)) +
    labs(
      title = "Cell-type pseudobulk DE genes",
      subtitle = "FDR < 0.05 / tested (>=30 cells, >=5 donors/grp)",
      x = "Significant genes (n)", y = NULL
    ) +
    theme_pub(base_size = 7.8) +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.8), plot.subtitle = element_text(size = 6.7))

  top_row <- p2a + p2b + p2c + plot_layout(widths = c(1.0, 0.95, 1.45))
  bot_row <- p2d + p2e + plot_layout(widths = c(1.35, 1.0))
  fig2 <- (top_row / bot_row) +
    plot_layout(heights = c(1.05, 1.05)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 11, face = "bold", color = "#0F172A"))

  save_pub_figure(fig2, file.path(fig_main_dir, "fig2_global_celltype_responses"), width = 9.4, height = 6.4)
}

# ==============================================================================
# MAIN FIGURE 3: Cross-Disease Pathway Programs, CAMERA & Cohort Sensitivities
# ==============================================================================
build_fig3 <- function() {
  message("[fig3] Building Pathway Programs, Correlation-Aware CAMERA, and Sensitivity Verification...")

  m4_pw <- read_tsv_strict(file.path(res_dir, "m4_cross_disease_pathways.tsv"))
  m4_pw$NES_covid <- as.numeric(m4_pw$NES_covid)
  m4_pw$NES_ms <- as.numeric(m4_pw$NES_ms)
  m4_pw$cat_disp <- factor(
    format_4way_label(m4_pw$category),
    levels = c("Shared (same dir.)", "Opposite-dir. sig.", "Sig. in one cohort only", "Unresolved (NS in both)")
  )
  m4_pw$pw_clean <- clean_pathway_label(m4_pw$pathway_id)

  short_pw_map <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE" = "IFN-alpha",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE" = "IFN-gamma",
    "HALLMARK_INFLAMMATORY_RESPONSE" = "Inflammatory",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB" = "TNF / NF-kB",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING" = "IL-6 / JAK / STAT3",
    "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION" = "Ag cross-pres.",
    "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION" = "MHC-II pres.",
    "HALLMARK_E2F_TARGETS" = "E2F targets",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION" = "OXPHOS",
    "HALLMARK_SPERMATOGENESIS" = "Spermatogenesis*",
    "REACTOME_NEUTROPHIL_DEGRANULATION" = "Neutrophil degr."
  )
  m4_pw$pw_short <- ifelse(m4_pw$pathway_id %in% names(short_pw_map), unname(short_pw_map[m4_pw$pathway_id]), clean_pathway_label(m4_pw$pathway_id))

  lbl_set <- c(
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_SPERMATOGENESIS",
    "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "REACTOME_NEUTROPHIL_DEGRANULATION"
  )
  pw_lbl <- m4_pw[m4_pw$pathway_id %in% lbl_set, ]
  pw_lbl$nudge_x <- ifelse(pw_lbl$pathway_id == "HALLMARK_INTERFERON_GAMMA_RESPONSE", 0.55,
                    ifelse(pw_lbl$pathway_id == "HALLMARK_INTERFERON_ALPHA_RESPONSE", 0.35, 0))
  pw_lbl$nudge_y <- ifelse(pw_lbl$pathway_id == "HALLMARK_INTERFERON_GAMMA_RESPONSE", 0.65,
                    ifelse(pw_lbl$pathway_id == "HALLMARK_INTERFERON_ALPHA_RESPONSE", 0.35, 0))

  # Panel a: 4-way Pathway Quadrant
  p3a <- ggplot(m4_pw, aes(x = NES_covid, y = NES_ms, color = cat_disp)) +
    geom_hline(yintercept = 0, color = "#94A3B8", linewidth = 0.35) +
    geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.35) +
    geom_point(size = 1.8, alpha = 0.85) +
    geom_text_repel(
      data = pw_lbl, aes(label = pw_short),
      size = 2.0, color = "#0F172A", max.overlaps = 20,
      nudge_x = pw_lbl$nudge_x, nudge_y = pw_lbl$nudge_y,
      box.padding = 0.50, point.padding = 0.30, force = 6.5, max.iter = 20000,
      min.segment.length = 0, segment.color = "#64748B", segment.size = 0.25, seed = 202
    ) +
    scale_color_manual(values = PAL_4WAY, name = NULL) +
    scale_x_continuous(limits = c(-2.2, 4.05)) +
    scale_y_continuous(limits = c(-2.7, 2.1)) +
    guides(color = guide_legend(nrow = 2)) +
    labs(
      title = "Common-universe pathways (n = 70)",
      subtitle = "12,005 shared genes | *curated MSigDB set",
      x = "COVID-19 fgsea NES (81 vs 23)", y = "MS Primary fgsea NES (11 vs 11)"
    ) +
    theme_pub(base_size = 7.6) +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.3), plot.subtitle = element_text(size = 6.4))

  # Panel b: Correlation-aware CAMERA vs fgsea across prioritized pathways
  cam_prio <- read_tsv_strict(file.path(res_dir, "m6_camera_prioritized_summary.tsv"))
  for (col in c("fgsea_NES", "fgsea_padj", "camera_emp_cor", "camera_emp_pval", "camera_emp_fdr", "camera_01_pval", "camera_01_fdr")) {
    cam_prio[[col]] <- as.numeric(cam_prio[[col]])
  }
  cam_prio$pw_clean <- ifelse(cam_prio$pathway_id %in% names(short_pw_map), unname(short_pw_map[cam_prio$pathway_id]), clean_pathway_label(cam_prio$pathway_id))
  cam_prio$pw_clean <- factor(cam_prio$pw_clean, levels = rev(unique(cam_prio$pw_clean)))
  cam_prio$cohort <- ifelse(cam_prio$dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary")

  make_m_df <- function(df, method_lbl, fdr_col, dir_vec) {
    val <- pmin(10, -log10(pmax(df[[fdr_col]], 1e-30))) * ifelse(dir_vec > 0, 1, -1)
    data.frame(
      cohort = df$cohort,
      pw_clean = df$pw_clean,
      method = method_lbl,
      signed_mlog10_fdr = val,
      sig_star = ifelse(df[[fdr_col]] < 0.05, "*", ""),
      emp_cor = df$camera_emp_cor,
      stringsAsFactors = FALSE
    )
  }
  dir_fg <- ifelse(cam_prio$fgsea_NES >= 0, 1, -1)
  dir_cam <- ifelse(cam_prio$camera_emp_direction == "Up", 1, -1)
  cam_long <- rbind(
    make_m_df(cam_prio, "fgsea", "fgsea_padj", dir_fg),
    make_m_df(cam_prio, "CAM\n(0.01)", "camera_01_fdr", dir_cam),
    make_m_df(cam_prio, "CAM\n(emp.)", "camera_emp_fdr", dir_cam)
  )
  cam_long$method <- factor(cam_long$method, levels = c("fgsea", "CAM\n(0.01)", "CAM\n(emp.)"))
  cam_long$tile_txt <- ifelse(
    cam_long$method == "CAM\n(emp.)",
    sprintf("r=%.2f", cam_long$emp_cor),
    ifelse(cam_long$sig_star == "*", "*", "")
  )

  p3b <- ggplot(cam_long, aes(x = method, y = pw_clean, fill = signed_mlog10_fdr)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = tile_txt), size = 2.0, color = "#0F172A", fontface = "bold") +
    facet_wrap(~ cohort, nrow = 1) +
    scale_fill_gradient2(
      low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0,
      limits = c(-10, 10), name = "Signed -log10(FDR)\n[capped +/-10]"
    ) +
    labs(
      title = "Correlation-aware check (CAMERA)",
      subtitle = "*FDR < 0.05; emp. tiles show residual r (0/70 FDR < 0.05)",
      x = NULL, y = NULL
    ) +
    theme_pub(base_size = 7.6) +
    theme(
      axis.text.x = element_text(size = 6.5, lineheight = 0.95),
      axis.text.y = element_text(size = 6.8),
      legend.position = "bottom",
      legend.key.width = unit(18, "pt"),
      legend.key.height = unit(6, "pt"),
      legend.title = element_text(size = 6.6),
      plot.subtitle = element_text(size = 6.4)
    )

  # Panel c: Targeted Cohort Sensitivity Summary (S1-S6)
  m4_s <- read_tsv_strict(file.path(res_dir, "m4_sensitivity_summary.tsv"))
  m6_s <- read_tsv_strict(file.path(res_dir, "m6_additional_sensitivity_summary.tsv"))

  sens_all <- rbind(
    data.frame(
      cohort = ifelse(m4_s$dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary"),
      comp = m4_s$comparison,
      rho = as.numeric(m4_s$logFC_spearman_vs_primary),
      n_sig = as.integer(m4_s$n_sig_fdr05),
      stringsAsFactors = FALSE
    ),
    data.frame(
      cohort = ifelse(m6_s$dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary"),
      comp = m6_s$comparison,
      rho = as.numeric(m6_s$logFC_spearman_vs_primary),
      n_sig = as.integer(m6_s$n_sig_fdr05),
      stringsAsFactors = FALSE
    )
  )
  comp_labels <- c(
    "covid_excl_sanger" = "Excl. Sanger",
    "covid_severity_mild_moderate_vs_ctrl" = "Mild/Mod vs CTRL",
    "covid_unadjusted_vs_primary_adjusted" = "Unadjusted (COVID)",
    "covid_severity_severe_critical_vs_ctrl" = "Sev/Crit vs CTRL",
    "covid_female_only" = "Female-only",
    "covid_severity_severe_critical_vs_mild_moderate" = "Sev/Crit vs Mild/Mod",
    "ms_primary_unadjusted_vs_adjusted" = "Unadjusted (MS2)",
    "ms_primary_matched_stratum" = "Matched pair",
    "ms_primary_matched_stratum_age" = "Matched pair + age",
    "ms_combined_ms1_ms2_vs_hi1_hi2" = "MS1(tx) + MS2"
  )
  sens_all$lbl_y <- factor(unname(comp_labels[sens_all$comp]), levels = rev(unname(comp_labels)))
  sens_all$bar_txt <- sprintf("%.3f (%s DE)", sens_all$rho, scales::comma(sens_all$n_sig))

  p3c <- ggplot(sens_all, aes(x = rho, y = lbl_y, fill = cohort)) +
    geom_col(width = 0.68, color = "#1E293B", linewidth = 0.25) +
    geom_text(aes(label = bar_txt), hjust = -0.05, size = 1.9, color = "#0F172A") +
    scale_fill_manual(values = c("COVID-19" = "#C43E2F", "MS Primary" = "#6B4C9A"), name = NULL) +
    scale_x_continuous(limits = c(0, 1.48), breaks = seq(0, 1, 0.25)) +
    labs(
      title = "Cohort & model sensitivities",
      subtitle = "Whole-PBMC logFC Spearman rho vs primary",
      x = "Spearman rho", y = NULL
    ) +
    theme_pub(base_size = 7.4) +
    theme(
      axis.text.y = element_text(size = 6.5),
      legend.position = "bottom",
      legend.text = element_text(size = 6.5),
      plot.subtitle = element_text(size = 6.3)
    )

  left_col <- (patchwork::free(p3a, side = "l") / p3c) + plot_layout(heights = c(1.08, 1.0))
  fig3 <- (left_col | p3b) +
    plot_layout(widths = c(1.12, 1.05)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 11, face = "bold", color = "#0F172A"))

  save_pub_figure(fig3, file.path(fig_main_dir, "fig3_pathways_sensitivity"), width = 9.4, height = 6.2)
}

# ==============================================================================
# MAIN FIGURE 4: Cross-Cohort Reference Mapping and Cell-Type Replicability
# ==============================================================================
build_fig4 <- function() {
  message("[fig4] Building Bidirectional Reference Mapping and MetaNeighbor Replicability...")

  # Panel a: Bidirectional Reference-Projected UMAPs
  ref_c2m <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "covid_ref_to_ms_ref_umap.tsv.gz"))
  qry_c2m <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "covid_ref_to_ms_query_projected.tsv.gz"))
  ref_m2c <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "ms_ref_to_covid_ref_umap.tsv.gz"))
  qry_m2c <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "ms_ref_to_covid_query_projected.tsv.gz"))

  set.seed(20261202)
  sample_df <- function(d, n = 3500L) if (nrow(d) > n) d[sample.int(nrow(d), n), , drop = FALSE] else d
  ref_c2m_s <- sample_df(ref_c2m, 3000L)
  qry_c2m_s <- sample_df(qry_c2m[qry_c2m$group %in% c("MS2", "HI2"), , drop = FALSE], 3500L)
  ref_m2c_s <- sample_df(ref_m2c, 3000L)
  qry_m2c_s <- sample_df(qry_m2c, 3500L)

  pred_levels <- c(CELLTYPE_ORDER[1:6], "Rejected (<0.50)")
  ref_bg <- rbind(
    data.frame(dir = "COVID Ref -> MS2/HI2", u1 = ref_c2m_s$umap_1, u2 = ref_c2m_s$umap_2),
    data.frame(dir = "MS HI2 Ref -> COVID", u1 = ref_m2c_s$umap_1, u2 = ref_m2c_s$umap_2)
  )
  qry_fg <- rbind(
    data.frame(
      dir = "COVID Ref -> MS2/HI2",
      u1 = qry_c2m_s$ref_umap_1, u2 = qry_c2m_s$ref_umap_2,
      pred = factor(format_celltype(ifelse(qry_c2m_s$prediction_score_max >= 0.50, qry_c2m_s$predicted_raw, "rejected_unassigned")), levels = pred_levels)
    ),
    data.frame(
      dir = "MS HI2 Ref -> COVID",
      u1 = qry_m2c_s$ref_umap_1, u2 = qry_m2c_s$ref_umap_2,
      pred = factor(format_celltype(ifelse(qry_m2c_s$prediction_score_max >= 0.50, qry_m2c_s$predicted_raw, "rejected_unassigned")), levels = pred_levels)
    )
  )

  p4a <- ggplot() +
    geom_point(data = ref_bg, aes(x = u1, y = u2), color = "#E2E8F0", size = 0.25, alpha = 0.55) +
    geom_point(data = qry_fg, aes(x = u1, y = u2, color = pred), size = 0.30, alpha = 0.70) +
    facet_wrap(~ dir, nrow = 1, scales = "free") +
    scale_color_manual(values = PAL_CELLTYPE, name = "Transferred Label") +
    guides(color = guide_legend(nrow = 2, override.aes = list(size = 2.0, alpha = 1))) +
    labs(
      title = "Bidirectional Seurat v5 reference projection",
      subtitle = "Grey = fixed reference; query labels withheld",
      x = "Ref UMAP 1", y = "Ref UMAP 2"
    ) +
    theme_umap_pub(base_size = 7.6) +
    theme(
      aspect.ratio = 1,
      legend.position = "bottom",
      legend.box.margin = margin(t = -4),
      legend.margin = margin(t = 0),
      legend.text = element_text(size = 6.5),
      legend.title = element_text(size = 6.8),
      plot.subtitle = element_text(size = 6.5)
    )

  # Panel b: Row-normalized confusion heatmaps (all_qualifying incl. Other_PBMC & Rejected!)
  # Compute exact primary MS2_vs_HI2 confusion from qry_c2m + full COVID_vs_CTRL from qry_m2c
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
  conf_df <- rbind(
    build_conf_df(qry_c2m[qry_c2m$group %in% c("MS2", "HI2"), , drop = FALSE], "COVID -> MS2/HI2 (93.5% / 91.4%)"),
    build_conf_df(qry_m2c, "MS HI2 -> COVID (94.7% / 86.1%)")
  )
  conf_df$true_ct <- factor(conf_df$true_ct, levels = rev(CELLTYPE_ORDER))
  conf_df$pred_ct <- factor(conf_df$pred_ct, levels = pred_levels)
  conf_df$txt <- ifelse(conf_df$prop >= 0.015, sprintf("%.2f", conf_df$prop), "")
  conf_df$txt_col <- ifelse(conf_df$prop >= 0.55, "white", "#0F172A")

  p4b <- ggplot(conf_df, aes(x = pred_ct, y = true_ct, fill = prop)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(aes(label = txt, color = txt_col), size = 1.95, fontface = "bold") +
    scale_color_identity() +
    facet_wrap(~ dir, nrow = 1) +
    scale_fill_gradient(low = "#F8FAFC", high = "#1E40AF", limits = c(0, 1), name = "Row prop.") +
    labs(
      title = "Label-transfer agreement (score >= 0.50)",
      subtitle = "Matched 6-pop / all-qualifying %; Other PBMC absorbed",
      x = "Transferred label", y = "Withheld author label"
    ) +
    theme_pub(base_size = 7.4) +
    theme(
      axis.text.x = element_text(angle = 32, hjust = 1, size = 6.3),
      axis.text.y = element_text(size = 6.4),
      legend.position = "right",
      legend.key.width = unit(6, "pt"),
      legend.key.height = unit(22, "pt"),
      plot.subtitle = element_text(size = 6.3)
    )

  # Panel c: Matched 6-pop vs All-Qualifying Performance with Donor Bootstrap 95% CIs
  met <- read_tsv_strict(file.path(res_dir, "m3b_mapping_metrics.tsv"))
  unc <- read_tsv_strict(file.path(res_dir, "m6_m3b_donor_uncertainty.tsv"))
  met$rejection_threshold <- as.numeric(met$rejection_threshold)
  unc$rejection_threshold <- as.numeric(unc$rejection_threshold)

  # Select primary MS2_vs_HI2 and COVID_vs_CTRL at threshold 0.50
  m_sub <- met[
    met$rejection_threshold == 0.5 &
      met$query_subset %in% c("matched_6pop", "all_qualifying") &
      ((met$direction == "covid_ref_to_ms" & met$cohort_subset == "MS2_vs_HI2") |
       (met$direction == "ms_ref_to_covid" & met$cohort_subset == "COVID_vs_CTRL")),
    , drop = FALSE
  ]
  u_sub <- unc[
    unc$rejection_threshold == 0.5 &
      unc$metric %in% c("agreement_accepted", "coverage_rate") &
      ((unc$direction == "covid_ref_to_ms" & unc$cohort_subset == "MS2_vs_HI2") |
       (unc$direction == "ms_ref_to_covid" & unc$cohort_subset == "COVID_vs_CTRL")),
    , drop = FALSE
  ]

  perf_rows <- list()
  for (i in seq_len(nrow(m_sub))) {
    r <- m_sub[i, ]
    d_lbl <- ifelse(r$direction == "covid_ref_to_ms", "COVID Ref -> MS2/HI2", "MS HI2 Ref -> COVID")
    q_lbl <- ifelse(r$query_subset == "matched_6pop", "Matched 6-pop", "All qualifying")
    for (mk in c("overall_agreement_accepted", "coverage_rate", "balanced_accuracy", "macro_f1")) {
      m_nice <- c(
        overall_agreement_accepted = "Acc. agr.",
        coverage_rate = "Coverage",
        balanced_accuracy = "Bal. acc.",
        macro_f1 = "Macro-F1"
      )[mk]
      u_key <- if (mk == "overall_agreement_accepted") "agreement_accepted" else mk
      u_hit <- u_sub[u_sub$direction == r$direction & u_sub$query_subset == r$query_subset & u_sub$metric == u_key, ]
      perf_rows[[length(perf_rows) + 1L]] <- data.frame(
        dir = d_lbl,
        subset = q_lbl,
        metric = m_nice,
        val = as.numeric(r[[mk]]) * 100,
        ci_lo = if (nrow(u_hit) == 1L) as.numeric(u_hit$boot_ci_low_95[1]) * 100 else NA_real_,
        ci_hi = if (nrow(u_hit) == 1L) as.numeric(u_hit$boot_ci_high_95[1]) * 100 else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  perf_df <- do.call(rbind, perf_rows)
  perf_df$metric <- factor(perf_df$metric, levels = c("Acc. agr.", "Coverage", "Bal. acc.", "Macro-F1"))
  perf_df$subset <- factor(perf_df$subset, levels = c("Matched 6-pop", "All qualifying"))
  perf_df$lbl_y <- pmax(perf_df$val, ifelse(is.na(perf_df$ci_hi), perf_df$val, perf_df$ci_hi)) + 0.9

  p4c <- ggplot(perf_df, aes(x = metric, y = val, fill = subset)) +
    geom_col(position = position_dodge(0.84), width = 0.38, color = "#1E293B", linewidth = 0.25) +
    geom_errorbar(
      aes(ymin = ci_lo, ymax = ci_hi),
      position = position_dodge(0.84), width = 0.20, linewidth = 0.4, color = "#0F172A", na.rm = TRUE
    ) +
    geom_text(
      aes(y = lbl_y, label = sprintf("%.1f", val)),
      position = position_dodge(0.84),
      angle = 90, hjust = 0, vjust = 0.5, size = 1.9, color = "#0F172A"
    ) +
    facet_wrap(~ dir, nrow = 1) +
    scale_fill_manual(values = c("Matched 6-pop" = "#2B5B84", "All qualifying" = "#D18A27"), name = NULL) +
    scale_y_continuous(limits = c(78, 109.5), oob = scales::squish, breaks = seq(80, 100, 5)) +
    labs(
      title = "Matched 6-pop vs all-qualifying",
      subtitle = "Bars = pooled; error bars = donor 95% CI",
      x = NULL, y = "Score (%)"
    ) +
    theme_pub(base_size = 7.4) +
    theme(axis.text.x = element_text(angle = 28, hjust = 1, size = 6.4), legend.position = "bottom", legend.text = element_text(size = 6.6), plot.subtitle = element_text(size = 6.2))

  # Panel d: MetaNeighbor Cross-Cohort AUROC Matrix
  mn <- read_tsv_strict(file.path(res_dir, "m3d_metaneighbor_auroc.tsv"))
  mn$auroc <- as.numeric(mn$auroc)
  mn$cov_ct <- factor(format_celltype(sub("^COVID19_EMTAB10026\\|", "", mn$ref_dataset_cell_type)), levels = rev(CELLTYPE_ORDER[1:6]))
  mn$ms_ct <- factor(format_celltype(sub("^MS_GSE144744\\|", "", mn$query_dataset_cell_type)), levels = CELLTYPE_ORDER[1:6])
  mn$txt_col <- ifelse(mn$auroc >= 0.72 | mn$auroc <= 0.25, "white", "#0F172A")

  p4d <- ggplot(mn, aes(x = ms_ct, y = cov_ct, fill = auroc)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", auroc), color = txt_col), size = 2.1, fontface = "bold") +
    scale_color_identity() +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#B91C1C", midpoint = 0.5, limits = c(0, 1), name = "AUROC") +
    labs(
      title = "MetaNeighbor replicability",
      subtitle = "2,838 recurrent HVGs | diag 0.91-1.00",
      x = "MS HI2 cell type", y = "COVID CTRL cell type"
    ) +
    theme_pub(base_size = 7.5) +
    theme(
      axis.text.x = element_text(angle = 32, hjust = 1, size = 6.4),
      axis.text.y = element_text(size = 6.4),
      legend.position = "right",
      legend.key.width = unit(6, "pt"),
      legend.key.height = unit(22, "pt"),
      plot.subtitle = element_text(size = 6.4)
    )

  top_row <- p4a + p4d + plot_layout(widths = c(1.55, 1.0))
  bot_row <- p4b + p4c + plot_layout(widths = c(1.42, 1.0))
  fig4 <- (top_row / bot_row) +
    plot_layout(heights = c(1.0, 1.08)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 11, face = "bold", color = "#0F172A"))

  save_pub_figure(fig4, file.path(fig_main_dir, "fig4_reference_mapping_replicability"), width = 9.4, height = 6.4)
}

# ==============================================================================
# MAIN FIGURE 5: Cellular Immune Signature Heterogeneity & Donor-Level Inference
# ==============================================================================
build_fig5 <- function() {
  message("[fig5] Building Cellular Immune Signature Heterogeneity and Donor-Level Inference...")

  # Panel a: UCell Type I IFN Feature UMAPs (COVID vs Primary MS)
  cov_uc <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3c", "covid_umap_ucell.tsv.gz"))
  ms_uc <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3c", "ms_umap_ucell.tsv.gz"))
  ms_uc <- ms_uc[tolower(as.character(ms_uc$is_primary_ms)) %in% c("true", "t", "1"), , drop = FALSE]

  set.seed(20261202)
  if (nrow(cov_uc) > 4500L) cov_uc <- cov_uc[sample.int(nrow(cov_uc), 4500L), , drop = FALSE]
  if (nrow(ms_uc) > 4500L) ms_uc <- ms_uc[sample.int(nrow(ms_uc), 4500L), , drop = FALSE]

  uc_feat <- rbind(
    data.frame(cohort = "COVID-19", u1 = as.numeric(scale(cov_uc$author_umap_1)), u2 = as.numeric(scale(cov_uc$author_umap_2)), score = as.numeric(cov_uc$Type_I_IFN)),
    data.frame(cohort = "MS Primary", u1 = as.numeric(scale(ms_uc$umap_1)), u2 = as.numeric(scale(ms_uc$umap_2)), score = as.numeric(ms_uc$Type_I_IFN))
  )
  uc_feat <- uc_feat[order(uc_feat$score), ]

  p5a <- ggplot(uc_feat, aes(x = u1, y = u2, color = score)) +
    geom_point(size = 0.28, alpha = 0.78) +
    facet_wrap(~ cohort, nrow = 1, scales = "free") +
    scale_color_gradientn(colors = c("#F1F5F9", "#FDE68A", "#EA580C", "#7F1D1D"), limits = c(0, 0.40), oob = scales::squish, name = "Type I IFN UCell") +
    labs(
      title = "Single-cell Type I IFN heterogeneity",
      subtitle = "UCell maxRank = 1,500 on shared HGNC genes",
      x = "UMAP 1", y = "UMAP 2"
    ) +
    theme_umap_pub(base_size = 7.6) +
    theme(aspect.ratio = 1, legend.position = "bottom", legend.box.margin = margin(t = -4), legend.margin = margin(t = 0), legend.key.width = unit(22, "pt"), legend.key.height = unit(6, "pt"), legend.title = element_text(margin = margin(r = 12)), plot.subtitle = element_text(size = 6.5))

  # Panel b: Donor-level UCell Diff Heatmap across (All_PBMC + 6 cell types) x 6 signatures
  ut <- read_tsv_strict(file.path(res_dir, "m3c_ucell_donor_tests.tsv"))
  for (col in c("diff_median", "wilcox_p", "wilcox_fdr")) ut[[col]] <- as.numeric(ut[[col]])
  ut$cohort <- ifelse(ut$dataset == "COVID19_EMTAB10026", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")
  ut$ct_lbl <- factor(format_celltype(ut$cell_type), levels = rev(c("All PBMC", CELLTYPE_ORDER[1:6])))
  ut$sig_lbl <- factor(format_signature(ut$signature_name), levels = format_signature(c("Type_I_IFN", "Type_II_IFN", "Inflammatory", "Antigen_Presentation", "Cytotoxicity", "Immune_Regulatory")))
  ut$mark <- ifelse(
    ut$signature_name == "Immune_Regulatory", "0-med",
    ifelse(!is.na(ut$wilcox_fdr) & ut$wilcox_fdr < 0.05, "*",
      ifelse(!is.na(ut$wilcox_p) & ut$wilcox_p < 0.05, "nom", ""))
  )

  p5b <- ggplot(ut, aes(x = sig_lbl, y = ct_lbl, fill = diff_median)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(aes(label = mark), size = 1.85, color = "#0F172A", fontface = "bold") +
    facet_wrap(~ cohort, nrow = 1) +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-0.07, 0.07), oob = scales::squish, name = "Median diff\n(Case - Ctrl)") +
    labs(
      title = "Donor-level UCell shifts",
      subtitle = "*FDR < 0.05; nom = p < 0.05; 0-med = zero median",
      x = NULL, y = NULL
    ) +
    theme_pub(base_size = 7.4) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1, size = 6.3),
      axis.text.y = element_text(size = 6.4),
      legend.position = "right",
      legend.key.width = unit(6, "pt"),
      legend.key.height = unit(20, "pt"),
      plot.subtitle = element_text(size = 6.2)
    )

  # Panel c: Covariate-Adjusted Donor-Level Linear Models (95% CIs) for Prioritized Signatures
  adj <- read_tsv_strict(file.path(res_dir, "m6_signature_adjusted_models.tsv"))
  for (col in c("lm_est", "ci_low_95", "ci_high_95", "lm_fdr", "unadj_wilcox_fdr")) adj[[col]] <- as.numeric(adj[[col]])

  adj_sel <- adj[
    adj$model_type == "primary_adjusted" &
      ((adj$assay == "singscore" & adj$signature_name %in% c("IFN_alpha", "IFN_gamma", "Inflammatory", "TNF_NFkB", "IL6_JAK_STAT3", "Antigen_Presentation")) |
       (adj$assay == "UCell" & adj$score_summary == "median_ucell" & adj$cell_type %in% c("All_PBMC", "Classical_Mono", "Nonclassical_Mono", "NK") &
        adj$signature_name %in% c("Type_I_IFN", "Type_II_IFN"))),
    , drop = FALSE
  ]
  adj_sel$cohort <- ifelse(adj_sel$dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary")
  ct_short <- c(
    "All_PBMC" = "PBMC", "Classical_Mono" = "Cl. Mono",
    "Nonclassical_Mono" = "Noncl. Mono", "NK" = "NK"
  )
  sig_short <- c(
    "IFN_alpha" = "IFN-alpha", "IFN_gamma" = "IFN-gamma",
    "Inflammatory" = "Inflam.", "TNF_NFkB" = "TNF/NF-kB",
    "IL6_JAK_STAT3" = "IL-6/STAT3", "Antigen_Presentation" = "Ag pres.",
    "Type_I_IFN" = "IFN-I", "Type_II_IFN" = "IFN-II"
  )
  adj_sel$axis_lbl <- ifelse(
    adj_sel$assay == "singscore",
    paste0("PBMC ", unname(sig_short[adj_sel$signature_name]), " (sing.)"),
    paste0(unname(ct_short[adj_sel$cell_type]), " ", unname(sig_short[adj_sel$signature_name]), " (UCell)")
  )
  ord_ax <- unique(adj_sel$axis_lbl)
  adj_sel$axis_lbl <- factor(adj_sel$axis_lbl, levels = rev(ord_ax))
  adj_sel$sig_flag <- ifelse(!is.na(adj_sel$lm_fdr) & adj_sel$lm_fdr < 0.05, "Adj. FDR < 0.05", "Adj. FDR >= 0.05")

  p5c <- ggplot(adj_sel, aes(x = lm_est, y = axis_lbl, color = cohort, shape = sig_flag)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.35) +
    geom_errorbarh(aes(xmin = ci_low_95, xmax = ci_high_95), height = 0.25, linewidth = 0.45, position = position_dodge(0.55)) +
    geom_point(size = 1.9, position = position_dodge(0.55)) +
    scale_color_manual(values = c("COVID-19" = "#C43E2F", "MS Primary" = "#6B4C9A"), name = NULL) +
    scale_shape_manual(values = c("Adj. FDR < 0.05" = 16, "Adj. FDR >= 0.05" = 1), name = NULL) +
    labs(
      title = "Covariate-adjusted signature models",
      subtitle = "Donor OLS +/- 95% CI (primary designs)",
      x = "Adjusted case - control diff", y = NULL
    ) +
    theme_pub(base_size = 7.4) +
    theme(axis.text.y = element_text(size = 6.3), legend.position = "bottom", legend.text = element_text(size = 6.4), plot.subtitle = element_text(size = 6.3))

  # Panel d: Multi-level Concordance (UCell vs Pseudobulk fgsea NES)
  u_pb <- read_tsv_strict(file.path(res_dir, "m3c_ucell_vs_pseudobulk.tsv"))
  u_pb$ucell_diff_median <- suppressWarnings(as.numeric(u_pb$ucell_diff_median))
  u_pb$pseudobulk_nes <- suppressWarnings(as.numeric(u_pb$pseudobulk_nes))
  u_pb <- u_pb[is.finite(u_pb$pseudobulk_nes) & is.finite(u_pb$ucell_diff_median), , drop = FALSE]
  u_pb$cohort <- ifelse(u_pb$dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary")
  u_pb$sig_lbl <- format_signature(u_pb$signature_name)
  u_pb$lvl <- ifelse(u_pb$cell_type_or_bulk == "All_PBMC", "All PBMC", "Cell Type")
  ct_s2 <- c("All_PBMC" = "PBMC", "Classical_Mono" = "Cl. Mono", "Nonclassical_Mono" = "Noncl. Mono",
             "CD4_T" = "CD4 T", "CD8_T" = "CD8 T", "B" = "B", "NK" = "NK")
  u_pb$pt_lbl <- paste0(unname(ct_s2[u_pb$cell_type_or_bulk]), ": ", unname(sig_short[u_pb$signature_name]))
  lbl_upb <- u_pb[
    (u_pb$cohort == "COVID-19" & (
      (u_pb$cell_type_or_bulk == "Classical_Mono" & u_pb$signature_name == "Type_I_IFN") |
      (u_pb$cell_type_or_bulk == "Nonclassical_Mono" & u_pb$signature_name %in% c("Type_I_IFN", "Type_II_IFN", "Inflammatory")) |
      (u_pb$cell_type_or_bulk == "All_PBMC" & u_pb$signature_name == "Type_I_IFN")
    )) |
    (u_pb$cohort == "MS Primary" & (
      (u_pb$cell_type_or_bulk == "Classical_Mono" & u_pb$signature_name %in% c("Antigen_Presentation", "Inflammatory")) |
      (u_pb$cell_type_or_bulk == "All_PBMC" & u_pb$signature_name %in% c("Type_I_IFN", "Type_II_IFN"))
    )),
    , drop = FALSE
  ]

  lbl_upb$nx <- ifelse(lbl_upb$cohort == "COVID-19" & lbl_upb$cell_type_or_bulk == "All_PBMC", -0.85,
                ifelse(lbl_upb$cohort == "COVID-19" & lbl_upb$signature_name == "Inflammatory", -0.75,
                ifelse(lbl_upb$cohort == "MS Primary" & lbl_upb$signature_name == "Type_II_IFN", 0.55,
                ifelse(lbl_upb$cohort == "MS Primary" & lbl_upb$signature_name == "Type_I_IFN", 0.45, 0))))
  lbl_upb$ny <- ifelse(lbl_upb$cohort == "COVID-19" & lbl_upb$cell_type_or_bulk == "All_PBMC", 0.008,
                ifelse(lbl_upb$cohort == "COVID-19" & lbl_upb$signature_name == "Inflammatory", 0.015,
                ifelse(lbl_upb$cohort == "MS Primary" & lbl_upb$signature_name == "Type_II_IFN", 0.003,
                ifelse(lbl_upb$cohort == "MS Primary" & lbl_upb$signature_name == "Type_I_IFN", -0.006, 0))))

  p5d <- ggplot(u_pb, aes(x = pseudobulk_nes, y = ucell_diff_median, color = sig_lbl, shape = lvl)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.3) +
    geom_point(size = 1.9, alpha = 0.85) +
    geom_text_repel(
      data = lbl_upb, aes(label = pt_lbl),
      nudge_x = lbl_upb$nx, nudge_y = lbl_upb$ny,
      size = 1.85, color = "#0F172A", box.padding = 0.50, point.padding = 0.32,
      force = 8.5, max.iter = 20000, min.segment.length = 0, max.overlaps = 15,
      segment.color = "#64748B", segment.size = 0.25, seed = 88
    ) +
    scale_x_continuous(expand = expansion(mult = 0.14)) +
    scale_y_continuous(expand = expansion(mult = 0.14)) +
    facet_wrap(~ cohort, nrow = 1, scales = "free") +
    scale_color_manual(values = c("Type I IFN" = "#6B4C9A", "Type II IFN" = "#B83280", "Inflammatory" = "#DD6B20", "Ag presentation" = "#1B7F6E"), name = "Axis") +
    scale_shape_manual(values = c("All PBMC" = 17, "Cell Type" = 16), name = "Level") +
    guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
    labs(
      title = "Donor UCell vs pseudobulk fgsea NES",
      subtitle = "Multi-level concordance across All PBMC & 6 lineages",
      x = "Pseudobulk fgsea NES", y = "Donor UCell diff (Case - Ctrl)"
    ) +
    theme_pub(base_size = 7.4) +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.3), legend.title = element_text(size = 6.6), plot.subtitle = element_text(size = 6.3))

  top_row <- p5a + p5b + plot_layout(widths = c(1.15, 1.35))
  bot_row <- p5c + p5d + plot_layout(widths = c(1.12, 1.38))
  fig5 <- (top_row / bot_row) +
    plot_layout(heights = c(1.0, 1.08)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 11, face = "bold", color = "#0F172A"))

  save_pub_figure(fig5, file.path(fig_main_dir, "fig5_cellular_signature_heterogeneity"), width = 9.4, height = 6.4)
}

# ==============================================================================
# SUPPLEMENTARY FIGURES (Hierarchical under figures/supplementary/<topic>/)
# ==============================================================================
build_supplementary_figures <- function() {
  message("[supp] Building hierarchical supplementary figures...")

  # 1. qc/supp_qc_pseudobulk_conservation
  cons <- read_tsv_strict(file.path(res_dir, "m1_pseudobulk_conservation.tsv"))
  cons$raw_cell_umi_sum <- as.numeric(cons$raw_cell_umi_sum)
  cons$pseudobulk_umi_sum <- as.numeric(cons$pseudobulk_umi_sum)
  cons$n_cells <- as.integer(cons$n_cells)
  cons$cohort <- ifelse(cons$dataset == "COVID19_EMTAB10026", "COVID-19 (n = 104)", "MS Primary (n = 22)")

  p_cons_a <- ggplot(cons, aes(x = raw_cell_umi_sum / 1e6, y = pseudobulk_umi_sum / 1e6, color = cohort)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.4) +
    geom_point(size = 1.8, alpha = 0.8) +
    scale_color_manual(values = c("COVID-19 (n = 104)" = "#C43E2F", "MS Primary (n = 22)" = "#6B4C9A"), name = NULL) +
    labs(title = "Exact pseudobulk UMI sum conservation", subtitle = "All 126 donors exact diff = 0", x = "Single-cell raw UMI sum (millions)", y = "Pseudobulk UMI sum (millions)") +
    theme_pub(base_size = 8.2) + theme(legend.position = "bottom")

  p_cons_b <- ggplot(cons, aes(x = cohort, y = n_cells, fill = cohort)) +
    geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.72) +
    geom_jitter(width = 0.16, size = 1.1, alpha = 0.7) +
    scale_fill_manual(values = c("COVID-19 (n = 104)" = "#C43E2F", "MS Primary (n = 22)" = "#6B4C9A"), guide = "none") +
    scale_y_log10(labels = scales::comma) +
    labs(title = "Qualifying PBMC cells per donor", subtitle = "Log10 scale across biological donors", x = NULL, y = "Qualifying PBMCs / donor") +
    theme_pub(base_size = 8.2)

  save_pub_figure((p_cons_a | p_cons_b) + plot_annotation(tag_levels = "a"),
                  file.path(fig_supp_dir, "qc", "supp_qc_pseudobulk_conservation"), width = 8.2, height = 4.0)

  # 2. qc/supp_qc_arhgef25_audit (NEW!)
  ar_prof <- read_tsv_strict(file.path(res_dir, "m6_arhgef25_donor_profile.tsv"))
  ar_infl <- read_tsv_strict(file.path(res_dir, "m6_arhgef25_influence.tsv"))
  ar_prof$arhgef25_cpm <- as.numeric(ar_prof$arhgef25_cpm)
  ar_prof$arhgef25_raw_count <- as.integer(ar_prof$arhgef25_raw_count)
  ar_prim <- ar_prof[ar_prof$cohort_role == "primary", , drop = FALSE]
  ar_prim$donor_lbl <- paste0(ar_prim$donor_id, " (", ar_prim$exp_name, ")")
  ar_prim <- ar_prim[order(ar_prim$group, ar_prim$exp_name, ar_prim$donor_id), ]
  ar_prim$donor_lbl <- factor(ar_prim$donor_lbl, levels = rev(ar_prim$donor_lbl))

  p_ar_a <- ggplot(ar_prim, aes(x = arhgef25_cpm, y = donor_lbl, fill = group)) +
    geom_col(width = 0.7, color = "#1E293B", linewidth = 0.25) +
    geom_text(aes(label = ifelse(arhgef25_raw_count > 0, sprintf("%s UMIs (%.1f CPM)", scales::comma(arhgef25_raw_count), arhgef25_cpm), "0")),
              hjust = -0.08, size = 2.0, color = "#0F172A") +
    scale_fill_manual(values = PAL_DISEASE, name = "Group") +
    scale_x_continuous(limits = c(0, 195)) +
    labs(
      title = "ARHGEF25 expression across primary MS2 & HI2 donors",
      subtitle = "0 UMIs in 11/11 MS2, 9/11 HI2, and 19/19 MS1+HI1; 100% in 2 HI2 controls in HE-MK-003",
      x = "ARHGEF25 CPM", y = NULL
    ) +
    theme_pub(base_size = 7.8) + theme(legend.position = "bottom", axis.text.y = element_text(size = 6.5))

  ar_infl$FDR_num <- suppressWarnings(as.numeric(ar_infl$FDR))
  ar_infl$passed <- tolower(as.character(ar_infl$passed_filterByExpr)) == "true"
  ar_infl$neglog10_fdr <- ifelse(ar_infl$passed & is.finite(ar_infl$FDR_num), -log10(pmax(ar_infl$FDR_num, 1e-10)), 0)
  ar_infl$status_lbl <- ifelse(!ar_infl$passed, "Failed filterByExpr", ifelse(ar_infl$FDR_num < 0.05, "FDR < 0.05", "NS (FDR >= 0.05)"))
  mod_nice <- c(
    primary_edger_ql = "Primary edgeR QL (full 22)",
    matched_stratum_edger_ql = "Matched stratum pair (full 22)",
    primary_limma_voom = "Primary limma-voom (full 22)",
    combined_ms1_ms2_edger_ql = "Combined MS1+MS2 (41)",
    unadjusted_edger_ql = "Unadjusted edgeR QL (22)",
    drop_HH_OX_10 = "Drop HH-OX-10 (21)",
    drop_HH_OX_14 = "Drop HH-OX-14 (21)",
    drop_HH_OX_10_and_14 = "Drop both HI2 outliers (20)",
    drop_batch_HE_MK_003 = "Drop batch HE-MK-003 (18)"
  )
  ar_infl$mod_lbl <- factor(unname(mod_nice[ar_infl$analysis_model]), levels = rev(unname(mod_nice)))
  ar_infl$bar_txt <- ifelse(!ar_infl$passed, "Not tested (fails filterByExpr)", sprintf("FDR = %.4f", ar_infl$FDR_num))

  p_ar_b <- ggplot(ar_infl, aes(x = neglog10_fdr, y = mod_lbl, fill = status_lbl)) +
    geom_col(width = 0.65, color = "#1E293B", linewidth = 0.25) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#475569", linewidth = 0.35) +
    geom_text(aes(label = bar_txt), hjust = -0.05, size = 2.05, color = "#0F172A") +
    scale_fill_manual(values = c("FDR < 0.05" = "#6B4C9A", "NS (FDR >= 0.05)" = "#94A3B8", "Failed filterByExpr" = "#E2E8F0"), name = NULL) +
    scale_x_continuous(limits = c(0, 3.6)) +
    labs(
      title = "ARHGEF25 targeted influence assessment",
      subtitle = "Removing either HE-MK-003 donor eliminates ARHGEF25",
      x = "-log10(BH FDR)", y = NULL
    ) +
    theme_pub(base_size = 7.8) + theme(legend.position = "bottom")

  save_pub_figure((p_ar_a | p_ar_b) + plot_layout(widths = c(1.15, 1.0)) + plot_annotation(tag_levels = "a"),
                  file.path(fig_supp_dir, "qc", "supp_qc_arhgef25_audit"), width = 9.0, height = 4.6)

  # 3. whole_pbmc/supp_whole_pbmc_singscore_distributions
  ss_c <- read_tsv_strict(file.path(res_dir, "m1_singscore_covid.tsv"))
  ss_m <- read_tsv_strict(file.path(res_dir, "m1_singscore_ms_primary.tsv"))
  ss_all <- rbind(ss_c, ss_m)
  ss_all$TotalScore <- as.numeric(ss_all$TotalScore)
  ss_all$cohort <- ifelse(ss_all$dataset == "COVID19_EMTAB10026", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")
  ss_all$sig_lbl <- format_signature(ss_all$signature_name)
  ss_all$group <- factor(ss_all$group, levels = c("CTRL", "COVID", "HI2", "MS2"))

  p_ss <- ggplot(ss_all, aes(x = group, y = TotalScore, fill = group)) +
    geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.72, linewidth = 0.3) +
    geom_jitter(width = 0.14, size = 0.65, alpha = 0.55) +
    facet_wrap(~ sig_lbl, scales = "free_y", ncol = 5) +
    scale_fill_manual(values = PAL_DISEASE, name = "Group") +
    labs(title = "Donor-level whole-PBMC singscore distributions (10 prespecified immune signatures)",
         subtitle = "Computed on donor logCPM; transcriptional scores != direct immune function",
         x = NULL, y = "singscore TotalScore") +
    theme_pub(base_size = 7.6) + theme(legend.position = "bottom", axis.text.x = element_text(angle = 25, hjust = 1, size = 6.5))

  save_pub_figure(p_ss, file.path(fig_supp_dir, "whole_pbmc", "supp_whole_pbmc_singscore_distributions"), width = 9.2, height = 4.8)

  # 4. single_cell/supp_sc_celltype_eligibility_markers
  mk <- read_tsv_strict(file.path(res_dir, "m2_marker_verification.tsv"))
  mk$pct_expressing <- as.numeric(mk$pct_expressing)
  mk$mean_log1p <- as.numeric(mk$mean_log1p)
  mk$ct_lbl <- factor(format_celltype(mk$cell_type), levels = rev(CELLTYPE_ORDER))
  mk$cohort <- ifelse(mk$dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary")
  sel_markers <- c("CD3D", "CD4", "IL7R", "CD8A", "CD8B", "MS4A1", "CD79A", "NKG7", "GNLY", "CD14", "LYZ", "FCGR3A", "MS4A7")
  mk_sub <- mk[mk$marker_gene %in% sel_markers, ]
  mk_sub$marker_gene <- factor(mk_sub$marker_gene, levels = sel_markers)

  p_mk <- ggplot(mk_sub, aes(x = marker_gene, y = ct_lbl, size = pct_expressing, color = mean_log1p)) +
    geom_point() +
    facet_wrap(~ cohort, ncol = 1) +
    scale_size_continuous(range = c(0.6, 4.5), name = "% Expressing") +
    scale_color_gradient(low = "#CBD5E1", high = "#1E3A8A", name = "Mean log1p") +
    labs(title = "Canonical marker verification across harmonized PBMC populations", x = NULL, y = NULL) +
    theme_pub(base_size = 7.8) + theme(axis.text.x = element_text(angle = 35, hjust = 1, face = "italic"))

  elig <- read_tsv_strict(file.path(res_dir, "m2_celltype_eligibility.tsv"))
  elig$n_cases_eligible <- as.integer(elig$n_cases_eligible)
  elig$n_ctrls_eligible <- as.integer(elig$n_ctrls_eligible)
  elig$ct_lbl <- factor(format_celltype(elig$cell_type), levels = rev(CELLTYPE_ORDER[1:6]))
  elig$cohort <- ifelse(elig$dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary")
  elig_l <- rbind(
    data.frame(cohort = elig$cohort, ct_lbl = elig$ct_lbl, grp = "Cases", n = elig$n_cases_eligible),
    data.frame(cohort = elig$cohort, ct_lbl = elig$ct_lbl, grp = "Controls", n = elig$n_ctrls_eligible)
  )
  p_el <- ggplot(elig_l, aes(x = n, y = ct_lbl, fill = grp)) +
    geom_col(position = position_dodge(0.72), width = 0.65, color = "#1E293B", linewidth = 0.25) +
    geom_vline(xintercept = 5, linetype = "dashed", color = "#C43E2F", linewidth = 0.4) +
    facet_wrap(~ cohort, ncol = 1, scales = "free_x") +
    scale_fill_manual(values = c("Cases" = "#2B5B84", "Controls" = "#7EB09B"), name = NULL) +
    labs(title = "Eligible donors (>=30 cells)", subtitle = "Red dashed line = min 5 donors/group", x = "Eligible donors (n)", y = NULL) +
    theme_pub(base_size = 7.8) + theme(legend.position = "bottom")

  save_pub_figure((p_mk | p_el) + plot_layout(widths = c(1.45, 1.0)) + plot_annotation(tag_levels = "a"),
                  file.path(fig_supp_dir, "single_cell", "supp_sc_celltype_eligibility_markers"), width = 9.0, height = 5.0)

  # 5. reference_mapping/supp_m3b_bidirectional_metrics_confusion
  don_p <- read_tsv_strict(file.path(res_dir, "m3b_donor_performance.tsv"))
  don_p$median_pred_score <- as.numeric(don_p$median_pred_score)
  don_p$coverage_rate <- as.numeric(don_p$coverage_rate)
  don_p$agreement_accepted <- as.numeric(don_p$agreement_accepted)
  don_p$facet <- ifelse(
    don_p$cohort_subset == "MS2_vs_HI2", "MS Primary (MS2 vs HI2)",
    ifelse(don_p$cohort_subset == "MS1_vs_HI1", "MS Secondary (MS1 vs HI1)", "COVID Reverse (COVID vs CTRL)")
  )
  don_p$group <- factor(don_p$group, levels = c("HI2", "MS2", "HI1", "MS1", "CTRL", "COVID"))

  p_mp_a <- ggplot(don_p, aes(x = group, y = median_pred_score, fill = group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.72) +
    geom_jitter(width = 0.14, size = 0.85, alpha = 0.7) +
    facet_wrap(~ facet, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = PAL_DISEASE, guide = "none") +
    labs(
      title = "Donor median prediction score (matched 6-pop)",
      subtitle = "All matched-6pop confidence & agreement comparisons FDR > 0.36; note all-cell coverage FDR = 9.1e-5 in COVID",
      x = NULL, y = "Donor median prediction score"
    ) +
    theme_pub(base_size = 7.6)

  rt <- read_tsv_strict(file.path(res_dir, "m6_m3b_other_pbmc_routing.tsv"))
  rt <- rt[(rt$direction == "covid_ref_to_ms" & rt$cohort_subset == "MS2_vs_HI2") |
           (rt$direction == "ms_ref_to_covid" & rt$cohort_subset == "COVID_vs_CTRL"), , drop = FALSE]
  rt$prop_of_other_pbmc <- as.numeric(rt$prop_of_other_pbmc) * 100
  rt$dir_lbl <- ifelse(rt$direction == "covid_ref_to_ms", "COVID Ref -> MS2/HI2 (n=343 Other PBMC)", "MS HI2 Ref -> COVID/CTRL (n=2,955 Other PBMC)")
  rt$pred_lbl <- factor(format_celltype(rt$predicted_cell_type), levels = c(CELLTYPE_ORDER[1:6], "Rejected (<0.50)"))

  p_mp_b <- ggplot(rt, aes(x = pred_lbl, y = prop_of_other_pbmc, fill = pred_lbl)) +
    geom_col(width = 0.65, color = "#1E293B", linewidth = 0.25) +
    geom_text(aes(label = sprintf("%.1f%%", prop_of_other_pbmc)), vjust = -0.4, size = 2.0) +
    facet_wrap(~ dir_lbl, nrow = 1) +
    scale_fill_manual(values = PAL_CELLTYPE, guide = "none") +
    scale_y_continuous(limits = c(0, 58)) +
    labs(
      title = "Open-set behavior: routing of unsupported Other PBMC cells (threshold 0.50)",
      subtitle = "98.5% (MS2/HI2) and 93.7% (COVID) of Other PBMC cells still receive score >= 0.50 onto nearest reference lineage",
      x = "Assigned reference label or rejection", y = "% of Other PBMC cells"
    ) +
    theme_pub(base_size = 7.6) + theme(axis.text.x = element_text(angle = 28, hjust = 1, size = 6.6))

  save_pub_figure((p_mp_a / p_mp_b) + plot_annotation(tag_levels = "a"),
                  file.path(fig_supp_dir, "reference_mapping", "supp_m3b_bidirectional_metrics_confusion"), width = 8.8, height = 5.8)

  # 6. ucell/supp_m3c_ucell_donor_celltype_tests
  uc_dc <- read_tsv_strict(file.path(res_dir, "m3c_ucell_donor_celltype.tsv"))
  uc_dc$median_ucell <- as.numeric(uc_dc$median_ucell)
  uc_dc$mean_ucell <- as.numeric(uc_dc$mean_ucell)
  uc_ir <- uc_dc[uc_dc$signature_name == "Immune_Regulatory" & uc_dc$cell_type %in% c("All_PBMC", "CD4_T", "CD8_T", "NK") &
                 uc_dc$group %in% c("CTRL", "COVID", "HI2", "MS2"), , drop = FALSE]
  uc_ir_long <- rbind(
    data.frame(dataset = uc_ir$dataset, group = uc_ir$group, ct = format_celltype(uc_ir$cell_type), metric = "Donor Median UCell", val = uc_ir$median_ucell),
    data.frame(dataset = uc_ir$dataset, group = uc_ir$group, ct = format_celltype(uc_ir$cell_type), metric = "Donor Mean UCell", val = uc_ir$mean_ucell)
  )
  uc_ir_long$group <- factor(uc_ir_long$group, levels = c("CTRL", "COVID", "HI2", "MS2"))

  p_ir <- ggplot(uc_ir_long, aes(x = group, y = val, fill = group)) +
    geom_boxplot(width = 0.55, outlier.size = 0.5, alpha = 0.72) +
    facet_grid(metric ~ ct, scales = "free_y") +
    scale_fill_manual(values = PAL_DISEASE, name = "Group") +
    labs(
      title = "Zero-heavy Immune Regulatory UCell diagnostic (donor median vs donor mean)",
      subtitle = "Donor medians collapse to 0 on sparse 11-gene checkpoint panel (limitation of summary, not proof of absent biology)",
      x = NULL, y = "Immune Regulatory UCell score"
    ) +
    theme_pub(base_size = 7.8) + theme(legend.position = "bottom")

  save_pub_figure(p_ir, file.path(fig_supp_dir, "ucell", "supp_m3c_ucell_donor_celltype_tests"), width = 8.6, height = 4.8)

  # 7. cross_disease/supp_m4_cross_disease_celltype_fgsea
  m4_g <- read_tsv_strict(file.path(res_dir, "m4_cross_disease_genes.tsv"))
  m4_g$logFC_covid <- as.numeric(m4_g$logFC_covid)
  m4_g$logFC_ms <- as.numeric(m4_g$logFC_ms)
  m4_g$cat_disp <- factor(format_4way_label(m4_g$category), levels = c("Shared (same dir.)", "Opposite-dir. sig.", "Sig. in one cohort only", "Unresolved (NS in both)"))

  p_cd_a <- ggplot(m4_g, aes(x = logFC_covid, y = logFC_ms, color = cat_disp)) +
    geom_hline(yintercept = 0, color = "#94A3B8", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.3) +
    geom_point(size = 0.45, alpha = 0.45) +
    scale_color_manual(values = PAL_4WAY, name = "Gene Category") +
    labs(title = "Common-universe gene logFC (n = 12,005)", subtitle = "4,442 sig. in one cohort only; 7,563 unresolved; rho = -0.074",
         x = "COVID-19 logFC", y = "MS Primary logFC") +
    theme_pub(base_size = 7.6) + theme(legend.position = "bottom")

  ct_fg_c <- read_tsv_strict(file.path(res_dir, "m2_celltype_fgsea_covid.tsv"))
  ct_fg_m <- read_tsv_strict(file.path(res_dir, "m2_celltype_fgsea_ms_primary.tsv"))
  ct_fg <- rbind(ct_fg_c, ct_fg_m)
  sel_pw <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "HALLMARK_E2F_TARGETS", "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
    "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION"
  )
  ct_fg <- ct_fg[ct_fg$pathway_id %in% sel_pw, ]
  ct_fg$NES <- as.numeric(ct_fg$NES)
  ct_fg$padj <- as.numeric(ct_fg$padj)
  ct_fg$cohort <- ifelse(ct_fg$dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary")
  ct_fg$ct_lbl <- factor(format_celltype(ct_fg$cell_type), levels = CELLTYPE_ORDER[1:6])
  ct_fg$pw_lbl <- factor(clean_pathway_label(ct_fg$pathway_id), levels = rev(clean_pathway_label(sel_pw)))

  p_cd_b <- ggplot(ct_fg, aes(x = ct_lbl, y = pw_lbl, fill = NES)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = ifelse(padj < 0.05, "*", "")), size = 2.6, fontface = "bold", color = "#0F172A") +
    facet_wrap(~ cohort, nrow = 1) +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F8FAFC", high = "#C43E2F", midpoint = 0, limits = c(-3.2, 3.2), oob = scales::squish, name = "NES") +
    labs(title = "Cell-type common-universe fgsea NES", subtitle = "*padj < 0.05 within cell type", x = NULL, y = NULL) +
    theme_pub(base_size = 7.4) + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6.4))

  save_pub_figure((p_cd_a | p_cd_b) + plot_layout(widths = c(0.95, 1.45)) + plot_annotation(tag_levels = "a"),
                  file.path(fig_supp_dir, "cross_disease", "supp_m4_cross_disease_celltype_fgsea"), width = 9.2, height = 4.6)

  # 8. robustness/supp_m4_lodo_and_sensitivities (LODO + MS matched-stratum + COVID excl. Sanger)
  lodo <- read_tsv_strict(file.path(res_dir, "m4_lodo_signatures.tsv"))
  for (col in c("full_diff", "lodo_min_diff", "lodo_median_diff", "lodo_max_diff", "n_sign_flips")) lodo[[col]] <- as.numeric(lodo[[col]])
  lodo_fg <- lodo[lodo$metric_type == "fgsea_nes", ]
  lodo_fg$cohort <- ifelse(lodo_fg$dataset == "COVID19_EMTAB10026", "COVID-19 (104 folds)", "MS Primary (22 folds)")
  lodo_fg$pw_lbl <- clean_pathway_label(lodo_fg$signature_or_pathway)

  p_rob_a <- ggplot(lodo_fg, aes(x = full_diff, y = reorder(pw_lbl, full_diff), color = cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.35) +
    geom_errorbarh(aes(xmin = lodo_min_diff, xmax = lodo_max_diff), height = 0.28, linewidth = 0.5) +
    geom_point(size = 1.9) +
    facet_wrap(~ cohort, scales = "free_x") +
    scale_color_manual(values = c("COVID-19 (104 folds)" = "#C43E2F", "MS Primary (22 folds)" = "#6B4C9A"), guide = "none") +
    labs(title = "Targeted LODO stability (prioritized fgsea pathways)", subtitle = "Point = full cohort NES; bar = [min, max] across all LODO folds",
         x = "fgsea NES", y = NULL) +
    theme_pub(base_size = 7.6)

  # Matched-stratum vs Primary MS & Excl.-Sanger vs Primary COVID logFC scatters
  de_ms_prim <- read_tsv_strict(file.path(res_dir, "m1_de_ms_primary.tsv"))
  de_ms_pair <- read_tsv_strict(file.path(scratch_root, "intermediates", "m6", "ms_primary_matched_stratum_de.tsv"))
  m_pair <- merge(de_ms_prim[, c("gene_symbol", "logFC")], de_ms_pair[, c("gene_symbol", "logFC")], by = "gene_symbol", suffixes = c("_prim", "_sens"))
  m_pair$logFC_prim <- as.numeric(m_pair$logFC_prim); m_pair$logFC_sens <- as.numeric(m_pair$logFC_sens)

  de_cov_prim <- read_tsv_strict(file.path(res_dir, "m1_de_covid.tsv"))
  de_cov_nos <- read_tsv_strict(file.path(scratch_root, "intermediates", "m6", "covid_excl_sanger_de.tsv"))
  m_nos <- merge(de_cov_prim[, c("gene_symbol", "logFC")], de_cov_nos[, c("gene_symbol", "logFC")], by = "gene_symbol", suffixes = c("_prim", "_sens"))
  m_nos$logFC_prim <- as.numeric(m_nos$logFC_prim); m_nos$logFC_sens <- as.numeric(m_nos$logFC_sens)

  p_rob_b <- ggplot(m_pair, aes(x = logFC_prim, y = logFC_sens)) +
    geom_bin2d(bins = 45) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#6B4C9A", linewidth = 0.45) +
    scale_fill_gradient(low = "#E2E8F0", high = "#4C1D95", trans = "log10", name = "Genes") +
    labs(title = "MS2 matched-stratum vs primary", subtitle = sprintf("Spearman rho = %.3f", cor(m_pair$logFC_prim, m_pair$logFC_sens, method = "spearman")),
         x = "Primary (~group+age_z+exp_name)", y = "Matched pair (~group+batch_pair)") +
    theme_pub(base_size = 7.4) + theme(legend.position = "bottom", legend.key.width = unit(16, "pt"), legend.key.height = unit(5, "pt"))

  p_rob_c <- ggplot(m_nos, aes(x = logFC_prim, y = logFC_sens)) +
    geom_bin2d(bins = 45) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#C43E2F", linewidth = 0.45) +
    scale_fill_gradient(low = "#E2E8F0", high = "#991B1B", trans = "log10", name = "Genes") +
    labs(title = "COVID excl. Sanger vs primary", subtitle = sprintf("Spearman rho = %.3f (70 vs 23)", cor(m_nos$logFC_prim, m_nos$logFC_sens, method = "spearman")),
         x = "Primary (81 vs 23)", y = "Excl. Sanger (70 vs 23)") +
    theme_pub(base_size = 7.4) + theme(legend.position = "bottom", legend.key.width = unit(16, "pt"), legend.key.height = unit(5, "pt"))

  save_pub_figure((p_rob_a / (patchwork::free(p_rob_b, side = "l") | p_rob_c)) + plot_layout(heights = c(1.15, 1.0)) + plot_annotation(tag_levels = "a"),
                  file.path(fig_supp_dir, "robustness", "supp_m4_lodo_and_sensitivities"), width = 8.8, height = 6.2)
}

main <- function() {
  cleanup_old_main_and_supp()
  build_fig1()
  build_fig2()
  build_fig3()
  build_fig4()
  build_fig5()
  build_supplementary_figures()
  message("[m5_figures] All redesigned main (Fig 1-5) and hierarchical supplementary figures generated successfully.")
}

main()
