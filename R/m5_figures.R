#!/usr/bin/env Rscript
# M5: Publication Figures 1-5 & Hierarchical Supplementary Figures
# Exports every figure in PDF, SVG, and 300-DPI PNG directly from results/*.tsv
# and visualization intermediates in $SCRATCH_ROOT/intermediates/.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(RColorBrewer)
})

source("R/common/io_schemas.R")

repo_root <- get_repo_root()
scratch_root <- get_scratch_root()
res_dir <- file.path(repo_root, "results")
fig_main_dir <- file.path(repo_root, "figures", "main")
fig_supp_dir <- file.path(repo_root, "figures", "supplementary")

supp_topics <- c(
  "qc", "whole_pbmc", "single_cell",
  "reference_mapping", "ucell", "cross_disease", "robustness"
)
dir.create(fig_main_dir, recursive = TRUE, showWarnings = FALSE)
for (tp in supp_topics) {
  dir.create(file.path(fig_supp_dir, tp), recursive = TRUE, showWarnings = FALSE)
}

# Clean any accidentally placed flat files in figures/ or figures/supplementary/
for (d in c(file.path(repo_root, "figures"), fig_supp_dir)) {
  flat <- list.files(d, pattern = "\\.(pdf|svg|png)$", full.names = TRUE)
  if (length(flat) > 0L) file.remove(flat)
}

# ------------------------------------------------------------------------------
# Palettes & Theme
# ------------------------------------------------------------------------------
cell_levels <- c(
  "CD4_T", "CD8_T", "B", "NK",
  "Classical_Mono", "Nonclassical_Mono", "Other_PBMC"
)
cell_labels <- c(
  CD4_T = "CD4 T",
  CD8_T = "CD8 T",
  B = "B cell",
  NK = "NK cell",
  Classical_Mono = "Classical Mono",
  Nonclassical_Mono = "Nonclassical Mono",
  Other_PBMC = "Other PBMC"
)
cell_pal <- c(
  CD4_T = "#0072B2",
  CD8_T = "#56B4E9",
  B = "#009E73",
  NK = "#CC79A7",
  Classical_Mono = "#E69F00",
  Nonclassical_Mono = "#D55E00",
  Other_PBMC = "#7F7F7F"
)

cat_pal <- c(
  supported_shared = "#009E73",
  supported_divergent = "#D55E00",
  condition_enriched_candidate = "#0072B2",
  unresolved = "#BDBDBD"
)
cat_labels <- c(
  supported_shared = "Supported shared",
  supported_divergent = "Supported divergent",
  condition_enriched_candidate = "Condition-enriched candidate",
  unresolved = "Unresolved (NS in both)"
)

group_pal <- c(
  COVID = "#C0392B",
  CTRL = "#2C7FB8",
  MS2 = "#8E44AD",
  HI2 = "#16A085",
  MS1 = "#D98880",
  HI1 = "#76D7C4"
)

theme_pub <- function(base_size = 9.5) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.3),
      strip.background = element_rect(fill = "#F5F7FA", color = "#CBD5E1", linewidth = 0.4),
      strip.text = element_text(face = "bold", size = rel(0.92), color = "#1E293B"),
      plot.title = element_text(face = "bold", size = rel(1.08), color = "#0F172A", margin = margin(b = 3)),
      plot.subtitle = element_text(size = rel(0.86), color = "#475569", margin = margin(b = 6)),
      plot.caption = element_text(size = rel(0.78), color = "#64748B", hjust = 0),
      axis.title = element_text(size = rel(0.92), color = "#1E293B"),
      axis.text = element_text(size = rel(0.85), color = "#334155"),
      legend.title = element_text(face = "bold", size = rel(0.86)),
      legend.text = element_text(size = rel(0.82)),
      legend.key.size = unit(0.38, "cm"),
      plot.margin = margin(6, 8, 6, 8)
    )
}

save_pub_figure <- function(plot_obj, out_stem, width = 14, height = 10) {
  pdf_path <- paste0(out_stem, ".pdf")
  svg_path <- paste0(out_stem, ".svg")
  png_path <- paste0(out_stem, ".png")

  grDevices::cairo_pdf(pdf_path, width = width, height = height)
  print(plot_obj)
  grDevices::dev.off()

  grDevices::svg(svg_path, width = width, height = height)
  print(plot_obj)
  grDevices::dev.off()

  grDevices::png(png_path, width = width, height = height, units = "in", res = 300, type = "cairo")
  print(plot_obj)
  grDevices::dev.off()

  message("[M5] Saved: ", basename(out_stem), ".{pdf,svg,png}")
}

clean_pathway_name <- function(x, max_chars = 42) {
  s <- gsub("^HALLMARK_", "H: ", x)
  s <- gsub("^REACTOME_", "R: ", s)
  s <- gsub("_", " ", s)
  ifelse(nchar(s) > max_chars, paste0(substr(s, 1, max_chars - 3), "..."), s)
}

read_gz_tsv <- function(path) {
  if (!file.exists(path)) stop("Missing viz intermediate: ", path)
  data.table::fread(cmd = paste("zcat", shQuote(path)), sep = "\t", header = TRUE, na.strings = c("NA"))
}

# ==============================================================================
# Load Core Results Tables
# ==============================================================================
cohort_sum <- fread(file.path(res_dir, "m0_cohort_summary.tsv"))
pb_cons <- fread(file.path(res_dir, "m1_pseudobulk_conservation.tsv"))
m1_de_cov <- fread(file.path(res_dir, "m1_de_covid.tsv"))
m1_de_ms <- fread(file.path(res_dir, "m1_de_ms_primary.tsv"))
m1_fg_cov <- fread(file.path(res_dir, "m1_fgsea_covid.tsv"))
m1_fg_ms <- fread(file.path(res_dir, "m1_fgsea_ms_primary.tsv"))
m1_ss_cov <- fread(file.path(res_dir, "m1_singscore_covid.tsv"))
m1_ss_ms <- fread(file.path(res_dir, "m1_singscore_ms_primary.tsv"))
m1_ss_sum <- fread(file.path(res_dir, "m1_singscore_summary.tsv"))

m2_markers <- fread(file.path(res_dir, "m2_marker_verification.tsv"))
m2_comp_donor <- fread(file.path(res_dir, "m2_composition_donor.tsv"))
m2_comp_clr <- fread(file.path(res_dir, "m2_composition_clr_tests.tsv"))
m2_elig <- fread(file.path(res_dir, "m2_celltype_eligibility.tsv"))
m2_de_cov <- fread(file.path(res_dir, "m2_celltype_de_covid.tsv"))
m2_de_ms <- fread(file.path(res_dir, "m2_celltype_de_ms_primary.tsv"))
m2_fg_cov <- fread(file.path(res_dir, "m2_celltype_fgsea_covid.tsv"))
m2_fg_ms <- fread(file.path(res_dir, "m2_celltype_fgsea_ms_primary.tsv"))

m3b_metrics <- fread(file.path(res_dir, "m3b_mapping_metrics.tsv"))
m3b_per_ct <- fread(file.path(res_dir, "m3b_per_celltype_metrics.tsv"))
m3b_conf <- fread(file.path(res_dir, "m3b_confusion.tsv"))
m3b_donor <- fread(file.path(res_dir, "m3b_donor_performance.tsv"))
m3b_conf_diff <- fread(file.path(res_dir, "m3b_confidence_disease_vs_ctrl.tsv"))
m3b_heldout <- fread(file.path(res_dir, "m3b_heldout_ref_eval.tsv"))

m3c_prov <- fread(file.path(res_dir, "m3c_ucell_geneset_provenance.tsv"))
m3c_ct_sum <- fread(file.path(res_dir, "m3c_ucell_celltype_summary.tsv"))
m3c_donor_ct <- fread(file.path(res_dir, "m3c_ucell_donor_celltype.tsv"))
m3c_tests <- fread(file.path(res_dir, "m3c_ucell_donor_tests.tsv"))
m3c_vs_pb <- fread(file.path(res_dir, "m3c_ucell_vs_pseudobulk.tsv"))

m3d_auroc <- fread(file.path(res_dir, "m3d_metaneighbor_auroc.tsv"))

m4_genes <- fread(file.path(res_dir, "m4_cross_disease_genes.tsv"))
m4_paths <- fread(file.path(res_dir, "m4_cross_disease_pathways.tsv"))
m4_lodo <- fread(file.path(res_dir, "m4_lodo_signatures.tsv"))
m4_sens <- fread(file.path(res_dir, "m4_sensitivity_summary.tsv"))

# ==============================================================================
# FIGURE 1: Cohort Design & Whole-PBMC Immune Responses
# ==============================================================================
message("[M5] Building Figure 1...")

coh_plot <- copy(cohort_sum)
coh_plot[, arm_label := factor(
  fifelse(group_label == "COVID", "COVID-19\nAcute Symptomatic (n=81)",
  fifelse(group_label == "CTRL", "COVID-19\nUnstimulated CTRL (n=23)",
  fifelse(group_label == "MS2", "MS Primary\nTreatment-Naive Female (n=11)",
  fifelse(group_label == "HI2", "MS Primary\nFemale Control (n=11)",
  fifelse(group_label == "MS1", "MS Secondary\nPrev. Treated RRMS (n=9)",
  fifelse(group_label == "HI1", "MS Secondary\nControl (n=10)",
  fifelse(group_label == "EXCLUDED", "COVID-19 Excluded\n(Non-COVID/LPS/Asymp)",
          paste0("MS Excluded: ", group_label)))))))),
  levels = rev(c(
    "COVID-19\nAcute Symptomatic (n=81)",
    "COVID-19\nUnstimulated CTRL (n=23)",
    "MS Primary\nTreatment-Naive Female (n=11)",
    "MS Primary\nFemale Control (n=11)",
    "MS Secondary\nPrev. Treated RRMS (n=9)",
    "MS Secondary\nControl (n=10)",
    "COVID-19 Excluded\n(Non-COVID/LPS/Asymp)",
    "MS Excluded: PPMS",
    "MS Excluded: HI3",
    "MS Excluded: MS1_nat"
  ))
)]
coh_plot[, scope_tier := fifelse(included_in_primary == TRUE, "Primary Cohort",
                          fifelse(group_label %in% c("MS1", "HI1"), "Secondary Sensitivity", "Excluded"))]
coh_plot[, scope_tier := factor(scope_tier, levels = c("Primary Cohort", "Secondary Sensitivity", "Excluded"))]

p1a <- ggplot(coh_plot, aes(x = n_donors, y = arm_label, fill = scope_tier)) +
  geom_col(width = 0.72, color = "#1E293B", linewidth = 0.25) +
  geom_text(
    aes(label = sprintf("%d | %s cells", n_donors, comma(n_cells_qualifying))),
    hjust = -0.05, size = 2.6, color = "#1E293B"
  ) +
  scale_fill_manual(values = c("Primary Cohort" = "#1D4ED8", "Secondary Sensitivity" = "#D97706", "Excluded" = "#CBD5E1")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.72))) +
  labs(
    title = "A. Verified Cohort Arms & Qualifying Cells",
    subtitle = "1 sample/donor; MS lanes summed; PPMS & MS1_nat excluded",
    x = "Biological Donors (n)", y = NULL, fill = "Analysis Role"
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

# Panel B: COVID Whole-PBMC Volcano
vol_cov <- copy(m1_de_cov)
vol_cov[, sig_dir := fifelse(FDR < 0.05 & logFC > 0, "Up (FDR<0.05)",
                      fifelse(FDR < 0.05 & logFC < 0, "Down (FDR<0.05)", "NS"))]
vol_cov[, neg_log10_fdr := pmin(-log10(pmax(FDR, 1e-300)), 20)]
top_cov <- vol_cov[FDR < 0.05][order(FDR)][1:10]
n_up_cov <- vol_cov[FDR < 0.05 & logFC > 0, .N]
n_dn_cov <- vol_cov[FDR < 0.05 & logFC < 0, .N]

p1b <- ggplot(rbind(vol_cov[sig_dir != "NS"], vol_cov[sig_dir == "NS"][sample(.N, min(.N, 4000L))]),
              aes(x = logFC, y = neg_log10_fdr, color = sig_dir)) +
  geom_point(alpha = 0.55, size = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#475569", linewidth = 0.35) +
  geom_text_repel(
    data = top_cov, aes(label = gene_symbol),
    size = 2.5, max.overlaps = 15, box.padding = 0.25, color = "#0F172A", show.legend = FALSE
  ) +
  scale_color_manual(values = c("Up (FDR<0.05)" = "#C0392B", "Down (FDR<0.05)" = "#2C7FB8", "NS" = "#CBD5E1")) +
  labs(
    title = "B. COVID-19 Whole-PBMC Pseudobulk DE",
    subtitle = sprintf("81 COVID vs 23 CTRL | 15,218 tested; %s up, %s down (FDR<0.05)", comma(n_up_cov), comma(n_dn_cov)),
    x = "log2 Fold Change (COVID / CTRL)", y = "-log10(BH FDR) [capped at 20]", color = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

# Panel C: MS Primary Whole-PBMC Volcano
vol_ms <- copy(m1_de_ms)
vol_ms[, sig_dir := fifelse(FDR < 0.05 & logFC > 0, "Up (FDR<0.05)",
                     fifelse(FDR < 0.05 & logFC < 0, "Down (FDR<0.05)", "NS"))]
vol_ms[, neg_log10_fdr := -log10(pmax(FDR, 1e-300))]
top_ms <- vol_ms[order(PValue)][1:6]
n_sig_ms <- vol_ms[FDR < 0.05, .N]

p1c <- ggplot(vol_ms, aes(x = logFC, y = neg_log10_fdr, color = sig_dir)) +
  geom_point(alpha = 0.6, size = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#475569", linewidth = 0.35) +
  geom_text_repel(
    data = top_ms, aes(label = gene_symbol),
    size = 2.5, max.overlaps = 15, box.padding = 0.25, color = "#0F172A", show.legend = FALSE
  ) +
  scale_color_manual(values = c("Up (FDR<0.05)" = "#8E44AD", "Down (FDR<0.05)" = "#16A085", "NS" = "#CBD5E1")) +
  labs(
    title = "C. MS Primary Whole-PBMC Pseudobulk DE",
    subtitle = sprintf("11 Naive Female MS2 vs 11 HI2 | 13,930 tested; %d gene FDR<0.05 (ARHGEF25)", n_sig_ms),
    x = "log2 Fold Change (MS2 / HI2)", y = "-log10(BH FDR)", color = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

# Panel D: Whole-PBMC fgsea NES (Common Universe 12,005 genes)
fg_both <- merge(
  m1_fg_cov[, .(pathway_id, collection, NES_covid = NES, padj_covid = padj)],
  m1_fg_ms[, .(pathway_id, NES_ms = NES, padj_ms = padj)],
  by = "pathway_id"
)
fg_both[, min_padj := pmin(padj_covid, padj_ms)]
fg_both[, abs_diff := abs(NES_covid - NES_ms)]
top_pw <- fg_both[padj_covid < 0.05 | padj_ms < 0.05][order(-abs_diff)][1:14, pathway_id]
# Ensure E2F_TARGETS is shown as a shared positive pathway too
top_pw <- unique(c("HALLMARK_E2F_TARGETS", top_pw))[1:14]
fg_sub <- melt(
  fg_both[pathway_id %in% top_pw],
  id.vars = c("pathway_id", "collection", "padj_covid", "padj_ms"),
  measure.vars = c("NES_covid", "NES_ms"),
  variable.name = "cohort", value.name = "NES"
)
fg_sub[, padj := fifelse(cohort == "NES_covid", padj_covid, padj_ms)]
fg_sub[, cohort_lbl := fifelse(cohort == "NES_covid", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")]
fg_sub[, pw_clean := clean_pathway_name(pathway_id, 38)]
pw_order <- fg_both[pathway_id %in% top_pw][order(NES_covid - NES_ms), clean_pathway_name(pathway_id, 38)]
fg_sub[, pw_clean := factor(pw_clean, levels = pw_order)]
fg_sub[, sig_star := fifelse(padj < 0.001, "***", fifelse(padj < 0.01, "**", fifelse(padj < 0.05, "*", "")))]

p1d <- ggplot(fg_sub, aes(x = NES, y = pw_clean, fill = cohort_lbl)) +
  geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.35) +
  geom_col(position = position_dodge(width = 0.72), width = 0.68, alpha = 0.9) +
  geom_text(
    aes(label = sig_star, hjust = fifelse(NES >= 0, -0.2, 1.2)),
    position = position_dodge(width = 0.72), size = 3.0, color = "#0F172A"
  ) +
  scale_fill_manual(values = c("COVID-19 (81 vs 23)" = "#C0392B", "MS Primary (11 vs 11)" = "#8E44AD")) +
  scale_x_continuous(expand = expansion(mult = c(0.12, 0.12))) +
  labs(
    title = "D. Common-Universe fgsea NES (12,005 Shared Tested Genes)",
    subtitle = "Top divergent & shared pathways (* padj<0.05, ** <0.01, *** <0.001)",
    x = "Normalized Enrichment Score (NES)", y = NULL, fill = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

# Panel E: Donor singscore summary (10 signatures)
ss_plot <- copy(m1_ss_sum)
ss_plot[, cohort_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")]
ss_order <- ss_plot[dataset == "COVID19_EMTAB10026"][order(diff_median), signature_name]
ss_plot[, signature_name := factor(signature_name, levels = ss_order)]
ss_plot[, fdr_lbl := fifelse(wilcox_fdr < 0.05, sprintf("FDR=%.2g", wilcox_fdr), "NS")]

p1e <- ggplot(ss_plot, aes(x = diff_median, y = signature_name, color = cohort_lbl, shape = wilcox_fdr < 0.05)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.35) +
  geom_segment(aes(x = 0, xend = diff_median, yend = signature_name), linewidth = 0.7, alpha = 0.65) +
  geom_point(size = 2.8) +
  scale_color_manual(values = c("COVID-19 (81 vs 23)" = "#C0392B", "MS Primary (11 vs 11)" = "#8E44AD")) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), labels = c("TRUE" = "Wilcoxon FDR < 0.05", "FALSE" = "Wilcoxon FDR >= 0.05")) +
  facet_wrap(~ cohort_lbl, scales = "free_x") +
  labs(
    title = "E. Donor-Level singscore Differences (10 Prespecified Immune Signatures)",
    subtitle = "Median TotalScore difference (Case - Control); transcriptional scores != direct immune function",
    x = "Median singscore Difference (Case - Control)", y = NULL, color = NULL, shape = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

fig1 <- (p1a | p1b | p1c) / (p1d | p1e) +
  plot_layout(heights = c(1.05, 1.05)) +
  plot_annotation(
    title = "Figure 1. Cohort Design and Whole-PBMC Pseudobulk Transcriptional Responses",
    subtitle = "COVID-19 (E-MTAB-10026: 81 acute symptomatic vs 23 CTRL) & Primary MS (GSE144744: 11 treatment-naive female MS2 vs 11 HI2)",
    caption = "Whole-PBMC pseudobulk analyzed via edgeR QL (not bulk RNA-seq). fgseaMultilevel run on 12,005 common tested HGNC genes.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "#475569"),
      plot.caption = element_text(size = 8.5, color = "#64748B")
    )
  )
save_pub_figure(fig1, file.path(fig_main_dir, "fig1_cohort_design_whole_pbmc"), width = 17, height = 10.5)

# ==============================================================================
# FIGURE 2: Single-Cell Verification, Relative Composition & Cell-Type DE
# ==============================================================================
message("[M5] Building Figure 2...")

set.seed(20261202)
cov_umap <- read_gz_tsv(file.path(scratch_root, "intermediates", "m2", "covid_umap_viz.tsv.gz"))
ms_umap <- read_gz_tsv(file.path(scratch_root, "intermediates", "m2", "ms_umap_viz.tsv.gz"))

cov_umap[, canonical_cell_type := factor(canonical_cell_type, levels = cell_levels)]
ms_umap[, canonical_cell_type := factor(canonical_cell_type, levels = cell_levels)]

# Restrict MS viz to primary MS2 + HI2 and keep <= 8,000 points per UMAP for crisp <10MB SVG
ms_umap_prim <- ms_umap[group %in% c("MS2", "HI2")]
if (nrow(ms_umap_prim) < 5000) ms_umap_prim <- ms_umap
n_cov_umap_total <- nrow(cov_umap)
n_ms_umap_total <- nrow(ms_umap_prim)
cov_umap_plot <- if (nrow(cov_umap) > 8000L) cov_umap[sample(.N, 8000L)] else cov_umap
ms_umap_plot <- if (nrow(ms_umap_prim) > 8000L) ms_umap_prim[sample(.N, 8000L)] else ms_umap_prim

p2a <- ggplot(cov_umap_plot, aes(x = author_umap_1, y = author_umap_2, color = canonical_cell_type)) +
  geom_point(size = 0.28, alpha = 0.65) +
  scale_color_manual(values = cell_pal, labels = cell_labels) +
  guides(color = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +
  labs(
    title = "A. COVID-19 Author UMAP (Downsampled Viz)",
    subtitle = sprintf("Showing 8,000 of %s downsampled cells across 104 donors", comma(n_cov_umap_total)),
    x = "Author UMAP 1", y = "Author UMAP 2", color = "Population"
  ) +
  theme_pub(9)

p2b <- ggplot(ms_umap_plot, aes(x = umap_1, y = umap_2, color = canonical_cell_type)) +
  geom_point(size = 0.28, alpha = 0.65) +
  scale_color_manual(values = cell_pal, labels = cell_labels) +
  guides(color = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +
  labs(
    title = "B. MS Scanpy UMAP (Viz-Only Fallback)",
    subtitle = sprintf("Showing 8,000 of %s primary MS2+HI2 cells (22 donors)", comma(n_ms_umap_total)),
    x = "Scanpy UMAP 1", y = "Scanpy UMAP 2", color = "Population"
  ) +
  theme_pub(9)

# Panel C: Canonical Marker Verification Dotplot
key_markers <- c("CD3D", "CD4", "IL7R", "CD8A", "CD8B", "MS4A1", "CD79A", "NKG7", "GNLY", "CD14", "LYZ", "FCGR3A", "MS4A7")
mk_sub <- m2_markers[marker_gene %in% key_markers]
mk_sub[, cell_type := factor(cell_type, levels = rev(cell_levels))]
mk_sub[, marker_gene := factor(marker_gene, levels = key_markers)]
mk_sub[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19", "MS (Primary)")]

p2c <- ggplot(mk_sub, aes(x = marker_gene, y = cell_type, size = pct_expressing, color = mean_log1p)) +
  geom_point() +
  scale_color_gradient(low = "#E2E8F0", high = "#0F172A") +
  scale_size_continuous(range = c(0.6, 4.2), limits = c(0, 100)) +
  scale_y_discrete(labels = cell_labels) +
  facet_wrap(~ ds_lbl, ncol = 1) +
  labs(
    title = "C. Canonical Marker Verification",
    subtitle = "Percent expressing & mean log1p UMI across harmonized populations",
    x = NULL, y = NULL, size = "% Expr", color = "Mean log1p"
  ) +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Panel D: Relative Composition & CLR Tests
comp_sub <- copy(m2_comp_donor)
comp_sub[, cell_type := factor(cell_type, levels = cell_levels)]
comp_sub[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")]
comp_sub[, group := factor(group, levels = c("CTRL", "COVID", "HI2", "MS2"))]

clr_ann <- copy(m2_comp_clr)
clr_ann[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")]
clr_ann[, cell_type := factor(cell_type, levels = cell_levels)]
clr_ann[, fdr_tag := fifelse(lm_clr_fdr < 0.01, sprintf("CLR FDR=%.3f", lm_clr_fdr),
                      fifelse(lm_clr_fdr < 0.05, sprintf("CLR FDR=%.3f", lm_clr_fdr), ""))]

p2d <- ggplot(comp_sub, aes(x = cell_type, y = proportion * 100, fill = group)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, linewidth = 0.35, position = position_dodge(0.75)) +
  geom_text(
    data = clr_ann[fdr_tag != ""],
    aes(x = cell_type, y = 78, label = fdr_tag),
    inherit.aes = FALSE, size = 2.5, fontface = "bold", color = "#B91C1C"
  ) +
  scale_fill_manual(values = group_pal) +
  scale_x_discrete(labels = cell_labels) +
  facet_wrap(~ ds_lbl, ncol = 1) +
  labs(
    title = "D. Donor-Level Relative Composition (Denominator Includes Other_PBMC)",
    subtitle = "Relative proportions only (!= absolute abundance); CLR lm_clr_fdr=0.0018 for COVID Nonclassical Mono",
    x = NULL, y = "Donor PBMC Proportion (%)", fill = "Group"
  ) +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")

# Panel E: Eligible Cell-Type Pseudobulk DE Counts & Top fgsea NES
de_counts <- rbind(
  m2_de_cov[, .(dataset = "COVID-19", n_sig = sum(FDR < 0.05), n_tested = .N), by = cell_type],
  m2_de_ms[, .(dataset = "MS Primary", n_sig = sum(FDR < 0.05), n_tested = .N), by = cell_type]
)
de_counts[, cell_type := factor(cell_type, levels = rev(cell_levels[1:6]))]

p2e_left <- ggplot(de_counts, aes(x = n_sig, y = cell_type, fill = dataset)) +
  geom_col(position = position_dodge(0.7), width = 0.65) +
  geom_text(aes(label = sprintf("%d / %s", n_sig, comma(n_tested))),
            position = position_dodge(0.7), hjust = -0.08, size = 2.5) +
  scale_fill_manual(values = c("COVID-19" = "#C0392B", "MS Primary" = "#8E44AD")) +
  scale_y_discrete(labels = cell_labels) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(
    title = "E. Eligible Cell-Type Pseudobulk DE Genes (FDR<0.05)",
    subtitle = "Eligibility: >=30 cells/donor-cell-type & >=5 donors/group",
    x = "Significant Genes (FDR < 0.05)", y = NULL, fill = NULL
  ) +
  theme_pub(8.5) +
  theme(legend.position = "bottom")

# Cell-type fgsea heatmap for core immune pathways
core_ct_pw <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_E2F_TARGETS",
  "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
  "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION"
)
ct_fg_all <- rbind(
  m2_fg_cov[pathway_id %in% core_ct_pw, .(dataset = "COVID-19", cell_type, pathway_id, NES, padj)],
  m2_fg_ms[pathway_id %in% core_ct_pw, .(dataset = "MS Primary", cell_type, pathway_id, NES, padj)]
)
ct_fg_all[, cell_type := factor(cell_type, levels = cell_levels[1:6])]
ct_fg_all[, pw_clean := factor(clean_pathway_name(pathway_id, 30), levels = rev(clean_pathway_name(core_ct_pw, 30)))]
ct_fg_all[, sig_mark := fifelse(padj < 0.05, "*", "")]

p2e_right <- ggplot(ct_fg_all, aes(x = cell_type, y = pw_clean, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sig_mark), size = 3.2, color = "#0F172A") +
  scale_fill_gradient2(low = "#2C7FB8", mid = "#F8FAFC", high = "#C0392B", midpoint = 0, limits = c(-3.5, 3.5), oob = squish) +
  scale_x_discrete(labels = cell_labels) +
  facet_wrap(~ dataset) +
  labs(
    title = "F. Cell-Type Common-Universe fgsea NES",
    subtitle = "Asterisk (*) marks padj < 0.05 within cell type",
    x = NULL, y = NULL, fill = "NES"
  ) +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

fig2 <- ((p2a | p2b) + plot_layout(guides = "collect")) /
  (p2c | p2d) /
  (p2e_left | p2e_right) +
  plot_layout(heights = c(1.0, 1.15, 1.05)) +
  plot_annotation(
    title = "Figure 2. Single-Cell Harmonization, Relative Composition, and Cell-Type Pseudobulk Responses",
    subtitle = "6 canonical immune populations + Other_PBMC across COVID-19 and primary MS",
    caption = "Individual cells are never treated as biological replicates in DE/composition tests. CLR uses pseudocount +0.5 across K=7 populations.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "#475569"),
      plot.caption = element_text(size = 8.5, color = "#64748B")
    )
  )
save_pub_figure(fig2, file.path(fig_main_dir, "fig2_composition_celltype_de"), width = 16, height = 14)

# ==============================================================================
# FIGURE 3: Cross-Disease Comparison & 4 Mandatory Sensitivity Analyses
# ==============================================================================
message("[M5] Building Figure 3...")

g_plot <- copy(m4_genes)
g_plot[, category := factor(category, levels = names(cat_pal))]
rho_g <- suppressWarnings(cor(g_plot$logFC_covid, g_plot$logFC_ms, method = "spearman", use = "complete.obs"))
n_cat_g <- g_plot[, .N, by = category]
g_sub_txt <- sprintf(
  "n=%s common genes | rho=%.3f | cond-enriched=%s | unres=%s",
  comma(nrow(g_plot)), rho_g,
  comma(n_cat_g[category == "condition_enriched_candidate", N]),
  comma(n_cat_g[category == "unresolved", N])
)
top_g_lbl <- g_plot[category == "condition_enriched_candidate"][order(pmin(FDR_covid, FDR_ms))][1:8]
# Keep all non-unresolved + 4000 stratified unresolved for clean <10MB SVG
g_plot_bg <- g_plot[category == "unresolved"]
if (nrow(g_plot_bg) > 4000L) g_plot_bg <- g_plot_bg[sample(.N, 4000L)]
g_plot_fg <- g_plot[category != "unresolved"]

p3a <- ggplot(g_plot, aes(x = logFC_covid, y = logFC_ms, color = category)) +
  geom_hline(yintercept = 0, color = "#94A3B8", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.3) +
  geom_point(data = g_plot_bg, alpha = 0.35, size = 0.75) +
  geom_point(data = g_plot_fg, alpha = 0.55, size = 0.85) +
  geom_text_repel(
    data = top_g_lbl, aes(label = gene_symbol),
    size = 2.5, max.overlaps = 15, color = "#0F172A", show.legend = FALSE
  ) +
  scale_color_manual(values = cat_pal, labels = cat_labels, drop = FALSE) +
  labs(
    title = "A. Common-Universe Gene logFC (4-Way)",
    subtitle = g_sub_txt,
    x = "COVID-19 Whole-PBMC logFC (81 vs 23)",
    y = "MS Primary Whole-PBMC logFC (11 vs 11)",
    color = "4-Way Category"
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

pw_plot <- copy(m4_paths)
pw_plot[, category := factor(category, levels = names(cat_pal))]
rho_pw <- suppressWarnings(cor(pw_plot$NES_covid, pw_plot$NES_ms, method = "spearman", use = "complete.obs"))
n_cat_pw <- pw_plot[, .N, by = category]
top_pw_lbl <- pw_plot[category %in% c("supported_shared", "supported_divergent")][order(pmin(padj_covid, padj_ms))][1:7]
top_pw_lbl[, short_lbl := clean_pathway_name(pathway_id, 24)]

p3b <- ggplot(pw_plot, aes(x = NES_covid, y = NES_ms, color = category)) +
  geom_hline(yintercept = 0, color = "#94A3B8", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.3) +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_text_repel(
    data = top_pw_lbl, aes(label = short_lbl),
    size = 2.3, max.overlaps = 18, box.padding = 0.25, color = "#0F172A", show.legend = FALSE
  ) +
  scale_color_manual(values = cat_pal, labels = cat_labels, drop = FALSE) +
  labs(
    title = "B. Common-Universe Pathway 4-Way (n=70)",
    subtitle = sprintf("Shared=%d | Divergent=%d | Cond=%d | Unres=%d (rho=%.3f)",
                       n_cat_pw[category == "supported_shared", N],
                       n_cat_pw[category == "supported_divergent", N],
                       n_cat_pw[category == "condition_enriched_candidate", N],
                       n_cat_pw[category == "unresolved", N],
                       rho_pw),
    x = "COVID-19 fgsea NES", y = "MS Primary fgsea NES", color = "4-Way Category"
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

# Panel C: 4 Mandatory Sensitivity Analyses Summary
sens_p <- copy(m4_sens)
sens_p[, label := c(
  "S1: COVID Unadj vs Adj (81 vs 23)",
  "S1: MS2 Unadj vs Adj (11 vs 11)",
  "S2: MS1(Treated)+MS2 vs HI1+HI2 (20 vs 21)",
  "S3: COVID Female-Only (38 vs 12)",
  "S4: COVID Mild/Mod vs CTRL (53 vs 23)",
  "S4: COVID Severe/Crit vs CTRL (28 vs 23)",
  "S4: COVID Sev/Crit vs Mild/Mod (28 vs 53)"
)]
sens_p[, label := factor(label, levels = rev(label))]
sens_p[, ds_col := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19", "MS")]

p3c <- ggplot(sens_p, aes(x = logFC_spearman_vs_primary, y = label, fill = ds_col)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(
    aes(label = sprintf("rho=%.3f | %s DE", logFC_spearman_vs_primary, comma(n_sig_fdr05))),
    hjust = -0.05, size = 2.6, color = "#0F172A"
  ) +
  scale_fill_manual(values = c("COVID-19" = "#C0392B", "MS" = "#8E44AD")) +
  scale_x_continuous(limits = c(0, 1.48), breaks = seq(0, 1.0, 0.25)) +
  labs(
    title = "C. Mandatory Sensitivities (S1-S4): Spearman rho",
    subtitle = "MS1 in S2 is previously treated (never treatment-naive)",
    x = "Spearman rho of logFC vs Primary Model", y = NULL, fill = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

# Panel D: Highlighted Sensitivity 2D Density (S2 Combined RRMS vs Primary MS2)
ms_comb_de <- fread(file.path(scratch_root, "intermediates", "m4", "ms_combined_ms1_ms2_vs_hi1_hi2_de.tsv"))
ms_s2_cmp <- merge(
  m1_de_ms[, .(gene_symbol, logFC_primary = logFC, FDR_primary = FDR)],
  ms_comb_de[, .(gene_symbol, logFC_combined = logFC, FDR_combined = FDR)],
  by = "gene_symbol"
)
rho_s2 <- cor(ms_s2_cmp$logFC_primary, ms_s2_cmp$logFC_combined, method = "spearman")

p3d <- ggplot(ms_s2_cmp, aes(x = logFC_primary, y = logFC_combined)) +
  geom_bin2d(bins = 55) +
  geom_hline(yintercept = 0, color = "#94A3B8", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#8E44AD", linewidth = 0.5) +
  scale_fill_gradient(low = "#CBD5E1", high = "#1E293B", trans = "log10") +
  labs(
    title = "D. Sensitivity S2: MS2 vs Combined MS1+MS2 logFC",
    subtitle = sprintf("n = %s shared genes | rho = %.3f (MS1 prev. treated)", comma(nrow(ms_s2_cmp)), rho_s2),
    x = "Primary MS2 vs HI2 logFC (11 vs 11)",
    y = "Combined MS1+MS2 vs HI1+HI2 logFC (20 vs 21)",
    fill = "Genes"
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

fig3 <- ((p3a | p3b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")) /
  (p3c | p3d) +
  plot_layout(heights = c(1.1, 0.95)) +
  plot_annotation(
    title = "Figure 3. Cross-Disease Concordance, Divergence, and Mandatory Sensitivity Analyses",
    subtitle = "Common-universe comparisons avoid sig-vs-NS disease-specificity fallacies and never classify NS as demonstrated null",
    caption = "All sensitivity models passed full-rank diagnostics with positive residual df; MS1+MS2 sensitivity adjusts for sex, age_z, and exp_name.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "#475569"),
      plot.caption = element_text(size = 8.5, color = "#64748B")
    )
  )
save_pub_figure(fig3, file.path(fig_main_dir, "fig3_cross_disease_sensitivity"), width = 16.5, height = 11.5)

# ==============================================================================
# FIGURE 4: Targeted LODO Stability & Multi-Level Pathway Concordance
# ==============================================================================
message("[M5] Building Figure 4...")

lodo_ss <- copy(m4_lodo[metric_type == "singscore_diff"])
lodo_ss[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (104 LODO folds)", "MS Primary (22 LODO folds)")]
ss_ord2 <- lodo_ss[dataset == "COVID19_EMTAB10026"][order(full_diff), signature_or_pathway]
lodo_ss[, sig_f := factor(signature_or_pathway, levels = ss_ord2)]

p4a <- ggplot(lodo_ss, aes(y = sig_f, color = ds_lbl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.35) +
  geom_errorbar(aes(xmin = lodo_min_diff, xmax = lodo_max_diff), width = 0.28, linewidth = 0.75, orientation = "y") +
  geom_point(aes(x = lodo_median_diff), shape = 1, size = 2.3, stroke = 0.9) +
  geom_point(aes(x = full_diff), shape = 16, size = 2.4) +
  geom_text(
    aes(x = lodo_max_diff, label = fifelse(n_sign_flips > 0, sprintf(" %d flips", n_sign_flips), "")),
    hjust = 0, size = 2.5, color = "#B91C1C", show.legend = FALSE
  ) +
  scale_color_manual(values = c("COVID-19 (104 LODO folds)" = "#C0392B", "MS Primary (22 LODO folds)" = "#8E44AD")) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.25))) +
  facet_wrap(~ ds_lbl, scales = "free_x") +
  labs(
    title = "A. Targeted LODO Stability: Donor singscore (10 Immune Signatures)",
    subtitle = "Solid circle = full cohort; open circle = LODO median; bar = [min, max] across folds",
    x = "Median singscore Difference (Case - Control)", y = NULL, color = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "none")

lodo_fg <- copy(m4_lodo[metric_type == "fgsea_nes"])
lodo_fg[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (104 LODO folds)", "MS Primary (22 LODO folds)")]
lodo_fg[, pw_clean := clean_pathway_name(signature_or_pathway, 34)]
fg_ord2 <- lodo_fg[dataset == "COVID19_EMTAB10026"][order(full_diff), pw_clean]
lodo_fg[, pw_clean := factor(pw_clean, levels = fg_ord2)]

p4b <- ggplot(lodo_fg, aes(y = pw_clean, color = ds_lbl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.35) +
  geom_errorbar(aes(xmin = lodo_min_diff, xmax = lodo_max_diff), width = 0.28, linewidth = 0.75, orientation = "y") +
  geom_point(aes(x = lodo_median_diff), shape = 1, size = 2.3, stroke = 0.9) +
  geom_point(aes(x = full_diff), shape = 16, size = 2.4) +
  geom_text(
    aes(x = lodo_max_diff, label = fifelse(n_sign_flips > 0, sprintf(" %d flips", n_sign_flips), "")),
    hjust = 0, size = 2.5, color = "#B91C1C", show.legend = FALSE
  ) +
  scale_color_manual(values = c("COVID-19 (104 LODO folds)" = "#C0392B", "MS Primary (22 LODO folds)" = "#8E44AD")) +
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.25))) +
  facet_wrap(~ ds_lbl, scales = "free_x") +
  labs(
    title = "B. Targeted LODO Stability: Prioritized fgsea Pathways",
    subtitle = "0 sign flips for top divergent IFN/OXPHOS/Antigen-Processing & shared E2F_TARGETS",
    x = "fgsea Normalized Enrichment Score (NES)", y = NULL, color = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "none")

# Panel C: Multi-level concordance (UCell donor median diff vs Pseudobulk fgsea NES)
conc_df <- copy(m3c_vs_pb[!is.na(pseudobulk_nes) & !is.na(ucell_diff_median)])
conc_df[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (All PBMC + 6 Cell Types)", "MS Primary (All PBMC + 6 Cell Types)")]
conc_df[, level_lbl := fifelse(cell_type_or_bulk == "All_PBMC", "Whole PBMC", cell_labels[cell_type_or_bulk])]
conc_df[, sig_lbl := gsub("_", " ", signature_name)]

p4c <- ggplot(conc_df, aes(x = pseudobulk_nes, y = ucell_diff_median, color = sig_lbl, shape = cell_type_or_bulk == "All_PBMC")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.35) +
  geom_point(size = 2.6, alpha = 0.9) +
  geom_text_repel(
    data = conc_df[abs(pseudobulk_nes) > 2.2 | abs(ucell_diff_median) > 0.025],
    aes(label = paste0(level_lbl, ": ", sig_lbl)),
    size = 2.2, max.overlaps = 12, show.legend = FALSE, color = "#0F172A"
  ) +
  scale_color_brewer(palette = "Dark2") +
  scale_shape_manual(values = c("TRUE" = 17, "FALSE" = 16), labels = c("TRUE" = "All PBMC", "FALSE" = "Cell Type")) +
  facet_wrap(~ ds_lbl, scales = "free") +
  labs(
    title = "C. Multi-Level Concordance: Donor-Aggregated UCell vs Pseudobulk fgsea NES",
    subtitle = "COVID-19 IFN/Antigen axes show consistent positive concordance; MS shows weak/divergent shifts",
    x = "Pseudobulk fgsea NES", y = "Donor-Aggregated UCell Diff (Case - Ctrl)",
    color = "Signature Axis", shape = "Level"
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

fig4 <- (p4a | p4b) / p4c +
  plot_layout(heights = c(1.0, 1.05)) +
  plot_annotation(
    title = "Figure 4. Prioritized Signature Leave-One-Donor-Out (LODO) Stability and Multi-Level Concordance",
    subtitle = "104 COVID-19 and 22 MS primary LODO folds across singscore, fgsea, and donor-aggregated UCell",
    caption = "Near-zero signals (e.g., COVID Inflammatory singscore, MS IFN_gamma singscore) exhibit expected sign flips; strong signals show 0 flips.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "#475569"),
      plot.caption = element_text(size = 8.5, color = "#64748B")
    )
  )
save_pub_figure(fig4, file.path(fig_main_dir, "fig4_lodo_pathway_concordance"), width = 16, height = 11)

# ==============================================================================
# FIGURE 5: Cross-Cohort Immune Cell Annotation Transfer and Cellular Signature Heterogeneity
# ==============================================================================
message("[M5] Building Figure 5...")

m3b_ref_umap <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "covid_ref_to_ms_ref_umap.tsv.gz"))
m3b_qry_proj <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3b", "covid_ref_to_ms_query_projected.tsv.gz"))
m3b_ref_umap[, canonical_cell_type := factor(canonical_cell_type, levels = cell_levels[1:6])]
m3b_qry_proj[, predicted_ge_0.50 := factor(predicted_ge_0.50, levels = c(cell_levels[1:6], "rejected_unassigned"))]

proj_pal <- c(cell_pal[1:6], rejected_unassigned = "#111827")
proj_lbls <- c(cell_labels[1:6], rejected_unassigned = "Rejected (<0.50)")

m3b_ref_plot <- if (nrow(m3b_ref_umap) > 5000L) m3b_ref_umap[sample(.N, 5000L)] else m3b_ref_umap
m3b_qry_plot <- if (nrow(m3b_qry_proj) > 6000L) m3b_qry_proj[sample(.N, 6000L)] else m3b_qry_proj

p5a <- ggplot() +
  geom_point(data = m3b_ref_plot, aes(x = umap_1, y = umap_2), color = "#E2E8F0", size = 0.22, alpha = 0.5) +
  geom_point(data = m3b_qry_plot, aes(x = ref_umap_1, y = ref_umap_2, color = predicted_ge_0.50), size = 0.28, alpha = 0.65) +
  scale_color_manual(values = proj_pal, labels = proj_lbls) +
  guides(color = guide_legend(override.aes = list(size = 2.6, alpha = 1))) +
  labs(
    title = "A. Seurat v5 MapQuery: MS Projected onto COVID CTRL Ref",
    subtitle = "Fixed COVID CTRL UMAP (grey); 6,000 of 28,700 MS query cells (labels withheld)",
    x = "Ref UMAP 1", y = "Ref UMAP 2", color = "Transferred Label"
  ) +
  theme_pub(8.5)

# Panel B: Bidirectional Row-Normalized Confusion Heatmaps (matched_6pop, score_ge_0.50)
conf_p <- copy(m3b_conf[query_subset == "matched_6pop" & threshold_applied == "score_ge_0.50"])
conf_p[, dir_lbl := fifelse(direction == "covid_ref_to_ms",
                            "COVID Ref -> MS Query (Acc Agr: 94.1%)",
                            "MS HI2 Ref -> COVID Query (Acc Agr: 94.7%)")]
conf_p[, true_cell_type := factor(true_cell_type, levels = rev(cell_levels[1:6]))]
conf_p[, predicted_cell_type := factor(predicted_cell_type, levels = c(cell_levels[1:6], "rejected_unassigned"))]

p5b <- ggplot(conf_p, aes(x = predicted_cell_type, y = true_cell_type, fill = row_prop)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = fifelse(row_prop >= 0.01, sprintf("%.2f", row_prop), "")), size = 2.3, color = fifelse(conf_p$row_prop > 0.5, "white", "#0F172A")) +
  scale_fill_gradient(low = "#F8FAFC", high = "#1D4ED8", limits = c(0, 1)) +
  scale_x_discrete(labels = proj_lbls) +
  scale_y_discrete(labels = cell_labels[1:6]) +
  facet_wrap(~ dir_lbl, ncol = 1) +
  labs(
    title = "B. Bidirectional Label-Transfer Agreement (score >= 0.50)",
    subtitle = "Balanced accuracy: 0.933 (COVID->MS) & 0.929 (MS->COVID); matched 6 pops",
    x = "Predicted Label", y = "Withheld Author Label", fill = "Row Prop"
  ) +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# Panel C: Donor-Level Prediction Confidence by cohort_subset & Disease Status
dn_perf <- copy(m3b_donor)
dn_perf[, stratum := fifelse(cohort_subset == "MS2_vs_HI2", "MS Primary\n(MS2 vs HI2)",
                      fifelse(cohort_subset == "MS1_vs_HI1", "MS Secondary\n(MS1 vs HI1)",
                              "COVID Reverse\n(COVID vs CTRL)"))]
dn_perf[, stratum := factor(stratum, levels = c("MS Primary\n(MS2 vs HI2)", "MS Secondary\n(MS1 vs HI1)", "COVID Reverse\n(COVID vs CTRL)"))]
dn_perf[, group := factor(group, levels = c("HI2", "MS2", "HI1", "MS1", "CTRL", "COVID"))]

p5c <- ggplot(dn_perf, aes(x = group, y = median_pred_score, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.78, width = 0.6) +
  geom_jitter(width = 0.15, size = 1.1, alpha = 0.75, color = "#1E293B") +
  scale_fill_manual(values = group_pal) +
  facet_wrap(~ stratum, scales = "free_x") +
  labs(
    title = "C. Donor Mapping Confidence (All FDR > 0.36)",
    subtitle = "Raw Seurat score != calibrated probability; no disease-vs-ctrl confidence drop",
    x = NULL, y = "Donor Median Prediction Score", fill = "Group"
  ) +
  theme_pub(8.5) +
  theme(legend.position = "none")

# Panel D: UCell Cell-Type-by-Signature Heatmap (Primary cohorts)
uc_hm <- copy(m3c_ct_sum[cohort_arm == "primary"])
uc_hm[, ds_grp := paste0(fifelse(dataset == "COVID19_EMTAB10026", "COVID: ", "MS: "), group)]
uc_hm[, ds_grp := factor(ds_grp, levels = c("COVID: CTRL", "COVID: COVID", "MS: HI2", "MS: MS2"))]
uc_hm[, cell_type := factor(cell_type, levels = rev(c("All_PBMC", cell_levels)))]
sig_short <- c(
  Type_I_IFN = "Type I IFN",
  Type_II_IFN = "Type II IFN",
  Inflammatory = "Inflam",
  Antigen_Presentation = "Ag Pres",
  Cytotoxicity = "Cytotox",
  Immune_Regulatory = "Imm Reg"
)
uc_hm[, sig_lbl := factor(sig_short[signature_name], levels = sig_short)]

p5d <- ggplot(uc_hm, aes(x = sig_lbl, y = cell_type, fill = mean_ucell)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", mean_ucell)), size = 1.75, color = fifelse(uc_hm$mean_ucell > 0.25, "white", "#0F172A")) +
  scale_fill_gradient(low = "#FFFBEB", high = "#B45309") +
  scale_y_discrete(labels = c(All_PBMC = "All PBMC", cell_labels)) +
  facet_wrap(~ ds_grp, nrow = 1) +
  labs(
    title = "D. Single-Cell UCell Mean Scores Across Cell Types & Primary Groups",
    subtitle = "6 prespecified axes on shared HGNC universe (maxRank=1500); transcriptional score != direct immune function",
    x = NULL, y = NULL, fill = "Mean UCell"
  ) +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# Panel E: Representative UCell UMAP Feature Plots (Type I IFN & Cytotoxicity)
cov_uc_umap <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3c", "covid_umap_ucell.tsv.gz"))
ms_uc_umap <- read_gz_tsv(file.path(scratch_root, "intermediates", "m3c", "ms_umap_ucell.tsv.gz"))
ms_uc_umap <- ms_uc_umap[group %in% c("MS2", "HI2")]
if (nrow(cov_uc_umap) > 6000L) cov_uc_umap <- cov_uc_umap[sample(.N, 6000L)]
if (nrow(ms_uc_umap) > 6000L) ms_uc_umap <- ms_uc_umap[sample(.N, 6000L)]

uc_feat <- rbind(
  melt(cov_uc_umap[, .(umap_1 = author_umap_1, umap_2 = author_umap_2, dataset = "COVID-19", Type_I_IFN, Cytotoxicity)],
       id.vars = c("umap_1", "umap_2", "dataset"), variable.name = "signature", value.name = "score"),
  melt(ms_uc_umap[, .(umap_1, umap_2, dataset = "MS (Primary)", Type_I_IFN, Cytotoxicity)],
       id.vars = c("umap_1", "umap_2", "dataset"), variable.name = "signature", value.name = "score")
)
uc_feat[, sig_lbl := fifelse(signature == "Type_I_IFN", "Type I IFN", "Cytotoxicity")]

p5e <- ggplot(uc_feat, aes(x = umap_1, y = umap_2, color = score)) +
  geom_point(size = 0.22, alpha = 0.6) +
  scale_color_gradientn(colors = c("#E2E8F0", "#FDE047", "#EA580C", "#7C2D12"), limits = c(0, 0.55), oob = squish) +
  facet_grid(sig_lbl ~ dataset, scales = "free") +
  labs(
    title = "E. Representative UCell Feature UMAPs",
    subtitle = "Myeloid/ISG Type I IFN & NK/CD8 Cytotoxicity spatial localization",
    x = "UMAP 1", y = "UMAP 2", color = "UCell"
  ) +
  theme_pub(8.5)

# Panel F: MetaNeighbor AUROC Cross-Dataset Similarity Heatmap (M3D Completed)
mn_df <- copy(m3d_auroc)
mn_df[, cov_ct := sub("^COVID19_EMTAB10026\\|", "", ref_dataset_cell_type)]
mn_df[, ms_ct := sub("^MS_GSE144744\\|", "", query_dataset_cell_type)]
mn_df[, cov_ct := factor(cov_ct, levels = rev(cell_levels[1:6]))]
mn_df[, ms_ct := factor(ms_ct, levels = cell_levels[1:6])]

p5f <- ggplot(mn_df, aes(x = ms_ct, y = cov_ct, fill = auroc)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", auroc)), size = 2.5, color = fifelse(mn_df$auroc > 0.65, "white", "#0F172A")) +
  scale_fill_gradient2(low = "#2C7FB8", mid = "#F8FAFC", high = "#991B1B", midpoint = 0.5, limits = c(0, 1)) +
  scale_x_discrete(labels = cell_labels[1:6]) +
  scale_y_discrete(labels = cell_labels[1:6]) +
  labs(
    title = "F. M3D MetaNeighbor Cross-Cohort AUROC",
    subtitle = "2,838 recurrent HVGs (COVID CTRL vs MS HI2); matched diagonal 0.907-1.000",
    x = "MS HI2 Cell Type", y = "COVID CTRL Cell Type", fill = "AUROC"
  ) +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

fig5 <- (p5a | p5b | p5c) / (p5d | p5e | p5f) +
  plot_layout(heights = c(1.05, 1.05), widths = c(1.0, 1.05, 0.95)) +
  plot_annotation(
    title = "Cross-Cohort Immune Cell Annotation Transfer and Cellular Signature Heterogeneity",
    subtitle = "Figure 5. M3B Bidirectional Seurat v5 Reference Mapping, M3C Donor-Independent UCell Scoring, and M3D MetaNeighbor Replicability",
    caption = "Query author labels withheld during M3B mapping/sampling. Transferred labels are supplementary only; primary DE/CLR use raw counts & author labels.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9.5, color = "#475569"),
      plot.caption = element_text(size = 8.5, color = "#64748B")
    )
  )
save_pub_figure(fig5, file.path(fig_main_dir, "fig5_cross_cohort_mapping_ucell"), width = 18, height = 12)

# ==============================================================================
# SUPPLEMENTARY FIGURES (Hierarchical: figures/supplementary/<topic>/)
# ==============================================================================
message("[M5] Building Supplementary Figures...")

# 1. qc/supp_qc_pseudobulk_conservation
pb_plot <- copy(pb_cons)
pb_plot[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (n=104)", "MS Primary (n=22)")]
ps1a <- ggplot(pb_plot, aes(x = raw_cell_umi_sum / 1e6, y = pseudobulk_umi_sum / 1e6, color = ds_lbl)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#475569") +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_manual(values = c("COVID-19 (n=104)" = "#C0392B", "MS Primary (n=22)" = "#8E44AD")) +
  labs(
    title = "A. Exact Pseudobulk UMI Sum Conservation (diff = 0 for all 126 donors)",
    x = "Sum of Raw Single-Cell UMIs (Millions)", y = "Whole-PBMC Pseudobulk Sum (Millions)", color = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

ps1b <- ggplot(pb_plot, aes(x = n_cells, y = raw_cell_umi_sum / 1e6, color = ds_lbl)) +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_manual(values = c("COVID-19 (n=104)" = "#C0392B", "MS Primary (n=22)" = "#8E44AD")) +
  labs(
    title = "B. Donor Library Depth vs Qualifying Cell Count",
    x = "Qualifying PBMC Cells per Donor", y = "Total Raw UMIs (Millions)", color = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

supp_qc <- (ps1a | ps1b) + plot_annotation(title = "Supplementary QC: Pseudobulk Sum Conservation & Donor Library Depth")
save_pub_figure(supp_qc, file.path(fig_supp_dir, "qc", "supp_qc_pseudobulk_conservation"), width = 12, height = 5.5)

# 2. whole_pbmc/supp_whole_pbmc_singscore_distributions
ss_all <- rbind(m1_ss_cov, m1_ss_ms)
ss_all[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")]
ss_all[, group := factor(group, levels = c("CTRL", "COVID", "HI2", "MS2"))]
supp_ss_p <- ggplot(ss_all, aes(x = group, y = TotalScore, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 0.7, alpha = 0.6) +
  scale_fill_manual(values = group_pal) +
  facet_grid(ds_lbl ~ signature_name, scales = "free") +
  labs(
    title = "Supplementary Whole-PBMC: Donor-Level singscore Distributions (10 Prespecified Signatures)",
    subtitle = "Each point is one biological donor (edgeR logCPM input); Wilcoxon rank-sum tests in Figure 1E",
    x = NULL, y = "singscore TotalScore", fill = "Group"
  ) +
  theme_pub(8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
save_pub_figure(supp_ss_p, file.path(fig_supp_dir, "whole_pbmc", "supp_whole_pbmc_singscore_distributions"), width = 16, height = 6.5)

# 3. single_cell/supp_sc_celltype_eligibility_markers
el_p <- copy(m2_elig)
el_p[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19", "MS Primary")]
el_p[, cell_type := factor(cell_type, levels = rev(cell_levels[1:6]))]
el_long <- melt(el_p, id.vars = c("ds_lbl", "cell_type", "median_cells_per_donor"),
                measure.vars = c("n_cases_eligible", "n_ctrls_eligible"),
                variable.name = "arm", value.name = "n_eligible")
el_long[, arm := fifelse(arm == "n_cases_eligible", "Cases (>=30 cells)", "Controls (>=30 cells)")]

ps3a <- ggplot(el_long, aes(x = n_eligible, y = cell_type, fill = arm)) +
  geom_col(position = position_dodge(0.7), width = 0.65) +
  geom_vline(xintercept = 5, linetype = "dashed", color = "#B91C1C") +
  scale_fill_manual(values = c("Cases (>=30 cells)" = "#2563EB", "Controls (>=30 cells)" = "#64748B")) +
  scale_y_discrete(labels = cell_labels[1:6]) +
  facet_wrap(~ ds_lbl, scales = "free_x") +
  labs(
    title = "A. Eligible Donor Counts (>=30 cells/donor-cell-type; threshold >=5 donors/group)",
    x = "Eligible Donors (n)", y = NULL, fill = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

ps3b <- ggplot(el_p, aes(x = median_cells_per_donor, y = cell_type, fill = ds_lbl)) +
  geom_col(position = position_dodge(0.7), width = 0.65) +
  scale_fill_manual(values = c("COVID-19" = "#C0392B", "MS Primary" = "#8E44AD")) +
  scale_y_discrete(labels = cell_labels[1:6]) +
  labs(
    title = "B. Median Qualifying Cells per Eligible Donor",
    x = "Median Cells / Donor", y = NULL, fill = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

supp_sc <- (ps3a | ps3b) + plot_annotation(title = "Supplementary Single-Cell: Cell-Type Pseudobulk Coverage & Eligibility")
save_pub_figure(supp_sc, file.path(fig_supp_dir, "single_cell", "supp_sc_celltype_eligibility_markers"), width = 14, height = 5.5)

# 4. reference_mapping/supp_m3b_bidirectional_metrics_confusion
pct_sub <- copy(m3b_per_ct[query_subset == "matched_6pop"])
pct_sub[, dir_lbl := fifelse(direction == "covid_ref_to_ms", "COVID Ref -> MS Query", "MS HI2 Ref -> COVID Query")]
pct_sub[, cell_type := factor(cell_type, levels = cell_levels[1:6])]

ps4a <- ggplot(pct_sub, aes(x = cell_type, y = f1, fill = dir_lbl)) +
  geom_col(position = position_dodge(0.7), width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", f1)), position = position_dodge(0.7), vjust = -0.35, size = 2.6) +
  scale_fill_manual(values = c("COVID Ref -> MS Query" = "#1D4ED8", "MS HI2 Ref -> COVID Query" = "#0F766E")) +
  scale_x_discrete(labels = cell_labels[1:6]) +
  scale_y_continuous(limits = c(0, 1.08)) +
  labs(
    title = "A. Per-Cell-Type F1 Score (Matched 6 Pops, score >= 0.50)",
    x = NULL, y = "F1 Score", fill = NULL
  ) +
  theme_pub(9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")

# Other_PBMC unmatched projection breakdown
other_conf <- copy(m3b_conf[query_subset == "unmatched_other_pbmc" & threshold_applied == "score_ge_0.50"])
other_conf[, dir_lbl := fifelse(direction == "covid_ref_to_ms", "MS Other_PBMC -> COVID Ref", "COVID Other_PBMC -> MS Ref")]
other_conf[, predicted_cell_type := factor(predicted_cell_type, levels = c(cell_levels[1:6], "rejected_unassigned"))]

ps4b <- ggplot(other_conf, aes(x = predicted_cell_type, y = row_prop, fill = dir_lbl)) +
  geom_col(position = position_dodge(0.7), width = 0.65) +
  scale_fill_manual(values = c("MS Other_PBMC -> COVID Ref" = "#1D4ED8", "COVID Other_PBMC -> MS Ref" = "#0F766E")) +
  scale_x_discrete(labels = proj_lbls) +
  labs(
    title = "B. Unmatched Query Other_PBMC Fate (Out-of-Reference Behavior)",
    subtitle = "Demonstrates high confidence can still assign unmatched populations to nearest ref class",
    x = "Assigned Reference Label", y = "Proportion of Other_PBMC Cells", fill = NULL
  ) +
  theme_pub(9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")

ho_p <- copy(m3b_heldout)
ho_p[, label := sprintf("%s\n(thr=%.1f)", ifelse(direction == "covid_ref_to_ms", "COVID CTRL", "MS HI2"), rejection_threshold)]
ps4c <- ggplot(ho_p, aes(x = label, y = overall_agreement_accepted)) +
  geom_col(fill = "#334155", width = 0.55) +
  geom_text(aes(label = sprintf("Agr=%.3f\nCov=%.3f", overall_agreement_accepted, coverage_rate)), vjust = -0.25, size = 2.6) +
  scale_y_continuous(limits = c(0, 1.12)) +
  labs(
    title = "C. Held-Out Reference Donor Benchmark",
    x = NULL, y = "Accepted Agreement"
  ) +
  theme_pub(9) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

supp_m3b <- (ps4a | ps4b | ps4c) +
  plot_layout(widths = c(1.1, 1.1, 0.8)) +
  plot_annotation(title = "Supplementary M3B: Bidirectional Per-Cell-Type F1, Unmatched Other_PBMC Behavior, and Held-Out Benchmark")
save_pub_figure(supp_m3b, file.path(fig_supp_dir, "reference_mapping", "supp_m3b_bidirectional_metrics_confusion"), width = 16, height = 5.8)

# 5. ucell/supp_m3c_ucell_donor_celltype_tests
uc_t <- copy(m3c_tests)
uc_t[, ds_lbl := fifelse(dataset == "COVID19_EMTAB10026", "COVID-19 (81 vs 23)", "MS Primary (11 vs 11)")]
uc_t[, cell_type := factor(cell_type, levels = rev(c("All_PBMC", cell_levels[1:6])))]
uc_t[, sig_lbl := gsub("_", " ", signature_name)]
uc_t[, star := fifelse(
  is.na(wilcox_fdr), "",
  fifelse(wilcox_fdr < 0.001, "***", fifelse(wilcox_fdr < 0.01, "**", fifelse(wilcox_fdr < 0.05, "*", "")))
)]

supp_uc_p <- ggplot(uc_t, aes(x = sig_lbl, y = cell_type, fill = diff_median)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f%s", diff_median, star)), size = 2.6, color = "#0F172A") +
  scale_fill_gradient2(low = "#2C7FB8", mid = "#F8FAFC", high = "#C0392B", midpoint = 0) +
  scale_y_discrete(labels = c(All_PBMC = "All PBMC", cell_labels[1:6])) +
  facet_wrap(~ ds_lbl) +
  labs(
    title = "Supplementary M3C: Donor-Level UCell Case-vs-Control Median Differences",
    subtitle = "Tests treat biological donors as independent replicates (* FDR<0.05, ** <0.01, *** <0.001)",
    x = NULL, y = NULL, fill = "Median Diff"
  ) +
  theme_pub(9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pub_figure(supp_uc_p, file.path(fig_supp_dir, "ucell", "supp_m3c_ucell_donor_celltype_tests"), width = 14, height = 6)

# 6. cross_disease/supp_m4_cross_disease_celltype_fgsea
ct_fg_cmp <- merge(
  m2_fg_cov[universe_scope == "common_celltype_universe", .(cell_type, pathway_id, NES_covid = NES, padj_covid = padj)],
  m2_fg_ms[universe_scope == "common_celltype_universe", .(cell_type, pathway_id, NES_ms = NES, padj_ms = padj)],
  by = c("cell_type", "pathway_id")
)
ct_fg_cmp[, cell_type := factor(cell_type, levels = cell_levels[1:6])]
ct_fg_cmp[, sig_status := fifelse(padj_covid < 0.05 & padj_ms < 0.05 & sign(NES_covid) == sign(NES_ms), "supported_shared",
                           fifelse(padj_covid < 0.05 & padj_ms < 0.05 & sign(NES_covid) != sign(NES_ms), "supported_divergent",
                           fifelse(padj_covid < 0.05 | padj_ms < 0.05, "condition_enriched_candidate", "unresolved")))]
ct_fg_cmp[, sig_status := factor(sig_status, levels = names(cat_pal))]

supp_cd_ct <- ggplot(ct_fg_cmp, aes(x = NES_covid, y = NES_ms, color = sig_status)) +
  geom_hline(yintercept = 0, color = "#94A3B8", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.3) +
  geom_point(size = 1.7, alpha = 0.85) +
  scale_color_manual(values = cat_pal, labels = cat_labels, drop = FALSE) +
  facet_wrap(~ cell_type, labeller = labeller(cell_type = cell_labels)) +
  labs(
    title = "Supplementary Cross-Disease: Cell-Type Common-Universe fgsea NES Concordance",
    subtitle = "Each facet intersects filterByExpr-passing HGNC genes for that cell type across COVID-19 & MS",
    x = "COVID-19 Cell-Type fgsea NES", y = "MS Primary Cell-Type fgsea NES", color = "4-Way Category"
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")
save_pub_figure(supp_cd_ct, file.path(fig_supp_dir, "cross_disease", "supp_m4_cross_disease_celltype_fgsea"), width = 14, height = 8.5)

# 7. robustness/supp_m4_sensitivity_logfc_correlations
sens_files <- list(
  list(id = "COVID Unadj vs Adj", f = "covid_unadjusted_vs_primary_adjusted_de.tsv", ref = "covid"),
  list(id = "COVID Female-Only", f = "covid_female_only_de.tsv", ref = "covid"),
  list(id = "COVID Mild/Mod vs CTRL", f = "covid_severity_mild_moderate_vs_ctrl_de.tsv", ref = "covid"),
  list(id = "COVID Severe/Crit vs CTRL", f = "covid_severity_severe_critical_vs_ctrl_de.tsv", ref = "covid"),
  list(id = "MS2 Unadj vs Adj", f = "ms_primary_unadjusted_vs_adjusted_de.tsv", ref = "ms"),
  list(id = "MS1+MS2 vs HI1+HI2", f = "ms_combined_ms1_ms2_vs_hi1_hi2_de.tsv", ref = "ms")
)
sens_pts <- rbindlist(lapply(sens_files, function(x) {
  s_dt <- fread(file.path(scratch_root, "intermediates", "m4", x$f))
  p_dt <- if (x$ref == "covid") m1_de_cov else m1_de_ms
  m <- merge(p_dt[, .(gene_symbol, logFC_primary = logFC)], s_dt[, .(gene_symbol, logFC_sens = logFC)], by = "gene_symbol")
  m[, panel := sprintf("%s (rho=%.3f)", x$id, cor(logFC_primary, logFC_sens, method = "spearman"))]
  m
}))

supp_rob <- ggplot(sens_pts, aes(x = logFC_primary, y = logFC_sens)) +
  geom_bin2d(bins = 55) +
  geom_hline(yintercept = 0, color = "#94A3B8", linewidth = 0.25) +
  geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.25) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#DC2626", linewidth = 0.4) +
  scale_fill_gradient(low = "#CBD5E1", high = "#1E293B", trans = "log10") +
  facet_wrap(~ panel, scales = "free") +
  labs(
    title = "Supplementary Robustness: Sensitivity Analyses logFC vs Primary Models",
    subtitle = "2D gene density across adjusted vs unadjusted, MS1+MS2 combined (MS1 prev. treated), female-only COVID, and COVID severity",
    x = "Primary Model logFC", y = "Sensitivity Model logFC", fill = "Genes"
  ) +
  theme_pub(8.5)
save_pub_figure(supp_rob, file.path(fig_supp_dir, "robustness", "supp_m4_sensitivity_logfc_correlations"), width = 14, height = 8.5)

message("[M5] All main and supplementary figures generated successfully.")
