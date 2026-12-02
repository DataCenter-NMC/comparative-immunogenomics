# Unified Nature-family publication plotting theme, colorblind-safe palettes,
# pathway label formatter, and vector/raster export helpers.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

# Locked colorblind-safe palettes used uniformly across ALL main & supplementary figures
PAL_DISEASE <- c(
  "COVID"        = "#C43E2F",
  "COVID-19"     = "#C43E2F",
  "CTRL"         = "#4B78A8",
  "COVID CTRL"   = "#4B78A8",
  "MS2"          = "#6B4C9A",
  "MS Primary"   = "#6B4C9A",
  "HI2"          = "#3A9679",
  "MS HI2"       = "#3A9679",
  "MS1"          = "#D18A27",
  "HI1"          = "#7EB09B"
)

PAL_ROLE <- c(
  "Primary Cohort"       = "#2B5B84",
  "Secondary Sensitivity"= "#D18A27",
  "Excluded"             = "#CBD5E1"
)

PAL_CELLTYPE <- c(
  "CD4 T"             = "#2B6CB0",
  "CD8 T"             = "#63B3ED",
  "B cell"            = "#2F855A",
  "NK cell"           = "#B83280",
  "Classical Mono"    = "#DD6B20",
  "Nonclassical Mono" = "#9C4221",
  "Other PBMC"        = "#94A3B8",
  "Rejected (<0.50)"  = "#1E293B"
)

PAL_4WAY <- c(
  "Shared (same dir.)"          = "#1B7F6E",
  "Opposite-dir. sig."          = "#C84B31",
  "Sig. in one cohort only"     = "#3B75AF",
  "Unresolved (NS in both)"     = "#CBD5E1"
)

PAL_CAMERA_STATUS <- c(
  "Concordant (fgsea + CAMERA)" = "#1B7F6E",
  "fgsea only (method-dep.)"    = "#D18A27",
  "CAMERA only"                 = "#2B6CB0",
  "NS in both"                  = "#CBD5E1"
)

CELLTYPE_ORDER <- c(
  "CD4 T", "CD8 T", "B cell", "NK cell",
  "Classical Mono", "Nonclassical Mono", "Other PBMC"
)

CELLTYPE_SHORT_MAP <- c(
  "CD4_T"             = "CD4 T",
  "CD8_T"             = "CD8 T",
  "B"                 = "B cell",
  "NK"                = "NK cell",
  "Classical_Mono"    = "Classical Mono",
  "Nonclassical_Mono" = "Nonclassical Mono",
  "Other_PBMC"        = "Other PBMC",
  "All_PBMC"          = "All PBMC",
  "Whole_PBMC"        = "Whole PBMC",
  "rejected_unassigned" = "Rejected (<0.50)"
)

format_celltype <- function(x) {
  out <- unname(CELLTYPE_SHORT_MAP[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

# Clean, concise, non-truncated pathway display names (no ugly "...")
PATHWAY_DISPLAY_MAP <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE"                                    = "IFN-alpha response (H)",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE"                                    = "IFN-gamma response (H)",
  "HALLMARK_INFLAMMATORY_RESPONSE"                                        = "Inflammatory response (H)",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB"                                      = "TNF / NF-kB signaling (H)",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING"                                      = "IL-6 / JAK / STAT3 (H)",
  "HALLMARK_E2F_TARGETS"                                                  = "E2F targets (H)",
  "HALLMARK_G2M_CHECKPOINT"                                               = "G2M checkpoint (H)",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION"                                    = "Oxidative phosphorylation (H)",
  "HALLMARK_MYC_TARGETS_V1"                                               = "MYC targets v1 (H)",
  "HALLMARK_MYC_TARGETS_V2"                                               = "MYC targets v2 (H)",
  "HALLMARK_MTORC1_SIGNALING"                                             = "mTORC1 signaling (H)",
  "HALLMARK_COMPLEMENT"                                                   = "Complement (H)",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE"                                    = "Unfolded protein response (H)",
  "HALLMARK_SPERMATOGENESIS"                                              = "Spermatogenesis set* (H)",
  "HALLMARK_FATTY_ACID_METABOLISM"                                        = "Fatty acid metabolism (H)",
  "HALLMARK_ADIPOGENESIS"                                                 = "Adipogenesis (H)",
  "HALLMARK_GLYCOLYSIS"                                                   = "Glycolysis (H)",
  "HALLMARK_DNA_REPAIR"                                                   = "DNA repair (H)",
  "HALLMARK_APOPTOSIS"                                                    = "Apoptosis (H)",
  "HALLMARK_IL2_STAT5_SIGNALING"                                          = "IL-2 / STAT5 signaling (H)",
  "HALLMARK_HYPOXIA"                                                      = "Hypoxia (H)",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY"                              = "ROS pathway (H)",
  "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION"                        = "Ag cross-presentation (R)",
  "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION"                            = "MHC class II presentation (R)",
  "REACTOME_ANTIGEN_PROCESSING_UB_ATP_INDEPENDENT_PROTEASOMAL_DEGRADATION"= "Proteasomal Ag processing (R)",
  "REACTOME_ANTIGEN_PROCESSING_UBIQUITINATION_PROTEASOME_DEGRADATION"     = "Ub-proteasome Ag proc. (R)",
  "REACTOME_INTERFERON_SIGNALING"                                         = "Interferon signaling (R)",
  "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING"                              = "IFN-alpha/beta signaling (R)",
  "REACTOME_INTERFERON_GAMMA_SIGNALING"                                   = "IFN-gamma signaling (R)",
  "REACTOME_NEUTROPHIL_DEGRANULATION"                                     = "Neutrophil degranulation (R)",
  "REACTOME_SIGNALING_BY_INTERLEUKINS"                                    = "Interleukin signaling (R)",
  "REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR"                         = "BCR signaling (R)",
  "REACTOME_TCR_SIGNALING"                                                = "TCR signaling (R)",
  "REACTOME_TOLL_LIKE_RECEPTOR_CASCADES"                                  = "TLR cascades (R)",
  "REACTOME_TNFR2_NON_CANONICAL_NF_KB_PATHWAY"                            = "TNFR2 non-canon. NF-kB (R)",
  "REACTOME_COMPLEMENT_CASCADE"                                           = "Complement cascade (R)"
)

clean_pathway_label <- function(x) {
  x_chr <- as.character(x)
  mapped <- unname(PATHWAY_DISPLAY_MAP[x_chr])
  fallback <- gsub("^HALLMARK_", "", x_chr)
  fallback <- gsub("^REACTOME_", "", fallback)
  fallback <- gsub("_", " ", fallback)
  fallback <- paste0(toupper(substr(tolower(fallback), 1, 1)), substr(tolower(fallback), 2, nchar(fallback)))
  suffix <- ifelse(grepl("^HALLMARK_", x_chr), " (H)", ifelse(grepl("^REACTOME_", x_chr), " (R)", ""))
  ifelse(is.na(mapped), paste0(fallback, suffix), mapped)
}

SIGNATURE_DISPLAY_MAP <- c(
  "Type_I_IFN"           = "Type I IFN",
  "Type_II_IFN"          = "Type II IFN",
  "IFN_alpha"            = "IFN-alpha",
  "IFN_gamma"            = "IFN-gamma",
  "Inflammatory"         = "Inflammatory",
  "TNF_NFkB"             = "TNF / NF-kB",
  "IL6_JAK_STAT3"        = "IL-6 / JAK / STAT3",
  "Antigen_Presentation" = "Ag presentation",
  "Complement"           = "Complement",
  "T_Cell_Activation"    = "T-cell activation",
  "B_Cell_Signaling"     = "B-cell signaling",
  "Cytotoxicity"         = "Cytotoxicity",
  "Immune_Regulatory"    = "Immune regulatory"
)

format_signature <- function(x) {
  out <- unname(SIGNATURE_DISPLAY_MAP[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

format_4way_label <- function(x) {
  mp <- c(
    "supported_shared"             = "Shared (same dir.)",
    "supported_divergent"          = "Opposite-dir. sig.",
    "condition_enriched_candidate" = "Sig. in one cohort only",
    "unresolved"                   = "Unresolved (NS in both)"
  )
  out <- unname(mp[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

theme_pub <- function(base_size = 8.2, base_family = "sans") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.major = element_line(color = "#E9EEF2", linewidth = 0.28),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "#334155", fill = NA, linewidth = 0.45),
      axis.line = element_blank(),
      axis.ticks = element_line(color = "#334155", linewidth = 0.35),
      axis.ticks.length = unit(2.2, "pt"),
      axis.text = element_text(color = "#1E293B", size = base_size - 0.7),
      axis.title = element_text(color = "#0F172A", size = base_size, face = "bold"),
      plot.title = element_text(color = "#0F172A", size = base_size + 0.8, face = "bold", margin = margin(b = 2)),
      plot.subtitle = element_text(color = "#475569", size = base_size - 0.9, margin = margin(b = 4)),
      strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.35),
      strip.text = element_text(color = "#0F172A", size = base_size - 0.4, face = "bold", margin = margin(2.5, 4, 2.5, 4)),
      legend.title = element_text(color = "#0F172A", size = base_size - 0.5, face = "bold"),
      legend.text = element_text(color = "#1E293B", size = base_size - 0.9),
      legend.key.size = unit(8.5, "pt"),
      legend.margin = margin(2, 2, 2, 2),
      legend.box.margin = margin(0, 0, 0, 0),
      plot.margin = margin(4, 5, 4, 4),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

theme_umap_pub <- function(base_size = 8.2) {
  theme_pub(base_size = base_size) +
    theme(
      panel.grid.major = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank()
    )
}

save_pub_figure <- function(plot_obj, out_stem, width, height, dpi = 300) {
  out_dir <- dirname(out_stem)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  pdf_path <- paste0(out_stem, ".pdf")
  svg_path <- paste0(out_stem, ".svg")
  png_path <- paste0(out_stem, ".png")

  grDevices::cairo_pdf(filename = pdf_path, width = width, height = height)
  print(plot_obj)
  grDevices::dev.off()

  grDevices::svg(filename = svg_path, width = width, height = height)
  print(plot_obj)
  grDevices::dev.off()

  grDevices::png(filename = png_path, width = width, height = height, units = "in", res = dpi, type = "cairo")
  print(plot_obj)
  grDevices::dev.off()

  message(sprintf("[plot_theme] Saved %s.{pdf,svg,png} (%.1fx%.1f in)", basename(out_stem), width, height))
}
