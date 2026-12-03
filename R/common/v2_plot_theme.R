# Shared V2 Nature-family publication plotting theme, palettes, and 1:1 7.40 in (188 mm) exports.
# Sources V1 R/common/plot_theme.R and preserves all V1 themes/palettes unchanged.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

.get_v2_plot_common_dir <- function() {
  repo_root <- Sys.getenv("REPO_ROOT", unset = "")
  if (nzchar(repo_root) && dir.exists(file.path(repo_root, "R", "common"))) {
    return(file.path(repo_root, "R", "common"))
  }
  cur <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (i in 0:4) {
    cand <- file.path(cur, "R", "common")
    if (dir.exists(cand) && file.exists(file.path(cand, "plot_theme.R"))) {
      return(cand)
    }
    parent <- dirname(cur)
    if (parent == cur) break
    cur <- parent
  }
  file.path(getwd(), "R", "common")
}

source(file.path(.get_v2_plot_common_dir(), "plot_theme.R"))

# Harmonious colorblind-safe V2 palettes
PAL_GSE137143 <- c(
  "RR"                     = "#8856A7",
  "RRMS (bulk)"            = "#8856A7",
  "Healthy control"        = "#2CA25F",
  "Healthy control (bulk)" = "#2CA25F",
  "CD4"                    = "#2B6CB0",
  "CD4 T (bulk)"           = "#2B6CB0",
  "CD8"                    = "#63B3ED",
  "CD8 T (bulk)"           = "#63B3ED",
  "CD14"                   = "#DD6B20",
  "CD14 Mono (bulk)"       = "#DD6B20"
)

PAL_CELLANOVA <- c(
  "uncorrected" = "#64748B",
  "Uncorrected" = "#64748B",
  "harmony"     = "#D18A27",
  "Harmony"     = "#D18A27",
  "cellanova"   = "#1B7F6E",
  "CellANOVA"   = "#1B7F6E"
)

PAL_5TIER <- c(
  "Tier_1_Independently_Corroborated"   = "#1B7F6E",
  "Tier 1: Independently corroborated"  = "#1B7F6E",
  "Tier_2_Donor_Level_Complementary"    = "#2B6CB0",
  "Tier 2: Donor-level complementary"   = "#2B6CB0",
  "Tier_3_Method_Dependent"             = "#D18A27",
  "Tier 3: Method-dependent"            = "#D18A27",
  "Tier_4_Preliminary"                  = "#7C3AED",
  "Tier 4: Preliminary"                 = "#7C3AED",
  "Tier_5_Unsupported_Inconclusive"     = "#94A3B8",
  "Tier 5: Unsupported / inconclusive"  = "#94A3B8"
)

# 1:1 display typography for 7.40 in (188 mm) full-width figures embedded at 100% scale:
#   axis.title = 9.5 pt | axis.text = 8.5 pt | headings/strips/legend.title = 10.5 pt
#   plot.tag = 12 pt bold | legend.text = 8.5 pt
theme_pub_v2 <- function(base_size = 9.5, base_family = "sans") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.major = element_line(color = "#E9EEF2", linewidth = 0.28),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "#334155", fill = NA, linewidth = 0.45),
      axis.line = element_blank(),
      axis.ticks = element_line(color = "#334155", linewidth = 0.35),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text = element_text(color = "#1E293B", size = 8.5),
      axis.title = element_text(color = "#0F172A", size = 9.5, face = "bold"),
      plot.title = element_text(color = "#0F172A", size = 10.0, face = "bold", margin = margin(b = 2)),
      plot.subtitle = element_text(color = "#475569", size = 8.2, margin = margin(b = 4)),
      plot.tag = element_text(color = "#0F172A", size = 12.0, face = "bold"),
      strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.35),
      strip.text = element_text(color = "#0F172A", size = 9.0, face = "bold", margin = margin(2.5, 4, 2.5, 4)),
      legend.title = element_text(color = "#0F172A", size = 8.8, face = "bold"),
      legend.text = element_text(color = "#1E293B", size = 8.0),
      legend.key.size = unit(9.0, "pt"),
      legend.margin = margin(1, 2, 1, 2),
      legend.box.margin = margin(0, 0, 0, 0),
      plot.margin = margin(3, 4, 3, 3),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

theme_umap_pub_v2 <- function(base_size = 9.5, base_family = "sans") {
  theme_pub_v2(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.major = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank()
    )
}

save_pub_figure_v2 <- function(plot_obj, out_stem, width = 7.40, height = 5.50, dpi = 400) {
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

  message(sprintf("[v2_plot_theme] Saved %s.{pdf,svg,png} (%.2fx%.2f in, %d DPI)", basename(out_stem), width, height, dpi))
}
