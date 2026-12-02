# Shared versioned gene-set definitions for M1 singscore, M1/M2 fgsea, and M3C UCell.
# Ensures identical definitions for shared axes (e.g. Antigen_Presentation, Cytotoxicity).

suppressPackageStartupMessages({
  library(msigdbr)
})

get_msigdb_version <- function() {
  paste0("msigdbr_", as.character(utils::packageVersion("msigdbr")))
}

fetch_msigdbr_df <- function(collection_code, subcollection_code = NULL) {
  fn_args <- names(formals(msigdbr::msigdbr))
  if ("collection" %in% fn_args) {
    df <- msigdbr::msigdbr(
      species = "Homo sapiens",
      collection = collection_code,
      subcollection = subcollection_code
    )
  } else {
    df <- msigdbr::msigdbr(
      species = "Homo sapiens",
      category = collection_code,
      subcategory = subcollection_code
    )
  }
  as.data.frame(df)
}

get_hallmark_list <- function() {
  df <- fetch_msigdbr_df("H", NULL)
  split(unique_per_gs <- df$gene_symbol, df$gs_name) |>
    lapply(function(g) unique(g[!is.na(g) & nzchar(g)]))
}

get_reactome_list <- function() {
  df <- fetch_msigdbr_df("C2", "CP:REACTOME")
  split(df$gene_symbol, df$gs_name) |>
    lapply(function(g) unique(g[!is.na(g) & nzchar(g)]))
}

# Exact 10 prespecified singscore signatures (PROTOCOL.md Part I §3.3)
get_prespecified_singscore_sets <- function() {
  h <- get_hallmark_list()
  r <- get_reactome_list()

  req_h <- c(
    "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_COMPLEMENT"
  )
  req_r <- c(
    "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
    "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
    "REACTOME_TCR_SIGNALING",
    "REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR"
  )
  miss_h <- setdiff(req_h, names(h))
  miss_r <- setdiff(req_r, names(r))
  if (length(miss_h) > 0L || length(miss_r) > 0L) {
    stop("Missing expected MSigDB gene sets: ", paste(c(miss_h, miss_r), collapse = ", "))
  }

  ag_pres <- unique(c(
    r[["REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION"]],
    r[["REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION"]]
  ))
  cyto <- c("PRF1", "GZMA", "GZMB", "GZMH", "GZMK", "GNLY", "NKG7", "FASLG", "CTSW")

  list(
    sets = list(
      IFN_alpha = h[["HALLMARK_INTERFERON_ALPHA_RESPONSE"]],
      IFN_gamma = h[["HALLMARK_INTERFERON_GAMMA_RESPONSE"]],
      Inflammatory = h[["HALLMARK_INFLAMMATORY_RESPONSE"]],
      TNF_NFkB = h[["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]],
      IL6_JAK_STAT3 = h[["HALLMARK_IL6_JAK_STAT3_SIGNALING"]],
      Antigen_Presentation = ag_pres,
      Complement = h[["HALLMARK_COMPLEMENT"]],
      T_Cell_Activation = r[["REACTOME_TCR_SIGNALING"]],
      B_Cell_Signaling = r[["REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR"]],
      Cytotoxicity = cyto
    ),
    sources = c(
      IFN_alpha = "HALLMARK_INTERFERON_ALPHA_RESPONSE",
      IFN_gamma = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
      Inflammatory = "HALLMARK_INFLAMMATORY_RESPONSE",
      TNF_NFkB = "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
      IL6_JAK_STAT3 = "HALLMARK_IL6_JAK_STAT3_SIGNALING",
      Antigen_Presentation = "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION|REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
      Complement = "HALLMARK_COMPLEMENT",
      T_Cell_Activation = "REACTOME_TCR_SIGNALING",
      B_Cell_Signaling = "REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR",
      Cytotoxicity = "Canonical_Cytotoxic_Granule_Panel_9genes"
    ),
    version = get_msigdb_version()
  )
}

# Exact 6 prespecified UCell signatures (PROTOCOL.md Part II §A2)
# Shared Antigen_Presentation and Cytotoxicity definitions match singscore verbatim.
get_prespecified_ucell_sets <- function() {
  sing <- get_prespecified_singscore_sets()
  imm_reg <- c("CTLA4", "PDCD1", "LAG3", "TIGIT", "HAVCR2", "BTLA", "FOXP3", "IL10", "TGFB1", "CD274", "IDO1")

  list(
    sets = list(
      Type_I_IFN = sing$sets[["IFN_alpha"]],
      Type_II_IFN = sing$sets[["IFN_gamma"]],
      Inflammatory = sing$sets[["Inflammatory"]],
      Antigen_Presentation = sing$sets[["Antigen_Presentation"]],
      Cytotoxicity = sing$sets[["Cytotoxicity"]],
      Immune_Regulatory = imm_reg
    ),
    axes = c(
      Type_I_IFN = "Type I interferon response",
      Type_II_IFN = "Type II interferon response",
      Inflammatory = "Inflammatory signaling",
      Antigen_Presentation = "Antigen presentation",
      Cytotoxicity = "Cytotoxicity",
      Immune_Regulatory = "Immune regulatory / inhibitory signaling"
    ),
    sources = c(
      Type_I_IFN = "HALLMARK_INTERFERON_ALPHA_RESPONSE",
      Type_II_IFN = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
      Inflammatory = "HALLMARK_INFLAMMATORY_RESPONSE",
      Antigen_Presentation = "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION|REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
      Cytotoxicity = "Canonical_Cytotoxic_Granule_Panel_9genes",
      Immune_Regulatory = "Canonical_Immune_Checkpoint_Regulatory_Panel_11genes"
    ),
    version = sing$version
  )
}

# Prespecified Hallmark (all 50) + Immune Reactome pathways for fgseaMultilevel
get_fgsea_immune_pathways <- function() {
  h <- get_hallmark_list()
  r <- get_reactome_list()

  # Prespecified deterministic Reactome immune keyword filter + explicit core sets
  reactome_immune_pattern <- paste(
    c(
      "^REACTOME_INTERFERON",
      "^REACTOME_ANTIVIRAL",
      "^REACTOME_INNATE_IMMUNE",
      "^REACTOME_ADAPTIVE_IMMUNE",
      "^REACTOME_CYTOKINE_SIGNALING",
      "^REACTOME_SIGNALING_BY_INTERLEUKINS",
      "^REACTOME_CHEMOKINE",
      "^REACTOME_ANTIGEN_PROCESSING",
      "^REACTOME_MHC_CLASS",
      "^REACTOME_TCR_SIGNALING",
      "^REACTOME_COSTIMULATION_BY_THE_CD28",
      "^REACTOME_PD_1_SIGNALING",
      "^REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR",
      "^REACTOME_TOLL_LIKE_RECEPTOR",
      "^REACTOME_COMPLEMENT_CASCADE",
      "^REACTOME_NEUTROPHIL_DEGRANULATION",
      "^REACTOME_IMMUNOREGULATORY_INTERACTIONS",
      "^REACTOME_TNFR",
      "^REACTOME_NF_KB"
    ),
    collapse = "|"
  )
  r_keep <- names(r)[grepl(reactome_immune_pattern, names(r))]
  r_sub <- r[sort(unique(r_keep))]

  pathways <- c(h, r_sub)
  meta <- data.frame(
    pathway_id = c(names(h), names(r_sub)),
    collection = c(rep("H", length(h)), rep("C2:CP:REACTOME_IMMUNE", length(r_sub))),
    msigdb_version = get_msigdb_version(),
    stringsAsFactors = FALSE
  )
  list(pathways = pathways, meta = meta, msigdb_version = get_msigdb_version())
}
