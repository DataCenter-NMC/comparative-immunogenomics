suppressPackageStartupMessages(library(testthat))

find_repo_root <- function() {
  cur <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  for (i in 0:5) {
    if (file.exists(file.path(cur, ".git")) || file.exists(file.path(cur, "V2_PROTOCOL.md"))) {
      return(cur)
    }
    parent <- dirname(cur)
    if (parent == cur) break
    cur <- parent
  }
  stop("Could not locate repository root from ", getwd())
}

REPO_ROOT <- find_repo_root()

MILESTONE_ORDER <- c(
  `V2-M0` = 0L,
  `V2-M1` = 1L,
  `V2-M2` = 2L,
  `V2-M3` = 3L,
  `V2-M4` = 4L,
  `V2-M5` = 5L,
  `V2-M6` = 6L,
  `V2-M7` = 7L,
  `V2-M8` = 8L
)

.V2_DOWNSTREAM_DEPENDENTS <- list(
  `V2-M0` = c("V2-M1", "V2-M2", "V2-M3", "V2-M4", "V2-M5", "V2-M6", "V2-M7", "V2-M8"),
  `V2-M1` = c("V2-M4", "V2-M5", "V2-M6", "V2-M7", "V2-M8"),
  `V2-M2` = c("V2-M4", "V2-M5", "V2-M6", "V2-M7", "V2-M8"),
  `V2-M3` = c("V2-M6", "V2-M7", "V2-M8"),
  `V2-M4` = c("V2-M6", "V2-M7", "V2-M8"),
  `V2-M5` = c("V2-M6", "V2-M7", "V2-M8"),
  `V2-M6` = c("V2-M7", "V2-M8"),
  `V2-M7` = c("V2-M8"),
  `V2-M8` = character(0L)
)

present_v2_milestones <- function() {
  markers <- list(
    `V2-M7` = c(
      file.path(REPO_ROOT, "report", "v2_report.html"),
      file.path(REPO_ROOT, "report", "v2_executive_brief.pdf"),
      file.path(REPO_ROOT, "figures", "v2_main", "fig1_v2_study_design_three_cohorts.pdf")
    ),
    `V2-M6` = c(
      file.path(REPO_ROOT, "results", "v2_m6_five_tier_evidence_synthesis.tsv"),
      file.path(REPO_ROOT, "results", "v2_m6_ms_cross_modality_gene_replication.tsv")
    ),
    `V2-M5` = c(
      file.path(REPO_ROOT, "results", "v2_m5_progeny_disease_effects.tsv"),
      file.path(REPO_ROOT, "results", "v2_m5_collectri_tf_activities.tsv")
    ),
    `V2-M4` = c(
      file.path(REPO_ROOT, "results", "v2_m4_gsva_disease_effects.tsv"),
      file.path(REPO_ROOT, "results", "v2_m4_gsva_geneset_provenance.tsv")
    ),
    `V2-M3` = c(
      file.path(REPO_ROOT, "results", "v2_m3_cellanova_batch_audit.tsv"),
      file.path(REPO_ROOT, "results", "v2_m3_cellanova_feasibility_and_runs.tsv")
    ),
    `V2-M2` = c(
      file.path(REPO_ROOT, "results", "v2_m2_ms_subcluster_taxonomy.tsv"),
      file.path(REPO_ROOT, "results", "v2_m2_ms_subcluster_de_primary.tsv")
    ),
    `V2-M1` = c(
      file.path(REPO_ROOT, "results", "v2_m1_gse137143_sample_audit.tsv"),
      file.path(REPO_ROOT, "results", "v2_m1_gse137143_de_cd4.tsv")
    ),
    `V2-M0` = c(
      file.path(REPO_ROOT, "results", "v2_provenance_manifest.tsv"),
      file.path(REPO_ROOT, "results", "v2_cohort_summary.tsv"),
      file.path(REPO_ROOT, "results", "v2_environment_manifest.tsv")
    )
  )
  present <- character(0L)
  for (ms in names(markers)) {
    if (any(file.exists(markers[[ms]]))) {
      present <- c(present, ms)
    }
  }
  pres_path <- file.path(REPO_ROOT, "PRESERVATION.md")
  rep_pdf <- file.path(REPO_ROOT, "report", "v2_report.pdf")
  if (file.exists(pres_path) && file.exists(rep_pdf)) {
    txt <- tolower(paste(readLines(pres_path, warn = FALSE), collapse = "\n"))
    if (grepl("v2\\.0|comparative-immunogenomics-v2", txt)) {
      present <- c(present, "V2-M8")
    }
  }
  present
}

highest_present_milestone <- function() {
  p <- present_v2_milestones()
  if (length(p) == 0L) return(-1L)
  max(unname(MILESTONE_ORDER[p]))
}

require_repo_file <- function(rel_path, milestone = "V2-M0") {
  p <- file.path(REPO_ROOT, rel_path)
  if (file.exists(p)) return(p)
  strict <- identical(Sys.getenv("COMP_IMMUNO_STRICT", "0"), "1")
  present <- present_v2_milestones()
  deps <- .V2_DOWNSTREAM_DEPENDENTS[[milestone]]
  downstream_present <- intersect(deps, present)
  if (strict || length(downstream_present) > 0L) {
    testthat::fail(sprintf(
      "Required V2 artifact missing for %s (strict=%s, downstream_present=%s, highest=%d): %s",
      milestone, strict, paste(downstream_present, collapse = ","),
      highest_present_milestone(), rel_path
    ))
  }
  testthat::skip(sprintf("%s not yet generated (pending %s)", rel_path, milestone))
}

read_tsv_strict <- function(path) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  testthat::expect_true(length(lines) >= 1L, info = paste("Empty TSV:", path))
  header <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
  n_cols <- length(header)
  testthat::expect_true(n_cols >= 1L, info = paste("Invalid header in:", path))
  if (length(lines) > 1L) {
    for (i in 2:length(lines)) {
      fields <- strsplit(lines[i], "\t", fixed = TRUE)[[1]]
      if (substr(lines[i], nchar(lines[i]), nchar(lines[i])) == "\t") {
        fields <- c(fields, "")
      }
      testthat::expect_equal(
        length(fields), n_cols,
        info = sprintf("%s line %d: expected %d columns, got %d", path, i, n_cols, length(fields))
      )
    }
  }
  utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = "character",
    quote = "",
    comment.char = "",
    na.strings = character(0),
    fileEncoding = "UTF-8"
  )
}

expect_required_cols <- function(df, req_cols, label) {
  missing <- setdiff(req_cols, colnames(df))
  testthat::expect_true(
    length(missing) == 0L,
    info = sprintf("%s missing required columns: %s", label, paste(missing, collapse = ", "))
  )
}

as_num_strict <- function(x) {
  out <- rep(NA_real_, length(x))
  idx <- !(trimws(x) %in% c("NA", "", "NaN", "nan", "None", "NULL"))
  out[idx] <- suppressWarnings(as.numeric(x[idx]))
  out
}

as_bool_strict <- function(x) {
  norm <- toupper(trimws(x))
  res <- rep(NA, length(norm))
  res[norm %in% c("TRUE", "T", "1", "YES")] <- TRUE
  res[norm %in% c("FALSE", "F", "0", "NO")] <- FALSE
  res
}
