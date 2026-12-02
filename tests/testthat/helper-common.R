suppressPackageStartupMessages(library(testthat))

find_repo_root <- function() {
  cur <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  for (i in 0:5) {
    if (file.exists(file.path(cur, ".git")) || file.exists(file.path(cur, "SPEC.md")) ||
        dir.exists(file.path(cur, "tests"))) {
      if (dir.exists(file.path(cur, "tests")) && (file.exists(file.path(cur, ".git")) || file.exists(file.path(cur, "PROTOCOL.md")))) {
        return(cur)
      }
      if (file.exists(file.path(cur, ".git"))) {
        return(cur)
      }
    }
    parent <- dirname(cur)
    if (parent == cur) break
    cur <- parent
  }
  stop("Could not locate repository root from ", getwd())
}

REPO_ROOT <- find_repo_root()

MILESTONE_ORDER <- c(M0 = 0L, M1 = 1L, M2 = 2L, M3 = 3L, M4 = 4L, M5 = 5L)

highest_present_milestone <- function() {
  markers <- list(
    list(5L, file.path(REPO_ROOT, "report", "report.html")),
    list(5L, file.path(REPO_ROOT, "figures", "main", "fig1_cohort_design_whole_pbmc.pdf")),
    list(4L, file.path(REPO_ROOT, "results", "m4_cross_disease_genes.tsv")),
    list(4L, file.path(REPO_ROOT, "results", "m4_sensitivity_summary.tsv")),
    list(3L, file.path(REPO_ROOT, "results", "m3b_mapping_metrics.tsv")),
    list(3L, file.path(REPO_ROOT, "results", "m3c_ucell_donor_tests.tsv")),
    list(2L, file.path(REPO_ROOT, "results", "m2_celltype_eligibility.tsv")),
    list(2L, file.path(REPO_ROOT, "results", "m2_composition_donor.tsv")),
    list(1L, file.path(REPO_ROOT, "results", "m1_de_covid.tsv")),
    list(1L, file.path(REPO_ROOT, "results", "m1_de_ms_primary.tsv")),
    list(0L, file.path(REPO_ROOT, "results", "provenance_manifest.tsv")),
    list(0L, file.path(REPO_ROOT, "results", "m0_count_integrity.tsv"))
  )
  for (m in markers) {
    if (file.exists(m[[2]])) return(m[[1]])
  }
  -1L
}

require_repo_file <- function(rel_path, milestone = "M0") {
  p <- file.path(REPO_ROOT, rel_path)
  if (file.exists(p)) return(p)
  strict <- identical(Sys.getenv("COMP_IMMUNO_STRICT", "0"), "1")
  highest <- highest_present_milestone()
  req_level <- unname(MILESTONE_ORDER[milestone])
  if (strict || highest > req_level) {
    testthat::fail(sprintf(
      "Required artifact missing for %s (highest present milestone=%d): %s",
      milestone, highest, rel_path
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
      # Allow trailing empty field if line ends with \t
      if (substr(lines[i], nchar(lines[i]), nchar(lines[i])) == "\t") {
        fields <- c(fields, "")
      }
      testthat::expect_equal(
        length(fields), n_cols,
        info = sprintf("%s line %d: expected %d columns, got %d", path, i, n_cols, length(fields))
      )
    }
  }
  df <- utils::read.delim(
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
  df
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
  idx <- !(x %in% c("NA", "", "NaN"))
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
