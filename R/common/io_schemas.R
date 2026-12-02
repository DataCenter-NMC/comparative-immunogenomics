# Shared path configuration, strict TSV I/O, and schema validation helpers.

suppressPackageStartupMessages({
  library(data.table)
})

get_repo_root <- function() {
  val <- Sys.getenv("REPO_ROOT", unset = "")
  if (nzchar(val)) return(val)
  cur <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (i in 0:4) {
    if (file.exists(file.path(cur, "PROTOCOL.md")) || file.exists(file.path(cur, ".git"))) {
      return(cur)
    }
    parent <- dirname(cur)
    if (parent == cur) break
    cur <- parent
  }
  getwd()
}

get_scratch_root <- function() {
  val <- Sys.getenv("SCRATCH_ROOT", unset = "")
  if (nzchar(val)) return(val)
  dart <- "/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics"
  if (dir.exists(dart)) return(dart)
  file.path(get_repo_root(), "work")
}

write_tsv_strict <- function(df, path) {
  out_dir <- dirname(path)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tmp_path <- paste0(path, ".tmp.", Sys.getpid())
  data.table::fwrite(
    as.data.frame(df),
    file = tmp_path,
    sep = "\t",
    quote = FALSE,
    na = "NA",
    col.names = TRUE
  )
  ok <- file.rename(tmp_path, path)
  if (!ok) {
    stop("Failed to atomically rename ", tmp_path, " -> ", path)
  }
  invisible(path)
}

read_tsv_strict <- function(path) {
  if (!file.exists(path)) stop("TSV file not found: ", path)
  data.table::fread(
    path,
    sep = "\t",
    header = TRUE,
    na.strings = c("NA"),
    data.table = FALSE,
    check.names = FALSE
  )
}

serialize_list_col <- function(vec, empty_token = "NONE") {
  v <- unique(as.character(vec))
  v <- v[!is.na(v) & nzchar(v)]
  if (length(v) == 0L) return(empty_token)
  paste(v, collapse = ";")
}

validate_required_cols <- function(df, required_cols, table_name = "table") {
  missing <- setdiff(required_cols, colnames(df))
  if (length(missing) > 0L) {
    stop(sprintf("[%s] Missing required columns: %s", table_name, paste(missing, collapse = ", ")))
  }
  TRUE
}
