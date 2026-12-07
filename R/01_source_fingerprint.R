# Resolve the source file used for checkpoint and run fingerprints.

# Resolve and hash the actual pipeline source file. The final production run
# must never rely on the version string alone for cache/checkpoint identity.
# Resolution order is: an explicit cfg path, sourced-file frames, Rscript's
# --file argument, the active knitr input, and the active RStudio document.
resolve_pipeline_source_path <- function(explicit_path = NULL) {
  candidates <- character(0)
  
  if (!is.null(explicit_path) && length(explicit_path) == 1L &&
      !is.na(explicit_path) && nzchar(trimws(as.character(explicit_path)))) {
    candidates <- c(candidates, as.character(explicit_path))
  }
  
  frame_paths <- tryCatch({
    frames <- sys.frames()
    unlist(lapply(frames, function(fr) {
      p <- fr$ofile
      if (is.null(p) || length(p) != 1L || is.na(p) || !nzchar(as.character(p)))
        character(0) else as.character(p)
    }), use.names = FALSE)
  }, error = function(e) character(0))
  candidates <- c(candidates, frame_paths)
  
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) candidates <- c(candidates, sub("^--file=", "", file_arg[1L]))
  
  if (requireNamespace("knitr", quietly = TRUE)) {
    knit_path <- tryCatch(knitr::current_input(dir = TRUE), error = function(e) "")
    if (length(knit_path) == 1L && !is.na(knit_path) && nzchar(knit_path))
      candidates <- c(candidates, knit_path)
  }
  
  if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    rstudio_path <- tryCatch(rstudioapi::getSourceEditorContext()$path,
                             error = function(e) "")
    if (length(rstudio_path) == 1L && !is.na(rstudio_path) && nzchar(rstudio_path))
      candidates <- c(candidates, rstudio_path)
  }
  
  candidates <- unique(candidates[!is.na(candidates) & nzchar(trimws(candidates))])
  for (p in candidates) {
    if (file.exists(p))
      return(normalizePath(p, winslash = "/", mustWork = TRUE))
  }
  NA_character_
}

file_fingerprint <- function(path) {
  if (is.null(path) || length(path) != 1L || is.na(path) ||
      !nzchar(as.character(path)) || !file.exists(path)) {
    return(list(path = if (length(path)) as.character(path)[1L] else NA_character_,
                exists = FALSE, md5 = NA_character_))
  }
  info <- file.info(path)
  list(path = normalizePath(path, winslash = "/", mustWork = TRUE),
       exists = TRUE, size = unname(info$size), mtime = as.character(info$mtime),
       md5 = unname(tools::md5sum(path)))
}

pipeline_script_fingerprint <- function(cfg = NULL, strict = FALSE) {
  explicit <- NULL
  if (!is.null(cfg) && is.list(cfg) && !is.null(cfg$global))
    explicit <- cfg$global$pipeline_source_path
  path <- resolve_pipeline_source_path(explicit)
  fp <- file_fingerprint(path)
  valid <- isTRUE(fp$exists) && length(fp$md5) == 1L &&
    !is.na(fp$md5) && nzchar(fp$md5)
  if (!valid && isTRUE(strict)) {
    stop(paste0(
      "The pipeline source file could not be resolved and hashed. Set ",
      "cfg$global$pipeline_source_path to the exact .R or .Rmd file before a production run."),
      call. = FALSE)
  }
  fp
}

.PIPELINE_SOURCE_PATH <- resolve_pipeline_source_path()

