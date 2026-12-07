# Source from the study repository root. The assembled file is content-addressed
# so a later revision cannot overwrite the source used by an earlier checkpoint.
local({
  here <- normalizePath("analysis/final_R1-R16", mustWork = TRUE)
  modules <- file.path(here, "R", read.csv(file.path(here, "module_map.csv"))$module)
  stopifnot(length(modules) == 17L, all(file.exists(modules)))
  cache <- file.path(here, "local-source")
  dir.create(cache, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = cache)
  on.exit(unlink(tmp), add = TRUE)
  bytes <- do.call(c, lapply(modules, function(f) readBin(f, "raw", file.size(f))))
  writeBin(bytes, tmp)
  hash <- unname(tools::md5sum(tmp))
  target <- file.path(cache, paste0("pipeline_", hash, ".R"))
  if (!file.exists(target)) file.copy(tmp, target, overwrite = FALSE)
  stopifnot(identical(unname(tools::md5sum(target)), hash))
  source(target, local = .GlobalEnv, chdir = FALSE)
  # Nested source() can otherwise resolve the outer loader instead of the pipeline.
  .GlobalEnv$cfg$global$pipeline_source_path <- normalizePath(target, winslash = "/")
  stopifnot(identical(unname(pipeline_script_fingerprint(cfg, strict = TRUE)$md5), hash))
})
