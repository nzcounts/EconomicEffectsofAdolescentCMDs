# From the repository root in a fresh R session, choose the original attachment.
original <- file.choose()
source("analysis/final_R1-R16/scripts/load_analysis.R")
assembled <- cfg$global$pipeline_source_path
stopifnot(identical(parse(original, keep.source=FALSE), parse(assembled, keep.source=FALSE)))
message("PASS: all parsed R expressions match the original.")
