# Add Health analysis: final R1–R16
This revision uses the uploaded v8.45 final R1–R16 analysis. The 17 R modules preserve source order; module_map.csv identifies their original line ranges and SHA-256 hashes. R/02_config.R contains the settings, and R/17_run_defaults.R applies the final assignments.
 
## Run from the study project root
In a fresh RStudio session:
 
```r
source("analysis/final_R1-R16/scripts/load_analysis.R")
```
This loads the definitions without starting estimation. Confirm the input paths and output directory in cfg inside the analysis workspace. Then run:
 
```r
results <- run_configured_analysis(cfg)
```
The supplied configuration uses GSWGT2 for the analysis, a Wave II CES-D cutoff of 19, repeated splits and configured sensitivity analyses. Loading does not run the synthetic preflight. The preflight stage is also disabled for an analysis run with the supplied defaults. The earlier root runner and YAML do not configure this revision.
 
The loader assembles the numbered modules into a Git-ignored local-source/ file. It points the pipeline's source fingerprint at those exact bytes. Comment changes affect file hashes even when executable expressions are identical; use a fresh output directory rather than treating an earlier checkpoint as source-matched. Input path strings from the attachment were retained.
 
## Verification
Using R 4.5.0, all 452 parsed top-level expressions matched the supplied file in sequence with source-location attributes omitted. The loader was executed and its reported fingerprint checked. No full-data fit or learner-stack preflight was run. To repeat the expression comparison, source analysis/final_R1-R16/tests/check_format.R from the repository root and select the original attachment.
 
Original SHA-256: 262644b13aa82f0451dd5359b9236901e1bbbbb323585e1c30e62d570110a54c
Assembled MD5: 5ead4876961d66c823091d97e02a4727
