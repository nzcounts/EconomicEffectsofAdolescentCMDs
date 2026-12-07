# Apply final configuration and the guarded production entry point.
configure_audit_data_build <- function(cfg) {
  cfg$stages$run_final_cv_tmle <- FALSE
  cfg$stages$run_diagnostics <- FALSE
  cfg$stages$run_multiseed_att <- FALSE
  cfg$stages$run_configured_sensitivities <- FALSE
  cfg$analysis$allow_unrecorded_weight_counts <- TRUE
  cfg$analysis$expected_counts_weight_var <- "UNVERIFIED"
  cfg$analysis$expected_exposure_cutpoint <- cfg$exposure$cutpoint
  cfg$analysis$enforce_expected_sample_gates <- TRUE
  cfg$analysis$enforce_expected_cutpoint_gate <- TRUE
  cfg$global$save_stage_csvs <- TRUE
  cfg
}
configure_audit_production <- function(cfg,n,treated,cutoff) {
  if (length(n)!=1L || !is.finite(n) || n!=as.integer(n) || n<=0 ||
      length(treated)!=1L || !is.finite(treated) || treated!=as.integer(treated) || treated<=0 || treated>=n ||
      length(cutoff)!=1L || !is.finite(cutoff) || cutoff!=as.integer(cutoff) || cutoff<0 || cutoff>57)
    stop("Supply verified unrestricted weighted-cohort counts and confirmed cutoff.",call.=FALSE)
  cfg$exposure$cutpoint <- cutoff
  cfg$analysis$expected_exposure_cutpoint <- cutoff
  cfg$analysis$expected_final_n <- as.integer(n)
  cfg$analysis$expected_treated_n <- as.integer(treated)
  cfg$analysis$expected_counts_weight_var <- cfg$analysis$weight_var
  cfg$analysis$allow_unrecorded_weight_counts <- FALSE
  cfg$analysis$exposure_definition_confirmed <- TRUE
  cfg$analysis$enforce_expected_sample_gates <- TRUE
  cfg$analysis$enforce_expected_cutpoint_gate <- TRUE
  cfg$analysis$enforce_expected_treated_gate <- TRUE
  # Gate and preflight failures follow the configured toggles
  # (analysis$cohort_validation_action, stages$preflight_failure_action). In "warn" mode the run
  # continues and only the PUBLICATION_READY marker is withheld.
  if (identical(cfg$analysis$cohort_validation_action, "warn") ||
      identical(cfg$stages$preflight_failure_action, "warn"))
    message("[production] warning mode: failed gates/preflight will warn, not stop; no PUBLICATION_READY marker.")
  cfg$stages$run_final_cv_tmle <- TRUE
  cfg$stages$run_preflight_unit_test <- TRUE
  cfg$stages$run_diagnostics <- TRUE
  cfg$global$save_stage_csvs <- TRUE
  cfg
}

# =============================================================================

cfg$diagnostics$enable_checkpoint_review <- TRUE
cfg$diagnostics$baseline_residual_variables <- c(
  "H1GH26", "H1FS7", "H1WP14", "H1GH15", "H1ED12", "PA12", "H1GI4", "H1GH49")
cfg$stages$run_build_main_dataset_phase <- TRUE
cfg$cache$use_cached_main_dataset <- FALSE
cfg$global$resume_mode <- FALSE
# Final run: preflight off so the production run starts immediately (see stages above).
cfg$stages$run_preflight_unit_test <- FALSE
cfg$global$autorun_pipeline <- FALSE

if (isTRUE(cfg$global$autorun_pipeline)) {
  results <- run_configured_analysis(cfg)
}
# After sourcing this file and checking cfg$paths, start ONE run with:
# results <- run_configured_analysis(cfg)


