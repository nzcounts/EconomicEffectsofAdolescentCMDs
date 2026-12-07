# Configure input files, exposure, outcome, covariates, learners and run controls.
NAMED_CONFOUNDER_SET <- c(
  "BIO_SEX", "Age_W1", "ParentEdu_W1", "Delinquency_W1",
  "RaceEthnicity_W1", "SchoolClimate_W1", "SocialSupport_W1",
  "PA55", "FAMST5", "AH_PVT", "H1ED16", "PC38",
  "BirthWeightOz_W1", "BirthWeightOuncesMissing_W1",   # pounds plus ounces (was PC19A_P, pounds only)
  "H1GI18", "H1TO3_Regular_W1", "PA58", "H1GH1", "TST90598",
  "PA57D", "USborn_W1",
  "ParentEmployment_W1"
)
# =============================================================================
cfg <- list(
  
  # ---------------------------------------------------------------------------
  # Stage switches: turn individual stages on or off for reruns.
  # ---------------------------------------------------------------------------
  stages = list(
    # Final run: the preflight is OFF so the production run starts immediately. Turn it
    # back on (TRUE, with preflight_failure_action = "error") for the certified run.
    run_preflight_unit_test        = FALSE,
    preflight_failure_action       = "warn", # "error" to require a passing preflight
    run_read_wave1_phase           = TRUE,
    run_build_main_dataset_phase   = TRUE,
    run_final_cv_tmle              = TRUE,
    run_diagnostics                = TRUE,
    # the headline ATT is the repeated cross-fitting aggregate over the
    # fixed seeds in global$multiseed_seeds (median estimate; variance = median of
    # se^2 + (estimate - median)^2; Chernozhukov et al. 2018). Each seed is a full refit
    # with new school folds and new screening. The designated seed (pipeline_seed) is
    # reported alongside as a comparator. Runtime is roughly one full run per seed.
    run_multiseed_att              = TRUE,
    # the scenarios named in global$sensitivity_actions run after the
    # headline, each as a full refit at the designated seed.
    run_configured_sensitivities   = TRUE
  ),
  
  # ---------------------------------------------------------------------------
  # Global controls: seed, verbosity, I/O.
  # ---------------------------------------------------------------------------
  global = list(
    pipeline_seed     = 1L,
    # Windows MAX_PATH is 260 chars. The run tag appears TWICE in every output
    # path (subdirectory + filename), so keep this root and run_label SHORT.
    # Override explicitly before run_addhealth_pipeline() if getwd() is deep.
    output_dir        = file.path(getwd(), "Final_Code_Runs_Hours_9_18", format(Sys.time(), "%Y%m%d_%H%M%S")),
    # Auto-resolved when knitting/sourcing/RStudio succeeds. Set this explicitly
    # to the full .R or .Rmd path if your execution environment cannot resolve it.
    pipeline_source_path = .PIPELINE_SOURCE_PATH,
    require_script_md5 = TRUE,
    verbose           = TRUE,
    save_stage_csvs   = TRUE, # required result/provenance audits for production
    autorun_pipeline  = FALSE,
    # version string participates in the multiseed checkpoint fingerprint.
    # BUMP THIS whenever you change analysis-relevant code, so a rerun in the
    # same output dir does not reuse stale per-seed results (or pass fresh=TRUE).
    version           = "v8.45_final_R1-R16",   
    # these fixed partitions produce the headline split-aggregated ATT
    # (stages$run_multiseed_att = TRUE); the designated seed remains a labeled comparator.
    multiseed_seeds   = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L),
    # >1 = run seeds in parallel (forked; not on Windows), each in its own subdirectory;
    # 1 = sequential. Each seed holds a full copy of the data and models in memory, so set
    # this from the machine's memory as well as its cores.
    multiseed_parallel_cores = 1L,
    # Final run: FALSE so one failed seed cannot stop the run; the aggregate is then
    # computed over the seeds that succeeded and ms_sum.csv records n_seeds. Set TRUE for
    # the certified run (any failed seed then stops before aggregation).
    multiseed_require_all_seeds = FALSE,
    sensitivity_actions = c(
      "F7_forced_set_only", "F10_no_exposure_lasso", "F13_wave1_elevated_19",
      "F9_military_structural_zero", "F9b_military_50h",
      "F11_unresolved_mask_all", "F12_incapacity_zero", "F1f_no_mortality_composite",
      "F2_cutpoint_20", "F2b_cutpoint_24", "F2c_cutpoint_sex_specific"),
    checkpoint_subdir = "ck_v845",   # new checkpoint directory
    # v6: a short label that tags every output file produced by this run.
    # E.g. "health_w3_edu=college" produces files like
    # "cv_tmle_results__health_w3_edu=college__<timestamp>.csv".
    # Short by design: build_run_tag() embeds this in the output subdirectory
    # AND in every filename, so each character costs two per path.
    # Excluded from analysis_spec_md5 by strip_runtime_config_state(), so
    # shortening it does NOT change the analysis fingerprint.
    run_label         = "p1",
    # One immutable identifier is generated at the start of a pipeline call
    # and reused by every result, diagnostic, manifest, and checkpoint path.
    run_id            = NULL,
    # FALSE removes the 27-char run_id from every FILENAME. The run_id is still
    # written into each CSV header block, so provenance is retained; the only
    # cost is that two runs sharing one output_dir would overwrite each other.
    append_timestamp_to_outputs = FALSE,
    # FALSE for every new primary/sensitivity run. Set TRUE only for an
    # explicitly validated checkpoint-resume operation.
    resume_mode = FALSE,
    # Compact output naming is ON by default. Provenance remains in CSV headers,
    # manifests, hashes, and RDS configuration objects; filenames no longer need
    # to carry long descriptive stems.
    short_file_names = TRUE,
    max_output_stem_chars = 16L,
    family_tag_map = c(
      Compensation = "earn",
      LaborForceParticipation = "lfp",
      HoursWorked = "hrs",
      UsualHours = "hrs_legacy",
      EducationalAttainment = "edu",
      HealthStatus = "health",
      MentalHealth = "mh",
      SubstanceUse = "sub",
      PassThrough = "pt"
    )
  ),
  
  # ---------------------------------------------------------------------------
  # Frozen production software environment. Exact versions are checked after
  # the enabled package set is resolved and before any data are read.
  # ---------------------------------------------------------------------------
  runtime = list(
    # left FALSE so nothing stops the run; set both to TRUE for the
    # certified run. The list below now matches the environment of the 2 December run
    # (its output headers record dplyr 1.2.1 and purrr 1.2.2, not 1.1.4 and 1.0.2).
    enforce_exact_R_version = FALSE,
    required_R_version = "4.4.1",
    enforce_exact_package_versions = FALSE,
    required_package_versions = c(
      haven = "2.5.4", dplyr = "1.2.1", purrr = "1.2.2",
      SuperLearner = "2.0.29", glmnet = "4.1.8", survey = "4.4.2",
      ranger = "0.16.0", xgboost = "1.7.8.1", Matrix = "1.7.4",
      mgcv = "1.9.1"   
    )
  ),
  
  # ---------------------------------------------------------------------------
  # Cache controls.
  # ---------------------------------------------------------------------------
  cache = list(
    use_cached_wave1        = FALSE,
    use_cached_main_dataset = FALSE,
    save_intermediate_rds   = TRUE,
    wave1_rds               = "w1.rds",
    main_dataset_rds        = "main.rds",
    # cache the main dataset with a fingerprint so a cached RDS is
    # never reused after changing the outcome family/wave, exposure cutpoint,
    # source paths, or key preprocessing settings.
    use_main_dataset_fingerprint = TRUE,
    use_wave1_fingerprint = TRUE
  ),
  
  # ---------------------------------------------------------------------------
  # Analysis roles (variable names after dataset build).
  # ---------------------------------------------------------------------------
  analysis = list(
    exposure_var         = "Depressed",
    outcome_var          = "Y",            # v6: generic name, populated by outcome family constructor
    exposure_type        = "auto",
    outcome_type         = "auto",
    id_var               = "AID",
    cluster_var          = "PSUSCID",
    strata_var           = "REGION",
    # the Wave II grand-sample weight. The exposure is measured at
    # Wave II, so the analytic sample is a set of Wave II respondents and GSWGT2 is the
    # weight that makes them represent the target population. It is read from its own
    # file (paths$weights_w2). GSWGT1 remains available as a sensitivity analysis.
    # Verify the GSWGT2 source file on the licensed enclave.
    weight_var           = "GSWGT2",
    # Both grand-sample weights are design variables, never covariates, whichever is used.
    design_weight_vars   = c("GSWGT1", "GSWGT2"),
    # the Wave II completion (attrition) diagnostics describe who lacks
    # a Wave II CES-D among all Wave I respondents, so they keep the Wave I weight.
    attrition_weight_var = "GSWGT1",
    # The expected final-n and treated-count gates below were recorded with this weight.
    # With another weight they are reported, not enforced, until its counts are recorded.
    # the counts below are the GSWGT2 counts of the 2 December run.
    expected_counts_weight_var = "GSWGT2",
    # needed for the first run under GSWGT2, before its counts are
    # recorded; the run then warns loudly. Set FALSE once the counts are in place.
    allow_unrecorded_weight_counts = FALSE,
    outcome_observed_var = "delta_Y",
    
    # [1] Wave-I subsample. FALSE = full analytic sample. Integrity counts are
    # checked upstream before restricting the final survey analysis domain.
    restrict_wave1_depressed = FALSE,
    # aligned with the Wave II exposure cut-off (CES-D >= 19).
    wave1_depression_cutpoint = 19,
    
    # [2] Protected baseline-depression representation.
    #     "items"   = H1FS1-19 forced into every nuisance (status quo, 76 cols)
    #     "summary" = continuous MHSum_W1 protected; items stay screen-eligible
    #                 (plus a missingness indicator if needed)
    #     "both"    = items + summary; optional additive comparison.
    #                 Assess its value with held-out prediction and balance.
    #     Read: nuisance_outer_validation_summary (g calibration_slope, was
    #     1.260) and protected_h1fs_att_balance (was 0.134-0.270).
    #     NOTE: protected columns do NOT consume final_max_processed_columns;
    #     they are additional to it. Switching to "summary" reduces total model
    #     dimension (~336 -> ~261) but frees no optional slots.
    protected_W_mode = "summary",
    
    calibrate_g = FALSE,
    g_calibration_method = "select", # "select", "platt" or "isotonic"
    # Maps compared when the method is "select" (first-listed wins exact ties).
    g_calibration_candidates = c("identity", "platt"),
    pi_calibration_candidates = c("identity", "platt"),
    calibrate_pi = FALSE,
    pi_calibration_method = "platt",
    # Calibration is fitted within EACH outer training fold using inner
    # out-of-fold base predictions and survey weights; never validation labels.
    
    # [4] Descriptive g clipping comparison (legacy names retained).
    #     Re-target the ATT for each fixed bound; do not select on the final
    #     ATT/SE. Differences from a less-clipped estimate do not identify bias
    #     or causal MSE. The old _apply flag is rejected, not silently ignored.
    #     Read: att_g_pi_clip_sensitivity (was -2.208..-2.355, i.e. flat, so
    #     expect this to confirm rather than change anything).
    adaptive_g_truncation = FALSE,
    adaptive_g_truncation_apply = FALSE,
    adaptive_g_truncation_grid = c(0.005, 0.01, 0.025, 0.05),
    
    # [5] Wave-IV military/prison contribution zeros use documented interview
    #     or final field status. Set auto_military_prison_status=FALSE to use a
    #     separately adjudicated CSV instead. Ordinary nonresponse is not zero.
    #     Deaths use the dated mortality composite only; annual earnings are excluded.
    # these two settings used to be overridden silently by
    # the AUTORUN block at the end of the script, so editing them here had no
    # effect. They now live only here.
    auto_military_prison_status = TRUE,
    military_weekly_hours = 39.43,
    # Who gets the assigned outcome: "all_active_duty" (default, Khashayar 20 November) =
    # interviewed respondents on active duty and people recorded by Wave IV fieldwork as on
    # military duty overseas and not interviewed; "interviewed_only" keeps the second group
    # at zero (a status counts as interview-based when its reference_period contains
    # "interview"). Scenario F9_military_structural_zero reruns with the zero coding.
    military_hours_scope = "all_active_duty",
    military_direct_report_overrides_conflict = TRUE,
    # Wave IV final-disposition codes that identify a non-interviewed
    # respondent as active duty. 486 = on active duty, stationed out of the country.
    # VERIFY the full DSP4 code list for any other military disposition and add it here.
    dsp4_active_duty_codes = 486L,
    # DSP4 codes counted as zero hours for incapacity (non-interviewees).
    # Empty in the primary analysis; scenario F12_incapacity_zero sets c(475L, 504L, 505L).
    dsp4_incapacity_zero_codes = integer(0),
    # in the LaborForceParticipation outcome the same people count as in
    # the labor force (outcome 1) instead of a structural zero, so the two outcomes describe
    # the same economywide labor supply. FALSE restores the zero. The scope above applies.
    military_in_labor_force = TRUE,
    unresolved_status_outcome = "keep_reported",
    dsp4_mode = "auto_verified",
    dsp4_structural_zero_families = c("HoursWorked", "LaborForceParticipation"),
    dsp4_structural_zero_codes = c(477L, 478L, 613L, 486L, 482L),
    # Data-integrity gate on composite status masking (see apply_verified_labor_status).
    max_status_masked_fraction = 0.10,
    status_mask_gate_min_nonzero = 500L,
    enable_dsp4_audit = TRUE,
    
    # [6] Diagnostic variable set for the baseline-depression balance table.
    #     Decoupled from protected_W so the diagnostic survives [2] unchanged.
    h1fs_balance_vars = c(paste0("H1FS", 1:19), "MHSum_W1"),
    
    # Production integrity gates for the verified Wave-II CES-D / Wave-IV
    # Compensation analysis. Preflight disables these because it uses synthetic
    # data. A mismatch uses the configurable cohort_validation_action.
    # Expected-n gates apply to the unrestricted valid-weight completer cohort
    # before optional analysis-domain restrictions, not to the subgroup size.
    enforce_expected_sample_gates = TRUE,
    # Final run: "warn" so a gate mismatch is logged (validation_checks.txt) but never
    # stops the run. Set "error" for the certified run.
    cohort_validation_action = "warn", # "error" for verified production/publication

    # The complete-CES-D, final-n, PSU, and stratum gates remain active in every
    # primary and sensitivity run. The exposure-cutpoint and treated-count
    # gates are separately switchable because a cutpoint sensitivity changes
    # the number treated by design while the underlying analytic cohort should
    # remain identical.
    enforce_expected_cutpoint_gate = TRUE,
    enforce_expected_treated_gate = TRUE,
    expected_complete_cesd_n = 14660L,
    # GSWGT2 analytic cohort of the 2 December run (n = 13,499; 2,161 at
    # CES-D >= 19). The earlier 13,500 / 1,342 did not match the GSWGT2 cohort.
    expected_final_n = 13499L,
    expected_exposure_cutpoint = 19,
    exposure_definition_confirmed = TRUE,
    expected_treated_n = 2161L,
    expected_cluster_n = 132L,
    expected_strata_n = 4L,
    # winsorize sampling weights at this upper quantile to dampen the
    # influence of very-high-weight respondents (weights span ~16 to ~6649).
    # Applied to the finalized analytic sample (after the invalid-weight
    # drop), on clean positive weights only. Set to NULL to disable.
    # DISABLED (set to NULL). Winsorizing the survey weights changes the
    # target population -- it systematically down-weights the most
    # underrepresented (high-weight) respondents, so the estimand would no longer
    # be the survey-weighted ATT for the Add Health target population. The
    # headline is the raw Add Health survey-weighted ATT. Winsorization, if
    # desired, belongs in a clearly-labeled sensitivity analysis, not the primary
    # estimand. The gate below (wq > 0 && wq < 1) skips winsorization when NULL.
    weight_winsor_quantile = NULL,
    weight_winsor_renormalize = FALSE,
    # hard-coded transform of H1GH50 (usual bedtime), which is stored
    # as a 12-hour clock STRING ("12:59A" .. "00:00P") with sentinels
    # "999996"/"999998"/"999999". It is parsed to minutes-since-midnight and
    # encoded as a sin/cos pair (H1GH50__tsin, H1GH50__tcos) so the midnight
    # wraparound is preserved (bedtimes cluster on both sides of midnight) and
    # the spurious linear ordering of a raw clock is removed. Sentinels/
    # unparseable values become NA and are handled by the missingness
    # machinery. Set transform_time_variables = FALSE to disable.
    transform_time_variables = TRUE,
    # Wave I date items (month/day/year question sets) are converted to
    # elapsed time before the Wave I interview (54 EL_* variables, ordinary candidates) and
    # their 120 raw fields are excluded from the candidate pool (list at the end of the
    # configuration). See transform_date_variables_in_df(). FALSE leaves the derived
    # variables out (the raw fields stay excluded).
    transform_date_variables = TRUE,
    extra_exclude_from_candidates = c(".labor_status_zero", ".labor_status_verified", ".labor_status_reason", ".labor_status_assigned", "IMONTH","IDAY","IYEAR","SCID","SSCID","COMMID","MACNO","INTID","VERSION","CORE1","CORE2","DISABLE","HIEDBLK","CUBAN","PRICAN","CHINESE","SMP01","SMP02","SMP03","SMP04","SMP05","SMP06","SMP07","SMP08","SMP09","SMP10","SMP11","SMP12","AH_RAW","INHOME","TWINONLY","SCHADMW1","INSCHOOL","SCHADMW2","N_ROSTER","N_INSCHL","GRADES","SAT_SCHL","COMMENTS","SCHMONTH","SCHDAY","SCHYEAR","STRATA","SQID","SSCHLCDE","AMONTH","ADAY","AYEAR","H1HR4I", "H1HR4L", "H1HR6L", "H1HR4M", "H1HR4N", "H1HR6N", "H1HR4O", "H1HR6O", "H1HR11O", "H1HR4P", "H1HR5P", "H1HR6P", "H1HR11P", "H1HR4Q", "H1HR5Q", "H1HR6Q", "H1HR11Q","H1HR4R", "H1HR5R", "H1HR6R", "H1HR11R", "H1HR4S", "H1HR5S", "H1HR6S", "H1HR11S", "H1HR4T", "H1HR5T", "H1HR6T", "H1HR11T", "H1RI22R1")
  ),
  
  # ---------------------------------------------------------------------------
  # Causal-variable governance.
  # ---------------------------------------------------------------------------
  # The registry is not an allowlist: unregistered otherwise eligible W remain
  # candidates. It additionally enforces the explicit SOURCE DENYLIST below,
  # including registered descendants and missingness representations. The
  # existing protected_W_mode determines the baseline-depression protection.
  causal_governance = list(
    excluded_candidate_sources = "birth_records",
    additional_mandatory_W = NAMED_CONFOUNDER_SET,
    # where ParentEmployment_W1 comes from. DECISION PENDING (Nathaniel).
    #   "teen_report" (provisional default): the in-home interview. A resident mother or
    #       father works for pay (H1RM5/H1RF5 = 1); does not (H1RM5/H1RF5 = 0, or occupation
    #       H1RM4/H1RF4 = 16 "none", who skip the pay question); is absent (H1RM4/H1RF4 = 97).
    #       Covers everyone interviewed.
    #   "parent_questionnaire": the responding parent or the partner works outside the home
    #       (PA13, PB9; PB9 = 7 is no partner). Missing without a parent questionnaire; a
    #       parent who works at home counts as not working; no "no resident parent" level.
    parent_employment_source = "teen_report",
    # BirthWeightOz_W1 = 16 x pounds (PC19A_P) + ounces (PC19B_O). The
    # open-ended pound codes 3 (under 4 lb) and 12 (12 lb or more) have no ounces and stay
    # at 48 and 192. This setting says what to do when pounds 4 to 11 are reported and the
    # ounces are not:
    #   "mean" (default, Khashayar 20 November): the mean of the reported ounces among
    #       adolescents with pounds 4 to 11, computed once on the whole Wave I file;
    #   "zero": ounces = 0;   "missing": the birth weight is missing.
    birthweight_missing_ounces = "mean",
    # Delinquency_W1 counts the distinct behaviours reported among the
    # 15 H1DS items. With at least this many items answered, the count among the answered
    # items is scaled to 15 items; with fewer, the score is missing. 10 was set by
    # Khashayar on 20 November. 15 restores the 9 November rule (any missing item makes
    # the score missing).
    delinquency_min_items = 10L,
    survey_weight_covariate = "none",
    # the scale of the copy. "log" (default): the natural logarithm of
    # the weight; survey weights are strongly right-skewed, and the linear learners (GLM,
    # lasso) would otherwise be driven by the largest weights. "raw": the weight itself.
    survey_weight_covariate_scale = "log",
    # Wave I interview dates outside the in-home fieldwork window are the
    # documented laptop-clock errors (recorded as January 1994/1995). "median_fieldwork"
    # replaces them by the median in-window date for Age_W1 and the elapsed-time date
    # variables; "keep" uses them as recorded. If more than wave1_interview_date_max_replaced
    # dates fall outside the window, nothing is replaced and a warning is issued.
    wave1_interview_date_error_rule = "median_fieldwork",
    wave1_fieldwork_window = c("1995-04-01", "1995-12-31"),
    wave1_interview_date_max_replaced = 50L,
    candidate_alias_audit_csv = "candidate_alias_audit.csv",
    mandatory_W_canonicalization_audit_csv = "mandatory_W_canonicalization_audit.csv",
    variable_source_registry_csv = "variable_source_registry.csv"
  ),
  
  # ---------------------------------------------------------------------------
  # Data source paths.
  # ---------------------------------------------------------------------------
  paths = list(
    wave1_inhome    = "M:/AddHealth/Data/Standard/Survey/W1/allwave1.xpt",
    # VERIFY BOTH actual constructed-file locations on the licensed enclave.
    race_w1         = "M:/AddHealth/Data/Standard/Constructed/race.xpt",
    famst_w1        = "M:/AddHealth/Data/Standard/Constructed/famst.xpt",
    birth_records   = "M:/AddHealth/Data/Standard/BirthRecords/brdw5.xpt",
    neighborhood_w1 = "M:/AddHealth/Data/Standard/Grouping/nhood1.xpt",
    inschool_w1     = "M:/AddHealth/Data/Standard/InSchool/Inschool.xpt",
    contextual_w1   = "M:/AddHealth/Data/Standard/Contextual/W1/Context1.xpt",
    health_w1       = "M:/AddHealth/Data/Standard/Contextual/W1/Health1.xpt",
    spatial_w1      = "M:/AddHealth/Data/Standard/Contextual/W1/Spatial.xpt",
    stchr95_w1      = "M:/AddHealth/Data/Standard/Contextual/W1/stchr95.xpt",
    polcon_w1       = "M:/AddHealth/Data/Standard/Contextual/W1/w1polcon.xpt",
    weights_w1      = "M:/AddHealth/Data/Standard/Weights/Homewt1.xpt",
    # Wave II weights (GSWGT2). File name to be confirmed in the enclave.
    weights_w2      = "M:/AddHealth/Data/Standard/Weights/Homewt2.xpt",
    school_admin_w1 = "M:/AddHealth/Data/Standard/InSchool/Schadm1.xpt",
    wave2_inhome    = "M:/AddHealth/Data/Standard/Survey/W2/wave2.xpt",
    wave3_inhome    = "M:/AddHealth/Data/Standard/Survey/W3/wave3.xpt",
    wave4_inhome    = "M:/AddHealth/Data/Standard/Survey/W4/wave4.xpt",
    wave5_inhome    = "M:/AddHealth/Data/Standard/Survey/W5/wave5.xpt",
    wave4_disposition = "M:/AddHealth/Data/Standard/Disposition/dsp4.xpt",
    verified_labor_status = NULL, # adjudicated CSV; required for status recoding
    # Fixed restricted-use NDI 2019 linkage path for the primary analysis.
    mortality       = "M:/AddHealth/Data/Standard/Surveillance/Ndi19i.xpt"
  ),
  # ---------------------------------------------------------------------------
  # Exposure: CES-D -> binary Depressed. Unchanged across all outcomes/waves.
  # ---------------------------------------------------------------------------
  exposure = list(
    cesd_items            = paste0("H2FS", 1:19),
    reverse_score_items   = c("H2FS4", "H2FS8", "H2FS11", "H2FS15"),
    nonresponse_codes     = c(6, 8, 9),
    cutpoint              = 19,
    # NA = one cut-off for everyone. F2c explicitly uses 19/21 as a
    # sensitivity, pending final measurement review; unknown sex uses the common cutoff.
    cutpoint_female       = NA_real_,
    sex_var               = "BIO_SEX",
    drop_missing_exposure = TRUE,
    exposure_mode = "wave2_only",
    wave3_cesd_items = paste0("H3SP", 5:13),
    wave3_cesd_reverse_items = c("H3SP7", "H3SP11"),
    wave3_cesd_missing_codes = c(6, 8, 9),
    wave3_cesd_cutpoint = 12,
    drop_from_candidates  = c("MHSum", paste0("H2FS", 1:19), paste0("H3SP", 5:13))
  ),
  
  # ---------------------------------------------------------------------------
  # OUTCOME FAMILY SYSTEM (v6)
  # ---------------------------------------------------------------------------
  # - `family` : one of the seven outcome families.
  # - `family_member` : for families with multiple nested binary thresholds
  # (EducationalAttainment, HealthStatus), which
  # threshold to use. NULL for single-outcome families.
  # - `waves` : post-exposure wave integer(s). Education and HealthStatus are
  # verified for Waves III-IV. Compensation, LaborForceParticipation, and
  # HoursWorked are verified for Wave IV only. "all" is family-aware and
  # expands only across verified supported waves.
  # - `families` : per-family configuration, including per-wave source
  # variable names and threshold definitions.
  # ---------------------------------------------------------------------------
  outcome = list(
    family        = "HoursWorked",  # primary toggle: select the outcome family
    family_member = NULL,            # used only for nested-binary families
    waves         = 4L,              # integer, integer vector, or "all"
    # hard stop if the selected outcome constructor is still a
    # placeholder and returns all missing values.
    stop_on_all_missing_outcome = TRUE,
    
    # Shared transform controls (used by families that produce a continuous Y)
    log_transform              = FALSE,  # legacy compatibility; keep FALSE
    compensation_transform     = "identity", # identity, log1p, or asinh
    compensation_asinh_scale   = 1000,
    compensation_exact_only    = FALSE,
    continuous_upper_quantile  = 0.995,
    # The primary continuous-outcome upper cap is the pooled analysis-weighted
    # observed-outcome quantile. It is not censoring-adjusted in the headline
    # analysis. Every cap calculation uses the same weighted Hyndman-Fan rule.
    continuous_cap_weighted    = TRUE,
    continuous_cap_censoring_adjusted = FALSE,
    continuous_cap_qrule       = "hf8",
    continuous_bound_eps       = 0,
    drop_from_candidates       = character(0),   # family constructors may add to this
    
    # Family definitions (per-wave source variables and any recoding maps)
    families = list(
      
      # ----- Educational Attainment -----
      # Three nested binary outcomes. All three are designated primary because
      # the paper emphasizes effect magnitude across the attainment distribution;
      # no multiplicity correction is imposed by this program.
      EducationalAttainment = list(
        type    = "binary_nested",
        members = list(
          at_least_hs           = list(label = "At least HS graduation", primary = TRUE),
          at_least_some_college = list(label = "At least some college", primary = TRUE),
          at_least_college_grad = list(label = "At least college graduation", primary = TRUE)
        ),
        # Wave III uses member-specific evidence. The constructor enforces
        # nesting: verified higher attainment establishes every lower threshold.
        # Wave IV uses the single H4ED2 attainment code.
        sources = list(
          "3" = c(highest_grade = "H3ED1",
                  high_school_equivalency = "H3ED2",
                  high_school_diploma = "H3ED3",
                  college_graduate = "H3ED5"),
          "4" = "H4ED2"
        ),
        # per-wave drop list. Each wave's outcome source is excluded
        # from W only when that wave is the outcome wave; other waves'
        # source vars remain available as confounders.
        drop_from_candidates_by_wave = list(
          "3" = c("H3ED1", "H3ED2", "H3ED3", "H3ED5"),
          "4" = "H4ED2"
        ),
        report_ratio_translations = TRUE,
        drop_from_candidates = character(0)
      ),
      
      # ----- Labor Force Participation / employment proxy -----
      # Wave IV is the sole production mapping, using H4LM6/H4LM11/H4LM14.
      # The historical Wave-III mapping remains documented below for source
      # compatibility but is hard-blocked by validation, the dispatcher, and the
      # constructor because it is not harmonized textbook labor-force participation.
      LaborForceParticipation = list(
        type    = "binary_single",
        members = NULL,
        report_ratio_translations = TRUE,
        definition_by_wave = c(
          `3` = "employment_10plus_proxy",
          `4` = "employment_10plus_or_temporarily_absent_or_unemployed_looking_proxy"
        ),
        sources = list(
          "3" = NULL,
          "4" = c(first_job_current = "H4LM6",
                  current_work = "H4LM11",
                  current_status = "H4LM14")
        ),
        wave3_codes = list(
          work_yes = 1L,
          work_no = 0L,
          missing = 7L
        ),
        wave4_codes = list(
          first_job_yes = 1L,
          current_work_yes = 1L,
          current_work_no = 0L,
          in_labor_force_status = c(1L, 2L, 3L, 5L),
          out_labor_force_status = c(4L, 6L, 7L, 8L, 9L),
          unresolved_status = 10L,
          lm6_missing = c(6L, 7L),
          lm11_missing = c(5L, 6L, 7L),
          lm14_missing = c(95L, 96L, 97L)
        ),
        drop_from_candidates_by_wave = list(
          "3" = character(0),
          "4" = c("H4LM6", "H4LM11", "H4LM14"),
          "5" = character(0)
        ),
        drop_from_candidates = character(0)
      ),
      
      # ----- Hours Worked -----
      # Wave-IV unconditional current weekly hours. Established nonworkers
      # receive 0. H4LM13 supplies total current hours for multiple-job workers
      # and H4LM19 supplies hours for one-job workers. The constructed outcome
      # is capped at 120 h/week. The historical Wave-III fields remain inert.
      HoursWorked = list(
        type    = "continuous",
        members = NULL,
        report_ratio_translations = TRUE,
        cap_hours = 120,
        natural_lower_bound = 0,
        natural_upper_bound = 120,
        lower_bound_rule = "natural",
        upper_bound_rule = "fixed",
        sources = list(
          "3" = NULL,
          "4" = c(first_job_current = "H4LM6", current_work = "H4LM11",
                  current_jobs = "H4LM12", total_hours = "H4LM13",
                  primary_job_hours = "H4LM19")
        ),
        wave3_codes = list(
          work_yes = 1L, work_no = 0L,
          work_missing = 7L,
          # H3LM16 is observed on a 0-90 numeric range, but H3LM7=1 defines
          # current paid work at >=10 h/week. Values 0-9 are therefore
          # recognized for audit purposes but not accepted as logically
          # consistent worker-hours outcomes.
          hours_observed_min = 0, hours_valid_min = 10, hours_valid_max = 90,
          hours_missing = c(96L, 97L, 98L, 99L)
        ),
        wave4_codes = list(
          first_job_yes = 1L,
          current_work_yes = 1L, current_work_no = 0L,
          current_jobs_valid = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 11L, 12L, 15L),
          current_jobs_total_hours_route = c(2L, 3L, 4L, 5L, 6L, 7L, 11L, 12L, 15L, 98L),
          current_jobs_missing = c(95L, 97L, 98L),
          total_hours_valid_min = 10, total_hours_valid_max = 120,
          total_hours_missing = c(995L, 997L, 998L),
          primary_hours_valid_min = 10, primary_hours_valid_max = 168,
          primary_hours_missing = c(995L, 996L, 997L, 998L)
        ),
        drop_from_candidates_by_wave = list(
          "3" = character(0),
          "4" = c("H4LM6", "H4LM11", "H4LM12", "H4LM13", "H4LM19"),
          "5" = character(0)
        ),
        drop_from_candidates = character(0)
      ),
      
      # Legacy name retained so old launch scripts fail with an explicit message;
      # UsualHours is hard-blocked and does not route to a production outcome.
      UsualHours = list(
        type    = "continuous",
        members = NULL,
        alias_for = "HoursWorked",
        cap_hours = 120,
        natural_lower_bound = 0,
        natural_upper_bound = 120,
        lower_bound_rule = "natural",
        upper_bound_rule = "fixed",
        sources = list(
          "3" = c(current_work = "H3LM7", main_job_hours = "H3LM16"),
          "4" = c(first_job_current = "H4LM6", current_work = "H4LM11",
                  current_jobs = "H4LM12", total_hours = "H4LM13",
                  primary_job_hours = "H4LM19")
        ),
        wave3_codes = list(
          work_yes = 1L, work_no = 0L,
          work_missing = 7L,
          # H3LM16 is observed on a 0-90 numeric range, but H3LM7=1 defines
          # current paid work at >=10 h/week. Values 0-9 are therefore
          # recognized for audit purposes but not accepted as logically
          # consistent worker-hours outcomes.
          hours_observed_min = 0, hours_valid_min = 10, hours_valid_max = 90,
          hours_missing = c(96L, 97L, 98L, 99L)
        ),
        wave4_codes = list(
          first_job_yes = 1L,
          current_work_yes = 1L, current_work_no = 0L,
          current_jobs_valid = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 11L, 12L, 15L),
          current_jobs_total_hours_route = c(2L, 3L, 4L, 5L, 6L, 7L, 11L, 12L, 15L, 98L),
          current_jobs_missing = c(95L, 97L, 98L),
          total_hours_valid_min = 10, total_hours_valid_max = 120,
          total_hours_missing = c(995L, 997L, 998L),
          primary_hours_valid_min = 10, primary_hours_valid_max = 168,
          primary_hours_missing = c(995L, 996L, 997L, 998L)
        ),
        drop_from_candidates_by_wave = list(
          "3" = c("H3LM7", "H3LM16"),
          "4" = c("H4LM6", "H4LM11", "H4LM12", "H4LM13", "H4LM19"),
          "5" = character(0)
        ),
        drop_from_candidates = character(0)
      ),
      
      # ----- Compensation (earnings) -----
      # Continuous annual earnings in raw dollars. Wave 4 is the verified primary source.
      Compensation = list(
        type    = "continuous",
        members = NULL,
        sources = list(
          "3" = NULL,                                                 # PLACEHOLDER: not measured at Wave 3?
          "4" = list(exact_var = "H4EC2", bracket_var = "H4EC3"),
          "5" = list(exact_var = "H5EC2", bracket_var = "H5EC3")      # PLACEHOLDER for Wave 5
        ),
        exact_valid_min = 0,
        exact_valid_max = 999995,
        exact_missing_codes = c(9999996, 9999998),
        bracket_valid_codes = as.character(1:12),
        bracket_missing_codes = c(96, 97, 98),
        bracket_map = c(`1` = 2500, `2` = 7500, `3` = 12500, `4` = 17500,
                        `5` = 22500, `6` = 27500, `7` = 35000, `8` = 45000,
                        `9` = 62500, `10` = 87500, `11` = 125000, `12` = 175000),
        earnings_floor_for_log = 0.1,
        natural_lower_bound = 0,
        natural_upper_bound = Inf,
        lower_bound_rule = "natural",
        upper_bound_rule = "weighted_observed_quantile",
        report_ratio_translations = TRUE,
        drop_from_candidates_by_wave = list(
          "3" = character(0),
          "4" = c("Earnings", "EarningsSource", "H4EC2", "H4EC3"),
          "5" = c("Earnings", "H5EC2", "H5EC3")
        ),
        drop_from_candidates = c("Earnings", "EarningsSource", "H4EC2", "H4EC3")   # legacy fallback
      ),
      
      # ----- Health Status -----
      # Binary indicator for at least good self-rated health.
      HealthStatus = list(
        type    = "binary_nested",
        members = list(
          at_least_good = list(label = "At least good health", primary = TRUE)
        ),
        sources = list(
          "3" = "H3GH1",
          "4" = "H4GH1"
        ),
        drop_from_candidates_by_wave = list(
          "3" = "H3GH1", "4" = "H4GH1"
        ),
        report_ratio_translations = TRUE,
        drop_from_candidates = character(0)
      ),
      
      # ----- Mental Health -----
      # PLACEHOLDER: fill in per-wave source variables and recoding rules.
      MentalHealth = list(
        type    = "continuous",  # change to "binary_single" if using a dichotomous measure
        members = NULL,
        sources = list(
          "3" = NULL, "4" = NULL, "5" = NULL  # PLACEHOLDER: fill in per-wave items
        ),
        # PLACEHOLDER: when source vars are filled in, mirror them here.
        drop_from_candidates_by_wave = list(
          "3" = character(0), "4" = character(0), "5" = character(0)
        ),
        drop_from_candidates = character(0)
      ),
      
      # ----- Substance Use -----
      SubstanceUse = list(
        type    = "binary_single",
        members = NULL,
        sources = list(
          "3" = NULL, "4" = NULL, "5" = NULL  # PLACEHOLDER: fill in per-wave items
        ),
        drop_from_candidates_by_wave = list(
          "3" = character(0), "4" = character(0), "5" = character(0)
        ),
        drop_from_candidates = character(0)
      )
    )  # end families
  ),
  
  # ---------------------------------------------------------------------------
  # Preprocessing.
  # ---------------------------------------------------------------------------
  preprocessing = list(
    factor_unique_threshold = 10L,
    numeric_missing_scheme  = "dual_indicators",
    numeric_imputation      = "median",
    factor_missing_label    = "Missing",
    factor_other_label      = "_Other_",
    
    # Source-informed exact-code missing classifier. The old implementation
    # matched numeric SUFFIXES, so ordinary values such as 196 or 22,198 were
    # falsely treated as 96/98. This classifier never uses suffixes. It learns
    # exact missing-code families once on the complete Wave I merge, using:
    #   * Add Health questionnaire-name structure (H1*, PA*, PB*, S<digit>*,
    #     A<digit>*),
    #   * the existing long-factor/forced-factor declarations,
    #   * observed response support, and
    #   * exact wider sentinel blocks (996-999, 9996-9999, ...).
    # Common skips remain skips even when they exceed 20% of observations.
    # Finite values from contextual/continuous sources remain substantive by
    # default unless a questionnaire-source exact sentinel block is supported.
    missing_classifier = "global_source_informed_exact_v1",
    # Semantic code meanings are frozen once from the complete Wave I merge
    # before Wave II exposure restriction, fold creation, or any screening.
    global_missing_dictionary = NULL,
    # In production every raw Wave I candidate must have a frozen semantic
    # rule. Only explicitly derived variables may use native-missing-only rules.
    global_missing_dictionary_required = TRUE,
    # the elapsed-time date variables (EL_*) are derived, native-missing only.
    global_missing_dictionary_native_only_patterns = c("__tsin$", "__tcos$", "^EL_(H1|PC)[A-Z0-9_]+$"),
    auto_questionnaire_max_unique = 30L,
    auto_questionnaire_max_unique_prop = 0.01,
    auto_categorical_max_abs_value = 100,
    auto_integer_like_min_prop = 0.99,
    auto_integer_tolerance = 1e-8,
    auto_special_code_max_digits = 7L,
    auto_percentage_min_unique = 20L,
    auto_percentage_min_span = 50,
    auto_dense_small_count_min_unique = 8L,
    auto_dense_small_count_max_value = 20L,
    questionnaire_name_patterns = c(
      "^H1[A-Z0-9_]",   # Wave I in-home questionnaire items
      "^PA[0-9]",       # parent questionnaire section A
      "^PB[0-9]",       # parent questionnaire section B
      "^S[0-9]",        # in-school questionnaire items; excludes SGB/STC
      "^A[0-9]"         # school-administrator questionnaire items
    ),
    questionnaire_name_exclude_patterns = c(
      "^AID$", "^ASCHLCDE$", "^COMMID(?:\\.|$)"
    ),
    explicit_questionnaire_vars = character(0),
    # Codebook-documented variables where a substantive response can share an
    # exact numeric value with a reserve code. These are DIAGNOSTIC FLAGS only:
    # the data cannot distinguish the two meanings, so the automated rule still
    # follows the conventional reserve-code interpretation but reports the
    # ambiguity for transparent limitation/audit review.
    known_codebook_overlap_vars = c(
      "H1GH45", "H1TO7", "H1TO16", "H1EE5", "H1EE7", "H1EE8",
      "H1IR8A", "H1IR8B", "H1IR8C", "H1IR8D", "H1IR10", "H1IR13"
    ),
    # Ambiguous documented overlaps are preserved as substantive values rather
    # than silently recoded. They remain prominently flagged in the dictionary
    # audit for targeted review.
    known_overlap_policy = "preserve_as_substantive",
    # long_factors controls factorization. Most entries are questionnaire
    # categories, but COMMID is an identifier and must not inherit response-code
    # missingness merely because it is factorized.
    nonquestionnaire_long_factors = c("COMMID.x", "COMMID.y"),
    
    # Exact conventional one- and two-digit families. Wider families
    # (996-999, 9996-9999, ..., through auto_special_code_max_digits)
    # are generated automatically and are never matched by suffix.
    factor_skip_code_low    = 7L,
    factor_refusal_codes_low  = c(6L, 8L, 9L),
    factor_skip_code_high   = 97L,
    factor_refusal_codes_high = c(96L, 98L, 99L),
    
    # Special-code retention for factors. If a learned exact skip code
    # (7, 97, 997, 9997, ...) appears often enough, it is preserved
    # as its own factor level (called factor_skip_label) instead of being
    # collapsed into the generic "Missing" bucket. This keeps the
    # information that "this respondent was legitimately skipped" available
    # to the model without exploding the design matrix with rare-code
    # dummies.
    # `factor_special_code_min_n` : skip code must appear in at least
    # this many rows to be retained.
    # `factor_special_code_min_prop` : OR at least this fraction of rows
    # (whichever criterion fires first).
    factor_skip_label                = "Skip",
    factor_special_code_min_n        = 30L,
    factor_special_code_min_prop     = 0.02,
    
    # Resolve .x/.y name collisions only after auditing the paired values.
    # Agreeing pairs are coalesced into .x; conflicting or unverifiable pairs
    # are retained separately so no information is silently discarded.
    remove_duplicate_y_suffix_columns = TRUE,
    constant_variance_tol   = 1e-10,
    scale_eps               = 1e-12,
    sanitize_column_names_for_model_matrix = TRUE,
    # v6 Fix C: drop rows with invalid sampling weights at dataset-build time
    # so every downstream stage sees the same analytic sample.
    drop_invalid_weights_at_build = TRUE,
    long_factors = c(
      "H1HR3A","H1HR5A","H1HR13","H1GI12","H1NM4","H1NF4","H1RM1","H1RM3","H1RM4",
      "H1RF1","H1RF3","H1RF4","H1RI5A_1","H1RI5A_2","H1RI5A_3","H1RI15_1","H1RI29A1",
      "H1RI29B1","H1RI29C1","H1RI15_2","H1RI15_3","H1RX5A_1","H1RX15_1","H1RX5A_2",
      "H1RX15_2","H1RX5A_3","H1RX15_3","H1RE1","PA12","PA22","PB7","PB8","COMMID.x",
      "COMMID.y","H1TO37","H1TO34","H1TO30","H1TO2","H1TO40","H1FV14M","H1FV14Y"
    ),
    force_factor_prefixes = c("H1HR6")
  ),
  
  # ---------------------------------------------------------------------------
  # Rough-screen helper settings used by nested fold-specific screening and diagnostics.
  # ---------------------------------------------------------------------------
  rough_prescreen = list(
    seed                    = NULL,
    # Rough-screen internal CV folds. 2 is ~1/3 faster than 3 and ranks the
    # strong signals near-identically (the screen is a filter, not the final
    # estimator). NOTE: fewer folds => sparser per-fold designs => more
    # constant/duplicate dummies => more rank-deficiency downstream. That is
    # now handled (SL.glm dropped from Q; ridge screen has maxit=1e6), so 2
    # is safe. Left at 3 as a conservative default; set 2 to reduce runtime.
    folds                   = 3L,
    binomial_eps            = 1e-15,
    # iteration / convergence controls for the per-variable ridge
    # logistic fit in screen_binom_linear. The previous hard-coded maxit=10000
    # caused "Convergence not reached / empty model" warnings on sparse-factor
    # variables at the 13,500-row scale. 1e6 removes the iteration ceiling as a
    # practical constraint; the ridge penalty keeps each fit well-posed.
    glmnet_maxit            = 1000000L,
    glmnet_thresh           = 1e-5,
    # ridge penalty for the per-variable screen fit. Raised from the
    # old hard-coded 0.01 because maxit=1e6 still failed ~75 fits/fold: the
    # cause is ill-posed fits (separation/collinearity on rare indicators),
    # not iteration budget. A strong ridge makes each fit strongly convex and
    # convergent. For a ranking screen the exact value is immaterial.
    ridge_lambda            = 1.0,
    create_plots            = FALSE,
    save_plots_to_file      = FALSE,
    cutoff_rule             = "topk",
    min_score               = 0,
    max_keep                = 120L,
    cluster_aware_folds     = TRUE,
    plot_exposure_png       = "rough_prescreen_exposure_knee.png",
    plot_outcome_png        = "rough_prescreen_outcome_knee.png"
  ),
  
  # ---------------------------------------------------------------------------
  # Final W preprocessing after nested rough screening.
  # These settings are used only to build the numeric model matrix for Q/g/pi.
  # They are intentionally conservative for a small, high-collinearity dataset.
  # ---------------------------------------------------------------------------
  final_preprocess = list(
    # exact duplicate processed columns (for example identical "legitimate
    # skip" dummies of items sharing a skip pattern) are dropped from the double-lasso and
    # final nuisance designs (first kept; forced and protected columns never dropped; the
    # same column set is applied to validation rows). No information is removed.
    drop_duplicate_design_columns     = TRUE,
    rare_level_min_n                  = 25L,
    # for treatment/missingness designs, factor levels with too few
    # exposed observations in the training fold are collapsed to _Other_.
    # This reduces separation and tiny-cell propensity instability.
    factor_min_exposed_per_level      = 20L,
    # Seven permits a four-category H1FS item plus Missing, Skip, and
    # _Other_ without collapsing a substantive baseline-depression category.
    factor_max_levels_after_collapse  = 7L,
    numeric_min_observed_n            = 40L,
    numeric_min_observed_prop         = 0.10,
    winsor_probs                      = c(0.01, 0.99),
    winsorize_binary_numeric          = FALSE
  ),
  
  # ---------------------------------------------------------------------------
  # Final CV-TMLE.
  # ---------------------------------------------------------------------------
  final_tmle = list(
    vfolds                       = 5L,
    internal_superlearner_folds  = 3L,
    # Internal nuisance-model CV is always whole-PSU cluster aware. This field
    # is retained only for cache compatibility and validation requires TRUE.
    cluster_aware_internal_cv    = TRUE,
    outer_fold_balance_on_weights = FALSE,
    internal_fold_balance_on_weights = FALSE,
    # Whole-PSU fold assignment is size-first. Treatment/outcome-observation
    # support is a hard acceptance condition, not an objective that may trade
    # away fold size. These limits reject pathological allocations such as
    # three near-empty validation folds.
    fold_max_attempts             = 500L,
    # At each greedy assignment, candidate folds must be within this fraction
    # of the best projected total size before treatment/censoring balance is
    # considered. This makes size balance lexicographically primary.
    fold_projected_size_tolerance_prop = 0.02,
    fold_max_size_ratio           = 1.60,
    fold_max_size_deviation_prop  = 0.35,
    fold_internal_max_size_ratio  = 1.75,
    fold_internal_max_size_deviation_prop = 0.45,
    fold_min_active_cell_n        = 1L,
    
    # Reviewer-responsive nested screening inside each final TMLE outer fold.
    # The rough screen is a broad first pass, not a causal variable selector.
    # Exposure-only predictors are NOT force-selected because strong A-only
    # predictors may behave like instruments. Candidates are driven by outcome
    # prediction, outcome-observation prediction, and joint A/Y ranking.
    nested_rough_prescreen_in_final_cv = TRUE,
    # rough-screen internal CV folds 3 -> 2. The rough screen is a
    # ranking filter, not the final estimator; 2-fold ranks the strong signals
    # near-identically to 3-fold and is ~1/3 faster, which offsets the larger
    # caps below. Robustness-neutral.
    rough_folds                   = 2L,
    # retention caps raised for the 13,500-row regime (were sized for a
    # 1,500-row sample). A richer pool reaches the multivariable elastic-net union screen; the
    # FINAL model size is governed by the processed-column cap, so these do not
    # enlarge the expensive nuisance fits. Near-free on runtime (rough screen
    # is cheap relative to SuperLearner).
    rough_top_n_outcome           = 120L,
    rough_top_n_missingness       = 40L,
    rough_top_n_joint_AY          = 60L,
    rough_top_n_exposure_only     = 0L,
    
    # Exposure-predictive candidates are allowed into the nested multivariable
    # elastic-net step for union screening, but are not directly forced into
    # final W by the marginal rough screen.
    rough_top_n_exposure_for_lasso = 90L,
    
    # Fully data-driven redundancy control. Variables are represented by a
    # one-dimensional empirical signature learned from the fold's training
    # rows; variables whose signatures are too correlated with already-kept
    # variables are skipped greedily. No manual domain grouping is used.
    rough_redundancy_control      = TRUE,
    # 0.75 -> 0.90. The 0.75 threshold dropped ~50-63% of the rough
    # pool, which can discard genuine confounders that merely share a dominant
    # signature direction with another variable. At 13,500 rows there are
    # enough degrees of freedom to keep more correlated variables. The later
    # rough-variable and processed-column budgets provide the principal size
    # controls; this threshold is only a conservative redundancy filter.
    rough_redundancy_cor_threshold = 0.90,
    # redundancy handling switched from a greedy, rank-order-dependent
    # "keep-first" filter to DETERMINISTIC correlation clustering. The greedy
    # filter kept whichever member of a correlated cluster ranked first, but the
    # rank came from fold-dependent screening scores, so a different seed kept a
    # different cluster member -> the dominant source of seed churn in the ATT.
    # Clustering assigns variables to clusters by their correlation structure
    # (order-independent, seed-independent) and picks a deterministic
    # representative per cluster, eliminating that churn. The cor threshold
    # above is reused as the clustering cut (a cluster is a set of variables all
    # mutually correlated above the threshold under complete linkage). Complete
    # linkage is deliberately conservative: it only groups variables that are
    # ALL mutually highly correlated, protecting weakly-correlated substantive
    # confounders (e.g. baseline mental-health items) from being absorbed.
    redundancy_method             = "cluster",       # "cluster" or "greedy" (legacy)
    redundancy_linkage            = "complete",      # complete = conservative; protects real confounders
    cluster_dedupe_max_vars       = 6000L,           # skip pre-score clustering above this many SUBSTANTIVE candidates (runtime guard; indicators excluded from count)
    # 120 -> 180. Lets a richer pool reach the redundancy filter and
    # LASSO. Final model size is governed by the processed-column cap, not
    # this, so a larger pool does not enlarge the expensive nuisance fits.
    rough_candidate_pool_max      = 180L,
    
    # fold-specific, data-driven prefilter before the expensive
    # nested rough screen. This removes variables that are unusable within a
    # training fold because they are nearly all missing, constant, exact
    # duplicates, or have too little observed variation.
    rough_prefilter_enable        = TRUE,
    rough_prefilter_max_missing_prop = 0.95,
    rough_prefilter_min_observed_n   = 30L,
    rough_prefilter_min_unique       = 2L,
    rough_prefilter_min_nonmodal_n   = 3L,
    rough_prefilter_drop_exact_duplicates = TRUE,
    # Sparse treatment-by-level support is audited but is not used to delete
    # an entire candidate variable in the primary analysis. Dropping a genuine
    # confounder merely because one level is rare in one treatment arm can hide
    # a positivity problem rather than solve it. Set above zero only in a
    # clearly labelled sensitivity analysis.
    rough_prefilter_two_arm_min_n    = 0L,
    rough_prefilter_two_arm_max_levels = 3L,
    rough_screen_batch_size       = 500L,
    
    # Optional nested multivariable elastic-net screen after the rough screen.
    # Within the retained marginal candidate pool, it can identify conditional
    # associations not apparent from each variable's marginal rank. It is fit
    # only on the outer training rows: fit A~W, Y~W, and delta_Y~W and take the
    # union. Exposure-ranked candidates enter final W only through an allowed
    # multivariable or outcome/missingness pathway.
    nested_lasso_after_rough      = TRUE,
    screen_mode                   = "double_lasso",
    double_lasso_include_exposure = TRUE,
    double_lasso_include_delta    = TRUE,
    # two more lassos in the double lasso. Participation: works (outcome > 0)
    # among non-structural-zero respondents; structural zero: death, military, prison, abroad,
    # institution, on everyone. Only fitted for a continuous outcome with observed zeros.
    double_lasso_include_participation = TRUE,
    double_lasso_include_structural_zero = TRUE,
    double_lasso_align_rows = TRUE,
    double_lasso_alpha            = 1,
    double_lasso_lambda_choice    = "lambda.min",
    double_lasso_folds            = 5L,
    double_lasso_max_columns      = 50000L,
    # screen_mode = "outcome_adaptive_lasso" replaces the
    # cascade by the outcome-adaptive lasso (Shortreed and Ertefaie 2017) for the
    # exposure model: a ridge regression of the outcome on all candidates gives
    # standardized coefficients b_j; the exposure lasso uses penalty factors
    # 1/|b_j|^gamma, so variables that predict only exposure are penalized out;
    # the penalty level is chosen by the weighted absolute mean difference (wAMD)
    # under ATT weights. The adjustment set is the union of these selections, the
    # outcome and response lassos (as in double_lasso), and the mandatory set.
    # Tuning follows Shortreed and Ertefaie (2017) and the oalasso package: a
    # grid of penalty levels lambda_n = n^delta, each paired with the adaptive
    # exponent gamma = 2 * (oal_gamma_factor - delta + 1), chosen by wAMD.
    oal_delta_grid                = c(0.49, 0.25, -0.25, -0.5, -0.75, -1, -2, -5, -10),
    oal_gamma_factor              = 2,
    # Ridge penalties for the generalized outcome-adaptive lasso (GOAL; Balde, Yang and
    # Lefebvre 2023), naive version by data augmentation. 0 alone = plain OAL. The
    # authors' grid is c(0, 10^c(-2, -1.5, -1, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 1)).
    oal_lambda2_grid              = 0,
    oal_exclude_log_penalty       = log(100),
    # divide the ridge outcome coefficients by the weighted SD
    # of the outcome, so the adaptive weights do not depend on its units.
    oal_standardize_outcome       = TRUE,
    drop_items_when_summary       = TRUE,
    drop_birthweight_parts_when_forced = TRUE,
    # pre-specified W override. NULL = use the data-driven nested
    # screen (default). Set to a character vector of variable names to bypass
    # selection entirely and use a fixed, theoretically-motivated confounder
    # set (used by the pre-specified-W sensitivity scenario).
    prespecified_W                = NULL,
    # (protected_W): a character vector of variable names to (a) union into
    # the selected W and (b) exempt from the processed-column cap, WITHOUT
    # disabling the data-driven screen (unlike prespecified_W, which replaces it).
    # NULL = no-op (default; production runs unchanged). Set to the baseline
    # mental-health block names for the forced-MH-block sensitivity.
    # protected_W is now RESOLVED from cfg$analysis$protected_W_mode via
    # resolve_protected_W(). These two entries define the candidate sets; do
    # not edit protected_W directly.
    protected_W_items             = paste0("H1FS", 1:19),
    protected_W_summary           = "MHSum_W1",
    protected_W                   = paste0("H1FS", 1:19),
    # All variables returned by get_mandatory_W() bypass screening and the
    # optional processed-column budget. protected_W remains the subset whose
    # substantive factor levels must be preserved exactly.
    mandatory_W_bypass_screening      = TRUE,
    protected_W_bypass_screening      = TRUE,
    # Preserve every observed substantive level of protected H1FS factors.
    # These variables bypass rare-level, sparse-exposure, and maximum-level collapsing.
    protected_W_preserve_substantive_levels = TRUE,
    # current settings alpha = 0.5 and maxit = 1e6 (raised from 0.25 and
    # 1e5 to fix the empty-model / non-convergence failures seen at the 13,500-row scale),
    # with lambda.min (below), not lambda.1se.
    lasso_screen_alpha            = 0.50,
    lasso_screen_nlambda          = 100L,
    lasso_screen_glmnet_maxit    = 1000000L,
    # lambda.min (was lambda.1se). In CAUSAL screening, a false negative
    # (dropping a true confounder that is a weak outcome predictor) biases the
    # estimate, whereas a false positive (keeping an irrelevant variable) only
    # costs a little efficiency. lambda.1se is more parsimonious but more likely
    # to drop weak-but-real confounders -- the opposite of what union screening
    # is meant to protect. lambda.min is the more inclusive, confounding-safe
    # choice and is used as primary.
    lasso_screen_lambda_choice    = "lambda.min",
    lasso_screen_folds            = 5L,
    lasso_screen_include_delta    = TRUE,
    lasso_screen_min_vars         = 30L,
    lasso_screen_max_vars         = 130L,
    lasso_screen_max_processed_cols = 240L,
    
    # Raw-variable cap after the rough pool is augmented and prioritized by
    # the A, Y, and delta elastic-net selections. Elastic-net nonselection does
    # not automatically remove a rough-pool variable.
    rough_max_total_vars          = 150L,
    # Nonprotected processed-column engineering budget. It is not justified by
    # an events-per-column formula; stability is assessed through held-out nuisance
    # performance, convergence, positivity, ESS diagnostics, and budget sensitivities.
    # Protected H1FS columns
    # are reported separately and may sit on top of this allowance. This is not
    # described as an events-per-parameter validity rule.
    final_max_processed_columns  = 260L,
    # Legacy raw-count events-per-column logic is deliberately disabled.
    use_epp_cap                  = FALSE,
    rough_min_total_vars          = 10L,
    nested_rough_selection_log_csv = "nested_rough_selection_log.csv",
    # how often each variable is selected across the outer folds.
    selection_frequency_csv = "selection_frequency.csv",
    # one row per numeric variable and outer fold of the final design,
    # with the training-fold caps (final_preprocess$winsor_probs), how many training values
    # each cap moved, and the training mean and SD used to standardize. Counts below the
    # minimum cell are blanked. NULL writes no file. Output only; no model input changes.
    numeric_recipe_audit_csv = "numeric_recipe_audit.csv",
    numeric_recipe_audit_min_cell = 10L,
    cluster_assignment_log_csv = "cluster_assignments.csv",
    
    min_treated_warning_n        = 30L,
    min_observed_treated_warning_n = 20L,
    internal_fold_min_treated_warning_n = 8L,
    internal_fold_min_observed_treated_warning_n = 6L,
    min_ess_treated_train_warning = 20,
    min_ess_treated_valid_warning = 10,
    fail_on_nuisance_fallback = TRUE,
    g_lower                      = 0.025, # fixed-rule value and sensitivity comparator
    g_lower_rule                 = "sample_size",
    g_lower_sample_size_constant = 5,
    # the broad and residual outcome candidates are switched
    # off. Both choose their variables with the outcomes of all outer-training
    # rows, including the inner validation rows that later score them, so their
    # inner cross-validated risk is optimistic and their ensemble weights are
    # inflated (the residual candidate took 0.35-0.77 of the weight yet raised
    # outer held-out error). The code is kept, but they are no longer candidates.
    broad_Q_candidate            = FALSE,
    broad_Q_max_raw              = 300L,
    broad_Q_max_processed        = 520L,
    # One extra candidate: reuse Q ensemble residuals, screen ONCE per outer
    # training fold, then fit the fixed design on the existing inner PSU folds.
    # No ATT/p-value selects its weights. Inner risk is not fully nested over screening.
    residual_Q_candidate         = FALSE,
    residual_Q_pilot_max_raw     = 300L, # legacy setting; no separate pilot is fitted
    residual_Q_add_max_raw       = 150L,
    residual_Q_max_processed     = 520L,
    g_upper                      = 0.975,
    pi_lower                     = 0.025,
    pi_upper                     = 0.999,
    positivity_warning_threshold = 0.05,
    positivity_warning_fraction  = 0.10,
    
    # positivity remediation. The 13,500-row run showed ~50% of rows
    # with g*pi1 < 0.05 (treated-arm non-overlap). Two diagnostics are added:
    # (1) report the ATT alongside the ATE. The ATT only needs overlap
    # where treated units exist and is far better identified at 9%
    # prevalence.
    # (2) optionally trim to a common-support propensity band and report
    # the trimmed-sample ATE. Rows with g outside [lo, hi] are dropped
    # from the targeted means and the EIF.
    # DEFAULT HEADLINE: the ATT via joint-component CV-TMLE
    # (primary_estimand = "att"). The full-sample ATE, trimmed ATE, plug-in,
    # AIPW, and one-step ATT remain explicitly labeled secondary estimates.
    # Changing primary_estimand changes the estimand reported in the headline.
    report_att                   = TRUE,
    trim_enable                  = TRUE,
    trim_g_lower                 = 0.05,
    trim_g_upper                 = 0.95,
    # which estimand is the HEADLINE (estimate/se/ci/p in the main
    # result row and console summary). "ate" = full-sample ATE; "trimmed" =
    # overlap-trimmed ATE; "att" = ATT (the setting used here). The
    # other estimands remain available as columns regardless of this choice.
    # Choosing "trimmed" or "att" changes the ESTIMAND being reported as the
    # headline -- make this choice deliberately and state it in the methods.
    # headline set to the ATT. The research question concerns an
    # intervention that prevents/remits depression among those who have it, so
    # policy-relevant population is the treated (the depressed). The ATT is
    # the estimand matching that population and does not require treatment-side
    # support for individuals who would never be treated, although adequate
    # comparable-control support for treated individuals remains an empirical
    # requirement checked by the ATT diagnostics. Its SE is the REGION-stratified,
    # PSUSCID-clustered survey-design EIF SE computed in the ATT block, with
    # centering and pi-set-to-one wiring checks. The full ATE, trimmed ATE, ATT,
    # plug-in, and AIPW all remain reported as columns; the trimmed ATE and the
    # band-sensitivity scenarios become supporting robustness analyses.
    primary_estimand             = "att",
    # The headline ATT estimator is fixed to joint-component CV-TMLE.
    # The one-step AIPTW estimate is still computed and reported as a labeled
    # diagnostic comparator, but it cannot be selected as the headline because
    # the policy-facing component percentages and targeting diagnostics are
    # defined from the joint CV-TMLE component means.
    att_estimator                = "tmle",
    # when TRUE, the trimmed ATE re-fits the TMLE fluctuation on the
    # in-support rows so it is a formally targeted estimate of the trimmed
    # estimand, rather than reusing the full-sample epsilon. Recommended TRUE
    # whenever the trimmed ATE is used as anything more than a rough check.
    retarget_trimmed             = TRUE,
    
    # Strict numerical checks for raw-dollar ATT targeting and percentage effects.
    target_score_tol             = 1e-10,
    att_eif_center_tol_scaled    = 1e-8,
    target_root_max_expand       = 60L,
    percentage_primary           = "prevention_gain",
    
    # Bounds applied to held-out Q predictions before logit targeting.
    Q_pred_lower                 = 0.005,
    Q_pred_upper                 = 0.995,
    Q_clip_warning_fraction      = 0.01,
    Q_clip_review_fraction       = 0.05,
    
    use_fold_checkpoints         = TRUE,
    gc_after_fold                = TRUE,
    # Genuine total matrix safety guard, including protected columns.
    hard_max_processed_columns   = 450L,
    results_csv                  = "cv_tmle_results.csv",
    cluster_eic_rds              = "cluster_eic.rds",
    per_fold_sl_log_csv          = "per_fold_sl_log.csv",
    overlap_diagnostics_csv      = "overlap_diagnostics.csv",
    # respondent-level overlap file off by default (data governance).
    write_row_level_overlap      = FALSE,
    candidate_prefilter_log_csv  = "candidate_prefilter_log.csv",
    fold_support_log_csv         = "fold_support_log.csv",
    internal_fold_support_log_csv = "internal_fold_support_log.csv"
  ),
  
  learners = list(
    auxiliary_use_mean = TRUE, auxiliary_use_glmnet = TRUE,
    auxiliary_use_glm_forced_set = FALSE,
    auxiliary_use_ranger = TRUE,
    auxiliary_penalize_A = FALSE,
    # Policies: builtin, family_object, fallback (builtin then family object on unusable fit).
    # The retry preserves the call's statistical settings, including CV folds and penalties.
    glmnet_solver = list(
      auxiliary = "family_object",
      g = "fallback", pi = "fallback", Q_binary = "fallback",
      Q_gaussian = "builtin", nested_screen_binary = "builtin",
      nested_screen_gaussian = "builtin", rough_screen_binary = "builtin",
      outcome_adaptive_binary = "builtin", outcome_adaptive_gaussian = "builtin",
      completion_binary = "builtin"
    ),
    auxiliary_glmnet_maxit = 1000000L,
    binary_metalearner = "NNloglik_convex",
    glm_normalize_weights = TRUE,
    # the convex log-likelihood meta-learner (binary_metalearner =
    # "NNloglik_convex") optimises with the weights divided by their mean. With raw
    # survey-scale weights it stopped at its starting point, all weight on the single best
    # learner. FALSE restores that behaviour.
    metalearner_normalize_weights = TRUE,
    # use_glm set FALSE for Q. Stock SL.glm fits an unregularized glm
    # on the full dummy-expanded W; on rank-deficient per-fold designs (more
    # common after reducing rough-screen folds, which shrinks each fold's
    # sample and leaves constant/duplicated dummies) predict.glm emits
    # "prediction from rank-deficient fit" warnings and can yield unstable
    # predictions. SL.glmnet.fixed (elastic net) is the regularized
    # replacement and cannot be rank-deficient. g and pi already excluded glm.
    Q  = list(use_mean = TRUE, use_glm = FALSE, use_glmnet = TRUE,
              use_ranger = TRUE, use_xgboost = TRUE,
              use_glmnet_control_arm = FALSE,
              use_ranger_control_arm = FALSE,
              use_xgboost_control_arm = FALSE,
              use_xgboost_rich = FALSE, use_earth = FALSE,
              use_gam = FALSE, use_gam_forced_set = TRUE, use_glm_forced_set = FALSE,
              # hurdle option 2. A two-part candidate (logistic elastic net for
              # working x elastic net for hours among workers, both with A) in the outcome library.
              use_twopart_glmnet = TRUE,
              use_twopart_xgboost = TRUE,
              use_svm = FALSE, use_nnet = FALSE),
    # use_glm_forced_set adds an unpenalised logistic regression on the
    # forced set (Wave I total plus NAMED_CONFOUNDER_SET) to the propensity library. With
    # few columns it is stable and close to calibrated, so the ensemble has one component
    # whose scores are not compressed (forests, shallow boosting and penalised models are).
    g  = list(use_mean = TRUE, use_glm = FALSE, use_glmnet = TRUE, use_glm_forced_set = FALSE,
              use_glmnet_h1fs = FALSE,
              # FLAGGED FOR SWITCHING OFF. In every toy-world run so far the
              # propensity forest and boosting got zero weight in every fold (the elastic net took
              # 1.000) and together cost 5-7 min per fold on klone (run hurdle_v45, 27 October).
              # They stay on until the real-data weights are seen: the run-end [library check] line
              # reports any learner with zero weight in every fold. Set both FALSE to switch them off.
              use_ranger = TRUE, use_xgboost = TRUE,
              use_earth = FALSE,
              use_gam = FALSE, use_gam_forced_set = TRUE,   
              use_svm = FALSE, use_nnet = FALSE),
    pi = list(use_mean = TRUE, use_glm = FALSE, use_glmnet = TRUE,
              use_glmnet_A_unpenalized = FALSE,
              dual_fit_A_unpenalized = FALSE,
              use_ranger = FALSE, use_xgboost = TRUE, use_earth = FALSE,
              use_gam = FALSE, use_glm_forced_set = FALSE,   
              use_svm = FALSE, use_nnet = FALSE),
    glmnet  = list(alpha = 0.5, nlambda = 30L, lambda_min_ratio = 0.01, lambda_choice = "min",
                   maxit = 100000L, standardize = TRUE, internal_folds = 5L,
                   slow_fit_seconds = 120),
    glmnet_h1fs = list(h1fs_penalty_multiplier = 0.25),
    glmnet_pi_A = list(A_penalty_multiplier = 0.0),
    ranger  = list(num.trees = 500L, always_split_A = TRUE),
    xgboost = list(ntrees = 300L, max_depth = 3L, shrinkage = 0.05,
                   min_child_weight = 20, subsample = 0.8, colsample_bytree = 0.5,
                   early_stopping_rounds = 30L, holdout_fraction = 0.2,
                   fallback_ntrees = 150L),
    # Optional Q-only sensitivity learner. It is registered under a distinct
    # SuperLearner name so enabling it does not alter g or pi.
    xgboost_rich = list(ntrees = 250L, max_depth = 3L, shrinkage = 0.04,
                        min_child_weight = 10),
    # earth (MARS) MUST stay off at this scale. On a 13,500-row x
    # ~200-column dummy-heavy design its forward-pass knot search ran 35-88
    # HOURS per fold and dominated total runtime (~330h for one scenario).
    # Do not set learners$Q$use_earth = TRUE on the full sample.
    earth   = list(degree = NULL, nprune = NULL),
    gam     = list(k = 4L, smooth_unique_min = 10L, eps = 1e-6, maxit = 100L,
                   engine = "bam", max_smooth_terms = 150L),
    svm     = list(cost = 1, gamma = NULL, kernel = "radial"),
    nnet    = list(size = 5, decay = 0.0001, maxit = 200, MaxNWts = 10000)
  ),
  
  # ---------------------------------------------------------------------------
  # Optional policy translation of the ATT.
  # ---------------------------------------------------------------------------
  # enable_policy_components controls the additional natural-course mean and
  # prevalence targeting. enable_att_prevalence_translation controls the final
  # elasticity/per-prevented-case/prevalence-reduction table. When both are
  # FALSE, the primary ATT is still estimated normally.
  policy = list(
    enable_policy_components = TRUE,
    enable_att_prevalence_translation = TRUE,
    fail_on_policy_component_checks = TRUE,
    relative_prevalence_reductions = c(0.10, 0.25, 0.50),
    output_csv = "att_policy_translation.csv",
    outcome_scale_label = "configured bounded/capped outcome"
  ),
  
  # Optional wave-specific mortality linkage/composite. `enabled_waves` selects
  # which requested outcome waves use the mortality-inclusive zero composite.
  # NDI supplies death year (NDIDD19Y) and month (NDIDD19M). For NDIDD19M,
  # native missing and code 997 are recognized invalid/unknown month values;
  # they are NEVER interpreted as evidence that no death occurred. Other
  # nonmissing month codes outside 1:12 fail loudly.
  #
  # Every supported outcome uses month-level ordering against the respondent's
  # actual interview year/month. For a noninterviewed respondent, the fallback
  # reference is the latest complete interview year-month observed in that wave
  # file (the fieldwork endpoint). A death in an interviewed respondent's same
  # interview month is not assumed to precede the observed outcome because the
  # respondent was alive at interview. A noninterviewed respondent who died on
  # or before the fieldwork endpoint is assigned the mortality-composite zero;
  # an endpoint-year death with unknown month remains timing-unresolved.
  mortality_sensitivity = list(
    enabled = TRUE,
    enabled_waves = c(3L, 4L),
    source_var = "NDIDD19Y",
    source_month_var = "NDIDD19M",
    valid_year_min = 1900L,
    valid_year_max = 2100L,
    valid_month_min = 1L,
    valid_month_max = 12L,
    invalid_month_codes = 997L,
    native_missing_means_no_death = TRUE,
    no_death_codes = 99997,
    fail_on_unrecognized_codes = TRUE,
    require_complete_linkage = TRUE,
    fail_on_death_with_observed_original_outcome = TRUE,
    composite_zero_at_death = TRUE,
    # consistency check of linked deaths against each respondent's Wave II
    # (exposure) interview date. VERIFY the variable names in the Wave II in-home file. If
    # they are absent the check is skipped and logged; contradictions are logged (and stop
    # the run only when analysis$cohort_validation_action = "error").
    exposure_interview_year_var = "IYEAR2",
    exposure_interview_month_var = "IMONTH2",
    exposure_death_check_csv = "mort_w2_check.csv",
    wave_specs = list(
      `3` = list(
        timing_mode = "interview_month",
        death_year_start = 1996L,   # from the Wave II interview year
        death_year_end = 2002L,
        derived_death_year_var = "NDIY3",
        derived_death_month_var = "NDIM3",
        death_in_window_var = "D3Raw",
        death_before_outcome_var = "DeathW3",
        timing_status_var = "D3Time",
        interview_year_var = "IYEAR3",
        interview_month_var = "IMONTH3",
        interview_year_valid_min = 2001L,
        interview_year_valid_max = 2002L,
        interview_month_valid_min = 1L,
        interview_month_valid_max = 12L,
        linkage_audit_csv = "mort_link.csv",
        interview_timing_audit_csv = "itime.csv",
        contradiction_audit_csv = "mort_conf.csv",
        output_csv = "mort_zero.csv"
      ),
      `4` = list(
        timing_mode = "interview_month",
        # deaths count from 1996, the Wave II (exposure) interview year. Every
        # analytic respondent completed the Wave II interview alive, so a linked death dated
        # 1996 or later is post-exposure; the check below (exposure_interview_*) confirms it.
        death_year_start = 1996L,
        death_year_end = 2009L,
        derived_death_year_var = "NDIY4",
        derived_death_month_var = "NDIM4",
        death_in_window_var = "D4Raw",
        death_before_outcome_var = "DeathW4",
        timing_status_var = "D4Time",
        interview_year_var = "IYEAR4",
        interview_month_var = "IMONTH4",
        interview_year_valid_min = 2007L,
        interview_year_valid_max = 2009L,
        interview_month_valid_min = 1L,
        interview_month_valid_max = 12L,
        linkage_audit_csv = "mort_link.csv",
        interview_timing_audit_csv = "itime.csv",
        contradiction_audit_csv = "mort_conf.csv",
        output_csv = "mort_zero.csv"
      )
    )
  ),
  
  # ---------------------------------------------------------------------------
  # Diagnostics.
  # ---------------------------------------------------------------------------
  diagnostics = list(
    enable                    = TRUE,
    save_plots                = TRUE,
    save_csvs                 = TRUE,
    plot_selection            = TRUE,
    plot_propensity           = TRUE,
    plot_missingness          = TRUE,
    plot_outcome_distribution = TRUE,
    plot_fold_times           = TRUE,
    plot_overlap_product      = TRUE,
    plot_qq_eic               = TRUE,
    diagnostics_dir           = "d",
    variable_consistency_csv = "variable_selection_consistency.csv",
    learner_weight_summary_csv = "learner_weight_summary.csv",
    learner_weight_long_csv = "learner_weight_long.csv",
    per_fold_ate_csv = "per_fold_ate_diagnostics.csv",
    effective_sample_size_csv = "effective_sample_size.csv",
    top_cluster_influence_csv = "top_cluster_influence.csv",
    positivity_summary_csv = "positivity_summary.csv",
    balance_treatment_csv = "balance_treatment_loveplot_data.csv",
    balance_factor_levels_treatment_csv = "balance_factor_levels_treatment.csv",
    balance_missingness_csv = "balance_missingness_loveplot_data.csv",
    balance_factor_levels_missingness_csv = "balance_factor_levels_missingness.csv",
    # trimmed-sample treatment balance (the trimmed estimand's balance).
    balance_on_trimmed = TRUE,
    balance_treatment_trimmed_csv = "balance_treatment_trimmed_loveplot_data.csv",
    balance_factor_levels_trimmed_csv = "balance_factor_levels_treatment_trimmed.csv",
    # ATT-weighted balance (the headline estimand's balance) and the
    # ATT control-weight / treated-side positivity diagnostic.
    balance_att = TRUE,
    balance_treatment_att_csv = "balance_treatment_att_loveplot_data.csv",
    balance_treatment_att_all_candidates_csv = "balance_treatment_att_all_candidates.csv",
    balance_factor_levels_att_csv = "balance_factor_levels_treatment_att.csv",
    att_positivity_csv = "att_positivity_control_weights.csv",
    evalue_csv = "evalue_sensitivity.csv",
    evalue_contour_csv = "evalue_contour.csv",
    candidate_prefilter_log_csv = "candidate_prefilter_log.csv",
    fold_support_log_csv = "fold_support_log.csv",
    internal_fold_support_log_csv = "internal_fold_support_log.csv",
    selection_jaccard_csv = "selection_jaccard.csv",
    fold_selection_stability_csv = "fold_selection_stability.csv",
    learner_risk_summary_csv = "learner_cv_risk_summary.csv",
    nuisance_outer_validation_csv = "nuisance_outer_validation_summary.csv",
    learner_risk_long_csv = "learner_cv_risk_long.csv",
    q_prediction_clipping_csv = "q_prediction_clipping.csv",
    enable_wave2_completion_diagnostic = TRUE,
    wave2_completion_balance_csv = "wave2_completion_balance.csv",
    wave2_completion_summary_csv = "wave2_completion_summary.csv",
    enable_mnar_pattern_mixture = TRUE,
    mnar_pattern_mixture_csv = "att_mnar_pattern_mixture.csv",
    mnar_shift_sd_grid = c(-0.50, -0.25, 0, 0.25, 0.50),
    # Complementary aggregate pattern-mixture diagnostic for unresolved W4
    # hours/LFP only. No row-level output and no additional nuisance fitting.
    enable_mnar_two_part = TRUE,
    mnar_two_part_zero_grid = c(0, 0.05, 0.10, 0.20),
    # NULL: hours {-10,-5,0,5,10}; LFP probability {-0.10,-0.05,0,0.05,0.10}.
    mnar_two_part_delta_grid = NULL,
    enable_evalue = TRUE,
    exclude_too_missing_from_love_plots = TRUE,
    cluster_influence_leaveout_csv = "cluster_influence_leaveout.csv",
    # ATT-specific diagnostics (all derived from the canonical per-row
    # ATT influence function, consistent with the headline estimate), the
    # outcome-bound sensitivity, and a per-fold/per-outcome run manifest.
    att_per_fold_csv               = "att_per_fold_diagnostics.csv",
    att_cluster_influence_all_csv  = "att_cluster_influence_all.csv",
    att_top_cluster_influence_csv  = "top_att_cluster_influence.csv",
    att_cluster_influence_leaveout_csv = "att_cluster_influence_leaveout.csv",
    att_estimator_decomposition_csv = "att_estimator_decomposition.csv",
    att_eif_diagnostics_csv        = "att_eif_diagnostics.csv",
    att_weighted_control_ess_by_fold_csv = "att_weighted_control_ess_by_fold.csv",
    att_pi_positivity_calibration_csv = "att_pi_positivity_calibration.csv",
    pi_treatment_contrast_csv = "pi_treatment_contrast.csv",
    pi_treatment_invariance_tolerance = 1e-10,
    att_g_pi_clip_sensitivity_csv = "att_g_pi_clip_sensitivity.csv",
    att_g_pi_clip_sensitivity_floors = c(0.01, 0.025, 0.05),
    # upper bounds on g alone (the ATT's control odds g/(1-g) are capped by them),
    # with g's lower bound and pi's bounds at their configured values.
    att_g_upper_clip_caps = c(0.95, 0.99),   
    att_g_pi_clip_include_configured = TRUE,
    # ATTs within prespecified subgroups, from the same fit. Each
    # subgroup is re-targeted from the stored cross-fitted predictions (no refit);
    # its influence function feeds the same school-clustered survey-domain variance
    # as the headline. Subgroups must be defined by baseline (pre-exposure)
    # variables that the nuisance models condition on. A spec with a cutpoint
    # splits at >= cutpoint vs < cutpoint; without one, each level is a subgroup.
    # Differences between subgroups (each against the first) are reported with
    # their own interval. Subgroups with fewer than min_treated treated or
    # untreated respondents are listed but not estimated.
    att_subgroups = list(
      enabled = TRUE,
      min_treated = 30L,
      specs = list(
        # Wave I subgroup at the exposure cut-off (19).
        list(name = "wave1_cesd", variable = "MHSum_W1", cutpoint = 19),
        # the "< 30" row is the ATT excluding the Wave I CES-D >= 30 band,
        # where comparison support is thinnest (re-targeted from the pooled fit).
        list(name = "wave1_cesd_below30", variable = "MHSum_W1", cutpoint = 30),
        list(name = "sex", variable = "BIO_SEX", levels = c("1", "2")))),
    # |SMD| above this counts as imbalance in the summaries.
    balance_threshold = 0.1,
    # small-count suppression (1 to small_count_min_n - 1) in named
    # person-count columns of published tables. Off for the final run; turn on for export.
    suppress_small_counts = FALSE,
    small_count_min_n = 10L,
    # love plots leave out rows whose post-weighting effective size is below
    # this in either group (for a factor, in its plotted level); the CSVs keep them.
    love_plot_min_ess = 30,
    # repeat the response-balance check within each exposure arm (two
    # additional full candidate scans per run).
    response_balance_by_arm = TRUE,
    att_balance_by_fold_csv = "att_balance_by_fold.csv",
    # the most imbalanced candidates that no model adjusted for.
    att_unselected_top_n = 20L,
    forced_confounder_descriptives = TRUE,
    forced_desc_coverage_csv = "forced_desc_coverage.csv",
    forced_desc_numeric_csv = "forced_desc_numeric.csv",
    forced_desc_categorical_csv = "forced_desc_categorical.csv",
    att_forced_set_means = TRUE,
    att_forced_set_means_csv = "att_forced_set_means.csv",
    # (c) The same table and plot for the att_selected_top_n variables with the largest
    #     |SMD| before weighting among those the screens added to at least one fold's final
    #     design beyond the forced set.
    att_selected_top_imbalance = TRUE,
    att_selected_top_n = 50L,
    att_selected_top_imbalance_csv = "att_selected_top_imbalance.csv",
    # Rows resting on fewer than this many adolescents in either arm are blanked.
    att_means_min_cell = 10L,
    propensity_overlap_by_arm = TRUE,
    propensity_overlap_by_arm_csv = "propensity_overlap_by_arm.csv",
    propensity_overlap_bin_width = 0.025,
    att_unselected_imbalance_csv = "att_balance_unselected_top.csv",
    # binned distributions of the adjusted numeric covariates by exposure,
    # before and after ATT weighting; every bin holds at least min_cell treated and min_cell
    # control respondents, and the outermost bins are open-ended (disclosure control).
    overlap_bins = list(enabled = TRUE, min_cell = 10L, n_bins = 20L, max_distinct_discrete = 10L),
    overlap_bins_csv = "att_overlap_bins.csv",
    overlap_bins_pdf = "att_overlap_plots.pdf",
    # balance within the subgroups of att_subgroups, and overlap by
    # band of the Wave I CES-D total (bands are [a, b); cells under min_cell are blanked;
    # the largest control odds weight is top-coded).
    att_subgroup_balance_csv = "att_subgroup_balance.csv",
    overlap_bands = list(variable = "MHSum_W1", cuts = c(0, 10, 16, 19, 30, Inf), min_cell = 10L,   
                         top_code_odds = 50),
    overlap_by_band_csv = "att_overlap_by_wave1_cesd_band.csv",
    # balance on nonlinear terms of the strongest confounder.
    balance_extra_terms = list(
      list(name = "MHSum_W1_squared", expr = "MHSum_W1^2"),
      list(name = "MHSum_W1_x_female", expr = "MHSum_W1 * (as.character(BIO_SEX) == \"2\")")),
    balance_extra_terms_csv = "att_balance_nonlinear_terms.csv",
    balance_sd_denominator = "group1",
    att_subgroups_csv = "att_subgroups.csv",
    att_g_only_clip_floors = c(0.005, 0.01, 0.025, 0.05),
    # Sample-size-based lower bound c/(sqrt(n) * log(n)) of Gruber, Phillips,
    # Lee & van der Laan (Am J Epidemiol 2022;191:1640-1651), the default in
    # the CRAN tmle package. With missing outcomes the paper directs that n be
    # the number of OBSERVED outcomes, not the analytic sample size; the bound
    # is computed at runtime from the realized observed-outcome count so it
    # tracks whatever the outcome constructor actually produces.
    att_g_clip_include_sample_size_bound = TRUE,
    att_g_clip_sample_size_constant = 5,
    att_structural_zero_pi_audit_csv = "att_structural_zero_pi_audit.csv",
    att_structural_zero_pi_override = FALSE, # obsolete: primary uses sequential observation model
    enable_bootstrap_positivity_diagnostic = FALSE,
    bootstrap_positivity_replicates = 200L,
    # Soft time budget checked between replicates. The first replicate
    # determines the planned count; a single replicate can exceed the budget.
    # Progress and failures are saved after every completed attempt.
    bootstrap_positivity_max_seconds = 5400,
    # Use the same data-adaptive g library as the primary fit. A different
    # library is rejected; screening and fold recipes remain fixed here.
    bootstrap_positivity_g_library = NULL, # NULL uses the full primary g library
    bootstrap_positivity_beta_precision = 12,
    # g floors evaluated per replicate. The same simulated data and the same
    # refitted g are reused across floors, so the grid is nearly free and the
    # comparison between floors is paired.
    bootstrap_positivity_g_floors = c(0.005, 0.025, 0.05),
    bootstrap_positivity_include_sample_size_bound = TRUE,
    bootstrap_positivity_csv = "att_bootstrap_positivity_diagnostic.csv",
    bootstrap_positivity_replicate_csv = "att_bootstrap_positivity_replicates.csv",
    persist_diagnostic_W_design = TRUE,
    att_outcome_bound_sensitivity_csv = "att_tail_perturbation_diagnostic.csv",
    att_outcome_bound_quantiles    = c(0.99, 0.995, 1.00),
    earnings_construction_audit_csv = "earnings_construction_audit.csv",
    join_suffix_collision_audit_csv = "join_suffix_collision_audit.csv",
    earnings_tail_audit_csv         = "earnings_tail_cap_audit.csv",
    missing_code_audit_csv          = "targeted_missing_code_audit.csv",
    global_missing_dictionary_csv    = "global_missing_code_dictionary.csv",
    design_strata_source_audit_csv   = "design_strata_source_audit.csv",
    canonical_design_field_audit_csv = "canonical_design_field_audit.csv",
    core_balance_csv                 = "protected_h1fs_att_balance.csv",
    dsp4_outcome_audit_csv           = "dsp4_outcome_audit.csv",
    g_calibration_audit_csv          = "g_calibration_audit.csv",
    prognostic_balance_csv           = "prognostic_score_balance.csv",
    prognostic_score_export_csv      = "prognostic_score_export.csv",
    prognostic_reference_score_path  = NULL,
    ovb_robustness_csv               = "att_additive_bias_sensitivity.csv",
    adaptive_truncation_csv          = "adaptive_truncation_selection.csv",
    enable_prognostic_balance        = TRUE,
    enable_ovb_robustness            = TRUE,
    additive_bias_grid = NULL, # NULL uses a descriptive outcome-SD grid
    att_leaveout_top_k             = c(1L, 3L, 5L),
    run_manifest_csv               = "run_manifest.csv",
    wave2_completion_expanded_balance_csv = "wave2_completion_expanded_balance.csv",
    wave2_completion_all_candidates_csv = "wave2_completion_all_candidates.csv",
    wave2_completion_model_csv = "wave2_completion_model.csv",
    diagnostic_status_csv = "diagnostic_status.csv",
    
    enable_mnar_breakdown            = TRUE,
    mnar_breakdown_csv               = "att_mnar_breakdown_point.csv",
    mnar_breakdown_max_sd            = 3,
    mnar_breakdown_grid_n            = 601L,
    enable_manski_bounds             = TRUE,
    manski_bounds_csv                = "att_fixed_nuisance_extreme_mean_bounds.csv",
    # off. The observable gradient it divides by is indistinguishable from
    # zero (its bootstrap sign reverses often) and the interval is formed on absolute values,
    # so the ratio has no stable meaning. The breakdown point and pattern mixture remain.
    enable_mnar_calibrated           = FALSE,
    mnar_calibrated_csv              = "att_mnar_calibrated_sensitivity.csv",
    # Response-propensity strata used to define MEASURED missingness bias.
    # Pre-declare these; the calibrated Gamma is only interpretable relative
    # to this choice (McClean, Branson & Kennedy 2024).
    mnar_calibration_probs           = c(0.20, 0.80),
    mnar_calibration_boot_reps       = 1000L,
    mnar_calibration_boot_seed       = 20260801L,
    mnar_calibration_bootstrap_design = "region_stratified_psu",
    mnar_calibration_weighted_quantiles = TRUE,
    mnar_calibration_min_valid_boot_reps = 500L,
    diagnostic_bundle_rds = "diagnostic_fit_bundle.rds",
    analysis_sample_audit_csv = "analysis_sample_audit.csv",
    manuscript_summary_csv = "manuscript_summary.csv",
    output_inventory_csv = "output_inventory.csv",
    publication_ready_marker = "PUBLICATION_READY.txt",
    balance_scan_timing_csv = "balance_scan_timings.csv",
    balance_progress_every = 500L,
    max_balance_variables = 1000L,
    max_love_plot_variables = 30L,
    save_full_balance_tables = TRUE
  ),
  
  
  # ---------------------------------------------------------------------------
  # Safety. Toggle removed: max_candidate_vars_warning.
  # ---------------------------------------------------------------------------
  safety = list(
    stop_if_no_learners           = TRUE,
    max_processed_columns_warning = 20000L,
    strict_model_matrix_row_checks = TRUE,
    allow_placeholder_outcomes = FALSE,
    # Only exact verified family/wave specifications and an explicitly configured
    # PassThrough negative-control outcome are allowed by default.
    # Set TRUE only after a new outcome family/wave has been codebook-verified.
    allow_unverified_outcome_specs = FALSE,
    fail_on_role_alias_leakage = TRUE,
    fail_on_missing_mandatory_W = TRUE,
    fail_on_q_clip_review_threshold = FALSE,
    stop_on_stale_wave1_cache = FALSE,
    require_fresh_primary_output_dir = TRUE,
    fresh_output_allowed_basenames = c("run.log", "glmnet_solver_log.txt", "validation_checks.txt"),
    allow_output_overwrite = FALSE,
    verify_atomic_writes = TRUE,
    windows_max_path = 259L,
    # Final run: FALSE so the end-of-run publication-readiness gate cannot stop a run (or
    # mark a finished seed as failed) after its results are written. Set TRUE, with the
    # "error" validation actions, for the certified run.
    require_publication_ready_marker = FALSE
  )
)

# Apply before any data preparation, cache lookup, or pipeline invocation.
# Existing settings remain: calibrate_g = FALSE (g_calibration_method = "select" applies only
# when calibrate_g = TRUE), calibrate_pi = FALSE; recorded Wave-IV interview/disposition evidence defines
# military/prison zeros for current hours/LFP only; never annual earnings.
# raw Wave I date fields replaced by elapsed-time variables (EL_*), plus the
# birth month/year (their only sensible coding, age, is the forced Age_W1). 120 names; the
# list must equal wave1_date_raw_fields(), which the data build checks.
FINAL_RUN_DATE_RAW_EXCLUDE <- c(
  "H1GI1M","H1GI1Y","H1GI13M","H1GI13Y","H1GI16M","H1GI16Y",
  "H1CO2M","H1CO2Y","H1CO5M","H1CO5Y","H1CO14M","H1CO14Y",
  "H1TO6M","H1TO6Y","H1FV14M","H1FV14Y","H1FP5M","H1FP5D","H1FP9M","H1FP9Y",
  paste0(rep(c("H1FP11M","H1FP11Y","H1FP20M","H1FP20Y"), each = 5), 1:5),
  paste0(rep(c("H1RI1M_","H1RI1Y_","H1RI2_","H1RI12_",
               "H1RX1M_","H1RX1Y_","H1RX2_","H1RX12_"), each = 3), 1:3),
  paste0(rep(c("H1RI11M","H1RI11Y","H1RI25M","H1RI25Y","H1RI26M","H1RI26Y",
               "H1RX11M","H1RX11Y","H1RX25M","H1RX25Y","H1RX26M","H1RX26Y",
               "H1NR23M","H1NR23Y","H1NR24M","H1NR24Y"), each = 3), 1:3),
  "PC4","PC8","PC65_M","PC65_Y","PC66_M","PC66_Y","PC68_M","PC68_Y")
stopifnot(length(FINAL_RUN_DATE_RAW_EXCLUDE) == 120L, !anyDuplicated(FINAL_RUN_DATE_RAW_EXCLUDE))
# sampling, linkage, geographic-identifier and interview-timing variables.
#   KIDWGT, KIDWGTPS          in-school questionnaire sampling weights
#   STUDSIBA-G, TWINA-G       sibling/twin study-sample markers (twin pairs were oversampled)
#   MATCH                     geocode match indicator (contextual file)
#   W1STATE, W1COUNTY,        pseudo (scrambled) state/county/tract/block-group grouping
#   W1NHOOD1, W1NHOOD2        codes: arbitrary identifiers
#   SCH_YR                    whether school was in session at the interview (a function of
#                             the interview date, excluded for the same reason as the date)
#   SPATIAL_X, SPATIAL_Y      the spatial file's X and Y columns, renamed on read (Y collided
#                             with the outcome variable name "Y"); VERIFY their meaning.
# AREGION (census region of the school) is kept: a substantive labor-market difference.
FINAL_RUN_DESIGN_ID_EXCLUDE <- c(
  "KIDWGT", "KIDWGTPS",
  paste0("STUDSIB", LETTERS[1:7]), paste0("TWIN", LETTERS[1:7]),
  "MATCH", "W1STATE", "W1COUNTY", "W1NHOOD1", "W1NHOOD2", "SCH_YR",
  "SPATIAL_X", "SPATIAL_Y")
cfg$analysis$extra_exclude_from_candidates <- unique(c(
  cfg$analysis$extra_exclude_from_candidates,
  FINAL_RUN_DATE_RAW_EXCLUDE, FINAL_RUN_DESIGN_ID_EXCLUDE,
  "MOVER", "SGB96A39",
  "SGT96A82", "SGT96A83", "SGT96A84", "SGT96A85", "SGT96A86", "SGT96A87",
  "STC9503", "STC9511",
  "C1DI001T", "C1DI001M", "C1DI001F",
  "C1DI002T", "C1DI002M", "C1DI002F",
  "C1DI003T", "C1DI003M", "C1DI003F",
  "C1DI004T", "C1DI004M", "C1DI004F",
  "C1DI005T", "C1DI005M", "C1DI005F",
  "C1DR001T", "C1DR001M", "C1DR001F",
  "C1DR003T", "C1DR003M", "C1DR003F",
  "C1SM001T", "C1SM001M", "C1SM001F",
  "C1SM002T", "C1SM002M", "C1SM002F",
  "C1OP001M", "C1OP001F", "C1OP002M", "C1OP002F",
  "C1EC001", "C1EC002", "C1EC003T", "C1EC003M", "C1EC003F", "C1EC004",
  # Separate documentation conflict: STC9518's codebook lists 998 as valid;
  # the guide describes a sum of eight 1-4 items. Exclude until clarified.
  "STC9518",
  # H1TO3=7 is a skip, not a substantive level of regular smoking; use
  # H1TO3_Regular_W1 instead, so the raw routed item is not selected twice.
  "H1TO3", "H1GI11"
))

# Explicit rules precede heuristic inference. Storing the complete map in cfg
# makes the existing Wave-I/main/fold cache fingerprints detect every edit.
cfg$preprocessing$codebook_missing_overrides <- local({
  rules <- list()
  add <- function(vars, general = numeric(0), skip = numeric(0),
                  as_factor = NULL, source) {
    for (v in vars) {
      if (!is.null(rules[[v]])) stop("Duplicate codebook rule: ", v)
      rules[[v]] <<- list(general = general, skip = skip,
                          as_factor = as_factor, source = source)
    }
  }
  
  # Official County Health codebook, pp. 2-7.
  # https://addhealth.cpc.unc.edu/wp-content/uploads/docs/data/codebooks/Wave-I-Health-Codebook.pdf
  health <- "Wave-I-Health-Codebook.pdf, pp. 2-7"
  add(c("C1LE001", "C1LE004", "C1LE005", "C1LE006"),
      general = 98, as_factor = FALSE, source = health)
  add(c("C1LE002", "C1LE003", "S1CT001",
        as.vector(outer(sprintf("C1DI%03d", 1:5), c("T", "M", "F"), paste0)),
        as.vector(outer(c("C1DR001", "C1DR003", "C1SM001", "C1SM002"),
                        c("T", "M", "F"), paste0)),
        as.vector(outer(c("C1OP001", "C1OP002"), c("M", "F"), paste0)),
        "C1EC003T"), general = 8, as_factor = FALSE, source = health)
  add(c("C1EC001", "C1EC003M", "C1EC003F", "C1EC004"),
      general = c(2, 8), as_factor = FALSE, source = health)
  add("C1EC002", general = c(92, 98), as_factor = FALSE, source = health)
  
  # Official state-characteristics codebook, pp. 3-11; exact widths differ.
  # https://addhealth.cpc.unc.edu/wp-content/uploads/docs/data/codebooks/Wave-I-State-Characteristics-Exclusionary-Indices-and-Inclusionary-Indices-Codebook.pdf
  state <- "State-Characteristics-Codebook.pdf, pp. 3-11"
  add(sprintf("STC95%02d", c(1:5, 20, 21)),
      general = 8, as_factor = FALSE, source = state)
  add(sprintf("STC95%02d", c(8, 11:17, 19, 22, 23)),
      general = 98, as_factor = FALSE, source = state)
  add(sprintf("STC95%02d", c(6, 7, 10, 24)),
      general = 999998, as_factor = FALSE, source = state)
  add("STC9509", general = 99998, as_factor = FALSE, source = state)
  
  # Official political-context codebook, Appendix B, pp. 12-26.
  # https://addhealth.cpc.unc.edu/wp-content/uploads/docs/data/codebooks/W1POLCON.pdf
  political <- "W1POLCON.pdf, Appendix B"
  add("W1PCA195", general = 8, as_factor = TRUE, source = political)
  add("W1PCA295", general = 98, as_factor = FALSE, source = political)
  add("W1PCC290", general = 98, as_factor = TRUE, source = political)
  add(c("W1PCC190", "W1PCG195", "W1PCG295", "W1PCG395",
        "W1PCP192", "W1PCP292", "W1PCP392"),
      general = 8, as_factor = FALSE, source = political)
  add(c("W1PCS192", "W1PCS292", "W1PCS392",
        "W1PCS194", "W1PCS294", "W1PCS394"),
      general = 8, skip = 7, as_factor = FALSE, source = political)
  
  # Use the detailed birth codebook's RPDA003-RPDA007 names, not the
  # differently numbered user-guide summary. All 14 fields are categorical.
  # https://addhealth.cpc.unc.edu/wp-content/uploads/docs/data/codebooks/Birth_Records_Database_Codebook.pdf
  birth <- "Birth_Records_Database_Codebook.pdf, pp. 2-9"
  add(c("RIWA001", "RIDA002", "RPDA004", "RPDA005"),
      general = 98, as_factor = TRUE, source = birth)
  add("RIWA002", general = c(995, 996, 998), as_factor = TRUE, source = birth)
  add("RIWA003", general = c(996, 998), as_factor = TRUE, source = birth)
  add(c("RIWA004", "RIDA001", "RPDA001", "RPDA002", "RPDA003",
        "RPDA006", "RPDA007", "RMMA001"),
      general = c(96, 98), as_factor = TRUE, source = birth)
  
  # In-home sections 1, 3, 11-13, 28, 32B, 38 and 40.
  # These documented codes must not be suppressed by the percentage heuristic.
  # https://addhealth.cpc.unc.edu/wp-content/uploads/docs/data/codebooks/Wave-I-In-Home-Interview-Data.zip
  inhome <- "Wave-I-In-Home-Interview-Data.zip; variable-specific codebooks"
  add(c("H1GI3", "H1GH51", "H1TO10", "H1IR16"),
      general = c(96, 98, 99), source = inhome)
  add(c("H1TO5", "H1FP5D", "H1NF8", "H1NF9", paste0("H1HR10", LETTERS[1:20])),
      general = c(96, 98, 99), skip = 97, source = inhome)
  add(c("H1TO11", "H1TO14", "H1NM3", "H1NM8"),
      general = c(96, 98), skip = 97, source = inhome)
  add("H1NF3", general = 98, skip = 97, source = inhome)
  add("H1NM9", general = c(98, 99), skip = 97, source = inhome)
  
  # Introductory Guide documents genuine value/reserve-code collisions.
  # Preserve those ambiguous values, but restore separately identifiable skips.
  add(c("H1TO7", "H1TO16"), skip = 97, source = inhome)
  add(c("H1EE5", "H1EE7"), skip = 997, source = inhome)
  add(paste0("H1IR8", LETTERS[1:4]), skip = 7, source = inhome)
  add("H1IR13", general = 99, skip = 97, source = inhome)
  # Add Health Wave-I codebook overrides for newly forced original items.
  # They prevent the heuristic from treating substantive 6/8/9 values as
  # missing (birthweight) or treating special codes as substantive (income).
  forced <- "Add Health Wave-I questionnaire; matched variable/codebook review, November 2026"
  add("BIO_SEX", general = 6, as_factor = TRUE, source = forced)
  # Parent codebook (PARENT.CBK, p. 33): range $0-999 thousand; 9996 refused; native missing.
  add("PA55", general = 9996, as_factor = FALSE, source = forced)
  add("FAMST5", as_factor = TRUE,
      source = "Add Health Wave-I Family Structure Variables guide (FAMST5 has no special codes)")
  add("AH_PVT", as_factor = FALSE,
      source = "Add Health standardized Picture Vocabulary Test (96 is a valid score)")
  add("H1ED16", general = c(6, 8), skip = 7, as_factor = TRUE, source = forced)
  add("PC38", general = c(6, 8), as_factor = TRUE, source = forced)
  add("PC19A_P", general = 98, as_factor = FALSE, source = forced)
  add("PC19B_O", general = 98, skip = 99, as_factor = FALSE, source = forced)   
  add("H1GI18", general = c(6, 8), as_factor = TRUE, source = forced)
  add("H1TO3", general = c(6, 8), skip = 7, as_factor = TRUE, source = forced)
  add("H1GI4", general = c(6, 8), as_factor = TRUE, source = forced)
  add("RACE1", as_factor = TRUE,
      source = "Add Health RACE.pdf (RACE1 only 1:4; native missing)")
  add("PA12", general = 96, as_factor = TRUE, source = forced)
  add("PB8", general = c(11, 12, 96), skip = 97, as_factor = TRUE, source = forced)
  add(c("H1RM1", "H1RF1"), general = c(11, 12, 96, 98),
      skip = 97, as_factor = TRUE, source = forced)
  # raw items behind ParentEmployment_W1.
  add("H1RM4", general = c(96, 98), skip = 97, as_factor = TRUE, source = forced)
  add("H1RF4", general = c(96, 98, 99), skip = 97, as_factor = TRUE, source = forced)
  add(c("H1RM5", "H1RF5"), general = c(6, 8, 9), skip = 7, as_factor = TRUE, source = forced)
  add("PA13", general = 6, as_factor = TRUE, source = forced)
  add("PB9", general = 6, skip = 7, as_factor = TRUE, source = forced)
  # Original forced fields newly added by the investigator.
  add(c("PA58", "H1GH1"), general = c(6, 8), as_factor = TRUE, source = forced)
  add("PA57D", general = 6, as_factor = TRUE, source = forced)
  add("TST90598", as_factor = FALSE,
      source = "Wave-I Contextual tract poverty proportion (0-1)")
  add("H1GI11", general = c(6, 8), skip = 7, as_factor = TRUE, source = forced)
  add("H1TO1", general = c(6, 8, 9), as_factor = TRUE, source = forced)
  add("H1TO2", general = c(96, 98), skip = 97, as_factor = FALSE, source = forced)
  # Explicit item widths for the raw components; these do not affect the
  # derived scale values, which receive native-only missingness rules.
  add(paste0("H1DS", 1:15), general = c(6, 8, 9), as_factor = TRUE, source = forced)
  add(paste0("H1ED", 19:24), general = c(6, 8, 9), skip = 7,
      as_factor = TRUE, source = forced)
  add(paste0("H1PR", 1:8), general = c(6, 96, 98),
      as_factor = TRUE, source = forced)
  rules
})

# =============================================================================
