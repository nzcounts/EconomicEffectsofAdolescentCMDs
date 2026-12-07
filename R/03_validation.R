# Validate configuration and load the analysis dependencies.
# 1) PACKAGE LOADING AND CONFIG VALIDATION
# =============================================================================
# Plain-English role: Make sure the packages needed for the enabled stages
# are installed, then attach them. Validate the cfg object so that impossible
# settings (e.g., no learners enabled, or no screening reaches the final
# estimator) stop the pipeline loudly before any expensive work begins.

`%||%` <- function(x, y) if (is.null(x)) y else x

count_enabled_learners <- function(lib_cfg) {
  toggles <- c("use_mean","use_glm","use_glmnet","use_glmnet_h1fs",
               "use_glm_forced_set",   
               "use_glmnet_A_unpenalized","use_ranger",
               "use_glmnet_control_arm","use_ranger_control_arm",
               "use_xgboost_control_arm",
               "use_xgboost","use_xgboost_rich","use_earth","use_gam",
               "use_gam_forced_set","use_twopart_glmnet","use_twopart_xgboost",   
               "use_svm","use_nnet")
  sum(vapply(intersect(toggles, names(lib_cfg)),
             function(nm) isTRUE(lib_cfg[[nm]]), logical(1)))
}

validate_runtime_environment <- function(cfg, required_packages) {
  rt <- cfg$runtime %||% list()
  report_mismatch <- function(strict, msg) {
    if (isTRUE(strict)) stop(msg, call. = FALSE)
    warning(msg, call. = FALSE)
  }
  found_R <- paste(R.version$major, R.version$minor, sep = ".")
  expected_R <- as.character(rt$required_R_version %||% "")
  if (!nzchar(expected_R) || !identical(found_R, expected_R))
    report_mismatch(rt$enforce_exact_R_version,
      sprintf("Production R version mismatch: required %s, found %s.", expected_R, found_R))
  expected <- rt$required_package_versions %||% character(0)
  if (is.null(names(expected)) || any(!nzchar(names(expected))))
    stop("runtime$required_package_versions must be a named character vector.", call. = FALSE)
  check <- intersect(required_packages, names(expected))
  missing_expectations <- setdiff(required_packages, names(expected))
  if (length(missing_expectations))
    report_mismatch(rt$enforce_exact_package_versions,
      paste0("No frozen production version configured for required package(s): ",
             paste(missing_expectations, collapse = ", ")))
  found <- vapply(check, function(pkg)
    as.character(utils::packageVersion(pkg)), character(1))
  bad <- check[found != unname(expected[check])]
  if (length(bad)) {
    detail <- paste(sprintf("%s required=%s found=%s", bad,
                            unname(expected[bad]), found[bad]), collapse = "; ")
    report_mismatch(rt$enforce_exact_package_versions,
                    paste0("Production package-version mismatch: ", detail))
  }
  invisible(TRUE)
}

# Hard family/wave scope. This is deliberately separate from the configurable
# verification override: unsupported waves cannot be enabled by setting
# allow_unverified_outcome_specs=TRUE.
supported_outcome_waves <- function(family) {
  switch(as.character(family),
         EducationalAttainment = c(3L, 4L),
         HealthStatus = c(3L, 4L),
         Compensation = 4L,
         LaborForceParticipation = 4L,
         HoursWorked = 4L,
         PassThrough = 4L,
         UsualHours = integer(0),
         MentalHealth = integer(0),
         SubstanceUse = integer(0),
         integer(0))
}

# Production-verification gate for outcome constructors. This prevents a
# placeholder or illustrative constructor from producing plausible-looking
# results merely because it returns nonmissing values. The supported mappings
# below are exact, codebook-locked specifications. PassThrough is allowed only
# when its source is explicitly named because it performs no guessed recoding.
is_verified_outcome_spec <- function(cfg, family, wave) {
  wave <- as.integer(wave)
  fam_cfg <- cfg$outcome$families[[family]]
  if (is.null(fam_cfg)) return(FALSE)
  
  if (identical(family, "Compensation")) {
    src <- fam_cfg$sources[[as.character(wave)]]
    return(
      identical(wave, 4L) && is.list(src) &&
        identical(as.character(src$exact_var), "H4EC2") &&
        identical(as.character(src$bracket_var), "H4EC3") &&
        isTRUE(all.equal(as.numeric(fam_cfg$exact_valid_min), 0)) &&
        isTRUE(all.equal(as.numeric(fam_cfg$exact_valid_max), 999995)) &&
        setequal(as.numeric(fam_cfg$exact_missing_codes), c(9999996, 9999998)) &&
        setequal(as.numeric(fam_cfg$bracket_valid_codes), 1:12) &&
        setequal(as.numeric(fam_cfg$bracket_missing_codes), c(96, 97, 98)) &&
        isTRUE(all.equal(
          as.numeric(fam_cfg$bracket_map[as.character(1:12)]),
          c(2500, 7500, 12500, 17500, 22500, 27500,
            35000, 45000, 62500, 87500, 125000, 175000)))
    )
  }
  
  if (identical(family, "EducationalAttainment")) {
    src <- fam_cfg$sources[[as.character(wave)]]
    expected_members <- c("at_least_hs", "at_least_some_college",
                          "at_least_college_grad")
    members_ok <- identical(names(fam_cfg$members), expected_members) &&
      all(vapply(fam_cfg$members, function(z) isTRUE(z$primary), logical(1)))
    if (!members_ok) return(FALSE)
    if (identical(wave, 3L)) {
      return(is.character(src) &&
               identical(unname(src["highest_grade"]), "H3ED1") &&
               identical(unname(src["high_school_equivalency"]), "H3ED2") &&
               identical(unname(src["high_school_diploma"]), "H3ED3") &&
               identical(unname(src["college_graduate"]), "H3ED5") &&
               setequal(fam_cfg$drop_from_candidates_by_wave[["3"]],
                        c("H3ED1", "H3ED2", "H3ED3", "H3ED5")))
    }
    if (identical(wave, 4L)) {
      return(is.character(src) && length(src) == 1L &&
               identical(unname(src), "H4ED2") &&
               identical(unname(fam_cfg$drop_from_candidates_by_wave[["4"]]), "H4ED2"))
    }
    return(FALSE)
  }
  
  if (identical(family, "HealthStatus")) {
    src <- fam_cfg$sources[[as.character(wave)]]
    members_ok <- identical(names(fam_cfg$members), "at_least_good") &&
      isTRUE(fam_cfg$members$at_least_good$primary)
    return(members_ok && wave %in% c(3L, 4L) && is.character(src) &&
             length(src) == 1L && identical(unname(src), paste0("H", wave, "GH1")))
  }
  
  if (identical(family, "LaborForceParticipation")) {
    src <- fam_cfg$sources[[as.character(wave)]]
    if (identical(wave, 4L)) {
      return(is.character(src) &&
               identical(unname(src["first_job_current"]), "H4LM6") &&
               identical(unname(src["current_work"]), "H4LM11") &&
               identical(unname(src["current_status"]), "H4LM14"))
    }
    return(FALSE)
  }
  
  if (identical(family, "HoursWorked")) {
    src <- fam_cfg$sources[[as.character(wave)]]
    if (identical(wave, 4L)) {
      return(is.character(src) &&
               identical(unname(src["first_job_current"]), "H4LM6") &&
               identical(unname(src["current_work"]), "H4LM11") &&
               identical(unname(src["current_jobs"]), "H4LM12") &&
               identical(unname(src["total_hours"]), "H4LM13") &&
               identical(unname(src["primary_job_hours"]), "H4LM19") &&
               isTRUE(all.equal(as.numeric(fam_cfg$cap_hours), 120)))
    }
    return(FALSE)
  }
  
  if (identical(family, "PassThrough")) {
    src <- fam_cfg$source_var
    return(is.character(src) && length(src) == 1L && !is.na(src) && nzchar(src) &&
             (fam_cfg$type %||% "continuous") %in% c("continuous", "binary_single"))
  }
  
  FALSE
}

resolve_mortality_spec <- function(cfg, wave = NULL) {
  base <- cfg$mortality_sensitivity %||% list(enabled = FALSE)
  if (is.null(wave)) wave <- cfg$outcome$current_wave %||% NULL
  if (is.null(wave) || length(wave) != 1L || !is.finite(as.numeric(wave)))
    stop("resolve_mortality_spec requires one explicit outcome wave.", call. = FALSE)
  wave <- as.integer(wave)
  spec <- (base$wave_specs %||% list())[[as.character(wave)]]
  enabled_waves <- as.integer(base$enabled_waves %||% integer(0))
  enabled_here <- isTRUE(base$enabled %||% FALSE) && wave %in% enabled_waves
  common_names <- setdiff(names(base), c("wave_specs", "enabled_waves"))
  out <- base[common_names]
  if (!is.null(spec)) out <- utils::modifyList(out, spec)
  
  out$enabled <- enabled_here
  out$outcome_wave <- wave
  out
}

mortality_timing_rule_text <- function(mort) {
  mode <- as.character(mort$timing_mode %||% "fixed_window")
  if (identical(mode, "fixed_window")) {
    return(sprintf(
      "%s fixed year-window %d-%d inclusive",
      mort$source_var %||% "NDIDD19Y",
      as.integer(mort$death_year_start), as.integer(mort$death_year_end)))
  }
  if (identical(mode, "interview_month")) {
    return(sprintf(
      paste0("%s/%s month-timed before %s/%s for interviewed respondents; ",
             "no-interview deaths on or before the latest complete interview ",
             "month in the wave file are classified before the fieldwork endpoint"),
      mort$source_var %||% "NDIDD19Y",
      mort$source_month_var %||% "NDIDD19M",
      mort$interview_year_var %||% "interview_year",
      mort$interview_month_var %||% "interview_month"))
  }
  stop("Unknown mortality timing mode: ", mode, call. = FALSE)
}

mortality_enabled_for_wave <- function(cfg, wave = NULL) {
  if (is.null(wave)) wave <- cfg$outcome$current_wave %||% NULL
  if (is.null(wave) || length(wave) != 1L) return(FALSE)
  isTRUE(resolve_mortality_spec(cfg, wave)$enabled)
}

validate_phase1_settings <- function(cfg) {
  bad <- function(name, must) stop(name, " must be ", must, ".", call. = FALSE)
  one_of <- function(x, choices, name)
    if (!is.character(x) || length(x) != 1L || is.na(x) || !x %in% choices)
      bad(name, paste0("one of ", paste0("\"", choices, "\"", collapse = ", ")))
  flag <- function(x, name)
    if (!is.logical(x) || length(x) != 1L || is.na(x)) bad(name, "TRUE or FALSE")
  whole <- function(x, lo, hi, name)
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != round(x) || x < lo || x > hi)
      bad(name, sprintf("a whole number from %s to %s", lo, hi))
  cg <- cfg$causal_governance; an <- cfg$analysis; ln <- cfg$learners
  dg <- cfg$diagnostics; ft <- cfg$final_tmle
  flag(ln[["glm_normalize_weights"]] %||% TRUE, "learners$glm_normalize_weights")
  flag(ln[["metalearner_normalize_weights"]] %||% TRUE, "learners$metalearner_normalize_weights")
  one_of(cg[["parent_employment_source"]] %||% "teen_report", c("teen_report", "parent_questionnaire"),
         "causal_governance$parent_employment_source")
  one_of(cg[["birthweight_missing_ounces"]] %||% "mean", c("mean", "zero", "missing"),
         "causal_governance$birthweight_missing_ounces")
  whole(cg[["delinquency_min_items"]] %||% 10L, 1, 15, "causal_governance$delinquency_min_items")
  one_of(cg[["survey_weight_covariate"]] %||% "none", c("none", "forced", "candidate"),
         "causal_governance$survey_weight_covariate")
  one_of(cg[["survey_weight_covariate_scale"]] %||% "log", c("log", "raw"),
         "causal_governance$survey_weight_covariate_scale")
  mh <- an[["military_weekly_hours"]] %||% NA_real_
  if (length(mh) != 1L || !(is.numeric(mh) || (is.logical(mh) && is.na(mh))) ||
      (!is.na(mh) && (!is.finite(mh) || mh <= 0 || mh > 120)))
    bad("analysis$military_weekly_hours", "one number above 0 and at most 120, or NA for a structural zero")
  one_of(an[["military_hours_scope"]] %||% "all_active_duty", c("all_active_duty", "interviewed_only"),
         "analysis$military_hours_scope")
  flag(an[["military_in_labor_force"]] %||% TRUE, "analysis$military_in_labor_force")
  flag(dg[["att_forced_set_means"]] %||% TRUE, "diagnostics$att_forced_set_means")
  flag(dg[["att_selected_top_imbalance"]] %||% TRUE, "diagnostics$att_selected_top_imbalance")
  whole(dg[["att_selected_top_n"]] %||% 50L, 1, 100000, "diagnostics$att_selected_top_n")
  whole(dg[["att_means_min_cell"]] %||% 10L, 1, 100000, "diagnostics$att_means_min_cell")
  flag(dg[["propensity_overlap_by_arm"]] %||% TRUE, "diagnostics$propensity_overlap_by_arm")   
  flag(ft[["drop_birthweight_parts_when_forced"]] %||% TRUE, "final_tmle$drop_birthweight_parts_when_forced")   
  bw <- dg[["propensity_overlap_bin_width"]] %||% 0.025
  if (!is.numeric(bw) || length(bw) != 1L || !is.finite(bw) || bw <= 0 || bw > 0.5)
    bad("diagnostics$propensity_overlap_bin_width", "one number above 0 and at most 0.5")
  whole(ft[["numeric_recipe_audit_min_cell"]] %||% 10L, 1, 100000, "final_tmle$numeric_recipe_audit_min_cell")
  invisible(TRUE)
}

run_phase1_constructor_self_test <- function(cfg) {
  fail <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
  n <- 24L
  w1 <- data.frame(AID = seq_len(n), H1GI1Y = 78, H1GI1M = 6, IYEAR = 95, IMONTH = 5, IDAY = 10,
                   PA12 = 4, PB8 = 8, H1RM1 = 4, H1RF1 = 4, H1GI4 = 0, RACE1 = 1,
                   H1TO1 = 0, H1TO2 = 97, H1TO3 = 7, H1GI3 = 0, H1GI11 = 7,
                   BIO_SEX = 1, PA55 = 40, FAMST5 = 1, AH_PVT = 100, H1ED16 = 1, PC38 = 0,
                   H1GI18 = 1, PA58 = 2, H1GH1 = 2, TST90598 = 0.1, PA57D = 0,
                   PC19A_P = 7, PC19B_O = 8, H1RM4 = 5, H1RM5 = 1, H1RF4 = 5, H1RF5 = 1,
                   PA13 = 1, PB9 = 1, GSWGT2 = 1000, stringsAsFactors = FALSE)
  for (j in 1:15) w1[[paste0("H1DS", j)]] <- 0
  for (j in 19:24) w1[[paste0("H1ED", j)]] <- 3
  for (j in 1:8) w1[[paste0("H1PR", j)]] <- 4
  # rows 1 to 8: parental employment (mother occupation, mother pay, father occupation, father pay)
  pe <- rbind(c(5, 1, 97, 7), c(16, 7, 97, 7), c(97, 7, 97, 7), c(5, 0, 3, 1),
              c(5, 8, 97, 7), c(5, 0, 96, 6), c(16, 7, 5, 0), c(5, 8, 3, 1))
  w1[1:8, c("H1RM4", "H1RM5", "H1RF4", "H1RF5")] <- pe
  pe_expected <- c("A resident parent works", "No resident parent works", "No resident parent",
                   "A resident parent works", NA, NA, "No resident parent works", "A resident parent works")
  # rows 9 to 14: birth weight (pounds, ounces)
  w1[9:14, c("PC19A_P", "PC19B_O")] <- rbind(c(7, 8), c(3, 99), c(12, 99), c(7, 98), c(98, 5), c(6, NA))
  # rows 15 to 18: delinquency (positives among the answered items; number unanswered)
  ds <- paste0("H1DS", 1:15)
  w1[15, ds] <- c(rep(2, 6), rep(0, 9))                          # 15 answered, 6 behaviours
  w1[16, ds] <- c(rep(1, 4), rep(0, 6), rep(8, 5))               # 10 answered, 4 behaviours
  w1[17, ds] <- c(rep(1, 4), rep(0, 5), rep(6, 6))               # 9 answered
  w1[18, ds] <- 9                                                # none answered
  # parent questionnaire source: rows 19 to 22 (PA13, PB9)
  w1[19:22, c("PA13", "PB9")] <- rbind(c(1, 0), c(0, 7), c(0, 0), c(6, 0))
  reg <- data.frame(source = "wave1_inhome", raw_variable = setdiff(names(w1), "RACE1"),
                    canonical_variable = canonical_join_variable_name(setdiff(names(w1), "RACE1")),
                    derived_from = NA_character_, stringsAsFactors = FALSE)
  reg <- validate_variable_source_registry(rbind(reg, data.frame(
    source = "race_w1", raw_variable = "RACE1", canonical_variable = canonical_join_variable_name("RACE1"),
    derived_from = NA_character_, stringsAsFactors = FALSE)))
  built <- function(...) construct_forced_wave1_W(w1, reg, opts = list(...))$data
  d <- built()
  stopifnot(identical(as.character(d$ParentEmployment_W1[1:8]), pe_expected),
            identical(levels(d$ParentEmployment_W1),
                      c("A resident parent works", "No resident parent works", "No resident parent")))
  dq <- built(parent_employment_source = "parent_questionnaire")
  stopifnot(identical(as.character(dq$ParentEmployment_W1[19:22]),
                      c("A parent works outside the home", "No parent works outside the home",
                        "No parent works outside the home", NA)))
  bad <- w1
  bad[1,c("H1RM4","H1RM5","H1RF4","H1RF5")] <- c(97,1,97,7)
  bad[2,c("H1RM4","H1RM5","H1RF4","H1RF5")] <- c(16,1,97,7)
  bbad <- suppressWarnings(construct_forced_wave1_W(bad,reg)$data)
  stopifnot(all(as.character(bbad$ParentEmployment_W1[1:2]) == "A resident parent works"))
  stopifnot(identical(as.integer(d$BirthWeightOuncesMissing_W1[9:14]),c(0L,0L,0L,1L,0L,1L)))
  bw <- d$BirthWeightOz_W1
  stopifnot(bw[9] == 120, bw[10] == 48, bw[11] == 192, isTRUE(all.equal(bw[12], 7 * 16 + 8)),
            is.na(bw[13]), isTRUE(all.equal(bw[14], 6 * 16 + 8)))
  stopifnot(built(birthweight_missing_ounces = "zero")$BirthWeightOz_W1[12] == 112,
            is.na(built(birthweight_missing_ounces = "missing")$BirthWeightOz_W1[12]),
            built(birthweight_missing_ounces = "missing")$BirthWeightOz_W1[10] == 48)
  stopifnot(d$Delinquency_W1[15] == 6, isTRUE(all.equal(d$Delinquency_W1[16], 4 * 15 / 10)),
            is.na(d$Delinquency_W1[17]), is.na(d$Delinquency_W1[18]), d$Delinquency_W1[1] == 0)
  d15 <- built(delinquency_min_items = 15L)$Delinquency_W1
  stopifnot(d15[15] == 6, is.na(d15[16]), d15[1] == 0)
  stopifnot(fail(built(parent_employment_source = "x")), fail(built(birthweight_missing_ounces = "x")),
            fail(built(delinquency_min_items = 0L)))
  cw <- cfg; cw$analysis$weight_var <- "GSWGT2"
  w1$GSWGT2[1:3] <- c(100, 0, NA)
  cw$causal_governance$survey_weight_covariate <- "none"
  stopifnot(identical(add_survey_weight_covariate(w1, reg, cw)$data, w1))
  cw$causal_governance$survey_weight_covariate <- "forced"
  cw$causal_governance$survey_weight_covariate_scale <- "log"
  sw <- add_survey_weight_covariate(w1, reg, cw)
  stopifnot(isTRUE(all.equal(sw$data$SurveyWeight_cov[1], log(100))), all(is.na(sw$data$SurveyWeight_cov[2:3])),
            isTRUE(all.equal(sw$data$SurveyWeight_cov[4], log(1000))),
            "SurveyWeight_cov" %in% sw$registry$raw_variable, "SurveyWeight_cov" %in% get_mandatory_W(cw),
            fail(add_survey_weight_covariate(sw$data, sw$registry, cw)))
  cw$causal_governance$survey_weight_covariate_scale <- "raw"
  stopifnot(add_survey_weight_covariate(w1, reg, cw)$data$SurveyWeight_cov[1] == 100)
  cw$causal_governance$survey_weight_covariate <- "candidate"
  stopifnot(!"SurveyWeight_cov" %in% get_mandatory_W(cw))
  stopifnot(all(is.infinite(prep_numeric_train(log(seq(50, 5000, length.out = 500)), cfg$final_preprocess,
                                               cfg$preprocessing, variable_name = "SurveyWeight_cov")$win_q)))
  with_setting <- function(section, name, value) { cc <- cfg; cc[[section]][[name]] <- value; cc }
  stopifnot(fail(validate_phase1_settings(with_setting("analysis", "military_weekly_hours", "39,43"))),
            fail(validate_phase1_settings(with_setting("analysis", "military_weekly_hours", Inf))),
            fail(validate_phase1_settings(with_setting("analysis", "military_in_labor_force", "TRUE"))),
            fail(validate_phase1_settings(with_setting("analysis", "military_hours_scope", "all"))),
            fail(validate_phase1_settings(with_setting("causal_governance", "delinquency_min_items", 10.7))),
            fail(validate_phase1_settings(with_setting("causal_governance", "survey_weight_covariate", "yes"))),
            fail(validate_phase1_settings(with_setting("learners", "glm_normalize_weights", NA))),
            !fail(validate_phase1_settings(with_setting("analysis", "military_weekly_hours", NA_real_))),
            !fail(validate_phase1_settings(cfg)))
  c61 <- cfg; c61$causal_governance$survey_weight_covariate <- "none"
  c61$causal_governance$additional_mandatory_W <- unique(c(c61$causal_governance$additional_mandatory_W, "BirthWeightOz_W1"))
  c61$final_tmle$drop_birthweight_parts_when_forced <- TRUE
  off61 <- c61; off61$final_tmle$drop_birthweight_parts_when_forced <- FALSE
  lb61 <- c61
  lb61$causal_governance$additional_mandatory_W <-
    setdiff(c61$causal_governance$additional_mandatory_W, "BirthWeightOz_W1")
  stopifnot(identical(birthweight_parts_out_of_screen(c61), c("PC19A_P", "PC19B_O")),
            identical(birthweight_parts_out_of_screen(off61), character(0)),
            identical(birthweight_parts_out_of_screen(lb61), character(0)),
            fail(validate_phase1_settings(with_setting("final_tmle", "drop_birthweight_parts_when_forced", "no"))))
  stopifnot(all(c("F8_survey_weight_forced", "F8b_survey_weight_candidate", "F9_military_structural_zero") %in%
                  names(configuration_action_scenarios())))
  g59 <- c((seq_len(600) / 601)^3 * 0.6, 0.05 + (seq_len(80) / 81) * 0.8); a59 <- rep(0:1, c(600L, 80L))
  w59 <- 1 + (seq_len(680) %% 7) / 7
  ob <- propensity_overlap_bins(g59, a59, w59, width = 0.025, min_cell = 10L)
  wide <- propensity_overlap_bins(g59, a59, w59 * 1000, width = 0.025, min_cell = 10L)
  stopifnot(nrow(ob) > 3L, abs(sum(ob$share_exposed) - 1) < 1e-9, abs(sum(ob$share_comparison) - 1) < 1e-9,
            all(ob$n_exposed == 0L | ob$n_exposed >= 10L), all(ob$n_comparison == 0L | ob$n_comparison >= 10L),
            sum(ob$n_exposed) == 80L, sum(ob$n_comparison) == 600L,
            isTRUE(all.equal(ob$upper[-nrow(ob)], ob$lower[-1L])), ob$lower[1L] == 0,
            isTRUE(all.equal(ob$share_exposed, wide$share_exposed)),            # weight scale does not matter
            nrow(propensity_overlap_bins(g59[1:5], a59[1:5], w59[1:5])) == 0L,  # one arm only: nothing
            nrow(propensity_overlap_bins(c(0.1, 0.2, 0.3), c(1L, 0L, 0L))) == 0L,  # only small cells: nothing
            fail(validate_phase1_settings(with_setting("diagnostics", "propensity_overlap_bin_width", 0))),
            fail(validate_phase1_settings(with_setting("diagnostics", "propensity_overlap_by_arm", "yes"))))
  cat("Phase 1 constructor, weight-copy and settings checks passed.\n")
  invisible(TRUE)
}

validate_cfg <- function(cfg) {
  for (mode in list(cfg$analysis$cohort_validation_action %||% "error",
                    cfg$stages$preflight_failure_action %||% "error"))
    if (length(mode) != 1L || is.na(mode) || !mode %in% c("error", "warn"))
      stop("Validation actions must be error or warn.", call. = FALSE)
  for (key in names(glmnet_default_solver_policies())) glmnet_solver_policy(cfg, key)
  if (length(setdiff(names(cfg$learners$glmnet_solver), names(glmnet_default_solver_policies()))))
    stop("Unknown glmnet solver policy key.", call. = FALSE)
  rule <- cfg$final_tmle$g_lower_rule %||% "fixed"
  if (length(rule)!=1L || is.na(rule) || !rule %in% c("fixed","sample_size"))
    stop("g_lower_rule must be fixed or sample_size.")
  if (isTRUE(cfg$final_tmle$broad_Q_candidate)) {
    for (nm in c("broad_Q_max_raw","broad_Q_max_processed")) {
      z <- cfg$final_tmle[[nm]]
      if (length(z)!=1L || !is.numeric(z) || !is.finite(z) || z<1 || z!=as.integer(z))
        stop("Invalid broader-Q budget: ",nm)
    }
  }
  if (isTRUE(cfg$final_tmle$residual_Q_candidate)) {
    for (nm in c("residual_Q_pilot_max_raw","residual_Q_add_max_raw","residual_Q_max_processed")) {
      z <- cfg$final_tmle[[nm]]
      if (length(z)!=1L || !is.numeric(z) || !is.finite(z) || z<1 || z!=as.integer(z))
        stop("Invalid residual-Q budget: ",nm)
    }
    if (!isTRUE(cfg$learners$Q$use_glmnet)) stop("Residual-Q requires Q glmnet enabled.")
    if (is.null(cfg$final_tmle$prespecified_W) && !isTRUE(cfg$final_tmle$broad_Q_candidate))
      stop("The v8.42 residual-Q route requires broad_Q_candidate=TRUE.", call. = FALSE)
  }
  if (isTRUE(cfg$safety$require_publication_ready_marker) && !isTRUE(cfg$global$save_stage_csvs))
    stop("Production artifact validation requires global$save_stage_csvs=TRUE; the previous FALSE default omitted required outputs.", call. = FALSE)
  # a misspelled screen_mode would silently run the cascade.
  # the GOAL data augmentation is a least-squares device; the exposure
  # model here is logistic, so lambda2 > 0 is refused.
  if (identical(cfg$final_tmle$screen_mode, "outcome_adaptive_lasso") &&
      any((cfg$final_tmle$oal_lambda2_grid %||% 0) > 0))
    stop("oal_lambda2_grid > 0 (GOAL) is not valid for the logistic exposure model.", call. = FALSE)
  if (!(cfg$final_tmle$screen_mode %||% "cascade") %in% c("cascade", "double_lasso", "outcome_adaptive_lasso"))
    stop("final_tmle$screen_mode must be cascade, double_lasso or outcome_adaptive_lasso.", call. = FALSE)
  if (!(cfg$learners$binary_metalearner %||% "NNLS") %in% c("NNLS", "NNloglik", "NNloglik_convex"))
    stop("learners$binary_metalearner must be NNloglik_convex, NNloglik or NNLS.", call. = FALSE)
  # SMD denominator and the optional cut-off for girls.
  sdm <- cfg$diagnostics$balance_sd_denominator %||% "group1"
  if (!sdm %in% c("group1", "pooled"))
    stop("diagnostics$balance_sd_denominator must be 'group1' or 'pooled'.", call. = FALSE)
  options(addhealth.balance_sd_denominator = sdm)
  cf_raw <- cfg$exposure$cutpoint_female %||% NA_real_
  cf <- suppressWarnings(as.numeric(cf_raw))
  if (length(cf) != 1L || (is.na(cf) && !is.na(cf_raw)) || (!is.na(cf) && (cf < 0 || cf > 57)))
    stop("exposure$cutpoint_female must be NA or a number in [0, 57].", call. = FALSE)
  pw <- cfg$final_tmle$prespecified_W   
  if (!is.null(pw) && "FORCED_SET" %in% pw && length(pw) != 1L)
    stop("final_tmle$prespecified_W = \"FORCED_SET\" must be used on its own.", call. = FALSE)
  # every library must keep at least one candidate.
  for (m in c("Q", "g", "pi")) build_sl_library(cfg, m)   # stops if a library is empty
  if (!is.null(cfg$learners$auxiliary_binary_library))
    stop("learners$auxiliary_binary_library is replaced by auxiliary_use_mean and auxiliary_use_glmnet (patch 47).",
         call. = FALSE)
  if (!isTRUE(cfg$learners$auxiliary_use_mean %||% TRUE) && !isTRUE(cfg$learners$auxiliary_use_glmnet %||% TRUE) &&
      !isTRUE(cfg$learners$auxiliary_use_glm_forced_set %||% FALSE) &&
      !isTRUE(cfg$learners$auxiliary_use_ranger %||% FALSE))
    stop("The auxiliary binary library is empty: enable at least one auxiliary learner.", call. = FALSE)
  if (isTRUE(cfg$analysis$calibrate_g) && identical(cfg$analysis$g_calibration_method %||% "", "select") &&
      !identical(cfg$learners$binary_metalearner %||% "NNLS", "NNLS"))
    warning("calibrate_g with g_calibration_method = 'select' chooses calibration on log-loss margins; ",
            "prefer a prespecified method ('platt').", call. = FALSE)
  # ---- Diagnostic-driven toggles: validate before anything expensive --------
  pm <- cfg$analysis$protected_W_mode %||% "items"
  if (length(pm) != 1L || is.na(pm) || !pm %in% c("items", "summary", "both"))
    stop("cfg$analysis$protected_W_mode must be one of items, summary, both.",
         call. = FALSE)
  for (nm in c("calibrate_g", "calibrate_pi", "restrict_wave1_depressed",
               "adaptive_g_truncation", "adaptive_g_truncation_apply", "enable_dsp4_audit",
               "auto_military_prison_status")) {
    z <- cfg$analysis[[nm]] %||% FALSE
    if (!is.logical(z) || length(z) != 1L || is.na(z))
      stop("cfg$analysis$", nm, " must be a single TRUE or FALSE.", call. = FALSE)
  }
  for (target in c("g", "pi")) {
    method <- cfg$analysis[[paste0(target, "_calibration_method")]] %||% "platt"
    if (length(method) != 1L || is.na(method) || !method %in% c("select", "platt", "isotonic"))
      stop(target, "_calibration_method must be select, platt or isotonic.", call. = FALSE)
    cand <- cfg$analysis[[paste0(target, "_calibration_candidates")]] %||% c("identity", "platt")
    if (!is.character(cand) || !length(cand) || anyNA(cand) || anyDuplicated(cand) ||
        !all(cand %in% c("identity", "platt", "isotonic")))
      stop(target, "_calibration_candidates must be unique names from identity, platt, isotonic.",
           call. = FALSE)
  }
  # glmnet standardizes its inputs internally, using the survey
  # weights (weighted means and SDs), in the lasso screens and in the Super Learner's
  # glmnet. Without it the penalty would fall unevenly on variables measured in
  # different units. Forest and boosting are unaffected by scale.
  if (!isTRUE(cfg$learners$glmnet$standardize %||% TRUE))
    warning("learners$glmnet$standardize is FALSE: the lasso screens and glmnet learners will ",
            "penalize unstandardized columns, so selection depends on each variable's units.",
            call. = FALSE)
  cut <- cfg$analysis$wave1_depression_cutpoint %||% 19
  if (!is.numeric(cut) || length(cut) != 1L || !is.finite(cut) || cut < 0 || cut > 57)
    stop("wave1_depression_cutpoint must be in [0,57].", call. = FALSE)
  validate_exposure_mode_cfg(cfg)
  dm <- resolve_status_mode(cfg)
  if (length(dm) != 1L || is.na(dm) || !dm %in% c("audit_only", "composite", "exclude_sensitivity"))
    stop("Invalid dsp4_mode.", call. = FALSE)
  zf <- as.character(cfg$analysis$dsp4_structural_zero_families %||% character(0))
  if (length(zf) && !all(zf %in% names(cfg$outcome$families)))
    stop("cfg$analysis$dsp4_structural_zero_families names an unknown family: ",
         paste(setdiff(zf, names(cfg$outcome$families)), collapse = ", "),
         call. = FALSE)
  if (length(zf) && !all(zf %in% c("HoursWorked", "LaborForceParticipation")))
    stop("Disposition recoding is supported only for Wave-IV hours/LFP, never annual earnings.", call. = FALSE)
  if (459L %in% (cfg$analysis$dsp4_structural_zero_codes %||% integer(0)))
    stop("DSP4 death code 459 is audit-only: use dated mortality adjudication for composite zeros.", call. = FALSE)
  if (!identical(dm, "audit_only")) {
    if (!cfg$outcome$family %in% zf || !identical(as.integer(cfg$outcome$current_wave %||% cfg$outcome$waves), 4L))
      stop("Active status recoding requires a supported Wave-IV labor outcome.", call. = FALSE)
    p <- cfg$paths$verified_labor_status
    if (!isTRUE(cfg$analysis$auto_military_prison_status) &&
        (is.null(p) || length(p) != 1L || is.na(p) || !nzchar(p) || !file.exists(p)))
      stop("Active status recoding requires an existing verified_labor_status CSV; see its documented schema.", call. = FALSE)
  }
  if (isTRUE(cfg$analysis$adaptive_g_truncation) &&
      length(cfg$analysis$adaptive_g_truncation_grid %||% numeric(0)) < 2L)
    stop("adaptive_g_truncation needs at least two candidate bounds.",
         call. = FALSE)
  grid <- cfg$analysis$adaptive_g_truncation_grid %||% c(0.005, 0.01)
  if (!is.numeric(grid) || any(!is.finite(grid) | grid <= 0 | grid >= 0.5))
    stop("Every comparison g floor must be finite and in (0,0.5).", call. = FALSE)
  if (isTRUE(cfg$analysis$adaptive_g_truncation_apply))
    stop(paste0("Automatic selection using final ATT/SE is unsupported: the previous MSE proxy ",
                "did not estimate bias and its selection uncertainty was absent. Use a fixed-bound ",
                "sensitivity or training-only calibration instead."), call. = FALSE)
  # --- Rough-screen helper settings -----------------------------------------
  if (!cfg$rough_prescreen$cutoff_rule %in% c("positive","knee","topk"))
    stop("rough_prescreen$cutoff_rule must be one of 'positive', 'knee', 'topk'.", call. = FALSE)
  if (!isTRUE(cfg$rough_prescreen$cluster_aware_folds))
    stop("rough_prescreen$cluster_aware_folds must remain TRUE; row-level screening folds are disabled.", call. = FALSE)
  if (!identical(tolower(cfg$final_tmle$att_estimator %||% "tmle"), "tmle"))
    stop(paste0(
      "final_tmle$att_estimator must be 'tmle'. The one-step AIPTW estimate ",
      "is retained as a diagnostic comparator but is not a supported headline option."),
      call. = FALSE)
  if (!is.null(cfg$final_tmle$primary_estimand) &&
      !cfg$final_tmle$primary_estimand %in% c("ate", "trimmed", "att"))
    stop("final_tmle$primary_estimand must be one of 'ate', 'trimmed', 'att'.", call. = FALSE)
  if (identical(cfg$final_tmle$primary_estimand, "att") && !isTRUE(cfg$final_tmle$report_att))
    stop("final_tmle$primary_estimand='att' requires report_att=TRUE.", call. = FALSE)
  if (cfg$rough_prescreen$folds < 2L || cfg$final_tmle$vfolds < 2L ||
      cfg$final_tmle$internal_superlearner_folds < 2L ||
      cfg$final_tmle$rough_folds < 2L)
    stop("All rough/final fold counts must be at least 2.", call. = FALSE)
  
  # --- Causal-variable governance -----------------------------------------
  denied_sources <- cfg$causal_governance$excluded_candidate_sources %||% "birth_records"
  if (!is.character(denied_sources) || anyNA(denied_sources) ||
      any(!nzchar(trimws(denied_sources))) || anyDuplicated(tolower(trimws(denied_sources))))
    stop("excluded_candidate_sources must be unique nonblank source names.", call. = FALSE)
  if (!"birth_records" %in% tolower(trimws(denied_sources)))
    stop("This release requires birth_records excluded from candidate W.", call. = FALSE)
  mandatory_W <- get_mandatory_W(cfg)
  if (anyDuplicated(canonical_role_key(mandatory_W)))
    stop("Mandatory W names are duplicated after canonical join-suffix removal.", call. = FALSE)
  excluded_keys <- canonical_role_key(cfg$analysis$extra_exclude_from_candidates %||% character(0))
  conflict_mandatory <- mandatory_W[canonical_role_key(mandatory_W) %in% excluded_keys]
  if (length(conflict_mandatory))
    stop("Mandatory W variable(s) are also configured for exclusion: ",
         paste(conflict_mandatory, collapse = ", "), call. = FALSE)
  if (!isTRUE(cfg$final_tmle$mandatory_W_bypass_screening %||% FALSE))
    stop("mandatory_W_bypass_screening must remain TRUE.", call. = FALSE)
  validate_phase1_settings(cfg)   
  
  transform <- tolower(cfg$outcome$compensation_transform %||% "identity")
  if (!transform %in% c("identity", "log1p", "asinh"))
    stop("outcome$compensation_transform must be identity, log1p, or asinh.", call. = FALSE)
  if (isTRUE(cfg$outcome$log_transform %||% FALSE))
    stop("Legacy outcome$log_transform must remain FALSE; use compensation_transform.", call. = FALSE)
  if (!is.finite(cfg$outcome$compensation_asinh_scale %||% NA_real_) ||
      cfg$outcome$compensation_asinh_scale <= 0)
    stop("outcome$compensation_asinh_scale must be positive and finite.", call. = FALSE)
  if (!is.logical(cfg$outcome$compensation_exact_only) ||
      length(cfg$outcome$compensation_exact_only) != 1L)
    stop("outcome$compensation_exact_only must be a single logical value.", call. = FALSE)
  policy_components <- cfg$policy$enable_policy_components %||% TRUE
  policy_translation <- cfg$policy$enable_att_prevalence_translation %||% TRUE
  policy_fail <- cfg$policy$fail_on_policy_component_checks %||% TRUE
  if (!is.logical(policy_components) || length(policy_components) != 1L || is.na(policy_components) ||
      !is.logical(policy_translation) || length(policy_translation) != 1L || is.na(policy_translation) ||
      !is.logical(policy_fail) || length(policy_fail) != 1L || is.na(policy_fail))
    stop("Policy component, translation, and failure controls must each be one nonmissing logical value.", call. = FALSE)
  if (isTRUE(policy_translation) && !isTRUE(policy_components))
    stop("policy$enable_att_prevalence_translation=TRUE requires enable_policy_components=TRUE.", call. = FALSE)
  if (isTRUE(policy_translation) &&
      length(cfg$policy$relative_prevalence_reductions %||% numeric(0)) &&
      (any(!is.finite(cfg$policy$relative_prevalence_reductions)) ||
       any(cfg$policy$relative_prevalence_reductions <= 0) ||
       any(cfg$policy$relative_prevalence_reductions > 1)))
    stop("Policy relative prevalence reductions must lie in (0,1].", call. = FALSE)
  q_clip_bounds <- c(cfg$final_tmle$Q_clip_warning_fraction,
                     cfg$final_tmle$Q_clip_review_fraction)
  if (any(!is.finite(q_clip_bounds)) || any(q_clip_bounds < 0) ||
      any(q_clip_bounds > 1) || q_clip_bounds[1] > q_clip_bounds[2])
    stop("Q clipping warning/review fractions must be ordered in [0,1].", call. = FALSE)
  completion_toggle <- cfg$diagnostics$enable_wave2_completion_diagnostic %||% TRUE
  mnar_toggle <- cfg$diagnostics$enable_mnar_pattern_mixture %||% TRUE
  evalue_toggle <- cfg$diagnostics$enable_evalue %||% FALSE
  diagnostic_toggles <- list(
    enable_wave2_completion_diagnostic = completion_toggle,
    enable_mnar_pattern_mixture = mnar_toggle,
    enable_mnar_two_part = cfg$diagnostics$enable_mnar_two_part %||% TRUE,
    enable_evalue = evalue_toggle)
  bad_diagnostic_toggles <- names(diagnostic_toggles)[!vapply(
    diagnostic_toggles,
    function(z) is.logical(z) && length(z) == 1L && !is.na(z),
    logical(1))]
  if (length(bad_diagnostic_toggles))
    stop("Diagnostic toggles must each be one nonmissing logical value: ",
         paste(bad_diagnostic_toggles, collapse = ", "), ".", call. = FALSE)
  balance_progress_every <- cfg$diagnostics$balance_progress_every %||% 500L
  if (!is.numeric(balance_progress_every) || length(balance_progress_every) != 1L ||
      is.na(balance_progress_every) || !is.finite(balance_progress_every) ||
      balance_progress_every < 1 ||
      abs(balance_progress_every - round(balance_progress_every)) > 1e-8)
    stop("diagnostics$balance_progress_every must be one positive integer.", call. = FALSE)
  if (isTRUE(cfg$diagnostics$enable_mnar_pattern_mixture %||% TRUE)) {
    mnar_grid <- as.numeric(cfg$diagnostics$mnar_shift_sd_grid %||% numeric(0))
    if (!length(mnar_grid) || any(!is.finite(mnar_grid)) || !any(mnar_grid == 0))
      stop("Enabled MNAR diagnostics require a finite shift grid containing zero.", call. = FALSE)
  }
  
  if (isTRUE(cfg$diagnostics$enable_mnar_two_part %||% TRUE)) {
    zg <- cfg$diagnostics$mnar_two_part_zero_grid %||% c(0,0.05,0.10,0.20)
    dg <- cfg$diagnostics$mnar_two_part_delta_grid
    if (!is.numeric(zg) || !length(zg) || any(!is.finite(zg)) ||
        any(zg<0 | zg>1) || !any(zg==0))
      stop("Two-part MNAR zero grid must lie in [0,1] and include zero.",call.=FALSE)
    if (!is.null(dg) && (!is.numeric(dg) || !length(dg) ||
        any(!is.finite(dg)) || !any(dg==0)))
      stop("Two-part MNAR delta grid must be NULL or finite and include zero.",call.=FALSE)
    if (length(unique(zg))^2*(if(is.null(dg)) 5L else length(unique(dg)))^2>10000L)
      stop("Two-part MNAR grid exceeds 10000 scenarios.",call.=FALSE)
  }

  mort_base <- cfg$mortality_sensitivity %||% list(enabled = FALSE)
  mortality_enabled <- mort_base$enabled %||% FALSE
  if (!is.logical(mortality_enabled) || length(mortality_enabled) != 1L ||
      is.na(mortality_enabled))
    stop("mortality_sensitivity$enabled must be one nonmissing logical value.", call. = FALSE)
  enabled_waves <- as.integer(mort_base$enabled_waves %||% integer(0))
  if (anyNA(enabled_waves) || any(!enabled_waves %in% c(3L, 4L)) || anyDuplicated(enabled_waves))
    stop("mortality_sensitivity$enabled_waves must contain unique Wave III/IV integers only.", call. = FALSE)
  if (isTRUE(mortality_enabled) && !setequal(enabled_waves, c(3L, 4L)))
    stop("Production mortality must be enabled for both supported outcome waves III and IV.",
         call. = FALSE)
  if (isTRUE(mortality_enabled) && length(enabled_waves)) {
    if (!is.character(cfg$paths$mortality) || length(cfg$paths$mortality) != 1L ||
        is.na(cfg$paths$mortality) || !nzchar(trimws(cfg$paths$mortality)))
      stop("Enabled mortality sensitivity requires cfg$paths$mortality.", call. = FALSE)
    if (!is.character(mort_base$source_var) || length(mort_base$source_var) != 1L ||
        is.na(mort_base$source_var) || !nzchar(trimws(mort_base$source_var)))
      stop("Enabled mortality sensitivity requires one nonblank source_var.", call. = FALSE)
    if (!is.character(mort_base$source_month_var) || length(mort_base$source_month_var) != 1L ||
        is.na(mort_base$source_month_var) || !nzchar(trimws(mort_base$source_month_var)))
      stop("Enabled mortality sensitivity requires one nonblank source_month_var.", call. = FALSE)
    month_limits <- suppressWarnings(as.integer(c(
      mort_base$valid_month_min, mort_base$valid_month_max)))
    if (length(month_limits) != 2L || anyNA(month_limits) ||
        !identical(month_limits, c(1L, 12L)))
      stop("Mortality valid month limits must be exactly 1 through 12.", call. = FALSE)
    invalid_month_codes <- suppressWarnings(as.integer(
      mort_base$invalid_month_codes %||% integer(0)))
    if (anyNA(invalid_month_codes) || anyDuplicated(invalid_month_codes) ||
        !997L %in% invalid_month_codes)
      stop("Mortality invalid_month_codes must be unique integers and include 997.", call. = FALSE)
    common_gates <- c("native_missing_means_no_death", "fail_on_unrecognized_codes",
                      "require_complete_linkage", "fail_on_death_with_observed_original_outcome",
                      "composite_zero_at_death")
    for (nm in common_gates) {
      z <- mort_base[[nm]]
      if (!is.logical(z) || length(z) != 1L || is.na(z))
        stop("Mortality gate control must be one nonmissing logical: ", nm, call. = FALSE)
    }
    for (w in enabled_waves) {
      mort <- resolve_mortality_spec(cfg, w)
      scalar_text <- c("derived_death_year_var", "derived_death_month_var",
                       "death_in_window_var", "death_before_outcome_var",
                       "timing_status_var", "linkage_audit_csv",
                       "interview_timing_audit_csv", "contradiction_audit_csv",
                       "output_csv")
      for (nm in scalar_text) {
        z <- mort[[nm]] %||% NULL
        if (!is.character(z) || length(z) != 1L || is.na(z) || !nzchar(trimws(z)))
          stop(sprintf("Enabled Wave %d mortality requires one nonblank %s.", w, nm), call. = FALSE)
      }
      yr <- as.integer(c(mort$death_year_start, mort$death_year_end,
                         mort$valid_year_min, mort$valid_year_max))
      if (length(yr) != 4L || anyNA(yr) || yr[1L] > yr[2L] ||
          yr[3L] > yr[1L] || yr[4L] < yr[2L])
        stop(sprintf("Wave %d mortality year-window and valid-year limits are inconsistent.", w), call. = FALSE)
      raw_spec <- (mort_base$wave_specs %||% list())[[as.character(w)]] %||% list()
      mode <- as.character(mort$timing_mode %||% "fixed_window")
      if (length(mode) != 1L || is.na(mode) ||
          !mode %in% c("fixed_window", "interview_month"))
        stop(sprintf("Wave %d mortality timing_mode is invalid.", w), call. = FALSE)
      expected_end <- c(`3` = 2002L, `4` = 2009L)[as.character(w)]
      if (!identical(mode, "interview_month") ||
          !identical(as.integer(mort$death_year_end), as.integer(expected_end)))
        stop(sprintf(
          "Wave %d mortality must use interview_month timing through %d.",
          w, as.integer(expected_end)), call. = FALSE)
      if (!is.null(raw_spec$timing_mode_by_family) ||
          !is.null(raw_spec$death_year_end_by_family))
        stop(sprintf(
          "Wave %d mortality must use one harmonized timing_mode and endpoint across supported outcome families.",
          w), call. = FALSE)
      mortality_roles <- canonical_role_key(c(
        cfg$analysis$id_var, cfg$analysis$cluster_var, cfg$analysis$strata_var,
        cfg$analysis$weight_var, cfg$analysis$exposure_var,
        cfg$analysis$outcome_var, cfg$analysis$outcome_observed_var))
      role_vars <- unique(c(mort$source_var, mort$source_month_var,
                            mort$derived_death_year_var, mort$derived_death_month_var,
                            mort$death_in_window_var, mort$death_before_outcome_var,
                            mort$timing_status_var, mort$interview_year_var %||% character(0),
                            mort$interview_month_var %||% character(0)))
      if (anyDuplicated(canonical_role_key(role_vars)))
        stop(sprintf("Wave %d mortality role variables are not unique after canonicalization.", w),
             call. = FALSE)
      if (any(canonical_role_key(role_vars) %in% mortality_roles))
        stop("Mortality role variable conflicts with a core analysis variable.", call. = FALSE)
      
      if (identical(mode, "interview_month")) {
        iy <- mort$interview_year_var %||% NULL
        im <- mort$interview_month_var %||% NULL
        for (z in list(iy, im)) {
          if (!is.character(z) || length(z) != 1L || is.na(z) || !nzchar(trimws(z)))
            stop(sprintf("Wave %d interview-month mortality requires nonblank interview year/month variables.", w),
                 call. = FALSE)
        }
        iy_lim <- suppressWarnings(as.integer(c(
          mort$interview_year_valid_min, mort$interview_year_valid_max)))
        im_lim <- suppressWarnings(as.integer(c(
          mort$interview_month_valid_min, mort$interview_month_valid_max)))
        if (length(iy_lim) != 2L || anyNA(iy_lim) || iy_lim[1L] > iy_lim[2L])
          stop(sprintf("Wave %d mortality interview-year limits are invalid.", w), call. = FALSE)
        if (length(im_lim) != 2L || anyNA(im_lim) ||
            !identical(im_lim, c(1L, 12L)))
          stop(sprintf("Wave %d mortality interview-month limits must be 1 through 12.", w),
               call. = FALSE)
      }
    }
  }
  
  # --- v6 outcome-family validation ---------------------------------------
  allowed_families <- c("EducationalAttainment","LaborForceParticipation","HoursWorked","UsualHours",
                        "Compensation","HealthStatus","MentalHealth","SubstanceUse",
                        "PassThrough")   # pass-through negative-control outcome family
  if (!cfg$outcome$family %in% allowed_families)
    stop(sprintf("cfg$outcome$family must be one of: %s.",
                 paste(allowed_families, collapse = ", ")), call. = FALSE)
  fam_cfg <- cfg$outcome$families[[cfg$outcome$family]]
  if (is.null(fam_cfg))
    stop(sprintf("cfg$outcome$families$%s is missing.", cfg$outcome$family), call. = FALSE)
  if (identical(fam_cfg$type, "binary_nested")) {
    if (!is.null(cfg$outcome$family_member) &&
        !(cfg$outcome$family_member %in% names(fam_cfg$members)))
      stop(sprintf("cfg$outcome$family_member '%s' not in %s$members.",
                   cfg$outcome$family_member, cfg$outcome$family), call. = FALSE)
  } else if (!is.null(cfg$outcome$family_member)) {
    warning(sprintf("family_member ignored for non-nested family '%s'.", cfg$outcome$family))
  }
  
  waves <- cfg$outcome$waves
  if (identical(waves, "all")) {
    waves <- supported_outcome_waves(cfg$outcome$family)
  }
  if (!is.numeric(waves) || any(!waves %in% 3:5))
    stop("cfg$outcome$waves must be integer(s) in 3:5 (post-exposure waves) ",
         "or the string 'all'.", call. = FALSE)
  
  supported <- supported_outcome_waves(cfg$outcome$family)
  if (!length(supported))
    stop(sprintf(
      "Outcome family '%s' is hard-blocked in this production program.",
      cfg$outcome$family), call. = FALSE)
  unsupported <- setdiff(as.integer(waves), supported)
  if (length(unsupported))
    stop(sprintf(
      "Outcome family '%s' is not supported at wave(s) %s; supported wave(s): %s.",
      cfg$outcome$family, paste(unsupported, collapse = ", "),
      paste(supported, collapse = ", ")), call. = FALSE)
  
  verified <- vapply(as.integer(waves), function(w)
    is_verified_outcome_spec(cfg, cfg$outcome$family, w), logical(1))
  if (any(!verified)) {
    bad_waves <- paste(as.integer(waves)[!verified], collapse = ", ")
    msg_txt <- sprintf(
      paste0("Outcome specification is not production-verified: family='%s', wave(s)=%s. ",
             "Only production-verified family/wave mappings and explicitly configured PassThrough outcomes ",
             "are allowed by default. Verify the codebook mapping, then set ",
             "cfg$safety$allow_unverified_outcome_specs=TRUE deliberately."),
      cfg$outcome$family, bad_waves)
    if (!isTRUE(cfg$safety$allow_unverified_outcome_specs %||% FALSE))
      stop(msg_txt, call. = FALSE)
    warning(msg_txt, call. = FALSE)
  }
  invisible(TRUE)
}

load_required_packages <- function(cfg) {
  required <- c("haven", "dplyr", "purrr")
  need_modeling <- isTRUE(cfg$stages$run_final_cv_tmle) ||
    isTRUE(cfg$stages$run_preflight_unit_test)
  if (need_modeling) {
    required <- c(required, "SuperLearner", "glmnet", "survey")
    use_ranger <- any(vapply(cfg$learners[c("Q", "g", "pi")],
                             function(x) isTRUE(x$use_ranger) ||
                               isTRUE(x$use_ranger_control_arm), logical(1)))
    use_xgb <- any(vapply(cfg$learners[c("Q", "g", "pi")],
                          function(x) isTRUE(x$use_xgboost) ||
                            isTRUE(x$use_xgboost_control_arm) ||
                            isTRUE(x$use_xgboost_rich) ||
                            isTRUE(x$use_twopart_xgboost), logical(1)))   
    use_earth <- any(vapply(cfg$learners[c("Q", "g", "pi")],
                            function(x) isTRUE(x$use_earth), logical(1)))
    use_gam <- any(vapply(cfg$learners[c("Q", "g", "pi")],
                          function(x) isTRUE(x$use_gam) || isTRUE(x$use_gam_forced_set), logical(1)))
    use_nnet <- any(vapply(cfg$learners[c("Q", "g", "pi")],
                           function(x) isTRUE(x$use_nnet), logical(1)))
    use_svm <- any(vapply(cfg$learners[c("Q", "g", "pi")],
                          function(x) isTRUE(x$use_svm), logical(1)))
    if (use_ranger || isTRUE(cfg$learners$auxiliary_use_ranger)) required <- c(required, "ranger")
    if (use_xgb) required <- c(required, "xgboost", "Matrix")
    if (use_earth) required <- c(required, "earth")
    if (use_gam) required <- c(required, "mgcv")
    if (use_nnet) required <- c(required, "nnet")
    if (use_svm) required <- c(required, "e1071")
  }
  required <- unique(required)
  missing_pkgs <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0L)
    stop("Please install required package(s): ",
         paste(missing_pkgs, collapse = ", "), call. = FALSE)
  if ("survey" %in% required && utils::packageVersion("survey") < package_version("4.1.0"))
    stop("Package 'survey' version 4.1.0 or newer is required for the declared weighted Hyndman-Fan quantile rules.", call. = FALSE)
  validate_runtime_environment(cfg, required)
  suppressPackageStartupMessages({
    library(haven); library(dplyr); library(purrr)
    if ("SuperLearner" %in% required) library(SuperLearner)
    if ("glmnet" %in% required) library(glmnet)
    if ("survey" %in% required) library(survey)
    if ("ranger" %in% required) library(ranger)
    if ("xgboost" %in% required) library(xgboost)
    if ("Matrix" %in% required) library(Matrix)
    if ("earth" %in% required) library(earth)
    if ("mgcv" %in% required) library(mgcv)
    if ("nnet" %in% required) library(nnet)
    if ("e1071" %in% required) library(e1071)
  })
}


# Deliberately do not validate or attach packages at source time. This file is
# safe to source with autorun_pipeline=FALSE so the analyst can resolve the
# explicit restricted-codebook decisions in cfg. Every executable entry point
# validates the complete configuration and loads exactly the packages required
# by the enabled learners before reading data or fitting models.

# =============================================================================
