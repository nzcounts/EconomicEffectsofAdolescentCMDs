# Construct exposure, outcomes, survey design and covariates.
# 3) BASE DATA CONSTRUCTION
# =============================================================================
# Plain-English role: read the Add Health .xpt files, join them on AID/PSUSCID,
# then build the exposure (depression) and outcome (raw annual earnings) from raw
# items. Everything downstream starts from the single main_df produced here.

canonical_join_variable_name <- function(x) {
  x <- trimws(as.character(x))
  sub("(?:\\.[xy])+$", "", x, perl = TRUE)
}

canonical_role_key <- function(x) {
  toupper(canonical_join_variable_name(x))
}

empty_variable_source_registry <- function() {
  data.frame(
    source = character(0),
    raw_variable = character(0),
    canonical_variable = character(0),
    derived_from = character(0),
    stringsAsFactors = FALSE)
}

validate_variable_source_registry <- function(registry, label = "variable source registry") {
  required <- names(empty_variable_source_registry())
  if (!is.data.frame(registry))
    stop(label, " must be a data frame.", call. = FALSE)
  missing_cols <- setdiff(required, names(registry))
  if (length(missing_cols))
    stop(label, " is missing required column(s): ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  registry <- registry[, required, drop = FALSE]
  if (!nrow(registry)) return(registry)
  
  for (nm in required) registry[[nm]] <- as.character(registry[[nm]])
  if (anyNA(registry$source) || any(!nzchar(trimws(registry$source))) ||
      anyNA(registry$raw_variable) || any(!nzchar(trimws(registry$raw_variable))) ||
      anyNA(registry$canonical_variable) ||
      any(!nzchar(trimws(registry$canonical_variable))))
    stop(label, " contains missing or blank required values.", call. = FALSE)
  
  expected_canonical <- canonical_join_variable_name(registry$raw_variable)
  bad_canonical <- which(toupper(registry$canonical_variable) != toupper(expected_canonical))
  if (length(bad_canonical)) {
    ii <- head(bad_canonical, 8L)
    stop(sprintf(
      "%s has canonical-name mismatches, for example: %s.",
      label, paste(sprintf("%s->%s (expected %s)",
                           registry$raw_variable[ii], registry$canonical_variable[ii],
                           expected_canonical[ii]), collapse = "; ")), call. = FALSE)
  }
  
  key <- paste(toupper(trimws(registry$source)),
               toupper(trimws(registry$raw_variable)), sep = "::")
  duplicate_keys <- unique(key[duplicated(key)])
  if (length(duplicate_keys)) {
    for (kk in duplicate_keys) {
      d <- registry[key == kk, , drop = FALSE]
      signatures <- paste(d$canonical_variable,
                          ifelse(is.na(d$derived_from), "", d$derived_from), sep = "|")
      if (length(unique(signatures)) > 1L)
        stop(label, " contains conflicting duplicate source/raw-variable records for ",
             kk, ".", call. = FALSE)
    }
    registry <- registry[!duplicated(key), , drop = FALSE]
    rownames(registry) <- NULL
  }
  registry
}

get_variable_source_registry <- function(df, cfg, required = TRUE) {
  registry <- attr(df, "variable_source_registry")
  if (is.null(registry)) registry <- cfg$preprocessing$variable_source_registry %||% NULL
  if (is.null(registry)) {
    if (isTRUE(required))
      stop("The descriptive variable-source registry is absent; rebuild the cache with this pipeline version.",
           call. = FALSE)
    return(empty_variable_source_registry())
  }
  validate_variable_source_registry(registry)
}

# Resolves cfg$final_tmle$protected_W through cfg$analysis$protected_W_mode.
# "items" = H1FS1-19 (status quo); "summary" = MHSum_W1; "both" = union.
# Returning a non-empty vector in every mode keeps the raw-variable provenance
# audits populated, which is why no mode yields character(0).
resolve_protected_W <- function(cfg) {
  mode <- cfg$analysis$protected_W_mode %||% "items"
  if (!mode %in% c("items", "summary", "both"))
    stop("cfg$analysis$protected_W_mode must be items, summary or both.",
         call. = FALSE)
  items <- as.character(cfg$final_tmle$protected_W_items %||% paste0("H1FS", 1:19))
  summ  <- as.character(cfg$final_tmle$protected_W_summary %||% "MHSum_W1")
  switch(mode, items = items, summary = summ, both = unique(c(items, summ)))
}

get_mandatory_W <- function(cfg) {
  additional <- trimws(as.character(
    cfg$causal_governance$additional_mandatory_W %||% character(0)))
  additional <- additional[!is.na(additional) & nzchar(additional)]
  # the copy of the survey weight is forced when the setting says so.
  if (identical(as.character(cfg$causal_governance[["survey_weight_covariate"]] %||% "none"), "forced"))
    additional <- c(additional, "SurveyWeight_cov")
  unique(c(as.character(resolve_protected_W(cfg)), additional))
}

score_wave1_cesd <- function(df) {
  items <- paste0("H1FS", 1:19)
  assert_required_columns(df, items, "Wave-I CES-D scoring")
  x <- vapply(items, function(nm) to_numeric_codes(df[[nm]]), numeric(nrow(df)))
  x <- matrix(x, nrow = nrow(df), ncol = 19L)
  x[!is.finite(x) | !x %in% 0:3] <- NA_real_
  x[, c(4L, 8L, 11L, 15L)] <- 3 - x[, c(4L, 8L, 11L, 15L), drop = FALSE]
  rowSums(x, na.rm = FALSE)
}


exposure_scope_mode <- function(cfg) cfg$exposure$exposure_mode %||% "wave2_only"

validate_exposure_mode_cfg <- function(cfg) {
  mode <- exposure_scope_mode(cfg)
  if (!is.character(mode) || length(mode) != 1L || is.na(mode) ||
      !mode %in% c("wave2_only", "wave3_complete", "durable_control"))
    stop("exposure$exposure_mode must be wave2_only, wave3_complete or durable_control.",
         call. = FALSE)
  if (identical(mode, "wave2_only")) return(invisible(TRUE))
  ex <- cfg$exposure
  items <- ex$wave3_cesd_items; rv <- ex$wave3_cesd_reverse_items
  miss <- ex$wave3_cesd_missing_codes; cut <- ex$wave3_cesd_cutpoint
  if (!is.character(items) || length(items) < 2L || anyNA(items) ||
      any(!nzchar(items)) || anyDuplicated(items))
    stop("exposure$wave3_cesd_items must be unique nonblank item names.", call. = FALSE)
  if (!is.character(rv) || anyNA(rv) || anyDuplicated(rv) || !all(rv %in% items))
    stop("exposure$wave3_cesd_reverse_items must be a subset of wave3_cesd_items.", call. = FALSE)
  if (!is.numeric(miss) || any(!is.finite(miss)) || any(miss %in% 0:3))
    stop("exposure$wave3_cesd_missing_codes must be finite reserve codes outside 0:3.", call. = FALSE)
  if (!is.numeric(cut) || length(cut) != 1L || !is.finite(cut) ||
      cut < 1 || cut > 3 * length(items))
    stop("exposure$wave3_cesd_cutpoint is outside the scale range.", call. = FALSE)
  if (is.null(cfg$paths$wave3_inhome) || !nzchar(cfg$paths$wave3_inhome))
    stop("exposure_mode '", mode, "' requires cfg$paths$wave3_inhome.", call. = FALSE)
  if (!all(items %in% (ex$drop_from_candidates %||% character(0))))
    stop("Wave-III exposure items must be listed in exposure$drop_from_candidates.", call. = FALSE)
  # Prevalence in the restricted sample is not the population prevalence, so a
  # prevalence elasticity computed here would be mislabelled.
  if (isTRUE(cfg$policy$enable_att_prevalence_translation %||% TRUE))
    stop("exposure_mode '", mode, "' requires policy$enable_att_prevalence_translation=FALSE; ",
         "the prevalence-based policy translation belongs to the wave2_only analysis.",
         call. = FALSE)
  invisible(TRUE)
}

# Complete-scale Wave-III indicator aligned to `ids`. NA = not interviewed at
# Wave III or any item missing/refused; no item is prorated or imputed.
score_wave3_depression <- function(ids, w3, cfg) {
  id <- cfg$analysis$id_var
  items <- as.character(cfg$exposure$wave3_cesd_items)
  assert_required_columns(w3, c(id, items), "Wave-III Feelings Scale")
  w3 <- w3[, c(id, items), drop = FALSE]
  w3 <- coerce_join_key(w3, id, "Wave-III Feelings Scale", require_complete = TRUE)
  assert_unique_key(w3, id, "Wave-III Feelings Scale", require_complete = TRUE)
  key <- coerce_join_key(stats::setNames(data.frame(ids, stringsAsFactors = FALSE), id),
                         id, "exposure-scope analytic sample", require_complete = TRUE)[[id]]
  if (anyDuplicated(key)) stop("Exposure-scope analytic IDs are duplicated.", call. = FALSE)
  ix <- match(key, w3[[id]])
  known <- c(0:3, as.numeric(cfg$exposure$wave3_cesd_missing_codes))
  x <- vapply(items, function(nm) {
    assert_only_known_codes(w3[[nm]], known, nm)
    to_numeric_codes(w3[[nm]])[ix]
  }, numeric(length(key)))
  x <- matrix(x, nrow = length(key), ncol = length(items), dimnames = list(NULL, items))
  x[!is.finite(x) | !x %in% 0:3] <- NA_real_
  rv <- as.character(cfg$exposure$wave3_cesd_reverse_items)
  if (length(rv)) x[, rv] <- 3 - x[, rv, drop = FALSE]
  total <- rowSums(x, na.rm = FALSE)
  list(interviewed = !is.na(ix), total = total,
       positive = as.integer(total >= as.numeric(cfg$exposure$wave3_cesd_cutpoint)))
}

# Restrict the analytic sample for a non-default exposure scope. The Wave-II
# exposure column is returned unchanged; no Wave-III value is kept in the data.
apply_exposure_mode_scope <- function(df, cfg, w3 = NULL) {
  mode <- exposure_scope_mode(cfg)
  if (identical(mode, "wave2_only")) return(list(data = df, audit = NULL))
  if (!mode %in% c("wave3_complete", "durable_control"))
    stop("Unknown exposure_mode.", call. = FALSE)
  id <- cfg$analysis$id_var; av <- cfg$analysis$exposure_var; wv <- cfg$analysis$weight_var
  assert_required_columns(df, c(id, av, wv), "exposure-scope analytic sample")
  if (is.null(w3)) w3 <- read_wave_inhome(3L, cfg)
  sc <- score_wave3_depression(df[[id]], w3, cfg)
  a2 <- normalize_binary_var(df[[av]], "Wave-II exposure")
  d3 <- sc$positive
  complete <- !is.na(d3)
  # is.na() is tested explicitly in BOTH arms: an unknown Wave-III status can
  # never be kept in one arm and dropped from the other.
  keep <- if (identical(mode, "durable_control")) complete & (a2 == 1L | d3 == 0L) else complete
  w <- suppressWarnings(as.numeric(df[[wv]]))
  if (any(!is.finite(w) | w <= 0)) stop("Exposure scope requires valid survey weights.", call. = FALSE)
  cell <- function(a, d) sum(complete & a2 == a & d3 == d)
  out <- df[keep, , drop = FALSE]
  a_out <- a2[keep]
  audit <- data.frame(
    exposure_mode = mode,
    wave3_items = paste(cfg$exposure$wave3_cesd_items, collapse = ";"),
    wave3_cutpoint = as.numeric(cfg$exposure$wave3_cesd_cutpoint),
    n_before = nrow(df), exposed_before = sum(a2 == 1L), comparison_before = sum(a2 == 0L),
    n_wave3_interviewed = sum(sc$interviewed),
    n_wave3_scale_complete = sum(complete),
    n_wave3_scale_incomplete_exposed = sum(!complete & a2 == 1L),
    n_wave3_scale_incomplete_comparison = sum(!complete & a2 == 0L),
    n_w2pos_w3pos = cell(1L, 1L), n_w2pos_w3neg = cell(1L, 0L),
    n_w2neg_w3neg = cell(0L, 0L), n_w2neg_w3pos = cell(0L, 1L),
    weighted_wave3_positive_among_complete =
      if (any(complete)) sum(w[complete] * d3[complete]) / sum(w[complete]) else NA_real_,
    n_retained = nrow(out), exposed_retained = sum(a_out == 1L),
    comparison_retained = sum(a_out == 0L),
    exposure_reassigned = FALSE,
    scope_note = if (identical(mode, "durable_control"))
      "comparison arm conditioned on a post-exposure Wave-III measurement; secondary contrast" else
      "Wave-III scale completers; exposure contrast unchanged (bridge)",
    stringsAsFactors = FALSE)
  # Arithmetic gates: the exposed arm can only lose Wave-III non-completers,
  # and the durable comparison arm must be exactly the negative-negative cell.
  if (audit$exposed_retained != audit$n_w2pos_w3pos + audit$n_w2pos_w3neg ||
      audit$comparison_retained != audit$n_w2neg_w3neg +
        (if (identical(mode, "wave3_complete")) audit$n_w2neg_w3pos else 0L) ||
      audit$exposed_retained > audit$exposed_before ||
      !identical(as.integer(out[[av]]), as.integer(a_out)))
    stop("Exposure-scope restriction failed its cell-count reconciliation.", call. = FALSE)
  if (audit$exposed_retained < 1L || audit$comparison_retained < 1L)
    stop("Exposure-scope restriction left an empty exposure arm.", call. = FALSE)
  if (any(names(out) %in% cfg$exposure$wave3_cesd_items))
    stop("Wave-III exposure items must not be stored in the analytic data.", call. = FALSE)
  list(data = out, audit = audit)
}

run_exposure_mode_self_test <- function(cfg_template) {
  fail <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
  # Independent of the scope requested for the surrounding run.
  cfg_template$exposure$exposure_mode <- "wave2_only"
  cc <- cfg_template
  id <- cc$analysis$id_var; av <- cc$analysis$exposure_var; wv <- cc$analysis$weight_var
  items <- cc$exposure$wave3_cesd_items
  stopifnot(identical(exposure_scope_mode(cc), "wave2_only"))
  validate_exposure_mode_cfg(cc)
  d <- data.frame(id = as.character(1:10), a = c(1L,1L,1L,1L,0L,0L,0L,0L,0L,1L),
                  w = c(2,1,1,1,3,1,1,1,1,1), keepme = 101:110, stringsAsFactors = FALSE)
  names(d)[1:3] <- c(id, av, wv)
  stopifnot(identical(apply_exposure_mode_scope(d, cc, w3 = NULL)$data, d))
  # Wave-III rows: IDs 4 and 9 not interviewed; ID 3 and 8 have one missing item.
  mk <- function(total_per_row) {
    z <- as.data.frame(matrix(0, length(total_per_row), length(items)))
    names(z) <- items
    # reverse-keyed items are stored reversed: stored 3 scores 0
    rv <- cc$exposure$wave3_cesd_reverse_items
    for (r in rv) z[[r]] <- 3
    plain <- setdiff(items, rv)
    for (i in seq_along(total_per_row)) {
      left <- total_per_row[i]; j <- 1L
      while (left > 0) { add <- min(3, left); z[i, plain[j]] <- add; left <- left - add; j <- j + 1L }
    }
    z
  }
  ids3 <- c(1, 2, 3, 5, 6, 7, 8, 10)
  w3 <- cbind(stats::setNames(data.frame(as.character(ids3)), id),
              mk(c(20, 0, 15, 0, 12, 11, 0, 12)))
  w3[w3[[id]] == "3", items[1L]] <- 8      # don't know -> incomplete
  w3[w3[[id]] == "8", items[2L]] <- NA     # native missing -> incomplete
  sc <- score_wave3_depression(d[[id]], w3[nrow(w3):1, , drop = FALSE], cc)
  stopifnot(identical(sc$positive, c(1L, 0L, NA, NA, 0L, 1L, 0L, NA, NA, 1L)),
            identical(sc$interviewed, c(TRUE,TRUE,TRUE,FALSE,TRUE,TRUE,TRUE,TRUE,FALSE,TRUE)))
  # cutpoint boundary: 11 is negative, 12 positive
  stopifnot(sc$total[7L] == 11, sc$total[6L] == 12)
  cc$policy$enable_att_prevalence_translation <- FALSE
  cc$exposure$exposure_mode <- "durable_control"
  validate_exposure_mode_cfg(cc)
  z <- apply_exposure_mode_scope(d, cc, w3)
  # exposed 1,2,10 kept (3,4 incomplete); comparison 5,7 kept; 6 Wave-III-only dropped;
  # 8 incomplete and 9 not interviewed dropped from the comparison arm too.
  stopifnot(identical(z$data[[id]], c("1", "2", "5", "7", "10")),
            identical(z$data[[av]], c(1L, 1L, 0L, 0L, 1L)),
            identical(z$data$keepme, c(101L, 102L, 105L, 107L, 110L)),
            z$audit$n_w2pos_w3pos == 2L, z$audit$n_w2pos_w3neg == 1L,
            z$audit$n_w2neg_w3neg == 2L, z$audit$n_w2neg_w3pos == 1L,
            z$audit$n_wave3_scale_incomplete_exposed == 2L,
            z$audit$n_wave3_scale_incomplete_comparison == 2L,
            z$audit$exposed_retained == 3L, z$audit$comparison_retained == 2L,
            !any(items %in% names(z$data)))
  cc$exposure$exposure_mode <- "wave3_complete"
  b <- apply_exposure_mode_scope(d, cc, w3)
  stopifnot(identical(b$data[[id]], c("1", "2", "5", "6", "7", "10")),
            b$audit$comparison_retained == 3L, b$audit$exposed_retained == 3L)
  # same exposed arm in the bridge and the durable analysis, by construction
  stopifnot(identical(b$data[[id]][b$data[[av]] == 1L], z$data[[id]][z$data[[av]] == 1L]))
  # row order of the Wave-III file cannot matter; unknown codes and duplicates stop
  stopifnot(identical(apply_exposure_mode_scope(d, cc, w3[rev(seq_len(nrow(w3))), , drop = FALSE])$data, b$data))
  bad <- w3; bad[1L, items[3L]] <- 5
  stopifnot(fail(apply_exposure_mode_scope(d, cc, bad)),
            fail(apply_exposure_mode_scope(d, cc, rbind(w3, w3[1L, , drop = FALSE]))))
  # configuration guards
  g <- cc; g$policy$enable_att_prevalence_translation <- TRUE
  stopifnot(fail(validate_exposure_mode_cfg(g)))
  g <- cc; g$exposure$drop_from_candidates <- setdiff(g$exposure$drop_from_candidates, items[1L])
  stopifnot(fail(validate_exposure_mode_cfg(g)))
  g <- cc; g$exposure$exposure_mode <- "wave3_only"
  stopifnot(fail(validate_exposure_mode_cfg(g)))
  # Wave-III items can never be candidate confounders, even if a column survives
  leak <- d; leak[[items[1L]]] <- 0
  leak_reg <- unique(c("keepme", get_mandatory_W(cc)))
  for (m in setdiff(leak_reg, names(leak))) leak[[m]] <- seq_len(nrow(leak))
  attr(leak, "variable_source_registry") <- validate_variable_source_registry(data.frame(
    source = "synthetic_wave1", raw_variable = leak_reg,
    canonical_variable = canonical_join_variable_name(leak_reg),
    derived_from = NA_character_, stringsAsFactors = FALSE))
  leak_candidates <- get_candidate_vars(leak, cc)
  stopifnot("keepme" %in% leak_candidates, !any(items %in% leak_candidates))
  # switching scope must invalidate the cached analytic dataset
  f0 <- make_main_dataset_cache_fingerprint(cfg_template)
  for (m in c("wave3_complete", "durable_control")) {
    h <- cfg_template; h$exposure$exposure_mode <- m
    stopifnot(!identical(f0, make_main_dataset_cache_fingerprint(h)))
  }
  h <- cfg_template; h$exposure$wave3_cesd_cutpoint <- 13
  stopifnot(!identical(f0, make_main_dataset_cache_fingerprint(h)))
  message("v8.44 exposure-scope (Wave-III bridge / durable comparison) tests passed.")
  invisible(TRUE)
}

configured_target_population <- function(cfg) {
  # the analysis weight (GSWGT2) defines the Wave II population.
  txt <- sprintf(paste0("Add Health Wave II population (%s): Wave I respondents re-interviewed at ",
                        "Wave II with a complete Wave II Feelings Scale"),
                 as.character(cfg$analysis$weight_var %||% "GSWGT2"))
  if (isTRUE(cfg$analysis$restrict_wave1_depressed))
    txt <- paste0(txt, "; complete Wave-I CES-D >= ", cfg$analysis$wave1_depression_cutpoint %||% 19)
  if (identical(cfg$analysis$dsp4_mode, "exclude_sensitivity"))
    txt <- paste0(txt, "; excludes verified post-exposure noncivilian/nonresident statuses (selected-population sensitivity)")
  if (identical(exposure_scope_mode(cfg), "wave3_complete"))
    txt <- paste0(txt, "; restricted to complete Wave-III 9-item Feelings Scale (bridge; exposure contrast unchanged)")
  if (identical(exposure_scope_mode(cfg), "durable_control"))
    txt <- paste0(txt, "; complete Wave-III 9-item Feelings Scale; comparison arm restricted to ",
                  "Wave-II-negative AND Wave-III-negative (post-exposure-selected comparison group; secondary contrast)")
  txt
}

# Learn a survey-weighted map entirely inside an OUTER training fold. The
# incoming scores are the Super Learner mixture of its INNER held-out base
# predictions; its mixture weights are learned within the outer training data.
# This is ordinary probability calibration, not the IC-IPW inverse-weight loss.
fit_probability_calibrator <- function(p, y, w, method = c("platt", "isotonic", "identity")) {
  method <- match.arg(method)
  p <- as.numeric(p); y <- as.numeric(y); w <- as.numeric(w)
  if (!length(p) || length(y) != length(p) || length(w) != length(p) ||
      any(!is.finite(p) | p < 0 | p > 1) || any(!y %in% 0:1) ||
      any(!is.finite(w) | w <= 0))
    stop("Invalid calibration training scores, labels, or survey weights.", call. = FALSE)
  # Identity leaves the Super Learner probability unchanged (no calibration).
  if (method == "identity") return(list(method = "identity", n = length(p)))
  w <- w / mean(w)
  if (length(unique(y)) == 1L || length(unique(p)) == 1L)
    return(list(method = "constant", requested_method = method,
                probability = sum(w * y) / sum(w), n = length(p)))
  if (method == "platt") {
    z <- stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
    fit <- stats::glm.fit(cbind(1, z), y, weights = w,
                          family = stats::quasibinomial(),
                          control = stats::glm.control(maxit = 100L))
    if (!isTRUE(fit$converged) || any(!is.finite(fit$coefficients)))
      stop("Platt calibration failed to converge; no silent fallback is allowed.", call. = FALSE)
    return(list(method = method, coefficients = unname(fit$coefficients), n = length(p)))
  }
  # Weighted PAVA with equal-score aggregation. This is permutation invariant
  # for ties and does not rely on stats::isoreg's unweighted/sorted internals.
  xs <- sort(unique(p)); k <- match(p, xs)
  sw <- as.numeric(rowsum(w, k, reorder = TRUE))
  sy <- as.numeric(rowsum(w * y, k, reorder = TRUE))
  n <- length(xs); bw <- by <- numeric(n); lo <- hi <- integer(n); top <- 0L
  for (j in seq_len(n)) {
    top <- top + 1L; bw[top] <- sw[j]; by[top] <- sy[j]; lo[top] <- hi[top] <- j
    while (top > 1L && by[top - 1L] / bw[top - 1L] > by[top] / bw[top]) {
      bw[top - 1L] <- bw[top - 1L] + bw[top]
      by[top - 1L] <- by[top - 1L] + by[top]
      hi[top - 1L] <- hi[top]; top <- top - 1L
    }
  }
  fitted <- numeric(n)
  for (j in seq_len(top)) fitted[lo[j]:hi[j]] <- by[j] / bw[j]
  list(method = method, x = xs, fitted = fitted, n_blocks = top, n = length(p))
}

predict_probability_calibrator <- function(object, p) {
  p <- as.numeric(p)
  if (any(!is.finite(p) | p < 0 | p > 1))
    stop("Invalid calibration prediction scores.", call. = FALSE)
  if (object$method == "identity") return(p)
  if (object$method == "constant") return(rep(object$probability, length(p)))
  if (object$method == "platt") {
    z <- stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
    return(stats::plogis(object$coefficients[1L] + object$coefficients[2L] * z))
  }
  # Linear interpolation between distinct training scores; constant extension
  # beyond the training range. Bounds used in targeting are applied afterward.
  as.numeric(stats::approx(object$x, object$fitted, xout = p,
                           method = "linear", rule = 2, ties = "ordered")$y)
}

# Survey-weighted log-loss of each candidate calibration map, cross-validated
# over the SAME inner whole-PSU folds that produced the training scores. Maps
# are fitted on the other inner folds and scored on the held-out inner fold;
# probabilities are scored after the bounds that the estimator itself applies.
# Inputs are training-fold exposure/response labels only: no outcome, no
# outer-validation label and no effect estimate can influence the choice.
select_probability_calibrator <- function(score, y, w, valid_rows, bounds,
                                          methods = c("identity", "platt")) {
  n <- length(score)
  if (!is.list(valid_rows) || length(valid_rows) < 2L)
    stop("Calibrator selection requires the inner validation partition.", call. = FALSE)
  all_rows <- unlist(valid_rows, use.names = FALSE)
  if (length(all_rows) != n || any(!is.finite(all_rows)) ||
      any(tabulate(as.integer(all_rows), nbins = n) != 1L))
    stop("Calibrator selection folds do not partition the training rows.", call. = FALSE)
  if (length(bounds) != 2L || any(!is.finite(bounds)) || bounds[1L] <= 0 ||
      bounds[2L] > 1 || bounds[1L] >= bounds[2L])
    stop("Calibrator selection requires valid probability bounds.", call. = FALSE)
  w <- as.numeric(w) / mean(w)
  loss <- stats::setNames(rep(NA_real_, length(methods)), methods)
  for (m in methods) {
    p_cv <- rep(NA_real_, n)
    for (ii in valid_rows) {
      learn <- setdiff(seq_len(n), ii)
      map <- fit_probability_calibrator(score[learn], y[learn], w[learn], m)
      p_cv[ii] <- predict_probability_calibrator(map, score[ii])
    }
    if (any(!is.finite(p_cv))) stop("Calibrator selection produced invalid probabilities.", call. = FALSE)
    # The exact one is treated like the estimator treats it; the scoring floor
    # only prevents log(0) when a configured upper bound equals one.
    p_cv <- pmin(pmax(p_cv, max(bounds[1L], 1e-12)), min(bounds[2L], 1 - 1e-12))
    loss[m] <- -sum(w * (y * log(p_cv) + (1 - y) * log(1 - p_cv))) / sum(w)
  }
  if (any(!is.finite(loss))) stop("Calibrator selection produced a nonfinite loss.", call. = FALSE)
  # Ties resolve to the first-listed, least-flexible map.
  list(method = methods[which.min(loss)], loss = loss)
}

calibrate_outer_predictions <- function(fit, y_train, w_train, p_valid, method, fold, target,
                                        bounds = c(1e-6, 1 - 1e-6),
                                        candidates = c("identity", "platt")) {
  Z <- as.matrix(fit$Z); beta <- as.numeric(fit$coef)
  if (nrow(Z) != length(y_train) || ncol(Z) != length(beta) ||
      any(!is.finite(beta)) || any(beta < -1e-10) || abs(sum(beta) - 1) > 1e-6 ||
      any(!is.finite(Z)))
    stop("Calibration requires complete inner held-out predictions and convex SL coefficients.", call. = FALSE)
  pred_rule <- if (is.list(fit$method)) fit$method$computePred else NULL
  raw <- if (is.function(pred_rule)) pred_rule(Z, beta, control = fit$control) else Z %*% beta
  train_score <- pmin(pmax(as.numeric(raw), 0), 1)
  requested_method <- method
  cv_loss <- c(identity = NA_real_, platt = NA_real_, isotonic = NA_real_)
  if (identical(method, "select")) {
    sel <- select_probability_calibrator(train_score, y_train, w_train, fit$validRows, bounds,
                                         methods = candidates)
    method <- sel$method; cv_loss[names(sel$loss)] <- sel$loss
  }
  object <- fit_probability_calibrator(train_score, y_train, w_train, method)
  object$requested_method <- requested_method
  object$cv_logloss <- cv_loss
  pred <- predict_probability_calibrator(object, p_valid)
  list(prediction = pred, object = object, audit = data.frame(
    fold = fold, target = target, requested_method = requested_method, fitted_method = object$method,
    cv_logloss_identity = unname(cv_loss["identity"]),
    cv_logloss_platt = unname(cv_loss["platt"]),
    cv_logloss_isotonic = unname(cv_loss["isotonic"]),
    selection_candidates = if (identical(requested_method, "select"))
      paste(candidates, collapse = ";") else NA_character_,
    selection_bound_lower = bounds[1L], selection_bound_upper = bounds[2L],
    n_train = length(y_train), n_predictions = length(p_valid),
    train_weight_sum = sum(w_train), n_distinct_training_scores = length(unique(train_score)),
    platt_intercept = if (object$method == "platt") object$coefficients[1L] else NA_real_,
    platt_slope = if (object$method == "platt") object$coefficients[2L] else NA_real_,
    n_isotonic_blocks = object$n_blocks %||% NA_integer_,
    valid_pre_min = min(p_valid), valid_pre_max = max(p_valid),
    valid_post_min = min(pred), valid_post_max = max(pred),
    max_abs_change = max(abs(pred - p_valid)),
    calibration_labels = "outer_training_only", stringsAsFactors = FALSE))
}

# The status file is an adjudicated input, NOT a mapping from missing interviews
# to zeros. Required columns: AID (or configured ID), wave, family, status_zero
# (0/1), reference_verified (0/1), reason, reference_period, evidence_source.
# Unresolved rows: status_zero=0, reference_verified=0, reason="unresolved".
# Unknown nonzero contributions are missing; observed zeros remain zeros. Counts are audited.
# One row per eligible analytic respondent for the chosen wave/family is required.
# A zero flag means verified exclusion from the explicitly defined current US
# civilian noninstitutional resident labor-supply composite. It must cover
# interviewees and noninterviewees consistently. Deaths cannot be flagged here.
# Recorded Wave-IV status defines zeros for the current contribution outcome.
# Codebook: secta (PRISON4), sect10 (C_ACTIDUTY), final DSP4 dispositions.
# Interview status takes precedence over final disposition for retained interviews.
# Unknown/conflicting status is never converted into a structural zero.
build_documented_military_prison_status <- function(m, cfg, w, dsp) {
  stopifnot(cfg$outcome$family %in% c("HoursWorked", "LaborForceParticipation"))
  id <- cfg$analysis$id_var
  need <- c(id, "PRISON4", "H4MI1", "H4MI3", "H4MI6A", "H4MI6B", "H4MI6C", "H4MI7")
  assert_required_columns(w, need, "Wave-IV interview status")
  assert_required_columns(dsp, c(id, "DSP4"), "Wave-IV disposition status")
  m <- coerce_join_key(m, id, "status analytic sample", require_complete=TRUE)
  w <- coerce_join_key(w, id, "status interviews", require_complete=TRUE)
  dsp <- coerce_join_key(dsp, id, "status dispositions", require_complete=TRUE)
  assert_unique_key(m, id, "status analytic sample", require_complete=TRUE)
  assert_unique_key(w, id, "status interviews", require_complete=TRUE)
  assert_unique_key(dsp, id, "status dispositions", require_complete=TRUE)
  w <- w[match(m[[id]], w[[id]]), need, drop=FALSE]
  p <- to_numeric_codes(dsp$DSP4[match(m[[id]], dsp[[id]])])
  interviewed <- !is.na(w[[id]])
  for (nm in setdiff(need, id)) w[[nm]] <- to_numeric_codes(w[[nm]])
  active <- with(w, H4MI3 %in% 1 & (H4MI7 %in% 1 |
    (H4MI7 %in% c(7, NA) & H4MI6A %in% 1 &
     H4MI6B %in% 0 & H4MI6C %in% 0)))
  inactive <- with(w, H4MI1 %in% 0 | H4MI3 %in% 0 |
    (H4MI3 %in% 1 & (H4MI7 %in% c(2, 3) |
     (H4MI7 %in% c(7, NA) & H4MI6A %in% 0 &
      ((H4MI6B %in% 1 & H4MI6C %in% 0) |
       (H4MI6B %in% 0 & H4MI6C %in% 1))))))
  conflict <- with(w, (H4MI1 %in% 0 & (H4MI3 %in% 1 | H4MI7 %in% 1:3)) |
    (H4MI3 %in% c(0, 7) & H4MI7 %in% 1:3) |
    (H4MI7 %in% 1 & H4MI6A %in% 0) |
    (H4MI7 %in% 2 & H4MI6B %in% 0) |
    (H4MI7 %in% 3 & H4MI6C %in% 0)) | (active & inactive)
  active[conflict] <- FALSE
  inactive[conflict] <- FALSE
  # a respondent who reports currently serving (H4MI3 = 1) with active duty
  # as the current component (H4MI7 = 1) is active duty even when another military item
  # contradicts it (for example H4MI1 = 0 or H4MI6A = 0); without this rule such a person
  # was "unresolved" and kept any reported civilian hours. The count is audited.
  direct_override <- rep(FALSE, nrow(w))
  if (isTRUE(cfg$analysis$military_direct_report_overrides_conflict %||% TRUE)) {
    direct <- with(w, H4MI3 %in% 1 & H4MI7 %in% 1)
    direct_override <- direct & conflict
    active[direct] <- TRUE
    inactive[direct] <- FALSE
  }
  # non-interviewed active-duty disposition codes are configurable
  # (default 486, on active duty and stationed out of the country).
  dsp4_mil_codes <- as.integer(cfg$analysis$dsp4_active_duty_codes %||% 486L)
  reason <- ifelse(interviewed & inactive & w$PRISON4 %in% 0,
                   "eligible", "unresolved")
  reason[active | (!interviewed & p %in% dsp4_mil_codes)] <- "active_duty_military"
  active_items_incarcerated <- interviewed & active & w$PRISON4 %in% 1
  reason[w$PRISON4 %in% 1 | (!interviewed & p %in% c(477, 613))] <- "incarcerated"
  reason[!interviewed & p %in% 478] <- "institutionalized"
  reason[!interviewed & p %in% 482] <- "nonresident"
  inc_codes <- as.integer(cfg$analysis$dsp4_incapacity_zero_codes %||% integer(0))
  if (length(inc_codes)) reason[!interviewed & p %in% inc_codes] <- "incapacitated"
  if (mortality_enabled_for_wave(cfg, 4L)) {
    mort <- resolve_mortality_spec(cfg, 4L)
    assert_required_columns(m, mort$death_before_outcome_var, "status mortality priority")
    dead <- m[[mort$death_before_outcome_var]]
    stopifnot(length(dead)==nrow(m), all(dead %in% 0:1))
    reason[dead==1L] <- "mortality_handled_separately"
  }
  out <- data.frame(id=m[[id]], wave=4L, family=cfg$outcome$family,
    status_zero=as.integer(reason %in% c("incarcerated","active_duty_military",
      "institutionalized","nonresident","incapacitated")),
    reference_verified=as.integer(reason!="unresolved"), reason=reason,
    reference_period=ifelse(interviewed, "Wave_IV_interview", "Wave_IV_final_field_disposition"),
    evidence_source=ifelse(interviewed, "PRISON4_and_H4MI1_3_6ABC_7", "DSP4"),
    military_response_conflict=conflict,
    military_direct_override=direct_override & reason == "active_duty_military",
    active_duty_items_incarcerated=active_items_incarcerated,
    stringsAsFactors=FALSE)
  names(out)[1L] <- id
  out
}

apply_verified_labor_status <- function(df, cfg, status = NULL) {
  mode <- resolve_status_mode(cfg)
  df$.status_excluded <- FALSE
  df$.labor_status_zero <- FALSE
  df$.labor_status_verified <- FALSE
  df$.labor_status_reason <- "unresolved"
  df$.labor_status_assigned <- FALSE   
  if (mode == "audit_only") return(list(data = df, audit = NULL))
  if (!identical(as.integer(cfg$outcome$current_wave), 4L) ||
      !cfg$outcome$family %in% c("HoursWorked", "LaborForceParticipation"))
    stop("Verified status recoding is restricted to Wave-IV hours/LFP.", call. = FALSE)
  id <- cfg$analysis$id_var; yv <- cfg$analysis$outcome_var
  if (is.null(status) && isTRUE(cfg$analysis$auto_military_prison_status))
    status <- build_documented_military_prison_status(df, cfg,
      read_xpt_df(cfg$paths$wave4_inhome), read_xpt_df(cfg$paths$wave4_disposition))
  if (is.null(status)) status <- utils::read.csv(cfg$paths$verified_labor_status,
                                                 colClasses = "character", check.names = FALSE, stringsAsFactors = FALSE)
  assert_required_columns(status, c(id, "wave", "family", "status_zero",
                                    "reference_verified", "reason", "reference_period", "evidence_source"), "verified status input")
  status <- status[which(as.character(status$wave) == "4" & status$family == cfg$outcome$family), , drop = FALSE]
  status <- coerce_join_key(status, id, "verified status input", require_complete = TRUE)
  assert_unique_key(status, id, "verified status input", require_complete = TRUE)
  idx <- match(as.character(df[[id]]), as.character(status[[id]]))
  if (anyNA(idx)) stop("Verified status input must cover every analytic respondent, including interviewees.", call. = FALSE)
  s <- status[idx, , drop = FALSE]
  flag <- suppressWarnings(as.integer(as.character(s$status_zero)))
  verified <- as.character(s$reference_verified)
  if (anyNA(flag) || any(!as.character(s$status_zero) %in% c("0", "1")) ||
      anyNA(verified) || any(!verified %in% c("0", "1")))
    stop("status_zero and reference_verified must both be 0/1.", call. = FALSE)
  for (nm in c("reason", "reference_period", "evidence_source"))
    if (anyNA(s[[nm]]) || any(!nzchar(trimws(as.character(s[[nm]])))))
      stop("Status input has missing adjudication field: ", nm, call. = FALSE)
  if (any(flag == 1L & verified != "1") ||
      any(verified == "0" & (flag != 0L | s$reason != "unresolved")) ||
      any(s$reason == "unresolved" & verified != "0"))
    stop("Unresolved status must be explicitly unverified and cannot create a zero or exclusion.",
         call. = FALSE)
  allowed <- c("incarcerated", "institutionalized", "active_duty_military", "nonresident",
               "incapacitated")   # final run: scenario F12
  if (any(flag == 1L & !s$reason %in% allowed))
    stop("Nonzero status flags require a supported nondeath status reason.", call. = FALSE)
  mort <- if (mortality_enabled_for_wave(cfg, 4L)) resolve_mortality_spec(cfg, 4L) else NULL
  if (!is.null(mort) && mort$death_before_outcome_var %in% names(df) &&
      any(flag == 1L & df[[mort$death_before_outcome_var]] == 1L, na.rm = TRUE))
    stop("Death classifications cannot be overridden by the civilian-status input.", call. = FALSE)
  # active-duty military get assigned weekly hours instead of a zero
  # (hours outcome, composite mode only). Their zero flag is cleared here, so downstream
  # they are eligible respondents (S = 1) whose outcome is observed.
  mil_hours <- suppressWarnings(as.numeric(cfg$analysis$military_weekly_hours %||% NA_real_))
  mil_scope <- as.character(cfg$analysis$military_hours_scope %||% "all_active_duty")
  if (length(mil_hours) != 1L || (is.finite(mil_hours) && mil_hours <= 0))
    stop("analysis$military_weekly_hours must be one positive number, or NA for a structural zero.", call. = FALSE)
  if (length(mil_scope) != 1L || !mil_scope %in% c("all_active_duty", "interviewed_only"))
    stop("analysis$military_hours_scope must be \"all_active_duty\" or \"interviewed_only\".", call. = FALSE)
  unres_policy <- as.character(cfg$analysis$unresolved_status_outcome %||% "keep_reported")
  if (length(unres_policy) != 1L || !unres_policy %in% c("keep_reported", "mask_all"))
    stop("analysis$unresolved_status_outcome must be \"keep_reported\" or \"mask_all\".", call. = FALSE)
  mil_assigned <- rep(FALSE, nrow(df))
  # the value the military get. Hours: the assigned weekly hours.
  # Participation: 1 (in the labor force). NA means they stay a structural zero.
  mil_value <- NA_real_
  if (mode == "composite") {
    if (identical(cfg$outcome$family, "HoursWorked")) mil_value <- mil_hours
    if (identical(cfg$outcome$family, "LaborForceParticipation") &&
        isTRUE(cfg$analysis$military_in_labor_force %||% TRUE)) mil_value <- 1
  }
  if (is.finite(mil_value)) {
    # only people who would otherwise be zeros are converted; a status
    # counts as interview-based when its reference period says so, whatever its exact spelling.
    from_interview <- grepl("interview", as.character(s$reference_period), ignore.case = TRUE)
    mil_assigned <- flag == 1L & s$reason == "active_duty_military" &
      (identical(mil_scope, "all_active_duty") | from_interview)
    flag[mil_assigned] <- 0L
  }
  df$.labor_status_assigned <- mil_assigned
  df$.labor_status_zero <- flag == 1L
  df$.labor_status_verified <- verified == "1"
  df$.labor_status_reason <- as.character(s$reason)
  before <- df[[yv]]
  if (mode == "composite") {
    if (identical(unres_policy, "mask_all"))
      df[[yv]][verified == "0" & is.finite(before)] <- NA_real_
    df[[yv]][flag == 1L] <- 0
    if (any(mil_assigned)) {   
      df[[yv]][mil_assigned] <- mil_value
      if (".hours_uncapped" %in% names(df)) df$.hours_uncapped[mil_assigned] <- mil_value
    }
  }
  # check that EVERY respondent whose status reason is active duty (deaths
  # carry their own reason) received the assigned value when assignment is in force, however
  # the status was reached (interview items, the conflict override, or the disposition code).
  n_military_check_failed <- 0L
  if (mode == "composite" && is.finite(mil_value)) {
    should_assign <- s$reason == "active_duty_military" &
      (identical(mil_scope, "all_active_duty") |
         grepl("interview", as.character(s$reference_period), ignore.case = TRUE))
    got <- df[[yv]]
    n_military_check_failed <- sum(should_assign &
      !(is.finite(got) & abs(got - mil_value) <= 1e-9) | (should_assign & flag == 1L))
    if (n_military_check_failed > 0L)
      cohort_validation_issue(cfg, sprintf(paste0(
        "Military assignment check failed: %d respondent(s) with status active_duty_military ",
        "do not carry the assigned value %s."), n_military_check_failed, format(mil_value)))
  }
  if (mode == "exclude_sensitivity") df$.status_excluded <- flag == 1L
  audit <- data.frame(mode = mode, family = cfg$outcome$family,
                      n_reviewed = nrow(df), n_verified = sum(verified == "1"),
    n_unresolved = sum(verified == "0"), n_flagged = sum(flag),
    unresolved_status_outcome = unres_policy,   
    n_unresolved_reported_nonzero = sum(verified == "0" & is.finite(before) & before != 0),
    n_unresolved_reported_zero = sum(verified == "0" & is.finite(before) & before == 0),
    n_unresolved_nonzero_masked = if (mode == "composite" && unres_policy == "mask_all")
      sum(verified == "0" & is.finite(before) & before != 0) else 0L,
    n_unresolved_zero_masked = if (mode == "composite" && unres_policy == "mask_all")
      sum(verified == "0" & is.finite(before) & before == 0) else 0L,
    n_missing_flagged = sum(flag == 1L & !is.finite(before)),
    n_military_assigned = sum(mil_assigned),
    military_assigned_value = if (any(mil_assigned)) mil_value else NA_real_,
    military_assigned_scope = if (any(mil_assigned)) mil_scope else NA_character_,
    n_military_assigned_outcome_was_missing = sum(mil_assigned & !is.finite(before)),
    n_military_assigned_reported_outcome_replaced = sum(mil_assigned & is.finite(before)),
    n_military_check_failed = n_military_check_failed,
    n_military_direct_override = if ("military_direct_override" %in% names(s))
      sum(as.logical(s$military_direct_override) %in% TRUE) else NA_integer_,
    n_active_duty_items_but_incarcerated = if ("active_duty_items_incarcerated" %in% names(s))
      sum(as.logical(s$active_duty_items_incarcerated) %in% TRUE) else NA_integer_,
    n_incapacitated = sum(s$reason == "incapacitated"),
                      n_observed_nonzero_flagged = sum(flag == 1L & is.finite(before) & before != 0),
                      estimand_status = if (mode == "composite") (if (any(mil_assigned)) "documented_status_known_contribution_composite" else "documented_status_zero_composite") else "post_exposure_selected_population",
                      stringsAsFactors = FALSE)
  # Data-integrity gate (same class as expected_final_n / expected_treated_n).
  # Composite recoding masks observed nonzero outcomes whose status is
  # unresolved, which item nonresponse on PRISON4/H4MI* can trigger. A small
  # masked fraction is genuine ambiguity; a large one means a merge or coding
  # failure. The floor exempts small fixtures, where a handful of rows is a
  # large fraction by construction. Fires in data build, before any fitting.
  if (mode == "composite") {
    n_nonzero <- sum(is.finite(before) & before != 0)
    audit$n_observed_nonzero_before <- n_nonzero
    audit$status_masked_fraction <-
      if (n_nonzero > 0L) audit$n_unresolved_reported_nonzero / n_nonzero else 0
    gate_min <- cfg$analysis$status_mask_gate_min_nonzero %||% 500L
    gate_max <- cfg$analysis$max_status_masked_fraction %||% 0.10
    # Final run: routed through cohort_validation_issue(), so it stops only when
    # analysis$cohort_validation_action = "error" and otherwise warns and is logged.
    if (n_nonzero >= gate_min && audit$status_masked_fraction > gate_max)
      cohort_validation_issue(cfg, sprintf(paste0("%d of %d observed nonzero outcomes have unresolved status ",
        "(%.1f%%; limit %.0f%%). This indicates a data or merge failure in ",
        "PRISON4/H4MI*, not genuine status ambiguity. Inspect ",
        "verified_labor_status_audit.csv before proceeding."),
        audit$n_unresolved_reported_nonzero, n_nonzero,
        100 * audit$status_masked_fraction, 100 * gate_max))
  }
  details <- s
  details$outcome_before <- before
  details$outcome_after <- df[[yv]]
  # the status records carry the flag as applied, so military with
  # assigned hours are not counted as status zeros by the diagnostics.
  details$status_zero <- as.integer(flag)
  details$assigned_outcome <- mil_assigned
  if (!"military_response_conflict" %in% names(details))
    details$military_response_conflict <- NA
  list(data = df, audit = audit, details = details)
}

build_disposition_audit <- function(df, cfg, dsp = NULL) {
  if (!isTRUE(cfg$analysis$enable_dsp4_audit) ||
      !identical(as.integer(cfg$outcome$current_wave), 4L)) return(NULL)
  path <- cfg$paths$wave4_disposition
  if (is.null(dsp)) {
    if (is.null(path) || length(path) != 1L || is.na(path) || !file.exists(path))
      return(data.frame(status = "disposition_source_unavailable", dsp4 = NA_integer_,
                        n = nrow(df), family = cfg$outcome$family, stringsAsFactors = FALSE))
    dsp <- read_xpt_df(path)
  }
  id <- cfg$analysis$id_var
  assert_required_columns(dsp, c(id, "DSP4"), "Wave-IV dispositions")
  dsp <- coerce_join_key(dsp, id, "Wave-IV dispositions", require_complete = TRUE)
  assert_unique_key(dsp, id, "Wave-IV dispositions", require_complete = TRUE)
  matched <- match(as.character(df[[id]]), as.character(dsp[[id]]))
  d <- to_numeric_codes(dsp$DSP4[matched])
  y <- df[[cfg$analysis$outcome_var]]
  mort <- if (mortality_enabled_for_wave(cfg, 4L)) resolve_mortality_spec(cfg, 4L) else NULL
  death <- if (!is.null(mort) && mort$death_before_outcome_var %in% names(df))
    df[[mort$death_before_outcome_var]] else rep(NA_integer_, nrow(df))
  group <- ifelse(is.na(d), "missing_or_unmatched", as.character(d))
  do.call(rbind, lapply(unique(group), function(code) {
    ii <- which(group == code)
    data.frame(status = paste0("disposition_audit_", resolve_status_mode(cfg)), dsp4 = code,
               n = length(ii), n_unmatched_id = sum(is.na(matched[ii])),
               n_outcome_observed = sum(is.finite(y[ii])),
               n_outcome_missing = sum(!is.finite(y[ii])),
               n_observed_nonzero = sum(is.finite(y[ii]) & y[ii] != 0),
               n_dated_preoutcome_death = sum(death[ii] == 1L, na.rm = TRUE),
               n_dated_nonpreoutcome = sum(death[ii] == 0L, na.rm = TRUE),
               n_mortality_unresolved = sum(is.na(death[ii]) | (code == "459" & death[ii] %in% 0L)),
      n_disposition_death_without_dated_confirmation =
        if (code == "459") sum(is.na(death[ii]) | death[ii] %in% 0L) else 0L,
               possible_non_death_status = code %in% as.character(cfg$analysis$dsp4_structural_zero_codes),
               family = cfg$outcome$family, analytic_scope = configured_target_population(cfg),
               note = if (code == "459") "Unconfirmed field-coded deaths remain unresolved; dated status 0 is not proof of survival. No automatic outcome recoding." else "",
               stringsAsFactors = FALSE)
  }))
}

build_wave1_variable_source_registry <- function(source_tables, cfg) {
  rows <- lapply(names(source_tables), function(src) {
    data.frame(
      source = src,
      raw_variable = names(source_tables[[src]]),
      canonical_variable = canonical_join_variable_name(names(source_tables[[src]])),
      derived_from = NA_character_,
      stringsAsFactors = FALSE)
  })
  out <- if (length(rows)) do.call(rbind, rows) else empty_variable_source_registry()
  rownames(out) <- NULL
  validate_variable_source_registry(out)
}

append_derived_variable_registry <- function(registry, derived_variable,
                                             derived_from, source) {
  registry <- validate_variable_source_registry(registry)
  source <- as.character(source)
  derived_variable <- as.character(derived_variable)
  derived_from <- as.character(derived_from)
  if (length(source) != 1L || is.na(source) || !nzchar(trimws(source)) ||
      length(derived_variable) != 1L || is.na(derived_variable) ||
      !nzchar(trimws(derived_variable)) || !length(derived_from) ||
      anyNA(derived_from) || any(!nzchar(trimws(derived_from))))
    stop("Derived-variable registry entries require one nonblank source/variable and valid parent(s).",
         call. = FALSE)
  
  src_rows <- registry[toupper(registry$source) == toupper(source), , drop = FALSE]
  if (!nrow(src_rows))
    stop("Cannot register derived variable '", derived_variable,
         "': source '", source, "' is absent from the descriptive registry.",
         call. = FALSE)
  if (!all(canonical_role_key(derived_from) %in% canonical_role_key(src_rows$raw_variable)))
    stop("Cannot register derived variable '", derived_variable,
         "': parent '", derived_from, "' is absent from source '", source,
         "' in the registry.", call. = FALSE)
  
  row <- data.frame(
    source = source,
    raw_variable = derived_variable,
    canonical_variable = canonical_join_variable_name(derived_variable),
    derived_from = paste(unique(derived_from), collapse = ";"),
    stringsAsFactors = FALSE)
  validate_variable_source_registry(rbind(registry, row))
}

collapse_registry_by_canonical <- function(registry) {
  registry <- validate_variable_source_registry(registry)
  if (!nrow(registry)) {
    return(data.frame(
      canonical_key = character(0), canonical_variable = character(0),
      source = character(0), derived_from = character(0),
      stringsAsFactors = FALSE))
  }
  split_rows <- split(registry, canonical_role_key(registry$canonical_variable))
  out <- lapply(split_rows, function(d) {
    derived <- unique(na.omit(as.character(d$derived_from)))
    data.frame(
      canonical_key = canonical_role_key(d$canonical_variable[1L]),
      canonical_variable = canonical_join_variable_name(d$canonical_variable[1L]),
      source = paste(sort(unique(as.character(d$source))), collapse = ";"),
      derived_from = paste(sort(derived), collapse = ";"),
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

restore_custom_data_frame_attributes <- function(df, saved_attributes) {
  core <- c("names", "row.names", "class")
  for (nm in setdiff(names(saved_attributes), core))
    attr(df, nm) <- saved_attributes[[nm]]
  df
}

canonicalize_mandatory_W_columns <- function(df, cfg) {
  if (!is.data.frame(df)) stop("Mandatory-W canonicalization requires a data frame.", call. = FALSE)
  saved_attributes <- attributes(df)
  audit_rows <- list()
  for (target in get_mandatory_W(cfg)) {
    key <- canonical_role_key(target)
    hits <- names(df)[canonical_role_key(names(df)) == key]
    if (!length(hits)) next
    exact <- hits[toupper(hits) == toupper(target)]
    preferred <- if (length(exact)) exact[1L] else hits[1L]
    if (length(hits) == 1L && identical(preferred, target)) next
    
    normalized <- lapply(hits, function(nm) normalize_design_field_values(df[[nm]]))
    names(normalized) <- hits
    canonical_chr <- rep(NA_character_, nrow(df))
    conflicts <- rep(FALSE, nrow(df))
    for (nm in c(preferred, setdiff(hits, preferred))) {
      z <- normalized[[nm]]
      z_chr <- trimws(as.character(z))
      z_chr[is.na(z)] <- NA_character_
      present <- !is.na(z_chr) & nzchar(z_chr)
      overlap <- present & !is.na(canonical_chr)
      conflicts <- conflicts | (overlap & canonical_chr != z_chr)
      canonical_chr[present & is.na(canonical_chr)] <- z_chr[present & is.na(canonical_chr)]
    }
    if (any(conflicts)) {
      ii <- head(which(conflicts), 5L)
      stop(sprintf(
        "Mandatory W '%s' has conflicting aliases in columns %s (example rows %s).",
        target, paste(hits, collapse = ", "), paste(ii, collapse = ", ")),
        call. = FALSE)
    }
    parsed <- suppressWarnings(as.numeric(canonical_chr))
    nonmissing <- !is.na(canonical_chr)
    canonical <- if (any(nonmissing) && all(is.finite(parsed[nonmissing]))) {
      if (all(abs(parsed[nonmissing] - round(parsed[nonmissing])) <= 1e-8))
        as.integer(round(parsed)) else parsed
    } else canonical_chr
    df <- df[, !names(df) %in% hits, drop = FALSE]
    df[[target]] <- canonical
    audit_rows[[length(audit_rows) + 1L]] <- data.frame(
      mandatory_variable = target,
      source_columns = paste(hits, collapse = ";"),
      n_sources = length(hits),
      n_conflicts = 0L,
      n_missing = sum(is.na(canonical) | trimws(as.character(canonical)) == ""),
      stringsAsFactors = FALSE)
  }
  df <- restore_custom_data_frame_attributes(df, saved_attributes)
  prior <- attr(df, "mandatory_W_canonicalization_audit")
  new <- if (length(audit_rows)) do.call(rbind, audit_rows) else data.frame()
  if (is.data.frame(prior) && nrow(prior)) new <- rbind(prior, new)
  if (nrow(new)) {
    new <- new[!duplicated(new[, c("mandatory_variable", "source_columns"), drop = FALSE]), , drop = FALSE]
    rownames(new) <- NULL
  }
  attr(df, "mandatory_W_canonicalization_audit") <- new
  df
}

get_mortality_role_vars <- function(cfg) {
  mort <- cfg$mortality_sensitivity %||% list()
  specs <- mort$wave_specs %||% list()
  wave_vars <- unlist(lapply(specs, function(z) c(
    z$interview_year_var %||% character(0),
    z$interview_month_var %||% character(0),
    z$derived_death_year_var %||% character(0),
    z$derived_death_month_var %||% character(0),
    z$death_in_window_var %||% character(0),
    z$death_before_outcome_var %||% character(0),
    z$timing_status_var %||% character(0))), use.names = FALSE)
  unique(c(mort$source_var %||% character(0),
           mort$source_month_var %||% character(0), wave_vars))
}


# Canonical raw ancestry for generated names already used by this pipeline.
# The raw source is denied before recipes run; these suffix rules additionally
# prevent cached/manual missing indicators and time transforms re-entering W.
source_candidate_key <- function(x) {
  z <- toupper(trimws(as.character(x)))
  repeat {
    old <- z
    z <- sub("(?:\\.[XY])+$", "", z, perl=TRUE)
    z <- sub("^BROADQ__", "", z)
    z <- sub("(?:_MISSA|_MISS97|__TSIN|__TCOS)$", "", z, perl=TRUE)
    if (identical(old,z)) break
  }
  z
}

excluded_candidate_source_mask <- function(df, cfg, variables=names(df), registry=NULL) {
  denied <- tolower(trimws(as.character(
    cfg$causal_governance$excluded_candidate_sources %||% "birth_records")))
  if (anyNA(denied) || any(!nzchar(denied)))
    stop("Invalid candidate source denylist.",call.=FALSE)
  if (is.null(registry)) registry <- get_variable_source_registry(df,cfg,required=FALSE)
  registry <- validate_variable_source_registry(registry)
  denied_rows <- tolower(trimws(registry$source)) %in% denied
  keys <- unique(source_candidate_key(registry$canonical_variable[denied_rows]))
  # Exact field names documented in the configured birth-record source. This
  # fail-safe prevents known source fields leaking through legacy partial registries.
  if ("birth_records" %in% denied) keys <- unique(c(keys,
    paste0("RIWA00",1:4),paste0("RIDA00",1:2),paste0("RPDA00",1:7),"RMMA001"))
  # Follow declared dependencies transitively, even if a derivative is recorded
  # under a different source label. Shared-name ambiguity is resolved conservatively.
  if (nrow(registry)) {
    parents <- lapply(registry$derived_from,function(z) {
      if (is.na(z) || !nzchar(trimws(z))) character(0) else
        source_candidate_key(trimws(strsplit(z,";",fixed=TRUE)[[1L]]))
    })
    repeat {
      affected <- vapply(parents,function(z) any(z %in% keys),logical(1))
      enlarged <- unique(c(keys,source_candidate_key(registry$canonical_variable[affected])))
      if (setequal(enlarged,keys)) break
      keys <- enlarged
    }
  }
  source_candidate_key(variables) %in% keys
}

assert_no_excluded_source_W <- function(df,cfg,variables,label="W design") {
  bad <- excluded_candidate_source_mask(df,cfg,variables)
  if (any(bad)) stop(label, " contains excluded-source predictor(s): ",
                     paste(variables[bad],collapse=", "),call.=FALSE)
  invisible(TRUE)
}

build_candidate_alias_audit <- function(df, cfg) {
  registry <- get_variable_source_registry(
    df, cfg, required = TRUE)
  reg <- collapse_registry_by_canonical(registry)
  reg_match <- match(canonical_role_key(names(df)), reg$canonical_key)
  exclusions <- get_common_exclusion_vars(cfg, include_analysis_outputs = TRUE)
  exclusion_keys <- canonical_role_key(exclusions)
  role_names <- unique(c(
    cfg$analysis$id_var, cfg$analysis$cluster_var, cfg$analysis$strata_var,
    cfg$analysis$weight_var, cfg$analysis$exposure_var,
    cfg$analysis$outcome_var, cfg$analysis$outcome_observed_var,
    get_mortality_role_vars(cfg),
    cfg$exposure$drop_from_candidates %||% character(0),
    get_outcome_drop_vars(cfg)
  ))
  role_keys <- canonical_role_key(role_names)
  actual <- names(df)
  canonical <- canonical_join_variable_name(actual)
  canonical_key <- canonical_role_key(actual)
  excluded <- canonical_key %in% exclusion_keys
  role_alias <- canonical_key %in% role_keys
  registered <- !is.na(reg_match)
  source <- rep(NA_character_, length(actual))
  if (any(registered)) source[registered] <- reg$source[reg_match[registered]]
  source_excluded <- excluded_candidate_source_mask(df,cfg,actual,registry)
  eligible <- !excluded & !role_alias & !source_excluded
  reason <- ifelse(role_alias, "analysis_role_or_source_alias",
                   ifelse(source_excluded, "excluded_source_or_derived_predictor",
                     ifelse(excluded, "configured_exclusion_or_alias", "eligible_by_role_exclusions")))
  data.frame(
    actual_variable = actual,
    canonical_variable = canonical,
    has_join_suffix = grepl("(?:\\.[xy])+$", actual, perl = TRUE),
    has_recursive_join_suffix = grepl("(?:\\.[xy]){2,}$", actual, perl = TRUE),
    source = source,
    registered_in_source_audit = registered,
    excluded_candidate_source = source_excluded,
    configured_exclusion = excluded,
    protected_analysis_role = role_alias,
    mandatory_W = canonical_key %in% canonical_role_key(get_mandatory_W(cfg)),
    eligible_candidate_W = eligible,
    eligibility_reason = reason,
    stringsAsFactors = FALSE)
}

validate_candidate_governance <- function(df, cfg, audit = NULL) {
  if (is.null(audit)) audit <- build_candidate_alias_audit(df, cfg)
  candidates <- audit$actual_variable[audit$eligible_candidate_W]
  assert_no_excluded_source_W(df,cfg,candidates,"Candidate governance")
  bad_role <- canonical_role_key(candidates) %in% canonical_role_key(c(
    cfg$analysis$id_var, cfg$analysis$cluster_var, cfg$analysis$strata_var,
    cfg$analysis$weight_var, cfg$analysis$exposure_var,
    cfg$analysis$outcome_var, cfg$analysis$outcome_observed_var,
    get_mortality_role_vars(cfg),
    cfg$exposure$drop_from_candidates %||% character(0),
    get_outcome_drop_vars(cfg)
  ))
  if (any(bad_role) && isTRUE(cfg$safety$fail_on_role_alias_leakage %||% TRUE))
    stop("Analysis-role alias(es) survived candidate governance: ",
         paste(candidates[bad_role], collapse = ", "), call. = FALSE)
  mandatory <- get_mandatory_W(cfg)
  mandatory_keys <- canonical_role_key(mandatory)
  candidate_keys <- canonical_role_key(candidates)
  missing_mandatory <- mandatory[!mandatory_keys %in% candidate_keys]
  if (length(missing_mandatory) && isTRUE(cfg$safety$fail_on_missing_mandatory_W %||% TRUE))
    stop("Mandatory pre-exposure W variable(s) are absent or ineligible: ",
         paste(missing_mandatory, collapse = ", "), call. = FALSE)
  invisible(list(candidates = candidates, audit = audit,
                 missing_mandatory = missing_mandatory))
}

get_outcome_drop_vars <- function(cfg) {
  fam_drop <- character(0)
  if (!is.null(cfg$outcome$family)) {
    fam_cfg <- cfg$outcome$families[[cfg$outcome$family]]
    if (!is.null(fam_cfg)) {
      cur_wave <- cfg$outcome$current_wave
      if (!is.null(cur_wave) && !is.null(fam_cfg$drop_from_candidates_by_wave)) {
        per_wave <- fam_cfg$drop_from_candidates_by_wave[[as.character(cur_wave)]]
        fam_drop <- if (!is.null(per_wave)) as.character(per_wave) else
          fam_cfg$drop_from_candidates %||% character(0)
      } else {
        fam_drop <- fam_cfg$drop_from_candidates %||% character(0)
      }
      if (!is.null(fam_cfg$source_var))
        fam_drop <- unique(c(fam_drop, as.character(fam_cfg$source_var)))
    }
  }
  unique(c(cfg$outcome$drop_from_candidates %||% character(0), fam_drop))
}

get_common_exclusion_vars <- function(cfg, include_analysis_outputs = TRUE) {
  death_vars <- get_mortality_role_vars(cfg)
  base <- unique(c(
    cfg$analysis$id_var, cfg$analysis$cluster_var, cfg$analysis$strata_var,
    cfg$analysis$weight_var, cfg$analysis$design_weight_vars %||% character(0),
    "H1GH50", cfg$analysis$extra_exclude_from_candidates %||% character(0),
    death_vars,
    ".status_excluded", ".DSP4_audit", ".hours_uncapped",
    cfg$exposure$drop_from_candidates %||% character(0),
    get_outcome_drop_vars(cfg)))
  if (isTRUE(include_analysis_outputs)) {
    base <- unique(c(base, cfg$analysis$exposure_var, cfg$analysis$outcome_var,
                     cfg$analysis$outcome_observed_var))
  }
  base
}

design_field_source_audit <- function(source_tables, field_name) {
  rows <- lapply(names(source_tables), function(src) {
    df <- source_tables[[src]]
    hits <- names(df)[tolower(names(df)) == tolower(field_name)]
    data.frame(
      source = src,
      field = field_name,
      matching_columns = paste(hits, collapse = ";"),
      n_matches = length(hits),
      n_rows = nrow(df),
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

normalize_design_field_values <- function(x) {
  missing <- is.na(x)
  chr <- trimws(as.character(x))
  chr[missing | is.na(chr) | chr == ""] <- NA_character_
  parsed <- suppressWarnings(as.numeric(chr))
  nonmissing <- !is.na(chr)
  if (any(nonmissing) && all(is.finite(parsed[nonmissing]))) {
    out <- parsed
    if (all(abs(out[nonmissing] - round(out[nonmissing])) <= 1e-8))
      out <- as.integer(round(out))
    return(out)
  }
  chr
}

# Canonicalize one required join key from an exact key name or documented aliases.
# Multiple matching source columns are accepted only when they agree row by row;
# otherwise the merge stops before any row multiplication can occur.
canonicalize_join_key_alias <- function(df, key, aliases = character(0),
                                        label = deparse(substitute(df)),
                                        require_complete = FALSE) {
  if (!is.data.frame(df)) stop(label, " is not a data frame.", call. = FALSE)
  accepted <- unique(tolower(c(key, aliases)))
  hits <- names(df)[tolower(names(df)) %in% accepted]
  if (!length(hits))
    stop(label, " is missing required join key ", key,
         " and aliases: ", paste(aliases, collapse = ", "), call. = FALSE)
  values <- lapply(hits, function(nm) normalize_design_field_values(df[[nm]]))
  names(values) <- hits
  combined <- values[[1L]]
  if (length(values) > 1L) {
    for (j in 2:length(values)) {
      z <- values[[j]]
      c_chr <- trimws(as.character(combined)); z_chr <- trimws(as.character(z))
      c_present <- !is.na(combined) & nzchar(c_chr)
      z_present <- !is.na(z) & nzchar(z_chr)
      conflict <- c_present & z_present & c_chr != z_chr
      if (any(conflict)) {
        ii <- which(conflict)[seq_len(min(5L, sum(conflict)))]
        stop(sprintf(
          "%s has conflicting aliases for join key %s in columns %s (examples at rows %s).",
          label, key, paste(hits, collapse = ", "), paste(ii, collapse = ", ")),
          call. = FALSE)
      }
      fill <- !c_present & z_present
      combined[fill] <- z[fill]
    }
  }
  df <- df[, !names(df) %in% hits, drop = FALSE]
  df[[key]] <- combined
  key_chr <- trimws(as.character(df[[key]]))
  incomplete <- is.na(df[[key]]) | is.na(key_chr) | !nzchar(key_chr)
  if (isTRUE(require_complete) && any(incomplete))
    stop(label, " contains missing or blank values in canonical join key ", key, ".", call. = FALSE)
  df
}

canonicalize_merged_design_field <- function(df, field_name, source_audit = NULL) {
  prior_audit <- attr(df, "canonical_design_field_audit")
  name_lower <- tolower(names(df))
  field_lower <- tolower(field_name)
  suffix_pattern <- paste0("^", field_lower, "(?:\\.[xy])+$")
  candidates <- names(df)[name_lower == field_lower |
                            grepl(suffix_pattern, name_lower, perl = TRUE)]
  if (!length(candidates)) {
    src_txt <- if (!is.null(source_audit) && nrow(source_audit)) {
      paste(sprintf("%s:[%s]", source_audit$source,
                    ifelse(source_audit$n_matches > 0L,
                           source_audit$matching_columns, "none")), collapse = "; ")
    } else "source audit unavailable"
    stop(sprintf(
      "Required design field '%s' was not found after the Wave-I merges. Raw-source audit: %s.",
      field_name, src_txt), call. = FALSE)
  }
  
  normalized <- lapply(candidates, function(nm) normalize_design_field_values(df[[nm]]))
  names(normalized) <- candidates
  canonical_chr <- rep(NA_character_, nrow(df))
  conflict <- rep(FALSE, nrow(df))
  conflict_examples <- character(0)
  for (nm in candidates) {
    z <- normalized[[nm]]
    z_chr <- trimws(as.character(z))
    z_chr[is.na(z)] <- NA_character_
    present <- !is.na(z_chr) & nzchar(z_chr)
    overlap <- present & !is.na(canonical_chr)
    bad <- overlap & canonical_chr != z_chr
    if (any(bad)) {
      conflict <- conflict | bad
      ii <- which(bad)[seq_len(min(3L, sum(bad)))]
      conflict_examples <- c(conflict_examples,
                             sprintf("row %d: existing=%s, %s=%s", ii, canonical_chr[ii], nm, z_chr[ii]))
    }
    fill <- present & is.na(canonical_chr)
    canonical_chr[fill] <- z_chr[fill]
  }
  if (any(conflict)) {
    stop(sprintf(
      "Conflicting values were found while canonicalizing design field '%s' from columns %s (%d conflicting rows; examples: %s).",
      field_name, paste(candidates, collapse = ", "), sum(conflict),
      paste(head(conflict_examples, 6L), collapse = " | ")), call. = FALSE)
  }
  
  parsed <- suppressWarnings(as.numeric(canonical_chr))
  nonmissing <- !is.na(canonical_chr)
  canonical <- if (any(nonmissing) && all(is.finite(parsed[nonmissing]))) {
    if (all(abs(parsed[nonmissing] - round(parsed[nonmissing])) <= 1e-8))
      as.integer(round(parsed)) else parsed
  } else canonical_chr
  
  df <- df[, !names(df) %in% candidates, drop = FALSE]
  df[[field_name]] <- canonical
  new_audit <- data.frame(
    field = field_name,
    source_columns = paste(candidates, collapse = ";"),
    n_rows = nrow(df),
    n_missing = sum(is.na(canonical) | trimws(as.character(canonical)) == ""),
    n_unique_nonmissing = length(unique(canonical[!is.na(canonical)])),
    stringsAsFactors = FALSE)
  if (is.data.frame(prior_audit) && nrow(prior_audit) > 0L) {
    missing_old <- setdiff(names(new_audit), names(prior_audit))
    for (nm in missing_old) prior_audit[[nm]] <- NA
    missing_new <- setdiff(names(prior_audit), names(new_audit))
    for (nm in missing_new) new_audit[[nm]] <- NA
    combined_audit <- rbind(prior_audit[, names(new_audit), drop = FALSE], new_audit)
  } else combined_audit <- new_audit
  combined_audit <- combined_audit[!duplicated(
    combined_audit[, c("field", "source_columns"), drop = FALSE]), , drop = FALSE]
  rownames(combined_audit) <- NULL
  attr(df, "canonical_design_field_audit") <- combined_audit
  df
}

build_full_survey_design_frame <- function(w1_all, cfg) {
  id_var <- cfg$analysis$id_var
  psu_var <- cfg$analysis$cluster_var
  strata_var <- cfg$analysis$strata_var
  weight_var <- cfg$analysis$weight_var
  assert_required_columns(w1_all, c(id_var, psu_var, strata_var, weight_var),
                          "Wave-I merged survey-design frame")
  ids <- w1_all[[id_var]]
  if (anyNA(ids) || anyDuplicated(as.character(ids)))
    stop("Wave-I survey-design frame requires complete unique respondent IDs.", call. = FALSE)
  w <- suppressWarnings(as.numeric(w1_all[[weight_var]]))
  keep <- is.finite(w) & w > 0
  if (!any(keep)) stop("Wave-I survey-design frame has no positive finite sampling weights.", call. = FALSE)
  out <- w1_all[keep, c(id_var, psu_var, strata_var, weight_var), drop = FALSE]
  out[[weight_var]] <- w[keep]
  psu <- trimws(as.character(out[[psu_var]]))
  stratum <- trimws(as.character(out[[strata_var]]))
  if (anyNA(out[[psu_var]]) || any(!nzchar(psu)))
    stop(sprintf("Valid-weight Wave-I records contain missing or blank %s.", psu_var), call. = FALSE)
  if (anyNA(out[[strata_var]]) || any(!nzchar(stratum)))
    stop(sprintf("Valid-weight Wave-I records contain missing or blank %s.", strata_var), call. = FALSE)
  psu_strata_n <- tapply(stratum, psu, function(z) length(unique(z)))
  if (any(psu_strata_n != 1L))
    stop(sprintf("At least one %s maps to multiple %s values in the valid-weight Wave-I frame.",
                 psu_var, strata_var), call. = FALSE)
  expected_h <- as.integer(cfg$analysis$expected_strata_n %||% 4L)
  observed_h <- length(unique(stratum))
  if (is.finite(expected_h) && expected_h > 0L && observed_h != expected_h)
    cohort_validation_issue(cfg,sprintf("Expected %d nonmissing %s levels in the valid-weight Wave-I frame, found %d.",
                 expected_h, strata_var, observed_h))
  psu_per_stratum <- tapply(psu, stratum, function(z) length(unique(z)))
  if (any(psu_per_stratum < 2L))
    stop(sprintf("Every %s level must contain at least two sampled %s values.",
                 strata_var, psu_var), call. = FALSE)
  out$.analysis_domain <- FALSE
  rownames(out) <- NULL
  attr(out, "design_audit") <- list(
    n_valid_weight_records = nrow(out),
    n_psu = length(unique(psu)),
    n_strata = observed_h,
    psu_per_stratum = as.integer(psu_per_stratum),
    strata_labels = names(psu_per_stratum))
  out
}

add_survey_weight_covariate <- function(w1_all, variable_source_registry, cfg) {
  swc <- as.character(cfg$causal_governance[["survey_weight_covariate"]] %||% "none")
  if (length(swc) != 1L || !swc %in% c("none", "forced", "candidate"))
    stop("causal_governance$survey_weight_covariate must be \"none\", \"forced\" or \"candidate\".",
         call. = FALSE)
  if (identical(swc, "none"))
    return(list(data = w1_all, registry = variable_source_registry, message = NULL))
  wv_cov <- cfg$analysis$weight_var
  if (!wv_cov %in% names(w1_all))
    stop("survey_weight_covariate needs the analysis weight ", wv_cov, " in the Wave-I merge.", call. = FALSE)
  if ("SurveyWeight_cov" %in% names(w1_all))
    stop("SurveyWeight_cov already exists in the Wave-I merge.", call. = FALSE)
  sw <- suppressWarnings(as.numeric(w1_all[[wv_cov]]))
  sw[!is.finite(sw) | sw <= 0] <- NA_real_
  swc_scale <- as.character(cfg$causal_governance[["survey_weight_covariate_scale"]] %||% "log")
  if (length(swc_scale) != 1L || !swc_scale %in% c("log", "raw"))
    stop("causal_governance$survey_weight_covariate_scale must be \"log\" or \"raw\".", call. = FALSE)
  if (identical(swc_scale, "log")) sw <- log(sw)
  w1_all$SurveyWeight_cov <- sw
  variable_source_registry <- validate_variable_source_registry(rbind(
    variable_source_registry,
    data.frame(source = "survey_weight_copy", raw_variable = "SurveyWeight_cov",
               canonical_variable = canonical_join_variable_name("SurveyWeight_cov"),
               derived_from = wv_cov, stringsAsFactors = FALSE)))
  list(data = w1_all, registry = variable_source_registry,
       message = sprintf(
         "  [design] SurveyWeight_cov: copy of %s (%s scale) added as a %s covariate (%d records with a value).",
         wv_cov, swc_scale, swc, sum(!is.na(sw))))
}

# Build the prespecified Wave-I confounders before the global missing-code
# dictionary is frozen. Kept separate for isolated synthetic unit testing.
construct_forced_wave1_W <- function(w1_all, variable_source_registry, opts = list()) {
  pe_source <- as.character(opts$parent_employment_source %||% "teen_report")
  if (length(pe_source) != 1L || !pe_source %in% c("teen_report", "parent_questionnaire"))
    stop("causal_governance$parent_employment_source must be \"teen_report\" or \"parent_questionnaire\".",
         call. = FALSE)
  pe_items <- if (identical(pe_source, "teen_report"))
    c("H1RM4", "H1RM5", "H1RF4", "H1RF5") else c("PA13", "PB9")
  dq_min <- suppressWarnings(as.integer(opts$delinquency_min_items %||% 10L))
  if (length(dq_min) != 1L || is.na(dq_min) || dq_min < 1L || dq_min > 15L)
    stop("causal_governance$delinquency_min_items must be a whole number from 1 to 15.", call. = FALSE)
  bw_rule <- as.character(opts$birthweight_missing_ounces %||% "mean")
  if (length(bw_rule) != 1L || !bw_rule %in% c("mean", "zero", "missing"))
    stop("causal_governance$birthweight_missing_ounces must be \"mean\", \"zero\" or \"missing\".",
         call. = FALSE)
  # Fail before the expensive analysis if a raw prerequisite is not in the
  # merged Wave-I data. Do not silently substitute a different source.
  ds <- paste0("H1DS", 1:15)
  school_items <- paste0("H1ED", 19:24)
  support_items <- paste0("H1PR", 1:8)
  needed <- unique(c(
    "H1GI1Y", "H1GI1M", "IYEAR", "IMONTH", "IDAY",
    "PA12", "PB8", "H1RM1", "H1RF1", "H1GI4", "RACE1",
    "H1TO1", "H1TO2", "H1TO3", "H1GI3", "H1GI11",
    "BIO_SEX", "PA55", "FAMST5", "AH_PVT", "H1ED16",
    "PC38", "PC19A_P", "PC19B_O", "H1GI18", "PA58", "H1GH1",
    "TST90598", "PA57D", ds, school_items, support_items, pe_items))
  assert_required_columns(w1_all, needed, "prespecified Wave-I confounders")

  # Age in years at Wave-I interview. Day of birth is unobserved: the 15th
  # is an explicit mid-month convention, not an exact age. Preserve 1994 dates.
  by <- to_numeric_codes(w1_all$H1GI1Y)
  bm <- to_numeric_codes(w1_all$H1GI1M)
  iy <- to_numeric_codes(w1_all$IYEAR)
  im <- to_numeric_codes(w1_all$IMONTH)
  id <- to_numeric_codes(w1_all$IDAY)
  dob <- as.Date(ifelse(by %in% 74:83 & bm %in% 1:12,
    sprintf("19%02d-%02d-15", by, bm), NA_character_), format = "%Y-%m-%d")
  # the interview date is the shared reference date, which replaces the
  # documented laptop-clock errors (dates outside the April-December 1995 fieldwork window)
  # by the median fieldwork date; opts$wave1_interview_date_error_rule = "keep" restores the
  # previous date-as-recorded behaviour (identical for every in-window date).
  interview <- wave1_reference_interview_date(iy, im, id, opts = opts)$date
  w1_all$Age_W1 <- as.numeric(interview - dob) / 365.2425
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "Age_W1",
    c("H1GI1Y", "H1GI1M", "IYEAR", "IMONTH", "IDAY"), "wave1_inhome")

  # Education codes: 1-3 & 10 < HS; 4-7 HS/GED or some postsecondary;
  # 8-9 BA or higher. 11/12/96/97/98 and native blanks are unknown/absent.
  edu <- function(x) {
    z <- to_numeric_codes(x)
    out <- rep(NA_integer_, length(z))
    out[z %in% c(1:3, 10)] <- 1L
    out[z %in% 4:7] <- 2L
    out[z %in% 8:9] <- 3L
    out
  }
  pa <- edu(w1_all$PA12); pb <- edu(w1_all$PB8)
  ym <- edu(w1_all$H1RM1); yf <- edu(w1_all$H1RF1)
  # Parent-questionnaire report first. If either source is unavailable,
  # supplement the observed maximum using youth-reported parent figures.
  parent_max <- pmax(replace(pa, is.na(pa), 0L), replace(pb, is.na(pb), 0L))
  fallback <- is.na(pa) | is.na(pb)
  parent_max[fallback] <- pmax(parent_max[fallback],
    replace(ym[fallback], is.na(ym[fallback]), 0L),
    replace(yf[fallback], is.na(yf[fallback]), 0L))
  parent_max[parent_max == 0L] <- NA_integer_
  w1_all$ParentEdu_W1 <- factor(parent_max, levels = 1:3,
    labels = c("Neither HS", "HS/GED or some college", "College graduate"))
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "ParentEdu_W1",
    c("PA12", "PB8", "H1RM1", "H1RF1"), "wave1_inhome")

  # Section 29 delinquency variety: 1 point per distinct behavior ever
  # reported in the preceding year, rather than summing ordinal frequencies.
  x <- matrix(vapply(ds, function(nm) to_numeric_codes(w1_all[[nm]]),
    numeric(nrow(w1_all))), nrow = nrow(w1_all), ncol = length(ds))
  x[!(x %in% 0:3)] <- NA_real_
  # prorated like SchoolClimate_W1 and SocialSupport_W1 below, instead of
  # na.rm = FALSE. With all 15 items answered the value is the plain count, as before.
  n_answered <- rowSums(!is.na(x))
  w1_all$Delinquency_W1 <- rowSums(x > 0, na.rm = TRUE) * length(ds) / pmax(n_answered, 1L)
  w1_all$Delinquency_W1[n_answered < dq_min] <- NA_real_
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "Delinquency_W1", ds, "wave1_inhome")

  # The official RACE1 values are 1=White,2=Black,3=Native American,
  # 4=Asian. Hispanic ethnicity overrides RACE1; unknown ethnicity -> NA.
  h <- to_numeric_codes(w1_all$H1GI4)
  r <- to_numeric_codes(w1_all$RACE1)
  race <- rep(NA_integer_, length(h))
  nh <- which(h == 0 & r %in% 1:4)
  race[nh] <- as.integer(r[nh])
  race[which(h == 1)] <- 5L
  w1_all$RaceEthnicity_W1 <- factor(race, levels = 1:5,
    labels = c("NH White", "NH Black", "NH Native American",
               "NH Asian", "Hispanic"))
  # Two distinct raw sources are registered separately under the same
  # derived name; provenance validation permits this and tracks both inputs.
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "RaceEthnicity_W1", "RACE1", "race_w1")
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "RaceEthnicity_W1", "H1GI4", "wave1_inhome")

  # Six-item school climate: 1=strongly agree, 5=strongly disagree.
  # Reverse five positive items; H1ED21 (prejudice) is already aligned.
  x <- matrix(vapply(school_items, function(nm) to_numeric_codes(w1_all[[nm]]),
    numeric(nrow(w1_all))), nrow = nrow(w1_all), ncol = length(school_items))
  x[!(x %in% 1:5)] <- NA_real_
  x[, c(1, 2, 4, 5, 6)] <- 6 - x[, c(1, 2, 4, 5, 6), drop = FALSE]
  w1_all$SchoolClimate_W1 <- rowMeans(x, na.rm = TRUE)
  w1_all$SchoolClimate_W1[rowSums(!is.na(x)) < 4L] <- NA_real_
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "SchoolClimate_W1", school_items, "wave1_inhome")

  # Eight perceived-support items: all positively aligned except H1PR6
  # (wanting to leave home), which must be reversed. Require >=6 of 8.
  x <- matrix(vapply(support_items, function(nm) to_numeric_codes(w1_all[[nm]]),
    numeric(nrow(w1_all))), nrow = nrow(w1_all), ncol = length(support_items))
  x[!(x %in% 1:5)] <- NA_real_
  x[, 6] <- 6 - x[, 6]
  w1_all$SocialSupport_W1 <- rowMeans(x, na.rm = TRUE)
  w1_all$SocialSupport_W1[rowSums(!is.na(x)) < 6L] <- NA_real_
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "SocialSupport_W1", support_items, "wave1_inhome")

  # H1TO3=7 means not asked. Recode 7 to zero ONLY when H1TO1=0 or
  # H1TO2=0 proves the respondent never smoked a whole cigarette.
  regular <- to_numeric_codes(w1_all$H1TO3)
  tried <- to_numeric_codes(w1_all$H1TO1)
  whole <- to_numeric_codes(w1_all$H1TO2)
  regular[which(regular == 7 & (tried == 0 | whole == 0))] <- 0
  regular[!(regular %in% 0:1)] <- NA_real_
  w1_all$H1TO3_Regular_W1 <- regular
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "H1TO3_Regular_W1",
    c("H1TO1", "H1TO2", "H1TO3"), "wave1_inhome")

  # H1GI11=7 was skipped because the respondent lived at the address since
  # birth, evidenced by H1GI3=0; treat as US born rather than missing.
  born <- to_numeric_codes(w1_all$H1GI11)
  lived_since_birth <- to_numeric_codes(w1_all$H1GI3)
  born[which(born == 7 & lived_since_birth == 0)] <- 1
  born[!(born %in% 0:1)] <- NA_real_
  w1_all$USborn_W1 <- born
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "USborn_W1", c("H1GI3", "H1GI11"), "wave1_inhome")

  # parental employment. Three levels; an unknown status is native NA
  # and becomes the factor's Missing level in the fold recipes, as for ParentEdu_W1.
  if (identical(pe_source, "teen_report")) {
    # Each resident parent is "works", "not working", "absent" or unknown (NA).
    parent_status <- function(occupation, pay) {
      occ <- to_numeric_codes(occupation); p <- to_numeric_codes(pay)
      out <- rep(NA_character_, length(occ))
      absent <- occ %in% 97; no_occ <- occ %in% 16
      contradictory <- (absent & p %in% 0:1) | (no_occ & p %in% 1)
      # Use the reported paid-work answer when it conflicts with occupation.
      out[absent] <- "absent"
      out[no_occ | p %in% 0] <- "not working"
      out[p %in% 1] <- "works"
      attr(out, "contradictory_n") <- sum(contradictory)
      out
    }
    mom <- parent_status(w1_all$H1RM4, w1_all$H1RM5)
    dad <- parent_status(w1_all$H1RF4, w1_all$H1RF5)
    if (sum(attr(mom,"contradictory_n"),attr(dad,"contradictory_n")) > 0L)
      warning("Contradictory parental occupation/pay responses resolved by paid-work answer precedence.", call.=FALSE)
    works <- (mom %in% "works") | (dad %in% "works")
    unknown <- is.na(mom) | is.na(dad)
    both_absent <- (mom %in% "absent") & (dad %in% "absent")
    pe <- rep(NA_integer_, nrow(w1_all))
    pe[!works & !unknown & both_absent] <- 3L
    pe[!works & !unknown & !both_absent] <- 2L   # at least one resident parent, none working
    pe[works] <- 1L                              # one working parent settles it
    w1_all$ParentEmployment_W1 <- factor(pe, levels = 1:3,
      labels = c("A resident parent works", "No resident parent works", "No resident parent"))
  } else {
    a <- to_numeric_codes(w1_all$PA13); b <- to_numeric_codes(w1_all$PB9)
    pe <- rep(NA_integer_, nrow(w1_all))
    pe[which(a == 0 & b %in% c(0, 7))] <- 2L
    pe[which(a == 1 | b == 1)] <- 1L
    w1_all$ParentEmployment_W1 <- factor(pe, levels = 1:2,
      labels = c("A parent works outside the home", "No parent works outside the home"))
  }
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "ParentEmployment_W1", pe_items, "wave1_inhome")

  # birth weight in ounces. Pound codes 3 ("less than 4") and 12 ("12 or
  # more") are open-ended and carry no ounces (PC19B_O = 99); they stay at face value.
  lb <- to_numeric_codes(w1_all$PC19A_P); oz <- to_numeric_codes(w1_all$PC19B_O)
  lb[!(lb %in% 3:12)] <- NA_real_
  oz_ok <- oz %in% 0:15
  open_ended <- lb %in% c(3, 12)
  oz_use <- ifelse(oz_ok, oz, NA_real_)
  oz_use[open_ended] <- 0
  no_ounces <- !is.na(lb) & !open_ended & !oz_ok
  oz_fill <- switch(bw_rule,
    mean = mean(oz[oz_ok & lb %in% 4:11]), zero = 0, missing = NA_real_)
  if (identical(bw_rule, "mean") && !is.finite(oz_fill))
    stop("birthweight_missing_ounces = \"mean\": no adolescent has pounds 4 to 11 with reported ounces.",
         call. = FALSE)
  oz_use[no_ounces] <- oz_fill
  w1_all$BirthWeightOz_W1 <- 16 * lb + oz_use
  w1_all$BirthWeightOuncesMissing_W1 <- as.integer(no_ounces)
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "BirthWeightOuncesMissing_W1", c("PC19A_P", "PC19B_O"), "wave1_inhome")
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "BirthWeightOz_W1", c("PC19A_P", "PC19B_O"), "wave1_inhome")
  forced_audit <- list(birthweight_rule = bw_rule, birthweight_ounces_fill = oz_fill,
                       birthweight_n_filled = sum(no_ounces))

  list(data = w1_all, registry = variable_source_registry, audit = forced_audit)
}

read_wave1_merged <- function(cfg) {
  msg("Reading and merging Wave 1 source files...", cfg = cfg)
  inhome_w1  <- read_xpt_df(cfg$paths$wave1_inhome)
  # Constructed Wave-I race and family structure; require genuine licensed files.
  for (spec in c("race_w1", "famst_w1")) {
    p <- cfg$paths[[spec]]
    if (is.null(p) || length(p) != 1L || is.na(p) || !file.exists(p))
      stop("Verify cfg$paths$", spec, ": constructed Add Health file not found at ",
           as.character(p), call. = FALSE)
  }
  race_w1 <- read_xpt_df(cfg$paths$race_w1)
  famst_w1 <- read_xpt_df(cfg$paths$famst_w1)
  id_var <- cfg$analysis$id_var
  assert_required_columns(race_w1, c(id_var, "RACE1"), "race_w1")
  assert_required_columns(famst_w1, c(id_var, "FAMST5"), "famst_w1")
  race_w1 <- race_w1[, c(id_var, "RACE1"), drop = FALSE]
  famst_w1 <- famst_w1[, c(id_var, "FAMST5"), drop = FALSE]
  birth      <- read_xpt_df(cfg$paths$birth_records)
  nhood      <- read_xpt_df(cfg$paths$neighborhood_w1)
  inschool   <- read_xpt_df(cfg$paths$inschool_w1)
  context_w1 <- read_xpt_df(cfg$paths$contextual_w1)
  health_w1  <- read_xpt_df(cfg$paths$health_w1)
  spatial_w1 <- read_xpt_df(cfg$paths$spatial_w1)
  # the spatial file's X and Y columns are renamed on read. Y shared the
  # pipeline's outcome-variable name ("Y"); both are excluded from the candidate pool.
  for (xy in intersect(c("X", "Y"), names(spatial_w1))) {
    new_nm <- paste0("SPATIAL_", xy)
    if (new_nm %in% names(spatial_w1))
      stop("Spatial file already contains ", new_nm, "; cannot rename ", xy, ".", call. = FALSE)
    names(spatial_w1)[names(spatial_w1) == xy] <- new_nm
  }
  stchr95_w1 <- read_xpt_df(cfg$paths$stchr95_w1)
  polcon_w1  <- read_xpt_df(cfg$paths$polcon_w1)
  weights_w1 <- read_xpt_df(cfg$paths$weights_w1)
  school_admin <- read_xpt_df(cfg$paths$school_admin_w1)
  school_admin <- canonicalize_join_key_alias(
    school_admin, cfg$analysis$cluster_var, aliases = "ASCHLCDE",
    label = "school_admin_w1", require_complete = FALSE)
  
  source_tables <- list(
    wave1_inhome = inhome_w1,
    race_w1 = race_w1,
    famst_w1 = famst_w1,
    birth_records = birth,
    neighborhood_w1 = nhood,
    inschool_w1 = inschool,
    contextual_w1 = context_w1,
    health_w1 = health_w1,
    spatial_w1 = spatial_w1,
    stchr95_w1 = stchr95_w1,
    polcon_w1 = polcon_w1,
    weights_w1 = weights_w1,
    school_admin_w1 = school_admin)
  variable_source_registry <- build_wave1_variable_source_registry(source_tables, cfg)
  strata_audit <- design_field_source_audit(source_tables, cfg$analysis$strata_var)
  if (any(strata_audit$n_matches > 1L)) {
    bad <- strata_audit$source[strata_audit$n_matches > 1L]
    stop(sprintf(
      "Multiple case-insensitive %s columns were found within source table(s): %s. Canonicalize the raw source before merging.",
      cfg$analysis$strata_var, paste(bad, collapse = ", ")), call. = FALSE)
  }
  if (!any(strata_audit$n_matches > 0L)) {
    stop(sprintf(
      paste0("Required Add Health design field '%s' was absent from every configured Wave-I source. ",
             "Verify the restricted-use file inventory and the column name in %s; no model fitting was attempted."),
      cfg$analysis$strata_var, cfg$paths$weights_w1), call. = FALSE)
  }
  msg(sprintf("  [design] %s found in raw source(s): %s.", cfg$analysis$strata_var,
              paste(strata_audit$source[strata_audit$n_matches > 0L], collapse = ", ")),
      cfg = cfg)
  
  id_var <- cfg$analysis$id_var
  cluster_var <- cfg$analysis$cluster_var
  w1_all <- merge_by_key(
    list(inhome_w1, birth, nhood, inschool, context_w1, health_w1,
         spatial_w1, stchr95_w1, polcon_w1, weights_w1), id_var,
    labels = c("wave1_inhome", "birth_records", "neighborhood_w1", "inschool_w1",
               "contextual_w1", "health_w1", "spatial_w1", "stchr95_w1",
               "polcon_w1", "weights_w1"))
  w1_all <- canonicalize_merged_design_field(w1_all, cluster_var)
  cluster_canonical_audit <- attr(w1_all, "canonical_design_field_audit")
  w1_all <- left_join_many_to_one(
    w1_all, school_admin, cluster_var,
    x_label = "wave1_person_merged", y_label = "school_admin_w1", row_id = id_var)
  
  collision_result <- resolve_join_suffix_collisions(w1_all)
  w1_all <- collision_result$data

  # The full constructed files were reduced to AID + one variable above.
  # The checked many-to-one joins prevent duplicate IDs multiplying rows.
  if ("RACE1" %in% names(w1_all) || "FAMST5" %in% names(w1_all))
    stop("RACE1 or FAMST5 already occurs in the Wave-I merge; resolve the existing source before joining a duplicate constructed field.",
         call. = FALSE)
  w1_all <- left_join_unique(w1_all, race_w1, id_var,
                             x_label = "wave1_merged", y_label = "race_w1")
  w1_all <- left_join_unique(w1_all, famst_w1, id_var,
                             x_label = "wave1_merged", y_label = "famst_w1")

  # Create eight derived Wave-I predictors and update provenance.
  constructed <- construct_forced_wave1_W(w1_all, variable_source_registry,
                                          opts = cfg$causal_governance)   
  w1_all <- constructed$data
  variable_source_registry <- constructed$registry
  # say what the missing-ounces rule did.
  msg(sprintf("  [forced set] birth weight: %d adolescents report pounds 4 to 11 without ounces; rule \"%s\"%s.",
              constructed$audit$birthweight_n_filled, constructed$audit$birthweight_rule,
              if (identical(constructed$audit$birthweight_rule, "mean"))
                sprintf(", ounces set to %.2f", constructed$audit$birthweight_ounces_fill) else ""),
      cfg = cfg)

  # attach the Wave II weight. Only the ID and the weight are taken
  # from the Wave II weight file, so no design field is duplicated; Wave I records with
  # no Wave II weight get NA and fall outside the valid-weight survey-design frame.
  if (!is.null(cfg$paths$weights_w2) && !(cfg$analysis$weight_var %in% names(w1_all))) {
    weights_w2 <- read_xpt_df(cfg$paths$weights_w2)
    assert_required_columns(weights_w2, c(id_var, cfg$analysis$weight_var), "weights_w2")
    weights_w2 <- weights_w2[, c(id_var, cfg$analysis$weight_var), drop = FALSE]
    # the pipeline's checked one-to-one join (key coercion, uniqueness,
    # no row multiplication), and a count of Wave II IDs that match no Wave I record.
    w1_all <- left_join_unique(w1_all, weights_w2, id_var,
                               x_label = "wave1_person_merged", y_label = "weights_w2")
    w2w <- suppressWarnings(as.numeric(w1_all[[cfg$analysis$weight_var]]))
    n_unmatched <- nrow(weights_w2) - sum(!is.na(w1_all[[cfg$analysis$weight_var]]))
    msg(sprintf(paste0("  [design] %s attached from %s: %d of %d Wave-I records have a positive weight; ",
                       "%d of %d IDs in the weight file match no Wave-I record."),
                cfg$analysis$weight_var, basename(cfg$paths$weights_w2),
                sum(is.finite(w2w) & w2w > 0), nrow(w1_all), n_unmatched, nrow(weights_w2)), cfg = cfg)
    if (n_unmatched > 0L)
      warning(sprintf("%d IDs in %s match no Wave-I record; check the ID format.", n_unmatched,
                      basename(cfg$paths$weights_w2)), call. = FALSE)
  } else if (!is.null(cfg$paths$weights_w2) && !identical(cfg$analysis$weight_var, cfg$analysis$attrition_weight_var %||% "GSWGT1")) {
    message(sprintf("  [design] %s is already in a Wave-I source table; %s was not read.",
                    cfg$analysis$weight_var, basename(cfg$paths$weights_w2)))
  }
  sw_added <- add_survey_weight_covariate(w1_all, variable_source_registry, cfg)
  w1_all <- sw_added$data; variable_source_registry <- sw_added$registry
  if (!is.null(sw_added$message)) msg(sw_added$message, cfg = cfg)
  # REGION can appear in more than one source and the generic collision resolver
  # intentionally retains an .x name. Reconstruct one canonical field before
  # the dictionary is frozen or candidate variables are enumerated.
  w1_all <- canonicalize_merged_design_field(
    w1_all, cfg$analysis$strata_var, source_audit = strata_audit)
  region_canonical_audit <- attr(w1_all, "canonical_design_field_audit")
  canonical_audit <- rbind(cluster_canonical_audit, region_canonical_audit)
  canonical_audit <- canonical_audit[!duplicated(
    canonical_audit[, c("field", "source_columns"), drop = FALSE]), , drop = FALSE]
  rownames(canonical_audit) <- NULL
  w1_all <- canonicalize_mandatory_W_columns(w1_all, cfg)
  attr(w1_all, "join_suffix_collision_audit") <- collision_result$audit
  attr(w1_all, "design_strata_source_audit") <- strata_audit
  attr(w1_all, "canonical_design_field_audit") <- canonical_audit
  attr(w1_all, "variable_source_registry") <- variable_source_registry
  
  full_design_frame <- build_full_survey_design_frame(w1_all, cfg)
  attr(w1_all, "full_survey_design_frame") <- full_design_frame
  
  # Freeze semantic missing-code meanings using all Wave I rows, before Wave II
  # exposure measurement, outcome construction, fold creation, or screening.
  # REGION is a survey-design field, not a candidate confounder, and is excluded
  # by get_common_exclusion_vars along with AID, PSUSCID, and GSWGT1.
  dict_exclude <- get_common_exclusion_vars(cfg, include_analysis_outputs = FALSE)
  dict_exclude_keys <- canonical_role_key(dict_exclude)
  dict_vars <- names(w1_all)[!canonical_role_key(names(w1_all)) %in% dict_exclude_keys]
  if (cfg$analysis$strata_var %in% dict_vars)
    stop("Internal error: the survey stratum entered the missing-code dictionary.", call. = FALSE)
  dictionary <- build_global_missing_code_dictionary(
    w1_all, dict_vars, cfg$preprocessing)
  # Derived variables have native NA only. In particular, legitimate scores
  # 6/8/9 on Delinquency_W1 must NEVER be treated as survey missing codes.
  for (nm in c("Age_W1", "ParentEdu_W1", "Delinquency_W1",
               "RaceEthnicity_W1", "SchoolClimate_W1", "SocialSupport_W1",
               "H1TO3_Regular_W1", "USborn_W1",
               "ParentEmployment_W1",      
               "BirthWeightOz_W1", "BirthWeightOuncesMissing_W1")) {      
    dictionary[[nm]] <- make_native_only_missing_rule(w1_all[[nm]], nm)
  }
  if ("SurveyWeight_cov" %in% names(w1_all))   
    dictionary[["SurveyWeight_cov"]] <- make_native_only_missing_rule(w1_all$SurveyWeight_cov, "SurveyWeight_cov")
  attr(w1_all, "global_missing_dictionary") <- dictionary
  msg(sprintf(
    "  [missing dictionary] Frozen exact-code rules for %d Wave I variables using all %d Wave I rows before exposure restriction.",
    length(dictionary), nrow(w1_all)), cfg = cfg)
  w1_all
}

# Column typing: a variable with few substantive unique values (after
# applying the conservative exact-code classifier) is treated as a factor.
# The factor declaration is frozen in the complete-Wave-I dictionary; fold-
# specific recipes only learn levels/pooling from training rows and apply them
# unchanged to validation rows.
classify_factors_by_uniques <- function(df, cfg_pre) {
  as_factor_preserve_values <- function(x) {
    if (is.factor(x)) droplevels(x) else factor(x)
  }
  factor_cols <- names(df)[vapply(names(df), function(nm) {
    rule <- get_missing_rule(df[[nm]], cfg_pre, variable_name = nm)
    isTRUE(rule$as_factor)
  }, logical(1))]
  if (length(factor_cols))
    df[factor_cols] <- lapply(df[factor_cols], as_factor_preserve_values)
  df
}

# Numeric covariates receive two indicators:
# *_missA = native/general missingness; *_miss97 = inferred structural skip.
# Factor missingness is represented once through explicit Missing/Skip levels.
# Exact special codes come from the frozen complete-Wave-I dictionary; no value
# is classified by numeric suffix.
add_dual_missingness_indicators <- function(data, factor_vars, numeric_vars, cfg_pre) {
  data <- as.data.frame(data)
  assert_no_missing_indicator_name_collisions(
    names(data), intersect(numeric_vars, names(data)),
    context = "add_dual_missingness_indicators")
  n_questionnaire <- 0L; n_continuous <- 0L; n_with_codes <- 0L
  n_factor_skip_retained <- 0L
  total_missA_numeric <- 0L; total_miss97_numeric <- 0L
  total_missA_factor  <- 0L; total_miss97_factor  <- 0L
  miss_label <- cfg_pre$factor_missing_label %||% "Missing"
  skip_label <- cfg_pre$factor_skip_label %||% "Skip"
  min_n_skip <- cfg_pre$factor_special_code_min_n %||% 30L
  min_pr_skip <- cfg_pre$factor_special_code_min_prop %||% 0.02
  
  # Numeric variables
  for (nm in intersect(numeric_vars, names(data))) {
    rule <- get_missing_rule(data[[nm]], cfg_pre, variable_name = nm)
    masks <- missing_masks_from_rule(data[[nm]], rule)
    x <- masks$numeric
    missA <- masks$general; miss97 <- masks$skip
    if (isTRUE(rule$questionnaire_like)) n_questionnaire <- n_questionnaire + 1L
    else n_continuous <- n_continuous + 1L
    if (length(rule$general_codes) || length(rule$skip_codes)) n_with_codes <- n_with_codes + 1L
    fill_value <- compute_simple_impute(x[!(missA | miss97)], cfg_pre$numeric_imputation)
    if (!isTRUE(identical(cfg_pre$numeric_missing_scheme, "dual_indicators"))) {
      missA <- missA | miss97
      miss97 <- rep(FALSE, length(x))
    }
    data[[paste0(nm, "_missA")]]  <- as.integer(missA)
    data[[paste0(nm, "_miss97")]] <- as.integer(miss97)
    total_missA_numeric  <- total_missA_numeric  + sum(missA)
    total_miss97_numeric <- total_miss97_numeric + sum(miss97)
    x[missA | miss97] <- fill_value
    data[[nm]] <- x
  }
  
  # Factor variables: use the same learned exact-code rule, then optionally
  # preserve an inferred skip as its own level when common enough.
  for (nm in intersect(factor_vars, names(data))) {
    rule <- get_missing_rule(data[[nm]], cfg_pre, variable_name = nm)
    masks <- missing_masks_from_rule(data[[nm]], rule)
    xc <- canonicalize_factor_text(data[[nm]])
    missA <- masks$general; miss97 <- masks$skip
    assert_reserved_factor_labels_safe(
      data[[nm]], missA, miss97,
      c(miss_label, skip_label, cfg_pre$factor_other_label %||% "_Other_"),
      nm, "add_dual_missingness_indicators")
    if (isTRUE(rule$questionnaire_like)) n_questionnaire <- n_questionnaire + 1L
    else n_continuous <- n_continuous + 1L
    if (length(rule$general_codes) || length(rule$skip_codes)) n_with_codes <- n_with_codes + 1L
    # Factor missingness is represented once through the explicit Missing/Skip
    # levels. Separate factor indicators would be deterministic duplicates.
    total_missA_factor  <- total_missA_factor  + sum(missA)
    total_miss97_factor <- total_miss97_factor + sum(miss97)
    
    n_skip <- sum(miss97); pr_skip <- n_skip / length(xc)
    retain_skip <- n_skip >= min_n_skip || pr_skip >= min_pr_skip
    if (retain_skip) {
      n_factor_skip_retained <- n_factor_skip_retained + 1L
      xc[missA] <- NA_character_
      xc[miss97] <- skip_label
    } else {
      xc[missA | miss97] <- NA_character_
    }
    f <- addNA(factor(xc))
    levels(f)[is.na(levels(f))] <- miss_label
    data[[nm]] <- f
  }
  
  message(sprintf(
    "  [add_dual_missingness_indicators] processed %d numeric and %d factor cols.",
    length(intersect(numeric_vars, names(data))),
    length(intersect(factor_vars, names(data)))))
  message(sprintf(
    "    Numeric: %d _missA flags, %d _miss97 flags (imputation = '%s').",
    total_missA_numeric, total_miss97_numeric, cfg_pre$numeric_imputation))
  message(sprintf(
    "    Factor: %d general-missing and %d structural-skip values represented through levels; skip retained for %d factors.",
    total_missA_factor, total_miss97_factor, n_factor_skip_retained))
  message(sprintf(
    "    Source-informed exact classifier: %d questionnaire-source/like, %d contextual/other; %d variables had an exact special-code family recognized.",
    n_questionnaire, n_continuous, n_with_codes))
  data
}

# =============================================================================
# OUTCOME FAMILY DISPATCHER (v6)
# =============================================================================
# Each family has a constructor that takes (main_df, wave, family_cfg, outcome_cfg)
# and returns a numeric or integer vector Y of length nrow(main_df), with NA
# for rows where the outcome is not observed at the requested wave.
# construct_outcome is the dispatcher called by build_main_dataset. It
# reads cfg$outcome$family and cfg$outcome$family_member to pick which
# constructor to call, writes the result to main_df[[cfg$analysis$outcome_var]],
# and sets the censoring indicator.

# ---- Placeholder helper: read the Wave-N in-home file when available --------
read_wave_inhome <- function(wave, cfg) {
  path_name <- paste0("wave", wave, "_inhome")
  if (!path_name %in% names(cfg$paths)) {
    stop(sprintf("cfg$paths$%s is not configured.", path_name), call. = FALSE)
  }
  p <- cfg$paths[[path_name]]
  if (is.null(p) || !file.exists(p)) {
    stop(sprintf("Wave %d in-home file not found at: %s", wave, p %||% "<NULL>"), call. = FALSE)
  }
  df <- read_xpt_df(p)
  df
}

# ---- Educational Attainment (nested binary) --------------------------------
# Wave III is attainment-to-date. H3ED5 establishes college graduation;
# H3ED1 values 13-17 or college graduation establish some college; and either
# H3ED2/H3ED3=1 or any higher threshold establishes high-school completion.
# Wave IV uses the verified nested thresholds of H4ED2.
construct_outcome_educational_attainment <- function(main_df, wave, family_cfg,
                                                     outcome_cfg, member, pipeline_cfg = NULL) {
  wave <- as.integer(wave)
  message(sprintf("    [outcome] Educational Attainment, wave %d, member = '%s'.", wave, member))
  src <- family_cfg$sources[[as.character(wave)]]
  if (is.null(src))
    stop(sprintf("EducationalAttainment is not configured for wave %d.", wave), call. = FALSE)
  allowed_members <- c("at_least_hs", "at_least_some_college",
                       "at_least_college_grad")
  if (!member %in% allowed_members)
    stop(sprintf("Unknown EducationalAttainment member: %s", member), call. = FALSE)
  main_df <- join_outcome_fields(
    main_df, wave, unname(src), pipeline_cfg,
    sprintf("Wave-%d education source", wave))
  
  if (identical(wave, 3L)) {
    required_roles <- c("highest_grade", "high_school_equivalency",
                        "high_school_diploma", "college_graduate")
    if (!is.character(src) || any(!required_roles %in% names(src)))
      stop("Wave-III education requires the four named H3ED1/H3ED2/H3ED3/H3ED5 sources.",
           call. = FALSE)
    h1_raw <- main_df[[unname(src["highest_grade"])]]
    h2_raw <- main_df[[unname(src["high_school_equivalency"])]]
    h3_raw <- main_df[[unname(src["high_school_diploma"])]]
    h5_raw <- main_df[[unname(src["college_graduate"])]]
    h1 <- to_numeric_codes(h1_raw); h2 <- to_numeric_codes(h2_raw)
    h3 <- to_numeric_codes(h3_raw); h5 <- to_numeric_codes(h5_raw)
    assert_only_known_codes(h1_raw, c(0:22, 96L, 98L, 99L), "H3ED1")
    assert_only_known_codes(h2_raw, c(0L, 1L, 6L, 8L, 9L), "H3ED2")
    assert_only_known_codes(h3_raw, c(0L, 1L, 6L, 8L, 9L), "H3ED3")
    assert_only_known_codes(h5_raw, c(0L, 1L, 6L, 8L, 9L), "H3ED5")
    
    h1_observed <- is.finite(h1) & !(h1 %in% c(96L, 98L, 99L))
    h2_observed <- is.finite(h2) & !(h2 %in% c(6L, 8L, 9L))
    h3_observed <- is.finite(h3) & !(h3 %in% c(6L, 8L, 9L))
    h5_observed <- is.finite(h5) & !(h5 %in% c(6L, 8L, 9L))
    grade_some_college <- h1_observed & h1 > 12 & h1 < 18
    grade_above_rule <- h1_observed & h1 >= 18
    education_conflict <- grade_above_rule & h5_observed & h5 == 0L
    
    college_grad <- rep(NA_integer_, nrow(main_df))
    college_grad[h5_observed & h5 == 1L] <- 1L
    college_grad[h5_observed & h5 == 0L & !education_conflict] <- 0L
    
    some_college <- rep(NA_integer_, nrow(main_df))
    some_college[grade_some_college | college_grad %in% 1L] <- 1L
    some_college[h5_observed & h5 == 0L & h1_observed & h1 <= 12L] <- 0L
    
    high_school <- rep(NA_integer_, nrow(main_df))
    high_school[(h2_observed & h2 == 1L) |
                  (h3_observed & h3 == 1L) |
                  some_college %in% 1L | college_grad %in% 1L] <- 1L
    high_school[h2_observed & h2 == 0L & h3_observed & h3 == 0L &
                  some_college %in% 0L] <- 0L
    
    # These assignments make nesting explicit even if a lower-threshold source
    # is missing: a verified higher attainment necessarily establishes lower
    # attainment. No lower-threshold value is allowed to overturn it.
    some_college[college_grad %in% 1L] <- 1L
    high_school[some_college %in% 1L | college_grad %in% 1L] <- 1L
    Y <- switch(member,
                at_least_hs = high_school,
                at_least_some_college = some_college,
                at_least_college_grad = college_grad)
    nested_violations <- sum(
      (college_grad == 1L & some_college != 1L) |
        (some_college == 1L & high_school != 1L), na.rm = TRUE)
    audit <- data.frame(
      metric = c("definition", "member", "primary", "n_observed", "n_one",
                 "n_zero", "n_missing", "n_h3ed1_13_to_17",
                 "n_college_grad_establishes_some_college",
                 "n_higher_attainment_establishes_hs",
                 "n_h3ed1_18_to_22_h3ed5_zero_conflict",
                 "n_nested_violations"),
      value = c("Wave III attainment-to-date nested binary", member, "TRUE",
                sum(!is.na(Y)), sum(Y == 1L, na.rm = TRUE),
                sum(Y == 0L, na.rm = TRUE), sum(is.na(Y)),
                sum(grade_some_college), sum(college_grad == 1L, na.rm = TRUE),
                sum(some_college == 1L | college_grad == 1L, na.rm = TRUE),
                sum(education_conflict), nested_violations),
      stringsAsFactors = FALSE)
  } else if (identical(wave, 4L)) {
    if (!is.character(src) || length(src) != 1L || !identical(unname(src), "H4ED2"))
      stop("Wave-IV education requires H4ED2 as its sole source.", call. = FALSE)
    raw_source <- main_df[[unname(src)]]
    raw <- to_numeric_codes(raw_source)
    assert_only_known_codes(raw_source, c(0:13, 96L, 98L), "H4ED2")
    observed <- is.finite(raw) & raw %in% 0:13
    threshold <- switch(member,
                        at_least_hs = 3L,
                        at_least_some_college = 6L,
                        at_least_college_grad = 7L)
    Y <- rep(NA_integer_, nrow(main_df))
    Y[observed] <- as.integer(raw[observed] >= threshold)
    audit <- data.frame(
      metric = c("definition", "member", "primary", "source", "threshold",
                 "n_observed", "n_one", "n_zero", "n_missing",
                 "n_nested_violations"),
      value = c("Wave IV H4ED2 nested binary", member, "TRUE", "H4ED2",
                threshold, sum(!is.na(Y)), sum(Y == 1L, na.rm = TRUE),
                sum(Y == 0L, na.rm = TRUE), sum(is.na(Y)), 0L),
      stringsAsFactors = FALSE)
  } else {
    stop("EducationalAttainment is production-configured only for waves III and IV.",
         call. = FALSE)
  }
  if (!any(!is.na(Y)))
    stop("EducationalAttainment constructor produced no observed outcomes.", call. = FALSE)
  message(sprintf("    [outcome] Constructed %d observed, %d missing. Prevalence: %.1f%%.",
                  sum(!is.na(Y)), sum(is.na(Y)), 100 * mean(Y, na.rm = TRUE)))
  list(Y = Y, audit = audit,
       support = list(natural_lower = 0, natural_upper = 1,
                      lower_rule = "fixed_binary", upper_rule = "fixed_binary"))
}

# ---- Labor Force Participation (binary) -----------------------------------
join_outcome_fields <- function(main_df, wave, vars, pipeline_cfg, label) {
  vars <- unique(as.character(vars))
  vars <- vars[!is.na(vars) & nzchar(vars)]
  need <- setdiff(vars, names(main_df))
  if (!length(need)) return(main_df)
  if (is.null(pipeline_cfg))
    stop(label, " requires the full pipeline configuration to read its source file.", call. = FALSE)
  inhome <- read_wave_inhome(wave, pipeline_cfg)
  id_var <- pipeline_cfg$analysis$id_var
  assert_required_columns(inhome, c(id_var, need), sprintf("wave%d inhome", wave))
  left_join_unique(
    main_df, inhome %>% dplyr::select(dplyr::all_of(c(id_var, need))), id_var,
    x_label = "main_df", y_label = label)
}

assert_only_known_codes <- function(x, known, variable, allow_native_missing = TRUE) {
  z <- to_numeric_codes(x)
  native <- character_native_missing_mask(x)
  bad <- is.finite(z) & !(z %in% known)
  if (any(bad))
    stop(sprintf("%s contains unmapped finite code(s): %s.", variable,
                 paste(head(sort(unique(z[bad])), 20L), collapse = ", ")), call. = FALSE)
  if (!isTRUE(allow_native_missing) && any(native))
    stop(variable, " contains native missing values but none are permitted.", call. = FALSE)
  invisible(z)
}

construct_outcome_labor_force_participation <- function(main_df, wave, family_cfg,
                                                        outcome_cfg, member, pipeline_cfg = NULL) {
  wave <- as.integer(wave)
  if (!identical(wave, 4L))
    stop("LaborForceParticipation is production-configured only for Wave IV.",
         call. = FALSE)
  message(sprintf("    [outcome] Labor Force Participation, wave %d.", wave))
  src <- family_cfg$sources[[as.character(wave)]]
  if (is.null(src)) stop(sprintf("LaborForceParticipation is not configured for wave %d.", wave), call. = FALSE)
  main_df <- join_outcome_fields(main_df, wave, unname(src), pipeline_cfg,
                                 sprintf("Wave-%d LFP source", wave))
  Y <- rep(NA_integer_, nrow(main_df))
  
  if (wave == 3L) {
    cc <- family_cfg$wave3_codes
    h7 <- to_numeric_codes(main_df[[unname(src["current_work"])]])
    known <- unique(c(cc$work_yes, cc$work_no, cc$missing))
    assert_only_known_codes(main_df[[unname(src["current_work"])]], known, "H3LM7")
    Y[h7 == cc$work_yes] <- 1L
    Y[h7 == cc$work_no] <- 0L
    audit <- data.frame(
      metric = c("definition", "n_observed", "n_one", "n_zero", "n_missing",
                 "note"),
      value = c("employment_10plus_proxy", sum(!is.na(Y)), sum(Y == 1L, na.rm = TRUE),
                sum(Y == 0L, na.rm = TRUE), sum(is.na(Y)),
                "Wave III cannot distinguish unemployed job-seekers from other nonworkers with this verified item"),
      stringsAsFactors = FALSE)
  } else if (wave == 4L) {
    cc <- family_cfg$wave4_codes
    h6 <- to_numeric_codes(main_df[[unname(src["first_job_current"])]])
    h11 <- to_numeric_codes(main_df[[unname(src["current_work"])]])
    h14 <- to_numeric_codes(main_df[[unname(src["current_status"])]])
    assert_only_known_codes(main_df[[unname(src["first_job_current"])]],
                            unique(c(0L, cc$first_job_yes, cc$lm6_missing)), "H4LM6")
    assert_only_known_codes(main_df[[unname(src["current_work"])]],
                            unique(c(cc$current_work_no, cc$current_work_yes, cc$lm11_missing)), "H4LM11")
    assert_only_known_codes(main_df[[unname(src["current_status"])]],
                            unique(c(1:10, cc$lm14_missing)), "H4LM14")
    # Current employment can be established upstream by H4LM6=1, which
    # legitimately skips H4LM11. Otherwise H4LM11=1 establishes employment.
    Y[h6 == cc$first_job_yes | h11 == cc$current_work_yes] <- 1L
    idx <- is.na(Y) & h11 == cc$current_work_no
    Y[idx & h14 %in% cc$in_labor_force_status] <- 1L
    Y[idx & h14 %in% cc$out_labor_force_status] <- 0L
    audit <- data.frame(
      metric = c("definition", "n_observed", "n_one", "n_zero", "n_missing",
                 "n_h4lm6_employed", "n_h4lm11_employed",
                 "n_status_in_lf", "n_status_out_lf", "n_status_other_unresolved"),
      value = c("route_aware_lfp", sum(!is.na(Y)), sum(Y == 1L, na.rm = TRUE),
                sum(Y == 0L, na.rm = TRUE), sum(is.na(Y)),
                sum(h6 == cc$first_job_yes, na.rm = TRUE),
                sum(h11 == cc$current_work_yes, na.rm = TRUE),
                sum(h11 == cc$current_work_no & h14 %in% cc$in_labor_force_status, na.rm = TRUE),
                sum(h11 == cc$current_work_no & h14 %in% cc$out_labor_force_status, na.rm = TRUE),
                sum(h11 == cc$current_work_no & h14 == cc$unresolved_status, na.rm = TRUE)),
      stringsAsFactors = FALSE)
  } else stop("LaborForceParticipation is production-configured only for Wave IV.", call. = FALSE)
  
  if (!any(!is.na(Y))) stop("LaborForceParticipation constructor produced no observed outcomes.", call. = FALSE)
  message(sprintf("    [outcome] LFP observed=%d, one=%d, zero=%d, missing=%d.",
                  sum(!is.na(Y)), sum(Y == 1L, na.rm = TRUE), sum(Y == 0L, na.rm = TRUE), sum(is.na(Y))))
  list(Y = Y, audit = audit,
       support = list(natural_lower = 0, natural_upper = 1,
                      lower_rule = "fixed_binary", upper_rule = "fixed_binary"))
}

# ---- Hours Worked (continuous) ---------------------------------------------
construct_outcome_hours_worked <- function(main_df, wave, family_cfg, outcome_cfg,
                                           member, pipeline_cfg = NULL) {
  wave <- as.integer(wave)
  if (!identical(wave, 4L))
    stop("HoursWorked is production-configured only for Wave IV.", call. = FALSE)
  message(sprintf("    [outcome] Hours Worked, wave %d.", wave))
  src <- family_cfg$sources[[as.character(wave)]]
  if (is.null(src)) stop(sprintf("HoursWorked is not configured for wave %d.", wave), call. = FALSE)
  main_df <- join_outcome_fields(main_df, wave, unname(src), pipeline_cfg,
                                 sprintf("Wave-%d hours source", wave))
  cap <- as.numeric(family_cfg$cap_hours %||% 120)
  if (!is.finite(cap) || cap <= 0) stop("HoursWorked cap_hours must be positive and finite.", call. = FALSE)
  Y_uncapped <- rep(NA_real_, nrow(main_df))
  
  if (wave == 3L) {
    cc <- family_cfg$wave3_codes
    h7 <- to_numeric_codes(main_df[[unname(src["current_work"])]])
    h16 <- to_numeric_codes(main_df[[unname(src["main_job_hours"])]])
    assert_only_known_codes(main_df[[unname(src["current_work"])]],
                            unique(c(cc$work_yes, cc$work_no, cc$work_missing)), "H3LM7")
    observed_min <- as.numeric(cc$hours_observed_min %||% cc$hours_valid_min)
    known_h <- c(seq(observed_min, cc$hours_valid_max), cc$hours_missing)
    assert_only_known_codes(main_df[[unname(src["main_job_hours"])]], known_h, "H3LM16")
    Y_uncapped[h7 == cc$work_no] <- 0
    worker <- h7 == cc$work_yes
    valid_hours <- is.finite(h16) & h16 >= cc$hours_valid_min & h16 <= cc$hours_valid_max
    inconsistent_low <- worker & is.finite(h16) &
      h16 >= observed_min & h16 < cc$hours_valid_min
    Y_uncapped[worker & valid_hours] <- h16[worker & valid_hours]
    route <- ifelse(h7 == cc$work_no, "not_working_zero",
                    ifelse(worker & valid_hours, "current_main_job_hours",
                           ifelse(inconsistent_low, "worker_hours_below_10_unresolved", "missing")))
    n_low <- sum(inconsistent_low, na.rm = TRUE)
  } else if (wave == 4L) {
    cc <- family_cfg$wave4_codes
    h6 <- to_numeric_codes(main_df[[unname(src["first_job_current"])]])
    h11 <- to_numeric_codes(main_df[[unname(src["current_work"])]])
    h12 <- to_numeric_codes(main_df[[unname(src["current_jobs"])]])
    h13 <- to_numeric_codes(main_df[[unname(src["total_hours"])]])
    h19 <- to_numeric_codes(main_df[[unname(src["primary_job_hours"])]])
    assert_only_known_codes(main_df[[unname(src["first_job_current"])]], c(0L,1L,6L,7L), "H4LM6")
    assert_only_known_codes(main_df[[unname(src["current_work"])]], c(0L,1L,5L,6L,7L), "H4LM11")
    assert_only_known_codes(main_df[[unname(src["current_jobs"])]],
                            unique(c(cc$current_jobs_valid, cc$current_jobs_missing)), "H4LM12")
    assert_only_known_codes(main_df[[unname(src["total_hours"])]],
                            unique(c(seq(cc$total_hours_valid_min, cc$total_hours_valid_max), cc$total_hours_missing)), "H4LM13")
    assert_only_known_codes(main_df[[unname(src["primary_job_hours"])]],
                            unique(c(seq(cc$primary_hours_valid_min, cc$primary_hours_valid_max), cc$primary_hours_missing)), "H4LM19")
    # Wave IV Section 11, pp. 3 and 6: these questions screen jobs >=10 h/week.
    # Zero means no qualifying current job, not necessarily no paid activity.
    # An unknown upstream answer must not erase an explicit current-work answer.
    # https://addhealth.cpc.unc.edu/wp-content/uploads/docs/data/codebooks/Wave-IV-In-Home-Interview-Data.zip
    working <- h6 %in% cc$first_job_yes | h11 %in% cc$current_work_yes
    nonworking <- !working & h11 %in% cc$current_work_no
    Y_uncapped[nonworking] <- 0
    total_route <- working & h12 %in% cc$current_jobs_total_hours_route
    one <- working & h12 %in% 1L
    valid_total <- is.finite(h13) & h13 >= cc$total_hours_valid_min & h13 <= cc$total_hours_valid_max
    valid_primary <- is.finite(h19) & h19 >= cc$primary_hours_valid_min & h19 <= cc$primary_hours_valid_max
    Y_uncapped[total_route & valid_total] <- h13[total_route & valid_total]
    # Deliberately no H4LM19 fallback for respondents routed to H4LM13 with a
    # missing total: primary-job hours would understate total current weekly hours.
    # H4LM12=98 (unknown number of current jobs) is explicitly routed to H4LM13
    # by the Wave-IV questionnaire and therefore uses a valid total if reported.
    Y_uncapped[one & valid_primary] <- h19[one & valid_primary]
    route <- ifelse(nonworking, "not_working_zero",
                    ifelse(total_route & valid_total, "multiple_or_unknown_jobs_total_h4lm13",
                           ifelse(one & valid_primary, "one_job_h4lm19", "missing")))
    n_low <- 0L
  } else stop("HoursWorked is production-configured only for Wave IV.", call. = FALSE)
  
  route[is.na(route)] <- "missing"
  if (length(route) != nrow(main_df) ||
      !identical(route == "missing", !is.finite(Y_uncapped)))
    stop("HoursWorked outcome and route missingness do not reconcile.", call. = FALSE)
  Y <- Y_uncapped
  Y[is.finite(Y)] <- pmin(Y[is.finite(Y)], cap)
  n_capped <- sum(is.finite(Y_uncapped) & Y_uncapped > cap)
  if (any(is.finite(Y) & (Y < 0 | Y > cap)))
    stop("HoursWorked escaped the configured [0, cap] support.", call. = FALSE)
  audit <- data.frame(
    metric = c("definition", "cap_hours", "n_observed", "n_missing", "n_zero",
               "n_capped", "n_wave3_worker_hours_below_10",
               "n_route_not_working_zero", "n_route_primary_or_main_job",
               "n_route_multiple_jobs_total", "n_route_worker_hours_below_10_unresolved",
               "n_route_missing"),
    value = c("unconditional_current_weekly_hours_in_10plus_jobs", cap, sum(is.finite(Y)), sum(!is.finite(Y)),
              sum(Y == 0, na.rm = TRUE), n_capped, n_low,
              sum(route == "not_working_zero", na.rm = TRUE),
              sum(route %in% c("current_main_job_hours", "one_job_h4lm19"), na.rm = TRUE),
              sum(route == "multiple_or_unknown_jobs_total_h4lm13", na.rm = TRUE),
              sum(route == "worker_hours_below_10_unresolved", na.rm = TRUE),
              sum(route == "missing", na.rm = TRUE)),
    stringsAsFactors = FALSE)
  message(sprintf("    [outcome] Hours observed=%d, zero=%d, missing=%d, capped=%d; range=[%s,%s].",
                  sum(is.finite(Y)), sum(Y == 0, na.rm = TRUE), sum(!is.finite(Y)), n_capped,
                  ifelse(any(is.finite(Y)), format(min(Y, na.rm=TRUE)), "NA"),
                  ifelse(any(is.finite(Y)), format(max(Y, na.rm=TRUE)), "NA")))
  list(Y = Y, audit = audit, uncapped = Y_uncapped,
       support = list(natural_lower = 0, natural_upper = cap,
                      lower_rule = "natural", upper_rule = "fixed"))
}

# Backward-compatible function name used by legacy launch scripts.
construct_outcome_usual_hours <- function(main_df, wave, family_cfg, outcome_cfg, member, pipeline_cfg = NULL) {
  stop("UsualHours is hard-blocked; use the verified Wave-IV HoursWorked outcome.",
       call. = FALSE)
}

# ---- Compensation (continuous; log-transformed when configured) -----------
construct_outcome_compensation <- function(main_df, wave, family_cfg, outcome_cfg, member, pipeline_cfg = NULL) {
  wave <- as.integer(wave)
  if (!identical(wave, 4L))
    stop("Compensation is production-configured only for Wave IV.", call. = FALSE)
  message(sprintf("    [outcome] Compensation, wave %d.", wave))
  src <- family_cfg$sources[[as.character(wave)]]
  if (is.null(src)) {
    warning(sprintf("Compensation source for wave %d is not defined.", wave))
    return(rep(NA_real_, nrow(main_df)))
  }
  if (is.list(src)) {
    exact_v <- src$exact_var; brack_v <- src$bracket_var
  } else {
    stop("Compensation source must be a list with exact_var and bracket_var.", call. = FALSE)
  }
  # Join in the two source variables if not already present
  need <- setdiff(c(exact_v, brack_v), names(main_df))
  if (length(need) > 0L) {
    if (is.null(pipeline_cfg)) stop("Compensation constructor requires the full pipeline configuration to read its source file.", call. = FALSE)
    inhome <- read_wave_inhome(wave, pipeline_cfg)
    id_var <- pipeline_cfg$analysis$id_var
    assert_required_columns(inhome, c(id_var, need), sprintf("wave%d inhome", wave))
    main_df <- left_join_unique(
      main_df, inhome %>% dplyr::select(dplyr::all_of(c(id_var, need))), id_var,
      x_label = "main_df", y_label = sprintf("wave%d compensation source", wave))
  }
  local_cfg <- list(
    exact_valid_min = family_cfg$exact_valid_min,
    exact_valid_max = family_cfg$exact_valid_max,
    exact_missing_codes = family_cfg$exact_missing_codes,
    bracket_valid_codes = family_cfg$bracket_valid_codes,
    bracket_missing_codes = family_cfg$bracket_missing_codes,
    bracket_map = family_cfg$bracket_map
  )
  comp <- compute_earnings(main_df[[exact_v]], main_df[[brack_v]], local_cfg)
  exact_only <- isTRUE(outcome_cfg$compensation_exact_only %||% FALSE)
  if (exact_only) {
    earnings <- ifelse(comp$source == "exact", comp$earnings, NA_real_)
    source_used <- ifelse(comp$source == "exact", "exact", "missing_exact_only")
  } else {
    earnings <- comp$earnings
    source_used <- comp$source
  }
  transform <- tolower(outcome_cfg$compensation_transform %||% "identity")
  if (identical(transform, "identity")) {
    Y <- earnings
    transform_label <- "earnings"
    natural_lower <- family_cfg$natural_lower_bound %||% 0
  } else if (identical(transform, "log1p")) {
    Y <- log1p(earnings)
    transform_label <- "log1p(earnings)"
    natural_lower <- 0
  } else if (identical(transform, "asinh")) {
    scale_v <- as.numeric(outcome_cfg$compensation_asinh_scale %||% 1000)
    if (!is.finite(scale_v) || scale_v <= 0)
      stop("compensation_asinh_scale must be positive and finite.", call. = FALSE)
    Y <- asinh(earnings / scale_v)
    transform_label <- sprintf("asinh(earnings/%g)", scale_v)
    natural_lower <- 0
  } else {
    stop("Unsupported compensation_transform: ", transform, call. = FALSE)
  }
  audit_extra <- data.frame(
    metric = c("compensation_exact_only", "n_observed_after_exact_only_rule",
               "compensation_transform"),
    value = c(as.character(exact_only), as.character(sum(is.finite(earnings))), transform),
    stringsAsFactors = FALSE)
  audit_out <- rbind(
    base::transform(comp$audit, value = as.character(value)),
    audit_extra)
  message(sprintf("    [outcome] Constructed %d observed, %d missing. %s range: [%s, %s].",
                  sum(!is.na(Y)), sum(is.na(Y)), transform_label,
                  ifelse(any(!is.na(Y)), sprintf("%.2f", min(Y, na.rm = TRUE)), "NA"),
                  ifelse(any(!is.na(Y)), sprintf("%.2f", max(Y, na.rm = TRUE)), "NA")))
  list(
    Y = Y,
    source = source_used,
    audit = audit_out,
    raw = list(exact = comp$exact, bracket = comp$bracket),
    support = list(
      natural_lower = natural_lower,
      natural_upper = if (identical(transform, "identity"))
        family_cfg$natural_upper_bound %||% Inf else Inf,
      lower_rule = "natural",
      upper_rule = family_cfg$upper_bound_rule %||% "weighted_observed_quantile",
      transformation = transform,
      exact_only = exact_only)
  )
}

# ---- Health Status (binary) -----------------------------------------------
# Add Health self-rated health uses 1=Excellent through 5=Poor. At least good
# is 1 for 1-3 and 0 for 4-5; refusal/DK/nonresponse codes remain missing.
construct_outcome_health_status <- function(main_df, wave, family_cfg, outcome_cfg, member, pipeline_cfg = NULL) {
  wave <- as.integer(wave)
  message(sprintf("    [outcome] Health Status, wave %d, member = '%s'.", wave, member))
  src <- family_cfg$sources[[as.character(wave)]]
  if (!wave %in% c(3L, 4L) || is.null(src))
    stop(sprintf("HealthStatus is not configured for wave %d.", wave), call. = FALSE)
  if (!identical(member, "at_least_good"))
    stop(sprintf("Unknown HealthStatus member: %s", member), call. = FALSE)
  main_df <- join_outcome_fields(
    main_df, wave, unname(src), pipeline_cfg,
    sprintf("Wave-%d health-status source", wave))
  raw_source <- main_df[[unname(src)]]
  raw <- to_numeric_codes(raw_source)
  assert_only_known_codes(raw_source, c(1:5, 96L, 98L, 99L), paste0("H", wave, "GH1"))
  observed <- is.finite(raw) & raw %in% 1:5
  Y <- rep(NA_integer_, nrow(main_df))
  Y[observed] <- as.integer(raw[observed] %in% 1:3)
  if (!any(!is.na(Y)))
    stop("HealthStatus constructor produced no observed outcomes.", call. = FALSE)
  audit <- data.frame(
    metric = c("definition", "member", "primary", "source", "n_observed",
               "n_one_at_least_good", "n_zero_fair_or_poor", "n_missing"),
    value = c("At least good self-rated health (1-3 vs 4-5)", member, "TRUE",
              unname(src), sum(!is.na(Y)), sum(Y == 1L, na.rm = TRUE),
              sum(Y == 0L, na.rm = TRUE), sum(is.na(Y))),
    stringsAsFactors = FALSE)
  message(sprintf("    [outcome] Constructed %d observed, %d missing. Prevalence: %.1f%%.",
                  sum(!is.na(Y)), sum(is.na(Y)), 100 * mean(Y, na.rm = TRUE)))
  list(Y = Y, audit = audit,
       support = list(natural_lower = 0, natural_upper = 1,
                      lower_rule = "fixed_binary", upper_rule = "fixed_binary"))
}

# ---- Mental Health (PLACEHOLDER) ------------------------------------------
construct_outcome_mental_health <- function(main_df, wave, family_cfg, outcome_cfg, member, pipeline_cfg = NULL) {
  message(sprintf("    [outcome] Mental Health, wave %d. [PLACEHOLDER]", wave))
  rep(NA_real_, nrow(main_df))
}

# ---- Substance Use (PLACEHOLDER) ------------------------------------------
construct_outcome_substance_use <- function(main_df, wave, family_cfg, outcome_cfg, member, pipeline_cfg = NULL) {
  message(sprintf("    [outcome] Substance Use, wave %d. [PLACEHOLDER]", wave))
  rep(NA_real_, nrow(main_df))
}

# ---- Pass-through (negative-control / placebo) outcome --------------------
# Uses a PRE-EXISTING numeric column of the built dataset directly as Y, WITHOUT
# running any headline constructor. This is the correct mechanism for a
# negative-control outcome: it swaps the outcome FAMILY so the dispatcher does
# not build the headline outcome and relabel it (setting only analysis$outcome_var
# would do exactly that -- construct_outcome dispatches on cfg$outcome$family, and
# build_main_dataset writes the constructed Y into whatever analysis$outcome_var
# names). The named column must already be present in the built dataset; this
# constructor never fabricates, joins, or transforms it (no log_transform is
# applied here -- set cfg$outcome$log_transform = FALSE for a raw column). The
# downstream [0,1] bounding is computed from this column's own observed values,
# so it adapts automatically; set cfg$analysis$outcome_type ("continuous" or
# "binary") to match the column. Fails loud if the column is absent or non-numeric.
construct_outcome_pass_through <- function(main_df, wave, family_cfg, outcome_cfg, member, pipeline_cfg = NULL) {
  src <- family_cfg$source_var
  if (is.null(src) || !is.character(src) || length(src) != 1L || !nzchar(src))
    stop("PassThrough outcome: cfg$outcome$families$PassThrough$source_var must be a single existing column name.", call. = FALSE)
  if (!src %in% names(main_df))
    stop(sprintf("PassThrough outcome: source column '%s' is not present in the built dataset. Add it to the covariate read or pick a present column.", src), call. = FALSE)
  raw <- main_df[[src]]
  raw_chr <- trimws(as.character(raw))
  raw_observed <- !is.na(raw) & !is.na(raw_chr) & raw_chr != ""
  Y <- to_num(raw)
  bad_numeric <- raw_observed & !is.finite(Y)
  if (any(bad_numeric)) {
    examples <- unique(raw_chr[bad_numeric])
    examples <- examples[seq_len(min(length(examples), 5L))]
    stop(sprintf(
      "PassThrough outcome column '%s' contains %d observed nonnumeric value(s) (examples: %s).",
      src, sum(bad_numeric), paste(examples, collapse = ", ")), call. = FALSE)
  }
  if (all(!is.finite(Y)))
    stop(sprintf("PassThrough outcome column '%s' has no finite numeric values.", src), call. = FALSE)
  Y[!is.finite(Y)] <- NA_real_
  message(sprintf("    [outcome] PassThrough negative-control column '%s', wave %d: %d observed, %d missing.",
                  src, wave, sum(!is.na(Y)), sum(is.na(Y))))
  Y
}

construct_outcome <- function(main_df, cfg) {
  fam_name <- cfg$outcome$family
  wave     <- cfg$outcome$current_wave %||% cfg$outcome$waves
  if (length(wave) != 1L || !is.numeric(wave))
    stop("construct_outcome(): cfg$outcome$current_wave must be a single integer.", call. = FALSE)
  wave <- as.integer(wave)
  message(sprintf("  [outcome dispatcher] family = '%s', wave = %d.", fam_name, wave))
  fam_cfg <- cfg$outcome$families[[fam_name]]
  if (is.null(fam_cfg))
    stop(sprintf("Unknown outcome family '%s' (not in cfg$outcome$families).", fam_name), call. = FALSE)
  supported <- supported_outcome_waves(fam_name)
  if (!length(supported) || !wave %in% supported)
    stop(sprintf(
      "Outcome dispatcher hard-blocked family='%s', wave=%d; supported wave(s): %s.",
      fam_name, wave,
      if (length(supported)) paste(supported, collapse = ", ") else "none"),
      call. = FALSE)
  if (!is_verified_outcome_spec(cfg, fam_name, wave) &&
      !isTRUE(cfg$safety$allow_unverified_outcome_specs %||% FALSE)) {
    stop(sprintf(
      paste0("Outcome dispatcher blocked an unverified specification: family='%s', wave=%d. ",
             "Verify the constructor against the codebook or deliberately set ",
             "cfg$safety$allow_unverified_outcome_specs=TRUE."),
      fam_name, wave), call. = FALSE)
  }
  member <- cfg$outcome$family_member
  if (identical(fam_cfg$type, "binary_nested") && is.null(member)) {
    member <- names(fam_cfg$members)[length(fam_cfg$members)]
    message(sprintf("  [outcome dispatcher] No family_member set; defaulting to highest threshold '%s'.", member))
  }
  outcome_result <- switch(fam_name,
                           EducationalAttainment   = construct_outcome_educational_attainment(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           LaborForceParticipation = construct_outcome_labor_force_participation(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           HoursWorked             = construct_outcome_hours_worked(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           UsualHours              = construct_outcome_usual_hours(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           Compensation            = construct_outcome_compensation(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           HealthStatus            = construct_outcome_health_status(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           MentalHealth            = construct_outcome_mental_health(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           SubstanceUse            = construct_outcome_substance_use(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           PassThrough             = construct_outcome_pass_through(main_df, wave, fam_cfg, cfg$outcome, member, cfg),
                           stop(sprintf("Unknown outcome family '%s'.", fam_name), call. = FALSE))
  if (is.list(outcome_result) && !is.null(outcome_result$Y)) {
    Y <- outcome_result$Y
  } else {
    Y <- outcome_result
    outcome_result <- list(Y = Y)
  }
  if (isTRUE(cfg$outcome$stop_on_all_missing_outcome) && !isTRUE(cfg$safety$allow_placeholder_outcomes %||% FALSE) && all(is.na(Y))) {
    stop(sprintf(
      "Outcome constructor for family '%s' wave %d returned all missing values. This usually means the selected outcome family is still a placeholder or the configured source variables are unavailable.",
      fam_name, wave), call. = FALSE)
  }
  # The constructor may have left-joined source columns into main_df via a
  # local copy; re-attach them by re-reading here would duplicate work. We
  # assume the return vector Y is aligned row-for-row with main_df, which it
  # is because dplyr::left_join preserves row order for existing keys and the
  # constructors do not reorder.
  outcome_result$fam_name <- fam_name
  outcome_result$wave <- wave
  outcome_result$member <- member
  outcome_result
}

# hard-coded transform of H1GH50 (usual bedtime). H1GH50 is stored as
# a 12-hour clock STRING ("HH:MMA"/"HH:MMP", hours 00-12, minutes 00-59) with
# string sentinels "999996"/"999998"/"999999". It is parsed to minutes-since-
# midnight (AM 12->0, PM 12->12, PM h->h+12; hour 00 treated as 12 on the
# clock face) and REPLACED by H1GH50__tsin / H1GH50__tcos = sin/cos of the
# 24h angle, preserving the midnight wraparound. Sentinel and unparseable
# values become NA in both columns and are handled by the existing
# missingness machinery. The transform is gated by transform_time_variables.
transform_time_variables_in_df <- function(df, cfg) {
  if (!isTRUE(cfg$analysis$transform_time_variables %||% FALSE)) return(df)
  v <- "H1GH50"
  if (!(v %in% names(df))) {
    msg("  [time] H1GH50 not present; nothing to transform.", cfg = cfg)
    return(df)
  }
  raw <- trimws(as.character(df[[v]]))                  # column is character
  sentinels <- c("999996", "999998", "999999")          # refused / DK / N/A
  is_sent   <- raw %in% sentinels | is.na(raw) | raw == ""
  # Parse "HH:MM" + A/P. Hours 00-12 are all accepted (this encoding uses 00),
  # minutes 00-59, suffix A or P (case-insensitive). The suffix may be followed
  # by an optional "M"/"m" ("AM"/"PM") and preceded by optional whitespace, to
  # absorb extract-to-extract variation in how the meridiem is coded.
  m <- regmatches(raw, regexec("^([0-9]{1,2}):([0-5][0-9])\\s*([AaPp])[Mm]?$", raw))
  hour12 <- rep(NA_real_, length(raw))
  minute <- rep(NA_real_, length(raw))
  ampm   <- rep(NA_character_, length(raw))
  for (i in seq_along(m)) {
    g <- m[[i]]
    if (length(g) == 4L) {
      hour12[i] <- as.numeric(g[2]); minute[i] <- as.numeric(g[3])
      ampm[i]   <- toupper(g[4])
    }
  }
  # Treat hour 00 as 12 on the 12-hour face (same clock position) so the
  # AM/PM rule below applies uniformly.
  hour12[is.finite(hour12) & hour12 == 0] <- 12
  parsed_ok <- !is.na(hour12) & !is.na(minute) & !is.na(ampm) &
    hour12 >= 1 & hour12 <= 12 & !is_sent
  # 12h -> 24h: AM 12 -> 0, AM h -> h ; PM 12 -> 12, PM h -> h+12.
  hour24 <- ifelse(ampm == "A",
                   ifelse(hour12 == 12, 0, hour12),
                   ifelse(hour12 == 12, 12, hour12 + 12))
  minutes <- ifelse(parsed_ok, hour24 * 60 + minute, NA_real_)
  # Cyclical encoding preserves the midnight wraparound (bedtimes cluster on
  # both sides of midnight).
  ang <- 2 * pi * minutes / 1440
  df[[paste0(v, "__tsin")]] <- sin(ang)
  df[[paste0(v, "__tcos")]] <- cos(ang)
  df[[v]] <- NULL
  msg(sprintf("  [time] H1GH50 (12h A/P) -> sin/cos: %d parsed, %d sentinel, %d UNPARSEABLE of %d.",
              sum(parsed_ok), sum(is_sent), sum(!parsed_ok & !is_sent), length(raw)), cfg = cfg)
  df
}

# =============================================================================
# Wave I date items recoded as elapsed time before the interview.
# -----------------------------------------------------------------------------
# Raw month/day/year fields enter screening as unordered categories, where a month
# mostly tracks the interview month and a year mostly tracks birth cohort. Each date set
# that can be expressed as elapsed time before the Wave I interview is converted here
# (months; days for the last menstrual period) and its raw fields are removed from the
# candidate pool (analysis$extra_exclude_from_candidates). Birth month/year are excluded
# without conversion (their only sensible coding is age, already in the forced Age_W1).
# The parent union grids PA41_/PA46_/PA51_ (calendar years 1995 back to 1977, i.e. years
# before the 1995 interview) are already elapsed-time coded and are unchanged.
# The derived variables are ordinary candidates (never forced) with native missingness:
# no event / not asked / invalid date = NA, handled like every other skip pattern.
# =============================================================================

# Wave I interview date used as the reference for Age_W1 and the elapsed-time variables.
# The public Wave I codebook documents 11 interviews whose date was recorded as January
# 1994 or 1995 because the laptop clock was not set; in-home fieldwork ran April to
# December 1995. Dates outside causal_governance$wave1_fieldwork_window are replaced by the
# median in-window interview date ("median_fieldwork"); "keep" restores the old behaviour.
# Guard: if more than max_replaced dates fall outside the window, the window (not the
# data) is presumed wrong, nothing is replaced and a warning is issued.
# fill_date: NULL computes the median from these dates; a supplied Date (computed once on the
# full Wave I cohort, as for Age_W1) is used instead, and a supplied NA replaces nothing.
wave1_reference_interview_date <- function(iy, im, id, opts = list(), fill_date = NULL) {
  iy <- to_numeric_codes(iy); im <- to_numeric_codes(im); id <- to_numeric_codes(id)
  iy4 <- ifelse(is.finite(iy) & iy >= 94 & iy <= 95, iy + 1900, iy)
  ok <- is.finite(iy4) & iy4 %in% 1994:1995 & im %in% 1:12 & id %in% 1:31
  d <- as.Date(ifelse(ok, sprintf("%04d-%02d-%02d", as.integer(iy4), as.integer(im),
                                  as.integer(id)), NA_character_), format = "%Y-%m-%d")
  rule <- as.character(opts$wave1_interview_date_error_rule %||% "median_fieldwork")
  if (length(rule) != 1L || !rule %in% c("median_fieldwork", "keep"))
    stop("causal_governance$wave1_interview_date_error_rule must be \"median_fieldwork\" or \"keep\".",
         call. = FALSE)
  win <- as.Date(as.character(opts$wave1_fieldwork_window %||% c("1995-04-01", "1995-12-31")),
                 format = "%Y-%m-%d")
  max_rep <- as.integer(opts$wave1_interview_date_max_replaced %||% 50L)
  if (length(win) != 2L || anyNA(win) || win[1L] > win[2L])
    stop("causal_governance$wave1_fieldwork_window must be two ISO dates in order.", call. = FALSE)
  outside <- !is.na(d) & (d < win[1L] | d > win[2L])
  replaced <- rep(FALSE, length(d))
  fill <- as.Date(NA)
  if (identical(rule, "median_fieldwork")) {
    if (!is.null(fill_date)) {
      fill <- as.Date(fill_date)[1L]
    } else if (any(outside)) {
      inside <- as.numeric(d[!is.na(d) & !outside])
      if (!length(inside)) {
        warning("No Wave I interview dates fall inside the fieldwork window; dates kept as recorded.",
                call. = FALSE)
      } else if (sum(outside) > max_rep) {
        warning(sprintf(paste0("%d Wave I interview dates fall outside the fieldwork window ",
                               "(more than %d); the window is presumed wrong and dates are kept as recorded."),
                        sum(outside), max_rep), call. = FALSE)
      } else {
        fill <- as.Date(round(stats::median(inside)), origin = "1970-01-01")
      }
    }
    if (!is.na(fill) && any(outside)) {
      d[outside] <- fill
      replaced <- outside
    }
  }
  list(date = d, outside_window = outside, replaced = replaced, fill_date = fill)
}

# Specification of the 54 derived variables (Appendix A of the final-run memo).
wave1_date_elapsed_specs <- function() {
  one <- function(name, y = NULL, m = NULL, d = NULL, yfb = NULL, type = "months", event)
    list(name = name, y = y, m = m, d = d, yfb = yfb, type = type, event = event)
  sp <- list(
    one("EL_H1GI13", "H1GI13Y", "H1GI13M", event = "first moved to the United States"),
    one("EL_H1GI16", "H1GI16Y", "H1GI16M", event = "first marriage"),
    one("EL_H1CO2", "H1CO2Y", "H1CO2M", event = "first sexual intercourse"),
    one("EL_H1CO5", "H1CO5Y", "H1CO5M", event = "most recent sexual intercourse"),
    one("EL_H1CO14", "H1CO14Y", "H1CO14M", event = "first regular birth-control pill use"),
    one("EL_H1TO6", "H1TO6Y", "H1TO6M", event = "quit smoking cigarettes"),
    one("EL_H1FV14", "H1FV14Y", "H1FV14M", event = "most recent fight injury treated (0 = never, a skip)"),
    one("EL_H1FP5", m = "H1FP5M", d = "H1FP5D", type = "lmp_days",
        event = "start of most recent menstrual period (days; year inferred)"),
    one("EL_H1FP9", "H1FP9Y", "H1FP9M", event = "start of most recent pregnancy"))
  for (k in 1:5) sp <- c(sp, list(
    one(paste0("EL_H1FP11_", k), paste0("H1FP11Y", k), paste0("H1FP11M", k),
        event = sprintf("start of pregnancy %d since 1 January 1994", k)),
    one(paste0("EL_H1FP20_", k), paste0("H1FP20Y", k), paste0("H1FP20M", k),
        event = sprintf("end of pregnancy %d", k))))
  for (blk in c("H1RI", "H1RX")) for (p in 1:3) sp <- c(sp, list(
    one(sprintf("EL_%s1_%d", blk, p), sprintf("%s1Y_%d", blk, p), sprintf("%s1M_%d", blk, p),
        yfb = sprintf("%s2_%d", blk, p), event = sprintf("%s partner %d: relationship began", blk, p)),
    one(sprintf("EL_%s11_%d", blk, p), sprintf("%s11Y%d", blk, p), sprintf("%s11M%d", blk, p),
        yfb = sprintf("%s12_%d", blk, p), event = sprintf("%s partner %d: relationship ended", blk, p)),
    one(sprintf("EL_%s25_%d", blk, p), sprintf("%s25Y%d", blk, p), sprintf("%s25M%d", blk, p),
        event = sprintf("%s partner %d: first intercourse", blk, p)),
    one(sprintf("EL_%s26_%d", blk, p), sprintf("%s26Y%d", blk, p), sprintf("%s26M%d", blk, p),
        event = sprintf("%s partner %d: most recent intercourse", blk, p))))
  for (p in 1:3) sp <- c(sp, list(
    one(sprintf("EL_H1NR23_%d", p), sprintf("H1NR23Y%d", p), sprintf("H1NR23M%d", p),
        event = sprintf("non-relationship partner %d: first sex", p)),
    one(sprintf("EL_H1NR24_%d", p), sprintf("H1NR24Y%d", p), sprintf("H1NR24M%d", p),
        event = sprintf("non-relationship partner %d: most recent sex", p))))
  sp <- c(sp, list(
    one("EL_PC4", "PC4", event = "child last lived with biological mother (parent report)"),
    one("EL_PC8", "PC8", event = "child last lived with biological father (parent report)"),
    one("EL_PC65", "PC65_Y", "PC65_M", event = "child first moved to the United States (parent report)"),
    one("EL_PC66", "PC66_Y", "PC66_M", event = "family moved into current home"),
    one("EL_PC68", "PC68_Y", "PC68_M", event = "family moved into previous home")))
  sp
}

# Raw fields replaced or excluded by the date recoding (120 names): every source field of
# wave1_date_elapsed_specs() plus the birth month/year.
wave1_date_raw_fields <- function() {
  sp <- wave1_date_elapsed_specs()
  unique(c("H1GI1M", "H1GI1Y",
           unlist(lapply(sp, function(z) c(z$y, z$m, z$d, z$yfb)), use.names = FALSE)))
}

# Valid calendar parts. Two-digit years are 19yy for 1..95; 0 ("not a special friend" /
# never) and 96..99 (reserve codes; no event can follow the 1995 interview) are missing.
# Four-digit years are kept within 1900..1995. Months 1..12; days 1..31.
date_part_year <- function(x) {
  z <- suppressWarnings(as.numeric(to_numeric_codes(x)))
  out <- rep(NA_real_, length(z))
  two <- is.finite(z) & z >= 1 & z <= 95 & z == round(z)
  four <- is.finite(z) & z >= 1900 & z <= 1995 & z == round(z)
  out[two] <- 1900 + z[two]; out[four] <- z[four]
  out
}
date_part_range <- function(x, lo, hi) {
  z <- suppressWarnings(as.numeric(to_numeric_codes(x)))
  z[!(is.finite(z) & z >= lo & z <= hi & z == round(z))] <- NA_real_
  z
}

# Grouped and index codes of the date fields, from the Add Health Navigator value labels of
# the Wave I in-home and parent files (N = 20,745; checked 7 December 2026). A closed range
# is coded by its midpoint and an open-ended range ("1989 and before") by its boundary
# (-Inf marks the open end). Fields not listed carry plain codes: months 1-12, two-digit
# years. VERIFY against the restricted-use codebook before the certified run.
wave1_date_code_maps <- function() {
  pairs <- list(`1` = c(1, 2), `4` = c(4, 5), `7` = c(7, 8), `9` = c(9, 10), `11` = c(11, 12))
  ends  <- list(`1` = c(1, 3), `8` = c(8, 9), `10` = c(10, 12))
  months <- list(
    H1GI16M = list(`1` = c(1, 3), `2` = c(4, 6), `3` = c(7, 9), `4` = c(10, 12)),  # quarters
    H1FV14M = list(`10` = c(10, 12)))                         # 10 = October to December
  for (k in 1:5) {
    months[[paste0("H1FP11M", k)]] <- pairs   # Jan-Feb, Mar, Apr-May, Jun, Jul-Aug, Sep-Oct, Nov-Dec
    months[[paste0("H1FP20M", k)]] <- ends    # Jan-Mar, Apr, May, Jun, Jul, Aug-Sep, Oct-Dec
  }
  years <- list(
    H1GI16Y = list(`93` = c(1991, 1993)),
    H1CO2Y  = list(`77` = c(1976, 1977), `79` = c(1978, 1979), `81` = c(1980, 1981), `83` = c(1982, 1983)),
    H1CO5Y  = list(`80` = c(1976, 1980), `86` = c(1981, 1986), `88` = c(1987, 1988)),
    H1TO6Y  = list(`77` = c(1976, 1977), `79` = c(1978, 1979), `82` = c(1981, 1982), `84` = c(1983, 1984)),
    H1CO14Y = list(`89` = c(-Inf, 1989)),                     # 1989 and before
    H1FV14Y = list(`80` = c(1977, 1980), `87` = c(1981, 1987)),
    H1FP9Y  = list(`91` = c(-Inf, 1991)))                     # 1991 and before
  # Parent-questionnaire years are index codes: year = 1976 + code (1 = 1977).
  year_index <- list(
    PC65_Y = list(base = 1976, max_plain = 17L, groups = list(`18` = c(1994, 1995))),
    PC66_Y = list(base = 1976, max_plain = 19L, groups = list()),
    PC68_Y = list(base = 1976, max_plain = 19L, groups = list(), birth_code = 20L))  # 20 = lived there at birth
  list(months = months, years = years, year_index = year_index)
}

code_range_value <- function(rng) if (is.finite(rng[1L])) mean(rng) else rng[2L]

# Year of an event from its raw field: plain two-digit/four-digit years, grouped codes, or
# parent index codes. birth flags the code meaning "at the respondent's birth".
decode_date_year <- function(x, field, maps = wave1_date_code_maps()) {
  z <- suppressWarnings(as.numeric(to_numeric_codes(x)))
  grouped <- birth <- rep(FALSE, length(z))
  idx <- if (!is.null(field)) maps$year_index[[field]] else NULL
  if (!is.null(idx)) {
    out <- rep(NA_real_, length(z))
    ok <- is.finite(z) & z >= 1 & z <= idx$max_plain & z == round(z)
    out[ok] <- idx$base + z[ok]
    for (code in names(idx$groups)) {
      hit <- is.finite(z) & z == as.numeric(code)
      out[hit] <- code_range_value(idx$groups[[code]]); grouped[hit] <- TRUE
    }
    if (!is.null(idx$birth_code)) birth <- is.finite(z) & z == idx$birth_code
    return(list(year = out, grouped = grouped, birth = birth))
  }
  out <- date_part_year(z)
  g <- if (!is.null(field)) maps$years[[field]] else NULL
  for (code in names(g)) {
    hit <- is.finite(z) & z == as.numeric(code)
    out[hit] <- code_range_value(g[[code]]); grouped[hit] <- TRUE
  }
  list(year = out, grouped = grouped, birth = birth)
}

# Month of an event: 1-12, or the midpoint of a grouped month range. In the interview year
# a range that starts on or before the interview month is cut at the interview month (as
# for an unknown month); a range wholly after it is left as is, so the negative-time rule
# flags it.
decode_date_month <- function(x, field, yr, iy, im, maps = wave1_date_code_maps()) {
  z <- suppressWarnings(as.numeric(to_numeric_codes(x)))
  out <- date_part_range(z, 1, 12)
  grouped <- rep(FALSE, length(z))
  g <- if (!is.null(field)) maps$months[[field]] else NULL
  for (code in names(g)) {
    hit <- is.finite(z) & z == as.numeric(code)
    if (!any(hit)) next
    rng <- g[[code]]
    same <- is.finite(yr) & is.finite(im) & yr == iy & rng[1L] <= im
    hi <- ifelse(same, pmin(rng[2L], im), rng[2L])
    out[hit] <- ((rng[1L] + hi) / 2)[hit]
    grouped[hit] <- TRUE
  }
  list(month = out, grouped = grouped)
}

# Months from an event (year, month, day) to the interview date. Unknown month: mid-year for
# years before the interview year, otherwise the midpoint of January..interview month.
# Unknown day: the 15th, or the interview day if earlier and in the interview month. A
# value below zero by less than one month (same month, order unknown) becomes 0; a larger
# negative value is a data error and becomes NA (counted in the audit).
months_before_interview <- function(yr, mo, iy, im, id, day = 15) {
  n <- length(yr)
  mo_imp <- is.finite(yr) & !is.finite(mo)
  mo <- ifelse(mo_imp, ifelse(yr == iy, (1 + im) / 2, 6.5), mo)
  day <- rep_len(day, n)
  day <- ifelse(is.finite(mo) & is.finite(yr) & yr == iy & mo == im, pmin(day, id), day)
  out <- (iy - yr) * 12 + (im - mo) + (id - day) / 30.4375
  neg_small <- is.finite(out) & out < 0 & out > -1
  neg_large <- is.finite(out) & out <= -1
  out[neg_small] <- 0
  out[neg_large] <- NA_real_
  list(value = out, month_imputed = mo_imp & is.finite(out), negative_set_missing = neg_large)
}

# Days from the start of the most recent menstrual period (month, day; no year asked) to the
# interview: the most recent such date on or before the interview. Invalid calendar dates
# (for example 30 February) become NA.
days_since_lmp <- function(m, dd, iy, im, id) {
  day_imp <- is.finite(m) & !is.finite(dd)
  dd <- ifelse(day_imp, ifelse(m == im, pmin(15, id), 15), dd)
  y  <- ifelse(m < im | (m == im & dd <= id), iy, iy - 1)
  fmt <- function(Y, M, D) {
    ok <- is.finite(Y) & is.finite(M) & is.finite(D)
    as.Date(ifelse(ok, sprintf("%04d-%02d-%02d", as.integer(Y), as.integer(M), as.integer(D)),
                   NA_character_), format = "%Y-%m-%d")
  }
  list(value = as.numeric(fmt(iy, im, id) - fmt(y, m, dd)), day_imputed = day_imp & is.finite(m))
}

# cohort: the full Wave I data (w1_all). The replacement date for clock-error interview dates
# is computed on it, so that Age_W1 and the elapsed-time variables share one reference date.
transform_date_variables_in_df <- function(df, cfg, cohort = NULL) {
  empty <- list(data = df, audit = data.frame(), derived = character(0), parents = list())
  if (!isTRUE(cfg$analysis$transform_date_variables %||% FALSE)) return(empty)
  if (!all(c("IYEAR", "IMONTH", "IDAY") %in% names(df))) {
    warning("Wave I interview date (IYEAR/IMONTH/IDAY) not in the analytic data; date items not recoded.",
            call. = FALSE)
    return(empty)
  }
  fill <- NULL
  if (!is.null(cohort) && all(c("IYEAR", "IMONTH", "IDAY") %in% names(cohort)))
    fill <- wave1_reference_interview_date(cohort$IYEAR, cohort$IMONTH, cohort$IDAY,
                                           opts = cfg$causal_governance)$fill_date
  ref <- wave1_reference_interview_date(df$IYEAR, df$IMONTH, df$IDAY,
                                        opts = cfg$causal_governance, fill_date = fill)
  rd <- ref$date
  iy <- as.numeric(format(rd, "%Y")); im <- as.numeric(format(rd, "%m")); id <- as.numeric(format(rd, "%d"))
  specs <- wave1_date_elapsed_specs()
  maps <- wave1_date_code_maps()
  audit <- list(); derived <- character(0); parents <- list()
  for (sp in specs) {
    src <- c(sp$y, sp$m, sp$d, sp$yfb)
    have <- src[src %in% names(df)]
    if (!length(have)) {
      audit[[sp$name]] <- data.frame(derived_variable = sp$name, event = sp$event,
        source_fields = paste(src, collapse = ";"), sources_present = "",
        n_source_answered = 0L, n_derived = 0L, n_month_imputed = NA_integer_,
        n_day_imputed = NA_integer_, n_year_from_fallback = NA_integer_,
        n_grouped_code = NA_integer_, n_birth_code = NA_integer_,
        n_negative_set_missing = NA_integer_, n_reference_date_imputed = NA_integer_,
        min_event_year = NA_real_, max_event_year = NA_real_, distinct_month_codes = NA_character_,
        note = "no source field in the data; not derived", stringsAsFactors = FALSE)
      next
    }
    col <- function(v) if (!is.null(v) && v %in% names(df)) df[[v]] else rep(NA, nrow(df))
    if (identical(sp$type, "lmp_days")) {
      m <- date_part_range(col(sp$m), 1, 12); dd <- date_part_range(col(sp$d), 1, 31)
      r <- days_since_lmp(m, dd, iy, im, id)
      val <- r$value
      answered <- is.finite(m)
      n_m_imp <- NA_integer_; n_d_imp <- sum(r$day_imputed & is.finite(val))
      n_fb <- NA_integer_; n_neg <- NA_integer_; n_grp <- 0L; n_birth <- 0L
      yr_range <- c(NA_real_, NA_real_)
      mcodes <- sort(unique(to_numeric_codes(col(sp$m))))
    } else {
      yd <- decode_date_year(col(sp$y), sp$y, maps)
      yr <- yd$year
      n_fb <- NA_integer_
      if (!is.null(sp$yfb)) {
        yfb <- decode_date_year(col(sp$yfb), sp$yfb, maps)$year
        use_fb <- !is.finite(yr) & is.finite(yfb) & !yd$birth
        yr[use_fb] <- yfb[use_fb]
        n_fb <- sum(use_fb)
      }
      md <- if (is.null(sp$m)) list(month = rep(NA_real_, nrow(df)), grouped = rep(FALSE, nrow(df))) else
        decode_date_month(col(sp$m), sp$m, yr, iy, im, maps)
      mo <- md$month
      mo[!is.finite(yr)] <- NA_real_        # a month without a year cannot be placed
      r <- months_before_interview(yr, mo, iy, im, id)
      val <- r$value
      # "Lived there at birth" (PC68_Y = 20): the event is the respondent's birth, so the
      # elapsed time is age at the interview (Age_W1, in years, x 12).
      n_birth <- sum(yd$birth)
      if (any(yd$birth))
        val[yd$birth] <- if ("Age_W1" %in% names(df)) 12 * as.numeric(df$Age_W1[yd$birth]) else NA_real_
      answered <- is.finite(yr) | yd$birth
      n_m_imp <- if (is.null(sp$m)) NA_integer_ else sum(r$month_imputed)
      n_d_imp <- NA_integer_
      n_neg <- sum(r$negative_set_missing)
      n_grp <- sum((yd$grouped | md$grouped) & is.finite(val))
      yr_range <- if (any(is.finite(yr))) range(yr[is.finite(yr)]) else c(NA_real_, NA_real_)
      mcodes <- if (is.null(sp$m)) numeric(0) else sort(unique(to_numeric_codes(col(sp$m))))
    }
    val[!is.finite(val)] <- NA_real_
    if (sp$name %in% names(df)) {
      warning("Derived date variable already exists in the data and is left unchanged: ", sp$name,
              call. = FALSE)
      next
    }
    df[[sp$name]] <- as.numeric(val)
    derived <- c(derived, sp$name); parents[[sp$name]] <- have
    audit[[sp$name]] <- data.frame(derived_variable = sp$name, event = sp$event,
      source_fields = paste(src, collapse = ";"), sources_present = paste(have, collapse = ";"),
      n_source_answered = sum(answered), n_derived = sum(is.finite(val)),
      n_month_imputed = as.integer(n_m_imp), n_day_imputed = as.integer(n_d_imp),
      n_year_from_fallback = as.integer(n_fb),
      n_grouped_code = as.integer(n_grp), n_birth_code = as.integer(n_birth),
      n_negative_set_missing = as.integer(n_neg),
      n_reference_date_imputed = sum(ref$replaced & is.finite(val)),
      min_event_year = yr_range[1L], max_event_year = yr_range[2L],
      distinct_month_codes = paste(mcodes[is.finite(mcodes)], collapse = ","),
      note = NA_character_, stringsAsFactors = FALSE)
  }
  audit_df <- do.call(rbind, audit); rownames(audit_df) <- NULL
  audit_df$n_interview_dates_outside_window <- sum(ref$outside_window)
  audit_df$n_interview_dates_replaced <- sum(ref$replaced)
  msg(sprintf("  [dates] %d elapsed-time variables derived from Wave I date items; %d interview date(s) outside the fieldwork window, %d replaced.",
              length(derived), sum(ref$outside_window), sum(ref$replaced)), cfg = cfg)
  list(data = df, audit = audit_df, derived = derived, parents = parents)
}

validate_final_sample_design_fields <- function(df, cfg) {
  psu_var <- cfg$analysis$cluster_var
  strata_var <- cfg$analysis$strata_var
  assert_required_columns(df, c(psu_var, strata_var), "final analytic sample")
  psu <- as.character(df[[psu_var]])
  strata <- as.character(df[[strata_var]])
  if (anyNA(psu) || any(!nzchar(trimws(psu))))
    stop(sprintf("Final analytic sample has missing or blank %s values.", psu_var), call. = FALSE)
  if (anyNA(strata) || any(!nzchar(trimws(strata))))
    stop(sprintf(paste0("Final analytic sample has missing or blank %s values. ",
                        "No rows were dropped; repair the merge/design field before running."),
                 strata_var), call. = FALSE)
  psu_strata_n <- tapply(strata, psu, function(z) length(unique(z)))
  if (any(psu_strata_n != 1L))
    stop(sprintf("At least one %s maps to multiple %s values.", psu_var, strata_var), call. = FALSE)
  psu_per_stratum <- tapply(psu, strata, function(z) length(unique(z)))
  expected_h <- as.integer(cfg$analysis$expected_strata_n %||% 4L)
  if (is.finite(expected_h) && expected_h > 0L && length(psu_per_stratum) != expected_h)
    cohort_validation_issue(cfg,sprintf("Expected %d observed %s levels, found %d.",
                 expected_h, strata_var, length(psu_per_stratum)))
  if (any(psu_per_stratum < 2L))
    stop(sprintf("Every observed %s must contain at least two sampled %s values.",
                 strata_var, psu_var), call. = FALSE)
  list(n_strata = length(psu_per_stratum),
       psu_per_stratum = as.integer(psu_per_stratum),
       strata_labels = names(psu_per_stratum))
}

validation_check_log <- function(cfg,text) {
  root <- cfg$global$output_dir %||% ""
  if (!nzchar(root) || !dir.exists(root)) return(invisible(NULL))
  cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),text,"\n",
      file=file.path(root,"validation_checks.txt"),append=TRUE)
  invisible(NULL)
}

cohort_validation_issue <- function(cfg, text) {
  if (!identical(cfg$analysis$cohort_validation_action %||% "error","warn")) stop(text,call.=FALSE)
  warning(text,call.=FALSE,immediate.=TRUE)
  validation_check_log(cfg,paste("COHORT VALIDATION WARNING:",text))
  invisible(FALSE)
}

run_preflight_with_policy <- function(cfg) {
  # Internal negative controls must still test strict failure, even when the
  # real run has elected warning-mode preflight/cohort handling.
  test_cfg <- cfg
  test_cfg$analysis$cohort_validation_action <- "error"
  test_cfg$stages$preflight_failure_action <- "error"
  ensure_output_dir(cfg$global$output_dir,cfg=cfg,test_write=TRUE)
  validation_check_log(cfg,"PREFLIGHT STARTED")
  tryCatch({
    run_preflight_unit_test(test_cfg)
    validation_check_log(cfg,"PREFLIGHT PASSED")
    invisible(TRUE)
  },error=function(e) {
    txt <- paste("Preflight FAILED:",conditionMessage(e))
    validation_check_log(cfg,txt)
    if (!identical(cfg$stages$preflight_failure_action %||% "error","warn")) stop(txt,call.=FALSE)
    warning(txt,call.=FALSE,immediate.=TRUE)
    invisible(FALSE)
  })
}

validate_expected_final_sample_gates <- function(df, cfg) {
  if (!isTRUE(cfg$analysis$enforce_expected_sample_gates %||% FALSE))
    return(invisible(list(enforced = FALSE)))
  # Called on the unrestricted valid-weight completer cohort BEFORE optional
  # Wave-I/status restrictions; all upstream integrity gates remain applicable.
  
  expected_n <- as.integer(cfg$analysis$expected_final_n)
  expected_j <- as.integer(cfg$analysis$expected_cluster_n)
  found_t <- sum(df[[cfg$analysis$exposure_var]] == 1L)
  found_j <- length(unique(df[[cfg$analysis$cluster_var]]))
  
  cutpoint_gate <- isTRUE(cfg$analysis$enforce_expected_cutpoint_gate %||% TRUE)
  treated_gate <- isTRUE(cfg$analysis$enforce_expected_treated_gate %||% TRUE)
  expected_cutpoint <- as.numeric(cfg$analysis$expected_exposure_cutpoint)
  expected_t <- as.integer(cfg$analysis$expected_treated_n)
  found_cutpoint <- as.numeric(cfg$exposure$cutpoint)
  # the final-n and treated gates hold for the weight they were
  # recorded with. Under another weight, the valid-weight sample differs, so these two
  # are reported, not enforced, until that weight's counts are written into the config.
  counts_wv <- cfg$analysis$expected_counts_weight_var %||% cfg$analysis$weight_var
  provisional <- !identical(counts_wv, cfg$analysis$weight_var)
  if (provisional) {
    txt <- sprintf(paste0("Expected n=%d and treated=%d were recorded with %s; this run uses %s, ",
                          "so these two gates are reported, not enforced: found n=%d, treated=%d. Record them ",
                          "in expected_final_n and expected_treated_n and set expected_counts_weight_var = \"%s\"."),
                   expected_n, expected_t, counts_wv, cfg$analysis$weight_var, nrow(df), found_t,
                   cfg$analysis$weight_var)
    # relaxed only by an explicit setting, and always shown (not only
    # in verbose logs); the gate audit records that the two gates were not applied.
    if (!isTRUE(cfg$analysis$allow_unrecorded_weight_counts %||% FALSE))
      cohort_validation_issue(cfg,paste0(txt," For a first run under the new weight, set allow_unrecorded_weight_counts = TRUE."))
    warning(txt, call. = FALSE)
    validation_check_log(cfg,paste("PROVISIONAL COHORT COUNTS:",txt))
    message("  [gates] ", txt)
    expected_n <- nrow(df)
    treated_gate <- FALSE
  }
  
  cutpoint_ok <- !cutpoint_gate || isTRUE(all.equal(found_cutpoint, expected_cutpoint))
  treated_ok <- !treated_gate || found_t == expected_t
  failed <- nrow(df) != expected_n || found_j != expected_j ||
    !cutpoint_ok || !treated_ok
  
  if (failed) {
    expected_parts <- c(sprintf("n=%d", expected_n), sprintf("PSUs=%d", expected_j))
    if (cutpoint_gate)
      expected_parts <- c(expected_parts, sprintf("cutpoint=%s", as.character(expected_cutpoint)))
    if (treated_gate)
      expected_parts <- c(expected_parts, sprintf("treated=%d", expected_t))
    cohort_validation_issue(cfg,sprintf(paste0(
      "Final analytic-sample gate failed after design-field validation: ",
      "expected %s; found n=%d, PSUs=%d, treated=%d at cutpoint %s."),
      paste(expected_parts, collapse = ", "),
      nrow(df), found_j, found_t, as.character(found_cutpoint)))
  }
  
  invisible(list(
    enforced = TRUE,
    passed = !failed && !provisional,
    validation_action = cfg$analysis$cohort_validation_action %||% "error",
    n = nrow(df),
    treated = found_t,
    psus = found_j,
    exposure_cutpoint = found_cutpoint,
    cutpoint_gate_applied = cutpoint_gate,
    treated_gate_applied = treated_gate,
    n_gate_applied = !provisional,              
    weight_counts_provisional = provisional
  ))
}

derive_mortality_indicator_from_data <- function(mortality, cfg) {
  mort <- resolve_mortality_spec(cfg, cfg$outcome$current_wave)
  id_var <- cfg$analysis$id_var
  source_var <- mort$source_var
  source_month_var <- mort$source_month_var
  death_year_var <- mort$derived_death_year_var
  death_month_var <- mort$derived_death_month_var
  raw_window_var <- mort$death_in_window_var
  assert_required_columns(
    mortality, c(id_var, source_var, source_month_var), "mortality linkage")
  mortality <- mortality[, c(id_var, source_var, source_month_var), drop = FALSE]
  mortality <- coerce_join_key(mortality, id_var, "mortality linkage",
                               require_complete = TRUE)
  assert_unique_key(mortality, id_var, "mortality linkage",
                    require_complete = TRUE)
  
  raw_year <- mortality[[source_var]]
  year_native_missing <- character_native_missing_mask(raw_year)
  year_num <- to_numeric_codes(raw_year)
  integer_year <- is.finite(year_num) & abs(year_num - round(year_num)) <= 1e-8
  year_int <- rep(NA_integer_, length(year_num))
  year_int[integer_year] <- as.integer(round(year_num[integer_year]))
  valid_year <- integer_year &
    year_int >= as.integer(mort$valid_year_min) &
    year_int <= as.integer(mort$valid_year_max)
  no_death_code <- is.finite(year_num) &
    year_num %in% as.numeric(mort$no_death_codes %||% numeric(0))
  usable_death_year <- valid_year & !no_death_code
  recognized_no_death <- no_death_code |
    (year_native_missing & isTRUE(mort$native_missing_means_no_death))
  recognized_year <- usable_death_year | recognized_no_death
  unrecognized_year <- !recognized_year
  if (any(unrecognized_year)) {
    examples <- unique(trimws(as.character(raw_year[unrecognized_year])))
    examples[is.na(examples) | examples == ""] <- "<native missing>"
    examples <- head(examples, 8L)
    message_text <- sprintf(
      "Mortality source %s contains %d unrecognized value(s); examples: %s.",
      source_var, sum(unrecognized_year), paste(examples, collapse = ", "))
    if (isTRUE(mort$fail_on_unrecognized_codes)) stop(message_text, call. = FALSE)
    warning(message_text,
            " Treating them as no recorded death because the gate is disabled.",
            call. = FALSE)
  }
  
  raw_month <- mortality[[source_month_var]]
  month_native_missing <- character_native_missing_mask(raw_month)
  month_num <- to_numeric_codes(raw_month)
  integer_month <- is.finite(month_num) & abs(month_num - round(month_num)) <= 1e-8
  month_int <- rep(NA_integer_, length(month_num))
  month_int[integer_month] <- as.integer(round(month_num[integer_month]))
  invalid_month_code <- is.finite(month_num) &
    month_num %in% as.numeric(mort$invalid_month_codes %||% integer(0))
  valid_month <- integer_month &
    month_int >= as.integer(mort$valid_month_min) &
    month_int <= as.integer(mort$valid_month_max)
  recognized_month <- month_native_missing | invalid_month_code | valid_month
  unrecognized_month <- !recognized_month
  if (any(unrecognized_month)) {
    examples <- unique(trimws(as.character(raw_month[unrecognized_month])))
    examples[is.na(examples) | examples == ""] <- "<native missing>"
    examples <- head(examples, 8L)
    stop(sprintf(
      paste0("Mortality month source %s contains %d nonmissing code(s) that are ",
             "neither valid months 1-12 nor configured invalid code(s); examples: %s."),
      source_month_var, sum(unrecognized_month), paste(examples, collapse = ", ")),
      call. = FALSE)
  }
  
  death_year <- rep(NA_integer_, length(year_int))
  death_year[usable_death_year] <- year_int[usable_death_year]
  death_month <- rep(NA_integer_, length(month_int))
  death_month[usable_death_year & valid_month] <-
    month_int[usable_death_year & valid_month]
  
  death_in_window <- as.integer(usable_death_year &
                                  year_int >= as.integer(mort$death_year_start) &
                                  year_int <= as.integer(mort$death_year_end))
  if (anyNA(death_in_window) || any(!death_in_window %in% c(0L, 1L)))
    stop("Internal mortality derivation error: incomplete/nonbinary raw-window indicator.",
         call. = FALSE)
  
  out <- mortality[, id_var, drop = FALSE]
  out[[death_year_var]] <- death_year
  out[[death_month_var]] <- death_month
  out[[raw_window_var]] <- death_in_window
  audit <- data.frame(
    source_variable = source_var,
    source_year_variable = source_var,
    source_month_variable = source_month_var,
    derived_death_year_variable = death_year_var,
    derived_death_month_variable = death_month_var,
    raw_window_variable = raw_window_var,
    death_year_start = as.integer(mort$death_year_start),
    death_year_end = as.integer(mort$death_year_end),
    n_mortality_records = nrow(mortality),
    n_valid_calendar_years = sum(valid_year),
    n_calendar_years_eligible_as_death = sum(usable_death_year),
    n_no_death_codes_overlapping_year_range = sum(no_death_code & valid_year),
    n_native_missing = sum(year_native_missing),
    n_native_missing_year = sum(year_native_missing),
    n_explicit_no_death_codes = sum(no_death_code),
    n_unrecognized_codes = sum(unrecognized_year),
    n_unrecognized_year_codes = sum(unrecognized_year),
    n_valid_death_months = sum(usable_death_year & is.finite(death_month)),
    n_unknown_death_months = sum(usable_death_year & !is.finite(death_month)),
    n_month_present_without_usable_death_year = sum(valid_month & !usable_death_year),
    n_native_missing_death_months = sum(usable_death_year & month_native_missing),
    n_997_death_months = sum(usable_death_year & invalid_month_code & month_num == 997),
    n_unrecognized_month_codes = sum(unrecognized_month),
    n_deaths_in_raw_window = sum(death_in_window),
    native_missing_means_no_death = isTRUE(mort$native_missing_means_no_death),
    stringsAsFactors = FALSE)
  list(data = out, audit = audit)
}

normalize_interview_timing <- function(interview_timing, mc, id_var,
                                       strict = TRUE) {
  iy <- mc$interview_year_var %||% NULL
  im <- mc$interview_month_var %||% NULL
  if (is.null(iy) || is.null(im))
    stop("Interview timing normalization requires configured year and month variables.",
         call. = FALSE)
  assert_required_columns(
    interview_timing, c(id_var, iy, im),
    sprintf("Wave-%d interview timing", mc$outcome_wave))
  timing <- interview_timing[, c(id_var, iy, im), drop = FALSE]
  timing <- coerce_join_key(
    timing, id_var, sprintf("Wave-%d interview timing", mc$outcome_wave),
    require_complete = TRUE)
  assert_unique_key(
    timing, id_var, sprintf("Wave-%d interview timing", mc$outcome_wave),
    require_complete = TRUE)
  
  raw_y <- timing[[iy]]
  raw_m <- timing[[im]]
  native_y <- character_native_missing_mask(raw_y)
  native_m <- character_native_missing_mask(raw_m)
  num_y <- to_numeric_codes(raw_y)
  num_m <- to_numeric_codes(raw_m)
  int_y <- is.finite(num_y) & abs(num_y - round(num_y)) <= 1e-8
  int_m <- is.finite(num_m) & abs(num_m - round(num_m)) <= 1e-8
  valid_y <- int_y & num_y >= as.integer(mc$interview_year_valid_min) &
    num_y <= as.integer(mc$interview_year_valid_max)
  valid_m <- int_m & num_m >= as.integer(mc$interview_month_valid_min) &
    num_m <= as.integer(mc$interview_month_valid_max)
  invalid_y <- !native_y & !valid_y
  invalid_m <- !native_m & !valid_m
  if (isTRUE(strict) && any(invalid_y))
    stop(sprintf(
      "Wave-%d interview year contains nonmissing values outside the configured valid range: %s",
      mc$outcome_wave,
      paste(head(sort(unique(as.character(raw_y[invalid_y]))), 10L), collapse = ", ")),
      call. = FALSE)
  if (isTRUE(strict) && any(invalid_m))
    stop(sprintf(
      "Wave-%d interview month contains nonmissing values outside 1-12: %s",
      mc$outcome_wave,
      paste(head(sort(unique(as.character(raw_m[invalid_m]))), 10L), collapse = ", ")),
      call. = FALSE)
  
  year <- rep(NA_integer_, nrow(timing))
  month <- rep(NA_integer_, nrow(timing))
  year[valid_y] <- as.integer(round(num_y[valid_y]))
  month[valid_m] <- as.integer(round(num_m[valid_m]))
  orphan_month <- is.finite(month) & !is.finite(year)
  if (isTRUE(strict) && any(orphan_month))
    stop(sprintf("Wave-%d interview timing has a valid month without a valid year.",
                 mc$outcome_wave), call. = FALSE)
  month[orphan_month] <- NA_integer_
  timing[[iy]] <- year
  timing[[im]] <- month
  
  complete <- is.finite(year) & is.finite(month)
  if (!any(complete))
    stop(sprintf(
      "Wave-%d interview timing contains no complete valid year-month values; cannot define the fieldwork fallback.",
      mc$outcome_wave), call. = FALSE)
  ym_key <- year[complete] * 12L + (month[complete] - 1L)
  first_key <- min(ym_key)
  first_year <- as.integer(first_key %/% 12L)
  first_month <- as.integer(first_key %% 12L + 1L)
  last_key <- max(ym_key)
  last_year <- as.integer(last_key %/% 12L)
  last_month <- as.integer(last_key %% 12L + 1L)
  
  audit <- data.frame(
    outcome_wave = as.integer(mc$outcome_wave),
    interview_year_variable = iy,
    interview_month_variable = im,
    n_wave_timing_rows = nrow(timing),
    n_complete_interview_dates = sum(complete),
    n_year_only_interview_dates = sum(is.finite(year) & !is.finite(month)),
    n_missing_interview_years = sum(!is.finite(year)),
    n_invalid_nonmissing_years = sum(invalid_y),
    n_invalid_nonmissing_months = sum(invalid_m),
    earliest_interview_year = first_year,
    earliest_interview_month = first_month,
    latest_interview_year = last_year,
    latest_interview_month = last_month,
    stringsAsFactors = FALSE)
  list(data = timing, fieldwork_start_year = first_year,
       fieldwork_start_month = first_month,
       fieldwork_end_year = last_year,
       fieldwork_end_month = last_month, audit = audit)
}

classify_mortality_timing <- function(raw_window, death_year, death_month,
                                      interview_year, interview_month,
                                      mc, fieldwork_start_year = NA_integer_,
                                      fieldwork_start_month = NA_integer_,
                                      fieldwork_end_year = NA_integer_,
                                      fieldwork_end_month = NA_integer_) {
  raw_window <- as.integer(raw_window)
  if (anyNA(raw_window) || any(!raw_window %in% c(0L, 1L)))
    stop("Mortality timing classification requires a complete 0/1 raw-window indicator.",
         call. = FALSE)
  n <- length(raw_window)
  if (length(death_year) != n || length(death_month) != n ||
      length(interview_year) != n || length(interview_month) != n)
    stop("Mortality timing classification vector lengths differ.", call. = FALSE)
  
  mode <- as.character(mc$timing_mode %||% "fixed_window")
  death <- integer(n)
  status <- rep("no_death_or_outside_horizon", n)
  candidate <- raw_window == 1L
  
  if (identical(mode, "fixed_window")) {
    death[candidate] <- 1L
    status[candidate] <- "fixed_window_death"
    return(list(death = death, status = status))
  }
  if (!identical(mode, "interview_month"))
    stop("Unknown mortality timing mode: ", mode, call. = FALSE)
  if (!is.finite(fieldwork_end_year) || !is.finite(fieldwork_end_month) ||
      fieldwork_end_month < 1L || fieldwork_end_month > 12L)
    stop("Interview-month mortality requires a finite fieldwork-end year/month.",
         call. = FALSE)
  
  iy_ok <- is.finite(interview_year)
  im_ok <- is.finite(interview_month)
  dm_ok <- is.finite(death_month)
  
  idx <- which(candidate & iy_ok & death_year < interview_year)
  death[idx] <- 1L; status[idx] <- "before_interview_year"
  idx <- which(candidate & iy_ok & death_year > interview_year)
  status[idx] <- "after_interview_year"
  
  same_year <- candidate & iy_ok & death_year == interview_year
  idx <- which(same_year & dm_ok & im_ok & death_month < interview_month)
  death[idx] <- 1L; status[idx] <- "before_interview_month"
  idx <- which(same_year & dm_ok & im_ok & death_month > interview_month)
  status[idx] <- "after_interview_month"
  idx <- which(same_year & dm_ok & im_ok & death_month == interview_month)
  status[idx] <- "same_interview_month_unordered"
  idx <- which(same_year & !(dm_ok & im_ok))
  status[idx] <- "same_interview_year_month_unknown"
  
  no_interview <- candidate & !iy_ok
  idx <- which(no_interview & death_year < fieldwork_end_year)
  death[idx] <- 1L; status[idx] <- "before_fieldwork_end_year_no_interview"
  idx <- which(no_interview & death_year > fieldwork_end_year)
  status[idx] <- "after_fieldwork_end_year_no_interview"
  same_end_year <- no_interview & death_year == fieldwork_end_year
  idx <- which(same_end_year & dm_ok & death_month <= fieldwork_end_month)
  death[idx] <- 1L
  status[idx] <- "on_or_before_fieldwork_end_month_no_interview"
  idx <- which(same_end_year & dm_ok & death_month > fieldwork_end_month)
  status[idx] <- "after_fieldwork_end_month_no_interview"
  idx <- which(same_end_year & !dm_ok)
  status[idx] <- "fieldwork_end_year_death_month_unknown_no_interview"
  
  if (anyNA(death) || any(!death %in% c(0L, 1L)))
    stop("Internal mortality timing classification produced a nonbinary indicator.",
         call. = FALSE)
  list(death = death, status = status)
}

merge_mortality_indicator_from_data <- function(main_sample, mortality, cfg,
                                                interview_timing = NULL) {
  mort <- derive_mortality_indicator_from_data(mortality, cfg)
  mc <- resolve_mortality_spec(cfg, cfg$outcome$current_wave)
  id_var <- cfg$analysis$id_var
  death_var <- mc$death_before_outcome_var
  death_year_var <- mc$derived_death_year_var
  death_month_var <- mc$derived_death_month_var
  raw_window_var <- mc$death_in_window_var
  timing_status_var <- mc$timing_status_var
  interview_year_var <- mc$interview_year_var %||% NULL
  interview_month_var <- mc$interview_month_var %||% NULL
  role_vars <- unique(c(
    death_var, death_year_var, death_month_var, raw_window_var,
    timing_status_var, interview_year_var %||% character(0),
    interview_month_var %||% character(0)))
  conflicts <- canonical_role_key(role_vars) %in% canonical_role_key(names(main_sample))
  if (any(conflicts))
    stop("Mortality-derived or interview-timing variable already exists before linkage: ",
         paste(role_vars[conflicts], collapse = ", "), call. = FALSE)
  
  joined <- left_join_unique(
    main_sample, mort$data, id_var,
    x_label = "main analytic sample", y_label = "mortality linkage",
    require_complete_x = TRUE, require_complete_y = TRUE)
  matched <- !is.na(joined[[raw_window_var]])
  if (isTRUE(cfg$preprocessing$drop_invalid_weights_at_build %||% TRUE) &&
      cfg$analysis$weight_var %in% names(joined)) {
    linkage_required <- suppressWarnings(as.numeric(joined[[cfg$analysis$weight_var]]))
    linkage_required <- is.finite(linkage_required) & linkage_required > 0
  } else linkage_required <- rep(TRUE, nrow(joined))
  unmatched <- !matched
  n_unmatched <- sum(unmatched)
  n_unmatched_required <- sum(unmatched & linkage_required)
  if (n_unmatched_required > 0L && isTRUE(mc$require_complete_linkage %||% TRUE))
    stop(sprintf("Mortality linkage did not cover %d valid-weight analytic respondent(s).",
                 n_unmatched_required), call. = FALSE)
  if (n_unmatched > 0L) {
    warning(sprintf(
      paste0("Mortality linkage omitted %d row(s), including %d valid-weight analytic row(s); ",
             "treating unmatched rows as no recorded death under the configured linkage rule."),
      n_unmatched, n_unmatched_required), call. = FALSE)
    joined[[raw_window_var]][unmatched] <- 0L
    joined[[death_year_var]][unmatched] <- NA_integer_
    joined[[death_month_var]][unmatched] <- NA_integer_
  }
  
  mode <- as.character(mc$timing_mode %||% "fixed_window")
  interview_year <- rep(NA_integer_, nrow(joined))
  interview_month <- rep(NA_integer_, nrow(joined))
  timing_audit <- data.frame()
  fieldwork_start_year <- NA_integer_
  fieldwork_start_month <- NA_integer_
  fieldwork_end_year <- NA_integer_
  fieldwork_end_month <- NA_integer_
  
  if (!is.null(interview_year_var) && !is.null(interview_month_var) &&
      !is.null(interview_timing)) {
    norm <- normalize_interview_timing(
      interview_timing, mc, id_var,
      strict = identical(mode, "interview_month"))
    timing <- norm$data
    fieldwork_start_year <- norm$fieldwork_start_year
    fieldwork_start_month <- norm$fieldwork_start_month
    fieldwork_end_year <- norm$fieldwork_end_year
    fieldwork_end_month <- norm$fieldwork_end_month
    joined <- left_join_unique(
      joined, timing, id_var,
      x_label = "mortality-linked analytic sample", y_label = "interview timing",
      require_complete_x = TRUE, require_complete_y = TRUE)
    interview_year <- as.integer(joined[[interview_year_var]])
    interview_month <- as.integer(joined[[interview_month_var]])
    timing_audit <- norm$audit
  } else {
    if (!is.null(interview_year_var)) joined[[interview_year_var]] <- interview_year
    if (!is.null(interview_month_var)) joined[[interview_month_var]] <- interview_month
  }
  
  if (identical(mode, "interview_month") && is.null(interview_timing))
    stop(sprintf(
      "Wave-%d interview-month mortality requires the full wave interview timing table.",
      mc$outcome_wave), call. = FALSE)
  
  classified <- classify_mortality_timing(
    raw_window = joined[[raw_window_var]],
    death_year = as.integer(joined[[death_year_var]]),
    death_month = as.integer(joined[[death_month_var]]),
    interview_year = interview_year,
    interview_month = interview_month,
    mc = mc,
    fieldwork_start_year = fieldwork_start_year,
    fieldwork_start_month = fieldwork_start_month,
    fieldwork_end_year = fieldwork_end_year,
    fieldwork_end_month = fieldwork_end_month)
  joined[[death_var]] <- as.integer(classified$death)
  joined[[timing_status_var]] <- as.character(classified$status)
  
  death <- joined[[death_var]] == 1L
  raw_candidate <- joined[[raw_window_var]] == 1L
  mort$audit$n_linkage_left_rows <- nrow(joined)
  mort$audit$n_valid_weight_rows_requiring_linkage <- sum(linkage_required)
  mort$audit$n_all_rows_matched <- sum(matched)
  mort$audit$n_all_rows_unmatched <- n_unmatched
  mort$audit$n_required_rows_unmatched <- n_unmatched_required
  mort$audit$n_nonrequired_rows_unmatched <- sum(unmatched & !linkage_required)
  mort$audit$n_linked_deaths_in_raw_window <- sum(raw_candidate)
  mort$audit$n_deaths_classified_before_outcome <- sum(death)
  mort$audit$mortality_timing_mode <- mode
  mort$audit$mortality_classification_rule <- mortality_timing_rule_text(mc)
  mort$audit$fieldwork_start_year <- fieldwork_start_year
  mort$audit$fieldwork_start_month <- fieldwork_start_month
  mort$audit$fieldwork_end_year <- fieldwork_end_year
  mort$audit$fieldwork_end_month <- fieldwork_end_month
  mort$audit$n_interview_year_observed <- sum(is.finite(interview_year))
  mort$audit$n_interview_month_observed <- sum(is.finite(interview_month))
  mort$audit$n_complete_interview_dates <-
    sum(is.finite(interview_year) & is.finite(interview_month))
  mort$audit$n_death_month_unknown_in_raw_window <-
    sum(raw_candidate & !is.finite(joined[[death_month_var]]))
  mort$audit$n_same_interview_month_unordered <-
    sum(joined[[timing_status_var]] == "same_interview_month_unordered")
  mort$audit$n_same_interview_year_month_unknown <-
    sum(joined[[timing_status_var]] == "same_interview_year_month_unknown")
  
  status_tab <- as.data.frame(table(joined[[timing_status_var]]),
                              stringsAsFactors = FALSE)
  names(status_tab) <- c("timing_status", "n")
  status_tab$outcome_wave <- as.integer(mc$outcome_wave)
  status_tab$timing_mode <- mode
  status_tab$fieldwork_start_year <- fieldwork_start_year
  status_tab$fieldwork_start_month <- fieldwork_start_month
  status_tab$fieldwork_end_year <- fieldwork_end_year
  status_tab$fieldwork_end_month <- fieldwork_end_month
  status_tab$interview_year_variable <- interview_year_var %||% NA_character_
  status_tab$interview_month_variable <- interview_month_var %||% NA_character_
  if (nrow(timing_audit)) {
    for (nm in setdiff(names(timing_audit), names(status_tab)))
      status_tab[[nm]] <- timing_audit[[nm]][1L]
  }
  
  list(data = joined, audit = mort$audit,
       interview_timing_audit = status_tab)
}

check_deaths_after_exposure_interview <- function(df, cfg, mc) {
  id <- cfg$analysis$id_var
  yv <- mc$derived_death_year_var; mv <- mc$derived_death_month_var
  iyv <- mc$exposure_interview_year_var %||% "IYEAR2"
  imv <- mc$exposure_interview_month_var %||% "IMONTH2"
  out <- data.frame(exposure_interview_year_variable = iyv,
                    exposure_interview_month_variable = imv,
                    death_year_start = as.integer(mc$death_year_start),
                    check_performed = FALSE, n_analytic = nrow(df),
                    n_linked_deaths_any_year = NA_integer_,
                    n_linked_deaths_in_window = NA_integer_,
                    n_linked_deaths_in_wave2_year_1996 = NA_integer_,
                    n_wave2_interview_date_missing = NA_integer_,
                    n_deaths_before_wave2_interview = NA_integer_,
                    note = NA_character_, stringsAsFactors = FALSE)
  if (!all(c(id, yv) %in% names(df))) {
    out$note <- "derived death year not available"; return(out)
  }
  w2 <- tryCatch(read_xpt_df(cfg$paths$wave2_inhome), error = function(e) NULL)
  if (is.null(w2) || !all(c(id, iyv, imv) %in% names(w2))) {
    txt <- sprintf("Wave II interview date (%s, %s) not found; death-after-exposure check skipped.", iyv, imv)
    warning(txt, call. = FALSE); validation_check_log(cfg, paste("MORTALITY CHECK:", txt))
    out$note <- txt; return(out)
  }
  w2 <- coerce_join_key(w2[, c(id, iyv, imv), drop = FALSE], id, "Wave II interview date",
                        require_complete = FALSE)
  hit <- match(as.character(df[[id]]), as.character(w2[[id]]))
  iy <- suppressWarnings(as.numeric(to_numeric_codes(w2[[iyv]])[hit]))
  im <- suppressWarnings(as.numeric(to_numeric_codes(w2[[imv]])[hit]))
  iy <- ifelse(is.finite(iy) & iy < 100, iy + 1900, iy)
  iy[!(is.finite(iy) & iy >= 1995 & iy <= 1997)] <- NA_real_
  im[!(is.finite(im) & im %in% 1:12)] <- NA_real_
  dy <- suppressWarnings(as.numeric(df[[yv]]))
  dm <- if (mv %in% names(df)) suppressWarnings(as.numeric(df[[mv]])) else rep(NA_real_, nrow(df))
  dm[!(is.finite(dm) & dm %in% 1:12)] <- NA_real_
  dead <- is.finite(dy)
  before <- dead & is.finite(iy) &
    (dy < iy | (dy == iy & is.finite(im) & is.finite(dm) & dm < im))
  out$check_performed <- TRUE
  out$n_linked_deaths_any_year <- sum(dead)
  out$n_linked_deaths_in_window <- sum(dead & dy >= as.integer(mc$death_year_start) &
                                         dy <= as.integer(mc$death_year_end))
  out$n_linked_deaths_in_wave2_year_1996 <- sum(dead & dy == 1996)
  out$n_wave2_interview_date_missing <- sum(!is.finite(iy))
  out$n_deaths_before_wave2_interview <- sum(before)
  if (sum(before) > 0L)
    cohort_validation_issue(cfg, sprintf(paste0(
      "%d analytic respondent(s) have a linked death dated before their own Wave II ",
      "interview; check the mortality linkage (see %s)."),
      sum(before), mc$exposure_death_check_csv %||% "mort_w2_check.csv"))
  out
}

merge_mortality_indicator <- function(main_sample, cfg) {
  mc <- resolve_mortality_spec(cfg, cfg$outcome$current_wave)
  if (!isTRUE(mc$enabled)) return(main_sample)
  mortality <- read_xpt_df(cfg$paths$mortality)
  
  timing <- NULL
  iy <- mc$interview_year_var %||% NULL
  im <- mc$interview_month_var %||% NULL
  if (!is.null(iy) && !is.null(im)) {
    wave_df <- read_wave_inhome(cfg$outcome$current_wave, cfg)
    timing_vars <- c(cfg$analysis$id_var, iy, im)
    assert_required_columns(
      wave_df, timing_vars,
      sprintf("Wave-%d interview timing", cfg$outcome$current_wave))
    timing <- wave_df[, timing_vars, drop = FALSE]
  }
  
  linked <- merge_mortality_indicator_from_data(
    main_sample, mortality, cfg, interview_timing = timing)
  # linked deaths must not predate the respondent's own Wave II interview.
  w2_check <- tryCatch(check_deaths_after_exposure_interview(linked$data, cfg, mc),
                       error = function(e) {
                         warning("Death-after-Wave-II-interview check not completed: ", conditionMessage(e),
                                 call. = FALSE)
                         NULL
                       })
  if (isTRUE(cfg$global$save_stage_csvs) && is.data.frame(w2_check))
    write_run_csv(w2_check, cfg, mc$exposure_death_check_csv %||% "mort_w2_check.csv")
  if (isTRUE(cfg$global$save_stage_csvs)) {
    write_run_csv(linked$audit, cfg, mc$linkage_audit_csv)
    if (!is.null(mc$interview_timing_audit_csv) &&
        !is.null(linked$interview_timing_audit) &&
        nrow(linked$interview_timing_audit))
      write_run_csv(
        linked$interview_timing_audit, cfg, mc$interview_timing_audit_csv)
  }
  linked$data
}

apply_mortality_composite <- function(main_sample, cfg) {
  mc <- resolve_mortality_spec(cfg, cfg$outcome$current_wave)
  death_var <- mc$death_before_outcome_var
  outcome_var <- cfg$analysis$outcome_var
  assert_required_columns(
    main_sample, c(death_var, outcome_var), "mortality-composite outcome")
  death <- to_numeric_codes(main_sample[[death_var]])
  if (anyNA(death) || any(!death %in% c(0, 1)))
    stop("Death-before-outcome indicator must be complete and exactly 0/1.",
         call. = FALSE)
  death <- as.integer(death)
  if (!is.numeric(main_sample[[outcome_var]]) &&
      !is.integer(main_sample[[outcome_var]]))
    stop("Mortality-composite outcome must be numeric before death recoding.",
         call. = FALSE)
  support <- attr(main_sample, "outcome_support")
  if (is.list(support)) {
    lower <- suppressWarnings(as.numeric(
      support$natural_lower %||% support$lower %||% NA_real_))
    upper <- suppressWarnings(as.numeric(
      support$natural_upper %||% support$upper %||% NA_real_))
    if ((is.finite(lower) && lower > 0) || (is.finite(upper) && upper < 0))
      stop("Mortality-composite zero lies outside the configured outcome support.",
           call. = FALSE)
  }
  
  original_y <- as.numeric(main_sample[[outcome_var]])
  observed_death <- death == 1L & is.finite(original_y)
  n_observed_death <- sum(observed_death)
  death_year_var <- mc$derived_death_year_var
  death_month_var <- mc$derived_death_month_var
  interview_year_var <- mc$interview_year_var %||% NULL
  interview_month_var <- mc$interview_month_var %||% NULL
  timing_status_var <- mc$timing_status_var %||% NULL
  audit <- data.frame(
    n_total = nrow(main_sample),
    n_deaths_before_outcome = sum(death == 1L),
    n_deaths_with_observed_original_outcome = n_observed_death,
    n_deaths_with_missing_original_outcome =
      sum(death == 1L & !is.finite(original_y)),
    n_deaths_recoded_to_observed_zero = sum(death == 1L),
    contradiction_gate_enabled = isTRUE(
      mc$fail_on_death_with_observed_original_outcome %||% TRUE),
    mortality_timing_mode = as.character(mc$timing_mode %||% "fixed_window"),
    composite_definition = paste0(
      "Configured outcome set to zero when pre-outcome death is classified by: ",
      mortality_timing_rule_text(mc)),
    stringsAsFactors = FALSE)
  
  if (n_observed_death > 0L) {
    contradiction <- data.frame(
      respondent_id = main_sample[[cfg$analysis$id_var]][observed_death],
      death_indicator = death[observed_death],
      original_outcome = original_y[observed_death],
      original_outcome_source = if ("EarningsSource" %in% names(main_sample))
        as.character(main_sample$EarningsSource[observed_death]) else NA_character_,
      death_year = if (death_year_var %in% names(main_sample))
        main_sample[[death_year_var]][observed_death] else NA_integer_,
      death_month = if (death_month_var %in% names(main_sample))
        main_sample[[death_month_var]][observed_death] else NA_integer_,
      interview_year = if (!is.null(interview_year_var) &&
                           interview_year_var %in% names(main_sample))
        main_sample[[interview_year_var]][observed_death] else NA_integer_,
      interview_month = if (!is.null(interview_month_var) &&
                            interview_month_var %in% names(main_sample))
        main_sample[[interview_month_var]][observed_death] else NA_integer_,
      timing_status = if (!is.null(timing_status_var) &&
                          timing_status_var %in% names(main_sample))
        as.character(main_sample[[timing_status_var]][observed_death]) else NA_character_,
      stringsAsFactors = FALSE)
    if (isTRUE(cfg$global$save_stage_csvs %||% TRUE))
      write_run_csv(contradiction, cfg, mc$contradiction_audit_csv)
    contradiction_message <- sprintf(
      paste0("Mortality linkage contradiction: %d respondent(s) were classified as ",
             "dead before the configured outcome but had a finite original outcome. ",
             "Review mortality/interview timing before permitting zero recoding."),
      n_observed_death)
    if (isTRUE(mc$fail_on_death_with_observed_original_outcome %||% TRUE))
      stop(contradiction_message, call. = FALSE)
    warning(contradiction_message,
            " The contradiction gate is disabled, so the values will be overwritten with zero.",
            call. = FALSE)
  }
  
  out <- main_sample
  out[[outcome_var]][death == 1L] <- 0
  if ("EarningsSource" %in% names(out)) {
    out$EarningsSource <- as.character(out$EarningsSource)
    out$EarningsSource[death == 1L] <- "mortality_zero"
  }
  list(data = out, audit = audit)
}


build_main_dataset <- function(w1_all, cfg) {
  msg("\n===== STAGE: Build main dataset =====", cfg = cfg)
  id_var <- cfg$analysis$id_var
  assert_required_columns(w1_all,
                          c(id_var, cfg$analysis$cluster_var, cfg$analysis$strata_var,
                            cfg$analysis$weight_var), "w1_all")
  main_sample <- w1_all
  sample_flow <- list(wave1_merged = nrow(main_sample))
  global_missing_dictionary <- attr(w1_all, "global_missing_dictionary")
  if (is.null(global_missing_dictionary) || !length(global_missing_dictionary))
    stop("Wave-I merge is missing the frozen global missing-code dictionary; rebuild the Wave-I cache.", call. = FALSE)
  # Use the same outcome-blind, all-Wave-I dictionary for the Wave-II
  # completion diagnostic and every later preprocessing step. Do not relearn
  # semantic reserve-code rules from the completer/noncompleter comparison.
  cfg$preprocessing$global_missing_dictionary <- global_missing_dictionary
  collision_audit <- attr(w1_all, "join_suffix_collision_audit")
  strata_source_audit <- attr(w1_all, "design_strata_source_audit")
  canonical_strata_audit <- attr(w1_all, "canonical_design_field_audit")
  variable_source_registry <- get_variable_source_registry(w1_all, cfg, required = TRUE)
  cfg$preprocessing$variable_source_registry <- variable_source_registry
  full_survey_design_frame <- attr(w1_all, "full_survey_design_frame")
  if (is.null(full_survey_design_frame) || !is.data.frame(full_survey_design_frame))
    stop("Wave I merge is missing the valid-weight full survey-design frame; rebuild the Wave I cache.", call. = FALSE)
  msg(sprintf("  Input W1 merged table: %d rows x %d cols.", nrow(main_sample), ncol(main_sample)), cfg = cfg)
  if (isTRUE(cfg$global$save_stage_csvs)) {
    dict_audit <- missing_dictionary_to_data_frame(global_missing_dictionary, w1_all)
    p_dict <- write_run_csv(
      dict_audit, cfg,
      cfg$diagnostics$global_missing_dictionary_csv %||% "global_missing_code_dictionary.csv")
    msg(sprintf("  [missing dictionary] Audit written: %s", basename(p_dict)), cfg = cfg)
    if (!is.null(strata_source_audit) && is.data.frame(strata_source_audit)) {
      p_strata_source <- write_run_csv(
        strata_source_audit, cfg,
        cfg$diagnostics$design_strata_source_audit_csv %||% "design_strata_source_audit.csv")
      msg(sprintf("  [design] Stratum source audit written: %s", basename(p_strata_source)), cfg = cfg)
    }
    if (!is.null(canonical_strata_audit) && is.data.frame(canonical_strata_audit)) {
      p_strata_canonical <- write_run_csv(
        canonical_strata_audit, cfg,
        cfg$diagnostics$canonical_design_field_audit_csv %||% "canonical_design_field_audit.csv")
      msg(sprintf("  [design] Canonical stratum audit written: %s", basename(p_strata_canonical)), cfg = cfg)
    }
  }
  
  # ---- Build exposure (CES-D -> Depressed): unchanged across outcomes/waves ---
  msg("  [exposure] Reading Wave 2 CES-D items to build 'Depressed'...", cfg = cfg)
  inhome_w2 <- read_xpt_df(cfg$paths$wave2_inhome)
  mh_cols   <- cfg$exposure$cesd_items
  assert_required_columns(inhome_w2, c(id_var, mh_cols), "inhome_w2")
  main_sample <- left_join_unique(
    main_sample, inhome_w2 %>% dplyr::select(dplyr::all_of(c(id_var, mh_cols))), id_var,
    x_label = "wave1 merged sample", y_label = "wave2 Feelings Scale")
  n_before <- nrow(main_sample)
  complete_cesd <- Reduce(`&`, lapply(mh_cols, function(nm) {
    z <- to_numeric_codes(main_sample[[nm]])
    is.finite(z) & !(z %in% cfg$exposure$nonresponse_codes) & z %in% 0:3
  }))
  wave2_completion_status <- data.frame(
    AID = as.character(main_sample[[id_var]]),
    wave2_cesd_complete = as.integer(complete_cesd),
    stringsAsFactors = FALSE)
  names(wave2_completion_status)[1L] <- id_var
  if (isTRUE(cfg$diagnostics$enable_wave2_completion_diagnostic %||% TRUE)) {
    completion_diag <- build_wave2_completion_diagnostic(main_sample, complete_cesd, cfg)
    if (isTRUE(cfg$global$save_stage_csvs)) {
      write_run_csv(label_wave2_completion_descriptive(completion_diag$balance), cfg,
                    cfg$diagnostics$wave2_completion_balance_csv %||%
                      "wave2_completion_balance.csv")
      write_run_csv(label_wave2_completion_descriptive(completion_diag$summary), cfg,
                    cfg$diagnostics$wave2_completion_summary_csv %||%
                      "wave2_completion_summary.csv")
      # analysis-weighted completers vs the Wave I cohort.
      if (!is.null(completion_diag$population_check) && nrow(completion_diag$population_check))
        write_run_csv(completion_diag$population_check, cfg,
                      cfg$diagnostics$wave2_population_check_csv %||% "wave2_weight_population_check.csv")
    }
  }
  if (isTRUE(cfg$exposure$drop_missing_exposure)) {
    main_sample <- main_sample[complete_cesd, , drop = FALSE]
    msg(sprintf("  [exposure] Dropped %d of %d rows with missing/refused CES-D items; %d remain.",
                n_before - nrow(main_sample), n_before, nrow(main_sample)), cfg = cfg)
  }
  sample_flow$complete_wave2_cesd <- nrow(main_sample)
  if (isTRUE(cfg$analysis$enforce_expected_sample_gates %||% FALSE) &&
      nrow(main_sample) != as.integer(cfg$analysis$expected_complete_cesd_n))
    cohort_validation_issue(cfg,sprintf("Complete-CES-D sample gate failed: expected %d rows, found %d.",
                 as.integer(cfg$analysis$expected_complete_cesd_n), nrow(main_sample)))
  # Preserve the original storage classes of Wave-I covariates. Only the
  # explicitly documented H2FS exposure items are converted here; blanket
  # numeric coercion can silently destroy character categories and identifiers.
  main_sample <- as.data.frame(main_sample, check.names = FALSE)
  if (!setequal(cfg$exposure$reverse_score_items, c("H2FS4", "H2FS8", "H2FS11", "H2FS15")))
    stop("Exposure reverse-score item set does not match the verified Wave-II Feelings Scale specification.", call. = FALSE)
  for (col in mh_cols) {
    z <- to_numeric_codes(main_sample[[col]])
    bad <- !is.finite(z) | !(z %in% 0:3)
    if (any(bad))
      stop(sprintf("Exposure item %s contains %d retained value(s) outside 0:3 after the missing-item restriction.", col, sum(bad)), call. = FALSE)
    main_sample[[col]] <- z
  }
  for (col in cfg$exposure$reverse_score_items)
    main_sample[[col]] <- 3 - main_sample[[col]]
  main_sample$MHSum <- rowSums(main_sample[, mh_cols, drop = FALSE], na.rm = FALSE)
  if (any(!is.finite(main_sample$MHSum)) ||
      any(main_sample$MHSum < 0 | main_sample$MHSum > 57))
    stop("Constructed Wave-II Feelings Scale total escaped its theoretical 0:57 range.", call. = FALSE)
  # optional cut-off for girls.
  cut_vec <- rep(as.numeric(cfg$exposure$cutpoint), nrow(main_sample))
  cut_f <- suppressWarnings(as.numeric(cfg$exposure$cutpoint_female %||% NA_real_))
  if (length(cut_f) == 1L && is.finite(cut_f)) {
    sex_var <- cfg$exposure$sex_var %||% "BIO_SEX"
    if (!sex_var %in% names(main_sample))
      stop(sprintf("exposure$cutpoint_female needs %s in the data.", sex_var), call. = FALSE)
    female <- as.character(to_numeric_codes(main_sample[[sex_var]])) %in% "2"
    cut_vec[female] <- cut_f
    msg(sprintf("  [exposure] sex-specific cut-off (exposure$cutpoint_female): %s for girls (%d), %s otherwise.",
                format(cut_f), sum(female), format(cfg$exposure$cutpoint)), cfg = cfg)
  }
  main_sample[[cfg$analysis$exposure_var]] <-
    as.integer(main_sample$MHSum >= cut_vec)
  msg(sprintf("  [exposure] MHSum in [%d, %d]; Depressed (cutpoint=%d): %d of %d = %.2f%%.",
              min(main_sample$MHSum, na.rm = TRUE), max(main_sample$MHSum, na.rm = TRUE),
              cfg$exposure$cutpoint,
              sum(main_sample[[cfg$analysis$exposure_var]] == 1L, na.rm = TRUE),
              nrow(main_sample),
              100 * mean(main_sample[[cfg$analysis$exposure_var]], na.rm = TRUE)), cfg = cfg)
  
  if (mortality_enabled_for_wave(cfg, cfg$outcome$current_wave)) {
    mc_now <- resolve_mortality_spec(cfg, cfg$outcome$current_wave)
    msg(sprintf("  [mortality] Wave %d: deriving %s via %s...",
                cfg$outcome$current_wave, mc_now$death_before_outcome_var,
                mortality_timing_rule_text(mc_now)), cfg = cfg)
    main_sample <- merge_mortality_indicator(main_sample, cfg)
  }
  
  # ---- Build outcome via the family dispatcher ---------------------------
  msg("  [outcome] Constructing outcome via family dispatcher...", cfg = cfg)
  oc <- construct_outcome(main_sample, cfg)
  main_sample[[cfg$analysis$outcome_var]] <- oc$Y
  if (identical(cfg$outcome$family,"HoursWorked") && !is.null(oc$uncapped)) {
    if (length(oc$uncapped)!=nrow(main_sample)) stop("Uncapped hours are misaligned.")
    main_sample$.hours_uncapped <- oc$uncapped
  }
  # Verified civilian/resident status is applied later, after cohort assembly.
  # Retained interview evidence takes precedence over final field dispositions.
  if (identical(cfg$outcome$family, "Compensation") &&
      !is.null(oc$source) && length(oc$source) == nrow(main_sample)) {
    main_sample$EarningsSource <- oc$source
    if (isTRUE(cfg$global$save_stage_csvs) && !is.null(oc$audit)) {
      audit_path <- write_run_csv(
        oc$audit, cfg,
        cfg$diagnostics$earnings_construction_audit_csv %||% "earnings_construction_audit.csv")
      msg(sprintf("  [outcome] Earnings construction audit written: %s", basename(audit_path)), cfg = cfg)
    }
    attr(main_sample, "earnings_construction_audit") <- oc$audit
    sample_flow$earnings_exact_before_weight_drop <- sum(main_sample$EarningsSource == "exact")
    sample_flow$earnings_bracket_before_weight_drop <- sum(main_sample$EarningsSource == "bracket_midpoint")
    sample_flow$earnings_missing_before_weight_drop <- sum(!is.finite(main_sample[[cfg$analysis$outcome_var]]))
    sample_flow$valid_zero_exact_before_weight_drop <- sum(
      main_sample$EarningsSource == "exact" & main_sample[[cfg$analysis$outcome_var]] == 0,
      na.rm = TRUE)
  }
  if (!identical(cfg$outcome$family, "Compensation") && !is.null(oc$audit)) {
    if (isTRUE(cfg$global$save_stage_csvs))
      write_run_csv(oc$audit, cfg, "outcome_construction_audit.csv")
    attr(main_sample, "outcome_construction_audit") <- oc$audit
  }
  attr(main_sample, "outcome_support") <- oc$support %||% NULL
  # Optional policy composite for truncation by death. Deaths in the configured
  # window are observed zeros, including respondents whose original outcome was
  # missing; ordinary nondeath outcome missingness continues through delta_Y/pi.
  if (mortality_enabled_for_wave(cfg, cfg$outcome$current_wave) &&
      isTRUE(resolve_mortality_spec(cfg, cfg$outcome$current_wave)$composite_zero_at_death %||% FALSE)) {
    mortality_composite <- apply_mortality_composite(main_sample, cfg)
    main_sample <- mortality_composite$data
    attr(main_sample, "mortality_composite_audit") <- mortality_composite$audit
    mort_now <- resolve_mortality_spec(cfg, cfg$outcome$current_wave)
    sample_flow$mortality_zero_before_weight_drop <-
      sum(main_sample[[mort_now$death_before_outcome_var]] == 1L, na.rm = TRUE)
    if (isTRUE(cfg$global$save_stage_csvs))
      write_run_csv(
        mortality_composite$audit, cfg,
        resolve_mortality_spec(cfg, cfg$outcome$current_wave)$output_csv)
  }
  # Censoring indicator
  main_sample[[cfg$analysis$outcome_observed_var]] <-
    as.integer(make_observed_mask(main_sample[[cfg$analysis$outcome_var]]))
  msg(sprintf("  [outcome] %d rows with observed Y (%.1f%%); %d censored.",
              sum(main_sample[[cfg$analysis$outcome_observed_var]] == 1L),
              100 * mean(main_sample[[cfg$analysis$outcome_observed_var]]),
              sum(main_sample[[cfg$analysis$outcome_observed_var]] == 0L)), cfg = cfg)
  sample_flow$outcome_observed_before_weight_drop <-
    sum(main_sample[[cfg$analysis$outcome_observed_var]] == 1L)
  
  if (!is.null(collision_audit) && nrow(collision_audit) > 0L) {
    action_counts <- table(collision_audit$action)
    msg(sprintf(
      "  [cleanup] Audited %d Wave I .y collision column(s): %s.",
      nrow(collision_audit),
      paste(sprintf("%s=%d", names(action_counts), as.integer(action_counts)), collapse = "; ")),
      cfg = cfg)
    if (isTRUE(cfg$global$save_stage_csvs)) {
      p_collision <- write_run_csv(
        collision_audit, cfg,
        cfg$diagnostics$join_suffix_collision_audit_csv %||% "join_suffix_collision_audit.csv")
      msg(sprintf("  [cleanup] Join-suffix collision audit written: %s", basename(p_collision)), cfg = cfg)
    }
  }
  
  # v6 Fix C: drop rows with invalid sampling weights at dataset-build time
  # so every downstream stage sees the same analytic sample.
  if (isTRUE(cfg$preprocessing$drop_invalid_weights_at_build)) {
    w <- suppressWarnings(as.numeric(main_sample[[cfg$analysis$weight_var]]))
    keep_w <- is.finite(w) & w > 0
    n_drop <- sum(!keep_w); n_total <- length(w)
    sample_flow$invalid_weight_dropped <- n_drop
    if (n_drop > 0L) {
      msg(sprintf("  [weights] Dropping %d of %d rows (%.2f%%) with non-positive or missing %s.",
                  n_drop, n_total, 100 * n_drop / n_total, cfg$analysis$weight_var), cfg = cfg)
      main_sample <- main_sample[keep_w, , drop = FALSE]
      msg(sprintf("  [weights] Analytic sample now has %d rows; weights range [%.4g, %.4g].",
                  nrow(main_sample),
                  min(main_sample[[cfg$analysis$weight_var]]),
                  max(main_sample[[cfg$analysis$weight_var]])), cfg = cfg)
    } else {
      msg(sprintf("  [weights] All %d rows have valid %s (no drops).",
                  n_total, cfg$analysis$weight_var), cfg = cfg)
    }
  }
  
  design_audit <- validate_final_sample_design_fields(main_sample, cfg)
  attr(main_sample, "design_field_audit") <- design_audit
  sample_flow$strata_final <- design_audit$n_strata
  
  sample_gate_audit <- validate_expected_final_sample_gates(main_sample, cfg)
  attr(main_sample, "expected_sample_gate_audit") <- sample_gate_audit
  
  # Score before defining any analysis domain. Native missingness is retained;
  # incomplete totals are never treated as zero or silently prorated.
  main_sample$MHSum_W1 <- score_wave1_cesd(main_sample)
  global_missing_dictionary[["MHSum_W1"]] <-
    make_native_only_missing_rule(main_sample$MHSum_W1, "MHSum_W1")
  variable_source_registry <- append_derived_variable_registry(
    variable_source_registry, "MHSum_W1", paste0("H1FS", 1:19), "wave1_inhome")
  sample_flow$unrestricted_valid_weight_n <- nrow(main_sample)
  sample_flow$wave1_total_missing <- sum(!is.finite(main_sample$MHSum_W1))
  if (isTRUE(cfg$analysis$restrict_wave1_depressed)) {
    keep <- is.finite(main_sample$MHSum_W1) &
      main_sample$MHSum_W1 >= (cfg$analysis$wave1_depression_cutpoint %||% 19)
    main_sample <- main_sample[keep, , drop = FALSE]
  }
  sample_flow$after_wave1_scope_n <- nrow(main_sample)
  scope_result <- apply_exposure_mode_scope(main_sample, cfg)
  main_sample <- scope_result$data
  attr(main_sample, "exposure_mode_audit") <- scope_result$audit
  if (!is.null(scope_result$audit)) {
    sa <- scope_result$audit
    sample_flow$exposure_scope_wave3_complete_n <- sa$n_wave3_scale_complete
    sample_flow$exposure_scope_w2neg_w3pos_n <- sa$n_w2neg_w3pos
    sample_flow$exposure_scope_retained_n <- sa$n_retained
    sample_flow$exposure_scope_exposed_retained_n <- sa$exposed_retained
    msg(sprintf(paste0("  [exposure scope] %s: %d of %d retained (exposed %d of %d; comparison %d of %d); ",
                       "Wave-III-only positives among comparison completers: %d."),
                sa$exposure_mode, sa$n_retained, sa$n_before, sa$exposed_retained,
                sa$exposed_before, sa$comparison_retained, sa$comparison_before,
                sa$n_w2neg_w3pos), cfg = cfg)
    if (isTRUE(cfg$global$save_stage_csvs))
      write_run_csv(sa, cfg, "exposure_mode_audit.csv")
  }
  sample_flow$after_exposure_scope_n <- nrow(main_sample)
  status_result <- apply_verified_labor_status(main_sample, cfg)
  main_sample <- status_result$data
  attr(main_sample, "verified_labor_status_audit") <- status_result$audit
  attr(main_sample, "status_records") <- status_result$details
  sample_flow$verified_status_excluded_n <- sum(main_sample$.status_excluded)
  main_sample <- main_sample[!main_sample$.status_excluded, , drop = FALSE]
  if (!nrow(main_sample)) stop("Configured analysis scope retained no respondents.", call. = FALSE)
  # Recompute after any verified composite zeros; domain and flow below then
  # refer to exactly the rows/outcomes that enter nuisance estimation.
  main_sample[[cfg$analysis$outcome_observed_var]] <-
    as.integer(make_observed_mask(main_sample[[cfg$analysis$outcome_var]]))
  attr(main_sample, "design_field_audit") <- validate_final_sample_design_fields(main_sample, cfg)
  if (!is.null(status_result$audit))
    write_run_csv(status_result$audit, cfg, "verified_labor_status_audit.csv")
  
  weight_winsor_cap_used <- NULL
  weight_renorm_factor_used <- 1
  # winsorize sampling weights at the configured upper quantile, on the
  # FINALIZED analytic sample (clean positive weights only). This dampens the
  # influence of very-high-weight respondents. Runs after the invalid-weight
  # drop so the quantile is not distorted by zero/negative/missing weights.
  wq <- cfg$analysis$weight_winsor_quantile
  if (!is.null(wq) && is.finite(wq) && wq > 0 && wq < 1) {
    w_cur <- suppressWarnings(as.numeric(main_sample[[cfg$analysis$weight_var]]))
    cap <- unname(stats::quantile(w_cur, probs = wq, na.rm = TRUE, type = 8))
    n_wins <- sum(w_cur > cap, na.rm = TRUE)
    w_new <- pmin(w_cur, cap)
    weight_winsor_cap_used <- cap
    # Optional renormalization to preserve the original mean weight, so the
    # winsorized weights represent the same effective population total.
    if (isTRUE(cfg$analysis$weight_winsor_renormalize %||% FALSE)) {
      mean_old <- mean(w_cur, na.rm = TRUE)
      mean_new <- mean(w_new, na.rm = TRUE)
      if (is.finite(mean_new) && mean_new > 0) {
        weight_renorm_factor_used <- mean_old / mean_new
        w_new <- w_new * weight_renorm_factor_used
      }
    }
    main_sample[[cfg$analysis$weight_var]] <- w_new
    msg(sprintf("  [weights] Winsorized %d of %d weights at q%.2f (cap=%.4g); range now [%.4g, %.4g]%s.",
                n_wins, length(w_cur), wq, cap,
                min(w_new, na.rm = TRUE), max(w_new, na.rm = TRUE),
                if (isTRUE(cfg$analysis$weight_winsor_renormalize %||% FALSE)) ", renormalized to original mean" else ""),
        cfg = cfg)
  }
  
  # Preserve the complete valid-weight Wave-I survey design and mark the
  # complete-CES-D analytic sample as a domain. This lets survey::subset retain
  # PSUs outside the analytic domain when linearizing the ATT EIF, as recommended
  # for Add Health subpopulation analyses. No respondent outside the analytic
  # domain enters nuisance fitting or the point estimate.
  design_w <- suppressWarnings(as.numeric(full_survey_design_frame[[cfg$analysis$weight_var]]))
  if (!is.null(weight_winsor_cap_used))
    design_w <- pmin(design_w, weight_winsor_cap_used) * weight_renorm_factor_used
  full_survey_design_frame[[cfg$analysis$weight_var]] <- design_w
  design_ids <- as.character(full_survey_design_frame[[cfg$analysis$id_var]])
  analytic_ids <- as.character(main_sample[[cfg$analysis$id_var]])
  if (anyDuplicated(analytic_ids) || any(!analytic_ids %in% design_ids))
    stop("Final analytic respondents do not map uniquely into the full survey-design frame.", call. = FALSE)
  full_survey_design_frame$.analysis_domain <- design_ids %in% analytic_ids
  if (sum(full_survey_design_frame$.analysis_domain) != nrow(main_sample))
    stop("Survey-design domain membership does not equal the final analytic sample size.", call. = FALSE)
  match_domain <- match(analytic_ids, design_ids)
  if (!isTRUE(all.equal(
    as.numeric(full_survey_design_frame[[cfg$analysis$weight_var]][match_domain]),
    as.numeric(main_sample[[cfg$analysis$weight_var]]), tolerance = 1e-12)))
    stop("Survey-design domain weights do not match the analytic-sample weights.", call. = FALSE)
  
  sample_flow$valid_weight_final <- nrow(main_sample)
  sample_flow$treated_final <- sum(main_sample[[cfg$analysis$exposure_var]] == 1L)
  sample_flow$outcome_observed_final <- sum(main_sample[[cfg$analysis$outcome_observed_var]] == 1L)
  sample_flow$psu_final <- length(unique(main_sample[[cfg$analysis$cluster_var]]))
  sample_flow$strata_final <- length(unique(main_sample[[cfg$analysis$strata_var]]))
  sample_flow$control_final <- sum(main_sample[[cfg$analysis$exposure_var]] == 0L)
  sample_flow$outcome_missing_final <- sum(main_sample[[cfg$analysis$outcome_observed_var]] == 0L)
  sample_flow$earnings_exact_final <- if ("EarningsSource" %in% names(main_sample))
    sum(main_sample$EarningsSource == "exact") else NA_integer_
  sample_flow$earnings_bracket_final <- if ("EarningsSource" %in% names(main_sample))
    sum(main_sample$EarningsSource == "bracket_midpoint") else NA_integer_
  mort_now <- if (mortality_enabled_for_wave(cfg, cfg$outcome$current_wave)) resolve_mortality_spec(cfg, cfg$outcome$current_wave) else NULL
  sample_flow$mortality_zero_final <- if (!is.null(mort_now) && mort_now$death_before_outcome_var %in% names(main_sample))
    sum(main_sample[[mort_now$death_before_outcome_var]] == 1L) else 0L
  obs_info <- resolve_composite_observation(main_sample,cfg)
  sample_flow$contribution_verified_structural_zero <- sum(obs_info$structural_zero)
  sample_flow$contribution_mortality_zero <- sum(obs_info$source=="mortality_composite_zero")
  sample_flow$contribution_other_verified_zero <- sum(obs_info$structural_zero & obs_info$source!="mortality_composite_zero")
  sample_flow$contribution_interview_reported <- sum(obs_info$response)
  sample_flow$contribution_outcome_missing <- sum(obs_info$source=="outcome_missing")
  sample_flow$contribution_military_assigned <- sum(obs_info$source=="verified_active_duty_military_assigned")
  sample_flow$contribution_interview_observed_rate <- if (sum(obs_info$S)>0) sum(obs_info$response)/sum(obs_info$S) else NA_real_
  attr(main_sample,"composite_scope") <- obs_info$scope
  
  sample_flow$valid_zero_exact_final <- if ("EarningsSource" %in% names(main_sample))
    sum(main_sample$EarningsSource == "exact" &
          main_sample[[cfg$analysis$outcome_var]] == 0, na.rm = TRUE) else NA_integer_
  sample_flow$full_design_psu <- length(unique(full_survey_design_frame[[cfg$analysis$cluster_var]]))
  dsp_audit <- build_disposition_audit(main_sample, cfg)
  attr(main_sample, "dsp4_outcome_audit") <- dsp_audit
  if (!is.null(dsp_audit)) write_run_csv(dsp_audit, cfg,
                                         cfg$diagnostics$dsp4_outcome_audit_csv %||% "dsp4_outcome_audit.csv")
  
  # parse and cyclically encode the H1GH50 bedtime (12-hour clock
  # string) on the finalized analytic sample, before it is cached and before
  # screening.
  main_sample <- transform_time_variables_in_df(main_sample, cfg)
  # Derived bedtime sine/cosine columns use native missingness only; all raw
  # Wave I semantic rules remain the globally frozen dictionary.
  for (nm in intersect(c("H1GH50__tsin", "H1GH50__tcos"), names(main_sample))) {
    if (!nm %in% names(global_missing_dictionary))
      global_missing_dictionary[[nm]] <- make_native_only_missing_rule(main_sample[[nm]], nm)
    variable_source_registry <- append_derived_variable_registry(
      variable_source_registry, nm, "H1GH50", "wave1_inhome")
  }
  # Wave I date items -> elapsed time before the interview, on the finalized
  # analytic sample (same point and same missingness/provenance handling as H1GH50).
  date_tx <- transform_date_variables_in_df(main_sample, cfg, cohort = w1_all)
  main_sample <- date_tx$data
  if (length(date_tx$derived)) {
    not_excluded <- setdiff(canonical_role_key(wave1_date_raw_fields()),
                            canonical_role_key(cfg$analysis$extra_exclude_from_candidates))
    if (length(not_excluded))
      warning("Raw date fields still in the candidate pool: ", paste(not_excluded, collapse = ", "),
              call. = FALSE)
    for (nm in date_tx$derived) {
      if (!nm %in% names(global_missing_dictionary))
        global_missing_dictionary[[nm]] <- make_native_only_missing_rule(main_sample[[nm]], nm)
      variable_source_registry <- tryCatch(
        append_derived_variable_registry(variable_source_registry, nm,
                                         date_tx$parents[[nm]], "wave1_inhome"),
        error = function(e) {
          warning("Provenance registry entry not added for ", nm, ": ", conditionMessage(e),
                  call. = FALSE)
          variable_source_registry
        })
    }
    if (isTRUE(cfg$global$save_stage_csvs) && nrow(date_tx$audit))
      write_run_csv(date_tx$audit, cfg, cfg$diagnostics$date_elapsed_audit_csv %||% "date_elapsed_audit.csv")
  }
  
  main_sample <- canonicalize_mandatory_W_columns(main_sample, cfg)
  attr(main_sample, "global_missing_dictionary") <- global_missing_dictionary
  attr(main_sample, "variable_source_registry") <- variable_source_registry
  cfg$preprocessing$variable_source_registry <- variable_source_registry
  candidate_alias_audit <- build_candidate_alias_audit(main_sample, cfg)
  validate_candidate_governance(main_sample, cfg, candidate_alias_audit)
  attr(main_sample, "candidate_alias_audit") <- candidate_alias_audit
  if (isTRUE(cfg$global$save_stage_csvs)) {
    p_registry <- write_run_csv(
      variable_source_registry, cfg,
      cfg$causal_governance$variable_source_registry_csv %||%
        "variable_source_registry.csv")
    p_alias <- write_run_csv(
      candidate_alias_audit, cfg,
      cfg$causal_governance$candidate_alias_audit_csv %||%
        "candidate_alias_audit.csv")
    mandatory_audit <- attr(main_sample, "mandatory_W_canonicalization_audit")
    if (is.data.frame(mandatory_audit) && nrow(mandatory_audit))
      write_run_csv(
        mandatory_audit, cfg,
        cfg$causal_governance$mandatory_W_canonicalization_audit_csv %||%
          "mandatory_W_canonicalization_audit.csv")
    msg(sprintf("  [governance] Source registry written: %s", basename(p_registry)), cfg = cfg)
    msg(sprintf("  [governance] Candidate-alias audit written: %s", basename(p_alias)), cfg = cfg)
  }
  attr(main_sample, "expected_sample_gate_audit") <- sample_gate_audit
  attr(main_sample, "sample_flow") <- sample_flow
  attr(main_sample, "survey_design_frame") <- full_survey_design_frame
  attr(main_sample, "wave2_completion_status") <- wave2_completion_status
  
  msg(sprintf("===== Main dataset ready: %d rows x %d cols. =====",
              nrow(main_sample), ncol(main_sample)), cfg = cfg)
  main_sample
}

# Which columns are eligible to enter screening/estimation as W. Excludes
# the exposure, outcome, IDs, cluster, weights, outcome-observed indicator,
# and any helper columns the exposure/outcome constructors created.
get_candidate_vars <- function(df, cfg, for_screen = FALSE) {
  audit <- build_candidate_alias_audit(df, cfg)
  governed <- validate_candidate_governance(df, cfg, audit)
  cand <- governed$candidates
  # when the Wave I total score is the protected baseline
  # depression covariate, its 19 items are removed from the candidate pool.
  # Otherwise the screen can re-admit items that are near-copies of the forced
  # total and spend the column budget on them.
  # only the screening pools pass for_screen = TRUE, so the
  # items stay in balance diagnostics, fingerprints and the Wave II diagnostic.
  if (for_screen && identical(cfg$analysis$protected_W_mode %||% "items", "summary") &&
      isTRUE(cfg$final_tmle$drop_items_when_summary %||% TRUE)) {
    items <- as.character(cfg$final_tmle$protected_W_items %||% paste0("H1FS", 1:19))
    cand <- setdiff(cand, items)
  }
  if (for_screen) cand <- cand[!canonical_role_key(cand) %in% birthweight_parts_out_of_screen(cfg)]
  cand
}

birthweight_parts_out_of_screen <- function(cfg) {
  if (isTRUE(cfg$final_tmle[["drop_birthweight_parts_when_forced"]] %||% TRUE) &&
      "birthweightoz_w1" %in% tolower(get_mandatory_W(cfg))) c("PC19A_P", "PC19B_O") else character(0)
}

# =============================================================================
