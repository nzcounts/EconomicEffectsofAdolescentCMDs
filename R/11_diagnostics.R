# Summarize model fit, overlap, balance and sensitivity.
# 9) PEER-REVIEW DIAGNOSTICS
# =============================================================================
# Plain-English role: produce the standard set of figures and tables a
# reviewer will want to see alongside the headline effect. Covariate balance,
# propensity distributions, learner weights, overlap products, fold timings,
# QQ plot of the cluster-level EIC, and a CONSORT-style sample-flow CSV.


write_diag_csv <- function(x, cfg, out_dir, filename) {
  path <- build_unique_diag_path(cfg, out_dir, filename)
  write_provenance_csv_at_path(x, cfg, path, filename, row.names = FALSE)
  invisible(path)
}


read_output_metadata <- function(path, max_lines = 40L) {
  lines <- readLines(path, n = max_lines, warn = FALSE)
  lines <- lines[startsWith(lines, "#")]
  if (!length(lines)) return(setNames(character(0), character(0)))
  body <- sub("^#[[:space:]]*", "", lines)
  key <- trimws(sub(":.*$", "", body))
  val <- trimws(sub("^[^:]+:[[:space:]]*", "", body))
  stats::setNames(val, key)
}

build_output_inventory <- function(cfg) {
  root <- cfg$global$output_dir
  files <- list.files(root, recursive = TRUE, full.names = TRUE, all.files = TRUE,
                      no.. = TRUE)
  files <- files[file.info(files)$isdir %in% FALSE]
  if (!length(files)) return(data.frame())
  rows <- lapply(files, function(path) {
    rel <- substring(normalizePath(path, winslash = "/", mustWork = TRUE),
                     nchar(normalizePath(root, winslash = "/", mustWork = TRUE)) + 2L)
    ext <- tolower(tools::file_ext(path))
    meta <- if (ext == "csv") read_output_metadata(path) else character(0)
    dims <- c(NA_integer_, NA_integer_)
    if (ext == "csv") {
      z <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE,
                                    check.names = FALSE, comment.char = "#"), error = function(e) NULL)
      if (!is.null(z)) dims <- c(nrow(z), ncol(z))
    }
    data.frame(
      relative_path = rel,
      extension = ext,
      bytes = unname(file.info(path)$size),
      md5 = unname(tools::md5sum(path)),
      n_rows = dims[1L], n_columns = dims[2L],
      run_id = unname(meta["Run ID"] %||% NA_character_),
      script_md5 = unname(meta["Script MD5"] %||% NA_character_),
      analysis_spec_md5 = unname(meta["Analysis spec"] %||% NA_character_),
      resolved_run_config_md5 = unname(meta["Run config"] %||% NA_character_),
      outcome_definition = unname(meta["Outcome def"] %||% NA_character_),
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

validate_output_bundle <- function(cfg, inventory = NULL) {
  if (is.null(inventory)) inventory <- build_output_inventory(cfg)
  csv <- inventory[inventory$extension == "csv", , drop = FALSE]
  if (!nrow(csv)) stop("Output-bundle validation found no CSV outputs.", call. = FALSE)
  expected <- c(
    run_id = cfg$global$run_id,
    script_md5 = get_frozen_source_fingerprint(cfg)$md5,
    analysis_spec_md5 = get_frozen_config_hash(cfg, "analysis"),
    resolved_run_config_md5 = get_frozen_config_hash(cfg, "resolved"),
    outcome_definition = cfg$provenance$outcome_definition)
  for (nm in names(expected)) {
    vals <- csv[[nm]]
    missing <- is.na(vals) | !nzchar(trimws(vals))
    if (any(missing))
      stop("Output-bundle validation found CSV file(s) without ", nm, ": ",
           paste(csv$relative_path[missing], collapse = ", "), call. = FALSE)
    bad <- vals != expected[[nm]]
    if (any(bad))
      stop("Output-bundle validation found mixed ", nm, " values in: ",
           paste(csv$relative_path[bad], collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

build_diagnostic_fit_bundle <- function(cfg, main_df, tmle_fit) {
  cfg <- adopt_fit_g_bound(cfg,tmle_fit)

  if (is.null(tmle_fit) || is.null(tmle_fit$att_components))
    stop("Diagnostic bundle requires a completed ATT fit.", call. = FALSE)
  ac <- tmle_fit$att_components
  n <- nrow(main_df)
  id_main <- main_df[[cfg$analysis$id_var]]
  id_fit <- tmle_fit$respondent_ids
  if (is.null(id_fit) || length(id_fit) != n ||
      !identical(as.character(id_main), as.character(id_fit)))
    stop("Diagnostic bundle row order does not match the fitted respondent IDs.",
         call. = FALSE)
  required_vectors <- list(
    outer_fold = tmle_fit$outer_fold, treatment = ac$A,
    outcome_observed = ac$delta_Y, survey_weight = ac$weights,
    cluster = ac$cluster, strata = ac$strata, outcome_raw = ac$Y_raw,
    outcome_bounded = ac$Y_bounded_orig, g = ac$gn, g_raw = ac$gn_raw,
    pi_A = ac$pi_AW, pi_A_raw = ac$pi_AW_raw, pi_1 = ac$pi_1W,
    pi_0 = ac$pi_0W, Q1_targeted = ac$Qbar1W_orig,
    Q0_targeted = ac$Qbar0W_orig, Q_A_targeted = ac$QbarAW_orig,
    att_influence_function = ac$D_att,
    att_mu1_influence_function = ac$D_mu1,
    att_mu0_influence_function = ac$D_mu0)
  bad_length <- names(required_vectors)[vapply(
    required_vectors, function(z) is.null(z) || length(z) != n, logical(1))]
  if (length(bad_length))
    stop("Diagnostic bundle has missing or misaligned fitted vectors: ",
         paste(bad_length, collapse = ", "), call. = FALSE)
  list(
    restricted_use_notice = paste0(
      "Contains respondent- and cluster-linked derived Add Health data. ",
      "Keep inside the restricted-use environment."),
    provenance = cfg$provenance,
    run_id = cfg$global$run_id,
    result = tmle_fit$result,
    respondent_id = main_df[[cfg$analysis$id_var]],
    outer_fold = tmle_fit$outer_fold,
    treatment = ac$A,
    outcome_observed = ac$delta_Y,
    survey_weight = ac$weights,
    cluster = ac$cluster,
    strata = ac$strata,
    outcome_raw = ac$Y_raw,
    outcome_bounded = ac$Y_bounded_orig,
    g = ac$gn, g_raw = ac$gn_raw,
    pi_A = ac$pi_AW, pi_A_raw = ac$pi_AW_raw,
    pi_1 = ac$pi_1W, pi_0 = ac$pi_0W,
    Q1_targeted = ac$Qbar1W_orig,
    Q0_targeted = ac$Qbar0W_orig,
    Q_A_targeted = ac$QbarAW_orig,
    att_influence_function = ac$D_att,
    att_mu1_influence_function = ac$D_mu1,
    att_mu0_influence_function = ac$D_mu0,
    schema="addhealth_diagnostic_bundle_v2",
    complete_fit=tmle_fit, resolved_cfg=cfg,
    diagnostic_W_by_fold=tmle_fit$diagnostic_W_by_fold,
    Q1_initial_bounded = tmle_fit$Qbar1W,
    Q0_initial_bounded = tmle_fit$Qbar0W,
    Q_A_initial_bounded = tmle_fit$QbarAW,
    Q0_initial_orig = ac$Qbar0W_initial_orig,
    y_lower = tmle_fit$y_lower, y_upper = tmle_fit$y_upper,
    y_range = tmle_fit$y_range,
    g_uncalibrated = ac$gn_uncalibrated,
    pi_A_uncalibrated = ac$pi_AW_uncalibrated,
    pi_1_raw = tmle_fit$pi_1W_raw, pi_0_raw = tmle_fit$pi_0W_raw,
    pi_AW_alt_raw = tmle_fit$pi_AW_alt_raw,
    pi_1_alt_raw = tmle_fit$pi_1W_alt_raw,
    pi_0_alt_raw = tmle_fit$pi_0W_alt_raw,
    pi_alt_status = tmle_fit$pi_alt_status,
    structural_zero = tmle_fit$structural_zero,
    eligibility=tmle_fit$eligibility, military=tmle_fit$military,
    known1W=tmle_fit$known1W, known0W=tmle_fit$known0W, assigned_value=tmle_fit$assigned_value,
    structural_zero_source = tmle_fit$structural_zero_source,
    epsilon_mu1 = ac$eps_mu1, epsilon_mu0 = ac$eps_mu0,
    epsilon_att = ac$eps_att,
    g_lower_used = cfg$final_tmle$g_lower, g_upper_used = cfg$final_tmle$g_upper,
    pi_lower_used = cfg$final_tmle$pi_lower, pi_upper_used = cfg$final_tmle$pi_upper,
    g_calibration_audit = ac$g_calibration_audit,
    run_manifest = tmle_fit$run_manifest,
    superlearner_log = tmle_fit$sl_log,
    selection_log = tmle_fit$selection_log,
    selected_by_fold = tmle_fit$selected_by_fold,
    survey_design_frame = attr(main_df, "survey_design_frame", exact = TRUE))
}

build_manuscript_summary <- function(cfg, main_df, tmle_fit) {
  rr <- tmle_fit$result[1L, , drop = FALSE]
  flow <- attr(main_df, "sample_flow") %||% list()
  for (nm in names(flow)) rr[[paste0("flow_", nm)]] <- flow[[nm]]
  rr$run_id <- cfg$global$run_id
  rr$pipeline_version <- cfg$global$version
  rr$script_md5 <- get_frozen_source_fingerprint(cfg)$md5
  rr$analysis_spec_md5 <- get_frozen_config_hash(cfg, "analysis")
  rr$resolved_run_config_md5 <- get_frozen_config_hash(cfg, "resolved")
  rr$outcome_definition <- cfg$provenance$outcome_definition
  rr
}


kish_eff_n <- function(w) {
  w <- as.numeric(w)
  w <- w[is.finite(w) & w > 0]
  if (length(w) == 0L) return(NA_real_)
  sum(w)^2 / sum(w^2)
}

weighted_mean_safe <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  stats::weighted.mean(x[ok], w[ok])
}

weighted_var_safe <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (sum(ok) < 2L) return(NA_real_)
  ww <- w[ok] / sum(w[ok])
  mu <- sum(ww * x[ok])
  sum(ww * (x[ok] - mu)^2)
}

weighted_auc_tie_corrected <- function(y, score, w) {
  y <- as.integer(y)
  score <- as.numeric(score)
  w <- as.numeric(w)
  ok <- !is.na(y) & y %in% c(0L, 1L) & is.finite(score) &
    is.finite(w) & w > 0
  y <- y[ok]; score <- score[ok]; w <- w[ok]
  if (!length(y) || length(unique(y)) < 2L) return(NA_real_)
  pos_total <- sum(w[y == 1L])
  neg_total <- sum(w[y == 0L])
  den <- pos_total * neg_total
  if (!is.finite(den) || den <= 0) return(NA_real_)
  
  ord <- order(score, na.last = NA)
  y <- y[ord]; score <- score[ord]; w <- w[ord]
  runs <- rle(score)
  ends <- cumsum(runs$lengths)
  starts <- c(1L, head(ends, -1L) + 1L)
  neg_below <- 0
  concordant <- 0
  for (jj in seq_along(starts)) {
    ii <- starts[jj]:ends[jj]
    pos_w <- sum(w[ii][y[ii] == 1L])
    neg_w <- sum(w[ii][y[ii] == 0L])
    concordant <- concordant + pos_w * (neg_below + 0.5 * neg_w)
    neg_below <- neg_below + neg_w
  }
  pmin(pmax(concordant / den, 0), 1)
}

# a diagnostic that returns a data frame whose status column says it is
# disabled (for example "residual_Q_disabled") is logged as skipped_disabled, not success.
diagnostic_returned_disabled <- function(value) {
  is.data.frame(value) && nrow(value) > 0L && "status" %in% names(value) &&
    all(grepl("disabled", as.character(value$status), fixed = TRUE))
}

# small-count suppression for published person counts, off by default
# (diagnostics$suppress_small_counts). Counts from 1 to small_count_min_n - 1 in the NAMED
# person-count columns become NA and small_count_suppressed flags the row. Never applied by
# column-name pattern (that would also blank fold counts).
suppress_small_counts <- function(df, cols, cfg, min_n = NULL) {
  if (!isTRUE(cfg$diagnostics$suppress_small_counts %||% FALSE) || !is.data.frame(df) || !nrow(df))
    return(df)
  min_n <- as.numeric(min_n %||% cfg$diagnostics$small_count_min_n %||% 10)
  cols <- intersect(as.character(cols), names(df))
  if (!length(cols)) return(df)
  flag <- rep(FALSE, nrow(df))
  for (cc in cols) {
    v <- suppressWarnings(as.numeric(df[[cc]]))
    hit <- is.finite(v) & v >= 1 & v < min_n
    if (any(hit)) { df[[cc]][hit] <- NA; flag <- flag | hit }
  }
  df$small_count_suppressed <- flag
  df
}
review_person_count_columns <- function(name) {
  switch(name,
         cal_region = , cal_losses = c("n", "n_treated", "n_controls"),
         mnar_two_part = c("excluded_eligible_missing", "n_unresolved_treated", "n_unresolved_control"),
         character(0))
}

# the Wave II completion outputs are descriptive. Their completion-model
# screening is not nested within folds (the reported AUC may be optimistic) and the estimator
# does not use them.
label_wave2_completion_descriptive <- function(df) {
  if (!is.data.frame(df) || !nrow(df)) return(df)
  df$interpretation <- paste0("descriptive only: completion-model screening not nested within ",
                              "folds (AUC may be optimistic); not used by the estimator")
  df
}

capture_optional_diagnostic <- function(label, fun) {
  started <- proc.time()[3]
  tryCatch({
    value <- fun()
    list(
      value = value,
      status = data.frame(
        diagnostic = as.character(label),
        status = if (diagnostic_returned_disabled(value)) "skipped_disabled" else "success",
        seconds = proc.time()[3] - started, error = NA_character_,
        stringsAsFactors = FALSE))
  }, error = function(e) {
    message(sprintf("WARNING: Optional diagnostic '%s' failed: %s", label,
                    conditionMessage(e)))
    list(
      value = NULL,
      status = data.frame(
        diagnostic = as.character(label), status = "failed",
        seconds = proc.time()[3] - started,
        error = conditionMessage(e), stringsAsFactors = FALSE))
  })
}

balance_factor_levels <- function(x, group, w_pre, w_post, variable, comparison) {
  group <- as.integer(group)
  if (!all(group %in% c(0L, 1L)))
    stop("Balance group must be coded 0/1.", call. = FALSE)
  if (is.numeric(x) || is.integer(x)) return(data.frame())

  x_chr <- as.character(x)
  x_chr[is.na(x_chr)] <- "Missing"
  ff <- factor(x_chr)
  levs <- levels(ff)
  if (length(levs) < 2L) return(data.frame())

  prevalences <- function(w, z) {
    ok1 <- group == 1L & is.finite(w) & w > 0
    ok0 <- group == 0L & is.finite(w) & w > 0
    if (sum(ok1) < 5L || sum(ok0) < 5L) return(c(NA_real_, NA_real_))
    c(stats::weighted.mean(z[ok1], w[ok1]), stats::weighted.mean(z[ok0], w[ok0]))
  }
  rows <- lapply(levs, function(lev) {
    z <- as.integer(ff == lev)
    p_pre <- prevalences(w_pre, z); p_post <- prevalences(w_post, z)
    sd_of <- function(p) { pp <- mean(p); s <- sqrt(pp * (1 - pp)); if (is.finite(s) && s > 0) s else NA_real_ }
    sd_pooled <- sd_of(p_pre)
    sd_fixed <- if (identical(balance_sd_mode(), "group1")) sd_of(p_pre[1L]) else sd_pooled   
    if (is.na(sd_fixed)) sd_fixed <- sd_pooled
    smd_pre <- (p_pre[1L] - p_pre[2L]) / sd_fixed
    smd_post <- (p_post[1L] - p_post[2L]) / sd_fixed
    smd_post_moving <- (p_post[1L] - p_post[2L]) / sd_of(p_post)
    data.frame(
      comparison = comparison, variable = variable, level = lev,
      stage = c("pre", "post"),
      prevalence_group1 = c(p_pre[1L], p_post[1L]), prevalence_group0 = c(p_pre[2L], p_post[2L]),
      smd = c(smd_pre, smd_post), abs_smd = abs(c(smd_pre, smd_post)),
      smd_moving_sd = c(smd_pre, smd_post_moving),
      smd_pooled_sd = c(p_pre[1L] - p_pre[2L], p_post[1L] - p_post[2L]) / sd_pooled,   
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out[order(match(out$stage, c("pre", "post"))), , drop = FALSE]
}

balance_sd_mode <- function() getOption("addhealth.balance_sd_denominator", "group1")

# weighted two-sample Kolmogorov-Smirnov statistic, the largest
# vertical distance between the two groups' weighted empirical distribution functions.
weighted_ks_statistic <- function(x1, w1, x0, w0) {
  if (length(x1) < 2L || length(x0) < 2L || sum(w1) <= 0 || sum(w0) <= 0) return(NA_real_)
  pts <- sort(unique(c(x1, x0)))
  m1 <- numeric(length(pts)); m0 <- numeric(length(pts))
  s1 <- rowsum(w1, match(x1, pts)); s0 <- rowsum(w0, match(x0, pts))
  m1[as.integer(rownames(s1))] <- s1[, 1L]
  m0[as.integer(rownames(s0))] <- s0[, 1L]
  max(abs(cumsum(m1) / sum(w1) - cumsum(m0) / sum(w0)))
}

# extended = FALSE skips the moving-SD SMD, variance ratios and KS
# statistics (used by the all-candidate scan, which keeps only the SMDs).
balance_one_variable <- function(x, group, w_pre, w_post, variable, extended = TRUE) {
  group <- as.integer(group)
  if (!all(group %in% c(0L, 1L)))
    stop("Balance group must be coded 0/1.", call. = FALSE)
  if (is.numeric(x) || is.integer(x)) {
    xx <- suppressWarnings(as.numeric(x))
    observed <- is.finite(xx)
    ok_of <- function(w, g) group == g & observed & is.finite(w) & w > 0
    enough <- function(w) sum(ok_of(w, 1L)) >= 5L && sum(ok_of(w, 0L)) >= 5L
    group_var <- function(w, g) { ok <- ok_of(w, g); weighted_var_safe(xx[ok], w[ok]) }
    sd_pooled <- if (enough(w_pre)) sqrt(mean(c(group_var(w_pre, 1L), group_var(w_pre, 0L)), na.rm = TRUE)) else NA_real_
    if (!is.finite(sd_pooled) || sd_pooled <= 0) sd_pooled <- NA_real_
    # group 1's SD before weighting by default (pooled where it is not positive).
    sd_fixed <- if (identical(balance_sd_mode(), "group1") && enough(w_pre)) sqrt(group_var(w_pre, 1L)) else sd_pooled
    if (!is.finite(sd_fixed) || sd_fixed <= 0) sd_fixed <- sd_pooled
    mean_diff <- function(w) {
      if (!enough(w)) return(NA_real_)
      ok1 <- ok_of(w, 1L); ok0 <- ok_of(w, 0L)
      stats::weighted.mean(xx[ok1], w[ok1]) - stats::weighted.mean(xx[ok0], w[ok0])
    }
    smd_moving <- function(w) {
      if (!enough(w)) return(NA_real_)
      sp <- sqrt(mean(c(group_var(w, 1L), group_var(w, 0L)), na.rm = TRUE))
      if (!is.finite(sp) || sp <= 0) return(NA_real_)
      mean_diff(w) / sp
    }
    variance_ratio <- function(w) {
      if (!enough(w)) return(NA_real_)
      v0 <- group_var(w, 0L)
      if (!is.finite(v0) || v0 <= 0) return(NA_real_)
      group_var(w, 1L) / v0
    }
    ks <- function(w) {
      if (!enough(w)) return(NA_real_)
      ok1 <- ok_of(w, 1L); ok0 <- ok_of(w, 0L)
      weighted_ks_statistic(xx[ok1], w[ok1], xx[ok0], w[ok0])
    }
    miss <- as.integer(!observed)
    miss_prev <- function(w) {
      ok1 <- group == 1L & is.finite(w) & w > 0
      ok0 <- group == 0L & is.finite(w) & w > 0
      if (sum(ok1) < 5L || sum(ok0) < 5L) return(c(NA_real_, NA_real_))
      c(stats::weighted.mean(miss[ok1], w[ok1]), stats::weighted.mean(miss[ok0], w[ok0]))
    }
    mp_pre <- miss_prev(w_pre); mp_post <- miss_prev(w_post)
    miss_sd <- { pp <- mean(mp_pre); sqrt(pp * (1 - pp)) }
    missing_smd <- function(p) {
      if (anyNA(p)) return(NA_real_)
      if (!is.finite(miss_sd) || miss_sd <= 0) return(if (isTRUE(all.equal(p[1L], p[2L]))) 0 else NA_real_)
      (p[1L] - p[2L]) / miss_sd
    }
    obs1 <- group == 1L & observed
    obs0 <- group == 0L & observed
    ess <- function(mask, w) kish_eff_n(w[mask & is.finite(w) & w > 0])
    ess_pre_1 <- ess(obs1, w_pre); ess_pre_0 <- ess(obs0, w_pre)
    ess_post_1 <- ess(obs1, w_post); ess_post_0 <- ess(obs0, w_post)
    post_ess <- c(ess_post_1, ess_post_0)
    sparse <- sum(obs1) < 5L || sum(obs0) < 5L ||
      any(!is.finite(post_ess) | post_ess < 5)
    return(data.frame(
      variable = variable, type = "numeric",
      smd_pre = mean_diff(w_pre) / sd_fixed, smd_post = mean_diff(w_post) / sd_fixed,
      smd_pre_pooled_sd = mean_diff(w_pre) / sd_pooled, smd_post_pooled_sd = mean_diff(w_post) / sd_pooled,   
      max_level = NA_character_,
      n_observed_group1 = sum(obs1), n_observed_group0 = sum(obs0),
      ess_observed_group1_pre = ess_pre_1,
      ess_observed_group0_pre = ess_pre_0,
      ess_observed_group1_post = ess_post_1,
      ess_observed_group0_post = ess_post_0,
      missing_smd_pre = missing_smd(mp_pre),
      missing_smd_post = missing_smd(mp_post),
      sparse_observed_support = sparse,
      smd_post_moving_sd = if (extended) smd_moving(w_post) else NA_real_,
      variance_ratio_pre = if (extended) variance_ratio(w_pre) else NA_real_,
      variance_ratio_post = if (extended) variance_ratio(w_post) else NA_real_,
      ks_pre = if (extended) ks(w_pre) else NA_real_, ks_post = if (extended) ks(w_post) else NA_real_,
      stringsAsFactors = FALSE))
  }

  level_rows <- balance_factor_levels(x, group, w_pre, w_post, variable, "")
  if (!nrow(level_rows)) return(NULL)
  pre <- level_rows[level_rows$stage == "pre", , drop = FALSE]
  post <- level_rows[level_rows$stage == "post", , drop = FALSE]
  idx_pre <- if (any(is.finite(pre$smd))) which.max(pre$abs_smd) else NA_integer_
  idx_post <- if (any(is.finite(post$smd))) which.max(post$abs_smd) else NA_integer_
  # effective sizes of the reported (worst) level in each group, so the
  # love-plot sparsity rule applies to factors as to numeric variables.
  x_lev <- as.character(x); x_lev[is.na(x_lev)] <- "Missing"
  level_ess <- function(wv, idx, tabl) {
    if (is.na(idx)) return(c(NA_real_, NA_real_))
    in_l <- x_lev == tabl$level[idx]
    c(kish_eff_n(wv[group == 1L & in_l]), kish_eff_n(wv[group == 0L & in_l]))
  }
  ess_lev_pre <- level_ess(w_pre, idx_pre, pre)
  ess_lev_post <- level_ess(w_post, idx_post, post)
  data.frame(
    variable = variable, type = "factor",
    smd_pre = if (is.na(idx_pre)) NA_real_ else pre$smd[idx_pre],
    smd_post = if (is.na(idx_post)) NA_real_ else post$smd[idx_post],
    smd_pre_pooled_sd = if (is.na(idx_pre)) NA_real_ else pre$smd_pooled_sd[idx_pre],   
    smd_post_pooled_sd = if (is.na(idx_post)) NA_real_ else post$smd_pooled_sd[idx_post],
    max_level = if (is.na(idx_post)) NA_character_ else post$level[idx_post],
    n_observed_group1 = NA_integer_, n_observed_group0 = NA_integer_,
    ess_observed_group1_pre = ess_lev_pre[1L], ess_observed_group0_pre = ess_lev_pre[2L],
    ess_observed_group1_post = ess_lev_post[1L], ess_observed_group0_post = ess_lev_post[2L],
    missing_smd_pre = NA_real_, missing_smd_post = NA_real_,
    sparse_observed_support = NA,
    smd_post_moving_sd = if (is.na(idx_post)) NA_real_ else post$smd_moving_sd[idx_post],
    variance_ratio_pre = NA_real_, variance_ratio_post = NA_real_,
    ks_pre = NA_real_, ks_post = NA_real_,
    stringsAsFactors = FALSE)
}

prepare_balance_variable <- function(x, rule, cfg_pre) {
  masks <- missing_masks_from_rule(x, rule)
  if (isTRUE(rule$as_factor)) {
    xc <- if (isTRUE(rule$numeric_coded)) as.character(masks$numeric) else as.character(x)
    xc[masks$general] <- cfg_pre$factor_missing_label %||% "Missing"
    xc[masks$skip] <- cfg_pre$factor_skip_label %||% "Skip"
    return(factor(xc))
  }
  z <- masks$numeric
  z[masks$general | masks$skip] <- NA_real_
  z
}

make_balance_table <- function(df, cfg, group, post_weights, label,
                               priority_vars = character(0), sd_denominator = "pooled") {
  old_sd <- options(addhealth.balance_sd_denominator = sd_denominator)
  on.exit(options(old_sd), add = TRUE)
  cand_all <- get_candidate_vars(df, cfg)
  priority_vars <- unique(intersect(as.character(priority_vars), cand_all))
  w_pre <- suppressWarnings(as.numeric(df[[cfg$analysis$weight_var]]))
  w_pre[!is.finite(w_pre) | w_pre <= 0] <- NA_real_
  w_post <- as.numeric(post_weights)
  w_post[!is.finite(w_post) | w_post <= 0] <- NA_real_
  if (length(group) != nrow(df) || length(w_post) != nrow(df))
    stop("Balance inputs have inconsistent row counts.", call. = FALSE)
  
  scan_started <- proc.time()[3]
  progress_every <- as.integer(cfg$diagnostics$balance_progress_every %||% 500L)
  if (!is.finite(progress_every) || progress_every < 1L) progress_every <- 500L
  msg(sprintf("  [diag] %s: scanning balance for %d eligible candidates...",
              label, length(cand_all)), cfg = cfg)
  
  # Cache each candidate's summary for this exact (group, pre-weight,
  # post-weight) comparison. The detailed table reuses these summaries rather
  # than recalculating the same balance statistic after ranking candidates.
  all_scan_rows <- vector("list", length(cand_all))
  all_scan_details <- vector("list", length(cand_all))
  names(all_scan_details) <- cand_all
  for (jj in seq_along(cand_all)) {
    v <- cand_all[jj]
    rule <- get_missing_rule(df[[v]], cfg$preprocessing, variable_name = v)
    x_bal <- prepare_balance_variable(df[[v]], rule, cfg$preprocessing)
    ans <- tryCatch(
      balance_one_variable(x_bal, group, w_pre, w_post, v, extended = FALSE),   
      error = function(e) NULL)
    all_scan_details[v] <- list(ans)
    if (is.null(ans)) {
      all_scan_rows[[jj]] <- data.frame(
        variable = v, smd_pre = NA_real_, smd_post = NA_real_,
        abs_smd_pre = NA_real_, abs_smd_post = NA_real_,
        max_abs_smd = NA_real_, stringsAsFactors = FALSE)
    } else {
      vals <- abs(c(ans$smd_pre[1L], ans$smd_post[1L]))
      mx <- if (any(is.finite(vals))) max(vals[is.finite(vals)]) else NA_real_
      all_scan_rows[[jj]] <- data.frame(
        variable = v, smd_pre = ans$smd_pre[1L],
        smd_post = ans$smd_post[1L],
        abs_smd_pre = abs(ans$smd_pre[1L]),
        abs_smd_post = abs(ans$smd_post[1L]),
        max_abs_smd = mx, stringsAsFactors = FALSE)
    }
    if (jj %% progress_every == 0L || jj == length(cand_all)) {
      msg(sprintf("  [diag] %s: completed %d/%d candidate balance summaries (%.1fs).",
                  label, jj, length(cand_all), proc.time()[3] - scan_started),
          cfg = cfg)
    }
  }
  all_scan <- do.call(rbind, all_scan_rows)
  ranking_score <- all_scan$max_abs_smd
  ranking_score[!is.finite(ranking_score)] <- -Inf
  scan_seconds <- proc.time()[3] - scan_started
  
  remaining <- setdiff(cand_all, priority_vars)
  max_bal <- as.integer(cfg$diagnostics$max_balance_variables %||% length(cand_all))
  n_fill <- max(0L, max_bal - length(priority_vars))
  rem_score <- ranking_score[match(remaining, all_scan$variable)]
  ranked_remaining <- remaining[order(rem_score, decreasing = TRUE, na.last = TRUE)]
  cand <- unique(c(priority_vars, head(ranked_remaining, n_fill)))
  if (length(priority_vars) > max_bal) {
    message(sprintf(
      "  [diag] Balance table for %s retains all %d priority variables, exceeding diagnostics$max_balance_variables=%d.",
      label, length(priority_vars), max_bal))
  } else if (length(cand_all) > length(cand)) {
    message(sprintf(
      "  [diag] Balance table for %s includes all %d priority variables plus %d additional variables (%d of %d total candidates).",
      label, length(priority_vars), length(cand) - length(priority_vars),
      length(cand), length(cand_all)))
  }
  
  rows <- list(); level_rows <- list()
  for (v in cand) {
    ans <- NULL   # recomputed here with the extended statistics
    if (is.null(ans)) {
      rule <- get_missing_rule(df[[v]], cfg$preprocessing, variable_name = v)
      x_bal <- prepare_balance_variable(df[[v]], rule, cfg$preprocessing)
      ans <- tryCatch(
        balance_one_variable(x_bal, group, w_pre, w_post, v),
        error = function(e) stop(sprintf(
          "Balance calculation failed for '%s' in %s: %s",
          v, label, conditionMessage(e)), call. = FALSE))
    }
    if (!is.null(ans)) rows[[v]] <- ans
    
    # Factor-level output is intentionally computed only for the detailed
    # subset. Numeric/factor summary rows above are reused from the all-scan.
    rule <- get_missing_rule(df[[v]], cfg$preprocessing, variable_name = v)
    x_bal <- prepare_balance_variable(df[[v]], rule, cfg$preprocessing)
    if (!(is.numeric(x_bal) || is.integer(x_bal))) {
      lev <- tryCatch(
        balance_factor_levels(x_bal, group, w_pre, w_post, v, label),
        error = function(e) stop(sprintf(
          "Factor-level balance failed for '%s' in %s: %s",
          v, label, conditionMessage(e)), call. = FALSE))
      if (nrow(lev)) level_rows[[v]] <- lev
    }
  }
  out <- if (length(rows)) do.call(rbind, rows) else NULL
  levels_out <- if (length(level_rows)) do.call(rbind, level_rows) else data.frame()
  if (is.null(out) || nrow(out) == 0L) {
    out <- data.frame(
      comparison = character(0), variable = character(0), type = character(0),
      smd_pre = numeric(0), smd_post = numeric(0),
      smd_pre_pooled_sd = numeric(0), smd_post_pooled_sd = numeric(0),   
      abs_smd_pre = numeric(0), abs_smd_post = numeric(0),
      max_level = character(0),
      n_observed_group1 = integer(0), n_observed_group0 = integer(0),
      ess_observed_group1_pre = numeric(0),
      ess_observed_group0_pre = numeric(0),
      ess_observed_group1_post = numeric(0),
      ess_observed_group0_post = numeric(0),
      missing_smd_pre = numeric(0), missing_smd_post = numeric(0),
      sparse_observed_support = logical(0),
      smd_post_moving_sd = numeric(0),
      variance_ratio_pre = numeric(0), variance_ratio_post = numeric(0),
      ks_pre = numeric(0), ks_post = numeric(0),
      love_plot_eligible = logical(0),
      love_plot_exclusion_reason = character(0))
    attr(out, "factor_level_balance") <- levels_out
    attr(out, "all_candidate_balance_scan") <- all_scan
    attr(out, "balance_scan_seconds") <- scan_seconds
    attr(out, "balance_scan_n_candidates") <- length(cand_all)
    return(out)
  }
  out$comparison <- label
  out$abs_smd_pre <- abs(out$smd_pre)
  out$abs_smd_post <- abs(out$smd_post)
  out <- out[, c(
    "comparison", "variable", "type", "smd_pre", "smd_post",
    "smd_pre_pooled_sd", "smd_post_pooled_sd",   
    "abs_smd_pre", "abs_smd_post", "max_level",
    "n_observed_group1", "n_observed_group0",
    "ess_observed_group1_pre", "ess_observed_group0_pre",
    "ess_observed_group1_post", "ess_observed_group0_post",
    "missing_smd_pre", "missing_smd_post",
    "sparse_observed_support",
    "smd_post_moving_sd", "variance_ratio_pre", "variance_ratio_post", "ks_pre", "ks_post")]
  max_abs <- pmax(out$abs_smd_pre, out$abs_smd_post, na.rm = TRUE)
  max_abs[!is.finite(max_abs)] <- -Inf
  out <- out[order(-max_abs), , drop = FALSE]
  attr(out, "factor_level_balance") <- levels_out
  attr(out, "all_candidate_balance_scan") <- all_scan
  attr(out, "balance_scan_seconds") <- scan_seconds
  attr(out, "balance_scan_n_candidates") <- length(cand_all)
  out
}

forced_confounder_descriptives <- function(df,cfg) {
  vars <- get_mandatory_W(cfg)
  assert_required_columns(df,vars,"forced-confounder descriptive dataset")
  A <- normalize_binary_var(df[[cfg$analysis$exposure_var]],"descriptive exposure")
  w <- as.numeric(df[[cfg$analysis$weight_var]])
  cl <- as.character(df[[cfg$analysis$cluster_var]])
  if (length(w)!=nrow(df) || any(!is.finite(w) | w<=0)) stop("Invalid descriptive weights.")
  groups <- list(all=seq_len(nrow(df)), control=which(A==0L), treated=which(A==1L))
  numeric_rows <- list(); category_rows <- list(); coverage <- list()
  probs <- c(0,.01,.05,.25,.5,.75,.95,.99,1)
  qnames <- c("min","p01","p05","p25","median","p75","p95","p99","max")
  ess <- function(z) if(length(z) && sum(z)>0) sum(z)^2/sum(z^2) else 0
  for (v in vars) {
    rule <- get_missing_rule(df[[v]],cfg$preprocessing,variable_name=v)
    masks <- missing_masks_from_rule(df[[v]],rule)
    x <- prepare_balance_variable(df[[v]],rule,cfg$preprocessing)
    miss <- masks$general; skip <- masks$skip & !miss
    observed <- !miss & !skip & !is.na(x)
    if (is.numeric(x)) observed <- observed & is.finite(x)
    coverage[[length(coverage)+1L]] <- data.frame(variable=v,type=if(is.numeric(x)) "numeric" else "categorical",
      protected=v %in% resolve_protected_W(cfg),n_total=nrow(df),n_observed=sum(observed),
      n_general_missing=sum(miss),n_skip=sum(skip),n_other_unobserved=sum(!observed & !miss & !skip))
    for (g in names(groups)) {
      ii <- groups[[g]]; jj <- ii[observed[ii]]; ww <- w[ii]; wj <- w[jj]
      common <- data.frame(variable=v,group=g,n_total=length(ii),weight_total=sum(ww),
        n_observed=length(jj),weight_observed=sum(wj),observed_ess=ess(wj),
        observed_psus=length(unique(cl[jj])),n_general_missing=sum(miss[ii]),
        n_skip=sum(skip[ii]),n_other_unobserved=sum(!observed[ii] & !miss[ii] & !skip[ii]),
        missing_pct=100*mean(!observed[ii]),weighted_missing_pct=100*sum(ww[!observed[ii]])/sum(ww),
        weighted_general_missing_pct=100*sum(ww[miss[ii]])/sum(ww),
        weighted_skip_pct=100*sum(ww[skip[ii]])/sum(ww),
        weighted_other_unobserved_pct=100*sum(ww[!observed[ii] & !miss[ii] & !skip[ii]])/sum(ww))
      if (is.numeric(x)) {
        z <- x[jj]; q <- wq <- rep(NA_real_,length(probs)); mu <- sd0 <- wm <- ws <- NA_real_
        if(length(z)) {
          mu <- mean(z); sd0 <- if(length(z)>1L) stats::sd(z) else NA_real_
          wm <- stats::weighted.mean(z,wj); ws <- sqrt(sum(wj*(z-wm)^2)/sum(wj))
          q <- as.numeric(stats::quantile(z,probs,type=8,names=FALSE))
          oo <- order(z); cdf <- cumsum(wj[oo])/sum(wj); cdf[length(cdf)] <- 1
          wq <- vapply(probs,function(p) z[oo[which(cdf>=p)[1L]]],numeric(1))
        }
        qr <- as.data.frame(as.list(setNames(c(q,wq),c(qnames,paste0("weighted_",qnames)))))
        numeric_rows[[length(numeric_rows)+1L]] <- cbind(common,mean=mu,sd=sd0,weighted_mean=wm,weighted_sd=ws,qr)
      } else {
        vals <- as.character(x); lev <- unique(as.character(x[observed])); lev <- sort(lev)
        labels <- c(lev,"General missing","Structural skip","Other unobserved")
        types <- c(rep("observed",length(lev)),"general_missing","skip","other_unobserved")
        for (j in seq_along(labels)) {
          take <- switch(types[j],observed=observed[ii] & vals[ii]==labels[j],
                         general_missing=miss[ii],skip=skip[ii],other_unobserved=!observed[ii] & !miss[ii] & !skip[ii])
          take[is.na(take)] <- FALSE
          count <- sum(take); mass <- sum(ww[take]); kk <- ii[take]
          category_rows[[length(category_rows)+1L]] <- cbind(common,level=labels[j],level_type=types[j],
            n_level=count,weight_level=mass,pct_all=100*count/length(ii),weighted_pct_all=100*mass/sum(ww),
            pct_observed=if(types[j]=="observed" && length(jj)) 100*count/length(jj) else NA_real_,
            weighted_pct_observed=if(types[j]=="observed" && sum(wj)>0) 100*mass/sum(wj) else NA_real_,
            level_ess=ess(ww[take]),level_psus=length(unique(cl[kk])))
        }
      }
    }
  }
  bind <- function(z) if(length(z)) do.call(rbind,z) else data.frame(variable=character(0))
  list(coverage=bind(coverage),numeric=bind(numeric_rows),categorical=bind(category_rows))
}

make_balance_table_for_vars <- function(df, cfg, vars, group, weights, label, sd_denominator = "pooled") {
  old_sd <- options(addhealth.balance_sd_denominator = sd_denominator)   
  on.exit(options(old_sd), add = TRUE)
  vars <- unique(intersect(as.character(vars), names(df)))
  if (!length(vars)) return(data.frame())
  group <- as.integer(group)
  weights <- as.numeric(weights)
  if (length(group) != nrow(df) || length(weights) != nrow(df) ||
      anyNA(group) || any(!group %in% c(0L, 1L)))
    stop("Selected-variable balance inputs are invalid.", call. = FALSE)
  rows <- lapply(vars, function(v) {
    rule <- get_missing_rule(df[[v]], cfg$preprocessing, variable_name = v)
    x_bal <- prepare_balance_variable(df[[v]], rule, cfg$preprocessing)
    ans <- balance_one_variable(x_bal, group, weights, weights, v)
    if (is.null(ans)) return(NULL)
    ans$comparison <- label
    ans$abs_smd <- abs(ans$smd_pre)
    ans
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(data.frame())
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

build_wave2_completion_diagnostic <- function(df_with_wave2, complete_cesd, cfg) {
  if (length(complete_cesd) != nrow(df_with_wave2) ||
      anyNA(complete_cesd) || any(!complete_cesd %in% c(0L, 1L)))
    stop("Wave-II completion indicator is invalid.", call. = FALSE)
  # keep the Wave I weight here. Under GSWGT2 the Wave II
  # nonrespondents have no weight and would silently drop out of the comparison.
  analysis_weight_var <- cfg$analysis$weight_var
  cfg$analysis$weight_var <- cfg$analysis$attrition_weight_var %||% "GSWGT1"
  df_with_wave2$MHSum_W1 <- score_wave1_cesd(df_with_wave2)
  cfg$preprocessing$global_missing_dictionary[["MHSum_W1"]] <-
    make_native_only_missing_rule(df_with_wave2$MHSum_W1,"MHSum_W1")
  if (isTRUE(cfg$analysis$restrict_wave1_depressed)) {
    keep <- is.finite(df_with_wave2$MHSum_W1) &
      df_with_wave2$MHSum_W1 >= (cfg$analysis$wave1_depression_cutpoint %||% 19)
    df_with_wave2 <- df_with_wave2[keep,,drop=FALSE]
    complete_cesd <- complete_cesd[keep]
  }
  w <- suppressWarnings(as.numeric(df_with_wave2[[cfg$analysis$weight_var]]))
  ok_w <- is.finite(w) & w > 0
  complete_cesd <- as.integer(complete_cesd)
  if (length(complete_cesd) != nrow(df_with_wave2) ||
      anyNA(complete_cesd) || any(!complete_cesd %in% c(0L, 1L)))
    stop("Wave-II completion indicator is invalid.", call. = FALSE)
  vars_bal <- union(intersect(get_mandatory_W(cfg), names(df_with_wave2)),
                    intersect(paste0("H1FS", 1:19), names(df_with_wave2)))
  # the copy of the Wave II weight is missing exactly where there is no
  # Wave II weight, so it would "predict" Wave II completion by construction.
  vars_bal <- setdiff(vars_bal, "SurveyWeight_cov")
  balance <- make_balance_table_for_vars(
    df_with_wave2, cfg, vars_bal,
    complete_cesd, w,
    "Wave II Feelings Scale completers vs noncompleters")
  summary <- data.frame(
    n_total = nrow(df_with_wave2),
    scope = if (isTRUE(cfg$analysis$restrict_wave1_depressed)) "baseline_screen_positive_before_Wave_II_completion" else "Wave_I_cohort_before_Wave_II_completion",
    n_complete = sum(complete_cesd == 1L),
    n_incomplete = sum(complete_cesd == 0L),
    weighted_completion_rate = if (any(ok_w))
      stats::weighted.mean(complete_cesd[ok_w], w[ok_w]) else NA_real_,
    weighted_ess_total = kish_eff_n(w[ok_w]),
    weighted_ess_complete = kish_eff_n(w[ok_w & complete_cesd == 1L]),
    weighted_ess_incomplete = kish_eff_n(w[ok_w & complete_cesd == 0L]),
    weight_variable = cfg$analysis$weight_var,
    stringsAsFactors = FALSE)
  # does the analysis weight recover the Wave I population? Respondents
  # with a complete Wave II CES-D weighted by the analysis weight (group 1) against every
  # Wave I record weighted by the Wave I weight (group 0), on the same variables. Computed
  # only when the two weights differ (GSWGT2 runs).
  population_check <- NULL
  if (!identical(analysis_weight_var, cfg$analysis$weight_var) &&
      analysis_weight_var %in% names(df_with_wave2)) {
    wa <- suppressWarnings(as.numeric(df_with_wave2[[analysis_weight_var]]))
    in_a <- complete_cesd == 1L & is.finite(wa) & wa > 0
    if (sum(in_a) >= 10L && sum(ok_w) >= 10L) {
      stacked <- rbind(df_with_wave2[in_a, , drop = FALSE], df_with_wave2[ok_w, , drop = FALSE])
      population_check <- make_balance_table_for_vars(
        stacked, cfg, vars_bal, c(rep(1L, sum(in_a)), rep(0L, sum(ok_w))), c(wa[in_a], w[ok_w]),
        sprintf("Complete Wave II CES-D weighted by %s vs Wave I cohort weighted by %s",
                analysis_weight_var, cfg$analysis$weight_var))
      if (nrow(population_check)) {
        population_check$n_analysis_weighted <- sum(in_a)
        population_check$n_wave1_cohort <- sum(ok_w)
      }
    }
  }
  list(balance = balance, summary = summary, population_check = population_check)
}

# -------------------------------------------------------------------------


parse_named_metric_string <- function(s, fold, nuisance, value_name) {
  if (is.na(s) || !nzchar(s)) {
    out <- data.frame(fold = integer(0), nuisance = character(0),
                      learner = character(0), value = numeric(0))
    names(out)[names(out) == "value"] <- value_name
    return(out)
  }
  parts <- strsplit(as.character(s), ";", fixed = TRUE)[[1]]
  pieces <- strsplit(parts, "=", fixed = TRUE)
  out <- data.frame(fold = fold, nuisance = nuisance,
                    learner = vapply(pieces, `[`, character(1), 1L),
                    value = suppressWarnings(as.numeric(vapply(pieces, `[`, character(1), 2L))),
                    stringsAsFactors = FALSE)
  names(out)[names(out) == "value"] <- value_name
  out
}

report_zero_weight_learners <- function(sl_log, cfg, min_seconds = 60) {
  toggle <- list(SL.ranger.fixed = "use_ranger", SL.xgboost.fixed = "use_xgboost",
                 SL.glmnet.fixed = "use_glmnet", SL.gam.fixed = c("use_gam_forced_set", "use_gam"),
                 SL.glm = c("use_glm_forced_set", "use_glm"), SL.twopart.glmnet = "use_twopart_glmnet",
                 SL.twopart.xgboost = "use_twopart_xgboost")
  for (nu in c("Q", "g", "pi")) {
    cc <- paste0(nu, "_coef"); sc <- paste0(nu, "_learner_seconds")
    if (!all(c(cc, sc) %in% names(sl_log))) next
    w <- do.call(rbind, lapply(seq_len(nrow(sl_log)), function(i)
      parse_named_metric_string(sl_log[[cc]][i], sl_log$fold[i], nu, "weight")))
    s <- do.call(rbind, lapply(seq_len(nrow(sl_log)), function(i)
      parse_named_metric_string(sl_log[[sc]][i], sl_log$fold[i], nu, "seconds")))
    if (is.null(w) || !nrow(w) || is.null(s) || !nrow(s)) next
    w$learner <- sub("_(All|screen\\..*)$", "", w$learner)   # learner-screener pair -> learner
    for (lr in setdiff(unique(s$learner), "SL.mean")) {
      wf <- tapply(w$weight[w$learner == lr], w$fold[w$learner == lr], sum)
      secs <- sum(s$seconds[s$learner == lr], na.rm = TRUE)
      if (!length(wf) || any(!is.finite(wf)) || max(wf) >= 0.001 || secs < min_seconds) next
      sw <- if (lr %in% names(toggle))
        paste(sprintf("cfg$learners$%s$%s = FALSE", nu, toggle[[lr]]), collapse = " or ") else "no single switch"
      msg(sprintf("  [library check] %s: %s had zero weight in all %d folds where it was fitted and took %.0f s in total; to switch it off: %s.",
                  nu, lr, length(wf), secs, sw), cfg = cfg)
    }
  }
  invisible(NULL)
}

make_sl_weight_long <- function(sl_log) {
  if (is.null(sl_log) || nrow(sl_log) == 0L) return(data.frame())
  rows <- list()
  for (i in seq_len(nrow(sl_log))) {
    rows[[length(rows) + 1L]] <- parse_named_metric_string(sl_log$Q_coef[i], sl_log$fold[i], "Q", "weight")
    rows[[length(rows) + 1L]] <- parse_named_metric_string(sl_log$g_coef[i], sl_log$fold[i], "g", "weight")
    rows[[length(rows) + 1L]] <- parse_named_metric_string(sl_log$pi_coef[i], sl_log$fold[i], "pi", "weight")
    for (nu in c("eligibility", "military_given_known", "cap_tail")) {
      col <- paste0(nu, "_coef")
      if (col %in% names(sl_log)) rows[[length(rows) + 1L]] <-
        parse_named_metric_string(sl_log[[col]][i], sl_log$fold[i], nu, "weight")
    }
  }
  out <- do.call(rbind, rows)
  out <- out[is.finite(out$weight), , drop = FALSE]
  out
}

make_sl_risk_long <- function(sl_log) {
  if (is.null(sl_log) || nrow(sl_log) == 0L) return(data.frame())
  rows <- list()
  for (i in seq_len(nrow(sl_log))) {
    rows[[length(rows) + 1L]] <- parse_named_metric_string(
      sl_log$Q_cv_risk[i], sl_log$fold[i], "Q", "cv_risk")
    rows[[length(rows) + 1L]] <- parse_named_metric_string(
      sl_log$g_cv_risk[i], sl_log$fold[i], "g", "cv_risk")
    rows[[length(rows) + 1L]] <- parse_named_metric_string(
      sl_log$pi_cv_risk[i], sl_log$fold[i], "pi", "cv_risk")
    for (nu in c("eligibility", "military_given_known", "cap_tail")) {
      col <- paste0(nu, "_cv_risk")
      if (col %in% names(sl_log)) rows[[length(rows) + 1L]] <-
        parse_named_metric_string(sl_log[[col]][i], sl_log$fold[i], nu, "cv_risk")
    }
  }
  out <- do.call(rbind, rows)
  out <- out[is.finite(out$cv_risk), , drop = FALSE]
  out
}

make_outer_validation_summary <- function(sl_log, tmle_fit) {
  if (is.null(sl_log) || !nrow(sl_log)) return(data.frame())
  metrics <- c("Q_outer_mse", "Q_outer_brier", "g_outer_brier", "g_outer_logloss",
               "pi_outer_brier", "pi_outer_logloss", "g_uncalibrated_outer_brier",
               "pi_uncalibrated_outer_brier", "g_uncalibrated_outer_logloss",
               "pi_uncalibrated_outer_logloss")
  metrics <- intersect(metrics, names(sl_log))
  rows <- lapply(metrics, function(nm) {
    z <- suppressWarnings(as.numeric(sl_log[[nm]])); z <- z[is.finite(z)]
    data.frame(section = "outer_fold_ensemble_loss", nuisance = sub("_outer.*$", "", nm),
               metric = nm, value = if (length(z)) mean(z) else NA_real_,
               sd_across_folds = if (length(z) > 1L) stats::sd(z) else NA_real_,
               min_across_folds = if (length(z)) min(z) else NA_real_,
               max_across_folds = if (length(z)) max(z) else NA_real_, stringsAsFactors = FALSE)
  })
  ac <- tmle_fit$att_components %||% list()
  binary_calibration <- function(y, p, w, label) {
    ok <- is.finite(y) & is.finite(p) & is.finite(w) & w > 0 & y %in% c(0, 1)
    y <- y[ok]; p <- p[ok]; w <- normalize_positive_weights(w[ok], sum(ok), paste0(label, " calibration weights"))
    p <- pmin(pmax(p, 1e-8), 1 - 1e-8); lp <- stats::qlogis(p)
    if (length(y) < 20L || length(unique(y)) < 2L || stats::sd(lp) <= 0)
      return(c(intercept = NA_real_, slope = NA_real_))
    fit <- suppressWarnings(tryCatch(stats::glm(y ~ lp, family = stats::binomial(), weights = w), error = function(e) NULL))
    if (is.null(fit) || length(stats::coef(fit)) < 2L) c(intercept = NA_real_, slope = NA_real_) else
      c(intercept = unname(stats::coef(fit)[1L]), slope = unname(stats::coef(fit)[2L]))
  }
  if (length(ac$A) && length(ac$gn_raw)) {
    cal <- binary_calibration(ac$A, ac$gn_raw, ac$weights, "g")
    rows[[length(rows)+1L]] <- data.frame(section="overall_calibration", nuisance="g", metric="calibration_intercept", value=cal["intercept"], sd_across_folds=NA_real_, min_across_folds=NA_real_, max_across_folds=NA_real_)
    rows[[length(rows)+1L]] <- data.frame(section="overall_calibration", nuisance="g", metric="calibration_slope", value=cal["slope"], sd_across_folds=NA_real_, min_across_folds=NA_real_, max_across_folds=NA_real_)
  }
  if (length(ac$delta_Y) && length(ac$pi_AW_raw)) {
    ee <- (ac$eligibility %||% rep(1L,length(ac$A)))==1L
    cal <- binary_calibration(ac$delta_Y[ee], ac$pi_AW_raw[ee], ac$weights[ee], "pi")
    rows[[length(rows)+1L]] <- data.frame(section="overall_calibration", nuisance="pi", metric="calibration_intercept", value=cal["intercept"], sd_across_folds=NA_real_, min_across_folds=NA_real_, max_across_folds=NA_real_)
    rows[[length(rows)+1L]] <- data.frame(section="overall_calibration", nuisance="pi", metric="calibration_slope", value=cal["slope"], sd_across_folds=NA_real_, min_across_folds=NA_real_, max_across_folds=NA_real_)
  }
  for (target in c("g", "pi")) {
    yy <- if (target == "g") ac$A else ac$delta_Y
    raw <- if (target == "g") ac$gn_uncalibrated else ac$pi_AW_uncalibrated
    active <- if (target == "g") ac$gn_raw else ac$pi_AW_raw
    if (length(yy) && length(raw) == length(yy) && length(active) == length(yy)) {
      ww <- ac$weights
      if (target=="pi") ww <- ww*(ac$eligibility %||% rep(1L,length(ww)))
      ww <- ww/sum(ww)
      for (stage in c("uncalibrated", "active_preclip")) {
        pred <- if (stage == "uncalibrated") raw else active
        rows[[length(rows)+1L]] <- data.frame(section="overall_weighted_prediction_loss",
                                              nuisance=target, metric=paste0(stage,"_brier"), value=sum(ww * (yy-pred)^2),
                                              sd_across_folds=NA_real_, min_across_folds=NA_real_, max_across_folds=NA_real_)
        pc <- pmin(pmax(pred,1e-12),1-1e-12)
        rows[[length(rows)+1L]] <- data.frame(section="overall_weighted_prediction_loss",
          nuisance=target, metric=paste0(stage,"_logloss"),
          value=-sum(ww*(yy*log(pc)+(1-yy)*log1p(-pc))),
          sd_across_folds=NA_real_, min_across_folds=NA_real_, max_across_folds=NA_real_)
      }
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Confounding-sensitivity contour, extending the single E-value into a curve.
# Given the observed (approximate) risk ratio, returns the minimum
# confounder-outcome association RR_UD needed to explain the effect away across a
# grid of confounder-exposure associations RR_EU, via the VanderWeele-Ding bias
# factor B = (RR_EU*RR_UD)/(RR_EU+RR_UD-1). Explaining away requires B >= RR_obs,
# so RR_UD = RR_obs*(RR_EU-1)/(RR_EU-RR_obs) for RR_EU > RR_obs; the symmetric
# point RR_EU = RR_UD reproduces the E-value. RR_EU <= RR_obs cannot suffice.
make_evalue_contour <- function(approx_rr, rr_grid = c(1.25, 1.5, 1.75, 2, 2.5, 3, 4, 5)) {
  rr <- suppressWarnings(as.numeric(approx_rr)[1])
  if (is.finite(rr) && rr < 1) rr <- 1 / rr             # express away from null
  if (!is.finite(rr) || rr <= 1)
    return(data.frame(rr_eu = rr_grid, rr_ud_min = NA_real_, observed_rr = rr,
                      note = "Estimate at/below null on the RR scale; no contour.",
                      stringsAsFactors = FALSE))
  rr_ud <- vapply(rr_grid, function(reu)
    if (is.finite(reu) && reu > rr) rr * (reu - 1) / (reu - rr) else NA_real_,
    numeric(1))
  data.frame(rr_eu = rr_grid, rr_ud_min = rr_ud, observed_rr = rr,
             note = "Min confounder-outcome RR to explain away the effect at each confounder-exposure RR (NA where RR_EU <= observed RR).",
             stringsAsFactors = FALSE)
}

# outcome_sd, when supplied, is the SD used to standardize a continuous
# effect (the pooled, response-weighted SD of observed outcomes used by the additive-bias and
# MNAR files); it is written as outcome_sd_used.
make_evalue_approx <- function(estimate, ci_lower, ci_upper, y, weights = NULL, baseline_mean = NULL,
                               outcome_sd = NULL) {
  if (is.null(weights)) weights <- rep(1, length(y))
  ok <- is.finite(y) & is.finite(weights) & weights > 0
  y <- as.numeric(y[ok]); weights <- as.numeric(weights[ok])
  # Binary outcome: the ATT estimate is a risk difference. Convert to an
  # approximate risk ratio using the sample baseline risk, then apply the
  # standard VanderWeele E-value formula RR* + sqrt(RR*(RR*-1)) on RR* >= 1.
  is_binary <- length(unique(y)) <= 2L && all(y %in% c(0, 1))
  if (is_binary) {
    p0 <- if (is.finite(baseline_mean %||% NA_real_))
      as.numeric(baseline_mean) else stats::weighted.mean(y, weights)
    if (!is.finite(p0) || p0 <= 0 || p0 >= 1) {
      return(data.frame(effect_scale = "binary_risk_difference",
                        std_effect = NA_real_, approx_rr = NA_real_,
                        ci_min_abs_bound_sd = NA_real_,
                        evalue_point = NA_real_, evalue_ci = NA_real_,
                        note = "Binary outcome; baseline risk degenerate.",
                        outcome_sd_used = NA_real_, stringsAsFactors = FALSE))
    }
    rd_to_rr <- function(rd) {
      p1 <- min(max(p0 + rd, 1e-6), 1 - 1e-6)
      p1 / p0
    }
    rr <- rd_to_rr(estimate)
    if (is.finite(rr) && rr < 1) rr <- 1 / rr           # express away from null
    ev <- if (is.finite(rr) && rr >= 1) rr + sqrt(rr * (rr - 1)) else NA_real_
    if (ci_lower <= 0 && ci_upper >= 0) {
      ev_ci <- 1                                         # CI crosses null
    } else {
      rd_near <- if (abs(ci_lower) < abs(ci_upper)) ci_lower else ci_upper
      rr_ci <- rd_to_rr(rd_near)
      if (is.finite(rr_ci) && rr_ci < 1) rr_ci <- 1 / rr_ci
      ev_ci <- if (is.finite(rr_ci) && rr_ci >= 1) rr_ci + sqrt(rr_ci * (rr_ci - 1)) else NA_real_
    }
    return(data.frame(effect_scale = "binary_risk_difference_to_rr",
                      std_effect = estimate, approx_rr = rr,
                      ci_min_abs_bound_sd = NA_real_,
                      evalue_point = ev, evalue_ci = ev_ci,
                      note = "Binary outcome; E-value from approximate risk ratio (baseline risk = sample mean).",
                      outcome_sd_used = NA_real_, stringsAsFactors = FALSE))
  }
  sd_y <- if (!is.null(outcome_sd)) as.numeric(outcome_sd)[1L] else sqrt(weighted_var_safe(y, weights))
  if (length(y) < 10L || !is.finite(sd_y) || sd_y <= 0) {
    return(data.frame(effect_scale = "continuous_approx", std_effect = NA_real_,
                      approx_rr = NA_real_, ci_min_abs_bound_sd = NA_real_,
                      evalue_point = NA_real_, evalue_ci = NA_real_,
                      note = "Outcome SD degenerate.", outcome_sd_used = NA_real_,
                      stringsAsFactors = FALSE))
  }
  d <- abs(estimate / sd_y)
  rr <- exp(0.91 * d)
  ev <- if (is.finite(rr) && rr >= 1) rr + sqrt(rr * (rr - 1)) else NA_real_
  # Closest confidence-limit bound to the null, expressed in SD units.
  # If the CI crosses the null, the CI-limit E-value is 1 by definition.
  ci_min_abs_bound_sd <- if (ci_lower <= 0 && ci_upper >= 0) {
    0
  } else {
    min(abs(ci_lower), abs(ci_upper)) / sd_y
  }
  rr_ci <- exp(0.91 * ci_min_abs_bound_sd)
  ev_ci <- if (ci_min_abs_bound_sd == 0) 1 else rr_ci + sqrt(rr_ci * (rr_ci - 1))
  data.frame(effect_scale = "continuous_approx_vanderweele_rr_transform",
             std_effect = estimate / sd_y, approx_rr = rr,
             ci_min_abs_bound_sd = ci_min_abs_bound_sd,
             evalue_point = ev, evalue_ci = ev_ci,
             note = "Approximation for continuous outcomes; interpret as supplemental sensitivity only.",
             outcome_sd_used = sd_y, stringsAsFactors = FALSE)
}

derive_love_plot_exclusions <- function(tmle_fit, cfg) {
  if (!isTRUE(cfg$diagnostics$exclude_too_missing_from_love_plots %||% TRUE) ||
      is.null(tmle_fit) || is.null(tmle_fit$selection_log)) return(character(0))
  sl <- tmle_fit$selection_log
  needed <- c("variable", "fold", "prefilter_reason")
  if (!all(needed %in% names(sl))) return(character(0))
  folds <- sort(unique(sl$fold[is.finite(sl$fold)]))
  if (!length(folds)) return(character(0))
  vars <- unique(sl$variable[sl$prefilter_reason == "too_missing"])
  vars[vapply(vars, function(v) {
    d <- sl[sl$variable == v, , drop = FALSE]
    reason_folds <- unique(d$fold[d$prefilter_reason == "too_missing"])
    selected_any <- if ("selected" %in% names(d)) any(d$selected %in% TRUE, na.rm = TRUE) else FALSE
    kept_any <- if ("kept_in_final_W" %in% names(d))
      any(d$kept_in_final_W %in% TRUE, na.rm = TRUE) else FALSE
    setequal(reason_folds, folds) && !selected_any && !kept_any
  }, logical(1))]
}

# rows whose post-weighting effective size is below
# diagnostics$love_plot_min_ess (30) in either group (for a factor: in its plotted level) are
# kept in the CSV but left out of the figure, with the reason recorded. adjusted_vars, when
# given, flags variables that no nuisance model adjusted for.
annotate_balance_for_love_plot <- function(tab, excluded_vars, min_ess = 30, adjusted_vars = NULL) {
  if (is.null(tab) || !nrow(tab)) return(tab)
  keep_attrs <- attributes(tab)[setdiff(names(attributes(tab)), c("names", "row.names", "class"))]
  too_missing <- tab$variable %in% excluded_vars
  sparse <- rep(FALSE, nrow(tab))
  if (is.finite(min_ess) && min_ess > 0 &&
      all(c("ess_observed_group1_post", "ess_observed_group0_post") %in% names(tab))) {
    e1 <- tab$ess_observed_group1_post; e0 <- tab$ess_observed_group0_post
    sparse <- !(is.finite(e1) & e1 >= min_ess & is.finite(e0) & e0 >= min_ess)
  }
  tab$love_plot_eligible <- !too_missing & !sparse
  tab$love_plot_exclusion_reason <- ifelse(
    too_missing, "too_missing_in_every_screening_fold",
    ifelse(sparse, sprintf("post-weighting effective size below %g in a group%s", min_ess,
                           ifelse(rep_len(as.character(tab$type %||% NA_character_), nrow(tab)) %in% "factor",
                                  " (plotted level)", "")),
           NA_character_))
  if (!is.null(adjusted_vars))
    tab$adjusted_in_any_fold <- tolower(tab$variable) %in% tolower(adjusted_vars)
  for (a in names(keep_attrs)) attr(tab, a) <- keep_attrs[[a]]
  tab
}

plot_love <- function(tab, path, title, n_top = 30L) {
  if (is.null(tab) || nrow(tab) == 0L) return(invisible(NULL))
  if ("love_plot_eligible" %in% names(tab))
    tab <- tab[is.na(tab$love_plot_eligible) | tab$love_plot_eligible, , drop = FALSE]
  finite_balance <- is.finite(tab$abs_smd_pre) | is.finite(tab$abs_smd_post)
  tab <- tab[finite_balance, , drop = FALSE]
  if (nrow(tab) == 0L) return(invisible(NULL))
  score <- pmax(tab$abs_smd_pre, tab$abs_smd_post, na.rm = TRUE)
  score[!is.finite(score)] <- -Inf
  ord <- order(score, decreasing = TRUE)
  top <- head(ord, n_top)
  tt <- tab[top, , drop = FALSE]
  x_max <- max(c(tt$abs_smd_pre, tt$abs_smd_post, 0.1), na.rm = TRUE)
  png(path, width = 1100, height = 900, res = 150)
  par(mar = c(4, 9, 3, 1))
  y <- seq_len(nrow(tt))
  plot(tt$abs_smd_pre, y, pch = 1, xlim = c(0, x_max),
       yaxt = "n", xlab = "Absolute standardized mean difference", ylab = "", main = title)
  points(tt$abs_smd_post, y, pch = 19)
  axis(2, at = y, labels = tt$variable, las = 2, cex.axis = 0.7)
  abline(v = 0.1, lty = 2)
  legend("topright", legend = c("Pre", "Post"), pch = c(1, 19), bty = "n")
  dev.off()
}


att_means_table <- function(df, cfg, vars, A, w_pre, w_post, min_cell = 10L,
                            sd_denominator = "group1") {
  old_sd <- options(addhealth.balance_sd_denominator = sd_denominator)
  on.exit(options(old_sd), add = TRUE)
  A <- as.integer(A); min_cell <- as.integer(min_cell)
  vars <- intersect(unique(as.character(vars)), names(df))
  okw <- function(w, g) A == g & is.finite(w) & w > 0
  wmean <- function(z, w, g) {
    k <- okw(w, g) & is.finite(z)
    if (sum(k) < 1L) NA_real_ else stats::weighted.mean(z[k], w[k])
  }
  n_arm <- function(mask) c(sum(mask & A == 1L, na.rm = TRUE), sum(mask & A == 0L, na.rm = TRUE))
  one_row <- function(v, level, type, z, counts, sd_fixed, sd_pooled, suppressed, show_n = TRUE) {
    m1 <- wmean(z, w_pre, 1L); m0a <- wmean(z, w_pre, 0L); m0b <- wmean(z, w_post, 0L)
    div <- function(d, s) if (is.finite(s) && s > 0) d / s else NA_real_
    out <- data.frame(variable = v, level = level, type = type,
               n_exposed = as.integer(counts[1L]), n_comparison = as.integer(counts[2L]),
               mean_exposed = m1, mean_comparison_before = m0a, mean_comparison_after = m0b,
               diff_before = m1 - m0a, diff_after = m1 - m0b,
               smd_before = div(m1 - m0a, sd_fixed), smd_after = div(m1 - m0b, sd_fixed),
               smd_before_pooled_sd = div(m1 - m0a, sd_pooled), smd_after_pooled_sd = div(m1 - m0b, sd_pooled),
               suppressed = isTRUE(suppressed),
               smd_denominator_mode=sd_denominator,
               pooled_sd_definition=if (type %in% c("numeric","binary")) "sqrt(mean of group-specific variances)" else "pooled prevalence Bernoulli SD",
               stringsAsFactors = FALSE)
    if (!isTRUE(show_n)) out[, c("n_exposed", "n_comparison")] <- NA_integer_
    out
  }
  # Group SDs before weighting, as in balance_one_variable (numeric and 0/1 variables).
  numeric_sds <- function(x, obs) {
    gv <- function(g) { k <- okw(w_pre, g) & obs; weighted_var_safe(x[k], w_pre[k]) }
    sd_pooled <- sqrt(mean(c(gv(1L), gv(0L)), na.rm = TRUE))
    sd_fixed <- if (identical(balance_sd_mode(), "group1")) sqrt(gv(1L)) else sd_pooled
    if (!is.finite(sd_fixed) || sd_fixed <= 0) sd_fixed <- sd_pooled
    c(sd_fixed, sd_pooled)
  }
  # SDs of a level indicator from its prevalences before weighting, as in balance_factor_levels.
  indicator_row <- function(v, level, type, z, counts, suppressed) {
    p1 <- wmean(z, w_pre, 1L); p0 <- wmean(z, w_pre, 0L)
    sd_of <- function(p) { s <- sqrt(p * (1 - p)); if (is.finite(s) && s > 0) s else NA_real_ }
    sd_pooled <- sd_of(mean(c(p1, p0)))
    sd_fixed <- if (identical(balance_sd_mode(), "group1")) sd_of(p1) else sd_pooled
    if (is.na(sd_fixed)) sd_fixed <- sd_pooled
    one_row(v, level, type, z, counts, sd_fixed, sd_pooled, suppressed)
  }
  failed <- character(0)
  out <- lapply(vars, function(v) tryCatch({
    rule <- get_missing_rule(df[[v]], cfg$preprocessing, variable_name = v)
    x <- if (v %in% as.character(cfg$final_tmle$protected_W_summary %||% "MHSum_W1")) {
      masks <- missing_masks_from_rule(df[[v]], rule)
      z <- masks$numeric; z[masks$general | masks$skip] <- NA_real_; z
    } else prepare_balance_variable(df[[v]], rule, cfg$preprocessing)
    if (is.numeric(x)) {
      obs <- is.finite(x); ux <- unique(x[obs])
      n_obs <- n_arm(obs); n_mis <- n_arm(!obs)
      mis_small <- any(n_mis > 0L) && any(n_mis < min_cell)
      sds <- numeric_sds(x, obs); xv <- ifelse(obs, x, NA_real_)
      rows <- if (length(ux) <= 2L && all(ux %in% c(0, 1))) {
        ones <- n_arm(obs & x == 1); zeros <- n_arm(obs & x == 0)
        list(one_row(v, NA_character_, "binary", xv, ones, sds[1L], sds[2L],
                     suppressed = any(c(ones, zeros) < min_cell), show_n = !mis_small))
      } else {
        list(one_row(v, NA_character_, "numeric", xv, n_obs, sds[1L], sds[2L],
                     suppressed = any(n_obs < min_cell), show_n = !mis_small))
      }
      if (any(n_mis > 0L))
        rows <- c(rows, list(indicator_row(v, "Missing", "missing share", as.numeric(!obs), n_mis,
                                           suppressed = mis_small)))
      do.call(rbind, rows)
    } else {
      miss_lab <- cfg$preprocessing$factor_missing_label %||% "Missing"
      xc <- as.character(x); xc[is.na(xc)] <- miss_lab
      levs <- deterministic_factor_levels(xc, c(miss_lab, cfg$preprocessing$factor_skip_label %||% "Skip"))
      levs <- levs[levs %in% xc]
      cnt <- t(vapply(levs, function(lev) n_arm(xc == lev), integer(2)))
      pool <- levs[cnt[, 1L] < min_cell | cnt[, 2L] < min_cell]
      if (length(pool)) repeat {
        pc <- colSums(cnt[levs %in% pool, , drop = FALSE]); rest <- setdiff(levs, pool)
        if ((length(pool) > 1L && all(pc >= min_cell)) || !length(rest)) break
        rc <- cnt[levs %in% rest, , drop = FALSE]
        pool <- c(pool, rest[which.min(pmin(rc[, 1L], rc[, 2L]))])
      }
      rest <- setdiff(levs, pool)
      rows <- lapply(rest, function(lev) indicator_row(v, lev, "factor level", as.numeric(xc == lev),
                                                        cnt[levs == lev, ], suppressed = FALSE))
      if (length(pool)) {
        pc <- as.integer(colSums(cnt[levs %in% pool, , drop = FALSE]))
        rows <- c(rows, list(indicator_row(v, paste0("Pooled small cells: ", paste(pool, collapse = " + ")),
                                           "pooled levels", as.numeric(xc %in% pool), pc,
                                           suppressed = !length(rest) || any(pc < min_cell))))
      }
      do.call(rbind, rows)
    }
  }, error = function(e) { failed <<- c(failed, v); NULL }))
  out <- Filter(Negate(is.null), out)
  if (!length(out)) { res <- data.frame(); attr(res, "failed_variables") <- failed; return(res) }
  out <- do.call(rbind, out); rownames(out) <- NULL
  blank <- c("n_exposed", "n_comparison", "mean_exposed", "mean_comparison_before", "mean_comparison_after",
             "diff_before", "diff_after", "smd_before", "smd_after", "smd_before_pooled_sd", "smd_after_pooled_sd")
  out[out$suppressed, blank] <- NA
  attr(out, "failed_variables") <- failed
  out
}

# one value per variable for a love plot, the largest |SMD| over its rows.
att_means_love_data <- function(tab) {
  if (is.null(tab) || !nrow(tab)) return(data.frame())
  mx <- function(z) if (any(is.finite(z))) max(abs(z[is.finite(z)])) else NA_real_
  vv <- unique(tab$variable)
  data.frame(variable = vv,
             abs_smd_pre = vapply(vv, function(v) mx(tab$smd_before[tab$variable == v]), numeric(1)),
             abs_smd_post = vapply(vv, function(v) mx(tab$smd_after[tab$variable == v]), numeric(1)),
             stringsAsFactors = FALSE, row.names = NULL)
}

propensity_overlap_bins <- function(g, A, w = NULL, width = 0.025, min_cell = 10L) {
  g <- as.numeric(g); A <- as.integer(A)
  w <- if (is.null(w)) rep(1, length(g)) else as.numeric(w)
  ok <- is.finite(g) & A %in% 0:1 & is.finite(w) & w >= 0
  g <- pmin(pmax(g[ok], 0), 1); A <- A[ok]; w <- w[ok]
  if (!length(g) || !any(A == 1L) || !any(A == 0L) || sum(w[A == 1L]) <= 0 || sum(w[A == 0L]) <= 0)
    return(data.frame())
  K <- max(1L, as.integer(min(ceiling(1 / width), ceiling(max(g) / width)))); br <- pmin((0:K) * width, 1)
  b <- pmin(pmax(ceiling(g / width), 1), K)
  c1 <- tabulate(b[A == 1L], K); c0 <- tabulate(b[A == 0L], K)
  fine <- function(i) { x <- sum(c1[i]); y <- sum(c0[i])
    (x == 0L || x >= min_cell) && (y == 0L || y >= min_cell) && x + y > 0L }
  grp <- list(); cur <- integer(0)
  for (i in seq_len(K)) {
    cur <- c(cur, i)
    if (fine(cur)) { grp[[length(grp) + 1L]] <- cur; cur <- integer(0) }
  }
  if (length(cur)) { if (length(grp)) grp[[length(grp)]] <- c(grp[[length(grp)]], cur) else grp[[1L]] <- cur }
  while (length(grp) > 1L && !fine(grp[[length(grp)]])) {
    grp[[length(grp) - 1L]] <- c(grp[[length(grp) - 1L]], grp[[length(grp)]]); grp[[length(grp)]] <- NULL }
  if (!fine(grp[[1L]])) return(data.frame())   # one bin that still holds a small cell: nothing can be shown
  w1 <- sum(w[A == 1L]); w0 <- sum(w[A == 0L])
  out <- do.call(rbind, lapply(grp, function(i) data.frame(
    lower = br[min(i)], upper = br[max(i) + 1L], n_exposed = sum(c1[i]), n_comparison = sum(c0[i]),
    share_exposed = sum(w[A == 1L & b %in% i]) / w1, share_comparison = sum(w[A == 0L & b %in% i]) / w0)))
  out$height_exposed <- 100 * out$share_exposed * width / (out$upper - out$lower)
  out$height_comparison <- 100 * out$share_comparison * width / (out$upper - out$lower)
  out$bin_width <- width; out$min_cell <- as.integer(min_cell)
  rownames(out) <- NULL
  out
}

plot_propensity_overlap <- function(bins, path) {
  if (is.null(bins) || !nrow(bins)) return(invisible(NULL))
  hi <- max(1,max(bins$upper))
  ymax <- max(c(bins$height_exposed,bins$height_comparison))*1.08
  png(path, width = 1200, height = 900, res = 150); on.exit(dev.off(), add = TRUE)
  par(mfrow = c(2, 1), mar = c(0.8, 4.6, 2.4, 1), oma = c(3.6, 0, 0, 0), las = 1, mgp = c(2.8, 0.7, 0))
  panel <- function(h, col, title, labels) {
    plot(NA, xlim = c(0, hi), ylim = c(0, ymax), xaxs = "i", yaxs = "i", axes = FALSE,
         xlab = "", ylab = "Share per standard bin (%)")
    abline(h = pretty(c(0, ymax)), col = "grey90")
    rect(bins$lower, 0, bins$upper, h, col = col, border = "white")
    axis(2); axis(1, at = pretty(c(0, hi)), labels = labels)
    mtext(title, side = 3, adj = 0, line = 0.6, font = 2)
  }
  panel(bins$height_exposed, "#2a78d6", sprintf("Exposed (n = %s)", format(sum(bins$n_exposed), big.mark = ",")), FALSE)
  panel(bins$height_comparison, "#eb6834",
        sprintf("Comparison, before weighting (n = %s)", format(sum(bins$n_comparison), big.mark = ",")), TRUE)
  mtext("Estimated probability of exposure (cross-fitted propensity score)", side = 1, outer = TRUE, line = 2.2)
  invisible(path)
}

# love plot whose height grows with the number of variables (plot_love is
# fixed at 30). Variables are ordered by their |SMD| before weighting.
plot_love_all <- function(love, path, title) {
  love <- love[is.finite(love$abs_smd_pre) | is.finite(love$abs_smd_post), , drop = FALSE]
  if (!nrow(love)) return(invisible(NULL))
  love <- love[order(ifelse(is.finite(love$abs_smd_pre), love$abs_smd_pre, -Inf)), , drop = FALSE]
  n <- nrow(love); x_max <- max(c(love$abs_smd_pre, love$abs_smd_post, 0.1), na.rm = TRUE)
  png(path, width = 1100, height = max(700, 260 + 28 * n), res = 150)
  on.exit(dev.off(), add = TRUE)
  par(mar = c(4, 11, 3, 1))
  y <- seq_len(n)
  plot(love$abs_smd_pre, y, pch = 1, xlim = c(0, x_max), yaxt = "n",
       xlab = "Absolute standardized mean difference", ylab = "", main = title, cex.main = 0.9)
  points(love$abs_smd_post, y, pch = 19)
  axis(2, at = y, labels = love$variable, las = 2, cex.axis = 0.6)
  abline(v = 0.1, lty = 2)
  legend("bottomright", legend = c("Before weighting", "After ATT weighting"), pch = c(1, 19), bty = "n", cex = 0.8)
  invisible(path)
}

# writes the two tables and the two plots. Called from the diagnostics
# stage, where an error is logged and skipped: these are descriptive outputs.
write_att_means_outputs <- function(main_df, cfg, tmle_fit, A, w, att_w, out_dir) {
  dg <- cfg$diagnostics
  min_cell <- as.integer(dg[["att_means_min_cell"]] %||% 10L)
  sdm <- dg[["balance_sd_denominator"]] %||% "group1"
  note_failed <- function(tab, what) {   
    f <- attr(tab, "failed_variables")
    if (length(f)) msg(sprintf("  [diag] %s: %d variable(s) could not be tabulated and are left out: %s.",
                               what, length(f), paste(utils::head(f, 20L), collapse = ", ")), cfg = cfg)
  }
  forced <- intersect(get_mandatory_W(cfg), names(main_df))
  if (isTRUE(dg[["att_forced_set_means"]] %||% TRUE) && length(forced)) {
    tab <- att_means_table(main_df, cfg, forced, A, w, att_w, min_cell, sdm)
    note_failed(tab, "Forced-set means")
    if (nrow(tab)) {
      if (isTRUE(dg$save_csvs))
        write_diag_csv(tab, cfg, out_dir, dg[["att_forced_set_means_csv"]] %||% "att_forced_set_means.csv")
      if (isTRUE(dg$save_plots))
        plot_love_all(att_means_love_data(tab), build_unique_diag_path(cfg, out_dir, "love_plot_forced_set.png"),
                      "Forced set: balance before and after ATT weighting")
      msg(sprintf(
        "  [diag] Forced-set means by arm written (%d variables, %d rows; %d pooled rows, %d blank for small cells).",
        length(unique(tab$variable)), nrow(tab), sum(tab$type == "pooled levels"), sum(tab$suppressed)), cfg = cfg)
    }
  }
  if (isTRUE(dg[["att_selected_top_imbalance"]] %||% TRUE)) {
    kept <- tmle_fit$kept_by_fold
    if (is.null(kept) || !length(unlist(kept))) kept <- tmle_fit$selected_by_fold
    added <- setdiff(intersect(unique(unlist(kept, use.names = FALSE)), names(main_df)), get_mandatory_W(cfg))
    if (length(added)) {
      tab <- att_means_table(main_df, cfg, added, A, w, att_w, min_cell, sdm)
      note_failed(tab, "Screen-selected variables")
      love <- att_means_love_data(tab)
      post <- love[is.finite(love$abs_smd_post),,drop=FALSE]
      post <- post[order(-post$abs_smd_post),,drop=FALSE]
      post <- head(post,as.integer(dg[["att_selected_top_n"]] %||% 50L))
      post_tab <- tab[tab$variable %in% post$variable,,drop=FALSE]
      if (nrow(post_tab)) {
        post_tab$rank_by_abs_smd_after <- match(post_tab$variable,post$variable)
        post_tab <- post_tab[order(post_tab$rank_by_abs_smd_after),,drop=FALSE]
        if (isTRUE(dg$save_csvs)) write_diag_csv(post_tab,cfg,out_dir,"att_selected_top_residual_imbalance.csv")
      }
      love <- love[is.finite(love$abs_smd_pre), , drop = FALSE]
      love <- love[order(-love$abs_smd_pre), , drop = FALSE]
      love <- love[seq_len(min(as.integer(dg[["att_selected_top_n"]] %||% 50L), nrow(love))), , drop = FALSE]
      tab <- tab[tab$variable %in% love$variable, , drop = FALSE]
      if (nrow(tab)) {
        tab$rank_by_abs_smd_before <- match(tab$variable, love$variable)
        tab$n_folds_in_final_design <- vapply(tab$variable, function(v)
          sum(vapply(kept, function(k) v %in% k, logical(1))), integer(1))
        tab <- tab[order(tab$rank_by_abs_smd_before), , drop = FALSE]
        if (isTRUE(dg$save_csvs))
          write_diag_csv(tab, cfg, out_dir, dg[["att_selected_top_imbalance_csv"]] %||% "att_selected_top_imbalance.csv")
        if (isTRUE(dg$save_plots))
          plot_love_all(love, build_unique_diag_path(cfg, out_dir, "love_plot_selected_top.png"),
                        sprintf("Screen-selected variables: the %d largest |SMD| before weighting", nrow(love)))
        msg(sprintf("  [diag] Most imbalanced screen-selected variables written (%d of %d added beyond the forced set).",
                    nrow(love), length(added)), cfg = cfg)
      }
    }
  }
  invisible(TRUE)
}

# Targeted audit of the conservative exact-code missingness classifier. This does
# not alter any values. It audits only protected variables, variables selected
# in at least one final fold, and the leading screened variables that actually
# matter for the fitted pipeline.
build_targeted_missing_code_audit <- function(main_df, cfg, tmle_fit = NULL) {
  protected <- resolve_protected_W(cfg)
  selected <- if (!is.null(tmle_fit) && !is.null(tmle_fit$selected_by_fold))
    unique(unlist(tmle_fit$selected_by_fold, use.names = FALSE)) else character(0)
  leading <- character(0)
  if (!is.null(tmle_fit) && !is.null(tmle_fit$selection_log) &&
      "variable" %in% names(tmle_fit$selection_log)) {
    sl <- tmle_fit$selection_log
    score_cols <- intersect(c("outcome_score", "delta_score", "exposure_score"), names(sl))
    if (length(score_cols)) {
      score_mat <- suppressWarnings(as.matrix(sl[, score_cols, drop = FALSE]))
      storage.mode(score_mat) <- "double"
      best <- apply(score_mat, 1L, function(z) if (all(!is.finite(z))) -Inf else max(z[is.finite(z)]))
      leading <- unique(sl$variable[order(best, decreasing = TRUE)][seq_len(min(100L, length(best)))])
    }
  }
  vars <- unique(c(protected, selected, leading))
  vars <- vars[vars %in% names(main_df)]
  if (!length(vars)) return(data.frame())
  rows <- lapply(vars, function(v) {
    x <- main_df[[v]]
    role <- paste(c(if (v %in% protected) "protected" else NULL,
                    if (v %in% selected) "selected" else NULL,
                    if (v %in% leading) "leading_screen" else NULL), collapse = ";")
    rule <- get_missing_rule(x, cfg$preprocessing, variable_name = v)
    masks <- missing_masks_from_rule(x, rule)
    z <- masks$numeric
    finite <- is.finite(z)
    flagged_general <- sort(unique(z[finite & masks$general]))
    flagged_skip <- sort(unique(z[finite & masks$skip]))
    data.frame(
      variable = v, role = role, original_class = class(x)[1],
      classifier_support_type = rule$support_type,
      questionnaire_source = isTRUE(rule$questionnaire_source),
      questionnaire_like = isTRUE(rule$questionnaire_like),
      categorical_questionnaire = isTRUE(rule$categorical_questionnaire),
      forced_factor = isTRUE(rule$forced_factor),
      known_codebook_overlap = v %in% (cfg$preprocessing$known_codebook_overlap_vars %||% character(0)),
      percentage_like = isTRUE(rule$percentage_like),
      dense_small_count = isTRUE(rule$dense_small_count),
      scheme_decision = rule$scheme_decision,
      recognized_families = paste(rule$recognized_families, collapse = ";"),
      classifier_reason = rule$reason,
      n = length(x), n_finite = sum(finite),
      n_native_or_nonfinite_missing = sum(is.na(x) | (isTRUE(rule$numeric_coded) & !is.finite(z))),
      n_exact_general_missing = sum(finite & masks$general),
      prop_exact_general_missing = mean(finite & masks$general),
      n_exact_skip = sum(finite & masks$skip),
      prop_exact_skip = mean(finite & masks$skip),
      exact_general_codes = paste(rule$general_codes, collapse = ";"),
      exact_skip_codes = paste(rule$skip_codes, collapse = ";"),
      observed_general_values = paste(utils::head(flagged_general, 100L), collapse = ";"),
      observed_skip_values = paste(utils::head(flagged_skip, 100L), collapse = ";"),
      range_min = if (any(finite)) min(z[finite]) else NA_real_,
      range_max = if (any(finite)) max(z[finite]) else NA_real_,
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}


# Raw-dollar tail/cap audit. The primary outcome is the canonical annual-dollar
# outcome capped at the configured upper quantile, while valid extreme raw
# earnings remain visible here and in full-refit q0.990/q1.000 sensitivities.
build_earnings_tail_cap_audit <- function(main_df, cfg, tmle_fit, A, w) {
  if (is.null(tmle_fit) || !identical(cfg$outcome$family, "Compensation")) return(data.frame())
  y <- suppressWarnings(as.numeric(main_df[[cfg$analysis$outcome_var]]))
  obs <- is.finite(y)
  cap <- tmle_fit$y_upper
  src <- if ("EarningsSource" %in% names(main_df)) as.character(main_df$EarningsSource) else rep("unknown", length(y))
  cl <- as.character(main_df[[cfg$analysis$cluster_var]])
  ww <- as.numeric(w); ww[!is.finite(ww) | ww <= 0] <- NA_real_
  capped <- obs & y > cap
  add <- function(section, metric, stratum = "all", value = NA_real_, text = NA_character_) {
    data.frame(section = section, metric = metric, stratum = stratum,
               value = as.numeric(value), text = as.character(text), stringsAsFactors = FALSE)
  }
  out <- list()
  out[[length(out)+1L]] <- add("cap", "configured_quantile", value = cfg$outcome$continuous_upper_quantile)
  out[[length(out)+1L]] <- add("cap", "cap_dollars", value = cap)
  out[[length(out)+1L]] <- add("cap", "n_observed", value = sum(obs))
  out[[length(out)+1L]] <- add("cap", "n_capped", value = sum(capped))
  out[[length(out)+1L]] <- add("cap", "fraction_capped", value = mean(capped[obs]))
  out[[length(out)+1L]] <- add("cap", "survey_weight_fraction_capped", value = sum(ww[capped], na.rm = TRUE) / sum(ww[obs], na.rm = TRUE))
  out[[length(out)+1L]] <- add("cap", "clusters_with_capped_observation", value = length(unique(cl[capped])))
  for (a in 0:1) {
    ii <- obs & A == a
    out[[length(out)+1L]] <- add("cap_by_arm", "n_observed", paste0("A=",a), sum(ii))
    out[[length(out)+1L]] <- add("cap_by_arm", "n_capped", paste0("A=",a), sum(capped & A == a))
    out[[length(out)+1L]] <- add("cap_by_arm", "survey_weight_fraction_capped", paste0("A=",a),
                                 sum(ww[capped & A == a], na.rm=TRUE) / sum(ww[ii], na.rm=TRUE))
    raw_total <- sum(ww[ii] * y[ii], na.rm = TRUE)
    ord <- which(ii)[order(y[ii], decreasing = TRUE)]
    for (spec in list(c("top_1_percent", max(1L, ceiling(.01*length(ord)))),
                      c("top_0.5_percent", max(1L, ceiling(.005*length(ord)))),
                      c("top_11", min(11L, length(ord))))) {
      k <- as.integer(spec[[2]]); jj <- utils::head(ord, k)
      out[[length(out)+1L]] <- add("tail_contribution", "fraction_of_weighted_raw_earnings", paste0("A=",a,"_",spec[[1]]),
                                   if (is.finite(raw_total) && raw_total != 0) sum(ww[jj]*y[jj], na.rm=TRUE)/raw_total else NA_real_)
    }
  }
  for (ss in sort(unique(src))) {
    ii <- capped & src == ss
    out[[length(out)+1L]] <- add("cap_by_source", "n_capped", ss, sum(ii))
  }
  out[[length(out)+1L]] <- add("extremes", "n_at_999995", value = sum(obs & y == 999995))
  out[[length(out)+1L]] <- add("extremes", "n_at_999995_A0", value = sum(obs & y == 999995 & A == 0L))
  out[[length(out)+1L]] <- add("extremes", "n_at_999995_A1", value = sum(obs & y == 999995 & A == 1L))
  out[[length(out)+1L]] <- add("extremes", "top_20_values", text = paste(sort(y[obs], decreasing=TRUE)[seq_len(min(20L,sum(obs)))], collapse=";"))
  do.call(rbind, out)
}

# Dedicated survey-weighted ATT balance table for the 19 fixed Wave I
# Feelings Scale items. It is intentionally not limited by max_balance_variables.
build_protected_h1fs_balance <- function(main_df, cfg, A, survey_w, att_post_w) {
  # Diagnostic variable set is deliberately independent of protected_W so this
  # table stays comparable across protected_W_mode settings.
  required_vars <- c(paste0("H1FS", 1:19), "MHSum_W1")
  assert_required_columns(main_df, required_vars, "baseline-depression balance audit")
  vars <- intersect(unique(c(required_vars, as.character(cfg$analysis$h1fs_balance_vars))), names(main_df))
  vars <- vars[vars %in% names(main_df)]
  rows <- lapply(vars, function(v) tryCatch({
    # Use the same frozen complete-Wave-I semantic rule as screening and final
    # nuisance fitting; do not independently recreate H1FS missing codes here.
    rule <- get_missing_rule(main_df[[v]], cfg$preprocessing, variable_name = v)
    masks <- missing_masks_from_rule(main_df[[v]], rule)
    x <- masks$numeric
    x[masks$general | masks$skip] <- NA_real_
    value_row <- balance_one_variable(x, A, survey_w, att_post_w, v)
    miss_row <- balance_one_variable(as.integer(masks$general | masks$skip),
                                     A, survey_w, att_post_w,
                                     paste0(v, "__missing"))
    if (is.null(value_row))
      stop("Protected H1FS balance returned no estimable value contrast.", call. = FALSE)
    value_row$missing_smd_pre <- if (is.null(miss_row)) NA_real_ else miss_row$smd_pre
    value_row$missing_smd_post <- if (is.null(miss_row)) NA_real_ else miss_row$smd_post
    value_row
  }, error = function(e)
    stop(sprintf("Protected H1FS balance failed for '%s': %s", v, conditionMessage(e)),
         call. = FALSE)))
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) return(data.frame())
  out <- do.call(rbind, rows)
  out$comparison <- "A=1_vs_A=0_ATT_all_baseline_items_and_total"
  out$abs_smd_pre <- abs(out$smd_pre); out$abs_smd_post <- abs(out$smd_post)
  out$abs_missing_smd_post <- abs(out$missing_smd_post)
  out$exceeds_0_10 <- (is.finite(out$abs_smd_post) & out$abs_smd_post > 0.10) |
    (is.finite(out$abs_missing_smd_post) & out$abs_missing_smd_post > 0.10)
  out <- out[, c("comparison","variable","type","smd_pre","smd_post",
                 "abs_smd_pre","abs_smd_post","missing_smd_pre","missing_smd_post",
                 "abs_missing_smd_post","exceeds_0_10","max_level")]
  out[order(-pmax(out$abs_smd_post, out$abs_missing_smd_post, na.rm = TRUE)), , drop=FALSE]
}

estimate_joint_att_under_clips <- function(tmle_fit, cfg, g_lower, g_upper,
                                           pi_lower, pi_upper, label) {
  required <- c("Qbar1W", "Qbar0W", "QbarAW", "gn_raw", "pi_AW_raw",
                "pi_1W_raw", "pi_0W_raw", "att_components", "weights",
                "respondent_ids", "survey_design_frame", "y_lower", "y_range")
  missing_req <- required[vapply(required, function(nm) is.null(tmle_fit[[nm]]), logical(1))]
  if (length(missing_req))
    stop("Clip sensitivity is missing stored fit component(s): ",
         paste(missing_req, collapse = ", "), call. = FALSE)
  ac <- tmle_fit$att_components
  A <- as.integer(ac$A); delta <- as.integer(ac$delta_Y)
  Y_bounded <- as.numeric(ac$Y_bounded_orig)
  weights <- as.numeric(ac$weights); cluster <- as.character(ac$cluster)
  strata <- if (!is.null(ac$strata)) as.character(ac$strata) else NULL
  w_norm <- weights / mean(weights)
  den_att <- sum(w_norm * A)
  p_treat_w <- den_att / length(weights)
  if (!is.finite(den_att) || den_att <= 0 || !is.finite(p_treat_w) || p_treat_w <= 0)
    stop("Clip sensitivity ATT denominator is invalid.", call. = FALSE)
  
  clip <- function(p, lo, hi) pmin(pmax(as.numeric(p), lo), hi)
  g <- clip(tmle_fit$gn_raw, g_lower, g_upper)
  pi_AW <- clip(tmle_fit$pi_AW_raw, pi_lower, pi_upper)
  pi_1W <- clip(tmle_fit$pi_1W_raw, pi_lower, pi_upper)
  pi_0W <- clip(tmle_fit$pi_0W_raw, pi_lower, pi_upper)
  if (any(!is.finite(c(g, pi_AW, pi_1W, pi_0W))))
    stop("Clip sensitivity encountered non-finite held-out nuisance predictions.", call. = FALSE)
  
  target <- retarget_stored_composite(tmle_fit,cfg,g_lower,g_upper,pi_lower,pi_upper)
  mu1 <- target$mu1; mu0 <- target$mu0; att <- target$estimate
  D1 <- target$D1; D0 <- target$D0; D <- target$D
  t1 <- list(normalized_score=target$score1); t0 <- list(normalized_score=target$score0)
  inf <- cluster_inference_from_eif(
    D, weights, cluster, att, strata = strata,
    design_frame = tmle_fit$survey_design_frame,
    domain_ids = tmle_fit$respondent_ids,
    id_var = cfg$analysis$id_var, cluster_var = cfg$analysis$cluster_var,
    strata_var = cfg$analysis$strata_var, weight_var = cfg$analysis$weight_var)
  
  report_ratio <- compensation_ratio_translation_enabled(cfg)
  pct_prev <- pct_prev_se <- pct_prev_lo <- pct_prev_hi <- pct_prev_p <- NA_real_
  if (report_ratio) {
    if (!is.finite(mu1) || !is.finite(mu0) || mu1 <= 0 || mu0 <= 0)
      stop("Clip sensitivity ratio translation requires positive targeted component means.", call. = FALSE)
    pct_prev <- 100 * (mu0 - mu1) / mu1
    D_pct_prev <- 100 * (D0 / mu1 - mu0 * D1 / mu1^2)
    inf_pct <- cluster_inference_from_eif(
      D_pct_prev, weights, cluster, pct_prev, strata = strata,
      design_frame = tmle_fit$survey_design_frame,
      domain_ids = tmle_fit$respondent_ids,
      id_var = cfg$analysis$id_var, cluster_var = cfg$analysis$cluster_var,
      strata_var = cfg$analysis$strata_var, weight_var = cfg$analysis$weight_var)
    pct_prev_se <- inf_pct$se; pct_prev_lo <- inf_pct$ci[1L]
    pct_prev_hi <- inf_pct$ci[2L]; pct_prev_p <- inf_pct$p
  }
  
  controls <- A == 0L
  ctrl_odds <- g[controls] / (1 - g[controls])
  ctrl_survey_odds <- weights[controls] * ctrl_odds
  # Actual residual weights: only observed controls contribute.
  observed_controls <- controls & delta == 1L & (tmle_fit$eligibility %||% rep(1L,length(A))) == 1L
  ctrl_ipcw <- weights[observed_controls] *
    (g[observed_controls] / (1 - g[observed_controls])) / pi_AW[observed_controls]
  data.frame(
    scenario = label,
    compensation_transform = if (identical(cfg$outcome$family, "Compensation"))
      tolower(cfg$outcome$compensation_transform %||% "identity") else NA_character_,
    prevention_gain_defined = report_ratio,
    g_lower = g_lower, g_upper = g_upper,
    pi_lower = pi_lower, pi_upper = pi_upper,
    att_estimate = att, att_se = inf$se,
    att_ci_lower = inf$ci[1L], att_ci_upper = inf$ci[2L], att_p = inf$p,
    mu1 = mu1, mu0 = mu0,
    prevention_gain_pct = pct_prev,
    prevention_gain_se = pct_prev_se,
    prevention_gain_ci_lower = pct_prev_lo,
    prevention_gain_ci_upper = pct_prev_hi,
    prevention_gain_p = pct_prev_p,
    target_score_mu1 = t1$normalized_score,
    target_score_mu0 = t0$normalized_score,
    scaled_eif_mean = (sum(w_norm * D) / length(weights)) / tmle_fit$y_range,
    frac_g_clipped = mean(abs(g - tmle_fit$gn_raw) > 1e-12),
    frac_pi_AW_clipped = mean(abs(pi_AW - tmle_fit$pi_AW_raw) > 1e-12),
    frac_pi1_clipped = mean(abs(pi_1W - tmle_fit$pi_1W_raw) > 1e-12),
    frac_pi0_clipped = mean(abs(pi_0W - tmle_fit$pi_0W_raw) > 1e-12),
    att_control_odds_ess = kish_eff_n(ctrl_odds),
    att_control_odds_p99 = if (length(ctrl_odds)) as.numeric(stats::quantile(ctrl_odds, 0.99, names = FALSE, type = 8)) else NA_real_,
    att_control_odds_max = if (length(ctrl_odds)) max(ctrl_odds) else NA_real_,
    att_control_survey_weight_ess = kish_eff_n(ctrl_survey_odds),
    att_control_ipcw_n_observed = sum(observed_controls),
    att_residual_weight_scope = "eligible_observed_outcome_residual_only;eligibility_residual_uses_all_rows",
    att_control_ipcw_weight_ess = kish_eff_n(ctrl_ipcw),
    att_control_ipcw_weight_p99 = if (length(ctrl_ipcw)) as.numeric(stats::quantile(ctrl_ipcw, 0.99, names = FALSE, type = 8)) else NA_real_,
    att_control_ipcw_weight_max = if (length(ctrl_ipcw)) max(ctrl_ipcw) else NA_real_,
    stringsAsFactors = FALSE)
}

# ATTs within prespecified subgroups from one screening and
# CV-TMLE fit. target_composite_means() already accepts a domain: it targets the
# ATT among the treated within the domain and returns that parameter's influence
# function, zero outside the domain, so the full-design survey-domain variance of
# cluster_inference_from_eif() applies unchanged. The first row (all) re-targets the
# whole analytic sample and must reproduce the headline ATT.
build_att_subgroup_effects <- function(tmle_fit, cfg, main_df) {
  sg <- cfg$diagnostics$att_subgroups
  if (!isTRUE(sg$enabled %||% FALSE) || !length(sg$specs)) return(data.frame())
  if (is.null(tmle_fit) || is.null(tmle_fit$att_components)) return(data.frame())
  cap <- tmle_fit$cap_inference$D
  if (!is.null(cap) && any(cap != 0))
    stop("Subgroup ATTs are not available with an estimated outcome cap: the cap's ",
         "influence term is not restricted to the subgroup.", call. = FALSE)
  cfg <- adopt_fit_g_bound(cfg, tmle_fit)
  ac <- tmle_fit$att_components
  ids <- as.character(tmle_fit$respondent_ids)
  idx <- match(ids, as.character(main_df[[cfg$analysis$id_var]]))
  if (anyNA(idx))
    stop("Subgroup ATTs: some analytic respondents are absent from the analysis data.", call. = FALSE)
  A <- as.integer(ac$A); w <- as.numeric(ac$weights)
  strata <- if (!is.null(ac$strata)) as.character(ac$strata) else NULL
  gl <- cfg$final_tmle$g_lower; gu <- cfg$final_tmle$g_upper
  pl <- cfg$final_tmle$pi_lower; pu <- cfg$final_tmle$pi_upper
  g <- pmin(pmax(as.numeric(tmle_fit$gn_raw), gl), gu)
  min_t <- as.integer(sg$min_treated %||% 30L)
  # a subgroup ATT re-targets nuisance models fitted on the whole
  # sample, so it is valid only if every outer fold's models conditioned on the subgroup
  # variable. Count the folds whose final design (or forced set) contains it; names are
  # matched without regard to case, as the forced set is.
  kept <- tmle_fit$kept_by_fold
  if (is.null(kept) || !length(unlist(kept))) kept <- tmle_fit$selected_by_fold
  forced_keys <- tolower(get_mandatory_W(cfg))
  n_folds <- length(kept)
  folds_with <- function(v) sum(vapply(kept, function(k) tolower(v) %in% c(tolower(k), forced_keys), logical(1)))
  find_col <- function(v) { hit <- names(main_df)[tolower(names(main_df)) == tolower(v)]; if (length(hit)) hit[1L] else NA_character_ }
  infer <- function(D, est) cluster_inference_from_eif(
    D, w, as.character(ac$cluster), est, strata = strata,
    design_frame = tmle_fit$survey_design_frame, domain_ids = ids,
    id_var = cfg$analysis$id_var, cluster_var = cfg$analysis$cluster_var,
    strata_var = cfg$analysis$strata_var, weight_var = cfg$analysis$weight_var)
  retarget <- function(d) retarget_stored_composite(tmle_fit, cfg, gl, gu, pl, pu,
                                                    estimand = "att", domain = d)
  blank <- data.frame(
    subgroup_variable = NA_character_, raw_variable = NA_character_, subgroup = NA_character_,
    n = NA_integer_, n_treated = NA_integer_, weighted_share_treated = NA_real_,
    att_estimate = NA_real_, att_se = NA_real_, att_ci_lower = NA_real_, att_ci_upper = NA_real_,
    att_p = NA_real_, inference_df = NA_real_, effective_clusters = NA_real_,
    mu1 = NA_real_, mu0 = NA_real_,
    att_onestep = NA_real_, control_odds_max = NA_real_, control_survey_odds_ess = NA_real_,
    n_folds_with_variable = NA_integer_,
    note = NA_character_, stringsAsFactors = FALSE)
  make_row <- function(name, variable, label, d = NULL, tg = NULL, est = NULL, D = NULL, note = NA_character_) {
    r <- blank
    r$subgroup_variable <- name; r$raw_variable <- variable; r$subgroup <- label; r$note <- note
    if (!is.null(d)) {
      r$n <- sum(d); r$n_treated <- sum(d & A == 1L)
      # counts under 10 are not published.
      if (r$n < 10L || r$n_treated < 10L || r$n - r$n_treated < 10L) { r$n <- NA_integer_; r$n_treated <- NA_integer_ }
      r$weighted_share_treated <- sum(w[d & A == 1L]) / sum(w[d])
    }
    if (!is.null(tg)) { est <- tg$estimate; D <- tg$D
      r$mu1 <- tg$mu1; r$mu0 <- tg$mu0; r$att_onestep <- tg$onestep
      ctrl <- d & A == 0L
      odds <- g[ctrl] / (1 - g[ctrl])
      r$control_odds_max <- if (length(odds)) min(max(odds), as.numeric(cfg$diagnostics$overlap_bands$top_code_odds %||% 50)) else NA_real_   
      r$control_survey_odds_ess <- kish_eff_n(w[ctrl] * odds)
    }
    if (!is.null(D)) {
      inf <- infer(D, est)
      r$att_estimate <- est; r$att_se <- inf$se; r$att_ci_lower <- inf$ci[1L]
      r$att_ci_upper <- inf$ci[2L]; r$att_p <- inf$p; r$inference_df <- inf$df %||% NA_real_
      r$effective_clusters <- inf$Gstar %||% NA_real_
    }
    r
  }
  d_all <- rep(TRUE, length(A))
  t_all <- retarget(d_all)
  # check, not only state, that the whole-sample row is the headline.
  headline <- suppressWarnings(as.numeric(tmle_fit$result$estimate[1L]))
  all_note <- if (length(headline) && is.finite(headline) &&
                  abs(t_all$estimate - headline) > 1e-8 * max(1, abs(headline)))
    sprintf("WARNING: differs from the headline ATT (%.6g); do not use the subgroup rows", headline) else
    "whole analytic sample; equals the headline ATT"
  rows <- list(make_row("all", NA_character_, "all", d_all, t_all, note = all_note))
  for (spec in sg$specs) {
    col <- find_col(spec$variable)
    if (is.na(col)) {
      rows[[length(rows) + 1L]] <- make_row(spec$name, spec$variable, NA_character_,
                                            note = "variable not in the analysis data")
      next
    }
    nf <- folds_with(spec$variable)
    if (nf < n_folds) {
      r <- make_row(spec$name, spec$variable, NA_character_,
        note = sprintf(paste0("not estimated: %s was in the nuisance models in %d of %d outer folds; ",
                              "add it to NAMED_CONFOUNDER_SET to estimate this subgroup"), spec$variable, nf, n_folds))
      r$n_folds_with_variable <- nf
      rows[[length(rows) + 1L]] <- r
      next
    }
    i0 <- length(rows)
    x <- main_df[[col]][idx]
    if (!is.null(spec$cutpoint)) {
      xv <- suppressWarnings(as.numeric(as.character(x)))
      groups <- list(!is.na(xv) & xv >= spec$cutpoint, !is.na(xv) & xv < spec$cutpoint)
      labels <- c(paste0(">= ", spec$cutpoint), paste0("< ", spec$cutpoint))
      n_missing <- sum(is.na(xv))
    } else {
      xc <- trimws(as.character(x))
      lev <- as.character(spec$levels %||% sort(unique(xc[!is.na(xc) & nzchar(xc)])))
      groups <- lapply(lev, function(l) !is.na(xc) & xc == l)
      labels <- lev
      n_missing <- sum(!Reduce(`|`, groups))
    }
    fitted <- list()
    for (k in seq_along(groups)) {
      d <- groups[[k]]
      if (sum(d & A == 1L) < min_t || sum(d & A == 0L) < min_t) {
        rows[[length(rows) + 1L]] <- make_row(spec$name, spec$variable, labels[k], d,
          note = sprintf("fewer than %d treated or untreated respondents; not estimated", min_t))
        next
      }
      # one subgroup that cannot be targeted does not lose the table.
      tg <- tryCatch(retarget(d), error = function(e) e)
      if (inherits(tg, "error")) {
        rows[[length(rows) + 1L]] <- make_row(spec$name, spec$variable, labels[k], d,
          note = paste("not estimated: targeting failed:", conditionMessage(tg)))
        next
      }
      fitted[[length(fitted) + 1L]] <- list(label = labels[k], tg = tg)
      rows[[length(rows) + 1L]] <- make_row(spec$name, spec$variable, labels[k], d, tg,
        note = if (n_missing >= 10L) sprintf("%d respondents with no value are in no subgroup", n_missing) else
          if (n_missing > 0L) "fewer than 10 respondents with no value are in no subgroup" else NA_character_)
    }
    if (length(fitted) >= 2L) for (k in 2:length(fitted)) {
      rows[[length(rows) + 1L]] <- make_row(
        spec$name, spec$variable,
        sprintf("difference: (%s) minus (%s)", fitted[[k]]$label, fitted[[1L]]$label),
        est = fitted[[k]]$tg$estimate - fitted[[1L]]$tg$estimate,
        D = fitted[[k]]$tg$D - fitted[[1L]]$tg$D,
        note = "difference of subgroup ATTs; interval and p-value test equal effects")
    }
    for (j in seq_len(length(rows) - i0)) rows[[i0 + j]]$n_folds_with_variable <- nf
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# shared inputs for the ATT balance battery. Rows follow the fit's
# respondent IDs; the weights are the cross-fitted ones the estimator uses (survey
# weight for the treated, survey weight x g/(1-g) for controls, with g the bounded
# out-of-fold propensity). `adjusted` is every variable any nuisance model saw: the
# forced set plus the variables kept in any outer fold.
att_balance_frame <- function(tmle_fit, cfg, main_df, extra = character(0)) {
  ac <- tmle_fit$att_components
  ids <- as.character(tmle_fit$respondent_ids)
  idx <- match(ids, as.character(main_df[[cfg$analysis$id_var]]))
  if (anyNA(idx))
    stop("Balance diagnostics: some analytic respondents are absent from the analysis data.", call. = FALSE)
  A <- as.integer(ac$A); w <- as.numeric(ac$weights); g <- as.numeric(tmle_fit$gn)
  kept <- tmle_fit$kept_by_fold
  if (is.null(kept) || !length(unlist(kept))) kept <- tmle_fit$selected_by_fold
  adjusted <- unique(c(get_mandatory_W(cfg), unlist(kept, use.names = FALSE)))
  # copy only the columns the caller needs (the adjusted set plus
  # `extra`), not the whole analysis frame.
  cols <- intersect(unique(c(adjusted, extra)), names(main_df))
  list(df = main_df[idx, cols, drop = FALSE], A = A, w = w, g = g,
       w_att = w * ifelse(A == 1L, 1, g / pmax(1 - g, 1e-6)),
       fold = as.integer(tmle_fit$outer_fold), kept_by_fold = kept,
       adjusted = adjusted)
}

# Balance rows (survey-weighted before, ATT-weighted after) for `vars` on the rows in `rows`.
att_balance_rows <- function(bf, cfg, vars, rows = rep(TRUE, length(bf$A)), label = "") {
  vars <- intersect(unique(as.character(vars)), names(bf$df))
  out <- lapply(vars, function(v) {
    rule <- get_missing_rule(bf$df[[v]], cfg$preprocessing, variable_name = v)
    x <- prepare_balance_variable(bf$df[[v]], rule, cfg$preprocessing)
    r <- tryCatch(balance_one_variable(x[rows], bf$A[rows], bf$w[rows], bf$w_att[rows], v),
                  error = function(e) NULL)
    if (!is.null(r)) r$comparison <- label
    r
  })
  out <- Filter(Negate(is.null), out)
  if (!length(out)) return(data.frame())
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# How many of the balanced variables would exceed |SMD| thr by chance alone, if the groups
# were exchangeable: an SMD's sampling SD is about sqrt(1/ESS_treated + 1/ESS_control).
# both sizes are Kish effective sizes of the survey (x ATT) weights (the raw
# treated count overstated precision), and a factor reports its worst level, so a variable
# with L levels counts as L - 1 chances (levels treated as independent; a binary variable is
# one chance because its two level SMDs are equal in size). n_levels: one entry per variable.
smd_chance_count <- function(n_levels, ess_treated, ess_control, thr) {
  n_levels <- as.numeric(n_levels); n_levels <- n_levels[is.finite(n_levels)]
  if (!length(n_levels) || !is.finite(ess_treated) || !is.finite(ess_control) ||
      ess_treated < 1 || ess_control < 1) return(NA_real_)
  p <- 2 * stats::pnorm(-thr / sqrt(1 / ess_treated + 1 / ess_control))
  sum(1 - (1 - p)^pmax(1, n_levels - 1))
}
# Number of levels each balanced variable has within `rows` (1 for a numeric variable), as
# balance_one_variable() sees it.
balance_level_counts <- function(bf, cfg, vars, rows) {
  vapply(as.character(vars), function(v) {
    rule <- get_missing_rule(bf$df[[v]], cfg$preprocessing, variable_name = v)
    x <- prepare_balance_variable(bf$df[[v]], rule, cfg$preprocessing)[rows]
    if (is.numeric(x) || is.integer(x)) return(1)
    xc <- as.character(x); xc[is.na(xc)] <- "Missing"
    as.numeric(length(unique(xc)))
  }, numeric(1), USE.NAMES = FALSE)
}

# One row per outer fold: the fold's held-out rows, weighted by the propensity model
# that never saw them, checked against that fold's own adjustment set. Meant to spot a
# badly fitted fold; the pooled ATT balance table is the main result.
build_att_balance_by_fold <- function(tmle_fit, cfg, main_df) {
  bf <- att_balance_frame(tmle_fit, cfg, main_df)
  thr <- as.numeric(cfg$diagnostics$balance_threshold %||% 0.1)
  rows <- lapply(sort(unique(bf$fold)), function(v) {
    r <- bf$fold == v
    vars <- unique(c(get_mandatory_W(cfg), bf$kept_by_fold[[v]]))
    tab <- att_balance_rows(bf, cfg, vars, r, paste0("fold_", v))
    a <- if (nrow(tab)) abs(tab$smd_post) else numeric(0)
    ctrl <- r & bf$A == 0L
    odds <- bf$g[ctrl] / pmax(1 - bf$g[ctrl], 1e-6)
    worst <- if (any(is.finite(a))) which.max(replace(a, !is.finite(a), -Inf)) else NA_integer_
    data.frame(
      outer_fold = v, n = sum(r), n_treated = sum(r & bf$A == 1L),
      n_variables_adjusted = length(vars), n_variables_balanced = nrow(tab),
      control_att_weight_ess = kish_eff_n(bf$w[ctrl] * odds),
      control_odds_max = if (length(odds)) min(max(odds), as.numeric(cfg$diagnostics$overlap_bands$top_code_odds %||% 50)) else NA_real_,   
      max_abs_smd_post = if (is.na(worst)) NA_real_ else a[worst],
      variable_max_abs_smd_post = if (is.na(worst)) NA_character_ else tab$variable[worst],
      n_abs_smd_post_above_threshold = sum(a > thr, na.rm = TRUE),
      n_expected_above_threshold_by_chance = smd_chance_count(
        balance_level_counts(bf, cfg, tab$variable[is.finite(a)], r),
        kish_eff_n(bf$w[r & bf$A == 1L]), kish_eff_n(bf$w[ctrl] * odds), thr),
      threshold = thr, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# the most imbalanced candidates after ATT weighting that no
# nuisance model adjusted for. Read from the all-candidate scan that the ATT balance
# table already computes. A large post-weighting imbalance here, on a variable that
# plausibly affects hours, is the visible trace of a confounder the screen dropped.
build_att_unselected_imbalance <- function(bal_att, tmle_fit, cfg) {
  scan <- attr(bal_att, "all_candidate_balance_scan")
  if (is.null(scan) || !nrow(scan)) return(data.frame())
  # a variable counts as adjusted only if it was forced in or in the
  # final design of every outer fold; partly adjusted variables are listed with their
  # fold count (one kept in 1 of 5 folds was unadjusted for 80% of respondents).
  sf <- tmle_fit$selection_frequency
  V <- if (!is.null(sf) && nrow(sf)) sf$n_folds[1L] else length(tmle_fit$kept_by_fold)
  nf <- if (!is.null(sf) && nrow(sf)) sf$n_folds_in_final_design[match(scan$variable, sf$variable)] else
    vapply(scan$variable, function(v) sum(vapply(tmle_fit$kept_by_fold, function(k) v %in% k, logical(1))), integer(1))
  nf[is.na(nf)] <- 0L
  forced <- tolower(scan$variable) %in% tolower(get_mandatory_W(cfg))
  pick <- !forced & nf < V & is.finite(scan$abs_smd_post)
  s <- scan[pick, , drop = FALSE]
  if (!nrow(s)) return(data.frame())
  s$n_folds_in_final_design <- nf[pick]
  s <- s[order(-s$abs_smd_post), , drop = FALSE]
  s <- s[seq_len(min(as.integer(cfg$diagnostics$att_unselected_top_n %||% 20L), nrow(s))), , drop = FALSE]
  items_out <- if (isTRUE(cfg$final_tmle$drop_items_when_summary %||% TRUE) &&
                   identical(cfg$analysis$protected_W_mode %||% "items", "summary"))
    as.character(cfg$final_tmle$protected_W_items %||% paste0("H1FS", 1:19)) else character(0)
  # Variables that never reached a lasso (prefilter or exclusion) are told apart from
  # those the screen saw and did not keep.
  slog <- tmle_fit$selection_log
  in_pool <- if (!is.null(slog) && nrow(slog)) {
    keep <- if ("prefilter_kept" %in% names(slog)) (slog$prefilter_kept %in% TRUE | is.na(slog$prefilter_kept)) else rep(TRUE, nrow(slog))
    unique(as.character(slog$variable[keep]))
  } else s$variable
  s$reason_not_adjusted <- ifelse(s$variable %in% items_out,
    "excluded from the screen: item of the forced Wave I total",
    ifelse(canonical_role_key(s$variable) %in% birthweight_parts_out_of_screen(cfg),   
    "excluded from the screen: part of the forced birth weight",
    ifelse(s$n_folds_in_final_design > 0L, "kept in some outer folds only",
      ifelse(s$variable %in% in_pool, "screened, not selected in any outer fold",
             "never screened (prefilter or exclusion)"))))
  s$n_folds <- V
  s$n_candidates_scanned <- nrow(scan)
  s$n_unadjusted_above_threshold <- sum(!forced & nf < V &
                                          scan$abs_smd_post > (cfg$diagnostics$balance_threshold %||% 0.1),
                                        na.rm = TRUE)
  s$rank <- seq_len(nrow(s))
  rownames(s) <- NULL
  s
}

# distributions of the adjusted numeric covariates by exposure,
# before and after ATT weighting, as binned weighted shares that can leave the
# enclave. Bins start at pooled quantiles (or at each value, for variables with few
# distinct values) and adjacent bins are merged until every bin holds at least
# min_cell treated and min_cell control respondents (unweighted), so no published
# share rests on fewer people; the outermost bins are open-ended, so no single
# respondent's extreme value is shown. Missing values are reported in their own row
# and blanked when either group has fewer than min_cell missing.
build_att_overlap_bins <- function(tmle_fit, cfg, main_df) {
  oc <- cfg$diagnostics$overlap_bins %||% list()
  if (!isTRUE(oc$enabled %||% TRUE)) return(data.frame())
  bf <- att_balance_frame(tmle_fit, cfg, main_df)
  min_cell <- as.integer(oc$min_cell %||% 10L)
  n_bins <- as.integer(oc$n_bins %||% 20L)
  max_discrete <- as.integer(oc$max_distinct_discrete %||% 10L)
  A <- bf$A; w <- bf$w; wa <- bf$w_att
  share <- function(wt, sel, den) if (sum(wt[den]) > 0) sum(wt[sel]) / sum(wt[den]) else NA_real_
  fmt <- function(z) trimws(formatC(z, digits = 4, format = "g"))
  out <- list()
  for (v in bf$adjusted) {
    if (!v %in% names(bf$df)) next
    rule <- get_missing_rule(bf$df[[v]], cfg$preprocessing, variable_name = v)
    x <- prepare_balance_variable(bf$df[[v]], rule, cfg$preprocessing)
    if (!is.numeric(x)) next
    ok <- is.finite(x)
    if (sum(ok & A == 1L) < 2L * min_cell || sum(ok & A == 0L) < 2L * min_cell) next
    vals <- sort(unique(x[ok]))
    discrete <- length(vals) <= max_discrete
    if (discrete) {
      bin <- match(x, vals); nb <- length(vals)
    } else {
      edges <- unique(stats::quantile(x[ok], probs = seq(0, 1, length.out = n_bins + 1L), type = 8, names = FALSE))
      nb <- length(edges) - 1L
      bin <- findInterval(x, edges, rightmost.closed = TRUE, all.inside = TRUE)
    }
    n1 <- tabulate(bin[ok & A == 1L], nb); n0 <- tabulate(bin[ok & A == 0L], nb)
    grp <- integer(nb); cur <- 1L; a1 <- 0; a0 <- 0
    for (b in seq_len(nb)) {
      grp[b] <- cur; a1 <- a1 + n1[b]; a0 <- a0 + n0[b]
      if (a1 >= min_cell && a0 >= min_cell && b < nb) { cur <- cur + 1L; a1 <- 0; a0 <- 0 }
    }
    if ((a1 < min_cell || a0 < min_cell) && cur > 1L) grp[grp == cur] <- cur - 1L
    K <- max(grp)
    if (K < 2L) next
    mb <- grp[bin]
    rows <- lapply(seq_len(K), function(k) {
      members <- which(grp == k)
      if (discrete) {
        lo <- vals[min(members)]; hi <- vals[max(members)]
        label <- if (lo == hi) fmt(lo) else paste0(fmt(lo), " to ", fmt(hi))
      } else {
        lo <- if (k == 1L) NA_real_ else edges[min(members)]
        hi <- if (k == K) NA_real_ else edges[max(members) + 1L]
        # findInterval() makes bins closed on the left, [lo, hi), so
        # the labels say so (v1 labelled them (lo, hi] and misplaced tied values).
        label <- if (k == 1L) paste0("< ", fmt(hi)) else if (k == K) paste0(">= ", fmt(lo)) else
          paste0("[", fmt(lo), ", ", fmt(hi), ")")
      }
      inb <- ok & !is.na(mb) & mb == k
      data.frame(variable = v, kind = if (discrete) "discrete" else "binned", bin = k, bin_label = label,
                 lower = lo, upper = hi, n_base_bins = length(members),
                 # how many 1/n_bins quantile slices of all respondents the bin
                 # holds (tied quantiles can make one bin hold several); the plot divides by it.
                 slices = if (discrete) 1 else n_bins * sum(inb) / sum(ok),
                 share_treated = share(w, inb & A == 1L, ok & A == 1L),
                 share_control_pre = share(w, inb & A == 0L, ok & A == 0L),
                 share_control_post = share(wa, inb & A == 0L, ok & A == 0L),
                 stringsAsFactors = FALSE)
    })
    miss1 <- sum(!ok & A == 1L); miss0 <- sum(!ok & A == 0L)
    show_miss <- miss1 >= min_cell && miss0 >= min_cell
    rows[[length(rows) + 1L]] <- data.frame(
      variable = v, kind = "missing", bin = NA_integer_, bin_label = "missing", lower = NA_real_, upper = NA_real_,
      n_base_bins = NA_integer_, slices = NA_real_,
      share_treated = if (show_miss) share(w, !ok & A == 1L, A == 1L) else NA_real_,
      share_control_pre = if (show_miss) share(w, !ok & A == 0L, A == 0L) else NA_real_,
      share_control_post = if (show_miss) share(wa, !ok & A == 0L, A == 0L) else NA_real_,
      stringsAsFactors = FALSE)
    out[[v]] <- do.call(rbind, rows)
  }
  if (!length(out)) return(data.frame())
  res <- do.call(rbind, out)
  # only weighted shares are published; unweighted bin counts, with
  # the published totals, would let a blanked missing cell be recovered by subtraction.
  res$min_cell <- min_cell
  rownames(res) <- NULL
  res
}

# Draw the binned shares: treated (black), controls before weighting (grey, dashed)
# and controls after ATT weighting (orange). Built from the exportable table only.
# A bin merged from several quantile slices is shown per slice, so merging for
# disclosure does not draw a spike.
plot_att_overlap_bins <- function(bins, path, per_page = 12L) {
  if (is.null(bins) || !nrow(bins)) return(invisible(NULL))
  vars <- unique(bins$variable)
  grDevices::pdf(path, width = 11, height = 8.5)
  on.exit(grDevices::dev.off(), add = TRUE)
  op <- graphics::par(mfrow = c(3, 4), mar = c(4.5, 3.2, 2.2, 0.6), mgp = c(2, 0.6, 0))
  on.exit(graphics::par(op), add = TRUE, after = FALSE)
  for (i in seq_along(vars)) {
    b <- bins[bins$variable == vars[i] & bins$kind != "missing", , drop = FALSE]
    k <- seq_len(nrow(b))
    per <- ifelse(b$kind == "binned", b$slices, 1)   
    b$share_treated <- b$share_treated / per; b$share_control_pre <- b$share_control_pre / per
    b$share_control_post <- b$share_control_post / per
    ymax <- max(c(b$share_treated, b$share_control_pre, b$share_control_post), na.rm = TRUE)
    graphics::plot(k, b$share_treated, type = "n", ylim = c(0, 1.12 * ymax), xaxt = "n",
                   xlab = "", ylab = if (all(b$kind == "binned")) "weighted share per quantile slice" else "weighted share",
                   main = vars[i], cex.main = 0.95)
    graphics::axis(1, at = k, labels = b$bin_label, las = 2, cex.axis = 0.55)
    graphics::lines(k, b$share_control_pre, type = "b", pch = 1, lty = 2, col = "grey45")
    graphics::lines(k, b$share_control_post, type = "b", pch = 16, col = "#D9622B")
    graphics::lines(k, b$share_treated, type = "b", pch = 15, col = "black")
    if ((i - 1L) %% per_page == 0L)
      graphics::legend("topright", legend = c("Depressed (treated)", "Controls, before weighting", "Controls, ATT-weighted"),
                       col = c("black", "grey45", "#D9622B"), pch = c(15, 1, 16), lty = c(1, 2, 1), bty = "n", cex = 0.65)
  }
  invisible(path)
}

att_subgroup_masks <- function(spec, x) {
  if (!is.null(spec$cutpoint)) {
    xv <- suppressWarnings(as.numeric(as.character(x)))
    list(masks = list(!is.na(xv) & xv >= spec$cutpoint, !is.na(xv) & xv < spec$cutpoint),
         labels = c(paste0(">= ", spec$cutpoint), paste0("< ", spec$cutpoint)))
  } else {
    xc <- trimws(as.character(x))
    lev <- as.character(spec$levels %||% sort(unique(xc[!is.na(xc) & nzchar(xc)])))
    list(masks = lapply(lev, function(l) !is.na(xc) & xc == l), labels = lev)
  }
}

build_att_subgroup_balance <- function(tmle_fit, cfg, main_df) {
  sg <- cfg$diagnostics$att_subgroups
  if (!isTRUE(sg$enabled %||% FALSE) || !length(sg$specs)) return(data.frame())
  bf <- att_balance_frame(tmle_fit, cfg, main_df,
                          extra = vapply(sg$specs, function(s) as.character(s$variable), character(1)))
  min_t <- as.integer(sg$min_treated %||% 30L)
  thr <- as.numeric(cfg$diagnostics$balance_threshold %||% 0.1)
  out <- list()
  for (spec in sg$specs) {
    if (!spec$variable %in% names(bf$df)) {
      message(sprintf("  [diag] Subgroup balance: %s is not in the analysis data; skipped.", spec$variable))
      next
    }
    m <- att_subgroup_masks(spec, bf$df[[spec$variable]])
    for (k in seq_along(m$masks)) {
      d <- m$masks[[k]]
      if (sum(d & bf$A == 1L) < min_t || sum(d & bf$A == 0L) < min_t) next
      # The subgroup's defining variable is constant within it.
      tab <- att_balance_rows(bf, cfg, setdiff(bf$adjusted, spec$variable), d,
                              paste0(spec$name, ": ", m$labels[k]))
      if (!nrow(tab)) next
      ctrl <- d & bf$A == 0L
      tab$subgroup_variable <- spec$name; tab$subgroup <- m$labels[k]
      # observed counts under 10 are not published.
      for (cc in c("n_observed_group1", "n_observed_group0"))
        tab[[cc]][!is.na(tab[[cc]]) & tab[[cc]] < 10L] <- NA_integer_
      tab$subgroup_n_treated <- sum(d & bf$A == 1L)
      tab$subgroup_control_att_weight_ess <- kish_eff_n(bf$w_att[ctrl])
      tab$subgroup_n_abs_smd_post_above_threshold <- sum(abs(tab$smd_post) > thr, na.rm = TRUE)
      tab$subgroup_n_expected_above_threshold_by_chance <- smd_chance_count(
        balance_level_counts(bf, cfg, tab$variable[is.finite(tab$smd_post)], d),
        kish_eff_n(bf$w_att[d & bf$A == 1L]), kish_eff_n(bf$w_att[ctrl]), thr)
      out[[length(out) + 1L]] <- tab
    }
  }
  if (!length(out)) return(data.frame())
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

build_att_overlap_by_band <- function(tmle_fit, cfg, main_df) {
  bc <- cfg$diagnostics$overlap_bands %||% list()
  v <- bc$variable %||% "MHSum_W1"
  bf <- att_balance_frame(tmle_fit, cfg, main_df, extra = v)
  if (!v %in% names(bf$df)) {
    message(sprintf("  [diag] Overlap by band: %s is not in the analysis data; skipped.", v))
    return(data.frame())
  }
  cuts <- as.numeric(bc$cuts %||% c(0, 10, 16, 19, 30, Inf))
  min_cell <- as.integer(bc$min_cell %||% 10L)
  x <- suppressWarnings(as.numeric(as.character(bf$df[[v]])))
  band <- cut(x, breaks = cuts, right = FALSE, include.lowest = TRUE)
  A <- bf$A; g <- bf$g
  odds <- g / pmax(1 - g, 1e-6)
  tot_ctrl <- sum(bf$w_att[A == 0L]); tot_trt <- sum(bf$w[A == 1L])
  levs <- c(levels(band), if (any(is.na(band))) NA_character_)
  rows <- lapply(levs, function(l) {
    r <- if (is.na(l)) is.na(band) else !is.na(band) & band == l
    t1 <- r & A == 1L; c0 <- r & A == 0L
    small <- sum(t1) < min_cell || sum(c0) < min_cell
    data.frame(
      variable = v, band = if (is.na(l)) "missing" else l,
      n_treated = if (small) NA_integer_ else sum(t1), n_control = if (small) NA_integer_ else sum(c0),
      suppressed_small_cell = small,
      weighted_share_treated = if (small) NA_real_ else sum(bf$w[t1]) / sum(bf$w[r]),
      share_of_treated_weight = if (small) NA_real_ else sum(bf$w[t1]) / tot_trt,
      share_of_control_att_weight = if (small) NA_real_ else sum(bf$w_att[c0]) / tot_ctrl,
      g_treated_median = if (small) NA_real_ else stats::median(g[t1]),
      g_control_median = if (small) NA_real_ else stats::median(g[c0]),
      control_att_weight_ess = if (small) NA_real_ else kish_eff_n(bf$w_att[c0]),
      control_odds_p99 = if (small) NA_real_ else stats::quantile(odds[c0], 0.99, names = FALSE, type = 8),
      control_odds_max_top_coded = if (small) NA_real_ else min(max(odds[c0]), as.numeric(bc$top_code_odds %||% 50)),
      stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, rows)
  # disclosure. When only one band is blanked, the next smallest is
  # blanked too, so neither can be recovered from the totals; counts are rounded to the
  # nearest 10; the 99th percentile of the control odds is top-coded like the maximum.
  if (sum(res$suppressed_small_cell) == 1L && sum(!res$suppressed_small_cell) >= 2L) {
    open <- which(!res$suppressed_small_cell)
    j <- open[which.min(res$n_treated[open] + res$n_control[open])]
    res[j, setdiff(names(res), c("variable", "band", "suppressed_small_cell"))] <- NA
    res$suppressed_small_cell[j] <- TRUE
  }
  res$n_treated <- round(res$n_treated, -1); res$n_control <- round(res$n_control, -1)
  res$control_odds_p99 <- pmin(res$control_odds_p99, as.numeric(bc$top_code_odds %||% 50))
  res$min_cell <- min_cell
  res
}

# balance on nonlinear terms of the strongest confounder. If the
# propensity model captures Wave I symptoms only roughly, the means of the total can
# balance while its square or its interaction with sex do not. Each term is an R
# expression evaluated in the analysis data; terms whose variables are absent are skipped.
build_att_extra_term_balance <- function(tmle_fit, cfg, main_df) {
  terms <- cfg$diagnostics$balance_extra_terms %||% list()
  if (!length(terms)) return(data.frame())
  bf <- att_balance_frame(tmle_fit, cfg, main_df, extra = unique(unlist(lapply(terms, function(tm)
    tryCatch(all.vars(parse(text = tm$expr)), error = function(e) character(0))))))
  rows <- lapply(terms, function(tm) {
    x <- tryCatch(eval(parse(text = tm$expr), envir = bf$df, enclos = baseenv()),
                  error = function(e) NULL)
    if (is.null(x) || length(x) != length(bf$A)) {
      message(sprintf("  [diag] Nonlinear term %s skipped: its variables are not all in the analysis data.", tm$name))
      return(NULL)
    }
    x <- suppressWarnings(as.numeric(x))
    r <- balance_one_variable(x, bf$A, bf$w, bf$w_att, tm$name)
    r$expression <- tm$expr
    r
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(data.frame())
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

build_att_mnar_pattern_mixture <- function(tmle_fit, cfg) {
  ac <- mnar_composite_components(tmle_fit$att_components)
  if (is.null(ac)) return(data.frame())
  needed <- c("A", "weights", "delta_Y", "pi_AW", "pi_1W", "pi_0W",
              "Y_bounded_orig", "Qbar1W_orig", "Qbar0W_orig", "cluster",
              "psi_att", "att_se", "y_lower", "y_upper", "inference_df")
  if (!all(needed %in% names(ac)))
    stop("MNAR sensitivity is missing required ATT components.", call. = FALSE)
  A <- as.integer(ac$A); w <- as.numeric(ac$weights)
  w_norm <- w / mean(w)
  den_att <- sum(w_norm * A)
  if (!is.finite(den_att) || den_att <= 0)
    stop("MNAR sensitivity has no positive treated mass.", call. = FALSE)
  obs <- ac$delta_Y == 1L & is.finite(ac$Y_bounded_orig)
  ipcw_w <- composite_observed_weights(ac)[obs]
  outcome_sd <- sqrt(weighted_var_safe(ac$Y_bounded_orig[obs], ipcw_w))
  if (!is.finite(outcome_sd) || outcome_sd <= 0)
    stop("MNAR sensitivity could not estimate a positive canonical-outcome SD.", call. = FALSE)
  grid <- sort(unique(as.numeric(cfg$diagnostics$mnar_shift_sd_grid %||%
                                   c(-0.5, -0.25, 0, 0.25, 0.5))))
  pairs <- expand.grid(delta1_sd = grid, delta0_sd = grid,
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  q1 <- as.numeric(ac$Qbar1W_orig); q0 <- as.numeric(ac$Qbar0W_orig)
  out <- lapply(seq_len(nrow(pairs)), function(i) {
    d1 <- pairs$delta1_sd[i] * outcome_sd
    d0 <- pairs$delta0_sd[i] * outcome_sd
    q1_miss <- pmin(pmax(q1 + d1, ac$y_lower), ac$y_upper)
    q0_miss <- pmin(pmax(q0 + d0, ac$y_lower), ac$y_upper)
    shift1 <- sum(w_norm * A * (1 - ac$pi_1W) * (q1_miss - q1)) / den_att
    shift0 <- sum(w_norm * A * (1 - ac$pi_0W) * (q0_miss - q0)) / den_att
    net_shift <- shift1 - shift0
    data.frame(
      delta1_sd = pairs$delta1_sd[i],
      delta0_sd = pairs$delta0_sd[i],
      delta1_outcome_units = d1,
      delta0_outcome_units = d0,
      outcome_sd_used = outcome_sd,
      mu1_shift = shift1,
      mu0_shift = shift0,
      att_net_shift = net_shift,
      adjusted_att = ac$psi_att + net_shift,
      adjusted_ci_lower_conditional = ac$psi_att + net_shift -
        stats::qt(0.975, df = max(1, ac$inference_df)) * ac$att_se,
      adjusted_ci_upper_conditional = ac$psi_att + net_shift +
        stats::qt(0.975, df = max(1, ac$inference_df)) * ac$att_se,
      q1_support_clip_fraction = weighted_mean_safe(
        as.numeric(q1 + d1 < ac$y_lower | q1 + d1 > ac$y_upper),
        w_norm * A * (1 - ac$pi_1W)),
      q0_support_clip_fraction = weighted_mean_safe(
        as.numeric(q0 + d0 < ac$y_lower | q0 + d0 > ac$y_upper),
        w_norm * A * (1 - ac$pi_0W)),
      interpretation = paste0(
        "Fixed-nuisance pattern-mixture shift: missing potential outcomes under A=1/A=0 ",
        "are shifted from respondent conditional means by delta1/delta0, bounded to the outcome support."),
      stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

mnar_fixed_nuisance_components <- function(ac) {
  ac <- mnar_composite_components(ac)
  needed <- c("A", "weights", "delta_Y", "pi_AW", "pi_1W", "pi_0W",
              "Y_bounded_orig", "Qbar1W_orig", "Qbar0W_orig",
              "psi_att", "att_se", "y_lower", "y_upper", "inference_df")
  if (!all(needed %in% names(ac)))
    stop("MNAR fixed-nuisance components are missing required ATT fields: ",
         paste(setdiff(needed, names(ac)), collapse = ", "), call. = FALSE)
  A <- as.integer(ac$A)
  w <- as.numeric(ac$weights)
  # Matches build_att_mnar_pattern_mixture() exactly.
  w_norm <- w / mean(w)
  den_att <- sum(w_norm * A)
  if (!is.finite(den_att) || den_att <= 0)
    stop("MNAR fixed-nuisance components have no positive treated mass.", call. = FALSE)
  obs <- ac$delta_Y == 1L & is.finite(ac$Y_bounded_orig)
  if (!any(obs))
    stop("MNAR fixed-nuisance components have no observed outcomes.", call. = FALSE)
  ipcw_w <- composite_observed_weights(ac)[obs]
  outcome_sd <- sqrt(weighted_var_safe(ac$Y_bounded_orig[obs], ipcw_w))
  if (!is.finite(outcome_sd) || outcome_sd <= 0)
    stop("MNAR fixed-nuisance components could not estimate a positive outcome SD.",
         call. = FALSE)
  pi_1W <- as.numeric(ac$pi_1W); pi_0W <- as.numeric(ac$pi_0W)
  # Fraction of the ATT's treated mass whose potential outcome is unobserved
  # under each intervention arm.  These are the multipliers that convert a
  # per-person shift into a shift in the estimate.
  lev1 <- sum(w_norm * A * (1 - pi_1W)) / den_att
  lev0 <- sum(w_norm * A * (1 - pi_0W)) / den_att
  list(
    A = A, weights = w, w_norm = w_norm, den_att = den_att,
    q1 = as.numeric(ac$Qbar1W_orig), q0 = as.numeric(ac$Qbar0W_orig),
    pi_1W = pi_1W, pi_0W = pi_0W, pi_AW = as.numeric(ac$pi_AW),
    y_lower = as.numeric(ac$y_lower), y_upper = as.numeric(ac$y_upper),
    outcome_sd = outcome_sd, obs = obs,
    Y_obs = as.numeric(ac$Y_bounded_orig),
    psi_att = as.numeric(ac$psi_att), att_se = as.numeric(ac$att_se),
    tcrit = stats::qt(0.975, df = max(1, ac$inference_df)),
    leverage_treated_arm = lev1, leverage_control_arm = lev0)
}

# Net change in the ATT when the conditional means among NON-RESPONDERS are
# replaced by q1_miss (under A=1) and q0_miss (under A=0), bounded to the
# outcome support.  Identical arithmetic to build_att_mnar_pattern_mixture().
mnar_net_shift_from_means <- function(cmp, q1_miss, q0_miss) {
  q1_miss <- pmin(pmax(q1_miss, cmp$y_lower), cmp$y_upper)
  q0_miss <- pmin(pmax(q0_miss, cmp$y_lower), cmp$y_upper)
  shift1 <- sum(cmp$w_norm * cmp$A * (1 - cmp$pi_1W) * (q1_miss - cmp$q1)) / cmp$den_att
  shift0 <- sum(cmp$w_norm * cmp$A * (1 - cmp$pi_0W) * (q0_miss - cmp$q0)) / cmp$den_att
  c(shift1 = shift1, shift0 = shift0, net = shift1 - shift0)
}

# Convenience wrapper for additive shifts expressed in outcome units.
mnar_net_shift_from_deltas <- function(cmp, d1, d0) {
  mnar_net_shift_from_means(cmp, cmp$q1 + d1, cmp$q0 + d0)
}

# ---------------------------------------------------------------------------
# (1) Breakdown point / tipping point for the MNAR assumption.
# ---------------------------------------------------------------------------
# Reports the SMALLEST departure from MAR -- in outcome SD units and in outcome
# units -- at which the primary 95% interval first admits the null, for several
# pre-specified directions of departure.  This is the conventional way to report
# a delta-adjustment sensitivity analysis (NRC 2010; Masten & Poirier 2020) and
# replaces reading a threshold off the pattern-mixture grid by eye.
build_att_mnar_breakdown <- function(tmle_fit, cfg) {
  if (is.null(tmle_fit) || is.null(tmle_fit$att_components)) return(data.frame())
  ac <- tmle_fit$att_components
  cmp <- mnar_fixed_nuisance_components(ac)
  ci_lo0 <- cmp$psi_att - cmp$tcrit * cmp$att_se
  ci_hi0 <- cmp$psi_att + cmp$tcrit * cmp$att_se
  if (!is.finite(ci_lo0) || !is.finite(ci_hi0))
    stop("MNAR breakdown requires a finite primary confidence interval.", call. = FALSE)
  max_sd  <- as.numeric(cfg$diagnostics$mnar_breakdown_max_sd %||% 3)
  grid_n  <- as.integer(cfg$diagnostics$mnar_breakdown_grid_n %||% 601L)
  if (!is.finite(max_sd) || max_sd <= 0) stop("mnar_breakdown_max_sd must be positive.", call. = FALSE)
  if (!is.finite(grid_n) || grid_n < 11L) stop("mnar_breakdown_grid_n must be >= 11.", call. = FALSE)
  
  base_row <- function(nm, u1, u0, s, note) {
    net <- if (is.na(s)) NA_real_ else
      unname(mnar_net_shift_from_deltas(cmp, s * u1 * cmp$outcome_sd,
                                        s * u0 * cmp$outcome_sd)["net"])
    data.frame(
      direction = nm, delta1_multiplier = u1, delta0_multiplier = u0,
      breakdown_delta_sd_signed = s,
      breakdown_delta_sd_abs = if (is.na(s)) NA_real_ else abs(s),
      breakdown_delta_outcome_units = if (is.na(s)) NA_real_ else abs(s) * cmp$outcome_sd,
      net_shift_at_breakdown = net,
      adjusted_att_at_breakdown = if (is.na(net)) NA_real_ else cmp$psi_att + net,
      primary_att = cmp$psi_att, primary_ci_lower = ci_lo0, primary_ci_upper = ci_hi0,
      outcome_sd_used = cmp$outcome_sd,
      leverage_treated_arm = cmp$leverage_treated_arm,
      leverage_control_arm = cmp$leverage_control_arm,
      searched_max_sd = max_sd,
      fixed_nuisance = TRUE,
      primary_se_held_fixed = TRUE,
      configured_outcome_cap_held_fixed = TRUE,
      note = note, stringsAsFactors = FALSE)
  }
  
  # If the primary interval already admits the null there is no breakdown point.
  if (ci_lo0 <= 0 && ci_hi0 >= 0)
    return(base_row("not_applicable", NA_real_, NA_real_, NA_real_,
                    "Primary interval already includes the null; breakdown point undefined."))
  
  # margin(s) < 0  <=>  interval still excludes the null at signed shift s.
  margin_at <- if (ci_hi0 < 0) {
    function(s, u1, u0) cmp$psi_att +
      unname(mnar_net_shift_from_deltas(cmp, s * u1 * cmp$outcome_sd,
                                        s * u0 * cmp$outcome_sd)["net"]) +
      cmp$tcrit * cmp$att_se
  } else {
    function(s, u1, u0) -(cmp$psi_att +
                            unname(mnar_net_shift_from_deltas(cmp, s * u1 * cmp$outcome_sd,
                                                              s * u0 * cmp$outcome_sd)["net"]) -
                            cmp$tcrit * cmp$att_se)
  }
  
  scan_direction <- function(u1, u0) {
    grid <- seq(0, max_sd, length.out = grid_n)
    best <- NA_real_
    for (sgn in c(1, -1)) {
      vals <- vapply(grid, function(s) margin_at(sgn * s, u1, u0), numeric(1))
      hit <- which(is.finite(vals) & vals >= 0)
      if (!length(hit)) next
      k <- hit[1L]
      cand <- if (k == 1L) 0 else tryCatch(
        stats::uniroot(function(s) margin_at(sgn * s, u1, u0),
                       lower = grid[k - 1L], upper = grid[k])$root,
        error = function(e) grid[k])
      cand <- sgn * cand
      if (is.na(best) || abs(cand) < abs(best)) best <- cand
    }
    best
  }
  
  dirs <- list(
    list(nm = "treated_arm_only",       u1 = 1,    u0 = 0),
    list(nm = "control_arm_only",       u1 = 0,    u0 = 1),
    list(nm = "opposing_arms_separation", u1 = 0.5, u0 = -0.5),
    list(nm = "common_shift_both_arms", u1 = 1,    u0 = 1))
  rows <- lapply(dirs, function(d) {
    s <- scan_direction(d$u1, d$u0)
    note <- if (is.na(s))
      sprintf("No breakdown within +/- %.2f SD in this direction.", max_sd)
    else
      "Smallest departure from MAR at which the 95% interval first admits the null."
    base_row(d$nm, d$u1, d$u0, s, note)
  })
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------
# (2) Fixed-nuisance extreme-mean sensitivity for the SAME bounded ATT.
# ---------------------------------------------------------------------------
# Replaces the non-responder conditional means with the extremes of the
# configured bounded outcome support while holding the fitted nuisance functions,
# empirical cap, and primary standard error fixed. These are deliberately broad
# orientation bounds for this post-hoc sensitivity calculation; they are not
# assumption-free bounds for uncapped earnings and are not confidence intervals.
build_att_manski_bounds <- function(tmle_fit, cfg) {
  if (is.null(tmle_fit) || is.null(tmle_fit$att_components)) return(data.frame())
  cmp <- mnar_fixed_nuisance_components(tmle_fit$att_components)
  n <- length(cmp$q1)
  lo <- mnar_net_shift_from_means(cmp, rep(cmp$y_lower, n), rep(cmp$y_upper, n))
  hi <- mnar_net_shift_from_means(cmp, rep(cmp$y_upper, n), rep(cmp$y_lower, n))
  att_lo <- cmp$psi_att + unname(lo["net"])
  att_hi <- cmp$psi_att + unname(hi["net"])
  if (att_lo > att_hi)
    stop("Fixed-nuisance extreme-mean bounds are inverted; check outcome support.",
         call. = FALSE)
  data.frame(
    estimand = "ATT fixed-nuisance sensitivity for configured bounded outcome",
    fixed_nuisance = TRUE,
    configured_bounded_outcome = TRUE,
    y_lower = cmp$y_lower, y_upper = cmp$y_upper,
    outcome_sd_used = cmp$outcome_sd,
    leverage_treated_arm = cmp$leverage_treated_arm,
    leverage_control_arm = cmp$leverage_control_arm,
    primary_att = cmp$psi_att,
    att_extreme_mean_lower = att_lo,
    att_extreme_mean_upper = att_hi,
    bound_width = att_hi - att_lo,
    bounds_exclude_null = (att_lo > 0) || (att_hi < 0),
    conservative_orientation_band_lower = att_lo - cmp$tcrit * cmp$att_se,
    conservative_orientation_band_upper = att_hi + cmp$tcrit * cmp$att_se,
    interpretation = paste0(
      "Fixed-nuisance extreme-mean sensitivity for the configured bounded outcome: ",
      "non-responder conditional means are set to support extremes while fitted nuisances, ",
      "the empirical cap, and the primary SE are held fixed. The orientation band is not ",
      "a confidence interval and these are not assumption-free bounds for uncapped earnings."),
    stringsAsFactors = FALSE)
}


# ---------------------------------------------------------------------------
# (3) Calibrated MNAR sensitivity model.
# ---------------------------------------------------------------------------
# Follows McClean, Branson & Kennedy (2024) in expressing the sensitivity
# parameter as a RATIO of unmeasured to measured bias rather than in raw units,
# and in carrying uncertainty in the measured-bias estimate through to the
# reported parameter.  Adapted here from unmeasured confounding to MNAR:
#
#   U <= Gamma * M,  U = required per-person shift among non-responders,
#                    M = OBSERVED outcome gradient across response-propensity
#                        strata among responders.
#
# M is estimated as the survey-weighted difference in observed outcomes between
# the top and bottom response-propensity strata (cut points from
# mnar_calibration_probs), with a PSU-level cluster bootstrap for uncertainty.
# Gamma is then the breakdown shift divided by M.  Gamma > 1 means the MNAR
# departure required to overturn the result exceeds the missingness-related
# outcome gradient that is actually visible in the observed data.
#
# NOTE: Gamma is interpretable ONLY relative to this definition of M. Pre-declare
# mnar_calibration_probs; do not tune it after seeing Gamma.
weighted_hf8_quantiles <- function(x, w, probs) {
  keep <- is.finite(x) & is.finite(w) & w > 0
  if (!any(keep)) return(rep(NA_real_, length(probs)))
  dat <- data.frame(x = as.numeric(x[keep]), w = as.numeric(w[keep]))
  des <- survey::svydesign(ids = ~1, weights = ~w, data = dat)
  q <- survey::svyquantile(~x, design = des, quantiles = probs,
                           qrule = "hf8", ci = FALSE, se = FALSE, na.rm = TRUE)
  as.numeric(stats::coef(q))
}

build_att_mnar_calibrated <- function(tmle_fit, cfg) {
  if (is.null(tmle_fit) || is.null(tmle_fit$att_components)) return(data.frame())
  ac <- tmle_fit$att_components
  if (is.null(ac$cluster) || is.null(ac$strata))
    stop("Calibrated MNAR sensitivity requires cluster and REGION identifiers.",
         call. = FALSE)
  cmp <- mnar_fixed_nuisance_components(ac)
  bd <- build_att_mnar_breakdown(tmle_fit, cfg)
  if (!nrow(bd)) stop("Calibrated MNAR sensitivity could not obtain the breakdown diagnostic.", call. = FALSE)
  
  obs <- cmp$obs
  pv <- cmp$pi_AW[obs]; yv <- cmp$Y_obs[obs]; wv <- cmp$weights[obs]
  cl <- as.character(ac$cluster)[obs]
  st <- as.character(ac$strata)[obs]
  keep <- is.finite(pv) & is.finite(yv) & is.finite(wv) & wv > 0 &
    !is.na(cl) & nzchar(cl) & !is.na(st) & nzchar(st)
  pv <- pv[keep]; yv <- yv[keep]; wv <- wv[keep]; cl <- cl[keep]; st <- st[keep]
  if (length(pv) < 50L)
    stop("Calibrated MNAR sensitivity has too few observed rows.", call. = FALSE)
  probs <- as.numeric(cfg$diagnostics$mnar_calibration_probs)
  
  psu_map <- unique(data.frame(cluster = cl, stratum = st, stringsAsFactors = FALSE))
  if (anyDuplicated(psu_map$cluster))
    stop("A PSU maps to more than one REGION in the calibrated MNAR sample.",
         call. = FALSE)
  
  measured_gap <- function(p, y, w) {
    qs <- weighted_hf8_quantiles(p, w, probs)
    if (!all(is.finite(qs)) || qs[1L] >= qs[2L]) return(NA_real_)
    lo_i <- p <= qs[1L]; hi_i <- p >= qs[2L]
    if (!any(lo_i) || !any(hi_i)) return(NA_real_)
    weighted_mean_safe(y[hi_i], w[hi_i]) -
      weighted_mean_safe(y[lo_i], w[lo_i])
  }
  M_signed <- measured_gap(pv, yv, wv)
  if (!is.finite(M_signed) || abs(M_signed) <= 0)
    stop("Calibrated MNAR sensitivity could not estimate a non-zero measured gradient.",
         call. = FALSE)
  M_dollars <- abs(M_signed)
  M_sd <- M_dollars / cmp$outcome_sd
  
  B <- as.integer(cfg$diagnostics$mnar_calibration_boot_reps)
  seed <- as.integer(cfg$diagnostics$mnar_calibration_boot_seed)
  min_valid <- as.integer(cfg$diagnostics$mnar_calibration_min_valid_boot_reps)
  psus_by_stratum <- split(psu_map$cluster, psu_map$stratum)
  too_small <- names(psus_by_stratum)[vapply(psus_by_stratum, length, integer(1)) < 2L]
  if (length(too_small))
    stop("Calibrated MNAR bootstrap requires at least two PSUs in every REGION stratum; deficient strata: ",
         paste(too_small, collapse = ", "), call. = FALSE)
  boot_signed <- with_local_seed(seed, vapply(seq_len(B), function(b) {
    multiplicity <- setNames(integer(nrow(psu_map)), psu_map$cluster)
    for (ss in names(psus_by_stratum)) {
      ids <- psus_by_stratum[[ss]]
      picked <- sample(ids, length(ids), replace = TRUE)
      tab <- table(picked)
      multiplicity[names(tab)] <- as.integer(tab)
    }
    wb <- wv * unname(multiplicity[cl])
    measured_gap(pv, yv, wb)
  }, numeric(1)))
  valid_boot <- is.finite(boot_signed) & boot_signed != 0
  boot_abs <- abs(boot_signed[valid_boot])
  if (length(boot_abs) < min_valid)
    stop(sprintf(
      "Calibrated MNAR bootstrap produced only %d valid replicates; %d are required.",
      length(boot_abs), min_valid), call. = FALSE)
  M_lo <- unname(stats::quantile(boot_abs, 0.025, type = 8))
  M_hi <- unname(stats::quantile(boot_abs, 0.975, type = 8))
  sign_reversal_fraction <- mean(sign(boot_signed[valid_boot]) != sign(M_signed))
  
  out <- lapply(seq_len(nrow(bd)), function(i) {
    s_abs <- bd$breakdown_delta_sd_abs[i]
    gam <- if (is.na(s_abs)) NA_real_ else s_abs / M_sd
    gam_lo <- if (is.na(s_abs)) NA_real_ else s_abs / (M_hi / cmp$outcome_sd)
    gam_hi <- if (is.na(s_abs)) NA_real_ else s_abs / (M_lo / cmp$outcome_sd)
    data.frame(
      direction = bd$direction[i],
      breakdown_delta_sd_abs = s_abs,
      breakdown_delta_outcome_units = bd$breakdown_delta_outcome_units[i],
      measured_gradient_outcome_units = M_dollars,
      measured_gradient_sd = M_sd,
      measured_gradient_signed = M_signed,
      measured_gradient_boot_lower = M_lo,
      measured_gradient_boot_upper = M_hi,
      measured_gradient_boot_reps_requested = B,
      measured_gradient_boot_reps_used = length(boot_abs),
      measured_gradient_boot_sign_reversal_fraction = sign_reversal_fraction,
      bootstrap_design = paste0(
        "Approximate REGION-stratified PSU cluster bootstrap; PSUs resampled ",
        "with replacement within REGION and multiplicities carried into survey weights"),
      propensity_cutpoint_rule = "survey-weighted Hyndman-Fan type 8",
      calibrated_gamma = gam,
      calibrated_gamma_lower = gam_lo,
      calibrated_gamma_upper = gam_hi,
      gamma_interval_conditions = paste0(
        "Propagates uncertainty in the measured gradient only; breakdown shift, ",
        "fitted nuisances, configured outcome cap, and primary SE are held fixed."),
      response_propensity_prob_low = probs[1L],
      response_propensity_prob_high = probs[2L],
      outcome_sd_used = cmp$outcome_sd,
      interpretation = paste0(
        "Descriptive calibrated MNAR sensitivity adapted from a confounding framework. ",
        "Gamma is interpretable only relative to the prespecified weighted propensity strata."),
      stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}


# ---------------------------------------------------------------------------
# Prognostic-score balance (Stuart, Lee & Leacy 2013).
# The ASMD in the prognostic score correlates more strongly with actual bias
# than covariate-by-covariate SMDs, because it weights each covariate by its
# relevance to the OUTCOME rather than treating all covariates equally.
# Qbar0W_initial_orig is the initial, held-out control-outcome surface BEFORE
# full-sample ATT targeting. No validation outcomes enter its own prediction.
# Interpretation caveat: a prognostic score built from a weak outcome model is
# itself weakly informative; report Q's held-out R-squared alongside it.
# ---------------------------------------------------------------------------
build_prognostic_score_balance <- function(tmle_fit, cfg) {
  ac <- tmle_fit$att_components
  if (is.null(ac) || is.null(ac$Qbar0W_initial_orig)) return(data.frame())
  A <- as.integer(ac$A); w <- as.numeric(ac$weights)
  g <- as.numeric(ac$gn); ps <- as.numeric(ac$Qbar0W_initial_orig)
  ref_ps <- NULL
  ref_path <- cfg$diagnostics$prognostic_reference_score_path %||% NULL
  if (!is.null(ref_path)) {
    if (length(ref_path)!=1L || !is.character(ref_path) || !nzchar(ref_path) || !file.exists(ref_path))
      stop("Requested prognostic reference file does not exist.",call.=FALSE)
    rt <- utils::read.csv(ref_path,stringsAsFactors=FALSE,colClasses="character",comment.char="#")
    need <- c("respondent_id","prognostic_score","outcome_family","outcome_wave","outcome_scale")
    assert_required_columns(rt,need,"fixed prognostic reference")
    ids <- as.character(rt$respondent_id)
    if (anyNA(ids)||any(!nzchar(ids))||anyDuplicated(ids)) stop("Reference IDs must be complete and unique.",call.=FALSE)
    ix <- match(as.character(tmle_fit$respondent_ids),ids)
    if (anyNA(ix)) stop("Reference score does not cover the analytic cohort.",call.=FALSE)
    ref_ps <- suppressWarnings(as.numeric(rt$prognostic_score[ix]))
    if (any(!is.finite(ref_ps))) stop("Reference contains invalid scores.",call.=FALSE)
    if (any(rt$outcome_family[ix]!=cfg$outcome$family) ||
        any(rt$outcome_wave[ix]!=as.character(cfg$outcome$current_wave %||% cfg$outcome$waves)) ||
        any(rt$outcome_scale[ix]!=configured_outcome_scale(cfg,tmle_fit$outcome_type)))
      stop("Reference score outcome or scale does not match this specification.",call.=FALSE)
  }
  one_score <- function(score, source_label) {
    ok <- is.finite(score) & is.finite(w) & w > 0 & is.finite(g)
    if (sum(ok & A == 1L) < 2L || sum(ok & A == 0L) < 2L) return(NULL)
    odds <- g / pmax(1 - g, 1e-6)
    wt_t <- w[ok & A == 1L]
    wt_c <- (w * odds)[ok & A == 0L]
    ps_t <- score[ok & A == 1L]; ps_c <- score[ok & A == 0L]
    wm <- function(x, u) sum(u * x) / sum(u)
    wv <- function(x, u) { m <- wm(x, u); sum(u * (x - m)^2) / sum(u) }
    m_t <- wm(ps_t, wt_t); m_c_pre <- wm(ps_c, w[ok & A == 0L])
    m_c_post <- wm(ps_c, wt_c)
    pooled_sd <- sqrt((wv(ps_t, wt_t) + wv(ps_c, w[ok & A == 0L])) / 2)
    if (!is.finite(pooled_sd) || pooled_sd <= 0) return(NULL)
    data.frame(
      metric = c("prognostic_smd_pre", "prognostic_smd_post",
                 "prognostic_mean_treated", "prognostic_mean_control_pre",
                 "prognostic_mean_control_post", "prognostic_pooled_sd",
                 "prognostic_gap_outcome_units", "n_treated", "n_control"),
      value = c((m_t - m_c_pre) / pooled_sd, (m_t - m_c_post) / pooled_sd,
                m_t, m_c_pre, m_c_post, pooled_sd, m_t - m_c_post,
                sum(ok & A == 1L), sum(ok & A == 0L)),
      score_source = source_label,
      stringsAsFactors = FALSE)
  }
  rows <- list(one_score(ps, "this_run_refitted"))
  if (!is.null(ref_ps)) rows[[length(rows) + 1L]] <- one_score(ref_ps, "fixed_reference")
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) return(data.frame())
  do.call(rbind, rows)
}

build_prognostic_score_export <- function(tmle_fit, cfg) {
  ac <- tmle_fit$att_components
  if (is.null(ac) || is.null(ac$Qbar0W_initial_orig) ||
      is.null(tmle_fit$respondent_ids)) return(data.frame())
  ps <- as.numeric(ac$Qbar0W_initial_orig)
  ids <- as.character(tmle_fit$respondent_ids)
  if (length(ps) != length(ids)) return(data.frame())
  data.frame(
    respondent_id = ids,
    prognostic_score = ps,
    outcome_family=cfg$outcome$family,
    outcome_wave=as.character(cfg$outcome$current_wave %||% cfg$outcome$waves),
    outcome_scale=configured_outcome_scale(cfg,tmle_fit$outcome_type),
    score_definition = "held_out_initial_Qbar0W_original_scale",
    pipeline_version = cfg$global$version %||% NA_character_,
    run_id = cfg$global$run_id %||% NA_character_,
    restricted_use_notice = "Respondent-linked derived values; keep inside the restricted-use environment.",
    stringsAsFactors = FALSE)
}

# Fixed additive-bias sensitivity. An externally posited bias b means
# E[estimator] = ATT_true + b, so corrected ATT = estimate - b. Conditional
# intervals shift by the SAME fixed b. These do not quantify an omitted
# variable's strength, account for uncertainty in b, or establish robustness.
# Legacy function/toggle names remain callable; invalid OLS RVs are removed.
build_ovb_robustness_values <- function(tmle_fit, cfg, alpha = 0.05) {
  ac <- tmle_fit$att_components
  if (is.null(ac)) return(data.frame())
  est <- ac$psi_att; se <- ac$att_se; dfree <- ac$inference_df
  if (length(est) != 1L || length(se) != 1L || length(dfree) != 1L ||
      any(!is.finite(c(est, se, dfree))) || se < 0 || dfree <= 0)
    stop("Fixed-bias sensitivity requires a finite ATT, SE and design df.", call. = FALSE)
  crit <- stats::qt(1 - alpha / 2, dfree)
  obs <- ac$delta_Y == 1L & is.finite(ac$Y_bounded_orig)
  sd_y <- sqrt(weighted_var_safe(ac$Y_bounded_orig[obs],
                                 composite_observed_weights(ac)[obs]))
  grid <- cfg$diagnostics$additive_bias_grid
  if (is.null(grid)) {
    if (!is.finite(sd_y) || sd_y <= 0) return(data.frame())
    grid <- sd_y * c(-0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2)
  }
  if (!is.numeric(grid) || !length(grid) || any(!is.finite(grid)))
    stop("additive_bias_grid must contain finite biases in outcome units.", call. = FALSE)
  b_ci <- if (abs(est) <= crit * se) 0 else sign(est) * (abs(est) - crit * se)
  grid <- sort(unique(c(grid, 0, est, b_ci)))
  data.frame(assumed_estimator_bias = grid,
             assumed_bias_over_outcome_sd = grid / sd_y,
             adjusted_att = est - grid,
             conditional_ci_lower = est - grid - crit * se,
             conditional_ci_upper = est - grid + crit * se,
             bias_to_null_point = est, bias_to_ci_touch_null = b_ci,
             primary_att = est, primary_se = se, inference_df = dfree,
             outcome_sd_used = sd_y, bias_treated_as_fixed = TRUE,
             interpretation = "Descriptive fixed-bias scenarios; not partial-R2 or measured-confounder calibration.",
             stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------
# Outcome-source audit for the sequential composite. Known zeros do not
# receive response inverse weights; pi describes eligible-person response.
# ---------------------------------------------------------------------------
build_structural_zero_pi_audit <- function(tmle_fit,cfg) {
  ac <- tmle_fit$att_components
  if (is.null(ac)||is.null(tmle_fit$eligibility)) return(data.frame())
  S <- tmle_fit$eligibility; src <- tmle_fit$structural_zero_source
  if (length(src)!=length(S)) stop("Outcome-source audit is not aligned.",call.=FALSE)
  groups <- split(seq_along(S),interaction(src,ac$A,drop=TRUE))
  do.call(rbind,lapply(groups,function(ii) data.frame(
    outcome_source=src[ii[1L]],A=ac$A[ii[1L]],n=length(ii),
    survey_weight_sum=sum(ac$weights[ii]),structural_zero=tmle_fit$structural_zero[ii[1L]],
    known_contribution=S[ii[1L]]==0L,
    interview_response_weight_used=S[ii[1L]]==1L,
    observation_model="pi_is_response_given_A_W_and_eligibility_1",
    stringsAsFactors=FALSE)))
}

# Optional conditional simulation diagnostic. It holds screening/recipes, Q,
# eligibility and response surfaces fixed, but reproduces outer cross-fitting,
# the full configured g library, g calibration, and survey-domain inference.
# It is not a certificate of actual-data coverage or of the estimated-cap law.
run_bootstrap_positivity_diagnostic <- function(tmle_fit,cfg) {
  if (!isTRUE(cfg$diagnostics$enable_bootstrap_positivity_diagnostic)) return(NULL)
  ac <- tmle_fit$att_components; designs <- tmle_fit$diagnostic_W_by_fold
  if (is.null(ac)||!length(designs)||any(vapply(designs,is.null,logical(1))))
    stop("Bootstrap requires all saved outer-fold predictor designs.",call.=FALSE)
  if (!identical(tmle_fit$observation_model,"sequential_composite"))
    stop("Bootstrap requires a sequential-composite completed fit.",call.=FALSE)
  suppressPackageStartupMessages(library(SuperLearner))
  register_custom_learners(cfg)
  lib <- cfg$diagnostics$bootstrap_positivity_g_library %||% build_sl_library(cfg,"g")
  if (!setequal(lib,build_sl_library(cfg,"g")))
    stop("Bootstrap g library must match the primary g library.",call.=FALSE)
  M <- as.integer(cfg$diagnostics$bootstrap_positivity_replicates %||% 200L)
  budget <- as.numeric(cfg$diagnostics$bootstrap_positivity_max_seconds %||% 5400)
  phi <- as.numeric(cfg$diagnostics$bootstrap_positivity_beta_precision %||% 12)
  if (!is.finite(M)||M<1L||!is.finite(budget)||budget<=0||!is.finite(phi)||phi<=0)
    stop("Invalid bootstrap count, budget or beta precision.",call.=FALSE)
  n <- length(ac$A); w <- ac$weights
  q1 <- tmle_fit$Qeligible1W; q0 <- tmle_fit$Qeligible0W
  s1 <- tmle_fit$S1W; s0 <- tmle_fit$S0W
  r1 <- ac$pi_1W; r0 <- ac$pi_0W; gdgp <- as.numeric(tmle_fit$gn_raw)
  if (any(!is.finite(c(q1,q0,s1,s0,r1,r0,gdgp)))||any(gdgp<0|gdgp>1))
    stop("Invalid fitted bootstrap-generating probabilities.",call.=FALSE)
  lo <- tmle_fit$y_lower; rg <- tmle_fit$y_range
  k1 <- tmle_fit$known1W %||% rep(0,n); k0 <- tmle_fit$known0W %||% rep(0,n)
  assigned_c <- tmle_fit$assigned_value %||% 0
  m1 <- s1*(q1*rg+lo)+(1-s1)*k1; m0 <- s0*(q0*rg+lo)+(1-s0)*k0
  truth <- sum(w*gdgp*(m1-m0))/sum(w*gdgp)
  if (!is.finite(truth)) stop("Bootstrap population has no treated mass.",call.=FALSE)
  floors <- cfg$diagnostics$bootstrap_positivity_g_floors %||% c(.005,.025,.05)
  if (isTRUE(cfg$diagnostics$bootstrap_positivity_include_sample_size_bound)) {
    no <- sum(ac$delta_Y==1L)
    floors <- c(floors,(cfg$diagnostics$att_g_clip_sample_size_constant %||% 5)/(sqrt(no)*log(no)))
  }
  floors <- sort(unique(c(floors,cfg$final_tmle$g_lower)))
  if (any(!is.finite(floors)|floors<=0|floors>=cfg$final_tmle$g_upper))
    stop("Invalid bootstrap propensity floors.",call.=FALSE)
  frame <- tmle_fit$survey_design_frame
  iv <- cfg$analysis$id_var; cv <- cfg$analysis$cluster_var
  sv <- cfg$analysis$strata_var; wv <- cfg$analysis$weight_var
  assert_required_columns(frame,c(iv,cv,sv,wv,".analysis_domain"),"bootstrap full design")
  psus <- unique(frame[c(cv,sv)])
  if (anyDuplicated(psus[[cv]])) stop("A bootstrap PSU maps to multiple strata.",call.=FALSE)
  ids <- as.character(tmle_fit$respondent_ids)
  t0 <- proc.time()[3]; rows <- list(); errors <- list(); planned <- M
  progress <- build_unique_path(cfg,"bootstrap_progress.rds")
  first_seconds <- NA_real_; stopped <- FALSE
  seed <- seed_for(cfg,77000L)
  for (b in seq_len(M)) {
    elapsed <- proc.time()[3]-t0
    if (b>planned || elapsed>=budget ||
        (b>1L && is.finite(first_seconds) && elapsed+first_seconds>budget)) {
      stopped <- TRUE; break
    }
    rb0 <- proc.time()[3]
    ans <- tryCatch(with_local_seed(seed+b,{
      # Sample whole PSUs WITHIN each design stratum, retaining outside-domain
      # design rows and giving duplicate PSU draws distinct replicate IDs.
      parts <- list(); source_ids <- character(); k <- 0L
      for (h in unique(as.character(psus[[sv]]))) {
        uu <- as.character(psus[[cv]][as.character(psus[[sv]])==h])
        picks <- sample(uu,length(uu),replace=TRUE)
        for (p in picks) {
          k <- k+1L; z <- frame[as.character(frame[[cv]])==p,,drop=FALSE]
          source_ids <- c(source_ids,as.character(z[[iv]]))
          z[[iv]] <- paste0(as.character(z[[iv]]),"#",k)
          z[[cv]] <- paste0(p,"#",k);parts[[k]] <- z
        }
      }
      fb <- do.call(rbind,parts); rownames(fb) <- NULL
      source_ix <- match(source_ids,ids); dom <- which(fb$.analysis_domain)
      ix <- source_ix[dom]
      if (anyNA(ix)) stop("Bootstrap domain IDs do not map to the completed fit.")
      wb <- as.numeric(fb[[wv]][dom]); cb <- as.character(fb[[cv]][dom])
      hb <- as.character(fb[[sv]][dom]); ib <- as.character(fb[[iv]][dom])
      Ab <- stats::rbinom(length(ix),1L,gdgp[ix])
      Sb <- stats::rbinom(length(ix),1L,ifelse(Ab==1L,s1[ix],s0[ix]))
      Rb <- stats::rbinom(length(ix),1L,ifelse(Ab==1L,r1[ix],r0[ix]))
      qa <- ifelse(Ab==1L,q1[ix],q0[ix])
      # Exact conditional mean; no residual addition or post-generation clip.
      hs <- if (identical(tmle_fit$outcome_type,"binary"))
        stats::rbinom(length(ix),1L,qa) else {
          z <- qa; mid <- qa>0 & qa<1
          z[mid] <- stats::rbeta(sum(mid),qa[mid]*phi,(1-qa[mid])*phi); z
        }
      known_y <- if (assigned_c>0) assigned_c*stats::rbinom(length(ix),1L,
                    pmin(1,pmax(0,ifelse(Ab==1L,k1[ix],k0[ix])/assigned_c))) else rep(0,length(ix))
      yy <- ifelse(Sb==0L,known_y,lo+rg*hs)
      db <- as.integer(Sb==0L|Rb==1L); yy[db==0L] <- NA_real_
      folds <- tmle_fit$outer_fold[ix]; gr <- rep(NA_real_,length(ix))
      for (v in sort(unique(folds))) {
        tr <- which(folds!=v); te <- which(folds==v)
        if (length(unique(Ab[tr]))<2L) stop("Bootstrap training fold lacks treatment support.")
        Wb <- designs[[v]]$W[ix,,drop=FALSE]
        .SL_RUNTIME_ENV$h1fs_processed_columns <- designs[[v]]$protected_columns
        .SL_RUNTIME_ENV$forced_processed_columns <- designs[[v]]$forced_columns   
        .SL_RUNTIME_ENV$forced_raw_vars <- get_mandatory_W(cfg)
        vr <- build_cluster_valid_rows(cb[tr],Ab[tr],cfg$final_tmle$internal_superlearner_folds,
                                       seed+b+v*100L,weights=wb[tr],delta=rep(1L,length(tr)),
                                       balance_on_weights=isTRUE(cfg$final_tmle$internal_fold_balance_on_weights),
                                       fold_control=fold_control_from_cfg(cfg,"internal"))
        gf <- with_sl_glmnet_context("g",seed+b+v*1000L,
                                     cfg$learners$glmnet$internal_folds,
                                     SuperLearner::SuperLearner(Y=Ab[tr],X=Wb[tr,,drop=FALSE],newX=Wb[te,,drop=FALSE],
                                                                family=stats::binomial(),SL.library=lib,method=binary_sl_method(cfg),obsWeights=wb[tr],id=cb[tr],
                                                                cvControl=list(V=length(vr),validRows=vr,stratifyCV=FALSE,shuffle=FALSE),
                                                                control=list(saveFitLibrary=TRUE,saveCVFitLibrary=FALSE),verbose=FALSE))
        assert_superlearner_fit(gf,lib,"bootstrap_g",v,length(te))
        pred <- as.numeric(gf$SL.predict)
        if (isTRUE(cfg$analysis$calibrate_g)) pred <- calibrate_outer_predictions(
          gf,Ab[tr],wb[tr],pred,cfg$analysis$g_calibration_method,v,"g",
          bounds=c(cfg$final_tmle$g_lower,cfg$final_tmle$g_upper),
          candidates=cfg$analysis$g_calibration_candidates %||% c("identity","platt"))$prediction
        gr[te] <- pred
      }
      if (any(!is.finite(gr))) stop("Bootstrap outer-held-out g predictions are incomplete.")
      res <- list()
      for (qs in c("Q_correct","Q_misspecified")) for (f in floors) {
        tq1 <- if (qs=="Q_correct") q1[ix] else rep(.5,length(ix))
        tq0 <- if (qs=="Q_correct") q0[ix] else rep(.5,length(ix))
        gg <- pmin(pmax(gr,f),cfg$final_tmle$g_upper)
        z <- target_composite_means(Ab,Sb,db,yy,wb,gg,r1[ix],r0[ix],
                                    tq1,tq0,s1[ix],s0[ix],lo,rg,cfg,"att",known1=k1[ix],known0=k0[ix])
        inf <- cluster_inference_from_eif(z$D,wb,cb,z$estimate,strata=hb,
                                          design_frame=fb,domain_ids=ib,id_var=iv,cluster_var=cv,strata_var=sv,weight_var=wv)
        res[[length(res)+1L]] <- data.frame(replicate=b,q_specification=qs,g_floor=f,
                                            g_upper=cfg$final_tmle$g_upper,estimate=z$estimate,se=inf$se,
                                            ci_lower=inf$ci[1L],ci_upper=inf$ci[2L],
                                            covers_truth=truth>=inf$ci[1L] & truth<=inf$ci[2L],
                                            frac_g_clipped=mean(abs(gg-gr)>1e-12),stringsAsFactors=FALSE)
      }
      do.call(rbind,res)
    }),error=function(e)e)
    seconds <- proc.time()[3]-rb0
    if (b==1L) {
      first_seconds <- seconds
      planned <- min(M,max(1L,as.integer(floor(budget/max(seconds,.01)))))
      msg(sprintf("  [bootstrap] First replicate %.1fs; planned maximum %d; soft budget %.0fs.",
                  seconds,planned,budget),cfg=cfg)
    }
    if (inherits(ans,"error")) errors[[length(errors)+1L]] <- data.frame(
      replicate=b,error=conditionMessage(ans),elapsed_seconds=seconds,stringsAsFactors=FALSE)
    else rows[[length(rows)+1L]] <- ans
    atomic_save_rds(list(replicates=if(length(rows)) do.call(rbind,rows) else NULL,
                         errors=if(length(errors)) do.call(rbind,errors) else NULL,true_att=truth,
                         replicates_planned=planned,first_replicate_seconds=first_seconds),progress,overwrite=TRUE)
  }
  if (!length(rows)) stop("Bootstrap produced no usable replicates; failure details saved in ",progress,call.=FALSE)
  detail <- do.call(rbind,rows);done <- length(rows)
  summary <- do.call(rbind,lapply(split(detail,list(detail$q_specification,detail$g_floor),drop=TRUE),function(z) {
    bias <- mean(z$estimate)-truth; variance <- stats::var(z$estimate); coverage <- mean(z$covers_truth)
    data.frame(q_specification=z$q_specification[1L],g_floor=z$g_floor[1L],true_att=truth,
               n_replicates=nrow(z),mean_estimate=mean(z$estimate),bias=bias,variance=variance,
               mse=bias^2+variance,empirical_sd=sqrt(variance),mean_estimated_se=mean(z$se),
               ci_coverage=coverage,coverage_monte_carlo_se=sqrt(coverage*(1-coverage)/nrow(z)),
               mean_frac_g_clipped=mean(z$frac_g_clipped),stringsAsFactors=FALSE)
  }))
  summary$replicates_requested <- M;summary$replicates_planned_after_timing <- planned
  summary$replicates_completed <- done;summary$replicates_failed <- length(errors)
  summary$elapsed_seconds <- proc.time()[3]-t0;summary$first_replicate_seconds <- first_seconds
  summary$stopped_on_time_budget <- stopped;summary$budget_type <- "soft_between_replicates"
  summary$low_replicate_warning <- done<50L
  summary$design_scope <- "REGION_stratified_PSU_resampling_full_WaveI_domain_variance"
  summary$estimator_scope <- "outer_crossfit_g_and_calibration;original_fold_screening_recipes_fixed"
  summary$nuisances_held_fixed <- "response_dependent_Q_known_status_contribution_response_and_realized_outcome_cap"
  summary$interpretation <- "conditional_fitted_DGP_diagnostic_not_actual_data_coverage_validation"
  summary$outcome_generator <- if (identical(tmle_fit$outcome_type,"binary")) "Bernoulli" else paste0("bounded_beta_precision_",phi)
  if (done<50L) warning("Fewer than 50 usable bootstrap replicates; coverage is highly imprecise.",call.=FALSE)
  list(summary=summary,replicates=detail,errors=if(length(errors)) do.call(rbind,errors) else data.frame())
}

run_saved_positivity_diagnostic <- function(checkpoint_path,max_seconds=5400,replicates=200L) {
  z <- restore_completed_fit(checkpoint_path)
  cfg <- z$cfg
  cfg$diagnostics$enable_bootstrap_positivity_diagnostic <- TRUE
  cfg$diagnostics$bootstrap_positivity_max_seconds <- max_seconds
  cfg$diagnostics$bootstrap_positivity_replicates <- as.integer(replicates)
  load_required_packages(cfg)
  ans <- run_bootstrap_positivity_diagnostic(z$tmle_fit,cfg)
  out <- file.path(cfg$global$output_dir,cfg$diagnostics$diagnostics_dir)
  ensure_output_dir(out)
  write_diag_csv(ans$summary,cfg,out,cfg$diagnostics$bootstrap_positivity_csv)
  write_diag_csv(ans$replicates,cfg,out,cfg$diagnostics$bootstrap_positivity_replicate_csv)
  if (nrow(ans$errors)) write_diag_csv(ans$errors,cfg,out,"bootstrap_errors.csv")
  invisible(ans)
}


build_att_g_pi_clip_sensitivity <- function(tmle_fit, cfg) {
  cfg <- adopt_fit_g_bound(cfg,tmle_fit)
  if (is.null(tmle_fit) || is.null(tmle_fit$att_components)) return(data.frame())
  rows <- list()
  if (isTRUE(cfg$diagnostics$att_g_pi_clip_include_configured %||% TRUE)) {
    rows[[length(rows) + 1L]] <- estimate_joint_att_under_clips(
      tmle_fit, cfg,
      cfg$final_tmle$g_lower, cfg$final_tmle$g_upper,
      cfg$final_tmle$pi_lower, cfg$final_tmle$pi_upper,
      "configured_primary_bounds")
  }
  if (isTRUE(cfg$analysis$calibrate_g)) {
    uncalibrated_g <- tmle_fit$att_components$gn_uncalibrated
    if (length(uncalibrated_g) != length(tmle_fit$gn_raw) ||
        any(!is.finite(uncalibrated_g)) ||
        any(uncalibrated_g < 0 | uncalibrated_g > 1))
      stop("Calibration comparison requires aligned uncalibrated g predictions.",
           call. = FALSE)
    uncalibrated_fit <- tmle_fit
    uncalibrated_fit$gn_raw <- uncalibrated_g
    rows[[length(rows) + 1L]] <- estimate_joint_att_under_clips(
      uncalibrated_fit, cfg,
      cfg$final_tmle$g_lower, cfg$final_tmle$g_upper,
      cfg$final_tmle$pi_lower, cfg$final_tmle$pi_upper,
      "uncalibrated_g_primary_bounds")
    # Same Q, pi, rows, folds and bounds; targeting and EIF are recomputed.
    # difference_from_primary_tmle is descriptive, not a test of the difference.
  }
  floors <- sort(unique(as.numeric(cfg$diagnostics$att_g_pi_clip_sensitivity_floors %||%
                                     c(0.01, 0.025, 0.05))))
  for (f in floors) {
    rows[[length(rows) + 1L]] <- estimate_joint_att_under_clips(
      tmle_fit, cfg, f, 1 - f, f, 1 - f,
      sprintf("symmetric_floor_%.3f", f))
  }
  
  pi_lo_fixed <- cfg$final_tmle$pi_lower
  pi_hi_fixed <- cfg$final_tmle$pi_upper
  g_only <- as.numeric(cfg$diagnostics$att_g_only_clip_floors %||% numeric(0))
  g_only <- g_only[is.finite(g_only) & g_only > 0 & g_only < 0.5]
  ss_bound <- NA_real_
  n_for_bound <- NA_integer_
  if (isTRUE(cfg$diagnostics$att_g_clip_include_sample_size_bound %||% TRUE)) {
    # Gruber, Phillips, Lee & van der Laan (Am J Epidemiol 2022;191:1640-1651):
    # lower bound c / (sqrt(n) * log(n)) with c = 5. With missing outcomes the
    # paper directs that n be the number of OBSERVED outcomes.
    n_obs_outcomes <- sum(as.integer(tmle_fit$att_components$delta_Y) == 1L)
    cc <- as.numeric(cfg$diagnostics$att_g_clip_sample_size_constant %||% 5)
    if (is.finite(n_obs_outcomes) && n_obs_outcomes > 2L && is.finite(cc) && cc > 0) {
      n_for_bound <- as.integer(n_obs_outcomes)
      ss_bound <- cc / (sqrt(n_obs_outcomes) * log(n_obs_outcomes))
      if (is.finite(ss_bound) && ss_bound > 0 && ss_bound < 0.5)
        g_only <- c(g_only, ss_bound)
    }
  }
  g_only <- sort(unique(g_only))
  for (f in g_only) {
    lbl <- if (is.finite(ss_bound) && isTRUE(all.equal(f, ss_bound)))
      sprintf("g_only_sample_size_bound_%.5f", f) else sprintf("g_only_floor_%.5f", f)
    rows[[length(rows) + 1L]] <- estimate_joint_att_under_clips(
      tmle_fit, cfg, f, cfg$final_tmle$g_upper, pi_lo_fixed, pi_hi_fixed, lbl)
  }
  
  g_caps <- as.numeric(cfg$diagnostics$att_g_upper_clip_caps %||% numeric(0))
  g_caps <- sort(unique(g_caps[is.finite(g_caps) & g_caps > 0.5 & g_caps < 1]))
  for (u in g_caps) {
    rows[[length(rows) + 1L]] <- estimate_joint_att_under_clips(
      tmle_fit, cfg, cfg$final_tmle$g_lower, u, pi_lo_fixed, pi_hi_fixed,
      sprintf("g_only_cap_%.3f", u))
  }

  alt_ok <- FALSE
  {
    a1 <- tmle_fit$pi_1W_alt_raw; a0 <- tmle_fit$pi_0W_alt_raw
    aA <- tmle_fit$pi_AW_alt_raw
    nref <- length(tmle_fit$pi_AW_raw)
    alt_ok <- !is.null(a1) && !is.null(a0) && !is.null(aA) &&
      length(a1) == nref && length(a0) == nref && length(aA) == nref &&
      all(is.finite(a1)) && all(is.finite(a0)) && all(is.finite(aA)) &&
      all(a1 > 0 & a1 <= 1) && all(a0 > 0 & a0 <= 1) && all(aA > 0 & aA <= 1)
    if (alt_ok) {
      alt_fit <- tmle_fit
      alt_fit$pi_1W_raw <- a1; alt_fit$pi_0W_raw <- a0; alt_fit$pi_AW_raw <- aA
      rows[[length(rows) + 1L]] <- estimate_joint_att_under_clips(
        alt_fit, cfg, cfg$final_tmle$g_lower, cfg$final_tmle$g_upper,
        pi_lo_fixed, pi_hi_fixed, "alt_pi_A_unpenalized_primary_bounds")
    } else {
      st <- tmle_fit$pi_alt_status
      message("NOTE: alternate-pi ATT sensitivity unavailable (status: ",
              if (is.null(st)) "absent" else paste(unique(st), collapse = "/"), ").")
    }
  }
  
  # Structural zeros are handled in the primary sequential estimator.
  # No factual-row pi=1 override is a valid substitute for that model.
  
  out <- do.call(rbind, rows)
  out$g_clip_sample_size_bound <- ss_bound
  out$g_clip_sample_size_bound_n_observed_outcomes <- n_for_bound
  # This sweep re-targets the joint ATT TMLE, so reconcile to the stored TMLE
  # component even if a separate sensitivity run chooses the one-step ATT as
  # its displayed headline.
  reference_att <- tmle_fit$att_components$att_tmle_estimate %||%
    tmle_fit$att_components$psi_att
  if (is.null(reference_att) || length(reference_att) != 1L || !is.finite(reference_att))
    stop("Clip sensitivity could not find a finite stored ATT TMLE reference.", call. = FALSE)
  out$difference_from_primary_tmle <- out$att_estimate - reference_att
  hit <- which(out$scenario == "configured_primary_bounds")
  if (length(hit) == 1L &&
      (!is.finite(out$difference_from_primary_tmle[hit]) ||
       abs(out$difference_from_primary_tmle[hit]) > 1e-6)) {
    stop(sprintf("Configured clip-sweep row failed to reproduce the primary ATT TMLE (difference %.6g).",
                 out$difference_from_primary_tmle[hit]), call. = FALSE)
  }
  out
}

run_expanded_wave2_completion_diagnostic <- function(cfg, main_df, tmle_fit, w1_all) {
  status <- attr(main_df, "wave2_completion_status", exact = TRUE)
  if (is.null(status) || !is.data.frame(status) || is.null(w1_all) || !is.data.frame(w1_all)) return(NULL)
  # the Wave I weight, as in build_wave2_completion_diagnostic().
  cfg$analysis$weight_var <- cfg$analysis$attrition_weight_var %||% "GSWGT1"
  idv <- cfg$analysis$id_var; clv <- cfg$analysis$cluster_var; wv <- cfg$analysis$weight_var
  assert_required_columns(status, c(idv, "wave2_cesd_complete"), "Wave-II completion status")
  assert_required_columns(w1_all, c(idv, clv, wv), "Wave-I completion diagnostic source")
  m <- match(as.character(w1_all[[idv]]), as.character(status[[idv]])); keep <- !is.na(m)
  d <- w1_all[keep, , drop = FALSE]; complete <- as.integer(status$wave2_cesd_complete[m[keep]])
  if (anyNA(complete) || any(!complete %in% c(0L,1L))) stop("Invalid Wave-II completion indicator.", call.=FALSE)
  d$MHSum_W1 <- score_wave1_cesd(d)
  cfg$preprocessing$global_missing_dictionary[["MHSum_W1"]] <-
    make_native_only_missing_rule(d$MHSum_W1,"MHSum_W1")
  if (isTRUE(cfg$analysis$restrict_wave1_depressed)) {
    keep <- is.finite(d$MHSum_W1) & d$MHSum_W1 >= (cfg$analysis$wave1_depression_cutpoint %||% 19)
    d <- d[keep,,drop=FALSE]; complete <- complete[keep]
  }
  selected <- unique(c(resolve_protected_W(cfg), unlist(tmle_fit$selected_by_fold %||% list(), use.names = FALSE)))
  selected <- setdiff(intersect(selected, get_candidate_vars(d, cfg)), "SurveyWeight_cov")   
  if (!length(selected)) {
    message("WARNING: Expanded Wave-II completion diagnostic found no protected or ever-selected Wave-I variables.")
    return(NULL)
  }
  w <- suppressWarnings(as.numeric(d[[wv]])); ok <- is.finite(w) & w > 0 & !is.na(d[[clv]])
  d <- d[ok, , drop=FALSE]; complete <- complete[ok]; w <- w[ok]
  bal <- make_balance_table(d, cfg, complete, w, "Wave2_CESD_complete_vs_incomplete_expanded", priority_vars = selected)
  pred <- rep(NA_real_, nrow(d))
  folds <- make_cluster_folds_balanced(as.character(d[[clv]]), complete, k=5L, seed=seed_for(cfg,808080L),
                                       weights=w, delta=rep(1L,nrow(d)), balance_on_weights=isTRUE(cfg$final_tmle$internal_fold_balance_on_weights), max_attempts=500L)
  for (v in sort(unique(folds))) {
    tr <- which(folds != v); te <- which(folds == v)
    raw_tr <- d[tr, selected, drop=FALSE]; raw_te <- d[te, selected, drop=FALSE]
    mr <- learn_final_missing_recipe(raw_tr, cfg$preprocessing)
    ptr <- apply_final_missing_recipe(raw_tr, mr, cfg$preprocessing); pte <- apply_final_missing_recipe(raw_te, mr, cfg$preprocessing)
    des <- build_grouped_design_train(ptr, cfg$final_preprocess, cfg$preprocessing,
                                      hard_max_cols=max(2000L, cfg$final_tmle$hard_max_processed_columns %||% 450L,
                                        # the double lasso's union can exceed 2000 columns
                                        if ((cfg$final_tmle$screen_mode %||% "cascade") != "cascade")
                                          as.integer(cfg$final_tmle$double_lasso_max_columns %||% 50000L) + 1000L else 0L), A=complete[tr],
                                      protected_raw_vars=resolve_protected_W(cfg))
    xtr <- des$X; xte <- apply_preprocess_recipe(pte, des$recipes)
    miss <- setdiff(colnames(xtr), colnames(xte)); extra <- setdiff(colnames(xte), colnames(xtr))
    if (length(miss)) xte <- cbind(xte, matrix(0,nrow(xte),length(miss),dimnames=list(NULL,miss)))
    if (length(extra)) xte <- xte[,!colnames(xte)%in%extra,drop=FALSE]
    xte <- xte[,colnames(xtr),drop=FALSE]
    intfold <- make_cluster_folds_balanced(as.character(d[[clv]][tr]), complete[tr], k=3L, seed=seed_for(cfg,808080L+v),
                                           weights=w[tr], delta=rep(1L,length(tr)), balance_on_weights=isTRUE(cfg$final_tmle$internal_fold_balance_on_weights), max_attempts=500L)
    fit <- policy_cv_glmnet(cfg,"completion_binary",newx=xte,x=if(requireNamespace("Matrix",quietly=TRUE)) Matrix::Matrix(xtr,sparse=TRUE) else xtr,
                             y=complete[tr], family="binomial", alpha=cfg$learners$glmnet$alpha %||% 0.5,
                             nlambda=100L, weights=w[tr], foldid=intfold,   
                             standardize=isTRUE(cfg$learners$glmnet$standardize %||% TRUE), maxit=cfg$learners$glmnet$maxit %||% 100000L)
    pred[te] <- as.numeric(predict(fit,newx=xte,s=fit$lambda.min,type="response"))
  }
  if (any(!is.finite(pred))) stop("Wave-II completion model produced invalid held-out predictions.",call.=FALSE)
  wn <- normalize_positive_weights(w,length(w),"Wave-II completion model weights"); pc <- pmin(pmax(pred,1e-12),1-1e-12)
  model <- data.frame(n=nrow(d), n_complete=sum(complete==1L), n_incomplete=sum(complete==0L),
                      weighted_completion_rate=sum(wn*complete)/sum(wn), cross_fitted_weighted_auc=weighted_auc_tie_corrected(complete,pred,wn),
                      cross_fitted_weighted_brier=sum(wn*(complete-pred)^2)/sum(wn),
                      cross_fitted_weighted_logloss=-sum(wn*(complete*log(pc)+(1-complete)*log(1-pc)))/sum(wn),
                      prediction_min=min(pred), prediction_p01=as.numeric(quantile(pred,.01,names=FALSE,type=8)), prediction_median=median(pred),
                      prediction_p99=as.numeric(quantile(pred,.99,names=FALSE,type=8)), prediction_max=max(pred), n_predictors_raw=length(selected),
                      predictor_selection = "protected_plus_prior_causal_screen_union",
                      validation_scope = "fold_held_out_fits; predictor_selection_not_nested_in_completion_folds",
                      stringsAsFactors=FALSE)
  list(balance=bal, model=model)
}

# These are inner-held-out BASE-learner scores mixed using the outer-training
# SL coefficients. The mixture/calibrator never uses outer-validation labels.
capture_calibration_training <- function(fit, y, w, ids, psu, fold, constant=NULL) {
  n <- length(y)
  if (!is.null(constant)) {
    score <- rep(constant, n)
    status <- "deterministic"
  } else if (is.null(fit)) {
    return(list(status="nuisance_fit_unavailable", fold=fold))
  } else {
    Z <- as.matrix(fit$Z); beta <- as.numeric(fit$coef)
    if (nrow(Z)!=n || ncol(Z)!=length(beta) || any(!is.finite(Z)) ||
        any(!is.finite(beta)) || any(beta < -1e-10) || abs(sum(beta)-1)>1e-6)
      stop("Cannot archive invalid inner-held-out calibration scores.", call.=FALSE)
    pred_rule <- if (is.list(fit$method)) fit$method$computePred else NULL
    raw <- if (is.function(pred_rule)) pred_rule(Z, beta, control = fit$control) else Z %*% beta
    score <- pmin(pmax(as.numeric(raw),0),1)
    status <- "inner_base_predictions_outer_training_mixture"
  }
  stopifnot(length(w)==n, length(ids)==n, length(psu)==n,
            !anyNA(ids), !anyDuplicated(ids), all(y %in% 0:1),
            all(is.finite(w) & w>0), all(is.finite(score)))
  list(status=status, fold=fold,
    data=data.frame(respondent_id=as.character(ids), psu=as.character(psu),
      score=score, label=as.integer(y), weight=as.numeric(w), stringsAsFactors=FALSE))
}

# Linearization of a weighted ratio with fitted predictions held fixed.
# Diagnostic SEs are descriptive: they do not include nuisance-training uncertainty.
review_ratio_summary <- function(value, multiplier, fit, cfg) {
  a <- fit$att_components; n <- length(a$A)
  stopifnot(length(value)==n, length(multiplier)==n,
            all(is.finite(multiplier) & multiplier>=0))
  use <- multiplier>0
  if (any(!is.finite(value[use]))) stop("Nonfinite diagnostic value on contributing rows.")
  np <- length(unique(a$cluster[use])); nr <- sum(use)
  ans <- list(estimate=NA_real_, se=NA_real_, n=nr, psus=np,
              ess=if (nr) kish_eff_n(a$weights[use]*multiplier[use]) else 0,
              se_status="no_support")
  if (!nr) return(ans)
  mu <- stats::weighted.mean(value[use], a$weights[use]*multiplier[use])
  ans$estimate <- mu
  if (nr<2L || np<2L) {ans$se_status <- "insufficient_rows_or_PSUs"; return(ans)}
  D <- numeric(n)
  D[use] <- multiplier[use]*(value[use]-mu)/stats::weighted.mean(multiplier,a$weights)
  inf <- cluster_inference_from_eif(D=D, weights=a$weights, cluster=a$cluster,
    estimate=mu, strata=a$strata, design_frame=fit$survey_design_frame,
    domain_ids=fit$respondent_ids, id_var=cfg$analysis$id_var,
    cluster_var=cfg$analysis$cluster_var, strata_var=cfg$analysis$strata_var,
    weight_var=cfg$analysis$weight_var)
  ans$se <- inf$se
  ans$se_status <- if (is.finite(inf$se) && inf$se>0) "fixed_fit_design_linearization" else "degenerate_empirical_variance"
  if (!is.finite(inf$se) || inf$se<=0) ans$se <- NA_real_
  ans
}

build_calibration_region_diagnostic <- function(fit, cfg) {
  a <- fit$att_components; n <- length(a$A)
  stopifnot(length(a$gn_raw)==n, all(is.finite(a$gn_raw)))
  # Fixed, overlapping thresholds; not selected using the observed losses.
  region_g <- fit$calibration_region_reference_g %||% a$gn_raw
  stopifnot(length(region_g)==n,all(is.finite(region_g)))
  regions <- list(all=rep(TRUE,n), g_above_0.3=region_g>.3,
                  g_above_0.5=region_g>.5, g_above_0.7=region_g>.7)
  bins <- cut(region_g, breaks=seq(0,1,.1), include.lowest=TRUE)
  for (lev in levels(bins)) regions[[paste0("g_bin_",lev)]] <- bins==lev
  ll <- function(y,p) {p <- pmin(pmax(p,1e-12),1-1e-12); -(y*log(p)+(1-y)*log1p(-p))}
  rows <- list()
  for (target in c("g","pi")) {
    y <- if (target=="g") a$A else a$delta_Y
    u <- if (target=="g") a$gn_uncalibrated else a$pi_AW_uncalibrated
    p <- if (target=="g") a$gn_raw else a$pi_AW_raw
    stopifnot(length(u)==n, length(p)==n, all(is.finite(u)), all(is.finite(p)))
    domain <- if (target=="g") rep(TRUE,n) else (a$eligibility %||% as.integer(!a$structural_zero))==1L
    for (reg in names(regions)) {
      use <- regions[[reg]] & domain
      for (metric in c("logloss","brier")) {
        lu <- if (metric=="logloss") ll(y,u) else (y-u)^2
        lp <- if (metric=="logloss") ll(y,p) else (y-p)^2
        z <- review_ratio_summary(lu-lp, as.numeric(use), fit,cfg)
        rows[[length(rows)+1L]] <- data.frame(target=target, region=reg, metric=metric,
          n=z$n, n_treated=sum(use & a$A==1), n_controls=sum(use & a$A==0),
          contributing_psus=z$psus, survey_weight_ess=z$ess,
          identity_loss=if(any(use)) stats::weighted.mean(lu[use],a$weights[use]) else NA_real_,
          active_loss=if(any(use)) stats::weighted.mean(lp[use],a$weights[use]) else NA_real_,
          identity_minus_active=z$estimate, paired_design_se=z$se, se_status=z$se_status,
          region_definition=if (is.null(fit$calibration_region_reference_g)) "active_preclip_g; thresholds overlap; bins disjoint" else "fixed_primary_preclip_g; same regions across calibrators",
          interpretation="positive gain favors active predictions; descriptive fixed-fit comparison, not causal bias",
          stringsAsFactors=FALSE)
      }
    }
  }
  do.call(rbind,rows)
}

build_baseline_residual_diagnostic <- function(fit, cfg) {
  d <- fit$review_data; a <- fit$att_components
  if (is.null(d)) stop("Checkpoint lacks baseline review data; requires the revised fit.")
  stopifnot(identical(as.character(d[[cfg$analysis$id_var]]),as.character(fit$respondent_ids)))
  err <- a$Y_bounded_orig-(fit$Qeligible0W*fit$y_range+fit$y_lower)
  stopifnot(length(err)==nrow(d))
  keep <- a$A==0 & (a$eligibility %||% as.integer(!a$structural_zero))==1L & a$delta_Y==1
  tc <- a$weights*(a$A==1)
  cw <- a$weights*(a$A==0)*a$gn/(1-a$gn)
  requested <- cfg$diagnostics$baseline_residual_variables
  rows <- list()
  for (v in requested) {
    if (!v %in% names(d)) {
      rows[[length(rows)+1L]] <- data.frame(variable=v, level=NA_character_, status="variable_absent",
        n_treated=NA_integer_, n_controls=NA_integer_, n_observed_controls=NA_integer_,
        observed_control_psus=NA_integer_, observed_control_ess=NA_real_,
        treated_share=NA_real_, att_weighted_control_share=NA_real_,
        error=NA_real_, se=NA_real_, se_status="not_evaluated", stringsAsFactors=FALSE)
      next
    }
    rule <- get_missing_rule(d[[v]],cfg$preprocessing,v)
    masks <- missing_masks_from_rule(d[[v]],rule)
    x <- as.character(d[[v]])
    x[masks$general] <- "Missing"
    x[masks$skip] <- "Legitimate_skip"
    stopifnot(!anyNA(x))
    for (lev in sort(unique(x))) {
      member <- x==lev
      h <- as.numeric(keep & member)/a$pi_AW
      z <- review_ratio_summary(err,h,fit,cfg)
      rows[[length(rows)+1L]] <- data.frame(variable=v, level=lev, status="evaluated",
        n_treated=sum(member & a$A==1), n_controls=sum(member & a$A==0),
        n_observed_controls=z$n, observed_control_psus=z$psus, observed_control_ess=z$ess,
        treated_share=sum(tc[member])/sum(tc), att_weighted_control_share=sum(cw[member])/sum(cw),
        error=z$estimate, se=z$se, se_status=z$se_status, stringsAsFactors=FALSE)
    }
  }
  if (!length(rows)) return(data.frame())
  out <- do.call(rbind,rows)
  out$interpretation <- "Exploratory eligible-Q0 residual: observed minus predicted; IPCW observed controls; fixed-fit SE; not ATT bias or a variable-selection rule"
  out
}

build_status_exposure_diagnostic <- function(fit, cfg) {
  d <- fit$status_records
  if (is.null(d) || !nrow(d)) return(data.frame(status="status_recoding_inactive"))
  a <- fit$att_components
  j <- match(fit$respondent_ids,as.character(d[[cfg$analysis$id_var]]))
  stopifnot(!anyNA(j),!anyDuplicated(d[[cfg$analysis$id_var]]))
  d <- d[j,,drop=FALSE]
  rows <- list()
  for (arm in 0:1) for (reason in unique(d$reason)) {
    ii <- a$A==arm & d$reason==reason
    if (!any(ii)) next
    rows[[length(rows)+1L]] <- data.frame(exposure=arm, reason=reason,
      n=sum(ii), weighted_arm_fraction=sum(a$weights[ii])/sum(a$weights[a$A==arm]),
      verified_status_zeros=sum(d$status_zero[ii]==1),
      interview_reference_n=sum(d$reference_period[ii]=="Wave_IV_interview"),
      disposition_reference_n=sum(d$reference_period[ii]=="Wave_IV_final_field_disposition"),
      military_response_conflicts=sum(d$military_response_conflict[ii] %in% TRUE),
      missing_to_zero=sum(!is.finite(d$outcome_before[ii]) & is.finite(d$outcome_after[ii]) & d$outcome_after[ii]==0),
      nonzero_to_zero=sum(is.finite(d$outcome_before[ii]) & d$outcome_before[ii]!=0 & is.finite(d$outcome_after[ii]) & d$outcome_after[ii]==0),
      nonzero_to_missing=sum(is.finite(d$outcome_before[ii]) & d$outcome_before[ii]!=0 & !is.finite(d$outcome_after[ii])),
      outcome_still_missing=sum(!is.finite(d$outcome_after[ii])), stringsAsFactors=FALSE)
  }
  do.call(rbind,rows)
}

# Same held-out reference score under both sets of ATT odds weights.
build_calibration_prognostic_comparison <- function(fit,cfg) {
  cfg <- adopt_fit_g_bound(cfg,fit)

  ac <- fit$att_components
  stopifnot(length(ac$gn_uncalibrated)==length(ac$A),all(is.finite(ac$gn_uncalibrated)))
  active <- build_prognostic_score_balance(fit,cfg)
  identity <- fit
  identity$att_components$gn <- pmin(pmax(ac$gn_uncalibrated,
    cfg$final_tmle$g_lower),cfg$final_tmle$g_upper)
  raw <- build_prognostic_score_balance(identity,cfg)
  active$weight_specification <- "active_g"
  raw$weight_specification <- "identity_g_same_bounds"
  rbind(active,raw)
}

# Optional offline g calibration comparison. No Q/g/pi learner is refitted.
# Fits each map on its saved OUTER-training scores, then retargets held-out g.
# Returns a comparison; never replaces the primary fit or selects by p-value.
retarget_saved_g_calibration <- function(checkpoint_path, method=c("platt","isotonic","identity")) {
  method <- match.arg(method)
  ans <- retarget_saved_calibration(checkpoint_path,g_method=method)
  ans$scenario <- paste0("saved_g_",method)
  ans
}

# Run the new descriptive checks again from the completed fit, if necessary.
# A diagnostic failure does not discard the other outputs or request a refit.
run_saved_review_diagnostics <- function(checkpoint_path, output_dir=NULL) {
  z <- restore_completed_fit(checkpoint_path); cc <- z$cfg
  if (is.null(output_dir)) output_dir <- file.path(dirname(checkpoint_path),"review")
  ensure_output_dir(output_dir)
  jobs <- list(cal_region=build_calibration_region_diagnostic,
    base_resid=build_baseline_residual_diagnostic,
    status_by_A=build_status_exposure_diagnostic,
    cal_prog=build_calibration_prognostic_comparison,
    cal_prog_all=build_all_calibration_prognostic,
    joint_resid=build_joint_baseline_residual,
    cal_compare=build_offline_calibration_comparison,
    cal_losses=build_offline_calibration_losses,
    q_compare=build_broad_Q_comparison,
    q_validate=build_broad_Q_validation,
      q_resid_cmp=build_residual_Q_comparison,
      q_resid_val=build_residual_Q_validation,
      q_resid_sel=build_residual_Q_selection,
      q_resid_fit=build_residual_Q_fit_log,
    mnar_points=build_att_mnar_point_thresholds,
    mnar_two_part=build_att_mnar_two_part)
  status <- lapply(names(jobs),function(nm) {
    tryCatch({ans <- jobs[[nm]](z$tmle_fit,cc)
      utils::write.csv(suppress_small_counts(ans, review_person_count_columns(nm), cc),
                       file.path(output_dir,paste0(nm,".csv")),row.names=FALSE)
      data.frame(diagnostic=nm,status=if (diagnostic_returned_disabled(ans)) "skipped_disabled" else "success",error="")},
      error=function(e) data.frame(diagnostic=nm,status="error",error=conditionMessage(e)))
  })
  status <- do.call(rbind,status)
  utils::write.csv(status,file.path(output_dir,"review_status.csv"),row.names=FALSE)
  print(status); invisible(status)
}

run_peer_review_diagnostics <- function(cfg, main_df, prescreen_results = NULL,
                                        tmle_fit = NULL, raw_w1_rows = NULL,
                                        w1_all = NULL) {
  if (!is.null(tmle_fit)) cfg <- adopt_fit_g_bound(cfg,tmle_fit)
  if (is.null(cfg$preprocessing$global_missing_dictionary) ||
      !length(cfg$preprocessing$global_missing_dictionary)) {
    cfg$preprocessing$global_missing_dictionary <-
      attr(main_df, "global_missing_dictionary", exact = TRUE)
  }
  if (isTRUE(cfg$preprocessing$global_missing_dictionary_required %||% TRUE) &&
      (is.null(cfg$preprocessing$global_missing_dictionary) ||
       !length(cfg$preprocessing$global_missing_dictionary))) {
    stop("Diagnostics require the frozen complete-Wave-I missing-code dictionary.",
         call. = FALSE)
  }
  if (!isTRUE(cfg$diagnostics$enable)) return(invisible(NULL))
  msg("\n===== STAGE: Peer-review diagnostics =====", cfg = cfg)
  out_dir <- file.path(cfg$global$output_dir, cfg$diagnostics$diagnostics_dir)
  ensure_output_dir(out_dir)
  msg(sprintf("  [diag] Output directory: %s", out_dir), cfg = cfg)
  
  optional_status_rows <- list()
  balance_scan_timing_rows <- list()
  run_optional <- function(label, fun) {
    z <- capture_optional_diagnostic(label, fun)
    optional_status_rows[[length(optional_status_rows) + 1L]] <<- z$status
    z$value
  }
  record_balance_scan <- function(x, label, n_rows) {
    sec <- attr(x, "balance_scan_seconds", exact = TRUE)
    nc <- attr(x, "balance_scan_n_candidates", exact = TRUE)
    if (is.null(sec) || !is.finite(sec)) return(invisible(NULL))
    balance_scan_timing_rows[[length(balance_scan_timing_rows) + 1L]] <<-
      data.frame(
        comparison = as.character(label), n_rows = as.integer(n_rows),
        n_candidates = as.integer(nc %||% NA_integer_), seconds = as.numeric(sec),
        stringsAsFactors = FALSE)
    invisible(NULL)
  }
  
  A <- normalize_binary_var(main_df[[cfg$analysis$exposure_var]], cfg$analysis$exposure_var)
  delta_Y <- as.integer(!is.na(main_df[[cfg$analysis$outcome_var]]))
  w <- as.numeric(main_df[[cfg$analysis$weight_var]])
  w[!is.finite(w) | w <= 0] <- NA_real_
  
  # Targeted missing-code audit and raw-dollar tail/cap audit are descriptive
  # safeguards only; neither changes the analysis data or estimator.
  miss_audit <- build_targeted_missing_code_audit(main_df, cfg, tmle_fit)
  if (nrow(miss_audit) > 0L && isTRUE(cfg$diagnostics$save_csvs))
    write_diag_csv(miss_audit, cfg, out_dir,
                   cfg$diagnostics$missing_code_audit_csv %||% "targeted_missing_code_audit.csv")
  tail_audit <- build_earnings_tail_cap_audit(main_df, cfg, tmle_fit, A, w)
  if (nrow(tail_audit) > 0L && isTRUE(cfg$diagnostics$save_csvs))
    write_diag_csv(tail_audit, cfg, out_dir,
                   cfg$diagnostics$earnings_tail_audit_csv %||% "earnings_tail_cap_audit.csv")
  cluster <- as.character(main_df[[cfg$analysis$cluster_var]])
  
  if (!is.null(tmle_fit) && isTRUE(cfg$diagnostics$enable_checkpoint_review)) {
    review_jobs <- list(cal_region=build_calibration_region_diagnostic,
      base_resid=build_baseline_residual_diagnostic,
      status_by_A=build_status_exposure_diagnostic,
      cal_prog=build_calibration_prognostic_comparison,
      cal_prog_all=build_all_calibration_prognostic,
      joint_resid=build_joint_baseline_residual,
      cal_compare=build_offline_calibration_comparison,
      cal_losses=build_offline_calibration_losses,
      q_compare=build_broad_Q_comparison,
      q_validate=build_broad_Q_validation,
      q_resid_cmp=build_residual_Q_comparison,
      q_resid_val=build_residual_Q_validation,
      q_resid_sel=build_residual_Q_selection,
      q_resid_fit=build_residual_Q_fit_log,
      mnar_points=build_att_mnar_point_thresholds,
    mnar_two_part=build_att_mnar_two_part)
    for (nm in names(review_jobs)) local({
      name <- nm; fun <- review_jobs[[nm]]
      run_optional(paste0("checkpoint review: ",name),function() {
        ans <- fun(tmle_fit,cfg)
        if (isTRUE(cfg$diagnostics$save_csvs))
          write_diag_csv(suppress_small_counts(ans, review_person_count_columns(name), cfg),
                         cfg,out_dir,paste0(name,".csv"))
        ans
      })
    })
  }

  # ---- Sample flow summary -----------------------------------------------
  msg("  [diag] Building sample-flow summary...", cfg = cfg)
  flow <- attr(main_df, "sample_flow") %||% list()
  flow_names <- names(flow)
  sample_flow <- data.frame(
    step = flow_names,
    n = vapply(flow, function(z) as.numeric(z)[1L], numeric(1)),
    stringsAsFactors = FALSE)
  if (isTRUE(cfg$diagnostics$save_csvs))
    write_diag_csv(sample_flow, cfg, out_dir, "sample_flow.csv")
  if (!is.null(tmle_fit) && !is.null(tmle_fit$att_components)) {
    ac_audit <- tmle_fit$att_components
    cap_input <- if (identical(cfg$outcome$family,"HoursWorked"))
      ac_audit$hours_uncapped else ac_audit$Y_raw
    cap_available <- length(cap_input)==length(ac_audit$A)
    capped <- if (cap_available) is.finite(cap_input) &
      cap_input>ac_audit$y_upper & ac_audit$delta_Y==1L & !ac_audit$structural_zero else
      rep(NA,length(ac_audit$A))
    mort_cfg <- if (mortality_enabled_for_wave(cfg, cfg$outcome$current_wave))
      resolve_mortality_spec(cfg, cfg$outcome$current_wave) else list(enabled = FALSE)
    interview_var <- mort_cfg$interview_year_var %||% NULL
    interview_month_var <- mort_cfg$interview_month_var %||% NULL
    timing_status_var <- mort_cfg$timing_status_var %||% NULL
    interview_year <- if (!is.null(interview_var) && interview_var %in% names(main_df))
      suppressWarnings(as.integer(main_df[[interview_var]])) else
        rep(NA_integer_, nrow(main_df))
    interview_month <- if (!is.null(interview_month_var) && interview_month_var %in% names(main_df))
      suppressWarnings(as.integer(main_df[[interview_month_var]])) else
        rep(NA_integer_, nrow(main_df))
    compact_year_counts <- function(x) {
      tab <- table(x[is.finite(x)], useNA = "no")
      if (!length(tab)) return(NA_character_)
      paste(paste0(names(tab), "=", as.integer(tab)), collapse = ";")
    }
    analysis_audit <- data.frame(
      wave1_merged = flow$wave1_merged %||% raw_w1_rows %||% NA_integer_,
      complete_wave2_cesd = flow$complete_wave2_cesd %||% NA_integer_,
      invalid_weight_dropped = flow$invalid_weight_dropped %||% NA_integer_,
      final_analytic_n = nrow(main_df),
      treated_n = sum(A == 1L), control_n = sum(A == 0L),
      outcome_observed_n = sum(delta_Y == 1L),
      outcome_missing_n = sum(delta_Y == 0L),
      earnings_exact_n = flow$earnings_exact_final %||% NA_integer_,
      earnings_bracket_n = flow$earnings_bracket_final %||% NA_integer_,
      mortality_zero_n = flow$mortality_zero_final %||% NA_integer_,
      valid_zero_exact_n = flow$valid_zero_exact_final %||% NA_integer_,
      cap_probability = tmle_fit$result$cap_probability[1L],
      cap_value = ac_audit$y_upper,
      cap_audit_available = cap_available,
      capped_total_n = sum(capped),
      capped_treated_n = sum(capped & A == 1L),
      capped_control_n = sum(capped & A == 0L),
      instrument_ceiling_999995_total_n = sum(ac_audit$Y_raw == 999995, na.rm = TRUE),
      instrument_ceiling_999995_treated_n = sum(ac_audit$Y_raw == 999995 & A == 1L, na.rm = TRUE),
      instrument_ceiling_999995_control_n = sum(ac_audit$Y_raw == 999995 & A == 0L, na.rm = TRUE),
      analytic_psu_n = length(unique(cluster)),
      full_design_psu_n = flow$full_design_psu %||% NA_integer_,
      strata_n = length(unique(main_df[[cfg$analysis$strata_var]])),
      interview_year_variable = interview_var %||% NA_character_,
      interview_month_variable = interview_month_var %||% NA_character_,
      interview_year_observed_n = sum(is.finite(interview_year)),
      interview_month_observed_n = sum(is.finite(interview_month)),
      complete_interview_date_n = sum(is.finite(interview_year) & is.finite(interview_month)),
      interview_year_missing_n = sum(!is.finite(interview_year)),
      interview_month_missing_n = sum(!is.finite(interview_month)),
      interview_year_counts = compact_year_counts(interview_year),
      mortality_timing_status_counts = if (!is.null(timing_status_var) &&
                                           timing_status_var %in% names(main_df)) {
        tab <- table(main_df[[timing_status_var]], useNA = "ifany")
        paste(paste0(names(tab), "=", as.integer(tab)), collapse = ";")
      } else NA_character_,
      mortality_classification_source = if (isTRUE(mort_cfg$enabled %||% FALSE))
        paste(mort_cfg$source_var %||% "NDIDD19Y",
              mort_cfg$source_month_var %||% "NDIDD19M", sep = "+") else NA_character_,
      mortality_classification_window = if (isTRUE(mort_cfg$enabled %||% FALSE))
        mortality_timing_rule_text(mort_cfg) else NA_character_,
      mortality_death_with_interview_year_n = if (isTRUE(mort_cfg$enabled %||% FALSE) &&
                                                  !is.null(interview_var) && mort_cfg$death_before_outcome_var %in% names(main_df))
        sum(main_df[[mort_cfg$death_before_outcome_var]] == 1L & is.finite(interview_year),
            na.rm = TRUE) else NA_integer_,
      mortality_death_without_interview_year_n = if (isTRUE(mort_cfg$enabled %||% FALSE) &&
                                                     !is.null(interview_var) && mort_cfg$death_before_outcome_var %in% names(main_df))
        sum(main_df[[mort_cfg$death_before_outcome_var]] == 1L & !is.finite(interview_year),
            na.rm = TRUE) else NA_integer_,
      dollar_price_year = NA_integer_,
      dollar_basis = if (identical(cfg$outcome$family, "Compensation"))
        "nominal_past_year_dollars_no_inflation_adjustment" else NA_character_,
      inflation_adjustment_applied = if (identical(cfg$outcome$family, "Compensation")) FALSE else NA,
      stringsAsFactors = FALSE)
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(analysis_audit, cfg, out_dir,
                     cfg$diagnostics$analysis_sample_audit_csv %||% "analysis_sample_audit.csv")
  }
  
  # ---- Effective sample size -----------------------------------------------
  ess_rows <- list(
    overall = data.frame(group = "overall", n = length(w), n_eff = kish_eff_n(w)),
    treated = data.frame(group = "A=1", n = sum(A == 1L), n_eff = kish_eff_n(w[A == 1L])),
    unexposed = data.frame(group = "A=0", n = sum(A == 0L), n_eff = kish_eff_n(w[A == 0L])),
    observed = data.frame(group = "delta_Y=1", n = sum(delta_Y == 1L), n_eff = kish_eff_n(w[delta_Y == 1L])),
    missing = data.frame(group = "delta_Y=0", n = sum(delta_Y == 0L), n_eff = kish_eff_n(w[delta_Y == 0L]))
  )
  if (!is.null(tmle_fit)) {
    for (vv in sort(unique(tmle_fit$outer_fold))) {
      ii <- tmle_fit$outer_fold == vv
      ess_rows[[paste0("fold_", vv)]] <- data.frame(group = paste0("outer_fold=", vv), n = sum(ii), n_eff = kish_eff_n(w[ii]))
    }
  }
  ess_df <- do.call(rbind, ess_rows)
  rownames(ess_df) <- NULL
  if (isTRUE(cfg$diagnostics$save_csvs)) {
    write_diag_csv(ess_df, cfg, out_dir, cfg$diagnostics$effective_sample_size_csv %||% "effective_sample_size.csv")
  }
  
  # ---- Selection consistency -----------------------------------------------
  if (!is.null(tmle_fit)) {
    msg("  [diag] Aggregating cross-fold variable-selection consistency...", cfg = cfg)
    if (!is.null(tmle_fit$selection_log) && nrow(tmle_fit$selection_log) > 0L) {
      sl <- tmle_fit$selection_log
      vars <- sort(unique(sl$variable))
      sel_cons <- data.frame(variable = vars, stringsAsFactors = FALSE)
      bool_cols <- intersect(c("selected", "in_rough_pool", "dropped_redundant", "selected_by_joint_AY",
                               "selected_by_outcome", "selected_by_delta", "selected_by_lasso_A",
                               "selected_by_lasso_Y", "selected_by_lasso_delta", "kept_in_final_W",
                               "dropped_by_column_cap"), names(sl))
      for (cc in bool_cols) {
        sel_cons[[paste0("n_folds_", cc)]] <- vapply(vars, function(vv) sum(isTRUE_vec(sl[sl$variable == vv, cc])), integer(1))
      }
      if ("selected" %in% bool_cols) sel_cons <- sel_cons[order(-sel_cons$n_folds_selected, sel_cons$variable), , drop = FALSE]
    } else {
      vars <- sort(unique(unlist(tmle_fit$selected_by_fold)))
      sel_cons <- data.frame(variable = vars,
                             n_folds_selected = vapply(vars, function(vv) sum(vapply(tmle_fit$selected_by_fold, function(z) vv %in% z, logical(1))), integer(1)),
                             stringsAsFactors = FALSE)
      sel_cons <- sel_cons[order(-sel_cons$n_folds_selected, sel_cons$variable), , drop = FALSE]
    }
    if (isTRUE(cfg$diagnostics$save_csvs)) {
      write_diag_csv(sel_cons, cfg, out_dir, cfg$diagnostics$variable_consistency_csv %||% "variable_selection_consistency.csv")
      if (!is.null(tmle_fit$selected_by_fold) && length(tmle_fit$selected_by_fold) > 1L) {
        pairs <- utils::combn(seq_along(tmle_fit$selected_by_fold), 2)
        jac <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(j) {
          a <- unique(tmle_fit$selected_by_fold[[pairs[1, j]]]); b <- unique(tmle_fit$selected_by_fold[[pairs[2, j]]])
          u <- union(a, b); inter <- intersect(a, b)
          data.frame(fold_1 = pairs[1, j], fold_2 = pairs[2, j],
                     n_fold_1 = length(a), n_fold_2 = length(b),
                     n_intersection = length(inter), n_union = length(u),
                     jaccard = if (length(u) == 0L) NA_real_ else length(inter) / length(u),
                     stringsAsFactors = FALSE)
        }))
        write_diag_csv(jac, cfg, out_dir, cfg$diagnostics$selection_jaccard_csv %||% "selection_jaccard.csv")
      }
      # Within-seed fold-selection stability artifact. One row per run recording the
      # pipeline seed, the size of the selected confounder set (union across
      # folds), the core size (selected in ALL folds), the mean pairwise fold
      # Jaccard, and a fingerprint (count + first/last vars) of the sorted core.
      # This file is not an across-seed summary; the multiseed runner writes
      # separate variable-frequency and pairwise-Jaccard artifacts.
      nfold_sel <- length(tmle_fit$selected_by_fold %||% list())
      core_vars <- if (nfold_sel > 0L && "n_folds_selected" %in% names(sel_cons)) {
        sort(sel_cons$variable[sel_cons$n_folds_selected == nfold_sel])
      } else if (nfold_sel > 0L) {
        # Fallback: recompute core directly from selected_by_fold.
        allv <- sort(unique(unlist(tmle_fit$selected_by_fold)))
        sort(allv[vapply(allv, function(vv)
          all(vapply(tmle_fit$selected_by_fold, function(z) vv %in% z, logical(1))), logical(1))])
      } else character(0)
      union_vars <- sort(unique(unlist(tmle_fit$selected_by_fold %||% list())))
      mean_jac <- if (exists("jac") && is.data.frame(jac) && nrow(jac) > 0L)
        mean(jac$jaccard, na.rm = TRUE) else NA_real_
      seed_stab <- data.frame(
        pipeline_seed = cfg$global$pipeline_seed %||% NA_integer_,
        outcome_var = cfg$analysis$outcome_var,
        n_folds = nfold_sel,
        n_selected_union = length(union_vars),
        n_selected_core = length(core_vars),
        mean_pairwise_fold_jaccard = mean_jac,
        core_first_var = if (length(core_vars)) core_vars[1] else NA_character_,
        core_last_var = if (length(core_vars)) core_vars[length(core_vars)] else NA_character_,
        core_fingerprint_md5 = object_md5(core_vars),
        stringsAsFactors = FALSE)
      write_diag_csv(seed_stab, cfg, out_dir,
                     cfg$diagnostics$fold_selection_stability_csv %||% "fold_selection_stability.csv")
    }
  }
  
  # ---- Learner weights ------------------------------------------------------
  if (!is.null(tmle_fit) && !is.null(tmle_fit$sl_log)) {
    msg("  [diag] Summarizing SuperLearner meta-weights...", cfg = cfg)
    lw <- make_sl_weight_long(tmle_fit$sl_log)
    if (nrow(lw) > 0L) {
      nuis <- sort(unique(lw$nuisance))
      combos <- unique(lw[, c("nuisance", "learner"), drop = FALSE])
      lw_sum <- do.call(rbind, lapply(seq_len(nrow(combos)), function(ii) {
        nn <- combos$nuisance[ii]; ll <- combos$learner[ii]
        z <- lw$weight[lw$nuisance == nn & lw$learner == ll]
        data.frame(nuisance = nn, learner = ll, mean_weight = mean(z, na.rm = TRUE),
                   sd_weight = stats::sd(z, na.rm = TRUE), min_weight = min(z, na.rm = TRUE),
                   max_weight = max(z, na.rm = TRUE), n_folds_nonzero = sum(z > 1e-8, na.rm = TRUE),
                   stringsAsFactors = FALSE)
      }))
      if (isTRUE(cfg$diagnostics$save_csvs)) {
        write_diag_csv(lw, cfg, out_dir, cfg$diagnostics$learner_weight_long_csv %||% "learner_weight_long.csv")
        write_diag_csv(lw_sum, cfg, out_dir, cfg$diagnostics$learner_weight_summary_csv %||% "learner_weight_summary.csv")
      }
      if (isTRUE(cfg$diagnostics$save_plots)) {
        for (nn in nuis) {
          mat <- xtabs(weight ~ learner + fold, data = lw[lw$nuisance == nn, , drop = FALSE])
          plot_path <- build_unique_diag_path(cfg, out_dir, paste0("sl_weights_stacked_", nn, ".png"))
          png(plot_path, width = 1000, height = 650, res = 150)
          par(mar = c(4, 8, 3, 1))
          barplot(mat, legend.text = rownames(mat), args.legend = list(x = "topright", cex = 0.7),
                  xlab = "Outer fold", ylab = "SuperLearner weight", main = paste("SL weights:", nn), las = 2)
          dev.off()
        }
      }
    }
    lr <- make_sl_risk_long(tmle_fit$sl_log)
    if (nrow(lr) > 0L) {
      combos_r <- unique(lr[, c("nuisance", "learner"), drop = FALSE])
      lr_sum <- do.call(rbind, lapply(seq_len(nrow(combos_r)), function(ii) {
        nn <- combos_r$nuisance[ii]; ll <- combos_r$learner[ii]
        z <- lr$cv_risk[lr$nuisance == nn & lr$learner == ll]
        data.frame(nuisance = nn, learner = ll,
                   mean_cv_risk = mean(z, na.rm = TRUE),
                   median_cv_risk = stats::median(z, na.rm = TRUE),
                   min_cv_risk = min(z, na.rm = TRUE),
                   max_cv_risk = max(z, na.rm = TRUE),
                   n_folds = sum(is.finite(z)), stringsAsFactors = FALSE)
      }))
      if (isTRUE(cfg$diagnostics$save_csvs)) {
        write_diag_csv(lr, cfg, out_dir,
                       cfg$diagnostics$learner_risk_long_csv %||% "learner_cv_risk_long.csv")
        write_diag_csv(lr_sum, cfg, out_dir,
                       cfg$diagnostics$learner_risk_summary_csv %||% "learner_cv_risk_summary.csv")
      }
    }
  }
  
  if (!is.null(tmle_fit) && !is.null(tmle_fit$sl_log) && isTRUE(cfg$diagnostics$save_csvs)) {
    outer_validation <- make_outer_validation_summary(tmle_fit$sl_log, tmle_fit)
    if (nrow(outer_validation))
      write_diag_csv(outer_validation, cfg, out_dir,
                     cfg$diagnostics$nuisance_outer_validation_csv %||% "nuisance_outer_validation_summary.csv")
  }
  
  # ---- Per-fold plug-in ATE diagnostics ------------------------------------
  if (!is.null(tmle_fit)) {
    folds <- sort(unique(tmle_fit$outer_fold))
    fold_ate <- do.call(rbind, lapply(folds, function(vv) {
      ii <- tmle_fit$outer_fold == vv
      ww <- w[ii]
      psi <- sum(ww * (tmle_fit$Qstar1W_orig[ii] - tmle_fit$Qstar0W_orig[ii]), na.rm = TRUE) / sum(ww, na.rm = TRUE)
      data.frame(fold = vv, n = sum(ii), n_treated = sum(A[ii] == 1L), n_eff = kish_eff_n(ww), plugin_ate = psi)
    }))
    if (isTRUE(cfg$diagnostics$save_csvs)) {
      write_diag_csv(fold_ate, cfg, out_dir, cfg$diagnostics$per_fold_ate_csv %||% "per_fold_ate_diagnostics.csv")
    }
  }
  
  # ---- ATT-specific diagnostics --------------------------------------------
  # All computed from the canonical per-row ATT components saved by the TMLE
  # routine (att_components), so every number is consistent with the headline
  # ATT and its EIF SE. ac$D_att is the efficient influence function; the
  # numerator of psi_att is (A*att_summand + att_resid); psi_att normalizes by
  # sum(w_norm*A). Restricting any of these to a subset and renormalizing gives
  # the subset's one-step ATT.
  if (!is.null(tmle_fit) && !is.null(tmle_fit$att_components)) {
    ac  <- tmle_fit$att_components
    Aa  <- ac$A; wn <- ac$w_norm; of <- ac$outer_fold; cl <- ac$cluster
    num <- Aa * ac$att_summand + ac$att_resid    # per-row numerator of psi_att
    den_all <- sum(wn * Aa)                        # denominator = weighted treated count
    
    # Helper: one-step ATT on an arbitrary row-subset (logical or index vector).
    att_on_subset <- function(keep) {
      d <- sum(wn[keep] * Aa[keep])
      if (!is.finite(d) || d <= 0) return(NA_real_)
      sum(wn[keep] * num[keep]) / d
    }
    
    # (1) Per-fold ATT diagnostics ------------------------------------------
    folds_a <- sort(unique(of))
    # for a binary outcome, log per-fold treated/control event counts
    # among OBSERVED rows (delta_Y == 1), so sparse event cells are visible
    # before a fold is trusted. Columns are NA for non-binary outcomes.
    yraw_a <- ac$Y_raw; dobs_a <- ac$delta_Y
    is_bin_out <- any(dobs_a == 1L, na.rm = TRUE) &&
      all(yraw_a[is.finite(yraw_a) & dobs_a == 1L] %in% c(0, 1))
    att_per_fold <- do.call(rbind, lapply(folds_a, function(vv) {
      ii <- of == vv
      data.frame(
        fold = vv,
        n = sum(ii),
        n_treated = sum(Aa[ii] == 1L),
        n_control = sum(Aa[ii] == 0L),
        ess_treated = kish_eff_n(ac$weights[ii][Aa[ii] == 1L]),
        att_fold = att_on_subset(which(ii)),
        n_treated_obs = sum(ii & Aa == 1L & dobs_a == 1L, na.rm = TRUE),
        n_control_obs = sum(ii & Aa == 0L & dobs_a == 1L, na.rm = TRUE),
        n_treated_event = if (is_bin_out) sum(ii & Aa == 1L & dobs_a == 1L & yraw_a == 1, na.rm = TRUE) else NA_integer_,
        n_treated_nonevent = if (is_bin_out) sum(ii & Aa == 1L & dobs_a == 1L & yraw_a == 0, na.rm = TRUE) else NA_integer_,
        n_control_event = if (is_bin_out) sum(ii & Aa == 0L & dobs_a == 1L & yraw_a == 1, na.rm = TRUE) else NA_integer_,
        n_control_nonevent = if (is_bin_out) sum(ii & Aa == 0L & dobs_a == 1L & yraw_a == 0, na.rm = TRUE) else NA_integer_,
        stringsAsFactors = FALSE)
    }))
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(att_per_fold, cfg, out_dir,
                     cfg$diagnostics$att_per_fold_csv %||% "att_per_fold_diagnostics.csv")
    
    # (2) Per-cluster ATT influence (all clusters) --------------------------
    # cl_eic_att[k] = sum over rows in cluster k of (w_norm * D_att); the ATT
    # SE is built from these. Report each cluster's contribution and its
    # leave-one-cluster-out delta (linear approximation via the EIF sum).
    cl_names <- names(ac$cl_eic_att)
    cl_contrib <- as.numeric(ac$cl_eic_att)
    # Exact leave-one-out ATT for each cluster (drop the cluster, renormalize).
    loo_one <- vapply(cl_names, function(cn) att_on_subset(cl != cn), numeric(1))
    att_cl_all <- data.frame(
      cluster = cl_names,
      n_rows = as.integer(tapply(rep(1L, length(cl)), cl, sum)[cl_names]),
      n_treated = as.integer(tapply(Aa, cl, sum)[cl_names]),
      eic_contribution = cl_contrib,
      abs_eic_contribution = abs(cl_contrib),
      att_leave_this_cluster_out = loo_one,
      delta_from_full = loo_one - ac$psi_att,
      stringsAsFactors = FALSE)
    att_cl_all <- att_cl_all[order(-att_cl_all$abs_eic_contribution), , drop = FALSE]
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(att_cl_all, cfg, out_dir,
                     cfg$diagnostics$att_cluster_influence_all_csv %||% "att_cluster_influence_all.csv")
    
    # (2b) Inference robustness diagnostics (finite-sample, no nuisance refit) ----
    # The primary interval is the REGION-stratified, PSUSCID-clustered,
    # with-replacement survey-design EIF interval saved by the estimator.
    # G* is reported only as an influence-concentration diagnostic. The LOCO
    # and multiplier calculations hold all fitted nuisances fixed and therefore
    # are supplemental stability diagnostics rather than full-pipeline resampling.
    Sg <- cl_contrib
    n_rows_att <- length(cl)
    G_cl <- length(Sg)
    sumS2 <- sum(Sg^2); sumS4 <- sum(Sg^4)
    G_star <- if (is.finite(sumS4) && sumS4 > 0) (sumS2^2) / sumS4 else NA_real_
    se_analytic <- ac$att_se
    lo <- loo_one[is.finite(loo_one)]
    Gj <- length(lo)
    se_loco <- if (Gj > 1L) sqrt((Gj - 1) / Gj * sum((lo - mean(lo))^2)) else NA_real_
    Bboot <- 2000L
    boot <- with_local_seed(seed_for(cfg, 424242L),
                            vapply(seq_len(Bboot), function(b) {
                              xi <- sample(c(-1, 1), G_cl, replace = TRUE)
                              ac$psi_att + sum(xi * Sg) / n_rows_att
                            }, numeric(1)))
    se_boot <- stats::sd(boot)
    boot_ci <- stats::quantile(boot, c(0.025, 0.975), names = FALSE, type = 7)
    s2sorted <- sort(Sg^2, decreasing = TRUE)
    share_k <- function(k) if (is.finite(sumS2) && sumS2 > 0)
      sum(s2sorted[seq_len(min(k, G_cl))]) / sumS2 else NA_real_
    gstar_df <- if (is.finite(G_star) && G_star > 1) G_star - 1 else NA_real_
    gstar_tcrit <- if (is.finite(gstar_df)) stats::qt(0.975, df = gstar_df) else NA_real_
    gstar_ci <- if (is.finite(gstar_tcrit)) ac$psi_att + c(-1, 1) * gstar_tcrit * se_analytic else c(NA_real_, NA_real_)
    gstar_p <- if (is.finite(gstar_df) && is.finite(se_analytic) && se_analytic > 0)
      2 * stats::pt(-abs(ac$psi_att / se_analytic), df = gstar_df) else NA_real_
    att_inf <- data.frame(
      psi_att = ac$psi_att,
      n_rows = n_rows_att,
      G_nominal = G_cl,
      G_star_influence_concentration = G_star,
      top1_variance_share = share_k(1L),
      top5_variance_share = share_k(5L),
      top10_variance_share = share_k(10L),
      primary_inference_method = ac$inference_method,
      primary_df = ac$inference_df,
      primary_se = se_analytic,
      primary_ci_lower = ac$inference_ci[1L],
      primary_ci_upper = ac$inference_ci[2L],
      primary_p = ac$inference_p,
      gstar_df_sensitivity = gstar_df,
      gstar_t_critical_sensitivity = gstar_tcrit,
      gstar_ci_lower_sensitivity = gstar_ci[1L],
      gstar_ci_upper_sensitivity = gstar_ci[2L],
      gstar_p_sensitivity = gstar_p,
      psu_only_se_sensitivity = ac$se_psu_only_sensitivity,
      psu_only_ci_lower_sensitivity = ac$ci_psu_only_sensitivity[1L],
      psu_only_ci_upper_sensitivity = ac$ci_psu_only_sensitivity[2L],
      psu_only_p_sensitivity = ac$p_psu_only_sensitivity,
      fixed_nuisance_loco_se = se_loco,
      fixed_nuisance_multiplier_se = se_boot,
      fixed_nuisance_multiplier_ci_lower = boot_ci[1L],
      fixed_nuisance_multiplier_ci_upper = boot_ci[2L],
      multiplier_reps = Bboot,
      stringsAsFactors = FALSE)
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(att_inf, cfg, out_dir, "att_inference_robustness.csv")
    
    # (3) Top influential clusters ------------------------------------------
    top_k_show <- min(10L, nrow(att_cl_all))
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(utils::head(att_cl_all, top_k_show), cfg, out_dir,
                     cfg$diagnostics$att_top_cluster_influence_csv %||% "top_att_cluster_influence.csv")
    
    # (4) Leave-top-k-clusters-out ATT --------------------------------------
    ranked_clusters <- att_cl_all$cluster   # already sorted by |contribution|
    kvec <- cfg$diagnostics$att_leaveout_top_k %||% c(1L, 3L, 5L)
    att_leaveout <- do.call(rbind, lapply(kvec, function(kk) {
      kk <- min(kk, length(ranked_clusters))
      drop_cl <- ranked_clusters[seq_len(kk)]
      keep <- !(cl %in% drop_cl)
      est <- att_on_subset(which(keep))
      data.frame(
        drop_top_abs_clusters = kk,
        dropped_clusters = paste(drop_cl, collapse = ";"),
        n_remaining = sum(keep),
        att_remaining = est,
        difference_from_full = est - ac$psi_att,
        stringsAsFactors = FALSE)
    }))
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(att_leaveout, cfg, out_dir,
                     cfg$diagnostics$att_cluster_influence_leaveout_csv %||% "att_cluster_influence_leaveout.csv")
    
    # (5) Estimator decomposition -------------------------------------------
    # psi_att = [ contrast_term + treated_resid_term - control_resid_term ] / den
    # where the three numerator pieces are the weighted sums. The control resid
    # term enters att_resid with a minus sign; report its signed contribution.
    contrast_term  <- sum(wn * Aa * ac$att_summand)
    treated_resid  <- sum(wn * (Aa * ac$resid_obs / ac$pi_AW))
    control_resid  <- sum(wn * ((1 - Aa) * (ac$gn / (1 - ac$gn)) * ac$resid_obs / ac$pi_AW))
    att_decomp <- data.frame(
      component = c("contrast_term_sum", "treated_residual_term_sum",
                    "control_residual_term_sum", "denominator_weighted_treated",
                    "contrast_term_per_treated", "treated_residual_per_treated",
                    "control_residual_per_treated", "psi_att_total"),
      value = c(contrast_term, treated_resid, control_resid, den_all,
                contrast_term / den_all, treated_resid / den_all,
                control_resid / den_all,
                (contrast_term + treated_resid - control_resid) / den_all),
      stringsAsFactors = FALSE)
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(att_decomp, cfg, out_dir,
                     cfg$diagnostics$att_estimator_decomposition_csv %||% "att_estimator_decomposition.csv")
    
    # (6) EIF diagnostics ----------------------------------------------------
    Dw <- wn * ac$D_att
    eif_sd_w <- sqrt(sum((Dw - mean(Dw))^2) / length(Dw))
    att_eif_diag <- data.frame(
      metric = c("psi_att", "att_se", "att_se_centered", "eif_weighted_mean",
                 "pi_set_to_one_wiring_check", "pi_set_to_one_wiring_gap",
                 "n_clusters", "small_sample_correction",
                 "eif_min", "eif_max", "eif_sd_unweighted",
                 "weighted_eif_sd", "max_abs_cluster_eic",
                 "sum_cluster_eic_sq"),
      value = c(ac$psi_att, ac$att_se, ac$att_se_centered %||% NA_real_, ac$eif_mean, ac$nocens,
                ac$nocens - ac$psi_att, ac$J_att, ac$fsc_att,
                min(ac$D_att), max(ac$D_att), stats::sd(ac$D_att),
                eif_sd_w, max(abs(ac$cl_eic_att)),
                sum(ac$cl_eic_att^2)),
      stringsAsFactors = FALSE)
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(att_eif_diag, cfg, out_dir,
                     cfg$diagnostics$att_eif_diagnostics_csv %||% "att_eif_diagnostics.csv")
    
    # (7) ATT control-weight ESS by fold ------------------------------------
    # Under the ATT, controls carry odds-weights g/(1-g) (times survey weight).
    # The Kish ESS of those weights among controls in each fold measures how
    # much independent information the reweighted control pool actually carries.
    att_ctrl_ess <- do.call(rbind, lapply(folds_a, function(vv) {
      ii <- of == vv & Aa == 0L
      ow <- (ac$gn[ii] / (1 - ac$gn[ii])) * ac$weights[ii]
      data.frame(
        fold = vv,
        n_control = sum(ii),
        control_oddsw_sum = sum(ow),
        control_oddsw_max = if (any(ii)) max(ow) else NA_real_,
        ess_control_attweighted = kish_eff_n(ow),
        stringsAsFactors = FALSE)
    }))
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(att_ctrl_ess, cfg, out_dir,
                     cfg$diagnostics$att_weighted_control_ess_by_fold_csv %||% "att_weighted_control_ess_by_fold.csv")
    
    # (8) Censoring-model positivity and calibration ---------------------
    # Report both the IPCW distribution and actual held-out calibration of
    # pi(A,W) against delta_Y. Decile rows use equal-count bins but weighted
    # predicted and observed means, while summary rows include weighted Brier
    # and log loss.
    pi_arm_diagnostics <- function(mask, label) {
      mask <- mask & ac$eligibility==1L
      if (!any(mask)) return(NULL)
      pim <- as.numeric(ac$pi_AW[mask])
      yy <- as.integer(ac$delta_Y[mask])
      ww <- normalize_positive_weights(ac$weights[mask], sum(mask), paste0("pi diagnostic ", label))
      if (!length(pim) || any(!is.finite(pim)) || any(!yy %in% c(0L, 1L)))
        stop("Censoring calibration received invalid held-out predictions or outcomes.", call. = FALSE)
      eps <- 1e-12
      pc <- pmin(pmax(pim, eps), 1 - eps)
      ipw <- 1 / pc
      wmean <- function(z) sum(ww * z) / sum(ww)
      summary_row <- data.frame(
        row_type = "summary", arm = label, bin = NA_integer_, n = length(pim),
        weight_sum = sum(ww), predicted_mean = wmean(pim),
        observed_rate = wmean(yy), brier = wmean((yy - pim)^2),
        log_loss = -wmean(yy * log(pc) + (1 - yy) * log(1 - pc)),
        pi_min = min(pim), pi_p01 = as.numeric(stats::quantile(pim, 0.01, names = FALSE, type = 8)),
        pi_median = stats::median(pim), pi_max = max(pim),
        ipcw_median = stats::median(ipw),
        ipcw_p99 = as.numeric(stats::quantile(ipw, 0.99, names = FALSE, type = 8)),
        ipcw_max = max(ipw), ipcw_frac_gt_10 = wmean(ipw > 10),
        ipcw_frac_gt_20 = wmean(ipw > 20), stringsAsFactors = FALSE)
      nb <- min(10L, length(pim))
      bins <- ceiling(rank(pim, ties.method = "first") * nb / length(pim))
      bin_rows <- do.call(rbind, lapply(seq_len(nb), function(bb) {
        ii <- bins == bb; wwb <- ww[ii]
        data.frame(
          row_type = "calibration_bin", arm = label, bin = bb, n = sum(ii),
          weight_sum = sum(wwb),
          predicted_mean = sum(wwb * pim[ii]) / sum(wwb),
          observed_rate = sum(wwb * yy[ii]) / sum(wwb),
          brier = NA_real_, log_loss = NA_real_,
          pi_min = min(pim[ii]), pi_p01 = NA_real_, pi_median = stats::median(pim[ii]),
          pi_max = max(pim[ii]), ipcw_median = NA_real_, ipcw_p99 = NA_real_,
          ipcw_max = NA_real_, ipcw_frac_gt_10 = NA_real_, ipcw_frac_gt_20 = NA_real_,
          stringsAsFactors = FALSE)
      }))
      rbind(summary_row, bin_rows)
    }
    att_pi_cal <- rbind(
      pi_arm_diagnostics(Aa == 1L, "treated"),
      pi_arm_diagnostics(Aa == 0L, "control"),
      pi_arm_diagnostics(rep(TRUE, length(Aa)), "all"))
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(att_pi_cal, cfg, out_dir,
                     cfg$diagnostics$att_pi_positivity_calibration_csv %||% "att_pi_positivity_calibration.csv")
    pi_contrast <- run_optional("pi_treatment_contrast", function() {
      assert_required_columns(
        ac, c("outer_fold", "weights", "pi_1W", "pi_0W"),
        "ATT components for pi treatment contrast")
      if (is.null(tmle_fit$pi_1W_raw) || is.null(tmle_fit$pi_0W_raw))
        stop("Pi treatment contrast requires raw counterfactual censoring predictions.",
             call. = FALSE)
      n_pi <- length(ac$outer_fold)
      pi_vectors <- list(
        weights = ac$weights, pi_1W = ac$pi_1W, pi_0W = ac$pi_0W,
        pi_1W_raw = tmle_fit$pi_1W_raw, pi_0W_raw = tmle_fit$pi_0W_raw)
      bad_lengths <- names(pi_vectors)[vapply(
        pi_vectors, length, integer(1)) != n_pi]
      bad_values <- names(pi_vectors)[vapply(
        pi_vectors, function(z) any(!is.finite(as.numeric(z))), logical(1))]
      if (length(bad_lengths) || length(bad_values))
        stop(paste0(
          "Pi treatment contrast received misaligned or nonfinite vectors. ",
          "Length failures: ", paste(bad_lengths, collapse = ", "),
          "; nonfinite failures: ", paste(bad_values, collapse = ", "), "."),
          call. = FALSE)
      folds_pi <- sort(unique(as.integer(ac$outer_fold)))
      if (!length(folds_pi) || any(!is.finite(folds_pi)))
        stop("Pi treatment contrast found no valid outer-fold identifiers.",
             call. = FALSE)
      pi_contrast_rows <- do.call(rbind, lapply(folds_pi, function(vv) {
        ii <- ac$outer_fold == vv
        ww <- normalize_positive_weights(
          ac$weights[ii], sum(ii), paste0("pi contrast fold ", vv))
        d_raw <- tmle_fit$pi_1W_raw[ii] - tmle_fit$pi_0W_raw[ii]
        d_clip <- ac$pi_1W[ii] - ac$pi_0W[ii]
        data.frame(
          scope = "fold", fold = vv, n = sum(ii),
          weighted_mean_raw = sum(ww * d_raw) / sum(ww),
          mean_abs_raw = mean(abs(d_raw)), max_abs_raw = max(abs(d_raw)),
          fraction_abs_raw_gt_tol = mean(
            abs(d_raw) > (cfg$diagnostics$pi_treatment_invariance_tolerance %||% 1e-10)),
          weighted_mean_clipped = sum(ww * d_clip) / sum(ww),
          mean_abs_clipped = mean(abs(d_clip)),
          max_abs_clipped = max(abs(d_clip)),
          stringsAsFactors = FALSE)
      }))
      if (!is.data.frame(pi_contrast_rows) || nrow(pi_contrast_rows) != length(folds_pi))
        stop("Pi treatment contrast failed to produce one row per outer fold.",
             call. = FALSE)
      ww_all <- normalize_positive_weights(
        ac$weights, length(ac$weights), "pi contrast overall")
      d_raw_all <- tmle_fit$pi_1W_raw - tmle_fit$pi_0W_raw
      d_clip_all <- ac$pi_1W - ac$pi_0W
      out <- rbind(
        pi_contrast_rows,
        data.frame(
          scope = "overall", fold = NA_integer_, n = length(d_raw_all),
          weighted_mean_raw = sum(ww_all * d_raw_all) / sum(ww_all),
          mean_abs_raw = mean(abs(d_raw_all)),
          max_abs_raw = max(abs(d_raw_all)),
          fraction_abs_raw_gt_tol = mean(
            abs(d_raw_all) > (cfg$diagnostics$pi_treatment_invariance_tolerance %||% 1e-10)),
          weighted_mean_clipped = sum(ww_all * d_clip_all) / sum(ww_all),
          mean_abs_clipped = mean(abs(d_clip_all)),
          max_abs_clipped = max(abs(d_clip_all)),
          stringsAsFactors = FALSE))
      if (max(abs(d_raw_all)) <
          (cfg$diagnostics$pi_treatment_invariance_tolerance %||% 1e-10))
        message(paste0(
          "WARNING: The fitted censoring model is invariant to A to numerical ",
          "tolerance; review pi_treatment_contrast.csv."))
      if (isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(
          out, cfg, out_dir,
          cfg$diagnostics$pi_treatment_contrast_csv %||%
            "pi_treatment_contrast.csv")
      out
    })
    
    # (9) Joint g/pi clipping sensitivity ----------------------------------
    # Reuses the same raw held-out nuisance predictions and Q fits, then
    # re-clips, re-targets both ATT components, and recomputes the EIF. This
    # isolates sensitivity to the positivity bound without rerunning screening
    # or SuperLearner and is therefore fast and directly interpretable.
    # Fail loudly if the sweep cannot re-target or if the configured row does
    # not reproduce the headline ATT. A silent/empty positivity sensitivity
    # would be misleading in a production diagnostics package.
    clip_sens <- build_att_g_pi_clip_sensitivity(tmle_fit, cfg)
    if (nrow(clip_sens) > 0L && isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(clip_sens, cfg, out_dir,
                     cfg$diagnostics$att_g_pi_clip_sensitivity_csv %||% "att_g_pi_clip_sensitivity.csv")
    
    # subgroup ATTs from the same fit (re-targeting only).
    run_optional("subgroup ATTs", function() {
      sg_tab <- build_att_subgroup_effects(tmle_fit, cfg, main_df)
      if (nrow(sg_tab) > 0L && isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(sg_tab, cfg, out_dir, cfg$diagnostics$att_subgroups_csv %||% "att_subgroups.csv")
      sg_tab
    })
    
    run_optional("structural-zero pi audit", function() {
      sz_audit <- build_structural_zero_pi_audit(tmle_fit, cfg)
      if (nrow(sz_audit) > 0L && isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(sz_audit, cfg, out_dir,
                       cfg$diagnostics$att_structural_zero_pi_audit_csv %||%
                         "att_structural_zero_pi_audit.csv")
    })
    
    # (10) Tail-perturbation diagnostic (NO nuisance refit) ------------------
    # The headline uses one canonical outcome capped at the configured primary
    # bound (fixed for hours; quantile for earnings) in Q, targeting and the EIF.
    # This inexpensive diagnostic
    # perturbs only the residual outcome cap while holding the fitted nuisance
    # functions and targeted contrast fixed. It is therefore explicitly NOT a
    # full alternative-estimand analysis. The curated sensitivity runner below
    # performs full refits at q0.990 and q1.000.
    if (identical(tmle_fit$outcome_type, "continuous")) {
      qs <- cfg$diagnostics$att_outcome_bound_quantiles %||% c(0.95, 0.975, 0.98, 0.99, 0.995)
      fixed_primary_cap <- identical(cfg$outcome$family, "HoursWorked")
      primary_q <- if (fixed_primary_cap) NA_real_ else
        as.numeric(cfg$outcome$continuous_upper_quantile %||% NA_real_)
      if (is.finite(primary_q)) qs <- qs[abs(qs - primary_q) > 1e-12]
      obs_mask <- ac$delta_Y == 1L & is.finite(ac$Y_raw)
      y_obs_vals <- ac$Y_raw[obs_mask]
      y_obs_weights <- ac$weights[obs_mask]
      att_bound_q <- do.call(rbind, lapply(qs, function(q) {
        cap <- compute_continuous_cap(y_obs_vals, y_obs_weights, q, cfg)
        y_w <- ac$Y_bounded_orig
        y_w[obs_mask] <- pmin(ac$Y_raw[obs_mask], cap)
        eligible <- (ac$eligibility %||% rep(1L,length(Aa)))==1L
        delta_y <- ifelse(obs_mask & eligible,y_w-ac$Y_bounded_orig,0)
        aresid_w <- ac$att_resid+(Aa-(1-Aa)*ac$gn/(1-ac$gn))*delta_y/ac$pi_AW
        psi_w <- sum(wn * (Aa * ac$att_summand + aresid_w)) / den_all
        data.frame(
          scenario = "fixed_nuisance_quantile_perturbation",
          cap_probability = q,
          cap_weighted = isTRUE(cfg$outcome$continuous_cap_weighted %||% TRUE),
          cap_quantile_rule = cfg$outcome$continuous_cap_qrule %||% "hf8",
          outcome_cap = cap,
          att_estimate = psi_w,
          difference_from_headline = psi_w - ac$psi_att,
          stringsAsFactors = FALSE)
      }))
      att_bound_ref <- data.frame(
        scenario = "primary",
        cap_probability = primary_q,
        cap_weighted = if (fixed_primary_cap) FALSE else
          isTRUE(cfg$outcome$continuous_cap_weighted %||% TRUE),
        cap_quantile_rule = if (fixed_primary_cap) "fixed" else
          cfg$outcome$continuous_cap_qrule %||% "hf8",
        outcome_cap = tmle_fit$result$cap_value[1L],
        att_estimate = ac$psi_att,
        difference_from_headline = 0,
        stringsAsFactors = FALSE)
      att_bound <- rbind(att_bound_ref, att_bound_q)
      if (isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(att_bound, cfg, out_dir,
                       cfg$diagnostics$att_outcome_bound_sensitivity_csv %||% "att_tail_perturbation_diagnostic.csv")
    } else {
      msg("  [diag] Outcome-bound sensitivity skipped (binary outcome).", cfg = cfg)
    }
    
    msg("  [diag] ATT-specific diagnostics written (per-fold, cluster influence, leave-out, decomposition, EIF, control ESS, pi calibration, g/pi clip sweep, tail perturbation).", cfg = cfg)
  }
  
  # ---- Run manifest --------------------------------------------------------
  # One per-outcome, per-fold design-verification table: did each fold respect
  # the cap, keep adequate support, and did the run pass its global ATT checks.
  if (!is.null(tmle_fit) && !is.null(tmle_fit$run_manifest)) {
    man <- tmle_fit$run_manifest
    ac2 <- tmle_fit$att_components
    man$att_estimate        <- if (!is.null(ac2)) ac2$psi_att else NA_real_
    man$att_se              <- if (!is.null(ac2)) ac2$att_se else NA_real_
    man$att_mu1 <- if (!is.null(ac2)) ac2$mu1_att else NA_real_
    man$att_mu0 <- if (!is.null(ac2)) ac2$mu0_att else NA_real_
    man$mu1_earnings_depressed <- if (!is.null(ac2) && identical(cfg$outcome$family, "Compensation")) ac2$mu1_att else NA_real_
    man$mu0_earnings_no_depression <- if (!is.null(ac2) && identical(cfg$outcome$family, "Compensation")) ac2$mu0_att else NA_real_
    man$pct_depression_effect <- if (!is.null(ac2)) ac2$pct_depression_effect else NA_real_
    man$pct_prevention_gain <- if (!is.null(ac2)) ac2$pct_prevention_gain else NA_real_
    man$att_target_score_mu1 <- if (!is.null(ac2)) ac2$target_score_mu1 else NA_real_
    man$att_target_score_mu0 <- if (!is.null(ac2)) ac2$target_score_mu0 else NA_real_
    man$att_eif_weighted_mean <- if (!is.null(ac2)) ac2$eif_mean else NA_real_
    man$att_eif_weighted_mean_scaled <- if (!is.null(ac2)) ac2$eif_mean_scaled else NA_real_
    man$att_centering_tolerance_scaled <- if (!is.null(ac2)) ac2$center_tol_scaled else NA_real_
    man$att_centering_pass <- if (!is.null(ac2))
      is.finite(ac2$eif_mean_scaled) && abs(ac2$eif_mean_scaled) <= ac2$center_tol_scaled else NA
    man$att_pi_set_to_one_wiring_gap <- if (!is.null(ac2)) ac2$nocens - ac2$psi_att else NA_real_
    man$outcome_var <- cfg$analysis$outcome_var
    if (isTRUE(cfg$diagnostics$save_csvs))
      write_diag_csv(man, cfg, out_dir, cfg$diagnostics$run_manifest_csv %||% "run_manifest.csv")
    msg("  [diag] Run manifest written (per-fold cap/support + global ATT checks).", cfg = cfg)
  }
  
  # ---- Balance diagnostics and Love plots ----------------------------------
  if (!is.null(tmle_fit)) {
    msg("  [diag] Computing numeric and categorical balance diagnostics...", cfg = cfg)
    love_plot_excluded_vars <- derive_love_plot_exclusions(tmle_fit, cfg)
    if (length(love_plot_excluded_vars))
      msg(sprintf("  [diag] Excluding %d variables rejected as too-missing in every fold from love-plot figures; full CSV audits retain them.",
                  length(love_plot_excluded_vars)), cfg = cfg)
    # ATT weights from the bounded cross-fitted propensity the estimator
    # used (treated: survey weight; controls: survey weight x g/(1-g)), so the figure shows
    # balance for the reported estimand (previously ATE inverse-probability weights).
    att_w <- ifelse(A == 1L, 1, tmle_fit$gn / (1 - tmle_fit$gn))
    treat_post_w <- w * att_w
    balance_priority <- unique(c(
      get_mandatory_W(cfg),   # the whole forced set, not only the Wave I total
      unlist(tmle_fit$selected_by_fold %||% list(), use.names = FALSE)))
    # love-plot sparsity threshold and the set adjusted for in any fold.
    love_min_ess <- as.numeric(cfg$diagnostics$love_plot_min_ess %||% 30)
    kept_any <- tmle_fit$kept_by_fold
    if (is.null(kept_any) || !length(unlist(kept_any))) kept_any <- tmle_fit$selected_by_fold
    adjusted_any <- unique(c(get_mandatory_W(cfg), unlist(kept_any %||% list(), use.names = FALSE)))
    annotate_love <- function(tab) annotate_balance_for_love_plot(
      tab, love_plot_excluded_vars, min_ess = love_min_ess, adjusted_vars = adjusted_any)
    bal_A <- make_balance_table(main_df, cfg, A, treat_post_w, "A=1_vs_A=0",
                                priority_vars = balance_priority)
    record_balance_scan(bal_A, "A=1_vs_A=0", nrow(main_df))
    bal_A <- annotate_love(bal_A)
    if (isTRUE(cfg$diagnostics$save_csvs)) {
      write_diag_csv(suppress_small_counts(bal_A, c("n_observed_group1", "n_observed_group0"), cfg),
                     cfg, out_dir, cfg$diagnostics$balance_treatment_csv %||% "balance_treatment_loveplot_data.csv")
      lev_A <- attr(bal_A, "factor_level_balance")
      if (!is.null(lev_A) && nrow(lev_A))
        write_diag_csv(lev_A, cfg, out_dir,
                       cfg$diagnostics$balance_factor_levels_treatment_csv %||% "balance_factor_levels_treatment.csv")
    }
    if (isTRUE(cfg$diagnostics$save_plots) && nrow(bal_A) > 0L) {
      plot_love(bal_A, build_unique_diag_path(cfg, out_dir, "love_plot_treatment.png"), "Treatment balance (ATT): before vs after ATT weighting", n_top = cfg$diagnostics$max_love_plot_variables %||% 30L)
    }
    # treatment balance recomputed on the OVERLAP-TRIMMED sample (rows
    # with g in the trim band). This is the balance for the trimmed/ATT
    # headline estimand; extreme-weight rows from the no-overlap region are
    # removed, so rare-indicator imbalance (CUBAN/DISABLE-type) should be far
    # better behaved than on the full sample. This is the plot to report.
    if (isTRUE(cfg$diagnostics$balance_on_trimmed %||% TRUE) &&
        isTRUE(cfg$final_tmle$trim_enable %||% FALSE)) {
      tlo <- cfg$final_tmle$trim_g_lower %||% 0.05
      thi <- cfg$final_tmle$trim_g_upper %||% 0.95
      keep_bal <- tmle_fit$gn >= tlo & tmle_fit$gn <= thi
      n_keep_bal <- sum(keep_bal)
      if (n_keep_bal >= 2L && length(unique(A[keep_bal])) == 2L) {
        bal_A_trim <- make_balance_table(
          main_df[keep_bal, , drop = FALSE], cfg,
          A[keep_bal], treat_post_w[keep_bal], "A=1_vs_A=0_trimmed",
          priority_vars = balance_priority)
        record_balance_scan(bal_A_trim, "A=1_vs_A=0_trimmed", n_keep_bal)
        bal_A_trim <- annotate_love(bal_A_trim)
        msg(sprintf("  [diag] Trimmed-sample treatment balance on %d of %d rows (g in [%.2f, %.2f]).",
                    n_keep_bal, length(A), tlo, thi), cfg = cfg)
        if (isTRUE(cfg$diagnostics$save_csvs)) {
          write_diag_csv(suppress_small_counts(bal_A_trim, c("n_observed_group1", "n_observed_group0"), cfg),
                         cfg, out_dir,
                         cfg$diagnostics$balance_treatment_trimmed_csv %||% "balance_treatment_trimmed_loveplot_data.csv")
          lev_trim <- attr(bal_A_trim, "factor_level_balance")
          if (!is.null(lev_trim) && nrow(lev_trim))
            write_diag_csv(lev_trim, cfg, out_dir,
                           cfg$diagnostics$balance_factor_levels_trimmed_csv %||% "balance_factor_levels_treatment_trimmed.csv")
        }
        if (isTRUE(cfg$diagnostics$save_plots) && nrow(bal_A_trim) > 0L) {
          plot_love(bal_A_trim,
                    build_unique_diag_path(cfg, out_dir, "love_plot_treatment_trimmed.png"),
                    "Treatment balance (overlap-trimmed, ATT weights): before vs after weighting",
                    n_top = cfg$diagnostics$max_love_plot_variables %||% 30L)
        }
      } else {
        msg("  [diag] Trimmed-sample balance skipped: too few rows or no treatment variation in band.", cfg = cfg)
      }
    }
    # ATT-WEIGHTED balance -- the balance for the ATT headline estimand.
    # Under the ATT, treated units keep weight 1 and controls are reweighted by
    # the odds g/(1-g) to resemble the treated covariate distribution. This is
    # the correct balance diagnostic when the ATT is primary (distinct from the
    # full-sample ATE balance and the trimmed balance above). Survey weights are
    # carried through. Controls with g near 1 receive large odds weights; the
    # control-weight extremes are reported separately below as a positivity-style
    # diagnostic for the ATT.
    if (isTRUE(cfg$diagnostics$balance_att %||% TRUE)) {
      att_bal_w <- w * ifelse(A == 1L, 1, tmle_fit$gn / pmax(1 - tmle_fit$gn, 1e-6))
      if (length(unique(A)) == 2L) {
        bal_A_att <- make_balance_table(main_df, cfg, A, att_bal_w, "A=1_vs_A=0_ATT",
                                        priority_vars = balance_priority,
                                        sd_denominator = cfg$diagnostics$balance_sd_denominator %||% "group1")   
        record_balance_scan(bal_A_att, "A=1_vs_A=0_ATT", nrow(main_df))
        bal_A_att <- annotate_love(bal_A_att)
        # the table pools the five outer folds (each respondent weighted
        # by the propensity model that never saw them, as in the estimator). The adjustment
        # set differs by fold, so record how many folds adjusted for each variable.
        bal_A_att$forced <- bal_A_att$variable %in% get_mandatory_W(cfg)
        sf <- tmle_fit$selection_frequency
        if (!is.null(sf) && nrow(sf)) {
          jj <- match(bal_A_att$variable, sf$variable)
          zero_na <- function(z) replace(z, is.na(z), 0L)
          if (!is.null(sf[["n_folds_selected"]]))
            bal_A_att$n_folds_selected <- zero_na(sf$n_folds_selected[jj])
          bal_A_att$n_folds_in_final_design <- zero_na(sf$n_folds_in_final_design[jj])
          bal_A_att$n_folds <- sf$n_folds[1L]
        }
        msg("  [diag] ATT-weighted treatment balance computed (treated w=1, controls w=g/(1-g)).", cfg = cfg)
        if (isTRUE(cfg$diagnostics$save_csvs)) {
          write_diag_csv(suppress_small_counts(bal_A_att, c("n_observed_group1", "n_observed_group0"), cfg),
                         cfg, out_dir,
                         cfg$diagnostics$balance_treatment_att_csv %||% "balance_treatment_att_loveplot_data.csv")
          all_att <- attr(bal_A_att, "all_candidate_balance_scan")
          if (!is.null(all_att) && nrow(all_att)) write_diag_csv(all_att, cfg, out_dir,
                                                                 cfg$diagnostics$balance_treatment_att_all_candidates_csv %||% "balance_treatment_att_all_candidates.csv")
          lev_att <- attr(bal_A_att, "factor_level_balance")
          if (!is.null(lev_att) && nrow(lev_att))
            write_diag_csv(lev_att, cfg, out_dir,
                           cfg$diagnostics$balance_factor_levels_att_csv %||% "balance_factor_levels_treatment_att.csv")
        }
        core_bal <- build_protected_h1fs_balance(main_df, cfg, A, w, att_bal_w)
        if (nrow(core_bal) > 0L) {
          if (isTRUE(cfg$diagnostics$save_csvs))
            write_diag_csv(core_bal, cfg, out_dir,
                           cfg$diagnostics$core_balance_csv %||% "protected_h1fs_att_balance.csv")
          if (any(core_bal$exceeds_0_10, na.rm = TRUE))
            warning(sprintf("%d of %d baseline-depression measures have post-ATT value/missingness |SMD| > 0.10; inspect the fixed-variable balance audit.",
                            sum(core_bal$exceeds_0_10, na.rm = TRUE), nrow(core_bal)), call. = FALSE)
        }
        if (isTRUE(cfg$diagnostics$save_plots) && nrow(bal_A_att) > 0L) {
          plot_love(bal_A_att,
                    build_unique_diag_path(cfg, out_dir, "love_plot_treatment_att.png"),
                    "Treatment balance (ATT-weighted): pre vs post weighting",
                    n_top = cfg$diagnostics$max_love_plot_variables %||% 30L)
        }
        # forced-set means by arm and the most imbalanced screen-selected
        # variables, each with a love plot. Descriptive; an error is logged and skipped.
        tryCatch(write_att_means_outputs(main_df, cfg, tmle_fit, A, w, att_bal_w, out_dir),
                 error = function(e) msg(sprintf("  [diag] ATT means tables skipped: %s", conditionMessage(e)), cfg = cfg))
      }
      # ATT positivity / control-weight diagnostic: distribution of the control
      # odds weights g/(1-g) and the propensity among the treated. The ATT only
      # needs treated units to have comparable controls; extreme control weights
      # (g near 1) are the ATT-specific positivity concern.
      ctrl_odds <- (tmle_fit$gn / pmax(1 - tmle_fit$gn, 1e-6))[A == 0L]
      g_treated <- tmle_fit$gn[A == 1L]
      att_pos <- data.frame(
        metric = c("n_treated", "n_control",
                   "g_treated_min", "g_treated_median", "g_treated_max",
                   "control_oddsw_median", "control_oddsw_p95",
                   "control_oddsw_p99", "control_oddsw_max",
                   "control_oddsw_frac_gt_10", "control_oddsw_frac_gt_50"),
        value = c(sum(A == 1L), sum(A == 0L),
                  min(g_treated), stats::median(g_treated), max(g_treated),
                  stats::median(ctrl_odds),
                  stats::quantile(ctrl_odds, 0.95, names = FALSE, type = 8),
                  stats::quantile(ctrl_odds, 0.99, names = FALSE, type = 8),
                  max(ctrl_odds),
                  mean(ctrl_odds > 10), mean(ctrl_odds > 50)),
        stringsAsFactors = FALSE)
      # how concentrated the ATT control weights (survey x odds) are.
      cw <- (w * tmle_fit$gn / pmax(1 - tmle_fit$gn, 1e-6))[A == 0L]
      cw_sorted <- sort(cw, decreasing = TRUE)
      att_pos <- rbind(att_pos, data.frame(
        metric = c("control_att_weight_ess", "control_att_weight_share_top1pct",
                   "control_att_weight_share_top10"),
        value = c(kish_eff_n(cw),
                  sum(cw_sorted[seq_len(max(1L, ceiling(0.01 * length(cw))))]) / sum(cw),
                  sum(cw_sorted[seq_len(min(10L, length(cw)))]) / sum(cw)),
        stringsAsFactors = FALSE))
      msg(sprintf("  [diag] ATT control odds-weights: median %.2f, p99 %.2f, max %.2f; %.1f%% exceed 10.",
                  stats::median(ctrl_odds), stats::quantile(ctrl_odds, 0.99, names = FALSE, type = 8),
                  max(ctrl_odds), 100 * mean(ctrl_odds > 10)), cfg = cfg)
      if (isTRUE(cfg$diagnostics$save_csvs)) {
        write_diag_csv(att_pos, cfg, out_dir,
                       cfg$diagnostics$att_positivity_csv %||% "att_positivity_control_weights.csv")
      }
    }
    # one row per outer fold, each checked on its own adjustment set.
    run_optional("ATT balance by outer fold", function() {
      bfold <- build_att_balance_by_fold(tmle_fit, cfg, main_df)
      if (nrow(bfold) > 0L && isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(bfold, cfg, out_dir, cfg$diagnostics$att_balance_by_fold_csv %||% "att_balance_by_fold.csv")
      bfold
    })
    # most imbalanced candidates after weighting that no model adjusted for.
    if (exists("bal_A_att", inherits = FALSE)) run_optional("ATT imbalance among unadjusted candidates", function() {
      un <- build_att_unselected_imbalance(bal_A_att, tmle_fit, cfg)
      if (nrow(un) > 0L && isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(un, cfg, out_dir, cfg$diagnostics$att_unselected_imbalance_csv %||% "att_balance_unselected_top.csv")
      un
    })
    # exportable binned distributions, and plots drawn from them.
    run_optional("ATT overlap bins", function() {
      bins <- build_att_overlap_bins(tmle_fit, cfg, main_df)
      if (nrow(bins) > 0L) {
        if (isTRUE(cfg$diagnostics$save_csvs))
          write_diag_csv(bins, cfg, out_dir, cfg$diagnostics$overlap_bins_csv %||% "att_overlap_bins.csv")
        if (isTRUE(cfg$diagnostics$save_plots))
          plot_att_overlap_bins(bins, build_unique_diag_path(cfg, out_dir,
            cfg$diagnostics$overlap_bins_pdf %||% "att_overlap_plots.pdf"))
      }
      bins
    })
    # balance within subgroups; overlap by Wave I CES-D band.
    run_optional("ATT balance within subgroups", function() {
      sgb <- build_att_subgroup_balance(tmle_fit, cfg, main_df)
      if (nrow(sgb) > 0L && isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(sgb, cfg, out_dir, cfg$diagnostics$att_subgroup_balance_csv %||% "att_subgroup_balance.csv")
      sgb
    })
    run_optional("ATT overlap by Wave I CES-D band", function() {
      ob <- build_att_overlap_by_band(tmle_fit, cfg, main_df)
      if (nrow(ob) > 0L && isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(ob, cfg, out_dir, cfg$diagnostics$overlap_by_band_csv %||% "att_overlap_by_wave1_cesd_band.csv")
      ob
    })
    # balance on nonlinear terms of the Wave I total.
    run_optional("ATT balance on nonlinear terms", function() {
      xt <- build_att_extra_term_balance(tmle_fit, cfg, main_df)
      if (nrow(xt) > 0L && isTRUE(cfg$diagnostics$save_csvs))
        write_diag_csv(xt, cfg, out_dir, cfg$diagnostics$balance_extra_terms_csv %||% "att_balance_nonlinear_terms.csv")
      xt
    })
    # response balance within the response-dependent group only (S = 1;
    # deaths, documented zeros and assigned military outcomes are known by rule and are not
    # response-weighted). Respondents weighted by w/pi (the stored, bounded response
    # probability) are compared with the whole response-dependent group weighted by w; if
    # the response model works the two should match. Stacked data: group 0 = every
    # response-dependent person, group 1 = the respondents among them. The "before" column of
    # make_balance_table() uses the survey weight of the stacked rows, so it compares
    # survey-weighted respondents with the survey-weighted group. Repeated within each arm,
    # since the ATT needs response to be ignorable within arms. No refitting.
    pi_for_delta <- pmin(pmax(tmle_fit$pi_AW, cfg$final_tmle$pi_lower), cfg$final_tmle$pi_upper)
    elig <- tmle_fit$eligibility
    resp_balance <- function(rd, label) {
      resp <- rd[delta_Y[rd] == 1L]
      if (length(resp) < 2L || length(resp) == length(rd)) {
        msg(sprintf("  [diag] %s: skipped (%d respondents among %d response-dependent).",
                    label, length(resp), length(rd)), cfg = cfg)
        return(NULL)
      }
      stack_df <- main_df[c(rd, resp), , drop = FALSE]
      rownames(stack_df) <- NULL
      grp <- c(rep(0L, length(rd)), rep(1L, length(resp)))
      wt <- c(w[rd], w[resp] / pi_for_delta[resp])
      bal <- make_balance_table(stack_df, cfg, grp, wt, label, priority_vars = balance_priority)
      record_balance_scan(bal, label, length(rd))
      bal <- annotate_love(bal)
      bal$n_response_dependent <- rep(length(rd), nrow(bal))
      bal$n_respondents <- rep(length(resp), nrow(bal))
      bal
    }
    write_resp_balance <- function(bal, csv_name, lev_name, png_name, title) {
      if (is.null(bal) || !nrow(bal)) return(invisible(NULL))
      if (isTRUE(cfg$diagnostics$save_csvs)) {
        write_diag_csv(suppress_small_counts(bal, c("n_observed_group1", "n_observed_group0"), cfg),
                       cfg, out_dir, csv_name)
        lev <- attr(bal, "factor_level_balance")
        if (!is.null(lev) && nrow(lev)) write_diag_csv(lev, cfg, out_dir, lev_name)
      }
      if (isTRUE(cfg$diagnostics$save_plots))
        plot_love(bal, build_unique_diag_path(cfg, out_dir, png_name), title,
                  n_top = cfg$diagnostics$max_love_plot_variables %||% 30L)
      invisible(NULL)
    }
    if (is.null(elig) || length(elig) != length(A)) {
      msg("  [diag] Response balance skipped: the fit carries no eligibility (S) vector.", cfg = cfg)
    } else {
      rd <- which(as.integer(elig) == 1L & is.finite(w) & is.finite(pi_for_delta))
      bal_D <- resp_balance(rd, "respondents_ipcw_vs_response_dependent")
      write_resp_balance(bal_D,
        cfg$diagnostics$balance_missingness_csv %||% "balance_missingness_loveplot_data.csv",
        cfg$diagnostics$balance_factor_levels_missingness_csv %||% "balance_factor_levels_missingness.csv",
        "love_plot_missingness.png",
        "Response balance: respondents (w/pi) vs all response-dependent (w)")
      if (isTRUE(cfg$diagnostics$response_balance_by_arm %||% TRUE)) {
        for (a in c(1L, 0L)) {
          bal_Da <- resp_balance(rd[A[rd] == a], sprintf("respondents_ipcw_vs_response_dependent_A%d", a))
          write_resp_balance(bal_Da,
            sprintf("balance_missingness_A%d_loveplot_data.csv", a),
            sprintf("balance_factor_levels_missingness_A%d.csv", a),
            sprintf("love_plot_missingness_A%d.png", a),
            sprintf("Response balance, %s arm: respondents (w/pi) vs all response-dependent (w)",
                    if (a == 1L) "exposed" else "comparison"))
        }
      }
    }
  }
  
  # ---- Positivity / overlap diagnostics ------------------------------------
  if (!is.null(tmle_fit)) {
    g <- tmle_fit$gn
    pos <- data.frame(
      metric = c("g<0.05", "g>0.95", "g<=g_lower", "g>=g_upper", "g*pi1<threshold", "(1-g)*pi0<threshold"),
      fraction = c(mean(g < 0.05), mean(g > 0.95), mean(g <= cfg$final_tmle$g_lower + 1e-12),
                   mean(g >= cfg$final_tmle$g_upper - 1e-12),
                   mean(g * tmle_fit$pi_1W < cfg$final_tmle$positivity_warning_threshold),
                   mean((1 - g) * tmle_fit$pi_0W < cfg$final_tmle$positivity_warning_threshold)),
      count = c(sum(g < 0.05), sum(g > 0.95), sum(g <= cfg$final_tmle$g_lower + 1e-12),
                sum(g >= cfg$final_tmle$g_upper - 1e-12),
                sum(g * tmle_fit$pi_1W < cfg$final_tmle$positivity_warning_threshold),
                sum((1 - g) * tmle_fit$pi_0W < cfg$final_tmle$positivity_warning_threshold)),
      stringsAsFactors = FALSE)
    if (isTRUE(cfg$diagnostics$save_csvs)) {
      write_diag_csv(suppress_small_counts(pos, "count", cfg), cfg, out_dir,
                     cfg$diagnostics$positivity_summary_csv %||% "positivity_summary.csv")
    }
    if (isTRUE(cfg$diagnostics[["propensity_overlap_by_arm"]] %||% TRUE)) {
      ac59 <- tmle_fit$att_components
      A59 <- as.integer(ac59$A); w59 <- as.numeric(ac59$weights)
      for (kind in c("raw","clipped")) {
        gg <- if (kind=="raw") tmle_fit$gn_raw else g
        if (length(gg)!=length(A59) || length(gg)!=length(w59)) stop("Misaligned propensity overlap inputs.")
        ob59 <- propensity_overlap_bins(gg,A59,w59,
          width=as.numeric(cfg$diagnostics[["propensity_overlap_bin_width"]] %||% .025),
          min_cell=as.integer(cfg$diagnostics[["att_means_min_cell"]] %||% 10L))
        if (nrow(ob59)) {
          ob59$probability_scale <- kind
          stem <- if (kind=="raw") cfg$diagnostics[["propensity_overlap_by_arm_csv"]] %||% "propensity_overlap_by_arm.csv" else "propensity_overlap_clipped.csv"
          if (isTRUE(cfg$diagnostics$save_csvs)) write_diag_csv(ob59,cfg,out_dir,stem)
          if (isTRUE(cfg$diagnostics$save_plots) && isTRUE(cfg$diagnostics$plot_propensity)) plot_propensity_overlap(ob59,
            build_unique_diag_path(cfg,out_dir,paste0("propensity_overlap_",kind,".png")))
        } else msg(paste("  [diagnostics] No disclosure-safe propensity bins:",kind),cfg=cfg)
      }
    }
  }

  # ---- Cluster-level influence diagnostics ---------------------------------
  if (!is.null(tmle_fit) && !is.null(tmle_fit$cluster_eic)) {
    ce <- tmle_fit$cluster_eic
    cl_names <- names(ce)
    cluster_chr <- as.character(cluster)
    cl_names_chr <- as.character(cl_names)
    cluster_summary <- data.frame(
      cluster = names(table(cluster_chr)),
      cluster_size = as.integer(table(cluster_chr)),
      treated_count = as.integer(tapply(A == 1L, cluster_chr, sum)),
      outcome_observed_count = as.integer(tapply(delta_Y == 1L, cluster_chr, sum)),
      weight_sum = as.numeric(tapply(w, cluster_chr, sum, na.rm = TRUE)),
      stringsAsFactors = FALSE)
    cl_diag <- data.frame(
      cluster = cl_names_chr,
      cluster_eic = as.numeric(ce),
      abs_cluster_eic = abs(as.numeric(ce)),
      stringsAsFactors = FALSE)
    cl_diag <- merge(cl_diag, cluster_summary, by = "cluster", all.x = TRUE, sort = FALSE)
    if (anyNA(cl_diag$cluster_size)) {
      bad <- cl_diag$cluster[is.na(cl_diag$cluster_size)]
      warning(sprintf("Cluster influence diagnostics: %d cluster(s) in cluster_eic were not found in the analytic data: %s",
                      length(bad), paste(head(bad, 10L), collapse = ", ")))
    }
    denom <- sum(cl_diag$cluster_eic^2)
    cl_diag$variance_share <- if (denom > 0) cl_diag$cluster_eic^2 / denom else NA_real_
    cl_diag <- cl_diag[order(-cl_diag$abs_cluster_eic), , drop = FALSE]
    if (isTRUE(cfg$diagnostics$save_csvs)) {
      write_diag_csv(head(cl_diag, 10L), cfg, out_dir, cfg$diagnostics$top_cluster_influence_csv %||% "top_cluster_influence.csv")
      write_diag_csv(cl_diag, cfg, out_dir, "cluster_influence_all.csv")
      if (!is.null(tmle_fit$D_orig) && !is.null(tmle_fit$weights)) {
        top_abs <- head(cl_diag$cluster, 5L)
        leave_rows <- do.call(rbind, lapply(c(1L, 3L, 5L), function(kdrop) {
          drop_cl <- head(top_abs, kdrop)
          keep <- !(as.character(cluster) %in% drop_cl)
          if (!any(keep)) return(NULL)
          ww <- tmle_fit$weights[keep]
          psi <- sum(ww * (tmle_fit$Qstar1W_orig[keep] - tmle_fit$Qstar0W_orig[keep]), na.rm = TRUE) / sum(ww, na.rm = TRUE)
          # Reference is the full-sample ATE (ate_tmle), since this leave-out
          # plug-in is computed over all remaining rows (untrimmed). Falls back
          # to estimate if ate_tmle is absent (older result objects).
          ref_full <- if (!is.null(tmle_fit$result$ate_tmle)) tmle_fit$result$ate_tmle[1] else tmle_fit$result$estimate[1]
          data.frame(drop_top_abs_clusters = kdrop, dropped_clusters = paste(drop_cl, collapse = ";"),
                     n_remaining = sum(keep), estimate_plugin_targeted_remaining = psi,
                     difference_from_full_ate = psi - ref_full,
                     stringsAsFactors = FALSE)
        }))
        if (!is.null(leave_rows) && nrow(leave_rows) > 0L)
          write_diag_csv(leave_rows, cfg, out_dir, cfg$diagnostics$cluster_influence_leaveout_csv %||% "cluster_influence_leaveout.csv")
      }
    }
    if (isTRUE(cfg$diagnostics$plot_qq_eic)) {
      plot_path <- build_unique_diag_path(cfg, out_dir, "cluster_eic_qq.png")
      png(plot_path, width = 900, height = 900, res = 150)
      par(mar = c(4, 4, 2, 1))
      qqnorm(tmle_fit$cluster_eic, main = "QQ plot: cluster-level EIC sums")
      qqline(tmle_fit$cluster_eic)
      dev.off()
    }
  }
  
  # ---- Overlap product plot -------------------------------------------------
  if (!is.null(tmle_fit) && isTRUE(cfg$diagnostics$plot_overlap_product)) {
    op1 <- tmle_fit$gn * tmle_fit$pi_1W
    op0 <- (1 - tmle_fit$gn) * tmle_fit$pi_0W
    thr <- cfg$final_tmle$positivity_warning_threshold
    plot_path <- build_unique_diag_path(cfg, out_dir, "overlap_product.png")
    png(plot_path, width = 1000, height = 700, res = 150)
    par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
    hist(op1, breaks = 30, main = "g(W) * pi(1, W)", xlab = "Product")
    abline(v = thr, lty = 2)
    hist(op0, breaks = 30, main = "(1 - g(W)) * pi(0, W)", xlab = "Product")
    abline(v = thr, lty = 2)
    dev.off()
  }
  
  # ---- Fold time and outcome distribution ----------------------------------
  if (!is.null(tmle_fit) && isTRUE(cfg$diagnostics$plot_fold_times)) {
    plot_path <- build_unique_diag_path(cfg, out_dir, "fold_times.png")
    png(plot_path, width = 900, height = 600, res = 150)
    par(mar = c(4, 4, 2, 1))
    barplot(tmle_fit$fold_times, names.arg = seq_along(tmle_fit$fold_times),
            xlab = "Outer fold", ylab = "Seconds", main = "Final CV-TMLE per-fold runtime")
    dev.off()
  }
  if (isTRUE(cfg$diagnostics$plot_outcome_distribution)) {
    y <- main_df[[cfg$analysis$outcome_var]]
    y_ok <- y[is.finite(y)]
    if (length(y_ok) > 0L) {
      plot_path <- build_unique_diag_path(cfg, out_dir, "outcome_distribution.png")
      png(plot_path, width = 900, height = 700, res = 150)
      par(mar = c(4, 4, 2, 1))
      hist(y_ok, breaks = 40, main = "Outcome distribution", xlab = cfg$analysis$outcome_var)
      dev.off()
    }
  }
  
  # ---- Missing-not-at-random pattern-mixture sensitivity --------------------
  if (!is.null(tmle_fit) && isTRUE(cfg$diagnostics$save_csvs)) {
    if (isTRUE(cfg$diagnostics$enable_mnar_pattern_mixture %||% TRUE)) {
      mnar <- build_att_mnar_pattern_mixture(tmle_fit, cfg)
      if (nrow(mnar))
        write_diag_csv(mnar, cfg, out_dir,
                       cfg$diagnostics$mnar_pattern_mixture_csv %||%
                         "att_mnar_pattern_mixture.csv")
    }
    if (isTRUE(cfg$analysis$adaptive_g_truncation)) {
      run_optional("adaptive g truncation selection", function() {
        grid <- sort(unique(as.numeric(cfg$analysis$adaptive_g_truncation_grid)))
        rows <- lapply(grid, function(gl) {
          r <- estimate_joint_att_under_clips(
            tmle_fit, cfg, g_lower = gl, g_upper = 1 - gl,
            pi_lower = cfg$final_tmle$pi_lower %||% 0.025,
            pi_upper = cfg$final_tmle$pi_upper %||% 0.999,
            label = sprintf("adaptive_g_%.4f", gl))
          data.frame(g_lower = gl, g_upper = 1 - gl,
                     att = r$att_estimate, se = r$att_se,
                     stringsAsFactors = FALSE)
        })
        tab <- do.call(rbind, rows)
        ref <- tab$att[which.min(tab$g_lower)]
        tab$difference_from_least_clipped <- tab$att - ref
        tab$interpretation <- "Descriptive fixed-nuisance re-targeting; difference is not estimated bias; no automatic selection."
        tab$applied_to_primary <- FALSE
        write_diag_csv(tab, cfg, out_dir,
                       cfg$diagnostics$adaptive_truncation_csv %||%
                         "adaptive_truncation_selection.csv")
        invisible(NULL)
      })
    }
    if (isTRUE(cfg$diagnostics$enable_prognostic_balance %||% TRUE)) {
      run_optional("prognostic score balance", function() {
        z <- build_prognostic_score_balance(tmle_fit, cfg)
        if (nrow(z)) write_diag_csv(z, cfg, out_dir,
                                    cfg$diagnostics$prognostic_balance_csv %||%
                                      "prognostic_score_balance.csv")
        zx <- build_prognostic_score_export(tmle_fit, cfg)
        if (nrow(zx)) write_diag_csv(zx, cfg, out_dir,
                                     cfg$diagnostics$prognostic_score_export_csv %||%
                                       "prognostic_score_export.csv")
        invisible(NULL)
      })
    }
    if (isTRUE(cfg$diagnostics$enable_ovb_robustness %||% TRUE)) {
      run_optional("fixed additive ATT bias sensitivity", function() {
        z <- build_ovb_robustness_values(tmle_fit, cfg)
        if (nrow(z)) write_diag_csv(z, cfg, out_dir,
                                    cfg$diagnostics$ovb_robustness_csv %||% "att_additive_bias_sensitivity.csv")
        invisible(NULL)
      })
    }
    if (!is.null(tmle_fit$att_components$g_calibration_audit)) {
      run_optional("outer-training nuisance calibration audit", function() {
        write_diag_csv(tmle_fit$att_components$g_calibration_audit, cfg, out_dir,
                       cfg$diagnostics$g_calibration_audit_csv %||%
                         "g_calibration_audit.csv")
        invisible(NULL)
      })
    }
    if (isTRUE(cfg$diagnostics$enable_mnar_breakdown %||% TRUE)) {
      run_optional("att MNAR breakdown point", function() {
        z <- build_att_mnar_breakdown(tmle_fit, cfg)
        if (nrow(z))
          write_diag_csv(z, cfg, out_dir,
                         cfg$diagnostics$mnar_breakdown_csv %||%
                           "att_mnar_breakdown_point.csv")
        invisible(NULL)
      })
    }
    if (isTRUE(cfg$diagnostics$enable_manski_bounds %||% TRUE)) {
      run_optional("att fixed-nuisance extreme-mean bounds", function() {
        z <- build_att_manski_bounds(tmle_fit, cfg)
        if (nrow(z))
          write_diag_csv(z, cfg, out_dir,
                         cfg$diagnostics$manski_bounds_csv %||%
                           "att_fixed_nuisance_extreme_mean_bounds.csv")
        invisible(NULL)
      })
    }
    if (isTRUE(cfg$diagnostics$enable_mnar_calibrated %||% TRUE)) {
      run_optional("att MNAR calibrated sensitivity", function() {
        z <- build_att_mnar_calibrated(tmle_fit, cfg)
        if (nrow(z))
          write_diag_csv(z, cfg, out_dir,
                         cfg$diagnostics$mnar_calibrated_csv %||%
                           "att_mnar_calibrated_sensitivity.csv")
        invisible(NULL)
      })
    }
  }
  
  # ---- Approximate E-value --------------------------------------------------
  if (!is.null(tmle_fit) && isTRUE(cfg$diagnostics$save_csvs) &&
      isTRUE(cfg$diagnostics$enable_evalue %||% FALSE)) {
    ac <- tmle_fit$att_components
    if (is.null(ac)) stop("E-value diagnostic requires ATT components.", call. = FALSE)
    # standardize by the pooled, response-weighted SD of observed outcomes,
    # computed exactly as in the additive-bias and MNAR files (previously the treated arm's SD).
    ev_obs <- ac$delta_Y == 1L & is.finite(ac$Y_bounded_orig)
    ev_sd <- sqrt(weighted_var_safe(ac$Y_bounded_orig[ev_obs], composite_observed_weights(ac)[ev_obs]))
    evalue_weights <- composite_observed_weights(ac)*ac$A
    ev <- make_evalue_approx(tmle_fit$result$estimate[1], tmle_fit$result$ci_lower[1],
                             tmle_fit$result$ci_upper[1], ac$Y_bounded_orig,
                             weights = evalue_weights, baseline_mean = ac$mu0_att,
                             outcome_sd = ev_sd)
    write_diag_csv(ev, cfg, out_dir, cfg$diagnostics$evalue_csv %||% "evalue_sensitivity.csv")
    ev_contour <- make_evalue_contour(ev$approx_rr[1])
    write_diag_csv(ev_contour, cfg, out_dir,
                   cfg$diagnostics$evalue_contour_csv %||% "evalue_contour.csv")
  }
  
  if (isTRUE(cfg$diagnostics$enable_wave2_completion_diagnostic %||% TRUE) &&
      !is.null(tmle_fit) && !is.null(w1_all)) {
    w2x <- run_optional("expanded_wave2_completion", function() {
      ans <- run_expanded_wave2_completion_diagnostic(
        cfg, main_df, tmle_fit, w1_all)
      if (!is.null(ans) && isTRUE(cfg$diagnostics$save_csvs)) {
        write_diag_csv(
          label_wave2_completion_descriptive(ans$balance), cfg, out_dir,
          cfg$diagnostics$wave2_completion_expanded_balance_csv %||%
            "wave2_completion_expanded_balance.csv")
        w2_all <- attr(ans$balance, "all_candidate_balance_scan")
        if (!is.null(w2_all) && nrow(w2_all))
          write_diag_csv(
            label_wave2_completion_descriptive(w2_all), cfg, out_dir,
            cfg$diagnostics$wave2_completion_all_candidates_csv %||%
              "wave2_completion_all_candidates.csv")
        write_diag_csv(
          label_wave2_completion_descriptive(ans$model), cfg, out_dir,
          cfg$diagnostics$wave2_completion_model_csv %||%
            "wave2_completion_model.csv")
      }
      ans
    })
    if (!is.null(w2x))
      record_balance_scan(
        w2x$balance, "Wave2_CESD_complete_vs_incomplete_expanded",
        w2x$model$n[1L] %||% NA_integer_)
  }
  
  if (length(balance_scan_timing_rows) && isTRUE(cfg$diagnostics$save_csvs))
    write_diag_csv(
      do.call(rbind, balance_scan_timing_rows), cfg, out_dir,
      cfg$diagnostics$balance_scan_timing_csv %||%
        "balance_scan_timings.csv")
  
  if (isTRUE(cfg$diagnostics$enable_bootstrap_positivity_diagnostic %||% FALSE)) {
    run_optional("bootstrap positivity diagnostic", function() {
      bp <- run_bootstrap_positivity_diagnostic(tmle_fit, cfg)
      if (!is.null(bp) && isTRUE(cfg$diagnostics$save_csvs)) {
        if (nrow(bp$summary))
          write_diag_csv(bp$summary, cfg, out_dir,
                         cfg$diagnostics$bootstrap_positivity_csv %||%
                           "att_bootstrap_positivity_diagnostic.csv")
        if (nrow(bp$replicates))
          write_diag_csv(bp$replicates, cfg, out_dir,
                         cfg$diagnostics$bootstrap_positivity_replicate_csv %||%
                           "att_bootstrap_positivity_replicates.csv")
      }
      invisible(NULL)
    })
  }
  
  if (length(optional_status_rows) && isTRUE(cfg$diagnostics$save_csvs))
    write_diag_csv(
      do.call(rbind, optional_status_rows), cfg, out_dir,
      cfg$diagnostics$diagnostic_status_csv %||% "diagnostic_status.csv")
  
  msg("===== Diagnostics complete. =====\n", cfg = cfg)
  invisible(sample_flow)
}


# =============================================================================
