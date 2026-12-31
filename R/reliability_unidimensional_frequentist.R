# Unidimensional Frequentist Reliability analysis for `jaspReliabilityNg`.

ReliabilityUnidimensionalFrequentistOptions <- jaspNg::jasp_options(
  variables                      = jaspNg::opt_vars(default = character(0)),
  ci_level                       = jaspNg::opt_ci(default = 0.95),
  scale_omega                    = jaspNg::opt_bool(default = TRUE),
  scale_alpha                    = jaspNg::opt_bool(default = FALSE),
  scale_lambda2                  = jaspNg::opt_bool(default = FALSE),
  scale_splithalf                = jaspNg::opt_bool(default = FALSE),
  average_inter_item_correlation = jaspNg::opt_bool(default = FALSE),
  scale_mean                     = jaspNg::opt_bool(default = FALSE),
  scale_var                      = jaspNg::opt_bool(default = FALSE),
  scale_sd                       = jaspNg::opt_bool(default = FALSE),
  mean_sd_scores_method          = jaspNg::opt_enum(c("sumScores", "meanScores"), default = "sumScores"),
  item_ci_level                  = jaspNg::opt_ci(default = 0.95),
  item_deleted_omega             = jaspNg::opt_bool(default = FALSE),
  item_deleted_alpha             = jaspNg::opt_bool(default = FALSE),
  item_deleted_lambda2           = jaspNg::opt_bool(default = FALSE),
  item_deleted_splithalf         = jaspNg::opt_bool(default = FALSE),
  item_rest_correlation          = jaspNg::opt_bool(default = FALSE),
  item_mean                      = jaspNg::opt_bool(default = FALSE),
  item_var                       = jaspNg::opt_bool(default = FALSE),
  item_sd                        = jaspNg::opt_bool(default = FALSE),
  reverse_scaled_items           = jaspNg::opt_vars(default = character(0)),
  reverse_score_range            = jaspNg::opt_enum(c("observed", "fixed"), default = "observed"),
  reverse_score_minimum          = jaspNg::opt_number(default = 1.0),
  reverse_score_maximum          = jaspNg::opt_number(default = 5.0),
  interval_method                = jaspNg::opt_enum(c("analytic", "bootstrapped"), default = "analytic"),
  bootstrap_samples              = jaspNg::opt_int(default = 1000L, min = 100L),
  bootstrap_type                 = jaspNg::opt_enum(c("nonParametric", "parametric"), default = "nonParametric"),
  interval_method_var            = jaspNg::opt_enum(c("chisq", "twostep"), default = "chisq"),
  omega_estimation_method        = jaspNg::opt_enum(c("cfa", "pfa"), default = "cfa"),
  omega_fit_measures             = jaspNg::opt_bool(default = FALSE),
  standardized_loadings          = jaspNg::opt_bool(default = FALSE),
  coefficient_type               = jaspNg::opt_enum(c("unstandardized", "standardized"), default = "unstandardized"),
  na_action                      = jaspNg::opt_enum(c("pairwise", "listwise"), default = "pairwise"),
  set_seed                       = jaspNg::opt_bool(default = FALSE),
  seed                           = jaspNg::opt_int(default = 1234L, min = 1L),
  samples_saving_disabled        = jaspNg::opt_bool(default = FALSE),
  hidden_scale_threshold         = jaspNg::opt_int(default = 10L)
)

.step_ruf_prep <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, vars, disp_names, rev_tokens, rev_range, rev_min, rev_max, na_action) {
  bounds <- if (identical(rev_range, "fixed")) c(as.numeric(rev_min), as.numeric(rev_max)) else NULL
  p <- .prep_safe_num_df(view, vars, disp_names, rev_tokens, bounds = bounds,
                         listwise_first = identical(na_action, "listwise"))
  num_df <- p$df
  .check_reliability_data(num_df, disp_names, bayes = FALSE)

  listwise_note <- ""
  if (identical(na_action, "listwise") && p$n_old > nrow(num_df)) {
    use_cases <- "complete.obs"
    pairwise <- FALSE
    listwise_note <- sprintf("Of the observations, %.0f complete cases were used.", nrow(num_df))
  } else if (anyNA(num_df)) {
    use_cases <- "pairwise.complete.obs"
    pairwise <- TRUE
  } else {
    use_cases <- "everything"
    pairwise <- FALSE
  }

  list(
    df_safe       = num_df,
    k             = as.integer(ncol(num_df)),
    n             = as.integer(nrow(num_df)),
    use_cases     = use_cases,
    pairwise      = pairwise,
    data_cov      = stats::cov(num_df, use = use_cases),
    data_cor      = jaspStatsNg::js_safe_cor_matrix(num_df),
    listwise_note = listwise_note,
    loadings_note = .check_loadings_footnote(num_df, disp_names),
    scores_note   = .incomplete_scores_footnote(num_df)
  )
}

.ruf_boot_cov_impl <- function(prep, n_boot, boot_type, seed = NULL) {
  k <- prep$k
  n <- prep$n
  cc <- prep$data_cov
  df <- prep$df_safe
  use_cases <- prep$use_cases

  if (identical(boot_type, "parametric") && !.is_psd_for_mvrnorm(cc)) {
    jaspNg::jasp_validation_error(
      "The parametric bootstrap draws from a normal distribution with the covariance matrix of the items, but the pairwise covariance matrix of these data is not positive definite. Choose the non-parametric bootstrap, or 'Delete listwise' under 'Missing Values'."
    )
  }

  run_loop <- function() {
    boot_cov <- array(0, c(n_boot, k, k))
    if (identical(boot_type, "parametric")) {
      cm <- colMeans(df, na.rm = TRUE)
      for (i in seq_len(n_boot)) {
        if ((i %% 50L) == 0L) jaspNg::jasp_check_cancelled()
        bd <- MASS::mvrnorm(n, cm, cc)
        boot_cov[i, , ] <- stats::cov(bd)
      }
    } else {
      mat <- as.matrix(df)
      for (i in seq_len(n_boot)) {
        if ((i %% 50L) == 0L) jaspNg::jasp_check_cancelled()
        bd <- mat[sample.int(n, size = n, replace = TRUE), , drop = FALSE]
        boot_cov[i, , ] <- stats::cov(bd, use = use_cases)
      }
    }
    boot_cov
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_loop())
}

.step_ruf_boot_cov <- jaspNg::jasp_step(cache = "always") %jasp% function(prep, n_boot, boot_type, seed) {
  .ruf_boot_cov_impl(prep, n_boot, boot_type, seed = seed)
}

.step_ruf_omega_cfa_scale <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep, ci_level, standardized) {
  ds <- scale(prep$df_safe, scale = FALSE)
  .omega_freq_data(ds, interval = ci_level, pairwise = prep$pairwise, standardized = standardized)
}

.step_ruf_omega_cfa_item <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep, drop_idx, ci_level, standardized) {
  dt_use <- if (isTRUE(standardized)) scale(prep$df_safe, scale = TRUE) else prep$df_safe
  ds <- scale(dt_use, scale = FALSE)
  .omega_freq_data(ds[, -drop_idx, drop = FALSE], interval = ci_level,
                   pairwise = prep$pairwise, standardized = standardized)
}

.step_ruf_boot_scale_samples <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    boot_cov, coef_name, omega_method, standardized, pairwise) {
  n_boot <- dim(boot_cov)[1L]
  k <- dim(boot_cov)[2L]
  use_cor <- isTRUE(standardized) && !(coef_name %in% c("scaleSplithalf"))
  mats <- if (use_cor) {
    out <- boot_cov
    for (i in seq_len(n_boot)) out[i, , ] <- jaspStatsNg::js_cov2cor(boot_cov[i, , ])
    out
  } else {
    boot_cov
  }
  out_v <- numeric(n_boot)
  if (identical(coef_name, "scaleOmega")) {
    miss_arg <- if (isTRUE(pairwise)) "ml" else "listwise"
    jaspNg::jasp_with_sandbox_guards({
      for (i in seq_len(n_boot)) {
        if ((i %% 25L) == 0L) jaspNg::jasp_check_cancelled()
        out_v[i] <- if (identical(omega_method, "cfa")) {
          .apply_omega_cov(mats[i, , ], missing = miss_arg)
        } else {
          .apply_omega_pfa(mats[i, , ], loadings = FALSE)
        }
      }
    }, quiet = TRUE, suppress_warnings = TRUE)
  } else if (identical(coef_name, "scaleAlpha")) {
    for (i in seq_len(n_boot)) out_v[i] <- .apply_alpha_safe(mats[i, , ])
  } else if (identical(coef_name, "scaleLambda2")) {
    for (i in seq_len(n_boot)) out_v[i] <- .apply_lambda2_safe(mats[i, , ])
  } else if (identical(coef_name, "scaleSplithalf")) {
    splits <- .odd_even_splits(k)
    for (i in seq_len(n_boot)) out_v[i] <- .splithalf_cor(mats[i, , ], splits = splits, standardized = standardized)
  } else if (identical(coef_name, "averageInterItemCorrelation")) {
    lt <- lower.tri(boot_cov[1L, , ])
    for (i in seq_len(n_boot)) {
      cm <- jaspStatsNg::js_cov2cor(boot_cov[i, , ])
      out_v[i] <- mean(cm[lt])
    }
  }
  out_v
}

.step_ruf_boot_item_samples <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    boot_cov, drop_idx, coef_name, omega_method, standardized, pairwise) {
  n_boot <- dim(boot_cov)[1L]
  k <- dim(boot_cov)[2L]
  use_cor <- isTRUE(standardized) && !(coef_name %in% c("itemDeletedSplithalf"))
  out_v <- numeric(n_boot)
  miss_arg <- if (isTRUE(pairwise)) "ml" else "listwise"
  splits <- .odd_even_splits(k - 1L)

  jaspNg::jasp_with_sandbox_guards({
    for (b in seq_len(n_boot)) {
      if ((b %% 25L) == 0L) jaspNg::jasp_check_cancelled()
      m <- boot_cov[b, -drop_idx, -drop_idx, drop = TRUE]
      if (use_cor) m <- jaspStatsNg::js_cov2cor(m)
      out_v[b] <- switch(
        coef_name,
        itemDeletedOmega = if (identical(omega_method, "cfa")) .apply_omega_cov(m, missing = miss_arg) else .apply_omega_pfa(m, loadings = FALSE),
        itemDeletedAlpha = .apply_alpha_safe(m),
        itemDeletedLambda2 = .apply_lambda2_safe(m),
        itemDeletedSplithalf = .splithalf_cor(m, splits = splits, standardized = standardized),
        NA_real_
      )
    }
  }, quiet = TRUE, suppress_warnings = TRUE)
  out_v
}

.ruf_boot_splithalf_complete_impl <- function(df_sub, n_boot, boot_type, standardized, seed = NULL) {
  complete <- df_sub[stats::complete.cases(df_sub), , drop = FALSE]
  n <- nrow(complete)
  if (n < .min_complete_rows) return(rep(NA_real_, n_boot))
  splits <- .odd_even_splits(ncol(complete))
  run_loop <- function() {
    out <- numeric(n_boot)
    if (identical(boot_type, "parametric")) {
      cm <- colMeans(complete)
      cc <- stats::cov(complete)
      for (i in seq_len(n_boot)) {
        if ((i %% 50L) == 0L) jaspNg::jasp_check_cancelled()
        out[i] <- .splithalf_cor(stats::cov(MASS::mvrnorm(n, cm, cc)), splits, standardized = standardized)
      }
    } else {
      mat <- as.matrix(complete)
      for (i in seq_len(n_boot)) {
        if ((i %% 50L) == 0L) jaspNg::jasp_check_cancelled()
        out[i] <- .splithalf_cor(stats::cov(mat[sample.int(n, n, replace = TRUE), , drop = FALSE]), splits, standardized = standardized)
      }
    }
    out
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_loop())
}

.step_ruf_boot_splithalf_complete <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, drop_idx, n_boot, boot_type, standardized, seed) {
  df_sub <- if (is.null(drop_idx) || drop_idx == 0L) prep$df_safe else prep$df_safe[, -drop_idx, drop = FALSE]
  .ruf_boot_splithalf_complete_impl(df_sub, n_boot, boot_type, standardized, seed = seed)
}

.ruf_boot_item_rest_impl <- function(prep, n_boot, boot_type, seed = NULL) {
  df <- prep$df_safe
  k <- prep$k
  n <- prep$n
  complete <- df[stats::complete.cases(df), , drop = FALSE]
  out <- matrix(NA_real_, nrow = n_boot, ncol = k)
  if (nrow(complete) < .min_complete_rows) return(out)
  run_loop <- function() {
    if (identical(boot_type, "parametric")) {
      cc <- stats::cov(complete)
      cm <- colMeans(complete)
      nc <- nrow(complete)
      for (j in seq_len(k)) {
        for (b in seq_len(n_boot)) {
          if ((b %% 50L) == 0L) jaspNg::jasp_check_cancelled()
          bd <- MASS::mvrnorm(nc, cm, cc)
          out[b, j] <- stats::cor(bd[, j], .rest_scores(bd, j), use = prep$use_cases)
        }
      }
    } else {
      mat <- as.matrix(df)
      for (j in seq_len(k)) {
        for (b in seq_len(n_boot)) {
          if ((b %% 50L) == 0L) jaspNg::jasp_check_cancelled()
          bd <- mat[sample.int(n, size = n, replace = TRUE), , drop = FALSE]
          out[b, j] <- stats::cor(bd[, j], .rest_scores(bd, j), use = prep$use_cases)
        }
      }
    }
    out
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_loop())
}

.step_ruf_boot_item_rest <- jaspNg::jasp_step(cache = "always") %jasp% function(prep, n_boot, boot_type, seed) {
  .ruf_boot_item_rest_impl(prep, n_boot, boot_type, seed = seed)
}

.ruf_complete_splithalf <- function(df_sub, standardized, interval_method, ci_level, scale_threshold, samples = NULL) {
  complete <- df_sub[stats::complete.cases(df_sub), , drop = FALSE]
  out <- list(est = NA_real_, se = NA_real_, conf = c(NA_real_, NA_real_), note = NULL)
  if (nrow(complete) < .min_complete_rows) {
    out$note <- sprintf("Split-half requires at least %d complete observations for the items in the split.", .min_complete_rows)
    return(out)
  }
  splits <- .odd_even_splits(ncol(complete))
  est <- .splithalf_cor(stats::cov(complete), splits, standardized = standardized)
  if (!is.finite(est)) {
    out$note <- "Split-half could not be estimated from the two half scores."
    return(out)
  }
  out$est <- est
  if (identical(interval_method, "analytic")) {
    out$se <- .se_splithalf(complete, splits, standardized = standardized, scale_threshold = scale_threshold)
    out$conf <- jaspStatsNg::js_z_ci(est, out$se, ci_level = ci_level)
  } else if (!is.null(samples)) {
    s <- samples[is.finite(samples)]
    if (length(s) >= 2L) {
      out$se <- jaspStatsNg::js_safe_std(s)
      out$conf <- jaspBayesNg::jb_equal_tailed_interval(s, prob = ci_level)
    }
  }
  out
}

#' @export
reliabilityUnidimensionalFrequentist <- jaspNg::jasp_analysis(
  "reliabilityUnidimensionalFrequentist",
  options    = ReliabilityUnidimensionalFrequentistOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables
  ci_level <- opts$ci_level
  item_ci_level <- opts$item_ci_level
  ci_pct <- .fmt_ci_pct(ci_level)
  item_ci_pct <- .fmt_ci_pct(item_ci_level)

  flags <- .unidim_flags(opts)
  scale_flags <- flags$scale
  item_flags  <- flags$item
  scale_labels <- .unidim_scale_labels
  item_labels  <- .unidim_item_labels

  scale_cols <- list(
    jaspNg::jasp_col("coefficient", "Coefficient", "string"),
    jaspNg::jasp_col("estimate",    "Estimate",    "number"),
    jaspNg::jasp_col("se",          "Std. Error",  "number"),
    jaspNg::jasp_col("lower",       "Lower",       "number", overtitle = sprintf("%s%% CI", ci_pct)),
    jaspNg::jasp_col("upper",       "Upper",       "number", overtitle = sprintf("%s%% CI", ci_pct))
  )

  if (length(vars) < 2L || (!any(scale_flags) && !any(item_flags))) {
    fn <- if (length(vars) < 2L) "Please enter at least 2 variables to do an analysis." else NULL
    report$table(id = "scale_table", title = "Frequentist Scale Reliability Statistics",
                 columns = scale_cols, rows = list(), footnotes = fn)
    return(report)
  }

  view <- data$select(vars)
  disp_names <- .disp_names(data, vars)
  rev_tokens <- opts$reverse_scaled_items
  rev_disp <- .disp_names(data, intersect(rev_tokens, vars))

  prep <- .step_ruf_prep(
    view, vars, disp_names, rev_tokens,
    opts$reverse_score_range, opts$reverse_score_minimum, opts$reverse_score_maximum,
    opts$na_action
  )

  is_std <- identical(opts$coefficient_type, "standardized")
  is_boot <- identical(opts$interval_method, "bootstrapped")
  n_boot <- as.integer(opts$bootstrap_samples)
  set_seed <- isTRUE(opts$set_seed)
  seed <- as.integer(opts$seed)
  scale_thr <- as.integer(opts$hidden_scale_threshold)

  cc <- if (is_std) prep$data_cor else prep$data_cov
  dt_use <- if (is_std) scale(prep$df_safe, scale = TRUE) else prep$df_safe

  # Covariance bootstrap when needed
  cov_boot_needed <- is_boot && (
    scale_flags["scaleOmega"] || item_flags["itemDeletedOmega"] ||
    scale_flags["scaleAlpha"] || item_flags["itemDeletedAlpha"] ||
    scale_flags["scaleLambda2"] || item_flags["itemDeletedLambda2"] ||
    scale_flags["averageInterItemCorrelation"] ||
    (!prep$pairwise && (scale_flags["scaleSplithalf"] || item_flags["itemDeletedSplithalf"]))
  )
  boot_cov <- NULL
  if (isTRUE(cov_boot_needed)) {
    boot_cov <- if (set_seed) {
      .step_ruf_boot_cov(prep, n_boot, opts$bootstrap_type, seed)
    } else {
      .ruf_boot_cov_impl(prep, n_boot, opts$bootstrap_type, seed = NULL)
    }
  }

  probs_scale <- c((1 - ci_level) / 2, 1 - (1 - ci_level) / 2)
  probs_item  <- c((1 - item_ci_level) / 2, 1 - (1 - item_ci_level) / 2)
  z_item <- stats::qnorm(probs_item[2L])

  # ── Compute Scale Statistics ──
  scale_rows <- list()
  scale_errors <- character(0)
  omega_fit_indices <- NULL
  omega_loadings <- NULL
  add_scale_row <- function(key, est, se, lo, hi) {
    scale_rows[[length(scale_rows) + 1L]] <<- list(
      coefficient = unname(scale_labels[key]),
      estimate    = jaspNg::jasp_cell_num(est),
      se          = jaspNg::jasp_cell_num(se),
      lower       = jaspNg::jasp_cell_num(lo),
      upper       = jaspNg::jasp_cell_num(hi)
    )
  }

  if (scale_flags["scaleOmega"]) {
    est <- se <- lo <- hi <- NA_real_
    if (identical(opts$omega_estimation_method, "cfa")) {
      om <- .step_ruf_omega_cfa_scale(prep, ci_level, is_std)
      if (is.na(om$omega)) {
        scale_errors <- c(scale_errors, "Omega calculation with CFA failed. Try changing to PFA in 'Advanced Options'.")
      } else {
        omega_fit_indices <- om$indices
        omega_loadings <- om$loadings
        est <- om$omega
        if (!is_boot) {
          se <- om$se; lo <- om$omega_lower; hi <- om$omega_upper
        } else {
          samp <- .step_ruf_boot_scale_samples(boot_cov, "scaleOmega", "cfa", is_std, prep$pairwise)
          if (sum(is.finite(samp)) >= 2L) {
            qs <- jaspBayesNg::jb_equal_tailed_interval(samp, prob = ci_level)
            lo <- qs[1L]; hi <- qs[2L]; se <- jaspStatsNg::js_safe_std(samp)
          } else {
            scale_errors <- c(scale_errors, "Omega bootstrapped interval calculation with CFA failed. Try changing to PFA in 'Advanced Options'.")
          }
        }
      }
    } else {
      om <- .apply_omega_pfa(cc, loadings = TRUE)
      if (is.na(om$om)) {
        scale_errors <- c(scale_errors, "Omega calculation with PFA failed.")
      } else {
        est <- om$om
        omega_loadings <- om$loadings
        if (!is_boot) {
          scale_errors <- c(scale_errors, "The analytic confidence interval is not available for coefficient omega obtained with PFA. Change to 'Bootstrapped' in Advanced Options.")
        } else {
          samp <- .step_ruf_boot_scale_samples(boot_cov, "scaleOmega", "pfa", is_std, prep$pairwise)
          if (sum(is.finite(samp)) >= 2L) {
            qs <- jaspBayesNg::jb_equal_tailed_interval(samp, prob = ci_level)
            lo <- qs[1L]; hi <- qs[2L]; se <- jaspStatsNg::js_safe_std(samp)
          } else {
            scale_errors <- c(scale_errors, "Omega interval calculation with PFA failed.")
          }
        }
      }
    }
    add_scale_row("scaleOmega", est, se, lo, hi)
  }

  pairwise_alpha_note_added <- FALSE
  if (scale_flags["scaleAlpha"]) {
    est <- as.numeric(.apply_alpha_safe(cc))
    if (is_boot) {
      samp <- .step_ruf_boot_scale_samples(boot_cov, "scaleAlpha", opts$omega_estimation_method, is_std, prep$pairwise)
      qs <- jaspBayesNg::jb_equal_tailed_interval(samp, prob = ci_level)
      se <- jaspStatsNg::js_safe_std(samp); lo <- qs[1L]; hi <- qs[2L]
    } else if (prep$pairwise) {
      se <- lo <- hi <- NA_real_
      pairwise_alpha_note_added <- TRUE
      scale_errors <- c(scale_errors, "The analytic confidence interval is not available for coefficient alpha/lambda2 when data contain missings and pairwise complete observations are used. Try changing to 'Delete listwise' within 'Advanced Options'.")
    } else {
      se <- .se_lambda3(dt_use, scale_threshold = scale_thr)
      ci <- jaspStatsNg::js_z_ci(est, se, ci_level = ci_level); lo <- ci[1L]; hi <- ci[2L]
    }
    add_scale_row("scaleAlpha", est, se, lo, hi)
  }

  if (scale_flags["scaleLambda2"]) {
    est <- as.numeric(.apply_lambda2_safe(cc))
    if (is_boot) {
      samp <- .step_ruf_boot_scale_samples(boot_cov, "scaleLambda2", opts$omega_estimation_method, is_std, prep$pairwise)
      qs <- jaspBayesNg::jb_equal_tailed_interval(samp, prob = ci_level)
      se <- jaspStatsNg::js_safe_std(samp); lo <- qs[1L]; hi <- qs[2L]
    } else if (prep$pairwise) {
      se <- lo <- hi <- NA_real_
      if (!pairwise_alpha_note_added) {
        scale_errors <- c(scale_errors, "The analytic confidence interval is not available for coefficient alpha/lambda2 when data contain missings and pairwise complete observations are used. Try changing to 'Delete listwise' within 'Advanced Options'.")
      }
    } else {
      se <- .se_lambda2(dt_use, scale_threshold = scale_thr)
      ci <- jaspStatsNg::js_z_ci(est, se, ci_level = ci_level); lo <- ci[1L]; hi <- ci[2L]
    }
    add_scale_row("scaleLambda2", est, se, lo, hi)
  }

  if (scale_flags["scaleSplithalf"]) {
    samp <- NULL
    if (is_boot) {
      if (prep$pairwise) {
        samp <- if (set_seed) {
          .step_ruf_boot_splithalf_complete(prep, 0L, n_boot, opts$bootstrap_type, is_std, seed)
        } else {
          .ruf_boot_splithalf_complete_impl(prep$df_safe, n_boot, opts$bootstrap_type, is_std, seed = NULL)
        }
      } else {
        samp <- .step_ruf_boot_scale_samples(boot_cov, "scaleSplithalf", opts$omega_estimation_method, is_std, prep$pairwise)
      }
    }
    sh <- .ruf_complete_splithalf(prep$df_safe, is_std, opts$interval_method, ci_level, scale_thr, samp)
    if (!is.null(sh$note)) scale_errors <- c(scale_errors, sh$note)
    add_scale_row("scaleSplithalf", sh$est, sh$se, sh$conf[1L], sh$conf[2L])
  }

  if (scale_flags["averageInterItemCorrelation"]) {
    est <- mean(prep$data_cor[lower.tri(prep$data_cor)])
    if (is_boot) {
      samp <- .step_ruf_boot_scale_samples(boot_cov, "averageInterItemCorrelation", opts$omega_estimation_method, is_std, prep$pairwise)
      qs <- jaspBayesNg::jb_equal_tailed_interval(samp, prob = ci_level)
      se <- jaspStatsNg::js_safe_std(samp); lo <- qs[1L]; hi <- qs[2L]
    } else if (prep$pairwise) {
      se <- lo <- hi <- NA_real_
      scale_errors <- c(scale_errors, "The analytic confidence interval is not available for the average interitem correlation when data contain missings and pairwise complete observations are used. Try changing to 'Delete listwise' within 'Advanced Options'.")
    } else {
      se <- .se_avg_inter_item_cor(dt_use, scale_threshold = scale_thr)
      ci <- jaspStatsNg::js_z_ci(est, se, ci_level = ci_level); lo <- ci[1L]; hi <- ci[2L]
    }
    add_scale_row("averageInterItemCorrelation", est, se, lo, hi)
  }

  if (scale_flags["scaleMean"]) {
    xx <- .scale_scores(prep$df_safe, opts$mean_sd_scores_method)
    if (length(xx) < .min_complete_rows) {
      est <- se <- lo <- hi <- NA_real_
    } else {
      ms <- jaspStatsNg::js_safe_mean_and_std(xx)
      est <- ms$mean; se <- ms$sd / sqrt(ms$n)
      ci <- jaspStatsNg::js_z_ci(est, se, ci_level = ci_level); lo <- ci[1L]; hi <- ci[2L]
    }
    add_scale_row("scaleMean", est, se, lo, hi)
  }

  if (scale_flags["scaleVar"]) {
    xx <- .scale_scores(prep$df_safe, opts$mean_sd_scores_method)
    nx <- length(xx)
    if (nx < .min_complete_rows) {
      est <- se <- lo <- hi <- NA_real_
    } else {
      est <- jaspStatsNg::js_safe_var(xx)
      if (identical(opts$interval_method_var, "chisq")) {
        se <- est * sqrt(2 / (nx - 1))
        lo <- ((nx - 1) * est) / stats::qchisq(probs_scale[2L], df = nx - 1)
        hi <- ((nx - 1) * est) / stats::qchisq(probs_scale[1L], df = nx - 1)
      } else {
        se <- .se_var(xx)
        ci <- jaspStatsNg::js_z_ci(est, se, ci_level = ci_level); lo <- ci[1L]; hi <- ci[2L]
      }
    }
    add_scale_row("scaleVar", est, se, lo, hi)
  }

  if (scale_flags["scaleSd"]) {
    xx <- .scale_scores(prep$df_safe, opts$mean_sd_scores_method)
    nx <- length(xx)
    if (nx < .min_complete_rows) {
      est <- se <- lo <- hi <- NA_real_
    } else {
      est <- jaspStatsNg::js_safe_std(xx)
      se <- .se_sd(xx)
      if (identical(opts$interval_method_var, "chisq")) {
        lo <- est * sqrt((nx - 1) / stats::qchisq(probs_scale[2L], df = nx - 1))
        hi <- est * sqrt((nx - 1) / stats::qchisq(probs_scale[1L], df = nx - 1))
      } else {
        ci <- jaspStatsNg::js_z_ci(est, se, ci_level = ci_level); lo <- ci[1L]; hi <- ci[2L]
      }
    }
    add_scale_row("scaleSd", est, se, lo, hi)
  }

  scale_fns <- c(prep$listwise_note, prep$loadings_note, scale_errors)
  if (any(scale_flags[c("scaleMean", "scaleVar", "scaleSd")]) && nzchar(prep$scores_note)) {
    scale_fns <- c(scale_fns, prep$scores_note)
  }
  if (length(rev_disp) > 0L) {
    if (identical(opts$reverse_score_range, "fixed")) {
      scale_fns <- c(scale_fns, sprintf("Reverse scoring used the fixed range %s to %s.",
                                        opts$reverse_score_minimum, opts$reverse_score_maximum))
    } else {
      scale_fns <- c(scale_fns, "Reverse scoring used each reverse-scored item's observed minimum and maximum.")
    }
  }
  report$table(
    id        = "scale_table",
    title     = "Frequentist Scale Reliability Statistics",
    columns   = scale_cols,
    rows      = scale_rows,
    footnotes = scale_fns
  )

  # ── Compute Individual Item Statistics ──
  if (any(item_flags)) {
    k <- prep$k
    item_res <- list()
    item_errors <- character(0)

    if (item_flags["itemDeletedOmega"]) {
      est_v <- lo_v <- hi_v <- rep(NA_real_, k)
      if (k > 2L) {
        if (identical(opts$omega_estimation_method, "cfa")) {
          # Loop OUTSIDE the cached step per dropped item
          for (i in seq_len(k)) {
            om_i <- .step_ruf_omega_cfa_item(prep, i, item_ci_level, is_std)
            est_v[i] <- om_i$omega
            if (!is_boot) {
              lo_v[i] <- om_i$omega_lower; hi_v[i] <- om_i$omega_upper
            } else {
              si <- .step_ruf_boot_item_samples(boot_cov, i, "itemDeletedOmega", "cfa", is_std, prep$pairwise)
              qs <- jaspBayesNg::jb_equal_tailed_interval(si, prob = item_ci_level)
              lo_v[i] <- qs[1L]; hi_v[i] <- qs[2L]
            }
          }
          if (anyNA(c(est_v, lo_v, hi_v))) {
            item_errors <- c(item_errors, "Omega item dropped statistics with CFA failed.")
          }
        } else {
          for (i in seq_len(k)) {
            est_v[i] <- .apply_omega_pfa(cc[-i, -i, drop = FALSE], loadings = FALSE)
            if (is_boot) {
              si <- .step_ruf_boot_item_samples(boot_cov, i, "itemDeletedOmega", "pfa", is_std, prep$pairwise)
              qs <- jaspBayesNg::jb_equal_tailed_interval(si, prob = item_ci_level)
              lo_v[i] <- qs[1L]; hi_v[i] <- qs[2L]
            }
          }
          if (anyNA(est_v)) {
            item_errors <- c(item_errors, "Omega with PFA could not be estimated after dropping some items.")
          } else if (!is_boot) {
            item_errors <- c(item_errors, "Analytic confidence intervals are unavailable for omega with PFA when an item is dropped. Select 'Bootstrapped interval' in Advanced Options.")
          } else if (anyNA(c(lo_v, hi_v))) {
            item_errors <- c(item_errors, "Bootstrap confidence intervals for omega with PFA could not be calculated after dropping some items.")
          }
        }
      }
      item_res$itemDeletedOmega <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    item_pw_note <- FALSE
    if (item_flags["itemDeletedAlpha"]) {
      est_v <- lo_v <- hi_v <- rep(NA_real_, k)
      if (k > 2L) {
        for (i in seq_len(k)) {
          est_v[i] <- as.numeric(.apply_alpha_safe(cc[-i, -i, drop = FALSE]))
          if (!is_boot) {
            if (prep$pairwise) {
              item_pw_note <- TRUE
            } else {
              se <- .se_lambda3(dt_use[, -i, drop = FALSE], scale_threshold = scale_thr)
              ci <- jaspStatsNg::js_z_ci(est_v[i], se, ci_level = item_ci_level)
              lo_v[i] <- ci[1L]; hi_v[i] <- ci[2L]
            }
          } else {
            si <- .step_ruf_boot_item_samples(boot_cov, i, "itemDeletedAlpha", opts$omega_estimation_method, is_std, prep$pairwise)
            qs <- jaspBayesNg::jb_equal_tailed_interval(si, prob = item_ci_level)
            lo_v[i] <- qs[1L]; hi_v[i] <- qs[2L]
          }
        }
        if (item_pw_note) {
          item_errors <- c(item_errors, "The analytic confidence interval not available for coefficient alpha/lambda2 when data contain missings and pairwise complete observations are used. Try changing to 'Delete listwise' within 'Advanced Options'.")
        }
      }
      item_res$itemDeletedAlpha <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    if (item_flags["itemDeletedLambda2"]) {
      est_v <- lo_v <- hi_v <- rep(NA_real_, k)
      if (k > 2L) {
        pw_l2 <- FALSE
        for (i in seq_len(k)) {
          est_v[i] <- as.numeric(.apply_lambda2_safe(cc[-i, -i, drop = FALSE]))
          if (!is_boot) {
            if (prep$pairwise) {
              pw_l2 <- TRUE
            } else {
              se <- .se_lambda2(dt_use[, -i, drop = FALSE], scale_threshold = scale_thr)
              ci <- jaspStatsNg::js_z_ci(est_v[i], se, ci_level = item_ci_level)
              lo_v[i] <- ci[1L]; hi_v[i] <- ci[2L]
            }
          } else {
            si <- .step_ruf_boot_item_samples(boot_cov, i, "itemDeletedLambda2", opts$omega_estimation_method, is_std, prep$pairwise)
            qs <- jaspBayesNg::jb_equal_tailed_interval(si, prob = item_ci_level)
            lo_v[i] <- qs[1L]; hi_v[i] <- qs[2L]
          }
        }
        if (pw_l2 && !item_pw_note) {
          item_errors <- c(item_errors, "The analytic confidence interval not available for coefficient alpha/lambda2 when data contain missings and pairwise complete observations are used. Try changing to 'Delete listwise' within 'Advanced Options'.")
        }
      }
      item_res$itemDeletedLambda2 <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    if (item_flags["itemDeletedSplithalf"]) {
      est_v <- lo_v <- hi_v <- rep(NA_real_, k)
      if (k > 2L) {
        sh_notes <- character(0)
        for (i in seq_len(k)) {
          si <- NULL
          if (is_boot) {
            if (prep$pairwise) {
              si <- if (set_seed) {
                .step_ruf_boot_splithalf_complete(prep, i, n_boot, opts$bootstrap_type, is_std, seed)
              } else {
                .ruf_boot_splithalf_complete_impl(prep$df_safe[, -i, drop = FALSE], n_boot, opts$bootstrap_type, is_std, seed = NULL)
              }
            } else {
              si <- .step_ruf_boot_item_samples(boot_cov, i, "itemDeletedSplithalf", opts$omega_estimation_method, is_std, prep$pairwise)
            }
          }
          sh <- .ruf_complete_splithalf(prep$df_safe[, -i, drop = FALSE], is_std, opts$interval_method, item_ci_level, scale_thr, si)
          est_v[i] <- sh$est; lo_v[i] <- sh$conf[1L]; hi_v[i] <- sh$conf[2L]
          if (!is.null(sh$note)) sh_notes <- unique(c(sh_notes, sh$note))
        }
        item_errors <- c(item_errors, sh_notes)
      }
      item_res$itemDeletedSplithalf <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    if (item_flags["itemRestCorrelation"]) {
      est_v <- lo_v <- hi_v <- rep(NA_real_, k)
      too_few <- sum(stats::complete.cases(prep$df_safe)) < .min_complete_rows
      if (!too_few) {
        ir_boot <- if (is_boot) {
          if (set_seed) .step_ruf_boot_item_rest(prep, n_boot, opts$bootstrap_type, seed)
          else .ruf_boot_item_rest_impl(prep, n_boot, opts$bootstrap_type, seed = NULL)
        } else NULL
        for (i in seq_len(k)) {
          s1 <- prep$df_safe[, i]
          s2 <- .rest_scores(prep$df_safe, i)
          r_val <- jaspStatsNg::js_safe_cor(s1, s2)
          est_v[i] <- r_val
          if (!is_boot) {
            cf <- if (is.finite(r_val) && abs(r_val) < 1) {
              unname(jaspStatsNg::js_correlation_ci(r = r_val, n = sum(stats::complete.cases(s1, s2)),
                                                    method = "pearson", ci_level = item_ci_level))
            } else {
              c(NA_real_, NA_real_)
            }
            lo_v[i] <- cf[1L]; hi_v[i] <- cf[2L]
          } else {
            qs <- jaspBayesNg::jb_equal_tailed_interval(ir_boot[, i], prob = item_ci_level)
            lo_v[i] <- qs[1L]; hi_v[i] <- qs[2L]
          }
        }
      }
      item_res$itemRestCorrelation <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    if (item_flags["itemMean"]) {
      ms_list <- lapply(prep$df_safe, jaspStatsNg::js_safe_mean_and_std)
      est_v <- vapply(ms_list, `[[`, numeric(1L), "mean", USE.NAMES = FALSE)
      ses   <- vapply(ms_list, function(m) m$sd / sqrt(m$n), numeric(1L), USE.NAMES = FALSE)
      item_res$itemMean <- list(est = est_v, lower = est_v - z_item * ses, upper = est_v + z_item * ses)
    }

    if (item_flags["itemVar"]) {
      est_v <- vapply(prep$df_safe, jaspStatsNg::js_safe_var, numeric(1L), USE.NAMES = FALSE)
      if (identical(opts$interval_method_var, "chisq")) {
        nv <- colSums(!is.na(prep$df_safe))
        lo_v <- ((nv - 1) * est_v) / stats::qchisq(probs_item[2L], df = nv - 1)
        hi_v <- ((nv - 1) * est_v) / stats::qchisq(probs_item[1L], df = nv - 1)
      } else {
        ses <- apply(prep$df_safe, 2L, .se_var)
        lo_v <- est_v - z_item * ses; hi_v <- est_v + z_item * ses
      }
      item_res$itemVar <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    if (item_flags["itemSd"]) {
      est_v <- vapply(prep$df_safe, jaspStatsNg::js_safe_std, numeric(1L), USE.NAMES = FALSE)
      if (identical(opts$interval_method_var, "chisq")) {
        nv <- colSums(!is.na(prep$df_safe))
        lo_v <- est_v * sqrt((nv - 1) / stats::qchisq(probs_item[2L], df = nv - 1))
        hi_v <- est_v * sqrt((nv - 1) / stats::qchisq(probs_item[1L], df = nv - 1))
      } else {
        ses <- apply(prep$df_safe, 2L, .se_sd)
        lo_v <- est_v - z_item * ses; hi_v <- est_v + z_item * ses
      }
      item_res$itemSd <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    sel_names <- names(which(item_flags))
    item_cols <- list(jaspNg::jasp_col("variable", "Item", "string"))
    item_df <- data.frame(variable = disp_names, stringsAsFactors = FALSE)
    for (nm in sel_names) {
      ov <- unname(item_labels[nm])
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("est_", nm), "Estimate", "number", overtitle = ov)
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("lo_", nm), sprintf("Lower %s%% CI", item_ci_pct), "number", overtitle = ov)
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("hi_", nm), sprintf("Upper %s%% CI", item_ci_pct), "number", overtitle = ov)
      item_df[[paste0("est_", nm)]] <- as.numeric(item_res[[nm]]$est)
      item_df[[paste0("lo_", nm)]]  <- as.numeric(item_res[[nm]]$lower)
      item_df[[paste0("hi_", nm)]]  <- as.numeric(item_res[[nm]]$upper)
    }

    item_fns <- character(0)
    if (length(rev_disp) > 0L) item_fns <- c(item_fns, .reverse_scaled_footnote(rev_disp))
    if (k < 3L && any(item_flags[c("itemDeletedOmega", "itemDeletedAlpha", "itemDeletedLambda2", "itemDeletedSplithalf")])) {
      item_fns <- c(item_fns, "Please enter at least 3 variables for the if item dropped statistics.")
    }
    item_fns <- c(item_fns, item_errors)
    if (item_flags["itemRestCorrelation"] && nzchar(prep$scores_note)) {
      item_fns <- c(item_fns, prep$scores_note)
    }

    report$table(
      id        = "item_table",
      title     = "Frequentist Individual Item Reliability Statistics",
      columns   = item_cols,
      rows      = item_df,
      footnotes = item_fns
    )
  }

  # ── Single-Factor Fit Measures Table ──
  if (isTRUE(opts$scale_omega) && identical(opts$omega_estimation_method, "cfa") &&
      isTRUE(opts$omega_fit_measures) && !is.null(omega_fit_indices)) {
    fit_lbls <- c("Chi-Square", "df", "p.value", "RMSEA", "Lower 90% CI RMSEA", "Upper 90% CI RMSEA", "SRMR")
    report$table(
      id    = "fit_table",
      title = "Fit Measures of Single Factor Model Fit",
      columns = list(
        jaspNg::jasp_col("measure", "Fit measure", "string"),
        jaspNg::jasp_col("value",   "Value",       "number")
      ),
      rows = data.frame(measure = fit_lbls, value = as.numeric(omega_fit_indices), stringsAsFactors = FALSE)
    )
  }

  # ── Standardized Loadings Table ──
  if (isTRUE(opts$scale_omega) && isTRUE(opts$standardized_loadings) && !is.null(omega_loadings)) {
    report$table(
      id    = "loadings_table",
      title = "Standardized Loadings of the Single-Factor Model",
      columns = list(
        jaspNg::jasp_col("variable", "Item",                 "string"),
        jaspNg::jasp_col("loadings", "Standardized loading", "number")
      ),
      rows = data.frame(variable = disp_names, loadings = as.numeric(omega_loadings), stringsAsFactors = FALSE)
    )
  }

  report
}
