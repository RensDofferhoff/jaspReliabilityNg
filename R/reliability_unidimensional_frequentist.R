# Unidimensional Frequentist Reliability analysis for `jaspReliabilityNg`.

ReliabilityUnidimensionalFrequentistOptions <- jaspNg::jasp_options(
  variables                      = jaspNg::opt_vars(default = character(0)),
  ci_level                       = jaspNg::opt_number(default = 0.95),
  scale_omega                    = jaspNg::opt_bool(default = TRUE),
  scale_alpha                    = jaspNg::opt_bool(default = FALSE),
  scale_lambda2                  = jaspNg::opt_bool(default = FALSE),
  scale_splithalf                = jaspNg::opt_bool(default = FALSE),
  average_inter_item_correlation = jaspNg::opt_bool(default = FALSE),
  scale_mean                     = jaspNg::opt_bool(default = FALSE),
  scale_var                      = jaspNg::opt_bool(default = FALSE),
  scale_sd                       = jaspNg::opt_bool(default = FALSE),
  mean_sd_scores_method          = jaspNg::opt_enum(c("sumScores", "meanScores"), default = "sumScores"),
  item_ci_level                  = jaspNg::opt_number(default = 0.95),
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
  df_raw <- view$to_data_frame()[, vars, drop = FALSE]
  n_old <- nrow(df_raw)
  num_df <- as.data.frame(lapply(df_raw, .coerce_to_numeric), stringsAsFactors = FALSE)
  safe_names <- paste0("v", seq_along(vars))
  names(num_df) <- safe_names
  tok_to_safe <- stats::setNames(safe_names, vars)
  safe_to_disp <- stats::setNames(disp_names, safe_names)

  if (identical(na_action, "listwise")) {
    num_df <- num_df[stats::complete.cases(num_df), , drop = FALSE]
  }
  rev_safe <- unname(tok_to_safe[intersect(rev_tokens, vars)])
  if (length(rev_safe) > 0L) {
    bounds <- if (identical(rev_range, "fixed")) c(as.numeric(rev_min), as.numeric(rev_max)) else NULL
    num_df <- .reverse_score_df(num_df, rev_safe, bounds = bounds, safe_to_display = safe_to_disp)
  }

  .check_reliability_data(num_df, disp_names, bayes = FALSE)

  listwise_note <- ""
  if (identical(na_action, "listwise") && n_old > nrow(num_df)) {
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

  data_cov <- stats::cov(num_df, use = use_cases)
  data_cor <- stats::cor(num_df, use = use_cases)
  loadings_note <- .check_loadings_footnote(num_df, disp_names)
  scores_note <- .incomplete_scores_footnote(num_df)

  list(
    df_safe       = num_df,
    k             = as.integer(ncol(num_df)),
    n             = as.integer(nrow(num_df)),
    use_cases     = use_cases,
    pairwise      = pairwise,
    data_cov      = data_cov,
    data_cor      = data_cor,
    listwise_note = listwise_note,
    loadings_note = loadings_note,
    scores_note   = scores_note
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
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_loop()) else run_loop()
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
    for (i in seq_len(n_boot)) out[i, , ] <- stats::cov2cor(boot_cov[i, , ])
    out
  } else {
    boot_cov
  }
  out_v <- numeric(n_boot)
  if (identical(coef_name, "scaleOmega")) {
    miss_arg <- if (isTRUE(pairwise)) "ml" else "listwise"
    for (i in seq_len(n_boot)) {
      if ((i %% 25L) == 0L) jaspNg::jasp_check_cancelled()
      out_v[i] <- if (identical(omega_method, "cfa")) {
        .apply_omega_cov(mats[i, , ], missing = miss_arg)
      } else {
        .apply_omega_pfa(mats[i, , ], loadings = FALSE)
      }
    }
  } else if (identical(coef_name, "scaleAlpha")) {
    for (i in seq_len(n_boot)) out_v[i] <- Bayesrel:::applyalpha(mats[i, , ])
  } else if (identical(coef_name, "scaleLambda2")) {
    for (i in seq_len(n_boot)) out_v[i] <- Bayesrel:::applylambda2(mats[i, , ])
  } else if (identical(coef_name, "scaleSplithalf")) {
    splits <- .odd_even_splits(k)
    for (i in seq_len(n_boot)) out_v[i] <- .splithalf_cor(mats[i, , ], splits = splits, standardized = standardized)
  } else if (identical(coef_name, "averageInterItemCorrelation")) {
    lt <- lower.tri(boot_cov[1L, , ])
    for (i in seq_len(n_boot)) {
      cm <- stats::cov2cor(boot_cov[i, , ])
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

  for (b in seq_len(n_boot)) {
    if ((b %% 25L) == 0L) jaspNg::jasp_check_cancelled()
    m <- boot_cov[b, -drop_idx, -drop_idx, drop = TRUE]
    if (use_cor) m <- stats::cov2cor(m)
    out_v[b] <- switch(
      coef_name,
      itemDeletedOmega = if (identical(omega_method, "cfa")) .apply_omega_cov(m, missing = miss_arg) else .apply_omega_pfa(m, loadings = FALSE),
      itemDeletedAlpha = Bayesrel:::applyalpha(m),
      itemDeletedLambda2 = Bayesrel:::applylambda2(m),
      itemDeletedSplithalf = .splithalf_cor(m, splits = splits, standardized = standardized),
      NA_real_
    )
  }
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
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_loop()) else run_loop()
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
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_loop()) else run_loop()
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
  probs <- (1 + c(-1, 1) * ci_level) / 2
  if (identical(interval_method, "analytic")) {
    out$se <- .se_splithalf(complete, splits, standardized = standardized, scale_threshold = scale_threshold)
    out$conf <- est + out$se * stats::qnorm(probs)
  } else if (!is.null(samples)) {
    s <- samples[is.finite(samples)]
    if (length(s) >= 2L) {
      out$se <- stats::sd(s)
      out$conf <- unname(stats::quantile(s, probs = probs))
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
  ci_level <- .norm_ci(opts$ci_level, 0.95)
  item_ci_level <- .norm_ci(opts$item_ci_level, 0.95)
  ci_pct <- .fmt_ci_pct(ci_level)
  item_ci_pct <- .fmt_ci_pct(item_ci_level)

  # Align item-dropped checkboxes with scale checkboxes (Classic .scaleItemBoxAlign)
  item_omega <- isTRUE(opts$item_deleted_omega) && isTRUE(opts$scale_omega)
  item_alpha <- isTRUE(opts$item_deleted_alpha) && isTRUE(opts$scale_alpha)
  item_l2    <- isTRUE(opts$item_deleted_lambda2) && isTRUE(opts$scale_lambda2)
  item_sh    <- isTRUE(opts$item_deleted_splithalf) && isTRUE(opts$scale_splithalf)

  scale_flags <- c(
    scaleOmega = isTRUE(opts$scale_omega),
    scaleAlpha = isTRUE(opts$scale_alpha),
    scaleLambda2 = isTRUE(opts$scale_lambda2),
    scaleSplithalf = isTRUE(opts$scale_splithalf),
    averageInterItemCorrelation = isTRUE(opts$average_inter_item_correlation),
    scaleMean = isTRUE(opts$scale_mean),
    scaleVar = isTRUE(opts$scale_var),
    scaleSd = isTRUE(opts$scale_sd)
  )
  scale_labels <- c(
    scaleOmega = "McDonald's \u03c9",
    scaleAlpha = "Cronbach's \u03b1",
    scaleLambda2 = "Guttman's \u03bb2",
    scaleSplithalf = "Split-half coefficient",
    averageInterItemCorrelation = "Average interitem correlation",
    scaleMean = "Mean",
    scaleVar = "Variance",
    scaleSd = "SD"
  )
  item_flags <- c(
    itemDeletedOmega = item_omega,
    itemDeletedAlpha = item_alpha,
    itemDeletedLambda2 = item_l2,
    itemDeletedSplithalf = item_sh,
    itemRestCorrelation = isTRUE(opts$item_rest_correlation),
    itemMean = isTRUE(opts$item_mean),
    itemVar = isTRUE(opts$item_var),
    itemSd = isTRUE(opts$item_sd)
  )
  item_labels <- c(
    itemDeletedOmega = "McDonald's \u03c9 (if item dropped)",
    itemDeletedAlpha = "Cronbach's \u03b1 (if item dropped)",
    itemDeletedLambda2 = "Guttman's \u03bb2 (if item dropped)",
    itemDeletedSplithalf = "Split-half coefficient (if item dropped)",
    itemRestCorrelation = "Item-rest correlation",
    itemMean = "Mean",
    itemVar = "Variance",
    itemSd = "SD"
  )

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
                 columns = scale_cols, rows = list(), footnotes = .make_fn(fn, prefix = "ruf_fn"))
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
  z_scale <- stats::qnorm(probs_scale[2L])
  z_item  <- stats::qnorm(probs_item[2L])

  # ── Compute Scale Statistics ──
  scale_rows <- list()
  scale_errors <- character(0)
  omega_fit_indices <- NULL
  omega_loadings <- NULL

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
          se <- om$se
          lo <- om$omega_lower
          hi <- om$omega_upper
        } else {
          samp <- .step_ruf_boot_scale_samples(boot_cov, "scaleOmega", "cfa", is_std, prep$pairwise)
          if (sum(!is.na(samp)) >= 2L) {
            qs <- stats::quantile(samp, probs = probs_scale, na.rm = TRUE)
            lo <- qs[1L]; hi <- qs[2L]; se <- stats::sd(samp, na.rm = TRUE)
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
          if (sum(!is.na(samp)) >= 2L) {
            qs <- stats::quantile(samp, probs = probs_scale, na.rm = TRUE)
            lo <- qs[1L]; hi <- qs[2L]; se <- stats::sd(samp, na.rm = TRUE)
          } else {
            scale_errors <- c(scale_errors, "Omega interval calculation with PFA failed.")
          }
        }
      }
    }
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = scale_labels["scaleOmega"], estimate = .num_or_null(est),
      se = .num_or_null(se), lower = .num_or_null(lo), upper = .num_or_null(hi)
    )
  }

  pairwise_alpha_note_added <- FALSE
  if (scale_flags["scaleAlpha"]) {
    est <- as.numeric(Bayesrel:::applyalpha(cc))
    if (is_boot) {
      samp <- .step_ruf_boot_scale_samples(boot_cov, "scaleAlpha", opts$omega_estimation_method, is_std, prep$pairwise)
      qs <- stats::quantile(samp, probs = probs_scale, na.rm = TRUE)
      se <- stats::sd(samp, na.rm = TRUE); lo <- qs[1L]; hi <- qs[2L]
    } else if (prep$pairwise) {
      se <- lo <- hi <- NA_real_
      pairwise_alpha_note_added <- TRUE
      scale_errors <- c(scale_errors, "The analytic confidence interval is not available for coefficient alpha/lambda2 when data contain missings and pairwise complete observations are used. Try changing to 'Delete listwise' within 'Advanced Options'.")
    } else {
      se <- .se_lambda3(dt_use, scale_threshold = scale_thr)
      lo <- est - z_scale * se; hi <- est + z_scale * se
    }
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = scale_labels["scaleAlpha"], estimate = .num_or_null(est),
      se = .num_or_null(se), lower = .num_or_null(lo), upper = .num_or_null(hi)
    )
  }

  if (scale_flags["scaleLambda2"]) {
    est <- as.numeric(Bayesrel:::applylambda2(cc))
    if (is_boot) {
      samp <- .step_ruf_boot_scale_samples(boot_cov, "scaleLambda2", opts$omega_estimation_method, is_std, prep$pairwise)
      qs <- stats::quantile(samp, probs = probs_scale, na.rm = TRUE)
      se <- stats::sd(samp, na.rm = TRUE); lo <- qs[1L]; hi <- qs[2L]
    } else if (prep$pairwise) {
      se <- lo <- hi <- NA_real_
      if (!pairwise_alpha_note_added) {
        scale_errors <- c(scale_errors, "The analytic confidence interval is not available for coefficient alpha/lambda2 when data contain missings and pairwise complete observations are used. Try changing to 'Delete listwise' within 'Advanced Options'.")
      }
    } else {
      se <- .se_lambda2(dt_use, scale_threshold = scale_thr)
      lo <- est - z_scale * se; hi <- est + z_scale * se
    }
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = scale_labels["scaleLambda2"], estimate = .num_or_null(est),
      se = .num_or_null(se), lower = .num_or_null(lo), upper = .num_or_null(hi)
    )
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
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = scale_labels["scaleSplithalf"], estimate = .num_or_null(sh$est),
      se = .num_or_null(sh$se), lower = .num_or_null(sh$conf[1L]), upper = .num_or_null(sh$conf[2L])
    )
  }

  if (scale_flags["averageInterItemCorrelation"]) {
    est <- mean(prep$data_cor[lower.tri(prep$data_cor)])
    if (is_boot) {
      samp <- .step_ruf_boot_scale_samples(boot_cov, "averageInterItemCorrelation", opts$omega_estimation_method, is_std, prep$pairwise)
      qs <- stats::quantile(samp, probs = probs_scale, na.rm = TRUE)
      se <- stats::sd(samp, na.rm = TRUE); lo <- qs[1L]; hi <- qs[2L]
    } else if (prep$pairwise) {
      se <- lo <- hi <- NA_real_
      scale_errors <- c(scale_errors, "The analytic confidence interval is not available for the average interitem correlation when data contain missings and pairwise complete observations are used. Try changing to 'Delete listwise' within 'Advanced Options'.")
    } else {
      se <- .se_avg_inter_item_cor(dt_use, scale_threshold = scale_thr)
      lo <- est - z_scale * se; hi <- est + z_scale * se
    }
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = scale_labels["averageInterItemCorrelation"], estimate = .num_or_null(est),
      se = .num_or_null(se), lower = .num_or_null(lo), upper = .num_or_null(hi)
    )
  }

  if (scale_flags["scaleMean"]) {
    xx <- .scale_scores(prep$df_safe, opts$mean_sd_scores_method)
    if (length(xx) < .min_complete_rows) {
      est <- se <- lo <- hi <- NA_real_
    } else {
      est <- mean(xx); se <- stats::sd(xx) / sqrt(length(xx))
      lo <- est - z_scale * se; hi <- est + z_scale * se
    }
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = scale_labels["scaleMean"], estimate = .num_or_null(est),
      se = .num_or_null(se), lower = .num_or_null(lo), upper = .num_or_null(hi)
    )
  }

  if (scale_flags["scaleVar"]) {
    xx <- .scale_scores(prep$df_safe, opts$mean_sd_scores_method)
    nx <- length(xx)
    if (nx < .min_complete_rows) {
      est <- se <- lo <- hi <- NA_real_
    } else {
      est <- stats::var(xx)
      if (identical(opts$interval_method_var, "chisq")) {
        se <- est * sqrt(2 / (nx - 1))
        lo <- ((nx - 1) * est) / stats::qchisq(probs_scale[2L], df = nx - 1)
        hi <- ((nx - 1) * est) / stats::qchisq(probs_scale[1L], df = nx - 1)
      } else {
        se <- .se_var(xx)
        lo <- est - z_scale * se; hi <- est + z_scale * se
      }
    }
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = scale_labels["scaleVar"], estimate = .num_or_null(est),
      se = .num_or_null(se), lower = .num_or_null(lo), upper = .num_or_null(hi)
    )
  }

  if (scale_flags["scaleSd"]) {
    xx <- .scale_scores(prep$df_safe, opts$mean_sd_scores_method)
    nx <- length(xx)
    if (nx < .min_complete_rows) {
      est <- se <- lo <- hi <- NA_real_
    } else {
      est <- stats::sd(xx)
      se <- .se_sd(xx)
      if (identical(opts$interval_method_var, "chisq")) {
        lo <- sqrt(((nx - 1) * est^2) / stats::qchisq(probs_scale[2L], df = nx - 1))
        hi <- sqrt(((nx - 1) * est^2) / stats::qchisq(probs_scale[1L], df = nx - 1))
      } else {
        lo <- est - z_scale * se; hi <- est + z_scale * se
      }
    }
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = scale_labels["scaleSd"], estimate = .num_or_null(est),
      se = .num_or_null(se), lower = .num_or_null(lo), upper = .num_or_null(hi)
    )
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
    footnotes = .make_fn(scale_fns, prefix = "ruf_scale")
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
              qs <- stats::quantile(si, probs = probs_item, na.rm = TRUE)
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
              qs <- stats::quantile(si, probs = probs_item, na.rm = TRUE)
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
          est_v[i] <- as.numeric(Bayesrel:::applyalpha(cc[-i, -i, drop = FALSE]))
          if (!is_boot) {
            if (prep$pairwise) {
              item_pw_note <- TRUE
            } else {
              se <- .se_lambda3(dt_use[, -i, drop = FALSE], scale_threshold = scale_thr)
              lo_v[i] <- est_v[i] - z_item * se; hi_v[i] <- est_v[i] + z_item * se
            }
          } else {
            si <- .step_ruf_boot_item_samples(boot_cov, i, "itemDeletedAlpha", opts$omega_estimation_method, is_std, prep$pairwise)
            qs <- stats::quantile(si, probs = probs_item, na.rm = TRUE)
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
          est_v[i] <- as.numeric(Bayesrel:::applylambda2(cc[-i, -i, drop = FALSE]))
          if (!is_boot) {
            if (prep$pairwise) {
              pw_l2 <- TRUE
            } else {
              se <- .se_lambda2(dt_use[, -i, drop = FALSE], scale_threshold = scale_thr)
              lo_v[i] <- est_v[i] - z_item * se; hi_v[i] <- est_v[i] + z_item * se
            }
          } else {
            si <- .step_ruf_boot_item_samples(boot_cov, i, "itemDeletedLambda2", opts$omega_estimation_method, is_std, prep$pairwise)
            qs <- stats::quantile(si, probs = probs_item, na.rm = TRUE)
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
          r_val <- as.numeric(stats::cor(s1, s2, use = prep$use_cases))
          est_v[i] <- r_val
          if (!is_boot) {
            cf <- .conf_cor_z(r_val, sum(stats::complete.cases(s1, s2)), item_ci_level)
            lo_v[i] <- cf[1L]; hi_v[i] <- cf[2L]
          } else {
            qs <- stats::quantile(ir_boot[, i], probs = probs_item, na.rm = TRUE)
            lo_v[i] <- qs[1L]; hi_v[i] <- qs[2L]
          }
        }
      }
      item_res$itemRestCorrelation <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    if (item_flags["itemMean"]) {
      est_v <- colMeans(prep$df_safe, na.rm = TRUE)
      sds <- apply(prep$df_safe, 2L, stats::sd, na.rm = TRUE)
      ses <- sds / sqrt(colSums(!is.na(prep$df_safe)))
      item_res$itemMean <- list(est = est_v, lower = est_v - z_item * ses, upper = est_v + z_item * ses)
    }

    if (item_flags["itemVar"]) {
      est_v <- apply(prep$df_safe, 2L, stats::var, na.rm = TRUE)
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
      est_v <- apply(prep$df_safe, 2L, stats::sd, na.rm = TRUE)
      if (identical(opts$interval_method_var, "chisq")) {
        nv <- colSums(!is.na(prep$df_safe))
        lo_v <- sqrt(((nv - 1) * est_v^2) / stats::qchisq(probs_item[2L], df = nv - 1))
        hi_v <- sqrt(((nv - 1) * est_v^2) / stats::qchisq(probs_item[1L], df = nv - 1))
      } else {
        ses <- apply(prep$df_safe, 2L, .se_sd)
        lo_v <- est_v - z_item * ses; hi_v <- est_v + z_item * ses
      }
      item_res$itemSd <- list(est = est_v, lower = lo_v, upper = hi_v)
    }

    sel_names <- names(which(item_flags))
    item_cols <- list(jaspNg::jasp_col("variable", "Item", "string"))
    for (nm in sel_names) {
      ov <- unname(item_labels[nm])
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("est_", nm), "Estimate", "number", overtitle = ov)
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("lo_", nm), sprintf("Lower %s%% CI", item_ci_pct), "number", overtitle = ov)
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("hi_", nm), sprintf("Upper %s%% CI", item_ci_pct), "number", overtitle = ov)
    }
    item_rows <- lapply(seq_len(k), function(i) {
      r <- list(variable = disp_names[i])
      for (nm in sel_names) {
        r[[paste0("est_", nm)]] <- .num_or_null(item_res[[nm]]$est[i])
        r[[paste0("lo_", nm)]]  <- .num_or_null(item_res[[nm]]$lower[i])
        r[[paste0("hi_", nm)]]  <- .num_or_null(item_res[[nm]]$upper[i])
      }
      r
    })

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
      rows      = item_rows,
      footnotes = .make_fn(item_fns, prefix = "ruf_item")
    )
  }

  # ── Single-Factor Fit Measures Table ──
  if (isTRUE(opts$scale_omega) && identical(opts$omega_estimation_method, "cfa") &&
      isTRUE(opts$omega_fit_measures) && !is.null(omega_fit_indices)) {
    fit_lbls <- c("Chi-Square", "df", "p.value", "RMSEA", "Lower 90% CI RMSEA", "Upper 90% CI RMSEA", "SRMR")
    fit_rows <- lapply(seq_along(fit_lbls), function(i) {
      list(measure = fit_lbls[i], value = .num_or_null(omega_fit_indices[i]))
    })
    report$table(
      id    = "fit_table",
      title = "Fit Measures of Single Factor Model Fit",
      columns = list(
        jaspNg::jasp_col("measure", "Fit measure", "string"),
        jaspNg::jasp_col("value",   "Value",       "number")
      ),
      rows = fit_rows
    )
  }

  # ── Standardized Loadings Table ──
  if (isTRUE(opts$scale_omega) && isTRUE(opts$standardized_loadings) && !is.null(omega_loadings)) {
    load_rows <- lapply(seq_along(disp_names), function(i) {
      list(variable = disp_names[i], loadings = .num_or_null(omega_loadings[i]))
    })
    report$table(
      id    = "loadings_table",
      title = "Standardized Loadings of the Single-Factor Model",
      columns = list(
        jaspNg::jasp_col("variable", "Item",                 "string"),
        jaspNg::jasp_col("loadings", "Standardized loading", "number")
      ),
      rows = load_rows
    )
  }

  report
}
