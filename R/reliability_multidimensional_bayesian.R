# Multidimensional Bayesian Reliability analysis for `jaspReliabilityNg`.

ReliabilityMultidimensionalBayesianOptions <- jaspNg::jasp_options(
  factors                        = jaspNg::opt_list(
    default = list(),
    item_schema = jaspNg::jasp_options(
      indicators = jaspNg::opt_vars(default = character(0)),
      name       = jaspNg::opt_string(default = ""),
      title      = jaspNg::opt_string(default = "")
    )
  ),
  model_type                     = jaspNg::opt_enum(c("secondOrder", "biFactor", "correlated"), default = "secondOrder"),
  ci_level                       = jaspNg::opt_ci(default = 0.95),
  mean_sd_scores_method          = jaspNg::opt_enum(c("sumScores", "meanScores"), default = "sumScores"),
  item_dropped_omega_t           = jaspNg::opt_bool(default = FALSE),
  item_dropped_omega_h           = jaspNg::opt_bool(default = FALSE),
  item_rest_correlation          = jaspNg::opt_bool(default = FALSE),
  posterior_plot                 = jaspNg::opt_bool(default = FALSE),
  posterior_plot_fixed_range     = jaspNg::opt_bool(default = FALSE),
  posterior_plot_prior_displayed = jaspNg::opt_bool(default = FALSE),
  probability_table              = jaspNg::opt_bool(default = FALSE),
  probability_table_lower_bound  = jaspNg::opt_number(default = 0.70, min = 0.0, max = 1.0),
  probability_table_upper_bound  = jaspNg::opt_number(default = 0.90, min = 0.0, max = 1.0),
  posterior_plot_shaded          = jaspNg::opt_bool(default = FALSE),
  posterior_predictive_check     = jaspNg::opt_bool(default = FALSE),
  fit_measures                   = jaspNg::opt_bool(default = FALSE),
  fit_measures_ci_level          = jaspNg::opt_ci(default = 0.90),
  fit_measures_cutoff_rmsea      = jaspNg::opt_number(default = 0.08, min = 0.0, max = 1.0),
  reverse_scaled_items           = jaspNg::opt_vars(default = character(0)),
  ig_shape_manifest              = jaspNg::opt_int(default = 2L, min = 0L, max = 100L),
  ig_scale_manifest              = jaspNg::opt_int(default = 1L, min = 0L, max = 100L),
  load_mean_manifest             = jaspNg::opt_number(default = 0.0, min = -10.0, max = 10.0),
  load_scale_manifest            = jaspNg::opt_number(default = 1.0, min = 0.0, max = 100.0),
  ig_shape_latent                = jaspNg::opt_int(default = 2L, min = 0L, max = 100L),
  ig_scale_latent                = jaspNg::opt_int(default = 1L, min = 0L, max = 100L),
  load_mean_latent               = jaspNg::opt_number(default = 0.0, min = -10.0, max = 10.0),
  load_scale_latent              = jaspNg::opt_number(default = 2.5, min = 0.0, max = 100.0),
  ig_shape_g_factor              = jaspNg::opt_int(default = 2L, min = 1L, max = 100L),
  ig_scale_g_factor              = jaspNg::opt_number(default = 1.0, min = 0.0, max = 100.0),
  latent_cor_df                  = jaspNg::opt_int(default = 2L, min = 1L, max = 1000L),
  samples                        = jaspNg::opt_int(default = 2000L, min = 100L),
  burnin                         = jaspNg::opt_int(default = 200L, min = 1L),
  thinning                       = jaspNg::opt_int(default = 1L, min = 1L),
  chains                         = jaspNg::opt_int(default = 3L, min = 2L),
  r_hat                          = jaspNg::opt_bool(default = FALSE),
  trace_plot                     = jaspNg::opt_bool(default = FALSE),
  set_seed                       = jaspNg::opt_bool(default = FALSE),
  seed                           = jaspNg::opt_int(default = 1234L, min = 1L),
  samples_saving_disabled        = jaspNg::opt_bool(default = FALSE),
  point_estimate                 = jaspNg::opt_enum(c("mean", "median"), default = "mean"),
  na_action                      = jaspNg::opt_enum(c("imputation", "listwise"), default = "imputation")
)

.rmb_analysis_data <- function(df, na_action) {
  if (!identical(na_action, "listwise")) df else df[stats::complete.cases(df), , drop = FALSE]
}

.step_rmb_prep <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, all_items, disp_names, rev_tokens, na_action, samples, burnin, thinning) {
  df_raw <- view$to_data_frame()[, all_items, drop = FALSE]
  num_df <- as.data.frame(lapply(df_raw, .coerce_to_numeric), stringsAsFactors = FALSE)
  safe_names <- paste0("v", seq_along(all_items))
  names(num_df) <- safe_names
  tok_to_safe <- stats::setNames(safe_names, all_items)
  safe_to_disp <- stats::setNames(disp_names, safe_names)

  rev_safe <- unname(tok_to_safe[intersect(rev_tokens, all_items)])
  if (length(rev_safe) > 0L) {
    num_df <- .reverse_score_df(num_df, rev_safe, bounds = NULL, safe_to_display = safe_to_disp)
  }

  ana_df <- .rmb_analysis_data(num_df, na_action)
  .check_reliability_data(ana_df, disp_names, bayes = TRUE, samples = samples, burnin = burnin, thinning = thinning)

  list(
    df_safe     = num_df,
    ana_df      = ana_df,
    safe_names  = safe_names,
    tok_to_safe = tok_to_safe
  )
}

.rmb_fit_bomegas <- function(mat, syntax, model_type, n_factors, samples, burnin, thinning, chains,
                             na_action, priors, seed = NULL) {
  missing_arg <- if (identical(na_action, "listwise")) "listwise" else "impute"
  b0 <- priors$ig_scale_manifest
  c0 <- priors$ig_shape_latent
  # Bayesrel 0.8.0 swaps b0 and c0 argument ordering internally (upstream workaround)
  if (utils::packageVersion("Bayesrel") == "0.8.0") {
    b0 <- priors$ig_shape_latent
    c0 <- priors$ig_scale_manifest
  }
  correlated <- identical(model_type, "correlated")
  p0 <- if (correlated) max(priors$latent_cor_df, n_factors) else 2 * priors$ig_shape_g_factor
  R0 <- if (correlated) NA else 2 * priors$ig_scale_g_factor

  run_it <- function() {
    cb <- function() jaspNg::jasp_check_cancelled()
    fit <- NULL
    utils::capture.output(
      fit <- try(Bayesrel::bomegas(
        data             = as.matrix(mat),
        model            = syntax,
        model.type       = model_type,
        n.iter           = samples,
        n.burnin         = burnin,
        n.chains         = chains,
        thin             = thinning,
        interval         = 0.95,
        missing          = missing_arg,
        a0               = priors$ig_shape_manifest,
        b0               = b0,
        l0               = priors$load_mean_manifest,
        A0               = priors$load_scale_manifest,
        c0               = c0,
        d0               = priors$ig_scale_latent,
        beta0            = priors$load_mean_latent,
        B0               = priors$load_scale_latent,
        p0               = p0,
        R0               = R0,
        param.out        = FALSE,
        callback         = cb,
        disableMcmcCheck = TRUE
      ), silent = TRUE)
    )
    if (inherits(fit, "try-error")) {
      return(list(ok = FALSE, error = as.character(conditionMessage(attr(fit, "condition")))))
    }
    list(ok = TRUE, fit = fit)
  }
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_it()) else run_it()
}

.step_rmb_fit <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, syntax, model_type, n_factors, samples, burnin, thinning, chains, na_action, priors, seed) {
  .rmb_fit_bomegas(prep$df_safe, syntax, model_type, n_factors, samples, burnin, thinning, chains,
                   na_action, priors, seed = seed)
}

.step_rmb_item_dropped_one <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, drop_safe_item, red_syntax, red_n_factors, model_type, samples, burnin, thinning, chains,
    na_action, priors, omh_est, seed) {
  red_mat <- prep$df_safe[, setdiff(prep$safe_names, drop_safe_item), drop = FALSE]
  res <- .rmb_fit_bomegas(red_mat, red_syntax, model_type, red_n_factors, samples, burnin, thinning, chains,
                          na_action, priors, seed = seed)
  if (!isTRUE(res$ok)) return(list(omt = NULL, omh = NULL))
  list(
    omt = as.vector(res$fit$omega_t$chains),
    omh = if (isTRUE(omh_est) && !is.null(res$fit$omega_h$chains)) as.vector(res$fit$omega_h$chains) else NULL
  )
}

.step_rmb_fit_measures <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    prep, fit_obj, ci_fit, cutoff_rmsea) {
  fit_data <- prep$ana_df
  imputed <- anyNA(fit_data)
  if (imputed) {
    obs_cov <- stats::cov(fit_data, use = "pairwise.complete.obs")
    if (any(!is.finite(obs_cov))) {
      return(list(ok = FALSE, error = "B-SRMR requires at least two paired observations for each pair of items."))
    }
    implied <- fit_obj$implCovs
    srmr_samp <- apply(implied, 1L, .srmr_calc, cdat = obs_cov)
    return(list(
      ok            = TRUE,
      imputed       = TRUE,
      LR            = NA_real_,
      srmr_pointEst = .srmr_calc(obs_cov, apply(implied, c(2L, 3L), mean)),
      srmr_samp     = as.numeric(srmr_samp),
      rmsea_pointEst = NA_real_,
      rmsea_ci      = c(NA_real_, NA_real_),
      p_rmsea       = NA_real_
    ))
  }
  out <- try(Bayesrel::multiFit(fit_obj, data = as.matrix(fit_data), ppc = FALSE,
                                cutoff = cutoff_rmsea, ci = ci_fit), silent = TRUE)
  if (inherits(out, "try-error")) {
    return(list(ok = FALSE, error = as.character(conditionMessage(attr(out, "condition")))))
  }
  list(
    ok             = TRUE,
    imputed        = FALSE,
    LR             = as.numeric(out$LR),
    srmr_pointEst  = as.numeric(out$srmr_pointEst),
    srmr_samp      = as.numeric(out$srmr_samp),
    rmsea_pointEst = as.numeric(out$rmsea_pointEst),
    rmsea_ci       = as.numeric(out$rmsea_ci),
    p_rmsea        = as.numeric(out$p_rmsea)
  )
}

.rmb_prior_samples_impl <- function(fit_obj, seed = NULL) {
  prior_fn <- switch(
    fit_obj$model.type,
    "second-order" = Bayesrel:::omegasSecoPrior,
    "bi-factor"    = Bayesrel:::omegasBifPrior,
    "correlated"   = Bayesrel:::omegasCorrPrior,
    NULL
  )
  if (is.null(prior_fn)) return(NULL)
  run_it <- function() {
    ps <- try(prior_fn(fit_obj, nsamp = 2000L), silent = TRUE)
    if (inherits(ps, "try-error")) NULL else ps
  }
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_it()) else run_it()
}

.step_rmb_prior_samples <- jaspNg::jasp_step(cache = "always") %jasp% function(fit_obj, seed) {
  .rmb_prior_samples_impl(fit_obj, seed = seed)
}

.rmb_ppc_impl <- function(prep, impl_covs, na_action, seed = NULL) {
  pairwise <- !identical(na_action, "listwise")
  cdat <- stats::cov(prep$ana_df, use = if (pairwise) "pairwise.complete.obs" else "complete.obs")
  if (any(!is.finite(cdat))) {
    return(list(ok = FALSE, error = "The posterior predictive check requires at least two paired observations for each pair of items."))
  }
  k <- ncol(cdat)
  n <- nrow(prep$ana_df)
  nsamp <- dim(impl_covs)[1L]
  run_it <- function() {
    ee_impl <- matrix(0, nsamp, k)
    for (i in seq_len(nsamp)) {
      if ((i %% 100L) == 0L) jaspNg::jasp_check_cancelled()
      dtmp <- MASS::mvrnorm(n, rep(0, k), impl_covs[i, , ])
      ee_impl[i, ] <- eigen(stats::cov(dtmp), only.values = TRUE)$values
    }
    list(
      ok  = TRUE,
      obs = eigen(cdat, only.values = TRUE)$values,
      lo  = apply(ee_impl, 2L, stats::quantile, probs = 0.025),
      hi  = apply(ee_impl, 2L, stats::quantile, probs = 0.975)
    )
  }
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_it()) else run_it()
}

.step_rmb_ppc <- jaspNg::jasp_step(cache = "always") %jasp% function(prep, impl_covs, na_action, seed) {
  .rmb_ppc_impl(prep, impl_covs, na_action, seed = seed)
}

#' @export
reliabilityMultidimensionalBayesian <- jaspNg::jasp_analysis(
  "reliabilityMultidimensionalBayesian",
  options    = ReliabilityMultidimensionalBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  factors <- opts$factors
  all_items <- .multidim_get_items(factors)
  ready <- .multidim_ready(factors)
  model_type <- opts$model_type
  ci_level <- opts$ci_level
  ci_pct <- .fmt_ci_pct(ci_level)
  ci_over <- sprintf("%s%% CI", ci_pct)
  pt_method <- opts$point_estimate
  pt_hdr <- if (identical(pt_method, "mean")) "Posterior mean" else "Posterior median"

  scale_cols <- list(
    jaspNg::jasp_col("coefficient", "Coefficient", "string"),
    jaspNg::jasp_col("estimate",    pt_hdr,        "number"),
    jaspNg::jasp_col("lower",       "Lower",       "number", overtitle = ci_over),
    jaspNg::jasp_col("upper",       "Upper",       "number", overtitle = ci_over)
  )
  if (isTRUE(opts$r_hat)) scale_cols[[length(scale_cols) + 1L]] <- jaspNg::jasp_col("rHat", "R-hat", "number")

  if (!ready) {
    fn <- if (identical(model_type, "biFactor")) {
      "Please assign at least two factors with at least three items each."
    } else {
      "Please assign at least two factors with at least two items each."
    }
    report$table(id = "scale_table", title = "Bayesian Scale Reliability Statistics",
                 columns = scale_cols, rows = list(), footnotes = fn)
    return(report)
  }

  if (identical(model_type, "biFactor") && .multidim_has_cross_loadings(factors)) {
    jaspNg::jasp_validation_error("The bi-factor model does not support items that load on more than one factor. Assign each item to a single factor, or select the second-order or correlated-factors model.")
  }
  bf_err <- .multidim_bifactor_error(factors, model_type, bayesian = TRUE)
  if (!is.null(bf_err)) jaspNg::jasp_validation_error(bf_err)

  view <- data$select(all_items)
  disp_names <- .disp_names(data, all_items)
  rev_tokens <- opts$reverse_scaled_items
  rev_disp <- .disp_names(data, intersect(rev_tokens, all_items))

  n_samp <- as.integer(opts$samples)
  n_burn <- as.integer(opts$burnin)
  n_thin <- as.integer(opts$thinning)
  n_ch   <- as.integer(opts$chains)
  set_seed <- isTRUE(opts$set_seed)
  seed <- as.integer(opts$seed)

  prep <- .step_rmb_prep(view, all_items, disp_names, rev_tokens, opts$na_action, n_samp, n_burn, n_thin)
  syntax <- .multidim_build_syntax(factors, prep$tok_to_safe)
  n_factors <- length(.multidim_factor_sizes(factors))
  priors <- list(
    ig_shape_manifest   = as.integer(opts$ig_shape_manifest),
    ig_scale_manifest   = as.integer(opts$ig_scale_manifest),
    load_mean_manifest  = as.numeric(opts$load_mean_manifest),
    load_scale_manifest = as.numeric(opts$load_scale_manifest),
    ig_shape_latent     = as.integer(opts$ig_shape_latent),
    ig_scale_latent     = as.integer(opts$ig_scale_latent),
    load_mean_latent    = as.numeric(opts$load_mean_latent),
    load_scale_latent   = as.numeric(opts$load_scale_latent),
    ig_shape_g_factor   = as.integer(opts$ig_shape_g_factor),
    ig_scale_g_factor   = as.numeric(opts$ig_scale_g_factor),
    latent_cor_df       = as.integer(opts$latent_cor_df)
  )

  fit_res <- if (set_seed) {
    .step_rmb_fit(prep, syntax, model_type, n_factors, n_samp, n_burn, n_thin, n_ch, opts$na_action, priors, seed)
  } else {
    .rmb_fit_bomegas(prep$df_safe, syntax, model_type, n_factors, n_samp, n_burn, n_thin, n_ch, opts$na_action, priors, seed = NULL)
  }
  if (!isTRUE(fit_res$ok)) jaspNg::jasp_validation_error(fit_res$error)
  fit <- fit_res$fit

  has_omh <- .multidim_has_omega_h(model_type)
  omh_est <- .multidim_omega_h_estimable(factors, model_type)
  omt_lbl <- "McDonald's \u03c9\u209c"
  omh_lbl <- "McDonald's \u03c9\u2095"

  # 1. Scale Table
  make_coef_row <- function(lbl, chains) {
    est <- .point_est_val(as.vector(chains), pt_method)
    hpd <- .hpd_coda(as.vector(chains), prob = ci_level)
    r <- list(coefficient = lbl, estimate = .num_or_null(est),
              lower = .num_or_null(hpd[1L]), upper = .num_or_null(hpd[2L]))
    if (isTRUE(opts$r_hat)) r$rHat <- .num_or_null(.rhat_chains(chains, autoburnin = FALSE))
    r
  }
  make_stat_row <- function(lbl, val) {
    r <- list(coefficient = lbl, estimate = .num_or_null(val), lower = NULL, upper = NULL)
    if (isTRUE(opts$r_hat)) r$rHat <- NULL
    r
  }

  scale_rows <- list(make_coef_row(omt_lbl, fit$omega_t$chains))
  scale_fns <- character(0)
  if (omh_est) {
    scale_rows[[length(scale_rows) + 1L]] <- make_coef_row(omh_lbl, fit$omega_h$chains)
  } else if (has_omh) {
    scale_rows[[length(scale_rows) + 1L]] <- make_stat_row(omh_lbl, NA_real_)
    scale_fns <- c(scale_fns, "McDonald's \u03c9\u2095 is not reported because it is not identified with only two group factors: the loadings of the general factor are determined only up to their product, so the data carry no information about it. Assign the items to at least three group factors, or choose the bi-factor model. McDonald's \u03c9\u209c is unaffected.")
  } else {
    scale_fns <- c(scale_fns, "McDonald's \u03c9\u2095 is shown only for the second-order and bi-factor models, not the correlated-factors model.")
  }

  pairwise <- !identical(opts$na_action, "listwise")
  cc <- stats::cor(prep$df_safe, use = if (pairwise) "pairwise.complete.obs" else "complete.obs")
  scale_rows[[length(scale_rows) + 1L]] <- make_stat_row("Average interitem correlation", mean(cc[lower.tri(cc)]))
  scale_rows[[length(scale_rows) + 1L]] <- make_stat_row("Mean", .score_statistic(prep$ana_df, opts$mean_sd_scores_method, mean))
  scale_rows[[length(scale_rows) + 1L]] <- make_stat_row("SD",   .score_statistic(prep$ana_df, opts$mean_sd_scores_method, stats::sd))
  inc_note <- .incomplete_scores_footnote(prep$ana_df)
  if (nzchar(inc_note)) scale_fns <- c(scale_fns, inc_note)

  report$table(
    id        = "scale_table",
    title     = "Bayesian Scale Reliability Statistics",
    columns   = scale_cols,
    rows      = scale_rows,
    footnotes = scale_fns
  )

  # 2. Individual Item Table
  show_ot <- isTRUE(opts$item_dropped_omega_t)
  show_oh <- isTRUE(opts$item_dropped_omega_h) && has_omh
  show_ir <- isTRUE(opts$item_rest_correlation)
  if (show_ot || show_oh || show_ir) {
    k <- length(all_items)
    omt_list <- vector("list", k)
    omh_list <- vector("list", k)
    item_fns <- character(0)

    if (show_ot || show_oh) {
      # Loop OUTSIDE cached step per dropped item
      for (i in seq_len(k)) {
        red_factors <- lapply(factors, function(f) {
          list(
            indicators = setdiff(f$indicators, all_items[i]),
            name       = f$name,
            title      = f$title
          )
        })
        if (!.multidim_ready(red_factors) || !is.null(.multidim_bifactor_error(red_factors, model_type, bayesian = TRUE))) {
          next
        }
        red_syn <- .multidim_build_syntax(red_factors, prep$tok_to_safe)
        red_nf  <- length(.multidim_factor_sizes(red_factors))
        r_i <- if (set_seed) {
          .step_rmb_item_dropped_one(prep, prep$safe_names[i], red_syn, red_nf, model_type,
                                     n_samp, n_burn, n_thin, n_ch, opts$na_action, priors, omh_est, seed)
        } else {
          red_mat <- prep$df_safe[, setdiff(prep$safe_names, prep$safe_names[i]), drop = FALSE]
          rf <- .rmb_fit_bomegas(red_mat, red_syn, model_type, red_nf, n_samp, n_burn, n_thin, n_ch, opts$na_action, priors, seed = NULL)
          if (isTRUE(rf$ok)) {
            list(omt = as.vector(rf$fit$omega_t$chains),
                 omh = if (omh_est && !is.null(rf$fit$omega_h$chains)) as.vector(rf$fit$omega_h$chains) else NULL)
          } else list(omt = NULL, omh = NULL)
        }
        omt_list[[i]] <- r_i$omt
        omh_list[[i]] <- r_i$omh
      }
    }

    summarize_ch <- function(ch) {
      if (is.null(ch)) return(c(NA_real_, NA_real_, NA_real_))
      c(.point_est_val(ch, pt_method), .hpd_coda(ch, prob = ci_level))
    }
    omt_sum <- if (show_ot) vapply(omt_list, summarize_ch, numeric(3L)) else NULL
    omh_sum <- if (show_oh) vapply(omh_list, summarize_ch, numeric(3L)) else NULL

    if (show_ot || show_oh) {
      if (anyNA(c(if (show_ot) omt_sum[1L, ], if (show_oh && omh_est) omh_sum[1L, ]))) {
        item_fns <- c(item_fns, if (identical(model_type, "biFactor")) {
          "Empty cells indicate that the model could not be estimated without this item. A bi-factor group would be left with fewer than three items, both groups of a two-group model would be left with only three items, or the refit failed."
        } else {
          "Empty cells indicate that the model could not be estimated without this item, for instance because a factor would be left with fewer than two items."
        })
      }
    }

    ir_vec <- rep(NA_real_, k)
    if (show_ir) {
      if (sum(stats::complete.cases(prep$ana_df)) >= .min_complete_rows) {
        for (i in seq_len(k)) {
          ir_vec[i] <- as.numeric(stats::cor(prep$ana_df[, i], .rest_scores(prep$ana_df, i), use = "pairwise.complete.obs"))
        }
      }
      if (nzchar(inc_note)) item_fns <- c(item_fns, inc_note)
    }
    if (length(rev_disp) > 0L) item_fns <- c(item_fns, .reverse_scaled_footnote(rev_disp))

    item_cols <- list(jaspNg::jasp_col("item", "Item", "string"))
    if (show_ot) {
      ov <- "McDonald's \u03c9\u209c (if item dropped)"
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("omegaT",      pt_hdr, "number", overtitle = ov)
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("omegaTLower", sprintf("Lower %s%% CI", ci_pct), "number", overtitle = ov)
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("omegaTUpper", sprintf("Upper %s%% CI", ci_pct), "number", overtitle = ov)
    }
    if (show_oh) {
      ov <- "McDonald's \u03c9\u2095 (if item dropped)"
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("omegaH",      pt_hdr, "number", overtitle = ov)
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("omegaHLower", sprintf("Lower %s%% CI", ci_pct), "number", overtitle = ov)
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("omegaHUpper", sprintf("Upper %s%% CI", ci_pct), "number", overtitle = ov)
    }
    if (show_ir) {
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("itemRestCorrelation", "Item-rest correlation", "number")
    }

    item_rows <- lapply(seq_len(k), function(i) {
      r <- list(item = disp_names[i])
      if (show_ot) {
        r$omegaT <- .num_or_null(omt_sum[1L, i])
        r$omegaTLower <- .num_or_null(omt_sum[2L, i])
        r$omegaTUpper <- .num_or_null(omt_sum[3L, i])
      }
      if (show_oh) {
        r$omegaH <- .num_or_null(omh_sum[1L, i])
        r$omegaHLower <- .num_or_null(omh_sum[2L, i])
        r$omegaHUpper <- .num_or_null(omh_sum[3L, i])
      }
      if (show_ir) r$itemRestCorrelation <- .num_or_null(ir_vec[i])
      r
    })
    report$table(
      id        = "item_table",
      title     = "Bayesian Individual Item Reliability Statistics",
      columns   = item_cols,
      rows      = item_rows,
      footnotes = item_fns
    )
  }

  # 3. Probability Table
  low_b <- opts$probability_table_lower_bound
  high_b <- opts$probability_table_upper_bound
  reord_fn <- ""
  if (low_b > high_b) {
    tmp <- low_b; low_b <- high_b; high_b <- tmp
    reord_fn <- "The bounds you entered have been rearranged in increasing order to provide meaningful results."
  }
  if (isTRUE(opts$probability_table)) {
    prob_in <- function(ch) {
      s <- as.vector(ch)
      mean(s > low_b) - mean(s > high_b)
    }
    prows <- list(list(coefficient = omt_lbl, posterior = .num_or_null(prob_in(fit$omega_t$chains))))
    if (has_omh) {
      prows[[length(prows) + 1L]] <- list(
        coefficient = omh_lbl,
        posterior   = if (omh_est) .num_or_null(prob_in(fit$omega_h$chains)) else NULL
      )
    }
    report$table(
      id    = "probability_table",
      title = sprintf("Probability that Reliability Coefficient is Larger than %.2f and Smaller than %.2f", low_b, high_b),
      columns = list(
        jaspNg::jasp_col("coefficient", "Coefficient", "string"),
        jaspNg::jasp_col("posterior",   "Posterior",   "number", overtitle = "Probability")
      ),
      rows      = prows,
      footnotes = reord_fn
    )
  }

  # 4. Fit Measures Table
  if (isTRUE(opts$fit_measures)) {
    ci_fit <- opts$fit_measures_ci_level
    fm <- .step_rmb_fit_measures(prep, fit, ci_fit, opts$fit_measures_cutoff_rmsea)
    fit_cols <- list(
      jaspNg::jasp_col("estimate", "Estimate", "string"),
      jaspNg::jasp_col("lr",       "B-LR",     "number"),
      jaspNg::jasp_col("srmr",     "B-SRMR",   "number"),
      jaspNg::jasp_col("rmsea",    "B-RMSEA",  "number")
    )
    if (!isTRUE(fm$ok)) {
      report$table(id = "fit_table", title = "Fit Measures of the Factor Model",
                   columns = fit_cols, rows = list(), footnotes = fm$error)
    } else {
      srmr_ci <- .hpd_coda(fm$srmr_samp, prob = ci_fit)
      cred_lbl <- sprintf("%s%% CI", .fmt_ci_pct(ci_fit))
      frows <- list(
        list(estimate = "Point estimate", lr = .num_or_null(fm$LR),
             srmr = .num_or_null(fm$srmr_pointEst), rmsea = .num_or_null(fm$rmsea_pointEst)),
        list(estimate = sprintf("%s lower bound", cred_lbl), lr = NULL,
             srmr = .num_or_null(srmr_ci[1L]), rmsea = .num_or_null(fm$rmsea_ci[1L])),
        list(estimate = sprintf("%s upper bound", cred_lbl), lr = NULL,
             srmr = .num_or_null(srmr_ci[2L]), rmsea = .num_or_null(fm$rmsea_ci[2L]))
      )
      if (!isTRUE(fm$imputed)) {
        frows[[4L]] <- list(estimate = "Relative to cutoff", lr = NULL, srmr = NULL,
                            rmsea = .num_or_null(fm$p_rmsea))
        ffn <- sprintf("'Relative to cutoff' denotes the posterior probability that the B-RMSEA is smaller than the cutoff of %.2f.",
                       opts$fit_measures_cutoff_rmsea)
      } else {
        ffn <- "B-LR and B-RMSEA are unavailable with Bayesian imputation. B-SRMR compares the fitted model to the pairwise covariance matrix."
      }
      report$table(id = "fit_table", title = "Fit Measures of the Factor Model",
                   columns = fit_cols, rows = frows, footnotes = ffn)
    }
  }

  # 5. Posterior Plots
  if (isTRUE(opts$posterior_plot)) {
    shade <- if (isTRUE(opts$posterior_plot_shaded) && isTRUE(opts$probability_table)) c(low_b, high_b) else NULL
    prior_samps <- NULL
    if (isTRUE(opts$posterior_plot_prior_displayed)) {
      prior_samps <- if (set_seed) .step_rmb_prior_samples(fit, seed) else .rmb_prior_samples_impl(fit, seed = NULL)
    }
    coefs <- list(omegaT = list(chains = fit$omega_t$chains, label = omt_lbl, pkey = "omt_prior"))
    if (omh_est) coefs$omegaH <- list(chains = fit$omega_h$chains, label = omh_lbl, pkey = "omh_prior")

    .add_section(report, "posterior_plots", "Posterior Plots", function(psec) {
      for (nm in names(coefs)) {
        cobj <- coefs[[nm]]
        samps <- as.vector(cobj$chains)
        hpd <- .hpd_coda(samps, prob = ci_level)
        p_dens <- if (!is.null(prior_samps) && !is.null(prior_samps[[cobj$pkey]])) {
          .kde_on_range(prior_samps[[cobj$pkey]], from = 0, to = 1, n_grid = 512L)
        } else NULL
        spec <- .plot_reliability_posterior(
          samples     = samps,
          hpd_lo      = hpd[1L],
          hpd_hi      = hpd[2L],
          label       = cobj$label,
          fixed_range = isTRUE(opts$posterior_plot_fixed_range),
          shade       = shade,
          prior_dens  = p_dens
        )
        if (!is.null(spec)) psec$plot(jaspNg::jasp_safe_slug_id("post", nm), cobj$label, spec)
      }
    })
  }

  # 6. Convergence Traceplots
  if (isTRUE(opts$trace_plot)) {
    .add_section(report, "trace_plots", "Convergence Traceplot", function(tsec) {
      tsec$plot("trace_omegaT", omt_lbl, jaspGraphsNg::jg_trace_plot(t(fit$omega_t$chains), parameter_label = omt_lbl, x_label = "Iterations"))
      if (omh_est) {
        tsec$plot("trace_omegaH", omh_lbl, jaspGraphsNg::jg_trace_plot(t(fit$omega_h$chains), parameter_label = omh_lbl, x_label = "Iterations"))
      }
    })
  }

  # 7. Posterior Predictive Check
  if (isTRUE(opts$posterior_predictive_check)) {
    ppc <- if (set_seed) {
      .step_rmb_ppc(prep, fit$implCovs, opts$na_action, seed)
    } else {
      .rmb_ppc_impl(prep, fit$implCovs, opts$na_action, seed = NULL)
    }
    if (!isTRUE(ppc$ok)) {
      report$text("ppc_err", content = ppc$error, title = "Posterior Predictive Check")
    } else {
      report$plot("ppc_plot", "Posterior Predictive Check", .plot_ppc_eigenvalues(ppc$obs, ppc$lo, ppc$hi))
    }
  }

  report
}
