# Unidimensional Bayesian Reliability analysis for `jaspReliabilityNg`.

ReliabilityUnidimensionalBayesianOptions <- jaspNg::jasp_options(
  variables                        = jaspNg::opt_vars(default = character(0)),
  scale_ci_level                   = jaspNg::opt_ci(default = 0.95),
  scale_omega                      = jaspNg::opt_bool(default = TRUE),
  scale_alpha                      = jaspNg::opt_bool(default = FALSE),
  scale_lambda2                    = jaspNg::opt_bool(default = FALSE),
  scale_splithalf                  = jaspNg::opt_bool(default = FALSE),
  average_inter_item_correlation   = jaspNg::opt_bool(default = FALSE),
  scale_mean                       = jaspNg::opt_bool(default = FALSE),
  scale_var                        = jaspNg::opt_bool(default = FALSE),
  scale_sd                         = jaspNg::opt_bool(default = FALSE),
  mean_sd_scores_method            = jaspNg::opt_enum(c("sumScores", "meanScores"), default = "sumScores"),
  item_ci_level                    = jaspNg::opt_ci(default = 0.95),
  item_deleted_omega               = jaspNg::opt_bool(default = FALSE),
  item_deleted_alpha               = jaspNg::opt_bool(default = FALSE),
  item_deleted_lambda2             = jaspNg::opt_bool(default = FALSE),
  item_deleted_splithalf           = jaspNg::opt_bool(default = FALSE),
  item_deleted_plot                = jaspNg::opt_bool(default = FALSE),
  item_deleted_plot_ordered        = jaspNg::opt_bool(default = FALSE),
  item_deleted_plot_ordered_type   = jaspNg::opt_enum(c("mean", "kullbackLeibler", "kolmogorovSmirnov"), default = "mean"),
  item_rest_correlation            = jaspNg::opt_bool(default = FALSE),
  item_mean                        = jaspNg::opt_bool(default = FALSE),
  item_var                         = jaspNg::opt_bool(default = FALSE),
  item_sd                          = jaspNg::opt_bool(default = FALSE),
  posterior_plot                   = jaspNg::opt_bool(default = FALSE),
  posterior_plot_fixed_range       = jaspNg::opt_bool(default = FALSE),
  posterior_plot_prior_displayed   = jaspNg::opt_bool(default = FALSE),
  probability_table                = jaspNg::opt_bool(default = FALSE),
  probability_table_lower_bound    = jaspNg::opt_number(default = 0.70, min = 0.0, max = 1.0),
  probability_table_upper_bound    = jaspNg::opt_number(default = 0.90, min = 0.0, max = 1.0),
  posterior_plot_shaded            = jaspNg::opt_bool(default = FALSE),
  samples                          = jaspNg::opt_int(default = 1000L, min = 100L),
  burnin                           = jaspNg::opt_int(default = 50L, min = 1L),
  thinning                         = jaspNg::opt_int(default = 1L, min = 1L),
  chains                           = jaspNg::opt_int(default = 3L, min = 2L),
  r_hat                            = jaspNg::opt_bool(default = FALSE),
  trace_plot                       = jaspNg::opt_bool(default = FALSE),
  effective_sample_size            = jaspNg::opt_bool(default = FALSE),
  set_seed                         = jaspNg::opt_bool(default = FALSE),
  seed                             = jaspNg::opt_int(default = 1234L, min = 1L),
  samples_saving_disabled          = jaspNg::opt_bool(default = FALSE),
  reverse_scaled_items             = jaspNg::opt_vars(default = character(0)),
  inverse_wishart_prior_scale      = jaspNg::opt_formula(default = 1e-10, min = 0.0, max = 100.0),
  inverse_wishart_prior_df         = jaspNg::opt_number(default = 0.0, min = 0.0),
  inverse_gamma_prior_shape        = jaspNg::opt_int(default = 2L, min = 0L, max = 100L),
  inverse_gamma_prior_scale        = jaspNg::opt_int(default = 1L, min = 0L, max = 100L),
  normal_prior_mean                = jaspNg::opt_number(default = 0.0, min = -10.0, max = 10.0),
  na_action                        = jaspNg::opt_enum(c("imputation", "listwise"), default = "imputation"),
  omega_posterior_predictive_check = jaspNg::opt_bool(default = FALSE),
  omega_fit_measures               = jaspNg::opt_bool(default = FALSE),
  omega_fit_measures_ci_level      = jaspNg::opt_ci(default = 0.90),
  omega_fit_measures_cutoff_rmsea  = jaspNg::opt_number(default = 0.08, min = 0.0, max = 1.0),
  omega_fit_measures_cutoff_cfi_tli = jaspNg::opt_number(default = 0.90, min = 0.0, max = 1.0),
  standardized_loadings            = jaspNg::opt_bool(default = FALSE),
  coefficient_type                 = jaspNg::opt_enum(c("unstandardized", "standardized"), default = "unstandardized"),
  point_estimate                   = jaspNg::opt_enum(c("mean", "median"), default = "mean")
)

.step_rub_prep <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, vars, disp_names, rev_tokens, na_action, samples, burnin, thinning) {
  p <- .prep_safe_num_df(view, vars, disp_names, rev_tokens,
                         listwise_first = identical(na_action, "listwise"))
  num_df <- p$df
  .check_reliability_data(num_df, disp_names, bayes = TRUE, samples = samples, burnin = burnin, thinning = thinning)

  na_note <- ""
  if (identical(na_action, "listwise") && p$n_old > nrow(num_df)) {
    use_cases <- "complete.obs"
    pairwise <- FALSE
    na_note <- sprintf("Of the observations, %.0f complete cases were used.", nrow(num_df))
  } else if (anyNA(num_df)) {
    use_cases <- "pairwise.complete.obs"
    pairwise <- TRUE
    na_note <- "Of the observations, pairwise complete cases were used."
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
    na_note       = na_note,
    loadings_note = .check_loadings_footnote(num_df, disp_names),
    scores_note   = .incomplete_scores_footnote(num_df)
  )
}

.rub_cov_sampler_impl <- function(prep, samples, burnin, thinning, chains, k0, df0, seed = NULL) {
  ds <- scale(prep$df_safe, scale = FALSE)
  run_it <- function() {
    cb <- function() jaspNg::jasp_check_cancelled()
    out <- try(Bayesrel:::covSamp(ds, samples, burnin, thinning, chains, prep$pairwise, cb, k0 = k0, df0 = df0), silent = TRUE)
    if (inherits(out, "try-error")) {
      if (isTRUE(prep$pairwise)) {
        jaspNg::jasp_validation_error("Sampling the posterior covariance matrix for either one of [alpha, lambda2, lambda6, glb] failed. Try changing to 'Exclude cases listwise' in 'Advanced Options'")
      } else {
        jaspNg::jasp_validation_error("Sampling the posterior covariance matrix for either one of [alpha, lambda2, lambda6, glb] failed.")
      }
    }
    out$cov_mat
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_it())
}

.step_rub_cov_sampler <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, samples, burnin, thinning, chains, k0, df0, seed) {
  .rub_cov_sampler_impl(prep, samples, burnin, thinning, chains, k0, df0, seed = seed)
}

.rub_omega_sampler_impl <- function(mat_centered, pairwise, samples, burnin, thinning, chains, a0, b0, m0, seed = NULL) {
  run_it <- function() {
    cb <- function() jaspNg::jasp_check_cancelled()
    out <- try(Bayesrel:::omegaSampler(
      mat_centered, samples, burnin, thinning, chains, pairwise, cb,
      a0 = a0, b0 = b0, m0 = m0
    ), silent = TRUE)
    if (inherits(out, "try-error")) {
      if (isTRUE(pairwise)) {
        jaspNg::jasp_validation_error("Sampling the posterior factor model for omega failed. Try changing to 'Exclude cases listwise' in 'Advanced Options'")
      } else {
        jaspNg::jasp_validation_error("Sampling the posterior factor model for omega failed.")
      }
    }
    list(loadings = out$lambda, residuals = out$psi, factor_var = out$phi)
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_it())
}

.step_rub_omega_scale <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, samples, burnin, thinning, chains, a0, b0, m0, seed) {
  ds <- scale(prep$df_safe, scale = FALSE)
  .rub_omega_sampler_impl(ds, prep$pairwise, samples, burnin, thinning, chains, a0, b0, m0, seed = seed)
}

.step_rub_omega_item_one <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, drop_idx, samples, burnin, thinning, chains, a0, b0, m0, seed) {
  ds <- scale(prep$df_safe, scale = FALSE)[, -drop_idx, drop = FALSE]
  .rub_omega_sampler_impl(ds, prep$pairwise, samples, burnin, thinning, chains, a0, b0, m0, seed = seed)
}

.rub_item_rest_one_impl <- function(prep, item_idx, samples, burnin, thinning, chains, k0, df0, seed = NULL) {
  help_dat <- cbind(as.matrix(prep$df_safe[, item_idx]), .rest_scores(prep$df_safe, item_idx))
  help_dat <- help_dat[stats::complete.cases(help_dat), , drop = FALSE]
  if (nrow(help_dat) < .min_complete_rows) return(NULL)
  run_it <- function() {
    cb <- function() jaspNg::jasp_check_cancelled()
    df_eff <- max(as.numeric(df0), 2.0)
    tmp_cov <- Bayesrel:::covSamp(help_dat, samples, burnin, thinning, chains, FALSE, cb, k0 = k0, df0 = df_eff)$cov_mat
    dd <- dim(tmp_cov)
    arr <- array(tmp_cov, c(dd[1L] * dd[2L], dd[3L], dd[4L]))
    apply(arr, 1L, function(m) jaspStatsNg::js_cov2cor(m)[2L, 1L])
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_it())
}

.step_rub_item_rest_one <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, item_idx, samples, burnin, thinning, chains, k0, df0, seed) {
  .rub_item_rest_one_impl(prep, item_idx, samples, burnin, thinning, chains, k0, df0, seed = seed)
}

.rub_omega_fit_impl <- function(prep, sf_res, samples, burnin, thinning, chains, a0, b0, m0, seed = NULL) {
  n <- prep$n
  k <- prep$k
  pstar <- k * (k + 1) / 2
  ds <- scale(prep$df_safe, scale = FALSE)
  cdat <- stats::cov(ds, use = prep$use_cases)
  lsm <- apply(sf_res$loadings, 3L, mean)
  psm <- apply(sf_res$residuals, 3L, mean)
  phi_m <- mean(sf_res$factor_var)
  impl_m <- phi_m * tcrossprod(lsm) + diag(psm)

  if (isTRUE(prep$pairwise)) {
    return(list(pairwise = TRUE, srmr = .srmr_calc(cdat, impl_m)))
  }

  implieds <- .impl_covs_arr(sf_res$loadings, sf_res$residuals, sf_res$factor_var)
  LL1 <- sum(.dmultinorm(ds, cdat))
  LR_obs <- apply(implieds, c(1L, 2L), .lr_blav, data = ds, basell = LL1)
  Dtm <- .lr_blav(ds, impl_m, LL1)
  srmr <- .srmr_calc(cdat, impl_m)
  Dm <- mean(LR_obs)
  pD <- Dm - Dtm
  rmsea <- .brmsea_calc(LR_obs, pstar, pD, n)

  run_null <- function() {
    cb <- function() jaspNg::jasp_check_cancelled()
    res_null <- try(Bayesrel:::omegaSamplerNull(
      ds, samples, burnin, thinning, chains, prep$pairwise, cb,
      a0 = a0, b0 = b0, m0 = m0
    ), silent = TRUE)
    if (inherits(res_null, "try-error")) {
      jaspNg::jasp_validation_error("Sampling the posterior null model failed.")
    }
    ps_null <- apply(res_null$psi, 3L, as.vector)
    impl_null <- array(0, c(nrow(ps_null), k, k))
    for (i in seq_len(nrow(ps_null))) impl_null[i, , ] <- diag(ps_null[i, ])
    LR_null <- apply(impl_null, 1L, .lr_blav, data = ds, basell = LL1)
    Dm_null <- mean(LR_null)
    impl_m_null <- diag(colMeans(ps_null))
    Dtm_null <- .lr_blav(ds, impl_m_null, LL1)
    pD_null <- Dm_null - Dtm_null

    cfis <- 1 - ((LR_obs - pstar) / (LR_null - pstar))
    tlis <- (((LR_null - pD_null) / (pstar - pD_null)) - ((LR_obs - pD) / (pstar - pD))) /
      (((LR_null - pD_null) / (pstar - pD_null)) - 1)
    cfis[cfis < 0] <- 0; cfis[cfis > 1] <- 1
    tlis[tlis < 0] <- 0; tlis[tlis > 1] <- 1

    list(pairwise = FALSE, lr = Dtm, srmr = srmr, rmsea = as.vector(rmsea),
         cfi = as.vector(cfis), tli = as.vector(tlis))
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_null())
}

.step_rub_omega_fit <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, sf_res, samples, burnin, thinning, chains, a0, b0, m0, seed) {
  .rub_omega_fit_impl(prep, sf_res, samples, burnin, thinning, chains, a0, b0, m0, seed = seed)
}

.rub_sample_prior_impl <- function(k, coef_name, k0, df0, a0, b0, m0, standardized, seed = NULL) {
  n_samp <- 2000L
  run_it <- function() {
    if (identical(coef_name, "scaleOmega")) {
      l0k <- rep(m0, k)
      prior_om <- numeric(n_samp)
      for (i in seq_len(n_samp)) {
        if ((i %% 200L) == 0L) jaspNg::jasp_check_cancelled()
        psi <- 1 / stats::rgamma(k, a0, b0)
        lam <- stats::rnorm(k, l0k, sqrt(psi))
        if (isTRUE(standardized)) {
          lam <- .standardize_factor_loadings(lam, psi)
          psi <- 1 - lam^2
        }
        prior_om[i] <- Bayesrel:::omegaBasic(lam, psi)
      }
      return(prior_om)
    }
    v0 <- max(as.numeric(df0), as.numeric(k))
    T0 <- solve(diag(k) / k0)
    m <- array(0, c(n_samp, k, k))
    for (i in seq_len(n_samp)) {
      if ((i %% 200L) == 0L) jaspNg::jasp_check_cancelled()
      cm <- LaplacesDemon::rinvwishart(v0, T0)
      if (isTRUE(standardized) && !identical(coef_name, "scaleSplithalf")) {
        cm <- jaspStatsNg::js_cov2cor(cm)
      }
      m[i, , ] <- cm
    }
    if (identical(coef_name, "scaleAlpha")) return(apply(m, 1L, .apply_alpha_safe))
    if (identical(coef_name, "scaleLambda2")) return(apply(m, 1L, .apply_lambda2_safe))
    splits <- .odd_even_splits(k)
    apply(m, 1L, .splithalf_cor, splits = splits, standardized = standardized)
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_it())
}

.step_rub_sample_prior <- jaspNg::jasp_step(cache = "always") %jasp% function(
    k, coef_name, k0, df0, a0, b0, m0, standardized, seed) {
  .rub_sample_prior_impl(k, coef_name, k0, df0, a0, b0, m0, standardized, seed = seed)
}

.rub_ppc_impl <- function(prep, sf_res, seed = NULL) {
  ll <- apply(sf_res$loadings, 3L, as.vector)
  rr <- apply(sf_res$residuals, 3L, as.vector)
  phi <- as.vector(sf_res$factor_var)
  cobs <- prep$data_cov
  k <- ncol(cobs)
  nsamp <- nrow(ll)
  n <- prep$n
  run_it <- function() {
    ee_impl <- matrix(0, nsamp, k)
    for (i in seq_len(nsamp)) {
      if ((i %% 100L) == 0L) jaspNg::jasp_check_cancelled()
      ctmp <- phi[i] * tcrossprod(ll[i, ]) + diag(rr[i, ])
      dtmp <- MASS::mvrnorm(n, rep(0, k), ctmp)
      ee_impl[i, ] <- eigen(stats::cov(dtmp), only.values = TRUE)$values
    }
    list(
      obs = eigen(cobs, only.values = TRUE)$values,
      lo  = apply(ee_impl, 2L, stats::quantile, probs = 0.025),
      hi  = apply(ee_impl, 2L, stats::quantile, probs = 0.975)
    )
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_it())
}

.step_rub_ppc <- jaspNg::jasp_step(cache = "always") %jasp% function(prep, sf_res, seed) {
  .rub_ppc_impl(prep, sf_res, seed = seed)
}

#' @export
reliabilityUnidimensionalBayesian <- jaspNg::jasp_analysis(
  "reliabilityUnidimensionalBayesian",
  options    = ReliabilityUnidimensionalBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables
  ci_scale <- opts$scale_ci_level
  ci_item  <- opts$item_ci_level
  ci_scale_pct <- .fmt_ci_pct(ci_scale)
  ci_item_pct  <- .fmt_ci_pct(ci_item)
  pt_method <- opts$point_estimate
  pt_hdr <- sprintf("Posterior %s", pt_method)

  flags <- .unidim_flags(opts)
  scale_flags <- flags$scale
  item_flags  <- flags$item
  scale_labels <- .unidim_scale_labels
  plot_labels <- c(
    scaleOmega = "McDonald's \u03c9",
    scaleAlpha = "Cronbach's \u03b1",
    scaleLambda2 = "Guttman's \u03bb\u2082",
    scaleSplithalf = "Split-half coefficient"
  )
  item_labels <- .unidim_item_labels

  scale_cols <- list(
    jaspNg::jasp_col("coefficient", "Coefficient", "string"),
    jaspNg::jasp_col("estimate",    pt_hdr,        "number"),
    jaspNg::jasp_col("lower",       "Lower",       "number", overtitle = sprintf("%s%% CI", ci_scale_pct)),
    jaspNg::jasp_col("upper",       "Upper",       "number", overtitle = sprintf("%s%% CI", ci_scale_pct))
  )
  if (isTRUE(opts$r_hat)) scale_cols[[length(scale_cols) + 1L]] <- jaspNg::jasp_col("rHat", "R-hat", "number")
  if (isTRUE(opts$effective_sample_size)) scale_cols[[length(scale_cols) + 1L]] <- jaspNg::jasp_col("ess", "ESS", "number")

  if (length(vars) < 2L || (!any(scale_flags) && !any(item_flags))) {
    fn <- if (length(vars) < 2L) "Please enter at least 2 variables to do an analysis." else NULL
    report$table(id = "scale_table", title = "Bayesian Scale Reliability Statistics",
                 columns = scale_cols, rows = list(), footnotes = fn)
    return(report)
  }

  view <- data$select(vars)
  disp_names <- .disp_names(data, vars)
  rev_tokens <- opts$reverse_scaled_items
  rev_disp <- .disp_names(data, intersect(rev_tokens, vars))

  n_samp <- as.integer(opts$samples)
  n_burn <- as.integer(opts$burnin)
  n_thin <- as.integer(opts$thinning)
  n_ch   <- as.integer(opts$chains)
  set_seed <- isTRUE(opts$set_seed)
  seed <- as.integer(opts$seed)
  is_std <- identical(opts$coefficient_type, "standardized")

  prep <- .step_rub_prep(view, vars, disp_names, rev_tokens, opts$na_action, n_samp, n_burn, n_thin)
  k <- prep$k
  k0 <- as.numeric(opts$inverse_wishart_prior_scale)
  df0 <- max(as.numeric(opts$inverse_wishart_prior_df), as.numeric(k))
  a0 <- as.integer(opts$inverse_gamma_prior_shape)
  b0 <- as.integer(opts$inverse_gamma_prior_scale)
  m0 <- as.numeric(opts$normal_prior_mean)

  # 1. Sample posterior covariance matrix (only if needed)
  need_cov <- scale_flags["scaleAlpha"] || scale_flags["scaleLambda2"] ||
              scale_flags["scaleSplithalf"] || scale_flags["averageInterItemCorrelation"]
  gibbs_cov <- NULL
  gibbs_cor <- NULL
  if (isTRUE(need_cov)) {
    gibbs_cov <- if (set_seed) {
      .step_rub_cov_sampler(prep, n_samp, n_burn, n_thin, n_ch, k0, df0, seed)
    } else {
      .rub_cov_sampler_impl(prep, n_samp, n_burn, n_thin, n_ch, k0, df0, seed = NULL)
    }
    if (is_std || scale_flags["averageInterItemCorrelation"]) {
      gibbs_cor <- gibbs_cov
      for (ci in seq_len(dim(gibbs_cov)[1L])) {
        for (cj in seq_len(dim(gibbs_cov)[2L])) {
          gibbs_cor[ci, cj, , ] <- jaspStatsNg::js_cov2cor(gibbs_cov[ci, cj, , ])
        }
      }
    }
  }

  # 2. Sample single-factor model for Omega (only if needed)
  sf_res <- NULL
  if (scale_flags["scaleOmega"]) {
    sf_res <- if (set_seed) {
      .step_rub_omega_scale(prep, n_samp, n_burn, n_thin, n_ch, a0, b0, m0, seed)
    } else {
      .rub_omega_sampler_impl(scale(prep$df_safe, scale = FALSE), prep$pairwise, n_samp, n_burn, n_thin, n_ch, a0, b0, m0, seed = NULL)
    }
  }

  # 3. Compute scale chain matrices [n_chains x n_iter]
  scale_chains <- list()
  std_loadings_est <- NULL
  if (scale_flags["scaleOmega"] && !is.null(sf_res)) {
    if (is_std || isTRUE(opts$standardized_loadings)) {
      lstd <- .std_factor_loads_arr(sf_res$loadings, sf_res$residuals)
      if (isTRUE(opts$standardized_loadings)) {
        std_loadings_est <- apply(lstd, 3L, .point_est_val, method = pt_method)
      }
      if (is_std) {
        scale_chains$scaleOmega <- .omega_on_array(lstd, 1 - lstd^2)
      }
    }
    if (!is_std) {
      scale_chains$scaleOmega <- .omega_on_array(sf_res$loadings, sf_res$residuals)
    }
  }
  if (scale_flags["scaleAlpha"] && !is.null(gibbs_cov)) {
    arr <- if (is_std) gibbs_cor else gibbs_cov
    scale_chains$scaleAlpha <- apply(arr, c(1L, 2L), .apply_alpha_safe)
  }
  if (scale_flags["scaleLambda2"] && !is.null(gibbs_cov)) {
    arr <- if (is_std) gibbs_cor else gibbs_cov
    scale_chains$scaleLambda2 <- apply(arr, c(1L, 2L), .apply_lambda2_safe)
  }
  if (scale_flags["scaleSplithalf"] && !is.null(gibbs_cov)) {
    splits <- .odd_even_splits(k)
    scale_chains$scaleSplithalf <- apply(gibbs_cov, c(1L, 2L), .splithalf_cor, splits = splits, standardized = is_std)
  }
  if (scale_flags["averageInterItemCorrelation"] && !is.null(gibbs_cor)) {
    lt <- lower.tri(gibbs_cor[1L, 1L, , ])
    scale_chains$averageInterItemCorrelation <- apply(gibbs_cor, c(1L, 2L), function(m) mean(m[lt]))
  }

  # ── Scale Table ──
  need_diag <- isTRUE(opts$r_hat) || isTRUE(opts$effective_sample_size)
  scale_rows <- list()
  for (nm in names(which(scale_flags))) {
    if (nm %in% names(scale_chains)) {
      sm <- .summarize_chains(scale_chains[[nm]], pt_method, ci_scale, need_diag = need_diag)
      r <- list(coefficient = unname(scale_labels[nm]), estimate = jaspNg::jasp_cell_num(sm$est),
                lower = jaspNg::jasp_cell_num(sm$lower), upper = jaspNg::jasp_cell_num(sm$upper))
      if (isTRUE(opts$r_hat)) r$rHat <- jaspNg::jasp_cell_num(sm$rhat)
      if (isTRUE(opts$effective_sample_size)) r$ess <- jaspNg::jasp_cell_num(sm$ess)
      scale_rows[[length(scale_rows) + 1L]] <- r
    } else {
      val <- switch(
        nm,
        scaleMean = .score_statistic(prep$df_safe, opts$mean_sd_scores_method, jaspStatsNg::js_safe_mean),
        scaleVar  = .score_statistic(prep$df_safe, opts$mean_sd_scores_method, jaspStatsNg::js_safe_var),
        scaleSd   = .score_statistic(prep$df_safe, opts$mean_sd_scores_method, jaspStatsNg::js_safe_std),
        NA_real_
      )
      r <- list(coefficient = unname(scale_labels[nm]), estimate = jaspNg::jasp_cell_num(val), lower = NULL, upper = NULL)
      if (isTRUE(opts$r_hat)) r$rHat <- NULL
      if (isTRUE(opts$effective_sample_size)) r$ess <- NULL
      scale_rows[[length(scale_rows) + 1L]] <- r
    }
  }

  scale_fns <- c(prep$na_note, prep$loadings_note)
  if (any(scale_flags[c("scaleMean", "scaleVar", "scaleSd")]) && nzchar(prep$scores_note)) {
    scale_fns <- c(scale_fns, prep$scores_note)
  }
  if (scale_flags["scaleOmega"] && k == 2L) {
    scale_fns <- c(scale_fns, "With two items, different factor loadings can fit the same covariance and imply different values of McDonald's omega. The prior determines the relative support for these values.")
  }
  report$table(
    id        = "scale_table",
    title     = "Bayesian Scale Reliability Statistics",
    columns   = scale_cols,
    rows      = scale_rows,
    footnotes = scale_fns
  )

  # ── Individual Item Statistics ──
  item_samps <- list()
  if (any(item_flags)) {
    item_est <- list()
    item_lo  <- list()
    item_hi  <- list()

    record_item_mat <- function(key, ms, save_samps = TRUE) {
      if (is.null(ms)) {
        item_est[[key]] <<- rep(NA_real_, k)
        item_lo[[key]]  <<- rep(NA_real_, k)
        item_hi[[key]]  <<- rep(NA_real_, k)
        return(invisible(NULL))
      }
      if (isTRUE(save_samps)) item_samps[[key]] <<- ms
      sm_mat <- apply(ms, 2L, function(col) {
        sm <- jaspBayesNg::jb_summarize_posterior_draws(col, ci_level = ci_item, interval = "hpd")
        c(sm[[pt_method]], sm$lower, sm$upper)
      })
      item_est[[key]] <<- sm_mat[1L, ]
      item_lo[[key]]  <<- sm_mat[2L, ]
      item_hi[[key]]  <<- sm_mat[3L, ]
    }

    if (item_flags["itemDeletedOmega"]) {
      mat_s <- NULL
      if (k > 2L) {
        # Loop OUTSIDE cached step per dropped item
        for (i in seq_len(k)) {
          sf_i <- if (set_seed) {
            .step_rub_omega_item_one(prep, i, n_samp, n_burn, n_thin, n_ch, a0, b0, m0, seed)
          } else {
            .rub_omega_sampler_impl(scale(prep$df_safe, scale = FALSE)[, -i, drop = FALSE],
                                    prep$pairwise, n_samp, n_burn, n_thin, n_ch, a0, b0, m0, seed = NULL)
          }
          ch_i <- if (is_std) {
            ls <- .std_factor_loads_arr(sf_i$loadings, sf_i$residuals)
            .omega_on_array(ls, 1 - ls^2)
          } else {
            .omega_on_array(sf_i$loadings, sf_i$residuals)
          }
          v_i <- as.vector(ch_i)
          if (is.null(mat_s)) mat_s <- matrix(NA_real_, length(v_i), k)
          mat_s[, i] <- v_i
        }
      }
      record_item_mat("itemDeletedOmega", mat_s)
    }

    cov_item_drop <- function(cov_arr, fn, ...) {
      dd <- dim(cov_arr)
      flat <- array(cov_arr, c(dd[1L] * dd[2L], dd[3L], dd[4L]))
      out <- matrix(NA_real_, dd[1L] * dd[2L], dd[3L])
      for (i in seq_len(dd[3L])) out[, i] <- apply(flat[, -i, -i, drop = FALSE], 1L, fn, ...)
      out
    }

    if (item_flags["itemDeletedAlpha"]) {
      record_item_mat("itemDeletedAlpha", if (k > 2L && !is.null(gibbs_cov)) cov_item_drop(if (is_std) gibbs_cor else gibbs_cov, .apply_alpha_safe) else NULL)
    }
    if (item_flags["itemDeletedLambda2"]) {
      record_item_mat("itemDeletedLambda2", if (k > 2L && !is.null(gibbs_cov)) cov_item_drop(if (is_std) gibbs_cor else gibbs_cov, .apply_lambda2_safe) else NULL)
    }
    if (item_flags["itemDeletedSplithalf"]) {
      record_item_mat("itemDeletedSplithalf", if (k > 2L && !is.null(gibbs_cov)) cov_item_drop(gibbs_cov, .splithalf_cor, splits = .odd_even_splits(k - 1L), standardized = is_std) else NULL)
    }

    if (item_flags["itemRestCorrelation"]) {
      ms <- NULL
      if (sum(stats::complete.cases(prep$df_safe)) >= .min_complete_rows) {
        for (i in seq_len(k)) {
          vi <- if (set_seed) {
            .step_rub_item_rest_one(prep, i, n_samp, n_burn, n_thin, n_ch, k0, df0, seed)
          } else {
            .rub_item_rest_one_impl(prep, i, n_samp, n_burn, n_thin, n_ch, k0, df0, seed = NULL)
          }
          if (!is.null(vi)) {
            if (is.null(ms)) ms <- matrix(NA_real_, length(vi), k)
            ms[, i] <- vi
          }
        }
      }
      record_item_mat("itemRestCorrelation", ms, save_samps = FALSE)
    }

    if (item_flags["itemMean"]) item_est$itemMean <- vapply(prep$df_safe, jaspStatsNg::js_safe_mean, numeric(1L), USE.NAMES = FALSE)
    if (item_flags["itemVar"])  item_est$itemVar  <- vapply(prep$df_safe, jaspStatsNg::js_safe_var,  numeric(1L), USE.NAMES = FALSE)
    if (item_flags["itemSd"])   item_est$itemSd   <- vapply(prep$df_safe, jaspStatsNg::js_safe_std,  numeric(1L), USE.NAMES = FALSE)

    ci_coefs <- c("itemDeletedOmega", "itemDeletedAlpha", "itemDeletedLambda2",
                  "itemDeletedSplithalf", "itemRestCorrelation")
    sel_item <- names(which(item_flags))
    item_cols <- list(jaspNg::jasp_col("variable", "Item", "string"))
    item_df <- data.frame(variable = disp_names, stringsAsFactors = FALSE)
    for (nm in sel_item) {
      ov <- unname(item_labels[nm])
      item_df[[paste0("est_", nm)]] <- as.numeric(item_est[[nm]])
      if (nm %in% ci_coefs) {
        item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("est_", nm), pt_hdr, "number", overtitle = ov)
        item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("lo_", nm), sprintf("Lower %s%% CI", ci_item_pct), "number", overtitle = ov)
        item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("hi_", nm), sprintf("Upper %s%% CI", ci_item_pct), "number", overtitle = ov)
        item_df[[paste0("lo_", nm)]] <- as.numeric(item_lo[[nm]])
        item_df[[paste0("hi_", nm)]] <- as.numeric(item_hi[[nm]])
      } else {
        item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("est_", nm), ov, "number")
      }
    }

    item_fns <- character(0)
    if (length(rev_disp) > 0L) item_fns <- c(item_fns, .reverse_scaled_footnote(rev_disp))
    if (k < 3L && any(item_flags[c("itemDeletedOmega", "itemDeletedAlpha", "itemDeletedLambda2", "itemDeletedSplithalf")])) {
      item_fns <- c(item_fns, "Please enter at least 3 variables for the if item dropped statistics.")
    }
    if (item_flags["itemRestCorrelation"] && nzchar(prep$scores_note)) item_fns <- c(item_fns, prep$scores_note)
    if (item_flags["itemDeletedOmega"] && k == 3L) {
      item_fns <- c(item_fns, "With two items, different factor loadings can fit the same covariance and imply different values of McDonald's omega. The prior determines the relative support for these values.")
    }
    report$table(
      id        = "item_table",
      title     = "Bayesian Individual Item Reliability Statistics",
      columns   = item_cols,
      rows      = item_df,
      footnotes = item_fns
    )
  }

  # Helper to get cached prior samples per reliability coefficient
  plot_coef_names <- names(which(scale_flags[c("scaleOmega", "scaleAlpha", "scaleLambda2", "scaleSplithalf")]))
  prior_cache <- list()
  get_prior_samps <- function(nm) {
    if (!is.null(prior_cache[[nm]])) return(prior_cache[[nm]])
    ps <- if (set_seed) {
      .step_rub_sample_prior(k, nm, k0, df0, a0, b0, m0, is_std, seed)
    } else {
      .rub_sample_prior_impl(k, nm, k0, df0, a0, b0, m0, is_std, seed = NULL)
    }
    prior_cache[[nm]] <<- ps
    ps
  }

  # ── Probability Table ──
  low_b <- opts$probability_table_lower_bound
  high_b <- opts$probability_table_upper_bound
  reordered_fn <- ""
  if (low_b > high_b) {
    tmp <- low_b; low_b <- high_b; high_b <- tmp
    reordered_fn <- "The bounds you entered have been rearranged in increasing order to provide meaningful results."
  }
  if (isTRUE(opts$probability_table) && length(plot_coef_names) > 0L) {
    prob_df <- data.frame(
      statistic = unname(scale_labels[plot_coef_names]),
      prior     = vapply(plot_coef_names, function(nm) {
        ps <- get_prior_samps(nm)
        mean(ps > low_b & ps < high_b, na.rm = TRUE)
      }, numeric(1L), USE.NAMES = FALSE),
      posterior = vapply(plot_coef_names, function(nm) {
        s <- as.vector(scale_chains[[nm]])
        mean(s > low_b & s < high_b, na.rm = TRUE)
      }, numeric(1L), USE.NAMES = FALSE),
      stringsAsFactors = FALSE
    )
    report$table(
      id    = "probability_table",
      title = sprintf("Probability that Reliability Coefficient is Larger than %.2f and Smaller than %.2f", low_b, high_b),
      columns = list(
        jaspNg::jasp_col("statistic", "Coefficient", "string"),
        jaspNg::jasp_col("prior",     "Prior",       "number", overtitle = "Probability"),
        jaspNg::jasp_col("posterior", "Posterior",   "number", overtitle = "Probability")
      ),
      rows      = prob_df,
      footnotes = reordered_fn
    )
  }

  # ── Omega Fit Measures Table ──
  if (scale_flags["scaleOmega"] && isTRUE(opts$omega_fit_measures) && !is.null(sf_res)) {
    ofm <- if (set_seed) {
      .step_rub_omega_fit(prep, sf_res, n_samp, n_burn, n_thin, n_ch, a0, b0, m0, seed)
    } else {
      .rub_omega_fit_impl(prep, sf_res, n_samp, n_burn, n_thin, n_ch, a0, b0, m0, seed = NULL)
    }
    fit_cols <- list(
      jaspNg::jasp_col("estimate", "Estimate", "string"),
      jaspNg::jasp_col("lr",       "B-LR",     "number"),
      jaspNg::jasp_col("srmr",     "B-SRMR",   "number"),
      jaspNg::jasp_col("rmsea",    "B-RMSEA",  "number"),
      jaspNg::jasp_col("cfi",      "B-CFI",    "number"),
      jaspNg::jasp_col("tli",      "B-TLI",    "number")
    )
    if (isTRUE(ofm$pairwise)) {
      report$table(
        id    = "fit_table",
        title = "Fit Measures for the Single-Factor Model",
        columns = fit_cols,
        rows = list(list(estimate = "At posterior mean parameters", lr = NULL,
                         srmr = jaspNg::jasp_cell_num(ofm$srmr), rmsea = NULL, cfi = NULL, tli = NULL)),
        footnotes = "B-LR, B-RMSEA, B-CFI, and B-TLI are unavailable with Bayesian imputation. B-SRMR compares the fitted model to the pairwise covariance matrix."
      )
    } else {
      ci_fit <- opts$omega_fit_measures_ci_level
      cred_lbl <- sprintf("%s%% CI", .fmt_ci_pct(ci_fit))
      s_rmsea <- jaspBayesNg::jb_summarize_posterior_draws(ofm$rmsea, ci_level = ci_fit, interval = "hpd")
      s_cfi   <- jaspBayesNg::jb_summarize_posterior_draws(ofm$cfi,   ci_level = ci_fit, interval = "hpd")
      s_tli   <- jaspBayesNg::jb_summarize_posterior_draws(ofm$tli,   ci_level = ci_fit, interval = "hpd")
      fit_rows <- list(
        list(estimate = pt_hdr, lr = jaspNg::jasp_cell_num(ofm$lr), srmr = jaspNg::jasp_cell_num(ofm$srmr),
             rmsea = jaspNg::jasp_cell_num(s_rmsea[[pt_method]]),
             cfi   = jaspNg::jasp_cell_num(s_cfi[[pt_method]]),
             tli   = jaspNg::jasp_cell_num(s_tli[[pt_method]])),
        list(estimate = sprintf("%s lower bound", cred_lbl), lr = NULL, srmr = NULL,
             rmsea = jaspNg::jasp_cell_num(s_rmsea$lower), cfi = jaspNg::jasp_cell_num(s_cfi$lower), tli = jaspNg::jasp_cell_num(s_tli$lower)),
        list(estimate = sprintf("%s upper bound", cred_lbl), lr = NULL, srmr = NULL,
             rmsea = jaspNg::jasp_cell_num(s_rmsea$upper), cfi = jaspNg::jasp_cell_num(s_cfi$upper), tli = jaspNg::jasp_cell_num(s_tli$upper)),
        list(estimate = "Relative to cutoff", lr = NULL, srmr = NULL,
             rmsea = jaspNg::jasp_cell_num(mean(ofm$rmsea < opts$omega_fit_measures_cutoff_rmsea, na.rm = TRUE)),
             cfi   = jaspNg::jasp_cell_num(mean(ofm$cfi > opts$omega_fit_measures_cutoff_cfi_tli, na.rm = TRUE)),
             tli   = jaspNg::jasp_cell_num(mean(ofm$tli > opts$omega_fit_measures_cutoff_cfi_tli, na.rm = TRUE)))
      )
      fit_fns <- c(
        if (identical(pt_method, "median")) "B-LR and B-SRMR are evaluated at the posterior mean model parameters." else NULL,
        "'Relative to cutoff'-row denotes the probability that the B-RMSEA is smaller than the corresponding cutoff and the probabilities that the B-CFI/TLI are larger than the corresponding cutoff."
      )
      report$table(
        id        = "fit_table",
        title     = "Fit Measures for the Single-Factor Model",
        columns   = fit_cols,
        rows      = fit_rows,
        footnotes = fit_fns
      )
    }
  }

  # ── Standardized Loadings Table ──
  if (scale_flags["scaleOmega"] && isTRUE(opts$standardized_loadings) && !is.null(std_loadings_est)) {
    report$table(
      id    = "loadings_table",
      title = "Standardized Loadings of the Single-Factor Model",
      columns = list(
        jaspNg::jasp_col("variable", "Item",                 "string"),
        jaspNg::jasp_col("loadings", "Standardized loading", "number")
      ),
      rows = data.frame(variable = disp_names, loadings = as.numeric(std_loadings_est), stringsAsFactors = FALSE)
    )
  }

  # ── Posterior Plots ──
  if (isTRUE(opts$posterior_plot) && length(plot_coef_names) > 0L) {
    shade <- if (isTRUE(opts$posterior_plot_shaded) && isTRUE(opts$probability_table)) c(low_b, high_b) else NULL
    .add_section(report, "posterior_plots", "Posterior Plots", function(psec) {
      for (nm in plot_coef_names) {
        samps <- as.vector(scale_chains[[nm]])
        sm <- jaspBayesNg::jb_summarize_posterior_draws(samps, ci_level = ci_scale, interval = "hpd")
        prior_dens <- NULL
        if (isTRUE(opts$posterior_plot_prior_displayed)) {
          ps <- get_prior_samps(nm)
          prior_dens <- .kde_on_range(ps, from = 0, to = 1, n_grid = 512L)
        }
        spec <- .plot_reliability_posterior(
          samples     = samps,
          hpd_lo      = sm$lower,
          hpd_hi      = sm$upper,
          label       = unname(plot_labels[nm]),
          fixed_range = isTRUE(opts$posterior_plot_fixed_range),
          shade       = shade,
          prior_dens  = prior_dens,
          point_est   = sm[[pt_method]],
          point_label = pt_method,
          ci_level    = ci_scale
        )
        if (!is.null(spec)) {
          psec$plot(jaspNg::jasp_safe_slug_id("post", tolower(sub("^scale", "", nm))), unname(scale_labels[nm]), spec)
        }
      }
    })
  }

  # ── If Item Dropped Posterior Plots ──
  item_plot_names <- intersect(names(item_samps), c("itemDeletedOmega", "itemDeletedAlpha", "itemDeletedLambda2", "itemDeletedSplithalf"))
  if (isTRUE(opts$item_deleted_plot) && length(item_plot_names) > 0L) {
    .add_section(report, "if_item_plots", "If Item Dropped Posterior Plots", function(isec) {
      for (nm in item_plot_names) {
        base_nm <- sub("^itemDeleted", "scale", nm)
        pid <- jaspNg::jasp_safe_slug_id("if_item", tolower(sub("^itemDeleted", "", nm)))
        ttl <- unname(scale_labels[base_nm])
        if (k < 3L) {
          isec$text(paste0(pid, "_err"), content = "Please enter at least 3 variables for the if item dropped plot", title = ttl)
          next
        }
        sc_samp <- as.vector(scale_chains[[base_nm]])
        it_samp <- item_samps[[nm]]
        item_order <- c("original", disp_names)
        if (isTRUE(opts$item_deleted_plot_ordered)) {
          otype <- opts$item_deleted_plot_ordered_type
          if (identical(otype, "mean")) {
            sc_est <- .point_est_val(sc_samp, pt_method)
            it_est <- apply(it_samp, 2L, .point_est_val, method = pt_method)
            dists <- c(0, abs(sc_est - it_est))
            item_order <- item_order[order(dists)]
          } else if (identical(otype, "kullbackLeibler")) {
            dists_it <- try(apply(it_samp, 2L, .kld_statistic, y = sc_samp), silent = TRUE)
            if (inherits(dists_it, "try-error")) {
              isec$text(paste0(pid, "_err"), content = "KLD ordering failed because two variables have perfect correlation", title = ttl)
              next
            }
            dists <- c(0, as.numeric(dists_it))
            item_order <- item_order[order(dists)]
          } else if (identical(otype, "kolmogorovSmirnov")) {
            dists_it <- apply(it_samp, 2L, .ks_statistic, y = sc_samp)
            dists <- c(0, as.numeric(dists_it))
            item_order <- item_order[order(dists)]
          }
        }
        spec <- .plot_if_item_dropped_ridges(
          scale_samp  = sc_samp,
          item_samp   = it_samp,
          item_labels = disp_names,
          item_order  = item_order,
          coef_label  = unname(plot_labels[base_nm]),
          ci_level    = ci_item
        )
        if (!is.null(spec)) isec$plot(pid, ttl, spec)
      }
    })
  }

  # ── Omega Posterior Predictive Check ──
  if (scale_flags["scaleOmega"] && isTRUE(opts$omega_posterior_predictive_check) && !is.null(sf_res)) {
    ppc <- if (set_seed) .step_rub_ppc(prep, sf_res, seed) else .rub_ppc_impl(prep, sf_res, seed = NULL)
    report$plot("omega_ppc", "Posterior Predictive Check Omega", .plot_ppc_eigenvalues(ppc$obs, ppc$lo, ppc$hi))
  }

  # ── Convergence Traceplots ──
  if (isTRUE(opts$trace_plot) && length(plot_coef_names) > 0L) {
    .add_section(report, "trace_plots", "Convergence Traceplot", function(tsec) {
      for (nm in plot_coef_names) {
        ch <- scale_chains[[nm]]
        pid <- jaspNg::jasp_safe_slug_id("trace", tolower(sub("^scale", "", nm)))
        spec <- jaspGraphsNg::jg_trace_plot(
          chains          = t(ch),
          parameter_label = unname(plot_labels[nm]),
          x_label         = "Iterations"
        )
        tsec$plot(pid, unname(scale_labels[nm]), spec)
      }
    })
  }

  report
}
