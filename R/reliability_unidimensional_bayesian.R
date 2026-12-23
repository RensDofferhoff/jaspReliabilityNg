# Unidimensional Bayesian Reliability analysis for `jaspReliabilityNg`.

ReliabilityUnidimensionalBayesianOptions <- jaspNg::jasp_options(
  variables                        = jaspNg::opt_vars(default = character(0)),
  scale_ci_level                   = jaspNg::opt_number(default = 0.95),
  scale_omega                      = jaspNg::opt_bool(default = TRUE),
  scale_alpha                      = jaspNg::opt_bool(default = FALSE),
  scale_lambda2                    = jaspNg::opt_bool(default = FALSE),
  scale_splithalf                  = jaspNg::opt_bool(default = FALSE),
  average_inter_item_correlation   = jaspNg::opt_bool(default = FALSE),
  scale_mean                       = jaspNg::opt_bool(default = FALSE),
  scale_var                        = jaspNg::opt_bool(default = FALSE),
  scale_sd                         = jaspNg::opt_bool(default = FALSE),
  mean_sd_scores_method            = jaspNg::opt_enum(c("sumScores", "meanScores"), default = "sumScores"),
  item_ci_level                    = jaspNg::opt_number(default = 0.95),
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
  omega_fit_measures_ci_level      = jaspNg::opt_number(default = 0.90),
  omega_fit_measures_cutoff_rmsea  = jaspNg::opt_number(default = 0.08, min = 0.0, max = 1.0),
  omega_fit_measures_cutoff_cfi_tli = jaspNg::opt_number(default = 0.90, min = 0.0, max = 1.0),
  standardized_loadings            = jaspNg::opt_bool(default = FALSE),
  coefficient_type                 = jaspNg::opt_enum(c("unstandardized", "standardized"), default = "unstandardized"),
  point_estimate                   = jaspNg::opt_enum(c("mean", "median"), default = "mean")
)

.step_rub_prep <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, vars, disp_names, rev_tokens, na_action, samples, burnin, thinning) {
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
    num_df <- .reverse_score_df(num_df, rev_safe, bounds = NULL, safe_to_display = safe_to_disp)
  }

  .check_reliability_data(num_df, disp_names, bayes = TRUE, samples = samples, burnin = burnin, thinning = thinning)

  na_note <- ""
  if (identical(na_action, "listwise") && n_old > nrow(num_df)) {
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
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_it()) else run_it()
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
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_it()) else run_it()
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
    apply(arr, 1L, function(m) stats::cov2cor(m)[2L, 1L])
  }
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_it()) else run_it()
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
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_null()) else run_null()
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
        cm <- stats::cov2cor(cm)
      }
      m[i, , ] <- cm
    }
    if (identical(coef_name, "scaleAlpha")) return(apply(m, 1L, Bayesrel:::applyalpha))
    if (identical(coef_name, "scaleLambda2")) return(apply(m, 1L, Bayesrel:::applylambda2))
    splits <- .odd_even_splits(k)
    apply(m, 1L, .splithalf_cor, splits = splits, standardized = standardized)
  }
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_it()) else run_it()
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
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_it()) else run_it()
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
  ci_scale <- .norm_ci(opts$scale_ci_level, 0.95)
  ci_item  <- .norm_ci(opts$item_ci_level, 0.95)
  ci_scale_pct <- .fmt_ci_pct(ci_scale)
  ci_item_pct  <- .fmt_ci_pct(ci_item)
  pt_method <- opts$point_estimate
  pt_hdr <- sprintf("Posterior %s", pt_method)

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
  plot_labels <- c(
    scaleOmega = "McDonald's \u03c9",
    scaleAlpha = "Cronbach's \u03b1",
    scaleLambda2 = "Guttman's \u03bb\u2082",
    scaleSplithalf = "Split-half coefficient"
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
    jaspNg::jasp_col("estimate",    pt_hdr,        "number"),
    jaspNg::jasp_col("lower",       "Lower",       "number", overtitle = sprintf("%s%% CI", ci_scale_pct)),
    jaspNg::jasp_col("upper",       "Upper",       "number", overtitle = sprintf("%s%% CI", ci_scale_pct))
  )
  if (isTRUE(opts$r_hat)) scale_cols[[length(scale_cols) + 1L]] <- jaspNg::jasp_col("rHat", "R-hat", "number")
  if (isTRUE(opts$effective_sample_size)) scale_cols[[length(scale_cols) + 1L]] <- jaspNg::jasp_col("ess", "ESS", "number")

  if (length(vars) < 2L || (!any(scale_flags) && !any(item_flags))) {
    fn <- if (length(vars) < 2L) "Please enter at least 2 variables to do an analysis." else NULL
    report$table(id = "scale_table", title = "Bayesian Scale Reliability Statistics",
                 columns = scale_cols, rows = list(), footnotes = .make_fn(fn, prefix = "rub_fn"))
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
          gibbs_cor[ci, cj, , ] <- stats::cov2cor(gibbs_cov[ci, cj, , ])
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
    scale_chains$scaleAlpha <- apply(arr, c(1L, 2L), Bayesrel:::applyalpha)
  }
  if (scale_flags["scaleLambda2"] && !is.null(gibbs_cov)) {
    arr <- if (is_std) gibbs_cor else gibbs_cov
    scale_chains$scaleLambda2 <- apply(arr, c(1L, 2L), Bayesrel:::applylambda2)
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
  scale_rows <- list()
  for (nm in names(which(scale_flags))) {
    if (nm %in% names(scale_chains)) {
      ch <- scale_chains[[nm]]
      est <- .point_est_val(as.vector(ch), pt_method)
      hpd <- .hpd_coda(as.vector(ch), prob = ci_scale)
      r <- list(coefficient = unname(scale_labels[nm]), estimate = .num_or_null(est),
                lower = .num_or_null(hpd[1L]), upper = .num_or_null(hpd[2L]))
      if (isTRUE(opts$r_hat)) r$rHat <- .num_or_null(.rhat_chains(ch, autoburnin = TRUE))
      if (isTRUE(opts$effective_sample_size)) r$ess <- .num_or_null(.ess_chains(ch))
      scale_rows[[length(scale_rows) + 1L]] <- r
    } else {
      val <- switch(
        nm,
        scaleMean = .score_statistic(prep$df_safe, opts$mean_sd_scores_method, mean),
        scaleVar  = .score_statistic(prep$df_safe, opts$mean_sd_scores_method, stats::var),
        scaleSd   = .score_statistic(prep$df_safe, opts$mean_sd_scores_method, stats::sd),
        NA_real_
      )
      r <- list(coefficient = unname(scale_labels[nm]), estimate = .num_or_null(val), lower = NULL, upper = NULL)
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
    footnotes = .make_fn(scale_fns, prefix = "rub_scale")
  )

  # ── Individual Item Statistics ──
  item_samps <- list()
  if (any(item_flags)) {
    item_est <- list()
    item_lo  <- list()
    item_hi  <- list()

    if (item_flags["itemDeletedOmega"]) {
      if (k > 2L) {
        # Loop OUTSIDE cached step per dropped item
        mat_s <- NULL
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
        item_samps$itemDeletedOmega <- mat_s
        item_est$itemDeletedOmega <- apply(mat_s, 2L, .point_est_val, method = pt_method)
        hpds <- apply(mat_s, 2L, .hpd_coda, prob = ci_item)
        item_lo$itemDeletedOmega <- hpds[1L, ]; item_hi$itemDeletedOmega <- hpds[2L, ]
      } else {
        item_est$itemDeletedOmega <- rep(NA_real_, k)
        item_lo$itemDeletedOmega  <- rep(NA_real_, k)
        item_hi$itemDeletedOmega  <- rep(NA_real_, k)
      }
    }

    cov_item_drop <- function(cov_arr, fn, ...) {
      dd <- dim(cov_arr)
      flat <- array(cov_arr, c(dd[1L] * dd[2L], dd[3L], dd[4L]))
      out <- matrix(NA_real_, dd[1L] * dd[2L], dd[3L])
      for (i in seq_len(dd[3L])) {
        out[, i] <- apply(flat[, -i, -i, drop = FALSE], 1L, fn, ...)
      }
      out
    }

    if (item_flags["itemDeletedAlpha"]) {
      if (k > 2L && !is.null(gibbs_cov)) {
        ms <- cov_item_drop(if (is_std) gibbs_cor else gibbs_cov, Bayesrel:::applyalpha)
        item_samps$itemDeletedAlpha <- ms
        item_est$itemDeletedAlpha <- apply(ms, 2L, .point_est_val, method = pt_method)
        hpds <- apply(ms, 2L, .hpd_coda, prob = ci_item)
        item_lo$itemDeletedAlpha <- hpds[1L, ]; item_hi$itemDeletedAlpha <- hpds[2L, ]
      } else {
        item_est$itemDeletedAlpha <- rep(NA_real_, k)
        item_lo$itemDeletedAlpha <- rep(NA_real_, k); item_hi$itemDeletedAlpha <- rep(NA_real_, k)
      }
    }

    if (item_flags["itemDeletedLambda2"]) {
      if (k > 2L && !is.null(gibbs_cov)) {
        ms <- cov_item_drop(if (is_std) gibbs_cor else gibbs_cov, Bayesrel:::applylambda2)
        item_samps$itemDeletedLambda2 <- ms
        item_est$itemDeletedLambda2 <- apply(ms, 2L, .point_est_val, method = pt_method)
        hpds <- apply(ms, 2L, .hpd_coda, prob = ci_item)
        item_lo$itemDeletedLambda2 <- hpds[1L, ]; item_hi$itemDeletedLambda2 <- hpds[2L, ]
      } else {
        item_est$itemDeletedLambda2 <- rep(NA_real_, k)
        item_lo$itemDeletedLambda2 <- rep(NA_real_, k); item_hi$itemDeletedLambda2 <- rep(NA_real_, k)
      }
    }

    if (item_flags["itemDeletedSplithalf"]) {
      if (k > 2L && !is.null(gibbs_cov)) {
        splits <- .odd_even_splits(k - 1L)
        ms <- cov_item_drop(gibbs_cov, .splithalf_cor, splits = splits, standardized = is_std)
        item_samps$itemDeletedSplithalf <- ms
        item_est$itemDeletedSplithalf <- apply(ms, 2L, .point_est_val, method = pt_method)
        hpds <- apply(ms, 2L, .hpd_coda, prob = ci_item)
        item_lo$itemDeletedSplithalf <- hpds[1L, ]; item_hi$itemDeletedSplithalf <- hpds[2L, ]
      } else {
        item_est$itemDeletedSplithalf <- rep(NA_real_, k)
        item_lo$itemDeletedSplithalf <- rep(NA_real_, k); item_hi$itemDeletedSplithalf <- rep(NA_real_, k)
      }
    }

    if (item_flags["itemRestCorrelation"]) {
      if (sum(stats::complete.cases(prep$df_safe)) >= .min_complete_rows) {
        ms <- NULL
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
        if (!is.null(ms)) {
          item_est$itemRestCorrelation <- apply(ms, 2L, .point_est_val, method = pt_method)
          hpds <- apply(ms, 2L, .hpd_coda, prob = ci_item)
          item_lo$itemRestCorrelation <- hpds[1L, ]; item_hi$itemRestCorrelation <- hpds[2L, ]
        } else {
          item_est$itemRestCorrelation <- rep(NA_real_, k)
          item_lo$itemRestCorrelation <- rep(NA_real_, k); item_hi$itemRestCorrelation <- rep(NA_real_, k)
        }
      } else {
        item_est$itemRestCorrelation <- rep(NA_real_, k)
        item_lo$itemRestCorrelation <- rep(NA_real_, k); item_hi$itemRestCorrelation <- rep(NA_real_, k)
      }
    }

    if (item_flags["itemMean"]) item_est$itemMean <- colMeans(prep$df_safe, na.rm = TRUE)
    if (item_flags["itemVar"])  item_est$itemVar  <- apply(prep$df_safe, 2L, stats::var, na.rm = TRUE)
    if (item_flags["itemSd"])   item_est$itemSd   <- apply(prep$df_safe, 2L, stats::sd, na.rm = TRUE)

    ci_coefs <- c("itemDeletedOmega", "itemDeletedAlpha", "itemDeletedLambda2",
                  "itemDeletedSplithalf", "itemRestCorrelation")
    sel_item <- names(which(item_flags))
    item_cols <- list(jaspNg::jasp_col("variable", "Item", "string"))
    for (nm in sel_item) {
      ov <- unname(item_labels[nm])
      if (nm %in% ci_coefs) {
        item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("est_", nm), pt_hdr, "number", overtitle = ov)
        item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("lo_", nm), sprintf("Lower %s%% CI", ci_item_pct), "number", overtitle = ov)
        item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("hi_", nm), sprintf("Upper %s%% CI", ci_item_pct), "number", overtitle = ov)
      } else {
        item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col(paste0("est_", nm), ov, "number")
      }
    }
    item_rows <- lapply(seq_len(k), function(i) {
      r <- list(variable = disp_names[i])
      for (nm in sel_item) {
        r[[paste0("est_", nm)]] <- .num_or_null(item_est[[nm]][i])
        if (nm %in% ci_coefs) {
          r[[paste0("lo_", nm)]] <- .num_or_null(item_lo[[nm]][i])
          r[[paste0("hi_", nm)]] <- .num_or_null(item_hi[[nm]][i])
        }
      }
      r
    })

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
      rows      = item_rows,
      footnotes = .make_fn(item_fns, prefix = "rub_item")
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
    prob_rows <- lapply(plot_coef_names, function(nm) {
      post_s <- as.vector(scale_chains[[nm]])
      prior_s <- get_prior_samps(nm)
      list(
        statistic = unname(scale_labels[nm]),
        prior     = .num_or_null(mean(prior_s > low_b & prior_s < high_b, na.rm = TRUE)),
        posterior = .num_or_null(mean(post_s > low_b & post_s < high_b, na.rm = TRUE))
      )
    })
    report$table(
      id    = "probability_table",
      title = sprintf("Probability that Reliability Coefficient is Larger than %.2f and Smaller than %.2f", low_b, high_b),
      columns = list(
        jaspNg::jasp_col("statistic", "Coefficient", "string"),
        jaspNg::jasp_col("prior",     "Prior",       "number", overtitle = "Probability"),
        jaspNg::jasp_col("posterior", "Posterior",   "number", overtitle = "Probability")
      ),
      rows      = prob_rows,
      footnotes = .make_fn(reordered_fn, prefix = "rub_prob")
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
                         srmr = .num_or_null(ofm$srmr), rmsea = NULL, cfi = NULL, tli = NULL)),
        footnotes = .make_fn("B-LR, B-RMSEA, B-CFI, and B-TLI are unavailable with Bayesian imputation. B-SRMR compares the fitted model to the pairwise covariance matrix.", prefix = "rub_fit")
      )
    } else {
      ci_fit <- .norm_ci(opts$omega_fit_measures_ci_level, 0.90)
      cred_lbl <- sprintf("%s%% CI", .fmt_ci_pct(ci_fit))
      rmsea_hpd <- .hpd_coda(ofm$rmsea, prob = ci_fit)
      cfi_hpd   <- .hpd_coda(ofm$cfi, prob = ci_fit)
      tli_hpd   <- .hpd_coda(ofm$tli, prob = ci_fit)
      fit_rows <- list(
        list(estimate = pt_hdr, lr = .num_or_null(ofm$lr), srmr = .num_or_null(ofm$srmr),
             rmsea = .num_or_null(.point_est_val(ofm$rmsea, pt_method)),
             cfi   = .num_or_null(.point_est_val(ofm$cfi, pt_method)),
             tli   = .num_or_null(.point_est_val(ofm$tli, pt_method))),
        list(estimate = sprintf("%s lower bound", cred_lbl), lr = NULL, srmr = NULL,
             rmsea = .num_or_null(rmsea_hpd[1L]), cfi = .num_or_null(cfi_hpd[1L]), tli = .num_or_null(tli_hpd[1L])),
        list(estimate = sprintf("%s upper bound", cred_lbl), lr = NULL, srmr = NULL,
             rmsea = .num_or_null(rmsea_hpd[2L]), cfi = .num_or_null(cfi_hpd[2L]), tli = .num_or_null(tli_hpd[2L])),
        list(estimate = "Relative to cutoff", lr = NULL, srmr = NULL,
             rmsea = .num_or_null(mean(ofm$rmsea < opts$omega_fit_measures_cutoff_rmsea, na.rm = TRUE)),
             cfi   = .num_or_null(mean(ofm$cfi > opts$omega_fit_measures_cutoff_cfi_tli, na.rm = TRUE)),
             tli   = .num_or_null(mean(ofm$tli > opts$omega_fit_measures_cutoff_cfi_tli, na.rm = TRUE)))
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
        footnotes = .make_fn(fit_fns, prefix = "rub_fit")
      )
    }
  }

  # ── Standardized Loadings Table ──
  if (scale_flags["scaleOmega"] && isTRUE(opts$standardized_loadings) && !is.null(std_loadings_est)) {
    lrows <- lapply(seq_along(disp_names), function(i) {
      list(variable = disp_names[i], loadings = .num_or_null(std_loadings_est[i]))
    })
    report$table(
      id    = "loadings_table",
      title = "Standardized Loadings of the Single-Factor Model",
      columns = list(
        jaspNg::jasp_col("variable", "Item",                 "string"),
        jaspNg::jasp_col("loadings", "Standardized loading", "number")
      ),
      rows = lrows
    )
  }

  # ── Posterior Plots ──
  if (isTRUE(opts$posterior_plot) && length(plot_coef_names) > 0L) {
    shade <- if (isTRUE(opts$posterior_plot_shaded) && isTRUE(opts$probability_table)) c(low_b, high_b) else NULL
    .add_section(report, "posterior_plots", "Posterior Plots", function(psec) {
      for (nm in plot_coef_names) {
        samps <- as.vector(scale_chains[[nm]])
        hpd <- .hpd_coda(samps, prob = ci_scale)
        prior_dens <- NULL
        if (isTRUE(opts$posterior_plot_prior_displayed)) {
          ps <- get_prior_samps(nm)
          prior_dens <- stats::density(ps, from = 0, to = 1, n = 512L)
        }
        spec <- .plot_reliability_posterior(
          samples     = samps,
          hpd_lo      = hpd[1L],
          hpd_hi      = hpd[2L],
          label       = unname(plot_labels[nm]),
          fixed_range = isTRUE(opts$posterior_plot_fixed_range),
          shade       = shade,
          prior_dens  = prior_dens
        )
        if (!is.null(spec)) {
          psec$plot(paste0("post_", tolower(sub("^scale", "", nm))), unname(scale_labels[nm]), spec)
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
        pid <- paste0("if_item_", tolower(sub("^itemDeleted", "", nm)))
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
        pid <- paste0("trace_", tolower(sub("^scale", "", nm)))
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
