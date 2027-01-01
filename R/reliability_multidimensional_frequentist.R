# Multidimensional Frequentist Reliability analysis for `jaspReliabilityNg`.

ReliabilityMultidimensionalFrequentistOptions <- jaspNg::jasp_options(
  factors                 = jaspNg::opt_list(
    default = list(),
    item_schema = jaspNg::jasp_options(
      indicators = jaspNg::opt_vars(default = character(0)),
      name       = jaspNg::opt_string(default = ""),
      title      = jaspNg::opt_string(default = "")
    )
  ),
  model_type              = jaspNg::opt_enum(c("secondOrder", "biFactor", "correlated"), default = "secondOrder"),
  ci_level                = jaspNg::opt_ci(default = 0.95),
  mean_sd_scores_method   = jaspNg::opt_enum(c("sumScores", "meanScores"), default = "sumScores"),
  item_dropped_omega_t    = jaspNg::opt_bool(default = FALSE),
  item_dropped_omega_h    = jaspNg::opt_bool(default = FALSE),
  item_rest_correlation   = jaspNg::opt_bool(default = FALSE),
  fit_measures            = jaspNg::opt_bool(default = FALSE),
  standardized_loadings   = jaspNg::opt_bool(default = FALSE),
  reverse_scaled_items    = jaspNg::opt_vars(default = character(0)),
  ci_method               = jaspNg::opt_enum(c("analytic", "bootstrapped"), default = "analytic"),
  bootstrap_samples       = jaspNg::opt_int(default = 1000L, min = 100L),
  na_action               = jaspNg::opt_enum(c("fiml", "listwise"), default = "fiml"),
  set_seed                = jaspNg::opt_bool(default = FALSE),
  seed                    = jaspNg::opt_int(default = 1234L, min = 1L),
  samples_saving_disabled = jaspNg::opt_bool(default = FALSE)
)

.rmf_analysis_data <- function(df, na_action) {
  if (!identical(na_action, "listwise")) {
    df[rowSums(!is.na(df)) > 0L, , drop = FALSE]
  } else {
    df[stats::complete.cases(df), , drop = FALSE]
  }
}

.step_rmf_prep <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, all_items, disp_names, rev_tokens, na_action) {
  p <- .prep_safe_num_df(view, all_items, disp_names, rev_tokens)
  ana_df <- .rmf_analysis_data(p$df, na_action)
  .check_reliability_data(ana_df, disp_names, bayes = FALSE)
  list(df_safe = p$df, ana_df = ana_df, safe_names = p$safe_names, tok_to_safe = p$tok_to_safe)
}

.rmf_fit_once <- function(df_safe, syntax, model_type, ci_level, missing_arg, want_fit) {
  try(jaspNg::jasp_with_sandbox_guards(
    Bayesrel::omegasCFA(
      data         = as.data.frame(df_safe),
      model        = syntax,
      model.type   = model_type,
      interval     = ci_level,
      missing      = missing_arg,
      fit.measures = want_fit
    ),
    single_core = FALSE,
    null_device = FALSE,
    quiet = TRUE,
    suppress_warnings = TRUE
  ), silent = TRUE)
}

.step_rmf_fit <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    prep, syntax, model_type, ci_level, missing_arg, want_fit, n_factors) {
  fit <- jaspNg::jasp_with_sandbox_guards(
    .rmf_fit_once(prep$df_safe, syntax, model_type, ci_level, missing_arg, want_fit),
    quiet = TRUE,
    suppress_warnings = TRUE
  )
  if (inherits(fit, "try-error")) {
    return(list(ok = FALSE, error = as.character(conditionMessage(attr(fit, "condition")))))
  }
  if (is.null(fit$diagnostics)) {
    return(list(
      ok    = FALSE,
      error = "Bayesrel >= 0.8.0 is required for multidimensional frequentist reliability (detected an older Bayesrel release without diagnostics/lavaan.fit)."
    ))
  }
  if (!isTRUE(fit$diagnostics$converged)) {
    return(list(
      ok    = FALSE,
      error = "The factor model did not converge, so the coefficients cannot be interpreted. Consider a different model, or check the items assigned to each factor."
    ))
  }

  # Extract specific loadings by item+factor name from lavaan::parameterEstimates
  safe_items <- prep$safe_names
  std <- lavaan::parameterEstimates(fit$lavaan.fit, standardized = TRUE)
  fac_labels <- paste0(if (identical(model_type, "biFactor")) "s" else "f", seq_len(n_factors))
  specific <- matrix(NA_real_, length(safe_items), n_factors, dimnames = list(safe_items, NULL))
  for (i in seq_len(n_factors)) {
    rows <- std$op == "=~" & std$lhs == fac_labels[i]
    l_by_item <- stats::setNames(as.numeric(std$std.all[rows]), as.character(std$rhs[rows]))
    specific[names(l_by_item), i] <- l_by_item
  }

  fit_meas <- NULL
  srmr_sum <- NULL
  if (isTRUE(want_fit) && !is.null(fit$model$fit.measures) && !is.null(fit$model$srmr.summary)) {
    chisq_nms <- c("chisq", "df", "pvalue", "cfi", "tli",
                   "rmsea", "rmsea.ci.lower", "rmsea.ci.upper", "rmsea.pvalue", "aic", "bic")
    srmr_nms <- c("usrmr", "usrmr.ci.lower", "usrmr.ci.upper", "usrmr.closefit.pvalue")
    fit_meas <- as.numeric(fit$model$fit.measures[chisq_nms])
    srmr_sum <- as.numeric(unlist(fit$model$srmr.summary[srmr_nms, ]))
  }

  list(
    ok                = TRUE,
    omega_t_est       = as.numeric(fit$omega_t$est)[1L],
    omega_t_conf      = if (!is.null(fit$omega_t$conf)) as.numeric(fit$omega_t$conf) else c(NA_real_, NA_real_),
    omega_h_est       = if (!is.null(fit$omega_h$est)) as.numeric(fit$omega_h$est)[1L] else NA_real_,
    omega_h_conf      = if (!is.null(fit$omega_h$conf)) as.numeric(fit$omega_h$conf) else c(NA_real_, NA_real_),
    se_available      = isTRUE(fit$diagnostics$se.available),
    admissible        = isTRUE(fit$diagnostics$admissible),
    fit_measures_vals = fit_meas,
    srmr_vals         = srmr_sum,
    loadings_general  = if (!is.null(fit$loadings$general)) as.numeric(fit$loadings$general) else NULL,
    loadings_specific = specific
  )
}

.rmf_boot_impl <- function(prep, syntax, model_type, missing_arg, n_boot, seed = NULL) {
  boot_data <- prep$ana_df
  n <- nrow(boot_data)
  correlated <- identical(model_type, "correlated")
  samples <- matrix(NA_real_, n_boot, 2L, dimnames = list(NULL, c("omegaT", "omegaH")))

  run_loop <- function() {
    jaspNg::jasp_with_sandbox_guards({
      for (i in seq_len(n_boot)) {
        if ((i %% 10L) == 0L) jaspNg::jasp_check_cancelled()
        resamp <- boot_data[sample.int(n, size = n, replace = TRUE), , drop = FALSE]
        fb <- .rmf_fit_once(resamp, syntax, model_type, 0.95, missing_arg, FALSE)
        if (!inherits(fb, "try-error") && isTRUE(fb$diagnostics$converged)) {
          samples[i, "omegaT"] <- as.numeric(fb$omega_t$est)[1L]
          if (!correlated && !is.null(fb$omega_h$est)) {
            samples[i, "omegaH"] <- as.numeric(fb$omega_h$est)[1L]
          }
        }
      }
      samples
    }, quiet = TRUE, suppress_warnings = TRUE)
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, run_loop())
}

.step_rmf_boot <- jaspNg::jasp_step(cache = "always") %jasp% function(
    prep, syntax, model_type, missing_arg, n_boot, seed) {
  .rmf_boot_impl(prep, syntax, model_type, missing_arg, n_boot, seed = seed)
}

.step_rmf_item_dropped_one <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    prep, drop_safe_item, reduced_syntax, model_type, missing_arg, omega_h_est) {
  red_df <- prep$ana_df[, setdiff(prep$safe_names, drop_safe_item), drop = FALSE]
  fit <- jaspNg::jasp_with_sandbox_guards(
    .rmf_fit_once(red_df, reduced_syntax, model_type, 0.95, missing_arg, FALSE),
    quiet = TRUE,
    suppress_warnings = TRUE
  )
  if (inherits(fit, "try-error") || !isTRUE(fit$diagnostics$converged)) {
    return(list(omega_t = NA_real_, omega_h = NA_real_, inadmissible = FALSE))
  }
  list(
    omega_t      = as.numeric(fit$omega_t$est)[1L],
    omega_h      = if (isTRUE(omega_h_est) && !is.null(fit$omega_h$est)) as.numeric(fit$omega_h$est)[1L] else NA_real_,
    inadmissible = !isTRUE(fit$diagnostics$admissible)
  )
}

.rmf_diag_footnotes <- function(fit, ci_method, gen_unid) {
  notes <- character(0)
  if (!isTRUE(fit$se_available) && identical(ci_method, "analytic")) {
    notes <- c(notes, if (isTRUE(gen_unid)) {
      "Standard errors could not be computed for this model, so no confidence intervals are reported."
    } else {
      "Standard errors could not be computed, so no confidence intervals are reported. The factor model is probably not identified."
    })
  }
  if (!isTRUE(fit$admissible)) {
    notes <- c(notes, "The factor model solution is inadmissible, for example because of a negative variance estimate. The coefficients may fall outside the interval [0, 1].")
  }
  notes
}

#' @export
reliabilityMultidimensionalFrequentist <- jaspNg::jasp_analysis(
  "reliabilityMultidimensionalFrequentist",
  options    = ReliabilityMultidimensionalFrequentistOptions,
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

  scale_cols <- list(
    jaspNg::jasp_col("coefficient", "Coefficient", "string"),
    jaspNg::jasp_col("estimate",    "Estimate",    "number"),
    jaspNg::jasp_col("lower",       "Lower",       "number", overtitle = ci_over),
    jaspNg::jasp_col("upper",       "Upper",       "number", overtitle = ci_over)
  )

  if (!ready) {
    report$table(
      id        = "scale_table",
      title     = "Frequentist Scale Reliability Statistics",
      columns   = scale_cols,
      rows      = list(),
      footnotes = "Please assign at least two factors with at least two items each."
    )
    return(report)
  }

  if (identical(model_type, "biFactor") && .multidim_has_cross_loadings(factors)) {
    jaspNg::jasp_validation_error("The bi-factor model does not support items that load on more than one factor. Assign each item to a single factor, or select the second-order or correlated-factors model.")
  }
  bf_err <- .multidim_bifactor_error(factors, model_type, bayesian = FALSE)
  if (!is.null(bf_err)) jaspNg::jasp_validation_error(bf_err)

  view <- data$select(all_items)
  disp_names <- .disp_names(data, all_items)
  rev_tokens <- opts$reverse_scaled_items
  rev_disp <- .disp_names(data, intersect(rev_tokens, all_items))

  prep <- .step_rmf_prep(view, all_items, disp_names, rev_tokens, opts$na_action)
  syntax <- .multidim_build_syntax(factors, prep$tok_to_safe)
  missing_arg <- if (identical(opts$na_action, "listwise")) "listwise" else "fiml"
  titles <- .multidim_factor_titles(factors)

  fit <- .step_rmf_fit(prep, syntax, model_type, ci_level, missing_arg, isTRUE(opts$fit_measures), length(titles))
  if (!isTRUE(fit$ok)) {
    jaspNg::jasp_validation_error(fit$error)
  }

  has_omh <- .multidim_has_omega_h(model_type)
  gen_unid <- .multidim_general_unidentified(factors, model_type)
  omh_est <- .multidim_omega_h_estimable(factors, model_type)
  diag_fns <- .rmf_diag_footnotes(fit, opts$ci_method, gen_unid)

  boot_samples <- NULL
  if (identical(opts$ci_method, "bootstrapped")) {
    n_boot <- as.integer(opts$bootstrap_samples)
    boot_samples <- if (isTRUE(opts$set_seed)) {
      .step_rmf_boot(prep, syntax, model_type, missing_arg, n_boot, as.integer(opts$seed))
    } else {
      .rmf_boot_impl(prep, syntax, model_type, missing_arg, n_boot, seed = NULL)
    }
  }

  get_ci <- function(key, wald_conf) {
    if (is.null(boot_samples)) return(wald_conf)
    jaspBayesNg::jb_equal_tailed_interval(boot_samples[, key], prob = ci_level)
  }

  # 1. Scale Table
  ot_ci <- get_ci("omegaT", fit$omega_t_conf)
  scale_rows <- list(
    list(coefficient = "McDonald's \u03c9\u209c", estimate = jaspNg::jasp_cell_num(fit$omega_t_est),
         lower = jaspNg::jasp_cell_num(ot_ci[1L]), upper = jaspNg::jasp_cell_num(ot_ci[2L]))
  )
  scale_fns <- diag_fns
  if (omh_est) {
    oh_ci <- get_ci("omegaH", fit$omega_h_conf)
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = "McDonald's \u03c9\u2095", estimate = jaspNg::jasp_cell_num(fit$omega_h_est),
      lower = jaspNg::jasp_cell_num(oh_ci[1L]), upper = jaspNg::jasp_cell_num(oh_ci[2L])
    )
  } else if (has_omh) {
    scale_rows[[length(scale_rows) + 1L]] <- list(
      coefficient = "McDonald's \u03c9\u2095", estimate = NULL, lower = NULL, upper = NULL
    )
    scale_fns <- c(scale_fns, "McDonald's \u03c9\u2095 is not reported because it is not identified with only two group factors: the loadings of the general factor are determined only up to their product, so the data carry no information about it. Assign the items to at least three group factors, or choose the bi-factor model. McDonald's \u03c9\u209c is unaffected.")
  } else {
    scale_fns <- c(scale_fns, "McDonald's \u03c9\u2095 is shown only for the second-order and bi-factor models, not the correlated-factors model.")
  }

  pairwise <- !identical(opts$na_action, "listwise")
  cc <- stats::cor(prep$df_safe, use = if (pairwise) "pairwise.complete.obs" else "complete.obs")
  scale_rows[[length(scale_rows) + 1L]] <- list(
    coefficient = "Average interitem correlation", estimate = jaspNg::jasp_cell_num(mean(cc[lower.tri(cc)])),
    lower = NULL, upper = NULL
  )
  scale_rows[[length(scale_rows) + 1L]] <- list(
    coefficient = "Mean", estimate = jaspNg::jasp_cell_num(.score_statistic(prep$ana_df, opts$mean_sd_scores_method, jaspStatsNg::js_safe_mean)),
    lower = NULL, upper = NULL
  )
  scale_rows[[length(scale_rows) + 1L]] <- list(
    coefficient = "SD", estimate = jaspNg::jasp_cell_num(.score_statistic(prep$ana_df, opts$mean_sd_scores_method, jaspStatsNg::js_safe_std)),
    lower = NULL, upper = NULL
  )
  inc_note <- .incomplete_scores_footnote(prep$ana_df)
  if (nzchar(inc_note)) scale_fns <- c(scale_fns, inc_note)
  if (!is.null(boot_samples)) {
    n_fail <- sum(is.na(boot_samples[, "omegaT"]))
    if (n_fail > 0L) {
      scale_fns <- c(scale_fns, sprintf("%d of %d bootstrap samples did not converge and were excluded from the interval.",
                                        n_fail, nrow(boot_samples)))
    }
  }
  report$table(
    id        = "scale_table",
    title     = "Frequentist Scale Reliability Statistics",
    columns   = scale_cols,
    rows      = scale_rows,
    footnotes = scale_fns
  )

  # 2. Item Table
  show_ot <- isTRUE(opts$item_dropped_omega_t)
  show_oh <- isTRUE(opts$item_dropped_omega_h) && has_omh
  show_ir <- isTRUE(opts$item_rest_correlation)
  if (show_ot || show_oh || show_ir) {
    k <- length(all_items)
    om_t_vec <- rep(NA_real_, k)
    om_h_vec <- rep(NA_real_, k)
    inadm_vec <- rep(FALSE, k)
    item_fns <- character(0)

    if (show_ot || show_oh) {
      # Loop OUTSIDE cached step per dropped item
      for (i in seq_len(k)) {
        red_factors <- lapply(factors, function(f) list(indicators = setdiff(f$indicators, all_items[i]), name = f$name, title = f$title))
        if (!.multidim_ready(red_factors) || !is.null(.multidim_bifactor_error(red_factors, model_type, bayesian = FALSE))) next
        red_syn <- .multidim_build_syntax(red_factors, prep$tok_to_safe)
        r_i <- .step_rmf_item_dropped_one(prep, prep$safe_names[i], red_syn, model_type, missing_arg, omh_est)
        om_t_vec[i] <- r_i$omega_t
        om_h_vec[i] <- r_i$omega_h
        inadm_vec[i] <- isTRUE(r_i$inadmissible)
      }
      if (anyNA(c(if (show_ot) om_t_vec, if (show_oh && omh_est) om_h_vec))) {
        item_fns <- c(item_fns, if (identical(model_type, "biFactor")) {
          "Empty cells indicate that the model could not be estimated without this item, for instance because a bi-factor group would be left with fewer than three items."
        } else {
          "Empty cells indicate that the model could not be estimated without this item, for instance because a factor would be left with fewer than two items."
        })
      }
      item_fns <- c(item_fns, "No confidence intervals are reported for the if-item-dropped coefficients.")
      if (any(inadm_vec)) {
        item_fns <- c(item_fns, sprintf(
          "The factor model solution was inadmissible when dropping the following items: %s. These coefficients may fall outside the interval [0, 1].",
          paste(disp_names[inadm_vec], collapse = ", ")
        ))
      }
    }

    ir_vec <- rep(NA_real_, k)
    if (show_ir) {
      has_enough <- sum(stats::complete.cases(prep$ana_df)) >= .min_complete_rows
      if (has_enough) {
        for (i in seq_len(k)) {
          ir_vec[i] <- jaspStatsNg::js_safe_cor(prep$ana_df[, i], .rest_scores(prep$ana_df, i))
        }
      }
      if (nzchar(inc_note)) item_fns <- c(item_fns, inc_note)
    }
    if (length(rev_disp) > 0L) item_fns <- c(item_fns, .reverse_scaled_footnote(rev_disp))

    item_cols <- list(jaspNg::jasp_col("item", "Item", "string"))
    item_df <- data.frame(item = disp_names, stringsAsFactors = FALSE)
    if (show_ot) {
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("omegaT", "McDonald's \u03c9\u209c (if item dropped)", "number")
      item_df$omegaT <- om_t_vec
    }
    if (show_oh) {
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("omegaH", "McDonald's \u03c9\u2095 (if item dropped)", "number")
      item_df$omegaH <- om_h_vec
    }
    if (show_ir) {
      item_cols[[length(item_cols) + 1L]] <- jaspNg::jasp_col("itemRestCorrelation", "Item-rest correlation", "number")
      item_df$itemRestCorrelation <- ir_vec
    }
    report$table(
      id        = "item_table",
      title     = "Frequentist Individual Item Reliability Statistics",
      columns   = item_cols,
      rows      = item_df,
      footnotes = item_fns
    )
  }

  # 3. Fit Measures Table
  if (isTRUE(opts$fit_measures)) {
    fit_cols <- list(
      jaspNg::jasp_col("measure", "Fit measure", "string"),
      jaspNg::jasp_col("value",   "Value",       "number")
    )
    if (is.null(fit$fit_measures_vals) || is.null(fit$srmr_vals)) {
      report$table(
        id = "fit_table", title = "Fit Measures of the Factor Model",
        columns = fit_cols, rows = list(),
        footnotes = "The fit measures could not be computed for this factor model."
      )
    } else {
      lbls <- c("\u03c7\u00b2", "df", "p", "CFI", "TLI", "RMSEA",
                "RMSEA 90% CI lower", "RMSEA 90% CI upper", "RMSEA p-value",
                "AIC", "BIC", "SRMR", "SRMR 90% CI lower", "SRMR 90% CI upper", "SRMR p-value")
      report$table(
        id        = "fit_table",
        title     = "Fit Measures of the Factor Model",
        columns   = fit_cols,
        rows      = data.frame(measure = lbls, value = c(fit$fit_measures_vals, fit$srmr_vals), stringsAsFactors = FALSE),
        footnotes = diag_fns
      )
    }
  }

  # 4. Standardized Factor Loadings
  if (isTRUE(opts$standardized_loadings)) {
    .add_section(report, "loadings_section", "Standardized Factor Loadings", function(sec) {
      bi_factor <- identical(model_type, "biFactor")
      second_order <- identical(model_type, "secondOrder")

      ic <- list(jaspNg::jasp_col("item", "Item", "string"))
      idf <- data.frame(item = disp_names, stringsAsFactors = FALSE)
      if (bi_factor) {
        ic[[length(ic) + 1L]] <- jaspNg::jasp_col("general", "General", "number")
        idf$general <- as.numeric(fit$loadings_general)
      }
      for (j in seq_along(titles)) {
        col_nm <- paste0("factor", j)
        ic[[length(ic) + 1L]] <- jaspNg::jasp_col(col_nm, titles[j], "number")
        idf[[col_nm]] <- as.numeric(fit$loadings_specific[, j])
      }
      sec$table(
        id = "item_loadings", title = "Item Loadings",
        columns = ic, rows = idf, footnotes = diag_fns
      )

      if (second_order) {
        sec$table(
          id    = "factor_loadings",
          title = "Group Factor Loadings on the General Factor",
          columns = list(
            jaspNg::jasp_col("factor",  "Factor",  "string"),
            jaspNg::jasp_col("loading", "Loading", "number")
          ),
          rows = data.frame(
            factor  = titles,
            loading = if (gen_unid) rep(NA_real_, length(titles)) else as.numeric(fit$loadings_general),
            stringsAsFactors = FALSE
          )
        )
      }
    })
  }

  report
}
