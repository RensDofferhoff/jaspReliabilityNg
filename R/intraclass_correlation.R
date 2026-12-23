# Intraclass Correlation (ICC) analysis for `jaspReliabilityNg`.

IntraclassCorrelationOptions <- jaspNg::jasp_options(
  variables       = jaspNg::opt_vars(default = character(0)),
  icc_type        = jaspNg::opt_enum(c("icc1", "icc2", "icc3"), default = "icc1"),
  averaged_rating = jaspNg::opt_bool(default = FALSE),
  ci              = jaspNg::opt_bool(default = TRUE),
  ci_level        = jaspNg::opt_number(default = 0.95)
)

.step_icc_oneway <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, vars) {
  df <- view$to_data_frame()
  mat <- as.matrix(as.data.frame(lapply(df[, vars, drop = FALSE], .coerce_to_numeric)))
  if (any(is.infinite(mat), na.rm = TRUE)) {
    return(list(ok = FALSE, error = "The selected variables contain infinite values."))
  }
  rating_counts <- rowSums(!is.na(mat))
  mat <- mat[rating_counts > 0L, , drop = FALSE]
  rating_counts <- rating_counts[rating_counts > 0L]
  if (nrow(mat) < 2L) {
    return(list(ok = FALSE, error = "Intraclass correlation requires at least two subjects with ratings."))
  }
  if (all(rating_counts < 2L)) {
    return(list(ok = FALSE, error = "Intraclass correlation requires repeated ratings for at least one subject. Each subject has only one rating in the selected columns."))
  }

  n_subj <- nrow(mat)
  n_raters <- ncol(mat)
  total_ratings <- sum(rating_counts)
  effective_ratings <- (total_ratings - sum(rating_counts^2) / total_ratings) / (n_subj - 1L)
  df_between <- n_subj - 1L
  df_within <- total_ratings - n_subj
  subject_means <- rowMeans(mat, na.rm = TRUE)
  grand_mean <- stats::weighted.mean(subject_means, rating_counts)
  ms_between <- sum(rating_counts * (subject_means - grand_mean)^2) / df_between
  ms_within <- sum((mat - subject_means)^2, na.rm = TRUE) / df_within

  list(
    ok                = TRUE,
    n_subj            = as.integer(n_subj),
    n_raters          = as.integer(n_raters),
    df_between        = df_between,
    df_within         = df_within,
    ms_between        = ms_between,
    ms_within         = ms_within,
    effective_ratings = effective_ratings,
    any_incomplete    = any(rating_counts != n_raters),
    unequal_counts    = length(unique(rating_counts)) > 1L
  )
}

.step_icc_psych <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, vars, alpha) {
  df <- view$to_data_frame()
  num_df <- as.data.frame(lapply(df[, vars, drop = FALSE], .coerce_to_numeric))
  if (any(vapply(num_df, function(x) any(is.infinite(x), na.rm = TRUE), logical(1L)))) {
    return(list(ok = FALSE, error = "The selected variables contain infinite values."))
  }
  rating_counts <- rowSums(!is.na(num_df))
  num_df <- num_df[rating_counts > 0L, , drop = FALSE]
  rating_counts <- rating_counts[rating_counts > 0L]
  if (nrow(num_df) < 2L) {
    return(list(ok = FALSE, error = "Intraclass correlation requires at least two subjects with ratings."))
  }
  if (all(rating_counts < 2L)) {
    return(list(ok = FALSE, error = "Intraclass correlation requires repeated ratings for at least one subject. Each subject has only one rating in the selected columns."))
  }

  fit <- try(suppressWarnings(suppressMessages(psych::ICC(num_df, alpha = alpha))), silent = TRUE)
  if (inherits(fit, "try-error")) {
    return(list(ok = FALSE, error = "The ICC model could not be estimated. Check that multiple raters have rated some of the same subjects and that the ratings vary."))
  }

  res_df <- fit$results
  list(
    ok       = TRUE,
    n_subj   = as.integer(nrow(num_df)),
    n_raters = as.integer(ncol(num_df)),
    any_na   = anyNA(num_df),
    results  = list(
      type  = as.character(res_df[["type"]]),
      icc   = as.numeric(res_df[["ICC"]]),
      lower = as.numeric(res_df[["lower bound"]]),
      upper = as.numeric(res_df[["upper bound"]])
    )
  )
}

#' @export
intraclassCorrelation <- jaspNg::jasp_analysis(
  "intraclassCorrelation",
  options    = IntraclassCorrelationOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables
  ci_on <- isTRUE(opts$ci)
  ci_level <- .norm_ci(opts$ci_level, 0.95)
  ci_pct <- .fmt_ci_pct(ci_level)

  cols <- list(
    jaspNg::jasp_col("type", "Type", "string"),
    jaspNg::jasp_col("ICC", "Point Estimate", "number")
  )
  if (ci_on) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lower_bound", sprintf("Lower %s%% CI", ci_pct), "number")
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upper_bound", sprintf("Upper %s%% CI", ci_pct), "number")
  }

  if (length(vars) < 2L) {
    report$table(
      id        = "icc_table",
      title     = "Intraclass Correlation",
      columns   = cols,
      rows      = list(),
      footnotes = .make_fn("Please select at least 2 columns", prefix = "icc_fn")
    )
    return(report)
  }

  view <- data$select(vars)
  type_upper <- toupper(opts$icc_type)
  averaged <- isTRUE(opts$averaged_rating)
  one_way <- identical(type_upper, "ICC1")

  if (one_way) {
    fit <- .step_icc_oneway(view, vars)
    if (!isTRUE(fit$ok)) {
      jaspNg::jasp_validation_error(fit$error)
    }
    k_eff <- if (averaged) 1.0 else fit$effective_ratings
    coef_fn <- function(between) (between - fit$ms_within) / (between + (k_eff - 1.0) * fit$ms_within)
    icc_est <- coef_fn(fit$ms_between)
    if (!is.finite(icc_est)) {
      jaspNg::jasp_validation_error("The ICC is undefined for the selected ratings. Check that there is variation among subjects.")
    }
    lo_val <- NA_real_
    hi_val <- NA_real_
    if (ci_on) {
      alpha_tail <- (1.0 - ci_level) / 2.0
      lo_val <- coef_fn(fit$ms_between / stats::qf(alpha_tail, fit$df_between, fit$df_within, lower.tail = FALSE))
      hi_val <- coef_fn(fit$ms_between * stats::qf(alpha_tail, fit$df_within, fit$df_between, lower.tail = FALSE))
    }
    n_subj <- fit$n_subj
    n_raters <- fit$n_raters
    unequal <- fit$unequal_counts
    show_eff_note <- averaged && isTRUE(fit$any_incomplete)
    eff_k <- fit$effective_ratings
  } else {
    fit <- .step_icc_psych(view, vars, alpha = 1.0 - ci_level)
    if (!isTRUE(fit$ok)) {
      jaspNg::jasp_validation_error(fit$error)
    }
    res_type <- if (averaged) paste0(type_upper, "k") else type_upper
    idx <- match(res_type, fit$results$type)
    if (is.na(idx)) {
      jaspNg::jasp_validation_error("The requested ICC type could not be extracted from the model.")
    }
    icc_est <- fit$results$icc[idx]
    if (!is.finite(icc_est)) {
      jaspNg::jasp_validation_error("The ICC is undefined for the selected ratings. Check that there is variation among subjects.")
    }
    lo_val <- fit$results$lower[idx]
    hi_val <- fit$results$upper[idx]
    n_subj <- fit$n_subj
    n_raters <- fit$n_raters
    unequal <- isTRUE(fit$any_na)
    show_eff_note <- FALSE
    eff_k <- NA_real_
  }

  label_type <- paste0(type_upper, if (averaged) ",k" else ",1")
  row <- list(type = label_type, ICC = .num_or_null(icc_est))
  if (ci_on) {
    row$lower_bound <- .num_or_null(lo_val)
    row$upper_bound <- .num_or_null(hi_val)
  }

  fns <- c(sprintf("%d subjects and %d raters/measurements. ICC type as referenced by Shrout & Fleiss (1979).",
                   n_subj, n_raters))
  if (show_eff_note) {
    fns <- c(fns, sprintf("The averaged ICC uses an effective number of %s ratings per subject.",
                          format(eff_k, digits = 3L)))
  }
  if (ci_on && isTRUE(unequal)) {
    fns <- c(fns, "The F-based confidence interval is approximate when ratings are incomplete.")
  }

  report$table(
    id        = "icc_table",
    title     = "Intraclass Correlation",
    columns   = cols,
    rows      = list(row),
    footnotes = .make_fn(fns, prefix = "icc_fn")
  )
  report
}
