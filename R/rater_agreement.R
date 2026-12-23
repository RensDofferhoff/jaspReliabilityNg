# Frequentist Rater Agreement analysis for `jaspReliabilityNg`
# (Cohen's kappa, Fleiss' kappa, Krippendorff's alpha, Kendall's W).

RaterAgreementOptions <- jaspNg::jasp_options(
  variables                  = jaspNg::opt_vars(default = character(0)),
  variables_types            = jaspNg::opt_any(default = NULL, alias = "variables.types"),
  data_structure             = jaspNg::opt_enum(c("ratersInColumns", "ratersInRows"), default = "ratersInColumns"),
  raters_in_columns          = jaspNg::opt_bool(default = TRUE),
  raters_in_rows             = jaspNg::opt_bool(default = FALSE),
  cohens_kappa               = jaspNg::opt_bool(default = FALSE),
  cohens_kappa_type          = jaspNg::opt_enum(c("unweighted", "weighted"), default = "unweighted"),
  weight_type                = jaspNg::opt_enum(c("quadratic", "linear"), default = "quadratic"),
  fleiss_kappa               = jaspNg::opt_bool(default = FALSE),
  krippendorffs_alpha        = jaspNg::opt_bool(default = FALSE),
  krippendorffs_alpha_method = jaspNg::opt_enum(c("nominal", "ordinal", "interval", "ratio"), default = "nominal"),
  kendall_w                  = jaspNg::opt_bool(default = FALSE),
  correct_for_ties           = jaspNg::opt_bool(default = TRUE),
  ci                         = jaspNg::opt_bool(default = TRUE),
  ci_level                   = jaspNg::opt_number(default = 0.95),
  bootstrap_samples          = jaspNg::opt_int(default = 1000L, min = 100L),
  set_seed                   = jaspNg::opt_bool(default = FALSE),
  seed                       = jaspNg::opt_int(default = 1L)
)

.ra_resolve_structure <- function(opts) {
  ds <- opts$data_structure
  if (identical(ds, "ratersInRows") || isTRUE(opts$raters_in_rows)) "ratersInRows" else "ratersInColumns"
}

.step_ra_cohens_kappa <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, vars, var_types, data_structure, weighted, weight_type, ci_level, disp_names) {
  if (any(var_types == "scale")) {
    return(list(ok = FALSE, error = "Cohen's kappa requires nominal or ordinal variables. Remove scale variables or change their type."))
  }
  if (isTRUE(weighted) && any(var_types == "nominal")) {
    return(list(ok = FALSE, error = "Weighted Cohen's kappa requires ordinal variables. Remove nominal variables or change their type."))
  }
  df_raw <- view$to_data_frame()[, vars, drop = FALSE]
  dataset <- .rater_handle_data(df_raw, data_structure, alpha_ordinal = FALSE)
  if (ncol(dataset) < 2L) {
    return(list(ok = FALSE, error = "Cohen's kappa requires at least 2 raters/measurements."))
  }
  if (nrow(dataset) <= 2L) {
    return(list(ok = FALSE, error = "Cohen's kappa requires at least 3 subjects/items."))
  }

  col_labels <- if (identical(data_structure, "ratersInColumns")) disp_names else colnames(dataset)
  possible_pairs <- utils::combn(ncol(dataset), 2L)
  n_pairs <- ncol(possible_pairs)

  cohen_data <- dataset
  cohen_levels <- NULL
  if (any(.rater_is_discrete(cohen_data))) {
    u_lvls <- .rater_union_levels(cohen_data)
    if (isTRUE(weighted) && !isTRUE(u_lvls$ordered)) {
      return(list(ok = FALSE, error = .rater_ambiguous_order_msg("Weighted Cohen's kappa")))
    }
    cohen_data <- as.data.frame(.rater_union_codes(cohen_data, u_lvls$levels))
    cohen_levels <- seq_along(u_lvls$levels)
  }

  weight_exp <- if (identical(weight_type, "quadratic")) 2 else 1
  k_row <- if (isTRUE(weighted)) 2L else 1L
  pair_strings <- apply(possible_pairs, 2L, function(pr) paste(col_labels[pr], collapse = " - "))

  all_kappas <- rep(NA_real_, n_pairs)
  all_se <- rep(NA_real_, n_pairs)
  all_lo <- rep(NA_real_, n_pairs)
  all_hi <- rep(NA_real_, n_pairs)
  pair_n <- integer(n_pairs)
  failed_for <- rep(NA_character_, n_pairs)

  for (j in seq_len(n_pairs)) {
    pd <- cohen_data[, possible_pairs[, j], drop = FALSE]
    pd <- pd[stats::complete.cases(pd), , drop = FALSE]
    pair_n[j] <- nrow(pd)
    if (nrow(pd) < 3L) {
      failed_for[j] <- "fewer than 3 jointly rated subjects/items"
      next
    }
    if (length(unique(unlist(pd))) < 2L) {
      failed_for[j] <- "the ratings do not vary"
      next
    }
    pk <- try(suppressWarnings(psych::cohen.kappa(
      pd, alpha = 1.0 - ci_level, w.exp = weight_exp, levels = cohen_levels
    )), silent = TRUE)
    est <- if (inherits(pk, "try-error")) NaN else as.numeric(pk$confid[k_row, 2L])
    if (!is.finite(est)) {
      failed_for[j] <- "the coefficient is not estimable"
      next
    }
    all_kappas[j] <- est
    all_se[j] <- sqrt(if (isTRUE(weighted)) pk$var.weighted else pk$var.kappa)
    all_lo[j] <- as.numeric(pk$confid[k_row, 1L])
    all_hi[j] <- as.numeric(pk$confid[k_row, 3L])
  }

  valid <- is.na(failed_for)
  if (!any(valid)) {
    return(list(
      ok = FALSE,
      error = sprintf("Cohen's kappa could not be computed for any rater pair: %s.",
                      paste(unique(failed_for), collapse = "; "))
    ))
  }

  n_levels <- length(unique(stats::na.omit(unlist(lapply(dataset, as.character)))))
  list(
    ok           = TRUE,
    pair_strings = pair_strings,
    average      = mean(all_kappas[valid]),
    kappas       = all_kappas,
    se           = all_se,
    lower        = all_lo,
    upper        = all_hi,
    pair_n       = pair_n,
    valid        = valid,
    failed_for   = failed_for,
    n_subjects   = as.integer(sum(rowSums(!is.na(dataset)) >= 2L)),
    n_raters     = as.integer(ncol(dataset)),
    any_missing  = anyNA(dataset),
    n_levels     = as.integer(n_levels)
  )
}

.step_ra_fleiss_kappa <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, vars, var_types, data_structure) {
  if (any(var_types == "scale")) {
    return(list(ok = FALSE, error = "Fleiss' kappa requires nominal or ordinal variables. Remove scale variables or change their type."))
  }
  df_raw <- view$to_data_frame()[, vars, drop = FALSE]
  dataset <- .rater_handle_data(df_raw, data_structure, alpha_ordinal = FALSE)
  if (ncol(dataset) < 2L) {
    return(list(ok = FALSE, error = "Fleiss' kappa requires at least 2 raters/measurements."))
  }

  fleiss_data <- as.data.frame(lapply(dataset, as.character), stringsAsFactors = FALSE)
  complete_ratings <- as.matrix(stats::na.omit(fleiss_data))
  if (nrow(complete_ratings) < 3L) {
    return(list(ok = FALSE, error = "Fleiss' kappa requires at least 3 complete subjects/items (rows without missing ratings). Check whether raters are in columns or rows."))
  }

  present <- unique(as.character(as.vector(complete_ratings)))
  if (!anyNA(suppressWarnings(as.numeric(present)))) {
    categories <- present[order(as.numeric(present))]
  } else {
    all_lvls <- .rater_union_levels(dataset)$levels
    categories <- all_lvls[all_lvls %in% present]
  }
  if (length(categories) < 2L) {
    return(list(ok = FALSE, error = "Fleiss' kappa is not estimable: all ratings fall into a single category."))
  }

  ns <- nrow(complete_ratings)
  nr <- ncol(complete_ratings)
  counts <- t(apply(complete_ratings, 1L, function(row) table(factor(as.character(row), levels = categories))))
  proportions <- counts / nr
  agreements <- counts * (counts - 1) / (nr * (nr - 1))
  pj <- colMeans(proportions)
  observed <- colMeans(agreements)
  expected <- pj^2
  overall_kappa <- sum(observed - expected) / (1 - sum(expected))
  cat_kappas <- (observed - expected) / (pj * (1 - pj))

  overall_infl <- (rowSums(agreements) - 2 * (1 - overall_kappa) * drop(proportions %*% pj)) / (1 - sum(expected))
  cat_slope <- 2 * pj + cat_kappas * (1 - 2 * pj)
  cat_infl <- sweep(agreements - sweep(proportions, 2L, cat_slope, "*"), 2L, pj * (1 - pj), "/")
  se <- c(stats::sd(overall_infl), apply(cat_infl, 2L, stats::sd)) / sqrt(ns)

  list(
    ok          = TRUE,
    labels      = c("Overall", categories),
    kappas      = c(overall_kappa, as.numeric(cat_kappas)),
    se          = as.numeric(se),
    n_subjects  = as.integer(ns),
    n_raters    = as.integer(nr),
    any_missing = anyNA(dataset)
  )
}

.step_ra_kripp_est <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, vars, data_structure, method) {
  df_raw <- view$to_data_frame()[, vars, drop = FALSE]
  dataset <- .rater_handle_data(df_raw, data_structure, alpha_ordinal = identical(method, "ordinal"))
  prep <- .kripp_alpha_prepare(dataset, method)
  if (!is.null(prep$error)) return(list(ok = FALSE, error = prep$error))
  ratings <- prep$ratings
  k_alpha <- .kripp_alpha_estimate(t(ratings), method)
  if (!is.finite(k_alpha)) {
    return(list(ok = FALSE, error = "Krippendorff's alpha is not estimable for these data."))
  }
  list(
    ok            = TRUE,
    alpha         = k_alpha,
    n_subjects    = as.integer(nrow(ratings)),
    n_raters      = as.integer(ncol(ratings)),
    n_orig_rows   = as.integer(nrow(dataset)),
    any_missing   = anyNA(ratings)
  )
}

.kripp_boot_impl <- function(view, vars, data_structure, method, n_boot, seed = NULL) {
  df_raw <- view$to_data_frame()[, vars, drop = FALSE]
  dataset <- .rater_handle_data(df_raw, data_structure, alpha_ordinal = identical(method, "ordinal"))
  prep <- .kripp_alpha_prepare(dataset, method)
  if (!is.null(prep$error)) return(NULL)
  ratings <- prep$ratings
  n <- nrow(ratings)
  if (n < 2L) return(NULL)
  t_ratings <- t(ratings)
  alphas <- rep(NA_real_, n_boot)

  run_loop <- function() {
    for (i in seq_len(n_boot)) {
      if ((i %% 50L) == 0L) jaspNg::jasp_check_cancelled()
      idx <- sample.int(n, size = n, replace = TRUE)
      bd <- t_ratings[, idx, drop = FALSE]
      if (length(unique(bd[!is.na(bd)])) < 2L) next
      a <- try(.kripp_alpha_estimate(bd, method), silent = TRUE)
      if (!inherits(a, "try-error") && is.finite(a)) alphas[i] <- a
    }
    alphas
  }
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_loop()) else run_loop()
}

.step_ra_kripp_boot <- jaspNg::jasp_step(cache = "always") %jasp% function(
    view, vars, data_structure, method, n_boot, seed) {
  .kripp_boot_impl(view, vars, data_structure, method, n_boot, seed = seed)
}

.step_ra_kendall_est <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, vars, var_types, data_structure, correct_for_ties) {
  if (any(var_types == "nominal")) {
    return(list(ok = FALSE, error = "Kendall's W requires ordinal or scale variables. Remove nominal variables."))
  }
  df_raw <- view$to_data_frame()[, vars, drop = FALSE]
  dataset <- .rater_handle_data(df_raw, data_structure, alpha_ordinal = FALSE)
  if (ncol(dataset) < 2L) {
    return(list(ok = FALSE, error = "Kendall's W requires at least 2 raters/measurements."))
  }
  if (isTRUE(attr(dataset, "levelOrderAmbiguous"))) {
    return(list(ok = FALSE, error = .rater_ambiguous_order_msg("Kendall's W")))
  }
  ratings <- .kendall_w_ratings(dataset)
  if (nrow(ratings) < 2L) {
    return(list(ok = FALSE, error = "Kendall's W requires at least 2 complete subjects/items (rows without missing ratings)."))
  }
  if (any(is.infinite(ratings))) {
    return(list(ok = FALSE, error = "Kendall's W cannot be computed: the data contain infinite values."))
  }
  if (all(apply(ratings, 2L, stats::var) == 0)) {
    return(list(ok = FALSE, error = "Kendall's W is not estimable: the rankings do not vary."))
  }
  res <- irr::kendall(ratings, correct = isTRUE(correct_for_ties))
  if (!is.finite(res$value)) {
    return(list(ok = FALSE, error = "Kendall's W is not estimable: the rankings do not vary."))
  }

  W <- as.numeric(res$value)
  m <- as.numeric(res$raters)
  n <- as.numeric(res$subjects)
  Fstat <- (m - 1) * W / (1 - W)
  df1 <- n - 1 - 2 / m
  df2 <- df1 * (m - 1)
  f_valid <- is.finite(df1) && df1 > 0 && W < 1

  list(
    ok          = TRUE,
    W           = W,
    chisq       = as.numeric(res$statistic),
    df          = as.integer(res$subjects - 1L),
    p           = as.numeric(res$p.value),
    F           = if (f_valid) Fstat else NA_real_,
    df1         = if (f_valid) df1 else NA_real_,
    df2         = if (f_valid) df2 else NA_real_,
    pF          = if (f_valid) stats::pf(Fstat, df1, df2, lower.tail = FALSE) else NA_real_,
    f_valid     = f_valid,
    n_subjects  = as.integer(res$subjects),
    n_raters    = as.integer(res$raters),
    any_missing = anyNA(dataset),
    ties_warn   = !isTRUE(correct_for_ties) && !is.null(res$error)
  )
}

.kendall_boot_impl <- function(view, vars, var_types, data_structure, n_boot, seed = NULL) {
  if (any(var_types == "nominal")) return(NULL)
  df_raw <- view$to_data_frame()[, vars, drop = FALSE]
  dataset <- .rater_handle_data(df_raw, data_structure, alpha_ordinal = FALSE)
  if (isTRUE(attr(dataset, "levelOrderAmbiguous"))) return(NULL)
  ratings <- .kendall_w_ratings(dataset)
  if (ncol(ratings) < 2L || nrow(ratings) < 2L || any(is.infinite(ratings)) ||
      all(apply(ratings, 2L, stats::var) == 0)) return(NULL)

  n <- nrow(ratings)
  ws <- rep(NA_real_, n_boot)
  run_loop <- function() {
    for (i in seq_len(n_boot)) {
      if ((i %% 50L) == 0L) jaspNg::jasp_check_cancelled()
      bd <- ratings[sample.int(n, size = n, replace = TRUE), , drop = FALSE]
      w <- try(irr::kendall(bd, correct = TRUE)$value, silent = TRUE)
      if (!inherits(w, "try-error") && is.finite(w)) ws[i] <- as.numeric(w)
    }
    ws
  }
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_loop()) else run_loop()
}

.step_ra_kendall_boot <- jaspNg::jasp_step(cache = "always") %jasp% function(
    view, vars, var_types, data_structure, n_boot, seed) {
  .kendall_boot_impl(view, vars, var_types, data_structure, n_boot, seed = seed)
}

#' @export
raterAgreement <- jaspNg::jasp_analysis(
  "raterAgreement",
  options    = RaterAgreementOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables
  ready <- length(vars) > 1L
  any_coef <- isTRUE(opts$cohens_kappa) || isTRUE(opts$fleiss_kappa) ||
              isTRUE(opts$krippendorffs_alpha) || isTRUE(opts$kendall_w)

  if (!any_coef) {
    report$table(
      id    = "placeholder",
      title = "Agreement Coefficient",
      columns = list(
        jaspNg::jasp_col("coefficient", "Coefficient", "string"),
        jaspNg::jasp_col("estimate",    "Estimate",    "number"),
        jaspNg::jasp_col("SE",          "SE",          "number"),
        jaspNg::jasp_col("CIL",         "Lower",       "number"),
        jaspNg::jasp_col("CIU",         "Upper",       "number")
      ),
      rows      = list(),
      footnotes = if (ready) .make_fn("Check one of the coefficients to start the analysis.", prefix = "ra_ph") else NULL
    )
    return(report)
  }

  ci_on <- isTRUE(opts$ci)
  ci_level <- .norm_ci(opts$ci_level, 0.95)
  ci_pct <- .fmt_ci_pct(ci_level)
  ci_over <- sprintf("%s%% CI", ci_pct)
  data_structure <- .ra_resolve_structure(opts)
  n_boot <- as.integer(opts$bootstrap_samples)
  set_seed <- isTRUE(opts$set_seed)
  seed <- as.integer(opts$seed)

  view <- if (ready) data$select(vars) else NULL
  df_peek <- if (ready) view$to_data_frame()[, vars, drop = FALSE] else NULL
  var_types <- if (ready) .infer_var_types(vars, df_peek, opts$variables_types) else character(0)
  disp_names <- if (ready) .disp_names(data, vars) else character(0)

  # 1. Cohen's kappa
  if (isTRUE(opts$cohens_kappa)) {
    weighted <- identical(opts$cohens_kappa_type, "weighted")
    cols <- list(
      jaspNg::jasp_col("ratings", "Ratings", "string"),
      jaspNg::jasp_col("cKappa",  "kappa",   "number")
    )
    if (!ready) {
      report$table(id = "cohens_kappa", title = "Cohen's kappa", columns = cols, rows = list())
    } else {
      ck <- .step_ra_cohens_kappa(view, vars, var_types, data_structure, weighted, opts$weight_type, ci_level, disp_names)
      if (!isTRUE(ck$ok)) {
        report$table(id = "cohens_kappa", title = "Cohen's kappa", columns = cols, rows = list(),
                     footnotes = .make_fn(ck$error, prefix = "ck_err"))
      } else {
        if (isTRUE(ck$any_missing)) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("n", "n", "int")
        }
        if (ci_on) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("SE",  "SE",    "number")
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("CIL", "Lower", "number", overtitle = ci_over)
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("CIU", "Upper", "number", overtitle = ci_over)
        }
        all_labels <- c("Average kappa", ck$pair_strings)
        all_est    <- c(ck$average, ck$kappas)
        all_n      <- c(NA_integer_, ck$pair_n)
        all_se     <- c(NA_real_, ck$se)
        all_lo     <- c(NA_real_, ck$lower)
        all_hi     <- c(NA_real_, ck$upper)

        rows <- lapply(seq_along(all_labels), function(i) {
          r <- list(ratings = all_labels[i], cKappa = .num_or_null(all_est[i]))
          if (isTRUE(ck$any_missing)) r$n <- .int_or_null(all_n[i])
          if (ci_on) {
            r$SE  <- .num_or_null(all_se[i])
            r$CIL <- .num_or_null(all_lo[i])
            r$CIU <- .num_or_null(all_hi[i])
          }
          r
        })
        fns <- character(0)
        if (any(!ck$valid)) {
          fns <- c(fns, paste0(
            "Some rater pairs could not be computed: ",
            paste0(ck$pair_strings[!ck$valid], " (", ck$failed_for[!ck$valid], ")", collapse = "; "),
            ". They are excluded from the average kappa."
          ))
        }
        fn_main <- sprintf("%d subjects/items and %d raters/measurements.", ck$n_subjects, ck$n_raters)
        if (isTRUE(ck$any_missing)) fn_main <- paste(fn_main, "Based on pairwise complete cases.")
        if (ci_on) fn_main <- paste(fn_main, "Confidence intervals are asymptotic.")
        if (weighted && ck$n_levels < 3L) {
          fn_main <- paste(fn_main, "If there are only 2 levels, weighted kappa is equal to unweighted kappa.")
        }
        fns <- c(fns, fn_main)
        report$table(id = "cohens_kappa", title = "Cohen's kappa", columns = cols, rows = rows,
                     footnotes = .make_fn(fns, prefix = "ck_fn"))
      }
    }
  }

  # 2. Fleiss' kappa
  if (isTRUE(opts$fleiss_kappa)) {
    cols <- list(
      jaspNg::jasp_col("ratings", "Ratings",       "string"),
      jaspNg::jasp_col("fKappa",  "Fleiss' kappa", "number")
    )
    if (!ready) {
      report$table(id = "fleiss_kappa", title = "Fleiss' kappa", columns = cols, rows = list())
    } else {
      fk <- .step_ra_fleiss_kappa(view, vars, var_types, data_structure)
      if (!isTRUE(fk$ok)) {
        report$table(id = "fleiss_kappa", title = "Fleiss' kappa", columns = cols, rows = list(),
                     footnotes = .make_fn(fk$error, prefix = "fk_err"))
      } else {
        if (ci_on) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("SE",  "SE",    "number")
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("CIL", "Lower", "number", overtitle = ci_over)
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("CIU", "Upper", "number", overtitle = ci_over)
        }
        margin <- stats::qnorm((1.0 + ci_level) / 2.0) * fk$se
        lo <- fk$kappas - margin
        hi <- fk$kappas + margin
        rows <- lapply(seq_along(fk$labels), function(i) {
          r <- list(ratings = fk$labels[i], fKappa = .num_or_null(fk$kappas[i]))
          if (ci_on) {
            r$SE  <- .num_or_null(fk$se[i])
            r$CIL <- .num_or_null(lo[i])
            r$CIU <- .num_or_null(hi[i])
          }
          r
        })
        fn_main <- sprintf("%d subjects/items and %d raters/measurements.", fk$n_subjects, fk$n_raters)
        if (isTRUE(fk$any_missing)) fn_main <- paste(fn_main, "Based on listwise complete cases.")
        if (ci_on) fn_main <- paste(fn_main, "Confidence intervals are asymptotic.")
        report$table(id = "fleiss_kappa", title = "Fleiss' kappa", columns = cols, rows = rows,
                     footnotes = .make_fn(fn_main, prefix = "fk_fn"))
      }
    }
  }

  # 3. Krippendorff's alpha
  if (isTRUE(opts$krippendorffs_alpha)) {
    method <- opts$krippendorffs_alpha_method
    cols <- list(
      jaspNg::jasp_col("method", "Method",               "string"),
      jaspNg::jasp_col("kAlpha", "Krippendorff's alpha", "number")
    )
    if (!ready) {
      report$table(id = "krippendorffs_alpha", title = "Krippendorff's alpha", columns = cols, rows = list())
    } else {
      ka <- .step_ra_kripp_est(view, vars, data_structure, method)
      if (!isTRUE(ka$ok)) {
        report$table(id = "krippendorffs_alpha", title = "Krippendorff's alpha", columns = cols, rows = list(),
                     footnotes = .make_fn(ka$error, prefix = "ka_err"))
      } else {
        m_lbl <- paste0(toupper(substr(method, 1L, 1L)), substring(method, 2L))
        row <- list(method = m_lbl, kAlpha = .num_or_null(ka$alpha))
        fn_main <- sprintf("%d subjects/items and %d raters/measurements.", ka$n_subjects, ka$n_raters)
        if (ka$n_subjects < ka$n_orig_rows) {
          fn_main <- paste(fn_main, "Subjects/items with fewer than two ratings were excluded.")
        }
        if (isTRUE(ka$any_missing)) fn_main <- paste(fn_main, "Based on pairwise complete cases.")
        if (ci_on && ka$n_subjects < 2L) {
          fn_main <- paste(fn_main, "Bootstrap confidence intervals require at least two subjects/items with two or more ratings each.")
        } else if (ci_on) {
          alphas <- if (set_seed) {
            .step_ra_kripp_boot(view, vars, data_structure, method, n_boot, seed)
          } else {
            .kripp_boot_impl(view, vars, data_structure, method, n_boot, seed = NULL)
          }
          if (!is.null(alphas)) {
            probs <- (1.0 + c(-ci_level, ci_level)) / 2.0
            cis <- stats::quantile(alphas, probs = probs, na.rm = TRUE)
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("SE",  "SE",    "number")
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("CIL", "Lower", "number", overtitle = ci_over)
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("CIU", "Upper", "number", overtitle = ci_over)
            row$SE  <- .num_or_null(stats::sd(alphas, na.rm = TRUE))
            row$CIL <- .num_or_null(cis[1L])
            row$CIU <- .num_or_null(cis[2L])
            n_failed <- sum(is.na(alphas))
            if (n_failed > 0L) {
              fn_main <- paste(fn_main, sprintf("%d of %d bootstrap samples could not be computed and were excluded from the CI.", n_failed, length(alphas)))
            }
          }
        }
        report$table(id = "krippendorffs_alpha", title = "Krippendorff's alpha", columns = cols, rows = list(row),
                     footnotes = .make_fn(fn_main, prefix = "ka_fn"))
      }
    }
  }

  # 4. Kendall's W
  if (isTRUE(opts$kendall_w)) {
    cols <- list(
      jaspNg::jasp_col("W",     "W",            "number"),
      jaspNg::jasp_col("chisq", "\u03c7\u00b2", "number", overtitle = "Chi-square test"),
      jaspNg::jasp_col("df",    "df",           "int",    overtitle = "Chi-square test"),
      jaspNg::jasp_col("p",     "p",            "pvalue", overtitle = "Chi-square test"),
      jaspNg::jasp_col("F",     "F",            "number", overtitle = "F test"),
      jaspNg::jasp_col("df1",   "df1",          "number", overtitle = "F test"),
      jaspNg::jasp_col("df2",   "df2",          "number", overtitle = "F test"),
      jaspNg::jasp_col("pF",    "p",            "pvalue", overtitle = "F test")
    )
    if (!ready) {
      report$table(id = "kendall_w", title = "Kendall's W", columns = cols, rows = list())
    } else {
      kw <- .step_ra_kendall_est(view, vars, var_types, data_structure, isTRUE(opts$correct_for_ties))
      if (!isTRUE(kw$ok)) {
        report$table(id = "kendall_w", title = "Kendall's W", columns = cols, rows = list(),
                     footnotes = .make_fn(kw$error, prefix = "kw_err"))
      } else {
        row <- list(
          W     = .num_or_null(kw$W),
          chisq = .num_or_null(kw$chisq),
          df    = .int_or_null(kw$df),
          p     = .num_or_null(kw$p),
          F     = .num_or_null(kw$F),
          df1   = .num_or_null(kw$df1),
          df2   = .num_or_null(kw$df2),
          pF    = .num_or_null(kw$pF)
        )
        fn_main <- sprintf("%d subjects/items and %d raters/measurements.", kw$n_subjects, kw$n_raters)
        if (isTRUE(kw$any_missing)) fn_main <- paste(fn_main, "Based on listwise complete cases.")
        if (ci_on && !isTRUE(opts$correct_for_ties)) {
          fn_main <- paste(fn_main, "Bootstrap CIs are only available with the tie correction enabled: resampling with replacement introduces ties, which distort the uncorrected coefficient.")
        } else if (ci_on) {
          ws <- if (set_seed) {
            .step_ra_kendall_boot(view, vars, var_types, data_structure, n_boot, seed)
          } else {
            .kendall_boot_impl(view, vars, var_types, data_structure, n_boot, seed = NULL)
          }
          if (!is.null(ws)) {
            probs <- (1.0 + c(-ci_level, ci_level)) / 2.0
            cis <- stats::quantile(ws, probs = probs, na.rm = TRUE)
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("SE",  "SE",    "number")
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("CIL", "Lower", "number", overtitle = ci_over)
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("CIU", "Upper", "number", overtitle = ci_over)
            row$SE  <- .num_or_null(stats::sd(ws, na.rm = TRUE))
            row$CIL <- .num_or_null(cis[1L])
            row$CIU <- .num_or_null(cis[2L])
            fn_main <- paste(fn_main, "Confidence intervals are based on bootstrap.")
            n_failed <- sum(is.na(ws))
            if (n_failed > 0L) {
              fn_main <- paste(fn_main, sprintf("%d of %d bootstrap samples could not be computed and were excluded from the CI.", n_failed, length(ws)))
            }
          }
        }
        fns <- c(fn_main, "Chi-square test is valid for large samples only.")
        if (!isTRUE(kw$f_valid) && kw$W == 1) {
          fns <- c(fns, "The F test is undefined for perfect concordance (W = 1).")
        } else if (!isTRUE(kw$f_valid)) {
          fns <- c(fns, "The F test is not available for this design: it requires n - 1 - 2/m > 0 (n = subjects/items, m = raters).")
        }
        if (isTRUE(kw$ties_warn)) {
          fns <- c(fns, "Ties are present in the ratings, so the uncorrected coefficient may be inaccurate. Consider enabling the tie correction.")
        }
        report$table(id = "kendall_w", title = "Kendall's W", columns = cols, rows = list(row),
                     footnotes = .make_fn(fns, prefix = "kw_fn"))
      }
    }
  }

  report
}
