# Bayesian Rater Agreement analysis for `jaspReliabilityNg`.

RaterAgreementBayesianOptions <- jaspNg::jasp_options(
  variables                     = jaspNg::opt_vars(default = character(0)),
  variables_types               = jaspNg::opt_any(default = NULL, alias = "variables.types"),
  data_structure                = jaspNg::opt_enum(c("ratersInColumns", "ratersInRows"), default = "ratersInColumns"),
  cohens_kappa                  = jaspNg::opt_bool(default = FALSE),
  cohens_kappa_type             = jaspNg::opt_enum(c("unweighted", "weighted"), default = "unweighted"),
  weight_type                   = jaspNg::opt_enum(c("quadratic", "linear"), default = "quadratic"),
  fleiss_kappa                  = jaspNg::opt_bool(default = FALSE),
  ci                            = jaspNg::opt_bool(default = TRUE),
  ci_level                      = jaspNg::opt_number(default = 0.95),
  observed_and_chance_agreement = jaspNg::opt_bool(default = FALSE),
  posterior_plot                = jaspNg::opt_bool(default = FALSE),
  dirichlet_prior_concentration = jaspNg::opt_number(default = 0.001, min = 0.0, max = 100.0),
  samples                       = jaspNg::opt_int(default = 5000L, min = 100L),
  set_seed                      = jaspNg::opt_bool(default = FALSE),
  seed                          = jaspNg::opt_int(default = 1L)
)

.rab_rdirichlet <- function(n, alpha) {
  l <- length(alpha)
  draws <- matrix(stats::rgamma(l * n, alpha), ncol = l, byrow = TRUE)
  draws / as.vector(draws %*% rep(1, l))
}

.rab_order_source <- function(dataset, raters, raters_in_rows) {
  if (!isTRUE(raters_in_rows)) return(dataset[, raters, drop = FALSE])
  ratings <- dataset[raters, , drop = FALSE]
  ratings[, colSums(!is.na(ratings)) >= 2L, drop = FALSE]
}

.rab_order_groups <- function(n, neighbors) {
  groups <- list()
  pending <- seq_len(n)
  while (length(pending) > 0L) {
    connected <- pending[1L]
    i <- 1L
    while (i <= length(connected)) {
      connected <- union(connected, intersect(neighbors(connected[i]), pending))
      i <- i + 1L
    }
    groups[[length(groups) + 1L]] <- connected
    pending <- setdiff(pending, connected)
  }
  groups
}

.rab_pair_orders <- function(source_df, ratings, possible_pairs, raters_in_rows) {
  orders <- vector("list", ncol(possible_pairs))
  estimable <- which(apply(possible_pairs, 2L, function(pair) {
    joint <- ratings[stats::complete.cases(ratings[, pair, drop = FALSE]), pair, drop = FALSE]
    nrow(joint) >= 3L && length(unique(as.vector(joint))) >= 2L
  }))
  if (length(estimable) == 0L) return(orders)

  pairs <- possible_pairs[, estimable, drop = FALSE]
  cat_order <- function(group) {
    raters <- unique(as.vector(pairs[, group, drop = FALSE]))
    src <- .rab_order_source(source_df, raters, raters_in_rows)
    .rater_union_levels(src)
  }

  eligible <- unique(as.vector(pairs))
  if (length(eligible) < ncol(ratings) || isTRUE(raters_in_rows)) {
    shared <- cat_order(seq_len(ncol(pairs)))
    if (isTRUE(shared$ordered)) {
      orders[estimable] <- rep(list(shared), length(estimable))
      return(orders)
    }
  }

  indiv_orders <- lapply(seq_len(ncol(pairs)), cat_order)
  panels <- .rab_order_groups(ncol(pairs), function(j) {
    which(pairs[1L, ] %in% pairs[, j] | pairs[2L, ] %in% pairs[, j])
  })
  panel_orders <- lapply(panels, cat_order)
  labels <- lapply(panel_orders, `[[`, "levels")

  groups <- .rab_order_groups(length(panels), function(i) {
    which(vapply(labels, function(known) sum(known %in% labels[[i]]) >= 2L, logical(1L)))
  })
  for (group in groups) {
    indices <- unlist(panels[group], use.names = FALSE)
    shared <- if (length(group) == 1L) panel_orders[[group]] else cat_order(indices)
    if (isTRUE(shared$ordered)) {
      orders[estimable[indices]] <- rep(list(shared), length(indices))
      next
    }
    for (panel in group) {
      p_idx <- panels[[panel]]
      ord <- panel_orders[[panel]]
      orders[estimable[p_idx]] <- if (isTRUE(ord$ordered)) rep(list(ord), length(p_idx)) else indiv_orders[p_idx]
    }
  }
  orders
}

.rab_pair_samples_impl <- function(ratings, n_levels, weight_exp, chance, prior, samples, seed = NULL) {
  n <- nrow(ratings)
  if (n < 3L) return(list(n = n, failed_for = "fewer than 3 jointly rated subjects/items"))
  categories <- sort(unique(as.vector(ratings)))
  k <- length(categories)
  if (k < 2L) return(list(n = n, failed_for = "the ratings do not vary"))

  counts <- table(factor(ratings[, 1L], levels = categories), factor(ratings[, 2L], levels = categories))
  weights <- if (is.null(weight_exp)) {
    diag(k)
  } else {
    1 - abs(outer(categories, categories, "-"))^weight_exp / (n_levels - 1)^weight_exp
  }

  run_draws <- function() {
    draws <- .rab_rdirichlet(samples, as.vector(counts) + prior)
    cell_row <- rep(seq_len(k), times = k)
    cell_col <- rep(seq_len(k), each = k)
    row_m <- draws %*% outer(cell_row, seq_len(k), "==")
    col_m <- draws %*% outer(cell_col, seq_len(k), "==")
    observed <- as.vector(draws %*% as.vector(weights))
    if (identical(chance, "cohen")) {
      expected <- rowSums((row_m %*% weights) * col_m)
    } else {
      pooled <- 0.5 * (row_m + col_m)
      expected <- rowSums((pooled %*% weights) * pooled)
    }
    kappa <- (observed - expected) / (1 - expected)
    fin <- is.finite(kappa)
    if (!any(fin)) return(list(n = n, failed_for = "the coefficient is not estimable"))
    list(
      n         = as.integer(n),
      kappa     = kappa[fin],
      observed  = observed[fin],
      expected  = expected[fin],
      n_dropped = as.integer(sum(!fin))
    )
  }
  if (!is.null(seed)) jaspNg::jasp_with_seed(as.integer(seed), run_draws()) else run_draws()
}

.step_rab_pair_samples <- jaspNg::jasp_step(cache = "always") %jasp% function(
    ratings, n_levels, weight_exp, chance, prior, samples, seed) {
  .rab_pair_samples_impl(ratings, n_levels, weight_exp, chance, prior, samples, seed = seed)
}

.rab_fit_coef <- function(dataset, source_df, col_labels, var_types, opts, coefficient) {
  weighted <- identical(coefficient, "cohensKappa") && identical(opts$cohens_kappa_type, "weighted")
  cname <- if (identical(coefficient, "fleissKappa")) {
    "Fleiss' kappa"
  } else if (weighted) {
    "Weighted Cohen's kappa"
  } else {
    "Cohen's kappa"
  }

  if (ncol(dataset) < 2L) {
    return(list(ok = FALSE, name = cname, weighted = weighted,
                error = sprintf("%s requires at least 2 raters/measurements.", cname)))
  }
  if (weighted && any(var_types == "nominal")) {
    return(list(ok = FALSE, name = cname, weighted = weighted,
                error = "Weighted Cohen's kappa requires ordinal variables. Remove nominal variables or change their type."))
  }

  u_lvls <- .rater_union_levels(dataset)
  codes <- .rater_union_codes(dataset, u_lvls$levels)
  possible_pairs <- utils::combn(ncol(dataset), 2L)
  raters_in_rows <- identical(opts$data_structure, "ratersInRows")
  pair_orders <- if (weighted && !isTRUE(u_lvls$ordered)) {
    .rab_pair_orders(source_df, codes, possible_pairs, raters_in_rows)
  } else {
    NULL
  }

  weight_exp <- if (weighted) (if (identical(opts$weight_type, "quadratic")) 2 else 1) else NULL
  chance <- if (identical(coefficient, "fleissKappa")) "pooled" else "cohen"
  prior <- as.numeric(opts$dirichlet_prior_concentration)
  n_samp <- as.integer(opts$samples)
  set_seed <- isTRUE(opts$set_seed)
  seed <- as.integer(opts$seed)

  # Loop OUTSIDE the per-pair cached step
  pairs <- lapply(seq_len(ncol(possible_pairs)), function(j) {
    pr <- possible_pairs[, j]
    lbl <- paste(col_labels[pr], collapse = " - ")
    complete <- stats::complete.cases(codes[, pr, drop = FALSE])
    ratings <- codes[complete, pr, drop = FALSE]
    p_lvls <- u_lvls
    if (!is.null(pair_orders[[j]])) {
      p_lvls <- pair_orders[[j]]
      if (!isTRUE(p_lvls$ordered)) {
        return(list(label = lbl, n = nrow(ratings),
                    failed_for = "the pair's ordinal category orders are contradictory or ambiguous"))
      }
      ratings <- .rater_union_codes(dataset[complete, pr, drop = FALSE], p_lvls$levels)
    }
    pf <- if (set_seed) {
      .step_rab_pair_samples(ratings, length(p_lvls$levels), weight_exp, chance, prior, n_samp, seed)
    } else {
      .rab_pair_samples_impl(ratings, length(p_lvls$levels), weight_exp, chance, prior, n_samp, seed = NULL)
    }
    pf$label <- lbl
    pf
  })

  list(
    ok          = TRUE,
    name        = cname,
    weighted    = weighted,
    pairs       = pairs,
    n_subjects  = as.integer(sum(rowSums(!is.na(dataset)) >= 2L)),
    n_raters    = as.integer(ncol(dataset)),
    any_missing = anyNA(dataset),
    n_levels    = as.integer(length(unique(stats::na.omit(as.vector(codes)))))
  )
}

#' @export
raterAgreementBayesian <- jaspNg::jasp_analysis(
  "raterAgreementBayesian",
  options    = RaterAgreementBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables
  ready <- length(vars) > 1L

  if (!isTRUE(opts$cohens_kappa) && !isTRUE(opts$fleiss_kappa)) {
    report$table(
      id    = "placeholder",
      title = "Agreement Coefficient",
      columns = list(
        jaspNg::jasp_col("ratings", "Ratings",        "string"),
        jaspNg::jasp_col("mean",    "Posterior mean", "number"),
        jaspNg::jasp_col("lower",   "Lower",          "number"),
        jaspNg::jasp_col("upper",   "Upper",          "number")
      ),
      rows      = list(),
      footnotes = if (ready) .make_fn("Check one of the coefficients to start the analysis.", prefix = "rab_ph") else NULL
    )
    return(report)
  }

  ci_on <- isTRUE(opts$ci)
  ci_level <- .norm_ci(opts$ci_level, 0.95)
  ci_pct <- .fmt_ci_pct(ci_level)
  ci_over <- sprintf("%s%% Credible Interval", ci_pct)
  show_obs <- isTRUE(opts$observed_and_chance_agreement)
  show_plt <- isTRUE(opts$posterior_plot)

  source_df <- NULL
  dataset <- NULL
  var_types <- character(0)
  col_labels <- character(0)
  if (ready) {
    view <- data$select(vars)
    source_df <- view$to_data_frame()[, vars, drop = FALSE]
    var_types <- .infer_var_types(vars, source_df, opts$variables_types)
    dataset <- .rater_handle_data(source_df, opts$data_structure, alpha_ordinal = FALSE)
    col_labels <- if (identical(opts$data_structure, "ratersInColumns")) {
      .disp_names(data, vars)
    } else {
      colnames(dataset)
    }
  }

  for (coef in c("cohensKappa", "fleissKappa")) {
    if (identical(coef, "cohensKappa") && !isTRUE(opts$cohens_kappa)) next
    if (identical(coef, "fleissKappa") && !isTRUE(opts$fleiss_kappa)) next

    tid <- if (identical(coef, "cohensKappa")) "cohens_kappa" else "fleiss_kappa"
    weighted <- identical(coef, "cohensKappa") && identical(opts$cohens_kappa_type, "weighted")
    cname <- if (identical(coef, "fleissKappa")) {
      "Fleiss' kappa"
    } else if (weighted) {
      "Weighted Cohen's kappa"
    } else {
      "Cohen's kappa"
    }

    if (!ready) {
      report$table(
        id    = tid,
        title = cname,
        columns = list(jaspNg::jasp_col("ratings", "Ratings", "string")),
        rows  = list()
      )
      next
    }

    fit <- .rab_fit_coef(dataset, source_df, col_labels, var_types, opts, coef)
    if (!isTRUE(fit$ok)) {
      report$table(
        id        = tid,
        title     = cname,
        columns   = list(jaspNg::jasp_col("ratings", "Ratings", "string")),
        rows      = list(),
        footnotes = .make_fn(fit$error, prefix = tid)
      )
      next
    }

    valid <- vapply(fit$pairs, function(p) is.null(p$failed_for), logical(1L))
    if (!any(valid)) {
      errs <- unique(vapply(fit$pairs, `[[`, character(1L), "failed_for"))
      report$table(
        id        = tid,
        title     = cname,
        columns   = list(jaspNg::jasp_col("ratings", "Ratings", "string")),
        rows      = list(),
        footnotes = .make_fn(sprintf("%s could not be computed for any rater pair: %s.", cname, paste(errs, collapse = "; ")), prefix = tid)
      )
      next
    }

    cols <- list(jaspNg::jasp_col("ratings", "Ratings", "string"))
    if (isTRUE(fit$any_missing)) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("n", "n", "int")
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("mean", "Posterior mean", "number")
    if (ci_on) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lower", "Lower", "number", overtitle = ci_over)
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upper", "Upper", "number", overtitle = ci_over)
    }
    if (show_obs) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("observed", "Observed agreement", "number")
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("expected", "Chance agreement",   "number")
    }

    rows <- lapply(fit$pairs, function(p) {
      r <- list(ratings = p$label)
      if (isTRUE(fit$any_missing)) r$n <- .int_or_null(p$n)
      if (!is.null(p$failed_for)) {
        r$mean <- NULL
        if (ci_on) { r$lower <- NULL; r$upper <- NULL }
        if (show_obs) { r$observed <- NULL; r$expected <- NULL }
        return(r)
      }
      hpd <- .hpd_coda(p$kappa, prob = ci_level)
      r$mean <- .num_or_null(mean(p$kappa))
      if (ci_on) {
        r$lower <- .num_or_null(hpd[1L])
        r$upper <- .num_or_null(hpd[2L])
      }
      if (show_obs) {
        r$observed <- .num_or_null(mean(p$observed))
        r$expected <- .num_or_null(mean(p$expected))
      }
      r
    })

    fns <- character(0)
    if (any(!valid)) {
      lbls_fail <- vapply(fit$pairs[!valid], `[[`, character(1L), "label")
      msgs_fail <- vapply(fit$pairs[!valid], `[[`, character(1L), "failed_for")
      fns <- c(fns, paste0("Some rater pairs could not be computed: ",
                           paste0(lbls_fail, " (", msgs_fail, ")", collapse = "; "), "."))
    }
    fn_main <- sprintf("%d subjects/items and %d raters/measurements.", fit$n_subjects, fit$n_raters)
    if (isTRUE(fit$any_missing)) fn_main <- paste(fn_main, "Based on pairwise complete cases.")
    fn_main <- paste(fn_main, sprintf(
      "Dirichlet prior with concentration %s on each cell of a pair's agreement table; %d posterior samples.",
      format(opts$dirichlet_prior_concentration, drop0trailing = TRUE), as.integer(opts$samples)
    ))
    if (ci_on) fn_main <- paste(fn_main, "Credible intervals are highest posterior density intervals.")
    if (identical(coef, "fleissKappa")) {
      fn_main <- paste(fn_main, "Chance agreement uses the category proportions pooled over both raters; for two raters this equals Fleiss' kappa and Scott's pi.")
    }
    if (weighted && fit$n_levels < 3L) {
      fn_main <- paste(fn_main, "If there are only 2 levels, weighted kappa is equal to unweighted kappa.")
    }
    fns <- c(fns, fn_main)
    n_drop <- sum(vapply(fit$pairs[valid], function(p) p$n_dropped %||% 0L, integer(1L)))
    if (n_drop > 0L) {
      fns <- c(fns, sprintf("%d posterior samples with undefined kappa (all probability on a single category) were excluded.", n_drop))
    }

    report$table(
      id        = tid,
      title     = cname,
      columns   = cols,
      rows      = rows,
      footnotes = .make_fn(fns, prefix = tid)
    )

    if (show_plt) {
      .add_section(report, paste0(tid, "_posterior_plots"), sprintf("Posterior Distribution: %s", cname), function(psec) {
        for (j in seq_along(fit$pairs)) {
          p <- fit$pairs[[j]]
          if (!is.null(p$failed_for)) next
          pid <- jaspNg::jasp_slug_id(paste0(tid, "_pair_", j))
          spec <- .plot_rater_bayesian_posterior(p$kappa, ci = ci_on, ci_level = ci_level, name = cname)
          if (is.null(spec)) {
            psec$text(paste0(pid, "_err"), content = "The posterior samples do not vary, so their density cannot be plotted.", title = p$label)
          } else {
            psec$plot(pid, p$label, spec)
          }
        }
      })
    }
  }

  report
}
