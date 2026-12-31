# Standard Error of Measurement (SEM) analysis for `jaspReliabilityNg`.

StandardErrorOfMeasurementOptions <- jaspNg::jasp_options(
  variables                      = jaspNg::opt_vars(default = character(0), min_levels = 2L, max_levels = 50L),
  thorndike                      = jaspNg::opt_bool(default = FALSE),
  feldt                          = jaspNg::opt_bool(default = FALSE),
  feldt_number_of_splits         = jaspNg::opt_any(default = "2"),
  mollenkopf_feldt               = jaspNg::opt_bool(default = FALSE),
  mollenkopf_feldt_number_of_splits = jaspNg::opt_any(default = "2"),
  mollenkopf_feldt_poly_degree   = jaspNg::opt_int(default = 2L, min = 2L, max = 8L),
  anova                          = jaspNg::opt_bool(default = FALSE),
  irt                            = jaspNg::opt_bool(default = FALSE),
  lord                           = jaspNg::opt_bool(default = FALSE),
  keats                          = jaspNg::opt_bool(default = FALSE),
  lord2                          = jaspNg::opt_bool(default = FALSE),
  lord2_number_of_splits         = jaspNg::opt_any(default = "2"),
  sum_score_ci_table             = jaspNg::opt_bool(default = FALSE),
  ci_level_table                 = jaspNg::opt_ci(default = 0.95),
  user_reliability               = jaspNg::opt_bool(default = FALSE),
  reliability_value              = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0),
  minimum_group_size             = jaspNg::opt_int(default = 20L, min = 1L),
  hide_table                     = jaspNg::opt_bool(default = FALSE),
  histogram_counts               = jaspNg::opt_bool(default = FALSE),
  point_plots                    = jaspNg::opt_bool(default = FALSE),
  combined_point_plot            = jaspNg::opt_bool(default = FALSE),
  sum_score_ci_plots             = jaspNg::opt_bool(default = FALSE),
  ci_level_plots                 = jaspNg::opt_ci(default = 0.95),
  sum_score_ci_plots_cutoff      = jaspNg::opt_bool(default = FALSE),
  sum_score_ci_plots_cutoff_value = jaspNg::opt_number(default = 0.0)
)

.sem_parse_splits <- function(val) {
  v <- jaspNg::jasp_cell_int(jaspNg::jasp_unwrap_scalar(val))
  if (is.null(v) || v < 2L) NA_integer_ else v
}

.sem_sum_scores_vec <- function(X) {
  scores <- rowSums(X)
  if (all(scores == trunc(scores))) return(scores)
  mag <- max(abs(scores), max(abs(X)))
  round(scores, digits = 14L - floor(log10(mag)))
}

.sem_prepare_parts <- function(X, K) {
  nit <- ncol(X)
  N <- nrow(X)
  part_sums <- matrix(NA_real_, N, K)
  if (K < nit) {
    ks <- split(seq_len(nit), rep_len(seq_len(K), nit))
    for (i in seq_len(K)) part_sums[, i] <- rowSums(X[, ks[[i]], drop = FALSE])
    cc <- vapply(ks, length, integer(1L))
    d <- nit / mean(cc)
  } else {
    for (i in seq_len(K)) part_sums[, i] <- X[, i]
    cc <- rep(1L, K)
    d <- nit
  }
  list(partSUMS = part_sums, d = d, cc = cc)
}

.sem_compute_with_case_min <- function(scores, counts, obs_scores, case_min, part_mat, fun, cc = NULL) {
  sem <- rep(NA_real_, length(scores))
  group_ends <- integer(0)
  group_count <- 0L
  for (i in seq_along(counts)) {
    group_count <- group_count + counts[i]
    if (group_count >= case_min) {
      group_ends <- c(group_ends, i)
      group_count <- 0L
    }
  }
  if (length(group_ends) == 0L) return(cbind(score = scores, sem = sem))
  group_ends[length(group_ends)] <- length(scores)
  group_starts <- c(1L, utils::head(group_ends, -1L) + 1L)
  for (i in seq_along(group_ends)) {
    grp <- seq.int(group_starts[i], group_ends[i])
    ind <- which(obs_scores %in% scores[grp])
    sem[grp] <- fun(part_mat, ind, cc)
  }
  cbind(score = scores, sem = sem)
}

.sem_binary_codes <- function(X) {
  lo <- min(X)
  hi <- max(X)
  list(X = (X - lo) / (hi - lo), shift = ncol(X) * lo, step = hi - lo)
}

.sem_number_correct <- function(scores, counts, bin) {
  x <- (scores - bin$shift) / bin$step
  obs <- counts > 0L
  x[obs] <- round(x[obs])
  x
}

.step_sem_prep <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, vars, disp_names) {
  df <- view$to_data_frame()[, vars, drop = FALSE]
  df <- df[stats::complete.cases(df), , drop = FALSE]
  if (nrow(df) < 2L) {
    jaspNg::jasp_validation_error("Not enough complete observations to run Standard Error of Measurement.")
  }

  coerced <- lapply(seq_along(vars), function(j) {
    jaspNg::jasp_coerce_numeric(
      df[[j]], label = disp_names[j], allow_ordinal_labels = TRUE,
      allow_na = FALSE, allow_inf = FALSE, error_mode = "list"
    )
  })
  failed <- !vapply(coerced, function(r) isTRUE(r$ok), logical(1L))
  if (any(failed)) {
    inf_bad <- vapply(seq_along(vars), function(j) any(is.infinite(jaspNg::jasp_to_numeric(df[[j]]))), logical(1L))
    if (any(inf_bad)) {
      jaspNg::jasp_validation_error(sprintf("Variable '%s' contains infinite values.", disp_names[which(inf_bad)[1L]]))
    }
    jaspNg::jasp_validation_error(sprintf(
      "The following variables have labels that are not numbers: %s. The items must be numerically coded (e.g., 0/1 or 1-5).",
      paste(disp_names[failed], collapse = ", ")
    ))
  }
  X_df <- as.data.frame(lapply(coerced, `[[`, "value"), stringsAsFactors = FALSE)
  names(X_df) <- paste0("v", seq_along(vars))
  X_mat <- as.matrix(X_df)

  for (j in seq_len(ncol(X_mat))) {
    s <- jaspStatsNg::js_safe_std(X_mat[, j])
    if (!is.finite(s) || s == 0) {
      jaspNg::jasp_validation_error(sprintf("Variable '%s' has zero variance.", disp_names[j]))
    }
  }

  item_vals <- lapply(seq_len(ncol(X_mat)), function(j) sort(unique(X_mat[, j])))
  if (all(lengths(item_vals) == 2L)) {
    pairs <- vapply(item_vals, function(v) paste(v, collapse = ", "), character(1L))
    if (length(unique(pairs)) > 1L) {
      groups <- vapply(unique(pairs), function(pr) {
        sprintf("%s (values %s)", paste(disp_names[pairs == pr], collapse = ", "), pr)
      }, character(1L))
      jaspNg::jasp_validation_error(sprintf(
        "The binary items are not coded with the same two numbers: %s. Please use the same two numbers for all binary items (e.g., 0 and 1).",
        paste(groups, collapse = "; ")
      ))
    }
  }

  obs_scores <- .sem_sum_scores_vec(X_mat)
  scores <- if (all(obs_scores == trunc(obs_scores))) seq.int(min(obs_scores), max(obs_scores)) else sort(unique(obs_scores))
  counts <- tabulate(match(obs_scores, scores), nbins = length(scores))
  all_vals <- sort(unique(as.vector(X_mat)))
  nc <- length(all_vals)
  coding_note <- if (nc == 2L && all(all_vals == c(0, 1))) {
    sprintf("The items are dichotomous with the values %s and %s.", all_vals[1L], all_vals[2L])
  } else if (nc == 2L) {
    sprintf("The items are dichotomous with the values %s and %s; where the method needs 0/1 items, %s is treated as 0 and %s as 1.",
            all_vals[1L], all_vals[2L], all_vals[1L], all_vals[2L])
  } else {
    sprintf("The sum scores are computed from the item values as they are coded (observed values from %s to %s).",
            min(all_vals), max(all_vals))
  }

  alpha_def <- as.numeric(.apply_alpha_safe(stats::cov(X_mat)))
  sd_sum <- jaspStatsNg::js_safe_std(rowSums(X_mat))

  list(
    X_df        = X_df,
    X_mat       = X_mat,
    n_obs       = as.integer(nrow(X_mat)),
    n_items     = as.integer(ncol(X_mat)),
    nc          = as.integer(nc),
    scores      = as.numeric(scores),
    counts      = as.integer(counts),
    obs_scores  = as.numeric(obs_scores),
    alpha_def   = alpha_def,
    sd_sum      = sd_sum,
    coding_note = coding_note
  )
}

.step_sem_thorndike <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep, case_min) {
  parts <- .sem_prepare_parts(prep$X_mat, 2L)
  fun <- function(ps, ind, cc) stats::sd(ps[ind, 1L] - ps[ind, 2L])
  .sem_compute_with_case_min(prep$scores, prep$counts, prep$obs_scores, as.integer(case_min), parts$partSUMS, fun)
}

.step_sem_feldt <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep, K, case_min) {
  K <- as.integer(K)
  if (is.na(K) || K < 2L || K > prep$n_items || (prep$n_items %% K) != 0L) {
    return(cbind(score = prep$scores, sem = rep(NA_real_, length(prep$scores))))
  }
  parts <- .sem_prepare_parts(prep$X_mat, K)
  d <- parts$d
  fun <- function(ps, ind, cc) {
    k_c <- ncol(ps)
    col_means <- colMeans(ps)
    grand_mean <- mean(col_means)
    grp <- ps[ind, , drop = FALSE]
    row_means <- rowMeans(grp)
    md <- grp - matrix(row_means, length(ind), k_c, byrow = FALSE) -
      matrix(col_means - grand_mean, length(ind), k_c, byrow = TRUE)
    sqrt(d * sum(md^2) / ((k_c - 1) * length(ind)))
  }
  .sem_compute_with_case_min(prep$scores, prep$counts, prep$obs_scores, as.integer(case_min), parts$partSUMS, fun)
}

.step_sem_mollenkopf_feldt <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep, K, poly_deg) {
  K <- as.integer(K)
  poly_deg <- as.integer(poly_deg)
  if (is.na(K) || K < 2L || K > prep$n_items || (prep$n_items %% K) != 0L) {
    return(cbind(score = prep$scores, sem = rep(NA_real_, length(prep$scores))))
  }
  parts <- .sem_prepare_parts(prep$X_mat, K)
  ps <- parts$partSUMS
  N <- prep$n_obs
  d <- parts$d
  S <- prep$obs_scores
  scores <- prep$scores
  raw_diff_k <- d * rowSums((ps - matrix(colMeans(ps), N, K, TRUE) - rowMeans(ps) + mean(ps))^2) / (K - 1)
  res <- tryCatch({
    beta_k <- stats::coef(stats::lm(raw_diff_k ~ stats::poly(S, poly_deg, raw = TRUE)))
    pred <- beta_k[1L] + rowSums(matrix(beta_k[-1L], length(scores), poly_deg, TRUE) * stats::poly(scores, poly_deg, raw = TRUE))
    ifelse(is.finite(pred) & pred >= 0, sqrt(pmax(pred, 0)), NA_real_)
  }, error = function(e) rep(NA_real_, length(scores)))
  cbind(score = scores, sem = as.numeric(res))
}

.step_sem_anova <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep, case_min) {
  fun <- function(X, ind, cc) {
    nit <- ncol(X)
    Z <- X[ind, , drop = FALSE]
    if (nrow(Z) < 2L) return(NA_real_)
    sqrt(max(0, nit / (nit - 1) * sum(diag(stats::cov(Z))) - stats::var(rowSums(Z)) / (nit - 1)))
  }
  .sem_compute_with_case_min(prep$scores, prep$counts, prep$obs_scores, as.integer(case_min), prep$X_mat, fun)
}

.step_sem_irt <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep) {
  X_df <- prep$X_df
  nc <- prep$nc
  ity <- if (nc == 2L) "2PL" else "graded"
  cat_scores <- lapply(X_df, function(item) sort(unique(item)))
  coded <- as.data.frame(Map(function(item, values) match(item, values) - 1L, X_df, cat_scores))

  res <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      mirt::mirt(coded, model = 1L, itemtype = ity, verbose = FALSE),
      quiet = TRUE,
      suppress_warnings = TRUE
    ),
    error = function(e) NULL
  )
  if (is.null(res)) {
    return(list(
      unbinned = cbind(scores = numeric(0), sem = numeric(0)),
      binned   = cbind(score = prep$scores, sem = rep(NA_real_, length(prep$scores)))
    ))
  }

  x <- seq(-5, 5, by = 0.1)
  cofs <- mirt::coef(res, IRTpars = TRUE)
  cofs$GroupPars <- NULL
  as_v <- vapply(cofs, function(z) as.numeric(z[, "a"])[1L], numeric(1L))
  bs_l <- lapply(cofs, function(z) as.numeric(z[, grep("b", colnames(z)), drop = FALSE]))
  nit <- length(as_v)
  out_irt <- matrix(NA_real_, length(x), 2L)

  if (nc == 2L) {
    bs_v <- unlist(bs_l)
    lo <- min(prep$X_mat)
    step <- max(prep$X_mat) - lo
    for (i in seq_along(x)) {
      p <- stats::plogis(as_v * (x[i] - bs_v))
      out_irt[i, 1L] <- nit * lo + step * sum(p)
      out_irt[i, 2L] <- step * sqrt(sum(p * (1 - p)))
    }
  } else {
    items <- lapply(seq_len(nit), function(k) mirt::extract.item(res, k))
    for (i in seq_along(x)) {
      Theta <- matrix(x[i], ncol = 1L)
      probs <- lapply(seq_len(nit), function(k) as.numeric(mirt::probtrace(items[[k]], Theta = Theta)))
      pprobs <- Map("*", probs, cat_scores)
      ev <- vapply(pprobs, sum, numeric(1L))
      dev <- Map(function(cs, e) (cs - e)^2, cat_scores, ev)
      dev_pr <- Map("*", dev, probs)
      out_irt[i, 1L] <- sum(ev)
      out_irt[i, 2L] <- sqrt(sum(unlist(dev_pr)))
    }
  }
  colnames(out_irt) <- c("scores", "sem")
  ord_df <- unique(as.data.frame(out_irt)[order(out_irt[, 1L]), , drop = FALSE])
  disc <- prep$scores
  binned <- stats::approx(ord_df[, 1L], ord_df[, 2L], xout = disc)$y
  binned[disc < min(ord_df[, 1L])] <- ord_df[1L, 2L]
  binned[disc > max(ord_df[, 1L])] <- ord_df[nrow(ord_df), 2L]
  binned[is.na(binned)] <- ord_df[1L, 2L]

  list(
    unbinned = out_irt,
    binned   = cbind(score = disc, sem = as.numeric(binned))
  )
}

.step_sem_lord <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep) {
  bin <- .sem_binary_codes(prep$X_mat)
  nit <- prep$n_items
  x <- .sem_number_correct(prep$scores, prep$counts, bin)
  sem <- bin$step * sqrt(pmax(0, x * (nit - x) / (nit - 1)))
  cbind(score = prep$scores, sem = as.numeric(sem))
}

.step_sem_keats <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep, user_rel, rel_val) {
  bin <- .sem_binary_codes(prep$X_mat)
  nit <- prep$n_items
  x <- .sem_number_correct(prep$scores, prep$counts, bin)
  S <- rowSums(bin$X)
  kr21 <- nit / (nit - 1) * (1 - (mean(S) * (nit - mean(S))) / (nit * stats::var(S)))
  rel <- if (isTRUE(user_rel)) as.numeric(rel_val) else as.numeric(.apply_alpha_safe(stats::cov(bin$X)))
  correction <- (1 - rel) / (1 - kr21)
  sem <- bin$step * sqrt(pmax(0, x * (nit - x) / (nit - 1) * correction))
  cbind(score = prep$scores, sem = as.numeric(sem))
}

.step_sem_lord2 <- jaspNg::jasp_step(cache = "auto") %jasp% function(prep, K, case_min) {
  K <- as.integer(K)
  if (is.na(K) || K < 2L || K >= prep$n_items || (prep$n_items %% K) != 0L) {
    return(cbind(score = prep$scores, sem = rep(NA_real_, length(prep$scores))))
  }
  bin <- .sem_binary_codes(prep$X_mat)
  parts <- .sem_prepare_parts(bin$X, K)
  fun <- function(ps, ind, cc) {
    ccmat <- matrix(cc, length(ind), length(cc), byrow = TRUE)
    sqrt(mean(rowSums(ps[ind, , drop = FALSE] * (ccmat - ps[ind, , drop = FALSE]) / (ccmat - 1))))
  }
  out <- .sem_compute_with_case_min(prep$scores, prep$counts, prep$obs_scores, as.integer(case_min), parts$partSUMS, fun, cc = parts$cc)
  out[, "sem"] <- bin$step * out[, "sem"]
  out
}

.sem_compute_cis <- function(sem_mat, scores, ci_tbl, ci_plt) {
  z_tbl <- stats::qnorm(1 - (1 - ci_tbl) / 2)
  z_plt <- stats::qnorm(1 - (1 - ci_plt) / 2)
  n <- nrow(sem_mat)
  cis <- matrix(NA_real_, n, 4L)
  for (i in seq_len(n)) {
    sv <- sem_mat[i, 2L]
    if (is.na(sv) || sv == 0) next
    cis[i, ] <- c(
      scores[i] - z_tbl * sv, scores[i] + z_tbl * sv,
      scores[i] - z_plt * sv, scores[i] + z_plt * sv
    )
  }
  cis
}

#' @export
standardErrorOfMeasurement <- jaspNg::jasp_analysis(
  "standardErrorOfMeasurement",
  options    = StandardErrorOfMeasurementOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables
  if (length(vars) < 2L) {
    report$table(
      id    = "sem_table",
      title = "Standard Error of Measurement",
      columns = list(
        jaspNg::jasp_col("score",   "Sum Score",         "string"),
        jaspNg::jasp_col("average", "Unconditional SEM", "number")
      ),
      rows = list()
    )
    return(report)
  }

  if (isTRUE(opts$lord2) && is.na(.sem_parse_splits(opts$lord2_number_of_splits))) {
    jaspNg::jasp_validation_error("For the Lord generalized method, the test could not be split in equally sized parts with more than 1 item per part. Consider adding or removing items.")
  }

  view <- data$select(vars)
  disp_names <- .disp_names(data, vars)
  prep <- .step_sem_prep(view, vars, disp_names)

  rel_val <- if (isTRUE(opts$user_reliability)) as.numeric(opts$reliability_value) else prep$alpha_def
  avg_sem <- as.numeric(prep$sd_sum * sqrt(max(0, 1 - rel_val)))

  # Selected methods (check binary requirement for Lord/Keats/Lord2)
  if ((isTRUE(opts$lord) || isTRUE(opts$keats) || isTRUE(opts$lord2)) && prep$nc != 2L) {
    jaspNg::jasp_validation_error("The Lord, Keats, and Lord generalized method are only available for binary data.")
  }

  methods <- list()
  if (isTRUE(opts$thorndike)) {
    methods$thorndike <- list(
      name = "Thorndike", uses_min_grp = TRUE, is_irt = FALSE,
      out  = .step_sem_thorndike(prep, opts$minimum_group_size)
    )
  }
  if (isTRUE(opts$feldt)) {
    methods$feldt <- list(
      name = "Feldt", uses_min_grp = TRUE, is_irt = FALSE,
      out  = .step_sem_feldt(prep, .sem_parse_splits(opts$feldt_number_of_splits), opts$minimum_group_size)
    )
  }
  if (isTRUE(opts$mollenkopf_feldt)) {
    methods$mollenkopfFeldt <- list(
      name = "Mollenkopf-Feldt", uses_min_grp = FALSE, is_irt = FALSE,
      out  = .step_sem_mollenkopf_feldt(prep, .sem_parse_splits(opts$mollenkopf_feldt_number_of_splits), opts$mollenkopf_feldt_poly_degree)
    )
  }
  if (isTRUE(opts$anova)) {
    methods$anova <- list(
      name = "ANOVA", uses_min_grp = TRUE, is_irt = FALSE,
      out  = .step_sem_anova(prep, opts$minimum_group_size)
    )
  }
  if (isTRUE(opts$irt)) {
    methods$irt <- list(
      name = if (prep$nc == 2L) "IRT-2PLM" else "IRT-GRM", uses_min_grp = FALSE, is_irt = TRUE,
      out  = .step_sem_irt(prep)
    )
  }
  if (isTRUE(opts$lord)) {
    methods$lord <- list(
      name = "Lord", uses_min_grp = FALSE, is_irt = FALSE,
      out  = .step_sem_lord(prep)
    )
  }
  if (isTRUE(opts$keats)) {
    methods$keats <- list(
      name = "Keats", uses_min_grp = FALSE, is_irt = FALSE,
      out  = .step_sem_keats(prep, isTRUE(opts$user_reliability), opts$reliability_value)
    )
  }
  if (isTRUE(opts$lord2)) {
    methods$lord2 <- list(
      name = "Lord generalized", uses_min_grp = TRUE, is_irt = FALSE,
      out  = .step_sem_lord2(prep, .sem_parse_splits(opts$lord2_number_of_splits), opts$minimum_group_size)
    )
  }

  get_binned <- function(m) if (isTRUE(m$is_irt)) m$out$binned else m$out
  fail_msg <- function(m) {
    if (isTRUE(m$uses_min_grp) && prep$n_obs < opts$minimum_group_size) {
      sprintf("The %s method could not form a score group of at least %d observations. The number of complete responses is %d.",
              m$name, as.integer(opts$minimum_group_size), prep$n_obs)
    } else {
      sprintf("Estimating the %s method failed. If possible, you might try changing the method's parameters.", m$name)
    }
  }
  any_zero_sem <- any(vapply(methods, function(m) {
    b <- get_binned(m)
    any(b[, 2L] == 0, na.rm = TRUE)
  }, logical(1L)))

  # 1. Main SEM table
  if (isTRUE(opts$hide_table) || length(methods) == 0L) {
    report$table(
      id    = "sem_table",
      title = "Standard Error of Measurement",
      columns = list(
        jaspNg::jasp_col("score",   "Sum Score",         "string"),
        jaspNg::jasp_col("average", "Unconditional SEM", "number")
      ),
      rows = list(list(score = "all", average = jaspNg::jasp_cell_num(avg_sem)))
    )
  } else {
    cols <- list(
      jaspNg::jasp_col("score",  "Sum Score", "string"),
      jaspNg::jasp_col("counts", "Counts",    "int")
    )
    fns <- c(
      sprintf("The unconditional SEM value equals %1.3f.", avg_sem),
      prep$coding_note
    )
    df_rows <- data.frame(
      score  = vapply(prep$scores, jaspNg::jasp_format_level, character(1L), USE.NAMES = FALSE),
      counts = as.integer(prep$counts),
      stringsAsFactors = FALSE
    )
    for (mkey in names(methods)) {
      m <- methods[[mkey]]
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(mkey, m$name, "number")
      b <- get_binned(m)
      if (all(is.na(b[, 2L]))) fns <- c(fns, fail_msg(m))
      df_rows[[mkey]] <- as.numeric(b[, 2L])
    }
    if (any_zero_sem) {
      fns <- c(fns, "A conditional SEM of zero means that no variation was observed within that score group, which typically happens at the lowest and highest possible sum score; it does not indicate perfect measurement precision.")
    }
    report$table(
      id        = "sem_table",
      title     = "Standard Error of Measurement",
      columns   = cols,
      rows      = df_rows,
      footnotes = fns
    )
  }

  # 2. Sum Score CI Table
  ci_tbl <- opts$ci_level_table
  ci_plt <- opts$ci_level_plots
  ci_tbl_pct <- .fmt_ci_pct(ci_tbl)

  ci_by_method <- list()
  if ((isTRUE(opts$sum_score_ci_table) || isTRUE(opts$sum_score_ci_plots)) && length(methods) > 0L) {
    for (mkey in names(methods)) {
      b <- get_binned(methods[[mkey]])
      ci_by_method[[mkey]] <- .sem_compute_cis(b, prep$scores, ci_tbl, ci_plt)
    }
  }

  if (isTRUE(opts$sum_score_ci_table)) {
    cols <- list(jaspNg::jasp_col("score", "Sum Score", "string"))
    fns <- character(0)
    df_ci_rows <- data.frame(
      score = vapply(prep$scores, jaspNg::jasp_format_level, character(1L), USE.NAMES = FALSE),
      stringsAsFactors = FALSE
    )
    for (mkey in names(methods)) {
      m <- methods[[mkey]]
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("lower_", mkey), sprintf("Lower %s%% CI", ci_tbl_pct), "number", overtitle = m$name)
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0("upper_", mkey), sprintf("Upper %s%% CI", ci_tbl_pct), "number", overtitle = m$name)
      b <- get_binned(m)
      if (all(is.na(b[, 2L]))) fns <- c(fns, fail_msg(m))
      cm <- ci_by_method[[mkey]]
      df_ci_rows[[paste0("lower_", mkey)]] <- as.numeric(cm[, 1L])
      df_ci_rows[[paste0("upper_", mkey)]] <- as.numeric(cm[, 2L])
    }
    if (any_zero_sem) {
      fns <- c(fns, "No confidence interval is reported where the conditional SEM equals zero.")
    }
    report$table(
      id        = "sem_ci_table",
      title     = "Sum Score CI Table",
      columns   = cols,
      rows      = df_ci_rows,
      footnotes = fns
    )
  }

  # 3. Histogram of Sum Score Counts
  if (isTRUE(opts$histogram_counts)) {
    spec_hist <- .plot_sem_histogram(prep$scores, prep$counts, prep$obs_scores)
    report$plot("sem_histogram", "Histogram of Counts per Sum Score Group", spec_hist)
  }

  # 4. Separate Point Plots per Method
  if (isTRUE(opts$point_plots) && length(methods) > 0L) {
    .add_section(report, "sem_point_plots", "Point Plots", function(sec_pts) {
      for (mkey in names(methods)) {
        m <- methods[[mkey]]
        pid <- jaspNg::jasp_safe_slug_id("sem_pt", mkey)
        if (isTRUE(m$uses_min_grp) && prep$n_obs < opts$minimum_group_size) {
          sec_pts$text(pid, content = fail_msg(m), title = m$name)
          next
        }
        if (isTRUE(m$is_irt)) {
          ub <- m$out$unbinned
          if (nrow(ub) > 0L) {
            sec_pts$plot(pid, m$name, .plot_sem_single(ub[, 1L], ub[, 2L], is_irt = TRUE))
          }
        } else {
          b <- m$out
          sec_pts$plot(pid, m$name, .plot_sem_single(b[, 1L], b[, 2L], is_irt = FALSE))
        }
      }
    })
  }

  # 5. Combined Point Plot
  if (isTRUE(opts$combined_point_plot) && length(methods) > 0L) {
    pt_parts <- list()
    irt_df <- NULL
    m_order <- character(0)
    for (mkey in names(methods)) {
      m <- methods[[mkey]]
      m_order <- c(m_order, m$name)
      if (isTRUE(m$is_irt)) {
        ub <- m$out$unbinned
        if (nrow(ub) > 0L) {
          irt_df <- data.frame(score = as.numeric(ub[, 1L]), sem = as.numeric(ub[, 2L]),
                               method = m$name, stringsAsFactors = FALSE)
        }
      } else {
        b <- m$out
        pt_parts[[length(pt_parts) + 1L]] <- data.frame(
          score = as.numeric(prep$scores), sem = as.numeric(b[, 2L]),
          method = m$name, stringsAsFactors = FALSE
        )
      }
    }
    dt_pts <- if (length(pt_parts) > 0L) do.call(rbind, pt_parts) else NULL
    report$plot("sem_combined_plot", "Combined Plot", .plot_sem_combined(dt_pts, irt_df, method_order = m_order))
  }

  # 6. Sum Score CI Plots
  if (isTRUE(opts$sum_score_ci_plots) && length(methods) > 0L) {
    cutoff <- if (isTRUE(opts$sum_score_ci_plots_cutoff)) as.numeric(opts$sum_score_ci_plots_cutoff_value) else NA_real_
    .add_section(report, "sem_ci_plots", "Sum Score CI Plots", function(sec_ci) {
      for (mkey in names(methods)) {
        m <- methods[[mkey]]
        pid <- jaspNg::jasp_safe_slug_id("sem_ci", mkey)
        if (isTRUE(m$uses_min_grp) && prep$n_obs < opts$minimum_group_size) {
          sec_ci$text(pid, content = fail_msg(m), title = m$name)
          next
        }
        if (isTRUE(m$is_irt)) {
          ub <- m$out$unbinned
          if (nrow(ub) > 0L) {
            cis_ub <- .sem_compute_cis(ub, ub[, 1L], ci_tbl, ci_plt)
            sec_ci$plot(pid, m$name,
                        .plot_sem_ci(ub[, 1L], cis_ub[, 3L], cis_ub[, 4L], is_irt = TRUE, cutoff = cutoff))
          }
        } else {
          cm <- ci_by_method[[mkey]]
          sec_ci$plot(pid, m$name,
                      .plot_sem_ci(prep$scores, cm[, 3L], cm[, 4L], is_irt = FALSE, cutoff = cutoff))
        }
      }
    })
  }

  report
}
