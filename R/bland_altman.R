# Bland-Altman Plots analysis for `jaspReliabilityNg`.

BlandAltmanOptions <- jaspNg::jasp_options(
  pairs                 = jaspNg::opt_any(default = list()),
  ci                    = jaspNg::opt_bool(default = FALSE),
  ci_level              = jaspNg::opt_number(default = 0.95),
  ci_shading            = jaspNg::opt_bool(default = FALSE),
  ci_shading_with_colour = jaspNg::opt_bool(default = FALSE),
  bland_altman_table    = jaspNg::opt_bool(default = FALSE)
)

.step_bland_altman_pair <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, v1, v2) {
  df <- view$to_data_frame(include_row_id = TRUE)
  x1 <- .coerce_to_numeric(df[[v1]])
  x2 <- .coerce_to_numeric(df[[v2]])
  rids <- as.integer(df[["__row_id"]])

  keep <- !is.na(x1) & !is.na(x2)
  x1 <- x1[keep]
  x2 <- x2[keep]
  rids <- rids[keep]

  if (length(x1) < 2L) {
    return(list(
      ok = FALSE,
      error = sprintf("At least two complete pairs of measurements are required. Found %d.", length(x1))
    ))
  }
  if (any(is.infinite(x1)) || any(is.infinite(x2))) {
    return(list(ok = FALSE, error = "Measurements contain infinite values."))
  }

  diffs <- x1 - x2
  means <- 0.5 * (x1 + x2)
  obs <- length(diffs)
  mean_diff <- mean(diffs)
  sd_diff <- stats::sd(diffs)
  crit <- 1.96 * sd_diff
  lower_limit <- mean_diff - crit
  upper_limit <- mean_diff + crit

  list(
    ok        = TRUE,
    obs       = as.integer(obs),
    means     = means,
    diffs     = diffs,
    row_ids   = rids,
    mean_diff = mean_diff,
    sd_diff   = sd_diff,
    lines     = c(lower_limit, mean_diff, upper_limit)
  )
}

.bland_altman_with_ci <- function(stats_obj, ci_level) {
  obs <- stats_obj$obs
  mean_diff <- stats_obj$mean_diff
  sd_diff <- stats_obj$sd_diff
  lower_limit <- stats_obj$lines[1L]
  upper_limit <- stats_obj$lines[3L]

  t1 <- stats::qt((1 - ci_level) / 2, df = obs - 1)
  t2 <- stats::qt((ci_level + 1) / 2, df = obs - 1)
  se_mean <- sd_diff / sqrt(obs)
  se_loa  <- sqrt(sd_diff^2 * 3 / obs)

  ci_lines <- c(
    lower_limit + t1 * se_loa,
    lower_limit + t2 * se_loa,
    mean_diff   + t1 * se_mean,
    mean_diff   + t2 * se_mean,
    upper_limit + t1 * se_loa,
    upper_limit + t2 * se_loa
  )
  stats_obj$ci_lines <- ci_lines
  stats_obj
}

#' @export
blandAltman <- jaspNg::jasp_analysis(
  "blandAltman",
  options    = BlandAltmanOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  pairs <- .parse_pairs(opts$pairs)
  if (length(pairs) == 0L) return(report)

  ci_on    <- isTRUE(opts$ci)
  ci_level <- .norm_ci(opts$ci_level, 0.95)
  ci_pct   <- .fmt_ci_pct(ci_level)
  show_tbl <- isTRUE(opts$bland_altman_table)

  # Loop OUTSIDE the cached step for each pair so adding/reordering pairs reuses cached pairs
  pair_results <- lapply(seq_along(pairs), function(idx) {
    pair <- pairs[[idx]]
    v1 <- pair[1L]
    v2 <- pair[2L]
    if (!nzchar(v1) || !nzchar(v2)) {
      lbl <- paste(c(if (nzchar(v1)) .disp_name(data, v1) else "",
                     if (nzchar(v2)) .disp_name(data, v2) else ""), collapse = " - ")
      return(list(idx = idx, title = lbl, ok = FALSE, error = "Please provide another variable"))
    }
    lbl <- paste(.disp_name(data, v1), .disp_name(data, v2), sep = " - ")
    view <- data$select(unique(c(v1, v2)))
    st <- .step_bland_altman_pair(view, v1, v2)
    if (isTRUE(st$ok)) {
      st <- .bland_altman_with_ci(st, ci_level)
    }
    st$idx <- idx
    st$title <- lbl
    st
  })

  # Emit plots section
  .add_section(report, "plots_bland_altman", "Bland-Altman Plots", function(plot_sec) {
    for (res in pair_results) {
      pid <- jaspNg::jasp_slug_id(paste0("ba_plot_", res$idx))
      if (!isTRUE(res$ok)) {
        plot_sec$text(paste0(pid, "_err"), content = res$error, title = res$title)
        next
      }
      spec <- .plot_bland_altman(
        ba         = res,
        ci         = ci_on,
        ci_shading = isTRUE(opts$ci_shading),
        ci_color   = isTRUE(opts$ci_shading_with_colour)
      )
      plot_sec$plot(pid, res$title, spec)
    }
  })

  # Optional Bland-Altman tables section
  if (show_tbl) {
    .add_section(report, "tables_bland_altman", "Bland-Altman Tables", function(tbl_sec) {
      for (res in pair_results) {
        tid <- jaspNg::jasp_slug_id(paste0("ba_table_", res$idx))
        cols <- list(
          jaspNg::jasp_col("names", "Bias & Limits", "string"),
          jaspNg::jasp_col("agree", "Point Value", "number")
        )
        if (ci_on) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lowerBound", sprintf("Lower %s%% CI", ci_pct), "number")
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upperBound", sprintf("Upper %s%% CI", ci_pct), "number")
        }
        if (!isTRUE(res$ok)) {
          tbl_sec$table(
            id        = tid,
            title     = res$title,
            columns   = cols,
            rows      = list(),
            footnotes = .make_fn(res$error, prefix = tid)
          )
          next
        }

        row_labels <- c("Mean difference + 1.96 SD", "Mean difference", "Mean difference - 1.96 SD")
        point_vals <- c(res$lines[3L], res$lines[2L], res$lines[1L])
        lo_vals    <- c(res$ci_lines[5L], res$ci_lines[3L], res$ci_lines[1L])
        hi_vals    <- c(res$ci_lines[6L], res$ci_lines[4L], res$ci_lines[2L])

        rows <- lapply(seq_len(3L), function(i) {
          r <- list(names = row_labels[i], agree = .num_or_null(point_vals[i]))
          if (ci_on) {
            r$lowerBound <- .num_or_null(lo_vals[i])
            r$upperBound <- .num_or_null(hi_vals[i])
          }
          r
        })
        tbl_sec$table(
          id        = tid,
          title     = res$title,
          columns   = cols,
          rows      = rows,
          footnotes = .make_fn(sprintf("The analysis used %d complete pairs of measurements.", res$obs), prefix = tid)
        )
      }
    })
  }

  report
}
