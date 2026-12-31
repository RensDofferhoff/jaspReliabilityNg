# Bland-Altman Plots analysis for `jaspReliabilityNg`.

BlandAltmanOptions <- jaspNg::jasp_options(
  pairs                 = jaspNg::opt_pairs(default = list(), drop_empty = FALSE),
  ci                    = jaspNg::opt_bool(default = FALSE),
  ci_level              = jaspNg::opt_ci(default = 0.95),
  ci_shading            = jaspNg::opt_bool(default = FALSE),
  ci_shading_with_colour = jaspNg::opt_bool(default = FALSE),
  bland_altman_table    = jaspNg::opt_bool(default = FALSE)
)

.step_bland_altman_pair <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, v1, v2) {
  df <- view$to_data_frame(include_row_id = TRUE)
  c1 <- jaspNg::jasp_coerce_numeric(df[[v1]], label = v1, allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = FALSE, error_mode = "list")
  c2 <- jaspNg::jasp_coerce_numeric(df[[v2]], label = v2, allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = FALSE, error_mode = "list")
  if (!isTRUE(c1$ok) || !isTRUE(c2$ok)) {
    return(list(ok = FALSE, error = if (!isTRUE(c1$ok)) c1$error else c2$error))
  }
  x1 <- c1$value
  x2 <- c2$value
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

  diffs <- x1 - x2
  means <- 0.5 * (x1 + x2)
  ms <- jaspStatsNg::js_safe_mean_and_std(diffs)
  crit <- 1.96 * ms$sd
  lower_limit <- ms$mean - crit
  upper_limit <- ms$mean + crit

  list(
    ok        = TRUE,
    obs       = as.integer(ms$n),
    means     = means,
    diffs     = diffs,
    row_ids   = rids,
    mean_diff = ms$mean,
    sd_diff   = ms$sd,
    lines     = c(lower_limit, ms$mean, upper_limit)
  )
}

.bland_altman_with_ci <- function(stats_obj, ci_level) {
  obs <- stats_obj$obs
  sd_diff <- stats_obj$sd_diff
  se_mean <- sd_diff / sqrt(obs)
  se_loa  <- sqrt(sd_diff^2 * 3 / obs)
  df <- obs - 1
  stats_obj$ci_lines <- c(
    jaspStatsNg::js_t_ci(stats_obj$lines[1L], se_loa,  df = df, ci_level = ci_level),
    jaspStatsNg::js_t_ci(stats_obj$lines[2L], se_mean, df = df, ci_level = ci_level),
    jaspStatsNg::js_t_ci(stats_obj$lines[3L], se_loa,  df = df, ci_level = ci_level)
  )
  stats_obj
}

#' @export
blandAltman <- jaspNg::jasp_analysis(
  "blandAltman",
  options    = BlandAltmanOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  pairs <- opts$pairs
  if (length(pairs) == 0L) return(report)

  ci_on    <- isTRUE(opts$ci)
  ci_level <- opts$ci_level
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
      pid <- jaspNg::jasp_safe_slug_id("ba_plot", idx = res$idx)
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
        tid <- jaspNg::jasp_safe_slug_id("ba_table", idx = res$idx)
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
            footnotes = res$error
          )
          next
        }

        df_rows <- data.frame(
          names = c("Mean difference + 1.96 SD", "Mean difference", "Mean difference - 1.96 SD"),
          agree = c(res$lines[3L], res$lines[2L], res$lines[1L]),
          stringsAsFactors = FALSE
        )
        if (ci_on) {
          df_rows$lowerBound <- c(res$ci_lines[5L], res$ci_lines[3L], res$ci_lines[1L])
          df_rows$upperBound <- c(res$ci_lines[6L], res$ci_lines[4L], res$ci_lines[2L])
        }
        tbl_sec$table(
          id        = tid,
          title     = res$title,
          columns   = cols,
          rows      = df_rows,
          footnotes = sprintf("The analysis used %d complete pairs of measurements.", res$obs)
        )
      }
    })
  }

  report
}
