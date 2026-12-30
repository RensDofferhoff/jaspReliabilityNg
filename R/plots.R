# Pure Vega-Lite v6 plot builders for `jaspReliabilityNg` (theme-free, zero ggplot2/ggridges).

.ba_axis_range <- function(values) {
  vals <- as.numeric(values)
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L) return(c(-1.0, 1.0))
  rng <- range(vals)
  mag <- max(abs(rng))
  if (is.finite(mag) && diff(rng) <= sqrt(.Machine$double.eps) * mag) {
    pad <- if (mag == 0) 1.0 else 0.05 * mag
    rng <- rng + c(-pad, pad)
  }
  br <- jaspGraphsNg::jg_pretty_breaks(rng[1L], rng[2L], n = 5L)
  range(c(br, rng))
}

#' Build a theme-free Bland-Altman scatter plot with bias/LoA rules, optional CI bands, and `_row_id` brushing.
.plot_bland_altman <- function(ba, ci = FALSE, ci_shading = FALSE, ci_color = FALSE,
                               width = 520L, height = 380L) {
  x_title <- "Mean of Measurements"
  y_title <- "Difference of Measurements"

  y_vals <- if (isTRUE(ci)) c(ba$diffs, ba$ci_lines) else c(ba$diffs, ba$lines)
  x_dom <- .ba_axis_range(ba$means)
  y_dom <- .ba_axis_range(y_vals)

  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom, zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom, zero = FALSE)

  layers <- list()

  # Optional shaded CI bands (drawn beneath rules & points)
  if (isTRUE(ci) && isTRUE(ci_shading)) {
    pal <- if (isTRUE(ci_color)) {
      p <- jaspGraphsNg::jg_palette("colorblind")
      c(p[2L], p[3L], p[1L])
    } else {
      c("#8c8c8c", "#8c8c8c", "#8c8c8c")
    }
    band_df <- data.frame(
      xmin = rep(x_dom[1L], 3L),
      xmax = rep(x_dom[2L], 3L),
      ymin = c(ba$ci_lines[1L], ba$ci_lines[3L], ba$ci_lines[5L]),
      ymax = c(ba$ci_lines[2L], ba$ci_lines[4L], ba$ci_lines[6L]),
      band = c("Lower LoA CI", "Mean Difference CI", "Upper LoA CI"),
      fill_col = pal,
      stringsAsFactors = FALSE
    )
    if (isTRUE(ci_color)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(band_df) |>
        jaspGraphsNg::vl_mark_rect(opacity = 0.25, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("xmin", title = x_title, scale = x_scale),
          x2    = jaspGraphsNg::vl_field("xmax"),
          y     = jaspGraphsNg::vl_q("ymin", title = y_title, scale = y_scale),
          y2    = jaspGraphsNg::vl_field("ymax"),
          color = jaspGraphsNg::vl_n(
            "band",
            title  = "Confidence Region",
            sort   = c("Upper LoA CI", "Mean Difference CI", "Lower LoA CI"),
            scale  = jaspGraphsNg::vl_scale(
              domain = c("Upper LoA CI", "Mean Difference CI", "Lower LoA CI"),
              range  = c(pal[3L], pal[2L], pal[1L])
            ),
            legend = jaspGraphsNg::vl_legend(title = "Confidence Region")
          )
        )
    } else {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(band_df) |>
        jaspGraphsNg::vl_mark_rect(opacity = 0.22, color = "#8c8c8c", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("xmin", title = x_title, scale = x_scale),
          x2 = jaspGraphsNg::vl_field("xmax"),
          y  = jaspGraphsNg::vl_q("ymin", title = y_title, scale = y_scale),
          y2 = jaspGraphsNg::vl_field("ymax")
        )
    }
  }

  # Main bias & LoA horizontal dashed rules
  main_lines_df <- data.frame(
    y     = as.numeric(ba$lines),
    label = c("Lower LoA (-1.96 SD)", "Mean difference", "Upper LoA (+1.96 SD)"),
    stringsAsFactors = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(main_lines_df) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(6, 4), strokeWidth = 1.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Line"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Value")
      )
    )

  # Optional CI bound dashed rules
  if (isTRUE(ci)) {
    ci_lines_df <- data.frame(
      y     = as.numeric(ba$ci_lines),
      label = c(
        "Lower LoA CI lower", "Lower LoA CI upper",
        "Mean difference CI lower", "Mean difference CI upper",
        "Upper LoA CI lower", "Upper LoA CI upper"
      ),
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_lines_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 0.9, opacity = 0.75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Bound"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Value")
        )
      )
  }

  # Selectable observation points with `_row_id`
  pts_df <- data.frame(
    `_row_id` = as.integer(ba$row_ids),
    mean_val  = as.numeric(ba$means),
    diff_val  = as.numeric(ba$diffs),
    check.names = FALSE
  )
  pts <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(clip = TRUE) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE)) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("mean_val", title = x_title, scale = x_scale),
      y       = jaspGraphsNg::vl_q("diff_val", title = y_title, scale = y_scale),
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.22),
      size    = jaspGraphsNg::vl_cond("jasp_select", 68, 42),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
        jaspGraphsNg::vl_tooltip("mean_val:Q", format = ".3f", title = x_title),
        jaspGraphsNg::vl_tooltip("diff_val:Q", format = ".3f", title = y_title)
      )
    )
  layers[[length(layers) + 1L]] <- pts

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a sum-score histogram for Standard Error of Measurement using `jg_histogram_bin_edges()` / binned bars.
.plot_sem_histogram <- function(scores, counts, observed_scores, width = 480L, height = 320L) {
  scores <- as.numeric(scores)
  counts <- as.numeric(counts)
  obs <- as.numeric(observed_scores)
  obs <- obs[is.finite(obs)]

  if (length(scores) == 0L || length(obs) == 0L) {
    edges <- jaspGraphsNg::jg_histogram_bin_edges(c(0, 1))$edges
    df <- data.frame(bin_start = edges[1L], bin_end = edges[2L], count = 0)
  } else if (all(scores == trunc(scores)) && length(scores) <= 60L) {
    # Discrete integer sum scores: match Classic binwidth = 0.5 centered at each integer score
    df <- data.frame(
      bin_start = scores - 0.25,
      bin_end   = scores + 0.25,
      score     = scores,
      count     = counts
    )
  } else {
    # Continuous/fractional or wide score grid: use canonical jg_histogram_bin_edges()
    eb <- jaspGraphsNg::jg_histogram_bin_edges(obs, bin_width_type = "sturges")
    edges <- eb$edges
    h <- graphics::hist(obs, breaks = edges, plot = FALSE, include.lowest = TRUE, right = TRUE)
    df <- data.frame(
      bin_start = h$breaks[-length(h$breaks)],
      bin_end   = h$breaks[-1L],
      score     = 0.5 * (h$breaks[-length(h$breaks)] + h$breaks[-1L]),
      count     = as.numeric(h$counts)
    )
  }

  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = "Sum Score"),
      x2 = jaspGraphsNg::vl_field("bin_end"),
      y  = jaspGraphsNg::vl_q("count", title = "Counts"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".2f", title = "Score From"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".2f", title = "Score To"),
        jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Counts")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a single-method conditional SEM plot (points for CTT methods, line for IRT).
.plot_sem_single <- function(scores, sem, is_irt = FALSE, width = 420L, height = 320L) {
  ok <- is.finite(scores) & is.finite(sem)
  df <- data.frame(score = as.numeric(scores[ok]), sem = as.numeric(sem[ok]))
  if (nrow(df) == 0L) df <- data.frame(score = 0, sem = 0)
  x_enc <- jaspGraphsNg::vl_q("score", title = "Sum Score", scale = jaspGraphsNg::vl_scale(zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("sem", title = "SEM", scale = jaspGraphsNg::vl_scale(zero = TRUE))
  tt <- list(
    jaspGraphsNg::vl_tooltip("score:Q", format = ".2f", title = "Sum Score"),
    jaspGraphsNg::vl_tooltip("sem:Q", format = ".4f", title = "SEM")
  )
  ch <- jaspGraphsNg::vl_chart(df)
  ch <- if (isTRUE(is_irt)) {
    ch |> jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE)
  } else {
    ch |> jaspGraphsNg::vl_mark_point(filled = TRUE, size = 60, clip = TRUE)
  }
  ch |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, tooltip = tt) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build combined conditional SEM plot comparing all selected methods with shared legend.
.plot_sem_combined <- function(dt_points = NULL, dt_irt = NULL, method_order = NULL,
                               width = 540L, height = 360L) {
  all_methods <- unique(c(
    if (!is.null(method_order)) as.character(method_order) else character(0),
    if (!is.null(dt_points) && nrow(dt_points) > 0L) as.character(dt_points$method) else character(0),
    if (!is.null(dt_irt) && nrow(dt_irt) > 0L) as.character(dt_irt$method) else character(0)
  ))
  x_enc <- jaspGraphsNg::vl_q("score", title = "Sum Score", scale = jaspGraphsNg::vl_scale(zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("sem", title = "SEM", scale = jaspGraphsNg::vl_scale(zero = TRUE))
  col_enc <- jaspGraphsNg::vl_n(
    "method",
    title  = "Method",
    sort   = all_methods,
    legend = jaspGraphsNg::vl_legend(title = "Method")
  )
  layers <- list()
  if (!is.null(dt_points) && nrow(dt_points) > 0L) {
    ok <- is.finite(dt_points$score) & is.finite(dt_points$sem)
    dp <- dt_points[ok, , drop = FALSE]
    if (nrow(dp) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dp) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 60, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = x_enc,
          y     = y_enc,
          color = col_enc,
          shape = jaspGraphsNg::vl_n("method", sort = all_methods, legend = NULL),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("method:N", title = "Method"),
            jaspGraphsNg::vl_tooltip("score:Q", format = ".2f", title = "Sum Score"),
            jaspGraphsNg::vl_tooltip("sem:Q", format = ".4f", title = "SEM")
          )
        )
    }
  }
  if (!is.null(dt_irt) && nrow(dt_irt) > 0L) {
    ok <- is.finite(dt_irt$score) & is.finite(dt_irt$sem)
    di <- dt_irt[ok, , drop = FALSE]
    if (nrow(di) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(di) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = x_enc,
          y     = y_enc,
          color = col_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("method:N", title = "Method"),
            jaspGraphsNg::vl_tooltip("score:Q", format = ".2f", title = "Sum Score"),
            jaspGraphsNg::vl_tooltip("sem:Q", format = ".4f", title = "SEM")
          )
        )
    }
  }
  if (length(layers) == 0L) {
    return(.plot_sem_single(0, 0, is_irt = FALSE, width = width, height = height))
  }
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build sum-score CI plot (errorbars for CTT methods, ribbon + line for IRT, optional cutoff rule).
.plot_sem_ci <- function(scores, lower, upper, is_irt = FALSE, cutoff = NA_real_,
                         width = 420L, height = 360L) {
  scores <- as.numeric(scores)
  lower  <- as.numeric(lower)
  upper  <- as.numeric(upper)
  df_all <- data.frame(score = scores, tscore = scores, lower = lower, upper = upper)
  df_ci  <- df_all[is.finite(df_all$score) & is.finite(df_all$lower) & is.finite(df_all$upper), , drop = FALSE]
  df_pts <- df_all[is.finite(df_all$score), , drop = FALSE]

  x_title <- "Sum Score"
  y_title <- "True Score Estimate"
  x_enc <- jaspGraphsNg::vl_q("score", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("tscore", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE))

  layers <- list()
  if (isTRUE(is_irt)) {
    if (nrow(df_ci) >= 2L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_ci) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.25, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = x_enc,
          y  = jaspGraphsNg::vl_q("lower", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y2 = jaspGraphsNg::vl_field("upper")
        )
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_pts) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("score:Q", format = ".2f", title = x_title),
          jaspGraphsNg::vl_tooltip("lower:Q", format = ".2f", title = "Lower CI"),
          jaspGraphsNg::vl_tooltip("upper:Q", format = ".2f", title = "Upper CI")
        )
      )
  } else {
    if (nrow(df_ci) >= 1L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_ci) |>
        jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 8), rule = list(strokeWidth = 1.4)) |>
        jaspGraphsNg::vl_encode(
          x  = x_enc,
          y  = jaspGraphsNg::vl_q("lower", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y2 = jaspGraphsNg::vl_field("upper")
        )
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_pts) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("score:Q", format = ".2f", title = x_title),
          jaspGraphsNg::vl_tooltip("lower:Q", format = ".2f", title = "Lower CI"),
          jaspGraphsNg::vl_tooltip("upper:Q", format = ".2f", title = "Upper CI")
        )
      )
  }

  if (is.finite(cutoff)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y = as.numeric(cutoff))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), color = "#d55e00", strokeWidth = 1.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title))
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a Bayesian Reliability posterior density plot with CrI bar, optional shaded region, and optional prior overlay.
.plot_reliability_posterior <- function(samples, hpd_lo, hpd_hi, label,
                                        fixed_range = FALSE, shade = NULL,
                                        prior_dens = NULL, width = 460L, height = 320L) {
  label <- jaspNg::jasp_decode(as.character(label)[1L])
  samp <- as.numeric(samples)
  samp <- samp[is.finite(samp)]
  if (length(samp) < 2L || stats::sd(samp) == 0) {
    return(NULL)
  }

  d <- .kde_on_range(
    samp,
    from   = if (isTRUE(fixed_range)) 0 else NULL,
    to     = if (isTRUE(fixed_range)) 1 else NULL,
    n_grid = 512L
  )
  if (is.null(d)) return(NULL)
  dat_post <- data.frame(x = as.numeric(d$x), y = as.numeric(d$y))

  ymax_raw <- max(dat_post$y, na.rm = TRUE)
  if (!is.null(prior_dens) && length(prior_dens$y) > 0L) {
    ymax_raw <- max(ymax_raw, max(as.numeric(prior_dens$y), na.rm = TRUE))
  }
  if (!is.finite(ymax_raw) || ymax_raw <= 0) ymax_raw <- 1.0
  ymax <- ymax_raw / 0.85

  x_dom <- if (isTRUE(fixed_range)) {
    c(0.0, 1.0)
  } else {
    range(dat_post$x, na.rm = TRUE)
  }
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom, zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, ymax), zero = TRUE)
  x_title <- label
  y_title <- "Density"

  layers <- list()

  # Optional shaded probability interval region
  if (!is.null(shade) && length(shade) == 2L && all(is.finite(shade))) {
    lo <- min(shade)
    hi <- max(shade)
    dat_shade <- dat_post[dat_post$x >= lo & dat_post$x <= hi, , drop = FALSE]
    if (nrow(dat_shade) >= 2L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dat_shade) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.35, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale),
          y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale)
        )
    }
  }

  # Posterior (and optional Prior) density line(s)
  if (!is.null(prior_dens) && length(prior_dens$x) >= 2L) {
    dat_lines <- rbind(
      data.frame(x = dat_post$x, y = dat_post$y, series = "Posterior", stringsAsFactors = FALSE),
      data.frame(x = as.numeric(prior_dens$x), y = as.numeric(prior_dens$y), series = "Prior", stringsAsFactors = FALSE)
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dat_lines) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale),
        y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
        strokeDash = jaspGraphsNg::vl_n(
          "series",
          title  = "Distribution",
          sort   = c("Posterior", "Prior"),
          scale  = jaspGraphsNg::vl_scale(domain = c("Posterior", "Prior"), range = list(c(1, 0), c(6, 4))),
          legend = jaspGraphsNg::vl_legend(title = "Distribution")
        ),
        color = jaspGraphsNg::vl_n(
          "series",
          title  = "Distribution",
          sort   = c("Posterior", "Prior"),
          scale  = jaspGraphsNg::vl_scale(domain = c("Posterior", "Prior")),
          legend = jaspGraphsNg::vl_legend(title = "Distribution")
        ),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("series:N", title = "Distribution"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_title),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = y_title)
        )
      )
  } else {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dat_post) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale),
        y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_title),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = y_title)
        )
      )
  }

  # Credible interval whisker bar + end-caps + labels (using vl_text, NEVER vl_t!)
  if (is.finite(hpd_lo) && is.finite(hpd_hi)) {
    lo_r <- round(hpd_lo, 3L)
    hi_r <- round(hpd_hi, 3L)
    lo_lbl <- if (lo_r < 0) "< 0" else format(lo_r, digits = 3L, scientific = -1L)
    hi_lbl <- format(hi_r, digits = 3L, scientific = -1L)
    lo_x <- max(x_dom[1L], lo_r)
    hi_x <- min(x_dom[2L], hi_r)
    y_cri <- 0.90 * ymax
    cap_h <- 0.03 * ymax

    cri_bar_df <- data.frame(x = lo_x, x2 = hi_x, y = y_cri)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cri_bar_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale),
        x2 = jaspGraphsNg::vl_field("x2"),
        y  = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale)
      )

    caps_df <- data.frame(
      x  = c(lo_x, hi_x),
      y  = c(y_cri - cap_h, y_cri - cap_h),
      y2 = c(y_cri + cap_h, y_cri + cap_h)
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(caps_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale),
        y  = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
        y2 = jaspGraphsNg::vl_field("y2")
      )

    txt_df <- data.frame(
      x     = c(lo_x, hi_x),
      y     = c(0.965 * ymax, 0.965 * ymax),
      label = c(lo_lbl, hi_lbl),
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(txt_df) |>
      jaspGraphsNg::vl_mark_text(fontSize = 11, baseline = "middle", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale),
        y    = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
        text = jaspGraphsNg::vl_text("label")
      )
  }

  chart <- jaspGraphsNg::vl_layer(layers)
  if (!is.null(prior_dens) && length(prior_dens$x) >= 2L) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared", strokeDash = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared", strokeDash = "shared")
  }
  chart |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a native Vega-Lite v6 faceted ridgeline density plot for Bayesian "If Item Dropped".
.plot_if_item_dropped_ridges <- function(scale_samp, item_samp, item_labels, item_order,
                                         coef_label, ci_level = 0.95, width = 460L) {
  coef_label <- jaspNg::jasp_decode(as.character(coef_label)[1L])
  item_labels <- vapply(as.character(item_labels), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)
  item_order  <- vapply(as.character(item_order), jaspNg::jasp_decode, character(1L), USE.NAMES = FALSE)

  lo_p <- (1.0 - ci_level) / 2.0
  hi_p <- 1.0 - lo_p

  all_vals <- c(as.numeric(scale_samp), as.numeric(item_samp))
  all_vals <- all_vals[is.finite(all_vals)]
  if (length(all_vals) < 2L) return(NULL)
  x_rng <- range(all_vals)
  pad <- max(0.02, 0.05 * diff(x_rng))
  x_dom <- c(x_rng[1L] - pad, x_rng[2L] + pad)

  parts <- list()
  add_item <- function(vals, nm, kind) {
    v <- as.numeric(vals)
    v <- v[is.finite(v)]
    if (length(v) < 2L || all(v == v[1L])) return(NULL)
    d <- .kde_on_range(v, from = x_dom[1L], to = x_dom[2L], n_grid = 160L)
    if (is.null(d)) return(NULL)
    ym <- max(d$y, na.rm = TRUE)
    yn <- if (is.finite(ym) && ym > 0) d$y / ym else d$y
    qs <- as.numeric(stats::quantile(v, probs = c(lo_p, 0.5, hi_p), na.rm = TRUE))
    q_y <- stats::approx(d$x, yn, xout = qs, rule = 2L)$y
    rbind(
      data.frame(
        item = nm, kind = kind, layer_type = "density",
        x = as.numeric(d$x), y = as.numeric(yn), stringsAsFactors = FALSE
      ),
      data.frame(
        item = nm, kind = kind, layer_type = "quantile",
        x = qs, y = as.numeric(q_y), stringsAsFactors = FALSE
      )
    )
  }

  parts[[length(parts) + 1L]] <- add_item(scale_samp, "original", "Original")
  for (i in seq_along(item_labels)) {
    parts[[length(parts) + 1L]] <- add_item(item_samp[, i], item_labels[i], "If item dropped")
  }
  parts <- parts[!vapply(parts, is.null, logical(1L))]
  if (length(parts) == 0L) return(NULL)
  df <- do.call(rbind, parts)

  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom, zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.05), zero = TRUE)
  col_enc <- jaspGraphsNg::vl_n(
    "kind",
    title  = "Posterior",
    sort   = c("Original", "If item dropped"),
    legend = jaspGraphsNg::vl_legend(title = "Posterior")
  )

  area_layer <- jaspGraphsNg::vl_chart() |>
    jaspGraphsNg::vl_transform(list(filter = "datum.layer_type == 'density'")) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.55, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = coef_label, scale = x_scale),
      y     = jaspGraphsNg::vl_q("y", title = NULL, scale = y_scale, axis = NULL),
      color = col_enc
    )

  line_layer <- jaspGraphsNg::vl_chart() |>
    jaspGraphsNg::vl_transform(list(filter = "datum.layer_type == 'density'")) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.4, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = coef_label, scale = x_scale),
      y     = jaspGraphsNg::vl_q("y", title = NULL, scale = y_scale, axis = NULL),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("item:N", title = "Item Dropped"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = coef_label)
      )
    )

  q_layer <- jaspGraphsNg::vl_chart() |>
    jaspGraphsNg::vl_transform(list(filter = "datum.layer_type == 'quantile'")) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 1.2, opacity = 0.8, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("x", title = coef_label, scale = x_scale),
      y  = jaspGraphsNg::vl_q("y", title = NULL, scale = y_scale, axis = NULL),
      y2 = jaspGraphsNg::vl_datum(0)
    )

  inner <- jaspGraphsNg::vl_layer(area_layer, line_layer, q_layer, data = df) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = 42L)

  jaspGraphsNg::vl_facet(
    inner,
    row = jaspGraphsNg::vl_n(
      "item",
      title  = "Item Dropped",
      sort   = item_order,
      header = list(labelAngle = 0, labelAlign = "left", labelOrient = "left")
    ),
    spacing = 4L
  ) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared")
}

#' Build a Posterior Predictive Check eigenvalue errorbar + point plot.
.plot_ppc_eigenvalues <- function(obs_eig, sim_lo, sim_hi, width = 420L, height = 320L) {
  k <- length(obs_eig)
  df <- data.frame(
    number        = seq_len(k),
    eigen_value   = as.numeric(obs_eig),
    eigen_sim_low = as.numeric(sim_lo),
    eigen_sim_up  = as.numeric(sim_hi)
  )
  y_dom <- range(jaspGraphsNg::jg_pretty_breaks(
    min(0, df$eigen_value, df$eigen_sim_low, na.rm = TRUE),
    max(df$eigen_value, df$eigen_sim_up, na.rm = TRUE)
  ))
  x_title <- "Eigenvalue No."
  y_title <- "Eigenvalue"
  x_enc <- jaspGraphsNg::vl_q(
    "number",
    title = x_title,
    scale = jaspGraphsNg::vl_scale(domain = c(0.5, k + 0.5), zero = FALSE),
    axis  = jaspGraphsNg::vl_axis(values = seq_len(k), format = "d")
  )
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom, zero = FALSE)

  err <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 10), rule = list(strokeWidth = 1.6)) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
      y  = jaspGraphsNg::vl_q("eigen_sim_low", title = y_title, scale = y_scale),
      y2 = jaspGraphsNg::vl_field("eigen_sim_up")
    )
  pts <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 70, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc,
      y = jaspGraphsNg::vl_q("eigen_value", title = y_title, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("number:Q", format = "d", title = x_title),
        jaspGraphsNg::vl_tooltip("eigen_value:Q", format = ".3f", title = "Observed"),
        jaspGraphsNg::vl_tooltip("eigen_sim_low:Q", format = ".3f", title = "95% PPC Lower"),
        jaspGraphsNg::vl_tooltip("eigen_sim_up:Q", format = ".3f", title = "95% PPC Upper")
      )
    )
  jaspGraphsNg::vl_layer(err, pts) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a Bayesian Rater Agreement posterior density plot on [-1, 1] with reflected kernel & shaded HPD interval.
.plot_rater_bayesian_posterior <- function(kappa_draws, ci = TRUE, ci_level = 0.95,
                                           name = "Cohen's kappa", width = 460L, height = 300L) {
  name <- jaspNg::jasp_decode(as.character(name)[1L])
  kappa <- as.numeric(kappa_draws)
  kappa <- kappa[is.finite(kappa)]
  if (length(kappa) < 2L || all(kappa == kappa[1L])) return(NULL)

  dens <- jaspGraphsNg::jg_fft_kde(kappa, n_grid = 512L)
  if (min(dens$x) < -1 || max(dens$x) > 1) {
    x <- seq(max(-1, min(dens$x)), min(1, max(dens$x)), length.out = length(dens$x))
    kern <- stats::approxfun(dens$x, dens$y, yleft = 0, yright = 0, ties = mean)
    dens$x <- x
    dens$y <- kern(x) + kern(-2 - x) + kern(2 - x)
  }
  df <- data.frame(x = as.numeric(dens$x), y = as.numeric(dens$y))
  x_dom <- c(max(-1.0, min(df$x)), min(1.0, max(df$x)))
  y_dom <- c(0.0, max(df$y, na.rm = TRUE) * 1.05)

  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom, zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom, zero = TRUE)
  y_title <- "Density"

  layers <- list()
  if (isTRUE(ci)) {
    hpd <- .hpd_coda(kappa, prob = ci_level)
    if (all(is.finite(hpd))) {
      in_iv <- df[df$x >= hpd[1L] & df$x <= hpd[2L], , drop = FALSE]
      if (nrow(in_iv) >= 2L) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(in_iv) |>
          jaspGraphsNg::vl_mark_area(opacity = 0.35, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", title = name, scale = x_scale),
            y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale)
          )
      }
    }
  }
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = name, scale = x_scale),
      y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = name),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = y_title)
      )
    )

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
