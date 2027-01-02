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
    band_dom <- c("Upper LoA CI", "Mean Difference CI", "Lower LoA CI")
    band_df <- data.frame(
      xmin = rep(x_dom[1L], 3L),
      xmax = rep(x_dom[2L], 3L),
      ymin = c(ba$ci_lines[1L], ba$ci_lines[3L], ba$ci_lines[5L]),
      ymax = c(ba$ci_lines[2L], ba$ci_lines[4L], ba$ci_lines[6L]),
      band = c("Lower LoA CI", "Mean Difference CI", "Upper LoA CI"),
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
            sort   = band_dom,
            scale  = jaspGraphsNg::jg_discrete_color_scale(band_dom, palette_name = "colorblind"),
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

#' Build a sum-score histogram for Standard Error of Measurement using `jg_histogram()` / binned bars.
.plot_sem_histogram <- function(scores, counts, observed_scores, width = 480L, height = 320L) {
  scores <- as.numeric(scores)
  counts <- as.numeric(counts)
  obs <- as.numeric(observed_scores)
  obs <- obs[is.finite(obs)]

  if (length(scores) > 0L && length(obs) > 0L && !(all(scores == trunc(scores)) && length(scores) <= 60L)) {
    edges <- jaspGraphsNg::jg_histogram_bin_edges(obs, bin_width_type = "sturges")$edges
    return(jaspGraphsNg::jg_histogram(
      obs, breaks = edges, x_label = "Sum Score", y_label = "Counts", width = width, height = height
    ))
  }

  is_discrete_int <- length(scores) > 0L && length(obs) > 0L && all(scores == trunc(scores)) && length(scores) <= 60L
  df <- if (length(scores) == 0L || length(obs) == 0L) {
    edges <- jaspGraphsNg::jg_histogram_bin_edges(c(0, 1))$edges
    data.frame(bin_start = edges[1L], bin_end = edges[2L], count = 0)
  } else {
    data.frame(bin_start = scores - 0.25, bin_end = scores + 0.25, count = counts)
  }

  x_enc <- if (is_discrete_int) {
    x_info <- .sem_x_scale_and_axis(scores, is_irt = FALSE)
    jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = "Sum Score",
                       scale = x_info$scale, axis = x_info$axis)
  } else {
    jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = "Sum Score")
  }

  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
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

.sem_x_scale_and_axis <- function(scores, is_irt = FALSE) {
  arr <- as.numeric(scores)
  arr <- arr[is.finite(arr)]
  if (length(arr) == 0L) {
    return(list(
      scale = jaspGraphsNg::vl_scale(domain = c(-0.5, 1.5), zero = FALSE, nice = FALSE),
      axis  = jaspGraphsNg::vl_axis(values = c(0L, 1L), format = "d")
    ))
  }
  lo <- min(arr)
  hi <- max(arr)
  all_int <- all(abs(arr - round(arr)) < 1e-6)
  i_lo <- as.integer(floor(lo + 1e-6))
  i_hi <- as.integer(ceiling(hi - 1e-6))

  if (all_int || isTRUE(is_irt)) {
    lo_bound <- min(lo, as.numeric(i_lo))
    hi_bound <- max(hi, as.numeric(i_hi))
  } else {
    lo_bound <- lo
    hi_bound <- hi
  }

  span <- hi_bound - lo_bound
  pad <- if (span > 0) max(0.5, 0.04 * span) else 0.5
  x_scale <- jaspGraphsNg::vl_scale(domain = c(lo_bound - pad, hi_bound + pad), zero = FALSE, nice = FALSE)

  x_axis <- if (all_int || isTRUE(is_irt)) {
    int_span <- i_hi - i_lo
    if (int_span <= 14L) {
      jaspGraphsNg::vl_axis(values = as.list(seq.int(i_lo, i_hi)), format = "d")
    } else {
      br <- unique(as.integer(round(jaspGraphsNg::jg_pretty_breaks(i_lo, i_hi, n = 7L))))
      br <- sort(br[br >= i_lo & br <= i_hi])
      if (length(br) >= 2L) jaspGraphsNg::vl_axis(values = as.list(br), format = "d") else jaspGraphsNg::vl_axis(tickMinStep = 1L, format = "d")
    }
  } else {
    jaspGraphsNg::vl_axis()
  }

  list(scale = x_scale, axis = x_axis)
}

.sem_apply_axis_to_spec <- function(spec, x_info = NULL, y_scale = NULL) {
  if (!is.null(spec$layer)) {
    for (i in seq_along(spec$layer)) {
      enc <- spec$layer[[i]]$encoding
      if (!is.null(x_info) && !is.null(enc$x)) {
        spec$layer[[i]]$encoding$x$scale <- x_info$scale
        spec$layer[[i]]$encoding$x$axis  <- x_info$axis
      }
      if (!is.null(y_scale) && !is.null(enc$y)) {
        spec$layer[[i]]$encoding$y$scale <- y_scale
      }
    }
  }
  spec
}

.SEM_POINT_SHAPES <- c(
  "circle", "square", "triangle-up", "diamond",
  "triangle-down", "triangle-right", "triangle-left", "cross"
)

#' Build a single-method conditional SEM plot (points for CTT methods, `jg_curve_with_bands` for IRT).
.plot_sem_single <- function(scores, sem, is_irt = FALSE, width = 420L, height = 320L) {
  ok <- is.finite(scores) & is.finite(sem)
  df <- data.frame(score = as.numeric(scores[ok]), sem = as.numeric(sem[ok]))
  if (nrow(df) == 0L) df <- data.frame(score = 0, sem = 0)
  x_info <- .sem_x_scale_and_axis(df$score, is_irt = is_irt)
  if (isTRUE(is_irt)) {
    spec <- jaspGraphsNg::jg_curve_with_bands(
      df, x = "score", y = "sem", x_label = "Sum Score", y_label = "SEM",
      x_scale = x_info$scale,
      y_scale = jaspGraphsNg::vl_scale(zero = TRUE), width = width, height = height
    )
    return(.sem_apply_axis_to_spec(spec, x_info = x_info))
  }
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 60, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("score", title = "Sum Score", scale = x_info$scale, axis = x_info$axis),
      y = jaspGraphsNg::vl_q("sem", title = "SEM", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("score:Q", format = ".2f", title = "Sum Score"),
        jaspGraphsNg::vl_tooltip("sem:Q", format = ".4f", title = "SEM")
      )
    ) |>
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
  all_scores <- c(
    if (!is.null(dt_points) && nrow(dt_points) > 0L) as.numeric(dt_points$score) else numeric(0),
    if (!is.null(dt_irt) && nrow(dt_irt) > 0L) as.numeric(dt_irt$score) else numeric(0)
  )
  has_pts <- !is.null(dt_points) && nrow(dt_points) > 0L
  has_irt <- !is.null(dt_irt) && nrow(dt_irt) > 0L
  x_info <- .sem_x_scale_and_axis(all_scores, is_irt = has_irt)
  x_enc <- jaspGraphsNg::vl_q("score", title = "Sum Score", scale = x_info$scale, axis = x_info$axis)
  y_enc <- jaspGraphsNg::vl_q("sem", title = "SEM", scale = jaspGraphsNg::vl_scale(zero = TRUE))

  irt_methods <- if (has_irt) unique(as.character(dt_irt$method)) else character(0)
  shape_range <- character(length(all_methods))
  pt_i <- 1L
  for (idx in seq_along(all_methods)) {
    if (all_methods[idx] %in% irt_methods) {
      shape_range[idx] <- "stroke"
    } else {
      shape_range[idx] <- .SEM_POINT_SHAPES[((pt_i - 1L) %% length(.SEM_POINT_SHAPES)) + 1L]
      pt_i <- pt_i + 1L
    }
  }

  col_enc <- jaspGraphsNg::vl_n(
    "method",
    title  = "Method",
    sort   = all_methods,
    scale  = jaspGraphsNg::vl_scale(domain = as.list(all_methods)),
    legend = jaspGraphsNg::vl_legend(title = "Method")
  )
  shape_enc <- jaspGraphsNg::vl_n(
    "method",
    title  = "Method",
    sort   = all_methods,
    scale  = jaspGraphsNg::vl_scale(domain = as.list(all_methods), range = as.list(shape_range)),
    legend = jaspGraphsNg::vl_legend(title = "Method")
  )
  tt <- list(
    jaspGraphsNg::vl_tooltip("method:N", title = "Method"),
    jaspGraphsNg::vl_tooltip("score:Q", format = ".2f", title = "Sum Score"),
    jaspGraphsNg::vl_tooltip("sem:Q", format = ".4f", title = "SEM")
  )
  layers <- list()
  if (has_pts) {
    dp <- dt_points[is.finite(dt_points$score) & is.finite(dt_points$sem), , drop = FALSE]
    if (nrow(dp) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dp) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 60, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, shape = shape_enc, tooltip = tt)
    }
  }
  if (has_irt) {
    di <- dt_irt[is.finite(dt_irt$score) & is.finite(dt_irt$sem), , drop = FALSE]
    if (nrow(di) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(di) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, tooltip = tt)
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

#' Build sum-score CI plot (`jg_curve_with_bands` for IRT, errorbars + points for CTT, optional cutoff rule).
.plot_sem_ci <- function(scores, lower, upper, is_irt = FALSE, cutoff = NA_real_,
                         width = 420L, height = 360L) {
  scores <- as.numeric(scores)
  df_all <- data.frame(score = scores, tscore = scores, lower = as.numeric(lower), upper = as.numeric(upper))
  df_ci  <- df_all[is.finite(df_all$score) & is.finite(df_all$lower) & is.finite(df_all$upper), , drop = FALSE]
  df_pts <- df_all[is.finite(df_all$score), , drop = FALSE]

  x_title <- "Sum Score"
  y_title <- "True Score Estimate"
  x_info  <- .sem_x_scale_and_axis(df_pts$score, is_irt = is_irt)
  y_vals  <- c(df_pts$tscore, df_ci$lower, df_ci$upper, if (is.finite(cutoff)) as.numeric(cutoff))
  y_dom   <- .ba_axis_range(y_vals)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom, zero = FALSE, nice = FALSE)

  if (isTRUE(is_irt) && nrow(df_pts) > 0L) {
    spec <- jaspGraphsNg::jg_curve_with_bands(
      df_pts,
      x        = "score",
      y        = "tscore",
      ci_lower = if (nrow(df_ci) >= 2L) "lower" else NULL,
      ci_upper = if (nrow(df_ci) >= 2L) "upper" else NULL,
      hlines   = NULL,
      x_label  = x_title,
      y_label  = y_title,
      x_scale  = x_info$scale,
      y_scale  = y_scale,
      width    = width,
      height   = height
    )
    spec <- .sem_apply_axis_to_spec(spec, x_info = x_info, y_scale = y_scale)
    if (is.finite(cutoff)) {
      cut_layer <- jaspGraphsNg::vl_chart(data.frame(y = as.numeric(cutoff))) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), color = "#d55e00", strokeWidth = 1.4, clip = TRUE) |>
        jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale))
      base_layers <- if (!is.null(spec$layer)) spec$layer else list(spec)
      spec <- jaspGraphsNg::vl_layer(c(base_layers, list(cut_layer))) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    }
    return(spec)
  }

  x_enc <- jaspGraphsNg::vl_q("score", title = x_title, scale = x_info$scale, axis = x_info$axis)
  y_enc <- jaspGraphsNg::vl_q("tscore", title = y_title, scale = y_scale)
  layers <- list()
  if (nrow(df_ci) >= 1L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_ci) |>
      jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 8), rule = list(strokeWidth = 1.4)) |>
      jaspGraphsNg::vl_encode(
        x  = x_enc,
        y  = jaspGraphsNg::vl_q("lower", title = y_title, scale = y_scale),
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
  if (is.finite(cutoff)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y = as.numeric(cutoff))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), color = "#d55e00", strokeWidth = 1.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale))
  }
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a Bayesian Reliability posterior density plot via `jg_prior_and_posterior(bf10 = NULL)` / `jg_marginal_posterior()`.
.plot_reliability_posterior <- function(samples, hpd_lo, hpd_hi, label,
                                        fixed_range = FALSE, shade = NULL,
                                        prior_dens = NULL, point_est = NULL,
                                        point_label = "mean", ci_level = 0.95,
                                        width = 460L, height = 320L) {
  label <- jaspNg::jasp_decode(as.character(label)[1L])
  samp <- as.numeric(samples)
  samp <- samp[is.finite(samp)]
  if (length(samp) < 2L || jaspStatsNg::js_safe_std(samp) == 0) return(NULL)

  d <- .kde_on_range(
    samp,
    from   = if (isTRUE(fixed_range)) 0 else NULL,
    to     = if (isTRUE(fixed_range)) 1 else NULL,
    n_grid = 512L
  )
  if (is.null(d)) return(NULL)

  pt_val <- if (!is.null(point_est) && is.finite(point_est)) as.numeric(point_est)[1L] else .point_est_val(samp, point_label)
  has_cri <- is.finite(hpd_lo) && is.finite(hpd_hi)
  dat_shade <- NULL
  if (!is.null(shade) && length(shade) == 2L && all(is.finite(shade))) {
    lo <- min(shade); hi <- max(shade)
    keep <- d$x >= lo & d$x <= hi
    if (sum(keep) >= 2L) dat_shade <- data.frame(x = as.numeric(d$x[keep]), density = as.numeric(d$y[keep]))
  }

  if (!is.null(prior_dens) && length(prior_dens$x) >= 2L) {
    p_y <- stats::approx(as.numeric(prior_dens$x), as.numeric(prior_dens$y), xout = d$x, yleft = 0.0, yright = 0.0)$y
    spec <- jaspGraphsNg::jg_prior_and_posterior(
      x                  = as.numeric(d$x),
      prior_density      = pmax(0.0, as.numeric(p_y)),
      posterior_density  = as.numeric(d$y),
      bf10               = NULL,
      median             = pt_val,
      median_prefix      = point_label,
      ci_lower           = if (has_cri) as.numeric(hpd_lo) else NULL,
      ci_upper           = if (has_cri) as.numeric(hpd_hi) else NULL,
      ci_level           = ci_level,
      parameter_label    = label,
      show_pizza         = FALSE,
      show_savage_dickey = FALSE,
      show_cri           = has_cri,
      width              = width,
      height             = height
    )
    is_vc <- !is.null(spec$vconcat)
    main_layers <- if (is_vc) spec$vconcat[[2L]]$layer else spec$layer
    if (isTRUE(fixed_range)) {
      main_layers[[1L]]$encoding$x$scale <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0), zero = FALSE)
    }
    if (!is.null(dat_shade)) {
      shade_layer <- jaspGraphsNg::vl_chart(dat_shade) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.30, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = label),
          y = jaspGraphsNg::vl_q("density", title = "Density")
        )
      main_layers <- c(list(shade_layer), main_layers)
    }
    if (is_vc) spec$vconcat[[2L]]$layer <- main_layers else spec$layer <- main_layers
    return(spec)
  }

  spec <- jaspGraphsNg::jg_marginal_posterior(
    x               = as.numeric(d$x),
    density         = as.numeric(d$y),
    point_estimate  = pt_val,
    point_label     = if (identical(point_label, "median")) "Posterior median" else "Posterior mean",
    ci_lower        = if (has_cri) as.numeric(hpd_lo) else NULL,
    ci_upper        = if (has_cri) as.numeric(hpd_hi) else NULL,
    ci_level        = ci_level,
    zero_line       = FALSE,
    parameter_label = label,
    y_label         = "Density",
    x_domain        = if (isTRUE(fixed_range)) c(0.0, 1.0) else NULL,
    width           = width,
    height          = height
  )
  if (!is.null(dat_shade)) {
    x_sc <- if (isTRUE(fixed_range)) jaspGraphsNg::vl_scale(domain = c(0.0, 1.0), zero = FALSE) else jaspGraphsNg::vl_scale(zero = FALSE)
    spec$layer[[1L]] <- jaspGraphsNg::vl_chart(dat_shade) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.35, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = label, scale = x_sc),
        y = jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE))
      )
  }
  .apply_marginal_posterior_y_headroom(spec, d$y, has_ci = has_cri)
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
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom, zero = FALSE, nice = TRUE)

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

.apply_marginal_posterior_y_headroom <- function(spec, dens_y, has_ci = TRUE) {
  peak_y <- max(as.numeric(dens_y), na.rm = TRUE)
  if (!is.finite(peak_y) || peak_y <= 0) peak_y <- 1.0
  y_target <- peak_y * (if (isTRUE(has_ci)) 1.18 else 1.08)
  y_br <- jaspGraphsNg::jg_pretty_breaks(0.0, y_target, n = 5L)
  y_top <- max(y_br)
  if (y_top < y_target && length(y_br) >= 2L) y_top <- y_top + (y_br[length(y_br)] - y_br[length(y_br) - 1L])
  y_top <- max(y_top, y_target)
  y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top), zero = TRUE, nice = FALSE)
  if (!is.null(spec$layer)) {
    for (i in seq_along(spec$layer)) {
      if (!is.null(spec$layer[[i]]$encoding$y)) {
        spec$layer[[i]]$encoding$y$scale <- y_sc
      }
      if (identical(spec$layer[[i]]$mark$type, "point")) {
        spec$layer[[i]]$mark$clip <- FALSE
      }
    }
  }
  spec
}

#' Build a Bayesian Rater Agreement posterior density plot on [-1, 1] via `jg_marginal_posterior()`.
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
  sm <- jaspBayesNg::jb_summarize_posterior_draws(kappa, ci_level = ci_level, interval = "hpd")
  spec <- jaspGraphsNg::jg_marginal_posterior(
    x               = as.numeric(dens$x),
    density         = as.numeric(dens$y),
    point_estimate  = if (isTRUE(ci)) sm$mean else NULL,
    point_label     = "Posterior mean",
    ci_lower        = if (isTRUE(ci)) sm$lower else NULL,
    ci_upper        = if (isTRUE(ci)) sm$upper else NULL,
    ci_level        = ci_level,
    zero_line       = FALSE,
    parameter_label = name,
    y_label         = "Density",
    x_domain        = c(max(-1.0, min(dens$x)), min(1.0, max(dens$x))),
    width           = width,
    height          = height
  )
  .apply_marginal_posterior_y_headroom(spec, dens$y, has_ci = isTRUE(ci))
}
