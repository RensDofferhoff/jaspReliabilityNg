# Shared utilities, D11 `_end` token safety, statistical helpers, and preprocessing for `jaspReliabilityNg`.

`%||%` <- function(a, b) if (is.null(a)) b else a

.min_complete_rows <- 3L

.norm_ci <- function(v, default = 0.95) {
  v <- suppressWarnings(as.numeric(v)[1L])
  if (is.finite(v) && v > 1.0 && v <= 100.0) {
    v / 100.0
  } else if (is.finite(v) && v > 0.0 && v < 1.0) {
    v
  } else {
    default
  }
}

.fmt_ci_pct <- function(ci) {
  format(100.0 * .norm_ci(ci), digits = 3L, drop0trailing = TRUE)
}

.disp_name <- function(data, col) {
  if (is.null(col) || !nzchar(as.character(col)[1L])) return("")
  col <- as.character(col)[1L]
  out <- tryCatch(data$display_name(col), error = function(e) col)
  if (startsWith(out, "jasp_enc_hex_")) {
    dec <- tryCatch(jaspNg::decode_jasp_token(out), error = function(e) NULL)
    if (!is.null(dec) && nzchar(dec)) return(dec)
  }
  out
}

.disp_names <- function(data, cols) {
  vapply(as.character(cols), function(c) .disp_name(data, c), character(1L), USE.NAMES = FALSE)
}

.make_fn <- function(texts, prefix = "fn") {
  if (is.null(texts) || length(texts) == 0L) return(NULL)
  texts <- as.character(unlist(texts, use.names = FALSE))
  texts <- texts[!is.na(texts) & nzchar(trimws(texts))]
  if (length(texts) == 0L) return(NULL)
  lapply(seq_along(texts), function(i) {
    jaspNg::jasp_footnote(jaspNg::jasp_slug_id(paste0(prefix, "_", i)), texts[i])
  })
}

.add_section <- function(report, id, title, builder_fn) {
  sub <- jaspNg::jasp_report(output_dir = report$.default_output_dir)
  builder_fn(sub)
  if (length(sub$.nodes) > 0L) {
    report$section(jaspNg::jasp_slug_id(id), title, sub$.nodes)
  }
  invisible(NULL)
}

.odd_even_splits <- function(n) {
  split(seq_len(n), rep_len(1:2, n))
}

.num_or_null <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NULL)
  v <- suppressWarnings(as.numeric(x)[1L])
  if (is.na(v)) return(NULL)
  v
}

.int_or_null <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NULL)
  v <- suppressWarnings(as.numeric(x)[1L])
  if (!is.finite(v)) return(NULL)
  as.integer(round(v))
}

.unwrap_val <- function(x) {
  if (is.list(x) && !is.null(names(x)) && "value" %in% names(x)) x$value else x
}

.unwrap_var_vec <- function(x) {
  v <- .unwrap_val(x)
  if (is.null(v)) return(character(0))
  if (is.list(v)) {
    vals <- unlist(lapply(v, function(el) {
      u <- .unwrap_val(el)
      if (is.null(u)) character(0) else as.character(u)
    }), use.names = FALSE)
  } else {
    vals <- as.character(v)
  }
  vals[!is.na(vals) & nzchar(vals)]
}

.parse_pairs <- function(raw_pairs) {
  raw_pairs <- .unwrap_val(raw_pairs)
  if (is.null(raw_pairs) || length(raw_pairs) == 0L) return(list())
  if (is.character(raw_pairs) && length(raw_pairs) == 2L) {
    return(list(as.character(raw_pairs)))
  }
  out <- list()
  for (el in raw_pairs) {
    el <- .unwrap_val(el)
    if (is.null(el) || length(el) == 0L) next
    if (is.list(el)) {
      v1 <- if (length(el) >= 1L) as.character(.unwrap_val(el[[1L]]) %||% "")[1L] else ""
      v2 <- if (length(el) >= 2L) as.character(.unwrap_val(el[[2L]]) %||% "")[1L] else ""
      out[[length(out) + 1L]] <- c(if (is.na(v1)) "" else v1, if (is.na(v2)) "" else v2)
    } else {
      vv <- as.character(el)
      v1 <- if (length(vv) >= 1L && !is.na(vv[1L])) vv[1L] else ""
      v2 <- if (length(vv) >= 2L && !is.na(vv[2L])) vv[2L] else ""
      out[[length(out) + 1L]] <- c(v1, v2)
    }
  }
  out
}

.parse_factors <- function(raw_factors) {
  raw_factors <- .unwrap_val(raw_factors)
  if (is.null(raw_factors) || length(raw_factors) == 0L) return(list())
  out <- list()
  for (i in seq_along(raw_factors)) {
    f <- raw_factors[[i]]
    if (!is.list(f)) next
    inds <- .unwrap_var_vec(f$indicators)
    nm <- as.character(f$name %||% paste0("Factor", i))[1L]
    ttl <- as.character(f$title %||% nm)[1L]
    out[[length(out) + 1L]] <- list(
      indicators = inds,
      name       = nm,
      title      = ttl
    )
  }
  out
}

.infer_var_types <- function(vars, df, explicit_types = NULL) {
  if (!is.null(explicit_types)) {
    et <- as.character(unlist(explicit_types, use.names = FALSE))
    if (length(et) == length(vars) && all(et %in% c("scale", "ordinal", "nominal"))) {
      return(et)
    }
  }
  vapply(vars, function(v) {
    if (endsWith(v, "_ordinal") || is.ordered(df[[v]])) return("ordinal")
    if (endsWith(v, "_nominal") || is.factor(df[[v]]) || is.character(df[[v]])) return("nominal")
    "scale"
  }, character(1L), USE.NAMES = FALSE)
}

.coerce_to_numeric <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  x_char <- as.character(x)
  x_num <- suppressWarnings(as.numeric(x_char))
  if (is.factor(x) || is.ordered(x)) {
    non_miss <- !is.na(x_char) & nzchar(x_char)
    if (all(!is.na(x_num[non_miss]))) return(x_num)
    return(as.numeric(x))
  }
  x_num
}

.make_alias_map <- function(cols, data, prefix = "v") {
  cols <- unique(as.character(cols))
  safe <- paste0(prefix, seq_along(cols))
  disp <- .disp_names(data, cols)
  list(
    tokens          = cols,
    safe            = safe,
    display         = disp,
    token_to_safe   = stats::setNames(safe, cols),
    safe_to_token   = stats::setNames(cols, safe),
    safe_to_display = stats::setNames(disp, safe),
    token_to_disp   = stats::setNames(disp, cols)
  )
}

.with_optional_seed <- function(set_seed, seed, expr) {
  if (isTRUE(set_seed)) {
    jaspNg::jasp_with_seed(as.integer(seed), expr)
  } else {
    force(expr)
  }
}

# ── Shared reliability data validation & reverse scoring ──────────────────────

.check_reliability_data <- function(df, disp_names, bayes = FALSE, samples = NULL, burnin = NULL, thinning = NULL) {
  if (isTRUE(bayes)) {
    rem <- ceiling((as.numeric(samples) - as.numeric(burnin)) / as.numeric(thinning))
    if (!is.finite(rem) || rem < 2) {
      jaspNg::jasp_validation_error(
        "Too few MCMC samples will remain after the removal of the burnin samples and thinning, please increase No.samples."
      )
    }
  }
  for (j in seq_len(ncol(df))) {
    v <- df[[j]]
    if (any(is.infinite(v), na.rm = TRUE)) {
      jaspNg::jasp_validation_error(sprintf("Variable '%s' contains infinite values.", disp_names[j]))
    }
    n_ok <- sum(is.finite(v))
    if (n_ok < 3L) {
      jaspNg::jasp_validation_error(sprintf(
        "Variable '%s' has fewer than 3 valid observations (%d).", disp_names[j], n_ok
      ))
    }
    s <- stats::sd(v, na.rm = TRUE)
    if (!is.finite(s) || s == 0) {
      jaspNg::jasp_validation_error(sprintf("Variable '%s' has zero variance.", disp_names[j]))
    }
  }
  invisible(TRUE)
}

.reverse_score_df <- function(df, rev_safe_cols, bounds = NULL, safe_to_display = NULL) {
  if (length(rev_safe_cols) == 0L) return(df)
  cols <- match(rev_safe_cols, colnames(df))
  cols <- cols[!is.na(cols)]
  if (length(cols) == 0L) return(df)

  mat <- as.matrix(df)
  items <- mat[, cols, drop = FALSE]
  if (is.null(bounds)) {
    total <- apply(items, 2L, min, na.rm = TRUE) + apply(items, 2L, max, na.rm = TRUE)
  } else {
    outside <- colSums(items < bounds[1L] | items > bounds[2L], na.rm = TRUE) > 0L
    if (any(outside)) {
      bad_cols <- colnames(items)[outside]
      bad_disp <- if (!is.null(safe_to_display)) {
        vapply(bad_cols, function(c) jaspNg::jasp_safe_lookup(safe_to_display, c, c), character(1L), USE.NAMES = FALSE)
      } else {
        bad_cols
      }
      jaspNg::jasp_validation_error(sprintf(
        "The following items have values outside the fixed reverse-scoring range: %s.",
        paste(bad_disp, collapse = ", ")
      ))
    }
    total <- rep(sum(bounds), length(cols))
  }
  mat[, cols] <- sweep(-items, 2L, total, `+`)
  out <- as.data.frame(mat, stringsAsFactors = FALSE)
  colnames(out) <- colnames(df)
  out
}

.reverse_scaled_footnote <- function(rev_disp) {
  if (length(rev_disp) == 0L) return("")
  sprintf(
    ngettext(
      length(rev_disp),
      "The following item was reverse scaled: %s.",
      "The following items were reverse scaled: %s."
    ),
    paste(rev_disp, collapse = ", ")
  )
}

.check_loadings_footnote <- function(df, disp_names) {
  if (ncol(df) < 2L) return("Please enter at least 2 variables to do an analysis.")
  notes <- character(0)
  prin <- tryCatch(suppressWarnings(psych::principal(df)), error = function(e) NULL)
  if (!is.null(prin) && !is.null(prin$loadings)) {
    idx <- as.numeric(prin$loadings[, 1L]) < 0
    sidx <- sum(idx, na.rm = TRUE)
    if (sidx > 0L) {
      notes <- c(notes, sprintf(
        ngettext(
          sidx,
          "The following item correlated negatively with the scale: %s.",
          "The following items correlated negatively with the scale: %s."
        ),
        paste(disp_names[which(idx)], collapse = ", ")
      ))
    }
  }
  cr <- suppressWarnings(stats::cor(df, use = "pairwise.complete.obs"))
  if (is.matrix(cr)) {
    cr[lower.tri(cr, diag = TRUE)] <- 0
    pos <- which(round(cr, 3L) == 1, arr.ind = TRUE)
    if (nrow(pos) > 0L) {
      for (i in seq_len(nrow(pos))) {
        notes <- c(notes, sprintf(
          "Variables %s and %s correlated perfectly.",
          disp_names[pos[i, 1L]], disp_names[pos[i, 2L]]
        ))
      }
    }
  }
  paste(notes, collapse = " ")
}

.scale_scores <- function(df, method = "sumScores") {
  mat <- as.matrix(df)
  scores <- if (identical(method, "sumScores")) rowSums(mat) else rowMeans(mat)
  scores[!is.na(scores)]
}

.score_statistic <- function(df, method, fun) {
  scores <- .scale_scores(df, method)
  if (length(scores) < .min_complete_rows) return(NA_real_)
  as.numeric(fun(scores))
}

.rest_scores <- function(df, i) {
  rowSums(as.matrix(df)[, -i, drop = FALSE])
}

.incomplete_scores_footnote <- function(df) {
  n_complete <- sum(stats::complete.cases(df))
  if (n_complete == nrow(df)) return("")
  if (n_complete < .min_complete_rows) {
    return(sprintf(
      "Scale scores and rest scores need at least %d observations without missing values, but only %d of %d are complete.",
      .min_complete_rows, n_complete, nrow(df)
    ))
  }
  sprintf(
    "Scale scores and rest scores are only computed for the %d of %d observations without missing values.",
    n_complete, nrow(df)
  )
}

.is_psd_for_mvrnorm <- function(sigma, tol = 1e-6) {
  if (anyNA(sigma) || any(!is.finite(sigma))) return(FALSE)
  ev <- eigen(sigma, symmetric = TRUE, only.values = TRUE)$values
  all(ev >= -tol * abs(ev[1L]))
}

# ── Scale-invariant covariance & item-matrix helpers (1e±100 safety) ──────────

.scale_cov_mat <- function(C) {
  C <- as.matrix(C)
  d <- diag(C)
  sc <- max(abs(d[is.finite(d)]), 0)
  if (!is.finite(sc) || sc <= 0 || (sc >= 1e-6 && sc <= 1e6)) return(C)
  C / sc
}

.scale_item_matrix <- function(X) {
  mat <- as.matrix(X)
  sds <- apply(mat, 2L, function(v) stats::sd(v, na.rm = TRUE))
  sc <- max(sds[is.finite(sds)], 0)
  if (!is.finite(sc) || sc <= 0 || (sc >= 1e-3 && sc <= 1e3)) {
    return(list(X = mat, scale = 1.0))
  }
  list(X = mat / sc, scale = sc)
}

.apply_alpha_safe <- function(C) {
  Bayesrel:::applyalpha(.scale_cov_mat(C))
}

.apply_lambda2_safe <- function(C) {
  Bayesrel:::applylambda2(.scale_cov_mat(C))
}

# ── Unidimensional Frequentist analytic SEs (van der Ark, 2024) ───────────────

.se_var <- function(x, eps = 1e-16) {
  x <- stats::na.omit(as.numeric(x))
  N <- length(x)
  if (N < 2L) return(NA_real_)
  xc <- x - mean(x)
  sc <- max(abs(xc))
  if (!is.finite(sc) || sc == 0) return(NA_real_)
  s_use <- if (sc < 1e-3 || sc > 1e3) sc else 1.0
  xs <- if (s_use != 1.0) xc / s_use else xc
  d <- (xs^2 - stats::var(xs)) / (N - 1)
  V <- sum(d^2) - sum(outer(d, d)) / N
  if (!is.finite(V) || V < eps) NA_real_ else sqrt(V) * s_use * s_use
}

.se_sd <- function(x, eps = 1e-16) {
  x <- stats::na.omit(as.numeric(x))
  N <- length(x)
  if (N < 2L) return(NA_real_)
  xc <- x - mean(x)
  sc <- max(abs(xc))
  if (!is.finite(sc) || sc == 0) return(NA_real_)
  s_use <- if (sc < 1e-3 || sc > 1e3) sc else 1.0
  xs <- if (s_use != 1.0) xc / s_use else xc
  sv <- .se_var(xs, eps = eps)
  s <- stats::sd(xs)
  if (!is.finite(sv) || !is.finite(s) || s == 0) NA_real_ else (sv / (2 * s)) * s_use
}

.var_cm_parts <- function(X, eps = 1e-16) {
  X <- as.matrix(X)
  X <- X - min(X, na.rm = TRUE) + 1
  n <- as.matrix(table(apply(X, 1L, paste, collapse = ",")))
  R <- matrix(as.numeric(unlist(strsplit(dimnames(n)[[1L]], ","))), ncol = ncol(X), byrow = TRUE)
  J <- ncol(R)
  K <- length(n)
  marg <- lapply(seq_len(J), function(j) sort(unique(R[, j])))

  D <- function(x) diag(as.numeric(x), nrow = length(x), ncol = length(x))
  Rij <- function(i, j, x) {
    if (i == j) {
      tmp <- unlist(expand.grid(x[[i]]))
      matrix(rep(rep(tmp, each = length(tmp)), 2L), ncol = 2L)
    } else {
      tmp <- expand.grid(x[[i]], x[[j]])
      as.matrix(tmp[, ncol(tmp):1L, drop = FALSE])
    }
  }

  A2 <- matrix(c(1, 0, 0, 0,  1, 0, 0, 0,  0, 1, 0, 0,  -1, 0, 1, 1,  0, 0, 0, -1), 4L, 5L)
  A3 <- matrix(c(-1, 0,  1, 0,  0, 1,  0, -1), 2L, 4L)
  A4 <- matrix(c(1, -1), 1L, 2L)
  G <- matrix(NA_real_, J^2L, K)

  for (i in seq_len(J)) {
    for (j in seq_len(J)) {
      if (i <= j) {
        M2 <- NULL
        for (a in marg[[i]]) {
          for (b in marg[[j]]) {
            M2 <- rbind(M2, as.numeric(R[, i] == a & R[, j] == b))
          }
        }
        tmp <- Rij(i, j, marg)
        A1 <- t(cbind(tmp[, 1L], tmp[, 2L], tmp[, 1L] * tmp[, 2L], 1, 1))
        g1 <- log(A1 %*% M2 %*% n + eps)
        g2 <- exp(A2 %*% g1)
        A3g2 <- matrix(A3 %*% g2, nrow = 2L)
        g4 <- matrix(A3g2[1L, ] / A3g2[2L, ])
        G[(i - 1L) * J + j, ] <- g4 %*% A4 %*% D(1 / (A3 %*% g2 + eps)) %*% A3 %*% D(g2) %*% A2 %*% D(1 / (A1 %*% M2 %*% n + eps)) %*% A1 %*% M2
        if (i < j) {
          G[(j - 1L) * J + i, ] <- G[(i - 1L) * J + j, ]
        }
      }
    }
  }
  list(G = G, n = n)
}

.quad_form_vc_categorical <- function(g, X) {
  parts <- .var_cm_parts(X)
  n <- as.vector(parts$n)
  a <- as.vector(g %*% parts$G)
  an <- sum(a * n)
  sum(n * a^2) - 2 * an^2 / sum(n)
}

.quad_form_vc_wishart <- function(g, Sigma, n) {
  M <- matrix(g, ncol(Sigma), ncol(Sigma))
  sum((M + t(M)) * (Sigma %*% M %*% Sigma)) / (n - 1L)
}

.quad_form_vc <- function(g, X, scale_threshold = 10L, use = "everything") {
  g <- as.vector(g)
  levs <- vapply(as.data.frame(X), function(col) length(unique(col[!is.na(col)])), integer(1L))
  if (any(levs > scale_threshold)) {
    return(.quad_form_vc_wishart(g, stats::var(X, use = use), nrow(X)))
  }
  .quad_form_vc_categorical(g, X)
}

.se_lambda1 <- function(X, eps = 1e-16, scale_threshold = 10L) {
  X <- .scale_item_matrix(X)$X
  D <- function(x) diag(as.numeric(x), nrow = length(x), ncol = length(x))
  J <- ncol(X)
  g0 <- matrix(stats::var(X))
  e <- matrix(diag(rep(1, J)), nrow = 1L)
  u <- matrix(1, nrow = 1L, ncol = J^2L)
  A1 <- rbind(e, u, u)
  A2 <- matrix(c(1, 0, -1, 1, 0, -1), 2L, 3L)
  A3 <- matrix(c(-1, 1), nrow = 1L, ncol = 2L)
  g1 <- log(A1 %*% g0 + eps)
  g2 <- exp(A2 %*% g1)
  G1 <- D(1 / (A1 %*% g0)) %*% A1
  G2 <- D(g2) %*% A2 %*% G1
  G <- A3 %*% G2
  V <- .quad_form_vc(G, X, scale_threshold = scale_threshold)
  if (!is.finite(V) || V < 0) NA_real_ else sqrt(V)
}

.se_lambda3 <- function(X, eps = 1e-16, scale_threshold = 10L) {
  J <- ncol(X)
  (J / (J - 1)) * .se_lambda1(X, eps = eps, scale_threshold = scale_threshold)
}

.lambda2_sample <- function(X) {
  X <- .scale_item_matrix(X)$X
  J <- ncol(X)
  C <- stats::var(X)
  ((sum(C) - sum(diag(C))) + sqrt((J / (J - 1)) * (sum(C^2) - sum(diag(C^2))))) / sum(C)
}

.se_lambda2 <- function(X, eps = 1e-16, scale_threshold = 10L) {
  X <- .scale_item_matrix(X)$X
  J <- ncol(X)
  C <- stats::var(X)
  C_off <- C
  diag(C_off) <- 0
  vecC_off <- matrix(C_off, nrow = 1L)
  C2plus <- sum(C_off^2)
  Splus <- sum(C)
  C2plusX <- sqrt(J / (J - 1) * C2plus)
  e <- matrix(diag(rep(1, J)), nrow = 1L)
  u <- matrix(1, nrow = 1L, ncol = J^2L)
  G <- ((C2plusX / C2plus * vecC_off + (u - e)) - .lambda2_sample(X)) / Splus
  V <- .quad_form_vc(G, X, scale_threshold = scale_threshold)
  if (!is.finite(V) || V < 0) NA_real_ else sqrt(V)
}

.se_avg_inter_item_cor <- function(X, scale_threshold = 10L) {
  X <- .scale_item_matrix(X)$X
  J <- ncol(X)
  C <- stats::var(X)
  R <- stats::cov2cor(C)
  m <- J * (J - 1)
  dC <- diag(C)
  sqrtOuter <- sqrt(outer(dC, dC))
  Gmat <- 1 / (m * sqrtOuter)
  diag(Gmat) <- -(rowSums(R) - diag(R)) / (m * dC)
  G <- matrix(as.vector(Gmat), nrow = 1L)
  V <- .quad_form_vc(G, X, scale_threshold = scale_threshold)
  if (!is.finite(V) || V < 0) NA_real_ else sqrt(V)
}

.splithalf_cor <- function(R, splits, standardized = FALSE) {
  R <- .scale_cov_mat(R)
  R_AA <- R[splits[[1L]], splits[[1L]], drop = FALSE]
  R_BB <- R[splits[[2L]], splits[[2L]], drop = FALSE]
  R_AB <- R[splits[[1L]], splits[[2L]], drop = FALSE]
  Var_XA <- sum(R_AA)
  Var_XB <- sum(R_BB)
  Cov_XA_XB <- sum(R_AB)
  if (isTRUE(standardized)) {
    denom <- sqrt(Var_XA * Var_XB)
    if (is.na(denom) || abs(denom) < .Machine$double.eps) return(NA_real_)
    r <- Cov_XA_XB / denom
    (2 * r) / (1 + r)
  } else {
    Var_X <- Var_XA + Var_XB + 2 * Cov_XA_XB
    if (is.na(Var_X) || abs(Var_X) < .Machine$double.eps) return(NA_real_)
    4 * Cov_XA_XB / Var_X
  }
}

.se_splithalf <- function(X, splits, standardized = FALSE, scale_threshold = 10L) {
  X <- .scale_item_matrix(X)$X
  J <- ncol(X)
  C <- stats::cov(X)
  vecC <- as.vector(C)
  inA <- seq_len(J) %in% splits[[1L]]
  inB <- seq_len(J) %in% splits[[2L]]
  mAB <- as.vector(outer(inA, inB))
  mAA <- as.vector(outer(inA, inA))
  mBB <- as.vector(outer(inB, inB))
  C_AB <- sum(mAB * vecC)
  V_A  <- sum(mAA * vecC)
  V_B  <- sum(mBB * vecC)
  S    <- sum(vecC)

  if (isTRUE(standardized)) {
    sqrtVAVB <- sqrt(V_A * V_B)
    if (is.na(sqrtVAVB) || abs(sqrtVAVB) < .Machine$double.eps ||
        is.na(V_A) || abs(V_A) < .Machine$double.eps ||
        is.na(V_B) || abs(V_B) < .Machine$double.eps) {
      return(NA_real_)
    }
    r <- C_AB / sqrtVAVB
    dr <- mAB / sqrtVAVB - (r / (2 * V_A)) * mAA - (r / (2 * V_B)) * mBB
    G <- matrix((2 / (1 + r)^2) * dr, nrow = 1L)
  } else {
    if (is.na(S) || abs(S) < .Machine$double.eps) return(NA_real_)
    u <- rep(1, J^2L)
    G <- matrix(4 * (mAB * S - C_AB * u) / S^2, nrow = 1L)
  }
  V <- .quad_form_vc(G, X, scale_threshold = scale_threshold)
  if (!is.finite(V) || V < 0) NA_real_ else sqrt(V)
}

.conf_cor_z <- function(cr, n, alpha) {
  if (!is.finite(cr) || is.na(n) || n <= 3L || abs(cr) >= 1) return(c(NA_real_, NA_real_))
  zcor <- 0.5 * log((1 + cr) / (1 - cr))
  seZcor <- 1 / sqrt(n - 3)
  qq <- stats::qnorm(1 - (1 - alpha) / 2)
  zlow <- zcor - qq * seZcor
  zup <- zcor + qq * seZcor
  c((exp(2 * zlow) - 1) / (exp(2 * zlow) + 1), (exp(2 * zup) - 1) / (exp(2 * zup) + 1))
}

# ── Single-factor Omega CFA & PFA helpers ─────────────────────────────────────

.apply_omega_pfa <- function(m, loadings = FALSE) {
  m <- .scale_cov_mat(m)
  f <- try(Bayesrel:::pfaArma(m), silent = TRUE)
  if (inherits(f, "try-error")) {
    om <- NA_real_
    l_fa <- rep(NA_real_, ncol(m))
  } else {
    l_fa <- as.numeric(f$loadings)
    er_fa <- as.numeric(f$err_var)
    om <- sum(l_fa)^2 / (sum(l_fa)^2 + sum(er_fa))
    if (!is.finite(om) || om < 0 || om > 1) om <- NA_real_
    if (isTRUE(loadings)) {
      mm <- stats::cov2cor(m)
      ff <- try(Bayesrel:::pfaArma(mm), silent = TRUE)
      l_fa <- if (inherits(ff, "try-error")) rep(NA_real_, ncol(m)) else as.numeric(ff$loadings)
    }
  }
  if (isTRUE(loadings)) list(om = om, loadings = l_fa) else om
}

.omega_single_factor_syntax <- function(p) {
  vnms <- paste0("x", seq_len(p))
  lam_names <- paste0("l", seq_len(p))
  err_names <- paste0("e", seq_len(p))
  loadings <- paste(paste0(lam_names, "*", vnms), collapse = " + ")
  errors <- paste(paste0(vnms, " ~~ ", err_names, "*", vnms), collapse = "\n")
  sum_loads <- paste("loading :=", paste(lam_names, collapse = " + "))
  sum_errs <- paste("error :=", paste(err_names, collapse = " + "))
  omega <- "omega := (loading^2) / ((loading^2) + error)"
  list(
    names  = vnms,
    syntax = paste0("f1 =~ ", loadings, "\n", errors, "\n", sum_loads, "\n", sum_errs, "\n", omega, "\n")
  )
}

.omega_freq_data <- function(data, interval = 0.95, pairwise = FALSE, standardized = FALSE) {
  p <- ncol(data)
  spec <- .omega_single_factor_syntax(p)
  dat <- as.data.frame(.scale_item_matrix(data)$X)
  colnames(dat) <- spec$names

  fit <- if (isTRUE(pairwise)) {
    tryCatch(suppressWarnings(Bayesrel:::fitmodelMis(spec$syntax, dat)), error = function(e) NULL)
  } else {
    tryCatch(suppressWarnings(Bayesrel:::fitmodel(spec$syntax, dat)), error = function(e) NULL)
  }

  if (is.null(fit)) {
    return(list(
      omega = NA_real_, se = NA_real_, omega_lower = NA_real_, omega_upper = NA_real_,
      indices = NULL, loadings = NULL
    ))
  }

  if (isTRUE(standardized)) {
    params <- lavaan::standardizedsolution(fit, level = interval)
    omega <- as.numeric(params$est.std[params$lhs == "omega"])[1L]
    om_low <- as.numeric(params$ci.lower[params$lhs == "omega"])[1L]
    om_up <- as.numeric(params$ci.upper[params$lhs == "omega"])[1L]
  } else {
    params <- lavaan::parameterestimates(fit, level = interval)
    omega <- as.numeric(params$est[params$lhs == "omega"])[1L]
    om_low <- as.numeric(params$ci.lower[params$lhs == "omega"])[1L]
    om_up <- as.numeric(params$ci.upper[params$lhs == "omega"])[1L]
  }
  pp_raw <- lavaan::parameterEstimates(fit)
  se_val <- as.numeric(pp_raw[pp_raw$label == "omega", "se"])[1L]

  fit_tmp <- lavaan::fitMeasures(fit)
  indic <- as.numeric(c(
    fit_tmp["chisq"], fit_tmp["df"], fit_tmp["pvalue"],
    fit_tmp["rmsea"], fit_tmp["rmsea.ci.lower"], fit_tmp["rmsea.ci.upper"],
    fit_tmp["srmr"]
  ))
  loads <- as.numeric(lavaan::inspect(fit, what = "std")$lambda)

  list(
    omega       = omega,
    se          = se_val,
    omega_lower = om_low,
    omega_upper = om_up,
    indices     = indic,
    loadings    = loads
  )
}

.fit_model_cov <- function(mod, sample_cov, sample_nobs = 500L, missing = "listwise") {
  tryCatch(
    suppressWarnings(lavaan::cfa(mod, sample.cov = sample_cov, sample.nobs = sample_nobs, std.lv = TRUE, missing = missing)),
    error = function(e) NULL,
    warning = function(w) NULL
  )
}

.apply_omega_cov <- function(cc, missing = "listwise") {
  cc <- .scale_cov_mat(cc)
  p <- ncol(cc)
  spec <- .omega_single_factor_syntax(p)
  rownames(cc) <- spec$names
  colnames(cc) <- spec$names
  fit <- .fit_model_cov(spec$syntax, sample_cov = cc, sample_nobs = 500L, missing = missing)
  if (is.null(fit)) return(NA_real_)
  params <- lavaan::parameterestimates(fit)
  as.numeric(params$est[params$lhs == "omega"])[1L]
}

# ── Bayesian single-factor & multidimensional math helpers ────────────────────

.standardize_factor_loadings <- function(loadings, residual_variances) {
  loadings / sqrt(loadings^2 + residual_variances)
}

.std_factor_loads_arr <- function(ll, ee) {
  ds <- dim(ll)
  out <- ll
  for (i in seq_len(ds[1L])) {
    for (j in seq_len(ds[2L])) {
      out[i, j, ] <- .standardize_factor_loadings(ll[i, j, ], ee[i, j, ])
    }
  }
  out
}

.omega_on_array <- function(ll, ee) {
  ds <- dim(ll)
  out <- matrix(0, ds[1L], ds[2L])
  for (i in seq_len(ds[1L])) {
    for (j in seq_len(ds[2L])) {
      out[i, j] <- Bayesrel:::omegaBasic(ll[i, j, ], ee[i, j, ])
    }
  }
  out
}

.impl_covs_arr <- function(ll, ee, pp) {
  ds <- dim(ll)
  out <- array(0, c(ds[1L], ds[2L], ds[3L], ds[3L]))
  for (i in seq_len(ds[1L])) {
    for (j in seq_len(ds[2L])) {
      out[i, j, , ] <- ll[i, j, ] %*% t(pp[i, j]) %*% t(ll[i, j, ]) + diag(ee[i, j, ])
    }
  }
  out
}

.srmr_calc <- function(cdat, impl) {
  nvar <- ncol(cdat)
  e <- (nvar * (nvar + 1)) / 2
  sqrt_d <- 1 / sqrt(diag(cdat))
  D <- diag(sqrt_d, ncol = length(sqrt_d))
  R <- D %*% (cdat - impl) %*% D
  sqrt(sum(R[lower.tri(R, diag = TRUE)]^2) / e)
}

.dmultinorm <- function(x, varcov, mm = 0) {
  d <- ncol(varcov)
  X <- t(x - mm)
  varcov <- (varcov + t(varcov)) / 2
  u <- chol(varcov, pivot = FALSE)
  inv <- chol2inv(u)
  logdet <- 2 * sum(log(diag(u)))
  Q <- colSums((inv %*% X) * X)
  Q <- Q[!is.na(Q)]
  as.vector(Q + d * logb(2 * pi) + logdet) / (-2)
}

.lr_blav <- function(data, cmat, basell) {
  tmpll <- .dmultinorm(data, cmat)
  2 * (basell - sum(tmpll))
}

.brmsea_calc <- function(chisq, p, pD, n) {
  dChisq <- chisq - p
  dChisq[dChisq < 0] <- 0
  sqrt(dChisq / ((p - pD) * n))
}

.point_est_val <- function(x, method = "mean") {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  if (identical(method, "median")) stats::median(x) else mean(x)
}

.hpd_coda <- function(x, prob = 0.95) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(c(NA_real_, NA_real_))
  iv <- coda::HPDinterval(coda::mcmc(x), prob = prob)
  c(as.numeric(iv[1L, "lower"]), as.numeric(iv[1L, "upper"]))
}

.rhat_chains <- function(chains, autoburnin = FALSE) {
  # chains is [n_chains x n_iter]
  mcmc_list <- coda::as.mcmc.list(lapply(seq_len(nrow(chains)), function(i) coda::mcmc(chains[i, ])))
  tryCatch(
    as.numeric(coda::gelman.diag(mcmc_list, autoburnin = autoburnin)$psrf[1L, 1L]),
    error = function(e) NA_real_
  )
}

.ess_chains <- function(chains) {
  tryCatch(
    as.numeric(sum(coda::effectiveSize(t(chains)))),
    error = function(e) NA_real_
  )
}

.get_approx_density <- function(x) {
  d <- stats::density(x, n = 2^12)
  f <- stats::approxfun(d$x, d$y, yleft = 0, yright = 0)
  cc <- stats::integrate(f, 0, 1)$value
  function(z) f(z) / cc
}

.kld_statistic <- function(x, y) {
  xdf <- .get_approx_density(x)
  ydf <- .get_approx_density(y)
  xx <- seq(0, 1, length.out = 1e4)
  LaplacesDemon::KLD(xdf(xx), ydf(xx))$sum.KLD.py.px
}

.ks_statistic <- function(x, y) {
  as.numeric(suppressWarnings(stats::ks.test(x, y)$statistic))
}

# ── Shared Rater Agreement helpers (level ordering, transpose, Krippendorff) ──

.rater_is_discrete <- function(dataset) {
  vapply(dataset, function(x) is.factor(x) || is.character(x), logical(1L))
}

.rater_restrict_order <- function(edges, levels) {
  successors <- split(edges[, 2L], edges[, 1L])
  do.call(rbind, lapply(levels, function(level) {
    seen <- character()
    pending <- successors[[level]]
    while (length(pending) > 0L) {
      seen <- union(seen, pending)
      pending <- setdiff(unlist(successors[pending], use.names = FALSE), seen)
    }
    targets <- intersect(seen, levels)
    if (length(targets) > 0L) cbind(level, targets) else NULL
  }))
}

.rater_union_levels <- function(dataset, relevant_levels = NULL) {
  is_factor_col <- vapply(dataset, is.factor, logical(1L))
  level_sets <- lapply(dataset, function(x) {
    if (is.factor(x)) jaspNg::jasp_factor_levels(x, observed_only = FALSE)
    else unique(as.character(x[!is.na(x)]))
  })
  u <- unique(unlist(level_sets, use.names = FALSE))
  restrict <- !is.null(relevant_levels) && !setequal(u, relevant_levels)
  if (restrict) u <- intersect(u, relevant_levels)

  if (!any(is_factor_col) && !anyNA(suppressWarnings(as.numeric(u)))) {
    return(list(levels = u[order(as.numeric(u))], ordered = TRUE))
  }

  edges <- do.call(rbind, lapply(seq_along(level_sets), function(i) {
    lv <- level_sets[[i]]
    if (!is_factor_col[i] && !anyNA(suppressWarnings(as.numeric(lv)))) {
      lv <- lv[order(as.numeric(lv))]
    }
    if (length(lv) < 2L) NULL else cbind(lv[-length(lv)], lv[-1L])
  }))
  edges <- unique(edges)
  if (restrict && !is.null(edges)) {
    edges <- .rater_restrict_order(edges, u)
  }

  in_degree <- stats::setNames(integer(length(u)), u)
  if (!is.null(edges)) {
    for (i in seq_len(nrow(edges))) {
      in_degree[edges[i, 2L]] <- in_degree[edges[i, 2L]] + 1L
    }
  }

  merged <- character(0)
  remaining <- u
  ordered_ok <- TRUE
  while (length(remaining) > 0L) {
    zero <- remaining[in_degree[remaining] == 0L]
    if (length(zero) == 0L) {
      ordered_ok <- FALSE
      break
    }
    if (length(zero) > 1L) ordered_ok <- FALSE
    merged <- c(merged, zero[1L])
    remaining <- setdiff(remaining, zero[1L])
    if (!is.null(edges)) {
      succ <- edges[edges[, 1L] == zero[1L], 2L]
      in_degree[succ] <- in_degree[succ] - 1L
    }
  }

  ordered_ok <- ordered_ok && !isTRUE(attr(dataset, "levelOrderAmbiguous"))
  if (!ordered_ok) return(list(levels = u, ordered = FALSE))
  list(levels = merged, ordered = TRUE)
}

.rater_union_codes <- function(dataset, all_levels = .rater_union_levels(dataset)$levels) {
  mat <- vapply(dataset, function(x) as.numeric(factor(as.character(x), levels = all_levels)),
                numeric(nrow(dataset)))
  matrix(mat, nrow = nrow(dataset), dimnames = list(NULL, colnames(dataset)))
}

.rater_ambiguous_order_msg <- function(coef_label) {
  sprintf(
    "%s requires a common ordinal scale, but the declared category orders of the raters are contradictory or do not determine a unique order. Ensure all raters use the same ordered categories.",
    coef_label
  )
}

.kripp_alpha_ordinal_levels <- function(dataset, pairable_data = dataset) {
  obs <- unique(unlist(lapply(pairable_data, as.character), use.names = FALSE))
  .rater_union_levels(dataset, relevant_levels = as.character(obs[!is.na(obs)]))
}

.rater_handle_data <- function(dataset, data_structure = "ratersInColumns", alpha_ordinal = FALSE) {
  if (identical(data_structure, "ratersInColumns")) {
    return(dataset)
  }
  is_disc <- .rater_is_discrete(dataset)
  if (any(is_disc) && !all(is_disc)) {
    jaspNg::jasp_validation_error(
      "With raters in rows, all subject/item columns must have the same measurement type. The data mix categorical and continuous columns; change the column types so they match."
    )
  }
  if (any(is_disc)) {
    u_lvls <- .rater_union_levels(dataset)
    all_lvls <- u_lvls$levels
    t_codes <- t(.rater_union_codes(dataset, all_lvls))
    ambiguous <- !u_lvls$ordered
    alpha_ord_lvls <- NULL
    if (isTRUE(alpha_ordinal)) {
      pairable <- colSums(!is.na(dataset)) >= 2L
      alpha_ord_lvls <- .kripp_alpha_ordinal_levels(dataset, dataset[, pairable, drop = FALSE])
    }
    out <- as.data.frame(lapply(seq_len(ncol(t_codes)), function(j) {
      factor(all_lvls[t_codes[, j]], levels = all_lvls)
    }), stringsAsFactors = FALSE)
    if (ambiguous) attr(out, "levelOrderAmbiguous") <- TRUE
    attr(out, "alphaOrdinalLevels") <- alpha_ord_lvls
  } else {
    out <- as.data.frame(t(as.matrix(dataset)), stringsAsFactors = FALSE)
  }
  colnames(out) <- paste0("Rater", seq_len(ncol(out)))
  out
}

.kendall_w_ratings <- function(dataset) {
  cols <- lapply(dataset, function(x) {
    if (is.factor(x)) as.numeric(x)
    else if (is.character(x)) suppressWarnings(as.numeric(x))
    else as.numeric(x)
  })
  mat <- do.call(cbind, cols)
  colnames(mat) <- colnames(dataset)
  mat[stats::complete.cases(mat), , drop = FALSE]
}

.kripp_alpha_ratings <- function(dataset, method) {
  if (!any(.rater_is_discrete(dataset))) return(as.matrix(dataset))
  if (method %in% c("interval", "ratio")) {
    cols <- lapply(dataset, function(x) suppressWarnings(as.numeric(as.character(x))))
    mat <- do.call(cbind, cols)
    colnames(mat) <- colnames(dataset)
    return(mat)
  }
  .rater_union_codes(dataset)
}

.kripp_alpha_prepare <- function(dataset, method) {
  if (ncol(dataset) < 2L) {
    return(list(error = "Krippendorff's alpha requires at least 2 raters/measurements."))
  }
  dataset <- dataset[rowSums(!is.na(dataset)) >= 2L, , drop = FALSE]
  if (nrow(dataset) == 0L) {
    return(list(error = "Krippendorff's alpha cannot be computed: no subject/item was rated by at least 2 raters (no pairable observations)."))
  }
  if (identical(method, "ordinal") && any(.rater_is_discrete(dataset))) {
    ord_lvls <- attr(dataset, "alphaOrdinalLevels")
    if (is.null(ord_lvls)) ord_lvls <- .kripp_alpha_ordinal_levels(dataset)
    if (!isTRUE(ord_lvls$ordered)) {
      return(list(error = .rater_ambiguous_order_msg("Krippendorff's alpha with the ordinal method")))
    }
    ratings <- .rater_union_codes(dataset, ord_lvls$levels)
  } else {
    ratings <- .kripp_alpha_ratings(dataset, method)
  }
  if (method %in% c("interval", "ratio") && any(is.na(ratings) & !is.na(as.matrix(dataset)))) {
    return(list(error = "Krippendorff's alpha with an interval or ratio method requires numeric ratings. Use the nominal or ordinal method, or recode the data."))
  }
  if (identical(method, "ratio") && any(ratings < 0, na.rm = TRUE)) {
    return(list(error = "Krippendorff's alpha with the ratio method requires non-negative ratings."))
  }
  if (any(is.infinite(ratings), na.rm = TRUE)) {
    return(list(error = "Krippendorff's alpha cannot be computed: the data contain infinite values."))
  }
  if (length(unique(ratings[!is.na(ratings)])) < 2L) {
    return(list(error = "Krippendorff's alpha is not estimable: the pairable ratings do not vary."))
  }
  list(ratings = ratings)
}

.kripp_alpha_estimate <- function(raters_by_item, method) {
  fit <- irr::kripp.alpha(raters_by_item, method)
  n_ratings <- sum(!is.na(raters_by_item))
  coincidence_total <- fit$nmatchval
  if (is.na(coincidence_total) || coincidence_total == n_ratings) {
    return(as.numeric(fit$value))
  }
  as.numeric(1 - (1 - fit$value) * ((n_ratings - 1) / n_ratings) /
               ((coincidence_total - 1) / coincidence_total))
}

# ── Shared Multidimensional factor model helpers ──────────────────────────────

.multidim_get_items <- function(factors) {
  items <- unlist(lapply(factors, function(f) f$indicators), use.names = FALSE)
  unique(items[!is.na(items) & nzchar(items)])
}

.multidim_factor_sizes <- function(factors) {
  sizes <- vapply(factors, function(f) length(f$indicators), integer(1L))
  sizes[sizes > 0L]
}

.multidim_ready <- function(factors) {
  sizes <- .multidim_factor_sizes(factors)
  length(sizes) >= 2L && all(sizes >= 2L)
}

.multidim_has_cross_loadings <- function(factors) {
  items <- unlist(lapply(factors, function(f) f$indicators), use.names = FALSE)
  anyDuplicated(items) > 0L
}

.multidim_bifactor_error <- function(factors, model_type, bayesian = TRUE) {
  if (!identical(model_type, "biFactor")) return(NULL)
  sizes <- .multidim_factor_sizes(factors)
  if (any(sizes < 3L)) {
    return("The bi-factor model requires at least three items per group factor. Add items to the group or select the second-order or correlated-factors model.")
  }
  if (isTRUE(bayesian) && length(sizes) == 2L && all(sizes == 3L)) {
    return("The bi-factor model with two group factors requires at least four items in one of the groups. Add an item or select another model.")
  }
  NULL
}

.multidim_general_unidentified <- function(factors, model_type) {
  identical(model_type, "secondOrder") && length(.multidim_factor_sizes(factors)) < 3L
}

.multidim_has_omega_h <- function(model_type) {
  !identical(model_type, "correlated")
}

.multidim_omega_h_estimable <- function(factors, model_type) {
  .multidim_has_omega_h(model_type) && !.multidim_general_unidentified(factors, model_type)
}

.multidim_build_syntax <- function(factors, token_to_safe) {
  lines <- character(0)
  fi <- 0L
  for (f in factors) {
    inds <- f$indicators
    if (length(inds) == 0L) next
    fi <- fi + 1L
    safe_inds <- vapply(inds, function(tok) jaspNg::jasp_safe_lookup(token_to_safe, tok, tok),
                        character(1L), USE.NAMES = FALSE)
    lines <- c(lines, sprintf("f%d =~ %s", fi, paste(safe_inds, collapse = " + ")))
  }
  paste(lines, collapse = "\n")
}

.multidim_factor_titles <- function(factors) {
  keep <- vapply(factors, function(f) length(f$indicators) > 0L, logical(1L))
  vapply(factors[keep], function(f) as.character(f$title %||% f$name)[1L], character(1L))
}
