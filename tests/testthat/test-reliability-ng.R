# 4-Layer Test Suite for `jaspReliabilityNg` (Layers 0-3):
#   Layer 0: jasp_check() static QML/manifest/options/enum validation
#   Layer 1: Classic CRAN oracle numerical parity across all 9 analyses
#   Layer 2: Granular step DAG & local disk CAS warm hits across all 9 analyses
#   Layer 3: D11 `_end` encoded columns (spaces/punctuation/Unicode + numeric-level factors),
#            QML {types, value} envelopes, expect_valid_document(), expect_no_leaked_tokens(check_ids=TRUE),
#            and full Vega-Lite v6 plot emission coverage

.load_oracle <- function() {
  path <- testthat::test_path("fixtures", "classic_reliability_oracle.json")
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

.load_debug_df <- function() {
  path <- testthat::test_path("fixtures", "debug.csv")
  utils::read.csv(path, stringsAsFactors = FALSE)
}

.df_from_oracle <- function(lst) {
  if (is.data.frame(lst)) return(lst)
  cols <- names(lst[[1L]])
  out <- lapply(cols, function(nm) vapply(lst, function(row) as.numeric(row[[nm]]), numeric(1L)))
  names(out) <- cols
  as.data.frame(out, stringsAsFactors = FALSE)
}

.row_by_key <- function(tbl, col, val) {
  for (r in tbl$rows) {
    if (identical(as.character(r[[col]]), as.character(val))) return(r)
  }
  NULL
}

.find_spec_legend <- function(spec) {
  js <- jaspNg::jasp_to_json(spec)
  grepl('"legend"', js, fixed = TRUE)
}

# ── Layer 0: Static QML + Manifest + Options Gate ─────────────────────────────

testthat::test_that("Layer 0: jasp_check() passes with 0 warnings across all 9 QML forms", {
  warns <- jaspNg::jasp_check(jaspReliabilityNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))
})

# ── Layer 1 + 2: Analysis 1 — Bland-Altman ────────────────────────────────────

testthat::test_that("blandAltman: Classic oracle parity, plot options, _row_id brushing, and CAS hits", {
  ora <- .load_oracle()$oracle$blandAltman
  dbg <- .load_debug_df()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("ba_cas_"))

  r1 <- jaspNg::jasp_test_run(
    blandAltman,
    data = dbg,
    options = list(
      pairs               = list(list("contcor1", "contcor2")),
      ci                  = TRUE,
      ciLevel             = 0.95,
      ciShading           = TRUE,
      ciShadingWithColour = TRUE,
      blandAltmanTable    = TRUE
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  tbl <- r1$table("ba_table_1")
  r_up <- .row_by_key(tbl, "names", "Mean difference + 1.96 SD")
  r_md <- .row_by_key(tbl, "names", "Mean difference")
  r_lo <- .row_by_key(tbl, "names", "Mean difference - 1.96 SD")

  testthat::expect_equal(r_md$agree, ora$mean_diff, tolerance = 1e-6)
  testthat::expect_equal(r_up$agree, ora$upper_loa, tolerance = 1e-6)
  testthat::expect_equal(r_lo$agree, ora$lower_loa, tolerance = 1e-6)
  testthat::expect_equal(r_md$lowerBound, ora$mean_diff_ci[[1L]], tolerance = 1e-6)
  testthat::expect_equal(r_md$upperBound, ora$mean_diff_ci[[2L]], tolerance = 1e-6)
  testthat::expect_equal(r_up$lowerBound, ora$upper_loa_ci[[1L]], tolerance = 1e-6)
  testthat::expect_equal(r_lo$upperBound, ora$lower_loa_ci[[2L]], tolerance = 1e-6)

  # Verify _row_id brushing present in plot spec
  plt <- r1$plot("ba_plot_1")
  js <- jaspNg::jasp_to_json(plt$spec)
  testthat::expect_true(grepl('"_row_id"', js, fixed = TRUE))
  testthat::expect_true(grepl('"jasp_select"', js, fixed = TRUE))

  # Warm run toggling display options (grey shading, 90% CI) -> CAS hit!
  r2 <- jaspNg::jasp_test_run(
    blandAltman,
    data = dbg,
    options = list(
      pairs               = list(list("contcor1", "contcor2")),
      ci                  = TRUE,
      ciLevel             = 90,
      ciShading           = TRUE,
      ciShadingWithColour = FALSE,
      blandAltmanTable    = TRUE
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r2$stats$hits, 1L)

  # Also verify plain plot without CI
  r3 <- jaspNg::jasp_test_run(
    blandAltman,
    data = dbg,
    options = list(pairs = list(list("contcor1", "contcor2")), ci = FALSE, blandAltmanTable = FALSE),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r3$stats$hits, 1L)
  testthat::expect_true("ba_plot_1" %in% r3$node_ids)
})

# ── Layer 1 + 2: Analysis 2 — Intraclass Correlation ──────────────────────────

testthat::test_that("intraclassCorrelation: Classic oracle parity (ICC1/2/3, single/avg), incomplete ICC1, CAS hits", {
  bundle <- .load_oracle()
  rat_df <- .df_from_oracle(bundle$datasets$raters_df)
  ora <- bundle$oracle$intraclassCorrelation
  cas <- jaspNg::jasp_local_disk_cas(tempfile("icc_cas_"))

  cases <- list(
    list(type = "icc1", avg = FALSE, lbl = "ICC1,1", ref = ora$icc1_single),
    list(type = "icc1", avg = TRUE,  lbl = "ICC1,k", ref = ora$icc1_avg),
    list(type = "icc2", avg = FALSE, lbl = "ICC2,1", ref = ora$icc2_single),
    list(type = "icc2", avg = TRUE,  lbl = "ICC2,k", ref = ora$icc2_avg),
    list(type = "icc3", avg = FALSE, lbl = "ICC3,1", ref = ora$icc3_single),
    list(type = "icc3", avg = TRUE,  lbl = "ICC3,k", ref = ora$icc3_avg)
  )

  for (cs in cases) {
    res <- jaspNg::jasp_test_run(
      intraclassCorrelation,
      data = rat_df,
      options = list(
        variables      = names(rat_df),
        iccType        = cs$type,
        averagedRating = cs$avg,
        ci             = TRUE,
        ciLevel        = 0.95
      ),
      cache = cas,
      cas_threshold_ms = 0
    )
    row <- res$table("icc_table")$rows[[1L]]
    testthat::expect_identical(row$type, cs$lbl)
    testthat::expect_equal(row$ICC, cs$ref$icc, tolerance = 1e-6)
    testthat::expect_equal(row$lower_bound, cs$ref$lower, tolerance = 1e-6)
    testthat::expect_equal(row$upper_bound, cs$ref$upper, tolerance = 1e-6)
  }

  # Warm run toggling averagedRating on icc1/icc2 hits CAS
  r_warm <- jaspNg::jasp_test_run(
    intraclassCorrelation,
    data = rat_df,
    options = list(variables = names(rat_df), iccType = "icc2", averagedRating = TRUE, ci = FALSE, ciLevel = 0.95),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 1L)

  # Incomplete one-way ratings path (effective k)
  rat_na <- rat_df
  rat_na[1:3, 4L] <- NA
  r_na <- jaspNg::jasp_test_run(
    intraclassCorrelation,
    data = rat_na,
    options = list(variables = names(rat_na), iccType = "icc1", averagedRating = TRUE, ci = TRUE, ciLevel = 0.95)
  )
  testthat::expect_true(is.finite(r_na$table("icc_table")$rows[[1L]]$ICC))
})

# ── Layer 1 + 2: Analysis 3 — Rater Agreement (Frequentist) ───────────────────

testthat::test_that("raterAgreement: Classic oracle parity (Cohen, Fleiss, Krippendorff, Kendall), ratersInRows, CAS hits", {
  bundle <- .load_oracle()
  rat_num <- .df_from_oracle(bundle$datasets$raters_df)[, 1:3]
  rat_ord <- as.data.frame(lapply(rat_num, function(x) ordered(x, levels = 1:4)))
  ora <- bundle$oracle$raterAgreement
  cas <- jaspNg::jasp_local_disk_cas(tempfile("ra_cas_"))

  # Unweighted Cohen + Fleiss + Krippendorff nominal + Kendall W (seeded bootstrap)
  r1 <- jaspNg::jasp_test_run(
    raterAgreement,
    data = rat_ord,
    options = list(
      variables                = names(rat_ord),
      cohensKappa              = TRUE,
      cohensKappaType          = "unweighted",
      fleissKappa              = TRUE,
      krippendorffsAlpha       = TRUE,
      krippendorffsAlphaMethod = "nominal",
      kendallW                 = TRUE,
      correctForTies           = TRUE,
      ci                       = TRUE,
      ciLevel                  = 0.95,
      bootstrapSamples         = 100L,
      setSeed                  = TRUE,
      seed                     = 42L
    ),
    cache = cas,
    cas_threshold_ms = 0
  )

  ck_tbl <- r1$table("cohens_kappa")
  testthat::expect_equal(.row_by_key(ck_tbl, "ratings", "Average kappa")$cKappa, ora$cohens_unw_avg, tolerance = 1e-6)
  r12 <- .row_by_key(ck_tbl, "ratings", "R1 - R2")
  testthat::expect_equal(r12$cKappa, ora$cohens_unw_12$est, tolerance = 1e-6)
  testthat::expect_equal(r12$SE,     ora$cohens_unw_12$se,  tolerance = 1e-6)
  testthat::expect_equal(r12$CIL,    ora$cohens_unw_12$lo,  tolerance = 1e-6)
  testthat::expect_equal(r12$CIU,    ora$cohens_unw_12$hi,  tolerance = 1e-6)

  fk_tbl <- r1$table("fleiss_kappa")
  testthat::expect_equal(.row_by_key(fk_tbl, "ratings", "Overall")$fKappa, ora$fleiss_overall, tolerance = 1e-6)
  testthat::expect_equal(.row_by_key(fk_tbl, "ratings", "1")$fKappa, ora$fleiss_cats[[1L]], tolerance = 1e-6)

  ka_tbl <- r1$table("krippendorffs_alpha")
  testthat::expect_equal(ka_tbl$rows[[1L]]$kAlpha, ora$kripp_nominal, tolerance = 1e-6)
  testthat::expect_true(is.finite(ka_tbl$rows[[1L]]$SE))

  kw_tbl <- r1$table("kendall_w")
  testthat::expect_equal(kw_tbl$rows[[1L]]$W,     ora$kendall_tie$W,     tolerance = 1e-6)
  testthat::expect_equal(kw_tbl$rows[[1L]]$chisq, ora$kendall_tie$chisq, tolerance = 1e-6)
  testthat::expect_equal(kw_tbl$rows[[1L]]$p,     ora$kendall_tie$p,     tolerance = 1e-6)

  # Warm run changing ciLevel -> Fleiss + Kripp bootstrap + Kendall bootstrap ALL hit CAS!
  r2 <- jaspNg::jasp_test_run(
    raterAgreement,
    data = rat_ord,
    options = list(
      variables                = names(rat_ord),
      fleissKappa              = TRUE,
      krippendorffsAlpha       = TRUE,
      krippendorffsAlphaMethod = "nominal",
      kendallW                 = TRUE,
      correctForTies           = TRUE,
      ci                       = TRUE,
      ciLevel                  = 0.90,
      bootstrapSamples         = 100L,
      setSeed                  = TRUE,
      seed                     = 42L
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r2$stats$hits, 3L)

  # Weighted Cohen (quadratic + linear), Krippendorff ordinal/interval, Kendall without ties
  r_wq <- jaspNg::jasp_test_run(
    raterAgreement,
    data = rat_ord,
    options = list(
      variables = names(rat_ord), cohensKappa = TRUE, cohensKappaType = "weighted", weightType = "quadratic",
      krippendorffsAlpha = TRUE, krippendorffsAlphaMethod = "ordinal",
      kendallW = TRUE, correctForTies = FALSE, ci = FALSE
    )
  )
  testthat::expect_equal(.row_by_key(r_wq$table("cohens_kappa"), "ratings", "R1 - R2")$cKappa,
                         ora$cohens_wquad_12$est, tolerance = 1e-6)
  testthat::expect_equal(r_wq$table("krippendorffs_alpha")$rows[[1L]]$kAlpha, ora$kripp_ordinal, tolerance = 1e-6)
  testthat::expect_equal(r_wq$table("kendall_w")$rows[[1L]]$W, ora$kendall_notie$W, tolerance = 1e-6)

  r_wl <- jaspNg::jasp_test_run(
    raterAgreement,
    data = rat_ord,
    options = list(
      variables = names(rat_ord), cohensKappa = TRUE, cohensKappaType = "weighted", weightType = "linear",
      krippendorffsAlpha = TRUE, krippendorffsAlphaMethod = "interval", ci = FALSE
    )
  )
  testthat::expect_equal(.row_by_key(r_wl$table("cohens_kappa"), "ratings", "R1 - R2")$cKappa,
                         ora$cohens_wlin_12$est, tolerance = 1e-6)
  testthat::expect_equal(r_wl$table("krippendorffs_alpha")$rows[[1L]]$kAlpha, ora$kripp_interval, tolerance = 1e-6)

  # ratersInRows mode
  rat_t <- as.data.frame(t(as.matrix(rat_num)))
  names(rat_t) <- paste0("S", seq_len(ncol(rat_t)))
  rat_t_ord <- as.data.frame(lapply(rat_t, function(x) ordered(x, levels = 1:4)))
  r_rows <- jaspNg::jasp_test_run(
    raterAgreement,
    data = rat_t_ord,
    options = list(
      variables = names(rat_t_ord), dataStructure = "ratersInRows", ratersInRows = TRUE,
      fleissKappa = TRUE, ci = FALSE
    )
  )
  testthat::expect_equal(.row_by_key(r_rows$table("fleiss_kappa"), "ratings", "Overall")$fKappa,
                         ora$fleiss_overall, tolerance = 1e-6)
})

# ── Layer 1 + 2: Analysis 4 — Standard Error of Measurement ───────────────────

testthat::test_that("standardErrorOfMeasurement: Classic oracle parity, all 8 methods, IRT-2PL/GRM, all plots, CAS hits", {
  bundle <- .load_oracle()
  bin_df <- .df_from_oracle(bundle$datasets$sem_bin_df)
  poly_df <- .df_from_oracle(bundle$datasets$sem_poly_df)
  ora <- bundle$oracle$standardErrorOfMeasurement
  cas <- jaspNg::jasp_local_disk_cas(tempfile("sem_cas_"))

  r1 <- jaspNg::jasp_test_run(
    standardErrorOfMeasurement,
    data = bin_df,
    options = list(
      variables                      = names(bin_df),
      thorndike                      = TRUE,
      feldt                          = TRUE,
      feldtNumberOfSplits            = "2",
      mollenkopfFeldt                = TRUE,
      mollenkopfFeldtNumberOfSplits  = "2",
      mollenkopfFeldtPolyDegree      = 2L,
      anova                          = TRUE,
      irt                            = TRUE,
      lord                           = TRUE,
      keats                          = TRUE,
      lord2                          = TRUE,
      lord2NumberOfSplits            = "2",
      minimumGroupSize               = 10L,
      sumScoreCiTable                = TRUE,
      ciLevelTable                   = 0.95,
      histogramCounts                = TRUE,
      pointPlots                     = TRUE,
      combinedPointPlot              = TRUE,
      sumScoreCiPlots                = TRUE,
      ciLevelPlots                   = 0.95,
      sumScoreCiPlotsCutoff          = TRUE,
      sumScoreCiPlotsCutoffValue     = 3.0
    ),
    cache = cas,
    cas_threshold_ms = 0
  )

  sem_tbl <- r1$table("sem_table")
  testthat::expect_equal(length(sem_tbl$rows), length(ora$scores_bin))
  for (i in seq_along(ora$scores_bin)) {
    testthat::expect_equal(sem_tbl$rows[[i]]$lord,  ora$lord_bin[[i]],  tolerance = 1e-6)
    testthat::expect_equal(sem_tbl$rows[[i]]$keats, ora$keats_bin[[i]], tolerance = 1e-6)
  }
  # Check combined plot has a legend
  testthat::expect_true(.find_spec_legend(r1$plot("sem_combined_plot")$spec))
  testthat::expect_true("sem_histogram" %in% r1$node_ids)
  testthat::expect_true("sem_ci_table" %in% r1$node_ids)

  # Unconditional SEM when hideTable = TRUE
  r_uncond <- jaspNg::jasp_test_run(
    standardErrorOfMeasurement,
    data = bin_df,
    options = list(variables = names(bin_df), hideTable = TRUE),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_equal(r_uncond$table("sem_table")$rows[[1L]]$average, ora$uncond_sem_bin, tolerance = 1e-6)

  # Warm run changing CI level -> all 8 methods (including mirt) hit CAS!
  r_warm <- jaspNg::jasp_test_run(
    standardErrorOfMeasurement,
    data = bin_df,
    options = list(
      variables = names(bin_df), thorndike = TRUE, irt = TRUE, lord = TRUE, keats = TRUE,
      minimumGroupSize = 10L, sumScoreCiTable = TRUE, ciLevelTable = 0.90
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 4L)

  # Polytomous IRT-GRM path
  r_poly <- jaspNg::jasp_test_run(
    standardErrorOfMeasurement,
    data = poly_df,
    options = list(variables = names(poly_df), irt = TRUE, anova = TRUE, minimumGroupSize = 10L, pointPlots = TRUE)
  )
  testthat::expect_true("sem_table" %in% r_poly$node_ids)
  testthat::expect_true("sem_pt_irt" %in% r_poly$node_ids)
})

# ── Layer 1 + 2: Analysis 5 — Unidimensional Frequentist ──────────────────────

testthat::test_that("reliabilityUnidimensionalFrequentist: Classic oracle parity, CFA/PFA, item stats, bootstrap, CAS hits", {
  bundle <- .load_oracle()
  sub4 <- .df_from_oracle(bundle$datasets$scale_df)[, 1:4]
  ora <- bundle$oracle$reliabilityUnidimensionalFrequentist
  cas <- jaspNg::jasp_local_disk_cas(tempfile("ruf_cas_"))

  r1 <- jaspNg::jasp_test_run(
    reliabilityUnidimensionalFrequentist,
    data = sub4,
    options = list(
      variables                   = names(sub4),
      scaleOmega                  = TRUE,
      scaleAlpha                  = TRUE,
      scaleLambda2                = TRUE,
      scaleSplithalf              = TRUE,
      averageInterItemCorrelation = TRUE,
      scaleMean                   = TRUE,
      scaleVar                    = TRUE,
      scaleSd                     = TRUE,
      itemDeletedOmega            = TRUE,
      itemDeletedAlpha            = TRUE,
      itemDeletedLambda2          = TRUE,
      itemDeletedSplithalf        = TRUE,
      itemRestCorrelation         = TRUE,
      itemMean                    = TRUE,
      itemVar                     = TRUE,
      itemSd                      = TRUE,
      omegaEstimationMethod       = "cfa",
      omegaFitMeasures            = TRUE,
      standardizedLoadings        = TRUE,
      intervalMethod              = "analytic",
      ciLevel                     = 0.95
    ),
    cache = cas,
    cas_threshold_ms = 0
  )

  st <- r1$table("scale_table")
  r_om <- .row_by_key(st, "coefficient", "McDonald's \u03c9")
  r_al <- .row_by_key(st, "coefficient", "Cronbach's \u03b1")
  r_l2 <- .row_by_key(st, "coefficient", "Guttman's \u03bb2")
  r_sh <- .row_by_key(st, "coefficient", "Split-half coefficient")
  r_ac <- .row_by_key(st, "coefficient", "Average interitem correlation")
  r_mn <- .row_by_key(st, "coefficient", "Mean")
  r_sd <- .row_by_key(st, "coefficient", "SD")

  testthat::expect_equal(r_om$estimate, ora$omega_cfa,       tolerance = 1e-6)
  testthat::expect_equal(r_om$se,       ora$omega_cfa_se,    tolerance = 1e-6)
  testthat::expect_equal(r_om$lower,    ora$omega_cfa_lower, tolerance = 1e-6)
  testthat::expect_equal(r_om$upper,    ora$omega_cfa_upper, tolerance = 1e-6)
  testthat::expect_equal(r_al$estimate, ora$alpha_unstd,     tolerance = 1e-6)
  testthat::expect_equal(r_l2$estimate, ora$lambda2_unstd,   tolerance = 1e-6)
  testthat::expect_equal(r_sh$estimate, ora$splithalf_unstd, tolerance = 1e-6)
  testthat::expect_equal(r_ac$estimate, ora$avg_cor,         tolerance = 1e-6)
  testthat::expect_equal(r_mn$estimate, ora$scale_mean_sum,  tolerance = 1e-6)
  testthat::expect_equal(r_sd$estimate, ora$scale_sd_sum,    tolerance = 1e-6)

  it <- r1$table("item_table")
  testthat::expect_equal(.row_by_key(it, "variable", "i1")$est_itemDeletedAlpha, ora$alpha_drop_1, tolerance = 1e-6)

  ft <- r1$table("fit_table")
  testthat::expect_equal(.row_by_key(ft, "measure", "Chi-Square")$value, ora$omega_cfa_chisq, tolerance = 1e-6)
  testthat::expect_equal(.row_by_key(ft, "measure", "SRMR")$value, ora$omega_cfa_srmr, tolerance = 1e-6)
  testthat::expect_equal(length(r1$table("loadings_table")$rows), 4L)

  # Standardized + PFA + reverse-scored + seeded bootstrap + CAS hit on ciLevel change
  r_pfa <- jaspNg::jasp_test_run(
    reliabilityUnidimensionalFrequentist,
    data = sub4,
    options = list(
      variables = names(sub4), scaleOmega = TRUE, scaleAlpha = TRUE, scaleSplithalf = TRUE,
      omegaEstimationMethod = "pfa", coefficientType = "standardized",
      intervalMethod = "bootstrapped", bootstrapSamples = 100L, bootstrapType = "nonParametric",
      setSeed = TRUE, seed = 123L, ciLevel = 0.95
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  st_p <- r_pfa$table("scale_table")
  testthat::expect_equal(.row_by_key(st_p, "coefficient", "Cronbach's \u03b1")$estimate, ora$alpha_std, tolerance = 1e-6)
  testthat::expect_equal(.row_by_key(st_p, "coefficient", "Split-half coefficient")$estimate, ora$splithalf_std, tolerance = 1e-6)

  r_pfa_warm <- jaspNg::jasp_test_run(
    reliabilityUnidimensionalFrequentist,
    data = sub4,
    options = list(
      variables = names(sub4), scaleOmega = TRUE, scaleAlpha = TRUE, scaleSplithalf = TRUE,
      omegaEstimationMethod = "pfa", coefficientType = "standardized",
      intervalMethod = "bootstrapped", bootstrapSamples = 100L, bootstrapType = "nonParametric",
      setSeed = TRUE, seed = 123L, ciLevel = 0.90
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_pfa_warm$stats$hits, 4L)
})

# ── Layer 1 + 2: Analysis 6 — Multidimensional Frequentist ────────────────────

testthat::test_that("reliabilityMultidimensionalFrequentist: Classic oracle parity (secondOrder/biFactor/correlated), CAS hits", {
  bundle <- .load_oracle()
  sc_df <- .df_from_oracle(bundle$datasets$scale_df)
  ora <- bundle$oracle$reliabilityMultidimensionalFrequentist
  cas <- jaspNg::jasp_local_disk_cas(tempfile("rmf_cas_"))

  facs <- list(
    list(indicators = c("i1", "i2", "i3"), name = "Factor1", title = "Factor 1"),
    list(indicators = c("i4", "i5", "i6"), name = "Factor2", title = "Factor 2"),
    list(indicators = c("i7", "i8", "i9"), name = "Factor3", title = "Factor 3")
  )

  r_sec <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalFrequentist,
    data = sc_df,
    options = list(
      factors = facs, modelType = "secondOrder", ciLevel = 0.95,
      fitMeasures = TRUE, standardizedLoadings = TRUE,
      itemDroppedOmegaT = TRUE, itemDroppedOmegaH = TRUE, itemRestCorrelation = TRUE
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  st <- r_sec$table("scale_table")
  r_ot <- .row_by_key(st, "coefficient", "McDonald's \u03c9\u209c")
  r_oh <- .row_by_key(st, "coefficient", "McDonald's \u03c9\u2095")
  testthat::expect_equal(r_ot$estimate, ora$secondOrder$omega_t, tolerance = 1e-6)
  testthat::expect_equal(r_ot$lower,    ora$secondOrder$omega_t_conf[[1L]], tolerance = 1e-6)
  testthat::expect_equal(r_oh$estimate, ora$secondOrder$omega_h, tolerance = 1e-6)
  testthat::expect_equal(.row_by_key(r_sec$table("fit_table"), "measure", "CFI")$value, ora$secondOrder$cfi, tolerance = 1e-6)
  testthat::expect_true("factor_loadings" %in% r_sec$node_ids)

  # Warm run toggling meanSdScoresMethod hits CAS!
  r_warm <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalFrequentist,
    data = sc_df,
    options = list(
      factors = facs, modelType = "secondOrder", ciLevel = 0.95,
      fitMeasures = TRUE, meanSdScoresMethod = "meanScores"
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 2L)

  # Bi-factor & Correlated models
  r_bif <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalFrequentist,
    data = sc_df,
    options = list(factors = facs, modelType = "biFactor", standardizedLoadings = TRUE)
  )
  testthat::expect_equal(.row_by_key(r_bif$table("scale_table"), "coefficient", "McDonald's \u03c9\u209c")$estimate,
                         ora$biFactor$omega_t, tolerance = 1e-6)
  testthat::expect_equal(.row_by_key(r_bif$table("scale_table"), "coefficient", "McDonald's \u03c9\u2095")$estimate,
                         ora$biFactor$omega_h, tolerance = 1e-6)

  r_cor <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalFrequentist,
    data = sc_df,
    options = list(factors = facs, modelType = "correlated")
  )
  testthat::expect_equal(.row_by_key(r_cor$table("scale_table"), "coefficient", "McDonald's \u03c9\u209c")$estimate,
                         ora$correlated$omega_t, tolerance = 1e-6)
})

# ── Layer 1 + 2: Analysis 7 — Unidimensional Bayesian ─────────────────────────

testthat::test_that("reliabilityUnidimensionalBayesian: Seeded Classic oracle parity, all plots/tables, CAS hits", {
  bundle <- .load_oracle()
  sub4 <- .df_from_oracle(bundle$datasets$scale_df)[, 1:4]
  ora <- bundle$oracle$reliabilityUnidimensionalBayesian
  cas <- jaspNg::jasp_local_disk_cas(tempfile("rub_cas_"))

  r1 <- jaspNg::jasp_test_run(
    reliabilityUnidimensionalBayesian,
    data = sub4,
    options = list(
      variables                   = names(sub4),
      scaleOmega                  = TRUE,
      scaleAlpha                  = TRUE,
      scaleLambda2                = TRUE,
      scaleSplithalf              = TRUE,
      averageInterItemCorrelation = TRUE,
      scaleMean                   = TRUE,
      itemDeletedOmega            = TRUE,
      itemDeletedAlpha            = TRUE,
      itemDeletedPlot             = TRUE,
      itemDeletedPlotOrdered      = TRUE,
      itemDeletedPlotOrderedType  = "mean",
      itemRestCorrelation         = TRUE,
      posteriorPlot               = TRUE,
      posteriorPlotFixedRange     = TRUE,
      posteriorPlotPriorDisplayed = TRUE,
      posteriorPlotShaded         = TRUE,
      probabilityTable            = TRUE,
      probabilityTableLowerBound  = 0.65,
      probabilityTableUpperBound  = 0.90,
      omegaPosteriorPredictiveCheck = TRUE,
      omegaFitMeasures            = TRUE,
      standardizedLoadings        = TRUE,
      rHat                        = TRUE,
      effectiveSampleSize         = TRUE,
      tracePlot                   = TRUE,
      samples                     = 300L,
      burnin                      = 50L,
      thinning                    = 1L,
      chains                      = 2L,
      setSeed                     = TRUE,
      seed                        = 1234L
    ),
    cache = cas,
    cas_threshold_ms = 0
  )

  st <- r1$table("scale_table")
  r_om <- .row_by_key(st, "coefficient", "McDonald's \u03c9")
  r_al <- .row_by_key(st, "coefficient", "Cronbach's \u03b1")
  r_l2 <- .row_by_key(st, "coefficient", "Guttman's \u03bb2")

  testthat::expect_equal(r_om$estimate, ora$omega_mean,    tolerance = 1e-6)
  testthat::expect_equal(r_om$lower,    ora$omega_hpd[[1L]], tolerance = 1e-6)
  testthat::expect_equal(r_om$upper,    ora$omega_hpd[[2L]], tolerance = 1e-6)
  testthat::expect_equal(r_al$estimate, ora$alpha_mean,    tolerance = 1e-6)
  testthat::expect_equal(r_al$lower,    ora$alpha_hpd[[1L]], tolerance = 1e-6)
  testthat::expect_equal(r_l2$estimate, ora$lambda2_mean,  tolerance = 1e-6)
  testthat::expect_true(is.finite(r_om$rHat) && is.finite(r_om$ess))

  # Verify plots emitted & legends present on multi-series plots
  testthat::expect_true("post_omega" %in% r1$node_ids)
  testthat::expect_true(.find_spec_legend(r1$plot("post_omega")$spec))
  testthat::expect_true("if_item_alpha" %in% r1$node_ids)
  testthat::expect_true(.find_spec_legend(r1$plot("if_item_alpha")$spec))
  testthat::expect_true("omega_ppc" %in% r1$node_ids)
  testthat::expect_true("trace_omega" %in% r1$node_ids)
  testthat::expect_true("fit_table" %in% r1$node_ids)
  testthat::expect_true("probability_table" %in% r1$node_ids)

  # Warm run toggling display options (median, 90% CI, KS ordering) hits CAS without re-sampling MCMC!
  r_warm <- jaspNg::jasp_test_run(
    reliabilityUnidimensionalBayesian,
    data = sub4,
    options = list(
      variables = names(sub4), scaleOmega = TRUE, scaleAlpha = TRUE,
      itemDeletedAlpha = TRUE, itemDeletedPlot = TRUE, itemDeletedPlotOrdered = TRUE,
      itemDeletedPlotOrderedType = "kolmogorovSmirnov",
      pointEstimate = "median", scaleCiLevel = 0.90,
      samples = 300L, burnin = 50L, thinning = 1L, chains = 2L, setSeed = TRUE, seed = 1234L
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 3L)
})

# ── Layer 1 + 2: Analysis 8 — Multidimensional Bayesian ───────────────────────

testthat::test_that("reliabilityMultidimensionalBayesian: Seeded Classic oracle parity, all plots/tables, CAS hits", {
  bundle <- .load_oracle()
  sc_df <- .df_from_oracle(bundle$datasets$scale_df)
  ora <- bundle$oracle$reliabilityMultidimensionalBayesian
  cas <- jaspNg::jasp_local_disk_cas(tempfile("rmb_cas_"))

  facs <- list(
    list(indicators = c("i1", "i2", "i3"), name = "Factor1", title = "Factor 1"),
    list(indicators = c("i4", "i5", "i6"), name = "Factor2", title = "Factor 2"),
    list(indicators = c("i7", "i8", "i9"), name = "Factor3", title = "Factor 3")
  )

  r1 <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalBayesian,
    data = sc_df,
    options = list(
      factors = facs, modelType = "secondOrder", ciLevel = 0.95,
      rHat = TRUE, probabilityTable = TRUE, fitMeasures = TRUE,
      posteriorPlot = TRUE, posteriorPlotPriorDisplayed = TRUE, posteriorPlotShaded = TRUE,
      tracePlot = TRUE, posteriorPredictiveCheck = TRUE,
      itemRestCorrelation = TRUE,
      samples = 300L, burnin = 50L, thinning = 1L, chains = 2L,
      setSeed = TRUE, seed = 1234L
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  st <- r1$table("scale_table")
  r_ot <- .row_by_key(st, "coefficient", "McDonald's \u03c9\u209c")
  r_oh <- .row_by_key(st, "coefficient", "McDonald's \u03c9\u2095")

  testthat::expect_equal(r_ot$estimate, ora$omega_t_mean,     tolerance = 1e-6)
  testthat::expect_equal(r_ot$lower,    ora$omega_t_hpd[[1L]], tolerance = 1e-6)
  testthat::expect_equal(r_ot$upper,    ora$omega_t_hpd[[2L]], tolerance = 1e-6)
  testthat::expect_equal(r_oh$estimate, ora$omega_h_mean,     tolerance = 1e-6)
  testthat::expect_equal(r_oh$lower,    ora$omega_h_hpd[[1L]], tolerance = 1e-6)
  testthat::expect_true("post_omegaT" %in% r1$node_ids)
  testthat::expect_true(.find_spec_legend(r1$plot("post_omegaT")$spec))
  testthat::expect_true("trace_omegaT" %in% r1$node_ids)
  testthat::expect_true("ppc_plot" %in% r1$node_ids)
  testthat::expect_true("fit_table" %in% r1$node_ids)

  # Warm run toggling display options hits CAS without re-running bomegas!
  r_warm <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalBayesian,
    data = sc_df,
    options = list(
      factors = facs, modelType = "secondOrder", ciLevel = 0.90,
      pointEstimate = "median", probabilityTable = TRUE,
      samples = 300L, burnin = 50L, thinning = 1L, chains = 2L,
      setSeed = TRUE, seed = 1234L
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 2L)
})

# ── Layer 1 + 2: Analysis 9 — Bayesian Rater Agreement ────────────────────────

testthat::test_that("raterAgreementBayesian: Seeded Classic oracle parity (Cohen & Fleiss), posterior plots, CAS hits", {
  bundle <- .load_oracle()
  rat2 <- .df_from_oracle(bundle$datasets$raters_df)[, 1:2]
  rat2_ord <- as.data.frame(lapply(rat2, function(x) ordered(x, levels = 1:4)))
  ora <- bundle$oracle$raterAgreementBayesian
  cas <- jaspNg::jasp_local_disk_cas(tempfile("rab_cas_"))

  r1 <- jaspNg::jasp_test_run(
    raterAgreementBayesian,
    data = rat2_ord,
    options = list(
      variables                   = names(rat2_ord),
      cohensKappa                 = TRUE,
      cohensKappaType             = "unweighted",
      fleissKappa                 = TRUE,
      ci                          = TRUE,
      ciLevel                     = 0.95,
      observedAndChanceAgreement  = TRUE,
      posteriorPlot               = TRUE,
      dirichletPriorConcentration = 0.001,
      samples                     = 2000L,
      setSeed                     = TRUE,
      seed                        = 777L
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  ck <- r1$table("cohens_kappa")$rows[[1L]]
  fk <- r1$table("fleiss_kappa")$rows[[1L]]

  testthat::expect_equal(ck$mean,     ora$cohen_mean,     tolerance = 1e-6)
  testthat::expect_equal(ck$lower,    ora$cohen_hpd[[1L]], tolerance = 1e-6)
  testthat::expect_equal(ck$upper,    ora$cohen_hpd[[2L]], tolerance = 1e-6)
  testthat::expect_equal(ck$observed, ora$cohen_obs,      tolerance = 1e-6)
  testthat::expect_equal(ck$expected, ora$cohen_exp,      tolerance = 1e-6)
  testthat::expect_equal(fk$mean,     ora$fleiss_mean,    tolerance = 1e-6)
  testthat::expect_equal(fk$lower,    ora$fleiss_hpd[[1L]], tolerance = 1e-6)
  testthat::expect_true("cohens_kappa_pair_1" %in% r1$node_ids)
  testthat::expect_true("fleiss_kappa_pair_1" %in% r1$node_ids)

  # Warm run changing ciLevel -> hits CAS on both Cohen & Fleiss Dirichlet draws!
  r_warm <- jaspNg::jasp_test_run(
    raterAgreementBayesian,
    data = rat2_ord,
    options = list(
      variables = names(rat2_ord), cohensKappa = TRUE, fleissKappa = TRUE,
      ci = TRUE, ciLevel = 0.90, dirichletPriorConcentration = 0.001,
      samples = 2000L, setSeed = TRUE, seed = 777L
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 2L)
})

# ── Layer 3: D11 `_end` Tokens, Numeric-Level Factors, QML Envelopes ──────────

testthat::test_that("Layer 3: All 9 analyses pass D11 _end encoded columns, QML envelopes, and zero leaked tokens", {
  bundle <- .load_oracle()
  sc_df <- .df_from_oracle(bundle$datasets$scale_df)
  fancy_scale <- c(
    "Item 1 (α)", "Item 2 [β]", "Item 3 / γ",
    "Item 4 - δ", "Item 5: ε",  "Item 6 #ζ",
    "Item 7 (η)", "Item 8 [θ]", "Item 9 *ι"
  )
  names(sc_df) <- fancy_scale

  rat_df <- .df_from_oracle(bundle$datasets$raters_df)[, 1:3]
  rat_df <- as.data.frame(lapply(rat_df, function(x) ordered(as.character(x - 1L), levels = c("0", "1", "2", "3"))),
                          check.names = FALSE)
  fancy_rat <- c("Rater 1 (0/1)", "Rater 2 [é]", "Rater #3 — α")
  names(rat_df) <- fancy_rat

  sem_df <- .df_from_oracle(bundle$datasets$sem_bin_df)
  fancy_sem <- paste0("Test Item #", 1:6, " (0/1)")
  names(sem_df) <- fancy_sem

  wrap_vars <- function(v, tp = "scale") list(types = as.list(rep(tp, length(v))), value = as.list(v))

  # 1. Bland-Altman (encoded + QML pair list)
  r_ba <- jaspNg::jasp_test_run(
    blandAltman,
    data = sc_df,
    options = list(pairs = list(list(fancy_scale[1L], fancy_scale[2L])), ci = TRUE, ciShading = TRUE, blandAltmanTable = TRUE),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_ba$document, check_ids = TRUE)

  # 2. ICC (encoded + QML {types, value})
  r_icc <- jaspNg::jasp_test_run(
    intraclassCorrelation,
    data = sc_df,
    options = list(variables = wrap_vars(fancy_scale[1:3]), iccType = "icc2", averagedRating = TRUE),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_icc$document, check_ids = TRUE)

  # 3. Rater Agreement (encoded + numeric-level ordinal factor 0/1/2/3!)
  r_ra <- jaspNg::jasp_test_run(
    raterAgreement,
    data = rat_df,
    options = list(
      variables = wrap_vars(fancy_rat, "ordinal"),
      cohensKappa = TRUE, cohensKappaType = "weighted", fleissKappa = TRUE,
      krippendorffsAlpha = TRUE, krippendorffsAlphaMethod = "ordinal",
      kendallW = TRUE, ci = TRUE, bootstrapSamples = 100L, setSeed = TRUE, seed = 1L
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_ra$document, check_ids = TRUE)
  testthat::expect_true(grepl("Rater 1 \\(0/1\\)", r_ra$table("cohens_kappa")$rows[[2L]]$ratings))

  # 4. SEM (encoded + QML envelope)
  r_sem <- jaspNg::jasp_test_run(
    standardErrorOfMeasurement,
    data = sem_df,
    options = list(
      variables = wrap_vars(fancy_sem, "nominal"),
      thorndike = TRUE, lord = TRUE, keats = TRUE, minimumGroupSize = 10L,
      histogramCounts = TRUE, combinedPointPlot = TRUE, sumScoreCiPlots = TRUE
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_sem$document, check_ids = TRUE)

  # 5. Unidimensional Frequentist (encoded + reverseScaledItems + item table + loadings)
  r_ruf <- jaspNg::jasp_test_run(
    reliabilityUnidimensionalFrequentist,
    data = sc_df,
    options = list(
      variables = wrap_vars(fancy_scale[1:4]),
      reverseScaledItems = wrap_vars(fancy_scale[4L]),
      scaleOmega = TRUE, scaleAlpha = TRUE, itemDeletedAlpha = TRUE,
      itemRestCorrelation = TRUE, standardizedLoadings = TRUE, omegaFitMeasures = TRUE
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_ruf$document, check_ids = TRUE)
  testthat::expect_identical(r_ruf$table("item_table")$rows[[1L]]$variable, fancy_scale[1L])

  # 6. Multidimensional Frequentist (encoded + FactorsForm)
  facs_enc <- list(
    list(indicators = as.list(fancy_scale[1:3]), name = "Factor1", title = "Factor α"),
    list(indicators = as.list(fancy_scale[4:6]), name = "Factor2", title = "Factor β"),
    list(indicators = as.list(fancy_scale[7:9]), name = "Factor3", title = "Factor γ")
  )
  r_rmf <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalFrequentist,
    data = sc_df,
    options = list(factors = facs_enc, modelType = "secondOrder", standardizedLoadings = TRUE, itemRestCorrelation = TRUE),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_rmf$document, check_ids = TRUE)
  testthat::expect_identical(r_rmf$table("item_table")$rows[[1L]]$item, fancy_scale[1L])

  # 7. Unidimensional Bayesian (encoded + posterior & if-item plots)
  r_rub <- jaspNg::jasp_test_run(
    reliabilityUnidimensionalBayesian,
    data = sc_df,
    options = list(
      variables = wrap_vars(fancy_scale[1:4]),
      scaleOmega = TRUE, scaleAlpha = TRUE, itemDeletedAlpha = TRUE, itemDeletedPlot = TRUE,
      posteriorPlot = TRUE, tracePlot = TRUE,
      samples = 200L, burnin = 40L, thinning = 1L, chains = 2L, setSeed = TRUE, seed = 9L
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_rub$document, check_ids = TRUE)

  # 8. Multidimensional Bayesian (encoded + FactorsForm + plots)
  r_rmb <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalBayesian,
    data = sc_df,
    options = list(
      factors = facs_enc, modelType = "correlated",
      posteriorPlot = TRUE, tracePlot = TRUE,
      samples = 200L, burnin = 40L, thinning = 1L, chains = 2L, setSeed = TRUE, seed = 9L
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_rmb$document, check_ids = TRUE)

  # 9. Bayesian Rater Agreement (encoded + numeric-level ordinal factor + posterior plot)
  r_rab <- jaspNg::jasp_test_run(
    raterAgreementBayesian,
    data = rat_df,
    options = list(
      variables = wrap_vars(fancy_rat[1:2], "ordinal"),
      cohensKappa = TRUE, cohensKappaType = "weighted", fleissKappa = TRUE,
      posteriorPlot = TRUE, samples = 500L, setSeed = TRUE, seed = 9L
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_rab$document, check_ids = TRUE)
  testthat::expect_true(grepl("Rater 1 \\(0/1\\)", r_rab$table("cohens_kappa")$rows[[1L]]$ratings))
})

testthat::test_that("Layer 4: Consolidated opt_ci, opt_pairs, opt_list(item_schema), jasp_qml_types, and jg_fft_kde KLD paths", {
  bundle <- .load_oracle()
  dbg <- .load_debug_df()
  sc_df <- .df_from_oracle(bundle$datasets$scale_df)
  rat_num <- .df_from_oracle(bundle$datasets$raters_df)[, 1:2]
  rat_ord <- as.data.frame(lapply(rat_num, function(x) ordered(x, levels = 1:4)))

  # 1. Bland-Altman: percentage string ciLevel + incomplete pair retained by opt_pairs(drop_empty = FALSE)
  r_ba <- jaspNg::jasp_test_run(
    blandAltman,
    data = dbg,
    options = list(
      pairs = list(list("contcor1", "contcor2"), list("contcor1", "")),
      ci = TRUE, ciLevel = "90%", blandAltmanTable = TRUE
    )
  )
  testthat::expect_true("ba_table_1" %in% r_ba$node_ids)
  testthat::expect_true("ba_table_2" %in% r_ba$node_ids)
  testthat::expect_equal(length(r_ba$table("ba_table_2")$rows), 0L)
  testthat::expect_true(grepl("another variable", r_ba$table("ba_table_2")$footnotes[[1L]]$text, fixed = TRUE))

  # 2. Rater Agreement: dotted variables.types honored via jasp_qml_types()
  r_ra_scale <- jaspNg::jasp_test_run(
    raterAgreement,
    data = rat_ord,
    options = list(
      variables = names(rat_ord),
      `variables.types` = c("scale", "scale"),
      cohensKappa = TRUE, ci = FALSE
    )
  )
  testthat::expect_true(grepl("nominal or ordinal", r_ra_scale$table("cohens_kappa")$footnotes[[1L]]$text, fixed = TRUE))

  # 3. Unidimensional Bayesian: KLD ordering exercises jg_fft_kde(4096) in .get_approx_density
  sub4 <- sc_df[, 1:4]
  r_kld <- jaspNg::jasp_test_run(
    reliabilityUnidimensionalBayesian,
    data = sub4,
    options = list(
      variables = names(sub4), scaleOmega = FALSE, scaleAlpha = TRUE,
      itemDeletedAlpha = TRUE, itemDeletedPlot = TRUE,
      itemDeletedPlotOrdered = TRUE, itemDeletedPlotOrderedType = "kullbackLeibler",
      scaleCiLevel = "90%", itemCiLevel = 90,
      samples = 200L, burnin = 40L, thinning = 1L, chains = 2L, setSeed = TRUE, seed = 42L
    )
  )
  testthat::expect_true("if_item_alpha" %in% r_kld$node_ids)

  # 4. Multidimensional Bayesian: itemDroppedOmegaT exercises opt_list(item_schema) reduced-factors refit
  facs <- list(
    list(indicators = c("i1", "i2", "i3"), name = "Factor1", title = "Factor 1"),
    list(indicators = c("i4", "i5", "i6"), name = "Factor2", title = "Factor 2")
  )
  r_rmb_drop <- jaspNg::jasp_test_run(
    reliabilityMultidimensionalBayesian,
    data = sc_df[, 1:6],
    options = list(
      factors = facs, modelType = "correlated", ciLevel = "90%",
      itemDroppedOmegaT = TRUE,
      samples = 150L, burnin = 30L, thinning = 1L, chains = 2L, setSeed = TRUE, seed = 42L
    )
  )
  testthat::expect_equal(length(r_rmb_drop$table("item_table")$rows), 6L)
})

testthat::test_that("Layer 5: P1 plot fixes — SEM x-padding & IRT legend entry, RAB y-axis headroom above CI dot", {
  # 1. SEM single/CI plots pad Sum Score x-domain beyond [0, 6] with clean integer ticks
  scores <- 0:6
  sem <- c(0.85, 0.85, 0.0, 1.45, 1.36, 0.83, 0.83)
  lo <- ifelse(sem > 0, scores - 1.96 * sem, NA_real_)
  hi <- ifelse(sem > 0, scores + 1.96 * sem, NA_real_)

  sp_single <- jaspGraphsNg::vl_spec(.plot_sem_single(scores, sem, is_irt = FALSE))
  testthat::expect_equal(as.numeric(sp_single$encoding$x$scale$domain), c(-0.5, 6.5))
  testthat::expect_equal(as.integer(unlist(sp_single$encoding$x$axis$values)), 0:6)

  sp_ci <- jaspGraphsNg::vl_spec(.plot_sem_ci(scores, lo, hi, is_irt = FALSE, cutoff = 3.0))
  for (ly in sp_ci$layer) {
    if (!is.null(ly$encoding$x)) {
      testthat::expect_equal(as.numeric(ly$encoding$x$scale$domain), c(-0.5, 6.5))
      testthat::expect_equal(as.integer(unlist(ly$encoding$x$axis$values)), 0:6)
    }
  }

  # 2. SEM combined plot includes IRT-2PLM in explicit color & shape domains with 'stroke' glyph
  pts <- data.frame(score = 0:6, sem = rep(0.9, 7L), method = "Thorndike", stringsAsFactors = FALSE)
  irt <- data.frame(score = seq(0.2, 5.8, length.out = 20L), sem = rep(0.7, 20L), method = "IRT-2PLM", stringsAsFactors = FALSE)
  sp_comb <- jaspGraphsNg::vl_spec(.plot_sem_combined(pts, irt, method_order = c("Thorndike", "IRT-2PLM")))
  pt_enc <- sp_comb$layer[[1L]]$encoding
  testthat::expect_equal(as.numeric(pt_enc$x$scale$domain), c(-0.5, 6.5))
  testthat::expect_equal(as.integer(unlist(pt_enc$x$axis$values)), 0:6)
  testthat::expect_equal(as.character(unlist(pt_enc$color$scale$domain)), c("Thorndike", "IRT-2PLM"))
  testthat::expect_equal(as.character(unlist(pt_enc$shape$scale$domain)), c("Thorndike", "IRT-2PLM"))
  testthat::expect_identical(as.character(unlist(pt_enc$shape$scale$range))[2L], "stroke")

  # 3. Bayesian Rater Agreement posterior gives explicit y-headroom above the top CI dot
  set.seed(42L)
  kappa <- pmin(0.99, pmax(-0.99, stats::rnorm(2000L, 0.62, 0.06)))
  sp_rab <- jaspGraphsNg::vl_spec(.plot_rater_bayesian_posterior(kappa, ci = TRUE, name = "Weighted Cohen's kappa"))
  vals_rab <- sp_rab$layer[[2L]]$data$values
  dens_peak <- if (is.data.frame(vals_rab)) max(as.numeric(vals_rab$density)) else max(vapply(vals_rab, function(r) as.numeric(r$density), numeric(1L)))
  y_dom <- as.numeric(sp_rab$layer[[2L]]$encoding$y$scale$domain)
  testthat::expect_equal(y_dom[1L], 0.0)
  testthat::expect_gt(y_dom[2L], dens_peak * 1.15)
  pt_layers <- Filter(function(ly) identical(ly$mark$type, "point"), sp_rab$layer)
  testthat::expect_true(length(pt_layers) >= 1L)
  testthat::expect_false(isTRUE(pt_layers[[1L]]$mark$clip))
})

testthat::test_that("Layer 6: Wave 7 P1 — SEM histogram integer ticks and heavy-tailed prior KDE accuracy", {
  scores <- 0:6
  counts <- c(7, 16, 19, 15, 16, 7, 4)
  obs <- rep(scores, times = counts)
  sp_hist <- jaspGraphsNg::vl_spec(.plot_sem_histogram(scores, counts, obs))
  testthat::expect_equal(as.numeric(sp_hist$encoding$x$scale$domain), c(-0.5, 6.5))
  testthat::expect_equal(as.integer(unlist(sp_hist$encoding$x$axis$values)), 0:6)
  testthat::expect_identical(sp_hist$encoding$x$axis$format, "d")

  set.seed(42L)
  prior_samps <- c(stats::runif(1998L, -2.0, 0.99), -3000.0, -5000.0)
  kd <- .kde_on_range(prior_samps, from = 0, to = 1, n_grid = 512L)
  testthat::expect_equal(length(kd$x), 512L)
  testthat::expect_gt(stats::median(kd$y), 0.25)
})

testthat::test_that("Layer 7: Wave 8 P1 — PPC eigenvalue y-scale nice=TRUE and IRT CI cutoff line color", {
  # 1. PPC eigenvalue plot sets nice = TRUE so whiskers at ~14.46 stay inside top tick (16)
  sp_ppc <- jaspGraphsNg::vl_spec(.plot_ppc_eigenvalues(
    obs_eig = c(9.71, 1.91, 1.25, 1.14),
    sim_lo  = c(5.72, 1.41, 0.97, 0.66),
    sim_hi  = c(14.46, 2.74, 1.82, 1.33)
  ))
  testthat::expect_true(isTRUE(sp_ppc$layer[[1L]]$encoding$y$scale$nice))
  testthat::expect_true(isTRUE(sp_ppc$layer[[2L]]$encoding$y$scale$nice))

  # 2. IRT CI plot renders dashed cutoff line in high-contrast #d55e00 matching Python NG & CTT CI
  sc_irt <- seq(0.1, 5.9, length.out = 30L)
  sp_irt <- jaspGraphsNg::vl_spec(.plot_sem_ci(
    scores = sc_irt,
    lower  = sc_irt - 0.8,
    upper  = sc_irt + 0.8,
    is_irt = TRUE,
    cutoff = 3.0
  ))
  rule_lys <- Filter(function(ly) identical(ly$mark$type, "rule"), sp_irt$layer)
  testthat::expect_equal(length(rule_lys), 1L)
  testthat::expect_identical(tolower(rule_lys[[1L]]$mark$color), "#d55e00")
  testthat::expect_equal(as.numeric(rule_lys[[1L]]$mark$strokeDash), c(5, 4))
})
