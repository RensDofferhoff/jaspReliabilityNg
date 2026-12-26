# Regression tests for scale-invariant reliability estimates and SEs on 1e99 and 1e-100 in `jaspReliabilityNg`.

test_that("Unidimensional frequentist reliability (omega, alpha, lambda2, split-half, var/sd SEs) is scale-invariant on 1e99 and 1e-100", {
  set.seed(505)
  n <- 80L
  f <- rnorm(n)
  i1 <- f + 0.5 * rnorm(n)
  i2 <- 0.9 * f + 0.5 * rnorm(n)
  i3 <- 0.8 * f + 0.6 * rnorm(n)
  df <- data.frame(
    b1 = i1, b2 = i2, b3 = i3,
    w1 = i1 * 1e99, w2 = i2 * 1e99, w3 = i3 * 1e99,
    n1 = i1 * 1e-100, n2 = i2 * 1e-100, n3 = i3 * 1e-100
  )

  mk_opts <- function(vs) {
    list(
      variables = vs,
      scale_omega = TRUE, scale_alpha = TRUE, scale_lambda2 = TRUE,
      scale_splithalf = TRUE, average_inter_item_correlation = TRUE,
      scale_mean = TRUE, scale_var = TRUE, scale_sd = TRUE,
      item_deleted_omega = TRUE, item_deleted_alpha = TRUE, item_deleted_lambda2 = TRUE,
      interval_method = "analytic"
    )
  }

  rb <- jaspNg::jasp_test_run(jaspReliabilityNg::reliabilityUnidimensionalFrequentist, df, mk_opts(c("b1", "b2", "b3")))
  rw <- jaspNg::jasp_test_run(jaspReliabilityNg::reliabilityUnidimensionalFrequentist, df, mk_opts(c("w1", "w2", "w3")))
  rn <- jaspNg::jasp_test_run(jaspReliabilityNg::reliabilityUnidimensionalFrequentist, df, mk_opts(c("n1", "n2", "n3")))

  for (re in list(rw, rn)) {
    tb <- rb$table("scale_table")$rows
    te <- re$table("scale_table")$rows
    expect_equal(length(te), length(tb))
    # Dimensionless reliability rows 1..5 (omega, alpha, lambda2, split-half, avg inter-item cor)
    for (i in 1:5) {
      expect_true(is.finite(te[[i]]$estimate), info = paste("row", i, "estimate"))
      expect_true(is.finite(te[[i]]$se),       info = paste("row", i, "se"))
      expect_true(is.finite(te[[i]]$lower),    info = paste("row", i, "lower"))
      expect_true(is.finite(te[[i]]$upper),    info = paste("row", i, "upper"))
      expect_equal(te[[i]]$estimate, tb[[i]]$estimate, tolerance = 1e-4, info = paste("row", i, "estimate"))
      expect_equal(te[[i]]$se,       tb[[i]]$se,       tolerance = 1e-4, info = paste("row", i, "se"))
    }
    # Scale Mean, Variance, SD all finite including SEs
    for (i in 6:8) {
      expect_true(is.finite(te[[i]]$estimate), info = paste("row", i, "estimate"))
      expect_true(is.finite(te[[i]]$se),       info = paste("row", i, "se"))
    }
  }
})
