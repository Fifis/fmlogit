test_that("Valuing correlated outcomes retains their joint uncertainty", {
  effects <- matrix(c(-0.03, 0.01, 0.02), ncol = 1L,
                    dimnames = list(c("base", "second", "third"), "income"))
  covariance <- matrix(c(0.19, -0.07, -0.12,
                         -0.07, 0.04, 0.03,
                         -0.12, 0.03, 0.09), nrow = 3L)
  margins <- structure(list(effects = effects, cov.list = list(income = covariance),
                            R = 100L), class = "fmlogit.margins")
  aggregate <- wtp(margins, c(0, 10, 20))
  # A non-zero cross-outcome covariance raises the variance from 40 to 52.
  aggregate$description <- NULL
  expect_output(print(aggregate), "Krinsky-Robb KR0 (100 draws)", fixed = TRUE)
  expect_equal(unname(aggregate$wtp[, "Std. Error"]), sqrt(52))
  expect_equal(wtp(margins, c(100, 110, 120))$wtp, aggregate$wtp)
  expect_error(wtp(margins, c(0, 10)), "one value per outcome")
  expect_error(wtp(margins, c(0, 10, 20), varlist = "absent"), "distinct names")
  expect_error(wtp(margins, c(0, 10, 20), indv.obs = TRUE), "aveacr")
  expect_error(summary(margins, se = "HC1"), "recompute this margins object")

  margins$cov.list$income[1L, 1L] <- NA_real_
  expect_error(wtp(margins, c(0, 10, 20)), "finite J-by-J covariance")
  margins$cov.list <- NULL
  margins$se <- matrix(1, nrow = 3L)
  expect_error(wtp(margins, c(0, 10, 20)), "recompute margins")
})
