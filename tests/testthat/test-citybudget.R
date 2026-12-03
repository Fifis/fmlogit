test_that("The packaged citybudget data reproduce the published Stata reference", {
  data("citybudget", package = "fmlogit", envir = environment())
  ynames <- c("governing", "safety", "education", "recreation", "social", "urbanplanning")
  xnames <- c("minorityleft", "noleft", "houseval", "popdens")
  fit <- fmlogit(citybudget[, ynames], citybudget[, xnames],
                  method = "NR", reltol = 1e-10, se = "HC0")
  expect_equal(unname(fit$count["Obs"]), 392)
  expect_lt(abs(fit$likelihood + 673.12025), 1e-5)
  # Historical Stata coefficients, with its intercept moved to the first position.
  stata <- c(0.7489800, 0.1893638, 0.0825420, -0.1400078, 0.0115814)
  expect_lt(max(abs(fit$estimates$safety[, "Estimate"] - stata)), 1e-4)

  # The published robust SE is close to HC0 despite the different conventions.
  expect_lt(abs(fit$estimates$safety["minorityleft", "Std. Error"] - 0.0596067), 2e-4)
})
