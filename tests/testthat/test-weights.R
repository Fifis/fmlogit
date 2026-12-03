weighted.data <- simulatedShares(N = 36L, J = 3L, K = 3L, seed = 5L)
weighted.weights <- ifelse(weighted.data$x[, "x1"] > 0, 5, 1)
weighted.weights[1L] <- 0
weighted.fit <- fmlogit(weighted.data$y.dirichlet, weighted.data$x,
                       weights = weighted.weights, se = "HC0", method = "NR")

test_that("Population effects use weighted averages and a weighted mean profile", {
  fit <- weighted.fit
  weights <- fit$weights/sum(fit$weights)

  for (effect in c("marginal", "discrete")) {
    result <- effects.fmlogit(fit, effect = effect, marg.type = "aveacr", varlist = "x1")
    expected <- colSums(result$marg.list$x1*weights)
    expect_equal(as.numeric(result$effects), as.numeric(expected))
  }

  # By default, the weighted mean of x is used as the evaluation point
  at <- colSums(fit$x[, -1L, drop = FALSE]*weights)
  expect_equal(effects.fmlogit(fit)$effects, effects.fmlogit(fit, at = at)$effects)

  # A supplied profile describes that point, regardless of the averaging weights.
  other <- fit
  other$weights <- rev(fit$weights)
  expect_equal(effects.fmlogit(fit, at = at)$effects,
               effects.fmlogit(other, at = at)$effects)
})

test_that("Weight units do not change effects or their simulated uncertainty", {
  fit <- weighted.fit
  weights <- fit$weights
  # Refit with rescaled weights to check the optimisation as well as inference.
  rescaled <- fmlogit(fit$y, fit$x, weights = 1e4*weights, se = "HC0",
                     method = "NR")
  expect_equal(fit$raw.estimates, rescaled$raw.estimates, tolerance = 1e-6)
  expect_equal(vcov(fit), vcov(rescaled), tolerance = 1e-6)
  expect_equal(rescaled$likelihood, 1e4*fit$likelihood, tolerance = 1e-6)
  expect_equal(rescaled$weights, 1e4*weights)
  result <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
  comparison <- effects.fmlogit(rescaled, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
  expect_equal(result$effects, comparison$effects, tolerance = 1e-6)
  expect_equal(result$se, comparison$se, tolerance = 1e-6)
  expect_equal(result$cov.list, comparison$cov.list, tolerance = 1e-6)

  # Equal averaging weights recover the ordinary sample average.
  fit$weights[seq_along(fit$weights)] <- 1
  equal <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1")
  expect_equal(as.numeric(equal$effects), as.numeric(colMeans(equal$marg.list$x1)))
})

test_that("A zero-weight outlier does not define the reference profile or endpoints", {
  fit <- weighted.fit
  augmented <- fit
  augmented$x[1L, "x1"] <- 100  # The first row has weight zero.

  for (effect in c("marginal", "discrete")) {
    for (marg.type in c("atmean", "aveacr")) {
      expected <- effects.fmlogit(fit, effect = effect, marg.type = marg.type, varlist = "x1")
      result <- effects.fmlogit(augmented, effect = effect, marg.type = marg.type, varlist = "x1")
      expect_equal(result$effects, expected$effects)
    }
  }
})

test_that("Tiny covariance changes preserve same-seed simulation results", {
  fit <- weighted.fit
  d <- length(fit$raw.estimates)

  for (singular in c(FALSE, TRUE)) {
    fit$vcov.full <- diag(seq_len(d)/1e4)
    fit$vcov.full[1:2, 1:2] <- matrix(c(1, 0.5, 0.5, 1), nrow = 2L)/1e4
    if (singular) diag(fit$vcov.full)[seq.int(3L, d)] <- 0
    other <- fit
    # Changing this negligible entry can reverse LAPACK's eigenvector signs.
    fit$vcov.full[1L, 1L] <- fit$vcov.full[1L, 1L] - 1e-19
    other$vcov.full[1L, 1L] <- other$vcov.full[1L, 1L] + 1e-19
    result <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
    comparison <- effects.fmlogit(other, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
    expect_equal(result$se, comparison$se, tolerance = 1e-6)
    expect_equal(result$cov.list, comparison$cov.list, tolerance = 1e-6)
  }
})

test_that("Rescaling weights preserves simulated uncertainty with few clusters", {
  s <- simulatedShares(N = 80L, J = 2L, K = 3L, seed = 5L)
  weights <- exp(s$x[, "x1"]/2)
  cluster <- rep(1:2, each = 40L)
  fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, cluster = cluster, method = "BFGS")
  rescaled <- fmlogit(s$y.dirichlet, s$x, weights = 1e4*weights, cluster = cluster, method = "BFGS")
  expect_equal(vcov(fit), vcov(rescaled), tolerance = 1e-6)
  # With two clusters the covariance is singular; rounding must not change
  # the orientation of its square root.
  result     <- effects.fmlogit(fit,      marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
  comparison <- effects.fmlogit(rescaled, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
  expect_equal(result$se, comparison$se, tolerance = 1e-6)
  expect_equal(result$cov.list, comparison$cov.list, tolerance = 1e-6)
})

test_that("Weighted delta method SEs agree with numerical differentiation", {
  fit <- weighted.fit
  theta <- fit$raw.estimates
  step <- 1e-5
  effectAt <- function(theta) {
    fit$raw.estimates <- theta
    as.numeric(effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1")$effects)
  }
  gradient <- vapply(seq_along(theta), function(q) {
    lower <- upper <- theta
    lower[q] <- lower[q] - step
    upper[q] <- upper[q] + step
    (effectAt(upper) - effectAt(lower)) / (2*step)
  }, numeric(ncol(fit$y)))

  expected <- sqrt(diag(gradient %*% fit$vcov.full %*% t(gradient)))
  result <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1", se = "HC0")
  expect_equal(as.numeric(result$se), expected, tolerance = 1e-7)
})
