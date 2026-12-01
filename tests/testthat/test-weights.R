weightedExample <- function(seed = 1L, N = 200) {
  s <- simulatedShares(N = N, seed = seed)
  weights <- ifelse(s$x[, "x1"] > 0, 5, 1)
  fmlogit(s$y.dirichlet, s$x, weights = weights, print.level = 0L)
}

test_that("Population effects use weighted averages and a weighted mean profile", {
  fit <- weightedExample()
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
  s <- simulatedShares(N = 200L, seed = 1)
  weights <- ifelse(s$x[, "x1"] > 0, 5, 1)
  # Both fits start independently; large weights must not impede convergence
  fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, print.level = 0L)
  rescaled <- fmlogit(s$y.dirichlet, s$x, weights = 1e4*weights, print.level = 0L)
  expect_equal(fit$raw.estimates, rescaled$raw.estimates, tolerance = 1e-7)
  expect_equal(vcov(fit), vcov(rescaled), tolerance = 1e-7)
  expect_equal(rescaled$likelihood, 1e4*fit$likelihood, tolerance = 1e-7)
  expect_equal(rescaled$weights, 1e4*weights)
  result <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1", se = TRUE, R = 100L)
  comparison <- effects.fmlogit(rescaled, marg.type = "aveacr", varlist = "x1", se = TRUE, R = 100L)
  expect_equal(result$effects, comparison$effects, tolerance = 1e-7)
  expect_equal(result$se, comparison$se, tolerance = 1e-7)
  expect_equal(result$cov.list, comparison$cov.list, tolerance = 1e-7)

  # Equal averaging weights recover the ordinary sample average.
  fit$weights[seq_along(fit$weights)] <- 1
  equal <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1")
  expect_equal(as.numeric(equal$effects), as.numeric(colMeans(equal$marg.list$x1)))
})

test_that("A zero-weight outlier does not define the reference profile or endpoints", {
  fit <- weightedExample()
  outlier <- fit$x[1L, , drop = FALSE]
  outlier[, "x1"] <- 100
  augmented <- fmlogit(rbind(fit$y, fit$y[1L, ]), rbind(fit$x, outlier),
                       weights = c(fit$weights, 0), beta0 = fit$raw.estimates, print.level = 0L)

  for (effect in c("marginal", "discrete")) {
    for (marg.type in c("atmean", "aveacr")) {
      expected <- effects.fmlogit(fit, effect = effect, marg.type = marg.type, varlist = "x1")
      result <- effects.fmlogit(augmented, effect = effect, marg.type = marg.type, varlist = "x1")
      expect_equal(result$effects, expected$effects, tolerance = 1e-3)
    }
  }
})

test_that("Tiny covariance changes preserve same-seed simulation results", {
  fit <- weightedExample()
  d <- length(fit$raw.estimates)

  for (singular in c(FALSE, TRUE)) {
    fit$vcov.full <- diag(seq_len(d)/1e4)
    fit$vcov.full[1:2, 1:2] <- matrix(c(1, 0.5, 0.5, 1), nrow = 2L)/1e4
    if (singular) diag(fit$vcov.full)[seq.int(3L, d)] <- 0
    other <- fit
    # Changing this negligible entry can reverse LAPACK's eigenvector signs.
    fit$vcov.full[1L, 1L] <- fit$vcov.full[1L, 1L] - 1e-19
    other$vcov.full[1L, 1L] <- other$vcov.full[1L, 1L] + 1e-19
    result <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1", se = TRUE, R = 100L)
    comparison <- effects.fmlogit(other, marg.type = "aveacr", varlist = "x1", se = TRUE, R = 100L)
    expect_equal(result$se, comparison$se, tolerance = 1e-8)
    expect_equal(result$cov.list, comparison$cov.list, tolerance = 1e-8)
  }
})

test_that("Rescaling weights preserves simulated uncertainty with few clusters", {
  s <- simulatedShares(N = 80L, J = 2L, K = 3L, seed = 5L)
  weights <- exp(s$x[, "x1"]/2)
  cluster <- rep(1:2, each = 40L)
  fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, cluster = cluster, method = "BFGS", print.level = 0L)
  rescaled <- fmlogit(s$y.dirichlet, s$x, weights = 1e4*weights, cluster = cluster, method = "BFGS", print.level = 0L)
  expect_equal(vcov(fit), vcov(rescaled), tolerance = 1e-7)
  # With two clusters the covariance is singular; rounding must not change
  # the orientation of its square root.
  set.seed(123)
  result <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1", se = TRUE, R = 100L)
  set.seed(123)
  comparison <- effects.fmlogit(rescaled, marg.type = "aveacr", varlist = "x1", se = TRUE, R = 100L)
  expect_equal(result$se, comparison$se, tolerance = 1e-7)
  expect_equal(result$cov.list, comparison$cov.list, tolerance = 1e-7)
})

test_that("Weighted Krinsky-Robb SEs agree with the conditional delta method", {
  fit <- weightedExample(N = 50)
  fit$vcov.full <- fit$vcov.full/100  # Keep the linear approximation accurate.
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
  result <- effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1", se = TRUE, R = 1000L)
  expect_lt(max(abs(as.numeric(result$se)/expected - 1)), 0.1)
})
