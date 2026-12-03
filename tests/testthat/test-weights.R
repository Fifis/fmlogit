weighted.data <- simulatedShares(N = 36L, J = 3L, K = 3L, seed = 5L)
weighted.weights <- ifelse(weighted.data$x[, "x1"] > 0, 5, 1)
weighted.weights[1L] <- 0
weighted.fit <- fmlogit(weighted.data$y.dirichlet, weighted.data$x,
                        weights = weighted.weights, se = "HC0", method = "NR")

test_that("Average effects with integer weights agree with a replicated evaluation sample", {
  fit <- weighted.fit
  rows <- rep(seq_len(nrow(fit$x)), fit$weights)
  replicated <- fit
  replicated$x <- fit$x[rows, , drop = FALSE]
  replicated$y <- fit$y[rows, , drop = FALSE]
  replicated$weights <- NULL  # Older unweighted fits may not store weights.

  result <- effects(fit, marg.type = "aveacr", varlist = "x1")
  expected <- effects(replicated, marg.type = "aveacr", varlist = "x1")
  expect_equal(result$effects, expected$effects)
})

test_that("Changing weight units preserves estimates and robust inference", {
  fit <- weighted.fit
  rescaled <- fmlogit(fit$y, fit$x, weights = 1e4*fit$weights, se = "HC0", method = "NR")
  expect_equal(fit$raw.estimates, rescaled$raw.estimates, tolerance = 1e-6)
  expect_equal(vcov(fit), vcov(rescaled), tolerance = 1e-6)
  expect_equal(rescaled$likelihood, 1e4*fit$likelihood, tolerance = 1e-6)
})

test_that("A zero-weight outlier does not define the reference profile or endpoints", {
  fit <- weighted.fit
  augmented <- fit
  augmented$x[1L, "x1"] <- 100
  result <- effects(augmented, effect = "discrete", varlist = "x1")
  expect_equal(result$effects, effects(fit, effect = "discrete", varlist = "x1")$effects)

  augmented$weights <- augmented$weights[-1L]
  expect_error(effects(augmented), "aligned with")
})

test_that("Tiny covariance changes preserve same-seed simulation results", {
  fit <- weighted.fit
  d <- length(fit$raw.estimates)
  fit$vcov.full <- diag(seq_len(d)/1e4)
  fit$vcov.full[1:2, 1:2] <- matrix(c(1, 0.5, 0.5, 1), nrow = 2L)/1e4
  other <- fit
  # Changing this negligible entry can reverse LAPACK's eigenvector signs.
  fit$vcov.full[1L, 1L] <- fit$vcov.full[1L, 1L] - 1e-19
  other$vcov.full[1L, 1L] <- other$vcov.full[1L, 1L] + 1e-19
  result <- effects(fit, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
  comparison <- effects(other, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
  expect_equal(result$vcov.full, comparison$vcov.full, tolerance = 1e-6)
})

test_that("Rescaling weights preserves simulated uncertainty with few clusters", {
  s <- simulatedShares(N = 80L, J = 2L, K = 3L, seed = 5L)
  weights <- exp(s$x[, "x1"]/2)
  cluster <- rep(1:2, each = 40L)
  fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, cluster = cluster, method = "BFGS")
  rescaled <- fmlogit(s$y.dirichlet, s$x, weights = 1e4*weights, cluster = cluster, method = "BFGS")
  # With two clusters the covariance is singular. Its square root can be sensitive to round-off.
  result <- effects(fit, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
  comparison <- effects(rescaled, marg.type = "aveacr", varlist = "x1", se = "KR0", R = 12L)
  expect_equal(result$vcov.full, comparison$vcov.full, tolerance = 1e-6)
})

test_that("Effects in subgroups recombine using their total observation weights", {
  fit <- weighted.fit
  group <- ifelse(fit$x[, "x1"] > 0, "positive", "negative")
  grouped <- effects(fit, marg.type = "aveacr", varlist = "x1", by = group)
  overall <- effects(fit, marg.type = "aveacr", varlist = "x1")
  weights <- tapply(fit$weights, group, sum)[as.character(grouped$evaluation$Group)]

  expect_equal(drop(grouped$effects %*% as.numeric(weights/sum(weights))),
               drop(overall$effects))
  expect_gt(max(abs(grouped$effects[, 1L] - grouped$effects[, 2L])), 1e-5)
})
