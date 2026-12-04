s <- simulatedShares(N = 24L, J = 3L, K = 3L, seed = 1L)
weights <- exp(s$x[, "x1"]/3)
weights[1:2] <- 0
inference.fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, method = "NR")

test_that("Intercept-only fits require an explicit term for effects", {
  s <- simulatedShares(N = 8L, J = 3L, K = 1L)
  fit <- fmlogit(s$y.dirichlet, s$x, method = "NR")
  expect_error(effects(fit), "intercept-only")
  expect_equal(as.vector(effects(fit, varlist = "(Intercept)", effect = "discrete")$effects),
               rep(0, 3L))
})

test_that("Analytical effect Jacobians predict small changes in the coefficients", {
  fit <- inference.fit
  # Different changes in every coefficient can reveal a misordered Jacobian.
  step <- 1e-5
  direction <- seq_along(fit$raw.estimates)/length(fit$raw.estimates)
  lower <- upper <- fit
  lower$raw.estimates <- fit$raw.estimates - step*direction
  upper$raw.estimates <- fit$raw.estimates + step*direction
  for (effect in c("marginal", "discrete")) {
    arguments <- if (effect == "marginal") list(marg.type = "aveacr") else list(at = c(x1 = 0.5, x2 = -0.25))
    arguments <- c(arguments, list(effect = effect, varlist = c("x2", "x1"), R = 0L))
    result <- do.call(effects, c(list(fit, se = TRUE), arguments))
    low <- do.call(effects, c(list(lower), arguments))$effects
    high <- do.call(effects, c(list(upper), arguments))$effects
    expect_equal(drop(result$jacobian %*% direction), as.vector(high - low)/(2*step),
                 tolerance = 1e-7, ignore_attr = TRUE)
  }
})

test_that("Clustering a margins summary changes uncertainty and preserves estimates", {
  fit <- inference.fit
  margins <- effects(fit)
  N <- nobs(fit)
  cluster <- rep(seq_len(ceiling(N/2L)), each = 2L, length.out = N)
  grouped <- summary(margins, cluster = cluster)
  expect_identical(grouped$se.method, "CR1")
  expect_identical(grouped$table$Estimate, summary(margins)$table$Estimate)
  expect_error(summary(fit, se = "CR0"), "cluster")
  expect_error(summary(fit, cluster = 1:3), "original or retained observations")
  cluster[3L] <- NA
  expect_error(summary(fit, cluster = cluster), "must not be missing")
  expect_error(summary(fit, cluster = c(2L, rep(1L, N-1L))), "two clusters with positive weights")
})

test_that("Bootstrap warns about discarded draws and stops when too few succeed", {
  x <- data.frame(rare = c(1, rep(0, 11L)))
  other <- 0.3 + 0.15*x$rare + seq_len(nrow(x))/100
  fit <- fmlogit(cbind(base = 1-other, other = other), x, method = "NR")

  # Samples missing the sole nonzero row cannot identify the slope.
  expect_output(expect_warning(
    result <- summary(fit, se = "boot", R = 4L, seed = 1L, print = TRUE),
    "bootstrap refits failed"), "1 failed", fixed = TRUE)
  expect_equal(result$inference$replications, 3L)
  expect_error(summary(fit, se = "boot", R = 2L, seed = 4L), "Fewer than two bootstrap")
})
