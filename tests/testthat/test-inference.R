s <- simulatedShares(N = 24L, J = 3L, K = 3L)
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
    arguments <- if (effect == "marginal") list(marg.type = "aveacr") else list(at = c(0.5, -0.25))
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
  grouped <- summary(margins, cluster = rep(1:12, each = 2L))
  expect_identical(grouped$se.method, "CR1")
  expect_identical(grouped$table$Estimate, summary(margins)$table$Estimate)
  expect_error(summary(fit, se = "CR0"), "cluster")
  expect_error(summary(fit, cluster = 1:3), "original or retained observations")
  cluster <- rep(1:12, each = 2L)
  cluster[3L] <- NA
  expect_error(summary(fit, cluster = cluster), "must not be missing")
  expect_error(summary(fit, cluster = c(2L, rep(1L, 23L))), "two clusters with positive weights")
})

test_that("A saved bootstrap refit uses whole clusters and effects use the original design", {
  plain <- inference.fit
  cluster <- rep(1:12, each = 2L)
  parallel <- if (.Platform$OS.type == "windows") "no" else "multicore"
  fit <- fmlogit(plain$y, plain$x, weights = plain$weights, cluster = cluster,
                 se = "HC0", boot = TRUE, beta0 = plain$raw.estimates, R = 4L, method = "NR",
                 parallel = parallel, ncpus = 2L, progress = FALSE)
  saved <- fit$bootstrap
  r <- which(saved$success)[1L]
  sampled <- boot::boot.array(saved$result, indices = TRUE)[r, ]
  rows <- unlist(lapply(sampled, function(g) which(cluster == g)))
  replay <- fmlogit(fit$y[rows, ], fit$x[rows, ], weights = fit$weights[rows],
                    beta0 = fit$raw.estimates, method = "NR")
  expect_equal(as.numeric(saved$estimates[1L, ]), as.numeric(replay$raw.estimates),
               tolerance = 1e-5)

  margins <- effects(fit, effect = "discrete", marg.type = "aveacr", se = "boot")
  point <- fit
  point$raw.estimates <- replay$raw.estimates
  expected <- effects(point, effect = "discrete", marg.type = "aveacr")$effects
  expect_equal(unname(margins$bootstrap.estimates[1L, ]), as.vector(expected), tolerance = 1e-5)

  # KR inference returns to the cluster covariance even after selecting bootstrap.
  kr <- effects(margins$model, se = "KR1", R = 4L)
  expect_equal(vcov(kr$model), attr(summary(fit, se = "CR1"), "vcov.full"))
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
