correction.data <- simulatedShares(N = 36L, J = 3L, K = 3L, seed = 5L)
correction.weights <- c(0, 0, 3:36)
correction.cluster <- rep(seq_len(6L), each = 6L)
correction.fit <- fmlogit(correction.data$y.dirichlet, correction.data$x,
                         weights = correction.weights, method = "NR")

test_that("Finite-sample corrections count all six free coefficients", {
  fit <- correction.fit
  hc0 <- attr(summary(fit, se = "HC0"), "vcov.full")
  expect_equal(vcov(fit), hc0*34/28)

  grouped <- fmlogit(fit$y, fit$x, weights = fit$weights, cluster = correction.cluster,
                     beta0 = fit$raw.estimates, method = "NR")
  cr0 <- attr(summary(grouped, se = "CR0"), "vcov.full")
  expect_equal(vcov(grouped), cr0*(6/5)*(33/28), tolerance = 1e-7)

  # Each positive-weight row as its own cluster gives the HC1 correction.
  singleton <- summary(fit, se = "CR1", cluster = seq_len(nrow(fit$x)))
  expect_equal(attr(singleton, "vcov.full"), vcov(fit))

  # A zero-weight row in a new cluster cannot change the finite-sample correction.
  augmented <- grouped
  augmented$x <- rbind(grouped$x, grouped$x[1L, ])
  augmented$y <- rbind(grouped$y, grouped$y[1L, ])
  augmented$weights <- c(grouped$weights, 0)
  augmented$cluster <- c(correction.cluster, 7L)
  augmented$vcov.full <- NULL
  expect_equal(attr(summary(augmented, se = "CR1"), "vcov.full"), vcov(grouped))
})

test_that("A supplied cluster changes the covariance used for simulation", {
  fit <- correction.fit
  kr <- effects(fit, se = "KR1", cluster = correction.cluster, R = 4L)
  clustered <- summary(fit, cluster = correction.cluster)
  expect_equal(vcov(kr$model), attr(clustered, "vcov.full"))
  expect_error(effects(fit, se = "KR"), "KR0, KR1")
})

test_that("Rare outcomes and small samples warn against unreliable inference", {
  x <- data.frame(z = c(-1, 0, 1, 2), dummy = c(0, 1, 0, 1))
  p <- exp(cbind(base = 0, second = 0.2 + 0.1*x$z, third = -30 + 0.2*x$dummy))
  expect_warning(fit <- fmlogit(p/rowSums(p), x, se = "HC0", method = "NR",
                               beta0 = c(0.2, 0.1, 0, -30, 0, 0.2)), "poorly conditioned")
  expect_error(summary(fit, se = "HC1"), "more positive-weight observations")
})
