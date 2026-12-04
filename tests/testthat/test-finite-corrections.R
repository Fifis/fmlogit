test_that("Finite-sample corrections use positive weights and count every outcome's coefficients", {
  s <- simulatedShares(N = 36L, J = 3L, K = 3L, seed = 5L)
  weights <- c(0, 0, 3:36)
  cluster <- rep(1:6, each = 6L)
  fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, method = "NR")
  grouped <- fmlogit(fit$y, fit$x, weights = weights, cluster = cluster,
                     beta0 = coef(fit), method = "NR")
  N <- sum(weights(fit) > 0)
  d <- length(coef(fit))
  G <- length(unique(grouped$cluster))
  hc0 <- attr(summary(fit, se = "HC0"), "vcov.full")
  cr0 <- attr(summary(grouped, se = "CR0"), "vcov.full")
  expect_equal(vcov(fit), hc0*N/(N-d))
  expect_equal(vcov(grouped), cr0*(G/(G-1))*((N-1)/(N-d)))

  # Each positive-weight row as its own cluster gives the HC1 correction.
  singleton <- summary(fit, se = "CR1", cluster = seq_len(nrow(fit$x)))
  expect_equal(attr(singleton, "vcov.full"), vcov(fit))

  # A zero-weight row in a new cluster cannot change the finite-sample correction.
  augmented <- grouped
  augmented$x <- rbind(grouped$x, grouped$x[1L, ])
  augmented$y <- rbind(grouped$y, grouped$y[1L, ])
  augmented$weights <- c(weights(grouped), 0)
  augmented$cluster <- c(grouped$cluster, G+1L)
  augmented$vcov.full <- NULL
  expect_equal(attr(summary(augmented, se = "CR1"), "vcov.full"), vcov(grouped))

  kr <- effects(fit, se = "KR1", cluster = grouped$cluster, R = 4L)
  expect_equal(vcov(kr$model), vcov(grouped))
  expect_error(effects(fit, se = "KR"), "KR0, KR1")
})

test_that("Rare outcomes and small samples warn against unreliable inference", {
  x <- data.frame(z = c(-1, 0, 1, 2), dummy = c(0, 1, 0, 1))
  p <- exp(cbind(base = 0, second = 0.2 + 0.1*x$z, third = -30 + 0.2*x$dummy))
  expect_warning(fit <- fmlogit(p/rowSums(p), x, se = "HC0", method = "NR",
                               beta0 = c(0.2, 0.1, 0, -30, 0, 0.2)), "poorly conditioned")
  expect_error(summary(fit, se = "HC1"), "more positive-weight observations")
})
