correctionFit <- function(...) {
  s <- simulatedShares(N = 60L, J = 3L, K = 3L, seed = 13L)
  weights <- seq_len(nrow(s$x))
  weights[1:2] <- 0
  fmlogit(s$y.dirichlet, s$x, weights = weights, method = "BFGS",
          print.level = 0L, ...)
}

test_that("HC1 and CR1 scale the full joint covariance by their stated factors", {
  fit <- correctionFit()
  N <- sum(fit$weights > 0)
  d <- length(fit$raw.estimates)
  cluster <- rep(seq_len(10), each = 6L)
  hc0 <- attr(summary(fit, se = "HC0"), "vcov.full")
  expect_identical(fit$se.method, "HC1")
  expect_equal(vcov(fit), hc0*N/(N-d))
  legacy <- correctionFit(se = "HC0")
  legacy$se.method <- NULL
  expect_identical(summary(legacy)$se.method, "HC0")

  grouped <- correctionFit(cluster = cluster)
  cr0 <- attr(summary(grouped, se = "CR0"), "vcov.full")
  G <- grouped$n.clusters
  expect_identical(grouped$se.method, "CR1")
  expect_equal(vcov(grouped), cr0*G/(G-1)*(N-1)/(N-d))
  expect_equal(vcov(grouped), attr(summary(fit, se = "CR1", cluster = cluster), "vcov.full"))
  singleton <- summary(fit, se = "CR1", cluster = seq_len(nrow(fit$x)))
  expect_equal(attr(singleton, "vcov.full"), vcov(fit))

  # A zero-weight row or cluster adds no information or correction degrees of freedom.
  augmented <- grouped
  augmented$x <- rbind(grouped$x, grouped$x[1L, ])
  augmented$y <- rbind(grouped$y, grouped$y[1L, ])
  augmented$weights <- c(grouped$weights, 0)
  augmented$cluster <- c(cluster, 11L)
  augmented$vcov.full <- NULL
  for (method in c("HC1", "CR1")) {
    expect_equal(attr(summary(augmented, se = method), "vcov.full"),
                 attr(summary(grouped, se = method), "vcov.full"))
  }
})

test_that("Analytical effect and valued-aggregate uncertainty inherit the correction", {
  fit <- correctionFit(cluster = rep(seq_len(10), each = 6L))
  N <- sum(fit$weights > 0)
  d <- length(fit$raw.estimates)
  for (family in c("HC", "CR")) {
    factor <- if (family == "HC") N/(N-d) else 10/9*(N-1)/(N-d)
    uncorrected <- effects(fit, marg.type = "aveacr", se = paste0(family, "0"))
    corrected <- effects(fit, marg.type = "aveacr", se = paste0(family, "1"))
    expect_equal(corrected$effects, uncorrected$effects)
    expect_equal(corrected$vcov.full, uncorrected$vcov.full*factor)
    expect_equal(corrected$se, uncorrected$se*sqrt(factor))
    expect_equal(attr(summary(corrected), "vcov.full"), corrected$vcov.full)
    values <- c(0, 10, 25)
    expect_equal(wtp(corrected, values)$vcov.full,
                 wtp(uncorrected, values)$vcov.full*factor)
  }
  expect_identical(effects(fit, se = TRUE)$se.method, "CR1")
})

test_that("KR0 and KR1 use the corresponding analytical coefficient covariance", {
  cluster <- rep(seq_len(10), each = 6L)
  for (family in c("HC", "CR")) {
    fit <- correctionFit(cluster = cluster, se = paste0(family, "1"))
    for (correction in 0:1) {
      method <- paste0(family, correction)
      result <- effects(fit, se = paste0("KR", correction), R = 12L)
      expect_identical(result$coefficient.se.method, method)
      expect_equal(vcov(result$model), attr(summary(fit, se = method), "vcov.full"))
    }
  }
  fit <- correctionFit(cluster = cluster, se = "HC1")
  expect_identical(effects(fit, se = "KR1", cluster = cluster, R = 12L)$coefficient.se.method,
                   "CR1")
  legacy <- correctionFit(cluster = cluster, se = "CR0")
  legacy$se.method <- "CR"
  expect_identical(effects(legacy, se = "KR1", R = 12L)$coefficient.se.method, "CR1")

  # A bootstrap-selected fit still uses HC/CR, rather than bootstrap covariance, for KR.
  for (groups in list(NULL, cluster)) {
    fit <- correctionFit(cluster = groups, se = "boot", R = 8L)
    saved <- fit$bootstrap
    family <- if (is.null(groups)) "HC" else "CR"
    for (correction in 0:1) {
      method <- paste0(family, correction)
      result <- effects(fit, se = paste0("KR", correction), R = 12L)
      expect_identical(result$coefficient.se.method, method)
      expect_equal(vcov(result$model), attr(summary(fit, se = method), "vcov.full"))
      expect_identical(result$model$bootstrap, saved)
    }
  }
})

test_that("Corrected covariance requires more observations than free parameters", {
  x <- data.frame(z = c(-1, 0, 1, 2), dummy = c(0, 1, 0, 1))
  p <- exp(cbind(base = 0, second = 0.2 + 0.1*x$z, third = -0.3 + 0.2*x$dummy))
  fit <- fmlogit(p/rowSums(p), x, se = "HC0", method = "NR", print.level = 0L)
  expect_true(all(is.finite(vcov(fit))))
  expect_error(summary(fit, se = "HC1"), "observations|parameters|N")
  expect_error(summary(fit, se = "CR1", cluster = c(1, 1, 2, 2)), "observations|parameters|N")
  expect_error(summary(fit, se = "HC"))
  expect_error(effects(fit, se = "KR"))
})
