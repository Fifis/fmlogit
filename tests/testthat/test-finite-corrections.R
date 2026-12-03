correction.data <- simulatedShares(N = 36L, J = 3L, K = 3L, seed = 5L)
correction.weights <- seq_len(nrow(correction.data$x))
correction.weights[1:2] <- 0
correction.cluster <- rep(seq_len(6L), each = 6L)

correctionFit <- function(cluster = NULL) {
  fmlogit(correction.data$y.dirichlet, correction.data$x,
          weights = correction.weights, cluster = cluster,
          method = "NR")
}
correction.fit <- correctionFit()
correction.grouped <- correctionFit(correction.cluster)

test_that("HC1 and CR1 scale the full joint covariance by their stated factors", {
  fit <- correction.fit
  N <- sum(fit$weights > 0)
  d <- length(fit$raw.estimates)
  cluster <- correction.cluster
  hc0 <- attr(summary(fit, se = "HC0"), "vcov.full")
  expect_identical(fit$se.method, "HC1")
  expect_equal(vcov(fit), hc0*N/(N-d))

  grouped <- correction.grouped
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
  augmented$cluster <- c(cluster, G+1L)
  augmented$vcov.full <- NULL
  for (method in c("HC1", "CR1")) {
    expect_equal(attr(summary(augmented, se = method), "vcov.full"),
                 attr(summary(grouped, se = method), "vcov.full"))
  }
})

test_that("Analytical effect and valued-aggregate uncertainty inherit the correction", {
  fit <- correction.grouped
  N <- sum(fit$weights > 0)
  d <- length(fit$raw.estimates)
  G <- fit$n.clusters
  for (family in c("HC", "CR")) {
    factor <- if (family == "HC") N/(N-d) else G/(G-1)*(N-1)/(N-d)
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
  for (fit in list(correction.fit, correction.grouped)) {
    family <- if (is.null(fit$cluster)) "HC" else "CR"
    for (correction in 0:1) {
      method <- paste0(family, correction)
      result <- effects(fit, se = paste0("KR", correction), R = 4L)
      expect_identical(result$coefficient.se.method, method)
      expect_equal(vcov(result$model), attr(summary(fit, se = method), "vcov.full"))
    }

    # KR uses HC/CR even when the fit selects bootstrap covariance.
    boot <- modelInference(fit, se = "boot", R = 4L)
    result <- effects(boot, se = "KR1", R = 4L)
    expect_equal(vcov(result$model), vcov(fit))
    expect_identical(result$model$bootstrap, boot$bootstrap)
  }
  result <- effects(correction.fit, se = "KR1", cluster = correction.cluster, R = 4L)
  expect_identical(result$coefficient.se.method, "CR1")
})

test_that("Corrected covariance requires more observations than free parameters", {
  x <- data.frame(z = c(-1, 0, 1, 2), dummy = c(0, 1, 0, 1))
  p <- exp(cbind(base = 0, second = 0.2 + 0.1*x$z, third = -0.3 + 0.2*x$dummy))
  fit <- fmlogit(p/rowSums(p), x, se = "HC0", method = "NR")
  expect_true(all(is.finite(vcov(fit))))
  expect_error(summary(fit, se = "HC1"), "observations|parameters|N")
  expect_error(summary(fit, se = "CR1", cluster = c(1, 1, 2, 2)), "observations|parameters|N")
  expect_error(summary(fit, se = "HC"))
  expect_error(effects(fit, se = "KR"))
})
