x <- data.frame(income = seq(-1, 1, length.out = 40L), urban = rep(0:1, 20L))
base <- 0.2 + 0.04*x$income + 0.02*sin(seq_len(nrow(x)))
other <- 0.35 - 0.02*x$income + 0.03*x$urban
y <- cbind(base = base, other = other, third = 1 - base - other)
y[1:4, ] <- rbind(c(1, 0, 0), c(0, 0.4, 0.6), c(0, 1, 0), c(0, 0, 1))
weights <- c(0, rep(1:3, 13))
fit.binary <- fmlogit(cbind(base = y[, "base"], other = 1 - y[, "base"]),
                      x, weights = weights, method = "NR", se = "HC0")

test_that("Binary diagnostics match a weighted quasi-binomial GLM", {
  info <- summary(fit.binary)
  reference <- glm(fit.binary$y[, "other"] ~ fit.binary$x[, -1L],
                   weights = weights/mean(weights[weights > 0]), family = quasibinomial())
  fields <- c("deviance", "null.deviance", "df.residual", "df.null")
  expect_equal(info[fields], reference[fields], tolerance = 1e-7)

  # An older saved fit can lack optimiser and inference labels.
  scaled <- fit.binary
  scaled$optimiser <- scaled$se.method <- NULL
  scaled$weights <- weights*100
  expect_equal(summary(scaled)[c(fields, "se.method")], info[c(fields, "se.method")])
})

test_that("Zero shares and underflowed fitted shares leave deviance finite", {
  fit <- fmlogit(y, x, method = "NR")
  fit$y[, "third"] <- 0
  fit$y[, "other"] <- 1 - fit$y[, "base"]
  fit$raw.estimates[] <- 0
  fit$raw.estimates[1L] <- -1000
  info <- summary(fit)
  expect_true(all(is.finite(c(info$null.deviance, info$deviance))))
})

test_that("Wald inference responds to covariance scale and rejects numerical rank deficiency", {
  fit <- fit.binary
  info <- summary(fit)$wald
  fit$vcov.full <- fit$vcov.full*4
  expect_equal(summary(fit)$wald$statistic, info$statistic/4)

  # Cholesky can succeed on this numerically rank-one slope covariance.
  fit$vcov.full[2:3, 2:3] <- matrix(c(1, 1, 1, 1 + .Machine$double.eps), 2L)
  expect_output(summary(fit, print = TRUE), "Wald test of slopes: unavailable", fixed = TRUE)
})
