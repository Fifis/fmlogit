diagnosticModel <- function(binary = FALSE, weights = NULL) {
  i <- seq_len(40)
  x <- data.frame(income = seq(-1, 1, length.out = 40), urban = rep(0:1, 20))
  base <- 0.2 + 0.04*x$income + 0.02*sin(i)
  other <- 0.35 - 0.02*x$income + 0.03*x$urban
  y <- cbind(base = base, other = other, third = 1 - base - other)
  y[1:4, ] <- rbind(c(1, 0, 0), c(0, 0.4, 0.6), c(0, 1, 0), c(0, 0, 1))
  if (binary) y <- cbind(base = y[, "base"], other = 1 - y[, "base"])
  fmlogit(y, x, weights = weights, method = "NR", print.level = 0L)
}

test_that("multinomial diagnostics follow weighted compositional definitions", {
  weights <- seq_len(40)
  fit <- diagnosticModel(weights = weights)
  info <- modelFitStatistics(fit)
  a <- weights/mean(weights)
  y <- fit$y
  p <- fit$fitted.values
  observed <- colSums(y*a)/sum(a)
  positive <- y > 0
  null <- matrix(observed, nrow(y), ncol(y), byrow = TRUE)
  expect_equal(info$deviance,
               2*sum((y*a)[positive]*log(y[positive]/p[positive])))
  expect_equal(info$null.deviance,
               2*sum((y*a)[positive]*log(y[positive]/null[positive])))
  expect_equal(info$response[, "Observed"], observed)
  expect_equal(info$response[, "Fitted"], colSums(p*a)/sum(a))
  expect_equal(info$response[, "RMSE"], sqrt(colSums((y-p)^2*a)/sum(a)))
  expect_equal(info$response[, "Pr(y=0)"], colSums((y == 0)*a)/sum(a))
  expect_equal(info$response[, "Pr(y=1)"], colSums((y == 1)*a)/sum(a))
  expect_equal(c(info$rank, info$df.null, info$df.residual), c(6, 78, 74))
  expect_equal(info$aic, -2*fit$likelihood + 2*length(fit$raw.estimates))

  # A null share can be zero, and finite logits can underflow on the share scale.
  boundary <- fit
  boundary$y[, "third"] <- 0
  boundary$y[, "other"] <- 1 - boundary$y[, "base"]
  boundary$raw.estimates[] <- 0
  boundary$raw.estimates[1L] <- -1000
  boundary.info <- modelFitStatistics(boundary)
  expect_true(is.finite(boundary.info$null.deviance))
  expect_true(is.finite(boundary.info$deviance))
})

test_that("binary diagnostics match quasi-binomial GLMs and ignore weight scale", {
  weights <- c(0, rep(1:3, 13))
  fit <- diagnosticModel(binary = TRUE, weights = weights)
  info <- modelFitStatistics(fit)
  a <- weights/mean(weights[weights > 0])
  reference <- glm(fit$y[, "other"] ~ fit$x[, -1L],
                   weights = a, family = quasibinomial())
  expect_equal(info$deviance, reference$deviance, tolerance = 1e-7)
  expect_equal(info$null.deviance, reference$null.deviance, tolerance = 1e-7)
  expect_equal(info$df.residual, reference$df.residual)
  expect_equal(info$df.null, reference$df.null)
  scaled <- fit
  scaled$weights <- weights*100
  scaled$likelihood <- fit$likelihood*100
  scaled.info <- modelFitStatistics(scaled)
  expect_equal(scaled.info$aic, -2*scaled$likelihood + 2*info$rank)
  scaled.info$aic <- info$aic
  expect_equal(scaled.info, info)

  extra <- fit
  extra$y <- rbind(extra$y, c(0, 1))
  extra$x <- rbind(extra$x, extra$x[1L, ])
  extra$weights <- c(weights, 0)
  extra.info <- modelFitStatistics(extra)
  expect_equal(extra.info$nobs, info$nobs + 1L)
  extra.info$nobs <- info$nobs
  expect_equal(extra.info, info)
})

test_that("omnibus Wald inference uses the selected nonsingular covariance", {
  fit <- diagnosticModel()
  info <- modelFitStatistics(fit)
  slopes <- c(2L, 3L, 5L, 6L)
  b <- fit$raw.estimates[slopes]
  expected <- drop(crossprod(b, solve(fit$vcov.full[slopes, slopes], b)))
  expect_equal(info$wald$statistic, expected)
  expect_equal(info$wald$parameter, 4L)
  expect_equal(info$wald$p.value, pchisq(expected, 4L, lower.tail = FALSE))
  fit$vcov.full <- fit$vcov.full*4
  expect_equal(modelFitStatistics(fit)$wald$statistic, expected/4)
  fit$vcov.full[,] <- 0
  unavailable <- modelFitStatistics(fit)$wald
  expect_true(is.na(unavailable$statistic))
  expect_true(is.na(unavailable$p.value))
  expect_equal(unavailable$parameter, 4L)

  null <- fmlogit(fit$y, data.frame(constant = rep(1, nrow(fit$y))),
                  method = "NR", print.level = 0L)
  expect_equal(modelFitStatistics(null)$wald,
               list(statistic = NA_real_, parameter = 0L, p.value = NA_real_))
})

test_that("round-off cannot make a rank-one covariance support a joint Wald test", {
  fit <- diagnosticModel(binary = TRUE)
  covariance <- matrix(c(1, 1, 1, 1 + .Machine$double.eps), 2L)
  expect_silent(chol(covariance))
  fit$vcov.full[2:3, 2:3] <- covariance
  expect_true(is.na(modelFitStatistics(fit)$wald$statistic))
})
