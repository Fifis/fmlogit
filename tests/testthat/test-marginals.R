s <- simulatedShares(N = 36L, J = 3L, K = 3L, seed = 3L)
s$x[, 3L] <- as.integer(s$x[, 3L] > 0)
colnames(s$x)[-1L] <- c("income", "indicator")
colnames(s$y.multinom) <- c("reference", "second", "third")
margins.fit <- fmlogit(s$y.multinom, s$x, se = "HC0", method = "NR")

test_that("Average marginal effects agree with small changes in predictions", {
  fit <- margins.fit
  step <- 1e-5
  x.low <- x.high <- fit$x[, -1L, drop = FALSE]
  x.low[, "income"] <- x.low[, "income"] - step
  x.high[, "income"] <- x.high[, "income"] + step
  expected <- colMeans(predict(fit, x.high) - predict(fit, x.low))/(2*step)
  result <- effects(fit, marg.type = "aveacr", varlist = "income")
  expect_equal(drop(result$effects), expected, tolerance = 1e-7)
})

test_that("A dummy's average discrete effect changes it from zero to one", {
  fit <- margins.fit
  x.zero <- x.one <- fit$x[, -1L, drop = FALSE]
  x.zero[, "indicator"] <- 0
  x.one[, "indicator"] <- 1
  expected <- colMeans(predict(fit, x.one) - predict(fit, x.zero))
  result <- effects(fit, effect = "discrete", marg.type = "aveacr", varlist = "indicator")
  expect_equal(drop(result$effects), expected, tolerance = 1e-8)
})

test_that("Positive covariance between outcome slopes increases baseline uncertainty", {
  fit <- margins.fit
  slopes <- c("second:income", "third:income")
  fit$vcov.full[, ] <- 0
  fit$vcov.full[slopes, slopes] <- diag(2)/1e4
  independent <- effects(fit, varlist = "income", at = c(0, 0), se = "HC0")

  fit$vcov.full[slopes, slopes] <- matrix(c(1, 0.85, 0.85, 1), nrow = 2L)/1e4
  correlated <- effects(fit, varlist = "income", at = c(0, 0), se = "HC0")
  expect_gt(correlated$se["reference", "income"], independent$se["reference", "income"])
})

test_that("Krinsky-Robb standard errors agree with the delta method", {
  object <- margins.fit
  # Small coefficient uncertainty makes the delta approximation accurate.
  object$vcov.full <- object$vcov.full/100
  delta <- effects.fmlogit(object, marg.type = "aveacr", varlist = "income", se = "HC0")
  kr <- effects.fmlogit(object, marg.type = "aveacr", varlist = "income", se = "KR0", R = 40L)
  expect_lt(max(abs(kr$se/delta$se - 1)), 0.35)
})

test_that("Local and caller-supplied Krinsky-Robb seeds produce the same draws", {
  fit <- margins.fit
  set.seed(123)
  old.seed <- .Random.seed
  local <- effects(fit, se = "KR0", seed = 123, R = 8L)
  expect_identical(.Random.seed, old.seed)
  caller <- effects(fit, se = "KR0", seed = NULL, R = 8L)
  expect_identical(local$vcov.full, caller$vcov.full)
})

test_that("Krinsky-Robb rejects a covariance with negative variance", {
  fit <- margins.fit
  fit$vcov.full[1L, 1L] <- -1
  expect_error(effects(fit, se = "KR0", R = 4L), "positive semidefinite")
})
