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

test_that("Seeded discrete changes at a profile preserve an absent caller seed", {
  fit <- margins.fit
  old.seed <- .Random.seed
  on.exit(assign(".Random.seed", old.seed, envir = .GlobalEnv), add = TRUE)
  set.seed(123)
  caller <- effects(fit, effect = "discrete", at = c(0, 1), se = "KR0", seed = NULL, R = 8L)
  rm(".Random.seed", envir = .GlobalEnv)
  local <- effects(fit, effect = "discrete", at = c(0, 1), se = "KR0", seed = 123, R = 8L)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  expect_identical(local$vcov.full, caller$vcov.full)
})

test_that("Krinsky-Robb rejects a covariance with negative variance", {
  fit <- margins.fit
  fit$vcov.full[1L, 1L] <- -1
  expect_error(effects(fit, se = "KR0", R = 4L), "positive semidefinite")
  fit$vcov.full[1L, 2L] <- 1
  expect_error(effects(fit, se = "HC0"), "symmetric")
})

test_that("Invalid effect requests report which setting to correct", {
  fit <- margins.fit
  expect_error(effects(fit, varlist = "absent"), "Unrecognised covariate")
  expect_error(effects(fit, at = 0), "excluding the intercept")
  expect_error(effects(fit, at = c(0, 1), marg.type = "aveacr"), "only supported")
  expect_error(effects(fit, se = "KR0", R = 1L), "at least two")
  expect_error(effects(fit, se = "KR0", seed = 1.5, R = 4L), "integer or NULL")
})

test_that("Explicit endpoints and repeat profiles share the correct covariance", {
  fit <- margins.fit
  at <- data.frame(indicator = c(0, 0, 1), row.names = c("low", "repeat", "high"))
  ends <- rbind(c(-0.2, 0.4), c(-0.2, 0.4), c(0.2, 0.8))
  result <- effects(fit, effect = "discrete", varlist = "income", at = at,
                    endpoints = list(income = ends), se = "HC0")

  low <- data.frame(income = ends[, 1L], indicator = at$indicator)
  high <- data.frame(income = ends[, 2L], indicator = at$indicator)
  share.diff <- as.matrix(predict(fit, high) - predict(fit, low))
  expect_equal(unname(result$effects), unname(t(share.diff)))

  J <- nrow(result$effects)
  contrast <- cbind(diag(J), -diag(J), matrix(0, J, J))
  expect_equal(contrast %*% vcov(result) %*% t(contrast), matrix(0, J, J))
  expect_equal(summary(result, se = "HC1")$table$Estimate, summary(result)$table$Estimate)
})
