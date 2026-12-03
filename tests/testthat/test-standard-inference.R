s <- simulatedShares(N = 36L, J = 3L, K = 3L, seed = 5L)
w <- c(0, seq_len(35L))
y <- s$y.dirichlet
y[2L, ] <- NA_real_
cluster <- rep(1:2, each = 18L)
fit <- fmlogit(y, s$x, weights = w, method = "NR")
grouped <- fmlogit(y, s$x, weights = w, cluster = cluster,
                   beta0 = coef(fit), method = "NR")

test_that("Standard extractors use the retained rows and free coefficients", {
  expect_identical(names(coef(fit)), colnames(vcov(fit)))
  expect_identical(nobs(fit), 35L)
  expect_identical(weights(fit), w[-2L])
})

test_that("Links and scores respect the baseline and the estimation sample", {
  link <- predict(grouped, c(0, 0), type = "link", se.fit = TRUE)
  p <- predict(grouped, c(0, 0))
  expect_equal(link$fit, log(p/p[[1L]]))
  intercepts <- which(endsWith(names(coef(grouped)), ":(Intercept)"))
  expect_equal(unlist(link$se.fit, use.names = FALSE),
               c(0, sqrt(diag(vcov(grouped)))[intercepts]), ignore_attr = TRUE)

  scores <- predict(fit, type = "score")
  expect_equal(unname(scores[1L, ]), rep(0, ncol(scores)))
  expect_equal(colSums(scores), rep(0, ncol(scores)), tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("External sandwich methods reproduce unadjusted weighted covariances", {
  skip_if_not_installed("sandwich")
  expect_equal(predict(fit, type = "score"), sandwich::estfun(fit))
  expect_equal(sandwich::sandwich(fit), attr(summary(fit, se = "HC0"), "vcov.full"))
  external <- sandwich::vcovCL(grouped, cluster = grouped$cluster, type = "HC0", cadjust = FALSE)
  expect_equal(external, attr(summary(grouped, se = "CR0"), "vcov.full"))
})

test_that("Normal coefficient tests and intervals use the selected covariance", {
  skip_if_not_installed("lmtest")
  parm <- c("share3:x1", "share2:x2")
  for (model in list(fit, grouped)) {
    expect_equal(lmtest::coeftest(model, df = Inf), summary(model)$coefficients,
                 ignore_attr = TRUE)
    external <- lmtest::coefci(model, parm, level = 0.9, df = Inf)
    expect_equal(confint(model, parm, level = 0.9), external[parm, , drop = FALSE])
  }
})

test_that("A cross-outcome contrast works with singular cluster covariance", {
  skip_if_not_installed("car")
  contrast <- matrix(0, 1L, length(coef(fit)), dimnames = list(NULL, names(coef(fit))))
  contrast[1L, c("share2:x1", "share3:x1")] <- c(1, -1)

  expect_lt(qr(vcov(grouped))$rank, length(coef(grouped)))
  for (model in list(fit, grouped)) {
    test <- car::linearHypothesis(model, contrast, test = "Chisq")
    variance <- drop(contrast %*% vcov(model) %*% t(contrast))
    expect_equal(test$Chisq[2L], drop(contrast %*% coef(model))^2/variance)
  }
})

test_that("marginaleffects reproduces weighted comparisons with cluster covariance", {
  skip_if_not_installed("marginaleffects", minimum_version = "1.0.0")
  endpoints <- range(grouped$x[weights(grouped) > 0, "x1"])
  external <- withMarginaleffects(grouped, marginaleffects::avg_comparisons,
                                   variables = list(x1 = endpoints), wts = weights(grouped))
  native <- effects(grouped, effect = "discrete", varlist = "x1", marg.type = "aveacr", se = TRUE)
  order <- match(rownames(native$effects), external$group)
  expect_equal(external$estimate[order], unname(native$effects[, "x1"]))
  expect_equal(external$std.error[order], unname(native$se[, "x1"]), tolerance = 1e-5)
})
