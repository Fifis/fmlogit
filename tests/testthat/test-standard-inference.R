s <- simulatedShares(N = 36L, J = 3L, K = 3L, seed = 5L)
w <- c(0, seq_len(35L))
y <- s$y.dirichlet
y[2L, ] <- NA_real_
cluster <- rep(1:2, each = 18L)
fit <- fmlogit(y, s$x, weights = w, method = "NR")
grouped <- fmlogit(y, s$x, weights = w, cluster = cluster,
                   beta0 = coef(fit), method = "NR")

test_that("Extractors, links and scores respect the retained rows and baseline", {
  expect_identical(names(coef(fit)), colnames(vcov(fit)))
  expect_identical(nobs(fit), fit$n.original - 1L)

  at <- rep(0, ncol(fit$x) - 1L)
  link <- predict(grouped, at, type = "link", se.fit = TRUE)
  p <- predict(grouped, at)
  intercepts <- endsWith(names(coef(grouped)), ":(Intercept)")
  expect_equal(link$fit, log(p/p[[1L]]))
  expect_equal(unlist(link$se.fit, use.names = FALSE),
               c(0, sqrt(diag(vcov(grouped)))[intercepts]), ignore_attr = TRUE)

  scores <- predict(fit, type = "score")
  expect_true(all(scores[weights(fit) == 0, ] == 0))
  expect_equal(unname(colSums(scores)), rep(0, ncol(scores)), tolerance = 1e-4)
})

test_that("External sandwich methods reproduce unadjusted weighted covariances", {
  skip_if_not_installed("sandwich")
  expect_equal(sandwich::sandwich(fit), attr(summary(fit, se = "HC0"), "vcov.full"))
  external <- sandwich::vcovCL(grouped, cluster = grouped$cluster, type = "HC0", cadjust = FALSE)
  expect_equal(external, attr(summary(grouped, se = "CR0"), "vcov.full"))
})

test_that("Normal coefficient tests and intervals use the selected covariance", {
  skip_if_not_installed("lmtest")
  fit <- grouped
  parm <- c("share3:x1", "share2:x2")
  expect_equal(lmtest::coeftest(fit, df = Inf), summary(fit)$coefficients, ignore_attr = TRUE)
  expect_equal(confint(fit, parm, level = 0.9),
               lmtest::coefci(fit, parm, level = 0.9, df = Inf)[parm, , drop = FALSE])
})

test_that("A cross-outcome contrast works with singular cluster covariance", {
  skip_if_not_installed("car")
  fit <- grouped
  contrast <- matrix(0, 1L, length(coef(fit)), dimnames = list(NULL, names(coef(fit))))
  contrast[1L, c("share2:x1", "share3:x1")] <- c(1, -1)

  expect_lt(qr(vcov(fit))$rank, length(coef(fit)))
  test <- car::linearHypothesis(fit, contrast, test = "Chisq")
  variance <- drop(contrast %*% vcov(fit) %*% t(contrast))
  expect_equal(test$Chisq[2L], drop(contrast %*% coef(fit))^2/variance)
})

test_that("marginaleffects reproduces weighted comparisons with cluster covariance", {
  skip_if_not_installed("marginaleffects", minimum_version = "1.0.0")
  fit <- grouped
  endpoints <- range(fit$x[weights(fit) > 0, "x1"])
  external <- withMarginaleffects(fit, marginaleffects::avg_comparisons,
                                   variables = list(x1 = endpoints), wts = weights(fit))
  native <- effects(fit, effect = "discrete", varlist = "x1", marg.type = "aveacr", se = TRUE)
  order <- match(rownames(native$effects), external$group)
  expect_equal(external$estimate[order], unname(native$effects[, "x1"]))
  expect_equal(external$std.error[order], unname(native$se[, "x1"]), tolerance = 1e-5)
})
