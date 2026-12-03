test_that("Starting coefficients match the processed design", {
  s <- simulatedShares(N = 300L, J = 3, K = 5, seed = 1)
  theta.init <- initEst(s$y.multinom, s$x)
  expect_length(theta.init, 2L*ncol(s$x))
  expect_true(all(is.finite(theta.init)))

  fit <- fmlogit(s$y.multinom, s$x, beta0 = theta.init, print.level = 0)
  expect_equal(colnames(fit$x), colnames(s$x))
  expect_true(all(fit$coefficient[1L, ] == 0))
  expect_equal(dim(fit$coefficient), c(3L, 5L))
  expect_equal(dim(fit$vcov.full), c(10L, 10L))
  expect_equal(fit$vcov.full, t(fit$vcov.full), tolerance = 1e-10)
  expect_equal(stats::vcov(fit), fit$vcov.full)
  expect_equal(rowSums(fit$fitted.values), rep(1, nrow(s$x)), tolerance = 1e-12)
  expect_true(fit$conv.code %in% c(0L, 1L, 2L, 8L))
  expect_true(all(is.finite(fit$raw.estimates)))
})

test_that("Intercept-only starting values reproduce the mean-share ratio", {
  y <- cbind(base = c(0.2, 0.3, 0.4), other = c(0.8, 0.7, 0.6))
  theta.init <- initEst(y, matrix(1, nrow = nrow(y), ncol = 1L))
  expect_equal(unname(theta.init), qlogis(mean(y[, "other"])), tolerance = 1e-8)
  expect_identical(names(theta.init), "other:(Intercept)")
})

test_that("Both multinomial and Dirichlet shares can be fitted", {
  s <- simulatedShares(N = 300L, J = 3, K = 5, seed = 1)
  for (y in list(s$y.dirichlet, s$y.multinom)) {
    fit <- fmlogit(y, s$x, print.level = 0)
    expect_true(all(is.finite(fit$coefficient)))
    expect_equal(rowSums(fit$fitted.values), rep(1, nrow(y)), tolerance = 1e-12)
    expect_equal(length(fit$vcov), ncol(y))
    expect_equal(names(fit$estimates), colnames(y)[-1L])
  }
})

test_that("Rescaling relative observation weights leaves HC0 inference unchanged", {
  s <- simulatedShares(N = 300L, J = 3, K = 5, seed = 1)
  set.seed(123)
  weights <- runif(nrow(s$y.dirichlet), 0.5, 2)  # Relative observation weights
  fit1 <- fmlogit(s$y.dirichlet, s$x, weights = weights, se = "HC0", print.level = 0)
  fit2 <- fmlogit(s$y.dirichlet, s$x, weights = 10*weights, beta0 = fit1$raw.estimates, se = "HC0", print.level = 0)
  expect_equal(fit1$raw.estimates, fit2$raw.estimates, tolerance = 1e-3)
  expect_equal(fit1$vcov.full, fit2$vcov.full, tolerance = 1e-3)
})

test_that("Weights remain aligned when incomplete observations are removed", {
  s <- simulatedShares(N = 200L, J = 3, K = 5, seed = 1)
  y <- s$y.multinom
  x <- s$x
  y[3L, 2L] <- NA_real_
  x[5L, 2L] <- NA_real_
  cluster <- rep(letters[1:10], each = 20L)
  cluster[7L] <- NA_character_
  weights <- seq_len(nrow(y))/nrow(y)
  fit <- fmlogit(y, x, weights = weights, cluster = cluster, print.level = 0)
  expect_equal(fit$row.no, setdiff(seq_len(nrow(y)), c(3L, 5L, 7L)))
  expect_equal(fit$weights, weights[fit$row.no])
  expect_equal(fit$cluster, cluster[fit$row.no])
})

test_that("Rank-deficient designs and invalid shares are rejected", {
  s <- simulatedShares(N = 300L, J = 3, K = 5, seed = 1)
  x.bad <- cbind(s$x, duplicate = s$x[, 2L])
  expect_error(fmlogit(s$y.multinom, x.bad, print.level = 0), "rank-deficient")
  y.bad <- s$y.multinom
  y.bad[1L, 1L] <- 2
  expect_error(fmlogit(y.bad, s$x, print.level = 0), "greater than one")
})

test_that("Joint observation and cluster covariances match an independent Hessian", {
  s <- simulatedShares(N = 200L, J = 3, K = 5, seed = 1)
  weights <- ifelse(s$x[, "x1"] > 0, 3, 1)
  fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, se = "HC0", print.level = 0)
  x <- fit$x
  y <- fit$y
  weights <- fit$weights
  J <- ncol(y)
  K <- ncol(x)
  p <- fit$fitted.values

  scores <- do.call(cbind, lapply(seq.int(2L, J), function(j) {
    x * (weights * (y[, j] - rowSums(y)*p[, j]))
  }))

  # An independent objective checks the analytic joint covariance.
  loglik <- function(theta) {
    beta <- rbind(rep(0, K), matrix(theta, nrow = J-1L, ncol = K, byrow = TRUE))
    eta <- tcrossprod(x, beta)
    shift <- apply(eta, 1L, max)
    log.denom <- shift + log(rowSums(exp(sweep(eta, 1L, shift, FUN = "-"))))
    sum(weights * (rowSums(y*eta) - rowSums(y)*log.denom))
  }
  bread.num <- -stats::optimHess(fit$raw.estimates, fn = loglik)
  bread.inv <- solve(bread.num)
  vcov.num <- bread.inv %*% crossprod(scores) %*% bread.inv
  expect_equal(unname(fit$vcov.full), unname(vcov.num), tolerance = 1e-4)

  # Cluster membership changes inference, but not the coefficient estimates.
  cluster <- rep(seq_len(20L), each = 10L)
  grouped <- fmlogit(y, x, weights = weights, cluster = cluster, se = "CR0", print.level = 0)
  expect_equal(grouped$raw.estimates, fit$raw.estimates, tolerance = 1e-8)
  cluster.scores <- rowsum(scores, cluster)
  vcov.num <- bread.inv %*% crossprod(cluster.scores) %*% bread.inv
  expect_equal(unname(stats::vcov(grouped)), unname(vcov.num), tolerance = 1e-4)

  # A separate cluster for every observation recovers the uncorrected HC0 result.
  singleton <- fmlogit(y, x, weights = weights, cluster = seq_len(nrow(y)), se = "CR0", print.level = 0)
  expect_equal(stats::vcov(singleton), stats::vcov(fit), tolerance = 1e-8)
})

test_that("Cluster inference needs at least two positive-weight groups", {
  s <- simulatedShares(N = 100L, J = 3, K = 3)
  expect_error(fmlogit(s$y.dirichlet, s$x, cluster = 1:2, print.level = 0), "cluster")
  cluster <- c("zero weight", rep("positive weight", 99L))
  weights <- c(0, rep(1, 99L))
  expect_error(fmlogit(s$y.dirichlet, s$x, weights = weights, cluster = cluster,
                       print.level = 0), "cluster")
})

test_that("Small share-rounding errors are renormalised with a warning", {
  s <- simulatedShares(N = 100L, J = 3, K = 3)
  y <- s$y.dirichlet

  y[1L, ] <- y[1L, ] * (1 + 1e-3)
  expected <- y/rowSums(y)
  expect_warning(fit <- fmlogit(y, s$x, print.level = 0), "normalis")
  expect_equal(fit$y, expected, tolerance = 1e-15)
  expect_warning(theta.init <- initEst(y, s$x), "normalis")
  expect_equal(theta.init, initEst(expected, s$x), tolerance = 1e-10)

  y[1L, ] <- 0
  expect_error(fmlogit(y, s$x, print.level = 0), "all zero prob")
})

test_that("The former X argument remains available with a deprecation warning", {
  s <- simulatedShares(N = 100L, J = 3, K = 3)
  fit <- fmlogit(s$y.dirichlet, x = s$x, print.level = 0)
  expect_warning(old <- fmlogit(s$y.dirichlet, X = s$x, print.level = 0), "[Dd]eprecat")
  expect_equal(old$raw.estimates, fit$raw.estimates, tolerance = 1e-8)
  expect_error(fmlogit(s$y.dirichlet, x = s$x, X = s$x, print.level = 0), "both|only one")
})

test_that("Fitted shares and response residuals are consistent", {
  s <- simulatedShares(N = 300L, J = 3, K = 5, seed = 1)
  fit <- fmlogit(s$y.dirichlet, s$x, print.level = 0L)
  p <- as.matrix(fitted(fit))
  expect_equal(p, fit$fitted.values)
  expect_equal(as.matrix(predict(fit)), p)
  expect_equal(as.matrix(residuals(fit)), fit$y - p)
  expect_equal(as.numeric(rowSums(residuals(fit))), rep(0, nrow(fit$y)), tolerance = 1e-12)
})

test_that("Predictions recover known multinomial shares and honour new coefficients", {
  s <- simulatedShares(N = 300L, J = 3, K = 5, seed = 1)
  fit <- fmlogit(s$y.multinom, s$x, print.level = 0L)
  newdata <- s$x[1:3, -1L, drop = FALSE]

  p <- predict(fit, newdata = newdata, newbeta = s$beta)
  expect_equal(unname(as.matrix(p)), unname(s$p[1:3, ]), tolerance = 1e-12)

  p <- predict(fit, newdata = newdata[1L, ], newbeta = s$beta)
  expect_equal(as.numeric(p[1L, ]), as.numeric(s$p[1L, ]), tolerance = 1e-12)

  # All-zero coefficients imply equal shares, including without newdata.
  p <- predict(fit, newbeta = 0*fit$coefficient)
  expect_equal(unname(as.matrix(p)), matrix(1/3, nrow = nrow(fit$y), ncol = 3L), tolerance = 1e-12)
})
