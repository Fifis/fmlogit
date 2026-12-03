test_that("Multinomial shares can be fitted and predicted from known coefficients", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 2L)
  theta.init <- initEst(s$y.multinom, s$x)
  fit <- fmlogit(s$y.multinom, s$x, beta0 = theta.init)
  expect_length(theta.init, 2L*ncol(s$x))
  expect_equal(colnames(fit$x), colnames(s$x))
  expect_true(all(fit$coefficient[1L, ] == 0))
  expect_equal(dim(fit$vcov.full), c(6L, 6L))
  expect_equal(stats::vcov(fit), fit$vcov.full)
  expect_true(fit$conv.code %in% c(0L, 1L, 2L, 8L))

  p <- as.matrix(fitted(fit))
  expect_equal(rowSums(p), rep(1, nrow(s$x)), tolerance = 1e-12)
  expect_equal(as.matrix(predict(fit)), p)
  expect_equal(as.matrix(residuals(fit)), fit$y - p)

  newdata <- s$x[1:3, -1L, drop = FALSE]

  p <- predict(fit, newdata = newdata, newbeta = s$beta)
  expect_equal(unname(as.matrix(p)), unname(s$p[1:3, ]), tolerance = 1e-12)

  p <- predict(fit, newdata = newdata[1L, ], newbeta = s$beta)
  expect_equal(as.numeric(p[1L, ]), as.numeric(s$p[1L, ]), tolerance = 1e-12)

  # All-zero coefficients imply equal shares, including without newdata.
  p <- predict(fit, newbeta = 0*fit$coefficient)
  expect_equal(unname(as.matrix(p)), matrix(1/3, nrow = nrow(fit$y), ncol = 3L), tolerance = 1e-12)
})

test_that("Intercept-only starting values reproduce the mean-share ratio", {
  y <- cbind(base = c(0.2, 0.3, 0.4), other = c(0.8, 0.7, 0.6))
  theta.init <- initEst(y, matrix(1, nrow = nrow(y), ncol = 1L))
  expect_equal(unname(theta.init), qlogis(mean(y[, "other"])), tolerance = 1e-8)
  expect_identical(names(theta.init), "other:(Intercept)")
})

test_that("Weights remain aligned when incomplete observations are removed", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
  y <- s$y.multinom
  x <- s$x
  y[3L, 2L] <- NA_real_
  x[5L, 2L] <- NA_real_
  cluster <- rep(letters[1:5], each = 6L)
  cluster[7L] <- NA_character_
  weights <- seq_len(nrow(y))/nrow(y)
  fit <- fmlogit(y, x, weights = weights, cluster = cluster, method = "NR")
  expect_equal(fit$row.no, setdiff(seq_len(nrow(y)), c(3L, 5L, 7L)))
  expect_equal(fit$weights, weights[fit$row.no])
  expect_equal(fit$cluster, cluster[fit$row.no])
})

test_that("Rank-deficient designs and invalid shares are rejected", {
  s <- simulatedShares(N = 20L, J = 3L, K = 3L)
  x.bad <- cbind(s$x, duplicate = s$x[, 2L])
  expect_error(fmlogit(s$y.multinom, x.bad), "rank-deficient")
  y.bad <- s$y.multinom
  y.bad[1L, 1L] <- 2
  expect_error(fmlogit(y.bad, s$x), "greater than one")
})

test_that("Joint observation and cluster covariances match an independent Hessian", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
  weights <- ifelse(s$x[, "x1"] > 0, 3, 1)
  fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, se = "HC0", method = "NR")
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

  # Reuse the fit and sum its scores within clusters for the reference covariance.
  cluster <- rep(seq_len(5L), each = 6L)
  grouped <- summary(fit, cluster = cluster, se = "CR0")
  cluster.scores <- rowsum(scores, cluster)
  vcov.num <- bread.inv %*% crossprod(cluster.scores) %*% bread.inv
  expect_equal(unname(attr(grouped, "vcov.full")), unname(vcov.num), tolerance = 1e-4)

  # A separate cluster for every observation recovers the uncorrected HC0 result.
  singleton <- summary(fit, cluster = seq_len(nrow(y)), se = "CR0")
  expect_equal(attr(singleton, "vcov.full"), stats::vcov(fit), tolerance = 1e-8)
})

test_that("Cluster inference needs at least two positive-weight groups", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
  expect_error(fmlogit(s$y.dirichlet, s$x, cluster = 1:2), "cluster")
  cluster <- c("zero weight", rep("positive weight", 29L))
  weights <- c(0, rep(1, 29L))
  expect_error(fmlogit(s$y.dirichlet, s$x, weights = weights, cluster = cluster), "cluster")
})

test_that("Small share-rounding errors are renormalised with a warning", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
  y <- s$y.dirichlet

  y[1L, ] <- y[1L, ] * (1 + 1e-3)
  expected <- y/rowSums(y)
  expect_warning(fit <- fmlogit(y, s$x, method = "NR"), "normalis")
  expect_equal(fit$y, expected, tolerance = 1e-15)
  expect_warning(theta.init <- initEst(y, s$x), "normalis")
  expect_equal(theta.init, initEst(expected, s$x), tolerance = 1e-10)

  y[1L, ] <- 0
  expect_error(fmlogit(y, s$x), "all zero prob")
})

test_that("The former X argument remains available with a deprecation warning", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
  fit <- fmlogit(s$y.dirichlet, x = s$x, method = "NR")
  expect_warning(old <- fmlogit(s$y.dirichlet, X = s$x, method = "NR"), "[Dd]eprecat")
  expect_equal(old$raw.estimates, fit$raw.estimates, tolerance = 1e-8)
  expect_error(fmlogit(s$y.dirichlet, x = s$x, X = s$x, method = "NR"), "both|only one")
})
