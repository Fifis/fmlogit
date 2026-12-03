test_that("Multinomial shares can be fitted and predicted from known coefficients", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 2L)
  theta.init <- initEst(s$y.multinom, s$x)
  fit <- fmlogit(s$y.multinom, s$x, beta0 = theta.init)
  expect_true(fit$conv.code %in% c(0L, 1L, 2L, 8L))
  expect_equal(as.matrix(predict(fit)), as.matrix(fitted(fit)))
  expect_equal(rowSums(residuals(fit)), rep(0, nrow(fit$y)), tolerance = 1e-12)

  # Adding the same coefficients to each outcome must leave its share unchanged.
  newdata <- s$x[1:3, -1L, drop = FALSE]
  p <- predict(fit, newdata = newdata, newbeta = s$beta + 1)
  expect_equal(unname(as.matrix(p)), unname(s$p[1:3, ]), tolerance = 1e-12)
  p <- predict(fit, newdata = newdata[1L, ], newbeta = s$beta)
  expect_equal(as.numeric(p[1L, ]), as.numeric(s$p[1L, ]), tolerance = 1e-12)
  expect_error(predict(fit, newdata = s$x), "excluding the intercept")

  # All-zero coefficients imply equal shares, including without newdata.
  p <- predict(fit, newbeta = 0*fit$coefficient)
  expect_equal(unname(as.matrix(p)), matrix(1/3, nrow = nrow(fit$y), ncol = 3L), tolerance = 1e-12)
})

test_that("Intercept-only starting values reproduce the mean-share ratio", {
  y <- cbind(base = c(0.2, 0.3, 0.4), other = c(0.8, 0.7, 0.6))
  theta.init <- initEst(y, matrix(1, nrow = nrow(y), ncol = 1L))
  expect_equal(unname(theta.init), qlogis(mean(y[, "other"])), tolerance = 1e-8)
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
  retained <- setdiff(seq_len(nrow(y)), c(3L, 5L, 7L))
  expect_equal(fit$row.no, retained)
  expect_equal(fit$weights, weights[retained])
  expect_equal(fit$cluster, cluster[retained])

  # Users may supply new cluster identifiers before or after dropping rows.
  replacement <- rep(1:3, length.out = nrow(y))
  from.original <- summary(fit, cluster = replacement)
  from.retained <- summary(fit, cluster = replacement[retained])
  expect_equal(attr(from.original, "vcov.full"), attr(from.retained, "vcov.full"))
})

test_that("Invalid designs and shares are rejected", {
  s <- simulatedShares(N = 20L, J = 3L, K = 3L)
  x.bad <- cbind(s$x, duplicate = s$x[, 2L])
  expect_error(fmlogit(s$y.multinom, x.bad), "rank-deficient")

  # Factor f creates a column named fb, which already exists as a regressor.
  x.bad <- data.frame(f = factor(rep(c("a", "b"), each = 10L)), fb = s$x[, "x1"])
  expect_error(fmlogit(s$y.multinom, x.bad), "Duplicate design column name after factor expansion: 'fb'")
  y.bad <- s$y.multinom
  y.bad[1L, 1L] <- 2
  expect_error(fmlogit(y.bad, s$x), "greater than one")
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
  expect_warning(fit <- fmlogit(y, s$x, method = "NR"), "normalis")
  expect_equal(fit$y, s$y.dirichlet, tolerance = 1e-15)

  y[1L, ] <- 0
  expect_error(fmlogit(y, s$x), "all zero prob")
})

test_that("The former X argument remains available with a deprecation warning", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
  expect_warning(fmlogit(s$y.dirichlet, X = s$x, method = "NR"), "[Dd]eprecat")
  expect_error(fmlogit(s$y.dirichlet, x = s$x, X = s$x, method = "NR"), "both|only one")
})
