test_that("Multinomial shares can be fitted and predicted from known coefficients", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 2L)
  theta.init <- initEst(s$y.multinom, s$x)
  fit <- fmlogit(s$y.multinom, s$x, beta0 = theta.init)
  expect_true(fit$conv.code %in% c(0L, 1L, 2L, 8L))
  expect_warning(fmlogit(s$y.multinom, s$x, beta0 = 0*theta.init, method = "NR", iterlim = 1L),
                 "did not report ordinary convergence")
  expect_equal(as.matrix(predict(fit)), as.matrix(fitted(fit)))
  expect_equal(rowSums(residuals(fit)), rep(0, nrow(fit$y)), tolerance = 1e-12)

  # Adding the same coefficients to each outcome must leave its share unchanged.
  newdata <- s$x[1:3, -1L, drop = FALSE]
  p <- predict(fit, newdata = newdata, newbeta = s$beta + 1)
  expect_equal(unname(as.matrix(p)), unname(s$p[1:3, ]), tolerance = 1e-12)
  p <- predict(fit, newdata = newdata[1L, ], newbeta = s$beta)
  expect_equal(as.numeric(p[1L, ]), as.numeric(s$p[1L, ]), tolerance = 1e-12)
  expect_error(predict(fit, newdata = s$x), "excluding the intercept")
  expect_error(predict(fit, newbeta = s$beta[-1L, ]), "coefficient matrix")

  # All-zero coefficients imply equal shares, including without newdata.
  p <- predict(fit, newbeta = 0*fit$coefficient)
  expect_equal(unname(as.matrix(p)), matrix(1/3, nrow = nrow(fit$y), ncol = 3L), tolerance = 1e-12)
})

test_that("Intercept-only starting values reproduce the mean-share ratio", {
  y <- cbind(base = c(0.2, 0.3, 0.4), other = c(0.8, 0.7, 0.6))
  theta.init <- initEst(y, matrix(1, nrow = nrow(y), ncol = 1L))
  expect_equal(unname(theta.init), qlogis(mean(y[, "other"])), tolerance = 1e-8)
  fit <- fmlogit(y ~ 1, method = "NR")
  expect_equal(unname(coef(fit)), unname(theta.init))
})

test_that("Starting values fall back safely for unidentified outcome pairs", {
  # Only the fourth outcome has positive shares throughout. The second pair
  # has one usable observation and the third has none.
  y <- rbind(c(0, 0.4, 0, 0.6), c(0, 0, 0, 1), c(0, 0, 0, 1))
  expect_warning(expect_warning(theta <- initEst(y, cbind(1, 1:3)), "Pairwise GLM for 'y2' failed"),
                 "No positive pairwise weight for 'y3'")
  expect_true(all(is.finite(theta)))
})

test_that("A weighted formula fit preserves design terms and retained rows", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
  d <- data.frame(s$y.multinom, income = s$x[, "x1"],
                  urban = factor(rep(c("rural", "urban"), 15L)))
  d$share2[3L] <- NA_real_
  d$income[5L] <- NA_real_
  cluster <- rep(letters[1:5], each = 6L)
  cluster[7L] <- NA_character_
  weights <- seq_len(nrow(d))/nrow(d)
  form <- cbind(share1, share2, share3) ~ income*urban
  fit <- fmlogit(form, data = d, weights = weights, cluster = cluster, method = "NR")
  retained <- setdiff(seq_len(nrow(d)), c(3L, 5L, 7L))
  expect_equal(fit$row.no, retained)
  expect_equal(fit$weights, weights[retained])
  expect_equal(fit$cluster, cluster[retained])

  urban <- as.integer(d$urban == "urban")
  x <- cbind(income = d$income, urbanurban = urban, "income:urbanurban" = d$income*urban)
  reference <- fmlogit(d[retained, 1:3], x[retained, , drop = FALSE],
                      weights = weights[retained], cluster = cluster[retained], method = "NR")
  expect_identical(colnames(fit$x), c("(Intercept)", "income", "urbanurban", "income:urbanurban"))
  expect_equal(unname(coef(fit)), unname(coef(reference)))
  expect_equal(unname(vcov(fit)), unname(vcov(reference)))

  # The same factor level must retain its fitted coding at both incomes.
  profiles <- data.frame(income = c(2, 6), urban = "urban")
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  shares <- tryCatch(predict(fit, profiles), finally = options(old))
  expected <- predict(reference, cbind(profiles$income, 1, profiles$income))
  expect_equal(unname(as.matrix(shares)), unname(as.matrix(expected)))

  change <- effects(fit, effect = "discrete", varlist = "income", at = profiles[1L, ],
                    endpoints = list(income = c(2, 6)))
  expect_equal(unname(drop(change$effects)), as.numeric(shares[2L, ] - shares[1L, ]))

  # A short discrete change tends to the marginal effect, including its SE.
  step <- 1e-4
  short <- effects(fit, effect = "discrete", varlist = "income", at = profiles[1L, ],
                   endpoints = list(income = 2 + c(-step, step)), se = "CR1")
  slope <- effects(fit, varlist = "income", at = profiles[1L, ], se = "CR1")
  expect_equal(slope$effects, short$effects/(2*step), tolerance = 1e-5)
  expect_equal(slope$se, short$se/(2*step), tolerance = 1e-5)

  factor.change <- effects(fit, effect = "discrete", varlist = "urban", at = c(income = 2),
                           endpoints = list(urban = c("rural", "urban")))
  rural <- predict(reference, c(2, 0, 0))
  expect_equal(unname(drop(factor.change$effects)), as.numeric(shares[1L, ] - rural))

  # Users may supply new cluster identifiers before or after dropping rows.
  replacement <- rep(1:3, length.out = nrow(d))
  from.original <- summary(fit, cluster = replacement)
  from.retained <- summary(fit, cluster = replacement[retained])
  expect_equal(attr(from.original, "vcov.full"), attr(from.retained, "vcov.full"))

  weights[retained] <- 0
  expect_error(fmlogit(form, data = d, weights = weights, cluster = cluster),
               "retained observation weights are zero")

  for (subclass in c("tbl_df", "data.table", "sf")) {
    expect_error(fmlogit(form, data = structure(d, class = c(subclass, "data.frame"))),
                 "as.data.frame", fixed = TRUE)
  }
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
  y.bad[1L, 1L] <- -0.01
  expect_error(fmlogit(y.bad, s$x), "non-negative shares")

  expect_error(fmlogit(s$y.multinom, s$x[-1L, ]), "same number of rows")
  expect_error(fmlogit(s$y.multinom[, 1L], s$x), "at least two numeric share columns")
  expect_error(fmlogit(s$y.multinom*NA_real_, s$x), "No complete observations")
  expect_error(fmlogit(s$y.multinom, s$x, weights = c(-1, rep(1, 19L))), "non-negative numeric vector")
  expect_error(fmlogit(s$y.multinom, s$x, beta0 = 0), "finite numeric coefficients")
  expect_error(initEst(s$y.multinom, s$x[, -1L]), "ones for the intercept")

  x.bad <- s$x
  x.bad[1L, "x1"] <- Inf
  expect_error(fmlogit(s$y.multinom, x.bad), "non-finite design values")
})

test_that("Cluster inference needs at least two positive-weight groups", {
  s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
  expect_error(fmlogit(s$y.dirichlet, s$x, cluster = 1:2), "cluster")
  expect_error(fmlogit(s$y.dirichlet, s$x, se = "CR1"), "require cluster identifiers")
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
