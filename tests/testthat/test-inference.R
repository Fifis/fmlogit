inferenceFit <- function(...) {
  s <- simulatedShares(N = 90L, J = 3L, K = 3L, seed = 12L)
  weights <- exp(s$x[, "x1"]/3)
  weights[1:2] <- 0
  fmlogit(s$y.dirichlet, s$x, weights = weights, method = "BFGS",
          print.level = 0L, ...)
}

test_that("Intercept-only summaries retain the coefficient label", {
  s <- simulatedShares(N = 80, J = 3, K = 1)
  fit <- fmlogit(s$y.dirichlet, s$x, print.level = 0)
  expect_identical(rownames(fit$estimates[[1L]]), "(Intercept)")
  expect_s3_class(summary(fit), "summary.fmlogit")
})

test_that("Analytical effect Jacobians match numerical derivatives in coefficient order", {
  fit <- inferenceFit()
  theta <- fit$raw.estimates
  for (effect in c("marginal", "discrete")) {
    for (marg.type in c("atmean", "aveacr")) {
      arguments <- list(effect = effect, marg.type = marg.type,
                        varlist = c("x2", "x1"), R = 0L,
                        at = if (marg.type == "atmean") c(0.5, -0.25) else NULL)
      result <- do.call(effects, c(list(fit, se = TRUE), arguments))
      numerical <- vapply(seq_along(theta), function(q) {
        lower <- upper <- fit
        lower$raw.estimates[q] <- theta[q] - 1e-5
        upper$raw.estimates[q] <- theta[q] + 1e-5
        low <- do.call(effects, c(list(lower, se = FALSE), arguments))$effects
        high <- do.call(effects, c(list(upper, se = FALSE), arguments))$effects
        as.vector(high - low)/2e-5
      }, numeric(length(result$effects)))
      expect_equal(unname(result$jacobian), numerical, tolerance = 1e-7)
      expected <- numerical %*% vcov(fit) %*% t(numerical)
      expect_equal(unname(result$vcov.full), unname(expected), tolerance = 1e-7)
      expect_equal(as.vector(result$se), sqrt(pmax(0, diag(expected))), tolerance = 1e-7)
      expect_equal(as.vector(colSums(result$effects)), c(0, 0), tolerance = 1e-12)
      expect_equal(unname(rowsum(result$jacobian, rep(1:2, each = 3L))),
                   matrix(0, 2L, length(theta)), tolerance = 1e-12)
    }
  }
})

test_that("Analytical inference survives zero replication counts and zero-weight outliers", {
  fit <- inferenceFit()
  outlier <- fit$x[1L, , drop = FALSE]
  outlier[, "x1"] <- 100
  augmented <- fmlogit(rbind(fit$y, fit$y[1L, ]), rbind(fit$x, outlier),
                       weights = c(fit$weights, 0), beta0 = fit$raw.estimates,
                       method = "BFGS", print.level = 0L)
  for (effect in c("marginal", "discrete")) {
    result <- effects(fit, effect = effect, se = TRUE, R = 0L)
    comparison <- effects(augmented, effect = effect, se = TRUE, R = 0L)
    expect_equal(result$effects, comparison$effects, tolerance = 1e-5)
    expect_equal(result$se, comparison$se, tolerance = 1e-5)
    expect_equal(result$R, 0)
    expect_true(all(grepl("(", summary(result, add.info = FALSE)$estimates, fixed = TRUE)))
    aggregate <- wtp(result, c(0, 10, 25))
    expected <- vapply(result$cov.list, function(v) {
      sqrt(as.numeric(crossprod(c(0, 10, 25), v %*% c(0, 10, 25))))
    }, numeric(1L))
    expect_equal(unname(aggregate$wtp[, "Std. Error"]), unname(expected))
    expect_true(all(grepl("(", summary(aggregate), fixed = TRUE)))
    expect_equal(wtp(result, c(100, 110, 125))$wtp, aggregate$wtp)
    expect_equal(unname(wtp(result, rep(7, 3L))$wtp[, 1:2]), matrix(0, 2L, 2L))
  }
})

test_that("HC and CR overrides agree across summaries and effects without changing the fit", {
  cluster <- rep(1:15, each = 6L)
  fit <- inferenceFit(cluster = cluster)
  original <- fit
  expect_identical(fit$se.method, "CR1")
  expect_identical(effects(fit, se = TRUE, R = 0L)$se.method, "CR1")
  for (method in c("HC0", "HC1", "CR0", "CR1")) {
    alternate <- rep(1:10, each = 9L)
    reference <- inferenceFit(cluster = alternate, se = method)
    table <- summary(fit, se = method, cluster = alternate)
    expect_equal(attr(table, "vcov.full"), vcov(reference), tolerance = 1e-8)
    margins <- effects(fit, se = method, cluster = alternate, R = 0L)
    expected <- margins$jacobian %*% vcov(reference) %*% t(margins$jacobian)
    expect_equal(unname(margins$vcov.full), unname(expected), tolerance = 1e-8)
    expect_identical(margins$se.method, method)
  }
  expect_identical(fit, original)
  expect_identical(summary(effects(fit), cluster = cluster)$se.method, "CR1")
  expect_error(summary(inferenceFit(), se = "CR0"), "cluster")
})

test_that("Saved cluster bootstrap draws replay coefficients and fixed-design effects", {
  plain <- inferenceFit()
  set.seed(897)
  old.seed <- .Random.seed
  fit <- fmlogit(plain$y, plain$x, weights = plain$weights,
                 cluster = rep(1:15, each = 6L), se = "HC0", boot = TRUE,
                 R = 16L, seed = 19L, method = "BFGS", print.level = 0L)
  expect_identical(.Random.seed, old.seed)
  expect_identical(fit$se.method, "HC0")
  saved <- fit$bootstrap
  expect_s3_class(saved$result, "boot")
  expect_equal(length(saved$success), 16L)
  expect_equal(nrow(saved$estimates), sum(saved$success))
  expect_equal(sort(unname(unlist(saved$units))), seq_len(nrow(fit$x)))
  expect_true(all(vapply(saved$units, function(i) length(unique(fit$cluster[i])) == 1L,
                         logical(1L))))
  d <- length(fit$raw.estimates)
  expect_equal(unname(saved$estimates), unname(saved$result$t[saved$success, seq_len(d), drop = FALSE]))
  table <- summary(fit, se = "boot")
  expect_equal(unname(attr(table, "vcov.full")), unname(cov(saved$estimates)))

  # boot.array samples units uniformly; the unit map carries every row and weight.
  r <- which(saved$success)[1L]
  indices <- unlist(saved$units[boot::boot.array(saved$result, indices = TRUE)[r, ]])
  replay <- fmlogit(fit$y[indices, ], fit$x[indices, ], weights = fit$weights[indices],
                    beta0 = fit$raw.estimates, method = "BFGS", print.level = 0L)
  expect_equal(as.numeric(saved$estimates[1L, ]), as.numeric(replay$raw.estimates), tolerance = 1e-5)
  for (effect in c("marginal", "discrete")) {
    marg.type <- if (effect == "marginal") "atmean" else "aveacr"
    result <- effects(fit, effect = effect, marg.type = marg.type, se = "boot")
    draws <- t(vapply(seq_len(nrow(saved$estimates)), function(r) {
      replay <- fit
      replay$raw.estimates <- saved$estimates[r, ]
      as.vector(effects(replay, effect = effect, marg.type = marg.type, se = FALSE)$effects)
    }, numeric(length(result$effects))))
    expect_equal(unname(result$vcov.full), unname(cov(draws)), tolerance = 1e-10)
  }
  expect_identical(fit$bootstrap, saved)
  expect_identical(.Random.seed, old.seed)
})

test_that("Bootstrap failures retain a fixed coefficient dimension and use successful draws", {
  x <- data.frame(rare = c(1, rep(0, 11L)))
  other <- 0.3 + 0.15*x$rare + seq_len(nrow(x))/100
  expect_warning(fit <- fmlogit(cbind(base = 1-other, other = other), x,
                                se = "boot", R = 20L, seed = 14L,
                                method = "BFGS", print.level = 0L), "bootstrap refits failed")
  saved <- fit$bootstrap
  expect_true(any(saved$success))
  expect_true(any(!saved$success))
  expect_equal(dim(saved$result$t), c(20L, length(fit$raw.estimates) + 1L))
  expect_equal(nrow(saved$estimates), sum(saved$success))
  expect_equal(unname(vcov(fit)), unname(cov(saved$estimates)))
  counts <- summary(fit)$inference[c("attempted", "failed", "replications")]
  expect_equal(unname(unlist(counts)), c(20L, sum(!saved$success), sum(saved$success)))
})
