s <- simulatedShares(N = 24L, J = 3L, K = 3L)
progress.fit <- fmlogit(s$y.dirichlet, s$x, weights = exp(s$x[, "x1"]/3),
                        cluster = rep(1:12, each = 2L), method = "NR")

progressRefit <- function(object, ...) {
  fmlogit(object$y, object$x, weights = object$weights, cluster = object$cluster,
          beta0 = object$raw.estimates, method = "NR", ...)
}

test_that("Bootstrap progress preserves coefficients, resampling, and seeded RNG", {
  fit <- progress.fit
  set.seed(93)
  caller.seed <- .Random.seed
  quiet <- capture.output(off <- progressRefit(fit, se = "boot", R = 4L, progress = FALSE))
  expect_length(quiet, 0L)
  expect_identical(.Random.seed, caller.seed)
  shown <- capture.output(on <- progressRefit(fit, se = "boot", R = 4L, progress = TRUE))
  expect_match(paste(shown, collapse = "\n"), "Bootstrap refits", fixed = TRUE)
  expect_match(paste(shown, collapse = "\n"), "100%", fixed = TRUE)
  expect_identical(.Random.seed, caller.seed)
  expect_identical(on$bootstrap$estimates, off$bootstrap$estimates)
  expect_identical(vcov(on), vcov(off))
  expect_identical(on$bootstrap$units, off$bootstrap$units)
  expect_identical(on$bootstrap$success, off$bootstrap$success)

  # An ordinary boot call is the reference for sampled units and draw order.
  model <- on[c("x", "y", "weights", "raw.estimates", "conv.code", "fit.control")]
  set.seed(1)
  reference <- boot::boot(seq_along(on$bootstrap$units),
                          getFromNamespace("bootstrapStatistic", "fmlogit"), R = 4L,
                          model = model, units = on$bootstrap$units)
  expect_equal(unname(on$bootstrap$result$t), unname(reference$t))
  expect_equal(unname(on$bootstrap$result$t0), unname(reference$t0))
  expect_identical(boot::boot.array(on$bootstrap$result, indices = TRUE),
                   boot::boot.array(reference, indices = TRUE))
})

test_that("Unseeded bootstrap progress consumes the same caller RNG", {
  fit <- progress.fit
  set.seed(47)
  off <- summary(fit, se = "boot", R = 4L, seed = NULL, progress = FALSE)
  after.off <- .Random.seed
  set.seed(47)
  capture.output(on <- summary(fit, se = "boot", R = 4L, seed = NULL, progress = TRUE))
  expect_identical(.Random.seed, after.off)
  on <- attr(on, "bootstrap")
  off <- attr(off, "bootstrap")
  expect_identical(on$estimates, off$estimates)
  expect_identical(boot::boot.array(on$result, indices = TRUE),
                   boot::boot.array(off$result, indices = TRUE))
})

test_that("Summaries and effects report only the bootstrap work they perform", {
  fit <- progress.fit
  output <- capture.output(fresh <- summary(fit, se = "boot", R = 4L, progress = TRUE))
  expect_match(paste(output, collapse = "\n"), "Bootstrap refits", fixed = TRUE)
  expect_match(paste(output, collapse = "\n"), "100%", fixed = TRUE)
  expect_identical(fresh$se.method, "boot")
  saved <- fit
  saved$bootstrap <- attr(fresh, "bootstrap")
  expect_output(summary(saved, se = "boot", progress = TRUE), NA)
  output <- capture.output(on <- effects(saved, se = "boot", progress = TRUE))
  expect_match(paste(output, collapse = "\n"), "Bootstrap effects", fixed = TRUE)
  expect_match(paste(output, collapse = "\n"), "100%", fixed = TRUE)
  expect_false(any(grepl("Bootstrap refits", output, fixed = TRUE)))
  expect_output(off <- effects(saved, se = "boot", progress = FALSE), NA)
  expect_identical(on$effects, off$effects)
  expect_identical(on$vcov.full, off$vcov.full)
  expect_identical(on$model$bootstrap, saved$bootstrap)
  expect_output(summary(on, progress = TRUE), NA)

  margins <- effects(fit)
  output <- capture.output(fresh <- summary(margins, se = "boot", R = 4L, progress = TRUE))
  expect_match(paste(output, collapse = "\n"), "Bootstrap refits", fixed = TRUE)
  expect_match(paste(output, collapse = "\n"), "Bootstrap effects", fixed = TRUE)
  expect_identical(fresh$se.method, "boot")
  cached <- effects(saved)
  output <- capture.output(reused <- summary(cached, se = "boot", progress = TRUE))
  expect_match(paste(output, collapse = "\n"), "Bootstrap effects", fixed = TRUE)
  expect_false(any(grepl("Bootstrap refits", output, fixed = TRUE)))
  expect_identical(attr(reused, "bootstrap"), saved$bootstrap)
  expect_identical(attr(reused, "vcov.full"), on$vcov.full)
})

test_that("Progress is logical and analytical or KR inference stays quiet", {
  fit <- progress.fit
  for (se in list(FALSE, "CR1", "KR1")) {
    expect_output(effects(fit, se = se, R = 4L, progress = TRUE), NA)
  }
  expect_output(summary(fit, se = "HC0", progress = TRUE), NA)
  margins <- effects(fit)
  for (call in list(function() progressRefit(fit, progress = NA),
                   function() effects(fit, progress = NA),
                   function() summary(fit, progress = NA),
                   function() summary(margins, progress = NA))) {
    expect_error(call(), "progress")
  }
})
