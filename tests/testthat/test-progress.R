progressFit <- function(object = NULL, ...) {
  if (is.null(object)) {
    s <- simulatedShares(N = 60L, J = 3L, K = 3L, seed = 12L)
    object <- list(y = s$y.dirichlet, x = s$x,
                   weights = exp(s$x[, "x1"]/3), cluster = rep(1:10, each = 6L))
  }
  fmlogit(object$y, object$x, weights = object$weights, cluster = object$cluster,
          method = "BFGS", print.level = 0L, ...)
}

test_that("Bootstrap progress preserves coefficients, resampling, and seeded RNG", {
  fit <- progressFit()
  set.seed(93)
  caller.seed <- .Random.seed
  quiet <- capture.output(off <- progressFit(fit, se = "boot", R = 8L, progress = FALSE))
  expect_length(quiet, 0L)
  expect_identical(.Random.seed, caller.seed)
  shown <- capture.output(on <- progressFit(fit, se = "boot", R = 8L, progress = TRUE))
  expect_match(paste(shown, collapse = "\n"), "Bootstrap refits", fixed = TRUE)
  expect_match(paste(shown, collapse = "\n"), "100%", fixed = TRUE)
  expect_identical(.Random.seed, caller.seed)
  expect_identical(on$bootstrap$estimates, off$bootstrap$estimates)
  expect_identical(vcov(on), vcov(off))
  for (field in c("units", "success", "R", "cluster", "seed", "parallel", "ncpus")) {
    expect_identical(on$bootstrap[[field]], off$bootstrap[[field]])
  }

  # An ordinary boot call is the reference for sampled units and draw order.
  model <- fit[c("x", "y", "weights", "raw.estimates", "conv.code", "fit.control")]
  set.seed(1)
  reference <- boot::boot(seq_along(on$bootstrap$units),
                          getFromNamespace("bootstrapStatistic", "fmlogit"), R = 8L,
                          model = model, units = on$bootstrap$units)
  expect_equal(unname(on$bootstrap$result$t), unname(reference$t))
  expect_equal(unname(on$bootstrap$result$t0), unname(reference$t0))
  expect_identical(boot::boot.array(on$bootstrap$result, indices = TRUE),
                   boot::boot.array(reference, indices = TRUE))
})

test_that("Unseeded bootstrap progress consumes the same caller RNG", {
  fit <- progressFit()
  set.seed(47)
  capture.output(off <- progressFit(fit, boot = TRUE, R = 8L, seed = NULL, progress = FALSE))
  after.off <- .Random.seed
  set.seed(47)
  capture.output(on <- progressFit(fit, boot = TRUE, R = 8L, seed = NULL, progress = TRUE))
  expect_identical(.Random.seed, after.off)
  expect_identical(on$bootstrap$estimates, off$bootstrap$estimates)
  expect_identical(boot::boot.array(on$bootstrap$result, indices = TRUE),
                   boot::boot.array(off$bootstrap$result, indices = TRUE))
})

test_that("Summaries and effects report only the bootstrap work they perform", {
  fit <- progressFit()
  output <- capture.output(fresh <- summary(fit, se = "boot", R = 8L, progress = TRUE))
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
  output <- capture.output(fresh <- summary(margins, se = "boot", R = 8L, progress = TRUE))
  expect_match(paste(output, collapse = "\n"), "Bootstrap refits", fixed = TRUE)
  expect_match(paste(output, collapse = "\n"), "Bootstrap effects", fixed = TRUE)
  expect_identical(fresh$se.method, "boot")
  cached <- effects(saved)
  output <- capture.output(reused <- summary(cached, se = "boot", progress = TRUE))
  expect_match(paste(output, collapse = "\n"), "Bootstrap effects", fixed = TRUE)
  expect_false(any(grepl("Bootstrap refits", output, fixed = TRUE)))
  expect_identical(attr(reused, "bootstrap"), saved$bootstrap)
  expect_identical(attr(reused, "vcov.full"), on$vcov.full)
  expect_output(summary(margins, se = "boot", R = 8L, progress = FALSE), NA)
})

test_that("Progress is logical and analytical or KR inference stays quiet", {
  fit <- progressFit()
  for (se in list(FALSE, TRUE, "HC0", "HC1", "CR0", "CR1", "KR0", "KR1")) {
    expect_output(effects(fit, se = se, R = 8L, progress = TRUE), NA)
  }
  expect_output(summary(fit, se = "HC0", progress = TRUE), NA)
  margins <- effects(fit)
  for (call in list(function() progressFit(fit, progress = NA),
                   function() effects(fit, progress = NA),
                   function() summary(fit, progress = NA),
                   function() summary(margins, progress = NA))) {
    expect_error(call(), "progress")
  }
})
