s <- simulatedShares(N = 24L, J = 3L, K = 3L)
fit <- fmlogit(s$y.dirichlet, s$x, cluster = rep(seq_len(12L), each = 2L), method = "NR")

test_that("Progress leaves seeded cluster refits unchanged", {
  set.seed(93)
  caller.seed <- .Random.seed
  expect_output(quiet <- summary(fit, se = "boot", R = 4L, progress = FALSE), NA)

  # Forked workers must use the same resamples as serial execution.
  parallel <- if (.Platform$OS.type == "windows") "no" else "multicore"
  expect_output(shown <- summary(fit, se = "boot", R = 4L, progress = TRUE,
                                 parallel = parallel, ncpus = 2L), "100%", fixed = TRUE)
  expect_identical(attr(shown, "bootstrap")$result$t, attr(quiet, "bootstrap")$result$t)
  expect_identical(.Random.seed, caller.seed)
})

test_that("Margins summaries only report the bootstrap work they perform", {
  margins <- effects(fit)
  fresh <- capture.output(result <- summary(margins, se = "boot", R = 4L,
                                             seed = NULL, progress = TRUE))
  expect_true(all(c("Bootstrap refits", "Bootstrap effects") %in% trimws(fresh)))

  margins$model$bootstrap <- attr(result, "bootstrap")
  reused <- capture.output(result <- summary(margins, se = "boot", progress = TRUE))
  expect_identical(trimws(reused[grepl("^Bootstrap", reused)]), "Bootstrap effects")
})

test_that("Invalid progress settings fail before any refits", {
  expect_error(fmlogit(fit$y, fit$x, progress = NA), "progress")
  expect_error(effects(fit, progress = NA), "progress")
  expect_error(summary(fit, progress = NA), "progress")
  expect_error(summary(effects(fit), progress = NA), "progress")
})
