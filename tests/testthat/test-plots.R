s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
weights <- rep(1, nrow(s$x))
weights[which.max(s$x[, "x1"])] <- 0
fit <- fmlogit(s$y.multinom, s$x, weights = weights, method = "NR")
margins <- effects(fit, marg.type = "aveacr", varlist = "x1")

test_that("Margins plots align observation groups with the horizontal axis", {
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)

  # Group using a design column while plotting against an observed share.
  result <- plot(margins, x.data = fit$x, y = fit$y, against.y = "share1", group.x = "x2",
                 group.algebra = function(z) z > 0, ylim = c(-1, 1))
  expect_equal(result$x, fit$y[, "share1"])
  expect_equal(result$group, factor(fit$x[, "x2"] > 0))

  # Choosing the horizontal axis changes coordinates, never the effects.
  axes <- list(
    plot(margins, x.data = fit$x, against.x = "x1", plot.show = FALSE),
    plot(margins, against = fit$weights, plot.show = FALSE),
    plot(margins, plot.show = FALSE)
  )
  expect_equal(lapply(axes, function(z) z$x), list(fit$x[, "x1"], fit$weights, seq_len(nrow(fit$x))))
  expect_true(all(vapply(axes, function(z) identical(z$effects, result$effects), logical(1))))

  expect_error(plot(margins, against = fit$weights, against.y = "share1"), "Supply only one")
  expect_error(plot(margins, y = fit$y[-1L, ], against.y = "share1"), "aligned data")
  expect_error(plot(margins, group = TRUE), "one non-missing value")
})

test_that("WTP plots average correctly and exclude zero-weight values from their grid", {
  values <- c(0, 50, 100)
  result <- plot(fit, wtp.vec = values, varlist = "x1",
                 effect = "marginal", plot.show = FALSE)
  expect_equal(as.numeric(crossprod(fit$weights/sum(fit$weights), result$effects)),
               as.numeric(wtp(margins, values)$wtp))

  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)

  grid <- plot(fit, wtp.vec = values, against = "x1", t = 2L, varlist = "x1", effect = "marginal",
               se = TRUE, type = NULL)
  point <- plot(fit, wtp.vec = values, against = "x1", t = 2L, varlist = "x1", effect = "marginal",
                plot.show = FALSE)
  expect_equal(point$effects, grid$effects)
  expect_equal(max(grid$x), max(fit$x[fit$weights > 0, "x1"]))
  expect_true(all(is.finite(grid$se) & grid$se > 0))
  expect_error(plot(fit, wtp.vec = values, against = "x1", t = 0L), "positive integer")
  expect_error(plot(fit, wtp.vec = values[-1L], plot.show = FALSE), "one value per outcome")
})
