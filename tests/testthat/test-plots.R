s <- simulatedShares(N = 30L, J = 3L, K = 3L, seed = 4L)
weights <- rep(1, nrow(s$x))
weights[which.max(s$x[, "x1"])] <- 0
fit <- fmlogit(s$y.multinom, s$x, weights = weights, method = "NR")

test_that("Margins plots align observation groups with the horizontal axis", {
  object <- effects(fit, marg.type = "aveacr")

  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)

  result <- plot(object, x.data = fit$x, against.x = "x1", group.x = "x2",
                 group.algebra = function(z) z > 0)

  expect_equal(result$x, fit$x[, "x1"])
  expect_equal(result$group, factor(fit$x[, "x2"] > 0))
})

test_that("WTP plots average correctly and exclude zero-weight values from their grid", {
  values <- c(0, 50, 100)
  result <- plot(fit, wtp.vec = values, effect = "marginal", plot.show = FALSE)
  margins <- effects(fit, marg.type = "aveacr")
  expect_equal(as.numeric(crossprod(fit$weights/sum(fit$weights), result$effects)),
               as.numeric(wtp(margins, values)$wtp))

  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)

  grid <- plot(fit, wtp.vec = values, against = "x1", t = 3L, effect = "marginal", se = TRUE)
  expect_equal(max(grid$x), max(fit$x[fit$weights > 0, "x1"]))
  expect_true(all(is.finite(grid$se) & grid$se > 0))
})
