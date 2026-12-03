test_that("Saved timings describe refits, effect evaluation and simulation separately", {
  s <- simulatedShares(N = 24L, J = 3L, K = 3L)
  fit <- fmlogit(s$y.dirichlet, s$x, method = "NR", boot = TRUE, R = 4L, progress = FALSE)
  expect_identical(summary(fit)$timings, fit$timings)

  margins <- effects(fit, se = "boot")
  expect_gte(margins$timings[["bootstrap"]], fit$bootstrap$elapsed)
  expect_identical(summary(wtp(margins, c(0, 10, 20)))$timings, margins$timings)

  simulation <- summary(effects(fit, se = "KR1", R = 4L))
  expect_true(all(is.finite(simulation$timings) & simulation$timings >= 0))
  expect_output(print(simulation),
                "Krinsky-Robb simulation with 4 draws took [0-9]+\\.[0-9]{2} seconds")
})
