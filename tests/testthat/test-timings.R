timingModel <- function(...) {
  s <- simulatedShares(N = 40L, J = 3L, K = 3L, seed = 31L)
  fmlogit(s$y.dirichlet, s$x, method = "BFGS", print.level = 0L, ...)
}

test_that("Optimisation timings are numeric seconds and survive summaries", {
  fit <- timingModel()
  expect_named(fit$timings, "optimisation")
  expect_true(all(is.finite(fit$timings) & fit$timings >= 0))
  table <- summary(fit)
  expect_identical(table$timings, fit$timings)
  expect_identical(attr(table, "timings"), fit$timings)
  for (se in c(FALSE, TRUE)) {
    margins <- effects(fit, se = se)
    expect_identical(margins$timings, fit$timings)
  }
})

test_that("Bootstrap reuse preserves refit time and includes effect evaluation", {
  fit <- timingModel(boot = TRUE, R = 5L, seed = 32L, progress = FALSE)
  expect_named(fit$timings, c("optimisation", "bootstrap"))
  expect_true(all(is.finite(fit$timings) & fit$timings >= 0))
  expect_identical(unname(fit$timings["bootstrap"]), fit$bootstrap$elapsed)
  saved <- fit$bootstrap
  table <- summary(fit, se = "boot")
  expect_identical(table$timings, fit$timings)
  expect_identical(attr(table, "bootstrap"), saved)

  margins <- effects(fit, marg.type = "aveacr", se = "boot")
  expect_identical(margins$model$bootstrap, saved)
  expect_identical(margins$timings["optimisation"], fit$timings["optimisation"])
  expect_gte(unname(margins$timings["bootstrap"]), unname(fit$timings["bootstrap"]))
  expect_identical(summary(margins)$timings, margins$timings)
  aggregate <- wtp(margins, c(0, 10, 20))
  expect_identical(aggregate$timings, margins$timings)
  expect_identical(attr(summary(aggregate), "timings"), margins$timings)
})

test_that("KR timings persist and summaries print two decimal places on one line", {
  fit <- timingModel()
  margins <- effects(fit, se = "KR1", R = 12L)
  expect_named(margins$timings, c("optimisation", "simulation"))
  expect_true(all(is.finite(margins$timings) & margins$timings >= 0))
  table <- summary(margins)
  expect_identical(table$timings, margins$timings)

  # Fixed stored durations verify the display independently of machine speed.
  table$timings <- c(optimisation = 0.344, simulation = 3.884)
  expect_output(print(table), paste0("Optimisation took 0.34 seconds, ",
                "Krinsky-Robb simulation with 12 draws took 3.88 seconds"), fixed = TRUE)
  table <- summary(fit)
  table$timings <- c(optimisation = 0.344, bootstrap = 133.876)
  table$inference$attempted <- 399L
  expect_output(print(table), paste0("Optimisation took 0.34 seconds, ",
                "bootstrapping 399 replications took 133.88 seconds"), fixed = TRUE)
})
