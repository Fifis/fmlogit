bootstrapSummaryFit <- function() {
  s <- simulatedShares(N = 80L, J = 3L, K = 3L, seed = 31L)
  fmlogit(s$y.dirichlet, s$x, boot = TRUE, R = 12L, seed = 9L,
          method = "BFGS", print.level = 0L)
}

test_that("coefficient summaries use successful bootstrap means, SEs and percentiles", {
  fit <- bootstrapSummaryFit()
  saved <- fit$bootstrap
  result <- summary(fit, se = "boot")
  tab <- result$coefficients
  draws <- saved$estimates
  expect_equal(tab[, "Estimate"], fit$raw.estimates, ignore_attr = TRUE)
  expect_equal(tab[, "Boot. Mean"], colMeans(draws), ignore_attr = TRUE)
  expect_equal(tab[, "Boot. SE"], apply(draws, 2L, sd), ignore_attr = TRUE)
  expect_equal(tab[, c("2.5 %", "97.5 %")],
               t(apply(draws, 2L, quantile, probs = c(0.025, 0.975))), ignore_attr = TRUE)
  expect_equal(tab[, "z value"], tab[, "Estimate"]/tab[, "Boot. SE"])
  expect_equal(tab[, "Pr(>|z|)"], 2*pnorm(-abs(tab[, "z value"])))
  expect_equal(result$digits, 4L)
  expect_equal(summary(fit, se = "boot", digits = 3)$digits, 3)
  expect_identical(fit$bootstrap, saved)
  expect_identical(colnames(summary(fit)$coefficients),
                   c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))
  expect_equal(result$tables, attr(result, "tables"))

  selected <- summary(fit, se = "boot", varlist = c("x2", "x1"), level = 0.8)
  columns <- c(3L, 2L, 6L, 5L)
  expect_equal(selected$coefficients[, c("10 %", "90 %")],
               t(apply(draws[, columns], 2L, quantile, probs = c(0.1, 0.9))), ignore_attr = TRUE)
  expect_error(summary(fit, se = "boot", level = 1), "level")
})

test_that("margins and valued aggregates reuse their joint bootstrap effect draws", {
  fit <- bootstrapSummaryFit()
  margins <- effects(fit, marg.type = "aveacr", se = "boot")
  saved <- margins$bootstrap.estimates
  result <- summary(margins, varlist = c("x2", "x1"))
  columns <- c(4:6, 1:3)
  expect_equal(result$table$Estimate, as.vector(margins$effects[, c("x2", "x1")]))
  expect_equal(result$table$`Boot. Mean`, colMeans(saved[, columns]), ignore_attr = TRUE)
  expect_equal(result$table$`Boot. SE`, apply(saved[, columns], 2L, sd), ignore_attr = TRUE)
  expect_equal(as.matrix(result$table[, c("2.5 %", "97.5 %")]),
               t(apply(saved[, columns], 2L, quantile, probs = c(0.025, 0.975))), ignore_attr = TRUE)
  expect_identical(margins$bootstrap.estimates, saved)
  expect_equal(result$timings, margins$timings)

  values <- c(0, 10, 25)
  aggregate <- wtp(margins, values)
  draws <- cbind(saved[, 1:3] %*% values, saved[, 4:6] %*% values)
  aggregate.summary <- summary(aggregate)
  tab <- attr(aggregate.summary, "summary")$table
  expect_equal(aggregate$bootstrap.estimates, draws, ignore_attr = TRUE)
  expect_equal(tab$`Boot. Mean`, colMeans(draws), ignore_attr = TRUE)
  expect_equal(as.matrix(tab[, c("2.5 %", "97.5 %")]),
               t(apply(draws, 2L, quantile, probs = c(0.025, 0.975))), ignore_attr = TRUE)
  expect_equal(attr(aggregate.summary, "tables"), aggregate$wtp)
  expect_equal(attr(aggregate.summary, "timings"), aggregate$timings)
})
