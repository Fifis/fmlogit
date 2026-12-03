test_that("Bootstrap summaries reuse refits and preserve the percentile limits", {
  s <- simulatedShares(N = 24L, J = 3L, K = 3L)
  fit <- fmlogit(s$y.dirichlet, s$x, boot = TRUE, R = 5L, method = "NR")
  expect_output(result <- summary(fit, varlist = c("x2", "x1"), level = 0.5, print = TRUE),
                "bootstrap (5 successful refits)", fixed = TRUE)
  expect_identical(attr(result, "bootstrap"), fit$bootstrap)
  expect_identical(summary(fit, se = "HC1")$se.method, "HC1")
  expect_error(summary(fit, level = 1), "level")

  # The middle 50% interval for five draws ends at the second and fourth draws in order.
  term <- "share3:x1"
  limits <- c("25 %", "75 %")
  expect_equal(unname(result$coefficients[term, limits]),
               sort(fit$bootstrap$estimates[, term])[c(2, 4)])

  # An aggregate that values only one outcome has that outcome's bootstrap interval.
  margins <- effects(fit, marg.type = "aveacr", se = "boot")
  effects.summary <- summary(margins, varlist = c("x2", "x1"), level = 0.5)
  aggregate <- wtp(margins, c(0, 0, 1))
  aggregate.summary <- summary(aggregate, varlist = c("x2", "x1"), level = 0.5)
  expected <- effects.summary$table[effects.summary$table$Outcome == "share3", limits]
  expect_equal(as.matrix(aggregate.summary$table[, limits]), as.matrix(expected),
               ignore_attr = TRUE)
})
