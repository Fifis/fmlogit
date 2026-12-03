x <- cbind(income = c(seq(-1, 1, length.out = 20L), 100), urban = c(rep(0:1, 10L), 0))
share <- plogis(-0.2 + 3*pmin(x[, "income"], 1) - 0.3*x[, "urban"]) + 0.01*sin(seq_len(nrow(x)))
fit.summary <- fmlogit(unname(cbind(1 - share, share)), unname(x),
                      weights = c(rep(1, 20L), 0), method = "NR")

test_that("Unnamed fitted models print a baseline and compare by AIC", {
  expect_output(print(fit.summary), "(y1*, y2) ~ (Intercept) + x1 + x2", fixed = TRUE)
  expect_output(summary(fit.summary, print = TRUE), "Positive-weight observations: 20",
                fixed = TRUE)
  null <- fmlogit(fit.summary$y, fit.summary$x[, 1L, drop = FALSE],
                  weights = fit.summary$weights, method = "NR")
  expect_lt(AIC(null, fit.summary)$AIC[2L], AIC(null))
  expect_error(AIC(fit.summary, list()), "fmlogit objects")
})

test_that("Margins summaries report clustered inference and use the unrounded p-value", {
  cluster <- c(rep(1:10, each = 2L), 10L)
  margins <- effects(fit.summary, varlist = "x1", se = "HC0")
  margins$se.method <- "HC"  # Earlier saved effects used the unnumbered label.
  expect_output(summary(margins, cluster = cluster, print = TRUE),
                "delta method (CR0; 10 clusters)", fixed = TRUE)
  kr <- effects(fit.summary, varlist = "x1", cluster = cluster, se = "KR0", R = 4L)
  expect_output(print(kr, digits = 4), "CR0 coefficient covariance; 10 clusters", fixed = TRUE)
  legacy <- kr
  legacy$se.method <- legacy$ztable <- NULL
  expect_equal(summary(legacy)$table, summary(kr)$table)

  # Printing with two digits must still classify 0.05001 above the 5% threshold.
  margins$ztable$x1[, "Pr(>|z|)"] <- 0.05001
  expect_output(print(summary(margins), digits = 2, signif.stars = TRUE), "0\\.05 +\\.")
})

test_that("Discrete summaries use the supported endpoints at the supplied profile", {
  margins <- effects(fit.summary, effect = "discrete", at = c(0.2, 0), se = "HC0")
  tab <- summary(margins, varlist = c("x2", "x1"))
  expect_equal(tab$contrasts, cbind(From = c(x2 = 0, x1 = -1), To = c(1, 1)))
  expect_equal(tab$at, c(x1 = 0.2, x2 = 0))

  aggregate <- wtp(margins, c(5, 25))
  expect_output(print(aggregate, digits = 4), "0 -> 1", fixed = TRUE)
  point <- wtp(effects(fit.summary, effect = "discrete"), c(5, 25))
  expect_output(summary(point, print = TRUE), "Standard errors: not computed", fixed = TRUE)
  expect_error(suppressWarnings(summary(point, varlist = "unavailable")),
               "No matching variables")
})
