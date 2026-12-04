x <- cbind(income = c(seq(-1, 1, length.out = 20L), 100), urban = c(rep(0:1, 10L), 0))
share <- plogis(-0.2 + 3*pmin(x[, "income"], 1) - 0.3*x[, "urban"]) + 0.01*sin(seq_len(nrow(x)))
share[1:2] <- c(0, 1)
fit.summary <- fmlogit(unname(cbind(1 - share, share)), unname(x),
                      weights = c(rep(1:2, 10L), 0), se = "HC0")

test_that("Unnamed fitted models print a baseline and compare by AIC", {
  expect_output(print(fit.summary), "(y1*, y2) ~ (Intercept) + x1 + x2", fixed = TRUE)
  null <- fmlogit(fit.summary$y, fit.summary$x[, 1L, drop = FALSE],
                  weights = fit.summary$weights)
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
  expect_output(summary(kr, digits = 4, print = TRUE), "CR0 coefficient covariance; 10 clusters", fixed = TRUE)
  legacy <- kr
  legacy$se.method <- legacy$ztable <- NULL
  expect_equal(summary(legacy)$table, summary(kr)$table)

  # Printing with two digits must still classify 0.05001 above the 5% threshold.
  margins$ztable$x1[, "Pr(>|z|)"] <- 0.05001
  expect_output(print(summary(margins), digits = 2, signif.stars = TRUE), "0\\.05 +\\.")
})

test_that("Discrete summaries use the supported endpoints at the supplied profile", {
  margins <- effects(fit.summary, effect = "discrete", at = c(0.2, 0))
  expect_false(any(grepl("Standard errors:|Std\\. Error", capture.output(print(margins)))))
  tab <- summary(margins, varlist = c("x2", "x1"))
  expect_identical(tab$se.method, "HC0")
  expect_output(print(tab), "Estimate +Std\\. Error +z value +Pr\\(")
  expect_equal(tab$contrasts, cbind(From = c(x2 = 0, x1 = -1), To = c(1, 1)))
  expect_equal(tab$at, c(x1 = 0.2, x2 = 0))

  aggregate <- wtp(margins, c(5, 25))
  expect_output(print(aggregate, digits = 4), "0 -> 1", fixed = TRUE)
  expect_error(suppressWarnings(summary(aggregate, varlist = "unavailable")),
               "No matching variables")
})

test_that("Binary diagnostics match a weighted quasi-binomial GLM", {
  fit <- fit.summary
  w <- weights(fit)
  info <- summary(fit)
  reference <- glm(fit$y[, 2L] ~ fit$x[, -1L],
                   weights = w/mean(w[w > 0]), family = quasibinomial())
  fields <- c("deviance", "null.deviance", "df.residual", "df.null")
  expect_equal(info[fields], reference[fields], tolerance = 1e-7)

  # Older saved fits may lack optimiser and inference labels.
  fit$optimiser <- fit$se.method <- NULL
  fit$weights <- w*100
  expect_equal(summary(fit)[c(fields, "se.method")], info[c(fields, "se.method")])

  fit$raw.estimates[1L] <- -1000
  expect_true(is.finite(summary(fit)$deviance))
})

test_that("Wald inference responds to covariance scale and rejects numerical rank deficiency", {
  fit <- fit.summary
  info <- summary(fit)$wald
  fit$vcov.full <- fit$vcov.full*4
  expect_equal(summary(fit)$wald$statistic, info$statistic/4)

  # Cholesky can succeed on this numerically rank-one slope covariance.
  fit$vcov.full[2:3, 2:3] <- matrix(c(1, 1, 1, 1 + .Machine$double.eps), 2L)
  expect_output(summary(fit, print = TRUE), "Wald test of slopes: unavailable", fixed = TRUE)
})
