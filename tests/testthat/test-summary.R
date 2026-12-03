x <- data.frame(income = seq(-1, 1, length.out = 20L), urban = rep(0:1, 10L))
base <- 0.3 + 0.05*x$income - 0.02*x$urban
fit.base <- fmlogit(cbind(base = base, other = 1 - base), x, method = "NR")

test_that("Summaries preserve baseline conventions and requested covariate order", {
  fit <- fit.base
  coefficients <- summary(fit)$coefficients
  expect_identical(rownames(coefficients), paste("other", colnames(fit$x), sep = ":"))

  varlist <- c("urban", "income")
  margins <- effects(fit)
  table <- summary(margins, varlist = varlist)$table
  expect_identical(table$Term, rep(varlist, each = ncol(fit$y)))
  expect_identical(table$Outcome, rep(colnames(fit$y), times = length(varlist)))

  aggregate <- wtp(margins, c(0, 100))
  expect_identical(summary(aggregate, varlist = varlist)$table$Term, varlist)
})

test_that("Printed significance symbols use unrounded p-values", {
  margins <- effects(fit.base, varlist = "income", se = "HC1")

  # The displayed p-value rounds to 0.05, but the symbol should be a dot.
  margins$ztable$income[, "Pr(>|z|)"] <- 0.05001
  printed <- capture.output(print(summary(margins), signif.stars = TRUE))
  rows <- grep("^ *income ", printed, value = TRUE)
  expect_length(rows, ncol(fit.base$y))
  expect_true(all(endsWith(trimws(rows), ".")))
})

test_that("unnamed inputs acquire names throughout the fitted model", {
  x <- matrix(seq(-1, 1, length.out = 12L), ncol = 1L)
  y <- cbind(0.3 + 0.05*x[, 1L], 0.7 - 0.05*x[, 1L])
  fit <- fmlogit(y, x, method = "NR")
  expect_identical(colnames(fit$y), c("y1", "y2"))
  expect_identical(colnames(fit$x), c("(Intercept)", "x1"))
  expect_identical(dimnames(fit$coefficient), list(colnames(fit$y), colnames(fit$x)))
  expect_identical(colnames(fit$fitted.values), colnames(fit$y))
  expect_identical(rownames(fit$estimates$y2), colnames(fit$x))
  expect_identical(names(fit$raw.estimates), c("y2:(Intercept)", "y2:x1"))
  expect_identical(fit$formula.text, "(y1*, y2) ~ (Intercept) + x1")

  printed <- capture.output(value <- print(fit))
  expect_identical(value, fit)
  expect_true(any(grepl(fit$formula.text, printed, fixed = TRUE)))
  expect_true(any(grepl("y1", printed, fixed = TRUE)))
  expect_false(any(grepl("Standard errors|deviance|likelihood", printed)))
  expect_equal(unname(fit$coefficient[1L, ]), c(0, 0))
})

test_that("model summaries retain numeric precision and print selected inference", {
  fit <- fit.base
  hc <- summary(fit, digits = 2L)
  expect_identical(hc$coefficients, summary(fit, digits = 6L)$coefficients)
  expect_equal(unname(hc$coefficients), unname(fit$estimates[[1L]]))
  expect_identical(hc$tables, attr(hc, "tables"))
  expect_identical(hc$call, fit$call)
  expect_identical(hc$iterations, fit$optimiser$iterations)
  expect_identical(hc$returnCode, fit$conv.code)
  expect_identical(hc$returnMessage, fit$optimiser$message)
  expect_identical(rownames(summary(fit, varlist = c("urban", "income"))$coefficients),
                   c("other:urban", "other:income"))

  cr <- summary(fit, se = "CR0", cluster = rep(seq_len(10), each = 2L))
  expect_equal(cr$coefficients[, "Std. Error"], sqrt(diag(attr(cr, "vcov.full"))),
               ignore_attr = TRUE)
  printed <- capture.output(value <- print(cr))
  expect_identical(value, cr)
  expect_true(any(grepl("CR0 (10 clusters)", printed, fixed = TRUE)))
  expect_true(any(grepl("Signif. codes", printed, fixed = TRUE)))
  expect_true(any(grepl(paste("AIC:", format(cr$aic, digits = cr$digits)),
                         printed, fixed = TRUE)))
  expect_true(any(grepl("Convergence code:", printed, fixed = TRUE)))
  expect_true(any(grepl("In-sample share diagnostics:", printed, fixed = TRUE)))
  expect_false("estimates" %in% names(hc))
})


test_that("AIC extraction agrees with summaries and compares fitted models", {
  fit <- fit.base
  null <- fmlogit(fit$y, fit$x[, 1L, drop = FALSE], method = "NR")
  expect_equal(AIC(fit), summary(fit)$aic)
  expect_equal(AIC(fit, k = log(nrow(fit$y))),
               -2*fit$likelihood + log(nrow(fit$y))*length(fit$raw.estimates))
  comparison <- AIC(null, fit)
  expect_identical(rownames(comparison), c("null", "fit"))
  expect_equal(comparison$df, c(1L, 3L))
  expect_equal(comparison$AIC, c(AIC(null), AIC(fit)))
  expect_error(AIC(fit, list()), "fmlogit objects")
})

test_that("margins print compact tables without altering numeric results", {
  fit <- fit.base
  margins <- effects(fit, marg.type = "aveacr")
  tab <- summary(margins, varlist = c("urban", "income"))
  expect_false("estimates" %in% names(tab))
  table <- tab$table
  expect_identical(names(table), c("Term", "Outcome", "Estimate"))
  expect_identical(table$Outcome, rep(colnames(fit$y), 2L))
  expect_equal(table$Estimate, as.vector(margins$effects[, c("urban", "income")]))
  expect_identical(summary(margins, digits = 2)$table, summary(margins, digits = 6)$table)
  printed <- capture.output(value <- print(margins))
  expect_identical(value, margins)
  expect_identical(printed, capture.output(print(summary(margins))))
  expect_true(any(grepl("using the model weights.", printed, fixed = TRUE)))
  expect_true(any(grepl("Standard errors: not computed", printed, fixed = TRUE)))
  expect_false(any(grepl("Std. Error", printed, fixed = TRUE)))
})

test_that("effect summaries identify analytical and simulated inference", {
  fit <- fit.base
  cluster <- rep(seq_len(10), each = 2L)
  cr <- effects(fit, marg.type = "aveacr", se = "CR0", cluster = cluster)
  tab <- summary(cr)
  expect_equal(tab$table[, 3:6], data.frame(do.call(rbind, cr$ztable), row.names = NULL),
               ignore_attr = TRUE)
  expect_output(print(tab), "delta method (CR0; 10 clusters)", fixed = TRUE)
  hc <- summary(cr, se = "HC0")
  expect_output(print(hc), "delta method (HC0)", fixed = TRUE)
  expect_equal(attr(hc, "vcov.full"), effects(fit, marg.type = "aveacr", se = "HC0")$vcov.full)
  kr <- effects(cr$model, se = "KR0", R = 4L)
  expect_output(print(kr), "4 draws; CR0 coefficient covariance; 10 clusters", fixed = TRUE)
})

test_that("discrete summaries show the original endpoints and supplied values", {
  fit <- fit.base
  outlier <- fit$x[1L, , drop = FALSE]
  outlier[, "income"] <- 100
  fit <- fmlogit(rbind(fit$y, fit$y[1L, ]), rbind(fit$x, outlier),
                  weights = c(rep(1, nrow(fit$x)), 0), method = "NR")
  margins <- effects(fit, effect = "discrete", at = c(0.2, 0), se = "HC0")
  tab <- summary(margins, varlist = c("urban", "income"))
  expect_equal(tab$contrasts, cbind(From = c(urban = 0, income = -1), To = c(1, 1)))
  expect_equal(tab$at, c(income = 0.2, urban = 0))
  expect_output(print(tab), "Contrast", fixed = TRUE)
  expect_output(print(tab), "0 -> 1", fixed = TRUE)
  aggregate <- wtp(margins, c(5, 25))
  expect_identical(aggregate$values, c(base = 5, other = 25))
  expect_output(print(aggregate), "Outcome values: base = 5, other = 25", fixed = TRUE)
  expect_equal(attr(summary(aggregate, varlist = "urban"), "tables"),
               aggregate$wtp["urban", , drop = FALSE])
  point <- wtp(effects(fit), c(5, 25))
  expect_output(print(point), "Standard errors: not computed", fixed = TRUE)
  expect_equal(summary(point)$table$Estimate, as.vector(point$wtp))
})
