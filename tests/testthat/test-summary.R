summaryModel <- function() {
  x <- data.frame(income = seq(-1, 1, length.out = 40), urban = rep(0:1, 20))
  y <- cbind(base = 0.3 + 0.05*x$income - 0.02*x$urban)
  y <- cbind(y, other = 1 - y[, "base"])
  fmlogit(y, x, print.level = 0L)
}

test_that("Summaries preserve baseline conventions and requested covariate order", {
  fit <- summaryModel()
  table <- summary(fit, add.info = FALSE)$estimates
  expect_identical(rownames(table), colnames(fit$x))
  expect_identical(colnames(table), colnames(fit$y)[-1L])

  varlist <- c("urban", "income")
  table <- summary(fit, varlist = varlist, add.info = FALSE)$estimates
  expect_identical(rownames(table), varlist)

  margins <- effects(fit)
  table <- summary(margins, varlist = varlist, add.info = FALSE)$estimates
  expect_identical(rownames(table), varlist)
  expect_identical(colnames(table), colnames(fit$y))

  aggregate <- wtp(margins, c(0, 100))
  expect_identical(colnames(summary(aggregate, varlist = varlist)), varlist)
})

test_that("Rounding p-values cannot give a non-significant estimate a star", {
  fit <- summaryModel()
  set.seed(123)
  margins <- effects(fit, varlist = "income", se = TRUE, R = 10L)
  aggregate <- wtp(margins, c(0, 100))

  # A p-value just above 5% must remain non-significant after table formatting.
  fit$estimates[[1L]][, 4L] <- 0.05001
  margins$ztable$income[, "Pr(>|z|)"] <- 0.05001
  aggregate$wtp[, "Pr(>|z|)"] <- 0.05001
  sigcode <- c(0.05, 0.01, 0.001)
  tables <- list(
    summary(fit, add.info = FALSE, sigcode = sigcode)$estimates,
    summary(margins, add.info = FALSE, sigcode = sigcode)$estimates,
    summary(aggregate, sigcode = sigcode)
  )
  for (table in tables) expect_false(any(grepl("*", as.matrix(table), fixed = TRUE)))
})

test_that("unnamed inputs acquire names throughout the fitted model", {
  x <- matrix(seq(-1, 1, length.out = 40), ncol = 1L)
  y <- cbind(0.3 + 0.05*x[, 1L], 0.7 - 0.05*x[, 1L])
  fit <- fmlogit(y, x, print.level = 0L)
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
  fit <- summaryModel()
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

  cr <- summary(fit, se = "CR0", cluster = rep(seq_len(10), each = 4L))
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
  expect_false(any(grepl("In-sample share diagnostics:",
                         capture.output(print(summary(fit, add.info = FALSE))), fixed = TRUE)))
  legacy <- summary(fit, list = FALSE)
  expect_s3_class(legacy, "data.frame")
  names(legacy) <- "digits"
  expect_output(print(legacy), "digits")
  margins <- summary(effects(fit), digits = 6L)
  expect_output(print(margins), format(margins$estimates[1L, 1L]), fixed = TRUE)
})


test_that("AIC extraction agrees with summaries and compares fitted models", {
  fit <- summaryModel()
  null <- fmlogit(fit$y, fit$x[, 1L, drop = FALSE], print.level = 0L)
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
  fit <- summaryModel()
  margins <- effects(fit, marg.type = "aveacr")
  table <- summary(margins, varlist = c("urban", "income"))$table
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

test_that("effect summaries identify analytical, simulated and bootstrap inference", {
  fit <- summaryModel()
  cluster <- rep(seq_len(10), each = 4L)
  cr <- effects(fit, marg.type = "aveacr", se = "CR0", cluster = cluster)
  tab <- summary(cr)
  expect_equal(tab$table[, 3:6], data.frame(do.call(rbind, cr$ztable), row.names = NULL),
               ignore_attr = TRUE)
  expect_output(print(tab), "delta method (CR0; 10 clusters)", fixed = TRUE)
  hc <- summary(cr, se = "HC0")
  expect_output(print(hc), "delta method (HC0)", fixed = TRUE)
  expect_equal(attr(hc, "vcov.full"), effects(fit, marg.type = "aveacr", se = "HC0")$vcov.full)
  kr <- effects(cr$model, se = "KR0", R = 12L)
  expect_output(print(kr), "12 draws; CR0 coefficient covariance; 10 clusters", fixed = TRUE)

  boot <- fmlogit(fit$y, fit$x, cluster = cluster, boot = TRUE, R = 7L,
                  method = "BFGS", print.level = 0L)
  margins <- effects(boot, se = "boot")
  expect_output(print(margins), "7 successful refits; 10 clusters", fixed = TRUE)
  aggregate <- wtp(margins, c(0, 100))
  expect_identical(capture.output(print(aggregate)), capture.output(print(summary(aggregate))))
  expect_output(print(aggregate), "7 successful refits; 10 clusters", fixed = TRUE)
  expect_equal(attr(summary(aggregate), "tables"), aggregate$wtp)
})

test_that("discrete summaries show the original endpoints and supplied values", {
  fit <- summaryModel()
  outlier <- fit$x[1L, , drop = FALSE]
  outlier[, "income"] <- 100
  fit <- fmlogit(rbind(fit$y, fit$y[1L, ]), rbind(fit$x, outlier),
                  weights = c(rep(1, 40), 0), print.level = 0L)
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
  expect_equal(unname(as.matrix(summary(point))), unname(point$wtp), ignore_attr = TRUE)
})
