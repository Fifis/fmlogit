s <- simulatedShares(N = 24L, J = 3L, K = 3L, seed = 1L)
N <- nrow(s$x)
cluster <- rep(seq_len(N/2L), each = 2L)
weights <- exp(s$x[, "x1"]/3)
weights[1:2] <- 0

parallel <- if (.Platform$OS.type == "windows") "no" else "multicore"
set.seed(93L)
quiet <- capture.output(
  fit <- fmlogit(s$y.dirichlet, s$x, weights = weights, cluster = cluster,
                 boot = TRUE, R = 4L, seed = NULL,
                 progress = FALSE, parallel = parallel, ncpus = 2L)
)
saved <- fit$bootstrap

test_that("Bootstrap summaries reuse refits for coefficients and valued effects", {
  expect_length(quiet, 0)
  terms <- c("x2", "x1")
  level <- 1/3
  capture.output(result <- summary(fit, varlist = terms, level = level, print = TRUE))
  limits <- grep(" %$", colnames(result$coefficients), value = TRUE)
  expect_identical(attr(result, "bootstrap"), saved)
  expect_identical(result$timings, fit$timings)
  expect_identical(attr(summary(fit, se = "CR1"), "vcov.full"), vcov(fit))
  expect_error(summary(fit, level = 1), "level")

  # The middle third of four draws is bounded by the two interior order statistics.
  term <- "share3:x1"
  expect_equal(unname(result$coefficients[term, limits]),
               sort(saved$estimates[, term])[2:3])

  reused <- capture.output(
    margins <- effects(fit, effect = "discrete", marg.type = "aveacr",
                       varlist = terms, se = NULL, progress = TRUE)
  )
  expect_identical(trimws(reused[grepl("^Bootstrap", reused)]), "Bootstrap effects")
  expect_gte(margins$timings[["bootstrap"]], saved$elapsed)
  effects.summary <- summary(margins, level = level)
  expect_identical(summary(margins, se = "CR1")$se.method, "CR1")
  aggregate <- wtp(margins, c(0, 0, 1))
  expect_warning(aggregate.summary <- summary(aggregate,
    varlist = c("x2", "unavailable", "x1"), level = level), "requested covariates were not found")
  expect_identical(aggregate.summary$timings, margins$timings)
  expected <- effects.summary$table[effects.summary$table$Outcome == "share3", limits]
  expect_equal(as.matrix(aggregate.summary$table[, limits]), as.matrix(expected), ignore_attr = TRUE)
  aggregate$bootstrap.estimates <- aggregate$bootstrap.estimates[1L, , drop = FALSE]
  expect_error(summary(aggregate), "Saved bootstrap estimates are unavailable or invalid")

  # The refit solves the score equation on the sampled clusters.
  drawn <- boot::boot.array(saved$result, indices = TRUE)[which(saved$success)[1L], ]
  rows <- unlist(lapply(drawn, function(g) which(cluster == g)), use.names = FALSE)
  point <- fit
  point$raw.estimates <- saved$estimates[1L, ]
  resample <- point
  resample$x <- fit$x[rows, , drop = FALSE]
  resample$y <- fit$y[rows, , drop = FALSE]
  resample$weights <- fit$weights[rows]
  expect_lt(max(abs(colSums(predict(resample, type = "score")))), 1e-4)

  # Average the refit's effects on the original rows.
  expected <- effects(point, effect = "discrete", marg.type = "aveacr",
                      varlist = terms, se = "CR1")
  expect_equal(unname(margins$bootstrap.estimates[1L, ]), as.vector(expected$effects),
               tolerance = 1e-5)

  kr <- effects(margins$model, se = "KR1", R = 4L)
  expect_equal(vcov(kr$model), attr(summary(fit, se = "CR1"), "vcov.full"))
  expect_true(all(is.finite(kr$timings) & kr$timings >= 0))
  expect_output(print(summary(kr)),
                "Krinsky-Robb simulation with 4 draws took [0-9]+\\.[0-9]{2} seconds")
})

test_that("Progress leaves bootstrap results and the caller's seed intact", {
  plain <- fit
  plain$bootstrap <- NULL
  margins <- effects(plain)
  caller.seed <- .Random.seed
  fresh <- capture.output(
    result <- summary(margins, se = "boot", R = saved$R, seed = 93L,
                      progress = TRUE, parallel = parallel, ncpus = 2L)
  )
  expect_identical(trimws(fresh[grepl("^Bootstrap", fresh)]),
                   c("Bootstrap refits", "Bootstrap effects"))
  expect_true(any(grepl("100%", fresh, fixed = TRUE)))
  expect_identical(attr(result, "bootstrap")$result$t, saved$result$t)
  expect_identical(.Random.seed, caller.seed)

  expect_error(fmlogit(plain$y, plain$x, progress = NA), "progress")
  expect_error(effects(plain, progress = NA), "progress")
  expect_error(summary(plain, progress = NA), "progress")
  expect_error(summary(margins, progress = NA), "progress")
})
