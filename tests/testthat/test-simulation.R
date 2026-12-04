test_that("Share simulation validates its inputs and preserves the caller seed", {
  expect_error(simulatedShares(J = 1L), "integer >= 2")
  expect_error(simulatedShares(concentration = 0), "positive finite")
  restore.seed <- preserveSeed()
  on.exit(restore.seed(), add = TRUE)
  set.seed(123L)
  caller.seed <- .Random.seed
  expect_error(simulatedShares(N = 2L, J = 2L, K = 1L, concentration = .Machine$double.xmin),
               "Dirichlet simulation failed numerically")
  expect_identical(.Random.seed, caller.seed)

  rm(".Random.seed", envir = .GlobalEnv)
  simulatedShares(N = 2L, J = 2L, K = 1L)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
})
