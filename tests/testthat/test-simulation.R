test_that("Share simulation rejects invalid dimensions and numerical underflow", {
  expect_error(simulatedShares(J = 1L), "integer >= 2")
  expect_error(simulatedShares(concentration = 0), "positive finite")
  expect_error(simulatedShares(N = 2L, J = 2L, K = 1L, concentration = .Machine$double.xmin),
               "Dirichlet simulation failed numerically")
})
