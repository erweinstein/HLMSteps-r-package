# Convergence diagnostics (Vehtari et al., 2021), checked against the posterior package (version 1.8.0):
# rhat(), ess_bulk() and ess_tail() on the same draws gave these values.
test_that("rank-normalized R-hat and bulk/tail ESS match the posterior package", {
  e <- asNamespace("hlmsteps")
  set.seed(42); a <- replicate(4, as.numeric(arima.sim(list(ar = 0.8), 400)), simplify = FALSE); a[[4]] <- a[[4]] + 0.4
  expect_equal(e$.rhat(a), 1.062746717, tolerance = 1e-8)
  expect_equal(e$.ess(a), 105.103323416, tolerance = 1e-8)
  expect_equal(e$.ess_tail(a), 76.787206469, tolerance = 1e-8)
  set.seed(7); b <- replicate(3, rexp(300), simplify = FALSE)
  expect_equal(e$.rhat(b), 1.000378608, tolerance = 1e-8)
  expect_equal(e$.ess(b), 845.171498898, tolerance = 1e-8)
  expect_equal(e$.ess_tail(b), 762.643149596, tolerance = 1e-8)
  expect_true(is.na(e$.rhat(list(rep(1, 10), rep(1, 10)))))
})
