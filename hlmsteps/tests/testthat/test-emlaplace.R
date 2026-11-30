x <- function(f) system.file("extdata", f, package = "hlmsteps")
near <- function(a, b, tol) expect_lt(max(abs(a - b)), tol)

test_that("EM-Laplace-2 reproduces HLM2 (Bernoulli: estimates, SEs, iterations, deviance)", {
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> level2("intercept", random = TRUE) |>
                 estimation("EMLaplace2", compat = TRUE))
  expect_equal(f$em_iterations, 17)                                   # HLM: "EM Laplace-2 iteration 17"
  near(coef(f), c(-0.448744, 0.714691), 3e-6)                         # HLM starts from its own PQL estimates (0.702918 vs 0.7029168)
  near(sqrt(diag(vcov(f))), c(0.055215, 0.040249), 2e-6)
  near(f$tau2[1, 1], 0.36567, 1e-5); near(f$se_tau$tau2[1, 1], 0.04618, 1e-5)
  near(deviance(f), 22039.216093, 2e-5)
})

test_that("EM-Laplace-2 reproduces HLM2 (Poisson, stopmacro 1e-7)", {
  h1 <- read.csv(x("hsb1.csv")); h1$cnt <- pmax(floor(h1$mathach / 5), 0)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(d, "cnt") |> outcome_distribution("poisson") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |>
                 estimation("EMLaplace2", compat = TRUE, em_control = list(stop = 1e-7)))
  expect_equal(f$em_iterations, 82)
  near(coef(f), c(0.551000, 0.267242, 0.210132), 1e-6)
  near(sqrt(diag(vcov(f))), c(0.031055, 0.046413, 0.012289), 1e-6)
  near(f$tau2[1, 1], 0.06526, 1e-5); near(f$se_tau$tau2[1, 1], 0.00900, 1e-5)
  near(deviance(f), 36768.148656, 2e-5)
})
