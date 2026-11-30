# HLM2's undocumented TAYLOR: keyword (command files only): the population-average step with the
# fitted mean replaced by its second- or fourth-order Taylor average over the random effects.
test_that("estimation(taylor =) reproduces HLM2's TAYLOR:2 and TAYLOR:4 runs", {
  h1 <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")); h2 <- read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  h1$hiach <- as.numeric(h1$mathach >= 15); d <- hlm_data(h1, h2, id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> level2("intrcpt1", random = TRUE) |> level2("ses")
  p2 <- run_model(s |> estimation(taylor = 2))$population_average
  expect_equal(unname(p2$gamma), c(-0.449461, 0.714898), tolerance = 2e-6)
  expect_equal(unname(sqrt(diag(p2$vcov))), c(0.053265, 0.037709), tolerance = 2e-5)
  expect_equal(unname(sqrt(diag(p2$vcov_robust))), c(0.049600, 0.036138), tolerance = 2e-5)
  p4 <- run_model(s |> estimation(taylor = 4))$population_average
  expect_equal(unname(p4$gamma), c(-0.445261, 0.708610), tolerance = 2e-6)
  expect_equal(unname(sqrt(diag(p4$vcov_robust))), c(0.049612, 0.036146), tolerance = 2e-5)
  expect_error(s |> estimation(taylor = 3), "2 or 4")
})
