# REML for four-level linear models (Dec 11, 2026; HLM4 itself has full ML only). Reference
# values: lme4 1.1-35 (lmer, REML = TRUE, bobyqa with rhoend = 1e-12) on the same data, with
# nested IDs made unique; REMLcrit() agreed with hlmsteps' deviance to 1e-10.
x <- function(f) system.file("extdata", f, package = "hlmsteps")
r <- function(k) read.csv(x(paste0("sim4_l", k, ".csv")))

test_that("four-level REML gives lme4's restricted likelihood and estimates", {
  d <- hlm_data(r(1), r(2), r(3), id2 = "stid", id3 = "clid", level4 = r(4), id4 = "schid")
  b <- hlm_model(d, "y") |> level1("time") |> level2("intercept", "female", random = TRUE) |> level2("time", random = TRUE) |>
    level3("intercept", "intercept", "small", random = TRUE) |> level4("intercept/intercept/intercept", "sw", random = TRUE)
  expect_message(spec <- b |> estimation(method = "REML"), "four-level program uses full ML only")
  f <- run_model(spec)
  expect_identical(f$method, "REML")
  expect_equal(f$deviance, 9394.089802, tolerance = 1e-9)
  expect_equal(unname(f$gamma), c(9.987299, 0.514617, 0.367537, 0.316484, 0.904316), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(f$vcov))), c(0.148019, 0.136465, 0.144785, 0.082582, 0.017082), tolerance = 1e-5)
  expect_equal(f$sigma2, 0.485200, tolerance = 1e-5)
  expect_equal(f$tau2[lower.tri(f$tau2, TRUE)], c(0.852559, 0.100701, 0.160054), tolerance = 1e-5)
  expect_equal(c(f$tau3), 0.307670, tolerance = 1e-5)
  expect_equal(c(f$tau4), 0.364171, tolerance = 1e-5)
  expect_equal(f$npar, 6)   # variance components only, as at two levels
  expect_match(paste(capture.output(print(f)), collapse = "\n"), "restricted maximum likelihood")
  # ML is still the default, and unchanged (lme4: 9378.112034)
  fm <- run_model(b)
  expect_identical(fm$method, "ML")
  expect_equal(fm$deviance, 9378.112034, tolerance = 1e-8)
})
