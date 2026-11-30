# HLM2's profile likelihood (RUNPROFILE:y,4, then HOLDTAU at 5 points with
# DOPROFLIKE:k): HSB, MATHACH, random intercept, full ML. Values read from the
# proflike.dat file HLM 8.2 wrote (Nov 27, 2026).
test_that("profile_likelihood() reproduces HLM2's profile likelihood file", {
  h1 <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  h2 <- read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  d <- hlm_data(h1, h2, id2 = "id")
  f <- run_model(hlm_model(d, "mathach") |> estimation("ML", compat = TRUE))
  p <- profile_likelihood(f, points = 4, compat = TRUE)
  expect_equal(unname(p$limits), c(6.6946107131732155, 10.675880465429934), tolerance = 1e-6)
  expect_equal(p$profile$loglik, c(-23559.0009393, -23557.3565191, -23556.9936354, -23557.4650988, -23558.4916885),
               tolerance = 1e-9)   # absolute differences below 2e-5
  expect_equal(as.vector(p$eb[1:3, c(1, 5)]), c(10.03935033, 13.34575878, 8.179825549, 9.92661943, 13.39871415, 7.990579825),
               tolerance = 1e-6)
  expect_s3_class(p, "hlm_profile")
  expect_error(profile_likelihood(run_model(hlm_model(d, "mathach") |> level1("ses", "group") |>
                                             level2("ses", random = TRUE))), "one random coefficient")
})
