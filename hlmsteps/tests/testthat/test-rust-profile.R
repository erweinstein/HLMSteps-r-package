# The compiled profiled likelihood and two-level PQL's EB step (src/rust/src/prof.rs,
# Dec 11, 2026) against their R twins.
x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("the compiled profiled likelihood equals .profile_r() at any theta", {
  skip_if_not(hlmsteps:::.rust_available())
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
  d <- hlm_data(h1, h2, id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", "sector", random = TRUE)
  b <- hlmsteps:::.build(s); pr <- hlmsteps:::.prep(b)
  set.seed(3)
  for (k in 1:5) {
    L2 <- matrix(c(runif(1, 0.1, 1), runif(1, -0.5, 0.5), 0, runif(1, 0.01, 0.5)), 2, 2)
    a <- hlmsteps:::.profile_r(pr, L2, matrix(0, 0, 0)); r <- hlmsteps:::.profile_rs(pr, L2, matrix(0, 0, 0))
    expect_equal(r$ld, a$ld, tolerance = 1e-12); expect_equal(r$XMX, a$XMX, tolerance = 1e-12)
    expect_equal(r$XMy, a$XMy, tolerance = 1e-12); expect_equal(r$yMy, a$yMy, tolerance = 1e-12)
  }
  # three levels (EG: random intercepts and YEAR slopes at both levels)
  e1 <- read.csv(x("eg1.csv.gz")); e2 <- read.csv(x("eg2.csv.gz")); e3 <- read.csv(x("eg3.csv"))
  de <- hlm_data(e1, e2, e3, id2 = "childid", id3 = "schoolid")
  s3 <- hlm_model(de, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", random = TRUE) |> level3("year", "intercept", random = TRUE)
  b3 <- hlmsteps:::.build(s3); pr3 <- hlmsteps:::.prep(b3)
  L2 <- matrix(c(1.4, 0.05, 0, 0.15), 2, 2); L3 <- matrix(c(0.5, 0.02, 0, 0.1), 2, 2)
  a <- hlmsteps:::.profile_r(pr3, L2, L3); r <- hlmsteps:::.profile_rs(pr3, L2, L3)
  expect_equal(r$ld, a$ld, tolerance = 1e-12); expect_equal(r$XMX, a$XMX, tolerance = 1e-11)
  expect_equal(r$XMy, a$XMy, tolerance = 1e-11); expect_equal(r$yMy, a$yMy, tolerance = 1e-11)
})

test_that("linear and PQL fits agree between the compiled and the R backends", {
  skip_if_not(hlmsteps:::.rust_available())
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv")); h1$hi <- as.integer(h1$mathach > 13)
  d <- hlm_data(h1, h2, id2 = "id")
  lin <- hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", "sector", random = TRUE)
  bin <- hlm_model(d, "hi") |> outcome_distribution("bernoulli") |> level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE)
  on.exit(options(hlmsteps.backend = NULL))
  fits <- lapply(c("r", "rust"), function(be) { options(hlmsteps.backend = be); list(lin = run_model(lin), bin = run_model(bin)) })
  # (the linear fits stop where the restricted likelihood is flat to about 1e-10, so
  # the slope variance can differ in its fifth digit, as between two optimizer runs)
  expect_equal(fits[[2]]$lin$deviance, fits[[1]]$lin$deviance, tolerance = 1e-12)
  expect_equal(fits[[2]]$lin$gamma, fits[[1]]$lin$gamma, tolerance = 1e-6)
  expect_equal(fits[[2]]$lin$tau2, fits[[1]]$lin$tau2, tolerance = 1e-4)
  # PQL: the same macro iterations, estimates to 1e-9
  expect_equal(fits[[2]]$bin$gamma, fits[[1]]$bin$gamma, tolerance = 1e-9)
  expect_equal(fits[[2]]$bin$tau2, fits[[1]]$bin$tau2, tolerance = 1e-9)
})
