eg_small <- function(nsch = 8) {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  l1 <- utils::read.csv(x("eg1.csv.gz")); l2 <- utils::read.csv(x("eg2.csv.gz")); l3 <- utils::read.csv(x("eg3.csv"))
  l1$mo <- cut(l1$math, stats::quantile(l1$math, c(0, .33, .67, 1)), include.lowest = TRUE, labels = FALSE) - 1
  keep <- unique(l3$schoolid)[seq_len(nsch)]
  l3 <- l3[l3$schoolid %in% keep, ]; l2 <- l2[l2$schoolid %in% keep, ]; l1 <- l1[l1$childid %in% l2$childid, ]
  hlm_data(l1, l2, l3, id2 = "childid", id3 = "schoolid")
}

test_that("three-level adaptive quadrature: one point is the sparse Laplace approximation, and R and Rust agree", {
  skip_if_not(hlmsteps:::.rust_available())
  eg <- eg_small()
  s <- hlm_model(eg, "mo") |> outcome_distribution("ordinal") |> level1("year") |> estimation(method = "Laplace")
  fl <- run_model(s)
  D3 <- hlmsteps:::.chan3_data(fl$slap_de, fl$build)
  G1 <- hlmsteps:::.chan3_grid(hlmsteps:::.gh(1), 1)
  expect_equal(hlmsteps:::.chan3_loglik_r(D3, fl$slap$par, G1, G1), -fl$deviance / 2, tolerance = 1e-9)
  a <- run_model(estimation(s, method = "AGQ", points = 5))
  op <- options(hlmsteps.backend = "r"); on.exit(options(op))
  b <- run_model(estimation(s, method = "AGQ", points = 5))
  expect_equal(a$deviance, b$deviance, tolerance = 1e-9)
  expect_equal(unname(a$gamma), unname(b$gamma), tolerance = 1e-6)
  expect_equal(c(a$tau2, a$tau3), c(b$tau2, b$tau3), tolerance = 1e-6)
  expect_lt(a$deviance, fl$deviance)
  expect_true(any(grepl("adaptive Gauss-Hermite quadrature, nested: 5 points", capture.output(print(a)), fixed = TRUE)))
})

test_that("three-level adaptive quadrature reproduces the Bernoulli and Poisson kernel's likelihood", {
  skip_if_not(hlmsteps:::.rust_available())
  skip_on_cran()
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  eg <- hlm_data(utils::read.csv(x("eg1.csv.gz")), utils::read.csv(x("eg2.csv.gz")), utils::read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "cnt") |> outcome_distribution("poisson") |> level1("year") |> estimation(method = "AGQ")
  a <- hlmsteps:::.run_nested3_agq(s)
  # .run_agq3()'s (HLM3's adaptive quadrature, 20 outer and 30 inner points): 22554.603975
  expect_equal(a$deviance, 22554.603975, tolerance = 1e-9)
  expect_equal(unname(a$gamma), c(0.6872187, 0.3067627), tolerance = 1e-6)
  expect_equal(c(a$tau2[1, 1], a$tau3[1, 1]), c(0.02752063, 0.02816757), tolerance = 1e-5)
})
