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

test_that("three-level quadrature's exact gradient: the numerical gradient, in Rust and in R", {
  skip_if_not(hlmsteps:::.rust_available())
  eg <- eg_small(4)
  # (two random effects at each level, so both adaptations' covariance factors are 2 x 2)
  s <- hlm_model(eg, "mo") |> outcome_distribution("ordinal") |> level1("year") |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", random = TRUE) |> level3("year", "intercept", random = TRUE) |> estimation(method = "Laplace")
  fl <- run_model(s)
  D3 <- hlmsteps:::.chan3_data(fl$slap_de, fl$build)
  G2 <- hlmsteps:::.chan3_grid(hlmsteps:::.gh(3), 2); attr(G2, "gh") <- hlmsteps:::.gh(3); G3 <- G2
  par <- fl$slap$par + 0.03 * ((seq_along(fl$slap$par) %% 3) - 1)
  ex <- hlmsteps:::.chan3_llg_rust(D3, par, G2, G3, TRUE)
  ng <- vapply(seq_along(par), function(k) { h <- 1e-5 * max(1, abs(par[k])); a <- par; a[k] <- a[k] + h; b <- par; b[k] <- b[k] - h
    (hlmsteps:::.chan3_llg_rust(D3, a, G2, G3, FALSE)$ll - hlmsteps:::.chan3_llg_rust(D3, b, G2, G3, FALSE)$ll) / (2 * h) }, 1)
  expect_equal(ex$grad, ng, tolerance = 1e-6)
  # (the fixed-adaptation score is not the gradient)
  expect_gt(max(abs(hlmsteps:::.chan3_llg_rust(D3, par, G2, G3, FALSE)$grad - ng)), 1e-3)
  r <- hlmsteps:::.chan3_loglik_r(D3, par, G2, G3, grad = TRUE, exact = TRUE)
  expect_equal(r$ll, ex$ll, tolerance = 1e-12)
  expect_equal(r$g, ex$grad, tolerance = 1e-9)
})

test_that("three-level Bernoulli AGQ: nested quadrature by default, HLM3's on request (Dec 28, 2026)", {
  skip_if_not(hlmsteps:::.rust_available())
  eg <- eg_small(6)
  s <- hlm_model(eg, "hi") |> outcome_distribution("bernoulli") |> level1("year") |> level2("intercept", random = TRUE) |>
    level3("intercept", "intercept", random = TRUE) |> estimation(method = "AGQ", points = 6)
  a <- run_model(s); h <- run_model(s |> estimation(hlm_agq = TRUE))
  expect_s3_class(a, "hlm_fit"); expect_equal(a$settings$agq_points3, c(30, 6))
  # one level-2 effect: the two quadratures nearly agree
  expect_equal(deviance(a), deviance(h), tolerance = 1e-6)
  expect_equal(unname(a$gamma), unname(h$gamma), tolerance = 1e-3)
  expect_true(any(grepl("nested adaptive Gauss-Hermite quadrature at each level-3 unit's joint mode (30 points per level-2 and 6 per level-3", capture.output(print(a)), fixed = TRUE)))
  old <- options(hlmsteps.backend = "r"); on.exit(options(old)); b <- run_model(s); options(old)
  expect_equal(deviance(a), deviance(b), tolerance = 1e-10)
  expect_error(run_model(hlm_model(eg, "mo") |> outcome_distribution("ordinal") |> level1("year") |> level2("intercept", random = TRUE) |>
    level3("intercept", "intercept", random = TRUE) |> estimation(method = "AGQ", hlm_agq = TRUE)), "is for three-level Bernoulli, binomial and Poisson")
})
