# Joint Bayes factors for sets of fixed effects (Dec 19, 2026): bayes_factors_joint() against
# the single-effect estimates and against the exact Bayes factor of a random-intercept model
# (helper-bf-exact.R: each model's marginal likelihood by quadrature over sigma^2 and tau)

.sim_ri <- function(J, n, g01, g10, seed, tau = 0.3) {
  set.seed(seed)
  w <- rnorm(J); u <- rnorm(J, 0, sqrt(tau)); id <- rep(seq_len(J), each = n)
  x <- rnorm(J * n)
  y <- 1 + g01 * w[id] + g10 * x + u[id] + rnorm(J * n)
  d1 <- data.frame(id = id, y = y, x = x); d2 <- data.frame(id = seq_len(J), w = w)
  hlm_model(hlm_data(d1, d2, id2 = "id"), "y") |> level1("x") |> level2("intercept", "w", random = TRUE)
}

test_that("a set of one is the single effect's Bayes factor", {
  skip_if_not(.use_rust())
  s <- .sim_ri(30, 8, 0.25, 0.1, 1)
  b <- run_model(bayesian(s, chains = 2, iter = 500, warmup = 300, seed = 1))
  bf <- bayes_factors(b, r = 0.7)
  j <- bayes_factors_joint(b, sets = list(2, 3, c(2, 3)), r = 0.7)
  expect_equal(j$log_bf10[1:2], bf$log_bf10[2:3], tolerance = 1e-10)
  expect_equal(j$log_bf10_rb[1:2], bf$log_bf10_rb[2:3], tolerance = 1e-10)
  expect_equal(j$k, c(1L, 1L, 2L))
  # sets by name or label, and the default sets
  expect_equal(bayes_factors_joint(b, sets = list(b$fixed$parameter[2:3]), r = 0.7)$log_bf10_rb, j$log_bf10_rb[3])
  expect_equal(bayes_factors_joint(b, sets = list(bf$parameter[2:3]), r = 0.7)$log_bf10_rb, j$log_bf10_rb[3])
  dj <- bayes_factors_joint(b)
  expect_equal(dj$set, "All effects but the intercept"); expect_equal(attr(dj, "sets")[[1]], 2:3)
  expect_error(bayes_factors_joint(b, sets = list(c(2, 2))), "distinct")
  # with the fit's own prior the weights are all 1: the average joint conditional density at 0
  g <- b$priors$gamma_sd; R <- do.call(rbind, b$rb)
  jg <- bayes_factors_joint(b, sets = list(2:3), prior_sd = g)
  dens <- apply(R, 1, function(z) { V <- matrix(c(z[5], z[9], z[9], z[6]), 2); mvn0 <- -log(2 * pi) - 0.5 * log(det(V)) - 0.5 * sum(z[2:3] * solve(V, z[2:3])); exp(mvn0) })
  expect_equal(jg$log_bf10_rb, -log(2 * pi * g^2) - log(mean(dens)))
})

test_that("joint and single Bayes factors agree with the exact ones", {
  skip_if_not(.use_rust()); skip_on_cran()
  for (cfg in list(list(J = 40, g01 = 0.2, g10 = 0.06, seed = 2), list(J = 25, g01 = 0, g10 = 0.1, seed = 5))) {
    s <- .sim_ri(cfg$J, 10, cfg$g01, cfg$g10, cfg$seed)
    b <- run_model(bayesian(s, chains = 2, iter = 3000, warmup = 500, seed = 3))
    bf <- bayes_factors(b); j <- bayes_factors_joint(b, sets = list(2:3))
    X <- b$design$X; grp <- as.integer(factor(b$design$g2))
    for (k in 2:3) {
      ex <- .bf_exact_ri(b$design$y, X, grp, k, bf$prior_sd[k])
      expect_lt(abs(bf$log_bf10_rb[k] - ex), 0.03)
    }
    ex <- .bf_exact_ri(b$design$y, X, grp, 2:3, bf$prior_sd[2:3])
    expect_lt(abs(j$log_bf10_rb - ex), 0.03)
    expect_lt(abs(j$log_bf10 - ex), 0.3)
  }
})
