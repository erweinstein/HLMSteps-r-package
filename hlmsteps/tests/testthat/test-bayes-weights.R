test_that("Bayesian fits with sampling weights: HLM's weighted model (Nov 22)", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  h <- read.csv(x("hsb1.csv")); h$w1 <- read.csv(x("hsb_w1.csv"))$w1
  s2 <- read.csv(x("hsb2.csv")); w2 <- read.csv(x("hsb_w2.csv")); s2$w2 <- w2$w2[match(s2$id, w2$id)]
  d <- hlm_data(h, s2, id2 = "id")
  base <- hlm_model(d, "mathach") |> level1("ses") |> level2("intercept", "sector", random = TRUE) |> estimation("ML")
  ws <- sampling_weights(base, "w1", "w2")
  m <- run_model(ws); b <- run_model(bayesian(ws, chains = 2, iter = 800, warmup = 300, seed = 2))
  expect_true(all(abs(coef(b) - coef(m)) < 0.5 * b$fixed$sd))
  expect_lt(abs(b$sigma2 - m$sigma2), 4 * b$summary$sd[b$summary$parameter == "sigma2"])
  expect_output(print(b), "Sampling weights")
  # residuals on the data's scale: u = u* / sqrt(w2), close to the ML EB residuals
  r <- residuals(b); e <- residuals(m)
  expect_gt(stats::cor(r$EBINTRCPT, e$EBINTRCPT / sqrt(m$build$weights$w2)), 0.99)   # HLM writes sqrt(w2) u
  expect_equal(dim(posterior_predict(b, 5)), c(5L, nrow(h)))
  wb <- ws; wb$settings$family <- "bernoulli"; expect_error(bayesian(wb, engine = "gibbs"), "engine = \"rust\"")
})

test_that("non-normal outcomes with sampling weights: integer weights equal duplicated cases (Dec 2)", {
  skip_if_not(hlmsteps:::.rust_available())
  set.seed(11)
  J <- 30; nj <- 8; n <- J * nj
  g <- rep(1:J, each = nj); x <- rnorm(n); u <- rnorm(J, 0, 0.7)[g]; w <- sample(1:2, n, TRUE)
  l1 <- data.frame(id = g, x = x, y = rbinom(n, 1, plogis(-0.2 + 0.7 * x + u)), cnt = rpois(n, exp(0.3 + 0.4 * x + u)), w1 = w)
  l2 <- data.frame(id = 1:J, w2 = runif(J, 0.5, 2))
  dup <- l1[rep(seq_len(n), w), ]
  for (fam in c("poisson", "bernoulli")) {
    out <- if (fam == "bernoulli") "y" else "cnt"
    mk <- function(dd) hlm_model(hlm_data(dd, l2, id2 = "id"), out) |> outcome_distribution(fam) |> level1("x") |> level2("intercept", random = TRUE)
    sw <- sampling_weights(mk(l1), "w1", normalize = FALSE)
    a <- run_model(bayesian(sw, chains = 2, iter = 2000, warmup = 500, seed = 5, engine = "rust"))
    b <- run_model(bayesian(mk(dup), chains = 2, iter = 2000, warmup = 500, seed = 6, engine = "rust"))
    mcse <- sqrt(a$summary$sd^2 / a$summary$ess + b$summary$sd^2 / b$summary$ess)
    expect_true(all(abs(a$summary$mean - b$summary$mean) < 4.5 * mcse), info = fam)
    expect_true(all(abs(a$summary$sd / b$summary$sd - 1) < 0.15), info = fam)
    expect_output(print(a), "pseudo-posterior")
    # level-2 weights too: runs, and the weighted units' prior precision is w2 / tau
    f2 <- run_model(bayesian(sampling_weights(mk(l1), "w1", "w2"), chains = 1, iter = 300, warmup = 200, seed = 1, engine = "rust"))
    expect_true(all(is.finite(f2$summary$mean)))
  }
})
