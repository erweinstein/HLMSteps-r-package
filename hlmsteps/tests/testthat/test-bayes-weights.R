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
  wb <- ws; wb$settings$family <- "bernoulli"; expect_error(bayesian(wb), "normal outcomes")
})
