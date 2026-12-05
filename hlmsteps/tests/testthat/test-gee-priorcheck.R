x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("gee() with an independence working correlation is the GLM with sandwich SEs", {
  d <- hsb()
  s <- hlm_model(d, "mathach") |> level1("ses") |> level2("intercept", "sector", random = TRUE)
  g <- gee(s, "independence")
  dd <- merge(d$l1, d$l2, by = "id")
  m <- lm(mathach ~ ses + sector, dd)
  expect_equal(g$fixed$estimate, unname(coef(m))[c(1, 3, 2)], tolerance = 1e-8)
  expect_equal(g$alpha, 0)
  ge <- gee(s)
  expect_gt(ge$alpha, 0.05)
  expect_true(all(ge$fixed$se_robust > 0))
  sb <- hlm_model(d, "minority") |> level1("ses") |> level2("intercept", "sector", random = TRUE) |> outcome_distribution("bernoulli")
  gb <- gee(sb)
  expect_equal(gb$fixed$estimate, c(-1.01058, -0.12636, -0.43321), tolerance = 1e-4)   # geepack: -1.01049, -0.12669, -0.43320
  expect_error(gee(s |> sampling_weights(level2 = "size")), "GEE is for")
})

test_that("prior_check() simulates from proper priors only", {
  s <- hlm_model(hsb(), "mathach") |> level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE)
  p <- prior_check(s, ndraws = 30)
  expect_equal(nrow(p$replicated), 30)
  expect_equal(p$table$observed[1], mean(hsb()$l1$mathach))
  # the default N(0, 1000^2) fixed effects make data far wider than math scores
  expect_gt(p$table$median[p$table$statistic == "sd"], 100)
  expect_equal(prior_check(s, ndraws = 5)$replicated, prior_check(s, ndraws = 5)$replicated)
  expect_error(prior_check(s, bayes_priors()), "improper")
  expect_error(prior_check(s, bayes_priors(sigma = c(1, 1), tau = "auto")), "improper")
})
