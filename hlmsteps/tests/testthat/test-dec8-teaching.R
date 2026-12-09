# Dec 8, 2026 (evening): teaching views. The shrinkage picture's pieces reproduce the
# residual file's EB coefficients; complete and no pooling are its limits.

x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("shrinkage() reproduces the residual file's EB coefficients and its limits are complete and no pooling", {
  d <- hsb()
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
                   level2("intercept", "sector", random = TRUE) |> level2("ses", "sector", random = TRUE))
  s <- shrinkage(f); r <- residuals(f)
  expect_equal(s$units$eb_INTRCPT, r$ECINTRCPT1, tolerance = 1e-10)
  expect_equal(s$units$eb_SES, r$ECSES, tolerance = 1e-10)
  # with every level-1 coefficient random, the unit's OLS estimate is HLM's
  expect_equal(s$units$ols_SES, r$FVSES + r$OLSES, tolerance = 1e-10)
  expect_equal(shrinkage(f, 0)$units$eb_SES, r$FVSES)
  si <- shrinkage(f, Inf)$units
  expect_equal(si$eb_INTRCPT, si$ols_INTRCPT, tolerance = 1e-10)
  # the EB estimates move monotonically toward the OLS ones as tau grows (random intercept)
  f1 <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE))
  a <- shrinkage(f1, 0.5)$units; b <- shrinkage(f1, 2)$units
  expect_true(all(abs(b$eb_INTRCPT - b$ols_INTRCPT) <= abs(a$eb_INTRCPT - a$ols_INTRCPT) + 1e-12))
  # one random effect: EB = FV + reliability x (OLS - FV)
  s1 <- shrinkage(f1)$units
  expect_equal(s1$eb_INTRCPT - s1$fv_INTRCPT, s1$rel_INTRCPT * (s1$ols_INTRCPT - s1$fv_INTRCPT), tolerance = 1e-10)
  expect_output(print(shrinkage(f1)), "SD of OLS")
  expect_error(shrinkage(run_model(hlm_model(d, "mathach") |> level1("ses") |> level2("intercept", random = TRUE) |>
                                     estimation(bayes_modal = TRUE))), "two-level linear")
})

test_that("the cluster bootstrap and influence for a Bernoulli model refit what glmer() refits", {
  skip_on_cran()
  h1 <- read.csv(x("hsb1.csv")); h1$high <- as.numeric(h1$mathach > 15); l2 <- read.csv(x("hsb2.csv"))
  keep <- l2$id[1:30]; h1 <- h1[h1$id %in% keep, ]; l2 <- l2[l2$id %in% keep, ]
  d <- hlm_data(h1, l2, id2 = "id")
  f <- run_model(hlm_model(d, "high") |> outcome_distribution("bernoulli") |> level1("ses", center = "group") |>
                   level2("intercept", "sector", random = TRUE) |> estimation(method = "Laplace"))
  # lme4 1.1-35, glmer(high ~ sector + cses + (1 | id), family = binomial) with tight
  # tolerances (tolPwrss = 1e-12, bobyqa rhoend = 1e-10), cses centred within each unit
  bt <- cluster_bootstrap(f, B = 2, seed = 4, keep = 2)
  set.seed(4); expect_identical(bt$draws[[1]], sample.int(30, 30, replace = TRUE))
  # the first data set, each drawn school a new unit
  expect_equal(unname(bt$replicates[1, ]), c(-0.902022888643, 0.525881030150, 0.580674924645, 0.476207124161), tolerance = 2e-6)
  expect_output(print(bt), "refitted by Laplace")
  expect_error(cluster_bootstrap(f, B = 2, type = "parametric"), "resamples units")
  inf <- unit_influence(f)
  u <- which.max(inf$units$cooksd)
  expect_identical(inf$units$id[u], "2277")
  # Cook's distance from glmer's fit without school 2277, with hlmsteps' full-data covariance
  expect_equal(inf$units$cooksd[u], 0.203067848595, tolerance = 1e-5)
  expect_true(all(is.na(inf$units$leverage)))
  expect_output(print(inf), "Leverage isn't given")
})

test_that("centering_slopes(): the group-mean-centered and grand-mean-centered (with mean) models agree with the OLS slopes", {
  d <- hsb()
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", random = TRUE))
  cs <- centering_slopes(f, "ses"); v <- stats::setNames(cs$slopes$value, cs$slopes$slope)
  h1 <- read.csv(x("hsb1.csv"))
  expect_equal(v[["total"]], unname(coef(lm(mathach ~ ses, h1))[2]), tolerance = 1e-12)
  wx <- h1$ses - ave(h1$ses, h1$id); wy <- h1$mathach - ave(h1$mathach, h1$id)
  expect_equal(v[["within"]], sum(wx * wy) / sum(wx^2), tolerance = 1e-12)
  # with x group-mean centered, its coefficient is exactly the within-unit OLS slope
  expect_equal(v[["group_within"]], v[["within"]], tolerance = 1e-8)
  expect_equal(v[["grand_within"]], v[["within"]], tolerance = 1e-6)
  # the two parameterizations with the unit mean are the same model
  expect_equal(v[["grand_contextual"]], v[["group_between"]] - v[["group_within"]], tolerance = 1e-6)
  expect_true(v[["grand_blend"]] > v[["within"]] && v[["grand_blend"]] < v[["between"]])
  expect_equal(nrow(cs$units), 160)
  expect_output(print(cs), "contextual")
})

test_that("pa_curves(): the average over units is the integral of the units' curves", {
  h1 <- read.csv(x("hsb1.csv")); h1$high <- as.numeric(h1$mathach > 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(d, "high") |> outcome_distribution("bernoulli") |> level1("ses", center = "group") |>
                   level2("intercept", "sector", random = TRUE))
  p <- pa_curves(f, "ses")
  # one random effect: the average is a one-dimensional integral
  k <- 10; tau <- f$tau2[1, 1]
  ref <- integrate(function(u) plogis(p$gamma_0 + p$gamma_x * p$x[k] + u) * dnorm(u, 0, sqrt(tau)), -Inf, Inf, rel.tol = 1e-12)$value
  expect_equal(p$average[k], ref, tolerance = 1e-9)
  expect_true(abs(p$pa_slope) < abs(p$gamma_x))
  expect_equal(dim(p$units), c(25L, 41L))
  set.seed(1); u <- rnorm(25) * sqrt(tau)
  expect_equal(p$units[, k], plogis(p$gamma_0 + p$gamma_x * p$x[k] + u), tolerance = 1e-12)
  # a count with no random slope: the same slope on the log scale, the rates raised by exp(tau / 2)
  fp <- run_model(hlm_model(d, "high") |> outcome_distribution("poisson") |> level1("ses", center = "group") |>
                    level2("intercept", random = TRUE))
  pp <- pa_curves(fp, "ses")
  expect_equal(pp$pa_slope, pp$gamma_x, tolerance = 1e-8)
  expect_equal(pp$average / pp$typical, rep(exp(fp$tau2[1, 1] / 2), 41), tolerance = 1e-8)
  expect_error(pa_curves(fp, "female"), "not a predictor")
  expect_output(print(p), "Population-average slope")
})
