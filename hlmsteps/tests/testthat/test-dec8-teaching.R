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
