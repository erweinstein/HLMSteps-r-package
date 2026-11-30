# Residual files of two-level Bernoulli and Poisson models (PQL), checked Nov 28
# against the Stata files HLM2 8.2 wrote for the same data (outcomes simulated on
# HSB's schools, students and SES; random intercept and SES slope, SECTOR at level 2).
# HLM2's values below are from those files (to HLM's convergence, about 1e-5).
test_that("PQL residual files are HLM2's", {
  h1 <- utils::read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  h2 <- utils::read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  set.seed(11); J <- nrow(h2); u0 <- stats::rnorm(J, 0, 0.8); u1 <- stats::rnorm(J, 0, 0.6)
  j <- match(h1$id, h2$id); sesc <- h1$ses - stats::ave(h1$ses, h1$id)
  h1$yb <- stats::rbinom(nrow(h1), 1, stats::plogis(-0.3 + 0.5 * h2$sector[j] + u0[j] + (0.8 + u1[j]) * sesc))
  h1$yc <- stats::rpois(nrow(h1), exp(0.2 + 0.3 * h2$sector[j] + 0.5 * u0[j] + (0.4 + 0.5 * u1[j]) * sesc))
  d <- hlm_data(h1[, c("id", "ses", "yb", "yc")], h2[, c("id", "sector")], id2 = "id")
  spec <- function(y, fam) level2(level2(level1(outcome_distribution(hlm_model(d, y), fam), "ses", "group"),
                                         "intercept", "sector", random = TRUE), "ses", "sector", random = TRUE)
  hlm <- list(
    yb = list(fam = "bernoulli",
              l2 = rbind(c(-0.5214188284, -0.2668914667, 0.08846469041, -0.0081764840812, 0.1344171387, 1.0697152347, 0.7665766170, 0.4996851504),
                         c(-0.1048488166, 0.1941116893, 0.06517839602, 0.0001606861119, 0.1243265350, 0.2972189911, 0.8040524201, 0.9981641094)),
              l1 = rbind(c(-1.238838523, -1.431967643, -1.2260114608), c(-2.333737919, 0.287985466, 0.3037271439))),
    yc = list(fam = "poisson",
              l2 = rbind(c(-0.26186754108, -0.05735286107, 0.01997036161, -0.002970553519, 0.02968765308, 0.6054218657, 0.3953263004, 0.3379734393),
                         c(-0.09823038755, 0.25285016849, 0.01017583096, -0.004043164477, 0.02233401784, 1.8279522692, 0.3819156367, 0.6347658052)),
              l1 = rbind(c(0.5876034354, -0.4622256056, -0.4661132966), c(-0.4280618806, 0.5587244764, 0.5453807341))))
  for (y in names(hlm)) {
    f <- run_model(spec(y, hlm[[y]]$fam))
    r2 <- residuals(f)
    expect_equal(names(r2), c("L2ID", "NJ", "CHIPCT", "MDIST", "EBINTRCPT1", "EBSES", "OLINTRCPT1", "OLSES", "FVINTRCPT1", "FVSES",
                              "ECINTRCPT1", "ECSES", "PV00", "PV10", "PV11", "SECTOR"))
    got <- as.matrix(r2[c(1, 160), c("EBINTRCPT1", "EBSES", "PV00", "PV10", "PV11", "MDIST", "FVSES", "ECSES")])
    expect_equal(unname(got), hlm[[y]]$l2, tolerance = 5e-5)
    r1 <- residuals_level1(f)
    expect_equal(names(r1), c("L2ID", "L1RESID", "FITVAL", "OLS_FITVAL", "SIGMA", "SES", toupper(y), "SECTOR"))
    expect_equal(unname(as.matrix(r1[c(1, 7185), c("L1RESID", "FITVAL", "OLS_FITVAL")])), hlm[[y]]$l1, tolerance = 5e-5)
    expect_equal(unique(r1$SIGMA), 1)
  }
  # not the PQL working model: a clear message
  f <- run_model(estimation(level2(level1(outcome_distribution(hlm_model(d, "yb"), "bernoulli"), "ses", "group"), "intercept", random = TRUE), "Laplace6"))
  expect_error(residuals(f), "PQL")
})

test_that("FV and EC columns cover non-random coefficients too (HLM2's layout)", {
  d <- hlm_data(utils::read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                utils::read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(level2(level2(level1(hlm_model(d, "mathach"), "ses", "group"), "intercept", "sector", random = TRUE), "ses", "sector", random = FALSE))
  r <- residuals(f, compat = TRUE)
  expect_true(all(c("FVINTRCPT1", "FVSES", "ECINTRCPT1", "ECSES") %in% names(r)))
  expect_equal(r$ECSES, r$FVSES)
  expect_equal(r$FVSES, unname(f$gamma["10"] + f$gamma["11"] * d$l2$sector[match(r$L2ID, d$l2$id)]))
})
