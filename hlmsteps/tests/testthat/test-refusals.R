x <- function(f) system.file("extdata", f, package = "hlmsteps")

# Combinations hlmsteps used to fit with a setting silently left out (until Dec 3, 2026);
# they now stop with a message, as HLMSteps' built-in engine does.
hsb <- function() {
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15); h1$cnt <- pmax(floor(h1$mathach / 5), 0)
  h1$mcat <- cut(h1$mathach, c(-Inf, 10, 17, Inf), labels = FALSE) - 1
  h1$w1 <- 1 + (seq_len(nrow(h1)) %% 3) / 2; h1$vk <- 1 + (seq_len(nrow(h1)) %% 4)
  h2 <- read.csv(x("hsb2.csv")); h2$w2 <- 1 + (seq_len(nrow(h2)) %% 2)
  hlm_data(h1, h2, id2 = "id")
}

test_that("over-dispersion and FIRC with a full-ML method stop", {
  d <- hsb()
  s <- hlm_model(d, "cnt") |> outcome_distribution("poisson", overdispersion = TRUE) |> level1("ses", "group") |>
    level2("intercept", random = TRUE)
  expect_error(run_model(estimation(s, "AGQ")), "over-dispersion is estimated by PQL only")
  expect_error(run_model(estimation(s, "Laplace")), "over-dispersion is estimated by PQL only")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", random = TRUE) |> firc()
  expect_error(run_model(estimation(s, "AGQ")), "FIRC with a non-normal outcome is fitted by PQL only")
  expect_error(run_model(estimation(s, "EMLaplace2")), "FIRC with a non-normal outcome is fitted by PQL only")
  expect_s3_class(run_model(estimation(s, "PQL")), "hlm_fit")
})

test_that("FIRC with a multinomial outcome stops", {
  s <- hlm_model(hsb(), "mcat") |> outcome_distribution("multinomial", categories = 3) |> level1("ses", "group") |>
    level2("intercept", random = TRUE) |> firc()
  expect_error(run_model(s), "FIRC with an ordinal or multinomial outcome isn't available")
})

test_that("known variances with weights, constraints or FIRC stop", {
  d <- hsb()
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", "sector")
  v <- known_variance(s, "vk")
  msg <- "known level-1 variances can't be combined with sampling weights, constraints or FIRC"
  expect_error(run_model(sampling_weights(v, "w1")), msg)
  expect_error(run_model(constrain_fixed(v, c("01", "11"))), msg)
  v2 <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", random = TRUE) |> firc() |> known_variance("vk")
  expect_error(run_model(v2), msg)
})

test_that("a level-1 variance model takes a diagonal tau", {
  s <- hlm_model(hsb(), "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |>
    level2("ses", "sector", random = TRUE) |> level1_variance("female") |> estimation(tau = "diagonal")
  f <- run_model(s)
  expect_equal(f$tau2[1, 2], 0)
  expect_equal(f$npar, 4 + 2 + 1 + 1)
})

test_that("FIRC with no random slope prints no empty heading for the SEs of tau", {
  f <- run_model(hlm_model(hsb(), "mathach") |> level1("ses", "group") |> level2("intercept", random = TRUE) |>
                   level2("ses", "sector") |> firc() |> estimation("ML"))
  out <- capture.output(print(f))
  expect_true(any(grepl("Standard error of", out)))
  expect_false(any(grepl("Standard errors of", out)))
})

test_that("HCM3 and HLMHCM models refuse REML, and HCM3 specifications start with full ML", {
  r <- function(k) utils::read.csv(system.file("extdata", k, package = "hlmsteps"))
  d3 <- hlm_data_crossed(r("sim_hcm3_l1.csv"), r("sim_hcm3_rows.csv"), r("sim_hcm3_cols.csv"), row_id = "studid", col_id = "tid", clusters = r("sim_hcm3_clusters.csv"), cluster_id = "schid")
  s3 <- hlm_model_crossed(d3, "y")
  expect_identical(s3$settings$method, "ML")
  expect_error(run_crossed(s3, "REML"), "full ML")
  dh <- hlm_data_crossed(r("sim_hlmhcm_l1.csv"), r("sim_hlmhcm_rows.csv"), r("sim_hlmhcm_cols.csv"), row_id = "schid", col_id = "nid", level2 = r("sim_hlmhcm_l2.csv"), id2 = "studid")
  expect_error(run_crossed(hlm_model_crossed(dh, "math"), "REML"), "HLMHCM models use full ML")
})

test_that("each kind of model refuses the estimation methods it can't use (as the app's engine does)", {
  r <- function(k) utils::read.csv(system.file("extdata", k, package = "hlmsteps"))
  h1 <- r("hsb1.csv"); h1$cat3 <- cut(h1$mathach, c(-Inf, 9, 16, Inf), labels = FALSE) - 1
  dh <- hlm_data(h1, r("hsb2.csv"), id2 = "id")
  m <- list(outcome = "cat3", distribution = list(family = "ordinal", categories = 3), level2 = list(list(coef = "intercept", random = TRUE)))
  for (meth in c("REML", "ML", "Laplace6", "EMLaplace2"))
    expect_error(hlm_spec_from_list(c(m, list(estimation = list(method = meth))), dh), "ordinal or multinomial model is PQL, AGQ or Laplace")
  expect_error(estimation(hlm_model(dh, "mathach"), points = 0), "whole number, at least 1")
  d2 <- hlm_data_crossed(r("sim_hcm2_l1.csv"), r("sim_hcm2_rows.csv"), r("sim_hcm2_cols.csv"), row_id = "nb", col_id = "sch")
  expect_error(run_crossed(hlm_model_crossed(d2, "y"), "Laplace"), "linear model is REML or ML")
  expect_error(run_crossed(outcome_distribution(hlm_model_crossed(d2, "yb"), "bernoulli"), "AGQ"), "cross-classified model with this outcome is PQL, Laplace or SNUTS")
  expect_error(run_crossed(outcome_distribution(hlm_model_crossed(d2, "yb"), "bernoulli"), "ML"), "PQL, Laplace or SNUTS")
  dm <- hlm_data_mm(r("mm_patients.csv"), paste0("nurse", 1:4), paste0("w", 1:4), member_data = r("mm_nurses.csv"), member_id = "nurse",
                    level2 = r("mm_clinics.csv"), id2 = "clinic")
  sm <- hlm_model_mm(dm, "readmit", family = "bernoulli")
  # (PQL, the default, can be asked for by name: until Dec 23, 2026 only "ML" got it)
  expect_equal(run_mm(sm, "PQL")$gamma, run_mm(sm)$gamma)
  expect_error(run_mm(sm, "ML"), "multiple-membership model with this outcome is PQL, Laplace or SNUTS")
  expect_error(run_mm(hlm_model_mm(dm, "satisfy"), "REML"), "normal outcome use full ML")
})

test_that("too many quadrature points are refused, and the rule's weights stay accurate with many points", {
  expect_error(.agq_nodes_check(list(settings = list(agq_points = 99L)), 4), "too many for 4 random effects")
  expect_null(.agq_nodes_check(list(settings = list(agq_points = 99L)), 2))
  for (n in c(5, 20, 99)) {
    g <- .gh(n)
    expect_equal(sum(g$w), sqrt(pi), tolerance = 1e-13); expect_equal(sum(g$w * g$x^2), sqrt(pi) / 2, tolerance = 1e-13)
    expect_true(all(g$w > 0))
  }
  # (the outer weights against their closed form, w = 2^(n-1) n! sqrt(pi) / (n^2 H_(n-1)(x)^2))
  g <- .gh(20); x <- max(g$x)
  H <- c(1, 2 * x); for (k in 2:19) H[k + 1] <- 2 * x * H[k] - 2 * (k - 1) * H[k - 1]
  expect_equal(g$w[which.max(g$x)], 2^19 * factorial(20) * sqrt(pi) / (400 * H[20]^2), tolerance = 1e-10)
})

test_that("boundary_check() flags variances at zero and redundant random effects", {
  T <- matrix(c(28.54, 14.774, 14.774, 7.66), 2, dimnames = list(c("INTRCPT1", "INTRCPT1 (2)"), c("INTRCPT1", "INTRCPT1 (2)")))
  expect_identical(boundary_check(list(tau2 = T, family = "multinomial")),
                   "the level-2 random effects of INTRCPT1 and INTRCPT1 (2) are almost perfectly correlated (r = 0.9992)")
  T <- matrix(c(1, 0, .6, 0, 1, .8, .6, .8, 1 + 1e-6), 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
  expect_identical(boundary_check(list(tau3 = T, family = "bernoulli")),
                   "the level-3 random effect of C is almost a linear combination of those of A, B (multiple correlation 1.0000)")
  T <- diag(c(1, 1, 1e-12)); dimnames(T) <- list(c("INTRCPT1", "SES", "FEMALE"), c("INTRCPT1", "SES", "FEMALE"))
  expect_identical(boundary_check(list(tau2 = T, sigma2 = 36, family = "normal")), "the level-2 variance of FEMALE is at or near zero")
  expect_length(boundary_check(list(tau2 = diag(c(4, 9)), sigma2 = 36, family = "normal")), 0)
  expect_match(.boundary_text("x"), "^Note: on the boundary of the parameter space: x\\. The likelihood is nearly flat")
})
