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

test_that("a level-1 variance model with weights, and known variances with weights, constraints or FIRC, stop", {
  d <- hsb()
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", "sector")
  expect_error(run_model(level1_variance(s, "female") |> sampling_weights("w1", "w2")),
               "a model for the level-1 variance with sampling weights isn't available as yet")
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
