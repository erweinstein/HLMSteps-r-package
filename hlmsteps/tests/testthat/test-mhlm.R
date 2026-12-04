# HLM2's multivariate model (mhlm:y), against HLM 8.2 runs on simulated data (inst/extdata/sim_mhlm_*:
# 150 units, two outcomes with 15% missing each, W missing for 15 units; MDM file made by HLM2 with
# deletion at analysis time; numit:20000, stopval:1e-10).
x <- function(f) read.csv(system.file("extdata", f, package = "hlmsteps"))
near <- function(a, b, tol) expect_lt(max(abs(unname(a) - unname(b))), tol)
mh_data <- function() hlm_data(x("sim_mhlm_l1.csv"), x("sim_mhlm_l2.csv"), id2 = "ID", missing = "keep")
blocks <- function(c1 = "", c2 = "", rnd = "") c(
  "nonlin:n", "mhlm:y",
  paste0("level1:Y1=INTRCPT1+X", c1, "+RANDOM"), paste0("level2:INTRCPT1=INTRCPT2+", c2, "+random/"), paste0("level2:X=INTRCPT2", rnd, "/"),
  paste0("level1:Y2=INTRCPT1+X", c1, "+RANDOM"), paste0("level2:INTRCPT1=INTRCPT2+", c2, "+random/"), "level2:X=INTRCPT2/",
  "fixtau:3", "accel:5", "hypoth:n", "resfil1:n", "resfil2:n", "title:t", "mlf:n")

test_that("the multivariate model matches HLM2 (random intercepts)", {
  d <- mh_data(); r <- read_hlm_command(blocks(c2 = "A"), d)
  expect_identical(unlist(r$model$multivariate$outcomes), c("Y1", "Y2"))
  f <- run_model(hlm_spec_from_list(r$model, d))
  expect_s3_class(f, "mhlm_fit")
  expect_equal(f$n, 489L)   # records with both outcomes, as HLM's run-time deletion
  near(coef(f), c(10.031846, 0.874690, 2.149009, 4.880941, -0.533538, 1.327789), 2e-6)
  near(f$se, c(0.328218, 0.490370, 0.080031, 0.279586, 0.410021, 0.073237), 2e-6)
  expect_equal(unname(f$df), c(148, 148, 149, 148, 148, 149))
  near(f$Sigma[lower.tri(f$Sigma, TRUE)], c(5.88366, 2.76199, 5.01418), 2e-5)
  near(f$se_Sigma[lower.tri(f$Sigma, TRUE)], c(0.45082, 0.33008, 0.38375), 2e-5)
  near(f$Tau[lower.tri(f$Tau, TRUE)], c(6.34631, 3.71420, 4.14851), 2e-5)
  near(f$se_Tau[lower.tri(f$Tau, TRUE)], c(0.97230, 0.69167, 0.68188), 2e-5)
  expect_lt(abs(f$loglik - -2325.895), 6e-4)   # HLM prints -2.325895E+03
  # the file written runs in HLM2 and reads back the same
  w <- write_hlm_command(hlm_spec_from_list(r$model, d), title = "t")
  expect_true(all(c("mhlm:y", "level1:Y1=INTRCPT1+X+RANDOM", "level1:Y2=INTRCPT1+X+RANDOM") %in% w))
  expect_identical(write_hlm_command(hlm_spec_from_list(read_hlm_command(w, d)$model, d), title = "t"), w)
  expect_true(is.list(hlm_spec_to_list(hlm_spec_from_list(r$model, d))$multivariate))
})

test_that("a random slope for one outcome only", {
  d <- mh_data(); r <- read_hlm_command(blocks(c2 = "A", rnd = "+random"), d)
  expect_identical(unlist(r$model$multivariate$random$Y1), c("intercept", "X"))
  f <- run_model(hlm_spec_from_list(r$model, d))
  expect_equal(dim(f$Tau), c(3L, 3L))
  # HLM2 stopped where the likelihood is flat (5,041 iterations): estimates to 1e-4, likelihood to 1e-3
  near(coef(f), c(10.029486, 0.875507, 2.149042, 4.883017, -0.537415, 1.327415), 1e-4)
  expect_lt(abs(f$loglik - -2325.822), 1e-3)
  near(f$Tau[c(1, 3, 9)], c(6.25973, 3.62020, 4.14871), 2e-3)
})

test_that("centering: HLM2 doesn't center level-2 predictors, uses stored grand means at level 1, and its d.f. count every unit", {
  d <- mh_data()
  s <- hlm_model(d, "Y1") |> level1("X") |> level2("intercept", "W", center = "grand", random = TRUE)
  fh <- run_model(multivariate(s, c("Y1", "Y2"), compat = TRUE))
  near(coef(fh), c(10.549463, 1.611994, 2.112892, 4.759047, 1.003464, 1.307525), 2e-6)
  near(fh$se, c(0.260824, 0.209103, 0.082661, 0.241305, 0.194915, 0.075397), 2e-6)
  expect_equal(unname(fh$df), c(148, 148, 149, 148, 148, 149))
  expect_equal(c(fh$n, fh$J), c(445L, 135L))
  f <- run_model(multivariate(s, c("Y1", "Y2")))   # W centered; d.f. from the 135 units analysed
  expect_equal(unname(f$df), c(133, 133, 134, 133, 133, 134))
  expect_equal(f$loglik, fh$loglik, tolerance = 1e-10)
  expect_gt(abs(coef(f)[1] - coef(fh)[1]), 0.1)
  # X grand-mean centered: HLM uses the mean of all 681 records, missing outcomes included
  r <- read_hlm_command(blocks(c1 = ",2", c2 = "A"), d)
  fc <- run_model(hlm_spec_from_list(r$model, d))
  near(coef(fc)[c(1, 4)], c(14.140966, 7.419805), 2e-6)
})

test_that("automatic imputation with the multivariate model", {
  d <- mh_data()
  s <- hlm_model(d, "Y1") |> level1("X") |> level2("intercept", "W", random = TRUE) |> multivariate(c("Y1", "Y2"))
  s$settings$autoimpute <- list(m = 2, aux = "A", seed = 3)
  lst <- hlm_spec_to_list(s); expect_equal(lst$imputation$m, 2)
  w <- write_hlm_command(s, title = "t"); expect_true(all(c("autoimpute:2", "level2-augvars:A") %in% w))
  r <- read_hlm_command(w, d); expect_equal(unlist(r$model$imputation$aux), "A")
  skip_on_cran()
  f <- run_model(hlm_spec_from_list(r$model, d))
  expect_equal(f$imputations, 2)
  expect_length(f$fmi, 6)
  expect_true(all(abs(coef(f) - c(10.4, 1.6, 2.1, 4.7, 1.0, 1.3)) < 0.6))
})

test_that("hlm_results() gives the app each outcome's fixed effects with HLM's headings", {
  d <- mh_data()
  f <- run_model(hlm_model(d, "Y1") |> level1("X") |> level2("intercept", "W", random = TRUE) |> multivariate(c("Y1", "Y2")))
  r <- hlm_results(f)
  expect_identical(vapply(r$fixed, `[[`, "", "outcome"), rep(c("Y1", "Y2"), each = 3))
  expect_identical(r$fixed[[2]]$heading, "For INTRCPT1, β0")
  expect_identical(r$fixed[[2]]$label, "W, γ01")
  expect_identical(r$fixed[[3]]$heading, "For X slope, β1")
  expect_equal(r$deviance, f$deviance)
  expect_length(r$variance, 4)
  expect_identical(unlist(r$model$multivariate$outcomes), c("Y1", "Y2"))
  expect_silent(jsonlite::toJSON(r, auto_unbox = TRUE, null = "null", na = "null"))
})

test_that("settings the multivariate fit doesn't take are refused, not left out", {
  d <- mh_data(); r <- read_hlm_command(blocks(c2 = "A"), d)
  s <- hlm_spec_from_list(r$model, d)
  expect_error(run_model(sampling_weights(s, "X")), "fitted without sampling weights")
  expect_error(run_model(level1_variance(s, "X")), "a model for the level-1 variance")
})

test_that("plausible values take the place of the first outcome (HLM 8.2 runs only the first)", {
  l1 <- x("sim_mhlm_l1.csv"); l1$Y1B <- l1$Y1 + 0.5 * sin(seq_len(nrow(l1)))
  d <- hlm_data(l1, x("sim_mhlm_l2.csv"), id2 = "ID", missing = "keep")
  s <- hlm_model(d, "Y1") |> level1("X") |> level2("intercept", "A", random = TRUE) |> multivariate(c("Y1", "Y2"))
  f <- hlm_combine(s, outcomes = c("Y1", "Y1B"))
  f1 <- run_model(s); s2 <- s; s2$outcome <- "Y1B"; s2$settings$mhlm$outcomes[1] <- "Y1B"; names(s2$settings$mhlm$random)[1] <- "Y1B"
  f2 <- run_model(s2)
  expect_equal(unname(coef(f)), unname((coef(f1) + coef(f2)) / 2), tolerance = 1e-10)
  expect_gt(max(abs(coef(f1) - coef(f2))), 1e-3)          # (until Dec 4 both fits used Y1)
  expect_equal(f$imputations, 2)
  expect_error(hlm_combine(s, outcomes = c("Y1", "Y2")), "take the place of the first outcome")
  s$settings$autoimpute <- list(m = 2)
  expect_error(hlm_combine(s, outcomes = c("Y1", "Y1B")), "can't be combined")
})
