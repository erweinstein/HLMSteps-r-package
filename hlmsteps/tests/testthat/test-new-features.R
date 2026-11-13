near <- function(a, b, tol) expect_lt(max(abs(unname(unlist(a)) - unname(unlist(b)))), tol)
x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("confidence intervals of tau match HLM2 (and its quirks with compat = TRUE)", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id"); b <- hlm_model(d, "mathach")
  f1 <- run_model(b |> level2("intercept", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  near(tau_confint(f1)$variance[, c("lower", "upper")], c(6.695, 10.676), 6e-4)
  f2 <- run_model(b |> level1("ses", center = "group") |> level2("intercept", "meanses", center = "grand", random = TRUE) |>
                    level2("ses", "meanses", center = "grand", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  ci <- tau_confint(f2); near(ci$variance[, c("lower", "upper")], c(1.975, 0.277, 3.432, 1.526), 6e-4)
  near(c(ci$cor_lower[1, 2], ci$cor_upper[1, 2]), c(-0.236, -0.161), 6e-4)
  f3 <- run_model(b |> level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", "sector", random = TRUE) |>
                    estimation(method = "ML", compat = TRUE))
  ci3 <- tau_confint(f3); near(ci3$variance[1, c("lower", "upper")], c(5.171, 8.321), 6e-4); expect_true(ci3$variance$ns[2])
  near(c(ci3$cor_lower[1, 2], ci3$cor_upper[1, 2]), c(-1, 1), 1e-3)
  ce <- tau_confint(f2, compat = FALSE)    # exact: log-scale interval, delta-method Fisher z
  T <- f2$tau2; se <- f2$se_tau$tau2; tq <- qt(.975, 158)
  near(ce$variance$upper, diag(T) * exp(tq * diag(se) / diag(T)), 1e-10)
  expect_lt(ce$cor_lower[1, 2], -0.5); expect_output(print(f2), "Approximate confidence intervals of tau variances")
})

hcm2 <- function(y) {
  r <- function(k) read.csv(x(paste0("sim_hcm2_", k, ".csv")))
  hlm_model_crossed(hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "nb", col_id = "sch"), y) |> level1_crossed("x")
}

test_that("HCM2's d.f. (batch and Windows mode) and chi-square d.f.", {
  b <- hcm2("y"); L <- level2_crossed
  f <- run_crossed(b |> L("intercept", "deprive", "quality") |> L("x", "deprive", row_random = FALSE, col_random = TRUE))
  near(f$deviance, 5964.731655, 1e-4); expect_equal(unname(f$df), c(1910, 58, 12, 1910, 58))
  near(c(f$chisq$row, f$chisq$col), c(828.48518, 681.86102, 59.12300), 2e-4); expect_equal(unname(c(f$chisq$row_dfs, f$chisq$col_dfs)), c(57, 12, 13))
  expect_equal(unname(run_crossed(b |> L("intercept", "deprive", "quality", row_random = TRUE, col_random = FALSE) |> L("x", row_random = FALSE, col_random = TRUE))$df), c(1924, 1924, 13, 1924))
  expect_equal(unname(run_crossed(b |> L("intercept", "deprive", row_predictors_random = "deprive") |> L("x", col_predictors = "quality"))$df), c(1909, 58, 1909, 1909))
  expect_equal(unname(run_crossed(b |> L("intercept", "deprive", "quality", row_predictors_random = "deprive", col_predictors_random = "quality"))$df), c(1850, 57, 12, 1850))
  # residual files (HCM2's rows, columns and level-1 files)
  ro <- residuals(f, "row"); co <- residuals(f, "col"); l1 <- residuals(f, "level1")
  near(ro[c(1, 60), c("EB0", "PV00")], c(-0.5503171, -0.07042664, 0.0327723, 0.03439026), 1e-6)
  near(co[c(1, 15), c("EB0", "EB1", "PV00", "PV10", "PV11")], c(1.115994, -0.4589291, -0.1774566, 0.1986452, 0.0126628, 0.01171778, 0.0002459555, 0.0004785803, 0.005599481, 0.005749835), 1e-6)
  near(l1[c(1, 2000), c("L1RESID", "FITVAL", "SIGMA")], c(0.2076341, -0.573322, 1.565623, 1.604459, 1.015105, 1.015105), 1e-6)
  expect_equal(names(co), c("COLID", "NQ", "EB0", "EB1", "PV00", "PV10", "PV11", "QUALITY"))
})

test_that("non-normal outcomes in HCM2 (PQL) match HLM's HCM2", {
  L <- level2_crossed
  b1 <- run_crossed(hcm2("yb") |> outcome_distribution("bernoulli"))
  near(b1$gamma, c(-0.064784, 0.224571), 2e-6); near(sqrt(diag(b1$vcov)), c(0.127185, 0.049172), 2e-6)
  near(c(b1$tau_row, b1$tau_col), c(0.37742, 0.11434), 1e-5); near(c(b1$chisq$row, b1$chisq$col), c(221.23755, 65.95932), 1e-3)
  expect_equal(unname(b1$df), c(1925, 1925))
  b2 <- run_crossed(hcm2("yb") |> outcome_distribution("bernoulli") |> L("intercept", "deprive", "quality") |> L("x", row_random = TRUE, col_random = FALSE))
  near(b2$gamma, c(-0.056047, -0.400195, 0.292050, 0.229639), 2e-6); near(sqrt(diag(b2$vcov)), c(0.086262, 0.072517, 0.058635, 0.051152), 2e-6)
  near(c(b2$chisq$row, b2$chisq$col), c(145.54069, 52.11766, 24.97845), 1e-3); expect_equal(unname(b2$df), c(1865, 57, 13, 1865))
  p1 <- run_crossed(hcm2("yc") |> outcome_distribution("poisson") |> L("intercept", "deprive"))
  near(p1$gamma, c(0.554834, -0.380344, 0.194623), 2e-6); near(sqrt(diag(p1$vcov)), c(0.106264, 0.062317, 0.015923), 2e-6)
  near(c(p1$tau_row, p1$tau_col), c(0.22308, 0.10768), 1e-5); near(c(p1$chisq$row, p1$chisq$col), c(1284.28604, 371.02246), 2e-3)
  expect_output(print(p1), "Event rate ratio")
})

test_that("residual files for HCM3, HLMHCM, HLM4 and HMLM2 match HLM's", {
  r <- function(k) read.csv(x(k))
  d3 <- hlm_data_crossed(r("sim_hcm3_l1.csv"), r("sim_hcm3_rows.csv"), r("sim_hcm3_cols.csv"), row_id = "studid", col_id = "tid", clusters = r("sim_hcm3_clusters.csv"), cluster_id = "schid")
  f3 <- run_crossed(hlm_model_crossed(d3, "y") |> level1_crossed("year") |> level3_crossed("intercept", predictors = "sector", random = TRUE, predictors_random = "sector"))
  near(residuals(f3, "col")[c(1, 72), c("EB0", "PV00")], c(-8.450011, 4.462196, 9.405887, 8.604535), 3e-3)   # to HCM3's convergence
  near(residuals(f3, "cluster")[c(1, 12), c("EB0", "PV00")], c(-1.303039, -0.6835897, 5.759562, 5.292376), 3e-3)
  dh <- hlm_data_crossed(r("sim_hlmhcm_l1.csv"), r("sim_hlmhcm_rows.csv"), r("sim_hlmhcm_cols.csv"), row_id = "schid", col_id = "nid", level2 = r("sim_hlmhcm_l2.csv"), id2 = "studid")
  fh <- run_crossed(hlm_model_crossed(dh, "math") |> level1_crossed("age8") |> level2_within("intercept", "black") |> level2_within("age8", "black", random = TRUE) |>
    level2_crossed("intercept", row_predictors = "schpov", col_predictors = "disadv", col_predictors_random = "disadv") |> level2_crossed("age8", col_predictors = "disadv", row_random = TRUE, col_random = FALSE))
  near(residuals(fh, "row")[1, 3:11], c(0.08770326, -0.03052087, 0.06135613, 0.03183347, -0.01120059, 0.003943155, -0.001652807, 0.0005964185, 0.003061143), 1e-4)
  near(residuals(fh, "level2")[c(1, 420), c("EB0", "EB1", "PV00", "PV10", "PV11")], c(-0.09293903, 0.3857464, -0.05168735, 0.1107472, 0.06159852, 0.04266312, 0.01292728, 0.0007067842, 0.01375325, 0.005149927), 1e-4)
  near(residuals(fh, "col")[c(1, 25), c("EB0", "PV00")], c(0.2401616, -0.1223014, 0.009952907, 0.01265027), 1e-4)
  q <- function(k) read.csv(x(paste0("sim4_l", k, ".csv")))
  d4 <- hlm_data(q(1), q(2), q(3), id2 = "stid", id3 = "clid", level4 = q(4), id4 = "schid")
  f4 <- run_model(hlm_model(d4, "y") |> level1("time") |> level2("intercept", "female", random = TRUE) |> level2("time", random = FALSE) |> level3("intercept", "intercept", "small", random = TRUE) |>
    level4("intercept/intercept/intercept", "sw", random = TRUE) |> level3("time", "intercept", random = TRUE) |> level4("time/intercept/intercept", random = TRUE))
  near(residuals(f4, 3)[c(1, 120), c("EB0", "EB1", "PV00", "PV10", "PV11")], c(0.1653811, -0.2026315, 0.1718185, -0.1008324, 0.08553696, 0.09958226, 0.006468067, 0.01106516, 0.00967333, 0.01274677), 1e-4)
  near(residuals(f4, 4)[c(1, 30), c("EB0", "EB1", "PV00", "PV10", "PV11")], c(0.8619959, 0.741175, 0.1079885, -0.2293475, 0.07097836, 0.0934752, 0.0004620762, -0.0008866673, 0.006255194, 0.007983857), 1e-4)
  near(residuals(f4, 2)[c(1, 859), "EB0"], c(-1.234232, 0.4837859), 1e-4)
  l1 <- residuals(f4, 1); l1c <- residuals(f4, 1, compat = TRUE)   # HLM4's FITVAL leaves out the level-3 predictor's effect
  near(l1$FITVAL - l1c$FITVAL, coef(f4)[3] * l1$SMALL, 1e-10)
  m <- function(k) read.csv(x(paste0("sim_hmlm_l", k, ".csv")))
  dm <- hlm_data(m(1), m(2), m(3), id2 = "id", id3 = "schid")
  fm <- run_model(level1_covariance(hlm_model(dm, "y") |> level1(c("time", "time2")) |> level2("intercept", "female", random = TRUE) |> level2("time", "female", random = TRUE) |>
    level3("intercept", "intercept", "ses", random = TRUE) |> level3("time", "intercept", "ses", random = TRUE), "heterogeneous", paste0("ind", 1:5)))
  rm <- residuals(fm, compat = TRUE)   # HMLM2's file is from the unrestricted model, with EC = 0
  near(rm[c(1, 40), c("EB00", "EB10", "FV00", "FV20", "PV00", "PV10", "PV11")], c(0.1794948, -0.274252, -0.02911801, -0.0741929, 3.244249, 3.313826, 0.05832825, 0.05832825, 0.05620903, 0.05695776, 0.01121962, 0.0122023, 0.01110707, 0.01114353), 1e-6)
  expect_true(all(rm$EC00 == 0)); expect_false(any(residuals(fm)$EC00 == 0))
})
