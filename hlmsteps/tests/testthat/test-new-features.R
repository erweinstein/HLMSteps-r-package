# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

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
  # (the row tau here is singular, a correlation of -1; since Dec 4 each PQL step's search ends
  # with Newton steps, which take it to that boundary, and the chi-squares, 145.54069, 52.11766
  # and 24.97845 in HLM's run, then come out as below; the HLMSteps engine gives the same)
  near(c(b2$chisq$row, b2$chisq$col), c(145.264797, 52.628988, 23.780275), 1e-4); expect_equal(unname(b2$df), c(1865, 57, 13, 1865))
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

test_that("HLM3 variance-component chi-squares match HLM3 run to convergence (stopval 1e-10)", {
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  f <- run_model(hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
                   level3("intercept", "intercept", "lowinc", "grand") |> level3("year", "intercept", "lowinc", "grand", random = TRUE))
  u <- f$unit_ols
  # HLM3 with the default stopval (1e-6) printed 13677.289, 2132.156, 243.512, 295.282; these are its 1e-10 values
  expect_lt(max(abs(c(u$chisq2, u$chisq3) / c(13678.61587, 2132.37028, 243.55020, 295.11698) - 1)), 1e-5)
  expect_equal(unname(c(u$chisq_df2, u$chisq_df3)), c(1661, 1661, 58, 58))
})

test_that("four-level chi-squares, d.f. and reliabilities match HLM4", {
  r <- function(k) read.csv(x(paste0("sim4_l", k, ".csv")))
  d <- hlm_data(r(1), r(2), r(3), id2 = "stid", id3 = "clid", level4 = r(4), id4 = "schid")
  b0 <- hlm_model(d, "y") |> level1("time")
  f2 <- run_model(b0 |> level2("intercept", "female", random = TRUE) |> level2("time", random = FALSE) |> level3("intercept", "intercept", "small", random = TRUE) |>
    level4("intercept/intercept/intercept", "sw", random = TRUE) |> level3("time", "intercept", random = TRUE) |> level4("time/intercept/intercept", random = TRUE))
  vc <- variance_components(f2)
  expect_equal(vc$df, c(707, NA, 88, 89, 28, 29))
  expect_lt(max(abs(vc$chisq / c(6391.85547, NA, 136.60174, 238.31875, 117.88936, 101.16724) - 1), na.rm = TRUE), 2e-5)
  near(na.omit(vc$reliability), c(0.874, 0.326, 0.615, 0.733, 0.700), 5e-4)
  # HLM4 stopped short on this model (deviance 0.0017 high): at its printed estimates the statistics agree
  f5 <- run_model(b0 |> level2("intercept", "female", random = TRUE) |> level3("intercept", "intercept", "small", random = TRUE) |>
    level4("intercept/intercept/intercept", "sw", random = TRUE) |> level3("time", "intercept", "small") |> level4("time/intercept/intercept", "sw"))
  f5$gamma[] <- c(9.979604, 0.510423, 0.354138, 0.296138, 0.970096, 0.075704, -0.144974)
  f5$tau2[] <- 1.60231; f5$tau3[] <- 0.37077; f5$tau4[] <- 0.40604; f5$sigma2 <- 0.86136
  u <- hlmsteps:::.h4_vc(f5)
  expect_lt(max(abs(c(u$chisq2, u$chisq3, u$chisq4) / c(5611.87592, 218.20136, 110.60822) - 1)), 2e-6)
  near(c(u$reliability2, u$reliability3, u$reliability4), c(0.856, 0.580, 0.711), 5e-4)
  expect_equal(unname(c(u$chisq_df2, u$chisq_df3, u$chisq_df4)), c(707, 88, 28))
})

test_that("HLMHCM chi-squares match HLMHCM 8.2 (compat) and its d.f.", {
  r <- function(f) read.csv(x(f))
  dh <- hlm_data_crossed(r("sim_hlmhcm_l1.csv"), r("sim_hlmhcm_rows.csv"), r("sim_hlmhcm_cols.csv"), row_id = "schid", col_id = "nid", level2 = r("sim_hlmhcm_l2.csv"), id2 = "studid")
  b <- hlm_model_crossed(dh, "math") |> level1_crossed("age8")
  h1 <- b |> level2_within("age8", random = TRUE) |> level2_crossed("age8", row_random = TRUE, col_random = TRUE)
  rel <- function(a, h) max(abs(unlist(a) / h - 1))
  f1 <- run_crossed(h1, compat = TRUE); ch <- f1$chisq
  expect_lt(rel(c(ch$level2, ch$row, ch$col), c(2112.79114, 1503.20991, 133.26886, 66.89794, 113.67808, 114.27771)), 2e-5)
  expect_equal(c(ch$level2_df, ch$row_df, ch$col_df), c(364, 30, 24))
  # correct version: own column's estimate subtracted, sampling (not posterior) variances for columns
  ch0 <- run_crossed(h1)$chisq
  near(ch0$row, ch$row, 1e-8); expect_true(all(ch0$col < ch$col)); expect_false(isTRUE(all.equal(ch0$level2, ch$level2)))
  # a model in which a row lacks sufficient data: HLMHCM then uses the wrong level-2 units for the later rows
  h3 <- b |> level2_within("intercept", "black") |> level2_within("age8", "black", random = TRUE) |>
    level2_crossed("intercept", row_predictors = "schpov", col_predictors = "disadv", col_predictors_random = "disadv") |>
    level2_crossed("age8", col_predictors = "disadv", row_random = TRUE, col_random = FALSE)
  f3 <- run_crossed(h3, compat = TRUE); ch <- f3$chisq
  expect_lt(rel(c(ch$level2, ch$row, ch$col), c(4261.68160, 1323.82848, 591.10189, 321.13157, 382.38501, 101.36898)), 2e-5)
  expect_equal(c(ch$level2_df, ch$row_df, ch$col_df, ch$n_used2), c(379, 15, 24, 223))
  expect_equal(run_crossed(h3)$chisq$row_df, 29)
})

test_that("HCM3 chi-squares match HCM3 8.2 (exact at its estimates) and its d.f.", {
  r <- function(f) read.csv(x(f))
  d3 <- hlm_data_crossed(r("sim_hcm3_l1.csv"), r("sim_hcm3_rows.csv"), r("sim_hcm3_cols.csv"), row_id = "studid", col_id = "tid", clusters = r("sim_hcm3_clusters.csv"), cluster_id = "schid")
  b3 <- hlm_model_crossed(d3, "y") |> level1_crossed(c("year", "trt"))
  m2 <- b3 |> level2_crossed("year", row_random = TRUE, col_random = FALSE) |> level3_crossed("intercept", random = TRUE) |> level3_crossed("year", random = TRUE)
  f <- run_crossed(m2, cumulative = TRUE)
  expect_equal(c(f$chisq$row_df, f$chisq$col_df, f$chisq$cluster_df), c(335, 335, 59, 11, 11), ignore_attr = TRUE)
  h <- c(928.30581, 346.34768, 139.25199, 34.00795, 34.88890)
  expect_lt(max(abs(c(f$chisq$row, f$chisq$col, f$chisq$cluster) / h - 1)), 5e-4)   # HCM3 stopped with sigma^2 2e-4 off
  f$gamma[] <- c(604.981901, 21.193336, 4.436055); f$sigma2 <- 87.60229
  f$tau_row[] <- c(69.74002, -9.62686, -9.62686, 5.66713); f$tau_col[] <- 9.474; f$tau_clus[] <- c(4.13427, 1.23291, 1.23291, 11.35110)
  u <- hlmsteps:::.h3_chisq(f)
  expect_lt(max(abs(c(u$row, u$col, u$cluster) / h - 1)), 2e-6)
  # a cluster predictor varying over rows: only 26 rows have sufficient data
  b2 <- hlm_model_crossed(d3, "y") |> level1_crossed("year")
  fs <- run_crossed(b2 |> level3_crossed("intercept", predictors = "sector", random = TRUE, predictors_random = "sector"))
  near(c(fs$chisq$row, fs$chisq$col, fs$chisq$cluster), c(45.48815, 33.77204, 211.72593, 42.56823), 0.02)
  expect_equal(c(fs$chisq$row_df, fs$chisq$col_df, fs$chisq$cluster_df, fs$chisq$n_rows_used), c(24, 25, 46, 10, 26), ignore_attr = TRUE)
  # year random over columns as well, without the cumulative structure: HCM3 says "not computable"
  f1 <- run_crossed(b3 |> level2_crossed("year", row_random = TRUE, col_random = TRUE) |> level3_crossed("intercept", random = TRUE) |> level3_crossed("year", random = TRUE))
  expect_null(f1$chisq$col); expect_null(f1$chisq$row); expect_length(f1$chisq$cluster, 2)
})

test_that("three-level sampling weights match HLM3 (conditional weights, all levels)", {
  e1 <- cbind(read.csv(x("eg1.csv.gz")), read.csv(x("egw_l1.csv.gz"))); e2 <- merge(read.csv(x("eg2.csv.gz")), read.csv(x("egw_l2.csv.gz")), sort = FALSE)
  e3 <- merge(read.csv(x("eg3.csv")), read.csv(x("egw_l3.csv")), sort = FALSE)
  eg <- hlm_data(e1, e2[match(unique(e1$childid), e2$childid), ], e3, id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand") |> level3("year", "intercept", "lowinc", "grand", random = TRUE)
  f <- run_model(sampling_weights(s, "w1", "w2", "w3"))
  near(f$deviance, 16095.322839, 1e-4); near(f$sigma2, 0.28557, 1e-5)
  near(coef(f), c(-0.777609, -0.011103, 0.761073, -0.001577), 1e-6)
  near(sqrt(diag(vcov(f))), c(0.040015, 0.001411, 0.014776, 0.000519), 1e-6)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.039956, 0.001047, 0.016183, 0.000503), 1e-6)
  near(c(f$tau2), c(0.64166, 0.04901, 0.04901, 0.01558), 1e-5); near(c(f$tau3), c(0.06360, 0.00397, 0.00397, 0.01004), 1e-5)
  u <- f$unit_ols
  expect_lt(max(abs(c(u$chisq2, u$chisq3) / c(14037.51970, 2258.65982, 215.26104, 298.41341) - 1)), 2e-5)   # to HLM3's convergence
  near(c(u$reliability2, u$reliability3), c(0.840, 0.244, 0.653, 0.758), 5e-4)
  # level-1 weights alone also weight the level-2 and level-3 units (HLM3 derives their weights)
  f1 <- run_model(sampling_weights(s, "w1"))
  near(f1$deviance, 16117.189226, 1e-4); near(coef(f1), c(-0.772224, -0.011009, 0.766242, -0.001516), 1e-6)
  near(sqrt(diag(vcov(f1, robust = TRUE))), c(0.042743, 0.001281, 0.014233, 0.000484), 1e-6)
  f3 <- run_model(sampling_weights(s, level3 = "w3"))
  near(f3$deviance, 16219.758038, 1e-4); near(coef(f3), c(-0.782822, -0.011510, 0.760701, -0.001547), 1e-6)
  expect_error(sampling_weights(s, "w1", level3 = "w3") |> run_model(), "level-2 weights")
})

test_that("multinomial HLM3 with a different level-3 model per category matches HLM3", {
  e1 <- read.csv(x("eg1.csv.gz")); e1$ord <- ifelse(e1$math < -1.286, 0, ifelse(e1$math < 0.128, 1, 2))
  eg <- hlm_data(e1, read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "ord") |> outcome_distribution("multinomial", categories = 3) |> level1("year") |>
    level2("intercept", random = TRUE, category = 0) |> level2("intercept", random = FALSE, category = 1) |> level2("year", random = FALSE) |>
    level3("intercept", "intercept", "lowinc", center = "grand", random = TRUE, category = 0) |>
    level3("intercept", "intercept", random = TRUE, category = 1) |>
    level3("year", "intercept", random = FALSE, category = 0) |> level3("year", "intercept", "lowinc", center = "grand", random = FALSE, category = 1)
  f <- run_model(s)
  near(coef(f), c(0.484548, 0.006816, -2.152587, 0.900809, -0.959209, 0.003281), 5e-5)
  near(sqrt(diag(vcov(f))), c(0.153555, 0.002537, 0.046949, 0.090443, 0.032162, 0.000955), 5e-5)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.142854, 0.002174, 0.071165, 0.072433, 0.041216, 0.001082), 5e-5)
  expect_equal(unname(f$df), c(58, 58, 5386, 59, 5386, 5386))
  near(c(f$tau2), 1.86541, 2e-3); near(c(f$tau3), c(1.12254, 0.60584, 0.60584, 0.34180), 2e-3)
  u <- f$unit_ols
  near(c(u$reliability, u$reliability3), c(0.465, 0.810, 0.780), 5e-4)
  # the category-1 intercept is random at level 3 only (HLM3's level-2 regression then takes it at its school's estimate)
  expect_lt(max(abs(c(u$chisq, u$chisq3) / c(3146.95137, 450.38091, 388.87069) - 1)), 1e-4)
  expect_equal(unname(c(u$chisq_df, u$chisq_df3)), c(1661, 58, 59))
})

test_that("grid-search (Q-profile) intervals for a level-2 variance match HLM2's CI_GRIDSEARCH", {
  h1 <- read.csv(x("hsb1.csv")); hsb <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  f1 <- run_model(hlm_model(hsb, "mathach") |> level2("intercept", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  g <- tau_gridsearch(f1, compat = TRUE); near(round(c(g$lower, g$upper), 3), c(6.865, 11.227), 1e-9)
  g <- tau_gridsearch(f1, compat = FALSE)
  near(c(g$lower, g$upper), c(6.863143, 11.23093), 1e-5)
  f2 <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |>
    level2("ses", "sector") |> estimation(method = "ML", compat = TRUE, gridsearch = TRUE))
  g <- tau_gridsearch(f2); near(round(c(g$lower, g$upper), 3), c(5.358, 8.873), 1e-9)
  expect_true(any(grepl("INTRCPT1: \\(5.358,8.873\\)", capture.output(summary(f2)))))
  rd <- hlm_data(read.csv(x("radon1.csv")), read.csv(x("radon2.csv")), id2 = "county")
  f3 <- run_model(hlm_model(rd, "radon") |> level1("floor") |> level2("intercept", "uranium", random = FALSE) |>
    level2("floor", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  near(unlist(tau_confint(f3)$variance[, c("lower", "upper")]), c(0.058, 0.299), 6e-4)    # chi-square test on the 60 counties with sufficient data
  g <- tau_gridsearch(f3); near(round(c(g$lower, g$upper), 3), c(0, 0.158), 1e-9)       # HLM's d.f. use all 85 counties
  expect_equal(tau_gridsearch(f3, compat = FALSE)$df, 59)
  expect_null(tau_gridsearch(run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("ses", random = TRUE) |> estimation(method = "ML"))))
})

test_that("constraints work in three-level and PQL models (HLM3, HLM2 Bernoulli)", {
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE) |> level3("year", "intercept", "lowinc", "grand", random = TRUE)
  f <- run_model(constrain_fixed(s, c("001", "101")))
  fe <- fixed_effects(f); near(fe$coefficient, c(-0.783309, -0.002014, 0.762766), 2e-6); near(fe$se, c(0.053523, 0.000508, 0.014101), 2e-6)
  expect_equal(fe$df, c(58, 58, 58)); near(fixed_effects(f, robust = TRUE)$se, c(0.053546, 0.000482, 0.014095), 2e-6)
  near(f$deviance, 16317.548463, 1e-3); expect_equal(f$npar, 10)
  near(na.omit(variance_components(f)$chisq), c(13677.93892, 2132.26492, 412.00787, 290.76047), 0.01)
  # HLM2 Bernoulli PQL
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s2 <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses", "group") |>
    level2("intercept", c("sector", "meanses"), random = TRUE) |> level2("ses", c("sector", "meanses"))
  f2 <- run_model(constrain_fixed(s2, c("01", "11")))
  fe <- fixed_effects(f2); near(fe$coefficient, c(-0.365797, -0.190008, 1.696360, 0.711805, 0.110736), 3e-6)
  near(fe$se, c(0.056539, 0.064980, 0.125165, 0.050386, 0.111117), 2e-6); expect_equal(fe$df, c(157, 157, 157, 7023, 7023))
  near(fixed_effects(f2, robust = TRUE)$se, c(0.053827, 0.058863, 0.119879, 0.046085, 0.103459), 2e-6)
  near(f2$tau2, 0.25759, 1e-5); near(variance_components(f2)$chisq, 536.44637, 0.01)
  near(f2$population_average$gamma[c(1, 2, 3, 4, 6)], c(-0.348687, -0.191420, 1.639342, 0.690067, 0.109721), 3e-6)
  # HLM3 Bernoulli PQL (HI = math above 0)
  s3 <- hlm_model(eg, "hi") |> outcome_distribution("bernoulli") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = FALSE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE) |> level3("year", "intercept", "lowinc", "grand", random = FALSE)
  f3 <- run_model(constrain_fixed(s3, c("001", "101")))
  fe <- fixed_effects(f3); near(fe$coefficient, c(-1.575968, -0.008291, 1.570132), 3e-6); near(fe$se, c(0.107254, 0.001289, 0.037983), 2e-6)
  expect_equal(fe$df, c(58, 58, 5447)); near(c(f3$tau2, f3$tau3), c(2.66531, 0.41629), 3e-5)
  near(variance_components(f3)$chisq, c(3690.37074, 214.37991), 0.01)
  near(f3$population_average$gamma[1:3], c(-1.203660, -0.005954, 1.162085), 2e-6)
  expect_error(run_model(estimation(constrain_fixed(s2, c("01", "11")), "AGQ")), "PQL")
})

test_that("FIRC with a Bernoulli outcome (PQL) matches HLM2", {
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("ses", "sector", random = TRUE) |> firc())
  fe <- fixed_effects(f); near(fe$coefficient, c(0.894073, -0.498632), 5e-6); near(fe$se, c(0.059732, 0.083732), 3e-6); expect_equal(fe$df, c(158, 158))
  near(fixed_effects(f, robust = TRUE)$se, c(0.049068, 0.071859), 2e-6)
  vc <- variance_components(f); expect_equal(vc$df, 158); near(vc$chisq, 123.62907, 0.01)   # HLM's tau is 0.00001, here 0
  # population-average model: HLM's rule for the fixed intercepts (mean posterior second moment)
  pa <- f$population_average
  near(pa$gamma, c(0.696672, -0.353169), 3e-6); near(sqrt(diag(pa$vcov)), c(0.050742, 0.074466), 3e-6)
  near(sqrt(diag(pa$vcov_robust)), c(0.045730, 0.066076), 3e-6)
  f0 <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> level2("ses", "sector") |> firc())
  pa <- f0$population_average
  near(pa$gamma, c(0.755699, -0.403861), 2e-6); near(sqrt(diag(pa$vcov)), c(0.052731, 0.076065), 2e-6)
  near(sqrt(diag(pa$vcov_robust)), c(0.044198, 0.065065), 2e-6)
  h1$cnt <- pmax(floor(h1$mathach / 5), 0); dp <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  pa <- run_model(hlm_model(dp, "cnt") |> outcome_distribution("poisson") |> level1("ses", "group") |> level2("ses", "sector", random = TRUE) |> firc())$population_average
  near(pa$gamma, c(0.305906, -0.188059), 2e-6); near(sqrt(diag(pa$vcov)), c(0.020854, 0.031498), 2e-6)
  near(sqrt(diag(pa$vcov_robust)), c(0.020609, 0.032165), 2e-6)
  fe <- fixed_effects(f0); near(fe$coefficient, c(0.894075, -0.498634), 2e-6); near(fe$se, c(0.059731, 0.083730), 2e-6); expect_equal(fe$df, c(7023, 7023))
  expect_true(any(grepl("fixed level-2 intercepts are not tabulated", capture.output(print(f0)))))
})

test_that("three-level FIRC (fixed level-3 intercepts) matches HLM3 (slow)", {
  skip_if_not(nzchar(Sys.getenv("HLMSTEPS_SLOW")), "set HLMSTEPS_SLOW=1 to run (about 3 minutes)")
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  f <- run_model(hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("year", "intercept", "lowinc", "grand", random = TRUE) |> firc())
  # HLM3's EM stops a little early on this flat likelihood (deviance identical to 3 decimals at both points)
  fe <- fixed_effects(f); near(fe$coefficient, c(0.761573, -0.001550), 3e-5); near(fe$se, c(0.013910, 0.000511), 5e-5)
  expect_equal(fe$df, c(58, 58)); expect_equal(f$npar, 7)
  near(c(f$sigma2, diag(f$tau2), f$tau3), c(0.30153, 0.64050, 0.01133, 0.00871), 5e-5)
  near(na.omit(variance_components(f)$chisq), c(13676.98962, 2132.11876, 293.38507), 0.1)
})

test_that("sampling weights in a Bernoulli (PQL) model match HLM2", {
  h <- read.csv(x("hsb1.csv")); h$hiach <- as.numeric(h$mathach >= 15); h$w1 <- read.csv(x("hsb_w1.csv"))$w1
  s2 <- read.csv(x("hsb2.csv")); w2 <- read.csv(x("hsb_w2.csv")); s2$w2 <- w2$w2[match(s2$id, w2$id)]
  d <- hlm_data(h, s2, id2 = "id")
  base <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> level2("intercept", "sector", random = TRUE)
  f <- run_model(sampling_weights(base, "w1"))
  near(coef(f), c(-0.670296, 0.503715, 0.668350), 2e-6); near(sqrt(diag(vcov(f, robust = TRUE))), c(0.063114, 0.102886, 0.040975), 2e-6)
  near(f$tau2, 0.28968, 1e-5); near(f$unit_ols$reliability, 0.714, 5e-4); near(f$unit_ols$chisq, 551.37979, 0.01)
  near(f$population_average$gamma, c(-0.643811, 0.485972, 0.637035), 2e-6)
  near(sqrt(diag(f$population_average$vcov_robust)), c(0.058690, 0.095019, 0.038326), 2e-6)
  # level-2 weights: HLM2's linear predictor uses u* = sqrt(w2) u (found Nov 16)
  f2 <- run_model(sampling_weights(base, NULL, "w2")); near(coef(f2), c(-0.663440, 0.508255, 0.696056), 2e-6)
  near(sqrt(diag(vcov(f2, robust = TRUE))), c(0.064509, 0.111972, 0.039025), 2e-6); near(f2$tau2, 0.24661, 1e-5)
  near(f2$unit_ols$chisq, 541.15112, 1e-3); near(f2$unit_ols$reliability, 0.699, 5e-4)
  near(f2$population_average$gamma, c(-0.641363, 0.493619, 0.668447), 2e-6)
  near(sqrt(diag(f2$population_average$vcov_robust)), c(0.060785, 0.105218, 0.036917), 2e-6)
  f12 <- run_model(sampling_weights(base, "w1", "w2")); near(coef(f12), c(-0.661430, 0.502784, 0.665262), 2e-6)
  near(f12$tau2, 0.31194, 1e-5); near(f12$population_average$gamma, c(-0.634881, 0.485377, 0.631710), 2e-6)
  expect_error(run_model(estimation(sampling_weights(base, "w1"), "AGQ")), "PQL")
})

test_that("residual files for FIRC and weighted runs match HLM2's", {
  h1 <- read.csv(x("hsb1.csv")); hsb <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses") |> level2("ses", "sector", random = TRUE) |> firc() |> estimation(compat = TRUE))
  # with HLM's estimates plugged in (its EM stops at iteration 379, slightly short of the maximum)
  f$gamma[] <- c(2.784295, -1.345933); f$sigma2 <- 36.69102; f$tau2[] <- 0.24115
  r <- residuals(f)[1:3, ]
  near(r$EBINTRCPT1, c(10.912166, 13.168449, 8.737447), 1e-4); near(r$EBSES, c(-0.029309, 0.03109, -0.195603), 1e-4)
  near(r$OLINTRCPT1, c(10.805132, 13.114937, 8.093779), 1e-5); near(r$OLSES, c(-0.275714, 0.471153, -1.708336), 1e-5)
  near(r$ECSES, c(2.754986, 2.815385, 2.588692), 1e-4); near(r$MDRSVAR, c(2.588567, 2.709025, 2.344997), 1e-4)
  near(c(r$PV00, r$PV10, r$PV11), c(0.82132, 1.470971, 0.803052, 0.093604, -0.027385, 0.090849, 0.215487, 0.225208, 0.213511), 1e-4)
  near(r$MDIST, c(0.7403675, 1.0682510, 1.8313125), 2e-3); near(r$CHIPCT, c(0.131250, 0.368750, 2.054074), 1e-5)
  expect_false("FVINTRCPT1" %in% names(r))
  r1 <- residuals_level1(f)[1:3, ]
  near(r1$FITVAL, c(6.702547, 9.292234, 9.457533), 2e-4); near(r1$OLS_FITVAL, c(6.972019, 9.330086, 9.480601), 1e-5)
  # level-2 weights: the file holds the residuals of the transformed model (u* = sqrt(w2) u)
  h <- h1; s2 <- read.csv(x("hsb2.csv")); w2 <- read.csv(x("hsb_w2.csv")); s2$w2 <- w2$w2[match(s2$id, w2$id)]
  base <- hlm_model(hlm_data(h, s2, id2 = "id"), "mathach") |> level1("ses") |> level2("intercept", "sector", random = TRUE) |>
    level2("ses", random = TRUE) |> estimation("ML", compat = TRUE)
  fw <- run_model(sampling_weights(base, NULL, "w2")); r <- residuals(fw)[1:3, ]       # fit itself within ~3e-4 of HLM's
  near(r$EBINTRCPT1, c(-0.645783, 1.307664, -2.360289), 2e-3); near(r$EBSES, c(-0.081435, 0.277849, -0.475541), 1e-3)
  near(r$ECINTRCPT1, c(10.87606, 12.829507, 9.161554), 2e-3)
  near(c(r$PV00, r$PV10, r$PV11), c(0.789593, 1.312769, 0.598782, 0.199771, 0.215805, 0.163651, 0.231511, 0.233389, 0.216164), 5e-4)
  expect_true(all(is.na(r$MDIST))); expect_false("PVC00" %in% names(r))
  r1 <- residuals_level1(fw)[1:3, ]
  near(r1$FITVAL, c(7.322161, 9.50846, 9.648011), 2e-3); near(r1$OLS_FITVAL, c(7.251357, 9.703901, 9.860446), 1e-5)
  r0 <- residuals_level1(fw, compat = FALSE)[1:3, ]; expect_false(isTRUE(all.equal(r0$FITVAL, r1$FITVAL)))
})

test_that("over-dispersed Bernoulli and Poisson PQL match HLM2 (no FIXSIGMA2)", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  h <- read.csv(x("hsb1.csv")); h$hiach <- as.numeric(h$mathach >= 15); h$cnt <- pmax(floor(h$mathach / 5), 0)
  d <- hlm_data(h, read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli", overdispersion = TRUE) |> level1("ses") |>
                   level2("intercept", random = TRUE))
  expect_equal(unname(coef(f)), c(-0.439823, 0.701079), tolerance = 2e-6)
  expect_equal(unname(sqrt(diag(vcov(f)))), c(0.054126, 0.038820), tolerance = 2e-5)
  expect_equal(unname(sqrt(diag(vcov(f, robust = TRUE)))), c(0.054505, 0.039051), tolerance = 2e-5)
  expect_equal(c(f$sigma2, f$tau2), c(0.96591, 0.35475), tolerance = 2e-5)
  expect_equal(c(f$se_tau$sigma2, f$se_tau$tau2), c(0.01630, 0.05207), tolerance = 5e-4)
  expect_equal(unname(f$population_average$gamma), c(-0.416046, 0.659116), tolerance = 2e-6)
  expect_equal(unname(f$unit_ols$chisq), 643.34729, tolerance = 1e-6)
  p <- run_model(hlm_model(d, "cnt") |> outcome_distribution("poisson", overdispersion = TRUE) |> level1("ses", center = "group") |>
                   level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE))
  expect_equal(unname(coef(p)), c(0.558441, 0.251064, 0.214464), tolerance = 2e-6)
  expect_equal(unname(sqrt(diag(vcov(p, robust = TRUE)))), c(0.033211, 0.043928, 0.013380), tolerance = 5e-5)
  expect_equal(c(p$sigma2, p$tau2[c(1, 2, 4)]), c(0.74837, 0.07139, -0.00333, 0.00819), tolerance = 2e-4)
  expect_equal(unname(p$unit_ols$chisq), c(1258.43754, 226.78624), tolerance = 1e-6)
  expect_equal(unname(p$population_average$gamma), c(0.592736, 0.240273, 0.212231), tolerance = 2e-6)
})

test_that("three-level over-dispersed Poisson matches HLM3, including its PA sigma^2", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  f <- run_model(hlm_model(eg, "cnt") |> outcome_distribution("poisson", overdispersion = TRUE) |> level1("year") |>
                   level2("intercept", random = FALSE) |> level2("year", random = FALSE) |>
                   level3("intercept", "intercept", "lowinc", center = "grand", random = TRUE) |> level3("year", "intercept", random = FALSE))
  expect_equal(unname(coef(f)), c(0.702096, -0.004396, 0.306379), tolerance = 1e-4)
  expect_equal(unname(sqrt(diag(vcov(f, robust = TRUE)))), c(0.023252, 0.000509, 0.008592), tolerance = 2e-4)
  expect_equal(c(f$sigma2, f$tau3, f$se_tau$sigma2, f$se_tau$tau3), c(0.50295, 0.01755, 0.00840, 0.00365), tolerance = 5e-4)
  pa <- f$population_average
  expect_equal(pa$sigma2, 0.49651, tolerance = 2e-5)
  expect_equal(unname(pa$gamma), c(0.709538, -0.004378, 0.306257), tolerance = 1e-4)
  expect_equal(unname(sqrt(diag(pa$vcov))), c(0.018644, 0.000672, 0.004006), tolerance = 2e-4)
})
