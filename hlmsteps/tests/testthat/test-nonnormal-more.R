# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

x <- function(f) system.file("extdata", f, package = "hlmsteps")
near <- function(a, b, tol) expect_lt(max(abs(unname(a) - b)), tol)

test_that("the sparse PQL engine reproduces the two-level PQL that matches HLM2", {
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE)
  f <- run_model(s); b <- f$build
  facs <- list(list(Z = hlmsteps:::.h3_zfac(b$Z2, b$g2, max(b$g2), b$g2, seq_along(b$g2), FALSE), q = ncol(b$Z2), U = max(b$g2)))
  e <- hlmsteps:::.pql_xc(s, list(y = b$y, X = b$X, d = data.frame(i = seq_along(b$y))), facs, FALSE)
  near(e$gamma, coef(f), 2e-6); near(sqrt(diag(as.matrix(e$V))), sqrt(diag(vcov(f))), 2e-6); near(as.matrix(e$T[[1]]), f$tau2, 2e-6)
})

test_that("four-level, HCM3 and HLMHCM models take Bernoulli and Poisson outcomes (PQL)", {
  r4 <- function(k) read.csv(x(paste0("sim4_l", k, ".csv")))
  l1 <- r4(1); l1$yb <- as.numeric(l1$y > 12); l1$cnt <- pmax(floor((l1$y - 6) / 2), 0)
  d4 <- hlm_data(l1, r4(2), r4(3), id2 = "stid", id3 = "clid", level4 = r4(4), id4 = "schid")
  f <- run_model(hlm_model(d4, "yb") |> outcome_distribution("bernoulli") |> level1("time"))
  expect_equal(f$method, "PQL"); expect_equal(unname(f$df), c(29, 2052))
  near(coef(f), c(-2.454636, 1.172347), 1e-5); near(c(f$tau2, f$tau3, f$tau4), c(1.9800698, 0.5024063, 1.3423494), 1e-4)
  # HLM4 8.2 stops with "a near singularity is likely" on these models, so there is no HLM reference
  rc <- function(k) read.csv(x(paste0("sim_hcm3_", k, ".csv")))
  c1 <- rc("l1"); c1$cnt <- pmax(floor((c1$y - 560) / 15), 0)
  d3 <- hlm_data_crossed(c1, rc("rows"), rc("cols"), row_id = "studid", col_id = "tid", clusters = rc("clusters"), cluster_id = "schid")
  f3 <- run_crossed(hlm_model_crossed(d3, "cnt") |> outcome_distribution("poisson") |> level1_crossed("year") |>
                      level2_crossed("intercept", row_random = TRUE, col_random = TRUE) |> level3_crossed("intercept", random = TRUE))
  near(f3$gamma, c(0.8722283, 0.5526647), 1e-5); expect_equal(unname(f3$df), c(11, 515))
  rh <- function(k) read.csv(x(paste0("sim_hlmhcm_", k, ".csv")))
  h1 <- rh("l1"); h1$mb <- as.numeric(h1$math > stats::median(h1$math))
  dh <- hlm_data_crossed(h1, rh("rows"), rh("cols"), row_id = "schid", col_id = "nid", level2 = rh("l2"), id2 = "studid")
  fh <- run_crossed(hlm_model_crossed(dh, "mb") |> outcome_distribution("bernoulli") |> level1_crossed("age8") |>
                      level2_within("intercept", random = TRUE) |> level2_crossed("intercept", row_random = TRUE, col_random = TRUE))
  near(fh$gamma, c(-2.698769, 1.85348), 1e-5); expect_equal(unname(fh$df), c(958, 958))
  # HLMHCM 8.2's PQL adds the outcome to the linear predictor; compat = TRUE reproduces its run
  fc <- run_crossed(hlm_model_crossed(dh, "mb") |> outcome_distribution("bernoulli") |> level1_crossed("age8") |>
                      level2_within("intercept", random = TRUE) |> level2_crossed("intercept", row_random = TRUE, col_random = TRUE), compat = TRUE)
  near(fc$gamma, c(-2.748944, 1.817720), 2e-6); near(sqrt(diag(fc$vcov)), c(0.249761, 0.106234), 2e-6)
  near(c(fc$tau, fc$omega, fc$delta), c(1.83890, 0.47382, 0.28282), 2e-5)
  near(c(fc$chisq$level2, fc$chisq$row, fc$chisq$col), c(683.78141, 42.76025, 106.57886), 5e-4)
  expect_equal(c(fc$chisq$level2_df, fc$chisq$row_df, fc$chisq$col_df), c(364, 30, 24))
})

test_that("HCM2 ordinal PQL matches HCM2 8.2; multinomial runs", {
  rr <- function(k) read.csv(x(paste0("sim_hcm2_", k, ".csv")))
  l1 <- rr("l1"); q <- stats::quantile(l1$y, c(1/3, 2/3), type = 7); l1$yo <- (l1$y > q[1]) + (l1$y > q[2])
  d <- hlm_data_crossed(l1, rr("rows"), rr("cols"), row_id = "nb", col_id = "sch")
  b <- hlm_model_crossed(d, "yo") |> level1_crossed("x") |> level2_crossed("intercept", row_random = TRUE, col_random = TRUE)
  f <- run_crossed(b |> outcome_distribution("ordinal", categories = 3))
  near(f$gamma, c(-1.144951, -0.905137, 2.221709), 3e-6); near(sqrt(diag(f$vcov)), c(0.339669, 0.054062, 0.078126), 2e-6)
  near(c(f$tau_row, f$tau_col), c(1.30320, 1.34710), 2e-5); expect_equal(unname(f$df), rep(1925, 3))
  m <- run_crossed(b |> outcome_distribution("multinomial", categories = 3))
  expect_length(m$gamma, 4); expect_equal(dim(m$tau_row), c(2, 2))
})

test_that("three-level PQL with sampling weights matches HLM3 (Bernoulli, Poisson)", {
  e1 <- cbind(read.csv(x("eg1.csv.gz")), read.csv(x("egw_l1.csv.gz"))); e2 <- merge(read.csv(x("eg2.csv.gz")), read.csv(x("egw_l2.csv.gz")), sort = FALSE)
  e3 <- merge(read.csv(x("eg3.csv")), read.csv(x("egw_l3.csv")), sort = FALSE)
  eg <- hlm_data(e1, e2[match(unique(e1$childid), e2$childid), ], e3, id2 = "childid", id3 = "schoolid")
  mk <- function(y, fam) hlm_model(eg, y) |> outcome_distribution(fam) |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = FALSE) |>
    level3("intercept", "intercept", "lowinc", center = "grand", random = TRUE) |> level3("year", "intercept", random = FALSE)
  f <- run_model(sampling_weights(mk("hi", "bernoulli"), "w1", "w2", "w3"))
  near(coef(f), c(-1.629054, -0.023884, 1.567955), 1e-5); near(sqrt(diag(vcov(f))), c(0.101237, 0.003419, 0.037280), 2e-6)
  near(sqrt(diag(vcov(f, TRUE))), c(0.099887, 0.002845, 0.066390), 2e-6); near(c(f$tau2, f$tau3), c(2.85612, 0.33630), 5e-5)
  near(f$population_average$gamma, c(-1.241201, -0.018289, 1.162640), 2e-6)
  near(c(f$unit_ols$chisq2, f$unit_ols$chisq3), c(3768.72751, 174.93444), 0.01)
  f <- run_model(sampling_weights(mk("hi", "bernoulli"), NULL, "w2", "w3"))
  near(coef(f), c(-1.598228, -0.023816, 1.549897), 1e-5); near(sqrt(diag(vcov(f, TRUE))), c(0.094905, 0.002657, 0.061147), 2e-6)
  f <- run_model(sampling_weights(mk("cnt", "poisson"), "w1", "w2", "w3"))
  near(coef(f), c(0.702624, -0.004319, 0.306786), 2e-6); near(sqrt(diag(vcov(f, TRUE))), c(0.021737, 0.000409, 0.009153), 2e-6)
  near(c(f$tau2, f$tau3), c(0.02964, 0.01047), 1e-5); near(f$population_average$gamma, c(0.710462, -0.004300, 0.306695), 2e-6)
})

test_that("three-level FIRC with a Poisson outcome runs and is close to HLM3", {
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "cnt") |> outcome_distribution("poisson") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = FALSE) |>
    level3("intercept", random = TRUE) |> level3("year", "intercept", "lowinc", center = "grand", random = TRUE) |> firc()
  f <- run_model(s)
  # HLM3 8.2: 0.308024, 0.000627 (SE .007635, .000272), tau .02673, .00119 -- its estimator for the
  # fixed level-3 intercepts in PQL differs slightly from integrating them out
  near(coef(f), c(0.308024, 0.000627), 2e-4); expect_equal(unname(f$df), c(58, 58)); expect_length(f$firc_intercepts, 60)
})

test_that("firc(compat = TRUE) with non-normal outcomes matches HLM2 and HLM3", {
  skip_on_cran()
  # HLM2 8.2, HSB, HIACH on FEMALE (random slope, all 160 schools), firc:y, 3000 x 3000 iterations (Nov 24, 2026)
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15); h1$femc <- h1$female - mean(h1$female)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  hlm2 <- list(female = c(-0.396086, 0.063100, 0.066007, 0.02521, 132.79304, -0.341797, 0.058171, 0.055766),
               femc = c(-0.397698, 0.065507, 0.065768, 0.05830, 132.80088, -0.333471, 0.060468, 0.055235))
  for (v in names(hlm2)) {
    f <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1(v) |> level2(v, random = TRUE) |> firc(compat = TRUE))
    pa <- f$population_average; h <- hlm2[[v]]
    near(c(coef(f), sqrt(vcov(f)), sqrt(vcov(f, TRUE))), h[1:3], 2e-6); near(f$tau2, h[4], 1e-5)
    near(variance_components(f)$chisq, h[5], 1e-3); near(c(pa$gamma, sqrt(pa$vcov), sqrt(pa$vcov_robust)), h[6:8], 2e-6)
  }
  # HLM3 8.2, EG, CNT (Poisson), YEAR random over schools, firc:y, 3000 x 3000 iterations (Nov 16)
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "cnt") |> outcome_distribution("poisson") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = FALSE) |>
    level3("intercept", random = TRUE) |> level3("year", "intercept", "lowinc", center = "grand", random = TRUE) |> firc(compat = TRUE)
  f <- run_model(s); pa <- f$population_average
  near(c(coef(f), sqrt(diag(vcov(f))), sqrt(diag(vcov(f, TRUE)))), c(0.308024, 0.000627, 0.007635, 0.000272, 0.007752, 0.000214), 2e-6)
  near(c(f$tau2, f$tau3), c(0.02673, 0.00119), 1e-5)
  vc <- variance_components(f); near(vc$chisq, c(2111.06441, 104.21963), 1e-3); expect_equal(vc$df, c(1661, 58))
  near(c(pa$gamma, sqrt(diag(pa$vcov)), sqrt(diag(pa$vcov_robust))), c(0.306033, 0.000578, 0.008767, 0.000320, 0.011560, 0.000332), 2e-6)
})

test_that("firc(compat = TRUE) matches HLM3's Bernoulli FIRC run", {
  skip_if_not(nzchar(Sys.getenv("HLMSTEPS_SLOW")), "set HLMSTEPS_SLOW=1 to run (about 2 minutes)")
  # HLM3 8.2, EG, HI (Bernoulli): the unit-specific results; its population-average step
  # stops ("HLM3 cannot estimate the model"): two schools have no HI = 1
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "hi") |> outcome_distribution("bernoulli") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = FALSE) |>
    level3("intercept", random = TRUE) |> level3("year", "intercept", "lowinc", center = "grand", random = TRUE) |> firc(compat = TRUE)
  expect_warning(f <- run_model(s), "population-average")
  near(c(coef(f), sqrt(diag(vcov(f))), sqrt(diag(vcov(f, TRUE)))), c(1.630207, -0.006008, 0.052189, 0.001958, 0.052528, 0.002049), 2e-6)
  near(c(f$tau2, f$tau3), c(2.89474, 0.05518), 1.1e-5)
  vc <- variance_components(f); expect_equal(vc$df, c(1644, 56)); near(vc$chisq, c(3686.61302, 98.39592), 1e-3)
  expect_null(f$population_average)
})

test_that("three-level residual files of a weighted run match HLM3's (column sums)", {
  e1 <- cbind(read.csv(x("eg1.csv.gz")), read.csv(x("egw_l1.csv.gz"))); e2 <- merge(read.csv(x("eg2.csv.gz")), read.csv(x("egw_l2.csv.gz")), sort = FALSE)
  e3 <- merge(read.csv(x("eg3.csv")), read.csv(x("egw_l3.csv")), sort = FALSE)
  eg <- hlm_data(e1, e2[match(unique(e1$childid), e2$childid), ], e3, id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand") |> level3("year", "intercept", "lowinc", "grand", random = TRUE)
  r <- residuals3(run_model(sampling_weights(s, "w1", "w2", "w3")))
  # HLM3 8.2 files (weights W1, W2, W3): sums of EBINTRCP, |OLINTRCP|, |OLYEAR|, PV200; |OL00|, |OL10|, EB10, PV30000
  near(c(sum(r$level2$EBINTRCPT1), sum(abs(r$level2$OLINTRCPT1), na.rm = TRUE), sum(abs(r$level2$OLYEAR), na.rm = TRUE), sum(r$level2$PV200)),
       c(-4.415634, 1204.531578, 371.486473, 138.343647), 5e-3)
  near(c(sum(abs(r$level3$OL00)), sum(abs(r$level3$OL10)), sum(r$level3$EB10), sum(r$level3$PV30000)), c(13.646391, 5.444588, 0.075225, 1.314879), 1e-4)
})

test_that("latent variable regression in an HMLM model matches HMLM's LVR", {
  d <- hlm_data(read.csv(x("sim_hmlm_l1.csv")), read.csv(x("sim_hmlm_l2.csv")), id2 = "id")
  base <- hlm_model(d, "y") |> level1(c("time", "time2")) |> level2("intercept", "female", random = TRUE) |> level2("time", "female", random = TRUE)
  f <- run_model(level1_covariance(base, "heterogeneous", paste0("ind", 1:5), compare = FALSE))
  lv <- latent_regression(f, "intercept", "time")
  near(lv$coefficients$estimate, c(-0.160575, -0.158925, 0.218933), 3e-6); near(lv$coefficients$se, c(0.057482, 0.039583, 0.016967), 2e-6)
  near(lv$comparison$difference, c(0.650210, 0.103316), 3e-6); near(lv$comparison$se_difference_hlm, c(0.052800, 0.023605), 2e-6)
  near(lv$residual_variance, 0.17753, 1e-5)
})

test_that("the remaining HLM graph types return their data", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE))
  expect_equal(length(unique(plot_data(d, "ses", "mathach", n = 5, plot = FALSE)$id)), 5)
  expect_equal(nrow(plot_box(d, "mathach", units = c(1224, 1288), plot = FALSE)), 47 + 25)
  r <- plot_residuals(f, "predicted", plot = FALSE); expect_equal(nrow(r), 7185); expect_lt(abs(mean(r$residual)), 0.05)
  ci <- plot_coef_ci(f, "ses", n = 160, plot = FALSE); res <- residuals(f)
  near(ci$eb[match(res$L2ID, ci$unit)], res$ECSES, 1e-12); expect_true(all(ci$eb_lo < ci$eb & ci$eb < ci$eb_hi))
})
