# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

# Features described in the HLM 8 manual, checked against HLM 8.2 runs (Nov 12, 2026).
x <- function(f) system.file("extdata", f, package = "hlmsteps")
near <- function(a, b, tol) testthat::expect_lt(max(abs(unname(a) - unname(b))), tol)

test_that("a random effect with no fixed effect matches HLM2 (REML and ML)", {
  hsb <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |>
    level2("ses", random = TRUE, intercept = FALSE)
  expect_output(print(s), "1j = u1j", fixed = TRUE)
  f <- run_model(s)
  near(coef(f), c(10.199594, 3.358081), 2e-4)
  near(sqrt(diag(vcov(f))), c(0.285159, 0.427267), 2e-6)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.275769, 0.427317), 2e-6)
  expect_equal(unname(f$df), c(158, 158))
  near(deviance(f, compat = TRUE), 46832.467238, 1e-4)
  near(f$tau2[c(1, 2, 4)], c(7.72406, 3.23115, 5.49572), 2e-4)
  expect_equal(unname(f$unit_ols$chisq_df), c(158, 160))
  near(f$unit_ols$chisq, c(1553.24673, 623.26972), 0.05)
  fm <- run_model(estimation(s, "ML"))
  near(coef(fm), c(10.198442, 3.358518), 3e-4)
  near(deviance(fm, compat = TRUE), 46831.330273, 1e-4)
})

test_that("a model without a level-1 intercept matches HLM2", {
  h1 <- read.csv(x("hsb1.csv")); h1$male <- 1 - h1$female
  hsb <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(hsb, "mathach") |> level1(c("female", "ses", "male"), intercept = FALSE) |> level1("ses", "group") |>
    level2("female", "sector", "grand", random = TRUE) |> level2("ses", "sector", "grand", random = TRUE) |>
    level2("male", "meanses", random = TRUE, intercept = FALSE)
  expect_error(level2(s, "intercept", random = TRUE), "left out")
  expect_output(print(s), "3j = .*31\\*MEANSES_j \\+ u3j")
  f <- run_model(s)
  expect_equal(names(coef(f)), c("10", "11", "20", "21", "31"))
  near(coef(f), c(7.020253, 1.205563, 1.277114, -1.601751, -6.843492), 5e-4)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.157460, 0.382519, 0.110135, 0.222338, 0.959473), 2e-5)
  expect_equal(unname(f$df), c(158, 158, 158, 158, 159))
  near(deviance(f, compat = TRUE), 47022.138731, 1e-4)
  expect_equal(unname(f$unit_ols$chisq_df), c(121, 121, 122))
  expect_output(print(f), "For MALE slope, \\S*3\\s")
})

test_that("HLM centers a level-2 variable in every equation when compat = TRUE", {
  hsb <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", "grand") |> level2("ses", "sector", random = TRUE)
  expect_message(f <- run_model(s), "centered in some level-2 equations")
  fc <- run_model(estimation(s, compat = TRUE))
  near(coef(fc), c(12.622102, 2.807465, 2.215921, -1.340634), 1e-3)   # HLM, default convergence
  near(coef(f)[3], 2.802449, 1e-3)
})

test_that("three-level models without a level-2 or level-3 intercept match HLM3", {
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  a <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE) |>
    level3("year", "intercept", "lowinc", "grand", random = TRUE, intercept = FALSE)
  fa <- run_model(a)
  near(coef(fa), c(-1.118234, -0.010940, -0.001175), 5e-4)
  expect_equal(unname(fa$df), c(58, 58, 59))
  near(deviance(fa), 16518.872304, 1e-3)
  near(fa$unit_ols$chisq3, c(509.62286, 17184.98123), 1)
  b <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE, intercept = FALSE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE)
  fb <- run_model(b)
  near(coef(fb), c(-1.167310, -0.010461), 5e-5)
  near(deviance(fb), 20157.661846, 1e-3)
  expect_equal(unname(fb$unit_ols$chisq_df2), c(1661, 1721))
  near(fb$unit_ols$chisq2, c(16998.27262, 24216.40654), 1)
  near(fb$unit_ols$chisq3, 255.15359, 0.01)
})

test_that("equality constraints on fixed effects match HLM2's CONSTRAIN", {
  hsb <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s1 <- hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", c("sector", "meanses")) |>
    level2("ses", c("sector", "meanses"), random = TRUE) |> constrain_fixed(c("01", "11"), c("02", "12"))
  f <- run_model(s1)
  fe <- fixed_effects(f); fr <- fixed_effects(f, TRUE)
  expect_equal(nrow(fe), 4); expect_true(all(endsWith(fe$effect[2:3], "*")))
  near(fe$coefficient, c(12.894476, -0.578331, 2.643071, 2.477043), 1e-4)
  near(fe$se, c(0.213227, 0.195112, 0.240205, 0.161454), 2e-5)
  near(fr$se, c(0.207012, 0.181666, 0.255832, 0.161499), 2e-5)
  expect_equal(fe$df, c(157, 157, 157, 159))
  near(deviance(f, compat = TRUE), 46644.861953, 1e-3)
  near(f$unit_ols$chisq, c(1123.41024, 240.52680), 0.05)
  expect_equal(unname(coef(f)[c("01", "02")]), unname(coef(f)[c("11", "12")]))
  fm <- run_model(estimation(s1, "ML"))
  expect_equal(fm$npar, 8)
  near(deviance(fm, compat = TRUE), 46638.521755, 1e-3)
  # a fixed (non-random) coefficient constrained to equal a level-2 effect
  s2 <- hlm_model(hsb, "mathach") |> level1(c("female", "ses")) |> level1("ses", "group") |> level2("intercept", "sector") |>
    level2("ses", "sector", random = TRUE) |> constrain_fixed(c("01", "10"))
  f2 <- run_model(s2); fe2 <- fixed_effects(f2)
  near(fe2$coefficient, c(13.400809, -0.793619, 2.996483, -1.843472), 1e-4)
  near(fe2$se, c(0.298926, 0.158954, 0.152592, 0.223948), 1e-4)   # HLM stopped at its default-like point
  expect_equal(fe2$df, c(158, 158, 158, 158))
  near(deviance(f2, compat = TRUE), 46651.28007, 1e-3)
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.integer(h1$mathach >= 15)
  hb <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s3 <- hlm_model(hb, "hiach") |> level1("ses") |> level2("intercept", "sector") |> outcome_distribution("bernoulli") |> constrain_fixed(c("00", "01"))
  expect_error(run_model(estimation(s3, "AGQ")), "PQL")
})

test_that("least-squares tables and exploratory t-to-enter match HLM2's full output", {
  hsb <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  cand <- c("size", "pracad", "disclim", "himinty")
  s <- hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", c("sector", "meanses"), explore = cand) |>
    level2("ses", c("sector", "meanses"), random = TRUE, explore = cand)
  f <- run_model(s); ls <- least_squares(f)
  near(ls$sigma2, 39.03409, 1e-5)
  near(ls$fixed$coefficient, c(12.084805, 1.280341, 5.163791, 2.935860, -1.642102, 1.044120), 1e-6)
  near(ls$fixed$se, c(0.106898, 0.157845, 0.190834, 0.155284, 0.240178, 0.299885), 1e-6)
  near(ls$robust$se, c(0.169517, 0.299077, 0.334078, 0.147580, 0.237223, 0.332897), 1e-6)
  expect_equal(unique(ls$fixed$df), 7179)
  near(ls$deviance, 46724.22267, 1e-4); expect_equal(ls$npar, 1)
  near(ls$average_ols, c(12.62075, 2.20164), 1e-5)
  lsm <- least_squares(run_model(estimation(s, "ML")))
  near(lsm$sigma2, 39.00149, 1e-5); near(lsm$fixed$se[1], 0.106854, 1e-6)
  near(lsm$deviance, 46713.11171, 1e-4); expect_equal(lsm$npar, 7)
  ex <- exploratory(f)
  near(ex$estimate[1:4], c(0.00026, 0.690, -0.161, -0.543), 6e-4)
  near(ex$se[2:4], c(0.404, 0.106, 0.229), 6e-4)
  near(ex$t, c(1.569, 1.707, -1.514, -2.372, 1.446, 1.181, -0.766, -2.472), 0.01)   # SES: HLM stopped short of the REML maximum
  expect_output(print(f, full = TRUE), "Least-squares estimates of fixed effects")
  expect_output(print(f), "Exploratory Analysis")
  expect_equal(nrow(exploratory(f, list(intercept = "himinty"))), 1)
})

test_that("FIRC (fixed intercepts, random coefficients) matches HLM2", {
  hsb <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(hsb, "mathach") |> level1("ses") |> level2("ses", "sector", random = TRUE) |> firc()
  expect_output(print(s), "0j = u0j", fixed = TRUE)
  f <- run_model(s)
  near(coef(f), c(2.784295, -1.345933), 1e-4)
  near(sqrt(diag(vcov(f))), c(0.154652, 0.233011), 2e-4)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.158678, 0.231522), 2e-5)
  expect_equal(unname(f$df), c(158, 158)); expect_equal(f$npar, 4)
  near(c(f$sigma2, f$tau2), c(36.69102, 0.24115), 3e-3)          # HLM stops where the likelihood is flat
  near(c(f$se_tau$sigma2, f$se_tau$tau2), c(0.62560, 0.23006), 3e-4)
  near(f$unit_ols$chisq, 175.25815, 0.01); expect_equal(unname(f$unit_ols$chisq_df), 158)
  # a random coefficient that varies only in some units: sufficient data as in HLM (123 of 160)
  s2 <- hlm_model(hsb, "mathach") |> level1(c("ses", "female")) |> level2("female", "sector", random = TRUE) |> firc()
  f2 <- run_model(s2)
  near(coef(f2), c(2.156482, -1.274464, 0.491896), 1.5e-3)    # HLM stopped where the likelihood is flat (0.007 above its maximum)
  expect_equal(unname(f2$df), c(6864, 158, 158))
  expect_equal(unname(f2$unit_ols$chisq_df), 121)
  near(f2$unit_ols$chisq, 148.85650, 0.05)
  near(deviance(f2) - deviance(f), 46149.939993 - 46157.623897, 0.25)   # HLM adds 0.2 when a random slope is constant within units
  f4 <- run_model(hlm_model(hsb, "mathach") |> level1("ses") |> level2("ses", "sector") |> firc())
  near(deviance(f4, compat = TRUE), 46159.026625, 2e-4)                  # HLM2's deviance exactly (N = 7185 odd)
  # even N (the 123 mixed-sex schools): HLM's constant is N log(2 pi), with its parity rule
  h1 <- read.csv(x("hsb1.csv")); pf <- tapply(h1$female, h1$id, mean); mixed <- names(pf)[pf > 0 & pf < 1]
  hm <- hlm_data(h1[h1$id %in% mixed, ], read.csv(x("hsb2.csv")), id2 = "id")
  f5 <- run_model(hlm_model(hm, "mathach") |> level1("ses") |> level2("ses", "sector") |> firc())
  near(deviance(f5, compat = TRUE), 34489.151356, 2e-4)
  f6 <- run_model(hlm_model(hm, "mathach") |> level1("ses") |> level2("ses", random = TRUE) |> firc())
  near(deviance(f6, compat = TRUE), 34499.769148, 0.02)                  # HLM2 stopped short (298 iterations)
})

test_that("known level-1 variances (V-known) match HLM2", {
  # school means of HSB math achievement with their sampling variances
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
  m <- aggregate(mathach ~ id, h1, mean); v <- aggregate(mathach ~ id, h1, function(z) var(z) / length(z))
  d1 <- data.frame(id = m$id, mmath = m$mathach, vmath = v$mathach)
  vs <- hlm_data(d1, h2, id2 = "id")
  s <- hlm_model(vs, "mmath") |> level2("intercept", c("sector", "meanses")) |> known_variance("vmath")
  f <- run_model(s)
  near(coef(f), c(12.065617, 1.286633, 5.394738), 2e-6)
  near(sqrt(diag(vcov(f))), c(0.211984, 0.322369, 0.384293), 2e-6)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.184925, 0.322694, 0.340442), 2e-6)
  near(f$tau2, 2.67086, 1e-5); near(f$unit_ols$chisq, 767.21428, 1e-4); near(f$unit_ols$reliability, 0.742, 5e-4)
  near(deviance(f, compat = TRUE), 673.127339, 1e-4); expect_equal(f$npar, 1)
  fm <- run_model(estimation(s, "ML"))
  near(coef(fm), c(12.065284, 1.287865, 5.394675), 2e-6); near(fm$tau2, 2.60669, 1e-5)
  near(fm$se_tau$tau2, 0.39220, 1e-5)
  near(deviance(fm, compat = TRUE), 672.338962, 1e-4); expect_equal(fm$npar, 4)
  # the HLM manual's teacher expectancy meta-analysis (section 11.3), where tau goes to 0
  vk <- data.frame(id = 1:19, effsize = c(.03, .12, -.14, 1.18, .26, -.06, -.02, -.32, .27, .8, .54, .18, -.02, .23, -.18, -.06, .3, .07, -.07),
                   vareff = c(.016, .022, .028, .139, .136, .011, .011, .048, .027, .063, .091, .05, .084, .084, .025, .028, .019, .009, .03))
  w <- data.frame(id = 1:19, weeks = c(2, 3, 3, 0, 0, 3, 3, 3, 0, 1, 0, 0, 1, 2, 3, 3, 1, 2, 3))
  fk <- run_model(hlm_model(hlm_data(vk, w, id2 = "id"), "effsize") |> level2("intercept", "weeks") |> known_variance("vareff"))
  near(coef(fk), c(0.408559, -0.157957), 1e-5); near(fk$unit_ols$chisq, 16.53614, 1e-4)
})

test_that("the spatial dependence model matches HLM2 (HSB on a 10 x 16 grid)", {
  h2 <- read.csv(x("hsb2.csv")); hsb <- hlm_data(read.csv(x("hsb1.csv")), h2, id2 = "id")
  ids <- sort(h2$id); pos <- data.frame(id = ids, r = (seq_along(ids) - 1) %/% 16, c = (seq_along(ids) - 1) %% 16)
  nb <- t(vapply(seq_along(ids), function(k) {
    m <- pos$id[(abs(pos$r - pos$r[k]) + abs(pos$c - pos$c[k])) == 1]
    c(ids[k], m[order(match(m, ids))], rep(0, 4 - length(m)))[1:5] }, numeric(5)))
  nb <- as.data.frame(nb); names(nb) <- c("id", paste0("n", 1:4))
  f <- run_model(hlm_model(hsb, "mathach") |> spatial(nb)); sp <- f$spatial
  near(c(sp$sigma2, sp$tau, sp$rho), c(39.14823, 8.49307, -0.09377), 1e-4)
  near(sp$gamma, 12.636164, 2e-4); near(sqrt(diag(sp$vcov)), 0.224185, 1e-6)
  near(sp$deviance - log(2 * pi), 47113.342138, 1e-4); near(sp$chisq, 0.63020, 1e-4)
  near(c(sp$avg_var, sp$avg_cov_hlm), c(8.555674, -0.018314), 2e-5)   # HLM stops its EM run 1e-5 short
  expect_output(print(f), "rho")
})

test_that("latent variable regression matches HLM2's LVR output", {
  hsb <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |>
                   level2("ses", "sector", random = TRUE) |> estimation("ML"))
  lv <- latent_regression(f, "intercept", "ses")
  near(lv$coefficients$estimate, c(1.023163, -1.779912, 0.156203), 5e-4)    # HLM's tau differs in the 5th digit
  near(lv$coefficients$se, c(0.542761, 0.258505, 0.045813), 2e-5)
  near(lv$coefficients$p, c(0.061, 0.000, 0.001), 1.5e-3)
  near(lv$comparison$difference, c(1.77976, 0.43854), 5e-4)
  near(lv$comparison$se_difference[2], 0.145563, 1e-5)
  near(lv$comparison$se_difference_hlm, c(0.549419, 0.145563), 1e-5)
  near(lv$residual_variance, 0.07780, 1e-4)
})

test_that("three-level AGQ matches HLM3's 20-point runs (EG; slow)", {
  skip_on_cran()
  skip_if_not(nzchar(Sys.getenv("HLMSTEPS_SLOW")), "set HLMSTEPS_SLOW=1 to run (about 5 minutes)")
  e1 <- read.csv(x("eg1.csv.gz"))   # HI = math above 0
  eg <- hlm_data(e1, read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "hi") |> outcome_distribution("bernoulli") |> level1("year") |> level2("intercept", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE)
  # HLM3's quadrature (hlm_agq = TRUE)
  f <- run_model(estimation(s, "AGQ", hlm_agq = TRUE))
  near(coef(f), c(-2.693443, -0.040393, 2.523114), 5e-5)
  near(sqrt(diag(vcov(f))), c(0.188561, 0.006194, 0.092541), 5e-6)
  near(c(f$tau2, f$tau3), c(9.68921, 0.96945), 2e-4)
  near(c(f$se_tau$tau2, f$se_tau$tau3), c(0.92231, 0.28815), 5e-5)
  near(deviance(f, compat = TRUE), 18657.702696, 1e-3)
  # the default, nested quadrature (Dec 28, 2026) at HLM3's points: the same to about 1e-5
  g <- run_model(estimation(s, "AGQ"))
  expect_equal(g$settings$agq_points3, c(30, 20))
  near(coef(g), c(-2.693443, -0.040393, 2.523114), 5e-5)
  near(sqrt(diag(vcov(g))), c(0.188561, 0.006194, 0.092541), 2e-5)
  near(c(g$tau2, g$tau3), c(9.68921, 0.96945), 2e-4)
  near(c(g$se_tau$tau2, g$se_tau$tau3), c(0.92231, 0.28815), 1e-4)
  near(deviance(g, compat = TRUE), 18657.702696, 1e-3)
})

test_that("three-level latent variable regression matches HLM3's LVR-BETA", {
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  f <- run_model(hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
                   level3("intercept", "intercept", "lowinc", "grand", random = TRUE) |> level3("year", "intercept", "lowinc", "grand", random = TRUE))
  lv <- latent_regression(f, "intercept", "year/intercept")
  near(lv$coefficients$estimate, c(0.799664, -0.000988, 0.047247), 2e-6)
  near(lv$coefficients$se, c(0.048104, 0.000837, 0.059184), 2e-6)
  near(lv$coefficients$p, c(0.000, 0.243, 0.428), 1e-3)
  near(lv$comparison$difference, c(-0.036757, -0.000529), 2e-6)
  near(lv$comparison$se_difference_hlm, c(0.04827, 0.00067), 1e-5)
  near(lv$residual_variance, 0.00881, 1e-5)
})

test_that("four-level models match HLM4 where it converges, and its d.f. rules", {
  r <- function(k) read.csv(x(paste0("sim4_l", k, ".csv")))
  d <- hlm_data(r(1), r(2), r(3), id2 = "stid", id3 = "clid", level4 = r(4), id4 = "schid")
  b0 <- hlm_model(d, "y") |> level1("time")
  m2 <- b0 |> level2("intercept", "female", random = TRUE) |> level2("time", random = FALSE) |> level3("intercept", "intercept", "small", random = TRUE) |>
    level4("intercept/intercept/intercept", "sw", random = TRUE) |> level3("time", "intercept", random = TRUE) |> level4("time/intercept/intercept", random = TRUE)
  f2 <- run_model(m2)
  near(coef(f2), c(9.969080, 0.527894, 0.402216, 0.305274, 0.893065), 2e-6)
  near(sqrt(diag(vcov(f2))), c(0.147523, 0.132989, 0.143156, 0.097354, 0.035798), 2e-6)
  expect_equal(unname(f2$df), c(28, 28, 89, 618, 29)); near(f2$deviance, 9822.726556, 1e-3); expect_equal(f2$npar, 13)
  m5 <- b0 |> level2("intercept", "female", random = TRUE) |> level3("intercept", "intercept", "small", random = TRUE) |>
    level4("intercept/intercept/intercept", "sw", random = TRUE) |> level3("time", "intercept", "small") |> level4("time/intercept/intercept", "sw")
  f5 <- run_model(m5)
  near(coef(f5), c(9.979604, 0.510423, 0.354138, 0.296138, 0.970096, 0.075704, -0.144974), 1e-4)
  expect_equal(unname(f5$df), c(28, 28, 89, 738, 2050, 2050, 2050)); near(f5$deviance, 9997.819432, 2e-3)
  # with random slopes at levels 2-4 HLM4 stops short of the maximum (9284.709 vs 9278.162; lme4 agrees with hlmsteps)
  m1 <- b0 |> level2("intercept", "female", random = TRUE) |> level2("time", random = TRUE) |> level3("intercept", "intercept", "small", random = TRUE) |>
    level4("intercept/intercept/intercept", "sw", random = TRUE) |> level3("time", "intercept", "small", random = TRUE) |> level4("time/intercept/intercept", "sw", random = TRUE)
  f1 <- run_model(m1)
  near(f1$deviance, 9278.162, 1e-3); expect_equal(unname(f1$df), c(26, 26, 58, 618, 26, 26, 58))
  near(coef(f1), c(9.96690409, 0.49568040, 0.41822107, 0.31099777, 0.98010942, 0.08587297, -0.19146104), 1e-5)
  expect_output(print(f1), "Level-4")
})

test_that("HMLM (repeated measures with incomplete data) matches HLM's HMLM and HMLM2", {
  r <- function(k) read.csv(x(paste0("sim_hmlm_l", k, ".csv")))
  d <- hlm_data(r(1), r(2), id2 = "id"); ind <- paste0("ind", 1:5)
  base <- hlm_model(d, "y") |> level1(c("time", "time2")) |> level2("intercept", "female", random = TRUE) |> level2("time", "female", random = TRUE)
  fu <- run_model(level1_covariance(base, "unrestricted", ind))
  near(coef(fu), c(2.972076, 0.468159, 0.493338, -0.054550, 0.059806), 2e-6)
  near(sqrt(diag(vcov(fu))), c(0.073296, 0.100093, 0.030230, 0.043671, 0.009146), 2e-6)
  near(sqrt(diag(vcov(fu, robust = TRUE))), c(0.071557, 0.100599, 0.028554, 0.043905, 0.009152), 2e-6)
  expect_equal(unname(fu$df), c(598, 598, 598, 598, 599))
  near(fu$hmlm$u$Delta[c(1, 2, 5, 25)], c(1.30285, 1.00599, 0.45607, 3.92995), 1e-5)
  near(fu$hmlm$u_se$Delta[c(1, 2, 5, 25)], c(0.07921, 0.07195, 0.10028, 0.23759), 1e-5)
  near(fu$deviance, 7546.846363, 1e-4); expect_equal(fu$npar, 20)
  fh <- run_model(level1_covariance(base, "heterogeneous", ind))
  near(fh$hmlm$u$sig, c(0.21193, 0.34604, 0.50305, 0.42363, 0.74390), 1e-5)
  near(fh$hmlm$u_se$sig, c(0.044769, 0.031580, 0.039245, 0.048197, 0.089394), 1e-6)
  near(fh$hmlm$u$tau[c(1, 2, 4)], c(1.42632, 0.31227, 0.24590), 1e-5)
  near(coef(fh), c(2.969896, 0.471906, 0.489634, -0.055609, 0.058654), 2e-6)
  expect_equal(unname(fh$df), c(598, 598, 598, 598, 2576))
  near(c(fh$deviance, fh$hmlm_others$homogeneous$deviance, fh$hmlm_others$unrestricted$deviance), c(7615.317445, 7665.963721, 7546.846363), 1e-4)
  fl <- run_model(level1_covariance(base, "loglinear", ind, variance_predictors = "time", compare = FALSE))
  near(fl$hmlm$u$sig, c(-0.85013, 0.23424), 1e-5); near(fl$hmlm$u_se$sig, c(0.038078, 0.034756), 1e-6); near(fl$deviance, 7625.798022, 1e-4)
  fa <- run_model(level1_covariance(base, "ar1", ind, compare = FALSE))
  expect_lt(fa$deviance, 7590.503410)       # HLM's Fisher scoring stopped at 7590.503 (tau on the boundary)
  # HMLM2
  d3 <- hlm_data(r(1), r(2), r(3), id2 = "id", id3 = "schid")
  b3 <- hlm_model(d3, "y") |> level1(c("time", "time2")) |> level2("intercept", "female", random = TRUE) |> level2("time", "female", random = TRUE) |>
    level3("intercept", "intercept", "ses", random = TRUE) |> level3("time", "intercept", "ses", random = TRUE)
  f3 <- run_model(level1_covariance(b3, "heterogeneous", ind))
  near(coef(f3), c(3.036137, 0.390596, 0.408853, 0.519435, 0.130896, -0.093231, 0.057727), 2e-6)
  near(sqrt(diag(vcov(f3))), c(0.096570, 0.088481, 0.091600, 0.043009, 0.039888, 0.041285, 0.008200), 2e-6)
  expect_equal(unname(f3$df), c(38, 38, 598, 38, 38, 598, 2574))
  near(f3$hmlm$u$T3[c(1, 2, 4)], c(0.20274, 0.03783, 0.04115), 1e-5); near(f3$hmlm$u_se$T3[c(1, 2, 4)], c(0.06342, 0.02202, 0.01288), 1e-5)
  near(c(f3$deviance, f3$hmlm_others$homogeneous$deviance, f3$hmlm_others$unrestricted$deviance), c(7464.718772, 7518.620557, 7403.437289), 1e-4)
  expect_output(print(fh), "Model 2 vs model 3")
})

test_that("three-level cross-classified models match HCM3 (estimates, deviance, d.f.)", {
  r <- function(k) read.csv(x(paste0("sim_hcm3_", k, ".csv")))
  d <- hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "studid", col_id = "tid", clusters = r("clusters"), cluster_id = "schid")
  b2 <- hlm_model_crossed(d, "y") |> level1_crossed("year"); b3 <- hlm_model_crossed(d, "y") |> level1_crossed(c("year", "trt"))
  # HCM3 runs that converged; its EM stops on a small change in the likelihood, so estimates agree to about 1e-4
  s1 <- run_crossed(b2 |> level3_crossed("intercept", predictors = "sector", random = TRUE, predictors_random = "sector"))
  near(s1$deviance, 7287.490764, 1e-4); near(s1$gamma, c(604.840751, 5.741603, 21.619904), 1e-4)
  near(sqrt(diag(s1$vcov)), c(1.993873, 3.073663, 0.838470), 1e-4); expect_equal(unname(s1$df), c(10, 10, 179)); expect_equal(s1$npar, 9)
  f2 <- run_crossed(b2 |> level2_crossed("intercept", row_predictors = "female", row_predictors_random = "female") |>
                      level2_crossed("year", row_random = TRUE, col_random = FALSE) |> level3_crossed("intercept", random = TRUE))
  near(f2$deviance, 7279.905904, 1e-4); near(f2$gamma, c(606.211524, 2.168036, 21.597011), 1e-4); expect_equal(unname(f2$df), c(11, 59, 322))
  near(diag(f2$tau_col), c(29.51128, 6.52210), 0.01)
  vd <- run_crossed(b3 |> level2_crossed("intercept", row_predictors = "female", col_predictors = "exper") |> level2_crossed("year", row_random = TRUE, col_random = FALSE) |>
                      level3_crossed("intercept", random = TRUE) |> level3_crossed("intercept", "female", predictors = "sector") |> level3_crossed("year", predictors = "sector", random = TRUE))
  near(vd$deviance, 7255.115225, 1e-4); near(vd$gamma, c(602.183253, 0.877572, 2.560926, 0.332571, 19.921517, 5.230093, 3.149970), 2e-4)
  expect_equal(unname(vd$df), c(11, 165, 933, 165, 10, 10, 165)); expect_equal(vd$npar, 15)
  # cumulative Z-structure: column and cluster effects carry over to later years
  m2 <- run_crossed(b3 |> level2_crossed("year", row_random = TRUE, col_random = FALSE) |> level3_crossed("intercept", random = TRUE) |>
                      level3_crossed("year", random = TRUE), cumulative = TRUE)
  near(m2$deviance, 7345.368040, 1e-4); near(m2$gamma, c(604.981901, 21.193336, 4.436055), 5e-4); expect_equal(unname(m2$df), c(11, 11, 167))
  g2 <- run_crossed(b2 |> level2_crossed("intercept", row_predictors = "female", row_predictors_random = "female") |> level2_crossed("year", row_random = TRUE, col_random = TRUE) |>
                      level3_crossed("intercept", random = TRUE) |> level3_crossed("intercept", "female", predictors = "sector"))
  near(g2$deviance, 7275.299418, 1e-4); expect_equal(unname(g2$df), c(11, 59, 935, 35))
  expect_output(print(g2), "Three-level cross-classified")
})

test_that("HLM with cross-classified random effects matches HLMHCM", {
  r <- function(k) read.csv(x(paste0("sim_hlmhcm_", k, ".csv")))
  d <- hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "schid", col_id = "nid", level2 = r("l2"), id2 = "studid")
  b <- hlm_model_crossed(d, "math") |> level1_crossed("age8")
  h1 <- run_crossed(b |> level2_within("age8", random = TRUE) |> level2_crossed("age8", row_random = TRUE, col_random = TRUE))
  near(h1$deviance, 2680.218924, 5e-4); near(h1$gamma, c(2.253382, 0.899888), 2e-6); near(sqrt(diag(h1$vcov)), c(0.076139, 0.025511), 2e-6)
  near(c(h1$sigma2, h1$tau[1, 1], h1$omega[1, 1], h1$delta[2, 2]), c(0.15592, 0.25525, 0.09707, 0.00827), 1e-5)
  expect_equal(unname(h1$df), c(483, 483)); expect_equal(h1$npar, 12)
  h3 <- run_crossed(b |> level2_within("intercept", "black") |> level2_within("age8", "black", random = TRUE) |>
                      level2_crossed("intercept", row_predictors = "schpov", col_predictors = "disadv", col_predictors_random = "disadv") |>
                      level2_crossed("age8", col_predictors = "disadv", row_random = TRUE, col_random = FALSE))
  near(h3$deviance, 2654.263420, 5e-4)
  near(h3$gamma, c(2.299772, 0.201730, -0.068931, -0.279596, 0.921460, -0.035479, -0.088123), 1e-5)
  expect_equal(unname(h3$df), c(486, 28, 23, 486, 486, 315, 486)); expect_equal(h3$npar, 18)
  h4 <- run_crossed(b |> level2_within("intercept", c("female", "black")) |> level2_within("age8", random = TRUE) |>
                      level2_crossed("intercept", row_predictors = "schpov", row_predictors_random = "schpov") |>
                      level2_crossed("intercept", row_predictors = "schpov", col_predictors = "disadv", l2coef = "black"))
  near(h4$deviance, 2710.268234, 5e-4); expect_equal(unname(h4$df), c(506, 28, 506, 506, 28, 23, 506))
  h6 <- run_crossed(b |> level2_within("age8", random = TRUE) |> level2_crossed("intercept", row_predictors = "schpov", row_random = FALSE, col_random = TRUE) |>
                      level2_crossed("age8", row_random = TRUE, col_random = TRUE))
  near(h6$deviance, 2716.261691, 5e-4); expect_equal(unname(h6$df), c(508, 335, 508))
  expect_output(print(h6), "HLMHCM")
})

test_that("firc(compat = TRUE) gives HLM's own FIRC estimates", {
  # HLM2, FEMALE in the 123 mixed-sex schools, coded 0/1 and + 0.5 (HLM2 run to its
  # fixed point with stopval 1e-14, Nov 24, 2026)
  h1 <- read.csv(x("hsb1.csv")); pf <- tapply(h1$female, h1$id, mean); mixed <- names(pf)[pf > 0 & pf < 1]
  hm1 <- h1[h1$id %in% mixed, ]; hm1$femsh <- hm1$female + 0.5
  hm <- hlm_data(hm1, read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(hm, "mathach") |> level1("female") |> level2("female", random = TRUE) |> estimation(method = "ML") |> firc(compat = TRUE))
  near(c(f$tau2, f$sigma2, coef(f)), c(0.29093, 41.09251, -1.295804), 1e-5)
  near(f$deviance, 34831.761815, 5e-5)                                 # HLM2's printed deviance
  f0 <- run_model(hlm_model(hm, "mathach") |> level1("female") |> level2("female", random = TRUE) |> estimation(method = "ML") |> firc())
  near(f0$tau2, 0.32249, 1e-4)                                         # the maximum of the FIRC likelihood
  # HLM3, EG: school intercepts fixed, YEAR random at level 3 (HLM3's own runs, numit 20000, stopval 1e-10)
  l1 <- read.csv(x("eg1.csv.gz")); l1$yearc <- l1$year - mean(l1$year)
  eg <- hlm_data(l1, read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  run3 <- function(v) run_model(hlm_model(eg, "math") |> level1(v) |> level2("intercept", random = TRUE) |> level2(v, random = FALSE) |>
    level3(v, "intercept", "lowinc", "grand", random = TRUE) |> firc(compat = TRUE))
  a <- run3("year"); b <- run3("yearc")
  near(c(coef(a), a$tau3[1]), c(0.760977, -0.001538, 0.00911), 1e-5)
  near(c(coef(b), b$tau3[1]), c(0.760888, -0.001541, 0.00902), 1e-5)
})

test_that("firc(compat = TRUE) matches HLM3 with YEAR random at levels 2 and 3", {
  skip_if_not(nzchar(Sys.getenv("HLMSTEPS_SLOW")), "set HLMSTEPS_SLOW=1 to run (about 8 minutes)")
  # HLM3 on EG, firc:y, run to its fixed point (numit 100000, stopval 1e-16; Nov 24, 2026)
  l1 <- read.csv(x("eg1.csv.gz")); l1$yearc <- l1$year - mean(l1$year)
  eg <- hlm_data(l1, read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  run3 <- function(v) run_model(hlm_model(eg, "math") |> level1(v) |> level2("intercept", random = TRUE) |> level2(v, random = TRUE) |>
    level3(v, "intercept", "lowinc", "grand", random = TRUE) |> firc(compat = TRUE))
  a <- run3("year")
  near(c(coef(a), a$tau3[1], a$tau2[c(1, 2, 4)], a$sigma2), c(0.761573, -0.001550, 0.00871, 0.64050, 0.04688, 0.01133, 0.30153), 1e-5)
  near(a$deviance, 16363.124879, 5e-5)
  b <- run3("yearc")
  near(c(coef(b), b$tau3[1], b$tau2[c(1, 2, 4)], b$sigma2), c(0.761486, -0.001553, 0.00862, 0.67773, 0.05119, 0.01133, 0.30154), 1e-5)
  near(b$deviance, 16363.799734, 5e-5)
})

test_that("three-level AGQ backs off an unusable trial point (a coefficient random at level 3 only; slow)", {
  skip_on_cran()
  # EG, CNT (Poisson), YEAR random over schools only: the stage-1 search steps to a point where
  # a school's Newton system is singular; it used to stop with "system is exactly singular".
  # Reference: the HLMSteps app's built-in engine (Dec 3, 2026)
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "cnt") |> outcome_distribution("poisson") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = FALSE) |>
    level3("intercept", "intercept", "lowinc", center = "grand", random = TRUE) |> level3("year", "intercept", "lowinc", center = "grand", random = TRUE) |>
    estimation(method = "AGQ")
  f <- run_model(s)
  expect_true(f$converged)
  near(coef(f), c(0.683049, -0.005064, 0.312063, 0.000608), 2e-6); near(sqrt(diag(vcov(f))), c(0.022311, 0.000813, 0.007955, 0.000282), 2e-6)
  near(c(f$tau2, f$tau3), c(0.026837, 0.021276, -0.005600, -0.005600, 0.001553), 2e-6); near(deviance(f), 22476.4436, 2e-3)
})
