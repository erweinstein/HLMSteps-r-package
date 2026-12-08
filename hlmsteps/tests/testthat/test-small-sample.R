# Satterthwaite and Kenward-Roger d.f. (Dec 8, 2026). The reference values are lmerTest
# 3.2.1's (Satterthwaite) and pbkrtest 0.5.5's (Kenward-Roger) for the same models fitted
# by lme4 1.1-35 with tight tolerances, on the same centered design.

x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("Satterthwaite and Kenward-Roger d.f. agree with lmerTest and pbkrtest (HSB)", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", c("sector", "meanses"), random = TRUE) |>
    level2("ses", c("sector", "meanses"), random = TRUE)
  f <- run_model(s)
  sat <- small_sample(f, "Satterthwaite")
  expect_equal(sat$df, c(159.913462571491, 149.613196212444, 150.982862882051, 139.309659204926, 143.351400997685, 160.560857257081), tolerance = 2e-6)
  expect_equal(sat$se, unname(sqrt(diag(f$vcov))))
  kr <- small_sample(f, "Kenward-Roger")
  expect_equal(kr$se, c(0.198756794556963, 0.306296196341036, 0.369196181481691, 0.155519535496444, 0.24023085294601, 0.29946266063633), tolerance = 1e-6)
  expect_equal(kr$df, c(164.948285298715, 154.331280301467, 155.743104562476, 137.9948056074, 142.012512823012, 159.059779329232), tolerance = 1e-6)
  # the fit's own tables and F tests
  fs <- run_model(estimation(s, df = "Satterthwaite"))
  expect_equal(fixed_effects(fs)$df, sat$df)
  expect_equal(fixed_effects(fs, robust = TRUE)$df, fixed_effects(f, robust = TRUE)$df)
  h <- test_fixed(fs, c("01", "02", "11"))
  expect_equal(h$ftest$F, 118.6870545, tolerance = 1e-6); expect_equal(h$ftest$ddf, 152.3952238, tolerance = 2e-6)
  fk <- run_model(estimation(s, df = "Kenward-Roger"))
  expect_equal(fixed_effects(fk)$se, kr$se)
  h <- test_fixed(fk, c("01", "02", "11"))
  expect_equal(h$ftest$F, 117.8652118, tolerance = 1e-6); expect_equal(h$ftest$ddf, 173.3663453, tolerance = 1e-6)
  out <- capture.output(print(fk))
  expect_true(any(grepl("K-R", out))); expect_true(any(grepl("Kenward and Roger's \\(1997\\)", out)))
  expect_false(any(grepl("Tau is singular", out)))
  # full ML: Satterthwaite only
  fm <- run_model(estimation(s, "ML"))
  expect_equal(small_sample(fm, "Satterthwaite")$df, c(163.120575801923, 152.43322521123, 153.845597423776, 141.102855416004, 145.815716288072, 163.632669012388), tolerance = 2e-5)
  expect_error(small_sample(fm, "Kenward-Roger"), "REML fits")
  expect_error(run_model(estimation(s, "ML", df = "KR")), "REML fits")
  # back to HLM's d.f.
  expect_null(run_model(estimation(estimation(s, df = "Satterthwaite"), df = "HLM"))$small_sample)
  # the specification list carries the setting
  expect_equal(hlm_spec_to_list(estimation(s, df = "Satterthwaite"))$estimation$df, "Satterthwaite")
})

test_that("the observed information is the Hessian of the (restricted) log-likelihood", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE)
  for (meth in c("REML", "ML")) {
    f <- run_model(estimation(s, meth)); b <- f$build; idx <- split(seq_along(b$y), b$g2)
    dev <- function(th) {
      T <- matrix(c(th[2], th[3], th[3], th[4]), 2); XVX <- 0; XVy <- 0; ld <- 0; yVy <- 0
      for (r in idx) {
        Z <- b$Z2[r, , drop = FALSE]; R <- chol(diag(th[1], length(r)) + Z %*% T %*% t(Z))
        Xs <- backsolve(R, b$X[r, , drop = FALSE], transpose = TRUE); ys <- backsolve(R, b$y[r], transpose = TRUE)
        XVX <- XVX + crossprod(Xs); XVy <- XVy + crossprod(Xs, ys); yVy <- yVy + sum(ys^2); ld <- ld + 2 * sum(log(diag(R)))
      }
      ld + yVy - sum(solve(XVX, XVy) * XVy) + (if (meth == "REML") determinant(XVX)$modulus else 0)
    }
    th <- c(f$sigma2, f$tau2[1, 1], f$tau2[2, 1], f$tau2[2, 2]); h <- 1e-3 * abs(th)
    H <- matrix(0, 4, 4)
    for (i in 1:4) for (j in 1:4) {
      e <- function(a, b) { v <- th; v[i] <- v[i] + a * h[i]; v[j] <- v[j] + b * h[j]; dev(v) }
      H[i, j] <- (e(1, 1) - e(1, -1) - e(-1, 1) + e(-1, -1)) / (4 * h[i] * h[j]) / 2
    }
    expect_equal(unname(hlmsteps:::.ss_pieces(f)$info_obs), H, tolerance = 1e-5)
  }
})

test_that("three-level Kenward-Roger and Satterthwaite d.f. agree with pbkrtest and lmerTest (EG)", {
  skip_on_cran()
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", c("lowinc", "mobility"), "grand", random = TRUE) |> level3("year", "intercept", "lowinc", "grand", random = TRUE)
  f <- suppressMessages(run_model(estimation(s, "REML", df = "Kenward-Roger")))
  fe <- fixed_effects(f)
  expect_equal(fe$se, c(0.0414235092, 0.0017561562, 0.0035865124, 0.0143349165, 0.0005270507), tolerance = 3e-6)
  expect_equal(fe$df, c(54.82969, 53.54197, 48.62720, 55.97096, 55.36201), tolerance = 1e-6)
  expect_equal(small_sample(f, "Satterthwaite")$df, c(58.96444, 57.74168, 52.86153, 50.19117, 49.64033), tolerance = 1e-5)
})

test_that("small-sample d.f. refuse the models they don't cover", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  expect_error(estimation(s, df = "Welch"), "df must be")
  sf <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", random = TRUE) |> level2("ses", random = TRUE)
  expect_error(run_model(estimation(firc(sf), df = "Satterthwaite")), "small-sample degrees of freedom")
  expect_error(run_model(estimation(level1_variance(s, "female"), df = "Satterthwaite")), "small-sample degrees of freedom")
  sb <- hlm_model(d, "minority") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", random = TRUE)
  expect_error(run_model(estimation(sb, df = "Satterthwaite")), "small-sample degrees of freedom")
  # a singular tau: noted in the printout
  set.seed(3); h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv")); ids <- sample(unique(h2$id), 8)
  d8 <- hlm_data(h1[h1$id %in% ids, ], h2[h2$id %in% ids, ], id2 = "id")
  f8 <- run_model(estimation(hlm_model(d8, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |>
                               level2("ses", random = TRUE), df = "Kenward-Roger"))
  expect_true(any(grepl("Tau is singular", capture.output(print(f8)))))
  # Kenward-Roger on the boundary still agrees with pbkrtest (which uses the same parameters)
  expect_equal(fixed_effects(f8)$df, c(6.883743, 5.980195, 6.722643), tolerance = 2e-6)
})

test_that("CR2 robust standard errors, Satterthwaite d.f. and HTZ tests agree with clubSandwich", {
  # clubSandwich 0.7.1: coef_test(vcov = "CR2", test = "Satterthwaite") and
  # Wald_test(test = "HTZ") on the same model fitted by lme4
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", c("sector", "meanses"), random = TRUE) |>
    level2("ses", c("sector", "meanses"), random = TRUE)
  f <- run_model(estimation(s, robust = "CR2"))
  rb <- fixed_effects(f, robust = TRUE)
  expect_equal(rb$se, c(0.175147902006137, 0.311495727722186, 0.33919412010146, 0.148997636406997, 0.241092244669004, 0.338958960023049), tolerance = 1e-6)
  expect_equal(rb$df, c(83.4727617025033, 100.129230813979, 56.0286556527444, 76.1402142946862, 90.5402094519448, 56.5734410266936), tolerance = 1e-6)
  expect_equal(robust_cr2(f)$se, rb$se)
  # the model-based table is untouched
  expect_equal(fixed_effects(f)$se, unname(sqrt(diag(f$vcov))))
  h <- test_fixed(f, c("01", "02", "11"))
  expect_equal(h$htz$F, 138.463734511197, tolerance = 1e-6); expect_equal(h$htz$ddf, 91.4229260536398, tolerance = 1e-6)
  expect_equal(unname(h$se_robust), rb$se[c(2, 3, 5)])
  out <- capture.output(print(f))
  expect_true(any(grepl("Bias-reduced \\(CR2\\)", out)))
  expect_equal(hlm_spec_to_list(estimation(s, robust = "CR2"))$estimation$robust, "CR2")
  expect_null(run_model(estimation(estimation(s, robust = "CR2"), robust = "HLM"))$cr2)
  expect_error(estimation(s, robust = "HC3"), "robust must be")
  sb <- hlm_model(d, "minority") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", random = TRUE)
  expect_error(run_model(estimation(sb, robust = "CR2")), "CR2 robust standard errors are computed")
  # with one contrast, HTZ is the coefficient's t-test squared with its Satterthwaite d.f.
  h1 <- test_fixed(f, "11")
  expect_equal(h1$htz$F, (rb$t[5])^2, tolerance = 1e-10); expect_equal(h1$htz$ddf, rb$df[5], tolerance = 1e-10)
})

test_that("balanced one-way model: Kenward-Roger and CR2 d.f. are J - 1, CR2's SE that of the unit means", {
  set.seed(1); J <- 6; n <- 4
  d1 <- data.frame(id = rep(1:J, each = n), y = rep(rnorm(J), each = n) + rnorm(J * n)); d2 <- data.frame(id = 1:J, w = rnorm(J))
  f <- run_model(hlm_model(hlm_data(d1, d2, id2 = "id"), "y"))
  expect_equal(small_sample(f, "Kenward-Roger")$df, J - 1, tolerance = 1e-8)
  expect_equal(small_sample(f, "Satterthwaite")$df, J - 1, tolerance = 1e-5)
  cr <- robust_cr2(f)
  expect_equal(cr$df, J - 1, tolerance = 1e-8)
  expect_equal(cr$se, stats::sd(tapply(d1$y, d1$id, mean)) / sqrt(J), tolerance = 1e-6)
})
