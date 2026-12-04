# Reference values: HLM 8.2 (hlm2.exe) run to convergence (stopval 1e-10) on the same data.
# Generated from HLM output; see the package README for how they were produced.

radon <- hlm_data(read.csv(system.file("extdata", "radon1.csv", package = "hlmsteps")),
                  read.csv(system.file("extdata", "radon2.csv", package = "hlmsteps")), id2 = "county")
h1 <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
hsb <- hlm_data(h1, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")

near <- function(a, b, tol) expect_lt(max(abs(unname(a) - unname(b))), tol)
check <- function(f, r, tol_dev = 2e-4) {
  fe <- fixed_effects(f); rb <- fixed_effects(f, robust = TRUE); vc <- variance_components(f)
  near(deviance(f), r$deviance, tol_dev)
  expect_equal(f$npar, r$npar)
  near(fe$coefficient, r$coef, 2e-4)
  near(fe$se, r$se, 2e-4)
  expect_equal(fe$df, r$df)
  near(rb$se, r$robust, 2e-4)
  near(f$sigma2 / r$sigma2, 1, 2e-5)
  k <- seq_along(r$tau); near(vc$variance[k], r$tau, 2e-3 * max(1, max(r$tau)))
  expect_equal(vc$df[k], r$chidf); near(vc$chisq[k] / r$chisq, 1, 2e-5)
  near(f$unit_ols$reliability, r$rel, 1e-3)
}

test_that("r_A matches HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("intercept", "uranium") |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 2134.186198, npar = 2, coef = c(1.465763, 0.720268, -0.668245), se = c(0.037941, 0.091763, 0.068801), df = c(83, 83, 833), robust = c(0.035764, 0.08589, 0.078611), sigma2 = 0.57523, tau = c(0.02446), chidf = c(83), chisq = c(123.07715), rel = c(0.234)))
})
test_that("r_A_ml matches HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("intercept", "uranium") |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 2120.979015, npar = 5, coef = c(1.464266, 0.723199, -0.666445), se = c(0.037145, 0.089655, 0.068647), df = c(83, 83, 833), robust = c(0.035538, 0.085616, 0.078529), sigma2 = 0.57498, tau = c(0.02127), chidf = c(83), chisq = c(122.82808), rel = c(0.214)))
})
test_that("r_B matches HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("floor", random = TRUE) |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 2166.486727, npar = 4, coef = c(1.46277, -0.681099), se = c(0.053868, 0.087583), df = c(84, 84), robust = c(0.053484, 0.086664), sigma2 = 0.55675, tau = c(0.12158, 0.11807), chidf = c(59, 59), chisq = c(231.68957, 81.2238), rel = c(0.513, 0.232)))
})
test_that("r_B_ml matches HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("floor", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 2159.270912, npar = 6, coef = c(1.462436, -0.682459), se = c(0.053464, 0.086351), df = c(84, 84), robust = c(0.053464, 0.086352), sigma2 = 0.55702, tau = c(0.11852, 0.10776), chidf = c(59, 59), chisq = c(231.45726, 81.16374), rel = c(0.508, 0.218)))
})
test_that("r_C matches HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("floor", "uranium") |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 2172.591056, npar = 2, coef = c(1.463473, -0.702299, -0.089936), se = c(0.052099, 0.072805, 0.188525), df = c(84, 832, 832), robust = c(0.052642, 0.086974, 0.201634), sigma2 = 0.57048, tau = c(0.11134), chidf = c(84), chisq = c(282.56361), rel = c(0.527)))
})
test_that("r_C_ml matches HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("floor", "uranium") |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 2161.615046, npar = 5, coef = c(1.462929, -0.701529, -0.08608), se = c(0.051693, 0.072693, 0.188129), df = c(84, 832, 832), robust = c(0.052662, 0.086996, 0.201342), sigma2 = 0.5693, tau = c(0.10841), chidf = c(84), chisq = c(282.74495), rel = c(0.522)))
})
test_that("r_D matches HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("intercept", "uranium") |> level2("floor", "uranium", random = TRUE) |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 2124.741497, npar = 4, coef = c(1.468594, 0.808134, -0.670941, -0.419503), se = c(0.035241, 0.090601, 0.084426, 0.227151), df = c(83, 83, 83, 83), robust = c(0.033662, 0.093833, 0.084267, 0.234267), sigma2 = 0.56168, tau = c(0.01548, 0.0943), chidf = c(58, 58), chisq = c(86.99391, 77.48756), rel = c(0.17, 0.197)))
})
test_that("r_D_ml matches HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("intercept", "uranium") |> level2("floor", "uranium", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 2112.386073, npar = 8, coef = c(1.467897, 0.810095, -0.67252, -0.429698), se = c(0.03434, 0.088225, 0.081726, 0.219913), df = c(83, 83, 83, 83), robust = c(0.033219, 0.094827, 0.083446, 0.234613), sigma2 = 0.56231, tau = c(0.01294, 0.07487), chidf = c(58, 58), chisq = c(86.76226, 77.38134), rel = c(0.151, 0.166)))
})
test_that("h_c1 matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("ses", random = TRUE) |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 46712.396165, npar = 4, coef = c(12.636193, 2.193196), se = c(0.244504, 0.128255), df = c(159, 159), robust = c(0.243738, 0.127829), sigma2 = 36.70023, tau = c(8.68097, 0.69386), chidf = c(159, 159), chisq = c(1771.01168, 213.45703), rel = c(0.908, 0.264)))
})
test_that("h_c1_ml matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("ses", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 46709.140971, npar = 6, coef = c(12.636285, 2.193152), se = c(0.243728, 0.127848), df = c(159, 159), robust = c(0.243728, 0.127847), sigma2 = 36.70004, tau = c(8.62039, 0.67825), chidf = c(159, 159), chisq = c(1771.01681, 213.45812), rel = c(0.907, 0.259)))
})
test_that("h_c2 matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "grand") |> level2("ses", random = TRUE) |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 46638.560369, npar = 4, coef = c(12.665369, 2.393814), se = c(0.189844, 0.118123), df = c(159, 159), robust = c(0.189222, 0.117707), sigma2 = 36.83014, tau = c(4.8286, 0.413), chidf = c(159, 159), chisq = c(905.20729, 216.19905), rel = c(0.797, 0.177)))
})
test_that("h_c2_ml matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "grand") |> level2("ses", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 46634.631214, npar = 6, coef = c(12.665925, 2.394936), se = c(0.189098, 0.117688), df = c(159, 159), robust = c(0.189098, 0.117688), sigma2 = 36.83154, tau = c(4.78514, 0.39836), chidf = c(159, 159), chisq = c(905.1565, 216.22966), rel = c(0.796, 0.172)))
})
test_that("h_c3 matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "meanses", "grand") |> level2("ses", "meanses", "grand", random = TRUE) |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 46555.461754, npar = 4, coef = c(12.644344, 5.868755, 2.195999, 0.285108), se = c(0.149233, 0.361357, 0.128001, 0.318789), df = c(158, 158, 158, 158), robust = c(0.148335, 0.31977, 0.125292, 0.354055), sigma2 = 36.71593, tau = c(2.69299, 0.68038), chidf = c(158, 158), chisq = c(675.79037, 211.9674), rel = c(0.756, 0.26)))
})
test_that("h_c3_ml matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "meanses", "grand") |> level2("ses", "meanses", "grand", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 46550.532978, npar = 8, coef = c(12.644596, 5.868217, 2.195946, 0.286287), se = c(0.148269, 0.35902, 0.127195, 0.31687), df = c(158, 158, 158, 158), robust = c(0.148314, 0.319781, 0.125293, 0.354181), sigma2 = 36.71562, tau = c(2.64739, 0.64961), chidf = c(158, 158), chisq = c(675.78427, 211.96802), rel = c(0.753, 0.251)))
})
test_that("h_eb matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |> level2("ses", "sector", random = TRUE) |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 46636.764539, npar = 4, coef = c(11.393859, 2.807529, 2.802807, -1.341061), se = c(0.292755, 0.43917, 0.154984, 0.233801), df = c(158, 158, 158, 158), robust = c(0.29234, 0.435612, 0.15788, 0.230445), sigma2 = 36.70537, tau = c(6.73783, 0.26628), chidf = c(158, 158), chisq = c(1383.20403, 175.23887), rel = c(0.884, 0.123)))
})
test_that("h_eb_ml matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |> level2("ses", "sector", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 46632.043062, npar = 8, coef = c(11.393883, 2.807479, 2.802925, -1.341375), se = c(0.290897, 0.43634, 0.153895, 0.232218), df = c(158, 158, 158, 158), robust = c(0.292293, 0.435551, 0.157846, 0.230528), sigma2 = 36.70556, tau = c(6.64036, 0.23982), chidf = c(158, 158), chisq = c(1383.19666, 175.23776), rel = c(0.883, 0.112)))
})
test_that("h_4 matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1(c("female","ses"), "group") |> level2("intercept", c("sector","meanses"), c("none","grand")) |> level2("female", random = TRUE) |> level2("ses", "sector", random = TRUE) |> estimation(method = "REML", compat = TRUE))
  check(f, list(deviance = 46467.245774, npar = 7, coef = c(12.074187, 1.274246, 5.272529, -1.112832, 2.730515, -1.301432), se = c(0.198275, 0.304403, 0.366164, 0.188829, 0.153826, 0.231523), df = c(157, 157, 157, 159, 158, 158), robust = c(0.175677, 0.309222, 0.330754, 0.187518, 0.156494, 0.228344), sigma2 = 36.36197, tau = c(2.39727, 0.83036, 0.22485), chidf = c(120, 122, 121), chisq = c(393.53644, 149.11672, 130.95635), rel = c(0.729, 0.185, 0.105)))
})
test_that("h_4_ml matches HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1(c("female","ses"), "group") |> level2("intercept", c("sector","meanses"), c("none","grand")) |> level2("female", random = TRUE) |> level2("ses", "sector", random = TRUE) |> estimation(method = "ML", compat = TRUE))
  check(f, list(deviance = 46459.190517, npar = 13, coef = c(12.074351, 1.274206, 5.271528, -1.112981, 2.730078, -1.301576), se = c(0.196407, 0.301433, 0.362611, 0.187997, 0.15278, 0.230001), df = c(157, 157, 157, 159, 158, 158), robust = c(0.175545, 0.309105, 0.330752, 0.187532, 0.1565, 0.228457), sigma2 = 36.36173, tau = c(2.33501, 0.79482, 0.1998), chidf = c(120, 122, 121), chisq = c(393.53969, 149.11822, 130.96722), rel = c(0.724, 0.179, 0.094)))
})

test_that("Bernoulli AGQ matches HLM", {
  h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> estimation(method = "AGQ", compat = TRUE))
  fe <- fixed_effects(f)
  near(fe$coefficient, c(-0.449074, 0.714197), 2e-6)
  near(fe$se, c(0.055431, 0.040165), 2e-6)
  expect_equal(fe$df, c(159, 7024))
  near(unname(f$tau2[1, 1]), 0.36927, 1e-5)
  near(deviance(f), 22039.219207, 1e-4)
})

test_that("p-value helpers", {
  expect_equal(p_t(2, 10), 2 * pt(-2, 10))
  near(p_chisq(11.979091, 3, compat = TRUE), 0.007699, 1e-5)
})


test_that("Bernoulli PQL (HLM's default) matches HLM", {
  h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses"))
  near(fixed_effects(f)$coefficient, c(-0.438922, 0.702918), 2e-6)
  near(fixed_effects(f)$se, c(0.053949, 0.039431), 2e-6)
  near(fixed_effects(f, robust = TRUE)$se, c(0.054331, 0.039004), 2e-6)
  near(f$tau2[1, 1], 0.34810, 1e-5)
  vc <- variance_components(f); expect_equal(vc$df, 159); near(vc$chisq, 622.27445, 0.01)
  # population-average model: HLM's one-step estimator, identical to HLM
  pa <- f$population_average
  near(pa$gamma, c(-0.415905, 0.661819), 2e-6)
  near(sqrt(diag(pa$vcov)), c(0.053265, 0.037709), 2e-6)
  near(sqrt(diag(pa$vcov_robust)), c(0.049616, 0.036151), 2e-6)
})

test_that("diagonal tau matches HLM (diagonalizetau)", {
  for (m in c("REML", "ML")) {
    f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |>
                     level2("ses", "sector", random = TRUE) |> estimation(m, tau = "diagonal", compat = TRUE))
    ref <- if (m == "REML") list(dev = 46647.01119, tau = c(6.74519, 0.26856), se = c(0.292905, 0.439393, 0.15578, 0.23466))
           else list(dev = 46642.449613, tau = c(6.64780, 0.24296), se = c(0.291049, 0.436565, 0.154743, 0.233144))
    near(deviance(f), ref$dev, 2e-4); near(diag(f$tau2), ref$tau, 2e-4); near(fixed_effects(f)$se, ref$se, 2e-5)
  }
})

test_that("variance-component SEs (full ML) match HLM", {
  f <- run_model(hlm_model(radon, "radon") |> level1("floor") |> level2("floor", random = TRUE) |> estimation("ML"))
  near(f$se_tau$sigma2, 0.02784, 1e-5); near(f$se_tau$tau2[lower.tri(f$se_tau$tau2, TRUE)], c(0.03457, 0.04050, 0.07572), 1e-5)
})

test_that("guided mode builds the same model as the step functions", {
  answers <- list("mathach", "Normal (continuous)", c("ses"), "group-mean centered", "sector", "uncentered", TRUE,
                  "sector", "uncentered", TRUE, "REML (restricted maximum likelihood; HLM's default)")
  i <- 0; ask <- function(...) { i <<- i + 1; answers[[i]] }
  s <- suppressMessages(capture.output(g <- hlm_guide(hsb, ask)))
  ref <- hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |> level2("ses", "sector", random = TRUE)
  expect_equal(g$l2, ref$l2); expect_equal(g$l1, ref$l1)
  h <- h1; h$ord3 <- ifelse(h$mathach < 10, 0, ifelse(h$mathach < 17, 1, 2))
  d <- hlm_data(h, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  answers <- list("ord3", "Ordinal (ordered categories)", c("ses"), "uncentered", character(0), TRUE, character(0), FALSE)
  i <- 0
  s <- capture.output(g <- hlm_guide(d, ask))
  expect_equal(g$settings$family, "ordinal"); expect_equal(g$settings$categories, 3)
  expect_true(any(grepl("phi\\*_m", s)))
})

test_that("Poisson PQL and AGQ match HLM", {
  h1$cnt <- pmax(floor(h1$mathach / 5), 0)
  d <- hlm_data(h1, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  s <- hlm_model(d, "cnt") |> outcome_distribution("poisson") |> level1("ses", "group") |> level2("intercept", "sector")
  f <- run_model(s)
  near(fixed_effects(f)$coefficient, c(0.557130, 0.265136, 0.210130), 2e-6)
  near(fixed_effects(f)$se, c(0.029824, 0.044078, 0.012779), 2e-6)
  near(fixed_effects(f, TRUE)$se, c(0.032461, 0.043264, 0.013539), 2e-6)
  near(f$tau2[1, 1], 0.06466, 1e-5)
  f2 <- run_model(estimation(s, "AGQ", compat = TRUE, points = 15))
  near(fixed_effects(f2)$coefficient, c(0.550982, 0.267250, 0.210133), 2e-6)
  near(f2$tau2[1, 1], 0.06534, 1e-5)
  near(deviance(f2), 36768.148846, 1e-3)
})

test_that("heterogeneous level-1 variance matches HLM (heterol1var)", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |> level1_variance("female"))
  near(f$hetero$coef, c(3.67144, -0.11715), 1e-5); near(f$hetero$se, c(0.024639, 0.034013), 1e-6)
  near(f$hetero$chisq, 11.64391, 1e-4)
  near(fixed_effects(f)$coefficient, c(11.355876, 2.827268, 2.200537), 2e-6)
  near(fixed_effects(f)$se, c(0.290417, 0.435655, 0.108548), 2e-6)
  near(fixed_effects(f, TRUE)$se, c(0.291761, 0.435199, 0.129441), 2e-6)
  near(f$tau2[1, 1], 6.60940, 1e-4); near(variance_components(f)$chisq[1], 1369.33340, 1e-3)
})

test_that("level-1 residual file: OLS fitted values exact", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |> level2("ses", "sector", random = TRUE))
  r <- residuals_level1(f)
  expect_equal(r$L1RESID, r$MATHACH - r$FITVAL)
  expect_equal(nrow(r), 7185)
})

test_that("binomial (4 trials) PQL and AGQ match HLM", {
  h1$cnt <- pmax(floor(h1$mathach / 5), 0); h1$four <- 4
  d <- hlm_data(h1, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  s <- hlm_model(d, "cnt") |> outcome_distribution("binomial", trials = "four") |> level1("ses", "group") |> level2("intercept", "sector")
  f <- run_model(s)
  near(fixed_effects(f)$coefficient, c(-0.206461, 0.580326, 0.455471), 2e-6)
  near(fixed_effects(f)$se, c(0.061332, 0.092269, 0.018998), 2e-6)
  near(fixed_effects(f, TRUE)$se, c(0.060731, 0.092433, 0.026878), 2e-6)
  near(f$tau2[1, 1], 0.30880, 1e-5)
  f2 <- run_model(estimation(s, "AGQ", compat = TRUE, points = 15))
  near(fixed_effects(f2)$coefficient, c(-0.207971, 0.584037, 0.457892), 2e-6)
  near(deviance(f2), 50553.247467, 1e-3)
})

test_that("cross-classified model matches lme4 (REML and ML)", {
  skip_if_not_installed("lme4")
  set.seed(5)
  R <- 60; C <- 15; n <- 2000
  d <- data.frame(nb = sample(R, n, TRUE), sch = sample(C, n, TRUE)); d$x <- rnorm(n)
  dep <- rnorm(R); qual <- rnorm(C)
  d$y <- 1 + 0.5 * d$x - 0.3 * dep[d$nb] + 0.4 * qual[d$sch] + rnorm(R, sd = .5)[d$nb] + rnorm(C, sd = .7)[d$sch] +
    rnorm(C, sd = .2)[d$sch] * d$x + rnorm(n)
  rows <- data.frame(nb = 1:R, deprive = dep); cols <- data.frame(sch = 1:C, quality = qual)
  s <- hlm_model_crossed(hlm_data_crossed(d, rows, cols, "nb", "sch"), "y") |> level1_crossed("x") |>
    level2_crossed("intercept", "deprive", "quality") |> level2_crossed("x", col_random = TRUE)
  d2 <- merge(merge(d, rows), cols)
  for (meth in c("REML", "ML")) {
    f <- run_crossed(s, meth)
    m <- lme4::lmer(y ~ x + deprive + quality + (1 | nb) + (1 + x | sch), d2, REML = meth == "REML",
                    control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5)))
    near(f$deviance, -2 * as.numeric(stats::logLik(m)), 1e-3)
    near(f$gamma[c(1, 4, 2, 3)], lme4::fixef(m), 1e-4)
    near(f$sigma2, sigma(m)^2, 1e-4)
  }
})

test_that("cross-classified model matches HLM's HCM2 (full ML), including d.f.", {
  set.seed(5)
  R <- 60; C <- 15; n <- 2000
  d <- data.frame(nb = sample(R, n, TRUE), sch = sample(C, n, TRUE)); d$x <- rnorm(n)
  dep <- rnorm(R); qual <- rnorm(C)
  d$y <- 1 + 0.5 * d$x - 0.3 * dep[d$nb] + 0.4 * qual[d$sch] + rnorm(R, sd = .5)[d$nb] + rnorm(C, sd = .7)[d$sch] +
    rnorm(C, sd = .2)[d$sch] * d$x + rnorm(n)
  dd <- hlm_data_crossed(d, data.frame(nb = 1:R, deprive = dep), data.frame(sch = 1:C, quality = qual), "nb", "sch")
  f <- run_crossed(hlm_model_crossed(dd, "y") |> level1_crossed("x") |>
                     level2_crossed("intercept", "deprive", "quality") |> level2_crossed("x", "deprive", col_random = TRUE))
  near(f$deviance, 5964.731655, 1e-3)
  near(f$gamma, c(1.106798, -0.332961, 0.376425, 0.577947, 0.046412), 2e-6)
  near(sqrt(diag(f$vcov)), c(0.173490, 0.081078, 0.138022, 0.048391, 0.023139), 2e-6)
  expect_equal(unname(f$df), c(1910, 58, 12, 1910, 58))  # HCM2 batch/Windows mode (interactive mode printed 12, 1908, 12, 12, 1908)
  # HCM2's variance-component chi-squares (V5), d.f. = numbers of rows and columns
  near(f$chisq$row, 828.48518, 2e-3); near(f$chisq$col, c(681.86102, 59.12300), 2e-3)
  expect_equal(c(f$chisq$row_df, f$chisq$col_df), c(60, 15))
})

test_that("three-level PQL (Bernoulli and Poisson) matches HLM3", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "hi") |> outcome_distribution("bernoulli") |> level1("year") |> level3("intercept", "intercept", "lowinc", "grand")
  f <- run_model(s); fe <- fixed_effects(f)
  # HLM stops at a looser convergence criterion, hence tolerances of about 1e-4
  near(fe$coefficient, c(-1.592290, -0.023798, 1.533939), 2e-4)
  near(fe$se, c(0.099507, 0.003540, 0.036476), 1e-5)
  expect_equal(fe$df, c(58, 58, 5448))
  near(fixed_effects(f, TRUE)$se, c(0.092677, 0.002734, 0.051864), 1e-5)
  near(c(f$tau2, f$tau3), c(2.66764, 0.32499), 2e-3)
  vc <- variance_components(f)
  expect_equal(vc$df, c(1661, 58))
  near(vc$chisq, c(3687.83024, 180.42696), 0.3)
  s <- hlm_model(eg, "cnt") |> outcome_distribution("poisson") |> level1("year") |> level3("intercept", "intercept", "lowinc", "grand")
  f <- run_model(s); fe <- fixed_effects(f)
  near(fe$coefficient, c(0.700594, -0.004381, 0.307007), 5e-6)
  near(fe$se, c(0.018449, 0.000647, 0.005745), 5e-6)
  near(fixed_effects(f, TRUE)$se, c(0.023007, 0.000474, 0.008551), 2e-6)
  near(c(f$tau2, f$tau3), c(0.0270617, 0.0129058), 1e-5)
  near(variance_components(f)$chisq, c(2129.21451, 239.28552), 0.01)
  # population-average model (HLM3's one-step estimator); differences come from the unit-specific fit
  pa <- f$population_average
  near(pa$gamma, c(0.708973, -0.004370, 0.306880), 5e-6)
  near(sqrt(diag(pa$vcov)), c(0.018394, 0.000646, 0.005714), 2e-6)
  near(sqrt(diag(pa$vcov_robust)), c(0.022716, 0.000468, 0.008432), 2e-6)
})

test_that("Laplace-6 (Bernoulli) matches HLM's laplace6 option", {
  h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> estimation(method = "Laplace6", compat = TRUE))
  near(fixed_effects(f)$coefficient, c(-0.449084, 0.714195), 2e-6)
  near(f$tau2[1, 1], 0.36929, 1e-5)
  near(deviance(f), 22039.218804, 2e-4)
  # standard errors: inverse of the outer product of the units' scores
  near(fixed_effects(f)$se, c(0.055593, 0.040264), 2e-6); near(f$se_tau$tau2[1, 1], 0.04680, 1e-5)
  f <- run_model(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1(c("minority", "female")) |> estimation(method = "Laplace6", compat = TRUE))
  near(fixed_effects(f)$coefficient, c(0.057985, -1.038410, -0.433006), 1e-4)
  near(f$tau2[1, 1], 0.45778, 3e-5)
  near(deviance(f), 22135.286896, 2e-5)
  near(fixed_effects(f)$se, c(0.073537, 0.060804, 0.055178), 5e-6); near(f$se_tau$tau2[1, 1], 0.06097, 1e-5)
})

test_that("ordinal and multinomial outcomes (PQL) match HLM2", {
  h <- h1; h$ord3 <- ifelse(h$mathach < 10, 0, ifelse(h$mathach < 17, 1, 2))
  d <- hlm_data(h, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_model(d, "ord3") |> outcome_distribution("ordinal") |> level1("ses"))
  near(coef(f), c(-0.659454, -0.711643, 1.585366), 2e-6)
  near(sqrt(diag(vcov(f))), c(0.053712, 0.034385, 0.029248), 2e-6)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.055401, 0.037188, 0.032472), 2e-6)
  expect_equal(unname(f$df), c(159, 7023, 7023))
  near(f$tau2[1, 1], 0.34351, 1e-5)
  near(f$unit_ols$chisq, 764.38666, 0.01); near(f$unit_ols$reliability, 0.796, 5e-4)
  f <- run_model(hlm_model(d, "ord3") |> outcome_distribution("multinomial") |> level1("ses"))
  near(coef(f), c(0.147686, -0.973899, 0.178105, -0.407657), 2e-6)
  near(sqrt(diag(vcov(f))), c(0.073737, 0.049097, 0.045673, 0.044301), 2e-6)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.074156, 0.051780, 0.045833, 0.046809), 2e-6)
  expect_equal(unname(f$df), c(159, 6863, 159, 6863))
  near(f$tau2[c(1, 2, 4)], c(0.68476, 0.30346, 0.16761), 1e-5)
  near(f$unit_ols$chisq, c(675.17111, 324.23753), 0.01)
})

test_that("plausible values are combined by Rubin's rules, as in HLM2", {
  set.seed(11); h <- h1
  for (k in 1:3) h[[paste0("pv", k)]] <- h$mathach + rnorm(nrow(h), 0, 2.5)
  d <- hlm_data(h, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  s <- hlm_model(d, "pv1") |> level1("ses", "group") |> level2("intercept", "sector")
  f <- hlm_combine(s, c("pv1", "pv2", "pv3"))
  g <- sapply(f$fits, coef); W <- Reduce(`+`, lapply(f$fits, vcov)) / 3
  expect_equal(unname(coef(f)), unname(rowMeans(g)))
  expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(W) + (4 / 3) * apply(g, 1, var))))
  # d.f.: Rubin's nu, truncated, capped at a single fit's d.f. (HLM 8.2's averaging code)
  r <- (4 / 3) * apply(g, 1, var) / diag(W); nu <- as.integer(2 * (1 + 1 / r)^2)
  expect_equal(unname(f$df), unname(pmin(nu, f$fits[[1]]$df)))
  expect_output(print(f), "Fraction of missing information")
  # a model for the level-1 variance: its coefficients averaged, SEs by Rubin's rules
  fh <- hlm_combine(level1_variance(s, "female"), c("pv1", "pv2", "pv3"))
  A <- sapply(fh$fits, function(x) x$hetero$coef); Wa <- rowMeans(sapply(fh$fits, function(x) x$hetero$se^2))
  expect_equal(unname(fh$hetero$coef), unname(rowMeans(A)))
  expect_equal(unname(fh$hetero$se), unname(sqrt(Wa + (4 / 3) * apply(A, 1, var))))
  out <- capture.output(print(fh))
  expect_true(any(grepl("Model for level-1 variance", out)) && !any(grepl("Test of homogeneity", out)))
})

test_that("sampling weights follow HLM's normalization and model (to about 1e-4)", {
  set.seed(7); h <- h1; h$w1 <- runif(nrow(h), 0.5, 3)
  s2 <- read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")); s2$w2 <- runif(nrow(s2), 0.5, 4)
  d <- hlm_data(h, s2, id2 = "id")
  base <- hlm_model(d, "mathach") |> level1("ses") |> level2("intercept", "sector") |> level2("ses", random = TRUE) |> estimation("ML")
  # the level-1 weights alone are a precision weight: same as scaling the data
  f <- run_model(sampling_weights(base, "w1"))
  w <- h$w1 / mean(h$w1)
  expect_equal(f$build$weights$w1, w)
  # weights that are all equal still switch HLM2 to its weighted algorithm, with
  # sigma^2 = SS / (N - q) (HLM2 run with a constant weight: sigma^2 36.81326 against
  # 36.80270 unweighted)
  h$one <- 2; d1 <- hlm_data(h, s2, id2 = "id")
  b1 <- hlm_model(d1, "mathach") |> level1("ses") |> level2("intercept", "sector") |> level2("ses", random = TRUE) |> estimation("ML")
  fc <- run_model(sampling_weights(b1, "one")); f0 <- run_model(b1)
  near(fc$sigma2 / f0$sigma2, 36.81326 / 36.80270, 2e-5)
  near(coef(fc), c(11.474341, 2.537400, 2.387671), 3e-4)
  # both: the level-1 weight is multiplied by the level-2 weight before normalizing
  f2 <- run_model(sampling_weights(base, "w1", "w2"))
  ww <- h$w1 * s2$w2[match(h$id, s2$id)]
  expect_equal(f2$build$weights$w1, ww / mean(ww))
  expect_true(all(is.na(residuals(f2)$MDIST)))     # HLM2 leaves MDIST out of weighted runs
})

test_that("weighted runs agree with HLM2 (random test weights at level 1, 2 and both)", {
  h <- h1; h$w1 <- read.csv(system.file("extdata", "hsb_w1.csv", package = "hlmsteps"))$w1
  s2 <- read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  s2$w2 <- read.csv(system.file("extdata", "hsb_w2.csv", package = "hlmsteps"))$w2[match(s2$id, read.csv(system.file("extdata", "hsb_w2.csv", package = "hlmsteps"))$id)]
  d <- hlm_data(h, s2, id2 = "id")
  base <- hlm_model(d, "mathach") |> level1("ses") |> level2("intercept", "sector") |> level2("ses", random = TRUE) |> estimation("ML", compat = TRUE)
  ref <- list(list("w1", NULL, c(11.498251, 2.472513, 2.303019), c(.231780, .358357, .125847), 46596.063534, c(.767, .254)),
              list(NULL, "w2", c(11.521843, 2.469174, 2.407285), c(.235596, .389647, .119338), 46655.820631, c(.757, .175)),
              list("w1", "w2", c(11.594215, 2.337098, 2.263854), c(.255413, .429026, .135625), 46554.750924, c(.777, .241)))
  for (r in ref) {
    f <- run_model(sampling_weights(base, r[[1]], r[[2]]))
    near(coef(f), r[[3]], 2e-4)                         # HLM's EM stops early on the flat SES-slope variance
    near(sqrt(diag(vcov(f, robust = TRUE))), r[[4]], 2e-5)
    near(deviance(f), r[[5]], 5e-5)
    near(f$unit_ols$reliability, r[[6]], 1e-3)
  }
})

test_that("weighted runs use sigma^2 = SS / (N - q), exact on random-intercept models", {
  h <- h1; h$w1 <- read.csv(system.file("extdata", "hsb_w1.csv", package = "hlmsteps"))$w1
  s2 <- read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  ww <- read.csv(system.file("extdata", "hsb_w2.csv", package = "hlmsteps")); s2$w2 <- ww$w2[match(s2$id, ww$id)]
  d <- hlm_data(h, s2, id2 = "id")
  m <- hlm_model(d, "mathach") |> level1("ses") |> level2("intercept", "sector") |> estimation("ML", compat = TRUE)
  f1 <- run_model(sampling_weights(m, "w1")); f2 <- run_model(sampling_weights(m, NULL, "w2"))
  near(coef(f1), c(11.693654, 2.113135, 2.288196), 1e-5); near(f1$sigma2, 37.03395, 1e-5); near(f1$tau2[1], 3.78404, 1e-5)
  near(deviance(f1), 46609.143687, 1e-5)
  near(coef(f2), c(11.750626, 2.062124, 2.386233), 1e-5); near(f2$sigma2, 37.08155, 1e-5); near(f2$tau2[1], 3.34257, 1e-5)
  near(deviance(f2), 46644.160144, 1e-5)
  # REML requested: HLM2's weighted runs are full ML whatever mlf says
  expect_equal(run_model(sampling_weights(estimation(m, "REML", compat = TRUE), "w1"))$method, "ML")
})

test_that("multinomial models with different level-2 equations per category match HLM2", {
  h <- h1; h$ord3 <- ifelse(h$mathach < 10, 0, ifelse(h$mathach < 17, 1, 2))
  d <- hlm_data(h, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  s <- hlm_model(d, "ord3") |> outcome_distribution("multinomial") |> level1("ses") |> level2("intercept", "sector", category = 0)
  f <- run_model(s)
  near(coef(f), c(0.403953, -0.588576, -0.971007, 0.164236, -0.417018), 2e-6)
  near(sqrt(diag(vcov(f))), c(0.076713, 0.087742, 0.048873, 0.045673, 0.044386), 2e-6)
  expect_equal(unname(f$df), c(158, 158, 6863, 159, 6863))
  near(f$tau2[c(1, 2, 4)], c(0.53872, 0.27479, 0.16651), 1e-5)
  near(f$unit_ols$chisq, c(578.60502, 322.11810), 0.01)
  expect_output(print(s), "Category 1:")
})

test_that("level-2 residual file: CHIPCT and the dispersion columns match HLM", {
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |> level2("ses", "sector", random = TRUE))
  r <- residuals(f, compat = TRUE)
  # HLM 8.2 (res_tight.dta), schools 1224, 1288, 1296
  near(r$LNTOTVAR[1:3], c(2.518846, 2.739267, 2.239824), 1e-6)
  near(r$OLSRSVAR[1:3], c(2.016434, 1.920155, 1.679892), 1e-6)
  near(r$MDRSVAR[1:3], c(2.510861, 2.729456, 2.244138), 2e-5)
  near(r$CHIPCT[1:3], c(0.2937500, 0.6293897, 2.6445314), 1e-6)
  # HLM's CHIPCT: AS 91 starting value; for 2 d.f. it is 2p below p = 0.2 and exact in the far tail
  near(hlmsteps:::.chipct(c(0.5 / 160, 159.5 / 160), 2), c(0.00625, 11.53664), 1e-5)
})

test_that("level-2 residual file matches the HLM manual's example (Figure 2.25 statistics)", {
  # HLM Guide section 2.5.4: math on group-centered SES, intercept and slope random, SECTOR and MEANSES
  f <- run_model(hlm_model(hsb, "mathach") |> level1("ses", "group") |>
    level2("intercept", c("sector", "meanses")) |> level2("ses", c("sector", "meanses"), random = TRUE))
  r <- residuals(f)
  sm <- function(v) c(min(v), max(v), mean(v), stats::sd(v))
  near(sm(r$LNTOTVAR), c(1.265, 2.138, 1.82057, 0.150434), 6e-4)
  near(sm(r$MDRSVAR), c(1.314, 2.072, 1.79039, 0.134968), 6e-4)
  near(sm(r$OLSRSVAR[!is.na(r$OLSRSVAR)]), c(1.272, 2.087, 1.78983, 0.137449), 6e-4)
  near(sm(r$CHIPCT), c(0.006, 11.537, 1.99115, 1.967047), 6e-4)
  # HLM 8.2 on the same model: no centering at the unit mean
  rc <- residuals(f, compat = TRUE)
  near(c(mean(rc$LNTOTVAR), mean(rc$MDRSVAR)), c(2.64145, 2.63492), 1e-4)
})

test_that("three-level ordinal PQL matches HLM3", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  e1 <- read.csv(x("eg1.csv.gz")); e1$ord <- ifelse(e1$math < -1.286, 0, ifelse(e1$math < 0.128, 1, 2))
  eg <- hlm_data(e1, read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "ord") |> outcome_distribution("ordinal", categories = 3) |> level1("year") |>
    level2("intercept", random = TRUE) |> level2("year", random = FALSE) |>
    level3("intercept", "intercept", "lowinc", center = "grand") |> level3("year", "intercept", random = FALSE)
  f <- run_model(s)
  # HLM3 8.2 (stopmacro 1e-8, 16 iterations)
  near(coef(f), c(-1.145482, 0.026280, -1.812522, 3.439543), 1e-4)
  near(sqrt(diag(vcov(f))), c(0.110778, 0.003991, 0.032426, 0.063938), 1e-5)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.108722, 0.003063, 0.053023, 0.054163), 1e-5)
  expect_equal(unname(f$df), c(58, 58, 5447, 5447))
  near(f$tau2, 3.89783, 5e-4); near(f$tau3, 0.44593, 1e-4)
  near(f$unit_ols$chisq, 6042.90349, 0.1); near(f$unit_ols$chisq3, 210.12719, 0.02)
  expect_equal(unname(c(f$unit_ols$chisq_df, f$unit_ols$chisq_df3)), c(1661, 58))
})

test_that("population-average estimates follow HLM's one-step rule (Poisson, binomial, two random effects, HLM3)", {
  h <- h1; h$hiach <- as.numeric(h$mathach >= 15); h$cnt <- pmax(floor(h$mathach / 5), 0); h$four <- 4
  d <- hlm_data(h, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  pa <- function(s) { p <- run_model(s)$population_average; list(g = p$gamma, se = sqrt(diag(p$vcov)), rob = sqrt(diag(p$vcov_robust))) }
  # Poisson (HLM: ppql)
  p <- pa(hlm_model(d, "cnt") |> outcome_distribution("poisson") |> level1("ses", "group") |> level2("intercept", "sector"))
  near(p$g, c(0.585936, 0.257014, 0.210146), 2e-6); near(p$se, c(0.029688, 0.043918, 0.012592), 2e-6)
  near(p$rob, c(0.029910, 0.039789, 0.013146), 2e-6)
  # binomial with 4 trials (HLM: bpql)
  p <- pa(hlm_model(d, "cnt") |> outcome_distribution("binomial", trials = "four") |> level1("ses", "group") |> level2("intercept", "sector"))
  near(p$g, c(-0.189930, 0.541936, 0.429865), 2e-6); near(p$se, c(0.061135, 0.091991, 0.018559), 2e-6)
  near(p$rob, c(0.056363, 0.086431, 0.026631), 2e-6)
  # Bernoulli with a random intercept and slope: exponent -q/2 = -1. hlmsteps' unit-specific
  # fit is about 1e-4 from HLM's here, so the tolerance is looser.
  p <- pa(hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses", "group") |>
            level2("intercept", "sector") |> level2("ses", random = TRUE))
  near(p$g, c(-0.785725, 0.853400, 0.585697), 3e-4); near(p$se, c(0.083886, 0.122308, 0.040452), 2e-5)
})

test_that("the homogeneity test of a known-variance model is HLM2's (homvar:y, Dec 4)", {
  # HLM 8.2 on HSB with V = 2 + 3 FEMALE: chi-square 469.05375, 159 d.f., deviance 104572.858892
  h <- h1; h$vk <- 2 + 3 * h$female
  d <- hlm_data(h, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector") |>
                   known_variance("vk") |> estimation(compat = TRUE))
  ht <- homogeneity_test(f)
  expect_lt(abs(ht$chisq - 469.05375), 2e-4); expect_equal(ht$df, 159)
  expect_lt(abs(deviance(f, compat = TRUE) - 104572.858892), 1e-3)
})

test_that("hlm_combine() averages fits without robust SEs and ordinal fits (Dec 4)", {
  set.seed(12); h <- h1
  h$hi1 <- as.integer(h$mathach > 13); h$hi2 <- ifelse(runif(nrow(h)) < 0.9, h$hi1, 1 - h$hi1)
  h$o1 <- cut(h$mathach, c(-Inf, 9, 16, Inf), labels = FALSE) - 1; h$o2 <- ifelse(runif(nrow(h)) < 0.9, h$o1, sample(0:2, nrow(h), TRUE))
  d <- hlm_data(h, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  s <- hlm_model(d, "hi1") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", "sector") |> estimation("Laplace")
  f <- hlm_combine(s, c("hi1", "hi2"))
  expect_null(f$vcov_robust); expect_null(f$df_robust)
  g <- sapply(f$fits, coef); expect_equal(unname(coef(f)), unname(rowMeans(g)))
  expect_output(print(f), "Fraction of missing information")
  so <- hlm_model(d, "o1") |> outcome_distribution("ordinal", categories = 3) |> level1("ses", "group") |> level2("intercept", "sector")
  fo <- hlm_combine(so, c("o1", "o2"))
  expect_s3_class(fo, "hlm_cat_fit")
  go <- sapply(fo$fits, coef); W <- Reduce(`+`, lapply(fo$fits, vcov)) / 2
  expect_equal(unname(sqrt(diag(vcov(fo)))), unname(sqrt(diag(W) + 1.5 * apply(go, 1, var))))
  out <- capture.output(print(fo))
  expect_true(any(grepl("averaged results", out)) && !any(grepl("PQL gives no deviance", out)))
})

test_that("a level-1 variance model with sampling weights: weighted ML, and HLM2's estimates with compat", {
  # HLM 8.2 run to convergence (microit:3000, stopmicro:1e-8, macroit:300, stopmacro:1e-7) on HSB
  # with the package's test weights at both levels, log(sigma^2) on FEMALE, SES group-centered
  # (Dec 4, 2026); with its defaults (microit:20, stopmacro:1e-4) HLM stops well short of this
  h <- h1; h$w1 <- read.csv(system.file("extdata", "hsb_w1.csv", package = "hlmsteps"))$w1
  s2 <- read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  ww <- read.csv(system.file("extdata", "hsb_w2.csv", package = "hlmsteps")); s2$w2 <- ww$w2[match(s2$id, ww$id)]
  d <- hlm_data(h, s2, id2 = "id")
  m <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |>
    level2("ses", "sector", random = TRUE) |> sampling_weights("w1", "w2") |> level1_variance("female")
  f <- run_model(m |> estimation("ML", compat = TRUE))
  near(f$hetero$coef, c(3.67714, -0.11816), 1e-5)
  near(c(f$tau2)[c(1, 2, 4)], c(6.95503, 0.68493, 0.44295), 1e-5)
  near(coef(f), c(11.428144, 2.753448, 2.676291, -1.299438), 2e-6)
  near(sqrt(diag(vcov(f, robust = TRUE))), c(0.318843, 0.509235, 0.183797, 0.266287), 2e-6)
  near(deviance(f), 46582.350781, 1e-4)
  near(f$unit_ols$chisq, c(1435.02556, 194.15720), 1e-4)
  # (HLM's SEs of alpha are 0.024770 and 0.034107: its rule with level-2 weights isn't known;
  # these are the expected information's of the weighted model)
  near(f$hetero$se, c(0.024770, 0.034107), 5e-5)
  # by default: ML on the weighted data, a lower deviance than HLM's estimates give
  f0 <- run_model(m |> estimation("ML"))
  expect_lt(f0$deviance, f$deviance - 1)
  expect_gt(abs(f0$hetero$coef[1] - 3.67714), 0.02)
})
