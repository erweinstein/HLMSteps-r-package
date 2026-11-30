# Residual files of weighted and FIRC PQL runs, against HLM2's own Stata files
# (HSB, simulated counts and HIACH = MATHACH >= 15, the package's random weights;
# Nov 28, 2026)
x <- function(f) system.file("extdata", f, package = "hlmsteps")
h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
h1$hiach <- as.integer(h1$mathach >= 15)
set.seed(3); h1$cnt <- rpois(nrow(h1), exp(0.5 + 0.3 * h1$ses))
h1$w1 <- read.csv(x("hsb_w1.csv"))$w1
h2 <- merge(h2, read.csv(x("hsb_w2.csv")), by = "id", sort = FALSE); h2 <- h2[match(unique(h1$id), h2$id), ]
hw <- hlm_data(h1, h2, id2 = "id")

test_that("weighted Poisson (PQL) residual files match HLM2", {
  s <- hlm_model(hw, "cnt") |> outcome_distribution("poisson") |> level1("ses", "group") |>
    level2("intercept", "sector", random = TRUE) |> level2("ses", "sector", random = TRUE) |> sampling_weights("w1", "w2")
  f <- run_model(s); r1 <- residuals_level1(f); r2 <- residuals(f)
  i <- c(1, 2000, 7185)
  expect_equal(r1$L1RESID[i], c(-1, 2.102727268, -1), tolerance = 1e-5)
  expect_equal(r1$FITVAL[i], c(0.02360787462, 0.47715642375, 0.65684748519), tolerance = 1e-5)
  expect_equal(r1$OLS_FITVAL[i], c(-0.0958155141, 0.4423055442, 0.5718736032), tolerance = 1e-5)
  j <- c(1, 80, 160)
  expect_true(all(is.na(r2$CHIPCT)) && all(is.na(r2$MDIST)) && all(is.na(r2$OLINTRCPT1)))
  expect_equal(r2$EBINTRCPT1[j], c(-0.1482393110, 0.2037550996, 0.0829208708), tolerance = 1e-5)
  expect_equal(r2$EBSES[j], c(-0.016048467701, -0.002265053232, 0.003072523958), tolerance = 1e-4)
  expect_equal(r2$ECINTRCPT1[j], c(0.3314981325, 0.7357298603, 0.6148956314), tolerance = 1e-5)
  expect_equal(r2$PV10[j], c(-0.0002498633060, -0.0001969737576, -0.0002814894851), tolerance = 1e-4)
  expect_equal(r2$PV11[j], c(0.005961172932, 0.005952451900, 0.005604436465), tolerance = 1e-5)
  expect_false(any(c("LNTOTVAR", "PVC00") %in% names(r2)))
})

test_that("FIRC Bernoulli (PQL, HLM's iterations) level-2 file matches HLM2", {
  s <- firc(compat = TRUE, spec = hlm_model(hw, "hiach") |> outcome_distribution("bernoulli") |> level1("female", "grand") |> level2("female", random = TRUE))
  r <- residuals(run_model(s))
  j <- c(1, 4, 41, 100)
  expect_equal(r$EBINTRCPT1[j], c(-0.8362925807, 0.1954074166, 0.1990758915, -0.6198833831), tolerance = 1e-6)
  expect_equal(r$EBFEMALE[j[-2]], c(-7.098765040e-02, 3.475085016e-02, 1.822640698e-02), tolerance = 1e-6)
  expect_equal(r$OLFEMALE[j], c(-0.5778071765, NA, 2.5540261295, 0.1207146407), tolerance = 1e-6)
  expect_equal(r$PV10[j], c(-0.001179571107, 0.030772425194, -0.026175848457, 0.001860527443), tolerance = 1e-6)
  # MDIST missing where T - PV isn't positive definite (single-sex schools, and one
  # with a single boy); those units take the lowest ranks for CHIPCT
  expect_equal(r$MDIST[j], c(1.2003122840, NA, NA, 0.3779720936), tolerance = 1e-6)
  expect_equal(r$CHIPCT[j], c(1.890765926, NA, NA, 1.030699947), tolerance = 1e-6)
  expect_equal(sum(is.na(r$MDIST)), 38)
})

test_that("FIRC Bernoulli (PQL) level-1 file: HLM2's FITVAL for units without sufficient data (compat = TRUE)", {
  # HLM2 (Nov 29, 2026; hiach on female grand-mean centered, no weights): for the 37
  # single-sex schools FITVAL = eb0 + x (gamma + eb0), the intercept's EB in place of the
  # slope's, and L1RESID = the working variate minus that FITVAL; elsewhere the usual file
  d <- hlm_data(h1[, c("id", "female", "hiach")], h2[, c("id", "sector")], id2 = "id")
  f <- run_model(firc(compat = TRUE, spec = hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("female", "grand") |> level2("female", random = TRUE)))
  i <- c(1, 121, 7185)          # a mixed school; school 4 (girls only); the last record (also a single-sex school)
  a <- residuals_level1(f, compat = TRUE)
  expect_equal(a$FITVAL[i], c(-1.057426177601, 0.302254092661, 0.238337255004), tolerance = 1e-6)
  expect_equal(a$L1RESID[i], c(-1.34734867460, -2.39678898455, 1.76667124576), tolerance = 1e-6)
  # by default (and in the app) the values consistent with the EB columns
  b <- residuals_level1(f)
  expect_equal(b$FITVAL[1], a$FITVAL[1], tolerance = 1e-10)
  expect_equal(b$FITVAL[121], 0.4054651, tolerance = 1e-6)
})

test_that("HCM2 Bernoulli (PQL) residual files match HCM2", {
  r <- function(k) read.csv(x(paste0("sim_hcm2_", k, ".csv")))
  d <- hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "nb", col_id = "sch")
  m <- list(outcome = "yb", distribution = list(family = "bernoulli"), level1 = list(list(var = "x", center = "none")),
            equations = list(list(coef = "intercept", col = list("quality"), row_random = TRUE, col_random = TRUE), list(coef = "x")))
  f <- run_crossed(crossed_spec_from_list(m, d))
  rw <- residuals(f, "row"); cl <- residuals(f, "col"); l1 <- residuals(f, "level1")
  expect_equal(rw$EB0[c(1, 60)], c(-0.06376018895, -0.43985494797), tolerance = 1e-6)
  expect_equal(rw$PV00[c(1, 60)], c(0.09314427743, 0.10163318951), tolerance = 1e-6)
  expect_equal(cl$EB0[c(1, 15)], c(0.09589752992, -0.14280005525), tolerance = 1e-5)
  expect_equal(cl$PV00[c(1, 15)], c(0.01428502548, 0.01358300874), tolerance = 1e-6)
  expect_equal(l1$FITVAL[c(1, 2000)], c(-0.06346389522, -0.21721377312), tolerance = 1e-5)
  # the working residual (y - mu)/v(mu)
  expect_equal(l1$L1RESID[c(1, 2000)], c(2.065521015, -1.804757915), tolerance = 1e-5)
})

test_that("HLM2 under full ML: PV without the fixed-effects term, and no PVC columns", {
  # HSB, MATHACH on group-centered SES, intercept and slope random, SECTOR in both; full ML.
  # HLM 8.2 (numit 20000, stopval 1e-10; Nov 29, 2026): its level-2 file's PV columns leave
  # out the term for the fixed effects (SSI's FAQ "Calculating posterior variances": the
  # term is there only under REML), and it writes no PVC columns
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE) |>
    level2("ses", "sector", random = TRUE) |> estimation(method = "ML")
  r <- residuals(run_model(s))
  i <- match(c(1224, 5404, 9586), r$L2ID)
  expect_equal(r$PV00[i], c(0.6931730727, 0.5838849471, 0.5646338101), tolerance = 1e-4)
  expect_equal(r$PV10[i], c(0.1042747762, 0.0885362588, 0.0845187943), tolerance = 1e-3)
  expect_equal(r$PV11[i], c(0.0906121600, 0.0889496887, 0.0872072154), tolerance = 1e-3)
  expect_equal(r$MDIST[i], c(0.3812820845, 0.2682232886, 0.0675547148), tolerance = 1e-3)
  expect_false("PVC00" %in% names(r))
})

test_that("HLM2's test of homogeneity of the level-1 variance", {
  # HLM 8.2 with homvar:y (Nov 29, 2026): HSB 245.76576 on 159 d.f.; radon 63.83435 on 56 d.f.
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "sector", random = TRUE) |>
    level2("ses", "sector", random = TRUE)
  h <- homogeneity_test(run_model(s))
  expect_equal(h$chisq, 245.76576, tolerance = 1e-6); expect_equal(h$df, 159)
  r <- hlm_data(read.csv(x("radon1.csv")), read.csv(x("radon2.csv")), id2 = "county")
  f <- run_model(hlm_model(r, "radon") |> level1("floor") |> level2("intercept", "uranium", random = TRUE) |> level2("floor", random = TRUE))
  h <- homogeneity_test(f)
  expect_equal(h$chisq, 63.83435, tolerance = 1e-5); expect_equal(h$df, 56)
  rr <- residuals(f)
  # MDIST and CHIPCT are missing for the 11 counties with n_j <= 2, which take the lowest
  # CHIPCT ranks (HLM 8.2's file, Nov 29)
  expect_equal(sum(is.na(rr$MDIST)), 11); expect_true(all(rr$NJ[is.na(rr$MDIST)] <= 2))
  expect_equal(min(rr$CHIPCT, na.rm = TRUE), 0.2705882353, tolerance = 1e-8)
  expect_equal(rr$MDIST[match(c(1, 21, 68), rr$L2ID)], c(0.90112445, 0.31261883, 0.28095691), tolerance = 1e-3)
})
