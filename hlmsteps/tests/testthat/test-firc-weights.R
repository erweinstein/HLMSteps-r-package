# Weighted FIRC (two-level linear) against HLM2 8.2 under Wine: HSB with the package's
# random level-1 and level-2 weights, FEMALE fixed and SES random (Dec 3, 2026). Also the
# weighted level-1 file's OLS_FITVAL of an ordinary (non-FIRC) weighted run.
x <- function(f) system.file("extdata", f, package = "hlmsteps")
h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
h1$w1 <- read.csv(x("hsb_w1.csv"))$w1
h2 <- merge(h2, read.csv(x("hsb_w2.csv")), by = "id", sort = FALSE); h2 <- h2[match(unique(h1$id), h2$id), ]
hw <- hlm_data(h1, h2, id2 = "id")
base <- function() hlm_model(hw, "mathach") |> level1("ses", "group") |> level1("female")

test_that("weighted FIRC (HLM's iterations) matches HLM2's estimates, deviance and files", {
  s <- base() |> level2("intercept", random = TRUE) |> level2("ses", "sector", random = TRUE) |>
    level2("female", "sector") |> firc(compat = TRUE) |> sampling_weights("w1", "w2")
  f <- run_model(s)
  expect_equal(f$sigma2, 35.85729, tolerance = 1e-6)
  expect_equal(f$tau2[1, 1], 0.49699, tolerance = 2e-4)
  expect_equal(as.numeric(deviance(f, compat = TRUE)), 46053.159844, tolerance = 1e-9)
  r2 <- residuals(f); j <- c(1, 2, 160)
  expect_true(all(is.na(r2$CHIPCT)) && all(is.na(r2$MDIST)) && all(is.na(r2$OLINTRCPT1)) && all(is.na(r2$LNTOTVAR)))
  expect_equal(r2$EBINTRCPT1[j], c(10.99713630, 16.90590225, 12.32137329), tolerance = 1e-6)
  expect_equal(r2$FVFEMALE[j], c(-1.2737745024, -1.2737745024, -0.9767109471), tolerance = 1e-5)
  expect_equal(r2$ECFEMALE, r2$FVFEMALE)
  expect_equal(r2$ECSES[j], c(2.572370991, 2.639313196, 1.304452884), tolerance = 1e-4)
  # PV columns numbered by the coefficients' places in HLM's (the data's) order: FEMALE, then SES
  expect_equal(r2$PV00[j], c(0.8786960358, 1.3212963267, 0.5825041218), tolerance = 1e-5)
  expect_equal(r2$PV20[j], c(-0.007415255250, -0.009722731895, -0.010135025243), tolerance = 1e-3)
  expect_equal(r2$PV22[j], c(0.4069535411, 0.4339821960, 0.3951206141), tolerance = 5e-4)
  r1 <- residuals_level1(f, compat = TRUE); i <- c(1, 2, 7185)
  expect_equal(r1$MATHACH[i], c(5.876, 19.708, 22.733))
  expect_equal(r1$FITVAL[i], c(6.910173095, 9.328201827, 11.567524798), tolerance = 1e-5)
  expect_equal(r1$OLS_FITVAL[i], c(6.943676648, 9.309471694, 11.718818172), tolerance = 1e-6)
  # the data's own scale (the default): u = u*/sqrt(w2), the same outcome column
  r1d <- residuals_level1(f, compat = FALSE)
  expect_equal(r1d$MATHACH, r1$MATHACH); expect_equal(r1d$L1RESID, r1d$MATHACH - r1d$FITVAL)
})

test_that("weighted level-1 file's OLS_FITVAL follows HLM2's rule (non-FIRC)", {
  s <- base() |> level2("intercept", "sector", random = TRUE) |> level2("ses", "sector", random = TRUE) |>
    level2("female", "sector") |> sampling_weights("w1", "w2") |> estimation(compat = TRUE)
  f <- run_model(s); r1 <- residuals_level1(f); i <- c(1, 2, 7185)
  expect_equal(r1$FITVAL[i], c(6.742686128, 9.049681970, 14.825204777), tolerance = 1e-5)
  expect_equal(r1$OLS_FITVAL[i], c(6.940840437, 9.307215453, 11.718818172), tolerance = 1e-6)
  expect_true(all(c("PV00", "PV20", "PV22") %in% names(residuals(f))))
})

test_that("PV columns are numbered and ordered as HLM2 writes them, with no level-1 intercept too", {
  s <- hlm_model(hw, "mathach") |> level1("ses") |> level1("female") |> level1(intercept = FALSE) |>
    level2("ses", "sector", random = TRUE) |> level2("female", "sector", random = TRUE)
  r <- residuals(run_model(s))
  expect_equal(grep("^PVC?[0-9]", names(r), value = TRUE), c("PV11", "PV21", "PV22", "PVC11", "PVC21", "PVC22"))
})

test_that("three-level d.f. follow HLM3 with a coefficient random at level 3 only, with and without FIRC", {
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", "female", random = TRUE) |> level2("year", "female") |>
    level3("intercept", "intercept", random = TRUE) |> level3("year", "intercept", "lowinc", center = "grand", random = TRUE)
  # HLM3 8.2 (Dec 3, 2026): 59, 1660, 58, 58, 5388 and, with FIRC, 1660, 58, 58, 5388
  expect_equal(unname(run_model(s)$df), c(59, 1660, 58, 58, 5388))
  f <- run_model(firc(s)); expect_equal(unname(f$df), c(1660, 58, 58, 5388))
  # (constraints with FIRC used to fail in the tables)
  fc <- run_model(constrain_fixed(firc(s), c("101", "110")))
  expect_equal(nrow(fixed_effects(fc)), 3); expect_equal(fixed_effects(fc)$effect[3], "γ101 *")
})
