# HLM 8.2's automatic imputation (autoimpute:5): the imputation model and the
# averaging of the five fits. The data: hsb with 700 SES and 300 MATHACH values
# deleted (seed 25), the same files HLM2 was run on.

hsb_mi <- function() {
  h1 <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  h2 <- read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  set.seed(25); a <- sample(nrow(h1), 700); b <- sample(setdiff(seq_len(nrow(h1)), a), 300)
  h1$ses[a] <- NA; h1$mathach[b] <- NA
  list(h1 = h1, h2 = h2)
}

test_that("imputation_model() reproduces HLM's imputation model", {
  d <- hsb_mi(); dm <- hlm_data(d$h1, d$h2, id2 = "id", missing = "keep")
  im <- imputation_model(dm, c("mathach", "ses"), preds2 = "sector")
  expect_equal(unname(c(im$gamma)), c(11.389538, 2.824934, -0.130031, 0.290138), tolerance = 1e-6)
  expect_equal(unname(c(im$se)), c(0.288654, 0.432654, 0.040781, 0.061322), tolerance = 1e-5)
  expect_equal(unname(im$Sigma[c(1, 2, 4)]), c(39.27483, 0.97382, 0.44194), tolerance = 1e-5)
  expect_equal(unname(im$Psi[c(1, 2, 4)]), c(6.42534, 0.75746, 0.13665), tolerance = 1e-5)
  expect_equal(im$loglik, -2.909512e4, tolerance = 1e-6)
})

test_that("hlm_combine() averages as HLM's autoimpute run does", {
  d <- hsb_mi(); dd <- hlm_data(d$h1, d$h2, id2 = "id")
  f0 <- run_model(hlm_model(dd, "mathach") |> level1("ses") |> level2("intrcpt1", "sector", random = TRUE) |>
                    level2("ses") |> estimation(method = "ML"))
  # HLM's five per-imputation results (aimp1_1.html ... aimp1_5.html)
  G <- rbind(c(11.655835, 2.206225, 2.317173), c(11.677581, 2.141707, 2.382248), c(11.684314, 2.189614, 2.425814),
             c(11.660665, 2.196073, 2.338729), c(11.657008, 2.159557, 2.377219))
  SE <- rbind(c(.226728, .339021, .105629), c(.225495, .337206, .106651), c(.225419, .337076, .105776),
              c(.228347, .341496, .106365), c(.226974, .339454, .105632))
  SR <- rbind(c(.224202, .343372, .112837), c(.223776, .343595, .120143), c(.222951, .341508, .119373),
              c(.228196, .346301, .122487), c(.224952, .343320, .116170))
  s2 <- c(37.14347, 37.24537, 37.21013, 37.29946, 37.04083); ss2 <- c(.62669, .62841, .62782, .62933, .62496)
  ta <- c(3.63164, 3.57666, 3.57526, 3.69186, 3.64193); sta <- c(.50418, .49827, .49802, .51135, .50507)
  fits <- lapply(1:5, function(k) {
    f <- f0; f$gamma[] <- G[k, ]; f$vcov <- diag(SE[k, ]^2); f$vcov_robust <- diag(SR[k, ]^2)
    dimnames(f$vcov) <- dimnames(f$vcov_robust) <- dimnames(f0$vcov)
    f$df <- c(158, 158, 7024); f$sigma2 <- s2[k]; f$tau2[1, 1] <- ta[k]
    f$se_tau$sigma2 <- ss2[k]; f$se_tau$tau2[1, 1] <- sta[k]; f
  })
  cc <- hlm_combine(fits, compat = TRUE)
  # aimp1_avg.html
  expect_equal(unname(cc$gamma), c(11.667081, 2.178635, 2.368237), tolerance = 1e-7)
  expect_equal(unname(sqrt(diag(cc$vcov))), c(0.227043, 0.340142, 0.115583), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(cc$vcov_robust))), c(0.225273, 0.344892, 0.126896), tolerance = 1e-4)
  expect_equal(unname(cc$df), c(158, 158, 158)); expect_equal(unname(cc$df_robust), c(158, 158, 230))
  expect_equal(unname(round(cc$fmi, 3)), c(0.016, 0.020, 0.148))
  expect_equal(unname(round(cc$fmi_robust, 3)), c(0.016, 0.020, 0.124))
  expect_equal(cc$se_tau$sigma2, 0.63690, tolerance = 1e-5)
  expect_equal(cc$se_tau$tau2[1, 1], 0.50625, tolerance = 1e-5)
  expect_equal(round(cc$fmi_vc$sigma2, 5), 0.01877)
  expect_equal(round(cc$fmi_vc$tau2[1, 1], 5), 0.01124)
  # Rubin's fraction of missing information without compat
  cr <- hlm_combine(fits)
  expect_true(cr$fmi[3] > cc$fmi[3]); expect_equal(round(cr$fmi_vc$sigma2, 5), 0.02947)
})

test_that("impute_ml() draws from HLM's imputation model (Shin & Raudenbush)", {
  d <- hsb_mi(); dm <- hlm_data(d$h1, d$h2, id2 = "id", missing = "keep")
  imp <- impute_ml(dm, c("mathach", "ses"), preds2 = "sector", m = 3, seed = 2)
  expect_length(imp, 3)
  expect_false(anyNA(imp[[1]]$l1$ses)); expect_false(anyNA(imp[[3]]$l1$mathach))
  obs <- !is.na(d$h1$ses); expect_equal(imp[[2]]$l1$ses[obs], d$h1$ses[obs])
  expect_false(identical(imp[[1]]$l1$ses, imp[[2]]$l1$ses))
  sp <- hlm_model(dm, "mathach") |> level1("ses") |> level2("intrcpt1", "sector", random = TRUE) |> level2("ses") |> estimation(method = "ML")
  f <- hlm_impute(sp, m = 5, method = "ml", seed = 1)
  # HLM's AUTOIMPUTE run: 11.667081, 2.178635, 2.368237 (SEs 0.227, 0.340, 0.116)
  expect_lt(max(abs(coef(f) - c(11.667081, 2.178635, 2.368237))), 0.15)
  expect_lt(max(abs(sqrt(diag(vcov(f))) - c(0.227043, 0.340142, 0.115583))), 0.02)
})
