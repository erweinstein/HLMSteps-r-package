# HLM 8.2's "ITT effects for multi-site trials" and "Instrument Variable Effects" (hlm2.exe,
# batch keywords ITTMST_* and IVEFF_*), run on a simulated multisite trial with noncompliance
# (inst/extdata/sim_multisite.R: 60 sites of 40).
ms_data <- function() {
  l1 <- read.csv(system.file("extdata", "sim_multisite_l1.csv", package = "hlmsteps"))
  l2 <- read.csv(system.file("extdata", "sim_multisite_l2.csv", package = "hlmsteps"))
  names(l1) <- tolower(names(l1)); names(l2) <- tolower(names(l2))
  hlm_data(l1, l2, id2 = "site")
}

test_that("multisite_itt() reproduces HLM's ITT option and the FIRC fit", {
  d <- ms_data()
  h <- multisite_itt(d, "y", "z", compat = TRUE)$final
  # HLM (itt3.html): gamma 0.246676 (robust SE 0.046921), sigma^2 1.09089 (SE 0.03189), tau 0.02300 (SE 0.02433),
  # chi-square 72.65259 on 59 d.f., reliability 0.174
  expect_equal(h$gamma, 0.246676, tolerance = 1e-5); expect_equal(h$se_robust, 0.046921, tolerance = 1e-4)
  expect_equal(c(h$sigma2, h$tau), c(1.09089, 0.02300), tolerance = 1e-4)
  expect_equal(c(h$se_sigma2, h$se_tau), c(0.03189, 0.02433), tolerance = 1e-3)
  expect_equal(h$chisq, 72.65259, tolerance = 1e-6); expect_equal(h$chisq_df, 59); expect_equal(round(h$reliability, 3), 0.174)
  # default: the FIRC likelihood, the same as hlm_model() |> firc()
  f <- multisite_itt(d, "y", "z")$final
  fr <- run_model(hlm_model(d, "y") |> level1("z") |> level2("intrcpt1", random = TRUE) |> level2("z", random = TRUE) |>
                    firc() |> estimation(method = "ML"))
  expect_equal(c(f$gamma, f$sigma2, f$tau), unname(c(fr$gamma, fr$sigma2, fr$tau2)), tolerance = 1e-5)
})

test_that("multisite_iv() reproduces HLM's IV option with compat = TRUE", {
  d <- ms_data()
  b <- multisite_iv(d, "y", "z", "d", compat = TRUE)
  # HLM (iv1.html): 0.386900 (SE 0.076171, robust 0.068937); sigma^2 1.21547, tau 0.06333; chi-square 61.06747, reliability .182
  f <- b$final
  expect_equal(f$gamma, 0.386900, tolerance = 2e-5); expect_equal(f$se, 0.076171, tolerance = 2e-4); expect_equal(f$se_robust, 0.068937, tolerance = 1e-4)
  expect_equal(c(f$sigma2, f$tau), c(1.21547, 0.06333), tolerance = 1e-3)
  expect_equal(f$chisq, 61.06747, tolerance = 1e-4); expect_equal(round(f$reliability, 3), 0.182)
  expect_equal(b$step1$gamma, 0.644167, tolerance = 1e-6)
  # the intended computation: the outcome centered correctly, n_j - 1 d.f. per site
  a <- multisite_iv(d, "y", "z", "d")
  expect_true(a$converged); expect_lt(abs(a$final$gamma - 0.3853), 1e-3)
  expect_gt(a$final$tau, f$tau); expect_lt(a$final$sigma2, f$sigma2)
  expect_output(print(a), "Instrumental variable effects")
})
