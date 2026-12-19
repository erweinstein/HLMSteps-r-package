# HLM3 8.2 with sampling weights (Dec 19, 2026): with level-1 and level-2 weights but none at
# level 3, HLM3 divides the level-1 weights by their mean in the level-3 unit; with FIRC its
# own iterations (firc(compat = TRUE)) run on the weighted data and its deviance is the
# weighted data's less sum(log w3). EG with made-up weights; HLM3's printed values (batch runs
# of the command files write_hlm_command() writes, with stopval 1e-10).

.eg_w <- function() {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  l1 <- utils::read.csv(x("eg1.csv.gz")); l2 <- utils::read.csv(x("eg2.csv.gz")); l3 <- utils::read.csv(x("eg3.csv"))
  l1$w1 <- 0.5 + ((seq_len(nrow(l1)) * 37) %% 151) / 100
  l2$w2 <- 0.5 + ((seq_len(nrow(l2)) * 53) %% 149) / 100
  l3$w3 <- 0.5 + ((seq_len(nrow(l3)) * 29) %% 131) / 100
  d <- hlm_data(l1, l2, l3, id2 = "childid", id3 = "schoolid")
  hlm_model(d, "math") |> level1("year") |> level2("intercept", "female", random = TRUE) |> level2("year", "female") |>
    level3("intercept", "intercept", random = TRUE) |> level3("year", "intercept", "lowinc", center = "grand", random = TRUE)
}
.chk3 <- function(f, g, rse, s2, t2, t3, dev) {
  # HLM prints six decimals for the fixed effects and five for the variances
  near <- function(a, b, tol) expect_lt(max(abs(as.numeric(a) - b)), tol)
  near(f$gamma, g, 1.5e-6)
  near(sqrt(diag(f$vcov_robust)), rse, 3e-6)
  near(f$sigma2, s2, 6e-6); near(f$tau2[1], t2, 6e-6); near(f$tau3[nrow(f$tau3), ncol(f$tau3)], t3, 6e-6)
  near(deviance(f), dev, 2e-5)
}

test_that("HLM3's FIRC iterations with level-1 and level-2 weights", {
  skip_on_cran()
  f <- run_model(.eg_w() |> firc(compat = TRUE) |> sampling_weights("w1", "w2"))
  .chk3(f, c(-0.012360, 0.752697, -0.001753, 0.014905), c(0.042858, 0.014763, 0.000485, 0.013267),
        0.31309, 0.67512, 0.00910, 16295.112804)
})

test_that("HLM3's weights without FIRC: level-1 weights over the level-3 unit's mean", {
  skip_on_cran()
  f <- run_model(.eg_w() |> sampling_weights("w1", "w2") |> estimation(method = "ML", compat = TRUE))
  .chk3(f, c(-0.782041, -0.008460, 0.754277, -0.001216, 0.014665), c(0.066665, 0.043246, 0.015250, 0.000480, 0.013286),
        0.31297, 0.67501, 0.00963, 16259.110189)
})

test_that("HLM3's FIRC iterations with weights at all three levels", {
  skip_on_cran()
  f <- run_model(.eg_w() |> firc(compat = TRUE) |> sampling_weights("w1", "w2", "w3"))
  .chk3(f, c(-0.005929, 0.743503, -0.001856, 0.017888), c(0.042531, 0.014876, 0.000507, 0.014324),
        0.31689, 0.68320, 0.00867, 16394.451252)
})

test_that("weighted residual files and reliabilities with a coefficient random at level 3 only", {
  # YEAR is non-random at level 2 but random at level 3; HLM3's residual files (OL
  # columns) and level-3 reliabilities (Dec 19, 2026: they had been off by up to 0.33)
  skip_on_cran()
  near <- function(a, b, tol) expect_lt(max(abs(as.numeric(a) - b)), tol)
  f <- run_model(.eg_w() |> firc(compat = TRUE) |> sampling_weights("w1", "w2"))
  r <- residuals3(f)
  near(r$level2$OLINTRCPT1[1:2], c(0.08726533223, 1.21951547966), 2e-5)
  near(r$level3$OL00[1:2], c(-0.09828863379, -0.74014158651), 2e-5)
  near(r$level3$OL10[1:2], c(0.1780243215, 0.1292902631), 2e-5)
  near(f$unit_ols$reliability3, 0.785, 5e-4)
  f <- run_model(.eg_w() |> sampling_weights("w1", "w2", "w3") |> estimation(method = "ML", compat = TRUE))
  r <- residuals3(f)
  near(r$level2$OLINTRCPT1[1:2], c(0.1569124715, 1.1006463597), 3e-5)
  near(r$level3$OL00[1:2], c(0.57155588910, 0.06541641617), 3e-5)
  near(r$level3$OL10[1:2], c(0.1573777963, 0.1235831386), 3e-5)
  near(f$unit_ols$reliability3, c(0.817, 0.783), 5e-4)
})
