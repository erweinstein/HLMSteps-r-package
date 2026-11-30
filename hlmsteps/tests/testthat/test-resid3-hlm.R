# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

# HLM3 residual files on EG (HLM 8.2, numit 20000, stopval 1e-10; Nov 28, 2026):
# a level-2 coefficient with no level-3 random effect is held at its level-3
# fitted value in each school's GLS fit (OL, the level-3 chi-squares, the level-2
# d.f.), FV and EC are written for every coefficient, random or not, and the
# model's level-2 and level-3 variables are added
x <- function(f) system.file("extdata", f, package = "hlmsteps")
eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")

test_that("HLM3 residual files with a level-2 coefficient fixed at level 3 (YEAR random at level 2)", {
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", "black", random = TRUE) |> level2("year", "female", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", random = TRUE) |> level3("intercept", "black", random = FALSE) |>
    level3("year", "intercept", random = TRUE) |> level3("year", "female", "size", random = FALSE)
  f <- run_model(s); u <- f$unit_ols
  expect_equal(unname(u$chisq2), c(13477.07029, 2126.98722), tolerance = 2e-6)
  expect_equal(unname(u$chisq_df2), c(1660, 1660))
  expect_equal(unname(u$chisq3), c(252.71307, 390.23910), tolerance = 2e-6)
  expect_equal(unname(u$chisq_df3), c(58, 59))
  r <- residuals3(f); l3 <- r$level3; l2 <- r$level2
  expect_equal(toupper(names(l3)), c("L3ID", "NK", "EB00", "EB10", "OL00", "OL10", "FV00", "FV01", "FV10", "FV11", "EC00", "EC01", "EC10", "EC11",
                            "PV30000", "PV31000", "PV31010", "SIZE", "LOWINC"))
  expect_equal(toupper(names(l2))[12:18], c("PV200", "PV210", "PV211", "FEMALE", "BLACK", "SIZE", "LOWINC"))
  i <- c(1, 30, 60)
  expect_equal(l3$OL00[i], c(0.2242060447, 0.3173586993, -0.1442873676), tolerance = 1e-4)
  expect_equal(l3$OL10[i], c(0.2299912090, 0.0448698805, -0.1299523694), tolerance = 1e-4)
  expect_equal(l3$FV01[i], rep(-0.3177864759, 3), tolerance = 1e-5)
  expect_equal(l3$FV11[i], c(-0.003304315232, 0.006643054242, 0.011753629385), tolerance = 1e-4)
  expect_equal(l3$EC10[i], c(0.9501022236, 0.7961476573, 0.6455209909), tolerance = 1e-5)
  expect_equal(l3$PV31000[i], c(0.0010048138237, 0.0007245540895, 0.0007074881234), tolerance = 1e-4)
  j <- c(1, 500, 1721)
  expect_equal(l2[[6]][j], c(0.8116301716, -0.4746806828, -0.1028290317), tolerance = 1e-5)   # OL intercept
  expect_equal(l2[[7]][j], c(-0.3731022236, -0.1668747623, -0.6985209909), tolerance = 1e-5)  # OL year
  expect_equal(l2[[11]][j], c(0.9513023191, 0.7130395123, 0.6214127079), tolerance = 1e-5)    # EC year
  expect_equal(l2$SIZE[j], c(380, 803, 710)); expect_equal(l2$LOWINC[j], c(40.3, 84.7, 66.2))
  # HLM3's level-1 file (resfil1:)
  l1 <- residuals_level1(f); i <- c(1, 5000, 7230)
  expect_equal(toupper(names(l1)), c("L3ID", "L2ID", "L1RESID", "FITVAL", "SIGMA", "YEAR", "MATH", "FEMALE", "BLACK", "SIZE", "LOWINC"))
  expect_equal(l1$FITVAL[i], c(0.5294489195, 1.2647861391, -0.4686528281), tolerance = 1e-5)
  expect_equal(l1$L1RESID[i], c(0.6165510805, 0.6292138609, -0.7673471719), tolerance = 1e-5)
  expect_equal(l1$SIGMA[1], 0.5490989694, tolerance = 1e-6)
})

test_that("HLM3 residual files with a non-random level-1 coefficient", {
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", "black", random = TRUE) |> level2("year", "female", random = FALSE) |>
    level3("intercept", "intercept", "lowinc", random = TRUE) |> level3("intercept", "black", random = FALSE) |>
    level3("year", "intercept", random = FALSE) |> level3("year", "female", "size", random = FALSE)
  f <- run_model(s); u <- f$unit_ols
  expect_equal(unname(u$chisq2), 14875.20988, tolerance = 2e-6); expect_equal(unname(u$chisq_df2), 1660)
  expect_equal(unname(u$chisq3), 254.41035, tolerance = 5e-6)
  r <- residuals3(f); l3 <- r$level3; l2 <- r$level2
  expect_equal(toupper(names(l3)), c("L3ID", "NK", "EB00", "OL00", "FV00", "FV01", "FV10", "FV11", "EC00", "EC01", "EC10", "EC11", "PV30000", "SIZE", "LOWINC"))
  expect_equal(toupper(names(l2)), c("L3ID", "L2ID", "NJK", "EBINTRCPT1", "OLINTRCPT1", "FVINTRCPT1", "FVYEAR", "ECINTRCPT1", "ECYEAR", "PV200",
                            "FEMALE", "BLACK", "SIZE", "LOWINC"))
  expect_equal(l3$OL00[c(1, 60)], c(0.2567635361, -0.1516777486), tolerance = 1e-4)
  expect_equal(l3$FV11[c(1, 60)], c(0.01941975377, 0.01356399136), tolerance = 1e-4)
  expect_equal(l2[[7]][c(1, 1721)], c(0.7396377631, 0.7396377631), tolerance = 1e-5)
  expect_equal(l2[[9]][c(1, 1721)], c(0.7396377631, 0.7396377631), tolerance = 1e-5)
  expect_equal(l2[[8]][c(1, 1721)], c(0.3452973434, -0.7049882701), tolerance = 1e-5)
})

test_that("HLM3 Bernoulli (PQL) residual files at HLM3's estimates", {
  # simulated outcome on EG's design (as in the HLM3 run); HLM3 converges slowly
  # here (500 macro iterations still move tau), so its printed estimates are
  # plugged in and the EB estimates iterated to the PQL fixed point at them
  l1 <- eg$l1; l2 <- eg$l2; l3 <- eg$l3; set.seed(5)
  k2 <- match(l1$childid, l2$childid); k3 <- match(l2$schoolid[k2], l3$schoolid)
  v0 <- rnorm(nrow(l2), 0, 0.7)[k2]; v1 <- rnorm(nrow(l2), 0, 0.3)[k2]; w0 <- rnorm(nrow(l3), 0, 0.5)[k3]
  lw <- (l3$lowinc[k3] - mean(l3$lowinc)) / 30
  l1$hb <- rbinom(nrow(l1), 1, plogis(0.2 - 0.4 * lw + v0 + w0 + (0.5 + v1) * l1$year))
  d <- hlm_data(l1, l2, l3, id2 = "childid", id3 = "schoolid")
  s <- hlm_model(d, "hb") |> outcome_distribution("bernoulli") |> level1("year") |> level2("intercept", random = TRUE) |>
    level2("year", random = TRUE) |> level3("intercept", "intercept", "lowinc", random = TRUE) |> level3("year", "intercept", random = FALSE)
  f <- run_model(s)
  f$gamma[] <- c(0.956982, -0.011176, 0.484714)
  f$tau2[] <- c(0.31035, 0.02819, 0.02819, 0.00341); f$tau3[] <- 0.07170
  b <- f$build; fam <- .family("bernoulli")
  for (it in 1:50) {
    eta <- drop(b$X %*% f$gamma) + f$random_part; mu <- fam$mu(eta, 1); w <- fam$v(mu, 1); z <- eta + (b$y - mu) / w
    f$unit_ols <- .pql_unit_ols(f, z, w, 1)
    r <- residuals3(f)
    rp <- rowSums(b$Z2 * as.matrix(r$level2[, 4:5])[b$g2, ]) + b$Z3[, 1] * r$level3$EB00[b$g3]
    ch <- max(abs(rp - f$random_part)); f$random_part <- rp; if (ch < 1e-10) break
  }
  l3r <- r$level3; l2r <- r$level2
  expect_equal(toupper(names(l3r)), c("L3ID", "NK", "EB00", "OL00", "FV00", "FV10", "EC00", "EC10", "PV30000", "LOWINC"))
  expect_equal(l3r$EB00[c(1, 60)], c(0.333319636, 0.013151371), tolerance = 5e-4)
  expect_equal(l3r$OL00[c(1, 60)], c(0.670959946, 0.019033984), tolerance = 5e-4)
  expect_equal(l3r$EC00[c(1, 60)], c(0.83992002, 0.23030057), tolerance = 5e-4)
  expect_equal(l3r$PV30000[c(1, 60)], c(0.036075069, 0.022154908), tolerance = 5e-4)
  j <- c(1, 1721)
  expect_equal(l2r[[4]][j], c(0.16072273, -0.12628532), tolerance = 5e-4)
  expect_equal(l2r[[6]][j], c(1.4884111, -0.9150137), tolerance = 5e-4)
  expect_equal(l2r[[7]][j], c(-0.078023115, -0.485375606), tolerance = 5e-4)
  expect_equal(l2r[[11]][j], c(0.49979972, 0.47321848), tolerance = 5e-4)
  expect_equal(l2r$PV211[j], c(0.0030607786, 0.0029936609), tolerance = 3e-3)   # tau printed to 3 figures
})

test_that("HLM3 Poisson (PQL) residual files", {
  l1 <- eg$l1; l2 <- eg$l2; l3 <- eg$l3; set.seed(5)
  k2 <- match(l1$childid, l2$childid); k3 <- match(l2$schoolid[k2], l3$schoolid)
  v0 <- rnorm(nrow(l2), 0, 0.7)[k2]; v1 <- rnorm(nrow(l2), 0, 0.3)[k2]; w0 <- rnorm(nrow(l3), 0, 0.5)[k3]
  lw <- (l3$lowinc[k3] - mean(l3$lowinc)) / 30
  l1$hb <- rbinom(nrow(l1), 1, plogis(0.2 - 0.4 * lw + v0 + w0 + (0.5 + v1) * l1$year))
  l1$cn <- rpois(nrow(l1), exp(0.3 - 0.2 * lw + 0.6 * v0 + w0 + (0.2 + v1) * l1$year))
  d <- hlm_data(l1, l2, l3, id2 = "childid", id3 = "schoolid")
  s <- hlm_model(d, "cn") |> outcome_distribution("poisson") |> level1("year") |> level2("intercept", random = TRUE) |>
    level2("year", random = TRUE) |> level3("intercept", "intercept", "lowinc", random = TRUE) |> level3("year", "intercept", random = FALSE)
  f <- run_model(s); r <- residuals3(f); l3r <- r$level3; l2r <- r$level2
  l1 <- residuals_level1(f); i <- c(1, 5000, 7230)
  expect_equal(l1$FITVAL[i], c(1.1790088456, 0.2632892358, 0.1316723467), tolerance = 1e-4)
  expect_equal(l1$L1RESID[i], c(-0.07724964925, 0.53703916351, -0.99999999999), tolerance = 1e-4)
  expect_equal(l3r$EB00[c(1, 60)], c(0.297813494, -0.115967389), tolerance = 1e-4)
  expect_equal(l3r$OL00[c(1, 60)], c(0.324337008, -0.122530246), tolerance = 1e-4)
  expect_equal(l3r$EC00[c(1, 60)], c(0.868600154, 0.286805028), tolerance = 1e-4)
  expect_equal(l3r$PV30000[c(1, 60)], c(0.01174931084, 0.00769534043), tolerance = 1e-4)
  j <- c(1, 1721)
  expect_equal(l2r[[4]][j], c(0.111015989, -0.278780880), tolerance = 1e-4)
  expect_equal(l2r[[6]][j], c(-0.00349548109, -0.94326758839), tolerance = 1e-4)
  expect_equal(l2r[[7]][j], c(0.280421028, -0.054189191), tolerance = 1e-4)
  expect_equal(l2r[[11]][j], c(0.398785405, 0.247296398), tolerance = 1e-4)
  expect_equal(l2r$PV211[j], c(0.0300472098, 0.0778507749), tolerance = 1e-4)
})

test_that("HLM3 weighted Poisson (PQL) residual files", {
  l1 <- eg$l1; l2 <- eg$l2; l3 <- eg$l3; set.seed(5)
  k2 <- match(l1$childid, l2$childid); k3 <- match(l2$schoolid[k2], l3$schoolid)
  v0 <- rnorm(nrow(l2), 0, 0.7)[k2]; v1 <- rnorm(nrow(l2), 0, 0.3)[k2]; w0 <- rnorm(nrow(l3), 0, 0.5)[k3]
  lw <- (l3$lowinc[k3] - mean(l3$lowinc)) / 30
  l1$hb <- rbinom(nrow(l1), 1, plogis(0.2 - 0.4 * lw + v0 + w0 + (0.5 + v1) * l1$year))
  l1$cn <- rpois(nrow(l1), exp(0.3 - 0.2 * lw + 0.6 * v0 + w0 + (0.2 + v1) * l1$year))
  l1$w1 <- read.csv(gzfile(x("egw_l1.csv.gz")))$w1
  w2 <- read.csv(gzfile(x("egw_l2.csv.gz"))); l2$w2 <- w2$w2[match(l2$childid, w2$childid)]
  w3 <- read.csv(x("egw_l3.csv")); l3$w3 <- w3$w3[match(l3$schoolid, w3$schoolid)]
  d <- hlm_data(l1, l2, l3, id2 = "childid", id3 = "schoolid")
  s <- hlm_model(d, "cn") |> outcome_distribution("poisson") |> level1("year") |> level2("intercept", random = TRUE) |>
    level2("year", random = TRUE) |> level3("intercept", "intercept", "lowinc", random = TRUE) |> level3("year", "intercept", random = FALSE) |>
    sampling_weights("w1", "w2", "w3")
  f <- run_model(s); r <- residuals3(f); l3r <- r$level3; l2r <- r$level2
  # level-1 file: FITVAL uses the transformed model's EB estimates on the unweighted Z,
  # and L1RESID = the working variate minus FITVAL
  l1 <- residuals_level1(f); i <- c(1, 5000, 7230)
  expect_equal(l1$FITVAL[i], c(1.17376768368, 0.29301083978, 0.05166711478), tolerance = 1e-4)
  expect_equal(l1$L1RESID[i], c(-0.07256297084, 0.49180374850, -0.96586218279), tolerance = 1e-4)
  expect_equal(l3r$EB00[c(1, 60)], c(0.3809978804, -0.1057052939), tolerance = 1e-4)
  expect_equal(l3r$OL00[c(1, 60)], c(0.4144400247, -0.1116452127), tolerance = 1e-4)
  expect_equal(l3r$EC00[c(1, 60)], c(0.8930884997, 0.2682164802), tolerance = 1e-4)
  expect_equal(l3r$PV30000[c(1, 60)], c(0.012580511559, 0.008294794328), tolerance = 1e-4)
  j <- c(1, 1721)
  expect_equal(l2r[[4]][j], c(0.1034872698, -0.3146459541), tolerance = 1e-4)
  expect_equal(l2r[[6]][j], c(-0.004235995765, -1.012193833743), tolerance = 1e-4)
  expect_equal(l2r[[7]][j], c(0.2530831094, -0.2963384889), tolerance = 1e-4)
  expect_equal(l2r[[11]][j], c(0.3543838284, 0.1961931775), tolerance = 1e-4)
  expect_equal(l2r$PV211[j], c(0.03884731827, 0.08359586388), tolerance = 1e-4)
})

test_that("HLM3 FIRC (fixed school intercepts) residual files and chi-squares", {
  skip_on_cran()   # HLM's FIRC iterations take a few minutes
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("year", "intercept", random = TRUE) |> firc(compat = TRUE)
  f <- run_model(s); u <- f$unit_ols
  # the school intercepts are estimated in each school's GLS fit (d.f. 1721 - 60)
  expect_equal(unname(u$chisq2), c(13683.95734, 2133.19951), tolerance = 1e-5)
  expect_equal(unname(u$chisq_df2), c(1661, 1661))
  expect_equal(unname(u$chisq3), 376.02243, tolerance = 1e-5)
  expect_equal(unname(u$reliability3), 0.784, tolerance = 1e-3)
  r <- residuals3(f); l3 <- r$level3; l2 <- r$level2; l1 <- residuals_level1(f)
  expect_equal(toupper(names(l3)), c("L3ID", "NK", "EB00", "EB10", "OL00", "OL10", "FV00", "FV10", "EC00", "EC10", "PV30000", "PV31000", "PV31010"))
  k <- c(1, 60)
  expect_equal(l3$EB00[k], c(-0.1424325345, -0.9646263044), tolerance = 1e-5)
  expect_equal(l3$OL10[k], c(0.2255166139, -0.1273179217), tolerance = 1e-5)
  expect_equal(l3$FV00[k], c(0, 0))
  expect_equal(l3$PV31000[k], c(0.0013954775670, 0.0008393190405), tolerance = 1e-5)
  j <- c(1, 1721)
  expect_equal(l2[[4]][j], c(0.2003907289, 0.1859422487), tolerance = 1e-5)
  expect_equal(l2[[6]][j], c(0.80359920120, -0.08920702896), tolerance = 1e-5)
  expect_equal(l2[[8]][j], c(-0.1424325345, -0.9646263044), tolerance = 1e-5)
  expect_equal(l2$PV210[j], c(-0.0006740980198, 0.0105750193220), tolerance = 1e-4)
  expect_equal(l1$FITVAL[c(1, 7230)], c(0.5326358929, -0.4653784008), tolerance = 1e-5)
})

test_that("HLM3 FIRC Poisson (PQL, HLM's iterations): chi-squares and residual files", {
  l1 <- eg$l1; l2 <- eg$l2; l3 <- eg$l3; set.seed(5)
  k2 <- match(l1$childid, l2$childid); k3 <- match(l2$schoolid[k2], l3$schoolid)
  v0 <- rnorm(nrow(l2), 0, 0.7)[k2]; v1 <- rnorm(nrow(l2), 0, 0.3)[k2]; w0 <- rnorm(nrow(l3), 0, 0.5)[k3]
  lw <- (l3$lowinc[k3] - mean(l3$lowinc)) / 30
  l1$hb <- rbinom(nrow(l1), 1, plogis(0.2 - 0.4 * lw + v0 + w0 + (0.5 + v1) * l1$year))
  l1$cn <- rpois(nrow(l1), exp(0.3 - 0.2 * lw + 0.6 * v0 + w0 + (0.2 + v1) * l1$year))
  d <- hlm_data(l1, l2, l3, id2 = "childid", id3 = "schoolid")
  s <- hlm_model(d, "cn") |> outcome_distribution("poisson") |> level1("year") |> level2("intercept", random = TRUE) |>
    level2("year", random = FALSE) |> level3("year", "intercept", random = TRUE) |> firc(compat = TRUE)
  f <- run_model(s)
  expect_equal(unname(f$gamma), 0.268233, tolerance = 1e-5)
  expect_equal(unname(f$unit_ols$chisq2), 6790.12451, tolerance = 1e-6)
  expect_equal(unname(f$unit_ols$chisq_df2), 1661)
  expect_equal(unname(f$unit_ols$chisq3), 180.87025, tolerance = 1e-5)
  r <- residuals3(f); l3r <- r$level3; l2r <- r$level2; l1r <- residuals_level1(f)
  k <- c(1, 60)
  expect_equal(l3r$EB00[k], c(0.9210780116, 0.2947024221), tolerance = 1e-6)
  expect_equal(l3r$EB10[k], c(-0.05823862563, -0.01312869888), tolerance = 1e-6)
  expect_equal(l3r$OL00[k], c(0.9358560658, 0.2975452164), tolerance = 1e-6)
  expect_equal(l3r$OL10[k], c(-0.07825261128, -0.01929680600), tolerance = 1e-6)
  expect_equal(l3r$PV31000[k], c(-0.0010217920838, -0.0007970840635), tolerance = 1e-6)
  j <- c(1, 1721)
  expect_equal(l2r$EBINTRCPT1[j], c(0.3414269024, -0.3927723666), tolerance = 1e-6)
  expect_equal(l2r$FVINTRCPT1[j], c(0.9210780116, 0.2947024221), tolerance = 1e-6)
  # YEAR is random at level 3 but not at level 2: the child's OLS takes it at the school's
  # EB coefficient (HLM3's OLINTRCP, Nov 29; it had been up to 0.24 off)
  expect_equal(l2r$OLINTRCPT1[c(1, 2, 1721)], c(0.426703125300, 1.153500468706, -0.983987558209), tolerance = 1e-6)
  expect_equal(l1r$FITVAL[c(1, 7230)], c(1.36750206544, 0.02948217033), tolerance = 1e-6)
  expect_equal(l1r$L1RESID[c(1, 7230)], c(-0.2357725134, -1), tolerance = 1e-6)
})

test_that("HLM3 level-2 OL: a coefficient random at level 3 but not at level 2 is taken at its school's EB coefficient", {
  # EG, linear; HLM 8.2 numit 20000, stopval 1e-10 (Nov 29, 2026). Taking YEAR at gamma
  # alone, as before, was up to 0.34 off
  s <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", "female", random = TRUE) |> level2("year", random = FALSE) |>
    level3("intercept", "intercept", "lowinc", random = TRUE) |> level3("year", "intercept", "lowinc", random = TRUE)
  f <- run_model(s)
  expect_equal(unname(f$gamma), c(0.045758572413, -0.011106590602, -0.005858787117, 0.872490891572, -0.001491596075), tolerance = 1e-6)
  l2 <- residuals3(f)$level2
  expect_equal(l2$OLINTRCPT1[c(1, 2, 1721)], c(0.262932610150, 1.233441031475, 0.232570670277), tolerance = 1e-5)
})
