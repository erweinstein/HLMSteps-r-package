# Features found by running SSI's HLM example files through HLM 8.2 (Nov 30). The reference values
# come from HLM 8.2 run on the same simulated data (numit:20000, stopval:1e-10).
x <- function(f) system.file("extdata", f, package = "hlmsteps")
near <- function(a, b, tol) expect_lt(max(abs(unname(a) - unname(b))), tol)

test_that("multinomial command files carry one level-1 block per category", {
  e1 <- read.csv(x("eg1.csv.gz")); e1$ord <- ifelse(e1$math < -1.286, 0, ifelse(e1$math < 0.128, 1, 2))
  eg <- hlm_data(e1, read.csv(x("eg2.csv.gz")), id2 = "childid")
  s <- hlm_model(eg, "ord") |> outcome_distribution("multinomial", categories = 3) |> level1("year") |>
    level2("intercept", "female", random = TRUE, category = 0) |> level2("intercept", random = FALSE, category = 1) |>
    level2("year", random = FALSE)
  txt <- write_hlm_command(s, title = "m")
  expect_equal(sum(grepl("^level1:", txt)), 2)
  expect_true(all(c("level2:INTRCPT1=INTRCPT2+FEMALE+random/", "level2:INTRCPT1=INTRCPT2/") %in% txt))
  r <- read_hlm_command(txt, eg)
  expect_length(r$warnings, 0)
  expect_identical(write_hlm_command(hlm_spec_from_list(r$model, eg), title = "m"), txt)
  cats <- unlist(lapply(r$model$level2, function(e) e$category))
  expect_identical(cats, 1L)   # category 0's equations are the defaults; category 1's intercept differs
})

test_that("four-level centering around the level-4 mean and a fixed sigma^2 match HLM4 (no parity offset)", {
  q <- function(k) read.csv(x(paste0("sim4_l", k, ".csv")))
  d <- hlm_data(q(1), q(2), q(3), id2 = "stid", id3 = "clid", level4 = q(4), id4 = "schid")
  s <- hlm_model(d, "y") |> level1("time") |> level2("intercept", "female", random = TRUE) |>
    level3("intercept", "intercept", "small", center = "group", random = TRUE) |>
    level4("intercept/intercept/intercept", "sw", random = TRUE)
  txt <- write_hlm_command(s, title = "c4")
  expect_true("level3:INTRCPT2=INTRCPT3+SMALL,4+random" %in% txt)
  r <- read_hlm_command(txt, d)
  expect_identical(write_hlm_command(hlm_spec_from_list(r$model, d), title = "c4"), txt)
  f <- run_model(s)
  # HLM4 stops 0.0017 short of the maximum; the fixed effects agree to 5e-5
  expect_lt(f$deviance, 10063.555871); expect_gt(f$deviance, 10063.555871 - 0.005)
  expect_equal(deviance(f, compat = TRUE), f$deviance)   # HLM4 prints the exact deviance
  near(coef(f), c(10.145168, 0.657248, 0.009166, 0.298418, 0.899633), 5e-5)
  # sigma^2 held at 1.5 (fixsigma2:)
  s2 <- s; s2$settings$sigma2_fixed <- 1.5
  t2 <- write_hlm_command(s2, title = "f4")
  expect_true("fixsigma2:1.500000" %in% t2)
  r2 <- read_hlm_command(t2, d); expect_equal(r2$model$sigma2_fixed, 1.5)
  expect_equal(hlm_spec_from_list(r2$model, d)$settings$sigma2_fixed, 1.5)
  f2 <- run_model(s2)
  expect_lt(f2$deviance, 10316.989897); expect_gt(f2$deviance, 10316.989897 - 0.005)
  near(coef(f2), c(10.145941, 0.652987, 0.013843, 0.296886, 0.899112), 5e-5)
  # a fixed sigma^2 is for four-level models only
  h <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  expect_error(hlm_spec_from_list(list(outcome = "mathach", levels = 2, level1 = list(), sigma2_fixed = 1), h), "four-level")
})

test_that("HCM3's data design: cluster effects accumulate only when rows change clusters", {
  r <- function(f) read.csv(x(f))
  l1 <- r("sim_hcm3_l1.csv"); one <- names(which(tapply(l1$schid, l1$studid, function(v) length(unique(v))) == 1))
  l1 <- l1[l1$studid %in% one, ]; rw <- r("sim_hcm3_rows.csv"); rw <- rw[rw$studid %in% one, ]
  d <- hlm_data_crossed(l1, rw, r("sim_hcm3_cols.csv"), row_id = "studid", col_id = "tid", clusters = r("sim_hcm3_clusters.csv"), cluster_id = "schid")
  # the MDM file records the design (HCM3 reads it from there)
  out <- withr::local_tempfile(fileext = ".mdm"); write_mdm(d, out)
  expect_true(read_mdm(out)$rows_nested)
  m <- hlm_model_crossed(d, "y") |> level1_crossed(c("year", "trt")) |> level2_crossed("year", row_random = TRUE, col_random = FALSE) |>
    level3_crossed("intercept", random = TRUE) |> level3_crossed("year", random = TRUE)
  f <- run_crossed(m, cumulative = TRUE)
  expect_false(f$cumulative_clusters)
  expect_equal(f$deviance, 6350.535750, tolerance = 1e-9 * 6350)   # HCM3 8.2, "cumulative across columns"
  # with students changing schools the school effects accumulate as well
  d2 <- hlm_data_crossed(r("sim_hcm3_l1.csv"), r("sim_hcm3_rows.csv"), r("sim_hcm3_cols.csv"), row_id = "studid", col_id = "tid", clusters = r("sim_hcm3_clusters.csv"), cluster_id = "schid")
  write_mdm(d2, out); expect_false(read_mdm(out)$rows_nested)
})

test_that("MDM files report the version of HLM that wrote them", {
  out <- withr::local_tempfile(fileext = ".mdm")
  write_mdm(hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id"), out)
  expect_equal(read_mdm(out)$version, 8.2)
  # (HLM 5.x's HLM2 files are read since Dec 4; other modules' older files are refused)
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv")); h2$dist <- as.integer(factor(h2$id)) %% 8 + 1
  h1$dist <- h2$dist[match(h1$id, h2$id)]
  out3 <- withr::local_tempfile(fileext = ".mdm")
  write_mdm(hlm_data(h1, h2, data.frame(dist = 1:8, d = 0), id2 = "id", id3 = "dist"), out3)
  b <- readBin(out3, "raw", file.size(out3)); b[7:10] <- writeBin(5.4, raw(), size = 4, endian = "little")
  old <- withr::local_tempfile(fileext = ".mdm"); writeBin(b, old)
  expect_error(read_mdm(old), "HLM 5.4")
})

test_that("dospatialcorrelation: is read and written", {
  h <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  txt <- write_hlm_command(level2(level1(hlm_model(h, "mathach"), "ses", "group"), "intercept", "sector"), title = "s")
  r <- read_hlm_command(c(txt, "dospatialcorrelation:y"), h)
  expect_true(isTRUE(r$model$spatial))
  expect_false(any(grepl("dospatialcorrelation", unlist(r$warnings))))
})
