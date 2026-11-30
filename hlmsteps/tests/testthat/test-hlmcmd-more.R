# Command files of HMLM, HMLM2, HCM2, HCM3 and HLMHCM, known variances and
# hypotheses. The files written here were run in HLM 8.2 under Wine (Nov 28):
# deviances 5992.717917 (HCM2, HLM at 20,000 iterations), 7278.964190 (HCM3),
# 2725.223607 (HLMHCM), 7615.317448 (HMLM, heterogeneous) and 7678.522004 (HMLM,
# log-linear on TIME and TIME2); the hypothesis tests 21.768991 (HCM2, 2 d.f.),
# 21.648657 and 1.543750 (HMLM). See validation/command_files_nov28.

ex <- function(n) system.file("extdata", n, package = "hlmsteps")
rd <- function(p, k) utils::read.csv(ex(paste0(p, k, ".csv")))
occ <- paste0("ind", 1:5)

test_that("HCM2 command files are written and read back, with hypotheses", {
  d <- hlm_data_crossed(rd("sim_hcm2_", "l1"), rd("sim_hcm2_", "rows"), rd("sim_hcm2_", "cols"), row_id = "nb", col_id = "sch")
  m <- list(outcome = "y", level1 = list(list(var = "x", center = "grand")),
            equations = list(list(coef = "intercept", row = list("deprive"), col = list("quality"), row_random = TRUE, col_random = TRUE,
                                  row_random_predictors = list("deprive")),
                             list(coef = "x", row_random = TRUE, col_random = FALSE)), estimation = list(method = "ML"))
  sp <- crossed_spec_from_list(m, d)
  hyp <- list(list(c(0, 1, 0, 0), c(0, 0, 1, 0)))
  txt <- write_hlm_command(sp, title = "c2", hypotheses = hyp)
  expect_true("level1:Y=INTRCPT1+X,2+RANDOM" %in% txt)
  expect_true("rowcol:INTRCPT1=theta+DEPRIVE(random)+QUALITY(fixed)+randomb+randomc" %in% txt)
  expect_true("rowcol:X=theta+randomb" %in% txt)
  expect_true(all(c("hypoth:y", "GAMMA1:0.000000,1.000000,0.000000,0.000000", "fixdelta:3", "deflection:independent") %in% txt))
  r <- read_hlm_command(txt, d)
  expect_true(r$crossed); expect_equal(r$program, "HCM2")
  expect_identical(crossed_spec_to_list(crossed_spec_from_list(r$model, d)), crossed_spec_to_list(sp))
  expect_equal(r$hypotheses, hyp)
  expect_length(r$warnings, 0)
  # an untagged predictor is fixed, as in HCM2; ",2" centers it around the mean over row units
  r2 <- read_hlm_command(sub("DEPRIVE\\(random\\)", "DEPRIVE,2", txt), d)
  expect_length(r2$model$equations[[1]]$row_random_predictors, 0)
  expect_length(r2$warnings, 0)
  expect_identical(toupper(unlist(r2$model$unit_center)), "DEPRIVE")
  expect_true(any(grepl("DEPRIVE(fixed),2", write_hlm_command(crossed_spec_from_list(r2$model, d), title = "c2"), fixed = TRUE)))
  # the file of another kind of program
  expect_error(read_hlm_command(txt, hlm_data(utils::read.csv(ex("hsb1.csv")), utils::read.csv(ex("hsb2.csv")), id2 = "id")), "cross-classified")
  f <- run_crossed(crossed_spec_from_list(r$model, d))
  expect_equal(f$deviance, 5992.717917, tolerance = 1e-6)
  expect_equal(unname(test_fixed(f, rbind(c(0, 1, 0, 0), c(0, 0, 1, 0)))$chisq["model"]), 21.768991, tolerance = 1e-5)
})

test_that("HCM3 and HLMHCM command files are written and read back", {
  d3 <- hlm_data_crossed(rd("sim_hcm3_", "l1"), rd("sim_hcm3_", "rows"), rd("sim_hcm3_", "cols"), row_id = "studid", col_id = "tid",
                         clusters = rd("sim_hcm3_", "clusters"), cluster_id = "schid")
  m3 <- list(outcome = "y", level1 = list(list(var = "year", center = "none")),
             equations = list(list(coef = "intercept", row = list("female"), row_random = TRUE, col_random = TRUE,
                                   l3 = list(list(l2coef = "intercept", predictors = list("sector"), random = TRUE), list(l2coef = "female", predictors = list("sector")))),
                              list(coef = "year", col_random = TRUE, l3 = list(list(l2coef = "intercept", random = FALSE)))),
             estimation = list(method = "ML", cumulative = FALSE))
  s3 <- crossed_spec_from_list(m3, d3)
  t3 <- write_hlm_command(s3)
  expect_true(all(c("rowcol:INTRCPT1=theta+FEMALE(fixed)+randomb+randomc", "clus:theta=ICPTCLUS+SECTOR(fixed)+randomd",
                    "clus:FEMALE=ICPTCLUS+SECTOR(fixed)", "rowcol:YEAR=theta+randomc", "clus:theta=ICPTCLUS", "resclus:n") %in% t3))
  r3 <- read_hlm_command(t3, d3)
  expect_equal(r3$program, "HCM3")
  expect_identical(crossed_spec_to_list(crossed_spec_from_list(r3$model, d3)), crossed_spec_to_list(s3))
  # clus: lines are attached by position, as HCM3 does
  r3b <- read_hlm_command(sub("clus:FEMALE=", "clus:SEX=", t3), d3)
  expect_match(unlist(r3b$warnings), "as HCM3 does", all = FALSE)
  expect_equal(run_crossed(crossed_spec_from_list(r3$model, d3))$deviance, 7278.964190, tolerance = 1e-8)

  dh <- hlm_data_crossed(rd("sim_hlmhcm_", "l1"), rd("sim_hlmhcm_", "rows"), rd("sim_hlmhcm_", "cols"), row_id = "schid", col_id = "nid",
                         level2 = rd("sim_hlmhcm_", "l2"), id2 = "studid")
  mh <- list(outcome = "math", level1 = list(list(var = "age8", center = "none")),
             equations = list(list(coef = "intercept", l2 = list("female"), l2_center = "grand", l2_random = TRUE, row = list("schpov"),
                                   row_random = TRUE, col_random = TRUE, rc = list(list(l2coef = "female", col = list("disadv")))),
                              list(coef = "age8", l2_random = TRUE, row_random = FALSE, col_random = FALSE)), estimation = list(method = "ML"))
  sh <- crossed_spec_from_list(mh, dh)
  th <- write_hlm_command(sh)
  expect_true(all(c("level2:INTRCPT1=INTRCPT2+FEMALE,2+random", "rowcol:INTRCPT2=theta+SCHPOV(fixed)+randomb+randomc",
                    "rowcol:FEMALE=theta+DISADV(fixed)", "level2:AGE8=INTRCPT2+random", "rowcol:INTRCPT2=theta", "fixomega:3") %in% th))
  rh <- read_hlm_command(th, dh)
  expect_equal(rh$program, "HLMHCM")
  expect_identical(crossed_spec_to_list(crossed_spec_from_list(rh$model, dh)), crossed_spec_to_list(sh))
  expect_equal(run_crossed(crossed_spec_from_list(rh$model, dh))$deviance, 2725.223607, tolerance = 1e-6)
})

test_that("HMLM and HMLM2 command files carry the level-1 covariance model", {
  d <- hlm_data(rd("sim_hmlm_", "l1"), rd("sim_hmlm_", "l2"), id2 = "id")
  m <- list(outcome = "y", level1 = list(list(var = "time", center = "none")),
            level2 = list(list(coef = "intercept", predictors = list("female"), random = TRUE), list(coef = "time", random = TRUE)),
            level1_covariance = list(structure = "loglinear", occasion = as.list(occ), variance_predictors = list("time", "time2")),
            estimation = list(method = "ML"))
  sp <- hlm_spec_from_list(m, d)
  txt <- write_hlm_command(sp, hypotheses = list(list(c(0, 1, 0))))
  expect_true(all(c("R_E_MODEL:LOGLIN/TIME,TIME2", "lvr:n", "hypoth:y", "GAMMA1:0.000000,1.000000,0.000000") %in% txt))
  expect_error(read_hlm_command(txt, d), "occasion indicators")
  r <- read_hlm_command(txt, d, occasion = occ)
  expect_equal(r$model$level1_covariance$structure, "loglinear")
  expect_equal(unlist(r$model$level1_covariance$variance_predictors), c("time", "time2"))
  expect_equal(r$hypotheses, list(list(c(0, 1, 0))))
  f <- run_model(hlm_spec_from_list(r$model, d))
  expect_equal(f$deviance, 7678.522004, tolerance = 1e-9)
  for (st in c("unrestricted", "homogeneous", "heterogeneous", "ar1")) {
    m$level1_covariance$structure <- st
    r <- read_hlm_command(write_hlm_command(hlm_spec_from_list(m, d)), d, occasion = occ)
    expect_equal(r$model$level1_covariance$structure, st)
  }
  d3 <- hlm_data(rd("sim_hmlm_", "l1"), rd("sim_hmlm_", "l2"), rd("sim_hmlm_", "l3"), id2 = "id", id3 = "schid")
  m3 <- m; m3$level1_covariance$structure <- "ar1"; m3$level1_covariance$variance_predictors <- NULL
  t3 <- write_hlm_command(hlm_spec_from_list(m3, d3))
  expect_true(all(c("fixtau2:3", "fixtau3:3", "R_E_MODEL:AUTOREG", "resfil3:n") %in% t3))
  expect_equal(.cmd_program(hlm_spec_from_list(m3, d3)), "HMLM2")
})

test_that("known level-1 variances and GAMMA lines are read from HLM2 files", {
  l1 <- utils::read.csv(ex("hsb1.csv")); l1$v <- 1 + (seq_len(nrow(l1)) %% 3)
  d <- hlm_data(l1, utils::read.csv(ex("hsb2.csv")), id2 = "id")
  sp <- known_variance(level2(level1(hlm_model(d, "mathach"), "ses", "group"), "intercept", "sector"), "v")
  txt <- write_hlm_command(sp, hypotheses = list(list(c(0, 1, 0)), list(c(1, 0, 0), c(0, 0, 1))))
  expect_true("varianceknown:V" %in% txt)
  r <- read_hlm_command(txt, d)
  expect_equal(r$model$known_variance, "v")
  expect_equal(r$hypotheses, list(list(c(0, 1, 0)), list(c(1, 0, 0), c(0, 0, 1))))
  expect_false(any(grepl("varianceknown|hypoth", unlist(r$warnings))))
})

test_that("three- and four-level command files use HLM3's and HLM4's own keywords, so batch runs don't stop to ask", {
  # HLM3 and HLM4 don't read fixtau:, and in batch mode they ask about residual files and
  # LVR when the file doesn't mention them (found Nov 29; runs of these files in HLM 8.2: no questions)
  r4 <- function(k) read.csv(system.file("extdata", paste0("sim4_l", k, ".csv"), package = "hlmsteps"))
  d3 <- hlm_data(r4(1), r4(2), r4(3), id2 = "stid", id3 = "clid")
  d4 <- hlm_data(r4(1), r4(2), r4(3), id2 = "stid", id3 = "clid", level4 = r4(4), id4 = "schid")
  t3 <- write_hlm_command(hlm_model(d3, "y") |> level1("time"))
  expect_true(all(c("fixtau2:3", "fixtau3:3", "level3weight:none", "resfil3:n", "lvr-beta:n") %in% t3))
  expect_false(any(c("fixtau:3", "lvr:n") %in% t3))
  l1 <- r4(1); l1$yb <- as.numeric(l1$y > 12)
  t3b <- write_hlm_command(hlm_model(hlm_data(l1, r4(2), r4(3), id2 = "stid", id3 = "clid"), "yb") |> outcome_distribution("bernoulli"))
  expect_true(all(c("fixtau2:3", "resfil3:n", "lvr-beta:n") %in% t3b))
  t4 <- write_hlm_command(hlm_model(d4, "y") |> level1("time"))
  expect_true(all(c("fixtaupi:3", "fixtaubeta:3", "fixtaugamma:3", "level4weight:none", "resfil3:n", "resfil4:n") %in% t4))
  expect_false(any(grepl("^(fixtau|lvr):", t4)))
  t2 <- write_hlm_command(hlm_model(hlm_data(r4(1), r4(2), id2 = "stid"), "y"))
  expect_true(all(c("fixtau:3", "lvr:n") %in% t2)); expect_false("resfil3:n" %in% t2)
  # and they read back
  expect_length(read_hlm_command(t3, d3)$ignored, 0)
})
