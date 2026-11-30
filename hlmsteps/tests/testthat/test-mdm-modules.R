# MDM files made by HLM 8.2's other modules (HMLM, HMLM2, HLM4, HCM2, HCM3, HLMHCM, and
# HLM2 with a spatial dependence file) from small simulated data sets (the m_*.txt files)
fx <- function(f) test_path("fixtures", f)
src <- function(f) read.csv(fx(paste0("m_", f, ".txt")))
same <- function(a, b) expect_equal(unname(as.matrix(a)), unname(as.matrix(b)), ignore_attr = TRUE)

test_that("read_mdm reads HMLM and HMLM2 files", {
  m <- read_mdm(fx("shm.mdm")); s <- src("hm1")
  expect_equal(m$type, "hmlm"); expect_equal(m$occasion, paste0("IND", 1:5))
  same(m$level1[, -1], s[, -(1:2)]); same(m$level2, src("hm2")[, -1])
  m <- read_mdm(fx("shm2.mdm"))
  expect_equal(m$type, "hmlm2")
  same(m$level1[, 1:2], s[, 1:2]); same(m$level1[, -(1:2)], s[, -(1:2)])
  same(m$level2, src("hm2")); same(m$level3, src("hm3"))
  d <- hlm_data_mdm(fx("shm2.mdm"))
  a <- hlm_model(d, "Y") |> level1("TIME") |> level1_covariance("homogeneous", d$mdm_occasion, compare = FALSE) |> run_model()
  b <- hlm_model(hlm_data(s, src("hm2"), src("hm3"), id2 = "id", id3 = "schid"), "y") |> level1("time") |>
    level1_covariance("homogeneous", paste0("ind", 1:5), compare = FALSE) |> run_model()
  expect_equal(a$deviance, b$deviance, tolerance = 1e-8)
})

test_that("read_mdm reads HLM4 files", {
  m <- read_mdm(fx("sh4.mdm"))
  expect_equal(m$type, "hlm4")
  same(m$level1, src("h4l1")); same(m$level2, src("h4l2")); same(m$level3, src("h4l3")); same(m$level4, src("h4l4"))
  a <- hlm_model(hlm_data_mdm(fx("sh4.mdm")), "Y") |> level1("TIME") |> level2(predictors = "FEMALE") |> run_model()
  b <- hlm_model(hlm_data(src("h4l1"), src("h4l2"), src("h4l3"), id2 = "stid", id3 = "clid", level4 = src("h4l4"), id4 = "schid"), "y") |>
    level1("time") |> level2(predictors = "female") |> run_model()
  expect_equal(a$deviance, b$deviance, tolerance = 1e-8)
})

test_that("read_mdm reads HCM2 files, with missing values kept", {
  m <- read_mdm(fx("scc_miss.mdm")); s <- src("cc1m")
  expect_equal(m$type, "hcm2"); expect_equal(m$missing, "keep")
  a <- m$level1[order(m$level1$ROWID, m$level1$COLID), ]; b <- s[order(s$nb, s$sch), ]
  same(a, b); expect_equal(sum(is.na(a)), 2)
  same(m$rows, src("ccr")); same(m$cols, src("ccc"))
})

test_that("read_mdm reads HCM3 and HLMHCM files", {
  m <- read_mdm(fx("sc3.mdm")); s <- src("c3l1")
  expect_equal(m$type, "hcm3")
  same(m$level1[order(m$level1$ROWID, m$level1$COLID), c("ROWID", "CLUSID", "COLID", "Y", "YEAR", "TRT")], s[order(s$studid, s$tid), ])
  same(m$rows, src("c3row")); same(m$cols, src("c3col")); same(m$clusters, src("c3clus"))
  a <- hlm_model_crossed(hlm_data_mdm(fx("sc3.mdm")), "Y") |> level1_crossed("YEAR") |> run_crossed()
  b <- hlm_model_crossed(hlm_data_crossed(s, src("c3row"), src("c3col"), "studid", "tid", src("c3clus"), "schid"), "y") |>
    level1_crossed("year") |> run_crossed()
  expect_equal(a$deviance, b$deviance, tolerance = 1e-8)
  m <- read_mdm(fx("shh.mdm"))
  expect_equal(m$type, "hlmhcm")
  same(m$level1, src("hh1")); same(m$level2, src("hh2")); same(m$rows, src("hhrow")); same(m$cols, src("hhcol"))
  a <- hlm_model_crossed(hlm_data_mdm(fx("shh.mdm")), "MATH") |> level1_crossed("AGE8") |> run_crossed()
  b <- hlm_model_crossed(hlm_data_crossed(src("hh1"), src("hhrow"), src("hhcol"), "schid", "nid", level2 = src("hh2"), id2 = "studid"), "math") |>
    level1_crossed("age8") |> run_crossed()
  expect_equal(a$deviance, b$deviance, tolerance = 1e-8)
})

test_that("read_mdm reads HLM2 files with a spatial dependence file", {
  m <- read_mdm(fx("ssp.mdm"))
  expect_equal(m$type, "hlm2")
  same(m$level1, src("sp1")); nb <- src("spn"); nb[nb == 0] <- NA; same(m$neighbors, nb)
  d <- hlm_data_mdm(fx("ssp.mdm"))
  a <- hlm_model(d, "Y") |> level1("X") |> spatial(d$mdm_neighbors) |> run_model()
  b <- hlm_model(hlm_data(src("sp1"), src("sp2"), id2 = "id"), "y") |> level1("x") |> spatial(src("spn")) |> run_model()
  expect_equal(a$deviance, b$deviance, tolerance = 1e-8)
})
