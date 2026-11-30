hsb <- function() hlm_data(read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                           read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")

test_that("read_hlm_command() reads a dialog-style HLM2 command file, constraints included", {
  d <- hsb()
  r <- read_hlm_command(test_path("fixtures", "hsb_lab.hlm"), d)
  expect_equal(r$mdm, "C:\\data\\hsb.mdm"); expect_equal(r$title, "lab")
  m <- r$model
  expect_equal(m$outcome, "mathach")
  expect_equal(m$level1[[1]], list(var = "ses", center = "group"))
  expect_equal(m$level2[[1]]$center[[1]], "grand")
  expect_true(m$level2[[2]]$random)
  expect_equal(m$estimation$method, "ML")
  expect_equal(m$constraints, list(list("01", "11")))
  f <- run_model(hlm_spec_from_list(m, d))
  ref <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", "grand", random = TRUE) |>
    level2("ses", "sector", random = TRUE) |> estimation("ML") |> constrain_fixed(c("01", "11"))
  expect_equal(f$deviance, run_model(ref)$deviance, tolerance = 1e-8)
})

test_that("write_hlm_command() round-trips two- and three-level models and puts level-3 lines after their level-2 line", {
  d <- hsb()
  s <- hlm_model(d, "mathach") |> level1(c("female", "ses"), "group") |> level2("intercept", c("sector", "size"), c("none", "grand"), random = TRUE) |>
    level2("ses", "sector", random = TRUE) |> outcome_distribution("normal")
  w <- write_hlm_command(s)
  expect_equal(w[1], "level1:MATHACH=INTRCPT1+FEMALE,1+SES,1+RANDOM")
  expect_equal(.equations(hlm_spec_from_list(read_hlm_command(w, d)$model, d)), .equations(s))
  e <- hlm_data(read.csv(system.file("extdata", "eg1.csv.gz", package = "hlmsteps")), read.csv(system.file("extdata", "eg2.csv.gz", package = "hlmsteps")),
                read.csv(system.file("extdata", "eg3.csv", package = "hlmsteps")), id2 = "childid", id3 = "schoolid")
  s3 <- hlm_model(e, "math") |> level1("year") |> level2("intercept", "black", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE) |> level3("year", "intercept", "lowinc", "grand", random = TRUE)
  w3 <- write_hlm_command(s3)
  expect_equal(w3[2:5], c("level2:INTRCPT1=INTRCPT2+BLACK+random/", "level3:INTRCPT2=INTRCPT3+LOWINC,2+random/",
                          "level3:BLACK=INTRCPT3/", "level2:YEAR=INTRCPT2+random/"))
  expect_equal(.equations(hlm_spec_from_list(read_hlm_command(w3, e)$model, e)), .equations(s3))
})

test_that("read_hlm_command() follows HLM's rules for misplaced lines and says so", {
  e <- hlm_data(read.csv(system.file("extdata", "eg1.csv.gz", package = "hlmsteps")), read.csv(system.file("extdata", "eg2.csv.gz", package = "hlmsteps")),
                read.csv(system.file("extdata", "eg3.csv", package = "hlmsteps")), id2 = "childid", id3 = "schoolid")
  # every level-3 line after the level-2 lines: HLM3 gives them all to the last level-2 equation
  txt <- c("level1:MATH=INTRCPT1+YEAR+RANDOM", "level2:INTRCPT1=INTRCPT2+random/", "level2:YEAR=INTRCPT2+random/",
           "level3:INTRCPT2=INTRCPT3+LOWINC,2+random/", "level3:INTRCPT2=INTRCPT3+random/")
  r <- read_hlm_command(txt, e)
  expect_true(any(grepl("overwrite", unlist(r$warnings))))
  # level-2 lines out of the level-1 order
  d <- hsb()
  r2 <- read_hlm_command(c("level1:MATHACH=INTRCPT1+FEMALE+SES+RANDOM", "level2:INTRCPT1=INTRCPT2+random/",
                           "level2:SES=INTRCPT2+SECTOR/", "level2:FEMALE=INTRCPT2/"), d)
  expect_true(any(grepl("by position", unlist(r2$warnings))))
  expect_error(read_hlm_command(c("level1:NOPE=INTRCPT1+RANDOM", "level2:INTRCPT1=INTRCPT2+random/"), d), "not a level-1 variable")
})
