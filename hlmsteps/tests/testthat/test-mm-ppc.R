# Multiple-membership models and posterior predictive checks (Dec 5, 2026)

mmx <- function(k) utils::read.csv(system.file("extdata", paste0("mm_", k, ".csv"), package = "hlmsteps"))
mmd <- function() hlm_data_mm(mmx("patients"), paste0("nurse", 1:4), paste0("w", 1:4), member_data = mmx("nurses"),
                              member_id = "nurse", level2 = mmx("clinics"), id2 = "clinic")

test_that("multiple-membership data are checked and summarized", {
  d <- mmd()
  expect_s3_class(d, "hlm_data_mm")
  expect_equal(length(d$units), 100); expect_equal(length(d$clusters), 20)
  expect_equal(range(d$n_members), c(1, 4))
  expect_true(all(abs(rowSums(d$W) - 1) < 1e-12))
  p <- mmx("patients")
  expect_error(hlm_data_mm(p, c("nurse1", "nurseX")), "not in the level-1 file")
  expect_error(hlm_data_mm(p, paste0("nurse", 1:4), paste0("w", 1:3)), "one weight column per member column")
  p2 <- p; p2$nurse1[3] <- NA
  expect_error(hlm_data_mm(p2, "nurse1"), "record 3 has no member unit")
  # equal weights without weight columns
  e <- hlm_data_mm(p, paste0("nurse", 1:4))
  expect_equal(e$W[1, 1:3], rep(1 / 3, 3))
})

test_that("the ML fit agrees with lme4 given the same weighted design", {
  # lme4 with its random-effect design replaced by the weighted one (lFormula, mkLmerDevfun):
  # deviance 10901.23, intercept 67.67399, nurse variance 8.1746, clinic 3.3221, residual 79.3733
  f <- run_mm(hlm_model_mm(mmd(), "satisfy"))
  expect_equal(f$deviance, 10901.228772, tolerance = 1e-8)
  expect_equal(unname(f$gamma), 67.673994, tolerance = 1e-6)
  expect_equal(c(f$tau_members), 8.17464, tolerance = 1e-5); expect_equal(c(f$tau_clusters), 3.32210, tolerance = 1e-5)
  expect_equal(f$sigma2, 79.37330, tolerance = 1e-6)
  s <- level2_mm(level1_mm(hlm_model_mm(mmd(), "satisfy"), "severity", "grand"), members = "exper", clusters = "urban")
  g <- run_mm(s)
  expect_equal(g$deviance, 10622.395931, tolerance = 1e-8)
  expect_equal(unname(g$gamma), c(63.9683853, 0.1538737, 2.7442404, -1.1727754), tolerance = 1e-6)
  r <- residuals(g, "members")
  expect_equal(nrow(r), 100); expect_true(all(r$PSDINTRCPT1 > 0))
  expect_equal(sum(r$n), sum(mmd()$n_members))
  expect_output(print(g), "Multiple-membership model, full maximum likelihood")
})

test_that("non-normal multiple-membership models are fitted by PQL", {
  s <- level1_mm(hlm_model_mm(mmd(), "readmit", family = "bernoulli"), "severity")
  f <- run_mm(s)
  expect_equal(f$method, "PQL"); expect_true(f$converged)
  expect_true(f$gamma[2] > 0)
})

test_that("Bayesian multiple-membership fits take custom priors and give posterior predictive checks", {
  skip_if_not(hlmsteps:::.rust_available())
  s <- level2_mm(hlm_model_mm(mmd(), "satisfy"), members = "exper")
  b <- run_mm(bayesian(s, chains = 2, iter = 150, warmup = 100, priors = bayes_priors(gamma_sd = 50, sigma = c(2, 100), hw_df = 3, hw_scale = 5)))
  expect_equal(b$xc, "mm")
  expect_true(all(c("tau_nurse[INTRCPT1,INTRCPT1]", "tau_clinic[INTRCPT1,INTRCPT1]") %in% b$summary$parameter))
  expect_output(print(b), "inverse-gamma\\(2, 100\\)")
  pc <- posterior_check(b, ndraws = 30)
  expect_equal(pc$units, "CLINIC units"); expect_equal(nrow(pc$table), 6)
  expect_true(all(pc$table$ppp >= 0 & pc$table$ppp <= 1))
  expect_identical(posterior_check(b, ndraws = 30)$table, pc$table)   # seeded
  # new member and clinic units' effects (Dec 5, night): the replicated linear predictors' spread
  # around the fixed part matches tau's
  yn <- posterior_predict(b, 40, "new_units", seed = 2); expect_equal(dim(yn), c(40L, b$n))
  pn <- posterior_check(b, ndraws = 40, type = "new_units"); expect_equal(pn$type, "new_units")
  expect_true(all(pn$table$ppp > 0 & pn$table$ppp < 1))
})

test_that("posterior predictive checks cover HMLM fits", {
  skip_if_not(hlmsteps:::.rust_available())
  x <- function(n) system.file("extdata", n, package = "hlmsteps")
  d <- hlm_data(read.csv(x("sim_hmlm_l1.csv")), read.csv(x("sim_hmlm_l2.csv")), id2 = "id")
  m <- list(outcome = "y", level1 = list(list(var = "time", center = "none")),
            level2 = list(list(coef = "intercept", predictors = list(), random = TRUE), list(coef = "time", predictors = list(), random = FALSE)),
            level1_covariance = list(structure = "unrestricted", occasion = as.list(paste0("ind", 1:5))), estimation = list(method = "ML"))
  b <- run_model(bayesian(hlm_spec_from_list(m, d), chains = 2, iter = 100, warmup = 100))
  pc <- posterior_check(b, ndraws = 20)
  expect_match(pc$units, "persons")
  expect_equal(nrow(posterior_predict(b, 20, seed = 1)), 20)
})

test_that("serve() runs multiple-membership models and posterior predictive checks", {
  m <- '{"outcome":"satisfy","level1":[],"equations":[{"coef":"intercept","row":["exper"],"col":[],"row_random":true,"col_random":true}]}'
  reqs <- c('{"cmd":"load_example","id":1,"example":"mm"}', sprintf('{"cmd":"equations_crossed","id":2,"data":"data","model":%s}', m),
            sprintf('{"cmd":"run_crossed","id":3,"data":"data","model":%s}', m),
            sprintf('{"cmd":"residuals_crossed","id":4,"data":"data","model":%s,"level":"clusters"}', m), '{"cmd":"quit","id":5}')
  out <- textConnection("res", "w", local = TRUE); serve(textConnection(reqs), out); close(out)
  r <- lapply(res, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(r[[1]]$result$mm); expect_equal(r[[1]]$result$units$members, 100)
  expect_match(r[[2]]$result$levels[[2]]$mathml, "<munder><mo>")
  expect_equal(r[[3]]$result$model, "MM"); expect_equal(r[[3]]$result$fixed[[2]]$type, "member")
  expect_match(r[[4]]$result$csv, "^\"clinic\",\"n\",\"EBINTRCPT1\",\"PSDINTRCPT1\"")
})
