# Leckie's (2013, C13.6) three-way multiple-membership multiple-classification model on the
# simulated mmmc example: schools, local authorities and neighbourhoods, each with weights
mmmc <- function() {
  f <- function(n) utils::read.csv(system.file("extdata", paste0("mmmc_", n, ".csv"), package = "hlmsteps"))
  hlm_data_mm(f("students"), c("school1", "school2"), c("wsch1", "wsch2"), member_data = f("schools"), member_id = "school",
              more = list(mm_classification(c("la1", "la2"), c("wla1", "wla2"), data = f("las"), id = "la"),
                          mm_classification(paste0("nbhd", 1:3), paste0("wnb", 1:3), data = f("neighbourhoods"), id = "nbhd")))
}

test_that("the three-way model fits, and its deviance matches a dense computation", {
  d <- mmmc()
  expect_equal(names(d$more), c("LA", "NBHD"))
  s <- hlm_model_mm(d, "score"); s <- level1_mm(s, "ks2", "grand"); s <- level1_mm(s, "female")
  s <- level2_mm(s, "intercept", members = "selective", more = list(LA = list(predictors = "urban"), NBHD = list(predictors = "deprive")))
  f <- run_mm(s)
  expect_equal(f$deviance, 15970.757443, tolerance = 1e-8)
  expect_equal(c(f$sigma2, f$tau_members[1, 1], f$tau_more$LA[1, 1], f$tau_more$NBHD[1, 1]),
               c(41.19380, 7.64491, 1.48549, 3.04690), tolerance = 1e-5)
  b <- f$build; Z <- lapply(b$facs, function(z) as.matrix(z$Z))
  V <- f$sigma2 * diag(b$n) + f$tau_members[1, 1] * tcrossprod(Z$members) + f$tau_more$LA[1, 1] * tcrossprod(Z$LA) +
    f$tau_more$NBHD[1, 1] * tcrossprod(Z$NBHD)
  R <- chol(V); r <- backsolve(R, b$y - b$X %*% f$gamma, transpose = TRUE)
  expect_equal(b$n * log(2 * pi) + 2 * sum(log(diag(R))) + sum(r^2), f$deviance, tolerance = 1e-8)
  out <- capture.output(print(f))
  expect_true(any(grepl("LA, d", out, fixed = TRUE)) && any(grepl("NBHD, f", out, fixed = TRUE)))
  r <- residuals(f, "LA")
  expect_equal(nrow(r), 12); expect_true("la" %in% names(r))
  expect_equal(nrow(residuals(f, "nbhd")), length(d$more$NBHD$units))
})

test_that("an ordinary further classification is one unit per record", {
  st <- utils::read.csv(system.file("extdata", "mmmc_students.csv", package = "hlmsteps"))
  d <- hlm_data_mm(st, c("school1", "school2"), c("wsch1", "wsch2"), more = mm_classification("la1", label = "LA"))
  expect_equal(d$more$LA$wdesc, "one unit per record")
  expect_error(hlm_data_mm(st, c("school1", "school2"), c("wsch1", "wsch2"), more = mm_classification("la2", label = "LA")),
               "has no LA unit")
})

test_that("serve() loads and fits the three-way model", {
  m <- paste0('{"outcome":"score","level1":[{"var":"ks2","center":"grand"}],"equations":[{"coef":"intercept","row":["selective"],"col":[],',
              '"row_random":true,"more":{"LA":{"predictors":["urban"],"random":true},"nbhd":{"predictors":["deprive"],"random":true}}}]}')
  reqs <- c('{"cmd":"load_example","id":1,"example":"mmmc"}', sprintf('{"cmd":"run_crossed","id":2,"data":"data","model":%s}', m),
            sprintf('{"cmd":"residuals_crossed","id":3,"data":"data","model":%s,"level":"NBHD"}', m), '{"cmd":"quit","id":4}')
  out <- textConnection("res", "w", local = TRUE); serve(textConnection(reqs), out); close(out)
  r <- lapply(res, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_equal(vapply(r[[1]]$result$more, `[[`, "", "label"), c("LA", "NBHD"))
  expect_equal(vapply(r[[2]]$result$more, `[[`, "", "label"), c("LA", "NBHD"))
  expect_match(r[[3]]$result$csv, "^\"nbhd\",\"n\"")
})
