# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

test_that("a model spec survives the round trip through JSON", {
  skip_if_not_installed("jsonlite")
  h1 <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  h2 <- read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps"))
  d <- hlm_data(h1, h2, id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |>
    level2("ses", c("sector", "meanses"), center = c("none", "grand"), random = TRUE) |> estimation("ML")
  js <- jsonlite::toJSON(hlm_spec_to_list(s), auto_unbox = TRUE)
  s2 <- hlm_spec_from_list(jsonlite::fromJSON(js, simplifyVector = FALSE), d)
  expect_identical(.equations(s), .equations(s2))
  expect_identical(s2$settings$method, "ML")
  # the same with jsonlite's default simplification (arrays of objects become data frames)
  s3 <- hlm_spec_from_list(jsonlite::fromJSON(js), d)
  expect_identical(.equations(s), .equations(s3))
})

test_that("serve() answers load_data, equations and run as the R functions do", {
  skip_if_not_installed("jsonlite")
  f1 <- system.file("extdata", "hsb1.csv", package = "hlmsteps")
  f2 <- system.file("extdata", "hsb2.csv", package = "hlmsteps")
  model <- list(outcome = "mathach", level1 = list(list(var = "ses", center = "group")),
                level2 = list(list(coef = "intercept", predictors = list("sector"), random = TRUE),
                              list(coef = "ses", predictors = list("sector"), random = TRUE)))
  reqs <- c(jsonlite::toJSON(list(id = 1, cmd = "ping"), auto_unbox = TRUE),
            jsonlite::toJSON(list(id = 2, cmd = "load_data", name = "hsb", level1 = f1, level2 = f2, id2 = "id"), auto_unbox = TRUE),
            jsonlite::toJSON(list(id = 3, cmd = "equations", data = "hsb", model = model), auto_unbox = TRUE),
            jsonlite::toJSON(list(id = 4, cmd = "run", data = "hsb", model = model), auto_unbox = TRUE),
            jsonlite::toJSON(list(id = 5, cmd = "run", data = "hsb", model = list(outcome = "nosuch")), auto_unbox = TRUE),
            jsonlite::toJSON(list(id = 6, cmd = "quit"), auto_unbox = TRUE))
  inf <- tempfile(); writeLines(reqs, inf)
  out <- textConnection("res", "w", local = TRUE)
  serve(inf, out); close(out)
  r <- lapply(res, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_length(r, 6)
  expect_true(all(vapply(r[c(1:4, 6)], function(x) isTRUE(x$ok), TRUE)))
  expect_equal(r[[2]]$result$level2$n, 160)
  expect_true(r[[3]]$result$structured)
  expect_match(r[[3]]$result$combined$mathml, "<math")
  d <- hlm_data(read.csv(f1), read.csv(f2), id2 = "id")
  fit <- run_model(hlm_spec_from_list(model, d))
  got <- vapply(r[[4]]$result$fixed, function(x) x$coefficient, 0)
  expect_equal(got, unname(fit$gamma), tolerance = 1e-12)
  expect_equal(r[[4]]$result$deviance, fit$deviance, tolerance = 1e-10)
  expect_false(r[[5]]$ok)
  expect_match(r[[5]]$error, "level-1 variable")
})

test_that("hlm_results() gives population-average tables for a Bernoulli model", {
  d <- hlm_data(read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  x <- list(outcome = "minority", distribution = list(family = "bernoulli"),
            estimation = list(method = "PQL", compat = TRUE))
  f <- run_model(hlm_spec_from_list(x, d))
  r <- hlm_results(f)
  expect_equal(r$family, "bernoulli")
  expect_length(r$fixed_pa, 1)
  expect_equal(r$fixed_pa[[1]]$coefficient, unname(f$population_average$gamma[1]))
  expect_null(r$deviance)
})

test_that("serve() loads the three-level EG example", {
  inp <- textConnection(c('{"cmd":"load_example","id":1,"example":"eg"}', '{"cmd":"quit","id":2}'))
  out <- textConnection("res", "w", local = TRUE)
  serve(inp, out); close(out)
  r <- jsonlite::fromJSON(res[1], simplifyVector = FALSE)
  expect_true(r$ok)
  expect_equal(r$result$level3$n, 60)
})

test_that("serve() writes residual files and graph lines from the model just run", {
  m <- '{"outcome":"mathach","level1":[{"var":"ses","center":"group"}],"level2":[{"coef":"intercept","predictors":["sector"],"center":["none"],"random":true},{"coef":"ses","predictors":[],"center":[],"random":false}],"estimation":{"method":"REML","compat":true}}'
  reqs <- c('{"cmd":"load_example","id":1}', sprintf('{"cmd":"run","id":2,"model":%s}', m),
            sprintf('{"cmd":"residuals","id":3,"model":%s,"level":"level2"}', m),
            sprintf('{"cmd":"graph","id":4,"model":%s,"x":"ses","at":{"sector":[0,1]},"points":3}', m),
            '{"cmd":"quit","id":5}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  r3 <- jsonlite::fromJSON(out[3])$result
  expect_equal(r3$rows, 160)
  d <- utils::read.csv(text = r3$csv)
  d2 <- hlm_data(read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                 read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_spec_from_list(jsonlite::fromJSON(m, simplifyVector = FALSE), d2))
  expect_equal(d$EBINTRCPT1, residuals(f)$EBINTRCPT1, tolerance = 1e-10)
  g <- jsonlite::fromJSON(out[4], simplifyVector = FALSE)$result
  expect_length(g$lines, 2)
  expect_equal(g$lines[[1]]$label, "SECTOR = 0")
  # SES is group-mean centered: the x axis spans the deviations from the school means
  expect_equal(g$lines[[1]]$x[[1]], -3.650741, tolerance = 1e-6)
})

test_that("serve() tests a general linear hypothesis about the fixed effects", {
  m <- '{"outcome":"mathach","level1":[{"var":"ses","center":"group"}],"level2":[{"coef":"intercept","predictors":["sector"],"center":["none"],"random":true},{"coef":"ses","predictors":["sector"],"center":["none"],"random":false}],"estimation":{"method":"REML","compat":true}}'
  reqs <- c('{"cmd":"load_example","id":1}',
            sprintf('{"cmd":"test","id":2,"model":%s,"contrasts":[[0,1,0,0],[0,0,0,1]]}', m), '{"cmd":"quit","id":3}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  r <- jsonlite::fromJSON(out[2])$result
  d <- hlm_data(read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_spec_from_list(jsonlite::fromJSON(m, simplifyVector = FALSE), d))
  h <- test_fixed(f, rbind(c(0, 1, 0, 0), c(0, 0, 0, 1)))
  expect_equal(r$df, 2)
  expect_equal(r$chisq$model, unname(h$chisq["model"]), tolerance = 1e-10)
  expect_equal(r$chisq$robust, unname(h$chisq["robust"]), tolerance = 1e-10)
})

test_that("serve() gives data and level-1 equation lines by unit", {
  m <- '{"outcome":"mathach","level1":[{"var":"ses","center":"group"}],"level2":[{"coef":"intercept","predictors":[],"center":[],"random":true},{"coef":"ses","predictors":[],"center":[],"random":true}],"estimation":{"method":"REML","compat":true}}'
  reqs <- c('{"cmd":"load_example","id":1}',
            '{"cmd":"graph_units","id":2,"kind":"data","x":"ses","y":"mathach","n":5}',
            sprintf('{"cmd":"graph_units","id":3,"kind":"level1","model":%s,"x":"ses","n":4}', m), '{"cmd":"quit","id":4}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  a <- jsonlite::fromJSON(out[2], simplifyVector = FALSE)$result
  b <- jsonlite::fromJSON(out[3], simplifyVector = FALSE)$result
  expect_length(a$lines, 5)
  expect_length(b$lines, 4)
  expect_equal(a$y, "MATHACH")
})

test_that("serve() fits a model by Bayesian estimation", {
  m <- '{"outcome":"mathach","level1":[],"level2":[{"coef":"intercept","predictors":["sector"],"center":["none"],"random":true}],"estimation":{"method":"REML","compat":true}}'
  reqs <- c('{"cmd":"load_example","id":1}',
            sprintf('{"cmd":"bayes","id":2,"model":%s,"chains":2,"iter":200,"warmup":100,"ic":true}', m), '{"cmd":"quit","id":3}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  r <- jsonlite::fromJSON(out[2], simplifyVector = FALSE)
  expect_true(r$ok)
  expect_length(r$result$fixed, 2)
  expect_equal(r$result$fixed[[2]]$mean, 2.8, tolerance = 0.3)
  expect_true(any(vapply(r$result$variance, function(v) v$parameter == "sigma2", TRUE)))
  expect_length(r$result$ic$pointwise, 160)
  expect_equal(r$result$ic$looic, -2 * sum(unlist(r$result$ic$pointwise)), tolerance = 1e-8)
})

test_that("the JSON spec carries weights, the level-1 variance model and exploratory candidates", {
  d <- hlm_data(read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  x <- list(outcome = "mathach", level1 = list(list(var = "ses", center = "group")),
            level2 = list(list(coef = "intercept", predictors = list(), center = list(), random = TRUE, explore = list("meanses", "size"))),
            level1_variance = list("female", "minority"), estimation = list(method = "REML", compat = TRUE))
  s <- hlm_spec_from_list(x, d)
  expect_equal(s$settings$hetero, c("female", "minority"))
  expect_equal(s$settings$method, "ML")
  back <- hlm_spec_to_list(s)
  expect_equal(unlist(back$level1_variance), c("female", "minority"))
  expect_equal(unlist(back$level2[[1]]$explore), c("meanses", "size"))
  r <- hlm_results(run_model(s))
  expect_equal(r$level1_variance$df, 2)
  x$level1_variance <- NULL
  r <- hlm_results(run_model(hlm_spec_from_list(x, d)))
  expect_length(r$exploratory, 2)
  expect_equal(r$exploratory[[1]]$predictor, "MEANSES")
  w <- hlm_spec_from_list(list(outcome = "mathach", weights = list(level2 = "size")), d)
  expect_equal(w$settings$weights$level2, "size")
})

test_that("residuals and the exploratory analysis work with a heterogeneous level-1 variance", {
  d <- hlm_data(read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |>
                   level2("intercept", explore = c("meanses", "size")) |> level1_variance("female"))
  r <- residuals(f)
  expect_equal(nrow(r), 160)
  expect_false(anyNA(r$EBINTRCPT1))
  # the EB posterior with each case's sigma^2, by hand for the first school
  b <- f$build; i <- which(b$g2 == 1); Z <- b$Z2[i, , drop = FALSE]
  V <- Z %*% f$tau2 %*% t(Z) + diag(unname(f$hetero$sigma2_i[i]))
  e <- b$y[i] - drop(b$X[i, , drop = FALSE] %*% f$gamma)
  expect_equal(r$EBINTRCPT1[1], unname(drop(f$tau2 %*% t(Z) %*% solve(V, e)))[1], tolerance = 1e-10)
  expect_equal(nrow(exploratory(f)), 2)
})

test_that("serve() keeps records with missing values and imputes them", {
  dir <- tempfile(); dir.create(dir)
  h1 <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  set.seed(3); h1$ses[runif(nrow(h1)) < 0.15] <- NA
  write.csv(h1, file.path(dir, "l1.csv"), row.names = FALSE)
  file.copy(system.file("extdata", "hsb2.csv", package = "hlmsteps"), file.path(dir, "l2.csv"))
  m <- '{"outcome":"mathach","level1":[{"var":"ses","center":"grand"}],"level2":[{"coef":"intercept","predictors":["sector"],"center":["none"],"random":true},{"coef":"ses","predictors":[],"center":[],"random":false}],"estimation":{"method":"REML","compat":true}}'
  reqs <- c(sprintf('{"cmd":"load_data","id":1,"level1":"%s","level2":"%s","id2":"id","missing":"keep"}', file.path(dir, "l1.csv"), file.path(dir, "l2.csv")),
            sprintf('{"cmd":"run","id":2,"model":%s}', m),
            sprintf('{"cmd":"impute","id":3,"model":%s,"m":3,"method":"ml"}', m), '{"cmd":"quit","id":4}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  a <- jsonlite::fromJSON(out[1], simplifyVector = FALSE)$result
  expect_equal(a$missing, "keep")
  expect_lt(a$level1$variables[[3]]$n, 7185)
  r2 <- jsonlite::fromJSON(out[2], simplifyVector = FALSE)$result
  r3 <- jsonlite::fromJSON(out[3], simplifyVector = FALSE)$result
  expect_lt(r2$n, 7185)                 # listwise deletion, model by model
  expect_equal(r3$n, 7185)              # every record, imputed
  expect_equal(r3$imputation$m, 3)
})

test_that("the JSON spec carries the estimation settings", {
  d <- hlm_data(read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  x <- list(outcome = "mathach", level1 = list(list(var = "ses", center = "group")),
            level2 = list(list(coef = "intercept", predictors = list(), center = list(), random = TRUE),
                          list(coef = "ses", predictors = list(), center = list(), random = TRUE)),
            estimation = list(method = "ML", tau = "diagonal", bayes_modal = TRUE, compat = TRUE))
  s <- hlm_spec_from_list(x, d)
  expect_equal(s$settings$tau, "diagonal")
  expect_true(s$settings$modal)
  back <- hlm_spec_to_list(s)$estimation
  expect_equal(back$tau, "diagonal"); expect_true(back$bayes_modal)
  b <- hlm_spec_from_list(list(outcome = "minority", distribution = list(family = "bernoulli"),
                               estimation = list(method = "AGQ", points = 9, taylor = 2)), d)
  expect_equal(b$settings$agq_points, 9L); expect_equal(b$settings$taylor, 2L)
})

test_that("HMLM models go through the JSON interface", {
  x <- function(n) system.file("extdata", n, package = "hlmsteps")
  d <- hlm_data(read.csv(x("sim_hmlm_l1.csv")), read.csv(x("sim_hmlm_l2.csv")), id2 = "id")
  m <- list(outcome = "y", level1 = list(list(var = "time", center = "none"), list(var = "time2", center = "none")),
            level2 = list(list(coef = "intercept", predictors = list("female"), center = list("none"), random = TRUE),
                          list(coef = "time", predictors = list("female"), center = list("none"), random = TRUE),
                          list(coef = "time2", predictors = list(), center = list(), random = FALSE)),
            level1_covariance = list(structure = "heterogeneous", occasion = as.list(paste0("ind", 1:5))),
            estimation = list(method = "ML", compat = TRUE))
  s <- hlm_spec_from_list(m, d)
  expect_equal(hlm_spec_to_list(s)$level1_covariance$structure, "heterogeneous")
  r <- hlm_results(run_model(s))
  expect_equal(r$hmlm$parameters[[1]]$estimate, 0.21193, tolerance = 1e-4)    # HLM's HMLM
  expect_equal(vapply(r$hmlm$comparison, `[[`, 0, "deviance"), c(7546.846363, 7665.963721, 7615.317445), tolerance = 1e-7)
  expect_length(r$hmlm$delta, 5)
  expect_equal(r$deviance, 7615.317445, tolerance = 1e-8)          # as HMLM prints it
})

test_that("cross-classified (HCM2) models go through the JSON interface", {
  m <- '{"outcome":"y","level1":[{"var":"x","center":"none"}],"equations":[{"coef":"intercept","row":["deprive"],"col":["quality"],"row_random":true,"col_random":true},{"coef":"x","row":["deprive"],"col":[],"row_random":false,"col_random":true}],"estimation":{"method":"ML"}}'
  reqs <- c('{"cmd":"load_example","id":1,"example":"hcm2"}', sprintf('{"cmd":"run_crossed","id":2,"model":%s}', m),
            sprintf('{"cmd":"residuals_crossed","id":3,"model":%s,"level":"col"}', m), '{"cmd":"quit","id":4}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  a <- jsonlite::fromJSON(out[1], simplifyVector = FALSE)$result
  expect_true(a$crossed); expect_equal(a$rows$n, 60); expect_equal(a$cols$n, 15)
  r <- jsonlite::fromJSON(out[2], simplifyVector = FALSE)$result
  expect_equal(r$deviance, 5964.731655, tolerance = 1e-7)                 # HCM2
  expect_equal(vapply(r$fixed, `[[`, 0, "df"), c(1910, 58, 12, 1910, 58))
  expect_equal(vapply(r$variance, function(v) v$chisq, 0), c(828.48518, 681.86102, 59.12300), tolerance = 1e-6)
  expect_equal(r$fixed[[3]]$type, "col")
  expect_length(r$tau_row$values[[1]], 1)
  co <- read.csv(text = jsonlite::fromJSON(out[3])$result$csv)
  expect_equal(co$EB0[1], 1.115994, tolerance = 1e-6)                     # HCM2's column residual file
  s <- crossed_spec_from_list(jsonlite::fromJSON(m, simplifyVector = FALSE),
         hlm_data_crossed(read.csv(system.file("extdata", "sim_hcm2_l1.csv", package = "hlmsteps")),
                          read.csv(system.file("extdata", "sim_hcm2_rows.csv", package = "hlmsteps")),
                          read.csv(system.file("extdata", "sim_hcm2_cols.csv", package = "hlmsteps")), row_id = "nb", col_id = "sch"))
  expect_equal(crossed_spec_to_list(s)$equations[[2]]$coef, "x")
})

test_that("serve() gives box plots by unit and the residual scatter", {
  m <- '{"outcome":"mathach","level1":[{"var":"ses","center":"group"}],"level2":[{"coef":"intercept","predictors":[],"center":[],"random":true},{"coef":"ses","predictors":[],"center":[],"random":false}],"estimation":{"method":"REML","compat":true}}'
  reqs <- c('{"cmd":"load_example","id":1}', '{"cmd":"box","id":2,"kind":"data","y":"mathach","n":10,"order":"median"}',
            sprintf('{"cmd":"box","id":3,"kind":"residuals","model":%s,"n":5}', m),
            sprintf('{"cmd":"resid_scatter","id":4,"model":%s}', m), '{"cmd":"quit","id":5}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  a <- jsonlite::fromJSON(out[2], simplifyVector = FALSE)$result
  expect_length(a$boxes, 10)
  med <- vapply(a$boxes, function(b) b$stats[[3]], 0); expect_false(is.unsorted(med))
  h <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  b1 <- a$boxes[[1]]; v <- h$mathach[h$id == as.numeric(b1$unit)]
  expect_equal(unlist(b1$stats), grDevices::boxplot.stats(v)$stats)
  b <- jsonlite::fromJSON(out[3], simplifyVector = FALSE)$result; expect_length(b$boxes, 5)
  sc <- jsonlite::fromJSON(out[4])$result; expect_equal(sc$n, 7185); expect_equal(sc$shown, 4000)
})

test_that("serve() gives the EB/OLS coefficient intervals", {
  m <- '{"outcome":"mathach","level1":[{"var":"ses","center":"group"}],"level2":[{"coef":"intercept","predictors":[],"center":[],"random":true},{"coef":"ses","predictors":[],"center":[],"random":true}],"estimation":{"method":"REML","compat":true}}'
  reqs <- c('{"cmd":"load_example","id":1}', sprintf('{"cmd":"coef_ci","id":2,"model":%s,"coef":"ses","n":5,"sort":"eb"}', m), '{"cmd":"quit","id":3}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  expect_equal(jsonlite::fromJSON(out[2])$id, 2)          # the reply carries the request's id
  r <- jsonlite::fromJSON(out[2], simplifyVector = FALSE)$result
  expect_length(r$rows, 5)
  eb <- vapply(r$rows, function(x) x$eb, 0); expect_false(is.unsorted(eb))
  expect_equal(r$rows[[1]]$eb_hi - r$rows[[1]]$eb, 1.96 * r$rows[[1]]$eb_se, tolerance = 1e-3)
})

test_that("serve() fits a cross-classified model by Bayesian estimation", {
  m <- '{"outcome":"y","level1":[],"equations":[{"coef":"intercept","row":["deprive"],"col":[],"row_random":true,"col_random":true}],"estimation":{"method":"ML"}}'
  reqs <- c('{"cmd":"load_example","id":1,"example":"hcm2"}',
            sprintf('{"cmd":"bayes","id":2,"crossed":true,"model":%s,"chains":2,"iter":200,"warmup":100}', m), '{"cmd":"quit","id":3}')
  out <- character(); con <- textConnection("out", "w", local = TRUE)
  serve(textConnection(reqs), con); close(con)
  r <- jsonlite::fromJSON(out[2], simplifyVector = FALSE)
  expect_true(r$ok)
  expect_length(r$result$fixed, 2)
  expect_equal(vapply(r$result$variance, `[[`, "", "parameter")[1], "sigma2")
  expect_length(r$result$variance, 3)
})

test_that("serve runs four-level models (HLM4): equations, results, round trip, residual files", {
  inp <- function(...) textConnection(vapply(list(...), function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE)), ""))
  m <- list(outcome = "y", level1 = list(list(var = "time", center = "none")),
            level2 = list(list(coef = "intercept", random = TRUE), list(coef = "time", random = TRUE)),
            level3 = list(list(coef = "intercept", l2coef = "intercept", predictors = list("small"), random = TRUE)),
            level4 = list(list(coef = "intercept", l2coef = "intercept", l3coef = "intercept", predictors = list("sw"), random = TRUE)),
            estimation = list(method = "ML", compat = TRUE))
  out <- textConnection("o4", "w", local = TRUE)
  serve(inp(list(cmd = "load_example", id = 1, example = "hlm4"), list(cmd = "run", id = 2, data = "data", model = m),
            list(cmd = "residuals", id = 3, data = "data", model = m, level = "level4"),
            list(cmd = "residuals", id = 4, data = "data", model = m, level = "level1")), out)
  close(out)
  r <- lapply(o4, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(all(vapply(r, `[[`, TRUE, "ok")))
  expect_equal(names(r[[1]]$result)[1:4], paste0("level", 1:4))
  res <- r[[2]]$result
  expect_equal(res$L, 30)
  expect_length(res$equations$levels, 4)
  expect_equal(res$fixed[[1]]$effect, "δ0000")
  expect_equal(res$fixed[[3]]$l3, "SMALL")
  expect_null(res$fixed_robust)
  expect_length(res$model$level4, 3)
  # the model rebuilds from its own list
  d <- hlm_data(read.csv(system.file("extdata", "sim4_l1.csv", package = "hlmsteps")),
                read.csv(system.file("extdata", "sim4_l2.csv", package = "hlmsteps")),
                level3 = read.csv(system.file("extdata", "sim4_l3.csv", package = "hlmsteps")),
                level4 = read.csv(system.file("extdata", "sim4_l4.csv", package = "hlmsteps")),
                id2 = "stid", id3 = "clid", id4 = "schid")
  f2 <- run_model(hlm_spec_from_list(res$model, d))
  expect_equal(f2$deviance, res$deviance, tolerance = 1e-8)
  expect_match(r[[3]]$result$csv, "^\"L4ID\",\"NL\",\"EB0\"")
  # level-1 file: correct fitted values (with the level-3 predictor's effect)
  l1 <- read.csv(text = r[[4]]$result$csv)
  expect_equal(l1$Y - l1$FITVAL, l1$L1RESID, tolerance = 1e-8)
})

test_that("serve: ordinal and multinomial outcomes, odds ratios, constraints, FIRC, LVR, tau intervals, least squares, vcov", {
  inp <- function(...) textConnection(vapply(list(...), function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE)), ""))
  h1 <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps"))
  h1$mcat <- cut(h1$mathach, c(-Inf, 10, 17, Inf), labels = FALSE) - 1; h1$hi <- as.integer(h1$mathach > 15)
  f1 <- tempfile(fileext = ".csv"); write.csv(h1, f1, row.names = FALSE)
  f2 <- system.file("extdata", "hsb2.csv", package = "hlmsteps")
  base <- list(level1 = list(list(var = "ses", center = "group")),
               level2 = list(list(coef = "intercept", predictors = list("sector"), random = TRUE), list(coef = "ses", predictors = list("sector"), random = TRUE)))
  m_ord <- c(list(outcome = "mcat", distribution = list(family = "ordinal"), estimation = list(method = "PQL")), base)
  m_mn <- c(list(outcome = "mcat", distribution = list(family = "multinomial")), base)
  m_ml <- c(list(outcome = "mathach", estimation = list(method = "ML")), base)
  m_con <- c(list(outcome = "mathach", constraints = list(list("01", "11"))), base)
  m_firc <- list(outcome = "mathach", level1 = list(list(var = "ses", center = "group")),
                 level2 = list(list(coef = "intercept", random = TRUE), list(coef = "ses", predictors = list("sector"), random = TRUE)), firc = list(compat = FALSE))
  m_bern <- c(list(outcome = "hi", distribution = list(family = "bernoulli")), base)
  out <- textConnection("oc", "w", local = TRUE)
  serve(inp(list(cmd = "load_data", id = 1, level1 = f1, level2 = f2, id2 = "id"),
            list(cmd = "run", id = 2, data = "data", model = m_ord), list(cmd = "run", id = 3, data = "data", model = m_mn),
            list(cmd = "run", id = 4, data = "data", model = m_ml), list(cmd = "lvr", id = 5, data = "data", model = m_ml, predictor = list("intercept"), outcome = "ses"),
            list(cmd = "run", id = 6, data = "data", model = m_con), list(cmd = "run", id = 7, data = "data", model = m_firc),
            list(cmd = "run", id = 8, data = "data", model = m_bern), list(cmd = "equations", id = 9, data = "data", model = m_ord)), out)
  close(out)
  r <- lapply(oc, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(all(vapply(r, `[[`, TRUE, "ok")))
  ord <- r[[2]]$result
  expect_equal(ord$family, "ordinal"); expect_null(ord$deviance)
  expect_equal(ord$fixed[[length(ord$fixed)]]$heading, "Thresholds")
  expect_equal(ord$fixed[[1]]$ratio, exp(ord$fixed[[1]]$coefficient))
  mn <- r[[3]]$result
  expect_equal(unique(vapply(mn$fixed, function(x) x$category, 1)), c(0, 1))
  expect_match(mn$variance[[1]]$effect, "^INTRCPT1\\(0\\), u0\\(0\\)$")
  ml <- r[[4]]$result
  expect_length(ml$tau_ci$variance, 2); expect_length(ml$tau_ci$correlation, 1)
  expect_true(ml$tau_ci$variance[[1]]$lower < ml$tau_ci$variance[[1]]$tau)
  expect_equal(ml$least_squares$fixed[[2]]$df, 7181)
  expect_equal(ml$vcov$varcomp$names[[1]], "sigma2"); expect_length(ml$vcov$fixed$names, 4)
  expect_equal(r[[5]]$result$outcome, "SES slope")
  expect_match(r[[6]]$result$fixed[[2]]$effect, "\\*$"); expect_length(r[[6]]$result$fixed, 3)
  expect_equal(r[[6]]$result$model$constraints[[1]], list("01", "11"))
  expect_false(r[[7]]$result$model$firc$compat); expect_length(r[[7]]$result$fixed, 2)
  expect_true(all(c("ratio", "ratio_lo", "ratio_hi") %in% names(r[[8]]$result$fixed[[1]])))
  eq <- r[[9]]$result
  expect_true(eq$structured); expect_match(eq$levels[[1]]$preamble_mathml, "Prob")
})

test_that("serve: plausible values, known variances, spatial dependence and multisite trials", {
  inp <- function(...) textConnection(vapply(list(...), function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE)), ""))
  h1 <- read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")); set.seed(2)
  for (k in 1:3) h1[[paste0("pv", k)]] <- h1$mathach + rnorm(nrow(h1)); h1$v <- runif(nrow(h1), 1, 3)
  f1 <- tempfile(fileext = ".csv"); write.csv(h1, f1, row.names = FALSE)
  nb <- data.frame(id = unique(h1$id)); nb$n1 <- c(nb$id[-1], 0); nb$n2 <- c(0, nb$id[-nrow(nb)])
  fn <- tempfile(fileext = ".csv"); write.csv(nb, fn, row.names = FALSE)
  m_pv <- list(outcome = "pv1", level1 = list(list(var = "ses", center = "group")), level2 = list(list(coef = "intercept", random = TRUE), list(coef = "ses", random = FALSE)),
               plausible_values = list("pv1", "pv2", "pv3"))
  m_vk <- list(outcome = "mathach", level2 = list(list(coef = "intercept", random = TRUE)), known_variance = "v")
  m_sp <- list(outcome = "mathach", level2 = list(list(coef = "intercept", random = TRUE)), spatial = TRUE, estimation = list(method = "ML"))
  out <- textConnection("ox", "w", local = TRUE)
  serve(inp(list(cmd = "load_data", id = 1, level1 = f1, level2 = system.file("extdata", "hsb2.csv", package = "hlmsteps"), id2 = "id"),
            list(cmd = "run", id = 2, data = "data", model = m_pv), list(cmd = "run", id = 3, data = "data", model = m_vk),
            list(cmd = "load_neighbors", id = 4, path = fn), list(cmd = "run", id = 5, data = "data", model = m_sp),
            list(cmd = "multisite", id = 6, data = "data", kind = "itt", outcome = "mathach", treatment = "female")), out)
  close(out)
  r <- lapply(ox, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(all(vapply(r, `[[`, TRUE, "ok")))
  fits <- lapply(c("pv1", "pv2", "pv3"), function(y) { m <- m_pv; m$outcome <- y; m$plausible_values <- NULL
    run_model(hlm_spec_from_list(m, hlm_data(h1, read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id"))) })
  expect_equal(r[[2]]$result$fixed[[1]]$coefficient, mean(vapply(fits, function(f) unname(f$gamma[1]), 1)), tolerance = 1e-8)
  expect_equal(r[[3]]$result$model$known_variance, "v")
  expect_true(any(grepl("spatial dependence", unlist(r[[5]]$result$text))))
  expect_true(any(grepl("ITT effects", unlist(r[[6]]$result$text))))
})

test_that("fits report their iteration counts", {
  d <- hlm_data(read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")), id2 = "id")
  f <- run_model(hlm_spec_from_list(list(outcome = "mathach", level1 = list(list(var = "ses", center = "group"))), d))
  ii <- hlm_results(f)$iterations
  expect_true(ii$converged)
  expect_gt(ii$total, 0)
  expect_match(ii$text, "^Converged after [0-9]+ iterations: ")
  p <- run_model(hlm_spec_from_list(list(outcome = "minority", distribution = list(family = "bernoulli"),
                                         estimation = list(method = "PQL")), d))
  ip <- iteration_info(p)
  expect_equal(ip$kind, "pql"); expect_gt(ip$iterations, 1); expect_gt(ip$micro, 0)
  expect_match(ip$text, "macro iterations .* micro iterations")
})

test_that("HCM3 and HLMHCM models go through the JSON interface", {
  run <- function(ex, m) {
    reqs <- c(sprintf('{"cmd":"load_example","id":1,"example":"%s"}', ex),
              sprintf('{"cmd":"equations_crossed","id":2,"data":"data","model":%s}', m),
              sprintf('{"cmd":"run_crossed","id":3,"data":"data","model":%s}', m), '{"cmd":"quit","id":4}')
    out <- textConnection("res", "w", local = TRUE); serve(textConnection(reqs), out); close(out)
    lapply(res, jsonlite::fromJSON, simplifyVector = FALSE)
  }
  # HCM3: as test-manual-features' s1 (HCM3 8.2: deviance 7287.490764)
  m3 <- '{"outcome":"y","level1":[{"var":"year","center":"none"}],"equations":[{"coef":"intercept","row":[],"col":[],"row_random":true,"col_random":true,"l3":[{"l2coef":"intercept","predictors":["sector"],"random":true,"predictors_random":["sector"]}]},{"coef":"year","row":[],"col":[],"row_random":false,"col_random":false}],"estimation":{"method":"ML"}}'
  r <- run("hcm3", m3)
  expect_equal(r[[1]]$result$kind, "hcm3")
  expect_true(r[[2]]$ok); expect_length(r[[2]]$result$levels, 3)
  x <- r[[3]]$result
  expect_equal(x$model, "HCM3"); expect_equal(x$deviance, 7287.490764, tolerance = 1e-7)
  expect_equal(vapply(x$fixed, `[[`, 0, "coefficient"), c(604.840751, 5.741603, 21.619904), tolerance = 1e-5)
  expect_match(x$fixed[[1]]$heading, "^For INTRCPT1"); expect_match(x$fixed[[2]]$label, "^SECTOR, ")
  expect_true(all(c("row", "col", "cluster") %in% vapply(x$variance, `[[`, "", "side")))
  # HLMHCM: as test-manual-features' h1 (HLMHCM 8.2: deviance 2680.218924)
  mh <- '{"outcome":"math","level1":[{"var":"age8","center":"none"}],"equations":[{"coef":"intercept","l2":[],"l2_random":true,"row":[],"col":[],"row_random":true,"col_random":true},{"coef":"age8","l2":[],"l2_random":true,"row":[],"col":[],"row_random":true,"col_random":true}],"estimation":{"method":"ML"}}'
  r <- run("hlmhcm", mh)
  x <- r[[3]]$result
  expect_equal(x$model, "HLMHCM"); expect_equal(x$deviance, 2680.218924, tolerance = 2e-7)
  expect_equal(vapply(x$fixed, `[[`, 0, "coefficient"), c(2.253382, 0.899888), tolerance = 1e-5)
  expect_true(all(c("level2", "row", "col") %in% vapply(x$variance, `[[`, "", "side")))
  # the specifications survive a round trip
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  r3 <- function(k) read.csv(x(paste0("sim_hcm3_", k, ".csv")))
  d3 <- hlm_data_crossed(r3("l1"), r3("rows"), r3("cols"), row_id = "studid", col_id = "tid", clusters = r3("clusters"), cluster_id = "schid")
  s3 <- crossed_spec_from_list(jsonlite::fromJSON(m3, simplifyVector = FALSE), d3)
  expect_identical(crossed_spec_from_list(crossed_spec_to_list(s3), d3)$eq, s3$eq)
  rh <- function(k) read.csv(x(paste0("sim_hlmhcm_", k, ".csv")))
  dh <- hlm_data_crossed(rh("l1"), rh("rows"), rh("cols"), row_id = "schid", col_id = "nid", level2 = rh("l2"), id2 = "studid")
  mh2 <- '{"outcome":"math","level1":[{"var":"age8"}],"equations":[{"coef":"intercept","l2":["black"],"l2_random":true,"row":["schpov"],"col":[],"row_random":true,"col_random":true,"rc":[{"l2coef":"black","row":[],"col":["disadv"],"row_random":false,"col_random":false}]},{"coef":"age8","l2_random":true,"row_random":true,"col_random":false}]}'
  sh <- crossed_spec_from_list(jsonlite::fromJSON(mh2, simplifyVector = FALSE), dh)
  expect_equal(sh$eq$INTRCPT$rc$BLACK$col, "disadv")
  expect_identical(crossed_spec_from_list(crossed_spec_to_list(sh), dh)$eq, sh$eq)
})

test_that("serve() saves MDM files, opens MDM templates and combines imputed data files", {
  fx <- function(f) normalizePath(test_path("fixtures", f))
  tdir <- tempfile(); dir.create(tdir)
  for (f in c("t2.mdmt", "t2l1.txt", "t2l2.txt")) file.copy(fx(f), tdir)
  reqs <- c(sprintf('{"cmd":"mdmt_info","id":1,"path":"%s"}', file.path(tdir, "t2.mdmt")),
            sprintf('{"cmd":"load_mdmt","id":2,"path":"%s","files":["%s","%s"]}', file.path(tdir, "t2.mdmt"), file.path(tdir, "t2l1.txt"), file.path(tdir, "t2l2.txt")),
            '{"cmd":"save_mdm","id":3,"data":"data","sources":["t2l1.txt","t2l2.txt"],"mdmname":"t2.mdm"}',
            '{"cmd":"quit","id":9}')
  out <- textConnection("res", "w", local = TRUE); serve(textConnection(reqs), out); close(out)
  r <- lapply(res, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(all(vapply(r, `[[`, TRUE, "ok")))
  expect_equal(unlist(r[[1]]$result$files), c("t2l1.txt", "t2l2.txt"))
  expect_equal(r[[2]]$result$level1$n, 24)
  tmp <- tempfile(fileext = ".mdm"); writeBin(jsonlite::base64_dec(r[[3]]$result$mdm), tmp)
  expect_identical(read_mdm(tmp)$level1, read_mdm(fx("t2.mdm"))$level1)
  expect_match(r[[3]]$result$mdmt, "^#HLM2 MDM CREATION TEMPLATE")
  # imputed level-1 files: the HSB example's level-1 file with SES perturbed, as two more imputations
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  h1 <- read.csv(x("hsb1.csv")); set.seed(2)
  p <- vapply(1:2, function(k) { z <- h1; z$ses <- z$ses + rnorm(nrow(z), 0, 0.1); f <- file.path(tdir, paste0("i", k, ".csv")); write.csv(z, f, row.names = FALSE); f }, "")
  m <- '{"outcome":"mathach","level1":[{"var":"ses","center":"group"}],"imputed_files":true}'
  reqs <- c('{"cmd":"load_example","id":1,"example":"hsb"}',
            sprintf('{"cmd":"load_imputed","id":2,"data":"data","paths":["%s","%s"],"names":["i1.csv","i2.csv"]}', p[1], p[2]),
            sprintf('{"cmd":"run","id":3,"data":"data","model":%s}', m), '{"cmd":"quit","id":9}')
  out <- textConnection("res2", "w", local = TRUE); serve(textConnection(reqs), out); close(out)
  r <- lapply(res2, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(all(vapply(r, `[[`, TRUE, "ok")))
  expect_equal(r[[2]]$result$m, 3)
  expect_equal(r[[3]]$result$imputed_files$m, 3)
})

test_that("serve() opens the other HLM modules' MDM files", {
  fx <- function(f) normalizePath(test_path("fixtures", f))
  reqs <- c(sprintf('{"cmd":"load_data","id":1,"level1":"%s"}', fx("shh.mdm")),
            sprintf('{"cmd":"load_data","id":2,"level1":"%s"}', fx("shm.mdm")),
            sprintf('{"cmd":"load_data","id":3,"level1":"%s"}', fx("ssp.mdm")),
            '{"cmd":"run","id":4,"data":"data","model":{"outcome":"Y","level1":[{"var":"X","center":"none"}],"spatial":true}}',
            '{"cmd":"quit","id":9}')
  out <- textConnection("res", "w", local = TRUE); serve(textConnection(reqs), out); close(out)
  r <- lapply(res, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(all(vapply(r, `[[`, TRUE, "ok")))
  expect_true(r[[1]]$result$crossed); expect_equal(r[[1]]$result$kind, "hlmhcm"); expect_equal(r[[1]]$result$mdm$type, "hlmhcm")
  expect_equal(unlist(r[[2]]$result$mdm$occasion), paste0("IND", 1:5))
  expect_equal(r[[3]]$result$mdm$neighbors, 20)
  d <- hlm_data(read.csv(fx("m_sp1.txt")), read.csv(fx("m_sp2.txt")), id2 = "id")
  b <- hlm_model(d, "y") |> level1("x") |> spatial(read.csv(fx("m_spn.txt"))) |> run_model()
  expect_equal(r[[4]]$result$deviance, b$deviance, tolerance = 1e-8)
})

test_that("serve() saves every design as an MDM file and template", {
  reqs <- c('{"cmd":"load_example","id":1,"example":"hcm3"}', '{"cmd":"save_mdm","id":2,"data":"data"}',
            '{"cmd":"load_example","id":3,"example":"hmlm"}', '{"cmd":"save_mdm","id":4,"data":"data","occasion":["IND1","IND2","IND3","IND4","IND5"]}',
            '{"cmd":"load_example","id":5,"example":"hlm4"}', '{"cmd":"save_mdm","id":6,"data":"data"}', '{"cmd":"quit","id":9}')
  out <- textConnection("res", "w", local = TRUE); serve(textConnection(reqs), out); close(out)
  r <- lapply(res, jsonlite::fromJSON, simplifyVector = FALSE)
  expect_true(all(vapply(r, `[[`, TRUE, "ok")))
  for (k in c(2, 4, 6)) {
    f <- withr::local_tempfile(fileext = ".mdm"); writeBin(jsonlite::base64_dec(r[[k]]$result$mdm), f)
    m <- read_mdm(f); expect_equal(m$type, r[[k]]$result$program)
    tp <- read_mdmt(r[[k]]$result$mdmt); expect_equal(tp$program, r[[k]]$result$program)
  }
  expect_equal(c(r[[2]]$result$program, r[[4]]$result$program, r[[6]]$result$program), c("hcm3", "hmlm", "hlm4"))
})
