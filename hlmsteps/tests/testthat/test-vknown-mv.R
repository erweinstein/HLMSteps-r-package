# The multivariate V-known model (Raudenbush & Bryk, 2002, ch. 7), checked against
# metafor::rma.mv (estimates, SEs, tau, ML log-likelihood, homogeneity statistic) and,
# for one estimate per unit, against known_variance() (itself checked against HLM 8.2).
x <- utils::read.table(test_path("fixtures", "vk2.dat"), col.names = c("id", "y1", "y2", "v11", "v21", "v22", "w"))

test_that("vknown_mv() agrees with metafor's multivariate meta-analysis", {
  skip_if_not_installed("metafor")
  long <- data.frame(id = rep(x$id, each = 2), outcome = factor(rep(c("y1", "y2"), nrow(x))), yi = c(rbind(x$y1, x$y2)), w = rep(x$w, each = 2))
  Vb <- metafor::bldiag(lapply(seq_len(nrow(x)), function(j) matrix(c(x$v11[j], x$v21[j], x$v21[j], x$v22[j]), 2)))
  for (m in c("REML", "ML")) {
    f <- vknown_mv(x, c("y1", "y2"), c("v11", "v21", "v22"), predictors = "w", method = m, id = "id")
    fit_g <- function(ctl) metafor::rma.mv(yi, Vb, mods = ~ 0 + outcome + outcome:w, random = ~ outcome | id, struct = "UN",
                                           data = long, method = m, control = ctl)
    # older metafor (e.g. 4.4) stops nlminb short of rel.tol 1e-12; optim's BFGS then gets as close
    g <- tryCatch(fit_g(list(rel.tol = 1e-12, iter.max = 5000)),
                  error = function(e) fit_g(list(optimizer = "optim", optmethod = "BFGS", reltol = 1e-14, maxit = 5000)))
    o <- c(1, 3, 2, 4)   # metafor: y1, y2, y1:w, y2:w
    expect_equal(unname(f$gamma), unname(coef(g))[o], tolerance = 1e-6)
    expect_equal(unname(sqrt(diag(f$vcov))), unname(sqrt(diag(vcov(g))))[o], tolerance = 1e-6)
    expect_equal(diag(f$tau), g$tau2, tolerance = 1e-5, ignore_attr = TRUE)
    expect_equal(f$tau[1, 2], g$rho * sqrt(prod(g$tau2)), tolerance = 1e-5)
    expect_equal(f$chisq$chisq[3], g$QE, tolerance = 1e-8)
    if (m == "ML") expect_equal(f$deviance, -2 * as.numeric(logLik(g)), tolerance = 1e-8)
  }
  expect_equal(nrow(f$eb), 40); expect_true(f$converged)
  expect_output(print(f), "Multivariate V-known")
})

test_that("with one estimate per unit, vknown_mv() is known_variance()", {
  d <- hlm_data(data.frame(id = x$id, y1 = x$y1, v11 = x$v11), data.frame(id = x$id, w = x$w), id2 = "id")
  for (m in c("REML", "ML")) {
    a <- run_model(known_variance(estimation(level2(hlm_model(d, "y1"), "intercept", "w", random = TRUE), m), "v11"))
    b <- vknown_mv(x, "y1", "v11", predictors = "w", method = m)
    expect_equal(unname(b$gamma), unname(a$gamma), tolerance = 1e-6)
    expect_equal(unname(sqrt(diag(b$vcov))), unname(sqrt(diag(a$vcov))), tolerance = 1e-5)
    expect_equal(c(b$tau), c(a$tau2), tolerance = 1e-5)
  }
})

test_that("vknown_mv() checks its input", {
  expect_error(vknown_mv(x, c("y1", "y2"), c("v11", "v22")), "Q\\(Q \\+ 1\\)/2")
  bad <- x; bad$v21[3] <- 1
  expect_error(vknown_mv(bad, c("y1", "y2"), c("v11", "v21", "v22")), "not positive definite")
  f <- vknown_mv(x, c("y1", "y2"), c("v11", "v21", "v22"), predictors = list(y1 = "w"), random = "y1")
  expect_equal(dim(f$tau), c(1L, 1L)); expect_length(f$gamma, 3)
})
