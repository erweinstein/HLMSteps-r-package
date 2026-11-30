test_that("HMLM's deviance grouped by missing-data pattern equals the person-by-person one (Nov 22)", {
  ns <- asNamespace("hlmsteps")
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  r <- function(k) read.csv(x(paste0("sim_hmlm_l", k, ".csv")))
  ind <- paste0("ind", 1:5)
  d <- hlm_data(r(1), r(2), id2 = "id")
  base <- hlm_model(d, "y") |> level1(c("time", "time2")) |> level2("intercept", "female", random = TRUE) |> level2("time", "female", random = TRUE)
  d3 <- hlm_data(r(1), r(2), r(3), id2 = "id", id3 = "schid")
  b3 <- hlm_model(d3, "y") |> level1(c("time", "time2")) |> level2("intercept", "female", random = TRUE) |> level2("time", "female", random = TRUE) |>
    level3("intercept", "intercept", "ses", random = TRUE) |> level3("time", "intercept", "ses", random = TRUE)
  set.seed(1)
  for (sp in list(base, b3)) for (st in c("unrestricted", "heterogeneous", "ar1")) {
    s <- ns$.hm_setup(level1_covariance(sp, st, ind, compare = FALSE))
    expect_equal(length(s$pat$m), 22)                       # 600 persons, 22 patterns
    q2 <- ncol(s$A); q3 <- ncol(s$b$Z3)
    # near .hm_fit1's starting values (log-Cholesky style), perturbed
    v0 <- var(s$b$y); ch <- function(q, sc) { L <- diag(sqrt(sc), q); L[lower.tri(L, TRUE)] }
    th0 <- if (st == "unrestricted") ch(5, v0) else c(switch(st, heterogeneous = rep(log(v0 / 2), 5), ar1 = c(log(v0 / 2), 0.2)), ch(q2, v0 / (2 * q2)))
    th0 <- c(th0, if (q3) ch(q3, v0 / 10))
    nat <- ns$.hm_nat(th0 + rnorm(length(th0), 0, 0.1), s, st)
    grouped <- ns$.hm_dev(nat, s, st)
    op <- options(hlmsteps.hmlm_by_person = TRUE); by_person <- ns$.hm_dev(nat, s, st); options(op)
    expect_equal(grouped, by_person, tolerance = 1e-12)
    if (q3) {   # the three-level aggregation in R gives the same as the Rust kernel
      op <- options(hlmsteps.backend = "r"); in_r <- ns$.hm_dev(nat, s, st); options(op)
      expect_equal(in_r, by_person, tolerance = 1e-12)
    }
  }
})
