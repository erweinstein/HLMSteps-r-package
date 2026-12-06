# Multiple-membership data layouts and weightings, likelihood-ratio tests and the interpretation
# output (Dec 5, 2026; Leckie, 2013, Module 13). The example data are simulated (make_mm_example.R).

x <- function(k) read.csv(system.file("extdata", paste0("mm_", k, ".csv"), package = "hlmsteps"))
p <- x("patients"); nu <- x("nurses"); cl <- x("clinics")
mem <- paste0("nurse", 1:4); wts <- paste0("w", 1:4)
base <- setdiff(names(p), c(mem, wts))
long <- do.call(rbind, lapply(1:4, function(k) data.frame(patient = p$patient, nurse = p[[mem[k]]], days = p[[wts[k]]], ord = k)))
long <- long[!is.na(long$nurse), ]; long <- long[order(long$patient, long$ord), ]
dev <- function(d) run_mm(hlm_model_mm(d, "satisfy"), lrt = FALSE)$deviance

test_that("compact, long and wide layouts give the same model", {
  d0 <- hlm_data_mm(p, mem, wts, nu, "nurse", cl, "clinic")
  dl <- hlm_data_mm(p[base], "nurse", "days", nu, "nurse", cl, "clinic", format = "long", links = long, id1 = "patient")
  U <- sort(unique(long$nurse)); W <- matrix(0, nrow(p), length(U))
  W[cbind(match(long$patient, p$patient), match(long$nurse, U))] <- long$days
  dw <- hlm_data_mm(cbind(p[base], setNames(as.data.frame(W), paste0("p", U))), paste0("p", U), member_data = nu, member_id = "nurse",
                    level2 = cl, id2 = "clinic", format = "wide")
  expect_equal(sort(dl$units), sort(d0$units)); expect_equal(sort(dw$units), sort(d0$units))
  expect_equal(dev(dl), dev(d0), tolerance = 1e-8); expect_equal(dev(dw), dev(d0), tolerance = 1e-8)
  # rows for the same record and unit are added up
  dl2 <- hlm_data_mm(p[base], "nurse", "days", nu, "nurse", cl, "clinic", format = "long", links = rbind(long, transform(long, days = days)), id1 = "patient")
  expect_equal(dev(dl2), dev(d0), tolerance = 1e-8)
})

test_that("0 means no member, and weight-0 members are absent", {
  p0 <- p; for (k in 1:4) { p0[[mem[k]]][is.na(p0[[mem[k]]])] <- 0; p0[[wts[k]]][is.na(p0[[wts[k]]])] <- 0 }
  d0 <- hlm_data_mm(p, mem, wts, nu, "nurse", cl, "clinic"); d1 <- hlm_data_mm(p0, mem, wts, nu, "nurse", cl, "clinic")
  expect_equal(d1$W, d0$W); expect_equal(d1$units, d0$units)
})

test_that("weightings: equal, first and largest", {
  de <- hlm_data_mm(p, mem, wts, nu, "nurse", cl, "clinic", weighting = "equal")
  expect_equal(rowSums(de$W), rep(1, nrow(p)))
  expect_true(all(abs(de$W[!is.na(de$ids)] - rep(1 / de$n_members, ncol(de$W))[!is.na(de$ids)]) < 1e-12))
  df <- hlm_data_mm(p, mem, wts, nu, "nurse", cl, "clinic", weighting = "first")
  expect_equal(ncol(df$W), 1L); expect_equal(df$ids[, 1], as.character(p$nurse1))
  dg <- hlm_data_mm(p, mem, wts, nu, "nurse", cl, "clinic", weighting = "largest")
  big <- apply(as.matrix(p[wts]), 1, function(r) which.max(replace(r, is.na(r), -Inf)))
  expect_equal(dg$ids[, 1], as.character(as.matrix(p[mem])[cbind(seq_len(nrow(p)), big)]))
  expect_error(hlm_data_mm(p, mem, NULL, weighting = "largest"), "needs weights")
})

test_that("likelihood-ratio tests and the interpretation of a multiple-membership model", {
  d <- hlm_data_mm(p, mem, wts, nu, "nurse", cl, "clinic")
  f <- run_mm(hlm_model_mm(d, "satisfy"))
  expect_named(f$lrt, c("members", "clusters"))
  # each classification dropped in turn
  s0 <- hlm_model_mm(d, "satisfy"); s0 <- level2_mm(s0, "intercept", members_random = FALSE)
  expect_equal(f$lrt$members$deviance0, run_mm(s0, lrt = FALSE)$deviance)
  expect_equal(f$lrt$members$p, 0.5 * pchisq(f$lrt$members$lr, 1, lower.tail = FALSE))
  I <- hlmsteps:::.mm_interpret(f)
  tb <- f$tau_members[1, 1]; tc <- f$tau_clusters[1, 1]; s2 <- f$sigma2
  expect_equal(I$vpc[[1]]$members, tb / (tb + tc + s2))
  expect_equal(I$vpc[[2]]$members, 0.5 * tb / (0.5 * tb + tc + s2))
  expect_equal(I$icc[[3]]$value, (0.25 * tb + tc) / (0.5 * tb + tc + s2))
  expect_equal(I$coverage[[1]]$upper, f$gamma[[1]] + 1.96 * sqrt(tb))
  # weighted counts of each nurse's patients add up to the number of patients
  r <- residuals(f, "members"); expect_equal(sum(r$n_weighted), f$n)
  out <- capture.output(print(f))
  expect_true(any(grepl("50:50 mixture", out))); expect_true(any(grepl("Intraclass correlations", out)))
  expect_true(any(grepl("^AIC = ", out)))
})

test_that("records whose level-2 ID isn't in the level-2 file are left out, as HLM does", {
  set.seed(3); l1 <- data.frame(id = rep(1:6, each = 5), y = rnorm(30), x = rnorm(30)); l2 <- data.frame(id = c(1:3, 5:6), w = rnorm(5))
  d <- hlm_data(l1, l2, id2 = "id")
  expect_equal(nrow(d$l1), 25L); expect_equal(d$unmatched$ids, 4L); expect_equal(d$unmatched$records, 5L)
  expect_true(any(grepl("left out, as HLM does", capture.output(print(d)))))
})
