suppressMessages(library(hlmsteps)); D <- "/root/wineprefix/drive_c/data/"
r <- function(f) read.csv(paste0(D, f))
d <- hlm_data_crossed(r("c3l1.txt"), r("c3row.txt"), r("c3col.txt"), row_id = "studid", col_id = "tid", clusters = r("c3clus.txt"), cluster_id = "schid")
b3 <- hlm_model_crossed(d, "y") |> level1_crossed(c("year", "trt")); b2 <- hlm_model_crossed(d, "y") |> level1_crossed("year")
L2 <- level2_crossed; L3 <- level3_crossed
M <- list(
 m1 = list(b3 |> L2("year", row_random = TRUE, col_random = TRUE) |> L3("intercept", random = TRUE) |> L3("year", random = TRUE), FALSE),
 m2 = list(b3 |> L2("year", row_random = TRUE, col_random = FALSE) |> L3("intercept", random = TRUE) |> L3("year", random = TRUE), TRUE),
 m3 = list(b3 |> L2("year", row_random = TRUE, col_random = TRUE) |> L3("intercept", random = TRUE) |> L3("year", random = TRUE), TRUE),
 m5 = list(b3 |> L2("intercept", row_predictors = "female", col_predictors = "exper", row_predictors_random = "female") |> L2("year", row_random = TRUE, col_random = FALSE) |>
   L3("intercept", predictors = "sector", random = TRUE) |> L3("intercept", "female", random = TRUE) |> L3("year", random = TRUE) |> L3("trt", predictors = "sector"), FALSE),
 vc = list(b3 |> L2("intercept", row_predictors = "female", col_predictors = "exper") |> L2("year", row_random = TRUE, col_random = FALSE) |>
   L3("intercept", random = TRUE) |> L3("intercept", "exper", random = TRUE) |> L3("year", random = TRUE), FALSE),
 vd = list(b3 |> L2("intercept", row_predictors = "female", col_predictors = "exper") |> L2("year", row_random = TRUE, col_random = FALSE) |>
   L3("intercept", random = TRUE) |> L3("intercept", "female", predictors = "sector") |> L3("year", predictors = "sector", random = TRUE), FALSE),
 e1 = list(b2 |> L2("intercept", col_predictors = "exper", col_predictors_random = "exper") |> L3("intercept", random = TRUE), FALSE),
 s1 = list(b2 |> L3("intercept", predictors = "sector", random = TRUE, predictors_random = "sector"), FALSE),
 f1 = list(b2 |> L2("intercept", col_predictors = "exper", col_predictors_random = "exper") |> L3("intercept", random = TRUE) |> L3("year", random = TRUE), FALSE),
 f2 = list(b2 |> L2("intercept", row_predictors = "female", row_predictors_random = "female") |> L2("year", row_random = TRUE, col_random = FALSE) |> L3("intercept", random = TRUE), FALSE),
 f3 = list(b2 |> L2("intercept", row_predictors = "female") |> L3("intercept", random = TRUE) |> L3("intercept", "female", predictors = "sector", random = TRUE), FALSE),
 f5 = list(b2 |> L2("intercept", col_predictors = "exper", col_predictors_random = "exper") |> L3("intercept", random = TRUE) |> L3("intercept", "exper", predictors = "sector"), FALSE),
 f6 = list(b2 |> L2("intercept", row_predictors = "female", col_predictors = "exper") |> L2("year", row_random = TRUE, col_random = TRUE) |>
   L3("intercept", predictors = "sector", random = TRUE) |> L3("intercept", "exper", predictors = "sector") |> L3("year", predictors = "sector"), FALSE),
 g1 = list(b2 |> L2("intercept", row_predictors = "female", row_predictors_random = "female") |> L2("year", row_random = TRUE, col_random = FALSE) |> L3("intercept", random = TRUE) |> L3("year", random = TRUE), FALSE),
 g2 = list(b2 |> L2("intercept", row_predictors = "female", row_predictors_random = "female") |> L2("year", row_random = TRUE, col_random = TRUE) |> L3("intercept", random = TRUE) |>
   L3("intercept", "female", predictors = "sector"), FALSE))
hlm <- function(k) { t <- gsub("\\s+", " ", paste(readLines(paste0("c3", k, ".txt"), warn = FALSE), collapse = " "))
  dev <- as.numeric(sub(".*Deviance = ([0-9.]+).*", "\\1", t)); npar <- as.integer(sub(".*parameters = ([0-9]+).*", "\\1", t))
  fx <- strsplit(t, "Final estimation of fixed effects")[[1]][2]
  m <- regmatches(fx, gregexpr("δ [0-9]+ (-?[0-9.]+) ([0-9.]+) -?[0-9.]+ ([0-9]+)", fx))[[1]]
  v <- do.call(rbind, lapply(strsplit(m, " "), function(z) as.numeric(z[c(3, 4, 6)])))
  conv <- !grepl("stopped prior to convergence", t)
  list(dev = dev, npar = npar, coef = v[, 1], se = v[, 2], df = v[, 3], conv = conv) }
res <- NULL
for (k in names(M)) { f <- run_crossed(M[[k]][[1]], cumulative = M[[k]][[2]]); h <- hlm(k)
  res <- rbind(res, data.frame(model = k, hlm_conv = h$conv, dev_hlm = h$dev, dev_ours = round(f$deviance, 6), npar = paste(h$npar, f$npar),
    df_match = identical(as.numeric(h$df), unname(f$df)), max_coef_diff = signif(max(abs(h$coef - f$gamma)), 3), max_se_diff = signif(max(abs(h$se - sqrt(diag(f$vcov)))), 3)))
  if (!identical(as.numeric(h$df), unname(f$df))) cat(k, "HLM df", h$df, " ours", f$df, "\n")
}
print(res)
