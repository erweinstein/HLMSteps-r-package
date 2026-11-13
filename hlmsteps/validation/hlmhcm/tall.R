suppressMessages(library(hlmsteps)); D <- "/root/wineprefix/drive_c/data/"
r <- function(f) read.csv(paste0(D, f))
d <- hlm_data_crossed(r("hh1.txt"), r("hhrow.txt"), r("hhcol.txt"), row_id = "schid", col_id = "nid", level2 = r("hh2.txt"), id2 = "studid")
b <- hlm_model_crossed(d, "math") |> level1_crossed("age8")
L2 <- level2_crossed; W <- level2_within
M <- list(
 h1 = b |> W("age8", random = TRUE) |> L2("age8", row_random = TRUE, col_random = TRUE),
 h3 = b |> W("intercept", "black") |> W("age8", "black", random = TRUE) |> L2("intercept", row_predictors = "schpov", col_predictors = "disadv", col_predictors_random = "disadv") |>
   L2("age8", col_predictors = "disadv", row_random = TRUE, col_random = FALSE),
 h4 = b |> W("intercept", c("female", "black")) |> W("age8", random = TRUE) |> L2("intercept", row_predictors = "schpov", row_predictors_random = "schpov") |>
   L2("intercept", row_predictors = "schpov", col_predictors = "disadv", l2coef = "black"),
 h5 = b |> W("intercept", "black") |> W("age8", "black") |> L2("intercept", row_random = TRUE, col_random = FALSE) |> L2("age8", row_random = FALSE, col_random = TRUE) |>
   L2("age8", col_predictors = "disadv", l2coef = "black"),
 h6 = b |> W("age8", random = TRUE) |> L2("intercept", row_predictors = "schpov", row_random = FALSE, col_random = TRUE) |> L2("age8", row_random = TRUE, col_random = TRUE),
 h7 = hlm_model_crossed(d, "math") |> W("intercept", "black") |> L2("intercept", row_predictors = "schpov") |> L2("intercept", col_predictors = "disadv", l2coef = "black"))
hlm <- function(k) { t <- gsub("\\s+", " ", paste(readLines(paste0(k, ".txt"), warn = FALSE), collapse = " "))
  dev <- as.numeric(sub(".*Deviance = ([0-9.]+).*", "\\1", t)); npar <- as.integer(sub(".*parameters = ([0-9]+).*", "\\1", t))
  fx <- strsplit(strsplit(t, "Final estimation of fixed effects")[[1]][2], "Final estimation of level-1")[[1]][1]
  m <- regmatches(fx, gregexpr("[θγβ] [0-9]+ (-?[0-9.]+) ([0-9.]+) -?[0-9.]+ ([0-9]+)", fx))[[1]]
  v <- do.call(rbind, lapply(strsplit(m, " "), function(z) as.numeric(z[c(3, 4, 6)])))
  list(dev = dev, npar = npar, coef = v[, 1], se = v[, 2], df = v[, 3], it = sub(".*Final Results - iteration ([0-9]+).*", "\\1", t)) }
res <- NULL
for (k in names(M)) { f <- run_crossed(M[[k]]); h <- hlm(k)
  res <- rbind(res, data.frame(model = k, it = h$it, dev_hlm = h$dev, dev_ours = round(f$deviance, 6), npar = paste(h$npar, f$npar),
    df_match = identical(as.numeric(h$df), unname(f$df)), max_coef_diff = signif(max(abs(h$coef - f$gamma)), 3), max_se_diff = signif(max(abs(h$se - sqrt(diag(f$vcov)))), 3)))
  if (!identical(as.numeric(h$df), unname(f$df))) cat(k, "HLM df", h$df, " ours", f$df, "\n")
}
print(res)
print(M$h3)
