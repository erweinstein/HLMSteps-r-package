# Makes mm_patients.csv, mm_nurses.csv and mm_clinics.csv (Rscript make_mm_example.R <folder>)
# Simulated multiple-membership data: patients in clinics, each seen by 1 to 4 of the clinic's nurses
set.seed(20261205)
K <- 20; npk <- 5; J <- K * npk; npat <- 75
clinics <- data.frame(clinic = 1:K, urban = rbinom(K, 1, 0.5), size = round(runif(K, 20, 80)))
nurses <- data.frame(nurse = 100 + seq_len(J), clinic = rep(1:K, each = npk), exper = round(runif(J, 1, 30)), bsn = rbinom(J, 1, 0.6))
u <- rnorm(J, 0, 3); ub <- rnorm(J, 0, 0.6); c0 <- rnorm(K, 0, 2); cb <- rnorm(K, 0, 0.4)
pts <- list(); id <- 0
for (k in 1:K) for (i in seq_len(npat)) {
  id <- id + 1; m <- sample(1:4, 1, prob = c(0.3, 0.35, 0.2, 0.15))
  nj <- sample(which(nurses$clinic == k), m); w <- rgamma(m, 2); w <- round(w / sum(w), 3); w[m] <- round(1 - sum(w[-m]), 3)
  age <- round(rnorm(1, 60, 12)); sev <- sample(0:10, 1)
  xb <- sum(w * nurses$exper[nj]); ef <- sum(w * u[nj]); eb <- sum(w * ub[nj])
  sat <- 70 + 0.15 * xb - 1.2 * sev + 2.5 * clinics$urban[k] + c0[k] + ef + rnorm(1, 0, 8)
  eta <- -1.6 + 0.18 * sev - 0.03 * xb + cb[k] + eb
  r <- c(patient = id, clinic = k, age = age, severity = sev, satisfy = round(sat, 2), readmit = rbinom(1, 1, plogis(eta)),
         nurse1 = NA, nurse2 = NA, nurse3 = NA, nurse4 = NA, w1 = NA, w2 = NA, w3 = NA, w4 = NA)
  r[paste0("nurse", 1:m)] <- nurses$nurse[nj]; r[paste0("w", 1:m)] <- w
  pts[[id]] <- r
}
pts <- as.data.frame(do.call(rbind, pts))
out <- commandArgs(TRUE)[1]
write.csv(pts, file.path(out, "mm_patients.csv"), row.names = FALSE, na = "")
write.csv(nurses[, c("nurse", "exper", "bsn")], file.path(out, "mm_nurses.csv"), row.names = FALSE)
write.csv(clinics, file.path(out, "mm_clinics.csv"), row.names = FALSE)
