set.seed(20261112)
L <- 12; nst <- 28
clus <- data.frame(schid = 1:L, sector = rbinom(L, 1, .5))
tch <- expand.grid(s = 1:2, grade = 1:3, schid = 1:L); tch$tid <- seq_len(nrow(tch))
tch$exper <- round(runif(nrow(tch), 0, 20)); tch$trt <- rbinom(nrow(tch), 1, .4)
d_l <- rnorm(L, 0, sqrt(30)); d_l1 <- rnorm(L, 0, sqrt(4))
c_k <- rnorm(nrow(tch), 0, sqrt(15)); c_k1 <- rnorm(nrow(tch), 0, sqrt(3))
rows <- list(); l1 <- list(); sid <- 0
for (l in 1:L) for (i in 1:nst) {
  sid <- sid + 1; fem <- rbinom(1, 1, .5); rows[[sid]] <- data.frame(studid = sid, female = fem)
  b <- MASS::mvrnorm(1, c(0, 0), matrix(c(60, -3, -3, 6), 2))
  sch <- rep(l, 3); if (runif(1) < .15 && l < L) { mv <- sample(2:3, 1); sch[mv:3] <- sample((l + 1):L, 1) }
  obs <- if (runif(1) < .2) sort(sample(1:3, 2)) else 1:3
  cum <- 0
  for (g in 1:3) {
    k <- tch$tid[tch$schid == sch[g] & tch$grade == g][sample(2, 1)]
    yr <- g - 2; cl <- sch[g]
    cum <- cum + c_k[k]
    y <- 600 + 5 * clus$sector[cl] + 3 * fem + 0.2 * tch$exper[k] + d_l[cl] + b[1] + c_k[k] +
         (20 + 2 * clus$sector[cl] + d_l1[cl] + b[2] + c_k1[k]) * yr + 4 * tch$trt[k] + rnorm(1, 0, sqrt(80))
    if (g %in% obs) l1[[length(l1) + 1]] <- data.frame(studid = sid, schid = cl, tid = k, y = round(y, 3), year = yr, trt = tch$trt[k])
  } }
d1 <- do.call(rbind, l1); d1 <- d1[order(d1$studid, d1$schid, d1$tid), ]
dr <- do.call(rbind, rows); dc <- tch[order(tch$schid, tch$tid), c("schid", "tid", "exper")]
D <- "/root/wineprefix/drive_c/data/"
write.csv(d1, paste0(D, "c3l1.txt"), row.names = FALSE, quote = FALSE)
write.csv(dr, paste0(D, "c3row.txt"), row.names = FALSE, quote = FALSE)
write.csv(dc, paste0(D, "c3col.txt"), row.names = FALSE, quote = FALSE)
write.csv(clus, paste0(D, "c3clus.txt"), row.names = FALSE, quote = FALSE)
cat(nrow(d1), nrow(dr), nrow(dc), L, "movers:", sum(tapply(d1$schid, d1$studid, function(z) length(unique(z))) > 1), "\n")
