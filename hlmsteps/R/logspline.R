# Logspline density estimation (Kooperberg & Stone, 1992; Stone, Hansen, Kooperberg &
# Truong, 1997). The R twin of src/rust/src/logspline.rs: both are ports of the algorithm in
# the CRAN package logspline 2.1.22 (src/nlsd.c), Copyright 1993-2018 Charles Kooperberg,
# under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0).
#
# This version follows the C code operation for operation, sums included (sequential double
# sums, never sum(), whose long-double accumulator rounds differently), so that it chooses
# the same knots: the Rao statistics that choose them solve systems with condition numbers
# near 1e13, which magnify any difference in the last bits of a fit. Indices below are the C
# code's (0-based) plus one where an R vector is indexed.

.LS_MAXKNOTS <- 60L
.LS_MD <- .LS_MAXKNOTS + 5L
.ls_yy7 <- c(0.99930504173577217, 0.99634011677195533, 0.99101337147674429, 0.98333625388462598, 0.97332682778991098,
             0.96100879965205377, 0.94641137485840277, 0.92956917213193957, 0.91052213707850282, 0.88931544599511414,
             0.86599939815409277, 0.84062929625258032, 0.81326531512279754, 0.78397235894334139, 0.75281990726053194,
             0.71988185017161088, 0.68523631305423327, 0.64896547125465731, 0.61115535517239328, 0.57189564620263400,
             0.53127946401989457, 0.48940314570705296, 0.44636601725346409, 0.40227015796399163, 0.35722015833766813,
             0.31132287199021097, 0.26468716220876742, 0.21742364374000708, 0.16964442042399283, 0.12146281929612056,
             0.07299312178779904, 0.02435029266342443)
.ls_ww7 <- c(0.00178328072169643, 0.00414703326056247, 0.00650445796897836, 0.00884675982636395, 0.01116813946013113,
             0.01346304789671864, 0.01572603047602472, 0.01795171577569734, 0.02013482315353021, 0.02227017380838325,
             0.02435270256871087, 0.02637746971505466, 0.02833967261425948, 0.03023465707240248, 0.03205792835485155,
             0.03380516183714161, 0.03547221325688239, 0.03705512854024005, 0.03855015317861563, 0.03995374113272034,
             0.04126256324262353, 0.04247351512365359, 0.04358372452932345, 0.04459055816375657, 0.04549162792741814,
             0.04628479658131442, 0.04696818281621002, 0.04754016571483031, 0.04799938859645831, 0.04834476223480295,
             0.04857546744150343, 0.04869095700913972)
.ls_yy6 <- c(0.238619186083197, 0.661209386466265, 0.932469514203152)
.ls_ww6 <- c(0.467913934572691, 0.360761573048139, 0.171324429379170)

.ls_mylog <- function(x) if (x < 10.0e-250) -575.64627 else log(x)
.ls_myexp <- function(x) if (x > 576) exp(576) else exp(x)
.ls_myexpv <- function(x) exp(pmin(x, 576))
.ls_pol3 <- function(c, x) c[1] + x * (c[2] + x * (c[3] + x * c[4]))
.ls_inp3 <- function(m, c) m[1] * c[1] + m[2] * c[2] + m[3] * c[3] + m[4] * c[4]
.ls_mat3 <- function(m, a, b) {
  x <- 0
  for (i in 1:4) for (j in 1:4) x <- x + m[i + j - 1] * a[i] * b[j]
  x
}

.ls_fctf1 <- function(b0, b1, t1, f1, j) {
  if (f1 < 0) j <- -j
  f <- .ls_mylog(abs(f1)) + b1 * t1 + b0
  if (f > 600) f <- 600
  j * .ls_myexp(f)
}
.ls_fctf2 <- function(b0, b1, t1, t2, f1, f2) {
  i1 <- if (f1 < 0) -1 else 1
  f1 <- .ls_mylog(abs(f1)) + b1 * t1 + b0
  if (f1 > 600) f1 <- 600
  i2 <- if (f2 < 0) -1 else 1
  f2 <- .ls_mylog(abs(f2)) + b1 * t2 + b0
  if (f2 > 600) f2 <- 600
  i2 * .ls_myexp(f2) - i1 * .ls_myexp(f1)
}
# the antiderivative's polynomial factors P_i (coefficients by degree) for x^i e^{b0 + b1 x}
.ls_l1coefs <- function(b) {
  b3 <- numeric(7); b3[1] <- b
  for (i in 2:7) b3[i] <- b3[i - 1] * b
  list(b3[1], c(-b3[2], b3[1]), c(2 * b3[3], -2 * b3[2], b3[1]), c(-6 * b3[4], 6 * b3[3], -3 * b3[2], b3[1]),
       c(24 * b3[5], -24 * b3[4], 12 * b3[3], -4 * b3[2], b3[1]),
       c(-120 * b3[6], 120 * b3[5], -60 * b3[4], 20 * b3[3], -5 * b3[2], b3[1]),
       c(720 * b3[7], -720 * b3[6], 360 * b3[5], -120 * b3[4], 30 * b3[3], -6 * b3[2], b3[1]))
}
.ls_horner <- function(p, t) {
  d <- length(p); f <- p[d]
  if (d > 1) for (k in (d - 1):1) f <- f * t + p[k]
  f
}
.ls_l1int <- function(t1, c, j, what) {
  res <- numeric(7)
  b0 <- c[1]; b1 <- c[2]; b <- 1 / b1
  res[1] <- .ls_fctf1(b0, b1, t1, b, j)
  if (what == 0) return(res)
  p <- .ls_l1coefs(b)
  for (i in 2:7) res[i] <- .ls_fctf1(b0, b1, t1, .ls_horner(p[[i]], t1), j)
  res
}
.ls_l2int <- function(t1, t2, c, what) {
  res <- numeric(7)
  b0 <- c[1]; b1 <- c[2]
  if (b1 != 0) {
    b <- 1 / b1
    res[1] <- .ls_fctf2(b0, b1, t1, t2, b, b)
    if (what == 0) return(res)
    p <- .ls_l1coefs(b)
    for (i in 2:7) res[i] <- .ls_fctf2(b0, b1, t1, t2, .ls_horner(p[[i]], t1), .ls_horner(p[[i]], t2))
    return(res)
  }
  e <- .ls_myexp(b0)
  res[1] <- (t2 - t1) * e
  if (what == 0) return(res)
  f1 <- t1; f2 <- t2
  for (i in 2:7) { f2 <- f2 * t2; f1 <- f1 * t1; res[i] <- e * (f2 - f1) / i }
  res
}
.ls_m1int <- function(k1, k2, what, c) {
  vv <- numeric(7)
  if (k2 == k1) return(vv)
  r1 <- (k2 - k1) / 2; r2 <- (k2 + k1) / 2
  jn <- if (what == 0) 1L else 7L
  for (a in 1:32) {
    y <- .ls_yy7[a] * r1; v <- r1 * .ls_ww7[a]
    for (x in c(r2 - y, r2 + y)) {
      z <- v * .ls_myexp(.ls_pol3(c, x))
      vv[1] <- vv[1] + z
      if (jn > 1) for (i in 2:jn) { z <- z * x; vv[i] <- vv[i] + z }
    }
  }
  vv
}

# Numerical Recipes' ludcmp()/lubksb(), as the C code uses them
.ls_lu <- function(m) {
  n <- nrow(m); a <- m; vv <- numeric(n); idx <- integer(n)
  for (i in seq_len(n)) {
    big <- 0
    for (j in seq_len(n)) if (abs(a[i, j]) > big) big <- abs(a[i, j])
    if (big == 0) return(NULL)
    vv[i] <- 1 / big
  }
  for (j in seq_len(n)) {
    if (j > 1) for (i in 1:(j - 1)) {
      s <- a[i, j]
      if (i > 1) for (k in 1:(i - 1)) s <- s - a[i, k] * a[k, j]
      a[i, j] <- s
    }
    big <- 0; imax <- j
    for (i in j:n) {
      s <- a[i, j]
      if (j > 1) for (k in 1:(j - 1)) s <- s - a[i, k] * a[k, j]
      a[i, j] <- s
      dum <- vv[i] * abs(s)
      if (dum >= big) { big <- dum; imax <- i }
    }
    if (j != imax) {
      tmp <- a[imax, ]; a[imax, ] <- a[j, ]; a[j, ] <- tmp
      vv[imax] <- vv[j]
    }
    idx[j] <- imax
    if (a[j, j] == 0) a[j, j] <- 1e-20
    if (j != n) {
      dum <- 1 / a[j, j]
      for (i in (j + 1):n) a[i, j] <- a[i, j] * dum
    }
  }
  list(a = a, idx = idx, n = n)
}
.ls_lusolve <- function(lu, b) {
  n <- lu$n; a <- lu$a; ii <- 0L
  for (i in seq_len(n)) {
    ip <- lu$idx[i]; s <- b[ip]; b[ip] <- b[i]
    if (ii > 0L) { for (j in ii:(i - 1)) s <- s - a[i, j] * b[j] } else if (s != 0) ii <- i
    b[i] <- s
  }
  for (i in n:1) {
    s <- b[i]
    if (i < n) for (j in (i + 1):n) s <- s - a[i, j] * b[j]
    b[i] <- s / a[i, i]
  }
  b
}
.ls_luinverse <- function(m) {
  n <- nrow(m); lu <- .ls_lu(m); out <- m
  if (is.null(lu)) lu <- list(a = m, idx = seq_len(n), n = n)
  for (j in seq_len(n)) { e <- numeric(n); e[j] <- 1; out[, j] <- .ls_lusolve(lu, e) }
  out
}

# a model: an environment, so that the C code's in-place updates read the same
.ls_space <- function(nd) {
  k <- .LS_MAXKNOTS + 10L + nd %/% 100L + 300L
  s <- new.env()
  s$ndim <- 0L; s$nk <- 0L; s$nip <- k; s$iknots <- integer(.LS_MD); s$ilow <- FALSE; s$iupp <- FALSE
  s$knots <- numeric(.LS_MD); s$aic <- 1e100; s$info <- matrix(0, .LS_MD, .LS_MD); s$score <- numeric(.LS_MD)
  s$ips <- numeric(k); s$low <- 0; s$upp <- 0; s$cth <- 0
  s$beta <- numeric(.LS_MAXKNOTS); s$sumunc <- numeric(.LS_MAXKNOTS)
  s$c1 <- matrix(0, .LS_MAXKNOTS, .LS_MD + 2L)
  s$c2 <- array(0, c(.LS_MAXKNOTS, k + 2L, 4L))
  s$c3 <- matrix(0L, .LS_MAXKNOTS, 2L); s$iks <- matrix(0L, .LS_MAXKNOTS, 5L)
  s
}
.ls_copy <- function(to, from) {
  nip <- from$nip; nk <- from$nk; nd <- from$ndim
  for (v in c("ndim", "nk", "cth", "nip", "aic", "low", "upp", "ilow", "iupp")) assign(v, get(v, from), to)
  to$ips[seq_len(nip)] <- from$ips[seq_len(nip)]
  to$knots[seq_len(nk)] <- from$knots[seq_len(nk)]; to$iknots[seq_len(nk)] <- from$iknots[seq_len(nk)]
  if (nd > 0) {
    i <- seq_len(nd)
    to$score[i] <- from$score[i]; to$info[i, i] <- from$info[i, i]
    to$iks[i, ] <- from$iks[i, ]; to$beta[i] <- from$beta[i]; to$c3[i, ] <- from$c3[i, ]; to$sumunc[i] <- from$sumunc[i]
    to$c1[i, seq_len(nk + 2L)] <- from$c1[i, seq_len(nk + 2L)]
    to$c2[i, seq_len(nip), ] <- from$c2[i, seq_len(nip), ]
  }
  invisible(to)
}

.ls_pompall <- function(f, s, what) {
  nip <- s$nip; nd <- s$ndim
  for (i in 1:(nip - 1)) {
    c <- numeric(4)
    for (k in seq_len(nd)) c <- c + s$beta[k] * s$c2[k, i, ]
    f$coef[i, ] <- c
  }
  ips <- s$ips
  f$kints[1, ] <- if (s$ilow) .ls_l1int(ips[2], f$coef[1, ], 1, what) else .ls_l2int(s$low, ips[2], f$coef[1, ], what)
  if (nip > 3) for (i in 2:(nip - 2)) f$kints[i, ] <- .ls_m1int(ips[i], ips[i + 1], what, f$coef[i, ])
  f$kints[nip - 1, ] <- if (s$iupp) .ls_l1int(ips[nip - 1], f$coef[nip - 1, ], -1, what)
                        else .ls_l2int(ips[nip - 1], s$upp, f$coef[nip - 1, ], what)
  ct <- 0
  for (i in 1:(nip - 1)) ct <- ct + f$kints[i, 1]
  if (!(ct > 0)) { f$xp <- 1L; f$ctheta <- ct; return(0) }
  f$xp <- 0L
  lct <- .ls_mylog(ct)
  cf <- f$coef[f$idata + 1L, , drop = FALSE]
  fv <- cf[, 1] + f$x * (cf[, 2] + f$x * (cf[, 3] + f$x * cf[, 4])) - lct
  fv <- fv[f$lastnew]
  logl <- 0
  for (v in fv) logl <- logl + v
  f$ctheta <- .ls_myexp(-lct)
  if (what == 0) return(logl)
  nf <- f$n
  sc <- numeric(nd); inf <- matrix(0, nd, nd)
  for (j in 1:(nip - 1)) {
    kj <- f$kints[j, ]
    for (k in seq_len(nd)) {
      if (j - 1 >= s$c3[k, 1] && j - 1 <= s$c3[k, 2]) {
        ck <- s$c2[k, j, ]
        sc[k] <- sc[k] + .ls_inp3(kj, ck)
        for (j2 in seq_len(k)) if (j - 1 >= s$c3[j2, 1] && j - 1 <= s$c3[j2, 2])
          inf[k, j2] <- inf[k, j2] + .ls_mat3(kj, ck, s$c2[j2, j, ])
      }
    }
  }
  ct <- f$ctheta
  inf <- nf * inf * ct
  sc <- -nf * sc * ct
  inf <- inf - outer(sc, sc) / nf
  if (what == 1) f$cuu[seq_len(nd)] <- sc
  sc <- sc + s$sumunc[seq_len(nd)]
  inf[upper.tri(inf)] <- t(inf)[upper.tri(inf)]
  s$score[seq_len(nd)] <- sc
  s$info[seq_len(nd), seq_len(nd)] <- inf
  logl
}

.ls_tail_check <- function(s) {
  if (s$ilow && s$iupp && s$beta[1] == 0 && s$beta[2] == 0) return(6L)
  if (s$ilow && s$beta[1] >= 0) return(4L)
  if (s$iupp && s$beta[2] >= 0) return(3L)
  NULL
}
.ls_step <- function(s, factor) {
  s$beta[1] <- if (!s$ilow) s$beta[1] - factor * s$score[1] else -.ls_myexp(factor * s$score[1] + .ls_mylog(-s$beta[1]))
  s$beta[2] <- if (!s$iupp) s$beta[2] - factor * s$score[2] else -.ls_myexp(factor * s$score[2] + .ls_mylog(-s$beta[2]))
  if (s$ndim > 2) { j <- 3:s$ndim; s$beta[j] <- s$beta[j] - factor * s$score[j] }
}

.ls_iterx <- function(f, s) {
  zerror <- 0.000001; maxiter <- 100L; it <- 0L; nd <- s$ndim; lnew <- 0
  while (it < maxiter) {
    logl <- .ls_pompall(f, s, 2); i1 <- f$xp
    if (it == 0 && abs(f$xxa) > 0.01 && f$xxa - logl > 100) {
      lsave <- logl; sv <- s$score[seq_len(nd)]; bv <- s$beta[seq_len(nd)]; iv <- s$info[seq_len(nd), seq_len(nd)]
      s$beta[seq_len(nd)] <- 0
      .ls_startnow(f, s)
      logl <- .ls_pompall(f, s, 2); i2 <- f$xp
      if (lsave > logl) {
        logl <- lsave; s$score[seq_len(nd)] <- sv; s$beta[seq_len(nd)] <- bv; s$info[seq_len(nd), seq_len(nd)] <- iv
      } else i1 <- i2
    }
    if (i1 == 1) return(7L)
    lu <- .ls_lu(s$info[seq_len(nd), seq_len(nd), drop = FALSE])
    if (is.null(lu)) return(2L)
    s$score[seq_len(nd)] <- .ls_lusolve(lu, s$score[seq_len(nd)])
    if (s$ilow) { s$score[1] <- -s$score[1] / s$beta[1]; if (s$score[1] < -100) s$score[1] <- -100 }
    if (s$iupp) { s$score[2] <- -s$score[2] / s$beta[2]; if (s$score[2] < -100) s$score[2] <- -100 }
    factor <- -1
    tc <- .ls_tail_check(s); if (!is.null(tc)) return(tc)
    .ls_step(s, factor)
    repeat {
      tc <- .ls_tail_check(s); if (!is.null(tc)) return(tc)
      lnew <- .ls_pompall(f, s, 0); i <- f$xp
      kk <- (lnew - logl) < -zerror
      if ((lnew - logl) < -zerror * 100 && s$ilow && s$beta[1] > -1e8) kk <- TRUE
      if ((lnew - logl) < -zerror * 100 && s$iupp && s$beta[2] > -1e8) kk <- TRUE
      if (kk || (i == 1 && abs(factor) > 0.1)) {
        i <- 0
        factor <- factor / 2
        .ls_step(s, -factor)
        if (abs(factor) < 0.00001 && ((s$iupp && s$beta[2] > -1e8) || (s$ilow && s$beta[1] > -1e8))) return(5L)
        if (abs(factor) < 0.00001) return(8L)
      }
      if (i == 1) return(7L)
      if (!kk) break
    }
    done <- abs(lnew - logl) < zerror && abs(factor) > 0.96
    if (abs(lnew - logl) < zerror * 100 && s$ilow && s$beta[1] > -1e8) done <- TRUE
    if (abs(lnew - logl) < zerror * 100 && s$iupp && s$beta[2] > -1e8) done <- TRUE
    if (done) break
    it <- it + 1L
  }
  if (it >= maxiter) return(1L)
  logl <- .ls_pompall(f, s, 1)
  f$xxa <- logl; s$aic <- logl; s$cth <- f$ctheta
  0L
}

.ls_iter <- function(f, s) {
  xpp <- s$upp; xll <- s$low; lpp <- s$upp; lll <- s$low; mll <- s$ilow; muu <- s$iupp
  if (!s$ilow && !s$iupp) return(.ls_iterx(f, s))
  n <- 0L
  repeat {
    n <- n + 1L
    if ((s$beta[2] < 0 || !muu) && (s$beta[1] < 0 || !mll)) {
      s$low <- xll; s$ilow <- mll; s$upp <- xpp; s$iupp <- muu
      oops <- .ls_iterx(f, s)
      if (oops == 0 || n == 6L) return(oops)
    }
    s$iupp <- FALSE; s$ilow <- FALSE
    if (muu) s$upp <- 4 * lpp - 3 * s$low
    if (mll) s$low <- 4 * lll - 3 * s$upp
    lpp <- s$upp; lll <- s$low
    oops <- .ls_iterx(f, s)
    s$iupp <- muu; s$upp <- xpp; s$ilow <- mll; s$low <- xll
    if (oops != 0) return(oops)
    if (n >= 6L) return(9999L)
  }
}

.ls_startnow <- function(f, s) {
  s$beta[seq_len(s$ndim)] <- 0
  r0 <- (s$knots[1] + s$knots[2]) / 2; r1 <- (s$knots[s$nk - 1] + s$knots[s$nk]) / 2
  j0 <- 0; j1 <- 0; s0 <- 0; s1 <- 0
  for (x in f$x) {
    if (x < r0) { s0 <- s0 + (r0 - x); j0 <- j0 + 2 }
    if (x > r1) { s1 <- s1 + (x - r1); j1 <- j1 + 2 }
  }
  s0 <- 2 * s0 / j0; s1 <- 2 * s1 / j1
  if (s$ilow) s$beta[1] <- -1 / abs(s0 * s$c1[1, 2])
  if (s$iupp) s$beta[2] <- -1 / abs(s1 * s$c2[2, s$nip + 1L, 2])
}

.ls_getip <- function(f, s) {
  iips <- integer(s$nip + 10L); nip <- 1L
  iips[1] <- -4L; iips[2] <- s$iknots[1]
  s$ips[1] <- s$low; s$ips[2] <- s$knots[1]
  for (i in 2:s$nk) {
    d <- s$iknots[i] - s$iknots[i - 1L]
    j <- as.integer(floor(d / 100)) + 1L
    if (j > 1L) for (k in 1:(j - 1L)) {
      nip <- nip + 1L
      iips[nip + 1L] <- s$iknots[i - 1L] + (k * d) %/% j
      s$ips[nip + 1L] <- f$x[iips[nip + 1L] + 1L]
    }
    nip <- nip + 1L
    s$ips[nip + 1L] <- s$knots[i]; iips[nip + 1L] <- s$iknots[i]
  }
  nip <- nip + 1L
  s$ips[nip + 1L] <- s$upp; iips[nip + 1L] <- f$n + 4L
  nip <- nip + 1L
  s$nip <- nip
  for (i in 0:(nip - 2L)) {
    lo <- max(iips[i + 1L], 0L); hi <- min(iips[i + 2L] - 1L, f$n - 1L)
    if (hi >= lo) f$idata[(lo:hi) + 1L] <- i
  }
  nk <- s$nk
  kips <- f$idata[s$iknots[seq_len(nk)] + 1L]
  s$iks[1, 1:3] <- kips[1:3]
  s$iks[2, 1:3] <- kips[(nk - 2L):nk]
  if (s$ndim > 2) s$iks[3, 1:4] <- kips[(nk - 3L):nk]
  if (s$ndim > 3) for (j in 4:s$ndim) s$iks[j, 1:5] <- kips[(j - 3L):(j + 1L)]
}

.ls_getonec1 <- function(c, i, t, j) {
  # 0-based i and j, as the C code's
  c[i + 1] <- 1
  c[i + 4] <- (t[j + 3] - t[j + 1]) * (t[j + 1] - t[j + 2]) / ((t[j + 3] - t[j + 4]) * (t[j + 2] - t[j + 4]))
  c[i + 3] <- (c[i + 4] * (t[j + 2] - t[j + 4]) + t[j + 2] - t[j + 1]) / (t[j + 3] - t[j + 2])
  c[i + 2] <- -1 - c[i + 4] - c[i + 3]
  c
}
.ls_getc1 <- function(t, i, k) {
  # basis function i (0-based) among k knots: its coefficients, c[1] constant, c[2] linear,
  # c[m + 3] knot m (0-based)
  c <- numeric(.LS_MD + 2L)
  if (i == 0) {
    a <- t[3] - t[1]; b <- t[3] - t[2]
    c[3] <- 1; c[4] <- -a / b; c[5] <- -c[3] - c[4]
    c[2] <- -3 * (t[1] * t[1] + c[4] * t[2] * t[2] + c[5] * t[3] * t[3])
    c[1] <- -t[3] * c[2] - c[3] * a * a * a - c[4] * b * b * b
  }
  if (i == 1) {
    c[k] <- 1
    c[k + 1] <- (t[k - 2] - t[k]) / (t[k] - t[k - 1])
    c[k + 2] <- -c[k + 1] - c[k]
  }
  if (i == 2) c <- .ls_getonec1(c, k - 2, t, k - 4)
  if (i > 2) {
    c <- .ls_getonec1(c, i - 1, t, i - 3)
    d <- .ls_getonec1(numeric(10), 0, t, i - 2)
    a <- 0; b <- 0
    for (j in 0:3) {
      r <- t[k] - t[i + j - 1]; a <- a + d[j + 1] * r * r * r
      r <- t[k] - t[i + j - 2]; b <- b + c[i + j] * r * r * r
    }
    for (j in 0:3) c[i + j + 1] <- c[i + j + 1] - d[j + 1] * b / a
  }
  c
}

.ls_getc2 <- function(f, s) {
  nk <- s$nk; nip <- s$nip
  for (i in seq_len(s$ndim)) {
    i0 <- i - 1L
    c30 <- max(s$iks[i, 1] - 1L, 0L); c31 <- s$iks[i, 3] + 1L
    if (i0 == 0) c30 <- 0L
    if (i0 == 1 || i0 == 2) c31 <- nip
    if (i0 > 2) c31 <- s$iks[i, 5] + 1L
    s$c3[i, ] <- c(c30, c31)
    # (row nip isn't cleared, as in the C code; see the Rust twin)
    s$c2[i, seq_len(nip), ] <- 0
    l <- if (i0 <= 1) 3L else if (i0 == 2) 4L else 5L
    for (j in c30:c31) {
      cc <- s$c2[i, j + 1L, ]
      if (i0 == 0) { cc[1] <- cc[1] + s$c1[i, 1]; cc[2] <- cc[2] + s$c1[i, 2] }
      for (n in 0:(l - 1L)) {
        m <- if (i0 == 0) n else if (i0 == 1) nk - 3L + n else if (i0 == 2) nk - 4L + n else i0 + n - 3L
        a <- s$knots[m + 1L]; b <- s$c1[i, m + 3L]
        if (j >= s$iks[i, n + 1L]) {
          cc[4] <- cc[4] + b; b <- a * b
          cc[3] <- cc[3] - 3 * b; b <- a * b
          cc[2] <- cc[2] + 3 * b; b <- a * b
          cc[1] <- cc[1] - b
        }
      }
      s$c2[i, j + 1L, ] <- cc
    }
    sm <- 0
    for (m in seq_len(f$n)) {
      l2 <- f$idata[m]
      if (l2 >= c30 && l2 <= c31) sm <- sm + .ls_pol3(s$c2[i, l2 + 1L, ], f$x[m])
    }
    s$sumunc[i] <- sm
  }
}

.ls_setupspace <- function(f, s) {
  .ls_getip(f, s)
  for (i in seq_len(s$ndim)) s$c1[i, ] <- .ls_getc1(s$knots, i - 1L, s$nk)
  .ls_getc2(f, s)
}

.ls_startspace <- function(f, s, strt) {
  k <- f$n; ok <- TRUE
  if (strt == 0) {
    s$iknots[1:3] <- c(0L, k %/% 2L, k - 1L)
    s$knots[1:3] <- f$x[s$iknots[1:3] + 1L]
    s$nk <- 3L; s$ndim <- 2L
  }
  if (strt < 0) {
    l <- 0L
    if (strt == -1) {
      l <- s$nk; r <- l + 2
      if (l > 3) { sv <- l / (l - 3); for (i in 1:(l - 2L)) s$iknots[i + 1L] <- as.integer(trunc((((i - 1) * sv + 1) / r) * k)) }
      else s$iknots[2] <- as.integer(trunc((k - 1) / 2))
      s$iknots[1] <- 0L; s$iknots[l] <- k - 1L
    }
    if (strt == -2) {
      l <- s$nk; r <- l + 4
      if (l > 3) { sv <- (l + 2) / (l - 3); for (i in 1:(l - 2L)) s$iknots[i + 1L] <- as.integer(trunc((((i - 1) * sv + 1) / r) * k)) }
      else s$iknots[2] <- as.integer(trunc((k - 1) / 2))
      s$iknots[1] <- 1L; s$iknots[l] <- k - 2L
    }
    if (strt == -3) {
      l <- s$nk - 2L; r <- l + 2
      sv <- if (l > 3) l / (l - 3) else 0
      if (l > 2) for (i in 1:(l - 2L)) s$iknots[i + 2L] <- as.integer(trunc((((i - 1) * sv + 1) / r) * (k - 8) + 4))
      s$iknots[2] <- 4L; s$iknots[l + 1L] <- k - 5L; s$iknots[1] <- 0L; s$iknots[l + 2L] <- k - 1L
      l <- l + 2L
    }
    for (i in seq_len(l)) {
      s$knots[i] <- f$x[s$iknots[i] + 1L]
      if (i > 1 && s$knots[i] <= s$knots[i - 1]) ok <- FALSE
    }
    s$nk <- l
    if (!ok) ok <- .ls_rearrange(f, s)
    if (!ok) return(FALSE)
    s$ndim <- l - 1L
  }
  if (s$ilow) s$low <- f$x[1]
  if (s$iupp) s$upp <- f$x[k]
  .ls_setupspace(f, s)
  .ls_startnow(f, s)
  ok
}

.ls_rearrange <- function(f, s) {
  nk <- s$nk
  # the C code keeps each value greater than the last one kept
  sorted <- numeric(0); ix <- integer(0); last <- -Inf
  for (i in seq_len(f$n)) if (i == 1 || f$x[i] > last) { sorted <- c(sorted, f$x[i]); ix <- c(ix, i - 1L); last <- f$x[i] }
  k <- length(sorted); jx <- integer(nk); is <- 1L
  for (i in seq_len(nk)) for (j in is:k) if (s$knots[i] <= sorted[j]) { jx[i] <- j; is <- j; break }
  for (r in 1:10) {
    for (j in 2:(nk - 1)) if (jx[j] == jx[j - 1] && jx[j + 1] > jx[j]) jx[j] <- jx[j] + 1L
    for (j in (nk - 1):2) if (jx[j] == jx[j + 1] && jx[j - 1] < jx[j]) jx[j] <- jx[j] - 1L
  }
  if (any(diff(jx) == 0)) return(FALSE)
  s$iknots[seq_len(nk)] <- ix[jx]; s$knots[seq_len(nk)] <- sorted[jx]
  TRUE
}

.ls_power <- function(s) {
  out <- numeric(s$nk + 2L)
  for (i in seq_len(s$nk + 2L)) { v <- 0; for (k in seq_len(s$ndim)) v <- v + s$beta[k] * s$c1[k, i]; out[i] <- v }
  out
}
.ls_betas_from_power <- function(s, v) {
  k <- s$ndim + 3L
  t1 <- matrix(0, k, k)
  for (i in 1:(k - 3L)) t1[i, ] <- s$c1[i, 1:k]
  for (i in (k - 1L):k) t1[i, i] <- 1
  t1[k - 2L, 1] <- 1
  t1 <- .ls_luinverse(t1)
  for (i in 1:(k - 3L)) { b <- 0; for (j in 1:k) b <- b + t1[j, i] * v[j]; s$beta[i] <- b }
}

.ls_getnewc2 <- function(f, s, loc) {
  nip <- s$nip; tt <- c(loc, s$knots[s$nk - 1L], s$knots[s$nk])
  ii <- integer(3)
  for (j in 1:3) { ii[j] <- nip - 1L; for (i in 1:(nip - 1L)) if (s$ips[i + 1L] >= tt[j]) { ii[j] <- i; break } }
  c30 <- ii[1] - 1L
  if (ii[2] < ii[1] - 1L) c30 <- ii[2]
  if (c30 < 0L) c30 <- 0L
  c31 <- nip + 1L
  cc <- c(1, (tt[1] - tt[3]) / (tt[3] - tt[2]), (tt[2] - tt[1]) / (tt[3] - tt[2]))
  c2 <- matrix(0, nip + 2L, 4)
  for (j in c30:c31) for (j1 in 1:3) if (j >= ii[j1]) {
    c2[j + 1L, 4] <- c2[j + 1L, 4] + cc[j1]
    c2[j + 1L, 3] <- c2[j + 1L, 3] - 3 * cc[j1] * tt[j1]
    c2[j + 1L, 2] <- c2[j + 1L, 2] + 3 * cc[j1] * tt[j1] * tt[j1]
    c2[j + 1L, 1] <- c2[j + 1L, 1] - cc[j1] * tt[j1] * tt[j1] * tt[j1]
  }
  big <- nip + 100L; j0ext <- big
  if (tt[1] < s$ips[2]) j0ext <- 0L
  else if (nip > 3L) for (i in 1:(nip - 3L)) {
    if (tt[1] == s$ips[i + 1L]) j0ext <- -1L else if (tt[1] < s$ips[i + 2L]) j0ext <- i
    if (j0ext < nip + 50L) break
  }
  if (j0ext > nip + 50L) j0ext <- nip - 2L
  c2ext <- numeric(4)
  for (j1 in 1:3) if (tt[j1] <= tt[1]) {
    c2ext[4] <- c2ext[4] + cc[j1]; c2ext[3] <- c2ext[3] - 3 * cc[j1] * tt[j1]
    c2ext[2] <- c2ext[2] + 3 * cc[j1] * tt[j1] * tt[j1]; c2ext[1] <- c2ext[1] - cc[j1] * tt[j1] * tt[j1] * tt[j1]
  }
  intext <- numeric(7)
  if (j0ext >= 0L) {
    coef <- numeric(4)
    for (k in seq_len(s$ndim)) coef <- coef + s$beta[k] * s$c2[k, j0ext + 1L, ]
    if (j0ext == 0L) intext <- if (s$ilow) .ls_l1int(tt[1], coef, 1, 1) else .ls_l2int(s$low, tt[1], coef, 1)
    if (j0ext == nip - 2L) intext <- .ls_l2int(s$ips[j0ext + 1L], tt[1], coef, 1)
    if (j0ext > 0L && j0ext < nip - 2L) intext <- .ls_m1int(s$ips[j0ext + 1L], tt[1], 1, coef)
  }
  sm <- 0
  for (j1 in seq_len(f$n)) {
    j0 <- f$idata[j1]
    if (j0 >= c30 && j0 <= c31) {
      sm <- sm + if (j0 != j0ext || tt[1] > f$x[j1]) .ls_pol3(c2[j0 + 1L, ], f$x[j1]) else .ls_pol3(c2ext, f$x[j1])
    }
  }
  list(c2 = c2, c3 = c(c30, c31), sumunc = sm, j0ext = j0ext, intext = intext, c2ext = c2ext)
}

.ls_rao <- function(f, s, loc) {
  nd <- s$ndim; bb <- .ls_getnewc2(f, s, loc)
  j0ext <- bb$j0ext; int2 <- numeric(7)
  if (j0ext >= 0L) int2 <- f$kints[j0ext + 1L, ] - bb$intext
  # save22coden()
  i1 <- s$nip - 1L; czz <- numeric(nd + 1L); cz <- 0
  split <- j0ext >= 0L && j0ext < i1
  if (split) f$kints[j0ext + 1L, ] <- f$kints[j0ext + 1L, ] - int2
  for (j in 0:(i1 - 1L)) if (j >= bb$c3[1] && j <= bb$c3[2]) {
    kj <- f$kints[j + 1L, ]; cb <- bb$c2[j + 1L, ]
    for (k in seq_len(nd)) if (j >= s$c3[k, 1] && j <= s$c3[k, 2]) czz[k] <- czz[k] + .ls_mat3(kj, s$c2[k, j + 1L, ], cb)
    cz <- cz + .ls_inp3(kj, cb)
    czz[nd + 1L] <- czz[nd + 1L] + .ls_mat3(kj, cb, cb)
  }
  if (split) {
    j <- j0ext
    for (k in seq_len(nd)) if (j >= s$c3[k, 1] && j <= s$c3[k, 2] && j >= bb$c3[1] && j <= bb$c3[2])
      czz[k] <- czz[k] + .ls_mat3(int2, s$c2[k, j + 1L, ], bb$c2ext)
    cz <- cz + .ls_inp3(int2, bb$c2ext)
    czz[nd + 1L] <- czz[nd + 1L] + .ls_mat3(int2, bb$c2ext, bb$c2ext)
    f$kints[j + 1L, ] <- f$kints[j + 1L, ] + int2
  }
  # praox()
  nf <- f$n; ct <- f$ctheta
  iext <- nf * czz * ct
  sext <- -nf * cz * ct
  if (nd > 0) iext[seq_len(nd)] <- iext[seq_len(nd)] - sext * f$cuu[seq_len(nd)] / nf
  iext[nd + 1L] <- iext[nd + 1L] - sext * sext / nf
  sext <- sext + bb$sumunc
  ii <- matrix(0, nd + 1L, nd + 1L)
  ii[seq_len(nd), seq_len(nd)] <- s$info[seq_len(nd), seq_len(nd)]
  ii[nd + 1L, ] <- iext; ii[, nd + 1L] <- iext
  ss <- c(numeric(nd), sext); r <- sext
  lu <- .ls_lu(ii)
  if (!is.null(lu)) ss <- .ls_lusolve(lu, ss)
  ss[nd + 1L] * r
}

.ls_dlocation <- function(what, x, nx, k) {
  if (what == 1) {
    if (x[1] > k) return(0L)
    if (x[nx] <= k) return(nx - 1L)
    i <- which(x[-1] > k & x[-nx] <= k)
    if (length(i)) return(i[1] - 1L)
  }
  if (x[nx] < k) return(nx - 1L)
  if (x[1] >= k) return(0L)
  i <- which(x[-1] >= k & x[-nx] < k)
  if (length(i)) return(i[1])
  nx
}
.ls_findyl <- function(u, l, x) {
  if (x[l + 1] == x[u + 1]) return(-1L)
  i <- (u + l - 1L) %/% 2L
  if (x[i + 1] != x[u + 1]) return(i)
  i <- (i + l) %/% 2L
  if (x[i + 1] != x[u + 1]) return(i)
  l
}
.ls_findyr <- function(u, l, x) {
  if (x[l + 1] == x[u + 1]) return(-1L)
  i <- (u + l + 1L) %/% 2L
  if (x[i + 1] != x[l + 1]) return(i)
  i <- (i + u) %/% 2L
  if (x[i + 1] != x[l + 1]) return(i)
  u
}

.ls_adddim <- function(f, s, s2, mind) {
  .ls_copy(s2, s)
  x <- f$x; nx <- f$n
  loloc <- 0L; uploc <- 0L; bestloc <- -1L; besti <- 0L; bestrao <- -1
  for (i in 0:s$nk) {
    ll <- 0L; uu <- 0L
    if (i == 0) {
      uu <- .ls_dlocation(0, x, nx, s$knots[1])
      if (uu < mind) now <- -1L else { now <- (uu - 1L) %/% 2L; if (uu - now < mind + 1L) now <- uu - mind - 1L; ll <- 0L; uu <- uu - mind - 1L }
    } else if (i == s$nk) {
      ll <- .ls_dlocation(1, x, nx, s$knots[s$nk])
      if (nx - 1L - ll < mind) now <- -1L else { now <- (nx + ll) %/% 2L; if (now - ll < mind + 1L) now <- ll + mind + 1L; uu <- nx - 1L; ll <- ll + mind + 1L }
    } else {
      ll <- .ls_dlocation(1, x, nx, s$knots[i]); uu <- .ls_dlocation(0, x, nx, s$knots[i + 1L])
      if (uu - ll < 2L * mind + 1L) now <- -1L else { uu <- uu - mind - 1L; ll <- ll + mind + 1L; now <- (uu + ll) %/% 2L }
    }
    if (now >= 0L) {
      r <- .ls_rao(f, s, x[now + 1L])
      if (r > bestrao) { loloc <- ll; uploc <- uu; bestloc <- now; bestrao <- r; besti <- i }
    }
  }
  if (bestloc < 0L) return(FALSE)
  while (x[uploc + 1L] > x[loloc + 1L]) {
    n2 <- .ls_findyr(uploc, bestloc, x); r2 <- if (n2 >= 0L) .ls_rao(f, s, x[n2 + 1L]) else bestrao
    n1 <- .ls_findyl(bestloc, loloc, x); r1 <- if (n1 >= 0L) .ls_rao(f, s, x[n1 + 1L]) else bestrao
    if (bestrao >= r2 && bestrao >= r1) loloc <- uploc
    else if (r1 > bestrao) { uploc <- bestloc; bestloc <- n1; bestrao <- r1 }
    else { loloc <- bestloc; bestloc <- n2; bestrao <- r2 }
  }
  if (bestloc < 0L) return(FALSE)
  nk <- s$nk
  if (besti == nk) { s$knots[nk + 1L] <- x[bestloc + 1L]; s$iknots[nk + 1L] <- bestloc }
  else {
    for (i in nk:(besti + 1L)) { s$knots[i + 1L] <- s$knots[i]; s$iknots[i + 1L] <- s$iknots[i] }
    s$knots[besti + 1L] <- x[bestloc + 1L]; s$iknots[besti + 1L] <- bestloc
  }
  s$nk <- s$nk + 1L; s$ndim <- s$ndim + 1L
  .ls_setupspace(f, s)
  v1 <- c(.ls_power(s2), 0)
  if (s2$nk >= besti + 1L) for (i in s2$nk:(besti + 1L)) v1[i + 3L] <- v1[i + 2L]
  v1[besti + 3L] <- 0
  .ls_betas_from_power(s, v1)
  TRUE
}

.ls_solver <- function(A, s) {
  # beta - H^-1 A'(A H^-1 A')^-1 A beta, with s$info holding H^-1 and A's rows in A
  i <- s$ndim; j <- nrow(A); Hi <- s$info[seq_len(i), seq_len(i), drop = FALSE]
  c1 <- matrix(0, i, j)
  for (k0 in seq_len(i)) for (k1 in seq_len(j)) { v <- 0; for (k2 in seq_len(i)) v <- v + Hi[k0, k2] * A[k1, k2]; c1[k0, k1] <- v }
  c2 <- matrix(0, j, j)
  for (k0 in seq_len(j)) for (k1 in seq_len(j)) { v <- 0; for (k2 in seq_len(i)) v <- v + A[k0, k2] * c1[k2, k1]; c2[k0, k1] <- v }
  c2 <- .ls_luinverse(c2)
  c3 <- matrix(0, i, j)
  for (k0 in seq_len(i)) for (k1 in seq_len(j)) { v <- 0; for (k2 in seq_len(j)) v <- v + c1[k0, k2] * c2[k2, k1]; c3[k0, k1] <- v }
  r1 <- numeric(i)
  for (k0 in seq_len(i)) {
    v <- s$beta[k0]
    for (k1 in seq_len(i)) { p <- 0; for (k2 in seq_len(j)) p <- p + c3[k0, k2] * A[k2, k1]; v <- v - p * s$beta[k1] }
    r1[k0] <- v
  }
  r1
}
.ls_redo1 <- function(s, irmax, k) {
  i0 <- 0L; i1 <- 2L; i2 <- 3L
  if (irmax == 2) i1 <- 1L
  if (irmax == 0) i0 <- 1L
  t <- s$knots; c <- s$c1[1, ]; c[1:(k + 2L)] <- 0
  a <- t[i2 + 1L] - t[i0 + 1L]; b <- t[i2 + 1L] - t[i1 + 1L]
  c[i0 + 3L] <- 1; c[i1 + 3L] <- -a / b; c[i2 + 3L] <- -1 - c[i1 + 3L]
  c[2] <- -3 * (t[i0 + 1L] * t[i0 + 1L] + c[i1 + 3L] * t[i1 + 1L] * t[i1 + 1L] + c[i2 + 3L] * t[i2 + 1L] * t[i2 + 1L])
  c[1] <- -t[i2 + 1L] * c[2] - c[i0 + 3L] * a * a * a - c[i1 + 3L] * b * b * b
  s$c1[1, ] <- c
}
.ls_redo2 <- function(s, irmax, k) {
  i0 <- k - 4L; i1 <- k - 3L; i2 <- k - 1L
  if (irmax == k - 3L) i1 <- k - 2L
  if (irmax == k - 1L) i2 <- k - 2L
  t <- s$knots; c <- s$c1[2, ]; c[1:(k + 2L)] <- 0
  c[i0 + 3L] <- 1; c[i1 + 3L] <- (t[i0 + 1L] - t[i2 + 1L]) / (t[i2 + 1L] - t[i1 + 1L]); c[i2 + 3L] <- -1 - c[i1 + 3L]
  s$c1[2, ] <- c
}
.ls_refit2 <- function(s2, k, r) {
  m2 <- matrix(0, k + 3L, k + 3L)
  for (i in seq_len(k)) m2[i, ] <- s2$c1[i, 1:(k + 3L)]
  for (i in (k + 2L):(k + 3L)) m2[i, i] <- 1
  m2[k + 1L, 1] <- 1
  m2 <- .ls_luinverse(m2)
  for (i in seq_len(k)) { b <- 0; for (j in 1:(k + 3L)) b <- b + m2[j, i] * r[j]; s2$beta[i] <- b }
}

.ls_remdim <- function(f, s, s2) {
  nd <- s$ndim
  s$info[seq_len(nd), seq_len(nd)] <- .ls_luinverse(s$info[seq_len(nd), seq_len(nd), drop = FALSE])
  .ls_copy(s2, s)
  ratmax <- 0; irmax <- 1L
  for (i in 0:(s$nk - 1L)) {
    phi <- 0; for (j in seq_len(nd)) phi <- phi + s$beta[j] * s$c1[j, i + 3L]
    phi <- abs(phi)
    se <- 0
    for (j in seq_len(nd)) for (k in seq_len(nd)) se <- se - s$c1[j, i + 3L] * s$c1[k, i + 3L] * s$info[j, k]
    se <- sqrt(abs(se))
    if (se > phi * ratmax) { ratmax <- se / phi; irmax <- i }
  }
  s$nk <- s$nk - 1L; s$ndim <- s$ndim - 1L
  if (irmax < s$nk) for (i in irmax:(s$nk - 1L)) { s$iknots[i + 1L] <- s$iknots[i + 2L]; s$knots[i + 1L] <- s$knots[i + 2L] }
  .ls_setupspace(f, s)
  # betarem()
  k <- s2$ndim
  A <- matrix(s2$c1[seq_len(k), irmax + 3L], 1)
  r1 <- .ls_solver(A, s2)
  if ((s$ilow && r1[1] >= 0) || (s$iupp && r1[2] >= 0)) {
    if (s$ilow && !s$iupp) {
      if (irmax <= 2) { r0 <- .ls_power(s2); .ls_redo1(s2, irmax, k); .ls_refit2(s2, k, r0) }
      A <- rbind(s2$c1[seq_len(k), irmax + 3L], c(1, numeric(k - 1L)))
      x0 <- s2$beta[1]; s2$beta[1] <- 0
      r1 <- .ls_solver(A, s2); r1[1] <- r1[1] + x0
    }
    if (!s$ilow && s$iupp) {
      if (irmax + 2L >= k) { r0 <- .ls_power(s2); .ls_redo2(s2, irmax, s2$nk); .ls_refit2(s2, k, r0) }
      A <- rbind(s2$c1[seq_len(k), irmax + 3L], c(0, 1, numeric(k - 2L)))
      x0 <- s2$beta[2]; s2$beta[2] <- 0
      r1 <- .ls_solver(A, s2); r1[2] <- r1[2] + x0
    }
    if (s$ilow && s$iupp) {
      if (irmax + 3L > k || irmax <= 2) {
        r0 <- .ls_power(s2)
        if (irmax <= 2) .ls_redo1(s2, irmax, k)
        if (irmax + 3L > k) .ls_redo2(s2, irmax, s2$nk)
        .ls_refit2(s2, k, r0)
      }
      A <- rbind(s2$c1[seq_len(k), irmax + 3L], c(1, numeric(k - 1L)), c(0, 1, numeric(k - 2L)))
      x0 <- s2$beta[1]; s2$beta[1] <- 0; y0 <- s2$beta[2]; s2$beta[2] <- 0
      r1 <- .ls_solver(A, s2); r1[1] <- r1[1] + x0; r1[2] <- r1[2] + y0
    }
  }
  s2$beta[seq_len(s2$ndim)] <- r1
  w <- c(.ls_power(s2), 0)
  nk2 <- s2$nk
  if (irmax < nk2) for (i in irmax:(nk2 - 1L)) w[i + 3L] <- w[i + 4L]
  .ls_betas_from_power(s, w)
}

.ls_five00 <- function(k, n) {
  fi <- 4; rr <- numeric(k + 1)
  j <- floor((k - 1) / 2 + 0.99); j2 <- floor((k - 1) / 2)
  eps1 <- fi - ((n - 1) / fi)^(1 / (j - 1)); if (eps1 > 0) eps1 <- 0
  eps2 <- fi - 1
  rr[1] <- 1; rr[k + 1] <- n
  i1 <- 0
  while (i1 < 100) {
    if (i1 == 0 || eps2 - eps1 > 0.0001) {
      eps <- (eps1 + eps2) / 2; s <- 1; w <- fi
      if (j2 >= 1) for (i in 1:j2) {
        s <- s + w; rr[i + 1] <- s; rr[k - i] <- n + 1 - s
        v <- fi - i * eps; if (v < 1) v <- 1
        w <- w * v
      }
      if (2 * j == k) s <- s + w / 2 else rr[j + 1] <- (n + 1) / 2
      if (2 * s >= n + 1) eps1 <- eps else eps2 <- eps
      i1 <- i1 + 1
    } else i1 <- 100
  }
  (rr[seq_len(k)] - 1) / (n - 1)
}
.ls_five <- function(data, k, ilow_inf, iupp_inf, same) {
  n1 <- length(data)
  rr <- if (ilow_inf && iupp_inf) .ls_five00(k, n1)
        else if (ilow_inf || iupp_inf) {
          # (only the first k doubled, as in the C code)
          r <- .ls_five00(2 * k - 1, 2 * n1); r[seq_len(k)] <- 2 * r[seq_len(k)]
          if (!iupp_inf) 1 - r[(2 * k - 1):k] else r[seq_len(k)]
        } else (0:(k - 1)) / (k - 1)
  ee <- numeric(n1 + 1); h1 <- numeric(n1 + 2)
  ee[1] <- 1; h1[2] <- 1; l <- 0L
  for (i in 2:n1) {
    if (same[i]) h1[l + 2L] <- h1[l + 2L] + 1
    else { l <- l + 1L; ee[l + 1L] <- data[i]; h1[l + 2L] <- h1[l + 1L] + 1 }
  }
  for (i in seq_len(l)) h1[i] <- 0.5 * (h1[i] + h1[i + 1])
  h2 <- h1[1]; h3 <- 0
  for (i in seq_len(l)) { h1[i] <- h1[i] - h2; if (h1[i] > h3) h3 <- h1[i] }
  h1[seq_len(l)] <- h1[seq_len(l)] / h3
  kts <- numeric(k); kts[1] <- data[1]; kts[k] <- data[n1]
  if (k > 2) for (i in 2:(k - 1)) {
    g1 <- 0L; g2 <- l
    for (j in 0:(l - 1L)) {
      if (h1[j + 1L] <= rr[i] && j > g1) g1 <- j
      if (h1[j + 1L] > rr[i] && j < g2) g2 <- j
    }
    a <- h1[g1 + 1L]; b <- h1[g2 + 1L]; w <- (rr[i] - a) / (b - a)
    kts[i] <- w * ee[g2 + 1L] + (1 - w) * ee[g1 + 1L]
  }
  kts
}

.ls_same <- function(d) {
  n <- length(d); s <- logical(n)
  if (n > 1) for (i in 2:n) s[i] <- d[i] == d[i - 1] || (d[i] != 0 && abs(d[i - 1] / d[i] - 1) < 0.0000000000001)
  s
}

# The pure-R logspline fit; returns logspline_fit()'s value (or stops with logspline()'s
# message and its code in the condition's `code`)
.logspline_r <- function(x, lbound = NULL, ubound = NULL, maxknots = 0, knots = NULL, nknots = 0, penalty = NULL, mind = NULL) {
  stopc <- function(m, code = 0L) stop(structure(class = c("logspline_error", "error", "condition"), list(message = m, call = NULL, code = code)))
  data <- x[!is.na(x)]
  if (length(unique(data)) < 3) stopc("Not enough unique values")
  n <- length(data); if (n < 10) stopc("not enough data")
  data <- sort(data)
  if (!is.null(lbound) && data[1] < lbound) stopc("data below lbound")
  if (!is.null(ubound) && data[n] > ubound) stopc("data above ubound")
  rng <- range(c(data, lbound, ubound))
  user_knots <- !is.null(knots); kts <- numeric(.LS_MD); nkn <- -as.integer(nknots)
  if (user_knots) {
    if (maxknots > 0 && length(knots) > maxknots + 1) stopc("maxknots < length(knots)-1")
    knots <- sort(knots)
    if (!is.null(lbound) && knots[1] < lbound) stopc("data (knots) below lbound")
    if (!is.null(ubound) && knots[length(knots)] > ubound) stopc("data (knots) above ubound")
    if (length(knots) < 3) stopc("need at least three starting knots")
    if (length(knots) > .LS_MD - 5) stopc(paste("at most", .LS_MD - 5, "knots possible"))
    nkn <- length(knots); kts[seq_along(knots)] <- knots
  }
  same <- .ls_same(data)
  ndmax <- as.integer(maxknots)
  md <- if (is.null(mind)) 0L else as.integer(mind)
  if (md < 1) { md <- as.integer(2.5 * n^0.2 + 0.5); if (n %/% md < 10) md <- n %/% 10L; if (md < 3) md <- 3L }
  strt <- nkn
  alpha <- if (!is.null(penalty) && penalty >= 0) penalty else .ls_mylog(n)
  ilow_inf <- is.null(lbound); iupp_inf <- is.null(ubound)
  if (ndmax == 0) ndmax <- -as.integer(floor(4 * n^0.2 + 1))
  if (ndmax > .LS_MAXKNOTS) ndmax <- .LS_MAXKNOTS
  if (strt <= 0) {
    k <- if (nkn < 0) -nkn else as.integer(floor(2.5 * n^0.2 + 1))
    if (k < 3) k <- 3L
    kts[seq_len(k)] <- .ls_five(data, k, ilow_inf, iupp_inf, same); strt <- k
  }
  if (ndmax > 0 && strt > ndmax + 1) strt <- as.integer(floor((ndmax + 3) / 2))
  if (ndmax < 0 && strt > -ndmax) strt <- as.integer(floor((3 - ndmax) / 2))
  f <- new.env()
  f$x <- data; f$n <- n; f$same <- same; f$lastnew <- cummax(ifelse(same, 0L, seq_len(n)))
  k0 <- .LS_MAXKNOTS + 10L + n %/% 100L + 300L
  f$idata <- integer(n); f$kints <- matrix(0, k0 + 10L, 7); f$coef <- matrix(0, k0 + 2L, 4)
  f$ctheta <- 0; f$cuu <- numeric(.LS_MD); f$xxa <- 0; f$xp <- 0L
  best <- .ls_space(n); best$ilow <- ilow_inf; best$iupp <- iupp_inf
  best$low <- if (is.null(lbound)) 0 else lbound; best$upp <- if (is.null(ubound)) 0 else ubound
  best$nk <- strt; best$ndim <- strt - 1L; best$knots[seq_len(strt)] <- kts[seq_len(strt)]
  j <- 0L; y <- -1e100; i <- 0L
  while (i < n) {
    xv <- data[i + 1L]
    if (y <= best$knots[j + 1L] && xv > best$knots[j + 1L]) {
      best$iknots[j + 1L] <- i; j <- j + 1L
      if (j == best$nk) break
      next
    } else y <- xv
    i <- i + 1L
  }
  if (j == best$nk - 1L) best$iknots[best$nk] <- n - 1L
  ls_err <- function(code) {
    m <- switch(as.character(code), "17" = "too many knots beyond data", "18" = "too many knots before data",
                "39" = "too much data close together", "40" = "no model could be fitted", "2" = "error while solving system",
                "8" = , "5" = "too much step-halving", "7" = "numerical problems, likely tail related. Try lbound/ubound",
                "1" = "no convergence",
                "3" = if (user_knots) "right tail too heavy or not enough knots in right tail" else "right tail extremely heavy, try running with ubound",
                "4" = if (user_knots) "left tail too heavy or not enough knots in left tail" else "left tail extremely heavy, try running with lbound",
                "6" = if (user_knots) "both tails too heavy or not enough knots in both tail" else "both tails extremely heavy, try running with lbound and ubound",
                "logspline failed")
    stopc(m, code)
  }
  if (j + 1L < best$nk) ls_err(17L)
  if (best$iknots[2] == 0L) ls_err(18L)
  logs <- rep(-1e150, .LS_MAXKNOTS); ad <- integer(.LS_MAXKNOTS)
  # nlsd()
  trynew <- .ls_space(n); cur <- .ls_space(n)
  .ls_copy(cur, best); cur$iknots <- best$iknots; cur$knots <- best$knots
  code <- 0L; ndim_out <- 0L
  run <- function() {
    if (!.ls_startspace(f, cur, 1)) return(c(39L, 0L))
    ndm2 <- ndmax; ndmx <- abs(ndmax); best$aic <- 1e150
    oops <- 0L; oops2 <- 0L; oops3 <- FALSE; coco <- 0L; f$xxa <- 0; add <- TRUE
    repeat {
      if (!oops3) oops <- .ls_iter(f, cur)
      if ((oops > 0 || oops3) && ndmx > cur$ndim) {
        repeat {
          for (ii in -1:-3) {
            f$xxa <- 0; coco <- coco + 1L
            if (!.ls_startspace(f, cur, ii)) return(c(39L, 0L))
            if (coco == 10L) return(c(39L, 0L))
            oops <- .ls_iter(f, cur); oops2 <- oops2 + 1L
            if (oops == 0) break
          }
          if (!(oops != 0 && ndmx > cur$ndim)) break
        }
      }
      if (oops2 > 2) oops2 <- oops2 - 1L
      if (oops != 0) {
        if (best$aic < -1e149) return(c(40L, 0L))
        .ls_copy(cur, best); add <- FALSE
      }
      if (oops == 0) {
        d <- cur$ndim; logs[d] <<- cur$aic; ad[d] <<- 1L
        cur$aic <- d * alpha - 2 * cur$aic
        if (d == ndmx) add <- FALSE
        if (cur$aic < best$aic) .ls_copy(best, cur)
      }
      if (add && ndm2 < 0) {
        nd <- cur$ndim
        if (nd - 2L > 2L) for (ii in 2:(nd - 3L)) if (logs[nd] - logs[ii] < (nd - ii) / 2 - 0.5) { add <- FALSE; ndmx <- nd }
      }
      if (add) {
        add <- .ls_adddim(f, cur, trynew, md)
        if (!add && oops2 < 2) ndmx <- cur$ndim
        if (!add && oops2 >= 2) { oops3 <- TRUE; add <- TRUE }
      }
      if (!add) break
    }
    if (cur$ndim > 2) repeat {
      if (ndmx > 2) .ls_remdim(f, cur, trynew)
      o <- .ls_iter(f, cur)
      if (o != 0) return(c(o + 100L, ndmx - 1L))
      d <- cur$ndim
      if (cur$aic > logs[d]) { logs[d] <<- cur$aic; ad[d] <<- 2L }
      cur$aic <- d * alpha - 2 * cur$aic
      if (cur$aic < best$aic) .ls_copy(best, cur)
      if (!(cur$aic - best$aic < alpha * (d - 2))) break
    }
    c(if (oops2 > 0) 100L else 0L, ndmx - 1L)
  }
  res <- run()
  code <- res[1]; ndim_out <- res[2]
  if (code > 0 && code < 100) ls_err(code)
  nk <- best$nk
  cc <- numeric(nk + 2L)
  for (i in seq_len(nk + 2L)) { v <- 0; for (k in seq_len(nk - 1L)) v <- v + best$beta[k] * best$c1[k, i]; cc[i] <- v }
  cc[1] <- cc[1] + .ls_mylog(best$cth)
  d <- seq_len(ndim_out); d <- d[ad[d + 1L] != 0]
  logl <- cbind(knots = d + 2, "A(1)/D(2)" = ad[d + 1L], loglik = logs[d + 1L])
  structure(list(knots = best$knots[seq_len(nk)], coef.pol = cc[1:2], coef.kts = cc[-(1:2)], logl = logl,
                 maxknots = ndim_out + 2L, penalty = alpha,
                 bound = c(!is.null(lbound), if (is.null(lbound)) 0 else lbound, !is.null(ubound), if (is.null(ubound)) 0 else ubound),
                 samples = n, range = rng, mind = md, not_all_fitted = code > 100), class = "hlmsteps_logspline")
}

# rpqlsd()'s pieces: integration points and the log density's cubic on each
.ls_pieces <- function(fit, lo, hi, four) {
  knots <- fit$knots; lk <- length(knots); cf <- c(fit$coef.pol, fit$coef.kts); bd <- fit$bound
  nk <- if (four) 4L * lk - 2L else lk + 1L
  kpl <- numeric(nk + 1L); cpl <- matrix(0, nk + 1L, 4)
  for (i in 0:nk) {
    if (i > 0 && i < nk) {
      if (four) {
        j <- floor((i - 1) / 4); r <- i / 4 - j - 0.25
        kpl[i + 1L] <- if (r > 0.01) (1 - r) * knots[j + 1] + r * knots[j + 2] else (1 - r) * knots[j + 1]
      } else kpl[i + 1L] <- knots[i]
    }
    if (i == 0) {
      kpl[1] <- knots[1] - 1
      if (bd[1] > 0.5) kpl[1] <- bd[2] else if (lo < kpl[1]) kpl[1] <- lo - 1
    }
    if (i == nk) {
      kpl[nk + 1L] <- knots[lk] + 1
      if (bd[3] > 0.5) kpl[nk + 1L] <- bd[4] else if (hi + 1 > kpl[nk + 1L]) kpl[nk + 1L] <- hi + 1
    }
    c <- c(cf[1], cf[2], 0, 0); stp <- if (four) 4L else 1L; j <- 0L
    while (i > j * stp && j < lk) {
      b <- cf[j + 3L]; t <- knots[j + 1L]
      c[4] <- c[4] + b; c[3] <- c[3] - 3 * b * t; c[2] <- c[2] + 3 * b * t * t; c[1] <- c[1] - b * t * t * t
      j <- j + 1L
    }
    if (i + 1L >= nk) c[3:4] <- 0
    cpl[i + 1L, ] <- c
  }
  list(kpl = kpl, cpl = cpl)
}
.ls_z1int <- function(t1, c0, j) {
  if (c0[2] < 0) j <- -j
  f1 <- .ls_mylog(abs(1 / c0[2])) + c0[2] * t1 + c0[1]; if (f1 > 600) f1 <- 600
  j * .ls_myexp(f1)
}
.ls_z2int <- function(t1, t2, c0) {
  if (t2 == t1) return(0)
  if (c0[2] != 0) {
    i1 <- if (c0[2] < 0) -1 else 1
    f1 <- .ls_mylog(abs(1 / c0[2])) + c0[2] * t1 + c0[1]; f2 <- f1 + c0[2] * (t2 - t1)
    if (f1 > 600) f1 <- 600
    if (f2 > 600) f2 <- 600
    return(i1 * .ls_myexp(f2) - i1 * .ls_myexp(f1))
  }
  (t2 - t1) * .ls_myexp(c0[1])
}
.ls_z3int <- function(k1, k2, c, six) {
  if (k2 == k1) return(0)
  r1 <- (k2 - k1) / 2; r2 <- (k2 + k1) / 2; vv <- 0
  yy <- if (six) .ls_yy6 else .ls_yy7; ww <- if (six) .ls_ww6 else .ls_ww7
  for (a in seq_along(yy)) {
    y <- yy[a] * r1; v <- r1 * ww[a]
    vv <- vv + v * .ls_myexp(.ls_pol3(c, r2 - y))
    vv <- vv + v * .ls_myexp(.ls_pol3(c, r2 + y))
  }
  vv
}
.ls_setup <- function(fit, lo, hi) {
  cum <- function(pc) {
    k <- pc$kpl; cp <- pc$cpl; nk <- length(k) - 1L; p <- numeric(nk + 1L); bd <- fit$bound
    p[2] <- if (bd[1] > 0.5) .ls_z2int(k[1], k[2], cp[1, ]) else .ls_z1int(k[2], cp[1, ], 1)
    if (nk > 2) for (i in 1:(nk - 2L)) p[i + 2L] <- .ls_z3int(k[i + 1L], k[i + 2L], cp[i + 1L, ], FALSE) + p[i + 1L]
    p[nk + 1L] <- (if (bd[3] > 0.5) .ls_z2int(k[nk], k[nk + 1L], cp[nk, ]) else .ls_z1int(k[nk], cp[nk, ], -1)) + p[nk]
    p
  }
  pc <- .ls_pieces(fit, lo, hi, FALSE); p <- cum(pc); nk <- length(pc$kpl) - 1L
  if (p[nk + 1L] < 0.99999 || p[nk + 1L] > 1.00001) { pc <- .ls_pieces(fit, lo, hi, TRUE); p <- cum(pc) }
  tot <- p[length(p)]
  pc$cpl[, 1] <- pc$cpl[, 1] + log(1 / tot)
  c(pc, list(ppl = p / tot))
}
.ls_cdf_r <- function(fit, q) {
  o <- order(q); qs <- q[o]; lp <- length(qs)
  st <- .ls_setup(fit, qs[1], qs[lp]); k <- st$kpl; cp <- st$cpl; pp <- st$ppl; nk <- length(k) - 1L; bd <- fit$bound
  out <- numeric(lp); j <- 1L
  while (j <= lp && qs[j] <= k[1]) { out[j] <- 0; j <- j + 1L }
  fst <- j
  while (j <= lp && qs[j] <= k[2]) j <- j + 1L
  if (j > fst) for (i in fst:(j - 1L)) out[i] <- if (bd[1] > 0.5) .ls_z2int(k[1], qs[i], cp[1, ]) else .ls_z1int(qs[i], cp[1, ], 1)
  if (nk > 2) for (i in 1:(nk - 2L)) {
    fst <- j
    while (j <= lp && qs[j] <= k[i + 2L]) j <- j + 1L
    if (j > fst) {
      l <- j - 1L; six <- l - fst > 5; c <- cp[i + 1L, ]
      out[fst] <- .ls_z3int(k[i + 1L], qs[fst], c, six)
      if (l > fst) for (m in (fst + 1L):l) out[m] <- .ls_z3int(qs[m - 1L], qs[m], c, six) + out[m - 1L]
      r <- out[l] + .ls_z3int(qs[l], k[i + 2L], c, six); r <- (pp[i + 2L] - pp[i + 1L]) / r
      out[fst:l] <- pp[i + 1L] + out[fst:l] * r
    }
  }
  fst <- j
  while (j <= lp && qs[j] < k[nk + 1L]) j <- j + 1L
  if (j > fst) for (i in fst:(j - 1L)) out[i] <- 1 - (if (bd[3] > 0.5) .ls_z2int(qs[i], k[nk + 1L], cp[nk, ]) else .ls_z1int(qs[i], cp[nk, ], -1))
  if (j <= lp) out[j:lp] <- 1
  res <- numeric(length(q)); res[o] <- out
  if (bd[1] > 0.5) res[q < bd[2]] <- 0
  if (bd[3] > 0.5) res[q > bd[4]] <- 1
  res
}
.ls_pqexpi <- function(version, t, p, cf) {
  if (cf[2] != 0 || version == 1 || version == 3) {
    p <- p * cf[2]
    if (version == 1 && p < 0) return(.ls_myexp(600))
    if (version == 3 && p > 0) return(-.ls_myexp(600))
    if (version == 2 || version == 4) t <- .ls_myexp(t * cf[2] + cf[1])
    if (version == 2 && t + p < 0) return(.ls_myexp(600))
    if (version == 4 && t - p < 0) return(-.ls_myexp(600))
    return(switch(version, (.ls_mylog(p) - cf[1]) / cf[2], (.ls_mylog(t + p) - cf[1]) / cf[2],
                  (.ls_mylog(-p) - cf[1]) / cf[2], (.ls_mylog(t - p) - cf[1]) / cf[2]))
  }
  if (version == 2) return(t + p / .ls_myexp(cf[1]))
  t - p / .ls_myexp(cf[1])
}
.ls_quantile_r <- function(fit, p) {
  o <- order(p); ps <- p[o]; lp <- length(ps); bd <- fit$bound
  st <- .ls_setup(fit, ps[1], ps[lp]); k <- st$kpl; cp <- st$cpl; pp <- st$ppl; nk <- length(k) - 1L
  out <- numeric(lp); j <- 1L
  while (j <= lp && ps[j] <= pp[1]) { out[j] <- if (bd[1] > 0.5) k[1] else -1e100; j <- j + 1L }
  fst <- j
  while (j <= lp && ps[j] <= pp[2]) j <- j + 1L
  if (j > fst) for (i in fst:(j - 1L)) out[i] <- .ls_pqexpi(if (bd[1] > 0.5) 2 else 1, k[1], ps[i], cp[1, ])
  if (nk > 2) for (i in 1:(nk - 2L)) {
    fst <- j
    while (j <= lp && ps[j] <= pp[i + 2L]) j <- j + 1L
    if (j > fst) {
      k0 <- k[i + 1L]; k1 <- k[i + 2L]; c <- cp[i + 1L, ]; p0 <- pp[i + 1L]; p1 <- pp[i + 2L]
      r <- (k1 - k0) / 100
      f1 <- exp(vapply(0:100, function(a) .ls_pol3(c, k0 + r * a), 1))
      y <- numeric(51)
      for (a in 1:50) y[a + 1] <- y[a] + r * (f1[2 * (a - 1) + 1] + 4 * f1[2 * a] + f1[2 * a + 1]) / 3
      sc <- (p1 - p0) / y[51]; y <- p0 + y * sc; y[1] <- p0; y[51] <- p1
      a <- 0L; s2 <- 2 * r
      for (m in fst:(j - 1L)) {
        out[m] <- k0 - 1
        repeat {
          if (ps[m] >= y[a + 1] && ps[m] <= y[a + 2]) out[m] <- k0 + s2 * a + s2 * (ps[m] - y[a + 1]) / (y[a + 2] - y[a + 1])
          else a <- a + 1L
          if (!(out[m] < k0 && a < 50L)) break
        }
      }
    }
  }
  fst <- j
  while (j <= lp && ps[j] < pp[nk + 1L]) j <- j + 1L
  if (j > fst) for (i in fst:(j - 1L)) out[i] <- .ls_pqexpi(if (bd[3] > 0.5) 4 else 3, k[nk + 1L], 1 - ps[i], cp[nk, ])
  if (j <= lp) out[j:lp] <- if (bd[3] > 0.5) k[nk + 1L] else 1e100
  res <- numeric(length(p)); res[o] <- out
  res[p < 0 | p > 1] <- NA
  res
}

#' Logspline density estimation
#'
#' Fits a logspline density to a sample: the log density is a cubic spline, linear beyond
#' the outer knots, whose knots are added one at a time where the Rao statistic is largest
#' and then removed one at a time where the Wald statistic is smallest, the model being
#' chosen by BIC (Kooperberg & Stone, 1992; Stone, Hansen, Kooperberg & Truong, 1997). The
#' algorithm is that of the CRAN package logspline (version 2.1.22; Kooperberg, Apache
#' License 2.0), ported to Rust and to R operation for operation, so the fits agree with
#' `logspline::logspline()` to rounding. When that algorithm fails, `logspline()` falls back
#' on the older algorithm of `oldlogspline()`, which isn't ported: here the error is returned.
#' Used by [posterior_density()] and [bayes_factors()].
#'
#' @param x the sample.
#' @param lbound,ubound lower and upper bounds of the density's support, if any.
#' @param maxknots the largest number of knots (0: the default, which need not be reached).
#' @param knots starting knots (at least three).
#' @param nknots the number of starting knots (0: the default).
#' @param penalty the penalty per dimension (default log n, BIC).
#' @param mind the minimum distance between knots, in order statistics.
#' @return an object of class `"hlmsteps_logspline"`: `knots`, the coefficients
#'   `coef.pol` (constant and linear) and `coef.kts` (one per knot), `logl` (the
#'   log-likelihood of each model fitted while adding (1) or deleting (2) knots),
#'   `maxknots`, `penalty`, `bound`, `samples`, `range` and `mind`, as `logspline()` returns
#'   them.
#' @references
#' Kooperberg, C., & Stone, C. J. (1992). Logspline density estimation for censored data.
#' *Journal of Computational and Graphical Statistics, 1*(4), 301--328. \doi{10.2307/1390786}
#'
#' Stone, C. J., Hansen, M. H., Kooperberg, C., & Truong, Y. K. (1997). Polynomial splines
#' and their tensor products in extended linear modeling. *The Annals of Statistics, 25*(4),
#' 1371--1470. \doi{10.1214/aos/1031594728}
#' @examples
#' set.seed(1)
#' f <- logspline_fit(rgamma(500, 3), lbound = 0)
#' logspline_density(c(1, 3, 5), f)
#' logspline_quantile(c(0.05, 0.5, 0.95), f)
#' @export
logspline_fit <- function(x, lbound = NULL, ubound = NULL, maxknots = 0, knots = NULL, nknots = 0, penalty = NULL, mind = NULL) {
  x <- as.numeric(x)
  if (.use_rust()) {
    b <- c(!is.null(lbound), if (is.null(lbound)) 0 else lbound, !is.null(ubound), if (is.null(ubound)) 0 else ubound)
    z <- .Call("wrap__rs_logspline", x, as.numeric(b), as.integer(maxknots), as.numeric(if (is.null(knots)) numeric(0) else knots),
               as.integer(nknots), as.numeric(if (is.null(penalty)) -1 else penalty), as.integer(if (is.null(mind)) 0L else mind), PACKAGE = "hlmsteps")
    if (z$code != 0 || nzchar(z$message)) stop(structure(class = c("logspline_error", "error", "condition"),
                                                         list(message = z$message, call = NULL, code = z$code)))
    xs <- x[!is.na(x)]
    lg <- z$logl; colnames(lg) <- c("knots", "A(1)/D(2)", "loglik")
    return(structure(list(knots = z$knots, coef.pol = z$coef[1:2], coef.kts = z$coef[-(1:2)], logl = lg, maxknots = z$maxknots,
                          penalty = z$penalty, bound = as.numeric(b), samples = length(xs), range = range(c(xs, lbound, ubound)),
                          mind = z$mind, not_all_fitted = z$not_all), class = "hlmsteps_logspline"))
  }
  f <- .logspline_r(x, lbound, ubound, maxknots, knots, nknots, penalty, mind)
  f$bound <- as.numeric(f$bound)
  f
}

#' @rdname logspline_fit
#' @param q,p points at which to evaluate, probabilities.
#' @param fit a fit from `logspline_fit()`.
#' @param log return the log density.
#' @export
logspline_density <- function(q, fit, log = FALSE) {
  y <- fit$coef.pol[1] + q * fit$coef.pol[2]
  for (i in seq_along(fit$knots)) { d <- q - fit$knots[i]; y <- y + fit$coef.kts[i] * ifelse(d > 0, d, 0)^3 }
  if (fit$bound[1] > 0) y[q < fit$bound[2]] <- -Inf
  if (fit$bound[3] > 0) y[q > fit$bound[4]] <- -Inf
  if (log) y else exp(y)
}

#' @rdname logspline_fit
#' @export
logspline_cdf <- function(q, fit) {
  if (!length(q)) return(numeric(0))
  if (.use_rust()) {
    o <- order(q); r <- .Call("wrap__rs_logspline_pq", fit$knots, c(fit$coef.pol, fit$coef.kts), as.numeric(fit$bound), as.numeric(q[o]), 1L, PACKAGE = "hlmsteps")
    out <- numeric(length(q)); out[o] <- r; return(out)
  }
  .ls_cdf_r(fit, q)
}

#' @rdname logspline_fit
#' @export
logspline_quantile <- function(p, fit) {
  if (!length(p)) return(numeric(0))
  if (.use_rust()) return(.Call("wrap__rs_logspline_pq", fit$knots, c(fit$coef.pol, fit$coef.kts), as.numeric(fit$bound), as.numeric(p), 0L, PACKAGE = "hlmsteps"))
  .ls_quantile_r(fit, p)
}

#' @export
print.hlmsteps_logspline <- function(x, ...) {
  cat("Logspline density:", length(x$knots), "knots, from", x$samples, "values\n")
  cat("knots:", format(signif(x$knots, 4)), "\n")
  invisible(x)
}
