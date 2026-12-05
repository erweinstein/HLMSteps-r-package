# The mixed-effects location-scale model (Hedeker, Mermelstein & Demirtas, 2008; Hedeker &
# Nordgren, 2013, MIXREGLS): a two-level linear model whose between-unit (BS) variance is
# log-linear in level-2 variables and whose within-unit (WS) variance is log-linear in
# level-1 or level-2 variables plus a random scale effect, which may be associated with the
# random location effect:
#
#   y_ij = x_ij' beta + v_j + e_ij,       v_j = s_j theta1_j,   s_j^2 = exp(u_j' alpha)
#   e_ij ~ N(0, exp(w_ij' tau + omega_j)), omega_j = tau_l theta1_j + sigma_omega theta2_j
#
# with theta1, theta2 independent standard normals. Fitted by maximum likelihood with
# adaptive Gauss-Hermite quadrature over (theta1, theta2): each unit's integrand is centred
# at its mode (Newton steps from 0) and scaled by the Cholesky factor of its curvature.
# HLMSteps' built-in engine computes the same likelihood and takes the same final Newton
# steps (`hlmcore::melsm`).

.ls_refuse <- "the location-scale model is for two-level linear models with a random intercept only (no random slopes), without weights, FIRC, known variances, constraints or a level-1 variance model, as yet"

# one unit's log integrand l(theta) and its mode, gradient and Hessian
.ls_unit <- function(r, s, eta, tl, sw, D) {
  f <- function(t) {
    c0 <- tl * t[1] + (if (D == 2) sw * t[2] else 0); d <- r - s * t[1]; e <- exp(-eta - c0)
    sum(-0.5 * log(2 * pi) - 0.5 * (eta + c0) - 0.5 * d^2 * e) - sum(t^2) / 2 - D / 2 * log(2 * pi)
  }
  gh <- function(t) {
    c0 <- tl * t[1] + (if (D == 2) sw * t[2] else 0); d <- r - s * t[1]; e <- exp(-eta - c0)
    g1 <- sum(-tl / 2 + s * d * e + 0.5 * tl * d^2 * e) - t[1]
    h11 <- sum(-s^2 * e - 2 * s * tl * d * e - 0.5 * tl^2 * d^2 * e) - 1
    if (D == 1) return(list(g = g1, H = matrix(h11, 1, 1)))
    g2 <- sum(-sw / 2 + 0.5 * sw * d^2 * e) - t[2]
    h22 <- -0.5 * sw^2 * sum(d^2 * e) - 1
    h12 <- -sw * sum(s * d * e + 0.5 * tl * d^2 * e)
    list(g = c(g1, g2), H = matrix(c(h11, h12, h12, h22), 2, 2))
  }
  t <- numeric(D); ft <- f(t)
  for (it in 1:100) {
    q <- gh(t)
    # Newton on the concave log integrand (its Hessian made negative definite if need be)
    H <- q$H
    mev <- if (D == 1) H[1, 1] else { m <- (H[1, 1] + H[2, 2]) / 2; m + sqrt(((H[1, 1] - H[2, 2]) / 2)^2 + H[1, 2]^2) }
    if (mev >= 0) H <- H - diag(mev + 1e-6, D)
    st <- -solve(H, q$g); a <- 1
    repeat { tn <- t + a * st; fn <- f(tn); if (is.finite(fn) && fn >= ft - 1e-12 * abs(ft)) break; a <- a / 2; if (a < 1e-10) { tn <- t; fn <- ft; break } }
    done <- max(abs(tn - t)) < 1e-10
    t <- tn; ft <- fn
    if (done) break
  }
  list(mode = t, f = f, H = gh(t)$H)
}

# the deviance (-2 log-likelihood) at par, with each unit's posterior means of theta if asked
.ls_dev <- function(par, dat, opt, eb = FALSE) {
  p <- ncol(dat$X); a <- ncol(dat$U); tt <- ncol(dat$W)
  beta <- par[seq_len(p)]; alpha <- par[p + seq_len(a)]; tau <- par[p + a + seq_len(tt)]
  k <- p + a + tt
  tl <- if (opt$association) par[k <- k + 1] else 0
  sw <- if (opt$random_scale) exp(par[k + 1]) else 0
  D <- if (opt$random_scale) 2 else 1
  r <- dat$y - drop(dat$X %*% beta); s <- exp(drop(dat$U %*% alpha) / 2); eta <- drop(dat$W %*% tau)
  g <- opt$gh; zq <- sqrt(2) * g$x; wq <- g$w / sqrt(pi)
  grid <- if (D == 1) cbind(zq) else as.matrix(expand.grid(zq, zq)); lw <- if (D == 1) log(wq) else log(as.vector(outer(wq, wq)))
  tot <- 0; post <- matrix(NA_real_, length(dat$idx), 2)
  for (j in seq_along(dat$idx)) {
    i <- dat$idx[[j]]
    u <- .ls_unit(r[i], s[j], eta[i], tl, sw, D)
    S <- tryCatch(solve(-u$H), error = function(e) NULL)
    L <- if (is.null(S)) NULL else tryCatch(t(chol(S)), error = function(e) NULL)
    if (is.null(L)) return(if (eb) NULL else Inf)
    th <- sweep(grid %*% t(L), 2, u$mode, `+`)
    # the log integrand at every node at once (records by nodes)
    c0 <- tl * th[, 1] + (if (D == 2) sw * th[, 2] else 0)
    dd <- outer(r[i], s[j] * th[, 1], `-`); ee <- exp(-outer(eta[i], c0, `+`))
    lf <- colSums(-0.5 * log(2 * pi) - 0.5 * outer(eta[i], c0, `+`) - 0.5 * dd^2 * ee) - rowSums(th^2) / 2 - D / 2 * log(2 * pi)
    lv <- lf + rowSums(grid^2) / 2 + lw
    mx <- max(lv); w <- exp(lv - mx)
    tot <- tot + mx + log(sum(w)) + sum(log(diag(L))) + D / 2 * log(2 * pi)
    if (eb) post[j, seq_len(D)] <- colSums(th * w) / sum(w)
  }
  if (eb) return(list(dev = -2 * tot, post = post, s = s, tl = tl, sw = sw))
  if (!is.finite(tot)) Inf else -2 * tot
}

# central-difference gradient and Hessian, as the Newton polish takes them
.ls_grad_hess <- function(x, f, h = 1e-4) {
  n <- length(x); hh <- h * pmax(abs(x), 0.1); f0 <- f(x)
  g <- numeric(n); H <- matrix(0, n, n)
  for (i in seq_len(n)) {
    e <- replace(numeric(n), i, hh[i]); fp <- f(x + e); fm <- f(x - e)
    g[i] <- (fp - fm) / (2 * hh[i]); H[i, i] <- (fp - 2 * f0 + fm) / hh[i]^2
  }
  if (n > 1) for (i in 1:(n - 1)) for (j in (i + 1):n) {
    v <- function(a, b) { y <- x; y[i] <- y[i] + a * hh[i]; y[j] <- y[j] + b * hh[j]; f(y) }
    H[i, j] <- H[j, i] <- (v(1, 1) - v(1, -1) - v(-1, 1) + v(-1, -1)) / (4 * hh[i] * hh[j])
  }
  list(g = g, H = H)
}

.ls_var <- function(data, v, where) {
  for (k in seq_len(4)) {
    nm <- data[[paste0("l", k, "vars")]]; m <- match(tolower(v), tolower(nm))
    if (!is.na(m)) return(list(level = k, name = nm[m]))
  }
  stop("no variable named ", v, " ", where, call. = FALSE)
}

#' The mixed-effects location-scale model
#'
#' Who is more variable, and why: a two-level linear model with a random intercept whose
#' between-unit variance depends on level-2 variables, and whose within-unit variance
#' depends on level-1 or level-2 variables and on a random scale effect, which may be
#' associated with the random location effect (Hedeker, Mermelstein & Demirtas, 2008;
#' MIXREGLS, Hedeker & Nordgren, 2013). For intensive longitudinal data (daily diaries,
#' ecological momentary assessment), where the within-person variance is itself of
#' interest. The mean model is the specification's: its level-1 predictors and the
#' intercept's level-2 predictors, with their centering; its slopes must be fixed.
#'
#' \deqn{y_{ij} = x_{ij}'\beta + \upsilon_j + \varepsilon_{ij},\quad
#'   \log \sigma^2_{\upsilon j} = u_j'\alpha,\quad
#'   \log \sigma^2_{\varepsilon ij} = w_{ij}'\tau + \omega_j,}
#' with \eqn{\omega_j = \tau_l \theta_{1j} + \sigma_\omega \theta_{2j}} and
#' \eqn{\upsilon_j = \sigma_{\upsilon j}\theta_{1j}}, the \eqn{\theta} independent standard
#' normals: \eqn{\tau_l} is the association of a unit's scale with its location (its
#' random intercept, in SD units), \eqn{\sigma_\omega} the SD of the random scale.
#'
#' @param spec a two-level specification from [hlm_model()] (or a fit from [run_model()]):
#'   a linear outcome, a random intercept and fixed slopes.
#' @param between level-2 variables for the between-unit variance (\eqn{u_j}, after an
#'   intercept).
#' @param within level-1 or level-2 variables for the within-unit variance
#'   (\eqn{w_{ij}}, after an intercept).
#' @param random_scale include the random scale effect \eqn{\omega_j}.
#' @param association let the random scale depend on the random location (\eqn{\tau_l});
#'   with `random_scale = TRUE` only.
#' @param points quadrature points per dimension.
#' @return An object of class `hlm_melsm`: `mean`, `between`, `within` and `scale`
#'   (tables of estimates, SEs from the observed information, z and p), `deviance`,
#'   `npar`, `standard` (the deviance and parameter count of the ordinary random-intercept
#'   model fitted by ML, and the likelihood-ratio test against it), and `units` (each unit's
#'   posterior mean location and scale effects, \eqn{\hat\upsilon_j} and
#'   \eqn{\hat\omega_j}).
#' @references
#' Hedeker, D., Mermelstein, R. J., & Demirtas, H. (2008). An application of a
#' mixed-effects location scale model for analysis of ecological momentary assessment
#' (EMA) data. Biometrics, 64(2), 627-634.
#'
#' Hedeker, D., & Nordgren, R. (2013). MIXREGLS: A program for mixed-effects location
#' scale analysis. Journal of Statistical Software, 52(12), 1-38.
#' @examples
#' x <- function(f) system.file("extdata", f, package = "hlmsteps")
#' d <- hlm_data(read.csv(x("ema1.csv")), read.csv(x("ema2.csv")), id2 = "id")
#' s <- hlm_model(d, "mood") |> level1("alone") |> level2("intercept", "female", random = TRUE)
#' \donttest{location_scale(s, between = "female", within = c("alone", "female"))}
#' @export
location_scale <- function(spec, between = NULL, within = NULL, random_scale = TRUE, association = TRUE, points = 11) {
  if (inherits(spec, "hlm_fit")) spec <- spec$spec
  st <- spec$settings
  if (!inherits(spec, "hlm_spec") || inherits(spec, "hlm4_spec") || spec$levels != 2 || !identical(.or(st$family, "normal"), "normal") ||
      !is.null(st$weights) || !is.null(st$hetero) || isTRUE(st[["firc"]]) || !is.null(st$vknown) || length(st$constraints) ||
      !is.null(st$autoimpute) || !is.null(st$bayes) || !is.null(st$hmlm) || !is.null(st$mhlm) || !is.null(st$spatial))
    stop(.ls_refuse, call. = FALSE)
  if (!is.numeric(points) || length(points) != 1 || points < 1 || points > 30 || points != round(points)) stop("points must be a whole number from 1 to 30")
  association <- isTRUE(association) && isTRUE(random_scale)
  b <- .build(spec)
  if (!identical(colnames(b$Z2), "INTRCPT")) stop(.ls_refuse, call. = FALSE)
  D <- spec$data; id2 <- D$id2
  rows <- b$d$.row; units <- match(b$u2[[id2]], D$l2[[id2]])
  unit_of <- b$g2
  getv <- function(v, where) {
    w <- .ls_var(D, v, where)
    if (w$level == 1) D$l1[[w$name]][rows] else if (w$level == 2) D$l2[[w$name]][units][unit_of] else stop("no variable named ", v, " ", where, call. = FALSE)
  }
  U <- cbind(INTRCPT = rep(1, max(unit_of)))
  for (v in between) {
    w <- .ls_var(D, v, "for the between-unit variance")
    if (w$level != 2) stop("the between-unit variance takes level-2 variables (", v, " isn't one)", call. = FALSE)
    U <- cbind(U, D$l2[[w$name]][units]); colnames(U)[ncol(U)] <- toupper(w$name)
  }
  W <- cbind(INTRCPT = rep(1, length(b$y)))
  for (v in within) {
    W <- cbind(W, getv(v, "for the within-unit variance")); colnames(W)[ncol(W)] <- toupper(.ls_var(D, v, "")$name)
  }
  if (anyNA(U) || anyNA(W)) stop("the variance models' variables have missing values", call. = FALSE)
  dat <- list(y = b$y, X = b$X, U = U, W = W, idx = split(seq_along(b$y), unit_of))
  opt <- list(random_scale = isTRUE(random_scale), association = association, gh = if (points == 1) list(x = 0, w = sqrt(pi)) else .gh(points))
  # starting values: the ordinary model by ML
  f0 <- run_model(estimation(spec, "ML"))
  start <- c(unname(f0$gamma), log(f0$tau2[1, 1]), rep(0, ncol(U) - 1), log(f0$sigma2), rep(0, ncol(W) - 1),
             if (association) 0, if (isTRUE(random_scale)) log(0.1))
  obj <- function(th) .ls_dev(th, dat, opt)
  r <- .nlminb_guarded(start, obj, control = list(rel.tol = 1e-10, eval.max = 2000, iter.max = 500))
  pol <- .newton_polish(r$par, obj)
  par <- pol$par; dev <- pol$value
  gh <- .ls_grad_hess(par, obj)
  V <- tryCatch(2 * solve(gh$H), error = function(e) matrix(NA_real_, length(par), length(par)))
  se <- sqrt(pmax(diag(V), 0))
  tab <- function(k, nm) { est <- par[k]; s <- se[k]; z <- est / s
    data.frame(effect = nm, estimate = est, se = s, z = z, p = 2 * stats::pnorm(-abs(z)), stringsAsFactors = FALSE, row.names = NULL) }
  p <- ncol(dat$X); a <- ncol(U); tt <- ncol(W); k <- p + a + tt
  fx <- fixed_effects(f0)
  mean_tab <- tab(seq_len(p), paste(fx$l1, fx$l2, sep = ", "))
  scale_tab <- NULL
  if (isTRUE(random_scale)) {
    nm <- c(if (association) "association (tau_l)", "random scale SD (sigma_omega)")
    kk <- k + seq_len(length(nm))
    scale_tab <- tab(kk, nm)
    # sigma_omega on its own scale, SE by the delta method
    m <- nrow(scale_tab); lv <- scale_tab$estimate[m]
    scale_tab$estimate[m] <- exp(lv); scale_tab$se[m] <- exp(lv) * scale_tab$se[m]; scale_tab$z[m] <- NA; scale_tab$p[m] <- NA
  }
  e <- .ls_dev(par, dat, opt, eb = TRUE)
  units_tab <- data.frame(unit = b$u2[[id2]], n = lengths(dat$idx), location = e$s * e$post[, 1],
                          scale = if (isTRUE(random_scale)) e$tl * e$post[, 1] + e$sw * e$post[, 2] else NA_real_, row.names = NULL)
  npar <- length(par)
  d0 <- f0$deviance; n0 <- f0$npar
  lr <- d0 - dev
  structure(list(mean = mean_tab, between = tab(p + seq_len(a), colnames(U)), within = tab(p + a + seq_len(tt), colnames(W)),
                 scale = scale_tab, deviance = dev, npar = npar, aic = dev + 2 * npar, bic = dev + npar * log(length(dat$idx)),
                 standard = list(deviance = d0, npar = n0, chisq = lr, df = npar - n0, p = stats::pchisq(lr, npar - n0, lower.tail = FALSE)),
                 units = units_tab, converged = isTRUE(r$convergence == 0) || pol$iterations > 0, points = points,
                 n = length(b$y), J = length(dat$idx), outcome = spec$outcome, random_scale = isTRUE(random_scale), association = association),
            class = "hlm_melsm")
}

# the printout, line by line (the built-in engine writes the same lines)
.ls_lines <- function(x) {
  f <- function(v, d = 5) ifelse(is.finite(v), formatC(v, format = "f", digits = d, width = 11), formatC("", width = 11))
  pv <- function(v) ifelse(is.finite(v), formatC(v, format = "f", digits = 3, width = 8), formatC("", width = 8))
  block <- function(title, t) {
    if (is.null(t)) return(character(0))
    w <- max(nchar(t$effect), 12)
    c("", title, paste0(formatC("", width = -w), "    estimate          se           z        p"),
      vapply(seq_len(nrow(t)), function(i) paste0(formatC(t$effect[i], width = -w), f(t$estimate[i]), f(t$se[i]), f(t$z[i], 3), pv(t$p[i])), ""))
  }
  c(paste0("Mixed-effects location-scale model: ", toupper(x$outcome), ", ", x$n, " records in ", x$J, " units"),
    paste0("Full ML, adaptive Gauss-Hermite quadrature with ", x$points, " points per dimension",
           if (x$random_scale) paste0(", a random scale effect", if (x$association) " associated with the random location" else " independent of the random location") else ", no random scale effect"),
    block("Mean model (beta)", x$mean),
    block("Between-unit variance, log-linear (alpha)", x$between),
    block("Within-unit variance, log-linear (tau)", x$within),
    block("Random scale", x$scale),
    "", paste0("Deviance ", formatC(x$deviance, format = "f", digits = 4), " with ", x$npar, " parameters (AIC ", formatC(x$aic, format = "f", digits = 2),
               ", BIC ", formatC(x$bic, format = "f", digits = 2), ")"),
    paste0("Against the ordinary random-intercept model (deviance ", formatC(x$standard$deviance, format = "f", digits = 4), ", ", x$standard$npar,
           " parameters): chi-square ", formatC(x$standard$chisq, format = "f", digits = 3), " on ", x$standard$df, " d.f., p ",
           if (x$standard$p < 0.001) "< 0.001" else paste("=", formatC(x$standard$p, format = "f", digits = 3))))
}

#' @export
print.hlm_melsm <- function(x, ...) {
  cat(.ls_lines(x), sep = "\n")
  invisible(x)
}
