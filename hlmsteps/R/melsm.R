# The mixed-effects location-scale model (Hedeker, Mermelstein & Demirtas, 2008; Hedeker &
# Nordgren, 2013, MIXREGLS): a two-level linear model whose between-unit (BS) variance is
# log-linear in level-1 or level-2 variables and whose within-unit (WS) variance is
# log-linear in level-1 or level-2 variables plus a random scale effect, which may be
# associated with the random location effect, linearly or quadratically:
#
#   y_ij = x_ij' beta + v_ij + e_ij,      v_ij = s_ij theta1_j,   s_ij^2 = exp(u_ij' alpha)
#   e_ij ~ N(0, exp(w_ij' tau + omega_j)), omega_j = tau_l theta1_j + tau_q theta1_j^2 + sigma_omega theta2_j
#
# with theta1, theta2 independent standard normals. Fitted by maximum likelihood with
# adaptive Gauss-Hermite quadrature over (theta1, theta2), adapted as MIXREGLS adapts it:
# each unit's nodes are first centred at its mode (Newton steps from 0) and scaled by the
# Cholesky factor of its curvature, then three times re-centred at the posterior mean and
# re-scaled by the posterior covariance computed on the nodes.
# HLMSteps' built-in engine computes the same likelihood and takes the same final Newton
# steps (`hlmcore::melsm`).

.ls_refuse <- "the location-scale model is for two-level linear models with a random intercept only (no random slopes), without weights, FIRC, known variances, constraints or a level-1 variance model, as yet"

# one unit's log integrand l(theta) and its mode, gradient and Hessian (s: the unit's
# records' BS standard deviations; tq the quadratic association)
.ls_unit <- function(r, s, eta, tl, sw, D, tq = 0) {
  f <- function(t) {
    c0 <- tl * t[1] + tq * t[1]^2 + (if (D == 2) sw * t[2] else 0); d <- r - s * t[1]; e <- exp(-eta - c0)
    sum(-0.5 * log(2 * pi) - 0.5 * (eta + c0) - 0.5 * d^2 * e) - sum(t^2) / 2 - D / 2 * log(2 * pi)
  }
  gh <- function(t) {
    c0 <- tl * t[1] + tq * t[1]^2 + (if (D == 2) sw * t[2] else 0); d <- r - s * t[1]; e <- exp(-eta - c0)
    c1 <- tl + 2 * tq * t[1]; c11 <- 2 * tq
    g1 <- sum(-c1 / 2 + s * d * e + 0.5 * c1 * d^2 * e) - t[1]
    h11 <- sum(-c11 / 2 - s^2 * e - 2 * s * c1 * d * e + 0.5 * c11 * d^2 * e - 0.5 * c1^2 * d^2 * e) - 1
    if (D == 1) return(list(g = g1, H = matrix(h11, 1, 1)))
    g2 <- sum(-sw / 2 + 0.5 * sw * d^2 * e) - t[2]
    h22 <- -0.5 * sw^2 * sum(d^2 * e) - 1
    h12 <- -sw * sum(s * d * e + 0.5 * c1 * d^2 * e)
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

# the parameters' parts: beta, alpha, tau, then tau_l (linear and quadratic association),
# tau_q (quadratic) and log sigma_omega (a random scale)
.ls_parts <- function(par, dat, opt) {
  p <- ncol(dat$X); a <- ncol(dat$U); tt <- ncol(dat$W); k <- p + a + tt
  tl <- if (opt$association != "none") par[k <- k + 1] else 0
  tq <- if (opt$association == "quadratic") par[k <- k + 1] else 0
  sw <- if (opt$random_scale) exp(par[k + 1]) else 0
  list(beta = par[seq_len(p)], alpha = par[p + seq_len(a)], tau = par[p + a + seq_len(tt)], tl = tl, tq = tq, sw = sw)
}

# passes of MIXREGLS's adaptation after the first, mode-centred, one
.ls_passes <- 3

# the deviance (-2 log-likelihood) at par, with each unit's posterior means of theta1, theta2
# and theta1^2 if asked
.ls_dev <- function(par, dat, opt, eb = FALSE) {
  pt <- .ls_parts(par, dat, opt); tl <- pt$tl; tq <- pt$tq; sw <- pt$sw
  D <- if (opt$random_scale) 2 else 1
  r <- dat$y - drop(dat$X %*% pt$beta); s <- exp(drop(dat$U %*% pt$alpha) / 2); eta <- drop(dat$W %*% pt$tau)
  g <- opt$gh; zq <- sqrt(2) * g$x; wq <- g$w / sqrt(pi)
  grid <- if (D == 1) cbind(zq) else as.matrix(expand.grid(zq, zq)); lw <- if (D == 1) log(wq) else log(as.vector(outer(wq, wq)))
  tot <- 0; post <- matrix(NA_real_, length(dat$idx), 3)
  for (j in seq_along(dat$idx)) {
    i <- dat$idx[[j]]
    u <- .ls_unit(r[i], s[i], eta[i], tl, sw, D, tq)
    S <- tryCatch(solve(-u$H), error = function(e) NULL)
    L <- if (is.null(S)) NULL else tryCatch(t(chol(S)), error = function(e) NULL)
    if (is.null(L)) return(if (eb) NULL else Inf)
    # MIXREGLS's adaptive quadrature: the nodes centred at the posterior mean and scaled by
    # the posterior covariance, both computed on the nodes; three passes from the mode and
    # curvature (a fixed number, so the deviance stays smooth in the parameters)
    mu <- u$mode
    for (pass in 0:.ls_passes) {
      th <- sweep(grid %*% t(L), 2, mu, `+`)
      # the log integrand at every node at once (records by nodes)
      c0 <- tl * th[, 1] + tq * th[, 1]^2 + (if (D == 2) sw * th[, 2] else 0)
      dd <- r[i] - outer(s[i], th[, 1]); ee <- exp(-outer(eta[i], c0, `+`))
      lf <- colSums(-0.5 * log(2 * pi) - 0.5 * outer(eta[i], c0, `+`) - 0.5 * dd^2 * ee) - rowSums(th^2) / 2 - D / 2 * log(2 * pi)
      lv <- lf + rowSums(grid^2) / 2 + lw
      mx <- max(lv); w <- exp(lv - mx)
      if (!all(is.finite(w))) return(if (eb) NULL else Inf)
      if (pass == .ls_passes) break
      pw <- w / sum(w); m1 <- colSums(th * pw)
      L1 <- tryCatch(t(chol(crossprod(sweep(th, 2, m1) * sqrt(pw)))), error = function(e) NULL)
      if (is.null(L1)) break
      mu <- m1; L <- L1
    }
    tot <- tot + mx + log(sum(w)) + sum(log(diag(L))) + D / 2 * log(2 * pi)
    if (eb) { post[j, seq_len(D)] <- colSums(th * w) / sum(w); post[j, 3] <- sum(th[, 1]^2 * w) / sum(w) }
  }
  if (eb) {
    # each unit's BS standard deviation at its records' mean BS covariates
    sbar <- vapply(dat$idx, function(i) exp(sum(colMeans(dat$U[i, , drop = FALSE]) * pt$alpha) / 2), 1)
    return(list(dev = -2 * tot, post = post, s = sbar, tl = tl, tq = tq, sw = sw))
  }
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
#' between-unit variance depends on level-1 or level-2 variables, and whose within-unit
#' variance depends on level-1 or level-2 variables and on a random scale effect, which may
#' be associated with the random location effect, linearly or quadratically (Hedeker,
#' Mermelstein & Demirtas, 2008; MIXREGLS, Hedeker & Nordgren, 2013). For intensive
#' longitudinal data (daily diaries, ecological momentary assessment), where the
#' within-person variance is itself of interest. The mean model is the specification's: its
#' level-1 predictors and the intercept's level-2 predictors, with their centering; its
#' slopes must be fixed.
#'
#' \deqn{y_{ij} = x_{ij}'\beta + \upsilon_{ij} + \varepsilon_{ij},\quad
#'   \log \sigma^2_{\upsilon ij} = u_{ij}'\alpha,\quad
#'   \log \sigma^2_{\varepsilon ij} = w_{ij}'\tau + \omega_j,}
#' with \eqn{\omega_j = \tau_l \theta_{1j} + \tau_q \theta_{1j}^2 + \sigma_\omega \theta_{2j}} and
#' \eqn{\upsilon_{ij} = \sigma_{\upsilon ij}\theta_{1j}}, the \eqn{\theta} independent standard
#' normals: \eqn{\tau_l} and \eqn{\tau_q} are the association of a unit's scale with its
#' location (its random intercept, in SD units), \eqn{\sigma_\omega} the SD of the random
#' scale. A level-1 variable in the between-unit variance lets the random intercept's
#' variance change from occasion to occasion (in MIXREGLS's EMA example, whether the person
#' is alone).
#'
#' Fitted by full maximum likelihood with adaptive Gauss-Hermite quadrature (each unit's
#' integrand centred at its mode and scaled by its curvature), from the ordinary model's ML
#' estimates; SEs from the observed information (central differences). HLMSteps' built-in
#' engine computes the same likelihood. In R the fit takes a minute or two for a few
#' thousand records; the built-in engine is much faster.
#'
#' This is MIXREGLS's model. Run with the program's own settings (11 points, adaptive
#' quadrature), it gives MIXREGLS's estimates on both of the article's examples (the Riesby
#' depression data and the positive-mood EMA data), and `stages = TRUE` adds MIXREGLS's
#' sequence of models: without within-unit covariates or a random scale, with the
#' within-unit covariates, and the model asked for, with likelihood-ratio tests between
#' them.
#'
#' @param spec a two-level specification from [hlm_model()] (or a fit from [run_model()]):
#'   a linear outcome, a random intercept and fixed slopes.
#' @param between level-1 or level-2 variables for the between-unit variance
#'   (\eqn{u_{ij}}, after an intercept).
#' @param within level-1 or level-2 variables for the within-unit variance
#'   (\eqn{w_{ij}}, after an intercept).
#' @param random_scale include the random scale effect \eqn{\omega_j}.
#' @param association the random scale's dependence on the random location: "linear"
#'   (\eqn{\tau_l}; `TRUE` means this), "quadratic" (\eqn{\tau_l} and \eqn{\tau_q};
#'   MIXREGLS's NCOV = 2) or "none" (`FALSE`); with `random_scale = TRUE` only.
#' @param points quadrature points per dimension.
#' @param stages also fit MIXREGLS's first two stages (no within-unit covariates and no
#'   random scale; the within-unit covariates but no random scale) and test each stage
#'   against the one before.
#' @return An object of class `hlm_melsm`: `mean`, `between`, `within` and `scale`
#'   (tables of estimates, SEs from the observed information, z and p), `deviance`,
#'   `npar`, `standard` (the deviance and parameter count of the ordinary random-intercept
#'   model fitted by ML, and the likelihood-ratio test against it), `stages` (with
#'   `stages = TRUE`), and `units` (each unit's posterior mean location and scale effects,
#'   \eqn{\hat\upsilon_j} at the unit's mean between-unit covariates and
#'   \eqn{\hat\omega_j}, and the standardized \eqn{\hat\theta_{1j}},
#'   \eqn{\hat\theta_{2j}}).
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
location_scale <- function(spec, between = NULL, within = NULL, random_scale = TRUE, association = "linear", points = 11, stages = FALSE) {
  if (inherits(spec, "hlm_fit")) spec <- spec$spec
  st <- spec$settings
  if (!inherits(spec, "hlm_spec") || inherits(spec, "hlm4_spec") || spec$levels != 2 || !identical(.or(st$family, "normal"), "normal") ||
      !is.null(st$weights) || !is.null(st$hetero) || isTRUE(st[["firc"]]) || !is.null(st$vknown) || length(st$constraints) ||
      !is.null(st$autoimpute) || !is.null(st$bayes) || !is.null(st$hmlm) || !is.null(st$mhlm) || !is.null(st$spatial))
    stop(.ls_refuse, call. = FALSE)
  if (!is.numeric(points) || length(points) != 1 || points < 1 || points > 30 || points != round(points)) stop("points must be a whole number from 1 to 30")
  if (is.logical(association)) association <- if (isTRUE(association)) "linear" else "none"
  association <- match.arg(as.character(association), c("linear", "quadratic", "none"))
  if (!isTRUE(random_scale)) association <- "none"
  b <- .build(spec)
  if (!identical(colnames(b$Z2), "INTRCPT")) stop(.ls_refuse, call. = FALSE)
  D <- spec$data; id2 <- D$id2
  rows <- b$d$.row; units <- match(b$u2[[id2]], D$l2[[id2]])
  unit_of <- b$g2
  getv <- function(v, where) {
    w <- .ls_var(D, v, where)
    if (w$level == 1) D$l1[[w$name]][rows] else if (w$level == 2) D$l2[[w$name]][units][unit_of] else stop("no variable named ", v, " ", where, call. = FALSE)
  }
  U <- cbind(INTRCPT = rep(1, length(b$y)))
  for (v in between) {
    U <- cbind(U, getv(v, "for the between-unit variance")); colnames(U)[ncol(U)] <- toupper(.ls_var(D, v, "")$name)
  }
  W <- cbind(INTRCPT = rep(1, length(b$y)))
  for (v in within) {
    W <- cbind(W, getv(v, "for the within-unit variance")); colnames(W)[ncol(W)] <- toupper(.ls_var(D, v, "")$name)
  }
  if (anyNA(U) || anyNA(W)) stop("the variance models' variables have missing values", call. = FALSE)
  gq <- if (points == 1) list(x = 0, w = sqrt(pi)) else .gh(points)
  # starting values: the ordinary model by ML
  f0 <- run_model(estimation(spec, "ML", df = "HLM", robust = "HLM"))
  one <- function(W, random_scale, association) {
    dat <- list(y = b$y, X = b$X, U = U, W = W, idx = split(seq_along(b$y), unit_of))
    opt <- list(random_scale = random_scale, association = association, gh = gq)
    start <- c(unname(f0$gamma), log(f0$tau2[1, 1]), rep(0, ncol(U) - 1), log(f0$sigma2), rep(0, ncol(W) - 1),
               if (association != "none") 0, if (association == "quadratic") 0, if (random_scale) log(0.1))
    obj <- function(th) .ls_dev(th, dat, opt)
    r <- .nlminb_guarded(start, obj, control = list(rel.tol = 1e-10, eval.max = 2000, iter.max = 500))
    pol <- .newton_polish(r$par, obj)
    list(dat = dat, opt = opt, obj = obj, r = r, pol = pol, par = pol$par, dev = pol$value)
  }
  m <- one(W, isTRUE(random_scale), association)
  dat <- m$dat; opt <- m$opt; par <- m$par; dev <- m$dev; r <- m$r; pol <- m$pol
  # a random scale SD at its boundary (below 1e-4) is set to 1e-8 (the deviance is flat there,
  # so where the search stopped is arbitrary); the Hessian's row for it is then only rounding
  # error, and the SEs come from the rest of the Hessian, that SD's as 0
  np <- length(par)
  at_bound <- isTRUE(random_scale) && exp(par[np]) < 1e-4
  if (at_bound) { par[np] <- log(1e-8); dev <- m$obj(par) }
  gh <- .ls_grad_hess(par, m$obj)
  keep <- if (at_bound) seq_len(np - 1) else seq_len(np)
  V <- matrix(0, np, np)
  V[keep, keep] <- tryCatch(2 * solve(gh$H[keep, keep, drop = FALSE]), error = function(e) matrix(NA_real_, length(keep), length(keep)))
  se <- sqrt(pmax(diag(V), 0))
  tab <- function(k, nm) { est <- par[k]; s <- se[k]; z <- est / s
    data.frame(effect = nm, estimate = est, se = s, z = z, p = 2 * stats::pnorm(-abs(z)), stringsAsFactors = FALSE, row.names = NULL) }
  p <- ncol(dat$X); a <- ncol(U); tt <- ncol(W); k <- p + a + tt
  fx <- fixed_effects(f0)
  mean_tab <- tab(seq_len(p), paste(fx$l1, fx$l2, sep = ", "))
  scale_tab <- NULL
  if (isTRUE(random_scale)) {
    nm <- c(if (association != "none") "association (tau_l)", if (association == "quadratic") "quadratic association (tau_q)", "random scale SD (sigma_omega)")
    kk <- k + seq_len(length(nm))
    scale_tab <- tab(kk, nm)
    # sigma_omega on its own scale, SE by the delta method
    mm <- nrow(scale_tab); lv <- scale_tab$estimate[mm]
    scale_tab$estimate[mm] <- exp(lv); scale_tab$se[mm] <- exp(lv) * scale_tab$se[mm]; scale_tab$z[mm] <- NA; scale_tab$p[mm] <- NA
  }
  e <- .ls_dev(par, dat, opt, eb = TRUE)
  units_tab <- data.frame(unit = b$u2[[id2]], n = lengths(dat$idx), location = e$s * e$post[, 1],
                          scale = if (isTRUE(random_scale)) e$tl * e$post[, 1] + e$tq * e$post[, 3] + e$sw * e$post[, 2] else NA_real_,
                          theta1 = e$post[, 1], theta2 = if (isTRUE(random_scale)) e$post[, 2] else NA_real_, row.names = NULL)
  npar <- length(par)
  d0 <- f0$deviance; n0 <- f0$npar
  lr <- d0 - dev
  stg <- NULL
  if (isTRUE(stages)) {
    s1 <- one(W[, 1, drop = FALSE], FALSE, "none"); s2 <- one(W, FALSE, "none")
    lab <- c("Stage 1: no within-unit covariates, no random scale", "Stage 2: within-unit covariates, no random scale", "Stage 3: this model")
    dv <- c(s1$dev, s2$dev, dev); np <- c(length(s1$par), length(s2$par), npar)
    ch <- c(NA, dv[1] - dv[2], dv[2] - dv[3]); df <- c(NA, np[2] - np[1], np[3] - np[2])
    stg <- data.frame(stage = lab, deviance = dv, npar = np, chisq = ch, df = df,
                      p = ifelse(is.na(df) | df == 0, NA_real_, stats::pchisq(ch, df, lower.tail = FALSE)), stringsAsFactors = FALSE)
  }
  structure(list(mean = mean_tab, between = tab(p + seq_len(a), colnames(U)), within = tab(p + a + seq_len(tt), colnames(W)),
                 scale = scale_tab, deviance = dev, npar = npar, aic = dev + 2 * npar, bic = dev + npar * log(length(dat$idx)),
                 standard = list(deviance = d0, npar = n0, chisq = lr, df = npar - n0, p = stats::pchisq(lr, npar - n0, lower.tail = FALSE)),
                 stages = stg, units = units_tab, converged = isTRUE(r$convergence == 0) || pol$iterations > 0, points = points,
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
           if (x$random_scale) paste0(", a random scale effect", switch(.or(as.character(x$association), "none"), linear = , "TRUE" = " associated with the random location",
                                                                          quadratic = " associated with the random location linearly and quadratically", " independent of the random location"))
           else ", no random scale effect"),
    block("Mean model (beta)", x$mean),
    block("Between-unit variance, log-linear (alpha)", x$between),
    block("Within-unit variance, log-linear (tau)", x$within),
    block("Random scale", x$scale),
    "", paste0("Deviance ", formatC(x$deviance, format = "f", digits = 4), " with ", x$npar, " parameters (AIC ", formatC(x$aic, format = "f", digits = 2),
               ", BIC ", formatC(x$bic, format = "f", digits = 2), ")"),
    paste0("Against the ordinary random-intercept model (deviance ", formatC(x$standard$deviance, format = "f", digits = 4), ", ", x$standard$npar,
           " parameters): chi-square ", formatC(x$standard$chisq, format = "f", digits = 3), " on ", x$standard$df, " d.f., p ",
           if (x$standard$p < 0.001) "< 0.001" else paste("=", formatC(x$standard$p, format = "f", digits = 3))),
    if (!is.null(x$stages)) c("", "MIXREGLS's stages", vapply(seq_len(nrow(x$stages)), function(i) {
      g <- x$stages[i, ]
      paste0(formatC(g$stage, width = -52), " deviance ", formatC(g$deviance, format = "f", digits = 4), ", ", g$npar, " parameters",
             if (!is.na(g$chisq)) paste0("; against the stage before: chi-square ", formatC(g$chisq, format = "f", digits = 3), " on ", g$df, " d.f., p ",
                                         if (g$p < 0.001) "< 0.001" else paste("=", formatC(g$p, format = "f", digits = 3))) else "")
    }, "")))
}

#' @export
print.hlm_melsm <- function(x, ...) {
  cat(.ls_lines(x), sep = "\n")
  invisible(x)
}
