# Spatial dependence between level-2 units (HLM2's "dospatialcorrelation:y";
# manual section 11.4; Verbitsky-Savitz & Raudenbush, 2009).
#
# The level-2 random intercepts follow a simultaneous autoregression,
#   b0 = rho W b0 + u,  u ~ N(0, tau I),  so  Cov(b0) = tau [(I - rho W)'(I - rho W)]^-1,
# where W is the contiguity matrix with each row scaled to sum to 1. Estimated by
# full maximum likelihood (checked against HLM 8.2 on HSB with a grid
# contiguity: deviance, sigma^2, tau, rho and the fixed effects agree).

#' Spatial dependence between level-2 units
#'
#' Adds HLM2's spatial dependence model: the level-2 random intercepts are
#' spatially autoregressive, b0 = rho W b0 + u, with W the row-standardized
#' contiguity matrix. As in HLM, only the intercept may be random, and the
#' model is estimated by full maximum likelihood; the output also shows the
#' ordinary model and the likelihood-ratio test of rho = 0.
#' @param spec model so far (two-level, normal outcome, random intercept only).
#' @param neighbors a data frame whose first column is the level-2 ID and whose
#'   other columns hold the IDs of each unit's neighbours (NA or 0 for none),
#'   like HLM's spatial file (ID, N1, N2, ...); a COUNT column, if present, is ignored
#'   (HLM takes it as more neighbour IDs). As in HLM, neighbours are mutual: a unit
#'   listed as another's neighbour gets that unit as a neighbour too.
#' @export
spatial <- function(spec, neighbors) {
  if (spec$levels != 2 || !identical(spec$settings$family, "normal")) stop("spatial dependence is for two-level linear models")
  nb <- as.data.frame(neighbors)
  nb <- nb[, !tolower(names(nb)) %in% "count", drop = FALSE]
  spec$settings$spatial <- nb; spec$settings$method <- "ML"
  spec
}

.spatial_W <- function(nb, ids) {
  J <- length(ids); W <- matrix(0, J, J)
  for (k in seq_len(nrow(nb))) {
    i <- match(nb[[1]][k], ids); if (is.na(i)) next
    for (v in unlist(nb[k, -1])) if (!is.na(v) && v != 0) { jj <- match(v, ids); if (!is.na(jj)) W[i, jj] <- 1 }
  }
  # HLM treats neighbours as mutual: a unit listed as a neighbour of another has that
  # unit as a neighbour too (found Nov 28: the bounds HLM stores in a spatial MDM file
  # are the eigenvalues of the row-standardized symmetrized matrix, and HLM2's fit with
  # a one-sided list matches the symmetrized one exactly)
  W <- 1 * ((W + t(W)) > 0)
  rs <- rowSums(W); if (any(rs == 0)) stop("every level-2 unit needs at least one neighbour")
  W / rs
}

.run_spatial <- function(spec) {
  sp0 <- spec; sp0$settings$spatial <- NULL
  fit0 <- run_model(sp0)
  b <- fit0$build
  if (ncol(b$Z2) != 1 || colnames(b$Z2) != "INTRCPT") stop("in the spatial model only the intercept may be random (as in HLM)")
  ids <- b$u2[[spec$data$id2]]; W <- .spatial_W(spec$settings$spatial, ids)
  ev <- eigen(W, only.values = TRUE)$values
  if (any(abs(Im(ev)) > 1e-8)) stop("the spatial matrix has non-real eigenvalues")
  lo <- 1 / min(Re(ev)); hi <- 1 / max(Re(ev))
  J <- length(ids); g <- b$g2; X <- b$X; y <- b$y; N <- length(y); nj <- tabulate(g, J)
  ZtX <- rowsum(X, g); Zty <- rowsum(y, g)
  core <- function(par) {
    s2 <- exp(par[1]); tau <- exp(par[2]); rho <- par[3]
    A <- diag(J) - rho * W; P <- crossprod(A) / tau          # Cov(b)^-1
    M <- P + diag(nj / s2); Mi <- tryCatch(solve(M), error = function(e) NULL)
    if (is.null(Mi)) return(NULL)
    ldV <- N * log(s2) - determinant(P)$modulus[1] + determinant(M)$modulus[1]
    XVX <- crossprod(X) / s2 - t(ZtX) %*% Mi %*% ZtX / s2^2
    XVy <- crossprod(X, y) / s2 - t(ZtX) %*% Mi %*% Zty / s2^2
    gam <- solve(XVX, XVy); r <- y - X %*% gam; Ztr <- rowsum(r, g)
    q <- sum(r^2) / s2 - drop(t(Ztr) %*% Mi %*% Ztr) / s2^2
    list(dev = N * log(2 * pi) + ldV + q, gamma = drop(gam), XVX = XVX, Sb = tau * solve(crossprod(A)))
  }
  f <- function(par) { z <- core(par); if (is.null(z)) 1e100 else z$dev }
  st <- c(log(fit0$sigma2), log(fit0$tau2[1, 1]), 0)
  r <- .nlminb_guarded(st, f, lower = c(-Inf, -Inf, lo + 1e-6), upper = c(Inf, Inf, hi - 1e-6), control = list(rel.tol = 1e-13, eval.max = 3000, iter.max = 2000))
  conv <- r$convergence == 0
  if (!conv) {
    # nlminb can stop with "singular convergence" at the maximum (SSI's Chicago example, Nov 30);
    # polish with BFGS and count the fit as converged when that changes nothing
    lo3 <- lo + 1e-6; hi3 <- hi - 1e-6
    fb <- function(p) if (p[3] <= lo3 || p[3] >= hi3) 1e100 else f(p)
    o <- stats::optim(r$par, fb, method = "BFGS", control = list(reltol = 1e-15, maxit = 500))
    if (o$value < r$objective) r$par <- o$par
    conv <- o$convergence == 0 && abs(r$objective - o$value) < 1e-6
  }
  z <- core(r$par)
  V <- solve(z$XVX); g0 <- stats::setNames(z$gamma, colnames(X)); dimnames(V) <- list(names(g0), names(g0))
  Sb <- z$Sb
  fit0$spatial <- list(sigma2 = exp(r$par[1]), tau = exp(r$par[2]), rho = r$par[3], gamma = g0, vcov = V,
                       df = fit0$df, deviance = z$dev, npar = fit0$npar + 1,
                       chisq = fit0$deviance - z$dev, p = stats::pchisq(fit0$deviance - z$dev, 1, lower.tail = FALSE),
                       # HLM's "Average Level-2 Covariance" is the sum of all off-diagonal
                       # covariances divided by J(J - 1)/2, i.e. twice their average (checked on two runs)
                       avg_var = mean(diag(Sb)), avg_cov_hlm = 2 * mean(Sb[row(Sb) != col(Sb)]),
                       avg_cov = mean(Sb[row(Sb) != col(Sb)]), avg_cov_neighbours = mean(Sb[W > 0]),
                       converged = conv)
  fit0$spec <- spec
  fit0
}
