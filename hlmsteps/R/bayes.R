# Bayesian estimation (a newer option that HLM itself doesn't offer): the same
# two- or three-level model, with priors on the fixed effects and variance
# components, fitted by MCMC. Two engines:
#   - "gibbs": a native blocked Gibbs sampler for linear models (pure R, nothing to
#     install). The fixed effects and all random effects are drawn jointly from
#     their multivariate normal full conditional (one sparse Cholesky factor per
#     draw), so the usual slow mixing between gamma and the u's doesn't arise; then
#     sigma^2 and each tau matrix from their conditionals.
#   - "jags": the model written in the BUGS language and run by JAGS (Plummer;
#     https://mcmc-jags.sourceforge.io/) through the rjags package. Needed for
#     Bernoulli, binomial and Poisson outcomes.

#' Bayesian estimation (step 5, instead of ML/REML/PQL)
#'
#' Fits the model specified so far by Markov chain Monte Carlo and reports
#' posterior means, standard deviations and 95\% credible intervals in HLM's
#' layout, with convergence diagnostics: rank-normalized split R-hat, bulk and
#' tail effective sample sizes (Vehtari et al., 2021; values above 1.01, or below
#' 100 per chain, call for longer runs). The draws
#' of every unit's random effects are kept too (a thinned set), for
#' [residuals()] (posterior means and intervals, the Bayesian counterpart of HLM's
#' residual files), [waic()], [psis_loo()] and [posterior_check()].
#'
#' This is the fully Bayesian approach of Raudenbush & Bryk (2002, ch. 14),
#' where every unknown, the covariance components included, gets a prior. ML
#' and REML fits from [estimation()], with [residuals()], are their EB-ML and
#' EB-REML approaches. They note that the fully Bayesian approach helps most
#' when there are few level-2 units, especially with unbalanced data, and that
#' results may then depend on the prior.
#' @references Raudenbush, S. W., & Bryk, A. S. (2002). Hierarchical linear
#'   models (2nd ed.), ch. 14. Sage.
#'
#'   Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., &
#'   Rubin, D. B. (2013). Bayesian data analysis (3rd ed.). CRC Press.
#'
#'   Polson, N. G., Scott, J. G., & Windle, J. (2013). Bayesian inference for
#'   logistic models using Polya-Gamma latent variables. JASA, 108, 1339-1349.
#'
#'   Seltzer, M. H., Wong, W. H., & Bryk, A. S. (1996). Bayesian analysis in
#'   applications of hierarchical models: Issues and methods. Journal of Educational
#'   and Behavioral Statistics, 21(2), 131-167.
#'
#'   Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Buerkner, P.-C.
#'   (2021). Rank-normalization, folding, and localization: An improved R-hat for
#'   assessing convergence of MCMC. Bayesian Analysis, 16(2), 667-718.
#' @param spec model so far: two or three levels; a two-way cross-classified
#'   model ([hlm_model_crossed()]; run it with [run_crossed()]), whose row and
#'   column random effects are drawn jointly like nested ones (parameters
#'   `tau_row[...]` and `tau_col[...]`; any engine); an HCM3 or HLMHCM model
#'   (three classifications of random effects; normal, Bernoulli and binomial
#'   outcomes; engine "rust" or "gibbs"; parameters `tau_row[...]`, `tau_col[...]` and
#'   `tau_clus[...]` for HCM3, `tau2[...]`, `tau_row[...]` and `tau_col[...]` for
#'   HLMHCM; `residuals(fit, "row")` and so on; pass `cumulative =` and `time =`
#'   to [run_crossed()] as for ML); or an HMLM/HMLM2 model
#'   ([level1_covariance()]) with any of its level-1 structures (engine "rust" or
#'   "gibbs"; unrestricted: the residuals at missing occasions are drawn given the
#'   observed ones, then Delta from its inverse-Wishart full conditional;
#'   heterogeneous, log-linear and AR(1): Metropolis steps on the level-1
#'   parameters with the level-2 random effects integrated out; parameters
#'   `delta[...]`, `sigma2[...]`, `alpha[...]` or `sigma2` and `rho`).
#' @param chains number of chains (different random starting values).
#' @param iter iterations per chain after warm-up.
#' @param warmup warm-up (burn-in) iterations per chain, discarded.
#' @param thin keep every `thin`-th draw.
#' @param engine "auto" ("rust" when the package has its compiled core and
#'   `options(hlmsteps.backend = "r")` is not set, otherwise "gibbs", or JAGS for
#'   Poisson outcomes), "gibbs" (native: the loop in R, its
#'   slowest steps compiled; normal, Bernoulli and binomial outcomes), "rust" (the
#'   whole sampler in Rust, chains and Polya-Gamma draws on
#'   `options(hlmsteps.cores)` threads, with the same draws on any number of
#'   threads; also Poisson outcomes) or "jags".
#' @param priors a list from [bayes_priors()].
#' @param seed random seed (each chain uses seed + chain number).
#' @param keep_u at most this many draws (over all chains) of the random effects
#'   are kept.
#' @param random_effects "normal" (the default) or "t": t-distributed random
#'   effects, for robustness to outlying units (Seltzer, Wong & Bryk, 1996), as a
#'   scale mixture u_j | lambda_j ~ N(0, T / lambda_j) with lambda_j ~ Gamma(t_df/2,
#'   t_df/2), at every level with random effects. Engine "rust"; normal, Bernoulli,
#'   binomial and Poisson outcomes. The fit's `lambda` holds each unit's posterior mean
#'   weight (small values mark outlying units).
#' @param t_df degrees of freedom of the t distribution (default 4).
#' @param missing "drop" (default: records with missing values in the model's
#'   variables are left out, as in the ML fit) or "model" (two-level linear models
#'   whose data were made with `hlm_data(..., missing = "keep")`: the missing
#'   outcomes and level-1 and level-2 predictors are drawn inside the sampler from
#'   the factored model of [impute_smc()], the analysis model times a model for each
#'   incomplete variable, so one fit gives the posterior with the missing values
#'   integrated out; the analysis model gets these priors).
#' @param aux with `missing = "model"`: auxiliary variables for the models of the
#'   incomplete variables, as in [impute_smc()].
#' @param interweave for engine = "rust": extra moves that leave the posterior
#'   unchanged but speed up mixing. After each centred draw of a level's
#'   covariance matrix T, its lower Cholesky factor L (T = LL') is redrawn in
#'   the non-centred parameterization u_j = L eta_j, element by element
#'   (ancillarity-sufficiency interweaving, Yu & Meng, 2011). This helps when a
#'   variance is small or weakly identified, and since Nov 19 it also moves the
#'   covariances (`options(hlmsteps.interweave = "sd")` redraws the standard
#'   deviations only, as before). Logit models also get a scale move, (theta, T)
#'   to (c theta, c^2 T) (generalized Gibbs, Liu & Sabatti, 2000), which helps
#'   when a random-effect variance is large; `options(hlmsteps.scale_move =
#'   FALSE)` turns it off alone. With rare events (fewer than 10% of one outcome,
#'   or fewer than one count per case on average) each random intercept's SD d
#'   and the fixed intercept also move together along gamma + d^2/2 = constant;
#'   `options(hlmsteps.mean_move = TRUE or FALSE)` overrides that choice.
#'   HCM3 and HLMHCM fits get two such moves too: each
#'   classification's Cholesky factor redrawn as a block in the non-centred
#'   parameterization (a regression on its entries, accepted by the ratio of the
#'   priors), and, for Bernoulli and binomial outcomes, the scale move.
#' @details The native sampler draws the fixed effects and all random effects
#'   jointly from their multivariate normal full conditional (one sparse Cholesky
#'   factor per draw), so the slow mixing between gamma and the u's that a
#'   one-at-a-time sampler shows doesn't arise. For Bernoulli and binomial
#'   outcomes (logit link) it uses Polya-Gamma data augmentation (Polson, Scott &
#'   Windle, 2013): given a PG(n, eta) latent variable per case the logistic
#'   likelihood is Gaussian in the linear predictor, so the same joint draw
#'   applies, with no Metropolis steps or tuning and nothing to install.
#'
#'   With [sampling_weights()] (normal outcomes, two or three levels) the model is
#'   HLM's weighted model, level-1 variance sigma^2 / w and random effects with
#'   covariance T / w, sampled on the same transformed data as the ML fit;
#'   [residuals()] and [posterior_predict()] return the data's own scale.
#'   Bernoulli, binomial and Poisson outcomes with sampling weights (engine
#'   "rust", two or three levels) give the pseudo-posterior of the same weighted
#'   model as the PQL fit: each case's log-likelihood times its level-1 weight,
#'   and random effects with covariance T / w at levels 2 and 3. With level-1
#'   weights, logit models are then sampled as Poisson ones are (below), since
#'   the Polya-Gamma draw needs whole numbers of trials. Checked against
#'   duplicated cases (integer weights) and against JAGS (level-2 weights).
#'
#'   Poisson outcomes (engine "rust") use Metropolis-Hastings steps with
#'   iteratively reweighted least squares proposals (Gamerman, 1997): one for the
#'   fixed effects, one for each unit's random effects at each level, and, during
#'   warm-up and afterwards if it accepts at least 10% of the time, one for all of
#'   them jointly. Exact Gaussian draws along directions that leave the linear
#'   predictor unchanged (a fixed effect against the random coefficients it
#'   predicts, a level-3 effect against its level-2 effects) remove the coupling
#'   between blocks. The fit's `accept` element holds the acceptance rates.
#'
#'   Default priors: each fixed effect normal with mean 0 and SD 1000 (on the scale
#'   of the data; effectively flat); a uniform prior on sigma, the level-1
#'   standard deviation; for a single random effect at a level, a uniform prior on
#'   its standard deviation (Gelman, 2006); for several, an inverse-Wishart prior
#'   with q + 1 degrees of freedom and a diagonal scale matrix holding the ML (or
#'   PQL) estimates of the variances. `bayes_priors(tau = "huangwand")` gives the
#'   Huang & Wand (2013) prior instead: half-t priors on the standard deviations
#'   and, with its default 2 degrees of freedom, uniform priors on the
#'   correlations, still conjugate for Gibbs sampling.
#' @return the model specification with Bayesian estimation requested; run it
#'   with [run_model()].
#' @export
bayesian <- function(spec, chains = 3, iter = 2000, warmup = 1000, thin = 1, engine = c("auto", "gibbs", "rust", "jags"),
                     priors = bayes_priors(), seed = 1, keep_u = 1000, interweave = TRUE, random_effects = c("normal", "t"), t_df = 4,
                     missing = c("drop", "model"), aux = character(0)) {
  engine <- match.arg(engine); random_effects <- match.arg(random_effects); missing <- match.arg(missing)
  if (missing == "model") {
    if (inherits(spec, "hlm_spec_crossed") || !identical(spec$levels, 2) || !identical(spec$data$levels, 2) || !is.null(spec$settings$hmlm))
      stop("missing = \"model\" is implemented for two-level models, as yet")
    if (!identical(spec$settings$family, "normal") && !is.null(spec$settings$family)) stop("missing = \"model\" is implemented for linear models (normal outcome)")
    if (!identical(spec$data$missing, "keep")) stop("missing = \"model\" needs the data made with hlm_data(..., missing = \"keep\")")
    if (random_effects == "t" || !is.null(spec$settings$weights)) stop("missing = \"model\" isn't combined with t random effects or sampling weights, as yet")
    if (engine == "jags") stop("missing = \"model\" uses the package's own sampler (engine = \"gibbs\")")
  }
  if (random_effects == "t") {
    if (!is.numeric(t_df) || length(t_df) != 1 || !(t_df > 0)) stop("t_df must be a positive number")
    if (engine %in% c("gibbs", "jags") || (engine == "auto" && !.use_rust())) stop("t-distributed random effects need engine = \"rust\" (the package's compiled core)")
  }
  crossed <- inherits(spec, "hlm_spec_crossed")
  if (crossed) {
    if (is.null(spec$settings$family)) spec$settings$family <- "normal"
    if (spec$data$levels %in% c("hcm3", "hlmhcm", "mm")) {
      # three classifications of random effects (HCM3: rows, columns, clusters; HLMHCM: level 2, rows, columns), or
      # a multiple-membership classification and a second one (Dec 5)
      if (!spec$settings$family %in% c("normal", "bernoulli", "binomial")) stop("Bayesian HCM3, HLMHCM and multiple-membership models: normal, Bernoulli and binomial outcomes")
      if (engine == "jags") stop("Bayesian HCM3 and HLMHCM models use engine = \"rust\" or \"gibbs\" (the package's own samplers)")
      if (engine == "rust" && !.rust_available()) stop("engine = \"rust\" needs the compiled core (see hlm_backend()); use engine = \"gibbs\"")
      if (random_effects == "t") stop("t-distributed random effects aren't available for HCM3 and HLMHCM models, as yet")
    } else if (!identical(spec$data$levels, "crossed")) stop("Bayesian estimation of cross-classified models covers HCM2, HCM3 and HLMHCM models")
  } else if (!spec$levels %in% 2:3) stop("Bayesian estimation is implemented for two- and three-level and two-way cross-classified models")
  fam <- spec$settings$family
  if (!fam %in% c("normal", "bernoulli", "binomial", "poisson")) stop("Bayesian estimation: normal, Bernoulli, binomial and Poisson outcomes")
  if (engine == "gibbs" && fam == "poisson") stop("engine = \"gibbs\" covers normal, Bernoulli and binomial outcomes; use engine = \"rust\" (or \"jags\") for Poisson outcomes")
  if (!is.null(spec$settings$hmlm)) {
    if (engine == "jags") stop("Bayesian HMLM models use engine = \"rust\" or \"gibbs\" (the package's own samplers)")
    if (engine == "rust" && !.rust_available()) stop("engine = \"rust\" needs the compiled core (see hlm_backend()); use engine = \"gibbs\"")
    if (random_effects == "t") stop("t-distributed random effects aren't available for HMLM models, as yet")
  }
  if (!is.null(spec$settings$weights)) {
    # HLM's weighted model (sigma^2 / w at level 1, T / w at the higher levels), fitted on the transformed data
    # as the ML fit is (.build): the sampler then sees an ordinary model (Nov 22)
    # Bernoulli, binomial and Poisson outcomes (Dec 2, 2026): the pseudo-posterior of the same weighted model
    # as the PQL fit, each case's log-likelihood times w1 and u ~ N(0, T / w) at levels 2 and 3, in the Rust sampler
    if (!identical(fam, "normal") && engine %in% c("gibbs", "jags")) stop("Bayesian estimation with sampling weights and a non-normal outcome uses engine = \"rust\"")
    if (crossed || !is.null(spec$settings$hmlm)) stop("Bayesian estimation with sampling weights is implemented for two- and three-level models")
    if (random_effects == "t") stop("sampling weights aren't combined with t-distributed random effects, as yet")
    if (engine == "jags") stop("engine = \"jags\" doesn't take sampling weights; use \"rust\" or \"gibbs\"")
  }
  if (isTRUE(spec$settings[["firc"]]) || !is.null(spec$settings$hetero) || length(spec$settings$constraints))
    stop("Bayesian estimation is implemented for models without FIRC, heterogeneous level-1 variance (other than HMLM's) or constraints, as yet")
  # (until Dec 4, 2026 the sampler ignored these: it drew sigma^2 for known variances and
  # left out spatial dependence)
  if (!is.null(spec$settings$vknown) || !is.null(spec$settings$spatial))
    stop("Bayesian estimation isn't available with known level-1 variances or spatial dependence")
  spec$settings$bayes <- list(chains = as.integer(chains), iter = as.integer(iter), warmup = as.integer(warmup), thin = as.integer(thin),
                              engine = engine, priors = priors, seed = seed, keep_u = keep_u, interweave = isTRUE(interweave),
                              random_effects = random_effects, t_df = t_df, missing = missing, aux = aux)
  spec
}

#' Priors for Bayesian estimation
#'
#' @param gamma_sd prior standard deviation of each fixed effect (normal, mean 0).
#' @param sigma "uniform" (flat on the level-1 SD), "uniform_var" (flat on
#'   sigma^2, as in Seltzer, 1993) or a numeric c(shape, rate) for an
#'   inverse-gamma prior on sigma^2.
#' @param tau "auto" (uniform on the SD for one random effect at a level,
#'   Huang-Wand for several; until Nov 2026 the default for several was the
#'   inverse-Wishart, whose 95% intervals for a random slope's variance covered
#'   the true value only 74-75% of the time in the package's coverage study, with
#'   10 or 30 units, against 95-98% for Huang-Wand), "uniform" (one random effect only),
#'   "uniform_var" (flat on the variance itself, one random effect only; the
#'   prior Seltzer, 1993, used, which puts more weight on large variances),
#'   "invwishart" or "huangwand" (Huang & Wand, 2013: each standard deviation
#'   half-t with `hw_df` degrees of freedom and scale `hw_scale`; with 2 degrees
#'   of freedom the correlations are uniform on (-1, 1); with one random effect
#'   and 1 degree of freedom, a half-Cauchy prior on its SD).
#' @param tau_scale for the inverse-Wishart prior: NULL (diagonal matrix of the ML
#'   or PQL variance estimates) or a number (that times the identity matrix).
#' @param hw_df Huang-Wand degrees of freedom (default 2, or 1 for a single random
#'   effect at a level).
#' @param hw_scale Huang-Wand scale of each SD: NULL (sd(y) / sd(z) for linear
#'   models, 2.5 / sd(z) on the logit or log scale, with sd(z) = 1 for an
#'   intercept) or a number (used for every SD).
#' @param alpha_sd for HMLM's log-linear level-1 structure: the prior SD of each
#'   coefficient of log sigma_t^2 (normal, mean 0).
#' @export
bayes_priors <- function(gamma_sd = 1000, sigma = "uniform", tau = c("auto", "uniform", "uniform_var", "invwishart", "huangwand"), tau_scale = NULL,
                         hw_df = NULL, hw_scale = NULL, alpha_sd = 10) {
  if (is.character(sigma) && !sigma %in% c("uniform", "uniform_var")) stop("sigma must be \"uniform\", \"uniform_var\" or c(shape, rate)")
  list(gamma_sd = gamma_sd, sigma = sigma, tau = match.arg(tau), tau_scale = tau_scale, hw_df = hw_df, hw_scale = hw_scale, alpha_sd = alpha_sd)
}

.bayes_design <- function(spec) {
  if (inherits(spec, "hlm_spec_crossed")) return(.bayes_design_crossed(spec))
  b <- .build(spec)
  # non-normal outcomes with sampling weights: the data stay as they are and the weights go to the sampler
  # (normal outcomes are sampled on the weighted, transformed data, as the ML fit is)
  wts <- NULL
  if (!is.null(b$weights) && !identical(spec$settings$family, "normal")) {
    wts <- b$weights; sp0 <- spec; sp0$settings$weights <- NULL; b <- .build(sp0)
    if (length(b$y) != length(wts$w1)) stop("sampling weights are missing for some cases")
  }
  fz <- function(Z, g) if (ncol(Z)) .h3_zfac(Z, g, max(g), g, seq_along(g), FALSE) else NULL
  list(b = b, y = b$y, X = b$X, Z2 = b$Z2, Z3 = b$Z3, g2 = b$g2, g3 = b$g3, J = max(b$g2), K = if (!is.null(b$g3)) max(b$g3) else 0,
       S2 = fz(b$Z2, b$g2), S3 = if (!is.null(b$g3)) fz(b$Z3, b$g3) else NULL, wts = wts)
}

# two-way cross-classified (HCM2) models: the row effects take the place of the level-2
# random effects and the column effects that of the level-3 ones. The sampler doesn't need
# nesting: the joint draw of the fixed and random effects is one sparse Cholesky solve
# whatever the pattern of Z, and the only nesting-specific moves (the Poisson level-3 vs
# level-2 shifts) are left out (crossed = TRUE).
.bayes_design_crossed <- function(spec) {
  b <- .cc_build(spec)
  b$d$.row <- as.integer(rownames(b$d))
  colnames(b$zrm) <- b$rr; colnames(b$zcm) <- b$cr
  b$row_ids <- unique(b$d[[spec$data$row_id]]); b$col_ids <- unique(b$d[[spec$data$col_id]])
  b$eqof <- rep(names(b$ncoef), b$ncoef)
  fz <- function(Z, g) if (ncol(Z)) .h3_zfac(Z, g, max(g), g, seq_along(g), FALSE) else NULL
  list(b = b, y = b$y, X = b$X, Z2 = b$zrm, Z3 = b$zcm, g2 = b$rid, g3 = if (b$qc) b$cid else NULL, J = b$R, K = if (b$qc) b$C else 0,
       S2 = fz(b$zrm, b$rid), S3 = if (b$qc) fz(b$zcm, b$cid) else NULL, crossed = TRUE)
}

# names of the variance parameters' draws: tau2[...] and tau3[...] (rows and columns of a
# cross-classified model: tau_row[...] and tau_col[...])
.tau_prefix <- function(fit) if (!is.null(fit$tau_prefix)) fit$tau_prefix else c("tau2[", "tau3[")

# inverse-Wishart draw: W ~ Wishart(df, S^-1), return W^-1
.riwish <- function(df, S) { W <- stats::rWishart(1, df, chol2inv(chol(S)))[, , 1]; chol2inv(chol(W)) }

.prior_scale <- function(spec, d, pr) {
  q2 <- ncol(d$Z2); q3 <- ncol(d$Z3)
  if (!is.null(pr$tau_scale)) return(list(S2 = diag(pr$tau_scale, q2), S3 = diag(pr$tau_scale, q3),
                                          Delta = if (!is.null(spec$settings$hmlm)) diag(pr$tau_scale, .hm_setup(spec)$Tn)))
  sp <- spec; sp$settings$bayes <- NULL
  if (isTRUE(d$crossed)) {
    if (identical(sp$settings$family, "normal")) sp$settings$family <- NULL
    f <- tryCatch(run_crossed(sp, "ML"), error = function(e) NULL)
    if (!is.null(f)) { f$tau2 <- f$tau_row; f$tau3 <- f$tau_col }
  } else {
    if (identical(sp$settings$family, "normal")) sp$settings$method <- "ML"
    if (!is.null(sp$settings$hmlm)) sp$settings$hmlm$compare <- FALSE
    f <- tryCatch(run_model(sp), error = function(e) NULL)
  }
  dg <- function(Tm, q) { v <- if (!is.null(Tm) && length(Tm)) pmax(diag(as.matrix(Tm)), 1e-4 * stats::var(d$y)) else rep(stats::var(d$y) / 4, q); diag(v, q) }
  out <- list(S2 = dg(f$tau2, q2), S3 = dg(f$tau3, q3), fit = f)
  if (!is.null(spec$settings$hmlm)) {
    Dl <- f$hmlm$u$Delta; Tn <- .hm_setup(spec)$Tn
    out$Delta <- diag(if (!is.null(Dl)) pmax(diag(Dl), 1e-4 * stats::var(d$y)) else rep(stats::var(d$y), Tn), Tn)
  }
  out
}

# the prior used for one level's tau: "uniform", "invwishart" or "huangwand", with
# the Huang-Wand degrees of freedom and scales
.tau_prior <- function(pr, q, Z, y, fam) {
  type <- if (pr$tau == "auto") (if (q == 1) "uniform" else "huangwand") else pr$tau
  if (type %in% c("uniform", "uniform_var") && q > 1) stop("uniform priors are for a single random effect per level; use tau = \"invwishart\" or \"huangwand\"")
  nu <- if (!is.null(pr$hw_df)) pr$hw_df else if (q == 1) 1 else 2
  sz <- if (q) apply(as.matrix(Z), 2, stats::sd) else numeric(0); sz[!is.finite(sz) | sz < 1e-8] <- 1
  A <- if (!is.null(pr$hw_scale)) rep(pr$hw_scale, q) else (if (fam == "normal") stats::sd(y) else 2.5) / sz
  list(type = type, nu = nu, A = A)
}

.run_gibbs <- function(spec, d, st, pr, ps) {
  fam <- spec$settings$family; logit <- fam %in% c("bernoulli", "binomial"); pois <- fam == "poisson"
  y <- d$y; X <- d$X; N <- length(y); p <- ncol(X); q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); J <- d$J; K <- d$K
  nt <- if (fam == "binomial") .trials(spec, d$b) else rep(1, N); kap <- if (logit) y - nt / 2 else numeric(N)
  off <- if (pois) .offset(spec, d$b) else NULL; if (is.null(off)) off <- numeric(0)
  C <- cbind(Matrix::Matrix(X, sparse = TRUE), if (!is.null(d$S2)) d$S2, if (!is.null(d$S3)) d$S3)
  Ct <- Matrix::t(C)
  if (!logit) { CtC <- Matrix::crossprod(C); Cty <- drop(as.matrix(Matrix::crossprod(C, y))) } else Ctk <- drop(as.matrix(Ct %*% kap))
  n2 <- q2 * J; n3 <- q3 * K; m <- p + n2 + n3
  i2 <- p + seq_len(n2); i3 <- p + n2 + seq_len(n3)
  unit_mat <- function(u, q, U) matrix(u, U, q)
  tp2 <- if (q2) .tau_prior(pr, q2, d$Z2, y, fam); tp3 <- if (q3) .tau_prior(pr, q3, d$Z3, y, fam)
  draw_T <- function(U, q, nU, tp, S, a) {
    if (tp$type == "uniform") { ss <- sum(U^2); return(matrix(1 / stats::rgamma(1, (nU - 1) / 2, ss / 2), 1, 1)) }
    if (tp$type == "uniform_var") { ss <- sum(U^2); return(matrix(1 / stats::rgamma(1, (nU - 2) / 2, ss / 2), 1, 1)) }
    if (tp$type == "huangwand") return(.riwish(tp$nu + q - 1 + nU, 2 * tp$nu * diag(1 / a, q) + crossprod(U)))
    .riwish(q + 1 + nU, S + crossprod(U))
  }
  draw_a <- function(Tm, tp) { if (tp$type != "huangwand") return(NULL); Ti <- chol2inv(chol(Tm))
    1 / stats::rgamma(length(tp$A), (tp$nu + nrow(Tm)) / 2, tp$nu * diag(Ti) + 1 / tp$A^2) }
  nkeep <- floor(st$iter / st$thin); out <- vector("list", st$chains); uout <- vector("list", st$chains); rbout <- vector("list", st$chains)
  ukeep_every <- max(1L, ceiling(nkeep * st$chains / max(1, st$keep_u)))
  g0 <- if (logit) tryCatch(stats::glm.fit(X, cbind(y, nt - y), family = stats::binomial())$coefficients, error = function(e) rep(0, p))
        else if (pois) tryCatch(stats::glm.fit(X, y, family = stats::poisson(), offset = if (length(off)) off else NULL)$coefficients, error = function(e) rep(0, p))
        else rep(0, p)
  g0[!is.finite(g0)] <- 0
  gst <- NULL
  if (.use_rust()) {
    tr <- Matrix::mat2triplet(C, uniqT = TRUE)
    gst <- .Call("wrap__rs_gibbs_setup", as.integer(N), as.integer(m), as.integer(tr$i - 1L), as.integer(tr$j - 1L), as.numeric(tr$x),
                 as.integer(p), as.integer(q2), as.integer(J), as.integer(q3), as.integer(K), rep_len(1 / pr$gamma_sd^2, p), PACKAGE = "hlmsteps")
  }
  for (ch in seq_len(st$chains)) {
    set.seed(st$seed + ch)
    s2 <- if (logit) 1 else stats::var(y) * stats::runif(1, 0.3, 1)
    T2 <- if (q2) diag(stats::runif(q2, 0.2, 2), q2) * diag(ps$S2) else NULL
    T3 <- if (q3) diag(stats::runif(q3, 0.2, 2), q3) * diag(ps$S3) else NULL
    a2 <- if (q2 && tp2$type == "huangwand") tp2$A^2 else NULL; a3 <- if (q3 && tp3$type == "huangwand") tp3$A^2 else NULL
    keep <- matrix(NA_real_, nkeep, p + (!logit) + q2 * (q2 + 1) / 2 + q3 * (q3 + 1) / 2)
    ukeep <- matrix(NA_real_, 0, n2 + n3)
    # the fixed effects' conditional posterior moments at each kept draw, with the random
    # effects integrated out (for the Rao-Blackwellized Bayes factors; bayes_factors())
    rbk <- matrix(NA_real_, nkeep, 2 * p)
    Ep <- Matrix::sparseMatrix(i = seq_len(p), j = seq_len(p), x = 1, dims = c(m, p))
    L <- NULL; k <- 0; eta <- drop(X %*% g0)
    for (it in seq_len(st$warmup + st$iter)) {
      keepit <- it > st$warmup && (it - st$warmup) %% st$thin == 0
      if (!is.null(gst)) {
        # Rust (src/rust/src/gibbs.rs): the same conditional draw, by perturbation,
        # with the sparse Cholesky pattern of Q found once
        if (logit) { w <- rpolyagamma(nt, eta); wr <- kap } else { w <- rep(1 / s2, N); wr <- y / s2 }
        dr <- .Call(if (keepit && !pois) "wrap__rs_gibbs_draw_m" else "wrap__rs_gibbs_draw", gst, w, wr, if (q2) as.numeric(solve(T2)) else numeric(0),
                    if (q3) as.numeric(solve(T3)) else numeric(0), PACKAGE = "hlmsteps")
        th <- dr$theta; eta <- dr$eta
        if (!is.null(dr$rb)) rbk[k + 1L, ] <- dr$rb
      } else {
        P <- Matrix::bdiag(c(list(Matrix::Diagonal(p, 1 / pr$gamma_sd^2)),
                             if (q2) list(kronecker(Matrix::Matrix(solve(T2) + 1e-300), Matrix::Diagonal(J))),
                             if (q3) list(kronecker(Matrix::Matrix(solve(T3) + 1e-300), Matrix::Diagonal(K)))))
        if (logit) {
          om <- rpolyagamma(nt, eta)                     # Polya-Gamma augmentation
          Q <- Matrix::forceSymmetric(Ct %*% (Matrix::Diagonal(x = om) %*% C) + P); rhs <- Ctk
        } else { Q <- Matrix::forceSymmetric(CtC / s2 + P); rhs <- Cty / s2 }
        L <- if (is.null(L)) Matrix::Cholesky(Q, LDL = FALSE, perm = TRUE) else Matrix::update(L, Q)
        mu <- Matrix::solve(L, rhs, system = "A")
        if (keepit && !pois) rbk[k + 1L, ] <- c(as.numeric(mu)[seq_len(p)], diag(as.matrix(Matrix::solve(L, Ep, system = "A"))[seq_len(p), , drop = FALSE]))
        z <- stats::rnorm(m)
        th <- as.numeric(mu) + as.numeric(Matrix::solve(L, Matrix::solve(L, z, system = "Lt"), system = "Pt"))
        eta <- as.numeric(C %*% th)
      }
      if (!logit) { e <- y - eta
        s2 <- if (identical(pr$sigma, "uniform")) 1 / stats::rgamma(1, (N - 1) / 2, sum(e^2) / 2)
              else if (identical(pr$sigma, "uniform_var")) 1 / stats::rgamma(1, (N - 2) / 2, sum(e^2) / 2) else 1 / stats::rgamma(1, pr$sigma[1] + N / 2, pr$sigma[2] + sum(e^2) / 2) }
      if (q2) { T2 <- draw_T(unit_mat(th[i2], q2, J), q2, J, tp2, ps$S2, a2); a2 <- draw_a(T2, tp2) }
      if (q3) { T3 <- draw_T(unit_mat(th[i3], q3, K), q3, K, tp3, ps$S3, a3); a3 <- draw_a(T3, tp3) }
      if (keepit) {
        k <- k + 1
        keep[k, ] <- c(th[seq_len(p)], if (!logit) s2, if (q2) T2[lower.tri(T2, TRUE)], if (q3) T3[lower.tri(T3, TRUE)])
        if (k %% ukeep_every == 0) ukeep <- rbind(ukeep, th[c(i2, i3)])
      }
    }
    out[[ch]] <- keep; uout[[ch]] <- ukeep; rbout[[ch]] <- if (pois) matrix(0, 0, 2 * p) else rbk
  }
  list(draws = out, u = uout, u_every = ukeep_every, rb = rbout)
}

# engine = "rust": the whole sampler in Rust (src/rust/src/sampler.rs). The same
# conditional draws as .run_gibbs(), but each chain runs entirely in compiled code,
# on its own thread (options(hlmsteps.cores)), with its own xoshiro256++ stream
# seeded from R's generator, so set.seed()/seed fix the results whatever the
# number of threads. Starting values are drawn in R exactly as in .run_gibbs().
# interweaving mode for the Rust sampler: 0 none, 1 the standard deviations only, 2 the whole
# Cholesky factor of each level's covariance matrix (options(hlmsteps.interweave = "sd" or "chol")),
# plus 10 for the mean-preserving intercept-variance moves (options(hlmsteps.mean_move = TRUE or
# FALSE). By default those moves are on only when events are rare (logit models with fewer than
# 10% of one outcome, Poisson models with fewer than one event per case on average): there they
# about doubled the ESS of the intercept and its variance, while on the HSB and EG benchmarks they
# cost 5-35% of the time for little gain.
.asis_mode <- function(st, fam = "normal", y = NULL, nt = NULL) {
  if (isFALSE(st$interweave)) return(0L)
  m <- getOption("hlmsteps.interweave", "chol")
  mm <- getOption("hlmsteps.mean_move")
  if (is.null(mm)) mm <- if (fam %in% c("bernoulli", "binomial")) { pb <- sum(y) / sum(nt); min(pb, 1 - pb) < 0.1 }
                         else if (fam == "poisson") mean(y) < 1 else FALSE
  (if (identical(m, "sd")) 1L else 2L) + if (isTRUE(mm)) 10L else 0L
}

.run_gibbs_rs <- function(spec, d, st, pr, ps) {
  tnu <- if (identical(st$random_effects, "t")) as.numeric(st$t_df) else 0
  # t effects and sampling weights scale each unit's prior precision; the Cholesky interweaving step allows for that
  if ((tnu > 0 || !is.null(d$wts)) && isTRUE(st$interweave)) { op <- options(hlmsteps.interweave = "chol"); on.exit(options(op), add = TRUE) }
  if (!.rust_available()) stop("engine = \"rust\" needs the compiled core (see hlm_backend()); use engine = \"gibbs\"")
  fam <- spec$settings$family; logit <- fam %in% c("bernoulli", "binomial"); pois <- fam == "poisson"
  y <- d$y; X <- d$X; N <- length(y); p <- ncol(X); q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); J <- d$J; K <- d$K
  nt <- if (fam == "binomial") .trials(spec, d$b) else rep(1, N); kap <- if (logit) y - nt / 2 else numeric(N)
  off <- if (pois) .offset(spec, d$b) else NULL; if (is.null(off)) off <- numeric(0)
  C <- cbind(Matrix::Matrix(X, sparse = TRUE), if (!is.null(d$S2)) d$S2, if (!is.null(d$S3)) d$S3)
  m <- p + q2 * J + q3 * K
  tp2 <- if (q2) .tau_prior(pr, q2, d$Z2, y, fam); tp3 <- if (q3) .tau_prior(pr, q3, d$Z3, y, fam)
  code <- function(tp) if (is.null(tp)) -1L else match(tp$type, c("uniform", "uniform_var", "invwishart", "huangwand")) - 1L
  sig <- if (identical(pr$sigma, "uniform")) 0L else if (identical(pr$sigma, "uniform_var")) 1L else 2L
  nkeep <- floor(st$iter / st$thin); ukeep_every <- max(1L, ceiling(nkeep * st$chains / max(1, st$keep_u)))
  g0 <- if (logit) tryCatch(stats::glm.fit(X, cbind(y, nt - y), family = stats::binomial())$coefficients, error = function(e) rep(0, p))
        else if (pois) tryCatch(stats::glm.fit(X, y, family = stats::poisson(), offset = if (length(off)) off else NULL)$coefficients, error = function(e) rep(0, p))
        else rep(0, p)
  g0[!is.finite(g0)] <- 0
  tr <- Matrix::mat2triplet(C, uniqT = TRUE)
  gst <- .Call("wrap__rs_gibbs_setup", as.integer(N), as.integer(m), as.integer(tr$i - 1L), as.integer(tr$j - 1L), as.numeric(tr$x),
               as.integer(p), as.integer(q2), as.integer(J), as.integer(q3), as.integer(K), rep_len(1 / pr$gamma_sd^2, p), PACKAGE = "hlmsteps")
  ini <- lapply(seq_len(st$chains), function(ch) {
    set.seed(st$seed + ch)
    s2 <- if (logit) 1 else stats::var(y) * stats::runif(1, 0.3, 1)
    T2 <- if (q2) diag(stats::runif(q2, 0.2, 2), q2) * diag(ps$S2) else numeric(0)
    T3 <- if (q3) diag(stats::runif(q3, 0.2, 2), q3) * diag(ps$S3) else numeric(0)
    list(seed = floor(stats::runif(2) * 2^32), s2 = s2, T2 = as.numeric(T2), T3 = as.numeric(T3),
         a2 = if (q2 && tp2$type == "huangwand") tp2$A^2 else numeric(0), a3 = if (q3 && tp3$type == "huangwand") tp3$A^2 else numeric(0))
  })
  cat_ <- function(nm) as.numeric(unlist(lapply(ini, `[[`, nm)))
  eta0 <- rep(drop(X %*% g0), st$chains)
  sab <- if (sig == 2L) as.numeric(pr$sigma) else numeric(0)
  tpa <- function(tp, S) list(s = if (!is.null(tp) && tp$type == "invwishart") as.numeric(S) else numeric(0),
                              nu = if (!is.null(tp) && tp$type == "huangwand") as.numeric(tp$nu) else 0,
                              a2 = if (!is.null(tp) && tp$type == "huangwand") as.numeric(tp$A^2) else numeric(0))
  t2a <- tpa(tp2, ps$S2); t3a <- tpa(tp3, ps$S3)
  famc <- if (logit) 1L else if (pois) 2L else 0L
  # Poisson: shift moves (likelihood-invariant directions) between fixed effects and random coefficients
  shf <- integer(0); shl <- integer(0); sha <- integer(0); shv <- numeric(0); rra <- integer(0); rrb <- integer(0); j2k <- integer(0)
  if (pois || logit) {
    for (lv in c(2L, 3L)) {
      Z <- if (lv == 2L) d$Z2 else d$Z3; g <- if (lv == 2L) d$g2 else d$g3; units <- if (lv == 2L) J else K
      if (is.null(Z) || !ncol(Z) || is.null(g)) next
      for (m_ in .shift_moves(X, Z, g, units)) { shf <- c(shf, m_$f); shl <- c(shl, lv); sha <- c(sha, m_$a); shv <- c(shv, m_$v) }
    }
    if (pois && q2 && q3 && !isTRUE(d$crossed)) {
      for (a in seq_len(q2)) for (b in seq_len(q3)) if (isTRUE(all(d$Z2[, a] == d$Z3[, b]))) { rra <- c(rra, a - 1L); rrb <- c(rrb, b - 1L) }
      j2k <- as.integer(tapply(d$g3, d$g2, function(v) v[1])) - 1L
    }
  }
  px <- logit && !isFALSE(st$interweave) && !isFALSE(getOption("hlmsteps.scale_move"))
  theta0 <- if (pois) rep(as.numeric(g0), st$chains) else numeric(0)
  r <- .Call("wrap__rs_gibbs_run", gst, famc, as.numeric(off), px, theta0, as.numeric(y), as.integer(nt), as.numeric(kap), as.integer(p), as.integer(q2), as.integer(J), as.integer(q3), as.integer(K),
             sig, sab, code(tp2), t2a$s, t2a$nu, t2a$a2, code(tp3), t3a$s, t3a$nu, t3a$a2,
             as.integer(st$warmup), as.integer(st$iter), as.integer(st$thin), as.integer(ukeep_every),
             cat_("seed"), cat_("s2"), cat_("T2"), cat_("T3"), cat_("a2"), cat_("a3"), as.numeric(eta0), .cores(),
             .asis_mode(st, fam, y, nt), as.numeric(d$Z2), if (q2) as.integer(d$g2 - 1L) else integer(0),
             as.numeric(d$Z3), if (q3) as.integer(d$g3 - 1L) else integer(0),
             as.integer(shf), as.integer(shl), as.integer(sha), as.numeric(shv), as.integer(rra), as.integer(rrb), as.integer(j2k),
             tnu * (q2 > 0), tnu * (q3 > 0),
             if (!is.null(d$wts)) as.numeric(d$wts$w1) else numeric(0),
             if (!is.null(d$wts) && q2) as.numeric(d$wts$w2) else numeric(0),
             if (!is.null(d$wts) && q3 && !is.null(d$wts$w3)) as.numeric(d$wts$w3) else numeric(0), PACKAGE = "hlmsteps")
  acc <- if (pois) do.call(rbind, lapply(r$accept, function(a) stats::setNames(a, c("joint", "fixed", "level2", "level3")))) else NULL
  lam <- NULL
  if (tnu > 0) { lm <- Reduce(`+`, r$lambda) / length(r$lambda)
    lam <- list(level2 = if (q2) lm[seq_len(J)], level3 = if (q3) lm[J * (q2 > 0) + seq_len(K)]) }
  list(draws = r$draws, u = r$u, u_every = ukeep_every, chain_seconds = r$seconds, accept = acc, lambda = lam, rb = r$rb)
}

# Directions in which a fixed effect and one random coefficient of a level can move together
# without changing the linear predictor: X[, f] = Z[, a] * v[unit] for a per-unit v
# (gamma_f + c, u_{a,unit} - c v_unit). Used by the Poisson sampler's shift moves.
.shift_moves <- function(X, Z, g, units) {
  out <- list()
  for (f in seq_len(ncol(X))) for (a in seq_len(ncol(Z))) {
    z <- Z[, a]; xf <- X[, f]; nz <- z != 0
    if (!any(nz) || any(xf[!nz] != 0)) next
    r <- xf[nz] / z[nz]; gu <- g[nz]
    v <- numeric(units); mn <- tapply(r, gu, mean); v[as.integer(names(mn))] <- mn
    if (max(abs(r - v[gu])) > 1e-10 * max(1, max(abs(r))) || all(v == 0)) next
    out[[length(out) + 1]] <- list(f = f - 1L, a = a - 1L, v = v)
  }
  out
}

# BUGS-language model for JAGS, from the model's design matrices
.jags_code <- function(fam, p, q2, q3, three, has_off, pr, tp2 = NULL, tp3 = NULL) {
  lin <- paste0("inprod(X[i,], gamma[])", if (q2) " + inprod(Z2[i,], u2[g2[i],])", if (q3) " + inprod(Z3[i,], u3[g3[i],])", if (has_off) " + off[i]")
  lik <- switch(fam,
    normal = c("    y[i] ~ dnorm(mu[i], prec_e)", paste0("    mu[i] <- ", lin)),
    bernoulli = c("    y[i] ~ dbern(pr[i])", paste0("    logit(pr[i]) <- ", lin)),
    binomial = c("    y[i] ~ dbin(pr[i], nt[i])", paste0("    logit(pr[i]) <- ", lin)),
    poisson = c("    y[i] ~ dpois(lam[i])", paste0("    log(lam[i]) <- ", lin)))
  re <- function(nm, q, U, tp) {
    if (!q) return(character(0))
    if (tp$type == "uniform_var")
      return(c(sprintf("  for (j in 1:%s) { %s[j, 1] ~ dnorm(0, 1 / v_%s) }", U, nm, nm),
               sprintf("  v_%s ~ dunif(0, sdmax * sdmax)", nm), sprintf("  T_%s[1, 1] <- v_%s", nm, nm)))
    if (tp$type == "uniform" || (tp$type == "huangwand" && q == 1))
      return(c(sprintf("  for (j in 1:%s) { %s[j, 1] ~ dnorm(0, 1 / (sd_%s * sd_%s)) }", U, nm, nm, nm),
               if (tp$type == "uniform") sprintf("  sd_%s ~ dunif(0, %s)", nm, "sdmax")
               else sprintf("  sd_%s ~ dt(0, invA2_%s[1], nu_%s) T(0,)", nm, nm, nm),       # half-t (half-Cauchy with 1 d.f.)
               sprintf("  T_%s[1, 1] <- sd_%s * sd_%s", nm, nm, nm)))
    c(sprintf("  for (j in 1:%s) { %s[j, 1:%d] ~ dmnorm(zero_%s[], Om_%s[,]) }", U, nm, q, nm, nm),
      if (tp$type == "huangwand") c(sprintf("  for (k in 1:%d) { b_%s[k] ~ dgamma(0.5, invA2_%s[k])", q, nm, nm),
                                    sprintf("    for (l in 1:%d) { R_%s[k, l] <- equals(k, l) * 2 * nu_%s * b_%s[k] } }", q, nm, nm, nm),
                                    sprintf("  Om_%s[1:%d, 1:%d] ~ dwish(R_%s[,], nu_%s + %d)", nm, q, q, nm, nm, q - 1))
      else sprintf("  Om_%s[1:%d, 1:%d] ~ dwish(R_%s[,], %d)", nm, q, q, nm, q + 1),
      sprintf("  T_%s[1:%d, 1:%d] <- inverse(Om_%s[,])", nm, q, q, nm))
  }
  c("model {", "  for (i in 1:N) {", lik, "  }",
    sprintf("  for (k in 1:%d) { gamma[k] ~ dnorm(0, %s) }", p, format(1 / pr$gamma_sd^2, scientific = TRUE)),
    if (fam == "normal") (if (identical(pr$sigma, "uniform")) c("  sigma ~ dunif(0, sdmax)", "  prec_e <- 1 / (sigma * sigma)", "  s2 <- sigma * sigma")
                          else if (identical(pr$sigma, "uniform_var")) c("  s2 ~ dunif(0, sdmax * sdmax)", "  prec_e <- 1 / s2")
                          else c(sprintf("  prec_e ~ dgamma(%g, %g)", pr$sigma[1], pr$sigma[2]), "  s2 <- 1 / prec_e")),
    re("u2", q2, "J", tp2), if (three) re("u3", q3, "K", tp3), "}")
}

.run_jags <- function(spec, d, st, pr, ps) {
  if (!requireNamespace("rjags", quietly = TRUE))
    stop("engine = \"jags\" needs JAGS (https://mcmc-jags.sourceforge.io/) and the R package rjags (install.packages(\"rjags\"))")
  fam <- spec$settings$family; q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); p <- ncol(d$X); three <- !is.null(d$g3) && q3 > 0
  off <- if (fam == "poisson") .offset(spec, d$b) else NULL; has_off <- !is.null(off) && any(off != 0)
  tp2 <- if (q2) .tau_prior(pr, q2, d$Z2, d$y, fam); tp3 <- if (three) .tau_prior(pr, q3, d$Z3, d$y, fam)
  code <- .jags_code(fam, p, q2, q3, three, has_off, pr, tp2, tp3)
  dat <- list(y = d$y, X = d$X, N = length(d$y), sdmax = 100 * stats::sd(d$y) + 100)
  addre <- function(dat, nm, q, tp, S) {
    if (tp$type %in% c("uniform", "uniform_var")) return(dat)
    if (q > 1 || tp$type != "huangwand") dat[[paste0("zero_", nm)]] <- rep(0, q)
    if (tp$type == "huangwand") { dat[[paste0("nu_", nm)]] <- tp$nu; dat[[paste0("invA2_", nm)]] <- 1 / tp$A^2 } else dat[[paste0("R_", nm)]] <- S
    dat }
  if (q2) { dat$Z2 <- d$Z2; dat$g2 <- d$g2; dat$J <- d$J; dat <- addre(dat, "u2", q2, tp2, ps$S2) }
  if (three) { dat$Z3 <- d$Z3; dat$g3 <- d$g3; dat$K <- d$K; dat <- addre(dat, "u3", q3, tp3, ps$S3) }
  if (fam == "binomial") dat$nt <- .trials(spec, d$b)
  if (has_off) dat$off <- off
  if (fam != "normal") dat$sdmax <- 100
  if (!any(grepl("sdmax", code))) dat$sdmax <- NULL
  # JAGS's glm module updates the fixed and random effects as one block (Holmes & Held,
  # 2006, for logistic models; auxiliary mixtures for Poisson ones); without it JAGS
  # updates every coefficient on its own. options(hlmsteps.jags_glm = FALSE) leaves it out.
  if (isTRUE(getOption("hlmsteps.jags_glm", TRUE)) && !"glm" %in% rjags::list.modules()) rjags::load.module("glm", quiet = TRUE)
  inits <- lapply(seq_len(st$chains), function(ch) list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = st$seed + ch))
  m <- rjags::jags.model(textConnection(paste(code, collapse = "\n")), data = dat, inits = inits, n.chains = st$chains, quiet = TRUE)
  stats::update(m, st$warmup, progress.bar = "none")
  vars <- c("gamma", if (fam == "normal") "s2", if (q2) "T_u2", if (three) "T_u3")
  sm <- rjags::coda.samples(m, c(vars, if (q2) "u2", if (three) "u3"), n.iter = st$iter, thin = st$thin, progress.bar = "none")
  # reorder columns as gamma, s2, T2 (lower triangle), T3 (lower triangle)
  lt <- function(nm, q) { ij <- which(lower.tri(diag(q), TRUE), arr.ind = TRUE); sprintf("%s[%d,%d]", nm, ij[, 1], ij[, 2]) }
  cols <- c(sprintf("gamma[%d]", seq_len(p)), if (fam == "normal") "s2", if (q2) lt("T_u2", q2), if (three) lt("T_u3", q3))
  cn <- colnames(as.matrix(sm[[1]]))
  for (nm in c("T_u2", "T_u3")) if (nm %in% cn) cols[cols == paste0(nm, "[1,1]")] <- nm   # a 1 x 1 node has no index
  miss <- setdiff(cols, cn)
  if (length(miss)) stop("JAGS output lacks ", paste(miss, collapse = ", "), "; it has ", paste(cn, collapse = ", "))
  # random effects, in the native sampler's order (effect a, unit j at (a - 1) U + j)
  ucols <- c(if (q2) sprintf("u2[%d,%d]", rep(seq_len(d$J), q2), rep(seq_len(q2), each = d$J)),
             if (three) sprintf("u3[%d,%d]", rep(seq_len(d$K), q3), rep(seq_len(q3), each = d$K)))
  nk <- nrow(as.matrix(sm[[1]])); every <- max(1L, ceiling(nk * st$chains / max(1, st$keep_u)))
  list(draws = lapply(sm, function(z) as.matrix(z)[, cols, drop = FALSE]),
       u = lapply(sm, function(z) { z <- as.matrix(z); z[if (every <= nrow(z)) seq(every, nrow(z), by = every) else integer(0), ucols, drop = FALSE] }),
       u_every = every, code = code)
}

# Convergence diagnostics of Vehtari, Gelman, Simpson, Carpenter & Buerkner (2021): rank-normalized
# split R-hat (the larger of the bulk and the folded "tail" versions), bulk ESS (rank-normalized
# split chains) and tail ESS (the smaller ESS of the 5% and 95% quantile indicators). chs is a list
# of numeric vectors, one per chain. The multi-chain ESS uses the within-chain autocovariances,
# Geyer's initial monotone sequence and the antithetic correction, as in Stan and the posterior package.
.split_chains <- function(chs) {
  n <- min(lengths(chs)) %/% 2
  if (n < 2) return(NULL)
  do.call(cbind, lapply(chs, function(x) cbind(x[seq_len(n)], x[length(x) - n + seq_len(n)])))
}
.z_scale <- function(m) { r <- rank(m, ties.method = "average"); matrix(stats::qnorm((r - 3 / 8) / (length(m) + 1 / 4)), nrow(m)) }
.rhat_basic <- function(m) {
  n <- nrow(m); w <- mean(apply(m, 2, stats::var)); if (!is.finite(w) || w <= 0) return(NA_real_)
  b <- n * stats::var(colMeans(m)); sqrt((b / w + n - 1) / n)
}
.autocov <- function(x) {
  n <- length(x); m2 <- 2 * stats::nextn(n); yc <- c(x - mean(x), rep(0, m2 - n))
  tr <- stats::fft(yc); Re(stats::fft(Conj(tr) * tr, inverse = TRUE))[seq_len(n)] / (m2 * n)
}
.ess_m <- function(m) {
  nch <- ncol(m); n <- nrow(m); if (n < 4 || any(!is.finite(m))) return(NA_real_)
  if (all(apply(m, 2, function(v) max(v) - min(v)) == 0)) return(NA_real_)
  acov <- vapply(seq_len(nch), function(i) .autocov(m[, i]), numeric(n))
  if (n == 1) acov <- matrix(acov, 1)
  mean_var <- mean(acov[1, ]) * n / (n - 1); var_plus <- mean_var * (n - 1) / n
  if (nch > 1) var_plus <- var_plus + stats::var(colMeans(m))
  rho <- numeric(n); rho[1] <- 1; t <- 0
  re <- 1; ro <- 1 - (mean_var - mean(acov[2, ])) / var_plus; rho[2] <- ro
  while (t < n - 5 && is.finite(re + ro) && re + ro > 0) {
    t <- t + 2
    re <- 1 - (mean_var - mean(acov[t + 1, ])) / var_plus; ro <- 1 - (mean_var - mean(acov[t + 2, ])) / var_plus
    if (re + ro >= 0) { rho[t + 1] <- re; rho[t + 2] <- ro }
  }
  max_t <- t; if (re > 0) rho[max_t + 1] <- re
  t <- 0
  while (t <= max_t - 4) {
    t <- t + 2
    if (rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]) { rho[t + 1] <- (rho[t - 1] + rho[t]) / 2; rho[t + 2] <- rho[t + 1] }
  }
  s <- nch * n; tau <- -1 + 2 * sum(rho[seq_len(max_t)]) + rho[max_t + 1]
  s / max(tau, 1 / log10(s))
}
.rhat <- function(chs) {
  m <- .split_chains(chs); if (is.null(m)) return(NA_real_)
  if (diff(range(m)) == 0) return(NA_real_)
  max(.rhat_basic(.z_scale(m)), .rhat_basic(.z_scale(abs(m - stats::median(m)))))
}
.ess <- function(chs) { m <- .split_chains(chs); if (is.null(m)) return(NA_real_); .ess_m(.z_scale(m)) }
.ess_tail <- function(chs) {
  m <- .split_chains(chs); if (is.null(m)) return(NA_real_)
  qs <- stats::quantile(unlist(chs), c(0.05, 0.95), names = FALSE)
  min(.ess_m((m <= qs[1]) + 0), .ess_m((m >= qs[2]) + 0))
}

.run_bayes <- function(spec) {
  if (identical(spec$settings$bayes$missing, "model")) return(.run_bayes_missing(spec))
  st <- spec$settings$bayes; pr <- st$priors; d <- .bayes_design(spec)
  hm <- spec$settings$hmlm
  if (identical(hm$structure, "unrestricted")) { d$Z2 <- d$Z2[, 0, drop = FALSE]; d$S2 <- NULL }   # Delta takes the place of the level-2 random effects
  if (is.null(hm) && ncol(d$Z2) + ncol(d$Z3) == 0) stop("the model has no random effects")
  ps <- .prior_scale(spec, d, pr)
  fam <- spec$settings$family
  engine <- if (st$engine == "auto") (if (.use_rust()) "rust" else if (fam == "poisson") "jags" else "gibbs") else st$engine
  if (is.null(st$keep_u)) st$keep_u <- 1000
  t0 <- Sys.time()
  if (!is.null(hm)) engine <- if (st$engine == "gibbs" || (st$engine == "auto" && !.use_rust())) "gibbs" else "rust"
  res <- if (!is.null(hm)) (if (engine == "rust") .run_gibbs_hmlm_rs(spec, d, st, pr, ps) else .run_gibbs_hmlm(spec, d, st, pr, ps)) else if (engine == "gibbs") .run_gibbs(spec, d, st, pr, ps) else if (engine == "rust") .run_gibbs_rs(spec, d, st, pr, ps) else .run_jags(spec, d, st, pr, ps)
  draws <- res$draws; p <- ncol(d$X); q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); three <- !is.null(d$g3) && q3 > 0
  lab2 <- colnames(d$Z2); lab3 <- colnames(d$Z3)
  ltlab <- function(lab) { q <- length(lab); ij <- which(lower.tri(diag(q), TRUE), arr.ind = TRUE); paste0(lab[ij[, 1]], ",", lab[ij[, 2]]) }
  pfx <- if (isTRUE(d$crossed)) c("tau_row[", "tau_col[") else c("tau2[", "tau3[")
  nm <- c(colnames(d$X), if (!is.null(res$l1_names)) res$l1_names else if (fam == "normal") "sigma2", if (q2) paste0(pfx[1], ltlab(lab2), "]"), if (three) paste0(pfx[2], ltlab(lab3), "]"))
  draws <- lapply(draws, function(x) { colnames(x) <- nm; x })
  all <- do.call(rbind, draws)
  summ <- data.frame(parameter = nm, mean = colMeans(all), sd = apply(all, 2, stats::sd),
                     lower = apply(all, 2, stats::quantile, 0.025), median = apply(all, 2, stats::median), upper = apply(all, 2, stats::quantile, 0.975),
                     rhat = vapply(seq_along(nm), function(k) .rhat(lapply(draws, function(x) x[, k])), 1),
                     ess = vapply(seq_along(nm), function(k) .ess(lapply(draws, function(x) x[, k])), 1),
                     ess_tail = vapply(seq_along(nm), function(k) .ess_tail(lapply(draws, function(x) x[, k])), 1), row.names = NULL)
  fx <- summ[seq_len(p), ]
  # HLM-style labels: "For INTRCPT1 / SECTOR, gamma01"
  st_ <- d$b$st; G <- .greek(); nm1 <- function(z) ifelse(z == "INTRCPT", "INTRCPT1", z)
  fx$label <- if (isTRUE(d$crossed)) paste0(nm1(d$b$eqof), ", ", d$b$lab)
              else if (three) paste0(nm1(st_$l1), "/", ifelse(st_$l2 == "INTRCPT", "INTRCPT2", st_$l2), " ", ifelse(st_$l3 == "INTRCPT", "INTRCPT3", st_$l3), ", ", G$g, st_$label)
              else paste0(nm1(st_$l1), " / ", ifelse(st_$l2 == "INTRCPT", "INTRCPT2", st_$l2), ", ", G$g, st_$label)
  # posterior probability of the opposite sign (a Bayesian analogue of the one-sided p-value)
  fx$p_sign <- vapply(seq_len(p), function(k) { v <- all[, k]; min(mean(v > 0), mean(v < 0)) }, 1)
  mkT <- function(prefix, lab) { q <- length(lab); Tm <- matrix(0, q, q, dimnames = list(lab, lab)); r <- summ[startsWith(summ$parameter, prefix), ]
    ij <- which(lower.tri(Tm, TRUE), arr.ind = TRUE); Tm[ij] <- r$mean; Tm[ij[, 2:1, drop = FALSE]] <- r$mean; Tm }
  fit <- list(spec = spec, build = d$b, weighted_nonnormal = !is.null(d$wts), gamma = stats::setNames(fx$mean, colnames(d$X)), vcov = stats::cov(all[, seq_len(p), drop = FALSE]),
              sigma2 = if (fam == "normal" && any(summ$parameter == "sigma2")) summ$mean[summ$parameter == "sigma2"] else NA,
              tau2 = if (q2) mkT(pfx[1], lab2) else matrix(0, 0, 0), tau3 = if (three) mkT(pfx[2], lab3) else matrix(0, 0, 0),
              method = "Bayes", engine = engine, family = fam, n = length(d$y), J = d$J, K = if (three) d$K else NA,
              summary = summ, fixed = fx, draws = draws, priors = pr, prior_scale = ps[c("S2", "S3")], ml = ps$fit,
              settings = st, jags_code = res$code, seconds = as.numeric(Sys.time() - t0, units = "secs"),
              u_draws = res$u, u_every = res$u_every, rb = res$rb, accept = res$accept, lambda = res$lambda, design = d[c("X", "Z2", "Z3", "g2", "g3", "J", "K", "y")],
              trials = if (fam == "binomial") .trials(spec, d$b) else NULL, offset = if (fam == "poisson") .offset(spec, d$b) else NULL)
  fit$df <- if (isTRUE(d$crossed)) d$b$df else tryCatch(.fixed_df(c(fit, list(method = "ML"))), error = function(e) rep(NA, p))
  if (!is.null(hm)) {
    fit$hmlm <- list(structure = hm$structure, occasion_labels = res$occasion_labels, occ = res$occ, A = res$A, C = res$C)
    lab <- res$occasion_labels; Tn <- length(lab)
    if (hm$structure == "unrestricted") { Dm <- matrix(0, Tn, Tn, dimnames = list(lab, lab)); ij <- which(lower.tri(Dm, TRUE), arr.ind = TRUE)
      Dm[ij] <- summ$mean[startsWith(summ$parameter, "delta[")]; Dm[ij[, 2:1, drop = FALSE]] <- Dm[ij]; fit$delta <- Dm }
    if (hm$structure == "heterogeneous") fit$sigma2_t <- stats::setNames(summ$mean[startsWith(summ$parameter, "sigma2[")], lab)
    fit$df <- tryCatch(ps$fit$df, error = function(e) rep(NA, p))
    if (hm$structure %in% c("loglinear", "ar1")) fit$l1 <- stats::setNames(summ$mean[match(res$l1_names, summ$parameter)], res$l1_names)
  }
  if (isTRUE(d$crossed)) { fit$tau_prefix <- pfx; fit$crossed <- TRUE; fit$tau_row <- fit$tau2; fit$tau_col <- fit$tau3; fit$rows <- d$J; fit$cols <- if (three) d$K else 0 }
  class(fit) <- "hlm_bayes_fit"
  fit
}

#' @export
print.hlm_bayes_fit <- function(x, digits = 6, ...) {
  print(x$spec)
  st <- x$settings; pr <- x$priors
  cat(sprintf("\nMethod of estimation: Bayesian (MCMC, %s); %d chains x %d draws after %d warm-up%s; %.0f s\n",
              if (x$engine %in% c("gibbs", "rust")) paste0(if (x$family %in% c("bernoulli", "binomial")) "native blocked Gibbs sampler with Polya-Gamma augmentation" else if (x$family == "poisson") "native sampler, Metropolis-Hastings with IWLS proposals" else "native blocked Gibbs sampler", if (x$engine == "rust") " (whole sampler in Rust)") else "JAGS", st$chains, st$iter, st$warmup,
              if (st$thin > 1) paste0(", thinned by ", st$thin) else "", x$seconds))
  # (Dec 5: no sigma prior where the model has no sigma^2; the Huang-Wand d.f. and scale when chosen)
  nosig <- x$family != "normal" || (!is.null(x$hmlm) && x$hmlm$structure %in% c("unrestricted", "loglinear"))
  hwx <- c(if (!is.null(pr$hw_df)) sprintf("%g d.f.", pr$hw_df), if (!is.null(pr$hw_scale)) sprintf("scale %g", pr$hw_scale))
  hwt <- if (length(hwx)) sprintf("Huang-Wand (half-t SDs with %s)", paste(hwx, collapse = ", ")) else NULL
  cat(sprintf("Priors: fixed effects N(0, %g^2); %stau: %s\n", pr$gamma_sd,
              if (nosig) "" else paste0(if (identical(pr$sigma, "uniform")) "sigma uniform" else sprintf("sigma^2 inverse-gamma(%g, %g)", pr$sigma[1], pr$sigma[2]), "; "),
              switch(pr$tau, auto = paste0("uniform on the SD for a single random effect, ", .or(hwt, "Huang-Wand (half-t SDs; uniform correlations)"), " for several"),
                     huangwand = .or(hwt, "Huang-Wand (half-t SDs; uniform correlations with 2 d.f.)"), pr$tau)))
  if (!is.null(x$missing)) cat(sprintf("Missing data: drawn inside the sampler from a model for each incomplete variable (as in impute_smc()); missing values: %s\n",
                                        paste(sprintf("%s %d", names(x$missing$values), x$missing$values), collapse = ", ")))
  if (!is.null(x$build$weights)) cat("Sampling weights: HLM's weighted model (level-1 variance sigma^2 / w, random effects' covariance T / w; normalized weights)\n")
  if (isTRUE(x$weighted_nonnormal)) cat("Sampling weights: HLM's weighted model (each case's log-likelihood times its level-1 weight, random effects' covariance T / w; normalized weights), a pseudo-posterior\n")
  if (!is.null(x$hmlm)) cat(sprintf("Level-1 covariance structure (HMLM): %s%s\n", x$hmlm$structure,
                                    switch(x$hmlm$structure, unrestricted = sprintf("; Delta: %s", if (pr$tau == "huangwand") "Huang-Wand" else "inverse-Wishart(T + 1, diag of ML variances)"),
                                           heterogeneous = "; one level-1 variance per occasion",
                                           loglinear = sprintf("; log sigma_t^2 linear in the variance predictors, coefficients N(0, %g^2)", if (is.null(pr$alpha_sd)) 10 else pr$alpha_sd),
                                           ar1 = "; first-order autoregressive level-1 errors, rho uniform on (-1, 1)", "")))
  fx <- x$fixed
  cat("\nFinal estimation of fixed effects (posterior summaries):\n\n")
  cat(sprintf("  %-30s %12s %10s %22s %7s %8s %8s %9s\n", "Fixed Effect", "Post. mean", "Post. SD", "95% credible interval", "R-hat", "ESS", "Tail ESS", "P(sign)"))
  for (i in seq_len(nrow(fx))) cat(sprintf("  %s %12.6f %10.6f   (%9.4f, %9.4f) %7.3f %8.0f %8.0f %9.3f\n", format(fx$label[i], width = 30), fx$mean[i], fx$sd[i], fx$lower[i], fx$upper[i], fx$rhat[i], fx$ess[i], fx$ess_tail[i], fx$p_sign[i]))
  vc <- x$summary[-seq_len(nrow(fx)), ]
  if (nrow(vc)) {
    cat("\nFinal estimation of variance components (posterior summaries):\n\n")
    w <- max(34, nchar(vc$parameter))
    cat(sprintf("  %-*s %10s %10s %10s %22s %7s %8s %8s\n", w, "Parameter", "Mean", "Median", "SD", "95% credible interval", "R-hat", "ESS", "Tail ESS"))
    for (i in seq_len(nrow(vc))) cat(sprintf("  %-*s %10.5f %10.5f %10.5f   (%9.5f, %9.5f) %7.3f %8.0f %8.0f\n", w, vc$parameter[i], vc$mean[i], vc$median[i], vc$sd[i], vc$lower[i], vc$upper[i], vc$rhat[i], vc$ess[i], vc$ess_tail[i]))
  }
  if (!is.null(x$lambda)) {
    cat(sprintf("\nRandom effects: t-distributed with %g degrees of freedom (scale mixture; Seltzer, Wong & Bryk, 1996).\n", st$t_df))
    ids <- function(lev) { v <- .bayes_unit_ids(x, lev); if (is.null(v)) seq_along(x$lambda[[paste0("level", lev)]]) else v }
    for (lev in 2:3) { lm <- x$lambda[[paste0("level", lev)]]; if (is.null(lm)) next
      o <- order(lm)[seq_len(min(5, length(lm)))]
      cat(sprintf("%s units with the smallest posterior mean weights (lambda; 1 = typical, small = outlying): %s\n",
                  if (isTRUE(x$crossed)) c("Row", "Column")[lev - 1] else paste0("Level-", lev),
                  paste(sprintf("%s (%.2f)", ids(lev)[o], lm[o]), collapse = ", "))) }
  }
  cat("\nR-hat: rank-normalized split R-hat; ESS: bulk effective sample size; Tail ESS: for the 5% and 95% quantiles\n(Vehtari et al., 2021).\n")
  if (any(x$summary$rhat > 1.01, na.rm = TRUE) || any(pmin(x$summary$ess, x$summary$ess_tail) < 100 * st$chains, na.rm = TRUE))
    cat("Some R-hat values exceed 1.01 or some effective sample sizes are below 100 per chain: run longer chains (iter)\nbefore relying on these results.\n")
  cat("\nP(sign) is the posterior probability that the effect has the opposite sign to its posterior mean.\n")
  if (!is.null(x$ml)) cat("For comparison, the ML/PQL estimates are in $ml; the draws are in $draws (one matrix per chain).\n")
  invisible(x)
}

# IDs of the level-2 or level-3 units (rows or columns of a cross-classified model)
.bayes_unit_ids <- function(fit, lev) {
  b <- fit$build; sd_ <- fit$spec$data
  tryCatch(if (isTRUE(fit$crossed)) (if (lev == 2) b$row_ids else b$col_ids)
           else if (lev == 2) b$u2[[sd_$id2]] else b$u3[[sd_$id3]], error = function(e) NULL)
}

#' @export
coef.hlm_bayes_fit <- function(object, ...) object$gamma
