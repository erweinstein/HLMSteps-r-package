// The whole blocked Gibbs sampler in Rust (engine = "rust" in bayesian()): the same
// conditional draws as .run_gibbs() in R/bayes.R, in the same order, but each chain
// runs entirely here, on its own thread, with its own random number stream.
//
// One iteration, as in R:
//   1. logit models: Polya-Gamma weights w_i ~ PG(n_i, eta_i) (Polson, Scott & Windle, 2013);
//      linear models: w_i = 1 / sigma^2;
//   2. theta = (gamma, u2, u3) | rest ~ N(Q^-1 C' W y~, Q^-1), one sparse Cholesky (gibbs.rs);
//   3. linear models: sigma^2 | rest (inverse gamma, by the prior);
//   4. T2 and T3 | u (by the prior: uniform on the SD or on the variance, inverse-Wishart, or
//      Huang & Wand's (2013) hierarchical inverse-Wishart with its auxiliary a_k).
// Kept draws are returned once, at the end.
//
// Poisson models (Nov 19) replace steps 1-2 by one Metropolis-Hastings step for all of
// theta at once, with the iteratively reweighted least squares proposal of Gamerman
// (1997): the joint Gaussian of step 2 built from the working weights mu_i and working
// response at the current theta (one Newton step from it), accepted with the exact
// Poisson likelihood. Logit models get a scale move after each sweep (generalized Gibbs,
// Liu & Sabatti, 2000): (theta, T2, T3) -> (c theta, c^2 T2, c^2 T3), with log c drawn
// from its conditional given the observed data (the Polya-Gamma weights are redrawn at
// the start of the next sweep), which moves along the ridge between the size of the
// random-effect variances and the scale of every coefficient.

use crate::gibbs::GibbsState;
use crate::la::{chol_inverse, chol_lower};
use crate::pg;
use crate::rng::{rgamma, Rng, Xoshiro};
use rayon::prelude::*;

#[derive(Clone)]
pub enum TauPrior {
    Uniform,
    UniformVar,
    InvWishart(Vec<f64>), // scale S (q x q)
    HuangWand { nu: f64, a2: Vec<f64> }, // a2 = A_k^2
}

#[derive(Clone)]
pub enum SigmaPrior {
    Uniform,
    UniformVar,
    InvGamma(f64, f64),
}

#[derive(Clone, Copy, PartialEq)]
pub enum Family {
    Normal,
    Logit,
    Poisson,
}

pub struct Spec<'a> {
    pub fam: Family,
    pub off: &'a [f64], // Poisson offsets (empty otherwise)
    /// scale move (logit models)
    pub px: bool,
    pub y: &'a [f64],
    pub nt: &'a [i32],
    pub kap: &'a [f64],
    pub p: usize,
    pub q2: usize,
    pub j: usize,
    pub q3: usize,
    pub k: usize,
    pub sigma: SigmaPrior,
    pub tp2: Option<TauPrior>,
    pub tp3: Option<TauPrior>,
    pub warmup: usize,
    pub iter: usize,
    pub thin: usize,
    pub ukeep_every: usize,
    /// interweaving: 0 none, 1 the standard deviations only (asis_level), 2 the whole
    /// Cholesky factor of each level's covariance matrix (asis_chol)
    pub asis: u8,
    /// mean-preserving variance moves for random intercepts (logit and Poisson; see intercept_move)
    pub mean_move: bool,
    /// degrees of freedom of t-distributed random effects at levels 2 and 3 (0: normal);
    /// as scale mixtures, u_j | lambda_j ~ N(0, T / lambda_j), lambda_j ~ Gamma(nu/2, nu/2)
    /// (Seltzer, Wong & Bryk, 1996). Linear and logit models.
    pub nu2: f64,
    pub nu3: f64,
    pub z2: &'a [f64], // N x q2, column-major
    pub g2: &'a [usize], // level-2 unit of each case
    pub z3: &'a [f64],
    pub g3: &'a [usize],
    /// Poisson: likelihood-invariant shift moves between a fixed effect and one random
    /// coefficient of a level (gamma_f + c, u_{a,unit} - c v_unit)
    pub shifts: Vec<Shift>,
    /// Poisson, three levels: (a, b) pairs with Z2[, a] == Z3[, b], and each level-2 unit's level-3 unit
    pub rr: Vec<(usize, usize)>,
    pub j2k: &'a [usize],
    /// sampling weights (HLM's weighted model, Dec 2, 2026): each case's log-likelihood times its
    /// normalized level-1 weight w1 (empty: none), and each level-2 and level-3 unit's random
    /// effects u ~ N(0, T / w) (lw2, lw3; empty: none), as the PQL fit treats them. With level-1
    /// weights, logit models are sampled as Poisson ones are (Metropolis-Hastings with IWLS
    /// proposals, exact likelihood), since the Polya-Gamma draw needs whole numbers of trials.
    pub w1: &'a [f64],
    pub lw2: &'a [f64],
    pub lw3: &'a [f64],
}

/// a case's sampling weight (1 without weights)
#[inline]
fn cw(sp: &Spec, i: usize) -> f64 {
    if sp.w1.is_empty() {
        1.0
    } else {
        sp.w1[i]
    }
}

/// log-likelihood, mean (E y) and information (Var y) of a case at linear predictor e
/// (offset included), for the Metropolis-Hastings path
#[inline]
fn glm_terms(fam: Family, y: f64, n: f64, e: f64) -> (f64, f64, f64) {
    match fam {
        Family::Poisson => {
            let mu = e.exp();
            (y * e - mu, mu, mu)
        }
        _ => {
            let p = 1.0 / (1.0 + (-e).exp());
            (y * e - n * softplus(e), n * p, n * p * (1.0 - p))
        }
    }
}

pub struct Shift {
    pub f: usize,
    pub level: usize, // 2 or 3
    pub a: usize,
    pub v: Vec<f64>, // one value per unit of that level
}

pub struct Init {
    pub seed: u64,
    pub s2: f64,
    pub t2: Vec<f64>,
    pub t3: Vec<f64>,
    pub a2: Vec<f64>,
    pub a3: Vec<f64>,
    pub eta: Vec<f64>,
    /// Poisson: starting fixed effects (theta's first p entries)
    pub theta0: Vec<f64>,
}

pub struct ChainOut {
    pub keep: Vec<f64>, // nkeep x ncol, row-major (one kept draw per row)
    pub nkeep: usize,
    pub ncol: usize,
    pub ukeep: Vec<f64>, // nu x (q2 J + q3 K), row-major
    pub nu: usize,
    pub seconds: f64,
    /// Poisson: acceptance rates after warm-up of the joint step (NaN if it was switched
    /// off), the fixed-effects block, the level-2 units and the level-3 units
    pub accept: Vec<f64>,
    /// t random effects: each unit's posterior mean lambda over the kept iterations
    /// (level-2 units, then level-3 units); small values mark outlying units
    pub lam: Vec<f64>,
    /// at each kept iteration, the fixed effects' conditional posterior means and variances
    /// given the weights and variance components (GibbsState::fixed_moments), nkeep x p(p+3)/2
    /// row-major (means, then variances); empty for the Metropolis-Hastings path
    pub rb: Vec<f64>,
}

/// W ~ Wishart(df, S^-1), returned as W^-1 (an inverse-Wishart(df, S) draw), by Bartlett's decomposition
pub(crate) fn riwish<R: Rng>(df: f64, s: &[f64], q: usize, rng: &mut R) -> Result<Vec<f64>, String> {
    let ls = chol_lower(s, q).ok_or("an inverse-Wishart scale is not positive definite")?;
    let sinv = chol_inverse(&ls, q);
    let l = chol_lower(&sinv, q).ok_or("an inverse-Wishart scale is not positive definite")?;
    let mut a = vec![0.0; q * q];
    for i in 0..q {
        a[i + i * q] = (2.0 * rgamma((df - i as f64) / 2.0, 1.0, rng)).sqrt();
        for jj in 0..i {
            a[i + jj * q] = rng.norm();
        }
    }
    // B = L A (lower), W = B B'
    let mut b = vec![0.0; q * q];
    for c in 0..q {
        for r in c..q {
            b[r + c * q] = (c..=r).map(|t| l[r + t * q] * a[t + c * q]).sum();
        }
    }
    let mut w = vec![0.0; q * q];
    for c in 0..q {
        for r in 0..q {
            w[r + c * q] = (0..q).map(|t| b[r + t * q] * b[c + t * q]).sum();
        }
    }
    let lw = chol_lower(&w, q).ok_or("a Wishart draw is not positive definite")?;
    Ok(chol_inverse(&lw, q))
}

/// U'U for the q random effects of `units` units, stored at off + a * units + u
fn cross_u(th: &[f64], off: usize, q: usize, units: usize) -> Vec<f64> {
    let mut m = vec![0.0; q * q];
    for a in 0..q {
        for b in 0..=a {
            let s: f64 = (0..units).map(|u| th[off + a * units + u] * th[off + b * units + u]).sum();
            m[a + b * q] = s;
            m[b + a * q] = s;
        }
    }
    m
}

/// sum over units of lambda_u u_u u_u' (lambda = 1 when lam is empty)
fn cross_u_w(th: &[f64], off: usize, q: usize, units: usize, lam: &[f64]) -> Vec<f64> {
    if lam.is_empty() {
        return cross_u(th, off, q, units);
    }
    let mut m = vec![0.0; q * q];
    for a in 0..q {
        for b in 0..=a {
            let s: f64 = (0..units).map(|u| lam[u] * th[off + a * units + u] * th[off + b * units + u]).sum();
            m[a + b * q] = s;
            m[b + a * q] = s;
        }
    }
    m
}

/// lambda_u | u_u, T ~ Gamma((nu + q) / 2, rate (nu + u' T^-1 u) / 2) for each unit
fn draw_lambda<R: Rng>(lam: &mut [f64], nu: f64, th: &[f64], off: usize, q: usize, units: usize, ti: &[f64], rng: &mut R) {
    for u in 0..units {
        let mut qf = 0.0;
        for a in 0..q {
            for b in 0..q {
                qf += th[off + a * units + u] * ti[a + b * q] * th[off + b * units + u];
            }
        }
        lam[u] = rgamma((nu + q as f64) / 2.0, (nu + qf) / 2.0, rng);
    }
}

pub(crate) fn draw_tau<R: Rng>(tp: &TauPrior, uu: &[f64], q: usize, units: usize, aux: &[f64], rng: &mut R) -> Result<Vec<f64>, String> {
    let nu_ = units as f64;
    match tp {
        TauPrior::Uniform => Ok(vec![1.0 / rgamma((nu_ - 1.0) / 2.0, uu[0] / 2.0, rng)]),
        TauPrior::UniformVar => Ok(vec![1.0 / rgamma((nu_ - 2.0) / 2.0, uu[0] / 2.0, rng)]),
        TauPrior::InvWishart(s) => {
            let sc: Vec<f64> = s.iter().zip(uu).map(|(a, b)| a + b).collect();
            riwish(q as f64 + 1.0 + nu_, &sc, q, rng)
        }
        TauPrior::HuangWand { nu, .. } => {
            let mut sc = uu.to_vec();
            for a in 0..q {
                sc[a + a * q] += 2.0 * nu / aux[a];
            }
            riwish(nu + q as f64 - 1.0 + nu_, &sc, q, rng)
        }
    }
}

pub(crate) fn draw_aux<R: Rng>(tp: &TauPrior, t: &[f64], q: usize, rng: &mut R) -> Result<Vec<f64>, String> {
    if let TauPrior::HuangWand { nu, a2 } = tp {
        let ti = chol_inverse(&chol_lower(t, q).ok_or("a tau draw is not positive definite")?, q);
        Ok((0..q).map(|a| 1.0 / rgamma((nu + q as f64) / 2.0, nu * ti[a + a * q] + 1.0 / a2[a], rng)).collect())
    } else {
        Ok(Vec::new())
    }
}

fn lower(t: &[f64], q: usize, out: &mut Vec<f64>) {
    for b in 0..q {
        for a in b..q {
            out.push(t[a + b * q]);
        }
    }
}


/// log density of the prior on T (up to a constant), T = D R D with D = diag(d)
fn log_prior_tau(tp: &TauPrior, d: &[f64], rinv: &[f64], ldr: f64, q: usize, aux: &[f64]) -> f64 {
    let ld: f64 = d.iter().map(|v| v.ln()).sum();
    let iw = |df: f64, s: &dyn Fn(usize, usize) -> f64| -> f64 {
        let mut tr = 0.0;
        for a in 0..q {
            for b in 0..q {
                let sab = s(a, b);
                if sab != 0.0 {
                    tr += sab * rinv[a + b * q] / (d[a] * d[b]);
                }
            }
        }
        -(df + q as f64 + 1.0) / 2.0 * (2.0 * ld + ldr) - 0.5 * tr
    };
    match tp {
        TauPrior::Uniform => -ld,      // flat on the SD: p(tau) ~ tau^-1/2
        TauPrior::UniformVar => 0.0,   // flat on the variance
        TauPrior::InvWishart(sc) => iw(q as f64 + 1.0, &|a, b| sc[a + b * q]),
        TauPrior::HuangWand { nu, .. } => iw(nu + q as f64 - 1.0, &|a, b| if a == b { 2.0 * nu / aux[a] } else { 0.0 }),
    }
}

/// univariate slice sampler (Neal, 2003) with stepping out, on x = log d
fn slice<R: Rng, F: Fn(f64) -> f64>(x0: f64, f: F, w: f64, rng: &mut R) -> f64 {
    let fx0 = f(x0);
    if !fx0.is_finite() {
        return x0;
    }
    let lev = fx0 - rng.exp();
    let mut l = x0 - w * rng.unif();
    let mut r = l + w;
    let mut k = 0;
    while f(l) > lev && k < 100 {
        l -= w;
        k += 1;
    }
    k = 0;
    while f(r) > lev && k < 100 {
        r += w;
        k += 1;
    }
    for _ in 0..200 {
        let x = l + (r - l) * rng.unif();
        if f(x) > lev {
            return x;
        }
        if x < x0 {
            l = x;
        } else {
            r = x;
        }
    }
    x0
}

/// One Metropolis-Hastings update of a scalar s (current value 0) with a Newton (Laplace)
/// proposal: s' ~ N(-g/H, -1/H) from the value, gradient and second derivative (f, g, H) of
/// the log target at 0, accepted against the reverse proposal built at s'. Two evaluations
/// of vgh per update, where slice sampling takes about seven; falls back to slice sampling
/// (with width w) when the target isn't locally concave at 0. Returns the new s.
fn newton_mh_1d<R: Rng, F: Fn(f64) -> (f64, f64, f64)>(vgh: F, w: f64, rng: &mut R) -> f64 {
    let (f0, g0, h0) = vgh(0.0);
    if f0.is_finite() && g0.is_finite() && h0 < -1e-12 {
        let (m0, v0) = (-g0 / h0, -1.0 / h0);
        let s1 = m0 + v0.sqrt() * rng.norm();
        let (f1, g1, h1) = vgh(s1);
        if f1.is_finite() && g1.is_finite() && h1 < -1e-12 {
            let (m1, v1) = (s1 - g1 / h1, -1.0 / h1);
            let lq = |x: f64, m: f64, v: f64| -0.5 * (x - m) * (x - m) / v - 0.5 * v.ln();
            let la = f1 - f0 + lq(0.0, m1, v1) - lq(s1, m0, v0);
            return if rng.unif().ln() < la { s1 } else { 0.0 };
        }
        return 0.0;
    }
    slice(0.0, |s| vgh(s).0, w, rng)
}

/// Ancillarity-sufficiency interweaving for one level (Yu & Meng, 2011): with
/// u_j = D eta_j, T = D R D (D = diag of the SDs, R the correlations), eta is
/// a priori independent of D given R, so D | eta, R, rest is a valid Gibbs step in
/// the non-centred parameterization. The likelihood (Gaussian given the weights w
/// and working response yt) is quadratic in D; each d_k is drawn by slice sampling
/// on log d_k. Updates T, the level's random effects in theta, and eta = C theta.
#[allow(clippy::too_many_arguments)]
fn asis_level<R: Rng>(tp: &TauPrior, t: &mut [f64], aux: &[f64], th: &mut [f64], off: usize, q: usize, units: usize,
                      z: &[f64], g: &[usize], w: &[f64], yt: &[f64], eta: &mut [f64], rng: &mut R) -> Result<(), String> {
    let n = w.len();
    let mut d: Vec<f64> = (0..q).map(|a| t[a + a * q].sqrt()).collect();
    if d.iter().any(|v| !(*v > 0.0) || !v.is_finite()) {
        return Ok(());
    }
    let mut rr = vec![0.0; q * q];
    for a in 0..q {
        for b in 0..q {
            rr[a + b * q] = t[a + b * q] / (d[a] * d[b]);
        }
    }
    let lr = match chol_lower(&rr, q) {
        Some(l) => l,
        None => return Ok(()),
    };
    let ldr: f64 = 2.0 * (0..q).map(|a| lr[a + a * q].ln()).sum::<f64>();
    let rinv = chol_inverse(&lr, q);
    // eta_j = D^-1 u_j; this level's contribution to each case, b_ik = z_ik eta_{j,k}
    let mut et = vec![0.0; q * units];
    for a in 0..q {
        for u in 0..units {
            et[a * units + u] = th[off + a * units + u] / d[a];
        }
    }
    let mut gm = vec![0.0; q * q];
    let mut c = vec![0.0; q];
    let mut b = vec![0.0; q];
    for i in 0..n {
        let u = g[i];
        let mut contrib = 0.0;
        for a in 0..q {
            b[a] = z[i + a * n] * et[a * units + u];
            contrib += d[a] * b[a];
        }
        let ri = yt[i] - (eta[i] - contrib);
        for a in 0..q {
            c[a] += w[i] * b[a] * ri;
            for bb in 0..q {
                gm[a + bb * q] += w[i] * b[a] * b[bb];
            }
        }
    }
    let dold = d.clone();
    for kk in 0..q {
        let f = |x: f64| -> f64 {
            let mut dd = d.clone();
            dd[kk] = x.exp();
            let mut quad = 0.0;
            let mut lin = 0.0;
            for a in 0..q {
                lin += c[a] * dd[a];
                for bb in 0..q {
                    quad += dd[a] * gm[a + bb * q] * dd[bb];
                }
            }
            log_prior_tau(tp, &dd, &rinv, ldr, q, aux) + q as f64 * x - 0.5 * quad + lin + x
        };
        d[kk] = slice(d[kk].ln(), f, 1.0, rng).exp();
    }
    // back to the centred parameterization
    for a in 0..q {
        for bb in 0..q {
            t[a + bb * q] = d[a] * rr[a + bb * q] * d[bb];
        }
        for u in 0..units {
            th[off + a * units + u] = d[a] * et[a * units + u];
        }
    }
    for i in 0..n {
        let u = g[i];
        let mut delta = 0.0;
        for a in 0..q {
            delta += z[i + a * n] * et[a * units + u] * (d[a] - dold[a]);
        }
        eta[i] += delta;
    }
    Ok(())
}

/// stable log(1 + e^x)
#[inline]
fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

/// log-likelihood of case i at linear predictor e (offset included), up to a constant
#[inline]
fn loglik_case(fam: Family, y: f64, n: f64, e: f64) -> f64 {
    match fam {
        Family::Logit => y * e - n * softplus(e),
        Family::Poisson => y * e - e.exp(),
        Family::Normal => 0.0,
    }
}

/// D, R^-1 and log|R| of one level's T (None if T is not positive definite)
fn split_tau(t: &[f64], q: usize) -> Option<(Vec<f64>, Vec<f64>, f64)> {
    let d: Vec<f64> = (0..q).map(|a| t[a + a * q].sqrt()).collect();
    if d.iter().any(|v| !(*v > 0.0) || !v.is_finite()) {
        return None;
    }
    let mut rr = vec![0.0; q * q];
    for a in 0..q {
        for b in 0..q {
            rr[a + b * q] = t[a + b * q] / (d[a] * d[b]);
        }
    }
    let lr = chol_lower(&rr, q)?;
    let ldr: f64 = 2.0 * (0..q).map(|a| lr[a + a * q].ln()).sum::<f64>();
    Some((d, chol_inverse(&lr, q), ldr))
}

/// Scale move for logit models (generalized Gibbs, Liu & Sabatti, 2000): with the group
/// acting as (theta, T2, T3) -> (c theta, c^2 T2, c^2 T3), s = log c is drawn by slice
/// sampling from pi(c x) |J_c|, where pi is the posterior with the Polya-Gamma weights
/// integrated out and |J_c| = c^(m + q2(q2+1) + q3(q3+1)). The random effects' Gaussian
/// densities are invariant up to |c^2 T|^(-J/2), which cancels against their part of the
/// Jacobian, so the target in s involves the likelihood, the fixed effects' prior and the
/// priors on T2 and T3.
#[allow(clippy::too_many_arguments)]
fn scale_move<R: Rng>(st: &GibbsState, sp: &Spec, th: &mut [f64], eta: &mut [f64], t2: &mut [f64], t3: &mut [f64],
                      a2: &[f64], a3: &[f64], rng: &mut R) {
    let (p, q2, q3) = (sp.p, sp.q2, sp.q3);
    let lv2 = if q2 > 0 { split_tau(t2, q2) } else { None };
    let lv3 = if q3 > 0 { split_tau(t3, q3) } else { None };
    if (q2 > 0 && lv2.is_none()) || (q3 > 0 && lv3.is_none()) {
        return;
    }
    let gg: f64 = (0..p).map(|i| st.prec()[i] * th[i] * th[i]).sum();
    let jac = (p + q2 * (q2 + 1) + q3 * (q3 + 1)) as f64;
    let n = eta.len();
    // the prior part of the target in s (cheap: O(q^2))
    let prior = |s: f64| -> f64 {
        let c = s.exp();
        let mut lp = -0.5 * c * c * gg + jac * s;
        if let (Some(tp), Some((d, ri, ld))) = (&sp.tp2, &lv2) {
            let dd: Vec<f64> = d.iter().map(|v| v * c).collect();
            lp += log_prior_tau(tp, &dd, ri, *ld, q2, a2);
        }
        if let (Some(tp), Some((d, ri, ld))) = (&sp.tp3, &lv3) {
            let dd: Vec<f64> = d.iter().map(|v| v * c).collect();
            lp += log_prior_tau(tp, &dd, ri, *ld, q3, a3);
        }
        lp
    };
    // value, first and second derivatives of the whole target at s, in one pass over the cases:
    // with e_i = c eta_i, d/ds sum l_i = sum (y_i - n_i mu_i) e_i and
    // d2/ds2 = sum (y_i - n_i mu_i) e_i - n_i mu_i (1 - mu_i) e_i^2; the prior's by central differences
    let vgh = |s: f64| -> (f64, f64, f64) {
        let c = s.exp();
        let (mut v, mut g1, mut g2) = (0.0, 0.0, 0.0);
        for i in 0..n {
            let e = c * eta[i];
            let (y, nn, wi) = (sp.y[i], sp.nt[i] as f64, cw(sp, i));
            let mu = 1.0 / (1.0 + (-e).exp());
            v += wi * (y * e - nn * softplus(e));
            let r = wi * (y - nn * mu) * e;
            g1 += r;
            g2 += r - wi * nn * mu * (1.0 - mu) * e * e;
        }
        let h = 1e-4;
        let (p0, pp, pm) = (prior(s), prior(s + h), prior(s - h));
        (v + p0, g1 + (pp - pm) / (2.0 * h), g2 + (pp - 2.0 * p0 + pm) / (h * h))
    };
    // Metropolis-Hastings with a Newton (Laplace) proposal (newton_mh_1d): two passes over the
    // data per sweep, where slice sampling took about seven
    let s = newton_mh_1d(vgh, 0.1, rng);
    if s == 0.0 || !s.is_finite() {
        return;
    }
    let c = s.exp();
    th.iter_mut().for_each(|v| *v *= c);
    eta.iter_mut().for_each(|v| *v *= c);
    t2.iter_mut().for_each(|v| *v *= c * c);
    t3.iter_mut().for_each(|v| *v *= c * c);
}

/// Mean-preserving variance move for random intercepts (logit and Poisson models). With few
/// events a random intercept's SD d and the fixed intercept gamma are tied along the curve
/// gamma + d^2 / 2 = const (for a log link, exp(gamma + d^2/2) is the marginal rate), which
/// a sampler moves along slowly. The group of maps phi_t: (log d, gamma) -> (log d + t,
/// gamma + d^2 (1 - e^(2t)) / 2), with eta = D^-1 u held fixed, has unit Jacobian, so
/// drawing t from pi(phi_t(x)) is a generalized Gibbs step (Liu & Sabatti, 2000). In the
/// (log d, gamma, eta) coordinates the density has the factor d^(q + 1) (from T = D R D
/// and the log scale). The target uses the exact likelihood, so (as for the scale move) the
/// step comes at the end of a sweep, before the Polya-Gamma weights are redrawn.
/// Applies to each pair (fixed effect f, random coefficient a of a level) whose columns are
/// equal, i.e. a shift with v = 1 for every unit.
#[allow(clippy::too_many_arguments)]
fn intercept_move<R: Rng>(st: &GibbsState, sp: &Spec, sh: &Shift, th: &mut [f64], eta: &mut [f64], t: &mut [f64], aux: &[f64],
                          rng: &mut R) {
    let (q, units, z, g, off, tp) = if sh.level == 2 {
        (sp.q2, sp.j, sp.z2, sp.g2, sp.p, sp.tp2.as_ref())
    } else {
        (sp.q3, sp.k, sp.z3, sp.g3, sp.p + sp.q2 * sp.j, sp.tp3.as_ref())
    };
    let tp = match tp {
        Some(v) => v,
        None => return,
    };
    let (d, rinv, ldr) = match split_tau(t, q) {
        Some(v) => v,
        None => return,
    };
    let (a, f) = (sh.a, sh.f);
    let n = eta.len();
    let da2 = d[a] * d[a];
    let prec = st.prec()[f];
    let gf = th[f];
    // b_i = z_ia u_a(j_i): this coefficient's part of eta_i
    let b: Vec<f64> = (0..n).map(|i| z[i + a * n] * th[off + a * units + g[i]]).collect();
    let offs = |i: usize| if sp.off.is_empty() { 0.0 } else { sp.off[i] };
    let prior = |tt: f64| -> f64 {
        let c = tt.exp();
        let mut dd = d.clone();
        dd[a] *= c;
        let gn = gf + da2 * (1.0 - c * c) / 2.0;
        -0.5 * prec * gn * gn + log_prior_tau(tp, &dd, &rinv, ldr, q, aux) + (q as f64 + 1.0) * tt
    };
    // value and first two derivatives in t: e_i(t) = eta_i + (c - 1) b_i + delta(t) z_ia, with
    // e' = c b_i - da2 c^2 z_ia and e'' = c b_i - 2 da2 c^2 z_ia; the prior's by central differences
    let vgh = |tt: f64| -> (f64, f64, f64) {
        let c = tt.exp();
        let delta = da2 * (1.0 - c * c) / 2.0;
        let (mut v, mut g1, mut g2) = (0.0, 0.0, 0.0);
        for i in 0..n {
            let zi = z[i + a * n];
            let e = eta[i] + (c - 1.0) * b[i] + delta * zi + offs(i);
            let (e1, e2) = (c * b[i] - da2 * c * c * zi, c * b[i] - 2.0 * da2 * c * c * zi);
            let (y, nn) = (sp.y[i], sp.nt[i] as f64);
            let (mu, vmu) = match sp.fam {
                Family::Poisson => {
                    let m = e.exp();
                    (m, m)
                }
                _ => {
                    let m = 1.0 / (1.0 + (-e).exp());
                    (nn * m, nn * m * (1.0 - m))
                }
            };
            let wi = cw(sp, i);
            v += wi * loglik_case(sp.fam, y, nn, e);
            g1 += wi * (y - mu) * e1;
            g2 += wi * ((y - mu) * e2 - vmu * e1 * e1);
        }
        let h = 1e-4;
        let (p0, pp, pm) = (prior(tt), prior(tt + h), prior(tt - h));
        (v + p0, g1 + (pp - pm) / (2.0 * h), g2 + (pp - 2.0 * p0 + pm) / (h * h))
    };
    let tt = newton_mh_1d(vgh, 0.5, rng);
    if tt == 0.0 || !tt.is_finite() {
        return;
    }
    let c = tt.exp();
    let delta = da2 * (1.0 - c * c) / 2.0;
    for i in 0..n {
        eta[i] += (c - 1.0) * b[i] + delta * z[i + a * n];
    }
    th[f] += delta;
    for u in 0..units {
        th[off + a * units + u] *= c;
    }
    for r in 0..q {
        if r != a {
            t[a + r * q] *= c;
            t[r + a * q] *= c;
        }
    }
    t[a + a * q] *= c * c;
}

/// Non-centred redraw of one level's SDs with the exact likelihood (Poisson models):
/// as asis_level, but the target of each log d_k uses the Poisson log-likelihood itself.
#[allow(clippy::too_many_arguments)]
fn asis_level_exact<R: Rng>(tp: &TauPrior, sp: &Spec, t: &mut [f64], aux: &[f64], th: &mut [f64], off: usize, q: usize, units: usize,
                            z: &[f64], g: &[usize], eta: &mut [f64], rng: &mut R) {
    let n = eta.len();
    let (mut d, rinv, ldr) = match split_tau(t, q) {
        Some(v) => v,
        None => return,
    };
    let mut et = vec![0.0; q * units];
    for a in 0..q {
        for u in 0..units {
            et[a * units + u] = th[off + a * units + u] / d[a];
        }
    }
    // eta_i = rest_i + sum_a d_a b_ia
    let mut bmat = vec![0.0; n * q];
    let mut rest = vec![0.0; n];
    for i in 0..n {
        let u = g[i];
        let mut contrib = 0.0;
        for a in 0..q {
            let b = z[i + a * n] * et[a * units + u];
            bmat[i + a * n] = b;
            contrib += d[a] * b;
        }
        rest[i] = eta[i] - contrib + if sp.off.is_empty() { 0.0 } else { sp.off[i] };
    }
    let dold = d.clone();
    for kk in 0..q {
        let f = |x: f64| -> f64 {
            let mut dd = d.clone();
            dd[kk] = x.exp();
            let mut ll = 0.0;
            for i in 0..n {
                let mut e = rest[i];
                for a in 0..q {
                    e += dd[a] * bmat[i + a * n];
                }
                ll += cw(sp, i) * loglik_case(sp.fam, sp.y[i], sp.nt[i] as f64, e);
            }
            ll + log_prior_tau(tp, &dd, &rinv, ldr, q, aux) + q as f64 * x + x
        };
        d[kk] = slice(d[kk].ln(), f, 1.0, rng).exp();
    }
    for a in 0..q {
        for b in 0..q {
            t[a + b * q] = d[a] * t[a + b * q] / dold[a] * d[b] / dold[b];
        }
        for u in 0..units {
            th[off + a * units + u] = d[a] * et[a * units + u];
        }
    }
    for i in 0..n {
        let mut delta = 0.0;
        for a in 0..q {
            delta += bmat[i + a * n] * (d[a] - dold[a]);
        }
        eta[i] += delta;
    }
}

/// log density (up to a constant) of the prior on T = L L', from its lower Cholesky factor L
fn log_prior_t_chol(tp: &TauPrior, l: &[f64], q: usize, aux: &[f64]) -> f64 {
    let logdet: f64 = 2.0 * (0..q).map(|k| l[k + k * q].ln()).sum::<f64>();
    let iw = |df: f64, s: &dyn Fn(usize, usize) -> f64| -> f64 {
        let ti = chol_inverse(l, q);
        let mut tr = 0.0;
        for a in 0..q {
            for b in 0..q {
                let sab = s(a, b);
                if sab != 0.0 {
                    tr += sab * ti[a + b * q];
                }
            }
        }
        -(df + q as f64 + 1.0) / 2.0 * logdet - 0.5 * tr
    };
    match tp {
        TauPrior::Uniform => -0.5 * logdet, // flat on the SD (one random effect)
        TauPrior::UniformVar => 0.0,
        TauPrior::InvWishart(sc) => iw(q as f64 + 1.0, &|a, b| sc[a + b * q]),
        TauPrior::HuangWand { nu, .. } => iw(nu + q as f64 - 1.0, &|a, b| if a == b { 2.0 * nu / aux[a] } else { 0.0 }),
    }
}

/// The likelihood seen by the Cholesky interweaving step: Gaussian given weights w and a
/// working response yt (linear models, and logit models given the Polya-Gamma weights),
/// or the exact Poisson likelihood
pub enum AsisLik<'b> {
    Gauss { w: &'b [f64], yt: &'b [f64] },
    Exact,
}

/// Ancillarity-sufficiency interweaving over the whole covariance matrix of one level
/// (Yu & Meng, 2011), in the parameterization u_j = L eta_j with T = L L' (L lower
/// triangular, positive diagonal) and eta_j ~ N(0, I) a priori, independent of L. Given
/// eta, each element of L is redrawn by slice sampling (Neal, 2003) from
///   p(L | eta, y) ~ p(y | u = L eta) p_T(L L') prod_k L_kk^(q - k)   (k = 0..q-1),
/// the last factor being the Jacobian of T -> L (up to 2^q); diagonal elements are
/// sampled on the log scale. Unlike the SD-only step (asis_level), this also moves the
/// correlations, which mix slowly in the centred sampler when a variance is near zero.
/// Updates T, the level's random effects in theta and eta = C theta.
#[allow(clippy::too_many_arguments)]
fn asis_chol<R: Rng>(tp: &TauPrior, sp: &Spec, lik: &AsisLik, t: &mut [f64], aux: &[f64], th: &mut [f64], off: usize, q: usize,
                     units: usize, z: &[f64], g: &[usize], lam: &[f64], eta: &mut [f64], rng: &mut R) {
    // with t random effects (lam not empty), eta_j = sqrt(lambda_j) L^-1 u_j ~ N(0, I) is the
    // ancillary variable and u_j = L eta_j / sqrt(lambda_j)
    let sl = |u: usize| if lam.is_empty() { 1.0 } else { lam[u].sqrt() };
    let n = eta.len();
    let mut l = match chol_lower(t, q) {
        Some(v) => v,
        None => return,
    };
    if (0..q).any(|k| !(l[k + k * q] > 0.0) || !l[k + k * q].is_finite()) {
        return;
    }
    // eta_j = L^-1 u_j
    let mut et = vec![0.0; q * units];
    let mut tmp = vec![0.0; q];
    for u in 0..units {
        for a in 0..q {
            tmp[a] = th[off + a * units + u];
        }
        crate::la::fsolve(&l, q, &mut tmp);
        for a in 0..q {
            et[a * units + u] = tmp[a] * sl(u);
        }
    }
    // the lower-triangular entries (a >= c) and their features f_i(ac) = z_ia eta_{j,c}
    let pos: Vec<(usize, usize)> = (0..q).flat_map(|c| (c..q).map(move |a| (a, c))).collect();
    let m = pos.len();
    let mut fm = vec![0.0; n * m];
    let mut rest = vec![0.0; n];
    for i in 0..n {
        let u = g[i];
        let mut contrib = 0.0;
        for (k, &(a, c)) in pos.iter().enumerate() {
            let f = z[i + a * n] * et[c * units + u] / sl(u);
            fm[i + k * n] = f;
            contrib += l[a + c * q] * f;
        }
        rest[i] = eta[i] - contrib;
    }
    let lold = l.clone();
    // Gaussian case: sufficient statistics G = sum w f f', cvec = sum w f (yt - rest)
    let (gm, cv) = match lik {
        AsisLik::Gauss { w, yt } => {
            let mut gm = vec![0.0; m * m];
            let mut cv = vec![0.0; m];
            for i in 0..n {
                let r = yt[i] - rest[i];
                for k1 in 0..m {
                    let f1 = w[i] * fm[i + k1 * n];
                    if f1 == 0.0 {
                        continue;
                    }
                    cv[k1] += f1 * r;
                    for k2 in 0..m {
                        gm[k1 + k2 * m] += f1 * fm[i + k2 * n];
                    }
                }
            }
            (gm, cv)
        }
        AsisLik::Exact => (Vec::new(), Vec::new()),
    };
    let offs = |i: usize| if sp.off.is_empty() { 0.0 } else { sp.off[i] };
    let loglik = |lv: &[f64]| -> f64 {
        let vals: Vec<f64> = pos.iter().map(|&(a, c)| lv[a + c * q]).collect();
        match lik {
            AsisLik::Gauss { .. } => {
                let mut v = 0.0;
                for k1 in 0..m {
                    v += cv[k1] * vals[k1];
                    for k2 in 0..m {
                        v -= 0.5 * vals[k1] * gm[k1 + k2 * m] * vals[k2];
                    }
                }
                v
            }
            AsisLik::Exact => {
                let mut v = 0.0;
                for i in 0..n {
                    let mut e = rest[i] + offs(i);
                    for k in 0..m {
                        e += vals[k] * fm[i + k * n];
                    }
                    v += cw(sp, i) * loglik_case(sp.fam, sp.y[i], sp.nt[i] as f64, e);
                }
                v
            }
        }
    };
    let jac = |lv: &[f64]| -> f64 { (0..q).map(|k| (q - k) as f64 * lv[k + k * q].ln()).sum::<f64>() };
    for &(a, c) in &pos {
        let idx = a + c * q;
        if a == c {
            let f = |x: f64| -> f64 {
                let mut lv = l.clone();
                lv[idx] = x.exp();
                loglik(&lv) + log_prior_t_chol(tp, &lv, q, aux) + jac(&lv) + x
            };
            l[idx] = slice(l[idx].ln(), f, 1.0, rng).exp();
        } else {
            let f = |x: f64| -> f64 {
                let mut lv = l.clone();
                lv[idx] = x;
                loglik(&lv) + log_prior_t_chol(tp, &lv, q, aux) + jac(&lv)
            };
            let wdt = l[a + a * q].abs().max(1e-8);
            l[idx] = slice(l[idx], f, wdt, rng);
        }
    }
    if !l.iter().all(|v| v.is_finite()) {
        return;
    }
    // back to the centred parameterization: T = L L', u_j = L eta_j, eta updated
    for a in 0..q {
        for b in 0..q {
            t[a + b * q] = (0..=a.min(b)).map(|c| l[a + c * q] * l[b + c * q]).sum();
        }
    }
    for u in 0..units {
        for a in 0..q {
            th[off + a * units + u] = (0..=a).map(|c| l[a + c * q] * et[c * units + u]).sum::<f64>() / sl(u);
        }
    }
    for i in 0..n {
        let mut delta = 0.0;
        for (k, &(a, c)) in pos.iter().enumerate() {
            delta += (l[a + c * q] - lold[a + c * q]) * fm[i + k * n];
        }
        eta[i] += delta;
    }
}

/// log posterior of theta in a Poisson model (given T2, T3), up to a constant; eta = C theta
fn pois_logpost(st: &GibbsState, sp: &Spec, th: &[f64], eta: &[f64], t2i: &[f64], t3i: &[f64], lam2: &[f64], lam3: &[f64]) -> f64 {
    let mut ll = 0.0;
    for i in 0..eta.len() {
        let e = eta[i] + if sp.off.is_empty() { 0.0 } else { sp.off[i] };
        ll += cw(sp, i) * glm_terms(sp.fam, sp.y[i], sp.nt[i] as f64, e).0;
    }
    ll - 0.5 * st.prior_qform_lam(th, t2i, t3i, lam2, lam3)
}

/// IWLS weights and right-hand side at eta = C theta: w_i = Var y_i, wr_i = w_i eta_i + y_i - E y_i
/// (Poisson: mu_i; logit: n_i p_i (1 - p_i)), each times the case's sampling weight
fn pois_working(sp: &Spec, eta: &[f64], w: &mut [f64], wr: &mut [f64]) {
    for i in 0..eta.len() {
        let e = eta[i] + if sp.off.is_empty() { 0.0 } else { sp.off[i] };
        let (_, ey, v) = glm_terms(sp.fam, sp.y[i], sp.nt[i] as f64, e);
        if sp.w1.is_empty() {
            w[i] = v;
            wr[i] = v * eta[i] + sp.y[i] - ey;
        } else {
            let wi = sp.w1[i];
            w[i] = wi * v;
            wr[i] = wi * (v * eta[i] + sp.y[i] - ey);
        }
    }
}

/// One Metropolis-Hastings step for theta in a Poisson model (Gamerman, 1997). ws holds
/// the current theta and eta; ws2 is scratch. Returns whether the proposal was accepted.
#[allow(clippy::too_many_arguments)]
fn pois_step<R: Rng>(st: &GibbsState, sp: &Spec, ws: &mut crate::gibbs::Workspace, ws2: &mut crate::gibbs::Workspace,
                     w: &mut [f64], wr: &mut [f64], t2i: &[f64], t3i: &[f64], rng: &mut R) -> Result<bool, String> {
    let m = st.n_cols();
    // forward: proposal from the current point. A working weight that overflows (very large
    // counts) or a precision that isn't numerically positive definite makes the proposal
    // unusable: the step is then rejected rather than stopping the run.
    pois_working(sp, &ws.eta, w, wr);
    if !w.iter().all(|v| v.is_finite()) || st.factor(ws2, w, t2i, t3i).is_err() {
        return Ok(false);
    }
    let zz = match st.draw_from_factor(ws2, wr, t2i, t3i, rng) {
        Ok(v) => v,
        Err(_) => return Ok(false),
    };
    let ld_f = st.logdet(ws2);
    let mut eta_new = std::mem::take(&mut ws2.eta);
    st.lin(&ws2.theta, &mut eta_new);
    ws2.eta = eta_new;
    let lp_new = pois_logpost(st, sp, &ws2.theta, &ws2.eta, t2i, t3i, &ws.lam2, &ws.lam3);
    let lp_old = pois_logpost(st, sp, &ws.theta, &ws.eta, t2i, t3i, &ws.lam2, &ws.lam3);
    // reverse: the proposal built at the new point, evaluated at the current one
    pois_working(sp, &ws2.eta, w, wr);
    if !lp_new.is_finite() || !w.iter().all(|v| v.is_finite()) || st.factor(ws, w, t2i, t3i).is_err() {
        return Ok(false);
    }
    let mut mean = std::mem::take(&mut ws.mean);
    st.crossprod(wr, &mut mean);
    ws.mean = mean;
    st.solve(ws, crate::gibbs::Vec2::Mean);
    for a in 0..m {
        ws.tmp[a] = ws.theta[a] - ws.mean[a];
    }
    let qr = st.qform(ws, &ws.tmp);
    let ld_r = st.logdet(ws);
    let log_a = lp_new - lp_old + (0.5 * ld_r - 0.5 * qr) - (0.5 * ld_f - 0.5 * zz);
    if log_a.is_finite() && rng.unif().ln() < log_a {
        ws.theta.copy_from_slice(&ws2.theta);
        ws.eta.copy_from_slice(&ws2.eta);
        Ok(true)
    } else {
        Ok(false)
    }
}

/// cases of each unit (g = unit of each case): (ptr, idx)
fn unit_cases(g: &[usize], units: usize) -> (Vec<usize>, Vec<usize>) {
    let mut cnt = vec![0usize; units + 1];
    for &u in g {
        cnt[u + 1] += 1;
    }
    for u in 0..units {
        cnt[u + 1] += cnt[u];
    }
    let mut pos = cnt.clone();
    let mut idx = vec![0usize; g.len()];
    for (i, &u) in g.iter().enumerate() {
        idx[pos[u]] = i;
        pos[u] += 1;
    }
    (cnt, idx)
}

/// Buffers for the Poisson block updates, reused for every block in a sweep (Nov 22: the
/// update used to allocate about 14 vectors per unit per sweep)
#[derive(Default)]
struct BlockScratch {
    u: Vec<f64>,
    zero: Vec<f64>,
    g: Vec<f64>,
    h: Vec<f64>,
    gn: Vec<f64>,
    hn: Vec<f64>,
    l: Vec<f64>,
    ln: Vec<f64>,
    step: Vec<f64>,
    stn: Vec<f64>,
    z: Vec<f64>,
    un: Vec<f64>,
    deta: Vec<f64>,
    dv: Vec<f64>,
    id: Vec<usize>,
    xs: Vec<f64>,
    tiu: Vec<f64>,
}

/// gradient g and negative Hessian h (with the prior precision pb) of a block's log posterior,
/// at block value u, with eta shifted by deta on the block's cases; returns the log target's
/// data part, lin = sum y_i e_i - mu_i
#[allow(clippy::too_many_arguments)]
fn block_grad(sp: &Spec, cases: &[usize], xs: &[f64], b: usize, eta: &[f64], deta: &[f64], u: &[f64], pb: &[f64], g: &mut Vec<f64>, h: &mut Vec<f64>) -> f64 {
    g.clear();
    g.resize(b, 0.0);
    h.clear();
    h.extend_from_slice(pb);
    let mut lin = 0.0;
    for (t, &i) in cases.iter().enumerate() {
        let e = eta[i] + deta[t] + if sp.off.is_empty() { 0.0 } else { sp.off[i] };
        let wi = cw(sp, i);
        let (ll, ey, v) = glm_terms(sp.fam, sp.y[i], sp.nt[i] as f64, e);
        lin += wi * ll;
        let r = wi * (sp.y[i] - ey);
        let mu = wi * v;
        let x = &xs[t * b..(t + 1) * b];
        for a in 0..b {
            if x[a] == 0.0 {
                continue;
            }
            g[a] += x[a] * r;
            for c in 0..=a {
                h[a + c * b] += mu * x[a] * x[c];
            }
        }
    }
    for a in 0..b {
        for c in 0..a {
            h[c + a * b] = h[a + c * b];
        }
        let pu: f64 = (0..b).map(|c| pb[a + c * b] * u[c]).sum();
        g[a] -= pu;
    }
    lin
}

/// One Metropolis-Hastings update of a small block of theta in a Poisson model, with the
/// Newton (IWLS) proposal N(u + H^-1 g, H^-1) built at the current value (Gamerman, 1997).
/// idx = the block's positions in theta; xs = its design values on its cases (case-major,
/// b per case); pb = its prior precision (prior mean 0). Updates th and eta; returns acceptance.
#[allow(clippy::too_many_arguments)]
fn block_mh<R: Rng>(sp: &Spec, th: &mut [f64], eta: &mut [f64], idx: &[usize], cases: &[usize], xs: &[f64], pb: &[f64], rng: &mut R, s: &mut BlockScratch) -> bool {
    let b = idx.len();
    let nc = cases.len();
    s.u.clear();
    s.u.extend(idx.iter().map(|&t| th[t]));
    s.zero.clear();
    s.zero.resize(nc, 0.0);
    let lin0 = block_grad(sp, cases, xs, b, eta, &s.zero, &s.u, pb, &mut s.g, &mut s.h);
    if !crate::la::chol_lower_into(&s.h, b, &mut s.l) {
        return false;
    }
    s.step.clone_from(&s.g);
    crate::la::chol_solve(&s.l, b, &mut s.step);
    s.z.clear();
    for _ in 0..b {
        s.z.push(rng.norm());
    }
    let zz: f64 = s.z.iter().map(|v| v * v).sum();
    crate::la::bsolve_t(&s.l, b, &mut s.z);
    s.un.clear();
    s.un.extend((0..b).map(|a| s.u[a] + s.step[a] + s.z[a]));
    s.deta.clear();
    s.deta.extend((0..nc).map(|t| (0..b).map(|a| xs[t * b + a] * (s.un[a] - s.u[a])).sum::<f64>()));
    let lin1 = block_grad(sp, cases, xs, b, eta, &s.deta, &s.un, pb, &mut s.gn, &mut s.hn);
    if !crate::la::chol_lower_into(&s.hn, b, &mut s.ln) {
        return false;
    }
    s.stn.clone_from(&s.gn);
    crate::la::chol_solve(&s.ln, b, &mut s.stn);
    // reverse: (u - un - stn)' Hn (u - un - stn)
    s.dv.clear();
    s.dv.extend((0..b).map(|a| s.u[a] - s.un[a] - s.stn[a]));
    let mut qr = 0.0;
    for a in 0..b {
        for c in 0..b {
            qr += s.dv[a] * s.hn[a + c * b] * s.dv[c];
        }
    }
    let quad = |v: &[f64]| -> f64 { (0..b).map(|a| (0..b).map(|c| v[a] * pb[a + c * b] * v[c]).sum::<f64>()).sum() };
    let ldf: f64 = (0..b).map(|a| s.l[a + a * b].ln()).sum();
    let ldr: f64 = (0..b).map(|a| s.ln[a + a * b].ln()).sum();
    let log_a = (lin1 - 0.5 * quad(&s.un)) - (lin0 - 0.5 * quad(&s.u)) + (ldr - 0.5 * qr) - (ldf - 0.5 * zz);
    if log_a.is_finite() && rng.unif().ln() < log_a {
        for (k, &t) in idx.iter().enumerate() {
            th[t] = s.un[k];
        }
        for (t, &i) in cases.iter().enumerate() {
            eta[i] += s.deta[t];
        }
        true
    } else {
        false
    }
}

/// Poisson blocks, built once per chain: the fixed effects, then every unit of each level
struct PoisBlocks {
    fixed_cases: Vec<usize>,
    fixed_xs: Vec<f64>,
    l2: (Vec<usize>, Vec<usize>),
    l3: (Vec<usize>, Vec<usize>),
}

fn pois_blocks(st: &GibbsState, sp: &Spec) -> PoisBlocks {
    let n = sp.y.len();
    let p = sp.p;
    let mut fixed_xs = vec![0.0; n * p];
    for i in 0..n {
        for (a, va) in st.row(i) {
            if a < p {
                fixed_xs[i * p + a] = va;
            }
        }
    }
    PoisBlocks {
        fixed_cases: (0..n).collect(),
        fixed_xs,
        l2: if sp.q2 > 0 { unit_cases(sp.g2, sp.j) } else { (Vec::new(), Vec::new()) },
        l3: if sp.q3 > 0 { unit_cases(sp.g3, sp.k) } else { (Vec::new(), Vec::new()) },
    }
}

/// one sweep of block updates (fixed effects, level-2 units, level-3 units), then the shift moves
#[allow(clippy::too_many_arguments)]
fn pois_block_sweep<R: Rng>(st: &GibbsState, sp: &Spec, pb: &PoisBlocks, th: &mut [f64], eta: &mut [f64], t2i: &[f64], t3i: &[f64],
                            lam2: &[f64], lam3: &[f64], acc: &mut [usize; 3], tries: &mut [usize; 3], rng: &mut R, scr: &mut BlockScratch) {
    let lm = |lam: &[f64], u: usize| if lam.is_empty() { 1.0 } else { lam[u] };
    let (p, q2, j, q3, k) = (sp.p, sp.q2, sp.j, sp.q3, sp.k);
    let n = sp.y.len();
    let prec: Vec<f64> = {
        let mut m = vec![0.0; p * p];
        for a in 0..p {
            m[a + a * p] = st.prec()[a];
        }
        m
    };
    let idx: Vec<usize> = (0..p).collect();
    tries[0] += 1;
    acc[0] += block_mh(sp, th, eta, &idx, &pb.fixed_cases, &pb.fixed_xs, &prec, rng, scr) as usize;
    let mut level = |q: usize, units: usize, off: usize, z: &[f64], cs: &(Vec<usize>, Vec<usize>), ti: &[f64], lam: &[f64], slot: usize, rng: &mut R| {
        let (ptr, ids) = cs;
        // the unit's design values, block indices and prior precision live in the scratch,
        // taken out for the loop so block_mh can borrow the rest of it
        let (mut xs, mut id, mut tiu) = (std::mem::take(&mut scr.xs), std::mem::take(&mut scr.id), std::mem::take(&mut scr.tiu));
        tiu.clear();
        tiu.extend_from_slice(ti);
        for u in 0..units {
            let cases = &ids[ptr[u]..ptr[u + 1]];
            if cases.is_empty() {
                continue;
            }
            xs.clear();
            for &i in cases {
                for a in 0..q {
                    xs.push(z[i + a * n]);
                }
            }
            id.clear();
            id.extend((0..q).map(|a| off + a * units + u));
            let l = lm(lam, u);
            for (t, &v) in tiu.iter_mut().zip(ti) {
                *t = l * v;
            }
            tries[slot] += 1;
            acc[slot] += block_mh(sp, th, eta, &id, cases, &xs, &tiu, rng, scr) as usize;
        }
        scr.xs = xs;
        scr.id = id;
        scr.tiu = tiu;
    };
    if q2 > 0 {
        level(q2, j, p, sp.z2, &pb.l2, t2i, lam2, 1, rng);
    }
    if q3 > 0 {
        level(q3, k, p + q2 * j, sp.z3, &pb.l3, t3i, lam3, 2, rng);
    }
    // shift moves: gamma_f + c, u_{a,unit} - c v_unit leaves eta unchanged; c | rest is Gaussian
    for sh in &sp.shifts {
        let (q, units, off, ti, lam) = if sh.level == 2 { (q2, j, p, t2i, lam2) } else { (q3, k, p + q2 * j, t3i, lam3) };
        let pf = st.prec()[sh.f];
        let (mut aa, mut bb) = (pf, -pf * th[sh.f]);
        for u in 0..units {
            let v = sh.v[u];
            if v == 0.0 {
                continue;
            }
            let tu: f64 = (0..q).map(|c| ti[sh.a + c * q] * th[off + c * units + u]).sum();
            aa += lm(lam, u) * v * v * ti[sh.a + sh.a * q];
            bb += lm(lam, u) * v * tu;
        }
        let c = bb / aa + rng.norm() / aa.sqrt();
        th[sh.f] += c;
        for u in 0..units {
            th[off + sh.a * units + u] -= c * sh.v[u];
        }
    }
    // level-3 vs level-2 shifts within each level-3 unit: u3_{k,b} + c_k, u2_{j,a} - c_k (j in k)
    if q3 > 0 && q2 > 0 && !sp.rr.is_empty() {
        let o3 = p + q2 * j;
        // sum of the level-2 precision multipliers within each level-3 unit (the count with lambda = 1)
        let mut nk = vec![0.0f64; k];
        for (jj, &kk) in sp.j2k.iter().enumerate() {
            nk[kk] += lm(lam2, jj);
        }
        for &(a, b) in &sp.rr {
            let mut bsum = vec![0.0; k];
            for jj in 0..j {
                bsum[sp.j2k[jj]] += lm(lam2, jj) * (0..q2).map(|c| t2i[a + c * q2] * th[p + c * j + jj]).sum::<f64>();
            }
            let mut ck = vec![0.0; k];
            for kk in 0..k {
                let l3 = lm(lam3, kk);
                let aa = l3 * t3i[b + b * q3] + nk[kk] * t2i[a + a * q2];
                let bb = -l3 * (0..q3).map(|c| t3i[b + c * q3] * th[o3 + c * k + kk]).sum::<f64>() + bsum[kk];
                ck[kk] = bb / aa + rng.norm() / aa.sqrt();
                th[o3 + b * k + kk] += ck[kk];
            }
            for jj in 0..j {
                th[p + a * j + jj] -= ck[sp.j2k[jj]];
            }
        }
    }
}

pub fn run_chain(st: &GibbsState, sp: &Spec, init: &Init) -> Result<ChainOut, String> {
    let t0 = std::time::Instant::now();
    let mut rng = Xoshiro::new(init.seed);
    let n = sp.y.len();
    let (p, q2, j, q3, k) = (sp.p, sp.q2, sp.j, sp.q3, sp.k);
    let logit = sp.fam == Family::Logit;
    // the Metropolis-Hastings path: Poisson models, and logit models with level-1 sampling weights
    let pois = sp.fam == Family::Poisson || (logit && !sp.w1.is_empty());
    let ncol = p + (sp.fam == Family::Normal) as usize + q2 * (q2 + 1) / 2 + q3 * (q3 + 1) / 2;
    let nkeep = sp.iter / sp.thin;
    let nue = q2 * j + q3 * k;
    let mut keep = Vec::with_capacity(nkeep * ncol);
    let mut ukeep: Vec<f64> = Vec::new();
    let mut nu = 0usize;
    let mut rb: Vec<f64> = Vec::new();
    let (mut s2, mut t2, mut t3, mut a2, mut a3) = (init.s2, init.t2.clone(), init.t3.clone(), init.a2.clone(), init.a3.clone());
    let mut eta = init.eta.clone();
    let mut ws = st.workspace();
    let mut ws2 = if pois { Some(st.workspace()) } else { None };
    let (mut n_acc, mut n_prop) = (0usize, 0usize);
    let pblocks = if pois { Some(pois_blocks(st, sp)) } else { None };
    let mut bscr = BlockScratch::default();
    let (mut bacc, mut btry) = ([0usize; 3], [0usize; 3]);
    let mut use_joint = true;
    if pois {
        ws.eta.copy_from_slice(&eta);
        // start theta at the fixed effects that gave eta (eta0 = X g0 in R); random effects at 0
        ws.theta.iter_mut().for_each(|v| *v = 0.0);
    }
    let mut w = vec![0.0; n];
    let mut wr = vec![0.0; n];
    let inv = |t: &[f64], q: usize| -> Result<Vec<f64>, String> {
        if q == 0 {
            return Ok(Vec::new());
        }
        Ok(chol_inverse(&chol_lower(t, q).ok_or("a tau draw is not positive definite")?, q))
    };
    let mut kept = 0usize;
    // each unit's prior precision multiplier: t effects' lambda (drawn), or the unit's sampling
    // weight (fixed)
    let mut lam2: Vec<f64> = if sp.nu2 > 0.0 { vec![1.0; j] } else { sp.lw2.to_vec() };
    let mut lam3: Vec<f64> = if sp.nu3 > 0.0 { vec![1.0; k] } else { sp.lw3.to_vec() };
    let fixed_lam = !(lam2.is_empty() && lam3.is_empty()) && sp.nu2 == 0.0 && sp.nu3 == 0.0;
    let mut lam_sum = if fixed_lam { Vec::new() } else { vec![0.0; lam2.len() + lam3.len()] };
    if pois && !init.theta0.is_empty() {
        ws.theta[..init.theta0.len()].copy_from_slice(&init.theta0);
        let mut e = std::mem::take(&mut ws.eta);
        st.lin(&ws.theta, &mut e);
        ws.eta = e;
        eta.copy_from_slice(&ws.eta);
    }
    if pois {
        // warm start: Newton (IWLS) steps to theta's conditional mode given the starting T's,
        // so that the random effects don't start at 0 (a rejected first proposal would then
        // leave U'U = 0 and the T draw degenerate)
        let t2i = inv(&t2, q2)?;
        let t3i = inv(&t3, q3)?;
        // Damped: a Newton step that doesn't raise the log posterior (or overflows) is halved,
        // up to 30 times; the search stops if the working precision can't be factored.
        let w2 = ws2.as_mut().unwrap();
        let mut lp = pois_logpost(st, sp, &ws.theta, &ws.eta, &t2i, &t3i, &[], &[]);
        let mut cand = vec![0.0; ws.theta.len()];
        let mut ecand = vec![0.0; ws.eta.len()];
        for _ in 0..30 {
            pois_working(sp, &ws.eta, &mut w, &mut wr);
            if !w.iter().all(|v| v.is_finite()) || st.factor(w2, &w, &t2i, &t3i).is_err() {
                break;
            }
            let mut mean = std::mem::take(&mut w2.mean);
            st.crossprod(&wr, &mut mean);
            w2.mean = mean;
            st.solve(w2, crate::gibbs::Vec2::Mean);
            let mut h = 1.0;
            let mut moved = false;
            let mut step = 0.0f64;
            for _ in 0..30 {
                for a in 0..cand.len() {
                    cand[a] = ws.theta[a] + h * (w2.mean[a] - ws.theta[a]);
                }
                st.lin(&cand, &mut ecand);
                let lpc = pois_logpost(st, sp, &cand, &ecand, &t2i, &t3i, &[], &[]);
                if lpc.is_finite() && (lpc >= lp || !lp.is_finite()) {
                    step = cand.iter().zip(&ws.theta).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
                    ws.theta.copy_from_slice(&cand);
                    ws.eta.copy_from_slice(&ecand);
                    lp = lpc;
                    moved = true;
                    break;
                }
                h *= 0.5;
            }
            if !moved || step < 1e-8 {
                break;
            }
        }
        eta.copy_from_slice(&ws.eta);
    }
    for it in 0..(sp.warmup + sp.iter) {
        if pois {
            let t2i = inv(&t2, q2)?;
            let t3i = inv(&t3, q3)?;
            // the joint step runs during warm-up, and afterwards only if it accepted often enough there
            if it == sp.warmup && n_prop > 0 {
                use_joint = n_acc as f64 / n_prop as f64 >= 0.1;
                n_acc = 0;
                n_prop = 0;
            }
            if sp.nu2 > 0.0 || sp.nu3 > 0.0 || fixed_lam {
                ws.lam2.clone_from(&lam2);
                ws.lam3.clone_from(&lam3);
                let w2 = ws2.as_mut().unwrap();
                w2.lam2.clone_from(&lam2);
                w2.lam3.clone_from(&lam3);
            }
            if use_joint {
                let acc = pois_step(st, sp, &mut ws, ws2.as_mut().unwrap(), &mut w, &mut wr, &t2i, &t3i, &mut rng)?;
                n_prop += 1;
                n_acc += acc as usize;
            }
            let (th, et) = (&mut ws.theta, &mut ws.eta);
            pois_block_sweep(st, sp, pblocks.as_ref().unwrap(), th, et, &t2i, &t3i, &lam2, &lam3, &mut bacc, &mut btry, &mut rng, &mut bscr);
            eta.copy_from_slice(&ws.eta);
        } else if logit {
            // each case's Polya-Gamma draw has its own stream, keyed by (chain, iteration,
            // case), so the cases can be drawn in parallel and the result doesn't depend on
            // how the work was split (Salmon et al., 2011, the "one stream per work unit" design)
            let key = init.seed ^ (it as u64).wrapping_mul(0xD1B54A32D192ED03);
            w.par_iter_mut().with_min_len(512).zip(eta.par_iter()).zip(sp.nt.par_iter()).enumerate().for_each(|(i, ((wi, &e), &b))| {
                let mut r = Xoshiro::new(key ^ (i as u64).wrapping_mul(0x9E3779B97F4A7C15));
                *wi = pg::rpg(b, e, &mut r);
            });
            wr.copy_from_slice(sp.kap);
        } else {
            for i in 0..n {
                w[i] = 1.0 / s2;
                wr[i] = sp.y[i] / s2;
            }
        }
        if !pois {
            if sp.nu2 > 0.0 || fixed_lam {
                ws.lam2.clone_from(&lam2);
            }
            if sp.nu3 > 0.0 || fixed_lam {
                ws.lam3.clone_from(&lam3);
            }
            st.draw_into(&mut ws, &w, &wr, &inv(&t2, q2)?, &inv(&t3, q3)?, &mut rng)?;
            eta.copy_from_slice(&ws.eta);
            // (an iteration to be kept: the fixed effects' conditional moments, from the same factor)
            if it >= sp.warmup && (it + 1 - sp.warmup) % sp.thin == 0 && kept < nkeep {
                let at = rb.len();
                rb.resize(at + st.rb_width(), 0.0);
                let (c, rest) = rb[at..].split_at_mut(p);
                let (v, o) = rest.split_at_mut(p);
                st.fixed_moments(&mut ws, &wr, c, v, o);
            }
        }
        let th = &mut ws.theta;
        if sp.fam == Family::Normal {
            let sse: f64 = (0..n).map(|i| (sp.y[i] - eta[i]).powi(2)).sum();
            let nn = n as f64;
            s2 = match sp.sigma {
                SigmaPrior::Uniform => 1.0 / rgamma((nn - 1.0) / 2.0, sse / 2.0, &mut rng),
                SigmaPrior::UniformVar => 1.0 / rgamma((nn - 2.0) / 2.0, sse / 2.0, &mut rng),
                SigmaPrior::InvGamma(a, b) => 1.0 / rgamma(a + nn / 2.0, b + sse / 2.0, &mut rng),
            };
        }
        if let Some(tp) = &sp.tp2 {
            t2 = draw_tau(tp, &cross_u_w(th, p, q2, j, &lam2), q2, j, &a2, &mut rng)?;
            a2 = draw_aux(tp, &t2, q2, &mut rng)?;
        }
        if let Some(tp) = &sp.tp3 {
            t3 = draw_tau(tp, &cross_u_w(th, p + q2 * j, q3, k, &lam3), q3, k, &a3, &mut rng)?;
            a3 = draw_aux(tp, &t3, q3, &mut rng)?;
        }
        if sp.nu2 > 0.0 {
            draw_lambda(&mut lam2, sp.nu2, th, p, q2, j, &inv(&t2, q2)?, &mut rng);
        }
        if sp.nu3 > 0.0 {
            draw_lambda(&mut lam3, sp.nu3, th, p + q2 * j, q3, k, &inv(&t3, q3)?, &mut rng);
        }
        if sp.asis == 2 {
            if logit && !pois {
                for i in 0..n {
                    wr[i] = sp.kap[i] / w[i];
                }
            } else if !pois {
                for i in 0..n {
                    w[i] = 1.0 / s2;
                }
            }
            let lik = if pois { AsisLik::Exact } else { AsisLik::Gauss { w: &w, yt: if logit { &wr } else { sp.y } } };
            if let Some(tp) = &sp.tp2 {
                asis_chol(tp, sp, &lik, &mut t2, &a2, th, p, q2, j, sp.z2, sp.g2, &lam2, &mut eta, &mut rng);
            }
            if let Some(tp) = &sp.tp3 {
                asis_chol(tp, sp, &lik, &mut t3, &a3, th, p + q2 * j, q3, k, sp.z3, sp.g3, &lam3, &mut eta, &mut rng);
            }
        } else if sp.asis == 1 && pois {
            if let Some(tp) = &sp.tp2 {
                asis_level_exact(tp, sp, &mut t2, &a2, th, p, q2, j, sp.z2, sp.g2, &mut eta, &mut rng);
            }
            if let Some(tp) = &sp.tp3 {
                asis_level_exact(tp, sp, &mut t3, &a3, th, p + q2 * j, q3, k, sp.z3, sp.g3, &mut eta, &mut rng);
            }
        } else if sp.asis == 1 {
            // weights and working response of the (augmented) Gaussian likelihood
            if logit {
                for i in 0..n {
                    wr[i] = sp.kap[i] / w[i];
                }
            } else {
                for i in 0..n {
                    w[i] = 1.0 / s2;
                }
            }
            let yt: &[f64] = if logit { &wr } else { sp.y };
            if let Some(tp) = &sp.tp2 {
                asis_level(tp, &mut t2, &a2, th, p, q2, j, sp.z2, sp.g2, &w, yt, &mut eta, &mut rng)?;
            }
            if let Some(tp) = &sp.tp3 {
                asis_level(tp, &mut t3, &a3, th, p + q2 * j, q3, k, sp.z3, sp.g3, &w, yt, &mut eta, &mut rng)?;
            }
        }
        if logit && sp.px {
            scale_move(st, sp, th, &mut eta, &mut t2, &mut t3, &a2, &a3, &mut rng);
        }
        if (logit || pois) && sp.asis > 0 && sp.mean_move {
            // random intercepts only: v = 1 for every unit and a column of ones in Z
            let ones = |sh: &Shift| {
                let z = if sh.level == 2 { sp.z2 } else { sp.z3 };
                z[sh.a * n..(sh.a + 1) * n].iter().all(|&v| v == 1.0)
            };
            for sh in sp.shifts.iter().filter(|sh| sh.v.iter().all(|&v| v == 1.0) && ones(sh)) {
                if sh.level == 2 {
                    intercept_move(st, sp, sh, th, &mut eta, &mut t2, &a2, &mut rng);
                } else {
                    intercept_move(st, sp, sh, th, &mut eta, &mut t3, &a3, &mut rng);
                }
            }
        }
        if pois {
            ws.eta.copy_from_slice(&eta);
        }
        let th = &ws.theta;
        if it >= sp.warmup && (it + 1 - sp.warmup) % sp.thin == 0 && kept < nkeep {
            kept += 1;
            for (sv, v) in lam_sum.iter_mut().zip(lam2.iter().chain(lam3.iter())) {
                *sv += v;
            }
            keep.extend_from_slice(&th[..p]);
            if sp.fam == Family::Normal {
                keep.push(s2);
            }
            lower(&t2, q2, &mut keep);
            lower(&t3, q3, &mut keep);
            if kept % sp.ukeep_every == 0 {
                ukeep.extend_from_slice(&th[p..p + nue]);
                nu += 1;
            }
        }
    }
    // the kept draws stay row-major (one kept draw per row); lib.rs reads them straight
    // into R's column-major matrices, so there is no transposed copy (Nov 22)
    debug_assert_eq!(kept, nkeep);
    let rate = |a: usize, t: usize| if t > 0 { a as f64 / t as f64 } else { f64::NAN };
    let accept = if pois {
        vec![if use_joint { rate(n_acc, n_prop) } else { f64::NAN }, rate(bacc[0], btry[0]), rate(bacc[1], btry[1]), rate(bacc[2], btry[2])]
    } else {
        Vec::new()
    };
    let lam: Vec<f64> = lam_sum.iter().map(|v| v / kept.max(1) as f64).collect();
    Ok(ChainOut { keep, nkeep, ncol, ukeep, nu, seconds: t0.elapsed().as_secs_f64(), accept, lam, rb })
}

/// Run the chains on a pool of `cores` threads; within a chain the Polya-Gamma draws
/// share the same pool (rayon's nested work stealing balances the two levels)
pub fn run_chains(st: &GibbsState, sp: &Spec, inits: &[Init], cores: usize) -> Vec<Result<ChainOut, String>> {
    crate::par::pool(cores.max(1)).install(|| inits.par_iter().map(|i| run_chain(st, sp, i)).collect())
}
