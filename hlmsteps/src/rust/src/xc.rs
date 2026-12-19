// Bayesian HCM3 and HLMHCM models in Rust (Nov 22): the sampler of R/bayes_xc.R.
//
// Any number of classifications f of random effects, u_f ~ N(0, T_f (x) I_Uf), with the design
// C = [X, Z_1, ..., Z_F] (each Z_f coefficient-major: column off_f + a U_f + unit). Each sweep:
//  1. the Polya-Gamma weights (Bernoulli, binomial), or the weights 1 / sigma^2;
//  2. gamma and every u_f jointly from one sparse Cholesky factor (gibbs.rs; the first two
//     classifications take the level-2 and level-3 slots, the rest its further classifications);
//  3. sigma^2 (normal outcomes);
//  4. (interweave) each T_f's Cholesky factor L_f redrawn as a block in the non-centred
//     parameterization: given the standardized effects eta_f = u_f L_f^-T the data are a linear
//     regression on L_f's entries (Gaussian given the Polya-Gamma weights), so L_f is proposed from
//     that regression and accepted by the ratio of the priors (with the Jacobian prod |L_ii|^(q-i+1));
//  5. (interweave, binary outcomes) the scale move (theta, T) -> (c theta, c^2 T), s = log c by
//     slice sampling, with the Polya-Gamma weights integrated out;
//  6. each T_f (and its Huang-Wand auxiliaries).
// The same steps in the same order as the R version, so the same posterior.

use crate::gibbs::GibbsState;
use crate::la::{bsolve_t, chol_lower, fsolve};
use crate::pg;
use crate::rng::{rgamma, Rng, Xoshiro};
use crate::sampler::{draw_aux, draw_tau, SigmaPrior, TauPrior};
use rayon::prelude::*;
use std::time::Instant;

pub struct XcSpec<'a> {
    pub logit: bool,
    pub y: &'a [f64],
    pub nt: &'a [i32],
    pub kap: &'a [f64],
    pub p: usize,
    pub levels: Vec<(usize, usize)>, // (q, units) per classification
    pub sigma: SigmaPrior,
    pub taus: Vec<TauPrior>,
    pub interweave: bool,
    pub warmup: usize,
    pub iter: usize,
    pub thin: usize,
    pub ukeep_every: usize,
}

pub struct XcInit {
    pub seed: u64,
    pub s2: f64,
    pub t: Vec<Vec<f64>>,
    pub a: Vec<Vec<f64>>,
    pub eta: Vec<f64>,
}

pub struct XcOut {
    pub keep: Vec<f64>, // nkeep x ncol, row-major
    pub ncol: usize,
    pub nkeep: usize,
    pub u: Vec<f64>, // rows of the random effects, row-major
    pub nu: usize,
    pub accept: Vec<f64>,
    pub seconds: f64,
    /// the fixed effects' conditional posterior means and variances at each kept iteration
    /// (as ChainOut::rb), nkeep x p(p+3)/2 row-major
    pub rb: Vec<f64>,
}

fn softplus(x: f64) -> f64 {
    x.max(0.0) + (-x.abs()).exp().ln_1p()
}

fn lower_push(t: &[f64], q: usize, out: &mut Vec<f64>) {
    for b in 0..q {
        for a in b..q {
            out.push(t[a + b * q]);
        }
    }
}

fn inv(t: &[f64], q: usize) -> Result<Vec<f64>, String> {
    let l = chol_lower(t, q).ok_or("a covariance matrix of random effects is not positive definite")?;
    Ok(crate::la::chol_inverse(&l, q))
}

/// log prior density of T = L L' in the coordinates of L (unrestricted signs), up to a constant
fn lp_l(tp: &TauPrior, l: &[f64], q: usize, a: &[f64]) -> f64 {
    let ld: f64 = (0..q).map(|i| 2.0 * l[i + i * q].abs().ln()).sum();
    let jac: f64 = (0..q).map(|i| (q - i) as f64 * l[i + i * q].abs().ln()).sum();
    let tm = tcross(l, q);
    match tp {
        TauPrior::Uniform => -0.5 * ld + jac,
        TauPrior::UniformVar => jac,
        _ => {
            let (df, sc) = prior_iw(tp, q, a);
            let ti = match chol_lower(&tm, q) {
                Some(lt) => crate::la::chol_inverse(&lt, q),
                None => return f64::NEG_INFINITY,
            };
            let tr: f64 = (0..q * q).map(|t| sc[t] * ti[t]).sum();
            -(df + q as f64 + 1.0) / 2.0 * ld - 0.5 * tr + jac
        }
    }
}

/// inverse-Wishart degrees of freedom and scale of an IW or Huang-Wand prior (given its auxiliaries)
fn prior_iw(tp: &TauPrior, q: usize, a: &[f64]) -> (f64, Vec<f64>) {
    match tp {
        TauPrior::HuangWand { nu, .. } => {
            let mut s = vec![0.0; q * q];
            for i in 0..q {
                s[i + i * q] = 2.0 * nu / a[i];
            }
            (nu + q as f64 - 1.0, s)
        }
        TauPrior::InvWishart(s) => (q as f64 + 1.0, s.clone()),
        _ => (0.0, Vec::new()),
    }
}

fn tcross(l: &[f64], q: usize) -> Vec<f64> {
    let mut t = vec![0.0; q * q];
    for c in 0..q {
        for r in 0..q {
            t[r + c * q] = (0..q).map(|s| l[r + s * q] * l[c + s * q]).sum();
        }
    }
    t
}

fn sig_draw<R: Rng>(pr: &SigmaPrior, ss: f64, n: f64, rng: &mut R) -> f64 {
    match pr {
        SigmaPrior::Uniform => 1.0 / rgamma((n - 1.0) / 2.0, ss / 2.0, rng),
        SigmaPrior::UniformVar => 1.0 / rgamma((n - 2.0) / 2.0, ss / 2.0, rng),
        SigmaPrior::InvGamma(a, b) => 1.0 / rgamma(a + n / 2.0, b + ss / 2.0, rng),
    }
}

fn cross_u(th: &[f64], off: usize, q: usize, units: usize) -> Vec<f64> {
    let mut m = vec![0.0; q * q];
    for a in 0..q {
        for b in 0..q {
            m[a + b * q] = (0..units).map(|u| th[off + a * units + u] * th[off + b * units + u]).sum();
        }
    }
    m
}

pub fn xc_chain(st: &GibbsState, sp: &XcSpec, init: &XcInit) -> Result<XcOut, String> {
    let t0 = Instant::now();
    let mut rng = Xoshiro::new(init.seed);
    let n = sp.y.len();
    let p = sp.p;
    let nf = sp.levels.len();
    let mut offs = Vec::with_capacity(nf);
    let mut o = p;
    for &(q, u) in &sp.levels {
        offs.push(o);
        o += q * u;
    }
    let m = o;
    let ncol = p + (!sp.logit) as usize + sp.levels.iter().map(|&(q, _)| q * (q + 1) / 2).sum::<usize>();
    let nkeep = sp.iter / sp.thin;
    let mut keep = Vec::with_capacity(nkeep * ncol);
    let mut ukeep = Vec::new();
    let mut rb: Vec<f64> = Vec::new();
    let mut nu = 0usize;
    let mut s2 = init.s2;
    let mut ts = init.t.clone();
    let mut aux = init.a.clone();
    let mut eta = init.eta.clone();
    let mut ws = st.workspace();
    let mut w = vec![0.0; n];
    let mut wr = vec![0.0; n];
    let (mut nacc, mut nprop) = (vec![0.0; nf], vec![0.0; nf]);
    let empty: Vec<f64> = Vec::new();
    // each case's nonzeros within each classification's columns: (case, local column, value)
    let mut zf: Vec<Vec<(usize, usize, f64)>> = vec![Vec::new(); nf];
    for i in 0..n {
        for (c, v) in st.row(i) {
            if c >= p {
                let f = offs.iter().rposition(|&of| c >= of).unwrap();
                zf[f].push((i, c - offs[f], v));
            }
        }
    }
    let mut kept = 0usize;
    let (mut rest, mut mm, mut rv): (Vec<f64>, Vec<f64>, Vec<f64>) = (Vec::with_capacity(n), Vec::new(), Vec::with_capacity(n));
    for it in 1..=(sp.warmup + sp.iter) {
        if sp.logit {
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
        let mut tinv: Vec<Vec<f64>> = (0..nf).map(|f| inv(&ts[f], sp.levels[f].0)).collect::<Result<_, _>>()?;
        // the extra classifications' inverses go to the workspace; the first two are passed directly
        ws.tx = if nf > 2 { tinv.split_off(2) } else { Vec::new() };
        let t2i = tinv.first().unwrap_or(&empty);
        let t3i = tinv.get(1).unwrap_or(&empty);
        st.draw_into(&mut ws, &w, &wr, t2i, t3i, &mut rng)?;
        if it > sp.warmup && (it - sp.warmup) % sp.thin == 0 {
            let at = rb.len();
            rb.resize(at + st.rb_width(), 0.0);
            let (c, rest) = rb[at..].split_at_mut(p);
            let (v, o) = rest.split_at_mut(p);
            st.fixed_moments(&mut ws, &wr, c, v, o);
        }
        // theta is taken out of the workspace for this iteration and put back at its end
        let mut th = std::mem::take(&mut ws.theta);
        eta.copy_from_slice(&ws.eta);
        if !sp.logit {
            let ss: f64 = (0..n).map(|i| (sp.y[i] - eta[i]).powi(2)).sum();
            s2 = sig_draw(&sp.sigma, ss, n as f64, &mut rng);
        }
        if sp.interweave {
            for f in 0..nf {
                let (q, units) = sp.levels[f];
                let off = offs[f];
                let l0 = match chol_lower(&ts[f], q) {
                    Some(l) => l,
                    None => continue,
                };
                // standardized effects E[u, b] = (L0^-1 u_u)[b]
                let mut e = vec![0.0; units * q];
                for u in 0..units {
                    let mut v: Vec<f64> = (0..q).map(|a| th[off + a * units + u]).collect();
                    fsolve(&l0, q, &mut v);
                    for b in 0..q {
                        e[u + b * units] = v[b];
                    }
                }
                let lt: Vec<(usize, usize)> = (0..q).flat_map(|b| (b..q).map(move |a| (a, b))).collect();
                let nl = lt.len();
                // rest = eta - Z_f theta_f; M (n x nl), both in buffers reused across iterations
                rest.clear();
                rest.extend_from_slice(&eta);
                mm.clear();
                mm.resize(n * nl, 0.0);
                for &(i, lc, v) in &zf[f] {
                    rest[i] -= v * th[off + lc];
                    let (a, u) = (lc / units, lc % units);
                    for (k, &(aa, bb)) in lt.iter().enumerate() {
                        if aa == a {
                            mm[i + k * n] += v * e[u + bb * units];
                        }
                    }
                }
                // case weights: the Polya-Gamma draws, or 1 / sigma^2 for every case
                let cw = 1.0 / s2;
                let wv = |i: usize| if sp.logit { w[i] } else { cw };
                rv.clear();
                if sp.logit {
                    rv.extend((0..n).map(|i| sp.kap[i] / w[i] - rest[i]));
                } else {
                    rv.extend((0..n).map(|i| sp.y[i] - rest[i]));
                }
                let mut pm = vec![0.0; nl * nl];
                let mut rhs = vec![0.0; nl];
                for c in 0..nl {
                    for r in c..nl {
                        let s: f64 = (0..n).map(|i| mm[i + r * n] * wv(i) * mm[i + c * n]).sum();
                        pm[r + c * nl] = s;
                        pm[c + r * nl] = s;
                    }
                    rhs[c] = (0..n).map(|i| mm[i + c * n] * wv(i) * rv[i]).sum();
                }
                let lp = match chol_lower(&pm, nl) {
                    Some(l) => l,
                    None => continue,
                };
                let mut l1v = rhs.clone();
                fsolve(&lp, nl, &mut l1v);
                for v in l1v.iter_mut() {
                    *v += rng.norm();
                }
                bsolve_t(&lp, nl, &mut l1v);
                let mut l1 = vec![0.0; q * q];
                for (k, &(a, b)) in lt.iter().enumerate() {
                    l1[a + b * q] = l1v[k];
                }
                nprop[f] += 1.0;
                let ok = (0..q).all(|i| l1[i + i * q].abs() > 1e-12);
                let af = &aux[f];
                if ok && rng.unif().ln() < lp_l(&sp.taus[f], &l1, q, af) - lp_l(&sp.taus[f], &l0, q, af) {
                    nacc[f] += 1.0;
                    ts[f] = tcross(&l1, q);
                    for u in 0..units {
                        for a in 0..q {
                            th[off + a * units + u] = (0..=a).map(|b| l1[a + b * q] * e[u + b * units]).sum();
                        }
                    }
                    for &(i, lc, v) in &zf[f] {
                        rest[i] += v * th[off + lc];
                    }
                    std::mem::swap(&mut eta, &mut rest);
                }
            }
        }
        if sp.logit && sp.interweave {
            let prec = st.prec();
            let gg: f64 = (0..p).map(|i| prec[i] * th[i] * th[i]).sum();
            let jac = (p + sp.levels.iter().map(|&(q, _)| q * (q + 1)).sum::<usize>()) as f64;
            let mut pri: Vec<(usize, f64, f64, f64, u8)> = Vec::new(); // (q, log|T|, df, tr(S T^-1), type)
            for f in 0..nf {
                let q = sp.levels[f].0;
                let lt = match chol_lower(&ts[f], q) {
                    Some(l) => l,
                    None => continue,
                };
                let ld: f64 = (0..q).map(|i| 2.0 * lt[i + i * q].ln()).sum();
                let ti = crate::la::chol_inverse(&lt, q);
                let kind = match &sp.taus[f] {
                    TauPrior::Uniform => 0u8,
                    TauPrior::UniformVar => 1,
                    _ => 2,
                };
                let (df, sc) = prior_iw(&sp.taus[f], q, &aux[f]);
                let tr: f64 = if kind == 2 { (0..q * q).map(|t| sc[t] * ti[t]).sum() } else { 0.0 };
                pri.push((q, ld, df, tr, kind));
            }
            let tgt = |sv: f64| -> f64 {
                let c = sv.exp();
                let mut v = 0.0;
                for i in 0..n {
                    let e = c * eta[i];
                    v += sp.y[i] * e - sp.nt[i] as f64 * softplus(e);
                }
                v += -0.5 * c * c * gg + jac * sv;
                for &(q, ld, df, tr, kind) in &pri {
                    let l = ld + q as f64 * 2.0 * sv;
                    v += match kind {
                        0 => -0.5 * l,
                        1 => 0.0,
                        _ => -(df + q as f64 + 1.0) / 2.0 * l - 0.5 * tr / (c * c),
                    };
                }
                v
            };
            let s0 = 0.0;
            let f0 = tgt(s0);
            let lev = f0 - rng.exp();
            let wd = 0.05;
            let mut lo = s0 - wd * rng.unif();
            let mut hi = lo + wd;
            let mut k = 0;
            while tgt(lo) > lev && k < 50 {
                lo -= wd;
                k += 1;
            }
            k = 0;
            while tgt(hi) > lev && k < 50 {
                hi += wd;
                k += 1;
            }
            let mut s1 = s0;
            for _ in 0..100 {
                let sv = lo + (hi - lo) * rng.unif();
                let fv = tgt(sv);
                if fv.is_finite() && fv > lev {
                    s1 = sv;
                    break;
                }
                if sv < s0 {
                    lo = sv;
                } else {
                    hi = sv;
                }
            }
            let c = s1.exp();
            th.iter_mut().for_each(|v| *v *= c);
            eta.iter_mut().for_each(|v| *v *= c);
            for t in ts.iter_mut() {
                t.iter_mut().for_each(|v| *v *= c * c);
            }
        }
        for f in 0..nf {
            let (q, units) = sp.levels[f];
            let uu = cross_u(&th, offs[f], q, units);
            ts[f] = draw_tau(&sp.taus[f], &uu, q, units, &aux[f], &mut rng)?;
            if let TauPrior::HuangWand { .. } = sp.taus[f] {
                aux[f] = draw_aux(&sp.taus[f], &ts[f], q, &mut rng)?;
            }
        }
        if it > sp.warmup && (it - sp.warmup) % sp.thin == 0 {
            kept += 1;
            keep.extend_from_slice(&th[..p]);
            if !sp.logit {
                keep.push(s2);
            }
            for f in 0..nf {
                lower_push(&ts[f], sp.levels[f].0, &mut keep);
            }
            if kept % sp.ukeep_every == 0 {
                ukeep.extend_from_slice(&th[p..m]);
                nu += 1;
            }
        }
        ws.theta = th;
    }
    let accept = (0..nf).map(|f| if nprop[f] > 0.0 { nacc[f] / nprop[f] } else { f64::NAN }).collect();
    Ok(XcOut { keep, ncol, nkeep: kept, u: ukeep, nu, accept, seconds: t0.elapsed().as_secs_f64(), rb })
}

pub fn xc_run(st: &GibbsState, sp: &XcSpec, inits: &[XcInit], cores: usize) -> Vec<Result<XcOut, String>> {
    crate::par::pool(cores.max(1)).install(|| inits.par_iter().map(|i| xc_chain(st, sp, i)).collect())
}
