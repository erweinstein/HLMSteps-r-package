// Bayesian HMLM and HMLM2 (level1_covariance()): the Rust version of R/bayes_hmlm.R's sampler.
//
// Each sweep, in the R version's order:
//  1. (heterogeneous, log-linear, AR(1)) random-walk Metropolis on the level-1 parameters v, one at a
//     time, and (with level-2 random effects) five joint adaptive moves of v and tau2 in log-Cholesky
//     coordinates, all with the level-2 random effects integrated out, given gamma and u3;
//  2. the fixed effects, the level-3 effects and the level-2 effects jointly, given the variances:
//     with V_j = Z2_j T2 Z2_j' + R1[o_j, o_j] (u2 integrated out), (gamma, u3) is drawn from its
//     arrow-shaped Gaussian conditional (Schur complements over the level-3 units), then each person's
//     u2_j given gamma and u3. This is the same joint distribution as the R version's sparse draw;
//  3. the level-1 covariance: unrestricted, the residuals at each person's missing occasions given the
//     observed ones, then Delta ~ inverse-Wishart (or Huang-Wand); heterogeneous, each sigma_t^2;
//     homogeneous, sigma^2;
//  4. tau2 and tau3 (and the Huang-Wand auxiliaries) as in the ordinary sampler.
// Persons are processed one at a time with small dense matrices (at most T x T).

use crate::la::{bsolve_t, chol_inverse, chol_lower, fsolve};
use crate::rng::{rgamma, Rng, Xoshiro};
use std::time::Instant;
use crate::sampler::{draw_aux, draw_tau, TauPrior};
use rayon::prelude::*;

#[derive(Clone, Copy, PartialEq)]
pub enum Struct {
    Unrestricted,
    Heterogeneous,
    Homogeneous,
    Loglinear,
    Ar1,
}

#[derive(Clone)]
pub enum SigPrior {
    Uniform,
    UniformVar,
    InvGamma(f64, f64),
}

pub struct HmSpec {
    pub structure: Struct,
    pub n: usize,
    pub p: usize,
    pub q2: usize,
    pub q3: usize,
    pub tn: usize,
    pub y: Vec<f64>,
    pub x: Vec<f64>,  // N x p, column-major
    pub z2: Vec<f64>, // N x q2
    pub z3: Vec<f64>, // N x q3
    pub occ: Vec<usize>,
    pub g2: Vec<usize>, // person of each record (0-based)
    pub g3: Vec<usize>, // level-3 unit of each record (empty when q3 = 0)
    pub j: usize,
    pub k: usize,
    pub cv: Vec<f64>, // T x nalpha (log-linear)
    pub nalpha: usize,
    pub gamma_prec: f64,
    pub sigma: SigPrior,
    pub tau2: Option<TauPrior>,
    pub tau3: Option<TauPrior>,
    pub delta_iw: Vec<f64>,           // unrestricted, inverse-Wishart scale (T x T)
    pub delta_hw: Option<(f64, Vec<f64>)>, // unrestricted, Huang-Wand (nu, A^2)
    pub alpha_sd: f64,
    pub warmup: usize,
    pub iter: usize,
    pub thin: usize,
    pub u_every: usize,
}

pub struct HmInit {
    pub seed: u64,
    pub delta: Vec<f64>,
    pub s2t: Vec<f64>,
    pub vv: Vec<f64>,
    pub t2: Vec<f64>,
    pub t3: Vec<f64>,
}

pub struct HmOut {
    pub draws: Vec<f64>, // nkeep x npar, row-major
    pub npar: usize,
    pub nkeep: usize,
    pub u: Vec<f64>, // rows of (u2 by coefficient then person, u3 by coefficient then unit), row-major
    pub nu_rows: usize,
    pub acc: Vec<f64>,
    pub seconds: f64,
}

struct Person {
    rec: Vec<usize>, // record indices in occasion order
    o: Vec<usize>,
    mis: Vec<usize>,
    k: usize,
}

fn persons(sp: &HmSpec) -> Vec<Person> {
    let mut recs: Vec<Vec<usize>> = vec![Vec::new(); sp.j];
    for i in 0..sp.n {
        recs[sp.g2[i]].push(i);
    }
    recs.into_iter()
        .map(|mut r| {
            r.sort_by_key(|&i| sp.occ[i]);
            let o: Vec<usize> = r.iter().map(|&i| sp.occ[i]).collect();
            let mis = (0..sp.tn).filter(|t| !o.contains(t)).collect();
            let k = if sp.q3 > 0 && !r.is_empty() { sp.g3[r[0]] } else { 0 };
            Person { rec: r, o, mis, k }
        })
        .collect()
}

#[inline]
fn at(m: &[f64], nr: usize, r: usize, c: usize) -> f64 {
    m[r + c * nr]
}

/// sub-matrix M[rows, cols] of a T x T matrix (column-major)
fn sub(m: &[f64], tn: usize, rows: &[usize], cols: &[usize]) -> Vec<f64> {
    let mut s = vec![0.0; rows.len() * cols.len()];
    for (b, &c) in cols.iter().enumerate() {
        for (a, &r) in rows.iter().enumerate() {
            s[a + b * rows.len()] = m[r + c * tn];
        }
    }
    s
}

/// rows `rec` of an N x q matrix, as an n_j x q matrix
fn rows(m: &[f64], n: usize, q: usize, rec: &[usize]) -> Vec<f64> {
    let nj = rec.len();
    let mut s = vec![0.0; nj * q];
    for c in 0..q {
        for (a, &i) in rec.iter().enumerate() {
            s[a + c * nj] = m[i + c * n];
        }
    }
    s
}

/// A' W B for A (n x a), W (n x n), B (n x b)
fn atwb(a: &[f64], na: usize, w: &[f64], b: &[f64], nb: usize, n: usize) -> Vec<f64> {
    let mut wb = vec![0.0; n * nb];
    for c in 0..nb {
        for r in 0..n {
            wb[r + c * n] = (0..n).map(|t| w[r + t * n] * b[t + c * n]).sum();
        }
    }
    let mut out = vec![0.0; na * nb];
    for c in 0..nb {
        for r in 0..na {
            out[r + c * na] = (0..n).map(|t| a[t + r * n] * wb[t + c * n]).sum();
        }
    }
    out
}

/// out += A' W B, with wb (reused across calls) as scratch: the same arithmetic as
/// sym_add(out, &atwb(..)) without the two allocations per call
#[allow(clippy::too_many_arguments)]
fn atwb_acc(out: &mut [f64], wb: &mut Vec<f64>, a: &[f64], na: usize, w: &[f64], b: &[f64], nb: usize, n: usize) {
    wb.clear();
    wb.resize(n * nb, 0.0);
    for c in 0..nb {
        for r in 0..n {
            wb[r + c * n] = (0..n).map(|t| w[r + t * n] * b[t + c * n]).sum();
        }
    }
    for c in 0..nb {
        for r in 0..na {
            out[r + c * na] += (0..n).map(|t| a[t + r * n] * wb[t + c * n]).sum::<f64>();
        }
    }
}

fn sym_add(a: &mut [f64], b: &[f64]) {
    for (x, y) in a.iter_mut().zip(b) {
        *x += y;
    }
}

/// draw from N(P^-1 r, P^-1) given P (n x n); returns None if P is not positive definite
fn gauss_draw<R: Rng>(p: &[f64], r: &[f64], n: usize, rng: &mut R) -> Option<Vec<f64>> {
    let l = chol_lower(p, n)?;
    let mut mu = r.to_vec();
    fsolve(&l, n, &mut mu);
    for v in mu.iter_mut() {
        *v += rng.norm();
    }
    bsolve_t(&l, n, &mut mu);
    Some(mu)
}

fn sig_draw<R: Rng>(pr: &SigPrior, ss: f64, n: f64, rng: &mut R) -> f64 {
    match pr {
        SigPrior::Uniform => 1.0 / rgamma((n - 1.0) / 2.0, ss / 2.0, rng),
        SigPrior::UniformVar => 1.0 / rgamma((n - 2.0) / 2.0, ss / 2.0, rng),
        SigPrior::InvGamma(a, b) => 1.0 / rgamma(a + n / 2.0, b + ss / 2.0, rng),
    }
}

/// log prior density of log sigma^2 at sigma^2 = v
fn lpr(pr: &SigPrior, v: f64) -> f64 {
    match pr {
        SigPrior::Uniform => 0.5 * v.ln(),
        SigPrior::UniformVar => v.ln(),
        SigPrior::InvGamma(a, b) => -a * v.ln() - b / v,
    }
}

fn riwish<R: Rng>(df: f64, s: &[f64], q: usize, rng: &mut R) -> Result<Vec<f64>, String> {
    crate::sampler::riwish(df, s, q, rng)
}

struct L1 {
    st: Struct,
    tn: usize,
    cv: Vec<f64>,
    na: usize,
}

impl L1 {
    /// level-1 covariance (T x T) from the unconstrained vector v
    fn cov(&self, v: &[f64]) -> Vec<f64> {
        let tn = self.tn;
        let mut m = vec![0.0; tn * tn];
        match self.st {
            Struct::Heterogeneous => {
                for t in 0..tn {
                    m[t + t * tn] = v[t].exp();
                }
            }
            Struct::Loglinear => {
                for t in 0..tn {
                    let e: f64 = (0..self.na).map(|a| self.cv[t + a * tn] * v[a]).sum();
                    m[t + t * tn] = e.exp();
                }
            }
            Struct::Ar1 => {
                let s2 = v[0].exp();
                let rho = v[1].tanh();
                for c in 0..tn {
                    for r in 0..tn {
                        m[r + c * tn] = s2 * rho.powi((r as i64 - c as i64).unsigned_abs() as i32);
                    }
                }
            }
            _ => {}
        }
        m
    }
}

fn t_of(l: &[f64], q: usize) -> Vec<f64> {
    let mut lm = vec![0.0; q * q];
    for i in 0..q {
        lm[i + i * q] = l[i].exp();
    }
    let mut idx = q;
    for c in 0..q {
        for r in (c + 1)..q {
            lm[r + c * q] = l[idx];
            idx += 1;
        }
    }
    let mut t = vec![0.0; q * q];
    for c in 0..q {
        for r in 0..q {
            t[r + c * q] = (0..q).map(|s| lm[r + s * q] * lm[c + s * q]).sum();
        }
    }
    t
}

fn tl_of(t: &[f64], q: usize) -> Option<Vec<f64>> {
    let l = chol_lower(t, q)?;
    let mut v: Vec<f64> = (0..q).map(|i| l[i + i * q].ln()).collect();
    for c in 0..q {
        for r in (c + 1)..q {
            v.push(l[r + c * q]);
        }
    }
    Some(v)
}

/// log prior of tau2 in log-Cholesky coordinates (with the Jacobian prod_i L_ii^(q - i + 2), i from 1)
fn lp_t2(tp: &TauPrior, l: &[f64], q: usize, a: &[f64]) -> f64 {
    let ld = &l[..q];
    match tp {
        TauPrior::Uniform => ld[0],
        TauPrior::UniformVar => 2.0 * ld[0],
        TauPrior::InvWishart(s) => iw_lp(l, q, q as f64 + 1.0, s),
        TauPrior::HuangWand { nu, .. } => {
            let mut s = vec![0.0; q * q];
            for i in 0..q {
                s[i + i * q] = 2.0 * nu / a[i];
            }
            iw_lp(l, q, nu + q as f64 - 1.0, &s)
        }
    }
}

fn iw_lp(l: &[f64], q: usize, df: f64, s: &[f64]) -> f64 {
    let t = t_of(l, q);
    let lt = match chol_lower(&t, q) {
        Some(v) => v,
        None => return f64::NEG_INFINITY,
    };
    let ti = chol_inverse(&lt, q);
    let ldet: f64 = 2.0 * l[..q].iter().sum::<f64>();
    let tr: f64 = (0..q).map(|r| (0..q).map(|c| s[r + c * q] * ti[c + r * q]).sum::<f64>()).sum();
    let jac: f64 = (0..q).map(|i| (q - i + 1) as f64 * l[i]).sum();
    -(df + q as f64 + 1.0) / 2.0 * ldet - 0.5 * tr + jac
}

pub fn hmlm_chain(sp: &HmSpec, init: &HmInit) -> Result<HmOut, String> {
    let t0 = Instant::now();
    let mut rng = Xoshiro::new(init.seed);
    let (n, p, q2, q3, tn, jn, kn) = (sp.n, sp.p, sp.q2, sp.q3, sp.tn, sp.j, sp.k);
    let ps = persons(sp);
    let l1 = L1 { st: sp.structure, tn, cv: sp.cv.clone(), na: sp.nalpha };
    // per-person data
    let xj: Vec<Vec<f64>> = ps.iter().map(|pp| rows(&sp.x, n, p, &pp.rec)).collect();
    let z2j: Vec<Vec<f64>> = ps.iter().map(|pp| rows(&sp.z2, n, q2, &pp.rec)).collect();
    let z3j: Vec<Vec<f64>> = ps.iter().map(|pp| rows(&sp.z3, n, q3, &pp.rec)).collect();
    let yj: Vec<Vec<f64>> = ps.iter().map(|pp| pp.rec.iter().map(|&i| sp.y[i]).collect()).collect();
    let mut pmap: std::collections::HashMap<Vec<u64>, usize> = std::collections::HashMap::new();
    let mut pid = vec![0usize; jn];
    let (mut pat_o, mut pat_z, mut pat_m): (Vec<Vec<usize>>, Vec<Vec<f64>>, Vec<Vec<usize>>) = (Vec::new(), Vec::new(), Vec::new());
    for j in 0..jn {
        if ps[j].o.is_empty() {
            return Err("a person has no observed occasions".into());
        }
        let mut key: Vec<u64> = ps[j].o.iter().map(|&o| o as u64).collect();
        key.extend(z2j[j].iter().map(|v| v.to_bits()));
        let pt = *pmap.entry(key).or_insert_with(|| {
            pat_o.push(ps[j].o.clone());
            pat_z.push(z2j[j].clone());
            pat_m.push(Vec::new());
            pat_o.len() - 1
        });
        pat_m[pt].push(j);
        pid[j] = pt;
    }
    let npat = pat_o.len();
    // Pattern sums (Nov 23), formed once: for each pattern and each pair (a, b) of its occasions,
    // M_ab = sum over the pattern's persons of z_a z_b' with z = (x, y) at that occasion. Then
    // sum_j X_j' W X_j and X_j' W y_j are sum_ab W[a, b] M_ab, and in two-level models the summed
    // residual scatter sum_j r_j r_j' (r = y - X gamma) is c' M_ab c with c = (-gamma, 1).
    // (The usual organization of multivariate-normal computations with missing data: Schafer,
    // 1997, works pattern by pattern.)
    let dxy = p + 1;
    let ddxy = dxy * dxy;
    let pat_mxy: Vec<Vec<f64>> = (0..npat)
        .map(|pt| {
            let m = pat_o[pt].len();
            let mut mm = vec![0.0; m * m * ddxy];
            for &j in &pat_m[pt] {
                let zr = |a: usize, r: usize| if r < p { xj[j][a + r * m] } else { yj[j][a] };
                for b in 0..m {
                    for a in 0..m {
                        let blk = &mut mm[(a + b * m) * ddxy..(a + b * m + 1) * ddxy];
                        for c in 0..dxy {
                            let zc = zr(b, c);
                            for r in 0..dxy {
                                blk[r + c * dxy] += zr(a, r) * zc;
                            }
                        }
                    }
                }
            }
            mm
        })
        .collect();
    // per pattern, sum_ab W[a, b] M_ab into a (p + 1) x (p + 1) buffer
    let wsum = |pt: usize, w: &[f64], out: &mut [f64]| {
        let m = pat_o[pt].len();
        let mm = &pat_mxy[pt];
        out.iter_mut().for_each(|v| *v = 0.0);
        for ab in 0..m * m {
            let wv = w[ab];
            for (o, v) in out.iter_mut().zip(&mm[ab * ddxy..(ab + 1) * ddxy]) {
                *o += wv * v;
            }
        }
    };
    let mut nocc = vec![0.0; tn];
    for &o in &sp.occ {
        nocc[o] += 1.0;
    }
    let st = sp.structure;
    let nv = match st {
        Struct::Loglinear => sp.nalpha,
        Struct::Ar1 => 2,
        Struct::Heterogeneous => tn,
        _ => 0,
    };
    let npar1 = match st {
        Struct::Unrestricted => tn * (tn + 1) / 2,
        Struct::Heterogeneous => tn,
        Struct::Homogeneous => 1,
        Struct::Loglinear => sp.nalpha,
        Struct::Ar1 => 2,
    };
    let npar = p + npar1 + q2 * (q2 + 1) / 2 + q3 * (q3 + 1) / 2;
    let nkeep = sp.iter / sp.thin;
    let mut draws = Vec::with_capacity(nkeep * npar);
    let mut uout = Vec::new();
    let mut nu_rows = 0;
    // state
    let mut delta = init.delta.clone();
    let mut s2t = init.s2t.clone();
    let mut vv = init.vv.clone();
    let mut t2 = init.t2.clone();
    let mut t3 = init.t3.clone();
    let mut a2: Vec<f64> = match &sp.tau2 { Some(TauPrior::HuangWand { a2, .. }) => a2.clone(), _ => Vec::new() };
    let mut a3: Vec<f64> = match &sp.tau3 { Some(TauPrior::HuangWand { a2, .. }) => a2.clone(), _ => Vec::new() };
    let mut ad: Vec<f64> = match &sp.delta_hw { Some((_, a)) => a.clone(), None => Vec::new() };
    let mut gam = vec![0.0; p];
    let mut u2 = vec![0.0; q2 * jn]; // coefficient-major: u2[a * J + j]
    let mut u3 = vec![0.0; q3 * kn];
    let mut have_th = false;
    let mut step = vec![0.3; nv.max(1)];
    let mut acc: Vec<f64> = vec![0.0; nv.max(1)];
    let mut nprop: f64 = 0.0;
    let nt2 = q2 * (q2 + 1) / 2;
    let mut jcov: Vec<f64> = Vec::new();
    let mut jsc: f64 = 2.38 / ((nv + nt2) as f64).sqrt();
    let mut jacc: f64 = 0.0;
    let mut hist: Vec<Vec<f64>> = Vec::new();
    let (mut acc_tot, mut prop_tot, mut jacc_tot, mut jprop_tot) = (0.0, 0.0, 0.0, 0.0);
    let mh = matches!(st, Struct::Loglinear | Struct::Ar1) || (st == Struct::Heterogeneous && q2 > 0);

    // residuals r_j = y_j - X_j gamma - Z3_j u3 (u2 excluded)
    let resid = |gam: &[f64], u3: &[f64], j: usize| -> Vec<f64> {
        let nj = ps[j].rec.len();
        (0..nj)
            .map(|a| {
                let mut v = yj[j][a];
                for c in 0..p {
                    v -= xj[j][a + c * nj] * gam[c];
                }
                for c in 0..q3 {
                    v -= z3j[j][a + c * nj] * u3[c * kn + ps[j].k];
                }
                v
            })
            .collect()
    };
    // V = Z2 T2 Z2' + R1[o, o] for each missing-data pattern (persons with the same occasions and the same
    // level-2 design rows share it: in HMLM the level-2 design is a function of the occasion)
    let vp = |r1: &[f64], t2: &[f64], pt: usize| -> Vec<f64> {
        let o = &pat_o[pt];
        let nj = o.len();
        let mut v = sub(r1, tn, o, o);
        if q2 > 0 {
            let z = &pat_z[pt];
            for c in 0..nj {
                for r in 0..nj {
                    let mut s = 0.0;
                    for a in 0..q2 {
                        for b in 0..q2 {
                            s += z[r + a * nj] * t2[a + b * q2] * z[c + b * nj];
                        }
                    }
                    v[r + c * nj] += s;
                }
            }
        }
        v
    };
    // marginal log-likelihood (u2 integrated out) given the summed residual scatter of each pattern
    let mll = |r1: &[f64], t2: &[f64], sp_: &[Vec<f64>]| -> f64 {
        let mut tot = 0.0;
        for pt in 0..pat_o.len() {
            let nj = pat_o[pt].len();
            let v = vp(r1, t2, pt);
            let l = match chol_lower(&v, nj) {
                Some(l) => l,
                None => return f64::NEG_INFINITY,
            };
            let vi = chol_inverse(&l, nj);
            let ld: f64 = (0..nj).map(|i| l[i + i * nj].ln()).sum();
            let tr: f64 = vi.iter().zip(&sp_[pt]).map(|(a, b)| a * b).sum();
            tot += -0.5 * (pat_m[pt].len() as f64 * 2.0 * ld + tr);
        }
        tot
    };
    let lp1 = |v: &[f64]| -> f64 {
        match st {
            Struct::Loglinear => -0.5 * v.iter().map(|a| a * a).sum::<f64>() / (sp.alpha_sd * sp.alpha_sd),
            Struct::Ar1 => lpr(&sp.sigma, v[0].exp()) + (1.0 - v[1].tanh().powi(2)).ln(),
            Struct::Heterogeneous => v.iter().map(|a| lpr(&sp.sigma, a.exp())).sum(),
            _ => 0.0,
        }
    };

    let total = sp.warmup + sp.iter;
    let mut kept = 0usize;
    // scratch reused across iterations and persons
    let mut wb: Vec<f64> = Vec::new();
    let mut ubuf = vec![0.0; q2];
    let mut axy = vec![0.0; ddxy];
    for it in 1..=total {
        // ---- 1. Metropolis steps on the level-1 parameters (and tau2), u2 integrated out ----
        if have_th && mh {
            let mut sj: Vec<Vec<f64>> = pat_o.iter().map(|o| vec![0.0; o.len() * o.len()]).collect();
            if q3 == 0 {
                // sum_j r_a r_b = c' M_ab c, c = (-gamma, 1)
                let cv: Vec<f64> = gam.iter().map(|g| -g).chain(std::iter::once(1.0)).collect();
                for pt in 0..npat {
                    let m = pat_o[pt].len();
                    for ab in 0..m * m {
                        let blk = &pat_mxy[pt][ab * ddxy..(ab + 1) * ddxy];
                        sj[pt][ab] = (0..dxy).map(|c| cv[c] * (0..dxy).map(|r| cv[r] * blk[r + c * dxy]).sum::<f64>()).sum();
                    }
                }
            } else {
                for j in 0..jn {
                    let r = resid(&gam, &u3, j);
                    let nj = r.len();
                    let sm = &mut sj[pid[j]];
                    for c in 0..nj {
                        for a in 0..nj {
                            sm[a + c * nj] += r[a] * r[c];
                        }
                    }
                }
            }
            if st == Struct::Heterogeneous {
                vv = s2t.iter().map(|v| v.ln()).collect();
            }
            let mut cur = mll(&l1.cov(&vv), &t2, &sj) + lp1(&vv);
            nprop += 1.0;
            for t in 0..nv {
                let mut v = vv.clone();
                v[t] += step[t] * rng.norm();
                let new = mll(&l1.cov(&v), &t2, &sj) + lp1(&v);
                prop_tot += 1.0;
                if new.is_finite() && rng.unif().ln() < new - cur {
                    vv = v;
                    cur = new;
                    acc[t] += 1.0;
                    acc_tot += 1.0;
                }
            }
            if st == Struct::Heterogeneous {
                s2t = vv.iter().map(|v| v.exp()).collect();
            }
            if it <= sp.warmup && it % 50 == 0 {
                for t in 0..nv {
                    step[t] *= (acc[t] / nprop - 0.44).exp();
                    acc[t] = 0.0;
                }
                nprop = 0.0;
            }
            if q2 > 0 {
                let tp2 = sp.tau2.as_ref().unwrap();
                let mut w0 = vv.clone();
                w0.extend(tl_of(&t2, q2).ok_or("tau2 is not positive definite")?);
                let dw = w0.len();
                let tgt = |w: &[f64]| -> f64 {
                    let tw = t_of(&w[nv..], q2);
                    mll(&l1.cov(&w[..nv]), &tw, &sj) + lp1(&w[..nv]) + lp_t2(tp2, &w[nv..], q2, &a2)
                };
                let mut cw = tgt(&w0);
                if jcov.is_empty() {
                    jcov = vec![0.0; dw * dw];
                    for i in 0..dw {
                        jcov[i + i * dw] = 0.01;
                    }
                }
                let rj = chol_lower(&jcov, dw).ok_or("the joint proposal covariance is not positive definite")?;
                for _ in 0..5 {
                    let z: Vec<f64> = (0..dw).map(|_| rng.norm()).collect();
                    let prop: Vec<f64> = (0..dw).map(|r| w0[r] + jsc * (0..=r).map(|c| rj[r + c * dw] * z[c]).sum::<f64>()).collect();
                    let nw = tgt(&prop);
                    jprop_tot += 1.0;
                    if nw.is_finite() && rng.unif().ln() < nw - cw {
                        w0 = prop;
                        cw = nw;
                        jacc += 0.2;
                        jacc_tot += 1.0;
                    }
                }
                vv = w0[..nv].to_vec();
                t2 = t_of(&w0[nv..], q2);
                if st == Struct::Heterogeneous {
                    s2t = vv.iter().map(|v| v.exp()).collect();
                }
                if it <= sp.warmup {
                    hist.push(w0.clone());
                    if it % 100 == 0 && hist.len() >= 100 {
                        let hn = hist.len() as f64;
                        let mean: Vec<f64> = (0..dw).map(|c| hist.iter().map(|h| h[c]).sum::<f64>() / hn).collect();
                        for c in 0..dw {
                            for r in 0..dw {
                                let s: f64 = hist.iter().map(|h| (h[r] - mean[r]) * (h[c] - mean[c])).sum();
                                jcov[r + c * dw] = s / (hn - 1.0) + if r == c { 1e-6 } else { 0.0 };
                            }
                        }
                        jsc *= (jacc / 100.0 - 0.25).exp();
                    }
                    if it % 100 == 0 {
                        jacc = 0.0;
                    }
                }
            }
        }
        // ---- 2. joint draw of gamma, u3 (u2 integrated out), then u2 ----
        let r1: Vec<f64> = match st {
            Struct::Unrestricted => delta.clone(),
            Struct::Homogeneous => {
                let mut m = vec![0.0; tn * tn];
                for t in 0..tn {
                    m[t + t * tn] = s2t[0];
                }
                m
            }
            Struct::Heterogeneous => {
                let mut m = vec![0.0; tn * tn];
                for t in 0..tn {
                    m[t + t * tn] = s2t[t];
                }
                m
            }
            _ => l1.cov(&vv),
        };
        let t2i = if q2 > 0 { chol_inverse(&chol_lower(&t2, q2).ok_or("tau2 is not positive definite")?, q2) } else { Vec::new() };
        let t3i = if q3 > 0 { chol_inverse(&chol_lower(&t3, q3).ok_or("tau3 is not positive definite")?, q3) } else { Vec::new() };
        let mut agg = vec![0.0; p * p];
        for i in 0..p {
            agg[i + i * p] = sp.gamma_prec;
        }
        let mut ag = vec![0.0; p];
        let mut bk = vec![vec![0.0; q3 * q3]; kn];
        let mut ck = vec![vec![0.0; p * q3]; kn];
        let mut bvk = vec![vec![0.0; q3]; kn];
        let mut vinv: Vec<Vec<f64>> = Vec::with_capacity(npat);
        for pt in 0..npat {
            let l = chol_lower(&vp(&r1, &t2, pt), pat_o[pt].len()).ok_or("a person's marginal covariance is not positive definite")?;
            vinv.push(chol_inverse(&l, pat_o[pt].len()));
        }
        for pt in 0..npat {
            wsum(pt, &vinv[pt], &mut axy);
            for c in 0..p {
                for r in 0..p {
                    agg[r + c * p] += axy[r + c * dxy];
                }
                ag[c] += axy[c + p * dxy];
            }
        }
        for j in 0..jn {
            let nj = ps[j].o.len();
            let vi = &vinv[pid[j]];
            if q3 > 0 {
                let k = ps[j].k;
                atwb_acc(&mut bk[k], &mut wb, &z3j[j], q3, vi, &z3j[j], q3, nj);
                atwb_acc(&mut ck[k], &mut wb, &xj[j], p, vi, &z3j[j], q3, nj);
                atwb_acc(&mut bvk[k], &mut wb, &z3j[j], q3, vi, &yj[j], 1, nj);
            }
        }
        // Schur complement over the level-3 units
        let mut lbk: Vec<Vec<f64>> = Vec::with_capacity(kn);
        if q3 > 0 {
            for k in 0..kn {
                sym_add(&mut bk[k], &t3i);
                let lb = chol_lower(&bk[k], q3).ok_or("a level-3 precision is not positive definite")?;
                let binv = chol_inverse(&lb, q3);
                // agg -= C B^-1 C', ag -= C B^-1 b
                let cb = crate::la::matmul(&ck[k], p, q3, &binv, q3);
                for c in 0..p {
                    for r in 0..p {
                        agg[r + c * p] -= (0..q3).map(|t| cb[r + t * p] * ck[k][c + t * p]).sum::<f64>();
                    }
                    ag[c] -= (0..q3).map(|t| cb[c + t * p] * bvk[k][t]).sum::<f64>();
                }
                lbk.push(lb);
            }
        }
        gam = gauss_draw(&agg, &ag, p, &mut rng).ok_or("the fixed effects' precision is not positive definite")?;
        if q3 > 0 {
            for k in 0..kn {
                let mut rr: Vec<f64> = (0..q3).map(|t| bvk[k][t] - (0..p).map(|c| ck[k][c + t * p] * gam[c]).sum::<f64>()).collect();
                fsolve(&lbk[k], q3, &mut rr);
                for v in rr.iter_mut() {
                    *v += rng.norm();
                }
                bsolve_t(&lbk[k], q3, &mut rr);
                for t in 0..q3 {
                    u3[t * kn + k] = rr[t];
                }
            }
        }
        // u2_j | gamma, u3: precision Z' R1oo^-1 Z + T2^-1 (one factor per pattern), mean from the residual
        let mut pfac: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
        if q2 > 0 {
            for pt in 0..npat {
                let o = &pat_o[pt];
                let nj = o.len();
                let lr = chol_lower(&sub(&r1, tn, o, o), nj).ok_or("a level-1 covariance block is not positive definite")?;
                let ri = chol_inverse(&lr, nj);
                let mut pr = atwb(&pat_z[pt], q2, &ri, &pat_z[pt], q2, nj);
                sym_add(&mut pr, &t2i);
                let lp = chol_lower(&pr, q2).ok_or("a level-2 precision is not positive definite")?;
                pfac.push((ri, lp));
            }
        }
        let mut e_all: Vec<Vec<f64>> = Vec::with_capacity(jn);
        for j in 0..jn {
            let r = resid(&gam, &u3, j);
            let nj = r.len();
            if q2 > 0 {
                let (ri, lp) = &pfac[pid[j]];
                let u = &mut ubuf;
                u.iter_mut().for_each(|v| *v = 0.0);
                atwb_acc(u, &mut wb, &z2j[j], q2, ri, &r, 1, nj);
                fsolve(lp, q2, u);
                for v in u.iter_mut() {
                    *v += rng.norm();
                }
                bsolve_t(lp, q2, u);
                for a in 0..q2 {
                    u2[a * jn + j] = u[a];
                }
                let e: Vec<f64> = (0..nj).map(|i| r[i] - (0..q2).map(|a| z2j[j][i + a * nj] * u[a]).sum::<f64>()).collect();
                e_all.push(e);
            } else {
                e_all.push(r);
            }
        }
        have_th = true;
        // ---- 3. the level-1 covariance ----
        match st {
            Struct::Unrestricted => {
                let mut s = vec![0.0; tn * tn];
                // the conditional distribution of the missing occasions given the observed ones,
                // B = D_mo D_oo^-1 and the Cholesky factor of D_mm - B D_om, depends only on the
                // pattern: computed once per pattern (Nov 23; it was once per person)
                let mut cond: Vec<Option<(Vec<f64>, Vec<f64>)>> = vec![None; npat];
                for j in 0..jn {
                    let pp = &ps[j];
                    let mut ef = vec![0.0; tn];
                    for (a, &o) in pp.o.iter().enumerate() {
                        ef[o] = e_all[j][a];
                    }
                    if !pp.mis.is_empty() && !pp.o.is_empty() {
                        let no = pp.o.len();
                        let nm = pp.mis.len();
                        if cond[pid[j]].is_none() {
                            let doo = sub(&delta, tn, &pp.o, &pp.o);
                            let dmo = sub(&delta, tn, &pp.mis, &pp.o);
                            let dmm = sub(&delta, tn, &pp.mis, &pp.mis);
                            let lo = chol_lower(&doo, no).ok_or("Delta is not positive definite")?;
                            let doi = chol_inverse(&lo, no);
                            let bm = crate::la::matmul(&dmo, nm, no, &doi, no); // nm x no
                            let mut vc = dmm.clone();
                            for c in 0..nm {
                                for r in 0..nm {
                                    vc[r + c * nm] -= (0..no).map(|t| bm[r + t * nm] * at(&dmo, nm, c, t)).sum::<f64>();
                                }
                            }
                            for c in 0..nm {
                                for r in 0..c {
                                    let m = 0.5 * (vc[r + c * nm] + vc[c + r * nm]);
                                    vc[r + c * nm] = m;
                                    vc[c + r * nm] = m;
                                }
                            }
                            let lc = chol_lower(&vc, nm).ok_or("a conditional covariance of missing occasions is not positive definite")?;
                            cond[pid[j]] = Some((bm, lc));
                        }
                        let (bm, lc) = cond[pid[j]].as_ref().unwrap();
                        let z: Vec<f64> = (0..nm).map(|_| rng.norm()).collect();
                        for (a, &m) in pp.mis.iter().enumerate() {
                            let mean: f64 = (0..no).map(|t| bm[a + t * nm] * e_all[j][t]).sum();
                            let noise: f64 = (0..=a).map(|c| lc[a + c * nm] * z[c]).sum();
                            ef[m] = mean + noise;
                        }
                    } else if pp.o.is_empty() {
                        let ld = chol_lower(&delta, tn).ok_or("Delta is not positive definite")?;
                        let z: Vec<f64> = (0..tn).map(|_| rng.norm()).collect();
                        for r in 0..tn {
                            ef[r] = (0..=r).map(|c| ld[r + c * tn] * z[c]).sum();
                        }
                    }
                    for c in 0..tn {
                        for r in 0..tn {
                            s[r + c * tn] += ef[r] * ef[c];
                        }
                    }
                }
                match &sp.delta_hw {
                    Some((dnu, da2)) => {
                        for t in 0..tn {
                            s[t + t * tn] += 2.0 * dnu / ad[t];
                        }
                        delta = riwish(dnu + tn as f64 - 1.0 + jn as f64, &s, tn, &mut rng)?;
                        let di = chol_inverse(&chol_lower(&delta, tn).ok_or("Delta is not positive definite")?, tn);
                        ad = (0..tn).map(|t| 1.0 / rgamma((dnu + tn as f64) / 2.0, dnu * di[t + t * tn] + 1.0 / da2[t], &mut rng)).collect();
                    }
                    None => {
                        sym_add(&mut s, &sp.delta_iw);
                        delta = riwish(tn as f64 + 1.0 + jn as f64, &s, tn, &mut rng)?;
                    }
                }
            }
            Struct::Heterogeneous => {
                let mut ss = vec![0.0; tn];
                for j in 0..jn {
                    for (a, &o) in ps[j].o.iter().enumerate() {
                        ss[o] += e_all[j][a] * e_all[j][a];
                    }
                }
                for t in 0..tn {
                    s2t[t] = sig_draw(&sp.sigma, ss[t], nocc[t], &mut rng);
                }
            }
            Struct::Homogeneous => {
                let ss: f64 = e_all.iter().flat_map(|e| e.iter()).map(|v| v * v).sum();
                s2t[0] = sig_draw(&sp.sigma, ss, n as f64, &mut rng);
            }
            _ => {}
        }
        // ---- 4. tau2, tau3 ----
        if q2 > 0 {
            let tp2 = sp.tau2.as_ref().unwrap();
            let uu = cross(&u2, q2, jn);
            t2 = draw_tau(tp2, &uu, q2, jn, &a2, &mut rng)?;
            if let TauPrior::HuangWand { .. } = tp2 {
                a2 = draw_aux(tp2, &t2, q2, &mut rng)?;
            }
        }
        if q3 > 0 {
            let tp3 = sp.tau3.as_ref().unwrap();
            let uu = cross(&u3, q3, kn);
            t3 = draw_tau(tp3, &uu, q3, kn, &a3, &mut rng)?;
            if let TauPrior::HuangWand { .. } = tp3 {
                a3 = draw_aux(tp3, &t3, q3, &mut rng)?;
            }
        }
        // ---- record ----
        if it > sp.warmup && (it - sp.warmup) % sp.thin == 0 {
            kept += 1;
            draws.extend_from_slice(&gam);
            match st {
                Struct::Unrestricted => lower_push(&delta, tn, &mut draws),
                Struct::Loglinear => draws.extend_from_slice(&vv),
                Struct::Ar1 => {
                    draws.push(vv[0].exp());
                    draws.push(vv[1].tanh());
                }
                _ => draws.extend_from_slice(&s2t),
            }
            if q2 > 0 {
                lower_push(&t2, q2, &mut draws);
            }
            if q3 > 0 {
                lower_push(&t3, q3, &mut draws);
            }
            if kept % sp.u_every == 0 {
                uout.extend_from_slice(&u2);
                uout.extend_from_slice(&u3);
                nu_rows += 1;
            }
        }
    }
    let acc_out = vec![
        if prop_tot > 0.0 { acc_tot / prop_tot } else { f64::NAN },
        if jprop_tot > 0.0 { jacc_tot / jprop_tot } else { f64::NAN },
    ];
    Ok(HmOut { draws, npar, nkeep: kept, u: uout, nu_rows, acc: acc_out, seconds: t0.elapsed().as_secs_f64() })
}

fn cross(u: &[f64], q: usize, units: usize) -> Vec<f64> {
    let mut m = vec![0.0; q * q];
    for a in 0..q {
        for b in 0..q {
            m[a + b * q] = (0..units).map(|i| u[a * units + i] * u[b * units + i]).sum();
        }
    }
    m
}

fn lower_push(t: &[f64], q: usize, out: &mut Vec<f64>) {
    for b in 0..q {
        for a in b..q {
            out.push(t[a + b * q]);
        }
    }
}

pub fn hmlm_run(sp: &HmSpec, inits: &[HmInit], cores: usize) -> Vec<Result<HmOut, String>> {
    crate::par::pool(cores.max(1)).install(|| inits.par_iter().map(|ini| hmlm_chain(sp, ini)).collect())
}
