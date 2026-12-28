// hlmsteps' compiled core (Rust, via extendr). Each kernel has a pure-R twin
// that stays in the package: options(hlmsteps.backend = "r") uses those, and they
// are used automatically when the package was built without a Rust toolchain.
// The R wrappers are in R/rust.R. All indices passed from R are 0-based.

// `!(x > 0.0)` is used on purpose throughout: unlike `x <= 0.0` it is also true for NaN,
// so a NaN pivot or variance is rejected rather than accepted.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use extendr_api::prelude::*;

mod agq;
mod agq_v2;
mod chan;
mod slap;
mod chan3;
mod par;
mod small;
mod fam;
mod gibbs;
mod hmlm;
mod hmml;
mod xc;
mod la;
mod pg;
mod rng;
mod sampler;
mod units;
mod prof;
#[allow(dead_code)] // (the app uses all of it; R uses the fit, cdf and quantiles)
mod logspline;
#[cfg(test)]
mod tests;

use agq::{par_map, Agq2, Agq3, Cases, Rule};
use fam::Fam;

fn us(v: &[i32]) -> Vec<usize> {
    v.iter().map(|&x| x as usize).collect()
}

/// HLMSTEPS_RUST_KERNELS=v1 selects the first (line-for-line) kernels, for comparison
fn use_v1() -> bool {
    std::env::var("HLMSTEPS_RUST_KERNELS").map(|v| v == "v1").unwrap_or(false)
}

/// TRUE when the compiled core is present
#[extendr]
fn rs_ok() -> bool {
    true
}

/// Two-level AGQ / Laplace / Laplace-6: log-likelihood of every level-2 unit
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_agq2(eta0: &[f64], y: &[f64], nt: &[f64], llc: &[f64], z: &[f64], q: i32, ord: &[i32], ptr: &[i32], ti: &[f64], ldt: f64, gx: &[f64], gw: &[f64], fam: i32, lap6: bool, cores: i32) -> Vec<f64> {
    let ord = us(ord);
    let ptr = us(ptr);
    let fm = Fam::from_code(fam);
    if !use_v1() {
        let c = ncores(cores);
        match q {
            1 => return agq_v2::agq2::<1>(eta0, y, nt, llc, z, &ord, &ptr, ti, ldt, gx, gw, fm, lap6, c),
            2 => return agq_v2::agq2::<2>(eta0, y, nt, llc, z, &ord, &ptr, ti, ldt, gx, gw, fm, lap6, c),
            3 => return agq_v2::agq2::<3>(eta0, y, nt, llc, z, &ord, &ptr, ti, ldt, gx, gw, fm, lap6, c),
            4 => return agq_v2::agq2::<4>(eta0, y, nt, llc, z, &ord, &ptr, ti, ldt, gx, gw, fm, lap6, c),
            5 => return agq_v2::agq2::<5>(eta0, y, nt, llc, z, &ord, &ptr, ti, ldt, gx, gw, fm, lap6, c),
            6 => return agq_v2::agq2::<6>(eta0, y, nt, llc, z, &ord, &ptr, ti, ldt, gx, gw, fm, lap6, c),
            _ => {}
        }
    }
    let k = Agq2 {
        cases: Cases { n: y.len(), y, nt, llc, fam: Fam::from_code(fam) },
        eta0,
        z,
        q: q as usize,
        ord: &ord,
        ptr: &ptr,
        ti,
        ldt,
        rule: Rule { x: gx, w: gw, nn: gw.len(), q: q as usize },
        lap6,
    };
    par_map(ptr.len() - 1, ncores(cores), |j| k.unit(j))
}

/// Three-level AGQ: log-likelihood of every level-3 unit (cases sorted by level-3,
/// then level-2 unit)
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_agq3(eta_f: &[f64], y: &[f64], nt: &[f64], llc: &[f64], z2: &[f64], z3: &[f64], q2: i32, q3: i32, kid_ptr: &[i32], sch_kid: &[i32], t2i: &[f64], ldt2: f64, t3i: &[f64], ldt3: f64, g2x: &[f64], g2w: &[f64], g3x: &[f64], g3w: &[f64], fam: i32, cores: i32) -> Vec<f64> {
    let kid_ptr = us(kid_ptr);
    let sch_kid = us(sch_kid);
    if !use_v1() {
        let (fm, c) = (Fam::from_code(fam), ncores(cores));
        macro_rules! v2 {
            ($a:literal, $b:literal) => {
                return agq_v2::agq3::<$a, $b>(eta_f, y, nt, llc, z2, z3, &kid_ptr, &sch_kid, t2i, ldt2, t3i, ldt3, g2x, g2w, g3x, g3w, fm, c)
            };
        }
        match (q2, q3) {
            (1, 1) => v2!(1, 1),
            (1, 2) => v2!(1, 2),
            (1, 3) => v2!(1, 3),
            (2, 1) => v2!(2, 1),
            (2, 2) => v2!(2, 2),
            (2, 3) => v2!(2, 3),
            (3, 1) => v2!(3, 1),
            (3, 2) => v2!(3, 2),
            (3, 3) => v2!(3, 3),
            _ => {}
        }
    }
    let k = Agq3 {
        cases: Cases { n: y.len(), y, nt, llc, fam: Fam::from_code(fam) },
        eta_f,
        z2,
        z3,
        q2: q2 as usize,
        q3: q3 as usize,
        kid_ptr: &kid_ptr,
        sch_kid: &sch_kid,
        t2i,
        ldt2,
        t3i,
        ldt3,
        rule2: Rule { x: g2x, w: g2w, nn: g2w.len(), q: q2 as usize },
        rule3: Rule { x: g3x, w: g3w, nn: g3w.len(), q: q3 as usize },
    };
    par_map(sch_kid.len() - 1, ncores(cores), |j| k.unit(j))
}

/// Polya-Gamma draws PG(b, c), with R's random number generator
#[extendr]
fn rs_rpg(b: &[i32], c: &[f64]) -> Vec<f64> {
    let mut rng = rng::RngScope::new();
    let n = b.len().max(c.len());
    (0..n).map(|i| pg::rpg(b[i % b.len()], c[i % c.len()], &mut rng)).collect()
}

/// Set up the Gibbs sampler's sparse joint draw (see gibbs.rs)
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_gibbs_setup(n: i32, m: i32, ci: &[i32], cj: &[i32], cx: &[f64], p: i32, q2: i32, j: i32, q3: i32, k: i32, prec: &[f64]) -> Result<ExternalPtr<gibbs::GibbsState>> {
    let st = gibbs::GibbsState::new(n as usize, m as usize, ci, cj, cx, p as usize, q2 as usize, j as usize, q3 as usize, k as usize, prec.to_vec()).map_err(Error::Other)?;
    Ok(ExternalPtr::new(st))
}

/// One joint draw of the fixed and random effects; list(theta, eta)
#[extendr]
fn rs_gibbs_draw(state: Robj, w: &[f64], wr: &[f64], t2i: &[f64], t3i: &[f64]) -> Result<List> {
    let st: ExternalPtr<gibbs::GibbsState> = state.try_into()?;
    let mut rng = rng::RngScope::new();
    let (th, eta) = st.draw(w, wr, t2i, t3i, &mut rng).map_err(Error::Other)?;
    Ok(list!(theta = th, eta = eta))
}

/// The same draw plus, for the Rao-Blackwellized Bayes factors, the fixed effects' conditional
/// posterior means and covariances with the random effects integrated out; list(theta, eta, rb)
#[extendr]
fn rs_gibbs_draw_m(state: Robj, w: &[f64], wr: &[f64], t2i: &[f64], t3i: &[f64]) -> Result<List> {
    let st: ExternalPtr<gibbs::GibbsState> = state.try_into()?;
    let mut rng = rng::RngScope::new();
    let mut ws = st.workspace();
    st.draw_into(&mut ws, w, wr, t2i, t3i, &mut rng).map_err(Error::Other)?;
    let p = st.n_fixed();
    let mut rb = vec![0.0; st.rb_width()];
    let (c, rest) = rb.split_at_mut(p);
    let (v, o) = rest.split_at_mut(p);
    st.fixed_moments(&mut ws, wr, c, v, o);
    Ok(list!(theta = ws.theta, eta = ws.eta, rb = rb))
}

/// thread count from R: at least 1 (a negative i32 cast to usize would wrap to ~2^64)
fn ncores(cores: i32) -> usize {
    cores.max(1) as usize
}

/// sigma^2 prior from its code (R: 0 uniform SD, 1 uniform variance, 2 inverse gamma with c(a, b))
fn sigma_prior(code: i32, ab: &[f64]) -> Result<sampler::SigmaPrior> {
    match code {
        0 => Ok(sampler::SigmaPrior::Uniform),
        1 => Ok(sampler::SigmaPrior::UniformVar),
        2 if ab.len() >= 2 => Ok(sampler::SigmaPrior::InvGamma(ab[0], ab[1])),
        _ => Err(Error::Other(format!("unknown sigma prior code {code} (or missing its two parameters)"))),
    }
}

fn tau_prior(code: i32, s: &[f64], nu: f64, a2: &[f64]) -> Option<sampler::TauPrior> {
    match code {
        0 => Some(sampler::TauPrior::Uniform),
        1 => Some(sampler::TauPrior::UniformVar),
        2 => Some(sampler::TauPrior::InvWishart(s.to_vec())),
        3 => Some(sampler::TauPrior::HuangWand { nu, a2: a2.to_vec() }),
        _ => None,
    }
}

/// The whole Gibbs sampler (sampler.rs): every chain, on up to `cores` threads, each
/// with its own xoshiro256++ stream. Per-chain inputs are stacked: seeds (hi, lo)
/// halves, s2, T2 (q2 x q2), T3, a2, a3, eta (N). Returns list(draws, u, seconds),
/// one element per chain.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_gibbs_run(state: Robj, fam: i32, off: &[f64], px: bool, theta0: &[f64], y: &[f64], nt: &[i32], kap: &[f64], p: i32, q2: i32, j: i32, q3: i32, k: i32,
                sig_code: i32, sig_ab: &[f64], tp2_code: i32, tp2_s: &[f64], tp2_nu: f64, tp2_a2: &[f64],
                tp3_code: i32, tp3_s: &[f64], tp3_nu: f64, tp3_a2: &[f64], warmup: i32, iter: i32, thin: i32, ukeep_every: i32,
                seeds: &[f64], s2: &[f64], t2: &[f64], t3: &[f64], a2: &[f64], a3: &[f64], eta: &[f64], cores: i32,
                asis: i32, z2: &[f64], g2: &[i32], z3: &[f64], g3: &[i32],
                sh_f: &[i32], sh_lev: &[i32], sh_a: &[i32], sh_v: &[f64], rr_a: &[i32], rr_b: &[i32], j2k: &[i32], nu2: f64, nu3: f64,
                w1: &[f64], lw2: &[f64], lw3: &[f64]) -> Result<List> {
    let g2u = us(g2);
    let g3u = us(g3);
    let j2ku = us(j2k);
    let st: ExternalPtr<gibbs::GibbsState> = state.try_into()?;
    let (q2u, q3u) = (q2 as usize, q3 as usize);
    let mut shifts = Vec::new();
    let mut pos = 0usize;
    for t in 0..sh_f.len() {
        let units = if sh_lev[t] == 2 { j as usize } else { k as usize };
        shifts.push(sampler::Shift { f: sh_f[t] as usize, level: sh_lev[t] as usize, a: sh_a[t] as usize, v: sh_v[pos..pos + units].to_vec() });
        pos += units;
    }
    let rr: Vec<(usize, usize)> = rr_a.iter().zip(rr_b).map(|(&a, &b)| (a as usize, b as usize)).collect();
    let sigma = sigma_prior(sig_code, sig_ab)?;
    let family = match fam {
        0 => sampler::Family::Normal,
        1 => sampler::Family::Logit,
        2 => sampler::Family::Poisson,
        _ => return Err(Error::Other(format!("unknown family code {fam}"))),
    };
    let sp = sampler::Spec {
        fam: family, off, px, y, nt, kap, p: p as usize, q2: q2u, j: j as usize, q3: q3u, k: k as usize, sigma,
        tp2: if q2u > 0 { Some(tau_prior(tp2_code, tp2_s, tp2_nu, tp2_a2).ok_or_else(|| Error::Other(format!("unknown tau prior code {tp2_code}")))?) } else { None },
        tp3: if q3u > 0 { Some(tau_prior(tp3_code, tp3_s, tp3_nu, tp3_a2).ok_or_else(|| Error::Other(format!("unknown tau prior code {tp3_code}")))?) } else { None },
        warmup: warmup as usize, iter: iter as usize, thin: thin.max(1) as usize, ukeep_every: ukeep_every.max(1) as usize,
        asis: (asis % 10).clamp(0, 2) as u8, mean_move: asis >= 10, nu2, nu3, z2, g2: &g2u, z3, g3: &g3u, shifts, rr, j2k: &j2ku,
        w1, lw2, lw3,
    };
    if (!w1.is_empty() && w1.len() != y.len()) || (!lw2.is_empty() && lw2.len() != j as usize) || (!lw3.is_empty() && lw3.len() != k as usize) {
        return Err(Error::Other("sampling weights of the wrong length".into()));
    }
    let nc = s2.len();
    let n = y.len();
    let inits: Vec<sampler::Init> = (0..nc).map(|c| sampler::Init {
        seed: ((seeds[2 * c] as u64) << 32) | (seeds[2 * c + 1] as u64),
        s2: s2[c],
        t2: t2[c * q2u * q2u..(c + 1) * q2u * q2u].to_vec(),
        t3: t3[c * q3u * q3u..(c + 1) * q3u * q3u].to_vec(),
        a2: if a2.is_empty() { Vec::new() } else { a2[c * q2u..(c + 1) * q2u].to_vec() },
        a3: if a3.is_empty() { Vec::new() } else { a3[c * q3u..(c + 1) * q3u].to_vec() },
        eta: eta[c * n..(c + 1) * n].to_vec(),
        theta0: if theta0.is_empty() { Vec::new() } else { let pp = theta0.len() / nc; theta0[c * pp..(c + 1) * pp].to_vec() },
    }).collect();
    let res = sampler::run_chains(&st, &sp, &inits, ncores(cores));
    let mut draws = Vec::new();
    let mut us = Vec::new();
    let mut secs = Vec::new();
    let mut acc = Vec::new();
    let mut lams = Vec::new();
    let mut rbs = Vec::new();
    for r in res {
        let o = r.map_err(Error::Other)?;
        draws.push(RMatrix::<f64>::new_matrix(o.nkeep, o.ncol, |r, c| o.keep[r * o.ncol + c]).into_robj());
        let w = (p as usize) * (p as usize + 3) / 2;
        let nr = o.rb.len().checked_div(w).unwrap_or(0);
        rbs.push(RMatrix::<f64>::new_matrix(nr, w, |r, c| o.rb[r * w + c]).into_robj());
        let nue = o.ukeep.len().checked_div(o.nu).unwrap_or(0);
        us.push(RMatrix::<f64>::new_matrix(o.nu, nue, |r, c| o.ukeep[r * nue + c]).into_robj());
        secs.push(o.seconds);
        acc.push(o.accept);
        lams.push(o.lam);
    }
    Ok(list!(draws = List::from_values(draws), u = List::from_values(us), seconds = secs, accept = List::from_values(acc), lambda = List::from_values(lams), rb = List::from_values(rbs)))
}

/// Self-check of the factor draw (tests): with weights w and inverse taus, returns
/// list(zz, qf, logdet, simplicial): qf = (theta - mean)' Q (theta - mean) must equal zz = z'z.
#[extendr]
fn rs_gibbs_check(state: Robj, w: &[f64], wr: &[f64], t2i: &[f64], t3i: &[f64], seed: f64) -> Result<List> {
    let st: ExternalPtr<gibbs::GibbsState> = state.try_into()?;
    let mut rng = rng::Xoshiro::new(seed as u64);
    let mut ws = st.workspace();
    st.factor(&mut ws, w, t2i, t3i).map_err(Error::Other)?;
    let ld = st.logdet(&ws);
    let zz = st.draw_from_factor(&mut ws, wr, t2i, t3i, &mut rng).map_err(Error::Other)?;
    let d: Vec<f64> = ws.theta.iter().zip(&ws.mean).map(|(a, b)| a - b).collect();
    let qf = st.qform(&ws, &d);
    Ok(list!(zz = zz, qf = qf, logdet = ld, simplicial = st.simplicial(), theta = ws.theta.clone(), mean = ws.mean.clone()))
}

/// Unit-by-unit weighted regressions: list(suff, beta (J x q), V (J x q^2), ssr)
#[extendr]
fn rs_unit_wls(z: &[f64], q: i32, w: &[f64], ys: &[f64], ord: &[i32], ptr: &[i32]) -> List {
    let u = units::unit_wls(z, ys.len(), q as usize, w, ys, &us(ord), &us(ptr));
    list!(suff = u.suff, beta = u.beta, V = u.v, ssr = u.ssr)
}

/// Two-level residual file: list(EB, PV, PVC, MD)
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_resid2(e: &[f64], z: &[f64], x: &[f64], q: i32, p: i32, ord: &[i32], ptr: &[i32], t: &[f64], s2: f64, vg: &[f64], wmat: &[f64], weighted: bool, cores: i32) -> List {
    let r = units::resid2(e, z, x, e.len(), q as usize, p as usize, &us(ord), &us(ptr), t, s2, vg, wmat, weighted, ncores(cores));
    list!(EB = r.eb, PV = r.pv, PVC = r.pvc, MD = r.md)
}

/// Three-level residual files: list(EB2, PV2, EB3, PV3)
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_resid3(e: &[f64], z2: &[f64], z3: &[f64], q2: i32, q3: i32, kid: &[i32], jn: i32, ord: &[i32], ptr: &[i32], t2: &[f64], t3: &[f64], s2: f64, cores: i32) -> List {
    let r = units::resid3(e, z2, z3, e.len(), q2 as usize, q3 as usize, &us(kid), jn as usize, &us(ord), &us(ptr), t2, t3, s2, ncores(cores));
    list!(EB2 = r.eb2, PV2 = r.pv2, EB3 = r.eb3, PV3 = r.pv3)
}

/// Bayesian HMLM / HMLM2 (hmlm.rs): every chain on up to `cores` threads. structure: 0 unrestricted,
/// 1 heterogeneous, 2 homogeneous, 3 log-linear, 4 AR(1). Indices are 0-based. Per-chain starting values
/// are stacked (delta T x T, s2t, vv, T2, T3). Returns list(draws, u, accept, seconds), one per chain.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_hmlm_run(structure: i32, y: &[f64], x: &[f64], p: i32, z2: &[f64], q2: i32, z3: &[f64], q3: i32, occ: &[i32], tn: i32,
               g2: &[i32], j: i32, g3: &[i32], k: i32, cv: &[f64], nalpha: i32, gamma_prec: f64, sig_code: i32, sig_ab: &[f64],
               tp2_code: i32, tp2_s: &[f64], tp2_nu: f64, tp2_a2: &[f64], tp3_code: i32, tp3_s: &[f64], tp3_nu: f64, tp3_a2: &[f64],
               delta_hw: bool, dnu: f64, da2: &[f64], delta_iw: &[f64], alpha_sd: f64, warmup: i32, iter: i32, thin: i32, u_every: i32,
               seeds: &[f64], delta: &[f64], s2t: &[f64], vv: &[f64], t2: &[f64], t3: &[f64], cores: i32) -> Result<List> {
    let st = match structure {
        0 => hmlm::Struct::Unrestricted,
        1 => hmlm::Struct::Heterogeneous,
        2 => hmlm::Struct::Homogeneous,
        3 => hmlm::Struct::Loglinear,
        4 => hmlm::Struct::Ar1,
        _ => return Err(Error::Other(format!("unknown level-1 covariance structure code {structure}"))),
    };
    let sigma = match sig_code {
        0 => hmlm::SigPrior::Uniform,
        1 => hmlm::SigPrior::UniformVar,
        2 if sig_ab.len() >= 2 => hmlm::SigPrior::InvGamma(sig_ab[0], sig_ab[1]),
        _ => return Err(Error::Other(format!("unknown sigma prior code {sig_code}"))),
    };
    let (q2u, q3u, tnu) = (q2 as usize, q3 as usize, tn as usize);
    let sp = hmlm::HmSpec {
        structure: st, n: y.len(), p: p as usize, q2: q2u, q3: q3u, tn: tnu, y: y.to_vec(), x: x.to_vec(), z2: z2.to_vec(), z3: z3.to_vec(),
        occ: us(occ), g2: us(g2), g3: us(g3), j: j as usize, k: k as usize, cv: cv.to_vec(), nalpha: nalpha as usize, gamma_prec, sigma,
        tau2: if q2u > 0 { Some(tau_prior(tp2_code, tp2_s, tp2_nu, tp2_a2).ok_or_else(|| Error::Other(format!("unknown tau prior code {tp2_code}")))?) } else { None },
        tau3: if q3u > 0 { Some(tau_prior(tp3_code, tp3_s, tp3_nu, tp3_a2).ok_or_else(|| Error::Other(format!("unknown tau prior code {tp3_code}")))?) } else { None },
        delta_iw: delta_iw.to_vec(), delta_hw: if delta_hw { Some((dnu, da2.to_vec())) } else { None }, alpha_sd,
        warmup: warmup as usize, iter: iter as usize, thin: thin.max(1) as usize, u_every: u_every.max(1) as usize,
    };
    let nc = seeds.len() / 2;
    let chunk = |v: &[f64], c: usize| -> Vec<f64> { if v.is_empty() { Vec::new() } else { let m = v.len() / nc; v[c * m..(c + 1) * m].to_vec() } };
    let inits: Vec<hmlm::HmInit> = (0..nc).map(|c| hmlm::HmInit {
        seed: ((seeds[2 * c] as u64) << 32) | (seeds[2 * c + 1] as u64),
        delta: chunk(delta, c), s2t: chunk(s2t, c), vv: chunk(vv, c), t2: chunk(t2, c), t3: chunk(t3, c),
    }).collect();
    let res = hmlm::hmlm_run(&sp, &inits, ncores(cores));
    let (mut draws, mut uu, mut acc, mut secs) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for r in res {
        let o = r.map_err(Error::Other)?;
        draws.push(RMatrix::<f64>::new_matrix(o.nkeep, o.npar, |r, c| o.draws[r * o.npar + c]).into_robj());
        let w = o.u.len().checked_div(o.nu_rows).unwrap_or(0);
        uu.push(RMatrix::<f64>::new_matrix(o.nu_rows, w, |r, c| o.u[r * w + c]).into_robj());
        acc.push(o.acc.clone());
        secs.push(o.seconds);
    }
    Ok(list!(draws = List::from_values(draws), u = List::from_values(uu), accept = List::from_values(acc), seconds = secs))
}

/// Bayesian HCM3 / HLMHCM (xc.rs): any number of classifications (qs[f], us[f]) of random effects,
/// C given as triplets. Per-level priors: tau_code[f]; IW scales (q x q) and HW scales (A^2, q)
/// concatenated over the levels that have them. Per-chain starting values stacked: s2, T's
/// (sum q^2), HW auxiliaries, eta (N). Returns list(draws, u, accept, seconds), one per chain.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_xc_run(logit: bool, y: &[f64], nt: &[i32], kap: &[f64], p: i32, ci: &[i32], cj: &[i32], cx: &[f64], m: i32, prec: &[f64],
             qs: &[i32], units: &[i32], sig_code: i32, sig_ab: &[f64], tau_code: &[i32], tau_s: &[f64], tau_nu: &[f64], tau_a2: &[f64],
             interweave: bool, warmup: i32, iter: i32, thin: i32, ukeep_every: i32,
             seeds: &[f64], s2: &[f64], t: &[f64], a: &[f64], eta: &[f64], cores: i32) -> Result<List> {
    let n = y.len();
    let lv: Vec<(usize, usize)> = qs.iter().zip(units).map(|(&q, &u)| (q as usize, u as usize)).collect();
    if lv.is_empty() {
        return Err(Error::Other("no random effects".into()));
    }
    let (q2, j) = lv[0];
    let (q3, k) = if lv.len() > 1 { lv[1] } else { (0, 0) };
    let extra: Vec<(usize, usize)> = lv.iter().skip(2).cloned().collect();
    let st = gibbs::GibbsState::new_x(n, m as usize, ci, cj, cx, p as usize, q2, j, q3, k, &extra, prec.to_vec()).map_err(Error::Other)?;
    let (mut os, mut oa) = (0usize, 0usize);
    let mut taus = Vec::new();
    for (f, &(q, _)) in lv.iter().enumerate() {
        let s_f = if tau_code[f] == 2 { let v = &tau_s[os..os + q * q]; os += q * q; v.to_vec() } else { Vec::new() };
        let a_f = if tau_code[f] == 3 { let v = &tau_a2[oa..oa + q]; oa += q; v.to_vec() } else { Vec::new() };
        taus.push(tau_prior(tau_code[f], &s_f, tau_nu[f], &a_f).ok_or_else(|| Error::Other("unknown tau prior".into()))?);
    }
    let sigma = sigma_prior(sig_code, sig_ab)?;
    let sp = xc::XcSpec { logit, y, nt, kap, p: p as usize, levels: lv.clone(), sigma, taus, interweave,
                          warmup: warmup as usize, iter: iter as usize, thin: thin.max(1) as usize, ukeep_every: ukeep_every.max(1) as usize };
    let nc = s2.len();
    let tq: usize = lv.iter().map(|&(q, _)| q * q).sum();
    let aq: usize = lv.iter().enumerate().map(|(f, &(q, _))| if tau_code[f] == 3 { q } else { 0 }).sum();
    let inits: Vec<xc::XcInit> = (0..nc).map(|c| {
        let mut tt = Vec::new();
        let mut aa = Vec::new();
        let (mut o1, mut o2) = (c * tq, c * aq);
        for (f, &(q, _)) in lv.iter().enumerate() {
            tt.push(t[o1..o1 + q * q].to_vec());
            o1 += q * q;
            if tau_code[f] == 3 { aa.push(a[o2..o2 + q].to_vec()); o2 += q; } else { aa.push(Vec::new()); }
        }
        xc::XcInit { seed: ((seeds[2 * c] as u64) << 32) | (seeds[2 * c + 1] as u64), s2: s2[c], t: tt, a: aa, eta: eta[c * n..(c + 1) * n].to_vec() }
    }).collect();
    let res = xc::xc_run(&st, &sp, &inits, ncores(cores));
    let (mut draws, mut uu, mut acc, mut secs) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut rbs = Vec::new();
    for r in res {
        let o = r.map_err(Error::Other)?;
        draws.push(RMatrix::<f64>::new_matrix(o.nkeep, o.ncol, |r, c| o.keep[r * o.ncol + c]).into_robj());
        let w = (p as usize) * (p as usize + 3) / 2;
        let nr = o.rb.len().checked_div(w).unwrap_or(0);
        rbs.push(RMatrix::<f64>::new_matrix(nr, w, |r, c| o.rb[r * w + c]).into_robj());
        let wdt = o.u.len().checked_div(o.nu).unwrap_or(0);
        uu.push(RMatrix::<f64>::new_matrix(o.nu, wdt, |r, c| o.u[r * wdt + c]).into_robj());
        acc.push(o.accept.clone());
        secs.push(o.seconds);
    }
    Ok(list!(draws = List::from_values(draws), u = List::from_values(uu), accept = List::from_values(acc), seconds = secs, rb = List::from_values(rbs)))
}

/// HMLM2's ML deviance pieces from the missing-data-pattern sums (R twin: .hm_dev_pat).
/// Returns c(vec(A), sum of log|S|), or NULL when T3 or a unit's S is not positive definite.
#[extendr]
fn rs_hm_agg3(g: &[f64], nrow: i32, w: &[f64], start: &[i32], d: i32, p: i32, q3: i32, t3: &[f64]) -> Robj {
    let start = us(start);
    match hmml::agg3(g, nrow as usize, w, &start, d as usize, p as usize, q3 as usize, t3) {
        Ok(r) => {
            let mut v = r.a;
            v.push(r.ld);
            Robj::from(v)
        }
        Err(_) => Robj::from(()),
    }
}


/// the channel family from its codes (R/chan.R: .chan_fam_code, .chan_link_code)
fn chan_family(fam: i32, link: i32) -> chan::Family {
    let l = match link {
        1 => chan::Link::Probit,
        2 => chan::Link::Cloglog,
        _ => chan::Link::Logit,
    };
    match fam {
        1 => chan::Family::Ordinal(l),
        2 => chan::Family::Poisson,
        3 => chan::Family::Nominal,
        4 => chan::Family::NegBin,
        5 => chan::Family::Zip,
        6 => chan::Family::Zinb,
        _ => chan::Family::Binary(l),
    }
}

/// Two-level channel models by adaptive quadrature at the units' posterior modes (R/chan.R)
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_chan_fit(fam: i32, link: i32, nch: i32, nf: i32, q: i32, y: &[f64], nt: &[f64], kind: &[i32], w1: &[f64], c0: &[f64], jf: &[f64], jv: &[f64], ptr: &[i32], w2: &[f64],
               fixed0: &[f64], phi0: &[f64], gx: &[f64], gw: &[f64], diag: bool, maxit: i32, tol: f64, exact: bool) -> List {
    let d = chan::Data {
        fam: chan_family(fam, link),
        nch: nch as usize,
        nf: nf as usize,
        q: q as usize,
        y: y.to_vec(),
        nt: nt.to_vec(),
        kind: kind.iter().map(|&k| k as u8).collect(),
        w1: w1.to_vec(),
        c0: c0.to_vec(),
        jf: jf.to_vec(),
        jv: jv.to_vec(),
        ptr: ptr.iter().map(|&p| p as usize).collect(),
        w2: w2.to_vec(),
    };
    match chan::fit_x(&d, fixed0, phi0, gx, gw, diag, maxit as usize, tol, exact) {
        Ok(f) => list!(fixed = f.fixed, phi = f.phi, ll = f.ll, vcov = f.vcov.unwrap_or_default(), scores = f.scores,
                       robust = f.robust.unwrap_or_default(), boundary = f.boundary, mean = f.mean, cov = f.cov,
                       mode = f.mode, iterations = f.iterations as i32, converged = f.converged, max_grad = f.max_grad),
        Err(e) => list!(error = e),
    }
}

/// Three-level channel models by nested adaptive quadrature (R/chan3.R)
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_chan3_fit(fam: i32, link: i32, nch: i32, nf: i32, y: &[f64], nt: &[f64], kind: &[i32], c0: &[f64], jf: &[f64], q2: i32, q3: i32,
                z2: &[f64], z3: &[f64], kid_ptr: &[i32], sch_ptr: &[i32], par0: &[f64], free: &[i32], g2x: &[f64], g2w: &[f64],
                g3x: &[f64], g3w: &[f64], maxit: i32, b0: &[f64]) -> List {
    let d = chan3::Data3 {
        fam: chan_family(fam, link),
        nch: nch as usize,
        nf: nf as usize,
        y: y.to_vec(),
        nt: nt.to_vec(),
        kind: kind.iter().map(|&k| k as u8).collect(),
        c0: c0.to_vec(),
        jf: jf.to_vec(),
        q2: q2 as usize,
        q3: q3 as usize,
        z2: z2.to_vec(),
        z3: z3.to_vec(),
        kid_ptr: kid_ptr.iter().map(|&p| p as usize).collect(),
        sch_ptr: sch_ptr.iter().map(|&p| p as usize).collect(),
    };
    let fr: Vec<bool> = free.iter().map(|&x| x != 0).collect();
    let b0 = if b0.is_empty() { None } else { Some(b0) };
    match chan3::fit(&d, par0, &fr, (g2x, g2w), (g3x, g3w), maxit as usize, b0) {
        Ok(f) => list!(par = f.par, ll = f.ll, vcov_par = f.vcov_par.unwrap_or_default(), iterations = f.iterations as i32, converged = f.converged, max_grad = f.max_grad),
        Err(e) => list!(error = e),
    }
}

/// The nested quadrature's log-likelihood and gradient at par (R/chan3.R's .chan3_llg): `exact`
/// 0 the score with the adaptation held fixed, 1 the gradient of the approximation itself
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_chan3_llg(fam: i32, link: i32, nch: i32, nf: i32, y: &[f64], nt: &[f64], kind: &[i32], c0: &[f64], jf: &[f64], q2: i32, q3: i32,
                z2: &[f64], z3: &[f64], kid_ptr: &[i32], sch_ptr: &[i32], par: &[f64], g2x: &[f64], g2w: &[f64],
                g3x: &[f64], g3w: &[f64], exact: i32) -> List {
    let d = chan3::Data3 {
        fam: chan_family(fam, link),
        nch: nch as usize,
        nf: nf as usize,
        y: y.to_vec(),
        nt: nt.to_vec(),
        kind: kind.iter().map(|&k| k as u8).collect(),
        c0: c0.to_vec(),
        jf: jf.to_vec(),
        q2: q2 as usize,
        q3: q3 as usize,
        z2: z2.to_vec(),
        z3: z3.to_vec(),
        kid_ptr: kid_ptr.iter().map(|&p| p as usize).collect(),
        sch_ptr: sch_ptr.iter().map(|&p| p as usize).collect(),
    };
    let (z2g, lw2) = chan3::grid(g2x, g2w, q2 as usize);
    let (z3g, lw3) = chan3::grid(g3x, g3w, q3 as usize);
    match d.loglik_grad_x(par, &z2g, &lw2, &z3g, &lw3, exact != 0) {
        Ok((ll, g)) => list!(ll = ll, grad = g),
        Err(e) => list!(error = e),
    }
}

/// Starting values: the channel model without random effects (R/chan.R)
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_chan_fixed_start(fam: i32, link: i32, nch: i32, nf: i32, y: &[f64], nt: &[f64], kind: &[i32], w1: &[f64], c0: &[f64], jf: &[f64], ptr: &[i32], w2: &[f64], b0: &[f64]) -> Vec<f64> {
    let d = chan::Data {
        fam: chan_family(fam, link),
        nch: nch as usize,
        nf: nf as usize,
        q: 0,
        y: y.to_vec(),
        nt: nt.to_vec(),
        kind: kind.iter().map(|&k| k as u8).collect(),
        w1: w1.to_vec(),
        c0: c0.to_vec(),
        jf: jf.to_vec(),
        jv: Vec::new(),
        ptr: ptr.iter().map(|&p| p as usize).collect(),
        w2: w2.to_vec(),
    };
    chan::fixed_start(&d, b0, 100)
}

/// The sparse Laplace fit (slap.rs) for crossed and multiple-membership models: Z as CSR
/// (zp, zj, zx) over the channel rows, classes (cq, cj); an error comes back as list(error =)
#[extendr]
fn rs_slap_fit(fam: i32, link: i32, nch: i32, nf: i32, y: &[f64], nt: &[f64], kind: &[i32], w1: &[f64], c0: &[f64], jf: &[f64],
               zp: &[i32], zj: &[i32], zx: &[f64], cq: &[i32], cj: &[i32], fixed0: &[f64], diag: &[i32], maxit: i32) -> List {
    let d = slap::SData {
        fam: chan_family(fam, link),
        nch: nch as usize,
        nf: nf as usize,
        y: y.to_vec(),
        nt: nt.to_vec(),
        kind: kind.iter().map(|&k| k as u8).collect(),
        w1: w1.to_vec(),
        c0: c0.to_vec(),
        jf: jf.to_vec(),
        zp: zp.iter().map(|&p| p as usize).collect(),
        zi: zj.iter().map(|&p| p as usize).collect(),
        zx: zx.to_vec(),
        classes: cq.iter().zip(cj).map(|(&q, &j)| (q as usize, j as usize)).collect(),
    };
    let dg: Vec<bool> = diag.iter().map(|&b| b != 0).collect();
    match slap::fit(&d, fixed0, &dg, maxit as usize) {
        Ok(f) => list!(fixed = f.fixed, tau = List::from_values(f.tau.iter().map(|t| Robj::from(t.clone()))), ll = f.ll,
                       vcov = f.vcov.unwrap_or_default(), vcov_par = f.vcov_par.unwrap_or_default(), u = f.u, v = f.v,
                       iterations = f.iterations as i32, converged = f.converged, max_grad = f.max_grad, par = f.par),
        Err(e) => list!(error = e),
    }
}

/// The sampler's state for snuts(): the design and its sparse structure (slap.rs)
#[extendr]
fn rs_slap_setup(fam: i32, link: i32, nch: i32, nf: i32, y: &[f64], nt: &[f64], kind: &[i32], w1: &[f64], c0: &[f64], jf: &[f64],
                 zp: &[i32], zj: &[i32], zx: &[f64], cq: &[i32], cj: &[i32]) -> Result<ExternalPtr<slap::State>> {
    let d = slap::SData {
        fam: chan_family(fam, link),
        nch: nch as usize,
        nf: nf as usize,
        y: y.to_vec(),
        nt: nt.to_vec(),
        kind: kind.iter().map(|&k| k as u8).collect(),
        w1: w1.to_vec(),
        c0: c0.to_vec(),
        jf: jf.to_vec(),
        zp: zp.iter().map(|&p| p as usize).collect(),
        zi: zj.iter().map(|&p| p as usize).collect(),
        zx: zx.to_vec(),
        classes: cq.iter().zip(cj).map(|(&q, &j)| (q as usize, j as usize)).collect(),
    };
    let sys = slap::Sys::new(&d).map_err(Error::Other)?;
    Ok(ExternalPtr::new(slap::State { d, sys }))
}

/// The Laplace approximation and its analytic gradient in the outer parameters (slap.rs's
/// lgrad()), at the mode found from `start`
#[extendr]
fn rs_slap_lgrad(state: Robj, par: &[f64], start: &[f64]) -> Result<List> {
    let st: ExternalPtr<slap::State> = state.try_into()?;
    let (ll, v, g) = slap::lgrad(&st.d, &st.sys, par, start).map_err(Error::Other)?;
    Ok(list!(ll = ll, v = v, grad = g))
}

/// The log posterior and its gradient for snuts() (slap.rs's logpost())
#[extendr]
fn rs_slap_logpost(state: Robj, x: &[f64], sd_fixed: f64) -> Result<List> {
    let st: ExternalPtr<slap::State> = state.try_into()?;
    let mut g = vec![0.0; x.len()];
    let lp = slap::logpost(&st.d, &st.sys, x, sd_fixed, &mut g);
    Ok(list!(lp = lp, grad = g))
}

struct RSrng(rng::RngScope);
impl slap::SRng for RSrng {
    fn unif(&mut self) -> f64 {
        rng::Rng::unif(&mut self.0)
    }
    fn norm(&mut self) -> f64 {
        rng::Rng::norm(&mut self.0)
    }
}

/// snuts(): the sampler (slap.rs's snuts()) with R's generator, so set.seed() fixes the chains
#[extendr]
fn rs_snuts(state: Robj, par: &[f64], v: &[f64], vcov_par: &[f64], chains: i32, iter: i32, warmup: i32, sd_fixed: f64, adapt_delta: f64, max_treedepth: i32) -> Result<List> {
    let st: ExternalPtr<slap::State> = state.try_into()?;
    let s = slap::SnutsSettings { chains: chains as usize, iter: iter as usize, warmup: warmup as usize, sd_fixed, adapt_delta, max_treedepth: max_treedepth as usize };
    let mut r = RSrng(rng::RngScope::new());
    let o = slap::snuts(&st.d, &st.sys, par, v, vcov_par, &s, &mut r).map_err(Error::Other)?;
    let td: Vec<f64> = o.treedepth.iter().map(|&x| x as f64).collect();
    Ok(list!(draws = o.draws, npar = o.npar as i32, keep = o.keep as i32, stepsize = o.stepsize, divergent = o.divergent as i32, treedepth = td, accept = o.accept, leapfrog = o.leapfrog as i32, dim = o.dim as i32, boundary = o.boundary))
}

/// .profile() for linear and PQL working models (R/fit.R); prof.rs
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_profile(oof: &[f64], zz: &[f64], zo: &[f64], jn: i32, m: i32, q2: i32, l2: &[f64], p: i32, q3: i32, l3: &[f64], top: &[i32], kn: i32) -> List {
    match prof::profile(oof, zz, zo, jn as usize, m as usize, q2 as usize, l2, p as usize, q3 as usize, l3, &us(top), kn as usize) {
        Some(f) => list!(ok = true, ld = f.ld, xmx = f.xmx, xmy = f.xmy, ymy = f.ymy),
        None => list!(ok = false),
    }
}

/// Two-level PQL's empirical Bayes step (R/bernoulli.R); prof.rs. Empty if singular.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_pql_eb2(e: &[f64], z: &[f64], q: i32, w: &[f64], pw1: &[f64], pw2: &[f64], t2: &[f64], s2: f64, ord: &[i32], ptr: &[i32]) -> Vec<f64> {
    prof::pql_eb2(e, z, e.len(), q as usize, w, pw1, pw2, t2, s2, &us(ord), &us(ptr)).unwrap_or_default()
}

/// Logspline density estimation (logspline.rs, a port of the CRAN package logspline's
/// algorithm; R twin .logspline_r()). bounds: (has lower, lower, has upper, upper). Returns
/// list(code, message, knots, coef, logl (rows: knots, A/D, loglik), maxknots, penalty, mind,
/// not_all); code 0 when it fitted.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_logspline(x: &[f64], bounds: &[f64], maxknots: i32, knots: &[f64], nknots: i32, penalty: f64, mind: i32) -> List {
    let opt = logspline::LsOptions {
        lbound: if bounds[0] > 0.5 { Some(bounds[1]) } else { None },
        ubound: if bounds[2] > 0.5 { Some(bounds[3]) } else { None },
        maxknots: maxknots.max(0) as usize,
        knots: if knots.is_empty() { None } else { Some(knots.to_vec()) },
        nknots: nknots.max(0) as usize,
        penalty: if penalty >= 0.0 { Some(penalty) } else { None },
        mind: if mind > 0 { Some(mind as usize) } else { None },
    };
    match logspline::logspline(x, &opt) {
        Ok(f) => {
            let mut coef = vec![f.coef_pol[0], f.coef_pol[1]];
            coef.extend_from_slice(&f.coef_kts);
            let nl = f.logl.len();
            let lm = RMatrix::<f64>::new_matrix(nl, 3, |r, c| match c { 0 => f.logl[r].0 as f64, 1 => f.logl[r].1 as f64, _ => f.logl[r].2 });
            list!(code = 0i32, message = "", knots = f.knots, coef = coef, logl = lm, maxknots = f.maxknots as i32, penalty = f.penalty,
                  mind = f.mind as i32, not_all = f.not_all_fitted)
        }
        Err(e) => list!(code = e.code, message = e.message),
    }
}

/// A logspline fit's distribution function (what = 1) or quantiles (what = 0) at q
#[extendr]
fn rs_logspline_pq(knots: &[f64], coef: &[f64], bounds: &[f64], q: &[f64], what: i32) -> Vec<f64> {
    let f = logspline::Logspline {
        knots: knots.to_vec(),
        coef_pol: [coef[0], coef[1]],
        coef_kts: coef[2..].to_vec(),
        logl: Vec::new(),
        maxknots: 0,
        penalty: 0.0,
        bound: (bounds[0] > 0.5, bounds[1], bounds[2] > 0.5, bounds[3]),
        samples: 0,
        range: (0.0, 0.0),
        mind: 0,
        not_all_fitted: false,
    };
    if what == 1 { f.cdf(q) } else { f.quantile(q) }
}

extendr_module! {
    mod hlmsteps;
    fn rs_ok;
    fn rs_agq2;
    fn rs_agq3;
    fn rs_rpg;
    fn rs_gibbs_setup;
    fn rs_gibbs_draw;
    fn rs_gibbs_draw_m;
    fn rs_gibbs_run;
    fn rs_gibbs_check;
    fn rs_unit_wls;
    fn rs_resid2;
    fn rs_resid3;
    fn rs_hmlm_run;
    fn rs_xc_run;
    fn rs_hm_agg3;
    fn rs_chan_fit;
    fn rs_chan_fixed_start;
    fn rs_chan3_fit;
    fn rs_chan3_llg;
    fn rs_slap_fit;
    fn rs_slap_setup;
    fn rs_slap_logpost;
    fn rs_slap_lgrad;
    fn rs_snuts;
    fn rs_profile;
    fn rs_pql_eb2;
    fn rs_logspline;
    fn rs_logspline_pq;
}
