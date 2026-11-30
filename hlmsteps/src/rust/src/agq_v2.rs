// Adaptive quadrature, written for Rust rather than translated from R (v2).
// Same likelihood as agq.rs (v1, kept for more than three random effects per level),
// computed differently:
//
// * The number of random effects per level is a compile-time constant (const
//   generics, Q <= 3 at three levels and Q <= 6 at two; see small.rs): per-unit vectors and matrices are stack arrays,
//   loops unroll, and the hot loops index nothing that could be out of bounds.
// * Each unit's cases are gathered once per evaluation into one contiguous slice of
//   small structs (y, eta0, trials, constant, z), iterated with zip: no index
//   indirection per case.
// * No allocation per unit: each task's scratch buffers come from map_init and are
//   reused (par.rs), on a persistent work-stealing pool.
// * Newton for each unit's mode is damped (step halving until the log posterior does
//   not decrease; Nocedal & Wright, 2006, ch. 3). The undamped iteration of v1 and of
//   the R code 2-cycles for some EG children; this one converges for all of them, and
//   the evaluation it needs anyway gives the next iteration's gradient and Hessian.
//
// The results agree with v1 and with the R code to rounding (to 1e-9 or so for the
// few units where the undamped iteration cycled, now centred at the true mode).

use crate::fam::{logsumexp, Fam};
use crate::par::map_units;
use crate::small::*;
use std::f64::consts::{LN_2, PI, SQRT_2};

#[derive(Clone, Copy)]
pub struct Case<const Q: usize> {
    pub y: f64,
    pub eta0: f64,
    pub nt: f64,
    pub llc: f64,
    pub z: V<Q>,
}

/// gradient and negative Hessian of one unit's log posterior at u, and (with need_f)
/// its value, up to a constant; the fitted means go to pr
#[inline]
fn eval_unit<const Q: usize>(cs: &[Case<Q>], fam: Fam, ti: &M<Q>, u: &V<Q>, pr: &mut [f64], need_f: bool) -> (f64, V<Q>, M<Q>) {
    let tu = matvec(ti, u);
    let mut f = -0.5 * dot(&tu, u);
    let mut g: V<Q> = std::array::from_fn(|a| -tu[a]);
    let mut h = *ti;
    for (c, p) in cs.iter().zip(pr.iter_mut()) {
        let e = c.eta0 + dot(&c.z, u);
        let (m, v) = if need_f {
            let (l, m, v) = fam.eval(c.y, e, c.nt);
            f += l;
            (m, v)
        } else {
            let m = fam.mu(e, c.nt);
            (m, fam.var(m, c.nt))
        };
        *p = m;
        let r = c.y - m;
        for a in 0..Q {
            g[a] += c.z[a] * r;
            let zv = c.z[a] * v;
            for b in 0..Q {
                h[a][b] += zv * c.z[b];
            }
        }
    }
    (f, g, h)
}

pub struct Mode<const Q: usize> {
    pub u: V<Q>,
    pub lh: M<Q>, // lower Cholesky factor of the negative Hessian at the mode
}

/// Newton for one unit's mode, from u0. The first DAMP_FROM steps are plain Newton
/// steps (nearly every unit converges within them, and they need no log-likelihood
/// values); after that each step is halved until the log posterior does not decrease,
/// which makes the iteration converge from anywhere for these strictly concave
/// posteriors (the plain iteration can 2-cycle).
const DAMP_FROM: usize = 5;

pub fn mode<const Q: usize>(cs: &[Case<Q>], fam: Fam, ti: &M<Q>, u0: &V<Q>, pr: &mut [f64], tol: f64, maxit: usize) -> Option<Mode<Q>> {
    let mut u = *u0;
    let (_, mut g, mut h) = eval_unit(cs, fam, ti, &u, pr, false);
    let mut f = f64::NAN;
    for it in 0..maxit {
        let l = chol(&h)?;
        let st = chol_solve(&l, &g);
        let step: f64;
        if it < DAMP_FROM {
            u = std::array::from_fn(|a| u[a] + st[a]);
            let damped_next = it + 1 >= DAMP_FROM;
            let (fn_, gn, hn) = eval_unit(cs, fam, ti, &u, pr, damped_next);
            f = fn_;
            g = gn;
            h = hn;
            step = st.iter().map(|s| s.abs()).fold(0.0, f64::max);
        } else {
            let mut t = 1.0;
            let mut moved = false;
            for _ in 0..40 {
                let un: V<Q> = std::array::from_fn(|a| u[a] + t * st[a]);
                let (fn_, gn, hn) = eval_unit(cs, fam, ti, &un, pr, true);
                if fn_.is_finite() && fn_ >= f - 1e-12 * f.abs() {
                    u = un;
                    f = fn_;
                    g = gn;
                    h = hn;
                    moved = true;
                    break;
                }
                t *= 0.5;
            }
            if !moved {
                // no ascent at machine precision: we are at the mode; restore pr and h at u
                let (_, _, hh) = eval_unit(cs, fam, ti, &u, pr, false);
                h = hh;
                break;
            }
            step = t * st.iter().map(|s| s.abs()).fold(0.0, f64::max);
        }
        if step < tol {
            break;
        }
    }
    let lh = chol(&h)?;
    Some(Mode { u, lh })
}

// ---------------------------------------------------------------- two levels

pub struct Agq2Data<const Q: usize> {
    pub cases: Vec<Case<Q>>,
    pub start: Vec<usize>, // J + 1 offsets
    pub fam: Fam,
    pub ti: M<Q>,
    pub ldt: f64,
    pub nodes: Vec<V<Q>>,
    pub base: Vec<f64>, // log w + |x|^2 per node
    pub lap6: bool,
}

#[derive(Default)]
struct Scratch2<const Q: usize> {
    pr: Vec<f64>,
    avec: Vec<f64>,
    sz: Vec<V<Q>>,
}

impl<const Q: usize> Agq2Data<Q> {
    fn unit(&self, j: usize, s: &mut Scratch2<Q>) -> f64 {
        let cs = &self.cases[self.start[j]..self.start[j + 1]];
        s.pr.resize(cs.len(), 0.0);
        let md = match mode(cs, self.fam, &self.ti, &[0.0; Q], &mut s.pr, 1e-10, 50) {
            Some(m) => m,
            None => return f64::NAN,
        };
        // nodes u + sqrt(2) C x, C C' = H^-1
        let hinv = chol_inv(&md.lh);
        let c = match chol(&hinv) {
            Some(c) => c,
            None => return f64::NAN,
        };
        let ldc = log_diag(&c);
        s.avec.clear();
        for (x, b) in self.nodes.iter().zip(&self.base) {
            let cx = matvec(&c, x);
            let um: V<Q> = std::array::from_fn(|a| md.u[a] + SQRT_2 * cx[a]);
            let lj: f64 = cs.iter().map(|cc| self.fam.ll(cc.y, cc.eta0 + dot(&cc.z, &um), cc.nt) + cc.llc).sum();
            s.avec.push(b + lj - 0.5 * quad(&self.ti, &um));
        }
        let q = Q as f64;
        let mut out = logsumexp(&s.avec) + q / 2.0 * LN_2 + ldc - q / 2.0 * (2.0 * PI).ln() - self.ldt / 2.0;
        if self.lap6 {
            // HLM's Laplace-6 term (as .laplace6 in R/bernoulli.R) with P = Z S Z', S = H^-1,
            // computed without forming P: P_rs = z_r' (S z_s)
            s.sz.clear();
            s.sz.extend(cs.iter().map(|cc| matvec(&hinv, &cc.z)));
            let (mut t4, mut t6, mut t33, mut apa) = (0.0, 0.0, 0.0, 0.0);
            let g3: Vec<f64> = s.pr.iter().map(|&m| -m * (1.0 - m) * (1.0 - 2.0 * m)).collect();
            let av: Vec<f64> = cs.iter().zip(&s.sz).zip(&g3).map(|((cc, szr), g)| g * dot(&cc.z, szr)).collect();
            for ((cc, szr), &m) in cs.iter().zip(&s.sz).zip(&s.pr) {
                let v = m * (1.0 - m);
                let d = dot(&cc.z, szr);
                t4 += -v * (1.0 - 6.0 * m + 6.0 * m * m) * d * d;
                t6 += -v * (1.0 - 30.0 * m + 150.0 * m * m - 240.0 * m.powi(3) + 120.0 * m.powi(4)) * d * d * d;
            }
            for (s2, szs) in s.sz.iter().enumerate() {
                for (r, cc) in cs.iter().enumerate() {
                    let prs = dot(&cc.z, szs);
                    apa += av[r] * prs * av[s2];
                    t33 += g3[r] * g3[s2] * prs * prs * prs;
                }
            }
            out += (t4 / 8.0 + apa / 8.0 + t33 / 12.0 + t6 / 48.0).ln_1p();
        }
        out
    }
}

#[allow(clippy::too_many_arguments)]
pub fn agq2<const Q: usize>(eta0: &[f64], y: &[f64], nt: &[f64], llc: &[f64], z: &[f64], ord: &[usize], ptr: &[usize], ti: &[f64], ldt: f64,
                            gx: &[f64], gw: &[f64], fam: Fam, lap6: bool, cores: usize) -> Vec<f64> {
    let n = y.len();
    let cases: Vec<Case<Q>> = ord.iter().map(|&i| Case { y: y[i], eta0: eta0[i], nt: nt[i], llc: llc[i], z: std::array::from_fn(|a| z[i + a * n]) }).collect();
    let nn = gw.len();
    let nodes: Vec<V<Q>> = (0..nn).map(|m| std::array::from_fn(|a| gx[m + a * nn])).collect();
    let base: Vec<f64> = nodes.iter().zip(gw).map(|(x, w)| w.ln() + dot(x, x)).collect();
    let d = Agq2Data { cases, start: ptr.to_vec(), fam, ti: from_cm::<Q>(ti), ldt, nodes, base, lap6 };
    map_units(ptr.len() - 1, cores, Scratch2::<Q>::default, |s, j| d.unit(j, s))
}

// -------------------------------------------------------------- three levels

pub struct Agq3Data<'a, const Q2: usize, const Q3: usize> {
    pub y: &'a [f64],
    pub nt: &'a [f64],
    pub llc: &'a [f64],
    pub eta_f: &'a [f64],
    pub z2: Vec<V<Q2>>,
    pub z3: Vec<V<Q3>>,
    pub kid_ptr: &'a [usize],
    pub sch_kid: &'a [usize],
    pub fam: Fam,
    pub t2i: M<Q2>,
    pub ldt2: f64,
    pub t3i: M<Q3>,
    pub ldt3: f64,
    pub nodes2: Vec<V<Q2>>,
    pub base2: Vec<f64>,
    pub nodes3: Vec<V<Q3>>,
    pub base3: Vec<f64>,
}

#[derive(Default)]
struct Scratch3<const Q2: usize> {
    cases: Vec<Case<Q2>>, // the school's cases, eta0 refreshed for each u
    pr: Vec<f64>,
    r: Vec<V<Q2>>,        // children's modes (warm starts)
    rs: Vec<V<Q2>>,
    avec: Vec<f64>,
    w: Vec<f64>,
    avec3: Vec<f64>,
}

impl<'a, const Q2: usize, const Q3: usize> Agq3Data<'a, Q2, Q3> {
    /// log of a child's inner integral given the school's u (in cs.eta0): mode-centred
    /// rule, then one pass re-centred at the posterior mean and scaled by the posterior covariance
    fn inner_log(&self, cs: &[Case<Q2>], r0: &V<Q2>, s_pr: &mut Vec<f64>, rs: &mut Vec<V<Q2>>, avec: &mut Vec<f64>, w: &mut Vec<f64>) -> Option<(f64, V<Q2>)> {
        s_pr.resize(cs.len(), 0.0);
        let md = mode(cs, self.fam, &self.t2i, r0, s_pr, 1e-10, 60)?;
        let q = Q2 as f64;
        let mut ctr = md.u;
        let mut lfac = inv_lt(&md.lh);
        let mut ldl = -log_diag(&md.lh);
        let mut lg = 0.0;
        for pass in 0..2 {
            rs.clear();
            avec.clear();
            for (x, b) in self.nodes2.iter().zip(&self.base2) {
                let lx = matvec(&lfac, x);
                let rm: V<Q2> = std::array::from_fn(|a| ctr[a] + SQRT_2 * lx[a]);
                let sll: f64 = cs.iter().map(|c| self.fam.ll(c.y, c.eta0 + dot(&c.z, &rm), c.nt) + c.llc).sum();
                avec.push(sll - 0.5 * quad(&self.t2i, &rm) + b);
                rs.push(rm);
            }
            let mx = avec.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            w.clear();
            w.extend(avec.iter().map(|v| (v - mx).exp()));
            let sw: f64 = w.iter().sum();
            lg = mx + sw.ln() + q / 2.0 * LN_2 + ldl - q / 2.0 * (2.0 * PI).ln() - 0.5 * self.ldt2;
            if pass == 1 {
                break;
            }
            ctr = [0.0; Q2];
            for (wm, rm) in w.iter().zip(rs.iter()) {
                for a in 0..Q2 {
                    ctr[a] += wm * rm[a] / sw;
                }
            }
            let mut sm = zero_m::<Q2>();
            for (wm, rm) in w.iter().zip(rs.iter()) {
                let wn = wm / sw;
                for a in 0..Q2 {
                    for b in 0..Q2 {
                        sm[a][b] += wn * (rm[a] - ctr[a]) * (rm[b] - ctr[b]);
                    }
                }
            }
            for a in 0..Q2 {
                sm[a][a] = sm[a][a].max(1e-12);
            }
            lfac = chol(&sm)?;
            ldl = log_diag(&lfac);
        }
        Some((lg, md.u))
    }

    fn unit(&self, k: usize, s: &mut Scratch3<Q2>) -> f64 {
        self.unit_opt(k, s).unwrap_or(f64::NAN)
    }

    fn unit_opt(&self, k: usize, s: &mut Scratch3<Q2>) -> Option<f64> {
        let (j0, j1) = (self.sch_kid[k], self.sch_kid[k + 1]);
        let (c0, c1) = (self.kid_ptr[j0], self.kid_ptr[j1]);
        s.cases.clear();
        s.cases.extend((c0..c1).map(|i| Case { y: self.y[i], eta0: self.eta_f[i], nt: self.nt[i], llc: self.llc[i], z: self.z2[i] }));
        s.r.clear();
        s.r.resize(j1 - j0, [0.0; Q2]);
        let z3 = &self.z3[c0..c1];
        let set_u = |cases: &mut Vec<Case<Q2>>, u: &V<Q3>| {
            for ((c, zz), ef) in cases.iter_mut().zip(z3).zip(&self.eta_f[c0..c1]) {
                c.eta0 = ef + dot(zz, u);
            }
        };
        // the school's joint mode: Newton on u, each child's r at its conditional mode
        let mut u = [0.0; Q3];
        let mut hk = zero_m::<Q3>();
        for _ in 0..50 {
            set_u(&mut s.cases, &u);
            let mut gk: V<Q3> = std::array::from_fn(|a| -dot(&self.t3i[a], &u));
            let mut huu = zero_m::<Q3>();
            let mut corr = zero_m::<Q3>();
            for jj in 0..(j1 - j0) {
                let (i0, i1) = (self.kid_ptr[j0 + jj] - c0, self.kid_ptr[j0 + jj + 1] - c0);
                let cs = &s.cases[i0..i1];
                s.pr.resize(cs.len(), 0.0);
                let md = mode(cs, self.fam, &self.t2i, &s.r[jj], &mut s.pr, 1e-10, 60)?;
                s.r[jj] = md.u;
                let mut hur = [[0.0; Q3]; Q2];
                for (c, zz) in cs.iter().zip(&z3[i0..i1]) {
                    let e = c.eta0 + dot(&c.z, &md.u);
                    let m = self.fam.mu(e, c.nt);
                    let v = self.fam.var(m, c.nt);
                    for a in 0..Q3 {
                        gk[a] += zz[a] * (c.y - m);
                        for b in 0..Q3 {
                            huu[a][b] += zz[a] * zz[b] * v;
                        }
                        for b in 0..Q2 {
                            hur[b][a] += c.z[b] * zz[a] * v;
                        }
                    }
                }
                // corr += Hur' H^-1 Hur
                let cols: [V<Q2>; Q3] = std::array::from_fn(|a| chol_solve(&md.lh, &std::array::from_fn(|b| hur[b][a])));
                for a in 0..Q3 {
                    for b in 0..Q3 {
                        corr[a][b] += (0..Q2).map(|t| hur[t][a] * cols[b][t]).sum::<f64>();
                    }
                }
            }
            for a in 0..Q3 {
                for b in 0..Q3 {
                    hk[a][b] = huu[a][b] - corr[a][b] + self.t3i[a][b];
                }
            }
            let st = chol_solve(&chol(&hk)?, &gk);
            for a in 0..Q3 {
                u[a] += st[a];
            }
            if st.iter().map(|v| v.abs()).fold(0.0, f64::max) < 1e-9 {
                break;
            }
        }
        // outer rule: u + sqrt(2) C x, C C' = Hk^-1
        let c = chol(&chol_inv(&chol(&hk)?))?;
        let ldc = log_diag(&c);
        s.avec3.clear();
        for (x, b) in self.nodes3.iter().zip(&self.base3) {
            let cx = matvec(&c, x);
            let um: V<Q3> = std::array::from_fn(|a| u[a] + SQRT_2 * cx[a]);
            set_u(&mut s.cases, &um);
            let mut tot = 0.0;
            for jj in 0..(j1 - j0) {
                let (i0, i1) = (self.kid_ptr[j0 + jj] - c0, self.kid_ptr[j0 + jj + 1] - c0);
                let (lg, _) = self.inner_log(&s.cases[i0..i1], &s.r[jj], &mut s.pr, &mut s.rs, &mut s.avec, &mut s.w)?;
                tot += lg;
            }
            s.avec3.push(tot - 0.5 * quad(&self.t3i, &um) + b);
        }
        let q3 = Q3 as f64;
        Some(logsumexp(&s.avec3) + q3 / 2.0 * LN_2 + ldc - q3 / 2.0 * (2.0 * PI).ln() - self.ldt3 / 2.0)
    }
}

fn rule<const Q: usize>(gx: &[f64], gw: &[f64]) -> Vec<(V<Q>, f64)> {
    let nn = gw.len();
    (0..nn).map(|m| (std::array::from_fn(|a| gx[m + a * nn]), gw[m])).collect()
}

#[allow(clippy::too_many_arguments)]
pub fn agq3<const Q2: usize, const Q3: usize>(eta_f: &[f64], y: &[f64], nt: &[f64], llc: &[f64], z2: &[f64], z3: &[f64], kid_ptr: &[usize], sch_kid: &[usize],
                                               t2i: &[f64], ldt2: f64, t3i: &[f64], ldt3: f64, g2x: &[f64], g2w: &[f64], g3x: &[f64], g3w: &[f64], fam: Fam, cores: usize) -> Vec<f64> {
    let n = y.len();
    let r2: Vec<(V<Q2>, f64)> = rule(g2x, g2w);
    let r3: Vec<(V<Q3>, f64)> = rule(g3x, g3w);
    let d = Agq3Data::<Q2, Q3> {
        y, nt, llc, eta_f,
        z2: (0..n).map(|i| std::array::from_fn(|a| z2[i + a * n])).collect(),
        z3: (0..n).map(|i| std::array::from_fn(|a| z3[i + a * n])).collect(),
        kid_ptr, sch_kid, fam,
        t2i: from_cm::<Q2>(t2i), ldt2, t3i: from_cm::<Q3>(t3i), ldt3,
        base2: r2.iter().map(|(x, w)| w.ln() + dot(x, x)).collect(),
        nodes2: r2.into_iter().map(|(x, _)| x).collect(),
        base3: r3.iter().map(|(x, w)| w.ln() + dot(x, x)).collect(),
        nodes3: r3.into_iter().map(|(x, _)| x).collect(),
    };
    map_units(sch_kid.len() - 1, cores, Scratch3::<Q2>::default, |s, k| d.unit(k, s))
}
