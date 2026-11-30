// Adaptive Gauss-Hermite quadrature for two- and three-level Bernoulli, binomial
// and Poisson models: the Rust versions of .agq_loglik() (R/bernoulli.R, including
// the Laplace and Laplace-6 approximations) and .agq3_loglik() (R/agq3.R). The
// algorithms are the R ones step for step (same Newton iterations, tolerances,
// quadrature rules, square roots and re-centring), unit by unit, so the two
// backends agree to rounding error; units are spread over threads.

use crate::fam::{logsumexp, Fam};
use crate::la::*;
use std::f64::consts::PI;

const LN2: f64 = std::f64::consts::LN_2;

/// Data shared by all units (column-major matrices).
pub struct Cases<'a> {
    pub n: usize,
    pub y: &'a [f64],
    pub nt: &'a [f64],
    pub llc: &'a [f64],
    pub fam: Fam,
}

impl<'a> Cases<'a> {
    #[inline]
    fn ll(&self, i: usize, e: f64) -> f64 {
        self.fam.ll(self.y[i], e, self.nt[i]) + self.llc[i]
    }
    #[inline]
    fn mu(&self, i: usize, e: f64) -> f64 {
        self.fam.mu(e, self.nt[i])
    }
    #[inline]
    fn var(&self, i: usize, m: f64) -> f64 {
        self.fam.var(m, self.nt[i])
    }
}

/// A quadrature rule: nodes (nn x q, column-major) and weights.
pub struct Rule<'a> {
    pub x: &'a [f64],
    pub w: &'a [f64],
    pub nn: usize,
    pub q: usize,
}

impl<'a> Rule<'a> {
    #[inline]
    fn node(&self, m: usize, out: &mut [f64]) {
        for a in 0..self.q {
            out[a] = self.x[m + a * self.nn];
        }
    }
    #[inline]
    fn base(&self, m: usize) -> f64 {
        // log w + sum x^2
        self.w[m].ln() + (0..self.q).map(|a| self.x[m + a * self.nn].powi(2)).sum::<f64>()
    }
}

/// Run f(k) for k in 0..n over `cores` threads, collecting the results in order.
pub fn par_map<F: Fn(usize) -> f64 + Sync>(n: usize, cores: usize, f: F) -> Vec<f64> {
    let mut out = vec![0.0; n];
    let cores = cores.max(1).min(n.max(1));
    if cores <= 1 {
        for k in 0..n {
            out[k] = f(k);
        }
        return out;
    }
    let chunk = (n + cores - 1) / cores;
    std::thread::scope(|s| {
        for (c, slot) in out.chunks_mut(chunk).enumerate() {
            let f = &f;
            s.spawn(move || {
                for (t, v) in slot.iter_mut().enumerate() {
                    *v = f(c * chunk + t);
                }
            });
        }
    });
    out
}

// ---------------------------------------------------------------- two levels

pub struct Agq2<'a> {
    pub cases: Cases<'a>,
    pub eta0: &'a [f64],
    pub z: &'a [f64], // N x q
    pub q: usize,
    pub ord: &'a [usize],
    pub ptr: &'a [usize],
    pub ti: &'a [f64],
    pub ldt: f64,
    pub rule: Rule<'a>,
    pub lap6: bool,
}

impl<'a> Agq2<'a> {
    /// log-likelihood of unit j (with the Laplace-6 term when asked); NaN if a
    /// factorization fails
    pub fn unit(&self, j: usize) -> f64 {
        let q = self.q;
        let n = self.cases.n;
        let rows: Vec<usize> = self.ord[self.ptr[j]..self.ptr[j + 1]].to_vec();
        let nj = rows.len();
        let zr = |r: usize, a: usize| self.z[rows[r] + a * n];
        let mut u = vec![0.0; q];
        let mut pr = vec![0.0; nj];
        let hess = |u: &[f64], pr: &mut [f64]| -> Vec<f64> {
            let mut h = self.ti.to_vec();
            for r in 0..nj {
                let i = rows[r];
                let e = self.eta0[i] + (0..q).map(|a| zr(r, a) * u[a]).sum::<f64>();
                pr[r] = self.cases.mu(i, e);
                let v = self.cases.var(i, pr[r]);
                for b in 0..q {
                    for a in 0..q {
                        h[a + b * q] += zr(r, a) * zr(r, b) * v;
                    }
                }
            }
            h
        };
        // Newton to the unit's mode: plain steps for the first 5 iterations, then step
        // halving until the log posterior doesn't decrease (as .agq_loglik_r and v2)
        let f_of = |u: &[f64]| -> f64 {
            let mut s = 0.0;
            for r in 0..nj {
                let i = rows[r];
                let e = self.eta0[i] + (0..q).map(|a| zr(r, a) * u[a]).sum::<f64>();
                s += self.cases.ll(i, e);
            }
            s - 0.5 * quad_form(self.ti, u, q)
        };
        let mut fcur = f64::NAN;
        for it in 1..=50 {
            let h = hess(&u, &mut pr);
            let mut g = vec![0.0; q];
            for r in 0..nj {
                let i = rows[r];
                for a in 0..q {
                    g[a] += zr(r, a) * (self.cases.y[i] - pr[r]);
                }
            }
            for a in 0..q {
                for b in 0..q {
                    g[a] -= self.ti[a + b * q] * u[b];
                }
            }
            let st = match lu_solve(&h, q, &g, 1) {
                Some(s) => s,
                None => return f64::NAN,
            };
            let mut tt = 1.0;
            if it > 5 {
                if fcur.is_nan() {
                    fcur = f_of(&u);
                }
                let mut moved = false;
                for _ in 0..40 {
                    let un: Vec<f64> = (0..q).map(|a| u[a] + tt * st[a]).collect();
                    let fnew = f_of(&un);
                    if fnew.is_finite() && fnew >= fcur - 1e-12 * fcur.abs() {
                        moved = true;
                        fcur = fnew;
                        break;
                    }
                    tt /= 2.0;
                }
                if !moved {
                    break;
                }
            }
            let mut mx = 0.0f64;
            for a in 0..q {
                u[a] += tt * st[a];
                mx = mx.max((tt * st[a]).abs());
            }
            if mx < 1e-10 {
                break;
            }
        }
        let h = hess(&u, &mut pr);
        // C = t(chol(solve(H))): lower factor of H^-1 (R's chol reads the upper triangle)
        let hinv = match lu_solve(&h, q, &identity(q), q) {
            Some(s) => s,
            None => return f64::NAN,
        };
        let c = match chol_lower(&transpose(&hinv, q, q), q) {
            Some(c) => c,
            None => return f64::NAN,
        };
        let ldc: f64 = (0..q).map(|a| c[a + a * q].ln()).sum();
        let nn = self.rule.nn;
        let mut avec = vec![0.0; nn];
        let mut x = vec![0.0; q];
        let mut um = vec![0.0; q];
        for m in 0..nn {
            self.rule.node(m, &mut x);
            for a in 0..q {
                um[a] = u[a] + std::f64::consts::SQRT_2 * (0..q).map(|b| c[a + b * q] * x[b]).sum::<f64>();
            }
            let mut lj = 0.0;
            for r in 0..nj {
                let i = rows[r];
                let e = self.eta0[i] + (0..q).map(|a| zr(r, a) * um[a]).sum::<f64>();
                lj += self.cases.ll(i, e);
            }
            lj -= 0.5 * quad_form(self.ti, &um, q);
            avec[m] = self.rule.base(m) + lj;
        }
        let mut out = logsumexp(&avec) + q as f64 / 2.0 * LN2 + ldc - q as f64 / 2.0 * (2.0 * PI).ln() - self.ldt / 2.0;
        if self.lap6 {
            // HLM's Laplace-6 term, as .laplace6(Z, C C', pr)
            let s = matmul(&c, q, q, &transpose(&c, q, q), q);
            let mut zm = vec![0.0; nj * q];
            for r in 0..nj {
                for a in 0..q {
                    zm[r + a * nj] = zr(r, a);
                }
            }
            let zs = matmul(&zm, nj, q, &s, q);
            let p = matmul(&zs, nj, q, &transpose(&zm, nj, q), nj);
            let (mut t4, mut t6, mut t33) = (0.0, 0.0, 0.0);
            let mut g3 = vec![0.0; nj];
            let mut av = vec![0.0; nj];
            for r in 0..nj {
                let m = pr[r];
                let v = m * (1.0 - m);
                let d = p[r + r * nj];
                g3[r] = -v * (1.0 - 2.0 * m);
                let g4 = -v * (1.0 - 6.0 * m + 6.0 * m * m);
                let g6 = -v * (1.0 - 30.0 * m + 150.0 * m * m - 240.0 * m.powi(3) + 120.0 * m.powi(4));
                av[r] = g3[r] * d;
                t4 += g4 * d * d;
                t6 += g6 * d * d * d;
            }
            let mut apa = 0.0;
            for s2 in 0..nj {
                for r in 0..nj {
                    let prs = p[r + s2 * nj];
                    apa += av[r] * prs * av[s2];
                    t33 += g3[r] * g3[s2] * prs * prs * prs;
                }
            }
            out += (t4 / 8.0 + apa / 8.0 + t33 / 12.0 + t6 / 48.0).ln_1p();
        }
        out
    }
}

pub fn identity(q: usize) -> Vec<f64> {
    let mut m = vec![0.0; q * q];
    for a in 0..q {
        m[a + a * q] = 1.0;
    }
    m
}

#[inline]
pub fn quad_form(a: &[f64], x: &[f64], q: usize) -> f64 {
    let mut s = 0.0;
    for b in 0..q {
        for c in 0..q {
            s += x[c] * a[c + b * q] * x[b];
        }
    }
    s
}

// -------------------------------------------------------------- three levels

pub struct Agq3<'a> {
    pub cases: Cases<'a>,
    pub eta_f: &'a [f64],
    pub z2: &'a [f64], // N x q2
    pub z3: &'a [f64], // N x q3
    pub q2: usize,
    pub q3: usize,
    pub kid_ptr: &'a [usize], // J + 1 offsets into the (sorted) cases
    pub sch_kid: &'a [usize], // K + 1 offsets into the level-2 units
    pub t2i: &'a [f64],
    pub ldt2: f64,
    pub t3i: &'a [f64],
    pub ldt3: f64,
    pub rule2: Rule<'a>,
    pub rule3: Rule<'a>,
}

struct Mode {
    r: Vec<f64>,
    lh: Vec<f64>, // lower Cholesky factor of the negative Hessian (Lh Lh' = H)
}

impl<'a> Agq3<'a> {
    #[inline]
    fn z2(&self, i: usize, a: usize) -> f64 {
        self.z2[i + a * self.cases.n]
    }
    #[inline]
    fn z3(&self, i: usize, a: usize) -> f64 {
        self.z3[i + a * self.cases.n]
    }

    /// mode of level-2 unit j's random effects given eta0 (cases i0..i1), by Newton from r0
    fn inner_mode(&self, i0: usize, i1: usize, eta0: &[f64], r0: &[f64]) -> Option<Mode> {
        let q = self.q2;
        let mut r = r0.to_vec();
        let mut h = vec![0.0; q * q];
        let mut g = vec![0.0; q];
        let eval = |r: &[f64], h: &mut Vec<f64>, g: &mut Vec<f64>| {
            h.copy_from_slice(self.t2i);
            for a in 0..q {
                g[a] = -(0..q).map(|b| self.t2i[a + b * q] * r[b]).sum::<f64>();
            }
            for i in i0..i1 {
                let e = eta0[i - i0] + (0..q).map(|a| self.z2(i, a) * r[a]).sum::<f64>();
                let m = self.cases.mu(i, e);
                let v = self.cases.var(i, m);
                for a in 0..q {
                    let za = self.z2(i, a);
                    g[a] += za * (self.cases.y[i] - m);
                    for b in 0..q {
                        h[a + b * q] += za * self.z2(i, b) * v;
                    }
                }
            }
        };
        for _it in 0..60 {
            eval(&r, &mut h, &mut g);
            let lh = chol_lower(&h, q)?;
            let mut st = g.clone();
            chol_solve(&lh, q, &mut st);
            let mut mx = 0.0f64;
            for a in 0..q {
                r[a] += st[a];
                mx = mx.max(st[a].abs());
            }
            if mx < 1e-10 {
                break;
            }
        }
        eval(&r, &mut h, &mut g);
        let lh = chol_lower(&h, q)?;
        Some(Mode { r, lh })
    }

    /// log of the inner integral for level-2 unit j (.inner_log1 / .inner_log, one re-centring pass)
    fn inner_log(&self, i0: usize, i1: usize, eta0: &[f64], r0: &[f64]) -> Option<(f64, Vec<f64>)> {
        let q = self.q2;
        let md = self.inner_mode(i0, i1, eta0, r0)?;
        let nn = self.rule2.nn;
        let mut ctr = md.r.clone();
        // first pass: nodes ctr + sqrt(2) L x with L = U^-1 (U'U = H, U = Lh'), as in R
        let mut lfac: Vec<f64> = vec![0.0; q * q]; // the square root used, column-major
        {
            // L = (Lh')^-1: columns solve Lh' l = e_a
            for a in 0..q {
                let mut e = vec![0.0; q];
                e[a] = 1.0;
                bsolve_t(&md.lh, q, &mut e);
                lfac[a * q..(a + 1) * q].copy_from_slice(&e);
            }
        }
        let mut ldl: f64 = -(0..q).map(|a| md.lh[a + a * q].ln()).sum::<f64>();
        let mut x = vec![0.0; q];
        let mut rs = vec![0.0; nn * q];
        let mut avec = vec![0.0; nn];
        let mut lg = 0.0;
        for pass in 0..2 {
            for m in 0..nn {
                self.rule2.node(m, &mut x);
                let rm = &mut rs[m * q..(m + 1) * q];
                for a in 0..q {
                    rm[a] = ctr[a] + std::f64::consts::SQRT_2 * (0..q).map(|b| lfac[a + b * q] * x[b]).sum::<f64>();
                }
                let mut s = 0.0;
                for i in i0..i1 {
                    let e = eta0[i - i0] + (0..q).map(|a| self.z2(i, a) * rm[a]).sum::<f64>();
                    s += self.cases.ll(i, e);
                }
                avec[m] = s - 0.5 * quad_form(self.t2i, rm, q) + self.rule2.base(m);
            }
            let mx = avec.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let w: Vec<f64> = avec.iter().map(|v| (v - mx).exp()).collect();
            let sw: f64 = w.iter().sum();
            lg = mx + sw.ln() + q as f64 / 2.0 * LN2 + ldl - q as f64 / 2.0 * (2.0 * PI).ln() - 0.5 * self.ldt2;
            if pass == 1 {
                break;
            }
            // re-centre at the posterior mean, scale by the posterior covariance
            for a in 0..q {
                ctr[a] = (0..nn).map(|m| w[m] * rs[m * q + a]).sum::<f64>() / sw;
            }
            let mut sm = vec![0.0; q * q];
            for m in 0..nn {
                let wn = w[m] / sw;
                for b in 0..q {
                    for a in 0..q {
                        sm[a + b * q] += wn * (rs[m * q + a] - ctr[a]) * (rs[m * q + b] - ctr[b]);
                    }
                }
            }
            for a in 0..q {
                sm[a + a * q] = sm[a + a * q].max(1e-12);
            }
            lfac = chol_lower(&sm, q)?;
            ldl = (0..q).map(|a| lfac[a + a * q].ln()).sum();
        }
        Some((lg, md.r))
    }

    /// log-likelihood of level-3 unit k; NaN if a factorization fails
    pub fn unit(&self, k: usize) -> f64 {
        self.unit_opt(k).unwrap_or(f64::NAN)
    }

    fn unit_opt(&self, k: usize) -> Option<f64> {
        let (q2, q3) = (self.q2, self.q3);
        let j0 = self.sch_kid[k];
        let j1 = self.sch_kid[k + 1];
        let c0 = self.kid_ptr[j0];
        let c1 = self.kid_ptr[j1];
        let nk = c1 - c0;
        let mut u = vec![0.0; q3];
        let mut r = vec![0.0; (j1 - j0) * q2];
        let mut eta0 = vec![0.0; nk];
        let mut hk = vec![0.0; q3 * q3];
        for _it in 0..50 {
            for i in c0..c1 {
                eta0[i - c0] = self.eta_f[i] + (0..q3).map(|a| self.z3(i, a) * u[a]).sum::<f64>();
            }
            let mut gk = vec![0.0; q3];
            for a in 0..q3 {
                gk[a] = -(0..q3).map(|b| self.t3i[a + b * q3] * u[b]).sum::<f64>();
            }
            let mut huu = vec![0.0; q3 * q3];
            let mut corr = vec![0.0; q3 * q3];
            for j in j0..j1 {
                let (i0, i1) = (self.kid_ptr[j], self.kid_ptr[j + 1]);
                let md = self.inner_mode(i0, i1, &eta0[i0 - c0..i1 - c0], &r[(j - j0) * q2..(j - j0 + 1) * q2])?;
                r[(j - j0) * q2..(j - j0 + 1) * q2].copy_from_slice(&md.r);
                let mut hur = vec![0.0; q2 * q3]; // q2 x q3
                for i in i0..i1 {
                    let e = eta0[i - c0] + (0..q2).map(|a| self.z2(i, a) * md.r[a]).sum::<f64>();
                    let m = self.cases.mu(i, e);
                    let v = self.cases.var(i, m);
                    for c in 0..q3 {
                        let zc = self.z3(i, c);
                        gk[c] += zc * (self.cases.y[i] - m);
                        for d in 0..q3 {
                            huu[c + d * q3] += zc * self.z3(i, d) * v;
                        }
                        for a in 0..q2 {
                            hur[a + c * q2] += self.z2(i, a) * zc * v;
                        }
                    }
                }
                // corr += Hur' H^-1 Hur
                let mut wv = hur.clone();
                for c in 0..q3 {
                    chol_solve(&md.lh, q2, &mut wv[c * q2..(c + 1) * q2]);
                }
                for d in 0..q3 {
                    for c in 0..q3 {
                        corr[c + d * q3] += (0..q2).map(|a| hur[a + c * q2] * wv[a + d * q2]).sum::<f64>();
                    }
                }
            }
            for idx in 0..q3 * q3 {
                hk[idx] = huu[idx] - corr[idx] + self.t3i[idx];
            }
            let st = lu_solve(&hk, q3, &gk, 1)?;
            let mut mx = 0.0f64;
            for a in 0..q3 {
                u[a] += st[a];
                mx = mx.max(st[a].abs());
            }
            if mx < 1e-9 {
                break;
            }
        }
        // outer quadrature: C = t(chol(solve(Hk)))
        let hinv = lu_solve(&hk, q3, &identity(q3), q3)?;
        let c = chol_lower(&transpose(&hinv, q3, q3), q3)?;
        let ldc: f64 = (0..q3).map(|a| c[a + a * q3].ln()).sum();
        let nn = self.rule3.nn;
        let mut avec = vec![0.0; nn];
        let mut x = vec![0.0; q3];
        let mut um = vec![0.0; q3];
        for m in 0..nn {
            self.rule3.node(m, &mut x);
            for a in 0..q3 {
                um[a] = u[a] + std::f64::consts::SQRT_2 * (0..q3).map(|b| c[a + b * q3] * x[b]).sum::<f64>();
            }
            for i in c0..c1 {
                eta0[i - c0] = self.eta_f[i] + (0..q3).map(|a| self.z3(i, a) * um[a]).sum::<f64>();
            }
            let mut s = 0.0;
            for j in j0..j1 {
                let (i0, i1) = (self.kid_ptr[j], self.kid_ptr[j + 1]);
                let (lg, _) = self.inner_log(i0, i1, &eta0[i0 - c0..i1 - c0], &r[(j - j0) * q2..(j - j0 + 1) * q2])?;
                s += lg;
            }
            avec[m] = s - 0.5 * quad_form(self.t3i, &um, q3) + self.rule3.base(m);
        }
        Some(logsumexp(&avec) + q3 as f64 / 2.0 * LN2 + ldc - q3 as f64 / 2.0 * (2.0 * PI).ln() - self.ldt3 / 2.0)
    }
}
