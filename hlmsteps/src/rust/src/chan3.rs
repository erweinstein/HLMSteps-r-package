//! Three-level models for the channel families of chan.rs (ordinal, multinomial, negative
//! binomial and zero-inflated counts; Bernoulli and Poisson too) by nested adaptive
//! Gauss-Hermite quadrature (hlmsteps' R/chan3.R is its R twin).
//!
//! School k's likelihood is the nested integral
//!
//!   L_k = int phi(w3) prod_j [ int phi(w2) prod_i f(y_ijk | eta) dw2 ] dw3,
//!   eta = c0 + Jf beta + Z2 L2 w2 + Z3 L3 w3,
//!
//! with standardized effects (u2 = L2 w2, u3 = L3 w3, w ~ N(0, I)), so a singular covariance
//! matrix needs no inverse. The outer integral is centred at the joint mode of the school's
//! effects (Newton on w3 with each child's w2 profiled out) and scaled by the profile's
//! curvature (the Schur complement); each child's integral is centred at its mode given the
//! outer node and scaled by its curvature there (Pinheiro & Bates, 1995; Rabe-Hesketh,
//! Skrondal & Pickles, 2005). With one point at each level this is the Laplace approximation
//! at the joint mode, as slap.rs computes it. The outer parameters (beta, L2, L3) are found
//! by Newton-Raphson on numerical derivatives of the log-likelihood, from the sparse Laplace
//! estimates, and its numerical Hessian gives the sampling variances.

use crate::chan::{self, Family};
use rayon::prelude::*;

pub struct Data3 {
    pub fam: Family,
    pub nch: usize,
    pub nf: usize,
    pub y: Vec<f64>,
    pub nt: Vec<f64>,
    pub kind: Vec<u8>,
    pub c0: Vec<f64>,
    /// (n nch) x nf, row-major
    pub jf: Vec<f64>,
    pub q2: usize,
    pub q3: usize,
    /// (n nch) x q2 and (n nch) x q3, row-major
    pub z2: Vec<f64>,
    pub z3: Vec<f64>,
    /// child j's observations are kid_ptr[j]..kid_ptr[j + 1] (sorted by school, then child)
    pub kid_ptr: Vec<usize>,
    /// school k's children are sch_ptr[k]..sch_ptr[k + 1]
    pub sch_ptr: Vec<usize>,
}

fn lower(l: &[f64], q: usize) -> Vec<f64> {
    let mut m = vec![0.0; q * q];
    for (k, &(r, s)) in chan::vech_pairs(q).iter().enumerate() {
        m[r + s * q] = l[k];
    }
    m
}

/// a product rule's nodes (q per node) and log weights, negligible nodes dropped
pub fn grid(gx: &[f64], gw: &[f64], q: usize) -> (Vec<f64>, Vec<f64>) {
    let n1 = gx.len();
    let total = n1.pow(q as u32);
    let (mut z, mut lw) = (Vec::with_capacity(total * q), Vec::with_capacity(total));
    let mut idx = vec![0usize; q];
    let wmax = gw.iter().cloned().fold(0.0, f64::max).ln() * q as f64;
    for _ in 0..total {
        let l: f64 = (0..q).map(|d| gw[idx[d]].ln()).sum();
        if l >= wmax + (1e-14f64).ln() {
            for d in 0..q {
                z.push(gx[idx[d]]);
            }
            lw.push(l);
        }
        for d in 0..q {
            idx[d] += 1;
            if idx[d] < n1 {
                break;
            }
            idx[d] = 0;
        }
    }
    (z, lw)
}

fn logsumexp(v: &[f64]) -> f64 {
    let mx = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    if !mx.is_finite() {
        return mx;
    }
    mx + v.iter().map(|x| (x - mx).exp()).sum::<f64>().ln()
}

/// The per-evaluation state: each channel row's fixed part and its derivatives of eta in w2
/// and w3 (a2 = z2 L2, a3 = z3 L3)
struct Pre {
    base: Vec<f64>,
    a2: Vec<f64>,
    a3: Vec<f64>,
}

/// One child's log-likelihood at (w2, w3) with its derivatives: g2, g3, and the negative
/// second derivatives h22 (q2 x q2), h23 (q2 x q3), h33 (q3 x q3), column-major
struct ChildEval {
    l: f64,
    g2: Vec<f64>,
    g3: Vec<f64>,
    h22: Vec<f64>,
    h23: Vec<f64>,
    h33: Vec<f64>,
}

impl Data3 {
    fn pre(&self, th: &[f64]) -> Pre {
        let (nch, nf, q2, q3) = (self.nch, self.nf, self.q2, self.q3);
        let np2 = q2 * (q2 + 1) / 2;
        let l2 = lower(&th[nf..nf + np2], q2);
        let l3 = lower(&th[nf + np2..], q3);
        let rows = self.y.len() * nch;
        let mut base = vec![0.0; rows];
        let mut a2 = vec![0.0; rows * q2];
        let mut a3 = vec![0.0; rows * q3];
        for r in 0..rows {
            let mut s = self.c0[r];
            for f in 0..nf {
                s += self.jf[r * nf + f] * th[f];
            }
            base[r] = s;
            for c in 0..q2 {
                a2[r * q2 + c] = (c..q2).map(|k| self.z2[r * q2 + k] * l2[k + c * q2]).sum();
            }
            for c in 0..q3 {
                a3[r * q3 + c] = (c..q3).map(|k| self.z3[r * q3 + k] * l3[k + c * q3]).sum();
            }
        }
        Pre { base, a2, a3 }
    }

    fn child(&self, p: &Pre, j: usize, w2: &[f64], w3: &[f64], need: u8) -> ChildEval {
        let (nch, q2, q3) = (self.nch, self.q2, self.q3);
        let mut e = ChildEval { l: 0.0, g2: vec![0.0; q2], g3: vec![0.0; q3], h22: vec![0.0; q2 * q2], h23: vec![0.0; q2 * q3], h33: vec![0.0; q3 * q3] };
        let mut ch = vec![0.0; nch];
        let mut d = vec![0.0; nch];
        let mut dd = vec![0.0; nch * nch];
        for i in self.kid_ptr[j]..self.kid_ptr[j + 1] {
            for k in 0..nch {
                let r = i * nch + k;
                let mut t = p.base[r];
                for c in 0..q2 {
                    t += p.a2[r * q2 + c] * w2[c];
                }
                for c in 0..q3 {
                    t += p.a3[r * q3 + c] * w3[c];
                }
                ch[k] = t;
            }
            if need == 0 {
                e.l += chan::obs_ll_val(&self.fam, self.y[i], self.nt[i], self.kind[i], &ch);
                continue;
            }
            d.iter_mut().for_each(|x| *x = 0.0);
            dd.iter_mut().for_each(|x| *x = 0.0);
            e.l += chan::obs_ll(&self.fam, self.y[i], self.nt[i], self.kind[i], &ch, &mut d, &mut dd);
            for k in 0..nch {
                let r = i * nch + k;
                let b2 = &p.a2[r * q2..(r + 1) * q2];
                for c in 0..q2 {
                    e.g2[c] += d[k] * b2[c];
                }
                if need >= 2 {
                    let b3 = &p.a3[r * q3..(r + 1) * q3];
                    for c in 0..q3 {
                        e.g3[c] += d[k] * b3[c];
                    }
                }
                for k2 in 0..nch {
                    let x = dd[k * nch + k2];
                    if x == 0.0 {
                        continue;
                    }
                    let r2 = i * nch + k2;
                    let c2 = &p.a2[r2 * q2..(r2 + 1) * q2];
                    for b in 0..q2 {
                        for a in 0..q2 {
                            e.h22[a + b * q2] -= x * b2[a] * c2[b];
                        }
                    }
                    if need >= 2 {
                        let b3 = &p.a3[r * q3..(r + 1) * q3];
                        let c3 = &p.a3[r2 * q3..(r2 + 1) * q3];
                        for b in 0..q3 {
                            for a in 0..q2 {
                                e.h23[a + b * q2] -= x * b2[a] * c3[b];
                            }
                            for a in 0..q3 {
                                e.h33[a + b * q3] -= x * b3[a] * c3[b];
                            }
                        }
                    }
                }
            }
        }
        e
    }

    /// child j's log-likelihood at (w2, w3) alone: child()'s value, without its allocations
    /// (this runs at every inner node)
    fn child_val(&self, p: &Pre, j: usize, w2: &[f64], w3: &[f64]) -> f64 {
        let (nch, q2, q3) = (self.nch, self.q2, self.q3);
        let mut buf = [0.0f64; 16];
        let mut v = Vec::new();
        let ch: &mut [f64] = if nch <= 16 { &mut buf[..nch] } else { v.resize(nch, 0.0); &mut v };
        let mut l = 0.0;
        for i in self.kid_ptr[j]..self.kid_ptr[j + 1] {
            for k in 0..nch {
                let r = i * nch + k;
                let mut t = p.base[r];
                for c in 0..q2 {
                    t += p.a2[r * q2 + c] * w2[c];
                }
                for c in 0..q3 {
                    t += p.a3[r * q3 + c] * w3[c];
                }
                ch[k] = t;
            }
            l += chan::obs_ll_val(&self.fam, self.y[i], self.nt[i], self.kind[i], ch);
        }
        l
    }

    /// child j's log-likelihood at (w2, w3), each of its channel rows' derivative of the
    /// log-likelihood in eta (`dr`, in the rows' order) and their sum against the rows' level-2
    /// design (`gz2`). With w2 and w3 held fixed, d eta / d beta = jf, d eta / d L2[r, s] =
    /// z2[, r] w2[s] and d eta / d L3[r, s] = z3[, r] w3[s]; averaged over the quadrature's
    /// nodes (weighted as in the likelihood), these give the score of the nested quadrature with
    /// its adaptation held fixed (fit()). school() takes the sums over the rows once per child,
    /// after weighting the nodes (since Dec 22, 2026; they had been taken at every node).
    fn child_d(&self, p: &Pre, j: usize, w2: &[f64], w3: &[f64], dr: &mut [f64], gz2: &mut [f64]) -> f64 {
        let (nch, q2, q3) = (self.nch, self.q2, self.q3);
        let (mut b1, mut b3) = ([0.0f64; 16], [0.0f64; 256]);
        let (mut v1, mut v3) = (Vec::new(), Vec::new());
        let small = nch <= 16;
        let ch: &mut [f64] = if small { &mut b1[..nch] } else { v1.resize(nch, 0.0); &mut v1 };
        let dd: &mut [f64] = if small { &mut b3[..nch * nch] } else { v3.resize(nch * nch, 0.0); &mut v3 };
        gz2.iter_mut().for_each(|x| *x = 0.0);
        let i0 = self.kid_ptr[j];
        let mut l = 0.0;
        for i in i0..self.kid_ptr[j + 1] {
            for k in 0..nch {
                let r = i * nch + k;
                let mut t = p.base[r];
                for c in 0..q2 {
                    t += p.a2[r * q2 + c] * w2[c];
                }
                for c in 0..q3 {
                    t += p.a3[r * q3 + c] * w3[c];
                }
                ch[k] = t;
            }
            let d = &mut dr[(i - i0) * nch..(i - i0 + 1) * nch];
            d.iter_mut().for_each(|x| *x = 0.0);
            l += chan::obs_ll(&self.fam, self.y[i], self.nt[i], self.kind[i], ch, d, dd);
            for k in 0..nch {
                let dk = d[k];
                if dk == 0.0 {
                    continue;
                }
                let r = i * nch + k;
                for c in 0..q2 {
                    gz2[c] += dk * self.z2[r * q2 + c];
                }
            }
        }
        l
    }

    /// child j's mode of w2 given w3 (Newton from `start`, halved when the log posterior
    /// falls), the value there and the negative Hessian of the log posterior
    fn child_mode(&self, p: &Pre, j: usize, w3: &[f64], start: &[f64], cross: bool) -> (Vec<f64>, ChildEval) {
        let q2 = self.q2;
        let post = |w: &[f64], need: u8| -> (f64, ChildEval) {
            let mut e = self.child(p, j, w, w3, need);
            let v = e.l - 0.5 * w.iter().map(|x| x * x).sum::<f64>();
            for c in 0..q2 {
                e.g2[c] -= w[c];
                e.h22[c + c * q2] += 1.0;
            }
            (v, e)
        };
        let mut w = start.to_vec();
        let (mut cur, mut e) = post(&w, 1);
        if !cur.is_finite() {
            w.iter_mut().for_each(|x| *x = 0.0);
            (cur, e) = post(&w, 1);
        }
        for _ in 0..100 {
            let Some(step) = chan::solve_sym(&e.h22, q2, &e.g2) else { break };
            let mut t = 1.0;
            let mut moved = false;
            for _ in 0..40 {
                let wn: Vec<f64> = (0..q2).map(|c| w[c] + t * step[c]).collect();
                let (nv, ne) = post(&wn, 1);
                if nv.is_finite() && nv >= cur - 1e-13 * (1.0 + cur.abs()) {
                    w = wn;
                    cur = nv;
                    e = ne;
                    moved = true;
                    break;
                }
                t *= 0.5;
            }
            if !moved || step.iter().map(|x| (x * t).abs()).fold(0.0, f64::max) < 1e-11 {
                break;
            }
        }
        let (v, mut e2) = if cross { post(&w, 2) } else { (cur, e) };
        e2.l = v;
        (w, e2)
    }

    /// school k's log-likelihood by nested quadrature (outer nodes z3/lw3, inner z2/lw2)
    fn school(&self, p: &Pre, k: usize, z2: &[f64], lw2: &[f64], z3: &[f64], lw3: &[f64], grad: bool) -> (f64, Vec<f64>) {
        let (q2, q3) = (self.q2, self.q3);
        let kids: Vec<usize> = (self.sch_ptr[k]..self.sch_ptr[k + 1]).collect();
        // the joint mode: Newton on w3 with each child's w2 at its mode given w3 (profiled)
        let mut w3 = vec![0.0; q3];
        let mut w2s = vec![vec![0.0; q2]; kids.len()];
        // (with need, each child's h22^-1 h23: minus the slope of its mode in w3)
        let profile = |w3: &[f64], w2s: &mut Vec<Vec<f64>>, need: bool| -> (f64, Vec<f64>, Vec<f64>, Vec<Vec<f64>>) {
            let mut val = -0.5 * w3.iter().map(|x| x * x).sum::<f64>();
            let mut g = w3.iter().map(|x| -x).collect::<Vec<f64>>();
            let mut s = vec![0.0; q3 * q3];
            for c in 0..q3 {
                s[c + c * q3] = 1.0;
            }
            let mut sols = Vec::new();
            for (x, &j) in kids.iter().enumerate() {
                let (w, e) = self.child_mode(p, j, w3, &w2s[x], need);
                w2s[x] = w;
                val += e.l;
                if need {
                    for c in 0..q3 {
                        g[c] += e.g3[c];
                    }
                    // h33 - h23' h22^-1 h23
                    let mut sol = vec![0.0; q2 * q3];
                    for b in 0..q3 {
                        let col: Vec<f64> = (0..q2).map(|a| e.h23[a + b * q2]).collect();
                        let v = chan::solve_sym(&e.h22, q2, &col).unwrap_or_else(|| vec![0.0; q2]);
                        sol[b * q2..(b + 1) * q2].copy_from_slice(&v);
                    }
                    for b in 0..q3 {
                        for a in 0..q3 {
                            let corr: f64 = (0..q2).map(|c| e.h23[c + a * q2] * sol[b * q2 + c]).sum();
                            s[a + b * q3] += e.h33[a + b * q3] - corr;
                        }
                    }
                    sols.push(sol);
                }
            }
            (val, g, s, sols)
        };
        let (mut cur, mut g, mut s, mut sols) = profile(&w3, &mut w2s, true);
        for _ in 0..100 {
            let Some(step) = chan::solve_sym(&s, q3, &g) else { break };
            let mut t = 1.0;
            let mut moved = false;
            for _ in 0..40 {
                let wn: Vec<f64> = (0..q3).map(|c| w3[c] + t * step[c]).collect();
                let mut w2n = w2s.clone();
                let (nv, _, _, _) = profile(&wn, &mut w2n, false);
                if nv.is_finite() && nv >= cur - 1e-13 * (1.0 + cur.abs()) {
                    w3 = wn;
                    w2s = w2n;
                    moved = true;
                    break;
                }
                t *= 0.5;
            }
            if !moved {
                break;
            }
            let o = profile(&w3, &mut w2s, true);
            cur = o.0;
            g = o.1;
            s = o.2;
            sols = o.3;
            if step.iter().map(|x| (x * t).abs()).fold(0.0, f64::max) < 1e-11 {
                break;
            }
        }
        // the outer rule: w3 = mode + sqrt(2) C3 z, C3 C3' = S^-1
        let c3 = chan::inv_sym(&s, q3).and_then(|si| chan::chol(&si, q3)).unwrap_or_else(|| {
            let mut m = vec![0.0; q3 * q3];
            for c in 0..q3 {
                m[c + c * q3] = 1.0;
            }
            m
        });
        let ldc3: f64 = (0..q3).map(|c| c3[c + c * q3].ln()).sum::<f64>() + 0.5 * q3 as f64 * 2f64.ln();
        let lg2 = -0.5 * q2 as f64 * (2.0 * std::f64::consts::PI).ln();
        let lg3 = -0.5 * q3 as f64 * (2.0 * std::f64::consts::PI).ln();
        let sq2 = std::f64::consts::SQRT_2;
        let n3 = lw3.len();
        let n2 = lw2.len();
        let np = if grad { self.nf + q2 * (q2 + 1) / 2 + q3 * (q3 + 1) / 2 } else { 0 };
        let mut outer = Vec::with_capacity(n3);
        let mut lt = vec![0.0; n2];
        // (the score: each outer node's sum over children of the inner nodes' weighted scores)
        let mut sm = vec![0.0; n3 * np];
        let np2 = q2 * (q2 + 1) / 2;
        let (nf, nch) = (self.nf, self.nch);
        // (per child: each node's rows' derivatives, their level-2 sums and the node's w2)
        let (mut dbuf, mut gzb, mut wgb, mut dsum) = (Vec::new(), vec![0.0; n2 * q2], vec![0.0; n2 * q2], Vec::new());
        for m in 0..n3 {
            let zm = &z3[m * q3..(m + 1) * q3];
            let wm: Vec<f64> = (0..q3).map(|r| w3[r] + sq2 * (0..=r).map(|c| c3[r + c * q3] * zm[c]).sum::<f64>()).collect();
            let mut a = lg3 - 0.5 * wm.iter().map(|x| x * x).sum::<f64>() + lw3[m] + zm.iter().map(|x| x * x).sum::<f64>();
            for (x, &j) in kids.iter().enumerate() {
                // the child's mode, from its first-order change from the joint mode (Dec 22, 2026:
                // fewer Newton steps than from the joint mode itself)
                let sol = &sols[x];
                let st: Vec<f64> = (0..q2).map(|c| w2s[x][c] - (0..q3).map(|b| sol[b * q2 + c] * (wm[b] - w3[b])).sum::<f64>()).collect();
                let (mu, e) = self.child_mode(p, j, &wm, &st, false);
                let c2 = chan::inv_sym(&e.h22, q2).and_then(|hi| chan::chol(&hi, q2)).unwrap_or_else(|| {
                    let mut mm = vec![0.0; q2 * q2];
                    for c in 0..q2 {
                        mm[c + c * q2] = 1.0;
                    }
                    mm
                });
                let ldc2: f64 = (0..q2).map(|c| c2[c + c * q2].ln()).sum::<f64>() + 0.5 * q2 as f64 * 2f64.ln();
                let (i0, i1) = (self.kid_ptr[j], self.kid_ptr[j + 1]);
                let rows = (i1 - i0) * nch;
                if grad {
                    dbuf.resize(n2 * rows, 0.0);
                }
                for g in 0..n2 {
                    let zg = &z2[g * q2..(g + 1) * q2];
                    let mut wb = [0.0f64; 16];
                    let wg = &mut wb[..q2];
                    for r in 0..q2 {
                        wg[r] = mu[r] + sq2 * (0..=r).map(|c| c2[r + c * q2] * zg[c]).sum::<f64>();
                    }
                    let cl = if grad {
                        wgb[g * q2..(g + 1) * q2].copy_from_slice(wg);
                        self.child_d(p, j, wg, &wm, &mut dbuf[g * rows..(g + 1) * rows], &mut gzb[g * q2..(g + 1) * q2])
                    } else {
                        self.child_val(p, j, wg, &wm)
                    };
                    lt[g] = cl + lg2 - 0.5 * wg.iter().map(|x| x * x).sum::<f64>() + lw2[g] + zg.iter().map(|x| x * x).sum::<f64>();
                }
                let lse = logsumexp(&lt);
                if grad {
                    // the score with the adaptation held fixed, averaged over the inner nodes:
                    // d eta / d beta = jf, d eta / d L2[r, s] = z2[, r] w2[s], d eta / d L3[r, s] =
                    // z3[, r] w3[s] (child_d()), with the sums over the rows taken once
                    let smm = &mut sm[m * np..(m + 1) * np];
                    dsum.clear();
                    dsum.resize(rows, 0.0);
                    let mut a2 = [0.0f64; 256];
                    for g in 0..n2 {
                        let w = (lt[g] - lse).exp();
                        if w == 0.0 {
                            continue;
                        }
                        for (a_, b_) in dsum.iter_mut().zip(&dbuf[g * rows..(g + 1) * rows]) {
                            *a_ += w * b_;
                        }
                        for r in 0..q2 {
                            let gr = w * gzb[g * q2 + r];
                            for s_ in 0..q2 {
                                a2[r + s_ * q2] += gr * wgb[g * q2 + s_];
                            }
                        }
                    }
                    let mut gz3 = [0.0f64; 16];
                    for (x_, &dk) in dsum.iter().enumerate() {
                        if dk == 0.0 {
                            continue;
                        }
                        let r = i0 * nch + x_;
                        for f in 0..nf {
                            smm[f] += dk * self.jf[r * nf + f];
                        }
                        for c in 0..q3 {
                            gz3[c] += dk * self.z3[r * q3 + c];
                        }
                    }
                    for (k, &(r, s_)) in chan::vech_pairs(q2).iter().enumerate() {
                        smm[nf + k] += a2[r + s_ * q2];
                    }
                    for (k, &(r, s_)) in chan::vech_pairs(q3).iter().enumerate() {
                        smm[nf + np2 + k] += gz3[r] * wm[s_];
                    }
                }
                a += lse + ldc2;
            }
            outer.push(a);
        }
        let lo = logsumexp(&outer);
        let mut gk = vec![0.0; np];
        if grad {
            for m in 0..n3 {
                let w = (outer[m] - lo).exp();
                for (a_, b_) in gk.iter_mut().zip(&sm[m * np..(m + 1) * np]) {
                    *a_ += w * b_;
                }
            }
        }
        (lo + ldc3, gk)
    }

    /// the log-likelihood at theta (fixed, vech L2, vech L3), with each school's term
    pub fn loglik(&self, th: &[f64], z2: &[f64], lw2: &[f64], z3: &[f64], lw3: &[f64]) -> Result<(f64, Vec<f64>), String> {
        if th.iter().any(|x| !x.is_finite()) {
            return Err("the parameters are not finite".into());
        }
        let p = self.pre(th);
        let nk = self.sch_ptr.len() - 1;
        let lk: Vec<f64> = (0..nk).into_par_iter().map(|k| self.school(&p, k, z2, lw2, z3, lw3, false).0).collect();
        let ll: f64 = lk.iter().sum();
        if !ll.is_finite() {
            return Err("the log-likelihood is not finite".into());
        }
        Ok((ll, lk))
    }
}

impl Data3 {
    /// the log-likelihood and its score with the quadrature's adaptation (each node's position)
    /// held fixed: within each child the inner nodes' scores averaged with the integrand's
    /// weights, and over the outer nodes likewise
    pub fn loglik_grad(&self, th: &[f64], z2: &[f64], lw2: &[f64], z3: &[f64], lw3: &[f64]) -> Result<(f64, Vec<f64>), String> {
        if th.iter().any(|x| !x.is_finite()) {
            return Err("the parameters are not finite".into());
        }
        let p = self.pre(th);
        let nk = self.sch_ptr.len() - 1;
        let lk: Vec<(f64, Vec<f64>)> = (0..nk).into_par_iter().map(|k| self.school(&p, k, z2, lw2, z3, lw3, true)).collect();
        let ll: f64 = lk.iter().map(|x| x.0).sum();
        if !ll.is_finite() {
            return Err("the log-likelihood is not finite".into());
        }
        let mut g = vec![0.0; th.len()];
        for (_, gk) in &lk {
            for (a, b) in g.iter_mut().zip(gk) {
                *a += b;
            }
        }
        Ok((ll, g))
    }
}

pub struct Fit3 {
    /// the parameters at the estimates (fixed, vech L2, vech L3)
    pub par: Vec<f64>,
    pub ll: f64,
    /// minus the inverse Hessian in (fixed, vech L2, vech L3)
    pub vcov_par: Option<Vec<f64>>,
    pub iterations: usize,
    pub converged: bool,
    pub max_grad: f64,
}

fn step_of(x: f64) -> f64 {
    1e-4 * x.abs().max(1.0)
}

/// Maximize the nested-quadrature log-likelihood from `par0` (fixed, vech L2, vech L3; e.g.
/// the sparse Laplace estimates); `free` marks the parameters estimated (a diagonal tau holds
/// the off-diagonal Cholesky elements at 0).
///
/// The search uses the quadrature's score with its adaptation held fixed (loglik_grad(), one
/// pass over the nodes): quasi-Newton (BFGS) steps from a Newton matrix taken by central
/// differences of that score. Near the maximum the fixed-adaptation score differs from the
/// gradient of the approximation itself by about the quadrature's error, so the search ends with
/// steps on the numerical gradient of the log-likelihood: the estimates are the maximum of the
/// same approximation. Since Dec 22, 2026 those steps are quasi-Newton too (BFGS from the
/// score's differences, at most 8 steps, in place of up to 5 Newton steps with that matrix
/// held), every direction is at most 1 in every parameter, and an updated matrix that gains next
/// to nothing short of convergence (numerical gradient at least 1e-3) is replaced by the score's
/// differences at the current point: where the matrix held had stopped short (a multinomial EG
/// model whose level-2 covariance matrix is all but singular), the search now reaches the
/// maximum. The sampling variances come from the differences of the score at the estimates (2
/// evaluations per parameter, in place of the numerical Hessian's one per pair of parameters).
pub fn fit(d: &Data3, par0: &[f64], free: &[bool], g2: (&[f64], &[f64]), g3: (&[f64], &[f64]), maxit: usize) -> Result<Fit3, String> {
    let (z2, lw2) = grid(g2.0, g2.1, d.q2);
    let (z3, lw3) = grid(g3.0, g3.1, d.q3);
    let f = |a: &[f64]| d.loglik(a, &z2, &lw2, &z3, &lw3).map(|x| x.0);
    let fg = |a: &[f64]| d.loglik_grad(a, &z2, &lw2, &z3, &lw3);
    let idx: Vec<usize> = (0..par0.len()).filter(|&k| free[k]).collect();
    let m = idx.len();
    let nt = par0.len();
    // the numerical gradient of the log-likelihood (central differences)
    let num_grad = |a: &[f64]| -> Result<Vec<f64>, String> {
        let mut g = vec![0.0; nt];
        for &k in &idx {
            let h = step_of(a[k]);
            let mut b = a.to_vec();
            b[k] += h;
            let fp = f(&b)?;
            b[k] = a[k] - h;
            let fm = f(&b)?;
            g[k] = (fp - fm) / (2.0 * h);
        }
        Ok(g)
    };
    // minus the Hessian (free parameters, column-major): central differences of the score, symmetrized
    let score_b = |a: &[f64]| -> Result<Vec<f64>, String> {
        let mut b = vec![0.0; m * m];
        for (c, &kc) in idx.iter().enumerate() {
            let h = step_of(a[kc]);
            let mut x = a.to_vec();
            x[kc] += h;
            let gp = fg(&x)?.1;
            x[kc] = a[kc] - h;
            let gm = fg(&x)?.1;
            for (r, &kr) in idx.iter().enumerate() {
                b[r + c * m] = -(gp[kr] - gm[kr]) / (2.0 * h);
            }
        }
        for c in 0..m {
            for r in 0..c {
                let v = 0.5 * (b[r + c * m] + b[c + r * m]);
                b[r + c * m] = v;
                b[c + r * m] = v;
            }
        }
        Ok(b)
    };
    let dir_of = |bm: &[f64], g: &[f64]| -> Result<Vec<f64>, String> {
        let mut a = bm.to_vec();
        let me = chan::min_eigen(&a, m);
        let scale = (0..m).map(|k| a[k + k * m].abs()).fold(1e-8, f64::max);
        if !(me > 1e-10 * scale) {
            for k in 0..m {
                a[k + k * m] += -me + 1e-6 * scale;
            }
        }
        let gi: Vec<f64> = idx.iter().map(|&k| g[k]).collect();
        let mut dir = chan::solve_sym(&a, m, &gi).ok_or_else(|| "the information matrix is singular".to_string())?;
        // at most 1 in every parameter: a long step far from the maximum costs halvings
        let big = dir.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if big > 1.0 {
            dir.iter_mut().for_each(|x| *x /= big);
        }
        Ok(dir)
    };
    // BFGS on B (minus the Hessian) from the step and the change in the gradient
    let bfgs = |bm: &mut Vec<f64>, par: &[f64], pold: &[f64], g: &[f64], gold: &[f64]| {
        let sv: Vec<f64> = idx.iter().map(|&k| par[k] - pold[k]).collect();
        let yv: Vec<f64> = idx.iter().map(|&k| -(g[k] - gold[k])).collect();
        let sy: f64 = (0..m).map(|r| sv[r] * yv[r]).sum();
        let bs: Vec<f64> = (0..m).map(|r| (0..m).map(|c| bm[r + c * m] * sv[c]).sum()).collect();
        let sbs: f64 = (0..m).map(|r| sv[r] * bs[r]).sum();
        if sy > 1e-12 * sbs.abs().max(1e-300) && sbs > 0.0 {
            for c in 0..m {
                for r in 0..m {
                    bm[r + c * m] += yv[r] * yv[c] / sy - bs[r] * bs[c] / sbs;
                }
            }
        }
    };
    // a step along dir, halved until the log-likelihood doesn't fall: (accepted, new value)
    let line = |par: &mut Vec<f64>, cur: &mut f64, dir: &[f64]| -> bool {
        let mut t = 1.0;
        for _ in 0..40 {
            let mut pn = par.clone();
            for (r, &k) in idx.iter().enumerate() {
                pn[k] += t * dir[r];
            }
            if let Ok(v) = f(&pn) {
                if v >= *cur - 1e-10 * (1.0 + cur.abs()) {
                    *par = pn;
                    *cur = v;
                    return true;
                }
            }
            t *= 0.5;
        }
        false
    };
    let mut par = par0.to_vec();
    let (mut cur, mut g) = fg(&par)?;
    let mut bm = score_b(&par)?;
    let mut fresh = true;
    let mut it = 0;
    let mut flat = false;
    while it < maxit {
        it += 1;
        let dir = dir_of(&bm, &g)?;
        let old = cur;
        let pold = par.clone();
        let accepted = line(&mut par, &mut cur, &dir);
        if !accepted && !fresh {
            // the updated matrix failed: start again from the score's differences
            bm = score_b(&par)?;
            fresh = true;
            continue;
        }
        let gold = g.clone();
        g = fg(&par)?.1;
        let mg = idx.iter().map(|&k| g[k].abs()).fold(0.0, f64::max);
        flat = accepted && (cur - old).abs() < 1e-9 * (1.0 + cur.abs());
        if !accepted || flat || mg < 1e-6 {
            break;
        }
        bfgs(&mut bm, &par, &pold, &g, &gold);
        fresh = false;
    }
    // the maximum of the approximation itself: quasi-Newton steps on its numerical gradient,
    // from the Newton matrix of the score's differences
    let mut bfix = score_b(&par)?;
    let mut bpar = par.clone();
    let mut bq = bfix.clone();
    let mut updated = false;
    let mut gn = num_grad(&par)?;
    let mut mg = idx.iter().map(|&k| gn[k].abs()).fold(0.0, f64::max);
    let mut steps = 0;
    while mg >= 1e-6 && it < maxit && steps < 8 {
        it += 1;
        steps += 1;
        let dir = dir_of(&bq, &gn)?;
        let old = cur;
        let pold = par.clone();
        if !line(&mut par, &mut cur, &dir) {
            if updated {
                bq = bfix.clone();
                updated = false;
                continue;
            }
            break;
        }
        let gold = gn.clone();
        gn = num_grad(&par)?;
        mg = idx.iter().map(|&k| gn[k].abs()).fold(0.0, f64::max);
        flat = (cur - old).abs() < 1e-9 * (1.0 + cur.abs());
        if flat && updated && mg >= 1e-3 {
            // next to no gain from the updated matrix short of convergence: a fresh one from the
            // score's differences
            bfix = score_b(&par)?;
            bpar = par.clone();
            bq = bfix.clone();
            updated = false;
            continue;
        }
        if flat {
            break;
        }
        bfgs(&mut bq, &par, &pold, &gn, &gold);
        updated = true;
    }
    // the sampling variances: the score's differences at the estimates (those at the end of
    // the search if the estimates have since moved by at most 1e-4)
    let moved = idx.iter().map(|&k| (par[k] - bpar[k]).abs()).fold(0.0, f64::max);
    let bfin = if moved > 1e-4 { score_b(&par)? } else { bfix };
    let converged = mg < 1e-3 || flat;
    let vcov_par = chan::inv_sym(&bfin, m).map(|ai| {
        let mut v = vec![0.0; nt * nt];
        for (c, &kc) in idx.iter().enumerate() {
            for (r, &kr) in idx.iter().enumerate() {
                v[kr + kc * nt] = ai[r + c * m];
            }
        }
        v
    });
    Ok(Fit3 { par, ll: cur, vcov_par, iterations: it, converged, max_grad: mg })
}
