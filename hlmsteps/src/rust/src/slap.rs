//! The sparse Laplace approximation for generalized linear mixed models whose random effects
//! are crossed or multiple-membership (hlmsteps' R/slap.R is its R twin).
//!
//! Each observation's log-likelihood is written in a few linear predictors (channels, as in
//! chan.rs), ch = c0 + Jf beta + Z u, where u holds every classification's random effects,
//! unit by unit: class k has J_k units with q_k effects each, u_kj ~ N(0, T_k). With
//! T_k = L_k L_k' and u_kj = L_k v_kj, v ~ N(0, I) (so a singular T_k is fine), the marginal
//! likelihood is approximated at the joint mode of v (Skaug & Fournier, 2006; TMB):
//!
//!   log L(theta) ~ max_v [ sum_i l_i(ch_i) - |v|^2 / 2 ] - log|H| / 2,
//!   H = A' W A + I, A = Z Lambda (sparse), W = minus the channels' second derivatives,
//!
//! H's sparse Cholesky factor (faer, AMD ordering, symbolic once) gives the Newton steps for
//! v and log|H|. The outer parameters (beta, then each class's Cholesky factor row-wise) are
//! found by Newton-Raphson on numerical derivatives of the approximation itself, whose
//! numerical Hessian at the end gives the sampling variances. `precision()` gives the joint
//! precision of (v, theta) at the mode for preconditioning a sampler (Monnahan, Kristensen,
//! Thorson & Carpenter, 2026).

use crate::chan::{self, Family};
use faer::dyn_stack::{MemBuffer, MemStack, StackReq};
use faer::sparse::linalg::cholesky::{factorize_symbolic_cholesky, supernodal, CholeskySymbolicParams, LltRef, SymbolicCholesky, SymbolicCholeskyRaw, SymmetricOrdering};
use faer::sparse::{SparseColMatRef, SymbolicSparseColMat};
use faer::{Conj, MatMut, Par, Side};

pub struct SData {
    pub fam: Family,
    pub nch: usize,
    pub nf: usize,
    pub y: Vec<f64>,
    pub nt: Vec<f64>,
    pub kind: Vec<u8>,
    pub w1: Vec<f64>,
    pub c0: Vec<f64>,
    /// (n nch) x nf, row-major
    pub jf: Vec<f64>,
    /// the random effects' design, channel row by channel row (CSR): u's indices and values
    pub zp: Vec<usize>,
    pub zi: Vec<usize>,
    pub zx: Vec<f64>,
    /// the classifications: (random effects per unit q, units J); u is class 0's units' effects
    /// unit by unit, then class 1's, ...
    pub classes: Vec<(usize, usize)>,
}

/// One term of A = Z Lambda: in channel row r, v's local column `lc` times z L_k[a, b]
#[derive(Clone, Copy)]
struct Term {
    lc: usize,
    class: usize,
    lidx: usize,
    z: f64,
}

/// The precomputed structure: each observation's local v columns, its channel rows' terms,
/// and the positions of its contributions in H's lower triangle
pub struct Sys {
    m: usize,
    offs: Vec<usize>,
    /// observation i's local columns (global v indices, ascending)
    loc_ptr: Vec<usize>,
    loc: Vec<usize>,
    /// channel row r's terms
    term_ptr: Vec<usize>,
    terms: Vec<Term>,
    /// observation i's positions in H's values, local pairs (a >= b) in order
    pos_ptr: Vec<usize>,
    pos: Vec<usize>,
    pos_diag: Vec<usize>,
    sym: SymbolicSparseColMat<usize>,
    chol: SymbolicCholesky<usize>,
    scratch: StackReq,
}

pub struct SFit {
    pub fixed: Vec<f64>,
    /// each class's covariance matrix (q x q, column-major)
    pub tau: Vec<Vec<f64>>,
    /// the Laplace approximation of the log-likelihood
    pub ll: f64,
    /// minus the inverse Hessian in (fixed, then each class's vech T), column-major
    pub vcov: Option<Vec<f64>>,
    /// the same in the fit's own parameters (fixed, then each class's Cholesky factor)
    pub vcov_par: Option<Vec<f64>>,
    /// the random effects' modes (u = Lambda v)
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub iterations: usize,
    pub converged: bool,
    pub max_grad: f64,
    /// the outer parameters at the estimates (fixed, then each class's Cholesky factor)
    pub par: Vec<f64>,
}

fn class_of(classes: &[(usize, usize)], offs: &[usize], c: usize) -> (usize, usize, usize) {
    let mut k = 0;
    while k + 1 < classes.len() && c >= offs[k + 1] {
        k += 1;
    }
    let q = classes[k].0;
    let rel = c - offs[k];
    (k, rel / q, rel % q)
}

impl Sys {
    pub fn new(d: &SData) -> Result<Sys, String> {
        let n = d.y.len();
        let nch = d.nch;
        let mut offs = vec![0usize];
        for &(q, j) in &d.classes {
            offs.push(offs.last().unwrap() + q * j);
        }
        let m = *offs.last().unwrap();
        if m == 0 {
            return Err("the model has no random effects".into());
        }
        let vp: Vec<Vec<(usize, usize)>> = d.classes.iter().map(|&(q, _)| chan::vech_pairs(q)).collect();
        let (mut loc_ptr, mut loc, mut term_ptr, mut terms) = (vec![0usize], Vec::new(), vec![0usize], Vec::new());
        let mut lower: Vec<(usize, usize)> = (0..m).map(|c| (c, c)).collect();
        for i in 0..n {
            // the global v columns this observation touches
            let mut raw: Vec<(usize, usize, usize, usize, f64)> = Vec::new(); // (row k, vcol, class, lidx, z)
            for k in 0..nch {
                let r = i * nch + k;
                for t in d.zp[r]..d.zp[r + 1] {
                    let (cl, j, a) = class_of(&d.classes, &offs, d.zi[t]);
                    let q = d.classes[cl].0;
                    for b in 0..=a {
                        let lidx = vp[cl].iter().position(|&p| p == (a, b)).unwrap();
                        raw.push((k, offs[cl] + j * q + b, cl, lidx, d.zx[t]));
                    }
                }
            }
            let mut cols: Vec<usize> = raw.iter().map(|x| x.1).collect();
            cols.sort_unstable();
            cols.dedup();
            for k in 0..nch {
                for x in raw.iter().filter(|x| x.0 == k) {
                    terms.push(Term { lc: cols.binary_search(&x.1).unwrap(), class: x.2, lidx: x.3, z: x.4 });
                }
                term_ptr.push(terms.len());
            }
            for (a, &ca) in cols.iter().enumerate() {
                for &cb in &cols[..=a] {
                    lower.push((cb, ca)); // (col, row), row >= col
                }
            }
            loc.extend_from_slice(&cols);
            loc_ptr.push(loc.len());
        }
        lower.sort_unstable();
        lower.dedup();
        let mut col_ptr = vec![0usize; m + 1];
        let mut row_idx = Vec::with_capacity(lower.len());
        for &(c, r) in &lower {
            col_ptr[c + 1] += 1;
            row_idx.push(r);
        }
        for c in 0..m {
            col_ptr[c + 1] += col_ptr[c];
        }
        let posf = |r: usize, c: usize| -> usize {
            let s = &row_idx[col_ptr[c]..col_ptr[c + 1]];
            col_ptr[c] + s.binary_search(&r).expect("pattern")
        };
        let (mut pos_ptr, mut pos) = (vec![0usize], Vec::new());
        for i in 0..n {
            let cols = &loc[loc_ptr[i]..loc_ptr[i + 1]];
            for a in 0..cols.len() {
                for b in 0..=a {
                    pos.push(posf(cols[a], cols[b]));
                }
            }
            pos_ptr.push(pos.len());
        }
        let pos_diag: Vec<usize> = (0..m).map(|c| posf(c, c)).collect();
        let sym = SymbolicSparseColMat::new_checked(m, m, col_ptr, None, row_idx);
        // (faer's AMD ordering once panicked on a crossed design; then a minimum-degree order,
        // as gibbs.rs)
        let amd = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            factorize_symbolic_cholesky(sym.as_ref(), Side::Lower, SymmetricOrdering::Amd, CholeskySymbolicParams::default())
        }));
        let chol = match amd {
            Ok(r) => r.map_err(|e| format!("{e:?}"))?,
            Err(_) => {
                let mut deg = vec![0usize; m];
                for c in 0..m {
                    for &r in &sym.row_idx()[sym.col_ptr()[c]..sym.col_ptr()[c + 1]] {
                        deg[c] += 1;
                        if r != c {
                            deg[r] += 1;
                        }
                    }
                }
                let mut fwd: Vec<usize> = (0..m).collect();
                fwd.sort_by_key(|&c| (deg[c], c));
                let mut inv = vec![0usize; m];
                for (i, &c) in fwd.iter().enumerate() {
                    inv[c] = i;
                }
                let pm = faer::perm::PermRef::new_checked(&fwd, &inv, m);
                factorize_symbolic_cholesky(sym.as_ref(), Side::Lower, SymmetricOrdering::Custom(pm), CholeskySymbolicParams::default()).map_err(|e| format!("{e:?}"))?
            }
        };
        let scratch = StackReq::any_of(&[chol.factorize_numeric_llt_scratch::<f64>(Par::Seq, Default::default()), chol.solve_in_place_scratch::<f64>(1, Par::Seq)]);
        Ok(Sys { m, offs, loc_ptr, loc, term_ptr, terms, pos_ptr, pos, pos_diag, sym, chol, scratch })
    }

    #[allow(dead_code)]
    pub fn m(&self) -> usize {
        self.m
    }

    fn logdet(&self, lval: &[f64]) -> f64 {
        let mut s = 0.0;
        match self.chol.raw() {
            SymbolicCholeskyRaw::Simplicial(sc) => {
                let cp = sc.factor().col_ptr();
                for c in 0..self.m {
                    s += lval[cp[c]].ln();
                }
            }
            SymbolicCholeskyRaw::Supernodal(sc) => {
                let l = supernodal::SupernodalLltRef::new(sc, lval);
                for t in 0..sc.n_supernodes() {
                    let b = l.supernode(t).val();
                    for i in 0..b.ncols() {
                        s += b[(i, i)].ln();
                    }
                }
            }
        }
        2.0 * s
    }
}

/// The classes' Cholesky factors (lower, column-major) from the outer parameters' tail
fn factors(d: &SData, par: &[f64]) -> Vec<Vec<f64>> {
    let mut out = Vec::new();
    let mut o = d.nf;
    for &(q, _) in &d.classes {
        let mut l = vec![0.0; q * q];
        for &(r, s) in &chan::vech_pairs(q) {
            l[r + s * q] = par[o];
            o += 1;
        }
        out.push(l);
    }
    out
}

/// The inner problem at the outer parameters: the mode of v (from `start`), the joint
/// log-density there and log|H|
pub struct Inner {
    pub f: f64,
    pub logdet: f64,
    pub v: Vec<f64>,
}

/// A's values (term by term) and the fixed part of each channel row
fn setup(d: &SData, sys: &Sys, par: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let ls = factors(d, par);
    let vp: Vec<Vec<(usize, usize)>> = d.classes.iter().map(|&(q, _)| chan::vech_pairs(q)).collect();
    let aval: Vec<f64> = sys
        .terms
        .iter()
        .map(|t| {
            let q = d.classes[t.class].0;
            let (a, b) = vp[t.class][t.lidx];
            t.z * ls[t.class][a + b * q]
        })
        .collect();
    let nr = d.c0.len();
    let fe: Vec<f64> = (0..nr).map(|r| d.c0[r] + (0..d.nf).map(|f| d.jf[r * d.nf + f] * par[f]).sum::<f64>()).collect();
    (aval, fe)
}

/// The joint log-density, its gradient in v and H's values (need 2), at v
fn joint(d: &SData, sys: &Sys, aval: &[f64], fe: &[f64], v: &[f64], need: u8, g: &mut [f64], hval: &mut [f64]) -> f64 {
    let (n, nch) = (d.y.len(), d.nch);
    let mut f = -0.5 * v.iter().map(|x| x * x).sum::<f64>();
    if need >= 1 {
        for (gi, vi) in g.iter_mut().zip(v) {
            *gi = -vi;
        }
    }
    if need >= 2 {
        hval.iter_mut().for_each(|x| *x = 0.0);
        for &p in &sys.pos_diag {
            hval[p] += 1.0;
        }
    }
    let mut ch = vec![0.0; nch];
    let mut dch = vec![0.0; nch];
    let mut ddch = vec![0.0; nch * nch];
    let mut a_loc: Vec<f64> = Vec::new();
    for i in 0..n {
        let w = d.w1[i];
        if w == 0.0 {
            continue;
        }
        let cols = &sys.loc[sys.loc_ptr[i]..sys.loc_ptr[i + 1]];
        let nl = cols.len();
        a_loc.clear();
        a_loc.resize(nch * nl, 0.0);
        for k in 0..nch {
            let r = i * nch + k;
            for t in sys.term_ptr[r]..sys.term_ptr[r + 1] {
                a_loc[k * nl + sys.terms[t].lc] += aval[t];
            }
            ch[k] = fe[r] + (0..nl).map(|c| a_loc[k * nl + c] * v[cols[c]]).sum::<f64>();
        }
        dch.iter_mut().for_each(|x| *x = 0.0);
        ddch.iter_mut().for_each(|x| *x = 0.0);
        f += w * chan::obs_ll(&d.fam, d.y[i], d.nt[i], d.kind[i], &ch, &mut dch, &mut ddch);
        if need >= 1 {
            for c in 0..nl {
                g[cols[c]] += w * (0..nch).map(|k| a_loc[k * nl + c] * dch[k]).sum::<f64>();
            }
        }
        if need >= 2 {
            let pos = &sys.pos[sys.pos_ptr[i]..sys.pos_ptr[i + 1]];
            let mut t = 0;
            for a in 0..nl {
                for b in 0..=a {
                    let mut s = 0.0;
                    for k1 in 0..nch {
                        let x1 = a_loc[k1 * nl + a];
                        if x1 == 0.0 {
                            continue;
                        }
                        for k2 in 0..nch {
                            s -= x1 * ddch[k1 + k2 * nch] * a_loc[k2 * nl + b];
                        }
                    }
                    hval[pos[t]] += w * s;
                    t += 1;
                }
            }
        }
    }
    f
}

/// The mode of v at the outer parameters, by Newton-Raphson with sparse Cholesky steps
pub fn inner(d: &SData, sys: &Sys, par: &[f64], start: &[f64]) -> Result<Inner, String> {
    let m = sys.m;
    let (aval, fe) = setup(d, sys, par);
    let mut v = start.to_vec();
    let mut g = vec![0.0; m];
    let mut hval = vec![0.0; sys.sym.row_idx().len()];
    let mut lval = vec![0.0; sys.chol.len_val()];
    let mut buf = MemBuffer::new(sys.scratch);
    let mut cur = joint(d, sys, &aval, &fe, &v, 2, &mut g, &mut hval);
    if !cur.is_finite() {
        v.iter_mut().for_each(|x| *x = 0.0);
        cur = joint(d, sys, &aval, &fe, &v, 2, &mut g, &mut hval);
        if !cur.is_finite() {
            return Err("the log-likelihood is not finite at the starting values".into());
        }
    }
    let factor = |hv: &[f64], lv: &mut [f64], buf: &mut MemBuffer| -> bool {
        let qm = SparseColMatRef::new(sys.sym.as_ref(), hv);
        sys.chol.factorize_numeric_llt(lv, qm, Side::Lower, Default::default(), Par::Seq, MemStack::new(buf), Default::default()).is_ok()
    };
    let mut g2 = vec![0.0; m];
    let mut h2 = vec![0.0; hval.len()];
    for _ in 0..200 {
        // the Newton step (H shifted if it isn't positive definite)
        let mut shift = 0.0;
        let mut hs = hval.clone();
        let mut ok = factor(&hs, &mut lval, &mut buf);
        while !ok && shift < 1e8 {
            shift = if shift == 0.0 { 1e-4 } else { shift * 10.0 };
            hs.copy_from_slice(&hval);
            for &p in &sys.pos_diag {
                hs[p] += shift;
            }
            ok = factor(&hs, &mut lval, &mut buf);
        }
        if !ok {
            return Err("the random effects' posterior has no mode".into());
        }
        let mut step = g.clone();
        LltRef::new(&sys.chol, &lval).solve_in_place_with_conj(Conj::No, MatMut::from_column_major_slice_mut(&mut step, m, 1), Par::Seq, MemStack::new(&mut buf));
        let mut t = 1.0;
        let mut moved = false;
        for _ in 0..40 {
            let vn: Vec<f64> = (0..m).map(|c| v[c] + t * step[c]).collect();
            let nv = joint(d, sys, &aval, &fe, &vn, 2, &mut g2, &mut h2);
            if nv.is_finite() && nv >= cur - 1e-12 * (1.0 + cur.abs()) {
                v = vn;
                cur = nv;
                g.copy_from_slice(&g2);
                hval.copy_from_slice(&h2);
                moved = true;
                break;
            }
            t *= 0.5;
        }
        let sz = step.iter().map(|x| (x * t).abs()).fold(0.0, f64::max);
        if !moved || sz < 1e-11 {
            break;
        }
    }
    if !factor(&hval, &mut lval, &mut buf) {
        return Err("the random effects' posterior is not concave at its mode".into());
    }
    Ok(Inner { f: cur, logdet: sys.logdet(&lval), v })
}

/// The Laplace approximation of the log-likelihood at the outer parameters
pub fn laplace(d: &SData, sys: &Sys, par: &[f64], start: &[f64]) -> Result<(f64, Vec<f64>), String> {
    let r = inner(d, sys, par, start)?;
    Ok((r.f - 0.5 * r.logdet, r.v))
}

fn num_step(x: f64) -> f64 {
    1e-4 * x.abs().max(1.0)
}

/// Fit by Newton-Raphson on numerical derivatives of the approximation. `diag[k]`: class k's
/// covariance matrix diagonal.
pub fn fit(d: &SData, fixed0: &[f64], diag: &[bool], maxit: usize) -> Result<SFit, String> {
    let sys = Sys::new(d)?;
    let m = sys.m;
    let nf = d.nf;
    let mut par: Vec<f64> = fixed0.to_vec();
    let mut free: Vec<bool> = vec![true; nf];
    for (k, &(q, _)) in d.classes.iter().enumerate() {
        for &(r, s) in &chan::vech_pairs(q) {
            par.push(if r == s { 0.5f64.sqrt() } else { 0.0 });
            free.push(r == s || !diag.get(k).copied().unwrap_or(false));
        }
    }
    let np = par.len();
    let idx: Vec<usize> = (0..np).filter(|&k| free[k]).collect();
    let nfree = idx.len();
    let mut v0 = vec![0.0; m];
    let (mut cur, v) = laplace(d, &sys, &par, &v0)?;
    v0 = v;
    let f_at = |p: &[f64], st: &[f64]| -> Result<f64, String> { laplace(d, &sys, p, st).map(|x| x.0) };
    // the gradient (steps h) and Hessian (steps 10 h) on the free parameters
    let derivs = |p: &[f64], f0: f64, st: &[f64], hess: bool| -> Result<(Vec<f64>, Vec<f64>), String> {
        let mut g = vec![0.0; nfree];
        for (a, &k) in idx.iter().enumerate() {
            let h = num_step(p[k]);
            let mut x = p.to_vec();
            x[k] += h;
            let fp = f_at(&x, st)?;
            x[k] = p[k] - h;
            let fm = f_at(&x, st)?;
            g[a] = (fp - fm) / (2.0 * h);
        }
        let mut hm = vec![0.0; nfree * nfree];
        if hess {
            let mut fp = vec![0.0; nfree];
            let mut fm = vec![0.0; nfree];
            for (a, &k) in idx.iter().enumerate() {
                let h = 10.0 * num_step(p[k]);
                let mut x = p.to_vec();
                x[k] += h;
                fp[a] = f_at(&x, st)?;
                x[k] = p[k] - h;
                fm[a] = f_at(&x, st)?;
                hm[a + a * nfree] = (fp[a] - 2.0 * f0 + fm[a]) / (h * h);
            }
            for a in 0..nfree {
                for b in a + 1..nfree {
                    let (ka, kb) = (idx[a], idx[b]);
                    let (ha, hb) = (10.0 * num_step(p[ka]), 10.0 * num_step(p[kb]));
                    let mut x = p.to_vec();
                    x[ka] += ha;
                    x[kb] += hb;
                    let pp = f_at(&x, st)?;
                    x[ka] = p[ka] - ha;
                    x[kb] = p[kb] - hb;
                    let mm = f_at(&x, st)?;
                    let val = (pp + mm - fp[a] - fm[a] - fp[b] - fm[b] + 2.0 * f0) / (2.0 * ha * hb);
                    hm[a + b * nfree] = val;
                    hm[b + a * nfree] = val;
                }
            }
        }
        Ok((g, hm))
    };
    let mut it = 0;
    let mut converged = false;
    let mut mg = f64::INFINITY;
    while it < maxit {
        it += 1;
        let (g, hm) = derivs(&par, cur, &v0, true)?;
        mg = g.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if mg < 1e-6 {
            converged = true;
            break;
        }
        let mut a: Vec<f64> = hm.iter().map(|x| -x).collect();
        let me = chan::min_eigen(&a, nfree);
        let scale = (0..nfree).map(|k| a[k + k * nfree].abs()).fold(1e-8, f64::max);
        if !(me > 1e-10 * scale) {
            for k in 0..nfree {
                a[k + k * nfree] += -me + 1e-6 * scale;
            }
        }
        let dir = chan::solve_sym(&a, nfree, &g).ok_or("the information matrix is singular")?;
        let mut t = 1.0;
        let mut accepted = false;
        let old = cur;
        for _ in 0..40 {
            let mut pn = par.clone();
            for (r, &k) in idx.iter().enumerate() {
                pn[k] += t * dir[r];
            }
            if let Ok((fv, vn)) = laplace(d, &sys, &pn, &v0) {
                if fv.is_finite() && fv >= cur - 1e-10 * (1.0 + cur.abs()) {
                    par = pn;
                    cur = fv;
                    v0 = vn;
                    accepted = true;
                    break;
                }
            }
            t *= 0.5;
        }
        let step = dir.iter().map(|x| (x * t).abs()).fold(0.0, f64::max);
        if !accepted || (step < 1e-6 && (cur - old).abs() < 1e-9 * (1.0 + cur.abs())) {
            converged = accepted || mg < 1e-3;
            break;
        }
    }
    // the sampling variances: minus the inverse Hessian, carried from the Cholesky factors to
    // the covariance matrices' elements (the delta method)
    let (g, hm) = derivs(&par, cur, &v0, true)?;
    mg = mg.min(g.iter().map(|x| x.abs()).fold(0.0, f64::max));
    let a: Vec<f64> = hm.iter().map(|x| -x).collect();
    let vfree = chan::inv_sym(&a, nfree);
    // Jacobian d (fixed, vech T) / d par (np x np, column-major)
    let mut jac = vec![0.0; np * np];
    for k in 0..nf {
        jac[k + k * np] = 1.0;
    }
    let ls = factors(d, &par);
    let mut o = nf;
    for (cl, &(q, _)) in d.classes.iter().enumerate() {
        let pairs = chan::vech_pairs(q);
        let l = &ls[cl];
        for (a, &(r, s)) in pairs.iter().enumerate() {
            for (b, &(t, u)) in pairs.iter().enumerate() {
                // d T_rs / d L_tu = delta(r,t) L_su + delta(s,t) L_ru
                let mut val = 0.0;
                if r == t {
                    val += l[s + u * q];
                }
                if s == t {
                    val += l[r + u * q];
                }
                jac[(o + a) + (o + b) * np] = val;
            }
        }
        o += pairs.len();
    }
    let vcov_par = vfree.as_ref().map(|vf| {
        let mut vp = vec![0.0; np * np];
        for (c, &kc) in idx.iter().enumerate() {
            for (r, &kr) in idx.iter().enumerate() {
                vp[kr + kc * np] = vf[r + c * nfree];
            }
        }
        vp
    });
    let vcov = vcov_par.as_ref().map(|vp| {
        // J V J'
        let mut jv = vec![0.0; np * np];
        for r in 0..np {
            for c in 0..np {
                jv[r + c * np] = (0..np).map(|k| jac[r + k * np] * vp[k + c * np]).sum();
            }
        }
        let mut out = vec![0.0; np * np];
        for r in 0..np {
            for c in 0..np {
                out[r + c * np] = (0..np).map(|k| jv[r + k * np] * jac[c + k * np]).sum();
            }
        }
        out
    });
    let tau: Vec<Vec<f64>> = d
        .classes
        .iter()
        .zip(&ls)
        .map(|(&(q, _), l)| {
            let mut t = vec![0.0; q * q];
            for r in 0..q {
                for c in 0..q {
                    t[r + c * q] = (0..q).map(|k| l[r + k * q] * l[c + k * q]).sum();
                }
            }
            t
        })
        .collect();
    // u = Lambda v
    let mut u = vec![0.0; m];
    for (cl, &(q, j)) in d.classes.iter().enumerate() {
        let l = &ls[cl];
        for jj in 0..j {
            let base = sys.offs[cl] + jj * q;
            for a in 0..q {
                u[base + a] = (0..=a).map(|b| l[a + b * q] * v0[base + b]).sum();
            }
        }
    }
    Ok(SFit { fixed: par[..nf].to_vec(), tau, ll: cur, vcov, vcov_par, u, v: v0, iterations: it, converged, max_grad: mg, par })
}

/// Fixed-effects starting values: the model without random effects (chan.rs's Newton)
#[allow(dead_code)]
pub fn fixed_start(d: &SData, start: &[f64]) -> Vec<f64> {
    let n = d.y.len();
    let cd = chan::Data {
        fam: d.fam.clone(),
        nch: d.nch,
        nf: d.nf,
        q: 0,
        y: d.y.clone(),
        nt: d.nt.clone(),
        kind: d.kind.clone(),
        w1: d.w1.clone(),
        c0: d.c0.clone(),
        jf: d.jf.clone(),
        jv: Vec::new(),
        ptr: vec![0, n],
        w2: vec![1.0],
    };
    chan::fixed_start(&cd, start, 100)
}

/// The joint log posterior (up to a constant) of (v, par) and its gradient, for sampling:
/// `x` = (v, the fixed parameters, each class's Cholesky factor row by row with its diagonal on
/// the log scale). Priors: normal with SD `sd_fixed` on the fixed parameters, uniform on the
/// factor's diagonal elements (so uniform on the SD with one random effect; Gelman, 2006) and
/// flat on its other elements; v ~ N(0, I).
pub fn logpost(d: &SData, sys: &Sys, x: &[f64], sd_fixed: f64, grad: &mut [f64]) -> f64 {
    let m = sys.m;
    let nf = d.nf;
    let (n, nch) = (d.y.len(), d.nch);
    let v = &x[..m];
    // the factors in their own scale
    let mut par = x[m..].to_vec();
    let mut lp = 0.0;
    let mut o = nf;
    let mut diag_idx = Vec::new();
    for &(q, _) in &d.classes {
        for &(r, s) in &chan::vech_pairs(q) {
            if r == s {
                lp += par[o]; // log Jacobian of exp
                par[o] = par[o].exp();
                diag_idx.push(o);
            }
            o += 1;
        }
    }
    let (aval, fe) = setup(d, sys, &par);
    grad.iter_mut().for_each(|g| *g = 0.0);
    lp -= 0.5 * v.iter().map(|a| a * a).sum::<f64>();
    for c in 0..m {
        grad[c] = -v[c];
    }
    for f in 0..nf {
        lp -= 0.5 * par[f] * par[f] / (sd_fixed * sd_fixed);
        grad[m + f] = -par[f] / (sd_fixed * sd_fixed);
    }
    // each class's offset in the factor parameters
    let mut loff = Vec::new();
    let mut oo = nf;
    for &(q, _) in &d.classes {
        loff.push(oo);
        oo += q * (q + 1) / 2;
    }
    let mut gl = vec![0.0; par.len()];
    let mut ch = vec![0.0; nch];
    let mut dch = vec![0.0; nch];
    let mut ddch = vec![0.0; nch * nch];
    for i in 0..n {
        let w = d.w1[i];
        if w == 0.0 {
            continue;
        }
        let cols = &sys.loc[sys.loc_ptr[i]..sys.loc_ptr[i + 1]];
        for k in 0..nch {
            let r = i * nch + k;
            let mut s = fe[r];
            for t in sys.term_ptr[r]..sys.term_ptr[r + 1] {
                s += aval[t] * v[cols[sys.terms[t].lc]];
            }
            ch[k] = s;
        }
        dch.iter_mut().for_each(|a| *a = 0.0);
        ddch.iter_mut().for_each(|a| *a = 0.0);
        lp += w * chan::obs_ll(&d.fam, d.y[i], d.nt[i], d.kind[i], &ch, &mut dch, &mut ddch);
        for k in 0..nch {
            let r = i * nch + k;
            let gr = w * dch[k];
            if gr == 0.0 {
                continue;
            }
            for f in 0..nf {
                grad[m + f] += gr * d.jf[r * nf + f];
            }
            for t in sys.term_ptr[r]..sys.term_ptr[r + 1] {
                let tm = &sys.terms[t];
                let col = cols[tm.lc];
                grad[col] += gr * aval[t];
                gl[loff[tm.class] + tm.lidx] += gr * tm.z * v[col];
            }
        }
    }
    for k in nf..par.len() {
        grad[m + k] = gl[k];
    }
    for &k in &diag_idx {
        grad[m + k] = grad[m + k] * par[k] + 1.0;
    }
    lp
}

/// A design and its structure, kept between calls of the sampler
pub struct State {
    pub d: SData,
    pub sys: Sys,
}
