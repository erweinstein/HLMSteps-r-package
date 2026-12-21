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
//! found by Newton-Raphson with the approximation's analytic gradient (`lgrad()`) and a
//! Hessian from central differences of it, which at the end gives the sampling variances
//! (until Dec 21, 2026 both came from differences of the approximation itself). `precision()` gives the joint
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
    /// a simplicial factorization in the same order, for the selected inverse (lgrad)
    schol: SymbolicCholesky<usize>,
    sscratch: StackReq,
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
        let schol = {
            let mut prm = CholeskySymbolicParams::default();
            prm.supernodal_flop_ratio_threshold = faer::sparse::linalg::SupernodalThreshold::FORCE_SIMPLICIAL;
            let ord = match chol.perm() {
                Some(pm) => SymmetricOrdering::Custom(pm),
                None => SymmetricOrdering::Identity,
            };
            factorize_symbolic_cholesky(sym.as_ref(), Side::Lower, ord, prm).map_err(|e| format!("{e:?}"))?
        };
        let sscratch = StackReq::any_of(&[schol.factorize_numeric_llt_scratch::<f64>(Par::Seq, Default::default()), schol.solve_in_place_scratch::<f64>(1, Par::Seq)]);
        Ok(Sys { m, offs, loc_ptr, loc, term_ptr, terms, pos_ptr, pos, pos_diag, sym, chol, scratch, schol, sscratch })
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

/// H^-1 on H's own pattern (values aligned with sys.sym), by Takahashi's recursion on a
/// simplicial factor P H P' = L L' (Takahashi, Fagan & Chen, 1973; Erisman & Tinney, 1975)
fn selected_inverse(sys: &Sys, hval: &[f64], buf: &mut MemBuffer) -> Result<Vec<f64>, String> {
    let m = sys.m;
    let mut lval = vec![0.0; sys.schol.len_val()];
    let qm = SparseColMatRef::new(sys.sym.as_ref(), hval);
    sys.schol
        .factorize_numeric_llt(&mut lval, qm, Side::Lower, Default::default(), Par::Seq, MemStack::new(buf), Default::default())
        .map_err(|_| "the random effects' posterior is not concave at its mode".to_string())?;
    let sc = match sys.schol.raw() {
        SymbolicCholeskyRaw::Simplicial(sc) => sc,
        _ => return Err("internal: expected a simplicial factor".into()),
    };
    let lf = sc.factor();
    let (cp, ri) = (lf.col_ptr(), lf.row_idx());
    // Z on L's pattern (column j: rows ri[cp[j]..cp[j+1]], the diagonal first)
    let mut z = vec![0.0; lval.len()];
    let find = |z: &[f64], r: usize, c: usize| -> f64 {
        let (r, c) = if r >= c { (r, c) } else { (c, r) };
        let rows = &ri[cp[c]..cp[c + 1]];
        match rows.binary_search(&r) {
            Ok(k) => z[cp[c] + k],
            Err(_) => 0.0,
        }
    };
    for j in (0..m).rev() {
        let (b, e) = (cp[j], cp[j + 1]);
        let ljj = lval[b];
        for t in b + 1..e {
            let i = ri[t];
            let mut acc = 0.0;
            for u in b + 1..e {
                acc += lval[u] * find(&z, i, ri[u]);
            }
            z[t] = -acc / ljj;
        }
        let mut acc = 0.0;
        for u in b + 1..e {
            acc += lval[u] * z[u];
        }
        z[b] = 1.0 / (ljj * ljj) - acc / ljj;
    }
    // back to H's pattern in the original order
    let (fwd, inv) = match sys.schol.perm() {
        Some(pm) => {
            let (f, i) = pm.arrays();
            (f.to_vec(), i.to_vec())
        }
        None => ((0..m).collect(), (0..m).collect()),
    };
    let _ = fwd;
    let (hcp, hri) = (sys.sym.col_ptr(), sys.sym.row_idx());
    let mut out = vec![0.0; hval.len()];
    for c in 0..m {
        for t in hcp[c]..hcp[c + 1] {
            out[t] = find(&z, inv[hri[t]], inv[c]);
        }
    }
    Ok(out)
}

/// The Laplace approximation, its mode and its gradient in the outer parameters, analytic:
/// d/dtheta [f(v^, theta) - 1/2 log|H|] = df/dtheta - 1/2 tr(H^-1 dH/dtheta), with dH/dtheta through v^ by the implicit
/// function theorem (dv^/dtheta = H^-1 dg/dtheta), the observations' third derivatives in eta by central
/// differences of their second, and H^-1 only on H's pattern (the selected inverse); as TMB's
/// Laplace gradient (Kristensen et al., 2016), written out (Dec 21, 2026)
pub fn lgrad(d: &SData, sys: &Sys, par: &[f64], start: &[f64]) -> Result<(f64, Vec<f64>, Vec<f64>), String> {
    let r = inner(d, sys, par, start)?;
    let ll = r.f - 0.5 * r.logdet;
    let v = r.v;
    let (m, n, nch, nf) = (sys.m, d.y.len(), d.nch, d.nf);
    let np = par.len();
    let (aval, fe) = setup(d, sys, par);
    let mut g = vec![0.0; m];
    let mut hval = vec![0.0; sys.sym.row_idx().len()];
    joint(d, sys, &aval, &fe, &v, 2, &mut g, &mut hval);
    let mut buf = MemBuffer::new(StackReq::any_of(&[sys.sscratch, sys.scratch]));
    let zh = selected_inverse(sys, &hval, &mut buf)?;
    // each term's outer parameter
    let mut pbase = vec![0usize; d.classes.len()];
    let mut o = nf;
    for (k, &(q, _)) in d.classes.iter().enumerate() {
        pbase[k] = o;
        o += q * (q + 1) / 2;
    }
    let mut grad = vec![0.0; np];
    let mut rvec = vec![0.0; m];
    // per observation: eta, dll/deta, D = d2ll/deta2, the local A and Z, T3*M (G)
    let mut ch = vec![0.0; nch];
    let mut dch = vec![0.0; nch];
    let mut ddch = vec![0.0; nch * nch];
    let mut dtmp = vec![0.0; nch];
    let mut ddp = vec![0.0; nch * nch];
    let mut ddm = vec![0.0; nch * nch];
    let mut stash: Vec<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> = Vec::with_capacity(n); // (dch, D, G, AZ)
    for i in 0..n {
        let w = d.w1[i];
        let cols = &sys.loc[sys.loc_ptr[i]..sys.loc_ptr[i + 1]];
        let nl = cols.len();
        if w == 0.0 {
            stash.push((vec![], vec![], vec![], vec![]));
            continue;
        }
        let mut a_loc = vec![0.0; nch * nl];
        for k in 0..nch {
            let rr = i * nch + k;
            for t in sys.term_ptr[rr]..sys.term_ptr[rr + 1] {
                a_loc[k * nl + sys.terms[t].lc] += aval[t];
            }
            ch[k] = fe[rr] + (0..nl).map(|c| a_loc[k * nl + c] * v[cols[c]]).sum::<f64>();
        }
        dch.iter_mut().for_each(|x| *x = 0.0);
        ddch.iter_mut().for_each(|x| *x = 0.0);
        chan::obs_ll(&d.fam, d.y[i], d.nt[i], d.kind[i], &ch, &mut dch, &mut ddch);
        // Z on the local columns
        let pos = &sys.pos[sys.pos_ptr[i]..sys.pos_ptr[i + 1]];
        let mut zl = vec![0.0; nl * nl];
        let mut t = 0;
        for a in 0..nl {
            for b in 0..=a {
                zl[a + b * nl] = zh[pos[t]];
                zl[b + a * nl] = zh[pos[t]];
                t += 1;
            }
        }
        // AZ (nch x nl) and M = A Z A' (nch x nch)
        let mut az = vec![0.0; nch * nl];
        for k in 0..nch {
            for c in 0..nl {
                az[k * nl + c] = (0..nl).map(|b| a_loc[k * nl + b] * zl[b + c * nl]).sum();
            }
        }
        let mut mm = vec![0.0; nch * nch];
        for k1 in 0..nch {
            for k2 in 0..nch {
                mm[k1 + k2 * nch] = (0..nl).map(|c| az[k1 * nl + c] * a_loc[k2 * nl + c]).sum();
            }
        }
        // G_c = sum_ab dD_ab/deta_c M_ab, by central differences of D
        let mut gg = vec![0.0; nch];
        for c in 0..nch {
            let h = 1e-4 * (1.0 + ch[c].abs());
            let mut chp = ch.clone();
            chp[c] += h;
            ddp.iter_mut().for_each(|x| *x = 0.0);
            chan::obs_ll(&d.fam, d.y[i], d.nt[i], d.kind[i], &chp, &mut dtmp, &mut ddp);
            chp[c] = ch[c] - h;
            ddm.iter_mut().for_each(|x| *x = 0.0);
            chan::obs_ll(&d.fam, d.y[i], d.nt[i], d.kind[i], &chp, &mut dtmp, &mut ddm);
            gg[c] = (0..nch * nch).map(|k| (ddp[k] - ddm[k]) / (2.0 * h) * mm[k]).sum();
        }
        for c in 0..nl {
            rvec[cols[c]] += w * (0..nch).map(|k| a_loc[k * nl + c] * gg[k]).sum::<f64>();
        }
        stash.push((dch.clone(), ddch.clone(), gg, az));
    }
    // s = H^-1 r
    let mut lval = vec![0.0; sys.chol.len_val()];
    let qm = SparseColMatRef::new(sys.sym.as_ref(), &hval);
    sys.chol
        .factorize_numeric_llt(&mut lval, qm, Side::Lower, Default::default(), Par::Seq, MemStack::new(&mut buf), Default::default())
        .map_err(|_| "the random effects' posterior is not concave at its mode".to_string())?;
    let mut sv = rvec;
    LltRef::new(&sys.chol, &lval).solve_in_place_with_conj(Conj::No, MatMut::from_column_major_slice_mut(&mut sv, m, 1), Par::Seq, MemStack::new(&mut buf));
    // the gradient, observation by observation
    let mut deta = vec![0.0; nch];
    for i in 0..n {
        let w = d.w1[i];
        if w == 0.0 {
            continue;
        }
        let (dch, dd, gg, az) = &stash[i];
        let cols = &sys.loc[sys.loc_ptr[i]..sys.loc_ptr[i + 1]];
        let nl = cols.len();
        let mut a_loc = vec![0.0; nch * nl];
        for k in 0..nch {
            let rr = i * nch + k;
            for t in sys.term_ptr[rr]..sys.term_ptr[rr + 1] {
                a_loc[k * nl + sys.terms[t].lc] += aval[t];
            }
        }
        // A s (local)
        let as_: Vec<f64> = (0..nch).map(|k| (0..nl).map(|c| a_loc[k * nl + c] * sv[cols[c]]).sum()).collect();
        // D A s
        let das: Vec<f64> = (0..nch).map(|k1| (0..nch).map(|k2| dd[k1 + k2 * nch] * as_[k2]).sum()).collect();
        // the fixed effects: deta = jf rows, dA = 0
        for f in 0..nf {
            let mut tot = 0.0;
            for k in 0..nch {
                let x = d.jf[(i * nch + k) * nf + f];
                if x != 0.0 {
                    tot += x * (dch[k] + 0.5 * gg[k] + 0.5 * das[k]);
                }
            }
            grad[f] += w * tot;
        }
        // the Cholesky factors: each term t of channel row k is z L_(class,lidx) in column lc
        for k in 0..nch {
            let rr = i * nch + k;
            for t in sys.term_ptr[rr]..sys.term_ptr[rr + 1] {
                let tm = &sys.terms[t];
                let pk = pbase[tm.class] + tm.lidx;
                let vz = tm.z * v[cols[tm.lc]];
                deta.iter_mut().for_each(|x| *x = 0.0);
                deta[k] = vz;
                // df, the deta part of the trace, and s' dg (through deta and through dA)
                let mut tot = vz * (dch[k] + 0.5 * gg[k] + 0.5 * das[k]);
                // 1/2 * 2 tr(D A Z dA') with dA = z e_k e_lc': sum_k1 D[k,k1] (A Z)[k1, lc] z
                tot += tm.z * (0..nch).map(|k1| dd[k + k1 * nch] * az[k1 * nl + tm.lc]).sum::<f64>();
                // 1/2 s' dA' dll: dA s = z s_lc in channel k
                tot += 0.5 * tm.z * sv[cols[tm.lc]] * dch[k];
                grad[pk] += w * tot;
            }
        }
    }
    let _ = deta;
    Ok((ll, v, grad))
}

fn num_step(x: f64) -> f64 {
    1e-4 * x.abs().max(1.0)
}

/// Fit by Newton-Raphson with the analytic gradient (`lgrad()`). `diag[k]`: class k's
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
    // the gradient analytic (lgrad), the Hessian by central differences of it (steps h);
    // until Dec 21, 2026 both came from differences of the approximation itself, nfree^2 + 2
    // nfree Laplace evaluations an iteration in place of 2 nfree + 1 gradients
    let grad_at = |p: &[f64], st: &[f64]| -> Result<(Vec<f64>, Vec<f64>), String> {
        let (_, vn, g) = lgrad(d, &sys, p, st)?;
        Ok((idx.iter().map(|&k| g[k]).collect(), vn))
    };
    let hess_at = |p: &[f64], st: &[f64]| -> Result<Vec<f64>, String> {
        let mut hm = vec![0.0; nfree * nfree];
        for (a, &k) in idx.iter().enumerate() {
            let h = num_step(p[k]);
            let mut x = p.to_vec();
            x[k] += h;
            let (gp, _) = grad_at(&x, st)?;
            x[k] = p[k] - h;
            let (gm, _) = grad_at(&x, st)?;
            for b in 0..nfree {
                hm[b + a * nfree] = (gp[b] - gm[b]) / (2.0 * h);
            }
        }
        for a in 0..nfree {
            for b in 0..a {
                let m2 = 0.5 * (hm[a + b * nfree] + hm[b + a * nfree]);
                hm[a + b * nfree] = m2;
                hm[b + a * nfree] = m2;
            }
        }
        Ok(hm)
    };
    let mut it = 0;
    let mut converged = false;
    let mut mg = f64::INFINITY;
    // Newton steps on the finite-difference Hessian, refreshed every few iterations and
    // updated by BFGS from the exact gradients in between; stopping is decided on a fresh one
    let mut amat: Option<Vec<f64>> = None;
    let mut since = 0;
    let mut prev: Option<(Vec<f64>, Vec<f64>)> = None;
    while it < maxit {
        it += 1;
        let (g, vn) = grad_at(&par, &v0)?;
        v0 = vn;
        mg = g.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if mg < 1e-6 {
            converged = true;
            break;
        }
        let fresh = amat.is_none() || since >= 4;
        if fresh {
            let hm = hess_at(&par, &v0)?;
            let mut a: Vec<f64> = hm.iter().map(|x| -x).collect();
            let me = chan::min_eigen(&a, nfree);
            let scale = (0..nfree).map(|k| a[k + k * nfree].abs()).fold(1e-8, f64::max);
            if !(me > 1e-10 * scale) {
                for k in 0..nfree {
                    a[k + k * nfree] += -me + 1e-6 * scale;
                }
            }
            amat = Some(a);
            since = 0;
        } else if let (Some(a), Some((p0, g0))) = (amat.as_mut(), prev.as_ref()) {
            let sv: Vec<f64> = idx.iter().map(|&k| par[k] - p0[k]).collect();
            let yv: Vec<f64> = (0..nfree).map(|r| g0[r] - g[r]).collect();
            let sy = dot(&sv, &yv);
            let asv: Vec<f64> = (0..nfree).map(|r| (0..nfree).map(|c| a[r + c * nfree] * sv[c]).sum()).collect();
            let sas = dot(&sv, &asv);
            if sas > 0.0 && sy > 1e-10 * sas {
                for c in 0..nfree {
                    for r in 0..nfree {
                        a[r + c * nfree] += yv[r] * yv[c] / sy - asv[r] * asv[c] / sas;
                    }
                }
            }
            since += 1;
        }
        let mut dir = match chan::solve_sym(amat.as_ref().unwrap(), nfree, &g) {
            Some(x) => x,
            None if !fresh => {
                amat = None;
                continue;
            }
            None => return Err("the information matrix is singular".into()),
        };
        // no step longer than 1 in any parameter (log scale and Cholesky factors): far from
        // the maximum a Newton step can be wild, and each halving back then costs a slow
        // inner fit at a hopeless point (Dec 21, 2026: 78 s to 9 s on a three-level
        // multinomial model, same estimates)
        let big = dir.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if big > 1.0 {
            dir.iter_mut().for_each(|x| *x /= big);
        }
        let mut t = 1.0;
        let mut accepted = false;
        let old = cur;
        let pold = par.clone();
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
            if !fresh {
                amat = None;
                prev = None;
                continue;
            }
            converged = accepted || mg < 1e-3;
            break;
        }
        prev = Some((pold, g));
        if t < 1.0 {
            amat = None;
        }
    }
    // the sampling variances: minus the inverse Hessian, carried from the Cholesky factors to
    // the covariance matrices' elements (the delta method)
    let (g, vn) = grad_at(&par, &v0)?;
    v0 = vn;
    mg = mg.min(g.iter().map(|x| x.abs()).fold(0.0, f64::max));
    let hm = hess_at(&par, &v0)?;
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
    // each factor with a non-negative diagonal: a column with a negative one, and its units'
    // v, change sign (u, T and the fit are unchanged; the sampler takes the diagonal's log)
    let mut par = par;
    let mut v0 = v0;
    let mut vcov_par = vcov_par;
    let mut o = nf;
    for (cl, &(q, j)) in d.classes.iter().enumerate() {
        let pairs = chan::vech_pairs(q);
        for b in 0..q {
            let kd = o + pairs.iter().position(|&p| p == (b, b)).unwrap();
            if par[kd] < 0.0 {
                let flip: Vec<usize> = pairs.iter().enumerate().filter(|(_, &(_, c))| c == b).map(|(t, _)| o + t).collect();
                for &k in &flip {
                    par[k] = -par[k];
                }
                if let Some(vp) = vcov_par.as_mut() {
                    for &k in &flip {
                        for c in 0..np {
                            vp[k + c * np] = -vp[k + c * np];
                            vp[c + k * np] = -vp[c + k * np];
                        }
                    }
                }
                for jj in 0..j {
                    v0[sys.offs[cl] + jj * q + b] = -v0[sys.offs[cl] + jj * q + b];
                }
            }
        }
        o += pairs.len();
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

// ------------------------------------------------------------------ SparseNUTS

/// A source of uniform and standard normal draws: R's own generator in hlmsteps (rng.rs's
/// RngScope) and its port in the app's engine (hlmcore::rrand), so that a seed gives the same
/// chains in both.
pub trait SRng {
    fn unif(&mut self) -> f64;
    fn norm(&mut self) -> f64;
}

/// The sampler's settings (hlmsteps' `snuts()`)
pub struct SnutsSettings {
    pub chains: usize,
    pub iter: usize,
    pub warmup: usize,
    pub sd_fixed: f64,
    pub adapt_delta: f64,
    pub max_treedepth: usize,
}

/// The draws (kept iterations x parameters x chains, the parameters being the fixed parameters
/// and each class's vech T) and the sampler's diagnostics
pub struct SnutsOut {
    pub draws: Vec<f64>,
    pub npar: usize,
    pub keep: usize,
    pub stepsize: Vec<f64>,
    pub divergent: usize,
    pub treedepth: Vec<usize>,
    pub accept: Vec<f64>,
    pub leapfrog: usize,
    pub dim: usize,
    /// a standard deviation was at zero at the Laplace estimates
    pub boundary: bool,
}

/// A sparse symmetric positive definite matrix's simplicial Cholesky factor with a
/// fill-reducing permutation: A = P' L L' P, (P x)_i = x[fwd[i]]
struct SpChol {
    n: usize,
    fwd: Vec<usize>,
    lp: Vec<usize>,
    li: Vec<usize>,
    lx: Vec<f64>,
}

impl SpChol {
    /// from A's lower triangle by columns: (row, value) with row >= column
    fn new(n: usize, cols: &[Vec<(usize, f64)>]) -> Result<SpChol, String> {
        let mut col_ptr = vec![0usize; n + 1];
        let mut row_idx = Vec::new();
        let mut vals = Vec::new();
        for (c, col) in cols.iter().enumerate() {
            let mut e = col.clone();
            e.sort_by_key(|x| x.0);
            for (r, v) in e {
                row_idx.push(r);
                vals.push(v);
            }
            col_ptr[c + 1] = row_idx.len();
        }
        let sym = SymbolicSparseColMat::new_checked(n, n, col_ptr, None, row_idx);
        let params = CholeskySymbolicParams { supernodal_flop_ratio_threshold: faer::sparse::linalg::SupernodalThreshold::FORCE_SIMPLICIAL, ..Default::default() };
        let chol = factorize_symbolic_cholesky(sym.as_ref(), Side::Lower, SymmetricOrdering::Amd, params).map_err(|e| format!("{e:?}"))?;
        let mut lval = vec![0.0; chol.len_val()];
        let mut buf = MemBuffer::new(chol.factorize_numeric_llt_scratch::<f64>(Par::Seq, Default::default()));
        chol.factorize_numeric_llt(&mut lval, SparseColMatRef::new(sym.as_ref(), &vals), Side::Lower, Default::default(), Par::Seq, MemStack::new(&mut buf), Default::default())
            .map_err(|_| "the joint precision at the Laplace estimates is not positive definite".to_string())?;
        let fwd = match chol.perm() {
            Some(p) => p.arrays().0.to_vec(),
            None => (0..n).collect(),
        };
        let SymbolicCholeskyRaw::Simplicial(sc) = chol.raw() else { return Err("the factor isn't simplicial".into()) };
        let f = sc.factor();
        if (0..n).any(|j| f.row_idx()[f.col_ptr()[j]] != j) {
            return Err("unexpected sparse factor layout".into());
        }
        Ok(SpChol { n, fwd, lp: f.col_ptr().to_vec(), li: f.row_idx().to_vec(), lx: lval })
    }

    /// L' y = z, y returned
    fn lt_solve(&self, z: &[f64]) -> Vec<f64> {
        let mut x = z.to_vec();
        for j in (0..self.n).rev() {
            let (a, b) = (self.lp[j], self.lp[j + 1]);
            let mut s = x[j];
            for t in a + 1..b {
                s -= self.lx[t] * x[self.li[t]];
            }
            x[j] = s / self.lx[a];
        }
        x
    }

    /// L y = z, y returned
    fn l_solve(&self, z: &[f64]) -> Vec<f64> {
        let mut x = z.to_vec();
        for j in 0..self.n {
            let (a, b) = (self.lp[j], self.lp[j + 1]);
            x[j] /= self.lx[a];
            let xj = x[j];
            for t in a + 1..b {
                x[self.li[t]] -= self.lx[t] * xj;
            }
        }
        x
    }

    /// P' y
    fn pt(&self, y: &[f64]) -> Vec<f64> {
        let mut x = vec![0.0; self.n];
        for i in 0..self.n {
            x[self.fwd[i]] = y[i];
        }
        x
    }

    /// P g
    fn p(&self, g: &[f64]) -> Vec<f64> {
        (0..self.n).map(|i| g[self.fwd[i]]).collect()
    }
}

fn logaddexp(a: f64, b: f64) -> f64 {
    if a > b {
        a + (b - a).exp().ln_1p()
    } else {
        b + (a - b).exp().ln_1p()
    }
}

struct Tree {
    zm: Vec<f64>,
    pm: Vec<f64>,
    gm: Vec<f64>,
    zp: Vec<f64>,
    pp: Vec<f64>,
    gp: Vec<f64>,
    zs: Vec<f64>,
    lps: f64,
    gs: Vec<f64>,
    lsw: f64,
    rho: Vec<f64>,
    ok: bool,
    div: bool,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Samples the posterior by NUTS on the parameters preconditioned with the joint precision Q
/// of (v, the fixed parameters, the factors with log diagonal) at the sparse Laplace estimates
/// `par`, `v` (`vcov_par` the Laplace approximation's inverse information in `par`), as
/// SparseNUTS does (Monnahan, Kristensen, Thorson & Carpenter, 2026): q' = L'P(q - q_hat) with
/// Q = P'LL'P, a unit metric, the step size by dual averaging, chains from N(q_hat, Q^-1).
/// hlmsteps' `snuts()` is its R twin, drawing in the same order.
pub fn snuts<R: SRng>(d: &SData, sys: &Sys, par: &[f64], v: &[f64], vcov_par: &[f64], s: &SnutsSettings, rng: &mut R) -> Result<SnutsOut, String> {
    let m = sys.m;
    let nf = d.nf;
    let np = par.len();
    let dim = m + np;
    let sdf = s.sd_fixed;
    // the sampled parameters at the estimates: the factors' diagonal on the log scale. A standard
    // deviation at zero (the estimates on the boundary) has no log: the sampler centers it at
    // 0.1 / (the RMS of its effect's z) instead, with unit precision on the log scale, apart from
    // the other parameters (as are that class's off-diagonal factors without a variance)
    let mut offs = vec![0usize];
    for &(q, j) in &d.classes {
        offs.push(offs.last().unwrap() + q * j);
    }
    let mut zss: Vec<Vec<(f64, f64)>> = d.classes.iter().map(|&(q, _)| vec![(0.0, 0.0); q]).collect();
    for t in 0..d.zi.len() {
        if d.zx[t] != 0.0 {
            let (k, _, a) = class_of(&d.classes, &offs, d.zi[t]);
            zss[k][a].0 += d.zx[t] * d.zx[t];
            zss[k][a].1 += 1.0;
        }
    }
    let mut sx = par.to_vec();
    let mut pr0 = par.to_vec();
    let mut jd = vec![1.0; np];
    let mut loose = vec![false; np];
    let mut o = nf;
    for (k, &(q, _)) in d.classes.iter().enumerate() {
        let pr = chan::vech_pairs(q);
        let mut bnd = false;
        for (a, &(r, c)) in pr.iter().enumerate() {
            if r == c {
                if par[o + a] <= 1e-8 {
                    let (ss, n) = zss[k][r];
                    let sd0 = if n > 0.0 { 0.1 / (ss / n).sqrt() } else { 0.1 };
                    sx[o + a] = sd0.ln();
                    pr0[o + a] = sd0;
                    loose[o + a] = true;
                    bnd = true;
                } else {
                    sx[o + a] = par[o + a].ln();
                    jd[o + a] = par[o + a];
                }
            }
        }
        if bnd {
            for (a, &(r, c)) in pr.iter().enumerate() {
                if r != c && vcov_par[(o + a) * (np + 1)] <= 0.0 {
                    loose[o + a] = true;
                }
            }
        }
        o += pr.len();
    }
    let par = &pr0[..];
    let mut x0 = v.to_vec();
    x0.extend_from_slice(&sx);
    // H_vv at the estimates
    let (aval, fe) = setup(d, sys, par);
    let mut gtmp = vec![0.0; m];
    let mut hval = vec![0.0; sys.sym.row_idx().len()];
    joint(d, sys, &aval, &fe, v, 2, &mut gtmp, &mut hval);
    // H_v,theta by central differences of the analytic gradient
    let lpf = |x: &[f64], g: &mut [f64]| logpost(d, sys, x, sdf, g);
    let mut hvt = vec![0.0; m * np];
    let (mut gp_, mut gm_) = (vec![0.0; dim], vec![0.0; dim]);
    for k in 0..np {
        let h = 1e-5 * x0[m + k].abs().max(1.0);
        let mut xp = x0.clone();
        xp[m + k] += h;
        let mut xm = x0.clone();
        xm[m + k] -= h;
        lpf(&xp, &mut gp_);
        lpf(&xm, &mut gm_);
        for r in 0..m {
            hvt[r + k * m] = -(gp_[r] - gm_[r]) / (2.0 * h);
        }
    }
    for k in 0..np {
        if loose[k] {
            hvt[k * m..(k + 1) * m].iter_mut().for_each(|x| *x = 0.0);
        }
    }
    // H_vv^-1 H_v,theta with H_vv's sparse factor
    let mut lval = vec![0.0; sys.chol.len_val()];
    let mut buf = MemBuffer::new(sys.scratch);
    sys.chol
        .factorize_numeric_llt(&mut lval, SparseColMatRef::new(sys.sym.as_ref(), &hval), Side::Lower, Default::default(), Par::Seq, MemStack::new(&mut buf), Default::default())
        .map_err(|_| "the random effects' posterior is not concave at the Laplace estimates".to_string())?;
    let mut sol = hvt.clone();
    for k in 0..np {
        LltRef::new(&sys.chol, &lval).solve_in_place_with_conj(Conj::No, MatMut::from_column_major_slice_mut(&mut sol[k * m..(k + 1) * m], m, 1), Par::Seq, MemStack::new(&mut buf));
    }
    // H_theta = H_theta,v H_vv^-1 H_v,theta + J' (the Laplace information) J
    let free: Vec<usize> = (0..np).filter(|&k| !loose[k] && vcov_par[k + k * np] > 0.0).collect();
    let nfr = free.len();
    let mut vf = vec![0.0; nfr * nfr];
    for (c, &kc) in free.iter().enumerate() {
        for (r, &kr) in free.iter().enumerate() {
            vf[r + c * nfr] = vcov_par[kr + kc * np];
        }
    }
    let info = if nfr > 0 { chan::inv_sym(&vf, nfr).ok_or("the Laplace approximation's information is singular")? } else { vec![] };
    let mut htt = vec![0.0; np * np];
    for b in 0..np {
        for a in 0..np {
            htt[a + b * np] = (0..m).map(|r| hvt[r + a * m] * sol[r + b * m]).sum::<f64>();
        }
    }
    for (c, &kc) in free.iter().enumerate() {
        for (r, &kr) in free.iter().enumerate() {
            htt[kr + kc * np] += jd[kr] * info[r + c * nfr] * jd[kc];
        }
    }
    let fixed0: Vec<usize> = (0..np).filter(|k| !free.contains(k) && !loose[*k]).collect();
    for k in 0..np {
        if !free.contains(&k) {
            htt[k + k * np] = 1.0;
        }
    }
    // Q's lower triangle by columns
    let mut cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); dim];
    let rows = sys.sym.row_idx();
    let cp = sys.sym.col_ptr();
    for c in 0..m {
        for t in cp[c]..cp[c + 1] {
            cols[c].push((rows[t], hval[t]));
        }
        for k in 0..np {
            let x = hvt[c + k * m];
            if x != 0.0 {
                cols[c].push((m + k, x));
            }
        }
    }
    for b in 0..np {
        for a in b..np {
            cols[m + b].push((m + a, 0.5 * (htt[a + b * np] + htt[b + a * np])));
        }
    }
    let ch = SpChol::new(dim, &cols)?;
    let to_q = |z: &[f64]| -> Vec<f64> {
        let y = ch.pt(&ch.lt_solve(z));
        (0..dim).map(|i| x0[i] + y[i]).collect()
    };
    let fz = |z: &[f64]| -> (f64, Vec<f64>) {
        let q = to_q(z);
        let mut g = vec![0.0; dim];
        let lp = lpf(&q, &mut g);
        for &k in &fixed0 {
            g[m + k] = 0.0;
        }
        (lp, ch.l_solve(&ch.p(&g)))
    };
    // the parameters reported: the fixed parameters and each class's vech T
    let out_par = |x: &[f64]| -> Vec<f64> {
        let sp = &x[m..];
        let mut out = sp[..nf].to_vec();
        let mut o = nf;
        for &(q, _) in &d.classes {
            let pr = chan::vech_pairs(q);
            let mut l = vec![0.0; q * q];
            for (a, &(r, c)) in pr.iter().enumerate() {
                l[r + c * q] = if r == c { sp[o + a].exp() } else { sp[o + a] };
            }
            for &(r, c) in &pr {
                out.push((0..q).map(|k| l[r + k * q] * l[c + k * q]).sum());
            }
            o += pr.len();
        }
        out
    };
    let npar = out_par(&x0).len();
    let keep = s.iter - s.warmup;
    let mut out = SnutsOut { draws: vec![f64::NAN; keep * npar * s.chains], npar, keep, stepsize: vec![0.0; s.chains], divergent: 0, treedepth: Vec::new(), accept: Vec::new(), leapfrog: 0, dim, boundary: loose.iter().any(|&b| b) };
    let lf = |z: &[f64], p: &[f64], g: &[f64], e: f64| -> (Vec<f64>, Vec<f64>, Vec<f64>, f64) {
        let ph: Vec<f64> = (0..dim).map(|i| p[i] + e / 2.0 * g[i]).collect();
        let zn: Vec<f64> = (0..dim).map(|i| z[i] + e * ph[i]).collect();
        let (lp, gn) = fz(&zn);
        let pn: Vec<f64> = (0..dim).map(|i| ph[i] + e / 2.0 * gn[i]).collect();
        (zn, pn, gn, lp)
    };
    let kin = |p: &[f64]| 0.5 * dot(p, p);
    for c_ in 0..s.chains {
        let mut z: Vec<f64> = (0..dim).map(|_| rng.norm()).collect();
        let (mut cur_lp, mut cur_g) = fz(&z);
        let mut tries = 0;
        while !cur_lp.is_finite() && tries < 100 {
            z = (0..dim).map(|_| rng.norm() * 0.5).collect();
            (cur_lp, cur_g) = fz(&z);
            tries += 1;
        }
        if !cur_lp.is_finite() {
            return Err("no finite starting point found".into());
        }
        let mut eps = 1.0f64;
        // step size: Stan's heuristic (double or halve until the acceptance of one step crosses 0.5)
        let p0: Vec<f64> = (0..dim).map(|_| rng.norm()).collect();
        let (_, sp1, _, slp) = lf(&z, &p0, &cur_g, eps);
        let mut dh = slp - kin(&sp1) - (cur_lp - kin(&p0));
        let good = |dh: f64| dh.is_finite() && dh > 0.8f64.ln();
        let dirn: f64 = if good(dh) { 1.0 } else { -1.0 };
        for _ in 0..50 {
            eps *= 2f64.powf(dirn);
            let (_, sp1, _, slp) = lf(&z, &p0, &cur_g, eps);
            dh = slp - kin(&sp1) - (cur_lp - kin(&p0));
            if dirn == 1.0 && !good(dh) {
                break;
            }
            if dirn == -1.0 && good(dh) {
                break;
            }
        }
        let mu = (10.0 * eps).ln();
        let (mut hbar, mut leps_bar) = (0.0, 0.0);
        let (gamma, t0, kappa) = (0.05, 10.0, 0.75);
        for it in 1..=s.iter {
            let p0: Vec<f64> = (0..dim).map(|_| rng.norm()).collect();
            let h0 = cur_lp - kin(&p0);
            let (mut zm, mut zp) = (z.clone(), z.clone());
            let (mut pm, mut pp) = (p0.clone(), p0.clone());
            let (mut gm, mut gp) = (cur_g.clone(), cur_g.clone());
            let (mut zs, mut lps, mut gs) = (z.clone(), cur_lp, cur_g.clone());
            let mut lsw = 0.0;
            let mut rho = p0.clone();
            let mut depth = 0;
            let mut div = false;
            let mut acc_sum = 0.0;
            let mut nleap = 0usize;
            // the recursive tree (Hoffman & Gelman, 2014; Betancourt, 2017's multinomial sampling)
            fn build<R: SRng>(z: &[f64], p: &[f64], g: &[f64], dir: f64, depth: usize, eps: f64, h0: f64, lf: &dyn Fn(&[f64], &[f64], &[f64], f64) -> (Vec<f64>, Vec<f64>, Vec<f64>, f64), nleap: &mut usize, acc_sum: &mut f64, rng: &mut R) -> Tree {
                if depth == 0 {
                    let (zn, pn, gn, lp) = lf(z, p, g, dir * eps);
                    let mut h = lp - 0.5 * dot(&pn, &pn);
                    *nleap += 1;
                    if !h.is_finite() {
                        h = f64::NEG_INFINITY;
                    }
                    *acc_sum += if h.is_finite() { (h - h0).exp().min(1.0) } else { 0.0 };
                    let ok = h.is_finite() && (h0 - h) < 1000.0;
                    return Tree { zm: zn.clone(), pm: pn.clone(), gm: gn.clone(), zp: zn.clone(), pp: pn.clone(), gp: gn.clone(), zs: zn, lps: lp, gs: gn, lsw: h - h0, rho: pn, ok, div: !ok };
                }
                let a = build(z, p, g, dir, depth - 1, eps, h0, lf, nleap, acc_sum, rng);
                if !a.ok {
                    return a;
                }
                let b = if dir == 1.0 { build(&a.zp, &a.pp, &a.gp, dir, depth - 1, eps, h0, lf, nleap, acc_sum, rng) } else { build(&a.zm, &a.pm, &a.gm, dir, depth - 1, eps, h0, lf, nleap, acc_sum, rng) };
                if !b.ok {
                    return b;
                }
                let mut out = a;
                if dir == 1.0 {
                    out.zp = b.zp;
                    out.pp = b.pp;
                    out.gp = b.gp;
                } else {
                    out.zm = b.zm;
                    out.pm = b.pm;
                    out.gm = b.gm;
                }
                let lt = logaddexp(out.lsw, b.lsw);
                if rng.unif().ln() < b.lsw - lt {
                    out.zs = b.zs;
                    out.lps = b.lps;
                    out.gs = b.gs;
                }
                out.lsw = lt;
                for i in 0..out.rho.len() {
                    out.rho[i] += b.rho[i];
                }
                out.ok = dot(&out.pp, &out.rho) > 0.0 && dot(&out.pm, &out.rho) > 0.0;
                out
            }
            while depth < s.max_treedepth {
                let dir = if rng.unif() < 0.5 { -1.0 } else { 1.0 };
                let t = if dir == 1.0 { build(&zp, &pp, &gp, 1.0, depth, eps, h0, &lf, &mut nleap, &mut acc_sum, rng) } else { build(&zm, &pm, &gm, -1.0, depth, eps, h0, &lf, &mut nleap, &mut acc_sum, rng) };
                if dir == 1.0 {
                    zp = t.zp.clone();
                    pp = t.pp.clone();
                    gp = t.gp.clone();
                } else {
                    zm = t.zm.clone();
                    pm = t.pm.clone();
                    gm = t.gm.clone();
                }
                if !t.ok {
                    div = t.div;
                    break;
                }
                if rng.unif().ln() < t.lsw - lsw {
                    zs = t.zs.clone();
                    lps = t.lps;
                    gs = t.gs.clone();
                }
                lsw = logaddexp(lsw, t.lsw);
                for i in 0..dim {
                    rho[i] += t.rho[i];
                }
                depth += 1;
                if !(dot(&pp, &rho) > 0.0 && dot(&pm, &rho) > 0.0) {
                    break;
                }
            }
            z = zs;
            cur_lp = lps;
            cur_g = gs;
            let acc = acc_sum / (nleap.max(1) as f64);
            if it <= s.warmup {
                // dual averaging (Hoffman & Gelman, 2014, Algorithm 6)
                let w = 1.0 / (it as f64 + t0);
                hbar = (1.0 - w) * hbar + w * (s.adapt_delta - acc);
                let leps = mu - (it as f64).sqrt() / gamma * hbar;
                eps = leps.exp();
                let wb = (it as f64).powf(-kappa);
                leps_bar = wb * leps + (1.0 - wb) * leps_bar;
                if it == s.warmup {
                    eps = leps_bar.exp();
                }
            } else {
                let row = it - s.warmup - 1;
                let vals = out_par(&to_q(&z));
                for (k, x) in vals.into_iter().enumerate() {
                    out.draws[row + k * keep + c_ * keep * npar] = x;
                }
                out.divergent += div as usize;
                out.treedepth.push(depth);
                out.accept.push(acc);
                out.leapfrog += nleap;
            }
        }
        out.stepsize[c_] = eps;
    }
    Ok(out)
}
