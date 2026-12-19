// The Gibbs sampler's joint draw of all fixed and random effects (R/bayes.R,
// .run_gibbs): theta | rest ~ N(Q^-1 b, Q^-1) with Q = C' W C + P, where C = [X, S2, S3]
// is the sparse design (fixed effects, then level-2 and level-3 random effects),
// W = diag(omega) (Polya-Gamma weights, logit models) or I / sigma^2 (linear models),
// and P the prior precision: diag(1 / gamma_sd^2), kron(T2^-1, I_J), kron(T3^-1, I_K).
//
// The sparsity pattern of Q is fixed, so it is found, ordered (AMD) and factorized
// symbolically once, by faer's sparse Cholesky; each iteration only assembles the
// values and refactorizes numerically, into a buffer the workspace owns. The draw uses
// the factor itself: with P Q P' = L L' (P the fill-reducing permutation),
// theta = mu + P' L^-T z, z standard normal, mu = Q^-1 C' W r, which has covariance
// Q^-1 and needs dim(theta) normal draws. (Before Nov 19 the draw was by perturbation,
// Papandreou & Yuille, 2010: theta = Q^-1 (C' W r + C' W^1/2 z1 + P^1/2 z2), which needs
// N + dim(theta) normal draws. Since Nov 22 the factor draw is used for supernodal
// factors too, through SupernodalLltRef::l_transpose_solve_with_conj; the perturbation
// draw is kept only as a reference, selected by HLMSTEPS_GIBBS_PERTURB.) Owning the factor also gives
// log|Q| and x'Qx, which the Poisson sampler's Metropolis-Hastings step needs.

use crate::la::chol_lower;
use crate::rng::Rng;
use faer::dyn_stack::{MemBuffer, MemStack, StackReq};
use faer::sparse::linalg::cholesky::{factorize_symbolic_cholesky, supernodal, CholeskySymbolicParams, LltRef, SymbolicCholesky, SymbolicCholeskyRaw, SymmetricOrdering};
use faer::sparse::linalg::triangular_solve;
use faer::sparse::{SparseColMatRef, SymbolicSparseColMat};
use faer::{Conj, MatMut, Par, Side};

pub struct GibbsState {
    n: usize,                    // cases
    m: usize,                    // columns of C
    p: usize,
    q2: usize,
    j: usize,
    q3: usize,
    k: usize,
    prec: Vec<f64>,              // prior precisions of the fixed effects
    // C in compressed rows: the nonzeros of row i are col[row_ptr[i]..row_ptr[i + 1]], cval[..]
    row_ptr: Vec<usize>,
    col: Vec<usize>,
    cval: Vec<f64>,
    sym: SymbolicSparseColMat<usize>,
    chol: SymbolicCholesky<usize>,
    scratch: StackReq,
    // per case: (position in the values of Q's lower triangle, c_ia c_ib)
    contrib_ptr: Vec<usize>,
    contrib: Vec<(usize, f64)>,
    pos_fixed: Vec<usize>,
    pos_l2: Vec<usize>,          // for each unit j, (a >= b) in column-major lower order
    pos_l3: Vec<usize>,
    // further classifications of random effects (HCM3, HLMHCM: Nov 22), after level 3 in theta:
    // (offset, q, units), and their Q positions as for level 3; their inverse T's are in Workspace.tx
    extra: Vec<(usize, usize, usize)>,
    pos_x: Vec<Vec<usize>>,
}

fn lower_pairs(q: usize) -> Vec<(usize, usize)> {
    let mut v = Vec::new();
    for b in 0..q {
        for a in b..q {
            v.push((a, b));
        }
    }
    v
}

impl GibbsState {
    /// C given as triplets (0-based row and column indices, values)
    pub fn new(n: usize, m: usize, ci: &[i32], cj: &[i32], cx: &[f64], p: usize, q2: usize, j: usize, q3: usize, k: usize, prec: Vec<f64>) -> Result<Self, String> {
        Self::new_x(n, m, ci, cj, cx, p, q2, j, q3, k, &[], prec)
    }

    /// the same with further classifications (q, units) after level 3
    #[allow(clippy::too_many_arguments)]
    pub fn new_x(n: usize, m: usize, ci: &[i32], cj: &[i32], cx: &[f64], p: usize, q2: usize, j: usize, q3: usize, k: usize, xl: &[(usize, usize)], prec: Vec<f64>) -> Result<Self, String> {
        let mut extra = Vec::new();
        let mut off = p + q2 * j + q3 * k;
        for &(q, u) in xl {
            extra.push((off, q, u));
            off += q * u;
        }
        if m != off {
            return Err("the design's columns don't match p + q2 J + q3 K".into());
        }
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for t in 0..cx.len() {
            let (r, c) = (ci[t] as usize, cj[t] as usize);
            if r >= n || c >= m {
                return Err("a triplet is outside the design".into());
            }
            if cx[t] != 0.0 {
                rows[r].push((c, cx[t]));
            }
        }
        for r in rows.iter_mut() {
            r.sort_by_key(|e| e.0);
        }
        // the pattern of the lower triangle of Q
        let mut pairs: Vec<(usize, usize)> = Vec::new(); // (col, row), row >= col
        for r in &rows {
            for &(a, _) in r {
                for &(b, _) in r {
                    if a >= b {
                        pairs.push((b, a));
                    }
                }
            }
        }
        for i in 0..p {
            pairs.push((i, i));
        }
        let l2 = lower_pairs(q2);
        for u in 0..j {
            for &(a, b) in &l2 {
                pairs.push((p + b * j + u, p + a * j + u));
            }
        }
        let l3 = lower_pairs(q3);
        let o3 = p + q2 * j;
        for u in 0..k {
            for &(a, b) in &l3 {
                pairs.push((o3 + b * k + u, o3 + a * k + u));
            }
        }
        for &(ox, qx, ux) in &extra {
            for u in 0..ux {
                for &(a, b) in &lower_pairs(qx) {
                    pairs.push((ox + b * ux + u, ox + a * ux + u));
                }
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        let mut col_ptr = vec![0usize; m + 1];
        let mut row_idx = Vec::with_capacity(pairs.len());
        for &(c, r) in &pairs {
            col_ptr[c + 1] += 1;
            row_idx.push(r);
        }
        for c in 0..m {
            col_ptr[c + 1] += col_ptr[c];
        }
        let pos = |r: usize, c: usize| -> usize {
            let s = &row_idx[col_ptr[c]..col_ptr[c + 1]];
            col_ptr[c] + s.binary_search(&r).expect("pattern")
        };
        let mut contrib_ptr = vec![0usize; n + 1];
        let mut contrib = Vec::new();
        for (i, r) in rows.iter().enumerate() {
            for &(a, va) in r {
                for &(b, vb) in r {
                    if a >= b {
                        contrib.push((pos(a, b), va * vb));
                    }
                }
            }
            contrib_ptr[i + 1] = contrib.len();
        }
        let pos_fixed: Vec<usize> = (0..p).map(|i| pos(i, i)).collect();
        let mut pos_l2 = Vec::new();
        for u in 0..j {
            for &(a, b) in &l2 {
                pos_l2.push(pos(p + a * j + u, p + b * j + u));
            }
        }
        let mut pos_l3 = Vec::new();
        for u in 0..k {
            for &(a, b) in &l3 {
                pos_l3.push(pos(o3 + a * k + u, o3 + b * k + u));
            }
        }
        let pos_x: Vec<Vec<usize>> = extra.iter().map(|&(ox, qx, ux)| {
            let mut v = Vec::new();
            for u in 0..ux {
                for &(a, b) in &lower_pairs(qx) {
                    v.push(pos(ox + a * ux + u, ox + b * ux + u));
                }
            }
            v
        }).collect();
        let sym = SymbolicSparseColMat::new_checked(m, m, col_ptr, None, row_idx);
        // faer's AMD ordering (0.22) panicked on one crossed design in 1,600 calibration fits (an index out of
        // bounds inside amd::order; Nov 22). Then a static minimum-degree ordering is used instead: the columns
        // by their number of nonzeros in Q, fewest first, so the dense fixed-effect columns come last.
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
        let mut row_ptr = vec![0usize; n + 1];
        let (mut col, mut cval) = (Vec::new(), Vec::new());
        for (i, r) in rows.iter().enumerate() {
            for &(a, va) in r {
                col.push(a);
                cval.push(va);
            }
            row_ptr[i + 1] = col.len();
        }
        Ok(GibbsState { n, m, p, q2, j, q3, k, prec, row_ptr, col, cval, sym, chol, scratch, contrib_ptr, contrib, pos_fixed, pos_l2, pos_l3, extra, pos_x })
    }

    #[inline]
    pub fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let r = self.row_ptr[i]..self.row_ptr[i + 1];
        self.col[r.clone()].iter().copied().zip(self.cval[r].iter().copied())
    }

    /// number of fixed effects
    /// the width of a row of Rao-Blackwellization moments: p means, p variances and the
    /// p(p-1)/2 covariances (fixed_moments)
    pub fn rb_width(&self) -> usize {
        self.p * (self.p + 3) / 2
    }

    pub fn n_fixed(&self) -> usize {
        self.p
    }

    pub fn workspace(&self) -> Workspace {
        Workspace {
            val: vec![0.0; self.sym.row_idx().len()],
            lval: vec![0.0; self.chol.len_val()],
            buf: MemBuffer::new(self.scratch),
            theta: vec![0.0; self.m],
            eta: vec![0.0; self.n],
            mean: vec![0.0; self.m],
            tmp: vec![0.0; self.m],
            lam2: Vec::new(),
            lam3: Vec::new(),
            tx: Vec::new(),
        }
    }

    pub fn n_cols(&self) -> usize {
        self.m
    }
    /// prior precisions of the fixed effects (mean 0)
    pub fn prec(&self) -> &[f64] {
        &self.prec
    }
    /// true when faer chose a simplicial factor (the draw then uses the factor directly)
    pub fn simplicial(&self) -> bool {
        matches!(self.chol.raw(), SymbolicCholeskyRaw::Simplicial(_))
    }

    /// eta = C theta
    pub fn lin(&self, theta: &[f64], eta: &mut [f64]) {
        for (i, e) in eta.iter_mut().enumerate().take(self.n) {
            *e = self.row(i).map(|(a, va)| va * theta[a]).sum();
        }
    }

    /// out = C' v
    pub fn crossprod(&self, v: &[f64], out: &mut [f64]) {
        out.iter_mut().for_each(|o| *o = 0.0);
        for (i, &vi) in v.iter().enumerate().take(self.n) {
            if vi != 0.0 {
                for (a, va) in self.row(i) {
                    out[a] += va * vi;
                }
            }
        }
    }

    /// Q = C' W C + P into ws.val, and its numeric Cholesky factor into ws.lval
    pub fn factor(&self, ws: &mut Workspace, w: &[f64], t2i: &[f64], t3i: &[f64]) -> Result<(), String> {
        let (p, q2, j, q3, k) = (self.p, self.q2, self.j, self.q3, self.k);
        let (lam2, lam3) = (&ws.lam2, &ws.lam3);
        let val = &mut ws.val;
        val.iter_mut().for_each(|v| *v = 0.0);
        for (i, &wi) in w.iter().enumerate().take(self.n) {
            for &(ps, cc) in &self.contrib[self.contrib_ptr[i]..self.contrib_ptr[i + 1]] {
                val[ps] += wi * cc;
            }
        }
        for i in 0..p {
            val[self.pos_fixed[i]] += self.prec[i];
        }
        let l2 = lower_pairs(q2);
        for u in 0..j {
            let lm = if lam2.is_empty() { 1.0 } else { lam2[u] };
            for (t, &(a, b)) in l2.iter().enumerate() {
                val[self.pos_l2[u * l2.len() + t]] += lm * t2i[a + b * q2];
            }
        }
        let l3 = lower_pairs(q3);
        for u in 0..k {
            let lm = if lam3.is_empty() { 1.0 } else { lam3[u] };
            for (t, &(a, b)) in l3.iter().enumerate() {
                val[self.pos_l3[u * l3.len() + t]] += lm * t3i[a + b * q3];
            }
        }
        for (f, &(_, qx, ux)) in self.extra.iter().enumerate() {
            let lx = lower_pairs(qx);
            let ti = &ws.tx[f];
            for u in 0..ux {
                for (t, &(a, b)) in lx.iter().enumerate() {
                    ws.val[self.pos_x[f][u * lx.len() + t]] += ti[a + b * qx];
                }
            }
        }
        let qmat = SparseColMatRef::new(self.sym.as_ref(), &ws.val[..]);
        self.chol
            .factorize_numeric_llt(&mut ws.lval, qmat, Side::Lower, Default::default(), Par::Seq, MemStack::new(&mut ws.buf), Default::default())
            .map(|_| ())
            .map_err(|e| format!("the posterior precision is not positive definite ({e:?})"))
    }

    /// rhs <- Q^-1 rhs, with the factor in ws
    pub fn solve(&self, ws: &mut Workspace, which: Vec2) {
        let llt = LltRef::new(&self.chol, &ws.lval);
        let v = match which {
            Vec2::Theta => &mut ws.theta,
            Vec2::Mean => &mut ws.mean,
            Vec2::Tmp => &mut ws.tmp,
        };
        llt.solve_in_place_with_conj(Conj::No, MatMut::from_column_major_slice_mut(v, self.m, 1), Par::Seq, MemStack::new(&mut ws.buf));
    }

    /// The fixed effects' conditional posterior given the case weights w, the variance
    /// components (and t effects' lambdas) with the random effects integrated out, from the
    /// factor already in ws: its mean (Q^-1 C' wr)[..p] into c and its variances
    /// diag(Q^-1)[..p] into v, and the covariances (Q^-1)[l, k], l < k, into o in the order
    /// (0,1), (0,2), (1,2), (0,3), ... (p(p-1)/2 of them; o may be empty to skip them).
    /// Averaged over the draws, these give the Rao-Blackwellized Savage-Dickey Bayes factors,
    /// for one fixed effect or several together (Gelfand & Smith, 1990; Morey et al., 2011).
    /// Uses ws.tmp.
    pub fn fixed_moments(&self, ws: &mut Workspace, wr: &[f64], c: &mut [f64], v: &mut [f64], o: &mut [f64]) {
        let p = self.p;
        let mut t = std::mem::take(&mut ws.tmp);
        self.crossprod(wr, &mut t);
        ws.tmp = t;
        self.solve(ws, Vec2::Tmp);
        c[..p].copy_from_slice(&ws.tmp[..p]);
        for k in 0..p {
            ws.tmp.iter_mut().for_each(|x| *x = 0.0);
            ws.tmp[k] = 1.0;
            self.solve(ws, Vec2::Tmp);
            v[k] = ws.tmp[k];
            if !o.is_empty() {
                let at = k * k.saturating_sub(1) / 2;
                o[at..at + k].copy_from_slice(&ws.tmp[..k]);
            }
        }
    }

    /// log |Q| from the factor in ws
    pub fn logdet(&self, ws: &Workspace) -> f64 {
        let mut s = 0.0;
        match self.chol.raw() {
            SymbolicCholeskyRaw::Simplicial(sc) => {
                let cp = sc.factor().col_ptr();
                for c in 0..self.m {
                    s += ws.lval[cp[c]].ln(); // the diagonal is stored first in each column
                }
            }
            SymbolicCholeskyRaw::Supernodal(sc) => {
                let l = supernodal::SupernodalLltRef::new(sc, &ws.lval);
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

    /// x' Q x, from the values of Q's lower triangle in ws
    pub fn qform(&self, ws: &Workspace, x: &[f64]) -> f64 {
        let cp = self.sym.col_ptr();
        let ri = self.sym.row_idx();
        let mut s = 0.0;
        for c in 0..self.m {
            for t in cp[c]..cp[c + 1] {
                let r = ri[t];
                let v = ws.val[t] * x[r] * x[c];
                s += if r == c { v } else { 2.0 * v };
            }
        }
        s
    }

    /// the same with per-unit precision multipliers (t random effects; empty = 1)
    pub fn prior_qform_lam(&self, theta: &[f64], t2i: &[f64], t3i: &[f64], lam2: &[f64], lam3: &[f64]) -> f64 {
        let (p, q2, j, q3, k) = (self.p, self.q2, self.j, self.q3, self.k);
        let mut s: f64 = (0..p).map(|i| self.prec[i] * theta[i] * theta[i]).sum();
        let lev = |q: usize, units: usize, off: usize, ti: &[f64], lam: &[f64]| -> f64 {
            let mut s = 0.0;
            for u in 0..units {
                let lm = if lam.is_empty() { 1.0 } else { lam[u] };
                let mut su = 0.0;
                for a in 0..q {
                    for b in 0..q {
                        su += theta[off + a * units + u] * ti[a + b * q] * theta[off + b * units + u];
                    }
                }
                s += lm * su;
            }
            s
        };
        s += lev(q2, j, p, t2i, lam2);
        s += lev(q3, k, p + q2 * j, t3i, lam3);
        s
    }

    /// ws.mean <- Q^-1 C' wr, then ws.theta <- mean + a draw from N(0, Q^-1); returns z'z,
    /// i.e. (theta - mean)' Q (theta - mean)
    pub fn draw_from_factor<R: Rng>(&self, ws: &mut Workspace, wr: &[f64], t2i: &[f64], t3i: &[f64], rng: &mut R) -> Result<f64, String> {
        let m = self.m;
        let mut mean = std::mem::take(&mut ws.mean);
        self.crossprod(wr, &mut mean);
        ws.mean = mean;
        self.solve(ws, Vec2::Mean);
        let zz;
        match self.chol.raw() {
            SymbolicCholeskyRaw::Simplicial(sc) => {
                // y = L^-T z in the permuted order, then theta - mean = P' y
                let mut s = 0.0;
                for v in ws.tmp.iter_mut() {
                    let z = rng.norm();
                    s += z * z;
                    *v = z;
                }
                zz = s;
                let l = SparseColMatRef::new(sc.factor(), &ws.lval[..]);
                triangular_solve::solve_lower_triangular_transpose_in_place(l, Conj::No, MatMut::from_column_major_slice_mut(&mut ws.tmp, m, 1), Par::Seq);
            }
            SymbolicCholeskyRaw::Supernodal(sc) => {
                // the same draw with faer's supernodal transposed solve (Nov 22; until then
                // this branch returned an error and the Poisson joint step was rejected)
                let _ = (t2i, t3i);
                let mut s = 0.0;
                for v in ws.tmp.iter_mut() {
                    let z = rng.norm();
                    s += z * z;
                    *v = z;
                }
                zz = s;
                let l = supernodal::SupernodalLltRef::new(sc, &ws.lval);
                l.l_transpose_solve_with_conj(Conj::No, MatMut::from_column_major_slice_mut(&mut ws.tmp, m, 1), Par::Seq, MemStack::new(&mut ws.buf));
            }
        }
        match self.chol.perm() {
            Some(pm) => {
                let (fwd, _) = pm.arrays();
                for i in 0..m {
                    ws.theta[fwd[i]] = ws.mean[fwd[i]] + ws.tmp[i];
                }
            }
            None => {
                for i in 0..m {
                    ws.theta[i] = ws.mean[i] + ws.tmp[i];
                }
            }
        }
        Ok(zz)
    }

    /// One joint draw of theta given the case weights w (omega, or 1 / sigma^2 for
    /// every case), the per-case terms wr of the mean's right-hand side C' wr
    /// (kappa = y - n/2 for logit models, y / sigma^2 for linear ones), and T2^-1,
    /// T3^-1. Returns (theta, eta = C theta).
    pub fn draw<R: Rng>(&self, w: &[f64], wr: &[f64], t2i: &[f64], t3i: &[f64], rng: &mut R) -> Result<(Vec<f64>, Vec<f64>), String> {
        let mut ws = self.workspace();
        self.draw_into(&mut ws, w, wr, t2i, t3i, rng)?;
        Ok((ws.theta, ws.eta))
    }

    /// The same draw into a reusable workspace (factor draw when the factor is simplicial,
    /// perturbation otherwise); fills ws.theta, ws.mean (when the factor draw is used) and ws.eta
    pub fn draw_into<R: Rng>(&self, ws: &mut Workspace, w: &[f64], wr: &[f64], t2i: &[f64], t3i: &[f64], rng: &mut R) -> Result<(), String> {
        self.factor(ws, w, t2i, t3i)?;
        if use_perturb() {
            // the perturbation draw (Papandreou & Yuille, 2010), kept as a reference
            self.perturb(ws, w, wr, t2i, t3i, rng)?;
        } else {
            self.draw_from_factor(ws, wr, t2i, t3i, rng)?;
        }
        let mut eta = std::mem::take(&mut ws.eta);
        self.lin(&ws.theta, &mut eta);
        ws.eta = eta;
        Ok(())
    }

    /// perturbation draw (Papandreou & Yuille, 2010) with the factor already in ws
    fn perturb<R: Rng>(&self, ws: &mut Workspace, w: &[f64], wr: &[f64], t2i: &[f64], t3i: &[f64], rng: &mut R) -> Result<(), String> {
        let (p, q2, j, q3, k) = (self.p, self.q2, self.j, self.q3, self.k);
        let (lam2, lam3) = (ws.lam2.clone(), ws.lam3.clone());
        let tx = ws.tx.clone();
        let b = &mut ws.theta;
        b.iter_mut().for_each(|v| *v = 0.0);
        for i in 0..self.n {
            let s = wr[i] + w[i].max(0.0).sqrt() * rng.norm();
            for (a, va) in self.row(i) {
                b[a] += va * s;
            }
        }
        for i in 0..p {
            b[i] += self.prec[i].sqrt() * rng.norm();
        }
        let mut add_level = |b: &mut Vec<f64>, q: usize, units: usize, off: usize, ti: &[f64], lam: &[f64]| -> Result<(), String> {
            if q == 0 {
                return Ok(());
            }
            let r = chol_lower(ti, q).ok_or("an inverse tau is not positive definite")?;
            let mut z = vec![0.0; q];
            for u in 0..units {
                for zz in z.iter_mut() {
                    *zz = rng.norm();
                }
                let sl = if lam.is_empty() { 1.0 } else { lam[u].sqrt() };
                for a in 0..q {
                    b[off + a * units + u] += sl * (0..=a).map(|c| r[a + c * q] * z[c]).sum::<f64>();
                }
            }
            Ok(())
        };
        add_level(b, q2, j, p, t2i, &lam2)?;
        add_level(b, q3, k, p + q2 * j, t3i, &lam3)?;
        for (f, &(ox, qx, ux)) in self.extra.iter().enumerate() {
            add_level(b, qx, ux, ox, &tx[f], &[])?;
        }
        self.solve(ws, Vec2::Theta);
        Ok(())
    }
}

/// which workspace vector a solve works on
#[derive(Clone, Copy)]
pub enum Vec2 {
    Theta,
    Mean,
    Tmp,
}

/// HLMSTEPS_GIBBS_PERTURB (any value) selects the perturbation draw, read once
fn use_perturb() -> bool {
    static FLAG: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *FLAG.get_or_init(|| std::env::var_os("HLMSTEPS_GIBBS_PERTURB").is_some())
}

/// per-chain buffers: Q's values, its factor, faer's scratch, and the draw's vectors
pub struct Workspace {
    val: Vec<f64>,
    lval: Vec<f64>,
    buf: MemBuffer,
    pub theta: Vec<f64>,
    pub eta: Vec<f64>,
    pub mean: Vec<f64>,
    pub tmp: Vec<f64>,
    /// per-unit precision multipliers of the random effects' prior (t-distributed random
    /// effects as scale mixtures: u_j ~ N(0, T / lambda_j)); empty means 1 for every unit
    pub lam2: Vec<f64>,
    pub lam3: Vec<f64>,
    /// inverse T's of the further classifications (GibbsState::new_x), in order
    pub tx: Vec<Vec<f64>>,
}
