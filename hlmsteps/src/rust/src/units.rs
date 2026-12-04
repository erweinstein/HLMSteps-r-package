// Per-unit loops behind HLM's chi-square tests, reliabilities and residual files:
// the unit-by-unit weighted regressions of .unit_ols() / .unit_ols3() (R/units.R)
// and the posterior means and covariances of residuals.hlm_fit() and residuals3()
// (R/residuals.R). Units are given as a permutation of the cases (ord) with
// offsets (ptr), as split(seq_along(y), g) gives them.

use crate::la::*;

pub struct UnitWls {
    pub suff: Vec<bool>,
    pub beta: Vec<f64>, // J x q
    pub v: Vec<f64>,    // J x q^2 (each row a column-major q x q matrix)
    pub ssr: Vec<f64>,
}

/// For each unit with sufficient data (n_j >= q and Z_j of full rank, as qr()):
/// b_j = (Z'WZ)^-1 Z'W y*, V_j = (Z'WZ)^-1, SSR_j = sum (y* - Z b_j)^2.
pub fn unit_wls(z: &[f64], n: usize, q: usize, w: &[f64], ys: &[f64], ord: &[usize], ptr: &[usize]) -> UnitWls {
    let jn = ptr.len() - 1;
    let mut out = UnitWls { suff: vec![false; jn], beta: vec![f64::NAN; jn * q], v: vec![f64::NAN; jn * q * q], ssr: vec![f64::NAN; jn] };
    for j in 0..jn {
        let rows = &ord[ptr[j]..ptr[j + 1]];
        let nj = rows.len();
        if nj < q {
            continue;
        }
        let mut zj = vec![0.0; nj * q];
        for (r, &i) in rows.iter().enumerate() {
            for a in 0..q {
                zj[r + a * nj] = z[i + a * n];
            }
        }
        if qr_rank(&zj, nj, q) != q {
            continue;
        }
        let mut zz = vec![0.0; q * q];
        let mut zy = vec![0.0; q];
        for (r, &i) in rows.iter().enumerate() {
            for a in 0..q {
                let za = zj[r + a * nj] * w[i];
                zy[a] += za * ys[i];
                for b in 0..q {
                    zz[a + b * q] += za * zj[r + b * nj];
                }
            }
        }
        let (bj, vj) = match (lu_solve(&zz, q, &zy, 1), lu_solve(&zz, q, &crate::agq::identity(q), q)) {
            (Some(b), Some(v)) => (b, v),
            _ => continue,
        };
        out.suff[j] = true;
        let mut ssr = 0.0;
        for (r, &i) in rows.iter().enumerate() {
            let f: f64 = (0..q).map(|a| zj[r + a * nj] * bj[a]).sum();
            ssr += (ys[i] - f).powi(2);
        }
        out.ssr[j] = ssr;
        for a in 0..q {
            out.beta[j + a * jn] = bj[a];
        }
        for t in 0..q * q {
            out.v[j + t * jn] = vj[t];
        }
    }
    out
}

/// inverse of a symmetric positive-definite n x n matrix (R's solve(V) on a covariance matrix)
fn spd_inv(a: &[f64], n: usize) -> Option<Vec<f64>> {
    match chol_lower(a, n) {
        Some(l) => Some(chol_inverse(&l, n)),
        None => lu_solve(a, n, &crate::agq::identity(n), n),
    }
}

pub struct Resid2 {
    pub eb: Vec<f64>,  // J x q
    pub pv: Vec<f64>,  // J x q^2
    pub pvc: Vec<f64>, // J x q^2
    pub md: Vec<f64>,
}

/// Two-level residual file: per unit, V = Z T Z' + s2 I, EB = T Z' V^-1 e,
/// A = T - T Z' V^-1 Z T, B = T Z' V^-1 X, C = W - B,
/// PV = A (+ B Vg B' unless weighted), PVC = A + C Vg C', MD = EB' pinv(T - PV) EB.
/// wmat: J x (q p), unit j's W at row j, element (a, c) in column a + c q.
#[allow(clippy::too_many_arguments)]
/// Solves A X = B for a general n x n A (column-major; B n x k) by Gaussian elimination with
/// partial pivoting; None when A is singular.
fn gen_solve(a: &[f64], n: usize, b: &[f64], k: usize) -> Option<Vec<f64>> {
    let mut m = a.to_vec();
    let mut x = b.to_vec();
    for c in 0..n {
        let piv = (c..n).max_by(|&i, &j| m[i + c * n].abs().total_cmp(&m[j + c * n].abs()))?;
        if m[piv + c * n] == 0.0 || !m[piv + c * n].is_finite() {
            return None;
        }
        if piv != c {
            for t in 0..n {
                m.swap(c + t * n, piv + t * n);
            }
            for t in 0..k {
                x.swap(c + t * n, piv + t * n);
            }
        }
        for r in c + 1..n {
            let f = m[r + c * n] / m[c + c * n];
            if f != 0.0 {
                for t in c..n {
                    m[r + t * n] -= f * m[c + t * n];
                }
                for t in 0..k {
                    x[r + t * n] -= f * x[c + t * n];
                }
            }
        }
    }
    for t in 0..k {
        for r in (0..n).rev() {
            let s: f64 = (r + 1..n).map(|c| m[r + c * n] * x[c + t * n]).sum();
            x[r + t * n] = (x[r + t * n] - s) / m[r + r * n];
        }
    }
    Some(x)
}

pub fn resid2(e: &[f64], z: &[f64], x: &[f64], n: usize, q: usize, p: usize, ord: &[usize], ptr: &[usize], t: &[f64], s2: f64, vg: &[f64], wmat: &[f64], weighted: bool, cores: usize) -> Resid2 {
    let jn = ptr.len() - 1;
    let per = q + 2 * q * q + 1;
    let unit = |j: usize| -> Vec<f64> {
        let rows = &ord[ptr[j]..ptr[j + 1]];
        let nj = rows.len();
        let mut zj = vec![0.0; nj * q];
        let mut xj = vec![0.0; nj * p];
        let mut ej = vec![0.0; nj];
        for (r, &i) in rows.iter().enumerate() {
            for a in 0..q {
                zj[r + a * nj] = z[i + a * n];
            }
            for c in 0..p {
                xj[r + c * nj] = x[i + c * n];
            }
            ej[r] = e[i];
        }
        let zt = matmul(&zj, nj, q, t, q); // Z T (n x q)
        let mut v = matmul(&zt, nj, q, &transpose(&zj, nj, q), nj);
        for r in 0..nj {
            v[r + r * nj] += s2;
        }
        let vi = match spd_inv(&v, nj) {
            Some(m) => m,
            None => return vec![f64::NAN; per],
        };
        let tzv = matmul(&transpose(&zt, nj, q), q, nj, &vi, nj); // T Z' V^-1 (q x n)
        let eb = matmul(&tzv, q, nj, &ej, 1);
        let tzvzt = matmul(&tzv, q, nj, &zt, q); // T Z' V^-1 Z T
        let mut a = t.to_vec();
        for i in 0..q * q {
            a[i] -= tzvzt[i];
        }
        let bm = matmul(&tzv, q, nj, &xj, p); // q x p
        let mut cm = vec![0.0; q * p];
        for c in 0..p {
            for k in 0..q {
                cm[k + c * q] = wmat[j + (k + c * q) * jn] - bm[k + c * q];
            }
        }
        let sandwich = |m: &[f64]| -> Vec<f64> { matmul(&matmul(m, q, p, vg, p), q, p, &transpose(m, q, p), q) };
        let mut pv = a.clone();
        if !weighted {
            let s = sandwich(&bm);
            for i in 0..q * q {
                pv[i] += s[i];
            }
        }
        let sc = sandwich(&cm);
        let pvc: Vec<f64> = (0..q * q).map(|i| a[i] + sc[i]).collect();
        let d: Vec<f64> = (0..q * q).map(|i| t[i] - pv[i]).collect();
        let pi = pinv_sym(&d, q, 1e-10);
        let md = crate::agq::quad_form(&pi, &eb, q);
        let mut o = eb;
        o.extend_from_slice(&pv);
        o.extend_from_slice(&pvc);
        o.push(md);
        o
    };
    let res: Vec<Vec<f64>> = par_vec(jn, cores, unit);
    let mut out = Resid2 { eb: vec![0.0; jn * q], pv: vec![0.0; jn * q * q], pvc: vec![0.0; jn * q * q], md: vec![0.0; jn] };
    for (j, o) in res.iter().enumerate() {
        for a in 0..q {
            out.eb[j + a * jn] = o[a];
        }
        for t2 in 0..q * q {
            out.pv[j + t2 * jn] = o[q + t2];
            out.pvc[j + t2 * jn] = o[q + q * q + t2];
        }
        out.md[j] = o[per - 1];
    }
    out
}

/// parallel map returning vectors
pub fn par_vec<F: Fn(usize) -> Vec<f64> + Sync + Send>(n: usize, cores: usize, f: F) -> Vec<Vec<f64>> {
    if cores <= 1 || n <= 1 {
        return (0..n).map(f).collect();
    }
    use rayon::prelude::*;
    crate::par::pool(cores).install(|| (0..n).into_par_iter().map(&f).collect())
}

pub struct Resid3 {
    pub eb2: Vec<f64>, // J x q2
    pub pv2: Vec<f64>, // J x q2^2
    pub eb3: Vec<f64>, // K x q3
    pub pv3: Vec<f64>, // K x q3^2
}

/// Three-level residual files: per level-3 unit, V = s2 I + (Z2 T2 Z2') * same + Z3 T3 Z3',
/// EB3 = T3 Z3' V^-1 e, PV3 = T3 - T3 Z3' V^-1 Z3 T3; per level-2 unit within it,
/// EB2 = T2 Zj' (V^-1 e)_j, PV2 = T2 - T2 Zj' (V^-1)_jj Zj T2.
/// kid: 0-based level-2 unit of each case; jn = number of level-2 units.
#[allow(clippy::too_many_arguments)]
pub fn resid3(e: &[f64], z2: &[f64], z3: &[f64], n: usize, q2: usize, q3: usize, kid: &[usize], jn: usize, ord: &[usize], ptr: &[usize], t2: &[f64], t3: &[f64], s2: f64, cores: usize) -> Resid3 {
    let kn = ptr.len() - 1;
    // per school: [eb3 (q3), pv3 (q3^2), then for each child: id, eb2 (q2), pv2 (q2^2)]
    let unit_v1 = |k: usize| -> Vec<f64> {
        let rows = &ord[ptr[k]..ptr[k + 1]];
        let nk = rows.len();
        let mut zz2 = vec![0.0; nk * q2];
        let mut zz3 = vec![0.0; nk * q3];
        let mut ek = vec![0.0; nk];
        for (r, &i) in rows.iter().enumerate() {
            for a in 0..q2 {
                zz2[r + a * nk] = z2[i + a * n];
            }
            for a in 0..q3 {
                zz3[r + a * nk] = z3[i + a * n];
            }
            ek[r] = e[i];
        }
        let z2t = matmul(&zz2, nk, q2, t2, q2);
        let z3t = matmul(&zz3, nk, q3, t3, q3);
        let g2 = matmul(&z2t, nk, q2, &transpose(&zz2, nk, q2), nk);
        let g3 = matmul(&z3t, nk, q3, &transpose(&zz3, nk, q3), nk);
        let mut v = vec![0.0; nk * nk];
        for c in 0..nk {
            for r in 0..nk {
                v[r + c * nk] = g3[r + c * nk] + if kid[rows[r]] == kid[rows[c]] { g2[r + c * nk] } else { 0.0 };
            }
            v[c + c * nk] += s2;
        }
        let mut o = Vec::new();
        let vi = match spd_inv(&v, nk) {
            Some(m) => m,
            None => {
                o.resize(q3 + q3 * q3, f64::NAN);
                return o;
            }
        };
        let ve = matmul(&vi, nk, nk, &ek, 1);
        if q3 > 0 {
            let t3z = transpose(&z3t, nk, q3); // T3 Z3' (q3 x n)
            o.extend(matmul(&t3z, q3, nk, &ve, 1));
            let m = matmul(&matmul(&t3z, q3, nk, &vi, nk), q3, nk, &z3t, q3);
            o.extend((0..q3 * q3).map(|i| t3[i] - m[i]));
        }
        // children in order of first appearance
        let mut seen: Vec<usize> = Vec::new();
        for &i in rows {
            if !seen.contains(&kid[i]) {
                seen.push(kid[i]);
            }
        }
        for &c in &seen {
            let rr: Vec<usize> = (0..nk).filter(|&r| kid[rows[r]] == c).collect();
            let m = rr.len();
            o.push(c as f64);
            // T2 Zj' (m columns)
            let mut tz = vec![0.0; q2 * m];
            let mut ver = vec![0.0; m];
            for (s, &r) in rr.iter().enumerate() {
                for a in 0..q2 {
                    tz[a + s * q2] = z2t[r + a * nk];
                }
                ver[s] = ve[r];
            }
            o.extend(matmul(&tz, q2, m, &ver, 1));
            let mut vjj = vec![0.0; m * m];
            for (s2i, &c2) in rr.iter().enumerate() {
                for (s1, &r1) in rr.iter().enumerate() {
                    vjj[s1 + s2i * m] = vi[r1 + c2 * nk];
                }
            }
            let mm = matmul(&matmul(&tz, q2, m, &vjj, m), q2, m, &transpose(&tz, q2, m), q2);
            o.extend((0..q2 * q2).map(|i| t2[i] - mm[i]));
        }
        o
    };
    // v2: the same quantities without forming or inverting the school's n_k x n_k
    // covariance V = A + Z3 T3 Z3', A = blockdiag_j(s2 I + Z2j T2 Z2j'). Woodbury gives
    // V^-1 = A^-1 - A^-1 Z3 S^-1 Z3' A^-1, S = T3^-1 + Z3' A^-1 Z3, so each school costs
    // O(n_k) small solves (one m_j x m_j Cholesky per child) instead of O(n_k^3).
    let unit_v2 = |k: usize| -> Option<Vec<f64>> {
        let rows = &ord[ptr[k]..ptr[k + 1]];
        // children in order of first appearance, with their rows
        let mut kids: Vec<(usize, Vec<usize>)> = Vec::new();
        for &i in rows {
            match kids.iter_mut().find(|(c, _)| *c == kid[i]) {
                Some((_, v)) => v.push(i),
                None => kids.push((kid[i], vec![i])),
            }
        }
        // G = sum_j Z3j' A_j^-1 Z3j. V^-1 = A^-1 - A^-1 Z3 Q Z3' A^-1 with Q = (T3^-1 + G)^-1 =
        // T3 (I + G T3)^-1, which needs no T3^-1: with T3 nearly singular (a correlation
        // near -1 or 1) the form through T3^-1 lost every digit (found Dec 3, 2026)
        let mut smat = vec![0.0; q3 * q3];
        let mut cvec = vec![0.0; q3]; // sum_j Z3j' A_j^-1 e_j
        struct Kid { lj: Vec<f64>, aie: Vec<f64>, aiz3: Vec<f64>, z2t: Vec<f64> }
        let mut per: Vec<Kid> = Vec::with_capacity(kids.len());
        for (_, ir) in &kids {
            let m = ir.len();
            // Z2j T2 (m x q2) and A_j = s2 I + Z2j T2 Z2j'
            let z2t: Vec<f64> = (0..q2).flat_map(|b| ir.iter().map(move |&i| (0..q2).map(|a| z2[i + a * n] * t2[a + b * q2]).sum::<f64>())).collect();
            let mut aj = vec![0.0; m * m];
            for c in 0..m {
                for r in 0..m {
                    aj[r + c * m] = (0..q2).map(|b| z2t[r + b * m] * z2[ir[c] + b * n]).sum::<f64>() + if r == c { s2 } else { 0.0 };
                }
            }
            let lj = chol_lower(&aj, m)?;
            let mut aie: Vec<f64> = ir.iter().map(|&i| e[i]).collect();
            chol_solve(&lj, m, &mut aie);
            let mut aiz3 = vec![0.0; m * q3];
            for a in 0..q3 {
                let col = &mut aiz3[a * m..(a + 1) * m];
                for (r, &i) in ir.iter().enumerate() {
                    col[r] = z3[i + a * n];
                }
                chol_solve(&lj, m, col);
            }
            for a in 0..q3 {
                for b in 0..q3 {
                    smat[a + b * q3] += ir.iter().enumerate().map(|(r, &i)| z3[i + a * n] * aiz3[r + b * m]).sum::<f64>();
                }
                cvec[a] += ir.iter().enumerate().map(|(r, &i)| z3[i + a * n] * aie[r]).sum::<f64>();
            }
            per.push(Kid { lj, aie, aiz3, z2t });
        }
        // Q = T3 M^-1, M = I + G T3: Q' = solve(M', T3)
        let qm: Vec<f64> = if q3 > 0 {
            let gt = matmul(&smat, q3, q3, t3, q3);
            let mt: Vec<f64> = (0..q3 * q3).map(|t| { let (a, b) = (t % q3, t / q3); gt[b + a * q3] + if a == b { 1.0 } else { 0.0 } }).collect();
            let qt = gen_solve(&mt, q3, t3, q3)?;
            transpose(&qt, q3, q3)
        } else {
            Vec::new()
        };
        let sic: Vec<f64> = (0..q3).map(|a| (0..q3).map(|b| qm[a + b * q3] * cvec[b]).sum::<f64>()).collect();
        let mut o = Vec::new();
        if q3 > 0 {
            // EB3 = T3 Z3' V^-1 e = Q c; PV3 = T3 - T3 Z3' V^-1 Z3 T3 = T3 - Q G T3
            o.extend(sic.iter().copied());
            let qgt = matmul(&matmul(&qm, q3, q3, &smat, q3), q3, q3, t3, q3);
            o.extend((0..q3 * q3).map(|t| t3[t] - qgt[t]));
        }
        for ((c, ir), kd) in kids.iter().zip(&per) {
            let m = ir.len();
            o.push(*c as f64);
            // ve_j = A_j^-1 e_j - A_j^-1 Z3j S^-1 c
            let ve: Vec<f64> = (0..m).map(|r| kd.aie[r] - (0..q3).map(|a| kd.aiz3[r + a * m] * sic[a]).sum::<f64>()).collect();
            o.extend((0..q2).map(|b| (0..m).map(|r| kd.z2t[r + b * m] * ve[r]).sum::<f64>()));
            // (V^-1)_jj = A_j^-1 - A_j^-1 Z3j S^-1 Z3j' A_j^-1
            let mut vjj = chol_inverse(&kd.lj, m);
            if q3 > 0 {
                let mut w = vec![0.0; q3 * m]; // Q (A_j^-1 Z3j)'
                for r in 0..m {
                    for a in 0..q3 {
                        w[a + r * q3] = (0..q3).map(|b| qm[a + b * q3] * kd.aiz3[r + b * m]).sum::<f64>();
                    }
                }
                for cc in 0..m {
                    for r in 0..m {
                        vjj[r + cc * m] -= (0..q3).map(|a| kd.aiz3[r + a * m] * w[a + cc * q3]).sum::<f64>();
                    }
                }
            }
            // PV2 = T2 - (Z2j T2)' (V^-1)_jj (Z2j T2)
            for b in 0..q2 {
                for a in 0..q2 {
                    let mut sacc = 0.0;
                    for cc in 0..m {
                        let x = (0..m).map(|r| kd.z2t[r + a * m] * vjj[r + cc * m]).sum::<f64>();
                        sacc += x * kd.z2t[cc + b * m];
                    }
                    o.push(t2[a + b * q2] - sacc);
                }
            }
        }
        Some(o)
    };
    let v2 = !std::env::var("HLMSTEPS_RUST_KERNELS").map(|v| v == "v1").unwrap_or(false);
    let res = par_vec(kn, cores, |k| if v2 { unit_v2(k).unwrap_or_else(|| unit_v1(k)) } else { unit_v1(k) });
    let mut out = Resid3 { eb2: vec![f64::NAN; jn * q2], pv2: vec![f64::NAN; jn * q2 * q2], eb3: vec![f64::NAN; kn * q3], pv3: vec![f64::NAN; kn * q3 * q3] };
    for (k, o) in res.iter().enumerate() {
        if o.len() < q3 + q3 * q3 {
            continue;
        }
        for a in 0..q3 {
            out.eb3[k + a * kn] = o[a];
        }
        for t in 0..q3 * q3 {
            out.pv3[k + t * kn] = o[q3 + t];
        }
        let mut pos = q3 + q3 * q3;
        while pos < o.len() {
            let c = o[pos] as usize;
            pos += 1;
            for a in 0..q2 {
                out.eb2[c + a * jn] = o[pos + a];
            }
            pos += q2;
            for t in 0..q2 * q2 {
                out.pv2[c + t * jn] = o[pos + t];
            }
            pos += q2 * q2;
        }
    }
    out
}
