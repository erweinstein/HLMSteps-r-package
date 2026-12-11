// The profiled likelihood of two- and three-level linear models and of each PQL working
// model (R/fit.R, .profile(); R/bernoulli.R, .run_pql()), and the empirical Bayes step of
// two-level PQL. Added Dec 11, 2026: these were the parts of a linear or PQL fit still in R.
//
// Notation as in .prep(): O = [X, Z3, y] (m columns), and for each level-2 unit j the
// cross-products OO_j (m x m), Z'Z_j (q2 x q2) and Z'O_j (q2 x m), each stored as R stores
// .prep()'s arrays (OOf: J x m^2; ZZ: J x q2 x q2; ZO: J x q2 x m, column-major).

use crate::la::*;

pub struct Profile {
    pub ld: f64,
    pub xmx: Vec<f64>, // p x p, column-major
    pub xmy: Vec<f64>,
    pub ymy: f64,
}

/// .profile(pr, L2, L3) without per_top: with T2 = s2 L2 L2' and T3 = s2 L3 L3',
/// sum over units of log|I + L2'Z'Z L2| (and the level-3 terms) and the totals of
/// X'MX, X'My and y'My, M = s2 V^-1. None where a matrix isn't positive definite.
#[allow(clippy::too_many_arguments)]
pub fn profile(oof: &[f64], zz: &[f64], zo: &[f64], jn: usize, m: usize, q2: usize, l2: &[f64], p: usize, q3: usize, l3: &[f64], top: &[usize], kn: usize) -> Option<Profile> {
    let mm = m * m;
    // per-unit S_j = OO_j - H'B^-1 H, summed into the unit's level-3 unit (or one total)
    let groups = if q3 > 0 { kn } else { 1 };
    let mut sk = vec![0.0; groups * mm];
    let mut ld = 0.0;
    let mut b = vec![0.0; q2 * q2];
    let mut h = vec![0.0; q2 * m];
    let mut lb = vec![0.0; q2 * q2];
    let mut tmp = vec![0.0; q2];
    for j in 0..jn {
        let g = if q3 > 0 { top[j] } else { 0 };
        let s = &mut sk[g * mm..(g + 1) * mm];
        for c in 0..m {
            for r in 0..m {
                s[r + c * m] += oof[j + jn * (r + c * m)];
            }
        }
        if q2 == 0 {
            continue;
        }
        // B = I + L2' ZZ_j L2
        for a in 0..q2 {
            for bb in 0..q2 {
                let mut acc = if a == bb { 1.0 } else { 0.0 };
                for c in 0..q2 {
                    let lca = l2[c + a * q2];
                    if lca == 0.0 {
                        continue;
                    }
                    for d in 0..q2 {
                        let ldb = l2[d + bb * q2];
                        if ldb != 0.0 {
                            acc += lca * ldb * zz[j + jn * (c + q2 * d)];
                        }
                    }
                }
                b[a + bb * q2] = acc;
            }
        }
        if b.iter().any(|v| !v.is_finite()) {
            return None;
        }
        // H = L2' ZO_j (q2 x m)
        for a in 0..q2 {
            for o in 0..m {
                let mut acc = 0.0;
                for c in 0..q2 {
                    let lca = l2[c + a * q2];
                    if lca != 0.0 {
                        acc += lca * zo[j + jn * (c + q2 * o)];
                    }
                }
                h[a + o * q2] = acc;
            }
        }
        if !chol_lower_into(&b, q2, &mut lb) {
            return None;
        }
        for a in 0..q2 {
            ld += 2.0 * lb[a + a * q2].ln();
        }
        // S -= (L_B^-1 H)'(L_B^-1 H)
        let mut w = h.clone();
        for o in 0..m {
            tmp.copy_from_slice(&w[o * q2..(o + 1) * q2]);
            fsolve(&lb, q2, &mut tmp);
            w[o * q2..(o + 1) * q2].copy_from_slice(&tmp);
        }
        for c in 0..m {
            for r in 0..=c {
                let mut acc = 0.0;
                for a in 0..q2 {
                    acc += w[a + r * q2] * w[a + c * q2];
                }
                s[r + c * m] -= acc;
                if r != c {
                    s[c + r * m] -= acc;
                }
            }
        }
    }
    if !ld.is_finite() {
        return None;
    }
    let pk = p + 1; // the kept columns: X, then y
    let keep: Vec<usize> = (0..p).chain(std::iter::once(m - 1)).collect();
    let mut tot = vec![0.0; pk * pk];
    if q3 > 0 {
        let iz: Vec<usize> = (p..p + q3).collect();
        let mut c3 = vec![0.0; q3 * q3];
        let mut l3c = vec![0.0; q3 * q3];
        let mut szo = vec![0.0; q3 * pk];
        for g in 0..groups {
            let s = &sk[g * mm..(g + 1) * mm];
            // C = I + L3' Szz L3
            let mut szl = vec![0.0; q3 * q3]; // Szz L3
            for a in 0..q3 {
                for bb in 0..q3 {
                    let mut acc = 0.0;
                    for c in 0..q3 {
                        acc += s[iz[a] + iz[c] * m] * l3[c + bb * q3];
                    }
                    szl[a + bb * q3] = acc;
                }
            }
            for a in 0..q3 {
                for bb in 0..q3 {
                    let mut acc = if a == bb { 1.0 } else { 0.0 };
                    for c in 0..q3 {
                        acc += l3[c + a * q3] * szl[c + bb * q3];
                    }
                    c3[a + bb * q3] = acc;
                }
            }
            if c3.iter().any(|v| !v.is_finite()) || !chol_lower_into(&c3, q3, &mut l3c) {
                return None;
            }
            for a in 0..q3 {
                ld += 2.0 * l3c[a + a * q3].ln();
            }
            // W = R^-T L3' Szo, R = chol(C) upper, i.e. L^-1 (L3' Szo) with L = R'
            for (kk, &o) in keep.iter().enumerate() {
                for a in 0..q3 {
                    let mut acc = 0.0;
                    for c in 0..q3 {
                        acc += l3[c + a * q3] * s[iz[c] + o * m];
                    }
                    szo[a + kk * q3] = acc;
                }
                let col = &mut szo[kk * q3..(kk + 1) * q3];
                fsolve(&l3c, q3, col);
            }
            for (cc, &oc) in keep.iter().enumerate() {
                for (rr, &or) in keep.iter().enumerate() {
                    let mut acc = 0.0;
                    for a in 0..q3 {
                        acc += szo[a + rr * q3] * szo[a + cc * q3];
                    }
                    tot[rr + cc * pk] += s[or + oc * m] - acc;
                }
            }
        }
    } else {
        let s = &sk[0..mm];
        for (cc, &oc) in keep.iter().enumerate() {
            for (rr, &or) in keep.iter().enumerate() {
                tot[rr + cc * pk] = s[or + oc * m];
            }
        }
    }
    if !ld.is_finite() || tot.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let mut xmx = vec![0.0; p * p];
    for c in 0..p {
        for r in 0..p {
            xmx[r + c * p] = tot[r + c * pk];
        }
    }
    let xmy = (0..p).map(|r| tot[r + p * pk]).collect();
    Some(Profile { ld, xmx, xmy, ymy: tot[p + p * pk] })
}

/// The empirical Bayes step of two-level PQL without FIRC (.run_pql()): for each unit,
/// with D = diag(s2 / (w_i pw1_i)) and A = T2 / pw2_j, u_j = A Z'(D + Z A Z')^-1 e,
/// computed as (I + A Z'D^-1 Z)^-1 A Z'D^-1 e (no n_j x n_j solve, and A may be
/// singular); the linear predictor's random part is Z u_j sqrt(pw2_j), as HLM2 puts
/// the transformed model's u* = sqrt(w2) u there. None if a unit's system is singular.
#[allow(clippy::too_many_arguments)]
pub fn pql_eb2(e: &[f64], z: &[f64], n: usize, q: usize, w: &[f64], pw1: &[f64], pw2: &[f64], t2: &[f64], s2: f64, ord: &[usize], ptr: &[usize]) -> Option<Vec<f64>> {
    let mut rp = vec![0.0; n];
    if q == 0 {
        return Some(rp);
    }
    let jn = ptr.len() - 1;
    let mut mz = vec![0.0; q * q];
    let mut c = vec![0.0; q];
    let mut sys = vec![0.0; q * q];
    let mut rhs = vec![0.0; q];
    for j in 0..jn {
        let rows = &ord[ptr[j]..ptr[j + 1]];
        if rows.is_empty() {
            continue;
        }
        mz.iter_mut().for_each(|v| *v = 0.0);
        c.iter_mut().for_each(|v| *v = 0.0);
        for &i in rows {
            let dinv = w[i] * pw1[i] / s2;
            for a in 0..q {
                let za = z[i + a * n] * dinv;
                c[a] += za * e[i];
                for bb in 0..=a {
                    mz[a + bb * q] += za * z[i + bb * n];
                }
            }
        }
        for a in 0..q {
            for bb in 0..a {
                mz[bb + a * q] = mz[a + bb * q];
            }
        }
        let pw = pw2[rows[0]];
        // sys = I + A M, rhs = A c, A = T2 / pw
        for a in 0..q {
            let mut acc = 0.0;
            for k in 0..q {
                acc += t2[a + k * q] * c[k];
            }
            rhs[a] = acc / pw;
            for bb in 0..q {
                let mut acc = 0.0;
                for k in 0..q {
                    acc += t2[a + k * q] * mz[k + bb * q];
                }
                sys[a + bb * q] = acc / pw + if a == bb { 1.0 } else { 0.0 };
            }
        }
        let u = lu_solve(&sys, q, &rhs, 1)?;
        if u.iter().any(|v| !v.is_finite()) {
            return None;
        }
        let sc = pw.sqrt();
        for &i in rows {
            let mut acc = 0.0;
            for a in 0..q {
                acc += z[i + a * n] * u[a];
            }
            rp[i] = acc * sc;
        }
    }
    Some(rp)
}
