// HMLM2's ML deviance from the missing-data-pattern sums (Nov 22). R's twin is
// .hm_dev_pat() in R/hmlm.R.
//
// For each level-3 unit k the R side has summed, over the unit's persons and the
// pairs (a, b) of their pattern's occasions, M_ab = z_a z_b' with z = (X, y, Z3)
// at that occasion; row r of G holds vec(M_ab) for one (unit, pattern, a, b) and
// w[r] = W_p[a, b], the inverse of the pattern's covariance. Then
//   A_k = sum_r w[r] G[r, ]     (the unit's (X, y, Z3)' D_k^-1 (X, y, Z3))
// and the level-3 random effects are added by the Woodbury identity:
//   (X, y)' V_k^-1 (X, y) = A_xy - F L S^-1 L' F',   log|V_k| = log|D_k| + log|S|,
// with F = A[xy, z], T3 = L L' and S = I + L' A[z, z] L.

use crate::la;

/// Result of the aggregation: the (p + 1) x (p + 1) matrix of quadratic forms
/// over all units (column-major) and the sum of the units' log|S|.
pub struct Agg3 {
    pub a: Vec<f64>,
    pub ld: f64,
}

#[derive(Debug)]
pub enum Agg3Error {
    /// T3 has a negative eigenvalue (outside the parameter space)
    NotPsd,
    /// S was not positive definite for some unit
    Singular,
}

/// A square root L of a positive semi-definite T (T = L L'), from its eigenvectors;
/// eigenvalues within rounding of 0 are set to 0.
fn psd_root(t: &[f64], q: usize) -> Result<Vec<f64>, Agg3Error> {
    let (val, vec) = la::sym_eigen(t, q);
    let top = val.iter().fold(0.0_f64, |m, &v| m.max(v.abs()));
    let mut l = vec![0.0; q * q];
    for (j, &v) in val.iter().enumerate() {
        if v < -1e-10 * top.max(1e-300) {
            return Err(Agg3Error::NotPsd);
        }
        let s = v.max(0.0).sqrt();
        for i in 0..q {
            l[i + j * q] = vec[i + j * q] * s;
        }
    }
    Ok(l)
}

/// g: nrow x d^2 (column-major, as R stores it), rows sorted by unit; start[k]..start[k+1]
/// are unit k's rows. d = p + 1 + q3.
pub fn agg3(g: &[f64], nrow: usize, w: &[f64], start: &[usize], d: usize, p: usize, q3: usize, t3: &[f64]) -> Result<Agg3, Agg3Error> {
    debug_assert_eq!(g.len(), nrow * d * d);
    debug_assert_eq!(w.len(), nrow);
    let iy = p + 1;
    let l = psd_root(t3, q3)?;
    let mut out = vec![0.0; iy * iy];
    let mut ld = 0.0;
    // per-unit scratch, allocated once
    let mut ak = vec![0.0; d * d];
    let mut fl = vec![0.0; iy * q3];
    let mut s = vec![0.0; q3 * q3];
    let mut pl = vec![0.0; q3 * q3];
    let mut e = vec![0.0; iy * q3];
    let mut row = vec![0.0; q3];
    for win in start.windows(2) {
        let (r0, r1) = (win[0], win[1]);
        let wk = &w[r0..r1];
        // A_k = sum_r w[r] G[r, ]: each column of G is contiguous over a unit's rows
        for (c, a) in ak.iter_mut().enumerate() {
            let col = &g[c * nrow + r0..c * nrow + r1];
            *a = col.iter().zip(wk).map(|(x, y)| x * y).sum();
        }
        let at = |i: usize, j: usize| ak[i + j * d];
        // P L, with P = A[z, z]
        for j in 0..q3 {
            for i in 0..q3 {
                pl[i + j * q3] = (0..q3).map(|m| at(iy + i, iy + m) * l[m + j * q3]).sum();
            }
        }
        // S = I + L' P L
        for j in 0..q3 {
            for i in 0..q3 {
                let v: f64 = (0..q3).map(|m| l[m + i * q3] * pl[m + j * q3]).sum();
                s[i + j * q3] = v + if i == j { 1.0 } else { 0.0 };
            }
        }
        let ls = la::chol_lower(&s, q3).ok_or(Agg3Error::Singular)?;
        ld += 2.0 * (0..q3).map(|i| ls[i + i * q3].ln()).sum::<f64>();
        // F L, with F = A[xy, z]
        for j in 0..q3 {
            for i in 0..iy {
                fl[i + j * iy] = (0..q3).map(|m| at(i, iy + m) * l[m + j * q3]).sum();
            }
        }
        // out += A_xy - (F L) S^-1 (F L)'; with S = Ls Ls', (F L) S^-1 (F L)' = E E', E = (F L) Ls^-T
        for i in 0..iy {
            // row i of E solves Ls e_i = (F L)[i, ]'
            for j in 0..q3 {
                row[j] = fl[i + j * iy];
            }
            la::fsolve(&ls, q3, &mut row);
            for j in 0..q3 {
                e[i + j * iy] = row[j];
            }
        }
        for j in 0..iy {
            for i in 0..iy {
                let corr: f64 = (0..q3).map(|m| e[i + m * iy] * e[j + m * iy]).sum();
                out[i + j * iy] += at(i, j) - corr;
            }
        }
    }
    Ok(Agg3 { a: out, ld })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One unit, one row: A = G; with T3 = 0 the result is A_xy and ld = 0.
    #[test]
    fn zero_t3_gives_a_xy() {
        let (p, q3) = (1, 1);
        let d = p + 1 + q3;
        // M = z z' with z = (2, 3, 1)
        let z = [2.0, 3.0, 1.0];
        let g: Vec<f64> = (0..d * d).map(|c| z[c % d] * z[c / d]).collect();
        let r = agg3(&g, 1, &[1.0], &[0, 1], d, p, q3, &[0.0]).unwrap();
        assert_eq!(r.a, vec![4.0, 6.0, 6.0, 9.0]);
        assert_eq!(r.ld, 0.0);
    }

    /// Against the direct formula for one unit with a scalar level-3 effect:
    /// V = D + t z z', so x'V^-1 x = x'D^-1 x - t (x'D^-1 z)^2 / (1 + t z'D^-1 z).
    #[test]
    fn woodbury_scalar() {
        let (p, q3) = (1, 1);
        let d = 3;
        let z = [2.0, 3.0, 1.0];
        let g: Vec<f64> = (0..d * d).map(|c| z[c % d] * z[c / d]).collect();
        let t = 0.5;
        let r = agg3(&g, 1, &[1.0], &[0, 1], d, p, q3, &[t]).unwrap();
        let (xz, yz, zz) = (z[0] * z[2], z[1] * z[2], z[2] * z[2]);
        let den = 1.0 + t * zz;
        let want = [z[0] * z[0] - t * xz * xz / den, z[0] * z[1] - t * xz * yz / den];
        assert!((r.a[0] - want[0]).abs() < 1e-12 && (r.a[1] - want[1]).abs() < 1e-12);
        assert!((r.ld - den.ln()).abs() < 1e-12);
    }

    #[test]
    fn negative_t3_is_refused() {
        let g = vec![1.0; 9];
        assert!(matches!(agg3(&g, 1, &[1.0], &[0, 1], 3, 1, 1, &[-1.0]), Err(Agg3Error::NotPsd)));
    }
}
