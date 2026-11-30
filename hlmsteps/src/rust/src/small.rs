// Fixed-size linear algebra for the per-unit work (Q = number of random effects at a
// level, 1 to 3). With the size a compile-time constant (const generics) the matrices
// live on the stack, every loop has a known trip count that the compiler unrolls, and
// no index can be out of bounds, so no bounds checks are emitted. Matrices are
// row-major arrays, m[i][j] = row i, column j.

pub type V<const Q: usize> = [f64; Q];
pub type M<const Q: usize> = [[f64; Q]; Q];

#[inline(always)]
pub fn zero_m<const Q: usize>() -> M<Q> {
    [[0.0; Q]; Q]
}

#[inline(always)]
pub fn dot<const Q: usize>(a: &V<Q>, b: &V<Q>) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// x' A x
#[inline(always)]
pub fn quad<const Q: usize>(a: &M<Q>, x: &V<Q>) -> f64 {
    let mut s = 0.0;
    for i in 0..Q {
        s += x[i] * dot(&a[i], x);
    }
    s
}

/// A x
#[inline(always)]
pub fn matvec<const Q: usize>(a: &M<Q>, x: &V<Q>) -> V<Q> {
    std::array::from_fn(|i| dot(&a[i], x))
}

/// lower Cholesky factor L (L L' = A); None unless A is positive definite
#[inline]
pub fn chol<const Q: usize>(a: &M<Q>) -> Option<M<Q>> {
    let mut l = zero_m::<Q>();
    for j in 0..Q {
        let mut s = a[j][j];
        for k in 0..j {
            s -= l[j][k] * l[j][k];
        }
        if !(s > 0.0) || !s.is_finite() {
            return None;
        }
        let d = s.sqrt();
        l[j][j] = d;
        for i in (j + 1)..Q {
            let mut t = a[i][j];
            for k in 0..j {
                t -= l[i][k] * l[j][k];
            }
            l[i][j] = t / d;
        }
    }
    Some(l)
}

/// solve L x = b
#[inline]
pub fn fsolve<const Q: usize>(l: &M<Q>, b: &V<Q>) -> V<Q> {
    let mut x = *b;
    for i in 0..Q {
        let mut s = x[i];
        for k in 0..i {
            s -= l[i][k] * x[k];
        }
        x[i] = s / l[i][i];
    }
    x
}

/// solve L' x = b
#[inline]
pub fn bsolve_t<const Q: usize>(l: &M<Q>, b: &V<Q>) -> V<Q> {
    let mut x = *b;
    for i in (0..Q).rev() {
        let mut s = x[i];
        for k in (i + 1)..Q {
            s -= l[k][i] * x[k];
        }
        x[i] = s / l[i][i];
    }
    x
}

/// solve A x = b given A's lower Cholesky factor
#[inline]
pub fn chol_solve<const Q: usize>(l: &M<Q>, b: &V<Q>) -> V<Q> {
    bsolve_t(l, &fsolve(l, b))
}

/// A^-1 from A's lower Cholesky factor
#[inline]
pub fn chol_inv<const Q: usize>(l: &M<Q>) -> M<Q> {
    let mut inv = zero_m::<Q>();
    for j in 0..Q {
        let mut e = [0.0; Q];
        e[j] = 1.0;
        let c = chol_solve(l, &e);
        for i in 0..Q {
            inv[i][j] = c[i];
        }
    }
    inv
}

/// (L')^-1, the upper-triangular square root of A^-1 used to place quadrature nodes
#[inline]
pub fn inv_lt<const Q: usize>(l: &M<Q>) -> M<Q> {
    let mut out = zero_m::<Q>();
    for j in 0..Q {
        let mut e = [0.0; Q];
        e[j] = 1.0;
        let c = bsolve_t(l, &e);
        for i in 0..Q {
            out[i][j] = c[i];
        }
    }
    out
}

#[inline(always)]
pub fn log_diag<const Q: usize>(l: &M<Q>) -> f64 {
    (0..Q).map(|i| l[i][i].ln()).sum()
}

/// read a column-major q x q slice into a fixed-size matrix
#[inline]
pub fn from_cm<const Q: usize>(a: &[f64]) -> M<Q> {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i + j * Q]))
}
