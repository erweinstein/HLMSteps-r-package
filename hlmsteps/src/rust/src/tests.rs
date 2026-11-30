// Unit tests of the pure-Rust building blocks (Nov 22), run with `cargo test --release --offline`
// in src/rust. They need no R session: everything here uses the crate's own xoshiro256++
// generator. The samplers as a whole are tested from R (tests/testthat) and by
// simulation-based calibration.

use crate::la;
use crate::rng::{rgamma, Rng, Xoshiro};
use crate::small;

/// a random symmetric positive-definite n x n matrix (column-major): B B' + n I
fn spd(n: usize, rng: &mut Xoshiro) -> Vec<f64> {
    let b: Vec<f64> = (0..n * n).map(|_| rng.norm()).collect();
    let mut a = vec![0.0; n * n];
    for j in 0..n {
        for i in 0..n {
            a[i + j * n] = (0..n).map(|k| b[i + k * n] * b[j + k * n]).sum::<f64>() + if i == j { n as f64 } else { 0.0 };
        }
    }
    a
}

fn max_abs_diff(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
}

#[test]
fn xoshiro_is_reproducible_and_seed_dependent() {
    let (mut a, mut b, mut c) = (Xoshiro::new(42), Xoshiro::new(42), Xoshiro::new(43));
    let va: Vec<f64> = (0..100).map(|_| a.unif()).collect();
    let vb: Vec<f64> = (0..100).map(|_| b.unif()).collect();
    let vc: Vec<f64> = (0..100).map(|_| c.unif()).collect();
    assert_eq!(va, vb);
    assert_ne!(va, vc);
}

#[test]
fn uniforms_are_strictly_inside_the_unit_interval_with_the_right_moments() {
    let mut r = Xoshiro::new(1);
    let n = 200_000;
    let v: Vec<f64> = (0..n).map(|_| r.unif()).collect();
    assert!(v.iter().all(|&u| u > 0.0 && u < 1.0));
    let m = v.iter().sum::<f64>() / n as f64;
    let var = v.iter().map(|u| (u - m).powi(2)).sum::<f64>() / n as f64;
    // SEs: 0.29 / sqrt(n) = 0.00065 for the mean; about 0.0002 for the variance
    assert!((m - 0.5).abs() < 0.004, "mean {m}");
    assert!((var - 1.0 / 12.0).abs() < 0.002, "variance {var}");
}

#[test]
fn normals_have_mean_0_variance_1_and_no_skew() {
    let mut r = Xoshiro::new(2);
    let n = 200_000;
    let v: Vec<f64> = (0..n).map(|_| r.norm()).collect();
    let m = v.iter().sum::<f64>() / n as f64;
    let var = v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / n as f64;
    let sk = v.iter().map(|x| (x - m).powi(3)).sum::<f64>() / n as f64;
    assert!(m.abs() < 0.012, "mean {m}");
    assert!((var - 1.0).abs() < 0.02, "variance {var}");
    assert!(sk.abs() < 0.03, "third moment {sk}");
}

#[test]
fn gamma_draws_have_the_right_mean_and_variance() {
    let mut r = Xoshiro::new(3);
    let n = 100_000;
    for &(shape, rate) in &[(0.3, 2.0), (1.0, 1.0), (4.5, 0.5), (50.0, 10.0)] {
        let v: Vec<f64> = (0..n).map(|_| rgamma(shape, rate, &mut r)).collect();
        assert!(v.iter().all(|&x| x > 0.0 && x.is_finite()));
        let m = v.iter().sum::<f64>() / n as f64;
        let var = v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / n as f64;
        let (em, ev) = (shape / rate, shape / (rate * rate));
        assert!((m - em).abs() < 5.0 * (ev / n as f64).sqrt(), "shape {shape}: mean {m} vs {em}");
        assert!((var / ev - 1.0).abs() < 0.06, "shape {shape}: variance {var} vs {ev}");
    }
}

#[test]
fn gamma_with_an_invalid_shape_or_rate_is_nan_not_a_crash() {
    let mut r = Xoshiro::new(4);
    assert!(rgamma(0.0, 1.0, &mut r).is_nan());
    assert!(rgamma(-3.0, 1.0, &mut r).is_nan());
    assert!(rgamma(2.0, 0.0, &mut r).is_nan());
    assert!(rgamma(f64::NAN, 1.0, &mut r).is_nan());
}

#[test]
fn dense_cholesky_solve_and_inverse_agree() {
    let mut r = Xoshiro::new(5);
    for n in 1..=8 {
        let a = spd(n, &mut r);
        let l = la::chol_lower(&a, n).expect("positive definite");
        // L L' = A
        let llt: Vec<f64> = (0..n * n).map(|t| (0..n).map(|k| l[t % n + k * n] * l[t / n + k * n]).sum()).collect();
        assert!(max_abs_diff(&llt, &a) < 1e-10 * n as f64);
        // the buffer version gives the same factor, bit for bit
        let mut l2 = Vec::new();
        assert!(la::chol_lower_into(&a, n, &mut l2));
        assert_eq!(l, l2);
        // A x = b
        let b: Vec<f64> = (0..n).map(|_| r.norm()).collect();
        let mut x = b.clone();
        la::chol_solve(&l, n, &mut x);
        let ax: Vec<f64> = (0..n).map(|i| (0..n).map(|j| a[i + j * n] * x[j]).sum()).collect();
        assert!(max_abs_diff(&ax, &b) < 1e-10);
        // the LU solve agrees
        let xl = la::lu_solve(&a, n, &b, 1).expect("nonsingular");
        assert!(max_abs_diff(&xl, &x) < 1e-10);
        // A A^-1 = I
        let ai = la::chol_inverse(&l, n);
        let prod = la::matmul(&a, n, n, &ai, n);
        let eye: Vec<f64> = (0..n * n).map(|t| if t % n == t / n { 1.0 } else { 0.0 }).collect();
        assert!(max_abs_diff(&prod, &eye) < 1e-10);
    }
}

#[test]
fn cholesky_refuses_matrices_that_are_not_positive_definite() {
    let a = [1.0, 2.0, 2.0, 1.0]; // eigenvalues 3 and -1
    assert!(la::chol_lower(&a, 2).is_none());
    let mut l = Vec::new();
    assert!(!la::chol_lower_into(&a, 2, &mut l));
    assert!(la::chol_lower(&[f64::NAN], 1).is_none());
}

#[test]
fn symmetric_eigen_reconstructs_the_matrix() {
    let mut r = Xoshiro::new(6);
    for n in 1..=5 {
        let a = spd(n, &mut r);
        let (val, vec) = la::sym_eigen(&a, n);
        let back: Vec<f64> = (0..n * n).map(|t| (0..n).map(|k| vec[t % n + k * n] * val[k] * vec[t / n + k * n]).sum()).collect();
        assert!(max_abs_diff(&back, &a) < 1e-9 * n as f64);
    }
}

/// the const-generic (stack) versions in small.rs against the slice versions in la.rs
fn small_matches_la<const Q: usize>(rng: &mut Xoshiro) {
    let a = spd(Q, rng);
    let am = small::from_cm::<Q>(&a);
    let ls = small::chol(&am).expect("positive definite");
    let ll = la::chol_lower(&a, Q).unwrap();
    for i in 0..Q {
        for j in 0..Q {
            assert!((ls[i][j] - ll[i + j * Q]).abs() < 1e-12);
        }
    }
    let b: [f64; Q] = std::array::from_fn(|_| rng.norm());
    let xs = small::chol_solve(&ls, &b);
    let mut xl = b.to_vec();
    la::chol_solve(&ll, Q, &mut xl);
    assert!(max_abs_diff(&xs, &xl) < 1e-12);
    let is = small::chol_inv(&ls);
    let il = la::chol_inverse(&ll, Q);
    for i in 0..Q {
        for j in 0..Q {
            assert!((is[i][j] - il[i + j * Q]).abs() < 1e-12);
        }
    }
    let ld: f64 = (0..Q).map(|i| ll[i + i * Q].ln()).sum();
    assert!((small::log_diag(&ls) - ld).abs() < 1e-12);
}

#[test]
fn stack_matrices_match_the_slice_versions() {
    let mut r = Xoshiro::new(7);
    small_matches_la::<1>(&mut r);
    small_matches_la::<2>(&mut r);
    small_matches_la::<3>(&mut r);
    small_matches_la::<4>(&mut r);
    small_matches_la::<6>(&mut r);
}

#[test]
fn inverse_wishart_draws_have_mean_s_over_df_minus_q_minus_1() {
    let mut r = Xoshiro::new(8);
    let (q, df, n) = (2usize, 8.0, 40_000);
    let s = [2.0, 0.5, 0.5, 1.0];
    let mut mean = [0.0; 4];
    for _ in 0..n {
        let w = crate::sampler::riwish(df, &s, q, &mut r).expect("draw");
        for t in 0..4 {
            mean[t] += w[t] / n as f64;
        }
    }
    let want: Vec<f64> = s.iter().map(|v| v / (df - q as f64 - 1.0)).collect();
    assert!(max_abs_diff(&mean, &want) < 0.02, "mean {mean:?} vs {want:?}");
}
