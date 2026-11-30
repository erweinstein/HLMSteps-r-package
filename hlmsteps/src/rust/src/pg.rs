// Polya-Gamma draws PG(b, c) (Polson, Scott & Windle, 2013), by Devroye's
// alternating-series method with truncation point 0.64, as rpolyagamma() in
// R/polyagamma.R (one draw at a time here rather than vectorised; same proposal,
// acceptance rule and series), using R's random number generator.

use crate::rng::{log_pnorm, Rng};
use std::f64::consts::PI;

const T: f64 = 0.64;

#[inline]
fn acoef(n: f64, x: f64) -> f64 {
    if x > T {
        PI * (n + 0.5) * (-(n + 0.5).powi(2) * PI * PI * x / 2.0).exp()
    } else {
        (2.0 / PI / x).powf(1.5) * PI * (n + 0.5) * (-2.0 * (n + 0.5).powi(2) / x).exp()
    }
}

#[inline]
fn mass_texp(z: f64) -> f64 {
    let fz = PI * PI / 8.0 + z * z / 2.0;
    let b = (1.0 / T).sqrt() * (T * z - 1.0);
    let a = -(1.0 / T).sqrt() * (T * z + 1.0);
    let x0 = fz.ln() + fz * T;
    let xb = x0 - z + log_pnorm(b);
    let xa = x0 + z + log_pnorm(a);
    1.0 / (1.0 + 4.0 / PI * (xb.exp() + xa.exp()))
}

/// inverse-Gaussian(1/z, 1) truncated to (0, T)
fn rtigauss<R: Rng>(z: f64, rng: &mut R) -> f64 {
    let mu = 1.0 / z.max(1e-12);
    if mu > T {
        loop {
            let e1 = rng.exp();
            let e2 = rng.exp();
            let ok = e1 * e1 <= 2.0 * e2 / T;
            let xs = T / (1.0 + T * e1).powi(2);
            let u = rng.unif();
            if ok && u <= (-0.5 * z * z * xs).exp() {
                return xs;
            }
        }
    } else {
        loop {
            let yy = rng.norm().powi(2);
            let mut xs = mu + 0.5 * mu * mu * yy - 0.5 * mu * (4.0 * mu * yy + (mu * yy).powi(2)).sqrt();
            if rng.unif() > mu / (mu + xs) {
                xs = mu * mu / xs;
            }
            if xs < T {
                return xs;
            }
        }
    }
}

/// one PG(1, c) draw
pub fn rpg1<R: Rng>(c: f64, rng: &mut R) -> f64 {
    let z = c.abs() / 2.0;
    let fz = PI * PI / 8.0 + z * z / 2.0;
    let pm = mass_texp(z);
    loop {
        let x = if rng.unif() < pm { T + rng.exp() / fz } else { rtigauss(z, rng) };
        let mut s = acoef(0.0, x);
        let u = rng.unif() * s;
        let mut k = 0u32;
        loop {
            k += 1;
            let a = acoef(k as f64, x);
            if k % 2 == 1 {
                s -= a;
                if u <= s {
                    return 0.25 * x;
                }
            } else {
                s += a;
                if u > s {
                    break;
                }
            }
            if k > 200 {
                break;
            }
        }
    }
}

/// PG(b, c) for integer b >= 1: the sum of b PG(1, c) draws
pub fn rpg<R: Rng>(b: i32, c: f64, rng: &mut R) -> f64 {
    let mut s = 0.0;
    for _ in 0..b.max(1) {
        s += rpg1(c, rng);
    }
    s
}
