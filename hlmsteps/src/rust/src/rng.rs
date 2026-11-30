// R's own random number generator, so that set.seed() governs the Rust draws
// exactly as it governs rnorm() and runif(). Only call these from R's main thread.

extern "C" {
    fn unif_rand() -> f64;
    fn norm_rand() -> f64;
    fn exp_rand() -> f64;
    fn Rf_pnorm5(x: f64, mu: f64, sigma: f64, lower_tail: i32, log_p: i32) -> f64;
}

/// A source of uniform, standard normal and standard exponential draws: R's own
/// generator (RngScope, main thread only) or a per-chain stream (Xoshiro).
pub trait Rng {
    fn unif(&mut self) -> f64;
    fn norm(&mut self) -> f64;
    fn exp(&mut self) -> f64;
}

/// Holds R's RNG state for the duration of a computation (GetRNGstate on
/// creation, PutRNGstate when dropped, also on an early return or panic).
pub struct RngScope;

impl RngScope {
    pub fn new() -> Self {
        unsafe { extendr_api::GetRNGstate() };
        RngScope
    }
}

impl Rng for RngScope {
    #[inline]
    fn unif(&mut self) -> f64 {
        unsafe { unif_rand() }
    }
    #[inline]
    fn norm(&mut self) -> f64 {
        unsafe { norm_rand() }
    }
    #[inline]
    fn exp(&mut self) -> f64 {
        unsafe { exp_rand() }
    }
}

impl Drop for RngScope {
    fn drop(&mut self) {
        unsafe { extendr_api::PutRNGstate() };
    }
}

/// log Phi(x), as pnorm(x, log.p = TRUE)
#[inline]
pub fn log_pnorm(x: f64) -> f64 {
    unsafe { Rf_pnorm5(x, 0.0, 1.0, 1, 1) }
}

/// xoshiro256++ (Blackman & Vigna), one independent stream per chain, seeded by
/// SplitMix64 from a 64-bit seed that R draws (so set.seed() fixes every chain, and
/// the draws don't depend on how many threads run the chains).
pub struct Xoshiro {
    s: [u64; 4],
    spare: Option<f64>,
}

impl Xoshiro {
    pub fn new(seed: u64) -> Self {
        let mut z = seed;
        let mut s = [0u64; 4];
        for v in s.iter_mut() {
            z = z.wrapping_add(0x9E3779B97F4A7C15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
            *v = x ^ (x >> 31);
        }
        Xoshiro { s, spare: None }
    }
    #[inline]
    fn next_u64(&mut self) -> u64 {
        let s = &mut self.s;
        let r = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        r
    }
}

impl Rng for Xoshiro {
    /// uniform on (0, 1), never 0 or 1
    #[inline]
    fn unif(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) * (1.0 / 9007199254740992.0)
    }
    /// Marsaglia's polar method (exact), keeping the second deviate
    #[inline]
    fn norm(&mut self) -> f64 {
        if let Some(v) = self.spare.take() {
            return v;
        }
        loop {
            let u = 2.0 * self.unif() - 1.0;
            let v = 2.0 * self.unif() - 1.0;
            let s = u * u + v * v;
            if s < 1.0 && s > 0.0 {
                let f = (-2.0 * s.ln() / s).sqrt();
                self.spare = Some(v * f);
                return u * f;
            }
        }
    }
    #[inline]
    fn exp(&mut self) -> f64 {
        -self.unif().ln()
    }
}

/// Gamma(shape, rate) by Marsaglia & Tsang (2000); shape < 1 by Gamma(shape + 1) U^(1/shape)
pub fn rgamma<R: Rng>(shape: f64, rate: f64, rng: &mut R) -> f64 {
    // a shape <= 0 (or NaN) has no gamma distribution; without this check a negative shape
    // would recurse below until the stack overflowed, which R cannot catch
    if !(shape > 0.0) || !(rate > 0.0) {
        return f64::NAN;
    }
    if shape < 1.0 {
        let u = rng.unif();
        return rgamma(shape + 1.0, rate, rng) * u.powf(1.0 / shape);
    }
    let d = shape - 1.0 / 3.0;
    let c = 1.0 / (9.0 * d).sqrt();
    loop {
        let x = rng.norm();
        let v = 1.0 + c * x;
        if v <= 0.0 {
            continue;
        }
        let v = v * v * v;
        let u = rng.unif();
        if u < 1.0 - 0.0331 * x * x * x * x || u.ln() < 0.5 * x * x + d * (1.0 - v + v.ln()) {
            return d * v / rate;
        }
    }
}
