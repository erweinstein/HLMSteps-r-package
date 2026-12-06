// Generalized linear mixed models through "channels" (Dec 6, 2026): the outcome's
// log-likelihood depends on a few linear predictors per observation, its channels (one for a
// binary or Poisson outcome; the two cumulative arguments around the observed category for an
// ordinal one; one per non-reference category for a nominal one; log mu and log alpha for the
// negative binomial; log mu and the logit of a structural zero, and log alpha, for zero-inflated
// counts). Channel k of observation i is c0 + Jf theta_fixed + Jv v, with v the level-2 unit's
// random effects, so a family needs only its log-likelihood and first and second derivatives in
// its channels (Hedeker & Gibbons, 1994, 2006; Hedeker, 2003; Hall, 2000; the SuperMix manual,
// Hedeker, Gibbons, du Toit & Cheng, 2008).
//
// The marginal likelihood is computed by adaptive Gauss-Hermite quadrature centred at each
// unit's posterior mode, scaled by the Cholesky factor of the inverse of minus the log
// posterior's Hessian there (Pinheiro & Bates, 1995; points = 1 is the Laplace approximation).
// Its gradient and Hessian in (theta_fixed, vech Phi) follow Louis' identity with the nodes
// held fixed, d2 log f/dt dt' = E[H] + E[s s'] - E[s] E[s]'. The fit maximizes over (theta_fixed,
// the lower Cholesky factor of Phi) by Newton steps with step halving and a Levenberg-Marquardt
// shift when the Hessian isn't negative definite.
//
// This file is the same in hlmsteps' Rust core and the HLMSteps engine (hlmcore), and
// self-contained, so the two compute the same numbers.

#![allow(clippy::too_many_arguments, clippy::needless_range_loop)]

// ------------------------------------------------------------------ special functions

pub fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

pub fn ln_gamma(x: f64) -> f64 {
    if x == x.floor() && (1.0..=171.0).contains(&x) {
        let mut s = 0.0;
        let mut k = 2.0;
        while k < x {
            s += f64::ln(k);
            k += 1.0;
        }
        return s;
    }
    const G: f64 = 7.0;
    const C: [f64; 9] = [
        0.999_999_999_999_809_9, 676.520_368_121_885_1, -1_259.139_216_722_402_8, 771.323_428_777_653_1, -176.615_029_162_140_6, 12.507_343_278_686_905, -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6, 1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        let pi = std::f64::consts::PI;
        return (pi / (pi * x).sin()).abs().ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + G + 0.5;
    for (i, &ci) in C.iter().enumerate().skip(1) {
        a += ci / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

pub fn digamma(mut x: f64) -> f64 {
    let mut r = 0.0;
    while x < 6.0 {
        r -= 1.0 / x;
        x += 1.0;
    }
    let f = 1.0 / (x * x);
    r + x.ln() - 0.5 / x - f * (1.0 / 12.0 - f * (1.0 / 120.0 - f * (1.0 / 252.0 - f * (1.0 / 240.0 - f * (1.0 / 132.0)))))
}

pub fn trigamma(mut x: f64) -> f64 {
    let mut r = 0.0;
    while x < 6.0 {
        r += 1.0 / (x * x);
        x += 1.0;
    }
    let f = 1.0 / (x * x);
    r + 1.0 / x + f / 2.0 + f / x * (1.0 / 6.0 - f * (1.0 / 30.0 - f * (1.0 / 42.0 - f * (1.0 / 30.0 - f * 5.0 / 66.0))))
}

// ------------------------------------------------------------------ families

/// Link functions of binary and ordinal outcomes
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Link {
    Logit,
    Probit,
    Cloglog,
}

const LN_SQRT_2PI: f64 = 0.918_938_533_204_672_8;

// the normal distribution function (W. J. Cody's rational approximations, as R's pnorm)
const SQRT_32: f64 = 5.656_854_249_492_381;
const ONE_SQRT_2PI: f64 = 0.398_942_280_401_432_7;

/// (log Phi(x), log(1 - Phi(x)))
fn log_pnorm_both(x: f64) -> (f64, f64) {
    let a = [2.235_252_035_460_683_9, 161.028_231_068_555_88, 1_067.689_485_460_370_9, 18_154.981_253_343_561, 0.065_682_337_918_207_449];
    let b = [47.202_581_904_688_24, 976.098_551_737_776_7, 10_260.932_208_618_978, 45_507.789_335_026_73];
    let c = [
        0.398_941_512_088_134_67, 8.883_149_794_388_376, 93.506_656_132_177_86, 597.270_276_394_800_3, 2_494.537_585_290_372_7, 6_848.190_450_536_282, 11_602.651_437_647_35, 9_842.714_838_383_978,
        1.076_557_677_372_019_2e-8,
    ];
    let d = [22.266_688_044_328_116, 235.387_901_782_625, 1_519.377_599_407_554_8, 6_485.558_298_266_761, 18_615.571_640_885_098, 34_900.952_721_145_98, 38_912.003_286_093_27, 19_685.429_676_859_99];
    let p = [0.215_898_534_057_957, 0.127_401_161_160_247_36, 0.022_235_277_870_649_807, 0.001_421_619_193_227_893_5, 2.911_287_495_116_879e-5, 0.023_073_441_764_940_173];
    let q = [1.284_260_096_144_911_2, 0.468_238_212_480_865_1, 0.065_988_137_868_928_55, 0.003_782_396_332_027_582_4, 7.297_515_550_839_662e-5];
    if x.is_nan() {
        return (f64::NAN, f64::NAN);
    }
    let y = x.abs();
    let eps = f64::EPSILON * 0.5;
    if y <= 0.674_489_75 {
        let (mut xnum, mut xden) = (0.0, 0.0);
        if y > eps {
            let xsq = x * x;
            xnum = a[4] * xsq;
            xden = xsq;
            for i in 0..3 {
                xnum = (xnum + a[i]) * xsq;
                xden = (xden + b[i]) * xsq;
            }
        }
        let temp = x * (xnum + a[3]) / (xden + b[3]);
        return ((0.5 + temp).ln(), (0.5 - temp).ln());
    }
    // the upper tail of |x| (small), then swap for x > 0
    let (lsmall, lbig) = if y <= SQRT_32 {
        let mut xnum = c[8] * y;
        let mut xden = y;
        for i in 0..7 {
            xnum = (xnum + c[i]) * y;
            xden = (xden + d[i]) * y;
        }
        let temp = (xnum + c[7]) / (xden + d[7]);
        let xsq = (y * 16.0).trunc() / 16.0;
        let del = (y - xsq) * (y + xsq);
        let l = -xsq * xsq * 0.5 - del * 0.5 + temp.ln();
        (l, (-(l.exp())).ln_1p())
    } else {
        let xsq = 1.0 / (x * x);
        let mut xnum = p[5] * xsq;
        let mut xden = xsq;
        for i in 0..4 {
            xnum = (xnum + p[i]) * xsq;
            xden = (xden + q[i]) * xsq;
        }
        let mut temp = xsq * (xnum + p[4]) / (xden + q[4]);
        temp = (ONE_SQRT_2PI - temp) / y;
        let xs = (x * 16.0).trunc() / 16.0;
        let del = (x - xs) * (x + xs);
        let l = -xs * xs * 0.5 - del * 0.5 + temp.ln();
        (l, (-(l.exp())).ln_1p())
    };
    if x > 0.0 {
        (lbig, lsmall)
    } else {
        (lsmall, lbig)
    }
}

/// log Phi(x)
fn log_pnorm(x: f64) -> f64 {
    log_pnorm_both(x).0
}

/// log f(x) of the link's distribution and f'(x)/f(x)
fn log_dens(link: Link, x: f64) -> (f64, f64) {
    match link {
        Link::Logit => {
            let lf = -softplus(-x) - softplus(x);
            let p = 1.0 / (1.0 + (-x).exp());
            (lf, 1.0 - 2.0 * p)
        }
        Link::Probit => (-0.5 * x * x - LN_SQRT_2PI, -x),
        Link::Cloglog => (x - x.exp(), 1.0 - x.exp()),
    }
}

/// log F(x), d/dx, d2/dx2
pub fn lcdf(link: Link, x: f64) -> (f64, f64, f64) {
    match link {
        Link::Logit => {
            let p = 1.0 / (1.0 + (-x).exp());
            (-softplus(-x), 1.0 - p, -p * (1.0 - p))
        }
        Link::Probit => {
            let lp = log_pnorm(x);
            let r = (-0.5 * x * x - LN_SQRT_2PI - lp).exp();
            (lp, r, -r * (x + r))
        }
        Link::Cloglog => {
            let t = x.exp();
            if t < 1e-300 {
                return (x, 1.0, 0.0);
            }
            let em = t.exp_m1();
            let lf = (-(-t).exp_m1()).ln();
            if !em.is_finite() {
                return (lf, 0.0, 0.0);
            }
            let g = t / em;
            (lf, g, t * (em - t * t.exp()) / (em * em))
        }
    }
}

/// log(1 - F(x)), d/dx, d2/dx2
pub fn lsurv(link: Link, x: f64) -> (f64, f64, f64) {
    match link {
        Link::Logit | Link::Probit => {
            let (a, b, c) = lcdf(link, -x);
            (a, -b, c)
        }
        Link::Cloglog => {
            let t = x.exp();
            (-t, -t, -t)
        }
    }
}

/// log(F(hi) - F(lo)) and its derivatives in (hi, lo): value, [d_hi, d_lo], [hh, hl, ll]
pub fn ldiff(link: Link, hi: f64, lo: f64) -> (f64, [f64; 2], [f64; 3]) {
    let (lfh, lsh) = (lcdf(link, hi).0, lsurv(link, hi).0);
    let (lfl, lsl) = (lcdf(link, lo).0, lsurv(link, lo).0);
    let lp = if hi + lo < 0.0 { lfh + (-(lfl - lfh).exp()).ln_1p() } else { lsl + (-(lsh - lsl).exp()).ln_1p() };
    let (dh, gh) = log_dens(link, hi);
    let (dl, gl) = log_dens(link, lo);
    let a = (dh - lp).exp();
    let b = (dl - lp).exp();
    (lp, [a, -b], [gh * a - a * a, a * b, -gl * b - b * b])
}

/// The outcome distributions, each in its channels
#[derive(Clone, Debug, PartialEq)]
pub enum Family {
    /// y successes out of n trials, P(success) = F(eta): channel 0 = eta
    Binary(Link),
    /// cumulative model P(R <= m) = F(eta + delta_m): channel 0 = the upper argument, 1 = the lower
    Ordinal(Link),
    /// channel 0 = log mu
    Poisson,
    /// baseline-category logits: channel c = log(P(category c + 1) / P(reference)); y = 0 is the reference
    Nominal,
    /// negative binomial, variance mu + alpha mu^2: channels log mu, log alpha
    NegBin,
    /// zero-inflated Poisson: channels log mu, logit pi (pi = P(structural zero))
    Zip,
    /// zero-inflated negative binomial: channels log mu, logit pi, log alpha
    Zinb,
}

/// kind codes of ordinal observations: which cumulative arguments the probability uses
pub const ORD_LOW: u8 = 0;
#[allow(dead_code)]
pub const ORD_MID: u8 = 1;
pub const ORD_TOP: u8 = 2;

/// the negative binomial log-likelihood at (eta = log mu, s = log alpha) and its derivatives:
/// (l, l_e, l_s, l_ee, l_es, l_ss)
pub fn nb_ll(y: f64, eta: f64, s: f64) -> [f64; 6] {
    let (mu, a) = (eta.exp(), s.exp());
    let r = 1.0 / a;
    let am = a * mu;
    let lp = am.ln_1p();
    let (d0, d1) = (digamma(y + r) - digamma(r), trigamma(y + r) - trigamma(r));
    let l = ln_gamma(y + r) - ln_gamma(r) - ln_gamma(y + 1.0) + y * (s + eta) - (y + r) * lp;
    let le = (y - mu) / (1.0 + am);
    let lee = -mu * (1.0 + a * y) / ((1.0 + am) * (1.0 + am));
    let la = -d0 / (a * a) + y / a + lp / (a * a) - (y + r) * mu / (1.0 + am);
    let laa = d1 / a.powi(4) + 2.0 * d0 / a.powi(3) - y / (a * a) - 2.0 * lp / a.powi(3) + 2.0 * mu / (a * a * (1.0 + am)) + (y + r) * mu * mu / ((1.0 + am) * (1.0 + am));
    let les = -a * mu * (y - mu) / ((1.0 + am) * (1.0 + am));
    [l, le, a * la, lee, les, a * a * laa + a * la]
}

fn logaddexp(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    if m == f64::NEG_INFINITY {
        return m;
    }
    m + ((a - m).exp() + (b - m).exp()).ln()
}

/// A zero of a zero-inflated count: log(pi + (1 - pi) e^c), pi = logistic(zeta), c the count
/// model's log P(0) with gradient cg and Hessian chh (row-major) in the count channels; the
/// derivatives come back with zeta last (index z), row-major (z + 1) x (z + 1)
fn zero_ll(zeta: f64, c: f64, cg: &[f64], chh: &[f64], z: usize, d: &mut [f64], dd: &mut [f64]) -> f64 {
    let n = z + 1;
    let pi = 1.0 / (1.0 + (-zeta).exp());
    let l0 = logaddexp(zeta, c);
    let p = (zeta - l0).exp();
    let q = 1.0 - p;
    let pq = p * q;
    let m = cg.len();
    d[z] = p - pi;
    dd[z * n + z] = pq - pi * (1.0 - pi);
    for i in 0..m {
        d[i] = q * cg[i];
        dd[i * n + z] = -pq * cg[i];
        dd[z * n + i] = -pq * cg[i];
        for j in 0..m {
            dd[i * n + j] = q * chh[i * m + j] + pq * cg[i] * cg[j];
        }
    }
    l0 - softplus(zeta)
}

impl Family {
    #[allow(dead_code)]
    pub fn channels(&self, ncat: usize) -> usize {
        match self {
            Family::Binary(_) | Family::Poisson => 1,
            Family::Ordinal(_) | Family::NegBin | Family::Zip => 2,
            Family::Zinb => 3,
            Family::Nominal => ncat.saturating_sub(1),
        }
    }
}

/// One observation's log-likelihood in its channels `ch`, with the derivatives in `d` and
/// `dd` (row-major nch x nch; both zeroed by the caller)
pub fn obs_ll(fam: &Family, y: f64, nt: f64, kind: u8, ch: &[f64], d: &mut [f64], dd: &mut [f64]) -> f64 {
    match fam {
        Family::Binary(link) => {
            let (lf, a1, a2) = lcdf(*link, ch[0]);
            let (ls, b1, b2) = lsurv(*link, ch[0]);
            let f = nt - y;
            d[0] = y * a1 + f * b1;
            dd[0] = y * a2 + f * b2;
            let lc = if nt > 1.0 { ln_gamma(nt + 1.0) - ln_gamma(y + 1.0) - ln_gamma(f + 1.0) } else { 0.0 };
            (if y > 0.0 { y * lf } else { 0.0 }) + (if f > 0.0 { f * ls } else { 0.0 }) + lc
        }
        Family::Ordinal(link) => match kind {
            ORD_LOW => {
                let (l, a, b) = lcdf(*link, ch[0]);
                d[0] = a;
                dd[0] = b;
                l
            }
            ORD_TOP => {
                let (l, a, b) = lsurv(*link, ch[1]);
                d[1] = a;
                dd[3] = b;
                l
            }
            _ => {
                let (l, g, h) = ldiff(*link, ch[0], ch[1]);
                d[0] = g[0];
                d[1] = g[1];
                dd[0] = h[0];
                dd[1] = h[1];
                dd[2] = h[1];
                dd[3] = h[2];
                l
            }
        },
        Family::Poisson => {
            let mu = ch[0].exp();
            d[0] = y - mu;
            dd[0] = -mu;
            y * ch[0] - mu - ln_gamma(y + 1.0)
        }
        Family::Nominal => {
            let k = ch.len();
            let m = ch.iter().fold(0.0f64, |m, &v| m.max(v));
            let mut s = (-m).exp();
            for &v in ch {
                s += (v - m).exp();
            }
            let lse = m + s.ln();
            let yc = y as usize;
            for c in 0..k {
                let p = (ch[c] - lse).exp();
                d[c] = (if yc == c + 1 { 1.0 } else { 0.0 }) - p;
                for e in 0..k {
                    let pe = (ch[e] - lse).exp();
                    dd[c * k + e] = -p * ((if c == e { 1.0 } else { 0.0 }) - pe);
                }
            }
            (if yc >= 1 { ch[yc - 1] } else { 0.0 }) - lse
        }
        Family::NegBin => {
            let v = nb_ll(y, ch[0], ch[1]);
            d[0] = v[1];
            d[1] = v[2];
            dd[0] = v[3];
            dd[1] = v[4];
            dd[2] = v[4];
            dd[3] = v[5];
            v[0]
        }
        Family::Zip => {
            let mu = ch[0].exp();
            if y > 0.0 {
                let pi = 1.0 / (1.0 + (-ch[1]).exp());
                d[0] = y - mu;
                dd[0] = -mu;
                d[1] = -pi;
                dd[3] = -pi * (1.0 - pi);
                y * ch[0] - mu - ln_gamma(y + 1.0) - softplus(ch[1])
            } else {
                zero_ll(ch[1], -mu, &[-mu], &[-mu], 1, d, dd)
            }
        }
        Family::Zinb => {
            // worked in the order (log mu, log alpha, logit pi), then back to the channels' order
            let (mut d3, mut h3) = ([0.0; 3], [0.0; 9]);
            let l = if y > 0.0 {
                let v = nb_ll(y, ch[0], ch[2]);
                let pi = 1.0 / (1.0 + (-ch[1]).exp());
                d3 = [v[1], v[2], -pi];
                h3 = [v[3], v[4], 0.0, v[4], v[5], 0.0, 0.0, 0.0, -pi * (1.0 - pi)];
                v[0] - softplus(ch[1])
            } else {
                let (mu, a) = (ch[0].exp(), ch[2].exp());
                let am = a * mu;
                let lp = am.ln_1p();
                let c = -lp / a;
                let ce = -mu / (1.0 + am);
                let cee = -mu / ((1.0 + am) * (1.0 + am));
                let cs = lp / a - mu / (1.0 + am);
                let ces = a * mu * mu / ((1.0 + am) * (1.0 + am));
                let css = mu / (1.0 + am) - lp / a + a * mu * mu / ((1.0 + am) * (1.0 + am));
                zero_ll(ch[1], c, &[ce, cs], &[cee, ces, ces, css], 2, &mut d3, &mut h3)
            };
            let o = [0usize, 2, 1];
            for i in 0..3 {
                d[i] = d3[o[i]];
                for j in 0..3 {
                    dd[i * 3 + j] = h3[o[i] * 3 + o[j]];
                }
            }
            l
        }
    }
}

// ------------------------------------------------------------------ small linear algebra (column-major)

pub fn chol(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let mut s = a[j + j * n];
        for k in 0..j {
            s -= l[j + k * n] * l[j + k * n];
        }
        if !(s > 0.0) || !s.is_finite() {
            return None;
        }
        let d = s.sqrt();
        l[j + j * n] = d;
        for i in (j + 1)..n {
            let mut s = a[i + j * n];
            for k in 0..j {
                s -= l[i + k * n] * l[j + k * n];
            }
            l[i + j * n] = s / d;
        }
    }
    Some(l)
}

fn chol_solve(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i + k * n] * b[k];
        }
        b[i] = s / l[i + i * n];
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in (i + 1)..n {
            s -= l[k + i * n] * b[k];
        }
        b[i] = s / l[i + i * n];
    }
}

fn chol_inv(l: &[f64], n: usize) -> Vec<f64> {
    let mut inv = vec![0.0; n * n];
    for j in 0..n {
        let mut e = vec![0.0; n];
        e[j] = 1.0;
        chol_solve(l, n, &mut e);
        inv[j * n..(j + 1) * n].copy_from_slice(&e);
    }
    inv
}

/// the symmetric eigenvalues of a (Jacobi rotations), for the Levenberg-Marquardt shift
pub fn min_eigen(a: &[f64], n: usize) -> f64 {
    let mut m = a.to_vec();
    for _ in 0..100 {
        let mut off = 0.0;
        for c in 0..n {
            for r in 0..n {
                if r != c {
                    off += m[r + c * n] * m[r + c * n];
                }
            }
        }
        if off < 1e-22 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = m[p + q * n];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let th = (m[q + q * n] - m[p + p * n]) / (2.0 * apq);
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let t = if th == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (m[k + p * n], m[k + q * n]);
                    m[k + p * n] = c * akp - s * akq;
                    m[k + q * n] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (m[p + k * n], m[q + k * n]);
                    m[p + k * n] = c * apk - s * aqk;
                    m[q + k * n] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..n).map(|i| m[i + i * n]).fold(f64::INFINITY, f64::min)
}

/// solve A x = b for symmetric A by Gaussian elimination with partial pivoting
pub fn solve_sym(a: &[f64], n: usize, b: &[f64]) -> Option<Vec<f64>> {
    let mut m = a.to_vec();
    let mut x = b.to_vec();
    for c in 0..n {
        let mut piv = c;
        for r in (c + 1)..n {
            if m[r + c * n].abs() > m[piv + c * n].abs() {
                piv = r;
            }
        }
        if m[piv + c * n].abs() < 1e-300 {
            return None;
        }
        if piv != c {
            for k in 0..n {
                m.swap(c + k * n, piv + k * n);
            }
            x.swap(c, piv);
        }
        for r in (c + 1)..n {
            let f = m[r + c * n] / m[c + c * n];
            if f == 0.0 {
                continue;
            }
            for k in c..n {
                m[r + k * n] -= f * m[c + k * n];
            }
            x[r] -= f * x[c];
        }
    }
    for c in (0..n).rev() {
        let mut s = x[c];
        for k in (c + 1)..n {
            s -= m[c + k * n] * x[k];
        }
        x[c] = s / m[c + c * n];
    }
    Some(x)
}

/// the inverse of a symmetric matrix (None if singular)
pub fn inv_sym(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut out = vec![0.0; n * n];
    for j in 0..n {
        let mut e = vec![0.0; n];
        e[j] = 1.0;
        let x = solve_sym(a, n, &e)?;
        out[j * n..(j + 1) * n].copy_from_slice(&x);
    }
    Some(out)
}

// ------------------------------------------------------------------ quadrature

/// Gauss-Hermite nodes and log weights for weight exp(-x^2) (Golub-Welsch on the Jacobi matrix,
/// by symmetric QL), nodes increasing
pub fn gauss_hermite(n: usize) -> (Vec<f64>, Vec<f64>) {
    if n == 1 {
        return (vec![0.0], vec![std::f64::consts::PI.sqrt()]);
    }
    let mut dg: Vec<f64> = vec![0.0; n];
    let mut e: Vec<f64> = (1..n).map(|k| (k as f64 / 2.0).sqrt()).collect();
    e.push(0.0);
    let mut z = vec![0.0; n * n];
    for i in 0..n {
        z[i + i * n] = 1.0;
    }
    // tql2 (eigenvalues and vectors of a symmetric tridiagonal matrix)
    for l in 0..n {
        let mut iter = 0;
        loop {
            let mut m = l;
            while m < n - 1 {
                let dd = dg[m].abs() + dg[m + 1].abs();
                if e[m].abs() <= f64::EPSILON * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            if iter > 60 {
                break;
            }
            let mut g = (dg[l + 1] - dg[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = dg[m] - dg[l] + e[l] / (g + if g >= 0.0 { r } else { -r });
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut i = m;
            while i > l {
                i -= 1;
                let mut f = s * e[i];
                let b = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    dg[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = dg[i + 1] - p;
                r = (dg[i] - g) * s + 2.0 * c * b;
                p = s * r;
                dg[i + 1] = g + p;
                g = c * r - b;
                for k in 0..n {
                    f = z[k + (i + 1) * n];
                    z[k + (i + 1) * n] = s * z[k + i * n] + c * f;
                    z[k + i * n] = c * z[k + i * n] - s * f;
                }
            }
            if r == 0.0 && i >= l {
                continue;
            }
            dg[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| dg[a].partial_cmp(&dg[b]).unwrap());
    let sp = std::f64::consts::PI.sqrt();
    let x: Vec<f64> = idx.iter().map(|&k| dg[k]).collect();
    let w: Vec<f64> = idx.iter().map(|&k| sp * z[k * n] * z[k * n]).collect();
    (x, w)
}

/// row-wise lower-triangle index pairs of a q x q matrix: (0,0), (1,0), (1,1), (2,0), ...
pub fn vech_pairs(q: usize) -> Vec<(usize, usize)> {
    let mut v = Vec::new();
    for r in 0..q {
        for s in 0..=r {
            v.push((r, s));
        }
    }
    v
}

fn unvech(phi: &[f64], q: usize) -> Vec<f64> {
    let mut m = vec![0.0; q * q];
    for (k, &(r, s)) in vech_pairs(q).iter().enumerate() {
        m[r + s * q] = phi[k];
        m[s + r * q] = phi[k];
    }
    m
}

/// log N(v; 0, Phi), with its gradient and Hessian in vech(Phi)
fn log_g(v: &[f64], minv: &[f64], ldet: f64, q: usize, pairs: &[(usize, usize)], want_h: bool, g: &mut [f64], h: &mut [f64]) -> f64 {
    let mut u = vec![0.0; q];
    for r in 0..q {
        let mut s = 0.0;
        for c in 0..q {
            s += minv[r + c * q] * v[c];
        }
        u[r] = s;
    }
    let vu: f64 = (0..q).map(|r| v[r] * u[r]).sum();
    let m = |a: usize, b: usize| minv[a + b * q];
    let np = pairs.len();
    for (k, &(r, s)) in pairs.iter().enumerate() {
        let f = if r == s { 0.5 } else { 1.0 };
        g[k] = f * (u[r] * u[s] - m(r, s));
    }
    if want_h {
        for (a, &(r, s)) in pairs.iter().enumerate() {
            let ca = if r == s { 0.5 } else { 1.0 };
            for (b, &(t, w)) in pairs.iter().enumerate().take(a + 1) {
                let cb = if t == w { 0.5 } else { 1.0 };
                let tr = m(s, t) * m(w, r) + m(s, w) * m(t, r) + m(r, t) * m(w, s) + m(r, w) * m(t, s);
                let qf = u[r] * (m(s, t) * u[w] + m(s, w) * u[t]) + u[s] * (m(r, t) * u[w] + m(r, w) * u[t]);
                let val = ca * cb * (0.5 * tr - qf);
                h[a + b * np] = val;
                h[b + a * np] = val;
            }
        }
    }
    -0.5 * (q as f64) * (2.0 * std::f64::consts::PI).ln() - 0.5 * ldet - 0.5 * vu
}

// ------------------------------------------------------------------ the two-level model

/// Observations sorted by level-2 unit; channel rows are observation-major (row = i * nch + k)
pub struct Data {
    pub fam: Family,
    pub nch: usize,
    /// fixed parameters (the regression coefficients, thresholds, zero-inflation coefficients,
    /// log alpha)
    pub nf: usize,
    pub q: usize,
    pub y: Vec<f64>,
    pub nt: Vec<f64>,
    pub kind: Vec<u8>,
    pub w1: Vec<f64>,
    pub c0: Vec<f64>,
    /// (n nch) x nf, row-major
    pub jf: Vec<f64>,
    /// (n nch) x q, row-major
    pub jv: Vec<f64>,
    /// unit j's observations are ptr[j]..ptr[j + 1]
    pub ptr: Vec<usize>,
    pub w2: Vec<f64>,
}

pub struct UnitOut {
    pub ll: f64,
    pub grad: Vec<f64>,
    pub hess: Vec<f64>,
    pub mean: Vec<f64>,
    pub cov: Vec<f64>,
    pub mode: Vec<f64>,
}

impl Data {
    fn base(&self, j: usize, thf: &[f64]) -> Vec<f64> {
        let (nch, nf) = (self.nch, self.nf);
        let (a, b) = (self.ptr[j], self.ptr[j + 1]);
        let mut base = vec![0.0; (b - a) * nch];
        for i in a..b {
            for k in 0..nch {
                let row = i * nch + k;
                let mut s = self.c0[row];
                let jf = &self.jf[row * nf..(row + 1) * nf];
                for f in 0..nf {
                    s += jf[f] * thf[f];
                }
                base[(i - a) * nch + k] = s;
            }
        }
        base
    }

    /// the unit's conditional log-likelihood at v, with its gradient and Hessian in v
    fn cond(&self, j: usize, base: &[f64], v: &[f64], g: &mut [f64], h: &mut [f64]) -> f64 {
        let (q, nch) = (self.q, self.nch);
        let a = self.ptr[j];
        let mut ch = vec![0.0; nch];
        let mut dch = vec![0.0; nch];
        let mut ddch = vec![0.0; nch * nch];
        g.iter_mut().for_each(|x| *x = 0.0);
        h.iter_mut().for_each(|x| *x = 0.0);
        let mut l = 0.0;
        for i in a..self.ptr[j + 1] {
            let w = self.w1[i];
            if w == 0.0 {
                continue;
            }
            for k in 0..nch {
                let row = i * nch + k;
                let mut t = base[(i - a) * nch + k];
                for r in 0..q {
                    t += self.jv[row * q + r] * v[r];
                }
                ch[k] = t;
            }
            dch.iter_mut().for_each(|x| *x = 0.0);
            ddch.iter_mut().for_each(|x| *x = 0.0);
            l += w * obs_ll(&self.fam, self.y[i], self.nt[i], self.kind[i], &ch, &mut dch, &mut ddch);
            for k in 0..nch {
                let jk = &self.jv[(i * nch + k) * q..(i * nch + k + 1) * q];
                for r in 0..q {
                    g[r] += w * dch[k] * jk[r];
                }
                for k2 in 0..nch {
                    let dd = w * ddch[k * nch + k2];
                    if dd == 0.0 {
                        continue;
                    }
                    let jk2 = &self.jv[(i * nch + k2) * q..(i * nch + k2 + 1) * q];
                    for c in 0..q {
                        for r in 0..q {
                            h[r + c * q] += dd * jk[r] * jk2[c];
                        }
                    }
                }
            }
        }
        l
    }

    /// the unit's posterior mode of v (Newton steps from `start`, halved when the log posterior
    /// falls) and the lower Cholesky factor of minus the inverse Hessian there
    fn mode(&self, j: usize, base: &[f64], minv: &[f64], start: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let q = self.q;
        let obj = |v: &[f64], g: &mut [f64], h: &mut [f64]| -> f64 {
            let mut l = self.cond(j, base, v, g, h);
            for r in 0..q {
                let mut s = 0.0;
                for c in 0..q {
                    s += minv[r + c * q] * v[c];
                    h[r + c * q] -= minv[r + c * q];
                }
                g[r] -= s;
                l -= 0.5 * v[r] * s;
            }
            l
        };
        let mut v = start.to_vec();
        let (mut g, mut h) = (vec![0.0; q], vec![0.0; q * q]);
        let mut cur = obj(&v, &mut g, &mut h);
        if !cur.is_finite() {
            v.iter_mut().for_each(|x| *x = 0.0);
            cur = obj(&v, &mut g, &mut h);
        }
        for _ in 0..200 {
            let neg: Vec<f64> = h.iter().map(|x| -x).collect();
            let Some(lc) = chol(&neg, q) else { break };
            let mut step = g.clone();
            chol_solve(&lc, q, &mut step);
            let mut t = 1.0;
            let mut moved = false;
            let (mut g2, mut h2) = (vec![0.0; q], vec![0.0; q * q]);
            for _ in 0..40 {
                let vn: Vec<f64> = (0..q).map(|r| v[r] + t * step[r]).collect();
                let nv = obj(&vn, &mut g2, &mut h2);
                if nv.is_finite() && nv >= cur - 1e-12 * (1.0 + cur.abs()) {
                    v = vn;
                    cur = nv;
                    g.copy_from_slice(&g2);
                    h.copy_from_slice(&h2);
                    moved = true;
                    break;
                }
                t *= 0.5;
            }
            let sz = step.iter().map(|x| (x * t).abs()).fold(0.0, f64::max);
            if !moved || sz < 1e-12 {
                break;
            }
        }
        let neg: Vec<f64> = h.iter().map(|x| -x).collect();
        let cl = match chol(&neg, q) {
            Some(lc) => {
                let inv = chol_inv(&lc, q);
                chol(&inv, q).unwrap_or_else(|| identity(q))
            }
            None => identity(q),
        };
        (v, cl)
    }

    /// One unit: the marginal log-likelihood by quadrature (nodes z, log weights lw, q per node)
    /// at the posterior mode, its gradient and Hessian (need = 0, 1, 2) in (theta_fixed, vech
    /// Phi), and the posterior mean and covariance of v
    fn unit(&self, j: usize, thf: &[f64], minv: &[f64], ldet: f64, pairs: &[(usize, usize)], z: &[f64], lw: &[f64], start: &[f64], need: u8) -> UnitOut {
        let (q, nch, nf) = (self.q, self.nch, self.nf);
        let np = pairs.len();
        let nt = nf + np;
        let a = self.ptr[j];
        let base = self.base(j, thf);
        let (mu, cl) = self.mode(j, &base, minv, start);
        let ldc: f64 = (0..q).map(|r| cl[r + r * q].ln()).sum::<f64>() + 0.5 * (q as f64) * 2f64.ln();
        let ng = lw.len();
        let mut v = vec![0.0; q];
        let mut ch = vec![0.0; nch];
        let mut dch = vec![0.0; nch];
        let mut ddch = vec![0.0; nch * nch];
        let mut s = vec![0.0; nt];
        let mut hf = vec![0.0; nf * nf];
        let mut gphi = vec![0.0; np];
        let mut hphi = vec![0.0; np * np];
        let mut mx = f64::NEG_INFINITY;
        let mut s0 = 0.0;
        let mut s1 = vec![0.0; if need >= 1 { nt } else { 0 }];
        let mut s2 = vec![0.0; if need >= 2 { nt * nt } else { 0 }];
        let mut sv = vec![0.0; q];
        let mut svv = vec![0.0; q * q];
        let sq2 = std::f64::consts::SQRT_2;
        for gi in 0..ng {
            let zg = &z[gi * q..(gi + 1) * q];
            for r in 0..q {
                let mut t = mu[r];
                for c in 0..=r {
                    t += sq2 * cl[r + c * q] * zg[c];
                }
                v[r] = t;
            }
            let zz: f64 = zg.iter().map(|x| x * x).sum();
            let mut l = 0.0;
            if need >= 1 {
                s[..nf].iter_mut().for_each(|x| *x = 0.0);
            }
            if need >= 2 {
                hf.iter_mut().for_each(|x| *x = 0.0);
            }
            for i in a..self.ptr[j + 1] {
                let w = self.w1[i];
                if w == 0.0 {
                    continue;
                }
                for k in 0..nch {
                    let row = i * nch + k;
                    let mut t = base[(i - a) * nch + k];
                    for r in 0..q {
                        t += self.jv[row * q + r] * v[r];
                    }
                    ch[k] = t;
                }
                dch.iter_mut().for_each(|x| *x = 0.0);
                ddch.iter_mut().for_each(|x| *x = 0.0);
                l += w * obs_ll(&self.fam, self.y[i], self.nt[i], self.kind[i], &ch, &mut dch, &mut ddch);
                if need >= 1 {
                    for k in 0..nch {
                        if dch[k] == 0.0 {
                            continue;
                        }
                        let jf = &self.jf[(i * nch + k) * nf..(i * nch + k + 1) * nf];
                        for f in 0..nf {
                            s[f] += w * dch[k] * jf[f];
                        }
                    }
                }
                if need >= 2 {
                    for k in 0..nch {
                        for k2 in 0..nch {
                            let dd = ddch[k * nch + k2];
                            if dd == 0.0 {
                                continue;
                            }
                            let ja = &self.jf[(i * nch + k) * nf..(i * nch + k + 1) * nf];
                            let jb = &self.jf[(i * nch + k2) * nf..(i * nch + k2 + 1) * nf];
                            for f1 in 0..nf {
                                if ja[f1] == 0.0 {
                                    continue;
                                }
                                let x = w * dd * ja[f1];
                                for f2 in 0..nf {
                                    hf[f1 + f2 * nf] += x * jb[f2];
                                }
                            }
                        }
                    }
                }
            }
            let lg = log_g(&v, minv, ldet, q, pairs, need >= 2, &mut gphi, &mut hphi);
            let lt = l + lg + lw[gi] + zz + ldc;
            if !lt.is_finite() {
                continue;
            }
            if lt > mx {
                let sc = (mx - lt).exp();
                if s0 > 0.0 {
                    s0 *= sc;
                    s1.iter_mut().for_each(|x| *x *= sc);
                    s2.iter_mut().for_each(|x| *x *= sc);
                    sv.iter_mut().for_each(|x| *x *= sc);
                    svv.iter_mut().for_each(|x| *x *= sc);
                }
                mx = lt;
            }
            let e = (lt - mx).exp();
            s0 += e;
            for r in 0..q {
                sv[r] += e * v[r];
                for c in 0..q {
                    svv[r + c * q] += e * v[r] * v[c];
                }
            }
            if need >= 1 {
                s[nf..].copy_from_slice(&gphi);
                for t in 0..nt {
                    s1[t] += e * s[t];
                }
            }
            if need >= 2 {
                for c in 0..nt {
                    for r in 0..nt {
                        s2[r + c * nt] += e * s[r] * s[c];
                    }
                }
                for c in 0..nf {
                    for r in 0..nf {
                        s2[r + c * nt] += e * hf[r + c * nf];
                    }
                }
                for c in 0..np {
                    for r in 0..np {
                        s2[(nf + r) + (nf + c) * nt] += e * hphi[r + c * np];
                    }
                }
            }
        }
        let ll = mx + s0.ln();
        let mut out = UnitOut { ll, grad: vec![], hess: vec![], mean: vec![0.0; q], cov: vec![0.0; q * q], mode: mu };
        for r in 0..q {
            out.mean[r] = sv[r] / s0;
        }
        for c in 0..q {
            for r in 0..q {
                out.cov[r + c * q] = svv[r + c * q] / s0 - out.mean[r] * out.mean[c];
            }
        }
        if need >= 1 {
            out.grad = s1.iter().map(|x| x / s0).collect();
        }
        if need >= 2 {
            let mut h = vec![0.0; nt * nt];
            for c in 0..nt {
                for r in 0..nt {
                    h[r + c * nt] = s2[r + c * nt] / s0 - out.grad[r] * out.grad[c];
                }
            }
            out.hess = h;
        }
        out
    }

    /// the fixed part's log-likelihood with no random effects, its gradient and Hessian
    fn fixed_only(&self, thf: &[f64]) -> (f64, Vec<f64>, Vec<f64>) {
        let (nch, nf) = (self.nch, self.nf);
        let n = self.y.len();
        let (mut l, mut g, mut h) = (0.0, vec![0.0; nf], vec![0.0; nf * nf]);
        let mut ch = vec![0.0; nch];
        let mut dch = vec![0.0; nch];
        let mut ddch = vec![0.0; nch * nch];
        for i in 0..n {
            let w = self.w1[i] * self.w2[self.unit_of(i)];
            if w == 0.0 {
                continue;
            }
            for k in 0..nch {
                let row = i * nch + k;
                let mut s = self.c0[row];
                for f in 0..nf {
                    s += self.jf[row * nf + f] * thf[f];
                }
                ch[k] = s;
            }
            dch.iter_mut().for_each(|x| *x = 0.0);
            ddch.iter_mut().for_each(|x| *x = 0.0);
            l += w * obs_ll(&self.fam, self.y[i], self.nt[i], self.kind[i], &ch, &mut dch, &mut ddch);
            for k in 0..nch {
                let ja = &self.jf[(i * nch + k) * nf..(i * nch + k + 1) * nf];
                for f in 0..nf {
                    g[f] += w * dch[k] * ja[f];
                }
                for k2 in 0..nch {
                    let dd = w * ddch[k * nch + k2];
                    if dd == 0.0 {
                        continue;
                    }
                    let jb = &self.jf[(i * nch + k2) * nf..(i * nch + k2 + 1) * nf];
                    for f1 in 0..nf {
                        for f2 in 0..nf {
                            h[f1 + f2 * nf] += dd * ja[f1] * jb[f2];
                        }
                    }
                }
            }
        }
        (l, g, h)
    }

    fn unit_of(&self, i: usize) -> usize {
        match self.ptr.binary_search(&i) {
            Ok(j) => {
                // the first unit starting at i (units have at least one observation)
                let mut j = j;
                while j + 1 < self.ptr.len() && self.ptr[j + 1] == i {
                    j += 1;
                }
                j
            }
            Err(j) => j - 1,
        }
    }
}

fn identity(q: usize) -> Vec<f64> {
    let mut m = vec![0.0; q * q];
    for r in 0..q {
        m[r + r * q] = 1.0;
    }
    m
}

/// The sums over units at theta = (fixed, vech Phi)
pub struct Total {
    pub ll: f64,
    pub grad: Vec<f64>,
    pub hess: Vec<f64>,
    /// each unit's score (J x nt, unit-major), for robust standard errors
    pub scores: Vec<f64>,
    pub mean: Vec<f64>,
    pub cov: Vec<f64>,
    pub mode: Vec<f64>,
    /// each unit's (weighted) log-likelihood
    pub lls: Vec<f64>,
}

/// All units at theta (fixed parameters, then vech Phi); `start` holds the units' starting points
/// for the posterior modes (J x q)
pub fn total(d: &Data, theta: &[f64], gx: &[f64], gw: &[f64], start: &[f64], need: u8) -> Result<Total, String> {
    let (q, nf) = (d.q, d.nf);
    let pairs = vech_pairs(q);
    let np = pairs.len();
    let nt = nf + np;
    let phi = unvech(&theta[nf..nf + np], q);
    let l = chol(&phi, q).ok_or("the level-2 covariance matrix is not positive definite")?;
    let minv = chol_inv(&l, q);
    let ldet: f64 = 2.0 * (0..q).map(|r| l[r + r * q].ln()).sum::<f64>();
    // the product rule's nodes and log weights
    let n1 = gx.len();
    let total_n = n1.pow(q as u32);
    let mut z = Vec::with_capacity(total_n * q);
    let mut lw = Vec::with_capacity(total_n);
    let mut idx = vec![0usize; q];
    for _ in 0..total_n {
        let mut lsum = 0.0;
        for dd in 0..q {
            z.push(gx[idx[dd]]);
            lsum += gw[idx[dd]].ln();
        }
        lw.push(lsum);
        for dd in 0..q {
            idx[dd] += 1;
            if idx[dd] < n1 {
                break;
            }
            idx[dd] = 0;
        }
    }
    let nj = d.w2.len();
    let thf = &theta[..nf];
    let mut t = Total { ll: 0.0, grad: vec![0.0; if need >= 1 { nt } else { 0 }], hess: vec![0.0; if need >= 2 { nt * nt } else { 0 }], scores: Vec::new(), mean: Vec::with_capacity(nj * q), cov: Vec::with_capacity(nj * q * q), mode: Vec::with_capacity(nj * q), lls: Vec::with_capacity(nj) };
    for j in 0..nj {
        let o = d.unit(j, thf, &minv, ldet, &pairs, &z, &lw, &start[j * q..(j + 1) * q], need);
        let w = d.w2[j];
        t.ll += w * o.ll;
        t.lls.push(w * o.ll);
        if need >= 1 {
            for k in 0..nt {
                t.grad[k] += w * o.grad[k];
            }
            t.scores.extend(o.grad.iter().map(|x| w * x));
        }
        if need >= 2 {
            for k in 0..nt * nt {
                t.hess[k] += w * o.hess[k];
            }
        }
        t.mean.extend_from_slice(&o.mean);
        t.cov.extend_from_slice(&o.cov);
        t.mode.extend_from_slice(&o.mode);
    }
    Ok(t)
}

/// The fit's estimates and their sampling variances
pub struct Fit {
    /// fixed parameters
    pub fixed: Vec<f64>,
    /// Phi (q x q, column-major)
    pub phi: Vec<f64>,
    pub ll: f64,
    /// the inverse of minus the Hessian in (fixed, vech Phi) (None where it isn't invertible)
    pub vcov: Option<Vec<f64>>,
    /// the units' scores in (fixed, vech Phi), for robust standard errors (J x nt, unit-major)
    pub scores: Vec<f64>,
    /// each unit's posterior mean and covariance of v, and mode
    pub mean: Vec<f64>,
    pub cov: Vec<f64>,
    pub mode: Vec<f64>,
    pub iterations: usize,
    pub converged: bool,
    /// the largest absolute score at the end
    pub max_grad: f64,
}

/// Phi from the lower Cholesky parameters l (row-wise vech of L), the Jacobian d vech(Phi)/d l
/// (np x np, column-major) and Phi's second derivatives
fn phi_of_l(l: &[f64], q: usize, pairs: &[(usize, usize)]) -> (Vec<f64>, Vec<f64>) {
    let np = pairs.len();
    let mut lm = vec![0.0; q * q];
    for (k, &(r, s)) in pairs.iter().enumerate() {
        lm[r + s * q] = l[k];
    }
    let mut phi = vec![0.0; np];
    for (a, &(r, s)) in pairs.iter().enumerate() {
        let mut v = 0.0;
        for k in 0..q {
            v += lm[r + k * q] * lm[s + k * q];
        }
        phi[a] = v;
    }
    // d Phi_rs / d L_tu = delta(r,t) L_su + delta(s,t) L_ru
    let mut jac = vec![0.0; np * np];
    for (a, &(r, s)) in pairs.iter().enumerate() {
        for (b, &(t, u)) in pairs.iter().enumerate() {
            let mut v = 0.0;
            if r == t {
                v += lm[s + u * q];
            }
            if s == t {
                v += lm[r + u * q];
            }
            jac[a + b * np] = v;
        }
    }
    (phi, jac)
}

/// d2 Phi_a / d L_b d L_c = delta(r,t1) delta(s,t2) delta(u1,u2) + delta(s,t1) delta(r,t2) delta(u1,u2)
fn phi_second(a: (usize, usize), b: (usize, usize), c: (usize, usize)) -> f64 {
    let ((r, s), (t1, u1), (t2, u2)) = (a, b, c);
    if u1 != u2 {
        return 0.0;
    }
    let mut v = 0.0;
    if r == t1 && s == t2 {
        v += 1.0;
    }
    if s == t1 && r == t2 {
        v += 1.0;
    }
    v
}

/// Maximize the quadrature likelihood from the fixed parameters `fixed0` and covariance `phi0`
/// (q x q). `diag`: Phi diagonal (its off-diagonal Cholesky parameters held at 0).
pub fn fit(d: &Data, fixed0: &[f64], phi0: &[f64], gx: &[f64], gw: &[f64], diag: bool, maxit: usize, tol: f64) -> Result<Fit, String> {
    let (q, nf) = (d.q, d.nf);
    let pairs = vech_pairs(q);
    let np = pairs.len();
    let nt = nf + np;
    let nj = d.w2.len();
    let l0 = chol(phi0, q).ok_or("the starting covariance matrix is not positive definite")?;
    let mut par: Vec<f64> = fixed0.to_vec();
    for &(r, s) in &pairs {
        par.push(if diag && r != s { 0.0 } else { l0[r + s * q] });
    }
    let free: Vec<bool> = (0..nt).map(|k| k < nf || !diag || pairs[k - nf].0 == pairs[k - nf].1).collect();
    let mut start = vec![0.0; nj * q];
    // One point (the Laplace approximation): the score from the posteriors (Louis's identity)
    // misses the posterior's spread, so the gradient is taken numerically from the
    // approximation itself, and the Newton matrix from a three-point (two past four random
    // effects) rule's Louis Hessian
    let lap = gx.len() == 1;
    let (hx, hw) = if lap { gauss_hermite(if q <= 4 { 3 } else { 2 }) } else { (gx.to_vec(), gw.to_vec()) };
    let theta_of = |p: &[f64]| -> Vec<f64> {
        let (phi, _) = phi_of_l(&p[nf..], q, &pairs);
        let mut th = p[..nf].to_vec();
        th.extend(phi);
        th
    };
    // value, gradient and Hessian in the (fixed, Cholesky) parameters
    let eval = |p: &[f64], start: &[f64], need: u8| -> Result<(Total, Vec<f64>, Vec<f64>), String> {
        let th = theta_of(p);
        if need == 0 {
            return Ok((total(d, &th, gx, gw, start, 0)?, vec![], vec![]));
        }
        let mut t = total(d, &th, &hx, &hw, start, need)?;
        if lap {
            let (t1, gr, sc) = num_grad(d, &th, &free, gx, gw, start)?;
            t.ll = t1.ll;
            t.lls = t1.lls;
            t.grad = gr;
            t.scores = sc;
            t.mode = t1.mode;
            t.mean = t1.mean;
            t.cov = t1.cov;
        }
        let (_, jac) = phi_of_l(&p[nf..], q, &pairs);
        let mut g = vec![0.0; nt];
        g[..nf].copy_from_slice(&t.grad[..nf]);
        for b in 0..np {
            g[nf + b] = (0..np).map(|a| t.grad[nf + a] * jac[a + b * np]).sum();
        }
        let mut h = vec![0.0; nt * nt];
        if need >= 2 {
            // fixed-fixed
            for c in 0..nf {
                for r in 0..nf {
                    h[r + c * nt] = t.hess[r + c * nt];
                }
            }
            // fixed-chol
            for b in 0..np {
                for r in 0..nf {
                    let v: f64 = (0..np).map(|a| t.hess[r + (nf + a) * nt] * jac[a + b * np]).sum();
                    h[r + (nf + b) * nt] = v;
                    h[(nf + b) + r * nt] = v;
                }
            }
            // chol-chol: J' H J + sum_a g_a d2 phi_a
            for c in 0..np {
                for b in 0..np {
                    let mut v = 0.0;
                    for a1 in 0..np {
                        let ja = jac[a1 + b * np];
                        if ja == 0.0 {
                            continue;
                        }
                        for a2 in 0..np {
                            v += ja * t.hess[(nf + a1) + (nf + a2) * nt] * jac[a2 + c * np];
                        }
                    }
                    for a in 0..np {
                        v += t.grad[nf + a] * phi_second(pairs[a], pairs[b], pairs[c]);
                    }
                    h[(nf + b) + (nf + c) * nt] = v;
                }
            }
        }
        Ok((t, g, h))
    };
    let (mut cur, mut g, mut h) = eval(&par, &start, 2)?;
    start.copy_from_slice(&cur.mode);
    let mut it = 0;
    let mut converged = false;
    while it < maxit {
        it += 1;
        // Newton direction on the free parameters, shifted to an ascent direction if need be
        let idx: Vec<usize> = (0..nt).filter(|&k| free[k]).collect();
        let m = idx.len();
        let mut a = vec![0.0; m * m];
        for (c, &kc) in idx.iter().enumerate() {
            for (r, &kr) in idx.iter().enumerate() {
                a[r + c * m] = -h[kr + kc * nt];
            }
        }
        let gi: Vec<f64> = idx.iter().map(|&k| g[k]).collect();
        let me = min_eigen(&a, m);
        let scale = (0..m).map(|k| a[k + k * m].abs()).fold(1e-8, f64::max);
        if !(me > 1e-10 * scale) {
            let sh = -me + 1e-6 * scale;
            for k in 0..m {
                a[k + k * m] += sh;
            }
        }
        let dir = solve_sym(&a, m, &gi).ok_or("the information matrix is singular")?;
        let mg0 = gi.iter().map(|x| x.abs()).fold(0.0, f64::max);
        let mut t = 1.0;
        let mut accepted = false;
        for _ in 0..40 {
            let mut np_ = par.clone();
            for (r, &k) in idx.iter().enumerate() {
                np_[k] += t * dir[r];
            }
            if let Ok((nt_, _, _)) = eval(&np_, &start, 0) {
                if nt_.ll.is_finite() && nt_.ll >= cur.ll - 1e-10 * (1.0 + cur.ll.abs()) {
                    par = np_;
                    accepted = true;
                    break;
                }
            }
            t *= 0.5;
        }
        // Near the solution the Newton step goes all the way: with few quadrature points (one,
        // the Laplace approximation) the score from the units' posteriors (Louis's identity, the
        // nodes held where the posteriors put them) is not quite the approximation's own
        // gradient, and the estimates are where that score is zero (as in Hedeker's programs and
        // SuperMix, which update the posteriors between steps); with enough points the two agree
        if !lap && (!accepted || t < 1.0) {
            if mg0 < 1e-2 {
                let mut np_ = par.clone();
                for (r, &k) in idx.iter().enumerate() {
                    np_[k] += dir[r];
                }
                if eval(&np_, &start, 0).is_ok_and(|(x, _, _)| x.ll.is_finite()) {
                    par = np_;
                    t = 1.0;
                    accepted = true;
                }
            }
        }
        let step = dir.iter().map(|x| (x * t).abs()).fold(0.0, f64::max);
        let old = cur.ll;
        let (c2, g2, h2) = eval(&par, &start, 2)?;
        cur = c2;
        g = g2;
        h = h2;
        start.copy_from_slice(&cur.mode);
        let mg = idx.iter().map(|&k| g[k].abs()).fold(0.0, f64::max);
        if lap {
            // (a numerical gradient: good to about 1e-6)
            if !accepted || (step < 1e-6 && (cur.ll - old).abs() < 1e-9 * (1.0 + cur.ll.abs())) || mg < 1e-6 {
                converged = mg < 1e-3 || (step < 1e-6 && accepted);
                break;
            }
        } else if !accepted || (step < tol && (cur.ll - old).abs() < tol) || mg < tol * 1e-2 {
            converged = mg < 1e-3 || (step < tol && accepted);
            break;
        }
    }
    // the sampling variances in (fixed, vech Phi): minus the inverse Hessian (free parameters)
    let th = theta_of(&par);
    let idx: Vec<usize> = (0..nt).filter(|&k| k < nf || !diag || pairs[k - nf].0 == pairs[k - nf].1).collect();
    let m = idx.len();
    let hfin = if lap { num_hess(d, &th, &free, gx, gw, &cur.mode, cur.ll)? } else { cur.hess.clone() };
    let mut a = vec![0.0; m * m];
    for (c, &kc) in idx.iter().enumerate() {
        for (r, &kr) in idx.iter().enumerate() {
            a[r + c * m] = -hfin[kr + kc * nt];
        }
    }
    let vcov = inv_sym(&a, m).map(|ai| {
        let mut v = vec![0.0; nt * nt];
        for (c, &kc) in idx.iter().enumerate() {
            for (r, &kr) in idx.iter().enumerate() {
                v[kr + kc * nt] = ai[r + c * m];
            }
        }
        v
    });
    let mg = idx.iter().map(|&k| cur.grad[k].abs()).fold(0.0, f64::max);
    Ok(Fit { fixed: th[..nf].to_vec(), phi: unvech(&th[nf..], q), ll: cur.ll, vcov, scores: cur.scores, mean: cur.mean, cov: cur.cov, mode: cur.mode, iterations: it, converged, max_grad: mg })
}

/// The step for numerical first derivatives in parameter k (second derivatives take ten
/// times this: the log-likelihood's rounding, about 1e-10 over thousands of terms, would
/// otherwise swamp them)
fn num_step(x: f64) -> f64 {
    1e-4 * x.abs().max(1.0)
}

/// The log-likelihood, its gradient in theta (fixed, vech Phi) and the units' scores, by
/// central differences (the free parameters; the others' entries 0), with the total at theta
pub fn num_grad(d: &Data, th: &[f64], free: &[bool], gx: &[f64], gw: &[f64], start: &[f64]) -> Result<(Total, Vec<f64>, Vec<f64>), String> {
    let nt = th.len();
    let nj = d.w2.len();
    let t0 = total(d, th, gx, gw, start, 0)?;
    let mut g = vec![0.0; nt];
    let mut sc = vec![0.0; nj * nt];
    for k in (0..nt).filter(|&k| free[k]) {
        let h = num_step(th[k]);
        let mut a = th.to_vec();
        a[k] += h;
        let ta = total(d, &a, gx, gw, &t0.mode, 0)?;
        a[k] = th[k] - h;
        let tb = total(d, &a, gx, gw, &t0.mode, 0)?;
        g[k] = (ta.ll - tb.ll) / (2.0 * h);
        for j in 0..nj {
            sc[j * nt + k] = (ta.lls[j] - tb.lls[j]) / (2.0 * h);
        }
    }
    Ok((t0, g, sc))
}

/// The Hessian in theta by second differences of the log-likelihood (free parameters), ll0
/// the value at theta
pub fn num_hess(d: &Data, th: &[f64], free: &[bool], gx: &[f64], gw: &[f64], start: &[f64], ll0: f64) -> Result<Vec<f64>, String> {
    let nt = th.len();
    let f = |a: &[f64]| total(d, a, gx, gw, start, 0).map(|t| t.ll);
    let idx: Vec<usize> = (0..nt).filter(|&k| free[k]).collect();
    let mut h = vec![0.0; nt * nt];
    let mut fp = vec![0.0; nt];
    let mut fm = vec![0.0; nt];
    for &k in &idx {
        let hk = 10.0 * num_step(th[k]);
        let mut a = th.to_vec();
        a[k] += hk;
        fp[k] = f(&a)?;
        a[k] = th[k] - hk;
        fm[k] = f(&a)?;
        h[k + k * nt] = (fp[k] - 2.0 * ll0 + fm[k]) / (hk * hk);
    }
    for (x, &k) in idx.iter().enumerate() {
        for &l in &idx[x + 1..] {
            let (hk, hl) = (10.0 * num_step(th[k]), 10.0 * num_step(th[l]));
            let mut a = th.to_vec();
            a[k] += hk;
            a[l] += hl;
            let pp = f(&a)?;
            a[k] = th[k] - hk;
            a[l] = th[l] - hl;
            let mm = f(&a)?;
            // f(+,+) + f(-,-) - f(+k) - f(-k) - f(+l) - f(-l) + 2 f0 = 2 hk hl H_kl
            let v = (pp + mm - fp[k] - fm[k] - fp[l] - fm[l] + 2.0 * ll0) / (2.0 * hk * hl);
            h[k + l * nt] = v;
            h[l + k * nt] = v;
        }
    }
    Ok(h)
}

/// Fixed-effects-only starting values: Newton on the model without random effects
pub fn fixed_start(d: &Data, start: &[f64], maxit: usize) -> Vec<f64> {
    let nf = d.nf;
    let mut b = start.to_vec();
    let (mut cur, mut g, mut h) = d.fixed_only(&b);
    for _ in 0..maxit {
        let a: Vec<f64> = h.iter().map(|x| -x).collect();
        let me = min_eigen(&a, nf);
        let scale = (0..nf).map(|k| a[k + k * nf].abs()).fold(1e-8, f64::max);
        let mut a2 = a.clone();
        if !(me > 1e-10 * scale) {
            for k in 0..nf {
                a2[k + k * nf] += -me + 1e-6 * scale;
            }
        }
        let Some(dir) = solve_sym(&a2, nf, &g) else { break };
        let mut t = 1.0;
        let mut ok = false;
        for _ in 0..40 {
            let bn: Vec<f64> = (0..nf).map(|k| b[k] + t * dir[k]).collect();
            let (l2, g2, h2) = d.fixed_only(&bn);
            if l2.is_finite() && l2 >= cur - 1e-12 * (1.0 + cur.abs()) {
                b = bn;
                cur = l2;
                g = g2;
                h = h2;
                ok = true;
                break;
            }
            t *= 0.5;
        }
        let step = dir.iter().map(|x| (x * t).abs()).fold(0.0, f64::max);
        if !ok || step < 1e-10 {
            break;
        }
    }
    b
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(fam: Family, y: f64, kind: u8, ch: &[f64]) {
        let k = ch.len();
        let (mut d, mut dd) = (vec![0.0; k], vec![0.0; k * k]);
        let l0 = obs_ll(&fam, y, 1.0, kind, ch, &mut d, &mut dd);
        assert!(l0.is_finite());
        let h = 1e-5;
        for i in 0..k {
            let (mut a, mut b) = (ch.to_vec(), ch.to_vec());
            a[i] += h;
            b[i] -= h;
            let (mut da, mut dda, mut db, mut ddb) = (vec![0.0; k], vec![0.0; k * k], vec![0.0; k], vec![0.0; k * k]);
            let la = obs_ll(&fam, y, 1.0, kind, &a, &mut da, &mut dda);
            let lb = obs_ll(&fam, y, 1.0, kind, &b, &mut db, &mut ddb);
            let g = (la - lb) / (2.0 * h);
            assert!((g - d[i]).abs() < 1e-6 * (1.0 + g.abs()), "{fam:?} y={y} d[{i}] {} vs {g}", d[i]);
            for j in 0..k {
                let hh = (da[j] - db[j]) / (2.0 * h);
                assert!((hh - dd[i * k + j]).abs() < 1e-5 * (1.0 + hh.abs()), "{fam:?} y={y} dd[{i},{j}] {} vs {hh}", dd[i * k + j]);
            }
        }
    }

    #[test]
    fn channel_derivatives() {
        for y in [0.0, 1.0, 3.0, 12.0] {
            check(Family::NegBin, y, 0, &[0.7, -0.4]);
            check(Family::Zip, y, 0, &[0.5, -0.3]);
            check(Family::Zinb, y, 0, &[0.5, -0.3, -0.6]);
            check(Family::Zinb, y, 0, &[1.2, 0.8, 0.4]);
        }
        for link in [Link::Logit, Link::Probit, Link::Cloglog] {
            check(Family::Ordinal(link), 0.0, ORD_LOW, &[0.3, 0.0]);
            check(Family::Ordinal(link), 1.0, ORD_MID, &[0.9, -0.4]);
            check(Family::Ordinal(link), 2.0, ORD_TOP, &[0.0, 0.2]);
            check(Family::Binary(link), 1.0, 0, &[0.4]);
        }
        check(Family::Nominal, 2.0, 0, &[0.3, -0.5, 0.8]);
        let s: f64 = (0..400).map(|y| nb_ll(y as f64, 0.4, 0.3)[0].exp()).sum();
        assert!((s - 1.0).abs() < 1e-10);
    }

    #[test]
    fn gauss_hermite_nodes() {
        let (x, w) = gauss_hermite(10);
        let s: f64 = w.iter().sum();
        assert!((s - std::f64::consts::PI.sqrt()).abs() < 1e-13);
        let m2: f64 = x.iter().zip(&w).map(|(a, b)| a * a * b).sum();
        assert!((m2 - std::f64::consts::PI.sqrt() / 2.0).abs() < 1e-13);
    }
}
