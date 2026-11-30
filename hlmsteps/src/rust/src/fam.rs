// Level-1 outcome families for the quadrature kernels (as .family() in R/bernoulli.R):
// inverse link, variance function, and log-likelihood per case. The constant
// part of the log-likelihood (lchoose(n, y) for binomial outcomes, -lgamma(y + 1)
// for Poisson ones) is computed in R and passed in per case.
//
// Normal (code 3) serves the Bayesian unit-level likelihoods of linear models: with a known
// sigma^2 the case's log-likelihood is written as n (y e - e^2 / 2) + const, n = 1/sigma^2,
// so R passes y/sigma^2 as y, 1/sigma^2 as n, and -y^2/(2 sigma^2) - log(2 pi sigma^2)/2 as the
// constant. The integrand is then Gaussian, and the quadrature (or Laplace) is exact.

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Fam {
    Bernoulli,
    Binomial,
    Poisson,
    Normal,
}

impl Fam {
    pub fn from_code(c: i32) -> Fam {
        match c {
            0 => Fam::Bernoulli,
            1 => Fam::Binomial,
            2 => Fam::Poisson,
            3 => Fam::Normal,
            _ => panic!("unknown family code {c}"),
        }
    }
    #[inline]
    pub fn mu(self, e: f64, n: f64) -> f64 {
        match self {
            Fam::Bernoulli => plogis(e),
            Fam::Binomial => n * plogis(e),
            Fam::Poisson => e.exp(),
            Fam::Normal => n * e,
        }
    }
    #[inline]
    pub fn var(self, m: f64, n: f64) -> f64 {
        match self {
            Fam::Bernoulli => m * (1.0 - m),
            Fam::Binomial => m * (1.0 - m / n),
            Fam::Poisson => m,
            Fam::Normal => n,
        }
    }
    /// (log-likelihood without the constant, mean, variance) from one exp
    #[inline(always)]
    pub fn eval(self, y: f64, e: f64, n: f64) -> (f64, f64, f64) {
        match self {
            Fam::Poisson => {
                let m = e.exp();
                (y * e - m, m, m)
            }
            Fam::Normal => (y * e - 0.5 * n * e * e, n * e, n),
            _ => {
                let a = (-e.abs()).exp();
                let p = if e >= 0.0 { 1.0 / (1.0 + a) } else { a / (1.0 + a) };
                let sp = e.max(0.0) + a.ln_1p();
                if self == Fam::Bernoulli {
                    (y * e - sp, p, p * (1.0 - p))
                } else {
                    let m = n * p;
                    (y * e - n * sp, m, m * (1.0 - p))
                }
            }
        }
    }
    /// log-likelihood of one case, without the constant term
    #[inline]
    pub fn ll(self, y: f64, e: f64, n: f64) -> f64 {
        match self {
            Fam::Bernoulli => y * e - softplus(e),
            Fam::Binomial => y * e - n * softplus(e),
            Fam::Poisson => y * e - e.exp(),
            Fam::Normal => y * e - 0.5 * n * e * e,
        }
    }
}

/// log(1 + exp(x)) without overflow
#[inline]
pub fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

#[inline]
pub fn plogis(e: f64) -> f64 {
    if e >= 0.0 {
        1.0 / (1.0 + (-e).exp())
    } else {
        let a = e.exp();
        a / (1.0 + a)
    }
}

/// log(sum(exp(a))) for a slice
pub fn logsumexp(a: &[f64]) -> f64 {
    let m = a.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    if !m.is_finite() {
        return m;
    }
    m + a.iter().map(|v| (v - m).exp()).sum::<f64>().ln()
}
