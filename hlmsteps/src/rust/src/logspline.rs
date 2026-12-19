//! Logspline density estimation (Kooperberg & Stone, 1992; Stone, Hansen, Kooperberg &
//! Truong, 1997): log f(x) = c0 + c1 x + sum_k b_k (x - t_k)_+^3, a cubic spline in the log
//! density that is linear beyond the outer knots, with the knots chosen by stepwise addition
//! (Rao statistics) and deletion (Wald statistics) and the model by BIC.
//!
//! A port of the algorithm in the CRAN package logspline 2.1.22 (src/nlsd.c, function
//! `nlogcensor()` behind `logspline()`, and `rpqlsd()` behind `plogspline()`/`qlogspline()`),
//! Copyright 1993-2018 Charles Kooperberg, under the Apache License, Version 2.0
//! (http://www.apache.org/licenses/LICENSE-2.0); this file is a derivative work distributed as
//! part of a GPL (>= 3) program, which that license allows. Changes from the C code:
//! - the state lives in two structs (`Space`, a model; `Fitter`, the data and workspaces)
//!   instead of file-level statics, so fits can run on several threads at once;
//! - matrices are flat row-major `Vec<f64>`s allocated once per fit and reused (the hot paths
//!   allocate nothing);
//! - the log-likelihood of the data is sum_k beta_k sum_i B_k(x_i) (the sums kept with each
//!   basis function) rather than a loop over the data at every evaluation: the same number in
//!   exact arithmetic, O(dimension) instead of O(n);
//! - errors are returned as `LsError` rather than codes; `logspline()`'s fallback to
//!   `oldlogspline()` (the 1992 algorithm, lsdall.c) is not ported: the caller gets the error.
//! Everything else (starting knots, the minimum distance between knots, the search for the
//! next knot, the Newton iterations with their step halving and tail parameterization, the
//! restarts, the Gauss-Legendre rules and the closed-form tail integrals) follows the C code
//! step by step, so fits agree with `logspline::logspline()` to rounding (checked in
//! hlmsteps' tests). The R twin is `hlmsteps:::.logspline_r()`.

const MAXKNOTS: usize = 60;
/// rows and columns of the small matrices (the C code's MAXKNOTS + 5)
const MD: usize = MAXKNOTS + 5;

/// Gauss-Legendre, 64 points: abscissae and weights on (0, 1) of the 32 symmetric pairs
const YY7: [f64; 32] = [
    0.99930504173577217, 0.99634011677195533, 0.99101337147674429, 0.98333625388462598, 0.97332682778991098,
    0.96100879965205377, 0.94641137485840277, 0.92956917213193957, 0.91052213707850282, 0.88931544599511414,
    0.86599939815409277, 0.84062929625258032, 0.81326531512279754, 0.78397235894334139, 0.75281990726053194,
    0.71988185017161088, 0.68523631305423327, 0.64896547125465731, 0.61115535517239328, 0.57189564620263400,
    0.53127946401989457, 0.48940314570705296, 0.44636601725346409, 0.40227015796399163, 0.35722015833766813,
    0.31132287199021097, 0.26468716220876742, 0.21742364374000708, 0.16964442042399283, 0.12146281929612056,
    0.07299312178779904, 0.02435029266342443,
];
const WW7: [f64; 32] = [
    0.00178328072169643, 0.00414703326056247, 0.00650445796897836, 0.00884675982636395, 0.01116813946013113,
    0.01346304789671864, 0.01572603047602472, 0.01795171577569734, 0.02013482315353021, 0.02227017380838325,
    0.02435270256871087, 0.02637746971505466, 0.02833967261425948, 0.03023465707240248, 0.03205792835485155,
    0.03380516183714161, 0.03547221325688239, 0.03705512854024005, 0.03855015317861563, 0.03995374113272034,
    0.04126256324262353, 0.04247351512365359, 0.04358372452932345, 0.04459055816375657, 0.04549162792741814,
    0.04628479658131442, 0.04696818281621002, 0.04754016571483031, 0.04799938859645831, 0.04834476223480295,
    0.04857546744150343, 0.04869095700913972,
];
/// Gauss-Legendre, 6 points (rpqlsd()'s low-accuracy rule)
const YY6: [f64; 3] = [0.238619186083197, 0.661209386466265, 0.932469514203152];
const WW6: [f64; 3] = [0.467913934572691, 0.360761573048139, 0.171324429379170];

#[inline]
fn mylog(x: f64) -> f64 {
    if x < 10.0e-250 { -575.64627 } else { x.ln() }
}
#[inline]
fn myexp(x: f64) -> f64 {
    if x > 576.0 { 576f64.exp() } else { x.exp() }
}
#[inline]
fn pol3(c: &[f64; 4], x: f64) -> f64 {
    c[0] + x * (c[1] + x * (c[2] + x * c[3]))
}
#[inline]
fn inp3(m: &[f64; 7], c: &[f64; 4]) -> f64 {
    m[0] * c[0] + m[1] * c[1] + m[2] * c[2] + m[3] * c[3]
}
/// the integral of the product of two cubics against f, from f's moments 0..6
#[inline]
fn mat3(m: &[f64; 7], a: &[f64; 4], b: &[f64; 4]) -> f64 {
    let mut x = 0.0;
    for i in 0..4 {
        for j in 0..4 {
            x += m[i + j] * a[i] * b[j];
        }
    }
    x
}

/// What went wrong, with logspline()'s own codes and warnings
#[derive(Debug, Clone, PartialEq)]
pub struct LsError {
    pub code: i32,
    pub message: String,
}

impl std::fmt::Display for LsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.message)
    }
}

fn ls_err(code: i32, user_knots: bool) -> LsError {
    let m = match code {
        17 => "too many knots beyond data",
        18 => "too many knots before data",
        39 => "too much data close together",
        40 => "no model could be fitted",
        2 => "error while solving system",
        8 | 5 => "too much step-halving",
        7 => "numerical problems, likely tail related. Try lbound/ubound",
        1 => "no convergence",
        3 if !user_knots => "right tail extremely heavy, try running with ubound",
        4 if !user_knots => "left tail extremely heavy, try running with lbound",
        6 if !user_knots => "both tails extremely heavy, try running with lbound and ubound",
        3 => "right tail too heavy or not enough knots in right tail",
        4 => "left tail too heavy or not enough knots in left tail",
        6 => "both tails too heavy or not enough knots in both tail",
        _ => "logspline failed",
    };
    LsError { code, message: m.to_string() }
}

/// Settings, as logspline()'s arguments
#[derive(Debug, Clone, Default)]
pub struct LsOptions {
    pub lbound: Option<f64>,
    pub ubound: Option<f64>,
    /// the largest number of knots (0: the default, 4 n^0.2 + 1, which need not be reached)
    pub maxknots: usize,
    /// starting knots (at least three)
    pub knots: Option<Vec<f64>>,
    /// the number of starting knots (0: the default)
    pub nknots: usize,
    /// BIC's penalty per dimension (None: log n)
    pub penalty: Option<f64>,
    /// the minimum distance between knots, in order statistics (None: the default)
    pub mind: Option<usize>,
}

/// A fitted logspline density, as logspline()'s value
#[derive(Debug, Clone)]
pub struct Logspline {
    pub knots: Vec<f64>,
    pub coef_pol: [f64; 2],
    pub coef_kts: Vec<f64>,
    /// (number of knots, 1 fitted while adding / 2 while deleting, log-likelihood)
    pub logl: Vec<(usize, i32, f64)>,
    pub maxknots: usize,
    pub penalty: f64,
    /// (lower bound given, lower bound, upper bound given, upper bound)
    pub bound: (bool, f64, bool, f64),
    pub samples: usize,
    pub range: (f64, f64),
    pub mind: usize,
    /// "Not all models could be fitted" (logspline()'s warning)
    pub not_all_fitted: bool,
}

#[derive(Clone)]
struct Basis {
    beta: f64,
    /// coefficients in the truncated power basis: constant, linear, then one per knot
    c1: Vec<f64>,
    /// the cubic on each interval between integration points
    c2: Vec<[f64; 4]>,
    /// the first and last interval where the function isn't zero
    c3: [usize; 2],
    /// the intervals that start at the function's knots
    iks: [usize; 5],
    /// sum over the data of the function
    sumunc: f64,
}

impl Basis {
    fn new(nrow: usize) -> Self {
        Basis { beta: 0.0, c1: vec![0.0; MD + 2], c2: vec![[0.0; 4]; nrow], c3: [0, 0], iks: [0; 5], sumunc: 0.0 }
    }
}

/// One model: its knots, integration points, basis and fit
#[derive(Clone)]
struct Space {
    ndim: usize,
    nk: usize,
    nip: usize,
    iknots: Vec<usize>,
    /// lower and upper limits infinite?
    ilow: bool,
    iupp: bool,
    knots: Vec<f64>,
    aic: f64,
    info: Vec<f64>,
    score: Vec<f64>,
    ips: Vec<f64>,
    low: f64,
    upp: f64,
    cth: f64,
    basis: Vec<Basis>,
}

impl Space {
    fn new(nd: usize) -> Self {
        let k = MAXKNOTS + 10 + nd / 100 + 300;
        Space {
            ndim: 0,
            nk: 0,
            nip: k,
            iknots: vec![0; MD],
            ilow: false,
            iupp: false,
            knots: vec![0.0; MD],
            aic: 1e100,
            info: vec![0.0; MD * MD],
            score: vec![0.0; MD],
            ips: vec![0.0; k],
            low: 0.0,
            upp: 0.0,
            cth: 0.0,
            basis: (0..MAXKNOTS).map(|_| Basis::new(k + 2)).collect(),
        }
    }
    #[inline]
    fn info(&self, i: usize, j: usize) -> f64 {
        self.info[i * MD + j]
    }
    /// copy `o` into self (the C code's swapspace(self, o)), reusing the allocations
    fn copy_from(&mut self, o: &Space) {
        self.ndim = o.ndim;
        self.nk = o.nk;
        self.cth = o.cth;
        self.nip = o.nip;
        self.aic = o.aic;
        self.low = o.low;
        self.upp = o.upp;
        self.ilow = o.ilow;
        self.iupp = o.iupp;
        self.ips[..o.nip].copy_from_slice(&o.ips[..o.nip]);
        self.knots[..o.nk].copy_from_slice(&o.knots[..o.nk]);
        self.iknots[..o.nk].copy_from_slice(&o.iknots[..o.nk]);
        let nd = o.ndim;
        for i in 0..nd {
            self.score[i] = o.score[i];
            self.info[i * MD..i * MD + nd].copy_from_slice(&o.info[i * MD..i * MD + nd]);
            let (b, ob) = (&mut self.basis[i], &o.basis[i]);
            b.iks = ob.iks;
            b.beta = ob.beta;
            b.c3 = ob.c3;
            b.sumunc = ob.sumunc;
            b.c1[..o.nk + 2].copy_from_slice(&ob.c1[..o.nk + 2]);
            b.c2[..o.nip].copy_from_slice(&ob.c2[..o.nip]);
        }
    }
}

/// x^i exp(b0 + b1 x), i = 0..6, from -inf to t1 (j = 1) or t1 to inf (j = -1)
fn l1int(res: &mut [f64; 7], t1: f64, c: &[f64; 4], j: i32, what: i32) {
    let (b0, b1) = (c[0], c[1]);
    let f = |f1: f64| fctf1(b0, b1, t1, f1, j);
    let b = 1.0 / b1;
    res[0] = f(b);
    if what == 0 {
        return;
    }
    let p = l1coefs(b);
    for (i, pc) in p.iter().enumerate().skip(1) {
        res[i] = f(horner(pc, i, t1));
    }
}
/// the antiderivative's polynomial factors: x^i e^{b0+b1x} integrates to e^{b0+b1x} P_i(x),
/// P_i's coefficients by degree (as l1int()/l2int() write them out)
fn l1coefs(b: f64) -> [[f64; 7]; 7] {
    // successive products, as the C code forms them (powi rounds differently)
    let mut b3 = [b; 7];
    for i in 1..7 {
        b3[i] = b3[i - 1] * b;
    }
    let mut p = [[0.0; 7]; 7];
    p[0][0] = b3[0];
    p[1] = [-b3[1], b3[0], 0., 0., 0., 0., 0.];
    p[2] = [2. * b3[2], -2. * b3[1], b3[0], 0., 0., 0., 0.];
    p[3] = [-6. * b3[3], 6. * b3[2], -3. * b3[1], b3[0], 0., 0., 0.];
    p[4] = [24. * b3[4], -24. * b3[3], 12. * b3[2], -4. * b3[1], b3[0], 0., 0.];
    p[5] = [-120. * b3[5], 120. * b3[4], -60. * b3[3], 20. * b3[2], -5. * b3[1], b3[0], 0.];
    p[6] = [720. * b3[6], -720. * b3[5], 360. * b3[4], -120. * b3[3], 30. * b3[2], -6. * b3[1], b3[0]];
    p
}
#[inline]
fn horner(p: &[f64; 7], deg: usize, t: f64) -> f64 {
    let mut f = p[deg];
    for d in (0..deg).rev() {
        f = f * t + p[d];
    }
    f
}
fn fctf1(b0: f64, b1: f64, t1: f64, f1: f64, j: i32) -> f64 {
    let j = if f1 < 0.0 { -j } else { j };
    let mut f = mylog(f1.abs()) + b1 * t1 + b0;
    if f > 600.0 {
        f = 600.0;
    }
    j as f64 * myexp(f)
}
fn fctf2(b0: f64, b1: f64, t1: f64, t2: f64, f1: f64, f2: f64) -> f64 {
    let i1 = if f1 < 0.0 { -1.0 } else { 1.0 };
    let mut f1 = mylog(f1.abs()) + b1 * t1 + b0;
    if f1 > 600.0 {
        f1 = 600.0;
    }
    let i2 = if f2 < 0.0 { -1.0 } else { 1.0 };
    let mut f2 = mylog(f2.abs()) + b1 * t2 + b0;
    if f2 > 600.0 {
        f2 = 600.0;
    }
    i2 * myexp(f2) - i1 * myexp(f1)
}
/// x^i exp(b0 + b1 x), i = 0..6, from t1 to t2, in closed form
fn l2int(res: &mut [f64; 7], t1: f64, t2: f64, c: &[f64; 4], what: i32) {
    let (b0, b1) = (c[0], c[1]);
    if b1 != 0.0 {
        let b = 1.0 / b1;
        res[0] = fctf2(b0, b1, t1, t2, b, b);
        if what == 0 {
            return;
        }
        let p = l1coefs(b);
        for (i, pc) in p.iter().enumerate().skip(1) {
            res[i] = fctf2(b0, b1, t1, t2, horner(pc, i, t1), horner(pc, i, t2));
        }
        return;
    }
    let e = myexp(b0);
    res[0] = (t2 - t1) * e;
    if what == 0 {
        return;
    }
    let (mut f1, mut f2) = (t1, t2);
    for (i, r) in res.iter_mut().enumerate().skip(1) {
        f2 *= t2;
        f1 *= t1;
        *r = e * (f2 - f1) / (i + 1) as f64;
    }
}
/// x^i exp(cubic), i = 0..6 (only i = 0 when what == 0), from k1 to k2 by 64-point
/// Gauss-Legendre
fn m1int(vv: &mut [f64; 7], k1: f64, k2: f64, what: i32, c: &[f64; 4]) {
    *vv = [0.0; 7];
    if k2 == k1 {
        return;
    }
    let (r1, r2) = ((k2 - k1) / 2.0, (k2 + k1) / 2.0);
    let jn = if what == 0 { 1 } else { 7 };
    for (yy, ww) in YY7.iter().zip(WW7.iter()) {
        let y = yy * r1;
        let v = r1 * ww;
        for x in [r2 - y, r2 + y] {
            let mut z = v * myexp(pol3(c, x));
            vv[0] += z;
            for vi in vv.iter_mut().take(jn).skip(1) {
                z *= x;
                *vi += z;
            }
        }
    }
}

/// A small LU solver, as Numerical Recipes' ludcmp()/lubksb() (Crout, implicit pivoting),
/// which the C code uses, so that ties in the knot search break the same way
struct Lu {
    a: Vec<f64>,
    vv: Vec<f64>,
    idx: Vec<usize>,
    n: usize,
}

impl Lu {
    fn new(cap: usize) -> Self {
        Lu { a: vec![0.0; cap * cap], vv: vec![0.0; cap], idx: vec![0; cap], n: 0 }
    }
    /// factor the n x n matrix m (row stride `st`); false if a row is all zeros
    fn factor(&mut self, m: &[f64], st: usize, n: usize) -> bool {
        self.n = n;
        let a = &mut self.a;
        for i in 0..n {
            a[i * n..i * n + n].copy_from_slice(&m[i * st..i * st + n]);
        }
        for i in 0..n {
            let big = a[i * n..i * n + n].iter().fold(0.0f64, |b, v| b.max(v.abs()));
            if big == 0.0 {
                return false;
            }
            self.vv[i] = 1.0 / big;
        }
        for j in 0..n {
            for i in 0..j {
                let mut sum = a[i * n + j];
                for k in 0..i {
                    sum -= a[i * n + k] * a[k * n + j];
                }
                a[i * n + j] = sum;
            }
            let mut big = 0.0;
            let mut imax = j;
            for i in j..n {
                let mut sum = a[i * n + j];
                for k in 0..j {
                    sum -= a[i * n + k] * a[k * n + j];
                }
                a[i * n + j] = sum;
                let dum = self.vv[i] * sum.abs();
                if dum >= big {
                    big = dum;
                    imax = i;
                }
            }
            if j != imax {
                for k in 0..n {
                    a.swap(imax * n + k, j * n + k);
                }
                self.vv[imax] = self.vv[j];
            }
            self.idx[j] = imax;
            if a[j * n + j] == 0.0 {
                a[j * n + j] = 1.0e-20;
            }
            if j != n - 1 {
                let dum = 1.0 / a[j * n + j];
                for i in j + 1..n {
                    a[i * n + j] *= dum;
                }
            }
        }
        true
    }
    fn solve(&self, b: &mut [f64]) {
        let (n, a) = (self.n, &self.a);
        let mut ii: Option<usize> = None;
        for i in 0..n {
            let ip = self.idx[i];
            let mut sum = b[ip];
            b[ip] = b[i];
            if let Some(s) = ii {
                for j in s..i {
                    sum -= a[i * n + j] * b[j];
                }
            } else if sum != 0.0 {
                ii = Some(i);
            }
            b[i] = sum;
        }
        for i in (0..n).rev() {
            let mut sum = b[i];
            for j in i + 1..n {
                sum -= a[i * n + j] * b[j];
            }
            b[i] = sum / a[i * n + i];
        }
    }
    /// invert m (n x n, stride st) in place
    fn invert(&mut self, m: &mut [f64], st: usize, n: usize, col: &mut [f64]) {
        let _ = self.factor(m, st, n);
        for j in 0..n {
            col[..n].iter_mut().for_each(|v| *v = 0.0);
            col[j] = 1.0;
            self.solve(col);
            for k in 0..n {
                m[k * st + j] = col[k];
            }
        }
    }
}

/// The data and the workspaces of one fit
struct Fitter {
    x: Vec<f64>,
    /// equal (to 13 digits) to the point before it
    same: Vec<bool>,
    n: usize,
    /// the integration interval each data point is in
    idata: Vec<usize>,
    /// moments 0..6 of the unnormalized density on each integration interval
    kints: Vec<[f64; 7]>,
    /// 1 / the integral of the unnormalized density (after a full evaluation)
    ctheta: f64,
    /// the score's integral part at the last full evaluation (praox() needs it)
    cuu: Vec<f64>,
    coef: Vec<[f64; 4]>,
    lu: Lu,
    col: Vec<f64>,
    m2: Vec<f64>,
    t1: Vec<f64>,
    r1: Vec<f64>,
    tmp1: Vec<f64>,
    tmp2: Vec<f64>,
    tmp3: Vec<f64>,
    bbx: Basis,
    iips: Vec<isize>,
    ss: Vec<f64>,
    ii: Vec<f64>,
}

impl Fitter {
    fn new(x: Vec<f64>) -> Self {
        let n = x.len();
        let k = MAXKNOTS + 10 + n / 100 + 300;
        Fitter {
            same: same_as_previous(&x),
            x,
            n,
            idata: vec![0; n],
            kints: vec![[0.0; 7]; k + 10],
            ctheta: 0.0,
            cuu: vec![0.0; MD],
            coef: vec![[0.0; 4]; k + 2],
            lu: Lu::new(2 * MAXKNOTS + 20),
            col: vec![0.0; 2 * MAXKNOTS + 20],
            m2: vec![0.0; MD * MD],
            t1: vec![0.0; MD * MD],
            r1: vec![0.0; n + MD],
            tmp1: vec![0.0; MD],
            tmp2: vec![0.0; MD],
            tmp3: vec![0.0; MD * MD],
            bbx: Basis::new(k + 12),
            iips: vec![0; k + 10],
            ss: vec![0.0; MD],
            ii: vec![0.0; MD * MD],
        }
    }

    /// the log-likelihood and (what > 0) score and information; xp = 1 when the density
    /// doesn't integrate (pompall())
    fn pompall(&mut self, spc: &mut Space, what: i32, xp: &mut i32) -> f64 {
        let (nip, ndim) = (spc.nip, spc.ndim);
        for i in 0..nip - 1 {
            let mut c = [0.0; 4];
            for b in &spc.basis[..ndim] {
                let c2 = &b.c2[i];
                for j in 0..4 {
                    c[j] += b.beta * c2[j];
                }
            }
            self.coef[i] = c;
        }
        let ips = &spc.ips;
        if spc.ilow {
            l1int(&mut self.kints[0], ips[1], &self.coef[0], 1, what);
        } else {
            l2int(&mut self.kints[0], spc.low, ips[1], &self.coef[0], what);
        }
        for i in 1..nip - 2 {
            m1int(&mut self.kints[i], ips[i], ips[i + 1], what, &self.coef[i]);
        }
        if spc.iupp {
            l1int(&mut self.kints[nip - 2], ips[nip - 2], &self.coef[nip - 2], -1, what);
        } else {
            l2int(&mut self.kints[nip - 2], ips[nip - 2], spc.upp, &self.coef[nip - 2], what);
        }
        let mut ct = 0.0;
        for k in &self.kints[..nip - 1] {
            ct += k[0];
        }
        if ct > 0.0 {
            *xp = 0;
        } else {
            *xp = 1;
            self.ctheta = ct;
            return 0.0;
        }
        let lct = mylog(ct);
        let nf = self.n as f64;
        // sum_i log f(x_i), in the C code's order (a point equal to the one before it reuses its
        // value); summed as sum_k beta_k sum_i B_k(x_i) the fits differ in the last bits, which
        // the Rao statistics' ill-conditioned systems magnify
        let mut logl = 0.0;
        let mut fv = 0.0;
        for (i, &x) in self.x.iter().enumerate() {
            if !self.same[i] {
                fv = pol3(&self.coef[self.idata[i]], x) - lct;
            }
            logl += fv;
        }
        self.ctheta = myexp(-lct);
        if what == 0 {
            return logl;
        }
        for i in 0..ndim {
            spc.score[i] = 0.0;
            spc.info[i * MD..i * MD + ndim].iter_mut().for_each(|v| *v = 0.0);
        }
        for j in 0..nip - 1 {
            let kj = &self.kints[j];
            for k in 0..ndim {
                let bk = &spc.basis[k];
                if j >= bk.c3[0] && j <= bk.c3[1] {
                    spc.score[k] += inp3(kj, &bk.c2[j]);
                    for j2 in 0..=k {
                        let b2 = &spc.basis[j2];
                        if j >= b2.c3[0] && j <= b2.c3[1] {
                            spc.info[k * MD + j2] += mat3(kj, &bk.c2[j], &b2.c2[j]);
                        }
                    }
                }
            }
        }
        let ct = self.ctheta;
        for i in 0..ndim {
            for j in 0..ndim {
                spc.info[i * MD + j] = nf * spc.info[i * MD + j] * ct;
            }
            spc.score[i] = -nf * spc.score[i] * ct;
        }
        for i in 0..ndim {
            for j in 0..ndim {
                spc.info[i * MD + j] -= spc.score[i] * spc.score[j] / nf;
            }
        }
        if what == 1 {
            self.cuu[..ndim].copy_from_slice(&spc.score[..ndim]);
        }
        for i in 0..ndim {
            spc.score[i] += spc.basis[i].sumunc;
        }
        for i in 0..ndim {
            for j in i + 1..ndim {
                spc.info[i * MD + j] = spc.info[j * MD + i];
            }
        }
        logl
    }

    /// iterx(): Newton-Raphson with step halving; 0 when it converged
    #[allow(unused_assignments)]
    fn iterx(&mut self, spc: &mut Space, xxa: &mut f64) -> i32 {
        let zerror = 0.000001;
        let maxiter = 100;
        let mut it = 0usize;
        let mut lnew = 0.0;
        let nd = spc.ndim;
        while it < maxiter {
            let mut i1 = 0;
            let mut logl = self.pompall(spc, 2, &mut i1);
            if it == 0 && xxa.abs() > 0.01 && *xxa - logl > 100.0 {
                // try alternate starting values
                let lsave = logl;
                for j in 0..nd {
                    self.tmp1[j] = spc.score[j];
                    self.tmp2[j] = spc.basis[j].beta;
                    spc.basis[j].beta = 0.0;
                    for i in 0..nd {
                        self.tmp3[i * MD + j] = spc.info[i * MD + j];
                    }
                }
                self.startnow(spc);
                let mut i2 = 0;
                logl = self.pompall(spc, 2, &mut i2);
                if lsave > logl {
                    logl = lsave;
                    for j in 0..nd {
                        spc.score[j] = self.tmp1[j];
                        spc.basis[j].beta = self.tmp2[j];
                        for i in 0..nd {
                            spc.info[i * MD + j] = self.tmp3[i * MD + j];
                        }
                    }
                } else {
                    i1 = i2;
                }
            }
            if i1 == 1 {
                return 7;
            }
            if !self.lu.factor(&spc.info, MD, nd) {
                return 2;
            }
            self.lu.solve(&mut spc.score[..nd]);
            if spc.ilow {
                spc.score[0] = -spc.score[0] / spc.basis[0].beta;
                if spc.score[0] < -100.0 {
                    spc.score[0] = -100.0;
                }
            }
            if spc.iupp {
                spc.score[1] = -spc.score[1] / spc.basis[1].beta;
                if spc.score[1] < -100.0 {
                    spc.score[1] = -100.0;
                }
            }
            let mut factor = -1.0;
            if let Some(c) = tail_check(spc) {
                return c;
            }
            step(spc, factor);
            loop {
                if let Some(c) = tail_check(spc) {
                    return c;
                }
                let mut i = 0;
                lnew = self.pompall(spc, 0, &mut i);
                let mut kk = (lnew - logl) < -zerror;
                if (lnew - logl) < -zerror * 100.0 && spc.ilow && spc.basis[0].beta > -1.0e8 {
                    kk = true;
                }
                if (lnew - logl) < -zerror * 100.0 && spc.iupp && spc.basis[1].beta > -1.0e8 {
                    kk = true;
                }
                if kk || (i == 1 && factor.abs() > 0.1) {
                    i = 0;
                    factor /= 2.0;
                    step(spc, -factor);
                    if factor.abs() < 0.00001
                        && ((spc.iupp && spc.basis[1].beta > -1.0e8) || (spc.ilow && spc.basis[0].beta > -1.0e8))
                    {
                        return 5;
                    }
                    if factor.abs() < 0.00001 {
                        return 8;
                    }
                }
                if i == 1 {
                    return 7;
                }
                if !kk {
                    break;
                }
            }
            let mut done = (lnew - logl).abs() < zerror && factor.abs() > 0.96;
            if (lnew - logl).abs() < zerror * 100.0 && spc.ilow && spc.basis[0].beta > -1.0e8 {
                done = true;
            }
            if (lnew - logl).abs() < zerror * 100.0 && spc.iupp && spc.basis[1].beta > -1.0e8 {
                done = true;
            }
            if done {
                break;
            }
            it += 1;
        }
        if it >= maxiter {
            return 1;
        }
        let mut i = 0;
        let logl = self.pompall(spc, 1, &mut i);
        *xxa = logl;
        spc.aic = logl;
        spc.cth = self.ctheta;
        0
    }

    /// iter(): the tails' bounds; a finite bound is widened while a tail's slope isn't
    /// negative yet
    fn iter(&mut self, spc: &mut Space, xxa: &mut f64) -> i32 {
        let (xpp, xll) = (spc.upp, spc.low);
        let (mut lpp, mut lll) = (spc.upp, spc.low);
        let (mll, muu) = (spc.ilow, spc.iupp);
        if !spc.ilow && !spc.iupp {
            return self.iterx(spc, xxa);
        }
        let mut n = 0;
        loop {
            n += 1;
            if (spc.basis[1].beta < 0.0 || !muu) && (spc.basis[0].beta < 0.0 || !mll) {
                spc.low = xll;
                spc.ilow = mll;
                spc.upp = xpp;
                spc.iupp = muu;
                let oops = self.iterx(spc, xxa);
                if oops == 0 || n == 6 {
                    return oops;
                }
            }
            spc.iupp = false;
            spc.ilow = false;
            if muu {
                spc.upp = 4.0 * lpp - 3.0 * spc.low;
            }
            if mll {
                spc.low = 4.0 * lll - 3.0 * spc.upp;
            }
            lpp = spc.upp;
            lll = spc.low;
            let oops = self.iterx(spc, xxa);
            spc.iupp = muu;
            spc.upp = xpp;
            spc.ilow = mll;
            spc.low = xll;
            if oops != 0 {
                return oops;
            }
            if n >= 6 {
                return 9999;
            }
        }
    }

    /// startnow(): starting values for the tails' coefficients
    fn startnow(&self, spc: &mut Space) {
        for b in spc.basis[..spc.ndim].iter_mut() {
            b.beta = 0.0;
        }
        let r0 = (spc.knots[0] + spc.knots[1]) / 2.0;
        let r1 = (spc.knots[spc.nk - 2] + spc.knots[spc.nk - 1]) / 2.0;
        let (mut j0, mut j1, mut s0, mut s1) = (0i64, 0i64, 0.0, 0.0);
        for &x in &self.x {
            if x < r0 {
                s0 += r0 - x;
                j0 += 2;
            }
            if x > r1 {
                s1 += x - r1;
                j1 += 2;
            }
        }
        s0 = 2.0 * s0 / j0 as f64;
        s1 = 2.0 * s1 / j1 as f64;
        if spc.ilow {
            spc.basis[0].beta = -1.0 / (s0 * spc.basis[0].c1[1]).abs();
        }
        if spc.iupp {
            let nip = spc.nip;
            spc.basis[1].beta = -1.0 / (s1 * spc.basis[1].c2[nip][1]).abs();
        }
    }

    /// getip(): integration points (the knots and every 100 data between them), each data
    /// point's interval, and the intervals at each basis function's knots
    fn getip(&mut self, spc: &mut Space) {
        let iips = &mut self.iips;
        let ips = &mut spc.ips;
        let mut nip = 1usize;
        iips[0] = -4;
        iips[1] = spc.iknots[0] as isize;
        ips[0] = spc.low;
        ips[1] = spc.knots[0];
        for i in 1..spc.nk {
            let d = spc.iknots[i] as isize - spc.iknots[i - 1] as isize;
            let j = (d as f64 / 100.0).floor() as isize + 1;
            for k in 1..j {
                nip += 1;
                iips[nip] = spc.iknots[i - 1] as isize + k * d / j;
                ips[nip] = self.x[iips[nip] as usize];
            }
            nip += 1;
            ips[nip] = spc.knots[i];
            iips[nip] = spc.iknots[i] as isize;
        }
        nip += 1;
        ips[nip] = spc.upp;
        iips[nip] = self.n as isize + 4;
        nip += 1;
        spc.nip = nip;
        for i in 0..nip - 1 {
            let lo = iips[i].max(0);
            let hi = (iips[i + 1] - 1).min(self.n as isize - 1);
            let mut j = lo;
            while j <= hi {
                self.idata[j as usize] = i;
                j += 1;
            }
        }
        let nk = spc.nk;
        let kips: Vec<usize> = (0..nk).map(|i| self.idata[spc.iknots[i]]).collect();
        for i in 0..3 {
            spc.basis[0].iks[i] = kips[i];
            spc.basis[1].iks[i] = kips[i + nk - 3];
        }
        if spc.ndim > 2 {
            for i in 0..4 {
                spc.basis[2].iks[i] = kips[i + nk - 4];
            }
        }
        for j in 3..spc.ndim {
            for i in 0..5 {
                spc.basis[j].iks[i] = kips[j + i - 3];
            }
        }
    }

    /// getc2(): each basis function's cubic on each interval, its support and its sum over
    /// the data
    fn getc2(&self, spc: &mut Space) {
        let (nk, nip) = (spc.nk, spc.nip);
        for i in 0..spc.ndim {
            let knots = &spc.knots;
            let bn = &mut spc.basis[i];
            bn.c3[0] = bn.iks[0].saturating_sub(1);
            bn.c3[1] = bn.iks[2] + 1;
            if i == 0 {
                bn.c3[0] = 0;
            }
            if i == 1 || i == 2 {
                bn.c3[1] = nip;
            }
            if i > 2 {
                bn.c3[1] = bn.iks[4] + 1;
            }
            // (as in the C code, row nip isn't cleared: for the upper tail's function it
            // accumulates over the model's set-ups, and startnow() reads its slope there; kept
            // so that restarts begin where logspline()'s do)
            for r in bn.c2[..nip].iter_mut() {
                *r = [0.0; 4];
            }
            let l = if i == 0 || i == 1 { 3 } else if i == 2 { 4 } else { 5 };
            for j in bn.c3[0]..=bn.c3[1] {
                if i == 0 {
                    bn.c2[j][0] += bn.c1[0];
                    bn.c2[j][1] += bn.c1[1];
                }
                for n in 0..l {
                    let m = match i {
                        0 => n,
                        1 => nk - 3 + n,
                        2 => nk - 4 + n,
                        _ => i + n - 3,
                    };
                    let a = knots[m];
                    let mut b = bn.c1[2 + m];
                    if j >= bn.iks[n] {
                        bn.c2[j][3] += b;
                        b *= a;
                        bn.c2[j][2] -= 3.0 * b;
                        b *= a;
                        bn.c2[j][1] += 3.0 * b;
                        b *= a;
                        bn.c2[j][0] -= b;
                    }
                }
            }
            let mut s = 0.0;
            for (m, &x) in self.x.iter().enumerate() {
                let l = self.idata[m];
                if l >= bn.c3[0] && l <= bn.c3[1] {
                    s += pol3(&bn.c2[l], x);
                }
            }
            bn.sumunc = s;
        }
    }

    fn setupspace(&mut self, spc: &mut Space) {
        self.getip(spc);
        for i in 0..spc.ndim {
            getc1(&spc.knots, &mut spc.basis[i].c1, i, spc.nk);
        }
        self.getc2(spc);
    }

    /// startspace(): the starting model (strt 1: the knots given; 0: three knots; -1, -2,
    /// -3: the restarts' placements)
    fn startspace(&mut self, spc: &mut Space, strt: i32) -> bool {
        let k = self.n;
        let mut ok = true;
        if strt == 0 {
            spc.iknots[0] = 0;
            spc.iknots[1] = k / 2;
            spc.iknots[2] = k - 1;
            for i in 0..3 {
                spc.knots[i] = self.x[spc.iknots[i]];
            }
            spc.nk = 3;
            spc.ndim = 2;
        }
        if strt < 0 {
            let mut l = 0usize;
            let kf = k as f64;
            if strt == -1 {
                l = spc.nk;
                let r = l as f64 + 2.0;
                if l > 3 {
                    let s = l as f64 / (l as f64 - 3.0);
                    for i in 1..l - 1 {
                        spc.iknots[i] = ((((i - 1) as f64 * s + 1.0) / r) * kf) as usize;
                    }
                } else {
                    spc.iknots[1] = ((k as f64 - 1.0) / 2.0) as usize;
                }
                spc.iknots[0] = 0;
                spc.iknots[l - 1] = k - 1;
            }
            if strt == -2 {
                l = spc.nk;
                let r = l as f64 + 4.0;
                if l > 3 {
                    let s = (l + 2) as f64 / (l as f64 - 3.0);
                    for i in 1..l - 1 {
                        spc.iknots[i] = ((((i - 1) as f64 * s + 1.0) / r) * kf) as usize;
                    }
                } else {
                    spc.iknots[1] = ((k as f64 - 1.0) / 2.0) as usize;
                }
                spc.iknots[0] = 1;
                spc.iknots[l - 1] = k - 2;
            }
            if strt == -3 {
                l = spc.nk - 2;
                let r = l as f64 + 2.0;
                let s = if l > 3 { l as f64 / (l as f64 - 3.0) } else { 0.0 };
                for i in 1..l.saturating_sub(1) {
                    spc.iknots[i + 1] = ((((i - 1) as f64 * s + 1.0) / r) * (kf - 8.0) + 4.0) as usize;
                }
                spc.iknots[1] = 4;
                spc.iknots[l] = k - 5;
                spc.iknots[0] = 0;
                spc.iknots[l + 1] = k - 1;
                l += 2;
            }
            for i in 0..l {
                spc.knots[i] = self.x[spc.iknots[i]];
                if i > 0 && spc.knots[i] <= spc.knots[i - 1] {
                    ok = false;
                }
            }
            spc.nk = l;
            if !ok {
                ok = self.rearrange(spc);
            }
            if !ok {
                return false;
            }
            spc.ndim = l - 1;
        }
        if spc.ilow {
            spc.low = self.x[0];
        }
        if spc.iupp {
            spc.upp = self.x[k - 1];
        }
        self.setupspace(spc);
        self.startnow(spc);
        ok
    }

    /// rearrange(): move knots that coincide onto distinct data values
    fn rearrange(&self, spc: &mut Space) -> bool {
        let nk = spc.nk;
        let mut sorted = Vec::with_capacity(self.n);
        let mut ix = Vec::with_capacity(self.n);
        sorted.push(self.x[0]);
        ix.push(0usize);
        for i in 1..self.n {
            if self.x[i] > *sorted.last().unwrap_or(&f64::NEG_INFINITY) {
                sorted.push(self.x[i]);
                ix.push(i);
            }
        }
        let k = sorted.len();
        let mut jx = vec![0usize; nk];
        let mut is = 0;
        for i in 0..nk {
            for j in is..k {
                if spc.knots[i] <= sorted[j] {
                    jx[i] = j;
                    is = j;
                    break;
                }
            }
        }
        for _ in 0..10 {
            for j in 1..nk - 1 {
                if jx[j] == jx[j - 1] && jx[j + 1] > jx[j] {
                    jx[j] += 1;
                }
            }
            for j in (1..nk - 1).rev() {
                if jx[j] == jx[j + 1] && jx[j - 1] < jx[j] {
                    jx[j] -= 1;
                }
            }
        }
        for j in 1..nk {
            if jx[j] == jx[j - 1] {
                return false;
            }
        }
        for i in 0..nk {
            spc.iknots[i] = ix[jx[i]];
            spc.knots[i] = sorted[jx[i]];
        }
        true
    }

    /// the coefficients in the truncated power basis: sum_k beta_k c1_k
    fn power_coefs(spc: &Space, out: &mut [f64]) {
        for (i, o) in out[..spc.nk + 2].iter_mut().enumerate() {
            *o = spc.basis[..spc.ndim].iter().map(|b| b.beta * b.c1[i]).sum();
        }
    }

    /// new betas for `spc` from power-basis coefficients v (length nk + 2): solve the basis
    /// change (betaadd()'s and betarem()'s last step)
    fn betas_from_power(&mut self, spc: &mut Space, v: &[f64]) {
        let k = spc.ndim + 3;
        let t1 = &mut self.t1;
        for i in 0..k {
            t1[i * MD..i * MD + k].iter_mut().for_each(|x| *x = 0.0);
        }
        for j in 0..k {
            for i in 0..k - 3 {
                t1[i * MD + j] = spc.basis[i].c1[j];
            }
        }
        for i in k - 2..k {
            t1[i * MD + i] = 1.0;
        }
        t1[(k - 3) * MD] = 1.0;
        self.lu.invert(t1, MD, k, &mut self.col);
        for i in 0..k - 3 {
            let mut b = 0.0;
            for j in 0..k {
                b += t1[j * MD + i] * v[j];
            }
            spc.basis[i].beta = b;
        }
    }

    /// rao(): the Rao (score) statistic for a knot added at `loc`
    fn rao(&mut self, spc: &Space, loc: f64) -> f64 {
        let nd = spc.ndim;
        for i in 0..nd {
            self.ii[i * MD..i * MD + nd].copy_from_slice(&spc.info[i * MD..i * MD + nd]);
            self.ss[i] = 0.0;
        }
        let mut iext = [0.0; 7];
        let mut c2ext = [0.0; 4];
        let mut bb = std::mem::replace(&mut self.bbx, Basis::new(0));
        let j0ext = self.getnewc2(spc, loc, &mut bb, &mut iext, &mut c2ext);
        let mut row = vec![0.0; nd + 1];
        let sext = self.praox(spc, &bb, &mut row, &iext, &c2ext, j0ext);
        self.bbx = bb;
        for i in 0..=nd {
            self.ii[nd * MD + i] = row[i];
        }
        for i in 0..nd {
            self.ii[i * MD + nd] = self.ii[nd * MD + i];
        }
        self.ss[nd] = sext;
        let r = sext;
        if self.lu.factor(&self.ii, MD, nd + 1) {
            self.lu.solve(&mut self.ss[..nd + 1]);
        }
        self.ss[nd] * r
    }

    /// praox(): the new function's row of the information and its score
    fn praox(&mut self, spc: &Space, bb: &Basis, iext: &mut [f64], intext: &[f64; 7], c2ext: &[f64; 4], j0ext: isize) -> f64 {
        let nd = spc.ndim;
        let mut int2 = [0.0; 7];
        if j0ext >= 0 {
            let j = j0ext as usize;
            for i in 0..7 {
                int2[i] = self.kints[j][i] - intext[i];
            }
        }
        iext[..=nd].iter_mut().for_each(|v| *v = 0.0);
        let cz = self.save22coden(spc, iext, bb, &int2, j0ext, c2ext);
        let (nf, ct) = (self.n as f64, self.ctheta);
        for v in iext[..=nd].iter_mut() {
            *v = nf * *v * ct;
        }
        let mut sext = -nf * cz * ct;
        for j in 0..nd {
            iext[j] -= sext * self.cuu[j] / nf;
        }
        iext[nd] -= sext * sext / nf;
        sext += bb.sumunc;
        sext
    }

    fn save22coden(&mut self, spc: &Space, czz: &mut [f64], bb: &Basis, int2: &[f64; 7], j0ext: isize, c2ext: &[f64; 4]) -> f64 {
        let i1 = spc.nip - 1;
        let nd = spc.ndim;
        let mut cz = 0.0;
        let split = j0ext >= 0 && (j0ext as usize) < i1;
        if split {
            let j = j0ext as usize;
            for k in 0..7 {
                self.kints[j][k] -= int2[k];
            }
        }
        for j in 0..i1 {
            if j >= bb.c3[0] && j <= bb.c3[1] {
                let kj = &self.kints[j];
                for k in 0..nd {
                    let b = &spc.basis[k];
                    if j >= b.c3[0] && j <= b.c3[1] {
                        czz[k] += mat3(kj, &b.c2[j], &bb.c2[j]);
                    }
                }
                cz += inp3(kj, &bb.c2[j]);
                czz[nd] += mat3(kj, &bb.c2[j], &bb.c2[j]);
            }
        }
        if split {
            let j = j0ext as usize;
            for k in 0..nd {
                let b = &spc.basis[k];
                if j >= b.c3[0] && j <= b.c3[1] && j >= bb.c3[0] && j <= bb.c3[1] {
                    czz[k] += mat3(int2, &b.c2[j], c2ext);
                }
            }
            cz += inp3(int2, c2ext);
            czz[nd] += mat3(int2, c2ext, c2ext);
            for k in 0..7 {
                self.kints[j][k] += int2[k];
            }
        }
        cz
    }

    /// getnewc2(): the candidate function (knots at loc and the last two knots)
    fn getnewc2(&mut self, spc: &Space, loc: f64, bb: &mut Basis, intext: &mut [f64; 7], c2ext: &mut [f64; 4]) -> isize {
        let nip = spc.nip;
        if bb.c2.len() < nip + 2 {
            bb.c2 = vec![[0.0; 4]; nip + 12];
        }
        let t = [loc, spc.knots[spc.nk - 2], spc.knots[spc.nk - 1]];
        let mut ii = [nip - 1; 3];
        for j in 0..3 {
            ii[j] = nip - 1;
            for i in 1..nip {
                if spc.ips[i] >= t[j] {
                    ii[j] = i;
                    break;
                }
            }
        }
        let mut c30 = ii[0] as isize - 1;
        if (ii[1] as isize) < ii[0] as isize - 1 {
            c30 = ii[1] as isize;
        }
        if c30 < 0 {
            c30 = 0;
        }
        bb.c3 = [c30 as usize, nip + 1];
        let cc = [1.0, (t[0] - t[2]) / (t[2] - t[1]), (t[1] - t[0]) / (t[2] - t[1])];
        for r in bb.c2[..nip + 2].iter_mut() {
            *r = [0.0; 4];
        }
        for j in bb.c3[0]..=bb.c3[1] {
            for j1 in 0..3 {
                if j >= ii[j1] {
                    let c = &mut bb.c2[j];
                    c[3] += cc[j1];
                    c[2] -= 3.0 * cc[j1] * t[j1];
                    c[1] += 3.0 * cc[j1] * t[j1] * t[j1];
                    c[0] -= cc[j1] * t[j1] * t[j1] * t[j1];
                }
            }
        }
        // the interval loc splits
        let big = nip as isize + 100;
        let mut j0ext = big;
        if t[0] < spc.ips[1] {
            j0ext = 0;
        } else {
            for i in 1..nip.saturating_sub(2) {
                if t[0] == spc.ips[i] {
                    j0ext = -1;
                } else if t[0] < spc.ips[i + 1] {
                    j0ext = i as isize;
                }
                if j0ext < nip as isize + 50 {
                    break;
                }
            }
        }
        if j0ext > nip as isize + 50 {
            j0ext = nip as isize - 2;
        }
        *c2ext = [0.0; 4];
        for j1 in 0..3 {
            if t[j1] <= t[0] {
                c2ext[3] += cc[j1];
                c2ext[2] -= 3.0 * cc[j1] * t[j1];
                c2ext[1] += 3.0 * cc[j1] * t[j1] * t[j1];
                c2ext[0] -= cc[j1] * t[j1] * t[j1] * t[j1];
            }
        }
        if j0ext >= 0 {
            let j = j0ext as usize;
            let mut coef = [0.0; 4];
            for b in &spc.basis[..spc.ndim] {
                for q in 0..4 {
                    coef[q] += b.beta * b.c2[j][q];
                }
            }
            let mut rrr = [0.0; 7];
            if j == 0 {
                if spc.ilow {
                    l1int(&mut rrr, t[0], &coef, 1, 1);
                } else {
                    l2int(&mut rrr, spc.low, t[0], &coef, 1);
                }
            }
            if j == nip - 2 {
                l2int(&mut rrr, spc.ips[j], t[0], &coef, 1);
            }
            if j > 0 && j < nip - 2 {
                m1int(&mut rrr, spc.ips[j], t[0], 1, &coef);
            }
            *intext = rrr;
        }
        let mut s = 0.0;
        for (j1, &x) in self.x.iter().enumerate() {
            let j0 = self.idata[j1];
            if j0 >= bb.c3[0] && j0 <= bb.c3[1] {
                if j0 as isize != j0ext || t[0] > x {
                    s += pol3(&bb.c2[j0], x);
                } else {
                    s += pol3(c2ext, x);
                }
            }
        }
        bb.sumunc = s;
        j0ext
    }

    /// adddim(): add the knot with the largest Rao statistic (a search over each gap between
    /// knots, then interval halving); false if no knot can be added
    fn adddim(&mut self, spc: &mut Space, spc2: &mut Space, mind: usize) -> bool {
        spc2.copy_from(spc);
        let nx = self.n;
        let (mut ll, mut uu) = (0isize, 0isize);
        let (mut loloc, mut uploc, mut bestloc, mut besti) = (0isize, 0isize, -1isize, 0usize);
        let mut bestrao = -1.0;
        for i in 0..=spc.nk {
            let nowloc1 = if i == 0 {
                findl(&mut ll, &mut uu, mind, &self.x, nx, spc.knots[0])
            } else if i == spc.nk {
                findr(&mut ll, &mut uu, mind, &self.x, nx, spc.knots[spc.nk - 1])
            } else {
                findm(&mut ll, &mut uu, mind, &self.x, nx, spc.knots[i - 1], spc.knots[i])
            };
            if nowloc1 >= 0 {
                let r = self.rao(spc, self.x[nowloc1 as usize]);
                if r > bestrao {
                    loloc = ll;
                    uploc = uu;
                    bestloc = nowloc1;
                    bestrao = r;
                    besti = i;
                }
            }
        }
        if bestloc < 0 {
            return false;
        }
        while self.x[uploc as usize] > self.x[loloc as usize] {
            let nowloc2 = findyr(uploc, bestloc, &self.x);
            let nowrao2 = if nowloc2 >= 0 { self.rao(spc, self.x[nowloc2 as usize]) } else { bestrao };
            let nowloc1 = findyl(bestloc, loloc, &self.x);
            let nowrao1 = if nowloc1 >= 0 { self.rao(spc, self.x[nowloc1 as usize]) } else { bestrao };
            if bestrao >= nowrao2 && bestrao >= nowrao1 {
                loloc = uploc;
            } else if nowrao1 > bestrao {
                uploc = bestloc;
                bestloc = nowloc1;
                bestrao = nowrao1;
            } else {
                loloc = bestloc;
                bestloc = nowloc2;
                bestrao = nowrao2;
            }
            if self.x[uploc as usize] <= self.x[loloc as usize] {
                break;
            }
        }
        if bestloc < 0 {
            return false;
        }
        let nk = spc.nk;
        if besti == nk {
            spc.knots[nk] = self.x[bestloc as usize];
            spc.iknots[nk] = bestloc as usize;
        } else {
            for i in (besti + 1..=nk).rev() {
                spc.knots[i] = spc.knots[i - 1];
                spc.iknots[i] = spc.iknots[i - 1];
            }
            spc.knots[besti] = self.x[bestloc as usize];
            spc.iknots[besti] = bestloc as usize;
        }
        spc.nk += 1;
        spc.ndim += 1;
        self.setupspace(spc);
        // betaadd(): the old fit, with a zero coefficient on the new knot
        let mut v1 = vec![0.0; spc.nk + 3];
        Self::power_coefs(spc2, &mut v1);
        for i in (besti + 1..=spc2.nk).rev() {
            v1[i + 2] = v1[i + 1];
        }
        v1[besti + 2] = 0.0;
        self.betas_from_power(spc, &v1);
        true
    }

    /// remdim(): drop the knot with the smallest Wald statistic; new starting values by
    /// projecting the fit onto the smaller space (betarem())
    fn remdim(&mut self, spc: &mut Space, spc2: &mut Space) {
        let nd = spc.ndim;
        self.lu.invert(&mut spc.info, MD, nd, &mut self.col);
        spc2.copy_from(spc);
        let mut ratmax = 0.0;
        let mut irmax = 1usize;
        for i in 0..spc.nk {
            let mut phi = 0.0;
            for b in &spc.basis[..nd] {
                phi += b.beta * b.c1[i + 2];
            }
            let phi = phi.abs();
            let mut se = 0.0;
            for j in 0..nd {
                for k in 0..nd {
                    se -= spc.basis[j].c1[i + 2] * spc.basis[k].c1[i + 2] * spc.info(j, k);
                }
            }
            let se = se.abs().sqrt();
            if se > phi * ratmax {
                ratmax = se / phi;
                irmax = i;
            }
        }
        spc.nk -= 1;
        spc.ndim -= 1;
        for i in irmax..spc.nk {
            spc.iknots[i] = spc.iknots[i + 1];
            spc.knots[i] = spc.knots[i + 1];
        }
        self.setupspace(spc);
        self.betarem(spc2, spc, irmax);
    }

    /// solver(): r1 = beta - H^-1 A'(A H^-1 A')^-1 A beta (spc's info holds H^-1)
    fn solver(&mut self, ar: &[f64], i: usize, j: usize, r1: &mut [f64], spc: &Space) {
        // ar: j rows of length i (stride MD)
        if i == j {
            r1[..i].iter_mut().for_each(|v| *v = 0.0);
        }
        let mut c1 = vec![0.0; i * j];
        for k0 in 0..i {
            for k1 in 0..j {
                let mut s = 0.0;
                for k2 in 0..i {
                    s += spc.info(k0, k2) * ar[k1 * MD + k2];
                }
                c1[k0 * j + k1] = s;
            }
        }
        let mut c2 = vec![0.0; MD * MD];
        for k0 in 0..j {
            for k1 in 0..j {
                let mut s = 0.0;
                for k2 in 0..i {
                    s += ar[k0 * MD + k2] * c1[k2 * j + k1];
                }
                c2[k0 * MD + k1] = s;
            }
        }
        self.lu.invert(&mut c2, MD, j, &mut self.col);
        let mut c3 = vec![0.0; i * j];
        for k0 in 0..i {
            for k1 in 0..j {
                let mut s = 0.0;
                for k2 in 0..j {
                    s += c1[k0 * j + k2] * c2[k2 * MD + k1];
                }
                c3[k0 * j + k1] = s;
            }
        }
        for k0 in 0..i {
            let mut s = spc.basis[k0].beta;
            for k1 in 0..i {
                let mut p = 0.0;
                for k2 in 0..j {
                    p += c3[k0 * j + k2] * ar[k2 * MD + k1];
                }
                s -= p * spc.basis[k1].beta;
            }
            r1[k0] = s;
        }
    }

    /// betas of spc2 re-expressed after its tail functions are redone (betarem()'s inner step)
    fn refit_spc2(&mut self, spc2: &mut Space, k: usize, r: &[f64]) {
        let m2 = &mut self.m2;
        for i in 0..k + 3 {
            m2[i * MD..i * MD + k + 3].iter_mut().for_each(|v| *v = 0.0);
        }
        for j in 0..k + 3 {
            for i in 0..k {
                m2[i * MD + j] = spc2.basis[i].c1[j];
            }
        }
        for i in k + 1..k + 3 {
            m2[i * MD + i] = 1.0;
        }
        m2[k * MD] = 1.0;
        self.lu.invert(m2, MD, k + 3, &mut self.col);
        for i in 0..k {
            let mut b = 0.0;
            for j in 0..k + 3 {
                b += self.m2[j * MD + i] * r[j];
            }
            spc2.basis[i].beta = b;
        }
    }

    fn betarem(&mut self, spc2: &mut Space, spc: &mut Space, irmax: usize) {
        let k = spc2.ndim;
        let mut r1 = std::mem::take(&mut self.r1);
        let mut ar = vec![0.0; 3 * MD];
        for i in 0..k {
            ar[i] = spc2.basis[i].c1[irmax + 2];
        }
        self.solver(&ar, k, 1, &mut r1, spc2);
        if (spc.ilow && r1[0] >= 0.0) || (spc.iupp && r1[1] >= 0.0) {
            if spc.ilow && !spc.iupp {
                if irmax <= 2 {
                    let r = power_of(spc2);
                    redo1(spc2, irmax, k);
                    self.refit_spc2(spc2, k, &r);
                }
                ar.iter_mut().for_each(|v| *v = 0.0);
                for i in 0..k {
                    ar[i] = spc2.basis[i].c1[irmax + 2];
                }
                ar[MD] = 1.0;
                let x = spc2.basis[0].beta;
                spc2.basis[0].beta = 0.0;
                self.solver(&ar, k, 2, &mut r1, spc2);
                r1[0] += x;
            }
            if !spc.ilow && spc.iupp {
                if irmax + 2 >= k {
                    let r = power_of(spc2);
                    redo2(spc2, irmax, spc2.nk);
                    self.refit_spc2(spc2, k, &r);
                }
                ar.iter_mut().for_each(|v| *v = 0.0);
                for i in 0..k {
                    ar[i] = spc2.basis[i].c1[irmax + 2];
                }
                ar[MD + 1] = 1.0;
                let x = spc2.basis[1].beta;
                spc2.basis[1].beta = 0.0;
                self.solver(&ar, k, 2, &mut r1, spc2);
                r1[1] += x;
            }
            if spc.ilow && spc.iupp {
                if irmax + 3 > k || irmax <= 2 {
                    let r = power_of(spc2);
                    if irmax <= 2 {
                        redo1(spc2, irmax, k);
                    }
                    if irmax + 3 > k {
                        redo2(spc2, irmax, spc2.nk);
                    }
                    self.refit_spc2(spc2, k, &r);
                }
                ar.iter_mut().for_each(|v| *v = 0.0);
                for i in 0..k {
                    ar[i] = spc2.basis[i].c1[irmax + 2];
                }
                ar[MD] = 1.0;
                ar[2 * MD + 1] = 1.0;
                let x = spc2.basis[0].beta;
                spc2.basis[0].beta = 0.0;
                let y = spc2.basis[1].beta;
                spc2.basis[1].beta = 0.0;
                self.solver(&ar, k, 3, &mut r1, spc2);
                r1[0] += x;
                r1[1] += y;
            }
        }
        for i in 0..spc2.ndim {
            spc2.basis[i].beta = r1[i];
        }
        // to the truncated power basis, the removed knot's coefficient dropped
        let nk2 = spc2.nk;
        let mut w = vec![0.0; nk2 + 3];
        Self::power_coefs(spc2, &mut w);
        for i in irmax..nk2 {
            w[i + 2] = w[i + 3];
        }
        self.betas_from_power(spc, &w);
        self.r1 = r1;
    }
}

/// the power-basis coefficients of a model (computed before redo1()/redo2() change its tail
/// functions, as betarem() does)
fn power_of(spc: &Space) -> Vec<f64> {
    let mut r = vec![0.0; spc.nk + 2];
    Fitter::power_coefs(spc, &mut r);
    r
}

/// getsame(): is each sorted point the same (to 13 digits) as the one before it?
fn same_as_previous(data: &[f64]) -> Vec<bool> {
    std::iter::once(false)
        .chain((1..data.len()).map(|i| {
            if data[i] == data[i - 1] {
                true
            } else if data[i] != 0.0 {
                (data[i - 1] / data[i] - 1.0).abs() < 0.0000000000001
            } else {
                false
            }
        }))
        .collect()
}

/// getc1(): basis function i's coefficients in the truncated power basis (k knots)
fn getc1(t: &[f64], c: &mut [f64], i: usize, k: usize) {
    c[..=k + 1].iter_mut().for_each(|v| *v = 0.0);
    if i == 0 {
        let a = t[2] - t[0];
        let b = t[2] - t[1];
        c[2] = 1.0;
        c[3] = -a / b;
        c[4] = -c[2] - c[3];
        c[1] = -3.0 * (t[0] * t[0] + c[3] * t[1] * t[1] + c[4] * t[2] * t[2]);
        c[0] = -t[2] * c[1] - c[2] * a * a * a - c[3] * b * b * b;
    }
    if i == 1 {
        c[k - 1] = 1.0;
        c[k] = (t[k - 3] - t[k - 1]) / (t[k - 1] - t[k - 2]);
        c[k + 1] = -c[k] - c[k - 1];
    }
    if i == 2 {
        getonec1(c, k - 2, t, k - 4);
    }
    if i > 2 {
        getonec1(c, i - 1, t, i - 3);
        let mut d = [0.0; 10];
        getonec1(&mut d, 0, t, i - 2);
        let (mut a, mut b) = (0.0, 0.0);
        for j in 0..4 {
            let r = t[k - 1] - t[i + j - 2];
            a += d[j] * r * r * r;
            let r = t[k - 1] - t[i + j - 3];
            b += c[i + j - 1] * r * r * r;
        }
        for j in 0..4 {
            c[i + j] -= d[j] * b / a;
        }
    }
}

fn getonec1(c: &mut [f64], i: usize, t: &[f64], j: usize) {
    c[i] = 1.0;
    c[i + 3] = (t[j + 2] - t[j]) * (t[j] - t[j + 1]) / ((t[j + 2] - t[j + 3]) * (t[j + 1] - t[j + 3]));
    c[i + 2] = (c[i + 3] * (t[j + 1] - t[j + 3]) + t[j + 1] - t[j]) / (t[j + 2] - t[j + 1]);
    c[i + 1] = -1.0 - c[i + 3] - c[i + 2];
}

fn redo1(spc: &mut Space, irmax: usize, k: usize) {
    let (mut i0, mut i1, i2) = (0usize, 2usize, 3usize);
    if irmax == 2 {
        i1 = 1;
    }
    if irmax == 0 {
        i0 = 1;
    }
    let t = spc.knots.clone();
    let c = &mut spc.basis[0].c1;
    c[..=k + 1].iter_mut().for_each(|v| *v = 0.0);
    let a = t[i2] - t[i0];
    let b = t[i2] - t[i1];
    c[i0 + 2] = 1.0;
    c[i1 + 2] = -a / b;
    c[i2 + 2] = -1.0 - c[i1 + 2];
    c[1] = -3.0 * (t[i0] * t[i0] + c[i1 + 2] * t[i1] * t[i1] + c[i2 + 2] * t[i2] * t[i2]);
    c[0] = -t[i2] * c[1] - c[i0 + 2] * a * a * a - c[i1 + 2] * b * b * b;
}

fn redo2(spc: &mut Space, irmax: usize, k: usize) {
    let (i0, mut i1, mut i2) = (k - 4, k - 3, k - 1);
    if irmax == k - 3 {
        i1 = k - 2;
    }
    if irmax == k - 1 {
        i2 = k - 2;
    }
    let t = spc.knots.clone();
    let c = &mut spc.basis[1].c1;
    c[..=k + 1].iter_mut().for_each(|v| *v = 0.0);
    c[i0 + 2] = 1.0;
    c[i1 + 2] = (t[i0] - t[i2]) / (t[i2] - t[i1]);
    c[i2 + 2] = -1.0 - c[i1 + 2];
}

fn tail_check(spc: &Space) -> Option<i32> {
    if spc.ilow && spc.iupp && spc.basis[0].beta == 0.0 && spc.basis[1].beta == 0.0 {
        return Some(6);
    }
    if spc.ilow && spc.basis[0].beta >= 0.0 {
        return Some(4);
    }
    if spc.iupp && spc.basis[1].beta >= 0.0 {
        return Some(3);
    }
    None
}

/// move beta by -factor times the Newton direction in spc.score (the tails' coefficients
/// on the log scale when their side is unbounded)
fn step(spc: &mut Space, factor: f64) {
    if !spc.ilow {
        spc.basis[0].beta -= factor * spc.score[0];
    } else {
        spc.basis[0].beta = -myexp(factor * spc.score[0] + mylog(-spc.basis[0].beta));
    }
    if !spc.iupp {
        spc.basis[1].beta -= factor * spc.score[1];
    } else {
        spc.basis[1].beta = -myexp(factor * spc.score[1] + mylog(-spc.basis[1].beta));
    }
    for j in 2..spc.ndim {
        spc.basis[j].beta -= factor * spc.score[j];
    }
}

fn findyl(u: isize, l: isize, x: &[f64]) -> isize {
    let xv = |i: isize| x[i as usize];
    if xv(l) == xv(u) {
        return -1;
    }
    let mut i = (u + l - 1) / 2;
    if xv(i) != xv(u) {
        return i;
    }
    i = (i + l) / 2;
    if xv(i) != xv(u) {
        return i;
    }
    l
}
fn findyr(u: isize, l: isize, x: &[f64]) -> isize {
    let xv = |i: isize| x[i as usize];
    if xv(l) == xv(u) {
        return -1;
    }
    let mut i = (u + l + 1) / 2;
    if xv(i) != xv(l) {
        return i;
    }
    i = (i + u) / 2;
    if xv(i) != xv(l) {
        return i;
    }
    u
}
fn findl(ll: &mut isize, uu: &mut isize, mind: usize, x: &[f64], nx: usize, knt: f64) -> isize {
    let mind = mind as isize;
    *uu = dlocation(0, x, nx, knt);
    if *uu < mind {
        return -1;
    }
    let mut i = (*uu - 1) / 2;
    if *uu - i < mind + 1 {
        i = *uu - mind - 1;
    }
    *ll = 0;
    *uu -= mind + 1;
    i
}
fn findr(ll: &mut isize, uu: &mut isize, mind: usize, x: &[f64], nx: usize, knt: f64) -> isize {
    let (mind, nxi) = (mind as isize, nx as isize);
    *ll = dlocation(1, x, nx, knt);
    if nxi - 1 - *ll < mind {
        return -1;
    }
    let mut i = (nxi + *ll) / 2;
    if i - *ll < mind + 1 {
        i = *ll + mind + 1;
    }
    *uu = nxi - 1;
    *ll += mind + 1;
    i
}
fn findm(ll: &mut isize, uu: &mut isize, mind: usize, x: &[f64], nx: usize, k0: f64, k1: f64) -> isize {
    let mind = mind as isize;
    *ll = dlocation(1, x, nx, k0);
    *uu = dlocation(0, x, nx, k1);
    if *uu - *ll < 2 * mind + 1 {
        return -1;
    }
    *uu -= mind + 1;
    *ll += mind + 1;
    (*uu + *ll) / 2
}
/// the lowest index with x >= k (what = 0) or the highest with x <= k (what = 1)
fn dlocation(what: i32, x: &[f64], nx: usize, k: f64) -> isize {
    if what == 1 {
        if x[0] > k {
            return 0;
        }
        if x[nx - 1] <= k {
            return nx as isize - 1;
        }
        for i in 0..nx - 1 {
            if x[i + 1] > k && x[i] <= k {
                return i as isize;
            }
        }
    }
    if x[nx - 1] < k {
        return nx as isize - 1;
    }
    if x[0] >= k {
        return 0;
    }
    for i in 1..nx {
        if x[i] >= k && x[i - 1] < k {
            return i as isize;
        }
    }
    nx as isize
}

/// five(): the starting knots' quantiles (more of them in the tails), placed on the data
fn five(data: &[f64], k: usize, ilow_inf: bool, iupp_inf: bool, same: &[bool]) -> Vec<f64> {
    let n1 = data.len();
    let mut rr = vec![0.0; 2 * k + 2];
    match (ilow_inf as u8) + (iupp_inf as u8) {
        2 => five00(&mut rr, k, n1),
        1 => five01(&mut rr, k, n1, iupp_inf),
        _ => {
            for i in 0..k {
                rr[i] = i as f64 / (k - 1) as f64;
            }
        }
    }
    let mut ee = vec![0.0; n1 + 1];
    let mut h1 = vec![0.0; n1 + 2];
    ee[0] = 1.0;
    h1[0] = 0.0;
    h1[1] = 1.0;
    let mut l = 0usize;
    for i in 1..n1 {
        if same[i] {
            h1[l + 1] += 1.0;
        } else {
            l += 1;
            ee[l] = data[i];
            h1[l + 1] = h1[l] + 1.0;
        }
    }
    for i in 0..l {
        h1[i] = 0.5 * (h1[i] + h1[i + 1]);
    }
    let h2 = h1[0];
    let mut h3 = 0.0;
    for v in h1[..l].iter_mut() {
        *v -= h2;
        if *v > h3 {
            h3 = *v;
        }
    }
    for v in h1[..l].iter_mut() {
        *v /= h3;
    }
    let mut kts = vec![0.0; k];
    kts[0] = data[0];
    kts[k - 1] = data[n1 - 1];
    for i in 1..k - 1 {
        let (mut g1, mut g2) = (0usize, l);
        for j in 0..l {
            if h1[j] <= rr[i] && j > g1 {
                g1 = j;
            }
            if h1[j] > rr[i] && j < g2 {
                g2 = j;
            }
        }
        let (a, b) = (h1[g1], h1[g2]);
        let w = (rr[i] - a) / (b - a);
        kts[i] = w * ee[g2] + (1.0 - w) * ee[g1];
    }
    kts
}
fn five01(rr: &mut [f64], k: usize, n: usize, iupp_inf: bool) {
    five00(rr, 2 * k - 1, 2 * n);
    for v in rr[..k].iter_mut() {
        *v *= 2.0;
    }
    // il == 0: the upper side is the bounded one
    if !iupp_inf {
        let src: Vec<f64> = rr[..2 * k - 1].to_vec();
        for i in 0..k {
            rr[i] = 1.0 - src[2 * k - 2 - i];
        }
    }
}
fn five00(rr: &mut [f64], k: usize, n: usize) {
    let fi = 4.0;
    let kf = k as f64;
    let nf = n as f64;
    let j = ((kf - 1.0) / 2.0 + 0.99).floor() as usize;
    let j2 = ((kf - 1.0) / 2.0).floor() as usize;
    let mut eps1 = fi - ((nf - 1.0) / fi).powf(1.0 / (j as f64 - 1.0));
    if eps1 > 0.0 {
        eps1 = 0.0;
    }
    let mut eps2 = fi - 1.0;
    for v in rr[..k].iter_mut() {
        *v = 0.0;
    }
    rr[0] = 1.0;
    rr[k] = nf;
    let mut i1 = 0;
    while i1 < 100 {
        if i1 == 0 || eps2 - eps1 > 0.0001 {
            let eps = (eps1 + eps2) / 2.0;
            let mut s = 1.0;
            let mut w = fi;
            for i in 1..=j2 {
                s += w;
                rr[i] = s;
                rr[k - i - 1] = nf + 1.0 - s;
                let mut v = fi - i as f64 * eps;
                if v < 1.0 {
                    v = 1.0;
                }
                w *= v;
            }
            if 2 * j == k {
                s += w / 2.0;
            } else {
                rr[j] = (nf + 1.0) / 2.0;
            }
            if 2.0 * s >= nf + 1.0 {
                eps1 = eps;
            } else {
                eps2 = eps;
            }
            i1 += 1;
        } else {
            i1 = 100;
        }
    }
    for v in rr[..k].iter_mut() {
        *v = (*v - 1.0) / (nf - 1.0);
    }
}

/// Fit a logspline density to x (logspline::logspline())
pub fn logspline(x: &[f64], opt: &LsOptions) -> Result<Logspline, LsError> {
    let mut data: Vec<f64> = x.iter().copied().filter(|v| !v.is_nan()).collect();
    let fail = |m: &str| Err(LsError { code: 0, message: m.to_string() });
    {
        let mut u = data.clone();
        u.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        u.dedup();
        if u.len() < 3 {
            return fail("Not enough unique values");
        }
    }
    let n = data.len();
    if n < 10 {
        return fail("not enough data");
    }
    data.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    if let Some(lb) = opt.lbound {
        if data[0] < lb {
            return fail("data below lbound");
        }
    }
    if let Some(ub) = opt.ubound {
        if data[n - 1] > ub {
            return fail("data above ubound");
        }
    }
    let mut range = (data[0], data[n - 1]);
    if let Some(lb) = opt.lbound {
        range = (range.0.min(lb), range.1.max(lb));
    }
    if let Some(ub) = opt.ubound {
        range = (range.0.min(ub), range.1.max(ub));
    }
    let user_knots = opt.knots.is_some();
    let mut kts = vec![0.0; MD];
    let mut nknots: i64 = -(opt.nknots as i64);
    if let Some(k) = &opt.knots {
        if opt.maxknots > 0 && k.len() > opt.maxknots + 1 {
            return fail("maxknots < length(knots)-1");
        }
        let mut k = k.clone();
        k.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        if let Some(lb) = opt.lbound {
            if k[0] < lb {
                return fail("data (knots) below lbound");
            }
        }
        if let Some(ub) = opt.ubound {
            if k[k.len() - 1] > ub {
                return fail("data (knots) above ubound");
            }
        }
        if k.len() < 3 {
            return fail("need at least three starting knots");
        }
        if k.len() > MD - 5 {
            return fail(&format!("at most {} knots possible", MD - 5));
        }
        nknots = k.len() as i64;
        kts[..k.len()].copy_from_slice(&k);
    }
    // nlogcensor()
    let same = same_as_previous(&data);
    let nf = n as f64;
    let mut ndmax: i64 = opt.maxknots as i64;
    let mut mind = opt.mind.unwrap_or(0) as i64;
    if mind < 1 {
        mind = (2.5 * nf.powf(0.2) + 0.5) as i64;
        if (n as i64) / mind < 10 {
            mind = n as i64 / 10;
        }
        if mind < 3 {
            mind = 3;
        }
    }
    let mut strt = nknots;
    let alpha = match opt.penalty {
        Some(p) if p >= 0.0 => p,
        _ => mylog(nf),
    };
    let (ilow_inf, iupp_inf) = (opt.lbound.is_none(), opt.ubound.is_none());
    if ndmax == 0 {
        ndmax = -((4.0 * nf.powf(0.2) + 1.0).floor() as i64);
    }
    if ndmax > MAXKNOTS as i64 {
        ndmax = MAXKNOTS as i64;
    }
    if strt <= 0 {
        let mut k = if nknots < 0 { -nknots } else { (2.5 * nf.powf(0.2) + 1.0).floor() as i64 };
        if k < 3 {
            k = 3;
        }
        let k5 = five(&data, k as usize, ilow_inf, iupp_inf, &same);
        kts[..k as usize].copy_from_slice(&k5);
        strt = k;
    }
    if ndmax > 0 && strt > ndmax + 1 {
        strt = ((ndmax + 3) as f64 / 2.0).floor() as i64;
    }
    if ndmax < 0 && strt > -ndmax {
        strt = ((3 - ndmax) as f64 / 2.0).floor() as i64;
    }
    let mut f = Fitter::new(data.clone());
    let mut best = Space::new(n);
    best.ilow = ilow_inf;
    best.iupp = iupp_inf;
    best.low = opt.lbound.unwrap_or(0.0);
    best.upp = opt.ubound.unwrap_or(0.0);
    // the starting knots and the data points at them
    {
        let s = strt as usize;
        best.nk = s;
        best.ndim = s - 1;
        best.knots[..s].copy_from_slice(&kts[..s]);
        let mut j = 0usize;
        let mut y = -1e100;
        let mut i = 0usize;
        while i < n {
            let xv = data[i];
            if y <= best.knots[j] && xv > best.knots[j] {
                best.iknots[j] = i;
                j += 1;
                if j == best.nk {
                    break;
                }
                continue;
            } else {
                y = xv;
            }
            i += 1;
        }
        if j == best.nk - 1 {
            best.iknots[best.nk - 1] = n - 1;
        }
        if j + 1 < best.nk {
            return Err(ls_err(17, user_knots));
        }
        if best.iknots[1] == 0 {
            return Err(ls_err(18, user_knots));
        }
    }
    let mut logs = vec![-1e150; MAXKNOTS];
    let mut ad = vec![0i32; MAXKNOTS];
    let (code, ndim_out) = nlsd(&mut f, &mut best, alpha, ndmax, mind as usize, &mut logs, &mut ad);
    if code > 0 && code < 100 {
        return Err(ls_err(code, user_knots));
    }
    // the coefficients in the truncated power basis, normalized
    let nk = best.nk;
    let mut c = vec![0.0; nk + 2];
    for (i, ci) in c.iter_mut().enumerate() {
        *ci = best.basis[..nk - 1].iter().map(|b| b.beta * b.c1[i]).sum();
    }
    c[0] += mylog(best.cth);
    let mut logl = Vec::new();
    for d in 1..=ndim_out {
        if ad[d] != 0 {
            logl.push((d + 2, ad[d], logs[d]));
        }
    }
    Ok(Logspline {
        knots: best.knots[..nk].to_vec(),
        coef_pol: [c[0], c[1]],
        coef_kts: c[2..].to_vec(),
        logl,
        maxknots: ndim_out + 2,
        penalty: alpha,
        bound: (opt.lbound.is_some(), opt.lbound.unwrap_or(0.0), opt.ubound.is_some(), opt.ubound.unwrap_or(0.0)),
        samples: n,
        range,
        mind: mind as usize,
        not_all_fitted: code > 100,
    })
}

/// nlsd(): stepwise addition, then deletion, keeping the model with the smallest
/// penalized criterion; returns (code, the reported largest dimension)
fn nlsd(f: &mut Fitter, best: &mut Space, alpha: f64, ndmax0: i64, mind: usize, logs: &mut [f64], ad: &mut [i32]) -> (i32, usize) {
    let n = f.n;
    let mut trynew = Space::new(n);
    let mut current = Space::new(n);
    current.copy_from(best);
    // copy_from copies only the used part; the starting space's bounds and knots
    current.iknots.copy_from_slice(&best.iknots);
    current.knots.copy_from_slice(&best.knots);
    if !f.startspace(&mut current, 1) {
        return (39, 0);
    }
    let ndm2 = ndmax0;
    let mut ndmax = ndmax0.unsigned_abs() as usize;
    best.aic = 1e150;
    let (mut oops, mut oops2, mut oops3, mut coco) = (0i32, 0i32, false, 0i32);
    let mut xxa = 0.0;
    let mut add = true;
    loop {
        if !oops3 {
            oops = f.iter(&mut current, &mut xxa);
        }
        if (oops > 0 || oops3) && ndmax > current.ndim {
            loop {
                let mut i = -1;
                while i > -4 {
                    xxa = 0.0;
                    coco += 1;
                    if !f.startspace(&mut current, i) {
                        return (39, 0);
                    }
                    if coco == 10 {
                        return (39, 0);
                    }
                    oops = f.iter(&mut current, &mut xxa);
                    oops2 += 1;
                    if oops == 0 {
                        break;
                    }
                    i -= 1;
                }
                if !(oops != 0 && ndmax > current.ndim) {
                    break;
                }
            }
        }
        if oops2 > 2 {
            oops2 -= 1;
        }
        if oops != 0 {
            if best.aic < -1.0e149 {
                return (40, 0);
            }
            current.copy_from(best);
            add = false;
        }
        if oops == 0 {
            let d = current.ndim - 1;
            logs[d] = current.aic;
            ad[d] = 1;
            current.aic = current.ndim as f64 * alpha - 2.0 * current.aic;
            if current.ndim == ndmax {
                add = false;
            }
            if current.aic < best.aic {
                best.copy_from(&current);
            }
        }
        if add && ndm2 < 0 {
            let nd = current.ndim;
            for i in 2..nd.saturating_sub(2) {
                if logs[nd - 1] - logs[i - 1] < (nd - i) as f64 / 2.0 - 0.5 {
                    add = false;
                    ndmax = nd;
                }
            }
        }
        if add {
            add = f.adddim(&mut current, &mut trynew, mind);
            if !add && oops2 < 2 {
                ndmax = current.ndim;
            }
            if !add && oops2 >= 2 {
                oops3 = true;
                add = true;
            }
        }
        if !add {
            break;
        }
    }
    if current.ndim > 2 {
        loop {
            if ndmax > 2 {
                f.remdim(&mut current, &mut trynew);
            }
            let o = f.iter(&mut current, &mut xxa);
            if o != 0 {
                return (o + 100, ndmax - 1);
            }
            let d = current.ndim - 1;
            if current.aic > logs[d] {
                logs[d] = current.aic;
                ad[d] = 2;
            }
            current.aic = current.ndim as f64 * alpha - 2.0 * current.aic;
            if current.aic < best.aic {
                best.copy_from(&current);
            }
            if !(current.aic - best.aic < alpha * (current.ndim as f64 - 2.0)) {
                break;
            }
        }
    }
    (if oops2 > 0 { 100 } else { 0 }, ndmax - 1)
}

impl Logspline {
    /// log density at q (dlogspline(log = TRUE))
    pub fn log_density(&self, q: f64) -> f64 {
        if self.bound.0 && q < self.bound.1 {
            return f64::NEG_INFINITY;
        }
        if self.bound.2 && q > self.bound.3 {
            return f64::NEG_INFINITY;
        }
        let mut y = self.coef_pol[0] + q * self.coef_pol[1];
        for (t, b) in self.knots.iter().zip(&self.coef_kts) {
            let d = q - t;
            if d > 0.0 {
                y += b * d * d * d;
            }
        }
        y
    }
    pub fn density(&self, q: f64) -> f64 {
        self.log_density(q).exp()
    }

    /// the piecewise cubics of rpqlsd(): integration points kpl and the log density's
    /// polynomial on each piece; `four` places three more points between knots
    fn pieces(&self, lo: f64, hi: f64, four: bool) -> (Vec<f64>, Vec<[f64; 4]>) {
        let lk = self.knots.len();
        let knots = &self.knots;
        let nk = if four { 4 * lk - 2 } else { lk + 1 };
        let mut kpl = vec![0.0; nk + 1];
        let mut cpl = vec![[0.0; 4]; nk + 1];
        for i in 0..=nk {
            if i > 0 && i < nk {
                if four {
                    let j = ((i - 1) as f64 / 4.0).floor() as usize;
                    let r = i as f64 / 4.0 - j as f64 - 0.25;
                    kpl[i] = if r > 0.01 { (1.0 - r) * knots[j] + r * knots[j + 1] } else { (1.0 - r) * knots[j] };
                } else {
                    kpl[i] = knots[i - 1];
                }
            }
            if i == 0 {
                kpl[0] = knots[0] - 1.0;
                if self.bound.0 {
                    kpl[0] = self.bound.1;
                } else if lo < kpl[0] {
                    kpl[0] = lo - 1.0;
                }
            }
            if i == nk {
                kpl[nk] = knots[lk - 1] + 1.0;
                if self.bound.2 {
                    kpl[nk] = self.bound.3;
                } else if hi + 1.0 > kpl[nk] {
                    kpl[nk] = hi + 1.0;
                }
            }
            let mut c = [self.coef_pol[0], self.coef_pol[1], 0.0, 0.0];
            let step = if four { 4 } else { 1 };
            let mut j = 0;
            while i > j * step && j < lk {
                let b = self.coef_kts[j];
                let t = knots[j];
                c[3] += b;
                c[2] -= 3.0 * b * t;
                c[1] += 3.0 * b * t * t;
                c[0] -= b * t * t * t;
                j += 1;
            }
            if i + 1 >= nk {
                c[3] = 0.0;
                c[2] = 0.0;
            }
            cpl[i] = c;
        }
        (kpl, cpl)
    }

    fn cum(&self, kpl: &[f64], cpl: &[[f64; 4]]) -> Vec<f64> {
        let nk = kpl.len() - 1;
        let mut ppl = vec![0.0; nk + 1];
        ppl[1] = if self.bound.0 { z2int(kpl[0], kpl[1], &cpl[0]) } else { z1int(kpl[1], &cpl[0], 1) };
        for i in 1..nk - 1 {
            ppl[i + 1] = z3int(kpl[i], kpl[i + 1], &cpl[i], false) + ppl[i];
        }
        ppl[nk] = if self.bound.2 { z2int(kpl[nk - 1], kpl[nk], &cpl[nk - 1]) } else { z1int(kpl[nk - 1], &cpl[nk - 1], -1) } + ppl[nk - 1];
        ppl
    }

    /// The setup shared by cdf() and quantile(): pieces, their cumulative probabilities
    /// (renormalized), as rpqlsd() does for sorted arguments from lo to hi
    fn setup(&self, lo: f64, hi: f64) -> (Vec<f64>, Vec<[f64; 4]>, Vec<f64>) {
        let (mut kpl, mut cpl) = self.pieces(lo, hi, false);
        let mut ppl = self.cum(&kpl, &cpl);
        let nk = kpl.len() - 1;
        if ppl[nk] < 0.99999 || ppl[nk] > 1.00001 {
            let (k2, c2) = self.pieces(lo, hi, true);
            kpl = k2;
            cpl = c2;
            ppl = self.cum(&kpl, &cpl);
        }
        let nk = kpl.len() - 1;
        let tot = ppl[nk];
        for c in cpl.iter_mut() {
            c[0] += (1.0 / tot).ln();
        }
        for p in ppl.iter_mut() {
            *p /= tot;
        }
        (kpl, cpl, ppl)
    }

    /// distribution function at each q (plogspline())
    pub fn cdf(&self, q: &[f64]) -> Vec<f64> {
        if q.is_empty() {
            return Vec::new();
        }
        let mut ord: Vec<usize> = (0..q.len()).collect();
        ord.sort_by(|&a, &b| q[a].partial_cmp(&q[b]).unwrap_or(std::cmp::Ordering::Equal));
        let qs: Vec<f64> = ord.iter().map(|&i| q[i]).collect();
        let (kpl, cpl, ppl) = self.setup(qs[0], qs[qs.len() - 1]);
        let nk = kpl.len() - 1;
        let lp = qs.len();
        let mut out = vec![0.0; lp];
        let mut j = 0;
        while j < lp && qs[j] <= kpl[0] {
            out[j] = 0.0;
            j += 1;
        }
        // before the first knot
        let fst = j;
        while j < lp && qs[j] <= kpl[1] {
            j += 1;
        }
        for i in fst..j {
            out[i] = if self.bound.0 { z2int(kpl[0], qs[i], &cpl[0]) } else { z1int(qs[i], &cpl[0], 1) };
        }
        for i in 1..nk - 1 {
            let fst = j;
            while j < lp && qs[j] <= kpl[i + 1] {
                j += 1;
            }
            if j > fst {
                getp1(&qs, &mut out, fst, j - 1, &cpl[i], kpl[i], kpl[i + 1], ppl[i], ppl[i + 1]);
            }
        }
        let fst = j;
        while j < lp && qs[j] < kpl[nk] {
            j += 1;
        }
        for i in fst..j {
            out[i] = 1.0 - if self.bound.2 { z2int(qs[i], kpl[nk], &cpl[nk - 1]) } else { z1int(qs[i], &cpl[nk - 1], -1) };
        }
        for v in out[j..].iter_mut() {
            *v = 1.0;
        }
        let mut res = vec![0.0; q.len()];
        for (k, &i) in ord.iter().enumerate() {
            let mut v = out[k];
            if self.bound.0 && q[i] < self.bound.1 {
                v = 0.0;
            }
            if self.bound.2 && q[i] > self.bound.3 {
                v = 1.0;
            }
            res[i] = v;
        }
        res
    }

    /// quantiles (qlogspline()); NaN outside [0, 1]
    pub fn quantile(&self, p: &[f64]) -> Vec<f64> {
        if p.is_empty() {
            return Vec::new();
        }
        let mut ord: Vec<usize> = (0..p.len()).collect();
        ord.sort_by(|&a, &b| p[a].partial_cmp(&p[b]).unwrap_or(std::cmp::Ordering::Equal));
        let ps: Vec<f64> = ord.iter().map(|&i| p[i]).collect();
        // rpqlsd() widens the outer pieces only for its arguments' range, which here are
        // probabilities (as qlogspline() passes them)
        let (kpl, cpl, ppl) = self.setup(ps[0], ps[ps.len() - 1]);
        let nk = kpl.len() - 1;
        let lp = ps.len();
        let mut out = vec![0.0; lp];
        let mut j = 0;
        while j < lp && ps[j] <= ppl[0] {
            out[j] = if self.bound.0 { kpl[0] } else { -1.0e100 };
            j += 1;
        }
        let fst = j;
        while j < lp && ps[j] <= ppl[1] {
            j += 1;
        }
        for i in fst..j {
            out[i] = pqexpi(if self.bound.0 { 2 } else { 1 }, kpl[0], ps[i], &cpl[0]);
        }
        for i in 1..nk - 1 {
            let fst = j;
            while j < lp && ps[j] <= ppl[i + 1] {
                j += 1;
            }
            if j > fst {
                getq1(&ps, &mut out, fst, j - 1, &cpl[i], kpl[i], kpl[i + 1], ppl[i], ppl[i + 1]);
            }
        }
        let fst = j;
        while j < lp && ps[j] < ppl[nk] {
            j += 1;
        }
        for i in fst..j {
            out[i] = pqexpi(if self.bound.2 { 4 } else { 3 }, kpl[nk], 1.0 - ps[i], &cpl[nk - 1]);
        }
        for v in out[j..].iter_mut() {
            *v = if self.bound.2 { kpl[nk] } else { 1.0e100 };
        }
        let mut res = vec![0.0; p.len()];
        for (k, &i) in ord.iter().enumerate() {
            res[i] = if p[i] < 0.0 || p[i] > 1.0 { f64::NAN } else { out[k] };
        }
        res
    }
}

fn z1int(t1: f64, c0: &[f64; 4], j: i32) -> f64 {
    let j = if c0[1] < 0.0 { -j } else { j };
    let mut f1 = mylog((1.0 / c0[1]).abs()) + c0[1] * t1 + c0[0];
    if f1 > 600.0 {
        f1 = 600.0;
    }
    j as f64 * myexp(f1)
}
fn z2int(t1: f64, t2: f64, c0: &[f64; 4]) -> f64 {
    if t2 == t1 {
        return 0.0;
    }
    if c0[1] != 0.0 {
        let i1 = if c0[1] < 0.0 { -1.0 } else { 1.0 };
        let mut f1 = mylog((1.0 / c0[1]).abs()) + c0[1] * t1 + c0[0];
        let mut f2 = f1 + c0[1] * (t2 - t1);
        if f1 > 600.0 {
            f1 = 600.0;
        }
        if f2 > 600.0 {
            f2 = 600.0;
        }
        i1 * myexp(f2) - i1 * myexp(f1)
    } else {
        (t2 - t1) * myexp(c0[0])
    }
}
fn z3int(k1: f64, k2: f64, c: &[f64; 4], six: bool) -> f64 {
    if k2 == k1 {
        return 0.0;
    }
    let (r1, r2) = ((k2 - k1) / 2.0, (k2 + k1) / 2.0);
    let mut vv = 0.0;
    let mut add = |yy: f64, ww: f64| {
        let y = yy * r1;
        let v = r1 * ww;
        vv += v * myexp(pol3(c, r2 - y));
        vv += v * myexp(pol3(c, r2 + y));
    };
    if six {
        for (yy, ww) in YY6.iter().zip(WW6.iter()) {
            add(*yy, *ww);
        }
    } else {
        for (yy, ww) in YY7.iter().zip(WW7.iter()) {
            add(*yy, *ww);
        }
    }
    vv
}
#[allow(clippy::too_many_arguments)]
fn getp1(q: &[f64], p: &mut [f64], f: usize, l: usize, cf: &[f64; 4], k0: f64, k1: f64, p0: f64, p1: f64) {
    let six = l - f > 5;
    p[f] = z3int(k0, q[f], cf, six);
    for i in f + 1..=l {
        p[i] = z3int(q[i - 1], q[i], cf, six) + p[i - 1];
    }
    let r = p[l] + z3int(q[l], k1, cf, six);
    let r = (p1 - p0) / r;
    for v in p[f..=l].iter_mut() {
        *v = p0 + *v * r;
    }
}
#[allow(clippy::too_many_arguments)]
fn getq1(p: &[f64], q: &mut [f64], f: usize, l: usize, cf: &[f64; 4], k0: f64, k1: f64, p0: f64, p1: f64) {
    let r = (k1 - k0) / 100.0;
    let mut f1 = [0.0; 101];
    for (i, v) in f1.iter_mut().enumerate() {
        *v = pol3(cf, k0 + r * i as f64).exp();
    }
    let mut y = [0.0; 51];
    for i in 1..=50 {
        y[i] = y[i - 1] + r * (f1[2 * (i - 1)] + 4.0 * f1[2 * i - 1] + f1[2 * i]) / 3.0;
    }
    let s = (p1 - p0) / y[50];
    for v in y.iter_mut() {
        *v = p0 + *v * s;
    }
    y[0] = p0;
    y[50] = p1;
    let mut i = 0usize;
    let s = 2.0 * r;
    for j in f..=l {
        q[j] = k0 - 1.0;
        loop {
            if p[j] >= y[i] && p[j] <= y[i + 1] {
                q[j] = k0 + s * i as f64 + s * (p[j] - y[i]) / (y[i + 1] - y[i]);
            } else {
                i += 1;
            }
            if !(q[j] < k0 && i < 50) {
                break;
            }
        }
    }
}
/// 1: -inf -> x / 2: t -> x / 3: x -> inf / 4: x -> t
fn pqexpi(version: i32, t: f64, p: f64, cf: &[f64; 4]) -> f64 {
    if cf[1] != 0.0 || version == 1 || version == 3 {
        let p = p * cf[1];
        if version == 1 && p < 0.0 {
            return myexp(600.0);
        }
        if version == 3 && p > 0.0 {
            return -myexp(600.0);
        }
        let t = if version == 2 || version == 4 { myexp(t * cf[1] + cf[0]) } else { t };
        if version == 2 && t + p < 0.0 {
            return myexp(600.0);
        }
        if version == 4 && t - p < 0.0 {
            return -myexp(600.0);
        }
        return match version {
            1 => (mylog(p) - cf[0]) / cf[1],
            2 => (mylog(t + p) - cf[0]) / cf[1],
            3 => (mylog(-p) - cf[0]) / cf[1],
            _ => (mylog(t - p) - cf[0]) / cf[1],
        };
    }
    if version == 2 {
        return t + p / myexp(cf[0]);
    }
    t - p / myexp(cf[0])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// logspline::logspline() 2.1.22 on x_i = qexp((i - 0.5)/300)^1.3 (R), without and with
    /// lbound = 0
    #[test]
    fn matches_logspline_package() {
        let x: Vec<f64> = (1..=300).map(|i| (-(-(i as f64 - 0.5) / 300.0).ln_1p()).powf(1.3)).collect();
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs().max(1.0);
        let f = logspline(&x, &LsOptions::default()).unwrap();
        let kn = [0.00024483538642584097, 0.0042810293871223476, 0.029464519585409674, 0.04527592935538953, 1.6084755491535296];
        assert_eq!(f.knots.len(), kn.len());
        for (a, b) in f.knots.iter().zip(kn) {
            assert!(close(*a, b));
        }
        let co = [-0.15531159890016122, 160.50675597577026, -713051.69200046803, 856116.60047460184, -188882.53709576768, 45817.36156808064, 0.26705355332650138];
        for (a, b) in [f.coef_pol[0], f.coef_pol[1]].iter().chain(&f.coef_kts).zip(co) {
            assert!((a - b).abs() <= 1e-7 * b.abs().max(1.0), "{a} {b}");
        }
        for (a, b) in f.quantile(&[0.05, 0.5, 0.95]).iter().zip([0.020183867087206347, 0.618129767114587, 4.0824839475010357]) {
            assert!(close(*a, b));
        }
        for (a, b) in f.cdf(&[0.5, 2.0]).iter().zip([0.44744938932785161, 0.80511190152681555]) {
            assert!(close(*a, b));
        }
        let g = logspline(&x, &LsOptions { lbound: Some(0.0), ..Default::default() }).unwrap();
        let want = [0.00024483538642584097, 0.0042730133890180903, 1.7491126295235857, 0.47576103189180241, -2.8929890368252216,
                    107.10401027816067, -107.35127312925738, 0.24726285109670251];
        let got: Vec<f64> = g.knots.iter().chain(&g.coef_pol).chain(&g.coef_kts).copied().collect();
        assert_eq!(got.len(), want.len());
        for (a, b) in got.iter().zip(want) {
            assert!((a - b).abs() <= 1e-7 * b.abs().max(1.0), "{a} {b}");
        }
        assert_eq!(g.log_density(-0.1), f64::NEG_INFINITY);
    }

    #[test]
    fn refuses_what_logspline_refuses() {
        assert_eq!(logspline(&[1.0, 2.0, 3.0], &LsOptions::default()).unwrap_err().message, "not enough data");
        let x = [1.0, 2.0, 1.0, 2.0, 1.0, 2.0, 1.0, 2.0, 1.0, 2.0, 1.0];
        assert_eq!(logspline(&x, &LsOptions::default()).unwrap_err().message, "Not enough unique values");
    }
}
