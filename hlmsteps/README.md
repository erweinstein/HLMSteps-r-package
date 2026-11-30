# hlmsteps

Step-by-step hierarchical linear models in R, in the style of the HLM program.

**Status: early development (0.0.1). Not yet released; results checked against HLM 8.2 as described below.**

Students using HLM make each modeling choice before anything runs: which level-1 predictors to include and how to center them; for each level-1 coefficient, what predicts it at level 2 and whether it varies randomly; and the estimation method. `hlmsteps` keeps that sequence and prints the model level by level, then as a single combined equation. Its output follows HLM's:
- σ² and τ (as variances and as correlations);
- reliabilities;
- fixed effects with model-based and robust standard errors and HLM's approximate degrees of freedom;
- variance-component chi-square tests;
- deviance and number of parameters;
- the level-2 residual file;
- multivariate hypothesis tests and model comparisons.

## A two-level model, one choice at a time

```r
library(hlmsteps)
hsb <- hlm_data(level1 = read.csv(system.file("extdata", "hsb1.csv", package = "hlmsteps")),
                level2 = read.csv(system.file("extdata", "hsb2.csv", package = "hlmsteps")),
                id2 = "id")
hsb                                    # descriptive statistics for each level, as in HLM's MDM step

m <- hlm_model(hsb, outcome = "mathach") |>
  level1("ses", center = "group") |>                   # SES centered on the school mean
  level2("intercept", predictors = "sector") |>        # the intercept varies randomly (HLM's default)
  level2("ses", predictors = "sector", random = TRUE)  # the SES slope varies too
m                                      # prints the level-1, level-2 and combined equations

fit <- run_model(m)                    # REML, as in HLM
fit                                    # HLM-style output
fixed_effects(fit, robust = TRUE)
variance_components(fit)
residuals(fit)                         # HLM's level-2 residual file (EB, OLS, fitted, posterior variances, ...)
```

```
Level-1 model
    MATHACH_ij = β0j + β1j*(SES_ij - mean_j(SES)) + r_ij
Level-2 model
    β0j = γ00 + γ01*SECTOR_j + u0j
    β1j = γ10 + γ11*SECTOR_j + u1j
Combined model
    MATHACH_ij = γ00 + γ01*SECTOR_j + γ10*SES_ij + γ11*SECTOR_j*SES_ij +
        u0j + u1j*SES_ij + r_ij
```

Other steps:
- `level3()` writes three-level models.
- `estimation(method = "ML")` switches to full ML.
- `outcome_distribution("bernoulli")` fits a 0/1 outcome. PQL is the default, as in HLM; `estimation(method = "AGQ")` gives exact ML.
- `test_fixed(fit, c("01", "11"))` runs a multivariate hypothesis test.
- `compare_models(big, small)` runs a likelihood-ratio test.
- `outcome_distribution("poisson", exposure = ...)` fits counts.
- `level1_variance(spec, "female")` models a heterogeneous level-1 variance and tests homogeneity.
- `residuals_level1(fit)` gives HLM's level-1 residual file.
- `plot_level2(fit, "age19", at = list(logmom = "quartiles"))` draws HLM's level-2 model graphs; `plot_level1()` draws EB-based trajectories for individual units, with their data.
- `hlm_guide(data)` asks each modeling question in turn, for students new to R.

## How results compare with HLM

Every number below was compared with HLM 8.2 (`hlm2.exe`, `hlm3.exe`) run to convergence (`stopval:0.0000000001`) on the same data. The comparison scripts and HLM outputs are kept with the project notes.

| Model | Datasets | Agreement with HLM |
|---|---|---|
| Two-level linear, REML and ML; random and fixed slopes, level-2 predictors on both, all three centering options, units without enough data | Radon (16 models), High School and Beyond (10 models), Huttenlocher vocabulary (4 models) | Deviance to about 10⁻⁵. Fixed effects, model-based and robust SEs to 10⁻⁵. d.f., parameter counts and chi-square d.f. exact. σ², τ, chi-squares and reliabilities to HLM's printed precision. |
| Level-2 residual file | HSB | EB, OLS, fitted values, EB coefficients, PV, PVC and MDIST match HLM's file, up to HLM's own convergence. CHIPCT, LNTOTVAR, OLSRSVAR and MDRSVAR (HLM's Stata files spell it MSRSVAR) identical to HLM's (three models), computed with HLM's own formulas (see `?residuals.hlm_fit`). By default LNTOTVAR and MDRSVAR are centered at the unit mean, as the HLM manual describes and its worked example shows; `residuals(fit, compat = TRUE)` gives HLM 8.2's uncentered values. |
| Multivariate hypothesis tests | Vocabulary | Wald chi-square (model-based and robust) reproduced. |
| Three-level linear (full ML, as in HLM3) | EG / Chicago schools (6 models) | Deviance to 10⁻⁵. Fixed effects, SEs, robust SEs and all of HLM3's d.f. rules exact. Reliabilities and chi-squares exact (to HLM3's convergence: at stopval 10⁻¹⁰ they agree to 10⁻⁶). |
| Two-level Bernoulli, PQL (HLM's default) | HSB (math ≥ 15) | Unit-specific coefficients, model-based and robust SEs, and τ identical to HLM. Population-average coefficients, model-based and robust SEs identical too (HLM's one-step rule, found in its code; also for Poisson, binomial and two random effects). |
| Two-level Bernoulli, adaptive Gauss–Hermite quadrature | HSB (math ≥ 15) | Coefficients, SEs, τ, odds-ratio intervals and deviance identical to HLM's AGQ output. |
| Two-level Poisson (log link, optional exposure), PQL and AGQ | HSB (a count made from math scores) | Coefficients, SEs, robust SEs, τ and AGQ deviance identical to HLM. |
| Heterogeneous level-1 variance, log σ² = α0 + α1·C | HSB (FEMALE) | α and its SEs (expected information), fixed effects, robust SEs, τ, chi-square and the homogeneity test (χ² = 11.64391) identical to HLM. |
| Standard errors of σ² and τ (full ML) | Radon, HSB, EG | Identical to HLM: inverse expected information. |
| Diagonal τ (`estimation(tau = "diagonal")`) | HSB | Identical to HLM's `diagonalizetau`. |
| Level-1 residual file | HSB | OLS fitted values exact; EB fitted values up to HLM's convergence. |
| Three-level residual files (`residuals3()`) | EG | Every column of HLM3's level-2 and level-3 files to within 10⁻⁶. |
| Cross-classified models (`hlm_data_crossed()`, `level2_crossed()`, `run_crossed()`; HLM's HCM2) | HCM2's example data (5 variants) and simulated data | Deviance, fixed effects and SEs identical to HCM2 (full ML), with HCM2's d.f. rules; identical to lme4 under REML and ML. HCM2's variance-component chi-squares and their d.f. identical too (formula found in `hcm2.exe`). |
| Three-level Bernoulli and Poisson, PQL (HLM3's method) | EG (HI = math above 0; CNT, a count) | Coefficients, SEs, robust SEs, τ's, chi-squares (two levels) and reliabilities agree with HLM3 up to its convergence. Population-average model identical to HLM3, given its unit-specific estimates. |
| Two-level Bernoulli, Laplace-6 (`estimation(method = "Laplace6")`, HLM's `laplace6`) | HSB (4 models) | Coefficients within 10⁻⁵, τ within 3 × 10⁻⁵, deviance within 10⁻⁴. SEs of the coefficients and of τ identical to HLM's (3 models): HLM uses the inverse of the outer product of the units' scores, not the inverse Hessian. |
| Chi-square tests for PQL fits | HSB, EG | Identical to HLM: unit-by-unit OLS on the working variate. |
| Ordinal outcomes (`outcome_distribution("ordinal")`; cumulative logits with thresholds, PQL) | HSB (math in 3 and 4 ordered categories) | Coefficients, thresholds, model-based and robust SEs, d.f., τ, chi-squares and reliabilities identical to HLM2. With a nearly zero slope variance, HLM's EM is still creeping toward the boundary after 5,000 iterations; `hlmsteps` gives the boundary solution it is heading for. |
| Multinomial outcomes (`outcome_distribution("multinomial")`; baseline-category logits, PQL) | HSB (math in 3 and 4 categories) | Coefficients, SEs, robust SEs, d.f., τ (all categories), chi-squares identical to HLM2 (3 categories); 4 categories with random slopes agree to HLM's convergence. Different level-2 equations per category (`level2(..., category = m)`) also identical to HLM2. |
| Three-level ordinal and multinomial outcomes (PQL, HLM3) | EG (math in 3 ordered categories) | Ordinal: coefficients, threshold, SEs, robust SEs, d.f., τ at both levels, chi-squares at both levels agree with HLM3 to its convergence (10⁻⁴). Multinomial: within 3 × 10⁻⁴ of HLM3, which hadn't converged after 500 iterations (τ on the boundary). The level-3 equations are the same for every category. |
| Plausible values and multiple imputation (`hlm_combine()`) | HSB with 5 plausible values | Averages and Rubin's-rules SEs as in HLM2's `plausvals:` output; HLM keeps the single-fit d.f. |
| No level-1 intercept (`level1(..., intercept = FALSE)`) and random effects without a fixed effect (`level2(..., intercept = FALSE)`; also `level3()`) | HSB (indicators for girls and boys; a random-only SES slope), EG | Coefficients, SEs, robust SEs, d.f. (each equation counts only its own fixed effects), τ, chi-squares and their d.f. identical to HLM2 and HLM3. HLM keeps the numbering (β1, β2 without β0). |
| Equality constraints on fixed effects (`constrain_fixed()`, HLM's `CONSTRAIN:`) | HSB (two sets; a level-2 effect equal to a fixed level-1 slope) | Coefficients, SEs, robust SEs, d.f., chi-squares, deviance and parameter count identical to HLM2. As in HLM, each set is printed once, under its first member, marked "*". Linear models only. |
| Least-squares tables (`least_squares()`, `print(fit, full = TRUE)`) | HSB | OLS estimates with OLS and robust SEs, σ², the least-squares deviance (REML and ML) and the average unit OLS coefficients identical to HLM2's full output. |
| Exploratory analysis of level-2 predictors (`level2(..., explore = )`, `exploratory()`) | HSB (the manual's example) | HLM's "t-to-enter" table: a simple regression of each EB residual on each candidate; identical. |
| Fixed intercepts with random coefficients (`firc()`, HLM's FIRC) | HSB (2 models) | Coefficients, SEs, robust SEs, d.f., σ², τ and their SEs, chi-squares (including which units have enough data) agree with HLM2 to its convergence. HLM's deviance (the integrated likelihood, with its parity rule; `deviance(fit, compat = TRUE)`) reproduced exactly. With a binary random slope HLM2's FIRC iterations settle about 10% below the likelihood's maximum for that slope's variance (not a convergence issue; reason unknown). FIRC with no random slope identical in every number. |
| Known level-1 variances (`known_variance()`, HLM's `varianceknown:`; meta-analysis) | HSB school means; the manual's teacher-expectancy meta-analysis | Coefficients, SEs, robust SEs, τ (and its SE under ML), chi-square and reliability identical; HLM's deviance (which leaves out Σ log v) with `compat = TRUE`. |
| Spatial dependence between level-2 units (`spatial()`, HLM's `dospatialcorrelation:`) | HSB with a grid contiguity | σ², τ, ρ, fixed effects, SEs, deviance, the test of ρ = 0 and the average level-2 variance identical to HLM2. W is row-standardized. HLM's "average level-2 covariance" is twice the actual average. |
| Centering a level-2 variable in some equations only | HSB | HLM centers it in every equation; `hlmsteps` follows the specification and notes the difference, or follows HLM with `compat = TRUE`. |
| Sampling weights (`sampling_weights()`; level 1, level 2 or both, normalized as HLM does) | HSB with random test weights (11 runs, 4 models) | HLM2's weighted EM uses σ² = SS/(N − q) (q = level-2 random effects); with that rule every estimate, SE and the deviance agree to HLM's printed digits on random-intercept models, and to HLM's convergence with random slopes. Weighted runs are full ML, as in HLM2. |
| Latent variable regression at three levels (`latent_regression()` on an HLM3 fit; HLM3's `LVR-BETA`) | EG | Coefficients, SEs, residual variance and HLM's SE of the intercept "difference" identical to HLM3 (HLM adds Var(γ_o0) + 2α·Cov(γ_p0, γ_o0) to the delta-method variance; both are reported, at two and three levels). |
| Four-level models (`hlm_data(..., level4 =, id4 =)`, `level4()`; HLM4) | Simulated 4-level data (6 models) | Deviance, fixed effects and SEs identical where HLM4 converges; HLM4's d.f. rules exact in all 6. With random slopes at levels 2–4, HLM4 stops short of the ML maximum (lme4 agrees with `hlmsteps`). Variance-component chi-squares, their d.f. and reliabilities at levels 2–4 exact (4 models; at HLM4's printed estimates where it hadn't converged). |
| Multivariate models from incomplete data (`level1_covariance()`; HMLM and HMLM2) | Simulated growth data, 5 occasions with missing waves, two and three levels | Unrestricted, homogeneous, heterogeneous and log-linear level-1 covariance: Δ and its SEs, σ²_t, α, τ, fixed effects, model-based and robust SEs, d.f., deviances and the model-comparison table identical to HMLM/HMLM2. AR(1): `hlmsteps` reaches a higher likelihood than HLM (its Fisher scoring stopped near the boundary). HMLM2 prints its SEs of Δ in the wrong cells; `compat = TRUE` copies that layout. |
| Three-level cross-classified models (`hlm_data_crossed(..., clusters =, cluster_id =)`, `level3_crossed()`, `run_crossed(cumulative =)`; HCM3) | Simulated students × teachers within schools, with school changers (15 models) | Deviance, parameter count and HCM3's d.f. rules identical in all 15; estimates within about 10⁻⁴ where HCM3 converged. The cumulative Z-structure (teacher and school effects that persist) reproduces HCM3's deviance exactly. Variance-component chi-squares and their d.f. at the row, column and cluster levels exact at HCM3's estimates, including when HCM3 reports them as not computable (rule read from `hcm3.exe`). |
| Hierarchical models with cross-classified random effects (`hlm_data_crossed(..., level2 =, id2 =)`, `level2_within()`; HLMHCM) | Simulated growth data, students within schools × neighborhoods (6 models) | Deviance, fixed effects, SEs, σ², τ, Ω, Δ, d.f. and parameter counts identical to HLMHCM. Variance-component chi-squares (rule read from `hlmhcm.exe`) identical with `run_crossed(compat = TRUE)` in all 6 models, including three slips in HLMHCM 8.2 (posterior instead of sampling variances for columns; the last unit's column estimate used for every level-2 unit; wrong level-2 units after a row without enough data); correct by default. |
| Confidence intervals for variance components (`tau_confint()`, printed under ML) | HSB (3 models) | HLM2's "Approximate confidence intervals of tau variances" and correlation intervals identical with `compat = TRUE`, including HLM's cap on every upper limit (from the first random coefficient), "NS" and its faulty delta method for correlations. By default the correct versions: a log-scale interval and a delta-method Fisher-z interval. |
| Three-level sampling weights (`sampling_weights(level1, level2, level3)`; HLM3) | EG with random test weights at each level, and combined (5 runs) | Deviance, coefficients, model-based and robust SEs, σ² and its SE, τ's, chi-squares and reliabilities identical to HLM3. HLM3 uses conditional weights W(i\|jk), W(j\|k), W(k), fills a level without a weight from the level below, and reports the weighted data's deviance without HLM2's correction. |
| Non-normal outcomes in cross-classified models (`outcome_distribution()` on an HCM2 model; PQL) | Simulated students × neighborhoods × schools (Bernoulli and Poisson, 3 models) | Coefficients, SEs, d.f., τ's and chi-squares identical to HCM2. |
| Grid-search confidence interval for a variance (`tau_gridsearch()`, `estimation(gridsearch = TRUE)`; HLM2's `CI_GRIDSEARCH:y`) | HSB (2 models), radon (2 models) | A "Q-profile" interval: the variances at which the homogeneity statistic, recomputed with τ held there, lies between the chi-square's 2.5th and 97.5th percentiles. HLM's printed limits identical with `compat = TRUE` in 3 runs and the lower limit in the fourth, where one of HLM's held-τ runs didn't converge. HLM computes it only for one random coefficient, and its d.f. count units that aren't in the statistic; the default gives the exact interval. |
| Constraints in three-level and PQL models (`constrain_fixed()`) | EG (HLM3 linear and Bernoulli), HSB Bernoulli | Coefficients, SEs, robust SEs, d.f., τ's, chi-squares, deviance (linear) and the population-average model identical. |
| FIRC with a non-normal outcome (two levels, PQL) and three-level FIRC (fixed level-3 intercepts, HLM3) | HSB Bernoulli (2 models), EG | Bernoulli and Poisson: unit-specific coefficients, SEs, robust SEs, d.f. and chi-square identical, and HLM2's population-average model (found in `hlm2.exe`) identical to 10⁻⁶. Three levels: agrees with HLM3 to its convergence (slow: about 3 minutes); three-level FIRC with a Poisson outcome within 2 × 10⁻⁴. |
| Sampling weights in Bernoulli, binomial and Poisson models (PQL, two levels) | HSB Bernoulli (3 runs) | Identical with level-1, level-2 and both weights (coefficients, robust SEs, τ, reliability, chi-square, population-average model). HLM2 puts √w₂·u, the transformed model's EB estimates, into the linear predictor. |
| Residual files for FIRC and weighted runs (`residuals()`, `residuals_level1()`, `residuals3()`) | HSB (4 runs), EG weighted (HLM3) | Every column HLM2 writes, including MDIST and CHIPCT for FIRC runs; every column of HLM3's weighted level-2 and level-3 files (10⁻⁵). For weighted runs HLM writes the transformed model's residuals (√w₂·u) and, in the level-1 file, applies them to the unweighted predictors; `compat = TRUE` reproduces that. |
| Different level-3 equations per multinomial category (`level3(category =)`) | EG, 3 categories (HLM3) | Coefficients, SEs, robust SEs, d.f., τ's, reliabilities and chi-squares agree to HLM3's convergence. HLM2 can't give categories different level-1 predictors, so neither does `hlmsteps`. |
| Residual files for HCM2, HCM3, HLMHCM (`residuals(fit, level)`), HLM4 (`residuals(fit, 1:4)`) and HMLM2 (`residuals(fit)`) | The simulated data above | HCM2 every column identical; HLMHCM to 5 × 10⁻⁵; HCM3 to its convergence; HLM4 every EB and the level-3 and level-4 posterior variances identical (HLM4's level-2 PV formula was decompiled: it isn't the posterior variance, so `hlmsteps` gives the exact one); HMLM2 identical with `compat = TRUE` (HMLM2 writes the unrestricted model's residuals, with EC = 0). |

| Overdispersion (`outcome_distribution(overdispersion = TRUE)`; HLM's default in batch files without `fixsigma2:1`) | HSB Bernoulli and Poisson (HLM2), EG Poisson (HLM3) | Coefficients, SEs, robust SEs, σ², τ and their SEs, reliabilities, chi-squares and the population-average model identical (HLM3 re-estimates σ² for its population-average model; reproduced). |
| Three-level PQL with sampling weights | EG with weights at all three levels and at two (Bernoulli, Poisson) | Coefficients, model-based and robust SEs, τ's, population-average model and chi-squares identical to HLM3 (about 5 × 10⁻⁶). |
| Latent variable regression in HMLM models (`latent_regression()` on an HMLM fit) | Simulated growth data | Identical to HMLM's `LVR:` output (heterogeneous model). |
| Ordinal outcomes in cross-classified models (HCM2) | Simulated students × schools | Coefficients, threshold, SEs, τ's and d.f. identical to HCM2. Multinomial models are fitted for every category (HCM2's own multinomial output shows only category 0). |
| Bernoulli, binomial and Poisson outcomes in four-level, HCM3 and HLMHCM models (PQL) | Simulated data | HLM 8.2 can't fit these reliably (HLM4 always stops with "near singularity"; HCM3 diverges or gives implausible estimates; HLMHCM's Poisson diverges). The estimator is the same sparse PQL engine that reproduces HLM2's PQL to 2 × 10⁻⁶; d.f. follow each module's rules. |
| Three-level AGQ with several random effects at level 2 | EG | HLM3 can't (it prints "Unable to compute adaptive Gaussian Tau Statistics"). Nested product-rule quadrature, checked against brute-force quadrature; about 8 minutes for two level-2 effects with the Rust core (an hour in pure R). |
| HLM's graphs: data, box plots, level-1 residuals, EB/OLS intervals (`plot_data()`, `plot_box()`, `plot_residuals()`, `plot_coef_ci()`, besides `plot_level1()` and `plot_level2()`) | HSB, EG | Same quantities as the residual files. |

## Beyond HLM

- **Bayesian estimation (`bayesian()`, `bayes_priors()`).** The same step-by-step model, fitted by MCMC; example: `run_model(bayesian(model, chains = 3, iter = 2000))`.
  - **Samplers:** a native blocked Gibbs sampler (nothing else to install; compiled in Rust, with a pure-R fallback) for linear models and, through Pólya-Gamma data augmentation (Polson, Scott & Windle, 2013; `rpolyagamma()`), for Bernoulli and binomial models. JAGS (https://mcmc-jags.sourceforge.io/, through the rjags package) for Poisson outcomes or by choice.
  - **Priors** include Huang & Wand's (2013): half-t SDs and uniform correlations. `"uniform_var"` (flat on a variance) reproduces published analyses such as Seltzer (1993), whose Gibbs results for the vocabulary-growth data `bayesian()` matches.
  - **Output:** in HLM's layout (posterior means, SDs, 95% credible intervals, R-hat, effective sample sizes). On HSB the native sampler agrees with JAGS and with ML (linear) or AGQ (Bernoulli).
  - **Afterwards:**
    - `residuals()` gives each unit's posterior mean and interval;
    - `waic()` and `psis_loo()` (Pareto-smoothed importance-sampling leave-one-out, case by case or unit by unit with the random effects integrated out) with `compare_bayes()` compare models;
    - `posterior_check()` runs posterior predictive checks;
    - `plot()` draws traces and densities.
- **Bayes modal estimates (`estimation(bayes_modal = TRUE)`).** Penalized ML for linear models, adding ½ log|T| per level (Chung et al., 2013, 2015). It keeps variances above zero and T positive definite where ML or REML gives a singular T (as in the vocabulary-growth model), with no simulation.
- **Automated multiple imputation (`hlm_impute()`).** For data made with `hlm_data(..., missing = "keep")`: missing values of the outcome and of level-1 and level-2 variables are imputed, the model is fitted to each completed data set, and the results are combined by Rubin's rules, with the fraction of missing information for each effect.
  - `method = "jm"` (`impute_data()`): a two-level joint normal model, as HLM (Shin & Raudenbush, 2013, cited in the HLM 8 manual; Schafer & Yucel, 2002). The parameters are drawn by Gibbs sampling; Shin & Raudenbush use ML with large-sample parameter draws.
  - `method = "smc"` (`impute_smc()`): model-based imputation whose first factor is the analysis model itself (substantive-model-compatible). It keeps random slopes, cross-level interactions and group-mean centering of incomplete predictors, which the joint model attenuates; linear models; 0/1 predictors through probit covariate models.

**Where models fail to converge**, results can differ. When HLM's EM iterations stop before the maximum is reached, `hlmsteps` reports the true maximum instead; a singular τ, as in the vocabulary model, is one example. Its deviance is then lower than HLM's, and its estimates are the exact REML/ML values.

**Exact by default; HLM's numbers on request.** HLM computes chi-square p-values with the Wilson–Hilferty approximation and prints ">.500" when χ² < d.f. When n (N under ML, N − p under REML) is odd, its deviance is log(2π) lower than the textbook value. For Bernoulli models it adds 2⌊N/2⌋·log(2π). `hlmsteps` uses exact values. `estimation(compat = TRUE)` reproduces HLM's printed values, which is how the comparisons above were made.

## Compiled core in Rust, with a pure-R fallback

The slowest computations have a compiled version written in Rust (through extendr; the sparse Cholesky factorization is faer's):
- adaptive quadrature: two-level AGQ, Laplace and Laplace-6, and three-level AGQ;
- the Pólya-Gamma draws and the Gibbs sampler's joint draw of the fixed and random effects;
- the per-unit loops behind the chi-square tests, reliabilities and residual files.

Each keeps its R version, which gives the same results (to about 10⁻¹⁰ per unit; the samplers draw from the same distributions in a different order). The R version is used when `options(hlmsteps.backend = "r")` is set, or automatically when the package is installed without a Rust toolchain (cargo and rustc ≥ 1.84; or with the environment variable `HLMSTEPS_NO_RUST` set at install time). `hlm_backend()` says which is in use; `options(hlmsteps.cores = k)` runs the compiled loops on k threads. The crates are vendored (`src/rust/vendor.tar.xz`), so a build needs no internet.

On the course data: two-level Bernoulli AGQ on HSB 6 s → 0.6 s, Laplace-6 11 s → 0.5 s, three-level AGQ on EG (one random effect per level) 3.7 min → 32 s, the native Gibbs sampler 3 times faster (linear and logistic).

## Not yet implemented

- HLM's EM-Laplace-2 (`laplace:y`; an EM with second-order Laplace corrections comes within 4 × 10⁻⁴ but isn't exact) and Laplace-8. (Laplace-6, first-order Laplace, AGQ at two and three levels, and PQL are available.)
- HLM2's FIRC iterations with a binary random slope, and HLMHCM's Bernoulli PQL, which differ from the likelihood's maximum in ways not yet explained.
- Robust SEs for four-level, HCM3 and HLMHCM non-normal models; non-normal HMLM models (HLM has none).
- Multiple imputation for three-level data, and model-based imputation for non-normal analysis models (the joint model imputes 0/1 variables as normal and rounds them).

## License

GPL (≥ 3).
