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
| Three-level linear (full ML, as in HLM3) | EG / Chicago schools (6 models) | Deviance to 10⁻⁵. Fixed effects, SEs, robust SEs and all of HLM3's d.f. rules exact. Reliabilities exact. Chi-squares within 0.1%. |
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
| Fixed intercepts with random coefficients (`firc()`, HLM's FIRC) | HSB (2 models) | Coefficients, SEs, robust SEs, d.f., σ², τ and their SEs, chi-squares (including which units have enough data) agree with HLM2 to its convergence. HLM's printed deviance is 1.6–1.8 below `hlmsteps`' (its constant isn't explained); differences between models agree to 0.2. |
| Known level-1 variances (`known_variance()`, HLM's `varianceknown:`; meta-analysis) | HSB school means; the manual's teacher-expectancy meta-analysis | Coefficients, SEs, robust SEs, τ (and its SE under ML), chi-square and reliability identical; HLM's deviance (which leaves out Σ log v) with `compat = TRUE`. |
| Spatial dependence between level-2 units (`spatial()`, HLM's `dospatialcorrelation:`) | HSB with a grid contiguity | σ², τ, ρ, fixed effects, SEs, deviance, the test of ρ = 0 and the average level-2 variance identical to HLM2. W is row-standardized. HLM's "average level-2 covariance" is twice the actual average. |
| Centering a level-2 variable in some equations only | HSB | HLM centers it in every equation; `hlmsteps` follows the specification and notes the difference, or follows HLM with `compat = TRUE`. |
| Sampling weights (`sampling_weights()`; level 1, level 2 or both, normalized as HLM does) | HSB with random test weights (3 runs) | Robust SEs within 2 × 10⁻⁵, reliabilities and chi-squares to HLM's printed precision (allowing for σ²), HLM's deviance formula reproduced. Coefficients within 3 × 10⁻⁴ and σ² 0.03% below HLM's: HLM's exact σ² rule under weighting is not yet known. |
| Latent variable regression at three levels (`latent_regression()` on an HLM3 fit; HLM3's `LVR-BETA`) | EG | Coefficients, SEs, residual variance and HLM's SE of the intercept "difference" identical to HLM3 (HLM adds Var(γ_o0) + 2α·Cov(γ_p0, γ_o0) to the delta-method variance; both are reported, at two and three levels). |
| Four-level models (`hlm_data(..., level4 =, id4 =)`, `level4()`; HLM4) | Simulated 4-level data (6 models) | Deviance, fixed effects and SEs identical where HLM4 converges; HLM4's d.f. rules exact in all 6. With random slopes at levels 2–4, HLM4 stops short of the ML maximum (lme4 agrees with `hlmsteps`). |
| Multivariate models from incomplete data (`level1_covariance()`; HMLM and HMLM2) | Simulated growth data, 5 occasions with missing waves, two and three levels | Unrestricted, homogeneous, heterogeneous and log-linear level-1 covariance: Δ and its SEs, σ²_t, α, τ, fixed effects, model-based and robust SEs, d.f., deviances and the model-comparison table identical to HMLM/HMLM2. AR(1): `hlmsteps` reaches a higher likelihood than HLM (its Fisher scoring stopped near the boundary). HMLM2 prints its SEs of Δ in the wrong cells; `compat = TRUE` copies that layout. |
| Three-level cross-classified models (`hlm_data_crossed(..., clusters =, cluster_id =)`, `level3_crossed()`, `run_crossed(cumulative =)`; HCM3) | Simulated students × teachers within schools, with school changers (15 models) | Deviance, parameter count and HCM3's d.f. rules identical in all 15; estimates within about 10⁻⁴ where HCM3 converged. The cumulative Z-structure (teacher and school effects that persist) reproduces HCM3's deviance exactly. |
| Hierarchical models with cross-classified random effects (`hlm_data_crossed(..., level2 =, id2 =)`, `level2_within()`; HLMHCM) | Simulated growth data, students within schools × neighborhoods (6 models) | Deviance, fixed effects, SEs, σ², τ, Ω, Δ, d.f. and parameter counts identical to HLMHCM. |
| Confidence intervals for variance components (`tau_confint()`, printed under ML) | HSB (3 models) | HLM2's "Approximate confidence intervals of tau variances" and correlation intervals identical with `compat = TRUE`, including HLM's cap on every upper limit (from the first random coefficient), "NS" and its faulty delta method for correlations. By default the correct versions: a log-scale interval and a delta-method Fisher-z interval. |
| Non-normal outcomes in cross-classified models (`outcome_distribution()` on an HCM2 model; PQL) | Simulated students × neighborhoods × schools (Bernoulli and Poisson, 3 models) | Coefficients, SEs, d.f., τ's and chi-squares identical to HCM2. |
| Residual files for HCM2, HCM3, HLMHCM (`residuals(fit, level)`), HLM4 (`residuals(fit, 1:4)`) and HMLM2 (`residuals(fit)`) | The simulated data above | HCM2 every column identical; HLMHCM to 5 × 10⁻⁵; HCM3 to its convergence; HLM4 every EB and the level-3 and level-4 posterior variances identical (HLM4's level-2 PV not reproduced); HMLM2 identical with `compat = TRUE` (HMLM2 writes the unrestricted model's residuals, with EC = 0). |

**Where models fail to converge**, results can differ. When HLM's EM iterations stop before the maximum is reached, `hlmsteps` reports the true maximum instead; a singular τ, as in the vocabulary model, is one example. Its deviance is then lower than HLM's, and its estimates are the exact REML/ML values.

**Exact by default; HLM's numbers on request.** HLM computes chi-square p-values with the Wilson–Hilferty approximation and prints ">.500" when χ² < d.f. When n (N under ML, N − p under REML) is odd, its deviance is log(2π) lower than the textbook value. For Bernoulli models it adds 2⌊N/2⌋·log(2π). `hlmsteps` uses exact values. `estimation(compat = TRUE)` reproduces HLM's printed values, which is how the comparisons above were made.

## Not yet implemented

- HLM's EM-Laplace-2 (`laplace:y`; an EM with second-order Laplace corrections comes within 4 × 10⁻⁴ but isn't exact) and Laplace-8. (Laplace-6, first-order Laplace, AGQ at two and three levels, and PQL are available.) Three-level AGQ handles one random effect at level 2, and is slow with two or more at level 3.
- HLM's automated multiple imputation (Shin & Raudenbush's joint model), and latent variable regression in HMLM models.
- Equality constraints and FIRC for non-normal or three-level models; residual files for FIRC models.
- Different level-1 predictors, or different level-3 equations, for different categories of a multinomial outcome.
- HLM's exact σ² rule for weighted runs (estimates now agree to about 10⁻⁴); weights in three-level and non-normal models; residual files for weighted runs.
- Variance-component chi-squares and reliabilities for four-level, HCM3 and HLMHCM models; robust SEs for HCM3 and HLMHCM; non-normal outcomes in HLM4, HMLM, HCM3 and HLMHCM; HLM4's level-2 posterior variances in its residual file.
- Other HLM graph types.

## License

GPL (≥ 3).
