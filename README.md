# HLMSteps R packages

Two R packages for teaching multilevel models and causal inference step by step, each
following a program used in courses at the University of Chicago, with results checked
against that program. Both are independent of the programs' publishers.

- [`hlmsteps/`](hlmsteps): hierarchical linear models in the style of HLM 8 (two to four
  levels, non-normal outcomes, HMLM and cross-classified models), with HLM's output, HLM's
  MDM and command files, and an HLM-compatible mode; Bayesian estimation and multiple
  imputation beyond HLM.
- [`mmwsteps/`](mmwsteps): marginal mean weighting through stratification (Hong, 2010), step
  by step, as in the MMWS program. A copy is also in
  [OpenMMWS](https://github.com/erweinstein/OpenMMWS), where an open-source successor to the
  MMWS program is being built.

Status: early development (0.0.1), not yet on CRAN.

Install from GitHub (hlmsteps builds a small Rust library when a Rust toolchain is present,
and falls back to R code otherwise):

```r
# install.packages("remotes")
remotes::install_github("erweinstein/HLMSteps-r-package", subdir = "hlmsteps")
remotes::install_github("erweinstein/HLMSteps-r-package", subdir = "mmwsteps")
```

Data: the example data are public data sets that are also distributed in other R packages
(High School and Beyond, as in `nlme` and `mlmRev`; EG, the Sustaining Effects Study subset
distributed with HLM, as `mlmRev::egsingle`; Tennessee Project STAR, as in `AER`; the
NSW–CPS data of LaLonde (1986) and Dehejia & Wahba (1999)), the Minnesota radon data, and
simulated data sets.

License: GPL (>= 3).
