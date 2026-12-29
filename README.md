# HistFloodBayes

An R package for Bayesian flood-frequency analysis combining:

- exact systematic annual maximum discharges;
- interval-censored historical flood peaks, contributing `F(upper) - F(lower)`;
- threshold-censored years, contributing `F(threshold)^n`.

Four distributions are included: GEV, LN3 (the generalized lognormal-type
transformation used in the manuscript), Burr III, and TCEV. 

## Citation

If you use HistFloodBayes in your research, please cite:

Viglione, A., Sánchez-García, C., and Schulte, L. (submitted).
*Bayesian Flood-Frequency Analysis with Historical Information
and Low-Flow Censoring in an Ephemeral Mediterranean River*.
Manuscript submitted to *Hydrological Sciences Journal*.

The methodological framework and its application to the
Almanzora River in southeastern Spain are described in this paper.

## Install

You need R (4.0 or later), `rstan` and a configured C++ toolchain. Install the
source tarball with:

```r
install.packages("HistFloodBayes_0.1-0.tar.gz", repos=NULL, type="source")
library(HistFloodBayes)
```

Or install from a GitHub repository after publishing the source directory:

```r
# install.packages("remotes")
remotes::install_github("YOUR-USERNAME/HistFloodBayes")
```

Stan models are compiled when first used and cached in the current R session.
RStan may require substantial compilation time and memory.

## Input

Each fitting function accepts the same three kinds of data:

```r
exact <- c(45, 70, 105, 160, 300, 450)
intervals <- data.frame(lower=c(350, 600), upper=c(550, 850))
thresholds <- data.frame(threshold=c(20, 320), n_below=c(12, 45))

fit <- fit_gev(exact, intervals, thresholds, iter=2000, chains=4, seed=42)
print(fit, pars=c("xi", "sigma", "kappa"))
```

`n_below` is the count of **non-exceedance years** in each threshold block.
Do not count a year again if it is already included among exact or interval-
censored observations. In the systematic record, use a positive low-flow
threshold to censor zeros when fitting Burr III. 

All models return an `rstan` `stanfit` object; for example, parameter draws
can be obtained with `rstan::extract(fit)`.

## Fitting functions

| R file | Exported function | Stan file |
| --- | --- | --- |
| `R/fit_gev.R` | `fit_gev()` | `inst/stan/gev_censored.stan` |
| `R/fit_ln3.R` | `fit_ln3()` | `inst/stan/ln3_censored.stan` |
| `R/fit_briii.R` | `fit_briii()` | `inst/stan/briii_censored.stan` |
| `R/fit_tcev.R` | `fit_tcev()` | `inst/stan/tcev_censored.stan` |

## Distribution functions

Each has density, CDF, quantile and random generation functions:

- `gev.R`: `dGEV`, `pGEV`, `qGEV`, `rGEV`;
- `ln3.R`: `dLN3`, `pLN3`, `qLN3`, `rLN3`;
- `briii.R`: `dBrIII`, `pBrIII`, `qBrIII`, `rBrIII`;
- `tcev.R`: `dTCEV`, `pTCEV`, `qTCEV`, `rTCEV`.

`qTCEV()` uses numerical root finding (there is no analytical quantile formula).
The other distributions handle the limiting case `kappa=0` where relevant.

## Priors

The **defaults match the proper reference priors of the revised paper**, with
all discharge variables expressed in m3/s:

- GEV and LN3: `xi ~ N(0, 10000^2)`, `log(sigma) ~ N(0, 10^2)`,
  `kappa ~ N(0, 10^2)`;
- Burr III: `log(sigma) ~ N(0, 10^2)`, independent positive-truncated
  `N(0, 10^2)` priors for `kappa1` and `kappa2`;
- TCEV: independent uniforms on reduced log-parameters,
  `log(lambda1), log(theta1), log(lambda_ast) ~ U(-5, 15)` and
  `log(theta_ast) ~ U(0, 15)`.

For GEV, LN3 and Burr III, overwrite prior hyperparameters using a named list:

```r
fit_gev(exact, intervals, thresholds, prior=list(kappa_prior_sd=0.3))
fit_ln3(exact, intervals, thresholds,
        prior=list(kappa_prior_mean=-0.3, kappa_prior_sd=0.8))
fit_briii(exact, intervals, thresholds, prior=list(kappa2_prior_sd=0.3))
```

The TCEV reference prior is fixed in this minimal version.

## Synthetic examples

- `examples/01_ephemeral.R` uses synthetic annual maxima with zero-flow
  years, moderately large floods and a few very high floods.
- `examples/02_less_extreme.R` uses synthetic peaks with a smaller spread.

**Neither example uses the Almanzora discharge series or reconstructs the
historical record from the paper.** Real data are not included.

## Scope and limitations

This version intentionally excludes the manuscript-specific plotting,
post-processing and sensitivity-analysis scripts. For diagnoses, inspect
`rstan` sampler information (R-hat, ESS and divergent transitions); the
package does not automatically guarantee convergence. Continuous
annual-maxima distributions do not explicitly represent a point mass at zero,
and some distributions allow negative discharges.

Source models can be inspected with, for example:

```r
system.file("stan", "gev_censored.stan", package="HistFloodBayes")
```
