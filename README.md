
<!-- README.md is generated from README.Rmd. Please edit that file -->

# sfaR: Stochastic Frontier Analysis Using R

<!-- badges: start -->

[![CodeFactor](https://www.codefactor.io/repository/github/hdakpo/sfaR/badge)](https://www.codefactor.io/repository/github/hdakpo/sfaR)
[![R-CMD-check](https://github.com/hdakpo/sfaR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/hdakpo/sfaR/actions/workflows/R-CMD-check.yaml)
[![CRAN
status](https://www.r-pkg.org/badges/version/sfaR)](https://CRAN.R-project.org/package=sfaR)
[![](https://img.shields.io/badge/devel%20version-2.0.0-darkred.svg)](https://github.com/hdakpo/sfaR)
[![](https://img.shields.io/badge/license-GPL-blue)](https://github.com/hdakpo/sfaR)
[![Downloads](https://cranlogs.r-pkg.org/badges/sfaR)](https://CRAN.R-project.org/package=sfaR)
[![](https://img.shields.io/github/languages/code-size/hdakpo/sfaR.svg)](https://github.com/hdakpo/sfaR)
<!-- badges: end -->

*sfaR* estimates stochastic frontiers for cross-sectional data and pooled observations.
Likelihoods are evaluated analytically, by quadrature or by simulation, depending on the model and inefficiency distribution.
Pooled observations are treated as independent;
these interfaces do not specify panel effects.

## Models

| Function | Model |
|---|---|
| `sfacross()` | A single stochastic frontier with nineteen inefficiency distributions. |
| `sfalcmcross()` | Two to ten latent classes, with class-specific distributions and equations. |
| `sfazisfcross()`, `sfamisfcross()`, `sfacnsfcross()`, `sfagzisfcross()` | Structured mixtures with shared coefficients or an exact-zero inefficiency component. |
| `sfanlccross()` | One to ten technologies, each with continuous and exact-zero inefficiency branches. |
| `sfaselectioncross()` | Sample selection or switching between two observed frontier regimes. |
| `sfaendocross()` | Continuous endogenous regressors, estimated by joint ML or a two-step method. |
| `sfametacross()` | Known-group metafrontiers using the Battese, Huang or Amsler approach. |

The single-frontier model is

$$Y_i = \mathbf{x}_i'\boldsymbol{\beta} + V_i - S U_i,$$

where `S = 1` denotes a production or profit frontier and `S = -1` a cost frontier.
The noise is normal, while the nonnegative inefficiency can follow any of nineteen distributions:
half-normal, truncated-normal, folded-normal, exponential, Rayleigh, uniform, gamma, lognormal, Weibull, generalized exponential, truncated skewed Laplace, weighted exponential, Lindley, Nakagami, inverse Gaussian, Birnbaum-Saunders, generalized gamma, beta-exponential or GB2.
Location and scale equations are available where the distribution permits them.
Truncated-normal models also support the scaling property.

Use `summary()` for estimates and diagnostics, `efficiencies()` for conditional inefficiency and efficiency, and `marginal()` or `partialEffects()` for covariate effects.
`bootstrapSFA()` and `confint()` provide sampling uncertainty for supported models and targets.
`sfacrossMany()` compares several inefficiency distributions on a common sample.
See each function's help for integration defaults, inference restrictions and examples.

## Installation

You can install the development version of sfaR from
[GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("hdakpo/sfaR")
```

Install the current version on CRAN with

``` r
# install.packages("sfaR")
```

## Example

This subsection provides set of examples introducing some important
features of *sfaR*.

``` r
library(sfaR)
# > * Please cite the 'sfaR' package as: >   Dakpo KH., Desjeux Y., Henningsen A., and Latruffe L. (2023).
# sfaR: Stochastic Frontier Analysis Routines.
# R package version 1.0.0.
# > 
# > See also: citation("sfaR")
# > 
# > * For any questions, suggestions, or comments on the 'sfaR' package, please make use of Tracker facilities at: >   https://github.com/hdakpo/sfaR/issues Single-frontier examples

# Fit several inefficiency distributions to the utility cost data.
# The data describe fossil-fuel steam-electric plants in the United States.
hlf <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
 log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
 I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
 udist = 'hnormal', uhet = ~ regu, data = utility, S = -1, method = 'bfgs')

trnorm <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
 log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
 I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
 udist = 'tnormal', muhet = ~ regu, data = utility, S = -1, method = 'bfgs')

tscal <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
 log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
 I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
 udist = 'tnormal', muhet = ~ regu, uhet = ~ regu, data = utility, 
 S = -1, method = 'bfgs', scaling = TRUE)

expo <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
 log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
 I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
 udist = 'exponential', uhet = ~ regu, data = utility, S = -1, method = 'bfgs')
```

Outputs of estimation can be exported using the *texreg* package. For
instance, using the command `screenreg(list(hlf, trnorm, tscal, expo))`
yields the following output

![sfacross](https://user-images.githubusercontent.com/29732089/235988357-90a74e12-7695-47ae-8b29-3591ca221bcd.png)

``` r
# Fit latent-class frontiers with membership or inefficiency-scale covariates.
lcm2c1 <- sfalcmcross(formula = ly ~ lk + ll + yr, thet = ~initStat, 
 data = worldprod)
# > Initialization: SFA + halfnormal - normal distributions... > LCM 2 Classes Estimation...
lcm2c2 <- sfalcmcross(formula = ly ~ lk + ll + yr, uhet = ~initStat, 
 data = worldprod)
# > Initialization: SFA + halfnormal - normal distributions... > LCM 2 Classes Estimation...
```

The command `screenreg(list(lcm2c1, lcm2c2))` generates the following

![sfalcmcross](https://user-images.githubusercontent.com/29732089/236163537-dc12e886-84c2-49d4-a943-9d61cfb82000.png)

``` r
# Simulate a sample-selection frontier.
 N <- 2000  # sample size
 set.seed(12345)
 z1 <- rnorm(N)
 z2 <- rnorm(N)
 v1 <- rnorm(N)
 v2 <- rnorm(N)
 e1 <- v1
 e2 <- 0.7071 * (v1 + v2)
 ds <- z1 + z2 + e1
 d <- ifelse(ds > 0, 1, 0)
 u <- abs(rnorm(N))
 x1 <- rnorm(N)
 x2 <- rnorm(N)
 y <- x1 + x2 + e2 - u
 data <- cbind(y = y, x1 = x1, x2 = x2, z1 = z1, z2 = z2, d = d)
 
 # Estimate the half-normal model by closed skew-normal evaluation.
 
 selecRes1 <- sfaselectioncross(selectionF = d ~ z1 + z2, frontierF = y ~ x1 + x2, 
 modelType = 'greene10', method = 'bfgs',
 logDepVar = TRUE, data = as.data.frame(data),
 S = 1L, udist = 'hnormal', intRule = 'csn', Nodes = 64,
 simType = 'halton', Nsim = 300, prime = 2L, burn = 10, antithetics = FALSE,
 seed = 12345, itermax = 2000, printInfo = FALSE)
# > First step probit model... > Second step Frontier model...
 
 # Estimate the same model by Gauss-Hermite quadrature.
 
 selecRes2 <- sfaselectioncross(selectionF = d ~ z1 + z2, frontierF = y ~ x1 + x2, 
 modelType = 'greene10', method = 'bfgs',
 logDepVar = TRUE, data = as.data.frame(data),
 S = 1L, udist = 'hnormal', intRule = 'gh', Nodes = 64,
 simType = 'halton', Nsim = 300, prime = 2L, burn = 10, antithetics = FALSE,
 seed = 12345, itermax = 2000, printInfo = FALSE)
# > First step probit model... > Second step Frontier model...
```

The command `screenreg(list(selecRes1, selecRes2))`

![selectioncross](https://user-images.githubusercontent.com/29732089/236043261-af06f359-bbfc-46e0-8bde-2951cc80813c.png)
