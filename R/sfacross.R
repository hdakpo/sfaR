################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Model: Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Stochastic frontier estimation using cross-sectional or pooled data
#'
#' @description
#' Estimate a stochastic frontier for cross-sectional data or pooled
#' observations by maximum likelihood.
#' The likelihood is evaluated analytically, by quadrature or by simulation,
#' depending on the inefficiency distribution.
#' Pooled observations are treated as independent;
#' the model does not include panel effects.
#'
#' The frontier can have heteroscedastic inefficiency and noise, following
#' Reifschneider and Stevenson (1991), Caudill and Ford (1993),
#' Caudill \emph{et al.} (1995) and Hadri (1999).
#' Location equations are available for the distributions that support them,
#' including the truncated-normal specifications of Kumbhakar \emph{et al.}
#' (1991), Huang and Liu (1994), and Battese and Coelli (1995).
#' Choose among nineteen inefficiency distributions and fifteen optimizers, or
#' combine optimizers in a sequence.
#' Truncated-normal scaling follows Wang and Schmidt (2002).
#'
#' @aliases sfacross print.sfacross
#'
#' @param formula A two-sided formula with one response and one right-hand side.
#'   Include the desired response transformation explicitly, for example
#'   `log(output) ~ log(capital) + log(labor)`.
#'   See Details for the model specification.
#' @param muhet A one-sided location formula for truncated-normal,
#'   folded-normal or lognormal inefficiency.
#'   The default is `~1`.
#'   For lognormal inefficiency it models the mean of \eqn{\log U_i}.
#' @param uhet A one-sided formula, including an intercept, for the log squared
#'   inefficiency scale \eqn{\log(\sigma_{u,i}^2)}.
#'   The meaning of the scale depends on the distribution;
#'   it is generally not \eqn{\operatorname{Var}(U_i)}.
#'   For lognormal inefficiency, \eqn{\sigma_{u,i}^2} is the variance of
#'   \eqn{\log U_i}.
#' @param vhet A one-sided formula, including an intercept, for the log noise
#'   variance \eqn{\log(\sigma_{v,i}^2)}.
#' @param logDepVar Logical: whether the response supplied in `formula` is on a
#'   logarithmic scale.
#'   This flag controls efficiency reporting;
#'   it does not transform the response.
#'   The default is `TRUE`.
#' @param data A data frame or list.
#'   If omitted, variables are evaluated in the formula environment.
#' @param subset Optional observation indices or a logical expression,
#'   evaluated in `data`.
#'   Reordered and repeated indices are retained in that order.
#' @param weights Optional finite, nonnegative observation weights.
#'   At least one must be positive.
#'   Weights multiply the observation log-likelihood contributions and scores.
#'   `NULL` gives every observation weight one.
#' @param wscale Logical indicating whether to rescale weights to sum to the
#'   number of positive-weight retained rows.
#'   Zero-weight rows remain available for row-aligned output and do not
#'   change the weight normalization or likelihood curvature.
#'   The default is `TRUE`.
#'   With `FALSE`, the supplied weights are used without rescaling.
#' @param S Frontier orientation: `1` (default) for production or profit, with
#'   \eqn{\mathcal{E}_i=V_i-U_i};
#'   `-1` for cost, with \eqn{\mathcal{E}_i=V_i+U_i}.
#' @param udist Inefficiency distribution, specified by one of the following
#'   names:
#' \describe{
#'   \item{`"hnormal"`}{Half-normal, the default (Aigner \emph{et al.}, 1977;
#'     Meeusen and Vandenbroeck, 1977).}
#'   \item{`"exponential"`}{Exponential.}
#'   \item{`"tnormal"`}{Truncated-normal (Stevenson, 1980).}
#'   \item{`"foldednormal"`}{Folded-normal (Hajargasht, 2014).}
#'   \item{`"rayleigh"`}{Rayleigh (Hajargasht, 2015).}
#'   \item{`"uniform"`}{Uniform (Li, 1996;
#'     Nguyen, 2010).}
#'   \item{`"gamma"`}{Gamma (Greene, 2003).}
#'   \item{`"lognormal"`}{Lognormal (Migon and Medici, 2001;
#'     Wang and Ye, 2020).}
#'   \item{`"weibull"`}{Weibull (Tsionas, 2007).}
#'   \item{`"genexponential"`}{Generalized exponential (Papadopoulos, 2020).}
#'   \item{`"tslaplace"`}{Truncated skewed Laplace (Wang, 2012).}
#'   \item{`"wexponential"`}{Weighted exponential (Desale, 2023).}
#'   \item{`"lindley"`}{Lindley (Yenilmez, 2024).}
#'   \item{`"nakagami"`}{Nakagami (Stead, 2024).}
#'   \item{`"invgauss"`}{Inverse Gaussian (Ghadge, 2012).}
#'   \item{`"birnsaun"`}{Birnbaum-Saunders (This package).}
#'   \item{`"gengamma"`}{Generalized gamma (Griffin, 2008).}
#'   \item{`"betaexpo"`}{Beta-exponential (Nigusie, 2023).}
#'   \item{`"gb2"`}{Generalized beta of the second kind (Makieła, 2022).}
#' }
#' @param scaling Logical: apply the scaling property to the truncated-normal
#'   distribution (Wang and Schmidt 2002).
#'   Requires `udist = "tnormal"` and identical `muhet` and `uhet` designs,
#'   with a covariate other than the intercept.
#'   The common scale factor is `exp(z_scale' delta)` (see section
#'   \sQuote{Details}).
#' @param start Optional finite numeric starting vector.
#'   Named values are matched to unique coefficient names;
#'   unnamed values must follow the fitted parameter order.
#' @param method Optimizer used when `optimSequence` is not supplied.
#'   The default is `"bfgs"`.
#'   The available choices are:
#' \describe{
#'   \item{`"bfgs"`}{Broyden-Fletcher-Goldfarb-Shanno;
#'     see \code{\link[maxLik]{maxBFGS}}.}
#'   \item{`"bhhh"`}{Berndt-Hall-Hall-Hausman;
#'     see \code{\link[maxLik]{maxBHHH}}.}
#'   \item{`"nr"`}{Newton-Raphson;
#'     see \code{\link[maxLik]{maxNR}}.}
#'   \item{`"nm"`}{Nelder-Mead;
#'     see \code{\link[maxLik]{maxNM}}.}
#'   \item{`"ucminf"`}{Quasi-Newton optimization with BFGS updates;
#'     see \code{\link[ucminf]{ucminf}}.}
#'   \item{`"trust"`}{A C++ implementation of the trust-region algorithm
#'     described in \code{\link[trust]{trust}}.}
#'   \item{`"cmaes"`}{Covariance matrix adaptation evolution strategy (CMA-ES),
#'     a derivative-free method.}
#'   \item{`"nlminb"`}{The \code{\link[stats]{nlminb}} optimizer.}
#'   \item{`"tnewton"`}{Newton-CG trust-region optimization.}
#'   \item{`"subplex"`}{Subplex derivative-free optimization.}
#'   \item{`"cg_descent"`}{Hager-Zhang conjugate-gradient optimization using
#'     CG_DESCENT 6.8.}
#'   \item{`"mla"`}{Marquardt-Levenberg optimization using the optional
#'     \CRANpkg{marqLevAlg} package.}
#'   \item{`"arc"`}{Adaptive cubic regularization using the optional
#'     \CRANpkg{arcopt} package.}
#'   \item{`"solnp"`}{Nonlinear optimization using the optional
#'     \pkg{Rsolnp} package.}
#'   \item{`"ipopt"`}{IPOPT using the optional \pkg{ipoptr} package.}
#' }
#' Optional optimizers require the corresponding package to be installed.
#' @param itermax Maximum number of iterations allowed for a single stage
#'   optimization.
#'   The default is `2000`.
#' @param optimSequence An optional nonempty list of optimizer stages.
#'   Each stage specifies `method` and `iterlim`, and may include `parscale`,
#'   `parscale_method` and a named optimizer-specific `control` list.
#'   For example, `list(list(method = "nm", iterlim = 200),
#'   list(method = "bfgs", iterlim = 150))` runs Nelder-Mead for at most 200
#'   iterations, then starts BFGS from that result for at most 150 iterations.
#'   This can help when a derivative-free search provides a useful starting
#'   point for a gradient method.
#'   When a sequence is supplied, `method` and `itermax` are ignored.
#' @param hessianType Covariance calculation: `1` (default) uses the observed
#'   log-likelihood Hessian from automatic differentiation;
#'   `2` uses the outer product of observation scores.
#'   The observed Hessian is stored in either case.
#' @param intRule Numerical integration rule, default `"auto"`.
#'   Available rules depend on the family: \itemize{
#'   \item `"pcf"`: evaluation through a parabolic-cylinder-function
#'     representation of the convolution.
#'   \item `"gl"`: Gauss-Laguerre quadrature, with a generalized weight where
#'     implemented for the family.
#'   \item `"gh"`: Gauss-Hermite quadrature on a normal-variable representation
#'     of the integral.
#'   \item `"gj"`: Gauss-Jacobi quadrature matched to a beta-weight
#'     representation on a bounded interval.
#'   \item `"de"`: Double-exponential quadrature: exp-sinh on a positive
#'     integration domain, or tanh-sinh on a bounded transformed domain,
#'     depending on the family.
#'   \item `"sl"`: Simulated likelihood using the selected random or
#'     quasi-Monte Carlo draw scheme.
#'   }
#'   Closed-form families use `"analytic"`.
#'   See the Numerical integration and Choosing the default integration rule
#'   sections below.
#' @param Nodes Gaussian quadrature order, or the requested DE base-grid count
#'   when `deAdaptive = FALSE`, default 64.
#'   DE uses an odd nominal count and records both requested and retained
#'   counts.
#'   Automatic DE selection, PCF and SL do not use this count.
#' @param simType Simulation draw scheme, used when the integration rule is
#'   `"sl"`.
#'   The supported values are:
#' \describe{
#'   \item{`"halton"`}{Halton draws, the default.}
#'   \item{`"ghalton"`}{Generalized Halton draws with linear digit scrambling
#'     and digitwise random shifts.}
#'   \item{`"sobol"`}{Sobol draws.}
#'   \item{`"sobol_shift"`}{Sobol draws randomized by XOR-shifting binary
#'     digits with a random bit mask.}
#'   \item{`"mlhs"`}{Modified Latin hypercube sampling (Hess \emph{et al.},
#'     2006).}
#'   \item{`"uniform"`, `"random"`}{Independent uniform draws;
#'     these names are aliases.}
#'   \item{`"antithetic"`}{Paired uniform draws.}
#' }
#' @param Nsim Number of draws for simulated likelihood;
#'   default 256.
#' @param prime Prime number considered for Halton and Generalized-Halton draws.
#'   The default is `2`.
#' @param burn Nonnegative integer Quasi-Monte-Carlo (QMC) burn-in.
#'   The default is `10`.
#' @param leap Nonnegative integer number of skipped QMC points between draws.
#'   Default is no leap (`leap = 0`).
#' @param antithetics Logical indicating whether to pair each uniform draw with
#'   its complement.
#'   The default is `FALSE`.
#'   `TRUE` requires `simType = "uniform"` or `"antithetic"` and an even `Nsim`.
#'   `simType = "antithetic"` enables pairing even when this flag is `FALSE`.
#' @param seed Seed for the simulation draws.
#' @param printInfo Logical, default `FALSE`.
#'   Enable iteration-level optimizer output and detailed initialization notes.
#'   Brief stage titles and optimizer stopping messages are emitted with
#'   [base::message()] even when `FALSE`.
#'   Wrap the fit in [base::suppressMessages()] to silence these messages;
#'   numerical warnings and errors are unaffected.
#' @param control Named numerical estimation settings.
#'   See \code{\link{sfaR-control}} for defaults, scaling and KKT checks.
#'   Settings are shared by optimizer stages unless a stage overrides them.
#'   Final KKT checks use the common tolerances.
#' @param deAdaptive Logical, default `TRUE`.
#'   For DE, `TRUE` selects the initial grid automatically.
#'   With `FALSE`, `Nodes` determines a fixed symmetric grid on the transformed
#'   interval \eqn{[-5, 5]}.
#'   Even requests are rounded up to the next odd count.
#'   The retained count can be smaller after endpoint filtering.
#'   A final check evaluates finer and wider grids at the fitted parameters.
#'   It never replaces the fitted DE grid or refits the model.
#'   Failure is reported in `intInfo$accuracy` and produces a warning.
#'   The option is ignored when the resolved integration rule is not DE.
#' @param x A fitted `sfacross` object for the print or sandwich methods.
#' @param ... Named legacy numerical arguments, accepted during migration.
#'   New calls should use `control`.
#'   Conflicting duplicate settings and unused arguments are rejected.
#' @section Optional IPOPT optimizer:
#' `method = "ipopt"` requires the optional \pkg{ipoptr} package and a working
#' Ipopt installation.
#' The available linear solvers depend on that installation.
#' When package-level parameter scaling is used, IPOPT's objective scaling
#' defaults to `"none"` to avoid applying both scaling schemes.
#'
#' @details
#' The stochastic frontier model is
#'
#' \deqn{Y_i = \mathbf{x}_i^{\prime}\boldsymbol{\beta} + V_i - S\,U_i}
#'
#' with
#'
#' \deqn{\mathcal{E}_i = V_i -S\,U_i}
#'
#' where \eqn{i} indexes observations, \eqn{Y_i} is the response and
#' \eqn{\mathbf{x}_i} contains the frontier regressors, including an intercept
#' when specified by the formula.
#' Inefficiency \eqn{U_i} is nonnegative, and noise \eqn{V_i} is normal with
#' mean zero and variance \eqn{\sigma_{v,i}^2}.
#' The two disturbances are independent conditional on the regressors.
#' The meaning of the scale \eqn{\sigma_u} depends on the inefficiency
#' distribution;
#' it generally differs from the standard deviation of \eqn{U_i}.
#' For lognormal inefficiency it is the standard deviation of \eqn{\log U_i}.
#' For observed data and a candidate coefficient vector,
#' \eqn{e_i(\boldsymbol{\beta})=y_i-\mathbf{x}_i'\boldsymbol{\beta}} is the
#' disturbance value at which the density is evaluated.
#' At the estimated coefficients it is the estimated composite residual.
#'
#' Use `S = 1` for a production or profit frontier and `S = -1` for a cost
#' frontier.
#'
#' Parameters are ordered as frontier coefficients, location coefficients where
#' present, log squared inefficiency-scale coefficients, log noise-variance
#' coefficients, and log shapes.
#' Shape coefficients are labeled on their estimated log scale.
#' For the scaling model the order is frontier, non-intercept scaling
#' coefficients, `tau`, `cu`, then log noise variance;
#' \eqn{\mu_i=\tau h_i}, \eqn{\sigma_{u,i}^2=\exp(c_u)h_i^2}.
#'
#' Rows with missing or nonfinite evaluated model values are omitted jointly
#' from every equation and the weights.
#' Initial OLS, diagnostics, and automatic starting values use positive-weight
#' observations.
#' Zero-weight rows remain in the fitted output but contribute zero to the
#' criterion and scores.
#' Offsets are not supported.
#' The D'Agostino diagnostic is unavailable (`NULL`) with fewer than 20 usable
#' positive-weight OLS residuals.
#'
#' Likelihood contributions are evaluated analytically, by deterministic
#' quadrature, or by simulation, according to the distribution and `intRule`.
#' The draw schemes are listed under `simType`.
#' Antithetic sampling pairs each uniform draw \eqn{H} with \eqn{1-H}.
#'
#' Use one-sided `uhet` and `vhet` formulas to allow the scales to vary across
#' observations:
#' \deqn{\sigma_{u,i}^2=\exp(\mathbf z_{u,i}'\boldsymbol\delta),\qquad
#' \sigma_{v,i}^2=\exp(\mathbf z_{v,i}'\boldsymbol\phi).}
#' Here \eqn{\mathbf z_{u,i}} and \eqn{\mathbf z_{v,i}} contain the variables
#' in those formulas.
#' For distributions with a location equation, `muhet` specifies
#' \eqn{\mu_i=\mathbf z_{\mu,i}'\boldsymbol\omega}.
#' For truncated-normal scaling, write \eqn{U_i=h_iU_{0i}}, where
#' \eqn{h_i=\exp(\mathbf z_{u,i}'\boldsymbol\delta)} and
#' \eqn{U_{0i}\sim N^+(\tau,\exp(c_u))}.
#' Here \eqn{U_{0i}} is the baseline normal variable truncated below zero;
#' the second argument denotes its variance before truncation.
#'
#' For truncated-normal inefficiency, the density of a disturbance realization
#' \eqn{\epsilon_i} is shown below, with the observation indices on location
#' and scale parameters suppressed:
#'
#' \deqn{f(\epsilon_i)=\frac{1}{\sqrt{\sigma_u^2 +
#' \sigma_v^2}}\phi\left(\frac{S\epsilon_i + \mu}{\sqrt{
#' \sigma_u^2 + \sigma_v^2}}\right)\Phi\left(\frac{
#' \mu_{i*}}{\sigma_*}\right)\Big/\Phi\left(\frac{
#' \mu}{\sigma_u}\right)}
#'
#' where
#'
#' \deqn{\mu_{i*}=\frac{\mu\,\sigma_v^2 -
#' S\epsilon_i\sigma_u^2}{\sigma_u^2 + \sigma_v^2}}
#'
#' and
#'
#' \deqn{\sigma_*^2 = \frac{\sigma_u^2
#' \sigma_v^2}{\sigma_u^2 + \sigma_v^2}}
#'
#' Setting \eqn{\mu=0} gives the half-normal convolution.
#'
#' `sfacross` allows for the maximization of weighted log-likelihood.
#' When option `weights` is specified and `wscale = TRUE`, the weights are
#' scaled as:
#'
#' \deqn{w_i^* = n_+\frac{w_i}{\sum_{j=1}^n w_j},\qquad
#' n_+=\sum_{j=1}^n\mathbf{1}\{w_j>0\}.}
#'
#' Here \eqn{n} counts retained rows and \eqn{n_+} counts those with positive
#' weights.
#' When all weights are positive, this is the usual normalization to \eqn{n}.
#' With `wscale = FALSE`, likelihood curvature retains the scale of the
#' supplied weights.
#'
#' Parameter scaling uses the convention
#'
#' \deqn{\theta = z \times s}
#'
#' where \eqn{\theta} is the parameter vector in the original model scale,
#' \eqn{z} is the optimizer's internal parameter vector, and \eqn{s} is
#' `control$parscale`.
#' Under this convention, gradients and Hessians transform as
#'
#' \deqn{g_z = g_\theta \times s}
#'
#' and
#'
#' \deqn{H_z = \operatorname{diag}(s) H_\theta \operatorname{diag}(s).}
#'
#' If `control$parscale` is supplied, it takes precedence over
#' `control$parscale_method` and
#' the returned method attribute is `"user"`.
#' Otherwise the scale is computed from `start`, and optionally from `gr` and/
#' or `hess`.
#'
#' Fitted `sfacross` objects have methods for
#' \code{\link[=print.sfacross]{print}},
#' \code{\link[=summary.sfacross]{summary}},
#' \code{\link[=coef.sfacross]{coef}}, \code{\link[=fitted.sfacross]{fitted}},
#' \code{\link[=logLik.sfacross]{logLik}},
#' \code{\link[=residuals.sfacross]{residuals}},
#' \code{\link[=vcov.sfacross]{vcov}},
#' \code{\link[=efficiencies.sfacross]{efficiencies}},
#' \code{\link[=ic.sfacross]{ic}}, \code{\link[=marginal.sfacross]{marginal}},
#' \code{\link[=skewnessTest]{skewnessTest}},
#' \code{\link[=estfun.sfacross]{estfun}} and
#' \code{\link[=bread.sfacross]{bread}} (from the \CRANpkg{sandwich} package),
#' [lmtest::coeftest()] (from the \CRANpkg{lmtest} package).
#'
#' All optimizers maximize the same criterion.
#' The log likelihood, gradient and Hessian are evaluated again at the final
#' estimates, using a common sign convention.
#' Simulated likelihood uses reproducible streaming draws rather than retaining
#' an observation-by-draw matrix.
#' Numerical derivatives refer to the selected finite approximation;
#' integration accuracy requires resolution checks.
#' Fixed weights do not by themselves supply a sampling interpretation for
#' likelihood-based inference.
#'
#' Checked convergence requires a successful optimizer status, finite final
#' derivatives, a feasible maximum projected score no larger than
#' `control$gradtol`,
#' and no detected adverse Hessian curvature.
#' Full observed-information conditioning and active bounds are recorded
#' separately for inference.
#' These are local diagnostics, not a guarantee of a global maximum.
#' `optimSequence` stages may supply box bounds in their control lists for
#' `nlminb`, `solnp`, or `ipopt`;
#' bounds on other methods are rejected instead of silently ignored.
#'
#' @section Numerical integration:
#' `intRule = "auto"` selects the method in the table below from the
#' inefficiency distribution.
#' It does not compare every available method on the supplied dataset or switch
#' methods when an estimated shape approaches a special case.
#' The available methods include the automatic choice.
#'
#' \tabular{lll}{\strong{Distribution (`udist`)} \tab \strong{Auto}
#' \tab \strong{Available methods} \cr
#' Gamma (`gamma`) \tab `pcf` \tab `pcf`, `gl`, `de`, `sl` \cr
#' Nakagami (`nakagami`) \tab `pcf` \tab `pcf`, `gl`, `de`, `sl` \cr
#' Weibull (`weibull`) \tab `de` \tab `de`, `gl`, `sl` \cr
#' Lognormal (`lognormal`) \tab `de` \tab `de`, `gh`, `sl` \cr
#' Birnbaum-Saunders (`birnsaun`) \tab `sl` \tab `sl`, `de`, `gh` \cr
#' Inverse Gaussian (`invgauss`) \tab `de` \tab `de`, `gl`, `sl` \cr
#' Generalized gamma (`gengamma`) \tab `de` \tab `de`, `gl`, `sl` \cr
#' Beta-exponential (`betaexpo`) \tab `gj` \tab `gj`, `de`, `sl` \cr
#' GB2 (`gb2`) \tab `de` \tab `de`, `gj`, `sl` \cr
#' }
#'
#' The remaining inefficiency families have analytical convolution densities;
#' their `"auto"` choice resolves to `"analytic"`.
#' The numerical method codes mean:
#' \describe{
#'   \item{`pcf`}{Evaluation through a parabolic-cylinder-function
#'     representation of the convolution.}
#'   \item{`gl`}{Gauss-Laguerre quadrature, with a generalized weight where
#'     implemented for the family.}
#'   \item{`gh`}{Gauss-Hermite quadrature on a normal-variable representation
#'     of the integral.}
#'   \item{`gj`}{Gauss-Jacobi quadrature matched to a beta-weight
#'     representation on a bounded interval.}
#'   \item{`de`}{Double-exponential quadrature: exp-sinh on a positive
#'     integration domain, or tanh-sinh on a bounded transformed domain,
#'     depending on the family.}
#'   \item{`sl`}{Simulated likelihood using the selected random or quasi-Monte
#'     Carlo draw scheme.}
#' }
#'
#' The fitted object records the resolved method in `intRuleUsed` and its
#' numerical settings in `intInfo`.
#'
#' @section Choosing the default integration rule:
#' The defaults use representations that work well for each distribution.
#' Their accuracy should still be checked for the fitted parameters.
#' \describe{
#'   \item{Gamma and Nakagami: `pcf`.}{ Both convolutions admit a
#'     parabolic-cylinder-function representation.
#'     This representation does not require a user-selected likelihood grid or
#'     simulation draw count.
#'     The special functions themselves are evaluated numerically, so stable
#'     evaluation and floating-point limitations still matter.
#'     Per-observation integral derivatives can cost more than a simple
#'     closed-form likelihood.
#'     PCF trials outside the configured numerical log-shape limits are
#'     rejected before AD evaluation.
#'     `Nodes`, `Nsim` and `deAdaptive` do not control this route.}
#'   \item{Weibull: `de`.}{ The transformed integrand can have fractional-power
#'     endpoint behavior, and the normal-noise kernel can become sharply
#'     concentrated.
#'     DE permits refinement of both spacing and truncation.
#'     The smooth exponential special case does not establish the accuracy of a
#'     fixed Gauss-Laguerre order for general Weibull shapes.
#'     Gauss-Laguerre remains useful when its nodes adequately resolve the
#'     integrand.}
#'   \item{Lognormal: `de`.}{ DE provides a refinable positive-domain
#'     representation for a potentially skewed integrand.
#'     Gauss-Hermite is a natural alternative on the lognormal's underlying
#'     normal scale, but a fixed order may miss a narrow conditional-likelihood
#'     peak.}
#'   \item{Birnbaum-Saunders: `sl`.}{ The normal-scale representation can
#'     produce narrow peaks between Gauss-Hermite nodes, particularly with
#'     small noise variance.
#'     Prior-based simulation avoids relying on the placement of a fixed
#'     quadrature grid.
#'     Finite draws can nevertheless poorly represent the important region;
#'     draw refinement is still needed.
#'     Gauss-Hermite can be effective for sufficiently smooth, resolved cases.}
#'   \item{Inverse Gaussian: `de`.}{ DE provides spacing and truncation
#'     controls for a positive-support integrand whose concentration changes
#'     with the distribution's parameters.
#'     Gauss-Laguerre is an alternative when its transformed nodes resolve the
#'     likelihood kernel.}
#'   \item{Generalized gamma: `de`.}{ Its shape parameters allow varied
#'     behavior near zero and in the tail.
#'     DE allows the spacing and integration range to be refined as the shape
#'     changes.
#'     Gauss-Laguerre quadrature and simulation provide alternative checks.}
#'   \item{Beta-exponential: `gj`.}{ A change of variable expresses the
#'     integral as a beta-weighted expectation on the unit interval.
#'     Gauss-Jacobi incorporates that weight directly and is the natural
#'     default for this representation.
#'     Its finite order still needs checking.}
#'   \item{Generalized beta of the second kind: `de`.}{ The three shape
#'     parameters can produce varied endpoint and tail behavior after the
#'     bounded-domain transformation.
#'     DE allows direct grid refinement across these configurations;
#'     Gauss-Jacobi remains available as an alternative.}
#' }
#'
#' @section Gaussian quadrature order:
#' `Nodes` sets the fixed order for the resolved GL, GH or GJ rule.
#' The quadrature object is generated internally and its actual order is
#' retained in `intInfo` for reproducible prediction.
#' The fitting code can also refine Gaussian orders internally.
#' These internal controls are not additional `sfacross()` arguments.
#'
#' @section Assessing integration accuracy:
#' `Nodes` sets the Gaussian order or the fixed DE count when
#' `deAdaptive = FALSE`.
#' With `deAdaptive = TRUE`, DE grid selection uses internal defaults: initial
#' spacing .25, maximum halving level 6, initial window 5, window increment 1,
#' maximum window 9 and
#' likelihood tolerances 1e-7 and 1e-8.
#' The initial selection record is stored in `intInfo$grid_selection`.
#' The selected DE grid stays fixed during optimization.
#' Fixed DE mode uses a symmetric transformed interval from -5 to 5.
#' Its half-count is \eqn{M=\lceil(\mathrm{Nodes}-1)/2\rceil} and spacing
#' is \eqn{h=5/M}, giving an odd nominal count \eqn{2M+1}.
#' Both modes record `requested_nodes`, `nominal_nodes`, `n_nodes`, `h`, `M`
#' and `deAdaptive` in `intInfo`, where applicable.
#' The final DE check compares the fitted criterion with a half-spacing grid
#' and a wider half-spacing grid, including the total parameter score.
#' Probe grids are temporary and do not replace the fitted grid.
#' Inspect `intInfo$accuracy` after a warning and consider more nodes or
#' automatic selection.
#' Coarse fixed rules can also fail the existing prior-mass validity checks.
#' An initial-grid or unit-mass check does not establish likelihood accuracy at
#' the fitted parameters.
#' The fitted rule and its settings are saved for prediction and other
#' post-estimation calculations.
#' `intControl` is built internally from `Nodes` and the existing simulation
#' arguments;
#' users do not supply a separate integration-control list.
#'
#' For simulated likelihood, increase `Nsim` rather than `Nodes`.
#' A fixed seed makes a calculation reproducible, not necessarily accurate.
#' Finite-draw variability and bias from taking the logarithm of an estimated
#' density can still affect estimation;
#' quasi-Monte Carlo error also depends on the selected draw scheme.
#'
#' Check stability of the fitted log likelihood, coefficients, and relevant
#' predictions under finer quadrature or more draws, especially with small
#' noise variance, extreme shape parameters, or estimates far from their
#' starting values.
#' Compare another available rule where practical.
#' Optimizer convergence checks assess the selected finite numerical criterion
#' and do not replace these integration checks.
#'
#' @section Progress and initialization:
#' Stage/status messages identify preliminary component fits, mixture starts,
#' optimizer stages, and automatic quadrature refits where applicable.
#' A status message describes the optimizer's stopping rule, not the KKT
#' outcome.
#' Warnings arising while constructing starting values are captured as
#' `initialization$notes` when finite usable starts are obtained.
#' Starting-value moment calculations are stored in `initialization$moments`.
#' The starting vector is stored in `startVal`.
#' Detailed notes are printed only when `printInfo = TRUE` and remain visible
#' in `summary()`.
#' Opposite-sign OLS residual skewness is a stored diagnostic note.
#' Invalid starts and failed required initialization remain errors.
#' Warnings from the actual optimization and final numerical checks are not
#' suppressed by this starting-value policy.
#'
#' @section Local optimality diagnostics:
#' `convergenceDiagnostics$kkt1` checks parameter feasibility and the final
#' projected score against `control$gradtol`.
#' `convergenceDiagnostics$kkt2` checks strict observed-information curvature
#' against `control$kkt2tol`, including active bounds.
#' `TRUE`, `FALSE`, and unavailable/inconclusive `NA` results are independent
#' of the optimizer stopping message.
#' See [summary()] for the critical-cone convention and numerical limits.
#' These diagnostics do not suppress usable covariance-based coefficient
#' standard errors.
#'
#' @section Likelihood domain:
#' New fits store `likelihoodDomain`, independently of convergence and
#' covariance.
#' Use \code{\link{likelihoodDomain}} to recompute the sufficient collapse-path
#' checks from the recorded bounds and positive-weight fitted design.
#' Finite estimates and usable standard errors remain available with cautions.
#' An unverified domain prevents automatic ranking and calibrated LR inference;
#' Checked bootstrap inference requires the original and accepted refits
#' to pass.
#' No variance floor is imposed automatically.
#'
#' @return An object of class `sfacross`.
#' Its main components are:
#' \describe{
#'   \item{`call`, `formula`, `S`, `udist`, `scaling`, `logDepVar`}{The fitted
#'     call and model specification.}
#'   \item{`modelData`, `rowIndex`}{The retained raw data and their row
#'     indices.}
#'   \item{`Nobs`, `nXvar`, `nmuZUvar`, `nuZUvar`, `nvZVvar`, `nParm`}{The
#'     retained row count and equation sizes.
#'     `nmuZUvar` is present for distributions with a location parameter,
#'     including truncated-normal, folded-normal and lognormal inefficiency.
#'     Use `nobs()` for the positive-weight likelihood count.}
#'   \item{`modelInfo`}{Fitted terms, contrasts, factor levels and
#'     design-column names used for prediction.}
#'   \item{`startVal`, `startLoglik`, `initialization`}{Starting values, their
#'     log likelihood and initialization diagnostics.}
#'   \item{`mlParam`, `mlLoglik`}{The fitted parameter vector and maximized
#'     numerical log likelihood.}
#'   \item{`gradient`, `gradL_OBS`, `gradientNorm`}{The total score,
#'     observation scores and Euclidean score norm.}
#'   \item{`hessianAD`, `invHessian`, `hessianType`}{The observed AD Hessian,
#'     coefficient covariance and covariance calculation label.}
#'   \item{`mleObj`, `optType`, `nIter`, `optStatus`}{Optimizer results and
#'     stopping information.}
#'   \item{`convergenceDiagnostics`, `optim_stages`, `optimSequence`}{Final
#'     convergence checks and optimizer-stage history.}
#'   \item{`intRuleUsed`, `intInfo`, `integrationArguments`}{The fitted
#'     integration rule, its numerical settings and the settings assembled from
#'     the function arguments.}
#'   \item{`Nodes`, `simDist`, `Nsim`}{The fitted Gaussian order or
#'     simulated-likelihood draw settings, when applicable.
#'     The retained DE count is recorded in `intInfo$n_nodes`.}
#'   \item{`dataTable`}{The retained data with observation weights, OLS and
#'     frontier fitted values and residuals, and observation log-likelihood
#'     contributions.}
#'   \item{`olsParam`, `olsStder`, `olsSigmasq`, `olsLoglik`, `olsSkew`,
#'     `olsM3Okay`}{Preliminary OLS estimates and residual diagnostics.}
#'   \item{`CoelliM3Test`, `AgostinoTest`}{Stored OLS residual-skewness and
#'     D'Agostino-Pearson normality diagnostics.
#'     `AgostinoTest` is `NULL` with fewer than twenty usable positive-weight
#'     OLS residuals.
#'     Use `skewnessTest()` to retrieve these diagnostics.}
#'   \item{`mlDate`}{The saved estimation date and time.}
#' }
#' `bread()` and `estfun()` use the observed log-likelihood information and
#' observation scores.
#'
# @author K Hervé Dakpo
#' @seealso \code{\link{efficiencies}}, \code{\link{marginal}},
#' \code{\link{sfalcmcross}}, \code{\link{sfaselectioncross}}
#'
#' @references Aigner, D., Lovell, C. A. K., and Schmidt, P. 1977.
#' Formulation and estimation of stochastic frontier production function models.
#' \emph{Journal of Econometrics}, \bold{6}(1), 21--37.
#'
#' Battese, G. E., and Coelli, T. J. 1995. A model for technical inefficiency
#' effects in a stochastic frontier production function for panel data.
#' \emph{Empirical Economics}, \bold{20}(2), 325--332.
#'
#' Caudill, S. B., and Ford, J. M. 1993. Biases in frontier estimation due to
#' heteroscedasticity. \emph{Economics Letters}, \bold{41}(1), 17--20.
#'
#' Caudill, S. B., Ford, J. M., and Gropper, D. M. 1995.
#' Frontier estimation and firm-specific inefficiency measures in the presence
#' of heteroscedasticity. \emph{Journal of Business & Economic Statistics},
#' \bold{13}(1), 105--111.
#'
#' Coelli, T. 1995. Estimators and hypothesis tests for a stochastic frontier
#' function - a Monte-Carlo analysis. \emph{Journal of Productivity Analysis},
#'  \bold{6}:247--268.
#'
#' D'Agostino, R., and E.S. Pearson. 1973. Tests for departure from normality.
#' Empirical results for the distributions of \eqn{b_2} and \eqn{\sqrt{b_1}}.
#' \emph{Biometrika}, \bold{60}:613--622.
#'
#' Desale, M. 2023. A Normal-Weighted Exponential Stochastic Frontier Model.
#' \emph{Ethiopian Journal of Business and Economics (The)} \bold{13}:57–81.
#'
#' Ghadge, C., and T. Ramanathan 2012. Technical efficiency with inverse
#' Gaussian and log normal frontiers. Working paper.
#'
#' Greene, W. H. 2003. Simulated likelihood estimation of the normal-Gamma
#' stochastic frontier function. \emph{Journal of Productivity Analysis},
#' \bold{19}(2-3), 179--190.
#'
#' Griffin, J.E., and M.F.J. Steel. 2008. Flexible mixture modelling of
#' stochastic frontiers. \emph{Journal of Productivity Analysis}
#' \bold{29}:33–50.
#'
#' Hadri, K. 1999. Estimation of a doubly heteroscedastic stochastic frontier
#' cost function. \emph{Journal of Business & Economic Statistics},
#' \bold{17}(3), 359--363.
#'
#' Hajargasht, G. 2014. The Folded Normal Stochastic Frontier. Working Paper.
#'
#' Hajargasht, G. 2015. Stochastic frontiers with a Rayleigh distribution.
#' \emph{Journal of Productivity Analysis}, \bold{44}(2), 199--208.
#'
#' Hess, S., K.E. Train, and J.W. Polak. 2006.
#' On the use of a Modified Latin Hypercube Sampling (MLHS) method in the
#' estimation of a Mixed Logit Model for vehicle choice.
#' \emph{Transportation Research Part B: Methodological} \bold{40}:147– 163.
#'
#' Huang, C. J., and Liu, J.-T. 1994. Estimation of a non-neutral stochastic
#' frontier production function. \emph{Journal of Productivity Analysis},
#' \bold{5}(2), 171--180.
#'
#' Kumbhakar, S. C., Ghosh, S., and McGuckin, J. T. 1991.
#' A generalized production frontier approach for estimating determinants of
#' inefficiency in U.S. dairy farms.
#' \emph{Journal of Business & Economic Statistics}, \bold{9}(3), 279--286.
#'
#' Li, Q. 1996. Estimating a stochastic production frontier when the adjusted
#' error is symmetric. \emph{Economics Letters}, \bold{52}(3), 221--228.
#'
#' Makieła, K., and B. Mazur. 2022. Model uncertainty and efficiency
#' measurement in stochastic frontier analysis with generalized errors.
#' \emph{Journal of Productivity Analysis} \bold{58}:35–54.
#'
#' Meeusen, W., and Vandenbroeck, J. 1977. Efficiency estimation from
#' Cobb-Douglas production functions with composed error.
#' \emph{International Economic Review}, \bold{18}(2), 435--445.
#'
#' Migon, H. S., and Medici, E. V. 2001. Bayesian hierarchical models for
#' stochastic production frontier. Lacea, Montevideo, Uruguay.
#'
#' Nguyen, N. B. 2010. Estimation of technical efficiency in stochastic
#' frontier analysis. PhD dissertation, Bowling Green State University, August.
#'
#' Nigusie, M.D. 2023. Normal-beta exponential stochastic frontier model:
#' Maximum simulated likelihood approach. \emph{Portuguese Economic Journal}.
#'
#' Papadopoulos, A. 2021. Stochastic frontier models using the generalized
#' exponential distribution. \emph{Journal of Productivity Analysis},
#' \bold{55}:15--29.
#'
#' Reifschneider, D., and Stevenson, R. 1991. Systematic departures from the
#' frontier: A framework for the analysis of firm inefficiency.
#' \emph{International Economic Review}, \bold{32}(3), 715--723.
#'
#' Stead, A.D. 2024. Maximum likelihood estimation of normal-gamma and
#' normal-Nakagami stochastic frontier models.
#' \emph{Journal of Productivity Analysis} \bold{63}:183–198.
#'
#' Stevenson, R. E. 1980. Likelihood Functions for Generalized Stochastic
#' Frontier Estimation. \emph{Journal of Econometrics}, \bold{13}(1), 57--66.
#'
#' Tsionas, E. G. 2007. Efficiency measurement with the Weibull stochastic
#' frontier. \emph{Oxford Bulletin of Economics and Statistics},
#' \bold{69}(5), 693--706.
#'
#' Wang, K., and Ye, X. 2020. Development of alternative stochastic frontier
#' models for estimating time-space prism vertices. \emph{Transportation}.
#'
#' Wang, H.J., and Schmidt, P. 2002. One-step and two-step estimation of the
#' effects of exogenous variables on technical efficiency levels.
#' \emph{Journal of Productivity Analysis}, \bold{18}:129--144.
#'
#' Wang, J. 2012. A normal truncated skewed-Laplace model in stochastic
#' frontier analysis. Master thesis, Western Kentucky University, May.
#'
#' Yenilmez, İ. 2024. Exploring the Lindley Distribution in Stochastic Frontier
#' Analysis: Numerical Methods and Applications. \emph{In  Symmetry}.
#'
#' @keywords models optimize cross-section likelihood
#' @examples
#'
#' # Using data on fossil fuel fired steam electric power generation plants in
#' # the U.S.
#' ## Translog (cost function) half normal with heteroscedasticity
#' tl_u_h <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'hnormal', uhet = ~ regu, data = utility, S = -1, method = 'bfgs')
#' summary(tl_u_h)
#'
#' ## Translog (cost function) truncated normal with heteroscedasticity
#' tl_u_t <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu, data = utility, S = -1, method = 'bhhh')
#' summary(tl_u_t)
#'
#' ## Translog (cost function) truncated normal with scaling property
#' tl_u_ts <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu, uhet = ~ regu, data = utility, S = -1,
#' scaling = TRUE, method = 'mla')
#' summary(tl_u_ts)
#'
#' # Using data on Philippine rice producers
#' ## Cobb Douglas (production function) generalized exponential, and Weibull
#' ## distributions
#'
#' cb_p_ge <- sfacross(formula = log(PROD) ~ log(AREA) + log(LABOR) + log(NPK) +
#' log(OTHER), udist = 'genexponential', data = ricephil, S = 1, method =
#' 'bfgs')
#' summary(cb_p_ge)
#'
#' cb_p_wb <- sfacross(formula = log(PROD) ~ log(AREA) + log(LABOR) + log(NPK) +
#' log(OTHER), udist = 'weibull', data = ricephil, S = 1, method =
#' 'bfgs', intRule = "gl", Nodes = 32)
#' summary(cb_p_wb)
#'
#' ## Compare with a higher fixed Gaussian order:
#'
#' cb_p_wb2 <- sfacross(formula = log(PROD) ~ log(AREA) + log(LABOR) +
#' log(NPK) + log(OTHER), udist = 'weibull', data = ricephil, S = 1, method =
#' 'bfgs', intRule = "gl", Nodes = 96)
#' summary(cb_p_wb2)
#'
#' # Using data on U.S. electric utility industry
#' ## Cost frontier Gamma distribution
#' tl_u_g <- sfacross(formula = log(cost/fprice) ~ log(output) +
#' I(log(output)^2) +
#' I(log(lprice/fprice)) + I(log(cprice/fprice)), udist = 'gamma', uhet = ~ 1,
#' data = electricity, S = -1, method = 'bfgs', intRule = "sl",
#' simType = 'halton', Nsim = 200, hessianType = 2)
#' summary(tl_u_g)
#'
#'
#' @export
sfacross <- function(
  formula,
  muhet,
  uhet,
  vhet,
  logDepVar = TRUE,
  data,
  subset,
  weights,
  wscale = TRUE,
  S = 1L,
  udist = "hnormal",
  scaling = FALSE,
  start = NULL,
  method = "bfgs",
  itermax = 2000,
  optimSequence = NULL,
  hessianType = 1L,
  intRule = "auto",
  Nodes = 64,
  simType = "halton",
  Nsim = 256,
  prime = 2L,
  burn = 10,
  leap = 0,
  antithetics = FALSE,
  seed = 12345,
  printInfo = FALSE,
  deAdaptive = TRUE,
  control = list(),
  ...
) {
  .sfa_control_bind(
    control,
    list(...),
    environment(),
    "cross",
    print_supplied = !missing(printInfo)
  )
  tol <- control$tol
  gradtol <- control$gradtol
  kkt2tol <- control$kkt2tol
  stepmax <- control$stepmax
  qac <- control$qac
  parscale <- control$parscale
  parscale_method <- control$parscale_method
  nm_beta <- control$nm_beta
  cmaes_lambda <- control$cmaes_lambda
  cmaes_sigma <- control$cmaes_sigma
  ucminf_invH <- control$ucminf_invH
  ipopt_linsolver <- control$ipopt_linsolver
  warn_nonconvergence <- control$warn_nonconvergence
  log_mu_bounds <- control$log_mu_bounds
  log_P_bounds <- control$log_P_bounds

  cl <- match.call()
  caller <- parent.frame()
  # check logical options ----------
  for (nm in c(
    "logDepVar",
    "wscale",
    "scaling",
    "antithetics",
    "printInfo",
    "warn_nonconvergence"
  )) {
    .sfa_logical(get(nm), nm)
  }
  kkt2tol <- .fo_kkt_tolerance(kkt2tol)
  # u distribution check ----------
  spec <- .sfacross_family(udist, scaling)
  if (spec$name == "zero") {
    stop(
      "Use sfazisfcross() for an exact-zero inefficiency group.",
      call. = FALSE
    )
  }
  udist <- spec$name
  # Prod.
  # vs. cost frontier ----------
  if (!is.numeric(S) || length(S) != 1L || is.na(S) || !S %in% c(-1, 1)) {
    stop("'S' must equal +1 or -1.", call. = FALSE)
  }
  S <- as.integer(S)
  # Optimization algorithms options ----------
  for (nm in c("tol", "gradtol", "stepmax", "cmaes_sigma")) {
    .sfa_number(get(nm), nm, 0, strict = TRUE)
  }
  .sfa_number(nm_beta, "nm_beta", 0, 1)
  qac <- .sfa_choice(qac, c("marquardt", "stephalving"), "qac")
  ucminf_invH <- .sfa_choice(
    ucminf_invH,
    c("identity", "start_hessian"),
    "ucminf_invH"
  )
  if (!is.null(cmaes_lambda)) {
    cmaes_lambda <- .sfa_number(cmaes_lambda, "cmaes_lambda", 2, integer = TRUE)
  }
  if (!is.null(ipopt_linsolver)) {
    ipopt_linsolver <- .sfa_choice(
      ipopt_linsolver,
      c(
        "mumps",
        "ma27",
        "ma57",
        "ma77",
        "ma86",
        "ma97",
        "pardiso",
        "pardisomkl",
        "spral",
        "wsmp"
      ),
      "ipopt_linsolver"
    )
  }
  hessianType <- .sfa_number(hessianType, "hessianType", 1, 2, integer = TRUE)
  Nodes <- .sfa_number(Nodes, "Nodes", 2, integer = TRUE)
  seed <- .sfa_number(seed, "seed", 0, integer = TRUE)
  for (nm in c("log_mu_bounds", "log_P_bounds")) {
    b <- get(nm)
    if (
      !is.numeric(b) || length(b) != 2L || any(!is.finite(b)) || b[1] >= b[2]
    ) {
      stop("'", nm, "' must have two finite increasing bounds.", call. = FALSE)
    }
  }
  # Formula manipulation ----------
  front <- Formula::Formula(formula)
  if (!identical(as.integer(length(front)), c(1L, 1L))) {
    stop(
      "'formula' must have one response and one right-hand side.",
      call. = FALSE
    )
  }
  muhet <- if (missing(muhet)) {
    ~1
  } else {
    muhet
  }
  uhet <- if (missing(uhet)) {
    ~1
  } else {
    uhet
  }
  vhet <- if (missing(vhet)) {
    ~1
  } else {
    vhet
  }
  raw <- if (missing(data)) {
    environment(front)
  } else {
    data
  }
  if (is.environment(raw)) {
    vars <- unique(c(
      all.vars(front),
      all.vars(muhet),
      all.vars(uhet),
      all.vars(vhet)
    ))
    values <- lapply(vars, function(n) get(n, envir = raw, inherits = TRUE))
    names(values) <- vars
    n <- max(vapply(values, NROW, integer(1L)))
    values <- values[vapply(values, NROW, integer(1L)) == n]
    raw <- as.data.frame(values, optional = TRUE)
  } else if (is.list(raw) && !is.data.frame(raw)) {
    raw <- as.data.frame(raw, optional = TRUE)
  }
  if (!is.data.frame(raw) || !nrow(raw)) {
    stop("'data' must provide a nonempty data frame or list.", call. = FALSE)
  }
  front <- formula(terms(front, data = raw, lhs = 1, rhs = 1))
  for (nm in c("muhet", "uhet", "vhet")) {
    f <- get(nm)
    if (
      !inherits(f, "formula") ||
        length(Formula::Formula(f))[1L] != 0L ||
        length(Formula::Formula(f))[2L] != 1L
    ) {
      stop("'", nm, "' must be a one-sided formula.", call. = FALSE)
    }
    f <- formula(terms(f, data = raw))
    if (attr(terms(f), "intercept") != 1L) {
      stop("'", nm, "' must contain an intercept.", call. = FALSE)
    }
    assign(nm, f)
  }
  if (!spec$location && length(attr(terms(muhet), "term.labels"))) {
    stop(
      "'muhet' is only available for tnormal, foldednormal, and lognormal.",
      call. = FALSE
    )
  }
  if (
    any(vapply(
      list(front, muhet, uhet, vhet),
      function(f) length(attr(terms(f), "offset")) > 0L,
      logical(1L)
    ))
  ) {
    stop("Offsets are not supported in these frontier models.", call. = FALSE)
  }
  Form <- if (spec$location) {
    Formula::as.Formula(front, muhet, uhet, vhet)
  } else {
    Formula::as.Formula(front, uhet, vhet)
  }
  # Generate required objects ----------
  mc <- match.call(expand.dots = FALSE)
  mc <- mc[c(1L, match(c("subset", "weights"), names(mc), nomatch = 0L))]
  mc[[1L]] <- quote(stats::model.frame)
  mc$formula <- Form
  mc$data <- quote(.sfa_raw)
  mc$na.action <- quote(stats::na.pass)
  mc$drop.unused.levels <- TRUE
  mc$.sfacross_rowid <- seq_len(nrow(raw))
  mf <- eval(mc, list2env(list(.sfa_raw = raw), parent = caller))
  mf <- mf[!is.na(mf[["(.sfacross_rowid)"]]), , drop = FALSE]
  w <- model.weights(mf)
  if (!is.null(w) && (!is.numeric(w) || any(!is.finite(w)) || any(w < 0))) {
    stop("Weights must be finite and nonnegative.", call. = FALSE)
  }
  keep <- .sfa_complete(mf)
  mf <- mf[keep, , drop = FALSE]
  if (!nrow(mf)) {
    stop("No complete finite observations remain.", call. = FALSE)
  }
  rows <- as.integer(mf[["(.sfacross_rowid)"]])
  w <- if (is.null(w)) {
    rep(1, nrow(mf))
  } else {
    as.numeric(w[keep])
  }
  if (!any(w > 0)) {
    stop(
      "At least one retained observation must have positive weight.",
      call. = FALSE
    )
  }
  if (wscale) {
    w <- .sfa_normalize_weights(w)
  } else if (!is.finite(sum(w))) {
    stop(
      paste0(
        "Total weight is not finite; ",
        "use wscale = TRUE or rescale weights."
      ),
      call. = FALSE
    )
  }
  y <- model.response(mf, "numeric")
  if (!is.numeric(y) || is.matrix(y)) {
    stop("The response must be a numeric vector.", call. = FALSE)
  }
  mats <- setNames(
    lapply(seq_len(if (spec$location) 4L else 3L), function(j) {
      model.matrix(Form, mf, rhs = j)
    }),
    if (spec$location) {
      c("Xvar", "muHvar", "uHvar", "vHvar")
    } else {
      c("Xvar", "uHvar", "vHvar")
    }
  )
  if (!ncol(mats$Xvar)) {
    stop("The frontier must contain at least one coefficient.", call. = FALSE)
  }
  for (nm in names(mats)) {
    if (qr(mats[[nm]][w > 0, , drop = FALSE])$rank < ncol(mats[[nm]])) {
      stop(
        "The positive-weight '",
        nm,
        "' design is rank deficient.",
        call. = FALSE
      )
    }
  }
  if (
    scaling &&
      (!identical(colnames(mats$muHvar), colnames(mats$uHvar)) ||
        !isTRUE(all.equal(unname(mats$muHvar), unname(mats$uHvar))) ||
        ncol(mats$uHvar) < 2L)
  ) {
    stop(
      "Scaling requires identical location/scale designs with a non-intercept driver.",
      call. = FALSE
    )
  }
  pnames <- .sfa_parameter_names(mats, spec, scaling)
  nParm <- length(pnames)
  N <- length(y)
  if (nParm > sum(w > 0)) {
    stop("More parameters than positive-weight observations.", call. = FALSE)
  }
  if (
    !is.null(start) &&
      (!is.numeric(start) || length(start) != nParm || any(!is.finite(start)))
  ) {
    stop(
      "'start' must be a finite numeric vector of length ",
      nParm,
      ".",
      call. = FALSE
    )
  }
  if (!is.null(start)) {
    start <- .sfa_align_start(start, pnames)
  }
  # Optimization sequencing ----------
  sequence <- .sfa_stage_sequence(
    method,
    itermax,
    optimSequence,
    parscale,
    parscale_method,
    nParm
  )
  # Numerical quadrature & SL options ----------
  integrationArguments <- .sfa_int_options(environment())[[1L]]
  integ <- .sfa_int_build(spec, intRule, integrationArguments, gradtol)
  # OLS estimation + skewness test ----------
  ols <- stats::lm.wfit(mats$Xvar, as.numeric(y), w)
  ols$terms <- terms(front)
  class(ols) <- "lm"
  names(ols$coefficients) <- colnames(mats$Xvar)
  r <- as.numeric(ols$residuals[w > 0])
  m2 <- mean((r - mean(r))^2)
  m3 <- mean((r - mean(r))^3)
  if (!is.finite(m2) || m2 <= 0) {
    stop(
      "Positive-weight OLS residuals have no usable variance.",
      call. = FALSE
    )
  }
  skew <- m3 / m2^1.5
  # if (S * skew > 0) {
  #   warning(
  #     "OLS residual skewness has the opposite sign to the usual frontier
  #      diagnostic;
  #      check specification and initialization.",
  # call.
  #     = FALSE
  #   )
  # }
  initialization <- list(
    method = if (is.null(start)) {
      "distribution initializer"
    } else {
      "user-supplied start"
    },
    notes = .sfa_initial_skew_note(r, S),
    moments = NULL
  )
  # AD backend construction ----------
  args <- c(
    list(
      nXvar = ncol(mats$Xvar),
      nuZUvar = ncol(mats$uHvar),
      nvZVvar = ncol(mats$vHvar),
      Yvar = as.numeric(y),
      wHvar = w,
      S = S
    ),
    mats
  )
  if (spec$location) {
    args$nmuZUvar <- ncol(mats$muHvar)
  }
  if (is.null(start)) {
    initargs <- c(list(olsObj = ols$coefficients, epsiRes = r), args)
    for (nm in names(mats)) {
      initargs[[nm]] <- mats[[nm]][w > 0, , drop = FALSE]
    }
    initargs$Yvar <- as.numeric(y[w > 0])
    initargs$wHvar <- w[w > 0]
    f <- get(spec$start, mode = "function")
    initial <- .sfa_initial_capture(
      do.call(f, initargs[intersect(names(initargs), names(formals(f)))])
    )
    initialization$notes <- unique(c(initialization$notes, initial$notes))
    initialization["moments"] <- list(initial$moments)
    if (!is.null(initial$error)) {
      stop(
        "Starting-value initialization failed: ",
        paste(c(initial$error, initial$notes), collapse = " "),
        call. = FALSE
      )
    }
    start <- initial$value
  }
  if (!is.numeric(start) || length(start) != nParm || any(!is.finite(start))) {
    stop(
      "Initializer returned invalid starting parameters. ",
      paste(initialization$notes, collapse = " "),
      call. = FALSE
    )
  }
  .sfa_initial_report(initialization$notes, printInfo)
  names(start) <- pnames
  backend <- .sfa_backend(spec, start, args, integ, log_P_bounds, log_mu_bounds)
  # optimization options and runs ----------
  opt <- list(
    printInfo = printInfo,
    tol = tol,
    gradtol = gradtol,
    kkt2tol = kkt2tol,
    stepmax = stepmax,
    qac = qac,
    nm_beta = nm_beta,
    cmaes_lambda = cmaes_lambda,
    cmaes_sigma = cmaes_sigma,
    ucminf_invH = ucminf_invH,
    ipopt_linsolver = ipopt_linsolver,
    warn_nonconvergence = warn_nonconvergence,
    seed = seed
  )
  fitted_order <- .sfa_fit_order(backend, start, sequence, opt)
  backend <- fitted_order$backend
  result <- fitted_order$result
  on.exit(.sfa_order_free(backend), add = TRUE)
  H <- result$hessian
  covariance_matrix <- if (hessianType == 1L) {
    H
  } else {
    -crossprod(result$mleObj$gradL_OBS)
  }
  covariance <- if (all(is.finite(covariance_matrix))) {
    invHess_fun(covariance_matrix)
  } else {
    matrix(NA_real_, nParm, nParm)
  }
  dimnames(covariance) <- list(pnames, pnames)
  fitted <- drop(mats$Xvar %*% result$mlParam[seq_len(ncol(mats$Xvar))])
  modelData <- raw[rows, , drop = FALSE]
  rownames(modelData) <- rownames(mf)
  table <- modelData
  if (!"IdObs" %in% names(table)) {
    table$IdObs <- rows
  }
  table$weights <- w
  table$olsResiduals <- as.numeric(ols$residuals)
  table$olsFitted <- as.numeric(ols$fitted.values)
  table$mlResiduals <- as.numeric(y) - fitted
  table$mlFitted <- fitted
  table$logL_OBS <- result$mleObj$logL_OBS
  M3 <- m3 / sqrt(6 * m2^3 / length(r))
  dago <- NULL
  if (length(r) >= 20L) {
    dago <- dagoTest(r)
    class(dago) <- "dagoTest"
  }
  olss <- summary(ols)
  # Return object list ----------
  out <- list(
    call = cl,
    formula = Form,
    S = S,
    typeSfa = if (S == 1L) {
      "Stochastic Production/Profit Frontier, e = v - u"
    } else {
      "Stochastic Cost Frontier, e = v + u"
    },
    Nobs = N,
    nXvar = ncol(mats$Xvar),
    nuZUvar = ncol(mats$uHvar),
    nvZVvar = ncol(mats$vHvar),
    nParm = nParm,
    scaling = scaling,
    logDepVar = logDepVar,
    udist = udist,
    startVal = start,
    initialization = initialization,
    dataTable = table,
    modelData = modelData,
    rowIndex = rows,
    modelInfo = .sfa_model_info(Form, mf, mats, names(raw)),
    olsParam = ols$coefficients,
    olsStder = sqrt(
      diag(olss$cov.unscaled) *
        olss$sigma^2
    ),
    olsSigmasq = olss$sigma^2,
    olsLoglik = as.numeric(logLik(ols)),
    olsSkew = skew,
    olsM3Okay = if (S * skew < 0) {
      "Residuals have the expected skewness"
    } else {
      "Residuals do not have the expected skewness"
    },
    CoelliM3Test = c(z = M3, p.value = 2 * pnorm(-abs(M3))),
    AgostinoTest = dago,
    isWeights = !isTRUE(all.equal(w, rep(1, N))),
    optType = paste(toupper(tail(sequence, 1L)[[1L]]$method), "max."),
    nIter = result$mleObj$iterations %||% result$mleObj$ni %||% NA_integer_,
    optStatus = result$mleObj$message %||%
      "",
    startLoglik = result$startLoglik,
    mlLoglik = result$loglik,
    mlParam = result$mlParam,
    gradient = result$gradient,
    gradL_OBS = result$mleObj$gradL_OBS,
    gradientNorm = sqrt(sum(result$gradient^2)),
    invHessian = covariance,
    hessianType = if (hessianType == 1L) "Analytic Hessian" else "BHHH Hessian",
    hessianAD = H,
    mlDate = format(
      Sys.time(),
      "Model was estimated on : %b %a %d, %Y at %H:%M"
    ),
    integrationArguments = integrationArguments,
    intRuleUsed = backend$intRule,
    intInfo = backend$intInfo,
    optim_stages = result$optim_stages,
    optimSequence = sequence,
    mleObj = result$mleObj,
    convergenceDiagnostics = result$mleObj$convergenceDiagnostics
  )
  if (spec$location) {
    out$nmuZUvar <- ncol(mats$muHvar)
  }
  if (backend$intRule == "sl") {
    out$simDist <- backend$intInfo$simType
    out$Nsim <- backend$intInfo$nSim
  }
  if (!is.null(backend$intInfo$nGL)) {
    out$Nodes <- backend$intInfo$nGL
  }
  if (!is.null(backend$intInfo$nGH)) {
    out$Nodes <- backend$intInfo$nGH
  }
  if (!is.null(backend$intInfo$nGJ)) {
    out$Nodes <- backend$intInfo$nGJ
  }
  class(out) <- "sfacross"
  out$control <- out$optimizerControl <- control
  out$refitSpec <- .sfa_refit_record("sfacross", environment())
  out$likelihoodDomain <- .sfa_likelihood_domain(out)
  out
}

# print for sfacross ----------
#' @rdname sfacross
#' @encoding UTF-8
#' @export
print.sfacross <- function(x, ...) .sfa_report_print_fit(x)

# Bread for Sandwich Estimator ----------
#' @rdname sfacross
#' @encoding UTF-8
#' @export
bread.sfacross <- function(x, ...) {
  if (identical(x$hessianType, "Analytic Hessian")) {
    x$invHessian * x$Nobs
  } else {
    invHess_fun(x$hessianAD) * x$Nobs
  }
}

# Gradients Evaluated at each Observation ----------
#' @rdname sfacross
#' @encoding UTF-8
#' @export
estfun.sfacross <- function(x, ...) x$gradL_OBS
