################################################################################
#                                                                              #
# R functions for the sfaR package                                             #
#                                                                              #
################################################################################

#------------------------------------------------------------------------------#
# Model: Finite Mixtures Stochastic Frontiers Analysis                         #
# Data: Cross sectional data & Pooled data                                     #
#------------------------------------------------------------------------------#

#' Finite mixtures of stochastic frontiers
#'
#' Fit structured frontier mixtures through `sfazisfcross`, `sfamisfcross`,
#' `sfacnsfcross` and `sfagzisfcross`.
#' The unrestricted latent-class model is fitted by \code{\link{sfalcmcross}}.
#' Nested technology/status mixtures are fitted by \code{\link{sfanlccross}}.
#' These fitters share the `sfamixturecross` base class and use the nineteen
#' continuous inefficiency distributions supported by \code{\link{sfacross}}.
#' Each component has normal noise.
#'
#' @name sfamixturecross
#' @aliases sfamixturecross-class sfazisfcross-class sfamisfcross-class
#' @aliases sfacnsfcross-class sfagzisfcross-class sfanlccross-class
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
#'   Supply one value or one per continuous component.
#'   `Nodes` also accepts one count per continuous component.
#'   Final checks use the complete weighted mixture likelihood and score.
#' @param formula A frontier formula, or a list of K formulas where K is the
#'   number of components.
#'   ZISF, MISF and CNSF require the same frontier equation and share its
#'   coefficients.
#'   GZISF permits separate equations and estimates separate frontier
#'   coefficients.
#'   Every component must use the same response expression and response scale.
#' @param muhet,uhet,vhet One-sided formulas for location, log squared
#'   inefficiency scale and log noise variance, or lists of K formulas.
#'   The default is `~1`.
#'   Location is used only by truncated-normal, folded-normal and lognormal
#'   laws.
#'   Using one formula gives the components the same regressors.
#'   Whether their coefficients are also shared depends on the chosen model.
#'   Shared coefficient blocks require identical equations and designs.
#'   The exact-zero component ignores location and inefficiency-scale formulas.
#' @param thet One-sided membership formula, default `~1`.
#'   An intercept is optional.
#'   The final component has reference index zero.
#'   In binary models, the link gives the probability of class 1.
#'   In ZISF, class 1 is the continuous-inefficiency component.
#' @param data A data frame or list.
#'   `NULL` uses the first frontier formula's environment.
#' @param subset,weights Expressions evaluated in data and then the caller.
#'   Weights must be finite and nonnegative.
#'   They multiply the log mixture density once, after mixing components.
#' @param udist One continuous distribution name, or one per continuous
#'   component.
#'   All nineteen distributions supported by `sfacross()` are available.
#'   A scalar is recycled over the requested continuous components.
#'   ZISF has one continuous component;
#'   GZISF has K-1.
#'   The final exact-zero component is added internally;
#'   do not supply `"zero"`.
#' @param sigmavType ZISF noise coefficients: `"common"` (default) or
#'   `"different"`.
#'   The frontier is shared in both cases.
#' @param sigmauType CNSF inefficiency law: `"common"` (default) or
#'   `"different"`.
#'   A common law shares location, scale, scaling and shape coefficients, and
#'   requires identical family and applicable designs.
#'   The frontier is shared and noise coefficients differ in both cases.
#' @param misfClasses,cnsfClasses Number of components, from two to ten.
#'   `NULL` infers the count from `udist`, with a minimum of two.
#' @param gzisfClasses Total component count, including the final exact-zero
#'   group, from two to ten.
#'   `NULL` uses `max(2, length(udist) + 1)`.
#' @param linkF Binary membership link: `"logit"`, `"probit"`, `"cauchit"` or
#'   `"cloglog"`.
#'   More than two components require `"logit"`, using multinomial logit.
#' @param scaling A logical scalar or one flag per continuous component.
#'   `TRUE` requires a truncated-normal law and the same location and scale
#'   design, including a non-intercept scaling driver.
#'   A `FALSE` flag is added for an exact-zero component.
#' @param start Complete starting values in the unique global coefficient
#'   layout.
#'   Named values must match the fitted coefficient names and are reordered.
#'   Use `names(coef(fit))` to inspect the layout.
#'   Do not supply both start and `startList`.
#' @param whichStart Initializer: `1` (default) uses component moment/OLS
#'   starts;
#'   `2` also refines pooled component fits.
#'   Identical pooled specifications are fitted once and reused.
#'   Proposals for shared initial coefficients are averaged before the joint
#'   fit.
#'   Complete supplied starts bypass automatic initialization.
#' @param randStart Compatibility alias for multiple starts.
#'   `NULL` uses `nStarts`;
#'   `FALSE` requests one start and `TRUE` five.
#'   Do not combine this alias with an explicit `nStarts`.
#' @param x A fitted mixture object or summary, as appropriate.
#' @param object A fitted mixture object.
#' @param grad,ci,level,moments,efficiency Summary controls as in
#'   \code{\link{summary}}.
#' @param ... Named legacy numerical arguments, accepted during migration.
#'   New calls should use `control`.
#'   Conflicting duplicate settings and unused arguments are rejected.
#' @inheritParams sfalcmcross
#'
#' @section Class hierarchy:
#' `sfamixturecross` is a common S3 base class and help topic, rather than an
#' additional estimation function.
#' An unrestricted LCM fit has classes `c("sfalcmcross", "sfamixturecross")`.
#' A ZISF fit has classes `c("sfazisfcross", "sfalcmcross", "sfamixturecross")`.
#' MISF, CNSF and GZISF use the same ordering with their respective first class.
#' Membership of the common class means that the fitted model is a finite
#' mixture.
#' The specific model determines its coefficient-sharing restrictions.
#' Nested technology/status fits have classes
#' `c("sfanlccross", "sfamixturecross")` and directly inherit the common
#' methods, with hierarchical probability targets.
#' Structured models also record their restriction type in `mixtureKind`.
#' An unrestricted LCM does not require that field or a structured-mixture
#' version.
#' The common class owns the shared methods for coefficients, covariance,
#' likelihood, observation counts, information criteria, fitted values,
#' residuals, predictions, efficiencies, marginal effects, partial effects,
#' printing, summaries and sandwich quantities.
#' LCM methods remain first in the inheritance path and forward directly to
#' these common implementations, preserving existing argument signatures.
#' These methods use the stored component specifications and coefficient maps.
#' The `lcmVersion` field identifies the component-data format.
#' S4 class registrations use the same ordering for texreg extraction.
#' Summaries retain `summary.sfalcmcross` and `summary.sfamixturecross`.
#' Their reporting classes are registered separately for texreg extraction.
#'
#' @details
#' Conditional on component membership, the frontier is
#' \deqn{Y_i=\mathbf{x}_{ik}'\boldsymbol{\beta}_k+V_{ik}-S U_{ik}.}
#' For an exact-zero component, \eqn{U_{ik}=0} with probability one.
#' Its response density is an ordinary normal density.
#' Shared coefficients are estimated once and counted once in information
#' criteria and covariance calculations.
#'
#' \describe{
#'   \item{LCM}{Two to ten components with separate frontier, noise and
#'     inefficiency coefficients, even when formulas or distributions coincide.}
#'   \item{ZISF}{Two components sharing a frontier, with one continuous
#'     inefficiency law and one exact-zero law.
#'     Noise coefficients are shared by default.}
#'   \item{MISF}{Two to ten continuous inefficiency components sharing frontier
#'     and noise coefficients.
#'     Each component has its own inefficiency parameters.}
#'   \item{CNSF}{Two to ten noise regimes sharing a frontier.
#'     The complete inefficiency law is common by default.
#'     Noise variances are free and are not automatically ordered.}
#'   \item{GZISF}{Two to ten components with separate frontier and noise
#'     coefficients;
#'     the final component has exact-zero inefficiency.}
#' }
#'
#' Membership probabilities and free component parameters are estimated jointly.
#' Prior probabilities describe membership before observing the outcome.
#' Posterior probabilities additionally condition on the component response
#' densities.
#' Labels can switch among exchangeable components.
#' Multiple starts, class sizes, curvature and integration resolution help
#' assess a fit.
#' Unrestricted noise mixtures can have an unbounded likelihood through
#' variance collapse.
#' No implicit variance floor, ordering constraint or regularization is imposed.
#'
#' The four structured entry points build integration controls internally from
#' `intRule`, `Nodes`, `deAdaptive`, `Nsim`, `simType`, seed, prime, burn, leap
#' and antithetics.
#' They have no public `intControl` argument.
#' DE grids are selected automatically or built from each component's `Nodes`.
#' They remain fixed during each optimizer sequence.
#' The same saved rules and simulation controls are reused after estimation.
#'
#' `efficiencies()` computes each component's conditional quantities and
#' combines expectations using posterior component probabilities.
#' The combined JLMS transform is the exponential of minus the combined
#' inefficiency mean.
#' `prob_zero` is the posterior probability of an exact-zero component.
#' That component has zero inefficiency and unit multiplicative efficiency.
#' Component intervals and modes are retained separately;
#' mixture intervals and global mixture modes are not obtained by averaging
#' them.
#' Combined multiplicative measures require `logDepVar = TRUE`.
#'
#' `marginal()` returns design-column effects.
#' \code{\link{partialEffects}} applies the chain rule to original covariates,
#'  transformations, interactions and variables entering several equations.
#' Posterior total effects include changes in membership and component
#' densities.
#' Coefficients and the modeled outcome are held fixed in these derivatives.
#'
#' KKT1 uses `control$gradtol` and KKT2 uses `control$kkt2tol`.
#' Explicit optimizer box bounds are included in those diagnostics.
#' Usable covariance-based standard errors remain visible when convergence
#' checks fail.
#' Natural-scale shape standard errors use the delta method;
#' shape p-values use the fitted log scale.
#'
#' Refit older experimental structured-mixture objects if they lack the
#' required component specifications and coefficient maps.
#' Compatible saved LCM fits retain their reporting methods.
#' New fits also inherit from the common mixture class.
#'
#' @section Likelihood domain:
#' Unrestricted mixtures can have scale-collapse paths with no finite global
#' maximum.
#' A returned finite fit and its usable standard errors remain available.
#' The separate `likelihoodDomain` record identifies an unverified domain.
#' Use \code{\link{likelihoodDomain}} to assess declared noise bounds for every
#' terminal component, including exact-zero branches.
#' No noise floor or penalty is imposed automatically.
#' Checked bootstrap inference requires protected reference and refit domains;
#' see \code{\link{bootstrapSFA}} for exploratory draws and their restrictions.
#' A passing domain check does not establish identification or coverage.
#'
#' @return A flat structured fit has its model-specific class, followed by
#' `sfalcmcross` and `sfamixturecross`.
#' It stores unique coefficients and covariance, component maps, sharing rules,
#' membership link, prior/posterior probabilities, initialization and optimizer
#' diagnostics, and fitted integration settings.
#' Nested fits inherit directly from the common class, as documented in
#' \code{\link{sfanlccross}}.
#' Reporting methods return the requested estimates or summary.
#' @seealso \code{\link{sfalcmcross}}, \code{\link{sfacross}},
#' \code{\link{efficiencies}}, \code{\link{marginal}},
#' \code{\link{partialEffects}}, \code{\link{predict.sfalcmcross}}
#'
#' @examples
#' \dontrun{
#' l <- sfalcmcross(y ~ x, data = dat, udist = c("hnormal", "gamma"))
#' z <- sfazisfcross(y ~ x, data = dat, udist = "gamma", thet = ~ z)
#' m <- sfamisfcross(y ~ x, data = dat, udist = c("hnormal", "gamma"))
#' c <- sfacnsfcross(y ~ x, data = dat, udist = "weibull")
#' g <- sfagzisfcross(list(y ~ x, y ~ x + z, y ~ x), data = dat,
#'                   udist = c("gamma", "tnormal"), gzisfClasses = 3)
#' inherits(l, "sfamixturecross")
#' inherits(z, "sfamixturecross")
#' class(z)
#' summary(z)
#' efficiencies(z, details = TRUE)
#' predict(z, type = "posterior")
#' partialEffects(z, variables = "z", combine = "posterior")
#' }
NULL

# Common reporting methods for latent-class frontier mixtures ----------
# The structured prototype guard applies only when mixtureKind is present.

#' @rdname sfamixturecross
#' @export
print.sfamixturecross <- function(x, ...) {
  if (!is.null(x$mixtureKind)) {
    .sfa_structured_object(x)
  }
  .sfa_report_print_fit(x)
}

#' @rdname sfamixturecross
#' @export
summary.sfamixturecross <- function(
  object,
  grad = FALSE,
  ci = FALSE,
  ...,
  level = .95,
  moments = TRUE,
  efficiency = TRUE
) {
  if (!is.null(object$mixtureKind)) {
    .sfa_structured_object(object)
  }
  .sfa_report_summary(object, grad, ci, level, moments, efficiency)
}

#' @rdname summary
#' @export
print.summary.sfamixturecross <- function(
  x,
  digits = max(3, getOption("digits") - 2),
  ...
) {
  if (!is.null(x$mixtureKind)) {
    .sfa_structured_object(x)
  }
  print.summary.sfacross(x, digits = digits, ...)
  invisible(x)
}

# Bread for the common mixture likelihood ----------
#' @rdname sfamixturecross
#' @export
bread.sfamixturecross <- function(x, ...) {
  .sfa_mixture_require_current(x)
  invHess_fun(x$hessianAD) * nrow(x$dataTable)
}

# Observation scores for the common mixture likelihood ----------
#' @rdname sfamixturecross
#' @export
estfun.sfamixturecross <- function(x, ...) x$gradL_OBS
