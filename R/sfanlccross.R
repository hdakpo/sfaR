################################################################################
#                                                                              #
# R functions for the sfaR package                                             #
#                                                                              #
################################################################################

#------------------------------------------------------------------------------#
# Model: Nested Latent Class Stochastic Frontier Analysis.                     #
# Data: Cross sectional data & Pooled data                                     #
#------------------------------------------------------------------------------#

#' Nested latent-class stochastic frontiers
#'
#' Estimate technology membership and efficiency status jointly.
#' Each technology contains a continuous-inefficiency branch and an exact-zero
#' inefficiency branch, sharing frontier and normal-noise coefficients.
#' The continuous branch may use any of the nineteen distributions supported by
#' \code{\link{sfacross}}.
#'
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
#'   Supply one value or one per technology, as for `Nodes`.
#'   The added zero-inefficiency leaves ignore these DE settings.
#' @param formula A frontier formula or one formula per technology.
#'   A common formula uses the same regressors for each technology, while their
#'   coefficients remain separate.
#'   Every technology must use the same response expression and response scale.
#' @param muhet,uhet,vhet One-sided formulas, or lists of one per technology,
#'   for location, log squared inefficiency scale and log noise variance.
#'   The default is `~1`.
#'   Location applies only to laws that have a location parameter.
#'   Within each technology, the two branches share frontier and noise
#'   coefficients exactly.
#'   The zero branch has no inefficiency parameters.
#' @param thet One-sided multinomial-logit formula for technology membership.
#'   The final technology is the reference with index zero.
#'   With one technology this formula is ignored and no corresponding
#'   coefficients are estimated.
#' @param sfhet One-sided binary-logit formula, or a list of one per
#'   technology, for the probability of belonging to the continuous-inefficiency
#'   branch conditional on technology.
#'   Using the same status formula for several technologies does not constrain
#'   their coefficients to be equal.
#' @param lcmClasses Number of technologies, from one to ten.
#'   `NULL` uses `max(2, length(udist))`.
#'   Each technology has two terminal branches, so ten technologies imply
#'   twenty components in the likelihood.
#' @param udist One continuous distribution name, or one per technology.
#'   A scalar is recycled over technologies.
#'   Use `hnormal`, `exponential`, `tnormal`, `foldednormal`, `rayleigh`,
#'   `uniform`, `gamma`, `lognormal`, `weibull`, `genexponential`, `tslaplace`,
#'   `wexponential`, `lindley`, `nakagami`, `invgauss`, `birnsaun`, `gengamma`,
#'   `betaexpo` or `gb2`.
#'   Do not supply `"zero"`;
#'   the point masses are added internally.
#' @param scaling A logical scalar or one flag per technology.
#'   A true flag requires the truncated-normal scaling specification described
#'   in \code{\link{sfalcmcross}}.
#' @param intRule One rule or one per technology.
#'   The available rules and defaults follow \code{\link{sfacross}}.
#'   Zero branches have analytic normal densities.
#'   `Nodes` and the explicit simulation arguments build controls internally.
#'   No public `intControl` argument is needed.
#'
#' @inheritParams sfamixturecross
#' @inheritParams sfalcmcross
#'
#' @details
#' Let \eqn{C_i} denote technology and \eqn{B_i=1} the branch with continuous
#' inefficiency.
#' With technology prior \eqn{\pi_{ij}} and conditional status prior
#' \eqn{q_{ij}}, the observation density is
#' \deqn{f_i(y_i)=\sum_j\pi_{ij}\{q_{ij}f_{ij}^{SF}(y_i)
#' +(1-q_{ij})f_{ij}^{0}(y_i)\}.}
#' The zero-branch density \eqn{f_{ij}^{0}} is normal with the technology's
#' frontier and noise variance.
#' Weights multiply the log density once, after mixing both layers.
#' They are not used to exponentiate branch densities for posterior membership.
#' TMB provides the gradient and Hessian of the joint mixture log likelihood.
#' Shared coefficients are estimated and counted once.
#'
#' The model is for cross-sectional or pooled observations with
#' observation-specific memberships.
#' It does not impose persistent technology or status membership over a panel,
#' and does not introduce a nested-logit dissimilarity parameter.
#' One technology gives a ZISF model with common noise.
#' As every status probability tends to one, the model approaches an ordinary
#' latent-class frontier.
#' Technology labels may be exchangeable, and nearly empty branches or
#' collapsing noise variances may make estimation unreliable.
#' Inspect multistart, KKT, covariance and integration diagnostics.
#' Deleting a branch or testing the number of technologies is not covered by
#' the usual chi-squared likelihood-ratio reference distribution.
#'
#' @section Reporting and prediction:
#' Fits have classes `c("sfanlccross", "sfamixturecross")` and inherit the
#' common coefficient, covariance, likelihood, information-criterion, sandwich,
#' summary and extraction methods.
#' Fitted values and residuals contain one column per technology.
#' Summary moments describe each technology's continuous SF branch;
#' a separate table reports posterior support for both branches.
#' Usable covariance-based standard errors remain available even if convergence
#' checks fail.
#'
#' For `predict()`, `prior` and `posterior` return technology probabilities,
#' and `class` returns the MAP technology.
#' `branch_prior` and `branch_posterior` return probabilities of the
#' inefficient status conditional on each technology.
#' `joint_prior` and `joint_posterior` return all terminal branches, ordered SF
#' then zero within each technology.
#' `prob_zero` is the overall posterior probability of exact efficiency.
#' `frontier` gives one deterministic frontier per technology.
#' `response` averages response means using joint prior probabilities.
#' `log_density` gives the unweighted log mixture density.
#' Posterior targets require the response and all applicable regressors.
#' Technology-only and conditional-status prior predictions need only their
#' respective membership regressors.
#' Zero-weight training rows retain prior and structural predictions but have
#' unavailable posterior targets, matching the common mixture convention.
#'
#' @section Efficiencies and effects:
#' If \eqn{\tau_{ij1}} and \eqn{\tau_{ij0}} are joint posterior probabilities,
#' and \eqn{m_{ij}} and \eqn{b_{ij}} are continuous-branch conditional
#' expectations of \eqn{U} and \eqn{\exp(-U)}, then
#' \deqn{E(U_i\mid y_i)=\sum_j\tau_{ij1}m_{ij},\qquad
#' E(\exp(-U_i)\mid y_i)=\sum_j(\tau_{ij0}+\tau_{ij1}b_{ij}).}
#' JLMS efficiency is the exponential of minus the combined inefficiency mean.
#' Efficiencies are relative to the latent technology, not to a metafrontier.
#' `efficiencies(..., details = TRUE)` provides combined expectations,
#' technology expectations, continuous-branch intervals and modes, and both
#' probability layers.
#' Mixture intervals and modes are not formed by averaging branch values.
#' Multiplicative measures require `logDepVar = TRUE`.
#'
#' `marginal()` and `partialEffects()` use the common terminal-component
#' representation.
#' With `combine = "posterior"`, conditional effects differentiate the overall
#' mean, including both membership layers and response-density weights.
#' Original-variable effects also apply the chain rule to transformations and
#' interactions, including variables appearing in several equations.
#' With `combine = "none"`, results describe the continuous and zero terminal
#' branches separately, not status-averaged technology means.
#' `total = FALSE` holds mixture weights fixed.
#' Unconditional design effects use `combine = "prior"`.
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
#' @return A `sfanlccross` object inheriting from `sfamixturecross`.
#' `nTechnologies` records the requested technology count.
#' `nComponents` and the legacy engine field `nClasses` both count terminal
#' components, equal to twice `nTechnologies`.
#' Internal classes, distributions, integration settings, prior and posterior
#' matrices are stored in interleaved SF/zero order.
#' The public prediction methods aggregate them to technologies by default.
#' `behavior` stores each status equation, design and coefficient map.
#' `nestingDiagnostics` reports weighted posterior support.
#' Refit older experimental nested fits that lack the current component maps.
#'
#' @seealso \code{\link{sfamixturecross}}, \code{\link{sfalcmcross}},
#' \code{\link{efficiencies}}, \code{\link{partialEffects}}
#'
#' @examples
#' \dontrun{
#' fit <- sfanlccross(ly ~ lk + ll + yr, data = worldprod,
#'   udist = c("hnormal", "gamma"), thet = ~yr,
#'   sfhet = list(~lk, ~ll), nStarts = 5)
#' summary(fit)
#' predict(fit, type = "posterior")
#' predict(fit, type = "branch_posterior")
#' predict(fit, type = "prob_zero")
#' efficiencies(fit, details = TRUE)
#' partialEffects(fit, variables = "lk", combine = "posterior")
#' }
#' @export
sfanlccross <- function(
  formula,
  muhet = ~1,
  uhet = ~1,
  vhet = ~1,
  thet = ~1,
  sfhet = ~1,
  logDepVar = TRUE,
  data = NULL,
  subset,
  weights,
  wscale = TRUE,
  S = 1L,
  udist = "hnormal",
  lcmClasses = NULL,
  start = NULL,
  whichStart = 1L,
  initAlg = "nm",
  initIter = 100L,
  method = "bfgs",
  hessianType = 1L,
  itermax = 2000L,
  printInfo = FALSE,
  scaling = FALSE,
  intRule = "auto",
  Nodes = 64L,
  simType = "halton",
  Nsim = 256L,
  prime = 2L,
  burn = 10L,
  leap = 0L,
  antithetics = FALSE,
  seed = 12345L,
  nStarts = 5L,
  startJitter = .15,
  startList = NULL,
  optimSequence = NULL,
  deAdaptive = TRUE,
  control = list(),
  ...
) {
  .sfa_control_bind(
    control,
    list(...),
    environment(),
    "mixture",
    print_supplied = !missing(printInfo)
  )

  .sfa_nlc_dispatch(match.call(), parent.frame(), environment())
}
