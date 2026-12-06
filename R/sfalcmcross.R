################################################################################
#                                                                              #
# R functions for the sfaR package                                             #
#                                                                              #
################################################################################

#------------------------------------------------------------------------------#
# Model: Latent Class Stochastic Frontier Analysis                             #
# Data: Cross sectional data & Pooled data                                     #
#------------------------------------------------------------------------------#

#' Latent-class stochastic frontiers with class-specific distributions
#'
#' @description
#' Fit a mixture of two to ten stochastic frontier models with
#' observation-specific class membership.
#' Each class has its own frontier, location where applicable, inefficiency
#' scale, noise variance and shape parameters.
#' A multinomial logit models the class probabilities.
#'
#' Many latent-class frontier models use half-normal inefficiency, as in Orea
#' and Kumbhakar (2004) and Parmeter and Kumbhakar (2014).
#' Griffin and Steel (2008) also consider generalized-gamma inefficiency.
#' This function allows each class to use any of the nineteen distributions
#' supported by \code{\link{sfacross}}.
#' Location, inefficiency-scale and noise-variance formulas can differ between
#' classes.
#'
#' @aliases sfalcmcross print.sfalcmcross sfalcmcross-class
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
#'   Supply one value or one per continuous component.
#'   `Nodes` also accepts one count per continuous component.
#'   Final checks use the complete weighted mixture likelihood and score.
#' @param formula A frontier formula or a list of one per class.
#'   Every class must use the same response expression and response scale.
#' @param uhet,vhet One-sided log squared-scale and log noise-variance
#'   formulas, either shared designs or lists of one formula per class.
#'   Include intercepts.
#' @param thet One-sided membership formula.
#'   The final class is the reference: its logit coefficients are fixed at zero
#'   solely for identification.
#' @param logDepVar Whether the supplied response is logged.
#'   Does not transform it.
#' @param data A data frame/list;
#'   defaults to the first frontier formula environment.
#' @param subset Optional row indices or logical expression, evaluated in data.
#' @param weights Finite nonnegative likelihood weights, applied once after
#'   mixing.
#' @param wscale Normalize weights to sum to the positive-weight retained row
#'   count.
#'   Zero-weight rows do not change the normalization.
#' @param S `1` for production/profit or `-1` for cost, common to all classes.
#' @param udist One distribution replicated across classes, or one name per
#'   class.
#'   All nineteen families supported by \code{\link{sfacross}} are available.
#' @param start Optional complete starting vector, class blocks followed by
#'   logits.
#' @param whichStart Starting-value strategy: `1` uses distribution-specific
#'   moment and OLS calculations;
#'   `2` (default) also refines pooled component fits using `initAlg` and
#'   `initIter`.
#'   Identical pooled specifications are fitted once and reused.
#'   Supplied complete starting vectors bypass this initialization.
#'   If a valid fallback is needed, its use and the initializer failure are
#'   recorded.
#' @param initAlg,initIter Optimizer and positive iteration limit for pooled
#'   starts.
#' @param lcmClasses Number of classes, from two to ten.
#'   The default is two.
#'   A distribution vector can determine the count when it is not supplied
#'   separately.
#' @param method,itermax Single-stage optimizer and iteration limit.
#' @param hessianType `1` uses the observed AD log-likelihood Hessian for
#'   covariance;
#'   `2` uses the outer product of weighted observation scores.
#' @param printInfo Logical, default `FALSE`.
#'   Enable iteration-level optimizer output and detailed initialization notes.
#'   Brief stage titles and optimizer stopping messages are emitted with
#'   [base::message()] even when `FALSE`.
#'   Wrap the fit in [base::suppressMessages()] to silence these messages;
#'   numerical warnings and errors are unaffected.
#' @param muhet Location formula or one per class;
#'   used only for truncated-normal, folded-normal, and lognormal classes.
#'   Other classes ignore its design.
#' @param scaling Logical scalar/vector: truncated-normal scaling for selected
#'   classes.
#' @param intRule One integration rule for numerical classes, or one per class,
#'   default `"auto"`.
#'   Analytic classes always use their closed-form likelihood.
#' @param Nodes,simType,Nsim,prime,burn,leap,antithetics,seed Integration
#'   controls as in \code{\link{sfacross}}.
#'   Seed also controls reproducible multiple starts;
#'   the caller's R random-number state is restored.
#' @param nStarts Number of starts, default five.
#'   The highest fitted log likelihood among checked converged runs is selected.
#'   If no run passes, the highest finite run is retained as unconverged for
#'   diagnosis.
#'   Outcomes for every run are retained.
#' @param startJitter Nonnegative relative perturbation for additional starts.
#' @param startList Optional list of complete starts;
#'   its length sets the run count.
#' @param optimSequence Optimizer sequences and
#'   parameter scaling, as in \code{\link{sfacross}}.
#' @param x A fitted object for printing or sandwich methods.
#' @param ... Named legacy numerical arguments, accepted during migration.
#'   New calls should use `control`.
#'   Conflicting duplicate settings and unused arguments are rejected.
#' @details
#' For fixed regressors,
#' \deqn{f_i(y_i)=\sum_{k=1}^K\pi_{ik} f_k(y_i-x_{ik}'\beta_k),\quad
#' \pi_{ik}=\frac{\exp(z_i'\theta_k)}{\sum_h\exp(z_i'\theta_h)},
#' \quad\theta_K=0.}
#' The criterion is `sum(weights * log(f_i))`.
#' Posterior class probabilities are proportional to `pi_ik * f_k`.
#' Observation weights multiply the resulting log mixture density, rather than
#' changing the component densities.
#'
#' The common `sfamixturecross` base class identifies a finite frontier mixture;
#' it does not impose shared coefficients.
#' See \code{\link{sfamixturecross}} for the structured ZISF, MISF, CNSF and
#' GZISF variants and the common class hierarchy.
#'
#' Every class coefficient is free even when design formulas or distributions
#' coincide.
#' Parameters are ordered by class, following the sfacross order within each
#' block, then membership coefficients for classes 1 through K-1.
#' Each equation is evaluated on a common complete sample.
#' Retained zero-weight rows have zero score and criterion contribution;
#' their fitted posterior is `NA`.
#' New-data predictions evaluate supplied observations with unit prediction
#' weights.
#'
#' Ten is an implementation cap, not a recommendation for the number of classes.
#' Mixture likelihoods can have local optima, weak identification, redundant
#' components, and variance collapse;
#' an unrestricted likelihood can be unbounded.
#' Compare multiple starts, class sizes, curvature, and integration resolutions.
#' A finite optimizer result or small gradient does not establish a global
#' maximum.
#' The shape limits restrict numerical evaluation;
#' they are not prior distributions or substantive parameter constraints.
#' Gamma/Nakagami use the supplied bounds, Weibull uses `log(c(.05, 50))`, and
#' other scalar log shapes use `c(-20, 20)` (strict interior).
#' Class labels follow the requested distribution order and are not sorted
#' after fitting.
#'
#' This is a cross-sectional or pooled observation-level mixture.
#' Repeated individuals do not share a persistent latent class.
#' Tests of the number of classes do not generally have the usual chi-squared
#' reference distribution.
#' Arbitrary observation weights do not automatically provide the usual
#' sampling interpretation for ICs or Wald inference.
#' Small effective class sizes or singular or indefinite covariance matrices
#' can indicate weak identification.
#' Class membership is estimated jointly, without assigning observations to
#' classes before fitting.
#'
#' @section Automatic Gaussian orders in mixtures:
#' Initial orders are selected for each enabled Gaussian class at its component
#' start.
#' All mixture starts then use the same fixed class orders.
#' After selecting a run, final checks refine one component rule at a time and
#' compare the weighted joint mixture log likelihood, each observation's joint
#' contribution, and the full AD score, including membership coefficients.
#' Accepted upgrades trigger a warm refit of the complete optimizer sequence;
#' all enabled classes are checked again at the new estimates.
#' Each class has its own `max_refits` allowance, and no class order changes
#' inside an optimizer stage.
#' Only the selected run is refined;
#' other starts are not rerun at finer orders.
#' `startDiagnostics$initial_logLik` retains the common-order search results,
#' and `order_refined` identifies the refined run.
#' This refinement does not establish that the selected mixture maximum is
#' global.
#' Class-specific comparison histories and statuses are in `intInfo`.
#'
#' @section Progress and initialization:
#' Stage/status messages identify preliminary component fits, mixture starts,
#' optimizer stages, and automatic quadrature refits where applicable.
#' A status message describes the optimizer's stopping rule, not the KKT
#' outcome.
#' Warnings arising while constructing starting values are captured as
#' `initialization$notes` when finite usable starts are obtained.
#' Starting-value moment calculations are stored in `initialization$moments`,
#' or by class in `initialization$classes` for mixtures.
#' The starting vector is stored in `startVal`.
#' If an automatic mixture initializer fails but a valid fallback is available,
#' the fallback and its reason are recorded.
#' Detailed notes are printed only when `printInfo = TRUE` and remain visible
#' in `summary()`.
#' Opposite-sign OLS residual skewness is a stored diagnostic note.
#' Invalid starts and failed required initialization remain errors.
#' Warnings from the actual optimization and final numerical checks are not
#' suppressed by this starting-value policy.
#' For mixture preliminary fits, warnings are recorded with their
#' initialization notes;
#' main-fit warnings retain their existing behavior.
#' Supplying complete mixture starts skips automatic initialization.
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
#' @return An object with classes `c("sfalcmcross", "sfamixturecross")`,
#' `lcmVersion = 2`, class metadata and offsets, fitted-scale `mlParam`,
#' `gradient`, `gradL_OBS`, observed `hessianAD`, covariance, `prior`,
#' `posterior`, MAP classes, multiple-start diagnostics, integration
#' information per class, and class-specific fitted/residual columns.
#' The fitted object does not retain the native automatic-differentiation
#' objects.
#' Legacy half-normal objects retain compatible post-estimation routes;
#' sandwich inference requires a stored observed-Hessian covariance or a refit.
# @author K Hervé Dakpo
#' @seealso \code{\link{sfacross}}, \code{\link{predict.sfalcmcross}},
#' \code{\link{efficiencies}}, \code{\link{marginal}}, \code{\link{summary}}
#'
#' @references Aigner, D., Lovell, C. A. K., and P. Schmidt. 1977.
#' Formulation and estimation of stochastic frontier production function models.
#' \emph{Journal of Econometrics}, \bold{6}(1), 21--37.
#'
#' Caudill, S. B., and J. M. Ford. 1993.
#' Biases in frontier estimation due to heteroscedasticity.
#' \emph{Economics Letters}, \bold{41}(1), 17--20.
#'
#' Caudill, S. B., Ford, J. M., and D. M. Gropper. 1995.
#' Frontier estimation and firm-specific inefficiency measures in the presence
#' of heteroscedasticity.
#' \emph{Journal of Business & Economic Statistics}, \bold{13}(1), 105--111.
#'
#' Griffin, J.E., and M.F.J. Steel. 2008. Flexible mixture modelling of
#' stochastic frontiers. \emph{Journal of Productivity Analysis}
#'  \bold{29}:33–50.
#'
#' Hadri, K. 1999. Estimation of a doubly heteroscedastic stochastic frontier
#' cost function. \emph{Journal of Business & Economic Statistics},
#' \bold{17}(3), 359--363.
#'
#' Kumbhakar, S. C., Ghosh, S., and McGuckin, J. T. 1991.
#' A generalized production frontier approach for estimating determinants of
#' inefficiency in U.S. dairy farms. \emph{Journal of Business & Economic
#' Statistics}, \bold{9}(3), 279--286.
#'
#' Meeusen, W., and J. Vandenbroeck. 1977. Efficiency estimation from
#' Cobb-Douglas production functions with composed error.
#' \emph{International Economic Review}, \bold{18}(2), 435--445.
#'
#' Orea, L., and S.C. Kumbhakar. 2004. Efficiency measurement using a latent
#' class stochastic frontier model. \emph{Empirical Economics},
#' \bold{29}, 169--183.
#'
#' Parmeter, C.F., and S.C. Kumbhakar. 2014.
#' Efficiency analysis: A primer on recent advances.
#' \emph{Foundations and Trends in Econometrics}, \bold{7}, 191--385.
#'
#' Reifschneider, D., and R. Stevenson. 1991.
#' Systematic departures from the frontier: A framework for the analysis of
#' firm inefficiency. \emph{International Economic Review},
#' \bold{32}(3), 715--723.
#'
#' @keywords models optimize cross-section latent-class likelihood
#' @section Integration arguments:
#' New calls use `intRule`, `Nodes`, `deAdaptive` and the explicit simulation
#' arguments, with shared or component-specific values where documented.
#' Integration lists are built internally.
#' Legacy `intControl` is accepted through `...` with a deprecation warning,
#' including supplied rules and Gaussian order-selection controls.
#' It is retained for compatibility rather than advertised as a new interface.
#'
#' @examples
#'
#' \dontrun{
#' fit <- sfalcmcross(y ~ x, data = df,
#'   udist = c("hnormal", "gamma", "lognormal"), thet = ~ region,
#'   muhet = ~ size, uhet = ~ size, nStarts = 5)
#' predict(fit, type = "posterior")
#' efficiencies(fit)
#' marginal(fit, type = "conditional", combine = "posterior")
#' }
#'
#' @export
sfalcmcross <- function(
  formula,
  uhet,
  vhet,
  thet,
  logDepVar = TRUE,
  data,
  subset,
  weights,
  wscale = TRUE,
  S = 1L,
  udist = "hnormal",
  start = NULL,
  whichStart = 2L,
  initAlg = "nm",
  initIter = 100,
  lcmClasses = 2L,
  method = "bfgs",
  hessianType = 1L,
  itermax = 2000L,
  printInfo = FALSE,
  muhet = ~1,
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
  startJitter = 0.15,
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
    print_supplied = !missing(printInfo),
    lcm = TRUE
  )

  .legacyIntegration <- get(
    ".legacyIntegration",
    environment(),
    inherits = FALSE
  )
  .sfa_lcm_dispatch(match.call(), parent.frame(), control, .legacyIntegration)
}

# print for sfalcmcross ----------
#' @rdname sfalcmcross
#' @encoding UTF-8
#' @export
print.sfalcmcross <- function(x, ...) print.sfamixturecross(x, ...)

# Bread for Sandwich Estimator ----------
#' @rdname sfalcmcross
#' @encoding UTF-8
#' @export
bread.sfalcmcross <- function(x, ...) {
  if (!identical(x$lcmVersion, 2L)) {
    return(.sfa_lcm_legacy_bread(x, ...))
  }
  bread.sfamixturecross(x, ...)
}

# Gradients Evaluated at each Observation ----------
#' @rdname sfalcmcross
#' @encoding UTF-8
#' @export
estfun.sfalcmcross <- function(x, ...) estfun.sfamixturecross(x, ...)
