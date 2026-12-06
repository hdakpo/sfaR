################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Model: Sample selection and endogenous switching frontiers
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Sample-selection and endogenous-switching stochastic frontiers
#'
#' @description
#' Estimate a probit selection equation followed by one selection-adjusted
#' frontier or two frontiers for observed switching regimes.
#' The default covariance propagates first-stage uncertainty using a
#' Murphy-Topel stacked estimating-equation sandwich.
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
#'   In fixed mode, a final check uses a finer grid with a wider window.
#'   That check never replaces the fitted grid or refits the model.
#'   Automatic mode retains the existing grid refinement and refitting checks.
#'   Failure is reported in `intInfo$accuracy` and produces a warning.
#'   The option is ignored when the resolved integration rule is not DE.
#'   Switching permits one value per regime in regime-1, regime-0 order.
#'   Its fixed DE mode skips initial adaptation and retains the final
#'   likelihood, score and prior-mass comparison.
#' @param selectionF Binary selection formula.
#'   The second factor level denotes selection;
#'   numeric 0/1 responses retain their usual meaning.
#' @param frontierF Frontier formula;
#'   for switching, a shared formula or a list of two formulas in regime-1,
#'   regime-0 order.
#'   Responses are used as written.
#' @param uhet,vhet One-sided formulas for the log squared inefficiency scale
#'   and log noise variance.
#'   For lognormal inefficiency, the squared inefficiency scale is
#'   \eqn{\operatorname{Var}(\log U_i)}.
#' @param muhet Location formula for truncated-normal, folded-normal and
#'   lognormal inefficiency.
#'   The default is an intercept.
#' @param modelType `"greene10"` for sample selection or `"lai15"` for two
#'   observed regimes.
#'   Selection is associated with symmetric frontier noise, while inefficiency
#'   is independent of both Gaussian disturbances conditional on regressors.
#' @param logDepVar Whether multiplicative efficiency quantities are meaningful.
#'   This flag does not transform the response.
#'   The default is `TRUE`.
#' @param data A nonempty data frame.
#'   Outcomes and frontier predictors may be missing for nonselected rows;
#'   selected equations must be complete.
#' @param subset,weights Optional subset and nonnegative case weights,
#'   evaluated in data.
#'   Both selection groups require positive-weight observations.
#' @param wscale Normalize weights to sum to positive-weight retained rows,
#'   default `TRUE`.
#'   The count includes both selection groups;
#'   switching uses one common normalization for both regimes.
#'   Zero-weight rows do not change the normalization.
#' @param S Production/profit orientation `1` or cost orientation `-1`.
#' @param udist Any of the nineteen distribution names accepted by
#'   \code{\link{sfacross}}.
#'   Switching accepts a shared name or two names in regime-1, regime-0 order.
#'   `uhet`, `vhet` and `muhet` may likewise be shared formulas or two-formula
#'   lists;
#'   `intRule`, `Nodes` and `deAdaptive` may be shared or specified by regime.
#' @param start Optional second-stage coefficients in frontier, location,
#'   inefficiency scale, noise variance, log shapes, Fisher correlation order.
#'   The last coefficient is `atanh_rho`, not the natural correlation.
#'   Named starts must supply every unique fitted coefficient name.
#' @param method,itermax Second-stage optimizer and iteration limit.
#'   Shared sfacross optimizer adapters are used;
#'   the first-stage probit uses BFGS.
#' @param optimSequence Optional sequence of second-stage optimizer settings,
#'   as in \code{\link{sfacross}}.
#' @param intRule One of `"auto"`, `"csn"`, `"gl"`, `"gh"`, `"gj"`, `"de"`, or
#'   `"sl"`, subject to the family-specific choices below.
#' @param Nodes Initial Gaussian order, default 64.
#'   For half-normal and truncated-normal, `"gh"` is an alias for the
#'   equivalent positive-node Hermite construction using 2*`Nodes` full-line
#'   nodes and is stored as GL.
#'   With `deAdaptive = FALSE`, this also sets the fixed DE base-grid count.
#'   The resolved settings are stored in the fitted object for reproducibility.
#' @param Nsim,simType Number and type of prior simulation draws.
#'   Types match `sfacross()`: `"random"`, `"uniform"`, `"antithetic"`,
#'   `"mlhs"`, `"halton"`, `"ghalton"`, `"sobol"` and `"sobol_shift"`.
#'   `"random"` and `"uniform"` are aliases.
#'   Selection simulation uses two-dimensional draws, which differ from the
#'   one-dimensional draws used for ordinary frontier likelihoods.
#' @param seed,prime,burn,leap,antithetics Reproducible simulation settings.
#'   Antithetic simulation requires an even `Nsim`.
#'   As in `sfacross()`, `antithetics = TRUE` is accepted only with
#'   `simType = "uniform"` or `"antithetic"`.
#'   `simType = "antithetic"` enables pairing even when the flag is `FALSE`.
#'   burn and leap affect QMC sequences only;
#'   their first index is burn+1.
#'   Halton leap+1 must be coprime to both coordinate prime bases.
#'   Sobol draw counts should preferably be powers of two.
#'   The two-dimensional construction also handles the required convolution and
#'   mixture representations.
#'   The caller's RNG state is preserved.
#' @param printInfo Enable iteration traces and detailed initialization notes.
#'   Brief stage/status messages are emitted regardless;
#'   `suppressMessages()` silences them.
#' @param x A fitted selection model.
#' @param ... Named legacy numerical arguments, accepted during migration.
#'   New calls should use `control`.
#'   Conflicting duplicate settings and unused arguments are rejected.
#' @details
#' Write \eqn{D_i=\mathbf{1}(\mathbf z_i'\boldsymbol\gamma+W_i>0)} and
#' \eqn{Y_i=\mathbf x_i'\boldsymbol\beta+V_i-SU_i}.
#' Conditional on the regressors, \eqn{(W_i,V_i/\sigma_{v,i})} is jointly
#' standard normal with correlation \eqn{\rho}, and inefficiency \eqn{U_i} is
#' independent of both Gaussian disturbances.
#' The selected-outcome likelihood contribution is
#' \deqn{g_i=\int_0^\infty f_{U_i}(u)\sigma_{v,i}^{-1}
#' \phi((e_i+Su)/\sigma_{v,i})
#' \Phi((\mathbf z_i'\boldsymbol\gamma+\rho(e_i+Su)/\sigma_{v,i})/
#' \sqrt{1-\rho^2})\,du.}
#' Here \eqn{e_i=y_i-\mathbf x_i'\boldsymbol\beta} is the disturbance evaluated
#' at the candidate frontier coefficients.
#' The first stage estimates \eqn{\boldsymbol\gamma} from all retained
#' selection observations.
#' The second stage maximizes \eqn{\sum_{i:D_i=1} w_i\log g_i}, holding
#' \eqn{\boldsymbol\gamma} fixed.
#' This differs from the selected conditional log likelihood by a constant in
#' second-stage coefficients.
#' `mlLoglik`, `logLik()` and `ic()` describe this second-stage criterion, not
#' a full-information ML fit.
#' `jointLoglik` additionally includes nonselected selection probabilities,
#' evaluated at the two-step estimates;
#' it is not a maximized joint likelihood.
#'
#' `modelType = "lai15"` labels the two-regime specification associated with
#' Lai (2015), extended here to the supported inefficiency families.
#' Estimation remains the two-step procedure described above, rather than
#' full-information joint ML.
#' Switching fits share one probit and fit both observed frontier regimes.
#' For regime 0, the likelihood uses \eqn{-\eta_i} and \eqn{-\rho_0}, where
#' \eqn{\eta_i=\mathbf z_i'\boldsymbol\gamma}.
#' Reported correlations always refer to the original selection disturbance
#' \eqn{W_i}.
#' The two-step covariance includes cross-regime dependence induced by the
#' shared probit.
#' The correlation between the two counterfactual frontier noises is not
#' identified and is not estimated.
#' Set `modelType = "lai15"` to use this form through the same interface.
#' The probit is estimated once on the common retained sample;
#' unused counterfactual regressors may be missing.
#' Each regime may use any of the nineteen families independently.
#' Starting correlations for both switching regimes refer to the original
#' selection disturbance \eqn{W_i}.
#' Stored `componentFits[[2]]` uses the complementary event internally, so its
#' probit and correlation signs are reversed.
#' Reported coefficients, `rho` and covariance use the original convention.
#'
#' For switching, `predict(type = "frontier", regime = "observed")` returns
#' each row's actual structural frontier.
#' Use `regime = "1"` or `"0"` to evaluate a specified frontier for every row,
#' or `regime = "both"` to obtain a two-column matrix.
#' `type = "response"` returns means conditional on the requested selection
#' event, including the correlated-noise adjustment and prior mean inefficiency.
#' These predictions do not require the observed frontier outcome.
#' `type = "efficiency"` delegates to `efficiencies()`, conditioning on the
#' actual regime and outcome.
#' The methods accept both `newdata` and `newData` and preserve row labels.
#' See \code{\link{predict.sfaselectioncross}} for the available prediction
#' targets.
#' `marginal()` reports prior-moment effects with regime column suffixes.
#' Counterfactual inefficiency and treatment-effect estimators are not supplied.
#' Credible selection exclusions can strengthen identification;
#' numerical accuracy and convergence checks cannot establish identification.
#'
#' For switching, `logLik()` sums both observed-regime joint contributions,
#' evaluated at the shared first-stage estimate.
#' This remains a plug-in second-stage criterion.
#' Its information criteria count both frontiers' parameters and exclude the
#' common probit coefficients.
#'
#' The correlation is parameterized as \eqn{\rho=\tanh(a)}, with unconstrained
#' coefficient `atanh_rho` representing \eqn{a}.
#' Shape parameters and variance links retain sfacross conventions.
#' The CSN representation uses mnorm bivariate probabilities and probability
#' gradients, explicit second-derivative identities, and complete analytical
#' parameter chain rules.
#' It supports both half-normal and truncated-normal inefficiency.
#' TMB supplies gradients, Hessians and observation scores for the numerical
#' routes.
#'
#' Integration choices and defaults are:
#' \tabular{lll}{ Family \tab Default \tab Alternatives\cr
#' Half-normal, truncated-normal \tab csn \tab gl, gh, de, sl\cr
#' Folded-normal, exponential, Rayleigh, Gamma \tab gl \tab de, sl\cr
#' Weighted exponential, Lindley, truncated skewed Laplace, generalized
#' exponential \tab gl \tab de, sl\cr
#' Weibull, generalized gamma, inverse Gaussian \tab de \tab gl, sl\cr
#' Nakagami \tab gl \tab de, sl\cr Lognormal \tab de \tab gh, sl\cr
#' Birnbaum-Saunders \tab sl \tab de, gh\cr
#' Beta-exponential, uniform \tab gj \tab de, sl\cr
#' GB2 \tab de \tab gj, sl} GL and GJ rules include the appropriate
#' shape-dependent node derivatives.
#' The additional selection factor prevents direct reuse of the ordinary Gamma/
#' Nakagami PCF convolution.
#' A prior-mass check alone does not verify likelihood or score accuracy.
#' Numerical checks help assess accuracy but do not provide rigorous error
#' bounds.
#'
#' Covariance always uses observed stage curvature and the Murphy-Topel stacked
#' sandwich.
#' The integration backend supplies analytical derivatives (CSN) or automatic
#' derivatives (TMB);
#' there is no separate covariance-selector argument.
#'
#' Covariance uses the stacked scores
#' \eqn{\boldsymbol\psi_i=(s_{1i}',s_{2i}')'}, where \eqn{s_{2i}=0} for
#'  nonselected rows, and the full sensitivity
#' \eqn{A=-\sum_i\partial\boldsymbol\psi_i/\partial(\boldsymbol\gamma',
#' \boldsymbol\theta')}.
#' The covariance is
#' \eqn{A^{-1}(\sum_i\boldsymbol\psi_i\boldsymbol\psi_i')A^{-T}};
#' the frontier block is stored as `invHessian` for compatibility.
#' It includes cross-stage sensitivity and same-observation score covariance,
#' and is asymptotically Murphy-Topel under the usual regularity conditions.
#' It is not the inverse second-stage OPG.
#' Case weights multiply scores before their outer products.
#' Arbitrary case weights do not acquire a survey or frequency-weight
#' interpretation.
#' `bread()` and `estfun()` use effective two-step scores, so sandwich/cluster
#' calculations propagate the first-stage contribution on all retained rows.
#' `bread()` returns the inverse second-stage information multiplied by the
#' retained sample size, while `estfun()` returns the effective two-step scores.
#' Their combination reproduces the corrected covariance;
#' bread is not itself the Murphy-Topel covariance matrix.
#' Both methods retain the full selection sample.
#' Refit objects that predate the current two-step inference format.
#'
#' `efficiencies()` conditions on both the frontier disturbance and selection,
#' returning `NA` on nonselected rows in single-frontier selection models.
#' Switching efficiencies combine the two observed regimes.
#' Summary moments describe the prior inefficiency law on positive-weight
#' selected rows, before conditioning on selection or the outcome.
#' `marginal()` reports effects on these prior moments.
#'
#' @section Post-estimation compatibility:
#' Fitted objects store the component specifications and integration settings
#' needed for efficiencies, predictions and marginal effects.
#' Refit older objects before using these post-estimation methods.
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
#' @return An object of class `sfaselectioncross` with `selectionVersion = 2`,
#' stage estimates, convergence diagnostics, fitted integration data, accuracy
#' checks, Murphy-Topel covariance and corrected influence scores.
#' `rho` stores the natural correlation;
#' `mlParam` contains its Fisher transform.
#' Switching fits also inherit from sfaswitchingcross as a model-class marker
#' and store the internal regime fits in `componentFits`;
#' the fitting interface is `sfaselectioncross()` for both modes.
#' The stored `hessianType` field is the descriptive label
#' `"Murphy-Topel (stacked sandwich)"`;
#' it describes the covariance calculation and is not a fitting argument.
#'
# @author K Hervé Dakpo
#' @references Caudill, S. B., and Ford, J. M. 1993.
#' Biases in frontier estimation due to heteroscedasticity.
#' \emph{Economics Letters}, \bold{41} (1), 17--20.
#'
#' Caudill, S. B., Ford, J. M., and Gropper, D. M. 1995.
#' Frontier estimation and firm-specific inefficiency measures in the presence
#' of heteroscedasticity. \emph{Journal of Business & Economic Statistics},
#' \bold{13}(1), 105--111.
#'
#' Coelli, T. 1995. Estimators and hypothesis tests for a stochastic frontier
#' function - a Monte-Carlo analysis. \emph{Journal of Productivity Analysis},
#' \bold{6}:247--268.
#'
#' D'Agostino, R., and E.S. Pearson. 1973. Tests for departure from normality.
#' Empirical results for the distributions of \eqn{b_2} and \eqn{\sqrt{b_1}}.
#' \emph{Biometrika}, \bold{60}:613--622.
#'
#' Dakpo, K. H., Latruffe, L., Desjeux, Y., Jeanneaux, P., 2022.
#' Modeling heterogeneous technologies in the presence of sample selection: The
#' case of dairy farms and the adoption of agri-environmental schemes in France.
#' \emph{Agricultural Economics}, \bold{53}(3), 422-438.
#'
#' Greene, W., 2010. A stochastic frontier model with correction for sample
#' selection. \emph{Journal of Productivity Analysis}. \bold{34}, 15--24.
#'
#' Hadri, K. 1999. Estimation of a doubly heteroscedastic stochastic frontier
#' cost function. \emph{Journal of Business & Economic Statistics}, \bold{17}
#' (3), 359--363.
#'
#' Heckman, J., 1976. Discrete, qualitative and limited dependent variables.
#' \emph{Ann Econ Soc Meas.} \bold{4}, 475--492.
#'
#' Heckman, J., 1979. Sample Selection Bias as a Specification Error.
#' \emph{Econometrica}. \bold{47}, 153--161.
#'
#' Lai, H.-P. (2015). Maximum likelihood estimation of the stochastic frontier
#' model with endogenous switching or sample selection.
#' \emph{Journal of Productivity Analysis}, \bold{43}, 105--117.
#'
#' Murphy, K. M. and Topel, R. H. (1985).
#' Estimation and inference in two-step econometric models.
#' \emph{Journal of Business & Economic Statistics}, \bold{3}, 370--379.
#'
#' Reifschneider, D., and Stevenson, R. 1991.
#' Systematic departures from the frontier: A framework for the analysis of
#' firm inefficiency. \emph{International Economic Review}, \bold{32}(3),
#' 715--723.
#'
#' @keywords models optimize cross-section likelihood
#' @examples
#'
#' \dontrun{
#'
#' # Simulated example
#'
#' N <- 2000  # sample size
#' set.seed(12345)
#' z1 <- rnorm(N)
#' z2 <- rnorm(N)
#' v1 <- rnorm(N)
#' v2 <- rnorm(N)
#' e1 <- v1
#' e2 <- 0.7071 * (v1 + v2)
#' ds <- z1 + z2 + e1
#' d <- ifelse(ds > 0, 1, 0)
#' u <- abs(rnorm(N))
#' x1 <- rnorm(N)
#' x2 <- rnorm(N)
#' y <- x1 + x2 + e2 - u
#' data <- cbind(y = y, x1 = x1, x2 = x2, z1 = z1, z2 = z2, d = d)
#'
#' #' ## Estimation using Gaussian quadrature
#'
#' selecRes1 <- sfaselectioncross(selectionF = d ~ z1 + z2,
#' frontierF = y ~ x1 + x2,
#' modelType = 'greene10', method = 'bfgs', intRule = 'gl',
#' logDepVar = TRUE, data = as.data.frame(data),
#' S = 1L, udist = 'hnormal',
#' simType = 'halton', Nsim = 300, prime = 2L, burn = 10, antithetics = FALSE,
#' seed = 12345, itermax = 2000, printInfo = FALSE)
#'
#' summary(selecRes1)
#'
#' # Estimation using maximum simulated likelihood
#'
#' selecRes2 <- sfaselectioncross(selectionF = d ~ z1 + z2,
#' frontierF = y ~ x1 + x2,
#' modelType = 'greene10', method = 'bfgs', intRule = 'sl',
#' logDepVar = TRUE, data = as.data.frame(data),
#' S = 1L, udist = 'hnormal',
#' simType = 'halton', Nsim = 300, prime = 2L, burn = 10, antithetics = FALSE,
#' seed = 12345, itermax = 2000, printInfo = FALSE)
#'
#' summary(selecRes2)
#'
#' selected <- sfaselectioncross(d ~ z, y ~ x, data = dat,
#'                              modelType = "greene10", udist = "gamma")
#' switching <- sfaselectioncross(d ~ z, list(y ~ x1, y ~ x0), data = dat,
#'                               modelType = "lai15",
#'                               udist = c("hnormal", "gamma"))
#' summary(switching)
#' predict(switching, type = "frontier", regime = "0")
#' efficiencies(switching)
#'
#' }
#'
#' @export
sfaselectioncross <- function(
  selectionF,
  frontierF,
  uhet = ~1,
  vhet = ~1,
  modelType = "greene10",
  logDepVar = TRUE,
  data,
  subset,
  weights,
  wscale = TRUE,
  S = 1L,
  udist = "hnormal",
  start = NULL,
  method = "bfgs",
  simType = "halton",
  Nsim = 256L,
  prime = 2L,
  burn = 10L,
  antithetics = FALSE,
  seed = 12345L,
  itermax = 2000L,
  printInfo = FALSE,
  muhet = ~1,
  intRule = "auto",
  Nodes = 64L,
  leap = 0L,
  optimSequence = NULL,
  deAdaptive = TRUE,
  control = list(),
  ...
) {
  .sfa_control_bind(
    control,
    list(...),
    environment(),
    "selection",
    print_supplied = !missing(printInfo)
  )

  cl <- match.call()
  caller <- parent.frame()
  kind <- .sfa_choice(
    tolower(modelType),
    c("greene10", "lai15"),
    "modelType"
  )
  formal_names <- setdiff(
    names(formals(sfaselectioncross)),
    c("subset", "weights", "...")
  )
  values <- mget(formal_names, envir = environment(), inherits = FALSE)
  values[names(control)] <- control
  out <- if (kind == "lai15") {
    .sfa_switch_fit(values, cl, caller)
  } else {
    .sfa_selection_fit(values, cl, caller)
  }
  out$control <- out$optimizerControl <- control
  out$refitSpec <- .sfa_refit_record("sfaselectioncross", environment())
  out
}

# print for sfaselectioncross ----------
#' @rdname sfaselectioncross
#' @encoding UTF-8
#' @export
print.sfaselectioncross <- function(x, ...) .sfa_report_print_fit(x)

# Bread for Sandwich Estimator ----------
#' @rdname sfaselectioncross
#' @encoding UTF-8
#' @export
bread.sfaselectioncross <- function(x, ...) {
  .sfa_sel_require_inference(x)
  x$conditionalInvHessian * nrow(x$dataTable)
}

# Gradients Evaluated at each Observation ----------
#' @rdname sfaselectioncross
#' @encoding UTF-8
#' @export
estfun.sfaselectioncross <- function(x, ...) {
  .sfa_sel_require_inference(x)
  x$inferenceScores
}
