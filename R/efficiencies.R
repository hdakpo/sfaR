################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Efficiency/Inefficiency estimation
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Conditional inefficiency and efficiency estimates
#'
#' Evaluate a fitted single-frontier, mixture, selection, endogenous-frontier
#' or known-group metafrontier model at its estimation data or at supplied
#' observations.
#' Switching fits inherit these methods and use the observed regime.
#'
#' @name efficiencies
#' @encoding UTF-8
#'
#' @param object A fitted stochastic-frontier object.
#' @param level Scalar interval probability strictly between zero and one.
#'   Used when the calculation provides conditional quantiles.
#' @param newData Optional nonempty data frame.
#'   Conditional quantities require the observed response and all regressors in
#'   the fitted frontier and inefficiency/noise equations.
#'   Row order is retained.
#'   For selection models, include the selection indicator and selection
#'   regressors;
#'   frontier responses may be missing for nonselected rows.
#'   Switching data require the response and regressors for each unit's actual
#'   regime.
#' @param details For current flat mixture fits, return class-specific tables,
#'   a combined posterior table, and membership probabilities.
#'   Default `FALSE` returns a flat data frame with combined and class-specific
#'   fields.
#'   Mixture quantile bounds and global mixture modes are not obtained by
#'   averaging component bounds/modes.
#'   In the bootstrap method, include the stored bootstrap draws and controls
#'   where supported.
#' @param metaControl Named list of Amsler simulation/dependence overrides for
#'   metafrontier evaluation.
#'   The default empty list reuses the fitted settings.
#'   Overrides affect evaluation only;
#'   group coefficients are held fixed.
#' @param ... Additional arguments reserved for method extensions.
#' @details
#' Endogenous fits condition on observed regressors and instruments using the
#' corrected residual and conditional innovation variance.
#' Their predictive bounds concern latent inefficiency, not parameter
#' uncertainty.
#' Metafrontiers report group, gap and meta quantities separately.
#' Huang's `meta_teBC_product` is the product of two stage-specific
#' expectations, not a joint conditional expectation;
#' see \code{\link{sfametacross}}.
#' Amsler uses seeded simulation;
#' its Monte Carlo errors are numerical errors, distinct from coefficient
#' uncertainty.
#'
#' Nested technology/status fits use joint branch posterior probabilities.
#' Their detailed output separates combined expectations, status-averaged
#' technology expectations and continuous-branch intervals and modes.
#' Technology and conditional-status probabilities are also returned.
#' The zero branches contribute zero inefficiency and unit multiplicative
#' efficiency, as described in \code{\link{sfanlccross}}.
#'
#' Selection and switching calculations require fits created by the current
#' \code{\link{sfaselectioncross}} interface.
#' Refit older objects before using these methods.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested technology/status fits share the
#' `sfamixturecross` base class.
#' These models use the same post-estimation methods.
#' Efficiency calculations use each component's distribution and its fitted
#' coefficient map, then combine conditional expectations with posterior
#' probabilities.
#' For ZISF and GZISF, `prob_zero` is the posterior probability of the
#' exact-zero inefficiency component.
#' Its class-specific inefficiency mean, mode and bounds are zero.
#'
#' For fixed parameter estimates, let
#' \eqn{\widehat e_i=y_i-\mathbf{x}_i'\widehat{\boldsymbol{\beta}}} and
#' \eqn{\mathcal{E}_i=V_i-SU_i}.
#' Reported quantities include the conditional mean
#' \eqn{\operatorname{E}[U_i\mid\mathcal{E}_i=\widehat e_i]} (`u`), its
#' exponential transform (`teJLMS`), the conditional mode `m` where available
#' (see Jondrow \emph{et al.} 1982), including its exponential `teMO = exp(-m)`
#'  and \eqn{\operatorname{E}[\exp(-U_i)\mid\mathcal{E}_i=\widehat e_i]}
#' (`teBC`, following Battese and Coelli, 1988).
#' The column `teBC_reciprocal` is the separate expectation
#' \eqn{\operatorname{E}[\exp(U_i)\mid\mathcal{E}_i=\widehat e_i]};
#' it is generally not the reciprocal of `teBC`.
#'
#' Bounds `uLB` and `uUB`, when supplied, are equal-tail intervals for the
#' latent observation-specific inefficiency conditional on the fitted
#' disturbance and parameters (see Horrace and Schmidt (1996), Hjalmarsson
#' \emph{et al.} (1996), or Bera and Sharma (1999)).
#' They are not confidence intervals for its conditional mean and do not
#' incorporate parameter-estimation uncertainty.
#' Efficiency bounds transform these endpoints, reversing their order for
#' decreasing transforms.
#' Available fields differ across distributions and rules.
#'
#' For an ordinary half-normal frontier without selection, with
#' observation-specific scales,
#' \deqn{\mu_{i*}=-S\widehat e_i\frac{\sigma_{u,i}^2}
#' {\sigma_{u,i}^2+\sigma_{v,i}^2},\qquad
#' \sigma_{i*}^2=\frac{\sigma_{u,i}^2\sigma_{v,i}^2}
#' {\sigma_{u,i}^2+\sigma_{v,i}^2}.}
#' The conditional distribution is a normal distribution with these location
#' and variance parameters truncated below zero.
#' Its mode is \eqn{\max(0,\mu_{i*})};
#' its conditional mean is generally different.
#'
#' When `logDepVar = FALSE`, backends report their additive-model normalized
#' inefficiency/efficiency measures instead of imposing a multiplicative
#' interpretation.
#' The flag never logs the supplied response.
#' Uniform inefficiency distinguishes `u1`, which respects the fitted finite
#' support, from `u2`, its infinite-upper-support approximation.
#'
#' The selection fits support all nineteen families and condition on both the
#' outcome and selection.
#' CSN fits use Gaussian tilting for exponential moments;
#' numerical fits reuse the fitted quadrature or prior draw settings.
# These selection methods do not currently return conditional quantile bounds.
#' Numerical families reuse `intRuleUsed` and `intInfo` from the fit, including
#' the simulation controls.
#' Conditional quantities use unit evaluation weights;
#' likelihood weights do not multiply an observation's efficiency.
#' `sfacross` objects preserve fitted factor levels, contrasts, and prediction
#' terms.
#'
#' Mixture fits report posterior-weighted conditional means for inefficiency
#' and BC efficiency, the JLMS transform of the combined inefficiency mean, and
#' separately labeled MAP-class predictions.
#' Combined multiplicative efficiencies are supplied only for logged models.
#' Native class intervals remain class-specific;
#' no averaged interval is reported.
#' Uniform classes use their finite-support u1/BC1 prediction.
#' Prediction from legacy LCM objects requires a refit;
#' their coefficients and stored covariance remain available through the
#' reporting methods.
#' Selection-model results are returned in the full input row order with `NA`
#' for nonselected observations in single-frontier selection models.
#' Switching results combine the observed regime-specific posterior moments;
#' they do not impute counterfactual inefficiency.
#' Their probit indices are aligned with the selected frontier rows and
#' recomputed for `newData`.
#'
#' @return A data frame with one row per requested observation.
#' Common fields include `u`, `m`, `teJLMS`, `teMO`, `teBC`, `teBC_reciprocal`,
#' and optional interval bounds.
#' Uniform models use `u1` and `u2`.
#' LCM results add class probabilities and class suffixes.
#' Exact columns follow the selected calculation.
#'
# @author K Hervé Dakpo

#' @seealso \code{\link{bootstrapSFA}}, \code{\link{sfabootstrap-methods}},
#' \code{\link{sfacross}}, \code{\link{marginal}}, \code{\link{sfalcmcross}},
#' \code{\link{sfaselectioncross}}
#'
#' @references Battese, G.E., and T.J. Coelli. 1988. Prediction of firm-level
#' technical efficiencies with a generalized frontier production function and
#' panel data. \emph{Journal of Econometrics}, \bold{38}:387--399.
#'
#' Bera, A.K., and S.C. Sharma. 1999. Estimating production uncertainty in
#' stochastic frontier production function models. \emph{Journal of
#' Productivity Analysis}, \bold{12}:187-210.
#'
#' Gonzalez-Farias, G., Dominguez-Molina, A., Gupta, A. K., 2004. Additive
#' properties of skew normal random vectors.
#' \emph{Journal of Statistical Planning and Inference}. \bold{126}: 521-534.
#'
#' Greene, W., 2010. A stochastic frontier model with correction
#' for sample selection. \emph{Journal of Productivity Analysis}.
#' \bold{34}, 15--24.
#'
#' Hjalmarsson, L., S.C. Kumbhakar, and A. Heshmati. 1996. DEA, DFA and SFA: A
#' comparison. \emph{Journal of Productivity Analysis}, \bold{7}:303-327.
#'
#' Horrace, W.C., and P. Schmidt. 1996. Confidence statements for efficiency
#' estimates from stochastic frontier models. \emph{Journal of Productivity
#' Analysis}, \bold{7}:257-282.
#'
#' Jondrow, J., C.A.K. Lovell, I.S. Materov, and P. Schmidt. 1982. On the
#' estimation of technical inefficiency in the stochastic frontier production
#' function model. \emph{Journal of Econometrics}, \bold{19}:233--238.
#'
#' Lai, H. P., 2015. Maximum likelihood estimation of the stochastic frontier
#' model with endogenous switching or sample selection.
#' \emph{Journal of Productivity Analysis}, \bold{43}: 105-117.
#'
#' Nguyen, N.B. 2010. Estimation of technical efficiency in stochastic frontier
#' analysis. PhD Dissertation, Bowling Green State University, August.
#'
#' @examples
#'
#' \dontrun{
#' # Using data on fossil fuel fired steam electric power generation plants in
#' # the U.S.
#' ## Translog SFA (cost function) truncated normal with scaling property
#' tl_u_ts <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) +
#' I(1/2 * (log(wk/wf))^2) + I(log(wl/wf) *
#' log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu, uhet = ~ regu, data = utility, S = -1,
#' scaling = TRUE, method = 'mla')
#' eff.tl_u_ts <- efficiencies(tl_u_ts)
#' head(eff.tl_u_ts)
#' summary(eff.tl_u_ts)
#' }
#'
#' @aliases efficiencies.sfacross
#' @export
#' @export efficiencies
# conditional efficiencies sfacross ----------
# conditional efficiencies sfacross ----------
efficiencies.sfacross <- function(object, level = 0.95, newData = NULL, ...) {
  level <- .sfa_level(level)
  spec <- .sfacross_family(object$udist, isTRUE(object$scaling))
  object <- .sfa_post_matrices(object, newData)
  value <- get(spec$eff, mode = "function")(object, level)
  .sfa_post_result(value, object$dataTable)
}

# conditional efficiencies sfalcmcross ----------
#' @rdname efficiencies
#' @encoding UTF-8
#' @aliases efficiencies.sfalcmcross
#' @export
efficiencies.sfalcmcross <- function(
  object,
  level = 0.95,
  newData = NULL,
  ...,
  details = FALSE
) {
  efficiencies.sfamixturecross(
    object = object,
    level = level,
    newData = newData,
    ...,
    details = details
  )
}

# Shared mixture method ----------
#' @rdname efficiencies
#' @export
efficiencies.sfamixturecross <- function(
  object,
  level = 0.95,
  newData = NULL,
  ...,
  details = FALSE
) {
  if (identical(object$mixtureKind, "nlc")) {
    return(.sfa_nlc_efficiencies(object, level, newData, details))
  }
  .sfa_mixture_require_current(object)
  .sfa_lcm_efficiencies(object, level, newData, details)
}

# conditional efficiencies sfaselectioncross ----------
#' @rdname efficiencies
#' @encoding UTF-8
#' @aliases efficiencies.sfaselectioncross
#' @export
efficiencies.sfaselectioncross <- function(
  object,
  level = 0.95,
  newData = NULL,
  ...
) {
  .sfa_sel_require_current(object)
  if (identical(object$switchingVersion, 2L)) {
    return(.sfa_switch_efficiency(object, newData, level))
  }
  .sfa_sel_efficiency(object, newData, level)
}

# conditional efficiencies sfaendocross ----------
#' @rdname efficiencies
#' @encoding UTF-8
#' @aliases efficiencies.sfaendocross
#' @export
efficiencies.sfaendocross <- function(
  object,
  level = .95,
  newData = NULL,
  ...
) {
  .sfa_endo_unused(...)
  .sfa_endo_efficiency(object, newData, level)
}

# conditional efficiencies sfametacross ----------
#' @rdname efficiencies
#' @encoding UTF-8
#' @aliases efficiencies.sfametacross
#' @export
efficiencies.sfametacross <- function(
  object,
  level = .95,
  newData = NULL,
  metaControl = list(),
  ...
) {
  .sfa_meta_unused(...)
  .sfa_meta_efficiency(object, newData, level, metaControl)
}

# conditional efficiencies sfabootstrap ----------
#' @rdname sfabootstrap-methods
#' @export
efficiencies.sfabootstrap <- function(
  object,
  ...,
  source = c("default", "bootstrap"),
  conf.level = .95,
  method = "percentile",
  details = FALSE
) {
  source <- match.arg(source)
  if (source == "default") {
    args <- list(...)
    if (details) {
      args$details <- TRUE
    }
    return(do.call(
      efficiencies,
      c(list(object = .sfa_boot_base(object)), args)
    ))
  }
  value <- .sfa_boot_table(
    object,
    "efficiencies",
    conf.level,
    list(...),
    method
  )
  if (details) {
    return(list(
      summary = value,
      draws = .sfa_boot_result(object, "efficiencies")$draws,
      diagnostics = object$bootstrap$diagnostics
    ))
  }
  value
}

# efficiencies.sfabiecross ----------
#' @rdname efficiencies
#' @inheritParams sfabiecross
#' @section Bounded inefficiency:
#' Bounded fits return posterior mean and variance, equal-tail intervals and,
#' for log frontiers, JLMS and BC measures with their support floor.
#' These latent intervals differ from bootstrap sampling intervals.
#' @export
efficiencies.sfabiecross <- function(
  object,
  level = 0.95,
  newData = NULL,
  details = FALSE,
  bound = NULL,
  ...
) {
  if (length(list(...))) {
    stop("Unused bounded efficiency arguments.", call. = FALSE)
  }
  level <- .sfa_level(level)
  .sfa_logical(details, "details")
  d <- .sfa_bie_prediction(object, newData, bound, TRUE)
  get <- function(kind) drop(.sfa_bie_local(d$states, object, kind = kind))
  B <- exp(d$states[, 5L])
  mean <- get(1L)
  lower <- .sfa_bie_quantile(d$states, object, (1 - level) / 2)
  upper <- .sfa_bie_quantile(d$states, object, (1 + level) / 2)
  out <- data.frame(
    u = mean,
    uVar = get(8L),
    uLB = lower,
    uUB = upper,
    bound = B,
    row.names = rownames(d$data)
  )
  if (object$logDepVar) {
    out$teJLMS <- exp(-mean)
    out$teBC <- get(3L)
    out$teBC_reciprocal <- get(5L)
    out$teLB <- exp(-upper)
    out$teUB <- exp(-lower)
    out$efficiency_floor <- exp(-B)
  }
  out[!d$active, ] <- NA_real_
  if (details) {
    return(list(
      efficiencies = out,
      level = level,
      grid = object$grid,
      accuracy = object$intInfo$accuracy,
      interval = "Posterior equal-tail interval from bounded integral inversion"
    ))
  }
  out
}
