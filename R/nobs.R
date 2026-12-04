################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Extract number of observations used for optimization
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Count likelihood observations
#'
#' Count the positive-weight observations that contribute to the fitted
#' likelihood.
#' This can differ from the number of rows in the retained model frame, which
#' may also contain zero-weight rows or nonselected observations.
#'
#' @name nobs
#' @encoding UTF-8
#'
#' @param object A fitted stochastic frontier or its summary.
#'   For `sfaendocross` and `sfametacross`, supply the fitted object rather
#'   than its compact summary list.
#' @param ... Additional arguments reserved for method extensions.
#'
#' @details
#' For endogenous models the count is the common positive-weight estimation
#' sample.
#' For metafrontiers it is the pooled positive-weight group sample, counted
#' once.
#' Retained zero-weight rows remain available for aligned predictions and
#' scores but are excluded from this likelihood count.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested latent-class fits share the
#' `sfamixturecross` base class.
#' The shared methods use this base class;
#' `sfalcmcross` methods forward to them for compatibility.
#'
#'
#' For a selection model only selected frontier observations count;
#' first-stage probit observations are not added to the second-stage sample.
#' Zero-weight retained rows do not count.
#' `object$Nobs` retains its original fitted-object meaning;
#' fitted and residual output can therefore have more rows than `nobs(object)`.
#'
#' @return An integer used consistently by `logLik()`, `BIC()`, and `ic()`.
#'
# @author K Hervé Dakpo
#'
#' @keywords attribute
#' @examples
#'
#' \dontrun{
#' # Using data on fossil fuel fired steam electric power generation plants in
#' # the U.S.
#' ## Translog (cost function) half normal with heteroscedasticity
#' tl_u_h <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'hnormal', uhet = ~ regu, data = utility, S = -1, method = 'bfgs')
#' nobs(tl_u_h)
#' }
#'
#' @aliases nobs.sfacross
#' @export
# Extract number of observations for sfacross ----------
nobs.sfacross <- function(object, ...) length(.sfa_report_rows(object))

# Extract number of observations for sfalcmcross ----------
#' @rdname nobs
#' @encoding UTF-8
#' @aliases nobs.sfalcmcross
#' @export
nobs.sfalcmcross <- function(object, ...) {
  nobs.sfamixturecross(object = object, ...)
}

# Shared mixture method ----------
#' @rdname nobs
#' @export
nobs.sfamixturecross <- function(object, ...) length(.sfa_report_rows(object))

# Extract number of observations for sfaselectioncross ----------
#' @rdname nobs
#' @encoding UTF-8
#' @aliases nobs.sfaselectioncross
#' @export
nobs.sfaselectioncross <- function(object, ...) length(.sfa_report_rows(object))

# Extract number of observations for sfaendocross ----------
#' @rdname nobs
#' @encoding UTF-8
#' @aliases nobs.sfaendocross
#' @export
nobs.sfaendocross <- function(object, ...) {
  .sfa_endo_unused(...)
  .sfa_endo_require(object)
  sum(object$weights > 0)
}

# Extract number of observations for sfametacross ----------
#' @rdname nobs
#' @encoding UTF-8
#' @aliases nobs.sfametacross
#' @export
nobs.sfametacross <- function(object, ...) {
  .sfa_meta_require_current(object)
  .sfa_meta_unused(...)
  sum(vapply(object$groups, stats::nobs, numeric(1)))
}
