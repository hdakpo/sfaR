################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Coefficients extraction
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Extract coefficients of stochastic frontier models
#'
#' @name coef
#' @encoding UTF-8
#'
#' @param object A fitted frontier or its summary.
#' @param block Coefficient block for an endogenous-frontier model: `"all"`,
#'   `"frontier"`, `"scale"`, `"noise"`, `"location"`, `"shape"`,
#'   `"correction"`, `"reduced"`, or `"covariance"`.
#'   In the scaling model, the location block includes \eqn{\tau} and the scale
#'   block includes \eqn{c_u}.
#'   Shape entries are unconstrained log shapes;
#'   exponentiate them to obtain the natural-scale shape parameters.
#'   The `"covariance"` block contains the free log-Cholesky parameters used to
#'   construct the reduced-form covariance matrix, rather than the matrix
#'   entries themselves.
#' @param extraPar Append nine scale combinations, default `FALSE`.
#' @param stage Metafrontier coefficient stage: `"groups"` (default), `"meta"`,
#'   or, for a fitted object, `"all"`.
#'   A metafrontier summary supports `"groups"` and `"meta"` only.
#'   The meta coefficients belong to Battese's deterministic envelope or
#'   Huang's fitted gap frontier;
#'   Amsler has no additional meta coefficient vector.
#' @param group One fitted group label for `stage="groups"`.
#'   `NULL` returns a named list for all groups.
#'   Supply a group only when selecting the group stage.
#' @param ... Additional arguments reserved for method extensions.
#'
#' @details
#' Endogenous fits select structural or reduced-form blocks with `block`.
#' Metafrontier fits return a named list for all groups, a vector for one group
#' or meta stage, and a two-element list for `stage="all"`.
#' Amsler estimates no additional meta coefficient vector.
#' `coef(summary(fit))` returns inference tables rather than fitted vectors.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested latent-class fits share the
#' `sfamixturecross` base class.
#' The shared methods use this base class;
#' `sfalcmcross` methods forward to them for compatibility.
#' A coefficient shared by several components appears only once in the fitted
#' parameter vector.
#' Fitted coefficients retain their estimation scale.
#' Shape parameters are labeled `log_*`;
#' exponentiated shapes are available in `summary()$shapeRes`.
#' With `extraPar = TRUE`, let A be the arithmetic mean of the squared
#' inefficiency scale and B the arithmetic mean of the noise variance over
#' positive-weight likelihood rows.
#' Added values are `sigmaSq=A+B`, `lambdaSq=A/B`, `sigmauSq=A`, `sigmavSq=B`,
#' their square roots `sigma`, `lambda`, `sigmau`, `sigmav`, and
#' `gamma=A/(A+B)`.
#' These are scale diagnostics: A generally differs from the mean of
#' `Var(U_i)`, and `gamma` generally is not an inefficiency-variance share.
#' For lognormal inefficiency, A is the average variance of log inefficiency.
#' Selection models average selected frontier rows;
#' Mixture quantities have a class-number suffix.
#' Added names that collide with coefficient names are prefixed `derived_` and
#' made unique.
#'
#' @return A named numeric coefficient vector, or a coefficient table for a
#' summary.
#' Metafrontier group collections and `stage="all"` return named lists as
#' described above.
#' `extraPar` applies to fitted single-frontier, mixture and selection objects.
#'
# @author K Hervé Dakpo
#' @seealso \code{\link{bootstrapSFA}}, \code{\link{sfabootstrap-methods}},
#' \code{\link{summary}}, \code{\link{vcov}}
#'
#' @keywords methods coefficients
#'
#' @examples
#'
#' \dontrun{
#' # Using data on fossil fuel fired steam electric power generation plants in
#' # the U.S.
#' ## Translog SFA (cost function) truncated normal with scaling property
#' tl_u_ts <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu, uhet = ~ regu, data = utility, S = -1,
#' scaling = TRUE, method = 'mla')
#' coef(tl_u_ts, extraPar = TRUE)
#' coef(summary(tl_u_ts))
#' }
#'
#' @aliases coef.sfacross
#' @export
# coefficients from sfacross ----------
coef.sfacross <- function(object, extraPar = FALSE, ...) {
  .sfa_logical(extraPar, "extraPar")
  if (!extraPar) {
    return(.sfa_report_coef(object))
  }
  views <- .sfa_report_views(object)
  p <- c(
    .sfa_report_coef(object, views),
    .sfa_report_extra(object, views)$value
  )
  p
}

# coefficients from summary.sfacross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.summary.sfacross
#' @export
coef.summary.sfacross <- function(object, ...) object$mlRes

# coefficients from sfalcmcross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.sfalcmcross
#' @export
coef.sfalcmcross <- function(object, extraPar = FALSE, ...) {
  coef.sfamixturecross(object = object, extraPar = extraPar, ...)
}

# Shared mixture method ----------
#' @rdname coef
#' @export
coef.sfamixturecross <- function(object, extraPar = FALSE, ...) {
  coef.sfacross(object = object, extraPar = extraPar, ...)
}

# coefficients from summary.sfalcmcross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.summary.sfalcmcross
#' @export
coef.summary.sfalcmcross <- function(object, ...) {
  coef.summary.sfamixturecross(object, ...)
}

#' @rdname coef
#' @export
coef.summary.sfamixturecross <- function(object, ...) object$mlRes

# coefficients from sfaselectioncross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.sfaselectioncross
#' @export
coef.sfaselectioncross <- function(object, extraPar = FALSE, ...) {
  coef.sfacross(object = object, extraPar = extraPar, ...)
}

# coefficients from summary.sfaselectioncross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.summary.sfaselectioncross
#' @export
coef.summary.sfaselectioncross <- function(object, ...) object$mlRes

# coefficients from sfaendocross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.sfaendocross
#' @export
coef.sfaendocross <- function(object, block = "all", ...) {
  .sfa_endo_unused(...)
  object$mlParam[.sfa_endo_block(object, block)]
}

# coefficients from summary.sfaendocross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.summary.sfaendocross
#' @export
coef.summary.sfaendocross <- function(object, ...) {
  .sfa_endo_unused(...)
  object$coefficients
}

# coefficients from sfametacross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.sfametacross
#' @export
coef.sfametacross <- function(
  object,
  stage = c("groups", "meta", "all"),
  group = NULL,
  ...
) {
  .sfa_meta_require_current(object)
  .sfa_meta_unused(...)
  stage <- match.arg(stage)
  if (stage != "groups" && !is.null(group)) {
    stop("'group' applies only to the group stage.", call. = FALSE)
  }
  if (stage == "all") {
    return(list(
      groups = coef(object, "groups"),
      meta = if (object$approach == "amsler") NULL else coef(object, "meta")
    ))
  }
  if (stage == "groups") {
    if (!is.null(group)) {
      return(coef(.sfa_meta_stage(object, stage, group)))
    }
    return(lapply(object$groups, stats::coef))
  }
  if (!is.null(group)) {
    stop("'group' applies only to group coefficients.", call. = FALSE)
  }
  if (object$approach == "amsler") {
    stop("Amsler estimates no additional meta coefficients.", call. = FALSE)
  }
  if (object$approach == "battese") {
    object$meta$coefficients
  } else {
    coef(object$meta$fit)
  }
}

# coefficients from summary.sfametacross ----------
#' @rdname coef
#' @encoding UTF-8
#' @aliases coef.summary.sfametacross
#' @export
coef.summary.sfametacross <- function(
  object,
  stage = c("groups", "meta"),
  group = NULL,
  ...
) {
  .sfa_meta_unused(...)
  stage <- match.arg(stage)
  if (stage == "meta") {
    return(object$meta)
  }
  if (is.null(group)) {
    return(lapply(object$groups, stats::coef))
  }
  if (length(group) != 1L || !as.character(group) %in% names(object$groups)) {
    stop("Unknown group.", call. = FALSE)
  }
  coef(object$groups[[as.character(group)]])
}

# coefficients from sfabootstrap ----------
#' @rdname sfabootstrap-methods
#' @export
coef.sfabootstrap <- function(object, ..., details = FALSE) {
  estimate <- coef(.sfa_boot_base(object), ...)
  if (!details) {
    return(estimate)
  }
  list(
    estimate = estimate,
    bootstrap = .sfa_boot_table(object, "coefficients"),
    draws = object$bootstrap$draws
  )
}

# coefficients from summary.sfabootstrap ----------
#' @rdname sfabootstrap-methods
#' @export
coef.summary.sfabootstrap <- function(object, ...) {
  if (isTRUE(object$bootstrapOnly)) {
    return(object$bootstrapSummary)
  }
  class(object) <- setdiff(class(object), "summary.sfabootstrap")
  coef(object, ...)
}

# coef.sfabiecross ----------
#' @rdname coef
#' @export
coef.sfabiecross <- function(object, extraPar = FALSE, ...) {
  .sfa_logical(extraPar, "extraPar")
  if (extraPar) {
    stop(
      "Use predict(type='moments') for bounded moments and predict(type='bound') for support endpoints.",
      call. = FALSE
    )
  }
  object$mlParam
}

# coef.summary.sfabiecross ----------
#' @rdname coef
#' @section Bounded inefficiency:
#' Bounded-frontier coefficients follow the parent layout, followed by log-bound
#' coefficients.
#' Use predictions for bounded moments rather than `extraPar = TRUE`.
#' @export
coef.summary.sfabiecross <- function(object, ...) object$mlRes
