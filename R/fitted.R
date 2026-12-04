################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Fitted values of models
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Extract fitted values of stochastic frontier models
#'
#' @param object A fitted frontier or its summary.
#'   For `sfaendocross` and `sfametacross`, supply the fitted object rather
#'   than its compact summary list.
#' @param type Prediction: `"frontier"` (structural X beta, default), or
#'   another choice described by \code{\link{predict.sfaendocross}}.
#'   Metafrontiers use `"group"` (default) or `"meta"`.
#' @param ... Additional arguments reserved for method extensions.
#'
#' @name fitted
#' @encoding UTF-8
#'
#' @details
#' Endogenous fits default to the structural frontier;
#' other `type` values are passed to \code{\link{predict.sfaendocross}},
#' including `"response"` and `"first_stage"`.
#' Metafrontiers select `type="group"` (own-group systematic frontier) or
#' `type="meta"`.
#' These values stay on the supplied response scale.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested fits share the `sfamixturecross`
#' base class.
#' The shared methods use this base class;
#' `sfalcmcross` methods forward to them for compatibility.
#'
#' Fitted values are the deterministic frontier X beta, not the conditional
#' mean of the observed response.
#' Values remain on the supplied response scale.
#' No exponentiation or inefficiency adjustment is applied.
#' Retained row order includes zero-weight rows, and selection models retain
#' `NA` for nonselected observations.
#' Use \code{\link{predict.sfalcmcross}} for predictions from supplied
#' regressors, probabilities, or response means.
#'
#' @return A numeric vector for a single frontier;
#' a data frame with one column per class for a flat mixture, or one per
#' technology for \code{\link{sfanlccross}}.
#' Vector names and data-frame row names preserve fitted row labels, including
#' labels for repeated subset observations.
#'
# @author K Hervé Dakpo

#' @keywords methods fitted
#' @examples
#'
#' \dontrun{
#' ## Using data on eighty-two countries production (GDP)
#' # LCM Cobb Douglas (production function) half normal distribution
#' cb_2c_h <- sfalcmcross(formula = ly ~ lk + ll + yr, udist = 'hnormal',
#' data = worldprod)
#' fit.cb_2c_h <- fitted(cb_2c_h)
#' head(fit.cb_2c_h)
#' }
#'
#' @aliases fitted.sfacross
#' @export
# fitted values for sfacross ----------
fitted.sfacross <- function(object, ...) {
  value <- object$dataTable$mlFitted
  if (length(value) != nrow(object$dataTable)) {
    stop("Stored fitted diagnostics have the wrong length.", call. = FALSE)
  }
  names(value) <- rownames(object$dataTable)
  value
}

# fitted values for sfalcmcross ----------
#' @rdname fitted
#' @encoding UTF-8
#' @aliases fitted.sfalcmcross
#' @export
fitted.sfalcmcross <- function(object, ...) {
  fitted.sfamixturecross(object = object, ...)
}

# Shared mixture method ----------
#' @rdname fitted
#' @export
fitted.sfamixturecross <- function(object, ...) {
  K <- .sfa_number(object$nClasses, "nClasses", 2, integer = TRUE)
  columns <- paste0(
    "mlFitted_c",
    if (identical(object$mixtureKind, "nlc")) seq.int(1L, K, 2L) else seq_len(K)
  )
  if (!all(columns %in% names(object$dataTable))) {
    stop("Class-specific diagnostic columns are missing.", call. = FALSE)
  }
  result <- object$dataTable[columns]
  if (identical(object$mixtureKind, "nlc")) {
    names(result) <- paste0("technology", seq_len(object$nTechnologies))
  }
  result
}

# fitted values for sfaselectioncross ----------
#' @rdname fitted
#' @encoding UTF-8
#' @aliases fitted.sfaselectioncross
#' @export
fitted.sfaselectioncross <- function(object, ...) {
  value <- object$dataTable$mlFitted
  if (length(value) != nrow(object$dataTable)) {
    stop("Stored fitted diagnostics have the wrong length.", call. = FALSE)
  }
  names(value) <- rownames(object$dataTable)
  value
}

# fitted values for sfaendocross ----------
#' @rdname fitted
#' @encoding UTF-8
#' @aliases fitted.sfaendocross
#' @export
fitted.sfaendocross <- function(object, type = "frontier", ...) {
  predict(object, type = type, ...)
}

# fitted values for sfametacross ----------
#' @rdname fitted
#' @encoding UTF-8
#' @aliases fitted.sfametacross
#' @export
fitted.sfametacross <- function(object, type = c("group", "meta"), ...) {
  type <- match.arg(type)
  predict(
    object,
    type = if (type == "group") "own_frontier" else "meta_frontier",
    ...
  )
}
