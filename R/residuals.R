################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Residuals of model (V - S * U)
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Extract estimated composite residuals
#'
#' @param object A fitted frontier or its summary.
#'   For `sfaendocross` and `sfametacross`, supply the fitted object rather
#'   than its compact summary list.
#' @param type Residual types are `"corrected"`, `"uncorrected"`, and
#'   `"reduced"`.
#' @param ... Additional arguments reserved for method extensions.
#'
#' @details
#' Endogenous corrected residuals are the observed response minus the
#' structural frontier and fitted control correction;
#' uncorrected residuals omit that correction.
#' `type="reduced"` returns the matrix of reduced-form residuals.
#' Metafrontier residuals are own-group composed residuals, not an estimated
#' technology gap or residuals from the generated-response stage.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested fits share the `sfamixturecross`
#' base class.
#' The shared methods use this base class;
#' `sfalcmcross` methods forward to them for compatibility.
#'
#' Residuals are y - X beta at the fitted coefficients: estimates of the
#' composite disturbance V - S U.
#' They are not inefficiency estimates.
#' Values remain on the supplied response scale.
#' No exponentiation or inefficiency adjustment is applied.
#' Retained row order includes zero-weight rows, and selection models retain
#' `NA` for nonselected observations.
#'
#' @return A numeric vector for a single frontier;
#' a data frame with one column per class for a flat mixture, or one per
#' technology for \code{\link{sfanlccross}}.
#' Vector names and data-frame row names preserve fitted row labels, including
#' labels for repeated subset observations.
#'
#' @name residuals
#' @encoding UTF-8
# @author K Hervé Dakpo
#' @keywords methods residuals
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
#' resid.tl_u_ts <- residuals(tl_u_ts)
#' head(resid.tl_u_ts)
#'
#' # Using data on eighty-two countries production (GDP)
#' ## LCM Cobb Douglas (production function) half normal distribution
#' cb_2c_h <- sfalcmcross(formula = ly ~ lk + ll + yr, udist = 'hnormal',
#' data = worldprod, S = 1)
#' resid.cb_2c_h <- residuals(cb_2c_h)
#' head(resid.cb_2c_h)
#' }
#'
#' @aliases residuals.sfacross
#' @export
# residuals from sfacross ----------
residuals.sfacross <- function(object, ...) {
  value <- object$dataTable$mlResiduals
  if (length(value) != nrow(object$dataTable)) {
    stop("Stored fitted diagnostics have the wrong length.", call. = FALSE)
  }
  names(value) <- rownames(object$dataTable)
  value
}

# residuals from sfalcmcross ----------
#' @rdname residuals
#' @encoding UTF-8
#' @aliases residuals.sfalcmcross
#' @export
residuals.sfalcmcross <- function(object, ...) {
  residuals.sfamixturecross(object = object, ...)
}

# Shared mixture method ----------
#' @rdname residuals
#' @export
residuals.sfamixturecross <- function(object, ...) {
  K <- .sfa_number(object$nClasses, "nClasses", 2, integer = TRUE)
  columns <- paste0(
    "mlResiduals_c",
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

# residuals from sfaselectioncross ----------
#' @rdname residuals
#' @encoding UTF-8
#' @aliases residuals.sfaselectioncross
#' @export
residuals.sfaselectioncross <- function(object, ...) {
  value <- object$dataTable$mlResiduals
  if (length(value) != nrow(object$dataTable)) {
    stop("Stored fitted diagnostics have the wrong length.", call. = FALSE)
  }
  names(value) <- rownames(object$dataTable)
  value
}

# residuals from sfaendocross ----------
#' @rdname residuals
#' @encoding UTF-8
#' @aliases residuals.sfaendocross
#' @export
residuals.sfaendocross <- function(
  object,
  type = c("corrected", "uncorrected", "reduced"),
  ...
) {
  .sfa_endo_unused(...)
  type <- match.arg(type)
  if (type == "reduced") {
    return(predict(object, type = "reduced_residuals"))
  }
  y <- .sfa_endo_response(object, object$modelData)
  y -
    predict(
      object,
      type = if (type == "corrected") "conditional_frontier" else "frontier"
    )
}

# residuals from sfametacross ----------
#' @rdname residuals
#' @encoding UTF-8
#' @aliases residuals.sfametacross
#' @export
residuals.sfametacross <- function(object, ...) {
  .sfa_meta_unused(...)
  prep <- .sfa_meta_data(object, response = TRUE)
  stats::setNames(prep$y - predict(object), rownames(prep$data))
}
