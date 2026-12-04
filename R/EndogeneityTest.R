################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Endogeneity Test
# Models:   --Endogeneity Correction Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Test the control-function correction in an endogenous frontier
#'
#' Test the joint null that all correction coefficients eta are zero under the
#' declared instruments, conditional distributions and identification
#' assumptions.
#' @param object A fitted `sfaendocross` model that passes the required
#' convergence and covariance checks.
#' @param method `"wald"` (default) or `"lr"`.
#'   LR requires joint ML and refits the restricted joint model on the same
#'   sample and weights.
#'   When final Gaussian-order checks are enabled, the restricted fit must also
#'   pass at the unrestricted model's fitted order;
#'   otherwise a finer common-rule refit is required before reporting the LR
#'   comparison.
#' @param source Full-estimator covariance for Wald: `"default"`, `"sandwich"`,
#'   or a valid `"bootstrap"` covariance.
#'   Conditional-stage-only covariance is not used for this general-purpose
#'   test.
#' @param ... Unused arguments are rejected.
#' @details
#' The reference large-sample distribution is chi-squared with one restriction
#' per declared endogenous variable, under regular identification.
#' Failure to reject does not prove exogeneity or instrument validity.
#' The coefficient table in `summary(object)` gives tests of individual
#' correction coefficients.
#' These coefficients are not pairwise correlations when the reduced-form
#' residuals are correlated.
#' Weak identification and variance boundaries can invalidate the reference
#' approximation.
#' The restricted LR criterion includes the reduced-form density;
#' a frontier-only likelihood is not its restricted comparison model.
#'
#' @return An `htest` object with statistic, degrees of freedom, p-value and
#' method.
#' LR results also retain the restricted criterion and convergence diagnostics.
#'
#' @seealso \code{\link{sfaendocross}}, \code{\link{summary.sfaendocross}}
#' @export
endogeneityTest <- function(
  object,
  method = c("wald", "lr"),
  source = c("default", "sandwich", "bootstrap"),
  ...
) {
  .sfa_endo_unused(...)
  .sfa_endo_require(object)
  method <- match.arg(method)
  source <- match.arg(source)
  if (method == "lr" && !object$inferenceReady) {
    stop(
      paste0(
        "The unrestricted fit must pass the convergence and information checks before an LR comparison; ",
        "inspect summary(object)."
      ),
      call. = FALSE
    )
  }
  ix <- object$index
  m <- length(ix$eta)
  p <- object$mlParam
  restricted <- NULL
  if (method == "wald") {
    eta <- p[ix$eta]
    V <- vcov(object, block = "correction", source = source)
    if (
      any(!is.finite(V)) || inherits(try(chol(V), silent = TRUE), "try-error")
    ) {
      stop(
        "The correction-term covariance is unsuitable for a Wald test.",
        call. = FALSE
      )
    }
    statistic <- drop(crossprod(eta, solve(V, eta)))
  } else {
    if (object$estimator != "joint") {
      stop(
        "LR testing requires joint ML, not a two-step evaluated criterion.",
        call. = FALSE
      )
    }
    p[ix$eta] <- 0
    backend <- .sfa_endo_backend(object, p, 0L)
    on.exit(backend$free())
    fit <- .sfa_endo_optimize(object, backend, p, setdiff(seq_along(p), ix$eta))
    if (!isTRUE(fit$mleObj$convergenceDiagnostics$success)) {
      stop(
        "The restricted joint fit did not pass the convergence checks.",
        call. = FALSE
      )
    }
    accuracy <- object$intInfo$accuracy
    if (isTRUE(accuracy$enabled) && isTRUE(accuracy$control$final)) {
      make <- .sfa_endo_order_factory(object, 0L)
      checked <- .sfa_order_select(
        make(accuracy$fitted_order, fit$fullParam),
        accuracy$fitted_order,
        fit$fullParam,
        make,
        accuracy$control
      )
      ok <- isTRUE(checked$diagnostics$passed) &&
        checked$diagnostics$selected_order == accuracy$fitted_order
      .sfa_order_free(checked$backend)
      if (!ok) {
        stop(
          paste0(
            "Restricted LR quadrature accuracy is unverified at the fitted order; ",
            "increase the order and refit the unrestricted model."
          ),
          call. = FALSE
        )
      }
    }
    ell <- sum(.sfa_endo_reference(
      fit$fullParam,
      object$matrices,
      ix,
      object$y,
      object$fitWeights,
      object$S,
      engine = object$engine
    ))
    statistic <- 2 * (object$mlLoglik - ell)
    if (statistic < -1e-6 * max(1, abs(object$mlLoglik))) {
      stop(
        paste0(
          "Restricted fit exceeds the supplied unrestricted criterion; ",
          "refit the unrestricted model."
        ),
        call. = FALSE
      )
    }
    statistic <- max(0, statistic)
    restricted <- list(
      logLik = ell,
      coefficients = fit$fullParam,
      convergence = fit$mleObj$convergenceDiagnostics
    )
  }
  structure(
    list(
      statistic = stats::setNames(statistic, "Chi-squared"),
      parameter = stats::setNames(m, "df"),
      p.value = stats::pchisq(statistic, m, lower.tail = FALSE),
      null.value = stats::setNames(rep(0, m), names(p)[ix$eta]),
      method = paste(
        if (method == "wald") "Joint Wald" else "Joint likelihood-ratio",
        "test of the control correction"
      ),
      data.name = deparse(object$call, width.cutoff = 80)[1L],
      alternative = if (m == 1L) {
        "two.sided"
      } else {
        "at least one correction coefficient is nonzero"
      },
      restricted = restricted,
      checkedConvergence = isTRUE(object$convergenceDiagnostics$success)
    ),
    class = "htest"
  )
}
