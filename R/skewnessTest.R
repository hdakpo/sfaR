################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Skewness tests
# Models: -Standard Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Retrieve residual-skewness diagnostics
#'
#' @param object A fitted `sfacross` model or its summary.
#' @param test `"agostino"` (default) or `"coelli"`, case insensitive.
#'
#' @details
#' These optional preliminary diagnostics are not printed by `summary()`.
#' The normality result concerns OLS residuals, not the isolated normal noise V.
#' The diagnostic is retrieved from the fitted object rather than recomputed.
#' It is a preliminary residual check, not a likelihood-ratio test of the
#' frontier model.
#' The stored D'Agostino object contains omnibus, skewness, and kurtosis
#' results (D'Agostino and Pearson, 1973);
#' at least 20 usable OLS residuals are required by this implementation for the
#' full stored result.
#' The internal skewness-only transformation has a separate minimum of eight
#' observations.
#' The stored Coelli diagnostic reports its original two-sided normal-reference
#' p-value (Coelli, 1995).
#' With heterogeneous scales, arbitrary weights, or other specification
#' changes, these reference distributions need not supply a valid specification
#' test.
#'
#' @return The stored D'Agostino object, or an `htest` object for Coelli.
#' An unavailable D'Agostino diagnostic returns `NULL` with a warning.
#'
# @author K Hervé Dakpo
#' @references Coelli, T. 1995. Estimators and hypothesis tests for a
#' stochastic frontier function - a Monte-Carlo analysis.
#' \emph{Journal of Productivity Analysis}, \bold{6}:247--268.
#'
#' D'Agostino, R., and E.S. Pearson. 1973. Tests for departure from normality.
#' Empirical results for the distributions of \eqn{b_2} and \eqn{\sqrt{b_1}}.
#' \emph{Biometrika}, \bold{60}:613--622.
#'
#' @seealso \code{\link{summary}}
#'
#' @keywords methods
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
#' skewnessTest(tl_u_ts)
#' skewnessTest(tl_u_ts, test = 'coelli')
#' }
#'
#' @export
skewnessTest <- function(object, test = "agostino") {
  if (!inherits(object, "sfacross")) {
    stop(
      "'object' must be a fitted sfacross model or its summary.",
      call. = FALSE
    )
  }
  test <- .sfa_choice(test, c("agostino", "coelli"), "test")
  if (test == "agostino") {
    if (is.null(object$AgostinoTest)) {
      warning(
        "D'Agostino diagnostic is unavailable: fewer than 20 usable OLS residuals or not recorded.",
        call. = FALSE
      )
    }
    return(object$AgostinoTest)
  }
  value <- object$CoelliM3Test
  if (length(value) != 2L) {
    stop("The Coelli diagnostic is not recorded.", call. = FALSE)
  }
  structure(
    list(
      data.name = paste(deparse(substitute(object)), collapse = ""),
      statistic = c(z = unname(value[1L])),
      p.value = unname(value[2L]),
      method = "Coelli OLS residual-skewness diagnostic (two-sided)",
      alternative = "nonzero residual skewness"
    ),
    class = "htest"
  )
}
