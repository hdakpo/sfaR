################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Profile likelihood for setting constant bounds
# Models: -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Profile an estimated constant inefficiency bound
#'
#' Refit nuisance coefficients at each requested fixed bound.
#' @param fitted A bounded fit with an estimated intercept-only bound.
#' @param which Only `"bound"` is supported.
#' @param values Positive finite bound values.
#' @param ...
#' Numerical fitting overrides.
#' @return A data frame of profile values, diagnostics and recorded failures.
#' @details A flat profile can indicate weak bound identification.
#' No chi-squared calibration against the infinite-bound limit is supplied.
#' @seealso \code{\link{sfabiecross}}
#' @export
profile.sfabiecross <- function(fitted, which = "bound", values, ...) {
    .sfa_bie_require(fitted)
    if (
        !identical(which, "bound") ||
            !fitted$estimatedBound ||
            length(fitted$index$bound) != 1L ||
            !identical(colnames(fitted$matrices$Bvar), "(Intercept)")
    ) {
        stop(
            "Bound profiling requires an intercept-only estimated bound.",
            call. = FALSE
        )
    }
    if (
        !is.numeric(values) ||
            !length(values) ||
            any(!is.finite(values)) ||
            any(values <= 0)
    ) {
        stop("values must be positive finite bounds.", call. = FALSE)
    }
    overrides <- list(...)
    allowed <- c(
        "method",
        "itermax",
        "optimSequence",
        "control",
        "Nodes",
        "deAdaptive",
        "nStarts",
        "startJitter",
        "seed"
    )
    if (
        length(overrides) &&
            (is.null(names(overrides)) ||
                anyDuplicated(names(overrides)) ||
                any(!names(overrides) %in% allowed))
    ) {
        stop("Invalid or model-changing profile overrides.", call. = FALSE)
    }
    rhs <- fitted$modelInfo$rhs
    form <- function(block) {
        .sfa_freeze_formula(
            stats::formula(fitted$formula, lhs = 0, rhs = rhs[[block]]),
            fitted$modelInfo$terms
        )
    }
    front <- .sfa_freeze_formula(
        stats::formula(fitted$formula, lhs = 1, rhs = rhs[["Xvar"]]),
        fitted$modelInfo$terms
    )
    lhs <- stats::as.formula(call("~", front[[2L]]), env = environment(front))
    front[[2L]] <- .sfa_freeze_formula(lhs, fitted$modelInfo$terms)[[2L]]
    args <- list(
        formula = front,
        data = fitted$modelData,
        uhet = form("uHvar"),
        vhet = form("vHvar"),
        muhet = if (fitted$parentSpec$location) form("muHvar") else ~1,
        udist = fitted$udist,
        scaling = fitted$scaling,
        S = fitted$S,
        logDepVar = fitted$logDepVar,
        weights = fitted$fitWeights,
        wscale = FALSE,
        start = unname(fitted$mlParam[-fitted$index$bound]),
        nStarts = 1L,
        method = tail(fitted$optimSequence, 1L)[[1L]]$method,
        Nodes = fitted$Nodes,
        deAdaptive = fitted$deAdaptive,
        control = fitted$optimizerControl
    )
    args <- .sfa_fit_merge(args, overrides)
    args$control$warn_nonconvergence <- FALSE
    rows <- lapply(values, function(B) {
        args$bound <- B
        f <- tryCatch(
            suppressWarnings(do.call(sfabiecross, args)),
            error = function(e) e
        )
        if (inherits(f, "error")) {
            return(data.frame(
                bound = B,
                logLik = NA_real_,
                converged = FALSE,
                informationValid = FALSE,
                accuracyPassed = NA,
                error = conditionMessage(f)
            ))
        }
        same <- isTRUE(all.equal(f$y, fitted$y, check.attributes = FALSE)) &&
            all(vapply(
                setdiff(names(fitted$matrices), "Bvar"),
                function(n) {
                    isTRUE(all.equal(
                        f$matrices[[n]],
                        fitted$matrices[[n]],
                        check.attributes = FALSE
                    ))
                },
                logical(1)
            ))
        if (!same) {
            return(data.frame(
                bound = B,
                logLik = NA_real_,
                converged = FALSE,
                informationValid = FALSE,
                accuracyPassed = NA,
                error = "Could not reproduce frozen model designs for profiling."
            ))
        }
        data.frame(
            bound = B,
            logLik = f$mlLoglik,
            converged = isTRUE(f$mleObj$success),
            informationValid = f$informationValid,
            accuracyPassed = f$accuracyPassed,
            error = ""
        )
    })
    do.call(rbind, rows)
}
