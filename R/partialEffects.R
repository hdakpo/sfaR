################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Partial Effects of frontier variables on conditional inefficiency
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Endogeneity Correction Stochastic Frontier Analysis
#            -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Partial effects with respect to original covariates
#'
#' Apply the chain rule to conditional mean inefficiency, including transformed
#' terms, interactions, and covariates shared by several model equations.
#' Original-variable effects combine AD prediction derivatives with numerical
#' formula Jacobians, at fixed fitted coefficients and modeled response.
#'
#' @param object A fitted single-frontier, mixture, endogenous-frontier or
#'   known-group metafrontier object.
#'   The calculation reuses the fitted designs and estimation data.
#' @param newData Optional nonempty data frame containing the modeled response
#'   and all model covariates.
#'   Defaults to the estimation data, in their original retained order.
#'   Fitted contrasts and prediction bases are reused.
#' @param control For endogenous fits, `"update"` (default) differentiates
#'   through the fitted reduced-form residual/control correction.
#'   `"fixed"` holds the correction fixed, including its noise-scale path.
#'   Must be named.
#'   It controls the differentiation path, not re-estimation of coefficients.
#' @param ... Reserved;
#'   unused arguments are rejected to catch misspellings.
#' @param variables Character vector of distinct continuous numeric
#'   input-column names.
#'   In variable mode, `NULL` selects numeric covariates in the relevant
#'   equations.
#'   Factors, logical variables, matrix-valued columns, and categorical
#'   transformations require discrete contrasts rather than continuous effects.
#' @param scale `"variable"` (default) returns derivatives with respect to the
#'   original input columns;
#'   `"design"` returns the earlier model-matrix-column calculation through
#'   \code{\link{marginal}}.
#'   In design mode, `variables` must be `NULL`;
#'   use variable mode to select original covariates.
#' @param type `NULL` chooses `"total"` in variable mode or `"frontier"` in
#'   design mode.
#'   `"total"` combines frontier, location, inefficiency scale, and noise
#'   equations;
#'   `"frontier"` varies frontier regressors only;
#'   `"conditional"` varies location/scale/noise equations only.
#'   For posterior-combined LCM effects, total/conditional types also include
#'   membership regressors.
#'   Design mode supports frontier/conditional types, not total.
#'   Endogenous design mode also accepts `"unconditional"` for the prior-moment
#'   calculation defined by its `marginal()` method.
#' @param combine For mixed-family LCM fits, `"none"` (default) returns each
#'   class's effect, and `"posterior"` differentiates the posterior-weighted
#'   conditional mean.
#'   Other fitted classes require `"none"`.
#' @param total For posterior-combined LCM effects, `TRUE` includes changes in
#'   posterior weights through class densities and membership equations.
#'   `FALSE` holds posterior weights fixed and labels output as direct effects.
#'   This argument concerns weights;
#'   `type` selects model equations.
#' @param details In variable mode, return effects, equation contributions,
#'   class/weight contributions where applicable, and formula-Jacobian step
#'   diagnostics.
#'   In design mode, retain the underlying marginal method's behavior.
#' @param step Positive finite relative starting step for formula Jacobians,
#'   default `.Machine$double.eps^(1/5)`.
#'   Initial row steps are `step * pmax(1, abs(x))`;
#'   problematic steps are halved adaptively.
#' @param tolerance Positive finite scaled tolerance for agreement of two
#'   fourth-order centered differences and second-order left/right derivatives,
#'   default `1e-5`.
#'   It controls formula differentiation, not likelihood integration.
#'
#' @details
#' Endogenous variable-scale effects combine structural and reduced-form paths,
#' including variables entering several equations.
#' Design-scale effects forward to \code{\link{marginal}}.
#' Coefficients and the observed modeled response remain fixed.
#'
#' Known-group metafrontiers use fixed-parameter numerical derivatives of an
#' explicitly selected efficiency index through both group and meta equations.
#' They reuse common simulation draws for Amsler and report two-resolution
#' diagnostics;
#' they do not differentiate through refitting or an LP/QP solver.
#' See \code{\link{sfametacross}} for their statistical interpretation.
#'
#' This is an S3 generic with methods for single frontiers and the common
#' mixture class.
#' The LCM method is a compatibility wrapper around the common mixture method.
#'
#'
#' LCM and its ZISF, MISF, CNSF and GZISF descendants share the
#' `sfamixturecross` base class.
#' These models use the same post-estimation methods.
#' Shared equations and binary membership links are included where specified.
#' The exact-zero component has identically zero direct inefficiency effects.
#' Its response density still contributes to the posterior weights and their
#' derivatives.
#'
#' For a modeled response held fixed, the target is
#' \eqn{d E[U_i\mid\mathcal E_i=e_i]/d x_i}, not the frontier slope or a causal
#' effect.
#' A variable appearing in several columns or equations contributes through
#' every selected equation.
#' With `y ~ x + I(x^2)`, the frontier-block contribution is
#' `Pu_x + 2*x*Pu_I(x^2)` from the design-column calculation.
#' `I(x^2)` requests an arithmetic square in an R formula;
#' `x + x^2` does not.
#'
#' Each equation's formula Jacobian is multiplied by its AD prediction
#' derivatives before the equation contributions are combined.
#' This keeps contributions separate when equally named columns have different
#'  contrasts or fitted bases.
#' The calculation combines automatic differentiation of predictions with
#' numerical differentiation of R formulas.
#' Fitted coefficients, including shape parameters, remain fixed.
#' Use `bootstrapSFA()` to collect sampling uncertainty for the resulting
#' effects.
#'
#' Saved `predvars` preserve fitted `poly`, `scale`, `splines::ns`, and
#' `splines::bs` prediction constants.
#' Recognized basis calls lacking those constants are rejected rather than
#' relearned from `newData`.
#' Use a standalone basis term, explicit fitted constants, or a transformation
#' with a suitable `makepredictcall` method.
#' In particular, nesting a data-dependent basis in `I()` may discard its
#' fitted transformation settings.
#' `poly(..., raw = TRUE)` needs no fitted normalization.
#'
#' Known row-local transformations use vectorized perturbations.
#' Other deterministic R transformations are perturbed one observation at a
#' time, keeping the other observations' raw inputs fixed.
#' Their formula is evaluated as written: sample-dependent operations such as
#' `I(x - mean(x))` include their sample dependence unless constants are
#' supplied explicitly.
#' Only the own-observation derivative \eqn{\partial \widehat u_i/\partial x_i}
#' is returned, not the full cross-observation Jacobian.
#' Rowwise fallback can be slower.
#'
#' Invalid perturbations trigger step reduction.
#' If the two-resolution or one-sided checks fail, the calculation stops with
#' an error explaining the unstable derivative.
#' These checks are numerical diagnostics, not a general differentiability
#' proof;
#' inspect sensitive results at different step/tolerance settings.
#' Random/stateful transformations are unsupported.
#'
#' Precomputed columns are independent inputs: `x2` is not assumed to equal
#' \eqn{x^2}.
#' Encode the relationship as `I(x^2)` when it should enter the automatic chain
#' rule.
#' The modeled response remains fixed even if its expression also contains x;
#' changing an underlying response expression defines a different derivative.
#'
#' For a mixture, posterior weighting includes \eqn{\sum_k q_{ik} d u_{ik} +
#' \sum_k q_{ik}(u_{ik}-\bar u_i)d\log(\pi_{ik} f_{ik})}.
#' Class-density derivatives and membership-logit Jacobians enter when
#' requested.
#' Original retained zero-weight mixture rows have `NA` effects;
#' `newData` uses unit prediction weights, as other mixture prediction methods
#' do.
#' Single-frontier rows follow the existing prediction convention, including
#' retained zero-weight rows.
#' For uniform inefficiency variable mode uses the proper finite-support mean;
#' the separately labeled infinite-support approximation remains in design mode.
#' Legacy LCM and selection original-variable effects remain unsupported.
#'
#' @return In variable mode, a data frame in input row order, with columns
#' `Pu_<variable>`, and class suffixes for uncombined LCM effects.
#' Fixed-posterior effects use `direct_Pu_`.
#' Attributes record the derivative scale, selected effect type, and hybrid
#' calculation.
#' With `details = TRUE` a list includes `effects`, `by_equation`, `by_class`,
#' `combined`, posterior-density and membership contributions, and
#' `jacobian_diagnostics`.
#' Equations excluded by the requested effect type contribute zero.
#' Design mode preserves the existing marginal output.
#' Default semantics differ from the earlier convenience wrapper: use
#' `scale = "design", type = "frontier"` to reproduce its calculation.
#'
#' @seealso \code{\link{bootstrapSFA}}, \code{\link{sfabootstrap-methods}},
#' \code{\link{marginal}}, \code{\link{efficiencies}}, \code{\link{sfacross}}
#' @examples
#' \dontrun{
#' fit <- sfacross(y ~ x + I(x^2) + x:z, uhet = ~ x, data = d)
#' partialEffects(fit, variables = "x")             # all model pathways
#' partialEffects(fit, variables = "x", type = "frontier")
#' partialEffects(fit, variables = c("x", "z"), details = TRUE)
#' partialEffects(fit, scale = "design")             # previous column output
#' partialEffects(mix, variables = "x", combine = "posterior")
#' }
#'
#' @export
partialEffects <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5
) {
    UseMethod("partialEffects")
}

#' @rdname partialEffects
#' @export
partialEffects.sfacross <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5
) {
    .sfa_partial_effects(
        object = object,
        newData = newData,
        ...,
        variables = variables,
        scale = scale,
        type = type,
        combine = combine,
        total = total,
        details = details,
        step = step,
        tolerance = tolerance
    )
}

#' @rdname partialEffects
#' @export
partialEffects.sfamixturecross <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5
) {
    .sfa_mixture_require_current(object)
    .sfa_partial_effects(
        object = object,
        newData = newData,
        ...,
        variables = variables,
        scale = scale,
        type = type,
        combine = combine,
        total = total,
        details = details,
        step = step,
        tolerance = tolerance
    )
}

#' @rdname partialEffects
#' @export
partialEffects.sfalcmcross <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5
) {
    partialEffects.sfamixturecross(
        object = object,
        newData = newData,
        ...,
        variables = variables,
        scale = scale,
        type = type,
        combine = combine,
        total = total,
        details = details,
        step = step,
        tolerance = tolerance
    )
}

#' @rdname partialEffects
#' @export
partialEffects.default <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5
) {
    .sfa_partial_effects(
        object = object,
        newData = newData,
        ...,
        variables = variables,
        scale = scale,
        type = type,
        combine = combine,
        total = total,
        details = details,
        step = step,
        tolerance = tolerance
    )
}

# Validate arguments and apply the shared formula chain rule ----------
.sfa_partial_effects <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5
) {
    dots <- list(...)
    if (length(dots)) {
        stop(
            "Unused arguments in partialEffects(): ",
            paste(
                names(dots) %||% rep("<unnamed>", length(dots)),
                collapse = ", "
            ),
            call. = FALSE
        )
    }
    scale <- match.arg(scale)
    if (is.null(type)) {
        type <- if (scale == "variable") "total" else "frontier"
    }
    type <- match.arg(type, c("total", "frontier", "conditional"))
    combine <- match.arg(combine, c("none", "posterior"))
    .sfa_logical(total, "total")
    .sfa_logical(details, "details")
    .sfa_number(step, "step", 0, strict = TRUE)
    .sfa_number(tolerance, "tolerance", 0, strict = TRUE)
    if (scale == "design") {
        if (!is.null(variables)) {
            stop(
                paste0(
                    "'variables' selects original covariates; ",
                    "use scale = 'variable'."
                ),
                call. = FALSE
            )
        }
        if (type == "total") {
            stop(
                paste0(
                    "Design mode has separate frontier and conditional blocks; ",
                    "use variable mode for total effects."
                ),
                call. = FALSE
            )
        }
        if (inherits(object, c("sfamixturecross", "sfalcmcross"))) {
            return(marginal(
                object,
                newData = newData,
                type = type,
                combine = combine,
                total = total,
                details = details
            ))
        }
        if (combine != "none") {
            stop(
                "'combine' applies only to frontier mixture fits.",
                call. = FALSE
            )
        }
        return(marginal(object, newData = newData, type = type))
    }
    .pe_variable_effects(
        object,
        newData,
        variables,
        type,
        combine,
        total,
        details,
        step,
        tolerance
    )
}

# Apply original-variable effects for the endogenous model ----------
#' @rdname partialEffects
#' @export
partialEffects.sfaendocross <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5,
    control = c("update", "fixed")
) {
    scale <- match.arg(scale)
    control <- match.arg(control)
    if (scale == "design") {
        .sfa_endo_unused(...)
        if (!is.null(variables)) {
            stop(
                paste0(
                    "'variables' selects original covariates; ",
                    "use scale = 'variable'."
                ),
                call. = FALSE
            )
        }
        if (combine != "none" || !isTRUE(total)) {
            stop(
                "Endogenous design effects require combine='none' and total=TRUE.",
                call. = FALSE
            )
        }
        return(marginal(
            object,
            newData = newData,
            type = type %||% "frontier",
            control = control
        ))
    }
    .sfa_endo_partial(
        object,
        newData,
        variables,
        type,
        match.arg(scale),
        combine,
        total,
        details,
        step,
        tolerance,
        control = match.arg(control),
        ...
    )
}

# Apply original-variable effects for the metafrontier models ----------
#' @rdname partialEffects
#' @details
#' Metafrontier effects use vectorized perturbations for recognized row-local
#' fitted equations, with an own-row fallback for deterministic sample-dependent
#' formulas.
#' The `rowLocal` attribute records the route.
#' Two-resolution agreement is a numerical diagnostic, not a proof of
#' differentiability at a change of active technology or envelope constraints.
#' @param target For metafrontiers, a numeric efficiency output column such as
#'   `"meta_u"` (default), `"gap_u"`, or `"meta_teBC"` where defined.
#' @param metaControl Named list of Amsler simulation/dependence overrides for
#'   metafrontier effects.
#'   The default empty list reuses the fitted settings.
#'   Coefficients and common draws are held fixed across the perturbations.
#' @export
partialEffects.sfametacross <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5,
    target = "meta_u",
    metaControl = list()
) {
    .sfa_meta_partial(
        object,
        newData,
        variables,
        type,
        match.arg(scale),
        combine,
        total,
        details,
        step,
        tolerance,
        target,
        metaControl,
        ...
    )
}

# Contract complete model and control paths ----------
.sfa_endo_partial <- function(
    object,
    newData = NULL,
    variables = NULL,
    type = NULL,
    scale = "variable",
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5,
    control = c("update", "fixed"),
    ...
) {
    .sfa_endo_unused(...)
    .sfa_endo_require(object)
    scale <- match.arg(scale, c("variable", "design"))
    control <- match.arg(control)
    if (scale != "variable" || combine != "none" || !isTRUE(total)) {
        stop(
            "Endogenous-frontier effects use original-variable mode with combine='none' and total=TRUE.",
            call. = FALSE
        )
    }
    if (is.null(type)) {
        type <- "total"
    }
    type <- match.arg(type, c("total", "frontier", "conditional"))
    .sfa_logical(details, "details")
    .sfa_number(step, "step", 0, strict = TRUE)
    .sfa_number(tolerance, "tolerance", 0, strict = TRUE)
    prep <- .sfa_endo_data(object, newData, TRUE)
    data <- prep$data
    M <- prep$M
    ix <- object$index
    p <- object$mlParam
    builders <- lapply(names(object$formulas), function(nm) {
        .pe_safe_calls(
            object$designs[[nm]]$terms,
            environment(object$formulas[[nm]])
        )
    })
    build <- list(
        build = function(d) .sfa_endo_matrices(object, d),
        row_local = all(vapply(builders, `[[`, logical(1), "row_local"))
    )
    rawvars <- unique(c(
        unlist(lapply(object$formulas, all.vars)),
        object$endogenousNames
    ))
    if (is.null(variables)) {
        variables <- setdiff(
            intersect(rawvars, names(data)),
            all.vars(object$formula[[2L]])
        )
        variables <- variables[vapply(
            data[variables],
            function(x) is.numeric(x) && is.null(dim(x)),
            logical(1)
        )]
    }
    if (
        !length(variables) ||
            anyDuplicated(variables) ||
            !all(variables %in% names(data))
    ) {
        stop("Select distinct continuous numeric input columns.", call. = FALSE)
    }
    for (v in variables) {
        if (!.pe_numeric_variable(data[[v]])) {
            stop(
                "Effects require finite continuous numeric columns.",
                call. = FALSE
            )
        }
    }
    G <- .sfa_endo_driver_gradient(object, M, prep$y)
    Pi <- .sfa_endo_unpack(p, ix, ncol(M$D), ncol(M$Q))$Pi
    eta <- p[ix$eta]
    result <- matrix(
        0,
        nrow(data),
        length(variables),
        dimnames = list(rownames(data), paste0("Pu_", variables))
    )
    by <- lapply(
        c("frontier", "scale", "noise", "control", "location"),
        function(z) result * 0
    )
    names(by) <- c("frontier", "scale", "noise", "control", "location")
    diag <- list()
    for (j in seq_along(variables)) {
        v <- variables[j]
        J <- .pe_jacobian(build, data, v, M, step, tolerance)
        dm <- drop(J$J$X %*% p[ix$beta])
        du <- drop(
            (if (object$scaling) J$J$U[, -1L, drop = FALSE] else J$J$U) %*%
                p[ix$delta]
        )
        dw <- drop(J$J$W %*% p[ix$phi])
        dloc <- if (length(ix$location)) {
            drop(J$J$A %*% p[ix$location])
        } else {
            rep(0, nrow(data))
        }
        dc <- drop((J$J$D - J$J$Q %*% Pi) %*% eta)
        if (type == "conditional") {
            dm[] <- 0
        }
        if (type == "frontier") {
            du[] <- 0
            dw[] <- 0
            dc[] <- 0
            dloc[] <- 0
        }
        if (control == "fixed") {
            dc[] <- 0
        }
        by$frontier[, j] <- G[, 1] * dm
        by$scale[, j] <- G[, 2] * du
        by$noise[, j] <- G[, 3] * dw
        by$control[, j] <- G[, 4] * dc
        by$location[, j] <- G[, 5] * dloc
        if (control == "fixed") {
            # Holding C fixed removes its variance-scale path too.
            z <- .sfa_endo_parts(p, M, ix)
            by$noise[, j] <- by$noise[, j] - .5 * z$rawControl * G[, 4] * dw
        }
        result[, j] <- by$frontier[, j] +
            by$scale[, j] +
            by$noise[, j] +
            by$control[, j] +
            by$location[, j]
        diag[[v]] <- list(step = J$step, method = J$method)
    }
    out <- as.data.frame(result)
    attr(
        out,
        "method"
    ) <- "TMB conditional-mean driver derivatives with numerical formula Jacobians"
    attr(out, "control") <- control
    attr(out, "type") <- type
    attr(out, "response") <- "Modeled response held fixed"
    if (details) {
        list(
            effects = out,
            by_equation = lapply(by, as.data.frame),
            jacobian_diagnostics = diag,
            control = control
        )
    } else {
        out
    }
}

# Differentiate a fixed-parameter meta index ----------
.sfa_meta_partial <- function(
    object,
    newData = NULL,
    variables = NULL,
    type = NULL,
    scale = "variable",
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5,
    target = "meta_u",
    metaControl = list(),
    ...
) {
    .sfa_meta_unused(...)
    scale <- match.arg(scale, c("variable", "design"))
    if (
        scale != "variable" ||
            (!is.null(type) && type != "total") ||
            combine != "none" ||
            !isTRUE(total)
    ) {
        stop(
            paste0(
                "Metafrontier effects support total original-variable effects; ",
                "use marginal() for a selected stage block."
            ),
            call. = FALSE
        )
    }
    .sfa_number(step, "step", 0, strict = TRUE)
    .sfa_number(tolerance, "tolerance", 0, strict = TRUE)
    .sfa_logical(details, "details")
    if (
        !is.character(target) ||
            length(target) != 1L ||
            is.na(target) ||
            !nzchar(target)
    ) {
        stop("Select one numeric efficiency target.", call. = FALSE)
    }
    prep <- .sfa_meta_data(object, newData, response = TRUE)
    fixed <- .sfa_meta_fixed_response(object, prep$data)
    x <- fixed$data
    obj <- fixed$object
    equations <- c(
        unlist(
            lapply(object$groupSpecs, function(s) {
                unlist(lapply(
                    s[c("formula", "muhet", "uhet", "vhet")],
                    all.vars
                ))
            }),
            use.names = FALSE
        ),
        if (object$approach != "amsler") {
            unlist(lapply(
                object$metaControl[intersect(
                    c("formula", "muhet", "uhet", "vhet"),
                    names(object$metaControl)
                )],
                all.vars
            ))
        }
    )
    if (is.null(variables)) {
        variables <- setdiff(
            intersect(unique(equations), names(prep$data)),
            c(object$groupName, all.vars(object$formula[[2L]]))
        )
    }
    if (
        is.null(variables) ||
            !length(variables) ||
            anyDuplicated(variables) ||
            !is.character(variables) ||
            !all(variables %in% names(x))
    ) {
        stop("Select distinct continuous input-column names.", call. = FALSE)
    }
    if (object$groupName %in% variables) {
        stop(
            paste0(
                "Group labels are discrete; ",
                "select continuous covariates."
            ),
            call. = FALSE
        )
    }
    if (
        any(
            !vapply(
                x[variables],
                function(v) {
                    is.numeric(v) && is.null(dim(v)) && all(is.finite(v))
                },
                logical(1)
            )
        )
    ) {
        stop(
            "Partial effects require finite continuous numeric input columns.",
            call. = FALSE
        )
    }
    row_local <- .sfa_meta_effect_local(object)
    crossed <- FALSE
    evaluate <- function(data) {
        e <- .sfa_meta_efficiency(obj, data, metaControl = metaControl)
        if ("envelopeViolation" %in% names(e) && any(e$envelopeViolation)) {
            crossed <<- TRUE
        }
        if (!target %in% names(e) || !is.numeric(e[[target]])) {
            stop("Unknown numeric efficiency target.", call. = FALSE)
        }
        e[[target]]
    }
    effects <- diagnostics <- matrix(
        NA_real_,
        nrow(x),
        length(variables),
        dimnames = list(rownames(x), variables)
    )
    for (j in seq_along(variables)) {
        v <- variables[j]
        h <- step * pmax(1, abs(x[[v]]))
        derivative <- function(hh, row = NULL) {
            hi <- lo <- x
            at <- if (is.null(row)) seq_len(nrow(x)) else row
            hi[[v]][at] <- hi[[v]][at] + hh
            lo[[v]][at] <- lo[[v]][at] - hh
            (evaluate(hi)[at] - evaluate(lo)[at]) / (2 * hh)
        }
        if (row_local) {
            a <- derivative(h)
            b <- derivative(h / 2)
            effects[, j] <- b
            diagnostics[, j] <- abs(b - a) / pmax(1, abs(a), abs(b))
        } else {
            # Own-row perturbations retain sample-dependent formula semantics.
            for (i in seq_len(nrow(x))) {
                a <- derivative(h[i], i)
                b <- derivative(h[i] / 2, i)
                effects[i, j] <- b
                diagnostics[i, j] <- abs(b - a) / max(1, abs(a), abs(b))
            }
        }
    }
    out <- as.data.frame(effects)
    names(out) <- paste0("P", target, "_", variables)
    attr(
        out,
        "method"
    ) <- "Numerical fixed-parameter effects; common random numbers for Amsler"
    attr(out, "resolutionError") <- diagnostics
    attr(out, "target") <- target
    attr(out, "rowLocal") <- row_local
    attr(out, "envelopeCrossing") <- crossed
    if (crossed && target != "group_u") {
        warning(
            "Metafrontier perturbations cross a finite-sample envelope: signed-gap derivatives require care and invalid meta indices are unavailable.",
            call. = FALSE
        )
    }
    if (any(diagnostics > tolerance, na.rm = TRUE)) {
        warning(
            paste0(
                "Some metafrontier effects are sensitive to numerical resolution; ",
                "inspect diagnostics, simulation size and active-technology changes."
            ),
            call. = FALSE
        )
    }
    if (details) {
        list(
            effects = out,
            resolutionError = diagnostics,
            step = step,
            target = target,
            rowLocal = row_local
        )
    } else {
        out
    }
}

#' @rdname sfabootstrap-methods
#' @export
partialEffects.sfabootstrap <- function(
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
            partialEffects,
            c(list(object = .sfa_boot_base(object)), args)
        ))
    }
    value <- .sfa_boot_table(
        object,
        "partialEffects",
        conf.level,
        list(...),
        method
    )
    if (details) {
        return(list(
            summary = value,
            draws = .sfa_boot_result(object, "partialEffects")$draws,
            diagnostics = object$bootstrap$diagnostics
        ))
    }
    value
}

# Differentiate bounded inefficiency with respect to original variabl ----------
#' @rdname partialEffects
#' @inheritParams sfabiecross
#' @section Bounded inefficiency:
#' Bounded-model effects include derivatives through an estimated log-bound
#' equation, along with selected parent and frontier paths.
#' Fixed numeric bounds are held fixed.
#' @export
partialEffects.sfabiecross <- function(
    object,
    newData = NULL,
    ...,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-5,
    bound = NULL
) {
    .sfa_bie_partial(
        object,
        newData,
        variables,
        scale,
        type,
        combine,
        total,
        details,
        step,
        tolerance,
        bound,
        ...
    )
}
