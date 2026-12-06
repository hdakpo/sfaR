################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Model: Bounded Inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Stochastic frontiers with bounded inefficiency
#'
#' Estimate a frontier whose inefficiency distribution is truncated above a
#' positive bound.
#' The bound may be fixed or modeled by a log-bound equation.
#' All nineteen parent distributions are supported.
#'
#' @name sfabiecross
#' @inheritParams sfacross
#' @param data A nonempty data frame or list, or the formula environment.
#' @param bound A positive fixed scalar, a vector in original data order, or
#'   a one-sided formula for the log bound, with an intercept.
#'   The default `~1` estimates a common bound.
#'   For a fixed vector, supply bounds again for explicit prediction data.
#' @param muhet,uhet,vhet Parent location, log squared scale and log noise
#'   variance equations.
#'   Uniform uses the bound as its sole endpoint and requires `uhet = ~1`.
#' @param method Optimizer, default `"nlminb"`.
#' @param intRule `"auto"` or `"de"` for finite-interval tanh-sinh quadrature.
#'   The unbounded PCF, GL, GH and SL representations are not used here.
#' @param Nodes Requested initial DE count, default 81.
#'   Even requests are rounded up to an odd count on the transformed window.
#'   Endpoint filtering may reduce the retained count.
#' @param deAdaptive Automatically refine the initial bounded DE grid.
#'   With `FALSE`, `Nodes` supplies the fixed initial grid.
#'   The final accuracy check remains enabled by default.
#'   In fixed mode it checks finer grids without replacing the fitted grid.
#' @param control Shared numerical optimizer controls as in
#'   \code{\link{sfaR-control}}.
#'   Optional `integration` contains bounded-rule settings: `smax = 4`,
#'   `final = TRUE`, `max_refinements = 4`, `max_refits = 2`,
#'   `loglik_tol = 1e-7`, `score_tol = 1e-6`, `moment_tol = 1e-7`,
#'   `mass_tol = 1e-7`, `effect_tol = 1e-6` and `require = TRUE`.
#'   Advanced `h` and `adaptive` overrides retain the earlier bounded recipe.
#'   Checks compare densities, scores, moments and posterior-mean derivatives.
#'   Independent parent CDFs check the normalizing mass.
#'   Failed checks remain visible and preclude checked bootstrap inference.
#' @param nStarts Number of starts, default three.
#' @param startJitter Relative jitter for additional starts, default 0.1.
#' @param startList Optional list of complete starts, instead of `start`.
#' @param seed Reproducible multistart seed.
#' @param printInfo Show detailed optimizer and initialization output.
#' @param ...
#' Additional method arguments or named legacy optimizer settings.
#'
#' @details
#' For parent density \eqn{g} and CDF \eqn{G}, the inefficiency density is
#' \eqn{g(u)/G(B)} on \eqn{0 \le u \le B}.
#' This is truncation, not censoring at the bound.
#' Parent scales and shapes retain their original meaning, while actual bounded
#' moments are recomputed.
#' Uniform has only one endpoint, so no additional parent scale is fitted.
#'
#' An endpoint power transformation cancels the algebraic density singularity
#' before differentiation.
#' Each optimizer stage uses a fixed numerical rule.
#' Automatic mode can refine and refit the selected start after a final check.
#' Fixed mode retains its original grid and reports any failed check.
#' Coefficients follow the parent layout, followed by log-bound coefficients.
#' Usable covariance-based standard errors are shown independently of
#' convergence
#' status, with numerical and convergence notes retained.
#'
#' Large bounds or confounded bound and parent equations can be weakly
#' identified.
#' `profile()` refits nuisance parameters for an estimated constant bound.
#' No ordinary chi-squared LR test against an infinite bound is supplied.
#' The ordinary-frontier nesting registry does not apply to bounded fits.
#'
#' `bootstrapSFA()` supports pairs and parametric resampling.
#' Fixed bounds follow sampled records, and parametric inefficiency draws come
#' from the normalized bounded law.
#' Estimated bound equations are refitted in every replication.
#' Sampling intervals differ from posterior intervals for latent inefficiency.
#' `partialEffects()` includes estimated-bound paths through the chain rule.
#' Fixed numeric bounds are held fixed when covariates change.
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
#' @return An object inheriting from `sfabiecross` and `sfacross`, with parent
#' and bound indices, integration checks, covariance and refitting information.
#' Zero-weight training rows have missing moment and efficiency predictions.
#' @references Almanidis, P., Qian, J. and Sickles, R.
#' C. (2014).
#' Stochastic Frontier Models with Bounded Inefficiency.
#' In Festschrift in Honor of Peter Schmidt, pp. 47--81.
#' \doi{10.1007/978-1-4899-8008-3_3}.
#' @seealso \code{\link{bootstrapSFA}}, \code{\link{confint}},
#'   \code{\link{profile.sfabiecross}}
#' @examples
#' \dontrun{
#' fit <- sfabiecross(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil,
#'   bound = 1.5, udist = "hnormal")
#' efficiencies(fit)
#' confint(fit)
#' predict(fit, type = "moments")
#' }
#' @export
sfabiecross <- function(
    formula,
    data,
    muhet = ~1,
    uhet = ~1,
    vhet = ~1,
    bound = ~1,
    udist = "hnormal",
    scaling = FALSE,
    S = 1L,
    logDepVar = TRUE,
    subset,
    weights,
    wscale = TRUE,
    start = NULL,
    method = "nlminb",
    itermax = 2000L,
    optimSequence = NULL,
    control = list(),
    intRule = "auto",
    Nodes = 81L,
    deAdaptive = TRUE,
    printInfo = FALSE,
    nStarts = 3L,
    startJitter = 0.1,
    startList = NULL,
    seed = 12345L,
    ...
) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) {
        get(".Random.seed", envir = .GlobalEnv)
    } else {
        NULL
    }
    old_kind <- RNGkind()
    on.exit(
        {
            do.call(RNGkind, as.list(old_kind))
            if (had_seed) {
                assign(".Random.seed", old_seed, envir = .GlobalEnv)
            } else if (
                exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
            ) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        },
        add = TRUE
    )
    cl <- match.call()
    caller <- parent.frame()
    parent <- .sfacross_family(udist, scaling)
    udist <- parent$name
    .sfa_logical(scaling, "scaling")
    .sfa_logical(logDepVar, "logDepVar")
    .sfa_logical(wscale, "wscale")
    if (!is.numeric(S) || length(S) != 1 || is.na(S) || !S %in% c(-1, 1)) {
        stop("S must be 1 or -1.", call. = FALSE)
    }
    .sfa_choice(intRule, c("auto", "de"), "intRule")
    if (!is.null(start) && !is.null(startList)) {
        stop("Supply either start or startList.", call. = FALSE)
    }
    nStarts <- .sfa_number(nStarts, "nStarts", 1, integer = TRUE)
    .sfa_number(startJitter, "startJitter", 0)
    seed <- .sfa_number(seed, "seed", 0, integer = TRUE)
    itermax <- .sfa_number(itermax, "itermax", 1, integer = TRUE)
    .sfa_logical(deAdaptive, "deAdaptive")
    .sfa_logical(printInfo, "printInfo")
    Nodes <- .sfa_number(Nodes, "Nodes", 3, integer = TRUE)
    .sfa_control_names(control, "control")
    integration <- control$integration %||% list()
    control$integration <- NULL
    dots <- list(...)
    if (!is.null(dots$intControl)) {
        if (length(integration)) {
            stop("Supply integration controls only once.", call. = FALSE)
        }
        integration <- dots$intControl
        dots$intControl <- NULL
    }
    .sfa_control_bind(
        control,
        dots,
        environment(),
        "cross",
        print_supplied = TRUE
    )
    opt <- control
    opt$printInfo <- printInfo
    opt$seed <- seed
    ctl <- .sfa_bie_control(integration)
    if (!missing(deAdaptive) || !"adaptive" %in% names(integration)) {
        ctl$adaptive <- deAdaptive
    }
    if (!"h" %in% names(integration)) {
        count <- Nodes + as.integer(Nodes %% 2L == 0L)
        ctl$h <- 2 * ctl$smax / (count - 1L)
    }
    ctl <- .sfa_bie_control(ctl)
    optimizerControl <- control
    optimizerControl$integration <- integration
    first <- if (inherits(formula, "formula")) {
        formula
    } else {
        stop("formula must be a frontier formula.", call. = FALSE)
    }
    raw <- if (missing(data)) {
        environment(first)
    } else {
        data
    }
    if (is.list(raw) && !is.data.frame(raw)) {
        raw <- as.data.frame(raw, optional = TRUE)
    }
    bvalue <- if (missing(bound)) {
        ~1
    } else {
        eval(substitute(bound), raw, caller)
    }
    estimated <- inherits(bvalue, "formula")
    if (
        !estimated &&
            (!is.numeric(bvalue) ||
                !length(bvalue) ||
                any(!is.finite(bvalue)) ||
                any(bvalue <= 0))
    ) {
        stop(
            "Fixed bounds must be positive finite numeric values.",
            call. = FALSE
        )
    }
    if (
        !estimated &&
            length(bvalue) > 1L &&
            (!is.data.frame(raw) || length(bvalue) != nrow(raw))
    ) {
        stop(
            "A fixed-bound vector must match the original data rows.",
            call. = FALSE
        )
    }
    if (
        estimated &&
            (length(bvalue) != 2L || attr(terms(bvalue), "intercept") != 1L)
    ) {
        stop(
            "The log-bound equation must be one-sided and include an intercept.",
            call. = FALSE
        )
    }
    if (
        udist == "uniform" &&
            (!inherits(uhet, "formula") ||
                length(uhet) != 2L ||
                length(all.vars(uhet)) ||
                attr(terms(uhet), "intercept") != 1L)
    ) {
        stop(
            "Uniform uses B as its sole endpoint; uhet must be ~1.",
            call. = FALSE
        )
    }
    if (
        !parent$location &&
            (!inherits(muhet, "formula") ||
                length(muhet) != 2L ||
                length(all.vars(muhet)))
    ) {
        stop("muhet requires a location family.", call. = FALSE)
    }
    prep <- .sfa_lcm_prepare(
        formula,
        muhet,
        uhet,
        vhet,
        ~1,
        raw,
        cl,
        caller,
        udist,
        scaling,
        wscale,
        S,
        logDepVar,
        extra = if (estimated) {
            list(bvalue)
        } else {
            list()
        }
    )
    init <- .sfa_lcm_initial(prep, separation = 0, printInfo = printInfo)
    prep <- init$spec
    c <- prep$classes[[1L]]
    bd <- if (estimated) {
        prep$extra[[1L]]
    } else {
        NULL
    }
    layout <- .sfa_bie_layout(c, bd, estimated)
    ix <- layout$index
    M <- c$matrices
    if (scaling) {
        M$uHvar <- M$uHvar[,
            -which(colnames(M$uHvar) == "(Intercept)"),
            drop = FALSE
        ]
    }
    M$Bvar <- if (estimated) {
        bd$matrix
    } else {
        matrix(0, length(prep$Yvar), 0)
    }
    fixed <- if (estimated) {
        rep(0, length(prep$Yvar))
    } else if (length(bvalue) == 1L) {
        rep(log(bvalue), length(prep$Yvar))
    } else {
        log(bvalue[prep$rowIndex])
    }
    if (length(layout$names) > sum(prep$wHvar > 0)) {
        stop(
            "More coefficients than positive-weight observations.",
            call. = FALSE
        )
    }
    object <- list(
        bieVersion = 1L,
        call = cl,
        udist = udist,
        scaling = scaling,
        S = as.integer(S),
        logDepVar = logDepVar,
        index = ix,
        matrices = M,
        y = prep$Yvar,
        fitWeights = prep$wHvar,
        fixedLogBound = fixed,
        fixedBound = if (!estimated) bvalue else NULL,
        estimatedBound = estimated,
        boundDesign = bd,
        formula = c$formula,
        modelInfo = c$modelInfo,
        modelData = prep$modelData,
        rowIndex = prep$rowIndex,
        parentSpec = parent,
        grid = .sfa_bie_grid(ctl),
        intControl = ctl,
        nParm = length(layout$names),
        Nobs = length(prep$Yvar),
        nXvar = c$nXvar,
        nuZUvar = if (udist == "uniform") 0L else ncol(M$uHvar),
        nvZVvar = c$nvZVvar,
        nmuZUvar = c$nmuZUvar
    )
    p <- c(init$par[layout$keep], rep(0, length(ix$bound)))
    names(p) <- layout$names
    if (estimated) {
        ols <- lm.wfit(M$Xvar, object$y, object$fitWeights)
        B0 <- max(sqrt(mean(ols$residuals[object$fitWeights > 0]^2)) * 3, 0.1)
        p[ix$bound[which(colnames(M$Bvar) == "(Intercept)")]] <- log(B0)
    }
    normalize <- function(v) .sfa_align_start(v, layout$names)
    if (!is.null(start)) {
        p <- normalize(start)
    }
    if (!is.null(startList)) {
        if (!is.list(startList) || !length(startList)) {
            stop("startList must be nonempty.", call. = FALSE)
        }
        startList <- lapply(startList, normalize)
        p <- startList[[1L]]
    }
    history <- list()
    level <- 0L
    if (ctl$adaptive) {
        a <- .sfa_bie_accuracy(object, p, ctl)
        object$grid <- a$grid
        level <- a$grid$level
        history$initial <- a$history
    }
    sequence <- .sfa_stage_sequence(
        method,
        itermax,
        optimSequence,
        opt$parscale,
        opt$parscale_method,
        length(p)
    )
    fits <- .sfa_lcm_rng(seed, {
        starts <- startList %||%
            c(
                list(p),
                lapply(seq_len(nStarts - 1L), function(j) {
                    stats::setNames(
                        p +
                            rnorm(
                                length(p),
                                sd = startJitter * pmax(abs(p), 0.25)
                            ),
                        names(p)
                    )
                })
            )
        lapply(starts, function(v) {
            b <- .sfa_bie_backend(object, v)
            on.exit(b$free(), add = TRUE)
            tryCatch(.sfa_run_stages(b, v, sequence, opt), error = function(e) {
                list(error = conditionMessage(e), startVal = v)
            })
        })
    })
    values <- vapply(
        fits,
        function(f) {
            if (is.null(f$error) && is.finite(f$loglik)) {
                f$loglik
            } else {
                -Inf
            }
        },
        numeric(1)
    )
    success <- vapply(fits, function(f) isTRUE(f$mleObj$success), logical(1))
    best <- .sfa_best_start(values, success)
    result <- fits[[best]]
    accuracy <- NA
    refits <- 0L
    if (ctl$final) {
        repeat {
            a <- .sfa_bie_accuracy(
                object,
                result$mlParam,
                ctl,
                max(
                    0L,
                    object$grid$level -
                        1L
                )
            )
            history[[paste0("final", refits)]] <- a$history
            if (a$passed && a$grid$level <= object$grid$level) {
                accuracy <- TRUE
                break
            }
            if (
                ctl$adaptive &&
                    a$grid$level > object$grid$level &&
                    refits < ctl$max_refits
            ) {
                object$grid <- a$grid
                b <- .sfa_bie_backend(object, result$mlParam)
                result <- tryCatch(
                    .sfa_run_stages(b, result$mlParam, sequence, opt),
                    finally = b$free()
                )
                refits <- refits + 1L
                next
            }
            accuracy <- FALSE
            break
        }
    }
    b <- .sfa_bie_backend(object, result$mlParam)
    on.exit(b$free(), add = TRUE)
    scores <- attr(b$obs_fun(result$mlParam), "gradient")
    H <- result$hessian
    V <- .sfa_endo_information(H)
    information_valid <- isTRUE(attr(V, "valid"))
    dimnames(V) <- rep(list(names(p)), 2L)
    object$mlParam <- result$mlParam
    object$startVal <- result$startVal
    object$mlLoglik <- result$loglik
    object$gradient <- result$gradient
    object$gradientNorm <- sqrt(sum(result$gradient^2))
    object$gradL_OBS <- scores
    object$hessianAD <- H
    object$invHessian <- V
    object$informationValid <- information_valid
    object$mleObj <- result$mleObj
    object$convergenceDiagnostics <- result$mleObj$convergenceDiagnostics
    object$accuracyPassed <- accuracy
    object$accuracyHistory <- history
    object$accuracyRefits <- refits
    object$inferenceReady <- isTRUE(result$mleObj$success) &&
        information_valid &&
        !(ctl$require &&
            identical(accuracy, FALSE))
    object$convergenceDiagnostics$inference_ready <- object$inferenceReady
    object$intRuleUsed <- "bounded-de"
    object$intInfo <- list(
        rule = "bounded-de",
        grid = object$grid,
        accuracy = list(
            passed = accuracy,
            required = ctl$require,
            refits = refits,
            history = history
        )
    )
    object$optimSequence <- sequence
    object$optim_stages <- result$optim_stages
    object$startDiagnostics <- data.frame(
        start = seq_along(fits),
        initial_logLik = values,
        logLik = values,
        success = success,
        selected = seq_along(fits) == best
    )
    object$startDiagnostics$logLik[best] <- result$loglik
    object$startDiagnostics$success[best] <- isTRUE(result$mleObj$success)
    object$startDiagnostics$refined <- seq_along(fits) == best & refits > 0L
    object$startDiagnostics$error <- vapply(
        fits,
        function(f) f$error %||% "",
        character(1)
    )
    object$bestStart <- best
    object$optType <- paste(toupper(tail(sequence, 1L)[[1L]]$method), "max.")
    object$optStatus <- result$mleObj$message %||% ""
    object$nIter <- result$mleObj$iterations %||% NA_integer_
    object$dataTable <- object$modelData
    object$dataTable$weights <- object$fitWeights
    object$dataTable$mlFitted <- drop(M$Xvar %*% object$mlParam[ix$beta])
    object$dataTable$mlResiduals <- object$y - object$dataTable$mlFitted
    object$dataTable$logL_OBS <- as.numeric(b$obs_fun(object$mlParam, FALSE))
    object$mlDate <- format(Sys.time(), "Model estimated on %Y-%m-%d %H:%M")
    object$hessianType <- "Analytic Hessian"
    object$optimizerControl <- optimizerControl
    object$Nodes <- Nodes
    object$deAdaptive <- deAdaptive <- ctl$adaptive
    object$printInfo <- printInfo
    if (!estimated) {
        object$modelData$.sfa_bie_bound <- exp(fixed)
    }
    object$dataTable$.sfa_bie_bound <- if (!estimated) exp(fixed) else NULL
    object$refitSpec <- .sfa_refit_record("sfabiecross", environment())
    class(object) <- c("sfabiecross", "sfacross")
    object$likelihoodDomain <- .sfa_likelihood_domain(object)
    if (opt$warn_nonconvergence && !object$inferenceReady) {
        warning(
            "Bounded frontier checks did not pass; inspect convergence, information and integration diagnostics.",
            call. = FALSE
        )
    }
    object
}

# print.sfabiecross ----------
#' @rdname summary
#' @export
print.sfabiecross <- function(x, ...) {
    cat(
        "Bounded-inefficiency stochastic frontier (",
        x$udist,
        "); ",
        if (x$estimatedBound) {
            "estimated log bound"
        } else {
            "fixed bound"
        },
        "\n",
        sep = ""
    )
    cat("Call:\n")
    print(x$call)
    cat("\nLog likelihood:", format(x$mlLoglik), "; parameters:", x$nParm, "\n")
    print(x$mlParam)
    cat(
        "Checked convergence:",
        isTRUE(x$mleObj$success),
        "; final grid accuracy:",
        if (is.na(x$accuracyPassed)) {
            "not checked"
        } else {
            x$accuracyPassed
        },
        "\n"
    )
    invisible(x)
}
