################################################################################
#
# R functions for the sfaR package
# Internal endogenous-frontier functions
#
################################################################################

# ==============================================================================
# 1. Specification, validation and execution controls ----------
# ==============================================================================

# Validate uniquely named controls for their intended scope ----------
.sfa_endo_controls <- function(x, allowed, name) {
    if (
        !is.list(x) ||
            (length(x) &&
                (is.null(names(x)) ||
                    anyNA(names(x)) ||
                    any(!nzchar(names(x))) ||
                    anyDuplicated(names(x))))
    ) {
        stop("'", name, "' must be a uniquely named list.", call. = FALSE)
    }
    bad <- setdiff(names(x), allowed)
    if (length(bad)) {
        stop(
            "Unknown or inapplicable ",
            name,
            " fields: ",
            paste(bad, collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    x
}

# Require the endogenous-frontier object schema ----------
.sfa_endo_require <- function(object) {
    if (
        !inherits(object, "sfaendocross") || !identical(object$endoVersion, 3L)
    ) {
        stop(
            "Refit with sfaendocross(): an incompatible endogenous-frontier object was supplied.",
            call. = FALSE
        )
    }
    invisible(object)
}

# Reject unused method arguments ----------
.sfa_endo_unused <- function(...) {
    x <- list(...)
    if (length(x)) {
        stop(
            "Unused arguments: ",
            paste(names(x), collapse = ", "),
            call. = FALSE
        )
    }
}

# Evaluate a seeded refit while ----------
.sfa_endo_rng <- function(seed, fun) {
    .sfa_lcm_rng(seed, fun())
}


# ==============================================================================
# 2. Model designs, responses and prediction data ----------
# ==============================================================================

# Build or restore one equation design ----------
.sfa_endo_design <- function(form, data, trained = NULL) {
    tt <- if (is.null(trained)) {
        stats::terms(form)
    } else {
        .sfa_prediction_terms(form, trained$terms)
    }
    if (!is.null(trained)) {
        required <- intersect(all.vars(tt), trained$rawnames %||% all.vars(tt))
        missing <- setdiff(required, names(data))
        if (length(missing)) {
            stop(
                "Missing prediction variables: ",
                paste(missing, collapse = ", "),
                call. = FALSE
            )
        }
    }
    mf <- stats::model.frame(
        tt,
        data,
        na.action = stats::na.pass,
        xlev = if (!is.null(trained)) trained$xlevels else NULL
    )
    if (!all(.sfa_complete(mf))) {
        stop(
            "The endogeneity equation contains missing or nonfinite values.",
            call. = FALSE
        )
    }
    X <- stats::model.matrix(
        tt,
        mf,
        contrasts.arg = if (!is.null(trained)) trained$contrasts else NULL
    )
    if (!is.null(trained) && !identical(colnames(X), trained$columns)) {
        stop(
            "The endogeneity prediction design differs from its fitted design.",
            call. = FALSE
        )
    }
    list(
        X = X,
        terms = attr(mf, "terms"),
        xlevels = stats::.getXlevels(tt, mf),
        columns = colnames(X),
        contrasts = attr(X, "contrasts"),
        rawnames = names(data)
    )
}

# Rebuild all predictor matrices with their fitted constants ----------
.sfa_endo_matrices <- function(object, data) {
    out <- lapply(names(object$designs), function(nm) {
        .sfa_endo_design(object$formulas[[nm]], data, object$designs[[nm]])$X
    })
    names(out) <- names(object$designs)
    missing <- setdiff(object$endogenousNames, names(data))
    if (length(missing)) {
        stop(
            "Missing endogenous prediction variables: ",
            paste(missing, collapse = ", "),
            call. = FALSE
        )
    }
    out$D <- as.matrix(data[object$endogenousNames])
    if (any(!is.finite(out$D))) {
        stop("Endogenous prediction values must be finite.", call. = FALSE)
    }
    out
}

# Evaluate the modeled response ----------
.sfa_endo_response <- function(object, data) {
    f <- object$formula
    f[[3L]] <- 1
    tt <- .sfa_prediction_terms(f, object$responseTerms)
    y <- stats::model.response(
        stats::model.frame(tt, data, na.action = stats::na.pass),
        "numeric"
    )
    if (length(y) != nrow(data) || any(!is.finite(y))) {
        stop(
            "Conditional prediction requires finite observed responses.",
            call. = FALSE
        )
    }
    as.numeric(y)
}

# Prepare retained or supplied observations ----------
.sfa_endo_data <- function(object, newData = NULL, response = FALSE) {
    .sfa_endo_require(object)
    data <- newData %||% object$modelData
    if (!is.data.frame(data) || !nrow(data)) {
        stop("'newData' must be a nonempty data frame.", call. = FALSE)
    }
    list(
        data = data,
        M = .sfa_endo_matrices(object, data),
        y = if (response) .sfa_endo_response(object, data) else NULL
    )
}


# ==============================================================================
# 3. Parameter blocks and conditional model components ----------
# ==============================================================================

# Create nonoverlapping coefficient blocks ----------
.sfa_endo_layout <- function(
    M,
    endo,
    spec = .sfacross_family("hnormal"),
    scaling = FALSE
) {
    nx <- ncol(M$X)
    nu <- ncol(M$U)
    nw <- ncol(M$W)
    q <- ncol(M$Q)
    m <- ncol(M$D)
    at <- 0L
    take <- function(n) {
        v <- at + seq_len(n)
        at <<- at + n
        v
    }
    ix <- list(
        beta = take(nx),
        location = integer(),
        tau = integer(),
        cu = integer(),
        shape = integer()
    )
    if (scaling) {
        ix$delta <- take(nu - 1L)
        ix$tau <- take(1L)
        ix$cu <- take(1L)
    } else {
        if (spec$location) {
            ix$location <- take(ncol(M$A))
        }
        ix$delta <- take(nu)
    }
    ix$phi <- take(nw)
    ix$shape <- take(length(spec$shape))
    ix$front <- seq_len(at)
    ix$eta <- take(m)
    ix$rf <- take(q * m)
    ix$chol <- take(m * (m + 1L) / 2L)
    ix$theta <- c(ix$front, ix$eta)
    ix$lambda <- c(ix$rf, ix$chol)
    pairs <- do.call(
        rbind,
        lapply(seq_len(m), function(i) cbind(row = i, col = seq_len(i)))
    )
    labels <- c(
        colnames(M$X),
        if (scaling) {
            c(paste0("Zscale_", colnames(M$U)[-1L]), "tau", "cu")
        } else {
            c(
                if (spec$location) paste0("Zmu_", colnames(M$A)),
                paste0("Zu_", colnames(M$U))
            )
        },
        paste0("Zw_", colnames(M$W)),
        spec$shape,
        paste0("eta[", endo, "]"),
        unlist(
            lapply(endo, function(d) paste0("RF[", d, "]::", colnames(M$Q))),
            use.names = FALSE
        ),
        vapply(
            seq_len(nrow(pairs)),
            function(j) {
                paste0(
                    if (pairs[j, 1] == pairs[j, 2]) "logL[" else "L[",
                    endo[pairs[j, 1]],
                    ",",
                    endo[pairs[j, 2]],
                    "]"
                )
            },
            ""
        )
    )
    ix$names <- make.unique(labels)
    ix$pairs <- pairs
    ix$scaling <- scaling
    ix$family <- spec$name
    ix$noiseIntercept <- match("(Intercept)", colnames(M$W))
    ix$uIntercept <- match("(Intercept)", colnames(M$U))
    ix$shapeBounds <- if (spec$numeric) {
        switch(spec$name, weibull = log(c(.05, 50)), c(-20, 20))
    } else {
        c(-Inf, Inf)
    }
    ix
}

# Unpack reduced-form coefficients and a covariance factor ----------
.sfa_endo_unpack <- function(par, ix, m, q) {
    L <- matrix(0, m, m)
    value <- par[ix$chol]
    diag <- ix$pairs[, 1] == ix$pairs[, 2]
    value[diag] <- exp(value[diag])
    L[ix$pairs] <- value
    list(Pi = matrix(par[ix$rf], q, m), L = L, Omega = tcrossprod(L))
}

# Evaluate the control function and conditional variance predictors ----------
.sfa_endo_parts <- function(par, M, ix) {
    z <- .sfa_endo_unpack(par, ix, ncol(M$D), ncol(M$Q))
    z$R <- M$D - M$Q %*% z$Pi
    z$frontier <- drop(M$X %*% par[ix$beta])
    z$scale <- drop(
        (if (isTRUE(ix$scaling)) M$U[, -1L, drop = FALSE] else M$U) %*%
            par[ix$delta]
    )
    z$Wu <- if (isTRUE(ix$scaling)) par[ix$cu] + 2 * z$scale else z$scale
    z$mu <- if (isTRUE(ix$scaling)) {
        par[ix$tau] * exp(z$scale)
    } else if (length(ix$location)) {
        drop(M$A %*% par[ix$location])
    } else {
        rep(0, nrow(M$X))
    }
    z$Ww <- drop(M$W %*% par[ix$phi])
    z$phi0 <- par[ix$phi[ix$noiseIntercept]]
    z$rawControl <- drop(z$R %*% par[ix$eta])
    z$correction <- exp((z$Ww - z$phi0) / 2) * z$rawControl
    z
}

# Check finite coefficients ----------
.sfa_endo_valid <- function(p, ix) {
    all(is.finite(p)) &&
        (!length(ix$shape) ||
            all(
                p[ix$shape] > ix$shapeBounds[1L] &
                    p[ix$shape] < ix$shapeBounds[2L]
            ))
}

# Select a named parameter block ----------
.sfa_endo_block <- function(object, block) {
    .sfa_endo_require(object)
    block <- match.arg(
        block,
        c(
            "all",
            "frontier",
            "location",
            "scale",
            "noise",
            "shape",
            "correction",
            "reduced",
            "covariance"
        )
    )
    switch(
        block,
        all = seq_along(object$mlParam),
        frontier = object$index$beta,
        scale = c(object$index$delta, object$index$cu),
        noise = object$index$phi,
        location = c(object$index$location, object$index$tau),
        shape = object$index$shape,
        correction = object$index$eta,
        reduced = object$index$rf,
        covariance = object$index$chol
    )
}


# ==============================================================================
# 4. Likelihood evaluation, TMB and integration backends ----------
# ==============================================================================

# Independently evaluate the weighted Gaussian ----------
.sfa_endo_reference <- function(
    par,
    M,
    ix,
    y,
    weights,
    S,
    component = 0L,
    engine = NULL
) {
    n <- length(y)
    keep <- which(weights > 0)
    answer <- numeric(n)
    z <- .sfa_endo_parts(par, M, ix)
    if (
        !.sfa_endo_valid(par, ix) ||
            any(!is.finite(c(z$L, z$correction[keep]))) ||
            any(diag(z$L) <= 0)
    ) {
        answer[keep] <- -Inf
        return(answer)
    }
    if (component != 2L) {
        if (is.null(engine)) {
            if (ix$family != "hnormal") {
                stop("A family likelihood engine is required.", call. = FALSE)
            }
            conditional <- chalfnormlike(
                par[ix$front],
                ncol(M$X),
                ncol(M$U),
                ncol(M$W),
                y[keep] - z$correction[keep],
                M$X[keep, , drop = FALSE],
                M$U[keep, , drop = FALSE],
                M$W[keep, , drop = FALSE],
                weights[keep],
                S,
                gradient = FALSE
            )
            answer[keep] <- as.numeric(conditional)
        } else {
            args <- engine$obs_args
            args$Xvar <- M$X
            args$uHvar <- M$U
            args$vHvar <- M$W
            args$S <- S
            if (!is.null(M$A)) {
                args$muHvar <- M$A
            }
            for (nm in c("Xvar", "uHvar", "vHvar", "muHvar")) {
                if (!is.null(args[[nm]])) args[[nm]][weights == 0, ] <- 0
            }
            # Keep every SL row index and draw block aligned;
            # sanitize excluded rows.
            args$Yvar <- y - z$correction
            args$Yvar[weights == 0] <- 0
            args$wHvar <- weights
            f <- get(engine$obs_name, mode = "function")
            if ("gradient" %in% names(formals(f))) {
                args$gradient <- FALSE
            }
            answer <- as.numeric(do.call(
                f,
                c(list(parm = unname(par[ix$front])), args)
            ))
        }
    }
    if (component != 1L) {
        standardized <- forwardsolve(z$L, t(z$R[keep, , drop = FALSE]))
        rf <- -ncol(M$D) *
            .HALF_LOG2PI -
            sum(log(diag(z$L))) -
            colSums(standardized^2) / 2
        answer[keep] <- answer[keep] + weights[keep] * rf
    }
    answer[weights == 0] <- 0
    answer
}

# Prepare ordinary-frontier arguments ----------
.sfa_endo_args <- function(
    object,
    M = object$matrices,
    y = object$y,
    weights = object$fitWeights
) {
    args <- list(
        nXvar = ncol(M$X),
        nuZUvar = ncol(M$U),
        nvZVvar = ncol(M$W),
        Xvar = M$X,
        uHvar = M$U,
        vHvar = M$W,
        Yvar = as.numeric(y),
        wHvar = weights,
        S = object$S
    )
    if (object$spec$location && !object$scaling) {
        args$muHvar <- M$A
        args$nmuZUvar <- ncol(M$A)
    }
    args
}

# Freeze the selected family backend, quadrature data ----------
.sfa_endo_engine <- function(object, p, integration = object$integration) {
    z <- .sfa_endo_parts(p, object$matrices, object$index)
    args <- .sfa_endo_args(object, y = object$y - z$correction)
    zero <- object$fitWeights == 0
    for (nm in c("Xvar", "uHvar", "vHvar", "muHvar")) {
        if (!is.null(args[[nm]])) args[[nm]][zero, ] <- 0
    }
    args$Yvar[zero] <- 0
    b <- .sfa_backend_fixed(
        object$spec,
        p[object$index$front],
        args,
        integration,
        c(-20, 20),
        c(-20, 20)
    )
    on.exit(.sfa_order_free(b))
    native <- b$ad$obj_tot$env$data
    attr(native, "check.passed") <- NULL
    list(
        data = native,
        obs_name = b$obs_name,
        obs_args = b$obs_args,
        intInfo = b$intInfo,
        intRuleUsed = b$intRule
    )
}

# Construct complete TMB tapes ----------
.sfa_endo_backend <- function(object, par, component = 0L) {
    M <- object$matrices
    ix <- object$index
    engine <- object$engine %||% .sfa_endo_engine(object, par)
    current <- .sfa_endo_args(object)
    for (nm in names(current)) {
        value <- current[[nm]]
        if (is.matrix(value)) {
            value[object$fitWeights == 0, ] <- 0
        }
        if (nm == "Yvar") {
            value[object$fitWeights == 0] <- 0
        }
        engine$data[[nm]] <- value
        engine$obs_args[[nm]] <- value
    }
    attr(engine$data, "check.passed") <- NULL
    data <- list(
        model = "sfaendoLikelihood",
        frontier_data = list(engine$data),
        y = object$y,
        weights = object$fitWeights,
        nFront = as.integer(length(ix$front)),
        phiStart = as.integer(ix$phi[1L] - 1L),
        noiseIntercept = as.integer(ix$noiseIntercept - 1L),
        component = as.integer(component),
        X = M$X,
        W = M$W,
        Q = M$Q,
        D = M$D
    )
    raw <- sfaMakeAD(data, par)
    jac <- NULL
    freed <- FALSE
    ad <- raw
    ad$value_tot <- function(p) {
        if (.sfa_endo_valid(p, ix)) raw$value_tot(p) else -Inf
    }
    ad$grad_tot <- function(p) {
        if (.sfa_endo_valid(p, ix)) {
            raw$grad_tot(p)
        } else {
            rep(NA_real_, length(p))
        }
    }
    ad$hess <- function(p) {
        if (.sfa_endo_valid(p, ix)) {
            raw$hess(p)
        } else {
            matrix(NA_real_, length(p), length(p))
        }
    }
    value <- function(p) {
        .sfa_endo_reference(
            p,
            M,
            ix,
            object$y,
            object$fitWeights,
            object$S,
            component,
            engine
        )
    }
    obs <- function(p) {
        v <- value(p)
        if (is.null(jac)) {
            jac <<- sfaMakeAD(data, par, ADREPORT = TRUE)
        }
        G <- if (.sfa_endo_valid(p, ix)) {
            as.matrix(jac$grad_tot(p))
        } else {
            matrix(0, length(v), length(p))
        }
        if (!identical(dim(G), c(length(v), length(p)))) {
            stop("Unexpected endogeneity score dimensions.", call. = FALSE)
        }
        attr(v, "gradient") <- G
        v
    }
    list(
        ad = ad,
        obs_fun = obs,
        obs_value = value,
        engine = engine,
        intInfo = engine$intInfo,
        free = function() {
            if (!freed) {
                TMB::FreeADFun(raw$obj_tot)
                if (!is.null(jac)) {
                    TMB::FreeADFun(jac$obj_tot)
                }
                freed <<- TRUE
            }
        }
    )
}

# Rebuild a complete endogeneity objective ----------
.sfa_endo_order_factory <- function(object, component) {
    force(object)
    force(component)
    key <- .sfa_order_key(object$integration$rule)
    function(n, p) {
        changed <- object
        integration <- object$integration
        integration$control$order <- NULL
        integration$control[[key]] <- n
        changed$engine <- .sfa_endo_engine(changed, p, integration)
        .sfa_endo_backend(changed, p, component)
    }
}


# ==============================================================================
# 5. Initialization and estimator optimization ----------
# ==============================================================================

# Obtain exact weighted Gaussian reduced forms ----------
.sfa_endo_initial <- function(object) {
    M <- object$matrices
    ix <- object$index
    w <- object$fitWeights
    n <- sum(w > 0)
    q <- ncol(M$Q)
    m <- ncol(M$D)
    rf <- stats::lm.wfit(M$Q, M$D, w)
    Pi <- matrix(rf$coefficients, q, m)
    R <- M$D - M$Q %*% Pi
    if (qr(R[w > 0, , drop = FALSE] * sqrt(w[w > 0]))$rank < m) {
        stop(
            paste0(
                "Reduced-form residual covariance is singular; ",
                "check instruments and endogenous variables."
            ),
            call. = FALSE
        )
    }
    Omega <- crossprod(R * sqrt(w)) / sum(w)
    L <- tryCatch(t(chol(Omega)), error = function(e) {
        stop("Reduced-form covariance is not positive definite.", call. = FALSE)
    })
    A <- cbind(M$X, R)
    augmented <- stats::lm.wfit(A, object$y, w)
    if (augmented$rank < ncol(A)) {
        if (ncol(M$W) == 1L) {
            stop(
                "The augmented mean is rank deficient: excluded instruments do not identify the endogenous frontier coefficients.",
                call. = FALSE
            )
        }
        initial <- stats::lm.wfit(M$X, object$y, w)
        beta <- initial$coefficients
        eta <- rep(0, m)
        resid <- initial$residuals
    } else {
        beta <- augmented$coefficients[seq_len(ncol(M$X))]
        eta <- tail(augmented$coefficients, m)
        resid <- augmented$residuals
    }
    meanr <- stats::weighted.mean(resid, w)
    m2 <- stats::weighted.mean((resid - meanr)^2, w)
    m3 <- stats::weighted.mean((resid - meanr)^3, w)
    if (!is.finite(m2) || m2 <= .Machine$double.eps) {
        stop(
            "Initial conditional residuals have no usable variance.",
            call. = FALSE
        )
    }
    c3 <- sqrt(2 / pi) * (4 / pi - 1)
    vu <- if (object$S * m3 < 0) (-object$S * m3 / c3)^(2 / 3) else m2
    vu <- max(m2 * .05, min(vu, .9 * m2 / (1 - 2 / pi)))
    vw <- max(m2 * .05, m2 - (1 - 2 / pi) * vu)
    intercept <- match("(Intercept)", colnames(M$X))
    if (!is.na(intercept)) {
        beta[intercept] <- beta[intercept] + object$S * sqrt(2 * vu / pi)
    }
    p <- rep(0, length(ix$names))
    p[ix$beta] <- beta
    p[ix$eta] <- eta
    if (object$udist == "hnormal") {
        p[ix$delta[ix$uIntercept]] <- log(vu)
        p[ix$phi[ix$noiseIntercept]] <- log(vw)
    } else {
        args <- .sfa_endo_args(object, y = object$y - drop(R %*% eta))
        mats <- args[intersect(
            c("Xvar", "uHvar", "vHvar", "muHvar"),
            names(args)
        )]
        cls <- list(
            spec = object$spec,
            scaling = object$scaling,
            nXvar = ncol(M$X),
            nuZUvar = ncol(M$U),
            nvZVvar = ncol(M$W),
            nmuZUvar = if (object$spec$location && !object$scaling) {
                ncol(M$A)
            } else {
                0L
            },
            matrices = mats,
            index = seq_along(ix$front)
        )
        seedSpec <- list(
            classes = list(cls),
            K = 1L,
            nParm = length(ix$front),
            parnames = ix$names[ix$front],
            Yvar = args$Yvar,
            wHvar = w,
            S = object$S
        )
        p[ix$front] <- .sfa_lcm_initial(seedSpec, separation = 0)$par
        if (
            object$udist == "foldednormal" &&
                length(ix$location) &&
                all(abs(p[ix$location]) < 1e-6)
        ) {
            p[ix$location[1L]] <- .2 * sqrt(vu)
        }
        if (
            length(ix$shape) &&
                any(
                    p[ix$shape] <= ix$shapeBounds[1L] |
                        p[ix$shape] >= ix$shapeBounds[2L]
                )
        ) {
            p[ix$shape] <- 0
        }
    }
    p[ix$rf] <- as.vector(Pi)
    v <- L[ix$pairs]
    diag <- ix$pairs[, 1] == ix$pairs[, 2]
    v[diag] <- log(v[diag])
    p[ix$chol] <- v
    names(p) <- ix$names
    excluded <- object$excludedColumns
    reduced <- if (length(excluded)) M$Q[, -excluded, drop = FALSE] else M$Q
    reducedFit <- stats::lm.wfit(reduced, M$D, w)
    sse <- colSums(R^2 * w)
    sse0 <- colSums(as.matrix(reducedFit$residuals)^2 * w)
    diagnostics <- data.frame(
        variable = object$endogenousNames,
        partialR2 = pmax(0, 1 - sse / sse0),
        F = pmax(0, (sse0 - sse) / length(excluded)) / (sse / (n - q)),
        numeratorDf = length(excluded),
        denominatorDf = n - q,
        row.names = NULL
    )
    notes <- .sfa_initial_skew_note(resid[w > 0], object$S)
    .sfa_initial_report(
        notes,
        object$control$printInfo,
        "Endogenous-frontier initialization"
    )
    list(
        par = p,
        Pi = Pi,
        Omega = Omega,
        L = L,
        residuals = R,
        diagnostics = diagnostics,
        notes = notes
    )
}

# Optimize a selected block ----------
.sfa_endo_optimize <- function(
    object,
    backend,
    start,
    active = seq_along(start),
    itermax = object$itermax
) {
    fill <- function(x) {
        p <- start
        p[active] <- x
        p
    }
    small <- list(
        ad = list(
            value_tot = function(x) backend$ad$value_tot(fill(x)),
            grad_tot = function(x) backend$ad$grad_tot(fill(x))[active],
            hess = function(x) {
                backend$ad$hess(fill(x))[active, active, drop = FALSE]
            }
        ),
        obs_fun = function(x) {
            v <- backend$obs_fun(fill(x))
            attr(v, "gradient") <- attr(v, "gradient")[, active, drop = FALSE]
            v
        }
    )
    selectScale <- function(x) {
        if (!is.null(x) && length(x) == length(start) && length(x) > 1L) {
            x[active]
        } else {
            x
        }
    }
    stages <- object$optimSequence
    if (!is.null(stages)) {
        stages <- lapply(stages, function(s) {
            if (is.list(s) && "parscale" %in% names(s)) {
                s["parscale"] <- list(selectScale(s[[
                    "parscale",
                    exact = TRUE
                ]]))
            }
            if (is.list(s) && is.list(s$control)) {
                for (nm in c("lower", "upper")) {
                    if (!is.null(s$control[[nm]])) {
                        s$control[[nm]] <- selectScale(s$control[[nm]])
                    }
                }
            }
            s
        })
    }
    sequence <- .sfa_stage_sequence(
        object$method,
        itermax,
        stages,
        selectScale(object$control[["parscale", exact = TRUE]]),
        object$control$parscale_method,
        length(active)
    )
    opt <- object$control
    opt$message_context <- opt$message_context %||%
        if (object$estimator == "joint" && length(active) == length(start)) {
            "Joint endogenous frontier"
        } else {
            "Conditional endogenous frontier"
        }
    out <- .sfa_run_stages(small, start[active], sequence, opt)
    out$fullParam <- fill(out$mlParam)
    out$mlParam <- out$fullParam
    out
}

# Select, fit and verify the actual complete estimator ----------
.sfa_endo_fit <- function(object, start, auto) {
    component <- if (object$estimator == "joint") 0L else 1L
    ctl <- object$integration$control$order
    if (is.null(ctl)) {
        object$engine <- .sfa_endo_engine(object, start)
        backend <- .sfa_endo_backend(object, start, component)
    } else {
        make <- .sfa_endo_order_factory(object, component)
        initial <- object$integration$control[[.sfa_order_key(
            object$integration$rule
        )]]
        chosen <- .sfa_order_select(
            make(initial, start),
            initial,
            start,
            make,
            ctl
        )
        backend <- chosen$backend
        backend$order_runtime <- list(
            make = make,
            control = ctl,
            initial = chosen$diagnostics
        )
        object$engine <- backend$engine
    }
    if (identical(object$integration$rule, "de")) {
        frozen <- object$integration
        frozen$control$de <- object$engine$intInfo$de
        frozen$control$de$h <- object$engine$intInfo$h
        frozen$control$de$M <- object$engine$intInfo$M
        frozen$control$de$logt_max <- object$engine$intInfo$logt_max
        frozen$control$grid <- NULL
        geometry <- .sfa_de_geometry(frozen$control$de)
        domain <- if (.shape_specs[[object$udist]]$de_data == "t01")
            "unit" else "positive"
        make <- local({
            original <- object
            rule <- frozen
            g <- geometry
            d <- domain
            mode <- component
            function(p, kind) {
                changed <- original
                integration <- rule
                integration$control$de <- .sfa_de_probe(d, g, kind)
                integration$control$final <- FALSE
                changed$engine <- .sfa_endo_engine(changed, p, integration)
                .sfa_endo_backend(changed, p, mode)
            }
        })
        backend$de_runtime <- list(make = make,
            control = .sfa_de_check_control(object$control$gradtol),
            adaptive = object$deAdaptive %||% TRUE)
    }
    on.exit(.sfa_order_free(backend))
    object$initialConditional <- NULL
    p <- start
    if (auto && object$estimator == "joint" && object$control$warmStart) {
        warmObject <- object
        warmObject$control$warn_nonconvergence <- FALSE
        warmObject$control$message_context <- "Conditional warm start"
        warmBackend <- .sfa_endo_backend(warmObject, p, 1L)
        captured <- .sfa_initial_capture(.sfa_endo_optimize(
            warmObject,
            warmBackend,
            p,
            object$index$theta,
            min(200L, object$itermax)
        ))
        warmBackend$free()
        if (is.null(captured$error) && !is.null(captured$value$fullParam)) {
            p <- captured$value$fullParam
            object$initialConditional <- captured$value$optim_stages
        }
        notes <- c(
            captured$notes,
            if (!is.null(captured$error)) {
                paste(
                    "Conditional warm start failed; retained finite initial values:",
                    captured$error
                )
            }
        )
        .sfa_initial_report(
            notes,
            object$control$printInfo,
            "Conditional warm start"
        )
    }
    active <- if (object$estimator == "joint") {
        seq_along(p)
    } else {
        object$index$theta
    }
    run <- function(b, start, sequence, opt) {
        changed <- object
        changed$control <- opt
        .sfa_endo_optimize(changed, b, start, active)
    }
    sequence <- object$optimSequence %||%
        list(list(method = tolower(object$method), iterlim = object$itermax))
    fitted <- .sfa_fit_order(backend, p, sequence, object$control, run = run)
    backend <- fitted$backend
    engine <- backend$engine
    engine$intInfo <- backend$intInfo
    list(
        result = fitted$result,
        engine = engine,
        initialConditional = object$initialConditional
    )
}


# ==============================================================================
# 6. Information matrices and two-step estimating equations ----------
# ==============================================================================

# Invert a finite information matrix ----------
.sfa_endo_information <- function(H) {
    I <- -(H + t(H)) / 2
    e <- tryCatch(
        eigen(I, symmetric = TRUE, only.values = TRUE)$values,
        error = function(e) NA_real_
    )
    good <- all(is.finite(e)) && min(e) > 0
    V <- if (good) {
        tryCatch(solve(I), error = function(e) {
            matrix(NA_real_, nrow(H), ncol(H))
        })
    } else {
        matrix(NA_real_, nrow(H), ncol(H))
    }
    dimnames(V) <- dimnames(H)
    attr(V, "valid") <- good && all(is.finite(V))
    V
}

# Assemble full two-step estimating equations ----------
.sfa_endo_stacked <- function(
    p,
    conditional,
    reduced,
    ix,
    C = NULL,
    F = NULL,
    conditionalScores = NULL,
    reducedScores = NULL
) {
    if (is.null(C)) {
        C <- conditional$ad$hess(p)
    }
    if (is.null(F)) {
        F <- reduced$ad$hess(p)
    }
    if (is.null(conditionalScores)) {
        conditionalScores <- attr(conditional$obs_fun(p), "gradient")
    }
    if (is.null(reducedScores)) {
        reducedScores <- attr(reduced$obs_fun(p), "gradient")
    }
    P <- length(p)
    A <- matrix(0, P, P)
    A[ix$theta, ] <- -C[ix$theta, , drop = FALSE]
    A[ix$lambda, ix$lambda] <- -F[ix$lambda, ix$lambda, drop = FALSE]
    scores <- matrix(0, nrow(conditionalScores), P)
    scores[, ix$theta] <- conditionalScores[, ix$theta, drop = FALSE]
    scores[, ix$lambda] <- reducedScores[, ix$lambda, drop = FALSE]
    inv <- tryCatch(solve(A), error = function(e) matrix(NA_real_, P, P))
    V <- inv %*% crossprod(scores) %*% t(inv)
    dimnames(A) <- dimnames(V) <- list(names(p), names(p))
    colnames(scores) <- names(p)
    list(
        A = A,
        scores = scores,
        covariance = (V + t(V)) / 2,
        inverse = inv,
        condition = tryCatch(kappa(A, exact = TRUE), error = function(e) Inf)
    )
}


# ==============================================================================
# 7. Prior moments, conditional efficiency and AD derivatives ----------
# ==============================================================================

# Assemble a fitted ordinary-frontier ----------
.sfa_endo_child <- function(object, M, y, corrected = TRUE, data = NULL) {
    z <- .sfa_endo_parts(object$mlParam, M, object$index)
    args <- .sfa_endo_args(
        object,
        M,
        if (corrected) y - z$correction else y,
        rep(1, length(y))
    )
    mm <- args[intersect(
        c("Xvar", "uHvar", "vHvar", "muHvar", "Yvar"),
        names(args)
    )]
    child <- structure(
        list(
            udist = object$udist,
            scaling = object$scaling,
            mlParam = object$mlParam[object$index$front],
            nXvar = ncol(M$X),
            nuZUvar = ncol(M$U),
            nvZVvar = ncol(M$W),
            nmuZUvar = if (object$spec$location && !object$scaling) {
                ncol(M$A)
            } else {
                0L
            },
            nParm = length(object$index$front),
            Nobs = length(y),
            Ninit = length(y),
            S = object$S,
            logDepVar = TRUE,
            intRuleUsed = object$intRuleUsed,
            intInfo = object$intInfo,
            .sfacross_cache = mm
        ),
        class = "sfacross"
    )
    if (!is.null(data)) {
        keys <- c(
            "X",
            if (object$spec$location && !object$scaling) "A",
            "U",
            "W"
        )
        rhs <- lapply(keys, function(k) {
            .sfa_freeze_formula(
                object$formulas[[k]],
                object$designs[[k]]$terms
            )[[
                2L
            ]]
        })
        response <- tail(make.unique(c(names(data), ".sfa_endo_y")), 1L)
        data[[response]] <- args$Yvar
        f <- stats::as.formula(
            call(
                "~",
                as.name(response),
                Reduce(function(a, b) call("|", a, b), rhs)
            ),
            env = environment(object$formula)
        )
        child$formula <- Formula::Formula(f)
        child$dataTable <- data
        child$modelData <- data
    }
    child
}

# Evaluate prior moments using the same parameter ----------
.sfa_endo_prior <- function(object, M, efficiency = FALSE) {
    ix <- object$index
    view <- list(
        par = object$mlParam,
        spec = object$spec,
        matrices = list(uHvar = M$U, vHvar = M$W, muHvar = M$A),
        index = list(
            scale = ix$delta,
            noise = ix$phi,
            location = ix$location,
            tau = ix$tau,
            cu = ix$cu,
            shape = ix$shape
        )
    )
    view$integration <- .sfa_report_quadrature_context(list(
        intRuleUsed = object$intRuleUsed,
        intInfo = object$intInfo
    ))
    .sfa_report_moments(view, efficiency = efficiency)
}

# Evaluate native family predictions ----------
.sfa_endo_efficiency <- function(object, newData = NULL, level = .95) {
    prep <- .sfa_endo_data(object, newData, TRUE)
    level <- .sfa_level(level)
    z <- .sfa_endo_parts(object$mlParam, prep$M, object$index)
    child <- .sfa_endo_child(object, prep$M, prep$y, data = prep$data)
    # Raw posterior distances also apply to level models with negative fitted
    # means.
    out <- get(object$spec$eff, mode = "function")(child, level)
    if (object$udist == "uniform") {
        out$u <- out$u1
        out$teJLMS <- out$teJLMS1
        out$teBC <- out$teBC1
        out$teBC_reciprocal <- out$teBC1_reciprocal
    }
    if (!object$logDepVar) {
        out <- out[, !grepl("^te", names(out)), drop = FALSE]
    }
    out$correction <- z$correction
    out$uncorrectedResidual <- prep$y - z$frontier
    out$correctedResidual <- prep$y - z$frontier - z$correction
    rownames(out) <- rownames(prep$data)
    attr(
        out,
        "conditioning"
    ) <- "Observed response, endogenous variables and instrument design; fitted parameters fixed"
    attr(
        out,
        "intervalScope"
    ) <- "Latent posterior predictive intervals, not parameter confidence intervals"
    attr(out, "distribution") <- object$udist
    attr(out, "integration") <- object$intRuleUsed
    out
}

# Differentiate the shared family conditional mean ----------
.sfa_endo_driver_gradient <- function(object, M, y) {
    z <- .sfa_endo_parts(object$mlParam, M, object$index)
    n <- length(y)
    states <- cbind(y - z$frontier - z$correction, z$scale, z$Ww, z$mu)
    if (object$spec$numeric) {
        model <- .ucond_partial_model(
            object,
            .shape_specs[[object$udist]]$ucond_stem
        )
    } else {
        models <- c(
            hnormal = "sfacrossHnormalUcondPartial",
            exponential = "sfacrossExponormUcondPartial",
            rayleigh = "sfacrossRayleighUcondPartial",
            tnormal = "sfacrossTruncnormUcondPartial",
            foldednormal = "sfacrossFoldnormUcondPartial",
            uniform = "sfacrossUninormUcond",
            genexponential = "sfacrossGenexponormUcondPartial",
            tslaplace = "sfacrossTslnormUcondPartial",
            wexponential = "sfacrossWexponormUcondPartial",
            lindley = "sfacrossLindleynormUcondPartial"
        )
        model <- unname(models[object$udist])
        if (object$scaling) model <- "sfacrossTruncnormScaleUcondPartial"
    }
    data <- object$engine$data
    data$model <- model
    data$target <- 5L
    data$parmML <- unname(object$mlParam[object$index$front])
    data$Yvar <- y - z$correction
    data$epsilon_fixed <- states[, 1]
    data$Wv_fixed <- z$Ww
    if (object$scaling) {
        data$usca_fixed <- z$scale
    } else {
        data$Wu_fixed <- z$Wu
    }
    if (object$spec$location && !object$scaling) {
        data$mu_fixed <- z$mu
    }
    if (object$udist == "uniform") {
        data$score <- 1L
    }
    if (!is.null(data$N)) {
        data$N <- n
    }
    attr(data, "check.passed") <- NULL
    ad <- sfaMakeAD(data, states)
    on.exit(TMB::FreeADFun(ad$obj_tot))
    H <- matrix(as.numeric(ad$grad_tot(states)), n, 4L)
    h <- exp((z$Ww - z$phi0) / 2)
    G <- cbind(
        -H[, 1],
        H[, 2],
        H[, 3] - .5 * z$correction * H[, 1],
        -h * H[, 1],
        H[, 4]
    )
    colnames(G) <- c("frontier", "scale", "noise", "control", "location")
    G
}
