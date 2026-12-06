################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Shared reporting helpers.
# All indexing is on the fitted parameter scale
# ------------------------------------------------------------------------------

# Identify the fitted model type for reporting ----------
.sfa_report_kind <- function(object) {
    if (
        inherits(
            object,
            c(
                "sfalcmcross",
                "sfamixturecross",
                "summary.sfamixturecross",
                "lcmcross",
                "summary.sfalcmcross",
                "summary.lcmcross"
            )
        )
    ) {
        "lcm"
    } else if (
        inherits(object, c("sfaselectioncross", "summary.sfaselectioncross"))
    ) {
        "selection"
    } else {
        "cross"
    }
}

# Positive-weight observations contributing to the fitted likelihood ----------
.sfa_report_rows <- function(object) {
    data <- object$modelData %||% object$dataTable
    if (!is.data.frame(data)) {
        stop("The fitted object has no estimation data.", call. = FALSE)
    }
    at <- seq_len(nrow(data))
    if (
        .sfa_report_kind(object) == "selection" &&
            !identical(object$switchingVersion, 2L)
    ) {
        indicator <- object$selectionIndicator %||%
            all.vars(object$selectionF)[1L]
        if (
            !indicator %in% names(data) ||
                anyNA(data[[indicator]]) ||
                !all(
                    data[[indicator]] %in%
                        c(0, 1)
                )
        ) {
            stop(
                "The fitted selection indicator is missing or invalid.",
                call. = FALSE
            )
        }
        at <- which(data[[indicator]] == 1)
    }
    w <- object$dataTable$weights
    if (!is.null(w)) {
        if (
            length(w) != nrow(data) || any(!is.finite(w[at])) || any(w[at] < 0)
        ) {
            stop(
                "The fitted observation weights are incompatible with the data.",
                call. = FALSE
            )
        }
        at <- at[w[at] > 0]
    }
    at
}

# Component designs and parameter indices for consistent reporting ----------
.sfa_report_views <- function(object) {
    if (inherits(object, c("sfanlccross", "summary.sfanlccross"))) {
        .sfa_nlc_require(object)
    }
    if (!is.null(object$mixtureKind)) {
        .sfa_structured_object(object)
    }
    if (identical(object$switchingVersion, 2L)) {
        return(.sfa_switch_report_views(object))
    }
    if (identical(object$selectionVersion, 2L)) {
        return(.sfa_sel_report_views(object))
    }
    if (identical(object$lcmVersion, 2L)) {
        views <- .sfa_lcm_report_views(object)
        for (k in seq_along(views)) {
            views[[
                k
            ]]$integration <- .sfa_report_quadrature_context(object$classes[[
                k
            ]])
        }
        if (identical(object$mixtureKind, "nlc")) {
            remaining <- c(
                as.vector(object$membership),
                unlist(lapply(object$behavior, `[[`, "index"))
            )
            views <- views[seq.int(1L, object$nClasses, 2L)]
            for (j in seq_along(views)) {
                views[[j]]$class <- j
            }
            attr(views, "remaining") <- remaining
        }
        return(views)
    }
    kind <- .sfa_report_kind(object)
    at <- .sfa_report_rows(object)
    if (!length(at)) {
        stop(
            "No positive-weight likelihood observations are available.",
            call. = FALSE
        )
    }
    p <- object$mlParam
    if (!is.numeric(p) || length(p) != object$nParm || any(!is.finite(p))) {
        stop("The fitted parameter vector is invalid.", call. = FALSE)
    }
    K <- if (kind == "lcm") {
        .sfa_number(object$nClasses, "nClasses", 2, integer = TRUE)
    } else {
        1L
    }
    spec <- .sfacross_family(
        if (kind == "cross") {
            object$udist
        } else {
            "hnormal"
        },
        isTRUE(object$scaling)
    )
    if (kind == "cross") {
        prepared <- .sfa_post_matrices(object)
        mm <- prepared$.sfacross_cache
    } else {
        data <- object$dataTable[at, , drop = FALSE]
        mm <- stats::setNames(
            lapply(1:3, function(j) {
                stats::model.matrix(object$formula, data, rhs = j)
            }),
            c("Xvar", "uHvar", "vHvar")
        )
        at_mm <- seq_along(at)
    }
    if (kind == "cross") {
        at_mm <- at
    }
    mm <- lapply(mm, function(x) {
        if (is.matrix(x)) {
            x[at_mm, , drop = FALSE]
        } else {
            x[at_mm]
        }
    })
    expected <- c(
        object$nXvar,
        if (spec$location) object$nmuZUvar,
        object$nuZUvar,
        object$nvZVvar
    )
    actual <- vapply(
        mm[c("Xvar", if (spec$location) "muHvar", "uHvar", "vHvar")],
        ncol,
        integer(1)
    )
    if (!identical(as.integer(actual), as.integer(expected))) {
        stop(
            "Estimation designs do not match the fitted parameter layout.",
            call. = FALSE
        )
    }
    cursor <- 0L
    take <- function(n) {
        i <- cursor + seq_len(n)
        cursor <<- cursor + n
        i
    }
    views <- vector("list", K)
    for (j in seq_len(K)) {
        ix <- list(frontier = take(object$nXvar))
        if (isTRUE(object$scaling)) {
            ix$scale <- take(object$nuZUvar - 1L)
            ix$tau <- take(1L)
            ix$cu <- take(1L)
        } else {
            if (spec$location) {
                ix$location <- take(object$nmuZUvar)
            }
            ix$scale <- take(object$nuZUvar)
        }
        ix$noise <- take(object$nvZVvar)
        if (kind == "cross" && length(spec$shape)) {
            ix$shape <- take(length(spec$shape))
        }
        views[[j]] <- list(
            spec = spec,
            matrices = mm,
            index = ix,
            par = p,
            rows = at,
            class = j,
            integration = .sfa_report_quadrature_context(object)
        )
    }
    remaining <- if (kind == "lcm") {
        (K - 1L) * object$nZHvar
    } else if (kind == "selection") {
        1L
    } else {
        0L
    }
    if (cursor + remaining != length(p)) {
        stop("Unexpected fitted parameter count.", call. = FALSE)
    }
    attr(views, "remaining") <- cursor + seq_len(remaining)
    views
}

# Return fitted coefficients with consistent reporting names ----------
.sfa_report_coef <- function(object, views = NULL) {
    if (inherits(object, "sfabiecross")) {
        return(object$mlParam)
    }
    p <- object$mlParam
    if (.sfa_report_kind(object) == "cross") {
        if (is.null(views) && !is.null(names(p))) {
            spec <- .sfacross_family(object$udist, isTRUE(object$scaling))
            if (length(spec$shape)) {
                names(p)[
                    length(p) - length(spec$shape) + seq_along(spec$shape)
                ] <- spec$shape
            }
            names(p) <- make.unique(names(p))
            return(.sfa_bare_para(p))
        }
        if (is.null(views)) {
            views <- .sfa_report_views(object)
        }
        names(p) <- .sfa_parameter_names(
            views[[1L]]$matrices,
            views[[1L]]$spec,
            isTRUE(object$scaling)
        )
    } else if (is.null(names(p))) {
        names(p) <- names(object$startVal) %||% paste0("par", seq_along(p))
    }
    .sfa_bare_para(p)
}

# Validate the fitted covariance matrix with coefficient names ----------
.sfa_report_cov <- function(object, labels = names(.sfa_report_coef(object))) {
    V <- object$invHessian
    n <- length(object$mlParam)
    if (!is.matrix(V) || !is.numeric(V) || !identical(dim(V), c(n, n))) {
        stop(
            "The fitted covariance must be an nParm by nParm numeric matrix.",
            call. = FALSE
        )
    }
    raw <- names(object$mlParam)
    if (
        !is.null(raw) &&
            !anyDuplicated(raw) &&
            !is.null(rownames(V)) &&
            !is.null(colnames(V))
    ) {
        if (!setequal(raw, rownames(V)) || !setequal(raw, colnames(V))) {
            stop(
                "Covariance names do not match the fitted coefficients.",
                call. = FALSE
            )
        }
        V <- V[raw, raw, drop = FALSE]
    }
    dimnames(V) <- list(labels, labels)
    V
}

# Compute standard errors when covariance checks allow Wald inference ----------
.sfa_report_se <- function(V, information_valid = TRUE) {
    notes <- character()
    valid <- isTRUE(information_valid) &&
        all(is.finite(V)) &&
        isTRUE(all.equal(V, t(V), tolerance = 1e-08, check.attributes = FALSE))
    if (valid) {
        eig <- eigen(
            (V + t(V)) / 2,
            symmetric = TRUE,
            only.values = TRUE
        )$values
        valid <- min(eig) >= -1e-08 * max(abs(eig), .Machine$double.eps)
    }
    if (!valid) {
        se <- rep(NA_real_, nrow(V))
        notes <- if (isTRUE(information_valid)) {
            "Covariance is nonfinite, asymmetric, or not positive semidefinite; Wald inference is unavailable."
        } else {
            "Observed information is nonpositive or numerically ill conditioned; Wald inference is unavailable."
        }
    } else {
        se <- sqrt(pmax(diag(V), 0))
        se[diag(V) <= 0] <- NA_real_
        if (anyNA(se)) {
            notes <- "Some standard errors are nonpositive; their Wald statistics are unavailable."
        }
    }
    list(se = se, notes = notes)
}

# Coefficient table with std.
# er., Wald tests and optional intervals ----------
.sfa_report_table <- function(
    p,
    se,
    gradient = NULL,
    ci = FALSE,
    level = 0.95,
    df = Inf
) {
    z <- p / se
    pval <- if (is.finite(df) && df > 0) {
        2 * stats::pt(-abs(z), df)
    } else if (is.infinite(df)) {
        2 * stats::pnorm(-abs(z))
    } else {
        rep(NA_real_, length(p))
    }
    out <- cbind(Coefficient = p, `Std. Error` = se)
    if (ci) {
        q <- if (is.infinite(df)) {
            stats::qnorm((1 - level) / 2, lower.tail = FALSE)
        } else if (df > 0) {
            stats::qt((1 - level) / 2, df, lower.tail = FALSE)
        } else {
            NA_real_
        }
        out <- cbind(out, binf = p - q * se, bsup = p + q * se)
    }
    if (!is.null(gradient)) {
        out <- cbind(out, gradient = gradient)
    }
    out <- cbind(out, z, pval)
    colnames(out)[(ncol(out) - 1):ncol(out)] <- if (is.infinite(df)) {
        c("z value", "Pr(>|z|)")
    } else {
        c("t value", "Pr(>|t|)")
    }
    rownames(out) <- names(p)
    out
}

# Scale summaries and their Jacobian for delta-method inference ----------
# The extraPar names describe scale combinations, not Var(U).
# Their derivatives cover all heterogeneity columns and the scaling model.
.sfa_report_extra <- function(object, views = .sfa_report_views(object)) {
    p <- .sfa_report_coef(object, views)
    values <- numeric()
    jac <- matrix(numeric(), 0, length(p))
    for (v in views) {
        i <- v$index
        m <- v$matrices
        Du <- Dv <- matrix(0, nrow(m$uHvar), length(p))
        if (isTRUE(v$scaling %||% object$scaling)) {
            Z <- m$uHvar[, -1L, drop = FALSE]
            Wu <- p[i$cu] + 2 * drop(Z %*% p[i$scale])
            Du[, i$scale] <- 2 * Z
            Du[, i$cu] <- 1
        } else {
            Wu <- drop(m$uHvar %*% p[i$scale])
            Du[, i$scale] <- m$uHvar
        }
        Wv <- drop(m$vHvar %*% p[i$noise])
        Dv[, i$noise] <- m$vHvar
        A <- mean(exp(Wu))
        B <- mean(exp(Wv))
        dA <- colMeans(Du * exp(Wu))
        dB <- colMeans(Dv * exp(Wv))
        if (v$spec$name == "zero") {
            A <- 0
            dA[] <- 0
        }
        value <- c(
            sigmaSq = A + B,
            lambdaSq = A / B,
            sigmauSq = A,
            sigmavSq = B,
            sigma = sqrt(
                A +
                    B
            ),
            lambda = sqrt(A / B),
            sigmau = sqrt(A),
            sigmav = sqrt(B),
            gamma = A / (A + B)
        )
        G <- rbind(
            dA + dB,
            dA / B - A * dB / B^2,
            dA,
            dB,
            (dA + dB) / (2 * sqrt(A + B)),
            0.5 *
                sqrt(A / B) *
                (dA / A - dB / B),
            dA / (2 * sqrt(A)),
            dB / (2 * sqrt(B)),
            (B *
                dA -
                A *
                    dB) /
                (A + B)^2
        )
        if (v$spec$name == "zero") {
            G[c(6L, 7L), ] <- 0
        }
        if (length(views) > 1L) {
            names(value) <- paste0(names(value), v$class)
        }
        values <- c(values, value)
        jac <- rbind(jac, G)
    }
    if (identical(object$selectionVersion, 2L)) {
        for (k in seq_along(object$index$rho)) {
            derivative <- numeric(length(p))
            derivative[object$index$rho[k]] <- 1 - object$rho[k]^2
            label <- if (length(object$rho) == 1L) {
                "rho"
            } else {
                paste0("rho", c(1L, 0L)[k])
            }
            values <- c(values, stats::setNames(unname(object$rho[k]), label))
            jac <- rbind(jac, derivative)
        }
    }
    collision <- names(values) %in% names(p)
    names(values)[collision] <- paste0("derived_", names(values)[collision])
    names(values) <- tail(
        make.unique(c(names(p), names(values))),
        length(values)
    )
    dimnames(jac) <- list(names(values), names(p))
    list(value = values, jacobian = jac)
}

# Model structure, inefficiency distributions + noise specification ----------
.sfa_report_description <- function(object) {
    if (inherits(object, c("sfanlccross", "summary.sfanlccross"))) {
        .sfa_nlc_require(object)
    }
    if (identical(object$mixtureKind, "nlc")) {
        return(paste(
            "Nested latent-class frontier -",
            object$nTechnologies,
            "technologies; continuous laws:",
            paste(object$technologyDistributions, collapse = ", ")
        ))
    }
    if (!is.null(object$mixtureKind)) {
        return(paste(
            toupper(object$mixtureKind),
            "-",
            object$nClasses,
            "components:",
            paste(object$udist, collapse = ", ")
        ))
    }

    labels <- c(
        hnormal = "Half-normal",
        exponential = "Exponential",
        tnormal = "Truncated normal",
        foldednormal = "Folded normal",
        rayleigh = "Rayleigh",
        uniform = "Uniform",
        gamma = "Gamma",
        lognormal = "Lognormal",
        weibull = "Weibull",
        genexponential = "Generalized exponential",
        tslaplace = "Truncated skewed Laplace",
        wexponential = "Weighted exponential",
        lindley = "Lindley",
        nakagami = "Nakagami",
        invgauss = "Inverse Gaussian",
        birnsaun = "Birnbaum\u2013Saunders",
        gengamma = "Generalized Gamma",
        betaexpo = "Beta-exponential",
        gb2 = "GB2"
    )
    kind <- .sfa_report_kind(object)
    if (identical(object$lcmVersion, 2L)) {
        return(paste(
            object$nClasses,
            "latent classes:",
            paste(
                paste0(seq_len(object$nClasses), "=", object$udist),
                collapse = ", "
            )
        ))
    }
    if (kind == "lcm") {
        return(paste(
            object$nClasses,
            "latent classes; half-normal inefficiency / normal noise"
        ))
    }
    if (identical(object$switchingVersion, 2L)) {
        return(paste0(
            "Endogenous switching; regime 1: ",
            labels[[object$udist[1L]]],
            "; regime 0: ",
            labels[[object$udist[2L]]],
            " inefficiency / normal noise"
        ))
    }
    if (kind == "selection") {
        return(
            if (identical(object$selectionVersion, 2L)) {
                paste0(
                    "Sample selection; ",
                    labels[[object$udist]],
                    " inefficiency / normal noise"
                )
            } else {
                "Sample selection; half-normal inefficiency / normal noise"
            }
        )
    }
    paste0(
        labels[[.sfacross_family(object$udist)$name]],
        if (isTRUE(object$scaling)) {
            " (scaling)"
        },
        " inefficiency / normal noise"
    )
}

# Format the recorded integration methods and numerical settings ----------
.sfa_report_integration <- function(object) {
    if (identical(object$mixtureKind, "nlc")) {
        odd <- seq.int(1L, object$nClasses, 2L)
        entries <- vapply(
            odd,
            function(k) {
                .sfa_report_integration(list(
                    intRuleUsed = object$classes[[k]]$intRuleUsed,
                    intInfo = object$classes[[k]]$intInfo
                ))
            },
            ""
        )
        return(paste0(
            paste(
                paste0("Technology ", seq_along(odd), " SF: ", entries),
                collapse = " | "
            ),
            "; zero branches: ANALYTIC"
        ))
    }
    if (identical(object$switchingVersion, 2L)) {
        return(paste(
            paste0(
                "Regime ",
                c(1L, 0L),
                ": ",
                vapply(object$componentFits, .sfa_report_integration, "")
            ),
            collapse = " | "
        ))
    }
    if (identical(object$lcmVersion, 2L)) {
        return(paste(
            vapply(
                seq_along(object$classes),
                function(k) {
                    paste0(
                        "class",
                        k,
                        ": ",
                        .sfa_report_integration(list(
                            intRuleUsed = object$classes[[k]]$intRuleUsed,
                            intInfo = object$classes[[k]]$intInfo
                        ))
                    )
                },
                ""
            ),
            collapse = " | "
        ))
    }
    rule <- object$intRuleUsed
    if (is.null(rule)) {
        return(
            if (.sfa_report_kind(object) == "selection") {
                paste(
                    "selection rule:",
                    object$lType %||%
                        "not recorded"
                )
            } else {
                "not recorded (legacy object)"
            }
        )
    }
    info <- object$intInfo %||% list()
    out <- toupper(rule)
    for (n in intersect(
        c(
            "nGL",
            "nGH",
            "nGJ",
            "nSim",
            "simType",
            "seed",
            "prime",
            "burn",
            "leap"
        ),
        names(info)
    )) {
        out <- paste0(out, "; ", n, "=", paste(info[[n]], collapse = ","))
    }
    if (rule == "de") {
        count <- info$n_nodes %||% length(info$logt %||% info$de$log_x)
        out <- paste0(out, "; nodes=", count)
        if (!is.null(info$deAdaptive)) {
            out <- paste0(
                out,
                "; grid=",
                if (info$deAdaptive) "automatic" else "fixed"
            )
        }
        if (!is.null(info$requested_nodes) && info$requested_nodes != count) {
            out <- paste0(out, "; requested=", info$requested_nodes)
        }
    }
    out
}

# Assign equation and component labels to fitted coefficients ----------
.sfa_report_blocks <- function(object, views) {
    out <- rep("Membership", object$nParm)
    for (v in views) {
        prefix <- if (length(views) > 1L) {
            paste0(
                if (identical(object$switchingVersion, 2L)) {
                    "Regime "
                } else {
                    "Class "
                },
                v$class,
                " \u2014 "
            )
        } else {
            ""
        }
        label <- c(
            frontier = "Frontier",
            location = if (v$spec$name == "lognormal") {
                "Location of log(U)"
            } else {
                "Location"
            },
            scale = if (isTRUE(v$scaling %||% object$scaling)) {
                "Scaling drivers"
            } else {
                "Log squared inefficiency scale"
            },
            noise = "Log noise variance",
            tau = "Scaling location",
            cu = "Baseline log squared inefficiency scale",
            shape = "Log shapes"
        )
        for (n in names(v$index)) {
            out[v$index[[n]]] <- paste0(prefix, label[[n]])
        }
    }
    if (!is.null(object$mixtureKind) && !identical(object$mixtureKind, "nlc")) {
        multiplicity <- tabulate(
            unlist(lapply(object$classes, `[[`, "index")),
            nbins = object$nParm
        )
        shared <- multiplicity > 1L
        out[shared] <- sub(
            "^Class [0-9]+ \u2014 ",
            "Shared \u2014 ",
            out[shared]
        )
    }
    if (identical(object$mixtureKind, "nlc")) {
        out[as.vector(object$membership)] <- "Technology membership (log odds)"
        for (j in seq_along(object$behavior)) {
            out[object$behavior[[j]]$index] <- paste0(
                "Technology ",
                j,
                " - Inefficient-status log odds"
            )
        }
        out <- sub("^Class ", "Technology ", out)
    }
    if (.sfa_report_kind(object) == "selection") {
        out[attr(views, "remaining")] <- if (
            identical(object$selectionVersion, 2L)
        ) {
            "Selection correlation (Fisher z)"
        } else {
            "Selection correlation"
        }
    }
    out
}

# Print model call, specification, coefficients + estimation status ----------
.sfa_report_print_fit <- function(x) {
    cat("Call:\n", paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
    cat(.sfa_report_description(x), "\n")
    cat(
        if (x$S == 1) {
            "Production/profit orientation"
        } else {
            "Cost orientation"
        },
        "\n"
    )
    cat(
        "Likelihood observations:",
        nobs.sfacross(x),
        "  Parameters:",
        x$nParm,
        "\n"
    )
    cat("Integration:", .sfa_report_integration(x), "\n")
    print(.sfa_report_coef(x))
    cat(
        "Log likelihood:",
        format(x$mlLoglik),
        "\nStatus:",
        paste(x$optStatus %||% "not recorded", collapse = " "),
        "\n"
    )
    invisible(x)
}

# Evaluate Birnbaum-Saunders prior mean efficiency ----------
.sfa_report_birnsaun_expu <- function(logsu, logalpha) {
    # For r = sqrt(1 + 2 * alpha^2 * sigma_u),
    # L(1) = (1 + 1/r)/2 * exp(-2 * sigma_u/(1 + r)).
    # Rationalization avoids small-alpha cancellation;
    # log arithmetic avoids overflowing alpha^2, sigma_u or r before the final
    # bounded expectation.
    log_r <- .5 * .logspace_add(0, log(2) + 2 * logalpha + logsu)
    decay <- exp(log(2) + logsu - .logspace_add(0, log_r))
    value <- exp(.logspace_add(0, -log_r) - log(2) - decay)
    # Finite-alpha limits also cover overflow of a fitted log-scale predictor.
    value[is.infinite(logsu) & logsu > 0 & is.finite(logalpha)] <- 0
    value[is.infinite(logsu) & logsu < 0 & is.finite(logalpha)] <- 1
    value
}

# Collect the fitted component integration ----------
.sfa_report_quadrature_context <- function(object) {
    list(
        intRuleUsed = object$intRuleUsed,
        intInfo = object$intInfo,
        gH = object$gH,
        gL = object$gL
    )
}

# Evaluate the exact Nakagami Laplace transform ----------
.sfa_report_nakagami_expu <- function(logsu, shape) {
    q <- 2 * shape
    z <- exp(logsu - log(q) / 2)
    A <- pcf_logU_likelihood_hybrid_cpp(log(q), z, deriv_level = 0L)$A
    # A(q,z) = log{exp(z^2/4) D_{-q}(z)}.
    # Subtract its value at zero.
    log_value <- A + q * log(2) / 2 - log(pi) / 2 + lgamma((q + 1) / 2)
    value <- exp(log_value)
    value[!is.finite(value) | log_value > 1e-10] <- NA_real_
    pmin(1, value)
}

# Reconstruct and refine a fitted prior quadrature ----------
.sfa_report_expu_rule <- function(context, family, shape, level = 0L) {
    type <- context$intRuleUsed
    if (!length(type)) {
        type <- context$intInfo$rule
    }
    if (length(type) != 1L || !type %in% c("gl", "gh", "de")) {
        stop("No fitted deterministic quadrature is available.", call. = FALSE)
    }
    if (type == "de") {
        base <- .de_rule(context$intInfo$de %||% context$intInfo)
        rule <- base
        if (level > 0L) {
            # Recover the exp-sinh mesh from its actual nodes, including old
            # fits that did not retain h/M.
            # Arbitrary supplied rules that do not have this mesh are evaluated
            # via the independent fallback.
            s <- asinh(base$log_x / (pi / 2))
            h <- stats::median(diff(s))
            if (
                length(s) < 3L ||
                    !is.finite(h) ||
                    h <= 0 ||
                    max(abs(diff(s) - h)) > 1e-7 * h ||
                    max(abs(s / h - round(s / h))) > 1e-6
            ) {
                stop("The fitted DE mesh cannot be refined.", call. = FALSE)
            }
            h <- h / 2^level
            # Refine spacing and extend both tails: agreement on a fixed,
            # truncated interval alone would not verify the expectation.
            M <- ceiling((max(abs(s)) + 0.5 * level) / h)
            if (!is.finite(M) || 2 * M + 1 > 20001) {
                stop(
                    "The reporting DE refinement budget was reached.",
                    call. = FALSE
                )
            }
            rule <- .de_rule(de_expsinh_nodes_log(M = as.integer(M), h = h))
        }
        if (family == "lognormal") {
            return(list(
                type = type,
                log_u = rule$log_x,
                log_base_weight = rule$log_base_weight,
                n = length(rule$log_x)
            ))
        }
        a <- if (family == "weibull") 1 else shape[["d"]] / shape[["p"]]
        power <- if (family == "weibull") shape[["k"]] else shape[["p"]]
        return(list(
            type = type,
            log_g = rule$log_x / power,
            log_prob = rule$log_base_weight +
                a * rule$log_x -
                rule$x -
                lgamma(a),
            n = length(rule$log_x)
        ))
    }
    if (type == "gl" && family == "weibull") {
        base <- .weibull_rule(context)
        n <- length(base$log_x)
        if (level > 0L) {
            n <- n * 2^level
            if (n > 1024L) {
                stop(
                    "The reporting GL order budget was reached.",
                    call. = FALSE
                )
            }
            gl <- gauss_laguerre_rule(
                as.integer(n),
                alpha = 0,
                normalized = TRUE,
                return_log = TRUE
            )
            base <- list(log_x = log(gl$x), log_node_w = gl$logw)
        }
        return(list(
            type = type,
            log_g = base$log_x / shape[["k"]],
            log_prob = base$log_node_w,
            n = n
        ))
    }
    if (type == "gl" && family == "gengamma") {
        n <- .sfa_fitted_gl_order(context, fallback = "n_nodes")
        n <- n * 2^level
        if (level > 0L && n > 1024L) {
            stop("The reporting GL order budget was reached.", call. = FALSE)
        }
        # This is the same shape-dependent probability rule as estimation,
        # rebuilt at the final d/p, rather than at the starting shape.
        gl <- .gl_prob_rule(as.integer(n), shape[["d"]] / shape[["p"]])
        return(list(
            type = type,
            log_g = log(gl$x) / shape[["p"]],
            log_prob = gl$log_prob,
            n = n
        ))
    }
    if (type == "gh" && family == "lognormal") {
        # The fitted lognormal likelihood uses physicists' Hermite nodes.
        base <- .lognormal_rule(context)
        n <- length(base$x)
        if (level > 0L) {
            n <- n * 2^level
            if (n > 1024L) {
                stop(
                    "The reporting GH order budget was reached.",
                    call. = FALSE
                )
            }
            gh <- gauss_hermite_rule(
                as.integer(n),
                variant = "physicists",
                return_log = TRUE
            )
            base <- list(x = gh$x, logw = gh$logw)
        }
        return(list(
            type = type,
            z = sqrt(2) * base$x,
            log_prob = base$logw - log(pi) / 2,
            n = n
        ))
    }
    stop("The fitted rule is incompatible with this family.", call. = FALSE)
}

# Integrate mean efficiency ----------
.sfa_report_expu_sum <- function(rule, family, logsu, mu) {
    if (family == "lognormal" && rule$type == "de") {
        log_u <- rule$log_u
        lp <- rule$log_base_weight -
            logsu +
            stats::dnorm((log_u - mu) * exp(-logsu), log = TRUE)
    } else {
        log_u <- if (family == "lognormal") {
            mu + exp(logsu) * rule$z
        } else {
            logsu + rule$log_g
        }
        lp <- rule$log_prob
    }
    if (
        !length(lp) ||
            length(lp) != length(log_u) ||
            anyNA(lp) ||
            any(lp == Inf) ||
            !any(is.finite(lp)) ||
            anyNA(log_u)
    ) {
        return(list(value = NA_real_, mass_error = Inf))
    }
    top <- max(lp)
    log_mass <- top + log(sum(exp(lp - top)))
    mass_error <- abs(expm1(log_mass))
    if (!is.finite(mass_error) || mass_error > 1e-8) {
        return(list(value = NA_real_, mass_error = mass_error))
    }
    # Normalize only after the unnormalized mass has passed its check.
    # These are PRIOR weights;
    # posterior likelihood weights give E[e^-U|eps].
    value <- sum(exp(lp - log_mass - exp(log_u)))
    if (!is.finite(value) || value < 0 || value > 1 + 1e-12) {
        value <- NA_real_
    }
    list(value = pmin(1, value), mass_error = mass_error)
}

# Verify PCF or fitted quadrature ----------
.sfa_report_expu <- function(view, logsu, mu, shape) {
    family <- view$spec$name
    design <- unique(data.frame(logsu = logsu, mu = mu))
    keys <- function(x, y) paste(x, y, sep = ":")
    index <- match(keys(logsu, mu), keys(design$logsu, design$mu))
    n <- nrow(design)
    value <- rep(NA_real_, n)
    context <- view$integration %||% list()
    fitted_rule <- context$intRuleUsed %||%
        context$intInfo$rule %||%
        NA_character_
    checks <- data.frame(
        design,
        observations = tabulate(index, nbins = n),
        fitted_rule = rep(fitted_rule, length.out = n),
        method = NA_character_,
        passed = FALSE,
        initial_nodes = NA_integer_,
        final_nodes = NA_integer_,
        refinements = 0L,
        initial_mass_error = NA_real_,
        mass_error = NA_real_,
        difference = NA_real_,
        fallback_reason = "",
        fallback_abs_error = NA_real_
    )
    reason <- "CDF integration is the reporting route for this family."
    if (family == "nakagami") {
        value <- tryCatch(
            suppressWarnings(
                .sfa_report_nakagami_expu(design$logsu, shape[["mu"]])
            ),
            error = function(e) rep(NA_real_, n)
        )
        good <- is.finite(value) & value >= 0 & value <= 1
        checks$method[good] <- "pcf"
        checks$passed[good] <- TRUE
        reason <- "The log-PCF evaluator returned an invalid or unavailable expectation."
    } else if (family %in% c("weibull", "lognormal", "gengamma")) {
        previous <- rep(NA_real_, n)
        consecutive <- integer(n)
        reason <- rep("Quadrature refinement did not establish accuracy.", n)
        for (level in 0:4) {
            active <- which(!checks$passed)
            if (!length(active)) {
                break
            }
            rule <- tryCatch(
                suppressWarnings(
                    .sfa_report_expu_rule(context, family, shape, level)
                ),
                error = function(e) e
            )
            if (inherits(rule, "error")) {
                reason[active] <- conditionMessage(rule)
                break
            }
            if (level == 0L) {
                checks$initial_nodes[] <- rule$n
            }
            for (j in active) {
                result <- tryCatch(
                    suppressWarnings(.sfa_report_expu_sum(
                        rule,
                        family,
                        design$logsu[j],
                        design$mu[j]
                    )),
                    error = function(e) list(value = NA_real_, mass_error = Inf)
                )
                current <- result$value
                difference <- abs(current - previous[j])
                close <- is.finite(difference) &&
                    difference <= 1e-9 + 1e-7 * abs(current)
                consecutive[j] <- if (close) consecutive[j] + 1L else 0L
                checks$final_nodes[j] <- rule$n
                checks$refinements[j] <- level
                if (level == 0L) {
                    checks$initial_mass_error[j] <- result$mass_error
                }
                checks$mass_error[j] <- result$mass_error
                checks$difference[j] <- difference
                if (!is.finite(current)) {
                    reason[
                        j
                    ] <- "Prior probability mass or expectation checks failed."
                } else {
                    reason[
                        j
                    ] <- "Quadrature refinement did not establish accuracy."
                }
                # Require agreement on two consecutive refinements, rather than
                # accept one coincidental agreement on a coarse grid.
                if (consecutive[j] >= 2L) {
                    value[j] <- current
                    checks$passed[j] <- TRUE
                    checks$method[j] <- rule$type
                }
                previous[j] <- current
            }
        }
    }
    pending <- which(!checks$passed)
    for (j in pending) {
        checks$fallback_reason[j] <- rep(reason, length.out = n)[j]
        fallback <- tryCatch(
            suppressWarnings(.sfa_report_laplace(
                family,
                design$logsu[j],
                design$mu[j],
                shape
            )),
            error = function(e) NA_real_
        )
        value[j] <- as.numeric(fallback)
        checks$fallback_abs_error[j] <- attr(fallback, "abs.error") %||%
            NA_real_
        checks$method[j] <- "cdf"
        checks$passed[j] <- is.finite(value[j]) &&
            value[j] >= 0 &&
            value[j] <= 1
    }
    list(value = value[index], accuracy = checks)
}

# Evaluate prior mean efficiency using available transforms ----------
# For remaining families, integration by parts gives
# E[exp(-U)] = integral_0^Inf exp(-t) F_U(t) dt.
.sfa_report_laplace <- function(family, logsu, mu, shape) {
    if (family == "birnsaun") {
        return(.sfa_report_birnsaun_expu(logsu, log(shape[["alpha"]])))
    }
    # Evaluate the selected inefficiency distribution CDF for Laplace
    # integration.
    cdf <- function(t) {
        z <- log(t) - logsu
        switch(
            family,
            weibull = stats::pweibull(exp(z), shape[["k"]]),
            lognormal = stats::pnorm(
                (log(t) -
                    mu) /
                    exp(logsu)
            ),
            nakagami = stats::pgamma(
                exp(log(shape[["mu"]]) + 2 * z),
                shape = shape[["mu"]]
            ),
            gengamma = stats::pgamma(
                exp(
                    shape[["p"]] *
                        z
                ),
                shape = shape[["d"]] / shape[["p"]]
            ),
            gb2 = {
                w <- shape[["a"]] * z
                out <- numeric(length(w))
                at <- w < 0
                out[at] <- stats::pbeta(
                    stats::plogis(w[at]),
                    shape[["p"]],
                    shape[["q"]]
                )
                out[!at] <- stats::pbeta(
                    stats::plogis(-w[!at]),
                    shape[["q"]],
                    shape[["p"]],
                    lower.tail = FALSE
                )
                out
            }
        )
    }
    # Put t = exp(s) to resolve the CDF near zero.
    # Since 0 <= F <= 1,
    # each omitted tail contributes at most cutoff to the expectation.
    cutoff <- 1e-11
    tail_bound <- 2 * cutoff
    ans <- tryCatch(
        stats::integrate(
            function(s) exp(s - exp(s)) * cdf(exp(s)),
            log(cutoff),
            log(-log(cutoff)),
            rel.tol = 0.5e-7,
            abs.tol = (1e-9 - tail_bound) / 2,
            subdivisions = 250L,
            stop.on.error = FALSE
        ),
        error = function(e) NULL
    )
    if (
        is.null(ans) ||
            !identical(ans$message, "OK") ||
            !is.finite(ans$value) ||
            !is.finite(ans$abs.error) ||
            ans$abs.error + tail_bound > 1e-9 + 1e-7 * abs(ans$value) ||
            ans$value < -1e-9 ||
            ans$value > 1 + 1e-9
    ) {
        return(NA_real_)
    }
    structure(min(1, max(0, ans$value)), abs.error = ans$abs.error + tail_bound)
}

# Component scales, inefficiency moments + optional mean efficiency ----------
.sfa_report_moments <- function(view, efficiency = TRUE) {
    p <- view$par
    i <- view$index
    m <- view$matrices
    family <- view$spec$name
    if (length(i$tau)) {
        logh <- drop(m$uHvar[, -1L, drop = FALSE] %*% p[i$scale])
        mu <- p[i$tau] * exp(logh)
        logsu <- p[i$cu] / 2 + logh
    } else {
        logsu <- drop(m$uHvar %*% p[i$scale]) / 2
        mu <- if (length(i$location)) {
            drop(m$muHvar %*% p[i$location])
        } else {
            rep(0, length(logsu))
        }
    }
    su <- exp(logsu)
    su2 <- exp(2 * logsu)
    sv2 <- if (is.null(m$vHvar)) {
        rep(NA_real_, length(logsu))
    } else {
        exp(drop(m$vHvar %*% p[i$noise]))
    }
    sh <- stats::setNames(exp(p[i$shape]), sub("^log_", "", view$spec$shape))
    notes <- character()
    mean_exists <- variance_exists <- TRUE
    lap <- rep(NA_real_, length(su))
    Eu <- Vu <- NULL
    accuracy <- NULL
    rawvar <- function(l1, l2) {
        exp(2 * logsu + l2 + log(-expm1(pmin(0, 2 * l1 - l2))))
    }
    if (family == "zero") {
        su2[] <- 0
        Eu <- Vu <- rep(0, length(su))
        if (efficiency) lap[] <- 1
    } else if (family %in% c("hnormal", "tnormal")) {
        a <- mu / su
        r <- .mills_residual(a)
        Eu <- su * r$d
        Vu <- su2 * r$dprime
        if (efficiency) {
            lap <- exp(-.lg_pnorm_gap(a, su, .lg_pnorm(a), .lg_pnorm(a - su)))
        }
    } else if (family == "foldednormal") {
        a <- abs(mu) / su
        g <- 2 * stats::dnorm(a) + a * (2 * stats::pnorm(a) - 1)
        Eu <- su * g
        Vu <- su2 * pmax(0, ifelse(a > 8, 1, 1 + a^2 - g^2))
        if (efficiency) {
            L1 <- ifelse(
                a >= su,
                -abs(mu) + su2 / 2 + stats::pnorm(a - su, log.p = TRUE),
                .lg_pnorm(a - su) - a^2 / 2
            )
            L2 <- .lg_pnorm(-a - su) - a^2 / 2
            lap <- exp(.logspace_add(L1, L2))
        }
    } else if (family == "exponential") {
        Eu <- su
        Vu <- su2
        if (efficiency) {
            lap <- 1 / (1 + su)
        }
    } else if (family == "rayleigh") {
        Eu <- su * sqrt(pi / 2)
        Vu <- su2 * (4 - pi) / 2
        if (efficiency) {
            d <- .mills_residual(-su)$d
            lap <- d / (su + d)
        }
    } else if (family == "uniform") {
        Eu <- sqrt(3) * su
        Vu <- su2
        if (efficiency) {
            theta <- sqrt(12) * su
            lap <- -expm1(-theta) / theta
            lap[theta == 0] <- 1
        }
    } else if (family == "gamma") {
        Eu <- sh[["P"]] * su
        Vu <- sh[["P"]] * su2
        if (efficiency) {
            lap <- exp(-sh[["P"]] * log1p(su))
        }
    } else if (family == "lognormal") {
        Eu <- exp(mu + su2 / 2)
        Vu <- exp(2 * mu + 2 * su2 + log(-expm1(-su2)))
    } else if (family == "weibull") {
        l1 <- lgamma(1 + 1 / sh[["k"]])
        l2 <- lgamma(1 + 2 / sh[["k"]])
        Eu <- exp(logsu + l1)
        Vu <- rawvar(l1, l2)
    } else if (family == "genexponential") {
        Eu <- 1.5 * su
        Vu <- 1.25 * su2
        if (efficiency) {
            lap <- 2 / ((1 + su) * (2 + su))
        }
    } else if (family == "tslaplace") {
        inv <- 1 / (1 + sh[["lambda"]])
        C <- 1 / (2 - inv)
        g1 <- C * (2 - inv^2)
        g2 <- 2 * C * (2 - inv^3)
        Eu <- su * g1
        Vu <- su2 * (g2 - g1^2)
        if (efficiency) {
            lap <- C * (2 / (1 + su) - inv / (1 + su * inv))
        }
    } else if (family == "wexponential") {
        inv <- 1 / (1 + sh[["alpha"]])
        Eu <- su * (1 + inv)
        Vu <- su2 * (1 + inv^2)
        if (efficiency) {
            lap <- 1 / ((1 + su) * (1 + su * inv))
        }
    } else if (family == "lindley") {
        w <- stats::plogis(logsu)
        Eu <- su * (1 + w)
        Vu <- su2 * (1 + 2 * w - w^2)
        if (efficiency) {
            lap <- (1 - w) / (1 + su) + w / (1 + su)^2
        }
    } else if (family == "nakagami") {
        lA <- 0.5 * log(pi) - lbeta(sh[["mu"]], 0.5) - 0.5 * log(sh[["mu"]])
        Eu <- exp(logsu + lA)
        Vu <- su2 * (-expm1(pmin(0, 2 * lA)))
    } else if (family == "invgauss") {
        Eu <- su
        Vu <- su2 / sh[["kappa"]]
        if (efficiency) {
            lap <- exp(-2 * su / (1 + sqrt(1 + 2 * su / sh[["kappa"]])))
        }
    } else if (family == "birnsaun") {
        a2 <- sh[["alpha"]]^2
        Eu <- su * (1 + a2 / 2)
        Vu <- su2 * a2 * (1 + 1.25 * a2)
        if (efficiency) {
            lap <- .sfa_report_birnsaun_expu(logsu, p[i$shape])
        }
    } else if (family == "gengamma") {
        a <- sh[["d"]] / sh[["p"]]
        l1 <- lgamma(a + 1 / sh[["p"]]) - lgamma(a)
        l2 <- lgamma(a + 2 / sh[["p"]]) - lgamma(a)
        Eu <- exp(logsu + l1)
        Vu <- rawvar(l1, l2)
    } else if (family == "betaexpo") {
        a <- sh[["a"]]
        b <- sh[["b"]]
        Eu <- su * (digamma(a + b) - digamma(b))
        Vu <- su2 * (trigamma(b) - trigamma(a + b))
        if (efficiency) {
            lap <- exp(lbeta(b + su, a) - lbeta(b, a))
        }
    } else if (family == "gb2") {
        a <- sh[["a"]]
        b <- sh[["p"]]
        q <- sh[["q"]]
        mean_exists <- a * q > 1
        variance_exists <- a * q > 2
        l1 <- if (mean_exists) {
            lbeta(b + 1 / a, q - 1 / a) - lbeta(b, q)
        } else {
            NA_real_
        }
        l2 <- if (variance_exists) {
            lbeta(b + 2 / a, q - 2 / a) - lbeta(b, q)
        } else {
            NA_real_
        }
        Eu <- if (mean_exists) {
            exp(logsu + l1)
        } else {
            rep(NA_real_, length(su))
        }
        Vu <- if (variance_exists) {
            rawvar(l1, l2)
        } else {
            rep(NA_real_, length(su))
        }
        if (!mean_exists) {
            notes <- c(notes, "GB2 mean does not exist: a*q must exceed 1.")
        }
        if (!variance_exists) {
            notes <- c(notes, "GB2 variance does not exist: a*q must exceed 2.")
        }
    }
    if (
        efficiency &&
            family %in%
                c(
                    "lognormal",
                    "weibull",
                    "nakagami",
                    "gengamma",
                    "gb2"
                )
    ) {
        result <- .sfa_report_expu(view, logsu, mu, sh)
        lap <- result$value
        accuracy <- result$accuracy
        failed_rule <- family %in%
            c("weibull", "lognormal", "gengamma", "nakagami") &
            accuracy$method == "cdf" &
            (accuracy$fitted_rule %in%
                c("gl", "gh", "de") |
                family == "nakagami")
        if (any(failed_rule & accuracy$passed)) {
            notes <- c(
                notes,
                paste0(
                    "Expu used independent CDF integration after PCF/quadrature checks ",
                    "for ",
                    sum(failed_rule & accuracy$passed),
                    " distinct parameter settings (",
                    family,
                    "). See momentAccuracy."
                )
            )
        }
    }
    if (any(is.infinite(Eu)) || any(is.infinite(Vu))) {
        notes <- c(
            notes,
            "Some finite theoretical moments overflow numeric range."
        )
    }
    if ((mean_exists && anyNA(Eu)) || (variance_exists && anyNA(Vu))) {
        notes <- c(
            notes,
            "Some finite theoretical moments are numerically unavailable."
        )
    }
    if (efficiency && anyNA(lap)) {
        notes <- c(
            notes,
            "Some unconditional efficiency expectations are numerically unavailable."
        )
    }
    out <- data.frame(sigmauSq = su2, sigmavSq = sv2, Eu = Eu, Varu = Vu)
    if (view$spec$location) {
        out$mu <- mu
    }
    if (family == "uniform") {
        out$theta <- sqrt(12) * su
    }
    if (efficiency) {
        out$Expu <- lap
    }
    attr(out, "notes") <- notes
    attr(out, "expuAccuracy") <- accuracy
    out
}

# Test the non-intercept frontier coefficients jointly ----------
.sfa_report_frontier_wald <- function(
    p,
    V,
    se,
    view,
    diagnostics = NULL,
    covarianceSource = "Fitted parameter covariance",
    integration_caution = FALSE
) {
    index <- view$index$frontier
    columns <- colnames(view$matrices$Xvar)
    if (length(index) != length(columns) || anyNA(columns)) {
        stop(
            "Frontier coefficient and design labels do not align.",
            call. = FALSE
        )
    }
    at <- index[columns != "(Intercept)"]
    out <- list(
        statistic = NA_real_,
        df = length(at),
        p.value = NA_real_,
        coefficients = names(p)[at],
        estimate = p[at],
        hypothesis = "All non-intercept frontier coefficients are zero.",
        covarianceSource = covarianceSource,
        available = FALSE,
        verified = FALSE,
        caution = FALSE,
        status = "unavailable",
        reasons = character()
    )
    unavailable <- function(reason) {
        out$reasons <- reason
        out
    }
    if (!length(at)) {
        return(unavailable("The frontier has no non-intercept coefficients."))
    }
    if (any(!is.finite(p[at]))) {
        return(unavailable("One or more tested coefficients are nonfinite."))
    }
    if (
        length(se) != length(p) || any(!is.finite(se[at])) || any(se[at] <= 0)
    ) {
        return(unavailable(paste0(
            "Covariance-based standard errors are unavailable for one or ",
            "more tested coefficients."
        )))
    }
    B <- V[at, at, drop = FALSE]
    if (any(!is.finite(B)) || any(diag(B) <= 0)) {
        return(unavailable("The tested covariance block is not usable."))
    }
    scale <- sqrt(diag(B))
    C <- sweep(sweep(B, 1L, scale, "/"), 2L, scale, "/")
    if (
        any(!is.finite(C)) ||
            max(abs(C - t(C))) > 1e-8 * max(1, max(abs(C)))
    ) {
        return(unavailable(
            "The tested covariance block is asymmetric or nonfinite."
        ))
    }
    C <- (C + t(C)) / 2
    eig <- tryCatch(
        eigen(C, symmetric = TRUE, only.values = TRUE)$values,
        error = function(e) NA_real_
    )
    if (
        any(!is.finite(eig)) ||
            min(eig) <= sqrt(.Machine$double.eps) * max(abs(eig))
    ) {
        return(unavailable(paste0(
            "The tested covariance block is singular, ",
            "indefinite or numerically ill conditioned."
        )))
    }
    R <- tryCatch(chol(C), error = function(e) NULL)
    if (is.null(R)) {
        return(unavailable(
            "The tested covariance block failed Cholesky factorization."
        ))
    }
    z <- p[at] / scale
    if (any(!is.finite(z))) {
        return(unavailable(
            "The standardized frontier coefficients overflow numeric range."
        ))
    }
    W <- sum(forwardsolve(t(R), z)^2)
    if (!is.finite(W)) {
        return(unavailable(
            "The frontier Wald statistic overflows numeric range."
        ))
    }
    notes <- character()
    if (is.null(diagnostics)) {
        notes <- "Convergence diagnostics were not recorded."
    } else {
        checks <- c(
            "success",
            "kkt1",
            "kkt2",
            "information_valid",
            "inference_ready"
        )
        if (
            !all(vapply(
                checks,
                function(n) isTRUE(diagnostics[[n]]),
                logical(1)
            ))
        ) {
            notes <- c(
                notes,
                paste0(
                    "Convergence, KKT or information checks ",
                    "failed or were not fully recorded."
                ),
                diagnostics$notes
            )
        }
        if (
            any(
                c(diagnostics$active_lower, diagnostics$active_upper),
                na.rm = TRUE
            )
        ) {
            notes <- c(
                notes,
                "Active parameter bounds require caution with Wald inference."
            )
        }
    }
    if (integration_caution) {
        notes <- c(
            notes,
            "The requested final integration accuracy check did not pass."
        )
    }
    if (any(!is.finite(se))) {
        notes <- c(
            notes,
            paste0(
                "The full coefficient covariance does not ",
                "support every standard error."
            )
        )
    }
    out$statistic <- as.numeric(W)
    out$p.value <- stats::pchisq(W, df = out$df, lower.tail = FALSE)
    out$available <- TRUE
    out$reasons <- unique(notes[nzchar(notes)])
    out$caution <- length(out$reasons) > 0L
    out$verified <- !out$caution
    out$status <- if (out$caution) "computed_with_caution" else "available"
    out
}

# Print joint frontier significance and diagnostic cautions ----------
.sfa_report_frontier_wald_print <- function(wald, digits) {
    if (is.null(wald)) {
        return(invisible(NULL))
    }
    if (!isTRUE(wald$available)) {
        .sfa_report_field("Frontier Wald test", "unavailable")
        cat(paste(wald$reasons, collapse = " "), "\n")
        return(invisible(NULL))
    }
    .sfa_report_field(
        paste0("Frontier Wald chi2(", wald$df, ")"),
        format(wald$statistic, digits = digits)
    )
    .sfa_report_field("Prob > chi2", format.pval(wald$p.value, digits = digits))
    if (isTRUE(wald$caution)) {
        cat(
            "Joint frontier inference is shown with caution; see diagnostics.\n"
        )
    }
    invisible(NULL)
}

# Summary preparation elements ----------
.sfa_report_summary <- function(
    object,
    grad,
    ci,
    level,
    moments,
    efficiency,
    frontierWald = FALSE
) {
    for (n in c("grad", "ci", "moments", "efficiency")) {
        .sfa_logical(get(n), n)
    }
    level <- .sfa_level(level)
    views <- .sfa_report_views(object)
    p <- .sfa_report_coef(object, views)
    V <- .sfa_report_cov(object, names(p))
    covariance_only <- inherits(object, "sfamixturecross") ||
        class(object)[1L] %in%
            c(
                "sfacross",
                "sfalcmcross",
                "sfaselectioncross",
                "sfaswitchingcross",
                "summary.sfacross",
                "summary.sfalcmcross",
                "summary.sfaselectioncross"
            )
    inference <- .sfa_report_se(
        V,
        information_valid = if (
            !covariance_only && identical(object$lcmVersion, 2L)
        ) {
            object$lcmDiagnostics$information_valid
        } else {
            TRUE
        }
    )
    diagnostics <- object$convergenceDiagnostics %||%
        object$mleObj$convergenceDiagnostics
    convergence_caution <- !is.null(diagnostics) &&
        !isTRUE(diagnostics$inference_ready)
    if (convergence_caution) {
        if (!covariance_only) {
            inference$se[] <- NA_real_
        }
        reasons <- diagnostics$notes
        if (!length(reasons)) {
            if (is.null(diagnostics$inference_ready)) {
                reasons <- "The saved convergence diagnostics do not record whether ordinary inference is supported."
            } else {
                reasons <- character()
                if (identical(diagnostics$backend_success, FALSE)) {
                    reasons <- c(
                        reasons,
                        "The optimizer did not report success."
                    )
                }
                if (identical(diagnostics$success, FALSE)) {
                    reasons <- c(
                        reasons,
                        "Checked convergence was not established."
                    )
                }
                if (identical(diagnostics$stationary, FALSE)) {
                    reasons <- c(
                        reasons,
                        "The final score did not satisfy the convergence tolerance."
                    )
                }
                if (identical(diagnostics$information_valid, FALSE)) {
                    reasons <- c(
                        reasons,
                        "The observed information is not positive definite or is numerically ill conditioned."
                    )
                }
                if (
                    any(
                        c(diagnostics$active_lower, diagnostics$active_upper),
                        na.rm = TRUE
                    )
                ) {
                    reasons <- c(
                        reasons,
                        "Active parameter bounds require boundary-aware inference."
                    )
                }
                if (!length(reasons)) {
                    reasons <- if (covariance_only) {
                        "The saved convergence checks do not establish the conditions for ordinary inference."
                    } else {
                        "The stored diagnostics do not support ordinary Wald inference."
                    }
                }
            }
        }
        inference$notes <- unique(c(inference$notes, reasons))
    }
    object$likelihoodDomain <- .sfa_likelihood_domain(object)
    domain_caution <- !isTRUE(object$likelihoodDomain$passed)
    integration_caution <- .sfa_order_inference_failed(object)
    if (integration_caution) {
        if (!covariance_only) {
            inference$se[] <- NA_real_
        }
        inference$notes <- unique(c(
            inference$notes,
            if (covariance_only) {
                "The requested final quadrature accuracy check did not pass."
            } else {
                "The requested final quadrature accuracy check did not pass; ordinary Wald inference is unavailable."
            }
        ))
    }
    kkt_caution <- !is.null(diagnostics$kkt1) &&
        (!isTRUE(diagnostics$kkt1) || !isTRUE(diagnostics$kkt2))
    first_stage_caution <- identical(object$selectionVersion, 2L) &&
        !isTRUE(object$probitDiagnostics$inference_ready)
    inference_caution <- covariance_only &&
        (convergence_caution ||
            domain_caution ||
            integration_caution ||
            kkt_caution ||
            first_stage_caution)
    if (first_stage_caution) {
        inference$notes <- unique(c(
            inference$notes,
            "First-stage inference readiness was not established."
        ))
    }
    if (inference_caution && any(is.finite(inference$se))) {
        inference$notes <- unique(c(
            inference$notes,
            "Standard errors and Wald statistics are reported from the covariance matrix despite these diagnostics."
        ))
    }
    gradient <- if (grad) {
        object$gradient %||% rep(NA_real_, length(p))
    } else {
        NULL
    }
    if (!is.null(gradient) && length(gradient) != length(p)) {
        stop("Fitted gradient has the wrong length.", call. = FALSE)
    }
    object$mlRes <- .sfa_report_table(p, inference$se, gradient, ci, level)
    object$parameterBlocks <- .sfa_report_blocks(object, views)
    init_notes <- object$initialization$notes
    object$reportNotes <- unique(c(
        object$likelihoodDomain$reasons,
        inference$notes,
        object$inferenceNotes,
        if (length(init_notes)) {
            paste0("Initialization: ", init_notes)
        } else {
            character()
        }
    ))
    object$frontierWald <- if (frontierWald) {
        .sfa_report_frontier_wald(
            p,
            V,
            inference$se,
            views[[1L]],
            diagnostics = diagnostics,
            covarianceSource = object$hessianType %||%
                "Fitted parameter covariance",
            integration_caution = integration_caution
        )
    } else {
        NULL
    }
    if (isTRUE(object$frontierWald$caution)) {
        object$reportNotes <- unique(c(
            object$reportNotes,
            paste0("Frontier Wald test: ", object$frontierWald$reasons)
        ))
    }
    object$waldInference <- list(
        available = all(is.finite(inference$se)),
        status = if (all(is.finite(inference$se))) {
            "available"
        } else if (any(is.finite(inference$se))) {
            "partially available"
        } else {
            "unavailable"
        },
        reasons = inference$notes,
        caution = inference_caution
    )
    object$level <- level
    shape <- unique(unlist(
        lapply(views, function(v) v$index$shape),
        use.names = FALSE
    ))
    object$shapeRes <- NULL
    if (length(shape)) {
        a <- exp(p[shape])
        se <- a * inference$se[shape]
        object$shapeRes <- cbind(Estimate = a, `Std. Error` = se)
        if (ci) {
            critical <- stats::qnorm((1 - level) / 2, lower.tail = FALSE)
            object$shapeRes <- cbind(
                object$shapeRes,
                binf = exp(p[shape] - critical * inference$se[shape]),
                bsup = exp(p[shape] + critical * inference$se[shape])
            )
        }
        rownames(object$shapeRes) <- sub(
            "log_",
            "",
            names(p)[shape],
            fixed = TRUE
        )
    }
    object$correlationRes <- NULL
    if (identical(object$selectionVersion, 2L)) {
        at <- object$index$rho
        critical <- stats::qnorm((1 + level) / 2)
        object$correlationRes <- cbind(
            Estimate = object$rho,
            "Std. Error (delta)" = (1 - object$rho^2) * inference$se[at],
            binf = tanh(p[at] - critical * inference$se[at]),
            bsup = tanh(p[at] + critical * inference$se[at])
        )
        rownames(object$correlationRes) <- if (length(at) == 1L) {
            "rho"
        } else {
            c("rho1", "rho0")
        }
    }
    object$momentRes <- NULL
    object$momentAccuracy <- NULL
    for (n in c("Eu", "Varu", "Expu", "sigmauSq", "sigmavSq", "theta", "mu")) {
        object[[n]] <- NULL
    }
    if (moments) {
        mt <- lapply(views, function(v) {
            tryCatch(
                .sfa_report_moments(
                    v,
                    efficiency = efficiency && isTRUE(object$logDepVar)
                ),
                error = function(e) {
                    out <- data.frame(
                        sigmauSq = NA_real_,
                        sigmavSq = NA_real_,
                        Eu = NA_real_,
                        Varu = NA_real_
                    )
                    if (efficiency && isTRUE(object$logDepVar)) {
                        out$Expu <- NA_real_
                    }
                    attr(out, "notes") <- paste(
                        "Moment evaluation unavailable:",
                        conditionMessage(e)
                    )
                    out
                }
            )
        })
        object$reportNotes <- unique(c(
            object$reportNotes,
            unlist(lapply(mt, attr, "notes"), use.names = FALSE)
        ))
        columns <- unique(unlist(lapply(mt, names), use.names = FALSE))
        object$momentRes <- as.data.frame(do.call(
            rbind,
            lapply(mt, function(m) {
                x <- vapply(m, mean, numeric(1))
                x[columns]
            })
        ))
        object$momentAccuracy <- lapply(mt, attr, "expuAccuracy")
        names(object$momentRes) <- columns
        rownames(object$momentRes) <- if (length(views) > 1L) {
            if (identical(object$switchingVersion, 2L)) {
                paste0("Regime ", c(1L, 0L))
            } else {
                paste0(
                    if (identical(object$mixtureKind, "nlc")) {
                        "Technology "
                    } else {
                        "Class "
                    },
                    seq_along(views)
                )
            }
        } else {
            if (identical(object$mixtureKind, "nlc")) {
                "Technology 1"
            } else {
                "Frontier"
            }
        }
        names(object$momentAccuracy) <- rownames(object$momentRes)
        if (length(views) == 1L) {
            for (n in names(object$momentRes)) {
                object[[n]] <- object$momentRes[[n]][1L]
            }
        }
    }
    kind <- .sfa_report_kind(object)
    op <- if (kind == "selection") {
        object$ols2stepParam
    } else {
        object$olsParam
    }
    ose <- if (kind == "selection") {
        object$ols2stepStder
    } else {
        object$olsStder
    }
    osq <- if (kind == "selection") {
        object$ols2stepSigmasq
    } else {
        object$olsSigmasq
    }
    object$olsRes <- object$ols2StepRes <- NULL
    if (!is.null(op) && !is.null(ose)) {
        if (length(op) != length(ose)) {
            stop("OLS coefficient and error lengths differ.", call. = FALSE)
        }
        df <- nobs.sfacross(object) - length(op)
        tab <- .sfa_report_table(
            c(op, sigmaSq = osq),
            c(ose, NA_real_),
            ci = ci,
            level = level,
            df = df
        )
        if (kind == "selection") {
            object$ols2StepRes <- tab
        } else {
            object$olsRes <- tab
        }
    }
    object$AIC <- ic.sfacross(object, "AIC")
    object$BIC <- ic.sfacross(object, "BIC")
    object$HQIC <- ic.sfacross(object, "HQIC")
    object$likelihoodNobs <- nobs.sfacross(object)
    object$integration <- .sfa_report_integration(object)
    object$chisq <- if (!is.null(object$olsLoglik)) {
        2 * (object$mlLoglik - object$olsLoglik)
    } else {
        NULL
    }
    object$df <- NULL
    object$diagnosticNotes <- if (
        is.null(object$AgostinoTest) && kind != "lcm"
    ) {
        "D'Agostino diagnostic is unavailable (fewer than 20 usable OLS residuals or not recorded)."
    } else {
        character()
    }
    class(object) <- unique(c(
        paste0(
            "summary.",
            switch(
                kind,
                cross = "sfacross",
                lcm = if (identical(object$mixtureKind, "nlc")) {
                    "sfanlccross"
                } else {
                    "sfalcmcross"
                },
                selection = "sfaselectioncross"
            )
        ),
        if (kind == "lcm" && inherits(object, "sfamixturecross")) {
            "summary.sfamixturecross"
        },
        sub("^summary[.]", "", class(object))
    ))
    object
}

# Resolve the console width used by summary headings and fields ----------
.sfa_report_width <- function() {
    width <- getOption("width", 80L)
    if (!is.numeric(width) || length(width) != 1L || !is.finite(width)) {
        width <- 80L
    }
    as.integer(max(10, min(78, width)))
}

# Frame a console heading without an initial blank line ----------
.sfa_report_section <- function(title) {
    width <- .sfa_report_width()
    rule <- strrep("-", width)
    cat(
        rule,
        "\n",
        paste(strwrap(title, width = width), collapse = "\n"),
        "\n",
        rule,
        "\n",
        sep = ""
    )
    invisible(NULL)
}

# Align a summary label and value within the console width ----------
.sfa_report_field <- function(label, value) {
    width <- .sfa_report_width()
    label <- paste0(label, ":")
    value <- paste(value %||% "not recorded", collapse = " ")
    gap <- width - nchar(label, type = "width") - nchar(value, type = "width")
    if (gap >= 1L) {
        cat(label, strrep(" ", gap), value, "\n", sep = "")
    } else {
        cat(
            paste(
                strwrap(paste(label, value), width = width, exdent = 2L),
                collapse = "\n"
            ),
            "\n",
            sep = ""
        )
    }
    invisible(NULL)
}

# Format coefficient columns by name ----------
.sfa_report_coefficients <- function(table, digits) {
    display <- matrix(
        "NA",
        nrow(table),
        ncol(table),
        dimnames = dimnames(table)
    )
    for (j in seq_len(ncol(table))) {
        value <- table[, j]
        name <- colnames(table)[j]
        if (name == "Pr(>|z|)") {
            display[, j] <- format.pval(
                value,
                digits = digits,
                eps = .Machine$double.eps,
                na.form = "NA"
            )
        } else {
            scientific <- rep(name == "Gradient", length(value)) |
                (is.finite(value) &
                    value != 0 &
                    (abs(value) < 10^(-digits) | abs(value) >= 1e8))
            for (i in seq_along(value)) {
                if (!is.na(value[i])) {
                    display[i, j] <- formatC(
                        value[i],
                        digits = digits,
                        format = if (scientific[i]) "e" else "f"
                    )
                }
            }
        }
    }
    if (
        isTRUE(getOption("show.signif.stars", TRUE)) &&
            "Pr(>|z|)" %in% colnames(table)
    ) {
        p <- table[, "Pr(>|z|)"]
        stars <- rep("", length(p))
        ok <- !is.na(p)
        stars[ok] <- as.character(stats::symnum(
            p[ok],
            corr = FALSE,
            cutpoints = c(0, .001, .01, .05, .1, 1),
            symbols = c("***", "**", "*", ".", " "),
            na = FALSE
        ))
        display <- cbind(display, stars)
        colnames(display)[ncol(display)] <- ""
    }
    print(noquote(display), right = TRUE)
    invisible(table)
}

# Validate available covariance blocks ----------
.sfa_report_partial_se <- function(V) {
    at <- which(is.finite(diag(V)))
    se <- rep(NA_real_, nrow(V))
    if (!length(at)) {
        return(list(se = se, notes = "No usable covariance is available."))
    }
    checked <- .sfa_report_se(V[at, at, drop = FALSE])
    se[at] <- checked$se
    list(se = se, notes = checked$notes)
}

# Print shared first- and second-order convergence diagnostics ----------
.sfa_report_convergence <- function(diagnostics, digits) {
    if (!is.null(diagnostics)) {
        .sfa_report_field(
            "Optimizer reported convergence",
            diagnostics$backend_success
        )
        .sfa_report_field("KKT1", diagnostics$kkt1 %||% NA)
        .sfa_report_field("KKT2", diagnostics$kkt2 %||% NA)
        active_bounds <- any(
            c(diagnostics$active_lower, diagnostics$active_upper),
            na.rm = TRUE
        )
        .sfa_report_field(
            if (active_bounds) {
                "Projected score maximum"
            } else {
                "Maximum absolute score"
            },
            format(
                if (active_bounds) {
                    diagnostics$projected_gradient_max
                } else {
                    diagnostics$gradient_max
                },
                digits = digits
            )
        )
        .sfa_report_field(
            "KKT1 tolerance (gradtol)",
            format(diagnostics$gradient_tolerance, digits = digits)
        )
        .sfa_report_field(
            "KKT2 relative tolerance",
            format(diagnostics$kkt2_tolerance %||% NA_real_, digits = digits)
        )
        if (
            any(
                c(diagnostics$active_lower, diagnostics$active_upper),
                na.rm = TRUE
            )
        ) {
            .sfa_report_field(
                "Active parameter bounds",
                sum(
                    diagnostics$active_lower | diagnostics$active_upper,
                    na.rm = TRUE
                )
            )
            .sfa_report_field(
                "KKT2 check",
                diagnostics$kkt2_method %||% "not recorded"
            )
            .sfa_report_field(
                "KKT2 critical dimension",
                diagnostics$kkt2_dimension %||% NA_integer_
            )
        }
        .sfa_report_field(
            "Full information min. eigenvalue",
            format(diagnostics$information_min_eigenvalue, digits = digits)
        )
        .sfa_report_field(
            "Full information condition number",
            format(diagnostics$information_condition, digits = digits)
        )
    } else {
        .sfa_report_field("KKT1", NA)
        .sfa_report_field("KKT2", NA)
        cat(paste0(
            "Note: KKT checks were not recorded; ",
            "refit to compute them.\n"
        ))
    }
    invisible(NULL)
}

# Frame significance codes and the saved estimation date once ----------
.sfa_report_footer <- function(date = NULL) {
    footer <- character()
    if (isTRUE(getOption("show.signif.stars", TRUE))) {
        footer <- c(
            footer,
            "Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1"
        )
    }
    if (!is.null(date)) {
        date <- as.character(date)
        date <- date[!is.na(date) & nzchar(trimws(date))]
        footer <- c(footer, date)
    }
    if (length(footer)) {
        width <- .sfa_report_width()
        rule <- strrep("-", width)
        cat(rule, "\n", sep = "")
        for (line in footer) {
            cat(
                if (nchar(line, type = "width") <= width) {
                    line
                } else {
                    paste(strwrap(line, width = width), collapse = "\n")
                },
                "\n",
                sep = ""
            )
        }
        cat(rule, "\n", sep = "")
    }

    invisible(NULL)
}

# Select coefficient names or positions for interval extraction ----------
.sfa_coefficient_selection <- function(parm, labels) {
    if (is.null(parm)) {
        return(seq_along(labels))
    }
    if (is.character(parm)) {
        at <- match(parm, labels)
    } else if (is.numeric(parm) && is.null(dim(parm))) {
        if (any(!is.finite(parm)) || any(parm != floor(parm))) {
            stop(
                "Coefficient positions must be finite integers.",
                call. = FALSE
            )
        }
        at <- parm
    } else {
        stop("Select coefficients by name or integer position.", call. = FALSE)
    }
    if (
        !length(at) ||
            anyNA(at) ||
            anyDuplicated(at) ||
            any(!at %in% seq_along(labels))
    ) {
        stop(
            if (is.numeric(parm)) {
                "Invalid, empty or duplicated coefficient positions."
            } else {
                "Unknown, empty or duplicated coefficient selection."
            },
            call. = FALSE
        )
    }
    as.integer(at)
}

# Display natural-scale shapes with the delta-method label ----------
.sfa_report_shapes <- function(table, digits) {
    .sfa_report_section("Natural-scale shapes")
    cat(paste0(
        "Inference derived from log shapes; ",
        "no tests of a zero natural shape.\n"
    ))
    display <- table
    colnames(display)[colnames(display) == "Std. Error"] <- "Std. Error (delta)"
    print(display, digits = digits, na.print = "NA")
    invisible(NULL)
}
