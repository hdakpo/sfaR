################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Internal support for bounded-inefficiency frontiers
# ------------------------------------------------------------------------------

# Bounded frontier: families ----------
.sfa_bie_families <- c(
    "hnormal",
    "tnormal",
    "foldednormal",
    "exponential",
    "rayleigh",
    "uniform",
    "gamma",
    "lognormal",
    "wexponential",
    "lindley",
    "tslaplace",
    "genexponential",
    "weibull",
    "nakagami",
    "invgauss",
    "birnsaun",
    "gengamma",
    "betaexpo",
    "gb2"
)

# Bounded frontier: control ----------
.sfa_bie_control <- function(x) {
    defaults <- list(
        h = 0.1,
        smax = 4,
        adaptive = TRUE,
        final = TRUE,
        max_refinements = 4L,
        max_refits = 2L,
        loglik_tol = 1e-07,
        score_tol = 1e-06,
        moment_tol = 1e-07,
        mass_tol = 1e-07,
        effect_tol = 1e-06,
        require = TRUE
    )
    x <- .sfa_meta_controls(x, names(defaults), "intControl")
    out <- utils::modifyList(defaults, x)
    for (n in c("adaptive", "final", "require")) {
        .sfa_logical(out[[n]], n)
    }
    for (n in c(
        "h",
        "smax",
        "loglik_tol",
        "score_tol",
        "moment_tol",
        "mass_tol",
        "effect_tol"
    )) {
        .sfa_number(out[[n]], n, 0, strict = TRUE)
    }
    for (n in c("max_refinements", "max_refits")) {
        out[[n]] <- .sfa_number(out[[n]], n, 0, integer = TRUE)
    }
    if (out$h > out$smax || out$smax > 6 || out$smax < 2 || out$h < 1e-05) {
        stop(
            "DE controls require 2 <= smax <= 6 and 1e-5 <= h <= smax.",
            call. = FALSE
        )
    }
    if (ceiling(out$smax / out$h) * 2^out$max_refinements > 20000) {
        stop(
            "Requested bounded DE refinement exceeds the 40,001-node budget.",
            call. = FALSE
        )
    }
    out
}

# Bounded frontier: grid ----------
.sfa_bie_grid <- function(control, level = 0L) {
    h <- control$h / 2^level
    M <- ceiling(control$smax / h)
    q <- de_tanhsinh01_nodes_log(h = h, M = as.integer(M))
    list(log_t = q$logt, log_w = q$logw, h = h, M = M, level = level)
}

# Bounded frontier: layout ----------
.sfa_bie_layout <- function(c, bound_design, estimated) {
    old <- .sfa_lcm_indices(c)
    if (c$spec$name == "uniform") {
        keep <- c(old$frontier, old$noise)
        names <- c$localnames[keep]
        ix <- list(
            beta = seq_len(c$nXvar),
            phi = c$nXvar + seq_len(c$nvZVvar),
            delta = integer(),
            location = integer(),
            shape = integer()
        )
    } else {
        keep <- seq_along(c$localnames)
        names <- c$localnames
        ix <- list(
            beta = old$frontier,
            phi = old$noise,
            delta = old$scale,
            location = if (c$scaling) {
                c(old$tau, old$cu)
            } else {
                old$location %||% integer()
            },
            shape = old$shape %||% integer()
        )
    }
    ix$bound <- if (estimated) {
        length(names) + seq_len(ncol(bound_design$matrix))
    } else {
        integer()
    }
    names <- c(
        names,
        if (estimated) paste0("logB_", colnames(bound_design$matrix))
    )
    list(index = ix, names = make.unique(names), keep = keep)
}

# Bounded frontier: states ----------
.sfa_bie_states <- function(
    p,
    object,
    M = object$matrices,
    y = object$y,
    log_bound = object$fixedLogBound,
    active = rep(TRUE, nrow(M$Xvar))
) {
    if (any(!active)) {
        M <- lapply(M, function(a) {
            a[!active, ] <- 0
            a
        })
        if (!is.null(y)) {
            y[!active] <- 0
        }
        log_bound[!active] <- 0
    }
    ix <- object$index
    n <- nrow(M$Xvar)
    state <- matrix(
        0,
        n,
        8L,
        dimnames = list(
            NULL,
            c("epsilon", "mu", "Wu", "Wv", "logB", "shape1", "shape2", "shape3")
        )
    )
    state[, 1L] <- if (is.null(y)) {
        0
    } else {
        y - drop(M$Xvar %*% p[ix$beta])
    }
    state[, 4L] <- drop(M$vHvar %*% p[ix$phi])
    state[, 5L] <- if (length(ix$bound)) {
        drop(M$Bvar %*% p[ix$bound])
    } else {
        log_bound
    }
    jac <- lapply(seq_len(8L), function(i) matrix(0, n, length(p)))
    jac[[1L]][, ix$beta] <- -M$Xvar
    jac[[4L]][, ix$phi] <- M$vHvar
    if (length(ix$bound)) {
        jac[[5L]][, ix$bound] <- M$Bvar
    }
    if (object$udist != "uniform") {
        if (object$scaling) {
            lh <- drop(M$uHvar %*% p[ix$delta])
            h <- exp(lh)
            state[, 2L] <- p[ix$location[1L]] * h
            state[, 3L] <- p[ix$location[2L]] + 2 * lh
            jac[[2L]][, ix$delta] <- M$uHvar * state[, 2L]
            jac[[2L]][, ix$location[1L]] <- h
            jac[[3L]][, ix$delta] <- 2 * M$uHvar
            jac[[3L]][, ix$location[2L]] <- 1
        } else {
            state[, 3L] <- drop(M$uHvar %*% p[ix$delta])
            jac[[3L]][, ix$delta] <- M$uHvar
            if (length(ix$location)) {
                state[, 2L] <- drop(M$muHvar %*% p[ix$location])
                jac[[2L]][, ix$location] <- M$muHvar
            }
        }
        for (j in seq_along(ix$shape)) {
            state[, 5L + j] <- p[ix$shape[j]]
            jac[[5L + j]][, ix$shape[j]] <- 1
        }
    }
    list(state = state, jacobian = jac)
}

# Bounded frontier: local ----------
.sfa_bie_local <- function(
    states,
    object,
    grid = object$grid,
    kind = 0L,
    order = 0L,
    active = rep(1, nrow(states))
) {
    order <- .sfa_number(order, "derivative order", 0, 2, integer = TRUE)
    kind <- .sfa_number(kind, "local quantity", 0, 10, integer = TRUE)
    if (
        !is.matrix(states) ||
            ncol(states) != 8L ||
            !nrow(states) ||
            any(!is.finite(states))
    ) {
        stop(
            "Bounded local states must be a finite nonempty eight-column matrix.",
            call. = FALSE
        )
    }
    data <- list(
        model = "sfaBIELocal",
        log_t = grid$log_t,
        log_w = grid$log_w,
        active = as.numeric(active),
        family = as.integer(match(object$udist, .sfa_bie_families) - 1L),
        S = object$S,
        kind = kind,
        derivativeOrder = order
    )
    a <- TMB::MakeADFun(
        data,
        list(parm = states),
        type = "Fun",
        DLL = "sfaTMB",
        silent = TRUE
    )
    on.exit(TMB::FreeADFun(a))
    matrix(
        as.numeric(a$report(as.numeric(states))$local),
        nrow(states),
        8^order,
        byrow = TRUE
    )
}

# Bounded frontier: scores ----------
.sfa_bie_scores <- function(
    p,
    object,
    grid = object$grid,
    M = object$matrices,
    y = object$y,
    log_bound = object$fixedLogBound,
    weights = object$fitWeights,
    kind = 0L
) {
    s <- .sfa_bie_states(p, object, M, y, log_bound, active = weights > 0)
    G <- .sfa_bie_local(
        s$state,
        object,
        grid,
        kind,
        1L,
        as.numeric(weights > 0)
    )
    out <- matrix(0, nrow(G), length(p))
    for (j in seq_len(8L)) {
        out <- out + s$jacobian[[j]] * G[, j]
    }
    out[weights == 0, ] <- 0
    out <- out * weights
    colnames(out) <- names(p)
    out
}

# Bounded frontier: backend ----------
.sfa_bie_backend <- function(object, p, grid = object$grid) {
    M <- lapply(object$matrices, function(a) {
        a[object$fitWeights == 0, ] <- 0
        a
    })
    ix <- object$index
    y <- object$y
    y[object$fitWeights == 0] <- 0
    fixed <- object$fixedLogBound
    fixed[object$fitWeights == 0] <- 0
    native <- list(
        model = "sfaBIECross",
        X = M$Xvar,
        U = M$uHvar,
        V = M$vHvar,
        A = M$muHvar %||%
            matrix(0, length(object$y), 0),
        B = M$Bvar,
        y = y,
        weights = object$fitWeights,
        log_bound = fixed,
        beta = as.integer(ix$beta - 1L),
        delta = as.integer(ix$delta - 1L),
        phi = as.integer(
            ix$phi -
                1L
        ),
        location = as.integer(ix$location - 1L),
        shape = as.integer(ix$shape - 1L),
        bound_index = as.integer(ix$bound - 1L),
        family = as.integer(match(object$udist, .sfa_bie_families) - 1L),
        scaling = as.integer(object$scaling),
        S = object$S,
        log_t = grid$log_t,
        log_w = grid$log_w
    )
    ad <- sfaMakeAD(native, p)
    obs <- function(p, gradient = TRUE) {
        state <- .sfa_bie_states(
            p,
            object,
            active = object$fitWeights > 0
        )$state
        v <- .sfa_bie_reference(state, object, grid) * object$fitWeights
        v[object$fitWeights == 0] <- 0
        if (gradient) {
            attr(v, "gradient") <- .sfa_bie_scores(p, object, grid)
        }
        v
    }
    list(
        ad = list(
            value_tot = function(p) {
                v <- ad$value_tot(p)
                if (is.finite(v)) as.numeric(v) else -Inf
            },
            grad_tot = ad$grad_tot,
            hess = ad$hess
        ),
        raw_ad = ad,
        obs_fun = obs,
        obs_value = function(p) obs(p, FALSE),
        free = function() TMB::FreeADFun(ad$obj_tot),
        intRule = "bounded-de",
        intInfo = list(rule = "bounded-de")
    )
}

# Bounded frontier: accuracy ----------
.sfa_bie_accuracy <- function(object, p, control, level = 0L) {
    state <- .sfa_bie_states(p, object, active = object$fitWeights > 0)$state
    active <- object$fitWeights > 0
    grid <- .sfa_bie_grid(control, level)
    old <- NULL
    history <- list()
    passed <- FALSE
    mass <- t(vapply(
        which(active),
        function(i) .sfa_bie_parent_mass(state[i, ], object$udist),
        numeric(2)
    ))
    for (k in seq.int(level, control$max_refinements)) {
        grid <- .sfa_bie_grid(control, k)
        ll <- drop(.sfa_bie_local(state, object, grid, 0L, active = active))
        score <- .sfa_bie_scores(p, object, grid)
        moments <- do.call(
            cbind,
            lapply(c(1L, 2L, 3L, 4L), function(kind) {
                drop(.sfa_bie_local(state, object, grid, kind, active = active))
            })
        )
        effects <- .sfa_bie_scores(
            p,
            object,
            grid,
            weights = as.numeric(active),
            kind = 1L
        )
        logmass <- drop(.sfa_bie_local(
            state,
            object,
            grid,
            7L,
            active = active
        ))[active] +
            mass[, "constant"]
        mass_error <- max(abs(logmass - mass[, "logcdf"]))
        row <- data.frame(
            level = k,
            nodes = length(grid$log_t),
            loglik_change = NA_real_,
            score_change = NA_real_,
            moment_change = NA_real_,
            effect_change = NA_real_,
            total_score_change = NA_real_,
            total_loglik_change = NA_real_,
            mass_error = mass_error
        )
        if (!is.null(old)) {
            row$loglik_change <- max(abs(ll[active] - old$ll[active]))
            row$score_change <- max(abs(
                score[active, , drop = FALSE] -
                    old$score[active, , drop = FALSE]
            ))
            row$total_score_change <- max(abs(
                colSums(score) - colSums(old$score)
            ))
            row$total_loglik_change <- abs(sum(
                (ll - old$ll) * object$fitWeights
            ))
            row$moment_change <- max(
                abs(
                    moments[active, , drop = FALSE] -
                        old$moments[active, , drop = FALSE]
                ) /
                    pmax(1, abs(moments[active, , drop = FALSE]))
            )
            row$effect_change <- max(
                abs(
                    effects[active, , drop = FALSE] -
                        old$effects[active, , drop = FALSE]
                ) /
                    pmax(1, abs(effects[active, , drop = FALSE]))
            )
            passed <- all(is.finite(c(
                row$loglik_change,
                row$score_change,
                row$moment_change,
                row$total_score_change,
                row$total_loglik_change,
                row$effect_change,
                mass_error
            ))) &&
                row$loglik_change <= control$loglik_tol &&
                row$score_change <= control$score_tol &&
                row$moment_change <= control$moment_tol &&
                is.finite(mass_error) &&
                mass_error <= control$mass_tol &&
                is.finite(row$effect_change) &&
                row$effect_change <= control$effect_tol &&
                row$total_score_change <= control$score_tol &&
                row$total_loglik_change <=
                    control$loglik_tol *
                        max(1, abs(sum(ll * object$fitWeights)))
        }
        history[[length(history) + 1L]] <- row
        if (passed) {
            break
        }
        old <- list(
            ll = ll,
            score = score,
            moments = moments,
            effects = effects
        )
    }
    list(grid = grid, passed = passed, history = do.call(rbind, history))
}

# Bounded frontier: we_logcdf ----------
.sfa_bie_we_logcdf <- function(logr, loga) {
    r <- exp(logr)
    a <- exp(loga)
    if (logr < -700) {
        return(log1p(a) + 2 * logr - log(2))
    }
    if (r > 50) {
        return(0)
    }
    if (r < 1 && loga + logr < 0) {
        value <- stats::integrate(
            function(t) {
                exp(-r * sqrt(t) + .sfa_bie_logrel(loga + logr + log(t) / 2))
            },
            0,
            1,
            rel.tol = 1e-10,
            abs.tol = 0,
            subdivisions = 200L
        )$value
        return(log1p(a) + 2 * logr - log(2) + log(value))
    }
    survival <- -r + log1p(r * exp(.sfa_bie_logrel(loga + logr)))
    .log1mexp(survival)
}

# Bounded frontier: parent_mass ----------
.sfa_bie_parent_mass <- function(x, f) {
    ls <- x[3] / 2
    lu <- x[5]
    lr <- lu - ls
    r <- exp(lr)
    su <- exp(ls)
    a <- exp(x[6])
    b <- exp(x[7])
    q <- exp(x[8])
    ln2 <- log(2)
    h <- .HALF_LOG2PI
    constant <- switch(
        f,
        hnormal = ln2 - ls - h,
        tnormal = -ls -
            h -
            0.5 * (x[2] / su)^2 -
            pnorm(x[2] / su, log.p = TRUE),
        foldednormal = -ls - h - 0.5 * (x[2] / su)^2,
        exponential = -ls,
        rayleigh = -2 * ls,
        uniform = -lu,
        gamma = -a * ls - lgamma(a),
        lognormal = -ls -
            h,
        wexponential = log1p(a) - 2 * ls,
        lindley = -ls - log1p(su),
        tslaplace = log1p(a) -
            log1p(2 * a) -
            ls,
        genexponential = ln2 - 2 * ls,
        weibull = x[6] - a * ls,
        nakagami = ln2 +
            a * x[6] -
            lgamma(a) -
            2 * a * ls,
        invgauss = 0.5 * (x[6] + ls) - h,
        birnsaun = -ln2 -
            x[6] -
            ls -
            h,
        gengamma = x[7] - exp(x[6]) * ls - lgamma(exp(x[6] - x[7])),
        betaexpo = -a *
            ls -
            lbeta(a, b),
        gb2 = x[6] - exp(x[6] + x[7]) * ls - lbeta(b, q)
    )
    logcdf <- switch(
        f,
        hnormal = ln2 + .log_pnorm_diff(0, r, r),
        tnormal = .log_pnorm_diff(-x[2] / su, (exp(lu) - x[2]) / su, r) -
            pnorm(x[2] / su, log.p = TRUE),
        foldednormal = .log_pnorm_diff(
            (-exp(lu) -
                x[2]) /
                su,
            (exp(lu) - x[2]) / su,
            2 * r
        ),
        exponential = .log1mexp(-r),
        rayleigh = .log1mexp(
            -0.5 *
                r *
                r
        ),
        uniform = 0,
        gamma = stats::pgamma(r, shape = a, log.p = TRUE),
        lognormal = pnorm(
            (lu -
                x[2]) /
                su,
            log.p = TRUE
        ),
        wexponential = .sfa_bie_we_logcdf(lr, x[6]),
        lindley = .logspace_add(
            .log1mexp(-r) -
                log1p(su),
            ls - log1p(su) + stats::pgamma(r, 2, log.p = TRUE)
        ),
        tslaplace = .logspace_add(
            log1p(a) -
                log1p(2 * a) +
                .log1mexp(-r),
            x[6] - log1p(2 * a) + .sfa_bie_we_logcdf(lr, x[6])
        ),
        genexponential = 2 * .log1mexp(-r),
        weibull = .log1mexp(-exp(a * lr)),
        nakagami = stats::pgamma(
            a *
                r *
                r,
            shape = a,
            log.p = TRUE
        ),
        invgauss = {
            d <- exp(lr / 2) - exp(-lr / 2)
            z <- -sqrt(a) * (exp(lr / 2) + exp(-lr / 2))
            .logspace_add(
                pnorm(sqrt(a) * d, log.p = TRUE),
                -0.5 * a * d * d + .lg_pnorm(z)
            )
        },
        birnsaun = pnorm((exp(lr / 2) - exp(-lr / 2)) / a, log.p = TRUE),
        gengamma = stats::pgamma(
            exp(
                b *
                    lr
            ),
            shape = a / b,
            log.p = TRUE
        ),
        betaexpo = if (lr < -700) {
            a * lr - log(a) - lbeta(a, b)
        } else {
            stats::pbeta(-expm1(-r), a, b, log.p = TRUE)
        },
        gb2 = if (
            a *
                lr <
                -700
        ) {
            b * a * lr - log(b) - lbeta(b, q)
        } else {
            stats::pbeta(plogis(a * lr), b, q, log.p = TRUE)
        }
    )
    c(constant = unname(constant), logcdf = unname(logcdf))
}

# Bounded frontier: order ----------
.sfa_bie_order <- function(x, f) {
    if (f %in% c("rayleigh", "wexponential", "genexponential")) {
        return(2)
    }
    if (f %in% c("gamma", "weibull", "gengamma", "betaexpo")) {
        return(exp(x[6]))
    }
    if (f == "nakagami") {
        return(2 * exp(x[6]))
    }
    if (f == "gb2") {
        return(exp(x[6] + x[7]))
    }
    1
}

# Bounded frontier: logrel ----------
.sfa_bie_logrel <- function(x) {
    v <- numeric(length(x))
    small <- x < -3
    large <- x > 6
    z <- exp(x[small])
    z2 <- z * z
    v[small] <- -z / 2 + z2 / 24 - z2 * z2 / 2880 + z2 * z2 * z2 / 181440
    v[large] <- -x[large]
    mid <- !small & !large
    v[mid] <- log(-expm1(-exp(x[mid]))) - x[mid]
    v
}

# Bounded frontier: remainder ----------
.sfa_bie_remainder <- function(x, lu, f) {
    ls <- x[3] / 2
    lr <- lu - ls
    r <- exp(lr)
    u <- exp(lu)
    a <- exp(x[6])
    switch(
        f,
        hnormal = -r^2 / 2,
        tnormal = x[2] * u * exp(-x[3]) - r^2 / 2,
        foldednormal = .logspace_add(0, 2 * x[2] * u * exp(-x[3])) -
            x[2] * u * exp(-x[3]) -
            r^2 / 2,
        exponential = -r,
        rayleigh = -r^2 / 2,
        uniform = rep(0, length(lu)),
        gamma = -r,
        lognormal = -lu - 0.5 * (lu - x[2])^2 * exp(-x[3]),
        wexponential = -r + .sfa_bie_logrel(x[6] + lr),
        lindley = -r + log1p(u),
        tslaplace = -r + log(2 - exp(-a * r)),
        genexponential = -r + .sfa_bie_logrel(lr),
        weibull = -exp(a * lr),
        nakagami = -a * r^2,
        invgauss = -1.5 *
            lu -
            0.5 *
                a *
                (exp(lr / 2) -
                    exp(-lr / 2))^2,
        birnsaun = -1.5 *
            lr +
            .logspace_add(0, lr) -
            (exp(lr / 2) - exp(-lr / 2))^2 /
                (2 *
                    a^2),
        gengamma = -exp(exp(x[7]) * lr),
        betaexpo = -exp(x[7]) *
            r +
            (a - 1) *
                .sfa_bie_logrel(lr),
        gb2 = -(exp(x[7]) + exp(x[8])) * .logspace_add(0, a * lr)
    )
}

# Bounded frontier: reference ----------
.sfa_bie_reference <- function(states, object, grid = object$grid, kind = 0L) {
    vapply(
        seq_len(nrow(states)),
        function(i) {
            x <- states[i, ]
            a <- .sfa_bie_order(x, object$udist)
            lu <- x[5] + grid$log_t / a
            u <- exp(lu)
            lp <- grid$log_w + .sfa_bie_remainder(x, lu, object$udist)
            post <- lp - 0.5 * ((x[1] + object$S * u) * exp(-x[4] / 2))^2
            lse <- function(z) {
                m <- max(z)
                if (!is.finite(m)) {
                    return(NA_real_)
                }
                m + log(sum(exp(z - m)))
            }
            z0 <- lse(lp)
            z1 <- lse(post)
            if (kind == 0L) {
                return(z1 - z0 - x[4] / 2 - .HALF_LOG2PI)
            }
            if (kind == 6L) {
                return(z1 + a * x[5] - log(a))
            }
            if (kind == 7L) {
                return(z0 + a * x[5] - log(a))
            }
            prior <- kind %in% c(2L, 4L, 9L, 10L)
            w <- exp(if (prior) lp - z0 else post - z1)
            if (kind %in% c(3L, 4L)) {
                return(sum(w * exp(-u)))
            }
            if (kind == 5L) {
                at <- w > 0
                return(sum(w[at] * exp(u[at])))
            }
            mean <- sum(w * u)
            if (kind %in% c(1L, 2L)) {
                return(mean)
            }
            variance <- sum(w * (u - mean)^2)
            if (kind == 10L) {
                return(sum(w * (u - mean)^3) / variance^1.5)
            }
            variance
        },
        numeric(1)
    )
}

# Bounded frontier: partial ----------
.sfa_bie_partial <- function(
    object,
    newData = NULL,
    variables = NULL,
    scale = c("variable", "design"),
    type = NULL,
    combine = "none",
    total = TRUE,
    details = FALSE,
    step = .Machine$double.eps^(1 / 5),
    tolerance = 1e-05,
    bound = NULL,
    ...
) {
    if (length(list(...))) {
        stop("Unused bounded partial-effect arguments.", call. = FALSE)
    }
    if (combine != "none") {
        stop(
            "combine applies to mixtures, not a single bounded frontier.",
            call. = FALSE
        )
    }
    scale <- match.arg(scale)
    if (is.null(type)) {
        type <- if (scale == "variable") {
            "total"
        } else {
            "frontier"
        }
    }
    type <- match.arg(type, c("total", "conditional", "frontier"))
    .sfa_logical(total, "total")
    .sfa_logical(details, "details")
    .sfa_number(step, "step", 0, strict = TRUE)
    .sfa_number(tolerance, "tolerance", 0, strict = TRUE)
    if (scale == "design" && !is.null(variables)) {
        stop("variables requires scale='variable'.", call. = FALSE)
    }
    d <- .sfa_bie_prediction(object, newData, bound, TRUE)
    M <- d$M
    ix <- object$index
    blocks <- c(
        "Xvar",
        "uHvar",
        "vHvar",
        if (object$parentSpec$location) "muHvar"
    )
    selected <- switch(
        type,
        total = blocks,
        conditional = setdiff(blocks, "Xvar"),
        frontier = "Xvar"
    )
    builder <- .pe_builder(
        object$formula,
        object$modelInfo,
        object$modelData,
        blocks
    )
    jb <- .pe_builder(
        object$formula,
        object$modelInfo,
        object$modelData,
        selected
    )
    bb <- if (object$estimatedBound) {
        .pe_builder(
            object$boundDesign$formula,
            object$boundDesign$info,
            object$modelData,
            "Qvar"
        )
    } else {
        NULL
    }
    component <- list(builder = builder, jac_builder = jb, selected = selected)
    if (scale == "variable") {
        variables <- .pe_check_variables(
            variables,
            d$data,
            list(component),
            bb,
            type,
            "posterior",
            TRUE
        )
    } else {
        variables <- unique(c(
            unlist(lapply(jb$build(d$data), colnames)),
            if (
                !is.null(bb) &&
                    type != "frontier"
            ) {
                colnames(M$Bvar)
            }
        ))
    }
    variables <- setdiff(variables, "(Intercept)")
    if (!length(variables)) {
        stop("No non-intercept effects are available.", call. = FALSE)
    }
    G <- .sfa_bie_local(d$states, object, kind = 1L, order = 1L)
    p <- object$mlParam
    n <- nrow(d$data)
    nv <- length(variables)
    zero <- function() {
        matrix(0, n, nv, dimnames = list(rownames(d$data), variables))
    }
    by <- setNames(
        lapply(
            c("frontier", "location", "scale", "noise", "bound"),
            function(z) zero()
        ),
        c("frontier", "location", "scale", "noise", "bound")
    )
    diagnostics <- list()
    base <- jb$build(d$data)
    for (v in variables) {
        if (scale == "variable") {
            if (v %in% jb$variables) {
                j <- .pe_jacobian(jb, d$data, v, base, step, tolerance)
                J <- j$J
                diagnostics[[v]] <- list(method = j$method, step = j$step)
            } else {
                J <- lapply(base, function(a) a * 0)
            }
        } else {
            J <- lapply(base, function(a) {
                z <- a * 0
                if (v %in% colnames(z)) {
                    z[, v] <- 1
                }
                z
            })
        }
        if ("Xvar" %in% names(J)) {
            by$frontier[, v] <- G[, 1L] * (-drop(J$Xvar %*% p[ix$beta]))
        }
        if ("vHvar" %in% names(J)) {
            by$noise[, v] <- G[, 4L] * drop(J$vHvar %*% p[ix$phi])
        }
        if (object$udist != "uniform") {
            if (object$scaling) {
                if ("uHvar" %in% names(J)) {
                    U <- J$uHvar[,
                        -which(colnames(J$uHvar) == "(Intercept)"),
                        drop = FALSE
                    ]
                    dh <- drop(U %*% p[ix$delta])
                    by$scale[, v] <- (G[, 2L] * d$states[, 2L] + 2 * G[, 3L]) *
                        dh
                }
            } else {
                if ("uHvar" %in% names(J)) {
                    by$scale[, v] <- G[, 3L] * drop(J$uHvar %*% p[ix$delta])
                }
                if ("muHvar" %in% names(J)) {
                    by$location[, v] <- G[, 2L] *
                        drop(J$muHvar %*% p[ix$location])
                }
            }
        }
        if (!is.null(bb) && type != "frontier") {
            if (scale == "variable") {
                if (v %in% bb$variables) {
                    j <- .pe_jacobian(
                        bb,
                        d$data,
                        v,
                        bb$build(d$data),
                        step,
                        tolerance
                    )
                    Q <- j$J$Qvar
                } else {
                    Q <- M$Bvar * 0
                }
            } else {
                Q <- M$Bvar * 0
                if (v %in% colnames(Q)) {
                    Q[, v] <- 1
                }
            }
            by$bound[, v] <- G[, 5L] * drop(Q %*% p[ix$bound])
        }
    }
    effects <- Reduce(`+`, by)
    format <- function(a) {
        a[!d$active, ] <- NA_real_
        o <- as.data.frame(a, check.names = FALSE)
        names(o) <- paste0("Pu_", variables)
        o
    }
    value <- format(effects)
    attr(value, "derivative_scale") <- scale
    attr(value, "effect_type") <- type
    attr(
        value,
        "calculation"
    ) <- "Native AD state derivatives with checked formula Jacobians including log bound"
    if (!details) {
        return(value)
    }
    list(
        effects = value,
        by_equation = lapply(by, format),
        variables = variables,
        type = type,
        jacobian_diagnostics = diagnostics,
        bound = exp(d$states[, 5L]),
        note = "Fitted coefficients and the modeled response are held fixed."
    )
}

# Bounded frontier: require ----------
.sfa_bie_require <- function(object) {
    if (!inherits(object, "sfabiecross") || !identical(object$bieVersion, 1L)) {
        stop("A current sfabiecross fit is required.", call. = FALSE)
    }
    invisible(object)
}

# Bounded frontier: data ----------
.sfa_bie_data <- function(
    object,
    newData = NULL,
    bound = NULL,
    response = TRUE,
    wanted = NULL
) {
    .sfa_bie_require(object)
    data <- newData %||% object$modelData
    if (!is.data.frame(data) || !nrow(data)) {
        stop("newData must be a nonempty data frame.", call. = FALSE)
    }
    active <- if (is.null(newData)) {
        object$fitWeights > 0
    } else {
        rep(TRUE, nrow(data))
    }
    if (any(!active)) {
        rn <- rownames(data)
        data[!active, ] <- data[
            rep(which(active)[1L], sum(!active)),
            ,
            drop = FALSE
        ]
        rownames(data) <- rn
    }
    if (is.null(wanted)) {
        wanted <- c(
            "Xvar",
            "uHvar",
            "vHvar",
            if (object$parentSpec$location) "muHvar"
        )
    }
    M <- .sfa_lcm_design(
        object$formula,
        object$modelInfo,
        data,
        wanted,
        response
    )
    y <- if (response) {
        M$Yvar
    } else {
        NULL
    }
    M$Yvar <- NULL
    if (object$scaling && "uHvar" %in% names(M)) {
        M$uHvar <- M$uHvar[,
            -which(colnames(M$uHvar) == "(Intercept)"),
            drop = FALSE
        ]
    }
    M$Bvar <- if (object$estimatedBound) {
        .sfa_lcm_design(
            object$boundDesign$formula,
            object$boundDesign$info,
            data,
            "Qvar"
        )$Qvar
    } else {
        matrix(0, nrow(data), 0)
    }
    if (object$estimatedBound) {
        if (!is.null(bound)) {
            stop(
                "A fixed prediction bound override requires a fixed-bound fit.",
                call. = FALSE
            )
        }
        logB <- rep(0, nrow(data))
    } else {
        value <- bound
        if (is.null(value)) {
            if (is.null(newData)) {
                value <- exp(object$fixedLogBound)
            } else if (length(object$fixedBound) == 1L) {
                value <- object$fixedBound
            } else {
                stop(
                    "Supply bound for explicit new data from a fixed-vector-bound fit.",
                    call. = FALSE
                )
            }
        }
        if (
            !is.numeric(value) ||
                !length(value) %in% c(1L, nrow(data)) ||
                any(!is.finite(value)) ||
                any(value <= 0)
        ) {
            stop(
                "Prediction bounds must be positive finite values, scalar or one per row.",
                call. = FALSE
            )
        }
        logB <- rep(log(value), length.out = nrow(data))
    }
    list(data = data, M = M, y = y, logB = logB, active = active)
}

# Bounded frontier: prediction ----------
.sfa_bie_prediction <- function(
    object,
    newData = NULL,
    bound = NULL,
    response = TRUE
) {
    d <- .sfa_bie_data(object, newData, bound, response)
    d$states <- .sfa_bie_states(object$mlParam, object, d$M, d$y, d$logB)$state
    d
}

# Bounded frontier: quantile ----------
.sfa_bie_quantile <- function(states, object, probability, tolerance = 1e-09) {
    full <- drop(.sfa_bie_local(states, object, kind = 6L))
    lower <- rep(0, nrow(states))
    upper <- exp(states[, 5L])
    for (k in seq_len(45L)) {
        value <- (lower + upper) / 2
        part <- states
        part[, 5L] <- log(value)
        cdf <- exp(drop(.sfa_bie_local(part, object, kind = 6L)) - full)
        if (any(!is.finite(cdf))) {
            stop(
                "Nonfinite posterior CDF; refine the bounded quadrature.",
                call. = FALSE
            )
        }
        at <- cdf < probability
        lower[at] <- value[at]
        upper[!at] <- value[!at]
        if (max((upper - lower) / exp(states[, 5L])) < tolerance) {
            break
        }
    }
    (lower + upper) / 2
}


# Simulate inefficiency from the normalized bounded prior ----------
.sfa_bie_rprior <- function(object) {
    d <- .sfa_bie_prediction(object, response = FALSE)
    x <- d$states
    B <- exp(x[, 5L])
    target <- log(stats::runif(nrow(x)))
    if (object$udist == "uniform") {
        return(B * exp(target))
    }
    full <- drop(.sfa_bie_local(x, object, kind = 7L))
    lo <- rep(0, nrow(x))
    hi <- B
    for (j in seq_len(45L)) {
        mid <- (lo + hi) / 2
        part <- x
        part[, 5L] <- log(mid)
        cdf <- drop(.sfa_bie_local(part, object, kind = 7L)) - full
        if (any(!is.finite(cdf))) {
            stop("Could not invert the bounded prior CDF.", call. = FALSE)
        }
        below <- cdf < target
        lo[below] <- mid[below]
        hi[!below] <- mid[!below]
    }
    (lo + hi) / 2
}
