################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: nakagami - normal
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Model and notation
# Y_i denotes the response on the modeled formula scale.
# Distribution statements are conditional on the model covariates.
# Y_i = x_i' beta + V_i - S*U_i, with U_i and V_i independent.
# V_i ~ N(0, sigma_v_i^2).
# S = 1 gives production/profit orientation and S = -1 gives cost orientation.

# Distribution and parameterization
# Observation indices are omitted in the distribution formulas.
# The density is given for u > 0 and is zero for u < 0.
# Values at individual endpoints do not affect the distribution.
# For w = u/sigma_u,
# f_U(u) = 2*m^m*w^(2*m - 1)*exp(-m*w^2)/[sigma_u*Gamma(m)].
# Parameters satisfy sigma_u > 0 and m > 0.
# The implementation permits m below one-half.
# sigma_u = sqrt(E[U^2]), rather than the standard deviation of U.
# The shape m is called mu in the local R code.
# Gamma denotes the gamma function.

# Moments and special cases
# Let A = Gamma(m + 1/2)/[sqrt(m)*Gamma(m)].
# E[U] = sigma_u*A.
# Var(U) = sigma_u^2*(1 - A^2).
# At m = 1/2 this is half-normal with the same sigma_u.
# At m = 1 this is Rayleigh with Rayleigh scale sigma_u/sqrt(2).

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_mu.
# m = exp(log_mu).
# Shape parameters are common across observations.

# Numerical representation
# The transformation T = m*(U/sigma_u)^2 gives Gamma(m, rate = 1).
# GL and DE use U = sigma_u*sqrt(T/m).
# SL instead uses a truncated-normal importance proposal.
# Its proposal-weight second moment requires m > 1/4.
# PCF provides an alternative evaluation of the same normal convolution.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for nakagami-normal distribution (parabolic cylinder) The PCF
# integral and normal quadratic are evaluated together.
# Scores differentiate the shared centered integral by native forward AD.
cnakagaminormlikePCF <- function(
    parm,
    nXvar,
    nuZUvar,
    nvZVvar,
    uHvar,
    vHvar,
    Yvar,
    Xvar,
    S,
    wHvar,
    log_mu_bounds = c(-20, 20),
    gradient = TRUE
) {
    N <- length(Yvar)
    K <- length(parm)
    if (is.null(wHvar)) {
        wHvar <- rep(1, N)
    }
    if (length(wHvar) != N || any(!is.finite(wHvar)) || any(wHvar < 0)) {
        stop("Weights must be finite, nonnegative, and match Yvar.")
    }
    if (any(!is.finite(parm))) {
        return(.sfa_invalid(N, K))
    }
    beta <- parm[seq_len(nXvar)]
    delta <- parm[nXvar + seq_len(nuZUvar)]
    phi <- parm[nXvar + nuZUvar + seq_len(nvZVvar)]
    Wu <- drop(uHvar %*% delta)
    Wv <- drop(vHvar %*% phi)
    epsilon <- drop(Yvar - Xvar %*% beta)
    active <- wHvar > 0
    if (
        any(!is.finite(Wu[active])) ||
            any(!is.finite(Wv[active])) ||
            any(!is.finite(epsilon[active]))
    ) {
        return(.sfa_invalid(N, K))
    }
    log_mu <- parm[nXvar + nuZUvar + nvZVvar + 1L]
    if (log_mu <= log_mu_bounds[1L] || log_mu >= log_mu_bounds[2L]) {
        return(.sfa_invalid(N, K))
    }
    mu <- exp(log_mu)
    log_order <- log(2) + log_mu
    log_D <- .logspace_add(Wu, log_order + Wv)
    share_v <- plogis(log_order + Wv - Wu)
    share_u <- plogis(Wu - log_order - Wv)
    b <- exp((Wu - log_D) / 2)
    inv_sv <- exp(-Wv / 2)
    q <- S * epsilon * inv_sv
    z <- q * b
    d <- q * share_v / (1 + b)
    # Excluded rows do not enter a numerical kernel, even in extreme tails.
    pc <- list(
        logvalue = numeric(N),
        Aeta = numeric(N),
        Az = numeric(N),
        Aq = numeric(N),
        Ad = numeric(N)
    )
    if (any(active)) {
        raw <- tryCatch(
            pcf_centered_likelihood_cpp(
                log_order,
                z[active],
                q[active],
                d[active],
                gradient
            ),
            error = function(e) NULL
        )
        if (is.null(raw) || any(!is.finite(raw$logvalue))) {
            return(.sfa_invalid(N, K))
        }
        for (nm in names(pc)) {
            pc[[nm]][active] <- raw[[nm]]
        }
    }
    constant <- lgamma(mu + 0.5) +
        (2 * mu - 0.5) * log(2) -
        log(pi) +
        mu * log_mu
    ll <- constant + (mu - 0.5) * Wv - mu * log_D + pc$logvalue
    ll[!active] <- 0
    if (!gradient) {
        return(.finish(ll, NULL, wHvar))
    }
    zshare <- z * share_v / 2
    score <- cbind(
        Xvar * (-S * inv_sv * (b * pc$Az + pc$Aq + pc$Ad * share_v / (1 + b))),
        uHvar * (-mu * share_u + zshare * (pc$Az - pc$Ad)),
        vHvar *
            ((mu - 0.5) -
                mu * share_v -
                z * (1 + share_v) * pc$Az / 2 -
                q * pc$Aq / 2 +
                pc$Ad * (-d / 2 + zshare)),
        log_mu = mu *
            (digamma(mu + 0.5) +
                2 * log(2) +
                log_mu +
                1 +
                Wv -
                log_D -
                share_v) +
            pc$Aeta +
            zshare * (pc$Ad - pc$Az)
    )
    score[!active, ] <- 0
    .finish(ll, score, wHvar)
}

# log-likelihood for nakagami-normal distribution (generalized Gauss-Laguerre)
cnakagaminormlikeGL <- function(
    parm,
    nXvar,
    nuZUvar,
    nvZVvar,
    uHvar,
    vHvar,
    Yvar,
    Xvar,
    S,
    wHvar,
    nGL,
    log_mu_bounds = c(-20, 20),
    gradient = TRUE
) {
    N <- length(Yvar)
    K <- length(parm)
    if (is.null(wHvar)) {
        wHvar <- rep(1, N)
    }
    if (any(!is.finite(parm))) {
        return(.sfa_invalid(N, K))
    }
    beta <- parm[seq_len(nXvar)]
    delta <- parm[nXvar + seq_len(nuZUvar)]
    phi <- parm[nXvar + nuZUvar + seq_len(nvZVvar)]
    log_mu <- parm[nXvar + nuZUvar + nvZVvar + 1L]
    if (log_mu <= log_mu_bounds[1L] || log_mu >= log_mu_bounds[2L]) {
        return(.sfa_invalid(N, K))
    }
    mu <- exp(log_mu)
    Wu <- drop(uHvar %*% delta)
    Wv <- drop(vHvar %*% phi)
    epsilon <- drop(Yvar - Xvar %*% beta)
    if (
        any(!is.finite(Wu)) || any(!is.finite(Wv)) || any(!is.finite(epsilon))
    ) {
        return(.sfa_invalid(N, K))
    }
    # .gl_deriv_rule returns NORMALISED log probabilities, the same data layout
    # the TMB atomic sfa_genlaguerre_rule_tmb uses, so Gamma(mu) cancels and no
    # lgamma term appears in ll.
    quad <- .gl_deriv_rule(nGL, mu)
    if (is.null(quad)) {
        return(.sfa_invalid(N, K))
    }
    node_x <- quad$x
    log_w <- quad$log_prob
    inv_sigma_v <- exp(-0.5 * Wv)
    susv <- S * exp(0.5 * (Wu - Wv))
    eps_sv <- epsilon * inv_sigma_v
    root <- sqrt(node_x / mu)
    root2 <- node_x / mu
    core <- .sfa_quad_core(root, log_w, susv, eps_sv)
    ll <- -0.5 * Wv + core$log_integral
    ll[core$bad_row] <- -1e100
    if (!gradient) {
        ll <- ll * wHvar
        ll[wHvar == 0] <- 0
        return(ll)
    }
    sc <- .sfa_quad_scores(core, susv, eps_sv, inv_sigma_v, root, root2)
    dx_dalpha <- quad$dx_dalpha
    if (any(!is.finite(dx_dalpha))) {
        return(.sfa_invalid(N, K))
    }
    ## log(mu) score, two halves in DIFFERENT units: `rel` already carries
    ## d alpha / d log(mu) = mu, so node_score is d/dlog(mu) and only the
    ## weight half takes the mu.
    ## Contrast the gamma, whose node image is node_x itself, so there dx_dalpha
    ## is a plain d/dP and both halves do.
    rel <- 0.5 * (mu * dx_dalpha / node_x - 1)
    node_score <- -susv *
        (eps_sv * core$pmean(root * rel) + susv * core$pmean(root2 * rel))
    weight_score <- core$pmean(quad$dlogprob_dalpha)
    score_log_mu <- node_score + mu * weight_score
    bad <- core$bad_row |
        !is.finite(sc$beta) |
        !is.finite(sc$Wu) |
        !is.finite(sc$Wv) |
        !is.finite(score_log_mu)
    if (all(bad)) {
        return(.sfa_invalid(N, K))
    }
    score <- cbind(
        Xvar * sc$beta,
        uHvar * sc$Wu,
        vHvar * sc$Wv,
        log_mu = score_log_mu
    )
    score[bad, ] <- 0
    ll <- ll * wHvar
    score <- score * wHvar
    zero <- wHvar == 0
    ll[zero] <- 0
    score[zero, ] <- 0
    attr(ll, "gradient") <- score
    ll
}

# log-likelihood for nakagami-normal distribution (exp-sinh quadrature)
cnakagaminormlikeDE <- function(
    parm,
    nXvar,
    nuZUvar,
    nvZVvar,
    uHvar,
    vHvar,
    Yvar,
    Xvar,
    wHvar,
    S,
    de,
    log_mu_bounds = c(-20, 20),
    gradient = TRUE
) {
    N <- length(Yvar)
    K <- length(parm)
    if (is.null(wHvar)) {
        wHvar <- rep(1, N)
    }
    # accepts the backend's normalized rule AND the raw object
    # select_de_grid_robust passes during grid selection
    rule <- .de_rule(de)
    x <- rule$x
    log_x <- rule$log_x
    log_base_weight <- rule$log_base_weight
    if (any(!is.finite(parm))) {
        return(.sfa_invalid(N, K))
    }
    beta <- parm[seq_len(nXvar)]
    delta <- parm[nXvar + seq_len(nuZUvar)]
    phi <- parm[nXvar + nuZUvar + seq_len(nvZVvar)]
    log_mu <- parm[nXvar + nuZUvar + nvZVvar + 1L]
    if (log_mu <= log_mu_bounds[1L] || log_mu >= log_mu_bounds[2L]) {
        return(.sfa_invalid(N, K))
    }
    mu <- exp(log_mu)
    Wu <- drop(uHvar %*% delta)
    Wv <- drop(vHvar %*% phi)
    epsilon <- drop(Yvar - Xvar %*% beta)
    if (
        any(!is.finite(Wu)) || any(!is.finite(Wv)) || any(!is.finite(epsilon))
    ) {
        return(.sfa_invalid(N, K))
    }
    inv_sigma_v <- exp(-0.5 * Wv)
    susv <- S * exp(0.5 * (Wu - Wv))
    eps_sv <- epsilon * inv_sigma_v
    root <- exp(0.5 * (log_x - log_mu))
    root2 <- exp(log_x - log_mu)
    # log_base_weight = logw - log_x, i.e. the DE weight with its Jacobian
    # divided out, so the node term is mu*log_x - x and not (mu-1)*log_x - x.
    # Term for term what sfa_kernel::nakagami_de_prepare computes.
    log_node_w <- log_base_weight + mu * log_x - x
    core <- .sfa_quad_core(root, log_node_w, susv, eps_sv)
    ll <- -lgamma(mu) - 0.5 * Wv + core$log_integral
    ll[core$bad_row] <- -1e100
    if (!gradient) {
        ll <- ll * wHvar
        ll[wHvar == 0] <- 0
        return(ll)
    }
    sc <- .sfa_quad_scores(core, susv, eps_sv, inv_sigma_v, root, root2)
    # the nodes do not move with mu here;
    # dA/dlog(mu) = -C/2, so the integrand contributes E[0.5 A C] and the node
    # weight contributes mu * E[log x]
    score_log_mu <- -mu *
        digamma(mu) +
        0.5 * susv * (eps_sv * sc$m1 + susv * sc$m2) +
        mu * core$pmean(log_x)
    bad <- core$bad_row |
        !is.finite(sc$beta) |
        !is.finite(sc$Wu) |
        !is.finite(sc$Wv) |
        !is.finite(score_log_mu)
    if (all(bad)) {
        return(.sfa_invalid(N, K))
    }
    score <- cbind(
        Xvar * sc$beta,
        uHvar * sc$Wu,
        vHvar * sc$Wv,
        log_mu = score_log_mu
    )
    score[bad, ] <- 0
    ll <- ll * wHvar
    score <- score * wHvar
    zero <- wHvar == 0
    ll[zero] <- 0
    score[zero, ] <- 0
    attr(ll, "gradient") <- score
    ll
}

# log-likelihood for nakagami-normal distribution (simulated likelihood)
cnakagaminormlikeSL <- function(
    parm,
    nXvar,
    nuZUvar,
    nvZVvar,
    uHvar,
    vHvar,
    Yvar,
    Xvar,
    wHvar,
    S,
    intControl = list(),
    log_mu_bounds = c(-20, 20),
    gradient = TRUE
) {
    N <- length(Yvar)
    K <- length(parm)
    if (is.null(wHvar)) {
        wHvar <- rep(1, N)
    }
    if (any(!is.finite(parm))) {
        return(.sfa_invalid(N, K))
    }
    log_mu <- parm[nXvar + nuZUvar + nvZVvar + 1L]
    if (log_mu <= log_mu_bounds[1L] || log_mu >= log_mu_bounds[2L]) {
        return(.sfa_invalid(N, K))
    }
    ctl <- .normalize_sl_control(intControl[
        intersect(
            names(intControl),
            c("nSim", "simType", "seed", "prime", "burn", "leap")
        )
    ])
    ans <- .sfa_sl_stream_call(
        "cnakagaminormlikeSL_stream_cpp",
        ctl,
        parm = parm,
        Xvar = Xvar,
        uHvar = uHvar,
        vHvar = vHvar,
        Yvar = Yvar,
        S = S,
        wHvar = wHvar,
        nXvar = nXvar,
        nuZUvar = nuZUvar,
        nvZVvar = nvZVvar,
        logShape_min = log_mu_bounds[1L],
        logShape_max = log_mu_bounds[2L],
        return_efficiency = FALSE
    )
    ll <- as.numeric(ans$ll)
    score <- ans$gradient
    # a finite objective with an unusable derivative is the one combination an
    # optimizer cannot recover from
    bad <- !is.finite(ll) | ll <= -1e99 | !is.finite(rowSums(score))
    if (any(bad)) {
        ll[bad] <- -1e100
        score[bad, ] <- 0
    }
    colnames(score) <- c(
        colnames(Xvar),
        paste0("Zu_", colnames(uHvar)),
        paste0("Zv_", colnames(vHvar)),
        "log_mu"
    )
    if (!gradient) {
        return(ll)
    }
    attr(ll, "gradient") <- score
    ll
}

# starting value for the log-likelihood ----------
# starting values for nakagami-normal distribution
cstnakagaminorm <- function(
    olsObj,
    epsiRes,
    S,
    nuZUvar,
    uHvar,
    nvZVvar,
    vHvar
) {
    n <- length(epsiRes)
    m2 <- sum(epsiRes^2) / n
    m3 <- sum(epsiRes^3) / n
    m4 <- sum(epsiRes^4) / n
    ## A(mu) = Gamma(mu + 1/2) / (sqrt(mu) Gamma(mu)), via lgamma so that
    ## large mu does not overflow the two gammas separately
    .A_mu <- function(mu) exp(lgamma(mu + 0.5) - lgamma(mu)) / sqrt(mu)
    .B_mu <- function(mu) 1 - .A_mu(mu)^2
    .C_mu <- function(mu) {
        a <- .A_mu(mu)
        a * (2 * a^2 - 2 + 1 / (2 * mu))
    }
    .K_mu <- function(mu) {
        a2 <- .A_mu(mu)^2
        -2 + 1 / mu + 8 * a2 - 2 * a2 / mu - 6 * a2^2
    }
    ## ---- method of moments: one root-find in mu ----------
    k4 <- m4 - 3 * m2^2
    mu <- NULL
    if (k4 > 0 && S * m3 < 0) {
        target <- k4^3 / (-S * m3)^4
        g <- function(mu) .K_mu(mu)^3 / .C_mu(mu)^4 - target
        ## K^3/C^4 falls monotonically from +Inf to 0, so the bracket only has
        ## to be wide enough;
        ## 1e-3 to 1e4 covers everything the likelihood can be fitted on
        mu <- tryCatch(
            uniroot(g, c(1e-3, 1e4), tol = .Machine$double.eps^0.5)$root,
            error = function(e) NULL
        )
    }
    mom_ok <- !(is.null(mu) || !is.finite(mu) || mu <= 0)
    mom_reason <- NULL
    varu_clipped <- FALSE
    if (!mom_ok) {
        mom_reason <- if (!(k4 > 0)) {
            "the fourth sample cumulant m4 - 3 m2^2 is not positive"
        } else if (!(S * m3 < 0)) {
            paste0("the residual skewness is inconsistent with S = ", S)
        } else {
            "K^3/C^4 has no root in mu over [1e-3, 1e4]"
        }
        mu <- 0.5
        varu <- (abs(S * m3 * sqrt(pi / 2) / (1 - 4 / pi)))^(2 / 3)
        varv <- if (m2 < (pi - 2) / pi * varu) {
            max(0.05 * m2, abs(m2 - (1 - 2 / pi) * varu))
        } else {
            m2 - (1 - 2 / pi) * varu
        }
    } else {
        varu <- (-S * m3 / .C_mu(mu))^(2 / 3)
        ## Var(u) = sigma_u^2 B must leave room for sigma_v^2.
        ## Clipping it keeps m2 exact and gives up the magnitude of m3, as in
        ## the gamma.
        varu_total <- min(varu * .B_mu(mu), 0.95 * m2)
        varu_clipped <- (varu * .B_mu(mu)) > 0.95 * m2
        if (varu_clipped) {
            mom_ok <- FALSE
            mom_reason <- paste0(
                "the implied Var(u) is more than 95% of ",
                paste0(
                    "the residual variance, so it was bounded; ",
                    "the second moment remains matched "
                ),
                "and the third moment is no longer matched"
            )
        }
        varu <- varu_total / .B_mu(mu)
        varv <- m2 - varu_total
    }
    log_mu <- log(mu)
    A_mu <- .A_mu(mu)
    ## ---- OLS for the heteroscedasticity parameters ----------
    ## Var(u) = sigma_u^2 (1 - A_mu^2) for the Nakagami, so the factors are
    ## 1/(1 - A_mu^2) and (1 - A_mu^2).
    ## The earlier version used neither, and formed the regressand as 1/2
    ## log((.)^2), which is -Inf wherever the bracket is exactly zero;
    ## .safe_log_abs floors it.
    Bm <- .B_mu(mu)
    reg_hetu <- if (nuZUvar == 1) {
        list(coefficients = log(varu))
    } else {
        lm(
            .safe_log_abs((epsiRes^2 - varv) / Bm) ~ .,
            data = as.data.frame(uHvar[, 2:nuZUvar, drop = FALSE])
        )
    }
    if (any(is.na(reg_hetu$coefficients))) {
        stop(
            "At least one of the OLS coefficients of 'uhet' is NA: ",
            paste(
                colnames(uHvar)[is.na(reg_hetu$coefficients)],
                collapse = ", "
            ),
            paste0(
                ". ",
                "Check for perfect multicollinearity."
            ),
            call. = FALSE
        )
    }
    reg_hetv <- if (nvZVvar == 1) {
        list(coefficients = log(varv))
    } else {
        lm(
            .safe_log_abs(epsiRes^2 - Bm * varu) ~ .,
            data = as.data.frame(vHvar[, 2:nvZVvar, drop = FALSE])
        )
    }
    if (any(is.na(reg_hetv$coefficients))) {
        stop(
            "At least one of the OLS coefficients of 'vhet' is NA: ",
            paste(
                colnames(vHvar)[is.na(reg_hetv$coefficients)],
                collapse = ", "
            ),
            paste0(
                ". ",
                "Check for perfect multicollinearity."
            ),
            call. = FALSE
        )
    }
    delta <- coefficients(reg_hetu)
    names(delta) <- paste0("Zu_", colnames(uHvar))
    phi <- coefficients(reg_hetv)
    names(phi) <- paste0("Zv_", colnames(vHvar))
    ## isTRUE: names(olsObj)[1] is NA for an unnamed vector, and if (NA) errors
    if (isTRUE(names(olsObj)[1] == "(Intercept)")) {
        # E[u] = sigma_u * A_mu
        beta <- c(olsObj[1] + S * sqrt(varu) * A_mu, olsObj[-1])
    } else {
        beta <- olsObj
    }
    return(.sfa_mom_attach(
        c(beta, delta, phi, log_mu = log_mu),
        family = "Nakagami",
        exact = mom_ok,
        reason = mom_reason,
        detail = list(
            mu = mu,
            varu_clipped = varu_clipped,
            varu = varu,
            varv = varv,
            A_mu = A_mu,
            m2 = m2,
            m3 = m3,
            m4 = m4
        )
    ))
}

# A_mu = Gamma(mu + 1/2) / (sqrt(mu) Gamma(mu))
.nakagami_A <- function(mu) exp(lgamma(mu + 0.5) - lgamma(mu)) / sqrt(mu)

.nakagami_marg_shape <- function(object) {
    exp(object$mlParam[
        object$nXvar + object$nuZUvar + object$nvZVvar + 1L
    ])
}

# Nakagami-Normal conditional mode
.nakagami_cond_mode <- function(mu, z, kappa) {
    if (mu < 0.5) {
        return(
            numeric(length(z))
        )
    }
    # mu = 1/2:
    # m = kappa * max(0, -z)
    # Treat values numerically indistinguishable from 1/2 separately.
    if (abs(mu - 0.5) <= sqrt(.Machine$double.eps)) {
        return(
            kappa *
                pmax(
                    0,
                    -z
                )
        )
    }
    shape_term <-
        2 * mu - 1
    root <-
        sqrt(
            z^2 +
                4 *
                    shape_term
        )
    m <-
        numeric(
            length(z)
        )
    positive_z <-
        z >= 0
    # Rationalized form:
    # -z + sqrt(z^2 + 4c)
    # = 4c / [sqrt(z^2 + 4c) + z]
    m[positive_z] <-
        2 *
        kappa[positive_z] *
        shape_term /
        (root[positive_z] +
            z[positive_z])
    # No cancellation problem when z < 0
    m[!positive_z] <-
        0.5 *
        kappa[!positive_z] *
        (-z[!positive_z] +
            root[!positive_z])
    m
}

# Nakagami-specific fitted-data state
# D = sigma_u^2 + 2 mu sigma_v^2, kappa = sigma_u sigma_v / sqrt(D),
# z = S epsilon kappa / sigma_v^2.
# The PCF order is q = 2 mu.
.nakagami_eff_setup <- function(object) {
    s <- .sfacross_eff_setup(object, shape = TRUE)
    s$log_D <- .logspace_add(s$Wu, log(2) + s$log_shape + s$Wv)
    s$log_kappa <- 0.5 * (s$Wu + s$Wv - s$log_D)
    s$kappa <- exp(s$log_kappa)
    s$z <- object$S * s$epsilon * exp(s$log_kappa - s$Wv)
    s$log_q <- log(2) + s$log_shape
    s
}

# Format Nakagami-Normal efficiency measures
.nakagami_eff_result <- function(
    object,
    setup,
    u,
    m,
    teBC = NULL,
    teBC_reciprocal = NULL
) {
    if (isTRUE(object$logDepVar)) {
        # a NULL column is dropped by data.frame(), which is what we want when
        # the BC measures were not computed
        return(data.frame(
            u = u,
            m = m,
            teJLMS = exp(-u),
            teBC = teBC,
            teBC_reciprocal = teBC_reciprocal,
            teMO = exp(-m),
            check.names = FALSE
        ))
    }
    predY <- .check_predY(setup$predY)
    data.frame(
        u = u,
        m = m,
        teU = .te_levels(predY, u, object$S),
        teMO = .te_levels(predY, m, object$S),
        check.names = FALSE
    )
}

# Conditional efficiencies estimation ----------
# efficiencies for nakagami-normal distribution (PCF)
cnakagaminormeffPCF <- function(object, level) {
    s <- .nakagami_eff_setup(object)
    A <- function(log_p, x) {
        pcf_logU_likelihood_hybrid_cpp(
            log_p = log_p,
            x = x,
            deriv_level = 0L
        )$A
    }
    q <- 2 * s$shape
    A_q <- A(s$log_q, s$z)
    u <- exp(s$log_q + s$log_kappa + A(log1p(q), s$z) - A_q)
    m <- .nakagami_cond_mode(mu = s$shape, z = s$z, kappa = s$kappa)
    teBC <- teBC_reciprocal <- NULL
    if (isTRUE(object$logDepVar)) {
        teBC <- exp(A(s$log_q, s$z + s$kappa) - A_q)
        teBC_reciprocal <- exp(A(s$log_q, s$z - s$kappa) - A_q)
    }
    .nakagami_eff_result(object, s, u, m, teBC, teBC_reciprocal)
}

# efficiencies for nakagami-normal distribution (GL)
cnakagaminormeffGL <- function(object, level) {
    s <- .nakagami_eff_setup(object)
    mu <- s$shape
    nGL <- .sfa_fitted_gl_order(object, fallback = "Nodes")
    # normalized + return_log: same nodes as the likelihood's rule (they are the
    # eigenvalues and do not depend on the normalisation), log weights that
    # cannot overflow, and the constant is irrelevant to a posterior the same
    # rule builder the likelihood uses, so the posterior behind the efficiencies
    # and the posterior behind the log-likelihood cannot drift
    gl <- .gl_prob_rule(nGL, mu)
    node_x <- gl$x
    log_w <- gl$log_prob
    root <- sqrt(node_x / mu)
    core <- .sfa_quad_core(
        node_g = root,
        log_node_w = log_w,
        su_sv = object$S * s$sigma_u / s$sigma_v,
        eps_sv = s$epsilon / s$sigma_v
    )
    u <- s$sigma_u * core$pmean(root)
    u[core$bad_row] <- NA_real_
    m <- .nakagami_cond_mode(mu = mu, z = s$z, kappa = s$kappa)
    teBC <- teBC_reciprocal <- NULL
    if (isTRUE(object$logDepVar)) {
        u_nodes <- outer(s$sigma_u, root)
        teBC <- core$pmean_mat(exp(-u_nodes))
        teBC_reciprocal <- core$pmean_mat_log(u_nodes)
        teBC[core$bad_row] <- NA_real_
        teBC_reciprocal[core$bad_row] <- NA_real_
    }
    .nakagami_eff_result(object, s, u, m, teBC, teBC_reciprocal)
}

# efficiencies for nakagami-normal distribution (DE)
cnakagaminormeffDE <- function(object, level) {
    s <- .nakagami_eff_setup(object)
    mu <- s$shape
    rule <- .sfa_fitted_de_rule(object)
    root <- exp(0.5 * (rule$log_x - s$log_shape))
    core <- .sfa_quad_core(
        node_g = root,
        # the x Jacobian is excluded from log_base_weight and folded in here:
        # w_q x^(mu-1) = h (pi/2) cosh(s) x^mu
        log_node_w = rule$log_base_weight + mu * rule$log_x - rule$x,
        su_sv = object$S * s$sigma_u / s$sigma_v,
        eps_sv = s$epsilon / s$sigma_v
    )
    u <- s$sigma_u * core$pmean(root)
    u[core$bad_row] <- NA_real_
    m <- .nakagami_cond_mode(mu = mu, z = s$z, kappa = s$kappa)
    teBC <- teBC_reciprocal <- NULL
    if (isTRUE(object$logDepVar)) {
        u_nodes <- outer(s$sigma_u, root)
        teBC <- core$pmean_mat(exp(-u_nodes))
        teBC_reciprocal <- core$pmean_mat_log(u_nodes)
        teBC[core$bad_row] <- NA_real_
        teBC_reciprocal[core$bad_row] <- NA_real_
    }
    .nakagami_eff_result(object, s, u, m, teBC, teBC_reciprocal)
}

# efficiencies for nakagami-normal distribution (SL)
cnakagaminormeffSL <- function(object, level) {
    s <- .nakagami_eff_setup(object)
    ctl <- .sfa_fitted_sl_control(object)
    bounds <- ctl$log_mu_bounds %||% ctl$log_shape_bounds %||% c(-20, 20)
    ans <- .sfa_sl_stream_call(
        "cnakagaminormlikeSL_stream_cpp",
        ctl,
        parm = object$mlParam,
        Xvar = s$mm$Xvar,
        uHvar = s$mm$uHvar,
        vHvar = s$mm$vHvar,
        Yvar = s$mm$Yvar,
        S = object$S,
        wHvar = rep(1, length(s$epsilon)),
        nXvar = object$nXvar,
        nuZUvar = object$nuZUvar,
        nvZVvar = object$nvZVvar,
        logShape_min = bounds[1L],
        logShape_max = bounds[2L],
        return_efficiency = TRUE
    )
    # the conditional mode is closed-form, so take it from the formula rather
    # than from the draws
    m <- .nakagami_cond_mode(mu = s$shape, z = s$z, kappa = s$kappa)
    .nakagami_eff_result(
        object,
        s,
        u = ans$u,
        m = m,
        teBC = if (isTRUE(object$logDepVar)) ans$teBC else NULL,
        teBC_reciprocal = if (isTRUE(object$logDepVar)) {
            ans$teBC_reciprocal
        } else {
            NULL
        }
    )
}

# efficiencies for nakagami-normal distribution (wrapper)
cnakagaminormeff <- function(object, level) {
    rule <- object$intRuleUsed
    if (is.null(rule) || length(rule) != 1L || is.na(rule)) {
        stop(
            "The fitted object does not record which integration rule was used.",
            call. = FALSE
        )
    }
    rule <- tolower(rule)
    if (rule == "pcf") {
        return(cnakagaminormeffPCF(object, level))
    }
    if (rule == "gl") {
        return(cnakagaminormeffGL(object, level))
    }
    if (rule == "de") {
        return(cnakagaminormeffDE(object, level))
    }
    if (rule == "sl") {
        return(cnakagaminormeffSL(object, level))
    }
    stop(
        sprintf("Unknown nakagami integration rule '%s'.", object$intRuleUsed),
        call. = FALSE
    )
}

# Marginal effects on inefficiencies ----------
# marginal impact on efficiencies for nakagami-normal distribution
cmargnakagaminorm_Eu <- function(object) {
    s <- .marg_u_setup(object)
    A_mu <- .nakagami_A(.nakagami_marg_shape(object))
    .marg_df(
        .marg_block(
            s$delta[-1],
            A_mu / 2 * exp(s$Wu / 2),
            colnames(s$uHvar)[-1]
        ),
        "Eu_"
    )
}

cmargnakagaminorm_Eexpu <- function(object) {
    s <- .marg_u_setup(object)
    q <- 2 * .nakagami_marg_shape(object)
    a <- exp(s$Wu / 2) / sqrt(q)
    pcf <- pcf_logU_likelihood_hybrid_cpp(
        log_p = log(q),
        x = a,
        deriv_level = 1L
    )
    # E[exp(-u)] = exp{A(q, a) - A(q, 0)}, with
    # A(q, 0) = -0.5 q log 2 + 0.5 log(pi) - lgamma((q + 1)/2)
    Eexpu <- exp(
        pcf$A + 0.5 * q * log(2) - 0.5 * log(pi) + lgamma((q + 1) / 2)
    )
    # da/dWu = a/2
    .marg_df(
        .marg_block(
            s$delta[-1],
            0.5 * a * Eexpu * pcf$Ax,
            colnames(s$uHvar)[-1]
        ),
        "Eexpu_"
    )
}

cmargnakagaminorm_Vu <- function(object) {
    s <- .marg_u_setup(object)
    A_mu <- .nakagami_A(.nakagami_marg_shape(object))
    .marg_df(
        .marg_block(
            s$delta[-1],
            (1 - A_mu^2) * exp(s$Wu),
            colnames(s$uHvar)[-1]
        ),
        "Vu_"
    )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for nakagami-normal distribution
cmargnakagaminorm_Eu_cond <- function(object) {
    st <- .marg_ad_state(object)
    model <- .ucond_partial_model(object, "sfacrossNakagami")
    extra <- .rule_extra(object, "nakagami")
    one <- function(target, paraVal) {
        .drop_intercept(
            .marg_ad_grad(object, model, st, target, paraVal, extra)
        )
    }
    .marg_df(
        .sum_by_variable(list(one(2L, st$uHvar), one(3L, st$vHvar))),
        "cEu_"
    )
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# nakagami-normal distribution
cpartnakagaminorm_Eu_cond <- function(object) {
    st <- .marg_ad_state(object)
    g <- .marg_ad_grad(
        object,
        .ucond_partial_model(object, "sfacrossNakagami"),
        st,
        target = 1L,
        paraVal = st$Xvar,
        extra = .rule_extra(object, "nakagami")
    )
    .marg_df(.drop_frontier_intercept(g, object), "Pu_")
}
