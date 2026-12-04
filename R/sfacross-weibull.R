################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: weibull - normal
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
# f_U(u) = k*w^(k - 1)*exp(-w^k)/sigma_u.
# Parameters satisfy sigma_u > 0 and k > 0.
# sigma_u is the Weibull scale, rather than the standard deviation of U.
# Gamma denotes the gamma function.

# Moments and special cases
# For raw moment M_r = E[U^r] and r > -k,
# M_r = sigma_u^r*Gamma(1 + r/k).
# E[U] = M_1 and Var(U) = M_2 - M_1^2.
# At k = 1 this is exponential with the same sigma_u.
# At k = 2 this is Rayleigh with Rayleigh scale sigma_u/sqrt(2).

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_k.
# k = exp(log_k).
# Shape parameters are common across observations.

# Numerical representation
# The transformation T = (U/sigma_u)^k gives Exp(rate = 1).
# GL and DE integrate with U = sigma_u*T^(1/k).
#-------------------------------------------------------------------------------

# shared quadrature likelihood for the weibull-normal distribution
.weibull_quad_like <- function(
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
  rule,
  log_k_bounds = c(-20, 20),
  gradient = TRUE
) {
  N <- length(Yvar)
  K <- length(parm)
  if (is.null(wHvar)) {
    wHvar <- rep(1, N)
  }
  if (any(!is.finite(parm)) || K != nXvar + nuZUvar + nvZVvar + 1L) {
    return(.sfa_invalid(N, K))
  }
  log_k <- parm[K]
  if (log_k <= log_k_bounds[1L] || log_k >= log_k_bounds[2L]) {
    return(.sfa_invalid(N, K))
  }
  beta <- parm[seq_len(nXvar)]
  delta <- parm[nXvar + seq_len(nuZUvar)]
  phi <- parm[nXvar + nuZUvar + seq_len(nvZVvar)]
  inv_k <- exp(-log_k)

  Wu <- as.numeric(uHvar %*% delta)
  Wv <- as.numeric(vHvar %*% phi)
  epsilon <- as.numeric(Yvar - Xvar %*% beta)
  if (any(!is.finite(Wu)) || any(!is.finite(Wv)) || any(!is.finite(epsilon))) {
    return(.sfa_invalid(N, K))
  }
  inv_sigma_v <- exp(-Wv / 2)
  su_sv <- S * exp((Wu - Wv) / 2)
  eps_sv <- epsilon * inv_sigma_v
  if (any(!is.finite(su_sv)) || any(!is.finite(eps_sv))) {
    return(.sfa_invalid(N, K))
  }

  # Apply the cap to the final u/sigma_v image.
  # Capping x^(1/k) before adding log(sigma_u/sigma_v) can destroy compensating
  # scales.
  log_image <- outer((Wu - Wv) / 2, inv_k * rule$log_x, "+")
  g1 <- exp(pmin(log_image, 300))
  core <- .sfa_quad_core(g1, rule$log_node_w, rep(S, N), eps_sv)
  ll <- -Wv / 2 + core$log_integral
  ll[core$bad_row] <- -1e100
  if (!gradient) {
    ll <- ll * wHvar
    ll[wHvar == 0] <- 0
    return(ll)
  }
  A <- core$A
  B <- S * g1
  AB <- A * B
  mask <- log_image < 300
  sc <- list(
    beta = core$pmean_mat(A) * inv_sigma_v,
    Wu = -.5 * core$pmean_mat(AB * mask),
    Wv = -.5 + .5 * core$pmean_mat(A * (eps_sv + B * mask))
  )
  score_log_k <- inv_k * core$pmean_mat(sweep(AB * mask, 2L, rule$log_x, "*"))
  bad <- core$bad_row |
    !is.finite(sc$beta) |
    !is.finite(sc$Wu) |
    !is.finite(sc$Wv) |
    !is.finite(score_log_k)
  if (all(bad)) {
    return(.sfa_invalid(N, K))
  }
  score <- cbind(
    Xvar * sc$beta,
    uHvar * sc$Wu,
    vHvar * sc$Wv,
    log_k = score_log_k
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

# Log-likelihood ----------
# log-likelihood for weibull-normal distribution
cweibullnormlikeGL <- function(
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
  gL,
  log_k_bounds = c(-20, 20),
  gradient = TRUE
) {
  components <- .sfa_gaussian_components(gL, "gl")
  .weibull_quad_like(
    parm = parm,
    nXvar = nXvar,
    nuZUvar = nuZUvar,
    nvZVvar = nvZVvar,
    uHvar = uHvar,
    vHvar = vHvar,
    Yvar = Yvar,
    Xvar = Xvar,
    S = S,
    wHvar = wHvar,
    rule = list(log_x = log(components$x), log_node_w = components$logw),
    log_k_bounds = log_k_bounds,
    gradient = gradient
  )
}

# log-likelihood for the weibull-normal distribution (exp-sinh quadrature)
# The node weight is logw - x: the Weibull weight is e^(-x) with no power of x,
# so the Jacobian that .de_rule divides out of log_base_weight is put straight
# back and nothing else is added.
cweibullnormlikeDE <- function(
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
  de,
  log_k_bounds = c(-20, 20),
  gradient = TRUE
) {
  rule <- .de_rule(de)
  .weibull_quad_like(
    parm = parm,
    nXvar = nXvar,
    nuZUvar = nuZUvar,
    nvZVvar = nvZVvar,
    uHvar = uHvar,
    vHvar = vHvar,
    Yvar = Yvar,
    Xvar = Xvar,
    S = S,
    wHvar = wHvar,
    rule = list(log_x = rule$log_x, log_node_w = rule$logw - rule$x),
    log_k_bounds = log_k_bounds,
    gradient = gradient
  )
}

# log-likelihood for the weibull-normal distribution (simulated likelihood)
# The Rcpp export is cweibullnormlikeSL_stream_cpp, not ..._SL_stream_cpp.
cweibullnormlikeSL <- function(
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
  intControl,
  log_k_bounds = c(-20, 20),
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
  if (parm[K] <= log_k_bounds[1L] || parm[K] >= log_k_bounds[2L]) {
    return(.sfa_invalid(N, K))
  }
  ctl <- .normalize_sl_control(intControl[
    intersect(
      names(intControl),
      c("nSim", "simType", "seed", "prime", "burn", "leap")
    )
  ])
  ans <- .sfa_sl_stream_call(
    "cweibullnormlikeSL_stream_cpp",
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
    logShape_min = log_k_bounds[1L],
    logShape_max = log_k_bounds[2L],
    return_efficiency = FALSE
  )
  ll <- as.numeric(ans$ll)
  if (!gradient) {
    return(ll)
  }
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
    "log_k"
  )
  if (!gradient) {
    return(ll)
  }
  attr(ll, "gradient") <- score
  ll
}

# starting value for the log-likelihood ----------
# starting values for the weibull-normal distribution
# Uses centered second through fourth residual moments to solve one scalar shape
# equation, followed by closed-form scale and noise variances.
# With unit-scale central coefficients C2, C3, C4 and K=C4-3*C2^2,
# the invariant is K(k)^3/C3(k)^4=(m4-3*m2^2)^3/m3^4.
# The sign of -S*m3 selects the C3 branch;
# the invariant alone loses it.
# The finite shape bracket and positive variance floors are initialization
# policies.
# A boundary, adjusted, or fallback result need not reproduce the sample
# moments;
# consult the returned 'mom' status.
cstweibullnorm <- function(
  olsObj,
  epsiRes,
  S,
  nuZUvar,
  uHvar,
  nvZVvar,
  vHvar
) {
  ## ------------------------------------------------------------------
  ## Sample moments
  ## ------------------------------------------------------------------
  epsiRes <- as.numeric(epsiRes)

  if (length(epsiRes) < 5L || any(!is.finite(epsiRes))) {
    stop(
      "'epsiRes' must contain at least five finite observations.",
      call. = FALSE
    )
  }

  ## OLS residuals are already centered when an intercept is present;
  ## centring explicitly makes the third and fourth moments robust when it is
  ## not.
  e <- epsiRes - mean(epsiRes)

  m2 <- mean(e^2)
  m3 <- mean(e^3)
  m4 <- mean(e^4)

  if (!is.finite(m2) || m2 <= 0) {
    stop(
      "The second central moment of the OLS residuals must be positive.",
      call. = FALSE
    )
  }
  ## ------------------------------------------------------------------
  ## Unit-scale Weibull central moments
  ## lgamma, not gamma: Gamma(1 + 4/k) passes 1e308 at k = 0.013.
  ## ------------------------------------------------------------------
  .wc <- function(k) {
    lg <- lgamma(1 + (1:4) / k)
    g1 <- exp(lg[1L])
    g2 <- exp(lg[2L])
    g3 <- exp(lg[3L])
    g4 <- exp(lg[4L])
    c(
      g1 = g1,
      c2 = g2 - g1^2,
      c3 = g3 - 3 * g2 * g1 + 2 * g1^3,
      c4 = g4 - 4 * g3 * g1 + 6 * g2 * g1^2 - 3 * g1^4
    )
  }
  ## g(k) = K^3 / C3^4 as (sign, log|.|), so the cube cannot overflow
  .g_signed_log <- function(k) {
    cc <- .wc(k)
    Kk <- cc[["c4"]] - 3 * cc[["c2"]]^2
    c3 <- cc[["c3"]]
    if (
      !is.finite(Kk) ||
        !is.finite(c3) ||
        Kk == 0 ||
        c3 == 0
    ) {
      return(c(sign = NA_real_, logabs = NA_real_))
    }
    c(
      sign = sign(Kk),
      logabs = 3 * log(abs(Kk)) - 4 * log(abs(c3))
    )
  }
  ## is a > b, both as (sign, log|.|)?  The only comparison bisection needs.
  .gt <- function(a, b) {
    if (anyNA(a) || anyNA(b)) {
      return(NA)
    }
    if (a[["sign"]] != b[["sign"]]) {
      return(a[["sign"]] > b[["sign"]])
    }
    if (a[["sign"]] > 0) {
      a[["logabs"]] > b[["logabs"]]
    } else {
      a[["logabs"]] < b[["logabs"]]
    }
  }
  ## ------------------------------------------------------------------
  ## Target, and the branch it has to be solved on
  ## ------------------------------------------------------------------
  K_POLE <- 3.6023494257 # C3(k) = 0
  K_FLOOR <- 0.05 # finite-moment initialization bracket;
  # not the likelihood bound
  K_CEIL <- 20 # g(20) = 3.585;
  # CV = 0.059 already
  num <- m4 - 3 * m2^2
  target <- if (
    is.finite(num) &&
      is.finite(m3) &&
      num != 0 &&
      abs(m3) > 1e-8 * m2^(3 / 2)
  ) {
    c(
      sign = sign(num),
      logabs = 3 * log(abs(num)) - 4 * log(abs(m3))
    )
  } else {
    ## A near-symmetric residual fixes neither the branch nor the shape.
    c(sign = NA_real_, logabs = NA_real_)
  }
  ## sign(C3) = -S sign(m3);
  ## see the derivation above
  textbook <- (S * m3) < 0
  if (textbook) {
    ## C3 > 0.
    ## g falls from +Inf to -Inf, onto all of R, so a bracket always exists.
    k_lo <- K_FLOOR
    k_hi <- K_POLE - 0.002
    decreasing <- TRUE
  } else {
    ## C3 < 0: the wrong-skew branch.
    ## g rises from -Inf but stops at 8.1979, so a root exists only for targets
    ##  below that.
    k_lo <- K_POLE + 0.002
    k_hi <- K_CEIL
    decreasing <- FALSE
  }
  ## ------------------------------------------------------------------
  ## One monotone bisection
  ## ------------------------------------------------------------------
  k_hat <- NA_real_
  k_at_bound <- NA_character_
  if (!anyNA(target)) {
    g_lo <- .g_signed_log(k_lo)
    g_hi <- .g_signed_log(k_hi)
    ## root outside the bracket on the low side
    out_lo <- if (decreasing) .gt(target, g_lo) else .gt(g_lo, target)
    ## root outside on the high side;
    ## on the wrong-skew branch this is the no-solution case and k_hi is the
    ## closest achievable shape
    out_hi <- if (decreasing) .gt(g_hi, target) else .gt(target, g_hi)
    if (isTRUE(out_lo)) {
      k_hat <- k_lo
      k_at_bound <- "low"
    } else if (isTRUE(out_hi)) {
      k_hat <- k_hi
      k_at_bound <- "high"
    } else {
      lo <- k_lo
      hi <- k_hi
      for (it in seq_len(200L)) {
        mid <- 0.5 * (lo + hi)
        gm <- .g_signed_log(mid)
        if (anyNA(gm)) {
          break
        }
        if (isTRUE(.gt(gm, target)) == decreasing) {
          lo <- mid
        } else {
          hi <- mid
        }
      }
      k_hat <- 0.5 * (lo + hi)
    }
  }
  ## ------------------------------------------------------------------
  ## Scale in closed form, or the exponential fallback
  ## sign(target) = sign(num) and sign(g) = sign(K), so matching them
  ## forces num/K > 0 at an interior root and sqrt is always real there.
  ## The check below catches the clamped endpoints only.
  ## ------------------------------------------------------------------
  su2 <- NA_real_
  if (is.finite(k_hat)) {
    cc <- .wc(k_hat)
    Kk <- cc[["c4"]] - 3 * cc[["c2"]]^2
    if (is.finite(Kk) && Kk != 0 && num / Kk > 0) {
      su2 <- sqrt(num / Kk)
    }
  }
  mom_ok <- is.finite(su2) && su2 > 0 && is.na(k_at_bound)
  mom_reason <- if (mom_ok) {
    NULL
  } else if (identical(k_at_bound, "high")) {
    paste0(
      "the moment target is outside the chosen initialization bracket; ",
      "this need not imply population infeasibility; ",
      "k = ",
      signif(K_CEIL, 4),
      " is the retained numerical boundary"
    )
  } else if (identical(k_at_bound, "low")) {
    paste0(
      "the cumulant ratio is outside the bracket [",
      K_FLOOR,
      ", ",
      signif(K_POLE, 6),
      ")"
    )
  } else if (!is.finite(num) || num == 0) {
    "m4 - 3 m2^2 is zero or not finite"
  } else if (!is.finite(m3) || abs(m3) <= 1e-8 * m2^(3 / 2)) {
    "the residuals are almost exactly symmetric, which fixes neither the branch nor the shape"
  } else {
    "the implied sigma_u^2 is not positive"
  }
  if (!is.finite(su2) || su2 <= 0) {
    ## k = 1, skewness only: mu3(U) = 2 sigma_u^3 for the exponential
    k_hat <- 1
    su2 <- (abs(m3) / 2)^(2 / 3)
    if (!is.finite(su2) || su2 <= 0) {
      su2 <- 0.25 * m2
    }
  }
  cc <- .wc(k_hat)
  ## Var(U) and sigma_v^2 from the moment solution.
  ## The required constraint that must hold here is sigma_v^2 > 0.
  ## The share Var(U)/m2 must NOT be clamped into a plausible-looking band:
  ## it is legitimately 0.99999986 at k = 0.2 and 0.0072 at k = 20, so a band
  ## like [0.01, 0.90] misfires at both ends and throws away a correct moment
  ## solution.
  ## At k = 0.2 it turned sigma_v^2 = 0.5 into 361440.
  varu <- su2 * cc[["c2"]]
  if (!is.finite(varu) || varu <= 0) {
    varu <- 0.5 * m2
    su2 <- varu / cc[["c2"]]
  }
  sv2 <- m2 - varu
  if (!is.finite(sv2) || sv2 <= 0) {
    ## sampling noise pushed the inefficiency variance past the total
    sv2 <- 0.05 * m2
    varu <- m2 - sv2
    su2 <- varu / cc[["c2"]]
  }
  ## keep log(sigma_u^2) finite when the kurtosis implies almost no
  ## inefficiency;
  ## 1e-8 is far below any share the solution produces
  if (varu < 1e-8 * m2) {
    varu <- 1e-8 * m2
    su2 <- varu / cc[["c2"]]
  }
  ## Heteroskedasticity blocks
  ## e^2 ~ sigma_v^2 + Var(U), so each proxy subtracts the OTHER component: e^2
  ## - sigma_v^2 proxies Var(U) and e^2 - Var(U) proxies sigma_v^2.
  ## The scale equation then needs the Var(W_k) offset, since
  ## Var(U_i) = sigma_u,i^2 Var(W_k) and the parameter is log sigma_u,i^2.
  floor_v <- max(.Machine$double.xmin, 1e-8 * m2)
  if (nuZUvar == 1L) {
    delta <- log(su2)
  } else {
    dep_u <- log(pmax(abs(e^2 - sv2), floor_v)) - log(cc[["c2"]])
    fit_u <- stats::lm.fit(x = uHvar, y = dep_u)
    delta <- fit_u$coefficients
    if (anyNA(delta)) {
      stop(
        "At least one of the OLS coefficients of 'uhet' is NA: ",
        paste(colnames(uHvar)[is.na(delta)], collapse = ", "),
        paste0(
          ". ",
          "Check for perfect multicollinearity."
        ),
        call. = FALSE
      )
    }
  }
  names(delta) <- paste0("Zu_", colnames(uHvar))
  if (nvZVvar == 1L) {
    phi <- log(sv2)
  } else {
    dep_v <- log(pmax(abs(e^2 - varu), floor_v))
    fit_v <- stats::lm.fit(x = vHvar, y = dep_v)
    phi <- fit_v$coefficients
    if (anyNA(phi)) {
      stop(
        "At least one of the OLS coefficients of 'vhet' is NA: ",
        paste(colnames(vHvar)[is.na(phi)], collapse = ", "),
        paste0(
          ". ",
          "Check for perfect multicollinearity."
        ),
        call. = FALSE
      )
    }
  }
  names(phi) <- paste0("Zv_", colnames(vHvar))
  ## Frontier coefficients
  ## OLS with an intercept absorbs -S E(U), so add it back.
  beta <- if (!is.null(names(olsObj)) && names(olsObj)[1L] == "(Intercept)") {
    c(olsObj[1L] + S * sqrt(su2) * cc[["g1"]], olsObj[-1L])
  } else {
    olsObj
  }
  theory <- c(
    sv2 + varu,
    -S * su2^1.5 * cc[["c3"]],
    3 * sv2^2 + 6 * sv2 * varu + su2^2 * cc[["c4"]]
  )
  matches <- all(
    abs(theory - c(m2, m3, m4)) <=
      1e-7 * pmax(c(m2, m2^1.5, m2^2), .Machine$double.xmin)
  )
  if (!matches && is.null(mom_reason)) {
    mom_reason <- "The returned bounded or adjusted start does not match all sample moments"
  }
  mom_ok <- mom_ok && matches
  .sfa_mom_attach(
    c(beta, delta, phi, log_k = log(k_hat)),
    family = "Weibull",
    exact = mom_ok,
    reason = mom_reason,
    detail = list(
      k = k_hat,
      at_bound = k_at_bound,
      branch = if (isTRUE(textbook)) "textbook" else "wrong-skew",
      sigma_u2 = su2,
      sigma_v2 = sv2,
      varu = varu,
      m2 = m2,
      m3 = m3,
      m4 = m4
    )
  )
}

# Integration rule ----------
# the integration rule a fitted Weibull object carries, as log nodes and log
# node weights
# Same two fields .weibull_quad_like wants, so the efficiency and the likelihood
# are guaranteed to use one posterior.
.weibull_rule <- function(object) {
  rule <- tolower(object$intRuleUsed)
  if (rule == "gl") {
    gL <- .sfa_gaussian_components(
      .sfa_fitted_gaussian_rule(object, "gl"),
      "gl"
    )
    return(list(log_x = log(gL$x), log_node_w = gL$logw))
  }
  if (rule == "de") {
    r <- .sfa_fitted_de_rule(object)
    # the Weibull weight is e^(-x) with no power of x
    return(list(log_x = r$log_x, log_node_w = r$logw - r$x))
  }
  stop(
    sprintf("No quadrature rule is available for '%s'.", rule),
    call. = FALSE
  )
}

# Conditional mode ----------
# Weibull posterior mode in a logarithmic, dimensionless coordinate
.weibull_cond_mode <- function(k, sigma_u, sigma_v, epsilon, S) {
  n <- length(epsilon)
  su <- rep_len(sigma_u, n)
  sv <- rep_len(sigma_v, n)
  ans <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    if (
      any(!is.finite(c(k, su[i], sv[i], epsilon[i]))) ||
        k <= 0 ||
        su[i] <= 0 ||
        sv[i] <= 0
    ) {
      next
    }
    if (k < 1) {
      ans[i] <- 0
      next
    }
    q <- S * epsilon[i] / sv[i]
    logr <- log(sv[i]) - log(su[i])
    if (!is.finite(q)) {
      next
    }
    if (k == 1) {
      ans[i] <- sv[i] * max(0, -q - exp(logr))
      next
    }
    f <- function(w) {
      lp <- log(k - 1)
      if (q < 0) {
        lp <- .logspace_add(lp, log(-q) + w)
      }
      ln <- .logspace_add(log(k) + k * (logr + w), 2 * w)
      if (q > 0) {
        ln <- .logspace_add(ln, log(q) + w)
      }
      lp - ln
    }
    lo <- -16
    hi <- 16
    while (f(lo) < 0 && lo > -8192) {
      lo <- lo * 2
    }
    while (f(hi) > 0 && hi < 8192) {
      hi <- hi * 2
    }
    if (f(lo) < 0 || f(hi) > 0) {
      next
    }
    root <- uniroot(
      f,
      c(lo, hi),
      tol = .Machine$double.eps^.75,
      maxiter = 1000
    )$root
    ans[i] <- exp(log(sv[i]) + root)
  }
  ans
}

# Compute conditional Weibull-normal efficiency measures ----------
# quadrature routes
# E(u | eps) is the posterior mean of the node image times sigma_u, and the
# two Battese-Coelli measures are posterior means of exp(-u) and exp(+u).
# exp(+u) overflows well before its exponent reaches 710, so it goes through
# pmean_mat_log rather than being formed and averaged.
.weibull_eff_quad <- function(object, rule) {
  s <- .sfacross_eff_setup(object, shape = TRUE)
  k <- s$shape
  inv_k <- exp(-s$log_shape)
  su_sv <- object$S * s$sigma_u / s$sigma_v
  eps_sv <- s$epsilon / s$sigma_v

  node_g <- exp(pmin(outer((s$Wu - s$Wv) / 2, inv_k * rule$log_x, "+"), 300))
  core <- .sfa_quad_core(
    node_g,
    rule$log_node_w,
    rep(object$S, length(s$epsilon)),
    eps_sv
  )
  u <- s$sigma_v * core$pmean_mat(node_g)
  u[core$bad_row] <- NA_real_
  m <- .weibull_cond_mode(
    k = k,
    sigma_u = s$sigma_u,
    sigma_v = s$sigma_v,
    epsilon = s$epsilon,
    S = object$S
  )

  if (isTRUE(object$logDepVar)) {
    teBC <- core$pmean_mat(exp(-s$sigma_v * node_g))
    teBC_reciprocal <- core$pmean_mat_log(s$sigma_v * node_g)
    teBC[core$bad_row] <- NA_real_
    teBC_reciprocal[core$bad_row] <- NA_real_
    data.frame(
      u = u,
      m = m,
      teJLMS = exp(-u),
      teBC = teBC,
      teBC_reciprocal = teBC_reciprocal,
      teMO = exp(-m),
      check.names = FALSE
    )
  } else {
    predY <- .check_predY(s$predY)
    data.frame(
      u = u,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S),
      check.names = FALSE
    )
  }
}

# Conditional efficiency measures for Weibull-Normal using SL
cweibullnormeffSL <- function(object, level, log_k_bounds = c(-20, 20)) {
  mm <- .sfacross_model_matrices(object)
  ctl <- .sfa_fitted_sl_control(object)
  N <- length(mm$Yvar)
  # the Rcpp export in weibull_sl.cpp is cweibullnormlikeSL_stream_cpp
  ans <- .sfa_sl_stream_call(
    "cweibullnormlikeSL_stream_cpp",
    ctl,
    parm = object$mlParam,
    Xvar = mm$Xvar,
    uHvar = mm$uHvar,
    vHvar = mm$vHvar,
    Yvar = mm$Yvar,
    S = object$S,
    wHvar = rep.int(1, N),
    nXvar = object$nXvar,
    nuZUvar = object$nuZUvar,
    nvZVvar = object$nvZVvar,
    logShape_min = log_k_bounds[1L],
    logShape_max = log_k_bounds[2L],
    return_efficiency = TRUE
  )
  u <- as.numeric(ans$u)
  m <- as.numeric(ans$m)
  if (isTRUE(object$logDepVar)) {
    return(
      data.frame(
        u = u,
        m = m,
        teJLMS = as.numeric(ans$teJLMS),
        teBC = as.numeric(ans$teBC),
        teBC_reciprocal = as.numeric(ans$teBC_reciprocal),
        teMO = as.numeric(ans$teMO),
        check.names = FALSE
      )
    )
  }
  beta <- object$mlParam[seq_len(object$nXvar)]
  # .check_predY issues the DDF warning and NaN-ifies the non-positive
  # predictions;
  # .te_levels applies the S = 1 / S = -1 forms.
  # Both are the shared helpers the quadrature routes use, so all three Weibull
  # routes now format their output identically.
  predY <- .check_predY(drop(mm$Xvar %*% beta))
  data.frame(
    u = u,
    m = m,
    teU = .te_levels(predY, u, object$S),
    teMO = .te_levels(predY, m, object$S),
    check.names = FALSE
  )
}

# Conditional efficiency measures for Weibull-Normal
cweibullnormeff <- function(object, level) {
  rule <- tolower(object$intRuleUsed)
  if (rule %in% c("gl", "de")) {
    return(.weibull_eff_quad(object, .weibull_rule(object)))
  }
  if (rule == "sl") {
    return(cweibullnormeffSL(object = object, level = level))
  }
  stop(
    sprintf("Unknown Weibull integration rule '%s'.", object$intRuleUsed),
    call. = FALSE
  )
}

# Marginal effects on inefficiencies ----------
# marginal impact on E[u] for the Weibull-normal distribution
# E[u] = sigma_u Gamma(1 + 1/k), so d E[u]/d Wu = E[u]/2.
# k is a scalar, not
# a covariate block, so only uHvar contributes.
# lgamma, not gamma: Gamma(1 + 1/k) reaches 1e114 at the k = 0.013 end of
# the admissible range and Inf below k = 0.005, so forming the gamma and
# then multiplying loses the product that exp() of the sum keeps.
cmargweibullnorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  k <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  Eu <- exp(0.5 * st$Wu + lgamma(1 + 1 / k))
  .marg_df(
    .marg_block(st$delta[-1L], 0.5 * Eu, colnames(st$uHvar)[-1L]),
    "Eu_"
  )
}

# Marginal effects on unconditional efficiency ----------
# Evaluate E[exp(-U)] by a fixed exp-sinh rule for the transformed Exp(1)
# expectation.
# This derivative calculation depends on sigma_u and k only, independently of
# the observed frontier disturbance.
# Differentiate the same integrand with respect to Wu and assemble covariate
# effects with the shared marginal helpers.
cmargweibullnorm_Eexpu <- function(object, M = 80L, h = 0.08) {
  st <- .marg_u_setup(object)
  log_k <- object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ]
  inv_k <- exp(-log_k)
  sigma_u <- exp(st$Wu / 2)
  ## fixed exp-sinh rule for Integral_0^inf e^(-x) g(x) dx.
  ## The Weibull weight is e^(-x) with no power of x, so the Jacobian .de_rule
  ## divides out of log_base_weight goes straight back in and nothing else is
  ## added.
  rule <- .de_rule(de_expsinh_nodes_log(M = M, h = h))
  wz <- exp(rule$logw - rule$x)
  ## the rule integrates e^(-x) to 1, which is a free check that
  ## de_expsinh_nodes_log still returns logw with the Jacobian INSIDE it
  if (abs(sum(wz) - 1) > 1e-8) {
    stop(
      "The exp-sinh rule does not integrate exp(-x) to one; ",
      "check the weight convention of 'de_expsinh_nodes_log'.",
      call. = FALSE
    )
  }
  u <- exp(pmin(outer(log(sigma_u), inv_k * rule$log_x, "+"), 300))
  dEdWu <- -.5 * drop((u * exp(-u)) %*% wz)
  .marg_df(
    .marg_block(st$delta[-1L], dEdWu, colnames(st$uHvar)[-1L]),
    "Eexpu_"
  )
}

# marginal impact on Var[u] for the Weibull-normal distribution
# Var[u] = sigma_u^2 [Gamma(1 + 2/k) - Gamma(1 + 1/k)^2], so
# d Var/d Wu = Var.
# The bracket is written as a factored difference rather than evaluated term by
# term.
# Gamma is log-convex, so with lg1 = lgamma(1 + 1/k) and
# lg2 = lgamma(1 + 2/k) the midpoint inequality at (1, 1 + 2/k) gives
# 2 lg1 <= lg2 exactly.
# Hence
#   Gamma(1+2/k) - Gamma(1+1/k)^2 = exp(lg2) * [1 - exp(2 lg1 - lg2)]
# with a non-positive inner exponent, so -expm1() of it is accurate and cannot
# overflow.
# Both gammas individually pass 1e308 below k = 0.005.
cmargweibullnorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  k <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  lg1 <- lgamma(1 + 1 / k)
  lg2 <- lgamma(1 + 2 / k)
  Vu <- exp(st$Wu + lg2) * (-expm1(2 * lg1 - lg2))
  .marg_df(
    .marg_block(st$delta[-1L], Vu, colnames(st$uHvar)[-1L]),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for weibull -normal distribution
cmargweibullnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossWeibull")
  extra <- .rule_extra(object, "weibull")
  parts <- list()
  if (object$nuZUvar > 1L) {
    g <- .marg_ad_grad(
      object,
      model,
      st,
      target = 2L,
      paraVal = st$uHvar,
      extra = extra
    )
    parts <- c(parts, list(.drop_intercept(g)))
  }
  if (object$nvZVvar > 1L) {
    g <- .marg_ad_grad(
      object,
      model,
      st,
      target = 3L,
      paraVal = st$vHvar,
      extra = extra
    )
    parts <- c(parts, list(.drop_intercept(g)))
  }
  .marg_df(.sum_by_variable(parts), "cEu_")
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# weibull-normal distribution
cpartweibullnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossWeibull")
  extra <- .rule_extra(object, "weibull")
  g <- .marg_ad_grad(
    object,
    model,
    st,
    target = 1L,
    paraVal = st$Xvar,
    extra = extra
  )
  .marg_df(.drop_frontier_intercept(g, object), "Pu_")
}
