################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: beta exponential - normal
#-------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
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
# f_U(u) = exp(-b*w)*(1 - exp(-w))^(a - 1)/[sigma_u*B(a, b)].
# Here B is the beta function and sigma_u, a and b are positive.
# sigma_u is a scale parameter, rather than the standard deviation of U.

# Moments and special cases
# E[U] = sigma_u*[digamma(a + b) - digamma(b)].
# Var(U) = sigma_u^2*[trigamma(b) - trigamma(a + b)].
# All nonnegative-order raw moments exist.
# At a = b = 1 this is exponential with the same sigma_u.
# More generally, a = 1 gives exponential mean sigma_u/b.
# The rate shape b and sigma_u are then not separately identified.
# At a = 2, b = 1 this is the implemented generalized exponential.
# Weighted exponential with shape alpha and scale s is obtained with
# a = 2, b = 1/alpha and sigma_u = s/alpha.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_a, log_b.
# a = exp(log_a), b = exp(log_b).
# Shape parameters are common across observations.

# Numerical representation
# T = exp(-U/sigma_u) follows Beta(shape1 = b, shape2 = a).
# The node image is U/sigma_u = -log(T).
# For the Jacobi weight (1 - x)^alpha_J*(1 + x)^beta_J,
# alpha_J = a - 1 and beta_J = b - 1.
# ------------------------------------------------------------------------------

# Shared quadrature likelihood ----------
# shared quadrature likelihood for the beta-exponential-normal distribution
.betaexpo_quad_like <- function(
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
  log_shape_bounds = c(-20, 20),
  gradient = TRUE
) {
  N <- length(Yvar)
  K <- length(parm)
  if (is.null(wHvar)) {
    wHvar <- rep(1, N)
  }
  if (any(!is.finite(parm)) || K != nXvar + nuZUvar + nvZVvar + 2L) {
    return(.sfa_invalid(N, K))
  }
  log_a <- parm[K - 1L]
  log_b <- parm[K]
  if (
    log_a <= log_shape_bounds[1L] ||
      log_a >= log_shape_bounds[2L] ||
      log_b <= log_shape_bounds[1L] ||
      log_b >= log_shape_bounds[2L]
  ) {
    return(.sfa_invalid(N, K))
  }
  a <- exp(log_a)
  b <- exp(log_b)
  beta <- parm[seq_len(nXvar)]
  delta <- parm[nXvar + seq_len(nuZUvar)]
  phi <- parm[nXvar + nuZUvar + seq_len(nvZVvar)]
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
  if (identical(rule$type, "gj")) {
    # The normalized Jacobi rule does not require a finite raw mass.
    gj <- .gj_deriv_rule(rule$nGJ, shape1 = b, shape2 = a)
    if (is.null(gj)) {
      return(.sfa_invalid(N, K))
    }
    x <- gj$x
    node_g <- log(2) - log1p(x) # -log t
    log_node_w <- gj$log_prob
    dlogt_da <- gj$dx_dshape2 / (1 + x)
    dlogt_db <- gj$dx_dshape1 / (1 + x)
    dlp_da <- gj$dlogprob_dshape2
    dlp_db <- gj$dlogprob_dshape1
    if (
      any(!is.finite(node_g)) ||
        any(node_g <= 0) ||
        !.sfa_logw_ok(log_node_w)
    ) {
      return(.sfa_invalid(N, K))
    }
  } else {
    node_g <- -rule$logt
    log_node_w <- rule$logw +
      (b - 1) * rule$logt +
      (a - 1) * rule$log1mt -
      lbeta(a, b)
    if (!.sfa_logw_ok(log_node_w)) {
      return(.sfa_invalid(N, K))
    }
    ## Check the Beta-weighted mass as well as the unweighted rule.
    ## Small shapes concentrate probability near an endpoint, where
    ## finite-precision nodes can miss mass even after mesh refinement.
    beta_mass <- sum(exp(log_node_w))
    if (!is.finite(beta_mass) || abs(beta_mass - 1) > 1e-6) {
      return(.sfa_invalid(N, K))
    }
  }
  core <- .sfa_quad_core(node_g, log_node_w, su_sv, eps_sv)
  ll <- -Wv / 2 + core$log_integral
  ll[core$bad_row] <- -1e100
  if (!gradient) {
    ll <- ll * wHvar
    ll[wHvar == 0] <- 0
    return(ll)
  }
  sc <- .sfa_quad_scores(core, su_sv, eps_sv, inv_sigma_v, node_g, node_g^2)
  if (identical(rule$type, "gj")) {
    ## the shapes move the nodes and the weights
    A <- core$A
    per_a <- sweep(A * su_sv, 2L, dlogt_da, "*")
    per_a <- sweep(per_a, 2L, dlp_da, "+")
    per_b <- sweep(A * su_sv, 2L, dlogt_db, "*")
    per_b <- sweep(per_b, 2L, dlp_db, "+")
    score_log_a <- a * core$pmean_mat(per_a)
    score_log_b <- b * core$pmean_mat(per_b)
  } else {
    ## the shapes sit in the weight only
    score_log_a <- a *
      (-digamma(a) + digamma(a + b) + core$pmean(rule$log1mt))
    score_log_b <- b *
      (-digamma(b) + digamma(a + b) + core$pmean(rule$logt))
  }
  bad <- core$bad_row |
    !is.finite(sc$beta) |
    !is.finite(sc$Wu) |
    !is.finite(sc$Wv) |
    !is.finite(score_log_a) |
    !is.finite(score_log_b)
  if (all(bad)) {
    return(.sfa_invalid(N, K))
  }
  score <- cbind(
    Xvar * sc$beta,
    uHvar * sc$Wu,
    vHvar * sc$Wv,
    log_a = score_log_a,
    log_b = score_log_b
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

# Log-likelihoods ----------
## log-likelihood for the beta-exponential-normal distribution (Gauss-Jacobi)
cbetaexponormlikeGJ <- function(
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
  nGJ = 80L,
  log_shape_bounds = c(-20, 20),
  gradient = TRUE
) {
  .betaexpo_quad_like(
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
    rule = list(type = "gj", nGJ = as.integer(nGJ)),
    log_shape_bounds = log_shape_bounds,
    gradient = gradient
  )
}

## log-likelihood for the beta-exponential-normal distribution (tanh-sinh)
cbetaexponormlikeDE <- function(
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
  log_shape_bounds = c(-20, 20),
  gradient = TRUE
) {
  .betaexpo_quad_like(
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
    rule = .de01_rule(de),
    log_shape_bounds = log_shape_bounds,
    gradient = gradient
  )
}

## log-likelihood for the beta-exponential-normal distribution (SL)
cbetaexponormlikeSL <- function(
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
  log_shape_bounds = c(-20, 20),
  gradient = TRUE
) {
  ctl <- .normalize_sl_control(intControl[
    intersect(
      names(intControl),
      c("nSim", "simType", "seed", "prime", "burn", "leap")
    )
  ])
  fd <- intControl$shape_fd_step
  if (is.null(fd)) {
    fd <- 1e-5
  }
  ans <- .sfa_sl_stream_call(
    "cbetaexponormlikeSL_stream_cpp",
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
    logShape_min = log_shape_bounds[1L],
    logShape_max = log_shape_bounds[2L],
    shape_fd_step = fd,
    return_efficiency = FALSE
  )
  ll <- as.numeric(ans$ll)
  if (!gradient) {
    return(ll)
  }
  score <- ans$gradient
  colnames(score) <- c(
    colnames(Xvar),
    paste0("Zu_", colnames(uHvar)),
    paste0("Zv_", colnames(vHvar)),
    "log_a",
    "log_b"
  )
  attr(ll, "gradient") <- score
  ll
}

# starting value for the log-likelihood ----------
# Starting values for the beta-exponential-normal model
# Pins b=1 for initialization and solves a scalar invariant for a.
# This is a restricted starting subfamily, not a general two-shape MOM estimate.
cstbetaexponorm <- function(
  olsObj,
  epsiRes,
  S,
  nuZUvar,
  uHvar,
  nvZVvar,
  vHvar
) {
  e <- as.numeric(epsiRes)
  if (length(e) < 5L || any(!is.finite(e))) {
    stop(
      "'epsiRes' must contain at least five finite observations.",
      call. = FALSE
    )
  }
  e <- e - mean(e)
  k2 <- mean(e^2)
  k3 <- mean(e^3)
  k4 <- mean(e^4) - 3 * k2^2
  if (!is.finite(k2) || k2 <= 0) {
    stop(
      "The second cumulant of the OLS residuals must be positive.",
      call. = FALSE
    )
  }
  ## cumulants of W = -log T, T ~ Beta(1, a)
  .k2 <- function(a) trigamma(1) - trigamma(a + 1)
  .k3 <- function(a) psigamma(a + 1, 2L) - psigamma(1, 2L)
  .k4 <- function(a) psigamma(1, 3L) - psigamma(a + 1, 3L)
  ## on the log scale: k4^3 and k3^4 both underflow for small a
  .g_log <- function(a) {
    k3a <- .k3(a)
    k4a <- .k4(a)
    if (!is.finite(k3a) || !is.finite(k4a) || k3a <= 0 || k4a <= 0) {
      return(NA_real_)
    }
    3 * log(k4a) - 4 * log(k3a)
  }
  ## Solve the beta-exponential moment equation by bisection.
  ## The cumulant ratio approaches the Gumbel limit as a grows and becomes
  ## weakly informative about large shapes.
  ## Finite shape bounds stabilize initialization only.
  A_FLOOR <- 0.05
  A_CEIL <- 50
  ok <- is.finite(k3) &&
    is.finite(k4) &&
    k4 > 0 &&
    abs(k3) > 1e-8 * k2^(3 / 2) &&
    (S * k3) < 0
  a_hat <- NA_real_
  if (ok) {
    target <- 3 * log(k4) - 4 * log(abs(k3))
    g_lo <- .g_log(A_FLOOR)
    g_hi <- .g_log(A_CEIL)
    if (!anyNA(c(g_lo, g_hi)) && target < g_lo && target > g_hi) {
      lo <- log(A_FLOOR)
      hi <- log(A_CEIL)
      for (it in seq_len(200L)) {
        mid <- 0.5 * (lo + hi)
        gm <- .g_log(exp(mid))
        if (is.na(gm)) {
          break
        }
        if (gm > target) lo <- mid else hi <- mid # g decreases
      }
      a_hat <- exp(0.5 * (lo + hi))
    }
    ## target outside [g(A_CEIL), g(A_FLOOR)] leaves a_hat NA on purpose, so
    ## the fallback below installs a = 1.
  }
  su2 <- NA_real_
  varu <- NA_real_
  if (is.finite(a_hat)) {
    k3a <- .k3(a_hat)
    if (is.finite(k3a) && k3a > 0) {
      su <- (-S * k3 / k3a)^(1 / 3)
      if (is.finite(su) && su > 0) {
        su2 <- su^2
        varu <- su2 * .k2(a_hat)
      }
    }
  }
  mom_ok <- is.finite(a_hat) && is.finite(su2) && is.finite(varu)
  mom_reason <- if (mom_ok) {
    NULL
  } else if (!ok) {
    paste0(
      "the residual skewness is inconsistent with S = ",
      S,
      ", almost symmetric, or the fourth cumulant is not positive"
    )
  } else {
    paste0(
      "the cumulant ratio is outside what this family produces at b = 1, ",
      "g in [",
      signif(exp(.g_log(A_CEIL)), 7),
      ", ",
      signif(exp(.g_log(A_FLOOR)), 7),
      "]"
    )
  }
  if (!mom_ok) {
    # Fixed fallback within the selected b=1 starting subfamily.
    a_hat <- 1.25
    varu <- 0.5 * k2
    su2 <- varu / .k2(a_hat)
  }
  sv2 <- k2 - varu
  if (!is.finite(sv2) || sv2 <= 0) {
    sv2 <- 0.05 * k2
    varu <- k2 - sv2
    su2 <- varu / .k2(a_hat)
  }
  floor_v <- max(.Machine$double.xmin, 1e-8 * k2)
  if (nuZUvar == 1L) {
    delta <- log(su2)
  } else {
    dep_u <- log(pmax(abs(e^2 - sv2), floor_v)) - log(.k2(a_hat))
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
  ## E[u] = sigma_u (psi(a+1) - psi(1)) at b = 1
  Eu <- sqrt(su2) * (digamma(a_hat + 1) - digamma(1))
  beta <- if (!is.null(names(olsObj)) && names(olsObj)[1L] == "(Intercept)") {
    c(olsObj[1L] + S * Eu, olsObj[-1L])
  } else {
    olsObj
  }
  # Verify final parameters, including any variance or shape adjustments.
  target_moments <- c(k2, k3, k4)
  returned_moments <- c(
    sv2 + varu,
    -S * su2^1.5 * .k3(a_hat),
    su2^2 * .k4(a_hat)
  )
  moment_units <- c(k2, k2^1.5, k2^2)[seq_len(3)]
  discrepancy <- abs(returned_moments - target_moments) /
    pmax(abs(target_moments), .Machine$double.eps * moment_units)
  if (any(!is.finite(discrepancy)) || max(discrepancy) > 1e-6) {
    mom_ok <- FALSE
    if (is.null(mom_reason)) {
      mom_reason <- "Final starting parameters required moment adjustments"
    }
  }
  .sfa_mom_attach(
    c(beta, delta, phi, log_a = log(a_hat), log_b = 0),
    family = "beta-exponential",
    exact = mom_ok,
    reason = mom_reason,
    detail = list(
      a = a_hat,
      b = 1,
      b_pinned = TRUE,
      sigma_u2 = su2,
      sigma_v2 = sv2,
      varu = varu,
      k2 = k2,
      k3 = k3,
      k4 = k4
    )
  )
}

# Conditional mode ----------
# conditional mode of the beta-exponential-normal inefficiency
# In x = u/sigma_u the posterior log density is, up to a constant,
# l(x) = -b x + (a-1) log(1 - e^(-x)) - (eps + S sigma_u x)^2/(2 sigma_v^2)
# The BS and the lognormal work in log u, where the Gaussian term is
# -(eps + S e^x)^2/(2 sigma_v^2) and not concave.
# Here u enters the Gaussian linearly, so that term is a downward parabola in x:
# strictly concave, with second derivative -sigma_u^2/sigma_v^2.
# The prior part has second derivative -(a-1) e^x/(e^x - 1)^2 <= 0 for a >= 1.
# So for a >= 1 the posterior is strictly concave and has exactly one
# stationary point -- no scan, no threshold to measure, one bracketed bisection.
# For a < 1 the density diverges at u = 0 and the mode is 0 exactly.
# At a = 1 the prior is exponential with rate b/sigma_u and the constrained
# mode is closed form.
# The first-order condition for a > 1 is
#   (a-1)/expm1(x) - b - A - B x = 0,
#   A = S eps sigma_u/sigma_v^2,   B = sigma_u^2/sigma_v^2
# whose left side is strictly decreasing, which is the concavity again.
# Beta-exponential mode with exact boundary branches and relative root accuracy
.sfa_betaexpo_mode <- function(epsilon, sigma_u, sigma_v, S, a, b) {
  N <- length(epsilon)
  out <- rep(NA_real_, N)
  su <- rep_len(sigma_u, N)
  sv <- rep_len(sigma_v, N)
  if (any(!is.finite(c(a, b))) || a <= 0 || b <= 0) {
    return(out)
  }
  for (i in seq_len(N)) {
    if (
      any(!is.finite(c(epsilon[i], su[i], sv[i]))) || su[i] <= 0 || sv[i] <= 0
    ) {
      next
    }
    if (a < 1) {
      out[i] <- 0
      next
    }
    r <- su[i] / sv[i]
    q <- S * epsilon[i] / sv[i]
    if (a == 1) {
      out[i] <- sv[i] * max(0, -q - b / r)
      next
    }
    constant <- b + q * r
    logB <- 2 * log(r)
    f <- function(z) {
      logden <- if (z < -30) {
        z
      } else if (z > log(700)) {
        Inf
      } else {
        log(expm1(exp(z)))
      }
      lhs <- .logspace_add(
        log(a - 1) - logden,
        if (constant < 0) log(-constant) else -Inf
      )
      rhs <- .logspace_add(if (constant > 0) log(constant) else -Inf, logB + z)
      lhs - rhs
    }
    lo <- -1500
    hi <- 1500
    for (k in 1:110) {
      mid <- (lo + hi) / 2
      if (f(mid) > 0) lo <- mid else hi <- mid
    }
    out[i] <- exp(log(su[i]) + (lo + hi) / 2)
  }
  out
}

# Conditional mode of the beta-exponential-normal inefficiency
.betaexpo_cond_mode <- function(epsilon, sigma_u, sigma_v, S, a, b) {
  .sfa_betaexpo_mode(epsilon, sigma_u, sigma_v, S, a, b)
}

# Conditional efficiencies estimation ----------
# shared quadrature efficiencies for the beta-exponential-normal
.betaexpo_eff_quad <- function(object, rule) {
  s <- .sfacross_eff_setup(object)
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  b <- exp(object$mlParam[off + 2L])
  S <- object$S
  su_sv <- S * s$sigma_u / s$sigma_v
  eps_sv <- s$epsilon / s$sigma_v
  if (identical(rule$type, "gj")) {
    # Read the normalized rule;
    # no raw 2^(a+b-1) factor is formed.
    gj <- gauss_jacobi_rule(
      n = as.integer(rule$nGJ),
      alpha = a - 1,
      beta = b - 1,
      normalized = TRUE,
      return_log = TRUE
    )
    x <- as.numeric(gj$x)
    node_g <- log(2) - log1p(x)
    log_node_w <- if (!is.null(gj$logw)) {
      as.numeric(gj$logw)
    } else {
      log(as.numeric(gj$w))
    }
  } else {
    node_g <- -rule$logt
    log_node_w <- rule$logw +
      (b - 1) * rule$logt +
      (a - 1) * rule$log1mt -
      lbeta(a, b)
  }
  ## Check the Beta-weighted mass as well as the unweighted rule.
  ## Small shapes concentrate probability near an endpoint, where
  ## finite-precision nodes can miss mass even after mesh refinement.
  quad_mass <- sum(exp(log_node_w))
  if (!is.finite(quad_mass) || abs(quad_mass - 1) > 1e-6) {
    stop(
      sprintf(
        paste0(
          "The %s rule integrates the beta-exponential density to %.10g ",
          "instead of 1 at a = %.6g, b = %.6g. ",
          paste0(
            "The conditional efficiencies would be scaled incorrectly. ",
            "Refit with "
          ),
          "intRule = 'sl' and check sensitivity to the draw count."
        ),
        toupper(rule$type),
        quad_mass,
        a,
        b
      ),
      call. = FALSE
    )
  }
  core <- .sfa_quad_core(node_g, log_node_w, su_sv, eps_sv)
  u <- s$sigma_u * core$pmean(node_g)
  u[core$bad_row] <- NA_real_
  m <- .betaexpo_cond_mode(
    epsilon = s$epsilon,
    sigma_u = s$sigma_u,
    sigma_v = s$sigma_v,
    S = S,
    a = a,
    b = b
  )
  if (isTRUE(object$logDepVar)) {
    u_mat <- outer(s$sigma_u, node_g)
    teBC <- core$pmean_mat(exp(-u_mat))
    teBC_reciprocal <- core$pmean_mat_log(u_mat)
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
      teU = .te_levels(predY, u, S),
      teMO = .te_levels(predY, m, S),
      check.names = FALSE
    )
  }
}

# Conditional efficiency measures for beta-exponential using SL
cbetaexponormeffSL <- function(object, level) {
  mm <- .sfacross_model_matrices(object)
  ctl <- .sfa_fitted_sl_control(object)
  N <- length(mm$Yvar)
  lsb <- ctl$log_shape_bounds
  if (is.null(lsb)) {
    lsb <- c(-20, 20)
  }
  fd <- ctl$shape_fd_step
  if (is.null(fd)) {
    fd <- 1e-5
  }
  ans <- .sfa_sl_stream_call(
    "cbetaexponormlikeSL_stream_cpp",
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
    logShape_min = lsb[1L],
    logShape_max = lsb[2L],
    shape_fd_step = fd,
    return_efficiency = TRUE
  )
  u <- as.numeric(ans$u)
  m <- as.numeric(ans$m)
  if (isTRUE(object$logDepVar)) {
    return(data.frame(
      u = u,
      m = m,
      teJLMS = as.numeric(ans$teJLMS),
      teBC = as.numeric(ans$teBC),
      teBC_reciprocal = as.numeric(ans$teBC_reciprocal),
      teMO = as.numeric(ans$teMO),
      check.names = FALSE
    ))
  }
  beta <- object$mlParam[seq_len(object$nXvar)]
  predY <- .check_predY(drop(mm$Xvar %*% beta))
  data.frame(
    u = u,
    m = m,
    teU = .te_levels(predY, u, object$S),
    teMO = .te_levels(predY, m, object$S),
    check.names = FALSE
  )
}

# Conditional efficiency measures for the beta-exponential-normal
cbetaexponormeff <- function(object, level) {
  rule <- tolower(object$intRuleUsed)
  if (rule %in% c("gj", "de")) {
    return(.betaexpo_eff_quad(object, .sfa_unit_interval_rule(object)))
  }
  if (rule == "sl") {
    return(cbetaexponormeffSL(object = object, level = level))
  }
  stop(
    sprintf(
      "Unknown beta-exponential integration rule '%s'.",
      object$intRuleUsed
    ),
    call. = FALSE
  )
}

# Marginal effects on inefficiencies ----------
# marginal impact on E[u] for the beta-exponential-normal distribution
# E[u] = sigma_u (psi(a+b) - psi(b)), so d E[u]/d Wu = E[u]/2.
# a and b are scalars, not covariate blocks, so only uHvar contributes.
cmargbetaexponorm_Eu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  b <- exp(object$mlParam[off + 2L])
  uHvar <- .sfacross_uHvar(object)
  Eu <- exp(drop(uHvar %*% delta) / 2) * (digamma(a + b) - digamma(b))
  .marg_df(.marg_block(delta[-1L], 0.5 * Eu, colnames(uHvar)[-1L]), "Eu_")
}

# marginal impact on Var[u] for the beta-exponential-normal distribution
# Var[u] = sigma_u^2 (psi1(b) - psi1(a+b)) -- the second cumulant of
# -log T -- so d Var/d Wu = Var.
cmargbetaexponorm_Vu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  b <- exp(object$mlParam[off + 2L])
  uHvar <- .sfacross_uHvar(object)
  Vu <- exp(drop(uHvar %*% delta)) * (trigamma(b) - trigamma(a + b))
  .marg_df(.marg_block(delta[-1L], Vu, colnames(uHvar)[-1L]), "Vu_")
}

# marginal impact on E[exp(-u)] for the beta-exponential-normal
# Closed form, from E[exp(-U)] = B(b + sigma_u, a)/B(b, a):
# d E[e^-U]/d Wu = E[e^-U] (sigma_u/2)[psi(b+sigma_u) - psi(a+b+sigma_u)]
# No quadrature rule, so none of the "which fixed rule" argument.
cmargbetaexponorm_Eexpu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  b <- exp(object$mlParam[off + 2L])
  uHvar <- .sfacross_uHvar(object)
  sigma_u <- exp(drop(uHvar %*% delta) / 2)
  Ee <- exp(lbeta(b + sigma_u, a) - lbeta(b, a))
  dEdWu <- Ee *
    (sigma_u / 2) *
    (digamma(b + sigma_u) - digamma(a + b + sigma_u))
  .marg_df(.marg_block(delta[-1L], dEdWu, colnames(uHvar)[-1L]), "Eexpu_")
}

# Marginal and partial effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for the beta-exponential
cmargbetaexponorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossBetaExpo")
  extra <- .rule_extra(object, "betaexpo")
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

# partial effects of frontier variables on conditional inefficiencies for the
# beta-exponential-normal distribution
cpartbetaexponorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossBetaExpo")
  extra <- .rule_extra(object, "betaexpo")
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
