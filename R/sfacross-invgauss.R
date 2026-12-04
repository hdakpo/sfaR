################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: inverse Gaussian - normal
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
# f_U(u) = sqrt(kappa*sigma_u/(2*pi*u^3)) *
#          exp(-kappa*(u - sigma_u)^2/(2*sigma_u*u)).
# Parameters satisfy sigma_u > 0 and kappa > 0.
# The conventional inverse Gaussian has mean mu_IG = sigma_u and
# shape lambda_IG = kappa*sigma_u.
# sigma_u is the mean of U, rather than its standard deviation.

# Moments and special cases
# E[U] = sigma_u.
# Var(U) = sigma_u^2/kappa.
# All real-order raw moments exist for finite positive parameters.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_kappa.
# kappa = exp(log_kappa).
# Shape parameters are common across observations.

# Numerical representation
# For T ~ Gamma(shape = 1/2, rate = 1), let eta = acosh(1 + T/kappa).
# The two images are U_minus = sigma_u*exp(-eta) and
# U_plus = sigma_u*exp(eta), with probabilities logistic(eta) and
# logistic(-eta), respectively.
# The branch choice is integrated analytically in the quadrature routes.
# ------------------------------------------------------------------------------

# Rule normalisation ----------
# bring either IG quadrature rule onto (t, log node weight)
# Both routes integrate over T ~ Gamma(1/2, 1);
# they differ only in whether
# the Gamma density is the rule's own weight (GL at alpha = -1/2) or has to
# be carried in the node kernel (exp-sinh).
# Returning one shape means the kernel below never branches on the rule.
# Free check, used here as an error rather than a comment: the node weights must
# sum to one, because they are the probabilities of a distribution.
# A rule that fails it is not resolving Gamma(1/2,1) and would silently rescale
# every log-likelihood.
.invgauss_rule_from <- function(type, gl = NULL, de = NULL, tol = 1e-8) {
  if (identical(type, "gl")) {
    components <- .sfa_gaussian_components(gl, "gl")
    t_node <- components$x
    lw <- components$logw
    ## an unnormalized alpha = -1/2 rule integrates t^(-1/2) e^(-t), whose
    ## total mass is Gamma(1/2) = sqrt(pi)
    if (!isTRUE(gl$normalized)) {
      lw <- lw - lgamma(0.5)
    }
  } else if (identical(type, "de")) {
    if (is.null(de) || is.null(de$logt) || is.null(de$logw)) {
      stop(
        "'de' must contain logt and logw from de_expsinh_nodes_log().",
        call. = FALSE
      )
    }
    log_t <- as.numeric(de$logt)
    log_w <- as.numeric(de$logw)
    if (length(log_t) != length(log_w)) {
      stop("DE logt and logw must have the same length.", call. = FALSE)
    }
    ## e^(-t) has already underflowed past t = 745, so those nodes contribute
    ## nothing and are dropped before exp(log_t) is formed at all
    keep <- is.finite(log_t) & is.finite(log_w) & log_t <= log(745)
    log_t <- log_t[keep]
    log_w <- log_w[keep]
    t_node <- exp(log_t)
    lw <- log_w - 0.5 * log_t - t_node - lgamma(0.5)
  } else {
    stop(
      sprintf("No quadrature rule is available for '%s'.", type),
      call. = FALSE
    )
  }
  ok <- is.finite(t_node) & t_node >= 0 & is.finite(lw)
  t_node <- t_node[ok]
  lw <- lw[ok]
  if (length(t_node) < 2L) {
    stop(
      "The IG quadrature rule has fewer than two usable nodes.",
      call. = FALSE
    )
  }
  m <- max(lw)
  total <- exp(m) * sum(exp(lw - m))
  if (!is.finite(total) || abs(total - 1) > tol) {
    stop(
      sprintf(
        paste0(
          "The quadrature rule integrates the Gamma(1/2, 1) density to ",
          "%.10f rather than 1, so it does not resolve the latent ",
          "distribution."
        ),
        total
      ),
      call. = FALSE
    )
  }
  ## The check stays;
  ## the renormalisation does not.
  ## Dividing by `total` here and not on the TMB side would offset the two
  ## log-likelihoods for the same fit by N * log(total).
  ## Within the 1e-8 tolerance above there is nothing to rescale.
  list(type = type, t = t_node, log_node_w = lw)
}

# Recover the fitted IG rule ----------
.invgauss_rule <- function(object) {
  rule <- tolower(object$intRuleUsed)
  if (rule == "gl") {
    return(.invgauss_rule_from(
      "gl",
      gl = .sfa_fitted_gaussian_rule(object, "gl")
    ))
  }
  if (rule == "de") {
    de <- .sfa_fitted_de_rule(object)
    return(.invgauss_rule_from(
      "de",
      de = list(logt = de$log_x, logw = de$logw)
    ))
  }
  stop(
    sprintf("No quadrature rule is available for '%s'.", rule),
    call. = FALSE
  )
}

# Shared quadrature likelihood ----------
# shared quadrature likelihood for the inverse-Gaussian-normal distribution
.invgauss_quad_like <- function(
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
  log_kappa_bounds = c(-20, 20),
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
  log_kappa <- parm[K]
  if (log_kappa <= log_kappa_bounds[1L] || log_kappa >= log_kappa_bounds[2L]) {
    return(.sfa_invalid(N, K))
  }
  kappa <- exp(log_kappa)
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
  ## node-only quantities: eta, h and the two branch probabilities
  cc <- rule$t / kappa
  eta <- 2 * asinh(sqrt(cc / 2))
  ## h = c/sinh(eta) = sqrt(c/(c+2));
  ## the second form has no cancellation at
  ## either end
  h <- sqrt(cc / (cc + 2))
  l1p <- log1p(exp(-eta))
  log_pim <- -l1p
  log_pip <- -eta - l1p
  ## eta grows like log t, so the exp-sinh rule's largest nodes send u_+/sigma_v
  ## past 1e308 for small sigma_v.
  ## Capping the node image at exp(300) keeps g and g^2 finite
  ## (1.9e130, 3.8e260), so a dropped node contributes 0 * 1.9e130 = 0 rather
  ## than 0 * Inf = NaN.
  ## The lower branch needs no cap: e^(-eta) <= 1.
  CAP <- 300
  node_g <- c(exp(-eta), exp(pmin(eta, CAP)))
  log_node_w <- c(rule$log_node_w + log_pim, rule$log_node_w + log_pip)
  core <- .sfa_quad_core(node_g, log_node_w, su_sv, eps_sv)
  ll <- -Wv / 2 + core$log_integral
  ll[core$bad_row] <- -1e100
  if (!gradient) {
    ll <- ll * wHvar
    ll[wHvar == 0] <- 0
    return(ll)
  }
  sc <- .sfa_quad_scores(core, su_sv, eps_sv, inv_sigma_v, node_g, node_g^2)
  ## log(kappa): sign -1 on the lower branch and +1 on the upper, and each
  ## branch pairs with the OTHER branch's probability
  Q <- length(eta)
  sgn <- rep(c(-1, 1), each = Q)
  h_stack <- rep(h, 2L)
  pi_other <- c(exp(log_pip), exp(log_pim))
  A <- core$A
  B <- outer(su_sv, node_g) # S u_pm / sigma_v
  per_node <- sweep(A * B, 2L, pi_other, "+")
  per_node <- sweep(per_node, 2L, sgn * h_stack, "*")
  score_log_kappa <- core$pmean_mat(per_node)
  bad <- core$bad_row |
    !is.finite(sc$beta) |
    !is.finite(sc$Wu) |
    !is.finite(sc$Wv) |
    !is.finite(score_log_kappa)
  if (all(bad)) {
    return(.sfa_invalid(N, K))
  }
  score <- cbind(
    Xvar * sc$beta,
    uHvar * sc$Wu,
    vHvar * sc$Wv,
    log_kappa = score_log_kappa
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
# log-likelihood for the IG-normal distribution (generalized Gauss-Laguerre)
# The rule must use alpha = -1/2, so that its weight is the Gamma(1/2, 1)
# density.
# Prefer
# `gauss_laguerre_rule(n, alpha = -0.5, normalized = TRUE, return_log = TRUE)`.
cinvgaussnormlikeGL <- function(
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
  log_kappa_bounds = c(-20, 20),
  gradient = TRUE
) {
  .invgauss_quad_like(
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
    rule = .invgauss_rule_from("gl", gl = gL),
    log_kappa_bounds = log_kappa_bounds,
    gradient = gradient
  )
}

# log-likelihood for the IG-normal distribution (exp-sinh quadrature)
cinvgaussnormlikeDE <- function(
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
  log_kappa_bounds = c(-20, 20),
  gradient = TRUE
) {
  .invgauss_quad_like(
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
    rule = .invgauss_rule_from("de", de = de),
    log_kappa_bounds = log_kappa_bounds,
    gradient = gradient
  )
}

# log-likelihood for the IG-normal distribution (simulated likelihood)
cinvgaussnormlikeSL <- function(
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
  log_kappa_bounds = c(-20, 20),
  gradient = TRUE
) {
  ctl <- .normalize_sl_control(intControl[
    intersect(
      names(intControl),
      c("nSim", "simType", "seed", "prime", "burn", "leap")
    )
  ])
  ans <- .sfa_sl_stream_call(
    "cinvgaussnormlikeSL_stream_cpp",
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
    logShape_min = log_kappa_bounds[1L],
    logShape_max = log_kappa_bounds[2L],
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
    "log_kappa"
  )
  attr(ll, "gradient") <- score
  ll
}

# Starting value for the log-likelihood ----------
# Starting values for the invgauss-normal model Uses centered second through
# fourth moments and the exact IG invariant.
# Finite shape brackets and variance adjustments are initialization policies.
cstinvgaussnorm <- function(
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
  k4 <- mean(e^4) - 3 * k2^2 # the fourth cumulant, not the fourth moment
  if (!is.finite(k2) || k2 <= 0) {
    stop(
      "The second cumulant of the OLS residuals must be positive.",
      call. = FALSE
    )
  }
  ## The cumulant ratio g = kappa_4^3/kappa_3^4 = (3375/81)/kappa has a unique
  ## positive inverse.
  ## Nearly symmetric sample residuals can nevertheless imply unstable shape and
  ## scale estimates.
  ## Their sensitivities satisfy
  ##   dlog(kappa) = 4*dlog(kappa_3) - 3*dlog(kappa_4),
  ##   dlog(sigma_u) = 3*dlog(kappa_3) - 2*dlog(kappa_4).
  ## The initialization bracket [0.01, 100] corresponds to CV(U) in [0.1, 10].
  ## It limits unstable starts without restricting the fitted shape.
  KAPPA_FLOOR <- 0.01 # CV(u) = 10
  KAPPA_CEIL <- 100 # CV(u) = 0.1
  ok <- is.finite(k3) &&
    is.finite(k4) &&
    k4 > 0 &&
    abs(k3) > 1e-8 * k2^(3 / 2) &&
    (S * k3) < 0
  kap <- NA_real_
  su2 <- NA_real_
  if (ok) {
    kap_raw <- (3375 / 81) * k3^4 / k4^3
    if (is.finite(kap_raw) && kap_raw >= KAPPA_FLOOR && kap_raw <= KAPPA_CEIL) {
      su <- (-S * k3 * kap_raw^2 / 3)^(1 / 3)
      if (is.finite(su) && su > 0) {
        kap <- kap_raw
        su2 <- su^2
      }
    }
    ## a kappa outside the bracket leaves both NA on purpose, so the fallback
    ## below installs kappa = 1
  }
  ## The bracket above is the whole safety net for this family: g is a bijection
  ## onto (0, Inf), so every target has an exact solution and nothing can
  ## saturate.
  ## Which is why a discarded solve has to be said out loud -- an absurd kappa
  ## is indistinguishable from a plausible one.
  mom_ok <- is.finite(kap) && is.finite(su2)
  mom_reason <- if (mom_ok) {
    NULL
  } else if (!is.finite(k3) || !is.finite(k4)) {
    "the third or fourth sample cumulant is not finite"
  } else if (k4 <= 0) {
    "the fourth sample cumulant is not positive"
  } else if (abs(k3) <= 1e-8 * k2^(3 / 2)) {
    "the residuals are almost exactly symmetric, so kappa cannot be determined from these moments"
  } else if ((S * k3) >= 0) {
    paste0(
      "the residual skewness is inconsistent with S = ",
      S,
      "; the inverse Gaussian has kappa_3(u) > 0 for every kappa"
    )
  } else {
    paste0(
      "the implied coefficient of variation of u is outside [",
      signif(1 / sqrt(KAPPA_CEIL), 2),
      ", ",
      signif(1 / sqrt(KAPPA_FLOOR), 2),
      "]"
    )
  }
  if (!mom_ok) {
    ## wrong-skew residuals, non-positive excess kurtosis, or a kappa outside
    ## [KAPPA_FLOOR, KAPPA_CEIL]: no admissible IG matches the three cumulants.
    ## Install a modest valid shape and let ML move;
    ## starting values are not the place to refuse a model.
    kap <- 1
    su2 <- 0.5 * k2
  }
  varu <- su2 / kap
  sv2 <- k2 - varu
  if (!is.finite(sv2) || sv2 <= 0) {
    sv2 <- 0.05 * k2
    varu <- k2 - sv2
    su2 <- varu * kap
  }
  ## heteroskedasticity blocks: e^2 ~ sigma_v^2 + Var(u) and
  ## Var(u_i) = sigma_u,i^2/kappa, so the scale proxy multiplies by kappa,
  ## which makes its intercept reproduce log(su2) when uHvar is an intercept
  ## only.
  floor_v <- max(.Machine$double.xmin, 1e-8 * k2)
  if (nuZUvar == 1L) {
    delta <- log(su2)
  } else {
    dep_u <- log(pmax(abs(e^2 - sv2), floor_v)) + log(kap)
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
  ## E[u] = mu = sigma_u, so OLS absorbs -S sigma_u
  beta <- if (!is.null(names(olsObj)) && names(olsObj)[1L] == "(Intercept)") {
    c(olsObj[1L] + S * sqrt(su2), olsObj[-1L])
  } else {
    olsObj
  }
  # Verify final parameters, including any variance or shape adjustments.
  target_moments <- c(k2, k3, k4)
  returned_moments <- c(
    sv2 + su2 / kap,
    -S * 3 * su2^1.5 / kap^2,
    15 * su2^2 / kap^3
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
    c(beta, delta, phi, log_kappa = log(kap)),
    family = "inverse Gaussian",
    exact = mom_ok,
    reason = mom_reason,
    detail = list(
      kappa = kap,
      sigma_u2 = su2,
      sigma_v2 = sv2,
      varu = varu,
      k2 = k2,
      k3 = k3,
      k4 = k4,
      cv_u = 1 / sqrt(kap),
      skew_u = 3 / sqrt(kap),
      exkurt_u = 15 / kap
    )
  )
}

# Conditional mode of inverse Gaussian-normal inefficiency ----------
# For x = log(u), the log density of U evaluated at exp(x) is
#   l(x) = -3*x/2 - kappa*(cosh(x - log(sigma_u)) - 1)
#          - (eps + S*exp(x))^2 / (2*sigma_v^2).
# The Gaussian likelihood term can make this function nonconcave.
# Scan for sign-changing stationary roots, refine each root, and compare their
# log densities.
# No Jacobian is added because the target is the mode of U.
.invgauss_cond_mode <- function(
  epsilon,
  sigma_u,
  sigma_v,
  S,
  kappa,
  grid_n = 401L
) {
  .sfa_polynomial_mode(epsilon, sigma_u, sigma_v, S, kappa, "ig")
}

# Conditional efficiencies estimation ----------
# shared quadrature efficiencies for the IG-normal distribution
.invgauss_eff_quad <- function(object, rule) {
  s <- .sfacross_eff_setup(object, shape = TRUE)
  kappa <- s$shape
  S <- object$S
  su_sv <- S * s$sigma_u / s$sigma_v
  eps_sv <- s$epsilon / s$sigma_v
  CAP <- 300
  cc <- rule$t / kappa
  eta <- 2 * asinh(sqrt(cc / 2))
  l1p <- log1p(exp(-eta))
  node_g <- c(exp(-eta), exp(pmin(eta, CAP)))
  log_node_w <- c(rule$log_node_w - l1p, rule$log_node_w - eta - l1p)
  core <- .sfa_quad_core(node_g, log_node_w, su_sv, eps_sv)
  ## E[u|eps] = sigma_u E[e^(pm eta)|eps]
  u <- s$sigma_u * core$pmean(node_g)
  u[core$bad_row] <- NA_real_
  m <- .invgauss_cond_mode(
    epsilon = s$epsilon,
    sigma_u = s$sigma_u,
    sigma_v = s$sigma_v,
    S = S,
    kappa = kappa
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

# Conditional efficiency measures for IG-Normal using SL
cinvgaussnormeffSL <- function(object, level) {
  mm <- .sfacross_model_matrices(object)
  ctl <- .sfa_fitted_sl_control(object)
  N <- length(mm$Yvar)
  lkb <- object$intInfo$log_kappa_bounds
  if (is.null(lkb)) {
    lkb <- c(-20, 20)
  }
  ans <- .sfa_sl_stream_call(
    "cinvgaussnormlikeSL_stream_cpp",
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
    logShape_min = lkb[1L],
    logShape_max = lkb[2L],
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

# Conditional efficiency measures for IG-Normal
cinvgaussnormeff <- function(object, level) {
  rule <- tolower(object$intRuleUsed)
  if (rule %in% c("gl", "de")) {
    return(.invgauss_eff_quad(object, .invgauss_rule(object)))
  }
  if (rule == "sl") {
    return(cinvgaussnormeffSL(object = object, level = level))
  }
  stop(
    sprintf(
      "Unknown inverse-Gaussian integration rule '%s'.",
      object$intRuleUsed
    ),
    call. = FALSE
  )
}

# Marginal effects on inefficiencies ----------
# marginal impact on E[u] for the IG-normal distribution
# E[u] = mu = sigma_u = exp(Wu/2), so d E[u]/d Wu = E[u]/2.
# kappa does not
# enter the mean at all -- a feature of this parametrisation worth knowing,
# since it means the Eu marginal effects are identical to the exponential
# family's.
cmarginvgaussnorm_Eu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  uHvar <- .sfacross_uHvar(object)
  Eu <- exp(drop(uHvar %*% delta) / 2)
  .marg_df(.marg_block(delta[-1L], 0.5 * Eu, colnames(uHvar)[-1L]), "Eu_")
}

# marginal impact on Var[u] for the IG-normal distribution
# Var[u] = mu^3/lambda = sigma_u^2/kappa = exp(Wu)/kappa, so
# d Var/d Wu = Var.
cmarginvgaussnorm_Vu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  kappa <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  uHvar <- .sfacross_uHvar(object)
  Vu <- exp(drop(uHvar %*% delta)) / kappa
  .marg_df(.marg_block(delta[-1L], Vu, colnames(uHvar)[-1L]), "Vu_")
}

# marginal impact on E[exp(-u)] for the IG-normal distribution
# Closed form, from the IG moment generating function:
#   E[e^-U] = exp(kappa [1 - r]),   r = sqrt(1 + 2 sigma_u/kappa)
#   d E[e^-U]/d Wu = -E[e^-U] sigma_u / (2 r)
# No quadrature rule, so none of the "which fixed rule" argument the other
# families need here.
cmarginvgaussnorm_Eexpu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  kappa <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  uHvar <- .sfacross_uHvar(object)
  sigma_u <- exp(drop(uHvar %*% delta) / 2)
  r <- exp(.5 * .logspace_add(0, log(2) + log(sigma_u) - log(kappa)))
  Ee <- exp(-sigma_u / (.5 + .5 * r))
  dEdWu <- -Ee * sigma_u / (2 * r)
  .marg_df(.marg_block(delta[-1L], dEdWu, colnames(uHvar)[-1L]), "Eexpu_")
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for the IG-normal distribution
cmarginvgaussnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossInvGauss")
  extra <- .rule_extra(object, "invgauss")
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
# partial effects of frontier variables on conditional inefficiencies for the
# IG-normal distribution
cpartinvgaussnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossInvGauss")
  extra <- .rule_extra(object, "invgauss")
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
