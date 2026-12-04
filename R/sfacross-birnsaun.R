################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: Birnbaum-Saunders - normal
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
# phi0 denotes the standard normal density and w = u/sigma_u.
# f_U(u) = [sqrt(w) + 1/sqrt(w)]/(2*alpha*u) *
#          phi0((sqrt(w) - 1/sqrt(w))/alpha).
# Parameters satisfy sigma_u > 0 and alpha > 0.
# sigma_u is the Birnbaum-Saunders scale and the median of U.
# It is generally neither the mean nor the standard deviation of U.

# Moments and special cases
# E[U] = sigma_u*(1 + alpha^2/2).
# Var(U) = sigma_u^2*alpha^2*(1 + 5*alpha^2/4).
# All real-order raw moments exist for finite positive parameters.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_alpha.
# alpha = exp(log_alpha).
# Shape parameters are common across observations.

# Numerical representation
# For Z ~ N(0, 1), U = sigma_u*exp(2*asinh(alpha*Z/2)).
# GH and SL use this normal representation.
# DE integrates the unit-scale Birnbaum-Saunders density.
# ------------------------------------------------------------------------------

# Node-level helpers ----------
# log of the unit BS(alpha, 1) density at w = exp(x)
#   log f_W = -log(2 alpha) - log sqrt(2 pi) - 3x/2 + log(1 + e^x)
#             - (cosh x - 1)/alpha^2
# cosh(x) - 1 is formed as 2 sinh(x/2)^2: exact in the small-x limit, where
# it is x^2/2, and representable at x = 473 (2 sinh(236.5)^2 = 2.3e204),
# where cosh(x) - 1 computed directly would lose the subtraction and
# exp(x)/2 would be the only safe form.
# Free check on any rule built from this: sum(exp(logw + .bs_log_fW)) must be 1,
# since f_W is a density.
# .birnsaun_de_rule below uses exactly that to refuse a DE rule too coarse for
# the fitted alpha.
.bs_log_fW <- function(x, alpha) {
  sh <- sinh(pmin(abs(x), 300) / 2)
  -log(2 * alpha) -
    .HALF_LOG2PI -
    1.5 * x +
    .logspace_add(0, x) -
    2 * sh * sh / alpha^2
}

# log of the BS node image, 2 asinh(alpha z / 2)
.bs_log_h <- function(z, alpha) 2 * asinh(alpha * z / 2)

# d log h / d log alpha = alpha z / sqrt(1 + (alpha z / 2)^2)
.bs_dlogh_dlogalpha <- function(z, alpha) {
  y <- alpha * z / 2
  alpha * z / sqrt(1 + y * y)
}

# Shared quadrature likelihood ----------
# shared quadrature likelihood for the Birnbaum-Saunders-normal distribution
.birnsaun_quad_like <- function(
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
  log_alpha_bounds = c(-20, 20),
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
  log_alpha <- parm[K]
  if (log_alpha <= log_alpha_bounds[1L] || log_alpha >= log_alpha_bounds[2L]) {
    return(.sfa_invalid(N, K))
  }
  alpha <- exp(log_alpha)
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
  ## On the GH route log h stays below about 50 for any representable alpha --
  ## asinh grows logarithmically, so h ~ (alpha z)^2 and the image is polynomial
  ## in the node, not exponential.
  ## On the DE route the exp-sinh rule carries log w to 473, so w/sigma_v and
  ## then A*A overflow for sigma_v below about 1e-26.
  ## Capping the image at exp(300) keeps g and g^2 finite (1.9e130 and 3.8e260),
  ## so a dropped node contributes 0 * 1.9e130 = 0 instead of 0 * Inf = NaN.
  ## The same capped node enters the DE weight, so density and image are
  ## evaluated at one node set.
  CAP <- 300
  if (identical(rule$type, "gh")) {
    log_g <- pmin(.bs_log_h(rule$z, alpha), CAP)
    node_g <- exp(pmin(log_g, CAP))
    log_node_w <- rule$logw # parameter free
  } else {
    log_g <- rule$log_x
    node_g <- exp(pmin(log_g, CAP))
    ## the exp-sinh Jacobian that .de_rule divides out of log_base_weight is put
    ## straight back -- the unit BS density carries no compensating 1/w
    log_node_w <- rule$log_base_weight + log_g + .bs_log_fW(log_g, alpha)
  }
  core <- .sfa_quad_core(node_g, log_node_w, su_sv, eps_sv)
  ll <- -Wv / 2 + core$log_integral
  ll[core$bad_row] <- -1e100
  if (!gradient) {
    ll <- ll * wHvar
    ll[wHvar == 0] <- 0
    return(ll)
  }
  g2 <- node_g * node_g
  sc <- .sfa_quad_scores(core, su_sv, eps_sv, inv_sigma_v, node_g, g2)
  if (identical(rule$type, "gh")) {
    ## alpha moves the nodes: dg/dlog_alpha = g dlogh, so
    ## d ll/d log_alpha = E[-A su_sv g dlogh] and A = eps_sv + su_sv g
    dlogh <- .bs_dlogh_dlogalpha(rule$z, alpha)
    gd1 <- core$pmean(node_g * dlogh)
    gd2 <- core$pmean(g2 * dlogh)
    score_log_alpha <- -su_sv * (eps_sv * gd1 + su_sv * gd2)
  } else {
    ## alpha moves the weight:
    ## d log f_W/d log_alpha = -1 + 2(cosh x - 1)/alpha^2
    sh <- sinh(pmin(abs(log_g), 300) / 2)
    cosh_m1 <- 2 * sh * sh
    score_log_alpha <- -1 + 2 * core$pmean(cosh_m1) / alpha^2
  }
  bad <- core$bad_row |
    !is.finite(sc$beta) |
    !is.finite(sc$Wu) |
    !is.finite(sc$Wv) |
    !is.finite(score_log_alpha)
  if (all(bad)) {
    return(.sfa_invalid(N, K))
  }
  score <- cbind(
    Xvar * sc$beta,
    uHvar * sc$Wu,
    vHvar * sc$Wv,
    log_alpha = score_log_alpha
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

# Check unit BS prior mass on a DE rule
.birnsaun_de_rule <- function(de, alpha, tol = 1e-6) {
  r <- .de_rule(de)
  log_x <- pmin(r$log_x, 300)
  total <- sum(exp(r$log_base_weight + log_x + .bs_log_fW(log_x, alpha)))
  if (!is.finite(total) || abs(total - 1) > tol) {
    stop(
      sprintf(
        paste0(
          "The exp-sinh rule integrates the unit Birnbaum-Saunders density ",
          "to %.8f instead of 1 at alpha = %.4g. ",
          "The grid does not resolve the density peak. ",
          "Use a finer DE grid or ",
          "refit with intRule = 'sl'."
        ),
        total,
        alpha
      ),
      call. = FALSE
    )
  }
  list(type = "de", log_x = r$log_x, log_base_weight = r$log_base_weight)
}

# Check whether the Hermite spacing resolves the posterior peak.
# The approximate half-width is
#   dz = sigma_v * sqrt(1 + (alpha*z_star/2)^2) / (abs(eps)*alpha),
#   z_star = (2/alpha) * sinh(0.5 * log(abs(eps)/sigma_u)).
# Compare this width with the node spacing.
# This observation-dependent check motivates using SL as the default.
.birnsaun_gh_resolves <- function(gH, alpha, epsilon, sigma_u, sigma_v) {
  rule <- .sfa_normalise_gh(gH)
  spacing <- min(diff(sort(rule$z)))
  ae <- pmax(abs(epsilon), 1e-300)
  zstar <- (2 / alpha) * sinh(0.5 * (log(ae) - log(sigma_u)))
  dz <- sigma_v * sqrt(1 + (alpha * zstar / 2)^2) / (ae * alpha)
  ratio <- dz / spacing
  list(
    ratio = ratio,
    spacing = spacing,
    frac_unresolved = mean(ratio < 1)
  )
}

# Log-likelihoods ----------
# log-likelihood for the Birnbaum-Saunders-normal distribution (Gauss-Hermite)
cbirnsaunnormlikeGH <- function(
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
  gH,
  log_alpha_bounds = c(-20, 20),
  gradient = TRUE
) {
  rule <- .sfa_normalise_gh(gH)
  .birnsaun_quad_like(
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
    rule = rule,
    log_alpha_bounds = log_alpha_bounds,
    gradient = gradient
  )
}

# log-likelihood for the Birnbaum-Saunders-normal distribution (exp-sinh)
# The integral is taken in w = u/sigma_u, not through the probability
# integral transform.
# The draft route put tanh-sinh nodes t on (0,1) and
# then set z = qnorm(t);
# a tanh-sinh rule of any useful depth produces
# nodes whose 1 - t is below double eps, so t rounds to exactly 1 and
# qnorm(1) is +Inf.
# Integrating in w needs no quantile function, reuses de_expsinh_nodes_log, and
# lands on the same de_x/de_log_x/ de_log_base_weight layout as the Nakagami,
# Weibull and lognormal.
cbirnsaunnormlikeDE <- function(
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
  log_alpha_bounds = c(-20, 20),
  gradient = TRUE
) {
  r <- .de_rule(de)
  .birnsaun_quad_like(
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
    rule = list(
      type = "de",
      log_x = r$log_x,
      log_base_weight = r$log_base_weight
    ),
    log_alpha_bounds = log_alpha_bounds,
    gradient = gradient
  )
}

# log-likelihood for the Birnbaum-Saunders-normal distribution (SL)
cbirnsaunnormlikeSL <- function(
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
  log_alpha_bounds = c(-20, 20),
  gradient = TRUE
) {
  ctl <- .normalize_sl_control(intControl[
    intersect(
      names(intControl),
      c("nSim", "simType", "seed", "prime", "burn", "leap")
    )
  ])
  ans <- .sfa_sl_stream_call(
    "cbirnsaunnormlikeSL_stream_cpp",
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
    logShape_min = log_alpha_bounds[1L],
    logShape_max = log_alpha_bounds[2L],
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
    "log_alpha"
  )
  attr(ll, "gradient") <- score
  ll
}

# starting value for the log-likelihood ----------
# Starting values for the birnsaun-normal model
# Solves one scalar cumulant invariant for alpha, then recovers the two scales.
# Shape brackets and variance floors can require fallback starts.
cstbirnsaunnorm <- function(
  olsObj,
  epsiRes,
  S,
  nuZUvar,
  uHvar,
  nvZVvar,
  vHvar
) {
  epsiRes <- as.numeric(epsiRes)
  if (length(epsiRes) < 5L || any(!is.finite(epsiRes))) {
    stop(
      "'epsiRes' must contain at least five finite observations.",
      call. = FALSE
    )
  }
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
  .C2 <- function(a) a^2 * (5 * a^2 + 4) / 4
  .C3 <- function(a) a^4 * (11 * a^2 + 6) / 2
  .K <- function(a) 3 * a^6 * (93 * a^2 + 40) / 8
  ## log g, overflow-free: the alpha^18 and alpha^16 powers cancel
  .g_log <- function(a) {
    3 *
      log(3 / 8) +
      4 * log(2) +
      2 * log(a) +
      3 * log(93 * a^2 + 40) -
      4 * log(11 * a^2 + 6)
  }
  ## The cumulant ratio g = kappa_4^3/kappa_3^4 increases with alpha, with
  ##   sup(g) = (6*93/25)^3 / (44/5^(3/2))^4 = 46.35449892,
  ##   g ~ (125/3) * alpha^2 as alpha -> 0.
  ## A target above the supremum has no moment solution.
  ## Near either limit the moments can imply unstable scales, so use a bounded
  ## starting shape and retain the adjustment in the initialization diagnostics.
  ## These bounds constrain initialization, not the fitted model.
  A_FLOOR <- 0.05 # g = 0.104
  A_CEIL <- 10 # g = 45.944, 0.88% below sup g = 46.35449892
  num <- m4 - 3 * m2^2
  ok <- is.finite(num) &&
    num > 0 &&
    is.finite(m3) &&
    abs(m3) > 1e-8 * m2^(3 / 2) &&
    (S * m3) < 0
  a_hat <- NA_real_
  if (ok) {
    target <- 3 * log(num) - 4 * log(abs(m3))
    g_lo <- .g_log(A_FLOOR)
    g_hi <- .g_log(A_CEIL)
    if (target > g_lo && target < g_hi) {
      lo <- log(A_FLOOR)
      hi <- log(A_CEIL)
      for (it in seq_len(200L)) {
        mid <- 0.5 * (lo + hi)
        if (.g_log(exp(mid)) < target) lo <- mid else hi <- mid # g increases
      }
      a_hat <- exp(0.5 * (lo + hi))
    }
    ## Leave a_hat unavailable when the target lies outside the finite moment
    ## bracket.
    ## The fallback then uses alpha = 0.5 and records the adjustment.
  }
  su2 <- NA_real_
  varu <- NA_real_
  if (is.finite(a_hat)) {
    Kk <- .K(a_hat)
    if (is.finite(Kk) && Kk > 0) {
      t_hat <- sqrt(num / Kk)
      if (is.finite(t_hat) && t_hat > 0) {
        su2 <- t_hat
        varu <- t_hat * .C2(a_hat)
      }
    }
  }
  mom_ok <- is.finite(su2) && is.finite(varu) && is.finite(a_hat)
  mom_reason <- if (mom_ok) {
    NULL
  } else if (!is.finite(num) || num <= 0) {
    "the fourth sample cumulant m4 - 3 m2^2 is not positive"
  } else if (!is.finite(m3) || abs(m3) <= 1e-8 * m2^(3 / 2)) {
    "the residuals are almost exactly symmetric"
  } else if ((S * m3) >= 0) {
    paste0(
      "the residual skewness is inconsistent with S = ",
      S,
      "; the Birnbaum-Saunders has kappa_3(u) > 0 for every alpha"
    )
  } else {
    paste0(
      "the cumulant ratio is above sup g = 46.35449892, so no ",
      "Birnbaum-Saunders reproduces all three moments; alpha = 0.5 is a ",
      "default, not an estimate"
    )
  }
  if (!mom_ok) {
    ## wrong-skew residuals, non-positive excess kurtosis, or a target above the
    ## supremum.
    ## Install a modest valid shape and let ML move.
    a_hat <- 0.5
    varu <- 0.5 * m2
    su2 <- varu / .C2(a_hat)
  }
  sv2 <- m2 - varu
  if (!is.finite(sv2) || sv2 <= 0) {
    sv2 <- 0.05 * m2
    varu <- m2 - sv2
    su2 <- varu / .C2(a_hat)
  }
  ## heteroskedasticity blocks
  ## e^2 ~ sigma_v^2 + Var(U) and Var(U_i) = sigma_u,i^2 C2(alpha), so the
  ## scale proxy is the Var(U) proxy divided by C2 -- which makes its intercept
  ## reproduce log(su2) exactly when uHvar has no covariates.
  floor_v <- max(.Machine$double.xmin, 1e-8 * m2)
  if (nuZUvar == 1L) {
    delta <- log(su2)
  } else {
    dep_u <- log(pmax(abs(e^2 - sv2), floor_v)) - log(.C2(a_hat))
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
  ## frontier intercept: OLS absorbs -S E(U) = -S sigma_u (1 + alpha^2/2)
  beta <- if (!is.null(names(olsObj)) && names(olsObj)[1L] == "(Intercept)") {
    c(
      olsObj[1L] + S * sqrt(su2) * (1 + a_hat^2 / 2),
      olsObj[-1L]
    )
  } else {
    olsObj
  }
  # Verify final parameters, including any variance or shape adjustments.
  target_moments <- c(m2, m3, m4 - 3 * m2^2)
  returned_moments <- c(
    sv2 + varu,
    -S * su2^1.5 * .C3(a_hat),
    su2^2 * .K(a_hat)
  )
  moment_units <- c(m2, m2^1.5, m2^2)[seq_len(3)]
  discrepancy <- abs(returned_moments - target_moments) /
    pmax(abs(target_moments), .Machine$double.eps * moment_units)
  if (any(!is.finite(discrepancy)) || max(discrepancy) > 1e-6) {
    mom_ok <- FALSE
    if (is.null(mom_reason)) {
      mom_reason <- "Final starting parameters required moment adjustments"
    }
  }
  .sfa_mom_attach(
    c(beta, delta, phi, log_alpha = log(a_hat)),
    family = "Birnbaum-Saunders",
    exact = mom_ok,
    reason = mom_reason,
    detail = list(
      alpha = a_hat,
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
# the integration rule a fitted BS object carries
# Returns the same `rule` list .birnsaun_quad_like wants, so the efficiencies
# and the likelihood are guaranteed to use one posterior.
.birnsaun_rule <- function(object) {
  rule <- tolower(object$intRuleUsed)
  if (rule == "gh") {
    return(.sfa_normalise_gh(.sfa_fitted_gaussian_rule(object, "gh")))
  }
  if (rule == "de") {
    alpha <- exp(object$mlParam[
      object$nXvar + object$nuZUvar + object$nvZVvar + 1L
    ])
    return(.birnsaun_de_rule(.sfa_fitted_de_rule(object), alpha))
  }
  stop(
    sprintf("No quadrature rule is available for '%s'.", rule),
    call. = FALSE
  )
}

# Conditional mode of Birnbaum-Saunders-normal inefficiency ----------
# Use vectorized bisection in the region covered by the curvature check.
# Otherwise scan for sign-changing stationary roots, refine each root, and
# compare posterior log densities.
# The target is the mode of U, evaluated on a log-u scale.
.birnsaun_cond_mode <- function(
  epsilon,
  sigma_u,
  sigma_v,
  S,
  alpha,
  grid_n = 401L
) {
  .sfa_polynomial_mode(epsilon, sigma_u, sigma_v, S, alpha, "bs")
}

# Conditional efficiencies estimation ----------
# shared quadrature efficiencies for the BS-normal distribution
# One posterior, built from the same rule the likelihood used, so u, teBC and
# teBC_reciprocal are all consistent with the reported log-likelihood.
# E[u|eps] = sigma_u E[w|eps], so sigma_u multiplies the finished ratio
# once and never an individual node.
.birnsaun_eff_quad <- function(object, rule) {
  s <- .sfacross_eff_setup(object, shape = TRUE)
  alpha <- s$shape
  S <- object$S
  su_sv <- S * s$sigma_u / s$sigma_v
  eps_sv <- s$epsilon / s$sigma_v
  CAP <- 300
  if (identical(rule$type, "gh")) {
    log_g <- pmin(.bs_log_h(rule$z, alpha), CAP)
    node_g <- exp(pmin(log_g, CAP))
    log_node_w <- rule$logw
  } else {
    log_g <- rule$log_x
    node_g <- exp(pmin(log_g, CAP))
    log_node_w <- rule$log_base_weight + log_g + .bs_log_fW(log_g, alpha)
  }
  core <- .sfa_quad_core(node_g, log_node_w, su_sv, eps_sv)
  u <- s$sigma_u * core$pmean(node_g)
  u[core$bad_row] <- NA_real_
  m <- .birnsaun_cond_mode(
    epsilon = s$epsilon,
    sigma_u = s$sigma_u,
    sigma_v = s$sigma_v,
    S = S,
    alpha = alpha
  )
  if (isTRUE(object$logDepVar)) {
    ## exp(-u) is bounded by 1, so it is averaged directly;
    ## exp(+u) is not,
    ## so it goes through the core's own row maximum
    teBC <- core$pmean_mat(exp(-outer(s$sigma_u, node_g)))
    teBC_reciprocal <- core$pmean_mat_log(outer(s$sigma_u, node_g))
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

# Conditional efficiency measures for BS-Normal using SL
cbirnsaunnormeffSL <- function(object, level) {
  mm <- .sfacross_model_matrices(object)
  ctl <- .sfa_fitted_sl_control(object)
  N <- length(mm$Yvar)
  lab <- object$intInfo$log_alpha_bounds
  if (is.null(lab)) {
    lab <- c(-20, 20)
  }
  ans <- .sfa_sl_stream_call(
    "cbirnsaunnormlikeSL_stream_cpp",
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
    logShape_min = lab[1L],
    logShape_max = lab[2L],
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

# Conditional efficiency measures for BS-Normal
cbirnsaunnormeff <- function(object, level) {
  rule <- tolower(object$intRuleUsed)
  if (rule %in% c("gh", "de")) {
    return(.birnsaun_eff_quad(object, .birnsaun_rule(object)))
  }
  if (rule == "sl") {
    return(cbirnsaunnormeffSL(object = object, level = level))
  }
  stop(
    sprintf(
      "Unknown Birnbaum-Saunders integration rule '%s'.",
      object$intRuleUsed
    ),
    call. = FALSE
  )
}

# Marginal effects on inefficiencies ----------
# marginal impact on E[u] for the BS-normal distribution
# E[U] = sigma_u (1 + alpha^2/2) with sigma_u = exp(Wu/2), so
# d E[U]/d Wu = E[U]/2.
# alpha is a scalar, not a covariate block, so only
# the uHvar columns contribute.
cmargbirnsaunnorm_Eu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  alpha <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  uHvar <- .sfacross_uHvar(object)
  Eu <- exp(drop(uHvar %*% delta) / 2) * (1 + alpha^2 / 2)
  .marg_df(
    .marg_block(delta[-1L], 0.5 * Eu, colnames(uHvar)[-1L]),
    "Eu_"
  )
}

# marginal impact on Var[u] for the BS-normal distribution
# Var[U] = sigma_u^2 C2(alpha) = exp(Wu) alpha^2 (5 alpha^2 + 4)/4, so
# d Var/d Wu = Var.
# The textbook form (alpha sigma_u)^2 (1 + 5 alpha^2/4)
# is the same expression.
cmargbirnsaunnorm_Vu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  alpha <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  uHvar <- .sfacross_uHvar(object)
  Vu <- exp(drop(uHvar %*% delta)) * alpha^2 * (5 * alpha^2 + 4) / 4
  .marg_df(
    .marg_block(delta[-1L], Vu, colnames(uHvar)[-1L]),
    "Vu_"
  )
}

# marginal impact on E[exp(-u)] for the BS-normal distribution
# Differentiates the elementary Laplace transform with respect to Wu, then
# multiplies by scale-covariate coefficients.
cmargbirnsaunnorm_Eexpu <- function(object, gH = NULL) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  alpha <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  uHvar <- .sfacross_uHvar(object)
  su <- exp(drop(uHvar %*% delta) / 2)
  root <- exp(.5 * .logspace_add(0, log(2) + 2 * log(alpha) + log(su)))
  value <- .5 * (1 + 1 / root) * exp(-su / (.5 + .5 * root))
  derivative <- -.5 * su * value * (1 / root + alpha^2 / (root^2 * (root + 1)))
  .marg_df(.marg_block(delta[-1L], derivative, colnames(uHvar)[-1L]), "Eexpu_")
}


# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for the BS-normal distribution
cmargbirnsaunnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossBirnSaun")
  extra <- .rule_extra(object, "birnsaun")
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
# BS-normal distribution
cpartbirnsaunnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossBirnSaun")
  extra <- .rule_extra(object, "birnsaun")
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
