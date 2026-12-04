################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: lognormal - normal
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
# phi0 denotes the standard normal density.
# f_U(u) = phi0((log(u) - mu)/sigma_u)/(u*sigma_u).
# log(U) ~ N(mu, sigma_u^2), with mu real and sigma_u > 0.
# mu is the log-location and sigma_u is the standard deviation of log(U).
# sigma_u^2 is Var(log(U)), rather than Var(U).
# The median of U is exp(mu).

# Moments and special cases
# E[U] = exp(mu + sigma_u^2/2).
# Var(U) = exp(2*mu + sigma_u^2)*[exp(sigma_u^2) - 1].
# E[U^r] = exp(r*mu + r^2*sigma_u^2/2), for every real r.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# mu_i = muHvar[i, ] %*% omega.
# Parameter order: beta, omega, delta, phi.

# Numerical representation
# GH moves the lognormal node images with the location and log spread.
# DE keeps the positive U nodes fixed and changes their lognormal weights.
# Each route differentiates its own selected finite-sum likelihood.
#-------------------------------------------------------------------------------

# Shared quadrature likelihood ----------
.lognormal_quad_like <- function(
  parm,
  nXvar,
  nmuZUvar,
  nuZUvar,
  nvZVvar,
  muHvar,
  uHvar,
  vHvar,
  Yvar,
  Xvar,
  S,
  wHvar,
  rule,
  gradient = TRUE
) {
  N <- length(Yvar)
  K <- length(parm)
  if (is.null(wHvar)) {
    wHvar <- rep(1, N)
  }
  if (
    any(!is.finite(parm)) ||
      K != nXvar + nmuZUvar + nuZUvar + nvZVvar
  ) {
    return(.sfa_invalid(N, K))
  }
  beta <- parm[seq_len(nXvar)]
  omega <- parm[nXvar + seq_len(nmuZUvar)]
  delta <- parm[nXvar + nmuZUvar + seq_len(nuZUvar)]
  phi <- parm[nXvar + nmuZUvar + nuZUvar + seq_len(nvZVvar)]
  mu <- as.numeric(muHvar %*% omega)
  Wu <- as.numeric(uHvar %*% delta)
  Wv <- as.numeric(vHvar %*% phi)
  epsilon <- as.numeric(Yvar - Xvar %*% beta)
  if (
    any(!is.finite(mu)) ||
      any(!is.finite(Wu)) ||
      any(!is.finite(Wv)) ||
      any(!is.finite(epsilon))
  ) {
    return(.sfa_invalid(N, K))
  }
  sigma_u <- exp(Wu / 2)
  inv_sigma_v <- exp(-Wv / 2)
  eps_sv <- epsilon * inv_sigma_v
  if (
    any(!is.finite(sigma_u)) ||
      any(sigma_u <= 0) ||
      any(!is.finite(inv_sigma_v)) ||
      any(!is.finite(eps_sv))
  ) {
    return(.sfa_invalid(N, K))
  }
  # Keep logarithmic displacements and DE nodes unchanged.
  # Only the final dimensionless u/sigma_v image is capped before forming its
  # square.
  CAP <- 300
  if (identical(rule$type, "gh")) {
    x <- rule$x
    ## L is logarithmic: combine location and noise scale before exponentiating
    L <- sqrt(2) * outer(sigma_u, x)
    ## node image u/sigma_v, capped;
    ## su_sv is then the SIGN alone
    node_g <- exp(pmin(mu + L - Wv / 2, CAP))
    ## f_LN(u) du = (1/sqrt(pi)) e^(-x^2) dx, so the whole density is here
    log_node_w <- rule$logw - 0.5 * log(pi)
    su_sv <- rep(S, N)
  } else {
    ## Preserve the physical DE log-node in both the density and normal image
    log_u <- rule$log_x
    node_g <- exp(pmin(outer(-Wv / 2, log_u, "+"), CAP))
    ## z = (log u - mu)/sigma_u;
    ## the lognormal density stays in the weight.
    ## The exp-sinh Jacobian u that .de_rule divides out of log_base_weight is
    ## exactly the 1/u in f_LN, so neither is put back: what remains is
    ## log_base_weight - Wu/2 + log phi(z).
    z <- (matrix(log_u, nrow = N, ncol = length(log_u), byrow = TRUE) - mu) /
      sigma_u
    log_node_w <- sweep(-0.5 * z * z, 2L, rule$log_base_weight, "+") -
      Wu / 2 -
      .HALF_LOG2PI
    su_sv <- rep(S, N)
  }
  core <- .sfa_quad_core(node_g, log_node_w, su_sv, eps_sv)
  ll <- -Wv / 2 + core$log_integral
  ll[core$bad_row] <- -1e100
  if (!gradient) {
    ll <- ll * wHvar
    ll[wHvar == 0] <- 0
    return(ll)
  }
  A <- core$A
  EA <- core$pmean_mat(A)
  EA2 <- core$pmean_mat(A * A)
  sc_beta <- EA * inv_sigma_v
  sc_Wv <- 0.5 * EA2 - 0.5
  if (identical(rule$type, "gh")) {
    B <- su_sv * node_g # S u / sigma_v
    AB <- A * B
    sc_mu <- -core$pmean_mat(AB)
    sc_Wu <- -0.5 * core$pmean_mat(AB * L)
  } else {
    sc_mu <- core$pmean_mat(z) / sigma_u
    sc_Wu <- 0.5 * (core$pmean_mat(z * z) - 1)
  }
  bad <- core$bad_row |
    !is.finite(sc_beta) |
    !is.finite(sc_mu) |
    !is.finite(sc_Wu) |
    !is.finite(sc_Wv)
  if (all(bad)) {
    return(.sfa_invalid(N, K))
  }
  score <- cbind(
    Xvar * sc_beta,
    muHvar * sc_mu,
    uHvar * sc_Wu,
    vHvar * sc_Wv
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
# log-likelihood for the lognormal-normal distribution (Gauss-Hermite)
clognormlikeGH <- function(
  parm,
  nXvar,
  nmuZUvar,
  nuZUvar,
  nvZVvar,
  muHvar,
  uHvar,
  vHvar,
  Yvar,
  Xvar,
  S,
  wHvar,
  gH,
  gradient = TRUE
) {
  rule <- .sfa_normalise_gh(gH, convention = "physicists")
  .lognormal_quad_like(
    parm = parm,
    nXvar = nXvar,
    nmuZUvar = nmuZUvar,
    nuZUvar = nuZUvar,
    nvZVvar = nvZVvar,
    muHvar = muHvar,
    uHvar = uHvar,
    vHvar = vHvar,
    Yvar = Yvar,
    Xvar = Xvar,
    S = S,
    wHvar = wHvar,
    rule = rule,
    gradient = gradient
  )
}

# log-likelihood for the lognormal-normal distribution (exp-sinh quadrature)
# The integral is taken in u itself, so the exp-sinh Jacobian that .de_rule
# divides out of log_base_weight is precisely the 1/u in the lognormal density:
# neither is put back, and the node term is log_base_weight - Wu/2 + log
# phi((log u - mu)/sigma_u).
clognormlikeDE <- function(
  parm,
  nXvar,
  nmuZUvar,
  nuZUvar,
  nvZVvar,
  muHvar,
  uHvar,
  vHvar,
  Yvar,
  Xvar,
  S,
  wHvar,
  de,
  gradient = TRUE
) {
  rule <- .de_rule(de)
  .lognormal_quad_like(
    parm = parm,
    nXvar = nXvar,
    nmuZUvar = nmuZUvar,
    nuZUvar = nuZUvar,
    nvZVvar = nvZVvar,
    muHvar = muHvar,
    uHvar = uHvar,
    vHvar = vHvar,
    Yvar = Yvar,
    Xvar = Xvar,
    S = S,
    wHvar = wHvar,
    rule = list(
      type = "de",
      log_x = rule$log_x,
      log_base_weight = rule$log_base_weight
    ),
    gradient = gradient
  )
}

# Lognormal-normal simulated likelihood ----------
# Call clognormlikeSL_stream_cpp through the shared SL interface.
clognormlikeSL <- function(
  parm,
  nXvar,
  nmuZUvar,
  nuZUvar,
  nvZVvar,
  muHvar,
  uHvar,
  vHvar,
  Yvar,
  Xvar,
  S,
  wHvar,
  intControl,
  gradient = TRUE
) {
  ctl <- .normalize_sl_control(intControl[
    intersect(
      names(intControl),
      c("nSim", "simType", "seed", "prime", "burn", "leap")
    )
  ])
  ans <- .sfa_sl_stream_call(
    "clognormlikeSL_stream_cpp",
    ctl,
    parm = parm,
    Xvar = Xvar,
    muHvar = muHvar,
    uHvar = uHvar,
    vHvar = vHvar,
    Yvar = Yvar,
    S = S,
    wHvar = wHvar,
    nXvar = nXvar,
    nmuZUvar = nmuZUvar,
    nuZUvar = nuZUvar,
    nvZVvar = nvZVvar,
    return_efficiency = FALSE
  )
  ll <- as.numeric(ans$ll)
  if (!gradient) {
    return(ll)
  }
  score <- ans$gradient
  colnames(score) <- c(
    colnames(Xvar),
    paste0("Zmu_", colnames(muHvar)),
    paste0("Zu_", colnames(uHvar)),
    paste0("Zv_", colnames(vHvar))
  )
  attr(ll, "gradient") <- score
  ll
}

# starting value for the log-likelihood ----------
# starting values for the lognormal-normal distribution
# Uses centered second through fourth residual moments to solve one scalar
# equation for the log variance, followed by closed-form log location and noise
# variance.
# The coefficient invariant removes location and noise variance, but its
# fourth-power denominator loses the third-moment sign.
# Therefore -S*m3 must be checked separately, together with positive excess
# kurtosis and positive recovered noise variance.
# Finite brackets and floors are initialization policies.
# Adjusted and fallback values are distinguished by the returned 'mom' status.
cstlognorm <- function(
  olsObj,
  epsiRes,
  S,
  nmuZUvar,
  nuZUvar,
  uHvar,
  muHvar,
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
  ## unit-location central moments, as functions of s = sigma_u^2 alone
  .lc <- function(s) {
    a <- expm1(s)
    c(
      c2 = a,
      c3 = a^2 * (a + 3),
      c4 = a^2 * (a^4 + 6 * a^3 + 15 * a^2 + 16 * a + 3),
      K4 = a^3 * (a^3 + 6 * a^2 + 15 * a + 16)
    )
  }
  .g_log <- function(s) {
    cc <- .lc(s)
    Kk <- cc[["K4"]]
    c3 <- cc[["c3"]]
    if (!is.finite(Kk) || !is.finite(c3) || Kk <= 0 || c3 <= 0) {
      return(NA_real_)
    }
    3 * log(Kk) - 4 * log(c3)
  }
  S_FLOOR <- 1e-6 # g ~ 50.6 s here: covers any sane sigma_u
  S_CEIL <- 25 # e^(6s) = 1e65;
  # sigma_u = 5 is already extreme
  num <- m4 - 3 * m2^2
  ok <- is.finite(num) &&
    num > 0 &&
    is.finite(m3) &&
    abs(m3) > 1e-8 * m2^(3 / 2) &&
    (S * m3) < 0
  s_hat <- NA_real_
  if (ok) {
    target <- 3 * log(num) - 4 * log(abs(m3))
    g_lo <- .g_log(S_FLOOR)
    g_hi <- .g_log(S_CEIL)
    if (!anyNA(c(g_lo, g_hi))) {
      if (target <= g_lo) {
        s_hat <- S_FLOOR
      } else if (target >= g_hi) {
        s_hat <- S_CEIL
      } else {
        lo <- S_FLOOR
        hi <- S_CEIL
        for (it in seq_len(200L)) {
          mid <- 0.5 * (lo + hi)
          gm <- .g_log(mid)
          if (is.na(gm)) {
            break
          }
          if (gm < target) lo <- mid else hi <- mid
        }
        s_hat <- 0.5 * (lo + hi)
      }
    }
  }
  mu_hat <- NA_real_
  su2 <- NA_real_
  varu <- NA_real_
  if (is.finite(s_hat)) {
    cc <- .lc(s_hat)
    Kk <- cc[["K4"]]
    if (is.finite(Kk) && Kk > 0) {
      t_hat <- sqrt(num / Kk)
      if (is.finite(t_hat) && t_hat > 0) {
        mu_hat <- 0.5 * (log(t_hat) - s_hat)
        su2 <- s_hat
        varu <- t_hat * cc[["c2"]]
      }
    }
  }
  mom_ok <- is.finite(mu_hat) && is.finite(su2) && is.finite(varu)
  mom_reason <- if (mom_ok) {
    NULL
  } else if (!is.finite(num) || num <= 0) {
    "m4 - 3 m2^2 is not positive"
  } else if (!is.finite(s_hat)) {
    "the shape solve for sigma^2 returned no usable root"
  } else {
    paste0(
      "the residual skewness is inconsistent with S = ",
      S,
      "; the lognormal has kappa_3(u) > 0 for every sigma"
    )
  }
  if (!mom_ok) {
    ## wrong-skew residuals, or m4 <= 3 m2^2: no lognormal reproduces the
    ## three moments.
    ## Install a modest valid shape and let ML move.
    su2 <- 0.25
    varu <- 0.5 * m2
    mu_hat <- 0.5 * (log(varu / expm1(su2)) - su2)
  }
  sv2 <- m2 - varu
  if (!is.finite(sv2) || sv2 <= 0) {
    sv2 <- 0.05 * m2
    varu <- m2 - sv2
    mu_hat <- 0.5 * (log(varu / expm1(su2)) - su2)
  }
  ## heteroskedasticity and location blocks e^2 ~ sigma_v^2 + Var(U), so each
  ## scale proxy subtracts the other component.
  ## log sigma_u,i^2 is not identified from a single squared residual -- the
  ## lognormal's spread depends on mu and s jointly -- so the scale proxy is the
  ## Var(U) proxy divided by the unit-location variance at the fitted point,
  ## which is what makes its intercept reproduce log(su2) when uHvar has no
  ## covariates.
  floor_v <- max(.Machine$double.xmin, 1e-8 * m2)
  t_hat <- exp(2 * mu_hat + su2)
  if (nuZUvar == 1L) {
    delta <- log(su2)
  } else {
    dep_u <- log(pmax(abs(e^2 - sv2), floor_v)) -
      log(t_hat * expm1(su2)) +
      log(su2)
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
  if (nmuZUvar == 1L) {
    omega <- mu_hat
  } else {
    ## Use log(abs(epsiRes)) as an initialization proxy for the location slopes.
    ## Reset the intercept so the fitted mean location equals the moment
    ## estimate mu_hat.
    ## This is a starting-value heuristic, not a reduced-form location
    ## estimator.
    dep_mu <- log(pmax(abs(e), sqrt(floor_v)))
    fit_mu <- stats::lm.fit(x = muHvar, y = dep_mu)
    omega <- fit_mu$coefficients
    if (anyNA(omega)) {
      stop(
        "At least one of the OLS coefficients of 'muhet' is NA: ",
        paste(colnames(muHvar)[is.na(omega)], collapse = ", "),
        paste0(
          ". ",
          "Check for perfect multicollinearity."
        ),
        call. = FALSE
      )
    }
    omega[1L] <- omega[1L] + (mu_hat - mean(drop(muHvar %*% omega)))
  }
  names(omega) <- paste0("Zmu_", colnames(muHvar))
  ## Correct the OLS frontier intercept by S*E[U], using E[U] = exp(mu + s/2).
  beta <- if (!is.null(names(olsObj)) && names(olsObj)[1L] == "(Intercept)") {
    c(olsObj[1L] + S * exp(mu_hat + su2 / 2), olsObj[-1L])
  } else {
    olsObj
  }
  theory <- c(
    sv2 + varu,
    -S * t_hat^1.5 * .lc(su2)[["c3"]],
    3 * sv2^2 + 6 * sv2 * varu + t_hat^2 * .lc(su2)[["c4"]]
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
    c(beta, omega, delta, phi),
    family = "lognormal",
    exact = mom_ok,
    reason = mom_reason,
    detail = list(
      mu = mu_hat,
      sigma2 = su2,
      varu = varu,
      sigma_v2 = sv2,
      m2 = m2,
      m3 = m3,
      m4 = m4
    )
  )
}

# the integration rule a fitted lognormal object carries
# Returns the same `rule` list .lognormal_quad_like wants, so the efficiencies
# and the likelihood are guaranteed to use one posterior.
.lognormal_rule <- function(object) {
  rule <- tolower(object$intRuleUsed)
  if (rule == "gh") {
    return(.sfa_normalise_gh(
      .sfa_fitted_gaussian_rule(object, "gh"),
      convention = "physicists"
    ))
  }
  if (rule == "de") {
    r <- .sfa_fitted_de_rule(object)
    return(list(
      type = "de",
      log_x = r$log_x,
      log_base_weight = r$log_base_weight
    ))
  }
  stop(
    sprintf("No quadrature rule is available for '%s'.", rule),
    call. = FALSE
  )
}

# Conditional efficiencies estimation ----------
# Common quantities for Lognormal-Normal efficiency calculations
.lognormal_eff_setup <- function(object) {
  beta <- object$mlParam[
    seq_len(object$nXvar)
  ]
  omega <- object$mlParam[
    object$nXvar +
      seq_len(object$nmuZUvar)
  ]
  delta <- object$mlParam[
    object$nXvar +
      object$nmuZUvar +
      seq_len(object$nuZUvar)
  ]
  phi <- object$mlParam[
    object$nXvar +
      object$nmuZUvar +
      object$nuZUvar +
      seq_len(object$nvZVvar)
  ]
  Xvar <- model.matrix(
    object$formula,
    data = object$dataTable,
    rhs = 1
  )
  muHvar <- model.matrix(
    object$formula,
    data = object$dataTable,
    rhs = 2
  )
  uHvar <- model.matrix(
    object$formula,
    data = object$dataTable,
    rhs = 3
  )
  vHvar <- model.matrix(
    object$formula,
    data = object$dataTable,
    rhs = 4
  )
  Yvar <- model.response(
    model.frame(
      object$formula,
      data = object$dataTable
    )
  )
  mu <- drop(
    muHvar %*% omega
  )
  Wu <- drop(
    uHvar %*% delta
  )
  Wv <- drop(
    vHvar %*% phi
  )
  epsilon <- drop(
    Yvar -
      Xvar %*% beta
  )
  sigma_u <- exp(
    Wu / 2
  )
  sigma_v <- exp(
    Wv / 2
  )
  list(
    beta = beta,
    omega = omega,
    delta = delta,
    phi = phi,
    Xvar = Xvar,
    muHvar = muHvar,
    uHvar = uHvar,
    vHvar = vHvar,
    Yvar = Yvar,
    mu = mu,
    Wu = Wu,
    Wv = Wv,
    epsilon = epsilon,
    sigma_u = sigma_u,
    sigma_v = sigma_v
  )
}

# shared quadrature efficiencies for the lognormal-normal distribution
# One posterior, built from the same rule the likelihood used, so u, teBC and
# teBC_reciprocal are all consistent with the reported log-likelihood.
# E[u | eps] is the posterior mean of the node image on the u scale.
# On the GH route that is exp(mu) exp(L);
# on the DE route it is u_q itself.
# The node image held by the core is u/sigma_v on both routes (see the cap
# comment in .lognormal_quad_like), so sigma_v is multiplied back in once, on
# the finished ratio, never node by node.
.lognormal_eff_quad <- function(object, rule) {
  s <- .sfacross_eff_setup(object, has_mu = TRUE)
  S <- object$S
  N <- length(s$epsilon)
  sigma_u <- s$sigma_u
  sigma_v <- s$sigma_v
  inv_sigma_v <- 1 / sigma_v
  eps_sv <- s$epsilon * inv_sigma_v
  CAP <- 300
  if (identical(rule$type, "gh")) {
    L <- sqrt(2) * outer(sigma_u, rule$x)
    node_g <- exp(pmin(s$mu + L - s$Wv / 2, CAP))
    log_node_w <- rule$logw - 0.5 * log(pi)
  } else {
    log_u <- rule$log_x
    node_g <- exp(pmin(outer(-s$Wv / 2, log_u, "+"), CAP))
    z <- (matrix(log_u, nrow = N, ncol = length(log_u), byrow = TRUE) - s$mu) /
      sigma_u
    log_node_w <- sweep(-0.5 * z * z, 2L, rule$log_base_weight, "+") -
      s$Wu / 2 -
      .HALF_LOG2PI
  }
  core <- .sfa_quad_core(node_g, log_node_w, rep(S, N), eps_sv)
  ## u/sigma_v is what the nodes carry, so one multiplication by sigma_v
  u <- sigma_v * core$pmean_mat(node_g)
  u[core$bad_row] <- NA_real_
  m <- .lognormal_cond_mode(
    mu = s$mu,
    sigma_u = sigma_u,
    sigma_v = sigma_v,
    epsilon = s$epsilon,
    S = S
  )
  if (isTRUE(object$logDepVar)) {
    ## exp(-u) is bounded by 1, so it is averaged directly;
    ## exp(+u) is not, so it goes through the core's own row maximum.
    u_mat <- sigma_v * node_g
    teBC <- core$pmean_mat(exp(-u_mat))
    teBC_reciprocal <- core$pmean_mat_log(u_mat)
    teBC[core$bad_row] <- NA_real_
    teBC_reciprocal[core$bad_row] <- NA_real_
    .lognormal_eff_result(
      object = object,
      setup = list(Xvar = s$mm$Xvar, beta = s$beta),
      u = u,
      m = m,
      teBC = teBC,
      teBC_reciprocal = teBC_reciprocal
    )
  } else {
    .lognormal_eff_result(
      object = object,
      setup = list(Xvar = s$mm$Xvar, beta = s$beta),
      u = u,
      m = m
    )
  }
}

# Conditional mode of Lognormal-Normal inefficiency
.lognormal_cond_mode <- function(
  mu,
  sigma_u,
  sigma_v,
  epsilon,
  S,
  grid_n = 401L
) {
  n <- length(mu)
  su <- rep_len(sigma_u, n)
  sv <- rep_len(sigma_v, n)
  ans <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    if (
      any(!is.finite(c(mu[i], su[i], sv[i], epsilon[i]))) ||
        su[i] <= 0 ||
        sv[i] <= 0
    ) {
      next
    }
    s2 <- su[i]^2
    q <- S * epsilon[i] / sv[i]
    center <- mu[i] - log(sv[i])
    if (!is.finite(s2) || s2 <= 0 || !is.finite(q)) {
      next
    }
    score <- function(w) {
      if (w > 710) {
        return(-.Machine$double.xmax)
      }
      v <- exp(w)
      value <- -1 - (w - center) / s2 - v * (q + v)
      if (is.nan(value)) {
        return(-.Machine$double.xmax)
      }
      max(-.Machine$double.xmax, min(.Machine$double.xmax, value))
    }
    span <- max(8, 8 * su[i], 2 * s2)
    lo <- min(center - span, -8)
    hi <- max(center + span, log1p(abs(q)) + 4, 8)
    for (j in 1:40) {
      if (score(lo) > 0) {
        break
      }
      lo <- lo - span
      span <- span * 2
    }
    for (j in 1:40) {
      if (score(hi) < 0) {
        break
      }
      hi <- hi + span
      span <- span * 2
    }
    if (!is.finite(lo) || !is.finite(hi) || score(lo) <= 0 || score(hi) >= 0) {
      next
    }
    cut <- numeric()
    if (q < 0 && (-q) * su[i] > sqrt(8)) {
      disc <- (-q) * sqrt(1 - 8 / ((-q) * su[i])^2)
      small <- (2 / s2) / ((-q) + disc)
      large <- .25 * (-q) + .25 * disc
      cut <- log(c(small, large))
      cut <- cut[is.finite(cut) & cut > lo & cut < hi]
    }
    points <- sort(unique(c(lo, cut, hi)))
    roots <- numeric()
    for (j in seq_len(length(points) - 1L)) {
      a <- points[j]
      b <- points[j + 1L]
      fa <- score(a)
      fb <- score(b)
      if (fa == 0) {
        roots <- c(roots, a)
      }
      if (fb == 0) {
        roots <- c(roots, b)
      }
      if (sign(fa) != sign(fb)) {
        roots <- c(
          roots,
          uniroot(
            score,
            c(a, b),
            tol = .Machine$double.eps^.75,
            maxiter = 1000
          )$root
        )
      }
    }
    if (!length(roots)) {
      next
    }
    density <- function(w) {
      v <- exp(w)
      -w - .5 * ((w - center) / su[i])^2 - .5 * (q + v)^2
    }
    best <- roots[which.max(vapply(roots, density, 0))]
    ans[i] <- exp(log(sv[i]) + best)
  }
  ans
}

# Format Lognormal-Normal efficiency results
.lognormal_eff_result <- function(
  object,
  setup,
  u,
  m,
  teBC = NULL,
  teBC_reciprocal = NULL
) {
  if (isTRUE(object$logDepVar)) {
    return(
      data.frame(
        u = u,
        m = m,
        teJLMS = exp(-u),
        teBC = teBC,
        teBC_reciprocal = teBC_reciprocal,
        teMO = exp(-m),
        check.names = FALSE
      )
    )
  }
  predY <- drop(
    setup$Xvar %*%
      setup$beta
  )
  if (any(predY <= 0)) {
    warning(
      paste(
        "Some predicted response values are negative. ",
        "Normalized inefficiency is undefined for these observations; ",
        "returning NaN.",
        sep = "\n"
      ),
      call. = FALSE
    )
    predY[
      predY <= 0
    ] <- NaN
  }
  if (object$S == 1) {
    teU <-
      (predY - u) /
      predY
    teMO <-
      (predY - m) /
      predY
  } else {
    teU <-
      predY /
      (predY + u)
    teMO <-
      predY /
      (predY + m)
  }
  data.frame(
    u = u,
    m = m,
    teU = teU,
    teMO = teMO,
    check.names = FALSE
  )
}

# Lognormal-normal simulated likelihood ----------
# Call clognormlikeSL_stream_cpp through the shared SL interface.
clognormeffSL <- function(object, level) {
  mm <- .sfacross_model_matrices(object, has_mu = TRUE)
  ctl <- .sfa_fitted_sl_control(object)
  N <- length(mm$Yvar)
  ans <- .sfa_sl_stream_call(
    "clognormlikeSL_stream_cpp",
    ctl,
    parm = object$mlParam,
    Xvar = mm$Xvar,
    muHvar = mm$muHvar,
    uHvar = mm$uHvar,
    vHvar = mm$vHvar,
    Yvar = mm$Yvar,
    S = object$S,
    wHvar = rep.int(1, N),
    nXvar = object$nXvar,
    nmuZUvar = object$nmuZUvar,
    nuZUvar = object$nuZUvar,
    nvZVvar = object$nvZVvar,
    return_efficiency = TRUE
  )
  .lognormal_eff_result(
    object = object,
    setup = list(
      Xvar = mm$Xvar,
      beta = object$mlParam[seq_len(object$nXvar)]
    ),
    u = as.numeric(ans$u),
    m = as.numeric(ans$m),
    teBC = if (isTRUE(object$logDepVar)) as.numeric(ans$teBC) else NULL,
    teBC_reciprocal = if (isTRUE(object$logDepVar)) {
      as.numeric(ans$teBC_reciprocal)
    } else {
      NULL
    }
  )
}

# Conditional efficiency measures for Lognormal-Normal
clognormeff <- function(object, level) {
  rule <- tolower(object$intRuleUsed)
  if (rule %in% c("gh", "de")) {
    return(.lognormal_eff_quad(object, .lognormal_rule(object)))
  }
  if (rule == "sl") {
    return(clognormeffSL(object = object, level = level))
  }
  stop(
    sprintf("Unknown lognormal integration rule '%s'.", object$intRuleUsed),
    call. = FALSE
  )
}

# Marginal effects on inefficiencies ----------
# marginal impact on E[u] for the lognormal-normal distribution
# E[U] = exp(mu + s/2) with s = exp(Wu), so
#   d E[U]/d mu = E[U]        and   d E[U]/d Wu = E[U] s / 2.
# Both were already right;
cmarglognorm_Eu <- function(object) {
  omega <- object$mlParam[object$nXvar + seq_len(object$nmuZUvar)]
  delta <- object$mlParam[
    object$nXvar + object$nmuZUvar + seq_len(object$nuZUvar)
  ]
  mm <- .sfacross_model_matrices(object, has_mu = TRUE)
  muHvar <- mm$muHvar
  uHvar <- mm$uHvar
  mu <- drop(muHvar %*% omega)
  Wu <- drop(uHvar %*% delta)
  Eu <- exp(mu + exp(Wu) / 2)
  parts <- list(
    .marg_block(
      omega[colnames(muHvar) != "(Intercept)"],
      Eu,
      colnames(muHvar)[colnames(muHvar) != "(Intercept)"]
    ),
    .marg_block(
      delta[colnames(uHvar) != "(Intercept)"],
      Eu * exp(Wu) / 2,
      colnames(uHvar)[colnames(uHvar) != "(Intercept)"]
    )
  )
  .marg_df(.sum_by_variable(parts), "Eu_")
}

# marginal impact on Var[u] for the lognormal-normal distribution
# Var[U] = (e^s - 1) e^(2 mu + s) with s = exp(Wu).
# Then
#   d Var/d mu = 2 Var
#   d Var/d s  = e^(2 mu + s) (2 e^s - 1)
#   d Var/d Wu = s e^(2 mu + s) (2 e^s - 1)        since ds/dWu = s
# Multiply these partial derivatives by the corresponding covariate coefficients
# and aggregate effects when a covariate enters both blocks.
cmarglognorm_Vu <- function(object) {
  omega <- object$mlParam[object$nXvar + seq_len(object$nmuZUvar)]
  delta <- object$mlParam[
    object$nXvar + object$nmuZUvar + seq_len(object$nuZUvar)
  ]
  mm <- .sfacross_model_matrices(object, has_mu = TRUE)
  muHvar <- mm$muHvar
  uHvar <- mm$uHvar
  mu <- drop(muHvar %*% omega)
  Wu <- drop(uHvar %*% delta)
  s <- exp(Wu)
  base <- exp(2 * mu + s)
  Vu <- expm1(s) * base
  parts <- list(
    .marg_block(
      omega[colnames(muHvar) != "(Intercept)"],
      2 * Vu,
      colnames(muHvar)[colnames(muHvar) != "(Intercept)"]
    ),
    .marg_block(
      delta[colnames(uHvar) != "(Intercept)"],
      s * base * (2 * exp(s) - 1),
      colnames(uHvar)[colnames(uHvar) != "(Intercept)"]
    )
  )
  .marg_df(.sum_by_variable(parts), "Vu_")
}

# marginal impact on E[exp(-u)] for the lognormal-normal distribution
# Differentiate the prior Laplace transform using the stored Hermite rule.
# If no GH rule was stored, use the existing 160-node fallback.
# The shared converter supplies physicists' nodes and weights.
# With u = exp(mu + sigma_u q), q ~ N(0, 1),
#   d E[e^-U]/d mu = -E[u e^-u]
#   d E[e^-U]/d Wu = -E[u e^-u (log u - mu)] / 2
# both of which are bounded integrands (u e^-u <= 1/e), so no rescaling is
# needed.
cmarglognorm_Eexpu <- function(object, gH = NULL) {
  omega <- object$mlParam[object$nXvar + seq_len(object$nmuZUvar)]
  delta <- object$mlParam[
    object$nXvar + object$nmuZUvar + seq_len(object$nuZUvar)
  ]
  mm <- .sfacross_model_matrices(object, has_mu = TRUE)
  muHvar <- mm$muHvar
  uHvar <- mm$uHvar
  mu <- drop(muHvar %*% omega)
  sigma_u <- exp(drop(uHvar %*% delta) / 2)
  if (is.null(gH)) {
    gH <- .sfa_fitted_gaussian_rule(object, "gh", required = FALSE)
  }
  if (is.null(gH)) {
    gH <- gauss_hermite(160L)
  }
  rule <- .sfa_normalise_gh(gH, convention = "physicists")
  x <- rule$x
  w <- exp(rule$logw)
  L <- sqrt(2) * outer(sigma_u, x) # log u - mu
  log_u <- pmin(mu + L, 300)
  u <- exp(log_u)
  ue <- u * exp(-u) # bounded by 1/e
  dEdmu <- -drop(ue %*% w) / sqrt(pi)
  dEdWu <- -0.5 * drop((ue * L) %*% w) / sqrt(pi)
  parts <- list(
    .marg_block(
      omega[colnames(muHvar) != "(Intercept)"],
      dEdmu,
      colnames(muHvar)[colnames(muHvar) != "(Intercept)"]
    ),
    .marg_block(
      delta[colnames(uHvar) != "(Intercept)"],
      dEdWu,
      colnames(uHvar)[colnames(uHvar) != "(Intercept)"]
    )
  )
  .marg_df(.sum_by_variable(parts), "Eexpu_")
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for the lognormal-normal
# distribution
# Target 4 is the mu block, which .marg_ad_state and .marg_ad_grad already
# support -- they take rhs_mu and ship nmuZUvar and mu_fixed -- so nothing in
# the shared layer needs adding for it.
cmarglognorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_X = 1L, rhs_mu = 2L, rhs_u = 3L, rhs_v = 4L)
  model <- .ucond_partial_model(object, "sfacrossLognormal")
  extra <- .rule_extra(object, "lognormal")
  parts <- list()
  if (object$nmuZUvar > 1L) {
    g <- .marg_ad_grad(
      object,
      model,
      st,
      target = 4L,
      paraVal = st$muHvar,
      extra = extra
    )
    parts <- c(parts, list(.drop_intercept(g)))
  }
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
# lognormal-normal distribution
cpartlognorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_X = 1L, rhs_mu = 2L, rhs_u = 3L, rhs_v = 4L)
  model <- .ucond_partial_model(object, "sfacrossLognormal")
  extra <- .rule_extra(object, "lognormal")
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
