################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: generalized beta of the second kind - normal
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
# f_U(u) = a*w^(a*p - 1)/[sigma_u*B(p, q)*(1 + w^a)^(p + q)].
# Here B is the beta function and sigma_u, a, p and q are positive.
# sigma_u is a scale parameter, rather than the standard deviation of U.

# Moments and special cases
# For raw moment M_r = E[U^r],
# M_r = sigma_u^r*B(p + r/a, q - r/a)/B(p, q), iff -a*p < r < a*q.
# The mean M_1 exists only when a*q > 1.
# The variance M_2 - M_1^2 exists only when a*q > 2.
# Gaussian outcome conditioning gives finite nonnegative posterior moments.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_a, log_p, log_q.
# a = exp(log_a), p = exp(log_p), q = exp(log_q).
# Shape parameters are common across observations.

# Numerical representation
# T = (U/sigma_u)^a/[1 + (U/sigma_u)^a] follows Beta(p, q).
# The node image is U/sigma_u = exp(logit(T)/a).
# For the Jacobi weight (1 - x)^alpha_J*(1 + x)^beta_J,
# alpha_J = q - 1 and beta_J = p - 1.
# The rule checks the latent Beta mean to detect reversed shape ordering.
#-------------------------------------------------------------------------------

# Shape + node helpers ----------
# raw moments of W = exp(logit(T)/a), T ~ Beta(p, q)
# E[W^r] = B(p + r/a, q - r/a)/B(p, q), finite iff -ap < r < aq.
# Returns NA for an r outside that range rather than a NaN.
.gb2_raw_moment <- function(r, a, p, q) {
  ok <- is.finite(a) &
    is.finite(p) &
    is.finite(q) &
    a > 0 &
    p > 0 &
    q > 0 &
    (r / a) < q &
    (-r / a) < p
  out <- rep(NA_real_, length(r))
  if (!length(r)) {
    return(out)
  }
  i <- which(ok & is.finite(r))
  if (length(i)) {
    out[i] <- exp(
      lbeta(p + r[i] / a, q - r[i] / a) - lbeta(p, q)
    )
  }
  out
}

# the first four cumulants of W = exp(logit(T)/a)
# The reason every family's moment system in this package collapses is
# cumulant additivity: epsilon = v - S u with v normal and independent gives
# kappa_2(eps) = sigma_v^2 + kappa_2(u) and kappa_r(eps) = (-S)^r kappa_r(u)
# for r >= 3, so sigma_v^2 sits in kappa_2 alone.
# (What other functions in
# this package write as m4 - 3 m2^2 IS kappa_4.)
.gb2_cumulants <- function(a, p, q, order = 3L) {
  m <- .gb2_raw_moment(seq_len(order), a, p, q)
  if (anyNA(m)) {
    return(rep(NA_real_, order))
  }
  k <- rep(NA_real_, order)
  k[1L] <- m[1L]
  if (order >= 2L) {
    k[2L] <- m[2L] - m[1L]^2
  }
  if (order >= 3L) {
    k[3L] <- m[3L] - 3 * m[2L] * m[1L] + 2 * m[1L]^3
  }
  if (order >= 4L) {
    k[4L] <- m[4L] -
      4 * m[3L] * m[1L] -
      3 * m[2L]^2 +
      12 * m[2L] * m[1L]^2 -
      6 * m[1L]^4
  }
  k
}

# guard against a transposed Gauss-Jacobi rule
# Checks the bounded latent moment E[T]=p/(p+q), which GJ integrates
# exactly in exact arithmetic.
# This does not require E[U] to exist and does not confuse tail-integration
# error with transposed shapes.
.gb2_check_orientation <- function(a, p, q, nGJ, tol = 0.05) {
  gj <- gauss_jacobi_rule(
    n = as.integer(nGJ),
    alpha = q - 1,
    beta = p - 1,
    normalized = TRUE,
    return_log = TRUE
  )
  weights <- exp(gj$logw)
  observed <- sum(weights * (gj$x + 1) / 2)
  expected <- p / (p + q)
  if (!is.finite(observed) || abs(observed - expected) > min(tol, 1e-10)) {
    stop(
      "The Jacobi rule does not reproduce its latent Beta mean",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# GB2 nodes and weights
.gb2_nodes <- function(object, rule) {
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  p <- exp(object$mlParam[off + 2L])
  q <- exp(object$mlParam[off + 3L])
  if (identical(rule$type, "gj")) {
    gj <- gauss_jacobi_rule(
      n = as.integer(rule$nGJ),
      alpha = q - 1, # transposed, as everywhere in this file
      beta = p - 1,
      normalized = TRUE,
      return_log = TRUE
    )
    x <- as.numeric(gj$x)
    L <- log1p(x) - log1p(-x)
    log_node_w <- if (!is.null(gj$logw)) {
      as.numeric(gj$logw)
    } else {
      log(as.numeric(gj$w))
    }
  } else {
    L <- rule$logt - rule$log1mt
    log_node_w <- rule$logw +
      (p - 1) * rule$logt +
      (q - 1) * rule$log1mt -
      lbeta(p, q)
    ## Check the Beta-weighted DE mass.
    ## Small p or q concentrates probability near an endpoint, beyond the range
    ## of representable nodes.
    ## Refining the mesh alone may not recover this mass.
    ## The normalized GJ weights already sum to one.
    beta_mass <- sum(exp(log_node_w[is.finite(log_node_w)]))
    if (!is.finite(beta_mass) || abs(beta_mass - 1) > 1e-6) {
      stop(
        sprintf(
          paste0(
            "The tanh-sinh rule integrates the Beta(%.6g, %.6g) density to ",
            "%.10g rather than 1, so every GB2 quadrature built from it ",
            paste0(
              "would be scaled by that factor. ",
              "Refit with intRule = 'gj' or "
            ),
            "'sl'."
          ),
          p,
          q,
          beta_mass
        ),
        call. = FALSE
      )
    }
  }
  list(node_g = .sfa_node_image(L / a), log_node_w = log_node_w)
}

# Shared quadrature likelihood ----------
# shared quadrature likelihood for the GB2-normal distribution the (image, log
# weight) pair a fitted GB2 object implies
.gb2_quad_like <- function(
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
  if (any(!is.finite(parm)) || K != nXvar + nuZUvar + nvZVvar + 3L) {
    return(.sfa_invalid(N, K))
  }
  log_a <- parm[K - 2L]
  log_p <- parm[K - 1L]
  log_q <- parm[K]
  if (
    any(c(log_a, log_p, log_q) <= log_shape_bounds[1L]) ||
      any(c(log_a, log_p, log_q) >= log_shape_bounds[2L])
  ) {
    return(.sfa_invalid(N, K))
  }
  a <- exp(log_a)
  p <- exp(log_p)
  q <- exp(log_q)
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
    ## T = (u/sigma_u)^a / [1 + (u/sigma_u)^a] ~ Beta(p, q), so p is shape1 --
    ## the same argument order sfa_gb2_gj_rule() uses on the TMB side.
    ## The alpha/beta transposition lives in .gj_deriv_rule and nowhere else,
    ## which is what .gb2_check_orientation() below is guarding.
    gj <- .gj_deriv_rule(rule$nGJ, shape1 = p, shape2 = q)
    if (is.null(gj)) {
      return(.sfa_invalid(N, K))
    }
    x <- gj$x
    L <- log1p(x) - log1p(-x)
    node_g <- .sfa_node_image(L / a)
    log_node_w <- gj$log_prob
    dL_dx <- 2 / ((1 - x) * (1 + x))
    dL_dp <- gj$dx_dshape1 * dL_dx
    dL_dq <- gj$dx_dshape2 * dL_dx
    dlp_dp <- gj$dlogprob_dshape1
    dlp_dq <- gj$dlogprob_dshape2
    if (any(!is.finite(node_g)) || !.sfa_logw_ok(log_node_w)) {
      return(.sfa_invalid(N, K))
    }
  } else {
    L <- rule$logt - rule$log1mt
    node_g <- .sfa_node_image(L / a)
    log_node_w <- rule$logw +
      (p - 1) * rule$logt +
      (q - 1) * rule$log1mt -
      lbeta(p, q)
    if (!.sfa_logw_ok(log_node_w) || any(!is.finite(node_g))) {
      return(.sfa_invalid(N, K))
    }
    ## see .gb2_nodes for why the unit check in .de01_rule does not cover this.
    ## Returning .sfa_invalid rather than stopping, because this runs inside the
    ## objective: the optimizer should see a wall, not an error.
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
  ## log a: the same formula on both routes
  A <- core$A
  per_a <- sweep(A * su_sv, 2L, node_g * L, "*")
  score_log_a <- core$pmean_mat(per_a) / a
  if (identical(rule$type, "gj")) {
    AsuG <- sweep(A * su_sv, 2L, node_g, "*")
    per_p <- sweep(AsuG, 2L, -dL_dp / a, "*")
    per_p <- sweep(per_p, 2L, dlp_dp, "+")
    per_q <- sweep(AsuG, 2L, -dL_dq / a, "*")
    per_q <- sweep(per_q, 2L, dlp_dq, "+")
    score_log_p <- p * core$pmean_mat(per_p)
    score_log_q <- q * core$pmean_mat(per_q)
  } else {
    score_log_p <- p *
      (-digamma(p) + digamma(p + q) + core$pmean(rule$logt))
    score_log_q <- q *
      (-digamma(q) + digamma(p + q) + core$pmean(rule$log1mt))
  }
  bad <- core$bad_row |
    !is.finite(sc$beta) |
    !is.finite(sc$Wu) |
    !is.finite(sc$Wv) |
    !is.finite(score_log_a) |
    !is.finite(score_log_p) |
    !is.finite(score_log_q)
  if (all(bad)) {
    return(.sfa_invalid(N, K))
  }
  score <- cbind(
    Xvar * sc$beta,
    uHvar * sc$Wu,
    vHvar * sc$Wv,
    log_a = score_log_a,
    log_p = score_log_p,
    log_q = score_log_q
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
# log-likelihood for the GB2-normal distribution (Gauss-Jacobi)
cgb2normlikeGJ <- function(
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
  .gb2_quad_like(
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

# log-likelihood for the GB2-normal distribution (tanh-sinh)
cgb2normlikeDE <- function(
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
  .gb2_quad_like(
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

# log-likelihood for the GB2-normal distribution (SL)
cgb2normlikeSL <- function(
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
    "cgb2normlikeSL_stream_cpp",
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
    "log_p",
    "log_q"
  )
  attr(ll, "gradient") <- score
  ll
}

# starting value for the log-likelihood ----------
# Starting values for the gb2-normal model
# Pins all three shapes for initialization, then uses the second and third
# sample cumulants for the scales.
# A sign failure concerns this pinned subfamily;
# the unrestricted GB2 can have either third-moment sign.
cstgb2norm <- function(
  olsObj,
  epsiRes,
  S,
  nuZUvar,
  uHvar,
  nvZVvar,
  vHvar,
  # Fixed positive-skew starting subfamily;
  # the likelihood keeps all shapes free.
  a_start = 6,
  p_start = 1.5,
  q_start = 1.5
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
  if (!is.finite(k2) || k2 <= 0) {
    stop(
      "The second cumulant of the OLS residuals must be positive.",
      call. = FALSE
    )
  }
  kw <- .gb2_cumulants(a_start, p_start, q_start, order = 3L)
  if (anyNA(kw) || kw[2L] <= 0 || kw[3L] <= 0) {
    stop(
      "The pinned GB2 start must have positive second and third cumulants.",
      call. = FALSE
    )
  }
  su2 <- NA_real_
  varu <- NA_real_
  if (is.finite(k3) && (S * k3) < 0 && abs(k3) > 1e-8 * k2^(3 / 2)) {
    su <- (-S * k3 / kw[3L])^(1 / 3)
    if (is.finite(su) && su > 0) {
      su2 <- su^2
      varu <- su2 * kw[2L]
    }
  }
  mom_ok <- is.finite(su2) && is.finite(varu) && varu < k2
  mom_reason <- if (mom_ok) {
    NULL
  } else if (is.finite(varu) && varu >= k2) {
    "the implied Var(u) exhausts the residual variance, leaving no noise"
  } else if (!is.finite(k3) || abs(k3) <= 1e-8 * k2^(3 / 2)) {
    "the residuals are almost exactly symmetric, so sigma_u cannot be determined from these moments"
  } else {
    paste0(
      "the third-moment sign is incompatible with the pinned starting subfamily for S = ",
      S
    )
  }
  if (!mom_ok) {
    varu <- 0.5 * k2
    su2 <- varu / kw[2L]
  }
  sv2 <- k2 - varu
  if (!is.finite(sv2) || sv2 <= 0) {
    sv2 <- 0.05 * k2
    varu <- k2 - sv2
    su2 <- varu / kw[2L]
  }
  floor_v <- max(.Machine$double.xmin, 1e-8 * k2)
  if (nuZUvar == 1L) {
    delta <- log(su2)
  } else {
    dep_u <- log(pmax(abs(e^2 - sv2), floor_v)) - log(kw[2L])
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
  Eu <- sqrt(su2) * kw[1L]
  beta <- if (!is.null(names(olsObj)) && names(olsObj)[1L] == "(Intercept)") {
    c(olsObj[1L] + S * Eu, olsObj[-1L])
  } else {
    olsObj
  }
  # Verify final parameters, including any variance or shape adjustments.
  target_moments <- c(k2, k3)
  returned_moments <- c(sv2 + varu, -S * su2^1.5 * kw[3L])
  moment_units <- c(k2, k2^1.5, k2^2)[seq_len(2)]
  discrepancy <- abs(returned_moments - target_moments) /
    pmax(abs(target_moments), .Machine$double.eps * moment_units)
  if (any(!is.finite(discrepancy)) || max(discrepancy) > 1e-6) {
    mom_ok <- FALSE
    if (is.null(mom_reason)) {
      mom_reason <- "Final starting parameters required moment adjustments"
    }
  }
  .sfa_mom_attach(
    c(
      beta,
      delta,
      phi,
      log_a = log(a_start),
      log_p = log(p_start),
      log_q = log(q_start)
    ),
    family = "GB2",
    exact = mom_ok,
    reason = mom_reason,
    detail = list(
      a = a_start,
      p = p_start,
      q = q_start,
      ## Three usable cumulants minus sigma_u and sigma_v^2 leave one
      ## identifiable shape, and the GB2 has three.
      ## Freeing them matches the cumulants at a shape whose implied E[u] is out
      ## by a factor of five -- see the head of this file.
      shapes_pinned = TRUE,
      sigma_u2 = su2,
      sigma_v2 = sv2,
      varu = varu,
      k2 = k2,
      k3 = k3
    )
  )
}

# Conditional mode of GB2-normal inefficiency ----------
# The Gaussian likelihood can make the posterior nonconcave on the log-u scale.
# Scan the stationarity function for sign changes, refine the resulting
# brackets, and compare posterior log densities.
# The search targets the density of U evaluated on a log-u grid, so no
# change-of-variable Jacobian is added.
# A finite scan is a numerical search, not a proof of global unimodality.
.gb2_cond_mode <- function(
  epsilon,
  sigma_u,
  sigma_v,
  S,
  a,
  p,
  q,
  z_lo = -30,
  z_hi = 20,
  n_scan = 800L
) {
  N <- length(epsilon)
  su <- rep_len(sigma_u, N)
  sv <- rep_len(sigma_v, N)
  out <- rep(NA_real_, N)
  if (any(!is.finite(c(a, p, q))) || min(a, p, q) <= 0) {
    return(out)
  }
  for (i in seq_len(N)) {
    if (
      any(!is.finite(c(epsilon[i], su[i], sv[i]))) || min(su[i], sv[i]) <= 0
    ) {
      next
    }
    ap <- a * p
    if (ap < 1) {
      out[i] <- 0
      next
    }
    r <- su[i] / sv[i]
    v <- S * epsilon[i] / sv[i]
    centers <- c(0, -log(r))
    if (v < 0) {
      centers <- c(centers, log(-v / r))
    }
    if (ap > 1) {
      centers <- c(centers, (log(ap - 1) - log(a * q + 1)) / a)
    }
    lo <- max(-744, min(centers) + z_lo)
    hi <- min(700, max(centers) + z_hi)
    ld <- function(z) {
      (ap - 1) * z - (p + q) * .logspace_add(0, a * z) - .5 * (v + r * exp(z))^2
    }
    score <- function(z) {
      (ap - 1) - a * (p + q) * plogis(a * z) - (v + r * exp(z)) * r * exp(z)
    }
    grid <- seq(lo, hi, length.out = n_scan)
    ss <- score(grid)
    roots <- numeric()
    for (j in which(head(ss, -1) > 0 & tail(ss, -1) <= 0)) {
      l <- grid[j]
      h <- grid[j + 1L]
      for (k in 1:100) {
        mid <- (l + h) / 2
        if (score(mid) > 0) l <- mid else h <- mid
      }
      roots <- c(roots, (l + h) / 2)
    }
    if (length(roots)) {
      vals <- ld(roots)
      j <- which.max(vals)
      if (is.finite(vals[j])) out[i] <- exp(log(su[i]) + roots[j])
    }
    if (ap == 1 && (!length(roots) || -.5 * v^2 >= max(ld(roots)))) out[i] <- 0
  }
  out
}

# Conditional efficiencies estimation ----------
# shared quadrature efficiencies for the GB2-normal
.gb2_eff_quad <- function(object, rule) {
  s <- .sfacross_eff_setup(object)
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  p <- exp(object$mlParam[off + 2L])
  q <- exp(object$mlParam[off + 3L])
  S <- object$S
  su_sv <- S * s$sigma_u / s$sigma_v
  eps_sv <- s$epsilon / s$sigma_v
  nd <- .gb2_nodes(object, rule)
  core <- .sfa_quad_core(nd$node_g, nd$log_node_w, su_sv, eps_sv)
  u <- s$sigma_u * core$pmean(nd$node_g)
  u[core$bad_row] <- NA_real_
  m <- .gb2_cond_mode(
    epsilon = s$epsilon,
    sigma_u = s$sigma_u,
    sigma_v = s$sigma_v,
    S = S,
    a = a,
    p = p,
    q = q
  )
  if (isTRUE(object$logDepVar)) {
    u_mat <- outer(s$sigma_u, nd$node_g)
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

# Conditional efficiency measures for the GB2 using SL
cgb2normeffSL <- function(object, level) {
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
    "cgb2normlikeSL_stream_cpp",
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

# Conditional efficiency measures for the GB2-normal distribution
cgb2normeff <- function(object, level) {
  rule <- tolower(object$intRuleUsed)
  if (rule %in% c("gj", "de")) {
    return(.gb2_eff_quad(object, .sfa_unit_interval_rule(object)))
  }
  if (rule == "sl") {
    return(cgb2normeffSL(object = object, level = level))
  }
  stop(
    sprintf("Unknown GB2 integration rule '%s'.", object$intRuleUsed),
    call. = FALSE
  )
}

# Marginal effects on inefficiencies ----------
# NA with a reason, for a moment the fitted GB2 does not have
.gb2_moment_na <- function(object, r, what) {
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  q <- exp(object$mlParam[off + 3L])
  warning(
    sprintf(
      paste0(
        "%s does not exist for the fitted GB2: it requires a*q > %g and ",
        paste0(
          "the fit has a*q = %.4g. ",
          "The conditional quantities E(u|eps) and "
        ),
        "the efficiencies are unaffected."
      ),
      what,
      r,
      a * q
    ),
    call. = FALSE
  )
  uHvar <- .sfacross_uHvar(object)
  .marg_df(
    .marg_block(
      rep(NA_real_, max(0L, object$nuZUvar - 1L)),
      rep(NA_real_, nrow(uHvar)),
      colnames(uHvar)[-1L]
    ),
    switch(what, "E[u]" = "Eu_", "Var[u]" = "Vu_", "Eexpu_")
  )
}

# marginal impact on E[u] for the GB2-normal distribution
# E[u] = sigma_u B(p + 1/a, q - 1/a)/B(p,q), finite iff aq > 1, so
# d E[u]/d Wu = E[u]/2.
# a, p and q are scalars, not covariate blocks, so
# only uHvar contributes.
cmargb2norm_Eu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  p <- exp(object$mlParam[off + 2L])
  q <- exp(object$mlParam[off + 3L])
  m1 <- .gb2_raw_moment(1, a, p, q)
  if (!is.finite(m1)) {
    return(.gb2_moment_na(object, 1, "E[u]"))
  }
  uHvar <- .sfacross_uHvar(object)
  Eu <- exp(drop(uHvar %*% delta) / 2) * m1
  .marg_df(.marg_block(delta[-1L], 0.5 * Eu, colnames(uHvar)[-1L]), "Eu_")
}

# marginal impact on Var[u] for the GB2-normal distribution
# Var[u] = sigma_u^2 [B(p+2/a, q-2/a)/B(p,q) - (B(p+1/a, q-1/a)/B(p,q))^2],
# finite iff aq > 2, so d Var/d Wu = Var.
cmargb2norm_Vu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L])
  p <- exp(object$mlParam[off + 2L])
  q <- exp(object$mlParam[off + 3L])
  k <- .gb2_cumulants(a, p, q, order = 2L)
  if (anyNA(k)) {
    return(.gb2_moment_na(object, 2, "Var[u]"))
  }
  uHvar <- .sfacross_uHvar(object)
  Vu <- exp(drop(uHvar %*% delta)) * k[2L]
  .marg_df(.marg_block(delta[-1L], Vu, colnames(uHvar)[-1L]), "Vu_")
}

# marginal impact on E[exp(-u)] for the GB2-normal distribution
# Quadrature on the fitted rule, differentiated under the integral sign:
# E[e^-u] = sum_k w_k exp(-sigma_u g_k) gives
#   d/d Wu = -(sigma_u/2) sum_k w_k g_k exp(-sigma_u g_k)
# This one needs NO moment condition.
# exp(-u) is bounded by 1 whatever the tail index, so unlike E[u] and Var[u] it
# exists for every (a, p, q).
cmargb2norm_Eexpu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  nd <- .gb2_nodes(object, .sfa_unit_interval_rule(object))
  uHvar <- .sfacross_uHvar(object)
  sigma_u <- exp(drop(uHvar %*% delta) / 2)
  w <- exp(nd$log_node_w)
  w <- w / sum(w)
  M <- exp(-outer(sigma_u, nd$node_g))
  dEdWu <- -(sigma_u / 2) * as.numeric(sweep(M, 2L, nd$node_g, "*") %*% w)
  .marg_df(.marg_block(delta[-1L], dEdWu, colnames(uHvar)[-1L]), "Eexpu_")
}

# Marginal and partial effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for the GB2
cmargb2norm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossGB2")
  extra <- .rule_extra(object, "gb2")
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
# GB2-normal distribution
cpartgb2norm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossGB2")
  extra <- .rule_extra(object, "gb2")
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
