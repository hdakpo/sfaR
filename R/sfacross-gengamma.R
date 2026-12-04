################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: generalized gamma - normal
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
# f_U(u) = p*w^(d - 1)*exp(-w^p)/[sigma_u*Gamma(d/p)].
# Parameters satisfy sigma_u > 0, d > 0 and p > 0.
# sigma_u is a scale parameter, rather than the standard deviation of U.
# Gamma denotes the gamma function.

# Moments and special cases
# For raw moment M_r = E[U^r] and r > -d,
# M_r = sigma_u^r*Gamma((d + r)/p)/Gamma(d/p).
# E[U] = M_1 and Var(U) = M_2 - M_1^2.
# At p = 1 this is gamma with P = d and the same sigma_u.
# At d = p = k this is Weibull with shape k and the same sigma_u.
# At d = 1, p = 2 it is half-normal with scale sigma_u/sqrt(2).
# At d = p = 2 it is Rayleigh with scale sigma_u/sqrt(2).
# At d = 2*m, p = 2 it is Nakagami with scale sqrt(m)*sigma_u.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_d, log_p.
# d = exp(log_d), p = exp(log_p).
# Shape parameters are common across observations.

# Numerical representation
# The transformation T = (U/sigma_u)^p gives Gamma(d/p, rate = 1).
# GL and DE therefore use U = sigma_u*T^(1/p).
# The initializer uses the gamma subfamily, but estimation varies both shapes.
# The third central moment can be negative, so a universal residual-skewness
# sign restriction is inappropriate.
#-------------------------------------------------------------------------------

# Shape helpers ----------
# raw moments of W = T^(1/p), T ~ Gamma(a, 1)
# E[W^r] = Gamma(a + r/p)/Gamma(a), finite for every r > -ap, hence for
# every r > 0.
# Unlike the GB2 this family has all its moments, so nothing downstream needs a
# moment-existence guard.
.gengamma_raw_moment <- function(r, a, p) {
  out <- rep(NA_real_, length(r))
  if (
    !length(r) ||
      length(a) != 1L ||
      length(p) != 1L ||
      !is.finite(a) ||
      !is.finite(p) ||
      a <= 0 ||
      p <= 0
  ) {
    return(out)
  }
  i <- which(is.finite(r) & (a + r / p) > 0)
  if (length(i)) {
    out[i] <- exp(lgamma(a + r[i] / p) - lgamma(a))
  }
  out
}

# Compute the first four cumulants from generalized-gamma raw moments.
# Independence gives kappa_2(epsilon) = sigma_v^2 + kappa_2(U) and
# kappa_r(epsilon) = (-S)^r kappa_r(U) for r >= 3.
.gengamma_cumulants <- function(a, p, order = 4L) {
  m <- .gengamma_raw_moment(seq_len(order), a, p)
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

# Check the transformed Gamma(a, 1) prior mass in both directions.
# The density narrows as shape increases;
# coarse grids may overcount or miss mass.
.gengamma_check_rule <- function(rule, a, tol = 1e-6) {
  if (!is.finite(a) || a <= 0) {
    return(invisible(NULL))
  }
  lw <- rule$log_base_weight + a * rule$log_x - rule$x - lgamma(a)
  total <- sum(exp(lw[is.finite(lw)]))
  if (!is.finite(total) || abs(total - 1) > tol) {
    stop(
      sprintf(
        paste0(
          "DE integrates the Gamma(%.6g, 1) density to ",
          "%.10f instead of 1, shifting the log likelihood by ",
          "%+.4g per observation. ",
          "The density has log-width 1/sqrt(a) = %.4g. ",
          "Its peak is not resolved by ",
          "the current grid. ",
          "Use a finer DE grid ",
          "or refit with ",
          "intRule = 'sl'."
        ),
        a,
        total,
        log(total),
        1 / sqrt(a)
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Shared quadrature likelihood ----------
# shared quadrature likelihood for the generalized gamma-normal
.gengamma_quad_like <- function(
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
  log_d <- parm[K - 1L]
  log_p <- parm[K]
  log_a <- log_d - log_p
  if (
    any(c(log_d, log_p, log_a) <= log_shape_bounds[1L]) ||
      any(c(log_d, log_p, log_a) >= log_shape_bounds[2L])
  ) {
    return(.sfa_invalid(N, K))
  }
  a <- exp(log_a)
  p <- exp(log_p)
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
  if (identical(rule$type, "gl")) {
    ## .gl_deriv_rule uses shape a and Laguerre exponent a - 1.
    ## Its normalized log probabilities absorb the Gamma(a) normalizer.
    ## Reject shapes whose raw rule normalizer overflows before evaluating the
    ## likelihood.
    if (!is.finite(a) || a > 171) {
      return(.sfa_invalid(N, K))
    }
    quad <- .gl_deriv_rule(rule$nGL, a)
    if (is.null(quad)) {
      return(.sfa_invalid(N, K))
    }
    x <- quad$x
    log_x <- log(x)
    log_node_w <- quad$log_prob
    ## d log pi_q / da, straight from the rule
    dlp_da <- quad$dlogprob_dalpha
    ## d log g_q / da
    dlg_da <- quad$dx_dalpha / (p * x)
    node_g <- .sfa_node_image(log_x / p)
    if (
      any(!is.finite(node_g)) ||
        !.sfa_logw_ok(log_node_w) ||
        any(!is.finite(dlp_da)) ||
        any(!is.finite(dlg_da))
    ) {
      return(.sfa_invalid(N, K))
    }
  } else {
    log_x <- rule$log_x
    node_g <- .sfa_node_image(log_x / p)
    log_node_w <- rule$log_base_weight +
      a * log_x -
      rule$x -
      lgamma(a)
    if (!.sfa_logw_ok(log_node_w) || any(!is.finite(node_g))) {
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
  A <- core$A
  AsuG <- sweep(A * su_sv, 2L, node_g, "*")
  ## log p, holding a fixed: the same formula on both routes
  score_logp_direct <- core$pmean_mat(sweep(AsuG, 2L, log_x / p, "*"))
  if (identical(rule$type, "gl")) {
    per_a <- sweep(AsuG, 2L, -dlg_da, "*")
    per_a <- sweep(per_a, 2L, dlp_da, "+")
    score_a <- core$pmean_mat(per_a)
  } else {
    score_a <- -digamma(a) + core$pmean(log_x)
  }
  score_log_d <- a * score_a
  score_log_p <- -a * score_a + score_logp_direct
  bad <- core$bad_row |
    !is.finite(sc$beta) |
    !is.finite(sc$Wu) |
    !is.finite(sc$Wv) |
    !is.finite(score_log_d) |
    !is.finite(score_log_p)
  if (all(bad)) {
    return(.sfa_invalid(N, K))
  }
  score <- cbind(
    Xvar * sc$beta,
    uHvar * sc$Wu,
    vHvar * sc$Wv,
    log_d = score_log_d,
    log_p = score_log_p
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
# log-likelihood for the generalized gamma-normal (generalized Gauss-Laguerre)
cgengammanormlikeGL <- function(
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
  nGL = 80L,
  log_shape_bounds = c(-20, 20),
  gradient = TRUE
) {
  .gengamma_quad_like(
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
    rule = list(type = "gl", nGL = as.integer(nGL)),
    log_shape_bounds = log_shape_bounds,
    gradient = gradient
  )
}

# log-likelihood for the generalized gamma-normal (exp-sinh)
cgengammanormlikeDE <- function(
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
  .gengamma_quad_like(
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
    rule = .de_rule(de),
    log_shape_bounds = log_shape_bounds,
    gradient = gradient
  )
}

# log-likelihood for the generalized gamma-normal (SL)
cgengammanormlikeSL <- function(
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
    "cgengammanormlikeSL_stream_cpp",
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
    "log_d",
    "log_p"
  )
  attr(ll, "gradient") <- score
  ll
}

# Starting values for the generalized gamma-normal likelihood ----------
# Initialize on the nested gamma subfamily p = 1.
# Then kappa_r(U/sigma_u) = (r - 1)! * a, giving
#   g = kappa_4^3 / kappa_3^4 = 13.5 / a.
# The third cumulant determines sigma_u, the second splits inefficiency and
# noise variance, and E[U] corrects the frontier intercept.
# Estimating both shapes from higher sample cumulants can be unstable near the
# lognormal limit.
# The fitted model frees p after initialization.
# Generalized gamma inefficiency can have negative third cumulants;
# the gamma-based starting subfamily cannot, so incompatible residual skewness
# uses a variance-split fallback.
cstgengammanorm <- function(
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
  ## Bound the gamma-subfamily starting shape to keep quantiles and quadrature
  ## usable.
  ## Very small a can underflow simulated quantiles and destabilize derivatives
  ## near the Laguerre endpoint.
  ## Large a can overflow the raw Gamma(a) normalizer.
  ## Use the fallback when the moment target lies outside this initialization
  ## range;
  ## the optimizer may subsequently leave the p = 1 subfamily.
  A_FLOOR <- 0.05
  A_CEIL <- 171
  a_hat <- NA_real_
  if (
    is.finite(k3) &&
      is.finite(k4) &&
      k4 > 0 &&
      (S * k3) < 0 &&
      abs(k3) > 1e-8 * k2^(3 / 2)
  ) {
    g <- k4^3 / k3^4 # scale-free, and sigma_v^2 has cancelled
    a_raw <- if (is.finite(g) && g > 0) 13.5 / g else NA_real_
    if (is.finite(a_raw) && a_raw >= A_FLOOR && a_raw <= A_CEIL) {
      a_hat <- a_raw
    }
    ## outside the bracket leaves a_hat NA on purpose, so the fallback below
    ## installs a = 1 -- the exponential line, where everything is finite
  }
  su2 <- NA_real_
  varu <- NA_real_
  if (is.finite(a_hat)) {
    ## kappa_3(u) = sigma_u^3 * 2a  and  kappa_3(eps) = -S kappa_3(u)
    su <- (-S * k3 / (2 * a_hat))^(1 / 3)
    if (is.finite(su) && su > 0) {
      su2 <- su^2
      varu <- su2 * a_hat # kappa_2(u/sigma_u) = a at p = 1
    }
  }
  mom_ok <- is.finite(a_hat) && is.finite(su2) && is.finite(varu) && varu < k2
  mom_reason <- if (mom_ok) {
    NULL
  } else if (is.finite(a_hat) && is.finite(varu) && varu >= k2) {
    "the implied Var(u) exhausts the residual variance, leaving no noise"
  } else if (!is.finite(k4) || k4 <= 0) {
    "the fourth sample cumulant is not positive"
  } else if (!is.finite(k3) || abs(k3) <= 1e-8 * k2^(3 / 2)) {
    "the residuals are almost exactly symmetric"
  } else if ((S * k3) >= 0) {
    paste0("the residual skewness is inconsistent with S = ", S)
  } else {
    paste0(
      "a = 13.5/g is outside [",
      A_FLOOR,
      ", ",
      A_CEIL,
      "] on the Gamma line p = 1"
    )
  }
  if (!mom_ok) {
    a_hat <- 1
    varu <- 0.5 * k2
    su2 <- varu / a_hat
  }
  sv2 <- k2 - varu
  if (!is.finite(sv2) || sv2 <= 0) {
    sv2 <- 0.05 * k2
    varu <- k2 - sv2
    su2 <- varu / a_hat
  }
  floor_v <- max(1e-12, 1e-8 * k2)
  if (nuZUvar == 1L) {
    delta <- log(su2)
  } else {
    dep_u <- log(pmax(abs(e^2 - sv2), floor_v)) - log(a_hat)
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
  ## E[u] = sigma_u a at p = 1
  Eu <- sqrt(su2) * a_hat
  beta <- if (!is.null(names(olsObj)) && names(olsObj)[1L] == "(Intercept)") {
    c(olsObj[1L] + S * Eu, olsObj[-1L])
  } else {
    olsObj
  }
  ## d = a p = a at p = 1
  .sfa_mom_attach(
    c(beta, delta, phi, log_d = log(a_hat), log_p = 0),
    family = "generalized gamma",
    exact = mom_ok,
    reason = mom_reason,
    detail = list(
      d = a_hat,
      p = 1,
      p_pinned = TRUE,
      sigma_u2 = su2,
      sigma_v2 = sv2,
      varu = varu,
      k2 = k2,
      k3 = k3,
      k4 = k4
    )
  )
}

# Integration rule ----------
# the integration rule a fitted generalized gamma object carries
.gengamma_rule <- function(object) {
  rule <- tolower(object$intRuleUsed)
  if (rule == "gl") {
    return(list(
      type = "gl",
      nGL = .sfa_fitted_gl_order(object, fallback = "n_nodes")
    ))
  }
  if (rule == "de") {
    return(.sfa_fitted_de_rule(object))
  }
  stop(
    sprintf("No quadrature rule is available for '%s'.", rule),
    call. = FALSE
  )
}

# the (image, log weight) pair a fitted generalized gamma object implies
.gengamma_nodes <- function(object, rule) {
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  log_d <- object$mlParam[off + 1L]
  log_p <- object$mlParam[off + 2L]
  a <- exp(log_d - log_p)
  p <- exp(log_p)
  if (identical(rule$type, "gl")) {
    if (!is.finite(a) || a > 171) {
      stop(
        sprintf(
          paste0(
            "The generalized Gauss-Laguerre rule cannot be built at ",
            "a = d/p = %.6g: its normalizer is Gamma(a) and Gamma(172) ",
            paste0(
              "overflows. ",
              "Refit with intRule = 'de' or 'sl'."
            )
          ),
          a
        ),
        call. = FALSE
      )
    }
    gl <- .gl_prob_rule(rule$nGL, a)
    log_x <- log(gl$x)
    log_node_w <- gl$log_prob
  } else {
    log_x <- rule$log_x
    log_node_w <- rule$log_base_weight + a * log_x - rule$x - lgamma(a)
  }
  list(node_g = .sfa_node_image(log_x / p), log_node_w = log_node_w)
}

# Conditional mode ----------
# conditional mode of the generalized gamma-normal inefficiency
# Two regimes, and the dividing line is p = 1.
# In x = u/sigma_u the
# posterior log density is, up to a constant,
#   l(x) = (d-1) log x - x^p - (eps + S sigma_u x)^2/(2 sigma_v^2)
# and its second derivative is
#   l''(x) = -(d-1)/x^2 - p(p-1) x^(p-2) - sigma_u^2/sigma_v^2
# Every term is non-positive when d >= 1 AND p >= 1, so the posterior is
# strictly concave there and has exactly one stationary point -- one bracketed
# bisection, provably, exactly as for the beta-exponential.
# Note that u enters the Gaussian linearly here, which is what the lognormal,
# Birnbaum-Saunders and GB2 lack and why they need a scan.
# For p < 1 the -x^p term is convex and the proof fails -- and the failure is
# real, not a theoretical worry.
# Counting sign changes of x l'(x) on a fine geometric grid over 180 settings:
#   p >= 1   0 changes: 10    1 change: 98    2 changes:  0
#   p <  1   0 changes:  8    1 change: 55    2 changes:  9
# Nine of the 72 settings with p < 1 have two stationary points, so the
# posterior is genuinely bimodal there and a single bisection would return
# whichever root it happened to bracket.
# So the two branches below are not
# an optimization: for p >= 1 the bisection is provably sufficient, and for
# p < 1 the scan is required.
# (The ten zero-crossing cases at p >= 1 are all
# d = 1 exactly, where h(0+) = 0 and the maximum sits at the origin;
# the
# d = 1 branch below handles them.)
# For d < 1 the density diverges at u = 0 and the mode is 0 exactly.
# At
# d = 1 the origin has finite density and must be compared against any
# interior stationary point.
# The stationarity function is x l'(x), which clears the 1/x:
#   h(x) = (d-1) - p x^p - A x - B x^2,
#   A = S eps sigma_u/sigma_v^2,   B = sigma_u^2/sigma_v^2
# and for p >= 1 h is strictly decreasing, which is the concavity again.
.gengamma_cond_mode <- function(
  epsilon,
  sigma_u,
  sigma_v,
  S,
  d,
  p,
  n_scan = 600L
) {
  N <- length(epsilon)
  out <- rep(NA_real_, N)
  okrow <- is.finite(epsilon) &
    is.finite(sigma_u) &
    is.finite(sigma_v) &
    sigma_u > 0 &
    sigma_v > 0
  if (!is.finite(d) || !is.finite(p) || d <= 0 || p <= 0 || !any(okrow)) {
    return(out)
  }
  if (d < 1) {
    out[okrow] <- 0
    return(out)
  }
  sv2 <- sigma_v^2
  A <- S * epsilon * sigma_u / sv2
  B <- sigma_u^2 / sv2
  idx <- which(okrow & is.finite(A) & is.finite(B) & B > 0)
  if (!length(idx)) {
    return(out)
  }
  hfun <- function(x, j) {
    lxp <- p * log(x)
    xp <- ifelse(lxp > 700, Inf, exp(lxp))
    (d - 1) - p * xp - A[j] * x - B[j] * x^2
  }
  lpost <- function(x, j) {
    lxp <- p * log(x)
    xp <- ifelse(lxp > 700, Inf, exp(lxp))
    (d - 1) * log(x) - xp - (epsilon[j] + S * sigma_u[j] * x)^2 / (2 * sv2[j])
  }
  if (p >= 1) {
    ## strictly decreasing: double out to a bracket, then bisect.
    ## No scan.
    lo <- rep(.Machine$double.eps, length(idx))
    hi <- rep(1, length(idx))
    for (it in seq_len(200L)) {
      s <- hfun(hi, idx)
      need <- is.finite(s) & s > 0
      if (!any(need)) {
        break
      }
      hi[need] <- hi[need] * 2
      if (all(hi > 2^80)) {
        break
      }
    }
    for (it in seq_len(200L)) {
      mid <- 0.5 * (lo + hi)
      s <- hfun(mid, idx)
      take <- is.finite(s) & s > 0
      lo <- ifelse(take, mid, lo)
      hi <- ifelse(take, hi, mid)
    }
    xm <- 0.5 * (lo + hi)
    ## at d = 1 the origin competes
    if (abs(d - 1) <= sqrt(.Machine$double.eps)) {
      l0 <- -(epsilon[idx])^2 / (2 * sv2[idx])
      lx <- lpost(xm, idx)
      xm <- ifelse(is.finite(lx) & lx > l0, xm, 0)
    }
    out[idx] <- sigma_u[idx] * xm
    return(out)
  }
  ## p < 1: scan, bracket every sign change, keep the highest posterior
  grid <- exp(seq(log(1e-12), log(1e8), length.out = n_scan))
  for (j in idx) {
    s <- hfun(grid, j)
    good <- is.finite(s)
    if (sum(good) < 2L) {
      next
    }
    gg <- grid[good]
    ss <- s[good]
    k <- which(ss[-length(ss)] * ss[-1L] < 0)
    cand <- numeric(0)
    for (m in k) {
      lo <- gg[m]
      hi <- gg[m + 1L]
      f_lo <- ss[m]
      for (it in seq_len(150L)) {
        mid <- 0.5 * (lo + hi)
        f_mid <- hfun(mid, j)
        if (!is.finite(f_mid)) {
          break
        }
        if (sign(f_mid) == sign(f_lo)) {
          lo <- mid
          f_lo <- f_mid
        } else {
          hi <- mid
        }
      }
      cand <- c(cand, 0.5 * (lo + hi))
    }
    vals <- if (length(cand)) lpost(cand, j) else numeric(0)
    if (abs(d - 1) <= sqrt(.Machine$double.eps)) {
      cand <- c(0, cand)
      vals <- c(-(epsilon[j])^2 / (2 * sv2[j]), vals)
    }
    keep <- is.finite(vals)
    if (any(keep)) {
      out[j] <- sigma_u[j] * cand[keep][which.max(vals[keep])]
    }
  }
  out
}

# Conditional efficiencies estimation ----------
# shared quadrature efficiencies for the generalized gamma-normal
.gengamma_eff_quad <- function(object, rule) {
  s <- .sfacross_eff_setup(object)
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  log_d <- object$mlParam[off + 1L]
  log_p <- object$mlParam[off + 2L]
  d <- exp(log_d)
  p <- exp(log_p)
  S <- object$S
  su_sv <- S * s$sigma_u / s$sigma_v
  eps_sv <- s$epsilon / s$sigma_v
  nd <- .gengamma_nodes(object, rule)
  core <- .sfa_quad_core(nd$node_g, nd$log_node_w, su_sv, eps_sv)
  u <- s$sigma_u * core$pmean(nd$node_g)
  u[core$bad_row] <- NA_real_
  m <- .gengamma_cond_mode(
    epsilon = s$epsilon,
    sigma_u = s$sigma_u,
    sigma_v = s$sigma_v,
    S = S,
    d = d,
    p = p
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

# Conditional efficiency measures for the generalized gamma using SL
cgengammanormeffSL <- function(object, level) {
  mm <- .sfacross_model_matrices(object)
  ctl <- .sfa_fitted_sl_control(object)
  N <- length(mm$Yvar)
  lsb <- ctl$log_shape_bounds
  if (is.null(lsb)) {
    lsb <- c(ctl$logShape_min, ctl$logShape_max)
  }
  if (anyNA(lsb) || length(lsb) != 2L || any(vapply(lsb, is.null, TRUE))) {
    lsb <- c(-20, 20)
  }
  fd <- ctl$shape_fd_step
  if (is.null(fd)) {
    fd <- 1e-5
  }
  ans <- .sfa_sl_stream_call(
    "cgengammanormlikeSL_stream_cpp",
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
    logShape_min = as.numeric(lsb[1L]),
    logShape_max = as.numeric(lsb[2L]),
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

# Conditional efficiency measures for the generalized gamma-normal
cgengammanormeff <- function(object, level) {
  rule <- tolower(object$intRuleUsed)
  if (rule %in% c("gl", "de")) {
    return(.gengamma_eff_quad(object, .gengamma_rule(object)))
  }
  if (rule == "sl") {
    return(cgengammanormeffSL(object = object, level = level))
  }
  stop(
    sprintf(
      "Unknown generalized gamma integration rule '%s'.",
      object$intRuleUsed
    ),
    call. = FALSE
  )
}

# Marginal effects on inefficiencies ----------
# marginal impact on E[u] for the generalized gamma-normal
# E[u] = sigma_u Gamma(a + 1/p)/Gamma(a), finite for every (a, p), so
# d E[u]/d Wu = E[u]/2.
# d and p are scalars, not covariate blocks, so only
# uHvar contributes.
cmarggengammanorm_Eu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L] - object$mlParam[off + 2L])
  p <- exp(object$mlParam[off + 2L])
  m1 <- .gengamma_raw_moment(1, a, p)
  uHvar <- .sfacross_uHvar(object)
  Eu <- exp(drop(uHvar %*% delta) / 2) * m1
  .marg_df(.marg_block(delta[-1L], 0.5 * Eu, colnames(uHvar)[-1L]), "Eu_")
}

# marginal impact on Var[u] for the generalized gamma-normal
# Var[u] = sigma_u^2 [Gamma(a+2/p)/Gamma(a) - (Gamma(a+1/p)/Gamma(a))^2] --
# the second CUMULANT of T^(1/p) -- so d Var/d Wu = Var.
# Finite for every
# (a, p), unlike the GB2's.
cmarggengammanorm_Vu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  off <- object$nXvar + object$nuZUvar + object$nvZVvar
  a <- exp(object$mlParam[off + 1L] - object$mlParam[off + 2L])
  p <- exp(object$mlParam[off + 2L])
  k <- .gengamma_cumulants(a, p, order = 2L)
  uHvar <- .sfacross_uHvar(object)
  Vu <- exp(drop(uHvar %*% delta)) * k[2L]
  .marg_df(.marg_block(delta[-1L], Vu, colnames(uHvar)[-1L]), "Vu_")
}

# marginal impact on E[exp(-u)] for the generalized gamma-normal
# Quadrature on the fitted rule, differentiated under the integral sign:
# E[e^-u] = sum_k w_k exp(-sigma_u g_k) gives
#   d/d Wu = -(sigma_u/2) sum_k w_k g_k exp(-sigma_u g_k)
# At p = 1 this must equal -a sigma_u (1 + sigma_u)^(-a-1)/2;
# that identity
# is the check inside fnExpUGenGammaNorm.
cmarggengammanorm_Eexpu <- function(object) {
  delta <- object$mlParam[object$nXvar + seq_len(object$nuZUvar)]
  nd <- .gengamma_nodes(object, .gengamma_rule(object))
  uHvar <- .sfacross_uHvar(object)
  sigma_u <- exp(drop(uHvar %*% delta) / 2)
  w <- exp(nd$log_node_w)
  w <- w / sum(w)
  M <- exp(-outer(sigma_u, nd$node_g))
  dEdWu <- -(sigma_u / 2) * as.numeric(sweep(M, 2L, nd$node_g, "*") %*% w)
  .marg_df(.marg_block(delta[-1L], dEdWu, colnames(uHvar)[-1L]), "Eexpu_")
}


# Marginal and partial effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for the generalized gamma
cmarggengammanorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossGenGamma")
  extra <- .rule_extra(object, "gengamma")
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
# generalized gamma-normal
cpartgengammanorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossGenGamma")
  extra <- .rule_extra(object, "gengamma")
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
