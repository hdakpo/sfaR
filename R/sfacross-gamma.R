################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: gamma - normal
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
# f_U(u) = w^(P - 1)*exp(-w)/[sigma_u*Gamma(P)].
# Parameters satisfy sigma_u > 0 and P > 0.
# sigma_u is the gamma scale, with rate 1/sigma_u.
# It is generally neither the mean nor the standard deviation of U.
# Gamma denotes the gamma function.

# Moments and special cases
# E[U] = P*sigma_u.
# Var(U) = P*sigma_u^2.
# E[U^r] = sigma_u^r*Gamma(P + r)/Gamma(P), for r > -P.
# At P = 1 this is exponential with the same sigma_u.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_P.
# P = exp(log_P).
# Shape parameters are common across observations.

# Numerical representation
# The transformation T = U/sigma_u gives Gamma(shape = P, rate = 1).
# PCF evaluates the normal convolution directly.
# GL absorbs the Gamma weight and DE includes it in the integrand.
# SL instead uses a truncated-normal importance proposal.
# Its proposal-weight second moment requires P > 1/2.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for gamma-normal distribution (parabolic cylinder function) The
# PCF integral and normal quadratic are evaluated together.
# Scores differentiate the shared centered integral by native forward AD.
cgammanormlikePCF <- function(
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
  logP_bounds = c(-20, 20),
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
  log_P <- parm[nXvar + nuZUvar + nvZVvar + 1L]
  if (log_P <= logP_bounds[1L] || log_P >= logP_bounds[2L]) {
    return(.sfa_invalid(N, K))
  }
  P <- exp(log_P)
  inv_sv <- exp(-Wv / 2)
  q <- S * epsilon * inv_sv
  ratio <- exp((Wv - Wu) / 2)
  z <- q + ratio
  d <- -ratio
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
        log_P,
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
  ll <- (P - 1) * Wv / 2 - .HALF_LOG2PI - P * Wu / 2 + pc$logvalue
  ll[!active] <- 0
  if (!gradient) {
    return(.finish(ll, NULL, wHvar))
  }
  # Chain derivatives of the centered log integral.
  # Its native forward AD follows the same shared algebra as TMB, including the
  # supplied d=-ratio.
  score <- cbind(
    Xvar * (-S * inv_sv * (pc$Az + pc$Aq)),
    uHvar * (-P / 2 + ratio * (pc$Ad - pc$Az) / 2),
    vHvar *
      ((P - 1) / 2 - q * (pc$Az + pc$Aq) / 2 + ratio * (pc$Az - pc$Ad) / 2),
    log_P = P * (Wv - Wu) / 2 + pc$Aeta
  )
  score[!active, ] <- 0
  .finish(ll, score, wHvar)
}

# log-likelihood for gamma-normal distribution (generalized Gauss-Laguerre)
cgammanormlikeGL <- function(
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
  nGL,
  logP_bounds = c(-20, 20),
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
  log_P <- parm[nXvar + nuZUvar + nvZVvar + 1L]
  if (log_P <= logP_bounds[1L] || log_P >= logP_bounds[2L]) {
    return(.sfa_invalid(N, K))
  }
  P <- exp(log_P)
  Wu <- as.numeric(uHvar %*% delta)
  Wv <- as.numeric(vHvar %*% phi)
  epsilon <- as.numeric(Yvar - Xvar %*% beta)
  if (any(!is.finite(Wu)) || any(!is.finite(Wv)) || any(!is.finite(epsilon))) {
    return(.sfa_invalid(N, K))
  }
  inv_sigma_v <- exp(-Wv / 2)
  su_sv <- S * exp((Wu - Wv) / 2)
  eps_sv <- epsilon * inv_sigma_v
  # .gl_deriv_rule takes the shape and anchors at alpha = shape - 1, so it
  # gets P, not P - 1.
  # Passing alpha built the rule at P - 2, which integrates x^(P-2) e^-x and,
  # for P < 1, made alpha < -1 and turned the whole region into a wall of
  # -1e100.
  quad <- .gl_deriv_rule(nGL, P)
  if (is.null(quad)) {
    return(.sfa_invalid(N, K))
  }
  node_x <- quad$x
  log_w <- quad$log_prob # normalized, as the atomic returns
  core <- .sfa_quad_core(node_x, log_w, su_sv, eps_sv)
  ll <- -Wv / 2 + core$log_integral # no lgamma(P): weights are normalized
  ll[core$bad_row] <- -1e100
  if (!gradient) {
    ll <- ll * wHvar
    ll[wHvar == 0] <- 0
    return(ll)
  }
  # .sfa_quad_scores computes beta = EA * inv_sigma_v, so it is handed the
  # reciprocal, not sigma_v
  sc <- .sfa_quad_scores(core, su_sv, eps_sv, inv_sigma_v, node_x, node_x^2)
  dx_dalpha <- quad$dx_dalpha
  if (any(!is.finite(dx_dalpha))) {
    return(.sfa_invalid(N, K))
  }
  # node movement: E[-A * su_sv * dx/dalpha], and A is affine in x, so this is
  # two more matrix-vector products rather than an N x Q product
  node_score <- -su_sv *
    (eps_sv * core$pmean(dx_dalpha) + su_sv * core$pmean(node_x * dx_dalpha))
  weight_score <- core$pmean(quad$dlogprob_dalpha)
  score_logP <- P * (node_score + weight_score)
  bad <- core$bad_row |
    !is.finite(sc$beta) |
    !is.finite(sc$Wu) |
    !is.finite(sc$Wv) |
    !is.finite(score_logP)
  if (all(bad)) {
    return(.sfa_invalid(N, K))
  }
  score <- cbind(
    Xvar * sc$beta,
    uHvar * sc$Wu,
    vHvar * sc$Wv,
    log_P = score_logP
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

# log-likelihood for gamma-normal distribution (exp-sinh quadrature)
cgammanormlikeDE <- function(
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
  logP_bounds = c(-20, 20),
  gradient = TRUE
) {
  N <- length(Yvar)
  K <- length(parm)
  if (is.null(wHvar)) {
    wHvar <- rep(1, N)
  }
  # (2) accepts either the generator's logt/logw or the backend's
  # log_x/log_base_weight, and validates once
  rule <- .de_rule(de)
  node_t <- rule$x
  log_x <- rule$log_x
  if (any(!is.finite(parm))) {
    return(.sfa_invalid(N, K)) # (1)
  }
  beta <- parm[seq_len(nXvar)]
  delta <- parm[nXvar + seq_len(nuZUvar)]
  phi <- parm[nXvar + nuZUvar + seq_len(nvZVvar)]
  log_P <- parm[nXvar + nuZUvar + nvZVvar + 1L]
  # DE previously had no bound on log_P while the other two did
  if (log_P <= logP_bounds[1L] || log_P >= logP_bounds[2L]) {
    return(.sfa_invalid(N, K)) # (1)
  }
  P <- exp(log_P)
  Wu <- as.numeric(uHvar %*% delta)
  Wv <- as.numeric(vHvar %*% phi)
  epsilon <- as.numeric(Yvar - Xvar %*% beta)
  if (any(!is.finite(Wu)) || any(!is.finite(Wv)) || any(!is.finite(epsilon))) {
    return(.sfa_invalid(N, K)) # (1)
  }
  inv_sigma_v <- exp(-Wv / 2)
  su_sv <- S * exp((Wu - Wv) / 2)
  eps_sv <- epsilon * inv_sigma_v
  # the DE weight already carries the exp-sinh Jacobian t, so the whole
  # t^(P-1) e^(-t) factor folds in here.
  # This is term for term what sfa_kernel::de_prepare computes on the TMB side:
  # node_kernel = de_logw + (P - 1) * de_logt - t_node
  log_node_w <- rule$log_base_weight + P * log_x - node_t
  core <- .sfa_quad_core(node_t, log_node_w, su_sv, eps_sv)
  ll <- -lgamma(P) - Wv / 2 + core$log_integral
  ll[core$bad_row] <- -1e100
  if (!gradient) {
    ll <- ll * wHvar
    ll[wHvar == 0] <- 0
    return(ll)
  }
  # (3) inv_sigma_v, not sigma_v: the helper multiplies by what it is given
  sc <- .sfa_quad_scores(core, su_sv, eps_sv, inv_sigma_v, node_t, node_t^2)
  # the nodes do not move with P here, so the log(P) score is the plain exact
  # derivative P * (E[log t] - digamma(P))
  score_logP <- P * (core$pmean(log_x) - digamma(P))
  bad <- core$bad_row |
    !is.finite(sc$beta) |
    !is.finite(sc$Wu) |
    !is.finite(sc$Wv) |
    !is.finite(score_logP)
  if (all(bad)) {
    return(.sfa_invalid(N, K)) # (1)
  }
  score <- cbind(
    Xvar * sc$beta,
    uHvar * sc$Wu,
    vHvar * sc$Wv,
    log_P = score_logP
  )
  score[bad, ] <- 0
  ll <- ll * wHvar
  score <- score * wHvar
  zero <- wHvar == 0
  ll[zero] <- 0
  score[zero, ] <- 0
  colnames(score) <- c(
    colnames(Xvar),
    paste0("Zu_", colnames(uHvar)),
    paste0("Zv_", colnames(vHvar)),
    "log_P"
  )
  attr(ll, "gradient") <- score
  ll
}

# log-likelihood for gamma-normal distribution (simulated likelihood)
cgammanormlikeSL <- function(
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
  logP_bounds = c(-20, 20),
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
  # reject the trial point here rather than after Nsim draws, exactly as the
  # PCF, GL and DE routes do;
  # the C++ guard below is the second line of defence
  log_P <- parm[nXvar + nuZUvar + nvZVvar + 1L]
  if (log_P <= logP_bounds[1L] || log_P >= logP_bounds[2L]) {
    return(.sfa_invalid(N, K))
  }
  # the backend already filters, but a direct call may carry nGL or de:
  # .normalize_sl_control stops on any unknown name
  ctl <- .normalize_sl_control(intControl[
    intersect(
      names(intControl),
      c("nSim", "simType", "seed", "prime", "burn", "leap")
    )
  ])
  ans <- .sfa_sl_stream_call(
    "cgammanormlikeSL_stream_cpp",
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
    logShape_min = logP_bounds[1L],
    logShape_max = logP_bounds[2L],
    return_efficiency = FALSE
  )
  ll <- as.numeric(ans$ll)
  score <- ans$gradient
  # The C++ marks a failed observation with ll = -1e100 and an NA gradient
  # row.
  # A finite objective with an unusable derivative is the one combination an
  # optimizer cannot recover from, so the row is zeroed.
  bad <- !is.finite(ll) | ll <= -1e99 | !is.finite(rowSums(score))
  if (any(bad)) {
    ll[bad] <- -1e100
    score[bad, ] <- 0
  }
  colnames(score) <- c(
    colnames(Xvar),
    paste0("Zu_", colnames(uHvar)),
    paste0("Zv_", colnames(vHvar)),
    "log_P"
  )
  if (!gradient) {
    return(ll)
  }
  attr(ll, "gradient") <- score
  ll
}

# starting value for the log-likelihood ----------
# starting values for gamma-normal distribution
cstgammanorm <- function(olsObj, epsiRes, nuZUvar, uHvar, nvZVvar, vHvar, S) {
  n <- length(epsiRes)
  m2 <- sum(epsiRes^2) / n
  m3 <- sum(epsiRes^3) / n
  m4 <- sum(epsiRes^4) / n
  ## ---- method of moments, solved in closed form ----------
  ## u ~ Gamma(P, sigma_u);
  ## with A = Var(u) = P sigma_u^2 the fourth-moment
  ## equation collapses to m4 - 3 m2^2 = 6 A sigma_u^2 once m2 is imposed,
  ## and the three equations invert exactly.
  ## No optimizer involved.
  k <- m4 - 3 * m2^2
  A <- if (k > 0) 1.5 * m3^2 / k else Inf
  ## A has to leave room for sigma_v^2.
  ## Clipping it keeps m2 and |m3| matched exactly, because sigma_u and P are
  ## rebuilt from the clipped A, and gives up only on m4.
  ## The upper limit 0.95 was the best of 0.80 / 0.90 / 0.95 /
  ## 0.99 on simulated data;
  ## the choice is not delicate.
  A <- min(max(A, 1e-8 * m2), 0.95 * m2)
  ## no usable third moment: nothing to inform the asymmetry, so split the
  ## variance evenly and start from the exponential
  mom_ok <- TRUE
  mom_reason <- NULL
  P_clamped <- FALSE
  if (abs(m3) > 1e-6 * m2^1.5) {
    sigma_u <- abs(m3) / (2 * A)
    varu <- sigma_u^2
    P <- A / varu
    varv <- m2 - A
  } else {
    P <- 1
    varu <- 0.5 * m2
    varv <- 0.5 * m2
    mom_ok <- FALSE
    mom_reason <- paste0(
      "the residuals are almost exactly symmetric, so nothing informs the ",
      "asymmetry; the variance is split evenly and P starts at the ",
      "exponential value 1"
    )
  }
  ## P is weakly identified -- m3 and m4 both vanish as P grows at fixed
  ## Var(u) -- so a loose guard, rebuilding sigma_u from the third moment so
  ## the triple stays coherent.
  ## It binds in about 2% of simulated samples (1st and 99th percentiles of
  ## P-hat were 0.11 and 21 over 6400 draws).
  if (P < 0.05 || P > 100) {
    P_clamped <- TRUE
    mom_ok <- FALSE
    mom_reason <- paste0(
      "the moment solve gave P = ",
      signif(P, 4),
      ", outside [0.05, 100]; P is weakly identified because m3 and m4 both ",
      "vanish as P grows at fixed Var(u), so it is clamped and sigma_u is ",
      "rebuilt from the third moment"
    )
    P <- min(max(P, 0.05), 100)
    varu <- (abs(m3) / (2 * P))^(2 / 3)
    varv <- max(m2 - P * varu, 0.05 * m2)
  }
  log_P <- log(P)
  ## ---- OLS for the heteroscedasticity parameters ----------
  ## Var(u) = P sigma_u^2 for the gamma, so the factors are 1/P and P.
  ## The
  ## earlier version used pi/(pi-2) and (1 - 2/pi), which belong to the half
  ## normal.
  reg_hetu <- if (nuZUvar == 1) {
    list(coefficients = log(varu))
  } else {
    lm(
      .safe_log_abs((epsiRes^2 - varv) / P) ~ .,
      data = as.data.frame(uHvar[, 2:nuZUvar, drop = FALSE])
    )
  }
  if (any(is.na(reg_hetu$coefficients))) {
    stop(
      "At least one of the OLS coefficients of 'uhet' is NA: ",
      paste(colnames(uHvar)[is.na(reg_hetu$coefficients)], collapse = ", "),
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
      .safe_log_abs(epsiRes^2 - P * varu) ~ .,
      data = as.data.frame(vHvar[, 2:nvZVvar, drop = FALSE])
    )
  }
  if (any(is.na(reg_hetv$coefficients))) {
    stop(
      "At least one of the OLS coefficients of 'vhet' is NA: ",
      paste(colnames(vHvar)[is.na(reg_hetv$coefficients)], collapse = ", "),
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
  if (isTRUE(names(olsObj)[1] == "(Intercept)")) {
    # E[u] = P * sigma_u
    beta <- c(olsObj[1] + S * P * sqrt(varu), olsObj[-1])
  } else {
    beta <- olsObj
  }
  return(.sfa_mom_attach(
    c(beta, delta, phi, log_P = log_P),
    family = "gamma",
    exact = mom_ok,
    reason = mom_reason,
    detail = list(
      P = P,
      P_clamped = P_clamped,
      varu = varu,
      varv = varv,
      A = A,
      m2 = m2,
      m3 = m3,
      m4 = m4
    )
  ))
}

# Conditional mode of gamma-normal inefficiency ----------
# For P > 1, solve t^2 + alpha*t - (P - 1) = 0 with t = u/sigma_v.
# For P < 1, the density diverges at zero and the boundary mode is zero.
# At P = 1, use the exponential mode max(0, -sigma_v*alpha).
# Handle that case explicitly where the rationalized quadratic formula would
# give 0/0.
.gamma_cond_mode <- function(P, z, sigma_v) {
  if (P < 1) {
    return(numeric(length(z)))
  }
  root <- sqrt(z * z + 4 * (P - 1))
  # for z >= 0 the difference -z + root cancels;
  # the conjugate form does not
  hi <- if (P == 1) {
    rep(0, length(z))
  } else {
    2 * sigma_v * (P - 1) / (root + z)
  }
  ifelse(z >= 0, hi, 0.5 * sigma_v * (root - z))
}

# Conditional efficiencies estimation ----------
# efficiencies for gamma-normal distribution (PCF)
cgammanormeffPCF <- function(object, level) {
  s <- .sfacross_eff_setup(object)
  log_P <- object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ]
  P <- exp(log_P)
  # the same argument the likelihood calls mui
  z <- object$S * s$epsilon / s$sigma_v + s$sigma_v / s$sigma_u
  A_at <- function(x, log_p = log_P) {
    pcf_logU_likelihood_hybrid_cpp(
      log_p = log_p,
      x = x,
      deriv_level = 0L
    )$A
  }
  A_P <- A_at(z)
  # exp(A) = Int t^(P-1) e^(-z t - t^2/2) dt / Gamma(P), so the order P + 1
  # numerator brings a Gamma(P+1)/Gamma(P) = P with it
  u <- exp(log(s$sigma_v) + log_P + A_at(z, log1p(P)) - A_P)
  m <- .gamma_cond_mode(P, z, s$sigma_v)
  if (isTRUE(object$logDepVar)) {
    data.frame(
      u = u,
      m = m,
      teJLMS = exp(-u),
      teBC = exp(A_at(z + s$sigma_v) - A_P),
      teBC_reciprocal = exp(A_at(z - s$sigma_v) - A_P),
      teMO = exp(-m)
    )
  } else {
    predY <- .check_predY(s$predY)
    data.frame(
      u = u,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S)
    )
  }
}

# efficiencies for gamma-normal distribution (Generalized Gauss-Laguerre)
cgammanormeffGL <- function(object, level) {
  s <- .sfacross_eff_setup(object)
  P <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  nGL <- .sfa_fitted_gl_order(object)
  # gauss_laguerre() has return_log = FALSE, so quad$logw does not exist
  # and as.numeric(NULL) is numeric(0).
  # gauss_laguerre_rule with return_log = TRUE gives the same nodes (they are
  # the eigenvalues, which do not depend on the normalisation) and log weights
  # that cannot overflow -- w itself becomes Inf once lgamma(P) passes 709,
  # near P = 171.
  # normalized = TRUE is free here: a posterior is scale-free.
  gl <- .gl_prob_rule(nGL, P)
  node_x <- gl$x
  log_w <- gl$log_prob
  su_sv <- object$S * s$sigma_u / s$sigma_v
  eps_sv <- s$epsilon / s$sigma_v
  core <- .sfa_quad_core(node_x, log_w, su_sv, eps_sv)
  u <- s$sigma_u * core$pmean(node_x)
  u[core$bad_row] <- NA_real_
  z <- object$S * s$epsilon / s$sigma_v + s$sigma_v / s$sigma_u
  m <- .gamma_cond_mode(P, z, s$sigma_v)
  if (isTRUE(object$logDepVar)) {
    teBC <- core$pmean_mat(exp(-outer(s$sigma_u, node_x)))
    teBC_reciprocal <- core$pmean_mat_log(outer(s$sigma_u, node_x))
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

# efficiencies for gamma-normal distribution (exp-sinh quadrature)
cgammanormeffDE <- function(object, level) {
  s <- .sfacross_eff_setup(object)
  log_P <- object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ]
  P <- exp(log_P)
  rule <- .sfa_fitted_de_rule(object)
  node_t <- rule$x
  log_x <- rule$log_x
  su_sv <- object$S * s$sigma_u / s$sigma_v
  eps_sv <- s$epsilon / s$sigma_v
  # the same core and the same node weight as cgammanormlikeDE, so u and logL
  # are built from one posterior rather than two assembled separately
  core <- .sfa_quad_core(
    node_t,
    rule$log_base_weight + P * log_x - node_t,
    su_sv,
    eps_sv
  )
  # E[u | eps] = sigma_u * E[t | eps]: the GL/DE substitution is u = sigma_u t
  u <- s$sigma_u * core$pmean(node_t)
  u[core$bad_row] <- NA_real_
  # the PCF route substitutes u = sigma_v t instead, which is why its z and
  # its sigma_v factor look different -- both are internally consistent
  z <- object$S * s$epsilon / s$sigma_v + s$sigma_v / s$sigma_u
  m <- .gamma_cond_mode(P, z, s$sigma_v)
  if (isTRUE(object$logDepVar)) {
    # exp(+sigma_u t) overflows well before the exponent reaches 710, so it
    # goes through its own row maximum rather than being formed and averaged
    teBC <- core$pmean_mat(exp(-outer(s$sigma_u, node_t)))
    teBC_reciprocal <- core$pmean_mat_log(outer(s$sigma_u, node_t))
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

# efficiencies for gamma-normal distribution (simulated likelihood)
cgammanormeffSL <- function(object, level) {
  s <- .sfacross_eff_setup(object)
  ctl <- .sfa_fitted_sl_control(object)
  if (is.null(ctl) || is.null(ctl$nSim) || is.null(ctl$simType)) {
    stop(
      "Simulation information is missing from the fitted object.",
      call. = FALSE
    )
  }
  lsb <- ctl$logP_bounds
  if (is.null(lsb)) {
    lsb <- c(-20, 20)
  }
  ans <- .sfa_sl_stream_call(
    "cgammanormlikeSL_stream_cpp",
    ctl,
    parm = object$mlParam,
    Xvar = s$mm$Xvar,
    uHvar = s$mm$uHvar,
    vHvar = s$mm$vHvar,
    Yvar = s$mm$Yvar,
    S = object$S,
    wHvar = rep(1, length(s$mm$Yvar)),
    nXvar = object$nXvar,
    nuZUvar = object$nuZUvar,
    nvZVvar = object$nvZVvar,
    logShape_min = lsb[1L],
    logShape_max = lsb[2L],
    return_efficiency = TRUE
  )
  u <- ans$u
  m <- ans$m
  if (isTRUE(object$logDepVar)) {
    data.frame(
      u = u,
      m = m,
      teJLMS = exp(-u),
      teBC = ans$teBC,
      teBC_reciprocal = ans$teBC_reciprocal,
      teMO = exp(-m)
    )
  } else {
    predY <- .check_predY(s$predY)
    data.frame(
      u = u,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S)
    )
  }
}

# efficiencies for gamma-normal distribution (wrapper)
cgammanormeff <- function(object, level) {
  rule <- object$intRuleUsed
  if (is.null(rule) || length(rule) != 1L || is.na(rule)) {
    stop(
      "The fitted object does not record which integration rule was used.",
      call. = FALSE
    )
  }
  rule <- tolower(rule)
  if (rule == "pcf") {
    return(cgammanormeffPCF(object, level))
  }
  if (rule == "gl") {
    return(cgammanormeffGL(object, level))
  }
  if (rule == "de") {
    return(cgammanormeffDE(object, level))
  }
  if (rule == "sl") {
    return(cgammanormeffSL(object, level))
  }
  stop(
    sprintf("Unknown gamma integration rule '%s'.", object$intRuleUsed),
    call. = FALSE
  )
}

# Marginal effects on inefficiencies ----------
# marginal impact on efficiencies for gamma-normal distribution
cmarggammanorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  P <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  .marg_df(
    .marg_block(
      st$delta[-1],
      0.5 * P * exp(0.5 * st$Wu),
      colnames(st$uHvar)[-1]
    ),
    "Eu_"
  )
}

cmarggammanorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object)
  P <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  sigma_u <- exp(0.5 * st$Wu)
  .marg_df(
    .marg_block(
      st$delta[-1],
      -0.5 * P * sigma_u / (1 + sigma_u)^(1 + P),
      colnames(st$uHvar)[-1]
    ),
    "Eexpu_"
  )
}

cmarggammanorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  P <- exp(object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ])
  .marg_df(
    .marg_block(st$delta[-1], P * exp(st$Wu), colnames(st$uHvar)[-1]),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for gamma-normal distribution
cmarggammanorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  model <- .ucond_partial_model(object, "sfacrossGamma")
  extra <- .rule_extra(object, "gamma")
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, model, st, 2L, st$uHvar, extra = extra)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, model, st, 3L, st$vHvar, extra = extra)
  )
  .marg_df(.sum_by_variable(list(Wu_part, Wv_part)), "cEu_")
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# gamma-normal distribution
cpartgammanorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  g <- .marg_ad_grad(
    object,
    .ucond_partial_model(object, "sfacrossGamma"),
    st,
    1L,
    st$Xvar,
    extra = .rule_extra(object, "gamma")
  )
  .marg_df(.drop_frontier_intercept(g, object), "Pu_")
}
