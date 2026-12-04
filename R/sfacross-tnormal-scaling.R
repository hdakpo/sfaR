################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: truncated normal (scaling) - normal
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
# phi0 and Phi0 denote the standard normal density and CDF.
# f_U(u) = phi0((u - mu)/sigma_u) / [sigma_u*Phi0(mu/sigma_u)].
# The parent normal has a real location mu and standard deviation sigma_u > 0.
# U is the parent draw conditional on being nonnegative.
# The links below constrain the location-to-scale ratio to be constant.
# mu is a parent location and sigma_u^2 is a parent variance.

# Moments and special cases
# Let a = mu/sigma_u and L = phi0(a)/Phi0(a).
# E[U] = mu + sigma_u*L.
# Var(U) = sigma_u^2*(1 - a*L - L^2).
# Here a = tau*exp(-cu/2) is common across observations.
# At tau = 0 this is half-normal with the same observation-specific scale.
# Zero scaling slopes give an ordinary homogeneous truncated normal.

# Links and parameter order
# The first column of uHvar is the intercept and is removed for delta.
# h_i = exp(uHvar[i, -1] %*% delta).
# mu_i = tau*h_i, sigma_u_i = exp(cu/2)*h_i.
# Wu_i = cu + 2*log(h_i), Wv_i = vHvar[i, ] %*% phi.
# sigma_v_i = exp(Wv_i/2).
# tau is real and cu is the log squared base scale.
# Parameter order: beta, delta, tau, cu, phi.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for truncated normal (scaling)-normal distribution
ctruncnormscalike <- function(
  parm,
  nXvar,
  nuZUvar,
  nvZVvar,
  Yvar,
  Xvar,
  uHvar,
  vHvar,
  wHvar,
  S,
  gradient = TRUE
) {
  # Parameters
  nDelta <- nuZUvar - 1L
  beta <- parm[seq_len(nXvar)]
  delta <- parm[nXvar + seq_len(nDelta)]
  tau <- parm[nXvar + nDelta + 1L]
  cu <- parm[nXvar + nDelta + 2L]
  phi <- parm[nXvar + nDelta + 2L + seq_len(nvZVvar)]
  # Intermediate operations for log-likelihood
  uHvarNoInt <- uHvar[, -1, drop = FALSE]
  usca <- drop(uHvarNoInt %*% delta)
  Wu <- cu + 2 * usca
  Wv <- drop(vHvar %*% phi)
  epsilon <- Yvar - drop(Xvar %*% beta)
  scale_u <- exp(usca)
  musca <- tau * scale_u
  k <- .sfa_tnormal_indices(
    musca,
    Wu,
    Wv,
    epsilon,
    S,
    gradient,
    mu_ratio = tau * exp(-cu / 2)
  )
  if (!gradient) {
    return(.finish(k$ll, NULL, wHvar))
  }
  score_usca <- musca * k$location + 2 * k$scale
  score_tau <- scale_u * k$location
  # Gradient
  score <- cbind(
    Xvar * k$beta,
    uHvarNoInt * score_usca,
    score_tau,
    k$scale,
    vHvar * k$noise
  )
  .finish(k$ll, score, wHvar)
}


# starting value for the log-likelihood ----------
# starting values for truncated normal (scaling)-normal distribution
csttruncnormscal <- function(
  olsObj,
  epsiRes,
  nuZUvar,
  nvZVvar,
  uHvar,
  vHvar,
  S
) {
  m2 <- sum(epsiRes^2) / length(epsiRes)
  m3 <- sum(epsiRes^3) / length(epsiRes)
  m4 <- sum(epsiRes^4) / length(epsiRes)
  # use half normal case to get starting values
  if (S * m3 > 0) {
    varu_init <- (abs(S * m3 * sqrt(pi / 2) / (1 - 4 / pi)))^(2 / 3)
  } else {
    varu_init <- (S * m3 * sqrt(pi / 2) / (1 - 4 / pi))^(2 / 3)
  }
  # varu_init <- max(varu_init, 1e-4 * m2)
  if (m2 < (pi - 2) / pi * varu_init) {
    varv_init <- max(0.05 * m2, abs(m2 - (1 - 2 / pi) * varu_init))
  } else {
    varv_init <- m2 - (1 - 2 / pi) * varu_init
  }
  # moment equation function
  moment_equations <- function(par, m2, m3, m4, S) {
    mu <- par[1]
    sig2_u <- exp(par[2])
    sig2_v <- exp(par[3])
    a <- mu / sqrt(sig2_u)
    eta0 <- dnorm(a) / pnorm(a)
    eta1 <- (-a) * eta0
    eta2 <- (-a)^2 * eta0
    eta3 <- (-a)^3 * eta0
    # moments for epsilon = v - S * u
    m2_model <- sig2_v + sig2_u * (1 - eta0^2 + eta1)
    m3_model <- -S *
      sig2_u^(3 / 2) *
      (2 * eta0^3 - 3 * eta0 * eta1 - eta0 + eta2)
    m4_model <- 3 *
      sig2_v^2 +
      6 * sig2_u * sig2_v * (1 - eta0^2 + eta1) +
      sig2_u^2 *
        (3 +
          3 * eta1 +
          eta3 -
          2 * eta0^2 -
          4 * eta0 * eta2 +
          6 * eta0^2 * eta1 -
          3 * eta0^4)
    c(
      m2_model - m2,
      m3_model - m3,
      m4_model - m4
    )
  }
  # The three equations carry units of sigma^2, sigma^3 and sigma^4, so each is
  # divided by the matching power of m2 to make the loss dimensionless.
  moment_loss <- function(par, m2, m3, m4, S) {
    eqs <- moment_equations(par, m2, m3, m4, S)
    if (any(!is.finite(eqs))) {
      return(1e10)
    }
    sum((eqs / c(m2, m2^1.5, m2^2))^2)
  }
  # mu is the badly identified direction, so start from several values of it
  fit_trunc_mom <- NULL
  for (s0 in c(-1.5, -0.5, 0, 0.5, 1.5) * sqrt(varu_init)) {
    f <- tryCatch(
      stats::optim(
        par = c(s0, log(varu_init), log(varv_init)),
        fn = moment_loss,
        m2 = m2,
        m3 = m3,
        m4 = m4,
        S = S,
        method = "BFGS",
        control = list(maxit = 500, reltol = 1e-12)
      ),
      error = function(e) NULL
    )
    if (!is.null(f) && is.finite(f$value)) {
      if (is.null(fit_trunc_mom) || f$value < fit_trunc_mom$value) {
        fit_trunc_mom <- f
      }
    }
  }
  # Checking the convergence code is not enough: a least-squares loss can report
  # success at an absurd log-variance.
  loss0 <- moment_loss(c(0, log(varu_init), log(varv_init)), m2, m3, m4, S)
  usable <- !is.null(fit_trunc_mom) &&
    all(is.finite(fit_trunc_mom$par)) &&
    all(abs(fit_trunc_mom$par[2:3]) < 20) &&
    # mu must also be bounded: the loss can fall while mu runs off to -22, which
    # is not a usable start for a location parameter
    abs(fit_trunc_mom$par[1]) < 10 * sqrt(m2) &&
    fit_trunc_mom$value <= loss0
  if (usable) {
    mu <- fit_trunc_mom$par[1]
    varu <- exp(fit_trunc_mom$par[2])
    varv <- exp(fit_trunc_mom$par[3])
  } else {
    mu <- 0
    varu <- varu_init
    varv <- varv_init
  }
  # OLS for the heteroscedasticity parameters
  nDelta <- nuZUvar - 1L
  reg_hetu <- if (nuZUvar == 1) {
    list(coefficients = log(varu))
  } else {
    lm(
      .safe_log_abs((epsiRes^2 - varv) * pi / (pi - 2)) ~ .,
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
      .safe_log_abs(epsiRes^2 - (1 - 2 / pi) * varu) ~ .,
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
  # cu is the intercept of the log(sigma_u^2) proxy regression
  cu <- unname(coefficients(reg_hetu)[1])
  # delta: this parametrisation has Wu = cu + 2 * usca, so the slopes of the
  # same regression estimate 2 * delta.
  # Falls back to a flat start if any is not finite.
  delta <- if (nDelta == 0L) {
    numeric(0)
  } else {
    d <- unname(coefficients(reg_hetu)[-1]) / 2
    if (any(!is.finite(d))) rep(0, nDelta) else d
  }
  # guard: with nuZUvar == 1 delta is numeric(0) and colnames(uHvar)[-1] is
  # character(0), but paste0("Zscale_", character(0)) returns "Zscale_" --
  # length 1 against a length-0 vector, so the bare names() assignment errors.
  # The original function fails here for every homoskedastic fit.
  if (nDelta > 0L) {
    names(delta) <- paste0("Zscale_", colnames(uHvar)[-1])
  }
  phi <- coefficients(reg_hetv)
  names(phi) <- paste0("Zv_", colnames(vHvar))
  # tau is a scalar in this model and the moment fit already estimates it.
  # The old code regressed the (mean-zero) OLS residuals and took the intercept,
  # which is ~0 whenever nuZUvar > 1.
  tau <- mu
  if (isTRUE(names(olsObj)[1] == "(Intercept)")) {
    beta <- c(
      olsObj[1] +
        S * (mu + sqrt(varu) * dnorm(mu / sqrt(varu)) / pnorm(mu / sqrt(varu))),
      olsObj[-1]
    )
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, tau = tau, cu = cu, phi))
}

# Conditional efficiencies estimation ----------
# efficiencies for truncated normal (scaling)-normal distribution
ctruncnormscaleff <- function(object, level) {
  s <- .sfacross_scal_setup(object)
  mustar <- s$musca * s$r_v - s$r_u * object$S * s$epsilon
  ratio <- mustar / s$sigmastar
  log_pratio <- pnorm(ratio, log.p = TRUE)
  u <- s$sigmastar * .mills_residual(ratio, .lg_pnorm(ratio, log_pratio))$d
  # log-scale qnorm: replaces qnorm(1 - (1 - alpha) * (1 - pnorm(-ratio))), in
  # which 1 - pnorm(-ratio) recovers pnorm(ratio) with all precision lost for
  # ratio < 0
  bnd <- .u_bounds(mustar, s$sigmastar, log_pratio, level)
  m <- pmax(mustar, 0)
  if (isTRUE(object$logDepVar)) {
    bc <- .te_bc(ratio, s$sigmastar, log_pratio)
    res <- data.frame(
      u = u,
      uLB = bnd$uLB,
      uUB = bnd$uUB,
      teJLMS = exp(-u),
      m = m,
      teMO = exp(-m),
      teBC = bc$teBC,
      teBCLB = exp(-bnd$uUB),
      teBCUB = exp(-bnd$uLB),
      teBC_reciprocal = bc$teBC_reciprocal
    )
  } else {
    predY <- .check_predY(s$predY)
    res <- data.frame(
      u = u,
      uLB = bnd$uLB,
      uUB = bnd$uUB,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S)
    )
  }
  res
}

# Marginal effects on inefficiencies ----------
# Marginal effects on expected inefficiency for truncated normal (scaling)
# -normal distribution
cmargtruncnormscal_Eu <- function(object) {
  st <- .marg_scal_setup(object)
  # E[u_i] = h_i * E[u_0] with u_0 ~ N+(tau, exp(cu))
  m1 <- exp(st$cu / 2) * (st$Lambda + .mills(st$Lambda))
  .marg_df(
    .marg_block(st$delta, m1 * st$hi, colnames(st$uHvar)[-1]),
    "Eu_"
  )
}

# Marginal effects on expected exponential efficiency
cmargtruncnormscal_Eexpu <- function(object) {
  st <- .marg_scal_setup(object)
  Lambda <- st$Lambda
  vu <- exp(st$cu) * st$hi^2
  sqrt_vu <- sqrt(vu)
  mu_i <- st$tau * st$hi
  log_Phi_lam <- pnorm(Lambda, log.p = TRUE)
  lg_lam <- .lg_pnorm(Lambda, log_Phi_lam)
  # A_p = exp(vu/2 - mu_i) * Phi(Lambda - sqrt(vu)) / Phi(Lambda), written as
  # a difference of lg values so neither exponential is large on its own;
  A_p <- exp(.lg_pnorm(Lambda - sqrt_vu) - lg_lam)
  # exp(vu/2 - mu_i) * dnorm(Lambda - sqrt(vu)) = dnorm(Lambda) IDENTICALLY,
  # so this second term is just the Mills ratio at Lambda and carries no
  # dependence on h_i at all
  A_d <- exp(-0.5 * Lambda^2 - log_Phi_lam) / sqrt(2 * pi)
  .marg_df(
    .marg_block(
      st$delta,
      (vu - mu_i) * A_p - sqrt_vu * A_d,
      colnames(st$uHvar)[-1]
    ),
    "Eexpu_"
  )
}

# Marginal effects on inefficiency variance
cmargtruncnormscal_Vu <- function(object) {
  st <- .marg_scal_setup(object)
  dpratio <- .mills(st$Lambda)
  # Var(u_i) = h_i^2 * Var(u_0) with u_0 ~ N+(tau, exp(cu));
  # d/dz_k brings
  # down 2 * delta_k because h_i^2 = exp(2 * z' delta)
  m2 <- exp(st$cu) * (1 - st$Lambda * dpratio - dpratio^2)
  .marg_df(
    .marg_block(2 * st$delta, m2 * st$hi^2, colnames(st$uHvar)[-1]),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for truncated normal (scaling)
# -normal distribution
cmargtruncnormscal_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_u = 3L, rhs_v = 4L, scaling = TRUE)
  Wu_part <- .marg_ad_grad(
    object,
    "sfacrossTruncnormScaleUcond",
    st,
    2L,
    st$uHvarNoInt
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossTruncnormScaleUcond", st, 3L, st$vHvar)
  )
  # uHvarNoInt already excludes the intercept, so no .drop_intercept on it
  margEff <- .sum_by_variable(list(Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# truncated normal (scaling)-normal distribution
cparttruncnormscal_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_u = 3L, rhs_v = 4L, scaling = TRUE)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossTruncnormScaleUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}
