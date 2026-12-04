################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: lindley - normal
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
# f_U(u) = (1 + u)*exp(-u/sigma_u)/[sigma_u*(1 + sigma_u)].
# sigma_u > 0 is the inverse Lindley rate, theta = 1/sigma_u.
# It is neither the mean nor the standard deviation of U.
# Changing sigma_u also changes the mixture weights, so this is not a scale
# family in sigma_u.

# Moments and special cases
# E[U] = sigma_u*(1 + 2*sigma_u)/(1 + sigma_u).
# Var(U) = sigma_u^2*(1 + 4*sigma_u + 2*sigma_u^2)/(1 + sigma_u)^2.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi.

# Numerical representation
# The prior mixes exponential and shape-two gamma at scale sigma_u.
# The gamma weight is sigma_u/(1 + sigma_u).
# The exponential weight is 1/(1 + sigma_u).
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for lindley-normal distribution
clindleynormlike <- function(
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
  beta <- parm[seq_len(nXvar)]
  delta <- parm[nXvar + seq_len(nuZUvar)]
  phi <- parm[nXvar + nuZUvar + seq_len(nvZVvar)]
  # Linear predictors
  Wu <- drop(uHvar %*% delta)
  Wv <- drop(vHvar %*% phi)
  epsilon <- Yvar - drop(Xvar %*% beta)
  sigma_u <- exp(0.5 * Wu)
  sigma_v <- exp(0.5 * Wv)
  q <- S * epsilon / sigma_v
  r <- sigma_v / sigma_u
  z <- -(r + q)
  log_Phi <- pnorm(z, log.p = TRUE)
  lg <- .lg_pnorm(z, log_Phi) # 0.5 * z^2 + log Phi(z), stable in the left tail
  res <- .mills_residual(z, lg)
  mills_residual <- res$d
  kernel_adjustment <- 1 + sigma_v * mills_residual
  # Observations log-likelihood.
  # The kernel is Phi(z) * {1 + sigma_v * [z + Mills(z)]}.
  # Two exact forms of
  # the exponential part: 0.5 * z^2 - 0.5 * q^2 equals q * r + 0.5 * r^2, so
  # for z >= 0 use the second (the first subtracts two large numbers when
  # |q| >> r), and for z < 0 use the first.
  ll_core <- log_Phi + q * r + 0.5 * r^2
  neg <- z < 0
  if (any(neg)) {
    ll_core[neg] <- lg[neg] - 0.5 * q[neg]^2
  }
  ll <- ll_core - 0.5 * Wu - log1p(sigma_u) + log1p(sigma_v * mills_residual)
  if (!gradient) {
    return(.finish(ll = ll, score = NULL, wHvar = wHvar))
  }
  # Intermediate operations for gradient
  common_derivative <- mills_residual +
    sigma_v * res$dprime / kernel_adjustment
  score_beta_index <- S / sigma_v * (q + common_derivative)
  score_Wu <- -0.5 -
    0.5 * plogis(0.5 * Wu) + # = 0.5 * sigma_u / (1 + sigma_u), overflow-free
    0.5 * r * common_derivative
  score_Wv <- 0.5 *
    mills_residual *
    (q - r) +
    0.5 * q^2 +
    0.5 *
      sigma_v *
      (mills_residual + res$dprime * (q - r)) /
      kernel_adjustment
  # Gradient
  score <- cbind(
    Xvar * score_beta_index,
    uHvar * score_Wu,
    vHvar * score_Wv
  )
  .finish(ll = ll, score = score, wHvar = wHvar)
}

# starting value for the log-likelihood ----------
# starting values for lindley-normal distribution
cstlindleynorm <- function(olsObj, epsiRes, S, nuZUvar, uHvar, nvZVvar, vHvar) {
  m2 <- sum(epsiRes^2) / length(epsiRes)
  m3 <- sum(epsiRes^3) / length(epsiRes)
  # exponential-case approximation: mu3(u) = 2 sigma_u^3 there, against
  # roughly 3.75 sigma_u^3 for Lindley at sigma_u = 1, so this start is the
  # right order of magnitude but no better
  if (S * m3 > 0) {
    varu_init <- (abs((-S * m3 / 2)))^(2 / 3)
  } else {
    varu_init <- (-S * m3 / 2)^(2 / 3)
  }
  varu_init <- max(varu_init, 1e-4 * m2)
  if (m2 < varu_init) {
    varv_init <- max(0.05 * m2, abs(m2 - varu_init))
  } else {
    varv_init <- m2 - varu_init
  }
  # moment equation function
  moment_equations <- function(par, m2, m3, S) {
    sig2_u <- exp(par[1])
    sig2_v <- exp(par[2])
    theta <- 1 / sqrt(sig2_u)
    # theoretical moments
    m2_model <- sig2_v + (theta^2 + 4 * theta + 2) / (theta^2 * (1 + theta)^2)
    m3_model <- -S *
      2 *
      (theta^3 + 6 * theta^2 + 6 * theta + 2) /
      (theta^3 * (theta + 1)^3)
    c(
      m2_model - m2,
      m3_model - m3
    )
  }
  # The two equations carry units of sigma^2 and sigma^3, so each is divided by
  # the matching power of m2 to make the loss dimensionless.
  # The previous divisor, c(max(|m2|,1), max(|m3|,1)), is c(1,1) for every
  # residual variance that occurs and so never engaged.
  moment_loss <- function(par, m2, m3, S) {
    eqs <- moment_equations(par, m2, m3, S)
    if (any(!is.finite(eqs))) {
      return(1e10)
    }
    sum((eqs / c(m2, m2^1.5))^2)
  }
  # two parameters and no shape parameter, so a short start grid suffices
  fit_lindley_mom <- NULL
  for (sp in list(
    c(varu_init, varv_init),
    c(0.5 * m2, 0.5 * m2),
    c(0.8 * m2, 0.2 * m2)
  )) {
    f <- tryCatch(
      stats::optim(
        par = c(log(sp[1]), log(sp[2])),
        fn = moment_loss,
        m2 = m2,
        m3 = m3,
        S = S,
        method = "BFGS",
        control = list(maxit = 500, reltol = 1e-12)
      ),
      error = function(e) NULL
    )
    if (!is.null(f) && is.finite(f$value)) {
      if (is.null(fit_lindley_mom) || f$value < fit_lindley_mom$value) {
        fit_lindley_mom <- f
      }
    }
  }
  # Checking the convergence code is not enough: a least-squares loss can report
  # success at an absurd log-variance.
  usable <- !is.null(fit_lindley_mom) &&
    all(is.finite(fit_lindley_mom$par)) &&
    all(abs(fit_lindley_mom$par) < 20)
  if (usable) {
    varu <- exp(fit_lindley_mom$par[1])
    varv <- exp(fit_lindley_mom$par[2])
  } else {
    varu <- varu_init
    varv <- varv_init
  }
  # Var(u) = sigma_u^2 * V, not sigma_u^2, so the residual-based proxies
  # divide and multiply by V
  sigma_u <- sqrt(varu)
  V <- (1 + 4 * sigma_u + 2 * sigma_u^2) / (1 + sigma_u)^2
  reg_hetu <- if (nuZUvar == 1) {
    list(coefficients = log(varu))
  } else {
    lm(
      .safe_log_abs((epsiRes^2 - varv) / V) ~ .,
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
      .safe_log_abs(epsiRes^2 - V * varu) ~ .,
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
    # E[u] = sigma_u * (1 + 2 sigma_u) / (1 + sigma_u)
    beta <- c(
      olsObj[1] + S * sigma_u * (1 + 2 * sigma_u) / (1 + sigma_u),
      olsObj[-1]
    )
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, phi))
}

# Conditional mode for Lindley-Normal inefficiency ----------
# The Lindley parameter is reparameterized as theta = 1 / sigma_u.
.lindleynorm_cond_mode_one <- function(
  epsilon,
  sigma_u,
  sigma_v,
  S
) {
  if (
    !is.finite(epsilon) ||
      !is.finite(sigma_u) ||
      !is.finite(sigma_v) ||
      !is.finite(S) ||
      sigma_u <= 0 ||
      sigma_v <= 0
  ) {
    return(NA_real_)
  }
  sigma_v2 <-
    sigma_v^2
  # ------------------------------------------------------------
  # Completion-of-square location
  # mu_star =
  #   -sigma_v^2 / sigma_u
  #   - S epsilon
  # ------------------------------------------------------------
  mu_star <-
    -sigma_v2 / sigma_u - S * epsilon
  # ------------------------------------------------------------
  # Conditional score at u = 0:
  #   l'(0) =
  #     1 + mu_star / sigma_v^2.
  # Strict concavity implies:
  #   l'(0) <= 0  =>  mode = 0.
  # ------------------------------------------------------------
  if (mu_star <= -sigma_v2) {
    return(0)
  }
  # ------------------------------------------------------------
  # Interior mode.
  # The stationary equation is
  #   u^2
  #   + (1 - mu_star) u
  #   - (mu_star + sigma_v^2)
  #   = 0.
  # Because mu_star + sigma_v^2 > 0 here, there is exactly one positive root.
  # Use the rationalized form to avoid cancellation:
  #                2 (mu_star + sigma_v^2)
  # u = ----------
  #       1 - mu_star + sqrt((1 + mu_star)^2 +
  #                          4 sigma_v^2)
  # ------------------------------------------------------------
  b <-
    mu_star +
    sigma_v2
  a <-
    1 -
    mu_star
  root_term <-
    sqrt(
      (1 + mu_star)^2 +
        4 * sigma_v2
    )
  mode <- if (a >= 0) {
    2 * b / (a + root_term)
  } else {
    0.5 * (root_term - a)
  }
  if (!is.finite(mode)) {
    return(NA_real_)
  }
  if (mode < 0) {
    return(0)
  }
  mode
}

# Conditional mode for Lindley-Normal inefficiency
.lindleynorm_cond_mode <- function(
  epsilon,
  sigma_u,
  sigma_v,
  S
) {
  mapply(
    FUN = .lindleynorm_cond_mode_one,
    epsilon = epsilon,
    sigma_u = sigma_u,
    sigma_v = sigma_v,
    MoreArgs = list(
      S = S
    ),
    USE.NAMES = FALSE
  )
}

# Conditional efficiencies estimation ----------
# efficiencies for lindley-normal distribution
clindleynormeff <- function(object, level) {
  s <- .sfacross_eff_setup(object)
  sigma_v <- s$sigma_v
  r <- object$S * s$epsilon / sigma_v
  q <- sigma_v / s$sigma_u
  z <- -(r + q) # = mustar / sigma_v
  lg <- .lg_pnorm(z)
  md <- .mills_residual(z, lg)
  # The regrouped mean uses d = z + phi(z)/Phi(z) and g = 1 + z*d;
  # it avoids subtracting large normal-kernel terms in the left tail.
  kernel <- 1 + sigma_v * md$d
  u <- sigma_v * (md$d + sigma_v * md$g) / kernel
  m <- .lindleynorm_cond_mode(
    epsilon = s$epsilon,
    sigma_u = s$sigma_u,
    sigma_v = sigma_v,
    S = object$S
  )
  if (isTRUE(object$logDepVar)) {
    # Shifting theta by -/+ 1 shifts z by -/+ sigma_v, and the whole
    # Battese-Coelli prefactor exp(-mustar + sigma_v^2 / 2) is exactly
    # .lg_pnorm(z - sigma_v) - .lg_pnorm(z).
    # No large exponential is formed.
    z_minus <- z - sigma_v
    z_plus <- z + sigma_v
    lg_minus <- .lg_pnorm(z_minus)
    lg_plus <- .lg_pnorm(z_plus)
    bc <- .te_bc(z, sigma_v)
    d_minus <- .mills_residual(z_minus, lg_minus)$d
    d_plus <- .mills_residual(z_plus, lg_plus)$d
    res_df <- data.frame(
      u = u,
      m = m,
      teJLMS = exp(-u),
      teBC = bc$teBC * (1 + sigma_v * d_minus) / kernel,
      teMO = exp(-m),
      teBC_reciprocal = bc$teBC_reciprocal * (1 + sigma_v * d_plus) / kernel
    )
  } else {
    predY <- .check_predY(s$predY)
    res_df <- data.frame(
      u = u,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S)
    )
  }
  res_df
}

# Marginal effects on inefficiencies ----------
# Marginal effects on expected inefficiency for lindley-normal distribution
cmarglindleynorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  sigma_u <- exp(0.5 * st$Wu)
  # E[u] = sigma_u * (1 + 2 * sigma_u) / (1 + sigma_u), so
  # dE[u]/dWu = sigma_u * (1 + 4 * sigma_u + 2 * sigma_u^2) / (2 * (1 +
  # sigma_u)^2).
  # An earlier version used sigma_u, which is the derivative of neither.
  .marg_df(
    .marg_block(
      st$delta[-1],
      0.5 *
        sigma_u *
        (1 + sigma_u * (4 + 2 * sigma_u)) /
        (1 + sigma_u)^2,
      colnames(st$uHvar)[-1]
    ),
    "Eu_"
  )
}

# Marginal effects on expected exponential efficiency
cmarglindleynorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object)
  sigma_u <- exp(0.5 * st$Wu)
  # E[exp(-u)] = (1 + 2 * sigma_u) / (1 + sigma_u)^3, so
  # dE[exp(-u)]/dWu = -sigma_u * (1 + 4 * sigma_u) / (2 * (1 + sigma_u)^4).
  # An earlier version used 1 + sigma_u^3 where (1 + sigma_u)^3 was meant, and
  # also read a non-existent alpha parameter.
  .marg_df(
    .marg_block(
      st$delta[-1],
      -0.5 * sigma_u * (1 + 4 * sigma_u) / (1 + sigma_u)^4,
      colnames(st$uHvar)[-1]
    ),
    "Eexpu_"
  )
}

# Marginal effects on inefficiency variance
cmarglindleynorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  sigma_u <- exp(0.5 * st$Wu)
  # Var(u) = sigma_u^2 * (1 + 4 * sigma_u + 2 * sigma_u^2) / (1 + sigma_u)^2, so
  # dVar/dWu = sigma_u^2 * (1 + 6 s + 6 s^2 + 2 s^3) / (1 + sigma_u)^3.
  .marg_df(
    .marg_block(
      st$delta[-1],
      sigma_u^2 *
        (1 + sigma_u * (6 + sigma_u * (6 + 2 * sigma_u))) /
        (1 + sigma_u)^3,
      colnames(st$uHvar)[-1]
    ),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for weighted lindley-normal
# distribution
cmarglindleynorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossLindleynormUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossLindleynormUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# lindley-normal distribution
cpartlindleynorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossLindleynormUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}
