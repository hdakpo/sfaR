################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: truncated skewed laplace - normal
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
# f_U(u) = (1 + lambda)*exp(-w)*(2 - exp(-lambda*w)) /
#          [(1 + 2*lambda)*sigma_u].
# Parameters satisfy sigma_u > 0 and lambda > 0.
# sigma_u is a scale parameter, rather than the standard deviation of U.
# Gamma denotes the gamma function.

# Moments and special cases 
# For raw moment M_r = E[U^r] and r > -1,
# M_r = sigma_u^r*Gamma(r + 1)*(1 + lambda)/(1 + 2*lambda) *
#       [2 - (1 + lambda)^(-r - 1)].
# E[U] = M_1 and Var(U) = M_2 - M_1^2.
# Both lambda decreasing to zero and lambda tending to infinity give
# exponential inefficiency at the same scale.

# Links and parameter order 
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_lambda.
# lambda = exp(log_lambda).
# Shape parameters are common across observations.

# Numerical representation 
# The prior is a positive mixture of exponential and weighted exponential.
# The weights are (1 + lambda)/(1 + 2*lambda) and lambda/(1 + 2*lambda).
# The weighted-exponential component has alpha = lambda and the same scale.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for truncated skewed laplace-normal distribution
ctslnormlike <- function(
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
  beta <- parm[seq_len(nXvar)]
  Wu <- drop(uHvar %*% parm[nXvar + seq_len(nuZUvar)])
  Wv <- drop(vHvar %*% parm[nXvar + nuZUvar + seq_len(nvZVvar)])
  epsilon <- Yvar - drop(Xvar %*% beta)
  log_lambda <- parm[nXvar + nuZUvar + nvZVvar + 1L]
  # Exact positive prior mixture: p_E=(1+lambda)/(1+2lambda),
  # p_WE=lambda/(1+2lambda).
  # The WE component has alpha=lambda.
  ld1 <- .logspace_add(0, log_lambda)
  ld2 <- .logspace_add(0, log(2) + log_lambda)
  lp <- ld1 - ld2
  lw <- log_lambda - ld2
  e <- .tsl_exp_state(Wu, Wv, epsilon, S)
  we <- cwexponormlike(
    parm,
    nXvar,
    nuZUvar,
    nvZVvar,
    Yvar,
    Xvar,
    uHvar,
    vHvar,
    rep(1, length(Yvar)),
    S,
    gradient
  )
  ll <- .logspace_add(lp + e$ll, lw + as.numeric(we))
  if (!gradient) {
    return(.finish(ll, NULL, wHvar))
  }
  pe <- exp(lp + e$ll - ll)
  pw <- exp(lw + as.numeric(we) - ll)
  dlp <- -exp(log_lambda - ld1 - ld2)
  dlw <- exp(-ld2)
  se <- cbind(Xvar * e$beta, uHvar * e$Wu, vHvar * e$Wv, dlp)
  sw <- attr(we, "gradient")
  sw[, ncol(sw)] <- sw[, ncol(sw)] + dlw
  .finish(ll, pe * se + pw * sw, wHvar)
}

# starting value for the log-likelihood ----------
# starting values for truncated skewed laplace-normal distribution
csttslnorm <- function(olsObj, epsiRes, nuZUvar, uHvar, nvZVvar, vHvar, S) {
  if (!length(epsiRes) || any(!is.finite(epsiRes))) {
    stop(
      "OLS residuals must be a nonempty finite numeric vector",
      call. = FALSE
    )
  }
  residual_m2 <- mean(epsiRes^2)
  if (!is.finite(residual_m2) || residual_m2 <= 0) {
    stop(
      paste0(
        "Cannot initialize TSL scales from a zero or nonfinite second residual moment; ",
        "rescale or supply starts"
      ),
      call. = FALSE
    )
  }
  # Solve in residual-standard-deviation units;
  # absolute bounds on log variances must not depend on response measurement
  # units.
  standardized <- epsiRes / sqrt(residual_m2)
  m2 <- 1
  m3 <- mean(standardized^3)
  m4 <- mean(standardized^4)
  if (any(!is.finite(c(m3, m4)))) {
    stop(
      paste0(
        "Non-finite standardized residual moments; ",
        "rescale or supply starts"
      ),
      call. = FALSE
    )
  }
  # exponential-case approximation: mu3(u) = sigma_u^3 * C3(lambda) and
  # C3 is near 2 for moderate lambda, which is the exponential value
  if (S * m3 > 0) {
    varu_init <- (abs((-S * m3 / 2)))^(2 / 3)
  } else {
    varu_init <- (-S * m3 / 2)^(2 / 3)
  }
  varu_init <- max(varu_init, 1e-4 * m2)
  if (m2 <= varu_init) {
    varv_init <- max(0.05 * m2, abs(m2 - varu_init))
  } else {
    varv_init <- m2 - varu_init
  }
  # Moment equation function for truncated skewed-Laplace
  moment_equations_tsl <- function(par, m2, m3, m4, S) {
    # par = (log_lambda, log_sig2_u, log_sig2_v)
    log_lambda <- par[1]
    log_sig2_u <- par[2]
    log_sig2_v <- par[3]
    lambda <- exp(log_lambda)
    sig2_u <- exp(log_sig2_u)
    sig2_v <- exp(log_sig2_v)
    shape <- .tsl_constants(lambda)
    C2 <- shape$C2
    C3 <- shape$C3
    C4 <- shape$C4
    # theoretical moments
    m2_model <- sig2_v + sig2_u * C2
    m3_model <- -S^3 * sig2_u^(3 / 2) * C3
    m4_model <- 3 * sig2_v^2 + 6 * sig2_v * sig2_u * C2 + sig2_u^2 * C4
    c(
      m2_model - m2,
      m3_model - m3,
      m4_model - m4
    )
  }
  # Least-squares loss.
  # The three equations carry units of sigma^2, sigma^3 and sigma^4, so each is
  # divided by the matching power of the second sample moment to make the loss
  # dimensionless.
  moment_loss_tsl <- function(par, m2, m3, m4, S) {
    eqs <- moment_equations_tsl(par, m2, m3, m4, S)
    if (any(!is.finite(eqs))) {
      return(1e10)
    }
    sum((eqs / c(m2, m2^1.5, m2^2))^2)
  }
  # lambda is the weakly identified direction, and the variance split matters
  # when it is large, so start from several of each
  starts <- list()
  for (ll in c(-1.5, -0.5, 0, 0.75, 1.5)) {
    for (sp in list(
      c(varu_init, varv_init),
      c(0.5 * m2, 0.5 * m2),
      c(0.8 * m2, 0.2 * m2)
    )) {
      starts[[length(starts) + 1L]] <- c(ll, log(sp[1]), log(sp[2]))
    }
  }
  fit_tsl_mom <- NULL
  for (s0 in starts) {
    f <- tryCatch(
      stats::optim(
        par = s0,
        fn = moment_loss_tsl,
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
      if (is.null(fit_tsl_mom) || f$value < fit_tsl_mom$value) {
        fit_tsl_mom <- f
      }
    }
  }
  # Accept only estimates usable as starting values.
  # Testing the convergence code is not enough: a least-squares loss can report
  # success at an absurd log-variance.
  # log_lambda is bounded more tightly than the variances --
  # exp(15) is already close to the exponential shape limit.
  usable <- !is.null(fit_tsl_mom) &&
    all(is.finite(fit_tsl_mom$par)) &&
    abs(fit_tsl_mom$par[1]) < 15 &&
    all(abs(fit_tsl_mom$par[2:3]) < 20)
  if (usable) {
    log_lambda <- fit_tsl_mom$par[1] # par[1] IS log_lambda;
    # do not exp() here
    varu <- exp(fit_tsl_mom$par[2])
    varv <- exp(fit_tsl_mom$par[3])
  } else {
    log_lambda <- 0
    varu <- varu_init
    varv <- varv_init
  }
  varu <- residual_m2 * varu
  varv <- residual_m2 * varv
  lambda <- exp(log_lambda)
  C2 <- .tsl_constants(lambda)$C2
  reg_hetu <- if (nuZUvar == 1) {
    list(coefficients = log(varu))
  } else {
    lm(
      .safe_log_abs((epsiRes^2 - varv) / C2) ~ .,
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
      .safe_log_abs(epsiRes^2 - C2 * varu) ~ .,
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
    # E[u] = sigma_u * (1 + 4*lambda + 2*lambda^2)/((1+lambda)(1+2*lambda))
    beta <- c(
      olsObj[1] +
        S *
          sqrt(varu) *
          .tsl_constants(lambda)$C1,
      olsObj[-1]
    )
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, phi, log_lambda = log_lambda))
}

# Conditional mode tsl ----------
# Conditional mode for truncated skewed Laplace inefficiency
.tslaplace_cond_mode_one <- function(
  epsilon,
  sigma_u,
  sigma_v,
  lambda,
  S
) {
  if (
    !is.finite(epsilon) ||
      !is.finite(sigma_u) ||
      !is.finite(sigma_v) ||
      !is.finite(lambda) ||
      !is.finite(S) ||
      sigma_u <= 0 ||
      sigma_v <= 0 ||
      lambda < 0
  ) {
    return(NA_real_)
  }
  # Work in t=u/sigma_v;
  # no squared scale is needed for the boundary test.
  r <- sigma_v / sigma_u
  a <- S * epsilon / sigma_v + r
  k <- lambda * r
  if (!is.finite(a) || !is.finite(k)) {
    return(NA_real_)
  }
  if (k <= a) {
    return(0)
  }
  if (k == 0) {
    return(-sigma_v * a)
  }
  logk <- log(k)
  if (a < 0) {
    x0 <- exp(logk + log(-a))
    if (
      !is.finite(x0) ||
        (x0 > 50 &&
          logk - log(-a) - x0 - log(2 - exp(-x0)) <
            log(.Machine$double.eps / 4))
    ) {
      return(-sigma_v * a)
    }
  }
  equation <- function(coord) {
    if (a >= 0) {
      logt <- coord
      logd <- .logspace_add(logt, log(a))
    } else {
      logd <- coord
      logt <- .logspace_add(log(-a), logd)
    }
    kt <- exp(logk + logt)
    logd + kt + log1p(-expm1(-kt)) - logk
  }
  # For a>=0, t <= k-a;
  # for a<0, the excess t+a <= k.
  upper <- if (a >= 0) log(k - a) else logk
  if (equation(upper) <= 0) {
    t <- if (a >= 0) exp(upper) else exp(.logspace_add(log(-a), upper))
    return(sigma_v * t)
  }
  step <- 1
  lower <- upper - step
  while (equation(lower) > 0 && step < 4096) {
    step <- step * 2
    lower <- upper - step
  }
  if (equation(lower) > 0) {
    return(NA_real_)
  }
  root <- uniroot(
    equation,
    c(lower, upper),
    tol = .Machine$double.eps^.75,
    maxiter = 1000L
  )$root
  t <- if (a >= 0) exp(root) else exp(.logspace_add(log(-a), root))
  sigma_v * t
}

# Conditional mode for truncated skewed Laplace inefficiency
.tslaplace_cond_mode <- function(
  epsilon,
  sigma_u,
  sigma_v,
  lambda,
  S
) {
  mapply(
    FUN = .tslaplace_cond_mode_one,
    epsilon = epsilon,
    sigma_u = sigma_u,
    sigma_v = sigma_v,
    MoreArgs = list(
      lambda = lambda,
      S = S
    ),
    USE.NAMES = FALSE
  )
}

# Conditional efficiencies estimation ----------
# efficiencies for truncated skewed laplace-normal distribution
ctslnormeff <- function(object, level) {
  st <- .sfacross_eff_setup(object)
  log_lambda <- object$mlParam[
    object$nXvar + object$nuZUvar + object$nvZVvar + 1L
  ]
  lambda <- exp(log_lambda)
  e <- .tsl_exp_state(st$Wu, st$Wv, st$epsilon, object$S)
  we <- cwexponormeff(object, level)
  # Obtain component density weights without applying observation weights.
  wu <- cwexponormlike(
    object$mlParam,
    object$nXvar,
    object$nuZUvar,
    object$nvZVvar,
    st$mm$Yvar,
    st$mm$Xvar,
    st$mm$uHvar,
    st$mm$vHvar,
    rep(1, length(st$epsilon)),
    object$S,
    FALSE
  )
  ld2 <- .logspace_add(0, log(2) + log_lambda)
  le <- .logspace_add(0, log_lambda) - ld2 + e$ll
  lw <- log_lambda - ld2 + as.numeric(wu)
  ll <- .logspace_add(le, lw)
  pe <- exp(le - ll)
  pw <- exp(lw - ll)
  u <- pe * e$u + pw * we$u
  m <- .tslaplace_cond_mode(
    st$epsilon,
    st$sigma_u,
    st$sigma_v,
    lambda,
    object$S
  )
  if (isTRUE(object$logDepVar)) {
    bc <- exp(.logspace_add(
      le - ll + .tsl_exp_log_moment(e$z, st$sigma_v, -1),
      lw - ll + log(we$teBC)
    ))
    rc <- exp(.logspace_add(
      le - ll + .tsl_exp_log_moment(e$z, st$sigma_v, 1),
      lw - ll + log(we$teBC_reciprocal)
    ))
    data.frame(
      u = u,
      m = m,
      teJLMS = exp(-u),
      teBC = bc,
      teMO = exp(-m),
      teBC_reciprocal = rc
    )
  } else {
    predY <- .check_predY(st$predY)
    data.frame(
      u = u,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S)
    )
  }
}

# Marginal effects on inefficiencies ----------
# marginal impact on efficiencies for truncated skewed laplace-normal
# distribution
cmargtslnorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  C1 <- .tsl_constants(.sfa_first_shape(object))$C1
  .marg_df(
    .marg_block(st$delta[-1] * .5 * C1, exp(st$Wu / 2), colnames(st$uHvar)[-1]),
    "Eu_"
  )
}

# Marginal effects on the unconditional Laplace transform E[exp(-U)]
cmargtslnorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object)
  t <- .tsl_constants(.sfa_first_shape(object))$t
  su <- exp(st$Wu / 2)
  a <- 1 / (1 + su)
  b <- t / (1 + su * t)
  derivative <- (-(su * a) * a + .5 * (su * b) * b) / (2 - t)
  .marg_df(
    .marg_block(st$delta[-1], derivative, colnames(st$uHvar)[-1]),
    "Eexpu_"
  )
}

# Marginal effects on the unconditional variance Var(U)
cmargtslnorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  C2 <- .tsl_constants(.sfa_first_shape(object))$C2
  .marg_df(
    .marg_block(st$delta[-1] * C2, exp(st$Wu), colnames(st$uHvar)[-1]),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for truncated skewed
# laplace-normal distribution
cmargtslnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossTslnormUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossTslnormUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# truncated skewed laplace-normal distribution
cparttslnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossTslnormUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}

# Stable shape constants for positive truncated skewed Laplace
.tsl_constants <- function(lambda) {
  t <- 1 / (1 + lambda)
  den <- 2 - t
  raw <- factorial(1:4) * (2 - t^(2:5)) / den
  mu <- raw[1]
  list(
    t = t,
    C1 = mu,
    C2 = raw[2] - mu^2,
    C3 = raw[3] - 3 * raw[2] * mu + 2 * mu^3,
    C4 = raw[4] - 4 * raw[3] * mu + 6 * raw[2] * mu^2 - 3 * mu^4
  )
}

# Exponential-normal state for the positive TSL mixture
.tsl_exp_state <- function(Wu, Wv, epsilon, S) {
  r <- exp((Wv - Wu) / 2)
  isv <- exp(-Wv / 2)
  q <- S * epsilon * isv
  z <- -(q + r)
  lg <- .lg_pnorm(z)
  mills <- exp(-.HALF_LOG2PI - lg)
  d <- .mills_residual(z, lg)$d
  core <- lg - q^2 / 2
  positive <- z >= 0
  core[positive] <- pnorm(z[positive], log.p = TRUE) +
    r[positive] * (q[positive] + r[positive] / 2)
  beta <- S * (q + d) * isv
  noise <- -.5 + .5 * (q^2 + 2 * q * d + d * .h1_mean_ratio(z))
  beta[positive] <- S * (mills[positive] - r[positive]) * isv[positive]
  noise[positive] <- .5 *
    ((mills[positive] - r[positive])^2 -
      mills[positive] * d[positive])
  list(
    ll = -Wu / 2 + core,
    u = exp(Wv / 2) * d,
    beta = beta,
    Wu = -.5 + .5 * r * d,
    Wv = noise,
    z = z
  )
}

# Log exponential moment for an exponential-normal posterior
.tsl_exp_log_moment <- function(z, sd, sign) {
  sd <- rep_len(sd, length(z))
  h <- sign * sd
  out <- numeric(length(z))
  close <- abs(h) <= (1 + abs(z)) / 8
  if (any(close)) {
    a <- z[close]
    shift <- h[close]
    value <- numeric(length(a))
    for (j in seq_along(.sfa_gl8$x)) {
      node <- a + shift * .sfa_gl8$x[j]
      value <- value + .sfa_gl8$w[j] * .mills_residual(node)$d
    }
    out[close] <- shift * value
  }
  positive <- !close & z >= 0 & z + h >= 0
  out[positive] <- h[positive] *
    (z[positive] + h[positive] / 2) +
    pnorm(z[positive] + h[positive], log.p = TRUE) -
    pnorm(z[positive], log.p = TRUE)
  rest <- !(close | positive)
  out[rest] <- .lg_pnorm(z[rest] + h[rest]) - .lg_pnorm(z[rest])
  out
}
