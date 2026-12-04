################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: rayleigh - normal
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
# f_U(u) = u*exp(-u^2/(2*sigma_u^2))/sigma_u^2, with sigma_u > 0.
# sigma_u is the Rayleigh scale, rather than the standard deviation of U.

# Moments and special cases
# E[U] = sigma_u*sqrt(pi/2).
# Var(U) = sigma_u^2*(4 - pi)/2.
# The matching Weibull has k = 2 and scale sqrt(2)*sigma_u.
# The matching Nakagami has m = 1 and scale sqrt(2)*sigma_u.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for rayleigh-normal distribution
craynormlike <- function(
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
  # Intermediate operations for log-likelihood
  Wu <- drop(uHvar %*% delta)
  Wv <- drop(vHvar %*% phi)
  epsilon <- Yvar - drop(Xvar %*% beta)
  log_sigma_sq <- .logspace_add(Wu, Wv) # log-scale to avoid overflow of Su + Sv
  sigma_sq <- exp(log_sigma_sq)
  r_u <- plogis(Wu - Wv) # = Su / sigma_sq
  r_v <- plogis(Wv - Wu) # = Sv / sigma_sq
  log_sigmastar <- 0.5 * (Wu + Wv - log_sigma_sq) # log-scale: Su * Sv overflows
  sigmastar <- exp(log_sigmastar)
  mustar <- -r_u * S * epsilon
  z <- mustar / sigmastar
  log_Phi_z <- pnorm(z, log.p = TRUE)
  log_phi_z <- -.HALF_LOG2PI - 0.5 * z^2
  # G / sigmastar = phi(z) + z * Phi(z).
  # The two terms cancel to order 1/z^2, and both underflow to 0 past
  # z = -38, so below -25 use the asymptotic
  # expansion phi(z) * (1/z^2 - 3/z^4 + 15/z^6 - 105/z^8 + 945/z^10).
  log_h <- numeric(length(z))
  tail <- z < -25
  if (any(!tail)) {
    ok <- !tail
    log_h[ok] <- log(exp(log_phi_z[ok]) + z[ok] * exp(log_Phi_z[ok]))
  }
  if (any(tail)) {
    zz <- z[tail]
    log_h[tail] <- .lg_h1(zz) - 0.5 * zz^2
  }
  log_G <- log_sigmastar + log_h
  scaled_epsilon_sq <- (epsilon * exp(-0.5 * log_sigma_sq))^2
  # Observations log-likelihood
  # -(S * epsilon)^2 / (2 * Sv) + 0.5 * z^2 collapses exactly to
  # -0.5 * epsilon^2 / sigma_sq;
  # keeping the two pieces separate subtracts two numbers of order 1e8 to land
  # on a result of order 1e2.
  # Use the quadratic identity before evaluating the left-tail kernel.
  # This prevents the Wu derivative from subtracting terms of size q^2.
  q <- S * epsilon * exp(-Wv / 2)
  prefactor <- -Wu - Wv / 2 + 2 * log_sigmastar
  ll <- prefactor - 0.5 * scaled_epsilon_sq + log_h
  neg <- z < 0
  ll[neg] <- prefactor[neg] - q[neg]^2 / 2 + .lg_h1(z[neg])
  if (!gradient) {
    return(.finish(ll, NULL, wHvar))
  }
  # Fisher's identity expresses both scale scores through posterior moments.
  # Center the noise moment at the completed-square location on z >= 0.
  ku <- exp((Wv - log_sigma_sq) / 2) # sigmastar / sigma_u
  kv <- exp((Wu - log_sigma_sq) / 2) # sigmastar / sigma_v
  m1 <- .h1_mean_ratio(z)
  m2 <- .h1_second_ratio(z)
  score_beta_index <- S * (q + kv * m1) * exp(-Wv / 2)
  score_Wu <- -1 + 0.5 * ku^2 * m2
  score_Wv <- -0.5 + 0.5 * (q^2 + 2 * q * kv * m1 + kv^2 * m2)
  pos <- !neg
  if (any(pos)) {
    a <- 1 / (z[pos] + .mills(z[pos]))
    centered_v <- S *
      (epsilon[pos] * exp(-log_sigma_sq[pos] / 2)) *
      ku[pos] +
      kv[pos] * a
    score_beta_index[pos] <- S * centered_v * exp(-Wv[pos] / 2)
    score_Wu[pos] <- -1 +
      0.5 *
        ((ku[pos] * z[pos])^2 +
          ku[pos]^2 * (2 + z[pos] * a))
    score_Wv[pos] <- -0.5 +
      0.5 *
        (centered_v^2 +
          kv[pos]^2 * (2 - z[pos] * a - a^2))
  }
  # Gradient
  score <- cbind(Xvar * score_beta_index, uHvar * score_Wu, vHvar * score_Wv)
  .finish(ll, score, wHvar)
}

# starting value for the log-likelihood ----------
# starting values for rayleigh-normal distribution The inefficiency scale
# squared is floored at 1e-8 times the second
#   residual moment for initialization, including zero sample skewness.
#   This floor and the existing wrong-sign fallback are heuristics, not
#   constraints on maximum likelihood.
#   Zero or non-finite second moments cause an error.
cstraynorm <- function(olsObj, epsiRes, nuZUvar, nvZVvar, uHvar, vHvar, S) {
  if (!length(epsiRes) || any(!is.finite(epsiRes))) {
    stop(
      "OLS residuals must be a nonempty finite numeric vector",
      call. = FALSE
    )
  }
  m2 <- mean(epsiRes^2)
  if (!is.finite(m2) || m2 <= 0) {
    stop(
      paste0(
        "Cannot initialize Rayleigh scales from a zero or nonfinite second residual moment; ",
        "supply start values"
      ),
      call. = FALSE
    )
  }
  # Standardizing first avoids squaring the raw third moment or cubing very
  # large residuals.
  # The absolute value retains the existing wrong-sign initialization heuristic;
  # it is not an exact moment solution in that case.
  standardized_m3 <- mean((epsiRes / sqrt(m2))^3)
  varu <- m2 *
    (abs(standardized_m3) /
      (sqrt(pi / 2) * (pi - 3)))^(2 / 3)
  varu <- max(varu, 1e-8 * m2)
  if (m2 <= ((4 - pi) / 2) * varu) {
    varv <- max(0.05 * m2, abs(m2 - ((4 - pi) / 2) * varu))
  } else {
    varv <- m2 - ((4 - pi) / 2) * varu
  }
  # dep_u <- 1 / 2 * log(((epsiRes^2 - varv) * 2 / (4 - pi))^2)
  # dep_v <- 1 / 2 * log((epsiRes^2 - (4 - pi / 2) * varu)^2)
  reg_hetu <- if (nuZUvar == 1) {
    list(coefficients = log(varu))
  } else {
    lm(
      .safe_log_abs((epsiRes^2 - varv) * 2 / (4 - pi)) ~ .,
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
      .safe_log_abs(epsiRes^2 - ((4 - pi) / 2) * varu) ~ .,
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
    beta <- c(olsObj[1] + S * sqrt(varu) * sqrt(pi / 2), olsObj[-1])
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, phi))
}

# Ray mean ratio ----------
# E[u | eps] / sigmastar for the Rayleigh conditional law, i.e. h2 / h1 with
# h1 = phi(z) + z * Phi(z) and h2 = (z^2 + 1) * Phi(z) + z * phi(z).
# Both cancel in the left tail;
# the series below is their asymptotic ratio.
.ray_mean_ratio <- function(z) .h1_mean_ratio(z)

# Conditional efficiencies estimation ----------
# efficiencies for rayleigh-normal distribution
craynormeff <- function(object, level) {
  s <- .sfacross_eff_setup(object, star = TRUE)
  mustar <- -s$r_u * object$S * s$epsilon
  ratio <- mustar / s$sigmastar
  # conditional density is proportional to u * dnorm((u - mustar)/sigmastar),
  # so E[u | eps] = sigmastar * h2(ratio) / h1(ratio);
  # both h's cancel in the left tail and .ray_mean_ratio switches to their
  # asymptotic ratio there.
  u <- s$sigmastar * .ray_mean_ratio(ratio)
  # mode solves u^2 - mustar * u - sigmastar^2 = 0 and is always > 0
  half_mu <- mustar / 2
  root_scale <- pmax(abs(half_mu), s$sigmastar)
  root <- root_scale *
    sqrt(
      (half_mu / root_scale)^2 +
        (s$sigmastar / root_scale)^2
    )
  m <- ifelse(
    mustar >= 0,
    half_mu + root,
    s$sigmastar * (s$sigmastar / (root - half_mu))
  )
  if (isTRUE(object$logDepVar)) {
    # E[exp(-u)|eps] = exp(-mustar + s^2/2) * h1(r - s) / h1(r), which is
    # exp(log J1(r-s)-log J1(r)).
    # The supplied shift is retained analytically in .h1_log_moment, including
    # when r-s and r round to the same number.
    data.frame(
      u = u,
      teJLMS = exp(-u),
      teBC = exp(.h1_log_moment(ratio, s$sigmastar, -1)),
      m = m,
      teMO = exp(-m),
      teBC_reciprocal = exp(.h1_log_moment(ratio, s$sigmastar, 1))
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

# Marginal effects on inefficiencies ----------
# Marginal effects on expected inefficiency for rayleigh-normal distribution
cmargraynorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  # E[u] = sigma_u * sqrt(pi / 2)
  .marg_df(
    .marg_block(
      st$delta[-1],
      exp(st$Wu / 2) * 0.5 * sqrt(pi / 2),
      colnames(st$uHvar)[-1]
    ),
    "Eu_"
  )
}

# Marginal effects on expected exponential efficiency
cmargraynorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object)
  sigma_u <- exp(st$Wu / 2)
  # dE[exp(-u)]/dWu = sqrt(2*pi) * exp(s^2/2) *
  #   (0.5*s^2*phi(s) - 0.5*s*(1+s^2)*Phi(-s)).
  # exp(s^2/2)*phi(s) is 1/sqrt(2*pi) exactly and exp(s^2/2)*Phi(-s) is
  # exp(.lg_pnorm(-s)), so the overflowing exp(s^2/2) never appears alone.
  .marg_df(
    .marg_block(
      st$delta[-1],
      0.5 *
        sigma_u^2 -
        0.5 *
          sqrt(2 * pi) *
          sigma_u *
          (1 + sigma_u^2) *
          exp(.lg_pnorm(-sigma_u)),
      colnames(st$uHvar)[-1]
    ),
    "Eexpu_"
  )
}

# Marginal effects on inefficiency variance
cmargraynorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  # Var(u) = sigma_u^2 * (4 - pi) / 2
  .marg_df(
    .marg_block(
      st$delta[-1],
      exp(st$Wu) * (4 - pi) / 2,
      colnames(st$uHvar)[-1]
    ),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for rayleigh-normal distribution
cmargraynorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossRayleighUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossRayleighUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# rayleigh-normal distribution
cpartraynorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossRayleighUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}
