################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: exponential - normal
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
# f_U(u) = exp(-u/sigma_u)/sigma_u, with sigma_u > 0.
# sigma_u is both the mean and standard deviation of U.
# Its rate is 1/sigma_u.

# Moments and special cases
# E[U] = sigma_u.
# Var(U) = sigma_u^2.
# This is gamma at P = 1 or Weibull at k = 1, using the same scale.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for exponential-normal distribution
cexponormlike <- function(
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
  inv_sigma_u <- exp(-0.5 * Wu)
  inv_sigma_v <- exp(-0.5 * Wv)
  sigma_ratio <- inv_sigma_u / inv_sigma_v # = sigma_v / sigma_u, saves an exp()
  eps_su <- S * epsilon * inv_sigma_u
  eps_sv <- S * epsilon * inv_sigma_v
  z <- -eps_sv - sigma_ratio
  log_Phi_z <- pnorm(z, log.p = TRUE)
  lg_z <- .lg_pnorm(z, log_Phi_z) # 0.5 * z^2 + log Phi(z), stable in the tail
  sigma_ratio_sq <- sigma_ratio^2
  # Observations log-likelihood Two algebraically identical forms.
  # For z >= 0 the direct form has no cancellation;
  # for z < 0 the log_Phi_z term is large and negative while eps_su + 0.5 *
  # sigma_ratio_sq is large and positive, so we use the
  # rearrangement eps_su + 0.5 * sigma_ratio_sq + log Phi(z) = lg_z - 0.5 *
  # eps_sv^2.
  ll_core <- log_Phi_z + eps_su + 0.5 * sigma_ratio_sq
  neg <- z < 0
  if (any(neg)) {
    ll_core[neg] <- lg_z[neg] - 0.5 * eps_sv[neg]^2
  }
  ll <- -0.5 * Wu + ll_core
  if (!gradient) {
    return(.finish(ll, NULL, wHvar))
  }
  # Intermediate operations for gradient
  mills <- exp(-.HALF_LOG2PI - lg_z) # phi(z) / Phi(z), reusing lg_z
  score_beta_index <- S * (mills * inv_sigma_v - inv_sigma_u)
  score_Wu <- -0.5 -
    0.5 * eps_su -
    0.5 * sigma_ratio_sq +
    0.5 * mills * sigma_ratio
  score_Wv <- 0.5 * sigma_ratio_sq + 0.5 * mills * (eps_sv - sigma_ratio)
  # Gradient
  score <- cbind(Xvar * score_beta_index, uHvar * score_Wu, vHvar * score_Wv)
  .finish(ll, score, wHvar)
}

# starting value for the log-likelihood ----------
# starting values for exponential-normal distribution
cstexponorm <- function(olsObj, epsiRes, nuZUvar, nvZVvar, uHvar, vHvar, S) {
  m2 <- sum(epsiRes^2) / length(epsiRes)
  m3 <- sum(epsiRes^3) / length(epsiRes)
  if (S * m3 > 0) {
    varu <- abs(-S * m3 / 2)^(2 / 3)
  } else {
    varu <- (-S * m3 / 2)^(2 / 3)
  }
  if (m2 < varu) {
    varv <- max(0.05 * m2, abs(m2 - varu))
  } else {
    varv <- m2 - varu
  }
  # dep_u <- 1 / 2 * log((epsiRes^2 - varv)^2)
  # dep_v <- 1 / 2 * log((epsiRes^2 - varu)^2)
  reg_hetu <- if (nuZUvar == 1) {
    list(coefficients = log(varu))
  } else {
    lm(
      .safe_log_abs((epsiRes^2 - varv)) ~ .,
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
      .safe_log_abs((epsiRes^2 - varu)) ~ .,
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
    beta <- c(olsObj[1] + S * sqrt(varu), olsObj[-1])
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, phi))
}

# Conditional efficiencies estimation ----------
# efficiencies for exponential-normal distribution
cexponormeff <- function(object, level) {
  s <- .sfacross_eff_setup(object, star = FALSE)
  # conditional law is N+(mustar, sigma_v^2): the truncation sd is sigma_v
  mustar <- -object$S * s$epsilon - exp(s$Wv - s$Wu / 2)
  ratio <- mustar / s$sigma_v
  log_pratio <- pnorm(ratio, log.p = TRUE)
  u <- s$sigma_v * .mills_residual(ratio, .lg_pnorm(ratio, log_pratio))$d
  bnd <- .u_bounds(mustar, s$sigma_v, log_pratio, level)
  m <- pmax(mustar, 0)
  if (isTRUE(object$logDepVar)) {
    bc <- .te_bc(ratio, s$sigma_v, log_pratio)
    data.frame(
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
    data.frame(
      u = u,
      uLB = bnd$uLB,
      uUB = bnd$uUB,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S)
    )
  }
}

# Marginal effects on inefficiencies ----------
# Marginal effects on expected inefficiency for exponential-normal distribution
cmargexponorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  # E[u] = sigma_u;
  # dE/dWu = 0.5 * sigma_u
  .marg_df(
    .marg_block(st$delta[-1] / 2, exp(st$Wu / 2), colnames(st$uHvar)[-1]),
    "Eu_"
  )
}

# Marginal effects on expected exponential efficiency
cmargexponorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object)
  sigma_u <- exp(st$Wu / 2)
  # E[exp(-u)] = 1 / (1 + sigma_u)
  .marg_df(
    .marg_block(
      st$delta[-1],
      -0.5 * sigma_u / (1 + sigma_u)^2,
      colnames(st$uHvar)[-1]
    ),
    "Eexpu_"
  )
}

# Marginal effects on inefficiency variance
cmargexponorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  # Var(u) = sigma_u^2
  .marg_df(
    .marg_block(st$delta[-1], exp(st$Wu), colnames(st$uHvar)[-1]),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for exponential-normal
# distribution
cmargexponorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossExponormUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossExponormUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# exponential-normal distribution
cpartexponorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossExponormUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}
