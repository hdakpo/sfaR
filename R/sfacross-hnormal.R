################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: halfnormal - normal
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
# f_U(u) = 2*phi0(u/sigma_u)/sigma_u.
# The parent normal has mean zero and standard deviation sigma_u > 0.
# sigma_u^2 is the parent variance, rather than Var(U).

# Moments and special cases
# E[U] = sigma_u*sqrt(2/pi).
# Var(U) = sigma_u^2*(1 - 2/pi).
# This is truncated-normal or folded-normal inefficiency at location zero.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for halfnormal-normal distribution
chalfnormlike <- function(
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
  log_sigma_sq <- .logspace_add(Wu, Wv) # exp(Wu) + exp(Wv) can overflow
  inv_sigma_sq <- exp(-log_sigma_sq)
  share_u <- plogis(Wu - Wv) # = Su / sigma_sq, exact for any variance ratio
  share_v <- plogis(Wv - Wu) # = Sv / sigma_sq, not 1 - share_u (cancellation)
  a <- exp(0.5 * (Wu - Wv - log_sigma_sq)) # lambda / sigma
  z <- -S * epsilon * a
  log_pnorm_z <- pnorm(z, log.p = TRUE)
  scaled_epsilon_sq <- epsilon^2 * inv_sigma_sq
  # Observations log-likelihood
  ll <- log(2) -
    0.5 * log_sigma_sq -
    .HALF_LOG2PI -
    0.5 * scaled_epsilon_sq +
    log_pnorm_z
  if (!gradient) {
    return(.finish(ll, NULL, wHvar))
  }
  # Intermediate operations for gradient
  mills <- .mills(z, log_pnorm_z) # the raw quotient eventually
  # underflows to 0/0
  score_beta_index <- epsilon * inv_sigma_sq + S * mills * a
  score_Wu <- 0.5 *
    share_u *
    (scaled_epsilon_sq - 1) +
    0.5 * mills * z * share_v
  score_Wv <- 0.5 *
    share_v *
    (scaled_epsilon_sq - 1) -
    0.5 * mills * z * (1 + share_v)
  # Gradient
  score <- cbind(Xvar * score_beta_index, uHvar * score_Wu, vHvar * score_Wv)
  .finish(ll, score, wHvar)
}

# starting value for the log-likelihood ----------
# starting values for halfnormal-normal distribution
csthalfnorm <- function(olsObj, epsiRes, nuZUvar, nvZVvar, uHvar, vHvar, S) {
  m2 <- sum(epsiRes^2) / length(epsiRes)
  m3 <- sum(epsiRes^3) / length(epsiRes)
  ## Coelli (1995) suggests 0.05 for gamma when wrong sign
  if (S * m3 > 0) {
    varu <- (abs(S * m3 * sqrt(pi / 2) / (1 - 4 / pi)))^(2 / 3)
  } else {
    varu <- (S * m3 * sqrt(pi / 2) / (1 - 4 / pi))^(2 / 3)
  }
  if (m2 < (pi - 2) / pi * varu) {
    varv <- max(0.05 * m2, abs(m2 - (1 - 2 / pi) * varu))
  } else {
    varv <- m2 - (1 - 2 / pi) * varu
  }
  # dep_u <- .safe_log_abs((epsiRes^2 - varv) * pi / (pi - 2))
  # dep_v <- .safe_log_abs(epsiRes^2 - (1 - 2 / pi) * varu)
  # dep_u <- 1 / 2 * log(((epsiRes^2 - varv) * pi / (pi - 2))^2)
  # dep_v <- 1 / 2 * log((epsiRes^2 - (1 - 2 / pi) * varu)^2)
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
  delta <- coefficients(reg_hetu)
  names(delta) <- paste0("Zu_", colnames(uHvar))
  phi <- coefficients(reg_hetv)
  names(phi) <- paste0("Zv_", colnames(vHvar))
  if (isTRUE(names(olsObj)[1] == "(Intercept)")) {
    beta <- c(olsObj[1] + S * sqrt(varu * 2 / pi), olsObj[-1])
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, phi))
}

# Conditional efficiencies estimation ----------
# efficiencies for halfnormal-normal distribution
chalfnormeff <- function(object, level) {
  s <- .sfacross_eff_setup(object, star = TRUE)
  mustar <- -s$r_u * object$S * s$epsilon
  ratio <- mustar / s$sigmastar
  log_pratio <- pnorm(ratio, log.p = TRUE)
  u <- s$sigmastar * .mills_residual(ratio, .lg_pnorm(ratio, log_pratio))$d
  bnd <- .u_bounds(mustar, s$sigmastar, log_pratio, level)
  uLB <- bnd$uLB
  uUB <- bnd$uUB
  m <- pmax(mustar, 0)
  if (isTRUE(object$logDepVar)) {
    bc <- .te_bc(ratio, s$sigmastar, log_pratio)
    res <- data.frame(
      u = u,
      uLB = uLB,
      uUB = uUB,
      teJLMS = exp(-u),
      m = m,
      teMO = exp(-m),
      teBC = bc$teBC,
      teBCLB = exp(-uUB),
      teBCUB = exp(-uLB),
      teBC_reciprocal = bc$teBC_reciprocal
    )
  } else {
    predY <- .check_predY(s$predY)
    res <- data.frame(
      u = u,
      uLB = uLB,
      uUB = uUB,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S)
    )
  }
  res
}

# Marginal effects on inefficiencies ----------
# marginal impact on E[u] for halfnormal-normal distribution
cmarghalfnorm_Eu <- function(object) {
  st <- .marg_u_setup(object, has_mu = FALSE)
  # E[u] = sigma_u * sqrt(2 / pi);
  # dE/dWu = 0.5 * that = sigma_u * dnorm(0)
  .marg_df(
    .marg_block(
      st$delta[-1],
      exp(st$Wu / 2) / sqrt(2 * pi),
      colnames(st$uHvar)[-1]
    ),
    "Eu_"
  )
}

# marginal impact on E[exp(-u)] for halfnormal-normal distribution
cmarghalfnorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object, has_mu = FALSE)
  sigma_u <- exp(st$Wu / 2)
  # E[exp(-u)] = 2 * exp(s^2/2) * Phi(-s).
  # The factor exp(s^2/2) * Phi(-s) is exp(.lg_pnorm(-s));
  # written as exp(0.5*s^2) * (1 - pnorm(s)) it becomes
  # Inf * 0 = NaN once s exceeds about 27.
  # Likewise exp(s^2/2) * dnorm(s) is exactly 1 / sqrt(2 * pi), so no large
  # factor survives.
  .marg_df(
    .marg_block(
      st$delta[-1],
      sigma_u^2 * exp(.lg_pnorm(-sigma_u)) - sigma_u / sqrt(2 * pi),
      colnames(st$uHvar)[-1]
    ),
    "Eexpu_"
  )
}

# marginal impact on V[u] for halfnormal-normal distribution
cmarghalfnorm_Vu <- function(object) {
  st <- .marg_u_setup(object, has_mu = FALSE)
  # Var(u) = sigma_u^2 * (1 - 2 / pi), and (dnorm(0) / pnorm(0))^2 == 2 / pi
  .marg_df(
    .marg_block(
      st$delta[-1],
      exp(st$Wu) * (1 - 2 / pi),
      colnames(st$uHvar)[-1]
    ),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for halfnormal-normal
# distribution
cmarghalfnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_X = 1L, rhs_u = 2L, rhs_v = 3L)
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossHnormalUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossHnormalUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# halfnormal-normal distribution
cparthalfnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_X = 1L, rhs_u = 2L, rhs_v = 3L)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossHnormalUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  # check.names = FALSE, as in the marginal-effect function: without it a
  # frontier term such as log(x) comes back as log.x.
  data.frame(partialEff, check.names = FALSE)
}
