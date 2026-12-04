################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: generalized exponential - normal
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
# f_U(u) = 2*exp(-w)*(1 - exp(-w))/sigma_u, with sigma_u > 0.
# This is the exponentiated-exponential family with shape fixed at two.
# The only inefficiency parameter is sigma_u, which is a scale.

# Moments and special cases
# E[U] = 3*sigma_u/2.
# Var(U) = 5*sigma_u^2/4.
# This is weighted exponential at alpha = 1, using the same scale.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi.

# Numerical representation
# The likelihood calls weighted exponential with log_alpha fixed at zero.
# The added shape-score column is removed before returning the gradient.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for generalized exponential-normal distribution
cgenexponormlike <- function(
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
  # The fixed GE shape 2 is exactly weighted exponential with alpha=1.
  ans <- cwexponormlike(
    c(parm, 0),
    nXvar,
    nuZUvar,
    nvZVvar,
    Yvar,
    Xvar,
    uHvar,
    vHvar,
    wHvar,
    S,
    gradient
  )
  if (gradient) {
    attr(ans, "gradient") <- attr(ans, "gradient")[,
      seq_len(nXvar + nuZUvar + nvZVvar),
      drop = FALSE
    ]
  }
  ans
}

# starting value for the log-likelihood ----------
# starting values for generalized exponential-normal distribution
cstgenexponorm <- function(olsObj, epsiRes, nuZUvar, nvZVvar, uHvar, vHvar, S) {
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
        "Cannot initialize GE scales from a zero or nonfinite second residual moment; ",
        "rescale or supply starts"
      ),
      call. = FALSE
    )
  }
  standardized_m3 <- mean((epsiRes / sqrt(m2))^3)
  # Keep the historical magnitude fallback for wrong-sign skewness, and give the
  # zero-skewness case a positive initial scale only.
  varu <- max(m2 * (4 * abs(standardized_m3) / 9)^(2 / 3), 1e-8 * m2)
  varv <- max(.05 * m2, abs(m2 - 5 * varu / 4))
  reg_hetu <- if (nuZUvar == 1) {
    list(coefficients = log(varu))
  } else {
    lm(
      .safe_log_abs((4 / 5) * (epsiRes^2 - varv)) ~ .,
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
      .safe_log_abs(epsiRes^2 - (5 / 4) * varu) ~ .,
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
    beta <- c(olsObj[1] + S * sqrt(varu) * 3 / 2, olsObj[-1])
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, phi))
}

# Conditional efficiencies estimation ----------
# efficiencies for generalized exponential-normal distribution
cgenexponormeff <- function(object, level) {
  # Preserve the public GE parameter vector;
  # append fixed log(alpha)=0
  # only on the local copy supplied to the shared conditional calculation.
  fixed <- object
  fixed$mlParam <- c(object$mlParam, 0)
  cwexponormeff(fixed, level)
}

# Marginal effects on inefficiencies ----------
# marginal impact on efficiencies for generalized exponential-normal
# distribution
cmarggenexponorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  # E[u] = 1.5 * sigma_u
  .marg_df(
    .marg_block(st$delta[-1] * 3 / 4, exp(st$Wu / 2), colnames(st$uHvar)[-1]),
    "Eu_"
  )
}

# Marginal effects on the unconditional Laplace transform E[exp(-U)]
cmarggenexponorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object)
  su <- exp(st$Wu / 2)
  laplace <- (1 / (1 + su)) * (2 / (2 + su))
  derivative <- -.5 * laplace * (su / (1 + su) + su / (2 + su))
  .marg_df(
    .marg_block(st$delta[-1], derivative, colnames(st$uHvar)[-1]),
    "Eexpu_"
  )
}

# Marginal effects on the unconditional variance Var(U)
cmarggenexponorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  # Var(u) = 1.25 * sigma_u^2
  .marg_df(
    .marg_block(st$delta[-1] * 5 / 4, exp(st$Wu), colnames(st$uHvar)[-1]),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for generalized
# exponential-normal distribution
cmarggenexponorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossGenexponormUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossGenexponormUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# generalized exponential-normal distribution
cpartgenexponorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossGenexponormUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}
