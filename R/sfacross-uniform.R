################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: uniform - normal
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
# Values at individual endpoints do not affect the distribution.
# U ~ Uniform(0, theta), where theta = sqrt(12)*sigma_u and sigma_u > 0.
# f_U(u) = 1/theta for 0 < u < theta and is zero elsewhere.
# sigma_u is the standard deviation of U, rather than the upper endpoint.

# Moments and special cases
# E[U] = theta/2 = sqrt(3)*sigma_u.
# Var(U) = theta^2/12 = sigma_u^2.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for uniform-normal distribution
# U ~ U(0, theta) with theta = sqrt(12) * sigma_u, so that
# Var(u) = sigma_u^2.
cuninormlike <- function(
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
  sigma_v <- exp(0.5 * Wv)
  theta <- sqrt(12) * exp(0.5 * Wu)
  lower_limit <- S * epsilon / sigma_v
  width <- theta / sigma_v # hi - lo, exact
  upper_limit <- lower_limit + width
  # log{Phi(upper) - Phi(lower)}, taken from whichever tail avoids subtracting
  # two probabilities that are both close to one.
  log_probability <- .log_pnorm_diff(lower_limit, upper_limit, width)
  # Observations log-likelihood
  ll <- -0.5 * Wu - 0.5 * log(12) + log_probability
  if (!gradient) {
    return(.finish(ll = ll, score = NULL, wHvar = wHvar))
  }
  # Intermediate operations for gradient
  # phi(limit) / {Phi(upper) - Phi(lower)}, in log space so that both may
  # underflow without producing 0 / 0
  pdf_upper_ratio <- exp(
    dnorm(upper_limit, log = TRUE) - log_probability
  )
  pdf_lower_ratio <- exp(
    dnorm(lower_limit, log = TRUE) - log_probability
  )
  score_beta_index <- S * (pdf_lower_ratio - pdf_upper_ratio) / sigma_v
  score_Wu <- -0.5 + 0.5 * theta * pdf_upper_ratio / sigma_v
  score_Wv <- 0.5 *
    (lower_limit * pdf_lower_ratio - upper_limit * pdf_upper_ratio)
  # Gradient
  score <- cbind(
    Xvar * score_beta_index,
    uHvar * score_Wu,
    vHvar * score_Wv
  )
  .finish(ll = ll, score = score, wHvar = wHvar)
}

# starting value for the log-likelihood ----------
# starting values for uniform-normal distribution
cstuninorm <- function(olsObj, epsiRes, S, nuZUvar, uHvar, nvZVvar, vHvar) {
  m2 <- sum(epsiRes^2) / length(epsiRes)
  m4 <- sum(epsiRes^4) / length(epsiRes)
  if ((m2^2 - m4) < 0) {
    theta <- (abs(120 * (3 * m2^2 - m4)))^(1 / 4)
    varu <- theta^2 / 12
  } else {
    theta <- (120 * (3 * m2^2 - m4))^(1 / 4)
    varu <- theta^2 / 12
  }
  if ((m2 - varu) < 0) {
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
      .safe_log_abs(epsiRes^2 - varu) ~ .,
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
    beta <- c(olsObj[1] + S * theta / 2, olsObj[-1])
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, phi))
}

# Conditional mean ----------
# Conditional mean on a standardized finite uniform support
# Returns E[t] for a density proportional to exp(z1*t - t^2/2) on [0, width].
# Reflection keeps the main calculation in the lower tail.
# The local series is used only when both width and abs(a*width) are small;
# bounding the final answer does not establish the accuracy of a series.
.unif_cond_mean_std <- function(z1, width) {
  n <- length(z1)
  width <- rep_len(width, n)
  flip <- (z1 + z1) > width # z1 + z2 > 0
  a <- ifelse(flip, width - z1, z1)
  out <- numeric(n)
  narrow <- width <= 1e-2 & abs(a * width) <= 0.5
  if (any(narrow)) {
    aa <- a[narrow]
    w <- width[narrow]
    w2 <- w * w
    w3 <- w2 * w
    a2 <- aa * aa
    a4 <- a2 * a2
    # Both width and tilt are within the local expansion's domain.
    out[narrow] <- w *
      (0.5 +
        aa * w / 12 -
        w2 / 24 -
        aa * (a2 + 2) * w3 / 720 +
        (3 * a2 + 2) * w2 * w2 / 1440 +
        aa * (2 * a4 + 8 * a2 - 61) * w2 * w3 / 60480 -
        (10 * a4 + 24 * a2 - 19) * w3 * w3 / 120960)
  }
  wide <- !narrow
  if (any(wide)) {
    aa <- a[wide]
    w <- width[wide]
    bb <- aa - w
    lPa <- pnorm(aa, log.p = TRUE)
    lPb <- pnorm(bb, log.p = TRUE)
    # lr <- pmin(lPb - lPa, -.Machine$double.xmin)
    lr <- pmin(-.log_pnorm_gap(bb, w, lPb, lPa), -1e-300)
    omr <- -expm1(lr)
    da <- .mills_residual(aa, .lg_pnorm(aa, lPa))$d
    db <- .mills_residual(bb, .lg_pnorm(bb, lPb))$d
    out[wide] <- (da - exp(lr) * (db + w)) / omr
  }
  ifelse(flip, width - out, out)
}

# Conditional efficiencies estimation ----------
# efficiencies for uniform-normal distribution
cuninormeff <- function(object, level) {
  s <- .sfacross_eff_setup(object)
  theta <- sqrt(12) * s$sigma_u
  width <- theta / s$sigma_v
  # z1 > z2 are the standardised endpoints of the conditional support, with the
  # sign convention of the other distributions
  z1 <- -object$S * s$epsilon / s$sigma_v
  log_Phi1 <- pnorm(z1, log.p = TRUE)
  lg1 <- .lg_pnorm(z1, log_Phi1)
  # The helper chooses a locally valid series or a tail-based expression;
  # clipping enforces support but is not a substitute for an accuracy check.
  u1 <- pmin(pmax(s$sigma_v * .unif_cond_mean_std(z1, width), 0), theta)
  # u2 is the theta / sigma_v -> Inf limit, where only d(z1) survives.
  # 1 - pnorm(z1) underflows above z1 of about 8 but d is built from
  # pnorm(log.p = TRUE) and stays finite.
  u2 <- s$sigma_v * .mills_residual(z1, lg1)$d
  # mode: the untruncated mean -S * epsilon, clipped to the support
  m <- pmin(pmax(-object$S * s$epsilon, 0), theta)
  alpha <- (1 - level) / 2
  # Invert a convex combination of the two endpoint probabilities.
  # Choose the lower or upper tail before evaluating either probability.
  lower <- -z1
  upper <- lower + width
  bound <- function(p) {
    use_lower <- lower + upper <= 0
    lp_lower <- ifelse(
      use_lower,
      pnorm(lower, log.p = TRUE),
      pnorm(lower, lower.tail = FALSE, log.p = TRUE)
    )
    lp_upper <- ifelse(
      use_lower,
      pnorm(upper, log.p = TRUE),
      pnorm(upper, lower.tail = FALSE, log.p = TRUE)
    )
    lp <- .logspace_add(log1p(-p) + lp_lower, log(p) + lp_upper)
    z_p <- ifelse(
      use_lower,
      qnorm(lp, log.p = TRUE),
      qnorm(lp, lower.tail = FALSE, log.p = TRUE)
    )
    pmin(pmax(s$sigma_v * (z_p - lower), 0), theta)
  }
  uLB <- bound(alpha)
  uUB <- bound(1 - alpha)
  if (isTRUE(object$logDepVar)) {
    # Exponential tilting of the finite-interval normalizing probability.
    # .log_pnorm_diff selects a tail before subtracting probabilities.
    log_probability <- .log_pnorm_diff(lower, upper, width)
    bc1 <- function(shift) {
      log_shifted <- .log_pnorm_diff(lower - shift, upper - shift, width)
      exp(z1 * shift + 0.5 * shift^2 + log_shifted - log_probability)
    }
    # theta -> Inf counterpart: the one-sided form shared with chalfnormeff
    bc2 <- .te_bc(z1, s$sigma_v, log_Phi1)
    data.frame(
      u1 = u1,
      u2 = u2,
      uLB = uLB,
      uUB = uUB,
      teJLMS1 = exp(-u1),
      teJLMS2 = exp(-u2),
      m = m,
      teMO = exp(-m),
      teBC1 = bc1(-s$sigma_v),
      teBC2 = bc2$teBC,
      teBCLB = exp(-uUB),
      teBCUB = exp(-uLB),
      teBC1_reciprocal = bc1(s$sigma_v),
      teBC2_reciprocal = bc2$teBC_reciprocal,
      theta = theta
    )
  } else {
    predY <- .check_predY(s$predY)
    data.frame(
      u1 = u1,
      u2 = u2,
      uLB = uLB,
      uUB = uUB,
      m = m,
      teU1 = .te_levels(predY, u1, object$S),
      teU2 = .te_levels(predY, u2, object$S),
      # kept as teM to match the original.
      # Note this function returns teMO in the logDepVar branch and teM here,
      # and every other distribution uses teMO in both;
      # renaming is a one-word change if you want it.
      teM = .te_levels(predY, m, object$S),
      theta = theta
    )
  }
}

# Marginal effects on inefficiencies ----------
# Marginal effects on expected inefficiency for uniform-normal distribution
cmarguninorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  # E[u] = theta / 2 = sqrt(3) * sigma_u, so dE[u]/dWu = sqrt(3)/2 * sigma_u
  .marg_df(
    .marg_block(
      st$delta[-1],
      0.5 * sqrt(3) * exp(0.5 * st$Wu),
      colnames(st$uHvar)[-1]
    ),
    "Eu_"
  )
}

# Marginal effects on expected exponential efficiency
cmarguninorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object)
  theta <- sqrt(12) * exp(0.5 * st$Wu)
  # E[exp(-u)] = (1 - exp(-theta)) / theta, so
  # dE[exp(-u)]/dWu = (theta * exp(-theta) + expm1(-theta)) / (2 * theta).
  # The numerator cancels to -theta^2 / 2 for small theta;
  # its series is theta * (-1/4 + theta/6 - theta^2/16 + theta^3/60), which I
  # checked term by term.
  # The two forms cross at theta near 3e-04 rather than the 1e-03 used here, but
  # both are inside 1e-10 relative there, so it makes no difference which side
  # of the switch a given theta falls on.
  vec <- (theta * exp(-theta) + expm1(-theta)) / (2 * theta)
  small <- theta < 1e-3
  if (any(small)) {
    t <- theta[small]
    vec[small] <- t * (-0.25 + t * (1 / 6 + t * (-1 / 16 + t / 60)))
  }
  .marg_df(.marg_block(st$delta[-1], vec, colnames(st$uHvar)[-1]), "Eexpu_")
}

# Marginal effects on inefficiency variance
cmarguninorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  # Var(u) = theta^2 / 12 = sigma_u^2, so dVar/dWu = sigma_u^2
  .marg_df(
    .marg_block(st$delta[-1], exp(st$Wu), colnames(st$uHvar)[-1]),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for uniform-normal distribution
cmarguninorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  one_score <- function(score) {
    extra <- list(score = as.integer(score))
    Wu_part <- .drop_intercept(
      .marg_ad_grad(
        object,
        "sfacrossUninormUcond",
        st,
        2L,
        st$uHvar,
        extra = extra
      )
    )
    Wv_part <- .drop_intercept(
      .marg_ad_grad(
        object,
        "sfacrossUninormUcond",
        st,
        3L,
        st$vHvar,
        extra = extra
      )
    )
    .sum_by_variable(list(Wu_part, Wv_part))
  }
  # the target = 2 call is structurally zero for score = 2, but it is made
  # anyway: it keeps the two blocks on the same column set, which cbind and any
  # side-by-side comparison rely on, and it costs one cheap tape
  eff_u1 <- one_score(1L)
  eff_u2 <- one_score(2L)
  colnames(eff_u1) <- paste0("cEu_", colnames(eff_u1))
  colnames(eff_u2) <- paste0("cEu2_", colnames(eff_u2))
  data.frame(cbind(eff_u1, eff_u2), check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# uniform-normal distribution
cpartuninorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  one_score <- function(score) {
    .drop_frontier_intercept(
      .marg_ad_grad(
        object,
        "sfacrossUninormUcond",
        st,
        1L,
        st$Xvar,
        extra = list(score = as.integer(score))
      ),
      object
    )
  }
  part_u1 <- one_score(1L)
  part_u2 <- one_score(2L)
  colnames(part_u1) <- paste0("Pu_", colnames(part_u1))
  colnames(part_u2) <- paste0("Pu2_", colnames(part_u2))
  data.frame(cbind(part_u1, part_u2), check.names = FALSE)
}
