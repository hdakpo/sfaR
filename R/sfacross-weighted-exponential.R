################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: weighted exponential - normal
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
# f_U(u) = (1 + alpha)*exp(-w)*(1 - exp(-alpha*w))/(alpha*sigma_u).
# Parameters satisfy sigma_u > 0 and alpha > 0.
# sigma_u is a scale parameter, rather than the standard deviation of U.

# Moments and special cases
# E[U] = sigma_u*[1 + 1/(1 + alpha)].
# Var(U) = sigma_u^2*[1 + 1/(1 + alpha)^2].
# At alpha = 1 this is the implemented generalized exponential.
# As alpha tends to infinity it approaches exponential at the same scale.
# As alpha decreases to zero it approaches gamma with P = 2 at that scale.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# Parameter order: beta, delta, phi, log_alpha.
# alpha = exp(log_alpha).
# Shape parameters are common across observations.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for weighted exponential-normal distribution
cwexponormlike <- function(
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
  log_alpha <- parm[nXvar + nuZUvar + nvZVvar + 1L]
  # Linear predictors
  Wu <- drop(uHvar %*% delta)
  Wv <- drop(vHvar %*% phi)
  epsilon <- Yvar - drop(Xvar %*% beta)
  alpha <- exp(log_alpha)
  one_plus_alpha <- 1 + alpha
  inv_sigma_v <- exp(-0.5 * Wv)
  r <- exp(0.5 * (Wv - Wu)) # = sigma_v / sigma_u, without forming either
  q <- S * epsilon * inv_sigma_v
  z1 <- -(r + q)
  z2 <- -(one_plus_alpha * r + q)
  close_rate <- alpha * r * .h1_mean_ratio(z1) <= 0.25
  close_state <- if (any(close_rate)) {
    .wexpo_close_state(
      Wu[close_rate],
      Wv[close_rate],
      epsilon[close_rate],
      S,
      log_alpha
    )
  } else {
    NULL
  }
  log_Phi1 <- pnorm(z1, log.p = TRUE)
  log_Phi2 <- pnorm(z2, log.p = TRUE)
  lg1 <- .lg_pnorm(z1, log_Phi1)
  lg2 <- .lg_pnorm(z2, log_Phi2)
  # The two components differ only through their own z, so their ratio is a
  # difference of two lg values: exp(B - A) is never materialised.
  # log_component_ratio <- pmin(lg2 - lg1, -.Machine$double.xmin)
  log_component_ratio <- pmin(
    -.lg_pnorm_gap(z1, alpha * r, lg1, lg2),
    -1e-300
  )
  component_ratio <- exp(log_component_ratio)
  one_minus_component_ratio <- -expm1(log_component_ratio)
  log_alpha_factor <- .logspace_add(0, -log_alpha) # log((1 + alpha) / alpha)
  # Observations log-likelihood;
  # same two exact forms as the Lindley case
  ll_core <- log_Phi1 + q * r + 0.5 * r^2
  neg <- z1 < 0
  if (any(neg)) {
    ll_core[neg] <- lg1[neg] - 0.5 * q[neg]^2
  }
  ll <- log_alpha_factor -
    0.5 * Wu +
    ll_core +
    .log1mexp(log_component_ratio)
  if (any(close_rate)) {
    ll[close_rate] <- close_state$ll
  }
  if (!gradient) {
    return(.finish(ll = ll, score = NULL, wHvar = wHvar))
  }
  # Intermediate operations for gradient
  mills_residual1 <- .mills_residual(z1, lg1)$d
  mills_residual2 <- .mills_residual(z2, lg2)$d
  # For F = T1 - T2, d log(F) = (d log(T1) - ratio * d log(T2)) / (1 - ratio)
  combine <- function(first, second) {
    (first - component_ratio * second) / one_minus_component_ratio
  }
  score_beta_index <- combine(
    S * (q + mills_residual1) * inv_sigma_v,
    S * (q + mills_residual2) * inv_sigma_v
  )
  score_Wu <- -0.5 +
    combine(
      0.5 * r * mills_residual1,
      0.5 * one_plus_alpha * r * mills_residual2
    )
  score_Wv <- combine(
    0.5 * (q^2 + mills_residual1 * (q - r)),
    0.5 * (q^2 + mills_residual2 * (q - one_plus_alpha * r))
  )
  score_log_alpha <- -plogis(-log_alpha) +
    component_ratio *
      alpha *
      r *
      mills_residual2 /
      one_minus_component_ratio
  if (any(close_rate)) {
    score_beta_index[close_rate] <- close_state$beta
    score_Wu[close_rate] <- close_state$Wu
    score_Wv[close_rate] <- close_state$Wv
    score_log_alpha[close_rate] <- close_state$log_alpha
  }
  # Gradient
  score <- cbind(
    Xvar * score_beta_index,
    uHvar * score_Wu,
    vHvar * score_Wv,
    log_alpha = score_log_alpha
  )
  .finish(ll = ll, score = score, wHvar = wHvar)
}

# starting value for the log-likelihood ----------
# starting values for weighted exponential-normal distribution Residuals and
# moments through order four must be finite, and the second moment must be
# positive.
# These checks diagnose unusable initialization;
# they do not bound the likelihood shape parameter.
cstwexponorm <- function(olsObj, epsiRes, S, nuZUvar, uHvar, nvZVvar, vHvar) {
  if (!length(epsiRes) || any(!is.finite(epsiRes))) {
    stop(
      "OLS residuals must be a nonempty finite numeric vector",
      call. = FALSE
    )
  }
  m2 <- mean(epsiRes^2)
  m3 <- mean(epsiRes^3)
  m4 <- mean(epsiRes^4)
  if (m2 <= 0 || any(!is.finite(c(m2, m3, m4)))) {
    stop(
      paste0(
        "Cannot initialize weighted-exponential scales from zero or nonfinite residual moments; ",
        "rescale the data or supply start values"
      ),
      call. = FALSE
    )
  }
  # use exponential case to get starting values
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
  # moment equation function
  moment_equations <- function(par, m2, m3, m4, S) {
    # par = (log_alpha, log_sig2_u, log_sig2_v)
    alpha <- exp(par[1])
    sig2_u <- exp(par[2])
    sig2_v <- exp(par[3])
    lambda <- 1 / sqrt(sig2_u)
    # A = Var(u), B = mu3(u), 3 * C = mu4(u)
    A <- (alpha^2 + 2 * alpha + 2) / (lambda^2 * (alpha + 1)^2)
    B <- 2 * (alpha + 2) * (alpha^2 + alpha + 1) / (lambda^3 * (alpha + 1)^3)
    C <- (3 * alpha^4 + 12 * alpha^3 + 20 * alpha^2 + 16 * alpha + 8) /
      (lambda^4 * (alpha + 1)^4)
    # theoretical moments (S^2 = S^4 = 1)
    m2_model <- sig2_v + A
    m3_model <- -S * B
    m4_model <- 3 * sig2_v^2 + 6 * sig2_v * A + 3 * C
    c(
      m2_model - m2,
      m3_model - m3,
      m4_model - m4
    )
  }
  # Least squares loss.
  # The three equations carry units of sigma^2, sigma^3 and sigma^4, so each is
  # divided by the matching power of m2.
  moment_loss <- function(par, m2, m3, m4, S) {
    eqs <- moment_equations(par, m2, m3, m4, S)
    if (any(!is.finite(eqs))) {
      return(1e10)
    }
    sum((eqs / c(m2, m2^1.5, m2^2))^2)
  }
  # alpha is the weakly identified direction;
  # the variance split matters too
  starts <- list()
  for (la in c(-1.5, -0.5, 0, 0.75, 1.5)) {
    for (sp in list(
      c(varu_init, varv_init),
      c(0.5 * m2, 0.5 * m2),
      c(0.8 * m2, 0.2 * m2)
    )) {
      starts[[length(starts) + 1L]] <- c(la, log(sp[1]), log(sp[2]))
    }
  }
  fit_wexpo_mom <- NULL
  for (s0 in starts) {
    f <- tryCatch(
      stats::optim(
        par = s0,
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
      if (is.null(fit_wexpo_mom) || f$value < fit_wexpo_mom$value) {
        fit_wexpo_mom <- f
      }
    }
  }
  usable <- !is.null(fit_wexpo_mom) &&
    all(is.finite(fit_wexpo_mom$par)) &&
    abs(fit_wexpo_mom$par[1]) < 15 &&
    all(abs(fit_wexpo_mom$par[2:3]) < 20)
  if (usable) {
    log_alpha <- fit_wexpo_mom$par[1]
    varu <- exp(fit_wexpo_mom$par[2])
    varv <- exp(fit_wexpo_mom$par[3])
  } else {
    log_alpha <- 0
    varu <- varu_init
    varv <- varv_init
  }
  alpha <- exp(log_alpha) # was set only on the success path
  # Var(u) = sigma_u^2 * V, so the residual-based proxies divide/multiply by V
  # rather than by the Rayleigh factors that were here
  V <- (alpha^2 + 2 * alpha + 2) / (alpha + 1)^2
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
      "At least one of the OLS coefficients of \'uhet\' is NA: ",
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
    # E[u] = sigma_u * (alpha + 2) / (alpha + 1)
    beta <- c(
      olsObj[1] + S * sqrt(varu) * (alpha + 2) / (alpha + 1),
      olsObj[-1]
    )
  } else {
    beta <- olsObj
  }
  return(c(beta, delta, phi, log_alpha = log_alpha))
}

# Conditional mode ----------
# Conditional mode for weighted-exponential inefficiency, one observation
# The conditional log-density is, up to an additive constant,
#   l(u) = -u/sigma_u + log(1 - exp(-alpha u/sigma_u))
#          - (eps + S u)^2/(2 sigma_v^2),
# strictly concave on (0, Inf) with l'(0+) = +Inf and l'(Inf) = -Inf, so it
# has exactly one stationary point and that is the global maximum.
# Since f_U(0) = 0, the mode is always interior.
# The stationary point is found from
#   h(u) = (u + S eps + d) - exp(-alpha u/sigma_u) * (u + S eps + (1+alpha) d)
# with d = sigma_v^2/sigma_u, rather than from l'(u), because h is finite at
# u = 0 while l' diverges there.
# h(0) = -alpha d < 0, h(Inf) = +Inf.
.wexponorm_cond_mode_one <- function(
  epsilon,
  sigma_u,
  sigma_v,
  alpha,
  S
) {
  if (
    !is.finite(epsilon) ||
      !is.finite(sigma_u) ||
      !is.finite(sigma_v) ||
      !is.finite(alpha) ||
      !is.finite(S) ||
      sigma_u <= 0 ||
      sigma_v <= 0 ||
      alpha < 0
  ) {
    return(NA_real_)
  }
  # Solve in t = u / sigma_v so both the bracket and tolerance are
  # independent of the response's measurement units.
  r <- sigma_v / sigma_u
  a <- S * epsilon / sigma_v + r
  k <- alpha * r
  if (!is.finite(a) || !is.finite(k) || k < 0) {
    return(NA_real_)
  }
  # A logarithmic coordinate gives relative accuracy even for a mode far below
  # the absolute root-finding tolerance.
  # For a < 0 solve for the positive excess d = t+a, retaining d even if t
  # rounds to -a.
  norm_scale <- max(abs(a), 2)
  norm <- sqrt((a / norm_scale)^2 + (2 / norm_scale)^2)
  t_gamma <- if (a >= 0) {
    (2 / norm_scale) / (norm + a / norm_scale)
  } else {
    0.5 * norm_scale * norm - 0.5 * a
  }
  if (k == 0 || (a < 0 && t_gamma == -a)) {
    return(sigma_v * t_gamma)
  }
  log_exprel <- function(x) {
    if (x == 0) {
      return(0)
    }
    if (x < 1e-4) {
      return(log1p(x / 2 + x^2 / 6 + x^3 / 24 + x^4 / 120))
    }
    if (x < 50) {
      return(log(expm1(x) / x))
    }
    if (!is.finite(x)) {
      return(Inf)
    }
    x - log(x) + log1p(-exp(-x))
  }
  logk <- log(k)
  if (a < 0) {
    # The excess d is bounded by k/(exp(k*(-a))-1).
    # If that bound is below a quarter relative machine unit, the correctly
    # rounded mode is indistinguishable from -a;
    # solving for an underflowed d is futile.
    x0 <- exp(logk + log(-a))
    if (
      !is.finite(x0) ||
        (x0 > 50 &&
          logk - log(-a) - x0 - log1p(-exp(-x0)) < log(.Machine$double.eps / 4))
    ) {
      return(-sigma_v * a)
    }
  }
  equation <- function(log_coord) {
    if (a >= 0) {
      logt <- log_coord
      log_d <- .logspace_add(logt, log(a))
    } else {
      log_d <- log_coord
      logt <- .logspace_add(log(-a), log_d)
    }
    logt + log_d + log_exprel(exp(logk + logt))
  }
  # t_gamma is an upper bound: k/(exp(k*t)-1) <= 1/t.
  upper <- if (a >= 0) log(t_gamma) else -log(t_gamma)
  if (equation(upper) <= 0) {
    return(sigma_v * t_gamma)
  }
  step <- 1
  lower <- upper - step
  while (equation(lower) > 0 && step < 4096) {
    step <- 2 * step
    lower <- upper - step
  }
  if (equation(lower) > 0) {
    return(NA_real_)
  }
  root <- uniroot(
    equation,
    c(lower, upper),
    tol = .Machine$double.eps^0.75,
    maxiter = 1000L
  )$root
  t <- if (a >= 0) exp(root) else exp(.logspace_add(log(-a), root))
  sigma_v * t
}

# Conditional mode for weighted-exponential inefficiency
.wexponorm_cond_mode <- function(
  epsilon,
  sigma_u,
  sigma_v,
  alpha,
  S
) {
  mapply(
    FUN = .wexponorm_cond_mode_one,
    epsilon = epsilon,
    sigma_u = sigma_u,
    sigma_v = sigma_v,
    MoreArgs = list(
      alpha = alpha,
      S = S
    ),
    USE.NAMES = FALSE
  )
}

# Conditional efficiencies estimation ----------
# efficiencies for Weighted exponential-normal distribution
cwexponormeff <- function(object, level) {
  s <- .sfacross_eff_setup(object)
  alpha <- .sfa_first_shape(object)
  alp1 <- 1 + alpha
  vu_ratio <- exp(0.5 * (s$Wv - s$Wu)) # = sigma_v / sigma_u, no Su or Sv formed
  eps_sv <- object$S * s$epsilon / s$sigma_v
  a <- -(vu_ratio + eps_sv)
  b <- -(alp1 * vu_ratio + eps_sv)
  # two-component construction, as in cgenexponormeff: the weights are lg_a and
  # lg_b up to a common offset, so exp(B - A) is never formed
  lg_a <- .lg_pnorm(a)
  lg_b <- .lg_pnorm(b)
  # max_lg <- pmax(lg_a, lg_b)
  # w_a <- exp(lg_a - max_lg)
  # w_b <- exp(lg_b - max_lg)
  # denom <- w_a - w_b
  gap <- .lg_pnorm_gap(a, alpha * vu_ratio, lg_a, lg_b)
  w_a <- 1
  w_b <- exp(-gap)
  denom <- -expm1(-gap)
  d_a <- .mills_residual(a, lg_a)$d
  d_b <- .mills_residual(b, lg_b)$d
  u <- s$sigma_v * (d_a - w_b * d_b) / denom
  close_rate <- alpha * vu_ratio * .h1_mean_ratio(a) <= 0.25
  close_state <- if (any(close_rate)) {
    .wexpo_close_state(
      s$Wu[close_rate],
      s$Wv[close_rate],
      s$epsilon[close_rate],
      object$S,
      object$mlParam[object$nXvar + object$nuZUvar + object$nvZVvar + 1L]
    )
  } else {
    NULL
  }
  if (any(close_rate)) {
    u[close_rate] <- close_state$u
  }
  # scalar root-find per observation;
  # f(0 | eps) = 0 so it is always interior
  m <- .wexponorm_cond_mode(
    epsilon = s$epsilon,
    sigma_u = s$sigma_u,
    sigma_v = s$sigma_v,
    alpha = alpha,
    S = object$S
  )
  if (isTRUE(object$logDepVar)) {
    # Tilt the complete positive difference of the two components, using log
    # gaps rather than subtracting two nearly equal exponential moments.
    log_denom <- .log1mexp(-gap)
    exp_moment <- function(sign) {
      shift <- sign * s$sigma_v
      a_shift <- a + shift
      b_shift <- b + shift
      lg_as <- .lg_pnorm(a_shift)
      lg_bs <- .lg_pnorm(b_shift)
      shifted_gap <- .lg_pnorm_gap(a_shift, alpha * vu_ratio, lg_as, lg_bs)
      log_factor <- if (sign < 0) {
        -.lg_pnorm_gap(a, -shift, lg_a, lg_as)
      } else {
        .lg_pnorm_gap(a_shift, shift, lg_as, lg_a)
      }
      ans <- exp(log_factor + .log1mexp(-shifted_gap) - log_denom)
      use_quad <- close_rate &
        alpha * vu_ratio * .h1_mean_ratio(a_shift) <= 0.25
      if (any(use_quad)) {
        idx <- which(use_quad)
        cs_idx <- match(idx, which(close_rate))
        lp <- close_state$logweights[cs_idx, , drop = FALSE]
        z_nodes <- close_state$z[cs_idx, , drop = FALSE]
        for (j in seq_len(ncol(lp))) {
          lp[, j] <- lp[, j] +
            .h1_log_moment(z_nodes[, j], s$sigma_v[idx], sign)
        }
        hi <- apply(lp, 1L, max)
        finite <- is.finite(hi)
        logans <- hi
        logans[finite] <- hi[finite] +
          log(rowSums(exp(lp[finite, , drop = FALSE] - hi[finite])))
        ans[idx] <- exp(logans)
      }
      ans
    }
    res <- data.frame(
      u = u,
      m = m,
      teJLMS = exp(-u),
      teBC = exp_moment(-1),
      teMO = exp(-m),
      teBC_reciprocal = exp_moment(1)
    )
  } else {
    predY <- .check_predY(s$predY)
    res <- data.frame(
      u = u,
      m = m,
      teU = .te_levels(predY, u, object$S),
      teMO = .te_levels(predY, m, object$S)
    )
  }
  res
}

# Marginal effects on inefficiencies ----------
# Marginal effects on expected inefficiency for Weighted exponential-normal
# distribution
cmargwexponorm_Eu <- function(object) {
  st <- .marg_u_setup(object)
  alpha <- .sfa_first_shape(object)
  # E[u] = sigma_u * (alpha + 2) / (alpha + 1)
  .marg_df(
    .marg_block(
      st$delta[-1],
      0.5 * (alpha + 2) / (alpha + 1) * exp(0.5 * st$Wu),
      colnames(st$uHvar)[-1]
    ),
    "Eu_"
  )
}

# Marginal effects on expected exponential efficiency
cmargwexponorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object)
  alpha <- .sfa_first_shape(object)
  sigma_u <- exp(0.5 * st$Wu)
  # E[exp(-u)] = (1 + alpha) / ((1 + sigma_u) * (1 + alpha + sigma_u)), so the
  # derivative carries (2 + alpha + 2 * sigma_u).
  .marg_df(
    .marg_block(
      st$delta[-1],
      -0.5 *
        sigma_u *
        (1 + alpha) *
        (2 + alpha + 2 * sigma_u) /
        ((1 + sigma_u) * (1 + alpha + sigma_u))^2,
      colnames(st$uHvar)[-1]
    ),
    "Eexpu_"
  )
}

# Marginal effects on inefficiency variance
cmargwexponorm_Vu <- function(object) {
  st <- .marg_u_setup(object)
  alpha <- .sfa_first_shape(object)
  # Var(u) = sigma_u^2 * (alpha^2 + 2 * alpha + 2) / (alpha + 1)^2
  .marg_df(
    .marg_block(
      st$delta[-1],
      (alpha^2 + 2 * alpha + 2) / (alpha + 1)^2 * exp(st$Wu),
      colnames(st$uHvar)[-1]
    ),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for weighted exponential-normal
# distribution
cmargwexponorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossWexponormUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossWexponormUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# weighted exponential-normal distribution
cpartwexponorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossWexponormUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}
