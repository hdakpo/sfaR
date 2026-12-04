################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: folded normal - normal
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
# f_U(u) = [phi0((u - mu)/sigma_u) + phi0((u + mu)/sigma_u)]/sigma_u.
# U = abs(Z), where Z ~ N(mu, sigma_u^2).
# The parent location mu is real and the parent standard deviation is positive.
# mu is a parent location and sigma_u^2 is a parent variance.

# Moments and special cases
# Let a = mu/sigma_u and M = E[U].
# M = 2*sigma_u*phi0(a) + mu*(2*Phi0(a) - 1).
# Var(U) = mu^2 + sigma_u^2 - M^2.
# At mu = 0 this is half-normal with the same sigma_u.
# The density is invariant to changing the sign of mu.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# mu_i = muHvar[i, ] %*% omega.
# Parameter order: beta, omega, delta, phi.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for folded normal-normal distribution
cfoldnormlike <- function(
  parm,
  nXvar,
  nmuZUvar,
  nuZUvar,
  nvZVvar,
  Yvar,
  Xvar,
  muHvar,
  uHvar,
  vHvar,
  wHvar,
  S,
  gradient = TRUE
) {
  # Parameters
  beta <- parm[seq_len(nXvar)]
  omega <- parm[nXvar + seq_len(nmuZUvar)]
  delta <- parm[nXvar + nmuZUvar + seq_len(nuZUvar)]
  phi <- parm[nXvar + nmuZUvar + nuZUvar + seq_len(nvZVvar)]
  # Intermediate operations for log-likelihood
  mu <- drop(muHvar %*% omega)
  Wu <- drop(uHvar %*% delta)
  Wv <- drop(vHvar %*% phi)
  epsilon <- Yvar - drop(Xvar %*% beta)
  log_sigma_sq <- .logspace_add(Wu, Wv) # log-scale
  sigma_sq <- exp(log_sigma_sq)
  r_u <- plogis(Wu - Wv) # = Su / sigma_sq
  r_v <- plogis(Wv - Wu) # = Sv / sigma_sq
  sigmastar <- exp(0.5 * (Wu + Wv - log_sigma_sq))
  # component 1: (mu + S * epsilon);
  # component 2: (mu - S * epsilon)
  v_num1 <- mu + S * epsilon
  v_num2 <- mu - S * epsilon
  z1 <- (mu * r_v - S * r_u * epsilon) / sigmastar
  z2 <- (-mu * r_v - S * r_u * epsilon) / sigmastar
  log_Phi_z1 <- pnorm(z1, log.p = TRUE)
  log_Phi_z2 <- pnorm(z2, log.p = TRUE)
  # Each component in logs, then combined by log-sum-exp.
  # Multiplying the densities directly underflowed to 0 (ll = -Inf) for
  # moderately large |epsilon|;
  # both components are positive so there is nothing to cancel.
  l1 <- -.HALF_LOG2PI - 0.5 * v_num1^2 / sigma_sq + log_Phi_z1
  l2 <- -.HALF_LOG2PI - 0.5 * v_num2^2 / sigma_sq + log_Phi_z2
  max_l <- pmax(l1, l2)
  e1 <- exp(l1 - max_l)
  e2 <- exp(l2 - max_l)
  G <- e1 + e2
  # Observations log-likelihood
  ll <- -0.5 * log_sigma_sq + max_l + log(G)
  if (!gradient) {
    return(.finish(ll, NULL, wHvar))
  }
  # Intermediate operations for gradient p1, p2 are the posterior weights of the
  # two components and sum to 1, so the score is a plain mixture of the two
  # component scores.
  p1 <- e1 / G
  p2 <- e2 / G
  mills_z1 <- .mills(z1, log_Phi_z1)
  mills_z2 <- .mills(z2, log_Phi_z2)
  c_1 <- v_num1
  c_2 <- -v_num2
  dz1_dWu <- -r_v * (r_u * c_1 / sigmastar + 0.5 * z1)
  dz2_dWu <- -r_v * (r_u * c_2 / sigmastar + 0.5 * z2)
  dz1_dWv <- r_u * (r_v * c_1 / sigmastar - 0.5 * z1)
  dz2_dWv <- r_u * (r_v * c_2 / sigmastar - 0.5 * z2)
  q <- 0.5 * (p1 * v_num1^2 + p2 * v_num2^2) / sigma_sq - 0.5
  score_beta_index <- S *
    ((p1 * v_num1 - p2 * v_num2) /
      sigma_sq +
      r_u * (p1 * mills_z1 + p2 * mills_z2) / sigmastar)
  score_mu_index <- -(p1 * v_num1 + p2 * v_num2) /
    sigma_sq +
    r_v * (p1 * mills_z1 - p2 * mills_z2) / sigmastar
  score_Wu <- q * r_u + p1 * mills_z1 * dz1_dWu + p2 * mills_z2 * dz2_dWu
  score_Wv <- q * r_v + p1 * mills_z1 * dz1_dWv + p2 * mills_z2 * dz2_dWv
  # Gradient
  score <- cbind(
    Xvar * score_beta_index,
    muHvar * score_mu_index,
    uHvar * score_Wu,
    vHvar * score_Wv
  )
  .finish(ll, score, wHvar)
}

# starting value for the log-likelihood ----------
# starting values for folded normal-normal distribution
cstfoldnorm <- function(
  olsObj,
  epsiRes,
  nmuZUvar,
  nuZUvar,
  uHvar,
  muHvar,
  nvZVvar,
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
  varu_init <- max(varu_init, 1e-4 * m2)
  if (m2 < (pi - 2) / pi * varu_init) {
    varv_init <- max(0.05 * m2, abs(m2 - (1 - 2 / pi) * varu_init))
  } else {
    varv_init <- m2 - (1 - 2 / pi) * varu_init
  }
  # moment equation function
  moment_equations <- function(par, m2, m3, m4, S) {
    mu <- par[1]
    log_sig2_u <- par[2]
    log_sig2_v <- par[3]
    sig2_u <- exp(log_sig2_u)
    sig2_v <- exp(log_sig2_v)
    a <- mu / sqrt(sig2_u)
    Phi_a <- pnorm(a)
    # folded normal raw moments
    m1_fn <- sqrt(sig2_u) *
      sqrt(2 / pi) *
      exp(-0.5 * a^2) +
      mu * (2 * Phi_a - 1)
    m2_fn <- sig2_u + mu^2
    m3_fn <- mu *
      (mu^2 + 3 * sig2_u) *
      (2 * Phi_a - 1) +
      sqrt(sig2_u) * sqrt(2 / pi) * (mu^2 + 2 * sig2_u) * exp(-0.5 * a^2)
    m4_fn <- mu^4 + 6 * mu^2 * sig2_u + 3 * sig2_u^2
    # moments for epsilon = v - S * u
    m2_model <- m2_fn - m1_fn^2 + sig2_v
    m3_model <- -S * (m3_fn - 3 * m2_fn * m1_fn + 2 * m1_fn^3)
    m4_model <- 3 *
      sig2_v^2 +
      (m4_fn - 4 * m3_fn * m1_fn + 6 * m2_fn * m1_fn^2 - 3 * m1_fn^4) +
      6 * sig2_v * (m2_fn - m1_fn^2)
    # equations = theoretical moments - sample moments
    c(
      m2_model - m2,
      m3_model - m3,
      m4_model - m4
    )
  }
  # solve as a least squares problem.
  # The three equations carry units of sigma^2, sigma^3 and sigma^4, so each is
  # divided by the matching power of the second sample moment to make the loss
  # dimensionless.
  moment_loss <- function(par, m2, m3, m4, S) {
    eqs <- moment_equations(par, m2, m3, m4, S)
    if (any(!is.finite(eqs))) {
      return(1e10)
    }
    sum((eqs / c(m2, m2^1.5, m2^2))^2)
  }
  # Every moment above is EVEN in mu, so the loss is symmetric about mu = 0
  # and its derivative there is exactly zero: a start at mu = 0 can never
  # leave it.
  # Search mu > 0 only -- the sign is not identified anyway -- and vary the
  # variance split as well, which matters when mu is large.
  starts <- list()
  for (k in c(0.25, 0.5, 1, 2, 4)) {
    for (sp in list(
      c(varu_init, varv_init),
      c(0.5 * m2, 0.5 * m2),
      c(0.8 * m2, 0.2 * m2)
    )) {
      starts[[length(starts) + 1L]] <- c(k * sqrt(m2), log(sp[1]), log(sp[2]))
    }
  }
  fit_folded_mom <- NULL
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
      if (is.null(fit_folded_mom) || f$value < fit_folded_mom$value) {
        fit_folded_mom <- f
      }
    }
  }
  # Accept only estimates usable as starting values.
  # Testing the convergence code is not enough: a least-squares loss can report
  # success at an absurd log-variance.
  usable <- !is.null(fit_folded_mom) &&
    all(is.finite(fit_folded_mom$par)) &&
    all(abs(fit_folded_mom$par[2:3]) < 20)
  if (usable) {
    mu <- abs(fit_folded_mom$par[1]) # sign unidentified;
    # see above
    varu <- exp(fit_folded_mom$par[2])
    varv <- exp(fit_folded_mom$par[3])
  } else {
    mu <- 0
    varu <- varu_init
    varv <- varv_init
  }
  # OLS for heteroscedasticity parameters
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
  reg_hetmu <- if (nmuZUvar == 1) {
    list(coefficients = mu)
  } else {
    fit <- lm(
      epsiRes ~ .,
      data = as.data.frame(muHvar[, 2:nmuZUvar, drop = FALSE])
    )
    fit$coefficients[1] <- mu # keep the moment estimate;
    # OLS gives ~0 here
    fit
  }
  if (any(is.na(reg_hetmu$coefficients))) {
    stop(
      "At least one of the OLS coefficients of 'muhet' is NA: ",
      paste(colnames(muHvar)[is.na(reg_hetmu$coefficients)], collapse = ", "),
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
  omega <- coefficients(reg_hetmu)
  names(omega) <- paste0("Zmu_", colnames(muHvar))
  if (isTRUE(names(olsObj)[1] == "(Intercept)")) {
    beta <- c(
      olsObj[1] +
        S *
          (sqrt(varu) *
            sqrt(2 / pi) *
            exp(-0.5 * mu^2 / varu) +
            mu * (2 * pnorm(mu / sqrt(varu)) - 1)),
      olsObj[-1]
    )
  } else {
    beta <- olsObj
  }
  return(c(beta, omega, delta, phi))
}

# Conditional mode for the folded normal distribution ----------
# Helpers for conditional mode for the folded normal distribution Maximises the
# conditional log-density kernel
#   l(u) = -u^2/(2 su^2) + log cosh(mu u / su^2) - (eps + S u)^2/(2 sv^2)
# over u >= 0.
# Any interior stationary point solves
#   h(u) = cc*tanh(cc*u) - A*u - d = 0,
# with cc = |mu|/su^2, A = 1/su^2 + 1/sv^2, d = S*eps/sv^2.
# h is concave on u > 0, so it is either decreasing throughout (cc^2 <= A) or
# rises to a single turning point u_turn = acosh(cc/sqrt(A))/cc and then
# falls.
# Since tanh <= 1, h(u) <= cc - A*u - d, so u_bar = (cc - d)/A bounds any root.
.foldnorm_cond_mode_one <- function(epsilon, mu, sigma_u, sigma_v, S) {
  if (
    !is.finite(epsilon) ||
      !is.finite(mu) ||
      !is.finite(sigma_u) ||
      !is.finite(sigma_v) ||
      sigma_u <= 0 ||
      sigma_v <= 0
  ) {
    return(NA_real_)
  }
  su2 <- sigma_u^2
  sv2 <- sigma_v^2
  ss2 <- su2 + sv2
  tol <- .Machine$double.eps^0.5 # uniroot's default is ^0.25, far too loose
  # half normal limit: the kernel is a single truncated normal
  if (abs(mu) <= sqrt(.Machine$double.eps) * max(1, sigma_u)) {
    return(max(0, -S * epsilon * su2 / ss2))
  }
  cc <- abs(mu) / su2
  A <- 1 / su2 + 1 / sv2
  d <- S * epsilon / sv2
  h <- function(u) cc * tanh(cc * u) - A * u - d
  # Since tanh <= 1, the score has the upper bound h(u) <= cc - A*u - d.
  # At u_bar = (cc - d)/A, rounding can leave a small positive score.
  # Extend the bracket by a scale-aware margin before calling uniroot().
  u_bar <- (cc - d) / A
  u_hi <- u_bar +
    1e-8 * max(cc, A * max(u_bar, 1), abs(d)) / A
  # --- Case 1: h decreasing on the whole positive half line ----------
  if (cc^2 <= A) {
    # h(0) = -d, so d >= 0 leaves h negative throughout
    if (d >= 0 || !(u_hi > 0)) {
      return(0)
    }
    return(uniroot(h, c(0, u_hi), tol = tol)$root)
  }
  # --- Case 2: h rises to u_turn, then falls ----------
  u_turn <- acosh(cc / sqrt(A)) / cc
  if (d <= 0) {
    # h(0) >= 0 and h decreases past u_turn: one relevant root, to its right
    upper <- max(u_hi, u_turn * (1 + 1e-10))
    return(uniroot(h, c(u_turn, upper), tol = tol)$root)
  }
  # h(0) < 0, so u = 0 is a local maximum.
  # An interior one exists only if h climbs above zero before turning.
  if (h(u_turn) <= 0) {
    return(0)
  }
  upper <- max(u_hi, u_turn * (1 + 1e-10))
  u_interior <- uniroot(h, c(u_turn, upper), tol = tol)$root
  # two local maxima: compare the kernel relative to the boundary.
  # The normalising constant and l(0) both drop out of the difference.
  delta_l <- .logcosh(mu * u_interior / su2) -
    u_interior^2 / (2 * su2) -
    (u_interior^2 + 2 * S * epsilon * u_interior) / (2 * sv2)
  if (delta_l > 0) u_interior else 0
}
.foldnorm_cond_mode <- function(epsilon, mu, sigma_u, sigma_v, S) {
  vapply(
    seq_along(epsilon),
    function(i) {
      .foldnorm_cond_mode_one(
        epsilon = epsilon[i],
        mu = mu[i],
        sigma_u = sigma_u[i],
        sigma_v = sigma_v[i],
        S = S
      )
    },
    numeric(1)
  )
}

# Conditional efficiencies estimation ----------
# efficiencies for folded normal-normal distribution
cfoldnormeff <- function(object, level) {
  s <- .sfacross_eff_setup(object, has_mu = TRUE, star = TRUE)
  Sepsilon <- object$S * s$epsilon
  sigma_sq <- exp(s$log_sigma_sq)
  mustar1 <- s$mu * s$r_v - s$r_u * Sepsilon
  mustar2 <- -s$mu * s$r_v - s$r_u * Sepsilon
  ratio1 <- mustar1 / s$sigmastar
  ratio2 <- mustar2 / s$sigmastar
  log_Phi1 <- pnorm(ratio1, log.p = TRUE)
  log_Phi2 <- pnorm(ratio2, log.p = TRUE)
  # Component weights in log space: the products dnorm(.)
  # * pnorm(.)
  # underflow to 0 for moderately large |epsilon| and the ratio then becomes 0 /
  # 0.
  # Only the difference of the two log-densities is needed, and in it the
  # normalising constant drops out while (Se - mu)^2 - (Se + mu)^2 = -4 * Se *
  # mu.
  log_odds <- log_Phi1 - log_Phi2 - 2 * Sepsilon * s$mu / sigma_sq
  p1 <- plogis(log_odds) # posterior weights, no exponential that can overflow
  p2 <- plogis(-log_odds) # not 1 - p1: that loses precision once p1 nears 1
  # the conditional law is the p-weighted mixture of N+(mustar_k, sigmastar^2),
  # so every conditional moment is the same mixture of the component moments
  u <- p1 *
    (s$sigmastar * .mills_residual(ratio1, .lg_pnorm(ratio1, log_Phi1))$d) +
    p2 * (s$sigmastar * .mills_residual(ratio2, .lg_pnorm(ratio2, log_Phi2))$d)
  # scalar root-find per observation: the mode solves a transcendental equation,
  # so it cannot be vectorised
  m <- .foldnorm_cond_mode(
    epsilon = s$epsilon,
    mu = s$mu,
    sigma_u = s$sigma_u,
    sigma_v = s$sigma_v,
    S = object$S
  )
  if (isTRUE(object$logDepVar)) {
    # Average component exponential moments using the shared stable helper.
    bc1 <- .te_bc(ratio1, s$sigmastar, log_Phi1)
    bc2 <- .te_bc(ratio2, s$sigmastar, log_Phi2)
    res <- data.frame(
      u = u,
      teJLMS = exp(-u),
      teBC = p1 * bc1$teBC + p2 * bc2$teBC,
      m = m,
      teMO = exp(-m),
      teBC_reciprocal = p1 * bc1$teBC_reciprocal + p2 * bc2$teBC_reciprocal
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
# Marginal effects on expected inefficiency for folded normal-normal
# distribution
cmargfoldnorm_Eu <- function(object) {
  st <- .marg_u_setup(object, has_mu = TRUE)
  sigma_u <- exp(st$Wu / 2)
  Lambda <- st$mu / sigma_u
  # E[u] = 2 * s * dnorm(L) + mu * (2 * pnorm(L) - 1)
  # dE/dmu = 2 * pnorm(L) - 1 ;
  # dE/dWu = s * dnorm(L)
  .marg_df(
    .sum_by_variable(list(
      .marg_block(
        st$omega[colnames(st$muHvar) != "(Intercept)"],
        2 * pnorm(Lambda) - 1,
        colnames(st$muHvar)[colnames(st$muHvar) != "(Intercept)"]
      ),
      .marg_block(
        st$delta[colnames(st$uHvar) != "(Intercept)"],
        sigma_u * dnorm(Lambda),
        colnames(st$uHvar)[colnames(st$uHvar) != "(Intercept)"]
      )
    )),
    "Eu_"
  )
}

# Marginal effects on expected exponential efficiency
cmargfoldnorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object, has_mu = TRUE)
  sigma_u <- exp(st$Wu / 2)
  Lambda <- st$mu / sigma_u
  half_L2 <- 0.5 * Lambda^2
  # E[exp(-u)] = P_minus + P_plus with
  #   P_minus = exp(s^2/2 - mu) * Phi(L - s) = exp(lg(L - s) - L^2/2)
  #   P_plus  = exp(s^2/2 + mu) * Phi(-L - s) = exp(lg(-L - s) - L^2/2)
  # written this way the two exponentials never separately overflow.
  P_minus <- exp(.lg_pnorm(Lambda - sigma_u) - half_L2)
  P_plus <- exp(.lg_pnorm(-Lambda - sigma_u) - half_L2)
  # exp(s^2/2 - mu) * dnorm(s - L) and exp(s^2/2 + mu) * dnorm(s + L) are both
  # exactly exp(-L^2/2) / sqrt(2*pi);
  # in dE/dmu they cancel outright
  D <- exp(-half_L2) / sqrt(2 * pi)
  .marg_df(
    .sum_by_variable(list(
      .marg_block(
        st$omega[colnames(st$muHvar) != "(Intercept)"],
        P_plus - P_minus,
        colnames(st$muHvar)[colnames(st$muHvar) != "(Intercept)"]
      ),
      .marg_block(
        st$delta[colnames(st$uHvar) != "(Intercept)"],
        0.5 * sigma_u^2 * (P_minus + P_plus) - sigma_u * D,
        colnames(st$uHvar)[colnames(st$uHvar) != "(Intercept)"]
      )
    )),
    "Eexpu_"
  )
}

# Marginal effects on inefficiency variance
cmargfoldnorm_Vu <- function(object) {
  st <- .marg_u_setup(object, has_mu = TRUE)
  sigma_u <- exp(st$Wu / 2)
  Lambda <- st$mu / sigma_u
  dlambda <- dnorm(Lambda)
  sign_term <- 2 * pnorm(Lambda) - 1
  m1 <- sign_term * st$mu + 2 * sigma_u * dlambda
  # Var(u) = mu^2 + sigma_u^2 - E[u]^2
  .marg_df(
    .sum_by_variable(list(
      .marg_block(
        st$omega[colnames(st$muHvar) != "(Intercept)"],
        2 * st$mu - 2 * sign_term * m1,
        colnames(st$muHvar)[colnames(st$muHvar) != "(Intercept)"]
      ),
      .marg_block(
        st$delta[colnames(st$uHvar) != "(Intercept)"],
        sigma_u^2 - 2 * sigma_u * dlambda * m1,
        colnames(st$uHvar)[colnames(st$uHvar) != "(Intercept)"]
      )
    )),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for folded normal-normal
# distribution
cmargfoldnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_u = 3L, rhs_v = 4L, rhs_mu = 2L)
  mu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossFoldnormUcond", st, 4L, st$muHvar)
  )
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossFoldnormUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossFoldnormUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(mu_part, Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for folded
# normal-normal distribution
cpartfoldnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_u = 3L, rhs_v = 4L, rhs_mu = 2L)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossFoldnormUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}
