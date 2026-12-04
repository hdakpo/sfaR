################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Data: Cross sectional data & Pooled data
# Model: Standard Stochastic Frontier Analysis
# Convolution: truncated normal - normal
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
# mu is a parent location, rather than E[U].
# sigma_u^2 is the parent variance, rather than Var(U).

# Moments and special cases
# Let a = mu/sigma_u and L = phi0(a)/Phi0(a).
# E[U] = mu + sigma_u*L.
# Var(U) = sigma_u^2*(1 - a*L - L^2).
# At mu = 0 the density is half-normal with the same sigma_u.

# Links and parameter order
# Wu_i = uHvar[i, ] %*% delta, Wv_i = vHvar[i, ] %*% phi.
# sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
# mu_i = muHvar[i, ] %*% omega.
# Parameter order: beta, omega, delta, phi.
#-------------------------------------------------------------------------------

# Log-likelihood ----------
# log-likelihood for truncated normal-normal distribution
# Evaluate density and index scores without tail cancellation ----------
.sfa_tnormal_indices <- function(
  mu,
  Wu,
  Wv,
  epsilon,
  S,
  gradient = TRUE,
  mu_ratio = NULL
) {
  lss <- .logspace_add(Wu, Wv)
  invss <- exp(-lss)
  ru <- plogis(Wu - Wv)
  rv <- plogis(Wv - Wu)
  su <- exp(Wu / 2)
  sv <- exp(Wv / 2)
  sst <- exp((Wu + Wv - lss) / 2)
  m <- if (is.null(mu_ratio)) mu / su else rep_len(mu_ratio, length(mu))
  q <- S * epsilon / sv
  sr_all <- exp((Wu - lss) / 2)
  tr_all <- exp((Wv - lss) / 2)
  z <- m * tr_all - q * sr_all
  v <- mu + S * epsilon
  lpz <- pnorm(z, log.p = TRUE)
  lpm <- pnorm(m, log.p = TRUE)
  ll <- -lss / 2 - .HALF_LOG2PI - (v * exp(-lss / 2))^2 / 2 + lpz - lpm
  negative <- which(m < 0)
  if (length(negative)) {
    i <- negative
    lgm <- .lg_pnorm(m[i])
    left <- z[i] < 0
    ll[i[left]] <- -lss[i[left]] /
      2 -
      .HALF_LOG2PI -
      q[i[left]]^2 / 2 +
      .lg_pnorm(z[i[left]]) -
      lgm[left]
    # When z is positive, factor z^2-q^2 using the known negative-prior sign.
    # rv/(1+sqrt(ru)) retains 1-sqrt(ru) when ru rounds to one.
    j <- i[!left]
    difference <- m[j] * tr_all[j] - abs(q[j]) * rv[j] / (1 + sr_all[j])
    ll[j] <- -lss[j] /
      2 -
      .HALF_LOG2PI +
      difference * (abs(q[j]) + z[j]) / 2 +
      lpz[j] -
      lgm[!left]
  }
  # Retain the signed CDF-argument shift when the two arguments nearly agree.
  # The midpoint error is third order in the shift;
  # scores below differentiate the same expression rather than subtracting
  # nearly equal Mills ratios.
  delta <- -m * ru / (1 + tr_all) - q * sr_all
  close <- which(abs(delta) * (1 + abs(m)) < 1e-4)
  if (length(close)) {
    i <- close
    mid <- m[i] + delta[i] / 2
    mmid <- .mills(mid)
    ll[i] <- -lss[i] /
      2 -
      .HALF_LOG2PI -
      (v[i] * exp(-lss[i] / 2))^2 / 2 +
      delta[i] * mmid
  }
  if (!gradient) {
    return(list(ll = ll))
  }
  mz <- .mills(z, lpz)
  mm <- .mills(m, lpm)
  common <- v^2 * invss / 2 - .5
  dzdu <- -rv * (ru * v / sst + z / 2)
  dzdv <- ru * (rv * v / sst - z / 2)
  beta <- S * (v * invss + ru * mz / sst)
  location <- -v * invss + rv * mz / sst - mm / su
  scale <- common * ru + mz * dzdu + m * mm / 2
  noise <- common * rv + mz * dzdv
  if (length(negative)) {
    i <- negative
    posterior <- .mills_residual(z[i])
    prior <- .mills_residual(m[i])
    sr <- sr_all[i]
    tr <- tr_all[i]
    # Conditional/prior moment identities cancel the prior m^2 analytically.
    location[i] <- (tr * posterior$d - prior$d) / su[i]
    scale[i] <- -.5 +
      (rv[i] * posterior$g - 2 * m[i] * tr * posterior$d + m[i] * prior$d) / 2
    residual <- q[i] + sr * posterior$d
    pos <- z[i] >= 0
    residual[pos] <- rv[i[pos]] * v[i[pos]] / sv[i[pos]] + sr[pos] * mz[i[pos]]
    beta[i] <- S * residual / sv[i]
    noise[i] <- -.5 + (residual^2 + ru[i] * posterior$dprime) / 2
  }
  if (length(close)) {
    i <- close
    dmid <- .mills_residual(mid)$d
    prime <- -mmid * dmid
    A <- mmid + delta[i] * prime / 2
    B <- delta[i] * prime
    tminus <- -ru[i] / (1 + tr_all[i])
    ddmu <- tminus / su[i]
    ddbeta <- S * sr_all[i] / sv[i]
    ddWu <- -m[i] *
      tminus /
      2 -
      m[i] * tr_all[i] * ru[i] / 2 -
      q[i] * sr_all[i] * rv[i] / 2
    ddWv <- m[i] * tr_all[i] * ru[i] / 2 + q[i] * sr_all[i] * (1 + rv[i]) / 2
    beta[i] <- S * v[i] * invss[i] + A * ddbeta
    location[i] <- -v[i] * invss[i] + A * ddmu + B / su[i]
    scale[i] <- common[i] * ru[i] + A * ddWu - B * m[i] / 2
    noise[i] <- common[i] * rv[i] + A * ddWv
  }
  list(ll = ll, beta = beta, location = location, scale = scale, noise = noise)
}

ctruncnormlike <- function(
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
  k <- .sfa_tnormal_indices(mu, Wu, Wv, epsilon, S, gradient)
  if (!gradient) {
    return(.finish(k$ll, NULL, wHvar))
  }
  # Gradient
  score <- cbind(
    Xvar * k$beta,
    muHvar * k$location,
    uHvar * k$scale,
    vHvar * k$noise
  )
  .finish(k$ll, score, wHvar)
}

# starting value for the log-likelihood ----------
# starting values for truncated normal-normal distribution
csttruncnorm <- function(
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
    eta0 <- dnorm(a) / pnorm(a)
    eta1 <- (-a) * dnorm(a) / pnorm(a)
    eta2 <- (-a)^2 * dnorm(a) / pnorm(a)
    eta3 <- (-a)^3 * dnorm(a) / pnorm(a)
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
    # equations = theoretical moments - sample moments
    c(
      m2_model - m2,
      m3_model - m3,
      m4_model - m4
    )
  }
  # solve as a least squares problem.
  # The three equations carry different units (sigma^2, sigma^3, sigma^4), so
  # they are divided by the matching powers of m2 to make the loss dimensionless
  # and scale-free.
  moment_loss <- function(par, m2, m3, m4, S) {
    eqs <- moment_equations(par, m2, m3, m4, S)
    if (any(!is.finite(eqs))) {
      return(1e10)
    }
    sum((eqs / c(m2, m2^1.5, m2^2))^2)
  }
  # mu is the badly identified direction, so start from several values of it and
  # keep the best.
  # Three parameters, five starts: negligible.
  start_mu <- c(-1.5, -0.5, 0, 0.5, 1.5) * sqrt(varu_init)
  fit_trunc_mom <- NULL
  for (s0 in start_mu) {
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
  # Accept only estimates that are usable as starting values.
  # Testing the convergence code is not enough: a least-squares loss can report
  # success at an absurd log-variance.
  # The loss must also have come down relative to the trivial fit at the initial
  # point.
  loss0 <- moment_loss(c(0, log(varu_init), log(varv_init)), m2, m3, m4, S)
  usable <- !is.null(fit_trunc_mom) &&
    all(is.finite(fit_trunc_mom$par)) &&
    all(abs(fit_trunc_mom$par[2:3]) < 20) &&
    fit_trunc_mom$value <= loss0
  if (usable) {
    mu <- fit_trunc_mom$estimate <- fit_trunc_mom$par[1]
    varu <- exp(fit_trunc_mom$par[2])
    varv <- exp(fit_trunc_mom$par[3])
  } else {
    mu <- 0
    varu <- varu_init
    varv <- varv_init
  }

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
        S * (mu + sqrt(varu) * dnorm(mu / sqrt(varu)) / pnorm(mu / sqrt(varu))),
      olsObj[-1]
    )
  } else {
    beta <- olsObj
  }
  return(c(beta, omega, delta, phi))
}

# Conditional efficiencies estimation ----------
# efficiencies for truncated normal-normal distribution
ctruncnormeff <- function(object, level) {
  s <- .sfacross_eff_setup(object, has_mu = TRUE, star = TRUE)
  mustar <- s$mu * s$r_v - s$r_u * object$S * s$epsilon
  ratio <- mustar / s$sigmastar
  log_pratio <- pnorm(ratio, log.p = TRUE)
  u <- s$sigmastar * .mills_residual(ratio, .lg_pnorm(ratio, log_pratio))$d
  # log-scale qnorm;
  # see the note in ctruncnormscaleff
  bnd <- .u_bounds(mustar, s$sigmastar, log_pratio, level)
  m <- pmax(mustar, 0)
  if (isTRUE(object$logDepVar)) {
    bc <- .te_bc(ratio, s$sigmastar, log_pratio)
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
# Marginal effects on expected inefficiency for truncated normal-normal
# distribution
cmargtruncnorm_Eu <- function(object) {
  st <- .marg_u_setup(object, has_mu = TRUE)
  sigma_u <- exp(st$Wu / 2)
  Lambda <- st$mu / sigma_u
  dpratio <- .mills(Lambda) # log-scale Mills ratio
  # E[u] = mu + sigma_u * dpratio
  .marg_df(
    .sum_by_variable(list(
      .marg_block(
        st$omega[colnames(st$muHvar) != "(Intercept)"],
        1 - Lambda * dpratio - dpratio^2,
        colnames(st$muHvar)[colnames(st$muHvar) != "(Intercept)"]
      ),
      .marg_block(
        st$delta[colnames(st$uHvar) != "(Intercept)"],
        sigma_u / 2 * ((1 + Lambda^2) * dpratio + Lambda * dpratio^2),
        colnames(st$uHvar)[colnames(st$uHvar) != "(Intercept)"]
      )
    )),
    "Eu_"
  )
}

# Marginal effects on expected exponential efficiency
cmargtruncnorm_Eexpu <- function(object) {
  st <- .marg_u_setup(object, has_mu = TRUE)
  sigma_u <- exp(st$Wu / 2)
  sigma_u2 <- exp(st$Wu)
  Lambda <- st$mu / sigma_u
  shift <- Lambda - sigma_u
  log_Phi_lam <- pnorm(Lambda, log.p = TRUE)
  dpratio <- .mills(Lambda, log_Phi_lam)
  # exp(s^2/2 - mu) * Phi(shift) / Phi(L) = exp(lg(shift) - lg(L)) and
  # exp(s^2/2 - mu) * dnorm(shift) / Phi(L) =
  #   exp(-L^2/2 - log Phi(L)) / sqrt(2*pi);
  # both replace a scale_term that overflows for large sigma_u
  A_p <- exp(.lg_pnorm(shift) - .lg_pnorm(Lambda, log_Phi_lam))
  A_d <- exp(-0.5 * Lambda^2 - log_Phi_lam) / sqrt(2 * pi)
  .marg_df(
    .sum_by_variable(list(
      .marg_block(
        st$omega[colnames(st$muHvar) != "(Intercept)"],
        A_d / sigma_u - (1 + dpratio / sigma_u) * A_p,
        colnames(st$muHvar)[colnames(st$muHvar) != "(Intercept)"]
      ),
      .marg_block(
        st$delta[colnames(st$uHvar) != "(Intercept)"],
        ((st$mu * dpratio / sigma_u2 + sigma_u) *
          A_p -
          (1 + st$mu / sigma_u2) * A_d) *
          sigma_u /
          2,
        colnames(st$uHvar)[colnames(st$uHvar) != "(Intercept)"]
      )
    )),
    "Eexpu_"
  )
}

# Marginal effects on inefficiency variance
cmargtruncnorm_Vu <- function(object) {
  st <- .marg_u_setup(object, has_mu = TRUE)
  sigma_u <- exp(st$Wu / 2)
  sigma_u2 <- exp(st$Wu)
  Lambda <- st$mu / sigma_u
  dpratio <- .mills(Lambda) # log-scale Mills ratio
  m1 <- sigma_u * (Lambda + dpratio)
  m2 <- sigma_u2 * (1 - Lambda * dpratio - dpratio^2)
  # Var(u) = m2;
  # dVar/dmu = (dpratio / sigma_u) * (m1^2 - m2), which is
  # sigma_u * d * ((L + d)(L + 2d) - 1) once expanded.
  .marg_df(
    .sum_by_variable(list(
      .marg_block(
        st$omega[colnames(st$muHvar) != "(Intercept)"],
        dpratio / sigma_u * (m1^2 - m2),
        colnames(st$muHvar)[colnames(st$muHvar) != "(Intercept)"]
      ),
      .marg_block(
        st$delta[colnames(st$uHvar) != "(Intercept)"],
        sigma_u2 *
          (1 -
            0.5 *
              dpratio *
              (Lambda +
                Lambda^3 +
                (2 + 3 * Lambda^2) * dpratio +
                2 * Lambda * dpratio^2)),
        colnames(st$uHvar)[colnames(st$uHvar) != "(Intercept)"]
      )
    )),
    "Vu_"
  )
}

# Marginal effects on conditional inefficiencies ----------
# marginal impact on conditional inefficiencies for truncated normal-normal
# distribution
cmargtruncnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_u = 3L, rhs_v = 4L, rhs_mu = 2L)
  mu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossTruncnormUcond", st, 4L, st$muHvar)
  )
  Wu_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossTruncnormUcond", st, 2L, st$uHvar)
  )
  Wv_part <- .drop_intercept(
    .marg_ad_grad(object, "sfacrossTruncnormUcond", st, 3L, st$vHvar)
  )
  margEff <- .sum_by_variable(list(mu_part, Wu_part, Wv_part))
  colnames(margEff) <- paste0("cEu_", colnames(margEff))
  data.frame(margEff, check.names = FALSE)
}

# Partial effects on conditional inefficiencies ----------
# partial effects of frontier variables on conditional inefficiencies for
# truncated normal-normal distribution
cparttruncnorm_Eu_cond <- function(object) {
  st <- .marg_ad_state(object, rhs_u = 3L, rhs_v = 4L, rhs_mu = 2L)
  partialEff <- .drop_frontier_intercept(
    .marg_ad_grad(object, "sfacrossTruncnormUcond", st, 1L, st$Xvar),
    object
  )
  colnames(partialEff) <- paste0("Pu_", colnames(partialEff))
  data.frame(partialEff, check.names = FALSE)
}
