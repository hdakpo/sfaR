################################################################################
#
# R auxiliary functions for the sfaR package
#
################################################################################

# Normalize positive weights without changing zero-weight rows ----------
.sfa_normalize_weights <- function(weights) {
  n <- sum(weights > 0)
  weights <- weights / max(weights)
  weights / sum(weights) * n
}

# Compute skewness ----------
skewness <- function(x) {
  n <- length(x)
  (sum((x - mean(x))^3) / n) / (sum((x - mean(x))^2) / n)^(3 / 2)
}

# Inverse hessian + variance covariance matrix ----------
## Generalized inverse of a matrix using SVD decomposition ----------
ginvsfaR <- function(X, tol = sqrt(.Machine$double.eps)) {
  if (!is.numeric(X)) {
    stop("'X' must be numeric.")
  }
  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  Xsvd <- svd(X)
  Positive <- Xsvd$d > max(tol * Xsvd$d[1L], 0)
  if (all(Positive)) {
    Xsvd$v %*% (1 / Xsvd$d * t(Xsvd$u))
  } else if (!any(Positive)) {
    array(0, dim(X)[2L:1L])
  } else {
    Xsvd$v[, Positive, drop = FALSE] %*%
      ((1 / Xsvd$d[Positive]) *
        t(Xsvd$u[, Positive, drop = FALSE]))
  }
}

## Wrapper for all inverse hessian approaches ----------
invHess_fun <- function(hess) {
  if (!is.null(hess)) {
    hessev <- tryCatch(
      abs(eigen(hess, symmetric = TRUE, only.values = TRUE)$values),
      error = function(e) e
    )
    if (inherits(hessev, "error")) {
      warning(
        paste0(
          "The Hessian could not be evaluated; ",
          "covariance entries are set to Inf."
        ),
        call. = FALSE,
        immediate. = TRUE
      )
      nParm <- dim(hess)[1]
      invhess <- matrix(Inf, nParm, nParm)
    } else {
      if (min(hessev) > (1e-12 * max(hessev))) {
        ## Use the inverse when the absolute eigenvalues are sufficiently far
        ## from zero.
        invhess <- solve(-hess)
        invhess <- (invhess + t(invhess)) / 2
      } else {
        warning(
          paste0(
            "The Hessian is singular or nearly singular; ",
            "using a generalized inverse."
          ),
          call. = FALSE,
          immediate. = TRUE
        )
        invhess <- ginvsfaR(-as.matrix(hess))
        invhess <- (invhess + t(invhess)) / 2
      }
    }
    invhess
  } else {
    return(NULL)
  }
}

## Variance covariance matrix ----------
vcovObj <- function(mleObj, hessianType, method, nParm) {
  if (hessianType == 1) {
    if (method == "mla") {
      invhess <- matrix(nrow = nParm, ncol = nParm)
      invhess[upper.tri(invhess, diag = TRUE)] <- mleObj$v
      invhess[lower.tri(invhess)] <- t(invhess)[lower.tri(invhess)]
      invhess <- (invhess + t(invhess)) / 2
    } else {
      if (method == "trust") {
        invhess <- invHess_fun(hess = -mleObj$hessian)
      } else {
        invhess <- invHess_fun(hess = mleObj$hessian)
      }
    }
  } else {
    if (hessianType == 2) {
      if (method %in% c("bfgs", "bhhh", "nr", "nm")) {
        invhess <- invHess_fun(hess = mleObj$hessian)
      } else {
        hess <- -crossprod(mleObj$gradL_OBS)
        invhess <- invHess_fun(hess = hess)
      }
    }
  }
  invhess
}

# S3methods ----------
efficiencies <- function(object, ...) {
  UseMethod("efficiencies", object)
}

ic <- function(object, ...) {
  UseMethod("ic", object)
}

marginal <- function(object, ...) {
  UseMethod("marginal", object)
}

# Null-Coalescing Operator ----------
# Internal helper used by optimizer adapters and other functions.
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# Helpers (likelihoods, starting values, efficiencies) ----------
# Conventions used throughout:
#   epsilon = Yvar - Xvar %*% beta      composed error
#   Wu      = log(sigma_u^2)            log squared inefficiency scale
#   Wv      = log(sigma_v^2)            log variance of the noise term
#   S       = +1 production, -1 cost
# Numerical conventions:
#   * Anything of the form log(exp(a) + exp(b)) goes through .logspace_add
#     so exp() never overflows.
#   * The variance shares Su/sigma_sq and Sv/sigma_sq are computed with
#     plogis(Wu - Wv) and plogis(Wv - Wu).
#     Writing them as 1 - Sv/sigma_sq loses all precision once the two variances
#     differ by ~1e15.
#   * sigmastar = exp(0.5 * (Wu + Wv - log_sigma_sq)) rather than
#     sqrt(Su * Sv / sigma_sq), because Su * Sv overflows at Wu + Wv > 709.
#   * Inverse Mills ratios are always formed in log space.
#     The raw quotient dnorm(z) / pnorm(z) eventually underflows in both terms
#    (NaN at z = -40 in the tested R build), invalidating an otherwise finite
#     score.
# Constants
.HALF_LOG2PI <- 0.5 * log(2 * pi)

# log(exp(a) + exp(b)) without overflow
.logspace_add <- function(a, b) {
  m <- pmax(a, b)
  ans <- m + log1p(exp(-abs(a - b)))
  i <- is.infinite(m)
  ans[i] <- m[i]
  ans
}

# log(1 - exp(x)) for x < 0
# Two branches because log1p(-exp(x)) loses precision as x approaches 0 and
# log(-expm1(x)) loses it as x runs to -Inf.
# The pmin() guards the case where rounding pushes x to exactly 0, which would
# otherwise return -Inf.
.log1mexp <- function(x) {
  x <- pmin(x, -1e-300) # was -.Machine$double.xmin
  out <- x
  big <- x > -log(2)
  out[big] <- log(-expm1(x[big]))
  out[!big] <- log1p(-exp(x[!big]))
  out
}

# 0.5 * x^2 + log(Phi(x)), i.e. log(exp(x^2 / 2) * Phi(x))
# This combination shows up whenever an exponential-type density is convolved
# with a normal.
# Computing it as written cancels two large numbers in the left tail, so below
# -30 we use the asymptotic expansion of the Mills ratio.
# It also yields the inverse Mills ratio from the same calculation: phi(x) /
# Phi(x) is
# exp(-.HALF_LOG2PI - .lg_pnorm(x)).
.lg_pnorm <- function(x, log_Phi = pnorm(x, log.p = TRUE)) {
  out <- 0.5 * x^2 + log_Phi
  tail <- x < -30
  if (any(tail)) {
    z <- x[tail]
    u <- 1 / z^2
    out[tail] <- -log(-z) -
      .HALF_LOG2PI +
      log1p(u * (-1 + u * (3 + u * (-15 + u * (105 - 945 * u)))))
  }
  out
}

# inverse Mills ratio phi(z) / Phi(z), in log space
.mills <- function(z, log_Phi = pnorm(z, log.p = TRUE)) {
  exp(-.HALF_LOG2PI - .lg_pnorm(z, log_Phi))
}


# lg_pnorm(a) - lg_pnorm(b) for a > b, with gap = a - b supplied analytically
.lg_pnorm_gap <- function(a, gap, lg_a, lg_b) {
  mid <- a - 0.5 * gap
  by_mid <- gap *
    .mills_residual(mid, .lg_pnorm(mid, pnorm(mid, log.p = TRUE)))$d
  raw <- lg_a - lg_b
  ifelse(gap^2 * by_mid < 1.2e-15 * sqrt(1 + lg_a^2) * (1 + mid^2), by_mid, raw)
}

# log(Phi(hi)) - log(Phi(lo)) for hi > lo, with gap = hi - lo supplied
# Companion to .lg_pnorm_gap, using d/dx log(Phi(x)) = phi(x)/Phi(x).
# NOTE the reference point is the LOWER one here, where .lg_pnorm_gap takes the
# upper: both return (larger) - (smaller) > 0.
.log_pnorm_gap <- function(lo, gap, lp_lo, lp_hi) {
  mid <- lo + 0.5 * gap
  by_mid <- gap * exp(-.HALF_LOG2PI - .lg_pnorm(mid, pnorm(mid, log.p = TRUE)))
  raw <- lp_hi - lp_lo
  ifelse(
    gap^2 * by_mid < 1.2e-15 * sqrt(1 + lp_hi^2) * (1 + mid^2),
    by_mid,
    raw
  )
}

# log{Phi(hi) - Phi(lo)} for lo <= hi, gap = hi - lo supplied analytically
.log_pnorm_diff <- function(lo, hi, gap) {
  use_lower <- lo + hi <= 0
  out <- numeric(length(lo))
  if (any(use_lower)) {
    i <- use_lower
    lp_lo <- pnorm(lo[i], log.p = TRUE)
    lp_hi <- pnorm(hi[i], log.p = TRUE)
    out[i] <- lp_hi +
      .log1mexp(-.log_pnorm_gap(lo[i], gap[i], lp_lo, lp_hi))
  }
  if (any(!use_lower)) {
    i <- !use_lower
    lp_nlo <- pnorm(lo[i], lower.tail = FALSE, log.p = TRUE) # = log Phi(-lo)
    lp_nhi <- pnorm(hi[i], lower.tail = FALSE, log.p = TRUE) # = log Phi(-hi)
    out[i] <- lp_nlo +
      .log1mexp(-.log_pnorm_gap(-hi[i], gap[i], lp_nhi, lp_nlo))
  }
  out
}

# attach the weighted log-likelihood and score
.finish <- function(ll, score, wHvar) {
  zero <- wHvar == 0
  ll[zero] <- 0
  ll <- ll * wHvar
  if (!is.null(score)) {
    score[zero, ] <- 0
    attr(ll, "gradient") <- score * wHvar
  }
  ll
}

# Avoid Inf values when residuals land at the threshold (in starting values)
.safe_log_abs <- function(x, floor_q = 1e-6) {
  a <- abs(x)
  log(pmax(a, floor_q * stats::median(a[a > 0])))
}

# Control whether initialization adjustments produce warnings.
# The moment diagnostics remain attached when warnings are suppressed.
.sfa_mom_quiet <- function() isTRUE(getOption("sfaR.mom.quiet", FALSE))

# Remove custom attributes before passing parameters to TMB.
# Preserve names, dimensions and dimension names.
# Apply the same cleanup to lists of parameter blocks.
.sfa_bare_para <- function(p) {
  if (is.list(p)) {
    return(lapply(p, .sfa_bare_para))
  }
  a <- attributes(p)
  keep <- a[intersect(names(a), c("names", "dim", "dimnames"))]
  attributes(p) <- if (length(keep)) keep else NULL
  p
}

# Control whether moment attributes include detailed cumulant and scale
# diagnostics.
.sfa_mom_detail <- function() isTRUE(getOption("sfaR.mom.detail", FALSE))

# Record the moment solution, any adjustment and the reason for a fallback.
.sfa_mom_attach <- function(
  start,
  family,
  exact,
  reason = NULL,
  detail = list()
) {
  exact <- isTRUE(exact)
  if (!exact && !.sfa_mom_quiet()) {
    warning(
      family,
      ": adjusted or fallback starting values were used (",
      if (is.null(reason)) {
        "the moment equations were not matched exactly"
      } else {
        reason
      },
      paste0(
        "). ",
        "See the 'mom' attribute for initialization details."
      ),
      call. = FALSE
    )
  }
  attr(start, "mom") <- if (.sfa_mom_detail()) {
    c(list(family = family, exact = exact, reason = reason), detail)
  } else {
    c(
      family = family,
      exact = if (exact) "TRUE" else "FALSE",
      reason = if (is.null(reason)) NA_character_ else reason
    )
  }
  start
}

# Extract cross-sectional SFA model matrices (one matrix)
.sfacross_model_matrices <- function(object, has_mu = FALSE) {
  if (!is.null(object$.sfacross_cache)) {
    return(object$.sfacross_cache)
  }
  mm <- function(r) {
    model.matrix(object$formula, data = object$dataTable, rhs = r)
  }
  out <- list(
    Yvar = as.numeric(model.response(
      model.frame(object$formula, data = object$dataTable),
      "numeric"
    )),
    Xvar = mm(1L)
  )
  if (has_mu) {
    out$muHvar <- mm(2L)
  }
  out$uHvar <- mm(if (has_mu) 3L else 2L)
  out$vHvar <- mm(if (has_mu) 4L else 3L)
  out
}

# fitted-data state shared by the efficiency functions
.sfacross_eff_setup <- function(
  object,
  has_mu = FALSE,
  star = FALSE,
  shape = FALSE
) {
  mm <- .sfacross_model_matrices(object, has_mu = has_mu)
  p <- object$mlParam
  beta <- p[seq_len(object$nXvar)]
  off <- object$nXvar
  mu <- NULL
  if (has_mu) {
    mu <- drop(mm$muHvar %*% p[off + seq_len(object$nmuZUvar)])
    off <- off + object$nmuZUvar
  }
  delta <- p[off + seq_len(object$nuZUvar)]
  phi <- p[off + object$nuZUvar + seq_len(object$nvZVvar)]
  Wu <- drop(mm$uHvar %*% delta)
  Wv <- drop(mm$vHvar %*% phi)
  out <- list(
    mm = mm,
    beta = beta,
    delta = delta,
    phi = phi,
    mu = mu,
    Wu = Wu,
    Wv = Wv,
    epsilon = drop(mm$Yvar - mm$Xvar %*% beta),
    predY = drop(mm$Xvar %*% beta),
    sigma_u = exp(Wu / 2),
    sigma_v = exp(Wv / 2)
  )
  if (star) {
    # variance-sum families only
    out$log_sigma_sq <- .logspace_add(Wu, Wv) # exp(Wu) + exp(Wv) overflows
    out$r_u <- plogis(Wu - Wv) # sigma_u^2 / sigma^2, exact at any ratio
    out$r_v <- plogis(Wv - Wu)
    out$sigmastar <- exp(0.5 * (Wu + Wv - out$log_sigma_sq))
  }
  # Read shape parameters independently of the conditional normal scale.
  if (shape) {
    out$log_shape <- p[off + object$nuZUvar + object$nvZVvar + 1L]
    out$shape <- exp(out$log_shape)
  }
  out
}

# fitted-data state for the truncated normal with the scaling property
# Same role as .sfacross_eff_setup, but for the one parameter layout that does
# not fit it: the parent-normal location is tau * exp(usca), the standard
# deviation is exp(cu/2 + usca),
# usca = uHvar[, -1] %*% delta,
# and Wu = cu + 2 * usca.
# The base location tau and base log variance cu are separate scalars.
.sfacross_scal_setup <- function(object) {
  nDelta <- object$nuZUvar - 1L
  p <- object$mlParam
  beta <- p[seq_len(object$nXvar)]
  delta <- p[object$nXvar + seq_len(nDelta)]
  tau <- p[object$nXvar + nDelta + 1L]
  cu <- p[object$nXvar + nDelta + 2L]
  phi <- p[object$nXvar + nDelta + 2L + seq_len(object$nvZVvar)]
  prepared <- .sfacross_model_matrices(object, has_mu = TRUE)
  Yvar <- prepared$Yvar
  Xvar <- prepared$Xvar
  uHvar <- prepared$uHvar
  vHvar <- prepared$vHvar
  uHvarNoInt <- uHvar[, -1, drop = FALSE]
  usca <- drop(uHvarNoInt %*% delta)
  Wu <- cu + 2 * usca
  Wv <- drop(vHvar %*% phi)
  log_sigma_sq <- .logspace_add(Wu, Wv)
  list(
    nDelta = nDelta,
    beta = beta,
    delta = delta,
    tau = tau,
    cu = cu,
    phi = phi,
    Yvar = Yvar,
    Xvar = Xvar,
    uHvar = uHvar,
    uHvarNoInt = uHvarNoInt,
    vHvar = vHvar,
    usca = usca,
    hi = exp(usca), # the scaling factor h_i
    musca = tau * exp(usca),
    Wu = Wu,
    Wv = Wv,
    epsilon = drop(Yvar - Xvar %*% beta),
    predY = drop(Xvar %*% beta),
    log_sigma_sq = log_sigma_sq,
    r_u = plogis(Wu - Wv),
    r_v = plogis(Wv - Wu),
    sigmastar = exp(0.5 * (Wu + Wv - log_sigma_sq)),
    # Lambda = tau / exp(cu/2) is a SCALAR: that is the scaling property
    Lambda = tau / exp(cu / 2)
  )
}

# d(z) = z + phi(z) / Phi(z), together with g(z) = 1 + z * d(z) and
# d'(z) = 1 - Mills(z) * d(z).
# d is the "Mills residual".
# It is the natural quantity here because the Lindley and uniform kernels both
# reduce to it, and because computing z + phi(z) / Phi(z) directly cancels two
# numbers of size |z| to leave a result of size 1 / |z|.
# Below -25 all three switch to their asymptotic expansions in u = 1 / z^2,
# which is where the direct forms start to lose more digits than the series
# truncation costs.
.mills_residual <- function(z, lg = .lg_pnorm(z)) {
  mills <- exp(-.HALF_LOG2PI - lg)
  d <- mills + z
  g <- 1 + z * d
  dprime <- 1 - mills * d
  tail <- z < -25
  if (any(tail)) {
    x <- -z[tail]
    u <- 1 / x^2
    d[tail] <- (1 + u * (-2 + u * (10 + u * (-74 + u * (706 - 8162 * u))))) / x
    g[tail] <- u * (2 + u * (-10 + u * (74 + u * (-706 + 8162 * u))))
    dprime[tail] <- u * (1 + u * (-6 + u * (50 + u * (-518 + 6354 * u))))
  }
  list(d = d, g = g, dprime = dprime)
}

# Log exponential tilt of a normal law truncated below zero
# Returns L(r + h) - L(r), where L(x) = x^2/2 + log(Phi(x)).
# The signed shift h is supplied separately so a small shift is retained even
# when r + h rounds to r.
# For U ~ N+(r*s, s^2), h = -s gives
# log E[exp(-U)]
# and h = s gives log E[exp(U)].
# In the right/central region the quadratic difference is factored.
# When both arguments are in the left tail, the normal-tail expansion gives a
# log1p ratio and a small correction, without subtracting quadratic terms.
# A midpoint integral of L'(x) is used for very small shifts;
# its relative error is of second order in the shift.
# Cross-region evaluations use stable L values.
.normal_tilt_log <- function(
  ratio,
  shift,
  log_Phi = pnorm(ratio, log.p = TRUE)
) {
  sizes <- c(length(ratio), length(shift), length(log_Phi))
  if (any(sizes == 0L)) {
    return(numeric())
  }
  n <- max(sizes)
  if (any(!sizes %in% c(1L, n))) {
    stop(
      "Normal-tilt arguments must have length one or a common length.",
      call. = FALSE
    )
  }
  r <- rep_len(ratio, n)
  h <- rep_len(shift, n)
  lp <- rep_len(log_Phi, n)
  out <- rep(NA_real_, n)
  valid <- is.finite(r) & is.finite(h) & !is.na(lp) & lp <= 0
  zero <- valid & h == 0
  out[zero] <- 0
  use <- which(valid & !zero)
  if (!length(use)) {
    return(out)
  }
  x <- r[use]
  a <- h[use]
  y <- x + a
  value <- numeric(length(use))
  left <- x < -25 & y < -25
  if (any(left)) {
    b <- x[left]
    z <- y[left]
    t <- a[left] / b
    leading <- -log1p(t)
    # log1p loses relative accuracy when a/b is very close to -1.
    wide <- t < -0.5
    leading[wide] <- log(-b[wide]) - log(-z[wide])
    correction <- function(q) {
      u <- (1 / q)^2
      log1p(
        u *
          (-1 +
            u *
              (3 +
                u *
                  (-15 +
                    u *
                      (105 +
                        u *
                          (-945 +
                            u *
                              (10395 +
                                u *
                                  (-135135 + u * (2027025 - 34459425 * u))))))))
      )
    }
    value[left] <- leading + correction(z) - correction(b)
  }
  central <- x >= -25 & y >= -25
  if (any(central)) {
    b <- x[central]
    a1 <- a[central]
    v <- a1 * (b + a1 / 2) + pnorm(y[central], log.p = TRUE) - lp[use[central]]
    value[central] <- v
  }
  cross <- !left & !central
  if (any(cross)) {
    value[cross] <- .lg_pnorm(y[cross]) - .lg_pnorm(x[cross], lp[use[cross]])
  }
  # Apply across the branch boundary as well: a tiny shift may cross -25.
  small_limit <- ifelse(
    x < -25,
    1e-6 * abs(x),
    ifelse(x < 0, 1e-4 * pmax(1, abs(x)), 1e-4 / (1 + abs(x)))
  )
  small <- abs(a) <= small_limit
  if (any(small)) {
    value[small] <- a[small] * .mills_residual(x[small] + a[small] / 2)$d
  }
  out[use] <- value
  out
}

# Battese-Coelli factors for a normal law truncated below zero
# For U ~ N+(r*s, s^2), evaluates E[exp(-U)] and E[exp(U)] from stable signed
# normal tilts.
# The latter is the mean reciprocal efficiency, not the reciprocal of the
# former.
# Positive moment overflow is returned as Inf;
# negative-tilt underflow is returned as zero.
# These are not missing values.
.te_bc <- function(ratio, sigmastar, log_Phi = pnorm(ratio, log.p = TRUE)) {
  s <- sigmastar
  s[!is.finite(s) | s < 0] <- NA_real_
  list(
    teBC = exp(.normal_tilt_log(ratio, -s, log_Phi)),
    teBC_reciprocal = exp(.normal_tilt_log(ratio, s, log_Phi))
  )
}

# Horrace-Schmidt confidence bounds for u | epsilon under N+(mustar, s^2).
# Solving F(t) = p gives t = mustar + s * qnorm(1 - Phi(r) * (1 - p));
# the qnorm is done on the log scale so that Phi(r) may underflow harmlessly.
.u_bounds <- function(mustar, sigmastar, log_pratio, level) {
  alpha <- (1 - level) / 2
  list(
    uLB = mustar +
      sigmastar *
        qnorm(log1p(-alpha) + log_pratio, lower.tail = FALSE, log.p = TRUE),
    uUB = mustar +
      sigmastar *
        qnorm(log(alpha) + log_pratio, lower.tail = FALSE, log.p = TRUE)
  )
}

# 0.5 * x^2 + log(phi(x) + x * Phi(x));
# the Rayleigh analogue of .lg_pnorm.
# phi(x) + x * Phi(x) cancels to order 1/x^2 and both terms underflow past
# x = -38, so below -25 we use phi(x) * (1/x^2 - 3/x^4 + 15/x^6 - ...).
.lg_h1 <- function(x) {
  out <- numeric(length(x))
  tail <- x < -25
  if (any(!tail)) {
    z <- x[!tail]
    out[!tail] <- 0.5 * z^2 + log(dnorm(z) + z * pnorm(z))
  }
  if (any(tail)) {
    z <- x[tail]
    v <- (1 / z)^2
    # P(v) = 1 - 3v + 15v^2 - ...;
    # write log(v) as -2*log(-z) so the logarithm remains finite if v itself
    # underflows.
    coeff <- c(
      1,
      -3,
      15,
      -105,
      945,
      -10395,
      135135,
      -2027025,
      34459425,
      -654729075
    )
    p <- rep(coeff[length(coeff)], length(v))
    for (j in (length(coeff) - 1L):1L) {
      p <- coeff[j] + v * p
    }
    out[tail] <- -.HALF_LOG2PI - 2 * log(-z) + log(p)
  }
  out
}

# Evaluate log(cosh(x)) without overflowing the intermediate cosh(x).
.logcosh <- function(x) {
  a <- abs(x)
  a + log1p(exp(-2 * a)) - log(2)
}

# guard against non-positive fitted values in the level-dependent-variable case
.check_predY <- function(predY) {
  if (any(predY <= 0)) {
    warning(
      paste(
        "Some predicted response values are negative. ",
        "Normalized inefficiency is undefined for these observations; ",
        "returning NaN.",
        sep = "\n"
      ),
      call. = FALSE
    )
    predY[predY <= 0] <- NaN
  }
  predY
}

# efficiency scores when the dependent variable is in levels
.te_levels <- function(predY, x, S) {
  if (S == 1) (predY - x) / predY else predY / (predY + x)
}

# Return row maxima without an R-level apply() loop.
.row_max <- function(m) {
  m[cbind(seq_len(nrow(m)), max.col(m, ties.method = "first"))]
}

# Accept finite log weights and -Inf zero-weight nodes.
# Reject NA, NaN, +Inf, empty rules, and rules whose weights are all zero.
.sfa_logw_ok <- function(logw) {
  !anyNA(logw) && all(logw < Inf) && any(logw > -Inf)
}

# shared quadrature core
# Given node images and log weights for Integral w(t) g(t) dt, build the
# log-integral and closures returning posterior means.
.sfa_quad_core <- function(node_g, log_node_w, su_sv, eps_sv) {
  # A is affine in node_g, so every moment below follows from E[node_g^k]
  A <- if (is.matrix(node_g)) {
    su_sv * node_g + eps_sv
  } else {
    outer(su_sv, node_g) + eps_sv
  }
  log_terms <- -0.5 * A * A
  log_terms <- if (is.matrix(log_node_w)) {
    log_terms + log_node_w
  } else {
    sweep(log_terms, 2L, log_node_w, "+")
  }
  row_max <- .row_max(log_terms)
  bad_row <- !is.finite(row_max)
  row_max[bad_row] <- 0
  pw <- exp(log_terms - row_max)
  pw[!is.finite(pw)] <- 0
  qsum <- rowSums(pw)
  bad_row <- bad_row | !is.finite(qsum) | qsum <= 0
  list(
    # the -.HALF_LOG2PI dropped from the matrix is restored here
    log_integral = row_max + log(qsum) - .HALF_LOG2PI,
    bad_row = bad_row,
    pw = pw,
    qsum = qsum,
    # the normal argument itself, for families whose scores need posterior means
    # of A rather than of the node image alone
    A = A,
    # posterior mean of a length-Q node vector, as a matrix-vector product
    pmean = function(v) as.numeric(pw %*% v) / qsum,
    # posterior mean of a full N x Q matrix, for a bounded integrand such as
    # exp(-sigma_u g), which is at most 1
    pmean_mat = function(Z) rowSums(pw * Z) / qsum,
    # posterior mean of either shape, so a family with an i-dependent node image
    # does not have to branch at every call site
    pmean_any = function(Z) {
      if (is.matrix(Z)) rowSums(pw * Z) / qsum else as.numeric(pw %*% Z) / qsum
    },
    # same, for an integrand that would overflow: exp(+sigma_u g) reaches Inf
    # well before the exponent hits 710, so it is taken through its own row
    # maximum rather than formed and then averaged
    pmean_mat_log = function(logZ) {
      lt <- log_terms + logZ
      rm2 <- .row_max(lt)
      bad2 <- !is.finite(rm2)
      rm2[bad2] <- 0
      s2 <- rowSums(exp(lt - rm2))
      out <- exp(rm2 + log(s2) - row_max - log(qsum))
      out[bad2] <- NA_real_
      out
    }
  )
}

# the beta, Wu and Wv scores from the first two node-image moments
.sfa_quad_scores <- function(core, su_sv, eps_sv, inv_sigma_v, g1, g2) {
  m1 <- core$pmean(g1)
  m2 <- core$pmean(g2)
  EA <- eps_sv + su_sv * m1
  EA2 <- eps_sv^2 + 2 * eps_sv * su_sv * m1 + su_sv^2 * m2
  list(
    beta = EA * inv_sigma_v,
    # E[-0.5 A C] with C = su_sv * g;
    # equals -0.5 * (EA2 - eps_sv * EA)
    Wu = -0.5 * su_sv * (eps_sv * m1 + su_sv * m2),
    Wv = 0.5 * EA2 - 0.5,
    m1 = m1,
    m2 = m2
  )
}

# finite sentinel for a trial point the method cannot evaluate
.sfa_invalid <- function(N, K) {
  ll <- rep(-1e100, N)
  attr(ll, "gradient") <- matrix(0, nrow = N, ncol = K)
  ll
}

# Normalize simulated-likelihood controls
.normalize_sl_control <- function(control = list(), antithetics = FALSE) {
  defaults <- list(
    nSim = 300L,
    simType = "halton",
    seed = 12345L,
    prime = 2L,
    burn = 100L,
    leap = 0L
  )
  if (
    !is.list(control) ||
      (length(control) &&
        (is.null(names(control)) ||
          anyNA(names(control)) ||
          any(!nzchar(names(control))) ||
          anyDuplicated(names(control))))
  ) {
    stop("SL controls must be a named list with unique names.", call. = FALSE)
  }
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown)) {
    stop(
      "Unknown SL controls: ",
      paste(unknown, collapse = ", "),
      call. = FALSE
    )
  }
  out <- utils::modifyList(defaults, control)
  out$simType <- .sfa_choice(
    out$simType,
    c(
      "random",
      "uniform",
      "antithetic",
      "mlhs",
      "halton",
      "ghalton",
      "sobol",
      "sobol_shift"
    ),
    "simType"
  )
  .sfa_logical(antithetics, "antithetics")
  if (antithetics) {
    if (!out$simType %in% c("uniform", "antithetic")) {
      stop(
        "'antithetics = TRUE' requires simType = 'uniform' or 'antithetic'.",
        call. = FALSE
      )
    }
    out$simType <- "antithetic"
  }
  for (nm in c("nSim", "seed", "prime", "burn", "leap")) {
    out[[nm]] <- .sfa_number(
      out[[nm]],
      paste0("SL ", nm),
      if (nm == "nSim") 1 else 0,
      integer = TRUE
    )
  }
  if (out$simType == "antithetic" && out$nSim %% 2L) {
    stop("Antithetic 'nSim' must be even.", call. = FALSE)
  }
  if (out$simType %in% c("halton", "ghalton")) {
    base <- out$prime
    if (
      base < 2L ||
        (base > 3L && any(base %% seq.int(2L, floor(sqrt(base))) == 0L))
    ) {
      stop("Halton 'prime' must be prime.", call. = FALSE)
    }
    if ((as.double(out$leap) + 1) %% base == 0) {
      stop("Halton leap+1 must be coprime to its prime base.", call. = FALSE)
    }
  }
  out
}

# per-family data for the shared shape-family backend
# Model names are listed rather than built: sfacrossGammaSL and
# sfacrossNakagamiSL do not follow one pattern.
# de_data and sl_data name which data layout each family's TMB models declare.
.shape_specs <- list(
  weibull = list(
    bound_arg = "log_k_bounds",
    ucond_stem = "sfacrossWeibull",
    de_data = "x", # de_x, de_log_x, de_log_base_weight
    sl_data = "string", # DATA_STRING(simType), TMB simulation-type field
    gl_alpha = 0, # static rule, built once and shipped as data
    gl_data = "log_x", # DATA_VECTOR(gL_log_x, gL_logw)
    like = c(
      gl = "cweibullnormlikeGL",
      de = "cweibullnormlikeDE",
      sl = "cweibullnormlikeSL"
    ),
    model = c(
      gl = "sfacrossWeibullGL",
      de = "sfacrossWeibullDE",
      sl = "sfacrossWeibullSL"
    )
  ),
  lognormal = list(
    bound_arg = NULL, # no trailing scalar: mu is a covariate BLOCK
    has_mu = TRUE, # base_data gains muHvar and nmuZUvar
    ucond_stem = "sfacrossLognormal",
    de_data = "x", # de_x, de_log_x, de_log_base_weight
    sl_data = "string", # DATA_STRING(simType), TMB simulation-type field
    gh_data = "x", # gH_x, gH_logw -- PHYSICISTS' nodes, sum(w) = sqrt(pi)
    like = c(
      gh = "clognormlikeGH",
      de = "clognormlikeDE",
      sl = "clognormlikeSL"
    ),
    model = c(
      gh = "sfacrossLognormalGH",
      de = "sfacrossLognormalDE",
      sl = "sfacrossLognormalSL"
    )
  ),
  gamma = list(
    bound_arg = "logP_bounds",
    ucond_stem = "sfacrossGamma",
    de_data = "x", # de_x, de_log_x, de_log_base_weight
    sl_data = "string", # DATA_STRING(simType)
    like = c(
      pcf = "cgammanormlikePCF",
      gl = "cgammanormlikeGL",
      de = "cgammanormlikeDE",
      sl = "cgammanormlikeSL"
    ),
    model = c(
      pcf = "sfacrossGammaPCF",
      gl = "sfacrossGammaGL",
      de = "sfacrossGammaDE",
      sl = "sfacrossGammaSL"
    )
  ),
  nakagami = list(
    bound_arg = "log_mu_bounds",
    ucond_stem = "sfacrossNakagami",
    de_data = "x", # DATA_VECTOR(de_x, de_log_x, de_log_base_weight)
    sl_data = "string",
    like = c(
      pcf = "cnakagaminormlikePCF",
      gl = "cnakagaminormlikeGL",
      de = "cnakagaminormlikeDE",
      sl = "cnakagaminormlikeSL"
    ),
    model = c(
      pcf = "sfacrossNakagamiPCF",
      gl = "sfacrossNakagamiGL",
      de = "sfacrossNakagamiDE",
      sl = "sfacrossNakagamiSL"
    )
  ),
  birnsaun = list(
    bound_arg = "log_alpha_bounds",
    ucond_stem = "sfacrossBirnSaun",
    de_data = "x", # de_x, de_log_x, de_log_base_weight
    sl_data = "string", # DATA_STRING(simType)
    gh_data = "z", # gh_z, gh_logw -- normal nodes, unit weights
    # Use 160 Hermite nodes for Birnbaum-Saunders calculations.
    # A narrow posterior peak can still be missed by a fixed rule;
    # SL remains the default likelihood method for this family.
    nGH_default = 160L,
    de_check = function(rule, startVal, nXvar, nuZUvar, nvZVvar) {
      # alpha at the starting values;
      # the rule is fixed thereafter, so this is the alpha the grid has to
      # resolve
      alpha <- exp(startVal[nXvar + nuZUvar + nvZVvar + 1L])
      .birnsaun_de_rule(rule, alpha)
      invisible(TRUE)
    },
    like = c(
      gh = "cbirnsaunnormlikeGH",
      de = "cbirnsaunnormlikeDE",
      sl = "cbirnsaunnormlikeSL"
    ),
    model = c(
      gh = "sfacrossBirnSaunGH",
      de = "sfacrossBirnSaunDE",
      sl = "sfacrossBirnSaunSL"
    )
  ),
  invgauss = list(
    bound_arg = "log_kappa_bounds",
    ucond_stem = "sfacrossInvGauss",
    de_data = "x", # de_x, de_log_x, de_log_base_weight
    sl_data = "string", # DATA_STRING(simType)
    gl_alpha = -0.5, # the weight IS the Gamma(1/2, 1) density
    gl_data = "t", # DATA_VECTOR(gl_t, gl_logw)
    de_check = function(rule, startVal, nXvar, nuZUvar, nvZVvar) {
      # The exp-sinh grid is fixed and kappa does not enter it, so whether the
      # rule resolves the Gamma(1/2,1) density is a property of the grid alone.
      # .invgauss_rule_from() currently decides that from inside
      # cinvgaussnormlikeDE, on every evaluation, and stop()s from inside the
      # objective when it fails.
      # Run it once, here, like the BS does.
      # `rule` arrives from .de_rule(), so it is log_x/logw;
      # the checker wants the generator's logt/logw spelling.
      .invgauss_rule_from(
        "de",
        de = list(logt = rule$log_x, logw = rule$logw)
      )
      invisible(TRUE)
    },
    like = c(
      gl = "cinvgaussnormlikeGL",
      de = "cinvgaussnormlikeDE",
      sl = "cinvgaussnormlikeSL"
    ),
    model = c(
      gl = "sfacrossInvGaussGL",
      de = "sfacrossInvGaussDE",
      sl = "sfacrossInvGaussSL"
    )
  ),
  betaexpo = list(
    bound_arg = "log_shape_bounds",
    ucond_stem = "sfacrossBetaExpo",
    de_data = "t01", # DATA_VECTOR(de01_logt/_log1mt/_logw)
    sl_data = "string", # DATA_STRING(simType)
    like = c(
      gj = "cbetaexponormlikeGJ",
      de = "cbetaexponormlikeDE",
      sl = "cbetaexponormlikeSL"
    ),
    model = c(
      gj = "sfacrossBetaExpoGJ",
      de = "sfacrossBetaExpoDE",
      sl = "sfacrossBetaExpoSL"
    )
  ),
  gengamma = list(
    bound_arg = "log_shape_bounds",
    ucond_stem = "sfacrossGenGamma",
    de_data = "x", # DATA_VECTOR(de_x/de_log_x/de_log_base_weight)
    sl_data = "string", # DATA_STRING(simType), not simTypeCode
    de_check = function(rule, startVal, nXvar, nuZUvar, nvZVvar) {
      # a = d/p at the starting values;
      # the exp-sinh grid is fixed thereafter, so this is the shape it has to
      # resolve.
      # `rule` arrives already normalized by .de_rule, so it carries log_x, x
      # and log_base_weight and needs no further conversion.
      nK <- nXvar + nuZUvar + nvZVvar + 2L
      .gengamma_check_rule(rule, exp(startVal[nK - 1L] - startVal[nK]))
      invisible(TRUE)
    },
    like = c(
      gl = "cgengammanormlikeGL",
      de = "cgengammanormlikeDE",
      sl = "cgengammanormlikeSL"
    ),
    model = c(
      gl = "sfacrossGenGammaGL",
      de = "sfacrossGenGammaDE",
      sl = "sfacrossGenGammaSL"
    )
  ),
  gb2 = list(
    bound_arg = "log_shape_bounds",
    ucond_stem = "sfacrossGB2",
    de_data = "t01", # DATA_VECTOR(de01_logt/_log1mt/_logw)
    sl_data = "string", # DATA_STRING(simType)
    like = c(
      gj = "cgb2normlikeGJ",
      de = "cgb2normlikeDE",
      sl = "cgb2normlikeSL"
    ),
    model = c(
      gj = "sfacrossGB2GJ",
      de = "sfacrossGB2DE",
      sl = "sfacrossGB2SL"
    )
  )
)

# DE data for a TMB datList, in the convention that family declares
.de_tmb_data <- function(rule, de_data) {
  switch(
    de_data,
    logt = list(de_logt = rule$log_x, de_logw = rule$logw),
    x = list(
      de_x = rule$x,
      de_log_x = rule$log_x,
      de_log_base_weight = rule$log_base_weight
    ),
    t01 = list(
      de01_logt = rule$logt,
      de01_log1mt = rule$log1mt,
      de01_logw = rule$logw
    ),
    stop("Unknown DE data specification: ", de_data, call. = FALSE)
  )
}

# SL data for a TMB datList, in the convention that family declares
.sl_tmb_data <- function(ctl, sl_data) {
  c(
    list(Nsim = ctl$nSim),
    if (identical(sl_data, "string")) {
      list(simType = ctl$simType)
    } else {
      list(simTypeCode = .sl_type_code(ctl$simType))
    },
    list(
      seed = ctl$seed,
      prime = ctl$prime,
      burn = ctl$burn,
      leap = ctl$leap
    )
  )
}

# Recover the fitted Jacobi or tanh-sinh rule ----------
.sfa_unit_interval_rule <- function(object) {
  rule <- tolower(object$intRuleUsed)
  if (rule == "gj") {
    nGJ <- object$intInfo$nGJ
    if (is.null(nGJ)) {
      stop("The number of Gauss-Jacobi nodes is missing.", call. = FALSE)
    }
    return(list(type = "gj", nGJ = as.integer(nGJ)))
  }
  if (rule == "de") {
    return(.sfa_fitted_de_rule(object, "unit"))
  }
  stop(
    sprintf("No quadrature rule is available for '%s'.", rule),
    call. = FALSE
  )
}

# Cap transformed node images ----------
.sfa_node_image <- function(log_g) exp(pmin(log_g, 300))

# Extract a natural-scale shape ----------
.sfa_first_shape <- function(object) {
  exp(object$mlParam[object$nXvar + object$nuZUvar + object$nvZVvar + 1])
}

# rule-specific data the Ucond models need beyond the shared state ----------
.rule_extra <- function(object, dist) {
  spec <- .shape_specs[[dist]]
  if (is.null(spec)) {
    stop("No shape-family specification for '", dist, "'.", call. = FALSE)
  }
  rule <- tolower(object$intRuleUsed)
  if (rule == "pcf") {
    return(list())
  }
  if (rule == "gl") {
    nGL <- .sfa_fitted_gl_order(object)
    if (!is.null(spec$gl_alpha)) {
      gL <- .sfa_gaussian_components(
        .sfa_fitted_gaussian_rule(object, "gl"),
        "gl"
      )
      logw <- gL$logw
      if (identical(spec$gl_data, "t")) {
        return(list(gl_t = as.numeric(gL$x), gl_logw = logw))
      }
      return(list(gL_log_x = log(as.numeric(gL$x)), gL_logw = logw))
    }
    return(list(nGL = as.integer(nGL)))
  }
  if (rule == "gh") {
    gH <- .sfa_fitted_gaussian_rule(object, "gh")
    convention <- if (identical(spec$gh_data, "x")) "physicists" else "normal"
    return(.gh_tmb_data(
      .sfa_normalise_gh(gH, convention = convention),
      spec$gh_data
    ))
  }
  if (rule == "gj") {
    nGJ <- object$intInfo$nGJ
    if (is.null(nGJ)) {
      stop(
        "The number of Gauss-Jacobi nodes used for estimation is missing.",
        call. = FALSE
      )
    }
    return(list(nGJ = as.integer(nGJ)))
  }
  if (rule == "de") {
    r <- .sfa_fitted_de_rule(
      object,
      if (identical(spec$de_data, "t01")) "unit" else "positive"
    )
    return(.de_tmb_data(r, spec$de_data))
  }
  if (rule == "sl") {
    ctl <- .sfa_fitted_sl_control(object)
    return(.sl_tmb_data(ctl, spec$sl_data))
  }
  list()
}

# GH data for a TMB datList, in the convention that family declares
# "z": gh_z are standard-normal nodes and gh_logw log PROBABILITIES, so the
#      weights sum to 1.
#      This is the convention to prefer.
# "x": gH_x are physicists' nodes and gH_logw their log weights, summing to
#      sqrt(pi).
#      Retained only for the lognormal as first written.
.gh_tmb_data <- function(rule, gh_data) {
  if (identical(gh_data, "x")) {
    list(gH_x = rule$x, gH_logw = rule$logw)
  } else {
    list(gh_z = rule$z, gh_logw = rule$logw)
  }
}

# Check the existing numerical shape limits before PCF AD evaluation ----------
.sfa_pcf_valid <- function(p, bounds, size = length(p)) {
  is.numeric(p) &&
    length(p) == size &&
    size > 0L &&
    all(is.finite(p)) &&
    p[size] > bounds[1L] &&
    p[size] < bounds[2L]
}

# Reject invalid PCF trials before entering the native objective ----------
.sfa_pcf_guard <- function(ad, bounds, size) {
  raw <- ad
  valid <- function(p) .sfa_pcf_valid(p, bounds, size)
  ad$value_tot <- function(par = NULL) {
    p <- par %||% raw$par()
    if (!valid(p)) {
      return(-Inf)
    }
    v <- as.numeric(raw$value_tot(p))
    if (is.finite(v)) v else -Inf
  }
  ad$grad_tot <- function(par = NULL) {
    p <- par %||% raw$par()
    if (!valid(p)) {
      return(rep(NA_real_, size))
    }
    raw$grad_tot(p)
  }
  ad$hess <- function(par = NULL) {
    p <- par %||% raw$par()
    if (!valid(p)) {
      return(matrix(NA_real_, size, size))
    }
    raw$hess(p)
  }
  ad
}

# Construct the numerical backend for a shape-family convolution
.make_shape_backend <- function(
  dist,
  intRule,
  intControl,
  startVal,
  nXvar,
  nuZUvar,
  nvZVvar,
  uHvar,
  vHvar,
  Yvar,
  Xvar,
  wHvar,
  S,
  shape_bounds,
  muHvar = NULL,
  nmuZUvar = NULL
) {
  spec <- .shape_specs[[dist]]
  if (is.null(spec)) {
    stop("No shape-family specification for '", dist, "'.", call. = FALSE)
  }
  intRule <- .resolve_int_rule(dist, intRule)
  if (is.null(intControl)) {
    intControl <- list()
  }
  if (is.null(wHvar)) {
    wHvar <- rep(1, length(Yvar))
  }
  base_data <- list(
    nXvar = nXvar,
    nuZUvar = nuZUvar,
    nvZVvar = nvZVvar,
    uHvar = uHvar,
    vHvar = vHvar,
    Yvar = Yvar,
    Xvar = Xvar,
    wHvar = wHvar,
    S = S
  )
  if (isTRUE(spec$has_mu)) {
    if (is.null(muHvar) || is.null(nmuZUvar)) {
      stop(
        "'",
        dist,
        "' has a location equation and requires muHvar and nmuZUvar.",
        call. = FALSE
      )
    }
    # declared order follows the TMB models: muHvar beside uHvar
    base_data <- c(
      base_data,
      list(muHvar = muHvar, nmuZUvar = nmuZUvar)
    )
  }
  bound_arg <- if (is.null(spec$bound_arg)) {
    list()
  } else {
    stats::setNames(list(shape_bounds), spec$bound_arg)
  }
  assemble <- function(extra_data = list(), obs_extra = list(), info = list()) {
    if (intRule == "pcf" && !.sfa_pcf_valid(startVal, shape_bounds)) {
      stop(
        "The starting PCF shape is outside its numerical limits.",
        call. = FALSE
      )
    }
    modAD <- sfaMakeAD(
      datList = c(list(model = spec$model[[intRule]]), base_data, extra_data),
      paraVal = startVal,
      dll = "sfaTMB"
    )
    if (intRule == "pcf") {
      modAD <- .sfa_pcf_guard(modAD, shape_bounds, length(startVal))
    }
    fn_name <- spec$like[[intRule]]
    # Resolve in this backend's lexical scope, independently of its later
    # caller.
    obs_kernel <- get(fn_name, mode = "function", inherits = TRUE)
    obs_args <- c(base_data, obs_extra)
    list(
      intRule = intRule,
      obs_name = fn_name,
      obs_args = obs_args,
      ad = modAD,
      obs_fun = function(parm) {
        do.call(obs_kernel, c(list(parm = parm), obs_args))
      },
      intInfo = c(list(rule = intRule), info)
    )
  }
  ## ---------------- PCF ----------
  if (identical(intRule, "pcf")) {
    return(assemble(obs_extra = bound_arg, info = bound_arg))
  }
  ## ---------------- (generalized) Gauss-Laguerre ----------
  ## THREE CONTRACTS, ONE RULE KEY.
  ## A family declaring gl_alpha wants a STATIC rule at that alpha, built here
  ## once and shipped as data;
  ## one that does not wants the DYNAMIC rule, where the TMB atomic rebuilds at
  ## alpha = shape - 1 at every parameter value and only nGL is shipped.
  ## gl_data then names WHICH static data layout, because the two static
  ## families send different quantities -- the Weibull log x, the inverse
  ## Gaussian t itself -- and those must keep different field names.
  if (identical(intRule, "gl")) {
    nGL <- intControl$nGL
    if (is.null(nGL)) {
      nGL <- 80L
    }
    nGL <- as.integer(nGL)
    if (length(nGL) != 1L || is.na(nGL) || nGL < 2L) {
      stop("'nGL' must be a single integer >= 2.", call. = FALSE)
    }
    if (!is.null(spec$gl_alpha)) {
      # The normalized weights are the Gamma(alpha + 1, 1) probabilities and sum
      # to one exactly, so static families do not need an lgamma
      # term in its likelihood: at alpha = 0 the mass is Gamma(1) = 1, and at
      # alpha = -1/2 the Gamma(1/2) = sqrt(pi) is divided out here rather than
      # in the kernel.
      gL <- gauss_laguerre_rule(
        n = as.integer(nGL),
        alpha = spec$gl_alpha,
        normalized = TRUE,
        return_log = TRUE
      )
      components <- .sfa_gaussian_components(gL, "gl")
      if (abs(sum(exp(components$logw)) - 1) > 1e-10) {
        stop(
          sprintf(
            "The normalized alpha = %g Laguerre weights must sum to one.",
            spec$gl_alpha
          ),
          call. = FALSE
        )
      }
      extra <- if (identical(spec$gl_data, "t")) {
        list(gl_t = gL$x, gl_logw = gL$logw)
      } else {
        list(gL_log_x = log(gL$x), gL_logw = gL$logw)
      }
      return(assemble(
        extra_data = extra,
        obs_extra = c(list(gL = gL), bound_arg),
        info = list(nGL = nGL, gL = gL)
      ))
    }
    return(assemble(
      extra_data = list(nGL = nGL),
      obs_extra = c(list(nGL = nGL), bound_arg),
      info = list(nGL = nGL)
    ))
  }
  ## ---------------- Gauss-Hermite ----------
  if (identical(intRule, "gh")) {
    gH <- intControl$gH
    if (is.null(gH)) {
      # Built here for the same reason the Laguerre and Jacobi orders default to
      # 80: the rule is parameter-free, so there is nothing for the caller to
      # decide except its order.
      # Physicists' is the generated convention;
      # The shared converter supplies the convention required by the family.
      nGH <- intControl$nGH
      if (is.null(nGH)) {
        nGH <- spec$nGH_default %||% 80L
      }
      nGH <- as.integer(nGH)
      if (length(nGH) != 1L || is.na(nGH) || nGH < 2L) {
        stop("'nGH' must be a single integer >= 2.", call. = FALSE)
      }
      gH <- gauss_hermite_rule(
        n = nGH,
        variant = "physicists",
        return_log = TRUE
      )
    }
    # Reuse the same convention conversion as likelihood and post-estimation.
    convention <- if (identical(spec$gh_data, "x")) "physicists" else "normal"
    rule <- .sfa_normalise_gh(gH, convention = convention)
    gh_extra <- .gh_tmb_data(rule, spec$gh_data)
    return(assemble(
      extra_data = gh_extra,
      obs_extra = c(list(gH = gH), bound_arg),
      info = list(nGH = length(gH$x), gH = gH)
    ))
  }
  ## ---------------- dynamic Gauss-Jacobi ----------
  if (identical(intRule, "gj")) {
    nGJ <- intControl$nGJ
    if (is.null(nGJ)) {
      nGJ <- 80L
    }
    nGJ <- as.integer(nGJ)
    if (length(nGJ) != 1L || is.na(nGJ) || nGJ < 2L) {
      stop("'nGJ' must be a single integer >= 2.", call. = FALSE)
    }
    # The rule is rebuilt by the atomic at every parameter value, so unlike the
    # static-rule branches there is no sum-to-one check to run here.
    # The atomic renormalises its own weights and that renormalisation is
    return(assemble(
      extra_data = list(nGJ = nGJ),
      obs_extra = c(list(nGJ = nGJ), bound_arg),
      info = list(nGJ = nGJ)
    ))
  }
  ## ---------------- double exponential ----------
  if (identical(intRule, "de")) {
    t01 <- identical(spec$de_data, "t01")
    # the generator and the normalizer are a matched pair: exp-sinh on (0, Inf)
    # for the x layout, tanh-sinh on (0, 1) for the unit-interval layout.
    # Getting them crossed is silent -- .de_rule reads a tanh-sinh logt as
    # though it were log x -- so they are chosen once, here, together.
    nodes_fun <- .sfa_de_generator(dist, if (t01) "unit" else "positive")
    normalise <- if (t01) .de01_rule else .de_rule
    de <- intControl$de
    grid_selection <- NULL
    if (is.null(de)) {
      grid_control <- intControl$grid
      if (is.null(grid_control)) {
        grid_control <- list()
      }
      # select_de_grid_robust supplies `de` itself, one grid per trial, so it is
      # not in the argument list here.
      # nodes_fun has no default and sits after `...`, so it must be passed by
      # full name.
      # gradient = FALSE: the grid search compares log-likelihoods and never
      # looks at the score, so computing an N x K matrix per trial grid is pure
      # waste.
      grid_selection <- do.call(
        select_de_grid_robust,
        c(
          list(
            parm0 = startVal,
            loglik_fun = match.fun(spec$like[["de"]]),
            nodes_fun = nodes_fun
          ),
          base_data,
          list(gradient = FALSE),
          grid_control
        )
      )
      de <- grid_selection$quad
    }
    rule <- normalise(de)
    if (is.function(spec$de_check)) {
      spec$de_check(rule, startVal, nXvar, nuZUvar, nvZVvar)
    }
    # intInfo carries the NORMALISED rule under `de`, which is what every
    # family's .*_rule() reads, plus the canonical logt/logw spelling the
    # efficiency functions grew up on.
    # Both normalizers are idempotent, so either entry point reconstructs the
    # same rule.
    # The observation likelihood receives canonical spellings as required by the
    # inverse-Gaussian route.
    canonical <- if (t01) {
      list(logt = rule$logt, log1mt = rule$log1mt, logw = rule$logw)
    } else {
      list(logt = rule$log_x, logw = rule$logw)
    }
    geometry <- .sfa_de_geometry(de, grid_selection)
    result <- assemble(
      extra_data = .de_tmb_data(rule, spec$de_data),
      obs_extra = c(list(de = canonical), bound_arg),
      info = c(
        list(de = rule),
        canonical,
        geometry,
        list(
          n_nodes = length(canonical$logt),
          nominal_nodes = 2L * geometry$M + 1L,
          requested_nodes = intControl$nodes,
          deAdaptive = isTRUE(intControl$adaptive),
          nodes_fun = nodes_fun,
          grid_selection = grid_selection
        )
      )
    )
    if (!identical(intControl$final, FALSE)) {
      domain <- if (t01) "unit" else "positive"
      result$de_runtime <- list(
        make = .sfa_de_factory(
          dist,
          base_data,
          shape_bounds,
          intControl,
          geometry,
          domain
        ),
        control = .sfa_de_check_control(intControl$gradtol %||% 1e-6),
        adaptive = isTRUE(intControl$adaptive)
      )
    }
    return(result)
  }

  ## ---------------- simulated likelihood ----------
  if (identical(intRule, "sl")) {
    ctl <- .normalize_sl_control(intControl[
      intersect(
        names(intControl),
        c("nSim", "simType", "seed", "prime", "burn", "leap")
      )
    ])
    return(assemble(
      extra_data = c(.sl_tmb_data(ctl, spec$sl_data), list(N = length(Yvar))),
      # the SL likelihood takes controls
      obs_extra = c(list(intControl = ctl), bound_arg),
      info = c(ctl, bound_arg, list(log_shape_bounds = shape_bounds))
    ))
  }
  stop("Unknown ", dist, " integration rule: ", intRule, call. = FALSE)
}

# Marginal-effect assembly helpers ----------
# build a marginal-effect block for one parameter group
.marg_block <- function(coefs, vec, varnames) {
  if (length(coefs) == 0L) {
    return(NULL)
  }
  M <- tcrossprod(vec, coefs) # outer product;
  # or kronecker() of two matrices
  colnames(M) <- varnames
  M
}

# sum blocks that share variable names
.sum_by_variable <- function(parts) {
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0L) {
    return(NULL)
  }
  if (length(parts) == 1L) {
    return(parts[[1]])
  }
  all_names <- unique(unlist(lapply(parts, colnames), use.names = FALSE))
  out <- matrix(0, nrow = nrow(parts[[1]]), ncol = length(all_names))
  colnames(out) <- all_names
  for (M in parts) {
    out[, colnames(M)] <- out[, colnames(M), drop = FALSE] + M
  }
  out
}

# prefix the columns and return a data.frame Guards the case where a group has
# only an intercept
.marg_df <- function(M, prefix) {
  if (is.null(M) || ncol(M) == 0L) {
    return(data.frame())
  }
  colnames(M) <- paste0(prefix, colnames(M))
  data.frame(M, check.names = FALSE)
}

# Extract uHvar for marginal effects
.sfacross_uHvar <- function(object, has_mu = FALSE) {
  if (!is.null(object$.sfacross_cache$uHvar)) {
    return(object$.sfacross_cache$uHvar)
  }
  model.matrix(
    object$formula,
    data = object$dataTable,
    rhs = if (has_mu) 3L else 2L
  )
}

# Extract all elements for marginal effects
.marg_u_setup <- function(object, has_mu = FALSE) {
  uHvar <- .sfacross_uHvar(object, has_mu)
  off <- object$nXvar
  out <- list()
  if (has_mu) {
    muHvar <- object$.sfacross_cache$muHvar
    if (is.null(muHvar)) {
      muHvar <- model.matrix(object$formula, data = object$dataTable, rhs = 2L)
    }
    omega <- object$mlParam[off + seq_len(object$nmuZUvar)]
    out$muHvar <- muHvar
    out$omega <- omega
    out$mu <- drop(muHvar %*% omega)
    off <- off + object$nmuZUvar
  }
  delta <- object$mlParam[off + seq_len(object$nuZUvar)]
  out$uHvar <- uHvar
  out$delta <- delta
  out$Wu <- drop(uHvar %*% delta)
  out
}

# Extract all elements for marginal effects for scaling property (tnormal)
.marg_scal_setup <- function(object) {
  nDelta <- object$nuZUvar - 1L
  uHvar <- object$.sfacross_cache$uHvar
  if (is.null(uHvar)) {
    uHvar <- model.matrix(object$formula, data = object$dataTable, rhs = 3)
  }
  p <- object$mlParam
  delta <- p[object$nXvar + seq_len(nDelta)]
  tau <- p[object$nXvar + nDelta + 1L]
  cu <- p[object$nXvar + nDelta + 2L]
  list(
    uHvar = uHvar,
    delta = delta,
    tau = tau,
    cu = cu,
    hi = exp(drop(uHvar[, -1, drop = FALSE] %*% delta)),
    Lambda = tau / exp(cu / 2) # scalar under the scaling property
  )
}

# Remove intercept from uHvar, vHvar and return NULL if no non-intercept
# variables
.drop_intercept <- function(M) {
  if (is.null(M) || ncol(M) <= 1L) {
    return(NULL)
  }
  M[, -1, drop = FALSE]
}

# drop the frontier intercept, if the formula has one
.drop_frontier_intercept <- function(g, object) {
  has_intercept <-
    attr(terms(formula(object$formula, lhs = 0, rhs = 1)), "intercept") != 0
  if (has_intercept) g[, -1, drop = FALSE] else g
}

# fitted-data state for the partial-effect models
.marg_ad_state <- function(
  object,
  rhs_X = 1L,
  rhs_u = 2L,
  rhs_v = 3L,
  rhs_mu = NA_integer_,
  scaling = FALSE
) {
  if (is.null(object$.sfacross_cache)) {
    mm <- function(r) {
      model.matrix(object$formula, data = object$dataTable, rhs = r)
    }
    Yvar <- as.numeric(model.response(
      model.frame(object$formula, data = object$dataTable),
      "numeric"
    ))
    Xvar <- mm(rhs_X)
    uHvar <- mm(rhs_u)
    vHvar <- mm(rhs_v)
    has_mu <- !is.na(rhs_mu)
    muHvar <- if (has_mu) mm(rhs_mu) else NULL
  } else {
    has_mu <- !is.na(rhs_mu)
    prepared <- .sfacross_model_matrices(object, has_mu = has_mu || scaling)
    Yvar <- prepared$Yvar
    Xvar <- prepared$Xvar
    uHvar <- prepared$uHvar
    vHvar <- prepared$vHvar
    muHvar <- if (has_mu) prepared$muHvar else NULL
  }
  beta <- object$mlParam[seq_len(object$nXvar)]
  offset <- object$nXvar
  omega <- NULL
  if (has_mu) {
    omega <- object$mlParam[offset + seq_len(object$nmuZUvar)]
    offset <- offset + object$nmuZUvar
  }
  st <- list(
    Yvar = Yvar,
    Xvar = Xvar,
    uHvar = uHvar,
    vHvar = vHvar,
    muHvar = muHvar,
    epsilon_fixed = as.numeric(Yvar - Xvar %*% beta)
  )
  if (scaling) {
    # parmML: beta, delta (nuZUvar - 1), tau, cu, phi
    nDelta <- object$nuZUvar - 1L
    delta <- object$mlParam[offset + seq_len(nDelta)]
    phi <- object$mlParam[offset + nDelta + 2L + seq_len(object$nvZVvar)]
    st$uHvarNoInt <- uHvar[, -1, drop = FALSE]
    st$usca_fixed <- as.numeric(st$uHvarNoInt %*% delta)
    st$Wv_fixed <- as.numeric(vHvar %*% phi)
  } else {
    delta <- object$mlParam[offset + seq_len(object$nuZUvar)]
    phi <- object$mlParam[offset + object$nuZUvar + seq_len(object$nvZVvar)]
    st$Wu_fixed <- as.numeric(uHvar %*% delta)
    st$Wv_fixed <- as.numeric(vHvar %*% phi)
    if (has_mu) {
      st$mu_fixed <- as.numeric(muHvar %*% omega)
    }
  }
  st
}

# one AD object, one reverse sweep, one N x K gradient
# The gradient of the returned total is d E(u_i | eps_i) / d parm(i, k), because
# row i of the parameter matrix enters observation i only.
# TMB stores a PARAMETER_MATRIX column-major, so the vector reshapes directly.
.marg_ad_grad <- function(object, model, st, target, paraVal, extra = list()) {
  if (
    grepl("Ucond$", model) &&
      !model %in% c("sfacrossUninormUcond", "sfacrossUniformUcond")
  ) {
    model <- paste0(model, "Partial")
  }
  datList <- c(
    list(
      model = model,
      nXvar = object$nXvar,
      nuZUvar = object$nuZUvar,
      nvZVvar = object$nvZVvar,
      S = object$S,
      target = as.integer(target),
      parmML = object$mlParam,
      Yvar = st$Yvar,
      epsilon_fixed = st$epsilon_fixed
    ),
    # the scaling model carries usca_fixed in place of Wu_fixed
    if (is.null(st$usca_fixed)) {
      list(Wu_fixed = st$Wu_fixed)
    } else {
      list(usca_fixed = st$usca_fixed)
    },
    list(Wv_fixed = st$Wv_fixed),
    if (is.null(st$mu_fixed)) {
      list()
    } else {
      list(nmuZUvar = object$nmuZUvar, mu_fixed = st$mu_fixed)
    },
    extra
  )
  mod <- sfaMakeAD(
    datList = datList,
    paraVal = paraVal,
    ADREPORT = FALSE,
    dll = "sfaTMB"
  )
  # nrow(paraVal) rather than object$Nobs: the two must agree, and this way a
  # mismatch surfaces here instead of silently recycling
  g <- matrix(
    mod$grad_tot(paraVal),
    nrow = nrow(paraVal),
    ncol = ncol(paraVal)
  )
  colnames(g) <- colnames(paraVal)
  g
}

# TMB model name for a conditional-mean partial effect
.ucond_partial_model <- function(object, stem) {
  rule <- tolower(object$intRuleUsed)
  # every rule any family resolves to, not a subset: gl is the inverse
  # Gaussian's own route and gj is the beta-exponential's `auto`, and both have
  # a registered Ucond model
  if (!rule %in% c("pcf", "gl", "gh", "gj", "de", "sl")) {
    stop(
      sprintf(
        "Partial effects are not implemented for integration rule '%s'.",
        rule
      ),
      call. = FALSE
    )
  }
  paste0(stem, "Ucond", toupper(rule), "Partial")
}

# Convert SL simulation method to TMB integer code
.sl_type_code <- function(type) {
  type <- match.arg(
    tolower(type),
    c(
      "random",
      "uniform",
      "antithetic",
      "mlhs",
      "halton",
      "ghalton",
      "sobol",
      "sobol_shift"
    )
  )
  if (type == "uniform") {
    type <- "random"
  }
  switch(
    type,
    random = 0L,
    antithetic = 1L,
    mlhs = 2L,
    halton = 3L,
    ghalton = 4L,
    sobol = 5L,
    sobol_shift = 6L
  )
}

# Fixed Gauss-Legendre rule on [0, 1]
.sfa_gl8 <- list(
  x = c(
    .019855071751231884,
    .10166676129318663,
    .2372337950418355,
    .4082826787521751,
    .5917173212478249,
    .7627662049581645,
    .8983332387068134,
    .9801449282487681
  ),
  w = c(
    .05061426814518813,
    .11119051722668724,
    .15685332293894365,
    .18134189168918099,
    .18134189168918099,
    .15685332293894365,
    .11119051722668724,
    .05061426814518813
  )
)

# Mean of the standardized size-biased truncated-normal kernel
.h1_mean_ratio <- function(z) {
  out <- numeric(length(z))
  pos <- z >= 0
  out[pos] <- z[pos] + 1 / (z[pos] + .mills(z[pos]))
  mid <- z < 0 & z >= -25
  if (any(mid)) {
    x <- z[mid]
    p <- pnorm(x)
    d <- dnorm(x)
    out[mid] <- ((x^2 + 1) * p + x * d) / (d + x * p)
  }
  tail <- z < -25
  if (any(tail)) {
    x <- z[tail]
    v <- (1 / x)^2
    c <- c(1, -3, 15, -105, 945, -10395, 135135, -2027025, 34459425, -654729075)
    p <- rep(c[length(c)], length(v))
    n <- length(c) * p
    for (j in (length(c) - 1L):1L) {
      p <- c[j] + v * p
      n <- j * c[j] + v * n
    }
    out[tail] <- (-2 / x) * n / p
  }
  out
}

# Second moment of the standardized size-biased normal kernel
.h1_second_ratio <- function(z) {
  out <- numeric(length(z))
  tail <- z < -25
  out[!tail] <- 2 + z[!tail] * .h1_mean_ratio(z[!tail])
  if (any(tail)) {
    x <- z[tail]
    v <- (1 / x)^2
    c <- c(1, -3, 15, -105, 945, -10395, 135135, -2027025, 34459425, -654729075)
    p <- rep(c[10], length(v))
    n <- p * (10 * 21 / 3)
    for (j in 9:1) {
      p <- c[j] + v * p
      n <- c[j] * (j * (2 * j + 1) / 3) + v * n
    }
    out[tail] <- 6 * v * n / p
  }
  out
}

# Log of phi(z) + z*Phi(z) on the nonnegative half line
.h1_log_positive <- function(z) {
  pnorm(z, log.p = TRUE) + log(z + .mills(z))
}

# Log exponential moment of a size-biased truncated normal
.h1_log_moment <- function(z, sd, sign) {
  sd <- rep_len(sd, length(z))
  shift <- sign * sd
  out <- numeric(length(z))
  # Integrate d log(J1)/dz = J2/J1 for close endpoints.
  # A relative interval bound keeps the integrand smooth even in either extreme
  # tail.
  close <- abs(shift) <= 0.125 * (1 + abs(z))
  if (any(close)) {
    a <- z[close]
    h <- shift[close]
    val <- numeric(length(a))
    for (j in seq_along(.sfa_gl8$x)) {
      val <- val + .sfa_gl8$w[j] * .h1_mean_ratio(a + h * .sfa_gl8$x[j])
    }
    out[close] <- h * val
  }
  pos <- !close & z >= 0 & z + shift >= 0
  if (any(pos)) {
    a <- z[pos]
    h <- shift[pos]
    out[pos] <- h * (a + h / 2) + .h1_log_positive(a + h) - .h1_log_positive(a)
  }
  rest <- !(close | pos)
  if (any(rest)) {
    out[rest] <- .lg_h1(z[rest] + shift[rest]) - .lg_h1(z[rest])
  }
  out
}

# Positive divided-difference representation for close exponential rates
# (J0(a)-J0(a-delta))/delta = integral_0^1 J1(a-delta*v) dv.
# The rule is used when delta*J2(a)/J1(a) <= 0.25, a bound on the
# variation of log(J1) across the integration interval.
# It also covers the alpha=0 floating-point limit without dividing by alpha.
.wexpo_close_state <- function(Wu, Wv, epsilon, S, log_alpha) {
  alpha <- exp(log_alpha)
  r <- exp((Wv - Wu) / 2)
  q <- S * epsilon * exp(-Wv / 2)
  delta <- alpha * r
  n <- length(q)
  nq <- length(.sfa_gl8$x)
  logs <- means <- betas <- sus <- svs <- als <- matrix(0, n, nq)
  zs <- matrix(0, n, nq)
  for (j in seq_len(nq)) {
    v <- .sfa_gl8$x[j]
    rate <- r + delta * v
    z <- -(q + rate)
    m <- .h1_mean_ratio(z)
    positive <- z >= 0
    core <- .lg_h1(z) - q^2 / 2
    core[positive] <- .h1_log_positive(z[positive]) +
      rate[positive] * (q[positive] + rate[positive] / 2)
    beta <- S * (q + m) * exp(-Wv / 2)
    noise <- 0.5 + 0.5 * q^2 + 0.5 * (q - rate) * m
    if (any(positive)) {
      a <- 1 / (z[positive] + .mills(z[positive]))
      beta[positive] <- S * (a - rate[positive]) * exp(-Wv[positive] / 2)
      noise[positive] <- 0.5 +
        0.5 * rate[positive]^2 +
        0.5 * (q[positive] - rate[positive]) * a
    }
    logs[, j] <- core + log(.sfa_gl8$w[j])
    means[, j] <- m
    betas[, j] <- beta
    sus[, j] <- -1 + 0.5 * rate * m
    svs[, j] <- noise
    als[, j] <- plogis(log_alpha) - delta * v * m
    zs[, j] <- z
  }
  maxima <- apply(logs, 1L, max)
  weights <- exp(logs - maxima)
  sums <- rowSums(weights)
  weights <- weights / sums
  list(
    ll = log1p(alpha) + Wv / 2 - Wu + maxima + log(sums),
    u = exp(Wv / 2) * rowSums(weights * means),
    beta = rowSums(weights * betas),
    Wu = rowSums(weights * sus),
    Wv = rowSums(weights * svs),
    log_alpha = rowSums(weights * als),
    logweights = log(weights),
    z = zs
  )
}

# Positive polynomial roots in logarithmic coordinates
.sfa_poly_logroots <- function(coefficients) {
  c <- as.numeric(coefficients)
  while (length(c) > 1L && tail(c, 1) == 0) {
    c <- head(c, -1L)
  }
  if (length(c) <= 1L || any(!is.finite(c))) {
    return(numeric())
  }
  if (c[1] == 0) {
    return(.sfa_poly_logroots(c[-1L]))
  }
  n <- length(c) - 1L
  upper <- log(2) +
    max((log(abs(c[-length(c)])) - log(abs(tail(c, 1)))) / (n:1))
  upper <- min(upper, 740)
  if (!is.finite(upper) || upper <= -744) {
    return(numeric())
  }
  value <- function(z) {
    l <- log(abs(c)) + (0:n) * z
    m <- max(l)
    sum(sign(c) * exp(l - m))
  }
  turns <- if (n > 1L) .sfa_poly_logroots((1:n) * c[-1L]) else numeric()
  cuts <- sort(unique(c(-744, turns[turns > -744 & turns < upper], upper)))
  ans <- cuts[vapply(cuts, function(x) abs(value(x)) < 1e-13, TRUE)]
  for (i in seq_len(length(cuts) - 1L)) {
    lo <- cuts[i]
    hi <- cuts[i + 1L]
    fl <- value(lo)
    fh <- value(hi)
    if (!is.finite(fl) || !is.finite(fh) || fl * fh >= 0) {
      next
    }
    for (k in 1:100) {
      mid <- (lo + hi) / 2
      fm <- value(mid)
      if (sign(fm) == sign(fl)) {
        lo <- mid
        fl <- fm
      } else {
        hi <- mid
      }
    }
    ans <- c(ans, (lo + hi) / 2)
  }
  sort(unique(ans))
}

# Conditional IG or BS mode from all positive polynomial stationary roots
.sfa_polynomial_mode <- function(epsilon, sigma_u, sigma_v, S, shape, family) {
  N <- length(epsilon)
  su <- rep_len(sigma_u, N)
  sv <- rep_len(sigma_v, N)
  out <- rep(NA_real_, N)
  if (length(shape) != 1L || !is.finite(shape) || shape <= 0) {
    return(out)
  }
  for (i in seq_len(N)) {
    if (
      any(!is.finite(c(epsilon[i], su[i], sv[i]))) || su[i] <= 0 || sv[i] <= 0
    ) {
      next
    }
    r <- su[i] / sv[i]
    q <- S * epsilon[i] / sv[i]
    if (family == 'ig') {
      co <- c(shape, -3, -shape - 2 * q * r, -2 * r * r)
    } else {
      a <- 1 / shape^2
      co <- c(
        a,
        a - 3,
        -1 - a - 2 * q * r,
        -a - 2 * q * r - 2 * r * r,
        -2 * r * r
      )
    }
    z <- .sfa_poly_logroots(co)
    if (!length(z)) {
      next
    }
    penalty <- if (family == 'ig') shape else 1 / shape^2
    ld <- -1.5 *
      z -
      .5 * penalty * (exp(z) + exp(-z) - 2) -
      .5 * (q + r * exp(z))^2
    if (family == 'bs') {
      ld <- ld + pmax(z, 0) + log1p(exp(-abs(z)))
    }
    j <- which.max(ld)
    if (length(j) && is.finite(ld[j])) out[i] <- exp(log(su[i]) + z[j])
  }
  out
}

# confidence interval helpers ----------
## Identify positive-shape coordinates on the estimation scale ----------
.sfa_shape_labels <- function(object) {
  p <- coef(object)
  if (inherits(object, "sfabiecross")) {
    return(names(p)[object$index$shape])
  }
  if (inherits(object, "sfametacross")) {
    out <- unlist(
      lapply(object$groupNames, function(g) {
        paste0("group[", g, "]::", .sfa_shape_labels(object$groups[[g]]))
      }),
      use.names = FALSE
    )
    if (object$approach == "huang") {
      out <- c(out, paste0("meta::", .sfa_shape_labels(object$meta$fit)))
    }
    return(out)
  }
  if (inherits(object, "sfaendocross")) {
    return(names(p)[object$index$shape])
  }
  if (inherits(object, "sfamixturecross")) {
    at <- unique(unlist(lapply(object$classes, function(c) {
      utils::tail(c$index, length(c$spec$shape))
    })))
    return(names(p)[at])
  }
  if (identical(object$switchingVersion, 2L)) {
    out <- character()
    for (k in 1:2) {
      local <- object$componentFits[[k]]
      at <- match(.sfa_shape_labels(local), names(coef(local)))
      out <- c(out, names(p)[object$index$regime[[k]][at]])
    }
    return(out)
  }
  n <- length(.sfacross_family(object$udist, isTRUE(object$scaling))$shape)
  end <- length(p) - as.integer(inherits(object, "sfaselectioncross"))
  if (n) names(p)[end - n + seq_len(n)] else character()
}

## Construct coefficient Wald intervals from usable covariance ----------
.sfa_confint_wald <- function(
  object,
  parm = NULL,
  level = .95,
  scale = "estimation"
) {
  level <- .sfa_level(level)
  scale <- match.arg(scale, c("estimation", "natural"))
  p <- coef(object)
  at <- .sfa_coefficient_selection(parm, names(p))
  se <- .sfa_report_partial_se(vcov(object))$se
  q <- stats::qnorm((1 + level) / 2)
  z <- cbind(lower = p[at] - q * se[at], upper = p[at] + q * se[at])
  rownames(z) <- names(p)[at]
  if (scale == "natural") {
    shape <- rownames(z) %in% .sfa_shape_labels(object)
    z[shape, ] <- exp(z[shape, , drop = FALSE])
  }
  attr(z, "source") <- "Coefficient covariance Wald intervals"
  z
}

# Generate reproducible responses and simulated data ----------
.sfa_simulate <- function(object, nsim = 1L, seed = NULL, ...) {
  if (length(list(...))) {
    stop("Unused simulation arguments.", call. = FALSE)
  }
  nsim <- .sfa_number(nsim, "nsim", 1, integer = TRUE)
  run <- function() {
    datasets <- lapply(seq_len(nsim), function(i) .sfa_parametric_data(object))
    ans <- as.data.frame(stats::setNames(
      lapply(datasets, `[[`, ".sfa_boot_response"),
      paste0("sim_", seq_len(nsim))
    ))
    rownames(ans) <- rownames(object$modelData)
    attr(ans, "simulatedData") <- datasets
    attr(ans, "seed") <- seed
    ans
  }
  if (is.null(seed)) {
    run()
  } else {
    .sfa_lcm_rng(
      .sfa_number(seed, "seed", 0, .Machine$integer.max, integer = TRUE),
      run()
    )
  }
}

# Resolve prediction data aliases and reject unused arguments ----------
.sfa_predict_data <- function(newdata, newData, dots) {
  if (!is.null(newdata) && !identical(newdata, newData)) {
    stop("Supply only one of 'newdata' and 'newData'.", call. = FALSE)
  }
  if (length(dots)) {
    labels <- names(dots)
    if (is.null(labels)) {
      labels <- rep("", length(dots))
    }
    labels[is.na(labels) | !nzchar(labels)] <- "<unnamed>"
    stop(
      "Unused prediction arguments: ",
      paste(labels, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  if (!is.null(newData) && (!is.data.frame(newData) || !nrow(newData))) {
    stop("'newdata' must be a nonempty data frame.", call. = FALSE)
  }
  newData
}

# Preserve row labels without changing a prediction ----------
.sfa_predict_rows <- function(value, data) {
  if (is.null(dim(value))) {
    if (length(value) != nrow(data)) {
      stop("Prediction returned the wrong number of rows.", call. = FALSE)
    }
    return(stats::setNames(value, rownames(data)))
  }
  if (nrow(value) != nrow(data)) {
    stop("Prediction returned the wrong number of rows.", call. = FALSE)
  }
  rownames(value) <- rownames(data)
  value
}

# Evaluate a finite linear prediction from a fitted design ----------
.sfa_predict_index <- function(design, coefficients, label) {
  value <- drop(design %*% coefficients)
  if (any(!is.finite(value))) {
    stop(label, " predictions are nonfinite.", call. = FALSE)
  }
  value
}

# Subtract prior mean inefficiency on the modeled response scale ----------
.sfa_predict_response <- function(frontier, view, S) {
  frontier - S * .sfa_report_moments(view, efficiency = FALSE)$Eu
}

# Predict a single frontier or its selection-conditioned response ----------
.sfa_predict_selection_frontier <- function(object, data, type) {
  spec <- object$spec %||% .sfacross_family(object$udist)
  wanted <- if (type == "frontier") {
    "Xvar"
  } else {
    c("Xvar", if (spec$location) "muHvar", "uHvar", "vHvar")
  }
  matrices <- .sfa_lcm_design(
    object$formula,
    object$modelInfo,
    data,
    wanted,
    response = FALSE
  )
  value <- .sfa_predict_index(
    matrices$Xvar,
    object$mlParam[object$index$frontier],
    "Frontier"
  )
  if (type == "response") {
    value <- .sfa_predict_response(
      value,
      list(
        par = object$mlParam,
        index = object$index,
        matrices = matrices,
        spec = spec
      ),
      object$S
    )
    eta <- .sfa_predict_index(
      .sfa_sel_selection_design(object, data, response = FALSE)$Z,
      object$probitParam,
      "Selection"
    )
    logsv <- .sfa_predict_index(
      matrices$vHvar,
      object$mlParam[object$index$noise],
      "Log noise variance"
    ) /
      2
    rho <- tanh(object$mlParam[object$index$rho])
    value <- value + rho * exp(logsv) * .mills(eta)
  }
  .sfa_predict_rows(value, data)
}

# Internal component prediction core ----------
.sfa_mixture_predict <- function(
  object,
  newdata = NULL,
  type = c(
    "posterior",
    "prior",
    "class",
    "efficiency",
    "frontier",
    "response",
    "log_density"
  ),
  newData = newdata,
  ...,
  level = 0.95,
  details = FALSE
) {
  newData <- .sfa_predict_data(newdata, newData, list(...))
  .sfa_mixture_require_current(object)
  type <- match.arg(type)
  .sfa_logical(details, "details")
  if (details && type != "efficiency") {
    stop(
      "'details' is available only for efficiency prediction.",
      call. = FALSE
    )
  }
  data <- newData %||% object$modelData
  if (type == "prior") {
    return(.sfa_lcm_prior(object, newData)$prior)
  }
  if (type == "efficiency") {
    return(efficiencies(
      object,
      level = level,
      newData = newData,
      details = details
    ))
  }
  if (type %in% c("frontier", "response")) {
    children <- lapply(seq_len(object$nClasses), function(k) {
      component <- object$classes[[k]]
      .sfa_lcm_class_object(
        object,
        k,
        data,
        wanted = c(
          "Xvar",
          if (type == "response") {
            c(if (component$spec$location) "muHvar", "uHvar")
          }
        ),
        response = FALSE
      )
    })
    frontier <- do.call(
      cbind,
      lapply(children, function(child) {
        .sfa_predict_index(
          child$.sfacross_cache$Xvar,
          child$mlParam[seq_len(child$nXvar)],
          "Frontier"
        )
      })
    )
    dimnames(frontier) <- list(
      rownames(data),
      paste0("class", seq_len(object$nClasses))
    )
    if (type == "frontier") {
      return(frontier)
    }
    means <- do.call(
      cbind,
      lapply(seq_along(children), function(k) {
        child <- children[[k]]
        .sfa_predict_response(
          frontier[, k],
          list(
            par = child$mlParam,
            index = .sfa_lcm_indices(object$classes[[k]]),
            matrices = child$.sfacross_cache,
            spec = object$classes[[k]]$spec
          ),
          object$S
        )
      })
    )
    prior <- .sfa_lcm_prior(object, newData)$prior
    return(.sfa_predict_rows(rowSums(prior * means), data))
  }
  if (is.null(newData) && type %in% c("posterior", "class")) {
    value <- if (type == "posterior") object$posterior else object$class_MAP
    return(.sfa_predict_rows(value, data))
  }
  post <- .sfa_lcm_post(object, newData)
  if (type == "posterior") {
    return(post$posterior)
  }
  if (type == "class") {
    value <- rep(NA_integer_, nrow(post$posterior))
    value[post$active] <- max.col(
      post$posterior[post$active, , drop = FALSE],
      ties.method = "first"
    )
    return(.sfa_predict_rows(value, data))
  }
  .sfa_predict_rows(post$log_mixture, data)
}

# Freeze fitted transformation calls for multistage bootstrap refits ----------
.sfa_freeze_formula <- function(form, trained) {
  original <- as.list(attr(trained, "variables"))[-1L]
  predicted <- as.list(attr(trained, "predvars"))[-1L]
  if (!length(predicted)) {
    return(form)
  }
  keys <- vapply(original, .sfa_terms_key, "")
  walk <- function(x) {
    at <- match(.sfa_terms_key(x), keys)
    if (!is.na(at)) {
      return(predicted[[at]])
    }
    if (is.call(x)) {
      for (j in seq_along(x)[-1L]) {
        x[[j]] <- walk(x[[j]])
      }
    }
    x
  }
  form[[length(form)]] <- walk(form[[length(form)]])
  form
}

# Evaluate truncated-normal density stably in the left tail ----------
.sfa_tnormal_logdensity <- function(gap, mu, su) {
  n <- max(length(gap), length(mu), length(su))
  gap <- rep_len(gap, n)
  mu <- rep_len(mu, n)
  su <- rep_len(su, n)
  eta <- mu / su
  z <- gap / su
  value <- stats::dnorm((gap - mu) / su, log = TRUE) -
    log(su) -
    stats::pnorm(eta, log.p = TRUE)
  left <- eta <= 0
  if (any(left)) {
    # Mills(eta) = d(eta) - eta;
    # d is evaluated by the shared tail expansion.
    mills <- .mills_residual(eta[left])$d - eta[left]
    value[left] <- log(mills) -
      log(su[left]) +
      eta[left] * z[left] -
      z[left]^2 / 2
  }
  value[gap < 0] <- -Inf
  value
}

# Evaluate log(1-exp(-exp(x))) with stable tail limits ----------
.log1mexp_negexp <- function(x) {
  out <- x
  central <- which(is.finite(x) & x > -20 & x < 40)
  out[central] <- .log1mexp(-exp(x[central]))
  small <- which(is.finite(x) & x <= -20)
  a <- exp(x[small])
  out[small] <- x[small] + log1p(-a / 2 + a^2 / 6)
  out[which(x >= 40)] <- 0
  out
}

# Rebuild the fitted likelihood for response-density prediction ----------
.sfa_prediction_backend <- function(
  object,
  newData = NULL,
  parm = object$mlParam
) {
  prepared <- .sfa_post_matrices(object, newData)
  m <- prepared$.sfacross_cache
  w <- if (is.null(newData)) object$dataTable$weights else rep(1, nrow(newData))
  args <- c(
    list(
      nXvar = ncol(m$Xvar),
      nuZUvar = ncol(m$uHvar),
      nvZVvar = ncol(m$vHvar),
      Yvar = m$Yvar,
      wHvar = w,
      S = object$S
    ),
    m[setdiff(names(m), "Yvar")]
  )
  spec <- .sfacross_family(object$udist, isTRUE(object$scaling))
  if (spec$location) {
    args$nmuZUvar <- ncol(m$muHvar)
  }
  opt <- object$integrationArguments %||% .sfa_int_defaults
  integration <- .sfa_int_build(
    spec,
    object$intRuleUsed,
    opt,
    object$convergenceDiagnostics$gradient_tolerance %||% 1e-6
  )
  if (spec$numeric) {
    for (n in c("nGL", "nGH", "nGJ", "gH", "gL", "de")) {
      if (!is.null(object$intInfo[[n]])) {
        integration$control[n] <- list(object$intInfo[[n]])
      }
    }
    integration$control$order <- NULL
  }
  p_bounds <- object$intInfo$logP_bounds %||% c(-20, 20)
  mu_bounds <- object$intInfo$log_mu_bounds %||% c(-20, 20)
  .sfa_backend_fixed(spec, parm, args, integration, p_bounds, mu_bounds)
}

# Internal criterion construction and availability checks ----------
## Validate the criterion, details flag and unused arguments ----------
.sfa_ic_arguments <- function(IC, details, ...) {
  if (
    !is.character(IC) ||
      length(IC) != 1L ||
      !is.null(dim(IC)) ||
      is.na(IC) ||
      !toupper(IC) %in% c("AIC", "BIC", "HQIC", "TIC")
  ) {
    stop("'IC' must be AIC, BIC, HQIC, or TIC.", call. = FALSE)
  }
  .sfa_logical(details, "details")
  if (length(list(...))) {
    stop("Unused information-criterion arguments.", call. = FALSE)
  }
  toupper(IC)
}

## Construct a scalar-compatible criterion record ----------
.sfa_ic_record <- function(
  IC,
  ell = NA_real_,
  p = NA_real_,
  n = NA_real_,
  scope = ""
) {
  scalar <- function(x) {
    if (is.numeric(x) && length(x) == 1L) as.numeric(x) else NA_real_
  }
  list(
    criterion = IC,
    value = NA_real_,
    logLik = scalar(ell),
    nobs = scalar(n),
    nParameters = scalar(p),
    effectiveParameters = NA_real_,
    penalty = NA_real_,
    available = FALSE,
    verified = if (IC == "TIC") FALSE else NA,
    status = "unavailable",
    scope = scope,
    reasons = character(),
    diagnostics = list(),
    notes = if (IC == "TIC") {
      paste0(
        "TIC assumes independent observations and regular ML estimation; ",
        "numerical checks do not certify global optimality or theoretical regularity."
      )
    } else {
      character()
    },
    components = NULL
  )
}

## Preserve the existing AIC, BIC and HQIC formulas ----------
.sfa_ic_standard <- function(IC, ell, p, n, scope) {
  result <- .sfa_ic_record(IC, ell, p, n, scope)
  if (
    any(!is.finite(c(result$logLik, result$nParameters, result$nobs))) ||
      result$nobs <= 0
  ) {
    stop(
      "The fitted criterion, parameter count and observation count must be available.",
      call. = FALSE
    )
  }
  result$effectiveParameters <- result$nParameters
  result$penalty <- switch(
    IC,
    AIC = 2 * p,
    BIC = log(n) * p,
    HQIC = if (n > 1) 2 * log(log(n)) * p else NA_real_
  )
  result$value <- as.numeric(-2 * ell + result$penalty)
  result$available <- is.finite(result$value)
  result$status <- if (result$available) "available" else "unavailable"
  if (!result$available) {
    result$reasons <- "HQIC requires more than one positive-weight likelihood observation."
  }
  result
}

## Return a scalar or the full availability record ----------
.sfa_ic_finish <- function(result, details) {
  if (details) {
    return(result)
  }
  if (result$criterion == "TIC") {
    if (!result$available) {
      warning(
        "TIC unavailable: ",
        paste(unique(result$reasons), collapse = " "),
        call. = FALSE
      )
    } else if (!isTRUE(result$verified)) {
      warning(
        "TIC computed with caution: ",
        paste(unique(result$reasons), collapse = " "),
        call. = FALSE
      )
    }
  }
  as.numeric(result$value)
}

## Compute the TIC trace with scaled curvature and Cholesky solves ----------
.sfa_ic_tic_penalty <- function(H, scores, labels) {
  unavailable <- function(reason) {
    list(effectiveParameters = NA_real_, reasons = reason, diagnostics = list())
  }
  p <- length(labels)
  if (
    !is.matrix(H) ||
      !is.numeric(H) ||
      !identical(dim(H), c(p, p)) ||
      !is.matrix(scores) ||
      !is.numeric(scores) ||
      ncol(scores) != p ||
      !nrow(scores)
  ) {
    return(unavailable(
      "Observed Hessian or observation-score dimensions do not match the fitted vector."
    ))
  }
  if (xor(is.null(rownames(H)), is.null(colnames(H)))) {
    return(unavailable(
      "Observed Hessian coordinates are only partially named."
    ))
  }
  if (!is.null(rownames(H))) {
    if (
      anyDuplicated(rownames(H)) ||
        anyDuplicated(colnames(H)) ||
        !setequal(rownames(H), labels) ||
        !setequal(colnames(H), labels)
    ) {
      return(unavailable(
        "Observed Hessian names do not match the fitted parameters."
      ))
    }
    H <- H[labels, labels, drop = FALSE]
  }
  if (!is.null(colnames(scores))) {
    if (
      anyDuplicated(colnames(scores)) || !setequal(colnames(scores), labels)
    ) {
      return(unavailable(
        "Observation-score names do not match the fitted parameters."
      ))
    }
    scores <- scores[, labels, drop = FALSE]
  }
  if (any(!is.finite(H)) || any(!is.finite(scores))) {
    return(unavailable(
      "Observed curvature or active observation scores are nonfinite."
    ))
  }
  J <- -H
  if (max(abs(J - t(J))) > 1e-8 * max(1, max(abs(J)))) {
    return(unavailable("Observed information is materially asymmetric."))
  }
  if (any(diag(J) <= 0)) {
    return(unavailable("Observed information has a nonpositive diagonal."))
  }
  scale <- sqrt(diag(J))
  C <- sweep(sweep((J + t(J)) / 2, 1L, scale, "/"), 2L, scale, "/")
  eig <- tryCatch(
    eigen(C, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NA_real_
  )
  if (
    any(!is.finite(eig)) ||
      min(eig) <= sqrt(.Machine$double.eps) * max(abs(eig))
  ) {
    return(unavailable(
      "Normalized observed information is singular, indefinite or numerically ill conditioned."
    ))
  }
  R <- tryCatch(chol(C), error = function(e) NULL)
  if (is.null(R)) {
    return(unavailable("Observed information failed Cholesky factorization."))
  }
  scaled <- sweep(scores, 2L, scale, "/")
  if (any(!is.finite(scaled))) {
    return(unavailable("Normalized observation scores overflow numeric range."))
  }
  value <- sum(forwardsolve(t(R), t(scaled))^2)
  if (!is.finite(value)) {
    return(unavailable("The TIC trace is not finite."))
  }
  list(
    effectiveParameters = value,
    reasons = character(),
    diagnostics = list(
      informationCondition = max(eig) / min(eig),
      informationEigenRatio = min(eig) / max(eig),
      informationScale = "Diagonal-normalized observed information",
      informationTolerance = sqrt(.Machine$double.eps)
    )
  )
}

## Check component support and density coincidences ----------
.sfa_ic_mixture_reasons <- function(object, active, p) {
  reasons <- character()
  K <- object$nClasses
  if (
    !identical(object$lcmVersion, 2L) ||
      !is.numeric(K) ||
      length(K) != 1L ||
      !is.finite(K) ||
      K < 2 ||
      K != floor(K)
  ) {
    return(
      paste0(
        "The fitted mixture component information is missing; ",
        "refit the model."
      )
    )
  }
  if (!is.null(object$mixtureKind) && !identical(object$mixtureVersion, 2L)) {
    return(
      paste0(
        "The fitted structured-mixture information is missing; ",
        "refit the model."
      )
    )
  }
  nested <- identical(object$mixtureKind, "nlc")
  if (nested && (!identical(object$nlcVersion, 2L) || K %% 2L != 0L)) {
    return(paste0(
      "The fitted nested-mixture information is missing; ",
      "refit the model."
    ))
  }
  prior <- object$prior
  posterior <- object$posterior
  density <- object$log_density
  valid <- function(m) {
    is.matrix(m) &&
      is.numeric(m) &&
      identical(dim(m), c(length(active), as.integer(K)))
  }
  if (!valid(prior) || !valid(posterior) || !valid(density)) {
    return(
      "Mixture probability or component log-density matrices are unavailable or misaligned."
    )
  }
  prior <- prior[active, , drop = FALSE]
  posterior <- posterior[active, , drop = FALSE]
  density <- density[active, , drop = FALSE]
  if (
    any(!is.finite(prior)) ||
      any(!is.finite(posterior)) ||
      any(prior < 0 | prior > 1) ||
      any(posterior < 0 | posterior > 1) ||
      any(abs(rowSums(prior) - 1) > 1e-8) ||
      any(abs(rowSums(posterior) - 1) > 1e-8)
  ) {
    return("Mixture probabilities are nonfinite, invalid or not normalized.")
  }
  if (any(colMeans(prior) < 1e-6)) {
    reasons <- c(
      reasons,
      "A component has vanishing mean prior probability (below 1e-6)."
    )
  }
  indices <- lapply(object$classes, `[[`, "index")
  if (
    length(indices) != K ||
      any(vapply(
        indices,
        function(i) {
          !is.numeric(i) ||
            anyNA(i) ||
            any(i != floor(i)) ||
            any(i < 1 | i > p) ||
            anyDuplicated(i) > 0L
        },
        logical(1)
      ))
  ) {
    return(c(
      reasons,
      "Mixture free-parameter maps are unavailable or invalid."
    ))
  }
  multiplicity <- tabulate(unlist(indices), nbins = p)
  exclusive <- vapply(
    indices,
    function(i) sum(multiplicity[i] == 1L),
    integer(1)
  )
  if (any(colSums(posterior) <= pmax(1L, exclusive))) {
    reasons <- c(
      reasons,
      "A component's effective posterior count is too small for its number of exclusive parameters."
    )
  }
  if (!isTRUE(object$lcmDiagnostics$information_valid)) {
    reasons <- c(
      reasons,
      "The mixture's full observed-information check was not verified."
    )
  }
  noise <- object$lcmDiagnostics$classes$minimum_noise_variance
  residual <- object$dataTable$mlResiduals_c1[active]
  if (
    length(noise) == K &&
      length(residual) > 1L &&
      all(is.finite(c(noise, residual)))
  ) {
    if (any(noise < max(stats::var(residual), .Machine$double.eps) * 1e-10)) {
      reasons <- c(
        reasons,
        "A mixture component shows numerical noise-variance collapse."
      )
    }
  }
  if (
    anyNA(density) ||
      any(density == Inf) ||
      any(rowSums(is.finite(density)) == 0L)
  ) {
    return(c(reasons, "Component log-density profiles are invalid."))
  }
  pairs <- if (nested) {
    cbind(seq.int(1L, K, 2L), seq.int(2L, K, 2L))
  } else {
    t(utils::combn(seq_len(K), 2L))
  }
  for (j in seq_len(nrow(pairs))) {
    a <- density[, pairs[j, 1L]]
    b <- density[, pairs[j, 2L]]
    finite <- is.finite(a) & is.finite(b)
    if (
      identical(is.finite(a), is.finite(b)) &&
        all(a[!finite] == b[!finite]) &&
        all(abs(a[finite] - b[finite]) <= 1e-7)
    ) {
      reasons <- c(
        reasons,
        if (nested) {
          "An SF/zero pair within a technology has indistinguishable density profiles."
        } else {
          "Flat mixture components have indistinguishable density profiles."
        }
      )
      break
    }
  }
  unique(reasons)
}

## Construct TIC records using observed curvature and scores ----------
.sfa_ic_tic <- function(object) {
  endo <- inherits(object, "sfaendocross")
  mixture <- inherits(object, c("sfamixturecross", "sfalcmcross", "lcmcross"))
  scope <- if (endo) {
    "Full joint endogenous-frontier likelihood"
  } else if (mixture) {
    "Observed mixture likelihood for a fixed component structure"
  } else {
    "Single-frontier likelihood"
  }
  w <- if (endo) object$fitWeights else object$dataTable$weights
  p <- object$mlParam
  n <- if (is.numeric(w) && length(w) && all(is.finite(w))) {
    sum(w > 0)
  } else {
    NA_real_
  }
  result <- .sfa_ic_record("TIC", object$mlLoglik, length(p), n, scope)
  unsupported <- NULL
  response <- tryCatch(all.vars(object$formula[[2L]]), error = function(e) {
    character()
  })
  if (inherits(object, c("sfaselectioncross", "sfaswitchingcross"))) {
    unsupported <- "Selection/switching estimators with a fitted first stage require a generalized criterion, not classical TIC."
  } else if (endo && !identical(object$estimator, "joint")) {
    unsupported <- "Two-step endogenous estimates require an estimator-specific generalized criterion, not classical TIC."
  } else if (
    identical(object$likelihoodRole, "huang_generated_response") ||
      ".sfa_meta_response" %in% response
  ) {
    unsupported <- "Huang's generated-response stage requires a first-stage-aware generalized criterion, not classical TIC."
  } else if (!endo && !mixture && !inherits(object, "sfacross")) {
    unsupported <- "Classical TIC requires a supported regular ML fit."
  }
  if (!is.null(unsupported)) {
    result$status <- "unsupported"
    result$reasons <- unsupported
    return(result)
  }
  if (endo && !identical(object$endoVersion, 3L)) {
    result$reasons <- paste0(
      "The joint endogenous fit lacks the required scores or Hessian; ",
      "refit the model."
    )
    return(result)
  }
  if (
    !is.numeric(w) ||
      !length(w) ||
      any(!is.finite(w)) ||
      any(w < 0) ||
      !any(w > 0)
  ) {
    result$reasons <- "Valid fitted likelihood weights are unavailable; refit the model."
    return(result)
  }
  active <- w > 0
  if (any(abs(w[active] - 1) > 64 * .Machine$double.eps)) {
    result$status <- "unsupported"
    result$reasons <- "TIC currently requires unit positive fitted weights; non-unit frequency/survey/analytic weights need a declared weighting interpretation."
    return(result)
  }
  cautions <- character()
  labels <- names(p)
  if (
    !is.numeric(p) ||
      !length(p) ||
      any(!is.finite(p)) ||
      is.null(labels) ||
      anyNA(labels) ||
      any(!nzchar(labels)) ||
      anyDuplicated(labels)
  ) {
    result$reasons <- "A finite, uniquely named fitted parameter vector is required."
    return(result)
  }
  d <- object$convergenceDiagnostics
  if (
    !isTRUE(d$success) ||
      !isTRUE(d$kkt1) ||
      !isTRUE(d$kkt2) ||
      !isTRUE(d$information_valid)
  ) {
    cautions <- c(
      cautions,
      "Convergence, KKT1, KKT2 or full-information checks failed or were not recorded."
    )
  }
  if (any(c(d$active_lower, d$active_upper), na.rm = TRUE)) {
    cautions <- c(
      cautions,
      "Active parameter bounds prevent verification of a regular interior fit."
    )
  }
  if (.sfa_order_inference_failed(object)) {
    cautions <- c(
      cautions,
      "The requested final quadrature accuracy check failed or was not verified."
    )
  }
  S <- if (endo) object$jointScores else object$gradL_OBS
  H <- if (endo) object$jointHessian else object$hessianAD
  if (!is.matrix(S) || nrow(S) != length(w)) {
    result$reasons <- c(
      cautions,
      "Observation scores do not align with the fitted weight rows."
    )
    return(result)
  }
  S <- S[active, , drop = FALSE]
  penalty <- .sfa_ic_tic_penalty(H, S, labels)
  numerical <- penalty$reasons
  tolerance <- d$gradient_tolerance
  if (
    !is.numeric(tolerance) ||
      length(tolerance) != 1L ||
      !is.finite(tolerance) ||
      tolerance <= 0
  ) {
    cautions <- c(
      cautions,
      "A recorded positive fitted score tolerance is required."
    )
  } else if (is.numeric(S) && all(is.finite(S))) {
    score <- colSums(S)
    roundoff <- 64 * .Machine$double.eps * pmax(1, colSums(abs(S)))
    if (any(!is.finite(score)) || any(abs(score) > tolerance + roundoff)) {
      cautions <- c(
        cautions,
        "The active observation-score sum exceeds the fitted convergence tolerance."
      )
    }
  }
  if (!is.finite(result$logLik)) {
    numerical <- c(numerical, "The fitted log-likelihood is not finite.")
  }
  if (mixture) {
    cautions <- c(cautions, .sfa_ic_mixture_reasons(object, active, length(p)))
  }
  result$diagnostics <- c(
    penalty$diagnostics,
    list(
      nScoreRows = nrow(S),
      convergence = d$success,
      KKT1 = d$kkt1,
      KKT2 = d$kkt2,
      gradientTolerance = tolerance,
      weights = "Unit positive fitted weights; zero-weight rows excluded"
    )
  )
  result$reasons <- unique(c(numerical, cautions))
  if (!length(numerical)) {
    result$effectiveParameters <- penalty$effectiveParameters
    result$penalty <- 2 * result$effectiveParameters
    result$value <- -2 * result$logLik + result$penalty
    result$available <- is.finite(result$value)
    if (!result$available) {
      result$value <- NA_real_
      result$reasons <- unique(c(
        "The resulting TIC overflows numeric range.",
        result$reasons
      ))
    }
  }
  result$verified <- result$available && !length(cautions)
  result$status <- if (!result$available) {
    "unavailable"
  } else if (result$verified) {
    "available"
  } else {
    "computed_with_caution"
  }

  result
}

# Shared numerical estimation controls ----------
## List numerical settings shared by the frontier fitters ----------
.sfa_control_defaults <- function(model = "cross") {
  out <- list(
    tol = 1e-10,
    gradtol = 1e-6,
    kkt2tol = sqrt(.Machine$double.eps),
    parscale = NULL,
    parscale_method = if (model == "endo") "hybrid" else NULL,
    stepmax = .1,
    qac = "marquardt",
    nm_beta = .2,
    cmaes_lambda = NULL,
    cmaes_sigma = .1,
    ucminf_invH = "identity",
    ipopt_linsolver = NULL,
    warn_nonconvergence = TRUE
  )
  if (model %in% c("cross", "mixture")) {
    out$log_mu_bounds <- out$log_P_bounds <- c(-20, 20)
  }
  if (model == "selection") {
    out$ipopt_linsolver <- "mumps"
  }
  if (model == "endo") {
    out$warmStart <- TRUE
    out["seed"] <- list(NULL)
  }
  out
}

## Identify the numerical control scope of a fitting function ----------
.sfa_control_model <- function(fun) {
  if (fun %in% c("sfaendocross", ".sfa_endo_refit")) {
    return("endo")
  }
  if (fun == "sfaselectioncross") {
    return("selection")
  }
  if (
    fun %in%
      c(
        ".sfa_lcm_fit",
        "sfalcmcross",
        "sfanlccross",
        "sfazisfcross",
        "sfamisfcross",
        "sfacnsfcross",
        "sfagzisfcross"
      )
  ) {
    return("mixture")
  }
  "cross"
}

## Require unambiguous exact names in one control list ----------
.sfa_control_names <- function(x, label) {
  if (
    !is.list(x) ||
      length(x) &&
        (is.null(names(x)) ||
          anyNA(names(x)) ||
          any(!nzchar(names(x))) ||
          anyDuplicated(names(x)))
  ) {
    stop("'", label, "' must be a uniquely named list.", call. = FALSE)
  }
  invisible(x)
}

## Compare explicit settings before migrating a legacy argument ----------
.sfa_control_equal <- function(a, b) {
  isTRUE(all.equal(a, b, tolerance = 0, check.attributes = FALSE))
}

## Migrate older named arguments into the control list ----------
.sfa_control_args <- function(args, fun = "sfacross", warn = FALSE) {
  model <- .sfa_control_model(fun)
  .sfa_control_names(args, "fitting arguments")
  ctl <- if ("control" %in% names(args)) args$control else list()
  .sfa_control_names(ctl, "control")
  old <- intersect(
    names(args),
    setdiff(names(.sfa_control_defaults(model)), "seed")
  )
  for (n in old) {
    if (n %in% names(ctl) && !.sfa_control_equal(ctl[[n]], args[[n]])) {
      stop(
        "Conflicting settings for '",
        n,
        "' and 'control$",
        n,
        "'.",
        call. = FALSE
      )
    }
    ctl[n] <- args[n]
    args[n] <- NULL
  }
  if (model == "endo" && "printInfo" %in% names(ctl)) {
    if (
      "printInfo" %in%
        names(args) &&
        !.sfa_control_equal(args$printInfo, ctl$printInfo)
    ) {
      stop(
        "Conflicting settings for printInfo and control$printInfo.",
        call. = FALSE
      )
    }
    args$printInfo <- ctl$printInfo
    ctl$printInfo <- NULL
    old <- c(old, "control$printInfo")
  }
  if (warn && length(old)) {
    warning(
      "Move numerical settings into 'control': ",
      paste(old, collapse = ", "),
      ".",
      if ("control$printInfo" %in% old) {
        " Use the top-level printInfo argument."
      },
      call. = FALSE
    )
  }
  if (length(ctl) || "control" %in% names(args)) {
    args$control <- ctl
  }
  args
}

## Validate shared controls before numerical fitting ----------
.sfa_control_resolve <- function(control, model = "cross") {
  .sfa_control_names(control, "control")
  defaults <- .sfa_control_defaults(model)
  bad <- setdiff(names(control), names(defaults))
  if (length(bad)) {
    stop(
      "Unknown or inapplicable control fields: ",
      paste(bad, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  out <- utils::modifyList(defaults, control, keep.null = TRUE)
  for (n in c("tol", "gradtol", "stepmax", "cmaes_sigma")) {
    .sfa_number(out[[n]], paste0("control$", n), 0, strict = TRUE)
  }
  out$kkt2tol <- .fo_kkt_tolerance(out$kkt2tol)
  .sfa_number(out$nm_beta, "control$nm_beta", 0, 1)
  .sfa_logical(out$warn_nonconvergence, "control$warn_nonconvergence")
  out$qac <- .sfa_choice(out$qac, c("marquardt", "stephalving"), "control$qac")
  if (
    !is.null(out$parscale) &&
      (!is.numeric(out$parscale) ||
        !length(out$parscale) ||
        any(!is.finite(out$parscale)) ||
        any(out$parscale <= 0))
  ) {
    stop("control$parscale must contain positive finite values.", call. = FALSE)
  }
  if (!is.null(out$parscale_method)) {
    out$parscale_method <- .sfa_choice(
      out$parscale_method,
      c(
        "none",
        "start_abs",
        "start_abs_raw",
        "grad_abs",
        "inv_gradient",
        "hessian_diag",
        "hybrid",
        "hybrid_hessian",
        "hybrid_full"
      ),
      "control$parscale_method"
    )
  }
  if (!is.null(out$cmaes_lambda)) {
    .sfa_number(out$cmaes_lambda, "control$cmaes_lambda", 2, integer = TRUE)
  }
  out$ucminf_invH <- .sfa_choice(
    out$ucminf_invH,
    c("identity", "start_hessian"),
    "control$ucminf_invH"
  )
  if (
    !is.null(out$ipopt_linsolver) &&
      (!is.character(out$ipopt_linsolver) ||
        length(out$ipopt_linsolver) != 1L ||
        is.na(out$ipopt_linsolver) ||
        !nzchar(out$ipopt_linsolver))
  ) {
    stop("control$ipopt_linsolver must name one linear solver.", call. = FALSE)
  }
  for (n in intersect(c("log_mu_bounds", "log_P_bounds"), names(out))) {
    b <- out[[n]]
    if (
      !is.numeric(b) || length(b) != 2L || any(!is.finite(b)) || b[1] >= b[2]
    ) {
      stop(
        "control$",
        n,
        " must contain two finite increasing bounds.",
        call. = FALSE
      )
    }
  }
  if (model == "endo") {
    .sfa_logical(out$warmStart, "control$warmStart")
    if (!is.null(out$seed)) {
      .sfa_number(
        out$seed,
        "control$seed",
        0,
        .Machine$integer.max,
        integer = TRUE
      )
    }
  }
  out
}

## Resolve public settings while accepting named legacy arguments ----------
.sfa_control_bind <- function(
  control,
  legacy,
  frame,
  model = "cross",
  print_supplied = TRUE,
  lcm = FALSE
) {
  .sfa_control_names(legacy, "...")
  allowed <- names(.sfa_control_defaults(model))
  if (lcm) {
    allowed <- c(allowed, "intControl")
  }
  bad <- setdiff(names(legacy), allowed)
  if (length(bad)) {
    stop(
      "Unused fitting arguments: ",
      paste(bad, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  int <- legacy$intControl
  legacy$intControl <- NULL
  a <- c(list(control = control), legacy)
  if (print_supplied) {
    a$printInfo <- get("printInfo", frame, inherits = FALSE)
  }
  fun <- switch(
    model,
    endo = "sfaendocross",
    selection = "sfaselectioncross",
    mixture = "sfalcmcross",
    "sfacross"
  )
  a <- .sfa_control_args(a, fun, warn = TRUE)
  if (!is.null(a$printInfo)) {
    assign("printInfo", a$printInfo, frame)
  }
  if (!is.null(int)) {
    warning(
      "'intControl' is deprecated for sfalcmcross(). Use the explicit ",
      "integration arguments for new calls. Legacy rules remain supported.",
      call. = FALSE
    )
  }
  ctl <- .sfa_control_resolve(a$control, model)
  list2env(ctl[setdiff(names(ctl), "seed")], frame)
  assign("control", ctl, frame)
  assign("optimizerControl", ctl, frame)
  assign(".legacyIntegration", int %||% list(), frame)
  invisible(ctl)
}

## Resolve controls for saved and internal mixture calls ----------
.sfa_control_engine <- function(control, frame, model = "mixture") {
  if (is.null(control)) {
    fields <- names(.sfa_control_defaults(model))
    control <- mget(fields, frame, inherits = FALSE)
  }
  out <- .sfa_control_resolve(control, model)
  list2env(out[setdiff(names(out), "seed")], frame)
  assign("optimizerControl", out, frame)
  out
}

## Merge fitting overrides without dropping inherited control fields ----------
.sfa_fit_merge <- function(base, override) {
  named <- function(x) {
    is.list(x) &&
      !is.object(x) &&
      length(x) > 0L &&
      length(names(x)) == length(x) &&
      all(nzchar(names(x)))
  }
  for (n in names(override)) {
    base[n] <- list(
      if (named(base[[n]]) && named(override[[n]])) {
        .sfa_fit_merge(base[[n]], override[[n]])
      } else {
        override[[n]]
      }
    )
  }
  base
}
