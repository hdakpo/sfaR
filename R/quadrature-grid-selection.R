################################################################################
#
# R auxiliary functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# quadrature grid selection
#-------------------------------------------------------------------------------

# Select a robust double-exponential quadrature grid ----------
# Selects the step size and truncation range for exp-sinh double-exponential
# (DE) quadrature by checking convergence of the log-likelihood at a supplied
# parameter vector.
# The procedure performs two complementary convergence checks.
# First, for a fixed truncation range, the DE step size is successively halved
# according to a dyadic sequence.
# Second, once convergence with respect to the step size has been reached, the
# truncation range is enlarged and the likelihood is evaluated again to assess
# the contribution from the tails.
# For a requested truncation range \eqn{s_{\max}} and step size
# h, the number of grid increments is chosen as
# \deqn{M = \lceil s_{\max}/h \rceil,}
# so that refinement of h does not shrink the integration window.
# The step-size convergence check compares two consecutive members of the dyadic
# sequence h_0,\;
# h_0/2,\;
# h_0/4,\ldots.
# Once this criterion is satisfied, the same step size is used on an enlarged
# integration window.
# Convergence is declared only when both the discretization and truncation
# checks satisfy their respective tolerances.
# If loglik_fun returns observation-level contributions, the procedure checks
# both the total log-likelihood difference and the largest absolute
# observation-level difference.
# This avoids declaring convergence when quadrature errors cancel across
# observations.
# The selected grid is conditional on parm0.
# For difficult likelihoods it is advisable to repeat the grid check at the
# final parameter estimates, particularly when the estimates are far from the
# starting values.
select_de_grid_robust <- function(
  parm0,
  loglik_fun,
  ...,
  nodes_fun,
  h0 = 0.25,
  max_level = 6,
  smax0 = 5,
  smax_step = 1,
  smax_max = 9,
  tol_h = 1e-7,
  tol_smax = 1e-8,
  verbose = TRUE
) {
  ## Argument checks ----------
  if (!is.function(loglik_fun)) {
    stop("'loglik_fun' must be a function.")
  }
  if (!is.function(nodes_fun)) {
    stop("'nodes_fun' must be a function of M and h.")
  }
  if (
    length(h0) != 1L ||
      !is.finite(h0) ||
      h0 <= 0
  ) {
    stop("'h0' must be a positive finite scalar.")
  }

  if (
    length(max_level) != 1L ||
      !is.finite(max_level) ||
      max_level < 1 ||
      max_level != as.integer(max_level)
  ) {
    stop("'max_level' must be an integer greater than or equal to 1.")
  }
  if (
    !is.finite(smax0) ||
      !is.finite(smax_step) ||
      !is.finite(smax_max) ||
      smax0 <= 0 ||
      smax_step <= 0 ||
      smax_max < smax0
  ) {
    stop(
      "'smax0' and 'smax_step' must be positive, ",
      "and 'smax_max' must be at least 'smax0'."
    )
  }
  if (
    !is.finite(tol_h) ||
      !is.finite(tol_smax) ||
      tol_h <= 0 ||
      tol_smax <= 0
  ) {
    stop("'tol_h' and 'tol_smax' must be positive.")
  }
  dots <- list(...)
  if (
    !is.null(names(dots)) &&
      "de" %in% names(dots)
  ) {
    stop(
      "'de' should not be supplied through '...'; ",
      "it is generated internally."
    )
  }
  ## Grid sequences ----------
  h_seq <- h0 / (2^(0:max_level))
  smax_seq <- seq(
    from = smax0,
    to = smax_max,
    by = smax_step
  )
  ## Ensure smax_max itself is tested if the sequence does not land on it
  ## exactly.
  if (tail(smax_seq, 1L) < smax_max - sqrt(.Machine$double.eps)) {
    smax_seq <- c(smax_seq, smax_max)
  }
  ## Storage ----------
  results <- list()
  idx <- 0L
  best <- NULL
  h_converged_at_max <- FALSE
  ## Helper to append diagnostics without overwriting rows ----------
  add_result <- function(
    kind,
    smax,
    smax_eff,
    h,
    M,
    nodes,
    loglik,
    diff_h = NA_real_,
    max_diff_h = NA_real_,
    diff_smax = NA_real_,
    max_diff_smax = NA_real_,
    status = "ok"
  ) {
    idx <<- idx + 1L
    results[[idx]] <<- data.frame(
      kind = kind,
      smax = smax,
      smax_eff = smax_eff,
      h = h,
      M = M,
      nodes = nodes,
      loglik = loglik,
      diff_h = diff_h,
      max_diff_h = max_diff_h,
      diff_smax = diff_smax,
      max_diff_smax = max_diff_smax,
      status = status,
      stringsAsFactors = FALSE
    )
    invisible(NULL)
  }
  ## Helper to evaluate one DE grid ----------
  evaluate_grid <- function(smax, h, M = NULL) {
    if (is.null(M)) {
      M <- max(
        1L,
        as.integer(ceiling(smax / h))
      )
    }
    quad <- nodes_fun(M = M, h = h)
    ans <- tryCatch(
      do.call(
        loglik_fun,
        c(
          list(parm0),
          dots,
          list(de = quad)
        )
      ),
      error = function(e) e
    )
    if (inherits(ans, "error")) {
      return(list(
        ok = FALSE,
        error = conditionMessage(ans),
        quad = quad,
        h = h,
        M = M,
        smax = smax,
        smax_eff = M * h,
        nodes = length(quad$logt)
      ))
    }
    ll_vec <- as.numeric(ans)
    if (
      length(ll_vec) == 0L ||
        any(!is.finite(ll_vec))
    ) {
      return(list(
        ok = FALSE,
        error = "nonfinite log-likelihood",
        quad = quad,
        h = h,
        M = M,
        smax = smax,
        smax_eff = M * h,
        nodes = length(quad$logt)
      ))
    }
    list(
      ok = TRUE,
      quad = quad,
      h = h,
      M = M,
      smax = smax,
      smax_eff = M * h,
      nodes = length(quad$logt),
      ll_vec = ll_vec,
      ll_sum = sum(ll_vec)
    )
  }
  ## Main search ----------
  for (is in seq_along(smax_seq)) {
    smax <- smax_seq[is]
    prev_ll <- NULL
    prev_ll_vec <- NULL
    for (h in h_seq) {
      cur <- evaluate_grid(
        smax = smax,
        h = h
      )
      ## Failed likelihood evaluation ----------
      if (!cur$ok) {
        add_result(
          kind = "grid",
          smax = cur$smax,
          smax_eff = cur$smax_eff,
          h = cur$h,
          M = cur$M,
          nodes = cur$nodes,
          loglik = NA_real_,
          status = cur$error
        )
        if (verbose) {
          cat(
            "smax =",
            smax,
            " h =",
            h,
            " M =",
            cur$M,
            " nodes =",
            cur$nodes,
            " evaluation failed:",
            cur$error,
            "\n"
          )
        }
        ## Do not compare a later grid against a failed one.
        prev_ll <- NULL
        prev_ll_vec <- NULL

        next
      }
      ## h-convergence diagnostics ----------
      if (is.null(prev_ll)) {
        diff_h <- NA_real_
        max_diff_h <- NA_real_
      } else {
        if (length(cur$ll_vec) != length(prev_ll_vec)) {
          stop(
            "'loglik_fun' returned vectors of different lengths ",
            "for different DE grids."
          )
        }
        diff_h <- cur$ll_sum - prev_ll

        max_diff_h <- max(
          abs(cur$ll_vec - prev_ll_vec)
        )
      }
      add_result(
        kind = "grid",
        smax = cur$smax,
        smax_eff = cur$smax_eff,
        h = cur$h,
        M = cur$M,
        nodes = cur$nodes,
        loglik = cur$ll_sum,
        diff_h = diff_h,
        max_diff_h = max_diff_h
      )
      if (verbose) {
        cat(
          "smax =",
          cur$smax,
          " smax_eff =",
          cur$smax_eff,
          " h =",
          cur$h,
          " M =",
          cur$M,
          " nodes =",
          cur$nodes,
          " logLik =",
          cur$ll_sum
        )
        if (!is.na(diff_h)) {
          cat(
            " diff_h =",
            diff_h,
            " max_diff_h =",
            max_diff_h
          )
        }
        cat("\n")
      }
      ## Keep the most recently successful grid as fallback.
      best <- list(
        converged = FALSE,
        reason = "maximum grid reached",
        quad = cur$quad,
        h = cur$h,
        M = cur$M,
        smax = cur$smax,
        smax_eff = cur$smax_eff,
        nodes = cur$nodes,
        loglik = cur$ll_sum
      )
      ## Has h converged at this smax? ----------
      h_ok <- !is.null(prev_ll) &&
        abs(diff_h) < tol_h &&
        max_diff_h < tol_h
      if (h_ok) {
        ## A larger smax must exist to establish tail convergence ----------
        if (is < length(smax_seq)) {
          smax_next <- smax_seq[is + 1L]
          ## Make sure that the tail-check grid genuinely extends the current
          ## effective range.
          M_next <- max(
            cur$M + 1L,
            as.integer(ceiling(smax_next / h))
          )
          nxt <- evaluate_grid(
            smax = smax_next,
            h = h,
            M = M_next
          )
          if (!nxt$ok) {
            add_result(
              kind = "tail_check",
              smax = nxt$smax,
              smax_eff = nxt$smax_eff,
              h = nxt$h,
              M = nxt$M,
              nodes = nxt$nodes,
              loglik = NA_real_,
              status = nxt$error
            )
            if (verbose) {
              cat(
                "  tail check failed:",
                nxt$error,
                "\n"
              )
            }
          } else {
            if (length(nxt$ll_vec) != length(cur$ll_vec)) {
              stop(
                "'loglik_fun' returned vectors of different ",
                "lengths in the tail check."
              )
            }
            diff_smax <- nxt$ll_sum -
              cur$ll_sum

            max_diff_smax <- max(
              abs(nxt$ll_vec - cur$ll_vec)
            )
            add_result(
              kind = "tail_check",
              smax = nxt$smax,
              smax_eff = nxt$smax_eff,
              h = nxt$h,
              M = nxt$M,
              nodes = nxt$nodes,
              loglik = nxt$ll_sum,
              diff_smax = diff_smax,
              max_diff_smax = max_diff_smax
            )
            if (verbose) {
              cat(
                "  tail check:",
                "smax_next =",
                nxt$smax,
                " smax_eff =",
                nxt$smax_eff,
                " logLik_next =",
                nxt$ll_sum,
                " diff_smax =",
                diff_smax,
                " max_diff_smax =",
                max_diff_smax,
                "\n"
              )
            }
            tail_ok <-
              abs(diff_smax) < tol_smax &&
              max_diff_smax < tol_smax
            if (tail_ok) {
              ## Return the larger grid used for the successful tail check.
              ## It has already been evaluated and is the more conservative
              ## choice.
              return(list(
                converged = TRUE,
                reason = "h and smax convergence satisfied",
                quad = nxt$quad,
                h = nxt$h,
                M = nxt$M,
                smax = nxt$smax,
                smax_eff = nxt$smax_eff,
                nodes = nxt$nodes,
                loglik = nxt$ll_sum,
                table = do.call(
                  rbind,
                  results
                )
              ))
            }
            if (verbose) {
              cat(
                "  smax not sufficient; ",
                "expanding integration window.\n",
                sep = ""
              )
            }
          }
          ## h is already sufficiently fine.
          ## If the tail test fails, move directly to a wider integration window
          ## instead of refining h further at this smax.
          break
        } else {
          ## We are already at the maximum permitted window.
          ## Do not falsely declare tail convergence by comparing the grid with
          ## itself.
          h_converged_at_max <- TRUE
          if (verbose) {
            cat(
              "  h convergence satisfied, but tail ",
              "convergence could not be established because ",
              "smax_max has been reached.\n",
              sep = ""
            )
          }
        }
      }
      prev_ll <- cur$ll_sum
      prev_ll_vec <- cur$ll_vec
    }
  }
  ## No fully converged grid ----------
  if (is.null(best)) {
    stop(
      "No finite log-likelihood was obtained from any DE grid."
    )
  }
  if (h_converged_at_max) {
    best$reason <-
      "h converged but tail convergence was not established at smax_max"
    warning(
      "DE step-size convergence was reached, but tail ",
      "convergence could not be established before smax_max."
    )
  } else {
    best$reason <-
      "maximum grid reached without satisfying both tolerances"
    warning(
      "DE grid did not satisfy both convergence criteria; ",
      "returning the finest successful grid tried."
    )
  }
  best$table <- do.call(
    rbind,
    results
  )
  best
}

# Integration rules ----------
# Resolve the integration rule for specific convolutions
.integration_rules <- list(
  gamma = list(
    auto = "pcf",
    available = c("pcf", "gl", "de", "sl")
  ),
  nakagami = list(
    auto = "pcf",
    available = c("pcf", "gl", "de", "sl")
  ),
  # DE is the default for Weibull likelihoods.
  # The transformed integrand contains x^(1/k), which can slow Gauss-Laguerre
  # convergence near zero.
  # A fixed GL rule can also miss narrow likelihood peaks when noise is small.
  # GL remains available and can be efficient near the exponential case k = 1.
  # Check accuracy by refining the rule or comparing another integration method.
  weibull = list(
    auto = "de",
    available = c("de", "gl", "sl")
  ),
  lognormal = list(
    auto = "de",
    available = c("de", "gh", "sl")
  ),
  # SL is the default for Birnbaum-Saunders likelihoods.
  # Fixed GH nodes can miss narrow, observation-dependent likelihood peaks.
  # Simulation avoids that fixed-grid problem, but draw sensitivity still needs
  # checking.
  # GH remains useful for small shape parameters and for the unconditional
  # efficiency integral, which has no observation-likelihood peak.
  birnsaun = list(
    auto = "sl",
    available = c("sl", "de", "gh")
  ),
  invgauss = list(
    auto = "de",
    available = c("de", "gl", "sl")
  ),
  gengamma = list(
    auto = "de",
    available = c("de", "gl", "sl")
  ),
  betaexpo = list(
    auto = "gj",
    available = c("gj", "de", "sl")
  ),
  gb2 = list(
    auto = "de",
    available = c("de", "gj", "sl")
  )
)

.resolve_int_rule <- function(distribution, intRule = "auto") {
  info <- .integration_rules[[distribution]]
  if (is.null(info)) {
    stop("Unknown distribution: ", distribution)
  }
  if (identical(intRule, "auto")) {
    return(info$auto)
  }
  if (!intRule %in% info$available) {
    stop(
      sprintf(
        "Integration rule '%s' is not available for '%s'. ",
        intRule,
        distribution
      ),
      "Available rules are: ",
      paste(info$available, collapse = ", "),
      "."
    )
  }
  intRule
}

# Read Gaussian nodes and log weights ----------
.sfa_gaussian_components <- function(
  rule,
  kind = c("gl", "gh"),
  min_nodes = 2L
) {
  kind <- match.arg(kind)
  label <- if (kind == "gl") "Gauss-Laguerre" else "Gauss-Hermite"
  if (!is.list(rule) || is.null(rule$x)) {
    stop(label, " rule must contain nodes in 'x'.", call. = FALSE)
  }
  x <- as.numeric(rule$x)
  fields <- if (kind == "gh") c("log_w", "logw") else c("logw", "log_w")
  logw <- NULL
  for (field in fields) {
    if (!is.null(rule[[field]])) {
      logw <- as.numeric(rule[[field]])
      break
    }
  }
  if (is.null(logw)) {
    if (is.null(rule$w)) {
      stop(label, " rule must contain 'w', 'logw' or 'log_w'.", call. = FALSE)
    }
    w <- as.numeric(rule$w)
    if (any(!is.finite(w)) || any(w < 0)) {
      stop(label, " weights must be finite and nonnegative.", call. = FALSE)
    }
    logw <- log(w)
  }
  if (
    length(x) < min_nodes ||
      length(logw) != length(x) ||
      any(!is.finite(x)) ||
      (kind == "gl" && any(x <= 0)) ||
      !.sfa_logw_ok(logw)
  ) {
    stop(
      label,
      " nodes and weights are inconsistent or unusable.",
      call. = FALSE
    )
  }
  list(x = x, logw = logw)
}

# Recover a stored Gaussian rule ----------
.sfa_fitted_gaussian_rule <- function(
  object,
  kind = c("gl", "gh"),
  required = TRUE
) {
  kind <- match.arg(kind)
  field <- if (kind == "gl") "gL" else "gH"
  rule <- object$intInfo[[field]]
  if (is.null(rule)) {
    rule <- object[[field]]
  }
  if (required && is.null(rule)) {
    label <- if (kind == "gl") "Gauss-Laguerre" else "Gauss-Hermite"
    stop("The ", label, " rule used for estimation is missing.", call. = FALSE)
  }
  rule
}

# Recover a fitted GL order caller ----------
.sfa_fitted_gl_order <- function(object, fallback = character()) {
  candidates <- list(
    nGL = object$intInfo$nGL,
    n_nodes = object$intInfo$n_nodes,
    Nodes = object$Nodes
  )
  order <- NULL
  for (field in c("nGL", fallback)) {
    if (!is.null(candidates[[field]])) {
      order <- candidates[[field]]
      break
    }
  }
  if (
    !is.numeric(order) ||
      length(order) != 1L ||
      !is.finite(order) ||
      order < 2 ||
      order != floor(order) ||
      order > .Machine$integer.max
  ) {
    stop(
      "The fitted Gauss-Laguerre order is missing or invalid.",
      call. = FALSE
    )
  }
  as.integer(order)
}

# Build a generalized Gauss-Laguerre rule with shape derivatives ----------
# Use alpha = shape - 1 for the weight x^(shape - 1) * exp(-x).
# Return nodes, normalized log probabilities, node derivatives and
# log-probability derivatives.
# The Gamma(shape) normalizer is absorbed into the probabilities, matching the
# TMB rule.
# Keep raw unnormalized weights separate to avoid overflow and ambiguous weight
# conventions.
.gl_deriv_rule <- function(nGL, shape) {
  quad <- tryCatch(
    gauss_laguerre_deriv(n = as.integer(nGL), alpha = shape - 1),
    error = function(e) NULL
  )
  if (is.null(quad)) {
    return(NULL)
  }
  base <- tryCatch(
    .sfa_gaussian_components(
      list(x = quad$x, logw = quad$log_prob),
      "gl",
      min_nodes = 1L
    ),
    error = function(e) NULL
  )
  dx <- as.numeric(quad$dx_dalpha)
  dlp <- as.numeric(quad$dlogprob_dalpha)
  if (
    is.null(base) ||
      length(dx) != length(base$x) ||
      length(dlp) != length(base$x) ||
      any(!is.finite(dx)) ||
      any(!is.finite(dlp))
  ) {
    return(NULL)
  }
  x <- base$x
  log_prob <- base$logw
  list(
    x = x,
    log_prob = log_prob,
    dx_dalpha = dx,
    dlogprob_dalpha = dlp
  )
}

# the generalized Gauss-Laguerre rule without derivatives
# Same shape argument and same two output fields as .gl_deriv_rule, so the
# efficiency, moment and marginal-effect functions read one rule builder and the
# likelihoods read the other, instead of each spelling
# gauss_laguerre_rule(alpha = shape - 1, normalized = TRUE, return_log =
# TRUE) out again and having to remember that the field is logw and not log_w.
# The nodes are eigenvalues and do not depend on the normalisation, so these are
# the same nodes the derivative-carrying rule returns, and log_prob is the same
# normalized log probability.
.gl_prob_rule <- function(nGL, shape) {
  gl <- gauss_laguerre_rule(
    n = as.integer(nGL),
    alpha = shape - 1,
    normalized = TRUE,
    return_log = TRUE
  )
  components <- .sfa_gaussian_components(gl, "gl", min_nodes = 1L)
  list(x = components$x, log_prob = components$logw)
}

# Build a Gauss-Jacobi rule in Beta-shape order ----------
# For T ~ Beta(shape1, shape2) and t = (1 + x)/2, use
#   alpha = shape2 - 1, beta = shape1 - 1.
# The Jacobi and Beta parameter orders are reversed.
# Use the same mapping in R and TMB, including shape derivatives.
# Normalized probabilities absorb the Beta normalizer.
# Beta-exponential uses Beta(b, a), whereas GB2 uses Beta(p, q).
.gj_deriv_rule <- function(nGJ, shape1, shape2) {
  quad <- tryCatch(
    gauss_jacobi_deriv(
      n = as.integer(nGJ),
      alpha = shape2 - 1,
      beta = shape1 - 1
    ),
    error = function(e) NULL
  )
  if (is.null(quad)) {
    return(NULL)
  }
  x <- as.numeric(quad$x)
  log_prob <- as.numeric(quad$log_prob)
  if (
    length(x) == 0L ||
      any(!is.finite(x)) ||
      any(x <= -1) ||
      any(x >= 1) ||
      any(!is.finite(log_prob))
  ) {
    return(NULL)
  }
  list(
    x = x,
    log_prob = log_prob,
    dx_dshape1 = as.numeric(quad$dx_dbeta),
    dx_dshape2 = as.numeric(quad$dx_dalpha),
    dlogprob_dshape1 = as.numeric(quad$dlogprob_dbeta),
    dlogprob_dshape2 = as.numeric(quad$dlogprob_dalpha)
  )
}

# normalise a DE rule to the vectors the kernels want
# de_expsinh_nodes_log() emits logt and logw, where
#   logw = log(h) + log(pi/2) + log cosh(s) + logt,
# so the exp-sinh Jacobian t is INSIDE logw.
# A kernel multiplying x^(shape-1) wants logw as it stands;
# one multiplying x^shape -- the Nakagami, Weibull and GenGamma TMB models --
# wants it taken back out.
# Both are returned so neither family has to remember which it is.
# Idempotent: feeding it its own output takes the log_x/logw branch and returns
# the same five fields.
# That is what lets the backend hand `rule` straight to the likelihood while
# select_de_grid_robust hands the same function a raw
# de_expsinh_nodes_log() object.
.de_rule <- function(de) {
  log_x <- if (!is.null(de$log_x)) as.numeric(de$log_x) else as.numeric(de$logt)
  logw <- if (!is.null(de$logw)) {
    as.numeric(de$logw)
  } else {
    as.numeric(de$log_base_weight) + log_x
  }
  Q <- length(log_x)
  if (
    Q < 1L ||
      length(logw) != Q ||
      any(!is.finite(log_x)) ||
      any(!is.finite(logw))
  ) {
    stop(
      "'de' must contain finite logt/logw or log_x/log_base_weight.",
      call. = FALSE
    )
  }
  list(
    x = exp(log_x),
    log_x = log_x,
    log_base_weight = logw - log_x,
    logw = logw,
    Q = Q
  )
}

# normalise a tanh-sinh (0,1) rule to the vectors the kernels want
# de_tanhsinh01_nodes_log() returns t, logt, log1mt and logw.
# logt and
# log1mt come from stable logistic identities rather than log(t) and
# log1p(-t), which is what makes the endpoints usable at all -- the raw
# t rounds to 0 or 1 long before logt or log1mt stop being informative.
# FREE CHECK: sum(exp(logw)) must be 1, because the rule integrates the constant
# 1 over (0,1).
.de01_rule <- function(de, tol = 1e-8) {
  need <- c("logt", "log1mt", "logw")
  if (is.null(de) || !all(need %in% names(de))) {
    stop(
      "'de' must contain logt, log1mt and logw from ",
      "de_tanhsinh01_nodes_log().",
      call. = FALSE
    )
  }
  logt <- as.numeric(de$logt)
  log1mt <- as.numeric(de$log1mt)
  logw <- as.numeric(de$logw)
  if (length(log1mt) != length(logt) || length(logw) != length(logt)) {
    stop("The tanh-sinh vectors must have equal length.", call. = FALSE)
  }
  ok <- is.finite(logt) & is.finite(log1mt) & is.finite(logw) & logt < 0
  logt <- logt[ok]
  log1mt <- log1mt[ok]
  logw <- logw[ok]
  if (length(logt) < 2L) {
    stop("The tanh-sinh rule has fewer than two usable nodes.", call. = FALSE)
  }
  total <- sum(exp(logw))
  if (!is.finite(total) || abs(total - 1) > tol) {
    stop(
      sprintf(
        "The tanh-sinh rule integrates 1 over (0,1) to %.10f rather than 1.",
        total
      ),
      call. = FALSE
    )
  }
  list(type = "de", logt = logt, log1mt = log1mt, logw = logw, Q = length(logt))
}

# Rule normalisation ----------
## Convert Hermite nodes and weights ----------
# Normal output uses z nodes with unit-mass log weights.
# Physicists' output uses x nodes with weights integrating exp(-x^2).
# The input convention is declared or identified from its total mass.
# Valid physicists' output is checked against sqrt(pi) without rescaling it.
.sfa_normalise_gh <- function(gh, convention = c("normal", "physicists")) {
  convention <- match.arg(convention)
  components <- .sfa_gaussian_components(gh, "gh")
  x <- components$x
  log_w <- components$logw
  m0 <- max(log_w)
  log_total <- m0 + log(sum(exp(log_w - m0)))
  total <- exp(log_total)
  if (is.null(gh$variant)) {
    if (abs(total - sqrt(pi)) <= 1e-6 * sqrt(pi)) {
      variant <- "physicists"
    } else if (abs(total - sqrt(2 * pi)) <= 1e-6 * sqrt(2 * pi)) {
      variant <- "probabilists"
    } else if (abs(total - 1) <= 1e-6) {
      variant <- "normal"
    } else {
      stop(
        "Hermite weights do not identify a physicists', probabilists' or normal rule.",
        call. = FALSE
      )
    }
  } else {
    variant <- gh$variant
    if (
      !is.character(variant) ||
        length(variant) != 1L ||
        is.na(variant) ||
        !tolower(variant) %in% c("physicists", "raw", "probabilists", "normal")
    ) {
      stop("Unknown Gauss-Hermite variant.", call. = FALSE)
    }
    variant <- tolower(variant)
  }
  if (variant %in% c("physicists", "raw")) {
    z <- sqrt(2) * x
    lp <- log_w - 0.5 * log(pi)
  } else if (variant == "probabilists") {
    z <- x
    lp <- log_w - .HALF_LOG2PI
  } else {
    z <- x
    lp <- log_w
  }
  if (convention == "physicists") {
    # Lognormal kernels carry their own 1/sqrt(pi) factor.
    # Preserve a valid physicists' rule rather than silently rescaling it.
    logw <- if (variant %in% c("physicists", "raw")) {
      log_w
    } else if (variant == "probabilists") {
      log_w - 0.5 * log(2)
    } else {
      log_w + 0.5 * log(pi)
    }
    m <- max(logw)
    mass <- exp(m) * sum(exp(logw - m))
    if (!is.finite(mass) || abs(mass - sqrt(pi)) > 1e-8 * sqrt(pi)) {
      stop("The Gauss-Hermite weights must sum to sqrt(pi).", call. = FALSE)
    }
    return(list(
      type = "gh",
      x = if (variant %in% c("physicists", "raw")) x else x / sqrt(2),
      logw = logw
    ))
  }
  m <- max(lp)
  lp <- lp - (m + log(sum(exp(lp - m))))
  list(type = "gh", z = z, logw = lp)
}

# Automatic quadrature-order controls and fill in their defaults ----------
.sfa_order_control <- function(x, initial, gradtol) {
  if (is.null(x) || identical(x, FALSE)) {
    return(NULL)
  }
  if (identical(x, TRUE)) {
    x <- list()
  }
  defaults <- list(
    max = max(512L, 4 * initial),
    factor = 2,
    consecutive = 2L,
    loglik_abs = 1e-7,
    loglik_rel = 1e-8,
    score_tol = gradtol / 10,
    check_score = TRUE,
    final = TRUE,
    max_refits = 2L,
    warn = TRUE
  )
  if (
    !is.list(x) ||
      (length(x) &&
        (is.null(names(x)) ||
          anyNA(names(x)) ||
          any(!nzchar(names(x))) ||
          anyDuplicated(names(x)) ||
          any(!names(x) %in% names(defaults))))
  ) {
    stop(
      "'intControl$order' must be TRUE, FALSE, or a uniquely named list of order controls.",
      call. = FALSE
    )
  }
  if (any(vapply(x, is.null, logical(1)))) {
    stop("Order control values cannot be NULL.", call. = FALSE)
  }
  ctl <- modifyList(defaults, x)
  for (nm in c("max", "consecutive", "max_refits")) {
    ctl[[nm]] <- .sfa_number(
      ctl[[nm]],
      paste0("order$", nm),
      if (nm == "max") {
        initial
      } else if (nm == "consecutive") {
        1
      } else {
        0
      },
      integer = TRUE
    )
  }
  ctl$factor <- .sfa_number(ctl$factor, "order$factor", 1, strict = TRUE)
  for (nm in c("loglik_abs", "loglik_rel", "score_tol")) {
    ctl[[nm]] <- .sfa_number(ctl[[nm]], paste0("order$", nm), 0)
  }
  if (ctl$loglik_abs == 0 && ctl$loglik_rel == 0) {
    stop(
      "At least one log-likelihood tolerance must be positive.",
      call. = FALSE
    )
  }
  for (nm in c("check_score", "final", "warn")) {
    .sfa_logical(ctl[[nm]], paste0("order$", nm))
  }
  ctl
}

# Order-control field corresponding to GL, GH or GJ quadrature ----------
.sfa_order_key <- function(rule) {
  switch(rule, gl = "nGL", gh = "nGH", gj = "nGJ")
}

# Release the native AD object owned by a likelihood backend ----------
.sfa_order_free <- function(b) {
  if (is.function(b$free)) {
    b$free()
    return(invisible(NULL))
  }
  obj <- b$raw_ad$obj_tot %||% b$ad$obj_tot
  if (!is.null(obj)) {
    try(TMB::FreeADFun(obj), silent = TRUE)
  }
  invisible(NULL)
}

# Fixed construction inputs for rebuilding quadrature backends ----------
# Capture only immutable construction inputs, never a live AD object.
.sfa_order_factory <- function(
  spec,
  args,
  integration,
  log_P_bounds,
  log_mu_bounds
) {
  force(spec)
  force(args)
  force(integration)
  force(log_P_bounds)
  force(log_mu_bounds)
  integration$control$order <- NULL
  key <- .sfa_order_key(integration$rule)
  # Build a fixed-order likelihood backend at the requested parameter vector
  function(n, p) {
    fixed <- integration
    fixed$control[[key]] <- n
    .sfa_backend_fixed(spec, p, args, fixed, log_P_bounds, log_mu_bounds)
  }
}

# Likelihood backend with optional initial quadrature-order ----------
.sfa_backend <- function(
  spec,
  start,
  args,
  integration,
  log_P_bounds,
  log_mu_bounds
) {
  ctl <- integration$control$order
  if (is.null(ctl)) {
    return(.sfa_backend_fixed(
      spec,
      start,
      args,
      integration,
      log_P_bounds,
      log_mu_bounds
    ))
  }
  key <- .sfa_order_key(integration$rule)
  make <- .sfa_order_factory(
    spec,
    args,
    integration,
    log_P_bounds,
    log_mu_bounds
  )
  b <- make(integration$control[[key]], start)
  selected <- .sfa_order_select(b, integration$control[[key]], start, make, ctl)
  b <- selected$backend
  b$order_runtime <- list(
    make = make,
    control = ctl,
    initial = selected$diagnostics
  )
  b
}

# Likelihood contributions and optional AD scores ----------
.sfa_order_snapshot <- function(b, p, check_score) {
  tryCatch(
    {
      # Only values are needed from the R backend.
      # AD supplies the total score.
      if (!is.null(b$obs_name)) {
        f <- match.fun(b$obs_name)
        a <- c(list(parm = p), b$obs_args)
        if ("gradient" %in% names(formals(f))) {
          a$gradient <- FALSE
        }
        ll <- as.numeric(do.call(f, a))
      } else {
        ll <- as.numeric((b$obs_value %||% b$obs_fun)(p))
      }
      value <- as.numeric(b$ad$value_tot(p))
      score <- if (check_score) as.numeric(b$ad$grad_tot(p)) else numeric()
      if (
        !length(ll) ||
          length(value) != 1L ||
          any(!is.finite(c(ll, value, score))) ||
          (check_score && length(score) != length(p))
      ) {
        stop("Nonfinite or malformed likelihood/score.")
      }
      if (abs(sum(ll) - value) > 1e-7 * max(1, abs(value))) {
        stop("R and AD likelihoods disagree.")
      }
      list(valid = TRUE, obs = ll, value = value, score = score)
    },
    error = function(e) list(valid = FALSE, error = conditionMessage(e))
  )
}

# Evaluate accuracy of likelihood and score snapshots ----------
.sfa_order_compare <- function(a, b, ctl) {
  invalid <- !isTRUE(a$valid) ||
    !isTRUE(b$valid) ||
    length(a$obs) != length(b$obs) ||
    length(a$score) != length(b$score)
  if (invalid) {
    return(list(
      passed = FALSE,
      obs_ratio = Inf,
      total_ratio = Inf,
      score_gap = Inf,
      error = b$error %||% a$error %||% "Incompatible snapshots."
    ))
  }
  # Compute the largest likelihood discrepancy relative to its absolute and
  # relative tolerances
  ratio <- function(x, y) {
    gap <- abs(x - y)
    tolerance <- ctl$loglik_abs + ctl$loglik_rel * pmax(abs(x), abs(y))
    max(ifelse(gap == 0, 0, gap / tolerance))
  }
  obs_ratio <- ratio(a$obs, b$obs)
  total_ratio <- ratio(a$value, b$value)
  score_gap <- if (ctl$check_score) max(abs(a$score - b$score)) else NA_real_
  list(
    passed = obs_ratio <= 1 &&
      total_ratio <= 1 &&
      (!ctl$check_score || score_gap <= ctl$score_tol),
    obs_ratio = obs_ratio,
    total_ratio = total_ratio,
    score_gap = score_gap,
    error = NULL
  )
}

# Quadrature order by comparison with consecutive finer rules ----------
# Select the coarsest tested reference that agrees with consecutive higher
# orders.
# Keeping the reference fixed across successful probes avoids promoting a fitted
# rule merely because it has been checked against a finer one.
# Takes ownership of b;
# returns ownership of exactly one retained backend.
.sfa_order_select <- function(b, n, p, make, ctl) {
  returned <- FALSE
  on.exit(if (!returned) .sfa_order_free(b), add = TRUE)
  start_order <- n
  reference <- .sfa_order_snapshot(b, p, ctl$check_score)
  if (!reference$valid) {
    stop(
      "Cannot assess the starting quadrature order: ",
      reference$error,
      call. = FALSE
    )
  }
  reference_n <- last_n <- n
  successes <- 0L
  history <- list()
  invalid_probe <- FALSE
  repeat {
    next_n <- as.integer(min(
      ctl$max,
      max(last_n + 1, ceiling(last_n * ctl$factor))
    ))
    if (next_n <= last_n) {
      break
    }
    candidate <- tryCatch(make(next_n, p), error = function(e) {
      list(order_error = conditionMessage(e))
    })
    probe <- if (!is.null(candidate$order_error)) {
      list(valid = FALSE, error = candidate$order_error)
    } else {
      .sfa_order_snapshot(candidate, p, ctl$check_score)
    }
    comparison <- .sfa_order_compare(reference, probe, ctl)
    history[[length(history) + 1L]] <- c(
      list(reference = reference_n, probe = next_n),
      comparison
    )
    last_n <- next_n
    if (!probe$valid) {
      invalid_probe <- TRUE
      .sfa_order_free(candidate)
      # A failed finer rule cannot establish accuracy of the retained rule.
      # Stop at the last valid order rather than silently jumping over a
      # failure.
      break
    }
    if (comparison$passed) {
      successes <- successes + 1L
      .sfa_order_free(candidate)
      if (successes >= ctl$consecutive) break
    } else {
      .sfa_order_free(b)
      b <- candidate
      reference <- probe
      reference_n <- next_n
      successes <- 0L
    }
  }
  passed <- successes >= ctl$consecutive
  returned <- TRUE
  list(
    backend = b,
    diagnostics = list(
      initial_order = start_order,
      selected_order = reference_n,
      passed = passed,
      reason = if (passed) {
        "agreement"
      } else if (invalid_probe) {
        "invalid_probe"
      } else {
        "maximum_order"
      },
      comparisons = history
    )
  )
}

# Warn when quadrature accuracy has not been established ----------
.sfa_order_warn <- function(accuracy) {
  if (isTRUE(accuracy$control$warn) && !isTRUE(accuracy$passed)) {
    warning(
      if (!isTRUE(accuracy$control$final)) {
        paste0(
          "Automatic quadrature order selection did not establish initial accuracy. ",
          "Inspect intInfo$accuracy."
        )
      } else {
        paste0(
          "The final quadrature accuracy check did not pass. ",
          "Inspect intInfo$accuracy and increase the order/refit budget or compare another rule."
        )
      },
      call. = FALSE
    )
  }
}

# Fit at the selected quadrature order ----------
.sfa_fit_order <- function(
  backend,
  start,
  sequence,
  opt,
  run = .sfa_run_stages
) {
  runtime <- backend$order_runtime
  if (is.null(runtime)) {
    return(.sfa_de_finish(backend, run(backend, start, sequence, opt)))
  }
  returned <- FALSE
  on.exit(if (!returned) .sfa_order_free(backend), add = TRUE)
  # A factory is execution state and must never be stored in a fitted object.
  backend$order_runtime <- NULL
  ctl <- runtime$control
  initial_start <- start
  initial_order <- runtime$initial$selected_order
  order <- initial_order
  checks <- list()
  stages <- list()
  refits <- 0L
  fit_opt <- opt
  fit_opt$warn_nonconvergence <- FALSE
  repeat {
    if (refits > 0L) {
      fit_opt$message_context <- paste0(
        "Quadrature refit ",
        refits,
        " (order ",
        order,
        ")"
      )
    }
    result <- run(backend, start, sequence, fit_opt)
    stages <- c(
      stages,
      lapply(result$optim_stages, function(s) {
        s$order_cycle <- refits
        s$quadrature_order <- order
        s
      })
    )
    if (!ctl$final) {
      break
    }
    # The selector owns its input.
    # Build a separate copy so a failed or budget-limited check cannot free or
    # relabel the actual fitted rule.
    selected <- .sfa_order_select(
      runtime$make(order, result$mlParam),
      order,
      result$mlParam,
      runtime$make,
      ctl
    )
    d <- selected$diagnostics
    d$fitted_order <- order
    checks[[length(checks) + 1L]] <- d
    if (d$selected_order > order && refits < ctl$max_refits) {
      .sfa_order_free(backend)
      backend <- selected$backend
      order <- d$selected_order
      start <- result$mlParam
      refits <- refits + 1L
    } else {
      .sfa_order_free(selected$backend)
      break
    }
  }
  final <- if (ctl$final) utils::tail(checks, 1L)[[1L]] else NULL
  passed <- if (ctl$final) {
    isTRUE(final$passed) && final$selected_order == order
  } else {
    isTRUE(runtime$initial$passed)
  }
  accuracy <- list(
    enabled = TRUE,
    control = ctl,
    initial = runtime$initial,
    final = final,
    checks = checks,
    refits = refits,
    fitted_order = order,
    passed = passed,
    final_checked = ctl$final,
    status = if (!ctl$final) {
      "initial_only"
    } else if (passed) {
      "passed"
    } else {
      "unverified"
    }
  )
  backend$intInfo$accuracy <- accuracy
  result$optim_stages <- stages
  result$startVal <- initial_start
  result$startLoglik <- as.numeric(backend$ad$value_tot(initial_start))
  fo_warn_if_not_converged_r(
    result$mleObj,
    utils::tail(sequence, 1L)[[1L]]$method,
    warn_nonconvergence = opt$warn_nonconvergence
  )
  .sfa_order_warn(accuracy)
  returned <- TRUE
  list(backend = backend, result = result)
}

# Unsuccessful final quadrature checks before Wald inference ----------
.sfa_order_inference_failed <- function(object) {
  infos <- if (
    inherits(object, c("sfamixturecross", "sfalcmcross")) &&
      identical(object$lcmVersion, 2L)
  ) {
    object$intInfo
  } else {
    list(object$intInfo)
  }
  any(vapply(
    infos,
    function(i) {
      isTRUE(i$accuracy$enabled) &&
        isTRUE(i$accuracy$control$final) &&
        !isTRUE(i$accuracy$passed)
    },
    logical(1)
  ))
}

# Joint-mixture backends with one component ----------
.sfa_lcm_order_factory <- function(spec, k, component_make) {
  force(spec)
  force(k)
  force(component_make)
  # Rebuild the joint mixture after replacing one component quadrature backend
  function(n, p) {
    component <- component_make(n, p[spec$classes[[k]]$index])
    on.exit(.sfa_order_free(component), add = TRUE)
    changed <- spec
    c <- changed$classes[[k]]
    c$intInfo <- component$intInfo
    c$obs_name <- component$obs_name
    c$obs_args <- component$obs_args
    c$nativeData <- component$ad$obj_tot$env$data
    c$nativeRule <- c$nativeData[setdiff(
      names(c$nativeData),
      c("Xvar", "muHvar", "uHvar", "vHvar", "Yvar", "wHvar", "N")
    )]
    changed$classes[[k]] <- c
    b <- .sfa_lcm_backend(changed, p)
    b$order_spec <- changed
    b
  }
}

# Verify component orders ----------
# Final component orders are tested on the weighted joint mixture, including
# membership scores.
# After any refit all enabled components are checked again.
.sfa_lcm_finish_order <- function(
  backend,
  result,
  spec,
  runtimes,
  sequence,
  opt
) {
  active <- which(!vapply(runtimes, is.null, logical(1)))
  if (!length(active)) {
    return(list(backend = backend, result = result, spec = spec))
  }
  checks <- lapply(runtimes, function(x) list())
  refits <- integer(length(runtimes))
  stages <- result$optim_stages
  original_start <- result$startVal
  cycle <- 0L
  fit_opt <- opt
  fit_opt$warn_nonconvergence <- FALSE
  repeat {
    upgrades <- list()
    for (k in active) {
      rt <- runtimes[[k]]
      if (!rt$control$final) {
        next
      }
      n <- spec$classes[[k]]$intInfo[[.sfa_order_key(
        spec$classes[[k]]$intRuleUsed
      )]]
      make <- .sfa_lcm_order_factory(spec, k, rt$make)
      selected <- .sfa_order_select(
        make(n, result$mlParam),
        n,
        result$mlParam,
        make,
        rt$control
      )
      d <- selected$diagnostics
      d$fitted_order <- n
      checks[[k]][[length(checks[[k]]) + 1L]] <- d
      if (d$selected_order > n && refits[k] < rt$control$max_refits) {
        upgrades[[as.character(k)]] <- selected$backend$order_spec$classes[[k]]
      }
      .sfa_order_free(selected$backend)
    }
    if (!length(upgrades)) {
      break
    }
    for (key in names(upgrades)) {
      k <- as.integer(key)
      spec$classes[[k]] <- upgrades[[key]]
      refits[k] <- refits[k] + 1L
    }
    .sfa_order_free(backend)
    backend <- .sfa_lcm_backend(spec, result$mlParam)
    cycle <- cycle + 1L
    fit_opt$message_context <- paste0("Mixture quadrature refit ", cycle)
    result <- .sfa_run_stages(backend, result$mlParam, sequence, fit_opt)
    stages <- c(
      stages,
      lapply(result$optim_stages, function(s) {
        s$order_cycle <- cycle
        s
      })
    )
  }
  for (k in active) {
    rt <- runtimes[[k]]
    ctl <- rt$control
    n <- spec$classes[[k]]$intInfo[[.sfa_order_key(
      spec$classes[[k]]$intRuleUsed
    )]]
    final <- if (ctl$final) utils::tail(checks[[k]], 1L)[[1L]] else NULL
    passed <- if (ctl$final) {
      isTRUE(final$passed) && final$selected_order == n
    } else {
      isTRUE(rt$initial$passed)
    }
    accuracy <- list(
      enabled = TRUE,
      control = ctl,
      initial = rt$initial,
      final = final,
      checks = checks[[k]],
      refits = refits[k],
      fitted_order = n,
      passed = passed,
      final_checked = ctl$final,
      scope = "weighted_joint_mixture",
      status = if (!ctl$final) {
        "initial_only"
      } else if (passed) {
        "passed"
      } else {
        "unverified"
      }
    )
    spec$classes[[k]]$intInfo$accuracy <- accuracy
    .sfa_order_warn(accuracy)
  }
  result$startVal <- original_start
  result$startLoglik <- as.numeric(backend$ad$value_tot(original_start))
  result$optim_stages <- stages
  list(backend = backend, result = result, spec = spec)
}

# Recover and validate the saved DE grid without selecting new nodes ----------
.sfa_fitted_de_rule <- function(object, domain = c("positive", "unit")) {
  domain <- match.arg(domain)
  info <- object$intInfo
  de <- info$de %||% info
  if (is.null(de) || !is.list(de)) {
    stop("The fitted object does not carry its DE grid.", call. = FALSE)
  }
  if (domain == "unit") {
    return(.de01_rule(de))
  }
  .de_rule(de)
}

# Require the complete simulation configuration saved by the fitter ----------
.sfa_fitted_sl_control <- function(object) {
  fields <- c("nSim", "simType", "seed", "prime", "burn", "leap")
  ctl <- object$intInfo
  missing <- fields[vapply(fields, function(nm) is.null(ctl[[nm]]), logical(1))]
  if (length(missing)) {
    stop(
      "Missing fitted SL controls: ",
      paste(missing, collapse = ", "),
      paste0(
        ". ",
        "Refit the model."
      ),
      call. = FALSE
    )
  }
  utils::modifyList(ctl, .normalize_sl_control(ctl[fields]))
}

# Pass one validated simulation configuration to a family stream ----------
.sfa_sl_stream_call <- function(native, control, ...) {
  # Callers validate controls once;
  # additional fitted metadata stays in R.
  ctl <- control
  args <- c(
    list(...),
    list(
      Nsim = ctl$nSim,
      simType = ctl$simType,
      seed = ctl$seed,
      prime = ctl$prime,
      burn = ctl$burn,
      leap = ctl$leap
    )
  )
  do.call(get(native, mode = "function"), args)
}

# Fixed and adaptive double-exponential integration ----------
## Generate one DE recipe with explicit spacing and window metadata ----------
.sfa_de_recipe <- function(domain, h, M, logt_max = 500) {
  .sfa_number(h, "DE spacing", 0, strict = TRUE)
  M <- .sfa_number(M, "DE half-count", 1, 1000000, integer = TRUE)
  rule <- if (domain == "unit") {
    de_tanhsinh01_nodes_log(M = M, h = h)
  } else {
    de_expsinh_nodes_log(M = M, h = h, logt_max = logt_max)
  }
  rule$h <- h
  rule$M <- M
  rule$smax <- h * M
  rule$logt_max <- logt_max
  rule
}

## Choose a safe positive-node range for the integration variable ----------
.sfa_de_logmax <- function(family) {
  if (family == "lognormal") 500 else 300
}

## Supply one family-aware DE generator to the automatic selector ----------
.sfa_de_generator <- function(family, domain) {
  force(family)
  force(domain)
  function(M, h) .sfa_de_recipe(domain, h, M, .sfa_de_logmax(family))
}

## Convert a requested count into a fixed symmetric DE grid ----------
.sfa_de_fixed <- function(domain, Nodes, logt_max = 500) {
  Nodes <- .sfa_number(Nodes, "Nodes", 2, 2000001, integer = TRUE)
  M <- as.integer(ceiling((Nodes - 1) / 2))
  .sfa_de_recipe(domain, h = 5 / M, M = M, logt_max = logt_max)
}

## Recover DE geometry from metadata or transformed nodes ----------
.sfa_de_geometry <- function(de, selected = NULL) {
  h <- de$h %||% selected$h
  M <- de$M %||% selected$M
  if (is.null(h) || is.null(M)) {
    t <- de$logt %||% de$log_x
    s <- if (!is.null(de$log1mt)) {
      asinh((t - de$log1mt) / pi)
    } else {
      asinh(2 * t / pi)
    }
    steps <- diff(sort(unique(s[is.finite(s)])))
    if (length(steps)) {
      h <- stats::median(steps[steps > 0])
      M <- ceiling(max(abs(s)) / h)
    }
  }
  if (
    length(h) != 1L ||
      length(M) != 1L ||
      !is.finite(h) ||
      !is.finite(M) ||
      h <= 0 ||
      M < 1
  ) {
    stop(
      "The DE rule has no usable spacing and window metadata.",
      call. = FALSE
    )
  }
  list(h = h, M = as.integer(M), smax = h * M, logt_max = de$logt_max %||% 500)
}

## Build a separate DE mesh or tail probe ----------
.sfa_de_probe <- function(domain, geometry, kind) {
  h <- geometry$h / 2
  M <- 2 * geometry$M
  if (kind == "tail") {
    M <- ceiling((geometry$smax + 1) / h)
  }
  .sfa_de_recipe(domain, h, M, geometry$logt_max %||% 500)
}

## Set tolerances for the final likelihood and score comparison ----------
.sfa_de_check_control <- function(gradtol = 1e-6) {
  list(
    final = TRUE,
    warn = TRUE,
    loglik_abs = 1e-7,
    loglik_rel = 1e-8,
    check_score = TRUE,
    score_tol = max(gradtol / 10, 1e-7)
  )
}

## Capture immutable construction inputs for final DE probes ----------
.sfa_de_factory <- function(dist, data, bounds, control, geometry, domain) {
  force(dist)
  force(data)
  force(bounds)
  force(control)
  force(geometry)
  force(domain)
  function(p, kind) {
    ctl <- control
    ctl$de <- .sfa_de_probe(domain, geometry, kind)
    ctl$grid <- NULL
    ctl$final <- FALSE
    do.call(
      .make_shape_backend,
      c(
        list(
          dist = dist,
          intRule = "de",
          intControl = ctl,
          startVal = p,
          shape_bounds = bounds
        ),
        data
      )
    )
  }
}

## Compare fitted DE likelihoods and scores with separate probes ----------
.sfa_de_accuracy <- function(backend, p, runtime, make = runtime$make) {
  ctl <- runtime$control
  snapshots <- list(fitted = .sfa_order_snapshot(backend, p, TRUE))
  errors <- list()
  grids <- list(fitted = backend$intInfo[c("h", "M", "n_nodes")])
  for (kind in c("mesh", "tail")) {
    job <- tryCatch(
      {
        b <- make(p, kind)
        tryCatch(
          list(
            snapshot = .sfa_order_snapshot(b, p, TRUE),
            grid = b$intInfo[c("h", "M", "n_nodes")]
          ),
          finally = .sfa_order_free(b)
        )
      },
      error = function(e) {
        list(snapshot = list(valid = FALSE, error = conditionMessage(e)))
      }
    )
    snapshots[[kind]] <- job$snapshot
    grids[[kind]] <- job$grid
    errors[[kind]] <- job$snapshot$error
  }
  mesh <- .sfa_order_compare(snapshots$fitted, snapshots$mesh, ctl)
  tail <- .sfa_order_compare(snapshots$mesh, snapshots$tail, ctl)
  wide <- .sfa_order_compare(snapshots$fitted, snapshots$tail, ctl)
  passed <- mesh$passed && tail$passed && wide$passed
  list(
    enabled = TRUE,
    control = ctl,
    passed = passed,
    final_checked = TRUE,
    status = if (passed) "passed" else "unverified",
    method = "de",
    deAdaptive = runtime$adaptive,
    refits = 0L,
    fitted_nodes = backend$intInfo$n_nodes,
    grids = grids,
    final = list(mesh = mesh, tail = tail, combined = wide),
    errors = errors,
    scope = "fitted_objective",
    fitted_grid_unchanged = TRUE
  )
}

## Report failed DE accuracy while retaining the fitted grid ----------
.sfa_de_warn <- function(accuracy) {
  if (!isTRUE(accuracy$passed)) {
    warning(
      paste0(
        "The final DE accuracy check did not pass. ",
        "The fitted grid is unchanged. ",
        "Inspect intInfo$accuracy and consider a finer fixed grid."
      ),
      call. = FALSE
    )
  }
  invisible(accuracy)
}

## Attach final DE diagnostics to the fitted backend ----------
.sfa_de_finish <- function(backend, result) {
  runtime <- backend$de_runtime
  backend$de_runtime <- NULL
  if (!is.null(runtime)) {
    accuracy <- .sfa_de_accuracy(backend, result$mlParam, runtime)
    backend$intInfo$accuracy <- accuracy
    .sfa_de_warn(accuracy)
  }
  list(backend = backend, result = result)
}

## Check DE components against the fitted mixture likelihood ----------
.sfa_lcm_finish_de <- function(backend, result, spec, runtimes) {
  for (k in which(!vapply(runtimes, is.null, logical(1)))) {
    runtime <- runtimes[[k]]
    component_make <- function(n, p) runtime$make(p, n)
    factory <- .sfa_lcm_order_factory(spec, k, component_make)
    make <- function(p, kind) {
      b <- factory(kind, p)
      b$intInfo <- b$order_spec$classes[[k]]$intInfo
      b
    }
    probe <- backend
    probe$intInfo <- spec$classes[[k]]$intInfo
    accuracy <- .sfa_de_accuracy(probe, result$mlParam, runtime, make)
    accuracy$scope <- "weighted_joint_mixture"
    spec$classes[[k]]$intInfo$accuracy <- accuracy
    .sfa_de_warn(accuracy)
  }
  list(backend = backend, result = result, spec = spec)
}
