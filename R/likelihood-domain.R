################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Likelihood domain
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Inspect the declared likelihood domain
#'
#' Assess supported zero-noise and mixture-collapse paths using the recorded
#' parameter bounds and the retained positive-weight design.
#' @param object A fitted sfaR model.
#' @details
#' Numerical convergence and a usable covariance do not establish that the
#' likelihood is bounded over the declared parameter domain.
#' This check is independent of those diagnostics and does not change estimates,
#' standard errors, integration settings or optimizer tolerances.
#'
#' Every component of a frontier mixture, including an exact-zero branch,
#' requires a declared positive noise floor for this sufficient check to pass.
#' This applies to LCM, ZISF, MISF, CNSF, GZISF and nested technology mixtures.
#' A small fitted variance or a finite local maximum does not supply that floor.
#' The unrestricted fit remains available and is labelled a finite local fit
#' with an unverified domain.
#'
#' For ordinary frontiers, the check retains the registered endpoint safeguards:
#' Gamma and Weibull shapes below one, Nakagami shape below one half,
#' and generalized-gamma or beta-exponential first shape below one need a noise
#' floor unless the declared shape bounds exclude those values.
#' Lognormal and GB2 require a noise floor under the current sufficient policy.
#' Bounded-prior fits use a noise floor because a bound on inefficiency alone
#' does not bound the height of every normalized truncated parent density.
#'
#' Bounds are those recorded by the final bounded optimizer stage.
#' Use an `optimSequence` stage with `method = "nlminb"` and parameter-length
#' `control$lower` and `control$upper` vectors to declare a box domain.
#' SOLNP and IPOPT stages also support box bounds.
#' No floor is chosen automatically.
#' Choose it on the modeled response scale and examine sensitivity.
#' A logged outcome requires a floor expressed in log-response units.
#' For a heteroscedastic noise equation, both lower and upper coefficient bounds
#' may be needed because design entries can have either sign.
#' Bounds must be supplied during fitting, not added to a saved result.
#'
#' The noise bound is evaluated over the retained positive-weight design.
#' For a normalized prior and a noise standard deviation bounded below by
#' \eqn{s_0>0}, the convolution density is at most
#' \eqn{1/(\sqrt{2\pi}s_0)}.
#' Mixture probabilities preserve that bound componentwise.
#' Zero-weight rows do not enter this assessment.
#' Extrapolation beyond the fitted design requires a separate check.
#'
#' A passing result excludes the assessed collapse paths;
#' it is not a proof of attainment, global maximization, identification,
#' regular asymptotics, integration accuracy or bootstrap coverage.
#' Selection/switching checks apply to their conditional outcome components.
#' Metafrontiers aggregate their group checks and Huang's stochastic gap stage;
#' Amsler counterfactual simulation is unchanged.
#'
#' Rankings, LR calibration and checked bootstrap inference use this same
#' assessment, recomputed from each fit rather than trusting a stored flag.
#' Bootstrap can retain exploratory draws with `control$requireDomain = FALSE`;
#' an unverified reference or accepted replication prevents valid bootstrap
#' covariance and confidence intervals.
#' @references
#' Chen, J., Tan, X. and Zhang, R. (2008).
#' Inference for normal mixtures in mean and variance.
#' Statistica Sinica, 18, 443--465.
#' \url{https://www3.stat.sinica.edu.tw/statistica/j18n2/j18n23/j18n23.html}
#' @return A list with `version`, `passed`, `status`, `scope`, `reasons`,
#' `positiveNoiseRequired`, `logVarianceLowerBound`, `components` and `notes`.
#' `status` is `"passed"` or `"unverified"`.
#' Missing metadata produce an unverified result with a reason.
#' New fits store the result as `likelihoodDomain`.
#' Calling this function recomputes it, including for compatible saved fits.
#' @seealso \code{\link{sfacrossMany}}, \code{\link{lrtestSFA}},
#'   \code{\link{bootstrapSFA}}
#' @examples
#' \dontrun{
#' likelihoodDomain(fit)
#' p <- coef(fit)
#' lower <- rep(-Inf, length(p))
#' upper <- rep(Inf, length(p))
#' # Intercept-only noise equation; inspect coefficient names first.
#' lower[match("Zv_(Intercept)", names(p))] <- log(0.05^2)
#' bounded <- update(fit, start = p, optimSequence = list(list(
#'   method = "nlminb", control = list(lower = lower, upper = upper))))
#' likelihoodDomain(bounded)
#' }
#' @export
likelihoodDomain <- function(object) {
  if (
    !inherits(
      object,
      c(
        "sfacross",
        "sfamixturecross",
        "sfalcmcross",
        "sfaselectioncross",
        "sfaendocross",
        "sfametacross"
      )
    )
  ) {
    stop("'object' must be a fitted sfaR model.", call. = FALSE)
  }
  .sfa_likelihood_domain(object)
}

# Construct a likelihood-domain assessment ----------
.sfa_domain_record <- function(
  passed,
  reasons = character(),
  required = FALSE,
  floors = numeric(),
  components = list(),
  notes = character()
) {
  list(
    version = 1L,
    passed = isTRUE(passed),
    status = if (isTRUE(passed)) "passed" else "unverified",
    scope = "Supported collapse paths on the positive-weight fitted design",
    reasons = unique(reasons),
    positiveNoiseRequired = required,
    logVarianceLowerBound = floors,
    components = components,
    notes = unique(c(
      notes,
      "A domain check does not establish a global optimum or identification."
    ))
  )
}

# Combine stochastic stages without conflating their likelihoods ----------
.sfa_domain_combine <- function(components) {
  passed <- length(components) > 0L &&
    all(vapply(components, function(x) isTRUE(x$passed), logical(1)))
  if (!length(components)) {
    return(.sfa_domain_record(
      FALSE,
      "No supported stochastic components were recorded."
    ))
  }
  reasons <- unlist(
    Map(
      function(x, n) {
        if (length(x$reasons)) paste0(n, ": ", x$reasons) else character()
      },
      components,
      names(components)
    ),
    use.names = FALSE
  )
  .sfa_domain_record(
    passed,
    reasons,
    any(vapply(
      components,
      function(x) isTRUE(x$positiveNoiseRequired),
      logical(1)
    )),
    components = components
  )
}

# Check one component over its declared coefficient box ----------
.sfa_domain_component <- function(
  object,
  family,
  V,
  noise,
  shape,
  weights,
  force = FALSE
) {
  p <- object$mlParam
  lo <- object$convergenceDiagnostics$lower
  hi <- object$convergenceDiagnostics$upper
  n <- length(p)
  valid <- is.numeric(p) &&
    n > 0L &&
    all(is.finite(p)) &&
    is.numeric(lo) &&
    is.numeric(hi) &&
    length(lo) == n &&
    length(hi) == n &&
    !anyNA(c(lo, hi)) &&
    all(lo <= hi) &&
    !any(lo == Inf | hi == -Inf)
  if (!valid) {
    return(.sfa_domain_record(
      FALSE,
      "Recorded parameter bounds are missing or invalid.",
      force
    ))
  }
  tolerance <- sqrt(.Machine$double.eps) * pmax(1, abs(p))
  if (any(p < lo - tolerance | p > hi + tolerance)) {
    return(.sfa_domain_record(
      FALSE,
      "The fitted parameters are outside the recorded domain.",
      force
    ))
  }
  if (
    !is.matrix(V) ||
      !is.numeric(V) ||
      length(noise) != ncol(V) ||
      anyNA(noise) ||
      any(noise < 1L | noise > n) ||
      !is.numeric(weights) ||
      length(weights) != nrow(V) ||
      any(!is.finite(weights)) ||
      any(weights < 0) ||
      !any(weights > 0)
  ) {
    return(.sfa_domain_record(
      FALSE,
      "The noise design, parameter map or fitted weights are unavailable.",
      force
    ))
  }
  V <- V[weights > 0, , drop = FALSE]
  if (any(!is.finite(V))) {
    return(.sfa_domain_record(
      FALSE,
      "The positive-weight noise design is not finite.",
      force
    ))
  }
  guarded <- force || family %in% c("lognormal", "gb2")
  shapeName <- switch(
    family,
    gamma = "log_P",
    weibull = "log_k",
    nakagami = "log_mu",
    gengamma = "log_d",
    betaexpo = "log_a",
    NULL
  )
  if (!force && !is.null(shapeName)) {
    at <- shape[[shapeName]]
    if (is.null(at) || length(at) != 1L || is.na(at) || at < 1L || at > n) {
      return(.sfa_domain_record(
        FALSE,
        "The shape parameter map is unavailable."
      ))
    }
    kernel <- switch(
      family,
      gamma = object$control$log_P_bounds %||%
        object$refitSpec$args$control$log_P_bounds %||%
        c(-20, 20),
      nakagami = object$control$log_mu_bounds %||%
        object$refitSpec$args$control$log_mu_bounds %||%
        c(-20, 20),
      weibull = log(c(.05, 50)),
      c(-20, 20)
    )
    threshold <- if (family == "nakagami") log(.5) else 0
    guarded <- max(lo[at], kernel[1L]) < threshold
  }
  if (!guarded) {
    return(.sfa_domain_record(TRUE))
  }
  floors <- rep(0, nrow(V))
  for (j in seq_len(ncol(V))) {
    term <- rep(0, nrow(V))
    positive <- V[, j] > 0
    negative <- V[, j] < 0
    term[positive] <- V[positive, j] * lo[noise[j]]
    term[negative] <- V[negative, j] * hi[noise[j]]
    floors <- floors + term
  }
  passed <- all(is.finite(floors)) &&
    all(is.finite(exp(-floors / 2))) &&
    all(exp(floors / 2) > 0)
  reasons <- if (passed) {
    character()
  } else {
    paste0(
      "The declared ",
      family,
      " domain does not exclude zero-noise ",
      "likelihood singularities. Declare a positive noise-variance floor ",
      "with an appropriate bounded optimizer before calibrated inference or ranking."
    )
  }
  .sfa_domain_record(passed, reasons, TRUE, floors)
}

# Assess saved models without trusting cached domain flags ----------
.sfa_likelihood_domain <- function(object) {
  tryCatch(
    {
      if (inherits(object, "sfametacross")) {
        parts <- lapply(object$groups, .sfa_likelihood_domain)
        names(parts) <- paste0("Group ", names(object$groups))
        if (identical(object$approach, "huang")) {
          parts$Huang <- .sfa_likelihood_domain(object$meta$fit)
        }
        return(.sfa_domain_combine(parts))
      }
      if (inherits(object, "sfaswitchingcross")) {
        parts <- lapply(object$componentFits, .sfa_likelihood_domain)
        names(parts) <- paste0("Regime ", seq_along(parts))
        return(.sfa_domain_combine(parts))
      }
      if (inherits(object, c("sfamixturecross", "sfalcmcross"))) {
        parts <- lapply(object$classes, function(component) {
          ix <- .sfa_lcm_indices(component)
          shapes <- stats::setNames(
            component$index[ix$shape],
            component$spec$shape
          )
          .sfa_domain_component(
            object,
            component$spec$name,
            component$matrices$vHvar,
            component$index[ix$noise],
            shapes,
            object$dataTable$weights,
            force = TRUE
          )
        })
        names(parts) <- paste0("Component ", seq_along(parts))
        result <- .sfa_domain_combine(parts)
        result$notes <- c(
          result$notes,
          "An unrestricted mixture is a finite local fit, not a certified global MLE."
        )
        return(result)
      }
      if (inherits(object, "sfabiecross")) {
        ix <- object$index
        return(.sfa_domain_component(
          object,
          object$udist,
          object$matrices$vHvar,
          ix$phi,
          stats::setNames(ix$shape, object$parentSpec$shape),
          object$fitWeights,
          force = TRUE
        ))
      }
      if (inherits(object, "sfaendocross")) {
        ix <- object$index
        if (
          identical(object$estimator, "two_step") &&
            length(ix$theta) > 0L &&
            length(object$convergenceDiagnostics$lower) == length(ix$theta) &&
            length(object$convergenceDiagnostics$upper) == length(ix$theta)
        ) {
          lower <- rep(-Inf, length(object$mlParam))
          upper <- rep(Inf, length(object$mlParam))
          lower[ix$theta] <- object$convergenceDiagnostics$lower
          upper[ix$theta] <- object$convergenceDiagnostics$upper
          object$convergenceDiagnostics$lower <- lower
          object$convergenceDiagnostics$upper <- upper
        }
        return(.sfa_domain_component(
          object,
          object$udist,
          object$matrices$W,
          ix$phi,
          stats::setNames(ix$shape, object$spec$shape),
          object$fitWeights
        ))
      }
      if (inherits(object, "sfaselectioncross")) {
        ix <- object$index
        return(.sfa_domain_component(
          object,
          object$udist,
          object$matrices$vHvar,
          ix$noise,
          stats::setNames(ix$shape, object$spec$shape),
          object$fitWeights
        ))
      }
      if (inherits(object, "sfacross")) {
        z <- .sfa_nest_parts(object)
        return(.sfa_domain_component(
          object,
          object$udist,
          z$m$vHvar,
          z$noise,
          stats::setNames(z$shape, .sfacross_family(object$udist)$shape),
          object$dataTable$weights
        ))
      }
      .sfa_domain_record(
        FALSE,
        "This stochastic stage has no supported domain map."
      )
    },
    error = function(e) {
      .sfa_domain_record(
        FALSE,
        paste0(
          "Likelihood-domain details are unavailable: ",
          conditionMessage(e)
        )
      )
    }
  )
}

# Separate numerical convergence from likelihood-domain readiness ----------
.sfa_fit_readiness <- function(object) {
  domain <- .sfa_likelihood_domain(object)
  checked <- .sfa_boot_checked(object)
  list(
    passed = checked && isTRUE(domain$passed),
    checked = checked,
    domain = domain,
    reasons = unique(c(
      domain$reasons,
      if (!checked) {
        "Checked convergence or final numerical accuracy was not established."
      }
    ))
  )
}

# Preserve the declared estimator domain across bootstrap refits ----------
.sfa_domain_same_constraints <- function(reference, fit) {
  if (inherits(reference, "sfametacross")) {
    if (!identical(names(reference$groups), names(fit$groups))) {
      return(FALSE)
    }
    same <- all(mapply(
      .sfa_domain_same_constraints,
      reference$groups,
      fit$groups
    ))
    if (reference$approach == "huang") {
      same <- same &&
        .sfa_domain_same_constraints(reference$meta$fit, fit$meta$fit)
    }
    return(same)
  }
  if (inherits(reference, "sfaswitchingcross")) {
    return(
      length(reference$componentFits) == length(fit$componentFits) &&
        all(mapply(
          .sfa_domain_same_constraints,
          reference$componentFits,
          fit$componentFits
        ))
    )
  }
  a <- reference$convergenceDiagnostics
  b <- fit$convergenceDiagnostics
  if (
    !identical(as.numeric(a$lower), as.numeric(b$lower)) ||
      !identical(as.numeric(a$upper), as.numeric(b$upper))
  ) {
    return(FALSE)
  }
  all(vapply(
    c("log_P_bounds", "log_mu_bounds"),
    function(name) {
      old <- reference$control[[name]] %||%
        reference$refitSpec$args$control[[name]]
      new <- fit$control[[name]] %||% fit$refitSpec$args$control[[name]]
      identical(as.numeric(old), as.numeric(new))
    },
    logical(1)
  ))
}

# Save compact domain evidence for bootstrap replications ----------
.sfa_domain_compact <- function(record) {
  floors <- record$logVarianceLowerBound
  record$checkedObservations <- length(floors)
  record$minimumLogVarianceLowerBound <- if (length(floors)) {
    min(floors)
  } else {
    NA_real_
  }
  record$logVarianceLowerBound <- numeric()
  record$components <- lapply(record$components, .sfa_domain_compact)
  record
}
