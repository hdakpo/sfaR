################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Confidence intervals for fitted coefficients
# Models:   -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Confidence intervals for frontier models
#'
#' Extract intervals for fitted coefficients on their estimation scale.
#' These differ from the latent inefficiency bounds returned by
#' \code{\link{efficiencies}}.
#' @name confint
#' @encoding UTF-8
#'
#' @param object A fitted `sfaendocross` or `sfametacross` model.
#' @param parm Distinct coefficient names or integer positions.
#'   `NULL` selects all coefficients of the selected model, group or meta stage.
#' @param level Scalar interval probability strictly between zero and one.
#' @param source Covariance choice.
#'   Endogenous models support `"default"`, `"sandwich"`, `"conditional"` and
#'   `"bootstrap"`;
#'   metafrontiers support `"default"`, `"conditional"`, `"paper"` and
#'   `"bootstrap"`, as described in \code{\link{vcov}}.
#' @param stage Metafrontier stage: `"groups"` (default) or `"meta"`.
#'   The meta stage selects Battese or Huang coefficients;
#'   its available uncertainty depends on `source`.
#'   Amsler has no additional meta coefficient vector.
#' @param group One fitted group label for `stage="groups"`.
#'   `NULL` returns a named list of intervals for all groups.
#'   Supply a group only when selecting the group stage.
#' @param ... Unused arguments are rejected.
#'
#' @details
#' Ordinary, mixture and selection coefficients, and augmented shared-bootstrap
#' results, are documented in \code{\link{confint-frontier}}.
#' Use \code{\link{bootstrapSFA}} to collect sampling intervals for
#' coefficients, efficiencies, effects or predictions through the complete
#' estimator.
#' Saved full-pipeline bootstrap draws give percentile intervals.
#' Other choices use normal Wald intervals where covariance is available.
#' A constrained Battese envelope has no ordinary Hessian-based Wald intervals.
#' Positive distribution shapes retain their fitted log scale.
#' Exponentiate both interval endpoints to obtain natural-scale shape intervals.
#' Conditional Huang intervals exclude first-stage uncertainty.
#' Convergence and boundary diagnostics do not suppress a numerically usable
#' covariance, but their interpretation remains subject to regularity
#' assumptions.
#'
#' @return A two-column matrix, or a named list of group matrices.
#'
#' @seealso \code{\link{vcov}}, \code{\link{summary}},
#' \code{\link{sfaendocross}}, \code{\link{sfametacross}}
#'
#' @export
confint.sfaendocross <- function(
  object,
  parm = NULL,
  level = .95,
  source = "default",
  ...
) {
  .sfa_endo_unused(...)
  level <- .sfa_level(level)
  source <- match.arg(
    source,
    c("default", "sandwich", "conditional", "bootstrap")
  )
  p <- coef(object)
  at <- .sfa_coefficient_selection(parm, names(p))
  if (source == "bootstrap") {
    if (!isTRUE(object$bootstrap$valid) || !.sfa_boot_domain_valid(object)) {
      stop("Valid bootstrap intervals are unavailable.", call. = FALSE)
    }
    V <- t(apply(
      object$bootstrap$draws[, at, drop = FALSE],
      2,
      stats::quantile,
      probs = c((1 - level) / 2, (1 + level) / 2),
      names = FALSE,
      na.rm = TRUE
    ))
  } else {
    se <- .sfa_report_partial_se(vcov(object, source = source))$se[at]
    V <- cbind(
      p[at] - stats::qnorm((1 + level) / 2) * se,
      p[at] + stats::qnorm((1 + level) / 2) * se
    )
  }
  dimnames(V) <- list(names(p)[at], c("lower", "upper"))
  V
}

#' @rdname confint
#' @encoding UTF-8
#' @aliases confint.sfametacross
#' @export
confint.sfametacross <- function(
  object,
  parm = NULL,
  level = .95,
  stage = c("groups", "meta"),
  group = NULL,
  source = c("default", "conditional", "paper", "bootstrap"),
  ...
) {
  .sfa_meta_require_current(object)
  .sfa_meta_unused(...)
  stage <- match.arg(stage)
  source <- match.arg(source)
  level <- .sfa_level(level)
  if (stage == "groups" && is.null(group)) {
    return(stats::setNames(
      lapply(object$groupNames, function(g) {
        confint(object, parm, level, stage, g, source)
      }),
      object$groupNames
    ))
  }
  if (stage != "groups" && !is.null(group)) {
    stop("'group' applies only to the group stage.", call. = FALSE)
  }
  coefficients <- if (stage == "meta") {
    coef(object, "meta")
  } else {
    coef(.sfa_meta_stage(object, stage, group))
  }
  labels <- names(coefficients)
  labels <- labels[.sfa_coefficient_selection(parm, labels)]
  pipeline <- source == "bootstrap" || (stage == "meta" && source == "default")
  if (pipeline && !is.null(object$inference$covariance)) {
    key <- if (stage == "meta") {
      paste0("meta::", labels)
    } else {
      paste0("group[", group, "]::", labels)
    }
    draws <- object$inference$draws[, key, drop = FALSE]
    out <- t(vapply(
      seq_len(ncol(draws)),
      function(j) {
        stats::quantile(
          draws[, j],
          probs = c((1 - level) / 2, (1 + level) / 2),
          na.rm = TRUE,
          names = FALSE
        )
      },
      numeric(2)
    ))
    rownames(out) <- labels
    attr(out, "scope") <- "Full-pipeline percentile bootstrap"
  } else {
    V <- vcov(object, stage, group, source)
    se <- .sfa_report_se(V)$se
    names(se) <- names(coefficients)
    q <- stats::qnorm((1 - level) / 2, lower.tail = FALSE)
    out <- cbind(
      coefficients[labels] - q * se[labels],
      coefficients[labels] + q * se[labels]
    )
    attr(out, "scope") <- attr(V, "scope") %||% "Group-stage Wald"
  }
  colnames(out) <- paste0(
    format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE),
    " %"
  )
  out
}

#' @rdname confint-frontier
#' @export
confint.sfacross <- function(
  object,
  parm = NULL,
  level = .95,
  ...,
  source = c("default", "bootstrap"),
  statistic = "coefficients",
  method = "percentile",
  scale = "estimation"
) {
  source <- match.arg(source)
  if (source == "bootstrap") {
    return(confint.sfabootstrap(
      object,
      parm,
      level,
      ...,
      source = "bootstrap",
      statistic = statistic,
      method = method,
      scale = scale
    ))
  }
  if (length(list(...))) {
    stop("Unused confidence-interval arguments.", call. = FALSE)
  }
  if (statistic != "coefficients") {
    stop(
      "Run bootstrapSFA() with the requested statistic before extracting its confidence interval.",
      call. = FALSE
    )
  }
  .sfa_confint_wald(object, parm, level, scale)
}

#' @rdname confint-frontier
#' @export
confint.sfamixturecross <- function(
  object,
  parm = NULL,
  level = .95,
  ...,
  source = c("default", "bootstrap"),
  statistic = "coefficients",
  method = "percentile",
  scale = "estimation"
) {
  confint.sfacross(
    object,
    parm,
    level,
    ...,
    source = source,
    statistic = statistic,
    method = method,
    scale = scale
  )
}

#' @rdname confint-frontier
#' @export
confint.sfalcmcross <- function(
  object,
  parm = NULL,
  level = .95,
  ...,
  source = c("default", "bootstrap"),
  statistic = "coefficients",
  method = "percentile",
  scale = "estimation"
) {
  confint.sfamixturecross(
    object,
    parm,
    level,
    ...,
    source = source,
    statistic = statistic,
    method = method,
    scale = scale
  )
}

#' @rdname confint-frontier
#' @export
confint.sfaselectioncross <- function(
  object,
  parm = NULL,
  level = .95,
  ...,
  source = c("default", "bootstrap"),
  statistic = "coefficients",
  method = "percentile",
  scale = "estimation"
) {
  confint.sfacross(
    object,
    parm,
    level,
    ...,
    source = source,
    statistic = statistic,
    method = method,
    scale = scale
  )
}

#' @rdname confint-frontier
#' @export
confint.sfabootstrap <- function(
  object,
  parm = NULL,
  level = .95,
  ...,
  source = c("bootstrap", "default"),
  statistic = "coefficients",
  method = "percentile",
  scale = "estimation"
) {
  source <- match.arg(source)
  scale <- match.arg(scale, c("estimation", "natural"))
  if (source == "default") {
    original <- .sfa_boot_base(object)
    if (inherits(original, c("sfaendocross", "sfametacross"))) {
      if (scale != "estimation") {
        stop(
          "Use bootstrap natural-shape intervals or transform the original stage-specific intervals.",
          call. = FALSE
        )
      }
      return(confint(original, parm, level, ...))
    }
    return(confint.sfacross(original, parm, level, ..., scale = scale))
  }
  .sfa_level(level)
  z <- .sfa_boot_result(object, statistic)
  args <- list(...)
  if (statistic != "coefficients") {
    .sfa_boot_result(object, statistic, args)
  }
  keys <- if (statistic == "coefficients") {
    .sfa_boot_coefficient_keys(object, args)
  } else {
    stats::setNames(names(z$estimate), names(z$estimate))
  }
  good <- object$bootstrap$diagnostics$success
  shapeLabels <- .sfa_shape_labels(.sfa_boot_base(object))
  method <- match.arg(method, c("percentile", "basic", "normal"))
  make <- function(keys) {
    if (is.null(keys)) {
      return(NULL)
    }
    if (is.list(keys)) {
      return(lapply(keys, make))
    }
    if (!all(keys %in% names(z$estimate))) {
      stop("Selected statistic coordinates were not collected.", call. = FALSE)
    }
    at <- .sfa_coefficient_selection(parm, names(keys))
    keys <- keys[at]
    draws <- z$draws[good, keys, drop = FALSE]
    point <- z$estimate[keys]
    if (scale == "natural") {
      if (statistic != "coefficients") {
        stop(
          "Natural shape scale applies only to coefficient intervals.",
          call. = FALSE
        )
      }
      shape <- keys %in% shapeLabels
      draws[, shape] <- exp(draws[, shape, drop = FALSE])
      point[shape] <- exp(point[shape])
    }
    q <- t(apply(
      draws,
      2,
      stats::quantile,
      probs = c((1 - level) / 2, (1 + level) / 2),
      names = FALSE
    ))
    if (method == "basic") {
      q <- cbind(2 * point - q[, 2], 2 * point - q[, 1])
    }
    if (method == "normal") {
      se <- apply(draws, 2, stats::sd)
      crit <- stats::qnorm((1 + level) / 2)
      q <- cbind(point - crit * se, point + crit * se)
    }
    dimnames(q) <- list(names(keys), c("lower", "upper"))
    attr(q, "scope") <- object$bootstrap$scope
    attr(q, "statistic") <- statistic
    attr(q, "method") <- method
    q
  }
  make(keys)
}

#' Confidence intervals for frontier coefficients and collected statistics
#'
#' Single-frontier, mixture and sample-selection methods provide coefficient
#' Wald intervals from their fitted covariance.
#' Augmented bootstrap fits also provide pointwise intervals for collected
#' coefficients, efficiencies, effects and predictions.
#' @name confint-frontier
#' @param object A fitted frontier or an augmented \code{\link{bootstrapSFA}}
#' result.
#' @param parm Distinct coefficient/statistic names or integer positions.
#'   `NULL` selects all available coordinates.
#' @param level Confidence probability strictly between zero and one.
#' @param source `"default"` for the fitted covariance, or `"bootstrap"`.
#'   An augmented fit defaults to its bootstrap intervals.
#' @param statistic A collected bootstrap target, default `"coefficients"`.
#'   Intervals for derived statistics require those statistics to have been
#'   collected in the bootstrap.
#' @param method Bootstrap `"percentile"`, `"basic"` or symmetric `"normal"`.
#' @param scale `"estimation"` (default) or `"natural"`.
#'   Natural scale exponentiates positive shape coefficients only.
#'   Wald limits are exponentiated;
#'   bootstrap shape intervals are calculated from the exponentiated draws.
#' @param ... Additional selectors for original endogenous/metafrontier methods
#'   when source is `"default"`.
#'   Other unused arguments are rejected.
#' @details
#' Usable covariance-based intervals remain available independently of
#' convergence status;
#' the usual regularity and identification assumptions are still needed to
#' interpret them.
#' Selection covariance includes its fitted two-step correction.
#' Mixture intervals condition on the chosen structure and class identification.
#' Bootstrap intervals for conditional efficiency expectations differ from the
#' latent inefficiency quantile bounds returned by \code{\link{efficiencies}}.
#' They are pointwise, not simultaneous bands or post-model-selection intervals.
#' @return A labeled two-column matrix with lower and upper confidence limits.
#' @seealso \code{\link{confint}}, \code{\link{bootstrapSFA}},
#' \code{\link{vcov}}
NULL

# Compute coefficient intervals for a bounded frontier ----------
#' @rdname confint-frontier
#' @export
confint.sfabiecross <- function(
  object,
  parm = NULL,
  level = .95,
  scale = c("estimation", "natural"),
  ...
) {
  if (length(list(...))) {
    stop("Unused confidence interval arguments.", call. = FALSE)
  }
  .sfa_confint_wald(object, parm, level, match.arg(scale))
}
