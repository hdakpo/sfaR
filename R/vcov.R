################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Variance - Covariance Matrix of estimates
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Latent Class Stochastic Frontier Analysis
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrap Inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Extract the frontier covariance matrix
#'
#' @param object A fitted stochastic frontier or its summary.
#'   For `sfaendocross` and `sfametacross`, supply the fitted object rather
#'   than its compact summary list.
#' @param block Coefficient block for an endogenous-frontier model: `"all"`,
#'   `"frontier"`, `"scale"`, `"noise"`, `"location"`, `"shape"`,
#'   `"correction"`, `"reduced"`, or `"covariance"`.
#'   In the scaling model, the location block includes \eqn{\tau} and the scale
#'   block includes \eqn{c_u}.
#'   Shape entries are unconstrained log shapes;
#'   exponentiate them to obtain the natural-scale shape parameters.
#'   The `"covariance"` block contains the free log-Cholesky parameters used to
#'   construct the reduced-form covariance matrix, rather than the matrix
#'   entries themselves.
#' @param extraPar Include derived scale combinations, default `FALSE`.
#' @param source Covariance source for an endogenous-frontier fit: `"default"`,
#'   `"sandwich"`, `"conditional"` or `"bootstrap"`.
#'   The default uses joint information for joint ML and the full stacked-score
#'   sandwich for two-step estimation.
#'   Conditional information holds the reduced-form estimates fixed, so
#'   covariance entries for those nuisance parameters are unavailable.
#'   Metafrontier choices also include `"paper"`;
#'   see Details.
#'   For augmented bootstrap fits, `"bootstrap"` returns the collected
#'   coefficient covariance and `"default"` uses the original fitted method.
#' @param stage Metafrontier covariance stage: `"groups"` (default), `"meta"`,
#'   or `"all"`.
#'   `"all"` returns separate group and meta results, not a joint covariance.
#'   Only Huang has a conditional meta-stage Hessian;
#'   a deterministic Battese envelope requires pipeline bootstrap uncertainty.
#'   Amsler has no additional meta coefficient vector.
#' @param group One fitted group label for `stage="groups"`.
#'   `NULL` returns a named list of group matrices.
#'   Supply a group only when selecting the group stage.
#' @param ... Additional arguments reserved for method extensions.
#'
#' @name vcov
#' @encoding UTF-8
#'
#' @details
#' For metafrontiers, default group covariance is the fitted group covariance.
#' Default meta covariance uses a valid saved full-pipeline bootstrap when
#' available and is explicitly unavailable otherwise.
#' `source="conditional"` selects Huang's conditional second-stage information;
#' `source="paper"` selects its observed-curvature row-score sandwich.
#' Neither includes first-stage uncertainty.
#' A Battese envelope has no ordinary Hessian covariance.
#' `stage="all"` returns separate group and meta covariance results, not a
#' joint block covariance;
#' use saved full-pipeline draws for cross-stage dependence.
#' For two-step endogenous fits, use `vcov(fit)` for the full stacked sandwich.
#' Its sensitivity inverse is generally nonsymmetric;
#' an explicit score sandwich must transpose its right factor.
#' The direct `sandwich::sandwich()` shortcut assumes symmetric bread and is
#' therefore not a substitute for this two-step calculation.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested latent-class fits share the
#' `sfamixturecross` base class.
#' The shared methods use this base class;
#' `sfalcmcross` methods forward to them for compatibility.
#' A coefficient shared by several components appears only once in the fitted
#' parameter vector.
#'
#' The matrix is on the fitted parameter scale, with labels matching
#' `coef(object)`.
#' In particular, shape parameters have log-scale covariance.
#' `extraPar = TRUE` augments the matrix using the joint delta method,
#' including cross-covariances, for the scale combinations defined by
#' \code{\link{coef}}.
#' The Jacobian differentiates observation averages and supports heterogeneous
#' equations and truncated-normal scaling.
#' Regressors are held fixed.
#' An indefinite covariance remains available for diagnosis, with the relevant
#' warnings.
#'
#' @return A named square numeric matrix, or a named list for metafrontier
#' group/all-stage collections.
#' With extra parameters its rows match `coef(fit, extraPar = TRUE)`.
#' For summaries, `extraPar` still describes the underlying fitted vector,
#' rather than the printed coefficient table.
# @author K Hervé Dakpo
#' @seealso \code{\link{bootstrapSFA}}, \code{\link{sfabootstrap-methods}},
#' \code{\link{coef}}, \code{\link{summary}}
#'
#' @keywords methods vcov
#' @examples
#'
#' # Using data on Spanish dairy farms
#' ## Cobb Douglas (production function) half normal distribution
#' cb_s_h <- sfacross(formula = YIT ~ X1 + X2 + X3 + X4, udist = 'hnormal',
#' data = dairyspain, S = 1, method = 'bfgs')
#' vcov(cb_s_h)
#' vcov(cb_s_h, extraPar = TRUE)
#'
#' ## Other variance-covariance matrices can be obtained using the sandwich
#' ## package
#'
#' ## Robust variance-covariance matrix
#'
#' requireNamespace('sandwich', quietly = TRUE)
#'
#' sandwich::vcovCL(cb_s_h)
#'
#' ## Coefficients and standard errors can be obtained using lmtest package
#'
#' requireNamespace('lmtest', quietly = TRUE)
#'
#' lmtest::coeftest(cb_s_h, vcov. = sandwich::vcovCL)
#'
#' ## Clustered standard errors
#'
#' lmtest::coeftest(cb_s_h, vcov. = sandwich::vcovCL, cluster = ~ FARM)
#'
#' ## Doubly clustered standard errors
#'
#' lmtest::coeftest(cb_s_h, vcov. = sandwich::vcovCL, cluster = ~ FARM + YEAR)
#'
#' ## BHHH standard errors
#'
#' lmtest::coeftest(cb_s_h, vcov. = sandwich::vcovOPG)
#'
#' ## Adjusted BHHH standard errors
#'
#' lmtest::coeftest(cb_s_h, vcov. = sandwich::vcovOPG, adjust = TRUE)
#'
#' # Using data on eighty-two countries production (GDP)
#' ## LCM Cobb Douglas (production function) half normal distribution
#' cb_2c_h <- sfalcmcross(formula = ly ~ lk + ll + yr, udist = 'hnormal',
#' data = worldprod, uhet = ~ initStat, S = 1)
#' vcov(cb_2c_h)
#'
#' @aliases vcov.sfacross
#' @export
# variance covariance matrix for sfacross ----------
vcov.sfacross <- function(object, extraPar = FALSE, ...) {
  .sfa_logical(extraPar, "extraPar")
  p <- .sfa_report_coef(object)
  V <- .sfa_report_cov(object, names(p))
  if (extraPar) {
    extra <- .sfa_report_extra(object)
    cross <- extra$jacobian %*% V
    V <- rbind(cbind(V, t(cross)), cbind(cross, cross %*% t(extra$jacobian)))
    dimnames(V) <- rep(list(c(names(p), names(extra$value))), 2L)
  }
  V
}

# variance covariance matrix for sfalcmcross ----------
#' @rdname vcov
#' @encoding UTF-8
#' @aliases vcov.sfalcmcross
#' @export
vcov.sfalcmcross <- function(object, extraPar = FALSE, ...) {
  vcov.sfamixturecross(object = object, extraPar = extraPar, ...)
}

# Shared mixture method ----------
#' @rdname vcov
#' @export
vcov.sfamixturecross <- function(object, extraPar = FALSE, ...) {
  vcov.sfacross(object = object, extraPar = extraPar, ...)
}

# vcov matrix for sfaselectioncross ----------
#' @rdname vcov
#' @encoding UTF-8
#' @aliases vcov.sfaselectioncross
#' @export
vcov.sfaselectioncross <- function(object, extraPar = FALSE, ...) {
  vcov.sfacross(object = object, extraPar = extraPar, ...)
}

# vcov matrix for sfaendocross ----------
#' @rdname vcov
#' @encoding UTF-8
#' @aliases vcov.sfaendocross
#' @export
vcov.sfaendocross <- function(
  object,
  block = "all",
  source = c("default", "sandwich", "conditional", "bootstrap"),
  ...
) {
  .sfa_endo_unused(...)
  .sfa_endo_require(object)
  source <- match.arg(source)
  p <- object$mlParam
  ix <- object$index
  V <- matrix(
    NA_real_,
    length(p),
    length(p),
    dimnames = list(names(p), names(p))
  )
  scope <- if (object$estimator == "joint") {
    "Full joint information"
  } else {
    "Full two-step stacked-score sandwich"
  }
  if (source == "bootstrap") {
    if (!isTRUE(object$bootstrap$valid) || !.sfa_boot_domain_valid(object)) {
      stop(
        "A valid full-pipeline bootstrap covariance is unavailable.",
        call. = FALSE
      )
    }
    V <- object$bootstrap$covariance
    scope <- "Full-pipeline pairs bootstrap"
  } else {
    if (source == "conditional") {
      V[ix$theta, ix$theta] <- object$conditionalCovariance
      scope <- "Conditional frontier information; reduced-form estimates held fixed"
    } else if (source == "sandwich" && object$estimator == "joint") {
      B <- object$covariance
      V <- B %*% crossprod(object$jointScores) %*% t(B)
      scope <- "Full joint-score sandwich"
    } else {
      V <- object$covariance
    }
  }
  k <- .sfa_endo_block(object, block)
  V <- V[k, k, drop = FALSE]
  attr(V, "scope") <- scope
  V
}

# vcov matrix for sfametacross ----------
#' @rdname vcov
#' @encoding UTF-8
#' @aliases vcov.sfametacross
#' @export
vcov.sfametacross <- function(
  object,
  stage = c("groups", "meta", "all"),
  group = NULL,
  source = c("default", "conditional", "paper", "bootstrap"),
  ...
) {
  .sfa_meta_require_current(object)
  .sfa_meta_unused(...)
  stage <- match.arg(stage)
  if (stage != "groups" && !is.null(group)) {
    stop("'group' applies only to the group stage.", call. = FALSE)
  }
  source <- match.arg(source)
  if (stage == "all") {
    return(list(
      groups = vcov(object, "groups", source = source),
      meta = if (object$approach == "amsler") {
        NULL
      } else {
        vcov(object, "meta", source = source)
      }
    ))
  }
  if (stage == "groups") {
    if (source == "paper") {
      stop(
        "The paper sandwich applies only to Huang's meta stage.",
        call. = FALSE
      )
    }
    if (is.null(group)) {
      return(stats::setNames(
        lapply(object$groupNames, function(g) {
          vcov(object, "groups", g, source)
        }),
        object$groupNames
      ))
    }
    fit <- .sfa_meta_stage(object, stage, group)
    if (source != "bootstrap") {
      return(stats::vcov(fit))
    }
    key <- paste0("group[", group, "]::", names(coef(fit)))
  } else {
    p <- coef(object, "meta")
    if (source %in% c("conditional", "paper")) {
      if (object$approach != "huang") {
        stop(
          "A constrained envelope has no conditional Hessian covariance.",
          call. = FALSE
        )
      }
      V <- if (source == "paper") {
        object$meta$paperSandwich
      } else {
        stats::vcov(object$meta$fit)
      }
      attr(
        V,
        "scope"
      ) <- "Conditional generated-response stage; excludes first-stage uncertainty"
      return(V)
    }
    key <- paste0("meta::", names(p))
    if (source == "default" && is.null(object$inference$covariance)) {
      V <- matrix(
        NA_real_,
        length(p),
        length(p),
        dimnames = list(names(p), names(p))
      )
      attr(
        V,
        "scope"
      ) <- "Unavailable: full-pipeline parameter uncertainty was not requested"
      return(V)
    }
  }
  V <- object$inference$covariance
  if (is.null(V) || !all(key %in% rownames(V))) {
    stop("Bootstrap covariance is unavailable.", call. = FALSE)
  }
  V <- V[key, key, drop = FALSE]
  labels <- if (stage == "meta") names(p) else names(coef(fit))
  dimnames(V) <- list(labels, labels)
  attr(V, "scope") <- "Full-pipeline within-group pairs bootstrap"
  V
}

# vcov matrix for sfabootstrap ----------
#' @rdname sfabootstrap-methods
#' @export
vcov.sfabootstrap <- function(object, ..., source = c("bootstrap", "default")) {
  source <- match.arg(source)
  if (source == "default") {
    return(vcov(.sfa_boot_base(object), ...))
  }
  .sfa_boot_result(object, "coefficients")
  V <- object$bootstrap$covariance
  keys <- .sfa_boot_coefficient_keys(object, list(...))
  take <- function(k) {
    if (is.null(k)) {
      return(NULL)
    }
    if (is.list(k)) {
      return(lapply(k, take))
    }
    if (!all(k %in% rownames(V))) {
      stop("Selected coordinates were not collected.", call. = FALSE)
    }
    z <- V[k, k, drop = FALSE]
    dimnames(z) <- list(names(k), names(k))
    z
  }
  take(keys)
}

# vcov matrix for sfabiecross ----------
#' @rdname vcov
#' @section Bounded inefficiency:
#' Bounded fits return the full joint covariance of parent and bound
#' coefficients.
#' Their `extraPar` scale combinations are not defined.
#' @export
vcov.sfabiecross <- function(object, extraPar = FALSE, ...) {
  .sfa_logical(extraPar, "extraPar")
  if (extraPar) {
    stop(
      "Extra unbounded-family scale summaries do not apply to bounded moments.",
      call. = FALSE
    )
  }
  object$invHessian
}
