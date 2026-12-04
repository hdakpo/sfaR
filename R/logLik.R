################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Log-likelihood extraction
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Extract fitted log-likelihood contributions
#'
#' @param object A fitted stochastic frontier or its summary.
#'   For `sfaendocross` and `sfametacross`, supply the fitted object rather
#'   than its compact summary list.
#' @param individual Return observation contributions when `TRUE`.
#' @param component Likelihood component for endogenous models: `"joint"`,
#'   `"conditional"`, or  `"reduced"`.
#' @param evaluated Explicitly permit extraction of a two-step evaluated
#'   criterion.
#'   It is numeric, not a maximized `logLik` object.
#'   Component criteria are also labeled numeric values.
#'   Only joint ML supports information criteria.
#' @param stage Metafrontier likelihood stage: `"groups"` (default) or `"meta"`.
#'   Only Huang has a fitted generated-response meta criterion.
#' @param group One fitted group label for `stage="groups"`.
#'   `NULL` returns the sum over independent observed groups, or their aligned
#'   observation contributions when `individual=TRUE`.
#'   Supply a group only when selecting the group stage.
#' @param ... Additional arguments reserved for method extensions.
#'
#' @name logLik
#' @encoding UTF-8
#'
#' @details
#' Metafrontier extraction defaults to the sum of independent observed-group
#' likelihoods, counting group parameters once.
#' Huang's `stage="meta"` returns its generated-response conditional criterion.
#' Do not add it to group likelihoods as an ordinary joint observed-data
#' likelihood.
#' Battese and Amsler have no extra meta likelihood to extract.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested latent-class fits share the
#' `sfamixturecross` base class.
#' The shared methods use this base class;
#' `sfalcmcross` methods forward to them for compatibility.
#' A coefficient shared by several components appears only once in the fitted
#' parameter vector.
#'
#' The criterion includes the fitted observation weights and uses the recorded
#' finite numerical approximation.
#' Contributions retain input row order, including zero-weight rows.
#' Selection-model contributions retain `NA` for nonselected rows.
#' Sum them with `na.rm = TRUE` for that model.
#' Selection log likelihoods are second-stage criteria;
#' their parameter count excludes first-stage probit parameters and is not a
#' joint selection likelihood.
#'
#' @return By default, a `logLik` scalar with `df=nParm` and
#' `nobs=nobs(object)`.
#' For compatibility, `individual = TRUE` returns a list with `logLik`, `Nobs`
#' (the likelihood observation count), and `df`;
#' it does not return a bare numeric vector.
#' Numerical comparisons require comparable samples, weights, responses, and
#' integration accuracy.
#'
# @author K Hervé Dakpo
#'
#' @keywords methods likelihood
#' @examples
#'
#' \dontrun{
#' # Using data on fossil fuel fired steam electric power generation plants in
#' # the U.S.
#' ## Translog SFA (cost function) truncated normal with scaling property
#' tl_u_ts <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu, uhet = ~ regu, data = utility, S = -1,
#' scaling = TRUE, method = 'mla')
#' logLik(tl_u_ts)
#'
#' # Using data on eighty-two countries production (GDP)
#' ## LCM Cobb Douglas (production function) half normal distribution
#' cb_2c_h <- sfalcmcross(formula = ly ~ lk + ll + yr, udist = 'hnormal',
#' data = worldprod, S = 1)
#' logLik(cb_2c_h, individual = TRUE)
#' }
#'
#' @aliases logLik.sfacross
#' @export
#' @export logLik
# log likelihood extraction for sfacross ----------
logLik.sfacross <- function(object, individual = FALSE, ...) {
  .sfa_logical(individual, "individual")
  n <- nobs.sfacross(object)
  if (individual) {
    return(list(
      logLik = object$dataTable$logL_OBS,
      Nobs = n,
      df = object$nParm
    ))
  }
  structure(
    as.numeric(object$mlLoglik),
    df = object$nParm,
    nobs = n,
    class = "logLik"
  )
}

# log likelihood (LL) extraction for sfalcmcross ----------
#' @rdname logLik
#' @encoding UTF-8
#' @aliases logLik.sfalcmcross
#' @export
logLik.sfalcmcross <- function(object, individual = FALSE, ...) {
  logLik.sfamixturecross(object = object, individual = individual, ...)
}

# Shared mixture method ----------
#' @rdname logLik
#' @export
logLik.sfamixturecross <- function(object, individual = FALSE, ...) {
  logLik.sfacross(object = object, individual = individual, ...)
}

# LL extraction for sfaselectioncross ----------
#' @rdname logLik
#' @encoding UTF-8
#' @aliases logLik.sfaselectioncross
#' @export
logLik.sfaselectioncross <- function(object, individual = FALSE, ...) {
  logLik.sfacross(object = object, individual = individual, ...)
}

# LL extraction for sfaendocross ----------
#' @rdname logLik
#' @encoding UTF-8
#' @aliases logLik.sfaendocross
#' @export
logLik.sfaendocross <- function(
  object,
  individual = FALSE,
  component = c("joint", "conditional", "reduced"),
  evaluated = FALSE,
  ...
) {
  .sfa_endo_unused(...)
  .sfa_endo_require(object)
  component <- match.arg(component)
  .sfa_logical(individual, "individual")
  .sfa_logical(evaluated, "evaluated")
  if (object$estimator == "two_step" && !evaluated) {
    stop(
      paste0(
        "Two-step estimates do not maximize the joint likelihood; ",
        "request evaluated=TRUE for the labeled criterion."
      ),
      call. = FALSE
    )
  }
  v <- switch(
    component,
    joint = object$logLJoint,
    conditional = object$logLConditional,
    reduced = object$logLReduced
  )
  if (individual) {
    return(list(
      logLik = stats::setNames(v, rownames(object$modelData)),
      Nobs = nobs(object),
      df = if (component == "joint") object$nParm else NA_integer_,
      component = component,
      estimator = object$estimator
    ))
  }
  if (component == "joint" && object$estimator == "joint") {
    return(structure(
      sum(v),
      class = "logLik",
      df = object$nParm,
      nobs = nobs(object)
    ))
  }
  structure(
    sum(v),
    scope = paste(
      "Evaluated",
      component,
      "criterion at",
      object$estimator,
      "estimates"
    )
  )
}

# LL extraction for sfametacross ----------
#' @rdname logLik
#' @encoding UTF-8
#' @aliases logLik.sfametacross
#' @export
logLik.sfametacross <- function(
  object,
  individual = FALSE,
  stage = c("groups", "meta"),
  group = NULL,
  ...
) {
  .sfa_meta_require_current(object)
  .sfa_meta_unused(...)
  .sfa_logical(individual, "individual")
  stage <- match.arg(stage)
  if (stage == "meta" || !is.null(group)) {
    out <- stats::logLik(
      .sfa_meta_stage(object, stage, group),
      individual = individual
    )
    attr(out, "stage") <- if (stage == "meta") {
      "Huang generated-response QML criterion"
    } else {
      paste("group", group)
    }
    return(out)
  }
  value <- numeric(nrow(object$modelData))
  df <- 0L
  for (g in object$groupNames) {
    at <- which(as.character(object$modelData[[object$groupName]]) == g)
    ll <- stats::logLik(object$groups[[g]], individual = TRUE)
    value[at] <- ll$logLik
    df <- df + ll$df
  }
  if (individual) {
    return(list(
      logLik = stats::setNames(value, rownames(object$modelData)),
      Nobs = nobs(object),
      df = df,
      stage = "Sum of independent group likelihoods"
    ))
  }
  structure(
    sum(value),
    df = df,
    nobs = nobs(object),
    class = "logLik",
    stage = "Sum of independent group likelihoods"
  )
}
