################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Extract information to be used by texreg R package
# Models:   -Cross Sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample Selection Correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Export frontier estimates to texreg
#'
#' @name extract
#' @encoding UTF-8
#'
#' @param model A fitted `sfacross`, `sfamixturecross`, `sfaselectioncross`,
#'   `sfaendocross`, or `sfametacross` object, or an associated mixture summary.
#' @param stage Metafrontier tables: `"all"` (default), `"groups"`, or `"meta"`.
#'   The meta table contains Battese's deterministic envelope coefficients or
#'   Huang's fitted gap coefficients;
#'   Amsler adds no meta table.
#' @param group One fitted group label for `stage="groups"`.
#'   `NULL` returns all group tables.
#'   Supply a group only when selecting the group stage.
#' @param block Endogenous coefficient block, default `"frontier"`.
#'   Choices follow \code{\link{coef}}.
#' @param source Covariance source for endogenous or metafrontier tables,
#'   default `"default"`.
#'   Choices and first-stage uncertainty conventions follow \code{\link{vcov}}.
#' @param ... Additional arguments reserved for method extensions.
#'
#' @details
#' Endogenous extraction reports the selected coefficient block.
#' Metafrontier extraction returns a named list of group/meta `texreg` tables,
#' or a single table for a selected group or the meta stage.
#' Amsler adds no meta coefficient table.
#' A Battese table has no ordinary coefficient Wald tests.
#' The same covariance and boundary qualifications apply to exported tables as
#' to the fitted model.
#'
#' Finite frontier mixtures share the `sfamixturecross` base class.
#' The fitted-object S4 registrations follow the same hierarchy for texreg
#' extraction.
#' Mixture summaries have a separate summary-class branch with a common
#' extractor.
#' LCM and its ZISF, MISF, CNSF and GZISF descendants retain their
#' model-specific classes and count each estimated coefficient once.
#'
#' Uses the fitted-scale coefficient labels and the same Wald inference and
#' observation count as the summary and covariance methods.
#' Positive shapes retain log-scale labels.
#' Invalid covariance matrices give unavailable standard errors and p-values.
#' Usable covariance-based standard errors and Wald p-values are reported
#' independently of convergence status, active bounds, and final integration
#' checks, consistently with `summary()`.
#' Consult the fitted diagnostics when interpreting them.
#' Conditional intervals for latent inefficiency are not coefficient confidence
#' intervals and are not exported as such.
#' Goodness-of-fit fields include AIC, BIC, the fitted log criterion, and
#' positive-weight likelihood observations.
#'
#' @return A `texreg` object usable by `texreg::screenreg()` and related
#' methods, or a named list of such objects for metafrontier group/all-stage
#' collections.
#'
# @author K Hervé Dakpo
#' @keywords methods extract
#' @examples
#'
#' hlf <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'hnormal', uhet = ~ regu, data = utility, S = -1, method = 'bfgs')
#'
#' trnorm <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu, data = utility, S = -1, method = 'bfgs')
#'
#' tscal <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu, uhet = ~ regu, data = utility,
#' S = -1, method = 'bfgs', scaling = TRUE)
#'
#' expo <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'exponential', uhet = ~ regu, data = utility, S = -1, method =
#' 'bfgs')
#'
#' texreg::screenreg(list(hlf, trnorm, tscal, expo))
#'
#' @aliases extract.sfacross
#' @export
# results extraction for texreg ----------
extract.sfacross <- function(model, ...) {
  p <- .sfa_report_coef(model)
  covariance_only <- inherits(model, c("sfamixturecross", "sfabiecross")) ||
    class(model)[1L] %in%
      c(
        "sfacross",
        "sfalcmcross",
        "sfaselectioncross",
        "sfaswitchingcross",
        "summary.sfacross",
        "summary.sfalcmcross",
        "summary.sfaselectioncross"
      )
  se <- .sfa_report_se(
    .sfa_report_cov(model, names(p)),
    information_valid = if (
      !covariance_only && identical(model$lcmVersion, 2L)
    ) {
      model$lcmDiagnostics$information_valid
    } else {
      TRUE
    }
  )$se
  diagnostics <- model$convergenceDiagnostics %||%
    model$mleObj$convergenceDiagnostics
  if (
    !covariance_only &&
      ((!is.null(diagnostics) && !isTRUE(diagnostics$inference_ready)) ||
        .sfa_order_inference_failed(model))
  ) {
    se[] <- NA_real_
  }
  texreg::createTexreg(
    coef.names = names(p),
    coef = unname(p),
    se = unname(se),
    pvalues = unname(
      2 *
        stats::pnorm(-abs(p / se))
    ),
    gof.names = c("AIC", "BIC", "log-likelihood", "Num. obs."),
    gof = c(
      ic.sfacross(model, "AIC"),
      ic.sfacross(model, "BIC"),
      model$mlLoglik,
      nobs.sfacross(model)
    ),
    gof.decimal = c(TRUE, TRUE, TRUE, FALSE),
    model.name = .sfa_report_description(model)
  )
}

#' @rdname extract
#' @encoding UTF-8
#' @aliases extract.sfalcmcross
#' @export
extract.sfalcmcross <- function(model, ...) extract.sfamixturecross(model, ...)

#' @rdname extract
#' @aliases extract.sfamixturecross
#' @export
extract.sfamixturecross <- function(model, ...) extract.sfacross(model, ...)

#' @rdname extract
#' @encoding UTF-8
#' @aliases extract.sfaselectioncross
#' @export
extract.sfaselectioncross <- function(model, ...) extract.sfacross(model, ...)

#' @rdname extract
#' @encoding UTF-8
#' @aliases extract.sfaendocross
#' @export
extract.sfaendocross <- function(
  model,
  block = "frontier",
  source = "default",
  ...
) {
  .sfa_endo_unused(...)
  p <- coef(model, block)
  if (!length(p)) {
    stop("The selected block contains no coefficients.", call. = FALSE)
  }
  V <- vcov(model, block, source)
  se <- .sfa_report_partial_se(V)$se
  pv <- 2 * stats::pnorm(-abs(p / se))
  texreg::createTexreg(
    coef.names = names(p),
    coef = unname(p),
    se = unname(se),
    pvalues = unname(pv),
    gof.names = c(
      if (model$estimator == "joint") {
        "Joint log likelihood"
      } else {
        "Evaluated joint criterion"
      },
      "Num. obs."
    ),
    gof = c(model$mlLoglik, nobs(model)),
    gof.decimal = c(TRUE, FALSE),
    model.name = paste(model$estimator, "endogenous frontier")
  )
}

#' @rdname extract
#' @encoding UTF-8
#' @aliases extract.sfametacross
#' @export
extract.sfametacross <- function(
  model,
  stage = c("all", "groups", "meta"),
  group = NULL,
  source = c("default", "conditional", "paper", "bootstrap"),
  ...
) {
  .sfa_meta_require_current(model)
  .sfa_meta_unused(...)
  stage <- match.arg(stage)
  source <- match.arg(source)
  if (stage != "groups" && !is.null(group)) {
    stop("'group' applies only to the group stage.", call. = FALSE)
  }
  if (stage == "groups" && source == "paper") {
    stop(
      "The paper sandwich applies only to Huang's meta stage.",
      call. = FALSE
    )
  }
  groupTable <- function(g) {
    f <- .sfa_meta_stage(model, "groups", g)
    if (source == "bootstrap") {
      f$invHessian <- vcov(model, "groups", g, source = source)
    }
    extract.sfacross(f)
  }
  if (stage == "groups" && !is.null(group)) {
    return(groupTable(group))
  }
  out <- if (stage == "meta") {
    list()
  } else {
    stats::setNames(lapply(model$groupNames, groupTable), model$groupNames)
  }
  if (stage == "groups" || (stage == "all" && model$approach == "amsler")) {
    return(out)
  }
  p <- coef(model, "meta")
  V <- vcov(model, "meta", source = source)
  se <- .sfa_report_se(V)$se
  pval <- if (model$approach == "huang") {
    2 * stats::pnorm(-abs(p / se))
  } else {
    rep(NA_real_, length(p))
  }
  meta <- texreg::createTexreg(
    coef.names = names(p),
    coef = unname(p),
    se = unname(se),
    pvalues = unname(pval),
    model.name = paste(model$approach, "metafrontier")
  )
  if (stage == "meta") {
    return(meta)
  }
  key <- tail(make.unique(c(names(out), "metafrontier")), 1L)
  out[[key]] <- meta
  out
}

#' Export original or bootstrap coefficient uncertainty to texreg
#'
#' @rdname sfabootstrap-methods
#' @param model An augmented bootstrap fit for texreg extraction.
#' @details
#' Bootstrap texreg extraction reports the original coefficient estimates and
#' bootstrap standard errors, with p-values left unavailable.
#' No bootstrap hypothesis test is inferred from a c
#' oefficient-to-standard-error ratio.
#' The bootstrap table uses all collected coefficient coordinates;
#' use original extraction for model-specific block/stage selectors.
#' @export
extract.sfabootstrap <- function(
  model,
  ...,
  source = c("default", "bootstrap")
) {
  source <- match.arg(source)
  if (source == "default") {
    return(texreg::extract(.sfa_boot_base(model), ...))
  }
  if (length(list(...))) {
    stop(
      "Bootstrap texreg extraction uses the full coefficient table.",
      call. = FALSE
    )
  }
  table <- .sfa_boot_table(model, "coefficients")
  texreg::createTexreg(
    coef.names = rownames(table),
    coef = table$estimate,
    se = table$std.error,
    pvalues = rep(NA_real_, nrow(table)),
    gof.names = "Accepted bootstrap replications",
    gof = model$bootstrap$successful,
    gof.decimal = FALSE
  )
}

# Register against texreg's existing generic, rather than redefining it.
methods::setOldClass("sfacross")
methods::setOldClass("sfamixturecross")
methods::setOldClass(c("sfalcmcross", "sfamixturecross"))
methods::setOldClass(c("sfazisfcross", "sfalcmcross", "sfamixturecross"))
methods::setOldClass(c("sfamisfcross", "sfalcmcross", "sfamixturecross"))
methods::setOldClass(c("sfacnsfcross", "sfalcmcross", "sfamixturecross"))
methods::setOldClass(c("sfagzisfcross", "sfalcmcross", "sfamixturecross"))
methods::setOldClass("sfaselectioncross")
methods::setOldClass(c("sfaswitchingcross", "sfaselectioncross"))
methods::setOldClass("sfaendocross")
methods::setOldClass("sfametacross")
methods::setOldClass("sfabootstrap")
# Summary objects have their own reporting branch.
methods::setOldClass(c("sfanlccross", "sfamixturecross"))
methods::setOldClass("summary.sfamixturecross")
methods::setOldClass(c("summary.sfanlccross", "summary.sfamixturecross"))
methods::setOldClass(c("summary.sfalcmcross", "summary.sfamixturecross"))

methods::setMethod(
  texreg::extract,
  signature = "sfacross",
  definition = extract.sfacross
)
methods::setMethod(
  texreg::extract,
  signature = "sfamixturecross",
  definition = extract.sfamixturecross
)
methods::setMethod(
  texreg::extract,
  signature = "summary.sfamixturecross",
  definition = extract.sfamixturecross
)
methods::setMethod(
  texreg::extract,
  signature = "sfalcmcross",
  definition = extract.sfalcmcross
)
methods::setMethod(
  texreg::extract,
  signature = "sfaselectioncross",
  definition = extract.sfaselectioncross
)
methods::setMethod(
  texreg::extract,
  signature = "sfaendocross",
  definition = extract.sfaendocross
)
methods::setMethod(
  texreg::extract,
  signature = "sfametacross",
  definition = extract.sfametacross
)
methods::setMethod(
  "extract",
  signature = "sfabootstrap",
  definition = extract.sfabootstrap
)

# Extract bounded frontier results for texreg ----------
#' @rdname extract
#' @export
extract.sfabiecross <- function(model, ...) extract.sfacross(model, ...)
methods::setOldClass(c("sfabiecross", "sfacross"))
methods::setMethod(
  texreg::extract,
  signature = "sfabiecross",
  definition = extract.sfabiecross
)
