################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Information Criteria extraction
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Compute frontier information criteria
#'
#' Extract AIC, BIC, HQIC or Takeuchi's information criterion (TIC), with
#' optional information about the likelihood scope, penalty and availability.
#'
#' @name ic
#' @encoding UTF-8
#' @param object A fitted frontier or a single-frontier/mixture summary
#'   retaining all fitted fields.
#'   Endogenous and metafrontier methods require the original fit.
#' @param IC One of `"AIC"`, `"BIC"`, `"HQIC"`, or `"TIC"`, case insensitive.
#'   The default is AIC.
#' @param stage Metafrontier result: `"groups"` (default) or `"meta"`.
#' @param group One fitted group label;
#'   `NULL` selects the pooled group result.
#'   It cannot be supplied for the meta stage.
#' @param details Logical, default `FALSE`.
#'   Must be named.
#'   `TRUE` returns the value, log criterion, observation and parameter counts,
#'   effective parameter count, penalty, scope, verification and reasons.
#'   Pooled group TIC also contains named group results in `components`.
#' @param ... Unused arguments are rejected.
#'
#' @details
#' Finite criteria describe the evaluated local fit and do not certify its
#' likelihood domain.
#' Use \code{\link{likelihoodDomain}} to inspect that separate assessment;
#' \code{\link{sfacrossMany}} withholds ranks on unverified domains.
#'

#' With log criterion \eqn{\ell}, parameter count \eqn{p} and positive-weight
#' likelihood count \eqn{n}, the ordinary criteria are
#' \deqn{\mathrm{AIC}=-2\ell+2p,\quad
#' \mathrm{BIC}=-2\ell+p\log n,\quad
#' \mathrm{HQIC}=-2\ell+2p\log\log n.}
#' HQIC is unavailable for \eqn{n\leq1}.
#' The default return is a single criterion value.
#' Joint endogenous ML includes all reduced-form nuisance parameters.
#' Two-step endogenous estimates do not maximize a joint likelihood and do not
#' receive ordinary information criteria.
#' Selection-model AIC/BIC/HQIC describe their second-stage criterion and
#' exclude first-stage probit parameters.
#' Metafrontier group and generated-response criteria remain separate.
#' They must not be added as an observed-data joint likelihood.
#' Compare criteria only for comparable likelihood scopes, observations,
#' responses, weighting and numerical accuracy.
#'
#' @section Takeuchi's information criterion:
#' For independent observations and a regular interior ML estimate,
#' \deqn{\mathrm{TIC}=-2\ell(\widehat{\theta})+
#' 2\operatorname{tr}(\widehat J^{-1}\widehat K),\qquad
#' \widehat J=-\nabla^2\ell(\widehat{\theta}),\quad
#' \widehat K=\sum_i\widehat s_i\widehat s_i',}
#' where \eqn{\widehat s_i=\nabla\log f_i(y_i;\widehat\theta)}.
#' The trace is an effective parameter count and need not be an integer.
#' Under correct specification and regularity, its probability limit is \eqn{p};
#' estimated TIC and AIC need not coincide in a finite sample.
#' TIC allows the likelihood to be misspecified, but still requires
#' identification, an interior estimate, independent observations and adequate
#' numerical accuracy.
#'
#' TIC uses the actual stored observed log-likelihood Hessian and observation
#' scores on the fitted parameter scale.
#' It never substitutes the chosen covariance or an OPG/BHHH Hessian for
#' observed curvature, even if OPG-based SEs were requested.
#' Named matrix coordinates are aligned to the full fitted parameter vector.
#' Diagonal normalization and Cholesky solves evaluate the trace without
#' explicitly inverting the information matrix.
#' The normalized information must be positive definite, with smallest
#' eigenvalue exceeding `sqrt(.Machine$double.eps)` times its largest.
#' No pseudoinverse, ridge adjustment or eigenvalue repair is used.
#'
#' A finite TIC is reported whenever the log likelihood, aligned scores and
#' observed information support the calculation in an eligible model scope.
#' Numerical availability is separate from verification of the fitted solution.
#' Convergence, KKT1, KKT2, information flags, active parameter bounds, the
#' observation-score sum and requested final integration checks determine
#' verification.
#' Failed or missing checks retain a computable value with diagnostic cautions.
#' They do not suppress it solely because optimization stopped early.
#' These checks do not certify a global maximum or theoretical regularity.
#' The criterion concerns the fitted numerical likelihood approximation;
#' quadrature and simulation sensitivity should still be assessed.
#'
#' With `details = FALSE`, an unverified finite TIC issues a warning.
#' With `details = TRUE`, it returns `available = TRUE`, `verified = FALSE`,
#' `status = "computed_with_caution"` and explanatory `reasons` without warning.
#' A verified TIC has `status = "available"` and `verified = TRUE`.
#' Unusable curvature, nonfinite or misaligned scores and unsupported estimator
#' scopes still return an unavailable value.
#' \code{\link{sfacrossMany}} displays finite unverified TIC values but excludes
#' them from automatic TIC rankings.
#'
#' Positive fitted likelihood weights must equal one, allowing absolute
#' rounding error up to `64 * .Machine$double.eps`;
#' zero-weight rows are excluded from the score cross-product.
#' Frequency, survey and other non-unit fitted weights are unsupported for TIC
#' because they require an explicit sampling/weighting interpretation.
#' In particular, squared weighted scores are not automatically the correct
#' contribution for replicated frequency observations.
#' AIC, BIC and HQIC remain available as descriptive calculations for the
#' fitted weighted criterion.
#'
#' @section Model-specific TIC scope:
#' Regular single-frontier fits support all nineteen continuous distributions.
#' Joint `sfaendocross` fits use the complete joint Hessian and scores.
#' Current flat, structured and nested mixture fits use the observed mixture
#' likelihood and count shared coefficients once.
#' Their structure is treated as fixed.
#' Mean prior component probabilities must be at least `1e-6`, and each
#' posterior soft count must exceed the larger of one and its number of
#' exclusive component parameters.
#' Flat component log-density profiles, or the SF/zero profiles within a nested
#' technology, must not coincide within `1e-7` log-density units.
#' Identical exact-zero component densities in different nested technologies do
#'  not by themselves make TIC unavailable.
#' Recorded mixture information/variance-collapse diagnostics are also checked.
#' These support checks determine verification, not numerical availability.
#' A computable TIC from weak or coincident components is flagged as unverified.
#' The checks do not prove mixture identifiability or justify singular
#' class-number comparisons.
#'
#' Metafrontier TIC is available for individual observed groups or their pooled
#' independent likelihood, whose TIC penalties add across groups.
#' A pooled TIC is available only if every group has a computable value.
#' It is verified only if all group TIC results are verified.
#' Group-labelled cautions remain in the pooled details.
#' This additivity does not change the existing pooled BIC/HQIC formulas.
#' Classical TIC is unavailable for Huang's generated-response meta stage,
#' two-step endogeneity, or selection/switching estimators with fitted first
#' stages.
#' Those require an estimator-specific generalized information criterion;
#' Murphy-Topel or stacked-score covariance alone does not establish a TIC
#' penalty.
#' Battese and Amsler meta constructions have no additional meta likelihood.
#'
#' @return By default, a numeric scalar.
#' Unavailable TIC returns `NA_real_` with a warning explaining why.
#' With `details=TRUE`, a list is returned without availability warnings.
#' Its fields are `criterion`, `value`, `logLik`, `nobs`, `nParameters`,
#' `effectiveParameters`, `penalty`, `available`, `verified`, `status`, `scope`,
#' `reasons`, `diagnostics`, `notes` and `components`.
#' `status` is `"available"`, `"computed_with_caution"`, `"unavailable"` or
#' `"unsupported"`.
#' `verified` is `NA` for AIC, BIC and HQIC, whose formulas are unchanged.
#' Invalid arguments still give errors.
#' Standard `AIC()` and `BIC()` remain available through fitted `logLik()`
#' methods.
#'
#' @references
#' Konishi, S. and Kitagawa, G. (1996). Generalised information criteria in
#' model selection. \emph{Biometrika}, \bold{83}(4), 875--890.
#'
#' @seealso \code{\link{logLik}}, \code{\link{vcov}}, \code{\link{summary}}
#' @keywords methods AIC BIC HQIC TIC
#' @examples
#' \dontrun{
#' fit <- sfacross(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil)
#' ic(fit)
#' ic(fit, IC = "TIC", details = TRUE)
#' # Use a regular joint fit, not a two-step evaluated criterion.
#' # ic(endo_joint, IC = "TIC", details = TRUE)
#' # ic(meta_fit, IC = "TIC", stage = "groups", details = TRUE)
#' }
#' @aliases ic.sfacross
#' @export
#' @export ic
ic.sfacross <- function(object, IC = "AIC", ..., details = FALSE) {
  IC <- .sfa_ic_arguments(IC, details, ...)
  result <- if (IC == "TIC") {
    .sfa_ic_tic(object)
  } else {
    .sfa_ic_standard(
      IC,
      object$mlLoglik,
      object$nParm,
      nobs.sfacross(object),
      "Fitted frontier criterion"
    )
  }
  .sfa_ic_finish(result, details)
}

#' @rdname ic
#' @export
ic.sfalcmcross <- function(object, IC = "AIC", ..., details = FALSE) {
  ic.sfamixturecross(object, IC, ..., details = details)
}

#' @rdname ic
#' @export
ic.sfamixturecross <- function(object, IC = "AIC", ..., details = FALSE) {
  ic.sfacross(object, IC, ..., details = details)
}

#' @rdname ic
#' @export
ic.sfaselectioncross <- function(object, IC = "AIC", ..., details = FALSE) {
  ic.sfacross(object, IC, ..., details = details)
}

#' @rdname ic
#' @export
ic.sfaendocross <- function(object, IC = "AIC", ..., details = FALSE) {
  IC <- .sfa_ic_arguments(IC, details, ...)
  if (IC == "TIC") {
    return(.sfa_ic_finish(.sfa_ic_tic(object), details))
  }
  ll <- logLik(object)
  result <- .sfa_ic_standard(
    IC,
    as.numeric(ll),
    attr(ll, "df"),
    attr(ll, "nobs"),
    "Full joint endogenous-frontier likelihood"
  )
  .sfa_ic_finish(result, details)
}

#' @rdname ic
#' @export
ic.sfametacross <- function(
  object,
  IC = "AIC",
  stage = c("groups", "meta"),
  group = NULL,
  ...,
  details = FALSE
) {
  IC <- .sfa_ic_arguments(IC, details, ...)
  .sfa_meta_require_current(object)
  stage <- match.arg(stage)
  if (stage != "groups" && !is.null(group)) {
    stop("'group' applies only to the group stage.", call. = FALSE)
  }
  if (IC == "TIC") {
    if (stage == "meta") {
      result <- .sfa_ic_record(
        IC,
        scope = paste(object$approach, "meta construction")
      )
      result$status <- "unsupported"
      result$reasons <- if (object$approach == "huang") {
        "Huang's generated-response stage requires a first-stage-aware generalized criterion, not classical TIC."
      } else {
        "Battese and Amsler meta constructions have no additional meta likelihood for TIC."
      }
    } else if (!is.null(group)) {
      result <- .sfa_ic_tic(.sfa_meta_stage(object, stage, group))
      result$scope <- paste0(
        "Observed group '",
        as.character(group),
        "': ",
        result$scope
      )
    } else {
      components <- stats::setNames(
        lapply(object$groupNames, function(g) {
          .sfa_ic_tic(.sfa_meta_stage(object, "groups", g))
        }),
        object$groupNames
      )
      result <- .sfa_ic_record(
        IC,
        ell = sum(vapply(components, `[[`, numeric(1), "logLik")),
        p = sum(vapply(components, `[[`, numeric(1), "nParameters")),
        n = sum(vapply(components, `[[`, numeric(1), "nobs")),
        scope = "Sum of independent observed-group likelihoods"
      )
      result$components <- components
      result$available <- all(vapply(components, `[[`, logical(1), "available"))
      if (result$available) {
        result$verified <- all(vapply(components, `[[`, logical(1), "verified"))
        result$status <- if (result$verified) {
          "available"
        } else {
          "computed_with_caution"
        }
        result$effectiveParameters <- sum(vapply(
          components,
          `[[`,
          numeric(1),
          "effectiveParameters"
        ))
        result$penalty <- 2 * result$effectiveParameters
        result$value <- -2 * result$logLik + result$penalty
        if (!is.finite(result$value)) {
          result$value <- NA_real_
          result$available <- result$verified <- FALSE
          result$status <- "unavailable"
          result$reasons <- "The pooled TIC overflows numeric range."
        }
      } else {
        result$status <- if (
          any(vapply(
            components,
            function(x) x$status == "unsupported",
            logical(1)
          ))
        ) {
          "unsupported"
        } else {
          "unavailable"
        }
      }
      result$reasons <- unique(c(
        result$reasons,
        unlist(
          lapply(names(components), function(g) {
            if (!isTRUE(components[[g]]$verified)) {
              paste0("Group '", g, "': ", components[[g]]$reasons)
            }
          }),
          use.names = FALSE
        )
      ))
    }
  } else {
    ll <- logLik(object, stage = stage, group = group)
    result <- .sfa_ic_standard(
      IC,
      as.numeric(ll),
      attr(ll, "df"),
      attr(ll, "nobs"),
      if (stage == "meta") {
        "Huang generated-response criterion, conditional on group estimates"
      } else if (is.null(group)) {
        "Sum of independent observed-group likelihoods"
      } else {
        paste("Observed group", group)
      }
    )
  }
  .sfa_ic_finish(result, details)
}
