################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Summary of optimization objects
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Summarize stochastic frontier estimates
#'
#' Summarize coefficient estimates, inefficiency moments, model fit and
#' estimation diagnostics.
#'
#' @param object A fitted `sfacross`, `sfamixturecross`, `sfaselectioncross`,
#'   `sfaendocross`, or `sfametacross` object.
#' @param grad Include the fitted log-likelihood gradient in the coefficient
#'   table.
#' @param ci Include two-sided Wald confidence intervals for coefficients.
#' @param source Covariance choice for endogenous or metafrontier summaries,
#'   default `"default"`, as described in \code{\link{vcov}}.
#'   It selects the meta covariance for metafrontiers;
#'   group covariance stays fitted unless `source="bootstrap"` requests
#'   pipeline covariance.
#'   Must be named for metafrontier summaries.
#'   For augmented bootstrap fits, `"bootstrap"` prints the collected bootstrap
#'   results alone;
#'   `"default"` adds them to the original summary.
#' @param firstStage Logical print control for an endogenous summary, default
#'   `TRUE`.
#'   Pass it to `print()`, for example `print(summary(fit), firstStage=FALSE)`.
#'   It hides the reduced-form relevance table without removing the stored
#'   `summary(fit)$firstStage` result.
#' @param groupDetails Logical print control for a metafrontier summary,
#'   default `FALSE`.
#'   Pass it to `print()`, for example `print(summary(fit), groupDetails=TRUE)`.
#'   All group summaries remain in `summary(fit)$groups` when hidden.
#' @param ... Additional method arguments.
#'   A metafrontier summary forwards arguments such as `moments`, `grad` and
#'   `ci` to its fitted group summaries and, for Huang, its meta summary.
#'   Endogenous summary and print methods reject unused arguments.
#' @param level Confidence probability strictly between zero and one.
#'   Must be named.
#' @param moments Compute inefficiency moments, default `TRUE`.
#' @param efficiency Also compute the unconditional `E[exp(-U)]` when
#'   `logDepVar = TRUE`.
#'   This can require quadrature refinement or adaptive integration;
#'   set to `FALSE` for a quicker summary.
#'   Ignored if `moments = FALSE` for single-frontier, mixture, selection and
#'   endogenous summaries.
#'   For metafrontiers, this instead requests the overall efficiency prediction
#'   table and defaults to `FALSE`.
#' @param x A summary object for a print method.
#' @param digits Decimal places for printed coefficient estimates, standard
#'   errors, Wald statistics and confidence limits;
#'   significant digits for p-values and other numerical summaries.
#'   Very small or large coefficients and gradients use scientific notation.
#'
#' @details
#' Likelihood-domain status is reported separately from convergence and
#' covariance.
#' Usable standard errors remain visible when the domain is unverified, with
#' a caution rather than automatic suppression.
#' See \code{\link{likelihoodDomain}} for the scope of the sufficient check.
#'

#' Endogenous summaries follow the shared coefficient, shape and diagnostic
#' layout.
#' `grad` and `ci` add fitted-score and Wald-interval columns.
#' Shape SEs use the delta method;
#' their tests remain on the fitted log scale.
#' Prior moments average positive-weight rows without using likelihood weights
#' as averaging probabilities.
#' Metafrontier summaries separate group inference from the chosen meta-stage
#' covariance and Huang boundary classification.
#' An optimizer success code or usable covariance does not establish a regular
#' interior Huang optimum.
#' The fitted objects have compact print methods.
#' Use `summary()` for coefficient inference and detailed diagnostics.
#'
#' LCM and its ZISF, MISF, CNSF and GZISF descendants share the
#' `sfamixturecross` base class and retain the LCM post-estimation methods.
#' Shared coefficients are labeled as shared and counted once.
#' Their component moments remain separate, with zero inefficiency and unit
#' unconditional multiplicative efficiency in an exact-zero component.
#'
#' Coefficients, gradients, standard errors, and Wald tests are on the fitted
#' parameter scale.
#' In particular, positive shape parameters are estimated and tested on the log
#' scale.
#' A separate `shapeRes` table gives natural-scale shape estimates,
#' delta-method standard errors, and exponentiated log-scale confidence limits.
#' The printed standard-error column is labeled `Std. Error (delta)`;
#' the stored `shapeRes` column name remains `Std. Error`.
#' The natural-scale table has no additional p-values.
#' A zero log-shape null corresponds to a natural shape of one.
#' The natural-scale standard errors are descriptive;
#' hypothesis tests use the fitted log-shape coefficients.
#' Unavailable standard errors are returned as `NA`, with diagnostic notes
#' explaining failed covariance checks.
#' Wald inference also requires the usual identification and asymptotic
#' regularity assumptions.
#' LCM label switching and weakly identified classes can invalidate Wald
#' inference.
#' Selection covariance includes the fitted Murphy-Topel two-step correction;
#' legacy fits retain their supplied, first-stage-conditional covariance.
#' The summary adds no further correction.
#'
#' Moment summaries are arithmetic means over positive-weight likelihood
#' observations, conditional on their regressors.
#' For selection models they describe the fitted family's prior for selected
#' frontier rows, before conditioning on the selection event;
#' they are not moments conditional on selection.
#' For LCM models they are reported separately for each class.
#' No likelihood weights or class probabilities are used as averaging
#' probabilities.
#' Each row's moments are evaluated before averaging.
#' The average observation-specific variance is different from the variance
#' obtained by pooling observations into a mixture.
#'
#' `sigmauSq` denotes the family-specific squared scale, and is generally not
#' `Var(U)`.
#' For lognormal inefficiency it denotes `Var(log(U))`.
#' The GB2 mean and variance require `a*q > 1` and `a*q > 2`, respectively;
#' unavailable moments are `NA` with a diagnostic note.
#' `Expu` is an unconditional efficiency expectation and differs from the
#' disturbance-conditioned BC prediction returned by \code{\link{efficiencies}}.
#' Nakagami inefficiency uses the exact Laplace-transform expression based on
#' the package's log parabolic-cylinder-function (PCF) evaluator.
#' Weibull, lognormal and generalized-gamma inefficiency start from the fitted
#' deterministic quadrature, reconstructed at the final parameter values.
#' The calculation uses prior probability weights, including density and
#' transformation factors, rather than disturbance-conditioned weights.
#' Prior mass must differ from one by at most `1e-8` before normalization.
#' Reporting checks the expectation on successively finer rules, requiring two
#' consecutive differences no larger than `1e-9 + 1e-7 * abs(Expu)`.
#' Gaussian orders are doubled;
#' DE meshes have both finer spacing and wider transformed limits.
#' Refinement is limited to four steps, Gaussian orders of 1024 and DE grids of
#' at most 20001 candidate nodes.
#' These are numerical convergence checks, not certified error bounds.
#' Refinement changes only the reported expectation, without refitting.
#' If the fitted rule is unavailable (including SL fits), incompatible, or
#' fails these checks, reporting uses independent adaptive CDF integration:
#' \deqn{E[e^{-U}]=\int_0^\infty e^{-t}F_U(t)\,dt.}
#' The CDF-integral fallback is also used when PCF evaluation fails, and is
#' used directly for GB2 inefficiency.
#' The CDF integral is evaluated on a log scale with omitted tails bounded by
#' `2e-11` in total.
#' The combined quadrature-error estimate and tail bound must not exceed
#' `1e-9 + 1e-7 * abs(Expu)`.
#' The quadrature error estimates remain numerical diagnostics, rather than
#' rigorous error bounds.
#' An unsuccessful fallback produces `NA` and a diagnostic note.
#' `momentAccuracy` records the evaluation method, accuracy checks and reasons
#' for any fallback, separately by component.
#' SL simulation draws are not used to compute these reported expectations.
#' Birnbaum-Saunders inefficiency uses its elementary Laplace transform instead:
#' \deqn{E[e^{-U_i}]=\frac12(1+r_i^{-1})
#' \exp\{-2\sigma_{u,i}/(1+r_i)\},\qquad
#' r_i=\sqrt{1+2\alpha^2\sigma_{u,i}}.}
#' Here `alpha` is the shape and `sigma_u` is the Birnbaum-Saunders scale, not
#' its square or the inefficiency mean.
#' The expression is evaluated in log-parameter space for stability.
#' Row-specific expectations are evaluated before averaging.
#' This Birnbaum-Saunders expression needs no quadrature or simulation.
#' Disturbance-conditioned efficiency calculations are unchanged.
#'
#' New fits distinguish the optimizer stopping status from checked convergence.
#' `convergenceDiagnostics` records the final maximum score, projected score,
#'  its `gradtol` threshold, box-bound activity, and observed-information
#' checks.
#' Standard errors are the square roots of the diagonal of the fitted
#' covariance matrix.
#' They are reported independently of optimizer status, score tolerances,
#' active bounds, and final integration checks.
#' Wald statistics, p-values, and requested confidence intervals use these
#' standard errors.
#' A finite, symmetric, positive semidefinite covariance and positive diagonal
#' entries are required;
#' unusable entries remain `NA`.
#' Convergence and integration warnings remain visible in the estimation
#' diagnostics.
#' Reported values do not establish that an optimum was reached or that the
#' usual Wald approximation is appropriate, especially at a boundary.
#' `waldInference` records numerical availability, diagnostic notes and a
#' `caution` flag when a model reports inference despite failed or incomplete
#' convergence/integration checks.
#' These checks do not prove global optimality.
#' Objects without convergence diagnostics use the covariance checks alone.
#'
#' @section Joint frontier significance:
#' Ordinary `sfacross` summaries test whether all non-intercept coefficients in
#' the frontier equation are zero.
#' The intercept is identified from the fitted frontier design.
#' Factor contrasts, transformed terms and interactions are included among the
#' tested columns.
#' Without an intercept, every frontier coefficient is tested.
#' Location, variance and shape coefficients are excluded from the restriction.
#'
#' With tested vector \eqn{\widehat{\beta}_s} and its covariance block
#' \eqn{V_s}, the statistic is
#' \deqn{W=\widehat{\beta}_s' V_s^{-1}\widehat{\beta}_s.}
#' The block is taken from the full covariance used for the coefficient table,
#' accounting for estimation of nuisance parameters.
#' It is not obtained by inverting a frontier-only Hessian.
#' Under the usual regularity conditions, the reference distribution is
#' chi-squared with one degree of freedom per tested coefficient.
#' This concerns joint frontier significance, not the presence of inefficiency
#' or overall specification adequacy.
#'
#' The aligned covariance and standard errors must support the tested block.
#' The block must also be positive definite and numerically usable after
#' diagonal normalization.
#' Cholesky solves avoid explicit inversion, and no pseudoinverse is used.
#' An intercept-only model has no test, with an availability explanation.
#' A computable test remains visible when convergence, KKT or integration
#' checks fail, with diagnostic cautions.
#' Missing recorded checks also mark the result as unverified.
#' These cautions do not change the stored coefficient estimates or covariance.
#' Summarizing a model does not refit it or construct a robust covariance.
#'
#' @section Printed output and convergence diagnostics:
#' The printed summary separates model information, coefficient estimates,
#' shape and moment summaries, fit statistics and estimation diagnostics.
#' OLS tables and residual diagnostics remain available in
#' `summary(fit)$olsRes` (or `$ols2StepRes` for selection) and through
#' \code{\link{skewnessTest}}.
#' The call is stored in `object$call` but is not printed.
#' Printing uses the saved estimation date in `mlDate` and does not change the
#' stored numerical precision.
#'
#' The optimizer status describes why the algorithm stopped.
#' KKT denotes the Karush-Kuhn-Tucker conditions.
#' KKT1 separately checks parameter feasibility and the maximum projected score
#' against `gradtol`.
#' Without active bounds the projected score equals the ordinary score.
#' The printed score maximum uses the projected value when bounds are active
#' and the ordinary value otherwise.
#' Both are stored in `convergenceDiagnostics`.
#' These checks use the total weighted log likelihood and depend on parameter
#' units and weight normalization.
#'
#' KKT2 checks strict curvature of the observed information, using `-H` for a
#' maximization problem.
#' Without active bounds, its smallest eigenvalue must exceed `kkt2tol` times
#' the largest absolute eigenvalue.
#' With bounds, the check uses feasible directions in the critical cone.
#' Fixed coordinates and bounds with strictly outward scores are excluded;
#' weakly active bounds retain their one-sided feasible directions.
#' Numerically unresolved checks return `NA` with a diagnostic note.
#' A sign violation at an active bound gives KKT1 `FALSE` and KKT2 `NA`.
#' A zero-dimensional cone passes KKT2 when the required derivatives are
#' available.
#' Failure of this strict curvature check does not exclude a flat local maximum.
#'
#' `kkt2tol` defaults to `sqrt(.Machine$double.eps)` and is separate from
#' `gradtol`.
#' Neither KKT check establishes a global optimum or suppresses an otherwise
#' usable covariance-based standard error.
#' For selection models the checks concern the second-stage criterion with the
#' probit estimates held fixed.
#' Refit older objects if their KKT diagnostics were not stored.
#'
#' OLS results are preliminary benchmark and initialization diagnostics.
#' OLS confidence limits use positive-weight residual degrees of freedom;
#' two-step selection diagnostics also count the inverse-Mills regressor.
#' No generic chi-square or fixed chi-bar-square reference is assigned to a
#' likelihood comparison with OLS: nesting, unidentified shapes, boundary
#' parameters, variance specifications, and weighting require model-specific
#' treatment.
#  Technology-specific moments describe the continuous SF law.
#  Fits from [sfabiecross()] report parent coefficients, log-bound
#  coefficients and actual bounded moments. The parent scale is generally not
#  the standard deviation after upper truncation.
#' @name summary
#' @encoding UTF-8
#'
#' @return A list inheriting from `summary.<fit class>`.
#' Single-frontier, mixture and selection summaries also retain fitted fields.
#' Endogenous summaries store `coefficients`, `covariance`, `firstStage` and
#' scope/diagnostic fields;
#' metafrontier summaries store `groups`, `groupTable`, `meta` and separate
#' Huang diagnostics.
#' `mlRes` contains the coefficient table for single-frontier, mixture and
#' selection summaries;
#' `olsRes` or `ols2StepRes` contains available initialization results;
#' `shapeRes` contains transformed shape results;
#' `correlationRes` contains the selection correlation (two rows for
#' switching), delta-method standard error and Fisher-transformed confidence
#' limits;
#' `momentAccuracy` contains per-component `Expu` evaluation diagnostics for
#' families using PCF or checked numerical integration;
#' `momentRes` contains frontier, class or observed-regime moment averages;
#' `reportNotes` records estimation/inference notes;
#' `waldInference` records inference availability and its reasons;
#' `diagnosticNotes` records availability notes for optional residual
#' diagnostics;
#' `integration` describes the recorded rule;
#' and `AIC`, `BIC`, and `HQIC` use \code{\link{nobs}}.
#' Single-frontier, mixture and selection summaries retain the fitted fields,
#' including the stage history.
#' Scalar `Eu`, `Varu`, `Expu`, `sigmauSq`, and `sigmavSq` are retained for
#' single-frontier compatibility.
#' `frontierWald` stores the ordinary-frontier joint Wald `statistic`, `df`,
#' `p.value`, tested `coefficients` and `estimate`, `covarianceSource`,
#' `available`, `verified`, `caution`, `status`, `hypothesis` and `reasons`.
#' Its status is `"available"`, `"computed_with_caution"` or `"unavailable"`.
#' `chisq`, where available, retains twice the fitted minus OLS log criterion
#' as a descriptive compatibility field, without a reference distribution.
#' Print methods return their argument invisibly and do not round stored values.
#'
#' @seealso \code{\link{sfacross}}, \code{\link{coef}}, \code{\link{vcov}},
#' \code{\link{ic}}, \code{\link{skewnessTest}}
#'
# @author K Hervé Dakpo
#' @keywords methods summary
#' @examples
#'
#' # Using data on fossil fuel fired steam electric power generation plants in
#' # the U.S.
#' ## Translog SFA (cost function) truncated normal with scaling property
#' tl_u_ts <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu, uhet = ~ regu, data = utility, S = -1,
#' scaling = TRUE, method = 'mla')
#' summary(tl_u_ts, grad = TRUE, ci = TRUE)
#'
#' @aliases summary.sfacross
#' @export
# summary for sfacross ----------
summary.sfacross <- function(
  object,
  grad = FALSE,
  ci = FALSE,
  ...,
  level = 0.95,
  moments = TRUE,
  efficiency = TRUE
) {
  .sfa_report_summary(
    object,
    grad,
    ci,
    level,
    moments,
    efficiency,
    frontierWald = TRUE
  )
}

# print summary for sfacross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases print.summary.sfacross
#' @export
print.summary.sfacross <- function(
  x,
  digits = max(3, getOption("digits") - 2),
  ...
) {
  digits <- .sfa_number(digits, "digits", 1, 22, integer = TRUE)
  .sfa_report_section(.sfa_report_description(x))
  cat("Model information\n")
  formula <- x$frontierF %||% x$formula
  if (is.list(formula) && !inherits(formula, "formula")) {
    formula <- formula[[1L]]
  }
  if (identical(x$switchingVersion, 2L)) {
    .sfa_report_field(
      "Regime responses",
      paste(
        paste0(
          c("1: ", "0: "),
          vapply(
            x$frontierF,
            function(f) paste(deparse(f[[2L]]), collapse = " "),
            ""
          )
        ),
        collapse = "; "
      )
    )
  } else if (inherits(formula, "formula") && length(unclass(formula)) >= 3L) {
    .sfa_report_field(
      "Dependent variable",
      paste(deparse(formula[[2L]]), collapse = " ")
    )
  }
  .sfa_report_field(
    "Orientation",
    if (x$S == 1) "Production/profit" else "Cost"
  )
  .sfa_report_field("Likelihood observations", x$likelihoodNobs)
  if (
    .sfa_report_kind(x) == "selection" &&
      !is.null(x$Ninit) &&
      x$Ninit != x$likelihoodNobs
  ) {
    .sfa_report_field(
      "Selection observations",
      if (identical(x$selectionVersion, 2L)) x$selectionNobs else x$Ninit
    )
  }
  if (identical(x$switchingVersion, 2L)) {
    .sfa_report_field(
      "Observed regime counts",
      paste(names(x$regimeNobs), x$regimeNobs, collapse = "; ")
    )
  }
  .sfa_report_field("Parameters", x$nParm)
  .sfa_report_field("Integration", x$integration)
  if (identical(x$selectionVersion, 2L)) {
    .sfa_report_field("Selection correlation", format(x$rho, digits = digits))
    .sfa_report_section("Selection equation (first-stage probit)")
    p <- x$probitParam
    se <- sqrt(pmax(0, diag(x$firstStageVcov)))
    print(.sfa_report_table(p, se), digits = digits, na.print = "NA")
    .sfa_report_field("Probit KKT1", x$probitDiagnostics$kkt1)
    .sfa_report_field("Probit KKT2", x$probitDiagnostics$kkt2)
  }
  .sfa_report_section("Maximum likelihood estimates")
  status <- x$waldInference
  if (is.null(status)) {
    se <- if ("Std. Error" %in% colnames(x$mlRes)) {
      x$mlRes[, "Std. Error"]
    } else {
      NA_real_
    }
    status <- list(
      status = if (all(is.finite(se))) {
        "available"
      } else if (any(is.finite(se))) {
        "partially available"
      } else {
        "unavailable"
      }
    )
  }
  .sfa_report_field("Wald inference", status$status)
  if (isTRUE(status$caution) && status$status != "unavailable") {
    cat(
      "Covariance-based inference is shown.\n",
      "See Estimation diagnostics for notes.\n",
      sep = ""
    )
  }
  if (status$status != "available") {
    cat("NA standard errors and p-values: see Estimation diagnostics below.\n")
  }
  .sfa_report_field("Covariance", x$hessianType %||% "not recorded")
  if ("binf" %in% colnames(x$mlRes)) {
    cat(
      format(100 * x$level),
      "% Wald coefficient intervals: binf, bsup\n",
      sep = ""
    )
  }
  for (block in unique(x$parameterBlocks)) {
    .sfa_report_section(block)
    .sfa_report_coefficients(
      x$mlRes[x$parameterBlocks == block, , drop = FALSE],
      digits = digits
    )
  }
  if (!is.null(x$shapeRes)) {
    .sfa_report_shapes(x$shapeRes, digits)
  }
  if (!is.null(x$correlationRes)) {
    .sfa_report_section("Selection correlation (natural scale)")
    print(x$correlationRes, digits = digits, na.print = "NA")
    cat("Correlation tests appear on the Fisher scale above.\n")
  }
  if (!is.null(x$momentRes)) {
    .sfa_report_section("Inefficiency moments")
    cat("Prior moments: arithmetic means over likelihood observations\n")
    print(x$momentRes, digits = digits, na.print = "NA")
    cat(paste0(
      "sigmauSq is a squared scale; ",
      "Varu is the inefficiency variance.\n"
    ))
  }
  .sfa_report_section("Model fit")
  for (name in c("mlLoglik", "AIC", "BIC", "HQIC")) {
    .sfa_report_field(
      if (name == "mlLoglik") "Log likelihood" else name,
      format(x[[name]], digits = digits)
    )
  }
  .sfa_report_frontier_wald_print(x$frontierWald, digits)
  .sfa_report_section("Estimation diagnostics")
  .sfa_report_field(
    "Likelihood domain",
    x$likelihoodDomain$status %||% "unverified"
  )
  .sfa_report_field("Optimizer", x$optType %||% "not recorded")
  .sfa_report_field("Iterations", x$nIter %||% NA_integer_)
  diagnostics <- x$convergenceDiagnostics %||% x$mleObj$convergenceDiagnostics
  backend_status <- x$mleObj$backend_message %||%
    x$optStatus %||%
    "not recorded"
  backend_status <- trimws(paste(backend_status, collapse = " "))
  # Older fitted objects may append diagnostic notes to the status message.
  for (note in rev(diagnostics$notes)) {
    if (nzchar(note) && endsWith(backend_status, note)) {
      backend_status <- trimws(substr(
        backend_status,
        1L,
        nchar(backend_status) - nchar(note)
      ))
    }
  }
  .sfa_report_field(
    "Status",
    if (nzchar(backend_status)) backend_status else "not recorded"
  )
  if (length(x$optim_stages)) {
    .sfa_report_field(
      "Stages",
      paste(
        vapply(
          x$optim_stages,
          function(s) paste0(s$method, " [code ", s$convergence, "]"),
          ""
        ),
        collapse = " -> "
      )
    )
  }
  .sfa_report_convergence(diagnostics, digits)
  if (!is.null(x$gradientNorm)) {
    .sfa_report_field(
      "Log-likelihood gradient norm",
      format(x$gradientNorm, digits = digits)
    )
  }
  infos <- if (identical(x$lcmVersion, 2L)) {
    x$intInfo
  } else {
    list(x$intInfo)
  }
  if (any(vapply(infos, function(i) isTRUE(i$accuracy$enabled), logical(1)))) {
    statuses <- vapply(
      infos,
      function(i) i$accuracy$status %||% "fixed order / not requested",
      ""
    )
    cat("Quadrature accuracy:", paste(statuses, collapse = "; "), "\n")
  }
  notes <- unique(c(
    diagnostics$notes,
    diagnostics$kkt2_note,
    x$waldInference$reasons,
    x$reportNotes
  ))
  if (!is.null(diagnostics) && is.null(diagnostics$kkt1)) {
    notes <- unique(c(
      notes,
      "KKT checks were not recorded; refit to compute them."
    ))
  }
  if (identical(diagnostics$kkt2, FALSE)) {
    notes <- unique(c(
      notes,
      "KKT2 did not establish strict positive curvature on the critical cone; this alone does not rule out a non-strict local maximum."
    ))
  }
  notes <- notes[!grepl("^D'Agostino diagnostic is unavailable", notes)]
  for (note in notes) {
    cat(
      paste(
        strwrap(paste("Note:", note), width = .sfa_report_width(), exdent = 2L),
        collapse = "\n"
      ),
      "\n",
      sep = ""
    )
  }
  if (identical(x$lcmVersion, 2L)) {
    .sfa_report_section("Mixture diagnostics")
    cat("Mixture starts\n")
    print(x$startDiagnostics, digits = digits, row.names = FALSE)
    cat(
      if (identical(x$mixtureKind, "nlc")) {
        "\nTerminal branch diagnostics\n"
      } else {
        "\nClass diagnostics\n"
      }
    )
    print(x$lcmDiagnostics$classes, digits = digits, row.names = FALSE)
    if (identical(x$mixtureKind, "nlc")) {
      cat("\nPosterior technology and branch support\n")
      print(x$nestingDiagnostics, digits = digits, row.names = FALSE)
      cat(
        "Reported inefficiency moments refer to each technology's continuous SF branch.\n"
      )
    }
    cat(
      if (identical(x$mixtureKind, "nlc")) {
        "Joint branch posterior entropy:"
      } else {
        "Posterior entropy:"
      },
      format(x$lcmDiagnostics$entropy, digits = digits),
      "\n"
    )
    for (note in x$lcmDiagnostics$notes) {
      cat("Note:", note, "\n")
    }
  }
  .sfa_report_footer(x$mlDate)

  invisible(x)
}

# summary for sfalcmcross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases summary.sfalcmcross
#' @export
summary.sfalcmcross <- function(
  object,
  grad = FALSE,
  ci = FALSE,
  ...,
  level = 0.95,
  moments = TRUE,
  efficiency = TRUE
) {
  summary.sfamixturecross(
    object,
    grad,
    ci,
    ...,
    level = level,
    moments = moments,
    efficiency = efficiency
  )
}

# print summary for sfalcmcross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases print.summary.sfalcmcross
#' @export
print.summary.sfalcmcross <- function(
  x,
  digits = max(3, getOption("digits") - 2),
  ...
) {
  print.summary.sfamixturecross(x, digits = digits, ...)
}

# summary for sfaselectioncross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases summary.sfaselectioncross
#' @export
summary.sfaselectioncross <- function(
  object,
  grad = FALSE,
  ci = FALSE,
  ...,
  level = 0.95,
  moments = TRUE,
  efficiency = TRUE
) {
  .sfa_report_summary(object, grad, ci, level, moments, efficiency)
}

# print summary for sfaselectioncross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases print.summary.sfaselectioncross
#' @export
print.summary.sfaselectioncross <- function(
  x,
  digits = max(3, getOption("digits") - 2),
  ...
) {
  print.summary.sfacross(x, digits = digits, ...)
}

# summary for sfaendocross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases summary.sfaendocross
#' @export
summary.sfaendocross <- function(
  object,
  source = "default",
  level = 0.95,
  ...,
  moments = TRUE,
  efficiency = TRUE,
  grad = FALSE,
  ci = FALSE
) {
  .sfa_endo_unused(...)
  .sfa_endo_require(object)
  level <- .sfa_level(level)
  source <- match.arg(
    source,
    c("default", "sandwich", "conditional", "bootstrap")
  )
  for (nm in c("moments", "efficiency", "grad", "ci")) {
    .sfa_logical(get(nm), nm)
  }
  p <- coef(object)
  V <- vcov(object, source = source)
  inference <- .sfa_report_partial_se(V)
  table <- .sfa_report_table(
    p,
    inference$se,
    if (grad) {
      object$gradient
    } else {
      NULL
    },
    ci,
    level
  )
  ix <- object$index
  labels <- rep("Reduced-form covariance (log Cholesky)", length(p))
  labels[ix$beta] <- "Frontier"
  labels[ix$delta] <- if (object$scaling) {
    "Log inefficiency scaling factor"
  } else {
    "Log squared inefficiency scale"
  }
  labels[ix$cu] <- "Log squared base inefficiency scale"
  labels[c(ix$location, ix$tau)] <- "Inefficiency location"
  labels[ix$shape] <- "Log shapes"
  labels[ix$phi] <- "Log conditional noise variance"
  labels[ix$eta] <- "Control-function coefficients"
  labels[ix$rf] <- "Reduced-form coefficients"
  shapes <- NULL
  if (length(ix$shape)) {
    a <- ix$shape
    shapes <- cbind(
      Shape = exp(p[a]),
      `Std. Error` = exp(p[a]) * inference$se[a]
    )
    if (ci) {
      q <- stats::qnorm((1 + level) / 2)
      shapes <- cbind(
        shapes,
        binf = exp(p[a] - q * inference$se[a]),
        bsup = exp(p[a] + q * inference$se[a])
      )
    }
    rownames(shapes) <- sub("^log_", "", names(p[a]))
  }
  mt <- NULL
  momentNotes <- character()
  accuracy <- NULL
  if (moments) {
    rows <- object$fitWeights > 0
    values <- .sfa_endo_prior(
      object,
      lapply(object$matrices, function(M) M[rows, , drop = FALSE]),
      efficiency = efficiency && object$logDepVar
    )
    momentNotes <- attr(values, "notes")
    accuracy <- attr(values, "expuAccuracy")
    mt <- vapply(values, mean, numeric(1))
    names(mt)[names(mt) == "sigmavSq"] <- "sigmawSq"
  }
  available <- is.finite(inference$se)
  status <- if (all(available)) {
    "available"
  } else if (any(available)) {
    "partially available"
  } else {
    "unavailable"
  }
  structure(
    list(
      call = object$call,
      formula = object$formula,
      S = object$S,
      estimator = object$estimator,
      udist = object$udist,
      scaling = object$scaling,
      intRuleUsed = object$intRuleUsed,
      intInfo = object$intInfo,
      coefficients = table,
      mlRes = table,
      blocks = labels,
      parameterBlocks = labels,
      shapes = shapes,
      shapeRes = shapes,
      moments = mt,
      momentAccuracy = accuracy,
      covariance = V,
      covarianceScope = attr(V, "scope"),
      nobs = nobs(object),
      nRetained = nrow(object$modelData),
      nParm = length(p),
      nEndogenous = length(object$endogenousNames),
      firstStage = object$firstStage$diagnostics,
      reducedForm = object$reducedForm,
      likelihoodDomain = .sfa_likelihood_domain(object),
      convergence = object$convergenceDiagnostics,
      optimizer = object$method,
      optimizerStatus = object$mleObj$backend_message,
      stages = object$optim_stages,
      inferenceReady = object$inferenceReady,
      waldInference = list(
        status = status,
        caution = !isTRUE(object$inferenceReady)
      ),
      inferenceNotes = unique(c(
        inference$notes,
        object$diagnosticNotes,
        .sfa_likelihood_domain(object)$reasons,
        momentNotes
      )),
      mlDate = object$mlDate,
      conditional = sum(object$logLConditional),
      reduced = sum(object$logLReduced),
      joint = object$mlLoglik,
      fitStatistics = if (object$estimator == "joint") {
        c(AIC = ic(object), BIC = ic(object, "BIC"), HQIC = ic(object, "HQIC"))
      } else {
        NULL
      },
      bootstrap = object$bootstrap,
      level = level
    ),
    class = "summary.sfaendocross"
  )
}

# print summary for sfaendocross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases print.summary.sfaendocross
#' @export
print.summary.sfaendocross <- function(
  x,
  digits = max(3, getOption("digits") - 2),
  ...,
  firstStage = TRUE
) {
  .sfa_endo_unused(...)
  .sfa_logical(firstStage, "firstStage")
  digits <- .sfa_number(digits, "digits", 1, 22, integer = TRUE)
  .sfa_report_section(paste(x$udist, "endogenous frontier:", x$estimator))
  cat("Model information\n")
  .sfa_report_field("Response", paste(deparse(x$formula[[2L]]), collapse = " "))
  .sfa_report_field(
    "Orientation",
    if (x$S == 1) {
      "Production/profit"
    } else {
      "Cost"
    }
  )
  .sfa_report_field("Likelihood observations", x$nobs)
  .sfa_report_field("Parameters", x$nParm)
  .sfa_report_field("Endogenous primitives", x$nEndogenous)
  .sfa_report_field("Integration", toupper(x$intRuleUsed))
  .sfa_report_section("Estimates")
  .sfa_report_field("Covariance", x$covarianceScope)
  .sfa_report_field(
    "Wald inference",
    x$waldInference$status %||% "not recorded"
  )
  if (isTRUE(x$waldInference$caution)) {
    cat(
      paste0(
        "Covariance-based inference is shown; ",
        "inspect the estimation diagnostics.\n"
      )
    )
  }
  for (b in unique(x$blocks)) {
    .sfa_report_section(b)
    .sfa_report_coefficients(
      x$coefficients[x$blocks == b, , drop = FALSE],
      digits
    )
  }
  if (!is.null(x$shapes)) {
    .sfa_report_shapes(x$shapes, digits)
  }
  if (!is.null(x$moments)) {
    .sfa_report_section("Prior inefficiency moments")
    cat("Arithmetic means over positive-weight likelihood observations\n")
    print(x$moments, digits = digits)
    cat(
      paste0(
        "sigmawSq is conditional noise variance; ",
        "sigmauSq is a family-specific squared scale.\n"
      )
    )
  }
  .sfa_report_section("Model fit")
  .sfa_report_field(
    "Conditional criterion",
    format(x$conditional, digits = digits)
  )
  .sfa_report_field(
    "Reduced-form criterion",
    format(x$reduced, digits = digits)
  )
  .sfa_report_field(
    if (x$estimator == "joint") {
      "Joint log likelihood"
    } else {
      "Evaluated joint criterion"
    },
    format(x$joint, digits = digits)
  )
  for (nm in names(x$fitStatistics)) {
    .sfa_report_field(nm, format(x$fitStatistics[[nm]], digits = digits))
  }
  .sfa_report_section("Estimation diagnostics")
  .sfa_report_field("Optimizer", x$optimizer %||% "not recorded")
  .sfa_report_field("Status", x$optimizerStatus %||% "not recorded")
  .sfa_report_field(
    "Likelihood domain",
    x$likelihoodDomain$status %||% "unverified"
  )
  .sfa_report_convergence(x$convergence, digits)
  accuracy <- x$intInfo$accuracy
  if (isTRUE(accuracy$enabled)) {
    .sfa_report_field(
      "Quadrature accuracy",
      accuracy$status %||% "not recorded"
    )
  }
  for (note in unique(c(
    x$inferenceNotes,
    x$convergence$notes,
    x$convergence$kkt2_note
  ))) {
    cat("Note:", note, "\n")
  }
  if (firstStage) {
    .sfa_report_section("Initial reduced-form relevance")
    print(x$firstStage, digits = digits, row.names = FALSE)
    cat("These diagnostics do not establish instrument validity.\n")
  }
  if (length(x$bootstrap$successful)) {
    .sfa_report_field(
      "Successful bootstrap replications",
      paste(x$bootstrap$successful, "of", x$bootstrap$B)
    )
  }
  .sfa_report_footer(x$mlDate)
  invisible(x)
}

# summary for sfametacross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases summary.sfametacross
#' @export
summary.sfametacross <- function(
  object,
  efficiency = FALSE,
  level = 0.95,
  ...,
  source = c("default", "conditional", "paper", "bootstrap")
) {
  .sfa_meta_require_current(object)
  object$likelihoodDomain <- .sfa_likelihood_domain(object)
  .sfa_logical(efficiency, "efficiency")
  level <- .sfa_level(level)
  source <- match.arg(source)
  args <- list(...)
  if (is.null(args$moments)) {
    args$moments <- FALSE
  }
  groups <- lapply(object$groupNames, function(g) {
    f <- object$groups[[g]]
    if (source == "bootstrap") {
      f$invHessian <- vcov(object, group = g, source = source)
    }
    do.call(summary, c(list(object = f, level = level), args))
  })
  names(groups) <- object$groupNames
  diagnostics <- lapply(object$groups, function(f) {
    f$convergenceDiagnostics %||% list()
  })
  flag <- function(field) {
    vapply(diagnostics, function(d) d[[field]] %||% NA, logical(1))
  }
  table <- data.frame(
    group = object$groupNames,
    distribution = vapply(object$groups, `[[`, "", "udist"),
    nobs = vapply(object$groups, stats::nobs, numeric(1)),
    logLik = vapply(
      object$groups,
      function(f) as.numeric(logLik(f)),
      numeric(1)
    ),
    KKT1 = flag("kkt1"),
    KKT2 = flag("kkt2"),
    checked = unname(object$convergence),
    row.names = NULL
  )
  meta <- metaSummary <- metaCovariance <- metaDiagnostics <- NULL
  if (object$approach != "amsler") {
    coefficients <- coef(object, "meta")
    V <- vcov(object, "meta", source = source)
    metaCovariance <- attr(V, "scope") %||% source
    if (object$approach == "huang") {
      f <- object$meta$fit
      f$invHessian <- V
      f$hessianType <- metaCovariance
      diagnosis <- object$meta$diagnostics %||%
        list(
          status = "not_assessed",
          regularInterior = FALSE,
          noiseRatio = NA_real_,
          boundaryTol = NA_real_,
          nearZeroRows = NA_integer_,
          note = paste0(
            "Huang boundary diagnostics were not stored; ",
            "refit to assess regular interior convergence."
          )
        )
      metaDiagnostics <- diagnosis
      if (!is.null(diagnosis) && !isTRUE(diagnosis$regularInterior)) {
        f$convergenceDiagnostics$inference_ready <- FALSE
        f$convergenceDiagnostics$notes <- unique(c(
          f$convergenceDiagnostics$notes,
          diagnosis$note
        ))
      }
      metaSummary <- do.call(summary, c(list(object = f, level = level), args))
      meta <- coef(metaSummary)
    } else {
      se <- .sfa_report_se(V)$se
      meta <- cbind(Coefficient = coefficients, `Std. Error (bootstrap)` = se)
      if (!is.null(object$inference$covariance)) {
        meta <- cbind(meta, confint(object, stage = "meta", level = level))
      }
    }
  }
  structure(
    list(
      call = object$call,
      approach = object$approach,
      control = object$metaControl,
      likelihoodDomain = object$likelihoodDomain,
      groupTable = table,
      groups = groups,
      meta = meta,
      metaSummary = metaSummary,
      metaCovariance = metaCovariance,
      source = source,
      mlDate = object$mlDate,
      metaConverged = if (object$approach == "huang") {
        .sfa_meta_huang_ready(object$meta)
      } else {
        NULL
      },
      metaDiagnostics = metaDiagnostics,
      metaInitialization = if (object$approach == "huang") {
        object$meta$initialization
      } else {
        NULL
      },
      zeroNoiseReference = if (object$approach == "huang") {
        object$meta$zeroNoiseReference
      } else {
        NULL
      },
      maxViolation = object$meta$maxViolation,
      inference = object$inference,
      efficiency = if (efficiency) efficiencies(object, level = level) else NULL
    ),
    class = "summary.sfametacross"
  )
}

# print summary for sfametacross ----------
#' @rdname summary
#' @encoding UTF-8
#' @aliases print.summary.sfametacross
#' @export
print.summary.sfametacross <- function(
  x,
  digits = max(3, getOption("digits") - 2),
  ...,
  groupDetails = FALSE
) {
  .sfa_meta_unused(...)
  .sfa_logical(groupDetails, "groupDetails")
  digits <- .sfa_number(digits, "digits", 1, 22, integer = TRUE)
  .sfa_report_section(paste("Known-group metafrontier:", x$approach))
  .sfa_report_field(
    "Likelihood domain",
    x$likelihoodDomain$status %||% "unverified"
  )
  cat("Group estimates and convergence\n")
  print(x$groupTable, row.names = FALSE, digits = digits)
  if (groupDetails) {
    for (g in names(x$groups)) {
      .sfa_report_section(paste("Group frontier:", g))
      .sfa_report_coefficients(coef(x$groups[[g]]), digits)
    }
  }
  if (!is.null(x$meta)) {
    .sfa_report_section(
      if (x$approach == "huang") {
        "Huang generated-response stage"
      } else {
        "Deterministic envelope"
      }
    )
    .sfa_report_field("Meta covariance", x$metaCovariance)
    .sfa_report_coefficients(x$meta, digits)
    if (is.null(x$metaSummary)) {
      .sfa_report_field(
        "Maximum scaled constraint violation",
        format(x$maxViolation, digits = digits)
      )
      cat("Envelope feasibility applies at the fitted constraint points.\n")
    } else {
      if (!is.null(x$metaSummary$shapeRes)) {
        .sfa_report_shapes(x$metaSummary$shapeRes, digits)
      }
      if (!is.null(x$metaSummary$momentRes)) {
        .sfa_report_section("Prior technology-gap moments")
        print(x$metaSummary$momentRes, digits = digits)
      }
      d <- x$metaDiagnostics
      .sfa_report_section("Huang estimation diagnostics")
      .sfa_report_field("Huang stage status", d$status)
      .sfa_report_field("Regular interior fit", d$regularInterior)
      .sfa_report_field(
        "RMS noise / residual scale",
        format(d$noiseRatio, digits = digits)
      )
      .sfa_report_field("Small-noise threshold", d$boundaryTol)
      .sfa_report_field("Small-noise rows", d$nearZeroRows)
      ref <- x$zeroNoiseReference
      if (isTRUE(ref$available)) {
        label <- if (grepl("^tnormal", ref$kind %||% "")) {
          "Truncated-normal zero-noise reference"
        } else {
          "Half-normal zero-noise reference"
        }
        .sfa_report_field(label, format(ref$logLik, digits = digits))
        if (!is.null(ref$selected)) {
          .sfa_report_field("Reference component", ref$selected)
        }
        if (!is.null(ref$scope)) {
          cat(ref$scope, "\n")
        }
      }
      tn <- d$truncatedNormal
      if (!is.null(tn)) {
        .sfa_report_field(
          "Gap parent location / scale range",
          paste(format(tn$etaRange, digits = digits), collapse = " to ")
        )
        .sfa_report_field("Exponential-like gap shape", tn$exponentialLike)
        .sfa_report_field("Gaussian location ridge", tn$gaussianLocationRidge)
      }
      .sfa_report_convergence(x$metaSummary$convergenceDiagnostics, digits)
      cat(d$note, "\n")
      notes <- unique(c(
        x$metaSummary$reportNotes,
        x$metaSummary$waldInference$reasons,
        x$metaSummary$convergenceDiagnostics$notes
      ))
      for (note in setdiff(notes, d$note)) {
        cat("Note:", note, "\n")
      }
      cat("Conditional/paper covariance excludes first-stage uncertainty.\n")
    }
  }
  if (x$approach == "amsler") {
    .sfa_report_section("Stochastic envelope assumptions")
    .sfa_report_field("Conditioning", x$control$conditioning)
    .sfa_report_field("Dependence", x$control$dependence)
    .sfa_report_field("Simulation draws", x$control$nDraws)
    cat("Cross-technology dependence is a sensitivity assumption.\n")
  }
  if (identical(x$inference$method, "bootstrap")) {
    .sfa_report_section("Full-pipeline bootstrap")
    .sfa_report_field(
      "Successful replications",
      paste(x$inference$successful, "of", x$inference$B)
    )
    .sfa_report_field("Valid saved uncertainty", isTRUE(x$inference$valid))
  }
  if (!is.null(x$efficiency)) {
    .sfa_report_section("Efficiency predictions (first rows)")
    print(utils::head(x$efficiency), digits = digits)
  }
  .sfa_report_footer(x$mlDate)
  invisible(x)
}

# summary for sfabootstrap ----------
#' @rdname sfabootstrap-methods
#' @export
summary.sfabootstrap <- function(
  object,
  ...,
  conf.level = .95,
  source = c("default", "bootstrap")
) {
  source <- match.arg(source)
  if (source == "bootstrap" && length(list(...))) {
    stop("Unused bootstrap summary arguments.", call. = FALSE)
  }
  bootstrap_ready <- isTRUE(object$bootstrap$valid) &&
    .sfa_boot_domain_valid(object)
  if (source == "bootstrap" && !bootstrap_ready) {
    .sfa_boot_result(object, "coefficients")
  }
  s <- if (source == "default") summary(.sfa_boot_base(object), ...) else list()
  s$bootstrapOnly <- source == "bootstrap"
  s$bootstrapSummary <- if (bootstrap_ready) {
    .sfa_boot_table(object, "coefficients", conf.level)
  } else {
    NULL
  }
  s$bootstrapDiagnostics <- object$bootstrap[c(
    "type",
    "B",
    "successful",
    "valid",
    "exploratory",
    "scope",
    "failures"
  )]
  s$bootstrapDiagnostics$valid <- bootstrap_ready
  s$bootstrapDiagnostics$domainVerified <- .sfa_boot_domain_valid(object)
  class(s) <- unique(c("summary.sfabootstrap", class(s)))
  s
}

# print summary for sfabootstrap ----------
#' @rdname sfabootstrap-methods
#' @export
print.summary.sfabootstrap <- function(x, ...) {
  original <- x
  class(original) <- setdiff(class(original), "summary.sfabootstrap")
  if (!isTRUE(x$bootstrapOnly)) {
    print(original, ...)
  }
  cat("\n", strrep("-", 72), "\nBootstrap sampling uncertainty\n", sep = "")
  d <- x$bootstrapDiagnostics
  cat(
    d$type,
    ": ",
    d$successful,
    " / ",
    d$B,
    paste0(
      " accepted; ",
      "valid: "
    ),
    d$valid,
    "\n",
    sep = ""
  )
  if (isTRUE(d$exploratory)) {
    cat("Exploratory: checked convergence was not required.\n")
  }
  if (!is.null(x$bootstrapSummary)) {
    print(x$bootstrapSummary)
  }
  invisible(x)
}

# summary.sfabiecross ----------
#' @rdname summary
#' @section Bounded inefficiency:
#' Bounded summaries report parent and bound coefficients with actual bounded
#' moments, support ranges, KKT checks and integration diagnostics.
#' @export
summary.sfabiecross <- function(
  object,
  grad = FALSE,
  ci = FALSE,
  ...,
  level = 0.95,
  moments = TRUE,
  efficiency = TRUE
) {
  if (length(list(...))) {
    stop("Unused bounded summary arguments.", call. = FALSE)
  }
  for (n in c("grad", "ci", "moments", "efficiency")) {
    .sfa_logical(get(n), n)
  }
  level <- .sfa_level(level)
  se <- .sfa_report_se(object$invHessian, object$inferenceReady)
  out <- utils::modifyList(
    object,
    list(
      call = object$call,
      udist = object$udist,
      Nobs = nobs(object),
      nParm = object$nParm,
      mlLoglik = object$mlLoglik,
      mlRes = .sfa_report_table(
        object$mlParam,
        se$se,
        if (grad) object$gradient else NULL,
        ci,
        level
      ),
      estimatedBound = object$estimatedBound,
      inferenceReady = object$inferenceReady,
      convergenceDiagnostics = object$convergenceDiagnostics,
      accuracy = object$intInfo$accuracy,
      starts = object$startDiagnostics,
      moments = if (moments) {
        predict.sfabiecross(object, type = "moments")
      } else {
        NULL
      },
      bound = predict.sfabiecross(object, type = "bound"),
      likelihoodDomain = .sfa_likelihood_domain(object),
      notes = unique(c(se$notes, .sfa_likelihood_domain(object)$reasons)),
      grid = object$grid
    ),
    keep.null = TRUE
  )
  if (!efficiency && !is.null(out$moments)) {
    out$moments$efficiency_mean <- NULL
  }
  class(out) <- c("summary.sfabiecross", "sfabiecross", "sfacross")
  out
}

# print.summary.sfabiecross ----------
#' @rdname summary
#' @export
print.summary.sfabiecross <- function(
  x,
  digits = max(3, getOption("digits") - 2),
  ...
) {
  cat("Bounded-inefficiency stochastic frontier:", x$udist, "\n")
  .sfa_report_section("Model information")
  cat("Likelihood observations:", nobs(x), "  Parameters:", x$nParm, "\n")
  cat("Bound:", if (x$estimatedBound) "estimated" else "fixed", "\n")
  .sfa_report_section("Maximum likelihood estimates")
  .sfa_report_coefficients(x$mlRes, digits)
  .sfa_report_section("Bounded inefficiency moments")
  cat(
    "Bound range:",
    paste(format(range(x$bound), digits = digits), collapse = " to "),
    "\n"
  )
  if (!is.null(x$moments)) {
    cat("Means of covariate-specific bounded moments:\n")
    print(colMeans(x$moments, na.rm = TRUE), digits = digits)
  }
  .sfa_report_section("Model fit")
  print(
    c(logLik = x$mlLoglik, AIC = ic(x), BIC = ic(x, IC = "BIC")),
    digits = digits
  )
  .sfa_report_section("Estimation diagnostics")
  .sfa_report_field(
    "Likelihood domain",
    x$likelihoodDomain$status %||% "unverified"
  )
  .sfa_report_convergence(x$convergenceDiagnostics, digits)
  cat(
    "Final grid accuracy:",
    if (is.na(x$accuracyPassed)) {
      "not checked"
    } else {
      x$accuracyPassed
    },
    "  Nodes:",
    length(x$grid$log_t),
    "\n"
  )
  if (!isTRUE(x$inferenceReady)) {
    cat(
      "Inspect convergence and integration checks when using Wald inference.\n"
    )
  }
  if (length(x$notes)) {
    cat(paste(x$notes, collapse = " "), "\n")
  }
  .sfa_report_footer(x$mlDate)
  invisible(x)
}
