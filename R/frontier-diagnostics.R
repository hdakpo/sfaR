################################################################################
#
# R functions for the sfaR package
#
################################################################################

# Likelihood-ratio comparisons ----------
#' Likelihood-ratio tests for single stochastic frontiers
#'
#' Compare a fitted frontier with its Gaussian no-inefficiency limit, or compare
#' a restricted frontier with a larger, nested specification.
#' All nineteen families support the Gaussian-null comparison, subject to the
#' parameter-domain and numerical checks below.
#'
#' @param object A fitted ordinary \code{\link{sfacross}} model.
#' @param alternative A larger nested sfacross fit, or `NULL` to test for no
#'   inefficiency.
#'   When supplied, `object` is the restricted model.
#' @param calibration `"auto"`, `"bootstrap"`, `"chisq"`, `"chibar"`, or
#'   `"none"`.
#'   For a one-fit no-inefficiency test, auto uses chi-bar-square calibration
#'   for a registered family when its specification checks pass.
#'   Other specifications use bootstrap calibration.
#'   The registered families and assumptions are described below.
#'   For two-fit comparisons, auto uses chi-squared calibration for regular
#'   finite restrictions and bootstrap for singular or boundary embeddings.
#'   Explicit `"chibar"` is rejected outside its registered scope.
#'   `"none"` returns the statistic with an unavailable p-value;
#'   it does not change the statistic's theoretical null distribution.
#' @param B Number of null bootstrap replications, default 199.
#'   Used only when bootstrap calibration is selected.
#'   With all replications successful, `1 / (B + 1)` is the smallest reported
#'   bootstrap p-value.
#'   Choose `B` for the required resolution and inspect Monte Carlo uncertainty.
#' @param seed Reproducible outer simulation seed.
#'   The caller's random state is restored.
#' @param parallel Use the existing future plan, default `FALSE`.
#'   Requires future.apply and does not change the global plan.
#' @param progress Report completed jobs through progressr, default `FALSE`.
#'   Choose a progressr handler to display a progress bar.
#' @param refitControl Named numerical sfacross controls, such as `method`,
#'   `optimSequence`, `itermax`, `gradtol`, `intRule`, or `Nodes`.
#'   Equations, distributions, parameter bounds, weights and orientation cannot
#'   be changed here.
#' @param checkAccuracy Compare numerical densities with a finer deterministic
#'   quadrature at the final estimates, default `TRUE`.
#' @param accuracyTol Positive absolute tolerance for both the largest
#'   observation log-density difference and the total log-likelihood difference
#'   in that check, default `1e-5`.
#' @param minSuccess Minimum fraction of successful bootstrap refits, default
#'   one.
#'   Lower values explicitly permit a p-value conditional on successful jobs.
#'   Every failed job remains in the returned record.
#' @param refine Automatically refine failed fits on their fitted integration
#'   grid, default `TRUE`.
#'   The recorded objective, score and KKT2 tolerances and parameter bounds are
#'   retained.
#'   Use `FALSE` to disable these conditional attempts.
#' @details
#' LR calibration and simulated LR/RESET comparisons require the shared
#' \code{\link{likelihoodDomain}} check for the reference and refitted models.
#' An unverified domain leaves finite local criteria visible but withholds a
#' calibrated p-value, even when convergence or accuracy checks are disabled.
#' No noise floor or optimizer tolerance is changed automatically.
#'

#' The statistic is twice the unrestricted minus restricted log likelihood.
#' Fits must use identical retained rows, shared data, response expression,
#' orientation and response interpretation, with unit weights on every row.
#' Floating-point roundoff from normalizing equal weights is allowed.
#' These tests assume independent observations.
#' They do not account for earlier selection of the distribution or regressors.
#'
#' With one fit, the null retains the frontier and noise equations.
#' With no coefficient bounds, constant noise gives OLS coefficients and the
#' maximum-likelihood variance,
#' rather than the residual-degrees-of-freedom estimate.
#' Heteroscedastic noise is estimated by Gaussian ML with the original `vhet`.
#' The Gaussian null retains declared frontier and noise coefficient bounds.
#' Its convergence check uses the feasible projected score when bounds bind.
#' The model must admit zero inefficiency in its closure.
#' This implementation checks for a constant in the scale design, or the
#' location design for lognormal inefficiency.
#' The corresponding constant shift must be unbounded toward zero inefficiency.
#' Normal location parameters must also admit zero for the checked closure.
#' Zero inefficiency is generally a boundary with unidentified nuisance
#' parameters, so ordinary degrees-of-freedom subtraction is inappropriate.
#' The registered constant-scale families are half-normal, exponential,
#' Rayleigh, generalized exponential, Lindley, uniform, weighted exponential
#' and truncated skewed Laplace.
#' Their asymptotic reference is a half-and-half mixture of a point mass at zero
#' and a chi-squared distribution with one degree of freedom.
#' For exponential inefficiency, `sigma_u` is both the mean and standard
#' deviation, so the no-inefficiency null has `sigma_u = 0`.
#' Generalized exponential here has its exponentiated shape fixed at two.
#' After profiling the frontier intercept and total variance, seven families
#' have the same one-sided third-order skewness departure.
#' Lindley's changing mixture approaches the exponential distribution locally.
#' Weighted exponential and truncated skewed Laplace retain this same score
#' direction uniformly over their compactified shape ranges.
#' Uniform inefficiency instead has a one-sided fourth-order negative-kurtosis
#' departure, giving the same mixture with a different local scale rate.
#' The technical appendix develops these profiled likelihood arguments.
#' Their assumptions include independent correctly specified observations,
#' a regular fixed design, positive null noise variance and consistent
#' maximization of the likelihood over its declared domain.
#' Numerical checks and null simulations assess implementation and finite-sample
#' behavior;
#' they do not prove global maximization for a particular fit.
#' Lee (1993) treats the classical half-normal singular-information problem.
#' Stata's frontier manual also documents the mixture for ordinary exponential
#' inefficiency.
#' For a positive statistic `d`, its p-value is
#' `0.5 * pchisq(d, 1, lower.tail = FALSE)`.
#' A zero statistic has p-value one.
#' The 5 percent critical value is `qchisq(0.9, 1)`.
#' Registration requires one nonzero constant column in each of `uhet` and
#' `vhet`, a free constant direction in the frontier design and unbounded
#' optimizer coordinates.
#' Constant columns need not be named `(Intercept)`.
#' Other inefficiency laws, nonconstant variance equations, a frontier without
#' a constant direction, and finite coefficient boxes are outside this analytic
#' registration.
#' This is a conservative implementation scope, not a claim that every omitted
#' case lacks an asymptotic result.
#' No universal mixture is inferred by counting parameters that disappear under
#' the no-inefficiency null.
#'
#' Bootstrap samples come from the restricted Gaussian model.
#' Both the Gaussian and frontier models are re-estimated on each sample.
#' The Gaussian limit is included explicitly as a candidate in the alternative
#' closure, permitting an LR statistic of zero without requiring an invertible
#' interior frontier Hessian.
#' Each refinement stage allows at most two attempts of 200 iterations on the
#' fitted criterion.
#' Newton's method is used without finite coefficient bounds;
#' bounded fits use `nlminb` with the recorded bounds.
#' A checked Newton correction may supply the next start when the likelihood
#' changes at floating-point precision but the score still exceeds `gradtol`.
#' It must reduce the score and respect the original objective tolerance.
#' It cannot replace the final test-specific convergence checks.
#' Gaussian-boundary LR verification retains its optimizer, projected-score
#' and feasibility checks, including the explicit Gaussian closure candidate.
#' It does not impose an invertible full native information matrix on fits
#' approaching that boundary.
#' Unresolved failures still withhold the p-value.
#'
#' The Gaussian null keeps its existing numerical criteria: objective tolerance
#' `1e-12` and maximum projected score strictly below `1e-4`.
#' If needed, it receives up to two bounded or unbounded `nlminb` retries using
#' those same criteria.
#' Its refinement record identifies these null-model settings separately from
#' the fitted frontier controls.
#'
#' With two fits, the shared registry supports finite embeddings between
#' distributions, as listed by \code{\link{nestingSFA}}, and nested equations
#' within one distribution and scaling specification.
#' Scale transformations and restrictions on location, shape and scaling
#' parameters are applied on the package's native estimation coordinates.
#' Predictor-space containment, full restricted-model embedding rank, local
#' feasibility within the recorded optimizer and kernel bounds, and the exact
#' embedded observation likelihood are checked before a test is reported.
#' A finite fitted point is not sufficient when the declared likelihood domain
#' permits an unbounded zero-noise singularity.
#' Gamma shapes below one, Weibull shapes below one, Nakagami shapes below
#' one-half, generalized-gamma `d` below one and beta-exponential `a` below one
#' give singular prior densities at zero.
#' With a free frontier intercept, a vanishing noise variance can then make
#' the unrestricted likelihood unbounded at a support observation.
#' These domains require a declared positive noise-variance floor, unless
#' recorded shape bounds exclude the singular endpoint behavior.
#' Lognormal and GB2 comparisons conservatively require the positive-noise
#' condition because of additional joint scale/shape collapse directions.
#' For heterogeneous noise, the full coefficient box must give a finite lower
#' bound for every retained log-variance predictor.
#' A noise bound is never added silently.
#' Declare it in each model's bounded optimizer stages, using the corresponding
#' native coefficient positions.
#' Results retain finite local criteria but withhold inference when this
#' sufficient domain check fails, including for a one-fit Gaussian-null test.
#' `domainChecks` explains the condition.
#' These guards do not establish global uniqueness or rule out every possible
#' degeneracy in an arbitrary model specification.
#'
#' Numeric bounds must admit the embedded null;
#' theoretical family nesting does not override those bounds.
#' No mapped coefficient is silently clipped to make it feasible.
#' If the initial embedded density check fails numerically, the comparison
#' retries numerical fits by DE with the mapped null as a full-model start.
#' An explicitly requested non-DE rule is preserved and instead gives an error.
#' The original full-model parameters remain an additional search start, and
#' `integrationFallback` records the changed rules and refitting conditions.
#' Any reported LR then concerns the returned reference fits.
#' A failed retry still prevents the comparison.
#' Requested final accuracy checks allow up to two quadrature refits.
#' Gaussian orders are doubled, while DE halves its spacing and extends the
#' window.
#' The ordinary optimizer then refits that explicitly finer DE likelihood.
#' These attempts are stored in `accuracyRefits`.
#' A remaining accuracy failure still withholds inference.
#'
#' Chi-squared calibration requires regular interior estimates and a regular
#' embedded null under correct specification and identification.
#' The parameter-count difference is used only after the embedding rank check.
#' Half-normal within folded-normal is singular at zero location.
#' Exponential within beta-exponential is also singular because the beta rate
#' shape and scale confound under `a = 1`.
#' These pairs use bootstrap by default and reject `calibration = "chisq"`.
#' They retain a nominal parameter-count difference as metadata, without
#' labeling it as chi-squared degrees of freedom.
#'
#' Bootstrap samples come from the fitted restricted model.
#' Both models are re-estimated on each sample, and the exact null mapping is
#' rebuilt for its newly fitted parameters.
#' The larger model is fitted from its saved and embedded null starts.
#' Singular cases add displaced folded-location or beta-shape profiles to
#' search beyond flat native null coordinates.
#' Starts, captured conditions, selected attempts and failures are retained.
#' A higher unverified criterion prevents a lower verified fit from supplying
#' a p-value.
#' Regular restricted-model checks remain required for the observed sample.
#' Bootstrap refits may attain declared constraints when their feasible score
#' and curvature checks pass.
#' Failed observed and bootstrap fits use the same shared refinement policy,
#' with their test-specific checks retained.
#' Unlike the earlier stationary restart, it does not change objective
#' tolerances.
#' At a registered singular alternative, finite feasible stationary fits do not
#' need an invertible full native Hessian for this bootstrap LR calculation.
#' This relaxation does not apply to chi-squared inference or to arbitrary
#' unrelated optimizer failures.
#' The bootstrap depends on the specified null, the fitted numerical domains
#' and successful optimization;
#' it is not a universal correction for nonidentification or misspecification.
#'
#' Recognized distribution limits are reported separately by `nestingSFA()`.
#' They are rejected as two-fit LR comparisons because an infinite parameter
#' cannot be embedded exactly in the current finite numerical model.
#' A shared fixed-shape intersection also does not establish family nesting.
#'
#' Stored data and trained transformation bases are used for refitting.
#' Initialization and optimizer output are captured in job records.
#' Original fitted objects are never modified.
#' Simulated-likelihood reference fits are re-estimated by DE quadrature before
#' a diagnostic is calculated.
#' An explicit deterministic `intRule` may override that choice.
#' This prevents row deletion or simulation from reassigning observation draw
#' streams, and the returned reference fits identify the criterion used.
#' Finer-grid checks assess numerical sensitivity, not a global optimum.
#'
#' @return An object inheriting `sfaDiagnostic` and `htest`, with the statistic,
#' p-value, reference distribution, reasons for unavailable inference, reference
#' fits, accuracy records and any bootstrap job diagnostics.
#' Two-fit results also contain `nesting`, including the mapping Jacobian,
#' rank, nominal restrictions, null geometry, density check and calibration,
#' and the larger model's attempted starts.
#' A computable statistic is retained when a p-value is unavailable.
#'
#' @section Calibration and refinement records:
#' `calibrationRequested` records the one-fit request, while `calibration` names
#' the reference actually used.
#' `chiBarSquare` records analytic eligibility and its reasons.
#' For a supported model it includes mixture weights, component degrees of
#' freedom and critical values.
#' Its `id` identifies the family-specific constant-scale registration.
#' `localOrder` is four for uniform and three for the other registered families.
#' This is the order of the first surviving cumulant, not chi-squared degrees
#' of freedom.
#' `departure` is `negative_kurtosis` for uniform and `oriented_skewness`
#' otherwise.
#' Unsupported models do not receive mixture weights.
#' `refinement` stores observed-fit attempt histories;
#' bootstrap jobs retain their corresponding histories as well.
#' Two-fit histories distinguish initial and finer-grid refinement and the
#' selected larger-model search.
#' Each history records controls, starting and final coefficients, likelihoods,
#' convergence checks, captured conditions and the selected attempt.
#' A higher unverified alternative criterion still prevents inference from a
#' lower verified point.
#' Final integration checks are repeated after accepted refinement.
#' Original fitted objects are unchanged.
#'
#' @references
#' Coelli, T.J. (1995). Estimators and hypothesis tests for a stochastic
#' frontier function: A Monte Carlo analysis.
#' \emph{Journal of Productivity Analysis}, \bold{6}, 247--268.
#'
#' Lee, L.-F. (1993).
#' Asymptotic distribution of the maximum likelihood estimator for a stochastic
#' frontier function model with a singular information matrix.
#' \emph{Econometric Theory}, \bold{9}, 413--430.
#'
#' Kodde, D.A., and Palm, F.C. (1986).
#' Wald criteria for jointly testing equality and inequality restrictions.
#' \emph{Econometrica}, \bold{54}, 1243--1248.
#'
#' StataCorp.
#' \emph{Stata Base Reference Manual}, frontier: Stochastic frontier models,
#' pp. 6--8.
#' \url{https://www.stata.com/manuals/rfrontier.pdf}.
#'
#' @seealso \code{\link{nestingSFA}}, \code{\link{resettestSFA}},
#'   \code{\link{vuongtestSFA}},
#'   \code{\link{influence.sfacross}}
#' @examples
#' \dontrun{
#' fit <- sfacross(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil)
#' lrtestSFA(fit)
#' lrtestSFA(fit, calibration = "chibar")
#' exp_fit <- update(fit, udist = "exponential")
#' lrtestSFA(exp_fit)
#' lrtestSFA(exp_fit, calibration = "chibar")
#' ray_fit <- update(fit, udist = "rayleigh")
#' ray_lr <- lrtestSFA(ray_fit)
#' ray_lr$chiBarSquare
#' lrtestSFA(fit, calibration = "bootstrap", B = 999)
#' larger <- update(fit, formula = . ~ . + I(log(AREA)^2))
#' lrtestSFA(fit, larger)
#' future::plan(future::multisession, workers = 2)
#' progressr::handlers("txtprogressbar")
#' lrtestSFA(fit, calibration = "bootstrap", B = 999,
#'           parallel = TRUE, progress = TRUE)
#' future::plan(future::sequential)
#' }
#' @export
lrtestSFA <- function(
  object,
  alternative = NULL,
  calibration = c("auto", "bootstrap", "chisq", "chibar", "none"),
  B = 199L,
  seed = 12345L,
  parallel = FALSE,
  progress = FALSE,
  refitControl = list(),
  checkAccuracy = TRUE,
  accuracyTol = 1e-5,
  minSuccess = 1,
  refine = TRUE
) {
  calibration <- match.arg(calibration)
  requestedCalibration <- calibration
  .sfa_logical(refine, "refine")
  control <- .sfa_diag_control(refitControl)
  B <- .sfa_number(B, "B", 1, integer = TRUE)
  minSuccess <- .sfa_number(minSuccess, "minSuccess", 0, 1, strict = TRUE)
  accuracyTol <- .sfa_number(accuracyTol, "accuracyTol", 0, strict = TRUE)
  .sfa_logical(checkAccuracy, "checkAccuracy")
  .sfa_logical(parallel, "parallel")
  .sfa_logical(progress, "progress")
  if (!is.null(alternative) && calibration == "chibar") {
    stop(
      "Chi-bar-square calibration is registered only for supported one-fit no-inefficiency tests.",
      call. = FALSE
    )
  }
  if (!is.null(alternative)) {
    .sfa_diag_pair(object, alternative)
  }
  a <- .sfa_diag_prepare(object, control)
  if (!is.null(alternative)) {
    b <- .sfa_diag_prepare(alternative, control)
    return(.sfa_nest_lr(
      a,
      b,
      calibration,
      B,
      seed,
      parallel,
      progress,
      control,
      checkAccuracy,
      accuracyTol,
      minSuccess,
      refine
    ))
  }
  b <- a
  mixture <- .sfa_diag_chibar(b)
  if (calibration == "chibar" && !mixture$supported) {
    stop(
      "Chi-bar-square calibration is not supported: ",
      paste(mixture$reasons, collapse = " "),
      " Use 'auto', 'bootstrap' or 'none'.",
      call. = FALSE
    )
  }
  if (calibration == "auto") {
    calibration <- if (mixture$supported) "chibar" else "bootstrap"
  }
  if (calibration == "chisq") {
    stop(
      paste0(
        "No-inefficiency tests require boundary calibration; ",
        "use 'auto', 'bootstrap', 'none', or 'chibar' for a registered case."
      ),
      call. = FALSE
    )
  }
  if (!.sfa_diag_zero_closure(b)) {
    stop(
      "The checked specification does not admit the Gaussian limit.",
      call. = FALSE
    )
  }
  null <- .sfa_diag_gaussian(a, refine = refine)
  domain <- .sfa_nest_domain(b)
  initialAlternative <- b$mlLoglik
  refined <- .sfa_diag_refine(
    b,
    enabled = refine && domain$passed,
    check = function(f) {
      if (.sfa_diag_boundary_ok(f, null, accuracyTol)) {
        character()
      } else {
        "The alternative did not pass the boundary-aware convergence check."
      }
    },
    scope = "Gaussian-boundary LR"
  )
  b <- refined$fit
  a <- b
  raw <- 2 * (b$mlLoglik - null$logLik)
  statistic <- max(0, raw)
  accuracy <- list(
    alternative = .sfa_diag_accuracy(b, checkAccuracy, accuracyTol)
  )
  domain <- .sfa_likelihood_domain(b)
  reasons <- c(
    domain$reasons,
    if (!null$success) "The Gaussian null did not converge.",
    if (!.sfa_diag_boundary_ok(b, null, accuracyTol)) {
      "The alternative did not pass the boundary-aware convergence check."
    }
  )
  seen <- c(
    initialAlternative,
    vapply(
      refined$history$attempts,
      function(z) z$logLik %||% NA_real_,
      numeric(1)
    )
  )
  if (any(seen > b$mlLoglik + accuracyTol, na.rm = TRUE)) {
    reasons <- c(reasons, "A higher alternative criterion remains unverified.")
  }
  if (!accuracy$alternative$passed) {
    reasons <- c(
      reasons,
      "Final diagnostic quadrature sensitivity is too large."
    )
  }
  p <- NA_real_
  boot <- NULL
  if (!length(reasons) && calibration == "chibar") {
    p <- .sfa_diag_chibar_tail(statistic)
  }
  if (!length(reasons) && calibration == "bootstrap") {
    worker <- function(i) {
      .sfa_diag_capture({
        data <- a$modelData
        data$.sfa_boot_response <- stats::rnorm(nrow(data), null$mean, null$sd)
        trial <- .sfa_diag_zero_fit(b, data, control, accuracyTol, refine)
        full <- trial$fit
        g <- trial$null
        if (
          !g$success ||
            !.sfa_diag_boundary_ok(full, g, accuracyTol) ||
            trial$higherUnverified
        ) {
          .sfa_diag_failure(
            "A simulated Gaussian/frontier comparison did not converge.",
            convergence = full$convergenceDiagnostics,
            null = g,
            attempts = trial$attempts,
            refinement = trial$refinement
          )
        }
        checked <- .sfa_diag_accuracy(full, checkAccuracy, accuracyTol)
        if (!checked$passed) {
          .sfa_diag_failure(
            "A simulated comparison failed its final accuracy check.",
            full = checked,
            refinement = trial$refinement
          )
        }
        list(
          statistic = max(0, 2 * (full$mlLoglik - g$logLik)),
          convergence = full$convergenceDiagnostics,
          restrictedConvergence = g$success,
          accuracy = list(full = checked, restricted = list(passed = TRUE)),
          notes = attr(full, "diagnosticRefit"),
          attempts = trial$attempts,
          refinement = trial$refinement
        )
      })
    }
    environment(worker) <- list2env(
      list(
        a = a,
        b = b,
        null = null,
        control = control,
        accuracyTol = accuracyTol,
        checkAccuracy = checkAccuracy,
        refine = refine
      ),
      parent = asNamespace("sfaR")
    )
    jobs <- .sfa_execute(as.list(seq_len(B)), worker, seed, parallel, progress)
    boot <- .sfa_diag_boot_report(jobs, statistic, minSuccess, accuracyTol)
    p <- boot$p.value
    if (!is.finite(p)) {
      reasons <- c(
        reasons,
        "Too few bootstrap refits passed; inspect the job records."
      )
    }
  }
  reported <- if (domain$passed) {
    c(LR = statistic)
  } else {
    c(`2*Delta logLik` = raw)
  }
  .sfa_diag_result(
    reported,
    p,
    "LR test of no inefficiency",
    a$udist,
    reasons = reasons,
    calibration = calibration,
    calibrationRequested = requestedCalibration,
    chiBarSquare = mixture,
    refinement = list(
      restricted = null$refinement,
      alternative = refined$history
    ),
    refine = refine,
    bootstrap = boot,
    accuracy = accuracy,
    domainChecks = list(alternative = domain),
    rawStatistic = raw,
    boundaryCandidate = raw <= 0,
    reference = null$method,
    fits = list(restricted = null, alternative = b)
  )
}

#' @rdname lrtestSFA
#' @param ...
#' For the lmtest method, at most one larger nested sfacross fit.
#'   Other arguments must be named.
#' @exportS3Method lmtest::lrtest
lrtest.sfacross <- function(
  object,
  ...,
  calibration = "auto",
  B = 199L,
  seed = 12345L,
  parallel = FALSE,
  progress = FALSE,
  refitControl = list(),
  checkAccuracy = TRUE,
  accuracyTol = 1e-5,
  minSuccess = 1,
  refine = TRUE
) {
  dots <- list(...)
  if (
    length(dots) > 1L ||
      (length(dots) &&
        !inherits(dots[[1L]], "sfacross"))
  ) {
    stop("Supply at most one larger nested sfacross fit.", call. = FALSE)
  }
  lrtestSFA(
    object,
    if (length(dots)) dots[[1L]] else NULL,
    calibration,
    B,
    seed,
    parallel,
    progress,
    refitControl,
    checkAccuracy,
    accuracyTol,
    minSuccess,
    refine
  )
}

# RESET specification checks ----------

#' RESET tests for a stochastic frontier
#'
#' Add powers of the fitted structural frontier and compare the enlarged model
#' with the original specification by a likelihood-ratio test.
#' The inefficiency family and its location, scale and noise equations are
#' retained for all nineteen distributions.
#' @inheritParams lrtestSFA
#' @param power Distinct integer powers of the fitted frontier, each at least
#'   two, default `2:3`.
#' @details
#' The index is \eqn{\mathbf{x}_i'\widehat{\boldsymbol{\beta}}}, rather than a
#' prior response mean that may fail to exist for heavy-tailed inefficiency.
#' Uncentered scaling, projection on the existing frontier design and QR
#' factorization improve conditioning without changing the added column space.
#' Redundant powers are removed and the effective rank determines the degrees
#' of freedom.
#' The fitted index stays fixed within each restricted/augmented comparison.
#' Zero coefficients for the added terms embed the restricted starting point.
#' Under bootstrap calibration, the restricted model is re-estimated and its
#' powers are rebuilt separately for each simulated response.
#' Auto calibration uses a regular interior chi-squared reference.
#' Chi-bar-square calibration is not registered for this equality-restriction
#' test.
#' The restricted fit is refined before constructing its fitted-index powers.
#' The enlarged fit and bootstrap comparisons use the same unchanged-tolerance
#' refinement policy as `lrtestSFA()`.
#' `refine = FALSE` disables those conditional attempts.
#' `calibration = "none"` still returns the statistic without a p-value.
#' The test concerns the frontier functional form conditional on the specified
#' error distributions and does not isolate a unique source of misspecification.
#' @return An `sfaDiagnostic`/`htest` result with effective rank, requested
#' powers, reference fits, captured refitting messages and accuracy records.
#' Bootstrap results retain every replication, including failures.
#' `resetIndexCoefficients` records the coefficients used to build the powers.
#' `refinement$indexReference` records any refinement before that construction.
#' The returned comparison fits are the actual fits used for the reported
#' likelihood difference.
#' @references
#' Ramsey, J.B. (1969).
#' Tests for specification errors in classical linear
#' least-squares regression analysis.
#' \emph{Journal of the Royal Statistical Society, Series B},
#' \bold{31}, 350--371.
#' @seealso \code{\link{lrtestSFA}}, \code{\link{sfacross}}
#' @examples
#' \dontrun{
#' fit <- sfacross(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil)
#' resettestSFA(fit, power = 2:3)
#' resettestSFA(fit, calibration = "bootstrap", B = 999,
#'              parallel = TRUE, progress = TRUE)
#' }
#' @export
resettestSFA <- function(
  object,
  power = 2:3,
  calibration = c("auto", "bootstrap", "chisq", "chibar", "none"),
  B = 199L,
  seed = 12345L,
  parallel = FALSE,
  progress = FALSE,
  refitControl = list(),
  checkAccuracy = TRUE,
  accuracyTol = 1e-5,
  minSuccess = 1,
  refine = TRUE
) {
  if (
    !is.numeric(power) ||
      !length(power) ||
      any(!is.finite(power)) ||
      any(power < 2 | power != floor(power)) ||
      anyDuplicated(power)
  ) {
    stop(
      "'power' must contain distinct finite integers of at least two.",
      call. = FALSE
    )
  }
  calibration <- match.arg(calibration)
  .sfa_logical(refine, "refine")
  if (calibration == "chibar") {
    stop(
      "RESET uses chi-squared or bootstrap calibration; chi-bar-square is not registered for this test.",
      call. = FALSE
    )
  }
  if (calibration == "auto") {
    calibration <- "chisq"
  }
  B <- .sfa_number(B, "B", 1, integer = TRUE)
  minSuccess <- .sfa_number(minSuccess, "minSuccess", 0, 1, strict = TRUE)
  .sfa_logical(parallel, "parallel")
  .sfa_logical(progress, "progress")
  control <- .sfa_diag_control(refitControl)
  a <- .sfa_diag_prepare(object, control)
  indexed <- .sfa_diag_refine(a, refine)
  a <- indexed$fit
  setup <- .sfa_diag_reset_design(a, power)
  b <- .sfa_diag_refit(
    a,
    setup$data,
    control,
    list(formula = setup$formula, start = setup$start)
  )
  # The added columns belong to the same fixed design as the restricted fit.
  restricted <- a
  restricted$modelData <- setup$data
  test <- lrtestSFA(
    restricted,
    b,
    calibration = if (calibration == "bootstrap") {
      "none"
    } else {
      calibration
    },
    checkAccuracy = checkAccuracy,
    accuracyTol = accuracyTol,
    refine = refine
  )
  test$method <- "Frontier RESET likelihood-ratio test"
  test$powers <- power
  test$effectiveRank <- setup$df
  test$calibration <- calibration
  test$refinement$indexReference <- indexed$history
  test$resetIndexCoefficients <- a$mlParam
  if (calibration == "bootstrap" && !length(test$reasons)) {
    worker <- function(i) {
      .sfa_diag_capture({
        data <- .sfa_parametric_data(a)
        fit <- .sfa_diag_refit(a, data, control)
        refined <- .sfa_diag_refine(fit, refine)
        fit <- refined$fit
        if (length(.sfa_diag_reasons(fit))) {
          .sfa_diag_failure(
            "The simulated restricted RESET fit did not converge.",
            convergence = fit$convergenceDiagnostics,
            notes = attr(fit, "diagnosticRefit"),
            refinement = refined$history
          )
        }
        result <- resettestSFA(
          fit,
          power = power,
          calibration = "none",
          checkAccuracy = checkAccuracy,
          accuracyTol = accuracyTol,
          refine = refine
        )
        if (length(result$reasons) || result$effectiveRank != setup$df) {
          .sfa_diag_failure(
            "The simulated RESET comparison failed its rank or fit checks.",
            reasons = result$reasons,
            rank = result$effectiveRank,
            convergence = result$fits$alternative$convergenceDiagnostics,
            accuracy = result$accuracy
          )
        }
        list(
          statistic = unname(result$statistic),
          convergence = fit$convergenceDiagnostics,
          accuracy = result$accuracy,
          refinement = list(
            restricted = refined$history,
            comparison = result$refinement
          )
        )
      })
    }
    environment(worker) <- list2env(
      list(
        a = a,
        power = power,
        setup = setup,
        control = control,
        checkAccuracy = checkAccuracy,
        accuracyTol = accuracyTol,
        refine = refine
      ),
      parent = asNamespace("sfaR")
    )
    jobs <- .sfa_execute(as.list(seq_len(B)), worker, seed, parallel, progress)
    test$bootstrap <- .sfa_diag_boot_report(
      jobs,
      unname(test$statistic),
      minSuccess,
      accuracyTol
    )
    test$p.value <- test$bootstrap$p.value
    test$available <- is.finite(test$p.value)
    if (!test$available) {
      test$reasons <-
        "Too few bootstrap refits passed; inspect the job records."
    }
  }
  test
}

# Vuong likelihood comparisons ----------

#' Compare distinguishable single-frontier likelihoods
#'
#' Assess distinguishability before comparing the average observation
#' log-likelihood difference between two sfacross specifications.
#' The calculation supports all nineteen distributions under regular interior
#' ML assumptions.
#' @inheritParams lrtestSFA
#' @param alternative A second sfacross fit on the same response and rows.
#' @param correction `"none"` (default), `"AIC"`, or `"BIC"`.
#'   AIC subtracts the parameter-count difference from the log-likelihood
#'   difference;
#'   BIC subtracts half that difference times the log sample size.
#' @param alpha Significance level for the distinguishability gate, default
#'   `0.05`.
#' @param draws Number of Monte Carlo draws for the weighted chi-squared
#'   distinguishability reference, default 9999.
#' @details
#' Let \eqn{d_i=\log f_i(y_i)-\log g_i(y_i)} and
#' \eqn{\widehat\omega^2=n^{-1}\sum_i(d_i-\bar d)^2}.
#' The distinguishability statistic is \eqn{n\widehat\omega^2}.
#' Its reference distribution is a weighted sum of independent chi-squared
#' variables with one degree of freedom, with weights equal to squared Vuong
#' eigenvalues.
#' The calculation uses aligned observation scores and the actual observed
#' log-likelihood Hessians, even when the fitted covariance used BHHH or a
#' sandwich adjustment.
#' A symmetric similarity transformation avoids discarding complex numerical
#' eigenvalues from a nonsymmetric matrix.
#' The simulated tail probability, seed and Monte Carlo standard error are
#' returned.
#'
#' When distinguishability is supported, the signed statistic is
#' \eqn{\sum_i d_i/\sqrt{n\widehat\omega^2}}, with any selected penalty
#' subtracted from the numerator.
#' Positive values favor `object` and negative values favor `alternative`.
#' Two-sided and directional normal-reference p-values are returned.
#' A failed distinguishability gate leaves the directional p-values unavailable.
#' Recognized nesting relationships use the same registry as `lrtestSFA()`.
#' Their directional normal p-values are withheld.
#' Finite supported mappings are directed to the LR interface.
#' Limiting relationships still require their own boundary theory.
#' Related families are flagged because different labels do not imply disjoint
#' density classes.
#' Unknown overlap is handled by the distinguishability gate, conditional on
#' the regularity assumptions.
#'
#' Independence, identification, interior curvature and finite population
#' variance of the log-density difference are required.
#' Finite sample values cannot verify the last condition, particularly in
#' comparisons between heavy- and light-tailed families.
#' This function does not implement a singular, boundary or class-number test.
#' Simulated-likelihood fits are first refitted by deterministic quadrature.
#' Both final densities are checked on finer grids when requested.
#' Parallel execution concerns the weighted chi-squared simulation batches.
#'
#' @return An `sfaDiagnostic`/`htest` result with a signed statistic,
#' distinguishability result, eigenvalues, log-density differences, correction,
#' reference fits and availability reasons.
#' @references
#' Vuong, Q.H. (1989).
#' Likelihood ratio tests for model selection and
#' non-nested hypotheses.
#' \emph{Econometrica}, \bold{57}, 307--333.
#' \doi{10.2307/1912557}.
#'
#' Lai, H.P. and Huang, C.J. (2010).
#' Likelihood ratio tests for model selection
#' of stochastic frontier models.
#' \emph{Journal of Productivity Analysis}, \bold{34}, 3--13.
#' \doi{10.1007/s11123-009-0160-8}.
#' @seealso \code{\link{lrtestSFA}}, \code{\link{sfacrossMany}}
#' @examples
#' \dontrun{
#' a <- sfacross(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil,
#'                udist = "hnormal")
#' b <- sfacross(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil,
#'                udist = "exponential")
#' vuongtestSFA(a, b, correction = "BIC")
#' }
#' @export
vuongtestSFA <- function(
  object,
  alternative,
  correction = c("none", "AIC", "BIC"),
  alpha = .05,
  draws = 9999L,
  seed = 12345L,
  parallel = FALSE,
  progress = FALSE,
  refitControl = list(),
  checkAccuracy = TRUE,
  accuracyTol = 1e-5
) {
  correction <- match.arg(correction)
  alpha <- .sfa_number(alpha, "alpha", 0, 1, strict = TRUE)
  if (alpha >= 1) {
    stop("'alpha' must be less than one.", call. = FALSE)
  }
  draws <- .sfa_number(draws, "draws", 1, integer = TRUE)
  .sfa_logical(parallel, "parallel")
  .sfa_logical(progress, "progress")
  .sfa_diag_pair(object, alternative)
  control <- .sfa_diag_control(refitControl)
  a <- .sfa_diag_prepare(object, control)
  b <- .sfa_diag_prepare(alternative, control)
  relationship <- .sfa_diag_relationship(a, b)
  domains <- list(first = .sfa_nest_domain(a), second = .sfa_nest_domain(b))
  reasons <- c(
    .sfa_diag_reasons(a),
    .sfa_diag_reasons(b),
    unlist(lapply(domains, function(x) x$reasons))
  )
  accuracy <- list(
    first = .sfa_diag_accuracy(a, checkAccuracy, accuracyTol),
    second = .sfa_diag_accuracy(b, checkAccuracy, accuracyTol)
  )
  if (any(!vapply(accuracy, function(z) isTRUE(z$passed), logical(1)))) {
    reasons <- c(
      reasons,
      "Final diagnostic quadrature sensitivity is too large."
    )
  }
  d <- as.numeric(
    predict(a, type = "log_density") -
      predict(b, type = "log_density")
  )
  if (any(!is.finite(d))) {
    stop("Observation log-density differences must be finite.", call. = FALSE)
  }
  n <- length(d)
  omega2 <- mean((d - mean(d))^2)
  penalty <- switch(
    correction,
    none = 0,
    AIC = a$nParm - b$nParm,
    BIC = (a$nParm - b$nParm) * log(n) / 2
  )
  z <- if (omega2 > 0) (sum(d) - penalty) / sqrt(n * omega2) else NA_real_
  distinguish <- list(
    statistic = n * omega2,
    p.value = NA_real_,
    mcse = NA_real_,
    draws = draws,
    seed = seed,
    supported = FALSE
  )
  weights <- numeric()
  if (!length(reasons)) {
    attempt <- .sfa_capture_job(.sfa_diag_vuong_weights(a, b))
    if (!is.null(attempt$error)) {
      reasons <- c(reasons, attempt$error)
    } else {
      weights <- attempt$value^2
      observed <- n * omega2
      batches <- split(seq_len(draws), ceiling(seq_len(draws) / 1000L))
      worker <- function(i) {
        value <- drop(
          matrix(
            stats::rchisq(length(i) * length(weights), 1),
            nrow = length(i)
          ) %*%
            weights
        )
        sum(value >= observed)
      }
      environment(worker) <- list2env(
        list(weights = weights, observed = observed),
        parent = asNamespace("sfaR")
      )
      counts <- .sfa_execute(batches, worker, seed, parallel, progress)
      distinguish$p.value <- (1 + sum(unlist(counts))) / (draws + 1)
      distinguish$mcse <- sqrt(
        distinguish$p.value *
          (1 - distinguish$p.value) /
          (draws + 1)
      )
      distinguish$supported <- distinguish$p.value < alpha
      if (!distinguish$supported) {
        reasons <- c(reasons, "The models were not distinguishable at 'alpha'.")
      }
    }
  }
  if (startsWith(relationship, "nested")) {
    reasons <- c(
      reasons,
      paste0(
        "These specifications have a nesting relation; ",
        "use an LR test with the appropriate restrictions and calibration. ",
        "lrtestSFA() supports only its documented mappings."
      )
    )
  }
  if (relationship == "limiting_relation") {
    reasons <- c(
      reasons,
      paste0(
        "A limiting distribution relationship is registered; ",
        "no directional normal comparison is supplied for this boundary case."
      )
    )
  }
  if (!is.finite(z)) {
    reasons <- c(
      reasons,
      "The log-density difference has zero sample variance."
    )
  }
  p <- if (!length(reasons)) 2 * stats::pnorm(-abs(z)) else NA_real_
  directional <- if (is.finite(p)) {
    c(first = stats::pnorm(z, lower.tail = FALSE), second = stats::pnorm(z))
  } else {
    c(first = NA_real_, second = NA_real_)
  }
  result <- .sfa_diag_result(
    c(z = z),
    p,
    "Vuong frontier likelihood comparison",
    paste(a$udist, "versus", b$udist),
    reasons = reasons,
    distinguishability = distinguish,
    eigenvalueSquares = weights,
    domainChecks = domains,
    directional = directional,
    correction = correction,
    penalty = penalty,
    logDensityDifference = stats::setNames(d, rownames(a$modelData)),
    omegaSquared = omega2,
    relationship = relationship,
    accuracy = accuracy,
    fits = list(first = a, second = b),
    assumptions = "Independent observations and finite population log-ratio variance"
  )
  result$alternative <- "the models differ in expected log likelihood"
  result
}

# Exact observation-deletion influence ----------

#' Pseudo-Cook distances and deletion influence for a stochastic frontier
#'
#' Refit a single frontier after deleting each requested observation, then
#' evaluate the change in frontier predictions or efficiency on the unchanged
#' original sample, including the deleted row.
#' @name influence.sfacross
#' @param model A fitted ordinary \code{\link{sfacross}} model.
#' @param target `"frontier"` (default), `"efficiencies"`, or `"response"`.
#'   `"predict"` is accepted as an alias for `"frontier"`.
#' @param statistic Efficiency column to compare, or `NULL` for `teBC`
#'   (`teBC1` for the uniform family) in a logged model.
#'   Additive models use `teU` (`teU1` for the uniform family).
#'   It is used only with `target = "efficiencies"`.
#' @param cases Retained-row positions to delete, or `NULL` for every row.
#'   Rows not requested receive unavailable distances, not zero.
#' @inheritParams lrtestSFA
#' @param ...
#' Unused arguments are rejected.
#' @details
#' For structural-frontier predictions, the pseudo-Cook distance is
#' \deqn{D_i=\frac{\sum_j(\widehat f_j-\widehat f_{j(-i)})^2}
#' {p_x s_e^2},\qquad
#' s_e^2=\frac{\sum_j(\widehat e_j-\overline{\widehat e})^2}{n-p_x},}
#' where \eqn{p_x} is the number of frontier coefficients.
#' For efficiencies or response means, the denominator is \eqn{p_x} times the
#' sample variance of the original target, using divisor \eqn{n-1}.
#' The frontier and efficiency definitions reproduce the normalization used by
#' the frontier package for compatible specifications.
#' The response-mean extension is available only when that mean exists.
#' No universal Cook-distance reference cutoff is imposed.
#'
#' All nineteen inefficiency families are supported.
#' Stored training bases and original factor levels are preserved.
#' A deletion that loses identification, fails convergence or fails a requested
#' finer-grid check receives an unavailable distance with an explanation.
#' The full fit must pass convergence and curvature checks.
#' Failed reference and deletion fits are refined automatically when their
#' recorded controls and bounds are available.
#' Refinement uses the fitted integration grid, with at most two attempts of
#' 200 iterations each, stopping as soon as the checks pass.
#' Unbounded fits use Newton's method;
#' fits with finite parameter bounds use `nlminb`.
#' The objective, score and KKT2 tolerances are preserved.
#' If Newton's method stops above the score tolerance, a backtracked Newton
#' correction may supply the next starting point.
#' It must reduce the maximum absolute score and satisfy the same objective
#' tolerance.
#' At most eight step lengths are tried for that correction.
#' It is recorded and cannot bypass the final optimizer or KKT checks.
#' A refined fit must pass the original checks, and its log likelihood must not
#' decrease beyond the recorded objective tolerance.
#' The allowed decrease is `tol * max(1, abs(initialLogLik))`.
#' Otherwise the original failed fit is retained and its distance stays `NA`.
#' A failed fitted-grid check is not repaired by optimizer refinement.
#' Use `refine = FALSE` to disable these attempts.
#' If the reference fit fails these checks, no deletion model is estimated.
#' The returned diagnostics identify the reference failure, and a warning
#' explains why every requested distance is unavailable.
#' Printed results also summarize failure reasons.
#' Supplying `refitControl` refits the reference model as well as each deletion;
#' this can be used to refine a fit whose optimizer stopped before satisfying
#' the score tolerance.
#' The original fitted object is unchanged.
#' This exact deletion diagnostic is computationally expensive.
#' It does not substitute a one-step score approximation.
#' Simulated-likelihood fits are re-estimated by deterministic quadrature,
#' which avoids changing other observations' draw streams after deletion.
#' The reference object and each deletion fit use the same deterministic rule
#' choice, with a final numerical sensitivity check when requested.
#' Parallel execution uses the user's future plan, and progressr can display a
#' progress bar without interleaving optimizer output.
#'
#' @return `influence()` returns an `sfaInfluence` list with distances, original
#' target, normalization, row identifiers, coefficient changes, per-case job
#' records, controls and the reference fit.
#' `cooks.distance()` returns a named numeric `sfaCook` vector, with job
#' diagnostics and normalization in attributes.
#' Its `reasons`, `referenceValid` and `referenceDiagnostics` attributes record
#' the reference checks.
#' For either result, `diagnostics` gives the requested row, success, failure
#' reason and processing `stage` (`"reference"`, `"refit"`, `"refinement"`,
#' `"alignment"`, `"convergence"`, `"accuracy"`, `"target"`, `"distance"`
#' or `"complete"`).
#' `jobs` retains captured output and detailed failure diagnostics.
#' `referenceRefinement` records the reference attempts.
#' Each job has a `refinement` record with starting and final coefficients,
#' likelihoods, convergence checks, captured conditions and the selected
#' attempt.
#' `diagnostics$refined` and `diagnostics$refinementAttempts` summarize deletion
#' recovery and the number of attempts.
#' Cook-distance vectors retain `referenceRefinement` as an attribute.
#' Use `attr(distance, "diagnostics")` for a Cook-distance vector, or
#' `result$diagnostics` for an influence result.
#' Both preserve the original retained-row order.
#' @seealso \code{\link{sfacross}}, \code{\link{efficiencies}},
#'   \code{\link{lrtestSFA}}
#' @examples
#' \dontrun{
#' fit <- sfacross(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil)
#' d <- cooks.distance(fit, parallel = TRUE, progress = TRUE)
#' head(sort(d, decreasing = TRUE))
#' influence(fit, target = "efficiencies", cases = 1:10)
#'
#' # Inspect the checks and any automatic refinement attempts.
#' attr(d, "diagnostics")
#' attr(d, "referenceRefinement")
#' # Disable automatic refinement when reproducing an earlier calculation.
#' d <- cooks.distance(fit, cases = 1:5, refine = FALSE)
#' }
#' @param refine Refine failed reference or deletion fits automatically,
#'   preserving their recorded tolerances and bounds.
#' @export
influence.sfacross <- function(
  model,
  target = "frontier",
  statistic = NULL,
  cases = NULL,
  seed = 12345L,
  parallel = FALSE,
  progress = FALSE,
  refitControl = list(),
  checkAccuracy = TRUE,
  accuracyTol = 1e-5,
  refine = TRUE,
  ...
) {
  if (length(list(...))) {
    stop("Unused influence arguments.", call. = FALSE)
  }
  if (identical(target, "predict")) {
    target <- "frontier"
  }
  target <- .sfa_choice(
    target,
    c("frontier", "efficiencies", "response"),
    "target"
  )
  if (
    !is.null(statistic) &&
      (!is.character(statistic) ||
        length(statistic) != 1L ||
        is.na(statistic))
  ) {
    stop("'statistic' must name one efficiency column.", call. = FALSE)
  }
  .sfa_logical(parallel, "parallel")
  .sfa_logical(progress, "progress")
  .sfa_logical(refine, "refine")
  control <- .sfa_diag_control(refitControl)
  a <- .sfa_diag_prepare(model, control)
  n <- nrow(a$modelData)
  if (is.null(cases)) {
    cases <- seq_len(n)
  }
  if (
    !is.numeric(cases) ||
      !length(cases) ||
      any(!is.finite(cases)) ||
      any(cases < 1 | cases > n | cases != floor(cases)) ||
      anyDuplicated(cases)
  ) {
    stop("'cases' must contain distinct retained-row positions.", call. = FALSE)
  }
  refined <- .sfa_diag_refine(a, refine)
  a <- refined$fit
  referenceRefinement <- refined$history
  if (target == "efficiencies") {
    statistic <- .sfa_diag_statistic(a, statistic)
  }
  original <- .sfa_diag_target(a, a$modelData, target, statistic)
  denominator <- if (target == "frontier") {
    e <- .sfa_model_response(a, a$modelData) - original
    if (n <= a$nXvar) {
      stop("Too few rows for influence normalization.")
    }
    a$nXvar * sum((e - mean(e))^2) / (n - a$nXvar)
  } else {
    a$nXvar * stats::var(original)
  }
  if (!is.finite(denominator) || denominator <= 0) {
    stop(
      "The influence target has no positive finite normalization.",
      call. = FALSE
    )
  }
  reasons <- .sfa_diag_reasons(a)
  accuracy <- .sfa_diag_accuracy(a, checkAccuracy, accuracyTol)
  if (!accuracy$passed) {
    reasons <- c(
      reasons,
      "The reference fit failed its final quadrature accuracy check."
    )
  }
  if (length(reasons)) {
    reasons <- unique(c(reasons, a$convergenceDiagnostics$notes))
  }
  worker <- function(i) {
    stage <- "reference"
    refinement <- NULL
    job <- .sfa_diag_capture({
      if (length(reasons)) {
        .sfa_diag_failure(
          paste(reasons, collapse = " "),
          convergence = a$convergenceDiagnostics,
          accuracy = accuracy
        )
      }
      stage <- "refit"
      fit <- .sfa_diag_refit(a, a$modelData[-i, , drop = FALSE], control)
      stage <- "refinement"
      refined <- .sfa_diag_refine(fit, refine)
      fit <- refined$fit
      refinement <- refined$history
      stage <- "alignment"
      aligned <- .sfa_boot_align_scalar(fit, a, a$modelData)
      stage <- "convergence"
      why <- .sfa_diag_reasons(fit)
      if (length(why)) {
        .sfa_diag_failure(
          paste(
            unique(c(why, fit$convergenceDiagnostics$notes)),
            collapse = " "
          ),
          convergence = fit$convergenceDiagnostics,
          notes = attr(fit, "diagnosticRefit")
        )
      }
      stage <- "accuracy"
      checked <- .sfa_diag_accuracy(fit, checkAccuracy, accuracyTol)
      if (!checked$passed) {
        .sfa_diag_failure(
          "The deletion fit failed its accuracy check.",
          accuracy = checked
        )
      }
      stage <- "target"
      value <- .sfa_diag_target(aligned, a$modelData, target, statistic)
      stage <- "distance"
      distance <- sum((original - value)^2) / denominator
      if (!is.finite(distance)) {
        stop("The deletion distance is not finite.", call. = FALSE)
      }
      list(
        distance = distance,
        coefficientChange = aligned$mlParam - a$mlParam,
        convergence = fit$convergenceDiagnostics,
        accuracy = checked,
        notes = attr(fit, "diagnosticRefit")
      )
    })
    job$stage <- if (is.null(job$error)) "complete" else stage
    job$refinement <- refinement
    job
  }
  environment(worker) <- list2env(
    list(
      a = a,
      target = target,
      statistic = statistic,
      control = control,
      reasons = reasons,
      accuracy = accuracy,
      checkAccuracy = checkAccuracy,
      accuracyTol = accuracyTol,
      refine = refine,
      original = original,
      denominator = denominator
    ),
    parent = asNamespace("sfaR")
  )
  jobs <- .sfa_execute(as.list(cases), worker, seed, parallel, progress)
  ids <- rownames(a$modelData)
  distance <- stats::setNames(rep(NA_real_, n), ids)
  changes <- matrix(
    NA_real_,
    n,
    a$nParm,
    dimnames = list(ids, names(a$mlParam))
  )
  for (j in seq_along(cases)) {
    value <- jobs[[j]]$value
    if (!is.null(value)) {
      distance[cases[j]] <- value$distance
      changes[cases[j], ] <- value$coefficientChange
    }
  }
  table <- data.frame(
    position = cases,
    rowIndex = a$rowIndex[cases],
    row = ids[cases],
    success = is.finite(distance[cases]),
    refined = vapply(
      jobs,
      function(z) isTRUE(z$refinement$recovered),
      logical(1)
    ),
    refinementAttempts = vapply(
      jobs,
      function(z) {
        length(z$refinement$attempts)
      },
      integer(1)
    ),
    stage = vapply(jobs, function(z) z$stage, ""),
    reason = vapply(jobs, function(z) z$error %||% "", "")
  )
  if (!any(table$success)) {
    warning(
      paste0(
        "No deletion distances were calculated. ",
        if (length(reasons)) {
          paste0(
            "The reference fit failed its checks: ",
            paste(reasons, collapse = " "),
            " Use refitControl to refine the reference and deletion fits."
          )
        } else {
          "Every requested deletion failed. Inspect the returned diagnostics."
        }
      ),
      call. = FALSE
    )
  }
  structure(
    list(
      distance = distance,
      target = target,
      statistic = statistic,
      original = stats::setNames(original, ids),
      denominator = denominator,
      coefficientChange = changes,
      diagnostics = table,
      jobs = jobs,
      reference = a,
      accuracy = accuracy,
      reasons = reasons,
      referenceValid = !length(reasons),
      referenceRefinement = referenceRefinement,
      controls = list(
        seed = seed,
        parallel = parallel,
        progress = progress,
        checkAccuracy = checkAccuracy,
        accuracyTol = accuracyTol,
        refine = refine,
        refitControl = refitControl
      )
    ),
    class = "sfaInfluence"
  )
}

#' @rdname influence.sfacross
#' @export
cooks.distance.sfacross <- function(
  model,
  target = "frontier",
  statistic = NULL,
  cases = NULL,
  seed = 12345L,
  parallel = FALSE,
  progress = FALSE,
  refitControl = list(),
  checkAccuracy = TRUE,
  accuracyTol = 1e-5,
  refine = TRUE,
  ...
) {
  result <- influence.sfacross(
    model,
    target,
    statistic,
    cases,
    seed,
    parallel,
    progress,
    refitControl,
    checkAccuracy,
    accuracyTol,
    refine,
    ...
  )
  structure(
    result$distance,
    diagnostics = result$diagnostics,
    denominator = result$denominator,
    target = result$target,
    statistic = result$statistic,
    jobs = result$jobs,
    accuracy = result$accuracy,
    reasons = result$reasons,
    referenceValid = result$referenceValid,
    referenceDiagnostics = result$reference$convergenceDiagnostics,
    referenceRefinement = result$referenceRefinement,
    class = c("sfaCook", "numeric")
  )
}

# Diagnostic printing ----------

# Print refinement counts and grouped deletion failures ----------
.sfa_influence_print_details <- function(diagnostics, reference = NULL) {
  if (isTRUE(reference$attempted)) {
    cat(
      "Reference refinement:",
      reference$status,
      "after",
      length(reference$attempts),
      "attempt(s)\n"
    )
  }
  attempted <- diagnostics$refinementAttempts > 0L
  if (any(attempted)) {
    cat(
      "Deletion refinements:",
      sum(diagnostics$refined),
      "recovered of",
      sum(attempted),
      "attempted\n"
    )
  }
  failed <- diagnostics[!diagnostics$success, , drop = FALSE]
  if (!nrow(failed)) {
    return(invisible(NULL))
  }
  reasons <- failed$reason
  reasons[
    is.na(reasons) | !nzchar(reasons)
  ] <- "No failure reason was recorded."
  counts <- sort(table(reasons), decreasing = TRUE)
  cat("Failure reasons:\n")
  for (reason in names(counts)) {
    message <- paste0(as.integer(counts[[reason]]), " deletion(s): ", reason)
    cat(
      paste(
        strwrap(
          message,
          width = max(40L, getOption("width") - 2L),
          prefix = "  "
        ),
        collapse = "\n"
      ),
      "\n"
    )
  }
  invisible(NULL)
}

#' @rdname lrtestSFA
#' @param x A returned frontier diagnostic or influence result.
#' @export
print.sfaDiagnostic <- function(x, ...) {
  utils::getS3method("print", "htest")(x, ...)
  if (!is.null(x$calibration)) {
    label <- switch(
      x$calibration,
      chisq = "chi-squared",
      bootstrap = "restricted-null parametric bootstrap",
      chibar = "chi-bar-square",
      none = "not requested (statistic only)",
      x$calibration
    )
    cat("Calibration:", label, "\n")
  }
  if (identical(x$calibration, "chibar")) {
    cat("Reference:", x$chiBarSquare$distribution, "\n")
  }
  if (!is.null(x$nesting)) {
    geometry <- switch(
      x$nesting$nullGeometry,
      optimizer_boundary = "on an optimizer bound",
      x$nesting$nullGeometry
    )
    cat("Restriction:", x$nesting$restriction, "\n")
    cat("Null geometry:", geometry, "\n")
  }
  if (!is.null(x$integrationFallback)) {
    cat(
      "Integration retry:",
      paste(x$integrationFallback$referenceRules, collapse = " / "),
      "\n"
    )
  }
  if (!is.null(x$distinguishability)) {
    d <- x$distinguishability
    cat("Distinguishability p-value:", format.pval(d$p.value), "\n")
  }
  if (!is.null(x$bootstrap)) {
    b <- x$bootstrap
    cat("Successful bootstrap fits:", b$successful, "of", b$B, "\n")
    cat("Monte Carlo SE:", format(b$mcse, digits = 3), "\n")
  }
  if (length(x$reasons)) {
    cat(paste(unique(x$reasons), collapse = "\n"), "\n")
  }
  invisible(x)
}

#' @rdname influence.sfacross
#' @export
print.sfaInfluence <- function(x, ...) {
  cat("Exact frontier deletion influence:", x$target, "\n")
  cat(
    "Successful deletions:",
    sum(x$diagnostics$success),
    "of",
    nrow(x$diagnostics),
    "\n"
  )
  if (length(x$reasons)) {
    cat("Reference fit did not pass its checks.\n")
  }
  .sfa_influence_print_details(x$diagnostics, x$referenceRefinement)
  invisible(x)
}

#' @rdname influence.sfacross
#' @export
print.sfaCook <- function(x, ...) {
  values <- stats::setNames(as.numeric(x), names(x))
  print(values, ...)
  d <- attr(x, "diagnostics")
  cat("Successful deletions:", sum(d$success), "of", nrow(d), "\n")
  if (identical(attr(x, "referenceValid"), FALSE)) {
    cat("Reference fit did not pass its checks.\n")
  }
  .sfa_influence_print_details(d, attr(x, "referenceRefinement"))
  invisible(x)
}
