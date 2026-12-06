################################################################################
#
# R functions for the sfaR package
#
################################################################################

# ------------------------------------------------------------------------------
# Model: Bootstrap Stochastic Frontiers Analysis Models
# Data: Cross sectional data & Pooled data
# ------------------------------------------------------------------------------

#' Bootstrap fitted cross-sectional stochastic frontiers
#'
#' Resample or simulate data, refit every estimation stage, and evaluate the
#' requested statistics on the original observations or a fixed prediction
#' dataset.
#' The original estimates and conditional intervals for latent inefficiency
#' remain available.
#'
#' @param object A current `sfacross`, `sfamixturecross`, `sfaendocross`,
#'   `sfaselectioncross` or `sfametacross` fit.
#'   Mixture descendants include LCM, ZISF, MISF, CNSF, GZISF and nested LCM.
#' @param B Number of attempted replications, at least two;
#'   default 999.
#'   Small counts are suitable for development, not accurate tail inference.
#' @param type `"pairs"` (default) or `"parametric"`.
#' @param statistics Distinct names from `"coefficients"`, `"efficiencies"`,
#'   `"marginal"`, `"partialEffects"` and `"predictions"`.
#'   Coefficients are always retained for covariance and compatibility.
#' @param newData Fixed evaluation data for derived statistics.
#'   Defaults to retained original rows, including zero-weight rows.
#'   This argument changes the evaluation rows, not the observations from which
#'   bootstrap samples are drawn.
#' @param statControl Named list of argument lists, one per derived statistic.
#'   For tabular outputs, optional `fields` selects numeric columns.
#'   Metafrontier marginal effects require an explicit group/stage here.
#' @param seed Reproducible outer bootstrap seed.
#'   Resampling/simulation streams are separate from fitted integration draws.
#' @param parallel Use the user's existing future plan, default `FALSE`.
#'   Requires the suggested future.apply package.
#'   The function does not change the global future plan.
#' @param progress Emit replication progress through progressr, default `FALSE`.
#'   Requires the suggested progressr package.
#'   Worker optimizer output is captured independently of `printInfo`.
#' @param control Named controls: `requireConvergence=TRUE`,
#'   `requireDomain=TRUE` and
#'   `maxFailureFraction=.2`.
#'   Setting `requireConvergence = FALSE` allows exploratory results that have
#'   not passed the convergence checks.
#'   This does not bypass the separate likelihood-domain safeguard.
#'   `requireDomain = FALSE` retains exploratory draws on an unverified domain;
#'   Such draws cannot supply valid bootstrap covariance or confidence
#'   intervals.
#'   See \code{\link{likelihoodDomain}}.
#'   Unequal positive likelihood weights are unsupported: a sampling design
#'   must be specified before treating them as bootstrap frequencies.
#'
#' @details
#' Bounded frontiers support pairs and parametric resampling.
#' Fixed bounds remain attached to records, while estimated bound equations
#' are refitted with their trained bases.
#' Parametric draws use the normalized bounded prior.
#' Pairs bootstrap resamples complete positive-weight records.
#' Metafrontiers resample within observed groups.
#' Two-step estimators refit all stages;
#' switching refits both frontiers.
#' Parametric simulation supports all nineteen continuous inefficiency
#' families, exact-zero mixture branches, joint or two-step endogeneity and
#' selection.
#' It simulates the modeled response, so transformed response formulas need no
#' arbitrary inverse transformation.
#' Endogeneity generates reduced-form innovations and the conditional outcome.
#' Selection generates the probit event and correlated outcome noise together.
#'
#' Parametric metafrontier bootstrap simulates from fitted observed-group
#' frontiers for Battese/Amsler, then reconstructs the envelope.
#' It conditions on observed group membership and Amsler's dependence
#' assumptions.
#' The separately fitted group and gap stages in the Huang approach do not
#' define a supported joint parametric simulation model, so Huang uses pairs
#' bootstrap only.
#' Checked Huang inference requires a verified regular-interior original fit
#' and replications.
#' Constrained Battese envelopes and singular/weak mixtures require their own
#' coverage assessment;
#' ordinary bootstrap intervals are not universal boundary or model-order tests.
#'
#' Mixture classes are matched across replications using their distributions,
#' equation designs and component-density profiles.
#' Logit membership coefficients are transformed to the original reference
#' class.
#' Nested technology matching preserves each SF/zero pair.
#' A replication is rejected if its class relabelling conflicts with shared
#' coefficients or cannot be represented under the fitted non-logit membership
#' link.
#' Replication failures, warnings and stage messages remain recorded.
#' Saved domain checks retain minimum floors and observation counts rather than
#' duplicate full observation vectors for every replication.
#' `B` counts attempted replications.
#' Failed replications are recorded and are not replaced by additional draws.
#'
#' Derived-statistic confidence intervals concern sampling uncertainty in the
#' estimated functional, conditional on the fixed evaluation rows.
#' They are pointwise and differ from conditional quantile intervals for latent
#' U.
#' Default efficiency targets exclude latent bounds, modes and identification
#' columns;
#' explicit fields can request other estimable functionals.
#' No bias correction is applied to original estimates.
#' To obtain intervals for a different statistic or evaluation dataset, run the
#' bootstrap again with that target.
#'
#' @return An augmented fitted object inheriting `sfabootstrap` before its
#' original classes.
#' `object$bootstrap` contains coefficient draws/covariance, per-statistic
#' estimates/draws, evaluation data, controls and replication diagnostics.
#' Existing coefficient extraction returns original fitted estimates.
#' @seealso \code{\link{confint}}, \code{\link{simulate}},
#' \code{\link{sfacrossMany}}
#'
# @author K Hervé Dakpo
#'
#' @examples
#' \dontrun{
#' fit <- sfacross(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil)
#' b <- bootstrapSFA(fit, B = 999, statistics = c("coefficients",
#' "efficiencies"))
#' confint(b)
#' efficiencies(b, source = "bootstrap")
#'
#' # Set a future plan outside the package to enable process workers.
#' future::plan(future::multisession, workers = 2)
#' b <- bootstrapSFA(fit, B = 999, parallel = TRUE, progress = TRUE)
#' }
#'
#' @export
bootstrapSFA <- function(
  object,
  B = 999L,
  type = c("pairs", "parametric"),
  statistics = "coefficients",
  newData = NULL,
  statControl = list(),
  seed = 12345L,
  parallel = FALSE,
  progress = FALSE,
  control = list()
) {
  if (inherits(object, "sfabootstrap")) {
    object <- .sfa_boot_base(object)
  }
  if (
    !inherits(
      object,
      c(
        "sfacross",
        "sfamixturecross",
        "sfaendocross",
        "sfaselectioncross",
        "sfametacross"
      )
    )
  ) {
    stop("Supply a fitted model from a supported estimator.", call. = FALSE)
  }
  B <- .sfa_number(B, "B", 2, integer = TRUE)
  type <- match.arg(type)
  allowed <- c(
    "coefficients",
    "efficiencies",
    "marginal",
    "partialEffects",
    "predictions"
  )
  if (
    !is.character(statistics) ||
      !length(statistics) ||
      anyNA(statistics) ||
      anyDuplicated(statistics) ||
      !all(statistics %in% allowed)
  ) {
    stop("Invalid bootstrap statistics.", call. = FALSE)
  }
  statistics <- unique(c("coefficients", statistics))
  if (
    !is.list(statControl) ||
      (length(statControl) &&
        (is.null(names(statControl)) ||
          anyDuplicated(names(statControl)) ||
          !all(names(statControl) %in% setdiff(statistics, "coefficients")) ||
          !all(vapply(statControl, is.list, logical(1)))))
  ) {
    stop(
      "statControl must contain named per-statistic argument lists.",
      call. = FALSE
    )
  }
  ctl <- .sfa_endo_controls(
    control,
    c("requireConvergence", "requireDomain", "maxFailureFraction"),
    "control"
  )
  ctl <- utils::modifyList(
    list(
      requireConvergence = TRUE,
      requireDomain = TRUE,
      maxFailureFraction = .2
    ),
    ctl
  )
  .sfa_logical(ctl$requireConvergence, "requireConvergence")
  .sfa_logical(ctl$requireDomain, "requireDomain")
  .sfa_number(ctl$maxFailureFraction, "maxFailureFraction", 0, .99)
  w <- .sfa_boot_weights(object)
  data <- object$modelData
  if (
    !is.data.frame(data) ||
      !is.numeric(w) ||
      length(w) != nrow(data) ||
      any(!is.finite(w)) ||
      any(w < 0) ||
      !any(w > 0)
  ) {
    stop(
      "Aligned retained data and nonnegative fitted weights are required.",
      call. = FALSE
    )
  }
  pool <- which(w > 0)
  if (max(abs(w[pool] / w[pool[1L]] - 1)) > 1e-12) {
    stop(
      paste0(
        "Bootstrap supports equal positive weights only; ",
        "unequal weights require a specified sampling design."
      ),
      call. = FALSE
    )
  }
  if (
    type == "parametric" &&
      inherits(object, "sfametacross") &&
      object$approach == "huang"
  ) {
    stop(
      paste0(
        "The Huang model has no specified joint simulation model for group frontiers and gaps; ",
        "use a pairs bootstrap."
      ),
      call. = FALSE
    )
  }
  referenceDomain <- .sfa_likelihood_domain(object)
  if (ctl$requireDomain && !isTRUE(referenceDomain$passed)) {
    stop(
      "The original fit has an unverified likelihood domain: ",
      paste(referenceDomain$reasons, collapse = " "),
      call. = FALSE
    )
  }
  if (ctl$requireConvergence && !.sfa_boot_checked(object)) {
    stop(
      "The original fit did not pass the convergence, numerical accuracy or model-specific interior-solution checks.",
      call. = FALSE
    )
  }
  evaluation <- newData %||% data
  if (!is.data.frame(evaluation) || !nrow(evaluation)) {
    stop("'newData' must be a nonempty data frame.", call. = FALSE)
  }
  if (any(c(".sfa_boot_response", ".sfa_boot_selected") %in% names(data))) {
    stop("Reserved bootstrap response columns are present.", call. = FALSE)
  }
  # The same modeled responses are used for every derived-statistic evaluation.
  response <- tryCatch(
    .sfa_model_response(object, evaluation),
    error = function(e) NULL
  )
  if (!is.null(response)) {
    evaluation$.sfa_boot_response <- response
  }
  if (inherits(object, "sfaselectioncross")) {
    selected <- tryCatch(
      .sfa_sel_selection_design(object, evaluation, response = TRUE)$selected,
      error = function(e) NULL
    )
    if (!is.null(selected)) {
      evaluation$.sfa_boot_selected <- as.integer(selected)
    }
  }
  template <- lapply(statistics, function(s) {
    .sfa_boot_stat(object, s, evaluation, statControl[[s]] %||% list())
  })
  names(template) <- statistics
  retained <- lapply(template, function(z) which(is.finite(z)))
  if (any(!lengths(retained))) {
    stop("A requested statistic has no finite reference values.", call. = FALSE)
  }
  template <- Map(function(z, i) z[i], template, retained)
  portable <- .sfa_portable(object)
  portable$refitSpec <- .sfa_portable(.sfa_refit_spec(object))
  reference <- .sfa_portable(object)
  alignmentData <- data
  alignmentData$.sfa_boot_response <- .sfa_model_response(object, data)
  groups <- if (inherits(object, "sfametacross")) {
    split(pool, as.character(data[[object$groupName]][pool]))
  } else {
    list(pool)
  }
  worker <- function(b) {
    .sfa_capture_job({
      if (type == "pairs") {
        at <- unlist(
          lapply(groups, function(ix) sample(ix, length(ix), replace = TRUE)),
          use.names = FALSE
        )
        sample_data <- data[at, , drop = FALSE]
      } else {
        sample_data <- .sfa_parametric_data(portable)[pool, , drop = FALSE]
      }
      fit <- .sfa_refit(portable, sample_data, rep(1, nrow(sample_data)))
      domain <- .sfa_likelihood_domain(fit)
      if (!.sfa_domain_same_constraints(reference, fit)) {
        domain <- .sfa_domain_record(
          FALSE,
          "The bootstrap refit changed the declared parameter domain.",
          components = list(refit = domain)
        )
      }
      if (ctl$requireDomain && !isTRUE(domain$passed)) {
        list(
          domain = .sfa_domain_compact(domain),
          rejected = paste(
            "The bootstrap fit has an unverified likelihood domain:",
            paste(domain$reasons, collapse = " ")
          )
        )
      } else if (ctl$requireConvergence && !.sfa_boot_checked(fit)) {
        list(
          domain = .sfa_domain_compact(domain),
          rejected = "The bootstrap fit did not pass the convergence or model-specific checks."
        )
      } else {
        fit <- .sfa_boot_align(fit, reference, alignmentData)
        domain <- .sfa_domain_combine(list(
          refit = domain,
          aligned = .sfa_likelihood_domain(fit)
        ))
        if (ctl$requireDomain && !isTRUE(domain$passed)) {
          list(
            domain = .sfa_domain_compact(domain),
            rejected = "Bootstrap class alignment left the declared likelihood domain."
          )
        } else {
          values <- lapply(statistics, function(s) {
            z <- .sfa_boot_stat(
              fit,
              s,
              evaluation,
              statControl[[s]] %||% list()
            )
            keys <- names(template[[s]])
            if (!all(keys %in% names(z)) || any(!is.finite(z[keys]))) {
              stop("Statistic dimensions, labels or finite values changed: ", s)
            }
            z[keys]
          })
          names(values) <- statistics
          list(
            statistics = values,
            alignment = attr(fit, "bootstrapAlignment"),
            domain = .sfa_domain_compact(domain)
          )
        }
      }
    })
  }
  # Do not let a worker closure capture the original session-bound fit.
  environment(worker) <- list2env(
    list(
      type = type,
      groups = groups,
      data = data,
      pool = pool,
      portable = portable,
      reference = reference,
      alignmentData = alignmentData,
      evaluation = evaluation,
      ctl = ctl,
      statistics = statistics,
      template = template,
      statControl = statControl
    ),
    parent = asNamespace("sfaR")
  )
  jobs <- .sfa_execute(as.list(seq_len(B)), worker, seed, parallel, progress)
  for (i in seq_along(jobs)) {
    if (!is.null(jobs[[i]]$value$rejected)) {
      jobs[[i]]$error <- jobs[[i]]$value$rejected
    }
  }
  domains <- lapply(jobs, function(z) {
    z$value$domain %||%
      .sfa_domain_record(
        FALSE,
        "The refit failed before domain assessment completed."
      )
  })
  good <- vapply(jobs, function(z) is.null(z$error), logical(1))
  records <- lapply(statistics, function(s) {
    values <- matrix(
      NA_real_,
      B,
      length(template[[s]]),
      dimnames = list(NULL, names(template[[s]]))
    )
    for (i in which(good)) {
      values[i, ] <- jobs[[i]]$value$statistics[[s]]
    }
    list(estimate = template[[s]], draws = values)
  })
  names(records) <- statistics
  domainVerified <- isTRUE(referenceDomain$passed) &&
    sum(good) >= 2L &&
    all(vapply(domains[good], function(d) isTRUE(d$passed), logical(1)))
  valid <- sum(good) >= 2L &&
    mean(!good) <= ctl$maxFailureFraction &&
    domainVerified
  boot <- list(
    version = 1L,
    originalRecords = list(
      bootstrap = object$bootstrap,
      inference = object$inference
    ),
    type = type,
    B = B,
    successful = sum(good),
    valid = valid,
    exploratory = !ctl$requireConvergence || !ctl$requireDomain,
    domainVerified = domainVerified,
    domainChecks = list(
      reference = .sfa_domain_compact(referenceDomain),
      replications = domains
    ),
    statistics = records,
    draws = records$coefficients$draws,
    covariance = if (valid) {
      stats::cov(records$coefficients$draws[good, , drop = FALSE])
    } else {
      NULL
    },
    diagnostics = data.frame(
      replication = seq_len(B),
      success = good,
      domain_passed = vapply(domains, function(d) isTRUE(d$passed), logical(1)),
      domain_status = vapply(domains, `[[`, "", "status"),
      domain_reason = vapply(
        domains,
        function(d) paste(d$reasons, collapse = " "),
        ""
      ),
      error = vapply(jobs, function(z) z$error %||% "", "")
    ),
    failures = data.frame(
      replication = which(!good),
      message = vapply(jobs[!good], function(z) z$error, "")
    ),
    logs = lapply(jobs, function(z) z[c("messages", "warnings", "output")]),
    alignment = lapply(jobs, function(z) z$value$alignment),
    evaluationData = evaluation,
    statControl = statControl,
    control = c(
      ctl,
      list(seed = seed, parallel = parallel, progress = progress)
    ),
    scope = if (type == "pairs") {
      "Complete-estimator pairs bootstrap; fixed evaluation rows"
    } else {
      "Fitted generative-model parametric bootstrap; fixed evaluation rows"
    }
  )
  if (!valid) {
    warning(
      paste0(
        "Bootstrap inference is unavailable because domain verification failed, too few replications were accepted or too many failed; ",
        "inspect bootstrap$failures."
      ),
      call. = FALSE
    )
  }
  object$bootstrap <- boot
  if (inherits(object, "sfametacross")) {
    object$inference <- boot
  }
  class(object) <- unique(c("sfabootstrap", class(object)))
  object
}

#' Report a shared frontier bootstrap
#'
#' Extract sampling uncertainty for the statistics collected by
#' `bootstrapSFA()`, while keeping the original point estimates.
#' @name sfabootstrap-methods
#' @param object,x An augmented fit returned by \code{\link{bootstrapSFA}}.
#' @param source `"bootstrap"` for collected sampling uncertainty, or
#'   `"default"` for the original fitted method.
#'   Coefficient extraction always retains original estimates.
#' @param details Include the stored bootstrap draws and controls where
#'   supported.
#' @param conf.level Pointwise bootstrap confidence probability.
#' @param method Bootstrap interval construction: `"percentile"` (default),
#'   `"basic"` or symmetric `"normal"`.
#'   Basic/normal intervals can leave a statistic's natural support.
#'   They are not clipped to force support compliance.
#' @param ...
#' Original method arguments, or arguments identifying the saved
#'   bootstrap target.
#'   Bootstrap extraction rejects changed evaluation rows or statistic settings.
#' @details
#' `coef()` returns original coefficients;
#' details adds the bootstrap summary.
#' `vcov()` extracts coefficient bootstrap covariance by default.
#' Other post-estimation methods retain their original behavior unless
#' `source="bootstrap"` is explicitly supplied.
#' That source returns a labeled long table of estimates, bootstrap means,
#' bias, standard errors and pointwise confidence limits.
#' Entries that are not finite in the original fit are excluded from the
#' bootstrap table.
#' The original output, including latent inefficiency bounds, remains available
#' through `source="default"`.
#' `summary()` retains original inference and appends a separate coefficient
#' bootstrap table;
#' it does not provide bootstrap hypothesis-test p-values.
#' Use `source="bootstrap"` for the coefficient bootstrap report alone.
#' These intervals condition on the chosen specification and mixture structure.
#' @return Original method output or an explicit bootstrap summary/table.
#' @seealso \code{\link{bootstrapSFA}}, \code{\link{confint}}
NULL

# Print an augmented fit without replacing its original ----------
#' @rdname sfabootstrap-methods
#' @export
print.sfabootstrap <- function(x, ...) {
  print(.sfa_boot_base(x), ...)
  cat(
    "Bootstrap: ",
    x$bootstrap$type,
    ", ",
    x$bootstrap$successful,
    "/",
    x$bootstrap$B,
    " accepted\n",
    sep = ""
  )
  .sfa_report_field(
    "Bootstrap domain",
    if (.sfa_boot_domain_valid(x)) {
      "verified"
    } else {
      "unverified; regenerate before requesting bootstrap uncertainty"
    }
  )
  invisible(x)
}
