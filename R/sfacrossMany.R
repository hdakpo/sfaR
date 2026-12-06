################################################################################
#                                                                              #
# R functions for the sfaR package                                             #
#                                                                              #
################################################################################

#------------------------------------------------------------------------------#
# Model: Fit Stochastic Frontier Analysis Models for 19 distributions          #
# Data: Cross sectional data & Pooled data                                     #
#------------------------------------------------------------------------------#

#' Fit and compare several single-frontier distributions
#'
#' Fit separate ordinary sfacross models on one common complete estimation
#' sample.
#' Each family retains its own starting values, integration rule and
#' diagnostics.
#' @param method,itermax,optimSequence Common optimizer, iteration limit and
#'   optional stage sequence, as in \code{\link{sfacross}}.
#' @param printInfo Enable detailed iteration output for the component fits.
#'   Brief stage and stopping messages are still emitted when `FALSE`.
#' @param control Common named numerical estimation settings.
#'   See \code{\link{sfaR-control}}.
#'   Partial nested overrides merge field by field with inherited settings.
#' @param deAdaptive Logical, default `TRUE`.
#'   For DE, `TRUE` selects the initial grid automatically.
#'   With `FALSE`, `Nodes` determines a fixed symmetric grid on the transformed
#'   interval \eqn{[-5, 5]}.
#'   Even requests are rounded up to the next odd count.
#'   The retained count can be smaller after endpoint filtering.
#'   A final check evaluates finer and wider grids at the fitted parameters.
#'   It never replaces the fitted DE grid or refits the model.
#'   Failure is reported in `intInfo$accuracy` and produces a warning.
#'   The option is ignored when the resolved integration rule is not DE.
#'   Use `familyControl` to override the setting for particular distributions.
#' @param formula Common frontier formula on one modeled response scale.
#' @param data Nonempty data frame.
#' @param udist `"all"` (default) or distinct supported distribution names.
#'   `"all"` selects the nineteen continuous families.
#'   Truncated-normal scaling is a specification of that family, rather than an
#'   additional distribution.
#' @param muhet,uhet,vhet Common one-sided location/scale/noise equations.
#'   `muhet` is used only by families having a location parameter.
#' @param subset,weights Optional row-selection and nonnegative weight
#'   expressions.
#' @param wscale Normalize fitted weights as in \code{\link{sfacross}}.
#' @param familyControl Named lists of sfacross arguments, keyed by canonical
#'   requested family names.
#'   Use them for family-specific starts, equations, scaling and integration.
#'   A changed frontier RHS is allowed, but response and orientation must agree.
#' @param criterion Sorting criterion: AIC (default), BIC, HQIC or TIC.
#' @param seed Reproducible job and integration seed.
#' @param parallel,progress Use the existing future plan and progressr
#'   reporting.
#'   Both default `FALSE`;
#'   no global future plan is changed.
#' @param ... Other common `sfacross()` arguments and named legacy numerical
#'   settings accepted during migration.
#'   A common complete start vector is rejected because family layouts differ.
#' @details
#' Complete finite rows are determined jointly from all requested equations.
#' The comparison uses the same retained observations for every family.
#' Factors and transformed equations are evaluated on that retained sample.
#' Every fit is an ordinary sfacross object;
#' one failed family does not discard successful fits.
#' Errors and warnings are retained in diagnostics.
#' All attempted families remain visible in the comparison table.
#' A fit is ranked only if it passes the required convergence and numerical
#' checks, the shared likelihood-domain assessment, and availability of the
#' selected criterion.
#' A finite criterion remains visible when its domain is unverified, but it
#' receives no rank.
#' Inspect \code{\link{likelihoodDomain}} before declaring parameter bounds.
#' For TIC, its separate `verified` flag must also be `TRUE`.
#' A finite unverified TIC remains in the table with `TIC_verified = FALSE`
#' and `TIC_status = "computed_with_caution"`, but receives no TIC rank.
#' TIC verification does not add a ranking restriction when another criterion
#' is selected.
#'
#' Equal node counts do not guarantee equal integration accuracy across
#' families.
#' Inspect numerical sensitivity for close rankings, especially simulated
#' likelihoods.
#' Information criteria condition on the response, sample and specification;
#' subsequent coefficient inference does not incorporate family selection.
#' @return An object of class `sfacrossMany`, containing named `fits`, a
#' comparison table, per-family diagnostics, retained row indices and controls.
#' The comparison includes `domain_passed`, `domain_status`, `domain_reason`,
#' `TIC_verified` and `TIC_status`.
#' Complete assessments are retained in `domainChecks`.
#' @seealso \code{\link{sfacross}}, \code{\link{ic}}
#' @examples
#' \dontrun{
#' models <- sfacrossMany(log(PROD) ~ log(AREA) + log(LABOR), data = ricephil)
#' summary(models)
#' efficiencies(models$fits$gamma)
#' }
#' @export
sfacrossMany <- function(
  formula,
  data,
  udist = "all",
  muhet = ~1,
  uhet = ~1,
  vhet = ~1,
  subset,
  weights,
  wscale = TRUE,
  familyControl = list(),
  criterion = "AIC",
  seed = 12345L,
  parallel = FALSE,
  progress = FALSE,
  deAdaptive = TRUE,
  method = "bfgs",
  itermax = 2000L,
  optimSequence = NULL,
  printInfo = FALSE,
  control = list(),
  ...
) {
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) {
    stop(
      "'data' must be a nonempty data frame with distinct column names.",
      call. = FALSE
    )
  }
  dist <- if (identical(udist, "all")) {
    names(.sfacross_families)
  } else {
    vapply(udist, function(d) .sfacross_family(d)$name, "")
  }
  if (!length(dist) || anyDuplicated(dist) || any(dist == "zero")) {
    stop(
      "Select distinct continuous inefficiency distributions.",
      call. = FALSE
    )
  }
  if (
    !is.list(familyControl) ||
      (length(familyControl) &&
        (is.null(names(familyControl)) ||
          anyDuplicated(names(familyControl)) ||
          !all(names(familyControl) %in% dist) ||
          !all(vapply(familyControl, is.list, logical(1)))))
  ) {
    stop(
      "familyControl must contain named per-family argument lists.",
      call. = FALSE
    )
  }
  criterion <- .sfa_ic_arguments(criterion, FALSE)
  .sfa_logical(deAdaptive, "deAdaptive")
  common <- .sfa_control_args(
    c(
      list(
        deAdaptive = deAdaptive,
        method = method,
        itermax = itermax,
        optimSequence = optimSequence,
        printInfo = printInfo,
        control = control
      ),
      list(...)
    ),
    warn = TRUE
  )
  common$control <- .sfa_control_resolve(common$control)
  if (
    length(common) && (is.null(names(common)) || anyDuplicated(names(common)))
  ) {
    stop("Common fitting controls must be uniquely named.", call. = FALSE)
  }
  if (!is.null(common$start)) {
    stop(
      "Use familyControl for family-specific starting vectors.",
      call. = FALSE
    )
  }
  allowed <- setdiff(names(formals(sfacross)), "...")
  if (!all(names(common) %in% allowed)) {
    stop("Unknown common sfacross arguments.", call. = FALSE)
  }
  at <- seq_len(nrow(data))
  if (!missing(subset)) {
    sub <- eval(substitute(subset), data, parent.frame())
    if (!is.logical(sub) && !is.numeric(sub)) {
      stop("Invalid subset.", call. = FALSE)
    }
    at <- at[sub]
    at <- at[!is.na(at)]
    if (anyDuplicated(at)) {
      stop(
        "A model comparison subset must not duplicate records.",
        call. = FALSE
      )
    }
  }
  w <- if (missing(weights)) {
    rep(1, nrow(data))
  } else {
    eval(substitute(weights), data, parent.frame())
  }
  if (
    !is.numeric(w) ||
      length(w) != nrow(data) ||
      any(!is.finite(w)) ||
      any(w < 0)
  ) {
    stop("Invalid weights.", call. = FALSE)
  }
  data <- data[at, , drop = FALSE]
  w <- w[at]
  args <- lapply(dist, function(d) {
    z <- list(
      formula = formula,
      muhet = if (.sfacross_family(d)$location) muhet else ~1,
      uhet = uhet,
      vhet = vhet,
      udist = d,
      wscale = wscale,
      seed = seed
    )
    z <- utils::modifyList(z, common)
    extra <- .sfa_control_args(familyControl[[d]] %||% list(), warn = TRUE)
    if (
      !all(names(extra) %in% allowed) ||
        any(c("data", "weights", "subset", "udist") %in% names(extra))
    ) {
      stop(
        "Invalid or sample-changing familyControl fields for ",
        d,
        call. = FALSE
      )
    }
    extra <- .sfa_control_args(extra, warn = TRUE)
    z <- .sfa_fit_merge(z, extra)
    if (
      !identical(.sfa_terms_key(z$formula[[2L]]), .sfa_terms_key(formula[[2L]]))
    ) {
      stop("All families must use the same response.", call. = FALSE)
    }
    if (
      !identical(z$S %||% 1L, common$S %||% 1L) ||
        !identical(z$logDepVar %||% TRUE, common$logDepVar %||% TRUE)
    ) {
      stop(
        "All families must use the same orientation and response interpretation.",
        call. = FALSE
      )
    }
    z
  })
  names(args) <- dist
  forms <- unlist(
    lapply(args, function(a) {
      c(
        list(a$formula),
        if (.sfacross_family(a$udist)$location) list(a$muhet),
        list(a$uhet, a$vhet)
      )
    }),
    recursive = FALSE
  )
  keep <- rep(TRUE, nrow(data))
  for (f in forms) {
    mf <- stats::model.frame(f, data, na.action = stats::na.pass)
    keep <- keep & .sfa_complete(mf)
  }
  at <- at[keep]
  data <- data[keep, , drop = FALSE]
  w <- w[keep]
  if (!nrow(data) || !any(w > 0)) {
    stop("No common positive-weight complete sample remains.", call. = FALSE)
  }
  jobs <- lapply(args, function(a) {
    a$data <- data
    a$weights <- w
    a
  })
  jobs <- .sfa_portable(jobs)
  worker <- function(a) {
    .sfa_capture_job(.sfa_portable(do.call(
      "sfacross",
      a,
      envir = asNamespace("sfaR")
    )))
  }
  environment(worker) <- asNamespace("sfaR")
  results <- .sfa_execute(
    jobs,
    worker,
    seed,
    parallel,
    progress
  )
  fits <- lapply(results, `[[`, "value")
  names(fits) <- dist
  table <- do.call(
    rbind,
    lapply(seq_along(dist), function(j) {
      f <- fits[[j]]
      values <- stats::setNames(
        rep(NA_real_, 4),
        c("AIC", "BIC", "HQIC", "TIC")
      )
      checked <- FALSE
      domain <- .sfa_domain_record(FALSE, "The fit was unavailable.")
      ticVerified <- FALSE
      ticStatus <- "unavailable"
      ll <- p <- n <- NA_real_
      note <- results[[j]]$error %||% ""
      if (!is.null(f)) {
        readiness <- .sfa_fit_readiness(f)
        checked <- readiness$checked
        domain <- readiness$domain
        ll <- f$mlLoglik
        p <- f$nParm
        n <- nobs(f)
        records <- stats::setNames(
          lapply(names(values), function(k) {
            ic(f, k, details = TRUE)
          }),
          names(values)
        )
        values[] <- vapply(records, `[[`, numeric(1), "value")
        ticVerified <- isTRUE(records$TIC$verified)
        ticStatus <- records$TIC$status
        note <- trimws(paste(note, paste(readiness$reasons, collapse = " ")))
        if (
          !is.finite(values[criterion]) ||
            (criterion == "TIC" && !ticVerified)
        ) {
          note <- trimws(paste(
            note,
            paste(records[[criterion]]$reasons, collapse = " ")
          ))
        }
      }
      data.frame(
        distribution = dist[j],
        nobs = n,
        nParameters = p,
        logLik = ll,
        AIC = values["AIC"],
        BIC = values["BIC"],
        HQIC = values["HQIC"],
        TIC = values["TIC"],
        TIC_verified = ticVerified,
        TIC_status = ticStatus,
        checked = checked,
        domain_passed = isTRUE(domain$passed),
        domain_status = domain$status,
        domain_reason = paste(domain$reasons, collapse = " "),
        eligible = checked &&
          isTRUE(domain$passed) &&
          is.finite(values[criterion]) &&
          (criterion != "TIC" || ticVerified),
        note = note,
        row.names = NULL
      )
    })
  )
  table$rank <- NA_integer_
  good <- which(table$eligible)
  table$rank[good] <- rank(table[[criterion]][good], ties.method = "min")
  structure(
    list(
      call = match.call(),
      fits = fits,
      comparison = table,
      diagnostics = results,
      domainChecks = lapply(fits, function(f) {
        if (is.null(f)) {
          .sfa_domain_record(FALSE, "The fit was unavailable.")
        } else {
          .sfa_likelihood_domain(f)
        }
      }),
      rowIndex = at,
      criterion = criterion,
      seed = seed,
      sampleSize = nrow(data)
    ),
    class = "sfacrossMany"
  )
}

#' @rdname sfacrossMany
#' @param object,x A fitted model collection.
#' @export
summary.sfacrossMany <- function(object, ...) {
  if (length(list(...))) {
    stop("Unused model-collection summary arguments.", call. = FALSE)
  }
  z <- object$comparison
  z <- z[order(is.na(z$rank), z$rank, z$distribution), , drop = FALSE]
  attr(z, "criterion") <- object$criterion
  z
}

#' @rdname sfacrossMany
#' @export
print.sfacrossMany <- function(x, ...) {
  cat(
    "Single-frontier distribution comparison; common retained rows: ",
    x$sampleSize,
    "; sorting: ",
    x$criterion,
    "\n",
    sep = ""
  )
  print(summary(x), row.names = FALSE, ...)
  invisible(x)
}
