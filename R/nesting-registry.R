################################################################################
#
# Nesting relationships for single-frontier likelihood comparisons
#
################################################################################

# Record finite embeddings and selected limits ----------
.sfa_nesting_registry <- local({
  row <- function(
    small,
    large,
    restriction,
    scale = "unchanged",
    geometry = "regular",
    finite = TRUE
  ) {
    data.frame(
      restricted = small,
      alternative = large,
      restriction = restriction,
      scaleMapping = scale,
      geometry = geometry,
      finite = finite,
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(
    rbind,
    list(
      row("hnormal", "tnormal", "mu_i = 0"),
      row("hnormal", "tnormal_scaling", "tau = 0"),
      row(
        "tnormal",
        "tnormal_scaling",
        "scaling slopes = 0",
        "constant location and scale in the restricted model"
      ),
      row(
        "tnormal_scaling",
        "tnormal",
        "mu_i / sigma_u_i constant",
        "full location design spans scaling-cell indicators"
      ),
      row("hnormal", "foldednormal", "mu_i = 0", geometry = "singular"),
      row("hnormal", "nakagami", "m = 1/2"),
      row("hnormal", "gengamma", "d = 1, p = 2", "sqrt(2) * sigma_u"),
      row("exponential", "gamma", "P = 1"),
      row("exponential", "weibull", "k = 1"),
      row("exponential", "gengamma", "d = 1, p = 1"),
      row(
        "exponential",
        "betaexpo",
        "a = 1, b = 1",
        "representative b = 1; b otherwise confounds the scale",
        "singular"
      ),
      row("rayleigh", "weibull", "k = 2", "sqrt(2) * sigma_u"),
      row("rayleigh", "nakagami", "m = 1", "sqrt(2) * sigma_u"),
      row("rayleigh", "gengamma", "d = 2, p = 2", "sqrt(2) * sigma_u"),
      row("gamma", "gengamma", "d = P, p = 1"),
      row("nakagami", "gengamma", "d = 2m, p = 2", "sigma_u / sqrt(m)"),
      row("weibull", "gengamma", "d = p = k"),
      row("genexponential", "wexponential", "alpha = 1"),
      row("genexponential", "betaexpo", "a = 2, b = 1"),
      row("wexponential", "betaexpo", "a = 2, b = 1/alpha", "sigma_u / alpha"),
      row(
        "exponential",
        "wexponential",
        "alpha -> infinity",
        finite = FALSE,
        geometry = "limit"
      ),
      row(
        "exponential",
        "tslaplace",
        "lambda -> 0 or infinity",
        finite = FALSE,
        geometry = "limit"
      ),
      row(
        "gengamma",
        "gb2",
        "q -> infinity, a = p_GG, p = d_GG/p_GG",
        "q^(1/p_GG) * sigma_u",
        "limit",
        FALSE
      ),
      row(
        "gamma",
        "betaexpo",
        "b -> infinity, a = P_R",
        "b * sigma_u",
        "limit",
        FALSE
      ),
      row(
        "lognormal",
        "gengamma",
        "d/p -> infinity with centering and rescaling",
        "joint scale and shape limit",
        "limit",
        FALSE
      ),
      row(
        "uniform",
        "gengamma",
        "d = 1, p -> infinity",
        "sqrt(12) * sigma_u",
        "limit",
        FALSE
      )
    )
  )
  out$id <- paste(out$restricted, out$alternative, sep = "__")
  out$autoCalibration <- ifelse(
    !out$finite,
    "unavailable",
    ifelse(out$geometry == "regular", "chisq", "bootstrap")
  )
  rownames(out) <- NULL
  out
})

#' Inspect nested distribution pairs for single-frontier LR tests
#'
#' List exact finite-parameter embeddings used by \code{\link{lrtestSFA}},
#' including scale changes, singular restrictions and selected limiting cases.
#' @param restricted,alternative Optional distribution names to filter the
#'   registry.
#'   Use `"tnormal_scaling"` for the scaling specification.
#'   Ordinary distribution aliases are accepted.
#' @param includeLimits Include separately recognized limiting relationships,
#'   default `FALSE`.
#' @details
#' The finite entries cover the implemented distributional embeddings among the
#' nineteen families, including both truncated-normal specifications.
#' Nested equations within one family are checked dynamically and need no row.
#' A listed pair still requires a well-posed declared likelihood domain,
#' compatible designs and a feasible parameter
#' mapping for the fitted models.
#' The registry is descriptive and never bypasses those checks.
#'
#' With `scaleMapping = "unchanged"`, the larger model uses the restricted
#' scale.
#' Other entries give its scale as a function of restricted-model parameters.
#' A constant must be representable in the larger scale design whenever a
#' nonzero or shape-dependent scale shift is needed.
#' Truncated-normal scaling uses its native `tau`, `cu` and scaling slopes.
#' An ordinary truncated-normal model embeds into a scaling model only with
#' constant restricted location and scale.
#' The reverse embedding requires its location design to span indicators for
#' every distinct retained scaling-design row.
#' Ordinary continuous location regressors generally do not meet that condition.
#'
#' Regular finite restrictions use a chi-squared reference by default.
#' Half-normal within folded-normal uses a restricted-null parametric bootstrap.
#' Exponential within beta-exponential also uses bootstrap, because `b` and
#' the scale are unidentified separately under `a = 1`.
#' The current sfacross interface requires scale intercepts.
#' A finite optimizer bound active at the embedded null also requires bootstrap.
#' Original restricted fits must pass regular interior inference checks.
#'
#' Selected limits are listed for interpretation only.
#' They are not finite embeddings in the current bounded numerical models and
#' cannot be used for automatic LR calibration.
#' Shared fixed-shape intersections do not make an entire fitted family nested.
#' For example, the gamma shape-two limit of weighted exponential does not
#' contain the whole gamma family.
#' Families with no cross-family finite embedding, such as inverse Gaussian,
#' Birnbaum-Saunders and Lindley, still support within-family equation tests and
#' the separately implemented Gaussian no-inefficiency comparison.
#' @return A data frame with restricted and alternative specifications,
#' restriction, scale mapping, geometry, finite-embedding flag, registry ID and
#' default calibration description.
#' Attribute `families` lists all nineteen ordinary distribution names.
#' @seealso \code{\link{lrtestSFA}}, \code{\link{vuongtestSFA}}
#' @examples
#' nestingSFA()
#' nestingSFA(alternative = "gengamma")
#' nestingSFA(includeLimits = TRUE)
#' @export
nestingSFA <- function(
  restricted = NULL,
  alternative = NULL,
  includeLimits = FALSE
) {
  .sfa_logical(includeLimits, "includeLimits")
  key <- function(x) {
    if (is.null(x)) {
      return(NULL)
    }
    if (identical(x, "tnormal_scaling")) {
      return(x)
    }
    .sfacross_family(x)$name
  }
  restricted <- key(restricted)
  alternative <- key(alternative)
  out <- .sfa_nesting_registry
  keep <- includeLimits | out$finite
  if (!is.null(restricted)) {
    keep <- keep & out$restricted == restricted
  }
  if (!is.null(alternative)) {
    keep <- keep & out$alternative == alternative
  }
  out <- out[keep, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "families") <- names(.sfacross_families)
  out
}

# Select a registry entry without assigning an unverified reference ----------
.sfa_nest_key <- function(object) {
  if (isTRUE(object$scaling)) "tnormal_scaling" else object$udist
}

# Recover one finite or limiting relation in the requested direction ----------
.sfa_nest_entry <- function(a, b) {
  x <- .sfa_nest_key(a)
  y <- .sfa_nest_key(b)
  if (identical(x, y)) {
    return(list(
      id = paste(x, "equations", sep = "__"),
      restricted = x,
      alternative = y,
      finite = TRUE,
      geometry = "regular",
      restriction = "nested equation column spaces",
      scaleMapping = "unchanged"
    ))
  }
  r <- .sfa_nesting_registry
  i <- which(r$restricted == x & r$alternative == y)
  if (!length(i)) {
    return(NULL)
  }
  as.list(r[i, , drop = FALSE])
}

# Recover native blocks and physical predictors ----------
.sfa_nest_parts <- function(object, par = object$mlParam, matrices = NULL) {
  m <- matrices %||% .sfa_diag_matrices(object)
  spec <- .sfacross_family(object$udist, isTRUE(object$scaling))
  take <- function(n) {
    at <- seq.int(offset + 1L, length.out = n)
    offset <<- offset + n
    at
  }
  offset <- 0L
  beta <- take(ncol(m$Xvar))
  if (isTRUE(object$scaling)) {
    delta <- take(ncol(m$uHvar) - 1L)
    tau <- take(1L)
    cu <- take(1L)
    h <- drop(m$uHvar[, -1L, drop = FALSE] %*% par[delta])
    Wu <- par[cu] + 2 * h
    mu <- par[tau] * exp(h)
    location <- integer()
  } else {
    location <- if (spec$location) take(ncol(m$muHvar)) else integer()
    delta <- take(ncol(m$uHvar))
    tau <- cu <- integer()
    Wu <- drop(m$uHvar %*% par[delta])
    mu <- if (length(location)) {
      drop(m$muHvar %*% par[location])
    } else {
      rep(0, nrow(m$Xvar))
    }
  }
  noise <- take(ncol(m$vHvar))
  shape <- take(length(spec$shape))
  list(
    m = m,
    beta = beta,
    location = location,
    delta = delta,
    tau = tau,
    cu = cu,
    noise = noise,
    shape = shape,
    shapes = stats::setNames(par[shape], spec$shape),
    Wu = Wu,
    mu = mu,
    frontier = drop(m$Xvar %*% par[beta]),
    Wv = drop(m$vHvar %*% par[noise])
  )
}

# Solve coordinates only in an identified and compatible design ----------
.sfa_nest_coordinates <- function(X, value, name) {
  if (is.matrix(X) && ncol(X) == 0L && all(abs(value) <= 1e-12)) {
    return(numeric())
  }
  if (!is.matrix(X) || !ncol(X) || qr(X)$rank != ncol(X)) {
    stop(
      paste0("The ", name, " design must have full column rank."),
      call. = FALSE
    )
  }
  answer <- qr.coef(qr(X), value)
  if (
    any(!is.finite(answer)) ||
      max(abs(drop(X %*% answer) - value)) > 1e-8 * max(1, max(abs(value)))
  ) {
    stop(
      paste0("The ", name, " design cannot represent the mapped predictor."),
      call. = FALSE
    )
  }
  as.numeric(answer)
}

# Check containment of complete predictor spaces ----------
.sfa_nest_designs <- function(a, b, entry) {
  A <- .sfa_diag_matrices(a)
  B <- .sfa_diag_matrices(b)
  for (field in c("Xvar", "uHvar", "vHvar")) {
    if (!.sfa_diag_span(A[[field]], B[[field]])) {
      stop(
        "The larger equations do not contain the restricted design spaces.",
        call. = FALSE
      )
    }
  }
  one <- matrix(1, nrow(B$Xvar), 1L)
  shifted <- entry$id %in%
    c(
      "hnormal__gengamma",
      "rayleigh__weibull",
      "rayleigh__nakagami",
      "rayleigh__gengamma",
      "nakagami__gengamma",
      "wexponential__betaexpo"
    )
  if (shifted && !.sfa_diag_span(one, B$uHvar)) {
    stop(
      "The mapped scale requires a constant in the larger scale design.",
      call. = FALSE
    )
  }
  x <- .sfa_nest_key(a)
  y <- .sfa_nest_key(b)
  if (
    x == y &&
      !isTRUE(a$scaling) &&
      !is.null(A$muHvar) &&
      !.sfa_diag_span(A$muHvar, B$muHvar)
  ) {
    stop(
      "The larger location equation does not contain the restricted design.",
      call. = FALSE
    )
  }
  if (x == "tnormal" && y == "tnormal_scaling") {
    if (
      !.sfa_diag_span(A$muHvar, one) ||
        !.sfa_diag_span(A$uHvar, one)
    ) {
      stop(
        "This embedding requires constant restricted location and scale.",
        call. = FALSE
      )
    }
  }
  if (x == "tnormal_scaling" && y == "tnormal") {
    U <- A$uHvar[, -1L, drop = FALSE]
    group <- apply(U, 1L, function(z) {
      paste(sprintf("%.17g", z), collapse = ":")
    })
    group <- match(group, unique(group))
    g <- max(group)
    if (g > ncol(B$muHvar)) {
      stop(
        "The ordinary location design must span all scaling-cell indicators.",
        call. = FALSE
      )
    }
    indicators <- matrix(0, nrow(U), g)
    indicators[cbind(seq_len(nrow(U)), group)] <- 1
    if (!.sfa_diag_span(indicators, B$muHvar)) {
      stop(
        "The ordinary location design must span all scaling-cell indicators.",
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

# Map restricted parameters to native coordinates of the larger model ----------
.sfa_nest_map <- function(a, b, entry, par = a$mlParam, matrices = NULL) {
  if (is.null(matrices)) {
    matrices <- list(.sfa_diag_matrices(a), .sfa_diag_matrices(b))
  }
  z <- .sfa_nest_parts(a, par, matrices[[1L]])
  f <- .sfa_nest_parts(b, matrices = matrices[[2L]])
  out <- rep(0, b$nParm)
  out[f$beta] <- .sfa_nest_coordinates(f$m$Xvar, z$frontier, "frontier")
  out[f$noise] <- .sfa_nest_coordinates(f$m$vHvar, z$Wv, "noise")
  Wu <- z$Wu
  mu <- z$mu
  shape <- z$shapes
  id <- entry$id
  if (
    id %in%
      c(
        "hnormal__gengamma",
        "rayleigh__weibull",
        "rayleigh__nakagami",
        "rayleigh__gengamma"
      )
  ) {
    Wu <- Wu + log(2)
  }
  if (id == "nakagami__gengamma") {
    Wu <- Wu - shape[["log_mu"]]
  }
  if (id == "wexponential__betaexpo") {
    Wu <- Wu - 2 * shape[["log_alpha"]]
  }
  fixed <- switch(
    id,
    hnormal__nakagami = c(log_mu = log(.5)),
    hnormal__gengamma = c(log_d = 0, log_p = log(2)),
    exponential__gamma = c(log_P = 0),
    exponential__weibull = c(log_k = 0),
    exponential__gengamma = c(log_d = 0, log_p = 0),
    exponential__betaexpo = c(log_a = 0, log_b = 0),
    rayleigh__weibull = c(log_k = log(2)),
    rayleigh__nakagami = c(log_mu = 0),
    rayleigh__gengamma = c(log_d = log(2), log_p = log(2)),
    gamma__gengamma = c(log_d = unname(shape[["log_P"]]), log_p = 0),
    nakagami__gengamma = c(
      log_d = log(2) + unname(shape[["log_mu"]]),
      log_p = log(2)
    ),
    weibull__gengamma = c(
      log_d = unname(shape[["log_k"]]),
      log_p = unname(shape[["log_k"]])
    ),
    genexponential__wexponential = c(log_alpha = 0),
    genexponential__betaexpo = c(log_a = log(2), log_b = 0),
    wexponential__betaexpo = c(
      log_a = log(2),
      log_b = -unname(shape[["log_alpha"]])
    ),
    shape
  )
  if (length(f$shape)) {
    labels <- .sfacross_family(b$udist)$shape
    if (!all(labels %in% names(fixed))) {
      stop("The shape mapping is incomplete.")
    }
    out[f$shape] <- fixed[labels]
  }
  if (isTRUE(b$scaling)) {
    coefficients <- .sfa_nest_coordinates(f$m$uHvar, Wu, "scaling")
    out[f$cu] <- coefficients[1L]
    out[f$delta] <- coefficients[-1L] / 2
    h <- exp(drop(f$m$uHvar[, -1L, drop = FALSE] %*% out[f$delta]))
    out[f$tau] <- sum(h * mu) / sum(h^2)
    if (max(abs(out[f$tau] * h - mu)) > 1e-8 * max(1, max(abs(mu)))) {
      stop("The mapped location does not satisfy the scaling restriction.")
    }
  } else {
    out[f$delta] <- .sfa_nest_coordinates(f$m$uHvar, Wu, "scale")
    if (length(f$location)) {
      out[f$location] <- .sfa_nest_coordinates(f$m$muHvar, mu, "location")
    }
  }
  stats::setNames(out, names(b$mlParam))
}

# Verify the rank of the explicit coordinate map ----------
.sfa_nest_jacobian <- function(a, b, entry) {
  p <- a$mlParam
  matrices <- list(.sfa_diag_matrices(a), .sfa_diag_matrices(b))
  J <- matrix(
    0,
    b$nParm,
    length(p),
    dimnames = list(names(b$mlParam), names(p))
  )
  for (j in seq_along(p)) {
    h <- .Machine$double.eps^(1 / 3) * max(1, abs(p[j]))
    plus <- minus <- p
    plus[j] <- p[j] + h
    minus[j] <- p[j] - h
    J[, j] <- (.sfa_nest_map(a, b, entry, plus, matrices) -
      .sfa_nest_map(a, b, entry, minus, matrices)) /
      (2 * h)
  }
  norms <- sqrt(colSums(J^2))
  if (any(!is.finite(J)) || any(norms == 0)) {
    stop("The parameter embedding loses a restricted-model coordinate.")
  }
  singular <- svd(sweep(J, 2L, norms, "/"), nu = 0, nv = 0)$d
  if (length(singular) < length(p) || min(singular) <= 1e-7 * max(singular)) {
    stop("The parameter embedding does not have full restricted-model rank.")
  }
  J
}

# Verify bounds and the embedded null likelihood ----------
.sfa_nest_check <- function(a, b, likelihood = TRUE, tolerance = 1e-5) {
  entry <- .sfa_nest_entry(a, b)
  if (is.null(entry)) {
    stop("No supported nesting is registered in this direction.", call. = FALSE)
  }
  if (!entry$finite) {
    stop(
      paste0(
        "This relationship is a parameter limit, not a finite ",
        "embedding in the fitted numerical model."
      ),
      call. = FALSE
    )
  }
  .sfa_nest_designs(a, b, entry)
  mapped <- .sfa_nest_map(a, b, entry)
  J <- .sfa_nest_jacobian(a, b, entry)
  lower <- b$convergenceDiagnostics$lower
  upper <- b$convergenceDiagnostics$upper
  if (
    length(lower) != b$nParm ||
      length(upper) != b$nParm ||
      anyNA(lower) ||
      anyNA(upper)
  ) {
    stop("The larger fit has no complete recorded optimizer bounds.")
  }
  slack <- 64 * .Machine$double.eps * pmax(1, abs(mapped))
  if (any(mapped < lower - slack | mapped > upper + slack)) {
    stop(
      "The embedded null violates the larger model's parameter bounds.",
      call. = FALSE
    )
  }
  atBound <- any(
    (is.finite(lower) & abs(mapped - lower) <= slack) |
      (is.finite(upper) & abs(mapped - upper) <= slack)
  )
  shape <- .sfacross_family(b$udist)$shape
  if (.sfacross_family(b$udist)$numeric && length(shape)) {
    args <- b$refitSpec$args$control %||% list()
    bounds <- switch(
      b$udist,
      gamma = args$log_P_bounds %||% c(-20, 20),
      nakagami = args$log_mu_bounds %||% c(-20, 20),
      weibull = log(c(.05, 50)),
      c(-20, 20)
    )
    at <- .sfa_nest_parts(b)$shape
    if (any(mapped[at] <= bounds[1L] | mapped[at] >= bounds[2L])) {
      stop(
        "The embedded shape is outside the larger kernel's numeric domain.",
        call. = FALSE
      )
    }
  }
  geometry <- entry$geometry
  if (
    entry$id == "hnormal__foldednormal" &&
      ncol(.sfa_diag_matrices(b)$muHvar) == 0L
  ) {
    geometry <- "regular"
  }
  if (atBound && geometry == "regular") {
    geometry <- "optimizer_boundary"
  }
  record <- c(
    entry,
    list(
      mapped = mapped,
      jacobian = J,
      rank = ncol(J),
      nominalRestrictions = b$nParm - ncol(J),
      calibration = if (geometry == "regular") "chisq" else "bootstrap",
      nullGeometry = geometry,
      nullOnBound = atBound,
      boundsScope = "Feasibility of the embedded null and its local neighborhood"
    )
  )
  if (likelihood) {
    record$densityCheck <- .sfa_nest_density(a, b, record, tolerance)
  }
  record
}

# Evaluate the embedded restriction in the larger model ----------
.sfa_nest_density <- function(a, b, record, tolerance) {
  backend <- .sfa_prediction_backend(b, parm = record$mapped)
  on.exit(.sfa_order_free(backend))
  embedded <- as.numeric(backend$obs_fun(record$mapped))
  restricted <- as.numeric(predict(a, type = "log_density"))
  if (length(embedded) != length(restricted)) {
    stop("Embedded and restricted likelihood rows do not match.")
  }
  gap <- embedded - restricted
  if (
    any(!is.finite(gap)) ||
      max(abs(gap)) > tolerance ||
      abs(sum(gap)) > tolerance ||
      abs(sum(restricted) - a$mlLoglik) > tolerance
  ) {
    stop(
      paste0(
        "The embedded and restricted likelihoods disagree; ",
        "use compatible, more accurate deterministic rules."
      ),
      call. = FALSE
    )
  }
  list(
    passed = TRUE,
    maxDifference = max(abs(gap)),
    totalDifference = sum(gap),
    embeddedLogLik = sum(embedded)
  )
}

# Retry an inaccurate embedded density with a DE reference fit ----------
.sfa_nest_prepare_pair <- function(a, b, control, tolerance) {
  record <- .sfa_nest_check(a, b, likelihood = FALSE, tolerance = tolerance)
  initial <- .sfa_diag_capture(.sfa_nest_density(a, b, record, tolerance))
  if (is.null(initial$error)) {
    record$densityCheck <- initial$value
    return(list(a = a, b = b, record = record, fallback = NULL))
  }
  if (!is.null(control$intRule) && control$intRule != "de") {
    .sfa_diag_failure(initial$error, embedding = record)
  }
  numerical <- function(x) {
    .sfacross_family(x$udist)$numeric &&
      !x$intRuleUsed %in% c("analytic", "pcf")
  }
  if (!numerical(a) && !numerical(b)) {
    .sfa_diag_failure(initial$error, embedding = record)
  }
  original <- c(restricted = a$intRuleUsed, alternative = b$intRuleUsed)
  originalStart <- unname(b$mlParam)
  retry <- control
  retry$intRule <- "de"
  if (numerical(a)) {
    a <- .sfa_diag_refit(a, control = retry)
  }
  record <- .sfa_nest_check(a, b, likelihood = FALSE, tolerance = tolerance)
  if (numerical(b)) {
    b <- .sfa_diag_refit(
      b,
      control = retry,
      changes = list(start = unname(record$mapped))
    )
    attr(b, "diagnosticOriginalStart") <- originalStart
  }
  record <- .sfa_nest_check(a, b, tolerance = tolerance)
  list(
    a = a,
    b = b,
    record = record,
    fallback = list(
      reason = initial$error,
      originalRules = original,
      referenceRules = c(
        restricted = a$intRuleUsed,
        alternative = b$intRuleUsed
      ),
      restrictedNotes = attr(a, "diagnosticRefit"),
      alternativeNotes = attr(b, "diagnosticRefit")
    )
  )
}

# Refit on an explicitly finer DE grid through the shared optimizer ----------
.sfa_nest_refit_grid <- function(fit, control) {
  h <- fit$intInfo$h %||% fit$intInfo$grid_selection$h
  M <- fit$intInfo$M %||% fit$intInfo$grid_selection$M
  if (!is.numeric(h) || !is.numeric(M)) {
    stop("The fitted DE grid has no spacing or window metadata.")
  }
  generator <- if (.shape_specs[[fit$udist]]$de_data == "t01") {
    de_tanhsinh01_nodes_log
  } else {
    de_expsinh_nodes_log
  }
  finer <- fit
  # Positive nodes above exp(300) overflow second moments in R kernels.
  # Their Gaussian convolution weight is negligible at finite scales.
  gridArgs <- list(h = h / 2, M = 2L * M + ceiling(2 / h))
  if (.shape_specs[[fit$udist]]$de_data != "t01") {
    gridArgs$logt_max <- 300
  }
  de <- do.call(generator, gridArgs)
  de$h <- h / 2
  de$M <- 2L * M + ceiling(2 / h)
  finer$intInfo$de <- de
  backend <- .sfa_prediction_backend(finer)
  on.exit(.sfa_order_free(backend))
  args <- .sfa_fit_merge(.sfa_refit_spec(fit)$args, .sfa_control_args(control))
  numerical <- .sfa_control_resolve(args$control %||% list())
  sequence <- .sfa_stage_sequence(
    method = args$method %||% "bfgs",
    itermax = args$itermax %||% 2000L,
    sequence = args$optimSequence,
    parscale = numerical$parscale,
    parscale_method = numerical$parscale_method,
    nParm = fit$nParm
  )
  options <- numerical
  options$seed <- args$seed %||% 12345L
  options$printInfo <- options$warn_nonconvergence <- FALSE
  result <- .sfa_run_stages(backend, fit$mlParam, sequence, options)
  names(result$mlParam) <- names(fit$mlParam)
  fit$startVal <- fit$mlParam
  fit$mlParam <- result$mlParam
  fit$mlLoglik <- result$loglik
  fit$gradient <- result$gradient
  fit$gradientNorm <- sqrt(sum(result$gradient^2))
  fit$gradL_OBS <- result$mleObj$gradL_OBS
  fit$hessianAD <- result$hessian
  H <- if (identical(fit$hessianType, "Analytic Hessian")) {
    result$hessian
  } else {
    -crossprod(fit$gradL_OBS)
  }
  fit$invHessian <- if (all(is.finite(H))) {
    invHess_fun(H)
  } else {
    matrix(NA_real_, fit$nParm, fit$nParm)
  }
  dimnames(fit$invHessian) <- list(names(fit$mlParam), names(fit$mlParam))
  checked <- fit
  checked$convergenceDiagnostics <- result$mleObj$convergenceDiagnostics
  .sfa_diag_same_bounds(fit, checked)
  fit$convergenceDiagnostics <- checked$convergenceDiagnostics
  fit$optim_stages <- result$optim_stages
  fit$optimSequence <- sequence
  fit$optType <- paste(toupper(tail(sequence, 1L)[[1L]]$method), "max.")
  fit$optStatus <- result$mleObj$message %||% ""
  fit$nIter <- result$mleObj$iterations %||% result$mleObj$ni %||% NA_integer_
  fit$startLoglik <- result$startLoglik
  fit$mlDate <- format(
    Sys.time(),
    "Model was estimated on : %b %a %d, %Y at %H:%M"
  )
  fit$intInfo <- backend$intInfo
  fit$dataTable$logL_OBS <- result$mleObj$logL_OBS
  X <- .sfa_diag_matrices(fit)$Xvar
  fit$dataTable$mlFitted <- drop(X %*% fit$mlParam[seq_len(fit$nXvar)])
  fit$dataTable$mlResiduals <- .sfa_model_response(fit, fit$modelData) -
    fit$dataTable$mlFitted
  fit$refitSpec$args[names(control)] <- control
  .sfa_portable(fit)
}

# Reselect a final quadrature before rejecting a numerical comparison ----------
.sfa_nest_accuracy_refit <- function(fit, control, check, tolerance,
  refine = TRUE, verify = NULL, scope = "Regular LR fit") {
  refined <- .sfa_diag_refine(fit, refine, check = verify, scope = scope)
  fit <- refined$fit
  refinements <- list(initial = refined$history, afterGrid = list())
  accuracy <- .sfa_diag_accuracy(fit, check, tolerance)
  attempts <- list()
  if (accuracy$passed || !check) {
    return(list(fit = fit, accuracy = accuracy, attempts = attempts,
      refinement = refinements))
  }
  for (j in seq_len(2L)) {
    rule <- fit$intRuleUsed
    if (!rule %in% c("de", "gl", "gh", "gj")) break
    retry <- control
    retry$intRule <- rule
    if (rule != "de") {
      key <- switch(rule, gl = "nGL", gh = "nGH", gj = "nGJ")
      retry$Nodes <- 2L * fit$intInfo[[key]]
    }
    job <- .sfa_diag_capture(if (rule == "de") {
      .sfa_nest_refit_grid(fit, retry)
    } else .sfa_diag_refit(fit, control = retry))
    candidate <- job$value
    attempts[[j]] <- list(error = job$error,
      failureDiagnostics = job$failureDiagnostics,
      convergence = candidate$convergenceDiagnostics,
      notes = job[c("warnings", "messages", "output")])
    if (is.null(candidate)) break
    attr(candidate, "diagnosticRefit") <- job[c("warnings", "messages", "output")]
    refined <- .sfa_diag_refine(candidate, refine, check = verify, scope = scope)
    fit <- refined$fit
    refinements$afterGrid[[j]] <- refined$history
    accuracy <- .sfa_diag_accuracy(fit, check, tolerance)
    attempts[[j]]$accuracy <- accuracy
    if (accuracy$passed) break
  }
  list(fit = fit, accuracy = accuracy, attempts = attempts,
    refinement = refinements)
}

# Generate displaced starts around singular null embeddings ----------
.sfa_nest_starts <- function(a, b, record) {
  starts <- list(fitted = unname(b$mlParam), embedded = unname(record$mapped))
  original <- attr(b, "diagnosticOriginalStart")
  if (!is.null(original)) {
    starts$originalRule <- original
  }
  f <- .sfa_nest_parts(b, record$mapped)
  if (record$id == "hnormal__foldednormal") {
    M <- f$m$muHvar
    referenceScale <- stats::median(exp(f$Wu / 2))
    nc <- ncol(M)
    directions <- diag(nc)
    directions <- cbind(directions, rep(1, nc), rep(c(1, -1), length.out = nc))
    for (j in seq_len(ncol(directions))) {
      d <- directions[, j]
      rms <- sqrt(mean(drop(M %*% d)^2))
      if (!is.finite(rms) || rms == 0) {
        next
      }
      for (amplitude in c(.5, 1.5)) {
        p <- record$mapped
        p[f$location] <- amplitude * referenceScale * d / rms
        mu <- abs(drop(M %*% p[f$location]))
        su <- exp(f$Wu / 2)
        ratio <- mu / su
        priorMean <- su *
          sqrt(2 / pi) *
          exp(-ratio^2 / 2) +
          mu * (2 * stats::pnorm(ratio) - 1)
        change <- a$S * (priorMean - su * sqrt(2 / pi))
        if (length(f$beta)) {
          p[f$beta] <- p[f$beta] +
            qr.coef(qr(f$m$Xvar), change)
        }
        starts[[paste0("location", j, "_", amplitude)]] <- unname(p)
      }
    }
  }
  if (
    record$id == "exponential__betaexpo" &&
      record$nullGeometry != "regular"
  ) {
    shapeLower <- pmax(b$convergenceDiagnostics$lower[f$shape], -20)
    shapeUpper <- pmin(b$convergenceDiagnostics$upper[f$shape], 20)
    profile <- function(values, coordinate) {
      center <- record$mapped[f$shape[coordinate]]
      lo <- shapeLower[coordinate]
      hi <- shapeUpper[coordinate]
      values[values < lo] <- (center + lo) / 2
      values[values > hi] <- (center + hi) / 2
      unique(exp(values))
    }
    for (bvalue in profile(log(c(.25, 1, 4, 16)), 2L)) {
      for (avalue in profile(log(c(.75, 1.4)), 1L)) {
        p <- record$mapped
        factor <- digamma(avalue + bvalue) - digamma(bvalue)
        Wu <- .sfa_nest_parts(a)$Wu - 2 * log(factor)
        p[f$delta] <- .sfa_nest_coordinates(f$m$uHvar, Wu, "scale")
        p[f$shape] <- log(c(avalue, bvalue))
        starts[[paste0("beta", avalue, "_", bvalue)]] <- unname(p)
      }
    }
  }
  lower <- b$convergenceDiagnostics$lower
  upper <- b$convergenceDiagnostics$upper
  valid <- vapply(
    starts,
    function(p) {
      length(p) == b$nParm && all(is.finite(p)) && all(p >= lower & p <= upper)
    },
    logical(1)
  )
  starts <- starts[valid]
  duplicate <- duplicated(vapply(
    starts,
    function(p) {
      paste(sprintf("%.16g", p), collapse = ":")
    },
    ""
  ))
  starts[!duplicate]
}

# Check constrained bootstrap optima ----------
.sfa_nest_boot_reasons <- function(fit) {
  reasons <- .sfa_diag_reasons(fit, interior = FALSE)
  d <- fit$convergenceDiagnostics
  active <- any(c(d$active_lower, d$active_upper), na.rm = TRUE)
  if (!isTRUE(d$kkt2) || (!active && !isTRUE(d$information_valid))) {
    reasons <- c(reasons, "The bootstrap fit failed its curvature checks.")
  }
  unique(reasons)
}

# Check an optimized alternative using the selected null geometry ----------
.sfa_nest_full_reasons <- function(fit, record) {
  if (isTRUE(record$bootstrap) && record$geometry == "regular") {
    return(.sfa_nest_boot_reasons(fit))
  }
  .sfa_diag_reasons(fit, interior = record$nullGeometry == "regular")
}

# Fit the larger model from its fitted and exact embedded null starts ----------
.sfa_nest_fit_full <- function(a, b, record, data, control,
  existing = FALSE, tolerance = 1e-5, refine = TRUE) {
  verify <- function(f) .sfa_nest_full_reasons(f, record)
  polish <- function(f) .sfa_diag_refine(f, refine, check = verify,
    scope = paste("Registered LR alternative:", record$nullGeometry))
  prior <- NULL
  if (existing && record$nullGeometry == "regular" &&
    b$mlLoglik >= a$mlLoglik - tolerance &&
    is.null(attr(b, "diagnosticOriginalStart"))) {
    prior <- polish(b)
    if (!refine || !length(verify(prior$fit))) {
      attempts <- if (prior$history$attempted) {
        list(existing = list(initialLogLik = b$mlLoglik,
          logLik = prior$fit$mlLoglik, refinement = prior$history))
      } else list()
      reasons <- verify(prior$fit)
      values <- c(b$mlLoglik, vapply(prior$history$attempts,
        function(z) z$logLik %||% NA_real_, numeric(1)))
      if (any(values > prior$fit$mlLoglik + tolerance, na.rm = TRUE)) {
        reasons <- c(reasons, "A higher alternative criterion remains unverified.")
      }
      return(list(fit = prior$fit, attempts = attempts, reasons = reasons,
        refinement = prior$history, selectedStart = "existing"))
    }
  }
  starts <- .sfa_nest_starts(a, b, record)
  fits <- histories <- attempts <- list()
  if (existing) {
    r <- prior %||% polish(b)
    fits$existing <- r$fit
    histories$existing <- r$history
    attempts$existing <- list(initialLogLik = b$mlLoglik,
      logLik = r$fit$mlLoglik, convergence = r$fit$convergenceDiagnostics,
      refinement = r$history, notes = "Supplied larger fit")
  }
  for (name in names(starts)) {
    job <- .sfa_diag_capture(.sfa_diag_refit(b, data, control,
      changes = list(start = starts[[name]])))
    initial <- job$value
    refined <- if (!is.null(initial)) polish(initial) else NULL
    fit <- if (!is.null(refined)) .sfa_portable(refined$fit) else NULL
    attempts[[name]] <- list(start = starts[[name]], error = job$error,
      failureDiagnostics = job$failureDiagnostics,
      initialLogLik = initial$mlLoglik, logLik = fit$mlLoglik,
      convergence = fit$convergenceDiagnostics,
      refinement = refined$history, notes = attr(fit, "diagnosticRefit"))
    if (!is.null(fit)) {
      fits[[name]] <- fit
      histories[[name]] <- refined$history
    }
  }
  if (!length(fits)) {
    .sfa_diag_failure("Every larger-model start failed.", attempts = attempts)
  }
  values <- vapply(fits, function(z) z$mlLoglik, numeric(1))
  eligible <- vapply(fits, function(z) !length(verify(z)), logical(1))
  best <- .sfa_best_start(values, eligible)
  fit <- fits[[best]]
  reasons <- verify(fit)
  seen <- unlist(lapply(attempts, function(z) {
    c(z$initialLogLik, z$logLik, vapply(z$refinement$attempts,
      function(a) a$logLik %||% NA_real_, numeric(1)))
  }))
  if (any(c(values, seen) > fit$mlLoglik + tolerance, na.rm = TRUE)) {
    reasons <- c(reasons, "A higher alternative criterion remains unverified.")
  }
  list(fit = fit, attempts = attempts, reasons = reasons,
    refinement = histories[[best]], selectedStart = names(fits)[best])
}

# Check the noise domain for singular endpoint densities ----------
.sfa_nest_domain <- function(object) {
  family <- object$udist
  shapeName <- switch(
    family,
    gamma = "log_P",
    weibull = "log_k",
    nakagami = "log_mu",
    gengamma = "log_d",
    betaexpo = "log_a",
    NULL
  )
  guarded <- family %in% c("lognormal", "gb2")
  z <- .sfa_nest_parts(object)
  lower <- object$convergenceDiagnostics$lower
  upper <- object$convergenceDiagnostics$upper
  if (
    length(lower) != object$nParm ||
      length(upper) != object$nParm ||
      anyNA(lower) ||
      anyNA(upper)
  ) {
    return(list(
      passed = FALSE,
      reasons = "Recorded parameter bounds are missing."
    ))
  }
  if (!is.null(shapeName)) {
    shapes <- .sfacross_family(family)$shape
    coordinate <- z$shape[match(shapeName, shapes)]
    kernel <- switch(
      family,
      gamma = object$refitSpec$args$control$log_P_bounds %||% c(-20, 20),
      nakagami = object$refitSpec$args$control$log_mu_bounds %||% c(-20, 20),
      weibull = log(c(.05, 50)),
      c(-20, 20)
    )
    threshold <- if (family == "nakagami") log(.5) else 0
    guarded <- max(lower[coordinate], kernel[1L]) < threshold
  }
  if (!guarded) {
    return(list(
      passed = TRUE,
      reasons = character(),
      positiveNoiseRequired = FALSE
    ))
  }
  V <- z$m$vHvar
  floors <- rep(0, nrow(V))
  for (j in seq_len(ncol(V))) {
    value <- rep(0, nrow(V))
    positive <- V[, j] > 0
    negative <- V[, j] < 0
    value[positive] <- V[positive, j] * lower[z$noise[j]]
    value[negative] <- V[negative, j] * upper[z$noise[j]]
    floors <- floors + value
  }
  passed <- all(is.finite(floors)) && all(is.finite(exp(-floors / 2)))
  reason <- if (passed) {
    character()
  } else {
    paste0(
      "The declared ",
      family,
      " domain does not exclude zero-noise ",
      "likelihood singularities. Declare a positive noise-variance floor ",
      "with an appropriate bounded optimizer before requesting LR inference."
    )
  }
  list(
    passed = passed,
    reasons = reason,
    positiveNoiseRequired = TRUE,
    logVarianceLowerBound = floors
  )
}

# Compare a registered pair using the correct finite-null calibration ----------
.sfa_nest_lr <- function(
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
  refine = TRUE
) {
  autoCalibration <- identical(calibration, "auto")
  initial <- .sfa_nest_check(a, b, likelihood = FALSE, tolerance = accuracyTol)
  if (initial$nominalRestrictions <= 0) {
    stop(
      "The registered comparison adds no independent parameters.",
      call. = FALSE
    )
  }
  if (autoCalibration) {
    calibration <- initial$calibration
  }
  if (calibration == "chisq" && initial$calibration != "chisq") {
    stop(
      paste0(
        "This null is singular or lies on an optimizer bound; ",
        "use 'bootstrap' or 'none'."
      ),
      call. = FALSE
    )
  }
  domains <- list(
    restricted = .sfa_nest_domain(a),
    alternative = .sfa_nest_domain(b)
  )
  domainReasons <- unique(unlist(lapply(domains, function(x) x$reasons)))
  if (length(domainReasons)) {
    identity <- .sfa_diag_capture(.sfa_nest_density(a, b, initial, accuracyTol))
    initial$densityCheck <- identity$value
    raw <- 2 * (b$mlLoglik - a$mlLoglik)
    reasons <- c(domainReasons, identity$error)
    return(.sfa_diag_result(
      c(`2*Delta logLik` = raw),
      NA_real_,
      "Nested frontier comparison with an unverified likelihood domain",
      paste(initial$restricted, "versus", initial$alternative),
      reasons = reasons,
      calibration = calibration,
      bootstrap = NULL,
      nesting = initial,
      domainChecks = domains,
      rawStatistic = raw,
      attempts = list(),
      reference = "Supplied finite local fit criteria",
      fits = list(restricted = a, alternative = b)
    ))
  }
  first <- .sfa_nest_accuracy_refit(a, control, checkAccuracy, accuracyTol,
    refine = refine)
  a <- .sfa_portable(first$fit)
  prepared <- .sfa_nest_prepare_pair(a, b, control, accuracyTol)
  a <- .sfa_portable(prepared$a)
  b <- .sfa_portable(prepared$b)
  record <- prepared$record
  if (record$nominalRestrictions <= 0) {
    stop(
      "The registered comparison adds no independent parameters.",
      call. = FALSE
    )
  }
  if (autoCalibration) {
    calibration <- record$calibration
  }
  if (calibration == "chisq" && record$calibration != "chisq") {
    stop(
      paste0(
        "This null is singular or lies on an optimizer bound; ",
        "use 'bootstrap' or 'none'."
      ),
      call. = FALSE
    )
  }
  record$bootstrap <- calibration == "bootstrap"
  search <- .sfa_nest_fit_full(
    a,
    b,
    record,
    b$modelData,
    control,
    existing = TRUE,
    tolerance = accuracyTol,
    refine = refine
  )
  second <- .sfa_nest_accuracy_refit(
    search$fit,
    control,
    checkAccuracy,
    accuracyTol,
    refine = refine,
    verify = function(f) .sfa_nest_full_reasons(f, record),
    scope = paste("Registered LR alternative:", record$nullGeometry)
  )
  b <- .sfa_portable(second$fit)
  # Recompute the map and density check using the selected fitted rule.
  record <- .sfa_nest_check(a, b, tolerance = accuracyTol)
  record$bootstrap <- calibration == "bootstrap"
  raw <- 2 * (b$mlLoglik - a$mlLoglik)
  statistic <- if (raw >= -accuracyTol) max(0, raw) else raw
  accuracy <- list(
    restricted = if (is.null(prepared$fallback)) {
      first$accuracy
    } else {
      .sfa_diag_accuracy(a, checkAccuracy, accuracyTol)
    },
    alternative = second$accuracy,
    embedding = record$densityCheck
  )
  searchReasons <- setdiff(
    search$reasons,
    .sfa_nest_full_reasons(search$fit, record)
  )
  reasons <- unique(c(
    .sfa_diag_reasons(a),
    searchReasons,
    .sfa_nest_full_reasons(b, record)
  ))
  if (raw < -accuracyTol) {
    reasons <- c(reasons, "The larger model has a materially lower likelihood.")
  }
  if (any(!vapply(accuracy, function(z) isTRUE(z$passed), logical(1)))) {
    reasons <- c(
      reasons,
      "Final diagnostic quadrature sensitivity is too large."
    )
  }
  p <- NA_real_
  boot <- NULL
  if (!length(reasons) && calibration == "chisq") {
    p <- stats::pchisq(
      statistic,
      record$nominalRestrictions,
      lower.tail = FALSE
    )
  }
  if (!length(reasons) && calibration == "bootstrap") {
    worker <- function(i) {
      .sfa_diag_capture({
        data <- .sfa_parametric_data(a)
        restricted <- .sfa_diag_refit(a, data, control)
        first <- .sfa_nest_accuracy_refit(
          restricted,
          control,
          checkAccuracy,
          accuracyTol,
          refine = refine, verify = .sfa_nest_boot_reasons,
          scope = "Restricted bootstrap LR fit"
        )
        restricted <- first$fit
        why <- .sfa_nest_boot_reasons(restricted)
        if (length(why)) {
          .sfa_diag_failure(
            paste(why, collapse = " "),
            restricted = restricted$convergenceDiagnostics,
            notes = attr(restricted, "diagnosticRefit")
          )
        }
        embedding <- .sfa_nest_check(
          restricted,
          b,
          likelihood = FALSE,
          tolerance = accuracyTol
        )
        if (embedding$id != record$id || embedding$rank != record$rank) {
          stop("The simulated null changed its declared embedding or rank.")
        }
        embedding$bootstrap <- TRUE
        search <- .sfa_nest_fit_full(
          restricted,
          b,
          embedding,
          data,
          control,
          tolerance = accuracyTol,
          refine = refine
        )
        second <- .sfa_nest_accuracy_refit(
          search$fit,
          control,
          checkAccuracy,
          accuracyTol,
          refine = refine,
          verify = function(f) .sfa_nest_full_reasons(f, embedding),
          scope = paste("Bootstrap LR alternative:", embedding$nullGeometry)
        )
        full <- second$fit
        embedding <- .sfa_nest_check(restricted, full, tolerance = accuracyTol)
        embedding$bootstrap <- TRUE
        value <- 2 * (full$mlLoglik - restricted$mlLoglik)
        searchReasons <- setdiff(
          search$reasons,
          .sfa_nest_full_reasons(search$fit, embedding)
        )
        why <- unique(c(searchReasons, .sfa_nest_full_reasons(full, embedding)))
        if (length(why) || value < -accuracyTol) {
          .sfa_diag_failure(
            "The simulated larger fit could not be verified.",
            reasons = why,
            attempts = search$attempts,
            restricted = restricted$convergenceDiagnostics
          )
        }
        firstCheck <- first$accuracy
        secondCheck <- second$accuracy
        if (!firstCheck$passed || !secondCheck$passed) {
          .sfa_diag_failure(
            "A simulated pair failed its final accuracy check.",
            restricted = firstCheck,
            full = secondCheck,
            accuracyRefits = list(
              restricted = first$attempts,
              full = second$attempts
            ),
            attempts = search$attempts
          )
        }
        list(
          statistic = max(0, value),
          nesting = embedding,
          attempts = search$attempts,
          selectedStart = search$selectedStart,
          restrictedConvergence = restricted$convergenceDiagnostics,
          convergence = full$convergenceDiagnostics,
          accuracy = list(restricted = firstCheck, full = secondCheck),
          accuracyRefits = list(
            restricted = first$attempts,
            full = second$attempts
          ),
          refinement = list(restricted = first$refinement,
            alternative = list(search = search$refinement,
              accuracy = second$refinement))
        )
      })
    }
    environment(worker) <- list2env(
      list(
        a = a,
        b = b,
        record = record,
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
  .sfa_diag_result(
    c(LR = statistic),
    p,
    "Nested frontier LR test",
    paste(record$restricted, "versus", record$alternative),
    if (record$nullGeometry == "regular") {
      c(df = record$nominalRestrictions)
    } else {
      NULL
    },
    reasons,
    calibration = calibration,
    refine = refine,
    refinement = list(restricted = first$refinement,
      alternative = list(search = search$refinement,
        accuracy = second$refinement)),
    bootstrap = boot,
    accuracy = accuracy,
    nesting = record,
    domainChecks = domains,
    integrationFallback = prepared$fallback,
    accuracyRefits = list(
      restricted = first$attempts,
      alternative = second$attempts
    ),
    attempts = search$attempts,
    selectedStart = search$selectedStart,
    rawStatistic = raw,
    boundaryCandidate = FALSE,
    reference = "Restricted frontier likelihood",
    fits = list(restricted = a, alternative = b)
  )
}
