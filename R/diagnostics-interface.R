################################################################################
#
# R functions for the sfaR package
#
################################################################################

# Validate the scope and stored data for single-frontier diagnostics ----------
.sfa_diag_require <- function(object) {
  object <- .sfa_boot_base(object)
  if (
    !identical(class(object), "sfacross") ||
      !is.null(object$likelihoodRole)
  ) {
    stop("These diagnostics require an ordinary sfacross fit.", call. = FALSE)
  }
  .sfacross_family(object$udist, isTRUE(object$scaling))
  data <- object$modelData
  w <- .sfa_boot_weights(object)
  if (
    !is.data.frame(data) ||
      !nrow(data) ||
      is.null(object$modelInfo) ||
      length(w) != nrow(data) ||
      any(!is.finite(w)) ||
      any(abs(w - 1) > 64 * .Machine$double.eps)
  ) {
    stop(
      paste0(
        "Diagnostics require stored model data and unit weights on ",
        "every retained row."
      ),
      call. = FALSE
    )
  }
  if (
    any(c(".sfa_boot_response", ".sfa_boot_selected") %in% names(data)) &&
      !isTRUE(attr(object, "diagnosticResponse"))
  ) {
    stop("Reserved simulation columns are present in the data.", call. = FALSE)
  }
  if (
    length(object$mlParam) != object$nParm ||
      any(!is.finite(object$mlParam)) ||
      !is.finite(object$mlLoglik)
  ) {
    stop(
      "Finite fitted coefficients and log likelihood are required.",
      call. = FALSE
    )
  }
  object
}

# Retain diagnostic context when a refit cannot be used ----------
.sfa_diag_failure <- function(message, ...) {
  stop(structure(
    list(message = message, call = NULL, diagnostics = list(...)),
    class = c("sfaDiagnosticError", "error", "condition")
  ))
}

# Capture job output and preserve structured failure diagnostics ----------
.sfa_diag_capture <- function(expr) {
  details <- NULL
  job <- .sfa_capture_job(tryCatch(
    force(expr),
    sfaDiagnosticError = function(e) {
      details <<- e$diagnostics
      stop(e)
    }
  ))
  job$failureDiagnostics <- details
  job
}

# Restrict refitting controls to numerical and optimizer settings ----------
.sfa_diag_control <- function(x) {
  blocked <- c(
    "formula",
    "muhet",
    "uhet",
    "vhet",
    "data",
    "subset",
    "weights",
    "wscale",
    "S",
    "udist",
    "scaling",
    "logDepVar",
    "start",
    "printInfo",
    "warn_nonconvergence"
  )
  x <- .sfa_control_args(x)
  allowed <- setdiff(names(formals(sfacross)), c(blocked, "..."))
  if (
    !is.list(x) ||
      (length(x) &&
        (is.null(names(x)) ||
          anyDuplicated(names(x)) ||
          !all(names(x) %in% allowed)))
  ) {
    stop(
      "'refitControl' must contain named numerical fitting controls.",
      call. = FALSE
    )
  }
  if (!is.null(x$intRule)) {
    x$intRule <- .sfa_choice(
      x$intRule,
      c("auto", "analytic", "pcf", "gl", "gh", "gj", "de", "sl"),
      "intRule"
    )
  }
  if (identical(x$intRule, "sl")) {
    stop(
      "Diagnostic refits use deterministic likelihoods; choose quadrature.",
      call. = FALSE
    )
  }
  x
}

# Refit with frozen equations and capture initialization messages ----------
.sfa_diag_refit <- function(
  object,
  data = object$modelData,
  control = list(),
  changes = list(),
  warm = TRUE
) {
  controls <- control
  if (identical(object$intRuleUsed, "sl") && is.null(controls$intRule)) {
    controls$intRule <- "de"
  }
  if (identical(controls$intRule, "auto") && object$udist == "birnsaun") {
    controls$intRule <- "de"
  }
  controls$wscale <- FALSE
  controls <- .sfa_fit_merge(controls, changes)
  job <- .sfa_capture_job(.sfa_refit(
    object,
    data,
    rep(1, nrow(data)),
    changes = controls,
    warmStart = warm
  ))
  if (!is.null(job$error)) {
    .sfa_diag_failure(
      job$error,
      refit = job[c("warnings", "messages", "output")]
    )
  }
  fit <- job$value
  matched <- match(rownames(fit$modelData), rownames(object$modelData))
  if (anyNA(matched)) {
    stop("A diagnostic refit lost its row mapping.")
  }
  fit$rowIndex <- object$rowIndex[matched]
  if (".sfa_boot_response" %in% names(data)) {
    attr(fit, "diagnosticResponse") <- TRUE
  }
  attr(fit, "diagnosticRefit") <- job[c("warnings", "messages", "output")]
  fit
}

# Prepare a portable reference without changing the original fit ----------
.sfa_diag_prepare <- function(object, control) {
  object <- .sfa_diag_require(object)
  original <- object$intRuleUsed
  if (original == "sl" || length(control)) {
    object <- .sfa_diag_refit(object, control = control)
  }
  object <- .sfa_portable(object)
  attr(object, "originalIntegration") <- original
  object
}

# Collect reasons that preclude regular interior inference ----------
.sfa_diag_reasons <- function(object, interior = TRUE) {
  d <- object$convergenceDiagnostics
  reasons <- character()
  if (!isTRUE(d$backend_success) || !isTRUE(d$kkt1) || !isTRUE(d$feasible)) {
    reasons <- c(reasons, "The fit did not pass the optimizer and KKT1 checks.")
  }
  if (
    interior &&
      (!isTRUE(d$kkt2) ||
        !isTRUE(d$information_valid) ||
        any(c(d$active_lower, d$active_upper), na.rm = TRUE))
  ) {
    reasons <- c(reasons, "Regular interior curvature checks did not pass.")
  }
  if (.sfa_order_inference_failed(object)) {
    reasons <- c(reasons, "The fitted quadrature accuracy check did not pass.")
  }
  unique(reasons)
}

# Compare the fitted density with a finer deterministic rule ----------
.sfa_diag_accuracy <- function(object, check, tolerance) {
  .sfa_logical(check, "checkAccuracy")
  tolerance <- .sfa_number(tolerance, "accuracyTol", 0, strict = TRUE)
  rule <- object$intRuleUsed
  if (!check || rule %in% c("analytic", "pcf")) {
    return(list(
      passed = TRUE,
      checked = rule %in% c("analytic", "pcf"),
      rule = rule,
      note = if (!check) {
        "Check disabled"
      } else {
        "Analytic density"
      },
      maxDifference = 0
    ))
  }
  job <- .sfa_capture_job({
    finer <- object
    if (rule %in% c("gl", "gh", "gj")) {
      key <- switch(rule, gl = "nGL", gh = "nGH", gj = "nGJ")
      finer$intInfo[[key]] <- 2L * object$intInfo[[key]]
      finer$intInfo$gH <- finer$intInfo$gL <- NULL
    } else if (rule == "de") {
      h <- object$intInfo$h %||% object$intInfo$grid_selection$h
      M <- object$intInfo$M %||% object$intInfo$grid_selection$M
      if (!is.numeric(h) || !is.numeric(M)) {
        stop("The fitted DE grid has no spacing or window metadata.")
      }
      domain <- if (.shape_specs[[object$udist]]$de_data == "t01") {
        "unit"
      } else "positive"
      finer$intInfo$de <- .sfa_de_probe(domain,
        list(h = h, M = M, smax = h * M,
          logt_max = object$intInfo$logt_max %||%
            .sfa_de_logmax(object$udist)), "tail")
    } else {
      stop("A deterministic fitted integration rule is required.")
    }
    a <- predict(object, type = "log_density")
    b <- predict(finer, type = "log_density")
    gap <- abs(a - b)
    list(
      passed = all(is.finite(gap)) &&
        max(gap) <= tolerance &&
        abs(sum(a - b)) <= tolerance,
      checked = TRUE,
      rule = rule,
      maxDifference = max(gap),
      totalDifference = sum(a - b),
      tolerance = tolerance
    )
  })
  if (!is.null(job$error)) {
    return(list(
      passed = FALSE,
      checked = FALSE,
      rule = rule,
      note = job$error,
      maxDifference = NA_real_
    ))
  }
  job$value
}

# Check that compared fits describe the same independent responses ----------
.sfa_diag_pair <- function(a, b) {
  .sfa_diag_require(a)
  .sfa_diag_require(b)
  da <- a$modelData
  db <- b$modelData
  common <- intersect(names(da), names(db))
  response <- function(x) {
    .sfa_terms_key(
      stats::formula(x$formula, lhs = 1, rhs = 1)[[2L]]
    )
  }
  if (
    !identical(a$S, b$S) ||
      !identical(a$logDepVar, b$logDepVar) ||
      !identical(a$rowIndex, b$rowIndex) ||
      !identical(rownames(da), rownames(db)) ||
      !identical(response(a), response(b)) ||
      !isTRUE(all.equal(
        da[common],
        db[common],
        tolerance = 0,
        check.attributes = TRUE
      )) ||
      !identical(.sfa_model_response(a, da), .sfa_model_response(b, db))
  ) {
    stop(
      paste0(
        "Compare fits with identical rows, shared data, response ",
        "formula, orientation and response interpretation."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Recover the fitted design matrices in their recorded order ----------
.sfa_diag_matrices <- function(object) {
  .sfa_post_matrices(object)$.sfacross_cache
}

# Check whether one finite column space contains another ----------
.sfa_diag_span <- function(small, large, tolerance = 1e-8) {
  if (is.null(small)) {
    return(TRUE)
  }
  if (is.null(large) || nrow(small) != nrow(large)) {
    return(FALSE)
  }
  q <- qr(large, tol = tolerance)
  r <- qr.resid(q, small)
  max(abs(r)) <= tolerance * max(1, max(abs(small)))
}

# Certify supported regular restrictions between frontier models ----------
.sfa_diag_nested <- function(restricted, full) {
  a <- .sfa_diag_matrices(restricted)
  b <- .sfa_diag_matrices(full)
  family <- identical(restricted$udist, full$udist) &&
    identical(restricted$scaling, full$scaling)
  half <- restricted$udist == "hnormal" &&
    full$udist == "tnormal" &&
    !isTRUE(full$scaling)
  if (!family && !half) {
    return(FALSE)
  }
  fields <- c("Xvar", "uHvar", "vHvar", if (family) "muHvar")
  spans <- all(vapply(
    fields,
    function(n) {
      .sfa_diag_span(a[[n]], b[[n]])
    },
    logical(1)
  ))
  if (!spans) {
    return(FALSE)
  }
  shape <- .sfacross_family(restricted$udist)$shape
  for (n in shape) {
    i <- match(n, names(restricted$mlParam))
    j <- match(n, names(full$mlParam))
    if (is.na(i) || is.na(j)) {
      return(FALSE)
    }
    da <- restricted$convergenceDiagnostics
    db <- full$convergenceDiagnostics
    if (
      length(da$lower) != restricted$nParm ||
        length(db$lower) != full$nParm ||
        db$lower[j] > da$lower[i] ||
        db$upper[j] < da$upper[i]
    ) {
      return(FALSE)
    }
  }
  TRUE
}

# Identify familiar nesting relations before directional comparisons ----------
.sfa_diag_relationship <- function(a, b) {
  if (.sfa_diag_nested(a, b) || .sfa_diag_nested(b, a)) {
    return("nested")
  }
  pairs <- list(
    c("exponential", "gamma"),
    c("exponential", "weibull"),
    c("rayleigh", "weibull"),
    c("gamma", "gengamma"),
    c("weibull", "gengamma"),
    c("hnormal", "gengamma"),
    c("hnormal", "foldednormal"),
    c("hnormal", "nakagami"),
    c("rayleigh", "nakagami"),
    c("genexponential", "wexponential"),
    c("exponential", "betaexpo")
  )
  hit <- which(vapply(
    pairs,
    function(z) {
      setequal(z, c(a$udist, b$udist))
    },
    logical(1)
  ))
  if (a$udist != b$udist && length(hit)) {
    pair <- pairs[[hit[1L]]]
    small <- if (a$udist == pair[1L]) a else b
    large <- if (a$udist == pair[2L]) a else b
    A <- .sfa_diag_matrices(small)
    B <- .sfa_diag_matrices(large)
    spans <- all(vapply(
      c("Xvar", "uHvar", "vHvar"),
      function(n) {
        .sfa_diag_span(A[[n]], B[[n]])
      },
      logical(1)
    ))
    constant <- .sfa_diag_span(matrix(1, nrow(B$uHvar), 1L), B$uHvar)
    if (spans && constant) {
      if (large$udist %in% c("foldednormal", "betaexpo")) {
        return("nested_singular")
      }
      return("nested_distribution")
    }
    return("related")
  }
  "overlapping_or_nonnested"
}

# Assemble a test result with availability and numerical information ----------
.sfa_diag_result <- function(
  statistic,
  p.value,
  method,
  data.name,
  parameter = NULL,
  reasons = character(),
  ...
) {
  structure(
    c(
      list(
        statistic = statistic,
        parameter = parameter,
        p.value = p.value,
        method = method,
        data.name = data.name,
        alternative = "the null specification is inadequate",
        available = is.finite(p.value),
        reasons = unique(reasons)
      ),
      list(...)
    ),
    class = c("sfaDiagnostic", "htest")
  )
}

# Fit the Gaussian null with the original noise equation ----------
.sfa_diag_gaussian <- function(object, y = NULL) {
  m <- .sfa_diag_matrices(object)
  X <- m$Xvar
  V <- m$vHvar
  if (is.null(y)) {
    y <- m$Yvar
  }
  if (qr(X)$rank < ncol(X) || qr(V)$rank < ncol(V)) {
    stop("The Gaussian null requires full-rank frontier and noise designs.")
  }
  ols <- stats::lm.fit(X, y)
  s2 <- mean(ols$residuals^2)
  if (!is.finite(s2) || s2 <= 0) {
    stop("The Gaussian null has zero variance.")
  }
  constant <- .sfa_diag_span(matrix(1, length(y), 1L), V)
  if (!constant) {
    startV <- stats::lm.fit(V, rep(log(s2), length(y)))$coefficients
  } else {
    startV <- qr.coef(qr(V), rep(log(s2), length(y)))
  }
  nx <- ncol(X)
  fn <- function(p, gradient = FALSE) {
    e <- y - drop(X %*% p[seq_len(nx)])
    eta <- drop(V %*% p[nx + seq_len(ncol(V))])
    z2 <- e^2 * exp(-eta)
    if (gradient) {
      return(c(-crossprod(X, e * exp(-eta)), crossprod(V, .5 * (1 - z2))))
    }
    sum(.5 * (log(2 * pi) + eta + z2))
  }
  start <- c(ols$coefficients, startV)
  if (ncol(V) == 1L && constant) {
    p <- start
    convergence <- 0L
  } else {
    fit <- stats::optim(
      start,
      fn,
      function(p) fn(p, TRUE),
      method = "BFGS",
      control = list(maxit = 2000, reltol = 1e-12)
    )
    p <- fit$par
    convergence <- fit$convergence
  }
  score <- fn(p, TRUE)
  list(
    coefficients = p,
    logLik = -fn(p),
    nParameters = length(p),
    mean = drop(X %*% p[seq_len(nx)]),
    sd = exp(drop(V %*% p[nx + seq_len(ncol(V))]) / 2),
    success = convergence == 0L && max(abs(score)) < 1e-4,
    gradient = score,
    method = if (ncol(V) == 1L && constant) {
      "Gaussian ML (OLS coefficients, ML variance)"
    } else {
      "Gaussian ML with the fitted noise equation"
    }
  )
}

# Verify that the zero-inefficiency null lies in the model closure ----------
.sfa_diag_zero_closure <- function(object) {
  m <- .sfa_diag_matrices(object)
  field <- if (object$udist == "lognormal") "muHvar" else "uHvar"
  .sfa_diag_span(matrix(1, nrow(object$modelData), 1L), m[[field]])
}

# Check convergence at the Gaussian boundary ----------
.sfa_diag_boundary_ok <- function(fit, null, tolerance) {
  d <- fit$convergenceDiagnostics
  # Vanishing inefficiency loses identification of its nuisance parameters.
  # The Gaussian limit is included explicitly as a closure candidate.
  ordinary <- !length(.sfa_diag_reasons(fit, interior = FALSE))
  near <- abs(fit$mlLoglik - null$logLik) <= tolerance &&
    isTRUE(d$backend_success) &&
    isTRUE(d$feasible)
  ordinary || near
}

# Polish a weak Gaussian-boundary refit before declaring failure ----------
.sfa_diag_zero_fit <- function(object, data, control, tolerance) {
  fit <- .sfa_diag_refit(object, data, control)
  null <- .sfa_diag_gaussian(fit, data$.sfa_boot_response)
  attempts <- list(list(
    convergence = fit$convergenceDiagnostics,
    logLik = fit$mlLoglik,
    notes = attr(fit, "diagnosticRefit")
  ))
  if (!.sfa_diag_boundary_ok(fit, null, tolerance)) {
    polish <- control
    polish$optimSequence <- list(list(method = "nr", iterlim = 200L))
    polish$control$tol <- min(control$control$tol %||% 1e-10, 1e-12)
    job <- .sfa_capture_job(.sfa_diag_refit(fit, data, polish))
    candidate <- job$value
    attempts[[2L]] <- list(
      error = job$error,
      convergence = candidate$convergenceDiagnostics,
      logLik = candidate$mlLoglik,
      notes = attr(candidate, "diagnosticRefit")
    )
    if (
      !is.null(candidate) &&
        (.sfa_diag_boundary_ok(candidate, null, tolerance) ||
          candidate$mlLoglik > fit$mlLoglik)
    ) {
      fit <- candidate
    }
  }
  list(fit = fit, null = null, attempts = attempts)
}

# Build stable RESET additions from the fitted structural frontier ----------
.sfa_diag_reset_design <- function(object, power) {
  data <- object$modelData
  X <- .sfa_diag_matrices(object)$Xvar
  if (qr(X)$rank != ncol(X)) {
    stop("The fitted frontier design is rank deficient.")
  }
  index <- as.numeric(predict(object, type = "frontier"))
  index <- index / max(1, max(abs(index)))
  added <- vapply(power, function(p) index^p, numeric(length(index)))
  residual <- qr.resid(qr(X), added)
  norms <- sqrt(colSums(residual^2))
  keep <- norms > 1e-8 * pmax(1, sqrt(colSums(added^2)))
  residual <- residual[, keep, drop = FALSE]
  if (!ncol(residual)) {
    stop("No RESET powers add independent frontier terms.")
  }
  residual <- sweep(residual, 2L, norms[keep], "/")
  q <- qr(residual, tol = 1e-8)
  df <- q$rank
  if (!df) {
    stop("No RESET powers add independent frontier terms.")
  }
  basis <- qr.Q(q)[, seq_len(df), drop = FALSE] * sqrt(nrow(data))
  columns <- paste0(".sfa_reset_", seq_len(df))
  if (any(columns %in% names(data))) {
    stop("Reserved RESET columns are present.")
  }
  data[columns] <- as.data.frame(basis)
  args <- .sfa_refit_forms(object, .sfa_refit_spec(object)$args)
  f <- args$formula
  rhs <- f[[3L]]
  for (n in columns) {
    rhs <- call("+", rhs, as.name(n))
  }
  f[[3L]] <- rhs
  start <- append(unname(object$mlParam), rep(0, df), after = object$nXvar)
  list(
    data = data,
    formula = f,
    start = start,
    df = df,
    columns = columns,
    powers = power,
    scaling = "Uncentered fitted index"
  )
}

# Summarize replicated tests without silently dropping failed fits ----------
.sfa_diag_boot_report <- function(jobs, observed, minSuccess, tolerance) {
  ok <- vapply(
    jobs,
    function(j) {
      !is.null(j$value) &&
        is.finite(j$value$statistic)
    },
    logical(1)
  )
  values <- vapply(
    jobs,
    function(j) {
      if (is.null(j$value)) NA_real_ else j$value$statistic
    },
    numeric(1)
  )
  good <- sum(ok)
  p <- if (good && good / length(jobs) >= minSuccess) {
    (1 + sum(values[ok] >= observed - tolerance)) / (1 + good)
  } else {
    NA_real_
  }
  list(
    p.value = p,
    successful = good,
    B = length(jobs),
    successRate = mean(ok),
    minSuccess = minSuccess,
    mcse = if (is.finite(p)) sqrt(p * (1 - p) / (good + 1)) else NA_real_,
    statistics = values,
    jobs = jobs,
    note = "Monte Carlo p-value conditional on successful refits"
  )
}

# Choose an efficiency field for the response interpretation ----------
.sfa_diag_statistic <- function(object, statistic = NULL) {
  if (!is.null(statistic)) {
    return(statistic)
  }
  if (isTRUE(object$logDepVar)) {
    if (object$udist == "uniform") "teBC1" else "teBC"
  } else {
    if (object$udist == "uniform") "teU1" else "teU"
  }
}

# Evaluate an influence target on the unchanged original sample ----------
.sfa_diag_target <- function(object, data, target, statistic) {
  if (target == "frontier" || target == "response") {
    value <- predict(object, newdata = data, type = target)
  } else {
    table <- efficiencies(object, newData = data)
    statistic <- .sfa_diag_statistic(object, statistic)
    if (!statistic %in% names(table)) {
      stop("The requested efficiency statistic is unavailable.")
    }
    value <- table[[statistic]]
  }
  if (
    !is.numeric(value) || length(value) != nrow(data) || any(!is.finite(value))
  ) {
    stop("The influence target must be finite on every evaluation row.")
  }
  as.numeric(value)
}

# Whiten score coordinates using actual observed information ----------
.sfa_diag_scores <- function(object) {
  labels <- names(object$mlParam)
  score <- object$gradL_OBS
  H <- object$hessianAD
  check <- .sfa_ic_tic_penalty(H, score, labels)
  if (length(check$reasons)) {
    stop(paste(check$reasons, collapse = " "))
  }
  if (!is.null(colnames(score))) {
    score <- score[, labels, drop = FALSE]
  }
  if (!is.null(rownames(H))) {
    H <- H[labels, labels, drop = FALSE]
  }
  J <- -(H + t(H)) / 2
  d <- sqrt(diag(J))
  C <- sweep(sweep(J, 1L, d, "/"), 2L, d, "/")
  sweep(score, 2L, d, "/") %*% backsolve(chol(C), diag(length(d)))
}

# Obtain real Vuong eigenvalues through a symmetric similarity ----------
.sfa_diag_vuong_weights <- function(a, b) {
  A <- .sfa_diag_scores(a)
  B <- .sfa_diag_scores(b)
  K <- crossprod(cbind(A, B))
  e <- eigen((K + t(K)) / 2, symmetric = TRUE)
  if (min(e$values) < -1e-8 * max(1, max(e$values))) {
    stop("The joint score cross-product is not positive semidefinite.")
  }
  root <- e$vectors %*% diag(sqrt(pmax(0, e$values)), nrow(K))
  signs <- c(rep(-1, ncol(A)), rep(1, ncol(B)))
  W <- crossprod(root, signs * root)
  eigen((W + t(W)) / 2, symmetric = TRUE, only.values = TRUE)$values
}
