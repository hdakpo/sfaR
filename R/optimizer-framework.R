################################################################################
#
# R auxiliary functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Optimizer internal functions for the sfaR package
#-------------------------------------------------------------------------------

# Function for checking suggested packages ----------
check_suggested_optimizer <- function(pkg, method) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      sprintf(
        paste0(
          "Optimizer '%s' requires package '%s'. ",
          "Install it before fitting the model."
        ),
        method,
        pkg
      ),
      call. = FALSE
    )
  }
}

# Extract Scaling Controls ----------
# Extracts the scaling-related controls used by external optimizer adapters.
fo_scaling_control_r <- function(control = list()) {
  control <- control %||% list()
  list(
    parscale = control$parscale %||% NULL,
    parscale_method = control$parscale_method %||% "none",
    parscale_min = control$parscale_min %||% 1e-8,
    parscale_max = control$parscale_max %||% 1e8,
    gradient_scale_floor = control$gradient_scale_floor %||% 1e-6,
    hessian_scale_floor = control$hessian_scale_floor %||% 1e-8,
    start_abs_raw_floor = control$start_abs_raw_floor %||%
      .Machine$double.eps
  )
}

# Make a Parameter Scaling Vector ----------
# Builds a positive parameter scaling vector using the same convention as the
# C++ optimizer backends:
# \theta = z \times s
# where \theta is the parameter vector in the original model scale, z is the
# optimizer's internal parameter vector, and s is `parscale`.
# Under this convention, gradients and Hessians transform as
# g_z = g_\theta \times s
# and
# H_z = diag(s) H_\theta diag(s).
# If `parscale` is supplied, it takes precedence over `parscale_method` and the
# returned method attribute is `"user"`.
# Otherwise the scale is computed from `start`, and optionally from `gr` and/or
# `hess`.
fo_make_parscale_r <- function(
  start,
  parscale = NULL,
  parscale_method = "none",
  gr = NULL,
  hess = NULL,
  parscale_min = 1e-8,
  parscale_max = 1e8,
  gradient_scale_floor = 1e-6,
  hessian_scale_floor = 1e-8,
  start_abs_raw_floor = .Machine$double.eps
) {
  if (!is.numeric(start) || length(start) == 0L) {
    stop("'start' must be a nonempty numeric vector.", call. = FALSE)
  }
  if (any(!is.finite(start))) {
    stop("'start' must contain only finite values.", call. = FALSE)
  }
  n <- length(start)
  check_positive_finite_scalar <- function(x, nm) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
      stop(sprintf("'%s' must be a positive finite scalar.", nm), call. = FALSE)
    }
    invisible(x)
  }
  check_positive_finite_scalar(parscale_min, "parscale_min")
  check_positive_finite_scalar(parscale_max, "parscale_max")
  check_positive_finite_scalar(gradient_scale_floor, "gradient_scale_floor")
  check_positive_finite_scalar(hessian_scale_floor, "hessian_scale_floor")
  check_positive_finite_scalar(start_abs_raw_floor, "start_abs_raw_floor")
  if (parscale_max < parscale_min) {
    stop(
      "'parscale_max' must be greater than or equal to 'parscale_min'.",
      call. = FALSE
    )
  }
  clamp_scale <- function(x) {
    pmin(parscale_max, pmax(parscale_min, x))
  }
  finish <- function(x, method) {
    if (!is.numeric(x) || length(x) != n) {
      stop(
        "Computed 'parscale' must be numeric and have length 'length(start)'.",
        call. = FALSE
      )
    }
    if (any(!is.finite(x)) || any(x <= 0)) {
      stop(
        "computed 'parscale' must contain only positive finite values.",
        call. = FALSE
      )
    }
    names(x) <- names(start)
    attr(x, "parscale_method") <- method
    x
  }
  # User-supplied scale takes precedence and is intentionally not clamped.
  if (!is.null(parscale)) {
    if (!is.numeric(parscale)) {
      stop("'parscale' must be numeric.", call. = FALSE)
    }
    if (length(parscale) == 1L) {
      out <- rep(parscale, n)
    } else if (length(parscale) == n) {
      out <- as.numeric(parscale)
    } else {
      stop(
        "'parscale' must be a scalar or have length 'length(start)'.",
        call. = FALSE
      )
    }
    if (any(!is.finite(out)) || any(out <= 0)) {
      stop(
        "'parscale' must contain only positive finite values.",
        call. = FALSE
      )
    }
    return(finish(out, "user"))
  }
  method <- match.arg(
    parscale_method,
    c(
      "none",
      "start_abs",
      "start_abs_raw",
      "grad_abs",
      "inv_gradient",
      "hessian_diag",
      "hybrid",
      "hybrid_hessian",
      "hybrid_full"
    )
  )
  get_gradient_abs <- function() {
    if (is.null(gr) || !is.function(gr)) {
      stop(
        sprintf("'parscale_method = \"%s\"' requires 'gr'.", method),
        call. = FALSE
      )
    }
    g <- gr(start)
    if (!is.numeric(g) || length(g) != n) {
      stop(
        "'gr(start)' must return a numeric vector of length 'length(start)'.",
        call. = FALSE
      )
    }
    g <- abs(as.numeric(g))
    if (any(!is.finite(g))) {
      stop("'gr(start)' contains nonfinite values.", call. = FALSE)
    }
    g
  }
  get_hessian_diag_abs <- function() {
    if (is.null(hess) || !is.function(hess)) {
      stop(
        sprintf("'parscale_method = \"%s\"' requires 'hess'.", method),
        call. = FALSE
      )
    }
    H <- hess(start)
    if (!is.matrix(H) || !is.numeric(H) || nrow(H) != n || ncol(H) != n) {
      stop(
        "'hess(start)' must return a numeric square matrix with dimension 'length(start)'.",
        call. = FALSE
      )
    }
    h <- abs(diag(H))
    if (any(!is.finite(h))) {
      stop("'diag(hess(start))' contains nonfinite values.", call. = FALSE)
    }
    h
  }
  if (method == "none") {
    out <- rep(1, n)
  } else if (method == "start_abs") {
    out <- pmax(abs(start), 1)
  } else if (method == "start_abs_raw") {
    out <- abs(start)
    if (any(out < start_abs_raw_floor)) {
      stop(
        "'start_abs_raw' requires every 'abs(start)' value to be at least 'start_abs_raw_floor'.",
        call. = FALSE
      )
    }
  } else if (method == "grad_abs") {
    out <- pmax(get_gradient_abs(), gradient_scale_floor)
  } else if (method == "inv_gradient") {
    out <- 1 / pmax(get_gradient_abs(), gradient_scale_floor)
  } else if (method == "hessian_diag") {
    out <- 1 / sqrt(pmax(get_hessian_diag_abs(), hessian_scale_floor))
  } else if (method == "hybrid") {
    s_start <- pmax(abs(start), 1)
    s_grad <- 1 / pmax(get_gradient_abs(), gradient_scale_floor)
    out <- sqrt(s_start * s_grad)
  } else if (method == "hybrid_hessian") {
    s_start <- pmax(abs(start), 1)
    s_hess <- 1 / sqrt(pmax(get_hessian_diag_abs(), hessian_scale_floor))
    out <- sqrt(s_start * s_hess)
  } else if (method == "hybrid_full") {
    s_start <- pmax(abs(start), 1)
    s_grad <- 1 / pmax(get_gradient_abs(), gradient_scale_floor)
    s_hess <- 1 / sqrt(pmax(get_hessian_diag_abs(), hessian_scale_floor))
    out <- (s_start * s_grad * s_hess)^(1 / 3)
  } else {
    stop("unknown `parscale_method`: ", method, call. = FALSE)
  }
  finish(clamp_scale(out), method)
}

# Build Scaled Objective, Gradient, and Hessian Wrappers ----------
# Creates a scaled optimization problem using the convention
# \theta = z \times parscale.
# The returned functions operate on the internal parameter vector `z`;
# the original objective, gradient, and Hessian are evaluated on the original
# model scale.
fo_prepare_scaled_problem_r <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  lower = NULL,
  upper = NULL,
  scale_gr = NULL,
  parscale = NULL,
  parscale_method = "none",
  ...
) {
  if (!is.function(fn)) {
    stop("'fn' must be a function.", call. = FALSE)
  }
  gr_for_scaling <- scale_gr %||% gr
  scale <- fo_make_parscale_r(
    start = start,
    parscale = parscale,
    parscale_method = parscale_method,
    gr = gr_for_scaling,
    hess = hess,
    ...
  )
  n <- length(start)
  z_start <- start / scale
  names(z_start) <- names(start)
  theta_from_z <- function(z) {
    theta <- as.numeric(z) * scale
    names(theta) <- names(start)
    theta
  }
  scale_gradient <- function(g) {
    if (is.matrix(g)) {
      if (!is.numeric(g) || ncol(g) != n) {
        stop(
          "A matrix-valued gradient must be numeric and have one column ",
          "per parameter.",
          call. = FALSE
        )
      }
      out <- sweep(g, 2L, scale, `*`)
      if (!is.null(names(start))) {
        colnames(out) <- names(start)
      }
      return(out)
    }
    if (n == 1L && is.numeric(g) && length(g) > 1L) {
      return(g * scale[[1L]])
    }
    if (!is.numeric(g) || length(g) != n) {
      stop(
        "A gradient must be a numeric vector of length 'length(start)' ",
        "or an observation-level score matrix with one column per parameter.",
        call. = FALSE
      )
    }
    out <- as.numeric(g) * scale
    names(out) <- names(start)
    out
  }
  scale_hessian <- function(H) {
    if (
      !is.matrix(H) ||
        !is.numeric(H) ||
        nrow(H) != n ||
        ncol(H) != n
    ) {
      stop(
        "A Hessian must be a numeric square matrix with dimension ",
        "`length(start)`.",
        call. = FALSE
      )
    }
    out <- sweep(H, 1L, scale, `*`)
    out <- sweep(out, 2L, scale, `*`)
    if (!is.null(names(start))) {
      rownames(out) <- names(start)
      colnames(out) <- names(start)
    }
    out
  }
  fn_z <- function(z) {
    value <- fn(theta_from_z(z))
    gradient <- attr(value, "gradient", exact = TRUE)
    if (!is.null(gradient)) {
      attr(value, "gradient") <- scale_gradient(gradient)
    }
    hessian <- attr(value, "hessian", exact = TRUE)
    if (!is.null(hessian)) {
      attr(value, "hessian") <- scale_hessian(hessian)
    }
    value
  }
  gr_z <- if (!is.null(gr)) {
    if (!is.function(gr)) {
      stop("'gr' must be NULL or a function.", call. = FALSE)
    }
    function(z) {
      scale_gradient(gr(theta_from_z(z)))
    }
  } else {
    NULL
  }
  hess_z <- if (!is.null(hess)) {
    if (!is.function(hess)) {
      stop("'hess' must be NULL or a function.", call. = FALSE)
    }
    function(z) {
      scale_hessian(hess(theta_from_z(z)))
    }
  } else {
    NULL
  }
  scale_bounds <- function(x, nm) {
    if (is.null(x)) {
      return(NULL)
    }
    if (!is.numeric(x) || length(x) != n) {
      stop(
        sprintf(
          "'%s' must be NULL or a numeric vector of length 'length(start)'.",
          nm
        ),
        call. = FALSE
      )
    }
    out <- x / scale
    names(out) <- names(start)
    out
  }
  lower_z <- scale_bounds(lower, "lower")
  upper_z <- scale_bounds(upper, "upper")
  list(
    start = z_start,
    fn = fn_z,
    gr = gr_z,
    hess = hess_z,
    lower = lower_z,
    upper = upper_z,
    parscale = scale,
    parscale_method = attr(scale, "parscale_method"),
    theta_from_z = theta_from_z,
    unscale = function(result) {
      fo_unscale_optimizer_result_r(
        result = result,
        parscale = scale,
        parscale_method = attr(scale, "parscale_method"),
        start_names = names(start)
      )
    }
  )
}

# Unscale an Optimizer Result ----------
# Converts optimizer output from the internal scaled parameterization back to
# the original parameter scale.
# The function handles common result names used by internal and external
# optimizers, including `par`, `argument`, `estimate`, `b`, `gradient`, and
# `hessian`, and bounds-related diagnostics when present.
fo_unscale_optimizer_result_r <- function(
  result,
  parscale,
  parscale_method = NULL,
  start_names = NULL
) {
  if (is.null(result)) {
    return(result)
  }
  scale <- as.numeric(parscale)
  n <- length(scale)
  restore_names <- function(x) {
    if (!is.null(start_names) && length(x) == length(start_names)) {
      names(x) <- start_names
    }
    x
  }
  restore_dimnames <- function(H) {
    if (
      !is.null(start_names) &&
        nrow(H) == length(start_names) &&
        ncol(H) == length(start_names)
    ) {
      rownames(H) <- start_names
      colnames(H) <- start_names
    }
    H
  }
  unscale_par <- function(x) {
    if (is.numeric(x) && length(x) == n) {
      restore_names(as.numeric(x) * scale)
    } else {
      x
    }
  }
  unscale_gradient <- function(x) {
    if (is.numeric(x) && length(x) == n) {
      restore_names(as.numeric(x) / scale)
    } else {
      x
    }
  }
  unscale_score_matrix <- function(G) {
    if (
      is.matrix(G) &&
        is.numeric(G) &&
        ncol(G) == n
    ) {
      out <- sweep(G, 2L, scale, `/`)
      if (!is.null(start_names)) {
        colnames(out) <- start_names
      }
      return(out)
    }
    G
  }
  unscale_hessian <- function(H) {
    if (is.matrix(H) && is.numeric(H) && nrow(H) == n && ncol(H) == n) {
      inv_scale <- 1 / scale
      H <- sweep(sweep(H, 1L, inv_scale, `*`), 2L, inv_scale, `*`)
      restore_dimnames(H)
    } else {
      H
    }
  }
  if (is.list(result)) {
    if (!is.null(result$par)) {
      result$internal_par <- result$par
      result$par <- unscale_par(result$par)
    }
    if (!is.null(result$argument)) {
      result$internal_argument <- result$argument
      result$argument <- unscale_par(result$argument)
    }
    if (!is.null(result$estimate)) {
      result$internal_estimate <- result$estimate
      result$estimate <- unscale_par(result$estimate)
    }
    if (!is.null(result$b)) {
      result$internal_b <- result$b
      result$b <- unscale_par(result$b)
    }
    if (!is.null(result$x)) {
      result$internal_x <- result$x
      result$x <- unscale_par(result$x)
    }
    if (!is.null(result$solution)) {
      result$internal_solution <- result$solution
      result$solution <- unscale_par(result$solution)
    }
    if (!is.null(result$pars)) {
      result$internal_pars <- result$pars
      result$pars <- unscale_par(result$pars)
    }
    if (!is.null(result$gradient)) {
      result$internal_gradient <- result$gradient
      result$gradient <- unscale_gradient(result$gradient)
    }
    if (!is.null(result$grad)) {
      result$internal_grad <- result$grad
      result$grad <- unscale_gradient(result$grad)
    }
    if (!is.null(result$gradientObs)) {
      result$internal_gradientObs <- result$gradientObs
      result$gradientObs <- unscale_score_matrix(
        result$gradientObs
      )
    }
    if (!is.null(result$hessian)) {
      result$internal_hessian <- result$hessian
      result$hessian <- unscale_hessian(result$hessian)
    }
    result$parscale <- parscale
    result$parscale_method <- parscale_method
    result$scaling_applied <- !isTRUE(all.equal(
      as.numeric(parscale),
      rep(1, length(parscale)),
      check.attributes = FALSE
    ))
    return(result)
  }
  result
}

# Prepare a Scaled Problem from a Control List ----------
# Convenience wrapper around `fo_prepare_scaled_problem_r()` that extracts
# scaling options from a backend `control` list.
fo_prepare_scaled_problem_from_control_r <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  lower = NULL,
  upper = NULL,
  scale_gr = NULL,
  control = list()
) {
  sc <- fo_scaling_control_r(control)
  fo_prepare_scaled_problem_r(
    start = start,
    fn = fn,
    gr = gr,
    hess = hess,
    lower = lower,
    upper = upper,
    parscale = sc$parscale,
    parscale_method = sc$parscale_method,
    parscale_min = sc$parscale_min,
    parscale_max = sc$parscale_max,
    gradient_scale_floor = sc$gradient_scale_floor,
    hessian_scale_floor = sc$hessian_scale_floor,
    start_abs_raw_floor = sc$start_abs_raw_floor,
    scale_gr = scale_gr
  )
}

# Standardize an External Optimizer Result ----------
# Adds package-wide common fields to results returned by external optimizers.
fo_standardize_external_result_r <- function(
  result,
  algorithm,
  maximize = FALSE,
  convergence = NULL,
  message = NULL,
  success = NULL
) {
  if (is.null(result)) {
    result <- list()
  }
  if (!is.list(result)) {
    result <- list(object = result)
  }
  result$algorithm <- result$algorithm %||% algorithm
  result$maximize <- isTRUE(maximize)
  result$minimize <- !isTRUE(maximize)
  if (is.null(result$convergence)) {
    result$convergence <- if (!is.null(convergence)) {
      as.integer(convergence)
    } else if (!is.null(result$code)) {
      as.integer(result$code)
    } else if (!is.null(result$convcode)) {
      as.integer(result$convcode)
    } else if (!is.null(result$status)) {
      as.integer(result$status)
    } else {
      NA_integer_
    }
  }
  result$message <- result$message %||% message %||% ""
  if (is.null(result$success)) {
    result$success <- if (!is.null(success)) {
      isTRUE(success)
    } else {
      conv <- result$convergence[1L]
      !is.na(conv) && as.integer(conv) == 0L
    }
  }
  result$converged <- result$converged %||% isTRUE(result$success)
  if (is.null(result$iterations)) {
    result$iterations <- result$iter %||% NA_integer_
  }
  if (is.null(result$counts)) {
    result$counts <- c(
      "fn" = NA_integer_,
      "gr" = NA_integer_,
      "hess" = NA_integer_
    )
  } else {
    # Normalize unnamed or partially named count vectors when possible.
    if (is.null(names(result$counts))) {
      names(result$counts) <- seq_along(result$counts)
    }
    if (!"fn" %in% names(result$counts)) {
      result$counts <- c(result$counts, "fn" = NA_integer_)
    }
    if (!"gr" %in% names(result$counts)) {
      result$counts <- c(result$counts, "gr" = NA_integer_)
    }
    if (!"hess" %in% names(result$counts)) {
      result$counts <- c(result$counts, "hess" = NA_integer_)
    }
  }
  result
}

# Internal R counterpart to the C++ non-convergence warning helper.
fo_warn_if_not_converged_r <- function(
  result,
  algorithm = result$algorithm %||%
    "optimizer",
  warn_nonconvergence = TRUE
) {
  if (!isTRUE(warn_nonconvergence) || isTRUE(result$success)) {
    return(invisible(result))
  }
  if (!is.null(result$convergenceDiagnostics)) {
    diagnostics <- result$convergenceDiagnostics
    notes <- diagnostics$notes
    score_notes <- grepl(
      "^Final projected score maximum .* exceeds gradtol ",
      notes
    )
    if (isTRUE(diagnostics$backend_success) && any(score_notes)) {
      notes <- notes[!score_notes]
      if (!length(notes)) {
        return(invisible(result))
      }
    }
    warning(
      sprintf(
        "%s did not pass the final convergence checks (optimizer code %s): %s",
        algorithm,
        paste(result$convergence %||% NA_integer_, collapse = ", "),
        paste(notes, collapse = " ")
      ),
      call. = FALSE
    )
    return(invisible(result))
  }
  conv <- result$convergence %||% NA_integer_
  msg <- result$message %||% ""
  if (is.na(conv)) {
    warning(
      sprintf(
        "%s optimizer did not report successful convergence%s%s",
        algorithm,
        if (nzchar(msg)) ": " else "",
        msg
      ),
      call. = FALSE
    )
  } else {
    warning(
      sprintf(
        paste0(
          "%s optimizer did not converge; ",
          "convergence = %s%s%s"
        ),
        algorithm,
        conv,
        if (nzchar(msg)) "; message: " else "",
        msg
      ),
      call. = FALSE
    )
  }
  invisible(result)
}

# Final Derivative Diagnostics ----------
# Add final objective, gradient, and Hessian values to an optimizer result.
# The functions `fn`, `gr`, and `hess` must be defined on the original parameter
# scale and in the original objective orientation used by the wrapper.
# For minimization wrappers this is usually the minimized objective;
# for maximization wrappers it is the maximized objective after sign handling.
fo_add_final_derivatives_r <- function(
  fit,
  par,
  fn = NULL,
  gr = NULL,
  hess = NULL,
  overwrite = FALSE
) {
  if (is.null(par) || !is.numeric(par)) {
    return(fit)
  }
  if (!is.null(fn) && (overwrite || is.null(fit$value))) {
    fit$value <- tryCatch(fn(par), error = function(e) fit$value %||% NA_real_)
  }
  if (!is.null(gr) && (overwrite || is.null(fit$gradient))) {
    g <- tryCatch(gr(par), error = function(e) NULL)
    if (!is.null(g)) {
      g <- as.numeric(g)
      names(g) <- names(par)
      fit$gradient <- g
    }
  }
  if (!is.null(hess) && (overwrite || is.null(fit$hessian))) {
    H <- tryCatch(hess(par), error = function(e) NULL)
    if (!is.null(H)) {
      H <- as.matrix(H)
      if (nrow(H) == length(par) && ncol(H) == length(par)) {
        rownames(H) <- names(par)
        colnames(H) <- names(par)
        fit$hessian <- H
      }
    }
  }
  fit
}

# Restore Objective Orientation ----------
# Restore optimizer output to the user's requested objective orientation.
# Some external optimizers are minimizers only.
# When `maximize = TRUE`, their wrappers minimize `-fn`.
# This helper converts returned objective values, gradients, and Hessians back
# to the original user objective orientation.
fo_restore_objective_orientation_r <- function(fit, flip_sign = FALSE) {
  if (!isTRUE(flip_sign) || !is.list(fit)) {
    return(fit)
  }
  value_fields <- c(
    "value",
    "objective",
    "fn.value",
    "minimum",
    "maximum",
    "obj_value",
    "logLik"
  )
  for (nm in value_fields) {
    if (
      !is.null(fit[[nm]]) &&
        is.numeric(fit[[nm]]) &&
        length(fit[[nm]]) == 1L &&
        is.finite(fit[[nm]])
    ) {
      fit[[nm]] <- -fit[[nm]]
    }
  }
  for (nm in c("gradient", "grad", "gradientObs")) {
    if (!is.null(fit[[nm]]) && is.numeric(fit[[nm]])) {
      fit[[nm]] <- -fit[[nm]]
    }
  }
  for (nm in c("hessian", "Hessian")) {
    if (!is.null(fit[[nm]]) && is.matrix(fit[[nm]]) && is.numeric(fit[[nm]])) {
      fit[[nm]] <- -fit[[nm]]
    }
  }
  fit$objective_orientation <- "user"
  fit
}

# Make maxLik Control List ----------
# Extract a clean `control` list for maxLik routines.
fo_maxlik_control_r <- function(control = list()) {
  control <- control %||% list()
  out <- list(
    printLevel = control$printLevel %||% control$print_level %||% 0,
    iterlim = control$iterlim %||% control$maxit %||% 100,
    reltol = control$reltol %||% control$tol %||% 1e-8,
    tol = control$tol %||% 1e-8
  )
  if (!is.null(control$qac)) {
    out$qac <- control$qac
  }
  if (!is.null(control$nm_beta)) {
    out$nm_beta <- control$nm_beta
  }
  out
}

# maxLik Adapter with Package Scaling ----------
# Internal adapter for `maxLik::maxBFGS()`, `maxLik::maxNR()`, and
# `maxLik::maxNM()` using the same `start`, `fn`, `gr`, `hess`, `maximize`,
# and `control` convention as the C++ optimizer wrappers.
fo_maxlik <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  maximize = TRUE,
  control = list()
) {
  control <- control %||% list()
  method <- tolower(control$method %||% "bfgs")
  routine <- switch(
    method,
    bfgs = maxLik::maxBFGS,
    nr = maxLik::maxNR,
    nm = maxLik::maxNM,
    stop("unknown maxLik method: ", method, call. = FALSE)
  )
  fn0 <- if (isTRUE(maximize)) fn else function(par) -fn(par)
  gr0 <- if (is.null(gr)) {
    NULL
  } else if (isTRUE(maximize)) {
    gr
  } else {
    function(par) -gr(par)
  }
  hess0 <- if (is.null(hess)) {
    NULL
  } else if (isTRUE(maximize)) {
    hess
  } else {
    function(par) -hess(par)
  }
  sp <- fo_prepare_scaled_problem_from_control_r(
    start = start,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    control = control
  )
  fit <- routine(
    fn = sp$fn,
    grad = sp$gr,
    hess = sp$hess,
    start = sp$start,
    finalHessian = control$finalHessian %||% TRUE,
    control = fo_maxlik_control_r(control)
  )
  fit <- sp$unscale(fit)
  if (is.null(fit$par) && !is.null(fit$estimate)) {
    fit$par <- fit$estimate
  }
  fit <- fo_restore_objective_orientation_r(
    fit,
    flip_sign = !isTRUE(maximize)
  )
  success <- if (method %in% c("bfgs", "nm")) {
    tryCatch(
      maxLik::returnCode(fit) == 0L,
      error = function(e) NULL
    )
  } else {
    tryCatch(
      maxLik::returnCode(fit) %in% c(1L, 2L, 8L),
      error = function(e) NULL
    )
  }
  conv <- tryCatch(maxLik::returnCode(fit), error = function(e) NULL)
  msg <- tryCatch(maxLik::returnMessage(fit), error = function(e) NULL)
  fit <- fo_standardize_external_result_r(
    fit,
    algorithm = paste0("maxLik::max", toupper(method)),
    maximize = maximize,
    convergence = conv,
    message = msg,
    success = success
  )
  fit$parscale <- sp$parscale
  fit$parscale_method <- sp$parscale_method
  fo_warn_if_not_converged_r(
    fit,
    fit$algorithm,
    control$warn_nonconvergence %||% control$warn %||% TRUE
  )
  fit
}

# maxBHHH Adapter with Package Scaling ----------
# Internal adapter for `maxLik::maxBHHH()`.
# BHHH uses an observation-level score matrix.
# Scaling multiplies score columns by `parscale`.
fo_maxbhhh <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  maximize = TRUE,
  control = list()
) {
  control <- control %||% list()
  # Explicit callbacks take precedence over derivative attributes.
  # Retain attributes when they are the only derivative source.
  fn0 <- function(par) {
    value <- fn(par)
    if (!is.null(gr)) {
      attr(value, "gradient") <- NULL
    }
    if (!is.null(hess)) {
      attr(value, "hessian") <- NULL
    }
    if (!isTRUE(maximize)) {
      gradient <- attr(value, "gradient", exact = TRUE)
      hessian <- attr(value, "hessian", exact = TRUE)
      value <- -value
      if (!is.null(gradient)) {
        attr(value, "gradient") <- -gradient
      }
      if (!is.null(hessian)) attr(value, "hessian") <- -hessian
    }
    value
  }
  gr0 <- if (is.null(gr)) {
    NULL
  } else if (isTRUE(maximize)) {
    gr
  } else {
    function(par) -gr(par)
  }
  hess0 <- if (is.null(hess)) {
    NULL
  } else if (isTRUE(maximize)) {
    hess
  } else {
    function(par) -hess(par)
  }
  # BHHH uses an observation-level score matrix.
  # Scaling methods, however, require one gradient value per parameter.
  # Use the aggregate score to compute parscale and retain the full score
  # matrix for maxBHHH.
  gr_for_scaling <- function(par) {
    G <- if (!is.null(gr0)) {
      gr0(par)
    } else {
      attr(fn0(par), "gradient", exact = TRUE)
    }
    if (is.null(G)) {
      stop(
        "BHHH requires either 'gr' or a 'gradient' attribute on the value returned by 'fn'.",
        call. = FALSE
      )
    }
    if (is.matrix(G)) {
      out <- colSums(G)
    } else if (length(start) == 1L && length(G) > 1L) {
      out <- sum(G)
    } else {
      out <- as.vector(G)
    }
    if (length(out) != length(start)) {
      stop(
        "the BHHH score must be either a gradient vector ",
        "of length 'length(start)' or an observation-level score matrix with ",
        "'length(start)' columns.",
        call. = FALSE
      )
    }
    out
  }
  sp <- fo_prepare_scaled_problem_from_control_r(
    start = start,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    scale_gr = gr_for_scaling,
    control = control
  )
  fit <- maxLik::maxBHHH(
    fn = sp$fn,
    grad = sp$gr,
    hess = sp$hess,
    start = sp$start,
    finalHessian = control$finalHessian %||% TRUE,
    control = fo_maxlik_control_r(control)
  )
  fit <- sp$unscale(fit)
  if (is.null(fit$par) && !is.null(fit$estimate)) {
    fit$par <- fit$estimate
  }
  fit <- fo_restore_objective_orientation_r(
    fit,
    flip_sign = !isTRUE(maximize)
  )
  success <- tryCatch(
    maxLik::returnCode(fit) %in% c(1L, 2L, 8L),
    error = function(e) NULL
  )
  conv <- tryCatch(maxLik::returnCode(fit), error = function(e) NULL)
  msg <- tryCatch(maxLik::returnMessage(fit), error = function(e) NULL)
  fit <- fo_standardize_external_result_r(
    fit,
    algorithm = "maxLik::maxBHHH",
    maximize = maximize,
    convergence = conv,
    message = msg,
    success = success
  )
  fit$parscale <- sp$parscale
  fit$parscale_method <- sp$parscale_method
  fo_warn_if_not_converged_r(
    fit,
    fit$algorithm,
    control$warn_nonconvergence %||% control$warn %||% TRUE
  )
  fit
}

# ucminf Initial Inverse Hessian ----------
# Build a lower-triangular inverse-Hessian vector for
# `ucminf::ucminf(control = list(invhessian.lt = ...))`.
# The returned vector represents an initial positive-definite inverse-Hessian
# approximation in the parameterization used by `ucminf`.
# In this package, `ucminf` is called on the scaled internal parameter vector
# `z`, where `theta = z * parscale`.
fo_make_ucminf_invhessian_lt <- function(
  n,
  H = NULL,
  method = c("identity", "start_hessian"),
  eig_floor = 1e-4,
  inv_eig_cap = 1e4,
  max_condition = 1e8
) {
  method <- match.arg(method)
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n <= 0) {
    stop("'n' must be a positive integer.", call. = FALSE)
  }
  n <- as.integer(n)
  if (identical(method, "identity")) {
    InvH <- diag(n)
    return(InvH[lower.tri(InvH, diag = TRUE)])
  }
  if (!is.matrix(H) || !is.numeric(H) || nrow(H) != n || ncol(H) != n) {
    stop(
      "'H' must be a numeric square matrix with dimension 'n' when ",
      "`method = 'start_hessian'`.",
      call. = FALSE
    )
  }
  check_pos_scalar <- function(x, nm) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
      stop(sprintf("'%s' must be a positive finite scalar.", nm), call. = FALSE)
    }
  }
  check_pos_scalar(eig_floor, "eig_floor")
  check_pos_scalar(inv_eig_cap, "inv_eig_cap")
  check_pos_scalar(max_condition, "max_condition")
  H <- (H + t(H)) / 2
  ee <- eigen(H, symmetric = TRUE)
  if (any(!is.finite(ee$values))) {
    InvH <- diag(n)
    return(InvH[lower.tri(InvH, diag = TRUE)])
  }
  vals <- pmax(ee$values, eig_floor)
  inv_vals <- pmin(1 / vals, inv_eig_cap)
  cond <- max(inv_vals) / min(inv_vals)
  if (is.finite(cond) && cond > max_condition) {
    med <- median(inv_vals)
    inv_vals <- pmin(inv_vals, med * sqrt(max_condition))
  }
  InvH <- ee$vectors %*% (inv_vals * t(ee$vectors))
  InvH <- (InvH + t(InvH)) / 2
  InvH[lower.tri(InvH, diag = TRUE)]
}

# ucminf Adapter with Package Scaling ----------
# Internal adapter for `ucminf::ucminf()`.
fo_ucminf <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  maximize = FALSE,
  control = list()
) {
  control <- control %||% list()
  fn0 <- if (isTRUE(maximize)) function(par) -fn(par) else fn
  gr0 <- if (is.null(gr)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -gr(par)
  } else {
    gr
  }
  hess0 <- if (is.null(hess)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -hess(par)
  } else {
    hess
  }
  sp <- fo_prepare_scaled_problem_from_control_r(
    start = start,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    control = control
  )
  invhessian <- match.arg(
    control$invhessian %||% "identity",
    c("identity", "start_hessian")
  )
  H_z <- NULL
  if (identical(invhessian, "start_hessian")) {
    if (is.null(sp$hess)) {
      stop(
        "'control$invhessian = 'start_hessian'' requires 'hess'.",
        call. = FALSE
      )
    }
    H_z <- sp$hess(sp$start)
  }
  uc_control <- list(
    trace = control$trace %||% control$print_level %||% 0,
    maxeval = control$maxeval %||%
      control$iterlim %||%
      control$maxit %||%
      100,
    stepmax = control$stepmax %||% 1,
    xtol = control$xtol %||% control$tol %||% 1e-8,
    grtol = control$grtol %||% control$gradtol %||% 1e-8,
    invhessian.lt = fo_make_ucminf_invhessian_lt(
      n = length(sp$start),
      H = H_z,
      method = invhessian,
      eig_floor = control$invhessian_eig_floor %||% 1e-4,
      inv_eig_cap = control$invhessian_eig_cap %||% 1e4,
      max_condition = control$invhessian_max_condition %||% 1e8
    )
  )
  fit <- ucminf::ucminf(
    par = sp$start,
    fn = sp$fn,
    gr = sp$gr,
    control = uc_control,
    hessian = control$hessian %||% 0
  )
  fit <- sp$unscale(fit)
  if (is.null(fit$par) && !is.null(fit$estimate)) {
    fit$par <- fit$estimate
  }
  if (!is.null(fit$par)) {
    fit <- fo_add_final_derivatives_r(
      fit = fit,
      par = fit$par,
      fn = fn0,
      gr = gr0,
      hess = hess0,
      overwrite = FALSE
    )
  }
  fit <- fo_restore_objective_orientation_r(
    fit,
    flip_sign = isTRUE(maximize)
  )
  conv <- fit$convergence %||% fit$info %||% NA_integer_
  msg <- fit$message %||% ""
  success <- !is.na(conv) && conv %in% c(1L, 2L, 4L)
  fit <- fo_standardize_external_result_r(
    fit,
    algorithm = "ucminf",
    maximize = maximize,
    convergence = conv,
    message = msg,
    success = success
  )
  fit$invhessian <- invhessian
  fo_warn_if_not_converged_r(
    fit,
    "ucminf",
    control$warn_nonconvergence %||% control$warn %||% TRUE
  )
  fit
}

# nlminb Adapter with Package Scaling ----------
# Internal adapter for base R's `nlminb()`.
fo_nlminb <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  maximize = FALSE,
  control = list()
) {
  control <- control %||% list()
  fn0 <- if (isTRUE(maximize)) function(par) -fn(par) else fn
  gr0 <- if (is.null(gr)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -gr(par)
  } else {
    gr
  }
  hess0 <- if (is.null(hess)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -hess(par)
  } else {
    hess
  }
  sp <- fo_prepare_scaled_problem_from_control_r(
    start = start,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    lower = control$lower,
    upper = control$upper,
    control = control
  )
  fit <- nlminb(
    start = sp$start,
    objective = sp$fn,
    gradient = sp$gr,
    hessian = sp$hess,
    lower = sp$lower %||% -Inf,
    upper = sp$upper %||% Inf,
    control = list(
      iter.max = control$iter.max %||%
        control$iterlim %||%
        control$maxit %||%
        100,
      eval.max = control$eval.max %||%
        control$maxeval %||%
        control$iterlim %||%
        control$maxit %||%
        100,
      trace = control$trace %||% control$print_level %||% 0,
      rel.tol = control$rel.tol %||% control$tol %||% 1e-8,
      x.tol = control$x.tol %||% control$xtol %||% 1e-8
    )
  )
  fit <- sp$unscale(fit)
  if (!is.null(fit$par)) {
    fit <- fo_add_final_derivatives_r(
      fit = fit,
      par = fit$par,
      fn = fn0,
      gr = gr0,
      hess = hess0,
      overwrite = FALSE
    )
  }
  fit <- fo_restore_objective_orientation_r(
    fit,
    flip_sign = isTRUE(maximize)
  )
  conv <- fit$convergence %||% NA_integer_
  msg <- fit$message %||% ""
  success <- !is.na(conv) && conv == 0L
  fit <- fo_standardize_external_result_r(
    fit,
    algorithm = "nlminb",
    maximize = maximize,
    convergence = conv,
    message = msg,
    success = success
  )
  fo_warn_if_not_converged_r(
    fit,
    "nlminb",
    control$warn_nonconvergence %||% control$warn %||% TRUE
  )
  fit
}

# marqLevAlg Status Message ----------
# Converts the `istop` code returned by `marqLevAlg::mla()` into a readable
# message.
fo_mla_status_message <- function(istop) {
  istop <- as.integer(istop)[1L]
  if (is.na(istop)) {
    return("missing marqLevAlg stopping code")
  }
  switch(
    as.character(istop),
    "1" = "convergence criteria satisfied",
    "2" = "maximum number of iterations reached",
    "3" = "convergence criteria satisfied with partial Hessian matrix",
    "4" = "problem encountered during function computation",
    sprintf("unknown marqLevAlg stopping code: %s", istop)
  )
}

# marqLevAlg Success Flag ----------
# Determines whether the `istop` code returned by `marqLevAlg::mla()` should be
# treated as successful convergence.
fo_mla_success <- function(istop) {
  istop <- as.integer(istop)[1L]
  !is.na(istop) && istop %in% c(1L, 3L)
}

# marqLevAlg Adapter with Package Scaling ----------
# Internal adapter for `marqLevAlg::mla()`.
fo_mla <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  maximize = FALSE,
  control = list()
) {
  control <- control %||% list()
  fn0 <- if (isTRUE(maximize)) function(par) -fn(par) else fn
  gr0 <- if (is.null(gr)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -gr(par)
  } else {
    gr
  }
  hess0 <- if (is.null(hess)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -hess(par)
  } else {
    hess
  }
  sp <- fo_prepare_scaled_problem_from_control_r(
    start = start,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    control = control
  )
  fit <- marqLevAlg::mla(
    b = sp$start,
    fn = sp$fn,
    gr = sp$gr,
    hess = sp$hess,
    print.info = control$print.info %||%
      control$print_info %||%
      control$print_level %||%
      FALSE,
    maxiter = control$maxiter %||% control$iterlim %||% control$maxit %||% 100,
    epsa = control$epsa %||% control$tol %||% 1e-8,
    epsb = control$epsb %||% control$tol %||% 1e-8,
    epsd = control$epsd %||% control$gradtol %||% 1e-8
  )
  fit <- sp$unscale(fit)
  if (is.null(fit$par) && !is.null(fit$b)) {
    fit$par <- fit$b
  }
  if (is.null(fit$gradient) && !is.null(fit$grad)) {
    fit$gradient <- fit$grad
    if (!is.null(fit$par) && length(fit$gradient) == length(fit$par)) {
      names(fit$gradient) <- names(fit$par)
    }
  }
  fit <- fo_add_final_derivatives_r(
    fit = fit,
    par = fit$par,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    overwrite = FALSE
  )
  fit <- fo_restore_objective_orientation_r(
    fit,
    flip_sign = isTRUE(maximize)
  )
  istop <- fit$istop %||% fit$convergence %||% NA_integer_
  msg <- fit$message %||% fo_mla_status_message(istop)
  success <- fo_mla_success(istop)
  conv <- if (isTRUE(success)) 0L else as.integer(istop)[1L]
  fit <- fo_standardize_external_result_r(
    fit,
    algorithm = "marqLevAlg::mla",
    maximize = maximize,
    convergence = if (isTRUE(success)) 0L else conv,
    message = msg,
    success = success
  )
  fo_warn_if_not_converged_r(
    fit,
    "marqLevAlg::mla",
    control$warn_nonconvergence %||% control$warn %||% TRUE
  )
  fit
}

# arcopt Adapter with Package Scaling ----------
# Internal adapter for `arcopt::arcopt()`.
fo_arc <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  maximize = FALSE,
  control = list()
) {
  control <- control %||% list()
  fn0 <- if (isTRUE(maximize)) function(par) -fn(par) else fn
  gr0 <- if (is.null(gr)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -gr(par)
  } else {
    gr
  }
  hess0 <- if (is.null(hess)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -hess(par)
  } else {
    hess
  }
  sp <- fo_prepare_scaled_problem_from_control_r(
    start = start,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    control = control
  )
  fit <- arcopt::arcopt(
    x0 = sp$start,
    fn = sp$fn,
    gr = sp$gr,
    hess = sp$hess,
    control = list(
      maxit = control$maxit %||% control$iterlim %||% 100,
      gtol_abs = control$gtol_abs %||% control$gradtol %||% 1e-8,
      ftol_abs = control$ftol_abs %||% control$tol %||% 1e-8,
      xtols_abs = control$xtols_abs %||% control$xtol %||% 1e-8,
      verbose = control$verbose %||%
        control$print_info %||%
        control$printInfo %||%
        FALSE
    )
  )
  fit <- sp$unscale(fit)
  if (is.null(fit$par) && !is.null(fit$x)) {
    fit$par <- fit$x
  }
  fit <- fo_add_final_derivatives_r(
    fit = fit,
    par = fit$par,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    overwrite = FALSE
  )
  fit <- fo_restore_objective_orientation_r(
    fit,
    flip_sign = isTRUE(maximize)
  )
  success <- isTRUE(fit$converged)
  conv <- if (success) {
    0L
  } else if (!is.null(fit$status)) {
    as.integer(fit$status)[1L]
  } else {
    1L
  }
  msg <- fit$message %||% ""
  fit <- fo_standardize_external_result_r(
    fit,
    algorithm = "arcopt::arcopt",
    maximize = maximize,
    convergence = conv,
    message = msg,
    success = success
  )
  fo_warn_if_not_converged_r(
    fit,
    "arcopt::arcopt",
    control$warn_nonconvergence %||% control$warn %||% TRUE
  )
  fit
}

# Rsolnp Adapter with Package Scaling ----------
# Internal adapter for `Rsolnp::csolnp()`.
fo_solnp <- function(
  start,
  fn,
  gr = NULL,
  hess = NULL,
  maximize = FALSE,
  control = list()
) {
  control <- control %||% list()
  fn0 <- if (isTRUE(maximize)) function(par) -fn(par) else fn
  gr0 <- if (is.null(gr)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -gr(par)
  } else {
    gr
  }
  sp <- fo_prepare_scaled_problem_from_control_r(
    start = start,
    fn = fn0,
    gr = gr0,
    hess = NULL,
    lower = control$lower,
    upper = control$upper,
    control = control
  )
  fit <- suppressWarnings(Rsolnp::csolnp(
    pars = sp$start,
    fn = sp$fn,
    gr = sp$gr,
    lower = sp$lower,
    upper = sp$upper,
    control = list(
      max_iter = control$max_iter %||%
        control$iterlim %||%
        control$maxit %||%
        100,
      trace = control$trace %||% control$print_level %||% 0,
      tol = control$tol %||% 1e-8
    )
  ))
  fit <- sp$unscale(fit)
  if (is.null(fit$par) && !is.null(fit$pars)) {
    fit$par <- fit$pars
  }
  hess0 <- if (is.null(hess)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -hess(par)
  } else {
    hess
  }
  if (!is.null(fit$par)) {
    fit <- fo_add_final_derivatives_r(
      fit = fit,
      par = fit$par,
      fn = fn0,
      gr = gr0,
      hess = hess0,
      overwrite = FALSE
    )
  }
  fit <- fo_restore_objective_orientation_r(
    fit,
    flip_sign = isTRUE(maximize)
  )
  conv <- fit$convergence %||% fit$status %||% NA_integer_
  msg <- fit$message %||% ""
  success <- !is.na(conv) && conv == 0L
  fit <- fo_standardize_external_result_r(
    fit,
    algorithm = "Rsolnp::csolnp",
    maximize = maximize,
    convergence = conv,
    message = msg,
    success = success
  )
  fo_warn_if_not_converged_r(
    fit,
    "Rsolnp::csolnp",
    control$warn_nonconvergence %||% control$warn %||% TRUE
  )
  fit
}

# ipoptr Hessian Structure ----------
# Build the lower-triangular dense Hessian structure expected by ipoptr.
# The returned object is a list with one element per Hessian column.
# Element `j` contains the row indices of the non-zero entries in column `j`.
# For a dense lower-triangular Hessian, this is `j:n`.
fo_ipopt_dense_lower_hessian_structure <- function(n) {
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n <= 0) {
    stop("'n' must be a positive integer.", call. = FALSE)
  }
  n <- as.integer(n)
  lapply(seq_len(n), function(j) j:n)
}

# ipoptr Adapter with Package Scaling ----------
# Internal adapter for `ipoptr::ipoptr()`.
fo_ipopt <- function(
  start,
  fn,
  gr,
  hess = NULL,
  maximize = FALSE,
  control = list()
) {
  control <- control %||% list()
  if (missing(gr) || is.null(gr)) {
    stop("'fo_ipopt()' requires a gradient function 'gr'.", call. = FALSE)
  }
  if (!requireNamespace("ipoptr", quietly = TRUE)) {
    stop(
      "The 'ipopt' optimizer requires the optional 'ipoptr' package. ",
      "Install it and retry.",
      call. = FALSE
    )
  }
  fn0 <- if (isTRUE(maximize)) function(par) -fn(par) else fn
  gr0 <- if (isTRUE(maximize)) function(par) -gr(par) else gr
  hess0 <- if (is.null(hess)) {
    NULL
  } else if (isTRUE(maximize)) {
    function(par) -hess(par)
  } else {
    hess
  }
  sp <- fo_prepare_scaled_problem_from_control_r(
    start = start,
    fn = fn0,
    gr = gr0,
    hess = hess0,
    lower = control$lower,
    upper = control$upper,
    control = control
  )
  n <- length(sp$start)
  eval_h <- NULL
  eval_h_structure <- NULL
  if (!is.null(sp$hess)) {
    eval_h <- function(x, obj_factor, hessian_lambda) {
      H <- sp$hess(x)
      H <- (H + t(H)) / 2
      obj_factor * H[lower.tri(H, diag = TRUE)]
    }
    eval_h_structure <- control$eval_h_structure %||%
      fo_ipopt_dense_lower_hessian_structure(n)
  }
  ipopt_linsolver <- control$ipopt_linsolver %||%
    control$linear_solver %||%
    NULL
  ipopt_opts <- modifyList(
    list(
      print_level = control$print_level %||% 0,
      tol = control$tol %||% 1e-8,
      max_iter = control$max_iter %||%
        control$iterlim %||%
        control$maxit %||%
        100
    ),
    control$opts %||% list()
  )
  if (!is.null(ipopt_linsolver)) {
    if (
      !is.character(ipopt_linsolver) ||
        length(ipopt_linsolver) != 1L ||
        is.na(ipopt_linsolver) ||
        !nzchar(ipopt_linsolver)
    ) {
      stop(
        "'ipopt_linsolver' must be NULL or a nonempty character string.",
        call. = FALSE
      )
    }
    ipopt_opts$linear_solver <- ipopt_linsolver
  }
  if (is.null(sp$hess)) {
    ipopt_opts$hessian_approximation <-
      ipopt_opts$hessian_approximation %||% "limited-memory"
  }
  # Avoid double scaling by default.
  # If package-level parameter scaling is active, disable IPOPT's internal NLP
  # scaling unless the user explicitly supplied an IPOPT scaling option.
  psm <- control$parscale_method %||% "none"
  package_scaling_active <- !is.null(control$parscale) ||
    !identical(tolower(psm), "none")
  user_set_ipopt_scaling <- !is.null(control$ipopt_nlp_scaling_method) ||
    !is.null(control$nlp_scaling_method) ||
    !is.null((control$opts %||% list())$nlp_scaling_method)
  if (user_set_ipopt_scaling) {
    ipopt_scaling_method <- control$ipopt_nlp_scaling_method %||%
      control$nlp_scaling_method %||%
      ipopt_opts$nlp_scaling_method
    if (!is.null(ipopt_scaling_method)) {
      ipopt_opts$nlp_scaling_method <- ipopt_scaling_method
    }
  } else if (package_scaling_active) {
    ipopt_opts$nlp_scaling_method <- "none"
  }
  fit <- ipoptr::ipoptr(
    x0 = sp$start,
    lb = sp$lower,
    ub = sp$upper,
    eval_f = sp$fn,
    eval_grad_f = sp$gr,
    eval_h = eval_h,
    eval_h_structure = eval_h_structure,
    opts = ipopt_opts
  )
  if (is.null(fit$par) && !is.null(fit$solution)) {
    fit$par <- fit$solution
  }
  fit <- sp$unscale(fit)
  if (!is.null(fit$par)) {
    fit$solution <- fit$par
  } else if (!is.null(fit$solution)) {
    fit$par <- fit$solution
  }
  if (isTRUE(control$return_derivatives %||% TRUE) && !is.null(fit$par)) {
    fit <- fo_add_final_derivatives_r(
      fit = fit,
      par = fit$par,
      fn = fn0,
      gr = gr0,
      hess = hess0,
      overwrite = FALSE
    )
  }
  fit <- fo_restore_objective_orientation_r(
    fit,
    flip_sign = isTRUE(maximize)
  )
  conv <- fit$status %||% NA_integer_
  msg <- fit$message %||% ""
  success <- !is.na(conv) && conv == 0L
  fit <- fo_standardize_external_result_r(
    fit,
    algorithm = "ipoptr::ipoptr",
    maximize = maximize,
    convergence = if (isTRUE(success)) 0L else conv,
    message = msg,
    success = success
  )
  fo_warn_if_not_converged_r(
    fit,
    "ipoptr::ipoptr",
    control$warn_nonconvergence %||% control$warn %||% TRUE
  )
  fit
}

# Validate the relative KKT2 curvature tolerance ----------
.fo_kkt_tolerance <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1) {
    stop(
      "'kkt2tol' must be a finite scalar strictly between zero and one.",
      call. = FALSE
    )
  }
  x
}

# Check strict copositivity on an orthant ----------
.fo_kkt_copositive <- function(A, max_weak = 12L) {
  n <- nrow(A)
  if (!n) {
    return(list(pass = TRUE, method = "empty orthant"))
  }
  roundoff <- 100 * .Machine$double.eps * max(1, max(abs(A)))
  # A materially negative diagonal supplies a feasible coordinate witness.
  if (any(diag(A) < -roundoff)) {
    return(list(pass = FALSE, method = "orthant coordinate witness"))
  }
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) > roundoff) {
    return(list(pass = TRUE, method = "positive-definite orthant certificate"))
  }
  if (all(A >= 0) && min(diag(A)) > roundoff) {
    return(list(pass = TRUE, method = "nonnegative orthant certificate"))
  }
  # An indefinite matrix can still be strictly copositive.
  # The minimum of its quadratic form on the simplex lies on a face and is
  # stationary on that face.
  # Enumerating faces therefore certifies the sign without a local optimizer.
  if (n > max_weak) {
    return(list(
      pass = NA,
      method = "unresolved orthant curvature",
      note = paste0(
        "KKT2 could not establish curvature for ",
        n,
        paste0(
          " weakly active bounds; ",
          "exact face checks are limited to "
        ),
        max_weak,
        "."
      )
    ))
  }
  unresolved <- any(diag(A) <= roundoff)
  for (size in if (n >= 2L) seq.int(2L, n) else integer()) {
    faces <- utils::combn(n, size, simplify = FALSE)
    for (index in faces) {
      B <- A[index, index, drop = FALSE]
      # Rescale each face to keep its equality-constrained stationarity system
      # well scaled;
      # this does not alter the sign of its quadratic form.
      B <- B / max(abs(B))
      K <- rbind(cbind(B, -1), c(rep(1, size), 0))
      condition <- tryCatch(rcond(K), error = function(e) 0)
      if (!is.finite(condition) || condition < 100 * .Machine$double.eps) {
        unresolved <- TRUE
        next
      }
      candidate <- tryCatch(solve(K, c(rep(0, size), 1)), error = function(e) {
        NULL
      })
      if (is.null(candidate) || any(!is.finite(candidate))) {
        unresolved <- TRUE
        next
      }
      z <- candidate[seq_len(size)]
      if (min(z) < -100 * .Machine$double.eps) {
        next
      }
      z <- pmax(z, 0)
      z <- z / sum(z)
      value <- as.numeric(crossprod(z, B %*% z))
      if (value < -100 * .Machine$double.eps) {
        return(list(pass = FALSE, method = "critical-cone face witness"))
      }
      if (value <= 100 * .Machine$double.eps) unresolved <- TRUE
    }
  }
  if (unresolved) {
    list(
      pass = NA,
      method = "numerically unresolved face checks",
      note = "KKT2 is numerically inconclusive at the curvature threshold."
    )
  } else {
    list(pass = TRUE, method = "critical-cone face enumeration")
  }
}

# Check strict second-order curvature ----------
.fo_kkt_curvature <- function(
  info,
  score,
  at_lower,
  at_upper,
  fixed,
  feasible,
  gradtol,
  kkt2tol
) {
  answer <- function(
    pass = NA,
    method = "unavailable",
    note = NULL,
    dimension = NA_integer_,
    weak = NA_integer_,
    ratio = NA_real_
  ) {
    list(
      pass = pass,
      method = method,
      note = note,
      dimension = dimension,
      weak = weak,
      ratio = ratio
    )
  }
  if (!isTRUE(feasible)) {
    return(answer(
      note = "KKT2 is unavailable because the returned parameters are infeasible."
    ))
  }
  if (is.null(info) || any(!is.finite(info))) {
    return(answer(note = "KKT2 requires a finite symmetric observed Hessian."))
  }
  active <- (at_lower | at_upper) & !fixed
  if (any(active) && (length(score) != nrow(info) || any(!is.finite(score)))) {
    return(answer(note = "KKT2 at active bounds requires a finite score."))
  }
  # Incorrect multiplier signs violate first-order feasibility.
  # Do not silently remove those coordinates and certify curvature on an
  # incorrect subspace.
  wrong <- active &
    ((at_lower & score > gradtol) | (at_upper & score < -gradtol))
  if (any(wrong)) {
    return(answer(
      note = "KKT2 is unavailable because an active bound has a first-order sign violation."
    ))
  }
  strict <- active &
    ((at_lower & score < -gradtol) | (at_upper & score > gradtol))
  keep <- !(fixed | strict)
  weak <- active & keep
  dimension <- sum(keep)
  if (!dimension) {
    return(answer(
      TRUE,
      "zero-dimensional critical cone",
      dimension = 0L,
      weak = 0L
    ))
  }
  M <- info[keep, keep, drop = FALSE]
  ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
  scale <- max(abs(ev))
  if (scale == 0) {
    return(answer(
      FALSE,
      "flat critical-cone curvature",
      dimension = dimension,
      weak = sum(weak),
      ratio = 0
    ))
  }
  ratio <- min(ev) / scale
  if (!any(weak)) {
    return(answer(
      ratio > kkt2tol,
      "restricted eigenvalue check",
      dimension = dimension,
      weak = 0L,
      ratio = ratio
    ))
  }
  # Require d' I d > kkt2tol * scale * ||d||^2 on all nonzero cone directions.
  # Shift first, then eliminate unrestricted directions via a Schur complement.
  Q <- M / scale - diag(kkt2tol, dimension)
  sign <- ifelse(at_upper[keep] & weak[keep], -1, 1)
  Q <- Q * outer(sign, sign)
  w <- which(weak[keep])
  free <- which(!weak[keep])
  if (length(free)) {
    A <- Q[free, free, drop = FALSE]
    free_ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
    guard <- 100 * .Machine$double.eps * max(1, max(abs(A)))
    if (min(free_ev) < -guard) {
      return(answer(
        FALSE,
        "free-direction curvature witness",
        dimension = dimension,
        weak = length(w),
        ratio = ratio
      ))
    }
    if (min(free_ev) <= guard) {
      return(answer(
        note = "KKT2 free-direction curvature is numerically at the threshold.",
        dimension = dimension,
        weak = length(w),
        ratio = ratio
      ))
    }
    B <- Q[free, w, drop = FALSE]
    solved <- tryCatch(solve(A, B), error = function(e) NULL)
    if (is.null(solved)) {
      return(answer(
        note = "KKT2 could not reliably eliminate the unrestricted directions.",
        dimension = dimension,
        weak = length(w),
        ratio = ratio
      ))
    }
    C <- Q[w, w, drop = FALSE] - crossprod(B, solved)
  } else {
    C <- Q[w, w, drop = FALSE]
  }
  C <- (C + t(C)) / 2
  if (any(!is.finite(C))) {
    return(answer(
      note = "KKT2 Schur-complement arithmetic was nonfinite.",
      dimension = dimension,
      weak = length(w),
      ratio = ratio
    ))
  }
  checked <- .fo_kkt_copositive(C)
  answer(
    checked$pass,
    checked$method,
    checked$note,
    dimension,
    length(w),
    ratio
  )
}

# Check solution independently of an optimizer's stopping code ----------
# The score and observed Hessian are evaluated at the returned parameters, in
# original parameter units and objective orientation.
# KKT1 checks box feasibility and the projected score against gradtol.
# KKT2 checks strict critical-cone curvature using kkt2tol, independently of the
# backend code.
# At a lower bound a maximizing score may be negative;
# at an upper bound it may be positive.
# Strict outward components and fixed coordinates have no critical direction.
# Weak active bounds retain one-sided directions.
# The pre-existing combined success flag retains the backend, finite-result,
# first-order and no-adverse-curvature checks.
# Its semidefinite curvature check is distinct from the stricter KKT2
# diagnostic.
# A critical-cone check can also establish curvature where a full-span test
# would be conservative.
# Full observed information and covariance interpretation remain separate.
# Neither check proves global optimality or suppresses covariance-based SEs.
fo_check_convergence_r <- function(
  result,
  par,
  value,
  gradient,
  hessian,
  gradtol = 1e-6,
  maximize = TRUE,
  lower = NULL,
  upper = NULL,
  kkt2tol = sqrt(.Machine$double.eps)
) {
  kkt2tol <- .fo_kkt_tolerance(kkt2tol)
  if (
    !is.numeric(gradtol) ||
      length(gradtol) != 1L ||
      !is.finite(gradtol) ||
      gradtol <= 0
  ) {
    stop("'gradtol' must be a positive finite scalar.", call. = FALSE)
  }
  n <- length(par)
  bound <- function(x, fallback) {
    if (is.null(x)) {
      return(rep(fallback, n))
    }
    if (!is.numeric(x) || !length(x) %in% c(1L, n) || anyNA(x)) {
      stop(
        "Bounds must be numeric scalars or parameter-length vectors without NA.",
        call. = FALSE
      )
    }
    rep_len(x, n)
  }
  lo <- bound(lower, -Inf)
  hi <- bound(upper, Inf)
  if (any(lo > hi) || any(lo == Inf) || any(hi == -Inf)) {
    stop("Invalid optimizer bounds.", call. = FALSE)
  }
  par_ok <- is.numeric(par) && n > 0L && all(is.finite(par))
  value_ok <- is.numeric(value) && length(value) == 1L && is.finite(value)
  gradient_ok <- is.numeric(gradient) &&
    length(gradient) == n &&
    all(is.finite(gradient))
  hessian_ok <- is.matrix(hessian) &&
    is.numeric(hessian) &&
    identical(dim(hessian), c(n, n)) &&
    all(is.finite(hessian))
  symmetric <- hessian_ok &&
    isTRUE(all.equal(
      hessian,
      t(hessian),
      tolerance = sqrt(.Machine$double.eps),
      check.attributes = FALSE
    ))
  # Tolerances use only finite bounds;
  # infinite bounds must not mask violations.
  lower_tol <- sqrt(.Machine$double.eps) *
    pmax(1, abs(par), ifelse(is.finite(lo), abs(lo), 0))
  upper_tol <- sqrt(.Machine$double.eps) *
    pmax(1, abs(par), ifelse(is.finite(hi), abs(hi), 0))
  feasible <- par_ok && all(par >= lo - lower_tol & par <= hi + upper_tol)
  at_lower <- if (par_ok) {
    is.finite(lo) & abs(par - lo) <= lower_tol
  } else {
    rep(FALSE, n)
  }
  at_upper <- if (par_ok) {
    is.finite(hi) & abs(par - hi) <= upper_tol
  } else {
    rep(FALSE, n)
  }
  active <- at_lower | at_upper
  # Orient only the KKT check to maximization, preserving the supplied score.
  projected <- rep(NA_real_, n)
  if (gradient_ok) {
    projected <- if (isTRUE(maximize)) {
      as.numeric(gradient)
    } else {
      -as.numeric(gradient)
    }
    projected[
      (at_lower & projected < 0) | (at_upper & projected > 0) | (lo == hi)
    ] <- 0
  }
  gradient_max <- if (gradient_ok) max(abs(gradient)) else NA_real_
  projected_max <- if (gradient_ok) max(abs(projected)) else NA_real_
  kkt1 <- if (!feasible) {
    FALSE
  } else if (!gradient_ok) {
    NA
  } else {
    projected_max <= gradtol
  }
  stationary <- isTRUE(kkt1)
  information_min <- information_max <- information_condition <- NA_real_
  information_valid <- FALSE
  curvature_ok <- FALSE
  free_min <- NA_real_
  if (symmetric) {
    info <- (if (isTRUE(maximize)) -1 else 1) * (hessian / 2 + t(hessian) / 2)
    eig <- tryCatch(
      eigen(info, symmetric = TRUE, only.values = TRUE)$values,
      error = function(e) NA_real_
    )
    if (all(is.finite(eig))) {
      information_min <- min(eig)
      information_max <- max(eig)
      information_valid <- information_min >
        sqrt(.Machine$double.eps) * max(abs(eig))
      information_condition <- if (information_min > 0) {
        information_max / information_min
      } else {
        Inf
      }
    }
    # Include weakly active coordinates in this necessary curvature check.
    # Strictly outward nonzero scores remove their coordinate directions.
    strict <- if (gradient_ok) {
      active & abs(gradient) > gradtol
    } else {
      rep(FALSE, n)
    }
    free <- !(lo == hi | strict)
    free_eig <- if (any(free)) {
      tryCatch(
        eigen(
          info[free, free, drop = FALSE],
          symmetric = TRUE,
          only.values = TRUE
        )$values,
        error = function(e) NA_real_
      )
    } else {
      numeric()
    }
    free_min <- if (length(free_eig)) min(free_eig) else Inf
    curvature_ok <- all(is.finite(free_eig)) &&
      free_min >= -sqrt(.Machine$double.eps) * max(1, abs(free_eig))
  }
  curvature <- .fo_kkt_curvature(
    if (symmetric) {
      (if (isTRUE(maximize)) -1 else 1) * (hessian / 2 + t(hessian) / 2)
    } else {
      NULL
    },
    if (gradient_ok) {
      (if (isTRUE(maximize)) gradient else -gradient)
    } else {
      rep(NA_real_, n)
    },
    at_lower,
    at_upper,
    lo == hi,
    feasible,
    gradtol,
    kkt2tol
  )
  # A valid critical-cone check overrides a conservative full-span check at
  # weakly active bounds.
  # KKT2 remains a separate strict-curvature diagnostic.
  if (isTRUE(curvature$pass)) {
    curvature_ok <- TRUE
  }
  backend_success <- isTRUE(
    result$backend_success %||% result$success %||% result$converged
  )
  success <- backend_success &&
    par_ok &&
    value_ok &&
    stationary &&
    symmetric &&
    curvature_ok
  notes <- character()
  if (!backend_success) {
    notes <- c(notes, "The optimizer did not report success.")
  }
  if (!par_ok || !value_ok) {
    notes <- c(notes, "Final parameters or objective are nonfinite or invalid.")
  }
  if (!gradient_ok) {
    notes <- c(notes, "The final score is nonfinite or has an invalid length.")
  }
  if (!feasible) {
    notes <- c(notes, "The returned parameters violate the box bounds.")
  }
  if (gradient_ok && !stationary) {
    notes <- c(
      notes,
      sprintf(
        "Final projected score maximum %.6g exceeds gradtol %.6g, or the parameters violate their bounds.",
        projected_max,
        gradtol
      )
    )
  }
  if (!symmetric) {
    notes <- c(notes, "The final Hessian is nonfinite, asymmetric, or invalid.")
  } else if (!curvature_ok) {
    notes <- c(
      notes,
      "The final Hessian has adverse curvature on feasible coordinate directions."
    )
  }
  if (!information_valid) {
    notes <- c(
      notes,
      "The observed information is not positive definite or is numerically ill conditioned."
    )
  }
  if (any(active)) {
    notes <- c(
      notes,
      "Active parameter bounds require boundary-aware inference."
    )
  }
  result$backend_success <- backend_success
  result$backend_message <- result$backend_message %||% result$message %||% ""
  result$success <- result$converged <- success
  result$convergenceDiagnostics <- list(
    success = success,
    backend_success = backend_success,
    finite_parameters = par_ok,
    finite_value = value_ok,
    finite_gradient = gradient_ok,
    finite_hessian = hessian_ok,
    hessian_symmetric = symmetric,
    feasible = feasible,
    gradient_max = gradient_max,
    projected_gradient_max = projected_max,
    gradient_tolerance = gradtol,
    stationary = stationary,
    kkt1 = kkt1,
    kkt2 = curvature$pass,
    kkt2_tolerance = kkt2tol,
    kkt2_method = curvature$method,
    kkt2_note = curvature$note,
    kkt2_dimension = curvature$dimension,
    kkt2_weak_bounds = curvature$weak,
    kkt2_span_ratio = curvature$ratio,
    lower = lo,
    upper = hi,
    active_lower = at_lower,
    active_upper = at_upper,
    curvature_ok = curvature_ok,
    free_information_min = free_min,
    information_min_eigenvalue = information_min,
    information_max_eigenvalue = information_max,
    information_condition = information_condition,
    information_valid = information_valid,
    inference_ready = success && information_valid && !any(active),
    notes = notes
  )
  result$message <- paste(
    c(result$backend_message, if (!success) notes),
    collapse = " "
  )
  result$message <- trimws(result$message)
  result
}
