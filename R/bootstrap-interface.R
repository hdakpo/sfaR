################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Shared refitting, reproducible execution and bootstrap statistics
#-------------------------------------------------------------------------------

# Remove session-bound caches before sending models to workers ----------
.sfa_portable <- function(x) {
  if (inherits(x, "formula")) {
    old <- environment(x)
    env <- new.env(parent = asNamespace("stats"))
    for (n in all.vars(x)) {
      if (exists(n, old, inherits = TRUE) && !exists(n, env, inherits = TRUE)) {
        value <- get(n, old, inherits = TRUE)
        if (!is.environment(value) && typeof(value) != "externalptr") {
          assign(n, value, env)
        }
      }
    }
    calls <- all.names(x, functions = TRUE, unique = TRUE)
    for (n in calls) {
      if (!exists(n, env, inherits = TRUE) && exists(n, old, inherits = TRUE)) {
        value <- get(n, old, inherits = TRUE)
        if (is.function(value)) assign(n, value, env)
      }
    }
    environment(x) <- env
    return(x)
  }
  # do.call() can embed formula objects, including their original environments,
  # inside a stored call rather than a list field.
  if (is.call(x)) {
    values <- as.list(x)
    for (i in seq_along(values)) {
      value <- values[[i]]
      if (is.function(value) && isNamespace(environment(value))) {
        next
      }
      values[i] <- list(.sfa_portable(value))
    }
    return(as.call(values))
  }
  if (is.environment(x) || typeof(x) == "externalptr" || is.function(x)) {
    return(NULL)
  }
  if (is.list(x) && !is.data.frame(x)) {
    remove <- c(
      "mleObj",
      "engine",
      "ad",
      "probitObj",
      "probitFit",
      "startResults",
      "bootstrap",
      "inference",
      "conditionalBackend",
      "backend"
    )
    for (n in intersect(names(x), remove)) {
      x[[n]] <- NULL
    }
    for (i in seq_along(x)) {
      x[i] <- list(.sfa_portable(x[[i]]))
    }
  }
  x
}

# Recover refitting controls from saved model settings ----------
.sfa_refit_spec <- function(object) {
  if (!is.null(object$refitSpec)) {
    spec <- object$refitSpec
    spec$args <- .sfa_control_args(spec$args, spec$fun)
    return(spec)
  }
  if (inherits(object, "sfaendocross")) {
    return(list(fun = ".sfa_endo_refit", args = list()))
  }
  if (inherits(object, "sfametacross")) {
    return(list(fun = ".sfa_meta_refit", args = list()))
  }
  fun <- if (inherits(object, "sfamixturecross")) {
    ".sfa_lcm_fit"
  } else if (inherits(object, "sfaselectioncross")) {
    "sfaselectioncross"
  } else {
    "sfacross"
  }
  form <- if (inherits(object$formula, "Formula")) {
    stats::formula(object$formula, lhs = 1, rhs = 1)
  } else {
    object$formula
  }
  env <- environment(form) %||% parent.frame()
  args <- list()
  cl <- as.list(object$call)[-1L]
  accepted <- union(
    names(formals(get(fun, mode = "function"))),
    setdiff(names(.sfa_control_defaults(.sfa_control_model(fun))), "seed")
  )
  for (n in intersect(names(cl), accepted)) {
    if (
      n %in%
        c(
          "data",
          "weights",
          "subset",
          "start",
          "startList",
          "bootstrap",
          "inference"
        )
    ) {
      next
    }
    args[n] <- list(tryCatch(eval(cl[[n]], env), error = function(e) {
      stop(
        "Refit argument '",
        n,
        paste0(
          "' is unavailable; ",
          "refit once with the current package."
        ),
        call. = FALSE
      )
    }))
  }
  for (n in intersect(
    names(object),
    names(formals(get(fun, mode = "function")))
  )) {
    if (
      n %in%
        c(
          "data",
          "weights",
          "subset",
          "start",
          "startList",
          "bootstrap",
          "inference",
          "formula",
          "hessianType"
        )
    ) {
      next
    }
    args[n] <- list(object[[n]])
  }
  args$formula <- form
  list(fun = fun, args = .sfa_control_args(args, fun))
}

# Freeze fitted bases while retaining the response expression ----------
.sfa_refit_forms <- function(object, args) {
  if (inherits(object, "sfamixturecross")) {
    args$formula <- lapply(object$classes, function(z) {
      .sfa_freeze_formula(
        stats::formula(z$formula, lhs = 1, rhs = 1),
        z$modelInfo$terms
      )
    })
    for (n in c(muhet = "muHvar", uhet = "uHvar", vhet = "vHvar")) {
      field <- names(c(muhet = "muHvar", uhet = "uHvar", vhet = "vHvar"))[match(
        n,
        c("muHvar", "uHvar", "vHvar")
      )]
      args[[field]] <- lapply(object$classes, function(z) {
        j <- .sfa_rhs(z$modelInfo, n)
        if (is.null(j)) {
          return(~1)
        }
        .sfa_freeze_formula(
          stats::formula(z$formula, lhs = 0, rhs = j),
          z$modelInfo$terms
        )
      })
    }
    args$thet <- .sfa_freeze_formula(
      stats::formula(object$membershipFormula, lhs = 0, rhs = 1),
      object$membershipInfo$terms
    )
    if (identical(object$mixtureKind, "nlc")) {
      args$.structured$sfhet <- lapply(object$behavior, function(b) {
        .sfa_freeze_formula(
          stats::formula(b$formula, lhs = 0, rhs = 1),
          b$modelInfo$terms
        )
      })
    }
  } else if (inherits(object, "sfacross")) {
    for (n in c("formula", "muhet", "uhet", "vhet")) {
      field <- switch(
        n,
        formula = "Xvar",
        muhet = "muHvar",
        uhet = "uHvar",
        vhet = "vHvar"
      )
      j <- .sfa_rhs(object$modelInfo, field)
      if (!is.null(j)) {
        args[[n]] <- .sfa_freeze_formula(
          stats::formula(
            object$formula,
            lhs = as.integer(n == "formula"),
            rhs = j
          ),
          object$modelInfo$terms
        )
      }
    }
  }
  args
}

# Refit on explicitly supplied retained data and weights ----------
.sfa_refit <- function(
  object,
  data = object$modelData,
  weights = NULL,
  changes = list(),
  evaluate = TRUE,
  warmStart = TRUE
) {
  if (inherits(object, "sfabootstrap")) {
    class(object) <- setdiff(class(object), "sfabootstrap")
  }
  .sfa_logical(evaluate, "evaluate")
  if (!is.data.frame(data) || !nrow(data)) {
    stop("A nonempty refit data frame is required.", call. = FALSE)
  }
  if (is.null(weights)) {
    weights <- .sfa_boot_weights(object)
  }
  if (!is.null(changes$data)) {
    data <- changes$data
    changes$data <- NULL
    if (is.null(changes$weights)) weights <- rep(1, nrow(data))
  }
  if (!is.null(changes$weights)) {
    weights <- changes$weights
    changes$weights <- NULL
  }
  spec <- .sfa_refit_spec(object)
  if (inherits(object, "sfaendocross") && !length(changes) && evaluate) {
    if (".sfa_boot_response" %in% names(data)) {
      object$formula[[2L]] <- as.name(".sfa_boot_response")
    }
    return(.sfa_endo_refit(object, data, weights))
  }
  if (inherits(object, "sfametacross") && !length(changes) && evaluate) {
    if (".sfa_boot_response" %in% names(data)) {
      object$formula[[2L]] <- as.name(".sfa_boot_response")
      for (g in object$groupNames) {
        object$groupSpecs[[g]]$formula[[2L]] <- as.name(".sfa_boot_response")
      }
    }
    data$.sfa_meta_boot_weight <- weights
    return(.sfa_meta_refit(object, data))
  }
  args <- .sfa_refit_forms(object, spec$args)
  if (inherits(object, "sfaendocross")) {
    forms <- lapply(names(object$formulas), function(n) {
      .sfa_freeze_formula(object$formulas[[n]], object$designs[[n]]$terms)
    })
    names(forms) <- names(object$formulas)
    args$formula <- stats::as.formula(
      call("~", object$formula[[2L]], forms$X[[2L]]),
      env = environment(forms$X)
    )
    args$instruments <- forms$Q
    args$uhet <- forms$U
    args$vhet <- forms$W
    args$muhet <- forms$A %||% ~1
  }
  if (inherits(object, "sfaselectioncross")) {
    fits <- if (identical(object$switchingVersion, 2L)) {
      object$componentFits
    } else {
      list(object)
    }
    for (n in c("frontierF", "muhet", "uhet", "vhet")) {
      field <- switch(
        n,
        frontierF = "Xvar",
        muhet = "muHvar",
        uhet = "uHvar",
        vhet = "vHvar"
      )
      fs <- lapply(fits, function(f) {
        j <- .sfa_rhs(f$modelInfo, field)
        if (is.null(j)) {
          return(~1)
        }
        .sfa_freeze_formula(
          stats::formula(
            f$formula,
            lhs = as.integer(n == "frontierF"),
            rhs = j
          ),
          f$modelInfo$terms
        )
      })
      args[[n]] <- if (length(fs) == 1L) fs[[1L]] else fs
    }
    args$selectionF <- .sfa_freeze_formula(
      object$selectionF,
      object$selectionTerms
    )
  }
  if (inherits(object, "sfabiecross")) {
    args$bound <- if (object$estimatedBound) {
      .sfa_freeze_formula(
        stats::formula(object$boundDesign$formula, lhs = 0, rhs = 1),
        object$boundDesign$info$terms
      )
    } else {
      if (!is.null(changes$bound)) {
        changes$bound
      } else {
        data$.sfa_bie_bound %||%
          if (length(object$fixedBound) == 1L) {
            object$fixedBound
          } else {
            stop("Supply fixed bounds for the refit rows.")
          }
      }
    }
  }
  args$data <- data
  args$weights <- weights
  args$subset <- NULL
  args$printInfo <- FALSE
  args$control$warn_nonconvergence <- FALSE
  if (warmStart && !inherits(object, c("sfametacross", "sfaselectioncross"))) {
    args$start <- unname(object$mlParam)
  }
  args$startList <- NULL
  if (spec$fun == ".sfa_lcm_fit") {
    args$.call <- NULL
    args$.caller <- parent.frame()
  }
  # Simulated responses are supplied on the modeled scale;
  # arbitrary LHS formulas need no inversion.
  if (".sfa_boot_response" %in% names(data)) {
    replace <- function(f) {
      f[[2L]] <- as.name(".sfa_boot_response")
      f
    }
    n <- if (inherits(object, "sfaselectioncross")) "frontierF" else "formula"
    args[[n]] <- if (is.list(args[[n]]) && !inherits(args[[n]], "formula")) {
      lapply(args[[n]], replace)
    } else {
      replace(args[[n]])
    }
    if (inherits(object, "sfaselectioncross")) {
      args$selectionF[[2L]] <- as.name(".sfa_boot_selected")
    }
  }
  changes <- .sfa_control_args(changes, spec$fun)
  args <- .sfa_fit_merge(args, changes)
  if ("bootstrap" %in% names(formals(get(spec$fun, mode = "function")))) {
    args$bootstrap <- list()
  }
  if ("inference" %in% names(formals(get(spec$fun, mode = "function")))) {
    args$inference <- list(method = "none")
  }
  args <- args[intersect(
    names(args),
    names(formals(get(spec$fun, mode = "function")))
  )]
  if (!evaluate) {
    return(as.call(c(list(as.name(spec$fun)), args)))
  }
  do.call(get(spec$fun, mode = "function"), args)
}

# Retrieve aligned fitted weights for every model family ----------
.sfa_boot_weights <- function(object) {
  if (inherits(object, c("sfaendocross", "sfametacross"))) {
    return(object$weights %||% object$fitWeights)
  }
  object$dataTable$weights %||% object$fitWeights
}

# Run jobs with reproducible sequential or parallel RNG streams ----------
.sfa_execute <- function(
  jobs,
  worker,
  seed,
  parallel = FALSE,
  progress = FALSE
) {
  .sfa_logical(parallel, "parallel")
  .sfa_logical(progress, "progress")
  seed <- .sfa_number(seed, "seed", 0, .Machine$integer.max, integer = TRUE)
  if (parallel && !requireNamespace("future.apply", quietly = TRUE)) {
    stop("Parallel execution requires future.apply.", call. = FALSE)
  }
  if (progress && !requireNamespace("progressr", quietly = TRUE)) {
    stop("Progress reporting requires progressr.", call. = FALSE)
  }
  .sfa_lcm_rng(seed, {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(seed)
    seeds <- vector("list", length(jobs))
    next_seed <- .Random.seed
    for (i in seq_along(jobs)) {
      seeds[[i]] <- next_seed
      next_seed <- parallel::nextRNGStream(next_seed)
    }
    run <- function() {
      p <- if (progress) {
        progressr::progressor(steps = length(jobs))
      } else {
        function(...) NULL
      }
      if (!progress) {
        environment(p) <- baseenv()
      }
      f <- function(i) {
        assign(".Random.seed", seeds[[i]], .GlobalEnv)
        on.exit(p(message = paste("Completed", i, "of", length(jobs))))
        worker(jobs[[i]])
      }
      # Isolate the callback from the enclosing RNG/refit promise frames.
      environment(f) <- list2env(
        list(seeds = seeds, jobs = jobs, worker = worker, p = p),
        parent = asNamespace("sfaR")
      )
      if (parallel) {
        future.apply::future_lapply(
          seq_along(jobs),
          f,
          future.seed = seeds,
          future.packages = "sfaR"
        )
      } else {
        lapply(seq_along(jobs), f)
      }
    }
    if (progress) progressr::with_progress(run()) else run()
  })
}

# Capture worker messages while passing progress conditions through ----------
.sfa_capture_job <- function(expr) {
  messages <- warnings <- character()
  output <- capture.output(
    value <- tryCatch(
      withCallingHandlers(
        force(expr),
        message = function(m) {
          messages <<- c(messages, conditionMessage(m))
          invokeRestart("muffleMessage")
        },
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
  )
  list(
    value = if (!inherits(value, "error")) value else NULL,
    error = if (inherits(value, "error")) conditionMessage(value) else NULL,
    messages = messages,
    warnings = warnings,
    output = output
  )
}

# Flatten numeric statistics into a stable labeled coordinate vector ----------
.sfa_stat_vector <- function(x, prefix = "") {
  if (is.data.frame(x) || is.matrix(x)) {
    rn <- rownames(x) %||% as.character(seq_len(nrow(x)))
    out <- lapply(seq_len(ncol(x)), function(j) {
      v <- x[, j]
      if (!is.numeric(v)) {
        return(numeric())
      }
      stats::setNames(
        as.numeric(v),
        paste0(prefix, colnames(x)[j], "[", rn, "]")
      )
    })
    return(unlist(out, use.names = TRUE))
  }
  if (is.numeric(x)) {
    return(stats::setNames(
      as.numeric(x),
      paste0(prefix, names(x) %||% seq_along(x))
    ))
  }
  if (is.list(x)) {
    return(unlist(
      lapply(seq_along(x), function(i) {
        .sfa_stat_vector(
          x[[i]],
          paste0(prefix, (names(x) %||% seq_along(x))[i], "::")
        )
      }),
      use.names = TRUE
    ))
  }
  numeric()
}

# Evaluate requested statistics on a fixed prediction sample ----------
.sfa_boot_stat <- function(object, statistic, data, options = list()) {
  if (statistic == "coefficients") {
    if (inherits(object, "sfametacross")) {
      return(.sfa_meta_statistics(object))
    }
    return(coef(object))
  }
  if (
    inherits(object, "sfabiecross") &&
      !object$estimatedBound &&
      is.null(options$bound) &&
      !is.null(data$.sfa_bie_bound)
  ) {
    options$bound <- data$.sfa_bie_bound
  }
  fields <- options$fields
  options$fields <- NULL
  if (statistic == "efficiencies") {
    value <- do.call(
      efficiencies,
      c(list(object = object, newData = data), options)
    )
    if (is.data.frame(value) && is.null(fields)) {
      fields <- names(value)[
        vapply(value, is.numeric, logical(1)) &
          !grepl(
            "LB|UB|lower|upper|quantile|mode|bound",
            names(value),
            ignore.case = TRUE
          )
      ]
      fields <- fields[!grepl("^Id|^Nobs|^weights$", fields)]
    }
  } else if (statistic == "predictions") {
    value <- do.call(predict, c(list(object = object, newdata = data), options))
  } else {
    fun <- switch(
      statistic,
      marginal = marginal,
      partialEffects = partialEffects,
      stop("Unknown bootstrap statistic.", call. = FALSE)
    )
    value <- do.call(fun, c(list(object = object, newData = data), options))
  }
  if (!is.null(fields)) {
    if (!is.data.frame(value) && !is.matrix(value)) {
      stop("fields requires a tabular statistic.", call. = FALSE)
    }
    if (!all(fields %in% colnames(value))) {
      stop("Requested statistic fields are unavailable.", call. = FALSE)
    }
    value <- value[, fields, drop = FALSE]
  }
  z <- .sfa_stat_vector(value)
  if (!length(z) || anyDuplicated(names(z))) {
    stop("Statistic has no uniquely named numeric coordinates.", call. = FALSE)
  }
  z
}

# Simulate inefficiency from the nineteen fitted families ----------
.sfa_draw_u <- function(driver, n = length(driver$su)) {
  if (driver$family == "zero") {
    return(rep(0, n))
  }
  u <- .sfa_meta_rprior(n, driver)
  if (length(u) != n || any(!is.finite(u)) || any(u < 0)) {
    stop(
      "Inefficiency simulation overflowed or left its support.",
      call. = FALSE
    )
  }
  u
}

# Simulate a response with the fitted dependence structure ----------
.sfa_parametric_data <- function(object) {
  data <- object$modelData
  n <- nrow(data)
  if (inherits(object, "sfabiecross")) {
    state <- .sfa_bie_prediction(object, response = FALSE)$states
    y <- drop(object$matrices$Xvar %*% object$mlParam[object$index$beta]) +
      stats::rnorm(n, sd = exp(state[, 4L] / 2)) -
      object$S * .sfa_bie_rprior(object)
  } else if (inherits(object, "sfametacross")) {
    if (object$approach == "huang") {
      stop(
        paste0(
          "The Huang model has no specified joint simulation model for group frontiers and gaps; ",
          "use a pairs bootstrap."
        ),
        call. = FALSE
      )
    }
    y <- numeric(n)
    for (g in object$groupNames) {
      at <- which(as.character(data[[object$groupName]]) == g)
      child <- object$groups[[g]]
      v <- .sfa_meta_view(child, data[at, , drop = FALSE])
      d <- .sfa_meta_drivers(v)
      y[at] <- drop(v$matrices$Xvar %*% v$par[v$index$frontier]) +
        stats::rnorm(length(at), sd = d$sv) -
        object$S * .sfa_draw_u(d)
    }
  } else if (inherits(object, "sfaendocross")) {
    M <- .sfa_endo_matrices(object, data)
    z <- .sfa_endo_unpack(object$mlParam, object$index, ncol(M$D), ncol(M$Q))
    D <- M$Q %*% z$Pi + matrix(stats::rnorm(n * ncol(M$D)), n) %*% t(z$L)
    data[all.vars(object$endogenous)] <- as.data.frame(D)
    M <- .sfa_endo_matrices(object, data)
    z <- .sfa_endo_parts(object$mlParam, M, object$index)
    d <- list(
      family = object$udist,
      su = exp(z$Wu / 2),
      mu = z$mu,
      shape = stats::setNames(
        exp(object$mlParam[object$index$shape]),
        sub("^log_", "", object$spec$shape)
      )
    )
    y <- z$frontier +
      z$correction +
      stats::rnorm(n, sd = exp(z$Ww / 2)) -
      object$S * .sfa_draw_u(d)
  } else if (inherits(object, "sfaselectioncross")) {
    Z <- .sfa_sel_selection_design(object, data, response = FALSE)$Z
    a <- stats::rnorm(n)
    selected <- as.integer(drop(Z %*% object$probitParam) + a > 0)
    data$.sfa_boot_selected <- selected
    y <- rep(NA_real_, n)
    fits <- if (identical(object$switchingVersion, 2L)) {
      object$componentFits
    } else {
      list(object)
    }
    for (k in seq_along(fits)) {
      f <- fits[[k]]
      # Evaluate each potential frontier on all original covariate rows.
      child <- .sfa_sel_child(f)
      v <- .sfa_meta_view(child, data)
      d <- .sfa_meta_drivers(v)
      rho <- f$rho
      # The internal regime-0 fit uses the complementary selection event.
      sign <- if (k == 1L) 1 else -1
      noise <- d$sv * (rho * sign * a + sqrt(1 - rho^2) * stats::rnorm(n))
      value <- drop(v$matrices$Xvar %*% v$par[v$index$frontier]) +
        noise -
        object$S * .sfa_draw_u(d)
      at <- selected == if (k == 1L) 1L else 0L
      y[at] <- value[at]
    }
  } else if (inherits(object, "sfamixturecross")) {
    pi <- .sfa_lcm_prior(object, data)$prior
    draw <- stats::runif(n)
    membership <- 1L + rowSums(t(apply(pi, 1, cumsum)) < draw)
    membership <- pmin(ncol(pi), membership)
    y <- numeric(n)
    for (k in seq_len(object$nClasses)) {
      at <- which(membership == k)
      if (!length(at)) {
        next
      }
      child <- .sfa_lcm_class_object(object, k, data[at, , drop = FALSE])
      v <- .sfa_meta_view(child, data[at, , drop = FALSE])
      d <- .sfa_meta_drivers(v)
      y[at] <- drop(v$matrices$Xvar %*% v$par[v$index$frontier]) +
        stats::rnorm(length(at), sd = d$sv) -
        object$S * .sfa_draw_u(d)
    }
  } else {
    v <- .sfa_meta_view(object, data)
    d <- .sfa_meta_drivers(v)
    y <- drop(v$matrices$Xvar %*% v$par[v$index$frontier]) +
      stats::rnorm(n, sd = d$sv) -
      object$S * .sfa_draw_u(d)
  }
  if (any(!is.finite(y[!is.na(y)]))) {
    stop("Response simulation overflowed.", call. = FALSE)
  }
  data$.sfa_boot_response <- y
  data
}

# Find the minimum-cost assignment of exchangeable components ----------
.sfa_assignment <- function(cost) {
  K <- nrow(cost)
  if (K != ncol(cost) || K > 10L) {
    stop("Invalid alignment cost matrix.", call. = FALSE)
  }
  N <- 2^K
  dp <- rep(Inf, N)
  dp[1L] <- 0
  parent <- chosen <- integer(N)
  bits <- bitwShiftL(1L, seq_len(K) - 1L)
  for (mask in 0:(N - 2L)) {
    if (!is.finite(dp[mask + 1L])) {
      next
    }
    used <- bitwAnd(mask, bits) != 0L
    row <- sum(used) + 1L
    for (j in which(!used)) {
      target <- bitwOr(mask, bits[j]) + 1L
      value <- dp[mask + 1L] + cost[row, j]
      if (value < dp[target]) {
        dp[target] <- value
        parent[target] <- mask + 1L
        chosen[target] <- j
      }
    }
  }
  if (!is.finite(dp[N])) {
    stop("No compatible component alignment exists.", call. = FALSE)
  }
  at <- N
  perm <- integer(K)
  for (k in K:1L) {
    perm[k] <- chosen[at]
    at <- parent[at]
  }
  perm
}

# Align classes or technologies before collecting statistics ----------
.sfa_boot_align <- function(fit, reference, data) {
  if (inherits(reference, "sfametacross")) {
    return(.sfa_boot_align_meta(fit, reference, data))
  }
  if (identical(reference$switchingVersion, 2L)) {
    result <- reference
    result$mlParam <- stats::setNames(
      as.numeric(fit$mlParam),
      names(reference$mlParam)
    )
    result$probitParam <- stats::setNames(
      as.numeric(fit$probitParam),
      names(reference$probitParam)
    )
    result$componentFits <- Map(
      function(f, r) .sfa_boot_align_scalar(f, r, data),
      fit$componentFits,
      reference$componentFits
    )
    result$bootstrap <- NULL
    return(result)
  }
  if (!inherits(reference, "sfamixturecross")) {
    return(.sfa_boot_align_scalar(fit, reference, data))
  }
  nested <- identical(reference$mixtureKind, "nlc")
  K <- if (nested) reference$nTechnologies else reference$nClasses
  leaves <- if (nested) seq.int(1L, reference$nClasses, 2L) else seq_len(K)
  a <- .sfa_lcm_post(reference, data)$log_density
  b <- .sfa_lcm_post(fit, data)$log_density
  cost <- matrix(Inf, K, K)
  for (i in seq_len(K)) {
    for (j in seq_len(K)) {
      x <- reference$classes[[leaves[i]]]
      y <- fit$classes[[leaves[j]]]
      if (x$spec$name != y$spec$name) {
        next
      }
      am <- .sfa_lcm_class_object(
        reference,
        leaves[i],
        data,
        response = FALSE
      )$.sfacross_cache
      bm <- .sfa_lcm_class_object(
        fit,
        leaves[j],
        data,
        response = FALSE
      )$.sfacross_cache
      if (!.sfa_same_design(am, bm)) {
        next
      }
      aa <- pmax(-1e6, a[, leaves[i]])
      bb <- pmax(-1e6, b[, leaves[j]])
      cost[i, j] <- mean((aa - bb)^2)
    }
  }
  za <- .sfa_lcm_design(
    reference$membershipFormula,
    reference$membershipInfo,
    data,
    "Zvar"
  )$Zvar
  zb <- .sfa_lcm_design(
    fit$membershipFormula,
    fit$membershipInfo,
    data,
    "Zvar"
  )$Zvar
  if (!.sfa_same_design(list(Z = za), list(Z = zb))) {
    stop(
      "Membership transformation basis changed during refitting.",
      call. = FALSE
    )
  }
  perm <- .sfa_assignment(cost)
  if (nested) {
    for (j in seq_len(K)) {
      ar <- reference$behavior[[j]]
      br <- fit$behavior[[perm[j]]]
      qa <- .sfa_lcm_design(ar$formula, ar$modelInfo, data, "Qvar")$Qvar
      qb <- .sfa_lcm_design(br$formula, br$modelInfo, data, "Qvar")$Qvar
      if (!.sfa_same_design(list(Q = qa), list(Q = qb))) {
        stop(
          "Status transformation basis changed during refitting.",
          call. = FALSE
        )
      }
    }
  }
  full <- if (nested) as.vector(rbind(2L * perm - 1L, 2L * perm)) else perm
  p <- reference$mlParam
  assigned <- rep(FALSE, length(p))
  for (k in seq_along(full)) {
    target <- reference$classes[[k]]$index
    values <- fit$mlParam[fit$classes[[full[k]]]$index]
    if (length(values) != length(target)) {
      stop("Aligned parameter dimension changed.", call. = FALSE)
    }
    if (
      any(
        assigned[target] & abs(p[target] - values) > 1e-7 * pmax(1, abs(values))
      )
    ) {
      stop(
        "Alignment would violate shared-coefficient restrictions.",
        call. = FALSE
      )
    }
    p[target] <- values
    assigned[target] <- TRUE
  }
  theta <- if (K == 1L) {
    matrix(0, ncol(reference$Zvar), 1L)
  } else {
    cbind(matrix(fit$mlParam[as.vector(fit$membership)], ncol = K - 1L), 0)
  }
  if (
    !nested &&
      !identical(perm, seq_len(K)) &&
      (reference$linkF %||% "logit") != "logit"
  ) {
    stop(
      "Non-logit membership cannot be relabelled by a linear coefficient map.",
      call. = FALSE
    )
  }
  theta <- sweep(theta[, perm, drop = FALSE], 1L, theta[, perm[K]], "-")
  p[as.vector(reference$membership)] <- as.vector(theta[,
    seq_len(K - 1L),
    drop = FALSE
  ])
  if (nested) {
    for (j in seq_len(K)) {
      p[reference$behavior[[j]]$index] <- fit$mlParam[
        fit$behavior[[perm[j]]]$index
      ]
    }
  }
  # Prediction metadata comes from the fixed reference basis, with aligned
  # fitted parameters.
  result <- reference
  result$mlParam <- p
  for (k in seq_along(full)) {
    for (n in c("obs_args", "obs_name", "intInfo", "intRuleUsed")) {
      result$classes[[k]][n] <- list(fit$classes[[full[k]]][[n]])
    }
  }
  result$bootstrap <- NULL
  attr(result, "bootstrapAlignment") <- full
  result
}

# Check estimator-specific convergence independently of covariance ----------
.sfa_boot_checked <- function(object) {
  if (inherits(object, "sfametacross")) {
    return(
      all(object$convergence) &&
        (object$approach != "huang" || .sfa_meta_huang_ready(object$meta))
    )
  }
  ok <- isTRUE(object$convergenceDiagnostics$success)
  if (inherits(object, "sfabiecross")) {
    ok <- ok &&
      isTRUE(object$informationValid) &&
      (!isTRUE(object$intInfo$accuracy$required) ||
        isTRUE(object$intInfo$accuracy$passed))
  }
  if (inherits(object, "sfaselectioncross")) {
    ok <- ok && isTRUE(object$probitDiagnostics$success)
  }
  if (inherits(object, "sfamixturecross")) {
    ok <- ok && isTRUE(object$lcmDiagnostics$information_valid)
    if (ok) {
      ok <- !length(.sfa_ic_mixture_reasons(
        object,
        object$dataTable$weights > 0,
        length(object$mlParam)
      ))
    }
  }
  if (
    any(
      c(
        object$convergenceDiagnostics$active_lower,
        object$convergenceDiagnostics$active_upper
      ),
      na.rm = TRUE
    )
  ) {
    ok <- FALSE
  }
  ok && !.sfa_order_inference_failed(object)
}

# Forward legacy arguments while retaining saved result fields ----------
.sfa_legacy_bootstrap <- function(object, control, meta = FALSE) {
  allowed <- c(
    "B",
    "seed",
    "level",
    "requireConvergence",
    "requireDomain",
    "maxFailureFraction",
    if (meta) c("method", "summaries")
  )
  ctl <- .sfa_endo_controls(
    control,
    allowed,
    if (meta) "inference" else "bootstrap"
  )
  defaults <- list(
    B = if (meta) 199L else 0L,
    seed = 12345L,
    level = .95,
    requireConvergence = TRUE,
    requireDomain = TRUE,
    maxFailureFraction = .2,
    method = if (meta) "none" else "bootstrap",
    summaries = FALSE
  )
  ctl <- utils::modifyList(defaults, ctl)
  if (ctl$method == "none" || ctl$B == 0L) {
    return(list(method = "none", B = 0L, valid = FALSE, control = ctl))
  }
  domain <- .sfa_likelihood_domain(object)
  if (ctl$requireDomain && !isTRUE(domain$passed)) {
    warning(
      "Bootstrap skipped because the likelihood domain is unverified: ",
      paste(domain$reasons, collapse = " "),
      call. = FALSE
    )
    return(list(
      method = "bootstrap",
      B = ctl$B,
      successful = 0L,
      valid = FALSE,
      skipped = TRUE,
      covariance = NULL,
      control = ctl,
      domainVerified = FALSE,
      domainChecks = list(reference = domain)
    ))
  }
  if (ctl$requireConvergence && !.sfa_boot_checked(object)) {
    warning(
      "Bootstrap skipped because the convergence checks or Huang interior-solution checks did not pass.",
      call. = FALSE
    )
    return(list(
      method = "bootstrap",
      B = ctl$B,
      successful = 0L,
      valid = FALSE,
      skipped = TRUE,
      covariance = NULL,
      control = ctl
    ))
  }
  result <- bootstrapSFA(
    object,
    B = ctl$B,
    seed = ctl$seed,
    statistics = c("coefficients", if (meta && ctl$summaries) "efficiencies"),
    control = ctl[c(
      "requireConvergence",
      "requireDomain",
      "maxFailureFraction"
    )]
  )$bootstrap
  if (meta && ctl$summaries && isTRUE(result$valid)) {
    ref <- .sfa_meta_statistics(object, summaries = TRUE)
    fields <- sub("^mean::", "", names(ref)[grepl("^mean::", names(ref))])
    d <- result$statistics$efficiencies$draws
    extra <- lapply(fields, function(f) {
      at <- startsWith(colnames(d), paste0(f, "["))
      if (!any(at)) {
        return(rep(NA_real_, nrow(d)))
      }
      rowMeans(d[, at, drop = FALSE])
    })
    extra <- do.call(cbind, extra)
    colnames(extra) <- paste0("mean::", fields)
    result$draws <- cbind(result$draws, extra)
    good <- result$diagnostics$success
    result$covariance <- stats::cov(result$draws[good, , drop = FALSE])
  }
  result$method <- "bootstrap"
  result$control <- ctl
  result$interval <- if (result$valid) {
    t(apply(
      result$draws[result$diagnostics$success, , drop = FALSE],
      2,
      stats::quantile,
      probs = c((1 - ctl$level) / 2, (1 + ctl$level) / 2),
      names = FALSE
    ))
  } else {
    NULL
  }
  if (!is.null(result$interval)) {
    colnames(result$interval) <- c("lower", "upper")
  }
  result
}

# Compare original and refitted design matrices ----------
.sfa_same_design <- function(a, b) {
  if (!identical(names(a), names(b))) {
    return(FALSE)
  }
  all(vapply(
    names(a),
    function(n) {
      isTRUE(all.equal(
        unname(a[[n]]),
        unname(b[[n]]),
        tolerance = 1e-10,
        check.attributes = FALSE
      ))
    },
    logical(1)
  ))
}

# Map refitted coefficients to the original prediction basis ----------
.sfa_boot_align_scalar <- function(fit, reference, data) {
  if (length(fit$mlParam) != length(reference$mlParam)) {
    stop("Refitted coefficient dimension changed.", call. = FALSE)
  }
  if (inherits(reference, "sfaendocross")) {
    a <- .sfa_endo_matrices(reference, data)
    b <- .sfa_endo_matrices(fit, data)
  } else if (inherits(reference, "sfabiecross")) {
    bound <- if (!reference$estimatedBound) data$.sfa_bie_bound else NULL
    a <- .sfa_bie_data(reference, data, bound, response = FALSE)$M
    b <- .sfa_bie_data(fit, data, bound, response = FALSE)$M
  } else {
    a <- .sfa_meta_matrices(reference, data)
    b <- .sfa_meta_matrices(fit, data)
  }
  if (!.sfa_same_design(a, b)) {
    stop(
      "Refitted transformation basis differs from the original prediction basis.",
      call. = FALSE
    )
  }
  if (inherits(reference, "sfaselectioncross")) {
    A <- .sfa_sel_selection_design(reference, data, response = FALSE)$Z
    B <- .sfa_sel_selection_design(fit, data, response = FALSE)$Z
    if (!isTRUE(all.equal(unname(A), unname(B), tolerance = 1e-10))) {
      stop("Refitted selection basis changed.", call. = FALSE)
    }
  }
  result <- reference
  result$mlParam <- stats::setNames(
    as.numeric(fit$mlParam),
    names(reference$mlParam)
  )
  for (n in c(
    "intInfo",
    "intRuleUsed",
    "integrationArguments",
    "grid",
    "accuracyPassed",
    "accuracyHistory",
    "engine",
    "integration",
    "selectionGrid",
    "rho",
    "probitParam",
    "reducedForm"
  )) {
    if (!is.null(fit[[n]])) result[n] <- list(fit[[n]])
  }
  if (!is.null(result$probitParam)) {
    names(result$probitParam) <- names(reference$probitParam)
  }
  result$bootstrap <- NULL
  result
}

# Retain group bases and the newly estimated envelope ----------
.sfa_boot_align_meta <- function(fit, reference, data) {
  # This validates same-dimensional group/meta designs, ignoring frozen-label
  # expansion.
  .sfa_meta_statistics(fit, reference)
  result <- fit
  for (g in reference$groupNames) {
    result$groups[[g]] <- .sfa_boot_align_scalar(
      fit$groups[[g]],
      reference$groups[[g]],
      data
    )
  }
  if (reference$approach == "battese") {
    result$meta$coefficients <- stats::setNames(
      as.numeric(fit$meta$coefficients),
      names(reference$meta$coefficients)
    )
    result$meta$design <- reference$meta$design
    result$metaControl$formula <- reference$metaControl$formula
  }
  if (reference$approach == "huang") {
    # The gap-stage response is generated internally by native post-estimation.
    result$meta$fit <- reference$meta$fit
    result$meta$fit$mlParam <- stats::setNames(
      as.numeric(fit$meta$fit$mlParam),
      names(reference$meta$fit$mlParam)
    )
    result$meta$fit$intInfo <- fit$meta$fit$intInfo
    result$meta$fit$intRuleUsed <- fit$meta$fit$intRuleUsed
  }
  result
}

# Extract the original response on the modeled scale ----------
.sfa_model_response <- function(object, data) {
  f <- if (inherits(object, "sfaselectioncross")) {
    if (identical(object$switchingVersion, 2L)) {
      object$frontierF[[1L]]
    } else {
      object$frontierF
    }
  } else if (inherits(object, "sfamixturecross")) {
    stats::formula(object$classes[[1L]]$formula, lhs = 1, rhs = 1)
  } else {
    object$formula
  }
  if (inherits(f, "Formula")) {
    f <- stats::formula(f, lhs = 1, rhs = 1)
  }
  as.numeric(eval(f[[2L]], data, environment(f)))
}

# Recover original model dispatch and point estimates ----------
.sfa_boot_base <- function(object) {
  augmented <- inherits(object, "sfabootstrap")
  original <- object$bootstrap$originalRecords
  class(object) <- setdiff(class(object), "sfabootstrap")
  if (augmented && !is.null(original)) {
    object$bootstrap <- original$bootstrap
    object$inference <- original$inference
  }
  object
}

# Verify domain records before extracting bootstrap uncertainty ----------
.sfa_boot_domain_valid <- function(object) {
  b <- object$bootstrap
  checks <- b$domainChecks
  good <- b$diagnostics$success
  isTRUE(.sfa_likelihood_domain(object)$passed) &&
    isTRUE(b$domainVerified) &&
    isTRUE(checks$reference$passed) &&
    is.numeric(b$B) &&
    length(b$B) == 1L &&
    is.finite(b$B) &&
    b$B >= 2L &&
    is.logical(good) &&
    length(good) == b$B &&
    !anyNA(good) &&
    length(checks$replications) == b$B &&
    sum(good) >= 2L &&
    all(vapply(
      checks$replications[good],
      function(d) isTRUE(d$passed),
      logical(1)
    ))
}

# Retrieve a statistic and verify its saved evaluation settings ----------
.sfa_boot_result <- function(object, statistic, args = list()) {
  b <- object$bootstrap
  if (
    !identical(b$version, 1L) ||
      !isTRUE(b$valid) ||
      !.sfa_boot_domain_valid(object)
  ) {
    stop(
      paste0(
        "A valid shared bootstrap result is required; ",
        "inspect bootstrap$failures and domainChecks or rerun bootstrapSFA()."
      ),
      call. = FALSE
    )
  }
  z <- b$statistics[[statistic]]
  if (is.null(z)) {
    stop(
      paste0(
        "Statistic was not collected; ",
        "request it in bootstrapSFA(statistics=...)."
      ),
      call. = FALSE
    )
  }
  for (n in intersect(names(args), c("newData", "newdata"))) {
    d <- args[[n]]
    args[[n]] <- NULL
    if (!is.null(d)) {
      e <- b$evaluationData
      e$.sfa_boot_response <- e$.sfa_boot_selected <- NULL
      if (!identical(d, e)) {
        stop(
          paste0(
            "Bootstrap intervals belong to the saved evaluation rows; ",
            "run bootstrapSFA with this newData."
          ),
          call. = FALSE
        )
      }
    }
  }
  if (length(args)) {
    old <- b$statControl[[statistic]] %||% list()
    if (
      any(
        !vapply(
          names(args),
          function(n) identical(args[[n]], old[[n]]),
          logical(1)
        )
      )
    ) {
      stop(
        "Requested statistic arguments differ from the saved bootstrap target.",
        call. = FALSE
      )
    }
  }
  z
}

# Summarize sampling uncertainty alongside original estimates ----------
.sfa_boot_table <- function(
  object,
  statistic,
  level = .95,
  args = list(),
  method = "percentile"
) {
  level <- .sfa_level(level)
  method <- match.arg(method, c("percentile", "basic", "normal"))
  z <- .sfa_boot_result(object, statistic, args)
  good <- object$bootstrap$diagnostics$success
  draws <- z$draws[good, , drop = FALSE]
  se <- apply(draws, 2, stats::sd)
  mean <- colMeans(draws)
  q <- t(apply(
    draws,
    2,
    stats::quantile,
    probs = c((1 - level) / 2, (1 + level) / 2),
    names = FALSE
  ))
  if (method == "basic") {
    q <- cbind(2 * z$estimate - q[, 2], 2 * z$estimate - q[, 1])
  }
  if (method == "normal") {
    critical <- stats::qnorm((1 + level) / 2)
    q <- cbind(z$estimate - critical * se, z$estimate + critical * se)
  }
  data.frame(
    estimate = z$estimate,
    bootstrapMean = mean,
    bias = mean - z$estimate,
    std.error = se,
    lower = q[, 1],
    upper = q[, 2],
    row.names = names(z$estimate),
    check.names = FALSE
  )
}

# Map block and stage selectors to saved coefficient positions ----------
.sfa_boot_coefficient_keys <- function(object, args = list()) {
  original <- .sfa_boot_base(object)
  if (!inherits(original, "sfametacross")) {
    p <- do.call(coef, c(list(object = original), args))
    if (!is.numeric(p)) {
      stop("Select numeric fitted coefficients.", call. = FALSE)
    }
    return(stats::setNames(names(p), names(p)))
  }
  if (any(!names(args) %in% c("stage", "group"))) {
    stop("Unknown metafrontier coefficient selector.", call. = FALSE)
  }
  stage <- match.arg(args$stage %||% "groups", c("groups", "meta", "all"))
  group <- args$group
  if (stage != "groups" && !is.null(group)) {
    stop("'group' applies only to the group stage.", call. = FALSE)
  }
  groups <- function(g) {
    p <- coef(.sfa_meta_stage(original, "groups", g))
    stats::setNames(paste0("group[", g, "]::", names(p)), names(p))
  }
  if (stage == "groups") {
    if (!is.null(group)) {
      return(groups(group))
    }
    return(stats::setNames(
      lapply(original$groupNames, groups),
      original$groupNames
    ))
  }
  meta <- function() {
    p <- coef(original, stage = "meta")
    stats::setNames(paste0("meta::", names(p)), names(p))
  }
  if (stage == "meta") {
    return(meta())
  }
  list(
    groups = stats::setNames(
      lapply(original$groupNames, groups),
      original$groupNames
    ),
    meta = if (original$approach == "amsler") NULL else meta()
  )
}
