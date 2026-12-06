################################################################################
#
# R functions for the sfaR package
#
################################################################################

# ------------------------------------------------------------------------------
# Helpers shared by fitting and post-estimation
# ------------------------------------------------------------------------------

# Input normalization and model preparation ==========
# Expand shared inputs or validate one input per latent class ----------
.sfa_lcm_list <- function(x, K, name, formulas = FALSE) {
  if (formulas && inherits(x, "formula")) {
    return(rep(list(x), K))
  }
  if (!formulas && !is.list(x)) {
    if (!length(x) %in% c(1L, K)) {
      stop(
        "'",
        name,
        "' must have length 1 or the class count.",
        call. = FALSE
      )
    }
    return(rep(x, length.out = K))
  }
  if (
    !is.list(x) ||
      length(x) != K ||
      (formulas && !all(vapply(x, inherits, logical(1), "formula")))
  ) {
    stop(
      "'",
      name,
      "' must be a formula or a list of one formula per class.",
      call. = FALSE
    )
  }
  x
}

# Expand shared integration controls or validate separate controls ----------
.sfa_lcm_controls <- function(x, K) {
  if (!is.list(x)) {
    stop("'intControl' must be a list.", call. = FALSE)
  }
  if (
    length(x) == K &&
      is.null(names(x)) &&
      all(vapply(x, is.list, logical(1)))
  ) {
    return(x)
  }
  if (length(x) && is.null(names(x))) {
    stop(
      paste0(
        "Shared 'intControl' must be named; ",
        "per-class controls need K lists."
      ),
      call. = FALSE
    )
  }
  rep(list(x), K)
}

# Estimation rows, class designs, weights and parameter indices ----------
.sfa_lcm_prepare <- function(
  formula,
  muhet,
  uhet,
  vhet,
  thet,
  data,
  call,
  caller,
  udist,
  scaling,
  wscale,
  S,
  logDepVar,
  structured = NULL,
  extra = list()
) {
  K <- length(udist)
  nested <- identical(structured$kind, "nlc")
  status <- if (nested) {
    .sfa_lcm_list(structured$sfhet, K / 2L, "sfhet", TRUE)
  } else {
    list()
  }
  specs <- lapply(seq_len(K), function(k) {
    .sfacross_family(udist[k], scaling[k])
  })
  forms <- .sfa_lcm_list(formula, K, "formula", TRUE)
  mus <- .sfa_lcm_list(muhet, K, "muhet", TRUE)
  us <- .sfa_lcm_list(uhet, K, "uhet", TRUE)
  vs <- .sfa_lcm_list(vhet, K, "vhet", TRUE)
  for (k in seq_len(K)) {
    if (specs[[k]]$name == "zero") us[[k]] <- ~0
  }
  if (!inherits(thet, "formula")) {
    stop("'thet' must be a one-sided formula.", call. = FALSE)
  }
  allforms <- c(
    forms,
    mus[vapply(specs, `[[`, logical(1), "location")],
    us,
    vs,
    list(thet),
    status,
    extra
  )
  raw <- data
  if (is.environment(raw)) {
    vars <- unique(unlist(lapply(allforms, all.vars), use.names = FALSE))
    values <- lapply(vars, function(n) get(n, envir = raw, inherits = TRUE))
    names(values) <- vars
    n <- max(vapply(values, NROW, integer(1)))
    values <- values[vapply(values, NROW, integer(1)) == n]
    raw <- as.data.frame(values, optional = TRUE)
  } else if (is.list(raw) && !is.data.frame(raw)) {
    raw <- as.data.frame(raw, optional = TRUE)
  }
  if (!is.data.frame(raw) || !nrow(raw)) {
    stop("'data' must supply a nonempty data frame.", call. = FALSE)
  }
  # Equation formula + its terms ----------
  expand <- function(f, one = TRUE, intercept = TRUE) {
    F <- Formula::Formula(f)
    if (!identical(as.integer(length(F)), c(if (one) 0L else 1L, 1L))) {
      stop(
        paste0(
          "Every model equation must have exactly one RHS; ",
          "only frontier equations have a response."
        ),
        call. = FALSE
      )
    }
    f <- stats::formula(stats::terms(F, data = raw))
    if (length(attr(stats::terms(f), "offset"))) {
      stop("Offsets are not supported.", call. = FALSE)
    }
    if (one && intercept && attr(stats::terms(f), "intercept") != 1L) {
      stop(
        "Location and variance equations require intercepts.",
        call. = FALSE
      )
    }
    f
  }
  forms <- lapply(forms, expand, one = FALSE)
  response <- vapply(
    forms,
    function(f) paste(deparse(f[[2L]]), collapse = ""),
    ""
  )
  if (length(unique(response)) != 1L) {
    stop(
      "Every class must use the same response expression and response scale.",
      call. = FALSE
    )
  }
  us <- lapply(seq_len(K), function(k) {
    expand(us[[k]], intercept = specs[[k]]$name != "zero")
  })
  vs <- lapply(vs, expand)
  for (k in seq_len(K)) {
    if (specs[[k]]$location) {
      mus[[k]] <- expand(mus[[k]])
    }
  }
  thet <- expand(thet, intercept = FALSE)
  status <- lapply(status, expand, intercept = FALSE)
  extra <- lapply(extra, expand)
  classF <- lapply(seq_len(K), function(k) {
    do.call(
      Formula::as.Formula,
      c(
        list(forms[[k]]),
        if (specs[[k]]$location) list(mus[[k]]),
        list(us[[k]], vs[[k]])
      )
    )
  })
  parts <- unlist(
    lapply(classF, function(F) {
      lapply(seq_len(length(F)[2L]), function(j) {
        stats::formula(F, lhs = 0, rhs = j)
      })
    }),
    recursive = FALSE
  )
  joint <- do.call(
    Formula::as.Formula,
    c(list(forms[[1L]]), parts, list(thet), status, extra)
  )
  mc <- call[c(1L, match(c("subset", "weights"), names(call), nomatch = 0L))]
  mc[[1L]] <- quote(stats::model.frame)
  mc$formula <- joint
  mc$data <- quote(.lcm_raw)
  mc$na.action <- quote(stats::na.pass)
  mc$drop.unused.levels <- TRUE
  mc$.sfalcm_rowid <- seq_len(nrow(raw))
  mf <- eval(mc, list2env(list(.lcm_raw = raw), parent = caller))
  mf <- mf[!is.na(mf[["(.sfalcm_rowid)"]]), , drop = FALSE]
  w <- stats::model.weights(mf)
  if (!is.null(w) && (!is.numeric(w) || any(!is.finite(w)) || any(w < 0))) {
    stop("Weights must be finite and nonnegative.", call. = FALSE)
  }
  keep <- .sfa_complete(mf)
  mf <- mf[keep, , drop = FALSE]
  if (!nrow(mf)) {
    stop("No complete finite observations remain.", call. = FALSE)
  }
  rows <- as.integer(mf[["(.sfalcm_rowid)"]])
  w <- if (is.null(w)) {
    rep(1, nrow(mf))
  } else {
    as.numeric(w[keep])
  }
  if (!any(w > 0)) {
    stop("At least one retained weight must be positive.", call. = FALSE)
  }
  if (wscale) {
    w <- .sfa_normalize_weights(w)
  } else if (!is.finite(sum(w))) {
    stop("The total weight is not finite.", call. = FALSE)
  }
  raw <- raw[rows, , drop = FALSE]
  rownames(raw) <- rownames(mf)
  y <- stats::model.response(mf, "numeric")
  if (!is.numeric(y) || is.matrix(y)) {
    stop("The common response must be a numeric vector.", call. = FALSE)
  }
  # Build full-rank model matrices ----------
  build <- function(F, names, empty = character()) {
    f <- stats::formula(
      F,
      lhs = if (length(F)[1L] > 0L) {
        1
      } else {
        0
      },
      rhs = seq_along(names),
      collapse = TRUE
    )
    tt <- .sfa_prediction_terms(f, attr(mf, "terms"))
    frame <- stats::model.frame(
      tt,
      data = raw,
      na.action = stats::na.pass,
      drop.unused.levels = TRUE
    )
    mm <- stats::setNames(
      lapply(seq_along(names), function(j) {
        stats::model.matrix(F, frame, rhs = j)
      }),
      names
    )
    for (n in setdiff(names, empty)) {
      if (
        !ncol(mm[[n]]) ||
          qr(mm[[n]][w > 0, , drop = FALSE])$rank < ncol(mm[[n]])
      ) {
        stop(
          "A positive-weight design is empty or rank deficient: ",
          n,
          ".",
          call. = FALSE
        )
      }
    }
    list(matrices = mm, info = .sfa_model_info(F, frame, mm, names(raw)))
  }
  classes <- vector("list", K)
  offset <- 0L
  parnames <- character()
  for (k in seq_len(K)) {
    spec <- specs[[k]]
    nms <- c("Xvar", if (spec$location) "muHvar", "uHvar", "vHvar")
    b <- build(
      classF[[k]],
      nms,
      if (spec$name == "zero") "uHvar" else character()
    )
    mm <- b$matrices
    if (
      scaling[k] &&
        (!identical(colnames(mm$muHvar), colnames(mm$uHvar)) ||
          !isTRUE(all.equal(unname(mm$muHvar), unname(mm$uHvar))) ||
          ncol(mm$uHvar) < 2L)
    ) {
      stop(
        "A scaling class requires identical location/scale designs with a non-intercept driver.",
        call. = FALSE
      )
    }
    localnames <- .sfa_parameter_names(mm, spec, scaling[k])
    index <- offset + seq_along(localnames)
    offset <- offset + length(index)
    classes[[k]] <- list(
      spec = spec,
      formula = classF[[k]],
      modelInfo = b$info,
      matrices = mm,
      scaling = scaling[k],
      index = index,
      localnames = localnames,
      nXvar = ncol(mm$Xvar),
      nuZUvar = ncol(mm$uHvar),
      nvZVvar = ncol(mm$vHvar),
      nmuZUvar = if (spec$location) ncol(mm$muHvar) else NULL
    )
    parnames <- c(parnames, paste0("Cl", k, "_", localnames))
  }
  ZF <- Formula::Formula(thet)
  gate <- build(ZF, "Zvar")
  Z <- gate$matrices$Zvar
  membership <- matrix(
    offset + seq_len(ncol(Z) * (K - 1L)),
    nrow = ncol(Z),
    ncol = K -
      1L
  )
  parnames <- c(
    parnames,
    unlist(
      lapply(seq_len(K - 1L), function(k) {
        paste0("PrCl", k, "_", colnames(Z))
      }),
      use.names = FALSE
    )
  )
  result <- list(
    K = K,
    classes = classes,
    membership = membership,
    Zvar = Z,
    membershipFormula = ZF,
    membershipInfo = gate$info,
    modelData = raw,
    rowIndex = rows,
    Yvar = as.numeric(y),
    wHvar = w,
    S = S,
    logDepVar = logDepVar,
    nParm = length(parnames),
    parnames = parnames,
    formula = joint
  )
  result$extra <- lapply(extra, function(f) {
    F <- Formula::Formula(f)
    b <- build(F, "Qvar")
    list(formula = F, info = b$info, matrix = b$matrices$Qvar)
  })
  if (nested) {
    result$behavior <- lapply(status, function(f) {
      F <- Formula::Formula(f)
      b <- build(F, "Qvar")
      list(formula = F, modelInfo = b$info, Qvar = b$matrices$Qvar)
    })
    result <- .sfa_nlc_map(result)
  } else if (!is.null(structured)) {
    result <- .sfa_structured_map(result, structured)
  }
  if (result$nParm > sum(w > 0)) {
    stop(
      "More fitted coefficients than positive-weight observations.",
      call. = FALSE
    )
  }
  result
}

# Assemble likelihood arguments for one latent class ----------
.sfa_lcm_args <- function(c, spec, weights = as.numeric(spec$wHvar > 0)) {
  a <- c(
    list(
      nXvar = c$nXvar,
      nuZUvar = c$nuZUvar,
      nvZVvar = c$nvZVvar,
      Yvar = spec$Yvar,
      wHvar = weights,
      S = spec$S
    ),
    c$matrices
  )
  if (c$spec$location) {
    a$nmuZUvar <- c$nmuZUvar
  }
  a
}

# Class-specific starting values with OLS fallbacks ----------
.sfa_lcm_initial <- function(spec, separation = 0.15, printInfo = FALSE) {
  p <- numeric(spec$nParm)
  counts <- integer(spec$nParm)
  for (k in seq_len(spec$K)) {
    c <- spec$classes[[k]]
    a <- .sfa_lcm_args(c, spec, spec$wHvar)
    mm <- c$matrices
    at <- spec$wHvar > 0
    ols <- stats::lm.wfit(mm$Xvar, spec$Yvar, spec$wHvar)
    r <- as.numeric(ols$residuals[at])
    variance <- mean((r - mean(r))^2)
    if (!is.finite(variance) || variance <= 0) {
      stop(
        "No usable residual variance for initialization.",
        call. = FALSE
      )
    }
    init <- c(list(olsObj = ols$coefficients, epsiRes = r), a)
    for (n in names(mm)) {
      init[[n]] <- mm[[n]][at, , drop = FALSE]
    }
    init$Yvar <- spec$Yvar[at]
    init$wHvar <- spec$wHvar[at]
    fn <- get(c$spec$start, mode = "function")
    initial <- .sfa_initial_capture(do.call(
      fn,
      init[intersect(names(init), names(formals(fn)))]
    ))
    s <- initial$value
    notes <- unique(c(
      if (c$spec$name != "zero") .sfa_initial_skew_note(r, spec$S),
      initial$notes
    ))
    if (!is.null(initial$error)) {
      notes <- c(notes, initial$error)
    }
    fallback <- is.null(s) ||
      !is.numeric(s) ||
      length(s) != length(c$index) ||
      any(!is.finite(s))
    if (fallback) {
      notes <- unique(c(
        notes,
        "The distribution initializer was unusable; finite OLS fallback starting values were used."
      ))
      s <- numeric(length(c$index))
      s[seq_len(c$nXvar)] <- ols$coefficients
      off <- c$nXvar + (c$nmuZUvar %||% 0L)
      if (c$spec$name == "zero") {
        s[c$nXvar + 1L] <- log(variance)
      } else if (c$scaling) {
        s[c$nXvar + c$nuZUvar] <- 0.2
        s[c$nXvar + c$nuZUvar + 1L] <- log(0.3 * variance)
        off <- c$nXvar + c$nuZUvar + 1L
      } else {
        s[off + 1L] <- log(0.3 * variance)
        off <- off + c$nuZUvar
      }
      if (c$spec$name != "zero") {
        s[off + 1L] <- log(0.7 * variance)
      }
      if (c$spec$name == "gb2") {
        s[seq.int(length(s) - 2L, length(s))] <- log(c(2, 1, 3))
      }
    }
    technology <- if (identical(spec$mixtureKind, "nlc")) (k + 1L) %/% 2L else k
    count <- if (identical(spec$mixtureKind, "nlc")) spec$K / 2L else spec$K
    shift <- separation * (technology - (count + 1) / 2)
    j <- which(colnames(mm$Xvar) == "(Intercept)")
    if (length(j)) {
      s[j] <- s[j] + shift * sqrt(variance)
    }
    if (!c$scaling && c$spec$name != "zero") {
      s[c$nXvar + (c$nmuZUvar %||% 0L) + 1L] <- s[
        c$nXvar + (c$nmuZUvar %||% 0L) + 1L
      ] +
        shift
    }
    if (isTRUE(spec$structured) && !isTRUE(spec$sharing$noise)) {
      noise <- .sfa_lcm_indices(c)$noise
      s[noise[1L]] <- s[noise[1L]] + 2 * shift
    }
    p[c$index] <- p[c$index] + as.numeric(s)
    counts[c$index] <- counts[c$index] + 1L
    spec$classes[[k]]$initializationNotes <- notes
    .sfa_initial_report(
      notes,
      printInfo,
      paste0("Class ", k, " initialization")
    )
    spec$classes[[k]]$initialization <- if (fallback) {
      "finite OLS fallback"
    } else {
      "distribution initializer"
    }
    spec$classes[[k]]$initializationDetails <- if (!fallback) {
      initial$moments
    } else {
      list(
        reason = "Initializer failed or returned nonfinite/incompatible values."
      )
    }
  }
  at <- counts > 0L
  p[at] <- p[at] / counts[at]
  names(p) <- spec$parnames
  list(par = p, spec = spec)
}

# Check parameter dimensions, finite values and shape bounds ----------
.sfa_lcm_valid <- function(p, spec) {
  if (!is.numeric(p) || length(p) != spec$nParm || any(!is.finite(p))) {
    return(FALSE)
  }
  for (c in spec$classes) {
    n <- length(c$spec$shape)
    if (n) {
      s <- utils::tail(p[c$index], n)
      if (any(s <= c$shapeBounds[1L]) || any(s >= c$shapeBounds[2L])) {
        return(FALSE)
      }
    }
  }
  TRUE
}

# Compute row-wise log-sum-exp values ----------
.sfa_lcm_lse <- function(a) {
  maximum <- apply(a, 1L, max)
  out <- rep(-Inf, nrow(a))
  at <- is.finite(maximum)
  out[at] <- maximum[at] +
    log(rowSums(exp(a[at, , drop = FALSE] - maximum[at])))
  out
}

# Likelihood evaluation and automatic-differentiation backends =========
# Log likelihoods, class probabilities and observation scores ----------
.sfa_lcm_evaluate <- function(p, spec, gradient = TRUE) {
  if (!.sfa_lcm_valid(p, spec)) {
    return(NULL)
  }
  N <- length(spec$Yvar)
  K <- spec$K
  active <- spec$wHvar > 0
  logf <- matrix(0, N, K)
  scores <- if (gradient) {
    vector("list", K)
  } else {
    NULL
  }
  for (k in seq_len(K)) {
    c <- spec$classes[[k]]
    a <- c$obs_args
    a$gradient <- NULL
    fn <- get(c$obs_name, mode = "function")
    if ("gradient" %in% names(formals(fn))) {
      a$gradient <- gradient
    }
    f <- do.call(fn, c(list(parm = unname(p[c$index])), a))
    if (length(f) != N || any(is.na(f[active])) || any(f[active] == Inf)) {
      return(NULL)
    }
    logf[, k] <- as.numeric(f)
    if (gradient) {
      g <- attr(f, "gradient", exact = TRUE)
      if (!is.matrix(g) || !identical(dim(g), c(N, length(c$index)))) {
        stop(
          "A component did not supply valid observation scores.",
          call. = FALSE
        )
      }
      scores[[k]] <- g
    }
  }
  gate <- .sfa_lcm_gate(p, spec)
  lp <- gate$log_prior[active, , drop = FALSE]
  if (anyNA(lp) || any(lp == Inf) || any(rowSums(is.finite(lp)) == 0L)) {
    return(NULL)
  }
  logprior <- gate$log_prior
  joint <- .sfa_lcm_joint(logf, logprior)
  marginal <- joint$log_mixture
  if (any(!is.finite(marginal[active]))) {
    return(NULL)
  }
  posterior <- joint$posterior
  prior <- exp(logprior)
  ll <- numeric(N)
  ll[active] <- marginal[active] * spec$wHvar[active]
  g <- NULL
  if (gradient) {
    g <- matrix(0, N, spec$nParm, dimnames = list(NULL, spec$parnames))
    for (k in seq_len(K)) {
      s <- scores[[k]]
      s[!active | posterior[, k] == 0, ] <- 0
      ix <- spec$classes[[k]]$index
      g[, ix] <- g[, ix, drop = FALSE] + s * posterior[, k]
    }
    if (identical(spec$mixtureKind, "nlc")) {
      odd <- seq.int(1L, K, 2L)
      tech_post <- posterior[, odd, drop = FALSE] +
        posterior[, odd + 1L, drop = FALSE]
      for (j in seq_len(ncol(spec$membership))) {
        g[, spec$membership[, j]] <- spec$Zvar *
          (tech_post[, j] - gate$technology[, j])
      }
      for (j in seq_along(spec$behavior)) {
        q <- spec$behavior[[j]]
        g[, q$index] <- q$Qvar *
          (posterior[, odd[j]] - tech_post[, j] * gate$branch[, j])
      }
    } else {
      for (k in seq_len(K - 1L)) {
        dlogpi <- .sfa_mixture_gate_direction(
          gate,
          matrix(rep(seq_len(K) == k, each = N), N, K)
        )
        contribution <- posterior * dlogpi
        contribution[posterior == 0] <- 0
        g[, spec$membership[, k]] <- spec$Zvar * rowSums(contribution)
      }
    }
    g[!active, ] <- 0
    g <- g * spec$wHvar
    if (any(!is.finite(g[active, , drop = FALSE]))) {
      return(NULL)
    }
    attr(ll, "gradient") <- g
  }
  colnames(logf) <- colnames(prior) <- colnames(posterior) <- paste0(
    "class",
    seq_len(K)
  )
  list(
    ll = ll,
    log_density = logf,
    prior = prior,
    posterior = posterior,
    gradient = g
  )
}

# Joint TMB likelihood backend and guarded derivative functions ----------
.sfa_lcm_backend <- function(spec, start) {
  offsets <- c(
    0L,
    cumsum(vapply(spec$classes, function(c) length(c$index), integer(1)))
  )
  data <- list(
    model = "sfalcmcrossMixed",
    classes = lapply(spec$classes, `[[`, "nativeData"),
    offsets = as.integer(offsets),
    Zvar = spec$Zvar,
    wHvar = spec$wHvar
  )
  if (isTRUE(spec$structured)) {
    data$model <- "sfaMixtureCross"
    data$offsets <- NULL
    data$parameter_map <- lapply(spec$classes, function(c) {
      as.integer(c$index - 1L)
    })
    data$membership <- spec$membership - 1L
    storage.mode(data$membership) <- "integer"
    data$linkF <- spec$linkF
    data$Qvar <- lapply(spec$behavior %||% list(), `[[`, "Qvar")
    data$behavior <- lapply(spec$behavior %||% list(), function(q) {
      as.integer(q$index - 1L)
    })
  }
  ad <- sfaMakeAD(data, .sfa_bare_para(start))
  obs <- function(p) {
    e <- .sfa_lcm_evaluate(p, spec, TRUE)
    if (is.null(e)) {
      stop(
        "Invalid component likelihood at the returned mixture parameters.",
        call. = FALSE
      )
    }
    e$ll
  }
  obs_value <- function(p) {
    e <- .sfa_lcm_evaluate(p, spec, FALSE)
    if (is.null(e)) {
      stop(
        "Invalid component likelihood at the checked mixture parameters.",
        call. = FALSE
      )
    }
    e$ll
  }
  guarded <- list(
    value_tot = function(p) {
      if (!.sfa_lcm_valid(p, spec)) {
        return(-Inf)
      }
      v <- as.numeric(ad$value_tot(p))
      if (is.finite(v)) v else -Inf
    },
    grad_tot = function(p) {
      if (!.sfa_lcm_valid(p, spec)) {
        return(rep(NA_real_, spec$nParm))
      }
      ad$grad_tot(p)
    },
    hess = function(p) ad$hess(p)
  )
  list(
    ad = guarded,
    obs_fun = obs,
    obs_value = obs_value,
    raw_ad = ad,
    intRule = "mixture",
    intInfo = list(rule = "class-specific")
  )
}

# Evaluate seeded code and restore the caller random-number state ----------
.sfa_lcm_rng <- function(seed, code) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (had) {
    get(".Random.seed", envir = .GlobalEnv)
  } else {
    NULL
  }
  kind <- RNGkind()
  on.exit(
    {
      do.call(RNGkind, as.list(kind))
      if (had) {
        assign(".Random.seed", old, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(seed)
  force(code)
}

# Compute normalized log probabilities from class logits ----------
.sfa_lcm_logsoftmax <- function(a) {
  m <- apply(a, 1L, max)
  z <- a - m
  z - log(rowSums(exp(z)))
}

# Local frontier, location, scale, noise + shape parameter positions ----------
.sfa_lcm_indices <- function(c) {
  cursor <- 0L
  # Allocate consecutive local parameter indices and advance the cursor
  take <- function(n) {
    i <- cursor + seq_len(n)
    cursor <<- cursor + n
    i
  }
  ix <- list(frontier = take(c$nXvar))
  if (c$scaling) {
    ix$scale <- take(c$nuZUvar - 1L)
    ix$tau <- take(1L)
    ix$cu <- take(1L)
  } else {
    if (c$spec$location) {
      ix$location <- take(c$nmuZUvar)
    }
    ix$scale <- take(c$nuZUvar)
  }
  ix$noise <- take(c$nvZVvar)
  if (length(c$spec$shape)) {
    ix$shape <- take(length(c$spec$shape))
  }
  ix
}

# Filter shared integration controls ----------
.sfa_lcm_filter_controls <- function(controls, original, classes, rules) {
  if (
    length(original) == length(classes) &&
      is.null(names(original)) &&
      all(vapply(original, is.list, logical(1)))
  ) {
    return(controls)
  }
  if (!length(original)) {
    return(controls)
  }
  allowed <- lapply(seq_along(classes), function(k) {
    c <- classes[[k]]
    r <- if (c$spec$numeric) {
      .resolve_int_rule(c$spec$name, unname(tolower(rules[k])))
    } else {
      "analytic"
    }
    switch(
      r,
      gl = c("nGL", "order"),
      gh = c("nGH", "gH", "order"),
      gj = c("nGJ", "order"),
      de = c("de", "grid"),
      sl = c("nSim", "simType", "seed", "prime", "burn", "leap"),
      character()
    )
  })
  if (
    is.null(names(original)) ||
      anyNA(names(original)) ||
      any(!nzchar(names(original))) ||
      anyDuplicated(names(original))
  ) {
    stop("Shared controls must have unique names.", call. = FALSE)
  }
  unused <- setdiff(
    names(original),
    unique(unlist(allowed, use.names = FALSE))
  )
  if (length(unused)) {
    stop(
      "Control fields do not apply to any selected class rule: ",
      paste(unused, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  lapply(allowed, function(a) original[intersect(names(original), a)])
}

# Mixture densities and posteriors ----------
# Shift class log densities before adding log priors.
# This preserves unequal priors even when every density has an enormous common
# negative log level.
.sfa_lcm_joint <- function(logf, logprior) {
  maximum <- apply(logf, 1L, max)
  relative <- (logf - maximum) + logprior
  list(
    log_mixture = maximum + .sfa_lcm_lse(relative),
    posterior = exp(.sfa_lcm_logsoftmax(relative))
  )
}

# Post-estimation, prediction data and component views ==========
# Prior class probabilities with respect to membership ----------
.sfa_lcm_membership <- function(object, newData = NULL) {
  g <- .sfa_lcm_prior(object, newData)
  directions <- .sfa_mixture_column_directions(object, newData)
  out <- directions
  for (j in seq_len(dim(out)[3L])) {
    out[,, j] <- g$prior * directions[,, j]
  }
  out
}

# AD to differentiate class log density with respect to the response ----------
.sfa_lcm_response_score <- function(object, k, child) {
  c <- object$classes[[k]]
  if (c$spec$name == "zero") {
    M <- child$.sfacross_cache
    ix <- .sfa_lcm_indices(c)
    epsilon <- M$Yvar - drop(M$Xvar %*% child$mlParam[ix$frontier])
    return(-epsilon * exp(-drop(M$vHvar %*% child$mlParam[ix$noise])))
  }
  data <- c$nativeRule
  for (n in names(child$.sfacross_cache)) {
    data[[n]] <- child$.sfacross_cache[[n]]
  }
  data$wHvar <- rep(1, child$Nobs)
  data$N <- child$Nobs
  obj <- TMB::MakeADFun(
    data = list(
      model = "sfalcmcrossResponseDerivative",
      classes = list(data),
      parmML = child$mlParam
    ),
    parameters = list(Yvar = as.numeric(child$.sfacross_cache$Yvar)),
    DLL = "sfaTMB",
    silent = TRUE
  )
  on.exit(TMB::FreeADFun(obj), add = TRUE)
  as.numeric(obj$gr(as.numeric(child$.sfacross_cache$Yvar)))
}

# Sum derivative contributions with matching variable names ----------
.sfa_lcm_add <- function(parts, N) {
  .sum_by_variable(parts) %||% matrix(numeric(), N, 0L)
}

# Class likelihood derivatives with respect to design variables ----------
.sfa_lcm_density_drivers <- function(object, k, child, score, type) {
  c <- object$classes[[k]]
  ix <- .sfa_lcm_indices(c)
  p <- child$mlParam
  M <- child$.sfacross_cache
  N <- child$Nobs
  # Form a covariate derivative block while excluding the intercept
  block <- function(coef, mult, M) {
    .marg_block(coef[-1L], mult, colnames(M)[-1L])
  }
  if (type == "frontier") {
    dy <- .sfa_lcm_response_score(object, k, child)
    j <- which(colnames(M$Xvar) != "(Intercept)")
    return(
      .marg_block(p[ix$frontier][j], -dy, colnames(M$Xvar)[j]) %||%
        matrix(numeric(), N, 0L)
    )
  }
  parts <- list(block(p[ix$noise], score[, ix$noise[1L]], M$vHvar))
  if (c$spec$name == "zero") {
    return(.sfa_lcm_add(parts, N))
  }
  if (c$scaling) {
    du <- p[ix$tau] * score[, ix$tau] + 2 * score[, ix$cu]
    parts <- c(
      parts,
      list(.marg_block(p[ix$scale], du, colnames(M$uHvar)[-1L]))
    )
  } else {
    parts <- c(
      parts,
      list(block(p[ix$scale], score[, ix$scale[1L]], M$uHvar))
    )
    if (c$spec$location) {
      parts <- c(
        parts,
        list(block(p[ix$location], score[, ix$location[1L]], M$muHvar))
      )
    }
  }
  .sfa_lcm_add(parts, N)
}

# Class-specific inefficiency marginal effects ----------
.sfa_lcm_class_effect <- function(c, child, type) {
  blocks <- switch(
    type,
    unconditional = c("uHvar", if (c$spec$location) "muHvar"),
    conditional = c("uHvar", "vHvar", if (c$spec$location) "muHvar"),
    frontier = "Xvar"
  )
  drivers <- unique(unlist(
    lapply(child$.sfacross_cache[blocks], function(M) {
      setdiff(colnames(M), "(Intercept)")
    }),
    use.names = FALSE
  ))
  if (!length(drivers)) {
    return(data.frame(row.names = rownames(child$dataTable)))
  }
  if (type == "unconditional") {
    return(data.frame(
      get(c$spec$mean, mode = "function")(child),
      get(c$spec$variance, mode = "function")(child),
      check.names = FALSE
    ))
  }
  get(c$spec[[type]], mode = "function")(child)
}

# Compute class-specific or combined marginal effects ----------
.sfa_lcm_marginal <- function(object, newData, type, combine, total, details) {
  type <- .sfa_choice(
    type,
    c("unconditional", "conditional", "frontier", "membership"),
    "type"
  )
  combine <- .sfa_choice(combine, c("none", "prior", "posterior"), "combine")
  .sfa_logical(total, "total")
  .sfa_logical(details, "details")
  if (type == "membership") {
    return(.sfa_lcm_membership(object, newData))
  }
  if (
    (type == "unconditional" && combine == "posterior") ||
      (type != "unconditional" &&
        combine == "prior")
  ) {
    stop(
      "Use prior weights for unconditional moments and posterior weights for conditional means.",
      call. = FALSE
    )
  }
  K <- object$nClasses
  if (type == "unconditional") {
    d <- .sfa_lcm_data(object, newData, TRUE)
    gate <- .sfa_lcm_prior(object, newData)
    children <- lapply(seq_len(K), function(k) {
      c <- object$classes[[k]]
      .sfa_lcm_class_object(
        object,
        k,
        d$data,
        wanted = c(if (c$spec$location) "muHvar", "uHvar"),
        response = FALSE
      )
    })
    post <- list(
      data = d$data,
      active = d$active,
      children = children,
      prior = gate$prior,
      Zvar = gate$Zvar
    )
  } else {
    post <- .sfa_lcm_post(
      object,
      newData,
      score = combine != "none" && total
    )
  }
  N <- nrow(post$data)
  rn <- rownames(post$data)
  by <- lapply(seq_len(K), function(k) {
    v <- .sfa_lcm_class_effect(
      object$classes[[k]],
      post$children[[k]],
      type
    )
    v <- as.data.frame(v)
    v[!post$active, ] <- NA_real_
    rownames(v) <- rn
    v
  })
  names(by) <- paste0("class", seq_len(K))
  flat <- data.frame(row.names = rn)
  for (k in seq_len(K)) {
    v <- by[[k]]
    if (ncol(v)) {
      names(v) <- paste0(names(v), "_c", k)
    }
    flat <- data.frame(flat, v, check.names = FALSE)
  }
  if (combine == "none") {
    return(if (details) list(by_class = by, combined = NULL) else flat)
  }
  # Select effect columns by prefix and remove the prefix from their names
  select <- function(v, prefix) {
    i <- startsWith(names(v), prefix)
    M <- as.matrix(v[, i, drop = FALSE])
    colnames(M) <- substring(colnames(M), nchar(prefix) + 1L)
    M
  }
  prefix <- switch(
    type,
    unconditional = "Eu_",
    conditional = "cEu_",
    frontier = "Pu_"
  )
  direct <- lapply(by, select, prefix)
  gate_directions <- .sfa_mixture_column_directions(object, newData)
  gate_names <- dimnames(gate_directions)[[3L]]
  if (type == "unconditional") {
    moment <- lapply(seq_len(K), function(k) {
      c <- object$classes[[k]]
      ch <- post$children[[k]]
      .sfa_report_moments(
        list(
          par = ch$mlParam,
          index = .sfa_lcm_indices(c),
          matrices = ch$.sfacross_cache,
          spec = c$spec
        ),
        FALSE
      )
    })
    means <- do.call(cbind, lapply(moment, `[[`, "Eu"))
    vars <- do.call(cbind, lapply(moment, `[[`, "Varu"))
    dvar <- lapply(by, select, "Vu_")
    q <- post$prior
    cols <- unique(c(
      unlist(lapply(direct, colnames), use.names = FALSE),
      unlist(lapply(dvar, colnames), use.names = FALSE),
      gate_names
    ))
    E <- rowSums(q * means)
    V <- rowSums(q * (vars + means^2)) - E^2
    DE <- DV <- matrix(0, N, length(cols), dimnames = list(rn, cols))
    dpi <- .sfa_lcm_membership(object, newData)
    for (k in seq_len(K)) {
      m <- direct[[k]]
      if (ncol(m)) {
        DE[, colnames(m)] <- DE[, colnames(m), drop = FALSE] +
          m * q[, k]
      }
      v <- dvar[[k]]
      if (ncol(v)) {
        DV[, colnames(v)] <- DV[, colnames(v), drop = FALSE] +
          v * q[, k]
      }
      if (ncol(m)) {
        DV[, colnames(m)] <- DV[, colnames(m), drop = FALSE] +
          m * (2 * q[, k] * (means[, k] - E))
      }
      if (total) {
        for (j in gate_names) {
          g <- dpi[, k, j]
          DE[, j] <- DE[, j] + g * means[, k]
          DV[, j] <- DV[, j] +
            g * (vars[, k] + means[, k]^2 - 2 * E * means[, k])
        }
      }
    }
    combined <- data.frame(DE, DV, check.names = FALSE)
    if (length(cols)) {
      names(combined) <- c(paste0("Eu_", cols), paste0("Vu_", cols))
    }
  } else {
    eff <- lapply(seq_len(K), function(k) {
      get(object$classes[[k]]$spec$eff, mode = "function")(
        post$children[[k]],
        0.95
      )
    })
    means <- do.call(cbind, lapply(eff, .sfa_lcm_field, "u"))
    q <- post$posterior
    E <- rowSums(q * means)
    likelihood <- if (total) {
      lapply(seq_len(K), function(k) {
        .sfa_lcm_density_drivers(
          object,
          k,
          post$children[[k]],
          post$scores[[k]],
          type
        )
      })
    } else {
      rep(list(matrix(numeric(), N, 0L)), K)
    }
    cols <- unique(c(
      unlist(lapply(direct, colnames), use.names = FALSE),
      unlist(lapply(likelihood, colnames), use.names = FALSE),
      if (type == "conditional") gate_names
    ))
    DE <- matrix(0, N, length(cols), dimnames = list(rn, cols))
    for (k in seq_len(K)) {
      m <- direct[[k]]
      if (ncol(m)) {
        DE[, colnames(m)] <- DE[, colnames(m), drop = FALSE] +
          m * q[, k]
      }
      if (total) {
        L <- likelihood[[k]]
        if (ncol(L)) {
          DE[, colnames(L)] <- DE[, colnames(L), drop = FALSE] +
            L *
              (q[, k] *
                (means[,
                  k
                ] -
                  E))
        }
        if (type == "conditional") {
          for (j in gate_names) {
            a <- gate_directions[, k, j]
            DE[, j] <- DE[, j] + q[, k] * (means[, k] - E) * a
          }
        }
      }
    }
    combined <- as.data.frame(DE, check.names = FALSE)
    if (length(cols)) names(combined) <- paste0(prefix, cols)
  }
  combined[!post$active, ] <- NA_real_
  rownames(combined) <- rn
  if (!total && ncol(combined)) {
    names(combined) <- paste0("direct_", names(combined))
  }
  attr(combined, "class_weights") <- combine
  attr(combined, "total_derivative") <- total
  if (details) {
    list(
      by_class = by,
      combined = combined,
      prior = post$prior,
      posterior = post$posterior,
      note = if (!total) {
        paste0(
          "Weights are held fixed; ",
          "these are direct effects, not total mixture derivatives."
        )
      } else {
        NULL
      }
    )
  } else {
    combined
  }
}

# Class diagnostics (sizes, separation, noise variances) ----------
.sfa_lcm_diagnostics <- function(object) {
  active <- object$dataTable$weights > 0
  q <- object$posterior[active, , drop = FALSE]
  K <- object$nClasses
  MAP <- max.col(q, ties.method = "first")
  mass <- colSums(q)
  counts <- tabulate(MAP, nbins = K)
  entropy <- -sum(ifelse(q > 0, q * log(pmax(q, .Machine$double.xmin)), 0))
  class <- data.frame(
    class = seq_len(K),
    distribution = object$udist,
    parameters = vapply(
      object$classes,
      function(c) length(c$index),
      integer(1)
    ),
    soft_count = mass,
    MAP_count = counts,
    mean_prior = colMeans(object$prior[active, , drop = FALSE]),
    weighted_mass = colSums(
      q *
        object$dataTable$weights[active]
    )
  )
  multiplicity <- tabulate(
    unlist(lapply(object$classes, `[[`, "index")),
    nbins = object$nParm
  )
  class$exclusive_parameters <- vapply(
    object$classes,
    function(c) sum(multiplicity[c$index] == 1L),
    integer(1)
  )
  class$shared_parameters <- class$parameters - class$exclusive_parameters
  notes <- character()
  information <- tryCatch(
    eigen(
      -(object$hessianAD + t(object$hessianAD)) / 2,
      symmetric = TRUE,
      only.values = TRUE
    )$values,
    # Return missing information eigenvalues when curvature diagnostics fail
    error = function(e) NA_real_
  )
  information_valid <- all(is.finite(information)) &&
    min(information) > 1e-08 * max(abs(information))
  if (!information_valid) {
    notes <- c(
      notes,
      "Observed information is nonpositive or numerically ill conditioned; inspect covariance and identification before interpreting Wald inference."
    )
  }
  response_variance <- stats::var(object$dataTable$mlResiduals_c1[active])
  min_noise <- vapply(
    seq_len(K),
    function(k) {
      c <- object$classes[[k]]
      ix <- .sfa_lcm_indices(c)
      p <- object$mlParam[c$index]
      min(exp(drop(
        c$matrices$vHvar[active, , drop = FALSE] %*% p[ix$noise]
      )))
    },
    numeric(1)
  )
  class$minimum_noise_variance <- min_noise
  if (any(min_noise < max(response_variance, .Machine$double.eps) * 1e-10)) {
    notes <- c(
      notes,
      "Some noise variances are extremely small relative to residual variation; inspect variance collapse."
    )
  }
  diagnostic_count <- if (!is.null(object$mixtureKind)) {
    pmax(1L, class$exclusive_parameters)
  } else {
    class$parameters
  }
  if (any(mass <= diagnostic_count)) {
    notes <- c(
      notes,
      "Some effective class counts are small relative to their free component parameters; inspect weak or empty classes."
    )
  }
  f <- object$log_density[active, , drop = FALSE]
  duplicate <- FALSE
  for (k in seq_len(K - 1L)) {
    for (j in (k + 1L):K) {
      if (
        isTRUE(all.equal(
          f[, k],
          f[, j],
          tolerance = 1e-07,
          check.attributes = FALSE
        ))
      ) {
        duplicate <- TRUE
      }
    }
  }
  if (duplicate) {
    notes <- c(
      notes,
      "Some component density profiles are numerically indistinguishable; class identification is weak."
    )
  }
  if (any(!is.finite(object$invHessian)) || any(diag(object$invHessian) < 0)) {
    notes <- c(
      notes,
      "The fitted covariance is nonfinite or has negative diagonal entries; Wald inference is unreliable."
    )
  }
  list(
    classes = class,
    entropy = entropy,
    mean_max_posterior = mean(apply(q, 1L, max)),
    information_valid = information_valid,
    notes = notes
  )
}

# Rebuild prediction designs using fitted terms ----------
.sfa_lcm_design <- function(F, info, data, wanted, response = FALSE) {
  if (!is.data.frame(data) || !nrow(data)) {
    stop("'newData' must be a nonempty data frame.", call. = FALSE)
  }
  form <- stats::formula(
    F,
    lhs = if (response) {
      1
    } else {
      0
    },
    rhs = unname(info$rhs[wanted]),
    collapse = TRUE
  )
  tt <- .sfa_prediction_terms(form, info$terms)
  missing <- setdiff(.sfa_required(tt, info$rawnames), names(data))
  if (length(missing)) {
    stop(
      "Missing prediction variables: ",
      paste(missing, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  variables <- vapply(as.list(attr(tt, "variables"))[-1L], .sfa_terms_key, "")
  mf <- stats::model.frame(
    tt,
    data = data,
    na.action = stats::na.pass,
    xlev = info$xlevels[intersect(names(info$xlevels), variables)]
  )
  if (!all(.sfa_complete(mf))) {
    stop(
      "Prediction equations contain missing or nonfinite values.",
      call. = FALSE
    )
  }
  mm <- stats::setNames(
    lapply(wanted, function(n) {
      M <- stats::model.matrix(
        F,
        mf,
        rhs = info$rhs[[n]],
        contrasts.arg = info$contrasts[[n]]
      )
      if (!identical(colnames(M), info$columns[[n]])) {
        stop(
          "Prediction columns do not match the fitted class design.",
          call. = FALSE
        )
      }
      M
    }),
    wanted
  )
  if (response) {
    mm$Yvar <- as.numeric(stats::model.response(mf, "numeric"))
  }
  mm
}

# Prepare prediction data ----------
.sfa_lcm_data <- function(object, newData = NULL, safe = FALSE) {
  data <- if (is.null(newData)) {
    object$modelData
  } else {
    newData
  }
  if (!is.data.frame(data) || !nrow(data)) {
    stop("'newData' must be a nonempty data frame.", call. = FALSE)
  }
  active <- if (is.null(newData)) {
    object$dataTable$weights > 0
  } else {
    rep(TRUE, nrow(data))
  }
  if (safe && any(!active)) {
    rn <- rownames(data)
    data[!active, ] <- data[
      rep(which(active)[1L], sum(!active)),
      ,
      drop = FALSE
    ]
    rownames(data) <- rn
  }
  list(data = data, active = active)
}

# Prior class probabilities and the corresponding membership design ----------
.sfa_lcm_prior <- function(object, newData = NULL) {
  if (identical(object$mixtureKind, "nlc")) {
    return(.sfa_nlc_prior(object, newData))
  }
  data <- if (is.null(newData)) object$modelData else newData
  Z <- .sfa_lcm_design(
    object$membershipFormula,
    object$membershipInfo,
    data,
    "Zvar"
  )$Zvar
  theta <- matrix(
    object$mlParam[as.vector(object$membership)],
    ncol = object$nClasses -
      1L
  )
  eta <- cbind(Z %*% theta, 0)
  gate <- .sfa_mixture_gate(eta, object$linkF %||% "logit")
  logpi <- gate$log_prior
  if (anyNA(logpi) || any(logpi == Inf)) {
    stop("Membership logits are numerically nonfinite.", call. = FALSE)
  }
  pi <- exp(logpi)
  dimnames(pi) <- list(
    rownames(data),
    paste0("class", seq_len(object$nClasses))
  )
  list(prior = pi, log_prior = logpi, Zvar = Z, gate = gate)
}

# Single-class frontier object for post-estimation ----------
.sfa_lcm_class_object <- function(
  object,
  k,
  data = NULL,
  wanted = NULL,
  response = TRUE
) {
  c <- object$classes[[k]]
  if (is.null(data)) {
    data <- object$modelData
  }
  if (is.null(wanted)) {
    wanted <- c("Xvar", if (c$spec$location) "muHvar", "uHvar", "vHvar")
  }
  mm <- .sfa_lcm_design(c$formula, c$modelInfo, data, wanted, response)
  p <- stats::setNames(as.numeric(object$mlParam[c$index]), c$localnames)
  tab <- data
  tab$weights <- 1
  out <- list(
    call = object$call,
    formula = c$formula,
    modelInfo = c$modelInfo,
    modelData = data,
    dataTable = tab,
    Nobs = nrow(data),
    nParm = length(p),
    nXvar = c$nXvar,
    nuZUvar = c$nuZUvar,
    nvZVvar = c$nvZVvar,
    nmuZUvar = c$nmuZUvar,
    udist = c$spec$name,
    scaling = c$scaling,
    S = object$S,
    logDepVar = object$logDepVar,
    mlParam = p,
    startVal = p,
    intRuleUsed = c$intRuleUsed,
    intInfo = c$intInfo,
    invHessian = object$invHessian[c$index, c$index, drop = FALSE],
    .sfacross_cache = mm
  )
  class(out) <- "sfacross"
  out
}

# Class log density and optional scores on prepared prediction data ----------
.sfa_lcm_class_likelihood <- function(object, k, child, gradient = FALSE) {
  c <- object$classes[[k]]
  args <- c$obs_args
  mm <- child$.sfacross_cache
  for (n in intersect(names(mm), names(args))) {
    args[[n]] <- mm[[n]]
  }
  args$wHvar <- rep(1, child$Nobs)
  args$gradient <- NULL
  f <- get(c$obs_name, mode = "function")
  if ("gradient" %in% names(formals(f))) {
    args$gradient <- gradient
  }
  do.call(f, c(list(parm = child$mlParam), args))
}

# Assemble class information data (e.g., predictions) ----------
.sfa_lcm_post <- function(object, newData = NULL, score = FALSE) {
  d <- .sfa_lcm_data(object, newData, TRUE)
  data <- d$data
  gate <- .sfa_lcm_prior(
    object,
    if (is.null(newData)) {
      NULL
    } else {
      data
    }
  )
  children <- lapply(seq_len(object$nClasses), function(k) {
    .sfa_lcm_class_object(object, k, data)
  })
  ll <- lapply(seq_len(object$nClasses), function(k) {
    .sfa_lcm_class_likelihood(object, k, children[[k]], score)
  })
  logf <- do.call(cbind, lapply(ll, as.numeric))
  joint <- .sfa_lcm_joint(logf, gate$log_prior)
  norm <- joint$log_mixture
  posterior <- joint$posterior
  if (any(!is.finite(norm[d$active]))) {
    stop(
      "No finite mixture density is available for some requested observations.",
      call. = FALSE
    )
  }
  posterior[!d$active, ] <- NA_real_
  norm[!d$active] <- NA_real_
  dimnames(posterior) <- dimnames(logf) <- dimnames(gate$prior)
  list(
    children = children,
    prior = gate$prior,
    posterior = posterior,
    log_density = logf,
    log_mixture = norm,
    active = d$active,
    data = data,
    Zvar = gate$Zvar,
    scores = if (score) lapply(ll, attr, "gradient", exact = TRUE) else NULL
  )
}

# Efficiency field using current or historical column names ----------
.sfa_lcm_field <- function(frame, name) {
  map <- c(
    u = "u1",
    m = "m1",
    teBC = "teBC1",
    teBC_reciprocal = "teBC1_reciprocal",
    teMO = "teMO1"
  )
  if (name %in% names(frame)) {
    return(frame[[name]])
  }
  alt <- unname(map[name])
  if (length(alt) && !is.na(alt) && alt %in% names(frame)) {
    return(frame[[alt]])
  }
  NULL
}

# Class (in)efficiency estimates using posterior weights ----------
.sfa_lcm_efficiencies <- function(
  object,
  level = 0.95,
  newData = NULL,
  details = FALSE
) {
  level <- .sfa_level(level)
  .sfa_logical(details, "details")
  post <- .sfa_lcm_post(object, newData)
  by <- lapply(seq_len(object$nClasses), function(k) {
    c <- object$classes[[k]]
    v <- get(c$spec$eff, mode = "function")(post$children[[k]], level)
    v <- as.data.frame(v)
    if (nrow(v) != nrow(post$data)) {
      stop("Component efficiency row counts disagree.", call. = FALSE)
    }
    v[!post$active, ] <- NA_real_
    rownames(v) <- rownames(post$data)
    v
  })
  names(by) <- paste0("class", seq_along(by))
  q <- post$posterior
  at <- post$active
  MAP <- rep(NA_integer_, nrow(q))
  MAP[at] <- max.col(q[at, , drop = FALSE], ties.method = "first")
  # Average an available class efficiency field using posterior probabilities
  mix <- function(field) {
    v <- lapply(by, .sfa_lcm_field, field)
    if (any(vapply(v, is.null, logical(1)))) {
      return(NULL)
    }
    M <- do.call(cbind, v)
    rowSums(q * M)
  }
  # Select an available efficiency field from each observation MAP class
  take <- function(field) {
    v <- lapply(by, .sfa_lcm_field, field)
    if (any(vapply(v, is.null, logical(1)))) {
      return(NULL)
    }
    M <- do.call(cbind, v)
    out <- rep(NA_real_, nrow(M))
    out[at] <- M[cbind(which(at), MAP[at])]
    out
  }
  combined <- data.frame(
    u = mix("u"),
    class_MAP = MAP,
    row.names = rownames(post$data)
  )
  if (length(object$zeroClass)) {
    combined$prob_zero <- rowSums(q[, object$zeroClass, drop = FALSE])
  }
  if (isTRUE(object$logDepVar)) {
    combined$teJLMS <- exp(-combined$u)
    for (n in c("teBC", "teBC_reciprocal")) {
      v <- mix(n)
      if (!is.null(v)) {
        combined[[n]] <- v
      }
    }
  }
  for (n in c("u", "m", "teBC", "teBC_reciprocal", "teMO")) {
    v <- take(n)
    if (!is.null(v)) {
      combined[[paste0(n, "_MAP")]] <- v
    }
  }
  flat <- combined
  for (k in seq_along(by)) {
    v <- by[[k]]
    names(v) <- paste0(names(v), "_c", k)
    flat <- data.frame(flat, v, check.names = FALSE)
  }
  for (k in seq_len(object$nClasses)) {
    flat[[paste0("prior_c", k)]] <- post$prior[, k]
    flat[[paste0("posterior_c", k)]] <- q[, k]
  }
  if (details) {
    return(list(
      by_class = by,
      combined = combined,
      prior = post$prior,
      posterior = q,
      class_MAP = MAP
    ))
  }
  flat
}


# Map class designs and local parameter roles ----------
.sfa_lcm_report_views <- function(object) {
  at <- .sfa_report_rows(object)
  views <- lapply(seq_along(object$classes), function(k) {
    c <- object$classes[[k]]
    local <- .sfa_lcm_indices(c)
    ix <- lapply(local, function(i) c$index[i])
    mm <- lapply(c$matrices, function(M) M[at, , drop = FALSE])
    list(
      spec = c$spec,
      matrices = mm,
      index = ix,
      par = object$mlParam,
      rows = at,
      class = k,
      scaling = c$scaling
    )
  })
  attr(views, "remaining") <- as.vector(object$membership)
  views
}

# Recover legacy sandwich bread ----------
.sfa_lcm_legacy_bread <- function(x, ...) {
  if (!identical(x$hessianType, "Analytic Hessian")) {
    stop(
      "This legacy latent-class fit has no recorded observed-Hessian covariance. ",
      "Refit with sfalcmcross() to use the mixed-distribution AD engine ",
      "before computing sandwich covariance estimates.",
      call. = FALSE
    )
  }
  # A BHHH/OPG covariance cannot replace inverse observed information here.
  # Older fits discarded the optimizer object, so missing curvature cannot be
  # reconstructed reliably from the saved fit using the current engine.
  p <- x$mlParam
  V <- x$invHessian
  n <- x$Nobs
  if (
    !is.numeric(p) ||
      !length(p) ||
      any(!is.finite(p)) ||
      !is.matrix(V) ||
      !is.numeric(V) ||
      !identical(dim(V), c(length(p), length(p))) ||
      any(!is.finite(V)) ||
      !isTRUE(all.equal(V, t(V), tolerance = 1e-08, check.attributes = FALSE))
  ) {
    stop(
      "The stored legacy observed-Hessian covariance is missing or invalid. ",
      "Refit with sfalcmcross() before computing sandwich covariance estimates.",
      call. = FALSE
    )
  }
  if (
    !is.numeric(n) ||
      length(n) != 1L ||
      !is.finite(n) ||
      n <= 0 ||
      n != floor(n)
  ) {
    stop(
      paste0(
        "The legacy fit has an invalid observation count; ",
        "refit with sfalcmcross()."
      ),
      call. = FALSE
    )
  }
  labels <- names(p)
  if (
    !is.null(labels) &&
      !anyDuplicated(labels) &&
      !is.null(rownames(V)) &&
      !is.null(colnames(V))
  ) {
    if (!setequal(labels, rownames(V)) || !setequal(labels, colnames(V))) {
      stop(
        paste0(
          "The legacy covariance names do not match its coefficients; ",
          "refit with sfalcmcross()."
        ),
        call. = FALSE
      )
    }
    V <- V[labels, labels, drop = FALSE]
  }
  if (!is.null(labels)) {
    dimnames(V) <- list(labels, labels)
  }
  # Preserve the historical legacy normalization;
  # no likelihood is evaluated.
  V * n
}

# Require the current class-specific model metadata ----------
.sfa_mixture_require_current <- function(object) {
  if (inherits(object, c("sfanlccross", "summary.sfanlccross"))) {
    .sfa_nlc_require(object)
  }
  if (!is.null(object$mixtureKind)) {
    .sfa_structured_object(object)
  }

  if (identical(object$mixtureKind, "nlc")) {
    .sfa_nlc_require(object)
  }
  if (!identical(object$lcmVersion, 2L)) {
    stop(
      paste0(
        "This saved mixture fit lacks the required component specifications. ",
        "Refit it with its original fitting function before requesting predictions, efficiencies or effects. ",
        "Stored coefficients and covariance remain available."
      ),
      call. = FALSE
    )
  }
  invisible(object)
}

# Exact-zero components and structured parameter maps ==========
# ZISF family ----------
.sfa_zero_family <- function() {
  list(
    name = "zero",
    start = ".sfa_zero_start",
    like = ".sfa_zero_like",
    eff = ".sfa_zero_eff",
    mean = ".sfa_zero_mean",
    variance = ".sfa_zero_variance",
    conditional = ".sfa_zero_conditional",
    frontier = ".sfa_zero_frontier",
    location = FALSE,
    numeric = FALSE,
    shape = character(),
    model = "sfacrossNormal"
  )
}

.sfa_zero_start <- function(olsObj, epsiRes, nvZVvar, ...) {
  c(as.numeric(olsObj), log(mean(epsiRes^2)), rep(0, nvZVvar - 1L))
}

.sfa_zero_like <- function(
  parm,
  nXvar,
  nvZVvar,
  Xvar,
  vHvar,
  Yvar,
  wHvar,
  gradient = TRUE,
  ...
) {
  e <- Yvar - drop(Xvar %*% parm[seq_len(nXvar)])
  Wv <- drop(vHvar %*% parm[nXvar + seq_len(nvZVvar)])
  active <- wHvar > 0
  ll <- numeric(length(e))
  g <- matrix(0, length(e), length(parm))
  a <- e[active] * exp(-Wv[active] / 2)
  ll[active] <- wHvar[active] * (-Wv[active] / 2 + dnorm(a, log = TRUE))
  if (gradient) {
    g[active, ] <- cbind(
      Xvar[active, , drop = FALSE] * (e[active] * exp(-Wv[active])),
      vHvar[active, , drop = FALSE] * (.5 * (a^2 - 1))
    ) *
      wHvar[active]
    attr(ll, "gradient") <- g
  }
  ll
}

.sfa_zero_eff <- function(object, level = .95) {
  n <- object$Nobs
  out <- data.frame(u = rep(0, n), m = 0, uLB = 0, uUB = 0)
  if (isTRUE(object$logDepVar)) {
    for (nm in c("teJLMS", "teMO", "teBC", "teBC_reciprocal", "teLB", "teUB")) {
      out[[nm]] <- 1
    }
  }
  if (!isTRUE(object$logDepVar)) {
    out$teU <- out$teMO <- rep(1, n)
  }
  out
}

.sfa_zero_columns <- function(object, blocks, prefixes) {
  M <- object$.sfacross_cache
  variables <- unique(unlist(lapply(
    M[intersect(blocks, names(M))],
    function(x) setdiff(colnames(x), "(Intercept)")
  )))
  out <- data.frame(row.names = rownames(object$dataTable))
  for (prefix in prefixes) {
    for (v in variables) {
      out[[paste0(prefix, v)]] <- rep(0, object$Nobs)
    }
  }
  out
}

.sfa_zero_mean <- function(object) .sfa_zero_columns(object, "uHvar", "Eu_")

.sfa_zero_variance <- function(object) .sfa_zero_columns(object, "uHvar", "Vu_")

.sfa_zero_conditional <- function(object) {
  .sfa_zero_columns(object, c("uHvar", "vHvar"), "cEu_")
}

.sfa_zero_frontier <- function(object) .sfa_zero_columns(object, "Xvar", "Pu_")

# Membership is logit for arbitrary K, or one of four binary links.
# Derivatives are of log probabilities, so posterior score calculations stay on
# log scales.
.sfa_mixture_gate <- function(eta, link = "logit") {
  eta <- as.matrix(eta)
  if (ncol(eta) < 2L || any(!is.finite(eta))) {
    stop("Invalid membership linear predictors.", call. = FALSE)
  }
  if (link == "logit") {
    lp <- .sfa_lcm_logsoftmax(eta)
    return(list(log_prior = lp, prior = exp(lp), link = link))
  }
  if (ncol(eta) != 2L) {
    stop("Non-logit membership links require two classes.", call. = FALSE)
  }
  x <- eta[, 1L] - eta[, 2L]
  if (link == "probit") {
    lp <- cbind(
      pnorm(x, log.p = TRUE),
      pnorm(x, lower.tail = FALSE, log.p = TRUE)
    )
    # Reuse the scaled normal-tail helper;
    # subtracting two log CDF/density values of order x^2 would lose the Mills
    # ratio in an extreme tail.
    d <- cbind(.mills(x), -.mills(-x))
  } else if (link == "cauchit") {
    lp <- cbind(
      pcauchy(x, log.p = TRUE),
      pcauchy(x, lower.tail = FALSE, log.p = TRUE)
    )
    ld <- dcauchy(x, log = TRUE)
    d <- cbind(exp(ld - lp[, 1L]), -exp(ld - lp[, 2L]))
  } else if (link == "cloglog") {
    limit <- log(.Machine$double.xmax)
    ex <- exp(pmin(x, limit))
    first <- x
    at <- x >= -35
    first[at] <- log(-expm1(-ex[at]))
    second <- -ex
    second[x > limit] <- -Inf
    lp <- cbind(first, second)
    d <- cbind(exp(x - ex - first), -ex)
    d[x < -35, 1L] <- 1
    d[x > limit, ] <- 0
  } else {
    stop("Unknown membership link.", call. = FALSE)
  }
  list(log_prior = lp, prior = exp(lp), link = link, dlog = d)
}

.sfa_mixture_gate_direction <- function(gate, deta) {
  if (gate$link == "logit") {
    return(deta - rowSums(gate$prior * deta))
  }
  gate$dlog * (deta[, 1L] - deta[, 2L])
}

# Map local component coefficients to a unique global coefficient vector.
# A shared coefficient is represented once in the optimizer and native tape.
.sfa_structured_map <- function(spec, configuration) {
  kind <- configuration$kind
  shared_frontier <- kind != "gzisf"
  shared_noise <- kind == "misf" ||
    (kind == "zisf" && configuration$common == "common")
  shared_u <- kind == "cnsf" && configuration$common == "common"
  if (
    shared_u &&
      (length(unique(vapply(spec$classes, function(c) c$spec$name, ""))) !=
        1L ||
        length(unique(vapply(spec$classes, `[[`, logical(1), "scaling"))) != 1L)
  ) {
    stop(
      "A common inefficiency law requires the same family and scaling specification in every class.",
      call. = FALSE
    )
  }
  same_design <- function(block) {
    first <- spec$classes[[1L]]
    for (c in spec$classes[-1L]) {
      A <- first$matrices[[block]]
      B <- c$matrices[[block]]
      a <- paste(
        deparse(stats::formula(
          first$formula,
          lhs = 0,
          rhs = first$modelInfo$rhs[[block]]
        )),
        collapse = ""
      )
      b <- paste(
        deparse(stats::formula(
          c$formula,
          lhs = 0,
          rhs = c$modelInfo$rhs[[block]]
        )),
        collapse = ""
      )
      if (
        !identical(a, b) || !isTRUE(all.equal(A, B, check.attributes = TRUE))
      ) {
        stop(
          "Shared coefficients require identical equations and designs for ",
          block,
          ".",
          call. = FALSE
        )
      }
    }
  }
  if (shared_frontier) {
    same_design("Xvar")
  }
  if (shared_noise) {
    same_design("vHvar")
  }
  if (shared_u) {
    same_design("uHvar")
    if (spec$classes[[1L]]$spec$location) same_design("muHvar")
  }
  labels <- character()
  ids <- new.env(parent = emptyenv())
  for (k in seq_len(spec$K)) {
    c <- spec$classes[[k]]
    ix <- .sfa_lcm_indices(c)
    groups <- rep(paste0("Cl", k), length(c$index))
    if (shared_frontier) {
      groups[ix$frontier] <- "Shared_frontier"
    }
    if (shared_noise) {
      groups[ix$noise] <- "Shared_noise"
    }
    if (shared_u) {
      groups[unlist(
        ix[setdiff(names(ix), c("frontier", "noise"))],
        use.names = FALSE
      )] <- "Shared_inefficiency"
    }
    roles <- character(length(c$index))
    positions <- integer(length(c$index))
    for (role in names(ix)) {
      roles[ix[[role]]] <- role
      positions[ix[[role]]] <- seq_along(ix[[role]])
    }
    # Identity uses equation roles and positions, not display names: a regressor
    # called log_P must not become the Gamma shape coefficient.
    keys <- paste(groups, roles, positions, sep = "|")
    prefixes <- ifelse(
      groups %in% c("Shared_frontier", "Shared_noise"),
      groups,
      paste0(groups, "_", roles)
    )
    display <- paste0(prefixes, "_", c$localnames)
    c$index <- vapply(
      seq_along(keys),
      function(j) {
        key <- keys[j]
        if (!exists(key, ids, inherits = FALSE)) {
          label <- tail(make.unique(c(labels, display[j])), 1L)
          labels <<- c(labels, label)
          assign(key, length(labels), ids)
        }
        get(key, ids, inherits = FALSE)
      },
      integer(1)
    )
    spec$classes[[k]] <- c
  }
  spec$membership <- matrix(
    length(labels) + seq_len(ncol(spec$Zvar) * (spec$K - 1L)),
    nrow = ncol(spec$Zvar)
  )
  labels <- c(
    labels,
    unlist(
      lapply(seq_len(spec$K - 1L), function(k) {
        paste0("PrCl", k, "_", colnames(spec$Zvar))
      }),
      use.names = FALSE
    )
  )
  spec$parnames <- labels
  spec$nParm <- length(labels)
  spec$structured <- TRUE
  spec$linkF <- configuration$linkF
  spec$mixtureKind <- kind
  spec$sharing <- list(
    frontier = shared_frontier,
    noise = shared_noise,
    inefficiency = shared_u
  )
  spec
}


# Require the current unique coefficient map ----------
.sfa_structured_object <- function(object) {
  if (identical(object$mixtureKind, "nlc")) {
    .sfa_nlc_require(object)
  }
  if (
    !identical(object$mixtureVersion, 2L) || !identical(object$lcmVersion, 2L)
  ) {
    stop(
      "Refit this saved mixture with its original fitting function before requesting post-estimation results.",
      call. = FALSE
    )
  }
  invisible(object)
}

# Resolve class counts, continuous laws ----------
.sfa_structured_dispatch <- function(call, caller, frame, kind) {
  fields <- setdiff(
    names(formals(.sfa_lcm_fit)),
    c(
      "subset",
      "weights",
      ".call",
      ".caller",
      ".structured",
      "lcmClasses",
      "intControl"
    )
  )
  a <- mget(
    intersect(fields, ls(frame, all.names = TRUE)),
    frame,
    inherits = FALSE
  )
  if (is.null(a$data)) {
    first <- if (inherits(a$formula, "formula")) a$formula else a$formula[[1L]]
    a$data <- environment(first)
  }
  if (!is.character(a$udist) || !length(a$udist) || anyNA(a$udist)) {
    stop(
      "'udist' must contain continuous inefficiency distribution names.",
      call. = FALSE
    )
  }
  zero <- kind %in% c("zisf", "gzisf")
  class_field <- switch(
    kind,
    misf = "misfClasses",
    cnsf = "cnsfClasses",
    gzisf = "gzisfClasses"
  )
  K <- if (kind == "zisf") 2L else get(class_field, frame)
  if (is.null(K)) {
    K <- max(2L, length(a$udist) + as.integer(zero))
  }
  K <- .sfa_number(K, "number of classes", 2, 10, integer = TRUE)
  if (kind == "zisf" && length(a$udist) != 1L) {
    stop(
      paste0(
        "ZISF has one continuous inefficiency component; ",
        "supply one distribution."
      ),
      call. = FALSE
    )
  }
  link <- .sfa_choice(
    get("linkF", frame),
    c("logit", "probit", "cauchit", "cloglog"),
    "linkF"
  )
  if (K > 2L && link != "logit") {
    stop("More than two classes require logit membership.", call. = FALSE)
  }
  common <- switch(
    kind,
    zisf = get("sigmavType", frame),
    cnsf = get("sigmauType", frame),
    "different"
  )
  common <- .sfa_choice(common, c("common", "different"), "component sharing")
  n <- K - as.integer(zero)
  a$udist <- vapply(
    .sfa_lcm_list(a$udist, n, "udist"),
    function(x) .sfacross_family(x)$name,
    ""
  )
  if (any(a$udist == "zero")) {
    stop("The zero class is added automatically.", call. = FALSE)
  }
  a$scaling <- .sfa_lcm_list(a$scaling, n, "scaling")
  if (!is.logical(a$scaling) || anyNA(a$scaling)) {
    stop("'scaling' must be logical.", call. = FALSE)
  }
  if (zero) {
    a$udist <- c(a$udist, "zero")
    a$scaling <- c(a$scaling, FALSE)
    if (length(a$Nodes) > 1L) {
      a$Nodes <- c(a$Nodes, a$Nodes[1L])
    }
    if (length(a$deAdaptive) > 1L) {
      a$deAdaptive <- c(a$deAdaptive, TRUE)
    }
    if (length(a$intRule) == n && n > 1L) a$intRule <- c(a$intRule, "analytic")
  }
  random <- get("randStart", frame)
  if (!is.null(random)) {
    .sfa_logical(random, "randStart")
    if ("nStarts" %in% names(call)) {
      stop(
        "Use nStarts alone instead of combining it with randStart.",
        call. = FALSE
      )
    }
    a$nStarts <- if (random) 5L else 1L
  }
  a$lcmClasses <- K
  # Rule resolution uses Nodes and the explicit SL arguments already in a.
  a$intControl <- list()
  a$.structured <- list(kind = kind, common = common, linkF = link)
  a$.call <- call
  a$.caller <- caller
  do.call(.sfa_lcm_fit, a, quote = TRUE)
}

# Joint estimation and initialization ==========
# Fit ordinary and structured mixtures through LCM engine ----------
.sfa_lcm_fit <- function(
  formula,
  uhet,
  vhet,
  thet,
  logDepVar = TRUE,
  data,
  subset,
  weights,
  wscale = TRUE,
  S = 1L,
  udist = "hnormal",
  start = NULL,
  whichStart = 2L,
  initAlg = "nm",
  initIter = 100,
  lcmClasses = 2L,
  method = "bfgs",
  hessianType = 1L,
  itermax = 2000L,
  printInfo = FALSE,
  tol = 1e-10,
  gradtol = 1e-06,
  stepmax = 0.1,
  qac = "marquardt",
  muhet = ~1,
  scaling = FALSE,
  intRule = "auto",
  intControl = list(),
  Nodes = 64L,
  simType = "halton",
  Nsim = 256L,
  prime = 2L,
  burn = 10L,
  leap = 0L,
  antithetics = FALSE,
  seed = 12345L,
  nStarts = 5L,
  startJitter = 0.15,
  startList = NULL,
  optimSequence = NULL,
  parscale = NULL,
  parscale_method = NULL,
  nm_beta = 0.2,
  cmaes_lambda = NULL,
  cmaes_sigma = 0.1,
  ucminf_invH = "identity",
  ipopt_linsolver = NULL,
  warn_nonconvergence = TRUE,
  log_mu_bounds = c(-20, 20),
  log_P_bounds = c(-20, 20),
  kkt2tol = sqrt(.Machine$double.eps),
  deAdaptive = TRUE,
  control = NULL,
  .call = NULL,
  .caller = parent.frame(),
  .structured = NULL
) {
  control <- .sfa_control_engine(control, environment())
  cl <- .call %||% match.call()
  caller <- .caller
  if (!is.null(start) && !is.null(startList)) {
    stop("Supply either start or startList.", call. = FALSE)
  }
  if (!is.character(udist) || !length(udist) || anyNA(udist)) {
    stop("'udist' must contain distribution names.", call. = FALSE)
  }
  if (missing(lcmClasses)) {
    lcmClasses <- max(2L, length(udist))
  }
  nested <- identical(.structured$kind, "nlc")
  K <- .sfa_number(
    lcmClasses,
    "lcmClasses",
    2,
    if (nested) 20 else 10,
    integer = TRUE
  )
  udist <- .sfa_lcm_list(udist, K, "udist")
  udist <- vapply(
    udist,
    function(x) {
      if (!is.null(.structured) && identical(x, "zero")) {
        return("zero")
      }
      value <- .sfacross_family(x)$name
      if (value == "zero") {
        stop(
          "The exact-zero class is added only by the ZISF/GZISF fitters.",
          call. = FALSE
        )
      }
      value
    },
    ""
  )
  scaling <- .sfa_lcm_list(scaling, K, "scaling")
  if (!is.logical(scaling) || anyNA(scaling)) {
    stop("'scaling' must be logical.", call. = FALSE)
  }
  for (n in c(
    "logDepVar",
    "wscale",
    "printInfo",
    "antithetics",
    "warn_nonconvergence"
  )) {
    .sfa_logical(get(n), n)
  }
  if (!is.numeric(S) || length(S) != 1L || is.na(S) || !S %in% c(-1, 1)) {
    stop("'S' must be 1 or -1.", call. = FALSE)
  }
  S <- as.integer(S)
  whichStart <- .sfa_number(whichStart, "whichStart", 1, 2, integer = TRUE)
  initIter <- .sfa_number(initIter, "initIter", 1, integer = TRUE)
  nStarts <- .sfa_number(nStarts, "nStarts", 1, integer = TRUE)
  seed <- .sfa_number(seed, "seed", 0, integer = TRUE)
  original_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  original_seed <- if (had_seed) {
    get(".Random.seed", envir = .GlobalEnv)
  } else {
    NULL
  }
  on.exit(
    {
      do.call(RNGkind, as.list(original_kind))
      if (had_seed) {
        assign(".Random.seed", original_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(seed)
  kkt2tol <- .fo_kkt_tolerance(kkt2tol)
  .sfa_number(startJitter, "startJitter", 0)
  hessianType <- .sfa_number(hessianType, "hessianType", 1, 2, integer = TRUE)
  Nodes <- vapply(
    as.list(Nodes),
    function(n) {
      .sfa_number(n, "Nodes", 2, integer = TRUE)
    },
    numeric(1)
  )
  for (n in c("tol", "gradtol", "stepmax", "cmaes_sigma")) {
    .sfa_number(get(n), n, 0, strict = TRUE)
  }
  .sfa_number(nm_beta, "nm_beta", 0, 1)
  qac <- .sfa_choice(qac, c("marquardt", "stephalving"), "qac")
  ucminf_invH <- .sfa_choice(
    ucminf_invH,
    c("identity", "start_hessian"),
    "ucminf_invH"
  )
  if (!is.null(cmaes_lambda)) {
    cmaes_lambda <- .sfa_number(cmaes_lambda, "cmaes_lambda", 2, integer = TRUE)
  }
  if (
    !is.null(ipopt_linsolver) &&
      (!is.character(ipopt_linsolver) ||
        length(ipopt_linsolver) != 1L ||
        is.na(ipopt_linsolver))
  ) {
    stop("Invalid IPOPT solver name.", call. = FALSE)
  }
  for (n in c("log_mu_bounds", "log_P_bounds")) {
    b <- get(n)
    if (
      !is.numeric(b) || length(b) != 2L || any(!is.finite(b)) || b[1] >= b[2]
    ) {
      stop("Invalid log-shape bounds.", call. = FALSE)
    }
  }
  constant <- function() {
    f <- ~1
    environment(f) <- caller
    f
  }
  uhet <- if (missing(uhet)) {
    constant()
  } else {
    uhet
  }
  vhet <- if (missing(vhet)) {
    constant()
  } else {
    vhet
  }
  thet <- if (missing(thet)) {
    constant()
  } else {
    thet
  }
  if (missing(muhet)) {
    muhet <- constant()
  }
  first <- if (inherits(formula, "formula")) {
    formula
  } else {
    formula[[1L]]
  }
  raw <- if (missing(data)) {
    environment(first)
  } else {
    data
  }
  spec <- .sfa_lcm_prepare(
    formula,
    muhet,
    uhet,
    vhet,
    thet,
    raw,
    cl,
    caller,
    udist,
    scaling,
    wscale,
    S,
    logDepVar,
    structured = .structured
  )
  sequence <- .sfa_stage_sequence(
    method,
    itermax,
    optimSequence,
    parscale,
    parscale_method,
    spec$nParm
  )
  initseq <- .sfa_stage_sequence(initAlg, initIter, NULL, NULL, "none", 1L)
  if (!is.character(intRule) || anyNA(intRule)) {
    stop("'intRule' must contain integration rule names.", call. = FALSE)
  }
  rules <- unname(tolower(.sfa_lcm_list(intRule, K, "intRule")))
  if (length(intRule) == 1L) {
    if (
      !tolower(intRule) %in%
        c("auto", "analytic", "pcf", "gl", "gh", "gj", "de", "sl")
    ) {
      stop("Unknown shared integration rule.", call. = FALSE)
    }
    rules[
      !vapply(spec$classes, function(c) c$spec$numeric, logical(1))
    ] <- "analytic"
  }
  nodeValues <- .sfa_lcm_list(Nodes, K, "Nodes")
  deValues <- .sfa_lcm_list(deAdaptive, K, "deAdaptive")
  if (!is.logical(deValues) || anyNA(deValues)) {
    stop(
      "'deAdaptive' must be logical, with one value or one per class.",
      call. = FALSE
    )
  }
  controls <- .sfa_lcm_controls(intControl, K)
  controls <- .sfa_lcm_filter_controls(
    controls,
    intControl,
    spec$classes,
    rules
  )
  supplied_start <- !is.null(start) || !is.null(startList)
  if (!supplied_start) {
    init <- .sfa_lcm_initial(spec, printInfo = printInfo)
    spec <- init$spec
    base <- init$par
  } else {
    base <- setNames(numeric(spec$nParm), spec$parnames)
    for (k in seq_len(K)) {
      spec$classes[[k]]$initialization <- "user-supplied start"
      spec$classes[[k]]$initializationNotes <- character()
      spec$classes[[k]]$initializationDetails <- NULL
    }
  }
  if (!is.null(startList)) {
    if (
      !is.list(startList) ||
        !length(startList) ||
        any(
          !vapply(
            startList,
            function(s) {
              is.numeric(s) &&
                length(s) == spec$nParm &&
                all(is.finite(s))
            },
            logical(1)
          )
        )
    ) {
      stop("Invalid complete startList.", call. = FALSE)
    }
    base <- .sfa_align_start(startList[[1L]], spec$parnames, "startList[[1]]")
  }
  if (!is.null(start)) {
    if (
      !is.numeric(start) ||
        length(start) != spec$nParm ||
        any(!is.finite(start))
    ) {
      stop("Invalid complete 'start' vector.", call. = FALSE)
    }
    base <- .sfa_align_start(start, spec$parnames)
  }
  opt <- list(
    printInfo = printInfo,
    tol = tol,
    gradtol = gradtol,
    kkt2tol = kkt2tol,
    stepmax = stepmax,
    qac = qac,
    nm_beta = nm_beta,
    cmaes_lambda = cmaes_lambda,
    cmaes_sigma = cmaes_sigma,
    ucminf_invH = ucminf_invH,
    ipopt_linsolver = ipopt_linsolver,
    warn_nonconvergence = FALSE,
    seed = seed
  )
  pooled <- vector("list", K)
  pooled_keys <- pooled_values <- list()
  start_proposals <- vector("list", K)
  order_runtimes <- vector("list", K)
  de_runtimes <- vector("list", K)
  for (k in seq_len(K)) {
    c <- spec$classes[[k]]
    integ <- .sfa_integration(
      c$spec,
      rules[k],
      controls[[k]],
      nodeValues[k],
      simType,
      Nsim,
      seed,
      prime,
      burn,
      leap,
      antithetics,
      gradtol,
      deAdaptive = deValues[k]
    )
    c$shapeBounds <- switch(
      c$spec$name,
      gamma = log_P_bounds,
      nakagami = log_mu_bounds,
      weibull = log(c(0.05, 50)),
      c(-20, 20)
    )
    if (is.null(start) && is.null(startList) && whichStart == 2L) {
      init_opt <- opt
      init_opt$message_context <- paste0(
        "Initializing class ",
        k,
        "/",
        K,
        " (",
        c$spec$name,
        ")"
      )
      pooled_key <- list(
        family = c$spec$name,
        scaling = c$scaling,
        matrices = c$matrices,
        integration = integ,
        bounds = c$shapeBounds
      )
      reused <- which(vapply(pooled_keys, identical, logical(1), pooled_key))
      b <- NULL
      captured <- if (length(reused)) {
        pooled_values[[reused[1L]]]
      } else {
        .sfa_initial_capture({
          b <- .sfa_backend(
            c$spec,
            base[c$index],
            .sfa_lcm_args(c, spec, spec$wHvar),
            integ,
            log_P_bounds,
            log_mu_bounds
          )
          .sfa_run_stages(b, base[c$index], initseq, init_opt)
        })
      }
      if (!length(reused)) {
        pooled_keys[[length(pooled_keys) + 1L]] <- pooled_key
        pooled_values[[length(pooled_values) + 1L]] <- captured
      }
      warm <- if (is.null(captured$error)) {
        captured$value
      } else {
        list(error = captured$error)
      }
      warm_notes <- captured$notes
      if (!is.null(captured$error)) {
        warm_notes <- c(
          warm_notes,
          paste0(
            "Pooled refinement failed; retained finite initial values: ",
            captured$error
          )
        )
      }
      c$initializationNotes <- unique(c(c$initializationNotes, warm_notes))
      .sfa_initial_report(
        warm_notes,
        printInfo,
        paste0("Class ", k, " initialization")
      )
      warm$reused <- length(reused) > 0L
      pooled[[k]] <- warm
      if (!length(reused) && !is.null(b)) {
        try(TMB::FreeADFun(b$ad$obj_tot), silent = TRUE)
      }
      if (!is.null(warm$mlParam)) {
        s <- as.numeric(warm$mlParam)
        n <- length(c$spec$shape)
        if (
          !n ||
            all(
              utils::tail(s, n) > c$shapeBounds[1L] &
                utils::tail(s, n) < c$shapeBounds[2L]
            )
        ) {
          technology <- if (nested) (k + 1L) %/% 2L else k
          count <- if (nested) K / 2L else K
          shift <- 0.15 * (technology - (count + 1) / 2)
          ols <- stats::lm.wfit(c$matrices$Xvar, spec$Yvar, spec$wHvar)
          res <- ols$residuals[spec$wHvar > 0]
          variance <- mean((res - mean(res))^2)
          j <- which(colnames(c$matrices$Xvar) == "(Intercept)")
          if (length(j)) {
            s[j] <- s[j] + shift * sqrt(variance)
          }
          if (!c$scaling && c$spec$name != "zero") {
            s[c$nXvar + (c$nmuZUvar %||% 0L) + 1L] <- s[
              c$nXvar +
                (c$nmuZUvar %||%
                  0L) +
                1L
            ] +
              shift
          }
          if (isTRUE(spec$structured) && !isTRUE(spec$sharing$noise)) {
            ix <- .sfa_lcm_indices(c)$noise
            s[ix[1L]] <- s[ix[1L]] + 2 * shift
          }
          start_proposals[[k]] <- s
        } else {
          pooled[[
            k
          ]]$error <- "Pooled shape reached a numerical safety bound; retained moment start."
          c$initializationNotes <- unique(c(
            c$initializationNotes,
            pooled[[k]]$error
          ))
          .sfa_initial_report(
            pooled[[k]]$error,
            printInfo,
            paste0("Class ", k, " initialization")
          )
        }
      }
    }
    b <- .sfa_backend(
      c$spec,
      base[c$index],
      .sfa_lcm_args(c, spec),
      integ,
      log_P_bounds,
      log_mu_bounds
    )
    order_runtimes[k] <- list(b$order_runtime)
    de_runtimes[k] <- list(b$de_runtime)
    c$intRuleUsed <- b$intRule
    c$intInfo <- b$intInfo
    c$obs_name <- b$obs_name
    c$obs_args <- b$obs_args
    c$nativeData <- b$ad$obj_tot$env$data
    c$nativeRule <- c$nativeData[setdiff(
      names(c$nativeData),
      c("Xvar", "muHvar", "uHvar", "vHvar", "Yvar", "wHvar", "N")
    )]
    spec$classes[[k]] <- c
    TMB::FreeADFun(b$ad$obj_tot)
  }
  if (any(lengths(start_proposals))) {
    sums <- numeric(spec$nParm)
    counts <- integer(spec$nParm)
    for (k in seq_len(K)) {
      ix <- spec$classes[[k]]$index
      proposal <- start_proposals[[k]] %||% base[ix]
      sums[ix] <- sums[ix] + proposal
      counts[ix] <- counts[ix] + 1L
    }
    at <- counts > 0L
    base[at] <- sums[at] / counts[at]
  }
  if (!.sfa_lcm_valid(base, spec)) {
    stop(
      "Starting shapes lie outside the component numerical safety domains.",
      call. = FALSE
    )
  }
  backend <- .sfa_lcm_backend(spec, base)
  on.exit(TMB::FreeADFun(backend$raw_ad$obj_tot), add = TRUE)
  fits <- .sfa_lcm_rng(seed, {
    starts <- if (is.null(startList)) {
      c(list(base), rep(list(NULL), nStarts - 1L))
    } else {
      startList
    }
    if (!is.list(starts) || !length(starts)) {
      stop(
        "'startList' must be a nonempty list of complete starting vectors.",
        call. = FALSE
      )
    }
    if (is.null(startList) && length(starts) > 1L) {
      for (j in 2:length(starts)) {
        p <- base +
          stats::rnorm(length(base), sd = startJitter * pmax(abs(base), 0.25))
        for (c in spec$classes) {
          n <- length(c$spec$shape)
          if (n) {
            ix <- utils::tail(c$index, n)
            p[ix] <- pmax(
              c$shapeBounds[1] + 1e-06,
              pmin(c$shapeBounds[2] - 1e-06, p[ix])
            )
          }
        }
        starts[[j]] <- p
      }
    }
    for (j in seq_along(starts)) {
      starts[[j]] <- .sfa_align_start(
        starts[[j]],
        spec$parnames,
        paste0("startList[[", j, "]]")
      )
      if (!.sfa_lcm_valid(starts[[j]], spec)) {
        stop("Invalid complete start in 'startList'.", call. = FALSE)
      }
    }
    lapply(seq_along(starts), function(j) {
      p <- stats::setNames(as.numeric(starts[[j]]), spec$parnames)
      run_opt <- opt
      run_opt$message_context <- paste0(
        "Mixture start ",
        j,
        "/",
        length(starts)
      )
      tryCatch(
        .sfa_run_stages(backend, p, sequence, run_opt),
        error = function(e) {
          list(startVal = p, error = conditionMessage(e))
        }
      )
    })
  })
  values <- vapply(
    fits,
    function(f) {
      if (is.null(f$error) && is.finite(f$loglik)) {
        f$loglik
      } else {
        -Inf
      }
    },
    numeric(1)
  )
  if (!any(is.finite(values))) {
    stop(
      "Every mixture start failed: ",
      paste(
        unique(vapply(
          fits,
          function(f) {
            f$error %||%
              "nonfinite result"
          },
          ""
        )),
        collapse = "; "
      ),
      call. = FALSE
    )
  }
  checked <- vapply(fits, function(f) isTRUE(f$mleObj$success), logical(1))
  best <- .sfa_best_start(values, checked)
  r <- fits[[best]]
  refined <- .sfa_lcm_finish_order(
    backend,
    r,
    spec,
    order_runtimes,
    sequence,
    opt
  )
  refined <- .sfa_lcm_finish_de(
    refined$backend,
    refined$result,
    refined$spec,
    de_runtimes
  )
  backend <- refined$backend
  r <- refined$result
  spec <- refined$spec
  initial_values <- values
  fits[[best]] <- r
  values[best] <- r$loglik
  checked[best] <- isTRUE(r$mleObj$success)
  p <- r$mlParam
  ev <- .sfa_lcm_evaluate(p, spec, TRUE)
  H <- r$hessian
  covariance_matrix <- if (hessianType == 1L) H else -crossprod(ev$gradient)
  V <- if (all(is.finite(covariance_matrix))) {
    invHess_fun(covariance_matrix)
  } else {
    matrix(NA_real_, spec$nParm, spec$nParm)
  }
  dimnames(V) <- rep(list(names(p)), 2)
  dataTable <- spec$modelData
  if (!"IdObs" %in% names(dataTable)) {
    dataTable$IdObs <- spec$rowIndex
  }
  dataTable$weights <- spec$wHvar
  for (k in seq_len(K)) {
    c <- spec$classes[[k]]
    local <- p[c$index]
    dataTable[[paste0("mlFitted_c", k)]] <- drop(
      c$matrices$Xvar %*% local[seq_len(c$nXvar)]
    )
    dataTable[[paste0("mlResiduals_c", k)]] <- spec$Yvar -
      dataTable[[paste0("mlFitted_c", k)]]
    spec$classes[[k]]$nativeData <- NULL
  }
  dataTable$logL_OBS <- as.numeric(ev$ll)
  prior <- ev$prior
  posterior <- ev$posterior
  posterior[spec$wHvar == 0, ] <- NA_real_
  MAP <- rep(NA_integer_, nrow(posterior))
  at <- spec$wHvar > 0
  MAP[at] <- max.col(posterior[at, , drop = FALSE], ties.method = "first")
  rownames(prior) <- rownames(posterior) <- rownames(dataTable)
  runTable <- data.frame(
    start = seq_along(fits),
    logLik = values,
    success = vapply(fits, function(f) isTRUE(f$mleObj$success), logical(1)),
    convergence = vapply(
      fits,
      function(f) {
        as.numeric(
          f$mleObj$convergence %||%
            f$mleObj$code %||%
            NA_integer_
        )
      },
      numeric(1)
    ),
    error = vapply(
      fits,
      function(f) {
        f$error %||%
          ""
      },
      ""
    )
  )
  runTable$initial_logLik <- initial_values
  runTable$order_refined <- seq_along(fits) == best &
    any(vapply(
      spec$classes,
      function(c) (c$intInfo$accuracy$refits %||% 0L) > 0L,
      logical(1)
    ))
  runTable$backend_success <- vapply(
    fits,
    function(f) isTRUE(f$mleObj$backend_success),
    logical(1)
  )
  runTable$gradient_max <- vapply(
    fits,
    function(f) {
      f$mleObj$convergenceDiagnostics$gradient_max %||% NA_real_
    },
    numeric(1)
  )
  runTable$projected_gradient_max <- vapply(
    fits,
    function(f) {
      f$mleObj$convergenceDiagnostics$projected_gradient_max %||% NA_real_
    },
    numeric(1)
  )
  runTable$selected <- seq_along(fits) == best
  out <- list(
    call = cl,
    lcmVersion = 2L,
    nClasses = K,
    udist = udist,
    scaling = scaling,
    classes = spec$classes,
    membership = spec$membership,
    membershipFormula = spec$membershipFormula,
    membershipInfo = spec$membershipInfo,
    Zvar = spec$Zvar,
    formula = spec$formula,
    modelData = spec$modelData,
    dataTable = dataTable,
    rowIndex = spec$rowIndex,
    S = S,
    typeSfa = if (S == 1L) "Production/Profit" else "Cost",
    isWeights = any(spec$wHvar != 1),
    logDepVar = logDepVar,
    Nobs = nrow(dataTable),
    nParm = spec$nParm,
    nXvar = vapply(spec$classes, `[[`, integer(1), "nXvar"),
    nuZUvar = vapply(spec$classes, `[[`, integer(1), "nuZUvar"),
    nvZVvar = vapply(spec$classes, `[[`, integer(1), "nvZVvar"),
    nZHvar = ncol(spec$Zvar),
    startVal = r$startVal,
    mlParam = p,
    mlLoglik = r$loglik,
    startLoglik = r$startLoglik,
    gradient = r$gradient,
    gradientNorm = sqrt(sum(r$gradient^2)),
    gradL_OBS = ev$gradient,
    hessianAD = H,
    invHessian = V,
    hessianType = if (hessianType == 1L) {
      "Observed AD Hessian"
    } else {
      "Outer product of observation scores"
    },
    prior = prior,
    posterior = posterior,
    class_MAP = MAP,
    log_density = ev$log_density,
    mleObj = r$mleObj,
    convergenceDiagnostics = r$mleObj$convergenceDiagnostics,
    optim_stages = r$optim_stages,
    optimSequence = sequence,
    optType = paste(toupper(utils::tail(sequence, 1)[[1]]$method), "max."),
    optStatus = r$mleObj$message %||% "",
    nIter = r$mleObj$iterations %||%
      r$mleObj$ni %||%
      NA_integer_,
    startDiagnostics = runTable,
    bestStart = best,
    initFits = pooled,
    initialization = list(
      method = if (supplied_start) {
        "user-supplied starts"
      } else if (whichStart == 2L) {
        "distribution/OLS starts with pooled refinement"
      } else {
        "distribution/OLS starts"
      },
      notes = unique(unlist(
        lapply(seq_len(K), function(k) {
          notes <- spec$classes[[k]]$initializationNotes
          if (length(notes)) paste0("Class ", k, ": ", notes) else character()
        }),
        use.names = FALSE
      )),
      classes = lapply(spec$classes, function(c) {
        list(
          method = c$initialization,
          notes = c$initializationNotes,
          moments = c$initializationDetails
        )
      })
    ),
    intRuleUsed = vapply(spec$classes, `[[`, "", "intRuleUsed"),
    intInfo = lapply(spec$classes, `[[`, "intInfo"),
    mlDate = format(Sys.time(), "Model estimated on %Y-%m-%d %H:%M")
  )
  if (!is.null(.structured)) {
    out$mixtureKind <- .structured$kind
    out$sharing <- spec$sharing
    out$linkF <- spec$linkF
    out$zeroClass <- unname(which(udist == "zero"))
    out$mixtureVersion <- 2L
    if (nested) {
      out$nlcVersion <- 2L
      out$nTechnologies <- K %/% 2L
      out$nComponents <- K
      out$behavior <- spec$behavior
      out$technologyDistributions <- unname(udist[seq.int(1L, K, 2L)])
    }
    if (.structured$kind == "zisf") {
      out$sigmavType <- .structured$common
    }
    if (.structured$kind == "cnsf") out$sigmauType <- .structured$common
  }
  class(out) <- c(
    if (!is.null(.structured)) paste0("sfa", .structured$kind, "cross"),
    if (!nested) "sfalcmcross",
    "sfamixturecross"
  )
  out$prior <- .sfa_lcm_prior(out)$prior
  out$startResults <- lapply(fits, function(f) {
    list(
      start = f$startVal,
      estimate = f$mlParam,
      logLik = f$loglik,
      stages = f$optim_stages,
      convergenceDiagnostics = f$mleObj$convergenceDiagnostics,
      error = f$error
    )
  })
  out$control <- out$optimizerControl <- control
  out$refitSpec <- .sfa_refit_record(".sfa_lcm_fit", environment())
  out$likelihoodDomain <- .sfa_likelihood_domain(out)
  out$lcmDiagnostics <- .sfa_lcm_diagnostics(out)
  if (nested) {
    out$nestingDiagnostics <- .sfa_nlc_support(out)
    branch <- out$lcmDiagnostics$classes
    names(branch)[names(branch) == "class"] <- "component"
    out$lcmDiagnostics$classes <- data.frame(
      technology = rep(seq_len(out$nTechnologies), each = 2L),
      branch = rep(c("SF", "zero"), out$nTechnologies),
      branch
    )
  }
  fo_warn_if_not_converged_r(
    r$mleObj,
    "Selected mixture start",
    warn_nonconvergence
  )
  if (
    warn_nonconvergence &&
      any(is.finite(values) & !checked & values > values[best])
  ) {
    warning(
      paste0(
        "An unchecked mixture start has a higher likelihood than the selected converged run; ",
        "inspect startDiagnostics and refine the search."
      ),
      call. = FALSE
    )
  }
  if (length(out$lcmDiagnostics$notes)) {
    warning(paste(out$lcmDiagnostics$notes, collapse = " "), call. = FALSE)
  }
  out
}

# Preserve unevaluated row selections and formula environments ----------
.sfa_lcm_dispatch <- function(call, caller, control, integration) {
  fit_call <- as.list(call)
  fit_call[["..."]] <- NULL
  old <- intersect(
    names(fit_call),
    c(names(.sfa_control_defaults("mixture")), "intControl")
  )
  fit_call[old] <- NULL
  fit_call$control <- quote(.sfa_fit_control)
  fit_call$intControl <- quote(.sfa_fit_integration)
  fit_call[[1L]] <- quote(.sfa_lcm_fit)
  frame <- new.env(parent = caller)
  frame$.sfa_fit_control <- control
  frame$.sfa_fit_integration <- integration
  frame$.sfa_original_call <- call
  frame$.sfa_original_caller <- caller
  frame$.sfa_lcm_fit <- .sfa_lcm_fit
  fit_call$.call <- quote(.sfa_original_call)
  fit_call$.caller <- quote(.sfa_original_caller)
  eval(as.call(fit_call), envir = frame)
}
