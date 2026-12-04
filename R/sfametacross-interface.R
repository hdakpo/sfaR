################################################################################
#
# R functions for the sfaR package
# Internal known-group metafrontier functions
#
################################################################################

# ==============================================================================
# 1. Model specification, data and parameter handling ----------
# ==============================================================================

# Require the current known-group object schema ----------
.sfa_meta_require_current <- function(object) {
  if (
    !inherits(object, "sfametacross") ||
      !identical(object$metaVersion, 2L) ||
      !is.list(object$groups) ||
      length(object$groups) < 2L ||
      !is.data.frame(object$modelData)
  ) {
    stop(
      paste0(
        "This saved metafrontier object lacks the required group specification; ",
        "refit it with sfametacross()."
      ),
      call. = FALSE
    )
  }
  invisible(object)
}

# Validate uniquely named controls ----------
.sfa_meta_controls <- function(x, allowed, name) {
  if (
    !is.list(x) ||
      (length(x) &&
        (is.null(names(x)) ||
          anyNA(names(x)) ||
          any(!nzchar(names(x))) ||
          anyDuplicated(names(x))))
  ) {
    stop("'", name, "' must be a uniquely named list.", call. = FALSE)
  }
  bad <- setdiff(names(x), allowed)
  if (length(bad)) {
    stop(
      "Unknown or inapplicable ",
      name,
      " fields: ",
      paste(bad, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  x
}

# Expand common or group-named specifications ----------
.sfa_meta_expand <- function(x, groups, name) {
  named <- !is.null(names(x)) && any(nzchar(names(x)))
  if (named) {
    if (
      anyNA(names(x)) ||
        any(!nzchar(names(x))) ||
        anyDuplicated(names(x)) ||
        !setequal(names(x), groups)
    ) {
      stop(
        "'",
        name,
        "' names must match the observed groups exactly.",
        call. = FALSE
      )
    }
    return(as.list(x[groups]))
  }
  if (length(x) != 1L) {
    stop("'", name, "' must be common or named by group.", call. = FALSE)
  }
  stats::setNames(rep(as.list(x), length(groups)), groups)
}

# Resolve approach-specific controls ----------
.sfa_meta_control <- function(x, approach, formula) {
  common <- c("formula")
  extra <- switch(
    approach,
    battese = c("criterion", "envelope", "solverTolerance"),
    huang = c(
      "udist",
      "muhet",
      "uhet",
      "vhet",
      "scaling",
      "fitControl",
      "initialization",
      "pilotIter",
      "noiseFractions",
      "boundaryTol",
      "degeneracyTol",
      "boundaryIter"
    ),
    amsler = c(
      "conditioning",
      "dependence",
      "rho",
      "correlation",
      "nDraws",
      "seed",
      "posteriorTolerance",
      "posteriorMaxNodes",
      "keepDraws"
    )
  )
  x <- .sfa_meta_controls(
    x,
    c(if (approach != "amsler") common, extra),
    "metaControl"
  )
  if (approach == "amsler") {
    z <- utils::modifyList(
      list(
        conditioning = "conditional",
        dependence = "independent",
        nDraws = 10000L,
        seed = 12345L,
        posteriorTolerance = 1e-6,
        posteriorMaxNodes = 32769L,
        keepDraws = FALSE
      ),
      x
    )
    z$conditioning <- .sfa_choice(
      z$conditioning,
      c("conditional", "unconditional"),
      "conditioning"
    )
    z$dependence <- .sfa_choice(
      z$dependence,
      c("independent", "equicorrelated", "matrix"),
      "dependence"
    )
    z$nDraws <- .sfa_number(z$nDraws, "nDraws", 32, integer = TRUE)
    z$seed <- .sfa_number(
      z$seed,
      "seed",
      0,
      .Machine$integer.max,
      integer = TRUE
    )
    .sfa_logical(z$keepDraws, "keepDraws")
    .sfa_number(z$posteriorTolerance, "posteriorTolerance", 1e-10, 1e-2)
    z$posteriorMaxNodes <- .sfa_number(
      z$posteriorMaxNodes,
      "posteriorMaxNodes",
      129,
      integer = TRUE
    )
    if (
      z$dependence == "independent" &&
        any(c("rho", "correlation") %in% names(x))
    ) {
      stop("Independent noise does not use rho or correlation.", call. = FALSE)
    }
    if (z$dependence == "equicorrelated") {
      if (is.null(z$rho) || !is.null(z$correlation)) {
        stop("Equicorrelation requires rho only.", call. = FALSE)
      }
      .sfa_number(z$rho, "rho", -1, 1)
    }
    if (
      z$dependence == "matrix" && (is.null(z$correlation) || !is.null(z$rho))
    ) {
      stop(
        "Matrix dependence requires a group-named correlation matrix only.",
        call. = FALSE
      )
    }
    return(z)
  }
  z <- utils::modifyList(
    if (approach == "battese") {
      list(criterion = "lp", envelope = "observed", solverTolerance = 1e-7)
    } else {
      list(
        udist = "tnormal",
        muhet = ~1,
        uhet = ~1,
        vhet = ~1,
        scaling = FALSE,
        fitControl = list(),
        initialization = "auto",
        pilotIter = 100L,
        noiseFractions = c(.1, .5, .9),
        boundaryTol = 1e-4,
        degeneracyTol = sqrt(.Machine$double.eps),
        boundaryIter = 200L
      )
    },
    x
  )
  z$formula <- x$formula %||%
    stats::formula(stats::delete.response(stats::terms(formula)))
  if (!inherits(z$formula, "formula") || length(z$formula) != 2L) {
    stop(
      paste0(
        "The meta formula must be one-sided; ",
        "its response is generated internally."
      ),
      call. = FALSE
    )
  }
  if (length(attr(stats::terms(z$formula), "offset"))) {
    stop("Offsets are not supported in a meta equation.", call. = FALSE)
  }
  if (approach == "battese") {
    z$criterion <- .sfa_choice(z$criterion, c("lp", "qp"), "criterion")
    z$envelope <- .sfa_choice(
      z$envelope,
      c("observed", "all_groups"),
      "envelope"
    )
    .sfa_number(z$solverTolerance, "solverTolerance", 1e-12, 1e-2)
  } else {
    z$udist <- .sfacross_family(z$udist, z$scaling)$name
    if (z$udist == "zero") {
      stop(
        "Choose one of the nineteen continuous Huang gap laws.",
        call. = FALSE
      )
    }
    .sfa_logical(z$scaling, "scaling")
    allowed <- setdiff(
      setdiff(names(formals(sfacross)), "..."),
      c(
        "formula",
        "data",
        "subset",
        "weights",
        "wscale",
        "S",
        "logDepVar",
        "muhet",
        "uhet",
        "vhet",
        "udist",
        "scaling"
      )
    )
    z$fitControl <- .sfa_meta_controls(
      .sfa_control_args(z$fitControl, warn = TRUE),
      allowed,
      "metaControl$fitControl"
    )
    z$initialization <- .sfa_choice(
      z$initialization,
      c("auto", "single"),
      "metaControl$initialization"
    )
    z$pilotIter <- .sfa_number(
      z$pilotIter,
      "metaControl$pilotIter",
      1,
      integer = TRUE
    )
    z$boundaryIter <- .sfa_number(
      z$boundaryIter,
      "metaControl$boundaryIter",
      1,
      integer = TRUE
    )
    if (
      !is.numeric(z$noiseFractions) ||
        !is.null(dim(z$noiseFractions)) ||
        !length(z$noiseFractions) ||
        any(!is.finite(z$noiseFractions)) ||
        any(z$noiseFractions <= 0 | z$noiseFractions >= 1) ||
        anyDuplicated(z$noiseFractions)
    ) {
      stop(
        "metaControl$noiseFractions must contain distinct variance fractions strictly between zero and one.",
        call. = FALSE
      )
    }
    for (nm in c("boundaryTol", "degeneracyTol")) {
      .sfa_number(z[[nm]], paste0("metaControl$", nm), 0, 1, strict = TRUE)
      if (z[[nm]] >= 1) {
        stop("metaControl$", nm, " must be smaller than one.", call. = FALSE)
      }
    }
  }
  z
}

# Validate a supplied counterfactual correlation matrix ----------
.sfa_meta_correlation <- function(control, groups) {
  K <- length(groups)
  R <- diag(K)
  if (control$dependence == "equicorrelated") {
    if (control$rho <= -1 / (K - 1) || control$rho >= 1) {
      stop("Equicorrelation must satisfy -1/(K-1) < rho < 1.", call. = FALSE)
    }
    R[] <- control$rho
    diag(R) <- 1
  } else if (control$dependence == "matrix") {
    R <- control$correlation
    if (
      !is.matrix(R) ||
        !is.numeric(R) ||
        !identical(dim(R), c(K, K)) ||
        any(!is.finite(R)) ||
        is.null(rownames(R)) ||
        is.null(colnames(R)) ||
        anyDuplicated(rownames(R)) ||
        anyDuplicated(colnames(R)) ||
        !setequal(rownames(R), groups) ||
        !setequal(colnames(R), groups)
    ) {
      stop(
        "The correlation matrix must be finite and named by all groups.",
        call. = FALSE
      )
    }
    R <- R[groups, groups, drop = FALSE]
    if (max(abs(R - t(R))) > 1e-10 || max(abs(diag(R) - 1)) > 1e-10) {
      stop(
        "The correlation matrix must be symmetric with unit diagonal.",
        call. = FALSE
      )
    }
    if (inherits(try(chol(R), silent = TRUE), "try-error")) {
      stop(
        paste0(
          "The correlation matrix must be positive definite; ",
          "singular endpoints are unsupported."
        ),
        call. = FALSE
      )
    }
  }
  dimnames(R) <- list(groups, groups)
  R
}

# Preserve the caller's random-number state ----------
.sfa_meta_rng <- function(seed, fun) {
  .sfa_lcm_rng(seed, fun())
}


# 1.1 Aligned model matrices and row-specific parameters ----------

# Rebuild selected equation matrices ----------
.sfa_meta_matrices <- function(
  fit,
  data,
  wanted = c("Xvar", "uHvar", "vHvar", "muHvar")
) {
  info <- fit$modelInfo
  wanted <- intersect(wanted, names(info$rhs))
  form <- stats::formula(
    fit$formula,
    lhs = 0,
    rhs = unname(info$rhs[wanted]),
    collapse = TRUE
  )
  tt <- .sfa_prediction_terms(form, info$terms)
  missing <- setdiff(.sfa_required(tt, info$rawnames), names(data))
  if (length(missing)) {
    stop(
      "Missing prediction variables: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  mf <- stats::model.frame(
    tt,
    data,
    na.action = stats::na.pass,
    xlev = info$xlevels[intersect(
      names(info$xlevels),
      vapply(as.list(attr(tt, "variables"))[-1L], .sfa_terms_key, "")
    )]
  )
  if (!all(.sfa_complete(mf))) {
    stop(
      "Prediction equations contain missing or nonfinite values.",
      call. = FALSE
    )
  }
  out <- lapply(wanted, function(nm) {
    M <- stats::model.matrix(
      fit$formula,
      mf,
      rhs = info$rhs[[nm]],
      contrasts.arg = info$contrasts[[nm]]
    )
    if (!identical(colnames(M), info$columns[[nm]])) {
      stop(
        "Prediction columns differ from the fitted ",
        nm,
        " equation.",
        call. = FALSE
      )
    }
    M
  })
  stats::setNames(out, wanted)
}

# Recover prediction-scale parameters ----------
.sfa_meta_view <- function(fit, data) {
  view <- .sfa_report_views(fit)[[1L]]
  view$matrices <- .sfa_meta_matrices(fit, data)
  view$rows <- seq_len(nrow(data))
  view
}

# Extract row-specific prior and noise parameters ----------
.sfa_meta_drivers <- function(view) {
  p <- view$par
  i <- view$index
  M <- view$matrices
  if (length(i$tau)) {
    h <- exp(drop(M$uHvar[, -1L, drop = FALSE] %*% p[i$scale]))
    su <- exp(p[i$cu] / 2) * h
    mu <- p[i$tau] * h
  } else {
    su <- exp(drop(M$uHvar %*% p[i$scale]) / 2)
    mu <- if (length(i$location)) {
      drop(M$muHvar %*% p[i$location])
    } else {
      rep(0, length(su))
    }
  }
  sv <- exp(drop(M$vHvar %*% p[i$noise]) / 2)
  shape <- stats::setNames(exp(p[i$shape]), sub("^log_", "", view$spec$shape))
  if (any(!is.finite(c(su, sv, mu, shape))) || any(su <= 0) || any(sv <= 0)) {
    stop(
      "Prediction requires finite location/shape parameters and positive finite scales.",
      call. = FALSE
    )
  }
  list(family = view$spec$name, su = su, mu = mu, sv = sv, shape = shape)
}

# Select a single observation's prior parameters ----------
.sfa_meta_driver_row <- function(x, i) {
  x$su <- x$su[i]
  x$mu <- x$mu[i]
  x$sv <- x$sv[i]
  x
}


# 1.2 Prediction data, group curves and frozen designs ----------
# Validate retained or supplied prediction data ----------
.sfa_meta_data <- function(
  object,
  newData = NULL,
  response = FALSE,
  group = TRUE
) {
  .sfa_meta_require_current(object)
  data <- newData %||% object$modelData
  if (!is.data.frame(data) || !nrow(data)) {
    stop("Prediction data must be a nonempty data frame.", call. = FALSE)
  }
  label <- if (object$groupName %in% names(data)) {
    as.character(data[[object$groupName]])
  } else {
    rep(NA_character_, nrow(data))
  }
  if (group && (anyNA(label) || any(!label %in% object$groupNames))) {
    stop("Prediction requires nonmissing fitted group labels.", call. = FALSE)
  }
  y <- NULL
  if (response) {
    f <- object$formula
    f[[3L]] <- 1
    missing <- setdiff(all.vars(f), names(data))
    if (length(missing)) {
      stop(
        "Conditional prediction requires response variables: ",
        paste(missing, collapse = ", "),
        call. = FALSE
      )
    }
    mf <- stats::model.frame(f, data, na.action = stats::na.pass)
    y <- stats::model.response(mf, "numeric")
    if (length(y) != nrow(data) || any(!is.finite(y))) {
      stop(
        "Conditional prediction requires finite observed responses.",
        call. = FALSE
      )
    }
  }
  list(data = data, group = label, y = y)
}

# Evaluate own-group or counterfactual frontiers ----------
.sfa_meta_group_predictions <- function(
  object,
  data,
  labels,
  all = FALSE,
  drivers = TRUE
) {
  N <- nrow(data)
  K <- length(object$groups)
  m <- sv <- matrix(
    NA_real_,
    N,
    K,
    dimnames = list(rownames(data), object$groupNames)
  )
  views <- prior <- vector("list", K)
  for (g in seq_len(K)) {
    at <- if (all) seq_len(N) else which(labels == object$groupNames[g])
    if (!length(at)) {
      next
    }
    if (!drivers) {
      X <- .sfa_meta_matrices(
        object$groups[[g]],
        data[at, , drop = FALSE],
        "Xvar"
      )$Xvar
      m[at, g] <- drop(X %*% stats::coef(object$groups[[g]])[seq_len(ncol(X))])
      next
    }
    v <- .sfa_meta_view(object$groups[[g]], data[at, , drop = FALSE])
    d <- .sfa_meta_drivers(v)
    m[at, g] <- drop(v$matrices$Xvar %*% v$par[v$index$frontier])
    sv[at, g] <- d$sv
    views[[g]] <- v
    prior[[g]] <- d
  }
  list(frontier = m, sv = sv, views = views, drivers = prior)
}

# Construct a common meta design with frozen contrasts ----------
.sfa_meta_design <- function(form, data, trained = NULL) {
  tt <- if (is.null(trained)) {
    stats::terms(form)
  } else {
    .sfa_prediction_terms(form, trained$terms)
  }
  required <- if (is.null(trained)) {
    all.vars(tt)
  } else {
    .sfa_required(tt, trained$rawnames %||% all.vars(tt))
  }
  missing <- setdiff(required, names(data))
  if (length(missing)) {
    stop(
      "Missing meta prediction variables: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  mf <- stats::model.frame(
    tt,
    data,
    na.action = stats::na.pass,
    xlev = if (!is.null(trained)) trained$xlevels else NULL
  )
  if (!all(.sfa_complete(mf))) {
    stop(
      "The meta equation contains missing or nonfinite values.",
      call. = FALSE
    )
  }
  X <- stats::model.matrix(
    tt,
    mf,
    contrasts.arg = if (!is.null(trained)) trained$contrasts else NULL
  )
  if (!is.null(trained) && !identical(colnames(X), trained$columns)) {
    stop(
      "The meta prediction design differs from its fitted design.",
      call. = FALSE
    )
  }
  list(
    X = X,
    terms = attr(mf, "terms"),
    xlevels = stats::.getXlevels(tt, mf),
    columns = colnames(X),
    contrasts = attr(X, "contrasts"),
    rawnames = names(data)
  )
}

# Flag marginal numeric-range extrapolation ----------
.sfa_meta_support <- function(object, data) {
  out <- matrix(
    FALSE,
    nrow(data),
    length(object$groups),
    dimnames = list(rownames(data), object$groupNames)
  )
  for (g in object$groupNames) {
    fit <- object$groups[[g]]
    rhs <- stats::formula(
      fit$formula,
      lhs = 0,
      rhs = seq_along(fit$modelInfo$rhs),
      collapse = TRUE
    )
    variables <- intersect(all.vars(rhs), names(data))
    variables <- variables[vapply(
      data[variables],
      function(x) is.numeric(x) && is.null(dim(x)),
      logical(1)
    )]
    train <- fit$modelData[fit$dataTable$weights > 0, , drop = FALSE]
    for (v in variables) {
      if (!v %in% names(train)) {
        next
      }
      bounds <- range(train[[v]], finite = TRUE)
      out[, g] <- out[, g] | data[[v]] < bounds[1] | data[[v]] > bounds[2]
    }
  }
  out
}

# Hold the modeled response fixed ----------
.sfa_meta_fixed_response <- function(object, data) {
  prep <- .sfa_meta_data(object, data, response = TRUE)
  reserved <- ".sfa_meta_fixed_y"
  if (reserved %in% names(data)) {
    stop("Reserved partial-effect column is present.", call. = FALSE)
  }
  data[[reserved]] <- prep$y
  object$formula[[2L]] <- as.name(reserved)
  for (g in object$groupNames) {
    fit <- object$groups[[g]]
    response <- stats::formula(fit$formula, lhs = 1, rhs = 1)
    response[[3L]] <- 1
    train_y <- stats::model.response(
      stats::model.frame(response, fit$modelData, na.action = stats::na.pass),
      "numeric"
    )
    fit$modelData[[reserved]] <- train_y
    fit$dataTable[[reserved]] <- train_y
    ff <- fit$formula
    ff[[2L]] <- as.name(reserved)
    class(ff) <- "formula"
    attr(ff, "lhs") <- attr(ff, "rhs") <- NULL
    fit$formula <- Formula::Formula(ff)
    trained <- fit$modelInfo$terms
    vv <- attr(trained, "variables")
    pv <- attr(trained, "predvars")
    vv[[2L]] <- as.name(reserved)
    if (!is.null(pv)) {
      pv[[2L]] <- as.name(reserved)
    }
    attr(trained, "variables") <- vv
    attr(trained, "predvars") <- pv
    fit$modelInfo$terms <- trained
    fit$modelInfo$rawnames <- union(fit$modelInfo$rawnames, reserved)
    object$groups[[g]] <- fit
  }
  list(object = object, data = data)
}

# Detect fitted row-local equations ----------
.sfa_meta_effect_local <- function(object) {
  fits <- c(
    object$groups,
    if (object$approach == "huang") list(object$meta$fit)
  )
  safe <- vapply(
    fits,
    function(f) {
      builder <- .pe_builder(
        f$formula,
        f$modelInfo,
        f$modelData,
        names(f$modelInfo$rhs)
      )
      builder$row_local
    },
    logical(1)
  )
  if (object$approach == "battese") {
    safe <- c(
      safe,
      .pe_safe_calls(
        object$meta$design$terms,
        environment(object$metaControl$formula)
      )$row_local
    )
  }
  all(safe)
}


# 1.3 Stage selection, score blocks and evaluation controls ----------

# Reject unused arguments in stage-specific reporting ----------
.sfa_meta_unused <- function(...) {
  x <- list(...)
  if (length(x)) {
    stop(
      "Unused metafrontier arguments: ",
      paste(names(x), collapse = ", "),
      call. = FALSE
    )
  }
}

# Assemble block-diagonal group scores ----------
.sfa_meta_score_blocks <- function(object, bread = FALSE) {
  pars <- coef(object)
  names <- unlist(
    lapply(names(pars), function(g) {
      paste0("group[", g, "]::", names(pars[[g]]))
    }),
    use.names = FALSE
  )
  out <- if (bread) {
    matrix(0, length(names), length(names), dimnames = list(names, names))
  } else {
    matrix(
      0,
      nrow(object$modelData),
      length(names),
      dimnames = list(rownames(object$modelData), names)
    )
  }
  offset <- 0L
  for (g in object$groupNames) {
    ix <- offset + seq_along(pars[[g]])
    offset <- max(ix)
    at <- which(as.character(object$modelData[[object$groupName]]) == g)
    if (bread) {
      out[ix, ix] <- sandwich::bread(object$groups[[g]]) *
        nrow(object$modelData) /
        nrow(object$groups[[g]]$dataTable)
    } else {
      out[at, ix] <- sandwich::estfun(object$groups[[g]])
    }
  }
  out
}

# Select a fitted stage without positional or interactive menus ----------
.sfa_meta_stage <- function(object, stage, group = NULL) {
  .sfa_meta_require_current(object)
  stage <- match.arg(stage, c("groups", "meta"))
  if (stage == "meta") {
    if (!is.null(group)) {
      stop("'group' applies only to the group stage.", call. = FALSE)
    }
    if (object$approach != "huang") {
      stop("Only Huang has a fitted meta likelihood stage.", call. = FALSE)
    }
    return(object$meta$fit)
  }
  if (
    is.null(group) ||
      length(group) != 1L ||
      !as.character(group) %in% object$groupNames
  ) {
    stop("Select one fitted group label explicitly.", call. = FALSE)
  }
  object$groups[[as.character(group)]]
}

# Merge evaluation overrides ----------
.sfa_meta_evaluation_control <- function(object, overrides) {
  base <- object$metaControl
  if (
    !is.null(overrides$dependence) && overrides$dependence != base$dependence
  ) {
    base$rho <- NULL
    base$correlation <- NULL
  }
  .sfa_meta_control(
    utils::modifyList(base, overrides),
    "amsler",
    object$formula
  )
}


# ==============================================================================
# 2. Deterministic and stochastic metafrontier estimation ----------
# ==============================================================================

# Solve and verify a finite-sample deterministic envelope ----------
.sfa_meta_battese <- function(object) {
  control <- object$metaControl
  data <- object$modelData
  design <- .sfa_meta_design(control$formula, data)
  X <- design$X
  keep <- object$fitWeights > 0
  if (qr(X[keep, , drop = FALSE])$rank != ncol(X)) {
    stop(
      "The positive-weight meta design must have full column rank.",
      call. = FALSE
    )
  }
  labels <- as.character(data[[object$groupName]])
  p <- .sfa_meta_group_predictions(
    object,
    data,
    labels,
    all = control$envelope == "all_groups",
    drivers = FALSE
  )
  own <- p$frontier[cbind(
    seq_len(nrow(data)),
    match(labels, object$groupNames)
  )]
  if (control$envelope == "observed") {
    A <- object$S * X
    b <- object$S * own
  } else {
    A <- object$S *
      X[rep(seq_len(nrow(X)), length(object$groups)), , drop = FALSE]
    b <- object$S * as.vector(p$frontier)
  }
  # All retained rows constrain the envelope, including zero-objective-weight
  # rows.
  if (control$criterion == "lp") {
    if (!requireNamespace("lpSolveAPI", quietly = TRUE)) {
      stop("Battese LP requires lpSolveAPI.", call. = FALSE)
    }
    lp <- lpSolveAPI::make.lp(nrow(A), ncol(A))
    for (j in seq_len(ncol(A))) {
      lpSolveAPI::set.column(lp, j, A[, j])
    }
    lpSolveAPI::set.objfn(lp, object$S * colSums(X * object$fitWeights))
    lpSolveAPI::set.rhs(lp, b)
    lpSolveAPI::set.constr.type(lp, rep(">=", length(b)))
    lpSolveAPI::set.bounds(
      lp,
      lower = rep(-Inf, ncol(A)),
      upper = rep(Inf, ncol(A))
    )
    invisible(lpSolveAPI::lp.control(lp, sense = "min"))
    status <- solve(lp)
    if (status != 0L) {
      stop(
        "Metafrontier LP did not find an optimal solution (status ",
        status,
        ").",
        call. = FALSE
      )
    }
    theta <- lpSolveAPI::get.variables(lp)
    iterations <- lpSolveAPI::get.total.iter(lp)
  } else {
    if (!requireNamespace("quadprog", quietly = TRUE)) {
      stop("Battese QP requires quadprog.", call. = FALSE)
    }
    WX <- X * sqrt(object$fitWeights)
    solution <- quadprog::solve.QP(
      2 * crossprod(WX),
      2 * drop(crossprod(X, object$fitWeights * own)),
      t(A),
      b
    )
    theta <- solution$solution
    status <- 0L
    iterations <- solution$iterations
  }
  names(theta) <- colnames(X)
  slack <- drop(A %*% theta) - b
  scale <- pmax(1, abs(b), abs(drop(A %*% theta)))
  if (any(!is.finite(theta)) || any(slack < -control$solverTolerance * scale)) {
    stop(
      "The metafrontier solution failed its envelope feasibility check.",
      call. = FALSE
    )
  }
  gap <- object$S * (drop(X %*% theta) - own)
  list(
    coefficients = theta,
    design = design,
    ownFrontier = own,
    fitted = drop(X %*% theta),
    slack = slack,
    status = status,
    iterations = iterations,
    active = which(abs(slack) <= control$solverTolerance * scale),
    maxViolation = max(0, -min(slack / scale)),
    objective = sum(
      object$fitWeights * if (control$criterion == "lp") gap else gap^2
    ),
    criterion = control$criterion,
    envelope = control$envelope,
    covariance = NULL
  )
}

# Fit Huang's generated-response frontier ----------
.sfa_meta_huang <- function(object) {
  control <- .sfa_meta_control(object$metaControl, "huang", object$formula)
  data <- object$modelData
  label <- as.character(data[[object$groupName]])
  p <- .sfa_meta_group_predictions(object, data, label, drivers = FALSE)
  own <- p$frontier[cbind(seq_len(nrow(data)), match(label, object$groupNames))]
  if (".sfa_meta_response" %in% names(data)) {
    stop("Reserved column '.sfa_meta_response' is present.", call. = FALSE)
  }
  data$.sfa_meta_response <- own
  form <- stats::as.formula(
    call("~", as.name(".sfa_meta_response"), control$formula[[2L]]),
    env = environment(control$formula)
  )
  args <- c(
    list(
      formula = form,
      muhet = control$muhet,
      uhet = control$uhet,
      vhet = control$vhet,
      udist = control$udist,
      scaling = control$scaling,
      data = data,
      weights = object$fitWeights,
      wscale = FALSE,
      S = object$S,
      logDepVar = object$logDepVar
    ),
    .sfa_fit_merge(object$commonControl, control$fitControl)
  )
  context <- .sfa_huang_context(args, control)
  limit <- .sfa_huang_limit(context)
  supplied <- !is.null(args$start)
  automatic <- !supplied && identical(control$initialization, "auto")
  initialization <- list(
    method = if (supplied) "user-supplied start" else control$initialization,
    automatic = automatic,
    selected = NA_integer_,
    pilots = NULL,
    notes = character(),
    finalRefitSkipped = FALSE
  )
  warn <- args$control$warn_nonconvergence %||% TRUE
  finalArgs <- args
  finalArgs$control$warn_nonconvergence <- FALSE
  retained <- NULL
  failedFinal <- FALSE
  if (automatic) {
    moment <- .sfa_huang_moment_start(context)
    starts <- if (is.null(moment$par)) list() else list(moment = moment$par)
    for (fraction in control$noiseFractions) {
      starts[[paste0("noise_variance_", fraction)]] <-
        .sfa_huang_variance_start(context, fraction)
    }
    if (context$spec$name == "tnormal") {
      for (eta in c(-2, 2)) {
        starts[[paste0("tnormal_eta_", eta)]] <- .sfa_huang_tn_start(
          context,
          eta
        )
      }
      starts <- c(starts, .sfa_huang_tn_limit_starts(context, limit))
    }
    envelope <- .sfa_huang_envelope_start(context, limit)
    if (!is.null(envelope)) {
      starts$envelope <- envelope
    }
    pilotArgs <- .sfa_huang_pilot_args(
      args,
      control$pilotIter,
      length(context$labels)
    )
    starts <- lapply(
      starts,
      .sfa_huang_project,
      control = pilotArgs$optimSequence[[1L]]$control
    )
    starts <- starts[!duplicated(lapply(starts, as.numeric))]
    fits <- attempts <- vector("list", length(starts))
    for (j in seq_along(starts)) {
      trial <- pilotArgs
      trial$start <- .sfa_huang_project(
        starts[[j]],
        trial$optimSequence[[1L]]$control
      )
      if (isTRUE(args$printInfo)) {
        message(
          "Huang initialization pilot ",
          j,
          "/",
          length(starts),
          ": ",
          names(starts)[j]
        )
      }
      attempts[[j]] <- .sfa_huang_attempt(trial)
      fits[j] <- list(attempts[[j]]$fit)
    }
    good <- which(vapply(
      fits,
      function(f) !is.null(f) && is.finite(f$mlLoglik),
      logical(1)
    ))
    if (!length(good)) {
      stop(
        "Every Huang initialization pilot failed: ",
        paste(
          unique(vapply(
            attempts,
            function(a) a$error %||% "nonfinite likelihood",
            ""
          )),
          collapse = "; "
        ),
        call. = FALSE
      )
    }
    reference <- .sfa_huang_reference(fits[[good[1L]]], context)
    on.exit(reference$free(), add = TRUE)
    values <- rep(-Inf, length(starts))
    for (j in good) {
      values[j] <- tryCatch(
        reference$value(coef(fits[[j]])),
        error = function(e) -Inf
      )
    }
    if (!any(is.finite(values))) {
      stop(
        "No Huang pilot has a finite value on the common fitted rule.",
        call. = FALSE
      )
    }
    selected <- which.max(values)
    noise <- vapply(
      fits,
      function(f) {
        if (is.null(f)) {
          NA_real_
        } else {
          .sfa_huang_noise(f, context, control$boundaryTol)$ratio
        }
      },
      numeric(1)
    )
    initialization <- c(
      initialization,
      list(
        starts = do.call(rbind, starts),
        pilotCoefficients = do.call(
          rbind,
          lapply(fits, function(f) {
            if (is.null(f)) rep(NA_real_, length(context$labels)) else coef(f)
          })
        ),
        referenceRule = reference$rule,
        referenceIntInfo = reference$intInfo,
        conditions = lapply(attempts, function(a) {
          list(error = a$error, warnings = a$warnings)
        })
      )
    )
    initialization$method <- "weighted variance-allocation pilots"
    initialization$selected <- selected
    initialization$notes <- moment$notes
    initialization$pilotIter <- control$pilotIter
    dimnames(initialization$pilotCoefficients) <- list(
      names(starts),
      context$labels
    )
    initialization$pilots <- data.frame(
      start = names(starts),
      logLik = values,
      noiseRatio = noise,
      KKT1 = vapply(
        fits,
        function(f) {
          if (is.null(f)) NA else f$convergenceDiagnostics$kkt1 %||% NA
        },
        logical(1)
      ),
      KKT2 = vapply(
        fits,
        function(f) {
          if (is.null(f)) NA else f$convergenceDiagnostics$kkt2 %||% NA
        },
        logical(1)
      ),
      checked = vapply(
        fits,
        function(f) !is.null(f) && isTRUE(f$convergenceDiagnostics$success),
        logical(1)
      ),
      backendSuccess = vapply(
        fits,
        function(f) {
          !is.null(f) && isTRUE(f$convergenceDiagnostics$backend_success)
        },
        logical(1)
      )
    )
    near <- is.finite(noise[good]) & noise[good] <= control$boundaryTol
    compatible <- isTRUE(limit$available) &&
      all(abs(values[good] - limit$logLik) / sum(context$w) <= 1e-6)
    # Do not spend a full sequence chasing a numerically unresolved endpoint.
    # This is a boundary diagnostic stop, never an interior convergence claim.
    stopAtLimit <- isTRUE(limit$stopEligible) &&
      length(good) == length(starts) &&
      all(near) &&
      compatible &&
      all(is.finite(values[good]))
    if (stopAtLimit) {
      retained <- fits[[selected]]
      initialization$finalRefitSkipped <- TRUE
    } else {
      finalArgs$start <- .sfa_huang_project(
        coef(fits[[selected]]),
        pilotArgs$optimSequence[[1L]]$control
      )
      initialization$finalStart <- finalArgs$start
      retained <- fits[[selected]]
    }
  }
  message("Huang generated-response frontier")
  finalConditions <- character()
  if (is.null(retained) || !isTRUE(initialization$finalRefitSkipped)) {
    attempt <- .sfa_huang_attempt(finalArgs, quiet = FALSE)
    finalConditions <- attempt$warnings
    if (is.null(attempt$fit)) {
      if (is.null(retained)) {
        stop("Huang second stage: ", attempt$error, call. = FALSE)
      }
      failedFinal <- TRUE
      initialization$finalError <- attempt$error
    } else if (automatic) {
      value <- tryCatch(
        reference$value(coef(attempt$fit)),
        error = function(e) -Inf
      )
      tolerance <- 1e-8 *
        sum(context$w) +
        1e-10 * abs(values[initialization$selected])
      if (
        !is.finite(value) || value < values[initialization$selected] - tolerance
      ) {
        failedFinal <- TRUE
        initialization$finalError <- "The final refit reduced the likelihood on the common fitted rule."
        initialization$discardedFinalLogLik <- value
      } else {
        retained <- attempt$fit
      }
    } else {
      retained <- attempt$fit
    }
  }
  fit <- retained
  fit$likelihoodRole <- "huang_generated_response"
  noise <- .sfa_huang_noise(fit, context, control$boundaryTol)
  compatible <- isTRUE(limit$available) &&
    abs(fit$mlLoglik - limit$logLik) / sum(context$w) <= 1e-6
  referenceGap <- if (isTRUE(limit$available)) {
    (limit$logLik - fit$mlLoglik) / sum(context$w)
  } else {
    NA_real_
  }
  dominated <- is.finite(referenceGap) && referenceGap > 1e-6
  optimizer <- isTRUE(fit$convergenceDiagnostics$success)
  information <- isTRUE(fit$convergenceDiagnostics$information_valid)
  shape <- .sfa_huang_tn_diagnostics(fit, context)
  ridge <- isTRUE(shape$gaussianLocationRidge)
  active <- any(
    c(
      fit$convergenceDiagnostics$active_lower,
      fit$convergenceDiagnostics$active_upper
    ),
    na.rm = TRUE
  )
  status <- if (failedFinal) {
    "final_refit_failed"
  } else if (noise$nearZero) {
    if (compatible) "near_zero_noise_limit" else "near_zero_noise"
  } else if (ridge) {
    "tnormal_gaussian_ridge"
  } else if (dominated) {
    "zero_noise_reference_dominates"
  } else if (isTRUE(shape$exponentialLike) && !information) {
    "tnormal_shape_not_identified"
  } else if (!optimizer) {
    "optimizer_not_verified"
  } else if (active) {
    "constrained_converged"
  } else if (!information) {
    "information_not_verified"
  } else {
    "interior_converged"
  }
  regular <- optimizer &&
    information &&
    !active &&
    !noise$nearZero &&
    !failedFinal &&
    !ridge &&
    !dominated
  note <- switch(
    status,
    near_zero_noise_limit = paste0(
      "Near-zero noise agrees with the separate zero-noise reference; no regular finite-noise optimum is verified.",
      if (context$spec$name == "tnormal") {
        " The numerical truncated-normal shape profile does not establish a global maximum."
      } else {
        ""
      }
    ),
    near_zero_noise = "Noise is small relative to composed-residual variation; regular interior inference is not established.",
    final_refit_failed = "The final sequence failed; the best finite pilot is retained for diagnosis only.",
    optimizer_not_verified = "The final optimizer/KKT checks did not verify an interior optimum.",
    constrained_converged = "Constrained optimizer/KKT checks passed with active bounds; regular interior inference is not established.",
    information_not_verified = "Optimizer/KKT checks passed, but full observed information is not verified for regular interior inference.",
    tnormal_gaussian_ridge = "Truncated-normal normalization is numerically saturated and location overlaps the frontier; a finite gap location is not identified along the Gaussian ridge.",
    tnormal_shape_not_identified = "Truncated-normal gaps are numerically exponential-like and full parent-parameter information is not verified.",
    zero_noise_reference_dominates = "A feasible zero-noise reference exceeds the fitted criterion; the checked local solution is not a verified overall maximum.",
    interior_converged = "The fitted stage passed optimizer/KKT and noise-ratio checks."
  )
  diagnostics <- list(
    status = status,
    backendSuccess = isTRUE(fit$convergenceDiagnostics$backend_success),
    checkedConvergence = optimizer,
    informationValid = information,
    activeBounds = active,
    regularInterior = regular,
    nearZeroNoise = noise$nearZero,
    noiseRatio = noise$ratio,
    boundaryTol = control$boundaryTol,
    residualSD = noise$residualSD,
    referenceRMS = noise$referenceRMS,
    minimumNoiseRatio = noise$minimumRatio,
    nearZeroRows = noise$nearZeroRows,
    zeroNoiseCompatible = compatible,
    zeroNoiseReferenceGapPerWeight = referenceGap,
    zeroNoiseReferenceDominates = dominated,
    truncatedNormal = shape,
    note = note,
    finalRefitSkipped = isTRUE(initialization$finalRefitSkipped),
    finalRefitFailed = failedFinal,
    numericalConditions = finalConditions
  )
  # The sandwich sensitivity uses observed curvature even when fitted SEs use
  # OPG.
  B <- if (identical(fit$hessianType, "Analytic Hessian")) {
    fit$invHessian
  } else if (all(is.finite(fit$hessianAD))) {
    invHess_fun(fit$hessianAD)
  } else {
    matrix(NA_real_, fit$nParm, fit$nParm)
  }
  scores <- fit$gradL_OBS %||% sandwich::estfun(fit)
  paper <- B %*% crossprod(scores) %*% t(B)
  dimnames(paper) <- rep(list(names(coef(fit))), 2L)
  if (warn && !regular) {
    warning(
      "Huang second stage: ",
      note,
      " Inspect meta$diagnostics and meta$initialization.",
      call. = FALSE
    )
  }
  if (length(finalConditions) && !noise$nearZero) {
    for (note in unique(finalConditions)) {
      warning("Huang second stage: ", note, call. = FALSE)
    }
  }
  list(
    fit = fit,
    ownFrontier = own,
    paperSandwich = paper,
    diagnostics = diagnostics,
    initialization = initialization,
    zeroNoiseReference = limit,
    covarianceScope = "Conditional second-stage information; excludes first-stage estimation uncertainty."
  )
}


# ==============================================================================
# 3. Huang initialization and common boundary diagnostics ----------
# ==============================================================================

# Prepare aligned Huang designs and scale-aware residual diagnostics ----------
.sfa_huang_context <- function(args, control) {
  spec <- .sfacross_family(args$udist, args$scaling)
  for (nm in c("muhet", "uhet", "vhet")) {
    form <- args[[nm]]
    if (
      !inherits(form, "formula") ||
        !identical(as.integer(length(Formula::Formula(form))), c(0L, 1L)) ||
        attr(stats::terms(form), "intercept") != 1L
    ) {
      stop(
        "Huang ",
        nm,
        " must be a one-sided formula containing an intercept.",
        call. = FALSE
      )
    }
    if (length(attr(stats::terms(form), "offset"))) {
      stop("Offsets are not supported in Huang ", nm, ".", call. = FALSE)
    }
    args[[nm]] <- stats::formula(stats::terms(form, data = args$data))
  }
  if (!spec$location && length(attr(stats::terms(args$muhet), "term.labels"))) {
    stop(
      "Huang muhet is available only for truncated-normal, folded-normal and lognormal gaps.",
      call. = FALSE
    )
  }
  Form <- if (spec$location) {
    Formula::as.Formula(args$formula, args$muhet, args$uhet, args$vhet)
  } else {
    Formula::as.Formula(args$formula, args$uhet, args$vhet)
  }
  mf <- stats::model.frame(
    Form,
    args$data,
    na.action = stats::na.pass,
    drop.unused.levels = TRUE
  )
  if (!all(.sfa_complete(mf))) {
    stop("Huang equations contain nonfinite model values.", call. = FALSE)
  }
  wanted <- if (spec$location) {
    c("Xvar", "muHvar", "uHvar", "vHvar")
  } else {
    c("Xvar", "uHvar", "vHvar")
  }
  M <- stats::setNames(
    lapply(seq_along(wanted), function(j) {
      stats::model.matrix(Form, mf, rhs = j)
    }),
    wanted
  )
  w <- as.numeric(args$weights)
  y <- as.numeric(stats::model.response(mf))
  positive <- w > 0
  for (nm in names(M)) {
    if (qr(M[[nm]][positive, , drop = FALSE])$rank < ncol(M[[nm]])) {
      stop(
        "The positive-weight Huang ",
        nm,
        " design is rank deficient.",
        call. = FALSE
      )
    }
  }
  if (
    args$scaling &&
      (ncol(M$uHvar) < 2L || !isTRUE(all.equal(M$muHvar, M$uHvar)))
  ) {
    stop(
      "Huang scaling requires identical location/scale designs with a non-intercept driver.",
      call. = FALSE
    )
  }
  ols <- stats::lm.wfit(M$Xvar, y, w)
  wn <- w / sum(w)
  r <- as.numeric(ols$residuals)
  residualRMS <- sqrt(sum(wn * r^2))
  spread <- sqrt(sum(wn * (y - sum(wn * y))^2))
  roundoff <- 64 * .Machine$double.eps * max(abs(y), .Machine$double.xmin)
  threshold <- max(control$degeneracyTol * spread, roundoff)
  if (!is.finite(residualRMS) || residualRMS <= threshold) {
    stop(
      "The Huang generated response is numerically spanned by the meta design. ",
      paste0(
        "Gap and noise scales have no usable residual variation; ",
        "simplify the meta equation "
      ),
      paste0(
        "or use a deterministic envelope. ",
        "See metaControl$degeneracyTol."
      ),
      call. = FALSE
    )
  }
  variance <- sum(wn * (r - sum(wn * r))^2)
  if (!is.finite(variance) || variance <= 0) {
    stop("Huang residual variance is not usable.", call. = FALSE)
  }
  labels <- .sfa_parameter_names(M, spec, args$scaling)
  cursor <- 0L
  take <- function(n) {
    at <- cursor + seq_len(n)
    cursor <<- cursor + n
    at
  }
  ix <- list(frontier = take(ncol(M$Xvar)))
  if (args$scaling) {
    ix$scale <- take(ncol(M$uHvar) - 1L)
    ix$tau <- take(1L)
    ix$cu <- take(1L)
  } else {
    if (spec$location) {
      ix$location <- take(ncol(M$muHvar))
    }
    ix$scale <- take(ncol(M$uHvar))
  }
  ix$noise <- take(ncol(M$vHvar))
  ix$shape <- take(length(spec$shape))
  if (length(labels) >= sum(positive)) {
    stop(
      "The Huang stage needs more positive-weight rows than parameters.",
      call. = FALSE
    )
  }
  bounded <- any(vapply(
    args$optimSequence %||% list(),
    function(stage) {
      any(is.finite(c(stage$control$lower, stage$control$upper)))
    },
    logical(1)
  ))
  combinedRMS <- NULL
  if (spec$name == "tnormal" && !args$scaling) {
    combined <- stats::lm.wfit(cbind(M$Xvar, M$muHvar), y, w)
    combinedRMS <- sqrt(sum(wn * combined$residuals^2))
    if (!bounded && combinedRMS <= threshold) {
      stop(
        "The Huang generated response is numerically spanned by the combined frontier and truncated-normal location designs. ",
        "Their common intercept permits positive gaps while both variances vanish; ",
        "the unconstrained Gaussian location limit has no finite likelihood maximum. ",
        "Simplify the location or meta equation.",
        call. = FALSE
      )
    }
  }
  list(
    spec = spec,
    M = M,
    w = w,
    wn = wn,
    y = y,
    positive = positive,
    ols = ols,
    variance = variance,
    residualRMS = residualRMS,
    responseSpread = spread,
    index = ix,
    labels = labels,
    scaling = args$scaling,
    S = args$S,
    degeneracyThreshold = threshold,
    logPBounds = args$control$log_P_bounds %||% c(-20, 20),
    logMuBounds = args$control$log_mu_bounds %||% c(-20, 20),
    hasBounds = bounded,
    tnormalCombinedResidualRMS = combinedRMS,
    boundaryIter = control$boundaryIter %||% 200L
  )
}

# Compute a one-row prior moment at homogeneous trial parameters ----------
.sfa_huang_moments <- function(context, p) {
  M <- lapply(context$M, function(m) m[1L, , drop = FALSE])
  .sfa_report_moments(
    list(spec = context$spec, matrices = M, index = context$index, par = p),
    efficiency = FALSE
  )
}

# Generate variance-based starts using each family's scale ----------
.sfa_huang_variance_start <- function(context, fraction) {
  c <- context
  ix <- c$index
  p <- stats::setNames(numeric(length(c$labels)), c$labels)
  p[ix$frontier] <- c$ols$coefficients
  shape <- c$spec$shape
  if (length(shape)) {
    p[ix$shape] <- if (c$spec$name == "gb2") log(c(2, 1, 3)) else 0
  }
  if (c$spec$name == "lognormal") {
    p[ix$scale[1L]] <- log(.5)
  }
  unit <- .sfa_huang_moments(c, p)
  target <- (1 - fraction) * c$variance
  if (c$spec$name == "lognormal") {
    p[ix$location[1L]] <- .5 * (log(target) - log(unit$Varu))
  } else if (c$spec$name == "lindley") {
    f <- function(t) {
      2 *
        t +
        log(1 + 4 * exp(t) + 2 * exp(2 * t)) -
        2 * log1p(exp(t)) -
        log(target)
    }
    logscale <- stats::uniroot(
      f,
      c(.5 * log(target) - log(2), .5 * log(target) + log(2)),
      tol = 1e-12
    )$root
    p[ix$scale[1L]] <- 2 * logscale
  } else {
    at <- if (c$scaling) ix$cu else ix$scale[1L]
    p[at] <- log(target) - log(unit$Varu)
  }
  p[ix$noise[1L]] <- log(fraction * c$variance)
  moments <- .sfa_huang_moments(c, p)
  shift <- stats::lm.wfit(
    c$M$Xvar,
    rep(moments$Eu, length(c$y)),
    c$w
  )$coefficients
  p[ix$frontier] <- p[ix$frontier] + c$S * shift
  if (any(!is.finite(p))) {
    stop("A Huang variance-allocation start is not finite.", call. = FALSE)
  }
  p
}

# Obtain the ordinary family initializer without running an optimizer ----------
.sfa_huang_moment_start <- function(context) {
  c <- context
  M <- c$M
  at <- c$positive
  args <- c(
    list(
      olsObj = c$ols$coefficients,
      epsiRes = c$ols$residuals[at],
      nXvar = ncol(M$Xvar),
      nuZUvar = ncol(M$uHvar),
      nvZVvar = ncol(M$vHvar),
      S = c$S,
      Yvar = c$y[at],
      wHvar = c$w[at]
    ),
    lapply(M, function(m) m[at, , drop = FALSE])
  )
  if (c$spec$location) {
    args$nmuZUvar <- ncol(M$muHvar)
  }
  fun <- get(c$spec$start, mode = "function")
  captured <- .sfa_initial_capture(do.call(
    fun,
    args[intersect(names(args), names(formals(fun)))]
  ))
  p <- captured$value
  if (!is.numeric(p) || length(p) != length(c$labels) || any(!is.finite(p))) {
    p <- NULL
  }
  if (!is.null(p)) {
    p <- stats::setNames(as.numeric(p), c$labels)
  }
  list(par = p, notes = unique(c(captured$notes, captured$error)))
}


# 3.1 Half-normal zero-noise reference ----------

# Compute the half-normal zero-noise reference ----------
.sfa_huang_limit <- function(context) {
  if (context$spec$name == "tnormal") {
    return(.sfa_huang_tn_limit(context))
  }
  c <- context
  X <- c$M$Xvar
  intercept <- which(colnames(X) == "(Intercept)")
  if (
    c$spec$name != "hnormal" ||
      c$scaling ||
      ncol(c$M$uHvar) != 1L ||
      ncol(c$M$vHvar) != 1L ||
      length(intercept) != 1L
  ) {
    return(list(
      available = FALSE,
      reason = "Reference requires a frontier intercept and homoskedastic half-normal gap/noise."
    ))
  }
  if (isTRUE(c$hasBounds)) {
    return(list(
      available = FALSE,
      reason = paste0(
        "Explicit optimizer boxes are present; ",
        "the unconstrained zero-noise reference is not substituted."
      )
    ))
  }
  at <- c$positive
  A <- c$S * X[at, , drop = FALSE]
  b <- c$S * c$y[at]
  result <- tryCatch(
    quadprog::solve.QP(
      2 * crossprod(X * sqrt(c$w)),
      2 * drop(crossprod(X, c$w * c$y)),
      t(A),
      b
    ),
    error = function(e) e
  )
  if (inherits(result, "error")) {
    return(list(available = FALSE, reason = conditionMessage(result)))
  }
  beta <- result$solution
  names(beta) <- colnames(X)
  gaps <- c$S * (drop(X %*% beta) - c$y)
  violation <- max(0, -min(gaps[at])) / max(c$residualRMS, .Machine$double.xmin)
  if (!all(is.finite(beta)) || violation > 1e-7) {
    return(list(
      available = FALSE,
      reason = "Zero-noise envelope failed feasibility checks."
    ))
  }
  correction <- max(0, -min(gaps[at]))
  if (correction > 0) {
    correction <- correction +
      16 * .Machine$double.eps * max(abs(c$y), abs(drop(X %*% beta)))
    beta[intercept] <- beta[intercept] + c$S * correction
    gaps <- c$S * (drop(X %*% beta) - c$y)
  }
  su2 <- sum(c$wn * gaps^2)
  if (!is.finite(su2) || su2 <= 0) {
    return(list(available = FALSE, reason = "Zero-noise scale is degenerate."))
  }
  value <- sum(c$w * (log(2) - .5 * log(2 * pi * su2) - gaps^2 / (2 * su2)))
  # Interior sequences approach this one-sided density limit without fixing
  # noise above zero.
  ratios <- c(1e-2, 1e-4, 1e-6, 1e-8)
  path <- lapply(ratios, function(ratio) {
    sv <- sqrt(c$variance) * ratio
    p <- numeric(length(c$labels))
    p[c$index$frontier] <- beta
    p[c$index$frontier[intercept]] <- p[c$index$frontier[intercept]] +
      c$S * sv * sqrt(-4 * log(ratio))
    shifted <- c$S * (drop(X %*% p[c$index$frontier]) - c$y)
    p[c$index$scale] <- log(sum(c$wn * shifted^2))
    p[c$index$noise] <- 2 * log(sv)
    ll <- sum(chalfnormlike(
      p,
      ncol(X),
      1L,
      1L,
      c$y,
      X,
      c$M$uHvar,
      c$M$vHvar,
      c$w,
      c$S,
      gradient = FALSE
    ))
    data.frame(
      noiseRatio = ratio,
      logLik = ll,
      differencePerWeight = (ll - value) / sum(c$w)
    )
  })
  list(
    available = TRUE,
    kind = "hnormal_exact",
    stopEligible = TRUE,
    beta = beta,
    sigmauSq = su2,
    noiseVariance = 0,
    logLik = value,
    feasibility = max(0, -min(gaps[at])) / c$residualRMS,
    feasibilityCorrection = correction,
    path = do.call(rbind, path),
    scope = "Maximum within the homoskedastic half-normal zero-noise closure, not an upper bound on positive-noise likelihoods."
  )
}

# Add a moderate-noise start from the half-normal envelope ----------
.sfa_huang_envelope_start <- function(context, limit) {
  if (context$spec$name != "hnormal" || !isTRUE(limit$available)) {
    return(NULL)
  }
  c <- context
  ix <- c$index
  p <- .sfa_huang_variance_start(c, .1)
  p[ix$frontier] <- limit$beta
  sv <- .05 * sqrt(c$variance)
  intercept <- which(colnames(c$M$Xvar) == "(Intercept)")
  p[ix$frontier[intercept]] <- p[ix$frontier[intercept]] + c$S * 3 * sv
  gap <- c$S * (drop(c$M$Xvar %*% p[ix$frontier]) - c$y)
  p[ix$scale] <- log(sum(c$wn * gap^2))
  p[ix$noise] <- 2 * log(sv)
  p
}


# 3.2 Pilot fitting, numerical recipes and convergence classification ----------
# Preserve user optimizer stages while limiting initialization pilots ----------
.sfa_huang_pilot_args <- function(args, limit, nParm) {
  args$control$warn_nonconvergence <- FALSE
  args$printInfo <- FALSE
  seq <- .sfa_stage_sequence(
    args$method %||% "bfgs",
    args$itermax %||% 2000,
    args$optimSequence,
    args$control$parscale,
    args$control$parscale_method,
    nParm
  )
  for (j in seq_along(seq)) {
    seq[[j]]$iterlim <- min(seq[[j]]$iterlim, limit)
  }
  args$optimSequence <- seq
  args
}

# Run one Huang attempt and retain its numerical diagnostics ----------
.sfa_huang_attempt <- function(args, quiet = TRUE) {
  notes <- character()
  run <- function() {
    withCallingHandlers(do.call(sfacross, args), warning = function(w) {
      notes <<- unique(c(notes, conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
  }
  fit <- tryCatch(
    .sfa_lcm_rng(
      args$seed %||% 12345L,
      if (quiet) suppressMessages(run()) else run()
    ),
    error = function(e) e
  )
  list(
    fit = if (inherits(fit, "sfacross")) fit else NULL,
    error = if (inherits(fit, "error")) conditionMessage(fit) else NULL,
    warnings = notes
  )
}

# Classify fitted noise relative to residual variation ----------
.sfa_huang_noise <- function(fit, context, tolerance) {
  positive <- context$positive
  wn <- context$wn[positive]
  r <- fit$dataTable$mlResiduals[positive]
  residualSD <- sqrt(sum(wn * (r - sum(wn * r))^2))
  denominator <- max(residualSD, context$residualRMS)
  logsv <- drop(
    context$M$vHvar[positive, , drop = FALSE] %*% coef(fit)[context$index$noise]
  ) /
    2
  largest <- max(logsv)
  logrms <- largest + .5 * log(sum(wn * exp(2 * (logsv - largest))))
  ratio <- exp(logrms - log(denominator))
  rowRatios <- exp(logsv - log(denominator))
  list(
    ratio = ratio,
    threshold = tolerance,
    nearZero = any(rowRatios <= tolerance),
    minimumRatio = min(rowRatios),
    nearZeroRows = sum(rowRatios <= tolerance),
    residualSD = residualSD,
    referenceRMS = context$residualRMS
  )
}

# Reevaluate pilots using the fitted integration settings ----------
.sfa_huang_reference <- function(fit, context) {
  c <- context
  M <- c$M
  args <- c(
    list(
      nXvar = ncol(M$Xvar),
      nuZUvar = ncol(M$uHvar),
      nvZVvar = ncol(M$vHvar),
      Yvar = c$y,
      wHvar = c$w,
      S = c$S
    ),
    M
  )
  if (c$spec$location) {
    args$nmuZUvar <- ncol(M$muHvar)
  }
  rule <- tolower(fit$intRuleUsed)
  control <- switch(
    rule,
    analytic = list(),
    pcf = list(),
    gl = list(nGL = fit$intInfo$nGL),
    gh = list(gH = fit$intInfo$gH),
    gj = list(nGJ = fit$intInfo$nGJ),
    de = list(de = fit$intInfo$de),
    sl = .sfa_fitted_sl_control(fit)
  )
  backend <- .sfa_backend_fixed(
    c$spec,
    coef(fit),
    args,
    list(rule = rule, control = control),
    c$logPBounds,
    c$logMuBounds
  )
  fn <- get(backend$obs_name, mode = "function")
  obsArgs <- backend$obs_args
  if ("gradient" %in% names(formals(fn))) {
    obsArgs$gradient <- FALSE
  }
  list(
    value = function(p) sum(do.call(fn, c(list(parm = p), obsArgs))),
    free = function() .sfa_order_free(backend),
    rule = rule,
    intInfo = backend$intInfo
  )
}

# Require optimizer checks and an interior Huang classification ----------
.sfa_meta_huang_ready <- function(meta) {
  if (!is.null(meta$diagnostics)) {
    return(isTRUE(meta$diagnostics$regularInterior))
  }
  FALSE
}

# Project automatic starts into the first stage's bounds ----------
.sfa_huang_project <- function(p, control) {
  for (nm in c("lower", "upper")) {
    b <- control[[nm]]
    if (!is.null(b)) {
      if (!is.numeric(b) || !length(b) %in% c(1L, length(p)) || anyNA(b)) {
        stop("Invalid Huang pilot stage ", nm, " bounds.", call. = FALSE)
      }
      p <- if (nm == "lower") pmax(p, b) else pmin(p, b)
    }
  }
  p
}


# ==============================================================================
# 4. Truncated-normal zero-noise calculations ----------
# ==============================================================================

# 4.1 Homogeneous shape profiling and limiting distributions ----------

# Vary truncated-normal starts at fixed gap variance ----------
.sfa_huang_tn_start <- function(context, eta, fraction = .5) {
  c <- context
  p <- .sfa_huang_variance_start(c, fraction)
  r <- .mills_residual(eta)
  su <- sqrt((1 - fraction) * c$variance / r$dprime)
  mu <- eta * su
  if (c$scaling) {
    p[c$index$cu] <- 2 * log(su)
    p[c$index$tau] <- mu
  } else {
    p[c$index$scale[1L]] <- 2 * log(su)
    p[c$index$location[1L]] <- mu
  }
  shift <- stats::lm.wfit(
    c$M$Xvar,
    rep(su * r$d, length(c$y)),
    c$w
  )$coefficients
  p[c$index$frontier] <- c$ols$coefficients + c$S * shift
  p
}

# Profile truncated-normal zero-noise and shape limits ----------
.sfa_huang_tn_limit <- function(context) {
  c <- context
  X <- c$M$Xvar
  intercept <- which(colnames(X) == "(Intercept)")
  if (c$scaling || length(intercept) != 1L || isTRUE(c$hasBounds)) {
    return(list(
      available = FALSE,
      kind = "tnormal_profile",
      stopEligible = FALSE,
      reason = paste(
        "Truncated-normal profiling requires a frontier intercept,",
        "no scaling property and no explicit optimizer boxes.",
        "Rowwise shape and fitted-direction diagnostics remain available."
      )
    ))
  }
  if (ncol(c$M$muHvar) > 1L || ncol(c$M$uHvar) > 1L) {
    return(.sfa_huang_tn_heterogeneous_limit(c))
  }
  # Normalize both the response and design before solving constrained
  # projections.
  at <- c$positive
  w <- c$wn[at]
  center <- sum(w * c$y[at])
  scale <- c$residualRMS
  norm <- sqrt(colSums(X[at, , drop = FALSE]^2 * w))
  Z <- sweep(X[at, , drop = FALSE], 2L, norm, "/")
  y <- (c$y[at] - center) / scale
  D <- 2 * crossprod(Z * sqrt(w))
  A <- t(c$S * Z)
  restore <- function(b, t) {
    beta <- scale * b / t / norm
    beta[intercept] <- beta[intercept] + center
    stats::setNames(beta, colnames(X))
  }
  repair <- function(beta) {
    gap <- c$S * (drop(X %*% beta) - c$y)
    correction <- max(0, -min(gap[at]))
    if (correction > 0) {
      if (correction > 1e-7 * scale) {
        stop("Zero-noise projection failed feasibility checks.")
      }
      beta[intercept] <- beta[intercept] +
        c$S *
          (correction +
            16 *
              .Machine$double.eps *
              max(abs(c$y[at]), abs(drop(X[at, , drop = FALSE] %*% beta))))
    }
    beta
  }
  cache <- new.env(parent = emptyenv())
  profile <- function(eta) {
    key <- sprintf("%.16g", eta)
    if (exists(key, cache, inherits = FALSE)) {
      return(get(key, cache))
    }
    projection <- function(logt, full = FALSE) {
      t <- exp(logt)
      b <- quadprog::solve.QP(
        D,
        2 * drop(crossprod(Z, w * (y * t + c$S * eta))),
        A,
        c$S * y * t
      )$solution
      z <- c$S * (drop(Z %*% b) - y * t)
      # Tiny negative QP roundoff is repaired in the final unscaled
      # coefficients.
      value <- if (eta <= 0) {
        logt +
          log(.mills_residual(eta)$d - eta) +
          eta * sum(w * z) -
          sum(w * z^2) / 2
      } else {
        logt -
          sum(w * (z - eta)^2) / 2 -
          .HALF_LOG2PI -
          stats::pnorm(eta, log.p = TRUE)
      }
      if (full) list(b = b, t = t) else value
    }
    # At fixed eta, the criterion is jointly concave in (b,t), t > 0.
    # Bracket its profiled maximum;
    # there is no imposed variance floor.
    middle <- if (eta < 0) -log1p(abs(eta)) else 0
    lo <- middle - 2
    hi <- middle + 2
    bracketed <- FALSE
    for (j in seq_len(30L)) {
      v <- vapply(c(lo, middle, hi), projection, numeric(1))
      if (v[2L] >= max(v[c(1L, 3L)])) {
        bracketed <- TRUE
        break
      }
      if (v[1L] > v[3L]) {
        hi <- middle
        middle <- lo
        lo <- lo - 2
      } else {
        lo <- middle
        middle <- hi
        hi <- hi + 2
      }
    }
    if (!bracketed) {
      stop("Could not bracket the truncated-normal zero-noise scale profile.")
    }
    optimum <- stats::optimize(
      projection,
      c(lo, hi),
      maximum = TRUE,
      tol = 1e-8
    )
    point <- projection(optimum$maximum, full = TRUE)
    beta <- repair(restore(point$b, point$t))
    su <- scale / point$t
    mu <- eta * su
    gap <- c$S * (drop(X %*% beta) - c$y)
    value <- sum(
      c$w[at] *
        .sfa_tnormal_logdensity(gap[at], rep(mu, sum(at)), rep(su, sum(at)))
    )
    result <- list(
      eta = eta,
      beta = beta,
      mu = mu,
      sigmauSq = su^2,
      logLik = value
    )
    assign(key, result, cache)
    result
  }
  result <- tryCatch(
    {
      grid <- c(-16, -8, -4, -2, 0, 2, 4, 8, 16)
      points <- lapply(grid, profile)
      values <- vapply(points, function(p) p$logLik, numeric(1))
      # Refine each sampled local maximum, retaining all evaluated points.
      for (j in 2L:(length(grid) - 1L)) {
        if (values[j] >= max(values[c(j - 1L, j + 1L)])) {
          refined <- stats::optimize(
            function(eta) profile(eta)$logLik,
            grid[c(j - 1L, j + 1L)],
            maximum = TRUE,
            tol = 1e-6
          )
          profile(refined$maximum)
        }
      }
      finite <- as.list(cache)
      best <- finite[[which.max(vapply(
        finite,
        function(p) p$logLik,
        numeric(1)
      ))]]
      # The negative-shape closure is an exponential LP envelope.
      lp <- lpSolveAPI::make.lp(nrow(Z), ncol(Z))
      for (j in seq_len(ncol(Z))) {
        lpSolveAPI::set.column(lp, j, c$S * Z[, j])
      }
      lpSolveAPI::set.objfn(lp, c$S * colSums(Z * w))
      lpSolveAPI::set.rhs(lp, c$S * y)
      lpSolveAPI::set.constr.type(lp, rep(">=", length(y)))
      lpSolveAPI::set.bounds(
        lp,
        lower = rep(-Inf, ncol(Z)),
        upper = rep(Inf, ncol(Z))
      )
      invisible(lpSolveAPI::lp.control(lp, sense = "min"))
      if (solve(lp) != 0L) {
        stop("Truncated-normal exponential-closure LP failed.")
      }
      beta <- repair(restore(lpSolveAPI::get.variables(lp), 1))
      meanGap <- sum(c$wn * c$S * (drop(X %*% beta) - c$y))
      if (!is.finite(meanGap) || meanGap <= 0) {
        stop("Exponential-closure scale is degenerate.")
      }
      exponential <- list(
        kind = "exponential_closure",
        beta = beta,
        meanGap = meanGap,
        logLik = -sum(c$w) * (log(meanGap) + 1),
        eta = -Inf
      )
      # Positive shape allows a Gaussian location ridge;
      # only effective beta is finite.
      gaussian <- list(
        kind = "gaussian_closure",
        effectiveBeta = c$ols$coefficients,
        sigmauSq = c$variance,
        eta = Inf,
        logLik = -sum(c$w) * (.HALF_LOG2PI + log(c$variance) / 2 + .5)
      )
      candidates <- c(
        finite_profile = best$logLik,
        exponential_closure = exponential$logLik,
        gaussian_closure = gaussian$logLik
      )
      selected <- names(which.max(candidates))
      table <- do.call(
        rbind,
        lapply(finite, function(p) {
          data.frame(
            eta = p$eta,
            logLik = p$logLik,
            mu = p$mu,
            sigmauSq = p$sigmauSq
          )
        })
      )
      list(
        available = TRUE,
        kind = "tnormal_profile",
        stopEligible = FALSE,
        selected = selected,
        logLik = max(candidates),
        finite = best,
        exponential = exponential,
        gaussian = gaussian,
        profile = table[order(table$eta), ],
        etaRange = range(grid),
        noiseVariance = 0,
        scope = paste(
          "Numerical finite-shape profile on [-16,16] plus exact exponential and Gaussian closures;",
          "it does not establish a global maximum over shape or bound the positive-noise likelihood.",
          "The Gaussian closure has no unique finite frontier intercept or gap mean."
        )
      )
    },
    error = function(e) {
      list(
        available = FALSE,
        kind = "tnormal_profile",
        stopEligible = FALSE,
        reason = conditionMessage(e)
      )
    }
  )
  if (isTRUE(result$available)) {
    path <- tryCatch(.sfa_huang_tn_path(c, result), error = function(e) e)
    if (inherits(path, "error")) {
      result$pathNote <- conditionMessage(path)
    } else {
      result$path <- path
    }
  }
  result
}

# Check shape references along positive-noise likelihood paths ----------
.sfa_huang_tn_path <- function(context, limit) {
  c <- context
  ix <- c$index
  intercept <- which(colnames(c$M$Xvar) == "(Intercept)")
  ratios <- c(1e-2, 1e-4, 1e-6, 1e-8)
  paths <- lapply(
    c("finite_profile", "exponential_closure", "gaussian_closure"),
    function(kind) {
      do.call(
        rbind,
        lapply(seq_along(ratios), function(j) {
          ratio <- ratios[j]
          sv <- c$residualRMS * ratio
          beta <- limit$finite$beta
          su <- sqrt(limit$finite$sigmauSq)
          mu <- limit$finite$mu
          target <- limit$finite$logLik
          if (kind == "exponential_closure") {
            eta <- -8 * 4^(j - 1L)
            su <- limit$exponential$meanGap / .mills_residual(eta)$d
            mu <- eta * su
            beta <- limit$exponential$beta
            target <- limit$exponential$logLik
          } else if (kind == "gaussian_closure") {
            su <- sqrt(limit$gaussian$sigmauSq)
            mu <- c(8, 12, 24, 48)[j] * su
            beta <- limit$gaussian$effectiveBeta
            beta[intercept] <- beta[intercept] + c$S * mu
            target <- limit$gaussian$logLik
          }
          beta[intercept] <- beta[intercept] + c$S * sv * sqrt(-4 * log(ratio))
          p <- stats::setNames(numeric(length(c$labels)), c$labels)
          p[ix$frontier] <- beta
          p[ix$location] <- mu
          p[ix$scale] <- 2 * log(su)
          p[ix$noise[1L]] <- 2 * log(sv)
          value <- sum(ctruncnormlike(
            p,
            ncol(c$M$Xvar),
            1L,
            1L,
            ncol(c$M$vHvar),
            c$y,
            c$M$Xvar,
            c$M$muHvar,
            c$M$uHvar,
            c$M$vHvar,
            c$w,
            c$S,
            gradient = FALSE
          ))
          data.frame(
            kind = kind,
            noiseRatio = ratio,
            eta = mu / su,
            logLik = value,
            differencePerWeight = (value - target) / sum(c$w)
          )
        })
      )
    }
  )
  do.call(rbind, paths)
}

# Construct positive-noise representatives of shape limits ----------
.sfa_huang_tn_limit_starts <- function(context, limit) {
  if (!isTRUE(limit$available)) {
    return(list())
  }
  if (identical(limit$kind, "tnormal_local")) {
    p <- limit$finite$par
    sv <- .02 * context$residualRMS
    intercept <- which(colnames(context$M$Xvar) == "(Intercept)")
    p[context$index$frontier[intercept]] <- p[context$index$frontier[
      intercept
    ]] +
      context$S * 4 * sv
    p[context$index$noise] <- 0
    p[context$index$noise[1L]] <- 2 * log(sv)
    return(list(tnormal_boundary = p))
  }
  c <- context
  ix <- c$index
  intercept <- which(colnames(c$M$Xvar) == "(Intercept)")
  make <- function(beta, mu, su) {
    p <- .sfa_huang_tn_start(c, 0, .1)
    sv <- .02 * c$residualRMS
    p[ix$frontier] <- beta
    p[ix$frontier[intercept]] <- p[ix$frontier[intercept]] + c$S * 4 * sv
    p[ix$location] <- mu
    p[ix$scale] <- 2 * log(su)
    p[ix$noise] <- 0
    p[ix$noise[1L]] <- 2 * log(sv)
    p
  }
  best <- limit$finite
  eta <- -8
  su <- limit$exponential$meanGap / .mills_residual(eta)$d
  list(
    tnormal_profile = make(best$beta, best$mu, sqrt(best$sigmauSq)),
    tnormal_exponential = make(limit$exponential$beta, eta * su, su)
  )
}

# Diagnose shape limits and the fitted zero-noise direction ----------
.sfa_huang_tn_diagnostics <- function(fit, context) {
  if (context$spec$name != "tnormal") {
    return(NULL)
  }
  c <- context
  p <- fit$mlParam
  # These are parent-normal parameters, including the scaling-property layout.
  view <- list(par = p, index = c$index, matrices = c$M, spec = c$spec)
  d <- .sfa_meta_drivers(view)
  at <- c$positive
  eta <- d$mu[at] / d$su[at]
  r <- .mills_residual(eta)
  cv2 <- r$dprime / r$d^2
  tail <- stats::pnorm(-eta)
  location <- if (c$scaling) {
    matrix(d$su[at] / exp(p[c$index$cu] / 2), ncol = 1L)
  } else {
    c$M$muHvar[at, , drop = FALSE]
  }
  rank <- function(m) {
    norm <- sqrt(colSums(m^2))
    norm[norm == 0] <- 1
    qr(sweep(m, 2L, norm, "/"), tol = 1e-8)$rank
  }
  X <- c$M$Xvar[at, , drop = FALSE]
  overlap <- rank(X) + rank(location) - rank(cbind(X, location))
  gaussianRidge <- all(tail <= 64 * .Machine$double.eps) && overlap > 0L
  exponentialLike <- all(eta < 0 & abs(cv2 - 1) <= 1e-4)
  beta <- p[c$index$frontier]
  gap <- c$S * (drop(c$M$Xvar %*% beta) - c$y)
  violation <- max(0, -min(gap[at])) / c$residualRMS
  # No support repair here: positive-noise observations may lie outside the
  # zero-noise support.
  directional <- if (violation == 0) {
    sum(
      c$w[at] *
        .sfa_tnormal_logdensity(gap[at], d$mu[at], d$su[at])
    )
  } else {
    -Inf
  }
  list(
    rows = which(at),
    eta = eta,
    coefficientOfVariationSq = cv2,
    omittedNormalTail = tail,
    etaRange = range(eta),
    coefficientOfVariationSqRange = range(cv2),
    maximumOmittedNormalTail = max(tail),
    locationOverlapRank = overlap,
    gaussianLocationRidge = gaussianRidge,
    exponentialLike = exponentialLike,
    fittedDirection = list(
      logLik = directional,
      supportViolation = violation,
      scope = paste(
        "One-sided zero-noise density at the fitted frontier and parent gap parameters;",
        "not a maximized reference or the fixed-contact positive-noise limit."
      )
    )
  )
}


# 4.2 Covariate-dependent location and scale candidates ----------

# Evaluate the truncated-normal zero-noise criterion and score ----------
.sfa_huang_tn_boundary_value <- function(par, context, gradient = FALSE) {
  c <- context
  at <- c$positive
  ix <- c$index
  X <- c$M$Xvar[at, , drop = FALSE]
  A <- c$M$muHvar[at, , drop = FALSE]
  U <- c$M$uHvar[at, , drop = FALSE]
  gap <- c$S * (drop(X %*% par[ix$frontier]) - c$y[at])
  mu <- drop(A %*% par[ix$location])
  su <- exp(drop(U %*% par[ix$scale]) / 2)
  if (any(!is.finite(c(gap, mu, su))) || any(su <= 0) || any(gap < 0)) {
    return(if (gradient) rep(NA_real_, length(par)) else -Inf)
  }
  ll <- .sfa_tnormal_logdensity(gap, mu, su)
  if (!gradient) {
    return(sum(c$w[at] * ll))
  }
  eta <- mu / su
  z <- gap / su
  r <- .mills_residual(eta)
  location <- (z - r$d) / su
  scale <- (z^2 - 2 * eta * z + eta * r$d - 1) / 2
  right <- eta > 0
  if (any(right)) {
    mills <- exp(
      stats::dnorm(eta[right], log = TRUE) -
        stats::pnorm(eta[right], log.p = TRUE)
    )
    scale[right] <- ((z[right] - eta[right])^2 + eta[right] * mills - 1) / 2
  }
  score <- numeric(length(par))
  score[ix$frontier] <- drop(crossprod(X, c$w[at] * c$S * (mu - gap) / su^2))
  score[ix$location] <- drop(crossprod(A, c$w[at] * location))
  score[ix$scale] <- drop(crossprod(U, c$w[at] * scale))
  score
}

# Search covariate-dependent zero-noise gap limits ----------
.sfa_huang_tn_heterogeneous_limit <- function(context) {
  c <- context
  ix <- c$index
  keep <- c(ix$frontier, ix$location, ix$scale)
  X <- c$M$Xvar[c$positive, , drop = FALSE]
  ui <- matrix(0, nrow(X), length(keep))
  ui[, match(ix$frontier, keep)] <- c$S * X / c$residualRMS
  ci <- c$S * c$y[c$positive] / c$residualRMS
  norms <- function(M) {
    sqrt(colSums(M[c$positive, , drop = FALSE]^2 * c$wn[c$positive]))
  }
  scaling <- c(
    c$residualRMS / norms(c$M$Xvar),
    c$residualRMS / norms(c$M$muHvar),
    1 / norms(c$M$uHvar)
  )
  intercept <- ix$frontier[which(colnames(c$M$Xvar) == "(Intercept)")]
  totalWeight <- sum(c$w)
  candidates <- vector("list", 3L)
  records <- vector("list", 3L)
  for (j in seq_along(candidates)) {
    eta <- c(-2, 0, 2)[j]
    p <- .sfa_huang_tn_start(c, eta, .1)
    gap <- c$S * (drop(c$M$Xvar %*% p[ix$frontier]) - c$y)
    p[intercept] <- p[intercept] +
      c$S * (max(0, -min(gap[c$positive])) + .1 * c$residualRMS)
    unpack <- function(theta) {
      q <- p
      q[keep] <- theta
      q
    }
    f <- function(theta) {
      -.sfa_huang_tn_boundary_value(unpack(theta), c) / totalWeight
    }
    gr <- function(theta) {
      -.sfa_huang_tn_boundary_value(unpack(theta), c, TRUE)[keep] / totalWeight
    }
    notes <- character()
    result <- tryCatch(
      withCallingHandlers(
        stats::constrOptim(
          p[keep],
          f,
          gr,
          ui,
          ci,
          mu = 1e-8 / nrow(X),
          method = "BFGS",
          outer.iterations = 10L,
          outer.eps = 1e-8,
          control = list(
            maxit = c$boundaryIter,
            reltol = 1e-9,
            parscale = scaling
          )
        ),
        warning = function(w) {
          notes <<- c(notes, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
    initial <- .sfa_huang_tn_boundary_value(p, c)
    value <- if (inherits(result, "error")) {
      -Inf
    } else {
      .sfa_huang_tn_boundary_value(unpack(result$par), c)
    }
    if (is.finite(value) && value >= initial) {
      p <- unpack(result$par)
    } else {
      value <- initial
    }
    candidates[[j]] <- list(par = p, logLik = value)
    records[[j]] <- data.frame(
      startEta = eta,
      logLik = value,
      optimizerCode = if (inherits(result, "error")) {
        NA_integer_
      } else {
        result$convergence
      },
      error = if (inherits(result, "error")) conditionMessage(result) else "",
      conditions = paste(unique(notes), collapse = "; ")
    )
  }
  best <- candidates[[which.max(vapply(
    candidates,
    `[[`,
    numeric(1),
    "logLik"
  ))]]
  if (!is.finite(best$logLik)) {
    return(list(
      available = FALSE,
      kind = "tnormal_local",
      stopEligible = FALSE,
      reason = "No finite supported covariate-dependent zero-noise candidate was found.",
      attempts = do.call(rbind, records)
    ))
  }
  p <- best$par
  gap <- c$S * (drop(c$M$Xvar %*% p[ix$frontier]) - c$y)
  best$beta <- p[ix$frontier]
  best$mu <- drop(c$M$muHvar %*% p[ix$location])
  best$sigmauSq <- exp(drop(c$M$uHvar %*% p[ix$scale]))
  best$etaRange <- range(best$mu[c$positive] / sqrt(best$sigmauSq[c$positive]))
  paths <- lapply(c(1e-2, 1e-4, 1e-6, 1e-8), function(ratio) {
    q <- p
    sv <- c$residualRMS * ratio
    q[intercept] <- q[intercept] + c$S * sv * sqrt(-4 * log(ratio))
    q[ix$noise] <- 0
    q[ix$noise[1L]] <- 2 * log(sv)
    ll <- sum(ctruncnormlike(
      q,
      ncol(c$M$Xvar),
      ncol(c$M$muHvar),
      ncol(c$M$uHvar),
      ncol(c$M$vHvar),
      c$y,
      c$M$Xvar,
      c$M$muHvar,
      c$M$uHvar,
      c$M$vHvar,
      c$w,
      c$S,
      gradient = FALSE
    ))
    data.frame(
      kind = "heterogeneous_candidate",
      noiseRatio = ratio,
      logLik = ll,
      differencePerWeight = (ll - best$logLik) / totalWeight
    )
  })
  list(
    available = TRUE,
    kind = "tnormal_local",
    stopEligible = FALSE,
    selected = "heterogeneous_candidate",
    logLik = best$logLik,
    finite = best,
    attempts = do.call(rbind, records),
    path = do.call(rbind, paths),
    noiseVariance = 0,
    feasibility = max(0, -min(gap[c$positive])) / c$residualRMS,
    scope = paste(
      "Feasible local zero-noise candidates with covariate-dependent parent location and squared scale.",
      "The search varies all frontier, location and scale coefficients, but does not establish a global maximum.",
      "The homogeneous exponential and Gaussian closure formulas are not substituted for heterogeneous equations."
    )
  )
}


# ==============================================================================
# 5. Inefficiency distributions and posterior integration ----------
# ==============================================================================

# Evaluate the log prior density of log(U) ----------
.sfa_meta_logprior <- function(t, d) {
  r <- t - log(d$su)
  z <- exp(pmin(r, 710))
  u <- exp(pmin(t, 710))
  sh <- d$shape
  f <- d$family
  out <- switch(
    f,
    hnormal = log(2) + stats::dnorm(u, 0, d$su, log = TRUE) + t,
    tnormal = .sfa_tnormal_logdensity(u, d$mu, d$su) + t,
    foldednormal = {
      a <- stats::dnorm(u, d$mu, d$su, log = TRUE)
      b <- stats::dnorm(u, -d$mu, d$su, log = TRUE)
      m <- pmax(a, b)
      v <- m + log1p(exp(-abs(a - b)))
      v[!is.finite(m)] <- -Inf
      v + t
    },
    exponential = r - z,
    uniform = ifelse(t <= log(sqrt(12) * d$su), t - log(sqrt(12) * d$su), -Inf),
    rayleigh = 2 * r - .5 * exp(pmin(2 * r, 710)),
    gamma = sh[["P"]] * r - z - lgamma(sh[["P"]]),
    lognormal = stats::dnorm(t, d$mu, d$su, log = TRUE),
    weibull = log(sh[["k"]]) + sh[["k"]] * r - exp(pmin(sh[["k"]] * r, 710)),
    genexponential = log(2) + r - z + .log1mexp_negexp(r),
    wexponential = log1p(sh[["alpha"]]) -
      log(sh[["alpha"]]) +
      r -
      z +
      .log1mexp_negexp(log(sh[["alpha"]]) + r),
    tslaplace = log1p(sh[["lambda"]]) -
      log1p(2 * sh[["lambda"]]) +
      r -
      z +
      log(2) +
      log1p(-.5 * exp(-sh[["lambda"]] * z)),
    lindley = t - log(d$su) - log1p(d$su) + .logspace_add(t, 0) - z,
    nakagami = log(2) +
      sh[["mu"]] * log(sh[["mu"]]) -
      lgamma(sh[["mu"]]) +
      2 * sh[["mu"]] * r -
      sh[["mu"]] * exp(pmin(2 * r, 710)),
    invgauss = .5 *
      log(sh[["kappa"]]) -
      .5 * log(2 * pi) -
      .5 * r -
      2 * sh[["kappa"]] * sinh(pmax(-710, pmin(710, r)) / 2)^2,
    birnsaun = {
      zz <- 2 * sinh(pmax(-710, pmin(710, r)) / 2) / sh[["alpha"]]
      stats::dnorm(zz, log = TRUE) +
        .logspace_add(r, 0) -
        r / 2 -
        log(2 * sh[["alpha"]])
    },
    gengamma = log(sh[["p"]]) -
      lgamma(sh[["d"]] / sh[["p"]]) +
      sh[["d"]] * r -
      exp(pmin(sh[["p"]] * r, 710)),
    betaexpo = r -
      sh[["b"]] * z +
      (sh[["a"]] - 1) * .log1mexp_negexp(r) -
      lbeta(sh[["a"]], sh[["b"]]),
    gb2 = {
      ar <- sh[["a"]] * r
      log(sh[["a"]]) +
        ifelse(ar >= 0, -sh[["q"]] * ar, sh[["p"]] * ar) -
        (sh[["p"]] + sh[["q"]]) * .logspace_add(-abs(ar), 0) -
        lbeta(sh[["p"]], sh[["q"]])
    },
    stop("Unsupported prior family.", call. = FALSE)
  )
  out[!is.finite(t) | is.nan(out)] <- -Inf
  out
}

# Draw independent prior inefficiencies ----------
.sfa_meta_rprior <- function(n, d) {
  su <- d$su
  sh <- d$shape
  switch(
    d$family,
    hnormal = abs(stats::rnorm(n, sd = su)),
    tnormal = {
      # Upper-tail probabilities avoid cancellation for negative locations.
      lp <- stats::pnorm(-d$mu / su, lower.tail = FALSE, log.p = TRUE) +
        log(stats::runif(n))
      pmax(0, d$mu + su * stats::qnorm(lp, lower.tail = FALSE, log.p = TRUE))
    },
    foldednormal = abs(stats::rnorm(n, d$mu, su)),
    exponential = stats::rexp(n, rate = 1 / su),
    uniform = stats::runif(n, 0, sqrt(12) * su),
    rayleigh = su * sqrt(2 * stats::rexp(n)),
    gamma = stats::rgamma(n, shape = sh[["P"]], scale = su),
    lognormal = stats::rlnorm(n, d$mu, su),
    weibull = stats::rweibull(n, sh[["k"]], su),
    genexponential = su * (stats::rexp(n) + stats::rexp(n, 2)),
    wexponential = su * (stats::rexp(n) + stats::rexp(n, 1 + sh[["alpha"]])),
    tslaplace = {
      a <- sh[["lambda"]]
      su *
        (stats::rexp(n) +
          (stats::runif(n) < a / (1 + 2 * a)) * stats::rexp(n, 1 + a))
    },
    lindley = su *
      (stats::rexp(n) + (stats::runif(n) < su / (1 + su)) * stats::rexp(n)),
    nakagami = su * sqrt(stats::rgamma(n, sh[["mu"]], rate = sh[["mu"]])),
    invgauss = {
      y <- stats::rnorm(n)^2
      c <- y / (2 * sh[["kappa"]])
      # Rationalized smaller root avoids subtraction of near-equal values.
      x <- 1 / (1 + c + sqrt(c * (2 + c)))
      su * ifelse(stats::runif(n) <= 1 / (1 + x), x, 1 / x)
    },
    birnsaun = su * exp(2 * asinh(sh[["alpha"]] * stats::rnorm(n) / 2)),
    gengamma = su * stats::rgamma(n, sh[["d"]] / sh[["p"]])^(1 / sh[["p"]]),
    betaexpo = -su * log(stats::rbeta(n, sh[["b"]], sh[["a"]])),
    gb2 = {
      b <- stats::rbeta(n, sh[["p"]], sh[["q"]])
      su * exp((log(b) - log1p(-b)) / sh[["a"]])
    }
  )
}

# Integrate a log-linear density ----------
.sfa_meta_segment <- function(x, logf) {
  a <- head(logf, -1L)
  b <- tail(logf, -1L)
  d <- abs(b - a)
  correction <- rep(0, length(d))
  at <- d > 1e-8
  correction[at] <- log(-expm1(-d[at])) - log(d[at])
  correction[!at] <- -d[!at] / 2 + d[!at]^2 / 24
  exp(log(diff(x)) + pmax(a, b) + correction)
}

# Build and verify an adaptive continuous posterior CDF ----------
.sfa_meta_posterior <- function(d, e, S, tolerance = 1e-6, maxNodes = 32769L) {
  if (any(!is.finite(c(d$su, d$sv, d$mu, e))) || d$su <= 0 || d$sv <= 0) {
    stop(
      "Conditional simulation requires finite positive scales.",
      call. = FALSE
    )
  }
  upper <- if (d$family == "uniform") log(sqrt(12) * d$su) else Inf
  logf <- function(t) {
    u <- exp(pmin(t, 710))
    out <- .sfa_meta_logprior(t, d) +
      stats::dnorm((e + S * u) / d$sv, log = TRUE) -
      log(d$sv)
    out[t > upper | !is.finite(t) | is.nan(out)] <- -Inf
    out
  }
  center <- c(
    log(d$su),
    if (d$family == "lognormal") d$mu,
    log(max(d$sv, -S * e, .Machine$double.xmin))
  )
  candidates <- sort(unique(pmin(
    upper,
    as.vector(outer(
      center,
      c(-20, -5, -1, -.1, -.01, 0, .01, .1, 1, 5, 20),
      `+`
    ))
  )))
  val <- logf(candidates)
  best <- which.max(val)
  if (!length(best) || !is.finite(val[best])) {
    stop("Cannot locate the posterior mass.", call. = FALSE)
  }
  lo <- candidates[max(1L, best - 1L)]
  hi <- candidates[min(length(candidates), best + 1L)]
  opt <- if (hi > lo) {
    stats::optimize(logf, c(lo, hi), maximum = TRUE, tol = 1e-12)
  } else {
    list(maximum = candidates[best], objective = val[best])
  }
  mode <- opt$maximum
  M <- opt$objective
  if (val[best] > M) {
    mode <- candidates[best]
    M <- val[best]
  }
  f <- function(t) pmax(-1e300, logf(t) - M)
  delta <- .01
  drop <- max(1e-6, -min(f(c(mode - delta, min(upper, mode + delta)))))
  width <- max(1e-10, min(10, delta / sqrt(drop)))
  bounds <- c(mode, mode)
  for (side in c(-1, 1)) {
    step <- width
    for (j in seq_len(100L)) {
      b <- if (side < 0) mode - step else min(upper, mode + step)
      if (f(b) < -45 || (side > 0 && b == upper)) {
        break
      }
      step <- step * 2
    }
    if (j == 100L) {
      stop("Posterior tail bracketing failed.", call. = FALSE)
    }
    bounds[if (side < 0) 1L else 2L] <- b
  }
  distances <- width * 2^seq(-2, ceiling(log2(max(abs(bounds - mode)) / width)))
  x <- sort(unique(c(
    bounds,
    mode,
    mode - distances[mode - distances > bounds[1]],
    mode + distances[mode + distances < bounds[2]]
  )))
  if (length(x) > maxNodes) {
    stop("Initial posterior grid exceeds posteriorMaxNodes.", call. = FALSE)
  }
  lf <- f(x)
  for (iteration in seq_len(30L)) {
    mid <- head(x, -1L) + diff(x) / 2
    lm <- f(mid)
    # Integrate each half directly, avoiding cross-interval concatenation.
    mass <- function(a, b, la, lb) {
      delta <- abs(lb - la)
      corr <- ifelse(
        delta < 1e-8,
        -delta / 2 + delta^2 / 24,
        log(-expm1(-delta)) - log(delta)
      )
      exp(log(b - a) + pmax(la, lb) + corr)
    }
    coarse <- mass(head(x, -1L), tail(x, -1L), head(lf, -1L), tail(lf, -1L))
    lmass <- mass(head(x, -1L), mid, head(lf, -1L), lm)
    rmass <- mass(mid, tail(x, -1L), lm, tail(lf, -1L))
    fine <- lmass + rmass
    total <- sum(fine)
    error <- sum(abs(fine - coarse)) / total
    if (!is.finite(total) || total <= 0) {
      stop("Posterior normalization failed.", call. = FALSE)
    }
    refine <- abs(fine - coarse) > tolerance * total / (4 * length(fine))
    if (error <= tolerance / 4) {
      if (2L * length(x) - 1L <= maxNodes) {
        x <- sort(c(x, mid))
      }
      lf <- f(x)
      break
    }
    if (!any(refine)) {
      refine[which.max(abs(fine - coarse))] <- TRUE
    }
    if (length(x) + sum(refine) > maxNodes) {
      stop(
        paste0(
          "Posterior CDF did not meet posteriorTolerance; ",
          "increase posteriorMaxNodes."
        ),
        call. = FALSE
      )
    }
    x <- sort(c(x, mid[refine]))
    lf <- f(x)
  }
  if (iteration == 30L && error > tolerance / 4) {
    stop("Posterior CDF refinement failed.", call. = FALSE)
  }
  weights <- .sfa_meta_segment(x, lf)
  mass <- sum(weights)
  # Independent tail integrals guard truncation even for very small shapes.
  tailmass <- function(bound, side) {
    scale <- max(width, abs(bound - mode), 1)
    g <- function(z) exp(f(bound + side * scale * z)) * scale
    stats::integrate(
      g,
      0,
      Inf,
      rel.tol = max(1e-9, tolerance / 20),
      abs.tol = 0,
      subdivisions = 500L
    )$value
  }
  tails <- c(
    tailmass(bounds[1], -1),
    if (bounds[2] == upper) 0 else tailmass(bounds[2], 1)
  )
  if (any(!is.finite(tails)) || sum(tails) / mass > tolerance / 4) {
    stop("Posterior tail mass exceeds tolerance.", call. = FALSE)
  }
  list(
    x = x,
    logf = lf,
    weights = weights / mass,
    cdf = c(0, cumsum(weights / mass)),
    logNormalizer = log(mass) + M,
    massError = error,
    tailError = sum(tails) / mass,
    nodes = length(x),
    tolerance = tolerance
  )
}

# Invert the continuous piecewise log-linear posterior CDF ----------
.sfa_meta_qposterior <- function(p, table) {
  p <- pmax(.Machine$double.eps, pmin(1 - .Machine$double.eps, p))
  k <- findInterval(p, table$cdf, all.inside = TRUE)
  y <- (p - table$cdf[k]) / table$weights[k]
  y <- pmax(.Machine$double.eps, pmin(1 - .Machine$double.eps, y))
  d <- table$logf[k + 1L] - table$logf[k]
  fraction <- y
  at <- abs(d) > 1e-7
  a <- log1p(-y[at])
  b <- log(y[at]) + d[at]
  m <- pmax(a, b)
  fraction[at] <- (m + log(exp(a - m) + exp(b - m))) / d[at]
  exp(table$x[k] + fraction * (table$x[k + 1L] - table$x[k]))
}


# ==============================================================================
# 6. Stochastic envelopes and efficiency evaluation ----------
# ==============================================================================

# Summarize independent simulation draws ----------
.sfa_meta_draw_summary <- function(u, gap, frontier, level, logged) {
  alpha <- (1 - level) / 2
  total <- u + gap
  out <- c(
    group_u = mean(u),
    gap_u = mean(gap),
    meta_u = mean(total),
    frontier_mean = mean(frontier),
    gap_sd = stats::sd(gap),
    gap_mcse = stats::sd(gap) / sqrt(length(gap)),
    meta_u_mcse = stats::sd(total) / sqrt(length(total)),
    gap_lower = unname(stats::quantile(gap, alpha)),
    gap_upper = unname(stats::quantile(gap, 1 - alpha)),
    meta_u_lower = unname(stats::quantile(total, alpha)),
    meta_u_upper = unname(stats::quantile(total, 1 - alpha))
  )
  if (logged) {
    out <- c(
      out,
      group_teJLMS = exp(-mean(u)),
      gap_teJLMS = exp(-mean(gap)),
      meta_teJLMS = exp(-mean(total)),
      group_teBC = mean(exp(-u)),
      gap_teBC = mean(exp(-gap)),
      meta_teBC = mean(exp(-total)),
      meta_teBC_mcse = stats::sd(exp(-total)) / sqrt(length(total)),
      meta_teBC_lower = exp(-out[["meta_u_upper"]]),
      meta_teBC_upper = exp(-out[["meta_u_lower"]])
    )
  }
  out
}

# Evaluate all Amsler variants ----------
.sfa_meta_amsler <- function(
  object,
  newData = NULL,
  level = .95,
  control = object$metaControl
) {
  level <- .sfa_level(level)
  conditional <- control$conditioning == "conditional"
  prep <- .sfa_meta_data(object, newData, response = conditional)
  data <- prep$data
  K <- length(object$groups)
  N <- nrow(data)
  R <- control$nDraws
  Rho <- .sfa_meta_correlation(control, object$groupNames)
  full_chol <- chol(Rho)
  conditional_chol <- if (conditional) {
    lapply(seq_len(K), function(g) {
      other <- seq_len(K)[-g]
      chol(Rho[other, other, drop = FALSE] - tcrossprod(Rho[other, g]))
    })
  } else {
    NULL
  }
  p <- .sfa_meta_group_predictions(object, data, prep$group, all = TRUE)
  moments <- if (!conditional) lapply(p$views, .sfa_report_moments) else NULL
  .sfa_meta_rng(control$seed, function() {
    result <- vector("list", N)
    stored <- if (control$keepDraws) vector("list", N) else NULL
    posterior <- data.frame(
      nodes = rep(NA_integer_, N),
      massError = NA_real_,
      tailError = NA_real_
    )
    winner <- matrix(
      0,
      N,
      K,
      dimnames = list(rownames(data), object$groupNames)
    )
    for (i in seq_len(N)) {
      g <- match(prep$group[i], object$groupNames)
      m <- p$frontier[i, ]
      sv <- p$sv[i, ]
      d <- .sfa_meta_driver_row(p$drivers[[g]], i)
      if (conditional) {
        e <- prep$y[i] - m[g]
        table <- .sfa_meta_posterior(
          d,
          e,
          object$S,
          control$posteriorTolerance,
          control$posteriorMaxNodes
        )
        u <- .sfa_meta_qposterior(stats::runif(R), table)
        own <- e + object$S * u
        V <- matrix(0, R, K)
        V[, g] <- own
        other <- seq_len(K)[-g]
        r <- Rho[other, g]
        Z <- matrix(stats::rnorm(R * length(other)), R, length(other)) %*%
          conditional_chol[[g]]
        V[, other] <- sweep(Z, 2, sv[other], `*`) +
          outer(own, sv[other] * r / sv[g])
        posterior[i, ] <- c(table$nodes, table$massError, table$tailError)
      } else {
        V <- sweep(matrix(stats::rnorm(R * K), R, K) %*% full_chol, 2, sv, `*`)
        u <- .sfa_meta_rprior(R, d)
      }
      F <- sweep(V, 2, m, `+`)
      oriented <- object$S * F
      best <- max.col(oriented, ties.method = "first")
      meta <- oriented[cbind(seq_len(R), best)]
      gap <- pmax(0, meta - oriented[, g])
      value <- .sfa_meta_draw_summary(
        u,
        gap,
        object$S * meta,
        level,
        object$logDepVar
      )
      if (!conditional) {
        # An infinite prior mean cannot be replaced by a finite simulation
        # average.
        Eu <- moments[[g]]$Eu[i]
        value["group_u"] <- Eu
        value["meta_u"] <- Eu + value["gap_u"]
        value["meta_u_mcse"] <- if (is.finite(Eu)) {
          value["gap_mcse"]
        } else {
          NA_real_
        }
        if (object$logDepVar) {
          value["group_teJLMS"] <- exp(-Eu)
          value["meta_teJLMS"] <- exp(-(Eu + value["gap_u"]))
          value["group_teBC"] <- moments[[g]]$Expu[i]
          value["meta_teBC"] <- moments[[g]]$Expu[i] * value["gap_teBC"]
          value["meta_teBC_mcse"] <- moments[[g]]$Expu[i] *
            stats::sd(exp(-gap)) /
            sqrt(R)
        }
      }
      winner[i, ] <- tabulate(best, nbins = K) / R
      result[[i]] <- value
      if (control$keepDraws) {
        stored[[i]] <- list(
          group_u = u,
          gap = gap,
          meta_u = u + gap,
          group_frontier = F[, g],
          meta_frontier = object$S * meta
        )
      }
    }
    out <- as.data.frame(do.call(rbind, result))
    rownames(out) <- rownames(data)
    out <- cbind(
      data.frame(group = prep$group, row.names = rownames(data)),
      out
    )
    attr(out, "rangeExtrapolation") <- .sfa_meta_support(object, data)
    attr(out, "conditioning") <- control$conditioning
    attr(out, "efficiencyTarget") <- if (conditional) {
      "Joint conditional expectation"
    } else {
      "Unconditional expectation"
    }
    attr(
      out,
      "intervalScope"
    ) <- "Latent predictive intervals at fixed fitted parameters"
    attr(out, "correlation") <- Rho
    attr(out, "posteriorDiagnostics") <- posterior
    attr(out, "winnerProbabilities") <- winner
    attr(out, "numericalControl") <- control
    if (control$keepDraws) {
      attr(out, "draws") <- stored
    }
    out
  })
}

# Normalize native family efficiency ----------
.sfa_meta_native_efficiency <- function(fit, data, level) {
  logged <- fit$logDepVar
  # Raw conditional U is invariant to this reporting flag;
  # the log branch avoids positivity checks for additive ratios that this
  # wrapper discards.
  fit$logDepVar <- TRUE
  e <- efficiencies(fit, newData = data, level = level)
  out <- data.frame(u = if (fit$udist == "uniform") e$u1 else e$u)
  if (logged) {
    out$bc <- if (fit$udist == "uniform") e$teBC1 else e$teBC
  }
  out
}

# Evaluate conditional own-group inefficiency ----------
.sfa_meta_own_efficiency <- function(object, data, label, level) {
  out <- data.frame(group_u = rep(NA_real_, nrow(data)))
  if (object$logDepVar) {
    out$group_teBC <- NA_real_
  }
  for (g in object$groupNames) {
    at <- which(label == g)
    if (!length(at)) {
      next
    }
    v <- .sfa_meta_native_efficiency(
      object$groups[[g]],
      data[at, , drop = FALSE],
      level
    )
    out$group_u[at] <- v$u
    if (object$logDepVar) out$group_teBC[at] <- v$bc
  }
  out
}

# Evaluate deterministic technology gaps and efficiency indices ----------
.sfa_meta_efficiency <- function(
  object,
  newData = NULL,
  level = .95,
  metaControl = list()
) {
  .sfa_meta_require_current(object)
  level <- .sfa_level(level)
  if (object$approach == "amsler") {
    control <- if (length(metaControl)) {
      .sfa_meta_evaluation_control(object, metaControl)
    } else {
      object$metaControl
    }
    return(.sfa_meta_amsler(object, newData, level, control))
  }
  if (length(metaControl)) {
    stop(
      "Post-fit metaControl overrides apply only to Amsler evaluation.",
      call. = FALSE
    )
  }
  prep <- .sfa_meta_data(object, newData, response = TRUE)
  data <- prep$data
  own <- .sfa_meta_own_efficiency(object, data, prep$group, level)
  p <- .sfa_meta_group_predictions(object, data, prep$group, drivers = FALSE)
  group_m <- p$frontier[cbind(
    seq_len(nrow(data)),
    match(prep$group, object$groupNames)
  )]
  if (object$approach == "battese") {
    X <- .sfa_meta_design(
      object$metaControl$formula,
      data,
      object$meta$design
    )$X
    meta_m <- drop(X %*% object$meta$coefficients)
    gap <- object$S * (meta_m - group_m)
    tol <- object$metaControl$solverTolerance *
      pmax(1, abs(meta_m), abs(group_m))
    violation <- gap < -tol
    gap[!violation & gap < 0] <- 0
    out <- cbind(
      data.frame(group = prep$group),
      own,
      gap_u = gap,
      meta_u = own$group_u + gap,
      frontier_mean = meta_m,
      envelopeViolation = violation
    )
    out$meta_u[violation] <- NA_real_
    if (object$logDepVar) {
      out$gap_teBC <- exp(-gap)
      out$gap_teBC[violation] <- NA_real_
      out$meta_teBC <- own$group_teBC * out$gap_teBC
    }
    attr(
      out,
      "efficiencyTarget"
    ) <- "Conditional group efficiency times fixed deterministic gap ratio"
  } else {
    new <- data
    new$.sfa_meta_response <- group_m
    e <- .sfa_meta_native_efficiency(object$meta$fit, new, level)
    out <- cbind(
      data.frame(group = prep$group),
      own,
      gap_u = e$u,
      meta_u = own$group_u + e$u
    )
    X <- .sfa_meta_matrices(object$meta$fit, new, "Xvar")$Xvar
    out$frontier_mean <- drop(X %*% coef(object$meta$fit)[seq_len(ncol(X))])
    if (object$logDepVar) {
      out$gap_teBC <- e$bc
      out$meta_teBC_product <- own$group_teBC * e$bc
    }
    attr(
      out,
      "efficiencyTarget"
    ) <- "Huang published product of separately predicted two-stage efficiency indices"
  }
  if (object$logDepVar) {
    out$group_teJLMS <- exp(-out$group_u)
    out$gap_teJLMS <- exp(-out$gap_u)
    out$meta_teJLMS <- exp(-out$meta_u)
  }
  rownames(out) <- rownames(data)
  attr(out, "rangeExtrapolation") <- .sfa_meta_support(object, data)
  attr(out, "conditioning") <- "conditional"
  out
}
