################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Nested technology/status membership in the common component engine
#-------------------------------------------------------------------------------

# Map paired branches to technology-specific structural coefficients ----------
.sfa_nlc_map <- function(spec) {
  J <- spec$K %/% 2L
  labels <- character()
  ids <- new.env(parent = emptyenv())
  for (k in seq_len(spec$K)) {
    component <- spec$classes[[k]]
    roles <- .sfa_lcm_indices(component)
    role <- character(length(component$index))
    position <- integer(length(role))
    for (n in names(roles)) {
      role[roles[[n]]] <- n
      position[roles[[n]]] <- seq_along(roles[[n]])
    }
    j <- (k + 1L) %/% 2L
    keys <- paste(j, role, position, sep = "|")
    display <- paste0("Tech", j, "_", role, "_", component$localnames)
    component$index <- vapply(
      seq_along(keys),
      function(i) {
        if (!exists(keys[i], ids, inherits = FALSE)) {
          labels <<- c(labels, tail(make.unique(c(labels, display[i])), 1L))
          assign(keys[i], length(labels), ids)
        }
        get(keys[i], ids, inherits = FALSE)
      },
      integer(1)
    )
    spec$classes[[k]] <- component
  }
  spec$membership <- matrix(
    length(labels) + seq_len(ncol(spec$Zvar) * (J - 1L)),
    nrow = ncol(spec$Zvar),
    ncol = J - 1L
  )
  for (j in seq_len(J - 1L)) {
    labels <- c(labels, paste0("PrTech", j, "_", colnames(spec$Zvar)))
  }
  for (j in seq_len(J)) {
    q <- spec$behavior[[j]]
    q$index <- length(labels) + seq_len(ncol(q$Qvar))
    labels <- c(labels, paste0("SFTech", j, "_", colnames(q$Qvar)))
    spec$behavior[[j]] <- q
  }
  spec$parnames <- labels
  spec$nParm <- length(labels)
  spec$structured <- TRUE
  spec$linkF <- "nested"
  spec$mixtureKind <- "nlc"
  spec$nTechnologies <- J
  spec$sharing <- list(
    frontier = "within technology",
    noise = "within technology",
    inefficiency = FALSE
  )
  spec
}

# Evaluate flat or hierarchical membership probabilities ----------
.sfa_lcm_gate <- function(p, spec) {
  if (!identical(spec$mixtureKind, "nlc")) {
    theta <- matrix(p[as.vector(spec$membership)], ncol = spec$K - 1L)
    return(.sfa_mixture_gate(
      cbind(spec$Zvar %*% theta, 0),
      spec$linkF %||% "logit"
    ))
  }
  J <- length(spec$behavior)
  n <- nrow(spec$Zvar)
  theta <- matrix(
    p[as.vector(spec$membership)],
    nrow = ncol(spec$Zvar),
    ncol = J - 1L
  )
  tech <- .sfa_lcm_logsoftmax(cbind(spec$Zvar %*% theta, 0))
  lp <- matrix(0, n, 2L * J)
  q <- matrix(0, n, J)
  for (j in seq_len(J)) {
    b <- spec$behavior[[j]]
    eta <- drop(b$Qvar %*% p[b$index])
    branch <- cbind(plogis(eta, log.p = TRUE), plogis(-eta, log.p = TRUE))
    lp[, c(2L * j - 1L, 2L * j)] <- tech[, j] + branch
    q[, j] <- exp(branch[, 1L])
  }
  list(
    log_prior = lp,
    prior = exp(lp),
    technology = exp(tech),
    log_technology = tech,
    branch = q,
    link = "nested"
  )
}

# Require the current hierarchical membership and coefficient maps ----------
.sfa_nlc_require <- function(object) {
  if (
    !identical(object$nlcVersion, 2L) ||
      !identical(object$lcmVersion, 2L) ||
      !identical(object$mixtureVersion, 2L) ||
      length(object$behavior) != object$nTechnologies ||
      length(object$classes) != 2L * object$nTechnologies
  ) {
    stop(
      "Refit this saved nested mixture with sfanlccross() before requesting post-estimation results.",
      call. = FALSE
    )
  }
  invisible(object)
}

# Rebuild both membership layers from saved designs ----------
.sfa_nlc_prior <- function(object, newData = NULL) {
  .sfa_nlc_require(object)
  data <- newData %||% object$modelData
  Z <- .sfa_lcm_design(
    object$membershipFormula,
    object$membershipInfo,
    data,
    "Zvar"
  )$Zvar
  behavior <- lapply(object$behavior, function(b) {
    b$Qvar <- .sfa_lcm_design(b$formula, b$modelInfo, data, "Qvar")$Qvar
    b
  })
  spec <- list(
    mixtureKind = "nlc",
    Zvar = Z,
    membership = object$membership,
    behavior = behavior
  )
  gate <- .sfa_lcm_gate(object$mlParam, spec)
  if (anyNA(gate$log_prior) || any(gate$log_prior == Inf)) {
    stop("Nonfinite nested membership predictors.", call. = FALSE)
  }
  dimnames(gate$prior) <- dimnames(gate$log_prior) <- list(
    rownames(data),
    .sfa_nlc_leaf_names(object$nTechnologies)
  )
  dimnames(gate$technology) <- dimnames(gate$branch) <- list(
    rownames(data),
    paste0("technology", seq_len(object$nTechnologies))
  )
  c(
    list(
      prior = gate$prior,
      log_prior = gate$log_prior,
      Zvar = Z,
      behavior = behavior
    ),
    list(gate = gate)
  )
}

# Name interleaved continuous and exact-zero terminal branches ----------
.sfa_nlc_leaf_names <- function(J) {
  as.vector(rbind(
    paste0("technology", seq_len(J), "_SF"),
    paste0("technology", seq_len(J), "_zero")
  ))
}

# Differentiate log branch priors by membership design columns ----------
.sfa_mixture_column_directions <- function(object, newData = NULL) {
  g <- .sfa_lcm_prior(object, newData)
  n <- nrow(g$prior)
  K <- ncol(g$prior)
  nested <- identical(object$mixtureKind, "nlc")
  columns <- unique(c(
    colnames(g$Zvar),
    if (nested) {
      unlist(
        lapply(g$behavior, function(b) colnames(b$Qvar)),
        use.names = FALSE
      )
    }
  ))
  columns <- setdiff(columns, "(Intercept)")
  ans <- array(
    0,
    c(n, K, length(columns)),
    dimnames = list(rownames(g$prior), colnames(g$prior), columns)
  )
  G <- if (nested) object$nTechnologies else K
  theta <- cbind(
    matrix(
      object$mlParam[as.vector(object$membership)],
      nrow = ncol(g$Zvar),
      ncol = G - 1L
    ),
    0
  )
  for (v in columns) {
    dtech <- matrix(0, n, G)
    if (v %in% colnames(g$Zvar)) {
      dtech <- matrix(rep(theta[match(v, colnames(g$Zvar)), ], each = n), n, G)
    }
    if (!nested) {
      ans[,, v] <- .sfa_mixture_gate_direction(g$gate, dtech)
    } else {
      dtech <- dtech - rowSums(g$gate$technology * dtech)
      for (j in seq_len(G)) {
        b <- g$behavior[[j]]
        a <- if (v %in% colnames(b$Qvar)) {
          object$mlParam[b$index[match(v, colnames(b$Qvar))]]
        } else {
          0
        }
        ans[, 2L * j - 1L, v] <- dtech[, j] + (1 - g$gate$branch[, j]) * a
        ans[, 2L * j, v] <- dtech[, j] - g$gate$branch[, j] * a
      }
    }
  }
  ans
}

# Build covariate Jacobians for both membership layers ----------
.sfa_nlc_pe_builder <- function(object) {
  builders <- c(
    list(.pe_builder(
      object$membershipFormula,
      object$membershipInfo,
      object$modelData,
      "Zvar"
    )),
    lapply(object$behavior, function(b) {
      .pe_builder(b$formula, b$modelInfo, object$modelData, "Qvar")
    })
  )
  list(
    variables = unique(unlist(
      lapply(builders, `[[`, "variables"),
      use.names = FALSE
    )),
    calls = unlist(lapply(builders, `[[`, "calls"), recursive = FALSE),
    row_local = all(vapply(builders, `[[`, logical(1), "row_local")),
    build = function(data) list(Zvar = .sfa_nlc_prior(object, data)$log_prior)
  )
}

# Expand technologies to paired leaves and fit the mixture ----------
.sfa_nlc_dispatch <- function(call, caller, frame) {
  fields <- setdiff(
    names(formals(.sfa_lcm_fit)),
    c("subset", "weights", ".call", ".caller", ".structured", "intControl")
  )
  a <- mget(
    intersect(fields, ls(frame, all.names = TRUE)),
    frame,
    inherits = FALSE
  )
  J <- a$lcmClasses
  if (is.null(J)) {
    J <- max(2L, length(a$udist))
  }
  J <- .sfa_number(J, "lcmClasses (technologies)", 1, 10, integer = TRUE)
  a$udist <- unname(vapply(
    .sfa_lcm_list(a$udist, J, "udist"),
    function(d) .sfacross_family(d)$name,
    ""
  ))
  if (any(a$udist == "zero")) {
    stop(
      paste0(
        "Supply continuous distributions only; ",
        "zero branches are added internally."
      ),
      call. = FALSE
    )
  }
  a$scaling <- .sfa_lcm_list(a$scaling, J, "scaling")
  if (!is.logical(a$scaling) || anyNA(a$scaling)) {
    stop("'scaling' must be logical.", call. = FALSE)
  }
  if (is.null(a$data)) {
    f <- if (inherits(a$formula, "formula")) a$formula else a$formula[[1L]]
    a$data <- environment(f)
  }
  for (field in c("formula", "muhet", "uhet", "vhet")) {
    f <- .sfa_lcm_list(a[[field]], J, field, TRUE)
    a[[field]] <- rep(f, each = 2L)
  }
  a$udist <- as.vector(rbind(a$udist, "zero"))
  a$scaling <- as.vector(rbind(a$scaling, FALSE))
  if (length(a$intRule) > 1L) {
    rules <- .sfa_lcm_list(a$intRule, J, "intRule")
    a$intRule <- as.vector(rbind(rules, "analytic"))
  }
  for (field in c("Nodes", "deAdaptive")) {
    if (length(a[[field]]) > 1L) {
      values <- .sfa_lcm_list(a[[field]], J, field)
      a[[field]] <- as.vector(rbind(values, values))
    }
  }
  sfhet <- .sfa_lcm_list(get("sfhet", frame), J, "sfhet", TRUE)
  if (J == 1L) {
    a$thet <- ~1
  }
  a$lcmClasses <- 2L * J
  a$intControl <- list()
  a$.structured <- list(kind = "nlc", sfhet = sfhet)
  a$.call <- call
  a$.caller <- caller
  do.call(.sfa_lcm_fit, a, quote = TRUE)
}

# Aggregate joint probabilities and within-technology posteriors ----------
.sfa_nlc_probabilities <- function(object, newData = NULL, posterior = TRUE) {
  g <- .sfa_nlc_prior(object, newData)
  odd <- seq.int(1L, object$nClasses, 2L)
  out <- list(
    prior = g$gate$technology,
    branch_prior = g$gate$branch,
    joint_prior = g$prior
  )
  if (!posterior) {
    return(out)
  }
  p <- .sfa_lcm_post(object, newData)
  tech <- p$posterior[, odd, drop = FALSE] +
    p$posterior[, odd + 1L, drop = FALSE]
  conditional <- matrix(
    NA_real_,
    nrow(tech),
    ncol(tech),
    dimnames = dimnames(tech)
  )
  for (j in seq_along(odd)) {
    pair <- odd[j] + 0:1
    # The technology prior cancels;
    # evaluate the pair locally even when its overall posterior is below
    # floating-point range.
    b <- g$behavior[[j]]
    eta <- drop(b$Qvar %*% object$mlParam[b$index])
    lp <- cbind(plogis(eta, log.p = TRUE), plogis(-eta, log.p = TRUE))
    conditional[, j] <- .sfa_lcm_joint(
      p$log_density[, pair, drop = FALSE],
      lp
    )$posterior[, 1L]
  }
  conditional[!p$active, ] <- NA_real_
  dimnames(tech) <- dimnames(conditional) <- dimnames(out$prior)
  dimnames(p$posterior) <- dimnames(out$joint_prior)
  MAP <- rep(NA_integer_, nrow(tech))
  MAP[p$active] <- max.col(
    tech[p$active, , drop = FALSE],
    ties.method = "first"
  )
  c(
    out,
    list(
      posterior = tech,
      branch_posterior = conditional,
      joint_posterior = p$posterior,
      prob_zero = rowSums(p$posterior[, odd + 1L, drop = FALSE]),
      technology_MAP = MAP,
      post = p
    )
  )
}

# Summarize posterior support alongside weighted results ----------
.sfa_nlc_support <- function(object) {
  p <- .sfa_nlc_probabilities(object)
  w <- object$dataTable$weights
  odd <- seq.int(1L, object$nClasses, 2L)
  at <- w > 0
  data.frame(
    technology = seq_len(object$nTechnologies),
    distribution = object$technologyDistributions,
    posterior_mass = colSums(p$posterior[at, , drop = FALSE] * w[at]) /
      sum(w[at]),
    SF_mass = colSums(p$joint_posterior[at, odd, drop = FALSE] * w[at]) /
      sum(w[at]),
    zero_mass = colSums(p$joint_posterior[at, odd + 1L, drop = FALSE] * w[at]) /
      sum(w[at]),
    MAP_count = tabulate(p$technology_MAP[at], nbins = object$nTechnologies),
    row.names = NULL
  )
}

# Combine leaf expectations by technology and status ----------
.sfa_nlc_efficiencies <- function(
  object,
  level = .95,
  newData = NULL,
  details = FALSE
) {
  .sfa_nlc_require(object)
  leaf <- .sfa_lcm_efficiencies(object, level, newData, TRUE)
  p <- .sfa_nlc_probabilities(object, newData)
  odd <- seq.int(1L, object$nClasses, 2L)
  tech <- lapply(seq_along(odd), function(j) {
    continuous <- leaf$by_class[[odd[j]]]
    rho <- p$branch_posterior[, j]
    value <- data.frame(
      u = rho * .sfa_lcm_field(continuous, "u"),
      prob_zero = 1 - rho,
      row.names = rownames(continuous)
    )
    if (isTRUE(object$logDepVar)) {
      value$teJLMS <- exp(-value$u)
      for (field in c("teBC", "teBC_reciprocal")) {
        b <- .sfa_lcm_field(continuous, field)
        if (!is.null(b)) value[[field]] <- (1 - rho) + rho * b
      }
    }
    value
  })
  names(tech) <- paste0("technology", seq_along(tech))
  combined <- leaf$combined[,
    !grepl("_MAP$", names(leaf$combined)),
    drop = FALSE
  ]
  combined$technology_MAP <- p$technology_MAP
  at <- which(!is.na(p$technology_MAP))
  for (field in intersect(
    c("u", "teJLMS", "teBC", "teBC_reciprocal"),
    names(tech[[1L]])
  )) {
    M <- do.call(cbind, lapply(tech, `[[`, field))
    value <- rep(NA_real_, nrow(M))
    value[at] <- M[cbind(at, p$technology_MAP[at])]
    combined[[paste0(field, "_MAP")]] <- value
  }
  if (details) {
    return(list(
      combined = combined,
      by_technology = tech,
      continuous_branch = stats::setNames(leaf$by_class[odd], names(tech)),
      by_branch = stats::setNames(
        leaf$by_class,
        .sfa_nlc_leaf_names(object$nTechnologies)
      ),
      prior = p$prior,
      posterior = p$posterior,
      branch_prior = p$branch_prior,
      branch_posterior = p$branch_posterior,
      joint_prior = p$joint_prior,
      joint_posterior = p$joint_posterior,
      technology_MAP = p$technology_MAP
    ))
  }
  out <- combined
  for (j in seq_along(tech)) {
    v <- tech[[j]]
    names(v) <- paste0(names(v), "_t", j)
    out <- data.frame(out, v, check.names = FALSE)
  }
  out
}

# Predict technology, status and response targets ----------
.sfa_nlc_predict <- function(
  object,
  newdata = NULL,
  type = "posterior",
  newData = newdata,
  ...,
  level = .95,
  details = FALSE
) {
  newData <- .sfa_predict_data(newdata, newData, list(...))
  .sfa_nlc_require(object)
  type <- match.arg(
    type,
    c(
      "posterior",
      "prior",
      "class",
      "efficiency",
      "frontier",
      "response",
      "log_density",
      "branch_prior",
      "branch_posterior",
      "joint_prior",
      "joint_posterior",
      "prob_zero"
    )
  )
  .sfa_logical(details, "details")
  if (details && type != "efficiency") {
    stop(
      "'details' is available only for efficiency prediction.",
      call. = FALSE
    )
  }
  if (type == "efficiency") {
    return(.sfa_nlc_efficiencies(object, level, newData, details))
  }
  if (type %in% c("prior", "branch_prior", "joint_prior")) {
    # Scope-specific prediction needs no response or regressors from the other
    # layer.
    data <- newData %||% object$modelData
    if (type == "prior") {
      Z <- .sfa_lcm_design(
        object$membershipFormula,
        object$membershipInfo,
        data,
        "Zvar"
      )$Zvar
      theta <- matrix(
        object$mlParam[as.vector(object$membership)],
        nrow = ncol(Z),
        ncol = object$nTechnologies - 1L
      )
      ans <- exp(.sfa_lcm_logsoftmax(cbind(Z %*% theta, 0)))
      dimnames(ans) <- list(
        rownames(data),
        paste0("technology", seq_len(object$nTechnologies))
      )
      return(ans)
    }
    if (type == "branch_prior") {
      ans <- do.call(
        cbind,
        lapply(object$behavior, function(b) {
          Q <- .sfa_lcm_design(b$formula, b$modelInfo, data, "Qvar")$Qvar
          plogis(drop(Q %*% object$mlParam[b$index]))
        })
      )
      dimnames(ans) <- list(
        rownames(data),
        paste0("technology", seq_len(object$nTechnologies))
      )
      return(ans)
    }
    return(.sfa_nlc_prior(object, newData)$prior)
  }
  if (type %in% c("frontier", "response")) {
    ans <- .sfa_mixture_predict(object, newData = newData, type = type)
    if (type == "frontier") {
      ans <- ans[, seq.int(1L, object$nClasses, 2L), drop = FALSE]
      colnames(ans) <- paste0("technology", seq_len(object$nTechnologies))
    }
    return(ans)
  }
  p <- .sfa_nlc_probabilities(object, newData)
  if (type == "class") {
    return(.sfa_predict_rows(p$technology_MAP, p$post$data))
  }
  if (type == "prob_zero") {
    return(.sfa_predict_rows(p$prob_zero, p$post$data))
  }
  if (type == "log_density") {
    return(.sfa_predict_rows(p$post$log_mixture, p$post$data))
  }
  p[[type]]
}
