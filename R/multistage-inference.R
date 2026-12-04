################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Bootstrap inference for endogenous frontiers and known-group metafrontiers
#-------------------------------------------------------------------------------

# Endogeneity correction SFA inference ----------
## Refit all reduced-form and frontier stages ----------
.sfa_endo_refit <- function(object, data, weights) {
  .sfa_endo_require(object)
  forms <- object$formulas
  for (nm in names(forms)) {
    forms[[nm]] <- .sfa_freeze_formula(forms[[nm]], object$designs[[nm]]$terms)
  }
  lhs <- stats::as.formula(
    call("~", object$formula[[2L]]),
    env = environment(object$formula)
  )
  lhs <- .sfa_freeze_formula(lhs, object$responseTerms)
  f <- stats::as.formula(
    call("~", lhs[[2L]], forms$X[[2L]]),
    env = environment(object$formula)
  )
  control <- object$optimizerControl %||% object$control
  control$printInfo <- NULL
  control$warmStart <- FALSE
  control$warn_nonconvergence <- FALSE
  sfaendocross(
    f,
    object$endogenous,
    forms$Q,
    data,
    uhet = forms$U,
    vhet = forms$W,
    S = object$S,
    logDepVar = object$logDepVar,
    estimator = object$estimator,
    udist = object$udist,
    scaling = object$scaling,
    muhet = forms$A %||% ~1,
    intRule = object$integration$rule,
    Nodes = object$Nodes,
    simType = object$simulation$simType,
    Nsim = object$simulation$Nsim,
    seed = object$simulation$seed,
    prime = object$simulation$prime,
    burn = object$simulation$burn,
    leap = object$simulation$leap,
    antithetics = object$simulation$antithetics,
    deAdaptive = object$deAdaptive %||% TRUE,
    printInfo = FALSE,
    weights = weights,
    wscale = object$wscale,
    start = unname(object$mlParam),
    method = object$method,
    itermax = object$itermax,
    optimSequence = object$optimSequence,
    control = control
  )
}

## Propagate sampling uncertainty ----------
.sfa_endo_bootstrap <- function(object, control) {
  .sfa_legacy_bootstrap(object, control, meta = FALSE)
}

# Metafrontier inference ----------
# Collect comparable coefficients ----------
.sfa_meta_statistics <- function(object, template = object, summaries = FALSE) {
  values <- labels <- list()
  for (g in template$groupNames) {
    p <- coef(object$groups[[g]])
    ref <- coef(template$groups[[g]])
    if (length(p) != length(ref)) {
      stop("Bootstrap group parameter dimension changed.", call. = FALSE)
    }
    if (!identical(names(p), names(ref))) {
      data <- template$modelData[
        as.character(template$modelData[[template$groupName]]) == g,
        ,
        drop = FALSE
      ]
      a <- .sfa_meta_matrices(object$groups[[g]], data)
      b <- .sfa_meta_matrices(template$groups[[g]], data)
      if (
        !isTRUE(all.equal(
          unname(a),
          unname(b),
          check.attributes = FALSE,
          tolerance = 1e-10
        ))
      ) {
        stop("Bootstrap group parameter basis changed.", call. = FALSE)
      }
    }
    values[[g]] <- unname(p)
    labels[[g]] <- paste0("group[", g, "]::", names(ref))
  }
  if (object$approach != "amsler") {
    p <- coef(object, "meta")
    ref <- coef(template, "meta")
    if (length(p) != length(ref)) {
      stop("Bootstrap meta parameter dimension changed.", call. = FALSE)
    }
    if (!identical(names(p), names(ref))) {
      a <- if (object$approach == "battese") {
        .sfa_meta_design(
          object$metaControl$formula,
          template$modelData,
          object$meta$design
        )$X
      } else {
        .sfa_meta_matrices(object$meta$fit, template$modelData)
      }
      b <- if (template$approach == "battese") {
        .sfa_meta_design(
          template$metaControl$formula,
          template$modelData,
          template$meta$design
        )$X
      } else {
        .sfa_meta_matrices(template$meta$fit, template$modelData)
      }
      if (
        !isTRUE(all.equal(
          unname(a),
          unname(b),
          check.attributes = FALSE,
          tolerance = 1e-10
        ))
      ) {
        stop("Bootstrap meta parameter basis changed.", call. = FALSE)
      }
    }
    values$meta <- unname(p)
    labels$meta <- paste0("meta::", names(ref))
  }
  out <- stats::setNames(
    unlist(values, use.names = FALSE),
    unlist(labels, use.names = FALSE)
  )
  if (summaries) {
    e <- efficiencies(object, newData = template$modelData)
    fields <- intersect(
      c(
        "group_u",
        "gap_u",
        "meta_u",
        "group_teBC",
        "gap_teBC",
        "meta_teBC",
        "meta_teBC_product"
      ),
      names(e)
    )
    metrics <- vapply(
      e[fields],
      function(x) stats::weighted.mean(x, template$fitWeights),
      numeric(1)
    )
    out <- c(out, stats::setNames(metrics, paste0("mean::", fields)))
  }
  out
}

# Refit every group and the requested meta engine ----------
.sfa_meta_refit <- function(object, data) {
  specs <- object$groupSpecs
  for (g in object$groupNames) {
    fit <- object$groups[[g]]
    specs[[g]] <- .sfa_control_args(specs[[g]])
    specs[[g]]$printInfo <- FALSE
    specs[[g]]$control$warn_nonconvergence <- FALSE
    for (nm in c("formula", "muhet", "uhet", "vhet")) {
      specs[[g]][[nm]] <- .sfa_freeze_formula(
        specs[[g]][[nm]],
        fit$modelInfo$terms
      )
    }
    specs[[g]]$start <- unname(coef(fit))
  }
  common <- .sfa_control_args(object$commonControl)
  common$printInfo <- FALSE
  common$control$warn_nonconvergence <- FALSE
  mc <- object$metaControl
  if (object$approach == "battese") {
    mc$formula <- .sfa_freeze_formula(mc$formula, object$meta$design$terms)
  }
  if (object$approach == "huang") {
    mc$fitControl <- .sfa_control_args(mc$fitControl)
    mc$fitControl$printInfo <- FALSE
    mc$fitControl$control$warn_nonconvergence <- FALSE
    trained <- object$meta$fit$modelInfo$terms
    for (nm in c("formula", "muhet", "uhet", "vhet")) {
      mc[[nm]] <- .sfa_freeze_formula(mc[[nm]], trained)
    }
    mc$fitControl$start <- if (isTRUE(object$meta$initialization$automatic)) {
      NULL
    } else {
      unname(coef(object$meta$fit))
    }
  }
  w <- data$.sfa_meta_boot_weight
  data$.sfa_meta_boot_weight <- NULL
  do.call(
    sfametacross,
    c(
      list(
        formula = object$formula,
        ghet = object$ghet,
        data = data,
        approach = object$approach,
        groupControl = specs,
        metaControl = mc,
        weights = w,
        wscale = object$wscale,
        S = object$S,
        logDepVar = object$logDepVar,
        inference = list(method = "none")
      ),
      common
    )
  )
}

# Propagate first-stage uncertainty ----------
.sfa_meta_bootstrap <- function(object, control) {
  .sfa_legacy_bootstrap(object, control, meta = TRUE)
}
