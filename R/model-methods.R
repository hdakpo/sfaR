################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Shared model specifications and standard R methods
#-------------------------------------------------------------------------------

# Capture resolved refitting arguments without data or native objects ----------
.sfa_refit_record <- function(fun, frame, exclude = character()) {
  fields <- setdiff(
    names(formals(get(fun, mode = "function"))),
    c(
      "...",
      "data",
      "subset",
      "weights",
      "start",
      "startList",
      "bootstrap",
      "inference",
      ".call",
      ".caller",
      exclude
    )
  )
  args <- list()
  for (n in fields) {
    z <- tryCatch(get(n, frame, inherits = FALSE), error = function(e) NULL)
    if (!is.null(z)) args[[n]] <- z
  }
  if (exists("optimizerControl", frame, inherits = FALSE)) {
    args$control <- get("optimizerControl", frame, inherits = FALSE)
  }
  list(fun = fun, args = .sfa_control_args(args, fun))
}

# Select a single stored equation and its trained terms ----------
.sfa_equation <- function(
  object,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (inherits(object, "sfabiecross") && equation == "bound") {
    if (!object$estimatedBound) {
      stop("A fixed numeric bound has no fitted equation.", call. = FALSE)
    }
    return(list(
      formula = object$boundDesign$formula,
      trained = object$boundDesign$info$terms,
      data = object$modelData,
      info = object$boundDesign$info,
      field = "Qvar"
    ))
  }
  if (inherits(object, "sfametacross")) {
    return(.sfa_equation(
      .sfa_meta_stage(object, stage, group),
      equation,
      component
    ))
  }
  if (inherits(object, "sfamixturecross")) {
    if (equation == "membership") {
      return(list(
        formula = object$membershipFormula,
        trained = object$membershipInfo$terms,
        data = object$modelData,
        info = object$membershipInfo,
        field = "Zvar"
      ))
    }
    if (is.null(component)) {
      stop("Select one mixture component explicitly.", call. = FALSE)
    }
    component <- .sfa_number(
      component,
      "component",
      1,
      object$nClasses,
      integer = TRUE
    )
    child <- .sfa_lcm_class_object(object, component)
    return(.sfa_equation(child, equation))
  }
  if (inherits(object, "sfaselectioncross")) {
    if (equation == "selection") {
      return(list(
        formula = object$selectionF,
        trained = object$selectionTerms,
        data = object$modelData,
        contrasts = attr(object$Z, "contrasts")
      ))
    }
    if (identical(object$switchingVersion, 2L)) {
      if (is.null(component)) {
        stop("Select component=1 or 0 for switching equations.", call. = FALSE)
      }
      if (!component %in% c(0, 1)) {
        stop("Switching component must be 1 or 0.", call. = FALSE)
      }
      return(.sfa_equation(
        object$componentFits[[if (component == 1) 1L else 2L]],
        equation
      ))
    }
    # Its Formula and trained frontier terms have the ordinary equation layout.
  }
  if (inherits(object, "sfaendocross")) {
    field <- switch(
      equation,
      frontier = "X",
      scale = "U",
      noise = "W",
      location = "A",
      instruments = "Q",
      stop("Unknown endogenous equation.", call. = FALSE)
    )
    f <- object$formulas[[field]]
    if (is.null(f)) {
      stop("That equation is absent from this model.", call. = FALSE)
    }
    if (equation == "frontier") {
      f <- stats::as.formula(
        call("~", object$formula[[2L]], f[[2L]]),
        env = environment(f)
      )
    }
    return(list(
      formula = f,
      trained = object$designs[[field]]$terms,
      data = object$modelData,
      design = object$designs[[field]]
    ))
  }
  if (!inherits(object, c("sfacross", "sfaselectioncross"))) {
    stop("Supply a fitted frontier model.", call. = FALSE)
  }
  field <- switch(
    equation,
    frontier = "Xvar",
    scale = "uHvar",
    noise = "vHvar",
    location = "muHvar",
    stop("Unknown model equation.", call. = FALSE)
  )
  rhs <- .sfa_rhs(object$modelInfo, field)
  if (is.null(rhs)) {
    stop("That equation is absent from this model.", call. = FALSE)
  }
  f <- stats::formula(
    object$formula,
    lhs = as.integer(equation == "frontier"),
    rhs = rhs
  )
  list(
    formula = f,
    trained = object$modelInfo$terms,
    data = object$modelData,
    info = object$modelInfo,
    field = field
  )
}

# Evaluate an equation using its fitted transformation basis ----------
.sfa_equation_frame <- function(e, data = e$data, response = TRUE) {
  f <- e$formula
  if (!response) {
    f <- stats::delete.response(stats::terms(f))
  }
  tt <- if (!is.null(e$trained)) {
    .sfa_prediction_terms(f, e$trained)
  } else {
    stats::terms(f)
  }
  levels <- e$info$xlevels %||% e$design$xlevels
  keys <- vapply(as.list(attr(tt, "variables"))[-1L], .sfa_terms_key, "")
  stats::model.frame(
    tt,
    data = data,
    na.action = stats::na.pass,
    xlev = levels[intersect(names(levels), keys)]
  )
}

#' Retrieve fitted frontier equations and estimation designs
#'
#' Retrieve equations and model matrices using the stored estimation rows and
#' fitted transformation bases, without reevaluating the original call.
#' @name frontier-model-methods
#' @param x,object,formula A fitted frontier model.
#' @param equation One of `"frontier"`, `"scale"`, `"noise"`, `"location"`,
#'   `"membership"` or `"selection"`, where applicable.
#'   Endogenous models also support `"instruments"`.
#' @param component Explicit terminal component number for a mixture.
#'   Nested components retain SF/zero ordering.
#'   Switching equations use 1 or 0.
#' @param stage Metafrontier fitted stage, `"groups"` or `"meta"`.
#' @param group One observed group label, required for the group stage.
#' @param formula.
#' Optional updated frontier formula for `update()`.
#' @param evaluate Return the refitted model when `TRUE`;
#'   `FALSE` returns a refit call.
#' @param ...
#' For `update()`, named fitting arguments to replace.
#'   Other accessors reject unused arguments.
#' @details
#' `model.frame()` returns evaluated variables for the selected equation,
#' including transformed terms and retained missing outcomes for selection.
#' `model.matrix()` returns its trained design columns.
#' `formula()` returns the selected equation and `terms()` its trained terms.
#' Specify the mixture component or metafrontier group/stage explicitly when
#' more than one fitted equation is available.
#' `update()` defaults to retained estimation rows and their fitted weights.
#' Supply new `data` explicitly to change this sample.
#' Original bootstrap results are not carried into a refit.
#' @return An equation formula, terms object, model frame, design matrix,
#' refitted model, or unevaluated refit call.
#' @seealso \code{\link{sfacross}}, \code{\link{bootstrapSFA}},
#' \code{\link{predict}}
NULL

#' @rdname frontier-model-methods
#' @export
formula.sfacross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  e$formula
}

#' @rdname frontier-model-methods
#' @export
terms.sfacross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  attr(.sfa_equation_frame(e), "terms")
}

#' @rdname frontier-model-methods
#' @export
model.frame.sfacross <- function(
  formula,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(formula, equation, component, stage, group)
  .sfa_equation_frame(e)
}

#' @rdname frontier-model-methods
#' @export
model.matrix.sfacross <- function(
  object,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(object, equation, component, stage, group)
  mf <- .sfa_equation_frame(e)
  stats::model.matrix(
    attr(mf, "terms"),
    mf,
    contrasts.arg = e$info$contrasts[[e$field]] %||%
      e$design$contrasts %||%
      e$contrasts
  )
}

#' @rdname frontier-model-methods
#' @export
update.sfacross <- function(object, formula., ..., evaluate = TRUE) {
  .sfa_update(
    object,
    if (missing(formula.)) NULL else formula.,
    list(...),
    evaluate
  )
}

#' @rdname frontier-model-methods
#' @export
formula.sfamixturecross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  e$formula
}

#' @rdname frontier-model-methods
#' @export
terms.sfamixturecross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  attr(.sfa_equation_frame(e), "terms")
}

#' @rdname frontier-model-methods
#' @export
model.frame.sfamixturecross <- function(
  formula,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(formula, equation, component, stage, group)
  .sfa_equation_frame(e)
}

#' @rdname frontier-model-methods
#' @export
model.matrix.sfamixturecross <- function(
  object,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(object, equation, component, stage, group)
  mf <- .sfa_equation_frame(e)
  stats::model.matrix(
    attr(mf, "terms"),
    mf,
    contrasts.arg = e$info$contrasts[[e$field]] %||%
      e$design$contrasts %||%
      e$contrasts
  )
}

#' @rdname frontier-model-methods
#' @export
update.sfamixturecross <- function(object, formula., ..., evaluate = TRUE) {
  .sfa_update(
    object,
    if (missing(formula.)) NULL else formula.,
    list(...),
    evaluate
  )
}

#' @rdname frontier-model-methods
#' @export
formula.sfalcmcross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  e$formula
}

#' @rdname frontier-model-methods
#' @export
terms.sfalcmcross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  attr(.sfa_equation_frame(e), "terms")
}

#' @rdname frontier-model-methods
#' @export
model.frame.sfalcmcross <- function(
  formula,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(formula, equation, component, stage, group)
  .sfa_equation_frame(e)
}

#' @rdname frontier-model-methods
#' @export
model.matrix.sfalcmcross <- function(
  object,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(object, equation, component, stage, group)
  mf <- .sfa_equation_frame(e)
  stats::model.matrix(
    attr(mf, "terms"),
    mf,
    contrasts.arg = e$info$contrasts[[e$field]] %||%
      e$design$contrasts %||%
      e$contrasts
  )
}

#' @rdname frontier-model-methods
#' @export
update.sfalcmcross <- function(object, formula., ..., evaluate = TRUE) {
  .sfa_update(
    object,
    if (missing(formula.)) NULL else formula.,
    list(...),
    evaluate
  )
}

#' @rdname frontier-model-methods
#' @export
formula.sfaselectioncross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  e$formula
}

#' @rdname frontier-model-methods
#' @export
terms.sfaselectioncross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  attr(.sfa_equation_frame(e), "terms")
}

#' @rdname frontier-model-methods
#' @export
model.frame.sfaselectioncross <- function(
  formula,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(formula, equation, component, stage, group)
  .sfa_equation_frame(e)
}

#' @rdname frontier-model-methods
#' @export
model.matrix.sfaselectioncross <- function(
  object,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(object, equation, component, stage, group)
  mf <- .sfa_equation_frame(e)
  stats::model.matrix(
    attr(mf, "terms"),
    mf,
    contrasts.arg = e$info$contrasts[[e$field]] %||%
      e$design$contrasts %||%
      e$contrasts
  )
}

#' @rdname frontier-model-methods
#' @export
update.sfaselectioncross <- function(object, formula., ..., evaluate = TRUE) {
  .sfa_update(
    object,
    if (missing(formula.)) NULL else formula.,
    list(...),
    evaluate
  )
}

#' @rdname frontier-model-methods
#' @export
formula.sfaendocross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  e$formula
}

#' @rdname frontier-model-methods
#' @export
terms.sfaendocross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  attr(.sfa_equation_frame(e), "terms")
}

#' @rdname frontier-model-methods
#' @export
model.frame.sfaendocross <- function(
  formula,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(formula, equation, component, stage, group)
  .sfa_equation_frame(e)
}

#' @rdname frontier-model-methods
#' @export
model.matrix.sfaendocross <- function(
  object,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(object, equation, component, stage, group)
  mf <- .sfa_equation_frame(e)
  stats::model.matrix(
    attr(mf, "terms"),
    mf,
    contrasts.arg = e$info$contrasts[[e$field]] %||%
      e$design$contrasts %||%
      e$contrasts
  )
}

#' @rdname frontier-model-methods
#' @export
update.sfaendocross <- function(object, formula., ..., evaluate = TRUE) {
  .sfa_update(
    object,
    if (missing(formula.)) NULL else formula.,
    list(...),
    evaluate
  )
}

#' @rdname frontier-model-methods
#' @export
formula.sfametacross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  e$formula
}

#' @rdname frontier-model-methods
#' @export
terms.sfametacross <- function(
  x,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(x, equation, component, stage, group)
  attr(.sfa_equation_frame(e), "terms")
}

#' @rdname frontier-model-methods
#' @export
model.frame.sfametacross <- function(
  formula,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(formula, equation, component, stage, group)
  .sfa_equation_frame(e)
}

#' @rdname frontier-model-methods
#' @export
model.matrix.sfametacross <- function(
  object,
  ...,
  equation = "frontier",
  component = NULL,
  stage = "groups",
  group = NULL
) {
  if (length(list(...))) {
    stop("Unused model accessor arguments.", call. = FALSE)
  }
  e <- .sfa_equation(object, equation, component, stage, group)
  mf <- .sfa_equation_frame(e)
  stats::model.matrix(
    attr(mf, "terms"),
    mf,
    contrasts.arg = e$info$contrasts[[e$field]] %||%
      e$design$contrasts %||%
      e$contrasts
  )
}

#' @rdname frontier-model-methods
#' @export
update.sfametacross <- function(object, formula., ..., evaluate = TRUE) {
  .sfa_update(
    object,
    if (missing(formula.)) NULL else formula.,
    list(...),
    evaluate
  )
}

# Look up an optional equation safely ----------
.sfa_rhs <- function(info, field) {
  if (field %in% names(info$rhs)) info$rhs[[field]] else NULL
}

# Update one or several frontier equations ----------
.sfa_update <- function(
  object,
  modifier = NULL,
  changes = list(),
  evaluate = TRUE
) {
  structural <- c(
    "formula",
    "frontierF",
    "uhet",
    "vhet",
    "muhet",
    "thet",
    "sfhet",
    "udist",
    "scaling",
    "bound"
  )
  if (!is.null(modifier)) {
    field <- if (inherits(object, "sfaselectioncross")) {
      "frontierF"
    } else {
      "formula"
    }
    old <- if (inherits(object, "sfamixturecross")) {
      lapply(object$classes, function(z) {
        stats::formula(z$formula, lhs = 1, rhs = 1)
      })
    } else if (inherits(object, "sfaselectioncross")) {
      if (identical(object$switchingVersion, 2L)) {
        lapply(object$componentFits, function(z) {
          stats::formula(z$formula, lhs = 1, rhs = 1)
        })
      } else {
        stats::formula(object$formula, lhs = 1, rhs = 1)
      }
    } else if (inherits(object, "sfacross")) {
      stats::formula(object$formula, lhs = 1, rhs = 1)
    } else {
      .sfa_refit_spec(object)$args[[field]] %||% object$formula
    }
    change <- function(f) stats::update.formula(f, modifier)
    changes[[field]] <- if (
      is.list(old) && !inherits(old, c("formula", "Formula"))
    ) {
      lapply(old, change)
    } else {
      change(old)
    }
  }
  if (is.null(changes$printInfo)) {
    changes$printInfo <- .sfa_refit_spec(object)$args$printInfo %||% FALSE
  }
  if (
    is.null(changes$control$warn_nonconvergence) &&
      is.null(changes$warn_nonconvergence)
  ) {
    changes$control$warn_nonconvergence <-
      .sfa_refit_spec(object)$args$control$warn_nonconvergence %||% TRUE
  }
  .sfa_refit(
    object,
    changes = changes,
    evaluate = evaluate,
    warmStart = !any(names(changes) %in% structural)
  )
}
