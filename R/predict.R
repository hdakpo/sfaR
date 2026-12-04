################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Predict - Responses, probabilities
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

# Predict function ----------
#' Predict from frontier mixtures, selection models and metafrontiers
#'
#' Compute structural frontiers, response means, probabilities, and conditional
#' efficiency measures from current fitted models.
#'
#' @name predict
#' @param object A current mixture, selection or known-group metafrontier fit.
#'   The selection method also handles the two-frontier `modelType = "lai15"`
#'   specification through the same public interface.
#' @param newdata,newData Optional nonempty data frame.
#'   `newData` is an alias for `newdata`.
#'   Conflicting values are rejected.
#'   Omit both to use retained estimation rows.
#'   Supplied rows are evaluated in their given order without estimation
#'   weights.
#' @param type Prediction target.
#'   For LCM fits, choose `"posterior"` (default), `"prior"`, `"class"`,
#'   `"efficiency"`, `"frontier"`, `"response"`, or `"log_density"`.
#'   For selection fits, choose `"selection"` (default), `"prior"` (an alias
#'   for `"selection"`), `"frontier"`, `"response"`, or `"efficiency"`.
#'   Metafrontier choices are described under Metafrontier predictions below.
#'   Endogenous prediction has a separate help page,
#'   \code{\link{predict.sfaendocross}}.
#' @param level Interval probability passed to \code{\link{efficiencies}}.
#'   See that method for the available measures and interval columns.
#'   This argument is used only with `type = "efficiency"`.
#' @param details For LCM efficiency prediction, return the component tables,
#'   combined table, and membership probabilities.
#'   The default is `FALSE`.
#'   `TRUE` is unavailable for selection fits and other prediction types.
#' @param ... Reserved.
#'   Unused arguments produce an error.
#'
#' @details
#' Selection and switching calculations require fits created by the current
#' \code{\link{sfaselectioncross}} interface.
#' Refit older objects before using these methods.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested technology/status fits share the
#' `sfamixturecross` base class.
#' These models use the same post-estimation methods.
#' Predictions reuse the component coefficient maps and fitted membership link.
#' The exact-zero component contributes zero prior inefficiency to response
#' predictions.
#'
#' The methods reuse fitted terms, factor levels, contrasts and transformation
#' bases to construct prediction matrices.
#' Required equations must be complete and finite.
#' Prediction does not refit the model.
#' Vector names and matrix/data-frame row names preserve prediction row labels.
#' No automatic exponentiation is applied, including when `logDepVar = TRUE`.
#'
#' \strong{Nested technology/status predictions.}
#' For \code{\link{sfanlccross}} fits, prior/posterior probabilities and MAP
#' classification refer to technologies.
#' Additional types `branch_prior` and `branch_posterior` give
#' inefficient-status probabilities conditional on technology.
#' Types `joint_prior` and `joint_posterior` retain all SF/zero branches, and
#' `prob_zero` gives the overall posterior probability of exact efficiency.
#' Frontiers have one column per technology;
#' response means use joint priors.
#' See that model's help for the complete probability and efficiency
#' definitions.
#'
#' \strong{Latent-class predictions.}
#' `type = "frontier"` returns one \eqn{\mathbf{x}_i'\boldsymbol{\beta}_k}
#' column per class and needs only the frontier regressors.
#' `type = "prior"` needs only the membership regressors.
#' `type = "response"` needs the membership, frontier, and prior
#' inefficiency-moment regressors, but does not require the observed response.
#' It returns
#' \deqn{
#'   \sum_{k=1}^{K}\pi_{ik}
#'   \left\{\mathbf{x}_i'\boldsymbol{\beta}_k
#'   - S\operatorname{E}(U_{ik})\right\}.
#' }
#' This uses prior class probabilities.
#' Posterior probabilities, MAP classes, efficiency measures, and marginal log
#' densities require the observed response and all component regressors.
#' The log density is unweighted.
#' Retained zero-weight rows have unavailable posterior-dependent predictions.
#' Explicit prediction data use unit weights for those quantities.
#'
#' \strong{Selection and switching predictions.}
#' Probability predictions require only the probit regressors.
#' Structural frontier predictions require only the requested frontier's
#' regressors.
#' Response means also require that frontier's location, scale and noise
#' equations where applicable, together with the probit regressors.
#' They do not require the observed frontier response.
#' For a one-frontier model, the target is
#' \deqn{
#'   \operatorname{E}(Y_i \mid D_i=1,\text{regressors})
#'   = \mathbf{x}_i'\boldsymbol{\beta}
#'   - S\operatorname{E}(U_i)
#'   + \rho\sigma_{v,i}
#'     \frac{\phi(\eta_i)}{\Phi(\eta_i)},
#'   \qquad \eta_i=\mathbf{z}_i'\boldsymbol{\gamma}.
#' }
#' For switching regime 0, the noise adjustment is
#' \eqn{-\rho_0\sigma_{v0,i}\phi(\eta_i)/\Phi(-\eta_i)}.
#' The implementation uses each stored component's selection-event convention,
#' including the complementary probit and correlation signs for regime 0.
#' These means condition on the selection event and average over inefficiency.
#' They do not subtract posterior inefficiency conditional on an observed
#' outcome.
#'
#' An observed-regime switching prediction requires the selection response.
#' Regressors belonging only to the other regime may be missing.
#' An explicit regime prediction does not require the selection response.
#' Requesting both frontiers requires both sets of regressors on every row.
#' Efficiency prediction delegates to \code{\link{efficiencies}} and requires
#' the observed selection response, outcome, and actual-regime regressors.
#' Counterfactual posterior inefficiency is not computed.
#' For a one-frontier fit, unselected rows have unavailable efficiency
#' estimates.
#'
#' If a GB2 prior mean does not exist, the corresponding response mean is
#' unavailable.
#' Finite simulation approximations depend on their fitted draw controls and
#' row indexing.
#' Check numerical stability when changing prediction samples.
#'
#' @return A named numeric or integer vector, a matrix, or an efficiency data
#' frame, depending on `type`.
#' LCM probabilities and frontiers have columns `class1`, `class2`, and so on.
#' Selection predictions with `regime = "both"` have columns `regime1` and
#' `regime0`, in that order.
#' LCM efficiency prediction with `details = TRUE` returns a list.
#'
#' @seealso \code{\link{sfalcmcross}}, \code{\link{sfaselectioncross}},
#' \code{\link{fitted}}, \code{\link{efficiencies}}
#' @examples
#' \dontrun{
#' predict(lcm_fit, newdata = prediction_data, type = "frontier")
#' predict(lcm_fit, newData = prediction_data, type = "response")
#' predict(lcm_fit, type = "efficiency", level = 0.90, details = TRUE)
#' predict(selection_fit, newdata = prediction_data, type = "selection")
#' predict(selection_fit, newdata = prediction_data, type = "response")
#' predict(switching_fit, type = "frontier", regime = "both")
#' }
NULL

#' @rdname predict
#' @export
predict.sfalcmcross <- function(
  object,
  newdata = NULL,
  type = c(
    "posterior",
    "prior",
    "class",
    "efficiency",
    "frontier",
    "response",
    "log_density"
  ),
  newData = newdata,
  ...,
  level = 0.95,
  details = FALSE
) {
  predict.sfamixturecross(
    object = object,
    newdata = newdata,
    type = type,
    newData = newData,
    ...,
    level = level,
    details = details
  )
}

# prediction sample selection ----------
#' Predict selection and observed-switching frontiers
#'
#' @name predict.sfaselectioncross
#' @inheritParams predict
#' @param regime For selection fits, `"observed"`, `"1"`, `"0"`, or `"both"`.
#'   Probability predictions refer to regime 1 by default, even with
#' `regime = "observed"`.
#'   Use `"0"` for its complement or `"both"` for a two-column matrix.
#'   For a two-frontier fit, `"observed"` selects each row's actual frontier or
#'   response mean.
#'   Explicit regimes evaluate that frontier for every supplied row.
#'   `"both"` evaluates both frontiers and returns a matrix.
#'   A one-frontier fit supplies structural and response predictions only for
#'   regime 1.
#'   Conditional efficiency prediction uses the observed regime.
#' @details
#' Selection targets include the selection index/probability, frontier,
#' response and efficiency quantities described by \code{\link{predict}}.
#' The same public method handles both the one-frontier model and the observed
#' two-frontier `modelType="lai15"` specification.
#' Observed-regime predictions require the selection indicator;
#' explicit-regime frontier predictions require only that regime's equation
#' covariates.
#' Posterior efficiency is evaluated for the observed regime.
#' @return A named vector, a two-regime matrix or an efficiency frame, as
#' described by \code{\link{predict}}.
#' @seealso \code{\link{sfaselectioncross}}, \code{\link{predict}}
#' @rdname predict.sfaselectioncross
#' @export
predict.sfaselectioncross <- function(
  object,
  newdata = NULL,
  type = c("selection", "frontier", "response", "efficiency", "prior"),
  regime = c("observed", "1", "0", "both"),
  ...,
  newData = newdata,
  level = 0.95,
  details = FALSE
) {
  newData <- .sfa_predict_data(newdata, newData, list(...))
  switching <- identical(object$switchingVersion, 2L)
  .sfa_sel_require_current(object)
  type <- match.arg(type)
  regime <- match.arg(regime)
  .sfa_logical(details, "details")
  if (details) {
    stop(
      "'details = TRUE' is available only for LCM efficiency prediction.",
      call. = FALSE
    )
  }
  data <- newData %||% object$dataTable
  if (!is.data.frame(data) || !nrow(data)) {
    stop("'newdata' must be a nonempty data frame.", call. = FALSE)
  }
  if (type %in% c("selection", "prior")) {
    eta <- .sfa_predict_index(
      .sfa_sel_selection_design(object, data, response = FALSE)$Z,
      object$probitParam,
      "Selection"
    )
    value <- switch(
      regime,
      "0" = stats::pnorm(-eta),
      both = cbind(regime1 = stats::pnorm(eta), regime0 = stats::pnorm(-eta)),
      stats::pnorm(eta)
    )
    return(.sfa_predict_rows(value, data))
  }
  if (type == "efficiency") {
    if (
      (switching && regime != "observed") ||
        (!switching && !regime %in% c("observed", "1"))
    ) {
      stop(
        "Efficiency prediction is available only for the observed frontier regime.",
        call. = FALSE
      )
    }
    return(efficiencies(object, level = level, newData = newData))
  }
  if (!switching) {
    if (!regime %in% c("observed", "1")) {
      stop("This fit contains only a regime-1 frontier.", call. = FALSE)
    }
    return(.sfa_predict_selection_frontier(object, data, type))
  }
  frontier <- function(k, rows = data) {
    .sfa_predict_selection_frontier(object$componentFits[[k]], rows, type)
  }
  if (regime == "both") {
    return(.sfa_predict_rows(
      cbind(regime1 = frontier(1L), regime0 = frontier(2L)),
      data
    ))
  }
  if (regime %in% c("1", "0")) {
    return(frontier(if (regime == "1") 1L else 2L))
  }
  observed <- .sfa_sel_selection_design(object, data, response = TRUE)$selected
  value <- rep(NA_real_, nrow(data))
  for (k in 1:2) {
    at <- which(observed == c(1L, 0L)[k])
    if (length(at)) value[at] <- frontier(k, data[at, , drop = FALSE])
  }
  .sfa_predict_rows(value, data)
}

# Dispatch shared predictions ----------
#' @rdname predict
#' @export
predict.sfamixturecross <- function(
  object,
  newdata = NULL,
  type = c(
    "posterior",
    "prior",
    "class",
    "efficiency",
    "frontier",
    "response",
    "log_density"
  ),
  newData = newdata,
  ...,
  level = .95,
  details = FALSE
) {
  if (identical(object$mixtureKind, "nlc")) {
    if (missing(type)) {
      type <- "posterior"
    }
    return(.sfa_nlc_predict(
      object,
      newdata,
      type,
      newData,
      ...,
      level = level,
      details = details
    ))
  }
  .sfa_mixture_predict(
    object,
    newdata,
    type,
    newData,
    ...,
    level = level,
    details = details
  )
}

# Dispatch shared predictions ----------
#' Predict endogenous stochastic frontiers
#'
#' @name predict.sfaendocross
#' @param object A fitted `sfaendocross` model.
#' @param newdata,newData Optional nonempty prediction frame;
#'   `newData` is an alias.
#'   Supply one data argument;
#'   stored terms, contrasts and factor levels are reused.
#' @param type Prediction choice: `"frontier"`, `"control"`,
#'   `"conditional_frontier"`, `"response"`, `"first_stage"`,
#'   `"reduced_residuals"`, or `"efficiency"`.
#' @param level Latent interval probability for efficiency predictions.
#'   It is not a coefficient confidence level.
#' @param ... Unused arguments are rejected.
#' @details
#' Frontier values are structural;
#' conditional-frontier values add the fitted control correction.
#' Response values additionally subtract orientation times mean inefficiency.
#' First-stage values need only instruments;
#' structural-frontier values need only frontier covariates.
#' Conditional efficiency additionally needs the observed response.
#' Prediction holds the estimated coefficients fixed.
#' Use `bootstrapSFA()` to collect sampling intervals for a prediction target.
#'
#' @return A named vector, a reduced-form matrix, or an efficiency data frame
#' for the fitted family.
#'
#' @seealso \code{\link{sfaendocross}}, \code{\link{efficiencies}}
#' @rdname predict.sfaendocross
#' @export
predict.sfaendocross <- function(
  object,
  newdata = NULL,
  type = c(
    "frontier",
    "control",
    "conditional_frontier",
    "response",
    "first_stage",
    "reduced_residuals",
    "efficiency"
  ),
  newData = newdata,
  level = .95,
  ...
) {
  .sfa_endo_unused(...)
  .sfa_endo_require(object)
  type <- match.arg(type)
  if (!is.null(newdata) && !identical(newData, newdata)) {
    stop("Supply one prediction data argument.", call. = FALSE)
  }
  data <- newData %||% object$modelData
  if (!is.data.frame(data) || !nrow(data)) {
    stop("'newData' must be a nonempty data frame.", call. = FALSE)
  }
  ix <- object$index
  p <- object$mlParam
  if (type == "frontier") {
    X <- .sfa_endo_design(object$formulas$X, data, object$designs$X)$X
    return(stats::setNames(drop(X %*% p[ix$beta]), rownames(data)))
  }
  if (type == "first_stage") {
    Q <- .sfa_endo_design(object$formulas$Q, data, object$designs$Q)$X
    D <- Q %*% matrix(p[ix$rf], nrow = ncol(Q))
    dimnames(D) <- list(rownames(data), object$endogenousNames)
    return(D)
  }
  if (type == "efficiency") {
    return(.sfa_endo_efficiency(object, data, level))
  }
  prep <- .sfa_endo_data(object, data)
  z <- .sfa_endo_parts(p, prep$M, ix)
  if (type == "reduced_residuals") {
    dimnames(z$R) <- list(rownames(data), object$endogenousNames)
    return(z$R)
  }
  if (type == "response") {
    moments <- .sfa_endo_prior(object, prep$M)
    if (anyNA(moments$Eu)) {
      warning(
        paste0(
          "The fitted inefficiency mean is unavailable; ",
          "response predictions contain NA. "
        ),
        paste(attr(moments, "notes"), collapse = " "),
        call. = FALSE
      )
    }
  }
  value <- switch(
    type,
    control = z$correction,
    conditional_frontier = z$frontier + z$correction,
    response = z$frontier + z$correction - object$S * moments$Eu
  )
  stats::setNames(value, rownames(data))
}

# Dispatch shared predictions ----------
#' @rdname predict
#' @aliases predict.sfametacross
#' @param metaControl Named list of Amsler simulation/dependence overrides for
#'   metafrontier predictions.
#'   The default empty list reuses the fitted settings.
#'   No group model is refitted.
#' @section Metafrontier predictions:
#' `type` selects `"own_frontier"`, `"group_frontier"`, `"meta_frontier"`,
#' `"efficiency"`, or `"winner"` (Amsler only).
#' Own-frontier and conditional efficiency predictions need fitted group labels.
#' A group-frontier matrix needs all group-equation covariates, but not a group
#' label.
#' Conditional efficiency needs the observed response.
#' Amsler simulation is reproducible for the same rows in the same order;
#' subsets/reorderings may differ within Monte Carlo precision.
#' The Huang closure reference never replaces the retained finite fitted
#' frontier.
#' Prediction holds the estimated coefficients fixed.
#' Use `bootstrapSFA()` to collect sampling intervals for a prediction target.
#' @seealso \code{\link{sfametacross}}
#' @export
predict.sfametacross <- function(
  object,
  newdata = NULL,
  type = c(
    "own_frontier",
    "group_frontier",
    "meta_frontier",
    "efficiency",
    "winner"
  ),
  newData = newdata,
  level = .95,
  metaControl = list(),
  ...
) {
  .sfa_meta_require_current(object)
  .sfa_meta_unused(...)
  if (!is.null(newdata) && !identical(newData, newdata)) {
    stop("Supply one prediction data argument.", call. = FALSE)
  }
  type <- match.arg(type)
  if (type == "efficiency") {
    return(.sfa_meta_efficiency(object, newData, level, metaControl))
  }
  if (type == "winner") {
    if (object$approach != "amsler") {
      stop("Stochastic winner probabilities require Amsler.", call. = FALSE)
    }
    return(attr(
      .sfa_meta_efficiency(object, newData, level, metaControl),
      "winnerProbabilities"
    ))
  }
  prep <- .sfa_meta_data(object, newData, group = type == "own_frontier")
  if (type %in% c("own_frontier", "group_frontier")) {
    if (length(metaControl)) {
      stop("Group-frontier predictions do not use metaControl.", call. = FALSE)
    }
    p <- .sfa_meta_group_predictions(
      object,
      prep$data,
      prep$group,
      all = type == "group_frontier",
      drivers = FALSE
    )
    if (type == "group_frontier") {
      attr(p$frontier, "rangeExtrapolation") <- .sfa_meta_support(
        object,
        prep$data
      )
      return(p$frontier)
    }
    return(stats::setNames(
      p$frontier[cbind(
        seq_len(nrow(prep$data)),
        match(prep$group, object$groupNames)
      )],
      rownames(prep$data)
    ))
  }
  if (object$approach == "amsler") {
    return(stats::setNames(
      .sfa_meta_efficiency(object, newData, level, metaControl)$frontier_mean,
      rownames(prep$data)
    ))
  }
  if (length(metaControl)) {
    stop("Evaluation overrides apply only to Amsler.", call. = FALSE)
  }
  if (object$approach == "battese") {
    X <- .sfa_meta_design(
      object$metaControl$formula,
      prep$data,
      object$meta$design
    )$X
    out <- drop(X %*% object$meta$coefficients)
  } else {
    X <- .sfa_meta_matrices(object$meta$fit, prep$data, "Xvar")$Xvar
    out <- drop(X %*% coef(object$meta$fit)[seq_len(ncol(X))])
  }
  stats::setNames(out, rownames(prep$data))
}

#' Predict from a single stochastic frontier
#'
#' Evaluate the structural frontier, prior response mean, conditional
#' efficiency, or fitted unweighted response log density on retained or
#' supplied rows.
#' @name predict.sfacross
#' @param object A fitted `sfacross` model.
#' @param newdata,newData Optional prediction data;
#'   `newData` is an alias.
#'   Conflicting arguments are rejected.
#' @param type `"frontier"` (default), `"response"`, `"efficiency"` or
#' `"log_density"`.
#' @param level Latent inefficiency interval probability for efficiency output.
#' @param ... Unused arguments are rejected.
#' @details
#' Frontier predictions need only frontier regressors.
#' Response means also need the prior inefficiency equations and equal X beta
#' minus S times the prior mean of U.
#' Conditional efficiencies and log densities require the observed response.
#' Fitted factor levels, contrasts and polynomial/spline bases are reused.
#' Values remain on the supplied modeled response scale, without automatic
#' exponentiation.
#' New-data density evaluations use unit weights.
#' @return A row-labeled numeric vector or the efficiency data frame.
#' @seealso \code{\link{sfacross}}, \code{\link{efficiencies}},
#' \code{\link{bootstrapSFA}}
#' @export
predict.sfacross <- function(
  object,
  newdata = NULL,
  type = c("frontier", "response", "efficiency", "log_density"),
  ...,
  newData = newdata,
  level = .95
) {
  data <- .sfa_predict_data(newdata, newData, list(...)) %||% object$modelData
  type <- match.arg(type)
  if (type == "efficiency") {
    return(efficiencies(object, newData = data, level = level))
  }
  e <- .sfa_equation(object, "frontier")
  mf <- .sfa_equation_frame(e, data, response = FALSE)
  X <- stats::model.matrix(
    attr(mf, "terms"),
    mf,
    contrasts.arg = object$modelInfo$contrasts$Xvar
  )
  if (
    !identical(colnames(X), object$modelInfo$columns$Xvar) || any(!is.finite(X))
  ) {
    stop(
      "Prediction frontier columns differ from the fitted finite design.",
      call. = FALSE
    )
  }
  value <- drop(X %*% object$mlParam[seq_len(object$nXvar)])
  if (type == "response") {
    child <- .sfa_post_matrices(object, data, unconditional = TRUE)
    mm <- child$.sfacross_cache
    # Report prior moments without requiring an observed response or noise
    # equation.
    view <- .sfa_report_views(object)[[1L]]
    for (n in names(mm)) {
      view$matrices[[n]] <- mm[[n]]
    }
    view$rows <- seq_len(nrow(data))
    view$matrices$vHvar <- NULL
    moments <- .sfa_report_moments(view, efficiency = FALSE)
    value <- value - object$S * moments$Eu
  }
  if (type == "log_density") {
    b <- .sfa_prediction_backend(object, data)
    on.exit(.sfa_order_free(b))
    value <- as.numeric(b$obs_fun(object$mlParam))
  }
  stats::setNames(value, rownames(data))
}

#' Extract bootstrap prediction uncertainty
#' @rdname sfabootstrap-methods
#' @export
predict.sfabootstrap <- function(
  object,
  ...,
  source = c("default", "bootstrap"),
  conf.level = .95,
  method = "percentile",
  details = FALSE
) {
  source <- match.arg(source)
  if (source == "default") {
    args <- list(...)
    if (details) {
      args$details <- TRUE
    }
    return(do.call(predict, c(list(object = .sfa_boot_base(object)), args)))
  }
  value <- .sfa_boot_table(object, "predictions", conf.level, list(...), method)
  if (details) {
    return(list(
      summary = value,
      draws = .sfa_boot_result(object, "predictions")$draws,
      diagnostics = object$bootstrap$diagnostics
    ))
  }
  value
}

# predict.sfabiecross ----------
#' @rdname predict
#' @inheritParams sfabiecross
#' @section Bounded inefficiency:
#' Bounded fits additionally provide `type = "bound"` and `"moments"`.
#' Their response means and prior moments use the normalized bounded law.
#' Pass row-specific `bound` values for explicit prediction data when required.
#' @export
predict.sfabiecross <- function(
  object,
  newdata = NULL,
  type = c(
    "efficiency",
    "bound",
    "frontier",
    "response",
    "log_density",
    "moments"
  ),
  newData = newdata,
  bound = NULL,
  ...
) {
  if (!is.null(newdata) && !identical(newData, newdata)) {
    stop("Supply only one of newdata and newData.", call. = FALSE)
  }
  type <- match.arg(type)
  if (type == "efficiency") {
    return(efficiencies.sfabiecross(
      object,
      newData = newData,
      bound = bound,
      ...
    ))
  }
  if (length(list(...))) {
    stop("Unused bounded prediction arguments.", call. = FALSE)
  }
  if (type == "bound") {
    .sfa_bie_require(object)
    data <- newData %||% object$modelData
    if (!is.data.frame(data) || !nrow(data)) {
      stop("newData must be a nonempty data frame.", call. = FALSE)
    }
    if (object$estimatedBound) {
      if (!is.null(bound)) {
        stop(
          "A fixed prediction bound override requires a fixed-bound fit.",
          call. = FALSE
        )
      }
      M <- .sfa_lcm_design(
        object$boundDesign$formula,
        object$boundDesign$info,
        data,
        "Qvar"
      )$Qvar
      return(setNames(
        exp(drop(M %*% object$mlParam[object$index$bound])),
        rownames(data)
      ))
    }
    b <- bound %||%
      if (is.null(newData)) {
        exp(object$fixedLogBound)
      } else if (length(object$fixedBound) == 1L) {
        object$fixedBound
      } else {
        NULL
      }
    if (is.null(b)) {
      stop(
        "Supply bound for explicit new data from a fixed-vector-bound fit.",
        call. = FALSE
      )
    }
    if (
      !is.numeric(b) ||
        !length(b) %in% c(1L, nrow(data)) ||
        any(!is.finite(b)) ||
        any(b <= 0)
    ) {
      stop("Invalid prediction bounds.", call. = FALSE)
    }
    return(setNames(rep(b, length.out = nrow(data)), rownames(data)))
  }
  if (type == "frontier") {
    .sfa_bie_require(object)
    data <- newData %||% object$modelData
    X <- .sfa_lcm_design(object$formula, object$modelInfo, data, "Xvar")$Xvar
    return(setNames(
      drop(X %*% object$mlParam[object$index$beta]),
      rownames(data)
    ))
  }
  d <- .sfa_bie_prediction(
    object,
    newData,
    bound,
    response = type == "log_density"
  )
  get <- function(kind) drop(.sfa_bie_local(d$states, object, kind = kind))
  if (type == "log_density") {
    out <- get(0L)
    out[!d$active] <- NA_real_
    return(setNames(out, rownames(d$data)))
  }
  mean <- get(2L)
  if (type == "response") {
    out <- drop(d$M$Xvar %*% object$mlParam[object$index$beta]) -
      object$S * mean
    out[!d$active] <- NA_real_
    return(setNames(out, rownames(d$data)))
  }
  B <- exp(d$states[, 5L])
  out <- data.frame(
    mean = mean,
    variance = get(9L),
    skewness = get(10L),
    bound = B,
    row.names = rownames(d$data)
  )
  if (object$logDepVar) {
    out$efficiency_mean <- get(4L)
  }
  out[!d$active, ] <- NA_real_
  out
}
