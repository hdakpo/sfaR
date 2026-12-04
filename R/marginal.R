################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Marginal impact of Z variables on inefficiency
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Marginal effects of the inefficiency drivers in stochastic frontier models
#'
#' Calculate derivatives with respect to model-matrix columns for fitted
#' single-frontier, mixture, selection, endogenous-frontier and metafrontier
#' models.
#' Effects can describe unconditional inefficiency moments or the conditional
#' inefficiency mean.
#'
#' @details
#' For endogenous frontiers, conditional effects also account for the reduced
#' forms and the declared endogenous variables.
#' Metafrontiers require one explicit group, or `stage="meta"` for Huang's
#' generated-response stage;
#' this is a stage-specific effect, not the total derivative of a meta
#' efficiency index.
#' For an index that depends on both stages use \code{\link{partialEffects}}.
#'
#' For \code{\link{sfanlccross}}, class-specific output retains the terminal
#' SF/zero branches.
#' Combined total effects include both technology and status membership paths.
#' They describe the overall mixture mean;
#' branch effects without combination do not describe status-averaged
#' technology means.
#'
#' Selection and switching calculations require fits created by the current
#' \code{\link{sfaselectioncross}} interface.
#' Refit older objects before using these methods.
#'
#' LCM, ZISF, MISF, CNSF, GZISF and nested technology/status fits share the
#' `sfamixturecross` base class.
#' These models use the same post-estimation methods.
#' The calculation respects shared coefficients and the fitted binary or
#' multinomial membership link.
#' Estimated coefficients are held fixed while covariates vary.
#' The exact-zero component has zero direct inefficiency effects;
#' it still contributes through changing mixture probabilities.
#'
#' The default returns derivatives of \eqn{\operatorname{E}[U_i]} and
#' \eqn{\operatorname{Var}(U_i)} with respect to non-intercept inefficiency
#' design columns.
#' When the same design column enters the location and scale equations, their
#' contributions are combined.
#' Moment existence conditions still apply;
#' for example, the GB2 mean and variance require `a*q > 1` and `a*q > 2`,
#' respectively.
#' Unavailable moments yield a diagnostic note and `NA` effects.
#' `type = "conditional"` returns derivatives of the conditional inefficiency
#'  mean with respect to the non-intercept location, inefficiency-scale, and
#' noise-variance design columns supported by the family.
#' Fitted coefficients and shape parameters are held fixed;
#' the observed response is also held fixed.
#' `type = "frontier"` varies the frontier design columns through the fitted
#' composite disturbance.
#' These are separate block derivatives.
#' If one original covariate enters both the frontier and variance/location
#' equations, its total derivative requires the corresponding chain-rule
#' contributions from both.
#'
#' These effects are derivatives with respect to *design columns*.
#' For transformations and interactions, apply the chain rule to obtain a
#' derivative with respect to an original covariate.
#' A formal derivative with respect to a factor dummy is not a discrete change
#' between factor levels.
#' The underlying effect calculations hold parameters fixed.
#' Use `bootstrapSFA()` to collect sampling uncertainty for these effects.
#'
#' `sfacross` fits retain prediction terms, contrasts, and factor levels.
#' LCM effects can combine class-specific derivatives with membership and, for
#' conditional means, posterior density derivatives.
#' Conditional effects vary location/scale/noise and membership design columns
#' while holding frontier columns fixed.
#' Frontier effects vary frontier columns with other blocks fixed.
#' Add block contributions when an original covariate enters both sets.
#' Older mixture objects may need to be refitted before extracting effects.
#' Selection methods return prior-moment effects for all nineteen distributions
#' on selected rows, with `NA` elsewhere.
#' Switching methods return the observed regime's prior-moment effects, with
#' column suffixes `_r1` and `_r0` and `NA` outside the relevant regime.
#' They do not differentiate selection probabilities or selected-conditional
#' posterior moments.
#'
#' @param object A fitted single-frontier, mixture, selection,
#'   endogenous-frontier or known-group metafrontier model.
#' @param newData Optional nonempty data frame.
#'   Unconditional `sfacross` effects need the variables in the inefficiency
#'   equations only.
#'   Conditional and frontier effects also require the observed response and
#'   every model equation.
#'
#'   Endogenous effects require covariates for all stored equations, even for
#'   prior-moment effects;
#'   they do not require a response for that prior mode.
#'   If `NULL` (the default), the marginal estimates are calculated for the
#'   observations that were used in the estimation.
#' @param combine For mixture fits, `"none"` returns class-specific columns;
#'   `"prior"` combines unconditional moments;
#'   `"posterior"` combines conditional or frontier effects.
#'   These are derivatives of mixture predictions, not parameter SEs.
#' @param total Include derivatives of the mixing probabilities, default `TRUE`.
#'   `FALSE` holds weights fixed and labels the resulting direct effects
#'   explicitly.
#' @param details Return LCM class tables and combined results as a list.
#'   In the bootstrap method, include the stored bootstrap draws and controls
#'   where supported.
#' @param type For `sfacross`: `"unconditional"` (default), `"conditional"`, or
#'   `"frontier"`.
#'   Must be named when supplied.
#'   Selection and switching methods support `"unconditional"` only.
#'   Mixture models use the component calculations supported by each
#'   distribution.
#'   Mixture fits also accept `type = "membership"` for derivatives of prior
#'   membership probabilities, arranged by observation, class and design column.
#' @param stage Metafrontier fitted stage: `"groups"` (default) or `"meta"` for
#'   Huang's gap model.
#'   Must be named.
#' @param group One fitted group label, required for `stage="groups"`.
#'   This method does not assemble effects for all groups when group is `NULL`.
#'   Leave `NULL` for `stage="meta"`.
#' @param control For endogenous effects, `"update"` (default) propagates the
#'   fitted control-function path.
#'   `"fixed"` holds its correction fixed.
#'   Must be named.
#'   Prior-moment effects do not depend on that choice.
#' @param ...
#' Reserved for method extensions;
#'   currently unused.
#'
#' @name marginal
#' @encoding UTF-8
#'
#' @return A data frame in input row order.
#' Unconditional columns start with `Eu_` and `Vu_`;
#' conditional-mean columns usually start with `cEu_`, and frontier effects
#' with `Pu_`.
#' Uniform conditional effects also include the infinite-support approximation,
#' distinguished by a `2` suffix.
#' Class-specific LCM columns include class suffixes;
#' combined results use the same moment prefixes.
#' With details = `TRUE` the result is a list.
#' Membership effects are a three-dimensional array.
#' Intercepts are excluded.
#' In the case of the latent class stochastic frontier (LCM), each variable
#' ends with `"_c#"` where `"#"` is the class number.
#'
# @author K Hervé Dakpo
#' @seealso \code{\link{bootstrapSFA}}, \code{\link{sfabootstrap-methods}},
#' \code{\link{sfacross}}, \code{\link{efficiencies}},
#' \code{\link{sfalcmcross}}, \code{\link{sfaselectioncross}}
#'
#' @references Wang, H.J. 2002. Heteroscedasticity and non-monotonic efficiency
#' effects of a stochastic frontier model. \emph{Journal of Productivity
#' Analysis}, \bold{18}:241--253.
#'
#' @keywords methods marginal
#' @examples
#'
#' \dontrun{
#' # Using data on fossil fuel fired steam electric power generation plants in
#' # the U.S.
#' ## Translog SFA (cost function) truncated normal with scaling property
#' tl_u_ts <- sfacross(formula = log(tc/wf) ~ log(y) + I(1/2 * (log(y))^2) +
#' log(wl/wf) + log(wk/wf) + I(1/2 * (log(wl/wf))^2) + I(1/2 * (log(wk/wf))^2) +
#' I(log(wl/wf) * log(wk/wf)) + I(log(y) * log(wl/wf)) + I(log(y) * log(wk/wf)),
#' udist = 'tnormal', muhet = ~ regu + wl, uhet = ~ regu + wl, data = utility,
#' S = -1, scaling = TRUE, method = 'mla')
#' marg.tl_u_ts <- marginal(tl_u_ts)
#' summary(marg.tl_u_ts)
#'
#' # Using data on eighty-two countries production (GDP)
#' ## LCM Cobb Douglas (production function) half normal distribution
#' cb_2c_h <- sfalcmcross(formula = ly ~ lk + ll + yr, udist = 'hnormal',
#'     data = worldprod, uhet = ~ initStat + h, S = 1, method = 'mla')
#'   marg.cb_2c_h <- marginal(cb_2c_h)
#'   summary(marg.cb_2c_h)
#'   }
#'
#' @aliases marginal.sfacross
#' @export
#' @export marginal
# marginal effects computation sfacross ----------
marginal.sfacross <- function(
  object,
  newData = NULL,
  ...,
  type = c("unconditional", "conditional", "frontier")
) {
  type <- match.arg(type)
  spec <- .sfacross_family(object$udist, isTRUE(object$scaling))
  object <- .sfa_post_matrices(
    object,
    newData,
    unconditional = type == "unconditional"
  )
  mm <- object$.sfacross_cache
  blocks <- switch(
    type,
    unconditional = c("uHvar", if (spec$location) "muHvar"),
    conditional = c("uHvar", "vHvar", if (spec$location) "muHvar"),
    frontier = "Xvar"
  )
  drivers <- unlist(
    lapply(mm[blocks], function(M) setdiff(colnames(M), "(Intercept)")),
    use.names = FALSE
  )
  if (!length(drivers)) {
    stop(
      "No non-intercept drivers are available for this effect type.",
      call. = FALSE
    )
  }
  value <- if (type == "unconditional") {
    a <- get(spec$mean, mode = "function")(object)
    b <- get(spec$variance, mode = "function")(object)
    data.frame(a, b, check.names = FALSE)
  } else {
    get(spec[[type]], mode = "function")(object)
  }
  .sfa_post_result(value, object$dataTable)
}

# marginal effects computation sfalcmcross ----------
#' @rdname marginal
#' @encoding UTF-8
#' @aliases marginal.sfalcmcross
#' @export
marginal.sfalcmcross <- function(
  object,
  newData = NULL,
  ...,
  type = "unconditional",
  combine = "none",
  total = TRUE,
  details = FALSE
) {
  marginal.sfamixturecross(
    object = object,
    newData = newData,
    ...,
    type = type,
    combine = combine,
    total = total,
    details = details
  )
}

# Shared mixture method ----------
#' @rdname marginal
#' @export
marginal.sfamixturecross <- function(
  object,
  newData = NULL,
  ...,
  type = "unconditional",
  combine = "none",
  total = TRUE,
  details = FALSE
) {
  .sfa_mixture_require_current(object)
  .sfa_lcm_marginal(object, newData, type, combine, total, details)
}

# marginal effects computation sfaselectioncross ----------
#' @rdname marginal
#' @encoding UTF-8
#' @aliases marginal.sfaselectioncross
#' @export
marginal.sfaselectioncross <- function(
  object,
  newData = NULL,
  ...,
  type = "unconditional"
) {
  .sfa_sel_require_current(object)
  if (identical(object$switchingVersion, 2L)) {
    return(.sfa_switch_marginal(object, newData, type))
  }
  .sfa_sel_marginal(object, newData, type)
}

# marginal effects computation sfaendocross ----------
#' @rdname marginal
#' @encoding UTF-8
#' @aliases marginal.sfaendocross
#' @export
marginal.sfaendocross <- function(
  object,
  newData = NULL,
  type = c("unconditional", "conditional", "frontier"),
  ...,
  control = c("update", "fixed")
) {
  .sfa_endo_unused(...)
  type <- match.arg(type)
  control <- match.arg(control)
  prep <- .sfa_endo_data(object, newData, response = type != "unconditional")
  ix <- object$index
  p <- object$mlParam
  M <- prep$M
  z <- .sfa_endo_parts(p, M, ix)
  choose <- function(mat, coef, prefix, mult) {
    keep <- colnames(mat) != "(Intercept)"
    if (!any(keep)) {
      return(matrix(numeric(), length(mult), 0L))
    }
    out <- outer(mult, coef[keep])
    colnames(out) <- paste0(prefix, colnames(mat)[keep])
    out
  }
  if (type == "unconditional") {
    child <- .sfa_endo_child(
      object,
      M,
      rep(0, nrow(M$X)),
      corrected = FALSE,
      data = prep$data
    )
    drivers <- c(colnames(M$U), if (!is.null(M$A)) colnames(M$A))
    if (!any(drivers != "(Intercept)")) {
      out <- matrix(numeric(), nrow(M$X), 0L)
    } else {
      a <- get(object$spec$mean, mode = "function")(child)
      b <- get(object$spec$variance, mode = "function")(child)
      out <- as.matrix(data.frame(a, b, check.names = FALSE))
    }
  } else {
    G <- .sfa_endo_driver_gradient(object, M, prep$y)
    if (control == "fixed") {
      G[, 3] <- G[, 3] - .5 * z$rawControl * G[, 4]
    }
    if (type == "frontier") {
      out <- choose(M$X, p[ix$beta], "Pu_", G[, 1])
    } else {
      Pi <- .sfa_endo_unpack(p, ix, ncol(M$D), ncol(M$Q))$Pi
      out <- cbind(
        choose(
          if (object$scaling) M$U[, -1L, drop = FALSE] else M$U,
          p[ix$delta],
          "cEu_U_",
          G[, 2]
        ),
        choose(M$W, p[ix$phi], "cEu_W_", G[, 3]),
        if (control == "update") {
          choose(M$Q, drop(-Pi %*% p[ix$eta]), "cEu_Q_", G[, 4])
        },
        if (control == "update") choose(M$D, p[ix$eta], "cEu_D_", G[, 4]),
        if (length(ix$location)) {
          choose(M$A, p[ix$location], "cEu_A_", G[, 5])
        } else {
          NULL
        }
      )
    }
  }
  rownames(out) <- rownames(prep$data)
  as.data.frame(out)
}

# marginal effects computation sfametacross ----------
#' @rdname marginal
#' @encoding UTF-8
#' @aliases marginal.sfametacross
#' @export
marginal.sfametacross <- function(
  object,
  newData = NULL,
  ...,
  stage = c("groups", "meta"),
  group = NULL
) {
  stage <- match.arg(stage)
  fit <- .sfa_meta_stage(object, stage, group)
  if (stage == "meta") {
    prep <- .sfa_meta_data(object, newData)
    data <- prep$data
    data$.sfa_meta_response <- predict(
      object,
      newData = data,
      type = "own_frontier"
    )
    return(marginal(fit, newData = data, ...))
  }
  marginal(fit, newData = newData, ...)
}

# marginal effects computation sfabootstrap ----------
#' @rdname sfabootstrap-methods
#' @export
marginal.sfabootstrap <- function(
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
    return(do.call(marginal, c(list(object = .sfa_boot_base(object)), args)))
  }
  value <- .sfa_boot_table(object, "marginal", conf.level, list(...), method)
  if (details) {
    return(list(
      summary = value,
      draws = .sfa_boot_result(object, "marginal")$draws,
      diagnostics = object$bootstrap$diagnostics
    ))
  }
  value
}

# marginal.sfabiecross ----------
#' @rdname marginal
#' @section Bounded inefficiency:
#' For bounded fits, design effects include the estimated bound equation.
#' Fixed numeric bounds remain fixed.
#' Use `partialEffects()` for transformed original covariates.
#' @export
marginal.sfabiecross <- function(
  object,
  newData = NULL,
  type = c("frontier", "conditional"),
  ...
) {
  .sfa_bie_partial(
    object,
    newData,
    scale = "design",
    type = match.arg(type),
    ...
  )
}
