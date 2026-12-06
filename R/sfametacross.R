################################################################################
#                                                                              #
# R functions for the sfaR package                                             #
#                                                                              #
################################################################################

#------------------------------------------------------------------------------#
# Model: Meta Frontier Analysis                                                #
# Data: Cross sectional data & Pooled data                                     #
#------------------------------------------------------------------------------#

#' Known-group deterministic and stochastic metafrontiers
#'
#' Fit stochastic frontiers for observed groups and compare their technologies
#' using the Battese, Huang or Amsler approach.
#' All nineteen `sfacross()` inefficiency laws are available independently for
#' each observed group.
#'
#' @param method,itermax,optimSequence Common optimizer, iteration limit and
#'   optional stage sequence, as in \code{\link{sfacross}}.
#' @param printInfo Enable detailed iteration output for the component fits.
#'   Brief stage and stopping messages are still emitted when `FALSE`.
#' @param control Common named numerical estimation settings.
#'   See \code{\link{sfaR-control}}.
#'   Partial nested overrides merge field by field with inherited settings.
#' @param deAdaptive Logical, default `TRUE`.
#'   For DE, `TRUE` selects the initial grid automatically.
#'   With `FALSE`, `Nodes` determines a fixed symmetric grid on the transformed
#'   interval \eqn{[-5, 5]}.
#'   Even requests are rounded up to the next odd count.
#'   The retained count can be smaller after endpoint filtering.
#'   A final check evaluates finer and wider grids at the fitted parameters.
#'   It never replaces the fitted DE grid or refits the model.
#'   Failure is reported in `intInfo$accuracy` and produces a warning.
#'   The option is ignored when the resolved integration rule is not DE.
#'   This gives the common group-stage default.
#'   Override it in `groupControl` or the `metaControl$fitControl` arguments
#'   when different stage settings are needed.
#' @param formula Two-sided group frontier formula on the modeled response
#'   scale.
#'   Log the response explicitly when fitting a log frontier.
#' @param ghet One-sided formula naming one observed group column, for example
#'   `~ region`.
#'   Membership is observed, not estimated as in a latent-class model.
#' @param data Nonempty data frame containing response, groups and covariates.
#' @param approach Required choice: `"battese"`, `"huang"`, or `"amsler"`.
#' @param udist One common distribution name or a character vector named by all
#'   observed groups.
#'   Aliases and parameterizations follow \code{\link{sfacross}}.
#' @param muhet,uhet,vhet Common one-sided location, inefficiency-scale and
#'   noise-variance formulas, or lists of formulas named by group.
#' @param logDepVar Logical indicating a log-response interpretation;
#'   this flag never transforms the supplied response.
#'   Exponential efficiency ratios are returned only when `TRUE`.
#'   Log distances remain available otherwise.
#' @param S Frontier orientation: 1 for production, -1 for cost.
#' @param subset Optional row-selection expression evaluated in `data`.
#'   Duplicated row indices are rejected.
#' @param weights Optional nonnegative observation weights, evaluated in `data`.
#'   Group likelihood weights are scaled to the positive-weight count within
#'   each group when `wscale = TRUE`.
#'   Battese's objective and Huang's stage use the retained weights, normalized
#'   to the pooled positive-weight count when `wscale = TRUE`.
#' @param wscale Normalize positive weights as in \code{\link{sfacross}}.
#' @param groupControl Common named list of `sfacross()` controls or a list
#'   named by all groups.
#'   Per-group controls can override the frontier RHS, `udist`, heterogeneity
#'   equations, `scaling`, starting values and numerical controls.
#'   The response expression, data, weights and orientation remain common.
#' @param metaControl Named approach-specific controls.
#'   See Details.
#' @param inference Compatibility shortcut;
#'   prefer \code{\link{bootstrapSFA}} after fitting.
#'   Amsler simulation remains controlled independently by metaControl.
#'   Named controls: `method="none"` (default) or `"bootstrap"`, `B=199`,
#'   `seed=12345`, `level=.95`, `summaries=FALSE`, `requireConvergence=TRUE`,
#'    and `maxFailureFraction=.2`.
#'   Bootstrap resamples rows within each group and refits both stages;
#'   for Amsler it refits all groups and reevaluates the stochastic envelope
#'   when `summaries=TRUE`.
#'   Failed original convergence checks skip the bootstrap unless
#'   `requireConvergence=FALSE` is explicitly requested for exploratory work.
#'   At least two successful replications are required.
#'   Fitted transformation constants are reused.
#'   Zero-weight rows are not sampled.
#'   The shared bootstrap supports equal positive weights;
#'   unequal weights require a specified sampling design.
#' @param intRule,Nodes Integration rule and node count, with the same defaults
#'   and family-specific choices as \code{\link{sfacross}}.
#'   Group and Huang-stage controls can override them independently.
#'   Use a nested `control` list for numerical tuning at either stage.
#'   Integration controls are built internally;
#'   there is no public `intControl`.
#' @param simType,Nsim,seed,prime,burn,leap,antithetics Simulated-likelihood
#'   settings as in \code{\link{sfacross}}.
#'   All eight common draw types are supported.
#'   These are distinct from Amsler's counterfactual simulation controls.
#' @param x A fitted `sfametacross` object passed to the compact `print()`
#'   method.
#' @param digits Significant digits for the compact coefficient display.
#'   Use `summary()` for group and meta-stage inference.
#' @param ... Other common `sfacross()` arguments and named legacy numerical
#'   settings accepted during migration;
#'   group-specific and Huang-stage controls can override these values.
#'
#' @details
#' All approaches fit separate group models `y=m_g+v-S*u`, with independent
#' nonnegative inefficiency and normal noise conditional on the covariates and
#' exogenous known group membership.
#' A single complete-case sample is formed across all requested equations after
#' subsetting.
#' At least two observed groups are required;
#' there is no fixed upper limit.
#' Each group needs at least six positive-weight complete rows and more
#' positive-weight rows than fitted parameters.
#'
#' **Battese** uses `criterion="lp"` (absolute log gaps, default) or `"qp"`
#' (squared log gaps), subject to `S*(m_meta-m_group)>=0`.
#' `envelope="observed"` uses each observation's own group frontier.
#' `"all_groups"` constrains every group frontier at every retained covariate
#' point, an extension that compares every group frontier at every retained
#' covariate point.
#' The objective uses each observation's gap from its own group frontier.
#' Optional `formula` is a one-sided meta RHS;
#' it defaults to the common group RHS.
#' The meta equation must have full column rank.
#' `solverTolerance=1e-7` controls the post-solve feasibility check, not
#' statistical precision.
#' Constraints guarantee the envelope only at their evaluation points.
#'
#' **Huang** regresses estimated own-group systematic frontiers on a second
#' stochastic frontier.
#' Controls are a one-sided `formula`, `udist="tnormal"`, `muhet=~1`,
#' `uhet=~1`, `vhet=~1`, `scaling=FALSE`, and a named `fitControl` list.
#' The second-stage gap law is distinct from each group's inefficiency law.
#' Other gap laws extend the paper's truncated-normal specification.
#' A fitted group curve can exceed the fitted meta curve;
#' no clipping is used.
#' The paper-style second-stage sandwich is saved separately from the ordinary
#' conditional-stage information covariance.
#' Neither alone propagates first-stage estimation uncertainty;
#' use and assess the full-pipeline bootstrap for this.
#'
#' **Amsler** constructs the maximum stochastic frontier for production and the
#' minimum for cost.
#' It estimates no additional meta coefficient vector and accepts no separate
#'  meta formula.
#' `conditioning="conditional"` (default) conditions on the observed own-group
#'  composed residual;
#' `"unconditional"` holds inputs and membership fixed without using the
#' response.
#' `dependence="independent"` (default), `"equicorrelated"` with explicit
#' `rho`, or `"matrix"` with an explicitly group-named positive-definite
#' `correlation` matrix control the counterfactual noise distribution.
#' Equicorrelation requires `-1/(K-1)<rho<1`;
#' singular endpoints are rejected.
#' These correlations are supplied sensitivity assumptions;
#' the cross-sectional data do not identify them.
#'
#' The four combinations of conditional/unconditional evaluation and
#' independent/ equicorrelated noise reproduce the earlier aos17a--d variants.
#' Additional controls are `nDraws=10000`, `seed=12345`, `keepDraws=FALSE`,
#' `posteriorTolerance=1e-6`, and `posteriorMaxNodes=32769`.
#' Conditional simulation numerically inverts the fitted posterior CDF on a log
#' scale, with adaptive accuracy checks.
#' The posterior density is proportional to
#' `f_U(u)*dnorm((e+S*u)/sigma_v)/sigma_v`.
#' Own noise is recovered as `v=e+S*u`;
#' other correlated noises are sampled conditional on that same draw.
#' Systematic means are added for every group.
#'
#' Evaluation holds fitted parameters fixed.
#' Latent predictive intervals, Monte Carlo standard errors, and bootstrap
#' sampling uncertainty are different quantities and are labeled separately.
#' Conditional meta BC efficiency is a joint expectation, not a product of
#' separately averaged components.
#' Huang's published two-stage product index is explicitly labeled as such.
#' Group-level extensions to nineteen distributions, cost orientation,
#' heteroscedasticity and alternative meta bases require sensitivity checks.
#' A flexible meta RHS can approximate an envelope that is not in the group
#' functional family;
#' a translog remains linear in its coefficients.
#' Covariate support and economic regularity are not established by envelope
#' feasibility.
#'
#' @section Huang boundary diagnostics:
#' Automatic initialization compares candidate noise allocations and
#' distribution parameters using the same integration settings.
#' Supplying starting values skips these pilot fits.
#' `metaControl$pilotIter` defaults to 100 and `noiseFractions` to
#' `c(.1,.5,.9)`.
#' `boundaryTol=1e-4` diagnoses small rowwise noise relative to residual spread.
#' `degeneracyTol=sqrt(.Machine$double.eps)` checks numerical spanning before
#' fitting.
#' These thresholds flag potential degeneracy;
#' they do not impose a minimum fitted variance or replace the KKT tolerances.
#' The exact homogeneous half-normal closure is a separate QP reference.
#' A homogeneous truncated-normal location/scale model has a numerical shape
#' profile plus exponential and Gaussian closure diagnostics.
#' With covariate-dependent `muhet` or `uhet`, all frontier/location/scale
#' coefficients vary in a local support-constrained zero-noise search.
#' `boundaryIter=200` limits each inner BFGS search, with at most ten barrier
#' updates.
#' The diagnostic record includes scores, feasible endpoints, optimizer checks
#' and comparisons with small positive noise.
#' These searches are local numerical checks and do not establish a global
#' boundary maximum.
#' Covariate-dependent `vhet` is allowed because its intercept can decrease
#' without changing the positive-noise model's finite slope parameters.
#' Scaling-property or explicitly boxed models retain rowwise/fitted-direction
#' diagnostics without this unconstrained nonscaling reference.
#' Numerical spanning by the combined frontier and truncated-normal location
#' designs is rejected in an unconstrained nonscaling model: their common
#' intercept permits positive gaps while both variances vanish.
#' The default checked bootstrap requires a verified regular-interior Huang
#' classification;
#' usable covariance remains visible with the relevant cautions.
#' Inspect `meta$diagnostics`, `meta$initialization` and
#' `meta$zeroNoiseReference`.
#' Predictions continue to use the fitted finite-noise coefficients, not the
#' boundary-reference coefficients.
#'
#' @section Likelihood domain:
#' New fits store `likelihoodDomain`, independently of convergence and
#' covariance.
#' Use \code{\link{likelihoodDomain}} to recompute the sufficient collapse-path
#' checks from the recorded bounds and positive-weight fitted design.
#' Finite estimates and usable standard errors remain available with cautions.
#' An unverified domain prevents automatic ranking and calibrated LR inference;
#' Checked bootstrap inference requires the original and accepted refits
#' to pass.
#' No variance floor is imposed automatically.
#'
#' @return An object of class `sfametacross` with named `groups` of `sfacross`
#' fits, a separate `meta` result, original aligned `modelData` and `rowIndex`,
#' resolved controls, convergence diagnostics, and optional bootstrap results.
#' Prediction and efficiency evaluation are performed on demand.
#'
#' @references Battese, G. E., Rao, D. S. P., and O'Donnell, C. J. (2004).
#' A Metafrontier Production Function for Estimation of Technical Efficiencies
#' and Technology Gaps for Firms Operating Under Different Technologies.
#' \emph{Journal of Productivity Analysis}, \bold{21}, 91--103.
#'
#' Huang, C. J., Huang, T.-H., and Liu, N.-H. (2014).
#' A new approach to estimating the metafrontier production function based on a
#' stochastic frontier framework. \emph{Journal of Productivity Analysis},
#' \bold{42}, 241--254.
#'
#' Amsler, C., O'Donnell, C. J., and Schmidt, P. (2017). Stochastic
#' metafrontiers. \emph{Econometric Reviews}, \bold{36}  , 1007--1020.
#'
#' @seealso \code{\link{sfacross}}, \code{\link{sfalcmcross}},
#' \code{\link{efficiencies}}, \code{\link{partialEffects}}
#'
#' @examples
#' \dontrun{
#' fit <- sfametacross(log(y) ~ log(k) + log(l), ghet = ~ region,
#'   data = dat, approach = "battese",
#'   udist = c(North = "hnormal", South = "gamma"),
#'   metaControl = list(criterion = "qp", envelope = "observed"))
#' summary(fit)
#' efficiencies(fit)
#' predict(fit, type = "group_frontier")
#' # Reuse Amsler group fits for a different counterfactual evaluation:
#' # predict(aos, type = "efficiency", metaControl = list(
#' #   conditioning = "conditional", dependence = "equicorrelated", rho = .5))
#' }
#' @importFrom stats coef predict
#' @export
sfametacross <- function(
    formula,
    ghet,
    data,
    approach,
    udist = "hnormal",
    muhet = ~1,
    uhet = ~1,
    vhet = ~1,
    logDepVar = TRUE,
    S = 1L,
    subset,
    weights,
    wscale = TRUE,
    groupControl = list(),
    metaControl = list(),
    inference = list(),
    intRule = "auto",
    Nodes = 64L,
    simType = "halton",
    Nsim = 256L,
    seed = 12345L,
    prime = 2L,
    burn = 10L,
    leap = 0L,
    antithetics = FALSE,
    method = "bfgs",
    itermax = 2000L,
    optimSequence = NULL,
    printInfo = FALSE,
    control = list(),
    ...,
    deAdaptive = TRUE
) {
    cl <- match.call()
    caller <- parent.frame()
    if (missing(approach)) {
        stop(
            "Choose approach = 'battese', 'huang', or 'amsler' explicitly.",
            call. = FALSE
        )
    }
    approach <- .sfa_choice(
        approach,
        c("battese", "huang", "amsler"),
        "approach"
    )
    .sfa_logical(logDepVar, "logDepVar")
    .sfa_logical(wscale, "wscale")
    if (!is.numeric(S) || length(S) != 1L || is.na(S) || !S %in% c(-1, 1)) {
        stop("S must be 1 or -1.", call. = FALSE)
    }
    if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) {
        stop(
            "'data' must be a nonempty data frame with distinct columns.",
            call. = FALSE
        )
    }
    if (inherits(formula, "Formula")) {
        if (!identical(as.integer(length(formula)), c(1L, 1L))) {
            stop(
                paste0(
                    "Use one response and one frontier RHS; ",
                    "specify heterogeneity equations separately."
                ),
                call. = FALSE
            )
        }
        formula <- stats::formula(formula, lhs = 1, rhs = 1)
    }
    if (!inherits(formula, "formula") || length(formula) != 3L) {
        stop("'formula' must be a two-sided frontier formula.", call. = FALSE)
    }
    if (
        !inherits(ghet, "formula") ||
            length(ghet) != 2L ||
            length(all.vars(ghet)) != 1L ||
            !is.symbol(ghet[[2L]]) ||
            !as.character(ghet[[2L]]) %in% names(data)
    ) {
        stop(
            "'ghet' must name one observed group column, for example ~ region.",
            call. = FALSE
        )
    }
    groupName <- as.character(ghet[[2L]])
    rows <- seq_len(nrow(data))
    if (!missing(subset)) {
        sel <- eval(substitute(subset), data, caller)
        if (!is.logical(sel) && !is.numeric(sel)) {
            stop("Invalid subset.", call. = FALSE)
        }
        rows <- rows[sel]
        rows <- rows[!is.na(rows)]
        if (anyDuplicated(rows)) {
            stop("Subset must not duplicate observations.", call. = FALSE)
        }
    }
    w <- if (missing(weights)) {
        rep(1, nrow(data))
    } else {
        eval(substitute(weights), data, caller)
    }
    if (!is.numeric(w) || length(w) != nrow(data)) {
        stop("Weights must be numeric and match data rows.", call. = FALSE)
    }
    rows <- rows[!is.na(data[[groupName]][rows]) & !is.na(w[rows])]
    if (!length(rows)) {
        stop("No complete observations remain.", call. = FALSE)
    }
    if (any(!is.finite(w[rows])) || any(w[rows] < 0)) {
        stop("Weights must be finite and nonnegative.", call. = FALSE)
    }
    labels <- as.character(data[[groupName]][rows])
    groups <- sort(unique(labels))
    if (length(groups) < 2L) {
        stop("At least two observed groups are required.", call. = FALSE)
    }
    if (groupName %in% all.vars(formula[[2L]])) {
        stop("The group indicator cannot be the response.", call. = FALSE)
    }
    common_allowed <- setdiff(
        setdiff(names(formals(sfacross)), "..."),
        c(
            "formula",
            "data",
            "subset",
            "weights",
            "wscale",
            "S",
            "logDepVar",
            "udist",
            "muhet",
            "uhet",
            "vhet",
            "scaling"
        )
    )
    numerical <- list(
        method = method,
        itermax = itermax,
        optimSequence = optimSequence,
        printInfo = printInfo,
        control = control,
        intRule = intRule,
        Nodes = Nodes,
        deAdaptive = deAdaptive,
        simType = simType,
        Nsim = Nsim,
        seed = seed,
        prime = prime,
        burn = burn,
        leap = leap,
        antithetics = antithetics
    )
    common <- .sfa_meta_controls(
        .sfa_control_args(c(numerical, list(...)), warn = TRUE),
        common_allowed,
        "..."
    )
    common$control <- .sfa_control_resolve(common$control)
    gc_allowed <- c(
        common_allowed,
        "formula",
        "udist",
        "muhet",
        "uhet",
        "vhet",
        "scaling"
    )
    if (!is.list(groupControl)) {
        stop("groupControl must be a list.", call. = FALSE)
    }
    per_group <- length(groupControl) &&
        !is.null(names(groupControl)) &&
        all(names(groupControl) %in% groups) &&
        all(vapply(groupControl, is.list, logical(1)))
    groupControl <- if (per_group) {
        lapply(groupControl, .sfa_control_args, warn = TRUE)
    } else {
        .sfa_control_args(groupControl, warn = TRUE)
    }
    gc <- if (per_group) {
        .sfa_meta_expand(groupControl, groups, "groupControl")
    } else {
        stats::setNames(
            rep(
                list(.sfa_meta_controls(
                    groupControl,
                    gc_allowed,
                    "groupControl"
                )),
                length(groups)
            ),
            groups
        )
    }
    byformula <- function(x, name) {
        if (inherits(x, "formula")) {
            stats::setNames(rep(list(x), length(groups)), groups)
        } else {
            .sfa_meta_expand(x, groups, name)
        }
    }
    uf <- byformula(uhet, "uhet")
    vf <- byformula(vhet, "vhet")
    mf <- byformula(muhet, "muhet")
    ud <- .sfa_meta_expand(udist, groups, "udist")
    specs <- lapply(seq_along(groups), function(g) {
        ctl <- .sfa_meta_controls(
            .sfa_control_args(gc[[g]], warn = TRUE),
            gc_allowed,
            paste0("groupControl$", groups[g])
        )
        a <- .sfa_fit_merge(
            c(
                list(
                    formula = formula,
                    udist = ud[[g]],
                    muhet = mf[[g]],
                    uhet = uf[[g]],
                    vhet = vf[[g]],
                    scaling = FALSE
                ),
                common
            ),
            ctl
        )
        if (inherits(a$formula, "Formula")) {
            if (!identical(as.integer(length(a$formula)), c(1L, 1L))) {
                stop(
                    "Group frontiers require one response and one RHS.",
                    call. = FALSE
                )
            }
            a$formula <- stats::formula(a$formula, lhs = 1, rhs = 1)
        }
        if (
            !inherits(a$formula, "formula") ||
                length(a$formula) != 3L ||
                !identical(a$formula[[2L]], formula[[2L]])
        ) {
            stop(
                "All group formulas must retain the same response expression.",
                call. = FALSE
            )
        }
        a$udist <- .sfacross_family(a$udist, a$scaling)$name
        for (nm in c("muhet", "uhet", "vhet")) {
            if (!inherits(a[[nm]], "formula") || length(a[[nm]]) != 2L) {
                stop(
                    "Group heterogeneity equations must be one-sided formulas.",
                    call. = FALSE
                )
            }
        }
        a
    })
    names(specs) <- groups
    mc <- .sfa_meta_control(metaControl, approach, formula)
    clean <- data[rows, , drop = FALSE]
    forms <- unlist(
        lapply(specs, function(s) {
            c(
                list(s$formula, s$uhet, s$vhet),
                if (.sfacross_family(s$udist, s$scaling)$location) list(s$muhet)
            )
        }),
        recursive = FALSE
    )
    if (approach != "amsler") {
        forms <- c(forms, list(mc$formula))
    }
    if (approach == "huang") {
        forms <- c(forms, list(mc$muhet, mc$uhet, mc$vhet))
    }
    complete <- rep(TRUE, nrow(clean))
    for (f in forms) {
        complete <- complete &
            .sfa_complete(stats::model.frame(
                f,
                clean,
                na.action = stats::na.pass
            ))
    }
    rows <- rows[complete]
    clean <- data[rows, , drop = FALSE]
    w <- w[rows]
    labels <- as.character(clean[[groupName]])
    if (!length(rows) || !setequal(unique(labels), groups)) {
        stop("Complete-case filtering removed an entire group.", call. = FALSE)
    }
    for (g in groups) {
        if (sum(labels == g & w > 0) < 6L) {
            stop(
                "Group '",
                g,
                "' needs at least six positive-weight complete observations.",
                call. = FALSE
            )
        }
    }
    if (!wscale && !is.finite(sum(w))) {
        stop("The total weight is not finite.", call. = FALSE)
    }
    fitweights <- if (wscale) .sfa_normalize_weights(w) else w
    fits <- lapply(seq_along(groups), function(g) {
        at <- which(labels == groups[g])
        a <- specs[[g]]
        a$data <- clean[at, , drop = FALSE]
        a$weights <- w[at]
        a$wscale <- wscale
        a$S <- S
        a$logDepVar <- logDepVar
        message("Group frontier: ", groups[g])
        f <- tryCatch(do.call(sfacross, a), error = function(e) {
            stop(
                "Group '",
                groups[g],
                "': ",
                conditionMessage(e),
                call. = FALSE
            )
        })
        if (sum(w[at] > 0) <= f$nParm) {
            stop(
                "Group '",
                groups[g],
                "' has too few observations for its parameter count.",
                call. = FALSE
            )
        }
        f
    })
    names(fits) <- groups
    obj <- structure(
        list(
            call = cl,
            formula = formula,
            ghet = ghet,
            groupName = groupName,
            groupNames = groups,
            groups = fits,
            groupSpecs = specs,
            commonControl = common,
            approach = approach,
            metaControl = mc,
            modelData = clean,
            rowIndex = rows,
            omittedRows = setdiff(seq_len(nrow(data)), rows),
            weights = w,
            fitWeights = fitweights,
            wscale = wscale,
            S = as.integer(S),
            logDepVar = logDepVar,
            metaVersion = 2L
        ),
        class = "sfametacross"
    )
    obj$meta <- switch(
        approach,
        battese = .sfa_meta_battese(obj),
        huang = .sfa_meta_huang(obj),
        amsler = list(correlation = .sfa_meta_correlation(mc, groups))
    )
    obj$convergence <- stats::setNames(
        vapply(
            fits,
            function(f) {
                isTRUE(f$convergenceDiagnostics$success)
            },
            logical(1)
        ),
        groups
    )
    obj$control <- obj$optimizerControl <- common$control
    obj$refitSpec <- .sfa_refit_record("sfametacross", environment())
    obj$refitSpec$args <- .sfa_fit_merge(
        obj$refitSpec$args,
        obj$commonControl
    )
    obj$refitSpec$args$metaControl <- mc
    obj$likelihoodDomain <- .sfa_likelihood_domain(obj)
    obj$inference <- .sfa_meta_bootstrap(obj, inference)
    obj$mlDate <- Sys.time()
    obj
}

# print for sfametacross ----------
#' @rdname sfametacross
#' @encoding UTF-8
#' @export
print.sfametacross <- function(
    x,
    digits = max(3, getOption("digits") - 2),
    ...
) {
    digits <- .sfa_number(digits, "digits", 1, 22, integer = TRUE)
    .sfa_meta_require_current(x)
    .sfa_meta_unused(...)
    .sfa_report_section(paste("Known-group metafrontier:", x$approach))
    .sfa_report_field("Groups", length(x$groups))
    .sfa_report_field("Likelihood observations", nobs(x))
    print(
        data.frame(
            group = x$groupNames,
            distribution = vapply(x$groups, `[[`, "", "udist"),
            checked = unname(x$convergence)
        ),
        row.names = FALSE
    )
    if (x$approach == "amsler") {
        .sfa_report_field(
            "Evaluation",
            paste(x$metaControl$conditioning, "/", x$metaControl$dependence)
        )
    }
    if (x$approach == "huang") {
        .sfa_report_field(
            "Huang stage status",
            x$meta$diagnostics$status %||% "not_assessed"
        )
        .sfa_report_field(
            "Regular interior fit",
            isTRUE(x$meta$diagnostics$regularInterior)
        )
    }
    if (x$approach == "battese") {
        .sfa_report_field(
            "Envelope",
            paste(x$metaControl$criterion, "/", x$metaControl$envelope)
        )
    }
    invisible(x)
}

# Bread for the metafrontier likelihood ----------
#' @rdname sfametacross-methods
#' @export
bread.sfametacross <- function(
    x,
    stage = c("groups", "meta"),
    group = NULL,
    ...
) {
    .sfa_meta_unused(...)
    stage <- match.arg(stage)
    if (stage == "groups" && is.null(group)) {
        return(.sfa_meta_score_blocks(x, TRUE))
    }
    out <- sandwich::bread(.sfa_meta_stage(x, stage, group))
    if (stage == "meta") {
        attr(out, "scope") <- "Conditional generated-response stage"
    }
    out
}

# Gradients Evaluated at each Observation ----------
#' @rdname sfametacross-methods
#' @encoding UTF-8
#' @export
estfun.sfametacross <- function(
    x,
    stage = c("groups", "meta"),
    group = NULL,
    ...
) {
    .sfa_meta_unused(...)
    stage <- match.arg(stage)
    if (stage == "groups" && is.null(group)) {
        return(.sfa_meta_score_blocks(x))
    }
    out <- sandwich::estfun(.sfa_meta_stage(x, stage, group))
    if (stage == "meta") {
        attr(out, "scope") <- "Conditional generated-response stage"
    }
    out
}

#' Post-estimation for known-group metafrontiers
#'
#' @name sfametacross-methods
#' @param x A fitted `sfametacross` model.
#' @param stage Estimating-function stage: `"groups"` (default) or `"meta"` for
#' Huang's conditional generated-response criterion.
#' @param group One fitted group label for `stage="groups"`.
#'   `NULL` assembles all independent group blocks.
#'   Leave `NULL` for `stage="meta"`.
#' @param ... Unused arguments are rejected.
#' @details
#' Group scores have disjoint row support, and the pooled group bread applies
#' the corresponding retained-row normalization to each information block.
#' Huang meta scores and bread condition on the estimated group frontiers.
#' They are not joint full-pipeline estimating functions.
#' The paper row-score sandwich and conditional information exclude first-stage
#' estimation uncertainty;
#' default meta inference instead uses a valid saved full-pipeline bootstrap
#' when requested and available.
#' Deterministic Battese and simulated Amsler envelopes have no extra meta
#' score or ordinary Hessian covariance.
#' Huang's boundary-reference calculations are stored separately from the
#' finite fitted parameters.
#' Shape profiles and constrained searches help diagnose a boundary solution
#' but do not establish a global optimum.
#' Summary reports both raw optimizer/KKT checks and the model-specific
#' boundary classification;
#' usable covariance is not suppressed because a check failed.
#' @return Named matrices of retained-row scores or stage-specific information
#' matrices for sandwich calculations.
#' @seealso \code{\link{sfametacross}}, \code{\link{summary}},
#' \code{\link{coef}}, \code{\link{vcov}},
#' \code{\link{predict.sfametacross}}, \code{\link{partialEffects}}
NULL
