################################################################################
#                                                                              #
# R functions for the sfaR package                                             #
#                                                                              #
################################################################################

#------------------------------------------------------------------------------#
# Model: Endogeneity Correction Stochastic Frontier Analysis                   #
# Data: Cross sectional data & Pooled data                                     #
#------------------------------------------------------------------------------#

#' Stochastic frontiers with continuous endogenous regressors
#'
#' Fit a control-function stochastic frontier by joint maximum likelihood or
#' two-step estimation.
#' Endogenous variables may enter the frontier, inefficiency scale, conditional
#' noise variance, or several equations.
#'
#' @param control Named numerical estimation settings.
#'   See \code{\link{sfaR-control}} for defaults, scaling and KKT checks.
#'   Settings are shared by optimizer stages unless a stage overrides them.
#'   Final KKT checks use the common tolerances.
#'   Endogeneity additionally supports `warmStart = TRUE` for automatic joint
#'   initialization and an optional optimizer-only `seed` override.
#' @param printInfo Enable optimizer traces and detailed initialization notes.
#'   Brief stage and stopping messages are still emitted when `FALSE`.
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
#' @param formula One-response frontier formula on the modeled response scale.
#'   Transform the response explicitly, for example `log(output) ~ logK + logL`.
#' @param endogenous One-sided formula listing distinct original continuous
#'   numeric data columns.
#'   Specify squares and interactions in the structural formulas.
#'   They are calculated from the declared variables rather than fitted as
#'   additional reduced-form responses.
#'   Use \code{\link{sfacross}} when there are no endogenous variables.
#' @param instruments Complete one-sided reduced-form design: included
#'   exogenous structural covariates plus excluded instruments.
#'   The declared endogenous variables cannot occur in this design.
#'   At least one excluded variable is required.
#'   Instrument validity is an identifying assumption, not established by the
#'   reported tests.
#' @param data Nonempty data frame.
#'   A single aligned complete-case sample covers the response, all equations,
#'   instruments, endogenous variables and weights.
#' @param uhet,vhet One-sided log-variance equations, each including an
#'   intercept.
#'   `uhet` models the squared family scale, with the same meaning as in
#'   \code{\link{sfacross}}.
#'   For lognormal inefficiency it is the log-inefficiency variance.
#'   For truncated-normal scaling see `scaling` below.
#'   Here `vhet` models the conditional innovation variance `sigma_w^2`.
#'   This differs from the marginal variance of the original frontier noise.
#' @param udist Inefficiency law, using the nineteen \code{\link{sfacross}}
#'   names and aliases: `hnormal`, `tnormal`, `foldednormal`, `exponential`,
#'   `rayleigh`, `uniform`, `gamma`, `lognormal`, `weibull`, `genexponential`,
#'   `tslaplace`, `wexponential`, `lindley`, `nakagami`, `invgauss`,
#'   `birnsaun`, `gengamma`, `betaexpo`, or `gb2`.
#'   Half-normal remains the default.
#' @param muhet One-sided location equation for nonscaling truncated-normal,
#'   folded-normal or lognormal inefficiency.
#'   For lognormal this is the mean of log inefficiency.
#'   Other families require the default `~1`.
#' @param scaling Use the truncated-normal scaling property, requiring
#'   `udist="tnormal"`.
#'   The non-intercept `uhet` columns determine \eqn{\log h_u}.
#'   The model separately estimates a baseline location \eqn{\tau} and log
#'   squared scale \eqn{c_u}, giving location \eqn{\tau h_u} and scale
#'   \eqn{\exp(c_u/2)h_u}.
#' @param intRule `"auto"` or a family-supported integration rule.
#'   Analytic families use their closed-form convolution.
#'   Numeric defaults and options match \code{\link{sfacross}}: Gamma/Nakagami
#'   PCF;
#'   Weibull/lognormal/inverse Gaussian/generalized gamma/GB2 DE;
#'   Birnbaum-Saunders SL;
#'   beta-exponential GJ.
#' @param Nodes Quadrature node count, default 64.
#'   Integration controls are built internally, using the same family rules as
#'   \code{\link{sfacross}}.
#'   Automatic DE selection uses the corrected-response pilot.
#'   With `deAdaptive = FALSE`, `Nodes` supplies the fixed base-grid count.
#'   Both modes keep the grid fixed during each optimizer sequence.
#'   The final DE check evaluates the complete fitted estimator on finer grids.
#' @param simType,Nsim,seed,prime,burn,leap,antithetics Simulated-likelihood
#'   settings as in \code{\link{sfacross}}.
#'   Defaults are Halton, 256 draws, seed 12345, prime 2, burn 10 and leap zero.
#'   All common draw types are supported.
#'   Antithetics follows the same draw-type restrictions as sfacross.
#'   The fitted rule and simulation controls are saved for post-estimation.
#' @param S 1 for production and -1 for cost, as in \code{\link{sfacross}}.
#' @param logDepVar Whether multiplicative log-frontier efficiencies are
#'   appropriate.
#'   The flag does not transform the supplied response.
#'   `FALSE` reports raw inefficiency distances without imposing exponential
#'   efficiency ratios.
#' @param estimator `"joint"` (default) or `"two_step"`.
#'   Joint ML estimates the frontier and reduced forms together.
#'   Two-step uses exact weighted Gaussian reduced-form estimates followed by
#'   conditional frontier estimation.
#' @param subset Optional selection expression evaluated in `data`.
#'   Duplicated row indices are rejected.
#' @param weights Optional nonnegative weights evaluated in `data`.
#' @param wscale Normalize weights to the positive-weight retained sample
#'   size using overflow-safe scaling.
#'   Zero-weight rows do not change the normalization.
#'   The same weights multiply both joint likelihood components.
#' @param start Optional full named or unnamed parameter vector.
#'   Named values are aligned to the fitted layout.
#'   For two-step fitting, its reduced-form block is replaced by the exact
#'   first-stage estimates.
#'   `NULL` uses weighted reduced forms and a family-specific augmented-mean
#'   initializer;
#'   joint ML optionally warms up with a conditional fit.
#' @param method Optimizer name accepted by the common package framework;
#'   default `"nlminb"`.
#' @param itermax Maximum iterations for each final optimization stage.
#' @param optimSequence Optional optimizer sequence as in
#'   \code{\link{sfacross}}.
#' @param bootstrap Compatibility shortcut;
#'   prefer \code{\link{bootstrapSFA}} after fitting.
#'   This delegates to the shared complete-estimator pairs engine.
#'   Controls: `B=0` (disabled), `seed=12345`, `level=.95`,
#'   `requireConvergence=TRUE`, and `maxFailureFraction=.2`.
#'   Positive B must be at least two.
#'   Resampling refits the complete estimator;
#'   failed replications are recorded.
#'   This is independent row resampling, not survey, clustered or panel
#'   resampling.
#'
#' @param x A fitted `sfaendocross` object passed to the compact `print()`
#'   method.
#' @param digits Significant digits for the compact coefficient display.
#'   Use `summary()` for coefficient standard errors, tests and diagnostics.
#' @param ... Named legacy numerical arguments, accepted during migration.
#'   New calls should use `control`.
#'   Conflicting duplicate settings and unused arguments are rejected.
#' @details
#' Let \eqn{D} contain the declared endogenous variables and \eqn{Q} the full
#' exogenous design.
#' The reduced forms and conditional frontier are
#' \deqn{D=Q\Pi+R,\qquad Y_i=\mathbf{x}_i'\boldsymbol\beta+h_i
#' \mathbf{r}_i'\boldsymbol\eta+W_i-SU_i.}
#' Each row of \eqn{R} is normal with positive-definite covariance \eqn{\Omega}.
#' The normal innovation \eqn{W_i} and inefficiency \eqn{U_i} are conditionally
#' independent.
#' The control multiplier is \eqn{h_i=\sigma_{w,i}/\sigma_{w,0}}, where
#' \eqn{\sigma_{w,0}} is the reference noise scale.
#' The `uhet` and `vhet` formulas specify the log squared inefficiency scale
#' and conditional innovation variance.
#' Location and shape parameter blocks follow \code{\link{sfacross}}.
#' The reference scale sigma_w0 comes from the noise intercept.
#' This controls dependence through observed determinants;
#' arbitrary remaining dependence between the latent inefficiency and noise
#' innovations is not modeled.
#'
#' Omega is parameterized by a lower Cholesky factor with log-positive diagonal.
#' With \eqn{m} endogenous variables, this block has \eqn{m(m+1)/2} parameters.
#' Correction coefficients eta are unrestricted regression coefficients, not
#' correlations.
#' A component eta_j=0 need not mean zero pairwise residual/noise covariance
#' when reduced-form residuals correlate.
#'
#' Joint ML adds the conditional frontier and Gaussian reduced-form densities.
#' TMB differentiates through the reduced-form parameters and the
#' heteroscedastic control correction.
#' The plain-R observation evaluator supplies an independent value check.
#' Two-step covariance defaults to the full stacked-score sandwich.
#' Its sensitivity has conditional score derivatives with respect to
#' first-stage parameters and a zero lower-left block.
#' Ordinary conditional-stage information is separately accessible and does not
#' propagate first-stage uncertainty.
#'
#' Included exogenous raw variables from every structural equation must occur
#' in the instrument formula.
#' Appropriate functional forms remain the user's responsibility.
#' Rank, covariance, residual-degree-of-freedom and first-stage relevance
#' diagnostics are provided.
#' Descriptive first-stage F statistics and partial R-squared do not prove
#' strong system identification or valid exclusion.
#' Offset terms are not implemented.
#' Prediction and bootstrap refits reuse fitted transformation constants and
#' factor levels.
#'
#' Under eta=0, the frontier likelihood equals the ordinary SFA likelihood for
#' the selected family, while the joint density retains its reduced-form
#' component.
#' Joint and frontier-only information criteria therefore have different
#' targets.
#' For two-step fits the evaluated joint criterion is not a maximized joint
#' likelihood;
#' information criteria and LR tests are not supplied for it.
#' With arbitrary analytic weights, likelihood interpretations and information
#' criteria require sampling assumptions appropriate to the weighted criterion.
#'
#' Usable covariance-based standard errors remain visible when convergence
#' checks fail;
#' covariance validity and KKT diagnostics are reported separately.
#' Near-zero noise or inefficiency scales, weak instruments and collinear
#' controls can cause boundary or identification issues.
#' Bootstrap coverage is not established by the numerical validation tests.
#' The original half-normal control-function construction motivates this
#' implementation;
#' the other distributions extend the inefficiency specification under the same
#' control-function assumptions.
#' GB2 prior-moment existence conditions are retained;
#' response-mean predictions are unavailable when the fitted prior mean does
#' not exist.
#' Conditional inefficiency is a different target and is evaluated using the
#' fitted kernel.
#'
#' Fits use `endoVersion = 3`;
#' refit objects created by earlier experimental versions.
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
#' @return An `sfaendocross` object with the full coefficient vector, parameter
#' index, joint and component criteria, model matrices and fitted
#' transformation settings, original row indices, integration settings, family/
#' location/shape specification, reduced-form relevance diagnostics, checked
#' optimizer status, covariance estimates and optional bootstrap results.
#'
#' @references Karakaplan, M. U. and Kutlu, L. (2017).
#' Handling Endogeneity in Stochastic Frontier Analysis.
#' \emph{Economics Bulletin}, \bold{37}(2), 889--901.
#'
#' Karakaplan, M. U. (2017). Fitting endogenous stochastic frontier models in
#' Stata. \emph{Stata Journal}, \bold{17}(1), 39--55.
#'
#' @seealso \code{\link{endogeneityTest}}, \code{\link{efficiencies}},
#' \code{\link{partialEffects}}, \code{\link{sfacross}}
#'
#' @examples
#' \dontrun{
#' fit <- sfaendocross(log(output) ~ logK + logL,
#'   endogenous = ~ logK + management_index,
#'   instruments = ~ logL + experience + soil_quality + distance + policy_index,
#'   uhet = ~ management_index + experience, data = dat)
#' summary(fit)
#' endogeneityTest(fit)
#' efficiencies(fit)
#' predict(fit, type = "control")
#' # Add udist="gamma" for Gamma inefficiency, or
#' # udist="lognormal", muhet=~management_index for a location equation.
#' # estimator = "two_step" uses a first-stage-adjusted stacked covariance.
#' }
#' @export
sfaendocross <- function(
    formula,
    endogenous,
    instruments,
    data,
    uhet = ~1,
    vhet = ~1,
    udist = "hnormal",
    S = 1L,
    logDepVar = TRUE,
    estimator = c("joint", "two_step"),
    subset,
    weights,
    wscale = TRUE,
    start = NULL,
    method = "nlminb",
    itermax = 2000L,
    optimSequence = NULL,
    control = list(),
    bootstrap = list(),
    muhet = ~1,
    scaling = FALSE,
    intRule = "auto",
    Nodes = 64L,
    simType = "halton",
    Nsim = 256L,
    seed = 12345L,
    prime = 2L,
    burn = 10L,
    leap = 0L,
    antithetics = FALSE,
    deAdaptive = TRUE,
    printInfo = FALSE,
    ...
) {
    .sfa_control_bind(
        control,
        list(...),
        environment(),
        "endo",
        print_supplied = !missing(printInfo)
    )
    optimizerControl <- control

    cl <- match.call()
    caller <- parent.frame()
    estimator <- match.arg(estimator)
    .sfa_logical(scaling, "scaling")
    spec <- .sfacross_family(udist, scaling)
    if (spec$name == "zero") {
        stop(
            "Choose one of the nineteen continuous inefficiency distributions.",
            call. = FALSE
        )
    }
    if (!spec$location || scaling) {
        if (
            !inherits(muhet, "formula") ||
                length(muhet) != 2L ||
                length(all.vars(muhet)) ||
                !identical(attr(stats::terms(muhet), "intercept"), 1L)
        ) {
            stop(
                "muhet is available only for nonscaling truncated-normal, folded-normal and lognormal families.",
                call. = FALSE
            )
        }
    }
    .sfa_logical(logDepVar, "logDepVar")
    .sfa_logical(wscale, "wscale")
    if (!is.numeric(S) || length(S) != 1L || is.na(S) || !S %in% c(-1, 1)) {
        stop("S must be 1 or -1.", call. = FALSE)
    }
    itermax <- .sfa_number(itermax, "itermax", 1, integer = TRUE)
    seed <- .sfa_number(seed, "seed", 0, .Machine$integer.max, integer = TRUE)
    .sfa_logical(antithetics, "antithetics")
    control$printInfo <- printInfo
    if (is.null(control$seed)) {
        control$seed <- seed
    }
    if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) {
        stop(
            "'data' must be a nonempty data frame with distinct column names.",
            call. = FALSE
        )
    }
    if (inherits(formula, "Formula")) {
        if (!identical(as.integer(length(formula)), c(1L, 1L))) {
            stop(
                "Use one frontier RHS and separate heterogeneity formulas.",
                call. = FALSE
            )
        }
        formula <- stats::formula(formula, lhs = 1, rhs = 1)
    }
    if (!inherits(formula, "formula") || length(formula) != 3L) {
        stop("formula must be two-sided.", call. = FALSE)
    }
    for (nm in c("endogenous", "instruments", "uhet", "vhet", "muhet")) {
        f <- get(nm)
        if (!inherits(f, "formula") || length(f) != 2L) {
            stop(nm, " must be a one-sided formula.", call. = FALSE)
        }
    }
    endo <- all.vars(endogenous)
    ef <- stats::model.frame(endogenous, data, na.action = stats::na.pass)
    if (
        !length(endo) ||
            !identical(names(ef), endo) ||
            any(
                !vapply(
                    data[endo],
                    function(x) is.numeric(x) && is.null(dim(x)),
                    logical(1)
                )
            )
    ) {
        stop(
            "'endogenous' must list the original continuous numeric columns, without transformations.",
            call. = FALSE
        )
    }
    rhs <- function(f) {
        tt <- stats::terms(f, data = data)
        if (length(attr(tt, "offset"))) {
            stop(
                "Offset terms are not supported in this estimator.",
                call. = FALSE
            )
        }
        stats::reformulate(
            attr(tt, "term.labels"),
            intercept = attr(tt, "intercept") == 1L,
            env = environment(f)
        )
    }
    forms <- list(
        X = rhs(formula),
        U = rhs(uhet),
        W = rhs(vhet),
        Q = rhs(instruments)
    )
    if (spec$location && !scaling) {
        forms$A <- rhs(muhet)
    }
    formula <- stats::as.formula(
        call("~", formula[[2L]], forms$X[[2L]]),
        env = environment(formula)
    )
    structural <- unique(unlist(lapply(
        forms[intersect(c("X", "U", "W", "A"), names(forms))],
        all.vars
    )))
    if (length(setdiff(endo, structural))) {
        stop(
            "Every declared endogenous variable must occur in a structural equation.",
            call. = FALSE
        )
    }
    qvars <- all.vars(forms$Q)
    if (length(intersect(endo, qvars))) {
        stop(
            "Endogenous variables cannot be used as their own exogenous instruments.",
            call. = FALSE
        )
    }
    missingExog <- setdiff(setdiff(structural, endo), qvars)
    if (length(missingExog)) {
        stop(
            "Include structural exogenous variables in instruments: ",
            paste(missingExog, collapse = ", "),
            call. = FALSE
        )
    }
    excluded <- setdiff(qvars, structural)
    if (!length(excluded)) {
        stop(
            "At least one excluded instrument variable is required.",
            call. = FALSE
        )
    }
    rows <- seq_len(nrow(data))
    if (!missing(subset)) {
        sel <- eval(substitute(subset), data, caller)
        if (!is.logical(sel) && !is.numeric(sel)) {
            stop("Invalid subset.", call. = FALSE)
        }
        rows <- rows[sel]
        rows <- rows[!is.na(rows)]
    }
    if (anyDuplicated(rows)) {
        stop("subset must not duplicate rows.", call. = FALSE)
    }
    w <- if (missing(weights)) {
        rep(1, nrow(data))
    } else {
        eval(substitute(weights), data, caller)
    }
    if (!is.numeric(w) || length(w) != nrow(data)) {
        stop("weights must match the data rows.", call. = FALSE)
    }
    clean <- data[rows, , drop = FALSE]
    complete <- !is.na(w[rows])
    for (f in c(list(formula, endogenous), forms)) {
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
    if (!nrow(clean)) {
        stop("No complete observations remain.", call. = FALSE)
    }
    if (any(!is.finite(w)) || any(w < 0) || !any(w > 0)) {
        stop(
            "weights must be finite, nonnegative, and positive for some rows.",
            call. = FALSE
        )
    }
    wfit <- if (wscale) .sfa_normalize_weights(w) else w
    if (!wscale && !is.finite(sum(w))) {
        stop("The total weight is not finite.", call. = FALSE)
    }
    designs <- lapply(forms, .sfa_endo_design, data = clean)
    M <- lapply(designs, `[[`, "X")
    M$D <- as.matrix(clean[endo])
    for (nm in names(designs)) {
        if (
            qr(M[[nm]][w > 0, , drop = FALSE] * sqrt(wfit[w > 0]))$rank <
                ncol(M[[nm]])
        ) {
            stop(
                "Rank-deficient positive-weight ",
                nm,
                " equation.",
                call. = FALSE
            )
        }
    }
    ix <- .sfa_endo_layout(M, endo, spec, scaling)
    if (is.na(ix$noiseIntercept) || is.na(ix$uIntercept)) {
        stop("uhet and vhet must include an intercept.", call. = FALSE)
    }
    if (sum(w > 0) <= max(length(ix$theta), ncol(M$Q) + ncol(M$D) - 1L)) {
        stop(
            "Insufficient residual degrees of freedom for the requested system.",
            call. = FALSE
        )
    }
    if (scaling && ix$uIntercept != 1L) {
        stop(
            "The scaling intercept must be the first uhet column.",
            call. = FALSE
        )
    }
    Nodes <- .sfa_number(Nodes, "Nodes", 2, integer = TRUE)
    integration <- .sfa_integration(
        spec,
        intRule,
        list(),
        Nodes,
        simType,
        Nsim,
        seed,
        prime,
        burn,
        leap,
        antithetics,
        control$gradtol,
        deAdaptive = deAdaptive
    )
    fullFrame <- stats::model.frame(formula, clean, na.action = stats::na.pass)
    y <- stats::model.response(fullFrame, "numeric")
    if (
        !is.numeric(y) ||
            !is.null(dim(y)) ||
            length(y) != nrow(clean) ||
            any(!is.finite(y))
    ) {
        stop(
            "A finite univariate numeric modeled response is required.",
            call. = FALSE
        )
    }
    y <- as.numeric(y)
    termsQ <- attr(designs$Q$terms, "term.labels")
    termsExcluded <- which(vapply(
        termsQ,
        function(t) any(all.vars(parse(text = t)[[1L]]) %in% excluded),
        logical(1)
    ))
    columnsExcluded <- which(attr(M$Q, "assign") %in% termsExcluded)
    obj <- structure(
        list(
            call = cl,
            formula = formula,
            formulas = forms,
            endogenous = endogenous,
            instruments = instruments,
            endogenousNames = endo,
            excludedVariables = excluded,
            excludedColumns = columnsExcluded,
            modelData = clean,
            rowIndex = rows,
            omittedRows = setdiff(seq_len(nrow(data)), rows),
            designs = designs,
            responseTerms = attr(fullFrame, "terms"),
            matrices = M,
            y = y,
            weights = w,
            fitWeights = wfit,
            wscale = wscale,
            S = as.integer(S),
            logDepVar = logDepVar,
            estimator = estimator,
            udist = spec$name,
            spec = spec,
            scaling = scaling,
            index = ix,
            integration = integration,
            Nodes = Nodes,
            deAdaptive = deAdaptive,
            simulation = list(
                simType = simType,
                Nsim = Nsim,
                seed = seed,
                prime = prime,
                burn = burn,
                leap = leap,
                antithetics = antithetics
            ),
            method = method,
            itermax = itermax,
            optimSequence = optimSequence,
            control = control,
            endoVersion = 3L
        ),
        class = "sfaendocross"
    )
    first <- .sfa_endo_initial(obj)
    obj$firstStage <- first
    auto <- is.null(start)
    p <- if (auto) first$par else .sfa_align_start(start, ix$names)
    if (estimator == "two_step") {
        p[ix$lambda] <- first$par[ix$lambda]
    }
    fitted <- .sfa_endo_fit(obj, p, auto)
    result <- fitted$result
    obj$engine <- fitted$engine
    obj$intInfo <- obj$engine$intInfo
    obj$intRuleUsed <- obj$engine$intRuleUsed
    obj$initialConditional <- fitted$initialConditional
    p <- result$fullParam
    reduced <- .sfa_endo_backend(obj, p, 2L)
    on.exit(reduced$free(), add = TRUE)
    joint <- .sfa_endo_backend(obj, p, 0L)
    on.exit(joint$free(), add = TRUE)
    p <- result$fullParam
    names(p) <- ix$names
    obj$mlParam <- p
    obj$startVal <- if (auto) first$par else .sfa_align_start(start, ix$names)
    obj$nParm <- length(p)
    obj$optim_stages <- result$optim_stages
    obj$convergenceDiagnostics <- result$mleObj$convergenceDiagnostics
    obj$mleObj <- result$mleObj
    obj$initialization <- list(
        method = if (auto) {
            "Reduced-form and conditional frontier starts"
        } else {
            "User-supplied frontier start"
        },
        notes = first$notes %||% character()
    )
    obj$mlDate <- format(Sys.time(), "Model estimated on %Y-%m-%d %H:%M")
    obj$jointHessian <- joint$ad$hess(p)
    dimnames(obj$jointHessian) <- list(names(p), names(p))
    obj$jointScores <- attr(joint$obs_fun(p), "gradient")
    colnames(obj$jointScores) <- names(p)
    obj$reducedHessian <- reduced$ad$hess(p)
    # The additive criterion shares all conditional derivatives;
    # RF contributes only to its own nuisance block, so theta rows involve no
    # subtraction loss.
    obj$conditionalHessian <- obj$jointHessian - obj$reducedHessian
    obj$conditionalCovariance <- .sfa_endo_information(obj$conditionalHessian[
        ix$theta,
        ix$theta,
        drop = FALSE
    ])
    dimnames(obj$conditionalCovariance) <- list(
        names(p)[ix$theta],
        names(p)[ix$theta]
    )
    if (estimator == "joint") {
        obj$covariance <- .sfa_endo_information(obj$jointHessian)
        obj$sensitivity <- -obj$jointHessian
        obj$scores <- obj$jointScores
        valid <- isTRUE(attr(obj$covariance, "valid"))
    } else {
        rfScores <- attr(reduced$obs_fun(p), "gradient")
        stack <- .sfa_endo_stacked(
            p,
            NULL,
            reduced,
            ix,
            C = obj$conditionalHessian,
            F = obj$reducedHessian,
            conditionalScores = obj$jointScores - rfScores,
            reducedScores = rfScores
        )
        obj$covariance <- stack$covariance
        obj$sensitivity <- stack$A
        obj$scores <- stack$scores
        obj$stackedCondition <- stack$condition
        valid <- all(is.finite(obj$covariance)) &&
            stack$condition < 1e12 &&
            isTRUE(attr(obj$conditionalCovariance, "valid"))
    }
    obj$inferenceReady <- isTRUE(obj$convergenceDiagnostics$success) &&
        valid &&
        .sfa_endo_valid(p, ix) &&
        !.sfa_order_inference_failed(obj)
    report <- joint$ad$report(p)
    obj$logLConditional <- as.numeric(report$llConditional)
    obj$logLReduced <- as.numeric(report$llReduced)
    obj$logLJoint <- obj$logLConditional + obj$logLReduced
    obj$mlLoglik <- sum(obj$logLJoint)
    rfFinal <- .sfa_endo_parts(p, M, ix)
    dimnames(rfFinal$Pi) <- list(colnames(M$Q), endo)
    dimnames(rfFinal$Omega) <- dimnames(rfFinal$L) <- list(endo, endo)
    dimnames(rfFinal$R) <- list(rownames(clean), endo)
    obj$reducedForm <- list(
        coefficients = rfFinal$Pi,
        Omega = rfFinal$Omega,
        L = rfFinal$L,
        residuals = rfFinal$R
    )
    obj$firstStage$scope <- "Initial Gaussian reduced-form fit; relevance diagnostics use this fit"
    obj$gradient <- colSums(obj$scores)
    if (!obj$inferenceReady) {
        obj$diagnosticNotes <- "Checked convergence or information requirements were not established; inspect KKT and covariance diagnostics. Usable covariance remains available."
    }
    obj$optimizerControl <- optimizerControl
    obj$printInfo <- printInfo
    obj$refitSpec <- .sfa_refit_record("sfaendocross", environment())
    obj$likelihoodDomain <- .sfa_likelihood_domain(obj)
    obj$bootstrap <- .sfa_endo_bootstrap(obj, bootstrap)
    obj
}

# print for sfaendocross ----------
#' @rdname sfaendocross
#' @encoding UTF-8
#' @export
print.sfaendocross <- function(
    x,
    digits = max(3, getOption("digits") - 2),
    ...
) {
    .sfa_endo_unused(...)
    .sfa_endo_require(x)
    digits <- .sfa_number(digits, "digits", 1, 22, integer = TRUE)
    .sfa_report_section(paste("Endogenous stochastic frontier:", x$estimator))
    .sfa_report_field(
        "Response",
        paste(deparse(x$formula[[2L]]), collapse = " ")
    )
    .sfa_report_field("Distribution", x$udist)
    .sfa_report_field(
        "Orientation",
        if (x$S == 1) {
            "Production/profit"
        } else {
            "Cost"
        }
    )
    .sfa_report_field("Likelihood observations", nobs(x))
    .sfa_report_field("Parameters", length(x$mlParam))
    .sfa_report_field("Integration", toupper(x$intRuleUsed))
    .sfa_report_field(
        "Checked convergence",
        x$convergenceDiagnostics$success %||% NA
    )
    cat("\nFrontier coefficients\n")
    print(coef(x, block = "frontier"), digits = digits)
    cat("Use summary() for inference, moments and estimation diagnostics.\n")
    invisible(x)
}

# Bread for the endogeneous likelihood ----------
#' @rdname sfaendocross-methods
#' @export
bread.sfaendocross <- function(x, ...) {
    .sfa_endo_unused(...)
    .sfa_endo_require(x)
    P <- length(x$mlParam)
    V <- tryCatch(
        solve(x$sensitivity) * nrow(x$modelData),
        error = function(e) matrix(NA_real_, P, P)
    )
    dimnames(V) <- list(names(x$mlParam), names(x$mlParam))
    V
}

# Gradients Evaluated at each Observation ----------
#' @rdname sfaendocross-methods
#' @encoding UTF-8
#' @export
estfun.sfaendocross <- function(x, ...) {
    .sfa_endo_unused(...)
    .sfa_endo_require(x)
    v <- x$scores
    rownames(v) <- rownames(x$modelData)
    v
}

#' Post-estimation for endogenous stochastic frontiers
#'
#' @name sfaendocross-methods
#' @param x A fitted `sfaendocross` model.
#' @param ... Unused arguments are rejected.
#' @details
#' Joint ML uses full joint likelihood scores, including reduced-form nuisance
#' parameters.
#' Two-step estimation instead uses stacked estimating functions.
#' `bread()` is the inverse sensitivity multiplied by the number of retained
#' score rows;
#' `estfun()` retains those rows, including zero-weight rows.
#' The two-step sensitivity inverse is generally nonsymmetric.
#' Use `vcov(fit)` for its corrected covariance;
#' an explicit score sandwich must transpose the right bread factor.
#' The direct `sandwich::sandwich()` shortcut assumes symmetric bread.
#' Covariance availability is separate from checked convergence.
#' Reduced-form relevance diagnostics do not establish instrument validity.
#' Prediction uses the conditional innovation variance, which differs from raw
#' noise variance under the control-function specification.
#' Conditional efficiencies and latent bounds hold fitted coefficients fixed.
#' @return `bread()` returns a named sensitivity-inverse matrix and `estfun()`
#' returns a retained-row estimating-function matrix.
#' @seealso \code{\link{sfaendocross}}, \code{\link{summary}},
#' \code{\link{vcov}}, \code{\link{predict.sfaendocross}},
#' \code{\link{efficiencies}}, \code{\link{endogeneityTest}}
NULL
