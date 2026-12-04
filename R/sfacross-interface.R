################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Helpers shared by fitting and post-estimation
#-------------------------------------------------------------------------------

# Distribution-specific functions, shapes + likelihood ----------
.sfacross_families <- local({
    stems <- c(
        hnormal = "halfnorm",
        exponential = "exponorm",
        tnormal = "truncnorm",
        foldednormal = "foldnorm",
        rayleigh = "raynorm",
        uniform = "uninorm",
        gamma = "gammanorm",
        lognormal = "lognorm",
        weibull = "weibullnorm",
        genexponential = "genexponorm",
        tslaplace = "tslnorm",
        wexponential = "wexponorm",
        lindley = "lindleynorm",
        nakagami = "nakagaminorm",
        invgauss = "invgaussnorm",
        birnsaun = "birnsaunnorm",
        gengamma = "gengammanorm",
        betaexpo = "betaexponorm",
        gb2 = "gb2norm"
    )
    shapes <- list(
        gamma = "log_P",
        weibull = "log_k",
        tslaplace = "log_lambda",
        wexponential = "log_alpha",
        nakagami = "log_mu",
        invgauss = "log_kappa",
        birnsaun = "log_alpha",
        gengamma = c("log_d", "log_p"),
        betaexpo = c("log_a", "log_b"),
        gb2 = c("log_a", "log_p", "log_q")
    )
    model <- c(
        hnormal = "sfacrossHnormal",
        exponential = "sfacrossExponential",
        tnormal = "sfacrossTnormal",
        foldednormal = "sfacrossFoldednormal",
        rayleigh = "sfacrossRayleigh",
        uniform = "sfacrossUniform",
        genexponential = "sfacrossGenexpo",
        tslaplace = "sfacrossTsl",
        wexponential = "sfacrossWeightedexponential",
        lindley = "sfacrossLindley"
    )
    out <- lapply(names(stems), function(n) {
        st <- stems[[n]]
        marg <- if (n == "gb2") {
            "b2norm"
        } else {
            st
        }
        list(
            start = paste0("cst", st),
            like = paste0("c", st, "like"),
            eff = paste0("c", st, "eff"),
            mean = paste0("cmarg", marg, "_Eu"),
            variance = paste0("cmarg", marg, "_Vu"),
            conditional = paste0("cmarg", marg, "_Eu_cond"),
            frontier = paste0("cpart", st, "_Eu_cond"),
            location = n %in% c("tnormal", "foldednormal", "lognormal"),
            shape = shapes[[n]] %||% character(),
            model = unname(model[n]),
            numeric = n %in%
                c(
                    "gamma",
                    "weibull",
                    "lognormal",
                    "nakagami",
                    "invgauss",
                    "birnsaun",
                    "gengamma",
                    "betaexpo",
                    "gb2"
                )
        )
    })
    names(out) <- names(stems)
    out
})

# Resolve a distribution name and return its model elements ----------
.sfacross_family <- function(udist, scaling = FALSE) {
    if (!is.character(udist) || length(udist) != 1L || is.na(udist)) {
        stop("'udist' must be one distribution name.", call. = FALSE)
    }
    key <- gsub("[ _-]", "", tolower(trimws(udist)))
    key <- unname(key)
    aliases <- c(
        halfnormal = "hnormal",
        truncatednormal = "tnormal",
        weightedexponential = "wexponential",
        betaexponential = "betaexpo",
        betaexp = "betaexpo",
        inversegaussian = "invgauss",
        birnbaumsaunders = "birnsaun",
        generalizedgamma = "gengamma",
        generalizedexponential = "genexponential",
        truncatedskewedlaplace = "tslaplace"
    )
    if (key %in% names(aliases)) {
        key <- aliases[[key]]
    }
    if (key == "zero") {
        if (isTRUE(scaling)) {
            stop(
                "A zero-inefficiency component has no scaling equation.",
                call. = FALSE
            )
        }
        return(.sfa_zero_family())
    }
    spec <- .sfacross_families[[key]]
    if (is.null(spec)) {
        stop(
            paste0(
                "Unknown inefficiency distribution. ",
                "Choose: "
            ),
            paste(names(.sfacross_families), collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    if (isTRUE(scaling)) {
        if (key != "tnormal") {
            stop("'scaling = TRUE' requires udist = 'tnormal'.", call. = FALSE)
        }
        spec$start <- "csttruncnormscal"
        spec$like <- "ctruncnormscalike"
        spec$eff <- "ctruncnormscaleff"
        spec$mean <- "cmargtruncnormscal_Eu"
        spec$variance <- "cmargtruncnormscal_Vu"
        spec$conditional <- "cmargtruncnormscal_Eu_cond"
        spec$frontier <- "cparttruncnormscal_Eu_cond"
        spec$model <- "sfacrossTnormalscaling"
    }
    spec$name <- key
    spec
}

# Validate a single nonmissing logical value ----------
.sfa_logical <- function(x, name) {
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
        stop("'", name, "' must be TRUE or FALSE.", call. = FALSE)
    }
    x
}

# Validate a finite numeric value ----------
.sfa_number <- function(
    x,
    name,
    lower = -Inf,
    upper = Inf,
    integer = FALSE,
    strict = FALSE
) {
    if (
        !is.numeric(x) ||
            length(x) != 1L ||
            !is.finite(x) ||
            (if (strict) {
                x <= lower
            } else {
                x < lower
            }) ||
            x > upper ||
            (integer && (x != floor(x) || x > .Machine$integer.max))
    ) {
        stop(
            "Invalid '",
            name,
            "': expected a finite ",
            if (integer) {
                "integer"
            } else {
                "number"
            },
            " in the documented range.",
            call. = FALSE
        )
    }
    if (integer) {
        as.integer(x)
    } else {
        x
    }
}

# Validate a character option and return its lowercase form ----------
.sfa_choice <- function(x, choices, name) {
    if (
        !is.character(x) ||
            length(x) != 1L ||
            is.na(x) ||
            !unname(tolower(x)) %in% choices
    ) {
        stop(
            "'",
            name,
            "' must be one of: ",
            paste(choices, collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    unname(tolower(x))
}

# Identify rows with no missing or nonfinite model values ----------
.sfa_complete <- function(frame) {
    Reduce(
        `&`,
        lapply(frame, function(x) {
            bad <- is.na(x)
            if (is.numeric(x)) {
                bad <- bad | !is.finite(x)
            }
            if (is.matrix(bad)) {
                rowSums(bad) == 0L
            } else {
                !bad
            }
        }),
        init = rep(TRUE, nrow(frame))
    )
}

# Identify model variables that belong to the original data columns ----------
.sfa_required <- function(tt, rawnames) {
    intersect(all.vars(tt), rawnames)
}

# Convert a model expression to a character key for matching terms ----------
.sfa_terms_key <- function(x) {
    paste(deparse(x, width.cutoff = 500L), collapse = "")
}

# Constructing prediction terms (fitted + basis settings) ----------
.sfa_prediction_terms <- function(form, trained) {
    tt <- terms(form)
    vars <- as.list(attr(tt, "variables"))[-1L]
    old <- as.list(attr(trained, "variables"))[-1L]
    pv <- as.list(attr(trained, "predvars"))[-1L]
    at <- match(
        vapply(vars, .sfa_terms_key, ""),
        vapply(old, .sfa_terms_key, "")
    )
    if (length(pv) && !anyNA(at)) {
        attr(tt, "predvars") <- as.call(c(list(as.name("list")), pv[at]))
    }
    tt
}

# Store design columns, factor levels and contrasts ----------
.sfa_model_info <- function(formula, frame, matrices, rawnames) {
    trained <- attr(frame, "terms")
    rhs <- seq_along(matrices)
    names(rhs) <- names(matrices)
    list(
        terms = trained,
        xlevels = stats::.getXlevels(trained, frame),
        rhs = rhs,
        columns = lapply(matrices, colnames),
        contrasts = lapply(matrices, attr, "contrasts"),
        required = .sfa_required(trained, rawnames),
        rawnames = rawnames
    )
}

# Post-estimation designs using the fitted model specification ----------
.sfa_post_matrices <- function(object, newData = NULL, unconditional = FALSE) {
    spec <- .sfacross_family(object$udist, isTRUE(object$scaling))
    info <- object$modelInfo
    data <- if (is.null(newData)) {
        object$modelData %||% object$dataTable
    } else {
        newData
    }
    if (!is.data.frame(data) || !nrow(data)) {
        stop("'newData' must be a nonempty data frame.", call. = FALSE)
    }
    if (is.null(info)) {
        old <- model.frame(
            object$formula,
            data = object$dataTable,
            na.action = stats::na.pass
        )
        names0 <- if (spec$location) {
            c("Xvar", "muHvar", "uHvar", "vHvar")
        } else {
            c("Xvar", "uHvar", "vHvar")
        }
        mats <- setNames(
            lapply(seq_along(names0), function(j) {
                model.matrix(object$formula, old, rhs = j)
            }),
            names0
        )
        info <- .sfa_model_info(
            object$formula,
            old,
            mats,
            names(object$dataTable)
        )
    }
    wanted <- if (unconditional) {
        c(if (spec$location) "muHvar", "uHvar")
    } else {
        names(info$rhs)
    }
    rhs <- unname(info$rhs[wanted])
    form <- formula(
        object$formula,
        lhs = if (unconditional) {
            0
        } else {
            1
        },
        rhs = rhs,
        collapse = TRUE
    )
    tt <- .sfa_prediction_terms(form, info$terms)
    missing_vars <- setdiff(.sfa_required(tt, info$rawnames), names(data))
    if (length(missing_vars)) {
        stop(
            "Missing variables in 'newData': ",
            paste(missing_vars, collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    mf <- model.frame(
        tt,
        data = data,
        na.action = stats::na.pass,
        xlev = info$xlevels[intersect(
            names(info$xlevels),
            vapply(as.list(attr(tt, "variables"))[-1L], .sfa_terms_key, "")
        )]
    )
    if (!all(.sfa_complete(mf))) {
        stop(
            "Post-estimation data contain missing or nonfinite model values.",
            call. = FALSE
        )
    }
    mats <- setNames(
        lapply(wanted, function(nm) {
            M <- model.matrix(
                object$formula,
                mf,
                rhs = info$rhs[[nm]],
                contrasts.arg = info$contrasts[[nm]]
            )
            if (!identical(colnames(M), info$columns[[nm]])) {
                stop(
                    "New-data columns do not match the fitted '",
                    nm,
                    "' design.",
                    call. = FALSE
                )
            }
            M
        }),
        wanted
    )
    if (!unconditional) {
        mats$Yvar <- as.numeric(model.response(mf, "numeric"))
    }
    object$dataTable <- data
    object$Nobs <- nrow(data)
    object$.sfacross_cache <- mats
    object
}

# Integration method and its applicable numerical controls ----------
.sfa_integration <- function(
    spec,
    intRule,
    intControl,
    Nodes,
    simType,
    Nsim,
    seed,
    prime,
    burn,
    leap,
    antithetics,
    gradtol = 1e-6,
    deAdaptive = TRUE
) {
    .sfa_logical(deAdaptive, "deAdaptive")
    if (
        !is.list(intControl) ||
            length(intControl) &&
                (is.null(names(intControl)) ||
                    any(!nzchar(names(intControl))) ||
                    anyDuplicated(names(intControl)))
    ) {
        stop("'intControl' must be a uniquely named list.", call. = FALSE)
    }
    if (!spec$numeric) {
        if (
            !is.character(intRule) ||
                length(intRule) != 1L ||
                !intRule %in% c("auto", "analytic")
        ) {
            stop(
                "This distribution uses an analytic likelihood.",
                call. = FALSE
            )
        }
        if (length(intControl)) {
            stop(
                "'intControl' is only used by numerical likelihoods.",
                call. = FALSE
            )
        }
        return(list(rule = "analytic", control = list()))
    }
    intRule <- .sfa_choice(
        intRule,
        c("auto", .integration_rules[[spec$name]]$available),
        "intRule"
    )
    rule <- .resolve_int_rule(spec$name, intRule)
    allowed <- switch(
        rule,
        pcf = character(),
        gl = c("nGL", "order"),
        gh = c("nGH", "gH", "order"),
        gj = c("nGJ", "order"),
        de = c("de", "grid", "adaptive", "nodes", "final", "gradtol"),
        sl = c("nSim", "simType", "seed", "prime", "burn", "leap")
    )
    unknown <- setdiff(names(intControl), allowed)
    if (length(unknown)) {
        stop(
            "Unknown or inapplicable 'intControl' fields for ",
            rule,
            ": ",
            paste(unknown, collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    for (nm in intersect(c("nGL", "nGH", "nGJ"), allowed)) {
        if (is.null(intControl[[nm]])) {
            intControl[[nm]] <- Nodes
        }
    }
    for (nm in intersect(c("nGL", "nGH", "nGJ"), names(intControl))) {
        intControl[[nm]] <- .sfa_number(
            intControl[[nm]],
            paste0("intControl$", nm),
            2,
            integer = TRUE
        )
    }
    if (rule %in% c("gl", "gh", "gj")) {
        initial <- intControl[[switch(
            rule,
            gl = "nGL",
            gh = "nGH",
            gj = "nGJ"
        )]]
        intControl$order <- .sfa_order_control(
            intControl$order,
            initial,
            gradtol
        )
        if (!is.null(intControl$order) && !is.null(intControl$gH)) {
            stop(
                "Automatic order selection cannot be combined with supplied 'gH' nodes.",
                call. = FALSE
            )
        }
    }
    if (rule == "gh" && !is.null(intControl$gH)) {
        gH <- intControl$gH
        normal <- .sfa_normalise_gh(gH)
        # Both GH backends receive one explicit physicists' convention.
        intControl$gH <- list(
            x = normal$z / sqrt(2),
            logw = normal$logw + .5 * log(pi),
            w = exp(normal$logw + .5 * log(pi)),
            variant = "physicists"
        )
    }
    if (rule == "sl") {
        ctl <- modifyList(
            list(
                nSim = Nsim,
                simType = simType,
                seed = seed,
                prime = prime,
                burn = burn,
                leap = leap
            ),
            intControl
        )
        intControl <- .normalize_sl_control(ctl, antithetics = antithetics)
    }
    if (rule == "de") {
        supplied <- !is.null(intControl$de)
        if (!deAdaptive) {
            if (supplied || length(intControl$grid)) {
                stop("Fixed DE grids use Nodes alone, not supplied rules or grid controls.",
                     call. = FALSE)
            }
            domain <- if (.shape_specs[[spec$name]]$de_data == "t01")
                "unit" else "positive"
            intControl$grid <- NULL
            intControl$de <- .sfa_de_fixed(domain, Nodes,
                                            .sfa_de_logmax(spec$name))
        }
        intControl$adaptive <- deAdaptive && !supplied
        intControl$nodes <- if (!deAdaptive) Nodes else NULL
        intControl$final <- TRUE
        intControl$gradtol <- gradtol
    }
    if (rule == "de" && !is.null(intControl$grid)) {
        grid <- intControl$grid
        allowed_grid <- setdiff(
            names(formals(select_de_grid_robust)),
            c("parm0", "loglik_fun", "nodes_fun", "...")
        )
        if (
            !is.list(grid) ||
                length(grid) &&
                    (is.null(names(grid)) ||
                        any(!nzchar(names(grid))) ||
                        anyDuplicated(names(grid)) ||
                        any(!names(grid) %in% allowed_grid))
        ) {
            stop("Invalid or unknown DE grid controls.", call. = FALSE)
        }
        if (!is.null(intControl$de)) {
            stop(
                "Supply either a DE rule or grid-selection controls.",
                call. = FALSE
            )
        }
    }
    if (rule == "de" && is.null(intControl$de)) {
        if (is.null(intControl$grid)) {
            intControl$grid <- list()
        }
        if (is.null(intControl$grid$verbose)) {
            intControl$grid$verbose <- FALSE
        }
    }
    list(rule = rule, control = intControl)
}

# Internal defaults for quadrature selection and evaluation ----------
.sfa_int_defaults <- list(
    quadAdaptive = FALSE,
    quadMax = NULL,
    quadFactor = 2,
    quadConsecutive = 2L,
    quadLogLikAbs = 1e-07,
    quadLogLikRel = 1e-08,
    quadScoreTol = NULL,
    quadCheckScore = TRUE,
    quadFinal = TRUE,
    quadMaxRefits = 2L,
    quadWarn = TRUE,
    deH0 = 0.25,
    deMaxLevel = 6L,
    deSmax0 = 5,
    deSmaxStep = 1,
    deSmaxMax = 9,
    deTolH = 1e-07,
    deTolSmax = 1e-08,
    deVerbose = FALSE
)

# Collect existing integration arguments ----------
.sfa_int_options <- function(envir, K = 1L, .defaults = .sfa_int_defaults) {
    .defaults$deAdaptive <- get0("deAdaptive", envir, inherits = FALSE,
                                ifnotfound = TRUE)
    keys <- c(
        "Nodes",
        "simType",
        "Nsim",
        "seed",
        "prime",
        "burn",
        "leap",
        "antithetics",
        names(.defaults)
    )
    basic <- c(
        "Nodes",
        "simType",
        "Nsim",
        "seed",
        "prime",
        "burn",
        "leap",
        "antithetics"
    )
    values <- c(mget(basic, envir = envir, inherits = FALSE), .defaults)
    values <- stats::setNames(
        lapply(keys, function(nm) {
            x <- values[[nm]]
            if (is.null(x) && nm %in% c("quadMax", "quadScoreTol")) {
                return(rep(list(NULL), K))
            }
            if (is.list(x) || !length(x) %in% c(1L, K) || !is.null(dim(x))) {
                stop(
                    "'",
                    nm,
                    "' must be a scalar or one value per class.",
                    call. = FALSE
                )
            }
            as.list(rep(x, length.out = K))
        }),
        keys
    )
    lapply(seq_len(K), function(k) {
        s <- lapply(values, `[[`, k)
        for (nm in c(
            "quadAdaptive",
            "quadCheckScore",
            "quadFinal",
            "quadWarn",
            "deVerbose",
            "deAdaptive",
            "antithetics"
        )) {
            .sfa_logical(s[[nm]], nm)
        }
        for (nm in c(
            "Nodes",
            "Nsim",
            "seed",
            "prime",
            "burn",
            "leap",
            "quadConsecutive",
            "quadMaxRefits",
            "deMaxLevel"
        )) {
            lo <- switch(
                nm,
                Nodes = 2,
                Nsim = 1,
                quadConsecutive = 1,
                deMaxLevel = 1,
                0
            )
            s[[nm]] <- .sfa_number(s[[nm]], nm, lo, integer = TRUE)
        }
        if (!is.null(s$quadMax)) {
            s$quadMax <- .sfa_number(
                s$quadMax,
                "quadMax",
                s$Nodes,
                integer = TRUE
            )
        }
        if (!is.null(s$quadScoreTol)) {
            .sfa_number(s$quadScoreTol, "quadScoreTol", 0)
        }
        for (nm in c("quadLogLikAbs", "quadLogLikRel")) {
            .sfa_number(s[[nm]], nm, 0)
        }
        if (s$quadLogLikAbs == 0 && s$quadLogLikRel == 0) {
            stop(
                "At least one Gaussian likelihood tolerance must be positive.",
                call. = FALSE
            )
        }
        .sfa_number(s$quadFactor, "quadFactor", 1, strict = TRUE)
        for (nm in c(
            "deH0",
            "deSmax0",
            "deSmaxStep",
            "deSmaxMax",
            "deTolH",
            "deTolSmax"
        )) {
            .sfa_number(s[[nm]], nm, 0, strict = TRUE)
        }
        if (s$deSmaxMax < s$deSmax0) {
            stop("deSmaxMax must be at least deSmax0.", call. = FALSE)
        }
        s$simType <- .sfa_choice(
            s$simType,
            c(
                "random",
                "uniform",
                "antithetic",
                "mlhs",
                "halton",
                "ghalton",
                "sobol",
                "sobol_shift"
            ),
            "simType"
        )
        s
    })
}

# Build internal controls from the existing integration ----------
.sfa_int_build <- function(spec, intRule, s, gradtol = 1e-06) {
    rule <- if (spec$numeric) {
        .resolve_int_rule(
            spec$name,
            .sfa_choice(
                intRule,
                c("auto", .integration_rules[[spec$name]]$available),
                "intRule"
            )
        )
    } else {
        "analytic"
    }
    intControl <- list()
    if (rule %in% c("gl", "gh", "gj")) {
        intControl[[.sfa_order_key(rule)]] <- s$Nodes
        order <- list(
            max = s$quadMax %||% max(512L, 4 * s$Nodes),
            factor = s$quadFactor,
            consecutive = s$quadConsecutive,
            loglik_abs = s$quadLogLikAbs,
            loglik_rel = s$quadLogLikRel,
            score_tol = s$quadScoreTol %||% (gradtol / 10),
            check_score = s$quadCheckScore,
            final = s$quadFinal,
            max_refits = s$quadMaxRefits,
            warn = s$quadWarn
        )
        if (s$quadAdaptive) {
            intControl$order <- order
        }
    }
    if (rule == "de" && isTRUE(s$deAdaptive %||% TRUE)) {
        intControl$grid <- list(
            h0 = s$deH0,
            max_level = s$deMaxLevel,
            smax0 = s$deSmax0,
            smax_step = s$deSmaxStep,
            smax_max = s$deSmaxMax,
            tol_h = s$deTolH,
            tol_smax = s$deTolSmax,
            verbose = s$deVerbose
        )
    }
    .sfa_integration(
        spec,
        intRule,
        intControl,
        s$Nodes,
        s$simType,
        s$Nsim,
        s$seed,
        s$prime,
        s$burn,
        s$leap,
        s$antithetics,
        gradtol,
        deAdaptive = s$deAdaptive %||% TRUE
    )
}

# Construct coefficient names in the fitted parameter order ----------
.sfa_parameter_names <- function(mats, spec, scaling) {
    labels <- if (scaling) {
        c(
            colnames(mats$Xvar),
            paste0("Zscale_", colnames(mats$uHvar)[-1L]),
            "tau",
            "cu",
            paste0("Zv_", colnames(mats$vHvar))
        )
    } else {
        c(
            colnames(mats$Xvar),
            if (spec$location) paste0("Zmu_", colnames(mats$muHvar)),
            if (ncol(mats$uHvar)) paste0("Zu_", colnames(mats$uHvar)),
            paste0("Zv_", colnames(mats$vHvar)),
            spec$shape
        )
    }
    make.unique(labels)
}

# Validate starting values + align named inputs to parameter order ----------
.sfa_align_start <- function(value, labels, name = "start") {
    if (
        !is.numeric(value) ||
            length(value) != length(labels) ||
            any(!is.finite(value))
    ) {
        stop(
            "'",
            name,
            "' must be a finite numeric vector with one value per coefficient.",
            call. = FALSE
        )
    }
    supplied <- names(value)
    if (!is.null(supplied)) {
        if (
            anyNA(supplied) ||
                any(!nzchar(supplied)) ||
                anyDuplicated(supplied) ||
                !setequal(supplied, labels)
        ) {
            stop(
                "Named '",
                name,
                "' values must match the unique fitted coefficient names.",
                call. = FALSE
            )
        }
        value <- value[labels]
    }
    stats::setNames(as.numeric(value), labels)
}

# Construct the likelihood and AD backend ----------
.sfa_backend_fixed <- function(
    spec,
    start,
    args,
    integration,
    log_P_bounds,
    log_mu_bounds
) {
    start <- .sfa_bare_para(start)
    if (spec$numeric) {
        bounds <- switch(
            spec$name,
            gamma = log_P_bounds,
            nakagami = log_mu_bounds,
            weibull = log(c(0.05, 50)),
            c(-20, 20)
        )
        return(do.call(
            .make_shape_backend,
            c(
                list(
                    dist = spec$name,
                    intRule = integration$rule,
                    intControl = integration$control,
                    startVal = start,
                    shape_bounds = bounds
                ),
                args
            )
        ))
    }
    dat <- c(list(model = spec$model), args)
    ad <- sfaMakeAD(dat, start, dll = "sfaTMB")
    obs_args <- args
    obs_args$parm <- NULL
    fn <- get(spec$like, mode = "function")
    obs_args <- obs_args[intersect(names(obs_args), names(formals(fn)))]
    # Return observation log-likelihood contributions and their parameter scores
    obs <- function(parm) {
        do.call(fn, c(list(parm = parm, gradient = TRUE), obs_args))
    }
    list(
        ad = ad,
        obs_fun = obs,
        obs_name = spec$like,
        obs_args = obs_args,
        intRule = "analytic",
        intInfo = list(rule = "analytic")
    )
}

# Validate the optimizer sequence and fill in shared scaling settings ----------
.sfa_stage_sequence <- function(
    method,
    itermax,
    sequence,
    parscale,
    parscale_method,
    nParm
) {
    choices <- c(
        "bfgs",
        "bhhh",
        "nr",
        "nm",
        "ucminf",
        "mla",
        "trust",
        "cmaes",
        "nlminb",
        "tnewton",
        "subplex",
        "cg_descent",
        "arc",
        "solnp",
        "ipopt"
    )
    scalings <- c(
        "none",
        "start_abs",
        "start_abs_raw",
        "grad_abs",
        "inv_gradient",
        "hessian_diag",
        "hybrid",
        "hybrid_hessian",
        "hybrid_full"
    )
    checkscale <- function(x) {
        if (
            !is.null(x) &&
                (!is.numeric(x) ||
                    !length(x) %in% c(1L, nParm) ||
                    any(!is.finite(x)) ||
                    any(x <= 0))
        ) {
            stop(
                "'parscale' must be positive and have length 1 or nParm.",
                call. = FALSE
            )
        }
        x
    }
    parscale <- checkscale(parscale)
    parscale_method <- if (is.null(parscale_method)) {
        "none"
    } else {
        .sfa_choice(parscale_method, scalings, "parscale_method")
    }
    if (is.null(sequence)) {
        sequence <- list(list(method = method, iterlim = itermax))
    }
    if (!is.list(sequence) || !length(sequence)) {
        stop("'optimSequence' must be a nonempty list.", call. = FALSE)
    }
    packages <- c(
        mla = "marqLevAlg",
        arc = "arcopt",
        solnp = "Rsolnp",
        ipopt = "ipoptr"
    )
    for (i in seq_along(sequence)) {
        stage <- sequence[[i]]
        if (
            !is.list(stage) ||
                !all(c("method", "iterlim") %in% names(stage)) ||
                anyDuplicated(names(stage))
        ) {
            stop(
                "Each optimization stage needs method and iterlim.",
                call. = FALSE
            )
        }
        unknown <- setdiff(
            names(stage),
            c("method", "iterlim", "parscale", "parscale_method", "control")
        )
        if (length(unknown)) {
            stop(
                "Unknown optimization-stage field(s): ",
                paste(unknown, collapse = ", "),
                ".",
                call. = FALSE
            )
        }
        stage$method <- .sfa_choice(stage$method, choices, "optimizer method")
        stage$iterlim <- .sfa_number(
            stage$iterlim,
            "iterlim",
            1,
            integer = TRUE
        )
        if (!"parscale" %in% names(stage)) {
            stage["parscale"] <- list(parscale)
        }
        stage$parscale <- checkscale(stage[["parscale", exact = TRUE]])
        stage$parscale_method <- if (!"parscale_method" %in% names(stage)) {
            parscale_method
        } else if (is.null(stage$parscale_method)) {
            "none"
        } else {
            .sfa_choice(stage$parscale_method, scalings, "parscale_method")
        }
        if (
            !is.null(stage$control) &&
                (!is.list(stage$control) ||
                    length(stage$control) &&
                        is.null(names(stage$control)))
        ) {
            stop("Stage 'control' must be a named list.", call. = FALSE)
        }
        if (
            stage$method %in%
                names(packages) &&
                !requireNamespace(packages[[stage$method]], quietly = TRUE)
        ) {
            stop(
                "Optimizer '",
                stage$method,
                "' requires package '",
                packages[[stage$method]],
                "'.",
                call. = FALSE
            )
        }
        sequence[[i]] <- stage
    }
    sequence
}

# Capture starting-value conditions ----------
.sfa_initial_capture <- function(expr) {
    notes <- character()
    error <- NULL
    value <- tryCatch(
        withCallingHandlers(force(expr), warning = function(w) {
            note <- sub(
                " See the 'mom' attribute for initialization details.",
                "",
                conditionMessage(w),
                fixed = TRUE
            )
            notes <<- unique(c(notes, note))
            invokeRestart("muffleWarning")
        }),
        error = function(e) {
            error <<- conditionMessage(e)
            NULL
        }
    )
    moments <- attr(value, "mom", exact = TRUE)
    exact <- moments[["exact"]]
    if (
        !length(notes) && (identical(exact, FALSE) || identical(exact, "FALSE"))
    ) {
        reason <- moments[["reason"]]
        if (!length(reason) || is.na(reason)) {
            reason <- "moment equations were adjusted"
        }
        notes <- paste0(
            moments[["family"]] %||% "Moment initializer",
            ": adjusted or fallback starting values were used (",
            reason,
            ")."
        )
    }
    list(value = value, notes = notes, moments = moments, error = error)
}

# Print stored initialization notes only with detailed fitting output ----------
.sfa_initial_report <- function(notes, printInfo, context = "Initialization") {
    if (isTRUE(printInfo)) {
        for (note in unique(notes)) {
            message(context, ": ", note)
        }
    }
    invisible(notes)
}

# Record opposite-sign OLS skewness ----------
.sfa_initial_skew_note <- function(residuals, S) {
    r <- residuals[is.finite(residuals)]
    if (!length(r)) {
        return(character())
    }
    r <- r - mean(r)
    m2 <- mean(r^2)
    if (is.finite(m2) && m2 > 0 && S * mean(r^3) > 0) {
        "OLS residual skewness has the opposite sign to the usual frontier diagnostic; check specification and initialization."
    } else {
        character()
    }
}

# Announce a fitting stage without enabling iteration-level traces ----------
.sfa_stage_message <- function(stage, total, method, context = NULL) {
    names <- c(
        nm = "Nelder-Mead",
        bfgs = "BFGS",
        nr = "Newton-Raphson",
        bhhh = "BHHH",
        cg = "Conjugate gradient",
        nlminb = "nlminb"
    )
    label <- unname(names[method])
    if (is.na(label)) {
        label <- toupper(method)
    }
    title <- paste0(
        if (length(context) && nzchar(context)) paste0(context, " | ") else "",
        "Stage ",
        stage,
        "/",
        total,
        ": ",
        label
    )
    message(title)
    invisible(title)
}

# Announce the optimizer's stopping message ----------
.sfa_stage_status <- function(result, continuing = FALSE) {
    success <- result[["backend_success", exact = TRUE]] %||%
        result[["success", exact = TRUE]]
    text <- result[["backend_message", exact = TRUE]] %||%
        result[["message", exact = TRUE]] %||%
        ""
    text <- trimws(gsub("[\r\n]+", " ", paste(text, collapse = " ")))
    if (!nzchar(text)) {
        text <- if (isTRUE(success)) {
            "optimizer reported convergence"
        } else {
            "optimizer did not report convergence"
        }
    }
    code <- result[["convergence", exact = TRUE]] %||%
        result[["code", exact = TRUE]] %||%
        result[["istop", exact = TRUE]]
    if (length(code) && !is.na(code[1L])) {
        text <- paste0(text, " [code ", code[1L], "]")
    }
    if (isTRUE(continuing) && !isTRUE(success)) {
        text <- paste0(text, "; continuing to the next stage.")
    }
    message("Status: ", text)
    invisible(text)
}

# Run the optimizer sequence ----------
# Normalize every optimizer result to the log-likelihood scale and reevaluate
# final derivatives.
# Cache only the last observation-level evaluation.
.sfa_run_stages <- function(backend, start, sequence, opt) {
    start <- .sfa_bare_para(start)
    ad <- backend$ad
    last_par <- NULL
    last_obs <- NULL
    obs <- function(p) {
        key <- as.numeric(p)
        if (!identical(key, last_par)) {
            last_obs <<- backend$obs_fun(p)
            last_par <<- key
        }
        last_obs
    }
    fn <- function(p) as.numeric(ad$value_tot(p))
    gr <- function(p) as.numeric(ad$grad_tot(p))
    he <- function(p) as.matrix(ad$hess(p))
    if (!is.finite(fn(start))) {
        stop("The starting log likelihood is not finite.", call. = FALSE)
    }
    p <- start
    stages <- vector("list", length(sequence))
    fit <- NULL
    for (i in seq_along(sequence)) {
        st <- sequence[[i]]
        m <- st$method
        it <- st$iterlim
        common <- list(
            parscale = st[["parscale", exact = TRUE]],
            parscale_method = st$parscale_method,
            warn_nonconvergence = FALSE
        )
        settings <- switch(
            m,
            bfgs = ,
            nr = ,
            nm = list(
                method = m,
                iterlim = it,
                reltol = opt$tol,
                tol = opt$tol,
                qac = opt$qac,
                nm_beta = opt$nm_beta,
                print_level = if (opt$printInfo) 2 else 0
            ),
            bhhh = list(
                iterlim = it,
                reltol = opt$tol,
                tol = opt$tol,
                qac = opt$qac,
                print_level = if (opt$printInfo) 2 else 0
            ),
            ucminf = list(
                iterlim = it,
                stepmax = opt$stepmax,
                xtol = opt$tol,
                grtol = opt$gradtol,
                invhessian = opt$ucminf_invH,
                print_level = as.integer(opt$printInfo)
            ),
            nlminb = list(
                iter.max = it,
                eval.max = it,
                rel.tol = opt$tol,
                x.tol = opt$tol,
                trace = as.integer(opt$printInfo)
            ),
            mla = list(
                maxiter = it,
                epsa = opt$tol,
                epsb = opt$tol,
                epsd = opt$gradtol,
                print.info = opt$printInfo
            ),
            trust = list(
                iterlim = it,
                rinit = 1,
                rmax = 5,
                fterm = opt$tol,
                mterm = opt$tol,
                gtol = opt$gradtol,
                print_iter = opt$printInfo
            ),
            tnewton = list(
                iterlim = it,
                cg_maxit = it,
                rinit = 1,
                rmax = 5,
                ftol = opt$tol,
                mtol = opt$tol,
                gtol = opt$gradtol,
                cg_tol = opt$tol,
                return_hessian = TRUE,
                print_iter = as.integer(opt$printInfo)
            ),
            subplex = list(
                iterlim = it,
                reltol = opt$tol,
                print_level = as.integer(opt$printInfo)
            ),
            cmaes = list(
                itermax = it,
                sigma = opt$cmaes_sigma,
                lambda = opt$cmaes_lambda,
                tolfun = opt$tol,
                xtol = opt$tol,
                sigma_stop = opt$gradtol,
                seed = opt$seed,
                print_iter = opt$printInfo
            ),
            cg_descent = list(
                maxit = it,
                gtol = opt$gradtol,
                feps = opt$tol,
                print_level = as.integer(opt$printInfo)
            ),
            arc = list(
                maxit = it,
                gtol_abs = opt$gradtol,
                ftol_abs = opt$tol,
                xtols_abs = opt$tol,
                verbose = opt$printInfo
            ),
            solnp = list(
                max_iter = it,
                trace = if (opt$printInfo) 2 else 0,
                tol = opt$tol
            ),
            ipopt = list(
                max_iter = it,
                tol = opt$tol,
                ipopt_linsolver = opt$ipopt_linsolver,
                print_level = if (opt$printInfo) 5 else 0
            )
        )
        control <- modifyList(c(common, settings), st$control %||% list())
        if (!"parscale" %in% names(control)) {
            control["parscale"] <- list(NULL)
        }
        # Adapters report backend status;
        # issue one warning after final checks.
        control$warn_nonconvergence <- FALSE
        if (
            (!is.null(control$lower) || !is.null(control$upper)) &&
                !m %in% c("nlminb", "solnp", "ipopt")
        ) {
            stop(
                "Box bounds are supported only by nlminb, solnp, and ipopt stages.",
                call. = FALSE
            )
        }
        routine <- switch(
            m,
            bfgs = ,
            nr = ,
            nm = "fo_maxlik",
            bhhh = "fo_maxbhhh",
            ucminf = "fo_ucminf",
            nlminb = "fo_nlminb",
            mla = "fo_mla",
            trust = "trust_cpp",
            tnewton = "newton_cg_cpp",
            subplex = "subplex_cpp",
            cmaes = "cmaes_cpp",
            cg_descent = "cg_descent_cpp",
            arc = "fo_arc",
            solnp = "fo_solnp",
            ipopt = "fo_ipopt"
        )
        f <- get(routine, mode = "function")
        a <- list(
            start = p,
            fn = if (m == "bhhh") obs else fn,
            gr = if (m == "bhhh") {
                function(p) attr(obs(p), "gradient", exact = TRUE)
            } else {
                gr
            },
            hess = he,
            maximize = TRUE,
            control = control
        )
        a <- a[intersect(names(a), names(formals(f)))]
        .sfa_stage_message(i, length(sequence), m, opt$message_context)
        fit <- tryCatch(do.call(f, a), error = function(e) {
            message("Status: stage failed: ", conditionMessage(e))
            stop(e)
        })
        p1 <- fit$par %||%
            fit$estimate %||%
            fit$b %||%
            fit$solution %||%
            fit$pars
        if (
            !is.numeric(p1) ||
                length(p1) != length(start) ||
                any(!is.finite(p1))
        ) {
            stop(
                "Optimizer returned invalid parameter estimates.",
                call. = FALSE
            )
        }
        p <- setNames(as.numeric(p1), names(start))
        if (!is.finite(fn(p))) {
            stop(
                "Optimizer returned a nonfinite log likelihood.",
                call. = FALSE
            )
        }
        final_gradient <- tryCatch(gr(p), error = function(e) {
            rep(NA_real_, length(p))
        })
        final_hessian <- tryCatch(he(p), error = function(e) {
            matrix(NA_real_, length(p), length(p))
        })
        fit <- fo_check_convergence_r(
            fit,
            p,
            fn(p),
            final_gradient,
            final_hessian,
            gradtol = opt$gradtol,
            maximize = TRUE,
            lower = control$lower,
            upper = control$upper,
            kkt2tol = opt$kkt2tol %||% sqrt(.Machine$double.eps)
        )
        .sfa_stage_status(fit, continuing = i < length(sequence))
        stages[[i]] <- list(
            stage = i,
            method = m,
            iterlim = it,
            convergence = fit$convergence %||%
                fit$code %||%
                NA_integer_,
            success = fit$success,
            backend_success = fit$backend_success,
            message = fit$message %||% "",
            value = fn(p),
            gradient_max = fit$convergenceDiagnostics$gradient_max,
            projected_gradient_max = fit$convergenceDiagnostics$projected_gradient_max,
            convergenceDiagnostics = fit$convergenceDiagnostics,
            parscale_method = st$parscale_method
        )
    }
    ll <- obs(p)
    scores <- attr(ll, "gradient", exact = TRUE)
    if (
        !is.matrix(scores) ||
            nrow(scores) != length(ll) ||
            ncol(scores) != length(p)
    ) {
        stop(
            "The likelihood calculation did not return observation scores.",
            call. = FALSE
        )
    }
    value_gap <- abs(sum(ll) - fn(p)) / max(1, abs(fn(p)))
    if (!is.finite(value_gap) || value_gap > 1e-07) {
        stop(
            paste0(
                "R and TMB likelihoods disagree at the fitted parameters. ",
                "Check numerical accuracy and rebuild the package if its compiled code is out of date."
            ),
            call. = FALSE
        )
    }
    gradient <- setNames(as.numeric(final_gradient), names(p))
    H <- final_hessian
    if (!is.matrix(H) || !identical(dim(H), c(length(p), length(p)))) {
        H <- matrix(NA_real_, length(p), length(p))
    }
    dimnames(H) <- list(names(p), names(p))
    colnames(scores) <- names(p)
    fit$par <- p
    fit$gradient <- gradient
    fit$hessian <- H
    fit$logL_OBS <- as.numeric(ll)
    fit$gradL_OBS <- scores
    fit$value <- fn(p)
    fo_warn_if_not_converged_r(
        fit,
        utils::tail(sequence, 1L)[[1L]]$method,
        warn_nonconvergence = opt$warn_nonconvergence
    )
    list(
        startVal = start,
        startLoglik = fn(start),
        mlParam = p,
        mleObj = fit,
        gradient = gradient,
        hessian = H,
        loglik = fn(p),
        optim_stages = stages
    )
}

# Validate a confidence level strictly between zero and one ----------
.sfa_level <- function(level) {
    .sfa_number(level, "level", 0, 1, strict = TRUE)
    if (level >= 1) {
        stop("'level' must be strictly between 0 and 1.", call. = FALSE)
    }
    level
}

# Align a post-estimation result with the corresponding data rows ----------
.sfa_post_result <- function(value, data) {
    if (!is.data.frame(value)) {
        value <- as.data.frame(value, check.names = FALSE)
    }
    if (nrow(value) != nrow(data)) {
        stop(
            "The post-estimation calculation returned the wrong number of rows.",
            call. = FALSE
        )
    }
    rownames(value) <- rownames(data)
    value
}

# Select the highest-likelihood successful run ----------
# Prefer checked converged starts.
# If none passes, retain the best finite run for diagnosis without declaring it
# converged.
.sfa_best_start <- function(values, success) {
    if (
        !is.numeric(values) ||
            length(values) != length(success) ||
            !length(values)
    ) {
        stop("Invalid multistart diagnostics.", call. = FALSE)
    }
    finite <- which(is.finite(values))
    if (!length(finite)) {
        stop("Every optimizer start failed.", call. = FALSE)
    }
    checked <- which(is.finite(values) & !is.na(success) & success)
    pool <- if (length(checked)) checked else finite
    pool[which.max(values[pool])]
}

# Extract the function name from a direct call ----------
.pe_head <- function(x) {
    if (!is.call(x)) {
        return("")
    }
    h <- x[[1L]]
    if (is.symbol(h)) {
        return(as.character(h))
    }
    if (is.call(h) && identical(h[[1L]], as.name("::"))) {
        return(as.character(h[[3L]]))
    }
    ""
}

# Collect a call and its nested calls recursively ----------
.pe_calls <- function(x) {
    if (!is.call(x)) {
        return(list())
    }
    c(list(x), unlist(lapply(as.list(x)[-1L], .pe_calls), recursive = FALSE))
}

# Restore fitted prediction terms ----------
# Saved predvars hold the training basis, including pre-subset scale constants.
# Relearning a basis from prediction data would differentiate a different model.
.pe_terms <- function(form, info, training) {
    tt <- stats::terms(form, data = training)
    old <- as.list(attr(info$terms, "variables"))[-1L]
    pv <- as.list(attr(info$terms, "predvars"))[-1L]
    vars <- as.list(attr(tt, "variables"))[-1L]
    at <- match(
        vapply(vars, .sfa_terms_key, ""),
        vapply(old, .sfa_terms_key, "")
    )
    if (length(vars) && (!length(pv) || anyNA(at))) {
        stop(
            paste0(
                "The fitted prediction terms are unavailable; ",
                "refit with the current interface."
            ),
            call. = FALSE
        )
    }
    attr(tt, "predvars") <- as.call(c(list(as.name("list")), pv[at]))
    tt
}

# Check for frozen transformation bases ----------
.pe_safe_calls <- function(tt, env) {
    pv <- as.list(attr(tt, "predvars"))[-1L]
    calls <- unlist(lapply(pv, .pe_calls), recursive = FALSE)
    safe <- TRUE
    base_names <- c(
        "I",
        "+",
        "-",
        "*",
        "/",
        "^",
        "(",
        "log",
        "log1p",
        "log2",
        "log10",
        "exp",
        "expm1",
        "sqrt",
        "sin",
        "cos",
        "tan",
        "sinh",
        "cosh",
        "tanh",
        "asin",
        "acos",
        "atan",
        "abs",
        "sign",
        "pmin",
        "pmax",
        "ifelse",
        "c",
        "cbind",
        "list",
        "as.numeric"
    )
    for (x in calls) {
        n <- .pe_head(x)
        args <- as.list(x)[-1L]
        fun <- tryCatch(
            if (is.symbol(x[[1L]])) {
                get(
                    as.character(x[[1L]]),
                    envir = env,
                    mode = "function",
                    inherits = TRUE
                )
            } else {
                eval(x[[1L]], envir = env)
            },
            error = function(e) NULL
        )
        known <- n %in% base_names && identical(fun, get(n, envir = baseenv()))
        if (identical(fun, base::scale)) {
            # Check whether a scale argument supplies fixed numeric constants or
            # disables scaling
            fixed <- function(v) {
                !is.null(v) && (is.numeric(v) || identical(v, FALSE))
            }
            if (!fixed(args$center) || !fixed(args$scale)) {
                stop(
                    paste0(
                        "The fitted scale() constants are missing; ",
                        "use a standalone scale() term or supply the fitted constants explicitly."
                    ),
                    call. = FALSE
                )
            }
            known <- TRUE
        }
        if (identical(fun, stats::poly)) {
            if (!isTRUE(args$raw) && is.null(args$coefs)) {
                stop(
                    paste0(
                        "The fitted poly() coefficients are missing; ",
                        "retain its 'coefs' or use a standalone poly() term."
                    ),
                    call. = FALSE
                )
            }
            known <- TRUE
        }
        if (
            identical(fun, get("ns", asNamespace("splines"))) ||
                identical(fun, get("bs", asNamespace("splines")))
        ) {
            if (!all(c("knots", "Boundary.knots") %in% names(args))) {
                stop(
                    paste0(
                        "The fitted spline basis is missing; ",
                        "retain the fitted 'knots' and 'Boundary.knots'."
                    ),
                    call. = FALSE
                )
            }
            known <- TRUE
        }
        if (!known) safe <- FALSE
    }
    list(row_local = safe, calls = calls)
}

# Create a design-matrix builder ----------
.pe_builder <- function(F, info, training, blocks) {
    if (is.null(info) || !is.data.frame(training)) {
        stop(
            "Original-variable effects require saved modelInfo and modelData.",
            call. = FALSE
        )
    }
    form <- stats::formula(
        F,
        lhs = 0,
        rhs = unname(info$rhs[blocks]),
        collapse = TRUE
    )
    tt <- .pe_terms(form, info, training)
    env <- environment(F)
    if (is.null(env)) {
        env <- parent.frame()
    }
    safety <- .pe_safe_calls(tt, env)
    vars <- vapply(as.list(attr(tt, "variables"))[-1L], .sfa_terms_key, "")
    # Rebuild model matrices with fitted columns, factor levels and
    # authoritative contrasts
    builder <- function(data) {
        missing <- setdiff(intersect(all.vars(tt), info$rawnames), names(data))
        if (length(missing)) {
            stop(
                "Missing prediction variables: ",
                paste(missing, collapse = ", "),
                call. = FALSE
            )
        }
        # Saved per-equation contrasts below are authoritative.
        # Remove incoming factor attributes before xlev restores levels,
        # avoiding dropped-contrast warnings.
        for (v in names(data)) {
            if (
                is.factor(data[[v]]) && !is.null(attr(data[[v]], "contrasts"))
            ) {
                attr(data[[v]], "contrasts") <- NULL
            }
        }
        mf <- stats::model.frame(
            tt,
            data = data,
            na.action = stats::na.pass,
            xlev = info$xlevels[intersect(names(info$xlevels), vars)]
        )
        ans <- stats::setNames(
            lapply(blocks, function(b) {
                M <- stats::model.matrix(
                    F,
                    mf,
                    rhs = info$rhs[[b]],
                    contrasts.arg = info$contrasts[[b]]
                )
                if (
                    nrow(M) != nrow(data) ||
                        !identical(colnames(M), info$columns[[b]])
                ) {
                    stop(
                        "Perturbation changed the fitted design columns in ",
                        b,
                        ".",
                        call. = FALSE
                    )
                }
                M
            }),
            blocks
        )
        ans
    }
    list(
        build = builder,
        variables = intersect(all.vars(tt), info$rawnames),
        variables_by_block = stats::setNames(
            lapply(blocks, function(b) {
                intersect(
                    all.vars(.pe_terms(
                        stats::formula(F, lhs = 0, rhs = info$rhs[[b]]),
                        info,
                        training
                    )),
                    info$rawnames
                )
            }),
            blocks
        ),
        row_local = safety$row_local,
        calls = safety$calls,
        terms = tt
    )
}

# Evaluate the modeled response using saved prediction terms ----------
.pe_response <- function(F, info, training, data) {
    tt <- .pe_terms(stats::formula(F, lhs = 1, rhs = 0), info, training)
    missing <- setdiff(intersect(all.vars(tt), info$rawnames), names(data))
    if (length(missing)) {
        stop(
            "Missing response variables: ",
            paste(missing, collapse = ", "),
            call. = FALSE
        )
    }
    mf <- stats::model.frame(tt, data = data, na.action = stats::na.pass)
    y <- as.numeric(stats::model.response(mf, "numeric"))
    if (length(y) != nrow(data) || any(!is.finite(y))) {
        stop(
            "The modeled response must be finite for every requested row.",
            call. = FALSE
        )
    }
    y
}

# Model equation blocks applicable to the fitted distribution ----------
.pe_blocks <- function(object) {
    spec <- .sfacross_family(object$udist, isTRUE(object$scaling))
    c(
        "Xvar",
        if (spec$location && !isTRUE(object$scaling)) "muHvar",
        "uHvar",
        "vHvar"
    )
}

# Prepare one component (e.g., design builders, selected equations) ----------
.pe_component <- function(object, data, type) {
    if (
        !is.numeric(object$mlParam) ||
            length(object$mlParam) != object$nParm ||
            any(!is.finite(object$mlParam))
    ) {
        stop("The fitted parameter vector is invalid.", call. = FALSE)
    }
    blocks <- .pe_blocks(object)
    builder <- .pe_builder(
        object$formula,
        object$modelInfo,
        object$modelData,
        blocks
    )
    M <- builder$build(data)
    if (any(!vapply(M, function(x) all(is.finite(x)), logical(1)))) {
        stop(
            "Prediction model matrices contain missing or nonfinite values.",
            call. = FALSE
        )
    }
    selected <- switch(
        type,
        total = blocks,
        frontier = "Xvar",
        conditional = setdiff(blocks, "Xvar")
    )
    jac_builder <- .pe_builder(
        object$formula,
        object$modelInfo,
        object$modelData,
        selected
    )
    response <- .pe_response(
        object$formula,
        object$modelInfo,
        object$modelData,
        data
    )
    object$dataTable <- object$modelData <- data
    object$Nobs <- nrow(data)
    object$.sfacross_cache <- c(M, list(Yvar = response))
    # Training data have already been captured in builder;
    # the response must use the saved prediction terms, not a newly fitted
    # basis.
    list(
        object = object,
        matrices = M,
        builder = builder,
        jac_builder = jac_builder,
        selected = selected
    )
}

# Assign unique design-column tags to preserve separate derivatives ----------
# Tag every block before calling backends that otherwise sum matching names.
# This preserves separate equation derivatives even when terms/contrasts differ.
.pe_tag <- function(component) {
    o <- component$object
    map <- list()
    for (b in names(component$matrices)) {
        M <- o$.sfacross_cache[[b]]
        j <- which(colnames(M) != "(Intercept)")
        tags <- paste0("sfarPE", match(b, names(component$matrices)), "j", j)
        colnames(M)[j] <- tags
        o$.sfacross_cache[[b]] <- M
        map[[b]] <- list(index = j, tags = tags)
    }
    list(object = o, map = map)
}

# Assemble conditional-mean derivatives ----------
.pe_column_gradients <- function(component) {
    tag <- .pe_tag(component)
    o <- tag$object
    spec <- .sfacross_family(o$udist, isTRUE(o$scaling))
    zero <- lapply(component$matrices, function(M) {
        matrix(0, nrow(M), ncol(M), dimnames = dimnames(M))
    })
    if (spec$name == "zero") {
        return(zero)
    }
    for (kind in c("frontier", "conditional")) {
        blocks <- if (kind == "frontier") {
            intersect(component$selected, "Xvar")
        } else {
            setdiff(component$selected, "Xvar")
        }
        if (
            !length(blocks) ||
                !any(vapply(
                    tag$map[blocks],
                    function(m) length(m$index) > 0,
                    logical(1)
                ))
        ) {
            next
        }
        value <- get(spec[[kind]], mode = "function")(o)
        prefix <- if (kind == "frontier") "Pu_" else "cEu_"
        for (b in blocks) {
            m <- tag$map[[b]]
            if (!length(m$index)) {
                next
            }
            keys <- paste0(prefix, m$tags)
            if (!all(keys %in% names(value))) {
                stop(
                    "The partial-effect backend omitted columns from ",
                    b,
                    ".",
                    call. = FALSE
                )
            }
            zero[[b]][, m$index] <- as.matrix(value[, keys, drop = FALSE])
        }
    }
    if (
        any(
            !vapply(
                zero[component$selected],
                function(x) all(is.finite(x)),
                logical(1)
            )
        )
    ) {
        stop(
            paste0(
                "Nonfinite AD conditional-mean derivatives; ",
                "inspect fitted parameters and numerical resolution."
            ),
            call. = FALSE
        )
    }
    zero
}

# Jacobians with step refinement and two-sided smoothness checks ----------
# Fourth-order centered formula Jacobian with a two-resolution check and
# second-order one-sided checks to detect cusps.
# Unknown transformations use rowwise perturbations: only observation i's x is
# varied for d M_i / d x_i.
.pe_jacobian <- function(builder, data, variable, base, step, tolerance) {
    x <- data[[variable]]
    n <- nrow(data)
    h <- step * pmax(1, abs(x))
    # Perturb a predictor and rebuild the designs for all rows or one selected
    # row
    evaluate <- function(mult, h, row = NULL) {
        d <- data
        if (is.null(row)) {
            d[[variable]] <- x + mult * h
        } else {
            d[[variable]][row] <- x[row] + mult * h
        }
        suppressWarnings(builder$build(d))
    }
    # Compute centered and one-sided formula derivatives and check numerical
    # agreement
    calculate <- function(values, h, base) {
        minus2 <- values[[1L]]
        minus <- values[[2L]]
        minus_half <- values[[3L]]
        plus_half <- values[[4L]]
        plus <- values[[5L]]
        plus2 <- values[[6L]]
        J <- coarse <- left <- right <- stats::setNames(
            vector("list", length(base)),
            names(base)
        )
        ok <- rep(TRUE, nrow(base[[1L]]))
        for (b in names(base)) {
            # Subtract the baseline before applying the stencil: unchanged
            # columns then have exact zero derivatives without large offsets.
            m2 <- minus2[[b]] - base[[b]]
            m1 <- minus[[b]] - base[[b]]
            mh <- minus_half[[b]] - base[[b]]
            ph <- plus_half[[b]] - base[[b]]
            p1 <- plus[[b]] - base[[b]]
            p2 <- plus2[[b]] - base[[b]]
            coarse[[b]] <- (m2 - 8 * m1 + 8 * p1 - p2) / (12 * h)
            J[[b]] <- (m1 - 8 * mh + 8 * ph - p1) / (6 * h)
            right[[b]] <- (4 * ph - p1) / h
            left[[b]] <- (-4 * mh + m1) / h
            scale <- tolerance * (1 + abs(J[[b]]))
            ok <- ok &
                rowSums(
                    !is.finite(J[[b]]) |
                        !is.finite(coarse[[b]]) |
                        !is.finite(left[[b]]) |
                        !is.finite(right[[b]]) |
                        abs(J[[b]] - coarse[[b]]) > scale |
                        abs(left[[b]] - right[[b]]) > scale
                ) ==
                    0L
        }
        list(J = J, ok = ok)
    }
    multipliers <- c(-2, -1, -.5, .5, 1, 2)
    if (builder$row_local) {
        for (attempt in 0:60) {
            if (any(x + h / 2 == x | x - h / 2 == x)) {
                break
            }
            values <- tryCatch(
                lapply(multipliers, evaluate, h = h),
                error = function(e) NULL
            )
            if (is.null(values)) {
                break
            } # General rowwise path isolates domain errors.
            z <- calculate(values, h, base)
            if (all(z$ok)) {
                return(list(J = z$J, step = h, method = "vectorized"))
            }
            h[!z$ok] <- h[!z$ok] / 2
            if (any(x + h / 2 == x | x - h / 2 == x)) break
        }
    }
    J <- lapply(base, function(M) M * 0)
    # Restart rowwise at the requested scale if the vectorized attempt failed.
    h <- step * pmax(1, abs(x))
    for (i in seq_len(n)) {
        base_i <- lapply(base, function(M) M[i, , drop = FALSE])
        accepted <- FALSE
        last_error <- "inconsistent two-sided or one-sided derivatives"
        for (attempt in 0:60) {
            if (x[i] + h[i] / 2 == x[i] || x[i] - h[i] / 2 == x[i]) {
                last_error <- "the perturbation is smaller than floating-point spacing"
                break
            }
            values <- tryCatch(
                lapply(multipliers, function(mult) {
                    lapply(evaluate(mult, h[i], i), function(M) {
                        M[i, , drop = FALSE]
                    })
                }),
                # Record a perturbation failure and return a marker for step
                # refinement
                error = function(e) {
                    last_error <<- conditionMessage(e)
                    NULL
                }
            )
            if (!is.null(values)) {
                z <- calculate(values, h[i], base_i)
                if (isTRUE(z$ok)) {
                    for (b in names(J)) {
                        J[[b]][i, ] <- z$J[[b]]
                    }
                    accepted <- TRUE
                    break
                }
            }
            h[i] <- h[i] / 2
            if (x[i] + h[i] / 2 == x[i] || x[i] - h[i] / 2 == x[i]) break
        }
        if (!accepted) {
            stop(
                "Cannot obtain a stable two-sided formula derivative for '",
                variable,
                "' at row ",
                rownames(data)[i],
                ": ",
                last_error,
                paste0(
                    ". ",
                    "Check domains, nonsmooth terms, or adjust step/tolerance."
                ),
                call. = FALSE
            )
        }
    }
    list(J = J, step = h, method = "rowwise")
}

# Model-column derivatives and sum across equations ----------
.pe_contract <- function(G, J) {
    Reduce(`+`, Map(function(g, j) rowSums(g * j), G, J))
}

# Log-density derivatives ----------
.pe_density_gradients <- function(object, k, component, score) {
    tag <- .pe_tag(component)
    zero <- lapply(component$matrices, function(M) {
        matrix(0, nrow(M), ncol(M), dimnames = dimnames(M))
    })
    for (kind in c("frontier", "conditional")) {
        blocks <- if (kind == "frontier") {
            intersect(component$selected, "Xvar")
        } else {
            setdiff(component$selected, "Xvar")
        }
        if (
            !length(blocks) ||
                !any(vapply(
                    tag$map[blocks],
                    function(m) length(m$index) > 0,
                    logical(1)
                ))
        ) {
            next
        }
        g <- .sfa_lcm_density_drivers(object, k, tag$object, score, kind)
        for (b in blocks) {
            m <- tag$map[[b]]
            if (!length(m$index)) {
                next
            }
            if (!all(m$tags %in% colnames(g))) {
                stop("Missing class-density derivative columns.", call. = FALSE)
            }
            zero[[b]][, m$index] <- g[, m$tags, drop = FALSE]
        }
    }
    if (
        any(
            !vapply(
                zero[component$selected],
                function(x) all(is.finite(x)),
                logical(1)
            )
        )
    ) {
        stop(
            paste0(
                "Nonfinite class-density derivatives; ",
                "inspect the mixture fit and numerical resolution."
            ),
            call. = FALSE
        )
    }
    zero
}

# Check that a predictor is a finite numeric vector ----------
.pe_numeric_variable <- function(x) {
    is.numeric(x) &&
        is.null(dim(x)) &&
        (!is.object(x) || inherits(x, "AsIs")) &&
        all(is.finite(x))
}

# Select or validate continuous predictors ----------
.pe_check_variables <- function(
    variables,
    data,
    components,
    gate,
    type,
    combine,
    total
) {
    all <- unique(c(
        unlist(
            lapply(components, function(c) c$builder$variables),
            use.names = FALSE
        ),
        if (!is.null(gate)) gate$variables
    ))
    selected <- unique(c(
        unlist(
            lapply(components, function(c) {
                c$builder$variables_by_block[c$selected]
            }),
            use.names = FALSE
        ),
        if (
            !is.null(gate) &&
                type != "frontier" &&
                combine == "posterior" &&
                total
        ) {
            gate$variables
        }
    ))
    if (is.null(variables)) {
        variables <- selected[vapply(
            data[selected],
            .pe_numeric_variable,
            logical(1)
        )]
    }
    if (
        !is.character(variables) ||
            !length(variables) ||
            anyNA(variables) ||
            any(!nzchar(variables)) ||
            anyDuplicated(variables)
    ) {
        stop(
            paste0(
                "'variables' must name distinct continuous numeric predictor columns; ",
                "none may be available automatically."
            ),
            call. = FALSE
        )
    }
    if (length(setdiff(variables, all))) {
        stop(
            "Unknown predictor variables: ",
            paste(setdiff(variables, all), collapse = ", "),
            call. = FALSE
        )
    }
    if (
        length(setdiff(variables, names(data))) ||
            !all(vapply(data[variables], .pe_numeric_variable, logical(1)))
    ) {
        stop(
            paste0(
                "Requested variables must be finite continuous numeric vectors; ",
                "use discrete contrasts for factors or logical variables."
            ),
            call. = FALSE
        )
    }
    calls <- unlist(
        c(
            lapply(components, function(c) c$jac_builder$calls),
            if (!is.null(gate) && type != "frontier" && total) list(gate$calls)
        ),
        recursive = FALSE
    )
    for (v in variables) {
        if (
            any(vapply(
                calls,
                function(x) {
                    .pe_head(x) %in%
                        c("factor", "as.factor", "ordered", "cut") &&
                        v %in% all.vars(x)
                },
                logical(1)
            ))
        ) {
            stop(
                "Variable '",
                v,
                paste0(
                    "' is used through a categorical transformation; ",
                    "use discrete contrasts."
                ),
                call. = FALSE
            )
        }
    }
    variables
}

# Apply the chain rule to variable effects ----------
.pe_variable_effects <- function(
    object,
    newData,
    variables,
    type,
    combine,
    total,
    details,
    step,
    tolerance
) {
    mixture <- inherits(object, c("sfamixturecross", "sfalcmcross")) &&
        identical(object$lcmVersion, 2L)
    if (!mixture && !inherits(object, "sfacross")) {
        stop(
            "Original-variable effects require a sfacross or frontier mixture fit with stored prediction information.",
            call. = FALSE
        )
    }
    if (!mixture && combine != "none") {
        stop("'combine' applies only to mixed-family LCM fits.", call. = FALSE)
    }
    if (mixture) {
        d <- .sfa_lcm_data(object, newData, FALSE)
        data <- d$data
        active <- d$active
        children <- lapply(seq_len(object$nClasses), function(k) {
            .pe_child_template(object, k)
        })
    } else {
        data <- if (is.null(newData)) {
            object$modelData %||% object$dataTable
        } else {
            newData
        }
        if (!is.data.frame(data) || !nrow(data)) {
            stop("'newData' must be a nonempty data frame.", call. = FALSE)
        }
        active <- rep(TRUE, nrow(data))
        children <- list(object)
    }
    if (!is.data.frame(data) || !nrow(data)) {
        stop("'newData' must be a nonempty data frame.", call. = FALSE)
    }
    components <- lapply(children, .pe_component, data = data, type = type)
    gate <- if (mixture && combine == "posterior") {
        if (identical(object$mixtureKind, "nlc")) {
            .sfa_nlc_pe_builder(object)
        } else {
            .pe_builder(
                object$membershipFormula,
                object$membershipInfo,
                object$modelData,
                "Zvar"
            )
        }
    } else {
        NULL
    }
    variables <- .pe_check_variables(
        variables,
        data,
        components,
        gate,
        type,
        combine,
        total
    )
    n <- nrow(data)
    nv <- length(variables)
    K <- length(components)
    # Allocate a zero effect matrix with observation and predictor labels
    zeros <- function() {
        matrix(0, n, nv, dimnames = list(rownames(data), variables))
    }
    effects <- lapply(seq_len(K), function(k) zeros())
    by_equation <- lapply(components, function(c) {
        stats::setNames(
            lapply(c$matrices, function(M) zeros()),
            names(c$matrices)
        )
    })
    gradient <- lapply(components, .pe_column_gradients)
    jacobian_diagnostics <- vector("list", K)
    density <- NULL
    weights <- NULL
    means <- NULL
    prior <- NULL
    posterior <- NULL
    if (mixture && combine == "posterior") {
        Z <- gate$build(data)$Zvar
        theta <- if (identical(object$mixtureKind, "nlc")) {
            diag(K)
        } else {
            cbind(
                matrix(
                    object$mlParam[as.vector(object$membership)],
                    ncol = K - 1L
                ),
                0
            )
        }
        eta <- Z %*% theta
        gate_value <- .sfa_mixture_gate(
            eta,
            if (identical(object$mixtureKind, "nlc")) {
                "logit"
            } else {
                object$linkF %||% "logit"
            }
        )
        logpi <- gate_value$log_prior
        prior <- exp(logpi)
        ll <- lapply(seq_len(K), function(k) {
            .sfa_lcm_class_likelihood(object, k, components[[k]]$object, total)
        })
        joint <- .sfa_lcm_joint(do.call(cbind, lapply(ll, as.numeric)), logpi)
        weights <- posterior <- joint$posterior
        if (any(!is.finite(joint$log_mixture[active]))) {
            stop("Nonfinite mixture density at requested rows.", call. = FALSE)
        }
        means <- do.call(
            cbind,
            lapply(components, function(c) {
                spec <- .sfacross_family(
                    c$object$udist,
                    isTRUE(c$object$scaling)
                )
                .sfa_lcm_field(
                    get(spec$eff, mode = "function")(c$object, .95),
                    "u"
                )
            })
        )
        if (any(!is.finite(means[active, , drop = FALSE]))) {
            stop("Nonfinite class conditional means.", call. = FALSE)
        }
        if (total) {
            density <- lapply(seq_len(K), function(k) {
                .pe_density_gradients(
                    object,
                    k,
                    components[[k]],
                    attr(ll[[k]], "gradient", exact = TRUE)
                )
            })
        }
    }
    density_effect <- lapply(seq_len(K), function(k) zeros())
    for (k in seq_len(K)) {
        c <- components[[k]]
        jacobian_diagnostics[[k]] <- vector("list", nv)
        names(jacobian_diagnostics[[k]]) <- variables
        for (v in variables) {
            # Only selected equations contribute.
            # Other equations remain fixed in the AD derivative while their base
            # values still define U|e.
            needed <- c$selected[vapply(
                c$builder$variables_by_block[c$selected],
                function(x) v %in% x,
                logical(1)
            )]
            if (!length(needed)) {
                next
            }
            j <- .pe_jacobian(
                c$jac_builder,
                data,
                v,
                c$matrices[c$selected],
                step,
                tolerance
            )
            for (b in needed) {
                by_equation[[k]][[b]][, v] <- rowSums(
                    gradient[[k]][[b]] * j$J[[b]]
                )
            }
            effects[[k]][, v] <- Reduce(
                `+`,
                lapply(by_equation[[k]], function(M) M[, v])
            )
            if (!is.null(density)) {
                density_effect[[k]][, v] <- .pe_contract(
                    density[[k]][c$selected],
                    j$J
                )
            }
            jacobian_diagnostics[[k]][[v]] <- list(
                step = j$step,
                method = j$method
            )
        }
    }
    combined <- NULL
    membership_effect <- zeros()
    weight_effect <- zeros()
    if (!is.null(weights)) {
        combined <- Reduce(
            `+`,
            lapply(seq_len(K), function(k) effects[[k]] * weights[, k])
        )
        if (total) {
            mean <- rowSums(weights * means)
            for (k in seq_len(K)) {
                weight_effect <- weight_effect +
                    density_effect[[k]] * (weights[, k] * (means[, k] - mean))
            }
            if (type != "frontier") {
                for (v in intersect(variables, gate$variables)) {
                    base <- gate$build(data)
                    j <- .pe_jacobian(gate, data, v, base, step, tolerance)
                    deta <- j$J$Zvar %*% theta
                    dlogpi <- .sfa_mixture_gate_direction(gate_value, deta)
                    membership_effect[, v] <- rowSums(
                        weights * (means - mean) * dlogpi
                    )
                }
            }
            combined <- combined + weight_effect + membership_effect
        }
    }
    # Format effect estimates with labels, calculation metadata and inactive-row
    # masking
    frame <- function(M, suffix = "", direct = FALSE) {
        M[!active, ] <- NA_real_
        ans <- as.data.frame(M, check.names = FALSE)
        names(ans) <- paste0(
            if (direct) "direct_Pu_" else "Pu_",
            variables,
            suffix
        )
        attr(ans, "derivative_scale") <- "variable"
        attr(ans, "effect_type") <- type
        attr(
            ans,
            "calculation"
        ) <- "AD prediction derivatives with numerical formula Jacobians"
        ans
    }
    by_class <- lapply(seq_len(K), function(k) frame(effects[[k]]))
    names(by_class) <- paste0("class", seq_len(K))
    flat <- if (!mixture) {
        by_class[[1L]]
    } else {
        z <- lapply(seq_len(K), function(k) {
            frame(effects[[k]], paste0("_c", k))
        })
        as.data.frame(do.call(cbind, z), check.names = FALSE)
    }
    if (!is.null(combined)) {
        combined <- frame(combined, direct = !total)
    }
    value <- if (is.null(combined)) flat else combined
    attr(value, "derivative_scale") <- "variable"
    attr(value, "effect_type") <- type
    attr(
        value,
        "calculation"
    ) <- "AD prediction derivatives with numerical formula Jacobians"
    if (!details) {
        return(value)
    }
    if (!is.null(prior)) {
        prior[!active, ] <- NA_real_
        posterior[!active, ] <- NA_real_
    }
    # Mark inactive training rows as unavailable in a result matrix
    mask <- function(M) {
        M[!active, ] <- NA_real_
        M
    }
    by_equation <- lapply(by_equation, function(x) lapply(x, mask))
    list(
        effects = value,
        by_class = if (mixture) by_class else NULL,
        combined = combined,
        by_equation = if (mixture) by_equation else by_equation[[1L]],
        posterior_density_contribution = mask(weight_effect),
        membership_contribution = mask(membership_effect),
        prior = prior,
        posterior = posterior,
        variables = variables,
        type = type,
        jacobian_diagnostics = jacobian_diagnostics,
        note = if (mixture && combine == "posterior" && !total) {
            paste0(
                "Posterior weights are held fixed; ",
                "these are direct effects."
            )
        } else {
            NULL
        }
    )
}

# Class-specific frontier metadata ----------
# Build metadata without evaluating training rows through the older prediction
# path;
# the new builder handles saved bases and contrasts once, consistently.
.pe_child_template <- function(object, k) {
    c <- object$classes[[k]]
    p <- stats::setNames(as.numeric(object$mlParam[c$index]), c$localnames)
    out <- list(
        call = object$call,
        formula = c$formula,
        modelInfo = c$modelInfo,
        modelData = object$modelData,
        dataTable = object$modelData,
        Nobs = nrow(object$modelData),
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
        invHessian = object$invHessian[c$index, c$index, drop = FALSE]
    )
    class(out) <- "sfacross"
    out
}
