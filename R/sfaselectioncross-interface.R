################################################################################
#
# R functions for the sfaR package
#
################################################################################

# ------------------------------------------------------------------------------
# Helpers shared by fitting and post-estimation
# ------------------------------------------------------------------------------

# Helpers for the CSN approach for selectioncross ----------
## Cache exact symbolic Jacobians and Hessians of CSN inputs ----------
.sfa_sel_csn_maps <- local({
  cache <- list()
  function(S) {
    key <- as.character(S)
    if (!is.null(cache[[key]])) {
      return(cache[[key]])
    }
    vars <- c("e", "mu", "wu", "wv", "eta", "psi")
    # q=(a,b,r), Gaussian log density, prior truncation index, and
    # posterior Gaussian location/SD before the two truncation events.
    text <- c(
      "(mu*exp(wv)-S*e*exp(wu))/(exp((wu+wv)/2)*sqrt(exp(wu)+exp(wv)))",
      "(eta*(exp(wu)+exp(wv))+tanh(psi)*exp(wv/2)*(e+S*mu))/(sqrt(exp(wu)+exp(wv))*sqrt(exp(wu)+(1-tanh(psi)^2)*exp(wv)))",
      "S*tanh(psi)*exp(wu/2)/sqrt(exp(wu)+(1-tanh(psi)^2)*exp(wv))",
      "-log(exp(wu)+exp(wv))/2-(e+S*mu)^2/(2*(exp(wu)+exp(wv)))-log(2*pi)/2",
      "mu*exp(-wu/2)",
      "(mu*exp(wv)-S*e*exp(wu))/(exp(wu)+exp(wv))",
      "sqrt(exp(wu+wv)/(exp(wu)+exp(wv)))"
    )
    ex <- lapply(text, function(z) parse(text = z)[[1L]])
    maps <- lapply(ex, function(z) {
      first <- lapply(vars, function(v) stats::D(z, v))
      second <- lapply(first, function(d) {
        lapply(vars, function(v) stats::D(d, v))
      })
      list(value = z, first = first, second = second)
    })
    cache[[key]] <<- maps
    maps
  }
})

## Evaluate a log bivariate probability and its derivative identities ----------
.sfa_sel_bvn <- function(a, b, r) {
  if (!all(is.finite(c(a, b, r))) || abs(r) >= 1) {
    stop("Invalid CSN probability arguments.", call. = FALSE)
  }
  p <- mnorm::pmnorm(
    lower = c(-Inf, -Inf),
    upper = c(a, b),
    mean = c(0, 0),
    sigma = matrix(c(1, r, r, 1), 2),
    method = "Gassmann",
    log = TRUE,
    grad_upper = TRUE,
    grad_sigma = TRUE
  )
  lp <- as.numeric(p$prob)
  g <- c(p$grad_upper[1L, ], p$grad_sigma[1L, 2L, 1L])
  # mnorm treats the symmetric off-diagonal covariance as one parameter;
  # summing both returned off-diagonal entries would double its derivative.
  d <- 1 - r * r
  log_pdf <- -log(2 * pi) -
    log(d) / 2 -
    (a * a - 2 * r * a * b + b * b) / (2 * d)
  R <- exp(log_pdf - lp)
  H <- matrix(
    c(
      -a * g[1L] - r * R,
      R,
      (r * b - a) / d * R,
      R,
      -b * g[2L] - r * R,
      (r * a - b) / d * R,
      (r * b - a) / d * R,
      (r * a - b) / d * R,
      (r / d + (a * b * (1 + r * r) - r * (a * a + b * b)) / (d * d)) * R
    ),
    3
  )
  H <- H - tcrossprod(g)
  if (!is.finite(lp) || !all(is.finite(c(g, H)))) {
    stop(
      paste0(
        "CSN probability or derivatives are unavailable; ",
        "use intRule = 'de'."
      ),
      call. = FALSE
    )
  }
  list(logp = lp, gradient = g, hessian = H)
}

## Construct row-local inputs and their linear coefficient maps ----------
.sfa_sel_states <- function(par, object, gamma = object$probitParam) {
  ix <- object$index
  M <- object$matrices
  n <- length(object$y)
  p <- c(par, gamma)
  K <- length(p)
  state <- cbind(
    e = object$y - drop(M$Xvar %*% par[ix$frontier]),
    mu = if (length(ix$location)) {
      drop(M$muHvar %*% par[ix$location])
    } else {
      rep(0, n)
    },
    wu = drop(M$uHvar %*% par[ix$scale]),
    wv = drop(M$vHvar %*% par[ix$noise]),
    eta = drop(object$Zselected %*% gamma),
    psi = rep(par[ix$rho], n)
  )
  G <- lapply(seq_len(n), function(i) {
    z <- matrix(0, 6, K)
    z[1L, ix$frontier] <- -M$Xvar[i, ]
    if (length(ix$location)) {
      z[2L, ix$location] <- M$muHvar[i, ]
    }
    z[3L, ix$scale] <- M$uHvar[i, ]
    z[4L, ix$noise] <- M$vHvar[i, ]
    z[5L, length(par) + seq_along(gamma)] <- object$Zselected[i, ]
    z[6L, ix$rho] <- 1
    z
  })
  list(state = state, map = G)
}

## Evaluate the CSN likelihood, score/Hessian and moments ----------
.sfa_sel_csn <- function(
  par,
  object,
  gamma = object$probitParam,
  derivatives = TRUE,
  moments = FALSE,
  hessian = TRUE
) {
  setup <- .sfa_sel_states(par, object, gamma)
  n <- nrow(setup$state)
  K <- length(par) + length(gamma)
  maps <- .sfa_sel_csn_maps(object$S)
  ll <- mean_u <- expu <- log_plus <- numeric(n)
  scores <- matrix(0, n, K)
  H <- matrix(0, K, K)
  for (i in seq_len(n)) {
    if (object$fitWeights[i] == 0 && !moments) {
      next
    }
    env <- list2env(
      c(as.list(setup$state[i, ]), list(S = object$S, pi = pi)),
      parent = baseenv()
    )
    v <- vapply(maps, function(m) eval(m$value, env), numeric(1))
    b <- .sfa_sel_bvn(v[1L], v[2L], v[3L])
    ll[i] <- v[4L] - stats::pnorm(v[5L], log.p = TRUE) + b$logp
    mean_u[i] <- v[6L] + v[7L] * (b$gradient[1L] + v[3L] * b$gradient[2L])
    log_mgf <- function(t) {
      tilted <- .sfa_sel_bvn(
        v[1L] + t * v[7L],
        v[2L] + t * v[3L] * v[7L],
        v[3L]
      )
      t * v[6L] + t * t * v[7L]^2 / 2 + tilted$logp - b$logp
    }
    if (moments) {
      expu[i] <- exp(log_mgf(-1))
      log_plus[i] <- log_mgf(1)
    }
    if (derivatives) {
      D <- t(vapply(
        maps,
        function(m) vapply(m$first, function(z) eval(z, env), numeric(1)),
        numeric(6)
      ))
      HH <- if (hessian) {
        lapply(maps, function(m) {
          do.call(
            rbind,
            lapply(m$second, function(row) {
              vapply(row, function(z) eval(z, env), numeric(1))
            })
          )
        })
      } else {
        NULL
      }
      mills <- exp(
        stats::dnorm(v[5L], log = TRUE) - stats::pnorm(v[5L], log.p = TRUE)
      )
      curvature <- mills * .mills_residual(v[5L])$d
      local_g <- D[4L, ] -
        mills * D[5L, ] +
        drop(b$gradient %*% D[1:3, , drop = FALSE])
      G <- setup$map[[i]]
      w <- object$fitWeights[i]
      scores[i, ] <- w * drop(local_g %*% G)
      if (hessian) {
        local_H <- HH[[4L]] -
          mills * HH[[5L]] +
          curvature * tcrossprod(D[5L, ]) +
          t(D[1:3, , drop = FALSE]) %*% b$hessian %*% D[1:3, , drop = FALSE]
        for (j in 1:3) {
          local_H <- local_H + b$gradient[j] * HH[[j]]
        }
        H <- H + w * crossprod(G, local_H %*% G)
      }
    }
  }
  list(
    loglik = ll * object$fitWeights,
    scores = scores,
    hessian = if (hessian) H else NULL,
    mean_u = mean_u,
    expu = expu,
    log_exp_plus = log_plus,
    log_mass = rep(0, n)
  )
}

# Align retained selection rows and train frontier ----------
.sfa_selection_prepare <- function(
  selectionF,
  frontierF,
  uhet,
  vhet,
  data,
  call,
  caller,
  wscale,
  muhet = NULL
) {
  selectionF <- interCheckSelection(selectionF)
  frontierF <- interCheckMain(frontierF, data)
  uhet <- clhsCheck_u(uhet)
  vhet <- clhsCheck_v(vhet)
  frontier <- if (is.null(muhet)) {
    Formula::as.Formula(frontierF, uhet, vhet)
  } else {
    Formula::as.Formula(frontierF, muhet, uhet, vhet)
  }
  raw <- data
  if (is.environment(raw)) {
    vars <- unique(c(all.vars(selectionF), all.vars(frontier)))
    raw <- as.data.frame(
      stats::setNames(lapply(vars, get, envir = raw, inherits = TRUE), vars),
      optional = TRUE
    )
  } else if (is.list(raw) && !is.data.frame(raw)) {
    raw <- as.data.frame(raw)
  }
  if (!is.data.frame(raw) || !nrow(raw)) {
    stop("'data' must be a nonempty data frame.", call. = FALSE)
  }
  mc <- call[c(1L, match(c("subset", "weights"), names(call), nomatch = 0L))]
  base_formula <- ~1
  environment(base_formula) <- environment(selectionF)
  mc[[1L]] <- quote(stats::model.frame)
  mc$formula <- base_formula
  mc$data <- quote(.selection_raw)
  mc$na.action <- quote(stats::na.pass)
  mc$drop.unused.levels <- TRUE
  mc$.selection_rowid <- seq_len(nrow(raw))
  basic <- eval(mc, list2env(list(.selection_raw = raw), parent = caller))
  ids <- as.integer(basic[["(.selection_rowid)"]])
  valid <- !is.na(ids)
  basic <- basic[valid, , drop = FALSE]
  ids <- ids[valid]
  weights <- stats::model.weights(basic) %||% rep(1, nrow(basic))
  if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0)) {
    stop("Weights must be finite and nonnegative.", call. = FALSE)
  }
  selection_vars <- intersect(all.vars(selectionF), names(raw))
  valid <- .sfa_complete(raw[ids, selection_vars, drop = FALSE])
  ids <- ids[valid]
  weights <- weights[valid]
  if (!length(ids)) {
    stop("No complete selection rows are available.", call. = FALSE)
  }
  sel_call <- as.call(list(
    quote(stats::model.frame),
    formula = selectionF,
    data = quote(.selection_raw),
    weights = weights,
    na.action = quote(stats::na.pass),
    drop.unused.levels = TRUE,
    .selection_rowid = ids
  ))
  sel <- eval(
    sel_call,
    list2env(
      list(
        .selection_raw = raw[ids, , drop = FALSE],
        .selection_weights = weights
      ),
      parent = caller
    )
  )
  response <- stats::model.response(sel)
  levels <- levels(as.factor(response))
  if (length(levels) != 2L) {
    stop("The selection response must have exactly two levels.", call. = FALSE)
  }
  z <- as.integer(as.character(response) == levels[2L])
  complete_selection <- .sfa_complete(sel)
  # Pre-filter raw missing frontier variables before evaluating functions such
  # as poly(), which reject NA before model.frame's na.action runs.
  vars <- intersect(all.vars(frontier), names(raw))
  complete_raw <- .sfa_complete(raw[ids, vars, drop = FALSE])
  candidate <- which(complete_selection & !is.na(z) & z == 1L & complete_raw)
  if (!length(candidate)) {
    stop("No complete selected frontier rows are available.", call. = FALSE)
  }
  front_ids <- ids[candidate]
  front_call <- as.call(list(
    quote(stats::model.frame),
    formula = frontier,
    data = quote(.selection_front_raw),
    weights = weights[candidate],
    na.action = quote(stats::na.pass),
    drop.unused.levels = TRUE,
    .selection_rowid = front_ids
  ))
  front <- eval(
    front_call,
    list2env(
      list(
        .selection_front_raw = raw[front_ids, , drop = FALSE],
        .selection_front_weights = weights[candidate]
      ),
      parent = caller
    )
  )
  good <- .sfa_complete(front)
  selected_ids <- front_ids[good]
  front_terms <- attr(front, "terms")
  front <- front[good, , drop = FALSE]
  attr(front, "terms") <- front_terms
  sel_terms <- attr(sel, "terms")
  keep <- complete_selection & !is.na(z) & (z == 0L | ids %in% selected_ids)
  sel <- sel[keep, , drop = FALSE]
  attr(sel, "terms") <- sel_terms
  ids <- ids[keep]
  z <- z[keep]
  weights <- weights[keep]
  if (!any(z == 1L & weights > 0) || !any(z == 0L & weights > 0)) {
    stop(
      "Positive-weight observations are required in both selection groups.",
      call. = FALSE
    )
  }
  if (wscale) {
    weights <- .sfa_normalize_weights(weights)
  } else if (!is.finite(sum(weights))) {
    stop("The total weight is not finite.", call. = FALSE)
  }
  Xs <- stats::model.matrix(sel_terms, sel)
  Xf <- stats::model.matrix(frontier, front, rhs = 1L)
  U <- stats::model.matrix(
    frontier,
    front,
    rhs = if (is.null(muhet)) 2L else 3L
  )
  V <- stats::model.matrix(
    frontier,
    front,
    rhs = if (is.null(muhet)) 3L else 4L
  )
  Mu <- if (is.null(muhet)) {
    NULL
  } else {
    stats::model.matrix(frontier, front, rhs = 2L)
  }
  y <- stats::model.response(front, "numeric")
  if (
    !is.numeric(y) || is.matrix(y) || any(!is.finite(c(y, Xs, Xf, U, V, Mu)))
  ) {
    stop(
      "Selected frontier and selection designs must be finite and univariate.",
      call. = FALSE
    )
  }
  out <- as.data.frame(raw[ids, , drop = FALSE])
  out$.sfa_selected <- z
  out$weights <- weights
  list(
    selectionF = selectionF,
    frontierF = frontierF,
    formula = frontier,
    data = out,
    rows = ids,
    levels = levels,
    selected = z,
    Xs = Xs,
    Xf = Xf,
    Mu = Mu,
    U = U,
    V = V,
    y = as.numeric(y),
    weights = weights,
    frontFrame = front,
    selectionFrame = sel
  )
}

# Validate the frontier formula used by the selection estimator ----------
interCheckMain <- function(formula, data) {
  tt <- stats::terms(stats::formula(formula), data = data)
  if (attr(tt, "response") == 0L) {
    stop("'frontierF' has no response.", call. = FALSE)
  }
  if (!length(attr(tt, "term.labels")) && attr(tt, "intercept") == 0L) {
    stop("At least one frontier regressor is required.", call. = FALSE)
  }
  if (attr(tt, "intercept") == 0L) {
    warning(
      "The selected frontier is being estimated without an intercept.",
      call. = FALSE
    )
  }
  formula
}

# Intercept check for selection formula ----------
interCheckSelection <- function(formula) {
  terM <- terms(formula(formula))
  if (attr(terM, "response") == 0) {
    stop("'formula' must include a response.", call. = FALSE)
  }
  if (length(attr(terM, "term.labels")) == 0 && attr(terM, "intercept") == 0) {
    stop("At least one exogenous variable is required.", call. = FALSE)
  } else {
    if (attr(terM, "intercept") == 0) {
      warning(
        "The selection equation is being estimated without an intercept.",
        call. = FALSE
      )
    }
  }
  return(formula)
}

# Validate a selection-model variance ----------
.sfa_selection_variance_formula <- function(formula, name) {
  tt <- stats::terms(formula)
  if (attr(tt, "response") == 1L) {
    formula[[2L]] <- NULL
  }
  if (attr(stats::terms(formula), "intercept") != 1L) {
    stop("An intercept is required in '", name, "'.", call. = FALSE)
  }
  formula
}

# Validate the selection-model inefficiency variance formula ----------
clhsCheck_u <- function(formula) {
  .sfa_selection_variance_formula(formula, "uhet")
}

# Validate the selection-model noise variance formula ----------
clhsCheck_v <- function(formula) {
  .sfa_selection_variance_formula(formula, "vhet")
}

# Check a scalar integer prime base ----------
is_prime <- function(prime) {
  if (
    !is.numeric(prime) ||
      length(prime) != 1L ||
      !is.finite(prime) ||
      prime < 2 ||
      prime != floor(prime) ||
      prime > .Machine$integer.max
  ) {
    return(FALSE)
  }
  if (prime == 2) {
    return(TRUE)
  }
  if (prime %% 2 == 0) {
    return(FALSE)
  }
  limit <- floor(sqrt(prime))
  limit < 3 || !any(prime %% seq.int(3, limit, by = 2) == 0)
}


# Resolve all 19 selection families kernels ----------
.sfa_sel_families <- c(
  "hnormal",
  "tnormal",
  "foldednormal",
  "exponential",
  "rayleigh",
  "uniform",
  "gamma",
  "lognormal",
  "wexponential",
  "lindley",
  "tslaplace",
  "genexponential",
  "weibull",
  "nakagami",
  "invgauss",
  "birnsaun",
  "gengamma",
  "betaexpo",
  "gb2"
)

# Validate selection integration controls ----------
.sfa_sel_control <- function(x = list()) {
  defaults <- list(
    h = .1,
    M = 60L,
    check = TRUE,
    final = TRUE,
    max_refinements = 3L,
    max_refits = 1L,
    loglik_tol = 1e-7,
    score_tol = 1e-5,
    mass_tol = 1e-7,
    fallback = TRUE
  )
  if (
    !is.list(x) ||
      (length(x) &&
        (is.null(names(x)) ||
          anyDuplicated(names(x)) ||
          any(!names(x) %in% names(defaults))))
  ) {
    stop("Unknown or unnamed selection intControl fields.", call. = FALSE)
  }
  x <- utils::modifyList(defaults, x)
  for (n in c("check", "final", "fallback")) {
    .sfa_logical(x[[n]], n)
  }
  for (n in c("h", "loglik_tol", "score_tol", "mass_tol")) {
    .sfa_number(x[[n]], n, 0, strict = TRUE)
  }
  for (n in c("M", "max_refinements", "max_refits")) {
    x[[n]] <- .sfa_number(x[[n]], n, 0, integer = TRUE)
  }
  if (x$M < 1 || x$max_refinements > 5 || x$max_refits > 3 || x$h * x$M > 8) {
    stop("Invalid selection quadrature refinement budget.", call. = FALSE)
  }
  x
}

# Select a family-appropriate deterministic rule or prior simulation ----------
.sfa_sel_rule <- function(family, rule) {
  available <- if (family %in% c("hnormal", "tnormal")) {
    c("csn", "gl", "gh", "de", "sl")
  } else if (family %in% c("lognormal", "birnsaun")) {
    c("gh", "de", "sl")
  } else if (family %in% c("betaexpo", "gb2", "uniform")) {
    c("gj", "de", "sl")
  } else {
    c("gl", "de", "sl")
  }
  if (rule == "auto") {
    return(switch(
      family,
      hnormal = "csn",
      tnormal = "csn",
      lognormal = "de",
      weibull = "de",
      gengamma = "de",
      invgauss = "de",
      gb2 = "de",
      birnsaun = "sl",
      betaexpo = "gj",
      uniform = "gj",
      "gl"
    ))
  }
  if (!rule %in% available) {
    stop(
      "Rule '",
      rule,
      "' is unavailable for ",
      family,
      ". Choose ",
      paste(available, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  # The old positive-node 2Q Hermite rule is exactly this Q-node Laguerre rule.
  if (rule == "gh" && family %in% c("hnormal", "tnormal")) "gl" else rule
}

# Supported names;
# selection needs genuine two-dimensional draws ----------
.sfa_sel_sim_types <- c(
  "random",
  "uniform",
  "antithetic",
  "mlhs",
  "halton",
  "ghalton",
  "sobol",
  "sobol_shift"
)

# Validate shared simulation settings ----------
.sfa_sel_simulation <- function(
  Nsim,
  simType,
  seed,
  prime,
  burn,
  leap,
  antithetics,
  .warn = TRUE
) {
  Nsim <- .sfa_number(Nsim, "Nsim", 2, integer = TRUE)
  simType <- .sfa_choice(simType, .sfa_sel_sim_types, "simType")
  seed <- .sfa_number(seed, "seed", 0, .Machine$integer.max, integer = TRUE)
  prime <- .sfa_number(prime, "prime", 0, .Machine$integer.max, integer = TRUE)
  burn <- .sfa_number(burn, "burn", 0, .Machine$integer.max, integer = TRUE)
  leap <- .sfa_number(leap, "leap", 0, .Machine$integer.max, integer = TRUE)
  .sfa_logical(antithetics, "antithetics")
  if (antithetics && !simType %in% c("uniform", "antithetic")) {
    stop(
      "'antithetics = TRUE' requires simType = 'uniform' or 'antithetic'.",
      call. = FALSE
    )
  }
  if (antithetics) {
    simType <- "antithetic"
  }
  paired <- simType == "antithetic"
  if (paired && Nsim %% 2L) {
    stop("Antithetic Nsim must be even.", call. = FALSE)
  }
  bases <- integer()
  if (simType %in% c("halton", "ghalton")) {
    if (!is_prime(prime)) {
      stop("Halton prime must be prime.", call. = FALSE)
    }
    second <- prime + 1
    while (!is_prime(second)) {
      second <- second + 1
    }
    bases <- c(prime, second)
    if (any((as.double(leap) + 1) %% bases == 0)) {
      stop(
        "Halton leap+1 must be coprime to both coordinate prime bases.",
        call. = FALSE
      )
    }
  }
  if (
    .warn &&
      simType %in% c("sobol", "sobol_shift") &&
      bitwAnd(Nsim, Nsim - 1L) != 0L
  ) {
    warning(
      "For Sobol simulation, Nsim is preferably a power of two.",
      call. = FALSE
    )
  }
  list(
    Nsim = Nsim,
    simType = simType,
    seed = seed,
    prime = prime,
    burn = burn,
    leap = leap,
    antithetics = paired,
    bases = bases
  )
}

# Evaluate a two-dimensional Sobol sequence ----------
.sfa_sel_sobol <- function(index, shift = integer(2L)) {
  # The first coordinate uses powers of two.
  # For the second, the primitive
  # polynomial x+1 gives v[j] = v[j-1] xor (v[j-1] >> 1).
  # All integers fit in 31 bits;
  # R reserves the signed 32-bit minimum for NA.
  index <- as.integer(index)
  gray <- bitwXor(index, bitwShiftR(index, 1L))
  directions <- matrix(0L, 31L, 2L)
  directions[, 1L] <- as.integer(2^(30:0))
  directions[1L, 2L] <- 2^30
  for (j in 2:31) {
    directions[j, 2L] <- bitwXor(
      directions[j - 1L, 2L],
      bitwShiftR(directions[j - 1L, 2L], 1L)
    )
  }
  values <- matrix(0L, length(index), 2L)
  for (j in seq_len(max(1L, floor(log2(max(index))) + 1L))) {
    at <- which(bitwAnd(gray, bitwShiftL(1L, j - 1L)) != 0L)
    if (length(at)) {
      for (d in 1:2) {
        values[at, d] <- bitwXor(values[at, d], directions[j, d])
      }
    }
  }
  for (d in 1:2) {
    values[, d] <- bitwXor(values[, d], shift[d])
  }
  values / 2^31
}

# Evaluate ordinary or randomized generalized Halton coordinates ----------
.sfa_sel_halton <- function(index, base, randomized = FALSE) {
  digits <- 1L
  remaining <- max(index)
  while (remaining >= base) {
    digits <- digits + 1L
    remaining <- floor(remaining / base)
  }
  multiplier <- if (randomized && base > 2L) sample.int(base - 1L, 1L) else 1L
  shift <- if (randomized) {
    sample.int(base, digits, replace = TRUE) - 1L
  } else {
    integer(digits)
  }
  k <- index
  value <- numeric(length(index))
  weight <- 1 / base
  for (j in seq_len(digits)) {
    value <- value + weight * ((multiplier * (k %% base) + shift[j]) %% base)
    k <- floor(k / base)
    weight <- weight / base
  }
  value
}

# Generate frozen two-dimensional prior draws ----------
.sfa_sel_draws <- function(
  N,
  R,
  simType,
  seed,
  prime,
  burn,
  leap,
  antithetics
) {
  N <- .sfa_number(N, "N", 1, integer = TRUE)
  control <- .sfa_sel_simulation(
    R,
    simType,
    seed,
    prime,
    burn,
    leap,
    antithetics,
    .warn = FALSE
  )
  paired <- control$antithetics
  per_row <- if (paired) R / 2L else R
  count <- as.double(N) * per_row
  if (!is.finite(count) || count > 5e6) {
    stop("The requested selection draw matrix is too large.", call. = FALSE)
  }
  qmc <- control$simType %in% c("halton", "ghalton", "sobol", "sobol_shift")
  index <- if (qmc) {
    burn + 1 + (seq_len(count) - 1) * (as.double(leap) + 1)
  } else {
    numeric()
  }
  if (qmc && (!is.finite(max(index)) || max(index) > 5e6)) {
    stop("Burn/leap settings exceed the selection draw budget.", call. = FALSE)
  }
  values <- .sfa_lcm_rng(seed, {
    # Pin the local RNG as well as the seed;
    # the helper restores both afterward.
    kind <- list(kind = "Mersenne-Twister", normal.kind = "Inversion")
    if ("sample.kind" %in% names(formals(RNGkind))) {
      kind$sample.kind <- "Rejection"
    }
    do.call(RNGkind, kind)
    set.seed(seed)
    if (control$simType %in% c("random", "uniform", "antithetic")) {
      matrix(stats::runif(2 * count), count, 2L, byrow = TRUE)
    } else if (control$simType == "mlhs") {
      value <- matrix(0, count, 2L)
      for (i in seq_len(N)) {
        for (d in 1:2) {
          at <- (i - 1L) * per_row + seq_len(per_row)
          # Independent permutations are essential for a two-dimensional prior.
          value[at, d] <- (sample.int(per_row) - 1L + stats::runif(1L)) /
            per_row
        }
      }
      value
    } else if (control$simType %in% c("sobol", "sobol_shift")) {
      shift <- if (control$simType == "sobol_shift") {
        as.integer(floor(stats::runif(2L) * 2^31))
      } else {
        integer(2L)
      }
      .sfa_sel_sobol(index, shift)
    } else {
      cbind(
        .sfa_sel_halton(index, control$bases[1L], control$simType == "ghalton"),
        .sfa_sel_halton(index, control$bases[2L], control$simType == "ghalton")
      )
    }
  })
  values[] <- pmin(1 - .Machine$double.eps, pmax(.Machine$double.eps, values))
  out <- matrix(0, N, 2 * R)
  for (i in seq_len(N)) {
    points <- values[(i - 1L) * per_row + seq_len(per_row), , drop = FALSE]
    if (paired) {
      points <- rbind(points, 1 - points)
    }
    out[i, ] <- as.vector(t(points))
  }
  out
}

# Build a frozen, reproducible quadrature or simulation rule ----------
.sfa_sel_grid <- function(object, rule = object$intRuleUsed, level = 0L) {
  f <- object$udist
  ctl <- object$intControl
  Q <- as.integer(object$Nodes * 2^level)
  if (rule %in% c("gl", "gh", "gj") && Q > 1024L) {
    stop("Selection Gaussian order exceeds 1024 nodes.", call. = FALSE)
  }
  info <- list(rule = rule)
  x <- lw <- numeric()
  draws <- matrix(0, length(object$y), 0L)
  R <- 0L
  if (rule == "de") {
    if (identical(object$deAdaptive, FALSE)) {
      baseM <- ceiling((object$Nodes - 1) / 2)
      baseH <- 5 / baseM
    } else {
      baseM <- ctl$M
      baseH <- ctl$h
    }
    h <- baseH / 2^level
    M <- ceiling((baseM * baseH + .4 * level) / h)
    if (2 * M + 1 > 20001) {
      stop("Selection DE grid exceeds its node budget.", call. = FALSE)
    }
    if (f == "uniform") {
      z <- de_tanhsinh01_nodes_log(as.integer(M), h)
      x <- z$logt
      lw <- z$logw
    } else {
      z <- de_expsinh_nodes_log(as.integer(M), h)
      x <- z$logt
      lw <- z$logw
    }
    info <- c(
      info,
      list(
        logt = x,
        logw = lw,
        M = M,
        h = h,
        n_nodes = length(x),
        nominal_nodes = 2 * M + 1,
        requested_nodes = object$Nodes,
        deAdaptive = object$deAdaptive %||% TRUE
      )
    )
  } else if (rule == "gl") {
    alpha <- if (f %in% c("hnormal", "tnormal", "foldednormal")) -.5 else 0
    z <- gauss_laguerre_rule(Q, alpha, normalized = TRUE, return_log = TRUE)
    x <- z$x
    lw <- z$logw
    info <- c(info, list(nGL = Q, gL = z))
  } else if (rule == "gh") {
    z <- gauss_hermite_rule(Q, return_log = TRUE)
    x <- sqrt(2) * z$x
    lw <- z$logw - log(pi) / 2
    info <- c(info, list(nGH = Q, gH = z))
  } else if (rule == "gj") {
    z <- gauss_jacobi_rule(Q, 0, 0, normalized = TRUE, return_log = TRUE)
    x <- (z$x + 1) / 2
    lw <- z$logw
    info <- c(info, list(nGJ = Q))
  } else if (rule == "sl") {
    R <- as.integer(object$Nsim * 2^level)
    draws <- .sfa_sel_draws(
      length(object$y),
      R,
      object$simType,
      object$seed,
      object$prime,
      object$burn,
      object$leap,
      object$antithetics
    )
    info <- c(
      info,
      list(
        nSim = R,
        simType = object$simType,
        seed = object$seed,
        prime = object$prime,
        burn = object$burn,
        leap = object$leap,
        antithetics = object$antithetics
      )
    )
  }
  list(
    rule = rule,
    node = x,
    logweight = lw,
    draws = draws,
    nsim = R,
    info = info,
    level = level
  )
}

# Build a CSN or TMB backend with full cross-stage derivatives ----------
.sfa_sel_backend <- function(object, par, grid = object$selectionGrid) {
  K <- length(par)
  g <- object$probitParam
  last <- NULL
  result <- NULL
  if (grid$rule == "csn") {
    evaluate <- function(p, gamma = g) {
      .sfa_sel_csn(p, object, gamma, hessian = FALSE)
    }
    last_H <- NULL
    H_value <- NULL
    csn_hessian <- function(p) {
      if (!identical(as.numeric(p), last_H)) {
        H_value <<- .sfa_sel_csn(p, object, g)$hessian
        last_H <<- as.numeric(p)
      }
      H_value
    }
    free <- function() invisible(NULL)
  } else {
    ix <- object$index
    M <- object$matrices
    zero <- function(z) as.integer(z - 1L)
    data <- list(
      model = "sfaSelectionCross",
      family = match(object$udist, .sfa_sel_families) - 1L,
      rule = match(grid$rule, c("de", "gl", "gh", "gj", "sl")) - 1L,
      nsim = grid$nsim,
      nfront = K,
      beta_index = zero(ix$frontier),
      mu_index = zero(ix$location),
      u_index = zero(ix$scale),
      v_index = zero(ix$noise),
      shape_index = zero(ix$shape),
      X = M$Xvar,
      M = M$muHvar %||% matrix(0, length(object$y), 0L),
      U = M$uHvar,
      V = M$vHvar,
      Z = object$Zselected,
      y = object$y,
      weights = object$fitWeights,
      node = grid$node,
      logweight = grid$logweight,
      draws = grid$draws,
      S = object$S
    )
    raw <- TMB::MakeADFun(
      data,
      list(parm = c(par, g)),
      DLL = "sfaTMB",
      silent = TRUE
    )
    jac <- NULL
    freed <- FALSE
    free <- function() {
      if (!freed) {
        TMB::FreeADFun(raw)
        if (!is.null(jac)) {
          TMB::FreeADFun(jac)
        }
        freed <<- TRUE
      }
      invisible(NULL)
    }
    evaluate <- function(p, gamma = g) {
      full <- c(p, gamma)
      value <- raw$report(full)
      if (is.null(jac)) {
        jac <<- TMB::MakeADFun(
          data,
          list(parm = c(par, g)),
          DLL = "sfaTMB",
          ADreport = TRUE,
          silent = TRUE
        )
      }
      value$scores <- as.matrix(jac$gr(full))
      value$hessian <- NULL
      value
    }
  }
  cached <- function(p) {
    key <- as.numeric(p)
    if (!identical(key, last)) {
      result <<- tryCatch(evaluate(p), error = function(e) {
        list(
          loglik = rep(-Inf, length(object$y)),
          scores = matrix(NA_real_, length(object$y), K + length(g)),
          hessian = matrix(NA_real_, K + length(g), K + length(g))
        )
      })
      last <<- key
    }
    result
  }
  value <- function(p) sum(cached(p)$loglik)
  gradient <- function(p) colSums(cached(p)$scores)[seq_len(K)]
  hessian <- function(p) {
    if (grid$rule == "csn") {
      csn_hessian(p)[seq_len(K), seq_len(K), drop = FALSE]
    } else {
      raw$he(c(p, g))[seq_len(K), seq_len(K), drop = FALSE]
    }
  }
  obs <- function(p) {
    r <- cached(p)
    v <- as.numeric(r$loglik)
    attr(v, "gradient") <- r$scores[, seq_len(K), drop = FALSE]
    v
  }
  full_hessian <- function(p) {
    if (grid$rule == "csn") csn_hessian(p) else raw$he(c(p, g))
  }
  list(
    ad = list(value_tot = value, grad_tot = gradient, hess = hessian),
    obs_fun = obs,
    evaluate = evaluate,
    full_hessian = full_hessian,
    free = free,
    intInfo = grid$info,
    grid = grid
  )
}

# Evaluate a stable probit likelihood ----------
.sfa_sel_probit <- function(par, Z, D, w) {
  sign <- 2 * D - 1
  t <- sign * drop(Z %*% par)
  t[w == 0] <- 0
  ratio <- exp(stats::dnorm(t, log = TRUE) - stats::pnorm(t, log.p = TRUE))
  score <- Z * (w * sign * ratio)
  H <- crossprod(Z, Z * (-w * ratio * .mills_residual(t)$d))
  list(loglik = w * stats::pnorm(t, log.p = TRUE), scores = score, hessian = H)
}

# Build the first-stage probit backend for the shared optimizer ----------
.sfa_sel_probit_backend <- function(Z, D, w) {
  value <- function(p) .sfa_sel_probit(p, Z, D, w)
  obs <- function(p) {
    r <- value(p)
    v <- r$loglik
    attr(v, "gradient") <- r$scores
    v
  }
  list(
    ad = list(
      value_tot = function(p) sum(value(p)$loglik),
      grad_tot = function(p) colSums(value(p)$scores),
      hess = function(p) value(p)$hessian
    ),
    obs_fun = obs
  )
}

# Compare likelihoods, scores and prior mass ----------
.sfa_sel_compare <- function(a, b, p, object) {
  ra <- tryCatch(a$evaluate(p), error = function(e) NULL)
  rb <- tryCatch(b$evaluate(p), error = function(e) NULL)
  if (is.null(ra) || is.null(rb)) {
    return(list(passed = FALSE, loglik = Inf, score = Inf, mass = Inf))
  }
  positive <- object$fitWeights > 0
  w <- object$fitWeights[positive]
  ldiff <- max(abs((ra$loglik[positive] - rb$loglik[positive]) / w))
  ga <- ra$scores[, seq_along(p), drop = FALSE]
  gb <- rb$scores[, seq_along(p), drop = FALSE]
  gdiff <- max(abs(ga - gb) / pmax(1, abs(ga), abs(gb)))
  mass <- max(abs(expm1(c(ra$log_mass[positive], rb$log_mass[positive]))))
  passed <- all(is.finite(c(ldiff, gdiff, mass))) &&
    ldiff <= object$intControl$loglik_tol &&
    gdiff <= object$intControl$score_tol &&
    mass <= object$intControl$mass_tol
  list(passed = passed, loglik = ldiff, score = gdiff, mass = mass)
}

# Refine a deterministic selection rule ----------
.sfa_sel_select <- function(object, p, backend, phase) {
  ctl <- object$intControl
  history <- list()
  b <- backend
  if (b$grid$rule == "csn") {
    return(list(
      backend = b,
      accuracy = list(
        passed = TRUE,
        phase = phase,
        method = "csn",
        history = list()
      )
    ))
  }
  if (b$grid$rule == "de" && identical(object$deAdaptive, FALSE)) {
    if (phase != "final") {
      return(list(
        backend = b,
        accuracy = list(
          passed = NA,
          phase = phase,
          method = "de",
          fixed = TRUE,
          checked = FALSE
        )
      ))
    }
    candidate <- tryCatch(
      .sfa_sel_backend(
        object,
        p,
        .sfa_sel_grid(object, "de", b$grid$level + 1L)
      ),
      error = function(e) NULL
    )
    comparison <- if (is.null(candidate)) {
      list(passed = FALSE, error = "The finer DE check could not be built.")
    } else {
      tryCatch(
        .sfa_sel_compare(b, candidate, p, object),
        error = function(e) list(passed = FALSE, error = conditionMessage(e)),
        finally = candidate$free()
      )
    }
    return(list(
      backend = b,
      accuracy = c(
        list(
          phase = phase,
          method = "de",
          fixed = TRUE,
          checked = TRUE,
          fitted_grid_unchanged = TRUE
        ),
        comparison
      )
    ))
  }
  first <- b$grid$level
  if (b$grid$rule == "sl") {
    candidate <- tryCatch(
      .sfa_sel_backend(object, p, .sfa_sel_grid(object, "sl", first + 1L)),
      error = function(e) NULL
    )
    if (is.null(candidate)) {
      return(list(
        backend = b,
        accuracy = list(
          passed = FALSE,
          phase = phase,
          note = "Simulation sensitivity could not be evaluated."
        )
      ))
    }
    comparison <- .sfa_sel_compare(b, candidate, p, object)
    candidate$free()
    return(list(
      backend = b,
      accuracy = c(
        list(
          phase = phase,
          method = "sl",
          history = list(comparison),
          note = paste0(
            "Comparison with twice the fitted draws; ",
            "the fitted Nsim is unchanged."
          )
        ),
        comparison
      )
    ))
  }
  if (ctl$max_refinements == 0L) {
    return(list(
      backend = b,
      accuracy = list(
        passed = FALSE,
        phase = phase,
        history = history,
        note = "No refinement budget was supplied."
      )
    ))
  }
  for (level in seq.int(first + 1L, first + ctl$max_refinements)) {
    next_grid <- tryCatch(
      .sfa_sel_grid(object, b$grid$rule, level),
      error = function(e) NULL
    )
    if (is.null(next_grid)) {
      break
    }
    candidate <- tryCatch(
      .sfa_sel_backend(object, p, next_grid),
      error = function(e) NULL
    )
    if (is.null(candidate)) {
      break
    }
    comparison <- .sfa_sel_compare(b, candidate, p, object)
    history[[length(history) + 1L]] <- c(
      list(rule = b$grid$rule, level = level),
      comparison
    )
    if (isTRUE(comparison$passed)) {
      candidate$free()
      return(list(
        backend = b,
        accuracy = list(passed = TRUE, phase = phase, history = history)
      ))
    }
    b$free()
    b <- candidate
  }
  if (ctl$fallback && !b$grid$rule %in% c("de", "sl")) {
    b$free()
    b <- .sfa_sel_backend(object, p, .sfa_sel_grid(object, "de", 0L))
    selected <- .sfa_sel_select(object, p, b, phase)
    selected$accuracy$fallback_from <- backend$grid$rule
    selected$accuracy$history <- c(history, selected$accuracy$history)
    return(selected)
  }
  list(
    backend = b,
    accuracy = list(
      passed = FALSE,
      phase = phase,
      history = history,
      note = if (b$grid$rule == "sl") {
        "Simulation sensitivity did not meet deterministic tolerances."
      } else {
        "Integration accuracy was not established."
      }
    )
  )
}

# Propagate first-stage uncertainty through the stacked two-step eq.
# ----------
.sfa_sel_covariance <- function(object, backend, par, first) {
  K <- length(par)
  q <- length(object$probitParam)
  n <- nrow(object$dataTable)
  H <- tryCatch(backend$full_hessian(par), error = function(e) {
    matrix(NA_real_, K + q, K + q)
  })
  part <- backend$evaluate(par)
  A11 <- -first$hessian
  A22 <- -H[seq_len(K), seq_len(K), drop = FALSE]
  A21 <- -H[seq_len(K), K + seq_len(q), drop = FALSE]
  S1 <- first$scores
  S2 <- matrix(0, n, K)
  S2[object$selectedRows, ] <- part$scores[, seq_len(K), drop = FALSE]
  result <- .sfa_sel_stack(A11, A22, A21, S1, S2)
  result$fullHessian <- H
  result
}

# Propagate one first-stage score ----------
.sfa_sel_stack <- function(A11, A22, A21, S1, S2) {
  q <- ncol(S1)
  K <- ncol(S2)
  n <- nrow(S2)
  A <- rbind(cbind(A11, matrix(0, q, K)), cbind(A21, A22))
  scores <- cbind(S1, S2)
  solve_checked <- function(x) {
    if (any(!is.finite(x)) || rcond(x) < 1e-12) {
      stop("Singular two-step sensitivity matrix.")
    }
    solve(x)
  }
  firstV0 <- tryCatch(
    {
      v <- solve_checked(A11)
      v %*% crossprod(S1) %*% t(v)
    },
    error = function(e) matrix(NA_real_, q, q)
  )
  result <- tryCatch(
    {
      inv11 <- solve_checked(A11)
      inv22 <- solve_checked(A22)
      effective <- S2 - S1 %*% t(A21 %*% inv11)
      V <- inv22 %*% crossprod(effective) %*% t(inv22)
      bread <- solve_checked(A)
      joint <- bread %*% crossprod(scores) %*% t(bread)
      list(
        vcov = (V + t(V)) / 2,
        conditional = inv22,
        influenceScores = effective,
        firstVcov = firstV0,
        jointVcov = joint,
        sensitivity = A,
        meat = crossprod(scores),
        crossSensitivity = A21,
        notes = character()
      )
    },
    error = function(e) {
      list(
        vcov = matrix(NA_real_, K, K),
        conditional = matrix(NA_real_, K, K),
        influenceScores = matrix(NA_real_, n, K),
        firstVcov = firstV0,
        sensitivity = A,
        meat = crossprod(scores),
        crossSensitivity = A21,
        notes = paste(
          "Murphy-Topel covariance unavailable:",
          conditionMessage(e)
        )
      )
    }
  )
  result$rawScores <- S2
  result
}

# Construct an ordinary frontier view ----------
.sfa_sel_child <- function(object) {
  child <- object
  child$selectionVersion <- NULL
  K <- object$nParm - 1L
  at <- object$selectedRows
  child$mlParam <- object$mlParam[seq_len(K)]
  child$nParm <- K
  child$invHessian <- object$invHessian[seq_len(K), seq_len(K), drop = FALSE]
  child$dataTable <- object$dataTable[at, , drop = FALSE]
  child$modelData <- child$dataTable
  child$Nobs <- length(at)
  child$.sfacross_cache <- c(list(Yvar = object$y), object$matrices)
  # Selection DE integrates on physical u, unlike the ordinary Weibull/GG
  # transformed DE rule.
  # Do not mislabel these node conventions in reporting.
  child$intRuleUsed <- "selection-prior"
  child$intInfo <- list(rule = "selection-prior")
  class(child) <- "sfacross"
  child
}

# Map all selection families into the shared coefficient ----------
.sfa_sel_report_views <- function(object) {
  views <- .sfa_report_views(.sfa_sel_child(object))
  views[[1L]]$par <- object$mlParam
  views[[1L]]$rows <- object$selectedRows[views[[1L]]$rows]
  attr(views, "remaining") <- object$index$rho
  views
}

# Reuse the fitted probit basis and contrasts ----------
.sfa_sel_selection_design <- function(object, data, response = TRUE) {
  tt <- object$selectionTerms %||%
    attr(stats::model.frame(object$selectionF, object$dataTable), "terms")
  if (!response) {
    tt <- stats::delete.response(tt)
  }
  old <- stats::model.frame(tt, object$dataTable, na.action = stats::na.pass)
  mf <- stats::model.frame(
    tt,
    data,
    na.action = stats::na.pass,
    xlev = stats::.getXlevels(tt, old)
  )
  Z <- stats::model.matrix(tt, mf, contrasts.arg = attr(object$Z, "contrasts"))
  if (
    !identical(colnames(Z), colnames(object$Z)) ||
      !all(.sfa_complete(mf)) ||
      any(!is.finite(Z))
  ) {
    stop("Invalid selection prediction design.", call. = FALSE)
  }
  selected <- integer()
  if (response) {
    d <- as.character(stats::model.response(mf))
    if (any(!d %in% object$selectionLevels)) {
      stop("New selection levels do not match the fit.", call. = FALSE)
    }
    selected <- as.integer(d == object$selectionLevels[2L])
  }
  list(Z = Z, selected = selected)
}

# Rebuild selected prediction designs ----------
.sfa_sel_prediction <- function(object, newData = NULL, unconditional = FALSE) {
  data <- newData %||% object$dataTable
  if (!is.data.frame(data) || !nrow(data)) {
    stop("'newData' must be a nonempty data frame.", call. = FALSE)
  }
  selection <- .sfa_sel_selection_design(object, data, TRUE)
  obj <- object
  obj$dataTable <- data
  obj$modelData <- data
  obj$dataTable$.sfa_selected <- selection$selected
  at <- which(selection$selected == 1L)
  obj$Z <- selection$Z
  obj$Zselected <- selection$Z[at, , drop = FALSE]
  obj$dataTable$PROBIT_PREDICTIONS <- drop(selection$Z %*% object$probitParam)
  if (!length(at)) {
    return(list(object = obj, at = at))
  }
  child <- .sfa_post_matrices(
    .sfa_sel_child(object),
    data[at, , drop = FALSE],
    unconditional = unconditional
  )
  obj$matrices <- child$.sfacross_cache
  obj$matrices$Yvar <- NULL
  if (!unconditional) {
    obj$y <- child$.sfacross_cache$Yvar
  }
  obj$fitWeights <- rep(1, length(at))
  obj$selectedRows <- at
  obj$Nobs <- length(at)
  obj$Ninit <- nrow(data)
  list(object = obj, at = at, child = child)
}

# Extract selection-conditioned inefficiency ----------
.sfa_sel_efficiency <- function(object, newData = NULL, level = .95) {
  .sfa_level(level)
  prep <- .sfa_sel_prediction(object, newData)
  columns <- if (object$logDepVar) {
    c("u", "teJLMS", "teBC", "teBC_reciprocal")
  } else {
    "u"
  }
  out <- as.data.frame(matrix(
    NA_real_,
    nrow(prep$object$dataTable),
    length(columns),
    dimnames = list(rownames(prep$object$dataTable), columns)
  ))
  if (!length(prep$at)) {
    return(out)
  }
  obj <- prep$object
  if (object$intRuleUsed == "csn") {
    r <- .sfa_sel_csn(object$mlParam, obj, derivatives = FALSE, moments = TRUE)
  } else {
    grid <- object$selectionGrid
    if (grid$rule == "sl" && !is.null(newData)) {
      grid <- .sfa_sel_grid(obj, "sl", grid$level)
    }
    b <- .sfa_sel_backend(obj, object$mlParam, grid)
    on.exit(b$free())
    r <- b$evaluate(object$mlParam)
  }
  out$u[prep$at] <- r$mean_u
  if (object$logDepVar) {
    out$teJLMS[prep$at] <- exp(-r$mean_u)
    out$teBC[prep$at] <- r$expu
    out$teBC_reciprocal[prep$at] <- exp(r$log_exp_plus)
  }
  out
}

# Evaluate existing distribution-specific ----------
.sfa_sel_marginal <- function(object, newData = NULL, type = "unconditional") {
  if (type != "unconditional") {
    stop(
      paste0(
        "Selection marginal() supports prior effects only; ",
        "use type = 'unconditional'."
      ),
      call. = FALSE
    )
  }
  prep <- .sfa_sel_prediction(object, newData, unconditional = TRUE)
  if (!length(prep$at)) {
    drivers <- unique(c(
      setdiff(colnames(object$matrices$uHvar), "(Intercept)"),
      setdiff(colnames(object$matrices$muHvar), "(Intercept)")
    ))
    if (!length(drivers)) {
      stop(
        "No non-intercept drivers are available for this effect type.",
        call. = FALSE
      )
    }
    return(as.data.frame(matrix(
      NA_real_,
      nrow(prep$object$dataTable),
      2 * length(drivers),
      dimnames = list(
        rownames(prep$object$dataTable),
        c(paste0("Eu_", drivers), paste0("Vu_", drivers))
      )
    )))
  }
  child <- prep$child
  child$modelData <- child$dataTable
  child$mlParam <- object$mlParam[-object$index$rho]
  value <- marginal.sfacross(child, type = "unconditional")
  out <- as.data.frame(matrix(
    NA_real_,
    nrow(prep$object$dataTable),
    ncol(value),
    dimnames = list(rownames(prep$object$dataTable), names(value))
  ))
  out[prep$at, ] <- value
  out
}

# Resolve a shared or regime-specific switching specification ----------
.sfa_switch_pair <- function(x, name, formula = FALSE) {
  if (formula) {
    if (inherits(x, "formula")) {
      return(rep(list(x), 2L))
    }
    if (
      is.list(x) &&
        length(x) == 2L &&
        all(vapply(x, inherits, logical(1), "formula"))
    ) {
      return(x)
    }
  } else if (length(x) %in% c(1L, 2L)) {
    return(as.list(rep_len(x, 2L)))
  }
  stop(
    name,
    " must be shared or contain two specifications (regime 1, regime 0).",
    call. = FALSE
  )
}

# Fit one selected frontier ----------
.sfa_selection_fit <- function(
  .arguments,
  .call,
  .caller,
  .preparation = NULL,
  .sharedFirst = NULL
) {
  # Bind the public fitting arguments explicitly for readable compiler
  # diagnostics.
  selectionF <- .arguments$selectionF
  frontierF <- .arguments$frontierF
  uhet <- .arguments$uhet
  vhet <- .arguments$vhet
  modelType <- .arguments$modelType
  logDepVar <- .arguments$logDepVar
  data <- .arguments$data
  wscale <- .arguments$wscale
  S <- .arguments$S
  udist <- .arguments$udist
  start <- .arguments$start
  method <- .arguments$method
  simType <- .arguments$simType
  Nsim <- .arguments$Nsim
  prime <- .arguments$prime
  burn <- .arguments$burn
  antithetics <- .arguments$antithetics
  seed <- .arguments$seed
  itermax <- .arguments$itermax
  printInfo <- .arguments$printInfo
  tol <- .arguments$tol
  gradtol <- .arguments$gradtol
  stepmax <- .arguments$stepmax
  qac <- .arguments$qac
  kkt2tol <- .arguments$kkt2tol
  muhet <- .arguments$muhet
  intRule <- .arguments$intRule
  Nodes <- .arguments$Nodes
  deAdaptive <- .arguments$deAdaptive %||% TRUE
  .sfa_logical(deAdaptive, "deAdaptive")
  leap <- .arguments$leap
  optimSequence <- .arguments$optimSequence
  parscale <- .arguments$parscale
  parscale_method <- .arguments$parscale_method
  warn_nonconvergence <- .arguments$warn_nonconvergence
  cl <- .call
  caller <- .caller
  .sfa_logical(logDepVar, "logDepVar")
  .sfa_logical(wscale, "wscale")
  .sfa_logical(printInfo, "printInfo")
  .sfa_logical(antithetics, "antithetics")
  .sfa_logical(warn_nonconvergence, "warn_nonconvergence")
  .sfa_choice(tolower(modelType), "greene10", "modelType")
  S <- .sfa_number(S, "S", -1, 1, integer = TRUE)
  if (!S %in% c(-1, 1)) {
    stop("S must be -1 or 1.", call. = FALSE)
  }
  spec <- .sfacross_family(udist)
  udist <- spec$name
  if (!spec$location && "muhet" %in% names(cl) && length(all.vars(muhet))) {
    stop(
      "muhet is available only for truncated-normal, folded-normal and lognormal inefficiency.",
      call. = FALSE
    )
  }
  tol <- .sfa_number(tol, "tol", 0, strict = TRUE)
  gradtol <- .sfa_number(gradtol, "gradtol", 0, strict = TRUE)
  kkt2tol <- .sfa_number(kkt2tol, "kkt2tol", 0, 1, strict = TRUE)
  if (kkt2tol >= 1) {
    stop("kkt2tol must be below one.", call. = FALSE)
  }
  itermax <- .sfa_number(itermax, "itermax", 1, integer = TRUE)
  seed <- .sfa_number(seed, "seed", 0, .Machine$integer.max, integer = TRUE)
  intRule <- .sfa_choice(
    tolower(intRule),
    c("auto", "csn", "gl", "gh", "gj", "de", "sl"),
    "intRule"
  )
  Nodes <- .sfa_number(
    Nodes,
    "Nodes",
    2,
    if (identical(tolower(intRule), "de")) 10000 else 512,
    integer = TRUE
  )
  rule <- .sfa_sel_rule(udist, tolower(intRule))
  simulation <- .sfa_sel_simulation(
    Nsim,
    simType,
    seed,
    prime,
    burn,
    leap,
    antithetics,
    .warn = rule == "sl"
  )
  Nsim <- simulation$Nsim
  simType <- simulation$simType
  antithetics <- simulation$antithetics
  prime <- simulation$prime
  burn <- simulation$burn
  leap <- simulation$leap
  ctl <- .sfa_sel_control()
  prep <- if (!is.null(.preparation)) {
    .preparation
  } else {
    .sfa_selection_prepare(
      selectionF,
      frontierF,
      uhet,
      vhet,
      data,
      cl,
      caller,
      wscale,
      muhet = if (spec$location) muhet else NULL
    )
  }
  M <- list(Xvar = prep$Xf, uHvar = prep$U, vHvar = prep$V)
  if (spec$location) {
    M$muHvar <- prep$Mu
  }
  M <- M[c("Xvar", if (spec$location) "muHvar", "uHvar", "vHvar")]
  cursor <- 0L
  take <- function(n) {
    out <- cursor + seq_len(n)
    cursor <<- cursor + n
    out
  }
  ix <- list(
    frontier = take(ncol(M$Xvar)),
    location = if (spec$location) take(ncol(M$muHvar)) else integer(),
    scale = take(ncol(M$uHvar)),
    noise = take(ncol(M$vHvar)),
    shape = take(length(spec$shape)),
    rho = take(1L)
  )
  labels <- make.unique(c(.sfa_parameter_names(M, spec, FALSE), "atanh_rho"))
  K <- length(labels)
  at <- which(prep$selected == 1L)
  w <- prep$weights[at]
  if (sum(w > 0) <= K) {
    stop(
      "More positive-weight selected observations than second-stage parameters are required.",
      call. = FALSE
    )
  }
  opt <- c(.arguments$control, list(printInfo = printInfo, seed = seed))
  if (is.null(.sharedFirst)) {
    first_backend <- .sfa_sel_probit_backend(
      prep$Xs,
      prep$selected,
      prep$weights
    )
    opt1 <- opt
    opt1$message_context <- "Selection equation (probit)"
    first_start <- stats::setNames(rep(0, ncol(prep$Xs)), colnames(prep$Xs))
    first_seq <- .sfa_stage_sequence(
      "bfgs",
      itermax,
      NULL,
      NULL,
      NULL,
      length(first_start)
    )
    first_fit <- .sfa_run_stages(first_backend, first_start, first_seq, opt1)
  } else {
    first_fit <- .sharedFirst
  }
  gamma <- first_fit$mlParam
  object <- list(
    call = cl,
    control = .arguments$control,
    optimizerControl = .arguments$control,
    selectionVersion = 2L,
    modelType = "greene10",
    selectionF = prep$selectionF,
    frontierF = prep$frontierF,
    formula = prep$formula,
    selectionIndicator = ".sfa_selected",
    selectionLevels = prep$levels,
    rowIndex = prep$rows,
    dataTable = prep$data,
    modelData = prep$data,
    matrices = M,
    index = ix,
    selectionTerms = attr(prep$selectionFrame, "terms"),
    Z = prep$Xs,
    Zselected = prep$Xs[at, , drop = FALSE],
    y = prep$y,
    selectedRows = at,
    fitWeights = w,
    probitParam = gamma,
    probitObj = first_fit$mleObj,
    probitDiagnostics = first_fit$mleObj$convergenceDiagnostics,
    probitFit = first_fit,
    Ninit = nrow(prep$data),
    selectionNobs = sum(prep$weights > 0),
    Nobs = length(at),
    nParm = K,
    nXvar = ncol(M$Xvar),
    nmuZUvar = if (spec$location) ncol(M$muHvar) else 0L,
    nuZUvar = ncol(M$uHvar),
    nvZVvar = ncol(M$vHvar),
    spec = spec,
    udist = udist,
    S = S,
    scaling = FALSE,
    logDepVar = logDepVar,
    intRuleUsed = rule,
    Nodes = Nodes,
    deAdaptive = deAdaptive,
    intControl = ctl,
    Nsim = Nsim,
    simType = simType,
    seed = seed,
    prime = prime,
    burn = burn,
    leap = leap,
    antithetics = antithetics
  )
  object$dataTable$PROBIT_PREDICTIONS <- drop(prep$Xs %*% gamma)
  object$probitObj$estimate <- gamma
  ols <- stats::lm.wfit(M$Xvar, prep$y, w)
  if (anyNA(ols$coefficients)) {
    stop("The selected frontier design is rank deficient.", call. = FALSE)
  }
  initialization <- list(
    method = if (is.null(start)) {
      "OLS/family-moment initializer"
    } else {
      "user-supplied start"
    },
    notes = character()
  )
  if (is.null(start)) {
    args <- c(
      list(
        olsObj = ols$coefficients,
        epsiRes = ols$residuals[w > 0],
        S = S,
        nXvar = ncol(M$Xvar),
        nmuZUvar = object$nmuZUvar,
        nuZUvar = ncol(M$uHvar),
        nvZVvar = ncol(M$vHvar)
      ),
      lapply(M, function(z) z[w > 0, , drop = FALSE])
    )
    f <- get(spec$start, mode = "function")
    initial <- .sfa_initial_capture(do.call(
      f,
      args[intersect(names(args), names(formals(f)))]
    ))
    initialization$notes <- initial$notes
    if (!is.null(initial$error)) {
      stop("Family initialization failed: ", initial$error, call. = FALSE)
    }
    start <- unname(c(initial$value, 0))
  }
  start <- .sfa_align_start(start, labels)
  object$initialization <- initialization
  .sfa_initial_report(
    initialization$notes,
    printInfo,
    "Selection frontier initialization"
  )
  class(object) <- "sfaselectioncross"
  object$selectionGrid <- .sfa_sel_grid(object, rule)
  backend <- tryCatch(.sfa_sel_backend(object, start), error = function(e) e)
  on.exit(
    if (is.list(backend) && is.function(backend$free)) backend$free(),
    add = TRUE
  )
  if (inherits(backend, "error")) {
    if (ctl$fallback && rule %in% c("csn", "gl", "gh", "gj")) {
      object$selectionGrid <- .sfa_sel_grid(object, "de")
      backend <- .sfa_sel_backend(object, start)
      object$initialization$notes <- c(
        object$initialization$notes,
        paste(rule, "backend unavailable; using DE.")
      )
    } else {
      stop(conditionMessage(backend), call. = FALSE)
    }
  }
  finite <- tryCatch(
    is.finite(backend$ad$value_tot(start)),
    error = function(e) FALSE
  )
  if (
    !finite && backend$grid$rule %in% c("csn", "gl", "gh", "gj") && ctl$fallback
  ) {
    backend$free()
    object$selectionGrid <- .sfa_sel_grid(object, "de")
    backend <- .sfa_sel_backend(object, start)
    object$initialization$notes <- c(
      object$initialization$notes,
      paste(rule, "was unavailable at initialization; using DE.")
    )
  } else if (!finite) {
    stop("The starting selection likelihood is unavailable.", call. = FALSE)
  }
  initial_accuracy <- NULL
  if (ctl$check && backend$grid$rule != "csn") {
    selected <- .sfa_sel_select(object, start, backend, "initial")
    backend <- selected$backend
    initial_accuracy <- selected$accuracy
  }
  sequence <- .sfa_stage_sequence(
    method,
    itermax,
    optimSequence,
    parscale,
    parscale_method,
    K
  )
  opt$message_context <- "Selection frontier"
  all_stages <- list()
  refits <- 0L
  final_accuracy <- NULL
  repeat {
    fit <- tryCatch(
      .sfa_run_stages(backend, start, sequence, opt),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      if (backend$grid$rule == "csn" && ctl$fallback) {
        backend$free()
        backend <- .sfa_sel_backend(object, start, .sfa_sel_grid(object, "de"))
        object$initialization$notes <- c(
          object$initialization$notes,
          paste(
            "CSN optimization failed; restarted with DE:",
            conditionMessage(fit)
          )
        )
        if (ctl$check) {
          selected <- .sfa_sel_select(object, start, backend, "CSN fallback")
          backend <- selected$backend
        }
        next
      }
      stop(conditionMessage(fit), call. = FALSE)
    }
    all_stages <- c(all_stages, fit$optim_stages)
    if (!ctl$final || backend$grid$rule == "csn") {
      final_accuracy <- list(
        passed = if (backend$grid$rule == "csn") TRUE else NA,
        method = backend$grid$rule,
        checked = ctl$final
      )
      break
    }
    previous <- backend$grid
    selected <- .sfa_sel_select(object, fit$mlParam, backend, "final")
    backend <- selected$backend
    final_accuracy <- selected$accuracy
    changed <- !identical(previous, backend$grid)
    if (changed && refits < ctl$max_refits) {
      start <- fit$mlParam
      refits <- refits + 1L
      next
    }
    if (changed) {
      # Never label covariance from an unoptimized finer criterion as curvature
      # of the fitted criterion.
      # Rebuild the actual fitted rule.
      backend$free()
      backend <- .sfa_sel_backend(object, fit$mlParam, previous)
      final_accuracy$passed <- FALSE
    }
    break
  }
  if (identical(final_accuracy$passed, FALSE)) {
    warning(
      paste0(
        "Final selection integration accuracy was not established; ",
        "inspect intInfo$accuracy."
      ),
      call. = FALSE
    )
  }
  object$mlParam <- fit$mlParam
  object$startVal <- fit$startVal
  object$startLoglik <- fit$startLoglik
  object$mlLoglik <- fit$loglik
  object$gradient <- fit$gradient
  object$hessianAD <- fit$hessian
  object$mleObj <- fit$mleObj
  object$convergenceDiagnostics <- fit$mleObj$convergenceDiagnostics
  object$optim_stages <- all_stages
  object$nIter <- fit$mleObj$iterations %||% NA_integer_
  object$optType <- utils::tail(sequence, 1L)[[1L]]$method
  object$optStatus <- fit$mleObj$message %||% "not recorded"
  object$rho <- unname(tanh(object$mlParam[ix$rho]))
  object$selectionGrid <- backend$grid
  object$convergenceDiagnostics$natural_rho_score <- unname(
    object$gradient[ix$rho] / (1 - object$rho^2)
  )
  object$intRuleUsed <- backend$grid$rule
  object$intInfo <- backend$grid$info
  object$intInfo$accuracy <- list(
    enabled = ctl$check || ctl$final,
    control = ctl,
    initial = initial_accuracy,
    final = final_accuracy,
    passed = final_accuracy$passed,
    refits = refits
  )
  first <- .sfa_sel_probit(gamma, prep$Xs, prep$selected, prep$weights)
  cov <- .sfa_sel_covariance(object, backend, object$mlParam, first)
  dimnames(cov$vcov) <- dimnames(cov$conditional) <- list(labels, labels)
  colnames(cov$influenceScores) <- colnames(cov$rawScores) <- labels
  dimnames(cov$firstVcov) <- list(names(gamma), names(gamma))
  joint_names <- c(paste0("selection_", names(gamma)), labels)
  dimnames(cov$sensitivity) <- dimnames(cov$meat) <- list(
    joint_names,
    joint_names
  )
  if (!is.null(cov$jointVcov)) {
    dimnames(cov$jointVcov) <- list(joint_names, joint_names)
  }
  dimnames(cov$crossSensitivity) <- list(labels, names(gamma))
  full_names <- c(labels, paste0("selection_", names(gamma)))
  dimnames(cov$fullHessian) <- list(full_names, full_names)
  object$invHessian <- cov$vcov
  object$conditionalInvHessian <- cov$conditional
  rownames(cov$influenceScores) <- rownames(cov$rawScores) <- rownames(
    object$dataTable
  )
  object$inferenceScores <- cov$influenceScores
  object$gradL_OBS <- cov$rawScores
  object$twoStepInference <- cov
  object$hessianType <- "Murphy-Topel (stacked sandwich)"
  object$firstStageVcov <- cov$firstVcov
  object$inferenceNotes <- c(
    cov$notes,
    if (!isTRUE(first_fit$mleObj$success)) {
      "First-stage checked convergence was not established."
    },
    if (abs(object$rho) > .995) {
      "The correlation is close to its natural boundary; Fisher-scale KKT and Wald results require care."
    }
  )
  object$dataTable$logL_OBS <- 0
  object$dataTable$logL_OBS[at] <- as.numeric(backend$obs_fun(object$mlParam))
  object$dataTable$mlResiduals <- NA_real_
  object$dataTable$mlResiduals[at] <- prep$y -
    drop(M$Xvar %*% object$mlParam[ix$frontier])
  object$dataTable$mlFitted <- NA_real_
  object$dataTable$mlFitted[at] <- drop(M$Xvar %*% object$mlParam[ix$frontier])
  object$jointLoglik <- object$mlLoglik + sum(first$loglik[prep$selected == 0L])
  object$gradientNorm <- sqrt(sum(object$gradient^2))
  object$mlDate <- Sys.time()
  object$ols2stepParam <- ols$coefficients
  object$ols2stepSigmasq <- sum(w * ols$residuals^2) / sum(w)
  object$ols2stepStder <- rep(NA_real_, length(ols$coefficients))
  object$ols2stepLoglik <- NULL
  object$modelInfo <- .sfa_model_info(
    prep$formula,
    prep$frontFrame,
    M,
    names(prep$data)
  )
  object$likelihoodDomain <- .sfa_likelihood_domain(object)
  object
}

# Align both actual regimes, fit one probit ----------
.sfa_switch_fit <- function(args, cl, caller) {
  fields <- c(
    "frontierF",
    "uhet",
    "vhet",
    "muhet",
    "udist",
    "intRule",
    "Nodes",
    "deAdaptive"
  )
  pair <- lapply(fields, function(n) {
    .sfa_switch_pair(
      args[[n]],
      n,
      formula = n %in% c("frontierF", "uhet", "vhet", "muhet")
    )
  })
  names(pair) <- fields
  starts <- if (is.null(args$start)) list(NULL, NULL) else args$start
  if (!is.list(starts) || length(starts) != 2L) {
    stop(
      "A switching start must be NULL or a list of two parameter vectors.",
      call. = FALSE
    )
  }
  make_prep <- function(k, data, call, F, wscale) {
    spec <- .sfacross_family(pair$udist[[k]])
    if (!spec$location && length(all.vars(pair$muhet[[k]]))) {
      stop(
        "muhet contains variables for a regime without a location parameter.",
        call. = FALSE
      )
    }
    .sfa_selection_prepare(
      F,
      pair$frontierF[[k]],
      pair$uhet[[k]],
      pair$vhet[[k]],
      data,
      call,
      caller,
      wscale,
      muhet = if (spec$location) pair$muhet[[k]] else NULL
    )
  }
  p1 <- make_prep(1L, args$data, cl, args$selectionF, FALSE)
  F0 <- p1$selectionF
  F0[[2L]] <- quote(.sfa_switch_selected0)
  dat <- p1$data
  dat$.sfa_switch_selected0 <- 1L - dat$.sfa_selected
  common_call <- cl
  common_call$subset <- NULL
  common_call$weights <- p1$weights
  p0 <- make_prep(2L, dat, common_call, F0, FALSE)
  rows <- p1$rows[p0$rows]
  dat <- p0$data
  dat$.sfa_selected <- 1L - dat$.sfa_switch_selected0
  w <- p0$weights
  .sfa_logical(args$wscale, "wscale")
  if (args$wscale) {
    w <- .sfa_normalize_weights(w)
  }
  common_call$weights <- w
  p1 <- make_prep(1L, dat, common_call, args$selectionF, FALSE)
  p0 <- make_prep(2L, dat, common_call, F0, FALSE)
  if (!identical(p1$rows, p0$rows) || !isTRUE(all.equal(p1$Xs, p0$Xs))) {
    stop(
      "Switching regimes did not produce a common selection design.",
      call. = FALSE
    )
  }
  dat <- p1$data
  fits <- vector("list", 2L)
  for (k in 1:2) {
    a <- args
    for (n in fields) {
      a[[n]] <- pair[[n]][[k]]
    }
    a$modelType <- "greene10"
    a$start <- starts[[k]]
    if (k == 2L && !is.null(a$start)) {
      correlation <- if (is.null(names(a$start))) {
        length(a$start)
      } else {
        match("atanh_rho", names(a$start))
      }
      if (is.na(correlation)) {
        stop("A named regime-0 start must include atanh_rho.", call. = FALSE)
      }
      a$start[correlation] <- -a$start[correlation]
    }
    a$selectionF <- if (k == 1L) args$selectionF else F0
    shared <- NULL
    if (k == 2L) {
      shared <- fits[[1L]]$probitFit
      shared$mlParam <- -shared$mlParam
      shared$gradient <- -shared$gradient
      shared$mleObj$estimate <- shared$mlParam
    }
    message("Observed regime ", if (k == 1L) 1L else 0L)
    fits[[k]] <- .sfa_selection_fit(
      a,
      cl,
      caller,
      if (k == 1L) p1 else p0,
      shared
    )
  }
  .sfa_switch_assemble(fits, dat, rows, args, cl)
}

# Transform regime-0 scores to the original selection convention ----------
.sfa_switch_assemble <- function(fits, data, rows, args, cl) {
  f <- fits[[1L]]
  g <- fits[[2L]]
  K1 <- f$nParm
  K0 <- g$nParm
  K <- K1 + K0
  q <- length(f$probitParam)
  sign0 <- rep(1, K0)
  sign0[g$index$rho] <- -1
  T0 <- diag(sign0)
  A11 <- f$twoStepInference$sensitivity[seq_len(q), seq_len(q), drop = FALSE]
  A22 <- matrix(0, K, K)
  A22[seq_len(K1), seq_len(K1)] <- -f$hessianAD
  A22[K1 + seq_len(K0), K1 + seq_len(K0)] <- T0 %*% (-g$hessianAD) %*% T0
  A21 <- rbind(
    f$twoStepInference$crossSensitivity,
    -T0 %*% g$twoStepInference$crossSensitivity
  )
  S1 <- .sfa_sel_probit(
    f$probitParam,
    f$Z,
    data$.sfa_selected,
    data$weights
  )$scores
  S2 <- cbind(f$gradL_OBS, g$gradL_OBS %*% T0)
  cov <- .sfa_sel_stack(A11, A22, A21, S1, S2)
  p <- c(
    stats::setNames(f$mlParam, paste0("R1_", names(f$mlParam))),
    stats::setNames(g$mlParam * sign0, paste0("R0_", names(g$mlParam)))
  )
  labels <- names(p)
  joint_names <- c(paste0("selection_", names(f$probitParam)), labels)
  dimnames(cov$vcov) <- dimnames(cov$conditional) <- list(labels, labels)
  dimnames(cov$sensitivity) <- dimnames(cov$meat) <- list(
    joint_names,
    joint_names
  )
  if (!is.null(cov$jointVcov)) {
    dimnames(cov$jointVcov) <- list(joint_names, joint_names)
  }
  dimnames(cov$crossSensitivity) <- list(labels, names(f$probitParam))
  dimnames(cov$influenceScores) <- dimnames(cov$rawScores) <- list(
    rownames(data),
    labels
  )
  out <- f
  out$call <- cl
  out$switchingVersion <- 2L
  out$modelType <- "lai15"
  out$componentFits <- fits
  out$frontierF <- lapply(fits, `[[`, "frontierF")
  out$udist <- vapply(fits, `[[`, "", "udist")
  out$mlParam <- p
  out$nParm <- K
  out$index <- list(
    regime = list(seq_len(K1), K1 + seq_len(K0)),
    rho = c(f$index$rho, K1 + g$index$rho)
  )
  out$rho <- stats::setNames(tanh(p[out$index$rho]), c("regime1", "regime0"))
  out$dataTable <- data
  out$dataTable$PROBIT_PREDICTIONS <- drop(f$Z %*% f$probitParam)
  for (n in c("mlResiduals", "mlFitted")) {
    out$dataTable[[n]] <- f$dataTable[[n]]
    at <- g$selectedRows
    out$dataTable[[n]][at] <- g$dataTable[[n]][at]
  }
  out$dataTable$logL_OBS <- f$dataTable$logL_OBS + g$dataTable$logL_OBS
  out$modelData <- out$dataTable
  out$rowIndex <- rows
  out$selectedRows <- seq_len(nrow(data))
  out$Nobs <- out$Ninit <- nrow(data)
  out$selectionNobs <- sum(data$weights > 0)
  out$regimeNobs <- c(
    regime1 = sum(data$.sfa_selected == 1 & data$weights > 0),
    regime0 = sum(data$.sfa_selected == 0 & data$weights > 0)
  )
  out$fitWeights <- data$weights
  out$mlLoglik <- f$mlLoglik + g$mlLoglik
  out$jointLoglik <- out$mlLoglik
  out$gradient <- stats::setNames(c(f$gradient, g$gradient * sign0), labels)
  out$hessianAD <- -A22
  dimnames(out$hessianAD) <- list(labels, labels)
  out$gradientNorm <- sqrt(sum(out$gradient^2))
  out$invHessian <- cov$vcov
  out$conditionalInvHessian <- cov$conditional
  out$inferenceScores <- cov$influenceScores
  out$gradL_OBS <- cov$rawScores
  out$twoStepInference <- cov
  out$inferenceNotes <- unique(c(f$inferenceNotes, g$inferenceNotes, cov$notes))
  check <- fo_check_convergence_r(
    list(
      success = isTRUE(f$mleObj$backend_success) &&
        isTRUE(g$mleObj$backend_success)
    ),
    p,
    out$mlLoglik,
    out$gradient,
    out$hessianAD,
    gradtol = args$gradtol,
    kkt2tol = args$kkt2tol
  )
  out$convergenceDiagnostics <- check$convergenceDiagnostics
  out$mleObj <- check
  out$mleObj$estimate <- p
  out$mleObj$message <- "Two observed regimes fitted conditional on one estimated probit."
  out$optStatus <- out$mleObj$message
  out$nIter <- sum(c(f$nIter, g$nIter))
  out$mleObj$iterations <- out$nIter
  out$optim_stages <- c(f$optim_stages, g$optim_stages)
  out$startVal <- c(f$startVal, g$startVal * sign0)
  out$startLoglik <- f$startLoglik + g$startLoglik
  out$intRuleUsed <- vapply(fits, `[[`, "", "intRuleUsed")
  infos <- lapply(fits, `[[`, "intInfo")
  final_requested <- vapply(
    infos,
    function(i) isTRUE(i$accuracy$control$final),
    logical(1)
  )
  out$intInfo <- list(
    regimes = infos,
    accuracy = list(
      enabled = any(vapply(
        infos,
        function(i) isTRUE(i$accuracy$enabled),
        logical(1)
      )),
      control = list(final = any(final_requested)),
      passed = if (any(final_requested)) {
        all(vapply(
          infos[final_requested],
          function(i) isTRUE(i$accuracy$passed),
          logical(1)
        ))
      } else {
        NA
      }
    )
  )
  out$ols2stepParam <- out$ols2stepStder <- out$ols2stepSigmasq <- NULL
  class(out) <- c("sfaswitchingcross", "sfaselectioncross")
  out$likelihoodDomain <- .sfa_likelihood_domain(out)
  out
}

# Map each observed regime into the shared reporting layout ----------
.sfa_switch_report_views <- function(object) {
  views <- lapply(1:2, function(k) {
    v <- .sfa_sel_report_views(object$componentFits[[k]])[[1L]]
    offset <- if (k == 1L) 0L else object$componentFits[[1L]]$nParm
    v$index <- lapply(v$index, `+`, offset)
    v$par <- object$mlParam
    v$class <- c(1L, 0L)[k]
    v
  })
  attr(views, "remaining") <- object$index$rho
  views
}

# Recreate the complementary selection response ----------
.sfa_switch_data <- function(object, newdata) {
  data <- newdata %||% object$dataTable
  data$.sfa_switch_selected0 <- 1L -
    .sfa_sel_selection_design(object, data, TRUE)$selected
  data
}

# Combine observed-regime posterior moments ----------
.sfa_switch_efficiency <- function(object, newdata = NULL, level = .95) {
  data <- .sfa_switch_data(object, newdata)
  a <- .sfa_sel_efficiency(object$componentFits[[1L]], data, level)
  b <- .sfa_sel_efficiency(object$componentFits[[2L]], data, level)
  at <- which(data$.sfa_switch_selected0 == 1L)
  a[at, ] <- b[at, ]
  a
}

# Report each regime's prior-moment effects ----------
.sfa_switch_marginal <- function(
  object,
  newdata = NULL,
  type = "unconditional"
) {
  data <- .sfa_switch_data(object, newdata)
  parts <- lapply(1:2, function(k) {
    a <- .sfa_sel_marginal(object$componentFits[[k]], data, type)
    names(a) <- paste0(names(a), "_r", c(1L, 0L)[k])
    a
  })
  do.call(cbind, parts)
}

# Require the complete retained-row two-step inference information ----------
.sfa_sel_require_inference <- function(x) {
  .sfa_sel_require_current(x)
  n <- nrow(x$dataTable)
  K <- length(x$mlParam)
  compatible <- function(z, rows, columns) {
    is.matrix(z) &&
      is.numeric(z) &&
      identical(dim(z), c(as.integer(rows), as.integer(columns)))
  }
  if (
    is.null(n) ||
      n < 1L ||
      K < 1L ||
      !compatible(x$conditionalInvHessian, K, K) ||
      !compatible(x$inferenceScores, n, K)
  ) {
    stop(
      paste0(
        "The fitted two-step inference matrices are missing or incompatible; ",
        "refit with sfaselectioncross()."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Require the current selection component information ----------
.sfa_sel_require_current <- function(object) {
  if (
    !identical(object$selectionVersion, 2L) ||
      (!is.null(object$switchingVersion) &&
        !identical(object$switchingVersion, 2L))
  ) {
    stop(
      paste0(
        "This saved selection or switching object lacks the required model information. ",
        "Refit it with sfaselectioncross() before requesting post-estimation results."
      ),
      call. = FALSE
    )
  }
  invisible(object)
}
