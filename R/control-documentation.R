################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Control options for numerical optimization of stochastic frontier models
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Numerical estimation controls for stochastic frontier models
#'
#' Main frontier fitters accept `control = list()` for numerical tuning.
#' Model formulas, distributions, integration settings, `method`, `itermax`,
#' `optimSequence`, `start` and `printInfo` remain explicit fitting arguments.
#' Each fitter validates exact field names before optimization starts.
#'
#' @details
#' The common fields are:
#' \describe{
#' \item{`tol`}{Optimizer stopping tolerance, default `1e-10`.
#'   The adapter translates this value to the selected backend's controls.
#'   Different backend stopping rules need not have identical meanings.}
#' \item{`gradtol`}{Final projected-score KKT1 tolerance, default `1e-6`.
#'   Backend success alone does not establish KKT1.}
#' \item{`kkt2tol`}{Relative curvature tolerance for the strict KKT2 check,
#'   default `sqrt(.Machine$double.eps)`.
#'   Feasible directions and active parameter bounds are included.}
#' \item{`parscale`}{Positive finite scaling vector, or `NULL`.
#'   A supplied vector takes precedence over automatic parameter scaling.
#'   Its length must match the fitted parameter layout where required.}
#' \item{`parscale_method`}{Automatic scaling rule, or `NULL` to use the
#'   framework default.
#'   Choices are `"none"`, `"start_abs"`, `"start_abs_raw"`, `"grad_abs"`,
#'   `"inv_gradient"`, `"hessian_diag"`, `"hybrid"`, `"hybrid_hessian"` and
#'   `"hybrid_full"`.
#'   Endogeneity defaults explicitly to `"hybrid"`.
#'   See the scaling discussion in \code{\link{sfacross}}.}
#' \item{`stepmax`}{UC-MINF initial maximum step, default `0.1`.}
#' \item{`qac`}{Newton step correction: `"marquardt"` (default) or
#'   `"stephalving"`.}
#' \item{`nm_beta`}{Nelder-Mead contraction coefficient, default `0.2`.}
#' \item{`cmaes_lambda`, `cmaes_sigma`}{CMA-ES population size, default `NULL`
#'   for the adapter's choice, and initial step size, default `0.1`.}
#' \item{`ucminf_invH`}{UC-MINF initialization: `"identity"` (default) or
#'   `"start_hessian"`.}
#' \item{`ipopt_linsolver`}{Optional IPOPT linear solver name, default `NULL`.
#'   Selection retains its existing default `"mumps"`.}
#' \item{`warn_nonconvergence`}{Whether to issue final convergence warnings,
#'   default `TRUE`.
#'   Diagnostic results are retained when warnings are disabled.
#'   The existing policy for backend success with only a failed score check
#'   remains unchanged.}
#' }
#'
#' Ordinary and mixture fitters additionally accept `log_mu_bounds` and
#' `log_P_bounds`, each defaulting to `c(-20, 20)`.
#' These are numerical limits for the log Nakagami and Gamma shapes.
#' They retain their existing family-specific meaning.
#' PCF checks these limits before entering the AD objective or derivatives.
#' An out-of-range trial is rejected without constructing a quadrature grid.
#' Endogeneity additionally accepts `warmStart = TRUE`, controlling the
#' conditional pilot when joint-ML starting values are generated automatically.
#' Its existing optimizer-only `control$seed` override remains supported;
#' otherwise optimization uses the explicit fitting seed.
#' The simulation seed continues to be supplied through the explicit `seed`.
#'
#' Global controls supply defaults to each optimizer stage.
#' Stage-specific backend settings in `optimSequence[[j]]$control` take
#' precedence for that stage.
#' A stage's `parscale` or `parscale_method` overrides the global setting.
#' Stage `method` and `iterlim` govern execution when a sequence is supplied.
#' Final reported KKT checks always use the common `gradtol` and `kkt2tol`.
#' Backend-specific controls belong to the relevant stage rather than the
#' common list.
#'
#' Metafrontiers merge common `control` settings with
#' `groupControl[[g]]$control` and `metaControl$fitControl$control`.
#' Distribution batches merge them with `familyControl[[d]]$control`.
#' Only fields supplied in an override replace inherited fields.
#' Explicit `NULL` can reset a nullable setting such as `parscale`.
#' Battese solver controls and Amsler counterfactual simulation controls remain
#' separate approach-specific settings.
#'
#' @section Compatibility and refitting:
#' Older named numerical arguments are accepted through `...` with a migration
#' warning.
#' Conflicting values supplied both directly and inside `control` are errors.
#' Equal duplicates are accepted with a migration warning.
#' Older endogeneity `control$printInfo` is translated to explicit `printInfo`.
#' Unknown or unnamed fields are rejected rather than ignored.
#' Numerical arguments in old positional calls should be rewritten by name.
#'
#' Fitted objects store resolved settings in `optimizerControl` and in their
#' refitting specification.
#' Bootstrap refits retain those settings, disable routine traces and
#' convergence warnings, and merge requested partial overrides field by field.
#' Existing integration recipes remain independent of optimizer controls.
#'
#' @name sfaR-control
#' @seealso \code{\link{sfacross}}, \code{\link{sfalcmcross}},
#'   \code{\link{sfaselectioncross}}, \code{\link{sfaendocross}},
#'   \code{\link{sfametacross}}, \code{\link{sfacrossMany}}
NULL
