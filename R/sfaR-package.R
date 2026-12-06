################################################################################
#
# sfaR package doc
#
################################################################################

#-------------------------------------------------------------------------------
# sfaR package overview
# Models:   -Cross sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample selection correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bootstrapped inference for Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Stochastic frontier analysis routines
#'
#' Estimate stochastic frontiers for cross-sectional data and pooled
#' observations, with nineteen inefficiency distributions.
#' The package includes ordinary frontiers, finite mixtures, sample-selection
#' and switching models, bounded inefficiency, endogenous frontiers and
#' known-group metafrontiers.
#' Likelihood and prediction derivatives use automatic differentiation through
#' \CRANpkg{TMB} where available.
#' Shared optimizer interfaces provide gradient-based and derivative-free
#' algorithms.
#'
#'
#' @name sfaR-package
#' @encoding UTF-8
#' @aliases sfaR
#'
#' @section Single-frontier models:
#' \code{\link{sfacross}} supports nineteen inefficiency distributions,
#' heterogeneous location and scale equations where applicable, and
#' truncated-normal scaling.
#' Likelihood evaluation uses analytic formulas, quadrature or simulation
#' according to the family.
#' Its help page describes integration defaults, available optimizers and
#' numerical checks.
#'
#' @section Mixture models:
#' \code{\link{sfalcmcross}} fits two to ten latent classes, each with its own
#' frontier and inefficiency distribution.
#' Membership probabilities use a multinomial logit.
#' Structured ZISF, MISF, CNSF and GZISF models share selected coefficients or
#' add an exact-zero inefficiency component.
#' \code{\link{sfanlccross}} nests continuous and exact-zero inefficiency
#' branches within one to ten technologies.
#' All of these models inherit from `sfamixturecross` and share reporting and
#' prediction methods.
#' See \code{\link{sfamixturecross}} for the model restrictions and examples.
#'
#' @section Bounded inefficiency:
#' \code{\link{sfabiecross}} fits a bounded prior by conditioning any of the
#' nineteen parent laws on a fixed or covariate-dependent upper bound.
#' Bounds, parent-law parameters and reporting targets have distinct meanings;
#' see its help page for the identification and inference restrictions.
#'
#' @section Endogenous frontiers and metafrontiers:
#' \code{\link{sfaendocross}} handles continuous endogenous regressors by joint
#' maximum likelihood or two-step control-function estimation.
#' \code{\link{sfametacross}} compares observed group technologies using the
#' Battese et al. (2004), Huang et al. (2014) or Amsler et al. (2017) approach.
#' Both interfaces allow all nineteen inefficiency distributions, subject to
#' their model-specific assumptions.
#'
#' @section Sample-selection models:
#' \code{\link{sfaselectioncross}} implements a two-stage selection frontier
#' with any of the nineteen inefficiency distributions and correlated normal
#' noise.
#' `modelType` selects one observed frontier (`"greene10"`) or two observed
#' regimes (`"lai15"`);
#' both use a shared first-stage probit and two-step covariance propagation.
#' Integration controls are assembled internally from the public node and
#' simulation settings.
#'
#' @section Post-estimation and comparison:
#' Use \code{\link{summary}} for estimates and diagnostics,
#' \code{\link{efficiencies}} for conditional inefficiency predictions, and
#' \code{\link{marginal}} or \code{\link{partialEffects}} for supported
#' covariate effects.
#' Original-variable partial effects are not currently supplied for selection
#' or switching fits.
#' \code{\link{bootstrapSFA}} collects sampling uncertainty for coefficients and
#' selected fitted quantities.
#' For ordinary single frontiers, \code{\link{resettestSFA}} checks added
#' frontier powers, \code{\link{lrtestSFA}} compares nested specifications,
#' and \code{\link{vuongtestSFA}} compares distinguishable likelihoods.
#' \code{\link{influence.sfacross}} provides exact deletion influence and
#' pseudo-Cook distances.
#' \code{\link{sfacrossMany}} fits several inefficiency distributions on a
#' common sample for comparison with \code{\link{ic}}.
#'
#' All models treat pooled observations as independent.
#' The presence of repeated observations in some example datasets does not imply
#' a panel-effects specification.
#'
#' @seealso \code{\link{sfacross}}, \code{\link{sfalcmcross}},
#' \code{\link{sfaselectioncross}}
#' @section Bug reports and suggestions:
#' Report bugs or suggestions at \url{https://github.com/hdakpo/sfaR/issues}
#'
#' @author K Hervé Dakpo, Yann Desjeux, Arne Henningsen and Laure Latruffe
#'
#' @importFrom stats coefficients dnorm lm.wfit model.frame
#' @importFrom stats model.matrix model.response
#' @importFrom stats pnorm qnorm delete.response fitted
#' @importFrom stats logLik residuals terms vcov formula
#' @importFrom stats integrate runif model.weights nobs
#' @importFrom stats na.pass printCoefmat pt qt na.omit median
#' @importFrom stats pchisq qchisq uniroot complete.cases optim rnorm setNames
#' @importFrom stats weighted.mean var lm nlminb plogis dcauchy pcauchy
#' @importFrom stats cooks.distance influence simulate confint
#' @importFrom utils head tail modifyList capture.output
#' @importFrom methods as new
#' @importFrom Formula as.Formula Formula
#' @importFrom maxLik maxLik maxBFGS maxNR maxNM
#' @importFrom ucminf ucminf
#' @importFrom sandwich bread estfun
#' @importFrom plm pdata.frame index
#' @importFrom texreg extract createTexreg
#' @importFrom mnorm pmnorm
#' @importFrom Rcpp evalCpp
#' @useDynLib sfaR, .registration = TRUE
#' @useDynLib sfaTMB, .registration = TRUE
NULL
