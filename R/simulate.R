################################################################################
#
# R functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Simulate modeled responses from fitted frontier models
# Models:   -Cross Sectional & Pooled data Stochastic Frontier Analysis
#           -Finite Mixtures of Stochastic Frontiers
#           -Sample Selection Correction for Stochastic Frontier Model
#           -Endogeneity Correction Stochastic Frontier Analysis
#           -Metafrontier Stochastic Frontier Analysis
#           -Bounded inefficiency Stochastic Frontier Analysis
# Data: Cross sectional data & Pooled data
#-------------------------------------------------------------------------------

#' Simulate modeled responses from fitted frontier models
#'
#' Generate responses with the fitted inefficiency family and model dependence
#' structure, conditional on observed regressors or instruments.
#' @name simulate-frontier
#' @param object A fitted model from a supported frontier estimator.
#' @param nsim Positive number of simulated datasets, default one.
#' @param seed Optional reproducible seed;
#'   a supplied seed preserves the caller's random state.
#'   `NULL` advances the ordinary R random stream.
#' @param ... Unused arguments are rejected.
#'
#' @details
#' Bounded frontiers support pairs and parametric resampling.
#' Fixed bounds remain attached to records, while estimated bound equations
#' are refitted with their trained bases.
#' Parametric draws use the normalized bounded prior.
#' All nineteen single-frontier families and exact-zero mixture branches are
#' supported.
#' Mixture membership is sampled from prior probabilities.
#' For endogenous frontiers, simulate the declared endogenous variables from
#' their reduced forms before generating the outcome.
#' Selection indicators and outcome noise are generated jointly;
#' unselected outcomes are missing in a one-frontier model.
#' All potential frontier covariates must therefore be available for parametric
#' selection/switching simulation, even on currently unobserved regimes.
#' Metafrontiers simulate observed-group responses for Battese or Amsler.
#' The separately fitted Huang group and gap stages do not define a supported
#' joint parametric simulation model.
#' Amsler counterfactual dependence remains a fixed evaluation assumption.
#' Responses are returned on the scale specified by the fitted formula.
#' No inverse transformation is applied.
#'
#' @return A data frame with one response column per simulation and retained
#' row labels.
#' Attribute `simulatedData` contains the complete generated frames, including
#' endogenous variables and selection indicators where applicable.
#'
#' @seealso \code{\link{bootstrapSFA}}, \code{\link{sfacross}}
NULL

#' @rdname simulate-frontier
#' @export
simulate.sfacross <- function(object, nsim = 1L, seed = NULL, ...) {
  .sfa_simulate(object, nsim, seed, ...)
}

#' @rdname simulate-frontier
#' @export
simulate.sfamixturecross <- function(object, nsim = 1L, seed = NULL, ...) {
  .sfa_simulate(object, nsim, seed, ...)
}

#' @rdname simulate-frontier
#' @export
simulate.sfalcmcross <- function(object, nsim = 1L, seed = NULL, ...) {
  .sfa_simulate(object, nsim, seed, ...)
}

#' @rdname simulate-frontier
#' @export
simulate.sfaselectioncross <- function(object, nsim = 1L, seed = NULL, ...) {
  .sfa_simulate(object, nsim, seed, ...)
}

#' @rdname simulate-frontier
#' @export
simulate.sfaendocross <- function(object, nsim = 1L, seed = NULL, ...) {
  .sfa_simulate(object, nsim, seed, ...)
}

#' @rdname simulate-frontier
#' @export
simulate.sfametacross <- function(object, nsim = 1L, seed = NULL, ...) {
  .sfa_simulate(object, nsim, seed, ...)
}
