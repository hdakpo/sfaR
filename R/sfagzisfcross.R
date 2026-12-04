################################################################################
#                                                                              #
# R functions for the sfaR package                                             #
#                                                                              #
################################################################################

#------------------------------------------------------------------------------#
# Model: Generalized Zero-Inefficiency Stochastic Frontier Analysis            #
# Data: Cross sectional data & Pooled data                                     #
#------------------------------------------------------------------------------#

#' @rdname sfamixturecross
#' @name sfamixturecross
#' @export
sfagzisfcross <- function(
    formula,
    uhet = ~1,
    vhet = ~1,
    thet = ~1,
    logDepVar = TRUE,
    data = NULL,
    subset,
    weights,
    wscale = TRUE,
    S = 1L,
    udist = "hnormal",
    gzisfClasses = NULL,
    linkF = "logit",
    start = NULL,
    whichStart = 1L,
    initAlg = "nm",
    initIter = 100L,
    method = "bfgs",
    hessianType = 1L,
    itermax = 2000L,
    printInfo = FALSE,
    muhet = ~1,
    scaling = FALSE,
    intRule = "auto",
    Nodes = 64L,
    simType = "halton",
    Nsim = 256L,
    prime = 2L,
    burn = 10L,
    leap = 0L,
    antithetics = FALSE,
    seed = 12345L,
    nStarts = 5L,
    startJitter = .15,
    startList = NULL,
    optimSequence = NULL,
    randStart = NULL,
    deAdaptive = TRUE,
  control = list(),
  ...
) {
  .sfa_control_bind(control, list(...), environment(), "mixture",
    print_supplied = !missing(printInfo))

    .sfa_structured_dispatch(
        match.call(),
        parent.frame(),
        environment(),
        "gzisf"
    )
}
