################################################################################
#
# R internal functions for the sfaR package
#
################################################################################

#-------------------------------------------------------------------------------
# Function to create AD object passing to each optimization routine
#-------------------------------------------------------------------------------

# Create TMB AD Functions for sfaR ----------
sfaMakeAD <- function(datList, paraVal, ADREPORT = FALSE, dll = "sfaTMB") {
  # Create TMB objects
  obj_tot <- tryCatch(
    {
      TMB::MakeADFun(
        data = datList,
        parameters = list(parm = paraVal),
        ADreport = ADREPORT,
        DLL = dll,
        silent = TRUE
      )
    },
    error = function(e) {
      stop("Failed to create TMB object for total log-likelihood: ", e$message)
    }
  )
  # Track current parameters
  current_par <- paraVal
  # Helper function to keep parameters synchronized
  update_pars <- function(par) {
    if (!is.null(par) && !identical(par, current_par)) {
      obj_tot$par <<- par
      current_par <<- par
    }
  }
  out <- list(
    # Current parameter vector
    par = function() {
      current_par
    },
    # Objective values
    value_tot = function(par = NULL) {
      update_pars(par)
      obj_tot$fn(obj_tot$par)
    },
    # Gradient values
    grad_tot = function(par = NULL) {
      update_pars(par)
      obj_tot$gr(obj_tot$par)
    },
    # Potential report
    report = function(par = NULL) {
      update_pars(par)
      obj_tot$report(obj_tot$par)
    },
    # TMB objects access
    obj_tot = obj_tot
  )
  # no hessian return when using ADREPORT
  if (!ADREPORT) {
    out$hess <- function(par = NULL) {
      update_pars(par)
      obj_tot$he(obj_tot$par)
    }
  }
  out
}
