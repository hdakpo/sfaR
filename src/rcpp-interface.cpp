// Rcpp entry points for the implementations in the src subfolders.
// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(cpp17)]]

#include "include/sfa_native.h"

// Forward to src/distributions/betaexpo_sl.cpp.
// [[Rcpp::export]]
Rcpp::List cbetaexponormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType = "halton",
    int seed = 12345, int prime = 2, int burn = 100, int leap = 0,
    double logShape_min = -20.0, double logShape_max = 20.0,
    double shape_fd_step = 1e-5, bool return_efficiency = false) {
  return sfa_native::cbetaexponormlikeSL_stream_cpp(
      parm, Xvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nuZUvar, nvZVvar, Nsim,
      simType, seed, prime, burn, leap, logShape_min, logShape_max,
      shape_fd_step, return_efficiency);
}

// Forward to src/distributions/birnsaun_sl.cpp.
// [[Rcpp::export]]
Rcpp::List cbirnsaunnormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType = "halton",
    int seed = 12345, int prime = 2, int burn = 100, int leap = 0,
    double logShape_min = -20.0, double logShape_max = 20.0,
    bool return_efficiency = false) {
  return sfa_native::cbirnsaunnormlikeSL_stream_cpp(
      parm, Xvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nuZUvar, nvZVvar, Nsim,
      simType, seed, prime, burn, leap, logShape_min, logShape_max,
      return_efficiency);
}

// Forward to src/distributions/gamma_sl.cpp.
// [[Rcpp::export]]
Rcpp::List cgammanormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType = "halton",
    int seed = 12345, int prime = 2, int burn = 100, int leap = 0,
    double logShape_min = -20.0, double logShape_max = 20.0,
    bool return_efficiency = false) {
  return sfa_native::cgammanormlikeSL_stream_cpp(
      parm, Xvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nuZUvar, nvZVvar, Nsim,
      simType, seed, prime, burn, leap, logShape_min, logShape_max,
      return_efficiency);
}

// Forward to src/distributions/gb2_sl.cpp.
// [[Rcpp::export]]
Rcpp::List cgb2normlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType = "halton",
    int seed = 12345, int prime = 2, int burn = 100, int leap = 0,
    double logShape_min = -20.0, double logShape_max = 20.0,
    double shape_fd_step = 1e-5, bool return_efficiency = false) {
  return sfa_native::cgb2normlikeSL_stream_cpp(
      parm, Xvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nuZUvar, nvZVvar, Nsim,
      simType, seed, prime, burn, leap, logShape_min, logShape_max,
      shape_fd_step, return_efficiency);
}

// Forward to src/distributions/gengamma_sl.cpp.
// [[Rcpp::export]]
Rcpp::List cgengammanormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType = "halton",
    int seed = 12345, int prime = 2, int burn = 100, int leap = 0,
    double logShape_min = -20.0, double logShape_max = 20.0,
    double shape_fd_step = 1e-5, bool return_efficiency = false) {
  return sfa_native::cgengammanormlikeSL_stream_cpp(
      parm, Xvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nuZUvar, nvZVvar, Nsim,
      simType, seed, prime, burn, leap, logShape_min, logShape_max,
      shape_fd_step, return_efficiency);
}

// Forward to src/distributions/invgauss_sl.cpp.
// [[Rcpp::export]]
Rcpp::List cinvgaussnormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType = "halton",
    int seed = 12345, int prime = 2, int burn = 100, int leap = 0,
    double logShape_min = -20.0, double logShape_max = 20.0,
    bool return_efficiency = false) {
  return sfa_native::cinvgaussnormlikeSL_stream_cpp(
      parm, Xvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nuZUvar, nvZVvar, Nsim,
      simType, seed, prime, burn, leap, logShape_min, logShape_max,
      return_efficiency);
}

// Forward to src/distributions/lognormal_sl.cpp.
// [[Rcpp::export]]
Rcpp::List
clognormlikeSL_stream_cpp(Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
                          Rcpp::NumericMatrix muHvar, Rcpp::NumericMatrix uHvar,
                          Rcpp::NumericMatrix vHvar, Rcpp::NumericVector Yvar,
                          double S, Rcpp::NumericVector wHvar, int nXvar,
                          int nmuZUvar, int nuZUvar, int nvZVvar, int Nsim,
                          std::string simType = "halton", int seed = 12345,
                          int prime = 2, int burn = 100, int leap = 0,
                          bool return_efficiency = false) {
  return sfa_native::clognormlikeSL_stream_cpp(
      parm, Xvar, muHvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nmuZUvar,
      nuZUvar, nvZVvar, Nsim, simType, seed, prime, burn, leap,
      return_efficiency);
}

// Forward to src/distributions/nakagami_sl.cpp.
// [[Rcpp::export]]
Rcpp::List cnakagaminormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType = "halton",
    int seed = 12345, int prime = 2, int burn = 100, int leap = 0,
    double logShape_min = -20.0, double logShape_max = 20.0,
    bool return_efficiency = false) {
  return sfa_native::cnakagaminormlikeSL_stream_cpp(
      parm, Xvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nuZUvar, nvZVvar, Nsim,
      simType, seed, prime, burn, leap, logShape_min, logShape_max,
      return_efficiency);
}

// Forward to src/distributions/weibull_sl.cpp.
// [[Rcpp::export]]
Rcpp::List cweibullnormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType = "halton",
    int seed = 12345, int prime = 2, int burn = 100, int leap = 0,
    double logShape_min = -20.0, double logShape_max = 20.0,
    bool return_efficiency = false) {
  return sfa_native::cweibullnormlikeSL_stream_cpp(
      parm, Xvar, uHvar, vHvar, Yvar, S, wHvar, nXvar, nuZUvar, nvZVvar, Nsim,
      simType, seed, prime, burn, leap, logShape_min, logShape_max,
      return_efficiency);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_hermite_rule(int n, std::string variant = "physicists",
                              bool return_log = false, bool reduced = false,
                              double cutoff = 745.0) {
  return sfa_native::gauss_hermite_rule(n, variant, return_log, reduced,
                                        cutoff);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_hermite(int n) { return sfa_native::gauss_hermite(n); }

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_laguerre_rule(int n, double alpha = 0.0,
                               bool normalized = false, bool return_log = false,
                               bool reduced = false, double cutoff = 745.0) {
  return sfa_native::gauss_laguerre_rule(n, alpha, normalized, return_log,
                                         reduced, cutoff);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_laguerre(int n, double alpha = 0.0) {
  return sfa_native::gauss_laguerre(n, alpha);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_laguerre_deriv(int n, double alpha = 0.0) {
  return sfa_native::gauss_laguerre_deriv(n, alpha);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_jacobi_rule(int n, double alpha, double beta,
                             bool normalized = false, bool return_log = false,
                             bool reduced = false, double cutoff = 745.0) {
  return sfa_native::gauss_jacobi_rule(n, alpha, beta, normalized, return_log,
                                       reduced, cutoff);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_jacobi(int n, double alpha, double beta) {
  return sfa_native::gauss_jacobi(n, alpha, beta);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_jacobi_deriv(int n, double alpha, double beta) {
  return sfa_native::gauss_jacobi_deriv(n, alpha, beta);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List gauss_legendre(int n, bool normalized = false,
                          bool return_log = false, bool reduced = false,
                          double cutoff = 745.0) {
  return sfa_native::gauss_legendre(n, normalized, return_log, reduced, cutoff);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List de_expsinh_nodes_log(int M = 60, double h = 0.10,
                                double logt_min = -745.0,
                                double logt_max = 500.0) {
  return sfa_native::de_expsinh_nodes_log(M, h, logt_min, logt_max);
}

// Forward to src/numerics/gquad.cpp.
// [[Rcpp::export]]
Rcpp::List de_tanhsinh01_nodes_log(int M = 60, double h = 0.10) {
  return sfa_native::de_tanhsinh01_nodes_log(M, h);
}

// Forward to src/optimizers/opt_cg_descent.cpp.
// [[Rcpp::export]]
Rcpp::List cg_descent_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                          Rcpp::Nullable<Rcpp::Function> gr = R_NilValue,
                          Rcpp::Nullable<Rcpp::Function> fg = R_NilValue,
                          bool maximize = false,
                          Rcpp::Nullable<Rcpp::List> control = R_NilValue) {
  return sfa_native::cg_descent_cpp(start, fn, gr, fg, maximize, control);
}

// Forward to src/optimizers/opt_cmaes.cpp.
// [[Rcpp::export]]
Rcpp::List cmaes_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                     bool maximize = false,
                     Rcpp::Nullable<Rcpp::List> control = R_NilValue) {
  return sfa_native::cmaes_cpp(start, fn, maximize, control);
}

// Forward to src/optimizers/opt_newton_cg.cpp.
// [[Rcpp::export]]
Rcpp::List newton_cg_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                         Rcpp::Nullable<Rcpp::Function> gr,
                         Rcpp::Nullable<Rcpp::Function> hess,
                         bool maximize = false,
                         Rcpp::Nullable<Rcpp::List> control = R_NilValue) {
  return sfa_native::newton_cg_cpp(start, fn, gr, hess, maximize, control);
}

// Forward to src/optimizers/opt_subplex.cpp.
// [[Rcpp::export]]
Rcpp::List subplex_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                       bool maximize = false,
                       Rcpp::Nullable<Rcpp::List> control = R_NilValue) {
  return sfa_native::subplex_cpp(start, fn, maximize, control);
}

// Forward to src/optimizers/opt_trust.cpp.
// [[Rcpp::export]]
Rcpp::List trust_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                     Rcpp::Nullable<Rcpp::Function> gr,
                     Rcpp::Nullable<Rcpp::Function> hess, bool maximize = false,
                     Rcpp::Nullable<Rcpp::List> control = R_NilValue) {
  return sfa_native::trust_cpp(start, fn, gr, hess, maximize, control);
}

// Forward to src/numerics/pcf_hybrid_Rcpp.cpp.
// [[Rcpp::export]]
Rcpp::DataFrame pcf_logD_value_hybrid_cpp(Rcpp::NumericVector nu,
                                          Rcpp::NumericVector x,
                                          double panel_width = 0.75,
                                          double tail_log_drop = 50.0,
                                          int series_terms = 32) {
  return sfa_native::pcf_logD_value_hybrid_cpp(nu, x, panel_width,
                                               tail_log_drop, series_terms);
}

// Forward to src/numerics/pcf_hybrid_Rcpp.cpp.
// [[Rcpp::export]]
Rcpp::DataFrame pcf_logD_grad_hybrid_cpp(Rcpp::NumericVector nu,
                                         Rcpp::NumericVector x,
                                         double panel_width = 0.75,
                                         double tail_log_drop = 50.0,
                                         int series_terms = 32) {
  return sfa_native::pcf_logD_grad_hybrid_cpp(nu, x, panel_width, tail_log_drop,
                                              series_terms);
}

// Forward to src/numerics/pcf_hybrid_Rcpp.cpp.
// [[Rcpp::export]]
Rcpp::DataFrame pcf_logD_hess_hybrid_cpp(Rcpp::NumericVector nu,
                                         Rcpp::NumericVector x,
                                         double panel_width = 0.75,
                                         double tail_log_drop = 50.0,
                                         int series_terms = 32) {
  return sfa_native::pcf_logD_hess_hybrid_cpp(nu, x, panel_width, tail_log_drop,
                                              series_terms);
}

// Forward to src/numerics/pcf_hybrid_Rcpp.cpp.
// [[Rcpp::export]]
Rcpp::List pcf_logU_likelihood_hybrid_cpp(double log_p, Rcpp::NumericVector x,
                                          int deriv_level = 1,
                                          double panel_width = 0.75,
                                          double tail_log_drop = 50.0,
                                          int series_terms = 32) {
  return sfa_native::pcf_logU_likelihood_hybrid_cpp(
      log_p, x, deriv_level, panel_width, tail_log_drop, series_terms);
}

// Forward to src/numerics/pcf_hybrid_Rcpp.cpp.
// [[Rcpp::export]]
Rcpp::List pcf_centered_likelihood_cpp(double log_p, Rcpp::NumericVector z,
                                       Rcpp::NumericVector q,
                                       Rcpp::NumericVector d,
                                       bool gradient = true) {
  return sfa_native::pcf_centered_likelihood_cpp(log_p, z, q, d, gradient);
}
