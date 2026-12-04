#ifndef SFAR_NATIVE_INTERFACE_H
#define SFAR_NATIVE_INTERFACE_H

// Private declarations shared by the Rcpp wrappers and native implementations.
// R defaults and documentation belong to src/rcpp-interface.cpp.
#include <Rcpp.h>
#include <string>

namespace sfa_native {

// src/distributions/betaexpo_sl.cpp
Rcpp::List cbetaexponormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    double shape_fd_step, bool return_efficiency);

// src/distributions/birnsaun_sl.cpp
Rcpp::List cbirnsaunnormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency);

// src/distributions/gamma_sl.cpp
Rcpp::List cgammanormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency);

// src/distributions/gb2_sl.cpp
Rcpp::List cgb2normlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    double shape_fd_step, bool return_efficiency);

// src/distributions/gengamma_sl.cpp
Rcpp::List cgengammanormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    double shape_fd_step, bool return_efficiency);

// src/distributions/invgauss_sl.cpp
Rcpp::List cinvgaussnormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency);

// src/distributions/lognormal_sl.cpp
Rcpp::List
clognormlikeSL_stream_cpp(Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
                          Rcpp::NumericMatrix muHvar, Rcpp::NumericMatrix uHvar,
                          Rcpp::NumericMatrix vHvar, Rcpp::NumericVector Yvar,
                          double S, Rcpp::NumericVector wHvar, int nXvar,
                          int nmuZUvar, int nuZUvar, int nvZVvar, int Nsim,
                          std::string simType, int seed, int prime, int burn,
                          int leap, bool return_efficiency);

// src/distributions/nakagami_sl.cpp
Rcpp::List cnakagaminormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency);

// src/distributions/weibull_sl.cpp
Rcpp::List cweibullnormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency);

// src/numerics/gquad.cpp
Rcpp::List gauss_hermite_rule(int n, std::string variant, bool return_log,
                              bool reduced, double cutoff);

// src/numerics/gquad.cpp
Rcpp::List gauss_hermite(int n);

// src/numerics/gquad.cpp
Rcpp::List gauss_laguerre_rule(int n, double alpha, bool normalized,
                               bool return_log, bool reduced, double cutoff);

// src/numerics/gquad.cpp
Rcpp::List gauss_laguerre(int n, double alpha);

// src/numerics/gquad.cpp
Rcpp::List gauss_laguerre_deriv(int n, double alpha);

// src/numerics/gquad.cpp
Rcpp::List gauss_jacobi_rule(int n, double alpha, double beta, bool normalized,
                             bool return_log, bool reduced, double cutoff);

// src/numerics/gquad.cpp
Rcpp::List gauss_jacobi(int n, double alpha, double beta);

// src/numerics/gquad.cpp
Rcpp::List gauss_jacobi_deriv(int n, double alpha, double beta);

// src/numerics/gquad.cpp
Rcpp::List gauss_legendre(int n, bool normalized, bool return_log, bool reduced,
                          double cutoff);

// src/numerics/gquad.cpp
Rcpp::List de_expsinh_nodes_log(int M, double h, double logt_min,
                                double logt_max);

// src/numerics/gquad.cpp
Rcpp::List de_tanhsinh01_nodes_log(int M, double h);

// src/optimizers/opt_cg_descent.cpp
Rcpp::List cg_descent_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                          Rcpp::Nullable<Rcpp::Function> gr,
                          Rcpp::Nullable<Rcpp::Function> fg, bool maximize,
                          Rcpp::Nullable<Rcpp::List> control);

// src/optimizers/opt_cmaes.cpp
Rcpp::List cmaes_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                     bool maximize, Rcpp::Nullable<Rcpp::List> control);

// src/optimizers/opt_newton_cg.cpp
Rcpp::List newton_cg_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                         Rcpp::Nullable<Rcpp::Function> gr,
                         Rcpp::Nullable<Rcpp::Function> hess, bool maximize,
                         Rcpp::Nullable<Rcpp::List> control);

// src/optimizers/opt_subplex.cpp
Rcpp::List subplex_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                       bool maximize, Rcpp::Nullable<Rcpp::List> control);

// src/optimizers/opt_trust.cpp
Rcpp::List trust_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                     Rcpp::Nullable<Rcpp::Function> gr,
                     Rcpp::Nullable<Rcpp::Function> hess, bool maximize,
                     Rcpp::Nullable<Rcpp::List> control);

// src/numerics/pcf_hybrid_Rcpp.cpp
Rcpp::DataFrame pcf_logD_value_hybrid_cpp(Rcpp::NumericVector nu,
                                          Rcpp::NumericVector x,
                                          double panel_width,
                                          double tail_log_drop,
                                          int series_terms);

// src/numerics/pcf_hybrid_Rcpp.cpp
Rcpp::DataFrame pcf_logD_grad_hybrid_cpp(Rcpp::NumericVector nu,
                                         Rcpp::NumericVector x,
                                         double panel_width,
                                         double tail_log_drop,
                                         int series_terms);

// src/numerics/pcf_hybrid_Rcpp.cpp
Rcpp::DataFrame pcf_logD_hess_hybrid_cpp(Rcpp::NumericVector nu,
                                         Rcpp::NumericVector x,
                                         double panel_width,
                                         double tail_log_drop,
                                         int series_terms);

// src/numerics/pcf_hybrid_Rcpp.cpp
Rcpp::List pcf_logU_likelihood_hybrid_cpp(double log_p, Rcpp::NumericVector x,
                                          int deriv_level, double panel_width,
                                          double tail_log_drop,
                                          int series_terms);

// src/numerics/pcf_hybrid_Rcpp.cpp
Rcpp::List pcf_centered_likelihood_cpp(double log_p, Rcpp::NumericVector z,
                                       Rcpp::NumericVector q,
                                       Rcpp::NumericVector d, bool gradient);

} // namespace sfa_native

#endif
