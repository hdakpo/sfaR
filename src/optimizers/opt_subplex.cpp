// Subplex derivative-free optimization for Rcpp.
// This file exposes a Subplex optimizer through a direct Rcpp interface.
// Subplex is a derivative-free method based on decomposed Nelder-Mead simplex
// searches.
// The package-internal direct API follows the package-wide convention `start`,
// `fn`, `maximize`, and `control`;
// gradients and Hessians
//  are reported as NULL in the standardized result.
// Copyright (C) 2026 K. Herve Dakpo
// SPDX-License-Identifier: GPL-3.0-or-later

// Rcpp adaptation of Tom Rowan's SUBPLEX algorithm.
// The algorithm is due to Tom Rowan, Oak Ridge National Laboratory, and was
// originally distributed as Fortran source through Netlib/OPT.
// This C++ implementation follows the structure of Rowan's original routines
// subplx, simplx, partx, setstp, start, order, calcc, newpt, and dist.
// Rowan, T. (1990).
// Functional stability analysis of numerical algorithms.
// Unpublished doctoral dissertation, University of Texas at Austin.
// https://www.netlib.org/opt/subplex.tgz

#include "../include/sfa_native.h"
#include "opt_subplex_core.h"
#include "optimizer_common.h"

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>

namespace {

// Extract a scalar objective returned by an R callback.
// This helper is deliberately non-throwing when stop_on_bad_fn is false because
// derivative-free optimizers commonly probe invalid parameter regions.
// Invalid values are converted to NaN;
// the Subplex core then converts non- finite values to its internal bad_value
// with the correct minimization/maximization orientation.
double extract_objective_value_or_nan(SEXP value, bool stop_on_bad_fn,
                                      int &bad_fn_count,
                                      std::string &bad_fn_message) {
  if (Rf_isNull(value)) {
    ++bad_fn_count;
    bad_fn_message = "fn() returned NULL";
    if (stop_on_bad_fn)
      Rcpp::stop("%s", bad_fn_message.c_str());
    return std::numeric_limits<double>::quiet_NaN();
  }

  Rcpp::NumericVector x;
  try {
    x = Rcpp::as<Rcpp::NumericVector>(value);
  } catch (const std::exception &ex) {
    ++bad_fn_count;
    bad_fn_message =
        std::string("fn() did not return a numeric value: ") + ex.what();
    if (stop_on_bad_fn)
      Rcpp::stop("%s", bad_fn_message.c_str());
    return std::numeric_limits<double>::quiet_NaN();
  }

  if (x.size() != 1) {
    ++bad_fn_count;
    bad_fn_message = "fn() must return a numeric scalar";
    if (stop_on_bad_fn)
      Rcpp::stop("%s", bad_fn_message.c_str());
    return std::numeric_limits<double>::quiet_NaN();
  }

  if (!R_finite(x[0])) {
    ++bad_fn_count;
    bad_fn_message = "fn() must return a finite numeric scalar";
    if (stop_on_bad_fn)
      Rcpp::stop("%s", bad_fn_message.c_str());
    return std::numeric_limits<double>::quiet_NaN();
  }

  return x[0];
}

std::vector<double> numeric_to_std_vector(const Rcpp::NumericVector &x) {
  std::vector<double> out(static_cast<std::size_t>(x.size()));
  for (R_xlen_t i = 0; i < x.size(); ++i)
    out[static_cast<std::size_t>(i)] = x[i];
  return out;
}

int convergence_from_iflag(int iflag) {
  // Map raw Subplex status codes to package-wide convergence codes.
  // Raw iflag is still returned separately so callers can inspect the original
  // Subplex stopping reason.
  switch (iflag) {
  case 0:
    return 0; // parameter tolerance satisfied
  case 2:
    return 0; // target objective value fstop reached
  case -1:
    return 1; // maximum evaluations / iterations reached
  case 1:
    return 3; // limit of machine precision reached
  case 3:
    return 4; // objective-improvement stagnation reached
  case -2:
    return 7; // invalid input
  default:
    return 11; // internal numerical failure / unknown status
  }
}

bool success_from_iflag(int iflag) {
  // Treat numerical stopping criteria and target-value stopping as successful
  // completions.
  // Resource limits, invalid input, and unknown failures are not successful.
  return iflag == 0 || iflag == 1 || iflag == 2 || iflag == 3;
}

Rcpp::DataFrame
make_trace_dataframe(const std::vector<frontieropt::subplex::TraceRow> &trace) {
  const R_xlen_t n = static_cast<R_xlen_t>(trace.size());
  Rcpp::IntegerVector outer_iter(n);
  Rcpp::IntegerVector nfe(n);
  Rcpp::NumericVector value(n);
  Rcpp::NumericVector step_criterion(n);
  Rcpp::IntegerVector status(n);

  for (R_xlen_t i = 0; i < n; ++i) {
    outer_iter[i] = trace[static_cast<std::size_t>(i)].outer_iter;
    nfe[i] = trace[static_cast<std::size_t>(i)].nfe;
    value[i] = trace[static_cast<std::size_t>(i)].value;
    step_criterion[i] = trace[static_cast<std::size_t>(i)].step_criterion;
    status[i] = trace[static_cast<std::size_t>(i)].status;
  }

  return Rcpp::DataFrame::create(Rcpp::_["outer_iter"] = outer_iter,
                                 Rcpp::_["fn"] = nfe, Rcpp::_["value"] = value,
                                 Rcpp::_["step_criterion"] = step_criterion,
                                 Rcpp::_["status"] = status);
}

} // anonymous namespace

// Subplex derivative-free optimization
// Minimize or maximize a nonlinear objective function using the Subplex
// algorithm.
// Subplex is a derivative-free local optimizer based on Nelder- Mead simplex
// searches performed on low-dimensional subspaces.
// It is often useful for nonsmooth, noisy, or difficult objective functions
// where reliable gradients are unavailable.
// Subplex is intended for local derivative-free optimization.
// It can be more robust than plain Nelder-Mead in moderate dimensions because
// it decomposes the search into lower-dimensional subspaces.
// It is nevertheless a local optimizer: for multimodal likelihoods, use
// multiple starting values or a global initialization strategy followed by
// local polishing.
// The C++ implementation minimizes internally.
// When `control$maximize =
// TRUE`, the objective is multiplied by `-1` during optimization and the
// returned `value` is converted back to the original scale.
// Non-finite objective values, or objective evaluations that throw an R error,
// are replaced internally by `control$bad_value`.
// The returned optimum should still be checked carefully when many such
// evaluations occur.
// Convergence is based on a mixed absolute/relative max-norm step criterion:
// `max_i step_i / (xatol + reltol * max(abs(x_i), 1)) <= 1`, where
// `step_i` is the larger of the accepted parameter change and the current
// Subplex step size multiplied by `psi`.
// This is conservative by design and is reported as `step_criterion`.
// Box constraints are not implemented in this Subplex wrapper.
// If `lower` or `upper` is supplied in `control`, the function stops with an
// informative error.
// Use reparameterization or a truly bounded optimizer when bounds are required.
// //' @return A list with components:

// Package-internal direct API.
// Subplex is derivative-free and minimizes by default.
Rcpp::List sfa_native::subplex_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                                   bool maximize,
                                   Rcpp::Nullable<Rcpp::List> control) {
  Rcpp::NumericVector par = start;
  if (par.size() == 0) {
    Rcpp::stop("start must have positive length");
  }

  Rcpp::List ctrl = frontier_opt::fo_make_control(control);

  if (frontier_opt::fo_has_name(ctrl, "lower") ||
      frontier_opt::fo_has_name(ctrl, "upper")) {
    Rcpp::stop("subplex_cpp() does not currently implement box constraints; "
               "use a constrained parameterization or a bounded optimizer");
  }

  const int n = static_cast<int>(par.size());
  std::vector<double> x0 = numeric_to_std_vector(par);

  std::string parscale_method;
  Rcpp::NumericVector scale_vec =
      frontier_opt::fo_make_parscale(par, ctrl, &parscale_method);
  std::vector<double> scale = numeric_to_std_vector(scale_vec);

  frontieropt::subplex::Options opt;

  opt.reltol = frontier_opt::fo_ctrl_double(
      ctrl, "reltol", std::numeric_limits<double>::epsilon());

  // Subplex is naturally limited by objective-function evaluations, not by
  // outer iterations.
  // Prefer maxfevals/maxeval/maxnfe for clarity, while retaining iterlim/maxit
  // as backward-compatible aliases.
  opt.maxnfe = frontier_opt::fo_ctrl_int(
      ctrl, "maxfevals",
      frontier_opt::fo_ctrl_int(
          ctrl, "maxeval",
          frontier_opt::fo_ctrl_int(
              ctrl, "maxnfe",
              frontier_opt::fo_ctrl_int(
                  ctrl, "iterlim",
                  frontier_opt::fo_ctrl_int(ctrl, "maxit", 10000)))));

  opt.maximize = frontier_opt::fo_has_name(ctrl, "maximize")
                     ? frontier_opt::fo_ctrl_bool(ctrl, "maximize", maximize)
                     : maximize;

  opt.alpha = frontier_opt::fo_ctrl_double(ctrl, "alpha", opt.alpha);
  opt.beta = frontier_opt::fo_ctrl_double(ctrl, "beta", opt.beta);
  opt.gamma = frontier_opt::fo_ctrl_double(ctrl, "gamma", opt.gamma);
  opt.delta = frontier_opt::fo_ctrl_double(ctrl, "delta", opt.delta);
  opt.psi = frontier_opt::fo_ctrl_double(ctrl, "psi", opt.psi);
  opt.omega = frontier_opt::fo_ctrl_double(ctrl, "omega", opt.omega);
  opt.xatol = frontier_opt::fo_ctrl_double(ctrl, "xatol", opt.xatol);

  opt.simplex_min_step = frontier_opt::fo_ctrl_double(ctrl, "simplex_min_step",
                                                      opt.simplex_min_step);
  opt.stagnation_window = frontier_opt::fo_ctrl_int(ctrl, "stagnation_window",
                                                    opt.stagnation_window);
  opt.stagnation_reltol = frontier_opt::fo_ctrl_double(
      ctrl, "stagnation_reltol", opt.stagnation_reltol);

  opt.nsmin = frontier_opt::fo_ctrl_int(ctrl, "nsmin", std::min(2, n));
  opt.nsmax = frontier_opt::fo_ctrl_int(ctrl, "nsmax", std::min(5, n));

  if (frontier_opt::fo_has_name(ctrl, "fstop")) {
    opt.has_fstop = true;
    opt.fstop = frontier_opt::fo_ctrl_double(ctrl, "fstop", 0.0);
  }

  opt.bad_value =
      frontier_opt::fo_ctrl_double(ctrl, "bad_value", opt.bad_value);
  const bool stop_on_bad_fn =
      frontier_opt::fo_ctrl_bool(ctrl, "stop_on_bad_fn", false);

  const int print_level = frontier_opt::fo_ctrl_int(ctrl, "print_level", 0);
  const bool trace_bool = frontier_opt::fo_ctrl_bool(ctrl, "trace", false);
  const bool return_trace = frontier_opt::fo_ctrl_bool(
      ctrl, "return_trace", trace_bool || print_level > 0);
  const int trace_every =
      std::max(1, frontier_opt::fo_ctrl_int(ctrl, "trace_every", 1));

  opt.keep_trace = return_trace;
  opt.trace_every = trace_every;
  opt.interrupt_callback = []() { Rcpp::checkUserInterrupt(); };

  if (print_level > 0) {
    opt.trace_callback = [trace_every](int outer_iter, int nfe, double value,
                                       double step_criterion, int status) {
      if (outer_iter % trace_every != 0 &&
          status == frontieropt::subplex::kTraceInProgress) {
        return;
      }

      Rcpp::Rcout << "subplex outer_iter=" << outer_iter << " fevals=" << nfe
                  << " value=" << std::setprecision(12) << value;

      if (std::isfinite(step_criterion)) {
        Rcpp::Rcout << " step_crit=" << std::setprecision(6) << step_criterion;
      }

      if (status != frontieropt::subplex::kTraceInProgress) {
        Rcpp::Rcout << " status=" << status;
      }

      Rcpp::Rcout << "\n";
    };
  }

  Rcpp::CharacterVector par_names;
  const bool has_names = par.hasAttribute("names");
  if (has_names) {
    par_names = par.names();
  }

  int bad_fn_count = 0;
  bool callback_failed = false;
  std::string callback_error;

  auto objective = [&](const std::vector<double> &x) -> double {
    try {
      Rcpp::NumericVector xr(static_cast<R_xlen_t>(x.size()));

      for (R_xlen_t i = 0; i < xr.size(); ++i) {
        xr[i] = x[static_cast<std::size_t>(i)];
      }

      if (has_names) {
        xr.attr("names") = par_names;
      }

      SEXP value = fn(xr);
      return extract_objective_value_or_nan(value, stop_on_bad_fn, bad_fn_count,
                                            callback_error);

    } catch (const std::exception &ex) {
      ++bad_fn_count;
      callback_error = ex.what();

      if (stop_on_bad_fn) {
        callback_failed = true;
      }

      return std::numeric_limits<double>::quiet_NaN();

    } catch (...) {
      ++bad_fn_count;
      callback_error = "unknown error in fn() callback";

      if (stop_on_bad_fn) {
        callback_failed = true;
      }

      return std::numeric_limits<double>::quiet_NaN();
    }
  };

  frontieropt::subplex::Result ans =
      frontieropt::subplex::optimize(objective, x0, scale, opt);

  if (callback_failed) {
    Rcpp::stop("Subplex objective callback failed: %s", callback_error.c_str());
  }

  if (print_level > 0) {
    Rcpp::Rcout << "\nSubplex final summary\n"
                << "  outer iterations: " << ans.outer_iterations << "\n"
                << "  function evals:   " << ans.nfe << " / " << opt.maxnfe
                << "\n"
                << "  value:            " << std::setprecision(12) << ans.value
                << "\n"
                << "  status:           " << ans.iflag << "\n"
                << "  message:          "
                << frontieropt::subplex::status_message(ans.iflag) << "\n";
  }

  Rcpp::NumericVector par_out(static_cast<R_xlen_t>(ans.par.size()));
  for (R_xlen_t i = 0; i < par_out.size(); ++i) {
    par_out[i] = ans.par[static_cast<std::size_t>(i)];
  }
  if (has_names) {
    par_out.attr("names") = par_names;
  }

  Rcpp::NumericVector final_step(static_cast<R_xlen_t>(ans.final_step.size()));
  for (R_xlen_t i = 0; i < final_step.size(); ++i) {
    final_step[i] = ans.final_step[static_cast<std::size_t>(i)];
  }
  if (has_names) {
    final_step.attr("names") = par_names;
  }

  Rcpp::IntegerVector counts = Rcpp::IntegerVector::create(
      Rcpp::_["fn"] = ans.nfe, Rcpp::_["gr"] = NA_INTEGER,
      Rcpp::_["hess"] = NA_INTEGER);

  Rcpp::NumericVector parscale_out(static_cast<R_xlen_t>(scale.size()));
  for (R_xlen_t i = 0; i < parscale_out.size(); ++i) {
    parscale_out[i] = scale[static_cast<std::size_t>(i)];
  }
  if (has_names) {
    parscale_out.attr("names") = par_names;
  }

  Rcpp::List out = Rcpp::List::create(
      Rcpp::_["par"] = par_out, Rcpp::_["value"] = ans.value,
      Rcpp::_["counts"] = counts, Rcpp::_["iterations"] = ans.outer_iterations,
      Rcpp::_["outer_iterations"] = ans.outer_iterations,
      Rcpp::_["fevals"] = ans.nfe, Rcpp::_["maxfevals"] = opt.maxnfe,
      Rcpp::_["convergence"] = convergence_from_iflag(ans.iflag),
      Rcpp::_["iflag"] = ans.iflag,
      Rcpp::_["message"] =
          std::string(frontieropt::subplex::status_message(ans.iflag)),
      Rcpp::_["success"] = success_from_iflag(ans.iflag),
      Rcpp::_["maximize"] = opt.maximize,
      Rcpp::_["parscale_method"] = parscale_method,
      Rcpp::_["bad_fn_count"] = bad_fn_count,
      Rcpp::_["bad_value"] = opt.bad_value,
      Rcpp::_["stop_on_bad_fn"] = stop_on_bad_fn,
      Rcpp::_["reltol"] = opt.reltol, Rcpp::_["xatol"] = opt.xatol,
      Rcpp::_["parscale"] = parscale_out,
      Rcpp::_["step_criterion"] = ans.final_step_criterion,
      Rcpp::_["final_abs_step"] = ans.final_abs_step,
      Rcpp::_["final_scaled_step"] = ans.final_scaled_step,
      Rcpp::_["final_step"] = final_step,
      Rcpp::_["simplex_min_step"] = opt.simplex_min_step,
      Rcpp::_["stagnation_window"] = opt.stagnation_window,
      Rcpp::_["stagnation_reltol"] = opt.stagnation_reltol,
      Rcpp::_["stagnation_detected"] = ans.stagnation_detected,
      Rcpp::_["nsmin"] = opt.nsmin, Rcpp::_["nsmax"] = opt.nsmax);

  if (return_trace) {
    out["trace"] = make_trace_dataframe(ans.trace);
  }

  out = frontier_opt::fo_standardize_result(out, "Subplex", opt.maximize);

  const bool warn_nonconvergence = frontier_opt::fo_ctrl_bool(
      ctrl, "warn_nonconvergence",
      frontier_opt::fo_ctrl_bool(ctrl, "warn", true));

  frontier_opt::fo_warn_if_not_converged(out, "Subplex", warn_nonconvergence);

  return out;
}
