// Rcpp wrapper for CG_DESCENT 6.8.
// This file exposes a package-style R interface to the compact C implementation
// of Hager-Zhang CG_DESCENT 6.8.
// The numerical core is kept in cg_descent.c;
// this file only handles R callbacks, parameter scaling, control parsing, and
// result formatting.
// Copyright (C) 2026 K. Herve Dakpo
// SPDX-License-Identifier: GPL-3.0-or-later

/*
  CG_DESCENT 6.8 is Copyright (C) William W. Hager and Hongchao Zhang
  and is distributed under GPL-2-or-later.  This wrapper is distributed under
  GPL-3.0-or-later and is intended for integration in an R package.

  References:
  Hager, W. W. and Zhang, H. (2005). A new conjugate gradient method with
  guaranteed descent and an efficient line search. SIAM Journal on
  Optimization.
  Hager, W. W. and Zhang, H. (2006). Algorithm 851: CG_DESCENT. ACM TOMS.
*/

#include "../include/sfa_native.h"
#include "optimizer_common.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

extern "C" {
#include "cg_user.h"
}

namespace {

struct CallbackContext {
  SEXP fn;
  SEXP gr;
  SEXP fg;
  SEXP names;
  bool have_gr;
  bool have_fg;
  double objective_scale; // 1 for minimization, -1 for maximization
  std::vector<double> parscale;
  bool use_bad_value;
  double bad_value;
  bool debug_bad_gradient;

  CallbackContext(SEXP fn_, SEXP gr_, SEXP fg_, SEXP names_, bool maximize_,
                  const std::vector<double> &parscale_, bool use_bad_value_,
                  double bad_value_, bool debug_bad_gradient_)
      : fn(fn_), gr(gr_), fg(fg_), names(names_), have_gr(gr_ != R_NilValue),
        have_fg(fg_ != R_NilValue), objective_scale(maximize_ ? -1.0 : 1.0),
        parscale(parscale_), use_bad_value(use_bad_value_),
        bad_value(bad_value_), debug_bad_gradient(debug_bad_gradient_) {}
};

thread_local CallbackContext *current_context = nullptr;

static inline bool sexp_is_null(SEXP x) {
  return x == R_NilValue || Rf_isNull(x);
}

Rcpp::NumericVector make_user_par(const CallbackContext &ctx, const double *z,
                                  INT n) {
  Rcpp::NumericVector par(static_cast<R_xlen_t>(n));

  for (INT i = 0; i < n; ++i) {
    const std::size_t ii = static_cast<std::size_t>(i);
    par[i] = z[i] * ctx.parscale[ii];
  }

  if (!sexp_is_null(ctx.names) && Rf_length(ctx.names) == n) {
    par.attr("names") = ctx.names;
  }

  return par;
}

Rcpp::NumericVector
copy_original_par_from_internal(const std::vector<double> &z,
                                const CallbackContext &ctx) {
  const INT n = static_cast<INT>(z.size());
  Rcpp::NumericVector par(static_cast<R_xlen_t>(n));

  for (INT i = 0; i < n; ++i) {
    const std::size_t ii = static_cast<std::size_t>(i);
    par[i] = z[ii] * ctx.parscale[ii];
  }

  if (!sexp_is_null(ctx.names) && Rf_length(ctx.names) == n) {
    par.attr("names") = ctx.names;
  }

  return par;
}

Rcpp::NumericVector copy_internal_par(const std::vector<double> &z,
                                      const CallbackContext &ctx) {
  const INT n = static_cast<INT>(z.size());
  Rcpp::NumericVector out(static_cast<R_xlen_t>(n));
  std::copy(z.begin(), z.end(), out.begin());

  if (!sexp_is_null(ctx.names) && Rf_length(ctx.names) == n) {
    out.attr("names") = ctx.names;
  }

  return out;
}

double scalar_from_callback(SEXP x, const char *label, bool require_finite) {
  Rcpp::NumericVector v = Rcpp::as<Rcpp::NumericVector>(x);

  if (v.size() != 1) {
    Rcpp::stop("%s must return a scalar numeric value", label);
  }

  const double out = v[0];

  if (require_finite && !std::isfinite(out)) {
    Rcpp::stop("%s must return a finite scalar numeric value", label);
  }

  return out;
}

// Rcpp::NumericVector gradient_from_callback(SEXP x, INT n, const char *label)
// {
//   Rcpp::NumericVector g = Rcpp::as<Rcpp::NumericVector>(x);

//   if (g.size() != n) {
//     Rcpp::stop("%s must return a numeric vector of length %ld", label,
//                static_cast<long>(n));
//   }

// for (INT i = 0;
//   i < n;
//   ++i) {
//     if (!std::isfinite(g[i])) {
//       Rcpp::stop("%s returned a non-finite gradient component", label);
//     }
//   }

//   return g;
// }

Rcpp::NumericVector gradient_from_callback_debug(SEXP x, INT n,
                                                 const char *label,
                                                 const Rcpp::NumericVector &par,
                                                 bool debug_bad_gradient) {
  Rcpp::NumericVector g = Rcpp::as<Rcpp::NumericVector>(x);

  if (g.size() != n) {
    Rcpp::stop("%s must return a numeric vector of length %ld", label,
               static_cast<long>(n));
  }

  for (INT i = 0; i < n; ++i) {
    if (!std::isfinite(g[i])) {
      if (debug_bad_gradient) {
        Rcpp::Rcout
            << "\nCG_DESCENT: nonfinite gradient at parameter vector:\n";
        Rcpp::Rcout << par << "\n";
        Rcpp::Rcout << "Gradient returned:\n";
        Rcpp::Rcout << g << "\n";
      }
      Rcpp::stop("%s returned a nonfinite gradient component", label);
    }
  }

  return g;
}

SEXP get_named_or_position(const Rcpp::List &x, const char *primary,
                           const char *secondary, int position,
                           const char *label) {
  if (x.containsElementNamed(primary)) {
    return x[primary];
  }

  if (secondary != nullptr && x.containsElementNamed(secondary)) {
    return x[secondary];
  }

  if (x.size() > position) {
    return x[position];
  }

  Rcpp::stop("fg() must return a list containing '%s'", label);
}

struct ValGradResult {
  double value;
  Rcpp::NumericVector gradient;
};

double orient_value(const CallbackContext &ctx, double value) {
  if (!std::isfinite(value) && ctx.use_bad_value) {
    return ctx.bad_value;
  }

  return ctx.objective_scale * value;
}

ValGradResult call_fg_original(const double *z, INT n) {
  if (current_context == nullptr || !current_context->have_fg) {
    Rcpp::stop("internal error: fg callback requested but no fg function is "
               "available");
  }

  Rcpp::checkUserInterrupt();

  Rcpp::Function fg_fun(current_context->fg);
  Rcpp::NumericVector par = make_user_par(*current_context, z, n);
  SEXP ans = fg_fun(par);

  if (TYPEOF(ans) != VECSXP) {
    Rcpp::stop("fg() must return a list with components 'value'/'fn' and "
               "'gradient'/'gr'");
  }

  Rcpp::List out(ans);
  SEXP value_sexp = get_named_or_position(out, "value", "fn", 0, "value");
  SEXP grad_sexp = R_NilValue;

  if (out.containsElementNamed("gradient")) {
    grad_sexp = out["gradient"];
  } else if (out.containsElementNamed("gr")) {
    grad_sexp = out["gr"];
  } else if (out.size() > 1) {
    grad_sexp = out[1];
  } else {
    Rcpp::stop("fg() must return a list containing 'gradient' or 'gr'");
  }

  ValGradResult result;
  result.value = scalar_from_callback(value_sexp, "fg()$value", false);
  result.gradient = gradient_from_callback_debug(
      grad_sexp, n, "fg()$gradient", par, current_context->debug_bad_gradient);

  return result;
}

double r_value_callback(double *z, INT n) {
  if (current_context == nullptr) {
    Rcpp::stop("internal error: CG_DESCENT callback context is not set");
  }

  Rcpp::checkUserInterrupt();

  Rcpp::Function fn_fun(current_context->fn);
  Rcpp::NumericVector par = make_user_par(*current_context, z, n);
  const double value = scalar_from_callback(fn_fun(par), "fn()", false);

  return orient_value(*current_context, value);
}

void r_grad_callback(double *g, double *z, INT n) {
  if (current_context == nullptr) {
    Rcpp::stop("internal error: CG_DESCENT callback context is not set");
  }

  Rcpp::NumericVector grad_original;

  if (current_context->have_gr) {
    Rcpp::checkUserInterrupt();
    Rcpp::Function gr_fun(current_context->gr);
    Rcpp::NumericVector par = make_user_par(*current_context, z, n);
    grad_original = gradient_from_callback_debug(
        gr_fun(par), n, "gr()", par, current_context->debug_bad_gradient);
  } else if (current_context->have_fg) {
    ValGradResult fg = call_fg_original(z, n);
    grad_original = fg.gradient;
  } else {
    Rcpp::stop("either gr or fg must be supplied");
  }

  for (INT i = 0; i < n; ++i) {
    const std::size_t ii = static_cast<std::size_t>(i);
    g[i] = current_context->objective_scale * current_context->parscale[ii] *
           grad_original[i];
  }
}

double r_valgrad_callback(double *g, double *z, INT n) {
  if (current_context == nullptr || !current_context->have_fg) {
    Rcpp::stop("internal error: valgrad callback requested but no fg function "
               "is available");
  }

  ValGradResult fg = call_fg_original(z, n);

  for (INT i = 0; i < n; ++i) {
    const std::size_t ii = static_cast<std::size_t>(i);
    g[i] = current_context->objective_scale * current_context->parscale[ii] *
           fg.gradient[i];
  }

  return orient_value(*current_context, fg.value);
}

class ContextGuard {
public:
  explicit ContextGuard(CallbackContext *ctx) : previous_(current_context) {
    current_context = ctx;
  }

  ~ContextGuard() { current_context = previous_; }

private:
  CallbackContext *previous_;
};

bool all_finite_vector(const Rcpp::NumericVector &x) {
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (!std::isfinite(x[i])) {
      return false;
    }
  }

  return true;
}

double sup_norm(const Rcpp::NumericVector &x) {
  double out = 0.0;

  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (!std::isfinite(x[i])) {
      return std::numeric_limits<double>::infinity();
    }

    out = std::max(out, std::abs(static_cast<double>(x[i])));
  }

  return out;
}

void set_int_control(const Rcpp::List &ctrl, const char *name, int &field) {
  if (frontier_opt::fo_has_name(ctrl, name)) {
    field = Rcpp::as<int>(ctrl[name]);
  }
}

void set_long_control(const Rcpp::List &ctrl, const char *name, INT &field) {
  if (frontier_opt::fo_has_name(ctrl, name)) {
    const double value = Rcpp::as<double>(ctrl[name]);
    if (!std::isfinite(value) || value < 0.0) {
      Rcpp::stop("control$%s must be a nonnegative finite number", name);
    }
    field = static_cast<INT>(value);
  }
}

void set_double_control(const Rcpp::List &ctrl, const char *name,
                        double &field) {
  if (frontier_opt::fo_has_name(ctrl, name)) {
    const double value = Rcpp::as<double>(ctrl[name]);
    if (!std::isfinite(value)) {
      Rcpp::stop("control$%s must be finite", name);
    }
    field = value;
  }
}

void apply_control(const Rcpp::List &ctrl, cg_parameter &parm, INT n) {
  cg_default(&parm);

  /*
   * Internal control policy
   * -----------------------
   * cg_descent_cpp() is an internal backend, not a user-facing optimizer.
   * The package dispatcher should expose only a small set of generic controls:
   *
   *   maxit / iterlim
   *   gtol / gradtol
   *   print_level / trace
   *   parscale / parscale_method
   *   step
   *   max_linesearch
   *   safe_mode
   *   bad_value
   *   debug_bad_gradient
   *
   * The raw CG_DESCENT controls are still available to package developers
   * through control$cg_control, but they are intentionally not part of the
   * package-internal direct API. This keeps the package interface simple while
   * preserving a developer escape hatch.
   */

  const bool safe_mode = frontier_opt::fo_ctrl_bool(ctrl, "safe_mode", true);

  // R-package-friendly printing defaults.
  parm.PrintFinal = FALSE;
  parm.PrintLevel = 0;
  parm.PrintParms = FALSE;

  // Standard nonlinear CG by default.
  // The upstream 6.8 default memory is 11, which activates limited-memory
  // behavior.
  // For a backend called CG_DESCENT, standard nonlinear CG is the least
  // surprising internal default.
  parm.memory = 0;
  parm.LBFGS = FALSE;

  // Conservative defaults for likelihood optimization.
  if (safe_mode) {
    parm.AWolfe = FALSE;
    parm.AWolfeFac = 0.0;
    parm.QuadStep = FALSE;
    parm.UseCubic = FALSE;
    parm.step = 1e-10;
    parm.nline = 200;
    parm.rho = 1.01;
    parm.psi2 = 0.01;
  }

  // Generic package-level controls.
  parm.maxit = static_cast<INT>(frontier_opt::fo_ctrl_double(
      ctrl, "maxit",
      frontier_opt::fo_ctrl_double(ctrl, "iterlim",
                                   std::max<double>(1000.0, 5.0 * n))));

  if (frontier_opt::fo_has_name(ctrl, "print_level") &&
      !frontier_opt::fo_has_name(ctrl, "PrintLevel")) {
    parm.PrintLevel = Rcpp::as<int>(ctrl["print_level"]);
    parm.PrintFinal = parm.PrintLevel > 0;
  }

  if (frontier_opt::fo_has_name(ctrl, "trace") &&
      !frontier_opt::fo_has_name(ctrl, "PrintLevel")) {
    parm.PrintLevel = Rcpp::as<int>(ctrl["trace"]);
    parm.PrintFinal = parm.PrintLevel > 0;
  }

  if (frontier_opt::fo_has_name(ctrl, "step")) {
    parm.step = Rcpp::as<double>(ctrl["step"]);
  } else if (frontier_opt::fo_has_name(ctrl, "alpha0")) {
    // Backward-compatible alias used by earlier experimental wrappers.
    parm.step = Rcpp::as<double>(ctrl["alpha0"]);
  }

  if (frontier_opt::fo_has_name(ctrl, "max_linesearch")) {
    parm.nline = Rcpp::as<int>(ctrl["max_linesearch"]);
  }

  const std::string line_search = frontier_opt::fo_ctrl_string(
      ctrl, "line_search", safe_mode ? "wolfe" : "approx_wolfe");

  if (line_search == "wolfe") {
    parm.AWolfe = FALSE;
    parm.AWolfeFac = 0.0;
  } else if (line_search == "approx_wolfe" ||
             line_search == "approximate_wolfe") {
    parm.AWolfe = TRUE;
  } else {
    Rcpp::stop("control$line_search must be 'wolfe' or 'approx_wolfe'");
  }

  if (frontier_opt::fo_has_name(ctrl, "alpha_max")) {
    Rcpp::warning(
        "control$alpha_max is not supported by CG_DESCENT 6.8 and is ignored; "
        "use control$step, control$max_linesearch, and control$safe_mode.");
  }

  /*
   * Developer-only raw controls.
   * ----------------------------
   * These may be passed as control$cg_control = list(...). They are useful for
   * tests and experiments, but should not be exposed directly to end users.
   */
  Rcpp::List raw = Rcpp::List::create();
  if (frontier_opt::fo_has_name(ctrl, "cg_control") &&
      !Rf_isNull(ctrl["cg_control"])) {
    raw = Rcpp::as<Rcpp::List>(ctrl["cg_control"]);
  }

  set_int_control(raw, "PrintFinal", parm.PrintFinal);
  set_int_control(raw, "PrintLevel", parm.PrintLevel);
  set_int_control(raw, "PrintParms", parm.PrintParms);
  set_int_control(raw, "LBFGS", parm.LBFGS);
  set_int_control(raw, "memory", parm.memory);
  set_int_control(raw, "SubCheck", parm.SubCheck);
  set_int_control(raw, "SubSkip", parm.SubSkip);
  set_double_control(raw, "eta0", parm.eta0);
  set_double_control(raw, "eta1", parm.eta1);
  set_double_control(raw, "eta2", parm.eta2);
  set_int_control(raw, "AWolfe", parm.AWolfe);
  set_double_control(raw, "AWolfeFac", parm.AWolfeFac);
  set_double_control(raw, "Qdecay", parm.Qdecay);
  set_int_control(raw, "nslow", parm.nslow);
  set_int_control(raw, "StopRule", parm.StopRule);
  set_double_control(raw, "StopFac", parm.StopFac);
  set_int_control(raw, "PertRule", parm.PertRule);
  set_double_control(raw, "eps", parm.eps);
  set_double_control(raw, "egrow", parm.egrow);
  set_int_control(raw, "QuadStep", parm.QuadStep);
  set_double_control(raw, "QuadCutOff", parm.QuadCutOff);
  set_double_control(raw, "QuadSafe", parm.QuadSafe);
  set_int_control(raw, "UseCubic", parm.UseCubic);
  set_double_control(raw, "CubicCutOff", parm.CubicCutOff);
  set_double_control(raw, "SmallCost", parm.SmallCost);
  set_int_control(raw, "debug", parm.debug);
  set_double_control(raw, "debugtol", parm.debugtol);
  set_double_control(raw, "step", parm.step);
  set_long_control(raw, "maxit", parm.maxit);
  set_int_control(raw, "ntries", parm.ntries);
  set_double_control(raw, "ExpandSafe", parm.ExpandSafe);
  set_double_control(raw, "SecantAmp", parm.SecantAmp);
  set_double_control(raw, "RhoGrow", parm.RhoGrow);
  set_int_control(raw, "neps", parm.neps);
  set_int_control(raw, "nshrink", parm.nshrink);
  set_int_control(raw, "nline", parm.nline);
  set_double_control(raw, "restart_fac", parm.restart_fac);
  set_double_control(raw, "feps", parm.feps);
  set_double_control(raw, "nan_rho", parm.nan_rho);
  set_double_control(raw, "nan_decay", parm.nan_decay);
  set_double_control(raw, "delta", parm.delta);
  set_double_control(raw, "sigma", parm.sigma);
  set_double_control(raw, "gamma", parm.gamma);
  set_double_control(raw, "rho", parm.rho);
  set_double_control(raw, "psi0", parm.psi0);
  set_double_control(raw, "psi_lo", parm.psi_lo);
  set_double_control(raw, "psi_hi", parm.psi_hi);
  set_double_control(raw, "psi1", parm.psi1);
  set_double_control(raw, "psi2", parm.psi2);
  set_int_control(raw, "AdaptiveBeta", parm.AdaptiveBeta);
  set_double_control(raw, "BetaLower", parm.BetaLower);
  set_double_control(raw, "theta", parm.theta);
  set_double_control(raw, "qeps", parm.qeps);
  set_double_control(raw, "qrule", parm.qrule);
  set_int_control(raw, "qrestart", parm.qrestart);

  if (parm.memory != 0 && parm.memory < 3) {
    Rcpp::stop("control$cg_control$memory must be 0 or at least 3");
  }

  if (parm.maxit < 0) {
    Rcpp::stop("control$maxit/control$iterlim must be nonnegative");
  }

  if (parm.PrintLevel < 0) {
    Rcpp::stop("control$PrintLevel/control$print_level must be nonnegative");
  }

  if (!std::isfinite(parm.step) || parm.step < 0.0) {
    Rcpp::stop(
        "control$step/control$alpha0 must be a nonnegative finite number");
  }

  if (parm.nline <= 0) {
    Rcpp::stop(
        "control$max_linesearch/control$cg_control$nline must be positive");
  }

  if (parm.delta < 0.0 || parm.delta > 0.5) {
    Rcpp::stop("control$cg_control$delta must lie in [0, 0.5]");
  }

  if (parm.sigma < parm.delta || parm.sigma > 1.0) {
    Rcpp::stop("control$cg_control$sigma must lie in [delta, 1]");
  }
}

const char *status_message(int status) {
  switch (status) {
  case -2:
    return "function value became NaN or infinite during the run";
  case -1:
    return "starting function value was NaN or infinite";
  case 0:
    return "convergence tolerance for gradient satisfied";
  case 1:
    return "change in objective is small enough";
  case 2:
    return "maximum number of iterations exceeded";
  case 3:
    return "slope was always negative in line search";
  case 4:
    return "number of secant iterations exceeded limit";
  case 5:
    return "search direction is not a descent direction";
  case 6:
    return "line search failed in initial interval";
  case 7:
    return "line search failed during bisection";
  case 8:
    return "line search failed during interval update";
  case 9:
    return "debugger detected an objective increase";
  case 10:
    return "out of memory";
  default:
    return "unknown CG_DESCENT status";
  }
}

bool cg_success_status(int status) { return status == 0 || status == 1; }

Rcpp::NumericVector final_gradient_original(const std::vector<double> &z,
                                            CallbackContext &ctx) {
  const INT n = static_cast<INT>(z.size());
  std::vector<double> g_internal(static_cast<std::size_t>(n));

  CallbackContext *previous = current_context;
  current_context = &ctx;
  r_grad_callback(g_internal.data(), const_cast<double *>(z.data()), n);
  current_context = previous;

  Rcpp::NumericVector out(static_cast<R_xlen_t>(n));

  for (INT i = 0; i < n; ++i) {
    const std::size_t ii = static_cast<std::size_t>(i);
    out[i] = g_internal[ii] / (ctx.objective_scale * ctx.parscale[ii]);
  }

  if (!sexp_is_null(ctx.names) && Rf_length(ctx.names) == n) {
    out.attr("names") = ctx.names;
  }

  return out;
}

} // namespace

// Hager-Zhang CG_DESCENT 6.8 optimizer.
// `cg_descent_cpp()` wraps the compact C implementation of CG_DESCENT 6.8.
// It is a nonlinear conjugate-gradient line-search optimizer for smooth,
// unconstrained problems.
// It requires a finite objective and finite gradient along the line-search
// path.
// This makes it appropriate for well-behaved smooth objectives, but less robust
// than trust-region or Marquardt methods for likelihoods with narrow numerical
// domains.
// The optimizer works internally with scaled parameters `z = par / parscale`.
// The objective and gradient callbacks are evaluated on the original parameter
// scale.
// Gradients are transformed by the chain rule.
Rcpp::List sfa_native::cg_descent_cpp(Rcpp::NumericVector start,
                                      Rcpp::Function fn,
                                      Rcpp::Nullable<Rcpp::Function> gr,
                                      Rcpp::Nullable<Rcpp::Function> fg,
                                      bool maximize,
                                      Rcpp::Nullable<Rcpp::List> control) {

  if (start.size() == 0) {
    Rcpp::stop("start must have positive length");
  }

  if (!all_finite_vector(start)) {
    Rcpp::stop("start must contain only finite values");
  }

  Rcpp::List ctrl = frontier_opt::fo_make_control(control);

  double grad_tol = 1e-8;
  if (frontier_opt::fo_has_name(ctrl, "gtol")) {
    grad_tol = Rcpp::as<double>(ctrl["gtol"]);
  }
  if (frontier_opt::fo_has_name(ctrl, "gradtol")) {
    grad_tol = Rcpp::as<double>(ctrl["gradtol"]);
  }
  if (!std::isfinite(grad_tol) || grad_tol < 0.0) {
    Rcpp::stop(
        "control$gtol/control$gradtol must be a nonnegative finite number");
  }

  if (frontier_opt::fo_has_name(ctrl, "maximize")) {
    maximize = Rcpp::as<bool>(ctrl["maximize"]);
  }

  const INT n = static_cast<INT>(start.size());

  std::string parscale_method;
  Rcpp::NumericVector parscale_r =
      frontier_opt::fo_make_parscale(start, ctrl, &parscale_method, gr);

  std::vector<double> parscale(static_cast<std::size_t>(n));
  for (INT i = 0; i < n; ++i) {
    parscale[static_cast<std::size_t>(i)] = parscale_r[i];
  }

  const bool use_bad_value = frontier_opt::fo_has_name(ctrl, "bad_value") &&
                             !sexp_is_null(ctrl["bad_value"]);

  double bad_value = 0.0;
  if (use_bad_value) {
    bad_value = Rcpp::as<double>(ctrl["bad_value"]);
    if (!std::isfinite(bad_value) || bad_value <= 0.0) {
      Rcpp::stop("control$bad_value must be a positive finite number");
    }
  }

  cg_parameter parm;
  apply_control(ctrl, parm, n);

  SEXP gr_sexp = gr.isNotNull() ? gr.get() : R_NilValue;
  SEXP fg_sexp = fg.isNotNull() ? fg.get() : R_NilValue;

  if (gr_sexp == R_NilValue && fg_sexp == R_NilValue) {
    Rcpp::stop("either gr or fg must be supplied; "
      "CG_DESCENT needs gradients");
  }

  SEXP par_names = start.attr("names");

  const bool debug_bad_gradient =
      frontier_opt::fo_ctrl_bool(ctrl, "debug_bad_gradient", false);

  CallbackContext ctx(fn, gr_sexp, fg_sexp, par_names, maximize, parscale,
                      use_bad_value, bad_value, debug_bad_gradient);
  ContextGuard guard(&ctx);

  std::vector<double> z(static_cast<std::size_t>(n));
  for (INT i = 0; i < n; ++i) {
    z[static_cast<std::size_t>(i)] =
        start[i] / parscale[static_cast<std::size_t>(i)];
  }

  cg_stats stats = {};
  double (*value_ptr)(double *, INT) = &r_value_callback;
  void (*grad_ptr)(double *, double *, INT) = &r_grad_callback;
  double (*valgrad_ptr)(double *, double *, INT) =
      ctx.have_fg ? &r_valgrad_callback : nullptr;

  const int status = cg_descent(z.data(), n, &stats, &parm, grad_tol, value_ptr,
                                grad_ptr, valgrad_ptr, nullptr);

  Rcpp::NumericVector par_out = copy_original_par_from_internal(z, ctx);
  Rcpp::NumericVector internal_par = copy_internal_par(z, ctx);

  Rcpp::NumericVector gradient(static_cast<R_xlen_t>(n));
  if (status >= 0 && status < 10 && all_finite_vector(par_out)) {
    gradient = final_gradient_original(z, ctx);
  } else {
    std::fill(gradient.begin(), gradient.end(), NA_REAL);
    if (!sexp_is_null(ctx.names) && Rf_length(ctx.names) == n) {
      gradient.attr("names") = ctx.names;
    }
  }

  const bool success = cg_success_status(status);

  const double reported_value =
      (status >= 0 && status < 10 && std::isfinite(stats.f))
          ? (stats.f / ctx.objective_scale)
          : NA_REAL;

  const double reported_gnorm =
      (status >= 0 && status < 10 && std::isfinite(stats.gnorm)) ? stats.gnorm
                                                                 : NA_REAL;

  const double reported_gnorm_original =
      all_finite_vector(gradient) ? sup_norm(gradient) : NA_REAL;

  if (parm.PrintLevel > 0) {
    Rcpp::Rcout << "\nCG_DESCENT final summary\n"
                << "  iterations: " << static_cast<int>(stats.iter) << "\n"
                << "  value:      " << reported_value << "\n"
                << "  gnorm:      " << reported_gnorm << "\n"
                << "  status:     " << status << "\n"
                << "  message:    " << status_message(status) << "\n";
  }

  Rcpp::IntegerVector counts =
      Rcpp::IntegerVector::create(Rcpp::_["fn"] = static_cast<int>(stats.nfunc),
                                  Rcpp::_["gr"] = static_cast<int>(stats.ngrad),
                                  Rcpp::_["hess"] = NA_INTEGER);

  Rcpp::CharacterVector raw_controls_used;

  if (frontier_opt::fo_has_name(ctrl, "cg_control") &&
      !Rf_isNull(ctrl["cg_control"])) {
    Rcpp::List raw = Rcpp::as<Rcpp::List>(ctrl["cg_control"]);
    raw_controls_used = raw.names();
  }

  Rcpp::List out = Rcpp::List::create(
      Rcpp::_["par"] = par_out, Rcpp::_["value"] = reported_value,
      Rcpp::_["gradient"] = gradient, Rcpp::_["hessian"] = R_NilValue,
      Rcpp::_["gnorm"] = reported_gnorm,
      Rcpp::_["gnorm_original"] = reported_gnorm_original,
      Rcpp::_["counts"] = counts,
      Rcpp::_["iterations"] = static_cast<int>(stats.iter),
      Rcpp::_["convergence"] = success ? 0 : status,
      Rcpp::_["cg_status"] = status,
      Rcpp::_["message"] = status_message(status), Rcpp::_["success"] = success,
      Rcpp::_["converged"] = success, Rcpp::_["maximize"] = maximize,
      Rcpp::_["minimize"] = !maximize, Rcpp::_["memory"] = parm.memory,
      Rcpp::_["LBFGS"] = parm.LBFGS, Rcpp::_["AWolfe"] = parm.AWolfe,
      Rcpp::_["QuadStep"] = parm.QuadStep, Rcpp::_["UseCubic"] = parm.UseCubic,
      Rcpp::_["safe_mode"] =
          frontier_opt::fo_ctrl_bool(ctrl, "safe_mode", true),
      Rcpp::_["line_search"] = (parm.AWolfe ? "approx_wolfe" : "wolfe"),
      Rcpp::_["step"] = parm.step, Rcpp::_["nline"] = parm.nline,
      Rcpp::_["rho"] = parm.rho, Rcpp::_["psi2"] = parm.psi2,
      Rcpp::_["debug_bad_gradient"] = debug_bad_gradient,
      Rcpp::_["parscale"] = Rcpp::clone(parscale_r),
      Rcpp::_["parscale_method"] = parscale_method,
      Rcpp::_["internal_par"] = internal_par,
      Rcpp::_["IterSub"] = static_cast<int>(stats.IterSub),
      Rcpp::_["raw_controls_used"] = raw_controls_used,
      Rcpp::_["NumSub"] = static_cast<int>(stats.NumSub));

  out = frontier_opt::fo_standardize_result(out, "CG_DESCENT", maximize);

  const bool warn_nonconvergence = frontier_opt::fo_ctrl_bool(
      ctrl, "warn_nonconvergence",
      frontier_opt::fo_ctrl_bool(ctrl, "warn", true));

  frontier_opt::fo_warn_if_not_converged(out, "CG_DESCENT",
                                         warn_nonconvergence);

  return out;
}
