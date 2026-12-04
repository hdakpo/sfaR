// SPDX-License-Identifier: GPL-3.0-or-later
// Common utilities shared across frontier optimization backends.
// This header centralizes small, stable utilities used by the C++ optimizer
// wrappers: control extraction, parameter scaling, callback validation,
// Eigen/Rcpp conversion helpers, and result standardization.
// Keep this file deliberately lightweight.
// Algorithm-specific convergence logic and optimizer-specific controls should
// remain in the corresponding optimizer source files.

#pragma once

#include <RcppEigen.h>

#include <algorithm>
#include <cmath>
#include <string>

namespace frontier_opt {

// ----------------------------------------------------------------------------
// Control-list helpers
// ----------------------------------------------------------------------------

static inline bool fo_has_name(const Rcpp::List &x, const char *name) {
  return x.containsElementNamed(name);
}

static inline Rcpp::List fo_make_control(Rcpp::Nullable<Rcpp::List> control) {
  return control.isNull() ? Rcpp::List::create() : Rcpp::List(control);
}

static inline int fo_ctrl_int(const Rcpp::List &x, const char *name, int def) {
  if (!fo_has_name(x, name)) {
    return def;
  }

  SEXP value = x[name];

  if (Rf_isNull(value)) {
    return def;
  }

  return Rcpp::as<int>(value);
}

static inline double fo_ctrl_double(const Rcpp::List &x, const char *name,
                                    double def) {
  if (!fo_has_name(x, name)) {
    return def;
  }

  SEXP value = x[name];

  if (Rf_isNull(value)) {
    return def;
  }

  return Rcpp::as<double>(value);
}

static inline bool fo_ctrl_bool(const Rcpp::List &x, const char *name,
                                bool def) {
  if (!fo_has_name(x, name)) {
    return def;
  }

  SEXP value = x[name];

  if (Rf_isNull(value)) {
    return def;
  }

  return Rcpp::as<bool>(value);
}

static inline std::string fo_ctrl_string(const Rcpp::List &x, const char *name,
                                         const char *def) {
  if (!fo_has_name(x, name)) {
    return std::string(def);
  }

  SEXP value = x[name];

  if (Rf_isNull(value)) {
    return std::string(def);
  }

  Rcpp::CharacterVector out = Rcpp::as<Rcpp::CharacterVector>(value);

  if (out.size() != 1) {
    Rcpp::stop("control$%s must be a character scalar", name);
  }

  if (out[0] == NA_STRING) {
    Rcpp::stop("control$%s must not be NA", name);
  }

  return Rcpp::as<std::string>(out[0]);
}

static inline std::string fo_ctrl_string(const Rcpp::List &x, const char *name,
                                         const std::string &def) {
  return fo_ctrl_string(x, name, def.c_str());
}

static inline Rcpp::Nullable<Rcpp::NumericVector>
fo_ctrl_numvec(const Rcpp::List &x, const char *name) {
  if (!fo_has_name(x, name)) {
    return R_NilValue;
  }

  SEXP value = x[name];
  return Rcpp::Nullable<Rcpp::NumericVector>(value);
}

static inline Rcpp::Nullable<Rcpp::LogicalVector>
fo_ctrl_logvec(const Rcpp::List &x, const char *name) {
  if (!fo_has_name(x, name)) {
    return R_NilValue;
  }

  SEXP value = x[name];
  return Rcpp::Nullable<Rcpp::LogicalVector>(value);
}

static inline Rcpp::Nullable<Rcpp::Function> fo_ctrl_fun(const Rcpp::List &x,
                                                         const char *name) {
  if (!fo_has_name(x, name)) {
    return R_NilValue;
  }

  SEXP value = x[name];
  return Rcpp::Nullable<Rcpp::Function>(value);
}

static inline Rcpp::Nullable<int> fo_ctrl_nullable_int(const Rcpp::List &x,
                                                       const char *name) {
  if (!fo_has_name(x, name)) {
    return R_NilValue;
  }

  SEXP value = x[name];
  return Rcpp::Nullable<int>(value);
}

static inline Rcpp::Nullable<double>
fo_ctrl_nullable_double(const Rcpp::List &x, const char *name) {
  if (!fo_has_name(x, name)) {
    return R_NilValue;
  }

  SEXP value = x[name];
  return Rcpp::Nullable<double>(value);
}

// ----------------------------------------------------------------------------
// R callback validation helpers
// ----------------------------------------------------------------------------

static inline double fo_as_finite_scalar(SEXP value, const char *what) {
  if (Rf_isNull(value)) {
    Rcpp::stop("%s returned NULL", what);
  }

  Rcpp::NumericVector x = Rcpp::as<Rcpp::NumericVector>(value);

  if (x.size() != 1) {
    Rcpp::stop("%s must return a numeric scalar", what);
  }

  if (!R_finite(x[0])) {
    Rcpp::stop("%s must return a finite numeric scalar", what);
  }

  return x[0];
}

static inline Eigen::VectorXd fo_as_vector_checked(SEXP value, int n,
                                                   const char *what) {
  if (Rf_isNull(value)) {
    Rcpp::stop("%s returned NULL", what);
  }

  Rcpp::NumericVector x = Rcpp::as<Rcpp::NumericVector>(value);

  if (x.size() != n) {
    Rcpp::stop("%s must return a numeric vector of length %d", what, n);
  }

  Eigen::VectorXd out(n);

  for (int i = 0; i < n; ++i) {
    if (!R_finite(x[i])) {
      Rcpp::stop("%s returned a vector with nonfinite entries", what);
    }

    out[i] = x[i];
  }

  return out;
}

static inline Eigen::MatrixXd fo_as_matrix_checked(SEXP value, int n,
                                                   const char *what) {
  if (Rf_isNull(value)) {
    Rcpp::stop("%s returned NULL", what);
  }

  Rcpp::NumericMatrix x = Rcpp::as<Rcpp::NumericMatrix>(value);

  if (x.nrow() != n || x.ncol() != n) {
    Rcpp::stop("%s must return a numeric %d x %d matrix", what, n, n);
  }

  if (x.size() == 0) {
    return Eigen::MatrixXd(0, 0);
  }

  Eigen::Map<const Eigen::MatrixXd> mapped(x.begin(), n, n);
  Eigen::MatrixXd out = mapped;

  if (!out.array().isFinite().all()) {
    Rcpp::stop("%s returned a matrix with nonfinite entries", what);
  }

  return out;
}

// ----------------------------------------------------------------------------
// Eigen/Rcpp conversion helpers
// ----------------------------------------------------------------------------

static inline Rcpp::NumericVector
fo_make_named_vector(const Eigen::VectorXd &x, SEXP names = R_NilValue) {
  Rcpp::NumericVector out(x.size());

  if (x.size() > 0) {
    Eigen::Map<Eigen::VectorXd>(REAL(out), x.size()) = x;
  }

  if (!Rf_isNull(names) && Rf_length(names) == out.size()) {
    out.attr("names") = names;
  }

  return out;
}

static inline Rcpp::NumericVector
fo_make_named_vector(const Eigen::VectorXd &x,
                     const Rcpp::CharacterVector &names) {
  return fo_make_named_vector(x, static_cast<SEXP>(names));
}

static inline Eigen::VectorXd
fo_numeric_to_eigen(const Rcpp::NumericVector &x) {
  Eigen::VectorXd out(x.size());

  for (R_xlen_t i = 0; i < x.size(); ++i) {
    out[static_cast<Eigen::Index>(i)] = x[i];
  }

  return out;
}

// //
// ---------------------------------------------------------------------------
// Parameter scaling
// ---------------------------------------------------------------------------
// Build a positive parameter scale vector from control$parscale or
// control$parscale_method.
// Scaling convention used throughout the optimizers:
//   theta = z * parscale
// where theta is the original parameter vector and z is the internal optimizer
// vector.
// Under this convention:
//   g_z = g_theta * parscale
//   H_z = diag(parscale) * H_theta * diag(parscale)
// Supported automatic methods:
//   none
// rep(1, p).
//     No scaling;
//     parameters are kept in their original units.
//     Best when parameters are already on comparable numerical scales.
//   start_abs
// pmax(abs(start), 1).
//     Scale by the starting magnitude with a floor of
// 1.0.
//     This is a safe general-purpose method that handles zero starts
//     gracefully.
//     Parameters starting with absolute value below 1 keep unit scale.
//   start_abs_raw
// abs(start).
//     Scale by the absolute starting value with no unit floor.
//     Requires all absolute starting values to be at least
//     control$start_abs_raw_floor.
//     The internal starting values are +/-1 when no automatic clamping is
//     applied.
//     This is useful only when starting values are trustworthy and safely away
//     from zero.
//   grad_abs
// pmax(abs(gradient(start)), gradient_scale_floor).
//     This is sensitivity
// scaling, not gradient-balancing scaling.
//     Under theta = z * parscale,
//     it amplifies high-gradient coordinates in the internal parameterization.
//     It can be useful for trust-region/Newton-style methods when inv_gradient
//     creates scales that are too small.
//     Requires gr.
//     Advanced option.
//   inv_gradient
// 1 / pmax(abs(gradient(start)), gradient_scale_floor).
//     This tries to
//     equalize first-order sensitivity under the theta = z * parscale
// convention, because g_z = g_theta * parscale.
//     Requires gr.
//   hessian_diag
// 1 / sqrt(pmax(abs(diag(Hessian(start))), hessian_scale_floor)).
//     This is
//     diagonal curvature scaling.
//     It is most useful for Newton-type methods when a reliable Hessian is
//     available.
//     Requires hess.
//   hybrid
// sqrt(start_abs * inv_gradient).
//     This is a conservative geometric mean of
//     magnitude-based scaling and inverse-gradient scaling.
//     It is often safer than pure inverse-gradient scaling.
//     Requires gr.
//   hybrid_hessian
// sqrt(start_abs * hessian_diag).
//     This is a conservative geometric mean of
//     magnitude-based scaling and diagonal Hessian scaling.
//     Requires hess.
//   hybrid_full
// pow(start_abs * inv_gradient * hessian_diag, 1/3).
//     This combines
//     parameter magnitude, first-order sensitivity, and diagonal curvature.
//     Requires both gr and hess.
//     This is an advanced internal method for benchmarking Newton/trust
//     workflows.
// If control$parscale is supplied directly, it takes precedence over any
// automatic method and the reported method is "user".
// The supplied scale vector must contain only positive finite values.
// Optional safeguards:
//   control$parscale_min control$parscale_max control$gradient_scale_floor
//   control$hessian_scale_floor control$start_abs_raw_floor
// Final automatically computed scales are clamped to [parscale_min,
// parscale_max].
// User-supplied parscale is validated but not clamped, because it is assumed to
// be intentional.
// @param start Starting parameter values.
// @param control Control list possibly containing `parscale`,
//   `parscale_method`, or scaling safeguards.
// @param method_out Optional output string reporting which method was used.
// @param gr Optional gradient function, required for `grad_abs`,
//   `inv_gradient`, `hybrid`, and `hybrid_full`.
// @param hess Optional Hessian function, required for `hessian_diag`,
//   `hybrid_hessian`, and `hybrid_full`.
// @return Positive numeric vector of parameter scales.

static inline double fo_clamp_double(double x, double lo, double hi) {
  if (x < lo) {
    return lo;
  }
  if (x > hi) {
    return hi;
  }
  return x;
}

static inline Rcpp::NumericVector
fo_make_parscale(const Rcpp::NumericVector &start, const Rcpp::List &control,
                 std::string *method_out = nullptr,
                 Rcpp::Nullable<Rcpp::Function> gr = R_NilValue,
                 Rcpp::Nullable<Rcpp::Function> hess = R_NilValue) {
  const R_xlen_t n = start.size();

  std::string method = "none";
  if (fo_has_name(control, "parscale_method")) {
    method = Rcpp::as<std::string>(control["parscale_method"]);
  } else if (fo_has_name(control, "parscale_methods")) {
    // Backward-compatible alias.
    // Prefer control$parscale_method.
    method = Rcpp::as<std::string>(control["parscale_methods"]);
  }

  const double parscale_min = fo_ctrl_double(control, "parscale_min", 1e-8);
  const double parscale_max = fo_ctrl_double(control, "parscale_max", 1e8);
  const double gradient_floor =
      fo_ctrl_double(control, "gradient_scale_floor", 1e-6);
  const double hessian_floor =
      fo_ctrl_double(control, "hessian_scale_floor", 1e-8);

  if (!R_finite(parscale_min) || parscale_min <= 0.0) {
    Rcpp::stop("control$parscale_min must be positive and finite");
  }
  if (!R_finite(parscale_max) || parscale_max < parscale_min) {
    Rcpp::stop("control$parscale_max must be finite and >= parscale_min");
  }
  if (!R_finite(gradient_floor) || gradient_floor <= 0.0) {
    Rcpp::stop("control$gradient_scale_floor must be positive and finite");
  }
  if (!R_finite(hessian_floor) || hessian_floor <= 0.0) {
    Rcpp::stop("control$hessian_scale_floor must be positive and finite");
  }

  Rcpp::NumericVector parscale(n);

  // -----------------------------------------------------------------------
  // User-supplied parscale takes precedence over all automatic methods.
  // -----------------------------------------------------------------------
  if (fo_has_name(control, "parscale")) {
    SEXP value = control["parscale"];

    if (!Rf_isNull(value)) {
      Rcpp::NumericVector input = Rcpp::as<Rcpp::NumericVector>(value);

      if (input.size() == 1) {
        std::fill(parscale.begin(), parscale.end(), input[0]);
      } else if (input.size() == n) {
        for (R_xlen_t i = 0; i < n; ++i) {
          parscale[i] = input[i];
        }
      } else {
        Rcpp::stop("control$parscale must be a scalar or have length equal to "
                   "length(start)");
      }

      for (R_xlen_t i = 0; i < n; ++i) {
        if (!R_finite(parscale[i]) || parscale[i] <= 0.0) {
          Rcpp::stop("control$parscale must contain positive finite values");
        }
      }

      if (start.hasAttribute("names")) {
        parscale.attr("names") = start.attr("names");
      }

      if (method_out != nullptr) {
        *method_out = "user";
      }

      return parscale;
    }
  }

  // Validate the starting point once for all automatic methods.
  for (R_xlen_t i = 0; i < n; ++i) {
    if (!R_finite(start[i])) {
      Rcpp::stop("start must contain only finite values");
    }
  }

  // -----------------------------------------------------------------------
  // Automatic scaling methods.
  // -----------------------------------------------------------------------
  if (method == "none") {
    std::fill(parscale.begin(), parscale.end(), 1.0);

  } else if (method == "start_abs") {
    for (R_xlen_t i = 0; i < n; ++i) {
      parscale[i] = std::max(std::abs(static_cast<double>(start[i])), 1.0);
    }

  } else if (method == "start_abs_raw") {
    const double raw_floor = fo_ctrl_double(
        control, "start_abs_raw_floor", std::numeric_limits<double>::epsilon());

    if (!R_finite(raw_floor) || raw_floor <= 0.0) {
      Rcpp::stop("control$start_abs_raw_floor must be positive and finite");
    }

    for (R_xlen_t i = 0; i < n; ++i) {
      const double si = std::abs(static_cast<double>(start[i]));

      if (si < raw_floor) {
        Rcpp::stop("start_abs_raw requires all abs(start) values to be >= "
                   "control$start_abs_raw_floor");
      }

      parscale[i] = si;
    }

  } else if (method == "grad_abs" || method == "inv_gradient" ||
             method == "hybrid") {
    if (gr.isNull()) {
      Rcpp::stop("parscale_method = '%s' requires a gradient function",
                 method.c_str());
    }

    Rcpp::Function gr_fun(gr.get());
    Rcpp::NumericVector grad = Rcpp::as<Rcpp::NumericVector>(gr_fun(start));

    if (grad.size() != n) {
      Rcpp::stop("gradient function must return a vector of length %ld",
                 static_cast<long>(n));
    }

    for (R_xlen_t i = 0; i < n; ++i) {
      const double gi = std::abs(static_cast<double>(grad[i]));

      if (!R_finite(gi)) {
        Rcpp::stop("gradient contains nonfinite values at the starting point");
      }

      const double s_grad_abs = std::max(gi, gradient_floor);
      const double s_inv_grad = 1.0 / s_grad_abs;

      if (method == "grad_abs") {
        parscale[i] = s_grad_abs;
      } else if (method == "inv_gradient") {
        parscale[i] = s_inv_grad;
      } else {
        const double s_start =
            std::max(std::abs(static_cast<double>(start[i])), 1.0);
        parscale[i] = std::sqrt(s_start * s_inv_grad);
      }
    }

  } else if (method == "hessian_diag" || method == "hybrid_hessian") {
    if (hess.isNull()) {
      Rcpp::stop("parscale_method = '%s' requires a Hessian function",
                 method.c_str());
    }

    Rcpp::Function hess_fun(hess.get());
    Rcpp::NumericMatrix H = Rcpp::as<Rcpp::NumericMatrix>(hess_fun(start));

    if (H.nrow() != n || H.ncol() != n) {
      Rcpp::stop("Hessian must be a %ld x %ld matrix", static_cast<long>(n),
                 static_cast<long>(n));
    }

    for (R_xlen_t i = 0; i < n; ++i) {
      const double hii = std::abs(static_cast<double>(H(i, i)));

      if (!R_finite(hii)) {
        Rcpp::stop("Hessian diagonal contains nonfinite values at the "
                   "starting point");
      }

      const double s_hess = 1.0 / std::sqrt(std::max(hii, hessian_floor));

      if (method == "hessian_diag") {
        parscale[i] = s_hess;
      } else {
        const double s_start =
            std::max(std::abs(static_cast<double>(start[i])), 1.0);
        parscale[i] = std::sqrt(s_start * s_hess);
      }
    }

  } else if (method == "hybrid_full") {
    if (gr.isNull()) {
      Rcpp::stop(
          "parscale_method = 'hybrid_full' requires a gradient function");
    }
    if (hess.isNull()) {
      Rcpp::stop("parscale_method = 'hybrid_full' requires a Hessian function");
    }

    Rcpp::Function gr_fun(gr.get());
    Rcpp::NumericVector grad = Rcpp::as<Rcpp::NumericVector>(gr_fun(start));

    if (grad.size() != n) {
      Rcpp::stop("gradient function must return a vector of length %ld",
                 static_cast<long>(n));
    }

    Rcpp::Function hess_fun(hess.get());
    Rcpp::NumericMatrix H = Rcpp::as<Rcpp::NumericMatrix>(hess_fun(start));

    if (H.nrow() != n || H.ncol() != n) {
      Rcpp::stop("Hessian must be a %ld x %ld matrix", static_cast<long>(n),
                 static_cast<long>(n));
    }

    for (R_xlen_t i = 0; i < n; ++i) {
      const double gi = std::abs(static_cast<double>(grad[i]));
      const double hii = std::abs(static_cast<double>(H(i, i)));

      if (!R_finite(gi)) {
        Rcpp::stop("gradient contains nonfinite values at the starting point");
      }
      if (!R_finite(hii)) {
        Rcpp::stop("Hessian diagonal contains nonfinite values at the "
                   "starting point");
      }

      const double s_start =
          std::max(std::abs(static_cast<double>(start[i])), 1.0);
      const double s_grad = 1.0 / std::max(gi, gradient_floor);
      const double s_hess = 1.0 / std::sqrt(std::max(hii, hessian_floor));

      parscale[i] = std::pow(s_start * s_grad * s_hess, 1.0 / 3.0);
    }

  } else {
    Rcpp::stop("unknown control$parscale_method '%s'; "
      "expected one of "
               "'none', 'start_abs', 'start_abs_raw', 'grad_abs', "
               "'inv_gradient', 'hessian_diag', 'hybrid', "
               "'hybrid_hessian', or 'hybrid_full'",
               method.c_str());
  }

  // -----------------------------------------------------------------------
  // Final validation and clamping for automatically computed scales.
  // -----------------------------------------------------------------------
  for (R_xlen_t i = 0; i < n; ++i) {
    if (!R_finite(parscale[i]) || parscale[i] <= 0.0) {
      Rcpp::stop("computed parscale must contain positive finite values");
    }

    parscale[i] = fo_clamp_double(parscale[i], parscale_min, parscale_max);
  }

  if (start.hasAttribute("names")) {
    parscale.attr("names") = start.attr("names");
  }

  if (method_out != nullptr) {
    *method_out = method;
  }

  return parscale;
}

// ----------------------------------------------------------------------------
// Result standardization
// ----------------------------------------------------------------------------

// Standardize user-facing result objects across optimizers.
// The numerical kernels may attach algorithm-specific diagnostics, but every
// exported optimizer should expose at least these common fields:
//   par, value, gradient, hessian, convergence, message, iterations, counts,
//   algorithm, maximize, minimize, success, and converged.
static inline Rcpp::List
fo_standardize_result(Rcpp::List out, const char *algorithm, bool maximize) {
  if (!out.containsElementNamed("algorithm")) {
    out["algorithm"] = algorithm;
  }

  out["maximize"] = maximize;
  out["minimize"] = !maximize;

  if (!out.containsElementNamed("value")) {
    if (out.containsElementNamed("objective")) {
      out["value"] = out["objective"];
    } else {
      out["value"] = NA_REAL;
    }
  }

  if (!out.containsElementNamed("gradient")) {
    out["gradient"] = R_NilValue;
  }

  if (!out.containsElementNamed("hessian")) {
    out["hessian"] = R_NilValue;
  }

  if (!out.containsElementNamed("counts")) {
    out["counts"] = Rcpp::IntegerVector::create(
        Rcpp::_["function"] = NA_INTEGER, Rcpp::_["gradient"] = NA_INTEGER,
        Rcpp::_["hessian"] = NA_INTEGER);
  }

  if (!out.containsElementNamed("iterations")) {
    out["iterations"] = NA_INTEGER;
  }

  if (!out.containsElementNamed("convergence")) {
    out["convergence"] = NA_INTEGER;
  }

  if (!out.containsElementNamed("message")) {
    out["message"] = "";
  }

  if (!out.containsElementNamed("success")) {
    bool ok = false;

    if (out.containsElementNamed("convergence")) {
      SEXP conv_sexp = out["convergence"];

      if (!Rf_isNull(conv_sexp)) {
        Rcpp::NumericVector cv = Rcpp::as<Rcpp::NumericVector>(conv_sexp);
        ok = cv.size() > 0 && R_finite(cv[0]) && cv[0] == 0.0;
      }
    }

    out["success"] = ok;
  }

  if (!out.containsElementNamed("converged")) {
    out["converged"] = out["success"];
  }

  return out;
}

// ----------------------------------------------------------------------------
// no convergence warnings
// ----------------------------------------------------------------------------

static inline bool fo_result_success(const Rcpp::List &out) {
  if (out.containsElementNamed("success")) {
    SEXP s = out["success"];
    if (!Rf_isNull(s)) {
      Rcpp::LogicalVector v = Rcpp::as<Rcpp::LogicalVector>(s);
      return v.size() > 0 && v[0] == TRUE;
    }
  }

  if (out.containsElementNamed("convergence")) {
    SEXP c = out["convergence"];
    if (!Rf_isNull(c)) {
      Rcpp::IntegerVector v = Rcpp::as<Rcpp::IntegerVector>(c);
      return v.size() > 0 && v[0] != NA_INTEGER && v[0] == 0;
    }
  }

  return false;
}

static inline std::string fo_result_message(const Rcpp::List &out) {
  if (out.containsElementNamed("message")) {
    SEXP m = out["message"];
    if (!Rf_isNull(m)) {
      Rcpp::CharacterVector v = Rcpp::as<Rcpp::CharacterVector>(m);
      if (v.size() > 0 && v[0] != NA_STRING) {
        return Rcpp::as<std::string>(v[0]);
      }
    }
  }
  return "";
}

static inline int fo_result_convergence(const Rcpp::List &out) {
  if (out.containsElementNamed("convergence")) {
    SEXP c = out["convergence"];
    if (!Rf_isNull(c)) {
      Rcpp::IntegerVector v = Rcpp::as<Rcpp::IntegerVector>(c);
      if (v.size() > 0 && v[0] != NA_INTEGER) {
        return v[0];
      }
    }
  }
  return NA_INTEGER;
}

static inline void fo_warn_if_not_converged(const Rcpp::List &out,
                                            const char *algorithm,
                                            bool warn_nonconvergence = true) {
  if (!warn_nonconvergence) {
    return;
  }

  if (fo_result_success(out)) {
    return;
  }

  const int convergence = fo_result_convergence(out);
  const std::string message = fo_result_message(out);

  if (convergence == NA_INTEGER) {
    Rcpp::warning("%s optimizer did not report successful convergence%s%s",
                  algorithm, message.empty() ? "" : ": ",
                  message.empty() ? "" : message.c_str());
  } else {
    Rcpp::warning("%s optimizer did not converge; "
      "convergence = %d%s%s",
                  algorithm, convergence, message.empty() ? "" : "; message: ",
                  message.empty() ? "" : message.c_str());
  }
}

} // namespace frontier_opt
