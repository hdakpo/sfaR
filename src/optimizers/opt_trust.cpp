// Trust-region optimization for Rcpp/RcppEigen - IMPROVED VERSION
// This implementation is inspired by the trust-region Newton method used by the
// R package 'trust' by Charles J.
// Geyer.
// The original R implementation is distributed under the MIT license.
// This C++/Rcpp translation and extension is intended for use in GPL-licensed R
// packages.
// IMPROVEMENTS:
// - Eigenvalue decomposition caching for efficiency
// - Negative curvature diagnostics without repeated runtime warnings
// - Adaptive radius initialization based on gradient norm
// - Hard case detection with clear handling
// - Better numerical stability checks
// - Performance statistics tracking
// Copyright (C) 2026 K Herve Dakpo
// SPDX-License-Identifier: GPL-3.0-or-later

#include "../include/sfa_native.h"
#include "optimizer_common.h"
#include <RcppEigen.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
namespace opt_trust_detail {

using Eigen::MatrixXd;
using Eigen::SelfAdjointEigenSolver;
using Eigen::VectorXd;

struct NamesInfo {
  bool has_names;
  Rcpp::CharacterVector names;
};

struct ObjectiveEval {
  double value;
  VectorXd gradient;
  MatrixXd hessian;
};

struct InternalEval {
  double f;
  VectorXd g;
  MatrixXd B;
};

struct TrustStep {
  VectorXd p;
  double predicted;
  double step_norm;
  double min_eigenvalue;
  bool boundary;
  bool ok;
  std::string type;
  bool is_hard_case;
  int eigenvalue_age;
};

struct EigenCache {
  VectorXd eigenvalues;
  MatrixXd eigenvectors;
  MatrixXd B_previous;
  int age;
  double B_norm;
};

struct PerformanceStats {
  int total_fn_evals;
  int total_grad_evals;
  int total_hess_evals;
  int rejected_steps;
  int accepted_steps;
  int eigenvalue_decomps;
  int hessian_indefinite_count;
  double min_hessian_eigenvalue;
};

inline bool finite_double(double x) { return std::isfinite(x); }

inline bool finite_vector(const VectorXd &x) { return x.allFinite(); }

inline bool finite_matrix(const MatrixXd &x) { return x.allFinite(); }

bool all_finite_numeric(const Rcpp::NumericVector &x) {
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    if (!std::isfinite(static_cast<double>(x[i])))
      return false;
  }
  return true;
}

NamesInfo get_names_info(const Rcpp::NumericVector &x) {
  NamesInfo out;
  out.has_names = false;
  SEXP nm = x.attr("names");
  if (nm != R_NilValue && Rf_length(nm) == x.size()) {
    out.has_names = true;
    out.names = Rcpp::CharacterVector(nm);
  }
  return out;
}

Rcpp::NumericVector make_named_vector(const VectorXd &x,
                                      const NamesInfo &names) {
  return names.has_names ? frontier_opt::fo_make_named_vector(x, names.names)
                         : frontier_opt::fo_make_named_vector(x);
}

Rcpp::NumericMatrix make_named_matrix(const MatrixXd &x,
                                      const NamesInfo &names) {
  Rcpp::NumericMatrix out(x.rows(), x.cols());
  if (x.size() > 0) {
    // R matrices and Eigen's default dense matrices are both column-major, so
    // this copies the complete matrix without an explicit element loop.
    Eigen::Map<MatrixXd>(REAL(out), x.rows(), x.cols()) = x;
  }
  if (names.has_names && x.rows() == names.names.size() &&
      x.cols() == names.names.size()) {
    Rcpp::rownames(out) = names.names;
    Rcpp::colnames(out) = names.names;
  }
  return out;
}

std::string status_message(int code) {
  switch (code) {
  case 0:
    return "scaled gradient tolerance satisfied";
  case 1:
    return "relative function reduction tolerance satisfied; "
      "check gradient";
  case 2:
    return "predicted model reduction tolerance satisfied; "
      "check gradient";
  case 3:
    return "maximum number of iterations reached";
  case 4:
    return "trust-region radius became too small";
  case 5:
    return "initial objective, gradient, or Hessian evaluation failed";
  case 6:
    return "trust-region subproblem failed or predicted reduction was not "
           "positive";
  case 7:
    return "invalid input or control parameter";
  default:
    return "unknown termination status";
  }
}

void fail_or_false(bool strict, const std::string &msg,
                   std::string *error_message = nullptr) {
  if (error_message != nullptr) {
    *error_message = msg;
  }
  if (strict) {
    Rcpp::stop("%s", msg.c_str());
  }
}

bool eval_objective(Rcpp::Function fn, Rcpp::Function gr, Rcpp::Function hess,
                    const VectorXd &theta, const NamesInfo &names, int dim,
                    ObjectiveEval &out, bool strict,
                    std::string *error_message = nullptr) {
  try {
    Rcpp::NumericVector theta_r = make_named_vector(theta, names);
    const double value = Rcpp::as<double>(fn(theta_r));
    if (!finite_double(value)) {
      fail_or_false(strict, "fn returned a nonfinite value", error_message);
      return false;
    }

    Rcpp::NumericVector grad_r = Rcpp::as<Rcpp::NumericVector>(gr(theta_r));
    if (grad_r.size() != dim) {
      fail_or_false(strict, "fn/gr/hess result 'gradient' has incorrect length",
                    error_message);
      return false;
    }
    if (!all_finite_numeric(grad_r)) {
      fail_or_false(strict,
                    "fn/gr/hess result 'gradient' contains nonfinite values",
                    error_message);
      return false;
    }

    Rcpp::NumericMatrix hess_r = Rcpp::as<Rcpp::NumericMatrix>(hess(theta_r));
    if (hess_r.nrow() != dim || hess_r.ncol() != dim) {
      fail_or_false(strict,
                    "fn/gr/hess result 'hessian' has incorrect dimensions",
                    error_message);
      return false;
    }

    out.value = value;
    out.gradient = Rcpp::as<VectorXd>(grad_r);
    out.hessian = Rcpp::as<MatrixXd>(hess_r);

    if (!finite_vector(out.gradient) || !finite_matrix(out.hessian)) {
      fail_or_false(strict,
                    "fn/gr/hess returned nonfinite gradient or Hessian values",
                    error_message);
      return false;
    }

    // Symmetrize BEFORE and AFTER scaling to catch user-provided asymmetry
    out.hessian = 0.5 * (out.hessian + out.hessian.transpose()).eval();
    return true;
  } catch (Rcpp::exception &e) {
    const std::string msg = std::string("error in fn/gr/hess: ") + e.what();
    if (error_message != nullptr) {
      *error_message = msg;
    }
    if (strict) {
      Rcpp::stop("%s", msg.c_str());
    }
    return false;
  } catch (std::exception &e) {
    const std::string msg = std::string("error in fn/gr/hess: ") + e.what();
    if (error_message != nullptr) {
      *error_message = msg;
    }
    if (strict) {
      Rcpp::stop("%s", msg.c_str());
    }
    return false;
  } catch (...) {
    const std::string msg = "unknown error in fn/gr/hess";
    if (error_message != nullptr) {
      *error_message = msg;
    }
    if (strict) {
      Rcpp::stop("%s", msg.c_str());
    }
    return false;
  }
}

InternalEval to_internal(const ObjectiveEval &eval, const VectorXd &parscale,
                         bool minimize) {
  const int n = eval.gradient.size();
  if (parscale.size() != n) {
    Rcpp::stop(
        "internal error: parscale length does not match gradient length");
  }
  if (!std::isfinite(eval.value) || !eval.gradient.allFinite() ||
      !eval.hessian.allFinite()) {
    Rcpp::stop("internal error: nonfinite objective, gradient, or Hessian");
  }

  const double sgn = minimize ? 1.0 : -1.0;

  InternalEval out;
  out.f = sgn * eval.value;
  out.g.resize(n);
  out.B.resize(n, n);

  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(parscale[i]) || parscale[i] <= 0.0) {
      Rcpp::stop(
          "internal error: parscale must contain positive finite values");
    }
    out.g[i] = sgn * eval.gradient[i] * parscale[i];
  }

  // The user Hessian is symmetrized once in eval_objective().
  // Diagonal scaling by parscale preserves symmetry, so there is no need to
  // symmetrize again here.
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      out.B(i, j) = sgn * eval.hessian(i, j) * parscale[i] * parscale[j];
    }
  }

  if (!std::isfinite(out.f) || !out.g.allFinite() || !out.B.allFinite()) {
    Rcpp::stop("internal error: nonfinite transformed objective, gradient, or "
               "Hessian");
  }

  return out;
}

// Check if Hessian is definitively indefinite
bool is_indefinite_hessian(const VectorXd &eigenvalues, double eig_tol) {
  const double max_abs_eval = std::max(1.0, eigenvalues.cwiseAbs().maxCoeff());
  const double threshold = -eig_tol * std::max(1.0, max_abs_eval);
  return eigenvalues.minCoeff() < threshold;
}

inline double predicted_reduction(const MatrixXd &B, const VectorXd &g,
                                  const VectorXd &p) {
  return -g.dot(p) - 0.5 * p.dot(B * p);
}

VectorXd cauchy_step(const MatrixXd &B, const VectorXd &g, double radius) {
  const int n = g.size();
  VectorXd p = VectorXd::Zero(n);
  const double gnorm = g.norm();
  if (gnorm <= 0.0 || !std::isfinite(gnorm) || radius <= 0.0)
    return p;

  const double gBg = g.dot(B * g);
  double tau;
  if (gBg <= 0.0 || !std::isfinite(gBg)) {
    tau = radius / gnorm;
  } else {
    tau = std::min((gnorm * gnorm) / gBg, radius / gnorm);
  }
  p = -tau * g;
  return p;
}

VectorXd step_for_lambda(const VectorXd &evals, const MatrixXd &Q,
                         const VectorXd &gq, double lambda, double denom_tol,
                         bool *ok) {
  const int n = evals.size();
  VectorXd pq = VectorXd::Zero(n);
  *ok = true;

  for (int i = 0; i < n; ++i) {
    const double denom = evals[i] + lambda;
    if (std::abs(denom) <= denom_tol) {
      if (std::abs(gq[i]) > denom_tol) {
        *ok = false;
        return VectorXd::Zero(n);
      }
      pq[i] = 0.0;
    } else {
      pq[i] = -gq[i] / denom;
    }
  }
  return Q * pq;
}

// Returns ||p(lambda)|| for p(lambda) = -(B + lambda I)^(-1) g.
double norm_for_lambda(const VectorXd &evals, const VectorXd &gq, double lambda,
                       double denom_tol) {
  // Kahan summation improves reproducibility without relying on long double,
  // whose performance varies across platforms.
  double ss = 0.0;
  double c = 0.0;
  for (int i = 0; i < evals.size(); ++i) {
    const double denom = evals[i] + lambda;
    if (std::abs(denom) <= denom_tol) {
      if (std::abs(gq[i]) > denom_tol) {
        return std::numeric_limits<double>::infinity();
      }
      continue;
    }

    const double term = gq[i] / denom;
    const double y = term * term - c;
    const double t = ss + y;
    c = (t - ss) - y;
    ss = t;

    if (!std::isfinite(ss)) {
      return std::numeric_limits<double>::infinity();
    }
  }
  return std::sqrt(std::max(0.0, ss));
}

// IMPROVED: Eigenvalue cache management
bool should_reuse_eigendecomposition(const EigenCache &cache, const MatrixXd &B,
                                     int max_age = 3,
                                     double relative_tol = 0.01) {
  if (cache.age < 0) {
    return false; // Cache empty
  }
  if (cache.age >= max_age) {
    return false; // Cache too old
  }
  if (cache.B_previous.rows() != B.rows() ||
      cache.B_previous.cols() != B.cols()) {
    return false;
  }

  const double B_norm_new = B.norm();
  if (B_norm_new <= std::numeric_limits<double>::epsilon()) {
    return false;
  }

  const double relative_change =
      (B - cache.B_previous).norm() / std::max(1.0, cache.B_norm);
  return std::isfinite(relative_change) && relative_change < relative_tol;
}

TrustStep solve_trust_subproblem(const MatrixXd &B_in, const VectorXd &g,
                                 double radius, EigenCache &eig_cache,
                                 PerformanceStats &stats,
                                 double eig_tol = 1e-12,
                                 bool record_indefinite = true) {
  const int n = g.size();
  TrustStep out;
  out.p = VectorXd::Zero(n);
  out.predicted = 0.0;
  out.step_norm = 0.0;
  out.min_eigenvalue = NA_REAL;
  out.boundary = false;
  out.ok = false;
  out.type = "failed";
  out.is_hard_case = false;
  out.eigenvalue_age = -1;

  if (n == 0 || radius <= 0.0 || !std::isfinite(radius) || !finite_vector(g) ||
      !finite_matrix(B_in)) {
    return out;
  }

  const MatrixXd &B = B_in;
  VectorXd evals;
  MatrixXd Q;

  // Try to reuse eigendecomposition
  if (should_reuse_eigendecomposition(eig_cache, B)) {
    evals = eig_cache.eigenvalues;
    Q = eig_cache.eigenvectors;
    out.eigenvalue_age = eig_cache.age;
    eig_cache.age++;
  } else {
    // Compute new eigendecomposition
    SelfAdjointEigenSolver<MatrixXd> eig(B);
    if (eig.info() != Eigen::Success)
      return out;

    evals = eig.eigenvalues();
    Q = eig.eigenvectors();

    // Update cache
    eig_cache.eigenvalues = evals;
    eig_cache.eigenvectors = Q;
    eig_cache.B_previous = B;
    eig_cache.age = 0;
    eig_cache.B_norm = B.norm();
    out.eigenvalue_age = 0;
    stats.eigenvalue_decomps++;

    // Record negative curvature diagnostics.
    // Indefinite Hessians are not exceptional for a trust-region method;
    // the solver is designed to handle negative curvature.
    // We therefore avoid repeated R warnings inside the iteration loop and
    // expose the information in the result object instead.
    if (record_indefinite && is_indefinite_hessian(evals, eig_tol)) {
      ++stats.hessian_indefinite_count;
      const double min_eig = evals.minCoeff();
      if (!std::isfinite(stats.min_hessian_eigenvalue) ||
          min_eig < stats.min_hessian_eigenvalue) {
        stats.min_hessian_eigenvalue = min_eig;
      }
    }
  }

  const VectorXd gq = Q.transpose() * g;

  const double max_abs_eval = std::max(1.0, evals.cwiseAbs().maxCoeff());
  const double denom_tol =
      std::max(std::numeric_limits<double>::epsilon() * max_abs_eval,
               eig_tol * max_abs_eval);
  const double lambda_min = evals[0];

  out.min_eigenvalue = lambda_min;

  // Positive-definite Hessian and unconstrained Newton step inside the region.
  if (lambda_min > denom_tol) {
    VectorXd pq = (-gq.array() / evals.array()).matrix();
    VectorXd p_newton = Q * pq;
    const double nrm = p_newton.norm();
    if (std::isfinite(nrm) && nrm <= radius * (1.0 + 1e-10)) {
      out.p = p_newton;
      out.step_norm = nrm;
      out.boundary = false;
      out.type = "Newton";
      out.is_hard_case = false;
      out.predicted = predicted_reduction(B, g, out.p);
      out.ok = std::isfinite(out.predicted) && out.predicted >= -1e-12;
      if (out.predicted < 0.0)
        out.predicted = 0.0;
      return out;
    }
  }

  const double lambda_low = std::max(0.0, -lambda_min);

  // Hard/singular case: p(lambda_low) exists and already lies inside the ball.
  bool low_ok = false;
  VectorXd p_low =
      step_for_lambda(evals, Q, gq, lambda_low, denom_tol, &low_ok);
  double n_low =
      low_ok ? p_low.norm() : std::numeric_limits<double>::infinity();

  if (low_ok && std::isfinite(n_low) && n_low <= radius * (1.0 + 1e-10)) {
    out.p = p_low;
    out.step_norm = n_low;
    out.type = "singular";
    out.boundary = false;
    out.is_hard_case = false;

    // If the Hessian has negative curvature, the hard-case global step is on
    // the boundary in the leftmost eigenspace.
    // If the leftmost eigenvalue has multiplicity greater than one, choosing a
    // single active eigenvector is a standard practical simplification;
    // it yields a valid boundary step, although it may not exhaustively search
    // the full leftmost eigenspace.
    if (lambda_min < -denom_tol && n_low < radius) {
      out.is_hard_case = true;
      int active_index = 0;
      for (int i = 0; i < n; ++i) {
        if (std::abs(evals[i] + lambda_low) <= denom_tol) {
          active_index = i;
          break;
        }
      }
      const double extra_sq = std::max(0.0, radius * radius - n_low * n_low);
      const double tau = std::sqrt(extra_sq);
      VectorXd p_plus = p_low + tau * Q.col(active_index);
      VectorXd p_minus = p_low - tau * Q.col(active_index);
      const double pred_plus = predicted_reduction(B, g, p_plus);
      const double pred_minus = predicted_reduction(B, g, p_minus);
      out.p = (pred_plus >= pred_minus) ? p_plus : p_minus;
      out.step_norm = out.p.norm();
      out.type = "hard";
      out.boundary = true;
    }

    out.predicted = predicted_reduction(B, g, out.p);
    out.ok = std::isfinite(out.predicted) && out.predicted >= -1e-12;
    if (out.predicted < 0.0)
      out.predicted = 0.0;
    return out;
  }

  // General boundary case: Find lambda > max(0, -lambda_min) such that
  // ||p(lambda)|| = radius.
  double lo = lambda_low;
  double nlo = norm_for_lambda(evals, gq, lo, denom_tol);
  if (!std::isfinite(nlo)) {
    lo = lambda_low + denom_tol;
    nlo = norm_for_lambda(evals, gq, lo, denom_tol);
  }

  double hi = std::max(1.0, lambda_low + 1.0);
  double nhi = norm_for_lambda(evals, gq, hi, denom_tol);
  int bracket_iter = 0;
  while ((!std::isfinite(nhi) || nhi > radius) && bracket_iter < 200) {
    hi = 2.0 * hi + 1.0;
    nhi = norm_for_lambda(evals, gq, hi, denom_tol);
    ++bracket_iter;
  }

  if (!std::isfinite(nhi) || nhi > radius) {
    VectorXd pc = cauchy_step(B, g, radius);
    out.p = pc;
    out.step_norm = pc.norm();
    out.boundary = true;
    out.type = "Cauchy";
    out.is_hard_case = false;
    out.predicted = predicted_reduction(B, g, out.p);
    out.ok = std::isfinite(out.predicted) && out.predicted > 0.0;
    return out;
  }

  // Bisection: norm decreases as lambda increases.
  // Add max iterations.
  const int max_bisection_iter = 100;
  for (int it = 0; it < max_bisection_iter; ++it) {
    const double mid = lo + 0.5 * (hi - lo);
    const double nmid = norm_for_lambda(evals, gq, mid, denom_tol);
    if (!std::isfinite(nmid) || nmid > radius) {
      lo = mid;
    } else {
      hi = mid;
    }
    const double bisect_tol =
        std::sqrt(std::numeric_limits<double>::epsilon()) *
        std::max(1.0, std::abs(hi));
    if (std::abs(hi - lo) <= bisect_tol)
      break;
  }

  bool ok = false;
  VectorXd p = step_for_lambda(evals, Q, gq, hi, denom_tol, &ok);
  if (!ok || !finite_vector(p)) {
    VectorXd pc = cauchy_step(B, g, radius);
    out.p = pc;
    out.step_norm = pc.norm();
    out.boundary = true;
    out.type = "Cauchy";
    out.is_hard_case = false;
    out.predicted = predicted_reduction(B, g, out.p);
    out.ok = std::isfinite(out.predicted) && out.predicted > 0.0;
    return out;
  }

  out.p = p;
  out.step_norm = p.norm();
  out.boundary = true;
  out.type = "boundary";
  out.is_hard_case = false;
  out.predicted = predicted_reduction(B, g, out.p);
  out.ok = std::isfinite(out.predicted) && out.predicted > 0.0;

  if (!out.ok) {
    VectorXd pc = cauchy_step(B, g, radius);
    const double pred_c = predicted_reduction(B, g, pc);
    if (std::isfinite(pred_c) && pred_c > 0.0) {
      out.p = pc;
      out.step_norm = pc.norm();
      out.boundary = true;
      out.type = "Cauchy";
      out.is_hard_case = false;
      out.predicted = pred_c;
      out.ok = true;
    }
  }

  return out;
}

// Relative scaled gradient measure in the internally minimized, scaled
// coordinates.
// This is unitless and more stable for likelihoods with large absolute values.
double scaled_gradient_measure(const VectorXd &g_scaled, double f_internal) {
  if (g_scaled.size() == 0)
    return 0.0;
  return g_scaled.lpNorm<Eigen::Infinity>() / (std::abs(f_internal) + 1.0);
}

Rcpp::DataFrame make_trace_df(
    const std::vector<int> &iter, const std::vector<double> &value,
    const std::vector<double> &radius, const std::vector<double> &rho,
    const std::vector<double> &predicted, const std::vector<double> &actual,
    const std::vector<double> &step_norm,
    const std::vector<double> &grad_measure, const std::vector<int> &accept,
    const std::vector<std::string> &step_type,
    const std::vector<int> &is_hard_case) {
  return Rcpp::DataFrame::create(
      Rcpp::Named("iteration") = iter, Rcpp::Named("value") = value,
      Rcpp::Named("radius") = radius, Rcpp::Named("rho") = rho,
      Rcpp::Named("predicted_reduction") = predicted,
      Rcpp::Named("actual_reduction") = actual,
      Rcpp::Named("step_norm") = step_norm,
      Rcpp::Named("scaled_gradient") = grad_measure,
      Rcpp::Named("accept") = accept, Rcpp::Named("step_type") = step_type,
      Rcpp::Named("is_hard_case") = is_hard_case,
      Rcpp::Named("stringsAsFactors") = false);
}

} // namespace opt_trust_detail

// Trust-region Newton optimization using value, gradient, and Hessian
// Minimize or maximize a smooth objective function using a trust-region Newton
// method.
// The objective function must return a list with components `value`,
// `gradient`, and `hessian` evaluated at the supplied parameter vector.
// IMPROVEMENTS IN THIS VERSION:
// - Eigenvalue decomposition caching for efficiency
// - Automatic negative-curvature diagnostics without warning spam
// - Adaptive trust region initialization based on gradient
// - Explicit hard case detection in subproblem solver
// - Performance statistics tracking
Rcpp::List
trust_cpp_impl(Rcpp::Function fn, Rcpp::Function gr, Rcpp::Function hess,
               Rcpp::NumericVector parinit,
               Rcpp::Nullable<double> rinit = R_NilValue, double rmax = 100.0,
               Rcpp::Nullable<Rcpp::NumericVector> parscale = R_NilValue,
               int iterlim = 100, double fterm = 1e-8, double mterm = 1e-8,
               bool minimize = true, bool blather = false,
               bool print_iter = false, double gtol = 1e-8, int trace_every = 1,
               bool return_trace = false, double eta_accept = 1e-4,
               double eta_shrink = 0.25, double eta_expand = 0.75,
               double shrink = 0.25, double expand = 2.0,
               double min_radius = 1e-12, bool warn_indefinite = false,
               int eig_cache_age = 3) {
  using namespace opt_trust_detail;
  using Eigen::MatrixXd;
  using Eigen::VectorXd;

  const int n = static_cast<int>(parinit.size());

  if (n <= 0)
    Rcpp::stop("parinit must have positive length");
  if (!all_finite_numeric(parinit))
    Rcpp::stop("parinit must contain only finite values");
  if (!std::isfinite(rmax) || rmax <= 0.0)
    Rcpp::stop("rmax must be positive and finite");
  if (iterlim < 0)
    Rcpp::stop("iterlim must be nonnegative");
  if (!std::isfinite(fterm) || fterm < 0.0)
    Rcpp::stop("fterm must be nonnegative and finite");
  if (!std::isfinite(mterm) || mterm < 0.0)
    Rcpp::stop("mterm must be nonnegative and finite");
  if (!std::isfinite(gtol) || gtol < 0.0)
    Rcpp::stop("gtol must be nonnegative and finite");
  if (trace_every <= 0)
    Rcpp::stop("trace_every must be positive");
  if (!std::isfinite(eta_accept) || !std::isfinite(eta_shrink) ||
      !std::isfinite(eta_expand)) {
    Rcpp::stop("eta_accept, eta_shrink, and eta_expand must be finite");
  }
  if (!(eta_accept >= 0.0 && eta_accept < 1.0))
    Rcpp::stop("eta_accept must be in [0, 1)");
  if (!(eta_shrink > eta_accept && eta_shrink < eta_expand &&
        eta_expand < 1.0)) {
    Rcpp::stop("require eta_accept < eta_shrink < eta_expand < 1");
  }
  if (!std::isfinite(shrink) || shrink <= 0.0 || shrink >= 1.0)
    Rcpp::stop("shrink must be in (0, 1)");
  if (!std::isfinite(expand) || expand <= 1.0)
    Rcpp::stop("expand must be greater than 1");
  if (!std::isfinite(min_radius) || min_radius <= 0.0)
    Rcpp::stop("min_radius must be positive and finite");

  const NamesInfo names = get_names_info(parinit);

  VectorXd theta = Rcpp::as<VectorXd>(parinit);
  VectorXd scale = VectorXd::Ones(n);

  if (parscale.isNotNull()) {
    Rcpp::NumericVector ps(parscale.get());
    if (ps.size() == 1) {
      if (!std::isfinite(static_cast<double>(ps[0])) || ps[0] <= 0.0) {
        Rcpp::stop("parscale must contain positive finite values");
      }
      scale.setConstant(static_cast<double>(ps[0]));
    } else if (ps.size() == n) {
      if (!all_finite_numeric(ps))
        Rcpp::stop("parscale must contain only finite values");
      for (int i = 0; i < n; ++i) {
        if (ps[i] <= 0.0)
          Rcpp::stop("parscale must contain positive finite values");
        scale[i] = ps[i];
      }
    } else {
      Rcpp::stop("parscale must be either length 1 or length(parinit)");
    }
  }

  ObjectiveEval current;
  PerformanceStats stats;
  stats.total_fn_evals = 0;
  stats.total_grad_evals = 0;
  stats.total_hess_evals = 0;
  stats.rejected_steps = 0;
  stats.accepted_steps = 0;
  stats.eigenvalue_decomps = 0;
  stats.hessian_indefinite_count = 0;
  stats.min_hessian_eigenvalue = R_PosInf;

  if (!eval_objective(fn, gr, hess, theta, names, n, current, true)) {
    return Rcpp::List::create(
        Rcpp::Named("par") = make_named_vector(theta, names),
        Rcpp::Named("argument") = make_named_vector(theta, names),
        Rcpp::Named("value") = NA_REAL, Rcpp::Named("convergence") = 5,
        Rcpp::Named("message") = status_message(5),
        Rcpp::Named("success") = false, Rcpp::Named("converged") = false,
        Rcpp::Named("iterations") = 0);
  }
  stats.total_fn_evals = 1;
  stats.total_grad_evals = 1;
  stats.total_hess_evals = 1;

  // IMPROVED: Adaptive radius initialization based on gradient norm
  double radius_init = 1.0;
  if (rinit.isNotNull()) {
    radius_init = Rcpp::as<double>(rinit.get());
    if (!std::isfinite(radius_init) || radius_init <= 0.0)
      Rcpp::stop("rinit must be positive and finite");
  } else {
    // Adaptive initialization: 0.1 * ||gradient||
    InternalEval internal = to_internal(current, scale, minimize);
    const double gnorm = internal.g.norm();
    radius_init = std::max(0.1, std::min(100.0, 0.1 * gnorm));
  }

  if (radius_init > rmax)
    Rcpp::stop("rinit must be less than or equal to rmax");

  double radius = radius_init;
  int convergence = 3;
  bool success = false;
  int iterations = 0;
  double last_rho = NA_REAL;
  double last_pred = NA_REAL;
  double last_actual = NA_REAL;
  double last_grad_measure = NA_REAL;
  double last_step_norm = 0.0;
  double last_min_eigenvalue = NA_REAL;
  std::string last_step_type = "initial";
  bool last_is_hard_case = false;
  std::string last_trial_eval_error = "";

  std::vector<int> trace_iter;
  std::vector<double> trace_value;
  std::vector<double> trace_radius;
  std::vector<double> trace_rho;
  std::vector<double> trace_pred;
  std::vector<double> trace_actual;
  std::vector<double> trace_step_norm;
  std::vector<double> trace_grad_measure;
  std::vector<int> trace_accept;
  std::vector<std::string> trace_step_type;
  std::vector<int> trace_is_hard_case;
  std::vector<VectorXd> trace_theta;

  // Initialize eigenvalue cache
  EigenCache eig_cache;
  eig_cache.age = -1;
  eig_cache.B_norm = 0.0;

  if (print_iter) {
    Rprintf("Trust-region Newton optimization\n");
    Rprintf("iter\tvalue\tradius\trho\tstep\taccept\tstep_norm\tscaled_grad\n");
  }

  if (return_trace || blather) {
    // Record iteration 0.
    // This recomputes the internal-scaled representation for clarity;
    // the cost is negligible relative to R callback evaluations.
    InternalEval initial_internal = to_internal(current, scale, minimize);
    trace_iter.push_back(0);
    trace_value.push_back(current.value);
    trace_radius.push_back(radius);
    trace_rho.push_back(NA_REAL);
    trace_pred.push_back(NA_REAL);
    trace_actual.push_back(NA_REAL);
    trace_step_norm.push_back(0.0);
    trace_grad_measure.push_back(
        scaled_gradient_measure(initial_internal.g, initial_internal.f));
    trace_accept.push_back(NA_INTEGER);
    trace_step_type.push_back("initial");
    trace_is_hard_case.push_back(0);
    if (blather) {
      trace_theta.push_back(theta);
    }
  }

  for (int iter = 0; iter < iterlim; ++iter) {
    Rcpp::checkUserInterrupt();

    InternalEval internal = to_internal(current, scale, minimize);
    last_grad_measure = scaled_gradient_measure(internal.g, internal.f);

    TrustStep step =
        solve_trust_subproblem(internal.B, internal.g, radius, eig_cache, stats,
                               1e-12, warn_indefinite);
    last_pred = step.predicted;
    last_step_norm = step.step_norm;
    last_min_eigenvalue = step.min_eigenvalue;
    last_step_type = step.type;
    last_is_hard_case = step.is_hard_case;

    iterations = iter + 1;

    if (!step.ok || !std::isfinite(step.predicted) || step.predicted <= 0.0) {
      convergence = 6;
      success = false;
      break;
    }

    VectorXd theta_try = theta + scale.cwiseProduct(step.p);

    ObjectiveEval trial;
    std::string trial_eval_error;
    bool eval_ok = eval_objective(fn, gr, hess, theta_try, names, n, trial,
                                  false, &trial_eval_error);
    stats.total_fn_evals++;
    stats.total_grad_evals++;
    stats.total_hess_evals++;

    double rho = -std::numeric_limits<double>::infinity();
    double actual = -std::numeric_limits<double>::infinity();
    bool accept = false;

    if (eval_ok) {
      InternalEval trial_internal = to_internal(trial, scale, minimize);
      actual = internal.f - trial_internal.f;
      rho = actual / step.predicted;
      accept = std::isfinite(rho) && rho > eta_accept;
    }

    if (!eval_ok) {
      last_trial_eval_error = trial_eval_error;
    }

    last_rho = rho;
    last_actual = actual;

    if (!eval_ok || !std::isfinite(rho) || rho < eta_shrink) {
      radius = std::max(min_radius, shrink * radius);
    } else if (rho > eta_expand && step.boundary) {
      radius = std::min(rmax, expand * radius);
    }

    if (accept) {
      ++stats.accepted_steps;
      theta = theta_try;
      current = trial;
      InternalEval accepted_internal = to_internal(current, scale, minimize);
      last_grad_measure =
          scaled_gradient_measure(accepted_internal.g, accepted_internal.f);
    } else {
      ++stats.rejected_steps;
    }

    const bool record_this =
        blather || ((return_trace || print_iter) &&
                    (((iter + 1) % trace_every == 0) || accept));
    if (record_this) {
      trace_iter.push_back(iter + 1);
      trace_value.push_back(current.value);
      trace_radius.push_back(radius);
      trace_rho.push_back(rho);
      trace_pred.push_back(step.predicted);
      trace_actual.push_back(actual);
      trace_step_norm.push_back(step.step_norm);
      trace_grad_measure.push_back(last_grad_measure);
      trace_accept.push_back(accept ? 1 : 0);
      trace_step_type.push_back(step.type);
      trace_is_hard_case.push_back(step.is_hard_case ? 1 : 0);
      if (blather)
        trace_theta.push_back(theta);
    }

    if (print_iter && (((iter + 1) % trace_every == 0) || accept)) {
      Rprintf("%d\t%.6e\t%.6e\t%.6e\t%s\t%s\t%.6e\t%.6e\n", iter + 1,
              current.value, radius, rho, step.type.c_str(),
              accept ? "yes" : "no", step.step_norm, last_grad_measure);
    }

    if (accept) {
      const double scale_f = std::abs(internal.f) + 1.0;
      if (last_grad_measure <= gtol) {
        convergence = 0;
        success = true;
        break;
      }
      if (std::abs(actual) <= fterm * scale_f) {
        convergence = 1;
        success = true;
        break;
      }
      if (step.predicted <= mterm * scale_f) {
        convergence = 2;
        success = true;
        break;
      }
    }

    if (radius <= min_radius * (1.0 + 1e-12)) {
      convergence = 4;
      success = false;
      break;
    }
  }

  if (iterlim == 0) {
    InternalEval internal = to_internal(current, scale, minimize);
    last_grad_measure = scaled_gradient_measure(internal.g, internal.f);
    if (last_grad_measure <= gtol) {
      convergence = 0;
      success = true;
      iterations = 0;
    }
  }

  if (print_iter) {
    const std::string msg = status_message(convergence);
    Rprintf("Optimization %s after %d iterations: %s\n",
            success ? "converged" : "stopped", iterations, msg.c_str());
  }

  InternalEval final_internal = to_internal(current, scale, minimize);
  const double final_scaled_gradient =
      scaled_gradient_measure(final_internal.g, final_internal.f);
  const double final_gradient_norm = current.gradient.norm();

  if (warn_indefinite && stats.hessian_indefinite_count > 0) {
    Rcpp::warning(
        "negative curvature was detected in %d trust-region iteration(s); "
        "see result diagnostics",
        stats.hessian_indefinite_count);
  }

  Rcpp::NumericVector par_out = make_named_vector(theta, names);
  Rcpp::NumericVector grad_out = make_named_vector(current.gradient, names);
  Rcpp::NumericMatrix hess_out = make_named_matrix(current.hessian, names);

  Rcpp::IntegerVector counts =
      Rcpp::IntegerVector::create(Rcpp::Named("fn") = stats.total_fn_evals,
                                  Rcpp::Named("gr") = stats.total_grad_evals,
                                  Rcpp::Named("hess") = stats.total_hess_evals);

  Rcpp::List result = Rcpp::List::create(
      Rcpp::Named("par") = par_out, Rcpp::Named("argument") = par_out,
      Rcpp::Named("value") = current.value, Rcpp::Named("gradient") = grad_out,
      Rcpp::Named("hessian") = hess_out, Rcpp::Named("counts") = counts,
      Rcpp::Named("iterations") = iterations,
      Rcpp::Named("convergence") = convergence,
      Rcpp::Named("trust_status") = convergence,
      Rcpp::Named("message") = status_message(convergence),
      Rcpp::Named("success") = success, Rcpp::Named("converged") = success,
      Rcpp::Named("minimize") = minimize, Rcpp::Named("maximize") = !minimize,
      Rcpp::Named("radius") = radius, Rcpp::Named("rho") = last_rho,
      Rcpp::Named("predicted_reduction") = last_pred,
      Rcpp::Named("actual_reduction") = last_actual,
      Rcpp::Named("last_trial_eval_error") =
          (last_trial_eval_error.empty()
               ? Rcpp::CharacterVector::create(NA_STRING)
               : Rcpp::CharacterVector::create(last_trial_eval_error)),
      Rcpp::Named("accepted_steps") = stats.accepted_steps,
      Rcpp::Named("rejected_steps") = stats.rejected_steps,
      Rcpp::Named("scaled_gradient") = final_scaled_gradient,
      Rcpp::Named("gradient_norm") = final_gradient_norm,
      Rcpp::Named("step_norm") = last_step_norm,
      Rcpp::Named("min_eigenvalue") = last_min_eigenvalue,
      Rcpp::Named("step_type") = last_step_type,
      Rcpp::Named("is_hard_case") = last_is_hard_case,
      Rcpp::Named("parscale") = make_named_vector(scale, names),
      Rcpp::Named("rinit") = radius_init, Rcpp::Named("rmax") = rmax,
      Rcpp::Named("fterm") = fterm, Rcpp::Named("mterm") = mterm,
      Rcpp::Named("gtol") = gtol,
      Rcpp::Named("negative_curvature_detected") =
          stats.hessian_indefinite_count > 0,
      Rcpp::Named("negative_curvature_count") = stats.hessian_indefinite_count,
      Rcpp::Named("min_hessian_eigenvalue") = stats.hessian_indefinite_count > 0
                                                  ? stats.min_hessian_eigenvalue
                                                  : NA_REAL,
      Rcpp::Named("warn_indefinite") = warn_indefinite,
      Rcpp::Named("performance_stats") = Rcpp::List::create(
          Rcpp::Named("total_fn_evals") = stats.total_fn_evals,
          Rcpp::Named("total_grad_evals") = stats.total_grad_evals,
          Rcpp::Named("total_hess_evals") = stats.total_hess_evals,
          Rcpp::Named("eigenvalue_decomps") = stats.eigenvalue_decomps,
          Rcpp::Named("hessian_indefinite_count") =
              stats.hessian_indefinite_count,
          Rcpp::Named("min_hessian_eigenvalue") =
              stats.hessian_indefinite_count > 0 ? stats.min_hessian_eigenvalue
                                                 : NA_REAL));

  if (return_trace) {
    result["trace"] = make_trace_df(
        trace_iter, trace_value, trace_radius, trace_rho, trace_pred,
        trace_actual, trace_step_norm, trace_grad_measure, trace_accept,
        trace_step_type, trace_is_hard_case);
  }

  if (blather) {
    const int nr = static_cast<int>(trace_theta.size());
    Rcpp::NumericMatrix argpath(nr, n);
    for (int i = 0; i < nr; ++i) {
      for (int j = 0; j < n; ++j)
        argpath(i, j) = trace_theta[i][j];
    }
    if (names.has_names)
      Rcpp::colnames(argpath) = names.names;

    result["argpath"] = argpath;
    result["steptype"] = Rcpp::wrap(trace_step_type);
    result["accept"] = Rcpp::wrap(trace_accept);
    result["r"] = Rcpp::wrap(trace_radius);
    result["rho_path"] = Rcpp::wrap(trace_rho);
    result["valpath"] = Rcpp::wrap(trace_value);
    result["stepnorm"] = Rcpp::wrap(trace_step_norm);
  }

  return result;
}

// Package-internal direct API.
// Trust-region Newton requires both gradient and Hessian callbacks.
// Trust-region Newton optimizer backend.
Rcpp::List sfa_native::trust_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                                 Rcpp::Nullable<Rcpp::Function> gr,
                                 Rcpp::Nullable<Rcpp::Function> hess,
                                 bool maximize,
                                 Rcpp::Nullable<Rcpp::List> control) {
  if (gr.isNull() || hess.isNull()) {
    Rcpp::stop("trust_cpp requires both gr and hess");
  }

  if (start.size() == 0) {
    Rcpp::stop("start must have positive length");
  }

  Rcpp::Function gr_fun = Rcpp::as<Rcpp::Function>(gr.get());
  Rcpp::Function hess_fun = Rcpp::as<Rcpp::Function>(hess.get());

  Rcpp::List ctrl = frontier_opt::fo_make_control(control);

  if (frontier_opt::fo_has_name(ctrl, "maximize")) {
    maximize = frontier_opt::fo_ctrl_bool(ctrl, "maximize", maximize);
  }

  const bool minimize = !maximize;

  std::string parscale_method;
  Rcpp::NumericVector parscale =
      frontier_opt::fo_make_parscale(start, ctrl, &parscale_method, gr, hess);

  const int iterlim = frontier_opt::fo_ctrl_int(
      ctrl, "iterlim", frontier_opt::fo_ctrl_int(ctrl, "maxit", 100));

  Rcpp::List out = trust_cpp_impl(
      fn, gr_fun, hess_fun, start,
      frontier_opt::fo_ctrl_nullable_double(ctrl, "rinit"),
      frontier_opt::fo_ctrl_double(ctrl, "rmax", 100.0),
      Rcpp::Nullable<Rcpp::NumericVector>(parscale), iterlim,
      frontier_opt::fo_ctrl_double(ctrl, "fterm", 1e-8),
      frontier_opt::fo_ctrl_double(ctrl, "mterm", 1e-8), minimize,
      frontier_opt::fo_ctrl_bool(ctrl, "blather", false),
      frontier_opt::fo_ctrl_bool(
          ctrl, "print_iter",
          frontier_opt::fo_ctrl_int(ctrl, "print_level", 0) > 0),
      frontier_opt::fo_ctrl_double(ctrl, "gtol", 1e-8),
      frontier_opt::fo_ctrl_int(ctrl, "trace_every", 1),
      frontier_opt::fo_ctrl_bool(ctrl, "return_trace", false),
      frontier_opt::fo_ctrl_double(ctrl, "eta_accept", 1e-4),
      frontier_opt::fo_ctrl_double(ctrl, "eta_shrink", 0.25),
      frontier_opt::fo_ctrl_double(ctrl, "eta_expand", 0.75),
      frontier_opt::fo_ctrl_double(ctrl, "shrink", 0.25),
      frontier_opt::fo_ctrl_double(ctrl, "expand", 2.0),
      frontier_opt::fo_ctrl_double(ctrl, "min_radius", 1e-12),
      frontier_opt::fo_ctrl_bool(ctrl, "warn_indefinite", false),
      frontier_opt::fo_ctrl_int(ctrl, "eig_cache_age", 3));

  out["parscale_method"] = parscale_method;
  out["maxit"] = iterlim;
  out["iterlim"] = iterlim;

  // fo_standardize_result only fills missing common fields;
  // explicit trust fields such as message, success, and converged are
  // preserved.
  out = frontier_opt::fo_standardize_result(out, "Trust-region", maximize);

  const int convergence = frontier_opt::fo_result_convergence(out);
  const std::string message = frontier_opt::fo_result_message(out);

  const bool gradient_converged = (convergence == 0);

  // Trust implementations may use different internal codes for iteration limit
  // termination.
  // Use both convergence/message diagnostics so this field remains stable if
  // mappings change.
  bool max_iterations_reached = false;
  if (out.containsElementNamed("iterations")) {
    Rcpp::IntegerVector it = Rcpp::as<Rcpp::IntegerVector>(out["iterations"]);
    max_iterations_reached =
        it.size() > 0 && it[0] != NA_INTEGER && it[0] >= iterlim;
  }

  if (!message.empty()) {
    std::string lower_message = message;
    std::transform(
        lower_message.begin(), lower_message.end(), lower_message.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

    if (lower_message.find("maximum") != std::string::npos &&
        lower_message.find("iteration") != std::string::npos) {
      max_iterations_reached = true;
    }
  }

  out["gradient_converged"] = gradient_converged;
  out["max_iterations_reached"] = max_iterations_reached;
  out["hit_max_iterations"] = max_iterations_reached;

  const bool warn_nonconvergence = frontier_opt::fo_ctrl_bool(
      ctrl, "warn_nonconvergence",
      frontier_opt::fo_ctrl_bool(ctrl, "warn", true));

  frontier_opt::fo_warn_if_not_converged(out, "Trust-region",
                                         warn_nonconvergence);

  return out;
}
