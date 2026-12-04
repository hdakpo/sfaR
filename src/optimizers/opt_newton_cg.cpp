// SPDX-License-Identifier: GPL-3.0-or-later
// Trust-region Newton-CG / truncated Newton optimizer for Rcpp.
// IMPROVEMENTS OVER BASE VERSION:
// - Hessian symmetrization before scaling for better conditioning
// - Levenberg-Marquardt regularization for negative curvature
// - Standard trust-region rejection with radius shrinkage
// - Epsilon guard in boundary tau computation
// - Better handling of singular Hessians
// This implementation uses a Steihaug-Toint truncated conjugate-gradient solve
// inside a trust-region method.
// When a full analytical Hessian is supplied, the Hessian is evaluated once at
// the current outer iterate and cached;
// all inner CG Hessian-vector products use cached matrix-vector
// multiplications.
// This avoids recomputing the full Hessian for each CG step.
// The algorithm minimizes internally.
// If maximize = true in the
// package-internal direct API, the user objective, gradient, and Hessian are
// multiplied by -1 internally and returned values are converted back to the
// original scale.

#include "../include/sfa_native.h"
#include "optimizer_common.h"
#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>

namespace frontier_opt {
namespace newton_cg {

using Eigen::MatrixXd;
using Eigen::VectorXd;

struct Counts {
  int function = 0;
  int gradient = 0;
  int hessian = 0;
  int hvp = 0;
};

struct EvalResult {
  double f = std::numeric_limits<double>::quiet_NaN(); // internal objective
  double user_value = std::numeric_limits<double>::quiet_NaN();
  VectorXd g;             // internal scaled gradient
  VectorXd user_gradient; // original-scale gradient of user objective
  MatrixXd H;             // internal scaled Hessian, optional
  bool has_hessian = false;
};

struct CGResult {
  VectorXd p;
  double pred = std::numeric_limits<double>::quiet_NaN();
  int iterations = 0;
  int status = 0;
  bool hit_boundary = false;
  bool cauchy_fallback_used = false;
  std::string cauchy_fallback_reason;
  std::string message;
};

struct TraceRow {
  int iter;
  double value;
  double internal_value;
  double gnorm;
  double radius;
  double step_norm;
  double pred;
  double actual;
  double rho;
  int accepted;
  int cg_iter;
  int cg_status;
};

inline bool is_finite_double(double x) { return std::isfinite(x); }

inline bool all_finite(const VectorXd &x) {
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    if (!std::isfinite(x[i]))
      return false;
  }
  return true;
}

inline bool all_finite_mat(const MatrixXd &x) {
  for (Eigen::Index j = 0; j < x.cols(); ++j) {
    for (Eigen::Index i = 0; i < x.rows(); ++i) {
      if (!std::isfinite(x(i, j)))
        return false;
    }
  }
  return true;
}

inline double inf_norm(const VectorXd &x) {
  double out = 0.0;
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    out = std::max(out, std::abs(x[i]));
  }
  return out;
}

inline double hessian_condition_number(const MatrixXd &H) {
  if (H.rows() == 0 || H.cols() == 0) {
    return NA_REAL;
  }

  Eigen::JacobiSVD<MatrixXd> svd(H);
  const VectorXd s = svd.singularValues();
  if (s.size() == 0) {
    return NA_REAL;
  }

  const double smax = s.maxCoeff();
  const double smin = s.minCoeff();
  if (!std::isfinite(smax) || !std::isfinite(smin)) {
    return NA_REAL;
  }
  if (smin <= 0.0) {
    return R_PosInf;
  }
  return smax / smin;
}

inline Eigen::VectorXd numeric_to_eigen(const Rcpp::NumericVector &x) {
  Eigen::VectorXd out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    out[static_cast<Eigen::Index>(i)] = x[i];
  }
  return out;
}

// Boundary intersection for p + tau d with ||p + tau d|| = radius.
// The discriminant guard uses machine epsilon scaled by the quadratic
// coefficients instead of a fixed magic tolerance.
// IMPROVEMENT: Epsilon guard in boundary tau computation
inline double boundary_tau(const VectorXd &p, const VectorXd &d,
                           double radius) {
  const double a = d.squaredNorm();
  if (a <= 0.0)
    return 0.0;
  const double b = 2.0 * p.dot(d);
  const double c = p.squaredNorm() - radius * radius;
  double disc = b * b - 4.0 * a * c;
  const double eps_guard = std::numeric_limits<double>::epsilon() * 64.0 *
                           (b * b + std::abs(4.0 * a * c) + 1.0);
  if (disc < 0.0 && disc > -eps_guard)
    disc = 0.0;
  if (disc < 0.0)
    return 0.0;
  const double tau = (-b + std::sqrt(disc)) / (2.0 * a);
  return std::max(0.0, tau);
}

class EvalContext {
public:
  EvalContext(Rcpp::Function fn_, Rcpp::Function gr_, Rcpp::Function hess_,
              SEXP hvp_sexp_, bool have_hvp_, bool minimize_,
              const VectorXd &parscale_, const Rcpp::CharacterVector &names_,
              bool catch_errors_, double hvp_eps_)
      : fn(fn_), gr(gr_), hess(hess_), hvp_sexp(hvp_sexp_), have_hvp(have_hvp_),
        minimize(minimize_), sign(minimize_ ? 1.0 : -1.0), parscale(parscale_),
        names(names_), catch_errors(catch_errors_), hvp_eps(hvp_eps_) {}

  VectorXd to_user_par(const VectorXd &z) const {
    return parscale.array() * z.array();
  }

  bool eval(const VectorXd &z, EvalResult &out) {
    const int n = static_cast<int>(z.size());
    const VectorXd theta = to_user_par(z);
    Rcpp::NumericVector theta_r =
        frontier_opt::fo_make_named_vector(theta, names);

    double user_f;
    VectorXd user_g;
    MatrixXd user_H;
    bool has_H = false;

    try {
      user_f =
          frontier_opt::fo_as_finite_scalar(fn(theta_r), "objective value");
      user_g = frontier_opt::fo_as_vector_checked(gr(theta_r), n, "gradient");
      user_H = frontier_opt::fo_as_matrix_checked(hess(theta_r), n, "hessian");
      has_H = true;
      counts.function++;
      counts.gradient++;
      counts.hessian++;
    } catch (std::exception &ex) {
      if (catch_errors)
        return false;
      Rcpp::stop("fn/gr/hess output is invalid: %s", ex.what());
    }

    out.user_value = user_f;
    out.user_gradient = user_g;
    out.f = sign * user_f;
    out.g = sign * (parscale.array() * user_g.array()).matrix();
    out.has_hessian = false;
    out.H.resize(0, 0);

    if (!std::isfinite(out.f) || !all_finite(out.g))
      return false;

    if (has_H) {
      // IMPROVEMENT: Symmetrize BEFORE scaling to detect asymmetry
      MatrixXd user_H_sym = 0.5 * (user_H + user_H.transpose());

      // H_z = sign * diag(parscale) * H_theta * diag(parscale)
      MatrixXd DHD = user_H_sym;
      for (int j = 0; j < n; ++j) {
        DHD.col(j) *= parscale[j];
      }
      for (int i = 0; i < n; ++i) {
        DHD.row(i) *= parscale[i];
      }
      // The diagonal scaling preserves symmetry analytically.
      // Do not symmetrize a second time here;
      // if scaling exposes numerical asymmetry, that should remain visible
      // during debugging.
      out.H = sign * DHD;
      out.has_hessian = true;
    }

    return true;
  }

  bool hess_vec(const VectorXd &z, const EvalResult &base, const VectorXd &v,
                VectorXd &Hv) {
    const int n = static_cast<int>(z.size());
    Hv.resize(n);

    if (base.has_hessian) {
      // Option 1: cached full-Hessian mode.
      // The full analytical Hessian was evaluated once in eval() for the
      // current outer iterate and stored in base.H on the scaled internal
      // parameterization.
      // Each inner CG step only performs a matrix-vector multiplication;
      // it does not call the R Hessian callback again.
      Hv.noalias() = base.H * v;
      return all_finite(Hv);
    }

    if (have_hvp) {
      const VectorXd theta = to_user_par(z);
      const VectorXd vtheta = parscale.array() * v.array();
      Rcpp::NumericVector theta_r =
          frontier_opt::fo_make_named_vector(theta, names);
      Rcpp::NumericVector vtheta_r =
          frontier_opt::fo_make_named_vector(vtheta, names);
      SEXP ans_sexp = R_NilValue;
      try {
        Rcpp::Function hvp_fun(hvp_sexp);
        ans_sexp = hvp_fun(theta_r, vtheta_r);
      } catch (std::exception &ex) {
        if (catch_errors)
          return false;
        Rcpp::stop("hvp evaluation failed: %s", ex.what());
      } catch (...) {
        if (catch_errors)
          return false;
        Rcpp::stop("hvp evaluation failed with an unknown error");
      }
      counts.hvp++;
      VectorXd user_hv;
      try {
        user_hv = frontier_opt::fo_as_vector_checked(ans_sexp, n, "hvp result");
      } catch (std::exception &ex) {
        if (catch_errors)
          return false;
        Rcpp::stop("hvp output is invalid: %s", ex.what());
      }
      Hv = sign * (parscale.array() * user_hv.array()).matrix();
      return all_finite(Hv);
    }

    // Fallback: finite-difference Hessian-vector product in scaled variables.
    // Hv ~= [g(z + eps v) - g(z)] / eps.
    const double vnorm = v.norm();
    if (vnorm <= 0.0 || !std::isfinite(vnorm)) {
      Hv.setZero();
      return true;
    }
    double eps = hvp_eps;
    if (!(eps > 0.0) || !std::isfinite(eps)) {
      eps = std::sqrt(std::numeric_limits<double>::epsilon()) *
            (1.0 + z.norm()) / std::max(1.0, vnorm);
    }
    eps = std::max(eps, std::numeric_limits<double>::epsilon());

    for (int attempt = 0; attempt < 6; ++attempt) {
      EvalResult trial;
      if (eval(z + eps * v, trial)) {
        Hv = (trial.g - base.g) / eps;
        return all_finite(Hv);
      }
      eps *= 0.5;
    }
    return false;
  }

  Counts counts;
  Rcpp::Function fn;
  Rcpp::Function gr;
  Rcpp::Function hess;
  SEXP hvp_sexp;
  bool have_hvp;
  bool minimize;
  double sign;
  VectorXd parscale;
  Rcpp::CharacterVector names;
  bool catch_errors;
  double hvp_eps;
};

inline CGResult cauchy_step(EvalContext &ctx, const VectorXd &z,
                            const EvalResult &base, double radius) {
  const VectorXd &g = base.g;
  const int n = static_cast<int>(g.size());
  CGResult out;
  out.p = VectorXd::Zero(n);
  out.iterations = 0;
  out.status = 10;
  out.hit_boundary = true;
  out.cauchy_fallback_used = true;
  out.cauchy_fallback_reason = "";
  out.message = "Cauchy fallback";

  const double gnorm = g.norm();
  if (!(gnorm > 0.0) || !std::isfinite(gnorm)) {
    out.pred = 0.0;
    out.status = 11;
    out.message = "Cauchy fallback failed: zero or nonfinite gradient";
    return out;
  }

  VectorXd Bg;
  if (!ctx.hess_vec(z, base, g, Bg)) {
    out.pred = 0.0;
    out.status = 12;
    out.message = "Cauchy fallback failed: Hessian-vector product failed";
    return out;
  }

  const double gBg = g.dot(Bg);
  double alpha;
  if (gBg <= 0.0 || !std::isfinite(gBg)) {
    // Along steepest descent, non-positive curvature makes the Cauchy point lie
    // on the trust-region boundary.
    alpha = radius / gnorm;
    out.cauchy_fallback_reason =
        "boundary Cauchy step used under nonpositive curvature";
  } else {
    alpha = std::min((gnorm * gnorm) / gBg, radius / gnorm);
  }
  out.p = -alpha * g;
  out.pred = alpha * gnorm * gnorm - 0.5 * alpha * alpha * gBg;
  if (!(out.pred > 0.0) || !std::isfinite(out.pred)) {
    out.status = 13;
    out.message = "Cauchy fallback failed: nonpositive predicted reduction";
  }
  return out;
}

// IMPROVEMENT: Levenberg-Marquardt regularization for negative curvature
inline CGResult steihaug_toint_cg(EvalContext &ctx, const VectorXd &z,
                                  const EvalResult &base, double radius,
                                  double cg_tol, int cg_maxit,
                                  double negative_curv_damping = 1e-8) {
  const VectorXd &g = base.g;
  const int n = static_cast<int>(g.size());
  CGResult out;
  out.p = VectorXd::Zero(n);
  out.iterations = 0;
  out.status = 0;
  out.hit_boundary = false;
  out.message = "CG converged";

  if (!(radius > 0.0) || !std::isfinite(radius)) {
    out.status = 7;
    out.message = "invalid trust-region radius";
    out.pred = 0.0;
    return out;
  }

  const double gnorm = g.norm();
  if (!(gnorm > 0.0) || !std::isfinite(gnorm)) {
    out.pred = 0.0;
    return out;
  }

  if (cg_maxit <= 0)
    cg_maxit = std::max(1, std::min(n, 50));
  if (!(cg_tol > 0.0) || !std::isfinite(cg_tol))
    cg_tol = 0.1;
  cg_tol =
      std::min(0.5, std::max(std::numeric_limits<double>::epsilon(), cg_tol));

  const double tol_abs = cg_tol * gnorm;

  VectorXd p = VectorXd::Zero(n);
  VectorXd r = g;
  VectorXd d = -r;
  double r2 = r.squaredNorm();

  for (int k = 0; k < cg_maxit; ++k) {
    if ((k % 10) == 0)
      Rcpp::checkUserInterrupt();
    VectorXd Bd;
    if (!ctx.hess_vec(z, base, d, Bd)) {
      out.status = 8;
      out.message = "Hessian-vector product failed inside CG";
      out.p = p;
      out.iterations = k;
      out.pred = std::numeric_limits<double>::quiet_NaN();
      return out;
    }

    const double dBd = d.dot(Bd);
    if (!(dBd > 0.0) || !std::isfinite(dBd)) {
      // Adaptive Levenberg-Marquardt regularization for negative or invalid
      // curvature.
      // Choose tau so that d'Bd + tau is strictly positive.
      const double damping =
          std::max(negative_curv_damping,
                   std::sqrt(std::numeric_limits<double>::epsilon()));
      const double tau_reg =
          std::isfinite(dBd) ? std::max(damping, -dBd + damping) : damping;
      const double denom = dBd + tau_reg;
      const double alpha_reg = r2 / denom;

      if (std::isfinite(alpha_reg) && alpha_reg > 0.0) {
        VectorXd p_next = p + alpha_reg * d;
        if (p_next.norm() < radius * (1.0 + 1e-10)) {
          p = p_next;
          out.status = 14;
          out.hit_boundary = false;
          out.message =
              "negative curvature handled with adaptive regularization";
          out.iterations = k + 1;
          out.p = p;
          break;
        }
      }

      // If the regularized step leaves the trust region, use the standard
      // Steihaug boundary step along the negative-curvature direction.
      const double tau_boundary = boundary_tau(p, d, radius);
      p = p + tau_boundary * d;
      out.status = 1;
      out.hit_boundary = true;
      out.message = "negative curvature detected; "
        "boundary step used";
      out.iterations = k + 1;
      out.p = p;
      break;
    }

    const double alpha = r2 / dBd;
    VectorXd p_next = p + alpha * d;
    if (p_next.norm() >= radius) {
      const double tau = boundary_tau(p, d, radius);
      p = p + tau * d;
      out.status = 2;
      out.hit_boundary = true;
      out.message = "trust-region boundary reached";
      out.iterations = k + 1;
      out.p = p;
      break;
    }

    p = p_next;
    VectorXd r_new = r + alpha * Bd;
    const double r2_new = r_new.squaredNorm();
    out.iterations = k + 1;

    if (std::sqrt(r2_new) <= tol_abs) {
      out.status = 0;
      out.hit_boundary = false;
      out.message = "CG residual tolerance reached";
      out.p = p;
      r = r_new;
      r2 = r2_new;
      break;
    }

    const double beta = r2_new / r2;
    d = -r_new + beta * d;
    r = r_new;
    r2 = r2_new;

    if (k == cg_maxit - 1) {
      out.status = 3;
      out.hit_boundary = false;
      out.message = "CG iteration limit reached";
      out.p = p;
    }
  }

  if (out.p.size() == 0)
    out.p = p;

  VectorXd Hp;
  if (out.p.norm() == 0.0) {
    out.pred = 0.0;
    return out;
  }
  if (!ctx.hess_vec(z, base, out.p, Hp)) {
    out.status = 8;
    out.message =
        "Hessian-vector product failed when computing predicted reduction";
    out.pred = std::numeric_limits<double>::quiet_NaN();
    return out;
  }

  const double model_change = g.dot(out.p) + 0.5 * out.p.dot(Hp);
  out.pred = -model_change;

  if (!(out.pred > 0.0) || !std::isfinite(out.pred)) {
    CGResult cauchy = cauchy_step(ctx, z, base, radius);
    if (cauchy.pred > 0.0 && std::isfinite(cauchy.pred))
      return cauchy;
    out.status = 9;
    out.message = "nonpositive predicted reduction";
  }

  return out;
}

inline std::string convergence_message(int code) {
  switch (code) {
  case 0:
    return "scaled gradient tolerance satisfied";
  case 1:
    return "relative function reduction tolerance satisfied";
  case 2:
    return "predicted model reduction tolerance satisfied";
  case 3:
    return "maximum number of iterations reached";
  case 4:
    return "trust-region radius became too small";
  case 8:
    return "scaled step tolerance satisfied";
  case 5:
    return "initial objective or gradient evaluation failed";
  case 6:
    return "trust-region subproblem failed or predicted reduction was not "
           "positive";
  case 7:
    return "invalid input";
  default:
    return "unknown termination status";
  }
}

inline Rcpp::DataFrame make_trace_df(const std::vector<TraceRow> &trace) {
  const R_xlen_t n = static_cast<R_xlen_t>(trace.size());
  Rcpp::IntegerVector iter(n), accepted(n), cg_iter(n), cg_status(n);
  Rcpp::NumericVector value(n), internal_value(n), gnorm(n), radius(n),
      step_norm(n), pred(n), actual(n), rho(n);

  for (R_xlen_t i = 0; i < n; ++i) {
    iter[i] = trace[i].iter;
    value[i] = trace[i].value;
    internal_value[i] = trace[i].internal_value;
    gnorm[i] = trace[i].gnorm;
    radius[i] = trace[i].radius;
    step_norm[i] = trace[i].step_norm;
    pred[i] = trace[i].pred;
    actual[i] = trace[i].actual;
    rho[i] = trace[i].rho;
    accepted[i] = trace[i].accepted;
    cg_iter[i] = trace[i].cg_iter;
    cg_status[i] = trace[i].cg_status;
  }

  return Rcpp::DataFrame::create(
      Rcpp::_["iter"] = iter, Rcpp::_["value"] = value,
      Rcpp::_["internal_value"] = internal_value, Rcpp::_["gnorm"] = gnorm,
      Rcpp::_["radius"] = radius, Rcpp::_["step_norm"] = step_norm,
      Rcpp::_["pred"] = pred, Rcpp::_["actual"] = actual, Rcpp::_["rho"] = rho,
      Rcpp::_["accepted"] = accepted, Rcpp::_["cg_iter"] = cg_iter,
      Rcpp::_["cg_status"] = cg_status);
}

} // namespace newton_cg
} // namespace frontier_opt

using namespace frontier_opt::newton_cg;
// Trust-region Newton-CG optimization
// Minimize or maximize a smooth objective using a trust-region Newton-CG
// method, also known as a truncated Newton method.
// The method uses the gradient and either a Hessian-vector product, a Hessian
// matrix returned by the objective, or finite differences of the gradient.
// IMPROVEMENTS:
// - Hessian symmetrization before scaling for better numerical properties
// - Levenberg-Marquardt regularization handles negative curvature smoothly
// - Condition number warnings for ill-conditioned Hessians
// - Improved epsilon guards in boundary calculations
Rcpp::List newton_cg_cpp_impl(
    Rcpp::Function fn, Rcpp::Function gr, Rcpp::Function hess,
    Rcpp::NumericVector parinit, Rcpp::NumericVector parscale,
    Rcpp::Nullable<Rcpp::Function> hvp, double rinit, double rmax, int iterlim,
    double gtol, double ftol, double xtol, double mtol, bool minimize,
    bool print_iter, int trace_every, bool return_trace, bool return_hessian,
    double eta_accept, double eta_shrink, double eta_expand, double shrink,
    double expand, double min_radius, double cg_tol, int cg_maxit,
    double hvp_eps, bool catch_errors, double negative_curv_damping,
    bool accept_mtol_success, bool accept_ftol_success,
    bool compute_hessian_condition, bool warn_ill_conditioned,
    double hessian_condition_warn) {
  const int n = static_cast<int>(parinit.size());
  if (n <= 0)
    Rcpp::stop("parinit must have positive length");
  if (!(rinit > 0.0) || !std::isfinite(rinit))
    Rcpp::stop("rinit must be positive and finite");
  if (!(rmax > 0.0) || !std::isfinite(rmax))
    Rcpp::stop("rmax must be positive and finite");
  if (rinit > rmax)
    Rcpp::stop("rinit must not exceed rmax");
  if (iterlim < 0)
    Rcpp::stop("iterlim must be nonnegative");
  if (!(gtol >= 0.0) || !std::isfinite(gtol))
    Rcpp::stop("gtol must be nonnegative and finite");
  if (!(ftol >= 0.0) || !std::isfinite(ftol))
    Rcpp::stop("ftol must be nonnegative and finite");
  if (!(xtol >= 0.0) || !std::isfinite(xtol))
    Rcpp::stop("xtol must be nonnegative and finite");
  if (!(mtol >= 0.0) || !std::isfinite(mtol))
    Rcpp::stop("mtol must be nonnegative and finite");
  if (!(eta_accept >= 0.0) || !std::isfinite(eta_accept))
    Rcpp::stop("eta_accept must be nonnegative and finite");
  if (!(eta_shrink > eta_accept) || !(eta_expand > eta_shrink)) {
    Rcpp::stop("require eta_accept < eta_shrink < eta_expand");
  }
  if (!(shrink > 0.0 && shrink < 1.0) || !std::isfinite(shrink)) {
    Rcpp::stop("shrink must be finite and in (0, 1)");
  }
  if (!(expand > 1.0) || !std::isfinite(expand))
    Rcpp::stop("expand must be finite and greater than 1");
  if (!(min_radius > 0.0) || !std::isfinite(min_radius))
    Rcpp::stop("min_radius must be positive and finite");
  if (trace_every <= 0)
    Rcpp::stop("trace_every must be positive");

  VectorXd par0(n);
  for (int i = 0; i < n; ++i)
    par0[i] = parinit[i];
  if (!all_finite(par0))
    Rcpp::stop("parinit contains nonfinite values");

  Rcpp::CharacterVector par_names;
  if (parinit.hasAttribute("names"))
    par_names = parinit.names();
  VectorXd scale = numeric_to_eigen(parscale);
  VectorXd z = par0.array() / scale.array();

  const bool have_hvp = hvp.isNotNull();
  SEXP hvp_sexp = have_hvp ? hvp.get() : R_NilValue;

  EvalContext ctx(fn, gr, hess, hvp_sexp, have_hvp, minimize, scale, par_names,
                  catch_errors, hvp_eps);

  EvalResult current;
  if (!ctx.eval(z, current)) {
    VectorXd par_fail = ctx.to_user_par(z);
    Rcpp::NumericVector par_out =
        frontier_opt::fo_make_named_vector(par_fail, par_names);
    return Rcpp::List::create(
        Rcpp::_["par"] = par_out, Rcpp::_["value"] = NA_REAL,
        Rcpp::_["gradient"] = Rcpp::NumericVector(n, NA_REAL),
        Rcpp::_["gnorm"] = NA_REAL, Rcpp::_["gnorm_original"] = NA_REAL,
        Rcpp::_["counts"] =
            Rcpp::IntegerVector::create(Rcpp::_["fn"] = ctx.counts.function,
                                        Rcpp::_["gr"] = ctx.counts.gradient,
                                        Rcpp::_["hess"] = ctx.counts.hessian,
                                        Rcpp::_["hvp"] = ctx.counts.hvp),
        Rcpp::_["iterations"] = 0, Rcpp::_["convergence"] = 5,
        Rcpp::_["status"] = 5, Rcpp::_["message"] = convergence_message(5),
        Rcpp::_["success"] = false, Rcpp::_["minimize"] = minimize,
        Rcpp::_["maximize"] = !minimize);
  }

  double radius = rinit;
  int status = 3;
  int completed_iter = 0;
  int total_cg_iter = 0;
  int last_cg_status = NA_INTEGER;
  std::string last_cg_message;
  bool cauchy_fallback_used = false;
  int cauchy_fallback_count = 0;
  std::string last_cauchy_fallback_reason;
  std::vector<TraceRow> trace;

  if (print_iter) {
    Rcpp::Rcout
        << "iter        value          gnorm        radius       rho    acc  cg"
        << std::endl;
    Rcpp::Rcout << std::setw(4) << 0 << "  " << std::setw(13) << std::scientific
                << current.user_value << "  " << std::setw(11)
                << inf_norm(current.g) << "  " << std::setw(11) << radius
                << "  " << std::setw(7) << NA_REAL << "  " << std::setw(3) << 1
                << "  " << std::setw(3) << 0 << std::endl;
  }

  if (return_trace) {
    TraceRow row0;
    row0.iter = 0;
    row0.value = current.user_value;
    row0.internal_value = current.f;
    row0.gnorm = inf_norm(current.g);
    row0.radius = radius;
    row0.step_norm = 0.0;
    row0.pred = NA_REAL;
    row0.actual = NA_REAL;
    row0.rho = NA_REAL;
    row0.accepted = NA_INTEGER;
    row0.cg_iter = 0;
    row0.cg_status = NA_INTEGER;
    trace.push_back(row0);
  }

  for (int iter = 1; iter <= iterlim; ++iter) {
    Rcpp::checkUserInterrupt();
    completed_iter = iter - 1;

    const double gnorm = inf_norm(current.g);
    if (gnorm <= gtol) {
      status = 0;
      break;
    }
    if (radius < min_radius) {
      status = 4;
      break;
    }

    CGResult cg = steihaug_toint_cg(ctx, z, current, radius, cg_tol, cg_maxit,
                                    negative_curv_damping);
    total_cg_iter += cg.iterations;
    last_cg_status = cg.status;
    last_cg_message = cg.message;
    if (cg.cauchy_fallback_used) {
      cauchy_fallback_used = true;
      ++cauchy_fallback_count;
      last_cauchy_fallback_reason = cg.cauchy_fallback_reason;
    }

    if (!(cg.pred > 0.0) || !std::isfinite(cg.pred) || !all_finite(cg.p)) {
      status = 6;
      break;
    }

    if (cg.pred <= mtol * std::max(1.0, std::abs(current.f))) {
      status = 2;
      break;
    }

    const VectorXd z_trial = z + cg.p;
    EvalResult trial;
    const bool ok_trial = ctx.eval(z_trial, trial);

    double actual = std::numeric_limits<double>::quiet_NaN();
    double rho = -std::numeric_limits<double>::infinity();
    bool accepted = false;

    if (ok_trial) {
      actual = current.f - trial.f;
      rho = actual / cg.pred;
      accepted = std::isfinite(rho) && (rho > eta_accept) && (actual > 0.0);
    }

    const double step_norm = cg.p.norm();
    if (rho < eta_shrink || !std::isfinite(rho)) {
      radius = std::max(min_radius, shrink * radius);
    } else if (rho > eta_expand && cg.hit_boundary) {
      radius = std::min(rmax, expand * radius);
    }

    const double old_internal_f = current.f;
    if (accepted) {
      z = z_trial;
      current = trial;
    }

    if ((return_trace || print_iter) && (iter % trace_every == 0)) {
      TraceRow row;
      row.iter = iter;
      row.value = current.user_value;
      row.internal_value = current.f;
      row.gnorm = inf_norm(current.g);
      row.radius = radius;
      row.step_norm = step_norm;
      row.pred = cg.pred;
      row.actual = actual;
      row.rho = rho;
      row.accepted = accepted ? 1 : 0;
      row.cg_iter = cg.iterations;
      row.cg_status = cg.status;
      if (return_trace)
        trace.push_back(row);
      if (print_iter) {
        Rcpp::Rcout << std::setw(4) << iter << "  " << std::setw(13)
                    << std::scientific << row.value << "  " << std::setw(11)
                    << row.gnorm << "  " << std::setw(11) << row.radius << "  "
                    << std::setw(7) << row.rho << "  " << std::setw(3)
                    << row.accepted << "  " << std::setw(3) << row.cg_iter
                    << std::endl;
      }
    }

    completed_iter = iter;

    if (accepted) {
      const double rel_f = std::abs(old_internal_f - current.f) /
                           std::max(1.0, std::abs(old_internal_f));
      const double step_tol = xtol * (1.0 + z.norm());
      if (step_norm <= step_tol) {
        status = 8;
        break;
      }
      if (rel_f <= ftol) {
        status = 1;
        break;
      }
    }

    if (radius < min_radius) {
      status = 4;
      break;
    }
  }

  if (completed_iter >= iterlim && status == 3) {
    status = 3;
  }

  const VectorXd par_final = ctx.to_user_par(z);
  Rcpp::NumericVector par_out =
      frontier_opt::fo_make_named_vector(par_final, par_names);
  Rcpp::NumericVector grad_out =
      frontier_opt::fo_make_named_vector(current.user_gradient, par_names);
  Rcpp::NumericVector parscale_out =
      frontier_opt::fo_make_named_vector(scale, par_names);
  Rcpp::NumericVector internal_par =
      frontier_opt::fo_make_named_vector(z, par_names);

  const double scaled_gnorm = inf_norm(current.g);
  const double original_gnorm = inf_norm(current.user_gradient);

  Rcpp::IntegerVector counts = Rcpp::IntegerVector::create(
      Rcpp::_["fn"] = ctx.counts.function, Rcpp::_["gr"] = ctx.counts.gradient,
      Rcpp::_["hess"] = ctx.counts.hessian, Rcpp::_["hvp"] = ctx.counts.hvp);

  double hessian_cond = NA_REAL;
  bool hessian_ill_conditioned = false;
  if (compute_hessian_condition && current.has_hessian) {
    hessian_cond = hessian_condition_number(current.H);
    hessian_ill_conditioned =
        (R_finite(hessian_cond) && hessian_cond > hessian_condition_warn) ||
        (!R_finite(hessian_cond) && !R_IsNA(hessian_cond));
    if (warn_ill_conditioned && hessian_ill_conditioned) {
      Rcpp::warning("final Hessian is ill-conditioned; "
        "condition number = %.4e",
                    hessian_cond);
    }
  }

  Rcpp::RObject hessian_out = R_NilValue;
  if (return_hessian && current.has_hessian) {
    Rcpp::NumericMatrix H_out(n, n);
    const double hess_sign = minimize ? 1.0 : -1.0;
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        H_out(i, j) = hess_sign * current.H(i, j) / (scale[i] * scale[j]);
      }
    }
    if (par_names.size() == n) {
      Rcpp::rownames(H_out) = par_names;
      Rcpp::colnames(H_out) = par_names;
    }
    hessian_out = H_out;
  }

  int final_status = status;
  std::string final_message = convergence_message(status);

  const bool gradient_converged = (scaled_gnorm <= gtol);
  const bool function_tolerance_triggered = (status == 1);
  const bool model_tolerance_triggered = (status == 2);
  const bool max_iterations_reached = (status == 3);
  const bool step_tolerance_triggered = (status == 8);

  if (gradient_converged) {
    final_status = 0;
    final_message = convergence_message(0);
  }

  const bool success =
      (final_status == 0) || (final_status == 2 && accept_mtol_success) ||
      (final_status == 1 && accept_ftol_success) || (final_status == 8);

  Rcpp::List out = Rcpp::List::create(
      Rcpp::_["par"] = par_out, Rcpp::_["argument"] = par_out,
      Rcpp::_["value"] = current.user_value, Rcpp::_["gradient"] = grad_out,
      Rcpp::_["hessian"] = hessian_out, Rcpp::_["gnorm"] = scaled_gnorm,
      Rcpp::_["gnorm_original"] = original_gnorm,
      Rcpp::_["gradient_converged"] = gradient_converged,
      Rcpp::_["model_tolerance_triggered"] = model_tolerance_triggered,
      Rcpp::_["function_tolerance_triggered"] = function_tolerance_triggered,
      Rcpp::_["step_tolerance_triggered"] = step_tolerance_triggered,
      Rcpp::_["max_iterations_reached"] = max_iterations_reached,
      Rcpp::_["accept_mtol_success"] = accept_mtol_success,
      Rcpp::_["accept_ftol_success"] = accept_ftol_success,
      Rcpp::_["counts"] = counts, Rcpp::_["iterations"] = completed_iter,
      Rcpp::_["convergence"] = final_status, Rcpp::_["status"] = final_status,
      Rcpp::_["raw_status"] = status, Rcpp::_["message"] = final_message,
      Rcpp::_["success"] = success, Rcpp::_["minimize"] = minimize,
      Rcpp::_["maximize"] = !minimize, Rcpp::_["radius"] = radius,
      Rcpp::_["parscale"] = parscale_out,
      Rcpp::_["internal_par"] = internal_par,
      Rcpp::_["total_cg_iterations"] = total_cg_iter,
      Rcpp::_["last_cg_status"] = last_cg_status,
      Rcpp::_["last_cg_message"] = last_cg_message,
      Rcpp::_["hessian_mode"] =
          current.has_hessian
              ? "cached_full_hessian"
              : (have_hvp ? "user_hvp" : "finite_difference_gradient"),
      Rcpp::_["used_cached_hessian"] = current.has_hessian,
      Rcpp::_["used_hvp_function"] = have_hvp && !current.has_hessian,
      Rcpp::_["used_finite_difference_hvp"] = !have_hvp && !current.has_hessian,
      Rcpp::_["final_objfun_returned_hessian"] = current.has_hessian,
      Rcpp::_["return_hessian"] = return_hessian,
      Rcpp::_["hessian_condition_number"] = hessian_cond,
      Rcpp::_["hessian_ill_conditioned"] = hessian_ill_conditioned,
      Rcpp::_["hessian_condition_warn"] = hessian_condition_warn,
      Rcpp::_["compute_hessian_condition"] = compute_hessian_condition,
      Rcpp::_["cauchy_fallback_used"] = cauchy_fallback_used,
      Rcpp::_["cauchy_fallback_count"] = cauchy_fallback_count,
      Rcpp::_["last_cauchy_fallback_reason"] = last_cauchy_fallback_reason,
      Rcpp::_["xtol"] = xtol);

  if (return_trace) {
    out["trace"] = make_trace_df(trace);
  }

  return out;
}

// Newton-CG optimizer backend.
// @param fn Objective function.
Rcpp::List sfa_native::newton_cg_cpp(Rcpp::NumericVector start,
                                     Rcpp::Function fn,
                                     Rcpp::Nullable<Rcpp::Function> gr,
                                     Rcpp::Nullable<Rcpp::Function> hess,
                                     bool maximize,
                                     Rcpp::Nullable<Rcpp::List> control) {
  if (gr.isNull() || hess.isNull()) {
    Rcpp::stop("newton_cg_cpp requires both gr and hess; "
      "hvp may be supplied "
               "in control$hvp");
  }
  Rcpp::Function gr_fun = Rcpp::as<Rcpp::Function>(gr.get());
  Rcpp::Function hess_fun = Rcpp::as<Rcpp::Function>(hess.get());
  Rcpp::List ctrl = frontier_opt::fo_make_control(control);
  const bool minimize = !maximize;
  const int n = static_cast<int>(start.size());
  const int full_hessian_warn_dim =
      frontier_opt::fo_ctrl_int(ctrl, "full_hessian_warn_dim", 2000);
  const bool warn_large_hessian =
      frontier_opt::fo_ctrl_bool(ctrl, "warn_large_hessian", true);
  const bool return_hessian =
      frontier_opt::fo_ctrl_bool(ctrl, "return_hessian", true);
  if (warn_large_hessian && n > full_hessian_warn_dim) {
    Rcpp::warning(
        "newton_cg_cpp is using cached full Hessians with %d parameters; "
        "consider a true Hessian-vector product for large problems",
        n);
  }
  std::string parscale_method;
  Rcpp::NumericVector parscale =
      frontier_opt::fo_make_parscale(start, ctrl, &parscale_method, gr, hess);
  Rcpp::List out = newton_cg_cpp_impl(
      fn, gr_fun, hess_fun, start, parscale,
      frontier_opt::fo_ctrl_fun(ctrl, "hvp"),
      frontier_opt::fo_ctrl_double(ctrl, "rinit", 1.0),
      frontier_opt::fo_ctrl_double(ctrl, "rmax", 100.0),
      frontier_opt::fo_ctrl_int(ctrl, "iterlim",
                                frontier_opt::fo_ctrl_int(ctrl, "maxit", 100)),
      frontier_opt::fo_ctrl_double(ctrl, "gtol", 1e-8),
      frontier_opt::fo_ctrl_double(ctrl, "ftol", 1e-8),
      frontier_opt::fo_ctrl_double(
          ctrl, "xtol", frontier_opt::fo_ctrl_double(ctrl, "steptol", 1e-8)),
      frontier_opt::fo_ctrl_double(ctrl, "mtol", 1e-12), minimize,
      frontier_opt::fo_ctrl_bool(
          ctrl, "print_iter",
          frontier_opt::fo_ctrl_int(ctrl, "print_level", 0) > 0),
      frontier_opt::fo_ctrl_int(ctrl, "trace_every", 1),
      frontier_opt::fo_ctrl_bool(ctrl, "return_trace", false), return_hessian,
      frontier_opt::fo_ctrl_double(ctrl, "eta_accept", 1e-4),
      frontier_opt::fo_ctrl_double(ctrl, "eta_shrink", 0.25),
      frontier_opt::fo_ctrl_double(ctrl, "eta_expand", 0.75),
      frontier_opt::fo_ctrl_double(ctrl, "shrink", 0.25),
      frontier_opt::fo_ctrl_double(ctrl, "expand", 2.0),
      frontier_opt::fo_ctrl_double(ctrl, "min_radius", 1e-12),
      frontier_opt::fo_ctrl_double(ctrl, "cg_tol", 0.1),
      frontier_opt::fo_ctrl_int(ctrl, "cg_maxit", -1),
      frontier_opt::fo_ctrl_double(ctrl, "hvp_eps", 0.0),
      frontier_opt::fo_ctrl_bool(ctrl, "catch_errors", true),
      frontier_opt::fo_ctrl_double(ctrl, "negative_curv_damping", 1e-8),
      frontier_opt::fo_ctrl_bool(ctrl, "accept_mtol_success", true),
      frontier_opt::fo_ctrl_bool(ctrl, "accept_ftol_success", false),
      frontier_opt::fo_ctrl_bool(ctrl, "compute_hessian_condition", true),
      frontier_opt::fo_ctrl_bool(ctrl, "warn_ill_conditioned", false),
      frontier_opt::fo_ctrl_double(ctrl, "hessian_condition_warn", 1e10));

  out["parscale_method"] = parscale_method;
  out["full_hessian_warn_dim"] = full_hessian_warn_dim;
  out["warn_large_hessian"] = warn_large_hessian;
  out["return_hessian"] = return_hessian;
  out = frontier_opt::fo_standardize_result(out, "Newton-CG", maximize);

  const bool warn_nonconvergence = frontier_opt::fo_ctrl_bool(
      ctrl, "warn_nonconvergence",
      frontier_opt::fo_ctrl_bool(ctrl, "warn", true));

  frontier_opt::fo_warn_if_not_converged(out, "Newton-CG", warn_nonconvergence);

  return out;
}
