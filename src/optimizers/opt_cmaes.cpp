// CMA-ES derivative-free optimization for Rcpp - Final Version
// Implements the Covariance Matrix Adaptation Evolution Strategy with:
// - Automatic adaptation for ill-conditioned problems
// - Active CMA for faster convergence
// - Auto-precision mode: automatic sigma reduction for final precision
// - Scheduled eigendecomposition for efficiency
// - Tikhonov regularization for numerical stability
// - Comprehensive diagnostics and tracing
// - Reproducible local C++ RNG seeding via control$seed
// References:
// - Hansen, N. (2006).
// "The CMA evolution strategy: a comparing review."
// - Hansen, N. (2016).
// "The CMA evolution strategy: a tutorial."
// - https://github.com/CMA-ES/libcmaes
// - https://github.com/esa/pagmo2
// Copyright (C) 2026 K. Herve Dakpo
// SPDX-License-Identifier: GPL-3.0-or-later

#include "opt_cmaes.h"
#include "../include/sfa_native.h"
#include "optimizer_common.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>
namespace {

struct EvalResult {
  double objective;
  double penalty;
  double target;
  double internal;
  bool finite;
};

struct TraceStore {
  std::vector<int> iteration;
  std::vector<int> fevals;
  std::vector<double> value;
  std::vector<double> objective;
  std::vector<double> penalty;
  std::vector<double> sigma;
  std::vector<double> minstd;
  std::vector<double> maxstd;
  std::vector<double> best_internal;
  std::vector<double> generation_best;
  std::vector<double> generation_median;
  std::vector<double> generation_worst;
  std::vector<int> generation_bad_fn_count;
  std::vector<int> improved;
  std::vector<double> axis_ratio;
  std::vector<double> max_eigenvalue;
  std::vector<double> min_eigenvalue;
  std::vector<int> phase;
  std::vector<double> dx;
  std::vector<double> df;
};

struct DiagnosticsStore {
  int restart_count = 0;
  int boundary_corrections = 0;
  double total_time_ms = 0.0;
  std::string final_stop_reason;
  double first_random_normal = NA_REAL;
  int active_cma_updates = 0;
  int eigen_decompositions = 0;
  double final_precision_sigma = NA_REAL;
};

static inline bool all_finite_vec(const Eigen::VectorXd &x) {
  return x.allFinite();
}

static Eigen::VectorXd to_vec(const Rcpp::NumericVector &x) {
  Eigen::VectorXd out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    out(static_cast<int>(i)) = x[i];
  }
  return out;
}

static Rcpp::NumericVector to_rvec(const Eigen::VectorXd &x,
                                   const Rcpp::CharacterVector &names,
                                   bool has_names) {
  Rcpp::NumericVector out(x.size());
  for (int i = 0; i < x.size(); ++i)
    out[i] = x[i];
  if (has_names)
    out.names() = names;
  return out;
}

static double call_scalar_function(Rcpp::Function f, const Eigen::VectorXd &x,
                                   const Rcpp::CharacterVector &names,
                                   bool has_names) {
  Rcpp::NumericVector rx = to_rvec(x, names, has_names);
  Rcpp::RObject res = f(rx);
  if (Rf_isNull(res))
    Rcpp::stop("objective callback returned NULL");
  Rcpp::NumericVector val = Rcpp::as<Rcpp::NumericVector>(res);
  if (val.size() != 1)
    Rcpp::stop("objective callback must return a numeric scalar");
  return val[0];
}

static EvalResult invalid_eval(double bad_value) {
  EvalResult out;
  out.objective = NA_REAL;
  out.penalty = NA_REAL;
  out.target = NA_REAL;
  out.internal = bad_value;
  out.finite = false;
  return out;
}

static EvalResult evaluate_candidate(Rcpp::Function objfun, SEXP penalty_sexp,
                                     const Eigen::VectorXd &x,
                                     const Eigen::VectorXd &parscale,
                                     const Rcpp::CharacterVector &names,
                                     bool has_names, bool minimize,
                                     double bad_value, bool catch_errors,
                                     bool stop_on_bad_fn) {
  double objective = NA_REAL;
  double penalty = 0.0;

  if (catch_errors) {
    try {
      Eigen::VectorXd user_x = x.array() * parscale.array();
      objective = call_scalar_function(objfun, user_x, names, has_names);
      if (penalty_sexp != R_NilValue) {
        Rcpp::Function pfun(penalty_sexp);
        penalty = call_scalar_function(pfun, user_x, names, has_names);
      }
    } catch (const std::exception &) {
      return invalid_eval(bad_value);
    }
  } else {
    Eigen::VectorXd user_x = x.array() * parscale.array();
    objective = call_scalar_function(objfun, user_x, names, has_names);
    if (penalty_sexp != R_NilValue) {
      Rcpp::Function pfun(penalty_sexp);
      penalty = call_scalar_function(pfun, user_x, names, has_names);
    }
  }

  if (!std::isfinite(objective) || !std::isfinite(penalty)) {
    if (stop_on_bad_fn)
      Rcpp::stop("objective or penalty callback returned a nonfinite value");
    return invalid_eval(bad_value);
  }

  EvalResult out;
  out.objective = objective;
  out.penalty = penalty;
  out.target = minimize ? (objective + penalty) : (objective - penalty);
  out.internal = minimize ? out.target : -out.target;

  if (!std::isfinite(out.target) || !std::isfinite(out.internal)) {
    if (stop_on_bad_fn)
      Rcpp::stop("oriented objective value is nonfinite");
    return invalid_eval(bad_value);
  }

  out.finite = true;
  return out;
}

static inline double median_of(const std::vector<double> &v) {
  if (v.empty())
    return 0.0;
  std::vector<double> w(v.begin(), v.end());
  const size_t n = w.size();
  std::nth_element(w.begin(), w.begin() + n / 2, w.end());
  double m = w[n / 2];
  if (n % 2 == 0) {
    const double lo = *std::max_element(w.begin(), w.begin() + n / 2);
    m = 0.5 * (m + lo);
  }
  return m;
}

static inline bool improved_enough(double old_internal, double new_internal) {
  if (!std::isfinite(old_internal))
    return true;
  if (!std::isfinite(new_internal))
    return false;
  const double scale = std::max(1.0, std::abs(old_internal));
  return (old_internal - new_internal) > 1e-12 * scale;
}

static inline double ps_norm_correction_denominator(double cs, int generation) {
  if (!(cs > 0.0) || generation <= 0)
    return 1.0;
  const double log_term =
      2.0 * static_cast<double>(generation) * std::log1p(-cs);
  const double one_minus_power = -std::expm1(log_term);
  if (!std::isfinite(one_minus_power) || one_minus_power <= 0.0)
    return 1.0;
  return std::sqrt(std::min(1.0, one_minus_power));
}

static void coordinate_std_range(const Eigen::MatrixXd &C, double sigma,
                                 double &minstd, double &maxstd) {
  const Eigen::VectorXd d = C.diagonal();
  double dmin = std::numeric_limits<double>::infinity();
  double dmax = 0.0;
  for (int i = 0; i < d.size(); ++i) {
    if (std::isfinite(d[i])) {
      dmin = std::min(dmin, d[i]);
      dmax = std::max(dmax, d[i]);
    }
  }
  if (!std::isfinite(dmin))
    dmin = 0.0;
  minstd = sigma * std::sqrt(std::max(0.0, dmin));
  maxstd = sigma * std::sqrt(std::max(0.0, dmax));
}

static void compute_axis_diagnostics(const Eigen::MatrixXd &C,
                                     double &axis_ratio, double &max_eigenvalue,
                                     double &min_eigenvalue) {
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(C);
  if (es.info() != Eigen::Success) {
    axis_ratio = NA_REAL;
    max_eigenvalue = NA_REAL;
    min_eigenvalue = NA_REAL;
    return;
  }
  Eigen::VectorXd evals = es.eigenvalues();
  max_eigenvalue = evals.maxCoeff();
  min_eigenvalue = std::max(evals.minCoeff(), 0.0);
  if (min_eigenvalue > 0.0 && std::isfinite(max_eigenvalue)) {
    axis_ratio = std::sqrt(max_eigenvalue / min_eigenvalue);
  } else {
    axis_ratio = NA_REAL;
  }
}

static bool repair_and_factor_covariance(Eigen::MatrixXd &C, Eigen::MatrixXd &L,
                                         int &eigen_decomps) {
  const int n = static_cast<int>(C.rows());
  if (C.rows() != C.cols())
    return false;

  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      if (!std::isfinite(C(i, j)))
        return false;

  C = 0.5 * (C + C.transpose()).eval();

  Eigen::LLT<Eigen::MatrixXd> llt(C);
  if (llt.info() == Eigen::Success) {
    L = llt.matrixL();
    if (all_finite_vec(L.diagonal().eval()) && L.diagonal().minCoeff() > 0.0) {
      return true;
    }
  }

  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(C);
  if (es.info() != Eigen::Success)
    return false;

  eigen_decomps++;

  Eigen::VectorXd evals = es.eigenvalues();
  Eigen::MatrixXd evecs = es.eigenvectors();
  if (!all_finite_vec(evals))
    return false;

  const double max_eval = std::max(1.0, evals.maxCoeff());
  const double floor_eval = 1e-14 * max_eval;

  for (int i = 0; i < evals.size(); ++i) {
    if (!std::isfinite(evals[i]))
      return false;
    if (evals[i] < floor_eval)
      evals[i] = floor_eval;
  }

  C = evecs * evals.asDiagonal() * evecs.transpose();
  C = 0.5 * (C + C.transpose()).eval();

  llt.compute(C);
  if (llt.info() != Eigen::Success)
    return false;
  L = llt.matrixL();
  return all_finite_vec(L.diagonal().eval()) && L.diagonal().minCoeff() > 0.0;
}

static void append_trace(TraceStore &tr, int iteration, int fevals,
                         const EvalResult &best_eval, double best_internal,
                         double sigma, double minstd, double maxstd,
                         double generation_best, double generation_median,
                         double generation_worst, int generation_bad_fn_count,
                         bool improved, double axis_ratio,
                         double max_eigenvalue, double min_eigenvalue,
                         int phase, double dx = NA_REAL, double df = NA_REAL) {
  tr.iteration.push_back(iteration);
  tr.fevals.push_back(fevals);
  tr.value.push_back(best_eval.finite ? best_eval.target : NA_REAL);
  tr.objective.push_back(best_eval.finite ? best_eval.objective : NA_REAL);
  tr.penalty.push_back(best_eval.finite ? best_eval.penalty : NA_REAL);
  tr.sigma.push_back(sigma);
  tr.minstd.push_back(minstd);
  tr.maxstd.push_back(maxstd);
  tr.best_internal.push_back(std::isfinite(best_internal) ? best_internal
                                                          : NA_REAL);
  tr.generation_best.push_back(generation_best);
  tr.generation_median.push_back(generation_median);
  tr.generation_worst.push_back(generation_worst);
  tr.generation_bad_fn_count.push_back(generation_bad_fn_count);
  tr.improved.push_back(improved ? 1 : 0);
  tr.axis_ratio.push_back(axis_ratio);
  tr.max_eigenvalue.push_back(max_eigenvalue);
  tr.min_eigenvalue.push_back(min_eigenvalue);
  tr.phase.push_back(phase);
  tr.dx.push_back(dx);
  tr.df.push_back(df);
}

static Rcpp::DataFrame make_trace_df(const TraceStore &tr) {
  return Rcpp::DataFrame::create(
      Rcpp::Named("iteration") = tr.iteration,
      Rcpp::Named("fevals") = tr.fevals, Rcpp::Named("value") = tr.value,
      Rcpp::Named("objective") = tr.objective,
      Rcpp::Named("penalty") = tr.penalty, Rcpp::Named("sigma") = tr.sigma,
      Rcpp::Named("minstd") = tr.minstd, Rcpp::Named("maxstd") = tr.maxstd,
      Rcpp::Named("best_internal") = tr.best_internal,
      Rcpp::Named("generation_best") = tr.generation_best,
      Rcpp::Named("generation_median") = tr.generation_median,
      Rcpp::Named("generation_worst") = tr.generation_worst,
      Rcpp::Named("generation_bad_fn_count") = tr.generation_bad_fn_count,
      Rcpp::Named("improved") = tr.improved,
      Rcpp::Named("axis_ratio") = tr.axis_ratio,
      Rcpp::Named("max_eigenvalue") = tr.max_eigenvalue,
      Rcpp::Named("min_eigenvalue") = tr.min_eigenvalue,
      Rcpp::Named("phase") = tr.phase, Rcpp::Named("dx") = tr.dx,
      Rcpp::Named("df") = tr.df, Rcpp::Named("stringsAsFactors") = false);
}

static std::string stop_message(int code) {
  switch (code) {
  case 0:
    return "Success: convergence criterion satisfied.";
  case 1:
    return "Maximum number of generations reached.";
  case 2:
    return "Maximum number of function evaluations reached.";
  case 3:
    return "Failed: no finite objective values were found.";
  case 4:
    return "Failed: covariance matrix became numerically invalid.";
  case 5:
    return "Failed: invalid input.";
  case 6:
    return "Stopped: wall-clock time limit exceeded.";
  case 7:
    return "Stopped: function-value stagnation without improvement.";
  case 8:
    return "Success: parameter tolerance (xtol) satisfied.";
  default:
    return "Stopped.";
  }
}

} // anonymous namespace

double expected_norm_gaussian(int n) {
  const double dn = static_cast<double>(n);
  return std::sqrt(dn) * (1.0 - 1.0 / (4.0 * dn) + 1.0 / (21.0 * dn * dn));
}

CMAESHyper make_hyper(double mu_eff, int n) {
  CMAESHyper h;
  const double nd = static_cast<double>(n);
  h.mueff = mu_eff;
  h.cc = (4.0 + mu_eff / nd) / (nd + 4.0 + 2.0 * mu_eff / nd);
  h.cs = (mu_eff + 2.0) / (nd + mu_eff + 5.0);
  h.c1 = 2.0 / ((nd + 1.3) * (nd + 1.3) + mu_eff);
  h.cmu = std::min(1.0 - h.c1, 2.0 * (mu_eff - 2.0 + 1.0 / mu_eff) /
                                   ((nd + 2.0) * (nd + 2.0) + mu_eff));
  h.damps = 1.0 +
            2.0 * std::max(0.0, std::sqrt((mu_eff - 1.0) / (nd + 1.0)) - 1.0) +
            h.cs;
  h.chiN = expected_norm_gaussian(n);
  return h;
}

// CMA-ES: Covariance Matrix Adaptation Evolution Strategy
// Derivative-free global optimization with automatic adaptation for
// ill-conditioned problems.
Rcpp::List cmaes_cpp_impl(
    Rcpp::Function objfun, Rcpp::NumericVector parinit, double sigma = 0.5,
    int iterlim = 1000, Rcpp::Nullable<int> lambda = R_NilValue,
    double sigma_stop = 1e-8, Rcpp::Nullable<int> maxfevals = R_NilValue,
    double tolfun = 1e-8, double xtol = 1e-8,
    Rcpp::Nullable<int> tolfun_hist_size = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> parscale = R_NilValue,
    bool minimize = true, int print_iter = 0,
    Rcpp::Nullable<Rcpp::Function> penaltyfun = R_NilValue,
    bool return_trace = false, int trace_every = 1, double bad_value = 1e100,
    Rcpp::Nullable<double> fstop = R_NilValue, bool catch_errors = false,
    bool stop_on_bad_fn = false,
    Rcpp::Nullable<double> time_limit_sec = R_NilValue,
    Rcpp::Nullable<int> seed = R_NilValue, bool active_cma = true,
    double covariance_reg = 1e-6, bool auto_precision = true,
    double precision_phase_ratio = 0.3, double precision_sigma_factor = 0.01,
    double precision_lambda_factor = 2.0) {

  // --- RNG Setup ----------
  int seed_value = NA_INTEGER;
  std::uint64_t cma_seed = 0;

  if (seed.isNotNull()) {
    seed_value = Rcpp::as<int>(seed.get());
    if (seed_value == NA_INTEGER || seed_value < 0)
      Rcpp::stop(
          "control$seed must be a nonnegative integer and must not be NA");
    cma_seed = static_cast<std::uint64_t>(seed_value);
    cma_seed = cma_seed * 6364136223846793005ULL + 1442695040888963407ULL;
  } else {
    Rcpp::RNGScope scope;
    const double u1 = R::unif_rand();
    const double u2 = R::unif_rand();
    cma_seed = static_cast<std::uint64_t>(u1 * 4294967295.0) |
               (static_cast<std::uint64_t>(u2 * 4294967295.0) << 32);
    if (cma_seed == 0)
      cma_seed = 5489ULL;
  }

  std::mt19937_64 cma_rng(cma_seed);
  std::normal_distribution<double> cma_normal(0.0, 1.0);

  // --- Time tracking ----------
  auto start_time = std::chrono::high_resolution_clock::now();
  double time_limit_ms = std::numeric_limits<double>::infinity();
  if (time_limit_sec.isNotNull()) {
    time_limit_ms = Rcpp::as<double>(time_limit_sec.get()) * 1000.0;
    if (time_limit_ms <= 0.0)
      Rcpp::stop("time_limit_sec must be positive");
  }

  // --- Validation ----------
  const int n = static_cast<int>(parinit.size());
  if (n <= 0)
    Rcpp::stop("parinit must have positive length");
  if (!std::isfinite(sigma) || sigma <= 0.0)
    Rcpp::stop("sigma must be positive and finite");
  if (iterlim < 0)
    Rcpp::stop("iterlim must be nonnegative");
  if (!std::isfinite(sigma_stop) || sigma_stop < 0.0)
    Rcpp::stop("sigma_stop must be nonnegative");
  if (!std::isfinite(tolfun) || tolfun < 0.0)
    Rcpp::stop("tolfun must be nonnegative");
  if (!std::isfinite(xtol) || xtol < 0.0)
    Rcpp::stop("xtol must be nonnegative");
  if (!std::isfinite(bad_value) || bad_value <= 0.0)
    Rcpp::stop("bad_value must be positive");

  Eigen::VectorXd par_user = to_vec(parinit);
  if (!all_finite_vec(par_user))
    Rcpp::stop("parinit contains nonfinite values");

  // --- Parameter scaling ----------
  Eigen::VectorXd scale(n);
  scale.setOnes();
  if (parscale.isNotNull()) {
    Rcpp::NumericVector ps(parscale);
    if (ps.size() == 1) {
      if (!R_finite(ps[0]) || ps[0] <= 0.0)
        Rcpp::stop("parscale must contain positive finite values");
      scale.setConstant(ps[0]);
    } else if (ps.size() == n) {
      for (int i = 0; i < n; ++i) {
        if (!R_finite(ps[i]) || ps[i] <= 0.0)
          Rcpp::stop("parscale must contain positive finite values");
        scale[i] = ps[i];
      }
    } else {
      Rcpp::stop(
          "parscale must be a scalar or have length equal to length(start)");
    }
  }

  Eigen::VectorXd m = par_user.array() / scale.array();
  const bool has_names = parinit.hasAttribute("names");
  Rcpp::CharacterVector par_names;
  if (has_names)
    par_names = parinit.names();

  // --- Population sizing with automatic ill-conditioning adaptation ----------
  int lambda_val;
  if (lambda.isNotNull()) {
    lambda_val = Rcpp::as<int>(lambda.get());
  } else {
    lambda_val = 4 + static_cast<int>(
                         std::floor(3.0 * std::log(static_cast<double>(n))));
    // For small sigma (suggesting user expects precision or problem is
    // ill-conditioned), use a larger population for better exploration
    if (sigma < 0.2) {
      lambda_val = std::max(
          lambda_val,
          4 + static_cast<int>(5.0 * std::log(static_cast<double>(n))));
    }
  }
  if (lambda_val < 2)
    Rcpp::stop("lambda must be at least 2");
  const int lambda_explore = lambda_val;

  int mu = std::max(1, lambda_val / 2);
  int maxfevals_val = maxfevals.isNull() ? (std::numeric_limits<int>::max() / 4)
                                         : Rcpp::as<int>(maxfevals.get());
  if (maxfevals_val < 1)
    Rcpp::stop("maxfevals must be at least 1");

  const int hist_len_default = 10 + (30 * n) / std::max(1, lambda_val);
  int hist_len = tolfun_hist_size.isNull()
                     ? hist_len_default
                     : Rcpp::as<int>(tolfun_hist_size.get());
  hist_len = std::max(2, hist_len);

  const bool have_fstop = fstop.isNotNull();
  double fstop_val = NA_REAL;
  if (have_fstop) {
    fstop_val = Rcpp::as<double>(fstop.get());
    if (!std::isfinite(fstop_val))
      Rcpp::stop("fstop must be finite when supplied");
  }

  // --- Auto-precision setup ----------
  const double precision_ratio =
      auto_precision ? std::max(0.1, std::min(0.5, precision_phase_ratio))
                     : 0.0;
  const int precision_start =
      auto_precision ? static_cast<int>(iterlim * (1.0 - precision_ratio))
                     : iterlim;
  const double target_precision_sigma = sigma * precision_sigma_factor;

  // --- Recombination weights ----------
  Eigen::VectorXd pos_weights(mu);
  for (int i = 0; i < mu; ++i) {
    pos_weights(i) = std::log(static_cast<double>(mu) + 0.5) -
                     std::log(static_cast<double>(i + 1));
  }
  const double sum_pos = pos_weights.sum();
  for (int i = 0; i < mu; ++i)
    pos_weights(i) /= sum_pos;

  const double mu_eff = 1.0 / pos_weights.array().square().sum();

  // Negative weights for active CMA (do NOT affect mu_eff)
  const int num_active_base = std::min(lambda_val - mu, mu);
  Eigen::VectorXd neg_weights(num_active_base);
  for (int i = 0; i < num_active_base; ++i) {
    neg_weights(i) = 0.5 * pos_weights(mu - 1 - i % mu);
  }

  CMAESHyper h = make_hyper(mu_eff, n);

  // --- Initialization ----------
  CMAESState state;
  state.m = m;
  state.C = Eigen::MatrixXd::Identity(n, n);
  state.ps = Eigen::VectorXd::Zero(n);
  state.pc = Eigen::VectorXd::Zero(n);
  state.sigma = sigma;

  const Eigen::VectorXd m_init = m;

  double c_active = active_cma
                        ? std::min(h.cmu, 0.5 * h.c1 * static_cast<double>(n) /
                                              (static_cast<double>(n) + 2.0))
                        : 0.0;

  const double diag_c = h.c1 + h.cmu;
  const int eigen_every =
      (diag_c > 1e-14)
          ? std::max(1, std::min(static_cast<int>(1.0 / diag_c / n / 10.0),
                                 std::max(1, n / 2)))
          : 1;

  SEXP penalty_sexp = penaltyfun.isNotNull() ? penaltyfun.get() : R_NilValue;

  std::vector<Eigen::VectorXd> y(lambda_val, Eigen::VectorXd(n));
  std::vector<Eigen::VectorXd> x(lambda_val, Eigen::VectorXd(n));
  std::vector<EvalResult> evals(lambda_val);
  std::vector<double> internal(lambda_val, bad_value);
  std::vector<int> idx(lambda_val);

  std::vector<double> best_hist;
  best_hist.reserve(hist_len);

  TraceStore trace;
  DiagnosticsStore diagnostics;

  int fevals = 0, generation = 0, convergence = 1, current_phase = 0;
  std::string message;

  // Initial evaluation
  EvalResult best_eval = evaluate_candidate(
      objfun, penalty_sexp, state.m, scale, par_names, has_names, minimize,
      bad_value, catch_errors, stop_on_bad_fn);
  ++fevals;

  bool have_finite_best = best_eval.finite;
  double best_internal = best_eval.finite
                             ? best_eval.internal
                             : std::numeric_limits<double>::infinity();
  const double initial_best_internal = best_internal;
  const double initial_value = best_eval.finite ? best_eval.target : NA_REAL;
  Eigen::VectorXd best_x = state.m;
  int last_improve_generation = 0, bad_fn_count = best_eval.finite ? 0 : 1;

  double minstd = state.sigma, maxstd = state.sigma;
  coordinate_std_range(state.C, state.sigma, minstd, maxstd);

  double axis_ratio = NA_REAL, max_eigenvalue = NA_REAL,
         min_eigenvalue = NA_REAL;
  compute_axis_diagnostics(state.C, axis_ratio, max_eigenvalue, min_eigenvalue);

  if (return_trace) {
    append_trace(trace, generation, fevals, best_eval, best_internal,
                 state.sigma, minstd, maxstd, NA_REAL, NA_REAL, NA_REAL,
                 NA_INTEGER, false, axis_ratio, max_eigenvalue, min_eigenvalue,
                 current_phase, NA_REAL, NA_REAL);
  }

  if (have_finite_best)
    best_hist.push_back(best_internal);
  int consecutive_all_bad = 0;

  Eigen::MatrixXd L(n, n);
  bool need_eigen = true;

  // ======================== MAIN LOOP ========================
  while (generation < iterlim) {
    auto current_time = std::chrono::high_resolution_clock::now();
    if (std::chrono::duration<double, std::milli>(current_time - start_time)
            .count() > time_limit_ms) {
      convergence = 6;
      message = stop_message(6);
      diagnostics.final_stop_reason = "Time limit exceeded";
      break;
    }

    if (fevals + lambda_val > maxfevals_val) {
      convergence = 2;
      message = stop_message(2);
      diagnostics.final_stop_reason = "Max fevals reached";
      break;
    }

    Rcpp::checkUserInterrupt();

    // --- Auto-precision phase ----------
    if (auto_precision && generation >= precision_start && current_phase < 2) {
      current_phase = 2;
      const int new_lambda = std::min(
          static_cast<int>(lambda_explore * precision_lambda_factor),
          4 + static_cast<int>(3.0 * std::log(static_cast<double>(n))) * n);
      if (new_lambda > lambda_val) {
        lambda_val = new_lambda;
        mu = std::max(1, lambda_val / 2);
        y.resize(lambda_val, Eigen::VectorXd(n));
        x.resize(lambda_val, Eigen::VectorXd(n));
        evals.resize(lambda_val);
        internal.resize(lambda_val, bad_value);
        idx.resize(lambda_val);
        pos_weights.resize(mu);
        for (int i = 0; i < mu; ++i)
          pos_weights(i) = std::log(static_cast<double>(mu) + 0.5) -
                           std::log(static_cast<double>(i + 1));
        const double sp = pos_weights.sum();
        for (int i = 0; i < mu; ++i)
          pos_weights(i) /= sp;
        const double me = 1.0 / pos_weights.array().square().sum();
        const int na = std::min(lambda_val - mu, mu);
        neg_weights.resize(na);
        for (int i = 0; i < na; ++i)
          neg_weights(i) = 0.5 * pos_weights(mu - 1 - i % mu);
        h = make_hyper(me, n);
        c_active =
            active_cma ? std::min(h.cmu, 0.5 * h.c1 * n / (n + 2.0)) : 0.0;
        need_eigen = true;
      }
      if (print_iter > 0)
        Rcpp::Rcout << "\n=== CMA-ES: Precision phase at gen " << generation
                    << " | lambda=" << lambda_val
                    << " | target sigma=" << target_precision_sigma
                    << " ===\n\n";
    }

    if (auto_precision && current_phase == 2) {
      const double progress =
          static_cast<double>(generation - precision_start) /
          std::max(1.0, static_cast<double>(iterlim - precision_start));
      state.sigma = state.sigma * (1.0 - 0.05 * progress) +
                    target_precision_sigma * (0.05 * progress);
      state.sigma = std::max(target_precision_sigma, state.sigma);
    }

    // --- Covariance factorization ----------
    if (need_eigen || generation % eigen_every == 0) {
      if (!repair_and_factor_covariance(state.C, L,
                                        diagnostics.eigen_decompositions)) {
        convergence = 4;
        message = stop_message(4);
        diagnostics.final_stop_reason = "Covariance factorization failed";
        break;
      }
      need_eigen = false;
    }

    ++generation;

    // --- Sample population ----------
    int finite_count = 0;
    for (int k = 0; k < lambda_val; ++k) {
      Eigen::VectorXd z(n);
      for (int j = 0; j < n; ++j) {
        z[j] = cma_normal(cma_rng);
        if (!std::isfinite(diagnostics.first_random_normal))
          diagnostics.first_random_normal = z[j];
      }

      y[k].noalias() = L * z;
      x[k].noalias() = state.m + state.sigma * y[k];

      for (int i = 0; i < n; ++i) {
        if (!std::isfinite(x[k][i])) {
          x[k][i] = state.m[i];
          diagnostics.boundary_corrections++;
        }
      }

      evals[k] = evaluate_candidate(objfun, penalty_sexp, x[k], scale,
                                    par_names, has_names, minimize, bad_value,
                                    catch_errors, stop_on_bad_fn);
      internal[k] = evals[k].internal;
      if (evals[k].finite)
        ++finite_count;
      ++fevals;
    }

    const int generation_bad_count = lambda_val - finite_count;
    bad_fn_count += generation_bad_count;

    if (finite_count == 0) {
      ++consecutive_all_bad;
      state.sigma *= 0.5;
      coordinate_std_range(state.C, state.sigma, minstd, maxstd);
      if (return_trace && (generation % trace_every == 0)) {
        append_trace(trace, generation, fevals, best_eval, best_internal,
                     state.sigma, minstd, maxstd, NA_REAL, NA_REAL, NA_REAL,
                     generation_bad_count, false, axis_ratio, max_eigenvalue,
                     min_eigenvalue, current_phase, NA_REAL, NA_REAL);
      }
      if (!have_finite_best || state.sigma <= sigma_stop ||
          consecutive_all_bad >= 20) {
        convergence = 3;
        message = stop_message(3);
        diagnostics.final_stop_reason = "No finite evaluations found";
        break;
      }
      continue;
    }
    consecutive_all_bad = 0;

    // --- Sort ----------
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(),
              [&](int a, int b) { return internal[a] < internal[b]; });

    // --- Generation diagnostics ----------
    double generation_best = evals[idx[0]].target;
    double generation_median = NA_REAL, generation_worst = NA_REAL, dx = 0.0,
           df = 0.0;
    if (finite_count > 0) {
      std::vector<double> finite_internal;
      for (int k = 0; k < lambda_val; ++k)
        if (evals[k].finite)
          finite_internal.push_back(evals[k].internal);
      std::sort(finite_internal.begin(), finite_internal.end());
      generation_median = median_of(finite_internal);
      generation_worst = finite_internal.back();
      df = std::abs(finite_internal.back() - finite_internal.front());
    }
    for (int k = 0; k < lambda_val; ++k)
      if (evals[k].finite)
        dx += (x[k] - state.m).norm();
    dx /= std::max(1, finite_count);

    // --- Update best ----------
    bool improved_this_generation = false;
    const int ibest = idx[0];
    if (evals[ibest].finite && evals[ibest].internal < best_internal) {
      if (improved_enough(best_internal, evals[ibest].internal))
        last_improve_generation = generation;
      best_internal = evals[ibest].internal;
      best_eval = evals[ibest];
      best_x = x[ibest];
      have_finite_best = true;
      improved_this_generation = true;
    }

    // --- Recombination ----------
    const int mu_use = std::max(1, std::min(mu, finite_count));
    Eigen::VectorXd weights_use = pos_weights.head(mu_use);
    weights_use /= weights_use.sum();

    Eigen::VectorXd y_w = Eigen::VectorXd::Zero(n);
    for (int i = 0; i < mu_use; ++i)
      y_w.noalias() += weights_use(i) * y[idx[i]];

    state.m += state.sigma * y_w;

    // --- Step-size adaptation ----------
    Eigen::VectorXd q = L.triangularView<Eigen::Lower>().solve(y_w);
    state.ps =
        (1.0 - h.cs) * state.ps + std::sqrt(h.cs * (2.0 - h.cs) * h.mueff) * q;

    const double denom = ps_norm_correction_denominator(h.cs, generation);
    const double ps_norm_corr =
        (denom > 0.0) ? (state.ps.norm() / denom) : state.ps.norm();
    const double hsig =
        (ps_norm_corr / h.chiN < (1.4 + 2.0 / (static_cast<double>(n) + 1.0)))
            ? 1.0
            : 0.0;

    // --- Covariance update ----------
    state.pc = (1.0 - h.cc) * state.pc +
               hsig * std::sqrt(h.cc * (2.0 - h.cc) * h.mueff) * y_w;

    Eigen::MatrixXd rank_mu_pos = Eigen::MatrixXd::Zero(n, n);
    for (int i = 0; i < mu_use; ++i) {
      const Eigen::VectorXd &yi = y[idx[i]];
      rank_mu_pos.noalias() += weights_use(i) * (yi * yi.transpose());
    }

    Eigen::MatrixXd rank_mu_neg = Eigen::MatrixXd::Zero(n, n);
    if (active_cma && c_active > 0.0 && finite_count > mu_use) {
      const int n_active =
          std::min(static_cast<int>(neg_weights.size()), lambda_val - mu_use);
      double sn = 0.0;
      for (int i = 0; i < n_active; ++i) {
        const int idx_worst = idx[lambda_val - 1 - i];
        if (!evals[idx_worst].finite)
          continue;
        const Eigen::VectorXd &yi = y[idx_worst];
        const double wi = neg_weights(i);
        sn += wi;
        rank_mu_neg.noalias() += wi * (yi * yi.transpose());
      }
      if (sn > 0.0) {
        rank_mu_neg /= sn;
        diagnostics.active_cma_updates++;
      }
    }

    state.C = (1.0 - h.c1 - h.cmu) * state.C +
              h.c1 * (state.pc * state.pc.transpose() +
                      (1.0 - hsig) * h.cc * (2.0 - h.cc) * state.C) +
              h.cmu * rank_mu_pos - c_active * rank_mu_neg;

    if (covariance_reg > 0.0) {
      const double reg = covariance_reg * state.sigma * state.sigma;
      for (int i = 0; i < n; ++i)
        state.C(i, i) += reg;
    }
    state.C = 0.5 * (state.C + state.C.transpose()).eval();
    need_eigen = true;

    // --- Step-size update ----------
    if (!auto_precision || current_phase < 2) {
      const double sigma_exponent =
          (h.cs / h.damps) * (state.ps.norm() / h.chiN - 1.0);
      if (!std::isfinite(sigma_exponent)) {
        convergence = 4;
        message = stop_message(4);
        diagnostics.final_stop_reason = "Non-finite sigma exponent";
        break;
      }
      state.sigma *= std::exp(std::max(-5.0, std::min(5.0, sigma_exponent)));
    }

    const double sigma_min = 1e-14 * std::max(1.0, m_init.norm());
    const double sigma_max = 1e14 * std::max(1.0, m_init.norm());
    state.sigma = std::max(sigma_min, std::min(sigma_max, state.sigma));

    // --- Diagnostics ----------
    coordinate_std_range(state.C, state.sigma, minstd, maxstd);
    compute_axis_diagnostics(state.C, axis_ratio, max_eigenvalue,
                             min_eigenvalue);

    if (have_finite_best) {
      if (static_cast<int>(best_hist.size()) == hist_len)
        best_hist.erase(best_hist.begin());
      best_hist.push_back(best_internal);
    }

    // --- Convergence checks ----------
    bool fstop_hit = false;
    if (have_fstop && have_finite_best)
      fstop_hit = minimize ? (best_eval.target <= fstop_val)
                           : (best_eval.target >= fstop_val);

    bool tolfun_stop = false;
    if (static_cast<int>(best_hist.size()) == hist_len) {
      const auto mm = std::minmax_element(best_hist.begin(), best_hist.end());
      const double range = std::fabs(*mm.second - *mm.first);
      const double s = std::max(1.0, std::abs(median_of(best_hist)));
      tolfun_stop = (range <= std::max(tolfun, 1e-12 * s));
    }

    bool xtol_stop = false;
    if (dx < xtol * std::max(1.0, state.m.norm()) &&
        df < tolfun * std::max(1.0, std::abs(best_internal)))
      xtol_stop = true;

    // --- Printing ----------
    if (print_iter > 0 && (generation % print_iter == 0)) {
      Rcpp::Rcout << "CMA-ES " << generation
                  << " | phase=" << (current_phase == 2 ? "prec" : "expl")
                  << " | f=" << (have_finite_best ? best_eval.target : NA_REAL)
                  << " | sigma=" << state.sigma << " | dx=" << dx
                  << " | df=" << df << " | axis="
                  << (std::isfinite(axis_ratio) ? axis_ratio : NA_REAL)
                  << std::endl;
    }

    // --- Tracing ----------
    if (return_trace && (generation % trace_every == 0)) {
      append_trace(trace, generation, fevals, best_eval, best_internal,
                   state.sigma, minstd, maxstd, generation_best,
                   generation_median, generation_worst, generation_bad_count,
                   improved_this_generation, axis_ratio, max_eigenvalue,
                   min_eigenvalue, current_phase, dx, df);
    }

    if (fstop_hit) {
      convergence = 0;
      message = "Success: fstop target reached.";
      diagnostics.final_stop_reason = "fstop target met";
      break;
    }
    if (xtol_stop) {
      convergence = 8;
      message = stop_message(8);
      diagnostics.final_stop_reason = "xtol tolerance satisfied";
      break;
    }
    // --- Sigma stop with ill-conditioning awareness ----------
    if (minstd <= sigma_stop) {
      const bool ill_cond = std::isfinite(axis_ratio) && axis_ratio > 100.0;
      if (!ill_cond || generation > last_improve_generation + 30) {
        convergence = 0;
        message = "Success: sigma_stop reached.";
        diagnostics.final_stop_reason = "sigma_stop limit reached";
        break;
      }
    }
    if (tolfun_stop) {
      const double improvement = std::isfinite(initial_best_internal)
                                     ? (initial_best_internal - best_internal)
                                     : std::numeric_limits<double>::quiet_NaN();
      if (std::isfinite(improvement) &&
          improvement >
              1e-12 * std::max(1.0, std::abs(initial_best_internal))) {
        convergence = 0;
        message = "Success: tolfun stagnation after improvement.";
        diagnostics.final_stop_reason = "tolfun stagnation after improvement";
      } else {
        convergence = 7;
        message = stop_message(7);
        diagnostics.final_stop_reason = "tolfun stagnation without improvement";
      }
      break;
    }
  }

  // --- Finalize ----------
  if (message.empty()) {
    if (generation >= iterlim) {
      convergence = 1;
      message = stop_message(1);
      diagnostics.final_stop_reason = "Iteration limit reached";
    } else if (fevals >= maxfevals_val) {
      convergence = 2;
      message = stop_message(2);
      diagnostics.final_stop_reason = "Function evaluation limit reached";
    } else if (!have_finite_best) {
      convergence = 3;
      message = stop_message(3);
      diagnostics.final_stop_reason = "No finite objective values found";
    } else {
      convergence = 0;
      message = stop_message(0);
      diagnostics.final_stop_reason = "Converged";
    }
  }

  auto end_time = std::chrono::high_resolution_clock::now();
  diagnostics.total_time_ms =
      std::chrono::duration<double, std::milli>(end_time - start_time).count();
  diagnostics.final_precision_sigma = state.sigma;

  const double best_improvement =
      std::isfinite(initial_best_internal)
          ? (initial_best_internal - best_internal)
          : std::numeric_limits<double>::quiet_NaN();
  const bool improved_from_start =
      std::isfinite(best_improvement) &&
      best_improvement > 1e-12 * std::max(1.0, std::abs(initial_best_internal));
  const bool success =
      (convergence == 0 || convergence == 8) && have_finite_best;

  Eigen::VectorXd best_user_x = best_x.array() * scale.array();
  Rcpp::NumericVector par_out = to_rvec(best_user_x, par_names, has_names);
  Rcpp::NumericVector parscale_out = to_rvec(scale, par_names, has_names);
  Rcpp::IntegerVector counts = Rcpp::IntegerVector::create(
      Rcpp::Named("fn") = fevals, Rcpp::Named("gr") = 0,
      Rcpp::Named("hess") = NA_INTEGER);

  Rcpp::List out = Rcpp::List::create(
      Rcpp::Named("par") = par_out, Rcpp::Named("argument") = par_out,
      Rcpp::Named("value") = have_finite_best ? best_eval.target : NA_REAL,
      Rcpp::Named("objective") =
          have_finite_best ? best_eval.objective : NA_REAL,
      Rcpp::Named("penalty") = have_finite_best ? best_eval.penalty : NA_REAL,
      Rcpp::Named("counts") = counts, Rcpp::Named("fevals") = fevals,
      Rcpp::Named("iterations") = generation,
      Rcpp::Named("convergence") = success ? 0 : convergence,
      Rcpp::Named("message") = message, Rcpp::Named("success") = success,
      Rcpp::Named("minimize") = minimize, Rcpp::Named("maximize") = !minimize,
      Rcpp::Named("bad_value") = bad_value,
      Rcpp::Named("catch_errors") = catch_errors,
      Rcpp::Named("stop_on_bad_fn") = stop_on_bad_fn,
      Rcpp::Named("seed") = seed.isNull()
                                ? Rcpp::IntegerVector::create(NA_INTEGER)
                                : Rcpp::IntegerVector::create(seed_value),
      Rcpp::Named("cma_rng_seed") = static_cast<double>(cma_seed),
      Rcpp::Named("initial_value") = initial_value,
      Rcpp::Named("best_improvement_internal") = best_improvement,
      Rcpp::Named("improved_from_start") = improved_from_start,
      Rcpp::Named("bad_fn_count") = bad_fn_count,
      Rcpp::Named("auto_precision") = auto_precision,
      Rcpp::Named("precision_phase_reached") = (current_phase == 2),
      Rcpp::Named("final_precision_sigma") = diagnostics.final_precision_sigma,
      Rcpp::Named("parscale") = parscale_out,
      Rcpp::Named("sigma") = state.sigma, Rcpp::Named("minstd") = minstd,
      Rcpp::Named("maxstd") = maxstd, Rcpp::Named("minstd_internal") = minstd,
      Rcpp::Named("maxstd_internal") = maxstd,
      Rcpp::Named("coordinate_std_scale") = "internal",
      Rcpp::Named("lambda") = lambda_val, Rcpp::Named("mu") = mu,
      Rcpp::Named("mu_eff") = mu_eff, Rcpp::Named("active_cma") = active_cma,
      Rcpp::Named("last_improve_iteration") = last_improve_generation,
      Rcpp::Named("final_axis_ratio") = axis_ratio);

  out["diagnostics"] = Rcpp::List::create(
      Rcpp::Named("restart_count") = diagnostics.restart_count,
      Rcpp::Named("boundary_corrections") = diagnostics.boundary_corrections,
      Rcpp::Named("first_random_normal") = diagnostics.first_random_normal,
      Rcpp::Named("eigen_decompositions") = diagnostics.eigen_decompositions,
      Rcpp::Named("active_cma_updates") = diagnostics.active_cma_updates,
      Rcpp::Named("total_time_ms") = diagnostics.total_time_ms,
      Rcpp::Named("final_precision_sigma") = diagnostics.final_precision_sigma,
      Rcpp::Named("stop_reason") = diagnostics.final_stop_reason,
      Rcpp::Named("generation_best") = last_improve_generation);

  if (return_trace) {
    out["trace"] = make_trace_df(trace);
  }

  return out;
}

// Package-internal direct API.
// CMA-ES is derivative-free and minimizes by default.
// CMA-ES optimizer backend.
// @param fn Objective function.
Rcpp::List sfa_native::cmaes_cpp(Rcpp::NumericVector start, Rcpp::Function fn,
                                 bool maximize,
                                 Rcpp::Nullable<Rcpp::List> control) {
  Rcpp::List ctrl = frontier_opt::fo_make_control(control);
  const bool minimize = !maximize;
  std::string parscale_method;
  Rcpp::NumericVector parscale =
      frontier_opt::fo_make_parscale(start, ctrl, &parscale_method);

  Rcpp::List out = cmaes_cpp_impl(
      fn, start, frontier_opt::fo_ctrl_double(ctrl, "sigma", 0.5),
      frontier_opt::fo_ctrl_int(
          ctrl, "itermax",
          frontier_opt::fo_ctrl_int(
              ctrl, "iterlim", frontier_opt::fo_ctrl_int(ctrl, "maxit", 1000))),
      frontier_opt::fo_ctrl_nullable_int(ctrl, "lambda"),
      frontier_opt::fo_ctrl_double(ctrl, "sigma_stop", 1e-8),
      frontier_opt::fo_ctrl_nullable_int(ctrl, "maxfevals"),
      frontier_opt::fo_ctrl_double(ctrl, "tolfun", 1e-8),
      frontier_opt::fo_ctrl_double(ctrl, "xtol", 1e-8),
      frontier_opt::fo_has_name(ctrl, "tolfun_hist")
          ? frontier_opt::fo_ctrl_nullable_int(ctrl, "tolfun_hist")
          : frontier_opt::fo_ctrl_nullable_int(ctrl, "tolfun_hist_size"),
      Rcpp::Nullable<Rcpp::NumericVector>(parscale), minimize,
      frontier_opt::fo_ctrl_int(
          ctrl, "print_iter",
          frontier_opt::fo_ctrl_int(ctrl, "print_level", 0)),
      frontier_opt::fo_has_name(ctrl, "penalty")
          ? frontier_opt::fo_ctrl_fun(ctrl, "penalty")
          : frontier_opt::fo_ctrl_fun(ctrl, "penaltyfun"),
      frontier_opt::fo_ctrl_bool(ctrl, "return_trace", false),
      frontier_opt::fo_ctrl_int(ctrl, "trace_every", 1),
      frontier_opt::fo_ctrl_double(ctrl, "bad_value", 1e100),
      frontier_opt::fo_ctrl_nullable_double(ctrl, "fstop"),
      frontier_opt::fo_ctrl_bool(ctrl, "stop_on_bad_fn", false)
          ? false
          : frontier_opt::fo_ctrl_bool(ctrl, "catch_errors", true),
      frontier_opt::fo_ctrl_bool(ctrl, "stop_on_bad_fn", false),
      frontier_opt::fo_ctrl_nullable_double(ctrl, "time_limit_sec"),
      frontier_opt::fo_ctrl_nullable_int(ctrl, "seed"),
      frontier_opt::fo_ctrl_bool(ctrl, "active_cma", true),
      frontier_opt::fo_ctrl_double(ctrl, "covariance_reg", 1e-6),
      frontier_opt::fo_ctrl_bool(ctrl, "auto_precision", true),
      frontier_opt::fo_ctrl_double(ctrl, "precision_phase_ratio", 0.3),
      frontier_opt::fo_ctrl_double(ctrl, "precision_sigma_factor", 0.01),
      frontier_opt::fo_ctrl_double(ctrl, "precision_lambda_factor", 2.0));

  out["parscale_method"] = parscale_method;

  // Wrapper-level diagnostics.
  // The implementation should normally return these fields directly;
  // these fallbacks keep the result shape stable if an older implementation is
  // used.
  if (!out.containsElementNamed("generation_best")) {
    if (out.containsElementNamed("last_improve_iteration")) {
      out["generation_best"] = out["last_improve_iteration"];
    } else {
      out["generation_best"] = NA_INTEGER;
    }
  }

  if (!out.containsElementNamed("seed")) {
    out["seed"] = Rcpp::IntegerVector::create(NA_INTEGER);
  }
  if (!out.containsElementNamed("cma_rng_seed")) {
    out["cma_rng_seed"] = NA_REAL;
  }
  if (!out.containsElementNamed("initial_value")) {
    out["initial_value"] = NA_REAL;
  }
  if (!out.containsElementNamed("improved_from_start")) {
    out["improved_from_start"] = NA_LOGICAL;
  }

  if (!out.containsElementNamed("diagnostics")) {
    out["diagnostics"] = Rcpp::List::create(
        Rcpp::Named("seed") = out["seed"],
        Rcpp::Named("cma_rng_seed") = out["cma_rng_seed"],
        Rcpp::Named("generation_best") = out["generation_best"],
        Rcpp::Named("initial_value") = out["initial_value"],
        Rcpp::Named("improved_from_start") = out["improved_from_start"]);
  }

  out = frontier_opt::fo_standardize_result(out, "CMA-ES", maximize);

  const bool warn_nonconvergence = frontier_opt::fo_ctrl_bool(
      ctrl, "warn_nonconvergence",
      frontier_opt::fo_ctrl_bool(ctrl, "warn", true));

  frontier_opt::fo_warn_if_not_converged(out, "CMA-ES", warn_nonconvergence);

  return out;
}
