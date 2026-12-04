////////////////////////////////////////////////////////////////////////////////
//
// Weibull normal-noise streaming likelihood
//
////////////////////////////////////////////////////////////////////////////////

// Model and notation ----------
// Distributions are conditional on the model covariates.
// Y_i = x_i' beta + V_i - S*U_i, with U_i and V_i independent.
// V_i ~ N(0, sigma_v_i^2).
// S = 1 gives production/profit orientation and S = -1 gives cost orientation.
// eps_i = Y_i - x_i' beta uses the supplied coefficient vector.

// Distribution and parameterization ----------
// Observation indices are omitted in the distribution formulas.
// The density is given for u > 0 and is zero for u < 0.
// Values at individual endpoints do not affect the distribution.
// For w = u/sigma_u,
// f_U(u) = k*w^(k - 1)*exp(-w^k)/sigma_u.
// Parameters satisfy sigma_u > 0 and k > 0.
// sigma_u is the Weibull scale, rather than the standard deviation of U.
// Gamma denotes the gamma function.

// Moments and special cases ----------
// For raw moment M_r = E[U^r] and r > -k,
// M_r = sigma_u^r*Gamma(1 + r/k).
// E[U] = M_1 and Var(U) = M_2 - M_1^2.
// At k = 1 this is exponential with the same sigma_u.
// At k = 2 this is Rayleigh with Rayleigh scale sigma_u/sqrt(2).

// Links and parameter order ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// Parameter order: beta, delta, phi, log_k.
// k = exp(log_k).
// Shape parameters are common across observations.

// Simulation and derivatives ----------
// For H uniform on (0, 1), T = -log(1 - H) follows Exp(rate = 1).
// Use U = sigma_u*T^(1/k) and average the normal outcome density.
// Scale and shape scores differentiate this explicit node image.

// Streaming contract ----------
// Fixed uniform/QMC streams make the finite simulated objective reproducible.
// Contributions are accumulated with log-sum-exp without an N-by-Nsim draw
// matrix.
// Observation weights multiply log likelihoods and score rows.
// Positive shape parameters are supplied on their natural-log coordinates.
// The mathematical domain is stated above and numerical shape bounds still
// apply.
// Scores follow this file's proposal or transformation at the fixed draws.

// R convention: R/sfacross-weibull.R.

#include "../include/sfa_native.h"
#include <Rcpp.h>

#include "../include/sfacross_mode_internal.h"
#include "../numerics/qmc_internal.h"
#include "../numerics/sl_stream_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace sfar_weibull_sl {

inline double log_add_exp(double a, double b) {
  const double neg_inf = -std::numeric_limits<double>::infinity();

  if (a == neg_inf) {
    return b;
  }

  if (b == neg_inf) {
    return a;
  }

  if ((std::isinf(a) && a > 0.0) || (std::isinf(b) && b > 0.0)) {
    return std::numeric_limits<double>::infinity();
  }

  const double m = std::max(a, b);

  return m + std::log1p(std::exp(-std::fabs(a - b)));
}

inline double conditional_mode(double k, double sigma_u, double sigma_v,
                               double epsilon, double S) {
  return sfar_modes::weibull(k, sigma_u, sigma_v, epsilon, S);
}

} // namespace sfar_weibull_sl

// ============================================================================
// Streaming Weibull-Normal simulated likelihood
// ============================================================================

// Streaming Weibull-Normal simulated likelihood
// Computes the Weibull-Normal simulated log-likelihood and analytical
// observation-level score without storing an N x R matrix of simulation draws.
// Optionally, the same simulated posterior weights are reused to compute
// conditional inefficiency and efficiency measures.
// The Weibull inverse-CDF representation is
// \deqn{U = \sigma_u[-\log(1-H)]^{1/k}, \quad H \sim U(0,1).}
Rcpp::List sfa_native::cweibullnormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency) {

  // ========================================================================
  // Dimensions and validation
  // ========================================================================

  const int N = Yvar.size();
  const int nparm = parm.size();
  const int expected_nparm = nXvar + nuZUvar + nvZVvar + 1;

  if (N < 1) {
    Rcpp::stop("'Yvar' must contain at least one observation.");
  }

  if (nparm != expected_nparm) {
    Rcpp::stop("The length of 'parm' does not match the model dimensions.");
  }

  if (Xvar.nrow() != N || Xvar.ncol() != nXvar) {
    Rcpp::stop("'Xvar' has incompatible dimensions.");
  }

  if (uHvar.nrow() != N || uHvar.ncol() != nuZUvar) {
    Rcpp::stop("'uHvar' has incompatible dimensions.");
  }

  if (vHvar.nrow() != N || vHvar.ncol() != nvZVvar) {
    Rcpp::stop("'vHvar' has incompatible dimensions.");
  }

  if (wHvar.size() != N) {
    Rcpp::stop("'wHvar' must have one value per observation.");
  }

  if (Nsim < 1) {
    Rcpp::stop("'Nsim' must be a positive integer.");
  }

  if (!std::isfinite(S) || !(S == 1.0 || S == -1.0)) {
    Rcpp::stop("'S' must equal 1 or -1.");
  }

  if (!std::isfinite(logShape_min) || !std::isfinite(logShape_max) ||
      logShape_min >= logShape_max) {
    Rcpp::stop("Invalid log-k numerical safety bounds.");
  }

  for (int i = 0; i < N; ++i) {
    if (!std::isfinite(wHvar[i]) || wHvar[i] < 0.0) {
      Rcpp::stop("'wHvar' must contain finite nonnegative weights.");
    }
  }

  // ========================================================================
  // Parameter indices and Weibull shape
  // ========================================================================

  const int idx_beta = 0;
  const int idx_delta = nXvar;
  const int idx_phi = nXvar + nuZUvar;
  const int idx_log_k = nXvar + nuZUvar + nvZVvar;

  const double log_k = parm[idx_log_k];

  // ========================================================================
  // Outputs
  // ========================================================================

  Rcpp::NumericVector ll(N);
  Rcpp::NumericMatrix gradient(N, nparm);

  Rcpp::NumericVector u_cond(N, NA_REAL);
  Rcpp::NumericVector mode_cond(N, NA_REAL);
  Rcpp::NumericVector te_jlms(N, NA_REAL);
  Rcpp::NumericVector te_bc(N, NA_REAL);
  Rcpp::NumericVector te_bc_reciprocal(N, NA_REAL);
  Rcpp::NumericVector te_mode(N, NA_REAL);

  auto result_list = [&]() {
    if (!return_efficiency) {
      return Rcpp::List::create(Rcpp::Named("ll") = ll,
                                Rcpp::Named("gradient") = gradient);
    }

    return Rcpp::List::create(
        Rcpp::Named("ll") = ll, Rcpp::Named("gradient") = gradient,
        Rcpp::Named("u") = u_cond, Rcpp::Named("m") = mode_cond,
        Rcpp::Named("teJLMS") = te_jlms, Rcpp::Named("teBC") = te_bc,
        Rcpp::Named("teBC_reciprocal") = te_bc_reciprocal,
        Rcpp::Named("teMO") = te_mode);
  };

  auto invalid_all = [&]() {
    std::fill(ll.begin(), ll.end(), -1e100);
    std::fill(gradient.begin(), gradient.end(), NA_REAL);
    std::fill(u_cond.begin(), u_cond.end(), NA_REAL);
    std::fill(mode_cond.begin(), mode_cond.end(), NA_REAL);
    std::fill(te_jlms.begin(), te_jlms.end(), NA_REAL);
    std::fill(te_bc.begin(), te_bc.end(), NA_REAL);
    std::fill(te_bc_reciprocal.begin(), te_bc_reciprocal.end(), NA_REAL);
    std::fill(te_mode.begin(), te_mode.end(), NA_REAL);

    return result_list();
  };

  if (!std::isfinite(log_k) || log_k <= logShape_min || log_k >= logShape_max) {
    return invalid_all();
  }

  const double k = std::exp(log_k);
  const double inv_k = std::exp(-log_k);

  if (!std::isfinite(k) || !std::isfinite(inv_k) || k <= 0.0) {
    return invalid_all();
  }

  // ========================================================================
  // Simulation configuration
  // ========================================================================

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;

  try {
    sim.type = sfar_qmc::parse_draw_type(simType);
  } catch (const std::exception &e) {
    Rcpp::stop(e.what());
  }

  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  std::unique_ptr<sfar_qmc::DrawStream> draws;

  try {
    draws.reset(new sfar_qmc::DrawStream(N, sim));
  } catch (const std::exception &e) {
    Rcpp::stop(e.what());
  }

  // ========================================================================
  // Constants
  // ========================================================================

  const double log_Nsim = std::log(static_cast<double>(Nsim));
  const double log_two_pi = std::log(2.0 * std::acos(-1.0));
  const double log_double_max = std::log(std::numeric_limits<double>::max());
  const double neg_inf = -std::numeric_limits<double>::infinity();

  auto invalidate_row = [&](int i) {
    ll[i] = -1e100;

    for (int j = 0; j < nparm; ++j) {
      gradient(i, j) = NA_REAL;
    }

    if (return_efficiency) {
      u_cond[i] = NA_REAL;
      mode_cond[i] = NA_REAL;
      te_jlms[i] = NA_REAL;
      te_bc[i] = NA_REAL;
      te_bc_reciprocal[i] = NA_REAL;
      te_mode[i] = NA_REAL;
    }
  };

  // ========================================================================
  // Observation loop
  // ========================================================================

  for (int i = 0; i < N; ++i) {
    if (i > 0 && i % 25 == 0) {
      Rcpp::checkUserInterrupt();
    }

    const double observation_weight = wHvar[i];

    if (observation_weight == 0.0 && !return_efficiency) {
      ll[i] = 0.0;

      for (int j = 0; j < nparm; ++j) {
        gradient(i, j) = 0.0;
      }

      continue;
    }

    // ======================================================================
    // Linear predictors
    // ======================================================================

    double frontier_mean = 0.0;

    for (int j = 0; j < nXvar; ++j) {
      frontier_mean += Xvar(i, j) * parm[idx_beta + j];
    }

    double Wu = 0.0;

    for (int j = 0; j < nuZUvar; ++j) {
      Wu += uHvar(i, j) * parm[idx_delta + j];
    }

    double Wv = 0.0;

    for (int j = 0; j < nvZVvar; ++j) {
      Wv += vHvar(i, j) * parm[idx_phi + j];
    }

    const double epsilon = Yvar[i] - frontier_mean;
    const double sigma_u = std::exp(0.5 * Wu);
    const double sigma_v = std::exp(0.5 * Wv);
    const double inv_sigma_v2 = std::exp(-Wv);

    if (!std::isfinite(Wu) || !std::isfinite(Wv) || !std::isfinite(epsilon) ||
        !std::isfinite(sigma_u) || !std::isfinite(sigma_v) ||
        !std::isfinite(inv_sigma_v2) || sigma_u <= 0.0 || sigma_v <= 0.0) {
      invalidate_row(i);
      continue;
    }

    // ======================================================================
    // Online simulated likelihood and score
    // statistic 0 = beta-index contribution
    // statistic 1 = Wu contribution
    // statistic 2 = Wv kernel contribution
    // statistic 3 = log(k) contribution
    // ======================================================================

    sfar_sl::LogWeightedAccumulator accumulator(4);
    std::vector<double> statistics(4, 0.0);

    double log_num_u = neg_inf;
    double log_num_te = neg_inf;
    double log_num_recip = neg_inf;

    bool bad_simulation = false;

    for (int r = 0; r < Nsim; ++r) {
      if (r > 0 && (r & 262143) == 0) {
        Rcpp::checkUserInterrupt();
      }

      const double H = (*draws)(i, r);

      if (!std::isfinite(H) || H <= 0.0 || H >= 1.0) {
        bad_simulation = true;
        break;
      }

      // --------------------------------------------------------------------
      // T = -log(1-H) ~ Exp(1)
      // --------------------------------------------------------------------

      const double T = -std::log1p(-H);

      if (!std::isfinite(T) || T <= 0.0) {
        bad_simulation = true;
        break;
      }

      const double log_T = std::log(T);

      // --------------------------------------------------------------------
      // Weibull inverse-CDF draw
      // log U = Wu/2 + log(T)/k.
      // --------------------------------------------------------------------

      const double log_U = 0.5 * Wu + inv_k * log_T;

      // If U overflows, its Gaussian kernel is numerically zero for ordinary
      // parameter scales.
      // Treat the draw as a zero-contribution draw rather than invalidating the
      // whole observation.
      if (!std::isfinite(log_U) || log_U >= log_double_max) {
        continue;
      }

      const double Udraw = std::exp(log_U);
      const double b = epsilon + S * Udraw;
      const double r2 = b * b * inv_sigma_v2;

      if (!std::isfinite(Udraw) || Udraw <= 0.0 || !std::isfinite(b) ||
          !std::isfinite(r2)) {
        continue;
      }

      const double log_term = -0.5 * r2;

      // --------------------------------------------------------------------
      // Draw-level score kernels
      // --------------------------------------------------------------------

      statistics[0] = b * inv_sigma_v2;

      statistics[1] = -0.5 * S * Udraw * b * inv_sigma_v2;

      statistics[2] = 0.5 * r2;

      statistics[3] = S * Udraw * b * inv_sigma_v2 * inv_k * log_T;

      if (!std::isfinite(log_term) || !std::isfinite(statistics[0]) ||
          !std::isfinite(statistics[1]) || !std::isfinite(statistics[2]) ||
          !std::isfinite(statistics[3])) {
        // The contribution is effectively zero only when the Gaussian kernel is
        // already far in the tail.
        // Otherwise treat this as a bad row.
        if (std::isfinite(log_term) && log_term < -745.0) {
          continue;
        }

        bad_simulation = true;
        break;
      }

      accumulator.add(log_term, statistics);

      if (return_efficiency) {
        log_num_u = sfar_weibull_sl::log_add_exp(log_num_u, log_term + log_U);

        log_num_te = sfar_weibull_sl::log_add_exp(log_num_te, log_term - Udraw);

        const double sigma_v2 = sigma_v * sigma_v;
        double log_recip_term = log_term + Udraw;

        if (std::isfinite(sigma_v2)) {
          const double center = sigma_v2 - S * epsilon;
          const double z_recip = (Udraw - center) / sigma_v;

          if (std::isfinite(z_recip)) {
            log_recip_term =
                0.5 * sigma_v2 - S * epsilon - 0.5 * z_recip * z_recip;
          }
        }

        log_num_recip =
            sfar_weibull_sl::log_add_exp(log_num_recip, log_recip_term);
      }
    }

    if (bad_simulation || !accumulator.valid()) {
      invalidate_row(i);
      continue;
    }

    // ======================================================================
    // Simulated log likelihood
    // ======================================================================

    const double log_sum = accumulator.log_sum();

    double lli = -0.5 * Wv - 0.5 * log_two_pi + log_sum - log_Nsim;

    // ======================================================================
    // Complete scalar scores
    // ======================================================================

    const double score_beta = accumulator.mean(0);
    const double score_Wu = accumulator.mean(1);
    const double score_Wv = -0.5 + accumulator.mean(2);
    const double score_log_k = accumulator.mean(3);

    if (!std::isfinite(lli) || !std::isfinite(score_beta) ||
        !std::isfinite(score_Wu) || !std::isfinite(score_Wv) ||
        !std::isfinite(score_log_k)) {
      invalidate_row(i);
      continue;
    }

    // ======================================================================
    // Optional conditional inefficiency and efficiency measures
    // ======================================================================

    if (return_efficiency) {
      if (log_num_u != neg_inf && std::isfinite(log_num_u)) {
        const double ui = std::exp(log_num_u - log_sum);

        if (std::isfinite(ui) && ui >= 0.0) {
          u_cond[i] = ui;
          te_jlms[i] = std::exp(-ui);
        }
      } else {
        // All posterior mass numerically at U = 0.
        u_cond[i] = 0.0;
        te_jlms[i] = 1.0;
      }

      if (log_num_te != neg_inf && std::isfinite(log_num_te)) {
        te_bc[i] = std::exp(log_num_te - log_sum);

        if (!std::isfinite(te_bc[i])) {
          te_bc[i] = NA_REAL;
        }
      }

      if (log_num_recip != neg_inf) {
        const double log_te_recip = log_num_recip - log_sum;

        if (std::isfinite(log_te_recip)) {
          te_bc_reciprocal[i] = std::exp(log_te_recip);
        } else if (log_te_recip == std::numeric_limits<double>::infinity()) {
          te_bc_reciprocal[i] = std::numeric_limits<double>::infinity();
        }
      }

      const double mi =
          sfar_weibull_sl::conditional_mode(k, sigma_u, sigma_v, epsilon, S);

      mode_cond[i] = mi;
      te_mode[i] = std::isfinite(mi) ? std::exp(-mi) : NA_REAL;
    }

    // ======================================================================
    // Observation weight and coefficient mapping
    // ======================================================================

    lli *= observation_weight;
    ll[i] = lli;

    for (int j = 0; j < nXvar; ++j) {
      gradient(i, idx_beta + j) = observation_weight * Xvar(i, j) * score_beta;
    }

    for (int j = 0; j < nuZUvar; ++j) {
      gradient(i, idx_delta + j) = observation_weight * uHvar(i, j) * score_Wu;
    }

    for (int j = 0; j < nvZVvar; ++j) {
      gradient(i, idx_phi + j) = observation_weight * vHvar(i, j) * score_Wv;
    }

    gradient(i, idx_log_k) = observation_weight * score_log_k;
  }

  return result_list();
}
