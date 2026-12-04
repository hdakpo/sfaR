////////////////////////////////////////////////////////////////////////////////
//
// Generalized beta of the second kind (GB2) normal-noise streaming likelihood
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
// f_U(u) = a*w^(a*p - 1)/[sigma_u*B(p, q)*(1 + w^a)^(p + q)].
// Here B is the beta function and sigma_u, a, p and q are positive.
// sigma_u is a scale parameter, rather than the standard deviation of U.

// Moments and special cases ----------
// For raw moment M_r = E[U^r],
// M_r = sigma_u^r*B(p + r/a, q - r/a)/B(p, q), iff -a*p < r < a*q.
// The mean M_1 exists only when a*q > 1.
// The variance M_2 - M_1^2 exists only when a*q > 2.
// Gaussian outcome conditioning gives finite nonnegative posterior moments.

// Links and parameter order ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// Parameter order: beta, delta, phi, log_a, log_p, log_q.
// a = exp(log_a), p = exp(log_p), q = exp(log_q).
// Shape parameters are common across observations.

// Simulation and derivatives ----------
// For fixed H, T = Q_Beta(H; shape1 = p, shape2 = q).
// Use U = sigma_u*exp(logit(T)/a) and average the normal outcome density.
// Native p and q scores use centered differences of logit(T) in log shapes.
// The a score differentiates the explicit power transformation.
// TMB uses its local implicit logit-quantile derivatives instead.

// Streaming contract ----------
// Fixed uniform/QMC streams make the finite simulated objective reproducible.
// Contributions are accumulated with log-sum-exp without an N-by-Nsim draw
// matrix.
// Observation weights multiply log likelihoods and score rows.
// Positive shape parameters are supplied on their natural-log coordinates.
// The mathematical domain is stated above and numerical shape bounds still
// apply.
// Scores follow this file's proposal or transformation at the fixed draws.

// R convention: R/sfacross-gb2.R.

#include "../include/sfa_native.h"
#include <Rcpp.h>

#include "../numerics/qmc_internal.h"
#include "../numerics/sl_stream_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>















namespace sfar_gb2_sl {

inline double log_add_exp(double x, double y) {
  const double neg_inf = -std::numeric_limits<double>::infinity();

  if (x == neg_inf)
    return y;

  if (y == neg_inf)
    return x;

  if ((std::isinf(x) && x > 0.0) || (std::isinf(y) && y > 0.0)) {
    return std::numeric_limits<double>::infinity();
  }

  const double m = std::max(x, y);

  return m + std::log1p(std::exp(-std::fabs(x - y)));
}

inline double logit(double t) { return std::log(t) - std::log1p(-t); }

// --------------------------------------------------------------------------
// Pathwise derivatives of logit(Q_Beta(H;
// p,q)) with respect to log(p) and log(q).
// The same fixed H is used in the centered differences.
// --------------------------------------------------------------------------

struct BetaQuantileLogitDerivatives {
  double dlogit_dlogp;
  double dlogit_dlogq;
};

inline BetaQuantileLogitDerivatives dlogit_qbeta_dlogshapes(double probability,
                                                            double log_p,
                                                            double log_q,
                                                            double step) {
  BetaQuantileLogitDerivatives out{NA_REAL, NA_REAL};

  if (!std::isfinite(probability) || probability <= 0.0 || probability >= 1.0 ||
      !std::isfinite(log_p) || !std::isfinite(log_q) || !std::isfinite(step) ||
      step <= 0.0) {
    return out;
  }

  const double p_plus = std::exp(log_p + step);

  const double p_minus = std::exp(log_p - step);

  const double q_plus = std::exp(log_q + step);

  const double q_minus = std::exp(log_q - step);

  const double p = std::exp(log_p);

  const double q = std::exp(log_q);

  if (!std::isfinite(p_plus) || !std::isfinite(p_minus) ||
      !std::isfinite(q_plus) || !std::isfinite(q_minus) || !std::isfinite(p) ||
      !std::isfinite(q) || p_plus <= 0.0 || p_minus <= 0.0 || q_plus <= 0.0 ||
      q_minus <= 0.0 || p <= 0.0 || q <= 0.0) {
    return out;
  }

  const double t_p_plus = R::qbeta(probability, p_plus, q, true, false);

  const double t_p_minus = R::qbeta(probability, p_minus, q, true, false);

  const double t_q_plus = R::qbeta(probability, p, q_plus, true, false);

  const double t_q_minus = R::qbeta(probability, p, q_minus, true, false);

  auto valid_t = [](double t) {
    return std::isfinite(t) && t > 0.0 && t < 1.0;
  };

  if (!valid_t(t_p_plus) || !valid_t(t_p_minus) || !valid_t(t_q_plus) ||
      !valid_t(t_q_minus)) {
    return out;
  }

  out.dlogit_dlogp = (logit(t_p_plus) - logit(t_p_minus)) / (2.0 * step);

  out.dlogit_dlogq = (logit(t_q_plus) - logit(t_q_minus)) / (2.0 * step);

  if (!std::isfinite(out.dlogit_dlogp))
    out.dlogit_dlogp = NA_REAL;

  if (!std::isfinite(out.dlogit_dlogq))
    out.dlogit_dlogq = NA_REAL;

  return out;
}

// --------------------------------------------------------------------------
// Stable softplus.
// --------------------------------------------------------------------------

inline double softplus(double x) {
  if (x > 0.0) {
    return x + std::log1p(std::exp(-x));
  }

  return std::log1p(std::exp(x));
}

// --------------------------------------------------------------------------
// Conditional posterior mode.
// Posterior log density, up to an additive constant:
//   l(u) =
//     (a p - 1) log u
//     - (p + q) log[1 + (u/sigma_u)^a]
//     - (epsilon + S u)^2 / (2 sigma_v^2).
// If a p < 1, the density diverges at zero and the boundary mode is zero.
// Otherwise we maximize globally on the log-u scale.
// No global log-concavity assumption is imposed.
// --------------------------------------------------------------------------

inline double conditional_mode(double a, double p, double q, double sigma_u,
                               double sigma_v, double epsilon, double S) {
  if (!std::isfinite(a) || !std::isfinite(p) || !std::isfinite(q) ||
      !std::isfinite(sigma_u) || !std::isfinite(sigma_v) ||
      !std::isfinite(epsilon) || !std::isfinite(S) || a <= 0.0 || p <= 0.0 ||
      q <= 0.0 || sigma_u <= 0.0 || sigma_v <= 0.0) {
    return NA_REAL;
  }

  const double ap = a * p;

  if (ap < 1.0) {
    return 0.0;
  }

  const double log_sigma_u = std::log(sigma_u);

  const double log_double_max = std::log(std::numeric_limits<double>::max());

  const double log_double_min = std::log(std::numeric_limits<double>::min());

  auto log_density = [&](double log_u) -> double {
    if (!std::isfinite(log_u)) {
      return -std::numeric_limits<double>::infinity();
    }

    if (log_u >= log_double_max - 2.0) {
      return -std::numeric_limits<double>::infinity();
    }

    const double u = log_u <= log_double_min ? 0.0 : std::exp(log_u);

    const double az = a * (log_u - log_sigma_u);

    const double gaussian = (epsilon + S * u) / sigma_v;

    if (!std::isfinite(gaussian)) {
      return -std::numeric_limits<double>::infinity();
    }

    return (ap - 1.0) * log_u - (p + q) * softplus(az) -
           0.5 * gaussian * gaussian;
  };

  // ------------------------------------------------------------------------
  // Search centers from the prior mode, the scale, and the Gaussian kernel.
  // ------------------------------------------------------------------------

  std::vector<double> centers;

  centers.push_back(log_sigma_u);

  if (ap > 1.0) {
    const double ratio = (ap - 1.0) / (a * q + 1.0);

    if (std::isfinite(ratio) && ratio > 0.0) {
      centers.push_back(log_sigma_u + std::log(ratio) / a);
    }
  }

  const double likelihood_mode = std::max(0.0, -S * epsilon);

  if (likelihood_mode > 0.0) {
    centers.push_back(std::log(likelihood_mode));
  }

  centers.push_back(std::log(sigma_v));

  double lower = *std::min_element(centers.begin(), centers.end()) - 25.0;

  double upper = *std::max_element(centers.begin(), centers.end()) + 25.0;

  lower = std::max(lower, log_double_min + 5.0);

  upper = std::min(upper, log_double_max - 5.0);

  const int n_grid = 801;

  std::vector<double> grid(n_grid);

  std::vector<double> value(n_grid);

  for (int j = 0; j < n_grid; ++j) {
    const double fraction =
        static_cast<double>(j) / static_cast<double>(n_grid - 1);

    grid[j] = lower + fraction * (upper - lower);

    value[j] = log_density(grid[j]);
  }

  auto golden_max = [&](double lo, double hi) {
    const double invphi = (std::sqrt(5.0) - 1.0) / 2.0;

    double c = hi - invphi * (hi - lo);

    double d = lo + invphi * (hi - lo);

    double fc = log_density(c);

    double fd = log_density(d);

    for (int iter = 0; iter < 120; ++iter) {
      if (fc > fd) {
        hi = d;
        d = c;
        fd = fc;
        c = hi - invphi * (hi - lo);
        fc = log_density(c);
      } else {
        lo = c;
        c = d;
        fc = fd;
        d = lo + invphi * (hi - lo);
        fd = log_density(d);
      }
    }

    return 0.5 * (lo + hi);
  };

  double best_log_u = grid[static_cast<size_t>(std::distance(
      value.begin(), std::max_element(value.begin(), value.end())))];

  double best_value = log_density(best_log_u);

  for (int j = 1; j < n_grid - 1; ++j) {
    if (std::isfinite(value[j]) && value[j] >= value[j - 1] &&
        value[j] >= value[j + 1]) {
      const double candidate = golden_max(grid[j - 1], grid[j + 1]);

      const double candidate_value = log_density(candidate);

      if (std::isfinite(candidate_value) && candidate_value > best_value) {
        best_log_u = candidate;

        best_value = candidate_value;
      }
    }
  }

  // ap == 1 has a finite boundary density.
  if (ap == 1.0) {
    const double boundary_value =
        -0.5 * (epsilon / sigma_v) * (epsilon / sigma_v);

    if (boundary_value >= best_value) {
      return 0.0;
    }
  }

  const double mode = std::exp(best_log_u);

  return std::isfinite(mode) ? mode : NA_REAL;
}

} // namespace sfar_gb2_sl

// ============================================================================
// Streaming GB2-Normal simulated likelihood, score, and efficiencies
// ============================================================================

// Streaming GB2-Normal SL engine
Rcpp::List sfa_native::cgb2normlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    double shape_fd_step, bool return_efficiency) {
  using sfar_gb2_sl::conditional_mode;
  using sfar_gb2_sl::log_add_exp;

  const int N = Yvar.size();

  const int nparm = parm.size();

  const int expected_nparm = nXvar + nuZUvar + nvZVvar + 3;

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
    Rcpp::stop("Invalid log-shape numerical safety bounds.");
  }

  if (!std::isfinite(shape_fd_step) || shape_fd_step <= 0.0) {
    Rcpp::stop("'shape_fd_step' must be positive and finite.");
  }

  for (int i = 0; i < N; ++i) {
    if (!std::isfinite(wHvar[i]) || wHvar[i] < 0.0) {
      Rcpp::stop("'wHvar' must contain finite nonnegative weights.");
    }
  }

  // ==========================================================================
  // Parameter indices
  // ==========================================================================

  const int idx_beta = 0;

  const int idx_delta = nXvar;

  const int idx_phi = nXvar + nuZUvar;

  const int idx_log_a = nXvar + nuZUvar + nvZVvar;

  const int idx_log_p = idx_log_a + 1;

  const int idx_log_q = idx_log_p + 1;

  const double log_a = parm[idx_log_a];

  const double log_p = parm[idx_log_p];

  const double log_q = parm[idx_log_q];

  // ==========================================================================
  // Outputs
  // ==========================================================================

  Rcpp::NumericVector ll(N);

  Rcpp::NumericMatrix gradient(N, nparm);

  Rcpp::NumericVector u_cond(N, NA_REAL);

  Rcpp::NumericVector mode_cond(N, NA_REAL);

  Rcpp::NumericVector te_jlms(N, NA_REAL);

  Rcpp::NumericVector te_bc(N, NA_REAL);

  Rcpp::NumericVector te_bc_reciprocal(N, NA_REAL);

  Rcpp::NumericVector te_mode(N, NA_REAL);

  auto make_result = [&]() {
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

    return make_result();
  };

  if (!std::isfinite(log_a) || !std::isfinite(log_p) || !std::isfinite(log_q) ||
      log_a <= logShape_min || log_a >= logShape_max || log_p <= logShape_min ||
      log_p >= logShape_max || log_q <= logShape_min || log_q >= logShape_max) {
    return invalid_all();
  }

  const double shape_a = std::exp(log_a);

  const double shape_p = std::exp(log_p);

  const double shape_q = std::exp(log_q);

  if (!std::isfinite(shape_a) || !std::isfinite(shape_p) ||
      !std::isfinite(shape_q) || shape_a <= 0.0 || shape_p <= 0.0 ||
      shape_q <= 0.0) {
    return invalid_all();
  }

  const double inv_a = 1.0 / shape_a;

  // ==========================================================================
  // Simulation configuration
  // ==========================================================================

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

  // ==========================================================================
  // Constants
  // ==========================================================================

  const double log_Nsim = std::log(static_cast<double>(Nsim));

  const double log_two_pi = std::log(2.0 * std::acos(-1.0));

  const double neg_inf = -std::numeric_limits<double>::infinity();

  const double log_double_max = std::log(std::numeric_limits<double>::max());

  const double log_double_min =
      std::log(std::numeric_limits<double>::denorm_min());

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

  // ==========================================================================
  // Observation loop
  // ==========================================================================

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

    // ========================================================================
    // Linear predictors
    // ========================================================================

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

    // ========================================================================
    // Streaming posterior/score accumulation
    // statistics:
    //   0 = frontier-index score multiplier
    //   1 = Wu score
    //   2 = Gaussian part of Wv score
    //   3 = log(a) score
    //   4 = log(p) score
    //   5 = log(q) score
    // ========================================================================

    sfar_sl::LogWeightedAccumulator accumulator(6);

    std::vector<double> statistics(6, 0.0);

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

      // ----------------------------------------------------------------------
      // T ~ Beta(p,q)
      // ----------------------------------------------------------------------

      const double Tdraw = R::qbeta(H, shape_p, shape_q, true, false);

      if (!std::isfinite(Tdraw) || Tdraw <= 0.0 || Tdraw >= 1.0) {
        bad_simulation = true;

        break;
      }

      const double log_odds = sfar_gb2_sl::logit(Tdraw);

      const double log_U = 0.5 * Wu + inv_a * log_odds;

      if (!std::isfinite(log_U)) {
        bad_simulation = true;

        break;
      }

      // Extremely large U has effectively zero Gaussian posterior weight.
      if (log_U >= log_double_max) {
        continue;
      }

      const double Udraw = log_U <= log_double_min ? 0.0 : std::exp(log_U);

      if (!std::isfinite(Udraw) || Udraw < 0.0) {
        bad_simulation = true;

        break;
      }

      const double composite = epsilon + S * Udraw;

      if (!std::isfinite(composite)) {
        continue;
      }

      const double r2 = composite * composite * inv_sigma_v2;

      if (!std::isfinite(r2)) {
        continue;
      }

      const double log_term = -0.5 * r2;

      // ----------------------------------------------------------------------
      // Conditional efficiency numerators
      // ----------------------------------------------------------------------

      if (return_efficiency) {
        if (Udraw > 0.0) {
          log_num_u = log_add_exp(log_num_u, log_term + log_U);
        }

        log_num_te = log_add_exp(log_num_te, log_term - Udraw);

        const double sigma_v2 = sigma_v * sigma_v;

        double log_recip_term = neg_inf;

        if (std::isfinite(sigma_v2)) {
          const double center = sigma_v2 - S * epsilon;

          const double z_recip = (Udraw - center) / sigma_v;

          if (std::isfinite(z_recip)) {
            log_recip_term =
                0.5 * sigma_v2 - S * epsilon - 0.5 * z_recip * z_recip;
          }
        } else {
          log_recip_term = log_term + Udraw;
        }

        log_num_recip = log_add_exp(log_num_recip, log_recip_term);
      }

      // ----------------------------------------------------------------------
      // Pathwise shape derivatives
      // ----------------------------------------------------------------------

      const sfar_gb2_sl::BetaQuantileLogitDerivatives qderiv =
          sfar_gb2_sl::dlogit_qbeta_dlogshapes(H, log_p, log_q, shape_fd_step);

      if (!std::isfinite(qderiv.dlogit_dlogp) ||
          !std::isfinite(qderiv.dlogit_dlogq)) {
        if (log_term < -745.0) {
          continue;
        }

        bad_simulation = true;

        break;
      }

      // ----------------------------------------------------------------------
      // Draw-level score kernels
      // log U =
      //   Wu/2 +
      //   logit(T)/a.
      // Hence
      //   d log U / d log a =
      //     -logit(T)/a,
      //   d log U / d log p =
      //     (1/a) d logit(T)/d log p,
      //   d log U / d log q =
      //     (1/a) d logit(T)/d log q.
      // ----------------------------------------------------------------------

      const double common = S * Udraw * composite * inv_sigma_v2;

      const double dlogU_dloga = -inv_a * log_odds;

      const double dlogU_dlogp = inv_a * qderiv.dlogit_dlogp;

      const double dlogU_dlogq = inv_a * qderiv.dlogit_dlogq;

      statistics[0] = composite * inv_sigma_v2;

      statistics[1] = -0.5 * common;

      statistics[2] = 0.5 * r2;

      statistics[3] = -common * dlogU_dloga;

      statistics[4] = -common * dlogU_dlogp;

      statistics[5] = -common * dlogU_dlogq;

      if (!std::isfinite(log_term) || !std::isfinite(statistics[0]) ||
          !std::isfinite(statistics[1]) || !std::isfinite(statistics[2]) ||
          !std::isfinite(statistics[3]) || !std::isfinite(statistics[4]) ||
          !std::isfinite(statistics[5])) {
        if (std::isfinite(log_term) && log_term < -745.0) {
          continue;
        }

        bad_simulation = true;

        break;
      }

      accumulator.add(log_term, statistics);
    }

    if (bad_simulation || !accumulator.valid()) {
      invalidate_row(i);

      continue;
    }

    const double log_sum = accumulator.log_sum();

    // ========================================================================
    // Conditional inefficiency / efficiency
    // ========================================================================

    if (return_efficiency) {
      if (log_num_u != neg_inf && std::isfinite(log_num_u)) {
        u_cond[i] = std::exp(log_num_u - log_sum);

        if (std::isfinite(u_cond[i]) && u_cond[i] >= 0.0) {
          te_jlms[i] = std::exp(-u_cond[i]);
        } else {
          u_cond[i] = NA_REAL;

          te_jlms[i] = NA_REAL;
        }
      } else {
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
        const double log_recip = log_num_recip - log_sum;

        if (std::isfinite(log_recip)) {
          te_bc_reciprocal[i] = std::exp(log_recip);
        } else if (log_recip == std::numeric_limits<double>::infinity()) {
          te_bc_reciprocal[i] = std::numeric_limits<double>::infinity();
        }
      }

      mode_cond[i] = conditional_mode(shape_a, shape_p, shape_q, sigma_u,
                                      sigma_v, epsilon, S);

      if (std::isfinite(mode_cond[i])) {
        te_mode[i] = std::exp(-mode_cond[i]);
      }
    }

    // ========================================================================
    // Likelihood and posterior-weighted scores
    // ========================================================================

    double lli = -0.5 * Wv - 0.5 * log_two_pi - log_Nsim + log_sum;

    const double score_beta = accumulator.mean(0);

    const double score_Wu = accumulator.mean(1);

    const double score_Wv = -0.5 + accumulator.mean(2);

    const double score_log_a = accumulator.mean(3);

    const double score_log_p = accumulator.mean(4);

    const double score_log_q = accumulator.mean(5);

    if (!std::isfinite(lli) || !std::isfinite(score_beta) ||
        !std::isfinite(score_Wu) || !std::isfinite(score_Wv) ||
        !std::isfinite(score_log_a) || !std::isfinite(score_log_p) ||
        !std::isfinite(score_log_q)) {
      invalidate_row(i);

      continue;
    }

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

    gradient(i, idx_log_a) = observation_weight * score_log_a;

    gradient(i, idx_log_p) = observation_weight * score_log_p;

    gradient(i, idx_log_q) = observation_weight * score_log_q;
  }

  return make_result();
}
