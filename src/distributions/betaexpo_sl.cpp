////////////////////////////////////////////////////////////////////////////////
//
// Beta-exponential normal-noise streaming likelihood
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
// f_U(u) = exp(-b*w)*(1 - exp(-w))^(a - 1)/[sigma_u*B(a, b)].
// Here B is the beta function and sigma_u, a and b are positive.
// sigma_u is a scale parameter, rather than the standard deviation of U.

// Moments and special cases ----------
// E[U] = sigma_u*[digamma(a + b) - digamma(b)].
// Var(U) = sigma_u^2*[trigamma(b) - trigamma(a + b)].
// All nonnegative-order raw moments exist.
// At a = b = 1 this is exponential with the same sigma_u.
// More generally, a = 1 gives exponential mean sigma_u/b.
// The rate shape b and sigma_u are then not separately identified.
// At a = 2, b = 1 this is the implemented generalized exponential.
// Weighted exponential with shape alpha and scale s is obtained with
// a = 2, b = 1/alpha and sigma_u = s/alpha.

// Links and parameter order ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// Parameter order: beta, delta, phi, log_a, log_b.
// a = exp(log_a), b = exp(log_b).
// Shape parameters are common across observations.

// Simulation and derivatives ----------
// For fixed H, T = Q_Beta(H; shape1 = b, shape2 = a).
// Use U = -sigma_u*log(T) and average the normal outcome density.
// Native shape scores use centered differences of log(T) in log(a) and log(b).
// The same H is retained for every perturbed quantile.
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

// R convention: R/sfacross-beta-exponential.R.

#include "../include/sfa_native.h"
#include <Rcpp.h>

#include "../include/sfacross_extended_modes.h"
#include "../numerics/qmc_internal.h"
#include "../numerics/sl_stream_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>



























namespace sfar_betaexpo_sl {

// --------------------------------------------------------------------------
// Stable log(exp(x) + exp(y)).
// --------------------------------------------------------------------------
inline double log_add_exp(double x, double y) {
  const double neg_inf = -std::numeric_limits<double>::infinity();

  if (x == neg_inf)
    return y;
  if (y == neg_inf)
    return x;

  if ((std::isinf(x) && x > 0.0) || (std::isinf(y) && y > 0.0))
    return std::numeric_limits<double>::infinity();

  const double m = std::max(x, y);
  return m + std::log1p(std::exp(-std::fabs(x - y)));
}

// --------------------------------------------------------------------------
// Derivatives of log Beta quantile with respect to log(a) and log(b).
// IMPORTANT parameter order of the Beta draw:
//   T ~ Beta(shape1 = b, shape2 = a).
// --------------------------------------------------------------------------
struct BetaQuantileDerivatives {
  double dlogt_dloga;
  double dlogt_dlogb;
};

inline BetaQuantileDerivatives dlog_qbeta_dlogshapes(double probability,
                                                     double log_a, double log_b,
                                                     double step) {
  BetaQuantileDerivatives out{NA_REAL, NA_REAL};

  if (!std::isfinite(probability) || probability <= 0.0 || probability >= 1.0 ||
      !std::isfinite(log_a) || !std::isfinite(log_b) || !std::isfinite(step) ||
      step <= 0.0) {
    return out;
  }

  const double a = std::exp(log_a);
  const double b = std::exp(log_b);
  const double a_plus = std::exp(log_a + step);
  const double a_minus = std::exp(log_a - step);
  const double b_plus = std::exp(log_b + step);
  const double b_minus = std::exp(log_b - step);

  if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(a_plus) ||
      !std::isfinite(a_minus) || !std::isfinite(b_plus) ||
      !std::isfinite(b_minus) || a <= 0.0 || b <= 0.0 || a_plus <= 0.0 ||
      a_minus <= 0.0 || b_plus <= 0.0 || b_minus <= 0.0) {
    return out;
  }

  // T ~ Beta(b, a): shape1 = b, shape2 = a.
  const double t_a_plus = R::qbeta(probability, b, a_plus, true, false);
  const double t_a_minus = R::qbeta(probability, b, a_minus, true, false);
  const double t_b_plus = R::qbeta(probability, b_plus, a, true, false);
  const double t_b_minus = R::qbeta(probability, b_minus, a, true, false);

  if (!std::isfinite(t_a_plus) || !std::isfinite(t_a_minus) ||
      !std::isfinite(t_b_plus) || !std::isfinite(t_b_minus) ||
      t_a_plus <= 0.0 || t_a_minus <= 0.0 || t_b_plus <= 0.0 ||
      t_b_minus <= 0.0) {
    return out;
  }

  out.dlogt_dloga = (std::log(t_a_plus) - std::log(t_a_minus)) / (2.0 * step);

  out.dlogt_dlogb = (std::log(t_b_plus) - std::log(t_b_minus)) / (2.0 * step);

  if (!std::isfinite(out.dlogt_dloga))
    out.dlogt_dloga = NA_REAL;
  if (!std::isfinite(out.dlogt_dlogb))
    out.dlogt_dlogb = NA_REAL;

  return out;
}

// --------------------------------------------------------------------------
// Conditional posterior mode.
// Write x = u / sigma_u.
// Up to an additive constant, the posterior log
// density is
//   l(x) = -b x + (a-1) log(1-exp(-x))
//          - 1/2 [(epsilon + S sigma_u x)/sigma_v]^2.
// For a > 1, the log posterior is strictly concave and its unique positive
// stationary point solves
//   (a-1) / expm1(x) - b - A - B x = 0,
//   A = S epsilon sigma_u / sigma_v^2,
//   B = sigma_u^2 / sigma_v^2.
// For 0 < a < 1, the density diverges at zero, so the mode is zero.
// For
// a = 1 the posterior kernel is exponential-normal and the constrained mode
// is available in closed form.
// --------------------------------------------------------------------------
inline double conditional_mode(double a, double b, double sigma_u,
                               double sigma_v, double epsilon, double S) {
  return sfar_extended_modes::betaexpo(a, b, sigma_u, sigma_v, epsilon, S);
}

} // namespace sfar_betaexpo_sl

// ============================================================================
// Streaming Beta-Exponential-Normal simulated likelihood, score, and
// conditional efficiency measures.
// ============================================================================

// Streaming Beta-Exponential-Normal SL engine
// Computes the Beta-Exponential-Normal simulated log-likelihood and its
// observation-level score without storing an `N x R` simulation matrix.
// The transformation is
// \deqn{
//   T = Q_{Beta(b,a)}(H),
//   \qquad
//   U = -\sigma_u \log T.
// }
// If `return_efficiency = TRUE`, the same simulation pass also computes
// E(U\mid\epsilon),
// E[\exp(-U)\mid\epsilon],
// E[\exp(U)\mid\epsilon],
// together with the conditional posterior mode.
// Thus post-estimation uses exactly the same deterministic simulation stream as
// the likelihood.
Rcpp::List sfa_native::cbetaexponormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    double shape_fd_step, bool return_efficiency) {

  using sfar_betaexpo_sl::conditional_mode;
  using sfar_betaexpo_sl::log_add_exp;

  // ==========================================================================
  // Dimensions and validation
  // ==========================================================================

  const int N = Yvar.size();
  const int nparm = parm.size();
  const int expected_nparm = nXvar + nuZUvar + nvZVvar + 2;

  if (N < 1)
    Rcpp::stop("'Yvar' must contain at least one observation.");

  if (nparm != expected_nparm)
    Rcpp::stop("The length of 'parm' does not match the model dimensions.");

  if (Xvar.nrow() != N || Xvar.ncol() != nXvar)
    Rcpp::stop("'Xvar' has incompatible dimensions.");

  if (uHvar.nrow() != N || uHvar.ncol() != nuZUvar)
    Rcpp::stop("'uHvar' has incompatible dimensions.");

  if (vHvar.nrow() != N || vHvar.ncol() != nvZVvar)
    Rcpp::stop("'vHvar' has incompatible dimensions.");

  if (wHvar.size() != N)
    Rcpp::stop("'wHvar' must have one value per observation.");

  if (Nsim < 1)
    Rcpp::stop("'Nsim' must be a positive integer.");

  if (!std::isfinite(S) || !(S == 1.0 || S == -1.0))
    Rcpp::stop("'S' must equal 1 or -1.");

  if (!std::isfinite(logShape_min) || !std::isfinite(logShape_max) ||
      logShape_min >= logShape_max)
    Rcpp::stop("Invalid log-shape numerical safety bounds.");

  if (!std::isfinite(shape_fd_step) || shape_fd_step <= 0.0)
    Rcpp::stop("'shape_fd_step' must be positive and finite.");

  for (int i = 0; i < N; ++i) {
    if (!std::isfinite(wHvar[i]) || wHvar[i] < 0.0)
      Rcpp::stop("'wHvar' must contain finite nonnegative weights.");
  }

  // ==========================================================================
  // Parameter indices and shapes
  // ==========================================================================

  const int idx_beta = 0;
  const int idx_delta = nXvar;
  const int idx_phi = nXvar + nuZUvar;
  const int idx_log_a = nXvar + nuZUvar + nvZVvar;
  const int idx_log_b = idx_log_a + 1;

  const double log_a = parm[idx_log_a];
  const double log_b = parm[idx_log_b];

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

  if (!std::isfinite(log_a) || !std::isfinite(log_b) || log_a <= logShape_min ||
      log_a >= logShape_max || log_b <= logShape_min || log_b >= logShape_max) {
    return invalid_all();
  }

  const double shape_a = std::exp(log_a);
  const double shape_b = std::exp(log_b);

  if (!std::isfinite(shape_a) || !std::isfinite(shape_b) || shape_a <= 0.0 ||
      shape_b <= 0.0) {
    return invalid_all();
  }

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
  // Constants and row invalidation
  // ==========================================================================

  const double log_Nsim = std::log(static_cast<double>(Nsim));
  const double log_two_pi = std::log(2.0 * std::acos(-1.0));
  const double neg_inf = -std::numeric_limits<double>::infinity();

  auto invalidate_row = [&](int i) {
    ll[i] = -1e100;
    for (int j = 0; j < nparm; ++j)
      gradient(i, j) = NA_REAL;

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
    if (i > 0 && i % 25 == 0)
      Rcpp::checkUserInterrupt();

    const double observation_weight = wHvar[i];

    // Estimation can skip zero-weight observations.
    // For post-estimation the R wrapper supplies unit weights, so every
    // observation is evaluated.
    if (observation_weight == 0.0 && !return_efficiency) {
      ll[i] = 0.0;
      for (int j = 0; j < nparm; ++j)
        gradient(i, j) = 0.0;
      continue;
    }

    // ========================================================================
    // Linear predictors
    // ========================================================================

    double frontier_mean = 0.0;
    for (int j = 0; j < nXvar; ++j)
      frontier_mean += Xvar(i, j) * parm[idx_beta + j];

    double Wu = 0.0;
    for (int j = 0; j < nuZUvar; ++j)
      Wu += uHvar(i, j) * parm[idx_delta + j];

    double Wv = 0.0;
    for (int j = 0; j < nvZVvar; ++j)
      Wv += vHvar(i, j) * parm[idx_phi + j];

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
    //   4 = log(b) score
    // ========================================================================

    sfar_sl::LogWeightedAccumulator accumulator(5);
    std::vector<double> statistics(5, 0.0);

    double log_num_u = neg_inf;
    double log_num_te = neg_inf;
    double log_num_recip = neg_inf;

    bool bad_simulation = false;

    for (int r = 0; r < Nsim; ++r) {
      if (r > 0 && (r & 262143) == 0)
        Rcpp::checkUserInterrupt();

      const double H = (*draws)(i, r);

      if (!std::isfinite(H) || H <= 0.0 || H >= 1.0) {
        bad_simulation = true;
        break;
      }

      // ----------------------------------------------------------------------
      // T ~ Beta(b,a)
      // ----------------------------------------------------------------------

      const double Tdraw = R::qbeta(H, shape_b, shape_a, true, false);

      if (!std::isfinite(Tdraw) || Tdraw < 0.0 || Tdraw > 1.0) {
        bad_simulation = true;
        break;
      }

      // T == 0 implies U == +Inf and therefore zero Gaussian posterior weight.
      if (Tdraw == 0.0)
        continue;

      const double log_T = std::log(Tdraw);
      const double minus_log_T = -log_T;

      // T == 1 implies U == 0.
      // This is numerically possible at an endpoint.
      const double Udraw = sigma_u * minus_log_T;

      if (!std::isfinite(Udraw) || Udraw < 0.0) {
        if (std::isinf(Udraw) && Udraw > 0.0)
          continue;
        bad_simulation = true;
        break;
      }

      const double composite = epsilon + S * Udraw;
      if (!std::isfinite(composite))
        continue;

      const double r2 = composite * composite * inv_sigma_v2;
      if (!std::isfinite(r2))
        continue;

      const double log_term = -0.5 * r2;

      // ----------------------------------------------------------------------
      // Conditional efficiency numerators use the same posterior kernel.
      // ----------------------------------------------------------------------

      if (return_efficiency) {
        if (Udraw > 0.0) {
          const double log_U = std::log(Udraw);
          log_num_u = log_add_exp(log_num_u, log_term + log_U);
        }

        log_num_te = log_add_exp(log_num_te, log_term - Udraw);

        // Stable log K + U by completing the square:
        //   -1/2 [(eps + S U)/sv]^2 + U
        // = sv^2/2 - S eps
        //   -1/2 [(U - (sv^2 - S eps))/sv]^2.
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
      // Pathwise shape derivatives of log(T).
      // ----------------------------------------------------------------------

      const sfar_betaexpo_sl::BetaQuantileDerivatives qderiv =
          sfar_betaexpo_sl::dlog_qbeta_dlogshapes(H, log_a, log_b,
                                                  shape_fd_step);

      if (!std::isfinite(qderiv.dlogt_dloga) ||
          !std::isfinite(qderiv.dlogt_dlogb)) {
        if (log_term < -745.0)
          continue;
        bad_simulation = true;
        break;
      }

      // ----------------------------------------------------------------------
      // Draw-level score kernels.
      // U = -sigma_u log(T), hence
      //   dU/dlog(a) = -sigma_u dlog(T)/dlog(a),
      //   dU/dlog(b) = -sigma_u dlog(T)/dlog(b).
      // Since d log phi / dU = -S composite / sigma_v^2,
      //   score_shape =
      //     S sigma_u composite / sigma_v^2 * dlog(T)/dlog(shape).
      // ----------------------------------------------------------------------

      const double common = S * Udraw * composite * inv_sigma_v2;
      const double shape_common = S * sigma_u * composite * inv_sigma_v2;

      statistics[0] = composite * inv_sigma_v2;
      statistics[1] = -0.5 * common;
      statistics[2] = 0.5 * r2;
      statistics[3] = shape_common * qderiv.dlogt_dloga;
      statistics[4] = shape_common * qderiv.dlogt_dlogb;

      if (!std::isfinite(log_term) || !std::isfinite(statistics[0]) ||
          !std::isfinite(statistics[1]) || !std::isfinite(statistics[2]) ||
          !std::isfinite(statistics[3]) || !std::isfinite(statistics[4])) {
        if (std::isfinite(log_term) && log_term < -745.0)
          continue;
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
    // Conditional inefficiency and efficiency measures
    // ========================================================================

    if (return_efficiency) {
      if (log_num_u != neg_inf && std::isfinite(log_num_u)) {
        const double log_u_cond = log_num_u - log_sum;
        u_cond[i] = std::exp(log_u_cond);

        if (std::isfinite(u_cond[i]) && u_cond[i] >= 0.0) {
          te_jlms[i] = std::exp(-u_cond[i]);
        } else {
          u_cond[i] = NA_REAL;
          te_jlms[i] = NA_REAL;
        }
      } else {
        // All posterior mass numerically at U = 0.
        u_cond[i] = 0.0;
        te_jlms[i] = 1.0;
      }

      if (log_num_te != neg_inf && std::isfinite(log_num_te)) {
        te_bc[i] = std::exp(log_num_te - log_sum);
        if (!std::isfinite(te_bc[i]))
          te_bc[i] = NA_REAL;
      }

      if (log_num_recip != neg_inf) {
        const double log_recip = log_num_recip - log_sum;

        if (std::isfinite(log_recip)) {
          te_bc_reciprocal[i] = std::exp(log_recip);
        } else if (log_recip == std::numeric_limits<double>::infinity()) {
          te_bc_reciprocal[i] = std::numeric_limits<double>::infinity();
        }
      }

      mode_cond[i] =
          conditional_mode(shape_a, shape_b, sigma_u, sigma_v, epsilon, S);

      if (std::isfinite(mode_cond[i]))
        te_mode[i] = std::exp(-mode_cond[i]);
    }

    // ========================================================================
    // Likelihood and posterior-weighted scores
    // ========================================================================

    double lli = -0.5 * Wv - 0.5 * log_two_pi - log_Nsim + log_sum;

    const double score_beta = accumulator.mean(0);
    const double score_Wu = accumulator.mean(1);
    const double score_Wv = -0.5 + accumulator.mean(2);
    const double score_log_a = accumulator.mean(3);
    const double score_log_b = accumulator.mean(4);

    if (!std::isfinite(lli) || !std::isfinite(score_beta) ||
        !std::isfinite(score_Wu) || !std::isfinite(score_Wv) ||
        !std::isfinite(score_log_a) || !std::isfinite(score_log_b)) {
      invalidate_row(i);
      continue;
    }

    lli *= observation_weight;
    ll[i] = lli;

    for (int j = 0; j < nXvar; ++j)
      gradient(i, idx_beta + j) = observation_weight * Xvar(i, j) * score_beta;

    for (int j = 0; j < nuZUvar; ++j)
      gradient(i, idx_delta + j) = observation_weight * uHvar(i, j) * score_Wu;

    for (int j = 0; j < nvZVvar; ++j)
      gradient(i, idx_phi + j) = observation_weight * vHvar(i, j) * score_Wv;

    gradient(i, idx_log_a) = observation_weight * score_log_a;
    gradient(i, idx_log_b) = observation_weight * score_log_b;
  }

  return make_result();
}
