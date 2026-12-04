////////////////////////////////////////////////////////////////////////////////
//
// Generalized gamma normal-noise streaming likelihood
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
// f_U(u) = p*w^(d - 1)*exp(-w^p)/[sigma_u*Gamma(d/p)].
// Parameters satisfy sigma_u > 0, d > 0 and p > 0.
// sigma_u is a scale parameter, rather than the standard deviation of U.
// Gamma denotes the gamma function.

// Moments and special cases ----------
// For raw moment M_r = E[U^r] and r > -d,
// M_r = sigma_u^r*Gamma((d + r)/p)/Gamma(d/p).
// E[U] = M_1 and Var(U) = M_2 - M_1^2.
// At p = 1 this is gamma with P = d and the same sigma_u.
// At d = p = k this is Weibull with shape k and the same sigma_u.
// At d = 1, p = 2 it is half-normal with scale sigma_u/sqrt(2).
// At d = p = 2 it is Rayleigh with scale sigma_u/sqrt(2).
// At d = 2*m, p = 2 it is Nakagami with scale sqrt(m)*sigma_u.

// Links and parameter order ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// Parameter order: beta, delta, phi, log_d, log_p.
// d = exp(log_d), p = exp(log_p).
// Shape parameters are common across observations.

// Simulation and derivatives ----------
// For a = d/p and fixed H, T = Q_Gamma(H; shape = a, scale = 1).
// Use U = sigma_u*T^(1/p) and average the normal outcome density.
// The native score uses centered differences of log(T) in log(a).
// Both d and p change a, and p also changes the power 1/p.
// The same H is retained for every perturbed quantile.

// Streaming contract ----------
// Fixed uniform/QMC streams make the finite simulated objective reproducible.
// Contributions are accumulated with log-sum-exp without an N-by-Nsim draw
// matrix.
// Observation weights multiply log likelihoods and score rows.
// Positive shape parameters are supplied on their natural-log coordinates.
// The mathematical domain is stated above and numerical shape bounds still
// apply.
// Scores follow this file's proposal or transformation at the fixed draws.

// R convention: R/sfacross-gengamma.R.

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































namespace sfar_gengamma_sl {

// --------------------------------------------------------------------------
// Derivative of log Gamma quantile with respect to log(shape).
// If
// T(a) = qgamma(H;
//   shape = a, scale = 1),
// this returns
//   d log T(a) / d log(a).
// A centered difference is taken in eta = log(a):
//   [log T(exp(eta+h)) - log T(exp(eta-h))] / (2h).
// --------------------------------------------------------------------------
inline double dlog_qgamma_dlogshape(double probability, double log_shape,
                                    double step) {
  if (!std::isfinite(probability) || probability <= 0.0 || probability >= 1.0 ||
      !std::isfinite(log_shape) || !std::isfinite(step) || step <= 0.0) {
    return NA_REAL;
  }

  const double log_shape_plus = log_shape + step;
  const double log_shape_minus = log_shape - step;

  const double shape_plus = std::exp(log_shape_plus);
  const double shape_minus = std::exp(log_shape_minus);

  if (!std::isfinite(shape_plus) || !std::isfinite(shape_minus) ||
      shape_plus <= 0.0 || shape_minus <= 0.0) {
    return NA_REAL;
  }

  const double q_plus = R::qgamma(probability, shape_plus, 1.0, true, false);

  const double q_minus = R::qgamma(probability, shape_minus, 1.0, true, false);

  if (!std::isfinite(q_plus) || !std::isfinite(q_minus) || q_plus <= 0.0 ||
      q_minus <= 0.0) {
    return NA_REAL;
  }

  const double derivative =
      (std::log(q_plus) - std::log(q_minus)) / (2.0 * step);

  return std::isfinite(derivative) ? derivative : NA_REAL;
}

// --------------------------------------------------------------------------
// Stable log(exp(a) + exp(b))
// --------------------------------------------------------------------------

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

// --------------------------------------------------------------------------
// Conditional mode of generalized-Gamma inefficiency
// Posterior log density, up to an additive constant:
//   l(u) =
//     (d - 1) log(u)
//     - (u / sigma_u)^p
//     - (epsilon + S u)^2 / (2 sigma_v^2).
// With x = u / sigma_u, an interior stationary point satisfies
//   h(x) =
//     (d - 1)
//     - p x^p
//     - A x
//     - B x^2
//     = 0,
// where
//   A = S epsilon sigma_u / sigma_v^2,
//   B = sigma_u^2 / sigma_v^2.
// For d < 1 the density diverges at u = 0, hence the mode is zero.
// For d >= 1 we numerically identify all sign-changing stationary roots
// and compare their posterior log densities.
// The boundary is also considered
// when d == 1.
// --------------------------------------------------------------------------

inline double conditional_mode(double d, double p, double sigma_u,
                               double sigma_v, double epsilon, double S) {

  if (!std::isfinite(d) || !std::isfinite(p) || !std::isfinite(sigma_u) ||
      !std::isfinite(sigma_v) || !std::isfinite(epsilon) || !std::isfinite(S) ||
      d <= 0.0 || p <= 0.0 || sigma_u <= 0.0 || sigma_v <= 0.0) {
    return NA_REAL;
  }

  // ------------------------------------------------------------------------
  // Boundary mode when d < 1
  // ------------------------------------------------------------------------

  if (d < 1.0) {
    return 0.0;
  }

  if (p >= 1.0)
    return sfar_extended_modes::gengamma_convex(d, p, sigma_u, sigma_v, epsilon,
                                                S);

  const double A = S * (epsilon / sigma_v) * (sigma_u / sigma_v);

  const double B = (sigma_u / sigma_v) * (sigma_u / sigma_v);

  if (!std::isfinite(A) || !std::isfinite(B) || B <= 0.0) {
    return NA_REAL;
  }

  const double log_double_max = std::log(std::numeric_limits<double>::max());

  // ------------------------------------------------------------------------
  // Stationary equation
  // ------------------------------------------------------------------------

  auto h = [&](double x) {
    if (x <= 0.0) {
      return d - 1.0;
    }

    const double log_x = std::log(x);

    const double log_xp = p * log_x;

    if (log_xp >= log_double_max) {
      return -std::numeric_limits<double>::infinity();
    }

    const double xp = std::exp(log_xp);

    const double value = (d - 1.0) - p * xp - A * x - B * x * x;

    return value;
  };

  // ------------------------------------------------------------------------
  // Posterior log density as a function of x = u / sigma_u
  // Constants independent of x are omitted.
  // ------------------------------------------------------------------------

  auto log_posterior = [&](double x) {
    if (x < 0.0) {
      return -std::numeric_limits<double>::infinity();
    }

    if (x == 0.0) {

      if (d == 1.0) {

        const double z = epsilon / sigma_v;

        return -0.5 * z * z;
      }

      return -std::numeric_limits<double>::infinity();
    }

    const double log_x = std::log(x);

    const double log_xp = p * log_x;

    if (log_xp >= log_double_max) {
      return -std::numeric_limits<double>::infinity();
    }

    const double xp = std::exp(log_xp);

    const double u = sigma_u * x;

    if (!std::isfinite(u)) {
      return -std::numeric_limits<double>::infinity();
    }

    const double z = (epsilon + S * u) / sigma_v;

    if (!std::isfinite(z)) {
      return -std::numeric_limits<double>::infinity();
    }

    return (d - 1.0) * log_x - xp - 0.5 * z * z;
  };

  // ------------------------------------------------------------------------
  // Construct an upper bound beyond which the quadratic Gaussian term
  // necessarily dominates.
  // We require approximately
  //   B x >= 2 |A|
  // and
  //   B x^2 >= 2 (d - 1).
  // Then h(x) must remain negative thereafter.
  // ------------------------------------------------------------------------

  double x_upper = 1.0;

  const double c = std::max(d - 1.0, 0.0);

  bool upper_found = false;

  for (int iter = 0; iter < 512; ++iter) {

    const double bx = B * x_upper;

    const double bx2 = bx * x_upper;

    const bool dominates_linear =
        !std::isfinite(bx) || bx >= 2.0 * std::fabs(A);

    const bool dominates_constant = !std::isfinite(bx2) || bx2 >= 2.0 * c;

    if (dominates_linear && dominates_constant) {
      upper_found = true;
      break;
    }

    x_upper *= 2.0;

    if (!std::isfinite(x_upper)) {
      break;
    }
  }

  if (!upper_found) {
    return NA_REAL;
  }

  // ------------------------------------------------------------------------
  // Search for stationary roots on a logarithmic grid.
  // ------------------------------------------------------------------------

  const double x_lower = 1e-14;

  const double log_lower = std::log(x_lower);

  const double log_upper = std::log(x_upper);

  const int n_grid = 800;

  std::vector<double> roots;

  auto add_root = [&](double lo, double hi) {
    double hlo = h(lo);

    double hhi = h(hi);

    if (!std::isfinite(hlo) && !std::isinf(hlo)) {
      return;
    }

    if (!std::isfinite(hhi) && !std::isinf(hhi)) {
      return;
    }

    // Bisection
    for (int iter = 0; iter < 120; ++iter) {

      const double mid = 0.5 * (lo + hi);

      const double hmid = h(mid);

      if (!std::isfinite(hmid)) {

        if (std::isinf(hmid) && hmid < 0.0) {
          hi = mid;
          hhi = hmid;
          continue;
        }

        return;
      }

      if (hmid > 0.0) {
        lo = mid;
        hlo = hmid;
      } else {
        hi = mid;
        hhi = hmid;
      }
    }

    const double root = 0.5 * (lo + hi);

    if (!std::isfinite(root) || root <= 0.0) {
      return;
    }

    // Avoid duplicate roots.
    for (double existing : roots) {

      const double scale = std::max(1.0, std::fabs(existing));

      if (std::fabs(root - existing) <= 1e-8 * scale) {
        return;
      }
    }

    roots.push_back(root);
  };

  double previous_x;
  double previous_h;

  if (d > 1.0) {

    previous_x = 0.0;

    previous_h = d - 1.0;

  } else {

    previous_x = x_lower;

    previous_h = h(previous_x);
  }

  for (int g = 1; g <= n_grid; ++g) {

    const double fraction =
        static_cast<double>(g) / static_cast<double>(n_grid);

    const double current_x =
        std::exp(log_lower + fraction * (log_upper - log_lower));

    const double current_h = h(current_x);

    if (std::isfinite(previous_h) && std::isfinite(current_h)) {

      if (previous_h > 0.0 && current_h <= 0.0) {

        add_root(previous_x, current_x);
      }
    }

    previous_x = current_x;

    previous_h = current_h;
  }

  // ------------------------------------------------------------------------
  // Compare candidates.
  // ------------------------------------------------------------------------

  double best_x = 0.0;

  double best_value = -std::numeric_limits<double>::infinity();

  if (d == 1.0) {

    best_value = log_posterior(0.0);
  }

  for (double root : roots) {

    const double value = log_posterior(root);

    if (std::isfinite(value) && value > best_value) {

      best_value = value;

      best_x = root;
    }
  }

  // Numerical fallback if a very flat stationary point was missed.
  if (!std::isfinite(best_value) && d > 1.0) {

    for (int g = 0; g <= n_grid; ++g) {

      const double fraction =
          static_cast<double>(g) / static_cast<double>(n_grid);

      const double x = std::exp(log_lower + fraction * (log_upper - log_lower));

      const double value = log_posterior(x);

      if (std::isfinite(value) && value > best_value) {

        best_value = value;

        best_x = x;
      }
    }
  }

  if (!std::isfinite(best_value)) {
    return NA_REAL;
  }

  const double mode = sigma_u * best_x;

  return std::isfinite(mode) ? mode : NA_REAL;
}

} // namespace sfar_gengamma_sl

// ============================================================================
// Streaming Generalized-Gamma-Normal simulated likelihood
// ============================================================================

// Streaming Generalized-Gamma-Normal simulated likelihood
// Computes the Generalized-Gamma-Normal simulated log-likelihood and its
// observation-level score without storing an `N x R` simulation matrix.
// Uniform / QMC draws are generated deterministically as needed and consumed
// immediately.
// For each draw,
// \deqn{
//   a = d/p,
//   \qquad
//   T = G_a^{-1}(H),
//   \qquad
//   U = \sigma_u T^{1/p}.
// }
// The Gamma-quantile shape derivative required by the scores for `log(d)` and
// `log(p)` is computed by a centered finite difference on `log(a)`.
// The same
// fixed draw `H` is used at both perturbed shape values.
Rcpp::List sfa_native::cgengammanormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    double shape_fd_step, bool return_efficiency) {

  using sfar_gengamma_sl::conditional_mode;
  using sfar_gengamma_sl::log_add_exp;

  // ==========================================================================
  // Dimensions
  // ==========================================================================

  const int N = Yvar.size();

  const int nparm = parm.size();

  const int expected_nparm = nXvar + nuZUvar + nvZVvar + 2;

  // ==========================================================================
  // Validation
  // ==========================================================================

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

  const int idx_log_d = nXvar + nuZUvar + nvZVvar;

  const int idx_log_p = idx_log_d + 1;

  const double log_d = parm[idx_log_d];

  const double log_p = parm[idx_log_p];

  const double log_a = log_d - log_p;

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

  // ==========================================================================
  // Result helper
  // ==========================================================================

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

    if (return_efficiency) {

      std::fill(u_cond.begin(), u_cond.end(), NA_REAL);

      std::fill(mode_cond.begin(), mode_cond.end(), NA_REAL);

      std::fill(te_jlms.begin(), te_jlms.end(), NA_REAL);

      std::fill(te_bc.begin(), te_bc.end(), NA_REAL);

      std::fill(te_bc_reciprocal.begin(), te_bc_reciprocal.end(), NA_REAL);

      std::fill(te_mode.begin(), te_mode.end(), NA_REAL);
    }

    return result_list();
  };

  // ==========================================================================
  // Shape checks
  // ==========================================================================

  if (!std::isfinite(log_d) || !std::isfinite(log_p) || !std::isfinite(log_a) ||
      log_d <= logShape_min || log_d >= logShape_max || log_p <= logShape_min ||
      log_p >= logShape_max || log_a <= logShape_min || log_a >= logShape_max) {
    return invalid_all();
  }

  const double d = std::exp(log_d);

  const double p = std::exp(log_p);

  const double a = std::exp(log_a);

  const double inv_p = std::exp(-log_p);

  if (!std::isfinite(d) || !std::isfinite(p) || !std::isfinite(a) ||
      !std::isfinite(inv_p) || d <= 0.0 || p <= 0.0 || a <= 0.0 ||
      inv_p <= 0.0) {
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
  // Constants
  // ==========================================================================

  const double log_Nsim = std::log(static_cast<double>(Nsim));

  const double log_two_pi = std::log(2.0 * std::acos(-1.0));

  const double log_double_max = std::log(std::numeric_limits<double>::max());

  const double log_double_min =
      std::log(std::numeric_limits<double>::denorm_min());

  const double neg_inf = -std::numeric_limits<double>::infinity();

  // ==========================================================================
  // Invalid-row helper
  // ==========================================================================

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

    // For post-estimation we still evaluate zero-weight observations.
    if (observation_weight == 0.0 && !return_efficiency) {

      ll[i] = 0.0;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = 0.0;
      }

      continue;
    }

    const bool need_likelihood_score = observation_weight != 0.0;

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

    // ========================================================================
    // Scale parameters
    // ========================================================================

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
    // Streaming posterior accumulation
    // The likelihood posterior kernel is
    //   K_r = exp[-0.5 r_ir^2]
    // because the common Gaussian normalization cancels from conditional
    // expectations.
    // ========================================================================

    sfar_sl::LogWeightedAccumulator accumulator(5);

    std::vector<double> statistics(5, 0.0);

    double log_num_u = neg_inf;

    double log_num_te = neg_inf;

    double log_num_recip = neg_inf;

    bool bad_simulation = false;

    // ========================================================================
    // Simulation loop
    // ========================================================================

    for (int r = 0; r < Nsim; ++r) {

      if (r > 0 && (r & 262143) == 0) {
        Rcpp::checkUserInterrupt();
      }

      // ----------------------------------------------------------------------
      // Uniform / QMC draw
      // ----------------------------------------------------------------------

      const double H = (*draws)(i, r);

      if (!std::isfinite(H) || H <= 0.0 || H >= 1.0) {

        bad_simulation = true;

        break;
      }

      // ----------------------------------------------------------------------
      // T ~ Gamma(a,1)
      // ----------------------------------------------------------------------

      const double Tdraw = R::qgamma(H, a, 1.0, true, false);

      if (!std::isfinite(Tdraw)) {
        bad_simulation = true;
        break;
      }

      // Tdraw == 0 is an UNDERFLOW, not a failure: the Gamma(a,1) quantile is
      // about H^(1/a), so for small a it rounds to zero over much of (0,1) --
      // at a = 2.4e-04 that is every H below 0.836.
      // The draw it stands for is
      // u ~ 0, which is a legitimate point of the prior;
      // what is not available is log(T), and hence the shape score for that
      // draw.
      // So the draw is skipped rather than fatal, and the row survives.
      // This is a safety net, not a licence: if a sizeable fraction of a stream
      // underflows then the simulated likelihood is built on the remainder and
      // is not trustworthy at all.
      // cstgengammanorm's bracket is what keeps the fit out of that region;
      // this keeps one unlucky draw from invalidating an otherwise good
      // observation.
      if (Tdraw <= 0.0) {
        continue;
      }

      const double log_T = std::log(Tdraw);

      // ----------------------------------------------------------------------
      // U = sigma_u T^(1/p)
      // ----------------------------------------------------------------------

      const double log_U = 0.5 * Wu + inv_p * log_T;

      if (!std::isfinite(log_U)) {

        bad_simulation = true;

        break;
      }

      // Huge U gives an effectively zero posterior Gaussian weight.
      if (log_U >= log_double_max) {
        continue;
      }

      const double Udraw = log_U <= log_double_min ? 0.0 : std::exp(log_U);

      if (!std::isfinite(Udraw) || Udraw < 0.0) {

        bad_simulation = true;

        break;
      }

      // ----------------------------------------------------------------------
      // Gaussian posterior kernel
      // ----------------------------------------------------------------------

      const double b = epsilon + S * Udraw;

      if (!std::isfinite(b)) {
        continue;
      }

      const double r2 = b * b * inv_sigma_v2;

      if (!std::isfinite(r2)) {
        continue;
      }

      const double log_term = -0.5 * r2;

      // ----------------------------------------------------------------------
      // Efficiency numerators
      // Denominator:
      //   sum K_r
      // Numerators:
      //   E(U|eps):       sum K_r U_r
      //   E(exp(-U)|eps): sum K_r exp(-U_r)
      //   E(exp(U)|eps):  sum K_r exp(U_r)
      // ----------------------------------------------------------------------

      if (return_efficiency) {

        log_num_u = log_add_exp(log_num_u, log_term + log_U);

        log_num_te = log_add_exp(log_num_te, log_term - Udraw);

        // ------------------------------------------------------
        // Stable evaluation of
        // log K_r + U_r
        // =
        // -1/2 ((eps + S U)/sigma_v)^2 + U.
        // Complete the square:
        // = sigma_v^2/2 - S eps
        //   - 1/2
        //     [
        //       (U - (sigma_v^2 - S eps))
        //       / sigma_v
        //     ]^2.
        // ------------------------------------------------------

        const double sigma_v2 = sigma_v * sigma_v;

        double log_recip_term;

        if (std::isfinite(sigma_v2)) {

          const double center = sigma_v2 - S * epsilon;

          const double z_recip = (Udraw - center) / sigma_v;

          if (std::isfinite(z_recip)) {

            log_recip_term =
                0.5 * sigma_v2 - S * epsilon - 0.5 * z_recip * z_recip;

          } else {

            log_recip_term = neg_inf;
          }

        } else {

          // Fallback for pathological scales.
          log_recip_term = log_term + Udraw;
        }

        log_num_recip = log_add_exp(log_num_recip, log_recip_term);
      }

      // ----------------------------------------------------------------------
      // Analytical likelihood scores
      // These are unnecessary during an efficiency-only call with zero
      // observation weight.
      // ----------------------------------------------------------------------

      if (need_likelihood_score) {

        const double dlogT_dloga =
            sfar_gengamma_sl::dlog_qgamma_dlogshape(H, log_a, shape_fd_step);

        if (!std::isfinite(dlogT_dloga)) {

          if (log_term < -745.0) {
            continue;
          }

          bad_simulation = true;

          break;
        }

        const double dlogU_dlogd = inv_p * dlogT_dloga;

        const double dlogU_dlogp = -inv_p * (log_T + dlogT_dloga);

        const double common = S * Udraw * b * inv_sigma_v2;

        statistics[0] = b * inv_sigma_v2;

        statistics[1] = -0.5 * common;

        statistics[2] = 0.5 * r2;

        statistics[3] = -common * dlogU_dlogd;

        statistics[4] = -common * dlogU_dlogp;

        if (!std::isfinite(statistics[0]) || !std::isfinite(statistics[1]) ||
            !std::isfinite(statistics[2]) || !std::isfinite(statistics[3]) ||
            !std::isfinite(statistics[4])) {

          if (log_term < -745.0) {
            continue;
          }

          bad_simulation = true;

          break;
        }

      } else {

        std::fill(statistics.begin(), statistics.end(), 0.0);
      }

      accumulator.add(log_term, statistics);
    }

    // ========================================================================
    // Check simulation
    // ========================================================================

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

        const double log_u_cond = log_num_u - log_sum;

        u_cond[i] = std::exp(log_u_cond);

        if (std::isfinite(u_cond[i]) && u_cond[i] >= 0.0) {

          te_jlms[i] = std::exp(-u_cond[i]);

        } else {

          u_cond[i] = NA_REAL;

          te_jlms[i] = NA_REAL;
        }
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

      // ----------------------------------------------------------------------
      // Conditional mode and mode-based efficiency
      // ----------------------------------------------------------------------

      mode_cond[i] = conditional_mode(d, p, sigma_u, sigma_v, epsilon, S);

      if (std::isfinite(mode_cond[i])) {

        te_mode[i] = std::exp(-mode_cond[i]);
      }
    }

    // ========================================================================
    // Zero-weight post-estimation observation
    // ========================================================================

    if (!need_likelihood_score) {

      ll[i] = 0.0;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = 0.0;
      }

      continue;
    }

    // ========================================================================
    // Likelihood
    // ========================================================================

    double lli = -0.5 * Wv - 0.5 * log_two_pi - log_Nsim + log_sum;

    // ========================================================================
    // Posterior-weighted scores
    // ========================================================================

    const double score_beta = accumulator.mean(0);

    const double score_Wu = accumulator.mean(1);

    const double score_Wv = -0.5 + accumulator.mean(2);

    const double score_log_d = accumulator.mean(3);

    const double score_log_p = accumulator.mean(4);

    if (!std::isfinite(lli) || !std::isfinite(score_beta) ||
        !std::isfinite(score_Wu) || !std::isfinite(score_Wv) ||
        !std::isfinite(score_log_d) || !std::isfinite(score_log_p)) {

      invalidate_row(i);

      continue;
    }

    // ========================================================================
    // Apply observation weight
    // ========================================================================

    lli *= observation_weight;

    ll[i] = lli;

    // ========================================================================
    // Map scores to parameters
    // ========================================================================

    for (int j = 0; j < nXvar; ++j) {

      gradient(i, idx_beta + j) = observation_weight * Xvar(i, j) * score_beta;
    }

    for (int j = 0; j < nuZUvar; ++j) {

      gradient(i, idx_delta + j) = observation_weight * uHvar(i, j) * score_Wu;
    }

    for (int j = 0; j < nvZVvar; ++j) {

      gradient(i, idx_phi + j) = observation_weight * vHvar(i, j) * score_Wv;
    }

    gradient(i, idx_log_d) = observation_weight * score_log_d;

    gradient(i, idx_log_p) = observation_weight * score_log_p;
  }

  return result_list();
}
