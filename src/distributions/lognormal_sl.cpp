////////////////////////////////////////////////////////////////////////////////
//
// Lognormal normal-noise streaming likelihood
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
// phi0 denotes the standard normal density.
// f_U(u) = phi0((log(u) - mu)/sigma_u)/(u*sigma_u).
// log(U) ~ N(mu, sigma_u^2), with mu real and sigma_u > 0.
// mu is the log-location and sigma_u is the standard deviation of log(U).
// sigma_u^2 is Var(log(U)), rather than Var(U).
// The median of U is exp(mu).

// Moments and special cases ----------
// E[U] = exp(mu + sigma_u^2/2).
// Var(U) = exp(2*mu + sigma_u^2)*[exp(sigma_u^2) - 1].
// E[U^r] = exp(r*mu + r^2*sigma_u^2/2), for every real r.

// Links and parameter order ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// mu_i = muHvar.row(i)*omega.
// Parameter order: beta, omega, delta, phi.

// Simulation and derivatives ----------
// For Z standard normal, use U = exp(mu + sigma_u*Z).
// The uniform-to-normal transform is parameter free.
// Location and log-spread scores differentiate the lognormal node image.

// Streaming contract ----------
// Fixed uniform/QMC streams make the finite simulated objective reproducible.
// Contributions are accumulated with log-sum-exp without an N-by-Nsim draw
// matrix.
// Observation weights multiply log likelihoods and score rows.
// Positive shape parameters are supplied on their natural-log coordinates.
// The mathematical domain is stated above and numerical shape bounds still
// apply.
// Scores follow this file's proposal or transformation at the fixed draws.

// R convention: R/sfacross-lognormal.R.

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





namespace sfar_lognormal_sl {

// -----------------------------------------------------------------------------
// Stable log(exp(a) + exp(b))
// -----------------------------------------------------------------------------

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

// -----------------------------------------------------------------------------
// Conditional log-density of U evaluated at t = log(U)
// This is
//   log f_{U|eps}(exp(t) | eps)
// up to an additive constant.
// Important:
// this is NOT the density of T = log(U).
// -----------------------------------------------------------------------------

inline double conditional_log_density_t(double t, double mu, double sigma_u2,
                                        double sigma_v2, double epsilon,
                                        double S) {

  if (!std::isfinite(t) || !std::isfinite(mu) || !std::isfinite(sigma_u2) ||
      !std::isfinite(sigma_v2) || !std::isfinite(epsilon) || sigma_u2 <= 0.0 ||
      sigma_v2 <= 0.0) {

    return -std::numeric_limits<double>::infinity();
  }

  // Beyond this point exp(2t) is already close to the double-precision overflow
  // region and the conditional density is effectively zero.

  if (t > 350.0) {

    return -std::numeric_limits<double>::infinity();
  }

  const double u = std::exp(t);

  const double z_u = (t - mu) / std::sqrt(sigma_u2);

  const double z_v = (epsilon + S * u) / std::sqrt(sigma_v2);

  if (!std::isfinite(z_u) || !std::isfinite(z_v)) {

    return -std::numeric_limits<double>::infinity();
  }

  return -t - 0.5 * z_u * z_u - 0.5 * z_v * z_v;
}

// -----------------------------------------------------------------------------
// Score of conditional log-density with respect to t = log(U)
// g(t) =
//   -1
//   - (t - mu) / sigma_u^2
//   - [S epsilon exp(t) + exp(2t)] / sigma_v^2.
// -----------------------------------------------------------------------------

inline double conditional_score_t(double t, double mu, double sigma_u2,
                                  double sigma_v2, double epsilon, double S) {

  if (!std::isfinite(t) || !std::isfinite(mu) || !std::isfinite(sigma_u2) ||
      !std::isfinite(sigma_v2) || !std::isfinite(epsilon) || sigma_u2 <= 0.0 ||
      sigma_v2 <= 0.0) {

    return NA_REAL;
  }

  // For sufficiently large t the -exp(2t) term dominates.

  if (t > 350.0) {

    return -std::numeric_limits<double>::max();
  }

  const double u = std::exp(t);

  const double value =
      -1.0 - (t - mu) / sigma_u2 - (S * epsilon * u + u * u) / sigma_v2;

  if (std::isnan(value)) {

    return NA_REAL;
  }

  if (std::isinf(value)) {

    return value > 0.0 ? std::numeric_limits<double>::max()
                       : -std::numeric_limits<double>::max();
  }

  return value;
}

// -----------------------------------------------------------------------------
// Conditional mode
// The Lognormal-Normal posterior need not be globally log-concave.
// We therefore:
// 1.
//   work with t = log(U);
// 2.
//   construct a wide interval;
// 3.
//   scan for every sign change of the score;
// 4.
//   bisect each stationary root;
// 5.
//   evaluate the conditional log-density at all roots;
// 6.
//   retain the global maximum.
// Returns the mode on the U scale.
// -----------------------------------------------------------------------------

inline double conditional_mode(double mu, double sigma_u, double sigma_v,
                               double epsilon, double S) {
  return sfar_modes::lognormal(mu, sigma_u, sigma_v, epsilon, S);
}

// -----------------------------------------------------------------------------
// Stable log kernel for E[exp(U) | epsilon]
// We need
//   -0.5 * (epsilon + S U)^2 / sigma_v^2 + U.
// Complete the square:
//   =
//   - [U - (sigma_v^2 - S epsilon)]^2 / (2 sigma_v^2)
//   + sigma_v^2 / 2
//   - S epsilon.
// This avoids adding an extremely large positive U to an extremely large
// negative quadratic kernel.
// -----------------------------------------------------------------------------

inline double reciprocal_log_kernel(double U, double epsilon, double S,
                                    double sigma_v2) {

  if (!std::isfinite(U) || !std::isfinite(epsilon) || !std::isfinite(S) ||
      !std::isfinite(sigma_v2) || sigma_v2 <= 0.0) {

    return -std::numeric_limits<double>::infinity();
  }

  const double center = sigma_v2 - S * epsilon;

  if (!std::isfinite(center)) {

    return -std::numeric_limits<double>::infinity();
  }

  const double difference = U - center;

  // If difference^2 would overflow, the Gaussian term is effectively zero.

  const double sqrt_max = std::sqrt(std::numeric_limits<double>::max());

  if (std::fabs(difference) > sqrt_max) {

    return -std::numeric_limits<double>::infinity();
  }

  const double out =
      -0.5 * difference * difference / sigma_v2 + 0.5 * sigma_v2 - S * epsilon;

  return out;
}

} // namespace sfar_lognormal_sl

// ============================================================================
// Streaming Lognormal-Normal simulated likelihood
// ============================================================================

// Streaming Lognormal-Normal simulated likelihood
// Computes observation-level simulated log-likelihood contributions and
// analytical scores without storing an N x R matrix of simulation draws.
// Optionally, the same simulated posterior weights are reused to calculate
// conditional inefficiency and efficiency measures.
// The inverse-CDF representation is
// \deqn{
//   U = \exp\{\mu + \sigma_u \Phi^{-1}(H)\},
//   \qquad H \in (0,1).
// }
// Parameter ordering is
//   (\beta, \omega, \delta, \phi),
// with
// \deqn{
//   \mu_i = Z_{\mu,i}\omega,
// }
// \deqn{
//   \sigma_{u,i}^2 = \exp(Z_{u,i}\delta),
// }
// and
// \deqn{
//   \sigma_{v,i}^2 = \exp(Z_{v,i}\phi).
// }
Rcpp::List sfa_native::clognormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix muHvar, Rcpp::NumericMatrix uHvar,
    Rcpp::NumericMatrix vHvar, Rcpp::NumericVector Yvar, double S,
    Rcpp::NumericVector wHvar, int nXvar, int nmuZUvar, int nuZUvar,
    int nvZVvar, int Nsim, std::string simType, int seed, int prime, int burn,
    int leap, bool return_efficiency) {

  // ==========================================================================
  // Dimensions
  // ==========================================================================

  const int N = Yvar.size();

  const int nparm = parm.size();

  const int expected_nparm = nXvar + nmuZUvar + nuZUvar + nvZVvar;

  if (N < 1) {

    Rcpp::stop("'Yvar' must contain at least one observation.");
  }

  if (nparm != expected_nparm) {

    Rcpp::stop("The length of 'parm' does not match the model dimensions.");
  }

  if (Xvar.nrow() != N || Xvar.ncol() != nXvar) {

    Rcpp::stop("'Xvar' has incompatible dimensions.");
  }

  if (muHvar.nrow() != N || muHvar.ncol() != nmuZUvar) {

    Rcpp::stop("'muHvar' has incompatible dimensions.");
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

  for (int i = 0; i < N; ++i) {

    if (!std::isfinite(wHvar[i]) || wHvar[i] < 0.0) {

      Rcpp::stop("'wHvar' must contain finite nonnegative weights.");
    }
  }

  // ==========================================================================
  // Parameter offsets
  // ==========================================================================

  const int idx_beta = 0;

  const int idx_omega = nXvar;

  const int idx_delta = nXvar + nmuZUvar;

  const int idx_phi = nXvar + nmuZUvar + nuZUvar;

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

  // ==========================================================================
  // Fixed deterministic draw stream
  // ==========================================================================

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

    // ------------------------------------------------------------------------
    // With post-estimation quantities requested we must still evaluate
    // zero-weight observations.
    // ------------------------------------------------------------------------

    if (observation_weight == 0.0 && !return_efficiency) {

      ll[i] = 0.0;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = 0.0;
      }

      continue;
    }

    // =========================================================================
    // Linear predictors
    // =========================================================================

    double frontier_mean = 0.0;

    for (int j = 0; j < nXvar; ++j) {

      frontier_mean += Xvar(i, j) * parm[idx_beta + j];
    }

    double mu = 0.0;

    for (int j = 0; j < nmuZUvar; ++j) {

      mu += muHvar(i, j) * parm[idx_omega + j];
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

    // =========================================================================
    // Scale parameters
    // =========================================================================

    const double sigma_u = std::exp(0.5 * Wu);

    const double sigma_v = std::exp(0.5 * Wv);

    const double inv_sigma_v2 = std::exp(-Wv);

    const double sigma_v2 = std::exp(Wv);

    if (!std::isfinite(mu) || !std::isfinite(Wu) || !std::isfinite(Wv) ||
        !std::isfinite(epsilon) || !std::isfinite(sigma_u) ||
        !std::isfinite(sigma_v) || !std::isfinite(inv_sigma_v2) ||
        !std::isfinite(sigma_v2) || sigma_u <= 0.0 || sigma_v <= 0.0 ||
        sigma_v2 <= 0.0) {

      invalidate_row(i);

      continue;
    }

    // =========================================================================
    // Online simulated likelihood
    // statistics:
    // 0 = frontier-index score
    // 1 = mu-index score
    // 2 = Wu score
    // 3 = Wv kernel score
    // =========================================================================

    sfar_sl::LogWeightedAccumulator accumulator(4);

    std::vector<double> statistics(4, 0.0);

    // -------------------------------------------------------------------------
    // Optional efficiency numerators
    // -------------------------------------------------------------------------

    double log_num_u = neg_inf;

    double log_num_te = neg_inf;

    double log_num_recip = neg_inf;

    bool bad_simulation = false;

    // =========================================================================
    // Simulation loop
    // =========================================================================

    for (int r = 0; r < Nsim; ++r) {

      if (r > 0 && (r & 262143) == 0) {

        Rcpp::checkUserInterrupt();
      }

      // ----------------------------------------------------------------------
      // Fixed uniform / QMC draw
      // ----------------------------------------------------------------------

      const double H = (*draws)(i, r);

      if (!std::isfinite(H) || H <= 0.0 || H >= 1.0) {

        bad_simulation = true;

        break;
      }

      // ----------------------------------------------------------------------
      // q = Phi^{-1}(H)
      // ----------------------------------------------------------------------

      const double q = R::qnorm(H, 0.0, 1.0, true, false);

      if (!std::isfinite(q)) {

        bad_simulation = true;

        break;
      }

      // ----------------------------------------------------------------------
      // log U =
      // mu + sigma_u q
      // ----------------------------------------------------------------------

      const double normal_shift = sigma_u * q;

      if (!std::isfinite(normal_shift)) {

        bad_simulation = true;

        break;
      }

      const double log_U = mu + normal_shift;

      // ----------------------------------------------------------------------
      // An overflowing U has a Gaussian likelihood contribution of zero.
      // ----------------------------------------------------------------------

      if (!std::isfinite(log_U) || log_U >= log_double_max) {

        continue;
      }

      // ----------------------------------------------------------------------
      // Very small lognormal draws can safely be represented by zero.
      // ----------------------------------------------------------------------

      const double Udraw = (log_U <= log_double_min) ? 0.0 : std::exp(log_U);

      if (!std::isfinite(Udraw) || Udraw < 0.0) {

        bad_simulation = true;

        break;
      }

      // ----------------------------------------------------------------------
      // Gaussian convolution kernel
      // ----------------------------------------------------------------------

      const double b = epsilon + S * Udraw;

      if (!std::isfinite(b)) {

        continue;
      }

      const double r2 = b * b * inv_sigma_v2;

      // Overflow in r2 means an effectively zero Gaussian contribution.

      if (!std::isfinite(r2)) {

        continue;
      }

      const double log_term = -0.5 * r2;

      // ----------------------------------------------------------------------
      // Analytical draw-level score kernels
      // ----------------------------------------------------------------------

      // Frontier index:
      // d log kernel / d xb

      statistics[0] = b * inv_sigma_v2;

      // mu:
      // dU/dmu = U

      statistics[1] = -S * Udraw * b * inv_sigma_v2;

      // Wu:
      // sigma_u = exp(Wu/2)
      // d log(U) / d Wu =
      // 0.5 sigma_u q

      statistics[2] = -0.5 * S * Udraw * b * inv_sigma_v2 * normal_shift;

      // Wv kernel component.
      // The -1/2 contribution from 1/sigma_v is added later.

      statistics[3] = 0.5 * r2;

      if (!std::isfinite(log_term) || !std::isfinite(statistics[0]) ||
          !std::isfinite(statistics[1]) || !std::isfinite(statistics[2]) ||
          !std::isfinite(statistics[3])) {

        if (std::isfinite(log_term) && log_term < -745.0) {

          continue;
        }

        bad_simulation = true;

        break;
      }

      // ----------------------------------------------------------------------
      // Stable likelihood and posterior-score accumulation
      // ----------------------------------------------------------------------

      accumulator.add(log_term, statistics);

      // ----------------------------------------------------------------------
      // Conditional inefficiency / efficiency numerators
      // ----------------------------------------------------------------------

      if (return_efficiency) {

        // E(U | epsilon):
        // kernel * U

        log_num_u = sfar_lognormal_sl::log_add_exp(log_num_u, log_term + log_U);

        // E(exp(-U) | epsilon):
        // kernel * exp(-U)

        log_num_te =
            sfar_lognormal_sl::log_add_exp(log_num_te, log_term - Udraw);

        // E(exp(U) | epsilon)
        // Evaluate the complete exponent in a numerically safer form.

        const double reciprocal_term = sfar_lognormal_sl::reciprocal_log_kernel(
            Udraw, epsilon, S, sigma_v2);

        if (std::isfinite(reciprocal_term)) {

          log_num_recip =
              sfar_lognormal_sl::log_add_exp(log_num_recip, reciprocal_term);
        }
      }
    }

    // =========================================================================
    // Validate simulation
    // =========================================================================

    if (bad_simulation || !accumulator.valid()) {

      invalidate_row(i);

      continue;
    }

    // =========================================================================
    // Simulated likelihood
    // =========================================================================

    const double log_sum = accumulator.log_sum();

    double lli = -0.5 * Wv - 0.5 * log_two_pi + log_sum - log_Nsim;

    // =========================================================================
    // Complete scalar scores
    // =========================================================================

    const double score_beta = accumulator.mean(0);

    const double score_mu = accumulator.mean(1);

    const double score_Wu = accumulator.mean(2);

    const double score_Wv = -0.5 + accumulator.mean(3);

    if (!std::isfinite(lli) || !std::isfinite(score_beta) ||
        !std::isfinite(score_mu) || !std::isfinite(score_Wu) ||
        !std::isfinite(score_Wv)) {

      invalidate_row(i);

      continue;
    }

    // =========================================================================
    // Conditional efficiency quantities
    // =========================================================================

    if (return_efficiency) {

      // A degenerate numerator means all posterior mass sits numerically at
      // U = 0.
      // That is a valid limit, not a failure, so the likelihood and
      // score computed above are kept.

      if (log_num_u != neg_inf && std::isfinite(log_num_u)) {

        const double ui = std::exp(log_num_u - log_sum);

        if (std::isfinite(ui) && ui >= 0.0) {

          u_cond[i] = ui;

          te_jlms[i] = std::exp(-ui);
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

        const double log_te_recip = log_num_recip - log_sum;

        if (std::isfinite(log_te_recip)) {

          te_bc_reciprocal[i] = std::exp(log_te_recip);

        } else if (log_te_recip == std::numeric_limits<double>::infinity()) {

          te_bc_reciprocal[i] = std::numeric_limits<double>::infinity();
        }
      }

      const double mi =
          sfar_lognormal_sl::conditional_mode(mu, sigma_u, sigma_v, epsilon, S);

      mode_cond[i] = mi;

      te_mode[i] = std::isfinite(mi) ? std::exp(-mi) : NA_REAL;
    }

    // =========================================================================
    // Observation weighting
    // =========================================================================

    lli *= observation_weight;

    ll[i] = lli;

    // =========================================================================
    // Map scalar scores to coefficients
    // =========================================================================

    for (int j = 0; j < nXvar; ++j) {

      gradient(i, idx_beta + j) = observation_weight * Xvar(i, j) * score_beta;
    }

    for (int j = 0; j < nmuZUvar; ++j) {

      gradient(i, idx_omega + j) = observation_weight * muHvar(i, j) * score_mu;
    }

    for (int j = 0; j < nuZUvar; ++j) {

      gradient(i, idx_delta + j) = observation_weight * uHvar(i, j) * score_Wu;
    }

    for (int j = 0; j < nvZVvar; ++j) {

      gradient(i, idx_phi + j) = observation_weight * vHvar(i, j) * score_Wv;
    }
  }

  // ==========================================================================
  // Return
  // ==========================================================================

  return result_list();
}
