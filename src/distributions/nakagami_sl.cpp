////////////////////////////////////////////////////////////////////////////////
//
// Nakagami normal-noise streaming likelihood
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
// f_U(u) = 2*m^m*w^(2*m - 1)*exp(-m*w^2)/[sigma_u*Gamma(m)].
// Parameters satisfy sigma_u > 0 and m > 0.
// The implementation permits m below one-half.
// sigma_u = sqrt(E[U^2]), rather than the standard deviation of U.
// The shape m is called mu in the local R code.
// Gamma denotes the gamma function.

// Moments and special cases ----------
// Let A = Gamma(m + 1/2)/[sqrt(m)*Gamma(m)].
// E[U] = sigma_u*A.
// Var(U) = sigma_u^2*(1 - A^2).
// At m = 1/2 this is half-normal with the same sigma_u.
// At m = 1 this is Rayleigh with Rayleigh scale sigma_u/sqrt(2).

// Links and parameter order ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// Parameter order: beta, delta, phi, log_mu.
// m = exp(log_mu).
// Shape parameters are common across observations.

// Simulation and derivatives ----------
// Write D = sigma_u^2 + 2*m*sigma_v^2 and s = sigma_u*sigma_v/sqrt(D).
// With A = S*eps*s/sigma_v^2, draw Z ~ N(-A*s, s^2), conditional on Z > 0.
// The remaining weight is Z^(2*m - 1).
// Its proposal-weight second moment requires m > 1/4.
// The prior remains proper for every m > 0.
// The proposal changes with m and its derivatives enter the score.

// Streaming contract ----------
// Fixed uniform/QMC streams make the finite simulated objective reproducible.
// Contributions are accumulated with log-sum-exp without an N-by-Nsim draw
// matrix.
// Observation weights multiply log likelihoods and score rows.
// Positive shape parameters are supplied on their natural-log coordinates.
// The mathematical domain is stated above and numerical shape bounds still
// apply.
// Scores follow this file's proposal or transformation at the fixed draws.

// R convention: R/sfacross-nakagami.R.

#include "../include/sfa_native.h"
#include <Rcpp.h>

#include "../include/sfacross_mode_internal.h"
#include "../numerics/qmc_internal.h"
#include "../numerics/sl_stream_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace sfar_nakagami_sl {

// ============================================================================
// Stable two-term log-sum-exp
// ============================================================================

inline double log_add_exp(const double a, const double b) {

  if (a == -std::numeric_limits<double>::infinity()) {
    return b;
  }

  if (b == -std::numeric_limits<double>::infinity()) {
    return a;
  }

  if (a == std::numeric_limits<double>::infinity() ||
      b == std::numeric_limits<double>::infinity()) {
    return std::numeric_limits<double>::infinity();
  }

  const double m = std::max(a, b);

  return m + std::log1p(std::exp(-std::fabs(a - b)));
}

// ============================================================================
// Conditional mode of Nakagami-Normal inefficiency
// The conditional density is proportional to
//   u^(2 mu - 1) exp{-u^2/(2 kappa^2) - z u/kappa},
// with
//   kappa = sigma_u sigma_v /
//           sqrt(sigma_u^2 + 2 mu sigma_v^2)
// and
//   z = S epsilon kappa / sigma_v^2.
// Hence
//   mode = 0,                                      0 < mu < 1/2,
//   mode = kappa max(0,-z),                        mu = 1/2,
//   mode = kappa/2 {-z + sqrt[z^2 + 4(2mu-1)]},   mu > 1/2.
// For z >= 0 and mu > 1/2 the positive-root expression is rationalized to
// avoid cancellation.
// ============================================================================

inline double conditional_mode(const double mu, const double z,
                               const double kappa) {
  return mu < .5 ? 0.0 : sfar_modes::quadratic(2 * mu - 1, z, kappa);
}

} // namespace sfar_nakagami_sl

// Streaming Nakagami-Normal simulated likelihood, score, and efficiency
// The simulated-likelihood part uses the completion-of-square representation
//   D = sigma_u^2 + 2 mu sigma_v^2,
//   sigma_*^2 = sigma_u^2 sigma_v^2 / D,
//   alpha = S epsilon sigma_u / (sigma_v sqrt(D)),
// and simulates
//   Z ~ N(-alpha sigma_*, sigma_*^2), truncated at zero.
// The likelihood contribution contains the simulated moment
//   H = E[Z^(2mu-1) | Z > 0].
// If `return_efficiency = TRUE`, the same QMC draws are also used to compute
//   E(U | epsilon)
//     = sum Z^(2mu) / sum Z^(2mu-1),
//   E[exp(-U) | epsilon]
//     = sum Z^(2mu-1) exp(-Z) / sum Z^(2mu-1),
//   E[exp(U) | epsilon]
//     = sum Z^(2mu-1) exp(Z) / sum Z^(2mu-1).
// Thus no second simulation pass is required for post-estimation efficiency
// measures.
Rcpp::List sfa_native::cnakagaminormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency) {

  using sfar_nakagami_sl::conditional_mode;
  using sfar_nakagami_sl::log_add_exp;

  // ============================================================
  // Dimensions
  // ============================================================

  const int N = Yvar.size();

  const int nparm = parm.size();

  const int expected_nparm = nXvar + nuZUvar + nvZVvar + 1;

  if (N < 1 || nparm != expected_nparm) {
    Rcpp::stop("Incompatible model dimensions.");
  }

  if (Xvar.nrow() != N || Xvar.ncol() != nXvar || uHvar.nrow() != N ||
      uHvar.ncol() != nuZUvar || vHvar.nrow() != N || vHvar.ncol() != nvZVvar) {
    Rcpp::stop("Incompatible model-matrix dimensions.");
  }

  if (wHvar.size() != N) {
    Rcpp::stop("'wHvar' must have length N.");
  }

  if (Nsim < 1) {
    Rcpp::stop("'Nsim' must be positive.");
  }

  if (S != 1.0 && S != -1.0) {
    Rcpp::stop("'S' must equal 1 or -1.");
  }

  if (!std::isfinite(logShape_min) || !std::isfinite(logShape_max) ||
      logShape_min >= logShape_max) {
    Rcpp::stop("Invalid log-mu numerical safety bounds.");
  }

  // ============================================================
  // Parameter indices
  // ============================================================

  const int idx_delta = nXvar;

  const int idx_phi = nXvar + nuZUvar;

  const int idx_log_mu = nXvar + nuZUvar + nvZVvar;

  const double log_mu = parm[idx_log_mu];

  // ============================================================
  // Outputs
  // ============================================================

  Rcpp::NumericVector ll(N);

  Rcpp::NumericMatrix gradient(N, nparm);

  // Efficiency vectors are always allocated so all failure paths can be
  // handled uniformly.
  // They are returned only when return_efficiency = TRUE.

  Rcpp::NumericVector uCond(N, NA_REAL);

  Rcpp::NumericVector modeCond(N, NA_REAL);

  Rcpp::NumericVector teJLMS(N, NA_REAL);

  Rcpp::NumericVector teBC(N, NA_REAL);

  Rcpp::NumericVector teBC_reciprocal(N, NA_REAL);

  Rcpp::NumericVector teMO(N, NA_REAL);

  auto make_result = [&]() {
    if (return_efficiency) {
      return Rcpp::List::create(
          Rcpp::Named("ll") = ll, Rcpp::Named("gradient") = gradient,
          Rcpp::Named("u") = uCond, Rcpp::Named("m") = modeCond,
          Rcpp::Named("teJLMS") = teJLMS, Rcpp::Named("teBC") = teBC,
          Rcpp::Named("teBC_reciprocal") = teBC_reciprocal,
          Rcpp::Named("teMO") = teMO);
    }

    return Rcpp::List::create(Rcpp::Named("ll") = ll,
                              Rcpp::Named("gradient") = gradient);
  };

  auto invalid_all = [&]() {
    std::fill(ll.begin(), ll.end(), -1e100);

    std::fill(gradient.begin(), gradient.end(), NA_REAL);

    return make_result();
  };

  auto invalidate_observation = [&](const int i) {
    ll[i] = -1e100;

    for (int j = 0; j < nparm; ++j) {
      gradient(i, j) = NA_REAL;
    }

    if (return_efficiency) {
      uCond[i] = NA_REAL;
      modeCond[i] = NA_REAL;
      teJLMS[i] = NA_REAL;
      teBC[i] = NA_REAL;
      teBC_reciprocal[i] = NA_REAL;
      teMO[i] = NA_REAL;
    }
  };

  // ============================================================
  // Shape guard
  // ============================================================

  if (!std::isfinite(log_mu) || log_mu <= logShape_min ||
      log_mu >= logShape_max) {
    return invalid_all();
  }

  const double mu = std::exp(log_mu);

  if (!std::isfinite(mu) || mu <= 0.0) {
    return invalid_all();
  }

  const double exponent = 2.0 * mu - 1.0;

  // ============================================================
  // Simulation configuration
  // ============================================================

  sfar_qmc::SimulationConfig sim;

  sim.n_draws = Nsim;

  sim.type = sfar_qmc::parse_draw_type(simType);

  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));

  sim.prime = prime;

  sim.burn = burn;

  sim.leap = leap;

  sfar_qmc::DrawStream draws(N, sim);

  // ============================================================
  // Constants
  // ============================================================

  const double log2 = std::log(2.0);

  const double neg_inf = -std::numeric_limits<double>::infinity();

  // ============================================================
  // Observation loop
  // ============================================================

  for (int i = 0; i < N; ++i) {

    if (i > 0 && i % 25 == 0) {
      Rcpp::checkUserInterrupt();
    }

    const double observation_weight = wHvar[i];

    if (!std::isfinite(observation_weight)) {
      invalidate_observation(i);
      continue;
    }

    // With zero observation weight there is nothing to evaluate during
    // likelihood optimization.
    // For a post-estimation efficiency call we still evaluate the
    // observation-specific conditional measures.

    if (observation_weight == 0.0 && !return_efficiency) {

      ll[i] = 0.0;

      for (int j = 0; j < nparm; ++j) {
        gradient(i, j) = 0.0;
      }

      continue;
    }

    const bool need_likelihood_score = observation_weight != 0.0;

    // ==========================================================
    // Linear predictors
    // ==========================================================

    double xb = 0.0;

    for (int j = 0; j < nXvar; ++j) {
      xb += Xvar(i, j) * parm[j];
    }

    double Wu = 0.0;

    for (int j = 0; j < nuZUvar; ++j) {
      Wu += uHvar(i, j) * parm[idx_delta + j];
    }

    double Wv = 0.0;

    for (int j = 0; j < nvZVvar; ++j) {
      Wv += vHvar(i, j) * parm[idx_phi + j];
    }

    const double epsilon = Yvar[i] - xb;

    if (!std::isfinite(Wu) || !std::isfinite(Wv) || !std::isfinite(epsilon)) {
      invalidate_observation(i);
      continue;
    }

    // ==========================================================
    // Stable D =
    //   sigma_u^2 + 2 mu sigma_v^2
    // ==========================================================

    const double log_component_u = Wu;

    const double log_component_v = log2 + log_mu + Wv;

    const double max_component = std::max(log_component_u, log_component_v);

    const double log_D =
        max_component + std::log(std::exp(log_component_u - max_component) +
                                 std::exp(log_component_v - max_component));

    const double share_u = std::exp(Wu - log_D);

    const double share_v = std::exp(log_component_v - log_D);

    // ==========================================================
    // sigma_*^2 =
    //   sigma_u^2 sigma_v^2 / D
    // = sigma_v^2 * share_u
    // In the conditional-density representation sigma_* is also
    // kappa = sigma_u sigma_v / sqrt(D).
    // ==========================================================

    const double log_sigma_star = 0.5 * (Wv + Wu - log_D);

    const double sigma_star = std::exp(log_sigma_star);

    // ==========================================================
    // alpha =
    //   S epsilon sqrt(share_u) / sigma_v
    // = S epsilon sigma_* / sigma_v^2
    // and therefore alpha is the z used in the PCF representation.
    // ==========================================================

    const double alpha_factor = std::exp(0.5 * (Wu - log_D - Wv));

    const double alpha = S * epsilon * alpha_factor;

    const double inv_sigma_v2 = std::exp(-Wv);

    if (!std::isfinite(log_D) || !std::isfinite(share_u) ||
        !std::isfinite(share_v) || !std::isfinite(sigma_star) ||
        sigma_star <= 0.0 || !std::isfinite(alpha) ||
        !std::isfinite(inv_sigma_v2)) {
      invalidate_observation(i);
      continue;
    }

    // ==========================================================
    // Exact conditional mode
    // ==========================================================

    if (return_efficiency) {

      modeCond[i] = conditional_mode(mu, alpha, sigma_star);

      if (!std::isfinite(modeCond[i]) || modeCond[i] < 0.0) {
        modeCond[i] = NA_REAL;
      } else {
        teMO[i] = std::exp(-modeCond[i]);
      }
    }

    // ==========================================================
    // Truncation probability and Mills ratio
    // ==========================================================

    const double log_tail = R::pnorm(-alpha, 0.0, 1.0, true, true);

    const double log_phi_alpha = R::dnorm(alpha, 0.0, 1.0, true);

    const double mills = std::exp(log_phi_alpha - log_tail);

    if (!std::isfinite(log_tail) ||
        (need_likelihood_score && !std::isfinite(mills))) {
      invalidate_observation(i);
      continue;
    }

    // ==========================================================
    // Base score, excluding log H
    // ==========================================================

    double score_beta_base = NA_REAL;
    double score_Wu_base = NA_REAL;
    double score_Wv_base = NA_REAL;
    double score_log_mu_base = NA_REAL;

    if (need_likelihood_score) {

      score_beta_base =
          epsilon * inv_sigma_v2 + (alpha - mills) * (-S * alpha_factor);

      score_Wu_base =
          -mu + 0.5 * share_v + 0.5 * alpha * share_v * (alpha - mills);

      score_Wv_base = -0.5 + 0.5 * share_u +
                      0.5 * epsilon * epsilon * inv_sigma_v2 -
                      0.5 * alpha * (1.0 + share_v) * (alpha - mills);

      score_log_mu_base = mu * (log_mu + 1.0 - R::digamma(mu) - Wu) -
                          0.5 * share_v -
                          0.5 * alpha * share_v * (alpha - mills);
    }

    // ==========================================================
    // Online simulation
    // Likelihood score statistics:
    //   0 = beta contribution
    //   1 = Wu contribution
    //   2 = Wv contribution
    //   3 = log(mu) contribution
    // Efficiency sums when requested:
    //   denominator      = sum Z^(2mu-1)
    //   u numerator      = sum Z^(2mu)
    //   BC numerator     = sum Z^(2mu-1) exp(-Z)
    // reciprocal num.
    //   = sum Z^(2mu-1) exp(Z)
    // ==========================================================

    sfar_sl::LogWeightedAccumulator accumulator(4);

    std::vector<double> statistics(4, 0.0);

    double log_den_eff = neg_inf;
    double log_num_u = neg_inf;
    double log_num_te = neg_inf;
    double log_num_recip = neg_inf;

    bool bad_draw = false;
    bool bad_score = false;

    for (int r = 0; r < Nsim; ++r) {

      if (r > 0 && (r & 262143) == 0) {
        Rcpp::checkUserInterrupt();
      }

      const double U = draws(i, r);

      const double log_one_minus_U = std::log1p(-U);

      const double log_upper_probability = log_tail + log_one_minus_U;

      // Upper-tail standard-normal quantile.
      // qnorm(..., lower_tail = false,
      // log_p = true) is stable even when Phi(-alpha) is extremely small.

      const double q = R::qnorm(log_upper_probability, 0.0, 1.0, false, true);

      const double Z = sigma_star * (q - alpha);

      if (!std::isfinite(q) || !std::isfinite(Z) || Z <= 0.0) {
        bad_draw = true;
        break;
      }

      const double log_Z = std::log(Z);

      const double log_term = exponent * log_Z;

      if (!std::isfinite(log_Z) || !std::isfinite(log_term)) {
        bad_draw = true;
        break;
      }

      // ========================================================
      // Post-estimation efficiency sums
      // ========================================================

      if (return_efficiency) {

        log_den_eff = log_add_exp(log_den_eff, log_term);

        log_num_u = log_add_exp(log_num_u, log_term + log_Z);

        log_num_te = log_add_exp(log_num_te, log_term - Z);

        log_num_recip = log_add_exp(log_num_recip, log_term + Z);
      }

      // ========================================================
      // Likelihood score contribution
      // ========================================================

      if (need_likelihood_score && !bad_score) {

        const double log_F4 =
            log_one_minus_U + log_phi_alpha - R::dnorm(q, 0.0, 1.0, true);

        const double F4 = std::exp(log_F4);

        if (!std::isfinite(F4)) {
          bad_score = true;

          // During optimization preserve the previous fail-fast behavior.
          // During a post-estimation efficiency call, continue so the
          // efficiency sums can still be completed.
          if (!return_efficiency) {
            break;
          }

          continue;
        }

        // ======================================================
        // Draw derivatives
        // ======================================================

        const double one_minus_F4 = 1.0 - F4;

        // dZ/dbeta_j = X_ij * S share_u (1-F4)

        const double dZ_beta_scalar = S * share_u * one_minus_F4;

        // Common quantity for Wu and log(mu)

        const double common = Z + sigma_star * alpha * (F4 - 1.0);

        const double dZ_Wu = 0.5 * share_v * common;

        const double dZ_log_mu = -0.5 * share_v * common;

        const double dZ_Wv = 0.5 * share_u * Z + 0.5 * sigma_star * alpha *
                                                     (1.0 + share_v) *
                                                     one_minus_F4;

        // ======================================================
        // Score kernels from log H
        // ======================================================

        statistics[0] = exponent * dZ_beta_scalar / Z;

        statistics[1] = exponent * dZ_Wu / Z;

        statistics[2] = exponent * dZ_Wv / Z;

        // exponent = 2 mu - 1,
        // d exponent / d log(mu) = 2 mu.

        statistics[3] = 2.0 * mu * log_Z + exponent * dZ_log_mu / Z;

        if (!std::isfinite(statistics[0]) || !std::isfinite(statistics[1]) ||
            !std::isfinite(statistics[2]) || !std::isfinite(statistics[3])) {

          bad_score = true;

          if (!return_efficiency) {
            break;
          }

          continue;
        }

        accumulator.add(log_term, statistics);
      }
    }

    // ==========================================================
    // Common draw failure invalidates both likelihood and efficiency
    // calculations.
    // ==========================================================

    if (bad_draw) {
      invalidate_observation(i);
      continue;
    }

    // ==========================================================
    // Conditional inefficiency and efficiency scores
    // ==========================================================

    if (return_efficiency) {

      if (std::isfinite(log_den_eff)) {

        // ------------------------------------------------------
        // E(U | epsilon)
        // ------------------------------------------------------

        if (std::isfinite(log_num_u)) {

          uCond[i] = std::exp(log_num_u - log_den_eff);

          if (std::isfinite(uCond[i]) && uCond[i] >= 0.0) {
            teJLMS[i] = std::exp(-uCond[i]);
          } else {
            uCond[i] = NA_REAL;
            teJLMS[i] = NA_REAL;
          }
        }

        // ------------------------------------------------------
        // E(exp(-U) | epsilon)
        // ------------------------------------------------------

        if (std::isfinite(log_num_te)) {

          teBC[i] = std::exp(log_num_te - log_den_eff);

          if (!std::isfinite(teBC[i])) {
            teBC[i] = NA_REAL;
          }
        }

        // ------------------------------------------------------
        // E(exp(U) | epsilon)
        // The theoretical moment is finite.
        // For extreme parameter values its floating-point representation can
        // nevertheless overflow.
        // Preserve +Inf in that case rather than invalidating the other
        // efficiency measures.
        // ------------------------------------------------------

        if (std::isfinite(log_num_recip)) {
          teBC_reciprocal[i] = std::exp(log_num_recip - log_den_eff);
        } else if (log_num_recip == std::numeric_limits<double>::infinity()) {
          teBC_reciprocal[i] = std::numeric_limits<double>::infinity();
        }
      }
    }

    // ==========================================================
    // If this observation has zero estimation weight, efficiency has now been
    // computed (if requested);
    // likelihood and score are exactly zero by construction.
    // ==========================================================

    if (!need_likelihood_score) {

      ll[i] = 0.0;

      for (int j = 0; j < nparm; ++j) {
        gradient(i, j) = 0.0;
      }

      continue;
    }

    // ==========================================================
    // Simulated H and likelihood score
    // ==========================================================

    if (bad_score || !accumulator.valid()) {

      ll[i] = -1e100;

      for (int j = 0; j < nparm; ++j) {
        gradient(i, j) = NA_REAL;
      }

      // Efficiency values, when requested, remain available because they do not
      // depend on the score-kernel derivatives.
      continue;
    }

    const double log_H = accumulator.log_mean(Nsim);

    // ==========================================================
    // Log likelihood
    // The quadratic completion simplifies:
    //   alpha^2/2 - epsilon^2/(2 sigma_v^2)
    // =
    //   -epsilon^2 share_v / (2 sigma_v^2).
    // ==========================================================

    double lli = log2 + mu * log_mu - R::lgammafn(mu) - mu * Wu - 0.5 * Wv +
                 log_sigma_star -
                 0.5 * epsilon * epsilon * inv_sigma_v2 * share_v + log_tail +
                 log_H;

    // ==========================================================
    // Complete scalar scores
    // ==========================================================

    const double score_beta = score_beta_base + accumulator.mean(0);

    const double score_Wu = score_Wu_base + accumulator.mean(1);

    const double score_Wv = score_Wv_base + accumulator.mean(2);

    const double score_log_mu = score_log_mu_base + accumulator.mean(3);

    if (!std::isfinite(lli) || !std::isfinite(score_beta) ||
        !std::isfinite(score_Wu) || !std::isfinite(score_Wv) ||
        !std::isfinite(score_log_mu)) {

      ll[i] = -1e100;

      for (int j = 0; j < nparm; ++j) {
        gradient(i, j) = NA_REAL;
      }

      continue;
    }

    // ==========================================================
    // Observation weight
    // ==========================================================

    lli *= observation_weight;

    ll[i] = lli;

    // ==========================================================
    // Map scalar scores to coefficients
    // ==========================================================

    for (int j = 0; j < nXvar; ++j) {
      gradient(i, j) = observation_weight * Xvar(i, j) * score_beta;
    }

    for (int j = 0; j < nuZUvar; ++j) {
      gradient(i, idx_delta + j) = observation_weight * uHvar(i, j) * score_Wu;
    }

    for (int j = 0; j < nvZVvar; ++j) {
      gradient(i, idx_phi + j) = observation_weight * vHvar(i, j) * score_Wv;
    }

    gradient(i, idx_log_mu) = observation_weight * score_log_mu;
  }

  return make_result();
}
