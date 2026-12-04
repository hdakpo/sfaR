////////////////////////////////////////////////////////////////////////////////
//
// Gamma normal-noise streaming likelihood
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
// f_U(u) = w^(P - 1)*exp(-w)/[sigma_u*Gamma(P)].
// Parameters satisfy sigma_u > 0 and P > 0.
// sigma_u is the gamma scale, with rate 1/sigma_u.
// It is generally neither the mean nor the standard deviation of U.
// Gamma denotes the gamma function.

// Moments and special cases ----------
// E[U] = P*sigma_u.
// Var(U) = P*sigma_u^2.
// E[U^r] = sigma_u^r*Gamma(P + r)/Gamma(P), for r > -P.
// At P = 1 this is exponential with the same sigma_u.

// Links and parameter order ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// Parameter order: beta, delta, phi, log_P.
// P = exp(log_P).
// Shape parameters are common across observations.

// Simulation and derivatives ----------
// SL completes the square and uses Z ~ N(-A*sigma_v, sigma_v^2), Z > 0,
// where A = S*eps/sigma_v + sigma_v/sigma_u.
// The remaining weight is Z^(P - 1).
// Its proposal-weight second moment requires P > 1/2.
// The proposal depends on frontier and scale parameters, but not on P.
// Native observation scores differentiate the resulting finite simulated sum.

// Streaming contract ----------
// Fixed uniform/QMC streams make the finite simulated objective reproducible.
// Contributions are accumulated with log-sum-exp without an N-by-Nsim draw
// matrix.
// Observation weights multiply log likelihoods and score rows.
// Positive shape parameters are supplied on their natural-log coordinates.
// The mathematical domain is stated above and numerical shape bounds still
// apply.
// Scores follow this file's proposal or transformation at the fixed draws.

// R convention: R/sfacross-gamma.R.

#include "../include/sfa_native.h"
#include "../numerics/qmc_internal.h"
#include "../numerics/sl_stream_internal.h"
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace sfar_gamma_sl {

inline double log_add_exp(double a, double b) {
  if (a == -std::numeric_limits<double>::infinity())
    return b;
  if (b == -std::numeric_limits<double>::infinity())
    return a;
  const double m = std::max(a, b);
  return m + std::log1p(std::exp(-std::fabs(a - b)));
}

inline double conditional_mode(double P, double z, double sigma_v) {
  if (P < 1.0)
    return 0.0;

  const double c = 4.0 * (P - 1.0);
  const double root = std::sqrt(z * z + c);

  // Stable evaluation of -z + sqrt(z^2 + c).
  if (z >= 0.0) {
    if (P == 1.0)
      return 0.0;
    return 2.0 * sigma_v * (P - 1.0) / (root + z);
  }

  return 0.5 * sigma_v * (-z + root);
}

} // namespace sfar_gamma_sl

// ============================================================================
// Streaming Gamma-Normal simulated likelihood
// ============================================================================

// Streaming Gamma-Normal simulated likelihood
// Computes the Gamma-Normal simulated log-likelihood and analytical
// observation-level score without storing an N x R matrix of simulation draws.
// Simulation draws are generated deterministically as needed and consumed
// immediately.
// The simulated likelihood and score terms are accumulated using a numerically
// stable online log-sum-exp algorithm.
Rcpp::List sfa_native::cgammanormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency) {

  // ==========================================================================
  // Dimensions
  // ==========================================================================

  const int N = Yvar.size();

  const int nparm = parm.size();

  const int expected_nparm = nXvar + nuZUvar + nvZVvar + 1;

  // ==========================================================================
  // Basic validation
  // ==========================================================================

  if (N < 1) {

    Rcpp::stop("'Yvar' must contain at least one observation.");
  }

  if (nparm != expected_nparm) {

    Rcpp::stop("Length of 'parm' is inconsistent with "
               "'nXvar', 'nuZUvar', and 'nvZVvar'.");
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

    Rcpp::stop("Invalid log-P numerical safety bounds.");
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

  const int idx_logP = nXvar + nuZUvar + nvZVvar;

  // ==========================================================================
  // Gamma shape
  // ==========================================================================

  const double log_P = parm[idx_logP];

  // ==========================================================================
  // Outputs
  // ==========================================================================

  Rcpp::NumericVector ll(N);

  Rcpp::NumericMatrix gradient(N, nparm);

  Rcpp::NumericVector u(N, NA_REAL);
  Rcpp::NumericVector mode(N, NA_REAL);
  Rcpp::NumericVector teJLMS(N, NA_REAL);
  Rcpp::NumericVector teBC(N, NA_REAL);
  Rcpp::NumericVector teBC_reciprocal(N, NA_REAL);
  Rcpp::NumericVector teMO(N, NA_REAL);

  // --------------------------------------------------------------------------
  // Helper for an invalid optimizer point
  // --------------------------------------------------------------------------

  auto invalid_all = [&]() {
    for (int i = 0; i < N; ++i) {
      ll[i] = (wHvar[i] == 0.0) ? 0.0 : -1e100;
    }

    std::fill(gradient.begin(), gradient.end(), NA_REAL);

    Rcpp::List out = Rcpp::List::create(Rcpp::Named("ll") = ll,
                                        Rcpp::Named("gradient") = gradient);

    if (return_efficiency) {
      out["u"] = u;
      out["m"] = mode;
      out["teJLMS"] = teJLMS;
      out["teBC"] = teBC;
      out["teBC_reciprocal"] = teBC_reciprocal;
      out["teMO"] = teMO;
    }

    return out;
  };

  // ==========================================================================
  // Numerical safety check for Gamma shape
  // Prevent pathological optimizer trial values from reaching the simulation
  // machinery.
  // ==========================================================================

  if (!std::isfinite(log_P) || log_P <= logShape_min || log_P >= logShape_max) {

    return invalid_all();
  }

  const double P = std::exp(log_P);

  if (!std::isfinite(P) || P <= 0.0) {

    return invalid_all();
  }

  // ==========================================================================
  // Streaming simulation configuration
  // ==========================================================================

  sfar_qmc::SimulationConfig sim;

  sim.n_draws = Nsim;

  try {

    sim.type = sfar_qmc::parse_draw_type(simType);

  } catch (const std::exception &e) {

    Rcpp::stop("%s", e.what());
  }

  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));

  sim.prime = prime;

  sim.burn = burn;

  sim.leap = leap;

  // ==========================================================================
  // Construct deterministic draw stream once per likelihood evaluation
  // ==========================================================================

  std::unique_ptr<sfar_qmc::DrawStream> draws;

  try {

    draws.reset(new sfar_qmc::DrawStream(N, sim));

  } catch (const std::exception &e) {

    Rcpp::stop("%s", e.what());
  }

  // ==========================================================================
  // Constants
  // ==========================================================================

  const double log_Nsim = std::log(static_cast<double>(Nsim));

  // ==========================================================================
  // Observation loop
  // ==========================================================================

  for (int i = 0; i < N; ++i) {

    // ------------------------------------------------------------------------
    // Periodically allow user interruption
    // ------------------------------------------------------------------------

    if (i > 0 && i % 25 == 0) {

      Rcpp::checkUserInterrupt();
    }

    // ------------------------------------------------------------------------
    // Zero observation weight:
    // no need to evaluate predictors or simulation.
    // ------------------------------------------------------------------------

    const double observation_weight = wHvar[i];

    // Zero-weight rows must return zero likelihood and score contributions,
    // even when a numerical check fails.
    // Efficiency requests still evaluate these rows, so the failure values
    // depend on observation_weight.

    const double fail_ll = (observation_weight == 0.0) ? 0.0 : -1e100;

    const double fail_grad = (observation_weight == 0.0) ? 0.0 : NA_REAL;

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

    // ========================================================================
    // Scale parameters
    // sigma_u = exp(Wu / 2)
    // sigma_v = exp(Wv / 2)
    // ========================================================================

    const double sigma_u = std::exp(Wu / 2.0);

    const double sigma_v = std::exp(Wv / 2.0);

    const double inv_sigma_u = 1.0 / sigma_u;

    const double inv_sigma_v = 1.0 / sigma_v;

    // ------------------------------------------------------------------------
    // Ratios appearing repeatedly in the likelihood and score
    // ------------------------------------------------------------------------

    const double sigma_v_over_sigma_u = std::exp((Wv - Wu) / 2.0);

    const double sigma2_v_over_sigma2_u = std::exp(Wv - Wu);

    const double sigma2_v_over_sigma_u = std::exp(Wv - Wu / 2.0);

    // ------------------------------------------------------------------------
    // Invalid linear-predictor/scale configuration
    // ------------------------------------------------------------------------

    if (!std::isfinite(Wu) || !std::isfinite(Wv) || !std::isfinite(epsilon) ||
        !std::isfinite(sigma_u) || !std::isfinite(sigma_v) ||
        !std::isfinite(inv_sigma_u) || !std::isfinite(inv_sigma_v) ||
        !std::isfinite(sigma_v_over_sigma_u) ||
        !std::isfinite(sigma2_v_over_sigma2_u) ||
        !std::isfinite(sigma2_v_over_sigma_u) || sigma_u <= 0.0 ||
        sigma_v <= 0.0) {

      ll[i] = fail_ll;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = fail_grad;
      }

      continue;
    }

    // ========================================================================
    // Completion-of-square quantities
    // alpha =
    //   S epsilon / sigma_v
    //   +
    //   sigma_v / sigma_u
    // ========================================================================

    const double alpha = S * epsilon * inv_sigma_v + sigma_v_over_sigma_u;

    if (!std::isfinite(alpha)) {

      ll[i] = fail_ll;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = fail_grad;
      }

      continue;
    }

    // ========================================================================
    // Truncated-normal tail
    // P(Z > 0) = Phi(-alpha)
    // ========================================================================

    const double log_tail = R::pnorm(-alpha, 0.0, 1.0, true, true);

    // ========================================================================
    // Mills ratio
    // phi(alpha) / Phi(-alpha)
    // ========================================================================

    const double log_phi_alpha = R::dnorm(alpha, 0.0, 1.0, true);

    const double mills = std::exp(log_phi_alpha - log_tail);

    if (!std::isfinite(log_tail) || !std::isfinite(log_phi_alpha) ||
        !std::isfinite(mills)) {

      ll[i] = fail_ll;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = fail_grad;
      }

      continue;
    }

    // ========================================================================
    // Base score terms excluding log H
    // ========================================================================

    const double score_beta_base = S * (mills * inv_sigma_v - inv_sigma_u);

    const double score_Wu_base = -0.5 * P - 0.5 * sigma2_v_over_sigma2_u -
                                 0.5 * S * epsilon * inv_sigma_u +
                                 0.5 * mills * sigma_v_over_sigma_u;

    const double dalpha_Wv =
        0.5 * sigma_v_over_sigma_u - 0.5 * S * epsilon * inv_sigma_v;

    const double score_Wv_base =
        0.5 * sigma2_v_over_sigma2_u - mills * dalpha_Wv;

    const double score_logP_base = P * (-0.5 * Wu - R::digamma(P));

    if (!std::isfinite(score_beta_base) || !std::isfinite(score_Wu_base) ||
        !std::isfinite(score_Wv_base) || !std::isfinite(score_logP_base)) {

      ll[i] = fail_ll;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = fail_grad;
      }

      continue;
    }

    // ========================================================================
    // Online simulation accumulator
    // statistic 0 = Gamma contribution to beta score
    // statistic 1 = Gamma contribution to Wu score
    // statistic 2 = Gamma contribution to Wv score
    // statistic 3 = log(Z), used for log(P) score
    // ========================================================================

    sfar_sl::LogWeightedAccumulator accumulator(4);

    // Reused storage:
    // no heap allocation occurs inside the draw loop.
    std::vector<double> statistics(4, 0.0);

    bool bad_simulation = false;

    // ------------------------------------------------------------------------
    // Optional post-estimation log numerators.
    // The denominator of every posterior expectation is the same simulated
    // quantity already stored in `accumulator.log_sum()`:
    //   sum_r Z_ir^(P - 1).
    // Therefore only the three numerators below need extra accumulation.
    // ------------------------------------------------------------------------

    double log_num_u = -std::numeric_limits<double>::infinity();
    double log_num_te = -std::numeric_limits<double>::infinity();
    double log_num_recip = -std::numeric_limits<double>::infinity();

    // ========================================================================
    // Simulation loop
    // ========================================================================

    for (int r = 0; r < Nsim; ++r) {

      // ----------------------------------------------------------------------
      // For very large simulations, occasionally permit interruption.
      // 262144 = 2^18
      // ----------------------------------------------------------------------

      if (r > 0 && (r & 262143) == 0) {

        Rcpp::checkUserInterrupt();
      }

      // ======================================================================
      // Deterministic streamed uniform draw
      // ======================================================================

      const double U = (*draws)(i, r);

      if (!std::isfinite(U) || U <= 0.0 || U >= 1.0) {

        bad_simulation = true;

        break;
      }

      // ======================================================================
      // Truncated-normal inverse transformation
      // 1 - F =
      //   Phi(-alpha) * (1-U)
      // therefore
      // log(1-F) =
      //   log Phi(-alpha)
      //   +
      //   log(1-U)
      // ======================================================================

      const double log_one_minus_U = std::log1p(-U);

      const double log_upper_probability = log_tail + log_one_minus_U;

      const double qnorm_draw =
          R::qnorm(log_upper_probability, 0.0, 1.0, false, true);

      if (!std::isfinite(qnorm_draw)) {

        bad_simulation = true;

        break;
      }

      // ======================================================================
      // Stable truncated-normal draw
      // location = -alpha * sigma_v
      // so
      // Z =
      //   sigma_v * (q - alpha)
      // ======================================================================

      const double Z = sigma_v * (qnorm_draw - alpha);

      if (!std::isfinite(Z) || Z <= 0.0) {

        bad_simulation = true;

        break;
      }

      const double log_Z = std::log(Z);

      // ======================================================================
      // Simulated H integrand
      // H_i =
      //   mean_r Z_ir^(P - 1)
      // hence
      // log term =
      //   (P - 1) log Z
      // ======================================================================

      const double log_term = (P - 1.0) * log_Z;

      if (!std::isfinite(log_term)) {

        bad_simulation = true;

        break;
      }

      // ======================================================================
      // F4
      //   (1-U) phi(alpha) / phi(q)
      // evaluated on the log scale.
      // ======================================================================

      const double log_phi_q = R::dnorm(qnorm_draw, 0.0, 1.0, true);

      const double log_F4 = log_one_minus_U + log_phi_alpha - log_phi_q;

      const double F4 = std::exp(log_F4);

      if (!std::isfinite(F4)) {

        bad_simulation = true;

        break;
      }

      // ======================================================================
      // Derivatives of Z
      // ======================================================================

      const double dZ_beta = S * (1.0 - F4);

      const double dZ_Wu = 0.5 * sigma2_v_over_sigma_u * (1.0 - F4);

      const double dZ_Wv = -sigma2_v_over_sigma_u + 0.5 * sigma_v * qnorm_draw +
                           sigma_v * F4 * dalpha_Wv;

      if (!std::isfinite(dZ_beta) || !std::isfinite(dZ_Wu) ||
          !std::isfinite(dZ_Wv)) {

        bad_simulation = true;

        break;
      }

      // ======================================================================
      // Draw-level score kernels from log H
      // d log[Z^(P-1)] =
      //   (P-1) dZ / Z.
      // ======================================================================

      const double common_score = (P - 1.0) / Z;

      statistics[0] = common_score * dZ_beta;

      statistics[1] = common_score * dZ_Wu;

      statistics[2] = common_score * dZ_Wv;

      statistics[3] = log_Z;

      if (!std::isfinite(statistics[0]) || !std::isfinite(statistics[1]) ||
          !std::isfinite(statistics[2]) || !std::isfinite(statistics[3])) {

        bad_simulation = true;

        break;
      }

      // ======================================================================
      // Online stable log-sum-exp and weighted score accumulation
      // ======================================================================

      accumulator.add(log_term, statistics);

      if (return_efficiency) {

        // E[U | epsilon]: numerator sum Z^P.
        log_num_u = sfar_gamma_sl::log_add_exp(log_num_u, log_term + log_Z);

        // E[exp(-U) | epsilon].
        log_num_te = sfar_gamma_sl::log_add_exp(log_num_te, log_term - Z);

        // E[exp(U) | epsilon].
        log_num_recip = sfar_gamma_sl::log_add_exp(log_num_recip, log_term + Z);
      }
    }

    // ========================================================================
    // Invalid simulation row
    // ========================================================================

    if (bad_simulation || !accumulator.valid()) {

      ll[i] = fail_ll;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = fail_grad;
      }

      continue;
    }

    // ========================================================================
    // Simulated log H
    // log H_i =
    //   log sum_r exp(log_term_r)
    //   -
    //   log R
    // ========================================================================

    const double log_H = accumulator.log_sum() - log_Nsim;

    // Equivalent:
    // const double log_H =
    //     accumulator.log_mean(Nsim);

    // ========================================================================
    // Observation log-likelihood
    // ========================================================================

    double lli = -0.5 * P * Wu - R::lgammafn(P) + 0.5 * sigma2_v_over_sigma2_u +
                 S * epsilon * inv_sigma_u + log_tail + log_H;

    if (!std::isfinite(lli)) {

      ll[i] = fail_ll;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = fail_grad;
      }

      continue;
    }

    // ========================================================================
    // Optional conditional inefficiency and efficiency measures
    // The simulated posterior weights are proportional to
    //   Z_ir^(P - 1).
    // Hence all conditional expectations are ratios to the same denominator
    // already used by the likelihood simulation.
    // This block is evaluated HERE, immediately after lli has been validated
    // and before the scores are assembled, because it reads none of them: it
    // needs only the accumulator, the three efficiency numerators, P, alpha and
    // sigma_v, all of which exist by this point.
    // Its only caller, cgammanormeffSL, never inspects the gradient, so leaving
    // the block below the score-validity check let a non-finite score silently
    // NA-ify u, m, teJLMS, teBC, teBC_reciprocal and teMO on a row whose
    // likelihood and posterior were both perfectly good.
    // ========================================================================

    if (return_efficiency) {

      const double log_den = accumulator.log_sum();

      if (std::isfinite(log_den)) {

        if (std::isfinite(log_num_u)) {

          const double ui = std::exp(log_num_u - log_den);

          if (std::isfinite(ui) && ui >= 0.0) {
            u[i] = ui;
            teJLMS[i] = std::exp(-ui);
          }
        }

        if (std::isfinite(log_num_te)) {
          teBC[i] = std::exp(log_num_te - log_den);

          if (!std::isfinite(teBC[i])) {
            teBC[i] = NA_REAL;
          }
        }

        // E[exp(U) | epsilon] is finite in theory but its floating-point
        // representation can overflow at extreme scales.
        // Preserve +Inf rather than discarding the other efficiency measures.
        if (std::isfinite(log_num_recip)) {
          teBC_reciprocal[i] = std::exp(log_num_recip - log_den);
        } else if (log_num_recip == std::numeric_limits<double>::infinity()) {
          teBC_reciprocal[i] = std::numeric_limits<double>::infinity();
        }

        const double mi = sfar_gamma_sl::conditional_mode(P, alpha, sigma_v);

        mode[i] = mi;
        teMO[i] = std::isfinite(mi) ? std::exp(-mi) : NA_REAL;
      }
    }

    // ========================================================================
    // Score contribution from log H
    // ========================================================================

    const double score_beta_H = accumulator.mean(0);

    const double score_Wu_H = accumulator.mean(1);

    const double score_Wv_H = accumulator.mean(2);

    const double score_logP_H = P * accumulator.mean(3);

    // ========================================================================
    // Complete scalar scores
    // ========================================================================

    const double score_beta = score_beta_base + score_beta_H;

    const double score_Wu = score_Wu_base + score_Wu_H;

    const double score_Wv = score_Wv_base + score_Wv_H;

    const double score_logP = score_logP_base + score_logP_H;

    if (!std::isfinite(score_beta) || !std::isfinite(score_Wu) ||
        !std::isfinite(score_Wv) || !std::isfinite(score_logP)) {

      ll[i] = fail_ll;

      for (int j = 0; j < nparm; ++j) {

        gradient(i, j) = fail_grad;
      }

      continue;
    }

    // ========================================================================
    // Apply observation weight
    // ========================================================================

    lli *= observation_weight;

    ll[i] = lli;

    // ========================================================================
    // Map scalar beta score to frontier coefficients
    // ========================================================================

    for (int j = 0; j < nXvar; ++j) {

      gradient(i, idx_beta + j) = observation_weight * Xvar(i, j) * score_beta;
    }

    // ========================================================================
    // Map Wu score to inefficiency-scale coefficients
    // ========================================================================

    for (int j = 0; j < nuZUvar; ++j) {

      gradient(i, idx_delta + j) = observation_weight * uHvar(i, j) * score_Wu;
    }

    // ========================================================================
    // Map Wv score to noise-scale coefficients
    // ========================================================================

    for (int j = 0; j < nvZVvar; ++j) {

      gradient(i, idx_phi + j) = observation_weight * vHvar(i, j) * score_Wv;
    }

    // ========================================================================
    // Gamma log-shape score
    // ========================================================================

    gradient(i, idx_logP) = observation_weight * score_logP;
  }

  // ==========================================================================
  // Return
  // ==========================================================================

  Rcpp::List out = Rcpp::List::create(Rcpp::Named("ll") = ll,
                                      Rcpp::Named("gradient") = gradient);

  if (return_efficiency) {
    out["u"] = u;
    out["m"] = mode;
    out["teJLMS"] = teJLMS;
    out["teBC"] = teBC;
    out["teBC_reciprocal"] = teBC_reciprocal;
    out["teMO"] = teMO;
  }

  return out;
}
