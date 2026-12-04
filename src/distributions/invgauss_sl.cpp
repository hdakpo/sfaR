////////////////////////////////////////////////////////////////////////////////
//
// Inverse Gaussian normal-noise streaming likelihood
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
// f_U(u) = sqrt(kappa*sigma_u/(2*pi*u^3)) *
// exp(-kappa*(u - sigma_u)^2/(2*sigma_u*u)).
// Parameters satisfy sigma_u > 0 and kappa > 0.
// The conventional inverse Gaussian has mean mu_IG = sigma_u and
// shape lambda_IG = kappa*sigma_u.
// sigma_u is the mean of U, rather than its standard deviation.

// Moments and special cases ----------
// E[U] = sigma_u.
// Var(U) = sigma_u^2/kappa.
// All real-order raw moments exist for finite positive parameters.

// Links and parameter order ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// Parameter order: beta, delta, phi, log_kappa.
// kappa = exp(log_kappa).
// Shape parameters are common across observations.

// Simulation and derivatives ----------
// For T ~ Gamma(shape = 1/2, rate = 1), let eta = acosh(1 + T/kappa).
// The images sigma_u*exp(-eta) and sigma_u*exp(eta) have weights
// logistic(eta) and logistic(-eta).
// Both branches enter the simulated sum, integrating the branch choice.
// The Gamma(1/2) draws are parameter free.

// Streaming contract ----------
// Fixed uniform/QMC streams make the finite simulated objective reproducible.
// Contributions are accumulated with log-sum-exp without an N-by-Nsim draw
// matrix.
// Observation weights multiply log likelihoods and score rows.
// Positive shape parameters are supplied on their natural-log coordinates.
// The mathematical domain is stated above and numerical shape bounds still
// apply.
// Scores follow this file's proposal or transformation at the fixed draws.

// R convention: R/sfacross-invgauss.R.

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



















namespace sfar_invgauss_sl {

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

inline double log_pi_minus(double eta) {
  // log logistic(eta), eta >= 0.
  return -std::log1p(std::exp(-eta));
}

inline double log_pi_plus(double eta) {
  // log logistic(-eta), written without exp(+eta).
  return -eta - std::log1p(std::exp(-eta));
}

// --------------------------------------------------------------------------
// Conditional posterior mode.
// Up to an additive constant,
//   l(u) = -3/2 log u
//          - kappa/2 * [u/sigma_u + sigma_u/u - 2]
//          - 1/2 [(epsilon + S u)/sigma_v]^2.
// The density tends to zero at both boundaries.
// Global optimization is done on log(u), using a broad deterministic grid
// followed by golden-section refinement of the best grid neighborhood.
// --------------------------------------------------------------------------

inline double conditional_mode(double kappa, double sigma_u, double sigma_v,
                               double epsilon, double S) {
  return sfar_extended_modes::polynomial_mode(kappa, sigma_u, sigma_v, epsilon,
                                              S, false);
}

} // namespace sfar_invgauss_sl

// Streaming Inverse-Gaussian-Normal SL engine
// Computes the Rao-Blackwellized simulated likelihood, analytical
// observation-level score, and optionally conditional inefficiency and
// efficiency measures using the same deterministic simulation stream.
Rcpp::List sfa_native::cinvgaussnormlikeSL_stream_cpp(
    Rcpp::NumericVector parm, Rcpp::NumericMatrix Xvar,
    Rcpp::NumericMatrix uHvar, Rcpp::NumericMatrix vHvar,
    Rcpp::NumericVector Yvar, double S, Rcpp::NumericVector wHvar, int nXvar,
    int nuZUvar, int nvZVvar, int Nsim, std::string simType, int seed,
    int prime, int burn, int leap, double logShape_min, double logShape_max,
    bool return_efficiency) {

  using sfar_invgauss_sl::conditional_mode;
  using sfar_invgauss_sl::log_add_exp;
  using sfar_invgauss_sl::log_pi_minus;
  using sfar_invgauss_sl::log_pi_plus;

  const int N = Yvar.size();
  const int nparm = parm.size();
  const int expected_nparm = nXvar + nuZUvar + nvZVvar + 1;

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

  for (int i = 0; i < N; ++i) {
    if (!std::isfinite(wHvar[i]) || wHvar[i] < 0.0)
      Rcpp::stop("'wHvar' must contain finite nonnegative weights.");
  }

  const int idx_beta = 0;
  const int idx_delta = nXvar;
  const int idx_phi = nXvar + nuZUvar;
  const int idx_log_kappa = nXvar + nuZUvar + nvZVvar;

  const double log_kappa = parm[idx_log_kappa];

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

  if (!std::isfinite(log_kappa) || log_kappa <= logShape_min ||
      log_kappa >= logShape_max) {
    return invalid_all();
  }

  const double kappa = std::exp(log_kappa);
  if (!std::isfinite(kappa) || kappa <= 0.0)
    return invalid_all();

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

  const double log_Nsim = std::log(static_cast<double>(Nsim));
  const double log_two_pi = std::log(2.0 * std::acos(-1.0));
  const double neg_inf = -std::numeric_limits<double>::infinity();
  const double log_double_max = std::log(std::numeric_limits<double>::max());
  const double log_double_min = std::log(std::numeric_limits<double>::min());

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

  for (int i = 0; i < N; ++i) {
    if (i > 0 && i % 25 == 0)
      Rcpp::checkUserInterrupt();

    const double observation_weight = wHvar[i];

    if (observation_weight == 0.0 && !return_efficiency) {
      ll[i] = 0.0;
      for (int j = 0; j < nparm; ++j)
        gradient(i, j) = 0.0;
      continue;
    }

    const bool need_likelihood_score = observation_weight != 0.0;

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

    sfar_sl::LogWeightedAccumulator accumulator(4);
    std::vector<double> statistics(4, 0.0);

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

      const double z = R::qnorm(0.5 * (1.0 + H), 0.0, 1.0, true, false);
      const double t = 0.5 * z * z;

      if (!std::isfinite(t) || t < 0.0) {
        bad_simulation = true;
        break;
      }

      const double c = t / kappa;
      const double eta = 2.0 * std::asinh(std::sqrt(c / 2.0));
      const double h = std::sqrt(c / (c + 2.0));

      if (!std::isfinite(c) || !std::isfinite(eta) || !std::isfinite(h)) {
        bad_simulation = true;
        break;
      }

      const double log_pim = log_pi_minus(eta);
      const double log_pip = log_pi_plus(eta);
      const double pim = std::exp(log_pim);
      const double pip = std::exp(log_pip);

      const double log_sigma_u = 0.5 * Wu;
      const double log_um = log_sigma_u - eta;
      const double log_up = log_sigma_u + eta;

      double um = 0.0;
      double up = std::numeric_limits<double>::infinity();

      if (log_um > log_double_min)
        um = std::exp(log_um);

      if (log_up < log_double_max)
        up = std::exp(log_up);

      // --------------------------------------------------------------------
      // Lower branch
      // --------------------------------------------------------------------

      double log_bm = neg_inf;
      double score_index_m = 0.0;
      double score_Wu_m = 0.0;
      double score_Wv_m = 0.0;
      double score_k_m = 0.0;

      if (std::isfinite(um) && um >= 0.0) {
        const double comp = epsilon + S * um;
        const double r2 = comp * comp * inv_sigma_v2;

        if (std::isfinite(comp) && std::isfinite(r2)) {
          log_bm = log_pim - 0.5 * r2;
          const double common = S * um * comp * inv_sigma_v2;

          score_index_m = comp * inv_sigma_v2;
          score_Wu_m = -0.5 * common;
          score_Wv_m = 0.5 * r2;
          score_k_m = -h * (pip + common);

          if (return_efficiency) {
            if (um > 0.0)
              log_num_u = log_add_exp(log_num_u, log_bm + std::log(um));

            log_num_te = log_add_exp(log_num_te, log_bm - um);

            const double sigma_v2 = sigma_v * sigma_v;
            const double center = sigma_v2 - S * epsilon;
            const double zr = (um - center) / sigma_v;

            if (std::isfinite(sigma_v2) && std::isfinite(zr)) {
              const double lr =
                  log_pim + 0.5 * sigma_v2 - S * epsilon - 0.5 * zr * zr;
              log_num_recip = log_add_exp(log_num_recip, lr);
            }
          }
        }
      }

      // --------------------------------------------------------------------
      // Upper branch
      // --------------------------------------------------------------------

      double log_bp = neg_inf;
      double score_index_p = 0.0;
      double score_Wu_p = 0.0;
      double score_Wv_p = 0.0;
      double score_k_p = 0.0;

      if (std::isfinite(up) && up >= 0.0) {
        const double comp = epsilon + S * up;
        const double r2 = comp * comp * inv_sigma_v2;

        if (std::isfinite(comp) && std::isfinite(r2)) {
          log_bp = log_pip - 0.5 * r2;
          const double common = S * up * comp * inv_sigma_v2;

          score_index_p = comp * inv_sigma_v2;
          score_Wu_p = -0.5 * common;
          score_Wv_p = 0.5 * r2;
          score_k_p = h * (pim + common);

          if (return_efficiency) {
            if (up > 0.0)
              log_num_u = log_add_exp(log_num_u, log_bp + std::log(up));

            log_num_te = log_add_exp(log_num_te, log_bp - up);

            const double sigma_v2 = sigma_v * sigma_v;
            const double center = sigma_v2 - S * epsilon;
            const double zr = (up - center) / sigma_v;

            if (std::isfinite(sigma_v2) && std::isfinite(zr)) {
              const double lr =
                  log_pip + 0.5 * sigma_v2 - S * epsilon - 0.5 * zr * zr;
              log_num_recip = log_add_exp(log_num_recip, lr);
            }
          }
        }
      }

      const double log_k = log_add_exp(log_bm, log_bp);

      if (log_k == neg_inf)
        continue;

      if (!std::isfinite(log_k)) {
        bad_simulation = true;
        break;
      }

      const double wm = (log_bm == neg_inf) ? 0.0 : std::exp(log_bm - log_k);
      const double wp = (log_bp == neg_inf) ? 0.0 : std::exp(log_bp - log_k);

      statistics[0] = wm * score_index_m + wp * score_index_p;
      statistics[1] = wm * score_Wu_m + wp * score_Wu_p;
      statistics[2] = wm * score_Wv_m + wp * score_Wv_p;
      statistics[3] = wm * score_k_m + wp * score_k_p;

      if (need_likelihood_score) {
        for (int j = 0; j < 4; ++j) {
          if (!std::isfinite(statistics[j])) {
            bad_simulation = true;
            break;
          }
        }

        if (bad_simulation)
          break;
      } else {
        std::fill(statistics.begin(), statistics.end(), 0.0);
      }

      accumulator.add(log_k, statistics);
    }

    if (bad_simulation || !accumulator.valid()) {
      invalidate_row(i);
      continue;
    }

    const double log_sum = accumulator.log_sum();

    if (return_efficiency) {
      if (log_num_u != neg_inf && std::isfinite(log_num_u)) {
        u_cond[i] = std::exp(log_num_u - log_sum);
        te_jlms[i] = std::isfinite(u_cond[i]) ? std::exp(-u_cond[i]) : NA_REAL;
      }

      if (log_num_te != neg_inf && std::isfinite(log_num_te))
        te_bc[i] = std::exp(log_num_te - log_sum);

      if (log_num_recip != neg_inf) {
        const double lr = log_num_recip - log_sum;
        if (std::isfinite(lr))
          te_bc_reciprocal[i] = std::exp(lr);
        else if (lr == std::numeric_limits<double>::infinity())
          te_bc_reciprocal[i] = std::numeric_limits<double>::infinity();
      }

      mode_cond[i] = conditional_mode(kappa, sigma_u, sigma_v, epsilon, S);
      if (std::isfinite(mode_cond[i]))
        te_mode[i] = std::exp(-mode_cond[i]);
    }

    if (!need_likelihood_score) {
      ll[i] = 0.0;
      for (int j = 0; j < nparm; ++j)
        gradient(i, j) = 0.0;
      continue;
    }

    double lli = -0.5 * Wv - 0.5 * log_two_pi - log_Nsim + log_sum;

    const double score_beta = accumulator.mean(0);
    const double score_Wu = accumulator.mean(1);
    const double score_Wv = -0.5 + accumulator.mean(2);
    const double score_log_kappa = accumulator.mean(3);

    if (!std::isfinite(lli) || !std::isfinite(score_beta) ||
        !std::isfinite(score_Wu) || !std::isfinite(score_Wv) ||
        !std::isfinite(score_log_kappa)) {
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

    gradient(i, idx_log_kappa) = observation_weight * score_log_kappa;
  }

  return make_result();
}
