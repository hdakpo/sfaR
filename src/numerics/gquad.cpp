////////////////////////////////////////////////////////////////////////////////
//
// Native Gaussian and double-exponential quadrature generators
//
////////////////////////////////////////////////////////////////////////////////

// Rule interfaces ----------
// Provide reusable node/weight rules rather than stochastic-frontier densities.
// Gaussian rules identify their raw or normalized weight convention explicitly.
// Exp-sinh rules integrate on (0, Inf) and tanh-sinh rules on (0, 1).
// Log weights retain the transformation Jacobian.
// Distribution adapters supply the prior density or cancel its normalizer
// against
// a normalized Gamma/Beta measure as appropriate.
// Existing exported documentation below specifies each generator's return
// fields.
// The TMB Gaussian-rule derivative adapters are in TMB/gquad_tmb.hpp.

#include "../include/sfa_native.h"
#include <RcppEigen.h>

#include "gquad_internal.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace gquad_internal {

inline Rcpp::List finish_rule(std::vector<double> nodes,
                              std::vector<double> logw, bool return_log,
                              bool reduced, double cutoff,
                              Rcpp::List extra = Rcpp::List::create()) {
  if (nodes.size() != logw.size()) {
    Rcpp::stop("internal error: nodes/logw size mismatch");
  }
  if (!(cutoff >= 0.0) || !std::isfinite(cutoff)) {
    Rcpp::stop("cutoff must be finite and nonnegative");
  }

  if (reduced && !logw.empty()) {
    const double maxlogw = *std::max_element(logw.begin(), logw.end());
    std::vector<double> xn, lw;
    xn.reserve(nodes.size());
    lw.reserve(logw.size());

    for (size_t i = 0; i < nodes.size(); ++i) {
      if (logw[i] >= maxlogw - cutoff) {
        xn.push_back(nodes[i]);
        lw.push_back(logw[i]);
      }
    }

    nodes.swap(xn);
    logw.swap(lw);
  }

  Rcpp::NumericVector x(nodes.begin(), nodes.end());
  Rcpp::NumericVector lw(logw.begin(), logw.end());
  Rcpp::NumericVector w(logw.size());

  // const double log_min = std::log(std::numeric_limits<double>::min());
  const double log_max = std::log(std::numeric_limits<double>::max());

  for (size_t i = 0; i < logw.size(); ++i) {
    // exp() maps -Inf to zero and retains representable subnormal weights.
    // Avoid replacing finite log weights below log(DBL_MIN) with infinity.
    w[i] = (logw[i] < log_max) ? std::exp(logw[i]) : R_PosInf;
  }

  Rcpp::List out =
      Rcpp::List::create(Rcpp::Named("x") = x, Rcpp::Named("w") = w);

  if (return_log) {
    out["logw"] = lw;
  }

  Rcpp::CharacterVector extra_names = extra.names();
  for (R_xlen_t i = 0; i < extra.size(); ++i) {
    if (i < extra_names.size() && extra_names[i] != NA_STRING) {
      out[std::string(Rcpp::as<std::string>(extra_names[i]))] = extra[i];
    }
  }

  return out;
}

} // namespace gquad_internal

// Flexible Gauss-Hermite quadrature rule
// Compute Gauss-Hermite quadrature nodes and weights with several common
// normalizations.
// The available variants are:
// \describe{
//   \item{`"physicists"`}{Nodes and weights for
// \int f(x)\exp(-x^2)\,dx.
//   The weights sum to \eqn{\sqrt{\pi}}.}
//   \item{`"probabilists"`}{Nodes and weights for
// \int f(x)\exp(-x^2/2)\,dx.
//   The weights sum to
//   \eqn{\sqrt{2\pi}}.}
//   \item{`"normal"`}{Nodes and weights for standard-normal expectations
// E[f(Z)], where Z \sim N(0,1).
//   The weights sum to 1.}
// }
Rcpp::List sfa_native::gauss_hermite_rule(int n, std::string variant,
                                          bool return_log, bool reduced,
                                          double cutoff) {
  using namespace gquad_internal;
  validate_n(n);

  std::vector<double> D, E, Z;
  build_hermite_tridiag(n, D, E);
  solve_tridiag_eig(n, D, E, Z);

  std::vector<double> nodes(n);
  std::vector<double> logw =
      eigen_first_component_logw(n, Z, 0.5 * std::log(M_PI));

  if (variant == "physicists" || variant == "raw") {
    nodes = D; // Integral f(x) exp(-x^2) dx.
    normalize_log_weights(logw, 0.5 * std::log(M_PI));
  } else if (variant == "probabilists") {
    for (int i = 0; i < n; ++i)
      nodes[i] = M_SQRT2 * D[i];
    const double shift = 0.5 * std::log(2.0);
    for (double &v : logw)
      v += shift; // Integral f(x) exp(-x^2/2) dx.
    normalize_log_weights(logw, 0.5 * std::log(2.0 * M_PI));
  } else if (variant == "normal") {
    for (int i = 0; i < n; ++i)
      nodes[i] = M_SQRT2 * D[i];
    for (double &v : logw)
      v -= 0.5 * std::log(M_PI); // Expectation under N(0,1).
    normalize_log_weights(logw, 0.0);
  } else {
    Rcpp::stop("unknown Hermite variant; "
      "use 'physicists', 'probabilists', or "
               "'normal'");
  }

  return finish_rule(nodes, logw, return_log, reduced, cutoff,
                     Rcpp::List::create(Rcpp::Named("variant") = variant));
}

// Gauss-Hermite quadrature nodes and weights
// Compute nodes and weights for Gauss-Hermite quadrature using the Golub-Welsch
// eigenvalue method.
// This function preserves the historical/simple interface and returns the
// physicists' Gauss-Hermite rule for integrals of the form
// \deqn{\int_{-\infty}^{\infty} f(x) \exp(-x^2)\,dx.}
// For standardized normal expectations, use [gauss_hermite_rule()] with
// `variant = "normal"`.
// Backward-compatible wrapper for physicists' Gauss-Hermite: integral f(x)
// exp(-x^2) dx.
Rcpp::List sfa_native::gauss_hermite(int n) {
  return sfa_native::gauss_hermite_rule(n, "physicists", false, false, 745.0);
}

// Flexible generalized Gauss-Laguerre quadrature rule
// Compute generalized Gauss-Laguerre quadrature nodes and weights with optional
// normalization and log-weight output.
// The unnormalized rule approximates
// \int_0^\infty f(x) x^\alpha \exp(-x)\,dx.
// If `normalized = TRUE`, the weights are divided by
// \Gamma(\alpha + 1), so that the rule approximates expectation with
// respect to a Gamma distribution with shape `alpha + 1` and rate 1.
Rcpp::List sfa_native::gauss_laguerre_rule(int n, double alpha, bool normalized,
                                           bool return_log, bool reduced,
                                           double cutoff) {
  using namespace gquad_internal;
  validate_n(n);

  std::vector<double> D, E, Z;
  build_laguerre_tridiag(n, alpha, D, E);
  solve_tridiag_eig(n, D, E, Z);

  const double log_mu0 = normalized ? 0.0 : std::lgamma(alpha + 1.0);
  std::vector<double> logw =
      eigen_first_component_logw(n, Z, std::lgamma(alpha + 1.0));
  if (normalized) {
    for (double &v : logw)
      v -= std::lgamma(alpha + 1.0);
    normalize_log_weights(logw, 0.0);
  }

  return finish_rule(D, logw, return_log, reduced, cutoff,
                     Rcpp::List::create(Rcpp::Named("alpha") = alpha,
                                        Rcpp::Named("normalized") = normalized,
                                        Rcpp::Named("log_mu0") = log_mu0));
}

// Generalized Gauss-Laguerre quadrature nodes and weights
// Compute nodes and weights for generalized Gauss-Laguerre quadrature using the
// Golub-Welsch eigenvalue method.
// The returned rule approximates
// \int_0^\infty f(x) x^\alpha \exp(-x)\,dx.
// Backward-compatible wrapper for standard Gauss-Laguerre: integral f(x)
// x^alpha exp(-x) dx.
Rcpp::List sfa_native::gauss_laguerre(int n, double alpha) {
  return sfa_native::gauss_laguerre_rule(n, alpha, false, false, false, 745.0);
}

// Generalized Gauss-Laguerre quadrature with alpha derivatives
// Compute generalized Gauss-Laguerre quadrature nodes and unnormalized weights
// together with their analytical derivatives with respect to the Laguerre shape
// parameter alpha.
// The quadrature rule approximates
// \int_0^\infty f(x) x^\alpha \exp(-x)\,dx.
// The derivatives are obtained from first-order perturbation theory for the
// symmetric Jacobi matrix.
// Node derivatives use the Hellmann-Feynman theorem.
// In addition to the full derivative of the unnormalized weights,
// `dw_centered_dalpha` contains
// \deqn{
//   \frac{dw_q}{d\alpha}
//   - \psi(\alpha+1) w_q,
// }
// computed directly rather than by subtraction.
// This is useful when the Gamma normalization cancels analytically, as in the
// gamma-normal likelihood.
Rcpp::List sfa_native::gauss_laguerre_deriv(int n, double alpha) {
  using namespace gquad_internal;

  validate_n(n);

  if (!(alpha > -1.0) || !std::isfinite(alpha)) {
    Rcpp::stop("alpha must be finite and > -1");
  }

  // ------------------------------------------------------------
  // Jacobi matrix and eigendecomposition
  // D contains the nodes after solve_tridiag_eig().
  // Z is column-major:
  //   Z[row + col * n]
  // ------------------------------------------------------------

  std::vector<double> D, E, Z;

  build_laguerre_tridiag(n, alpha, D, E);

  solve_tridiag_eig(n, D, E, Z);

  // Convenience accessor for eigenvector matrix.
  auto Vij = [&Z, n](int row, int col) -> double {
    return Z[static_cast<size_t>(row) +
             static_cast<size_t>(col) * static_cast<size_t>(n)];
  };

  // ------------------------------------------------------------
  // dJ / d alpha
  // Diagonal derivatives are 1.
  // Off-diagonal:
  //   d/dalpha sqrt(k(k + alpha))
  //     = 1/2 sqrt(k / (k + alpha)),
  // where k = 1,...,n-1.
  // ------------------------------------------------------------

  std::vector<double> dE(std::max(1, n - 1), 0.0);

  for (int k = 0; k < n - 1; ++k) {

    const double kk = static_cast<double>(k) + 1.0;

    dE[k] = 0.5 * std::sqrt(kk / (kk + alpha));
  }

  // ------------------------------------------------------------
  // Node derivatives
  // Hellmann-Feynman:
  //   dx_i/dalpha =
  //     v_i' (dJ/dalpha) v_i
  //   = 1
  //     + 2 sum_k dE_k
  //         v_{k,i} v_{k+1,i}.
  // ------------------------------------------------------------

  std::vector<double> dx_dalpha(n, 1.0);

  for (int i = 0; i < n; ++i) {

    double value = 1.0;

    for (int k = 0; k < n - 1; ++k) {

      value += 2.0 * dE[k] * Vij(k, i) * Vij(k + 1, i);
    }

    dx_dalpha[i] = value;
  }

  // ------------------------------------------------------------
  // First component of eigenvector derivatives
  // We only need dV[1,i]/dalpha for the weight derivatives:
  //   dv_i/dalpha =
  //     sum_{j != i}
  //       v_j *
  //       [v_j' J' v_i] /
  //       [x_i - x_j].
  // Rather than constructing the full dV matrix, compute only its first row.
  // ------------------------------------------------------------

  std::vector<double> dV1_dalpha(n, 0.0);

  for (int i = 0; i < n; ++i) {

    double dv1 = 0.0;

    for (int j = 0; j < n; ++j) {

      if (j == i) {
        continue;
      }

      // --------------------------------------------------------
      // B_ji = v_j' (dJ/dalpha) v_i
      // dJ_diag/dalpha is the identity, so its contribution is
      // v_j' v_i = 0 exactly for j != i.
      // Only the off-diagonal
      // part is retained.
      // --------------------------------------------------------

      double Bij = 0.0;

      // --------------------------------------------------------
      // Off-diagonal contribution.
      // --------------------------------------------------------

      for (int k = 0; k < n - 1; ++k) {

        Bij += dE[k] * (Vij(k, j) * Vij(k + 1, i) + Vij(k + 1, j) * Vij(k, i));
      }

      const double gap = D[i] - D[j];

      dv1 += Vij(0, j) * Bij / gap;
    }

    dV1_dalpha[i] = dv1;
  }

  // ------------------------------------------------------------
  // First eigenvector components
  // Before normalization:
  //   p_i = V[1,i]^2
  // In exact arithmetic sum(p_i) = 1.
  // Normalize explicitly so the returned quadrature weights have exactly the
  // same normalization convention as the existing
  // gauss_laguerre_rule().
  // ------------------------------------------------------------

  std::vector<double> p_raw(n, 0.0);

  std::vector<double> dp_raw(n, 0.0);

  double sum_p = 0.0;
  double sum_dp = 0.0;

  for (int i = 0; i < n; ++i) {

    const double v1 = Vij(0, i);

    p_raw[i] = v1 * v1;

    dp_raw[i] = 2.0 * v1 * dV1_dalpha[i];

    sum_p += p_raw[i];

    sum_dp += dp_raw[i];
  }

  if (!(sum_p > 0.0) || !std::isfinite(sum_p)) {
    Rcpp::stop("Invalid eigenvector normalization in Laguerre rule.");
  }

  // ------------------------------------------------------------
  // Normalized p_i and dp_i/dalpha
  //   p_i = p_raw_i / sum_p
  // This also differentiates the tiny numerical normalization correction.
  // ------------------------------------------------------------

  std::vector<double> prob(n, 0.0);

  std::vector<double> dprob_dalpha(n, 0.0);

  const double sum_p_sq = sum_p * sum_p;

  for (int i = 0; i < n; ++i) {

    prob[i] = p_raw[i] / sum_p;

    dprob_dalpha[i] = (dp_raw[i] * sum_p - p_raw[i] * sum_dp) / sum_p_sq;
  }

  // Normalised probabilities and their log-derivative, so the Laguerre rule
  // exposes the same data layout as gauss_jacobi_deriv and as the TMB atomic:
  // the likelihoods then use log_prob + dlogprob_dalpha and carry no lgamma.
  std::vector<double> log_prob(n, R_NegInf);
  std::vector<double> dlogprob_dalpha(n, 0.0);

  for (int i = 0; i < n; ++i) {
    if (prob[i] > 0.0) {
      log_prob[i] = std::log(prob[i]);
      dlogprob_dalpha[i] = dprob_dalpha[i] / prob[i];
    }
  }

  // ------------------------------------------------------------
  // Unnormalized generalized-Laguerre weights
  //   w_i =
  //     Gamma(alpha + 1) * p_i.
  // ------------------------------------------------------------

  const double log_mu0 = std::lgamma(alpha + 1.0);

  const double psi = R::digamma(alpha + 1.0);

  const double log_min = std::log(std::numeric_limits<double>::min());

  const double log_max = std::log(std::numeric_limits<double>::max());

  std::vector<double> logw(n, R_NegInf);

  std::vector<double> w(n, 0.0);

  std::vector<double> dw_dalpha(n, 0.0);

  std::vector<double> dw_centered_dalpha(n, 0.0);

  std::vector<double> sign_dw_centered(n, 0.0);

  std::vector<double> logabs_dw_centered(n, R_NegInf);

  for (int i = 0; i < n; ++i) {

    // ----------------------------------------------------------
    // Weight
    // ----------------------------------------------------------

    if (prob[i] > 0.0) {

      logw[i] = log_mu0 + std::log(prob[i]);

      if (logw[i] > log_min && logw[i] < log_max) {

        w[i] = std::exp(logw[i]);

      } else if (logw[i] >= log_max) {

        w[i] = R_PosInf;

      } else {

        w[i] = 0.0;
      }
    }

    // ----------------------------------------------------------
    // Centered weight derivative
    // Rather than evaluate
    //   dw/dalpha - psi(alpha+1) * w,
    // compute directly:
    //   Gamma(alpha+1) * dp_i/dalpha.
    // ----------------------------------------------------------

    if (dprob_dalpha[i] != 0.0) {

      const double s = (dprob_dalpha[i] > 0.0) ? 1.0 : -1.0;

      sign_dw_centered[i] = s;

      logabs_dw_centered[i] = log_mu0 + std::log(std::fabs(dprob_dalpha[i]));

      if (logabs_dw_centered[i] > log_min && logabs_dw_centered[i] < log_max) {

        dw_centered_dalpha[i] = s * std::exp(logabs_dw_centered[i]);

      } else if (logabs_dw_centered[i] >= log_max) {

        dw_centered_dalpha[i] = s * R_PosInf;

      } else {

        dw_centered_dalpha[i] = 0.0;
      }
    }

    // ----------------------------------------------------------
    // Full derivative of unnormalized weight:
    //   dw/dalpha =
    //     Gamma(alpha+1)
    //     * [
    //         psi(alpha+1) p_i
    //         + dp_i/dalpha
    //       ].
    // For the usual parameter range this is fully representable.
    // ----------------------------------------------------------

    if (log_mu0 < log_max) {

      const double mu0 = std::exp(log_mu0);

      dw_dalpha[i] = mu0 * (psi * prob[i] + dprob_dalpha[i]);

    } else {

      const double inner = psi * prob[i] + dprob_dalpha[i];

      if (inner > 0.0) {
        dw_dalpha[i] = R_PosInf;
      } else if (inner < 0.0) {
        dw_dalpha[i] = R_NegInf;
      } else {
        dw_dalpha[i] = 0.0;
      }
    }
  }

  // ------------------------------------------------------------
  // Return
  // ------------------------------------------------------------

  return Rcpp::List::create(
      Rcpp::Named("x") = Rcpp::NumericVector(D.begin(), D.end()),

      Rcpp::Named("w") = Rcpp::NumericVector(w.begin(), w.end()),

      Rcpp::Named("logw") = Rcpp::NumericVector(logw.begin(), logw.end()),

      Rcpp::Named("dx_dalpha") =
          Rcpp::NumericVector(dx_dalpha.begin(), dx_dalpha.end()),

      Rcpp::Named("dw_dalpha") =
          Rcpp::NumericVector(dw_dalpha.begin(), dw_dalpha.end()),

      Rcpp::Named("dw_centered_dalpha") = Rcpp::NumericVector(
          dw_centered_dalpha.begin(), dw_centered_dalpha.end()),

      Rcpp::Named("sign_dw_centered") =
          Rcpp::NumericVector(sign_dw_centered.begin(), sign_dw_centered.end()),

      Rcpp::Named("logabs_dw_centered") = Rcpp::NumericVector(
          logabs_dw_centered.begin(), logabs_dw_centered.end()),

      Rcpp::Named("alpha") = alpha,
      Rcpp::Named("prob") = Rcpp::NumericVector(prob.begin(), prob.end()),
      Rcpp::Named("log_prob") =
          Rcpp::NumericVector(log_prob.begin(), log_prob.end()),
      Rcpp::Named("dprob_dalpha") =
          Rcpp::NumericVector(dprob_dalpha.begin(), dprob_dalpha.end()),
      Rcpp::Named("dlogprob_dalpha") =
          Rcpp::NumericVector(dlogprob_dalpha.begin(), dlogprob_dalpha.end()));
}

// Flexible Gauss-Jacobi quadrature rule
// Compute Gauss-Jacobi quadrature nodes and weights on `[-1, 1]`, with optional
// normalization and log-weight output.
// The unnormalized rule approximates
// \deqn{\int_{-1}^{1} f(x) (1-x)^\alpha (1+x)^\beta\,dx.}
// If `normalized = TRUE`, the weights are divided by the integral of the
// Jacobi weight function, so that they sum to 1.
Rcpp::List sfa_native::gauss_jacobi_rule(int n, double alpha, double beta,
                                         bool normalized, bool return_log,
                                         bool reduced, double cutoff) {
  using namespace gquad_internal;
  validate_n(n);

  std::vector<double> D, E, Z;
  build_jacobi_tridiag(n, alpha, beta, D, E);
  solve_tridiag_eig(n, D, E, Z);

  const double log_mu0_standard =
      (alpha + beta + 1.0) * std::log(2.0) + std::lgamma(alpha + 1.0) +
      std::lgamma(beta + 1.0) - std::lgamma(alpha + beta + 2.0);

  std::vector<double> logw = eigen_first_component_logw(n, Z, log_mu0_standard);

  double log_mu0 = log_mu0_standard;
  if (normalized) {
    for (double &v : logw)
      v -= log_mu0_standard;
    log_mu0 = 0.0;
    normalize_log_weights(logw, 0.0);
  }

  return finish_rule(D, logw, return_log, reduced, cutoff,
                     Rcpp::List::create(Rcpp::Named("alpha") = alpha,
                                        Rcpp::Named("beta") = beta,
                                        Rcpp::Named("normalized") = normalized,
                                        Rcpp::Named("log_mu0") = log_mu0));
}

// Gauss-Jacobi quadrature nodes and weights
// Compute nodes and weights for Gauss-Jacobi quadrature on `[-1, 1]` using the
// Golub-Welsch eigenvalue method.
// The returned rule approximates
// \deqn{\int_{-1}^{1} f(x) (1-x)^\alpha (1+x)^\beta\,dx.}
// Backward-compatible wrapper for standard Gauss-Jacobi:
// integral_{-1}^{1} f(x) (1-x)^alpha (1+x)^beta dx.
Rcpp::List sfa_native::gauss_jacobi(int n, double alpha, double beta) {
  return sfa_native::gauss_jacobi_rule(n, alpha, beta, false, false, false,
                                       745.0);
}

// Gauss-Jacobi quadrature with alpha and beta derivatives
// Compute Gauss-Jacobi nodes and unnormalized weights together with analytical
// derivatives with respect to both Jacobi parameters.
// The quadrature rule approximates
// \deqn{\int_{-1}^{1} f(x)(1-x)^\alpha(1+x)^\beta\,dx.}
// The nodes are eigenvalues of the symmetric Jacobi matrix.
// Their derivatives follow from the Hellmann-Feynman theorem.
// Weight derivatives use first-order eigenvector perturbation.
// In addition to derivatives of the unnormalized weights, this function returns
// the normalized probabilities
// \deqn{p_q = w_q / \mu_0 = V_{1q}^2,}
// and their derivatives.
// These normalized quantities are especially useful for beta-type expectations,
// because
// \deqn{\mu_0 = 2^{\alpha+\beta+1}
//       B(\alpha+1,\beta+1)}
// cancels from the likelihood.
Rcpp::List sfa_native::gauss_jacobi_deriv(int n, double alpha, double beta) {
  using namespace gquad_internal;

  validate_n(n);

  if (!(alpha > -1.0) || !std::isfinite(alpha)) {
    Rcpp::stop("alpha must be finite and > -1");
  }
  if (!(beta > -1.0) || !std::isfinite(beta)) {
    Rcpp::stop("beta must be finite and > -1");
  }

  // ------------------------------------------------------------------------
  // Jacobi eigensystem
  // ------------------------------------------------------------------------

  std::vector<double> D, E, Z;
  build_jacobi_tridiag(n, alpha, beta, D, E);

  // Save the Jacobi off-diagonal before the eigenvalue solve.
  // LAPACK overwrites D and E, while the weight derivatives need the original E
  // in dE = 0.5 * E * dlogB.
  const std::vector<double> B = E;

  solve_tridiag_eig(n, D, E, Z);

  auto Vij = [&Z, n](int row, int col) -> double {
    return Z[static_cast<size_t>(row) +
             static_cast<size_t>(col) * static_cast<size_t>(n)];
  };

  const double ab = alpha + beta;

  // ------------------------------------------------------------------------
  // Derivatives of the Jacobi matrix diagonal
  // ------------------------------------------------------------------------

  std::vector<double> dD_dalpha(n, 0.0);
  std::vector<double> dD_dbeta(n, 0.0);

  dD_dalpha[0] = -2.0 * (beta + 1.0) / ((ab + 2.0) * (ab + 2.0));
  dD_dbeta[0] = 2.0 * (alpha + 1.0) / ((ab + 2.0) * (ab + 2.0));

  for (int k = 1; k < n; ++k) {
    const double kk = static_cast<double>(k);
    const double c = 2.0 * kk + ab;
    const double den = c * (c + 2.0);
    const double num = beta * beta - alpha * alpha;
    const double dden = 2.0 * (c + 1.0);

    dD_dalpha[k] = (-2.0 * alpha * den - num * dden) / (den * den);
    dD_dbeta[k] = (2.0 * beta * den - num * dden) / (den * den);
  }

  // ------------------------------------------------------------------------
  // Derivatives of the Jacobi matrix off-diagonal
  // E_k = sqrt(B_k), k = 0,...,n-2.
  // For k = 0 we always use the algebraically simplified expression, which
  // removes the removable singularity at alpha + beta = -1.
  // ------------------------------------------------------------------------

  std::vector<double> dE_dalpha(std::max(1, n - 1), 0.0);
  std::vector<double> dE_dbeta(std::max(1, n - 1), 0.0);

  for (int k = 0; k < n - 1; ++k) {
    const double Ek = B[k];

    if (!(Ek > 0.0) || !std::isfinite(Ek)) {
      Rcpp::stop("Invalid Jacobi off-diagonal in derivative calculation.");
    }

    double dlogB_da;
    double dlogB_db;

    if (k == 0) {
      // B_0 = 4(alpha+1)(beta+1) /
      //       [(alpha+beta+2)^2(alpha+beta+3)].
      dlogB_da = 1.0 / (alpha + 1.0) - 2.0 / (ab + 2.0) - 1.0 / (ab + 3.0);
      dlogB_db = 1.0 / (beta + 1.0) - 2.0 / (ab + 2.0) - 1.0 / (ab + 3.0);
    } else {
      const double kk = static_cast<double>(k);
      const double kp1 = kk + 1.0;
      const double den1 = 2.0 * kk + ab + 1.0;
      const double den2 = 2.0 * kk + ab + 2.0;
      const double den3 = 2.0 * kk + ab + 3.0;
      const double common = 1.0 / den1 + 2.0 / den2 + 1.0 / den3;

      dlogB_da = 1.0 / (kp1 + alpha) + 1.0 / (kp1 + ab) - common;
      dlogB_db = 1.0 / (kp1 + beta) + 1.0 / (kp1 + ab) - common;
    }

    dE_dalpha[k] = 0.5 * Ek * dlogB_da;
    dE_dbeta[k] = 0.5 * Ek * dlogB_db;
  }

  // ------------------------------------------------------------------------
  // Contract dJ with two eigenvectors.
  // ------------------------------------------------------------------------

  auto bilinear = [&](int left, int right, const std::vector<double> &dD,
                      const std::vector<double> &dE) -> double {
    double out = 0.0;

    for (int r = 0; r < n; ++r) {
      out += dD[r] * Vij(r, left) * Vij(r, right);
    }

    for (int k = 0; k < n - 1; ++k) {
      out += dE[k] * (Vij(k, left) * Vij(k + 1, right) +
                      Vij(k + 1, left) * Vij(k, right));
    }

    return out;
  };

  // ------------------------------------------------------------------------
  // Node derivatives: Hellmann-Feynman
  // ------------------------------------------------------------------------

  std::vector<double> dx_dalpha(n, 0.0);
  std::vector<double> dx_dbeta(n, 0.0);

  for (int i = 0; i < n; ++i) {
    dx_dalpha[i] = bilinear(i, i, dD_dalpha, dE_dalpha);
    dx_dbeta[i] = bilinear(i, i, dD_dbeta, dE_dbeta);
  }

  // ------------------------------------------------------------------------
  // Derivatives of first eigenvector components
  // ------------------------------------------------------------------------

  auto first_component_derivative = [&](int i, const std::vector<double> &dD,
                                        const std::vector<double> &dE) {
    double out = 0.0;

    for (int j = 0; j < n; ++j) {
      if (j == i) {
        continue;
      }

      const double gap = D[i] - D[j];
      const double Bji = bilinear(j, i, dD, dE);
      out += Vij(0, j) * Bji / gap;
    }

    return out;
  };

  std::vector<double> dV1_dalpha(n, 0.0);
  std::vector<double> dV1_dbeta(n, 0.0);

  for (int i = 0; i < n; ++i) {
    dV1_dalpha[i] = first_component_derivative(i, dD_dalpha, dE_dalpha);
    dV1_dbeta[i] = first_component_derivative(i, dD_dbeta, dE_dbeta);
  }

  // ------------------------------------------------------------------------
  // Normalized probabilities p_i = V(0,i)^2 / sum_j V(0,j)^2.
  // Normalize explicitly to match gauss_jacobi_rule(normalized = TRUE).
  // ------------------------------------------------------------------------

  std::vector<double> p_raw(n, 0.0);
  std::vector<double> dp_raw_dalpha(n, 0.0);
  std::vector<double> dp_raw_dbeta(n, 0.0);

  double sum_p = 0.0;
  double sum_dp_da = 0.0;
  double sum_dp_db = 0.0;

  for (int i = 0; i < n; ++i) {
    const double v1 = Vij(0, i);
    p_raw[i] = v1 * v1;
    dp_raw_dalpha[i] = 2.0 * v1 * dV1_dalpha[i];
    dp_raw_dbeta[i] = 2.0 * v1 * dV1_dbeta[i];

    sum_p += p_raw[i];
    sum_dp_da += dp_raw_dalpha[i];
    sum_dp_db += dp_raw_dbeta[i];
  }

  if (!(sum_p > 0.0) || !std::isfinite(sum_p)) {
    Rcpp::stop("Invalid eigenvector normalization in Jacobi rule.");
  }

  const double sum_p_sq = sum_p * sum_p;

  std::vector<double> prob(n, 0.0);
  std::vector<double> log_prob(n, R_NegInf);
  std::vector<double> dprob_dalpha(n, 0.0);
  std::vector<double> dprob_dbeta(n, 0.0);
  std::vector<double> dlogprob_dalpha(n, 0.0);
  std::vector<double> dlogprob_dbeta(n, 0.0);

  for (int i = 0; i < n; ++i) {
    prob[i] = p_raw[i] / sum_p;

    dprob_dalpha[i] =
        (dp_raw_dalpha[i] * sum_p - p_raw[i] * sum_dp_da) / sum_p_sq;

    dprob_dbeta[i] =
        (dp_raw_dbeta[i] * sum_p - p_raw[i] * sum_dp_db) / sum_p_sq;

    if (prob[i] > 0.0) {
      log_prob[i] = std::log(prob[i]);
      dlogprob_dalpha[i] = dprob_dalpha[i] / prob[i];
      dlogprob_dbeta[i] = dprob_dbeta[i] / prob[i];
    }
  }

  // ------------------------------------------------------------------------
  // Unnormalized weights and derivatives.
  // ------------------------------------------------------------------------

  const double log_mu0 = (alpha + beta + 1.0) * std::log(2.0) +
                         std::lgamma(alpha + 1.0) + std::lgamma(beta + 1.0) -
                         std::lgamma(alpha + beta + 2.0);

  const double dlogmu_da =
      std::log(2.0) + R::digamma(alpha + 1.0) - R::digamma(alpha + beta + 2.0);

  const double dlogmu_db =
      std::log(2.0) + R::digamma(beta + 1.0) - R::digamma(alpha + beta + 2.0);

  const double log_min = std::log(std::numeric_limits<double>::min());
  const double log_max = std::log(std::numeric_limits<double>::max());

  std::vector<double> logw(n, R_NegInf);
  std::vector<double> w(n, 0.0);
  std::vector<double> dw_dalpha(n, 0.0);
  std::vector<double> dw_dbeta(n, 0.0);

  const bool finite_mu0 = log_mu0 < log_max;
  const double mu0 = finite_mu0 ? std::exp(log_mu0) : R_PosInf;

  for (int i = 0; i < n; ++i) {
    if (prob[i] <= 0.0) {
      continue;
    }

    logw[i] = log_mu0 + log_prob[i];

    if (logw[i] > log_min && logw[i] < log_max) {
      w[i] = std::exp(logw[i]);
    } else if (logw[i] >= log_max) {
      w[i] = R_PosInf;
    }

    if (finite_mu0) {
      dw_dalpha[i] = mu0 * (dlogmu_da * prob[i] + dprob_dalpha[i]);
      dw_dbeta[i] = mu0 * (dlogmu_db * prob[i] + dprob_dbeta[i]);
    } else {
      const double inner_a = dlogmu_da * prob[i] + dprob_dalpha[i];
      const double inner_b = dlogmu_db * prob[i] + dprob_dbeta[i];

      dw_dalpha[i] = inner_a > 0.0 ? R_PosInf : inner_a < 0.0 ? R_NegInf : 0.0;
      dw_dbeta[i] = inner_b > 0.0 ? R_PosInf : inner_b < 0.0 ? R_NegInf : 0.0;
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("x") = Rcpp::NumericVector(D.begin(), D.end()),
      Rcpp::Named("w") = Rcpp::NumericVector(w.begin(), w.end()),
      Rcpp::Named("logw") = Rcpp::NumericVector(logw.begin(), logw.end()),
      Rcpp::Named("prob") = Rcpp::NumericVector(prob.begin(), prob.end()),
      Rcpp::Named("log_prob") =
          Rcpp::NumericVector(log_prob.begin(), log_prob.end()),
      Rcpp::Named("dx_dalpha") =
          Rcpp::NumericVector(dx_dalpha.begin(), dx_dalpha.end()),
      Rcpp::Named("dx_dbeta") =
          Rcpp::NumericVector(dx_dbeta.begin(), dx_dbeta.end()),
      Rcpp::Named("dw_dalpha") =
          Rcpp::NumericVector(dw_dalpha.begin(), dw_dalpha.end()),
      Rcpp::Named("dw_dbeta") =
          Rcpp::NumericVector(dw_dbeta.begin(), dw_dbeta.end()),
      Rcpp::Named("dprob_dalpha") =
          Rcpp::NumericVector(dprob_dalpha.begin(), dprob_dalpha.end()),
      Rcpp::Named("dprob_dbeta") =
          Rcpp::NumericVector(dprob_dbeta.begin(), dprob_dbeta.end()),
      Rcpp::Named("dlogprob_dalpha") =
          Rcpp::NumericVector(dlogprob_dalpha.begin(), dlogprob_dalpha.end()),
      Rcpp::Named("dlogprob_dbeta") =
          Rcpp::NumericVector(dlogprob_dbeta.begin(), dlogprob_dbeta.end()),
      Rcpp::Named("alpha") = alpha, Rcpp::Named("beta") = beta,
      Rcpp::Named("log_mu0") = log_mu0,
      Rcpp::Named("dlogmu_dalpha") = dlogmu_da,
      Rcpp::Named("dlogmu_dbeta") = dlogmu_db);
}

// Gauss-Legendre quadrature nodes and weights
// Compute Gauss-Legendre quadrature nodes and weights on `[-1, 1]`.
// This is a convenience wrapper around Gauss-Jacobi quadrature with
// `alpha = 0` and `beta = 0`.
// The returned rule approximates
// \deqn{\int_{-1}^{1} f(x)\,dx.}
Rcpp::List sfa_native::gauss_legendre(int n, bool normalized, bool return_log,
                                      bool reduced, double cutoff) {
  return sfa_native::gauss_jacobi_rule(n, 0.0, 0.0, normalized, return_log,
                                       reduced, cutoff);
}

// Exp-sinh double-exponential log-nodes and log-weights
// Generate log-nodes and log-weights for the exp-sinh double-exponential
// transformation on `(0, Inf)`:
// \deqn{t = \exp((\pi/2)\sinh(s)).}
// The function returns `logt = log(t)` and `logw = log(dt/ds * h)` rather
// than raw nodes and weights.
// This is useful when the integrand is evaluated on the log scale or when the
// transformed nodes can be extremely large or small.
// @param M Integer number of positive and negative transformed grid points.
//   The candidate grid is `k = -M, ..., M`, so at most `2 * M + 1` nodes are
//   returned.
// @param h Positive step size in the transformed variable.
// @param logt_min Lower cutoff for `log(t)`.
//   Nodes with smaller `log(t)` are dropped.
//   Default is `-745`, close to the double-precision underflow
// scale.
// @param logt_max Upper cutoff for `log(t)`.
//   Nodes with larger `log(t)` are dropped.
//   Default is `500`.
// @return A list with components:
// \describe{
//   \item{`k`}{Integer grid index.}
//   \item{`s`}{Transformed grid value, equal to `k * h`.}
//   \item{`logt`}{Logarithm of the positive quadrature node `t`.}
//   \item{`logw`}{Logarithm of the quadrature weight.}
// }
// @details
// The exp-sinh map is
// \deqn{t = \exp((\pi/2)\sinh(s)),}
// with
// \deqn{dt/ds = t(\pi/2)\cosh(s).}
// Therefore
// \deqn{\log w = \log h + \log(\pi/2) + \log\cosh(s) + \log t.}
// @examples
// rule <- de_expsinh_nodes_log(M = 20, h = 0.1)
// length(rule$logt)
// @export
Rcpp::List sfa_native::de_expsinh_nodes_log(int M, double h, double logt_min,
                                            double logt_max) {
  if (M < 1)
    Rcpp::stop("M must be >= 1");
  if (!(h > 0.0) || !R_finite(h))
    Rcpp::stop("h must be positive and finite");
  if (!(logt_min < logt_max) || !R_finite(logt_min) || !R_finite(logt_max)) {
    Rcpp::stop("logt_min and logt_max must be finite with logt_min < logt_max");
  }

  const double c = M_PI / 2.0;

  std::vector<int> kvals;
  std::vector<double> svals, logt, logw;

  kvals.reserve(2 * M + 1);
  svals.reserve(2 * M + 1);
  logt.reserve(2 * M + 1);
  logw.reserve(2 * M + 1);

  for (int k = -M; k <= M; ++k) {
    const double s = static_cast<double>(k) * h;
    const double lt = c * std::sinh(s);

    if (!R_finite(lt) || lt < logt_min || lt > logt_max)
      continue;

    const double lw =
        std::log(h) + std::log(c) + gquad_internal::log_cosh_stable(s) + lt;

    if (!R_finite(lw))
      continue;

    kvals.push_back(k);
    svals.push_back(s);
    logt.push_back(lt);
    logw.push_back(lw);
  }

  return Rcpp::List::create(
      Rcpp::Named("k") = Rcpp::IntegerVector(kvals.begin(), kvals.end()),
      Rcpp::Named("s") = Rcpp::NumericVector(svals.begin(), svals.end()),
      Rcpp::Named("logt") = Rcpp::NumericVector(logt.begin(), logt.end()),
      Rcpp::Named("logw") = Rcpp::NumericVector(logw.begin(), logw.end()));
}

// Tanh-sinh double-exponential log-nodes and log-weights on `(0, 1)`
// Generate nodes and log-weights for the tanh-sinh double-exponential
// transformation on `(0, 1)`:
// \deqn{t = (1 + \tanh((\pi/2)\sinh(s))) / 2.}
// This rule is useful for integrals on `(0, 1)`, especially with endpoint
// singularities.
// The function also returns `log(t)` and `log(1 - t)`, which are useful for
// beta-type likelihood terms.
// @param M Integer number of positive and negative transformed grid points.
//   The candidate grid is `k = -M, ..., M`, so at most `2 * M + 1` nodes are
//   returned.
// @param h Positive step size in the transformed variable.
// @return A list with components:
// \describe{
//   \item{`k`}{Integer grid index.}
//   \item{`s`}{Transformed grid value, equal to `k * h`.}
//   \item{`t`}{Rounded convenience nodes;
//   may equal a machine endpoint.
//   Use `logt` and `log1mt` as the authoritative integration coordinates.}
//   \item{`logt`}{Logarithm of `t`, computed with a stable logistic formula.}
//   \item{`log1mt`}{Logarithm of `1 - t`, computed with a stable logistic
//   formula.}
//   \item{`logw`}{Logarithm of the quadrature weights.}
// }
// @details
// Let
// \deqn{y = (\pi/2)\sinh(s), \qquad t = (1 + \tanh(y))/2.}
// Equivalently, `t = logistic(2 * y)`.
// The weight is
// \deqn{w = h(\pi/4)\cosh(s)\operatorname{sech}^2(y).}
// The logarithms `logt` and `log1mt` are computed from stable logistic
// identities, rather than from `log(t)` and `log1p(-t)`, to reduce endpoint
// roundoff loss.
// @examples
// rule <- de_tanhsinh01_nodes_log(M = 20, h = 0.1)
// sum(exp(rule$logw))          # approximately 1
// @export
Rcpp::List sfa_native::de_tanhsinh01_nodes_log(int M, double h) {
  if (M < 1)
    Rcpp::stop("M must be >= 1");
  if (!(h > 0.0) || !R_finite(h))
    Rcpp::stop("h must be positive and finite");

  const double c = M_PI / 2.0;

  std::vector<int> kvals;
  std::vector<double> svals, tvals, logt, log1mt, logw;

  kvals.reserve(2 * M + 1);
  svals.reserve(2 * M + 1);
  tvals.reserve(2 * M + 1);
  logt.reserve(2 * M + 1);
  log1mt.reserve(2 * M + 1);
  logw.reserve(2 * M + 1);

  for (int k = -M; k <= M; ++k) {
    const double s = static_cast<double>(k) * h;
    const double y = c * std::sinh(s);

    if (!R_finite(y))
      continue;

    const double lt = -gquad_internal::log1pexp_stable(-2.0 * y);
    const double l1mt = -gquad_internal::log1pexp_stable(2.0 * y);
    const double t = gquad_internal::logistic_stable(2.0 * y);

    // The log endpoints are authoritative.
    // Keep symmetric tails down to
    // exp(-700), even when the convenience value t has rounded to 1.
    if (lt < -700.0 || l1mt < -700.0)
      continue;

    const double lw = std::log(h) - std::log(2.0) + std::log(c) +
                      gquad_internal::log_cosh_stable(s) -
                      2.0 * gquad_internal::log_cosh_stable(y);

    if (!R_finite(lt) || !R_finite(l1mt) || !R_finite(lw))
      continue;

    kvals.push_back(k);
    svals.push_back(s);
    tvals.push_back(t);
    logt.push_back(lt);
    log1mt.push_back(l1mt);
    logw.push_back(lw);
  }

  return Rcpp::List::create(
      Rcpp::Named("k") = Rcpp::IntegerVector(kvals.begin(), kvals.end()),
      Rcpp::Named("s") = Rcpp::NumericVector(svals.begin(), svals.end()),
      Rcpp::Named("t") = Rcpp::NumericVector(tvals.begin(), tvals.end()),
      Rcpp::Named("logt") = Rcpp::NumericVector(logt.begin(), logt.end()),
      Rcpp::Named("log1mt") = Rcpp::NumericVector(log1mt.begin(), log1mt.end()),
      Rcpp::Named("logw") = Rcpp::NumericVector(logw.begin(), logw.end()));
}
