////////////////////////////////////////////////////////////////////////////////
//
// Shared numerical primitives for quadrature generation
//
////////////////////////////////////////////////////////////////////////////////

// Measure conventions ----------
// Laguerre rules use x^alpha*exp(-x) on (0, Inf).
// Jacobi rules use (1-x)^alpha*(1+x)^beta on (-1, 1).
// Hermite rules require the caller's explicit normal-density conversion.
// Normalized probability weights and raw integration weights are distinct.
// The family-specific adapters retain the appropriate normalizer and Jacobian.
// The same recurrence and eigensolver helpers serve Rcpp and TMB rule
// providers.

#ifndef SFAR_GQUAD_INTERNAL_H
#define SFAR_GQUAD_INTERNAL_H

#include <R_ext/Error.h>
#include <R_ext/Lapack.h>
#include <R_ext/RS.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace gquad_internal {

inline bool finite(double x) { return std::isfinite(x); }

inline double log_cosh_stable(double s) {
  const double a = std::fabs(s);
  return a + std::log1p(std::exp(-2.0 * a)) - std::log(2.0);
}

inline double log1pexp_stable(double x) {
  if (x > 0.0) {
    return x + std::log1p(std::exp(-x));
  }
  return std::log1p(std::exp(x));
}

inline double logistic_stable(double x) {
  if (x >= 0.0) {
    const double e = std::exp(-x);
    return 1.0 / (1.0 + e);
  }

  const double e = std::exp(x);
  return e / (1.0 + e);
}

inline void validate_n(int n) {
  if (n < 1) {
    Rf_error("n must be >= 1");
  }
}

inline std::vector<double> make_e(int n) {
  return std::vector<double>(std::max(1, n - 1), 0.0);
}

inline void solve_tridiag_eig(int n, std::vector<double> &D,
                              std::vector<double> &E,
                              std::vector<double> &Z) {
  validate_n(n);

  if (static_cast<int>(D.size()) != n) {
    Rf_error("internal error: diagonal size does not match n");
  }

  if (n > 1 && static_cast<int>(E.size()) < n - 1) {
    Rf_error("internal error: off-diagonal size does not match n");
  }

  Z.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);

  int N = n;
  int LDZ = n;
  int INFO = 0;

  if (n <= 64) {
    char JOBZ = 'V';
    std::vector<double> WORK(std::max(1, 2 * n - 2), 0.0);

    F77_CALL(dstev)(&JOBZ, &N, D.data(), E.data(), Z.data(), &LDZ,
                    WORK.data(), &INFO FCONE);

    if (INFO != 0) {
      Rf_error("LAPACK dstev failed, info=%d", INFO);
    }
  } else {
    char COMPZ = 'I';
    int LWORK = -1;
    int LIWORK = -1;
    double WORKQ = 0.0;
    int IWORKQ = 0;

    F77_CALL(dstedc)(&COMPZ, &N, D.data(), E.data(), Z.data(), &LDZ, &WORKQ,
                     &LWORK, &IWORKQ, &LIWORK, &INFO FCONE);

    if (INFO != 0) {
      Rf_error("LAPACK dstedc query failed, info=%d", INFO);
    }

    LWORK = std::max(1, static_cast<int>(WORKQ));
    LIWORK = std::max(1, IWORKQ);

    std::vector<double> WORK(static_cast<size_t>(LWORK), 0.0);
    std::vector<int> IWORK(static_cast<size_t>(LIWORK), 0);

    F77_CALL(dstedc)(&COMPZ, &N, D.data(), E.data(), Z.data(), &LDZ,
                     WORK.data(), &LWORK, IWORK.data(), &LIWORK, &INFO FCONE);

    if (INFO != 0) {
      Rf_error("LAPACK dstedc failed, info=%d", INFO);
    }
  }
}

inline double logsumexp(const std::vector<double> &x) {
  if (x.empty()) {
    return -std::numeric_limits<double>::infinity();
  }

  double m = -std::numeric_limits<double>::infinity();
  for (double v : x) {
    if (v > m) {
      m = v;
    }
  }

  if (!std::isfinite(m)) {
    return m;
  }

  double s = 0.0;
  for (double v : x) {
    s += std::exp(v - m);
  }

  return m + std::log(s);
}

inline void build_hermite_tridiag(int n, std::vector<double> &D,
                                  std::vector<double> &E) {
  validate_n(n);

  D.assign(n, 0.0);
  E = make_e(n);

  for (int i = 0; i < n - 1; ++i) {
    E[i] = std::sqrt((static_cast<double>(i) + 1.0) / 2.0);
  }
}

inline void build_laguerre_tridiag(int n, double alpha,
                                   std::vector<double> &D,
                                   std::vector<double> &E) {
  validate_n(n);

  if (!(alpha > -1.0) || !finite(alpha)) {
    Rf_error("alpha must be finite and > -1");
  }

  D.resize(n);
  E = make_e(n);

  for (int k = 0; k < n; ++k) {
    D[k] = 2.0 * static_cast<double>(k) + alpha + 1.0;
  }

  for (int k = 0; k < n - 1; ++k) {
    const double kk = static_cast<double>(k) + 1.0;
    E[k] = std::sqrt(kk * (kk + alpha));
  }
}

inline void build_jacobi_tridiag(int n, double alpha, double beta,
                                 std::vector<double> &D,
                                 std::vector<double> &E) {
  validate_n(n);

  if (!(alpha > -1.0) || !finite(alpha)) {
    Rf_error("alpha must be finite and > -1");
  }
  if (!(beta > -1.0) || !finite(beta)) {
    Rf_error("beta must be finite and > -1");
  }

  D.resize(n);
  E = make_e(n);

  const double ab = alpha + beta;

  for (int k = 0; k < n; ++k) {
    const double kk = static_cast<double>(k);

    if (k == 0) {
      D[k] = (beta - alpha) / (ab + 2.0);
    } else {
      const double den = (2.0 * kk + ab) * (2.0 * kk + ab + 2.0);
      D[k] = (beta * beta - alpha * alpha) / den;
    }
  }

  for (int k = 0; k < n - 1; ++k) {
    const double kk = static_cast<double>(k);

    const double den1 = 2.0 * kk + ab + 1.0;
    const double den2 = 2.0 * kk + ab + 2.0;
    const double den3 = 2.0 * kk + ab + 3.0;

    double val;

    if (k == 0 && std::fabs(den1) < 1e-14) {
      val = 4.0 * (alpha + 1.0) * (beta + 1.0) /
            ((ab + 2.0) * (ab + 2.0) * (ab + 3.0));
    } else {
      val = 4.0 * (kk + 1.0) * (kk + 1.0 + alpha) *
            (kk + 1.0 + beta) * (kk + 1.0 + ab) /
            (den1 * den2 * den2 * den3);
    }

    if (val < 0.0 && val > -1e-13) {
      val = 0.0;
    }

    if (val < 0.0 || !finite(val)) {
      Rf_error("Jacobi off-diagonal became invalid.");
    }

    E[k] = std::sqrt(val);
  }
}

inline void normalize_log_weights(std::vector<double> &logw,
                                  double target_log_sum) {
  const double lse = logsumexp(logw);

  if (std::isfinite(lse) && std::isfinite(target_log_sum)) {
    const double shift = target_log_sum - lse;
    for (double &v : logw) {
      v += shift;
    }
  }
}

inline std::vector<double>
eigen_first_component_logw(int n, const std::vector<double> &Z,
                           double log_mu0) {
  validate_n(n);

  if (Z.size() < static_cast<size_t>(n) * static_cast<size_t>(n)) {
    Rf_error("internal error: eigenvector matrix has wrong size");
  }

  std::vector<double> logw(n);

  for (int j = 0; j < n; ++j) {
    const double v1 = Z[static_cast<size_t>(j) * static_cast<size_t>(n)];

    logw[j] = (v1 == 0.0)
                  ? -std::numeric_limits<double>::infinity()
                  : log_mu0 + 2.0 * std::log(std::fabs(v1));
  }

  normalize_log_weights(logw, log_mu0);
  return logw;
}

} // namespace gquad_internal

#endif // SFAR_GQUAD_INTERNAL_H
