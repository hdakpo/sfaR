////////////////////////////////////////////////////////////////////////////////
//
// Implicit Beta-quantile derivatives for TMB
//
////////////////////////////////////////////////////////////////////////////////

// Coordinate and family conventions ----------
// The quantile is represented by its logit and by natural logs of both shapes.
// Beta-exponential uses T ~ Beta(b, a), followed by U = -sigma_u*log(T).
// GB2 uses T ~ Beta(p, q), followed by U = sigma_u*exp(logit(T)/a).
// This shape orientation matches the corresponding R and native SL files.
// The local log-CDF and TinyAD derivatives define implicit quantile
// derivatives.
// Rmath supplies interior starting values for the numerical root.
// The continued-fraction convergence check includes derivative components.
// Shapes are not rounded or nudged to obtain a special integer-shape value.
// Native streaming SL uses finite-difference quantile scores in separate files.

#ifndef SFAR_BETA_QUANTILE_TMB_HPP
#define SFAR_BETA_QUANTILE_TMB_HPP
#include <algorithm>
#include <cmath>
#include <limits>
// Beta logit quantiles use a local log-CDF;
// Rmath supplies interior seeds.
// Implicit derivatives are taken on the logit/log-shape coordinates.
// The CDF uses the standard incomplete-Beta continued fraction (modified Lentz
// iteration), evaluated with TinyAD.
// Its convergence check includes the derivative components, so an integer-shape
// zero in a value term does not truncate nonzero shape derivatives.
// No shapes are nudged or rounded.
namespace sfar_beta_tmb {
using atomic::tiny_ad::asDouble;
using atomic::tiny_ad::exp;
using atomic::tiny_ad::lgamma;
using atomic::tiny_ad::log;
using atomic::tiny_ad::log1p;
using atomic::tiny_ad::max_fabs;

template <class T> T nonzero(const T &x) {
  if (std::abs(asDouble(x)) < 1e-300)
    return T(asDouble(x) < 0 ? -1e-300 : 1e-300);
  return x;
}
template <class T> T fraction(T a, T b, T x) {
  T sum = a + b, c = T(1), d = nonzero(T(1) - sum * x / (a + T(1)));
  d = T(1) / d;
  T h = d;
  for (int m = 1; m <= 10000; ++m) {
    T j = T(m), j2 = T(2 * m);
    T aa = j * (b - j) * x / ((a + j2 - T(1)) * (a + j2));
    d = nonzero(T(1) + aa * d);
    c = nonzero(T(1) + aa / c);
    d = T(1) / d;
    h *= d * c;
    aa = -(a + j) * (sum + j) * x / ((a + j2) * (a + j2 + T(1)));
    d = nonzero(T(1) + aa * d);
    c = nonzero(T(1) + aa / c);
    d = T(1) / d;
    T delta = d * c;
    h *= delta;
    if (m >= 4 && max_fabs(delta - T(1)) < 5e-15)
      return h;
  }
  Rf_error("Beta derivative continued fraction did not converge.");
  return T(NAN);
}

// Stable log B(a,b), including a large shape paired with a small one.
// The Stirling remainder is evaluated only at x>=16;
// all shape dependence
// stays in the arithmetic (no integer-shape special-value assignments).
template <class T> T stirling_remainder(T x) {
  T u = T(1) / x, v = u * u;
  return u * (T(1.0 / 12) +
              v * (T(-1.0 / 360) +
                   v * (T(1.0 / 1260) +
                        v * (T(-1.0 / 1680) +
                             v * (T(1.0 / 1188) +
                                  v * (T(-691.0 / 360360) +
                                       v * (T(1.0 / 156) +
                                            v * T(-3617.0 / 122400))))))));
}
template <class T> T log_beta(T a, T b) {
  // Avoid subtracting nearly equal Gamma derivatives when one shape is tiny.
  // logGamma(large+small)-logGamma(large) has a convergent Taylor expansion.
  double av = asDouble(a), bv = asDouble(b);
  if (std::min(av, bv) < .01 && std::min(av, bv) / std::max(av, bv) < .001) {
    T small = av < bv ? a : b, large = av < bv ? b : a;
    T power = small, delta = power * atomic::tiny_ad::lgamma<1>(large);
    power = power * small;
    delta += power * atomic::tiny_ad::lgamma<2>(large) / T(2);
    power = power * small;
    delta += power * atomic::tiny_ad::lgamma<3>(large) / T(6);
    power = power * small;
    delta += power * atomic::tiny_ad::lgamma<4>(large) / T(24);
    power = power * small;
    delta += power * atomic::tiny_ad::lgamma<5>(large) / T(120);
    power = power * small;
    delta += power * atomic::tiny_ad::lgamma<6>(large) / T(720);
    power = power * small;
    delta += power * atomic::tiny_ad::lgamma<7>(large) / T(5040);
    power = power * small;
    delta += power * atomic::tiny_ad::lgamma<8>(large) / T(40320);
    return lgamma(small) - delta;
  }
  if (asDouble(a) < 16 && asDouble(b) < 16)
    return lgamma(a) + lgamma(b) - lgamma(a + b);
  if (asDouble(a) < 16 || asDouble(b) < 16) {
    T small = asDouble(a) < asDouble(b) ? a : b,
      large = asDouble(a) < asDouble(b) ? b : a;
    return lgamma(small) - small * log(large) -
           (large + small - T(.5)) * log1p(small / large) + small +
           stirling_remainder<T>(large) - stirling_remainder<T>(large + small);
  }
  return -(a - T(.5)) * log1p(b / a) - (b - T(.5)) * log1p(a / b) -
         log(a + b) / T(2) + T(.91893853320467274178) +
         stirling_remainder<T>(a) + stirling_remainder<T>(b) -
         stirling_remainder<T>(a + b);
}
// Log CDF on the logit coordinate.
// Neither x nor 1-x needs to be representable: their logarithms enter the
// density prefactor directly.
template <class T> T log1mexp(T x) {
  return asDouble(x) < -M_LN2 ? log1p(-exp(x))
                              : log(-atomic::tiny_ad::expm1(x));
}
template <class T> T log_cdf(T r, T la, T lb) {
  T a = exp(la), b = exp(lb), lx, ly;
  if (asDouble(r) >= 0) {
    T e = log1p(exp(-r));
    lx = -e;
    ly = -r - e;
  } else {
    T e = log1p(exp(r));
    lx = r - e;
    ly = -e;
  }
  T front = a * lx + b * ly - log_beta<T>(a, b);
  if (asDouble(lx) < asDouble(log((a + T(1)) / (a + b + T(2)))))
    return front + log(fraction<T>(a, b, exp(lx))) - la;
  return log1mexp<T>(front + log(fraction<T>(b, a, exp(ly))) - lb);
}
inline double log_density_logit(double r, double la, double lb) {
  double lx, ly;
  if (r >= 0) {
    double e = std::log1p(std::exp(-r));
    lx = -e;
    ly = -r - e;
  } else {
    double e = std::log1p(std::exp(r));
    lx = r - e;
    ly = -e;
  }
  double a = std::exp(la), b = std::exp(lb);
  return a * lx + b * ly - log_beta<double>(a, b);
}
inline double logit_quantile_value(double prob, double la, double lb) {
  if (!(prob > 0 && prob < 1) || !std::isfinite(la) || !std::isfinite(lb))
    Rf_error(
        "Beta logit quantiles require 0 < probability < 1 and finite log shapes.");
  if (prob > .5)
    return -logit_quantile_value(1 - prob, lb, la);
  double a = std::exp(la), b = std::exp(lb), target = std::log(prob);
  if (!(a > 0 && b > 0 && std::isfinite(a) && std::isfinite(b)))
    Rf_error("Beta logit quantile shapes must be finite and positive.");
  double logB = log_beta<double>(a, b);
  double lx0 = (target + la + logB) / a,
         ly0 = (std::log1p(-prob) + lb + logB) / b, r;
  if (lx0 < -32)
    r = lx0 - std::log1p(-std::exp(lx0));
  else if (ly0 < -32)
    r = std::log1p(-std::exp(ly0)) - ly0;
  else {
    double seed = atomic::Rf_qbeta(prob, a, b, 1, 0);
    r = std::log(seed) - std::log1p(-seed);
  }
  if (!std::isfinite(r))
    Rf_error("Could not initialize Beta logit quantile.");
  double L = log_cdf<double>(r, la, lb);
  if (std::abs(L - target) < 3e-14)
    return r;
  double step = std::max(1., .05 * std::abs(r)), lo = r - step, hi = r + step;
  for (int k = 0; k < 128 && log_cdf<double>(lo, la, lb) > target; ++k) {
    lo -= step;
    step *= 2;
  }
  step = std::max(1., .05 * std::abs(r));
  for (int k = 0; k < 128 && log_cdf<double>(hi, la, lb) < target; ++k) {
    hi += step;
    step *= 2;
  }
  for (int k = 0; k < 100; ++k) {
    L = log_cdf<double>(r, la, lb);
    if (std::abs(L - target) < 3e-14)
      return r;
    if (L < target)
      lo = r;
    else
      hi = r;
    double derivative = std::exp(log_density_logit(r, la, lb) - L);
    double next = r - (L - target) / derivative;
    if (!std::isfinite(next) || next <= lo || next >= hi)
      next = (lo + hi) / 2;
    if (std::abs(next - r) <=
        4 * std::numeric_limits<double>::epsilon() * (1 + std::abs(r)))
      return next;
    r = next;
  }
  Rf_error("Beta logit quantile did not converge.");
  return NAN;
}
} // namespace sfar_beta_tmb
TMB_BIND_ATOMIC(sfar_logbeta_cdf_atomic, 111,
                sfar_beta_tmb::log_cdf(x[0], x[1], x[2]))
TMB_ATOMIC_STATIC_FUNCTION(
    sfar_logit_quantile_atomic, 3,
    ty[0] = sfar_beta_tmb::logit_quantile_value(tx[0], tx[1], tx[2]);
    , CppAD::vector<Type> args(4); args[0] = ty[0]; args[1] = tx[1];
    args[2] = tx[2]; args[3] = Type(1);
    CppAD::vector<Type> deriv = sfar_logbeta_cdf_atomic(args);
    px[0] = py[0] / (tx[0] * deriv[0]); px[1] = -deriv[1] * py[0] / deriv[0];
    px[2] = -deriv[2] * py[0] / deriv[0];)
namespace sfar_beta_tmb {
template <class T> T logit_quantile(const T &prob, const T &la, const T &lb) {
  CppAD::vector<T> x(3);
  x[0] = prob;
  x[1] = la;
  x[2] = lb;
  return sfar_logit_quantile_atomic(x)[0];
}
// Level wrapper for diagnostics.
// Production transforms use the logit directly.
template <class T> T quantile(const T &prob, const T &a, const T &b) {
  T r = logit_quantile(prob, log(a), log(b));
  T pos = CppAD::CondExpGe(r, T(0), r, T(0)),
    neg = CppAD::CondExpLt(r, T(0), r, T(0));
  T e = exp(neg);
  return CppAD::CondExpGe(r, T(0), T(1) / (T(1) + exp(-pos)), e / (T(1) + e));
}
template <class T> T log_softplus(T x) {
  T midx =
      CppAD::CondExpLt(x, T(-36), T(-36), CppAD::CondExpGt(x, T(36), T(36), x));
  T hi = CppAD::CondExpGt(x, T(36), x, T(36));
  T middle = log(logspace_add(T(0), midx));
  return CppAD::CondExpLt(x, T(-36), x,
                          CppAD::CondExpGt(x, T(36), log(hi), middle));
}
} // namespace sfar_beta_tmb
#endif
