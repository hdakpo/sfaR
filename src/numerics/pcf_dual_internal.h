////////////////////////////////////////////////////////////////////////////////
//
// Native forward AD for centered PCF likelihood scores
//
////////////////////////////////////////////////////////////////////////////////

// Derivative contract ----------
// The two numerical derivative coordinates are (eta, z), with eta = log(p).
// The caller applies the chain rule from these coordinates to model
// coefficients, including the algebraic q/d centering derivatives.
// The centered integral itself is defined in pcf_centered_internal.h.
// This native Dual implementation supplies first derivatives.
// It does not replace TMB's likelihood Hessian or use finite differences.

#ifndef SFAR_PCF_DUAL_INTERNAL_H
#define SFAR_PCF_DUAL_INTERNAL_H
#include <Rcpp.h>
#include <array>
#include <cmath>
// First-order forward AD for the native PCF bridge;
// no finite differences.
// The shared integral is also differentiated by TMB for gradient/Hessian use.
namespace sfar_pcf_native {
struct Dual {
  double v;
  std::array<double, 2> g;
  Dual(double x = 0) : v(x), g{{0, 0}} {}
  static Dual variable(double x, int i) {
    Dual a(x);
    a.g[i] = 1;
    return a;
  }
  Dual operator+(const Dual &b) const {
    Dual r(v + b.v);
    for (int i = 0; i < 2; ++i)
      r.g[i] = g[i] + b.g[i];
    return r;
  }
  Dual operator-(const Dual &b) const {
    Dual r(v - b.v);
    for (int i = 0; i < 2; ++i)
      r.g[i] = g[i] - b.g[i];
    return r;
  }
  Dual operator-() const {
    Dual r(-v);
    for (int i = 0; i < 2; ++i)
      r.g[i] = -g[i];
    return r;
  }
  Dual operator*(const Dual &b) const {
    Dual r(v * b.v);
    for (int i = 0; i < 2; ++i)
      r.g[i] = g[i] * b.v + v * b.g[i];
    return r;
  }
  Dual operator/(const Dual &b) const {
    Dual r(v / b.v);
    for (int i = 0; i < 2; ++i)
      r.g[i] = (g[i] - r.v * b.g[i]) / b.v;
    return r;
  }
  Dual &operator+=(const Dual &b) {
    *this = *this + b;
    return *this;
  }
  Dual &operator-=(const Dual &b) {
    *this = *this - b;
    return *this;
  }
};
inline Dual exp(const Dual &a) {
  Dual r(std::exp(a.v));
  for (int i = 0; i < 2; ++i)
    r.g[i] = r.v * a.g[i];
  return r;
}
inline Dual expm1(const Dual &a) {
  Dual r(std::expm1(a.v));
  double e = std::exp(a.v);
  for (int i = 0; i < 2; ++i)
    r.g[i] = e * a.g[i];
  return r;
}
inline Dual log(const Dual &a) {
  Dual r(std::log(a.v));
  for (int i = 0; i < 2; ++i)
    r.g[i] = a.g[i] / a.v;
  return r;
}
inline Dual sqrt(const Dual &a) {
  Dual r(std::sqrt(a.v));
  for (int i = 0; i < 2; ++i)
    r.g[i] = a.g[i] / (2 * r.v);
  return r;
}
inline Dual lgamma(const Dual &a) {
  Dual r(std::lgamma(a.v));
  double psi = R::digamma(a.v);
  for (int i = 0; i < 2; ++i)
    r.g[i] = psi * a.g[i];
  return r;
}
struct Value {
  double operator()(double x) const { return x; }
  double operator()(const Dual &x) const { return x.v; }
};
} // namespace sfar_pcf_native
#endif
