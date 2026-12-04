////////////////////////////////////////////////////////////////////////////////
//
// TMB bindings for the shared PCF integral
//
////////////////////////////////////////////////////////////////////////////////

// Integral and order conventions ----------
// eta = log(p) is the positive integral-order coordinate.
// A(eta,z) = log{Integral_0^Inf t^(p-1)*exp(-z*t-t^2/2) dt / Gamma(p)}.
// The integral order is p = P for gamma and p = 2*m for Nakagami.
// This p is not the generalized-gamma power parameter.
// The centered kernel evaluates A(eta,z) - q^2/2 together.
// Supply d = q-z analytically to retain small shifts in extreme tails.
// meanT returns the corresponding positive-power integral's mean of t.
// TMB atomics differentiate the shared pcf_centered_internal.h calculation.
// Only eta and z enter the numerical atomic.
// The q/d centering correction is differentiated algebraically.
// Native R likelihood scores use the same decomposition.

#ifndef PCF_HYBRID_TMB_HPP
#define PCF_HYBRID_TMB_HPP
#include "../numerics/pcf_centered_internal.h"
namespace pcf_hybrid_tmb {
struct Value {
  template <class T> double operator()(const T &x) const {
    return atomic::tiny_ad::asDouble(x);
  }
};
template <class T> T logU_hybrid_kernel(T eta, T z, bool mean = false) {
  sfar_pcf::Result<T> r =
      sfar_pcf::integral<T>(eta, z, T(0), T(0), false, mean, Value());
  return mean ? r.mean_t : r.logvalue;
}
template <class T> T centered_core(T eta, T z) {
  bool left = Value()(z) < 0;
  return sfar_pcf::integral<T>(eta, z, T(0), T(0), left, false, Value())
      .logvalue;
}
} // namespace pcf_hybrid_tmb
TMB_BIND_ATOMIC(sfacross_gamma_logU_atomic, 11,
                pcf_hybrid_tmb::logU_hybrid_kernel(x[0], x[1]))
TMB_BIND_ATOMIC(sfacross_meanT_atomic, 11,
                pcf_hybrid_tmb::logU_hybrid_kernel(x[0], x[1], true))
TMB_BIND_ATOMIC(sfacross_centered_logU_atomic, 11,
                pcf_hybrid_tmb::centered_core(x[0], x[1]))
namespace sfa_pcf_tmb {
template <class T> T logU(const T &eta, const T &z) {
  CppAD::vector<T> x(3);
  x[0] = eta;
  x[1] = z;
  x[2] = T(0);
  return sfacross_gamma_logU_atomic(x)[0];
}
template <class T> T meanT(const T &eta, const T &z) {
  CppAD::vector<T> x(3);
  x[0] = eta;
  x[1] = z;
  x[2] = T(0);
  return sfacross_meanT_atomic(x)[0];
}
template <class T>
T centered_logU(const T &eta, const T &z, const T &q, const T &d) {
  CppAD::vector<T> x(3);
  x[0] = eta;
  x[1] = z;
  x[2] = T(0);
  T base = sfacross_centered_logU_atomic(x)[0];
  // The quadrature depends only on eta and z.
  // Select before squaring to avoid overflow in the unused tail branch.
  T zl = CppAD::CondExpLt(z, T(0), z, T(0));
  T dl = CppAD::CondExpLt(z, T(0), d, T(0));
  T qr = CppAD::CondExpLt(z, T(0), T(0), q);
  return base - dl * zl - (dl * dl + qr * qr) / T(2);
}
template <class T> T logD(const T &eta, const T &z) {
  return logU(eta, z) - T(.25) * z * z;
}
template <class T> T D(const T &eta, const T &z) { return exp(logD(eta, z)); }
template <class T> T conditional_mean_u(const T &eta, const T &z, const T &sv) {
  return sv * meanT(eta, z);
}
template <class T>
T conditional_log_exp_moment(const T &eta, const T &z, const T &sv,
                             const T &c) {
  return logU(eta, z - c * sv) - logU(eta, z);
}
} // namespace sfa_pcf_tmb
#endif
