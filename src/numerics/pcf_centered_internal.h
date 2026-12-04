////////////////////////////////////////////////////////////////////////////////
//
// Shared centered positive-power Gaussian integral
//
////////////////////////////////////////////////////////////////////////////////

// Integral contract ----------
// For p = exp(eta) > 0, the uncentered output is
// A(eta,z) = log{Integral_0^Inf t^(p-1)*exp(-z*t-t^2/2) dt / Gamma(p)}.
// Centered mode returns A(eta,z) - q^2/2 through a joint calculation.
// The caller supplies d = q-z analytically, avoiding subtractive cancellation.
// The log-node mode satisfies t0^2 + z*t0 = p.
// A small-t series and mode-centered Gaussian panels evaluate the integral.
// Native forward AD and TMB reuse this template.
// Gamma uses order P and Nakagami uses order 2*m.
// The optional mean_t output is the first moment under the normalized positive
// integrand, rather than a prior inefficiency mean.

#ifndef SFAR_PCF_CENTERED_INTERNAL_H
#define SFAR_PCF_CENTERED_INTERNAL_H
#include <algorithm>
#include <cmath>

// Shared positive-power Gaussian integral for native R and TMB.
// A(p,z)=log[Integral t^(p-1) exp(-z*t-t*t/2) dt / Gamma(p)].
// With t0^2+z*t0=p, r=log(t/t0), its relative exponent is
// -p*(expm1(r)-r) - (t0*expm1(r))^2/2.
// Integration in r keeps
// the mode width representable when z is large and negative.
namespace sfar_pcf {
static const double gx[8] = {.09501250983763744019, .28160355077925891323,
                             .45801677765722738634, .61787624440264374845,
                             .75540440835500303390, .86563120238783174388,
                             .94457502307323257608, .98940093499164993260};
static const double gw[8] = {.18945061045506849629, .18260341504492358887,
                             .16915651939500253819, .14959598881657673208,
                             .12462897125553387205, .09515851168249278481,
                             .06225352393864789286, .02715245941175409485};
inline double relative(double r, double p, double t0) {
  double e = std::expm1(r), u = t0 * e;
  if (!std::isfinite(e) || !std::isfinite(u))
    return -INFINITY;
  return -p * (e - r) - .5 * u * u;
}
inline double boundary(double p, double t0, bool right) {
  // A small order gives a huge reciprocal-curvature guess.
  // Bracket from a bounded distance before refining the tail boundary.
  double step = std::min(1., 1 / std::hypot(std::sqrt(p), t0));
  double outside = right ? step : -step;
  while (relative(outside, p, t0) > -50 && std::abs(outside) < 1e12)
    outside *= 2;
  double inside = 0;
  for (int k = 0; k < 28; ++k) {
    double mid = (inside + outside) / 2;
    if (relative(mid, p, t0) < -50)
      outside = mid;
    else
      inside = mid;
  }
  return outside;
}
// Reject excessive work before converting a floating count to an integer.
inline int panel_count(double span, double width) {
  if (!std::isfinite(span) || !std::isfinite(width) || span < 0 || width <= 0)
    return -1;
  double count = std::max(1., std::ceil(span / width));
  if (!std::isfinite(count) || count > 256)
    return -1;
  return static_cast<int>(count);
}
template <class T> struct Result {
  T logvalue, mean_t;
  Result() : logvalue(0), mean_t(0) {}
};
// Value extracts a double from T solely for numerical geometry/branching.
// q and d=q-z are supplied independently.
// In centered mode, d must be
// derived analytically, rather than subtracting two nearly equal arguments.
template <class T, class Value>
Result<T> integral(T eta, T z, T q, T d, bool centered, bool moments,
                   Value value) {
  using std::exp;
  using std::expm1;
  using std::lgamma;
  using std::log;
  using std::sqrt;
  Result<T> out;
  T p = exp(eta);
  double pv = value(p), zv = value(z);
  if (!(pv > 0) || !std::isfinite(pv) || !std::isfinite(zv)) {
    out.logvalue = T(NAN);
    return out;
  }
  double scale = std::max(std::abs(zv), 2 * std::sqrt(pv));
  T disc = T(scale) * sqrt((z / T(scale)) * (z / T(scale)) +
                           T(4) * (p / T(scale)) / T(scale));
  T t0 = zv >= 0 ? p / (disc / T(2) + z / T(2)) : disc / T(2) - z / T(2);
  T y0 = log(t0);
  double tv = value(t0);
  if (!(tv > 0) || !std::isfinite(tv)) {
    out.logvalue = T(NAN);
    return out;
  }
  // Divide the entire integral by this fixed measure and restore its log.
  // This avoids underflow of an otherwise well-resolved mode of width 1/t0.
  double log_measure = -std::log(std::max(1., tv)),
         measure = std::exp(log_measure);
  T F = T(0), H = T(0);
  double zs = std::max(std::abs(zv), .5);
  T az = zv >= 0 ? z : -z;
  T radius_disc =
      T(zs) * sqrt((az / T(zs)) * (az / T(zs)) + T(.25 / zs) / T(zs));
  T a = T(.125) / (az / T(2) + radius_disc / T(2)), la = log(a);
  // At t0>=40 the omitted small-t series is below double underflow.
  if (tv < 40) {
    T phi = p * (y0 - T(1)) + t0 * t0 / T(2);
    T s = exp(p * la - phi - T(log_measure)), prev = T(0), coef = T(1);
    for (int n = 0; n < 32; ++n) {
      T pn = p + T(n), w = s * coef * p / pn;
      F += w;
      if (moments) {
        T ht = a * pn / (pn + T(1));
        H += w * ht;
      }
      T next = (-z * a * coef - a * a * prev) / T(n + 1);
      prev = coef;
      coef = next;
    }
  }
  double left = boundary(pv, tv, false), right = boundary(pv, tv, true);
  T lower = value(la - y0) > left ? T(la - y0) : T(left), upper = T(right);
  double panel_width = std::min(.75, 3 / std::hypot(std::sqrt(pv), tv));
  double span = value(upper - lower);
  int panels = panel_count(span, panel_width);
  if (panels < 0) {
    out.logvalue = T(NAN);
    return out;
  }
  T width = (upper - lower) / T(panels), half = width / T(2);
  for (int j = 0; j < panels; ++j) {
    T mid = lower + (T(j) + T(.5)) * width;
    for (int k = 0; k < 8; ++k)
      for (int side = -1; side <= 1; side += 2) {
        T r = mid + T(side * gx[k]) * half, e = expm1(r), delta = t0 * e;
        T rel = -p * (e - r) - delta * delta / T(2);
        T w = p * (half / T(measure)) * T(gw[k]) * exp(rel);
        F += w;
        if (moments) {
          H += w * t0 * exp(r);
        }
      }
  }
  T offset;
  if (centered && zv < 0) {
    // Exact identity: phi0-q^2/2 = p*log(t0)+d*t0-(p/t0+d)^2/2.
    // Neither t0+q nor z^2-q^2 is formed by subtraction.
    T c = p / t0 + d;
    offset = p * y0 + d * t0 - c * c / T(2);
  } else {
    offset = p * (y0 - T(1)) + t0 * t0 / T(2);
    if (centered)
      offset -= q * q / T(2);
  }
  out.logvalue = offset + log(F) + T(log_measure) - lgamma(p + T(1));
  if (moments) {
    out.mean_t = H / F;
  }
  return out;
}
} // namespace sfar_pcf
#endif
