#ifndef SFAR_MODE_INTERNAL_H
#define SFAR_MODE_INTERNAL_H
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
namespace sfar_modes {
inline double logadd(double a, double b) {
  if (a == -INFINITY)
    return b;
  if (b == -INFINITY)
    return a;
  return std::max(a, b) + std::log1p(std::exp(-std::fabs(a - b)));
}
inline double quadratic(double c, double z, double scale) {
  if (c == 0)
    return scale * std::max(0.0, -z);
  double a = std::max(std::fabs(z), 2 * std::sqrt(c));
  double h = std::hypot(z / a, 2 * std::sqrt(c) / a);
  return scale * (z >= 0 ? (2 * c / a) / (h + z / a) : .5 * a * h - .5 * z);
}
template <class F> inline double bisect(F f, double a, double b) {
  double fa = f(a);
  for (int j = 0; j < 180; ++j) {
    double m = .5 * a + .5 * b;
    if (m == a || m == b)
      return m;
    double fm = f(m);
    if (fm == 0)
      return m;
    if ((fm > 0) == (fa > 0)) {
      a = m;
      fa = fm;
    } else
      b = m;
  }
  return .5 * a + .5 * b;
}
inline double weibull(double k, double su, double sv, double eps, double S) {
  if (!std::isfinite(k) || !std::isfinite(su) || !std::isfinite(sv) ||
      !std::isfinite(eps) || k <= 0 || su <= 0 || sv <= 0)
    return NAN;
  if (k < 1)
    return 0;
  double q = S * eps / sv, lr = std::log(sv) - std::log(su);
  if (!std::isfinite(q))
    return NAN;
  if (k == 1)
    return sv * std::max(0.0, -q - std::exp(lr));
  auto f = [&](double w) {
    double lp = std::log(k - 1);
    if (q < 0)
      lp = logadd(lp, std::log(-q) + w);
    double ln = logadd(std::log(k) + k * (lr + w), 2 * w);
    if (q > 0)
      ln = logadd(ln, std::log(q) + w);
    return lp - ln;
  };
  double lo = -16, hi = 16;
  while (f(lo) < 0 && lo > -8192)
    lo *= 2;
  while (f(hi) > 0 && hi < 8192)
    hi *= 2;
  if (f(lo) < 0 || f(hi) > 0)
    return NAN;
  return std::exp(std::log(sv) + bisect(f, lo, hi));
}
inline double lognormal(double mu, double su, double sv, double eps, double S) {
  if (!std::isfinite(mu) || !std::isfinite(su) || !std::isfinite(sv) ||
      !std::isfinite(eps) || su <= 0 || sv <= 0)
    return NAN;
  double s2 = su * su, q = S * eps / sv, center = mu - std::log(sv);
  if (!std::isfinite(s2) || s2 <= 0 || !std::isfinite(q))
    return NAN;
  double mx = std::numeric_limits<double>::max();
  auto f = [&](double w) {
    if (w > 710)
      return -mx;
    double v = std::exp(w);
    double y = -1 - (w - center) / s2 - v * (q + v);
    if (std::isnan(y))
      return -mx;
    return std::max(-mx, std::min(mx, y));
  };
  double span = std::max(8.0, std::max(8 * su, 2 * s2));
  double lo = std::min(center - span, -8.0),
         hi = std::max(center + span,
                       std::max(std::log1p(std::fabs(q)) + 4, 8.0));
  for (int j = 0; j < 40 && f(lo) <= 0; ++j) {
    lo -= span;
    span *= 2;
  }
  for (int j = 0; j < 40 && f(hi) >= 0; ++j) {
    hi += span;
    span *= 2;
  }
  if (!std::isfinite(lo) || !std::isfinite(hi) || f(lo) <= 0 || f(hi) >= 0)
    return NAN;
  std::vector<double> p{lo, hi}, roots;
  if (q < 0 && (-q) * su > std::sqrt(8.0)) {
    double disc = (-q) * std::sqrt(1 - 8 / std::pow((-q) * su, 2));
    double a = std::log((2 / s2) / ((-q) + disc)),
           b = std::log(.25 * (-q) + .25 * disc);
    if (std::isfinite(a) && a > lo && a < hi)
      p.push_back(a);
    if (std::isfinite(b) && b > lo && b < hi)
      p.push_back(b);
  }
  std::sort(p.begin(), p.end());
  for (size_t j = 0; j + 1 < p.size(); ++j) {
    double fa = f(p[j]), fb = f(p[j + 1]);
    if (fa == 0)
      roots.push_back(p[j]);
    if (fb == 0)
      roots.push_back(p[j + 1]);
    if ((fa > 0) != (fb > 0))
      roots.push_back(bisect(f, p[j], p[j + 1]));
  }
  if (roots.empty())
    return NAN;
  double best = roots[0], height = -INFINITY;
  for (double w : roots) {
    double v = std::exp(w), z = (w - center) / su, res = q + v;
    double h = -w - .5 * z * z - .5 * res * res;
    if (h > height) {
      height = h;
      best = w;
    }
  }
  return std::exp(std::log(sv) + best);
}
} // namespace sfar_modes
#endif
