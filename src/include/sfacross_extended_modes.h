#ifndef SFAR_EXTENDED_MODES_H
#define SFAR_EXTENDED_MODES_H
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
namespace sfar_extended_modes {
inline double neginf() { return -std::numeric_limits<double>::infinity(); }
inline double logadd(double a, double b) {
  double m = std::max(a, b);
  return std::isinf(m) ? m : m + std::log1p(std::exp(-std::fabs(a - b)));
}
inline double polyvalue(const std::vector<double> &c, double z) {
  double m = neginf();
  for (size_t j = 0; j < c.size(); ++j)
    if (c[j] != 0)
      m = std::max(m, std::log(std::fabs(c[j])) + j * z);
  double sum = 0;
  for (size_t j = 0; j < c.size(); ++j)
    if (c[j] != 0)
      sum +=
          std::copysign(std::exp(std::log(std::fabs(c[j])) + j * z - m), c[j]);
  return sum;
}
// Derivative roots partition a polynomial into monotone intervals.
// No grid is used;
// a Cauchy-type bound encloses every finite positive root.
inline std::vector<double> polyroots(std::vector<double> c) {
  while (c.size() > 1 && c.back() == 0)
    c.pop_back();
  std::vector<double> out;
  if (c.size() < 2)
    return out;
  for (double x : c)
    if (!std::isfinite(x))
      return out;
  if (c[0] == 0) {
    c.erase(c.begin());
    return polyroots(c);
  }
  int n = c.size() - 1;
  double upper = neginf();
  for (int j = 0; j < n; ++j)
    if (c[j] != 0)
      upper = std::max(
          upper, (std::log(std::fabs(c[j])) - std::log(std::fabs(c.back()))) /
                     (n - j));
  upper = std::min(740., std::log(2.) + upper);
  if (!std::isfinite(upper) || upper <= -744)
    return out;
  std::vector<double> cuts{-744.};
  if (n > 1) {
    std::vector<double> d(n);
    for (int j = 1; j <= n; ++j)
      d[j - 1] = j * c[j];
    for (double x : polyroots(d))
      if (x > -744 && x < upper)
        cuts.push_back(x);
  }
  cuts.push_back(upper);
  std::sort(cuts.begin(), cuts.end());
  for (double x : cuts)
    if (std::fabs(polyvalue(c, x)) < 1e-13)
      out.push_back(x);
  for (size_t j = 1; j < cuts.size(); ++j) {
    double lo = cuts[j - 1], hi = cuts[j], fl = polyvalue(c, lo),
           fh = polyvalue(c, hi);
    if (!std::isfinite(fl) || !std::isfinite(fh) || fl * fh >= 0)
      continue;
    for (int k = 0; k < 100; ++k) {
      double mid = (lo + hi) / 2, fm = polyvalue(c, mid);
      if ((fm > 0) == (fl > 0)) {
        lo = mid;
        fl = fm;
      } else
        hi = mid;
    }
    out.push_back((lo + hi) / 2);
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}
inline double polynomial_mode(double shape, double su, double sv, double eps,
                              double S, bool bs) {
  if (!(shape > 0 && su > 0 && sv > 0) ||
      !std::isfinite(shape + std::log(su) + std::log(sv) + eps))
    return NA_REAL;
  double r = su / sv, q = S * eps / sv;
  std::vector<double> c;
  if (!bs)
    c = {shape, -3., -shape - 2 * q * r, -2 * r * r};
  else {
    double a = 1 / (shape * shape);
    c = {a, a - 3, -1 - a - 2 * q * r, -a - 2 * q * r - 2 * r * r, -2 * r * r};
  }
  double best = neginf(), answer = NA_REAL,
         penalty = bs ? 1 / (shape * shape) : shape;
  for (double z : polyroots(c)) {
    double t = std::exp(z), g = q + r * t,
           ld = -1.5 * z - .5 * penalty * (t + std::exp(-z) - 2) - .5 * g * g;
    if (bs)
      ld += std::max(z, 0.) + std::log1p(std::exp(-std::fabs(z)));
    if (std::isfinite(ld) && ld > best) {
      best = ld;
      answer = std::exp(std::log(su) + z);
    }
  }
  return answer;
}
inline double betaexpo(double a, double b, double su, double sv, double eps,
                       double S) {
  if (!(a > 0 && b > 0 && su > 0 && sv > 0) ||
      !std::isfinite(a + b + std::log(su) + std::log(sv) + eps))
    return NA_REAL;
  if (a < 1)
    return 0;
  double r = su / sv, q = S * eps / sv;
  if (a == 1)
    return sv * std::max(0., -q - b / r);
  double con = b + q * r, logB = 2 * std::log(r);
  auto f = [&](double z) {
    double den = z < -30
                     ? z
                     : (z > std::log(700.) ? INFINITY
                                           : std::log(std::expm1(std::exp(z))));
    return logadd(std::log(a - 1) - den, con < 0 ? std::log(-con) : neginf()) -
           logadd(con > 0 ? std::log(con) : neginf(), logB + z);
  };
  double lo = -1500, hi = 1500;
  for (int k = 0; k < 110; ++k) {
    double mid = (lo + hi) / 2;
    if (f(mid) > 0)
      lo = mid;
    else
      hi = mid;
  }
  return std::exp(std::log(su) + (lo + hi) / 2);
}
inline double gengamma_convex(double d, double p, double su, double sv,
                              double eps, double S) {
  double r = su / sv, q = S * eps / sv, A = q * r;
  if (d == 1 && ((p == 1 && A + p >= 0) || (p > 1 && q >= 0)))
    return 0;
  auto f = [&](double z) {
    return logadd(d > 1 ? std::log(d - 1) : neginf(),
                  A < 0 ? std::log(-A) + z : neginf()) -
           logadd(std::log(p) + p * z,
                  logadd(A > 0 ? std::log(A) + z : neginf(),
                         2 * std::log(r) + 2 * z));
  };
  double lo = -1500, hi = 1500;
  for (int k = 0; k < 110; ++k) {
    double mid = (lo + hi) / 2;
    if (f(mid) > 0)
      lo = mid;
    else
      hi = mid;
  }
  return std::exp(std::log(su) + (lo + hi) / 2);
}
} // namespace sfar_extended_modes
#endif
