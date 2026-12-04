////////////////////////////////////////////////////////////////////////////////
//
// Native R interfaces for PCF values and derivatives
//
////////////////////////////////////////////////////////////////////////////////

// Integral and derivative interfaces ----------
// The hybrid log-D interfaces evaluate parabolic-cylinder values and derivative
// quantities using a small-t series and log-coordinate Gaussian panels.
// For D_(-p)(z), A(eta,z) = z^2/4 + log(D_(-p)(z)), with eta = log(p).
// Gamma uses p = P and Nakagami uses p = 2*m.
// The centered likelihood bridge evaluates A(eta,z) - q^2/2 jointly using the
// shared pcf_centered_internal.h integral and native forward AD.
// Its d = q-z argument must be supplied analytically by the caller.
// The matching TMB bindings are in TMB/pcf_hybrid_tmb.hpp.
// The integral order p is distinct from the generalized-gamma power parameter.

#include "../include/sfa_native.h"
#include <Rcpp.h>
#include <Rmath.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include "pcf_centered_internal.h"

namespace pcf_hybrid_rcpp {

constexpr double LOG_DBL_MAX = 709.78271289338397310;
constexpr double LOG_DBL_TRUE_MIN = -744.44007192138121809;

// Positive nodes and weights of the 16-point Gauss-Legendre rule on [-1,1].
constexpr double GL_X[8] = {
    0.0950125098376374401853193354249581, 0.281603550779258913230460501460496,
    0.458016777657227386342419442983578,  0.617876244402643748446671764048791,
    0.755404408355003033895101194847442,  0.865631202387831743880467897712393,
    0.944575023073232576077988415534608,  0.989400934991649932596154173450333};

constexpr double GL_W[8] = {
    0.189450610455068496285396723208283,  0.182603415044923588866763667969219,
    0.169156519395002538189312079030359,  0.149595988816576732081501730547479,
    0.124628971255533872052476282192016,  0.0951585116824927848099251076022462,
    0.0622535239386478928628438369943777, 0.0271524594117540948517805724560181};

inline bool finite(double x) { return std::isfinite(x); }

inline double safe_exp(double x) {
  if (!finite(x))
    return NA_REAL;
  if (x > LOG_DBL_MAX)
    return R_PosInf;
  if (x < LOG_DBL_TRUE_MIN)
    return 0.0;
  return std::exp(x);
}

inline double mode_t(double p, double x) {
  const double disc = std::hypot(x, 2.0 * std::sqrt(p));
  if (x >= 0.0)
    return p / (0.5 * x + 0.5 * disc);
  return 0.5 * disc - 0.5 * x;
}

struct Sums {
  long double s0 = 0.0L;
  long double su = 0.0L;
  long double su2 = 0.0L;
  long double sq = 0.0L;
  long double sq2 = 0.0L;
  long double squ = 0.0L;
};

struct OrderSums {
  // F=p*I and its first two p-derivatives, all scaled by exp(-phi0).
  long double f = 0.0L;
  long double fp = 0.0L;
  long double fpp = 0.0L;
};

struct XSums {
  // H=p*integral(t*kernel), H_p, and K=p*integral(t^2*kernel), scaled.
  long double h = 0.0L;
  long double hp = 0.0L;
  long double k = 0.0L;
};

struct Result {
  bool ok = false;
  int nodes = 0;
  double logvalue = NA_REAL;
  double value = NA_REAL;
  double A = NA_REAL;   // x^2/4 + log D, formed without the round trip
  double Axd = NA_REAL; // dA/dx, likewise
  double dnu = NA_REAL;
  double dx = NA_REAL;
  double dnunu = NA_REAL;
  double dxnu = NA_REAL;
  double dxx = NA_REAL;
};

inline double log_relative(double u, double p, double t0) {
  const double em1 = std::expm1(u);
  if (!finite(em1))
    return R_NegInf;
  return -p * (em1 - u) - 0.5 * (t0 * em1) * (t0 * em1);
}

// Add the exact-integral moments over 0<t<a, apart from truncating a Taylor
// series whose terms are tiny because |x|a+a^2/2 <= eta.
template <int LEVEL>
inline bool add_small_t_tail(Sums &s, OrderSums &o, XSums &xo, double p,
                             double x, double t0, double y0, double phi0,
                             double a, int series_terms) {
  const long double la = std::log(static_cast<long double>(a));
  const long double log_scale = static_cast<long double>(p) * la - phi0;
  if (log_scale < std::log(std::numeric_limits<long double>::min()))
    return true;
  if (log_scale > std::log(std::numeric_limits<long double>::max()))
    return false;
  const long double scale = std::exp(log_scale);

  long double i0 = 0.0L, iy = 0.0L, iy2 = 0.0L;
  long double it = 0.0L, it2 = 0.0L, ity = 0.0L;
  long double dm1 = 0.0L;
  long double d = 1.0L; // d_n = c_n*a^n
  const long double xa = static_cast<long double>(x) * a;
  const long double aa = static_cast<long double>(a) * a;

  for (int n = 0; n < series_terms; ++n) {
    const long double z0 = static_cast<long double>(p) + n;
    i0 += d / z0;
    const long double nl = n;
    const long double inv_z = 1.0L / z0;
    const long double common = scale * d;
    // Differentiate a^p*p/(p+n) directly.
    // This form has no 1/p terms and remains stable at p very close to zero.
    o.f += common * p * inv_z;
    if (LEVEL >= 1)
      o.fp += common * (la * p * inv_z + nl * inv_z * inv_z);
    if (LEVEL >= 1) {
      const long double z1 = z0 + 1.0L;
      const long double inv_z1 = 1.0L / z1;
      xo.h += common * a * p * inv_z1;
      xo.hp += common * a * (la * p * inv_z1 + (nl + 1.0L) * inv_z1 * inv_z1);
    }
    if (LEVEL >= 2)
      o.fpp += common * (la * la * p * inv_z + 2.0L * la * nl * inv_z * inv_z -
                         2.0L * nl * inv_z * inv_z * inv_z);
    if (LEVEL >= 2) {
      const long double z2 = z0 + 2.0L;
      xo.k += common * aa * p / z2;
    }
    if (LEVEL >= 1) {
      iy += d * (la / z0 - 1.0L / (z0 * z0));
      const long double z1 = z0 + 1.0L;
      it += d * a / z1;
      if (LEVEL >= 2) {
        iy2 +=
            d * (la * la / z0 - 2.0L * la / (z0 * z0) + 2.0L / (z0 * z0 * z0));
        const long double z2 = z0 + 2.0L;
        it2 += d * aa / z2;
        ity += d * a * (la / z1 - 1.0L / (z1 * z1));
      }
    }

    const long double next = (-xa * d - aa * dm1) / (n + 1.0L);
    dm1 = d;
    d = next;
  }

  s.s0 += scale * i0;
  if (LEVEL >= 1) {
    const long double uu = iy - static_cast<long double>(y0) * i0;
    const long double qq = it - static_cast<long double>(t0) * i0;
    s.su += scale * uu;
    s.sq += scale * qq;
    if (LEVEL >= 2) {
      const long double y0l = y0, t0l = t0;
      s.su2 += scale * (iy2 - 2.0L * y0l * iy + y0l * y0l * i0);
      s.sq2 += scale * (it2 - 2.0L * t0l * it + t0l * t0l * i0);
      s.squ += scale * (ity - y0l * it - t0l * iy + t0l * y0l * i0);
    }
  }
  return true;
}

template <int LEVEL>
inline void add_node(Sums &s, double y, double weight, double p, double t0,
                     double y0) {
  const double u = y; // Numerical panels use r=log(t/t0), not absolute log(t).
  const double em1 = std::expm1(u);
  const double lr = -p * (em1 - u) - 0.5 * (t0 * em1) * (t0 * em1);
  if (!finite(lr))
    return;
  const long double w =
      static_cast<long double>(weight) * std::exp(static_cast<long double>(lr));
  s.s0 += w;
  if (LEVEL >= 1) {
    const long double ul = u;
    const long double ql = static_cast<long double>(t0) * em1;
    s.su += w * ul;
    s.sq += w * ql;
    if (LEVEL >= 2) {
      s.su2 += w * ul * ul;
      s.sq2 += w * ql * ql;
      s.squ += w * ql * ul;
    }
  }
}

template <int LEVEL>
inline int integrate_panels(Sums &s, double lower, double upper,
                            double panel_width, double p, double t0,
                            double y0) {
  if (!(upper > lower))
    return 0;
  const int panels = sfar_pcf::panel_count(upper - lower, panel_width);
  if (panels < 0)
    return -1;
  const double width = (upper - lower) / panels;
  for (int j = 0; j < panels; ++j) {
    const double lo = lower + j * width;
    const double mid = lo + 0.5 * width;
    const double half = 0.5 * width;
    for (int k = 0; k < 8; ++k) {
      const double delta = half * GL_X[k];
      const double w = half * GL_W[k];
      add_node<LEVEL>(s, mid - delta, w, p, t0, y0);
      add_node<LEVEL>(s, mid + delta, w, p, t0, y0);
    }
  }
  return 16 * panels;
}

inline double find_left_u(double p, double t0, double target) {
  double lo = -std::min(1., 1.0 / std::hypot(std::sqrt(p), t0));
  while (log_relative(lo, p, t0) > -target && lo > -1.0e12)
    lo *= 2.0;
  double hi = 0.0;
  // Twenty-four bisections locate a boundary whose omitted mass is already
  // below exp(-tail_log_drop);
  // 48 only spent cycles resolving irrelevant bits.
  for (int i = 0; i < 24; ++i) {
    const double mid = 0.5 * (lo + hi);
    if (log_relative(mid, p, t0) < -target)
      lo = mid;
    else
      hi = mid;
  }
  return lo;
}

inline double find_right_u(double p, double t0, double target) {
  double hi = std::min(1., 1.0 / std::hypot(std::sqrt(p), t0));
  while (log_relative(hi, p, t0) > -target && hi < 700.0)
    hi *= 2.0;
  double lo = 0.0;
  for (int i = 0; i < 24; ++i) {
    const double mid = 0.5 * (lo + hi);
    if (log_relative(mid, p, t0) < -target)
      hi = mid;
    else
      lo = mid;
  }
  return hi;
}

template <int LEVEL>
inline Result
evaluate(double nu, double x, double panel_width, double tail_log_drop,
         int series_terms, double loggamma_p1 = NA_REAL,
         double digamma_p1 = NA_REAL, double trigamma_p1 = NA_REAL) {
  Result out;
  if (!(nu < 0.0) || !finite(nu) || !finite(x) || !(panel_width > 0.0) ||
      !(tail_log_drop >= 30.0) || series_terms < 12) {
    return out;
  }

  const double p = -nu;
  const double t0 = mode_t(p, x);
  if (!(t0 > 0.0) || !finite(t0))
    return out;
  const double y0 = std::log(t0);
  const double phi0 = p * (y0 - 1.0) + 0.5 * t0 * t0;
  if (!finite(phi0))
    return out;

  // Keep the Taylor-series exponent within a small disk.
  constexpr double eta = 0.125;
  const double ax = std::fabs(x);
  const double a =
      eta / (0.5 * ax + 0.5 * std::hypot(ax, std::sqrt(2.0 * eta)));
  if (!(a > 0.0) || !finite(a))
    return out;
  const double y_a = std::log(a);

  Sums s;
  OrderSums order;
  XSums xsums;
  if (!add_small_t_tail<LEVEL>(s, order, xsums, p, x, t0, y0, phi0, a,
                               series_terms))
    return out;

  const double u_left = find_left_u(p, t0, tail_log_drop);
  const double u_right = find_right_u(p, t0, tail_log_drop);
  const double lower = std::max(y_a - y0, u_left);
  const double upper = u_right;
  const double local_width =
      std::min(panel_width, 3.0 / std::hypot(std::sqrt(p), t0));
  Sums numerical;
  out.nodes =
      integrate_panels<LEVEL>(numerical, lower, upper, local_width, p, t0, y0);
  if (out.nodes < 0)
    return out;

  // The numerical interval starts at t=a, so these combinations are
  // well-conditioned even as p tends to zero.
  order.f += static_cast<long double>(p) * numerical.s0;
  if (LEVEL >= 1) {
    const long double iy =
        static_cast<long double>(y0) * numerical.s0 + numerical.su;
    const long double it =
        static_cast<long double>(t0) * numerical.s0 + numerical.sq;
    const long double ity = static_cast<long double>(t0) * y0 * numerical.s0 +
                            static_cast<long double>(t0) * numerical.su +
                            static_cast<long double>(y0) * numerical.sq +
                            numerical.squ;
    order.fp += numerical.s0 + static_cast<long double>(p) * iy;
    xsums.h += static_cast<long double>(p) * it;
    xsums.hp += it + static_cast<long double>(p) * ity;
    if (LEVEL >= 2) {
      const long double iy2 = static_cast<long double>(y0) * y0 * numerical.s0 +
                              2.0L * y0 * numerical.su + numerical.su2;
      const long double it2 = static_cast<long double>(t0) * t0 * numerical.s0 +
                              2.0L * t0 * numerical.sq + numerical.sq2;
      order.fpp += 2.0L * iy + static_cast<long double>(p) * iy2;
      xsums.k += static_cast<long double>(p) * it2;
    }
  }
  s.s0 += numerical.s0;
  s.su += numerical.su;
  s.su2 += numerical.su2;
  s.sq += numerical.sq;
  s.sq2 += numerical.sq2;
  s.squ += numerical.squ;

  if (!(s.s0 > 0.0L) || !std::isfinite(s.s0) || !(order.f > 0.0L) ||
      !std::isfinite(order.f))
    return out;
  // I/Gamma(p) = (p*I)/Gamma(p+1): this avoids the common 1/p singularity.
  const long double log_d =
      -0.25L * x * x + static_cast<long double>(phi0) + std::log(order.f) -
      static_cast<long double>(finite(loggamma_p1) ? loggamma_p1
                                                   : R::lgammafn(p + 1.0));
  // A = x^2/4 + log D.
  // The -0.25*x*x above and the +0.25*x*x the caller
  // used to add back cancel identically, so build A from the same pieces
  // without ever forming either one.
  out.A = static_cast<double>(
      static_cast<long double>(phi0) + std::log(order.f) -
      static_cast<long double>(finite(loggamma_p1) ? loggamma_p1
                                                   : R::lgammafn(p + 1.0)));
  out.logvalue = static_cast<double>(log_d);
  if (!finite(out.logvalue))
    return out;
  out.ok = true;

  if (LEVEL >= 1) {
    const long double eu = s.su / s.s0;
    const long double eq = s.sq / s.s0;
    const long double fp_over_f = order.fp / order.f;
    const double psi = finite(digamma_p1) ? digamma_p1 : R::digamma(p + 1.0);
    out.dnu = psi - static_cast<double>(fp_over_f);
    const long double mean_t = xsums.h / order.f;
    out.dx = -0.5 * x - static_cast<double>(mean_t);
    // dA/dx = 0.5*x + dx = -mean_t exactly;
    // skip the 0.5*x round trip
    out.Axd = -static_cast<double>(mean_t);
    if (LEVEL >= 2) {
      long double vu = s.su2 / s.s0 - eu * eu;
      long double vq = s.sq2 / s.s0 - eq * eq;
      const long double cqu = s.squ / s.s0 - eq * eu;
      if (vu < 0.0L && vu > -1.0e-18L)
        vu = 0.0L;
      if (vq < 0.0L && vq > -1.0e-18L)
        vq = 0.0L;
      const long double log_f_pp = order.fpp / order.f - fp_over_f * fp_over_f;
      out.dnunu = static_cast<double>(log_f_pp) -
                  (finite(trigamma_p1) ? trigamma_p1 : R::trigamma(p + 1.0));
      // The covariance is most accurate away from zero;
      // direct F/H derivatives avoid its 1/p cancellation for very small p.
      out.dxnu =
          p < 0.01
              ? static_cast<double>(xsums.hp / order.f - mean_t * fp_over_f)
              : static_cast<double>(cqu);
      // The centered-q variance is preferable when Var(t) is close to 1/2.
      out.dxx = -0.5 + static_cast<double>(vq);
    }
  }
  return out;
}

inline int out_size(const Rcpp::NumericVector &nu,
                    const Rcpp::NumericVector &x) {
  if (nu.size() < 1 || x.size() < 1)
    Rcpp::stop("nu and x must have positive length.");
  return std::max(nu.size(), x.size());
}

template <int LEVEL>
Rcpp::DataFrame vectorized(Rcpp::NumericVector nu, Rcpp::NumericVector x,
                           double panel_width, double tail_log_drop,
                           int series_terms) {
  const int n = out_size(nu, x);
  Rcpp::NumericVector out_nu(n), out_x(n), logvalue(n), value(n), dnu(n), dx(n),
      dnunu(n), dxnu(n), dxx(n);
  Rcpp::IntegerVector nodes(n);
  const bool scalar_order = nu.size() == 1;
  const double scalar_p = scalar_order ? -nu[0] : NA_REAL;
  const double loggamma_p1 =
      scalar_order ? R::lgammafn(scalar_p + 1.0) : NA_REAL;
  const double digamma_p1 =
      (scalar_order && LEVEL >= 1) ? R::digamma(scalar_p + 1.0) : NA_REAL;
  const double trigamma_p1 =
      (scalar_order && LEVEL >= 2) ? R::trigamma(scalar_p + 1.0) : NA_REAL;
  for (int i = 0; i < n; ++i) {
    if ((i & 63) == 0)
      Rcpp::checkUserInterrupt();
    const double nui = nu[i % nu.size()], xi = x[i % x.size()];
    const Result z =
        evaluate<LEVEL>(nui, xi, panel_width, tail_log_drop, series_terms,
                        loggamma_p1, digamma_p1, trigamma_p1);
    out_nu[i] = nui;
    out_x[i] = xi;
    logvalue[i] = z.logvalue;
    value[i] = safe_exp(z.logvalue);
    nodes[i] = z.nodes;
    if (LEVEL >= 1) {
      dnu[i] = z.dnu;
      dx[i] = z.dx;
    }
    if (LEVEL >= 2) {
      dnunu[i] = z.dnunu;
      dxnu[i] = z.dxnu;
      dxx[i] = z.dxx;
    }
  }
  if (LEVEL == 0)
    return Rcpp::DataFrame::create(
        Rcpp::Named("nu") = out_nu, Rcpp::Named("x") = out_x,
        Rcpp::Named("logvalue") = logvalue, Rcpp::Named("value") = value,
        Rcpp::Named("nodes") = nodes);
  if (LEVEL == 1)
    return Rcpp::DataFrame::create(
        Rcpp::Named("nu") = out_nu, Rcpp::Named("x") = out_x,
        Rcpp::Named("logvalue") = logvalue, Rcpp::Named("value") = value,
        Rcpp::Named("dnu") = dnu, Rcpp::Named("dx") = dx,
        Rcpp::Named("nodes") = nodes);
  return Rcpp::DataFrame::create(
      Rcpp::Named("nu") = out_nu, Rcpp::Named("x") = out_x,
      Rcpp::Named("logvalue") = logvalue, Rcpp::Named("value") = value,
      Rcpp::Named("dnu") = dnu, Rcpp::Named("dx") = dx,
      Rcpp::Named("dnunu") = dnunu, Rcpp::Named("dxnu") = dxnu,
      Rcpp::Named("dxx") = dxx, Rcpp::Named("nodes") = nodes);
}

template <int LEVEL>
Rcpp::List likelihood_vector(double log_p, Rcpp::NumericVector x,
                             double panel_width, double tail_log_drop,
                             int series_terms) {
  const int n = x.size();
  const double p = std::exp(log_p);
  if (!(p > 0.0) || !finite(p))
    Rcpp::stop("log_p produces an invalid p");
  const double lg = R::lgammafn(p + 1.0);
  const double dg = LEVEL >= 1 ? R::digamma(p + 1.0) : NA_REAL;
  const double tg = LEVEL >= 2 ? R::trigamma(p + 1.0) : NA_REAL;
  Rcpp::NumericVector A(n), Aeta(n), Ax(n), Aetaeta(n), Axeta(n), Axx(n);
  for (int i = 0; i < n; ++i) {
    if ((i & 63) == 0)
      Rcpp::checkUserInterrupt();
    const Result z = evaluate<LEVEL>(-p, x[i], panel_width, tail_log_drop,
                                     series_terms, lg, dg, tg);
    A[i] = z.A;
    if (LEVEL >= 1) {
      Aeta[i] = -p * z.dnu;
      Ax[i] = z.Axd;
    }
    if (LEVEL >= 2) {
      Aetaeta[i] = p * p * z.dnunu - p * z.dnu;
      Axeta[i] = -p * z.dxnu;
      Axx[i] = 0.5 + z.dxx;
    }
  }
  if (LEVEL == 0)
    return Rcpp::List::create(Rcpp::Named("A") = A);
  if (LEVEL == 1)
    return Rcpp::List::create(Rcpp::Named("A") = A, Rcpp::Named("Aeta") = Aeta,
                              Rcpp::Named("Ax") = Ax);
  return Rcpp::List::create(
      Rcpp::Named("A") = A, Rcpp::Named("Aeta") = Aeta, Rcpp::Named("Ax") = Ax,
      Rcpp::Named("Aetaeta") = Aetaeta, Rcpp::Named("Axeta") = Axeta,
      Rcpp::Named("Axx") = Axx);
}

} // namespace pcf_hybrid_rcpp

Rcpp::DataFrame sfa_native::pcf_logD_value_hybrid_cpp(Rcpp::NumericVector nu,
                                                      Rcpp::NumericVector x,
                                                      double panel_width,
                                                      double tail_log_drop,
                                                      int series_terms) {
  return pcf_hybrid_rcpp::vectorized<0>(nu, x, panel_width, tail_log_drop,
                                        series_terms);
}

Rcpp::DataFrame sfa_native::pcf_logD_grad_hybrid_cpp(Rcpp::NumericVector nu,
                                                     Rcpp::NumericVector x,
                                                     double panel_width,
                                                     double tail_log_drop,
                                                     int series_terms) {
  return pcf_hybrid_rcpp::vectorized<1>(nu, x, panel_width, tail_log_drop,
                                        series_terms);
}

Rcpp::DataFrame sfa_native::pcf_logD_hess_hybrid_cpp(Rcpp::NumericVector nu,
                                                     Rcpp::NumericVector x,
                                                     double panel_width,
                                                     double tail_log_drop,
                                                     int series_terms) {
  return pcf_hybrid_rcpp::vectorized<2>(nu, x, panel_width, tail_log_drop,
                                        series_terms);
}

// Direct kernel for the gamma-normal likelihood.
// It returns derivatives of
// A(log(p),x)=x^2/4+log(D_{-p}(x)), avoiding repeated special functions and
// the construction of columns the likelihood never uses.
// deriv_level: 0=value, 1=gradient ingredients, 2=Hessian ingredients.
Rcpp::List sfa_native::pcf_logU_likelihood_hybrid_cpp(
    double log_p, Rcpp::NumericVector x, int deriv_level, double panel_width,
    double tail_log_drop, int series_terms) {
  if (deriv_level == 0)
    return pcf_hybrid_rcpp::likelihood_vector<0>(log_p, x, panel_width,
                                                 tail_log_drop, series_terms);
  if (deriv_level == 1)
    return pcf_hybrid_rcpp::likelihood_vector<1>(log_p, x, panel_width,
                                                 tail_log_drop, series_terms);
  if (deriv_level == 2)
    return pcf_hybrid_rcpp::likelihood_vector<2>(log_p, x, panel_width,
                                                 tail_log_drop, series_terms);
  Rcpp::stop("deriv_level must be 0, 1, or 2");
}

// Centered likelihood kernel shared with TMB.
// q and d=q-z must be formed
// analytically by the caller;
// subtracting rounded q-z defeats the tail fix.
#include "pcf_dual_internal.h"
Rcpp::List sfa_native::pcf_centered_likelihood_cpp(double log_p,
                                                   Rcpp::NumericVector z,
                                                   Rcpp::NumericVector q,
                                                   Rcpp::NumericVector d,
                                                   bool gradient) {
  int n = z.size();
  if (q.size() != n || d.size() != n)
    Rcpp::stop("Centered PCF arguments must have equal lengths.");
  Rcpp::NumericVector A(n), Ae(n), Az(n), Aq(n), Ad(n);
  using sfar_pcf_native::Dual;
  for (int i = 0; i < n; ++i) {
    if ((i & 63) == 0)
      Rcpp::checkUserInterrupt();
    const bool left = z[i] < 0;
    if (gradient) {
      sfar_pcf::Result<Dual> r = sfar_pcf::integral<Dual>(
          Dual::variable(log_p, 0), Dual::variable(z[i], 1), Dual(0), Dual(0),
          left, false, sfar_pcf_native::Value());
      A[i] = r.logvalue.v;
      Ae[i] = r.logvalue.g[0];
      Az[i] = r.logvalue.g[1] - (left ? d[i] : 0);
      Aq[i] = left ? 0 : -q[i];
      Ad[i] = left ? -z[i] - d[i] : 0;
    } else {
      A[i] = sfar_pcf::integral<double>(log_p, z[i], 0, 0, left, false,
                                        sfar_pcf_native::Value())
                 .logvalue;
    }
    A[i] -= left ? d[i] * z[i] + .5 * d[i] * d[i] : .5 * q[i] * q[i];
  }
  return Rcpp::List::create(Rcpp::Named("logvalue") = A,
                            Rcpp::Named("Aeta") = Ae, Rcpp::Named("Az") = Az,
                            Rcpp::Named("Aq") = Aq, Rcpp::Named("Ad") = Ad);
}
