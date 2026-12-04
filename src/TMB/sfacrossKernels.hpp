////////////////////////////////////////////////////////////////////////////////
//
// Single-observation frontier likelihood kernels
//
////////////////////////////////////////////////////////////////////////////////

// Model and notation ----------
// Distributions are conditional on the model covariates.
// Y_i = x_i' beta + V_i - S*U_i, with U_i and V_i independent.
// V_i ~ N(0, sigma_v_i^2).
// S = 1 gives production/profit orientation and S = -1 gives cost orientation.
// eps_i = Y_i - x_i' beta uses the supplied coefficient vector.

// Index conventions ----------
// Wu_i = uHvar.row(i)*delta, Wv_i = vHvar.row(i)*phi.
// sigma_u_i = exp(Wu_i/2), sigma_v_i = exp(Wv_i/2).
// Location families use mu_i = muHvar.row(i)*omega.
// For lognormal, mu_i and sigma_u_i describe log(U_i).
// For the normal families, they describe the parent normal law.
// For uniform, sigma_u_i is the standard deviation of U_i.
// Other scale interpretations are stated beside their distribution kernels.
// The scaling truncated normal uses mu_i = tau*exp(usca_i) and
// sigma_u_i = exp(cu/2 + usca_i), with usca_i excluding the intercept.

// Kernel contract ----------
// Each ll_* kernel returns one unweighted log-density contribution.
// Likelihood wrappers apply observation weights and accumulate the positive log
// likelihood, leaving the optimizer adapter to choose its maximization sign.
// Density formulas below omit observation indices and apply for u > 0, unless
// a finite uniform interval is stated.
// Values at individual endpoints do not affect a continuous distribution.
// phi0/Phi0 denote the standard normal density/CDF, distinct from coefficients
// phi.
// Legacy model labels include scaling truncated normal as a separate variant.

// Numerical derivatives ----------
// Stable log sums, scaled normal tails and posterior moment identities are
// shared across the distribution kernels.
// Parameter-dependent CondExp branches keep both expressions finite.
// Fixed-data branches and numerical summation choices require their own checks.
// GL and GJ atomics include the changing nodes and normalized probabilities.
// SL differentiates its own finite sum at fixed uniform/QMC draws.
// The Gamma and Nakagami SL routes use truncated-normal importance proposals.
// Their weight second moments require P > 1/2 and m > 1/4, respectively.
// A proper prior by itself does not ensure finite importance-weight variance.
// The R files contain the corresponding moments and coefficient conventions.

#ifndef sfacrossKernels_hpp
#define sfacrossKernels_hpp

#include "../numerics/qmc_internal.h"
#include "beta_quantile_tmb.hpp"
#include "gquad_tmb.hpp"
#include "pcf_hybrid_tmb.hpp"

namespace sfa_kernel {

// asinh is not available for CppAD AD types.
// asinh is odd, so evaluate it on
// |y|, where y + sqrt(y^2+1) has no cancellation, and restore the sign.
// The
// derivative is 1/sqrt(y^2+1) on both branches, so there is no kink at 0.
// Only log, sqrt and CondExpGe are used: CppAD's log1p/expm1 sit behind the
// same C++11 guard as asinh and must be assumed missing too.
template <class Type> Type sfa_log1p_positive(const Type &x) {
  Type small = CppAD::CondExpLt(x, Type(1e-4), x, Type(0));
  Type large = CppAD::CondExpGt(x, Type(1e-4), x, Type(1e-4));
  Type series =
      small *
      (Type(1) +
       small * (Type(-.5) +
                small * (Type(1.0 / 3) +
                         small * (Type(-.25) +
                                  small * (Type(.2) - small / Type(6))))));
  return CppAD::CondExpLt(x, Type(1e-4), series, log(Type(1) + large));
}
template <class Type> Type sfa_asinh(const Type &y) {
  Type ay = CppAD::CondExpGe(y, Type(0), y, -y), r = sqrt(Type(1) + ay * ay);
  Type value = sfa_log1p_positive(ay + ay * (ay / (r + Type(1))));
  return CppAD::CondExpGe(y, Type(0), value, -value);
}
template <class Type> Type sfa_acosh1p(const Type &c) {
  return Type(2) * sfa_asinh(sqrt(c) / sqrt(Type(2)));
}

// 0.5 * log(2 * pi)
template <class Type> inline Type half_log_2pi() {
  return Type(0.9189385332046727417803297364056176);
}

// ---- log(Phi(x)) ----------
// Direct below the cutoff underflows: Phi(-38) is already 2.9e-316.
// The tail uses Phi(x) = phi(x)/(-x) * (1 - 1/x^2 + 3/x^4 - 15/x^6 + ...).
template <class Type> Type log_pnorm(Type x) {
  const Type cut = Type(-30.0);
  Type xd = CppAD::CondExpLt(x, cut, cut, x); // clamped for the direct arm
  Type xs = CppAD::CondExpLt(x, cut, x, cut); // clamped for the series arm
  Type direct = log(pnorm(xd));
  Type u = Type(1.0) / (xs * xs);
  Type poly = u * (Type(-1.0) +
                   u * (Type(3.0) + u * (Type(-15.0) +
                                         u * (Type(105.0) - Type(945.0) * u))));
  // |poly| < 1.2e-3 at the cutoff, so log(1 + poly) is as good as log1p here
  Type series = -Type(0.5) * xs * xs - half_log_2pi<Type>() - log(-xs) +
                log(Type(1.0) + poly);
  return CppAD::CondExpLt(x, cut, series, direct);
}

// ---- 0.5 * x^2 + log(Phi(x)) ----------
// This combination is what every exponential-type density contributes after
// convolution with the normal.
// It is given its own branch rather than being assembled from log_pnorm,
// because in the tail the two pieces are both of size x^2/2 and cancel down to
// a result of size log|x|.
template <class Type> Type lg_pnorm(Type x) {
  const Type cut = Type(-30.0);
  Type xd = CppAD::CondExpLt(x, cut, cut, x);
  Type xs = CppAD::CondExpLt(x, cut, x, cut);
  Type direct = Type(0.5) * xd * xd + log(pnorm(xd));
  Type u = Type(1.0) / (xs * xs);
  Type poly = u * (Type(-1.0) +
                   u * (Type(3.0) + u * (Type(-15.0) +
                                         u * (Type(105.0) - Type(945.0) * u))));
  Type series = -half_log_2pi<Type>() - log(-xs) + log(Type(1.0) + poly);
  return CppAD::CondExpLt(x, cut, series, direct);
}

// ---- log(1 - exp(x)) for x < 0 ----------
// logspace_sub(0, x) is exactly this and is already an atomic with correct
// derivatives.
// The clamp keeps x strictly negative: at x = 0 the density of
// a two-component model is zero and the result would be -Inf.
template <class Type> Type log1mexp(Type x) {
  Type xc = CppAD::CondExpGt(x, Type(-1e-14), Type(-1e-14), x);
  return logspace_sub(Type(0.0), xc);
}

// ---- z + phi(z)/Phi(z), the "Mills residual" ----------
// Needed by the Lindley kernel.
// Computing it as written cancels two numbers of size |z| to leave a result of
// size 1/|z|, so the tail uses the series
// (1 - 2u + 10u^2 - 74u^3 + 706u^4 - 8162u^5)/(-z) with u = 1/z^2.
template <class Type> Type mills_residual(Type z, Type lg) {
  const Type cut = Type(-25.0);
  Type zs = CppAD::CondExpLt(z, cut, z, cut);
  Type direct = exp(-half_log_2pi<Type>() - lg) + z;
  Type u = Type(1.0) / (zs * zs);
  Type series =
      (Type(1.0) +
       u * (Type(-2.0) +
            u * (Type(10.0) +
                 u * (Type(-74.0) + u * (Type(706.0) - Type(8162.0) * u))))) /
      (-zs);
  return CppAD::CondExpLt(z, cut, series, direct);
}

// convenience overload
template <class Type> Type mills_residual(Type z) {
  return mills_residual(z, lg_pnorm(z));
}

// ---- g(z) = 1 + z * d(z) ----------
// Companion to the Mills residual, needed by the Rayleigh and Lindley
// conditional means.
// In the left tail 1 + z*d cancels to order 1/z^2, so it
// gets the matching series 2u - 10u^2 + 74u^3 - 706u^4 + 8162u^5, u = 1/z^2.
template <class Type> Type mills_g(Type z, Type lg) {
  const Type cut = Type(-25.0);
  Type zs = CppAD::CondExpLt(z, cut, z, cut);
  Type direct = Type(1.0) + z * mills_residual(z, lg);
  Type u = Type(1.0) / (zs * zs);
  Type series =
      u * (Type(2.0) +
           u * (Type(-10.0) +
                u * (Type(74.0) + u * (Type(-706.0) + Type(8162.0) * u))));
  return CppAD::CondExpLt(z, cut, series, direct);
}
template <class Type> Type mills_g(Type z) { return mills_g(z, lg_pnorm(z)); }

// ---- lg_pnorm(a) - lg_pnorm(b) for a > b ----------
// Subtracting the two directly is the single worst step in these models.
// lg_pnorm(a) is of size a^2/2, so for |a| around 1e8 its ulp is already
// larger than the difference being sought and the result is pure noise.
// Since d/dx lg_pnorm(x) = x + phi(x)/Phi(x) = mills_residual, the midpoint
// rule returns the difference directly.
// It is exact when the integrand is linear, which is precisely the large-|x|
// regime where the subtraction fails.
// `gap` = a - b must be supplied analytically.
// Computing it as a - b is
// itself catastrophic: a and b share a large term (S*eps/sigma_v) and differ
// only by a multiple of sigma_v/sigma_u, which disappears below the ulp of a.
template <class Type>
Type lg_pnorm_gap(Type a, Type gap, Type lg_a, Type lg_b) {
  Type mid = a - Type(0.5) * gap;
  Type by_mid = gap * mills_residual(mid, lg_pnorm(mid));
  Type raw = lg_a - lg_b;
  // Pick whichever has the smaller error.
  // Relative error of the subtraction is about eps*|lg_a|/by_mid;
  // of the midpoint rule about gap^2/(12*(1+mid^2)), since lg_pnorm'' stays
  // bounded on that scale.
  // Cross-multiplying gives:
  return CppAD::CondExpLt(gap * gap * by_mid,
                          Type(1.2e-15) * sqrt(Type(1.0) + lg_a * lg_a) *
                              (Type(1.0) + mid * mid),
                          by_mid, raw);
}

// ---- log(Phi(hi)) - log(Phi(lo)) for hi > lo ----------
// Same construction with d/dx log(Phi(x)) = phi(x)/Phi(x).
// Needed by the
// uniform model, where the support can be far narrower than sigma_v and the two
// log-probabilities then agree to every digit they carry.
// `gap` = hi - lo supplied analytically, for the same reason.
template <class Type>
Type log_pnorm_gap(Type lo, Type gap, Type lp_lo, Type lp_hi) {
  Type mid = lo + Type(0.5) * gap;
  Type by_mid = gap * exp(-half_log_2pi<Type>() - lg_pnorm(mid));
  Type raw = lp_hi - lp_lo;
  return CppAD::CondExpLt(gap * gap * by_mid,
                          Type(1.2e-15) * sqrt(Type(1.0) + lp_hi * lp_hi) *
                              (Type(1.0) + mid * mid),
                          by_mid, raw);
}

// ---- log(1 - exp(-delta)) for delta > 0 ----------
template <class Type> Type log1mexp_pos(Type delta) {
  Type d = CppAD::CondExpLt(delta, Type(1e-300), Type(1e-300), delta);
  return logspace_sub(Type(0.0), -d);
}

// ---- log(phi(z) + z * Phi(z)) ----------
// The Rayleigh kernel.
// The two terms cancel to order 1/z^2 and both underflow
// past z = -38, so the tail uses phi(z) * u * (1 - 3u + 15u^2 - 105u^3 +
// 945u^4).
template <class Type> Type log_h1(Type z) {
  const Type cut = Type(-25.0);
  Type zd = CppAD::CondExpLt(z, cut, cut, z);
  Type zs = CppAD::CondExpLt(z, cut, z, cut);
  Type direct = log(dnorm(zd, Type(0.0), Type(1.0), false) + zd * pnorm(zd));
  Type u = Type(1.0) / (zs * zs);
  const double c[] = {1,      -3,     15,       -105,     945,
                      -10395, 135135, -2027025, 34459425, -654729075};
  Type p = Type(c[9]);
  for (int j = 8; j >= 0; --j)
    p = Type(c[j]) + u * p;
  Type series = dnorm(zs, Type(0), Type(1), true) - Type(2) * log(-zs) + log(p);
  return CppAD::CondExpLt(z, cut, series, direct);
}

// ---- shared piece of every exponential-tilt family ----------
// Returns -0.5*esv^2 + lg_pnorm(a) where a = -(k + esv).
// Both forms below are
// algebraically identical;
// the first cancels when a >= 0 and the second when
// a < 0, because 0.5*a^2 - 0.5*esv^2 = k*esv + 0.5*k^2.
template <class Type> Type tilt_core(Type a, Type k, Type esv, Type lg_a) {
  Type esv_d =
      CppAD::CondExpLt(a, Type(0.0), esv, Type(0.0)); // finite in both arms
  Type form_neg = lg_a - Type(0.5) * esv_d * esv_d;
  Type form_pos = log_pnorm(a) + k * esv + Type(0.5) * k * k;
  return CppAD::CondExpLt(a, Type(0.0), form_neg, form_pos);
}

template <class Type> Type exp_cap(const Type &l) {
  const Type hi = Type(300.0);
  return exp(CppAD::CondExpGt(l, hi, hi, l));
}

inline double exp_cap_d(double l) { return std::exp(l > 300.0 ? 300.0 : l); }

// log phi(x)
template <class Type> Type log_phi(const Type &x) {
  return -Type(0.5) * x * x - half_log_2pi<Type>();
}

inline double half_log_2pi_d() { return 0.9189385332046727417803297364056176; }

// Shared close-rate kernels.
// The nodes integrate over the rate interval, not over a truncated inefficiency
// support.
inline double edge_gl_x(int j) {
  const double x[] = {.019855071751231884, .10166676129318663,
                      .2372337950418355,   .4082826787521751,
                      .5917173212478249,   .7627662049581645,
                      .8983332387068134,   .9801449282487681};
  return x[j];
}
inline double edge_gl_w(int j) {
  const double w[] = {.05061426814518813, .11119051722668724,
                      .15685332293894365, .18134189168918099,
                      .18134189168918099, .15685332293894365,
                      .11119051722668724, .05061426814518813};
  return w[j];
}
template <class Type> Type edge_h1_poly(Type v, bool numerator = false) {
  const double c[] = {1,      -3,     15,       -105,     945,
                      -10395, 135135, -2027025, 34459425, -654729075};
  Type p = Type(c[9] * (numerator ? 10 : 1));
  for (int j = 8; j >= 0; --j)
    p = Type(c[j] * (numerator ? j + 1 : 1)) + v * p;
  return p;
}
template <class Type> Type edge_lg_h1(Type z) {
  Type zd = CppAD::CondExpLt(z, Type(-25), Type(-25), z);
  Type zs = CppAD::CondExpLt(z, Type(-25), z, Type(-25));
  Type v = (Type(1) / zs) * (Type(1) / zs);
  Type direct = Type(.5) * zd * zd + log_h1(zd);
  Type tail = -half_log_2pi<Type>() - Type(2) * log(-zs) + log(edge_h1_poly(v));
  return CppAD::CondExpLt(z, Type(-25), tail, direct);
}
template <class Type> Type edge_h1_mean(Type z) {
  Type zp = CppAD::CondExpGe(z, Type(0), z, Type(0));
  Type positive =
      zp + Type(1) / (zp + exp(-half_log_2pi<Type>() - lg_pnorm(zp)));
  Type zm = CppAD::CondExpLt(z, Type(-25), Type(-25),
                             CppAD::CondExpGt(z, Type(0), Type(0), z));
  Type phi = dnorm(zm, Type(0), Type(1), false), Phi = pnorm(zm);
  Type middle = ((zm * zm + Type(1)) * Phi + zm * phi) / (phi + zm * Phi);
  Type zs = CppAD::CondExpLt(z, Type(-25), z, Type(-25));
  Type v = (Type(1) / zs) * (Type(1) / zs);
  Type tail = Type(-2) / zs * edge_h1_poly(v, true) / edge_h1_poly(v);
  return CppAD::CondExpGe(z, Type(0), positive,
                          CppAD::CondExpLt(z, Type(-25), tail, middle));
}
template <class Type> struct edge_we_state {
  Type ll, mean;
};
template <class Type>
edge_we_state<Type> edge_we_close(Type Wu, Type Wv, Type eps, Type S,
                                  Type log_alpha, Type delta_small) {
  Type r = exp((Wv - Wu) / Type(2)), q = S * eps * exp(-Wv / Type(2));
  Type logs[8], means[8];
  for (int j = 0; j < 8; ++j) {
    Type rate = r + delta_small * Type(edge_gl_x(j));
    Type z = -(q + rate);
    Type qp = CppAD::CondExpLt(z, Type(0), q, Type(0));
    Type zn = CppAD::CondExpLt(z, Type(0), z, Type(0));
    Type zp = CppAD::CondExpGe(z, Type(0), z, Type(0));
    Type negative = edge_lg_h1(zn) - Type(.5) * qp * qp;
    Type positive = log_h1(zp) + rate * (q + Type(.5) * rate);
    logs[j] = Type(std::log(edge_gl_w(j))) +
              CppAD::CondExpLt(z, Type(0), negative, positive);
    means[j] = edge_h1_mean(z);
  }
  Type total = logs[0];
  for (int j = 1; j < 8; ++j)
    total = logspace_add(total, logs[j]);
  Type mean = Type(0);
  for (int j = 0; j < 8; ++j)
    mean += exp(logs[j] - total) * means[j];
  edge_we_state<Type> out;
  out.ll = logspace_add(Type(0), log_alpha) + Wv / Type(2) - Wu + total;
  out.mean = exp(Wv / Type(2)) * mean;
  return out;
}

// ===================================================================
// Model kernels.
// Each returns the log-likelihood of one observation.
// ===================================================================

// Half-normal distribution ----------
// R convention: R/sfacross-hnormal.R.
// phi0 denotes the standard normal density.
// f_U(u) = 2*phi0(u/sigma_u)/sigma_u.
// The parent normal has mean zero and standard deviation sigma_u > 0.
// sigma_u^2 is the parent variance, rather than Var(U).
// Parameter order in the likelihood wrapper: beta, delta, phi.

// --- Model 1: half normal ----------
template <class Type> Type ll_hnormal(Type Wu, Type Wv, Type eps, Type S) {
  Type lss = logspace_add(Wu, Wv);
  Type se = eps * eps * exp(-lss);
  Type a = exp(Type(0.5) * (Wu - Wv - lss)); // lambda / sigma
  Type z = -S * eps * a;
  return log(Type(2.0)) - Type(0.5) * lss - half_log_2pi<Type>() -
         Type(0.5) * se + log_pnorm(z);
}

// Exponential distribution ----------
// R convention: R/sfacross-exponential.R.
// f_U(u) = exp(-u/sigma_u)/sigma_u, with sigma_u > 0.
// sigma_u is both the mean and standard deviation of U.
// Its rate is 1/sigma_u.
// Parameter order in the likelihood wrapper: beta, delta, phi.

// --- Model 2: exponential ----------
template <class Type> Type ll_exponential(Type Wu, Type Wv, Type eps, Type S) {
  Type isu = exp(Type(-0.5) * Wu);
  Type isv = exp(Type(-0.5) * Wv);
  Type r = isu / isv; // sigma_v / sigma_u
  Type esv = S * eps * isv;
  Type z = -esv - r;
  Type core = tilt_core(z, r, esv, lg_pnorm(z));
  return Type(-0.5) * Wu + core;
}

// Rayleigh distribution ----------
// R convention: R/sfacross-rayleigh.R.
// f_U(u) = u*exp(-u^2/(2*sigma_u^2))/sigma_u^2, with sigma_u > 0.
// sigma_u is the Rayleigh scale, rather than the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi.

// --- Model 3: Rayleigh ----------
template <class Type> Type ll_rayleigh(Type Wu, Type Wv, Type eps, Type S) {
  Type lss = logspace_add(Wu, Wv);
  Type r_u = invlogit(Wu - Wv);
  Type lsst = Type(0.5) * (Wu + Wv - lss); // log(sigmastar)
  Type z = -r_u * S * eps / exp(lsst);
  Type q = S * eps * exp(-Wv / Type(2));
  Type se = (eps * exp(-lss / Type(2))) * (eps * exp(-lss / Type(2)));
  Type zn = CppAD::CondExpLt(z, Type(0), z, Type(0));
  Type zp = CppAD::CondExpGe(z, Type(0), z, Type(0));
  Type qn = CppAD::CondExpLt(z, Type(0), q, Type(0));
  Type negative = edge_lg_h1(zn) - qn * qn / Type(2);
  Type positive = log_h1(zp) - se / Type(2);
  return -Wu - Wv / Type(2) + Type(2) * lsst +
         CppAD::CondExpLt(z, Type(0), negative, positive);
}

// Truncated normal distribution ----------
// R convention: R/sfacross-tnormal.R.
// phi0 and Phi0 denote the standard normal density and CDF.
// f_U(u) = phi0((u - mu)/sigma_u) / [sigma_u*Phi0(mu/sigma_u)].
// The parent normal has a real location mu and standard deviation sigma_u > 0.
// U is the parent draw conditional on being nonnegative.
// mu is a parent location, rather than E[U].
// sigma_u^2 is the parent variance, rather than Var(U).
// Parameter order in the likelihood wrapper: beta, omega, delta, phi.

// Truncated-normal convolution, with scaled normal tails for negative location.
// z^2 + (mu+S*eps)^2/(su^2+sv^2) = m^2 + eps^2/sv^2.
// Cancel these quadratic terms algebraically, before evaluating the tails.
template <class Type>
Type ll_tnormal_core(Type mu, Type Wu, Type Wv, Type eps, Type S, Type m,
                     Type lp_m) {
  Type lss = logspace_add(Wu, Wv);
  Type ru = invlogit(Wu - Wv), rv = invlogit(Wv - Wu);
  Type sr = exp((Wu - lss) / Type(2)), tr = exp((Wv - lss) / Type(2));
  Type q = S * eps * exp(-Wv / Type(2));
  Type mr = CppAD::CondExpLt(m, Type(0), Type(0), m);
  Type mur = CppAD::CondExpLt(m, Type(0), Type(0), mu);
  Type zr = mr * tr - q * sr;
  Type vr = (mur + S * eps) * exp(-lss / Type(2));
  Type lpr = CppAD::CondExpLt(m, Type(0), -log(Type(2)), lp_m);
  Type regular = -lss / Type(2) - half_log_2pi<Type>() - vr * vr / Type(2) +
                 log_pnorm(zr) - lpr;
  Type mn = CppAD::CondExpLt(m, Type(0), m, Type(-1));
  Type z = mn * tr - q * sr;
  Type zn = CppAD::CondExpLt(z, Type(0), z, Type(0));
  Type zp = CppAD::CondExpGe(z, Type(0), z, Type(0));
  Type base = -lss / Type(2) - half_log_2pi<Type>() - lg_pnorm(mn);
  Type negative = base - q * q / Type(2) + lg_pnorm(zn);
  Type aq = CppAD::CondExpGe(q, Type(0), q, -q);
  Type difference = mn * tr - aq * rv / (Type(1) + sr);
  Type positive = base + difference * (aq + zp) / Type(2) + log_pnorm(zp);
  Type tail = CppAD::CondExpLt(z, Type(0), negative, positive);
  // A signed midpoint integral retains nearly equal CDF arguments, including
  // the mu=0, vanishing-scale case.
  // Its error is third order in the shift.
  Type delta = -m * ru / (Type(1) + tr) - q * sr;
  Type adelta = CppAD::CondExpGe(delta, Type(0), delta, -delta);
  Type am = CppAD::CondExpGe(m, Type(0), m, -m);
  Type size = adelta * (Type(1) + am);
  Type dc = CppAD::CondExpLt(size, Type(1e-4), delta, Type(0));
  Type mc = CppAD::CondExpLt(size, Type(1e-4), m, Type(0));
  Type mid = mc + dc / Type(2);
  Type mills_mid = exp(-half_log_2pi<Type>() - lg_pnorm(mid));
  Type v = (mu + S * eps) * exp(-lss / Type(2));
  Type close =
      -lss / Type(2) - half_log_2pi<Type>() - v * v / Type(2) + dc * mills_mid;
  Type general = CppAD::CondExpLt(m, Type(0), tail, regular);
  return CppAD::CondExpLt(size, Type(1e-4), close, general);
}

// --- Model 4: truncated normal ----------
template <class Type>
Type ll_tnormal(Type mu, Type Wu, Type Wv, Type eps, Type S) {
  Type m = mu * exp(-Wu / Type(2));
  return ll_tnormal_core(mu, Wu, Wv, eps, S, m, log_pnorm(m));
}

// Scaling truncated normal distribution ----------
// R convention: R/sfacross-tnormal-scaling.R.
// phi0 and Phi0 denote the standard normal density and CDF.
// f_U(u) = phi0((u - mu)/sigma_u) / [sigma_u*Phi0(mu/sigma_u)].
// The parent normal has a real location mu and standard deviation sigma_u > 0.
// U is the parent draw conditional on being nonnegative.
// The links below constrain the location-to-scale ratio to be constant.
// mu is a parent location and sigma_u^2 is a parent variance.
// Parameter order in the likelihood wrapper: beta, delta, tau, cu, phi.
// mu_i = tau*exp(usca_i), Wu_i = cu + 2*usca_i.

// --- Model 5: truncated normal with the scaling property ----------
// The prior ratio and its log CDF are constant across scaling observations.
template <class Type>
Type ll_tnormalscaling(Type usca, Type tau, Type cu, Type Wv, Type eps, Type S,
                       Type log_pnorm_m0) {
  return ll_tnormal_core(tau * exp(usca), cu + Type(2) * usca, Wv, eps, S,
                         tau * exp(-cu / Type(2)), log_pnorm_m0);
}

// Generalized exponential is weighted exponential at alpha = 1.
// Declare it before its later definition.
template <class Type>
Type ll_wexponential(Type Wu, Type Wv, Type eps, Type S, Type log_alpha);

// Generalized exponential distribution ----------
// R convention: R/sfacross-generalized-exponential.R.
// For w = u/sigma_u,
// f_U(u) = 2*exp(-w)*(1 - exp(-w))/sigma_u, with sigma_u > 0.
// This is the exponentiated-exponential family with shape fixed at two.
// The only inefficiency parameter is sigma_u, which is a scale.
// Parameter order in the likelihood wrapper: beta, delta, phi.

// --- Model 6: generalized exponential, fixed GE shape 2 ----------
template <class Type> Type ll_genexpo(Type Wu, Type Wv, Type eps, Type S) {
  return ll_wexponential(Wu, Wv, eps, S, Type(0));
}

// Truncated skewed Laplace distribution ----------
// R convention: R/sfacross-truncated-skewed-laplace.R.
// For w = u/sigma_u,
// f_U(u) = (1 + lambda)*exp(-w)*(2 - exp(-lambda*w)) /
//          [(1 + 2*lambda)*sigma_u].
// Parameters satisfy sigma_u > 0 and lambda > 0.
// sigma_u is a scale parameter, rather than the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_lambda.
// lambda = exp(log_lambda).

// --- Model 7: truncated skewed Laplace, positive mixture ----------
template <class Type>
Type ll_tsl(Type Wu, Type Wv, Type eps, Type S, Type log_lambda) {
  Type ld1 = logspace_add(Type(0), log_lambda);
  Type ld2 = logspace_add(Type(0), log(Type(2)) + log_lambda);
  Type e = ld1 - ld2 + ll_exponential(Wu, Wv, eps, S);
  Type w = log_lambda - ld2 + ll_wexponential(Wu, Wv, eps, S, log_lambda);
  return logspace_add(e, w);
}

// Weibull distribution ----------
// R convention: R/sfacross-weibull.R.
// For w = u/sigma_u,
// f_U(u) = k*w^(k - 1)*exp(-w^k)/sigma_u.
// Parameters satisfy sigma_u > 0 and k > 0.
// sigma_u is the Weibull scale, rather than the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_k.
// k = exp(log_k).

// --- Model 8: weibull distribution ----------
// --- 8a: plain Gauss-Laguerre, fixed rule ----------
// log_g = log(x_q)/k.
// Node-only, so it is built once per objective
// evaluation rather than once per observation.
template <class Type>
void weibull_gl_prepare(const vector<Type> &gl_log_x, Type log_k,
                        vector<Type> &log_g) {
  const int Q = gl_log_x.size();
  Type inv_k = exp(-log_k);
  log_g.resize(Q);
  for (int q = 0; q < Q; ++q)
    log_g(q) = inv_k * gl_log_x(q);
}

// --- 8b: exp-sinh double exponential ----------
// de_log_base_weight is the exp-sinh weight with its Jacobian factor x
// DIVIDED OUT (log_base_weight = logw - log_x).
// The Weibull weight is
// e^(-x) with no power of x, so the node term is
//   logw - x  =  log_base_weight + log_x - x.
template <class Type>
void weibull_de_prepare(const vector<Type> &de_x, const vector<Type> &de_log_x,
                        const vector<Type> &de_log_base_weight, Type log_k,
                        vector<Type> &log_g, vector<Type> &node_kernel) {
  const int Q = de_x.size();
  Type inv_k = exp(-log_k);
  log_g.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    log_g(q) = inv_k * de_log_x(q);
    node_kernel(q) = de_log_base_weight(q) + de_log_x(q) - de_x(q);
  }
}

// --- shared quadrature kernel for 8a and 8b ----------
// The maximum is taken in double, off the tape, and the terms are then summed
// with plain exp, as in the gamma and Nakagami kernels: a sequential
// logspace_add would be one atomic per node per observation.
// Scaling by a constant is algebraically exact, so the off-tape maximum
// approximates nothing.
// The term achieving it enters the sum as exp(0), so the sum is bounded below
// by 1 and log(s) cannot be -Inf.
template <class Type>
Type ll_quad_logimage(Type Wu, Type Wv, Type eps, Type S,
                      const vector<Type> &node_kernel,
                      const vector<Type> &log_g) {
  const int Q = node_kernel.size();
  // exp_cap on 1/sigma_v as well: Wv unbounded below sends eps/sigma_v to Inf
  // and makes A nonfinite the same way the node does.
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double lsusv_d = asDouble(log_susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A = esv_d + S_d * exp_cap_d(lsusv_d + asDouble(log_g(q)));
    const double lt = asDouble(node_kernel(q)) - 0.5 * A * A - half_log_2pi_d();
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type s = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = esv + S * exp_cap(log_susv + log_g(q));
    s += exp(node_kernel(q) + log_phi(A) - Type(m));
  }
  return -Wv / Type(2.0) + Type(m) + log(s);
}

// --- 8c: simulated likelihood, streaming ----------
// u is drawn from its own prior by inverse CDF: T = -log(1-H) ~ Exp(1) and
// u = sigma_u T^(1/k).
// The averaged integrand is phi(A), bounded by
// 1/sqrt(2 pi), so unlike the gamma SL -- which completes the square and
// averages the unbounded weight Z^(P-1), with infinite variance for
// P <= 0.5 -- this estimator has finite variance for every k > 0.
// It is
// the "draw u by inverse CDF and average the normal density" simulator that the
// gamma SL comment above records as five orders of magnitude better;
// here it is the only one needed.
// Its weakness is the mirror image: it is a prior sample, so when sigma_v is
// small next to sigma_u the factor phi(A) is a narrow spike in u and almost
// every draw lands where it is zero.
// Same resolution floor as the quadrature routes, showing up as variance rather
// than as bias.
template <class Type>
Type ll_weibull_sl(Type Wu, Type Wv, Type eps, Type S, Type log_k,
                   const sfar_qmc::DrawStream &draws, int i, int Nsim,
                   Type log_Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type inv_k = exp(-log_k);

  // Streaming log-sum-exp with a double running maximum: every rescale is a
  // multiplication by a constant, and the tape carries one exp per draw instead
  // of one logspace_add atomic per draw.
  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sum_scaled = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    // the draw is a double constant to AD;
    // guard the open endpoints
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    // log of an Exp(1) draw: a double constant, so T carries no tape
    const Type log_T = Type(std::log(-std::log1p(-H)));
    Type A = esv + S * exp_cap(log_susv + inv_k * log_T);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    // unreachable while exp_cap is in place, since log_phi of a finite A is
    // finite;
    // kept so that removing the cap fails loudly rather than silently returning
    // NaN
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d))
        sum_scaled *= Type(std::exp(max_log_d - lt_d));
      max_log_d = lt_d;
    }
    sum_scaled += exp(log_term - Type(max_log_d));
  }
  return -Wv / Type(2.0) + Type(max_log_d) + log(sum_scaled) - log_Nsim;
}

// Lognormal distribution ----------
// R convention: R/sfacross-lognormal.R.
// phi0 denotes the standard normal density.
// f_U(u) = phi0((log(u) - mu)/sigma_u)/(u*sigma_u).
// log(U) ~ N(mu, sigma_u^2), with mu real and sigma_u > 0.
// mu is the log-location and sigma_u is the standard deviation of log(U).
// sigma_u^2 is Var(log(U)), rather than Var(U).
// The median of U is exp(mu).
// Parameter order in the likelihood wrapper: beta, omega, delta, phi.

// --- Model 9: lognormal ----------
// u ~ LogNormal(mu, sigma_u^2), so with sigma_u = exp(Wu/2),
//   ll_i = -Wv/2 + log Integral_0^inf f_LN(u) phi(A_i(u)) du
//   A_i(u) = (eps_i + S u) / sigma_v,i
// THE TWO QUADRATURE ROUTES ARE NOT ONE KERNEL, unlike the Weibull's GL and
// DE.
// Gauss-Hermite substitutes log u = mu + sqrt(2) sigma_u x, which turns
// f_LN(u) du into (1/sqrt(pi)) e^(-x^2) dx exactly -- the density vanishes
// into the weight and the node image carries the observation through sigma_u.
// The exp-sinh rule integrates in u itself, so the nodes are fixed and the
// density stays in the integrand, which puts the observation in the WEIGHT
// instead.
// One kernel each.
// THE CAP.
// The quantity entering A is u/sigma_v, and that is what can
// overflow -- not u.
// The exp-sinh rule reaches log u = 473, so A*A passes
// 1.8e308 for sigma_v below about 1e-26.
// exp_cap bounds the image at
// exp(300) = 1.9e130, whose square still fits;
// a capped node has
// phi(A) = 0 to hundreds of digits, so it drops out of the sum rather than
// making it nonfinite.
// As in the gamma, Nakagami and Weibull kernels the maximum of the log terms is
// taken in double, off the tape, and the terms are then summed with plain exp.
// A sequential logspace_add would be one atomic per node per observation.
// Scaling by a constant is algebraically exact, so the off-tape maximum
// approximates nothing, and the term achieving it enters as exp(0), so the sum
// is bounded below by 1 and log(s) cannot be -Inf.

// --- 9a: Gauss-Hermite, fixed rule, physicists' convention ----------
// gH_logw are the logs of weights integrating exp(-x^2), so they sum to
// sqrt(pi);
// the -log(pi)/2 that normalises them is folded into the return.
template <class Type>
Type ll_lognormal_gh(Type mu, Type Wu, Type Wv, Type eps, Type S,
                     const vector<Type> &gH_x, const vector<Type> &gH_logw) {
  const int Q = gH_x.size();
  Type esv = eps / exp(Type(0.5) * Wv);
  Type su = exp(Type(0.5) * Wu);
  const Type rt2 = Type(1.4142135623730950488016887242097);
  // log of the node image u/sigma_v
  Type base = mu - Type(0.5) * Wv;

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double base_d = asDouble(base), su_d = asDouble(su);
  const double rt2_d = 1.4142135623730950488016887242097;
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A =
        esv_d + S_d * exp_cap_d(base_d + rt2_d * su_d * asDouble(gH_x(q)));
    const double lt = asDouble(gH_logw(q)) - 0.5 * A * A - half_log_2pi_d();
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type s = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = esv + S * exp_cap(base + rt2 * su * gH_x(q));
    s += exp(gH_logw(q) + log_phi(A) - Type(m));
  }
  // 0.5 * log(pi), as a literal: M_PI is not portably visible here
  const Type half_log_pi = Type(0.5723649429247000870717136756765293);
  return -Wv / Type(2.0) - half_log_pi + Type(m) + log(s);
}

// --- 9b: exp-sinh double exponential, integrating in u ----------
// de_log_base_weight is the exp-sinh weight with its Jacobian factor u
// DIVIDED OUT (log_base_weight = logw - log_x).
// That Jacobian is exactly
// the 1/u in the lognormal density, so NEITHER is put back: what is left per
// node is
//   log_base_weight - Wu/2 + log phi((log u - mu)/sigma_u) + log phi(A),
// and the -Wu/2 comes out of the sum into the return.
// Retain physical DE log-nodes;
// only the final dimensionless normal image is capped.
template <class Type>
void lognormal_de_prepare(const vector<Type> &de_log_x, vector<Type> &log_u) {
  const int Q = de_log_x.size();
  log_u.resize(Q);
  for (int q = 0; q < Q; ++q)
    log_u(q) = de_log_x(q);
}

template <class Type>
Type ll_lognormal_de(Type mu, Type Wu, Type Wv, Type eps, Type S,
                     const vector<Type> &log_u,
                     const vector<Type> &de_log_base_weight) {
  const int Q = log_u.size();
  Type esv = eps / exp(Type(0.5) * Wv);
  Type inv_su = exp(Type(-0.5) * Wu);
  Type shift = Type(-0.5) * Wv;

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double shift_d = asDouble(shift), mu_d = asDouble(mu);
  const double isu_d = asDouble(inv_su);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double lu = asDouble(log_u(q));
    const double A = esv_d + S_d * exp_cap_d(lu + shift_d);
    const double z = (lu - mu_d) * isu_d;
    const double lt = asDouble(de_log_base_weight(q)) - 0.5 * z * z -
                      0.5 * A * A - 2.0 * half_log_2pi_d();
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type s = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = esv + S * exp_cap(log_u(q) + shift);
    Type z = (log_u(q) - mu) * inv_su;
    s += exp(de_log_base_weight(q) + log_phi(z) + log_phi(A) - Type(m));
  }
  return -(Wu + Wv) / Type(2.0) + Type(m) + log(s);
}

// Lognormal simulated likelihood ----------
// Draw log(u) = mu + sigma_u * Phi^{-1}(H) from the prior.
// The normal-kernel integrand is bounded, but simulation accuracy still depends
// on the draw count.
// Compute Phi^{-1}(H) with Rf_qnorm5 in double precision because H is fixed
// data.
// This avoids recording derivatives of constant quantiles.
template <class Type>
Type ll_lognormal_sl(Type mu, Type Wu, Type Wv, Type eps, Type S,
                     const sfar_qmc::DrawStream &draws, int i, int Nsim,
                     Type log_Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type su = exp(Type(0.5) * Wu);
  Type base = mu - Type(0.5) * Wv;

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sum_scaled = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    // a double constant to AD: no tape node, no atomic
    const Type q_r = Type(atomic::Rmath::Rf_qnorm5(H, 0.0, 1.0, 1, 0));
    Type A = esv + S * exp_cap(base + su * q_r);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    // unreachable while exp_cap is in place, since log_phi of a finite A is
    // finite;
    // kept so that removing the cap fails loudly rather than silently returning
    // NaN
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d))
        sum_scaled *= Type(std::exp(max_log_d - lt_d));
      max_log_d = lt_d;
    }
    sum_scaled += exp(log_term - Type(max_log_d));
  }
  return -Wv / Type(2.0) + Type(max_log_d) + log(sum_scaled) - log_Nsim;
}

// Gamma distribution ----------
// R convention: R/sfacross-gamma.R.
// For w = u/sigma_u,
// f_U(u) = w^(P - 1)*exp(-w)/[sigma_u*Gamma(P)].
// Parameters satisfy sigma_u > 0 and P > 0.
// sigma_u is the gamma scale, with rate 1/sigma_u.
// It is generally neither the mean nor the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_P.
// P = exp(log_P).

// --- Model 10: gamma ----------
// u ~ Gamma(shape P, scale sigma_u).
// Substituting u = sigma_u * t,
//   ll_i = -Wv/2 - lgamma(P)
//          + log Integral_0^inf t^(P-1) e^(-t) phi(A_i(t)) dt
//   A_i(t) = (eps_i + S sigma_u,i t) / sigma_v,i
// PCF uses an exact integral representation evaluated numerically;
// GL and DE use fixed quadrature, and SL simulates.
// The quadrature kernels take the maximum of the log terms in double, off the
// tape, and then sum with plain exp.
// A sequential logspace_add would be one atomic call per term -- Q per
// observation in GL and DE, Nsim per observation in SL, which is five million
// tape nodes at N = 500 and Nsim = 10000.
// Scaling by a constant is
// algebraically exact, so taking the maximum off-tape approximates nothing.

// One atomic call serves the whole sample;
// the rule does not vary with i.
template <class Type>
CppAD::vector<Type> genlaguerre_rule(const Type &shape, int Q) {
  if (Q < 1) {
    Rf_error("Generalized Gauss-Laguerre order Q must be >= 1.");
  }
  CppAD::vector<Type> tx(2);
  tx[0] = shape;
  tx[1] = Type(Q);
  return sfa_genlaguerre_rule_tmb(tx);
}

// --- 10a: parabolic cylinder function representation ----------
// Evaluate A(log_P,mui)-q^2/2 together.
// d=q-mui=-sv/su is supplied
// analytically, so a sub-ulp rate shift is retained in the negative tail.
template <class Type>
Type ll_gamma_pcf(Type Wu, Type Wv, Type eps, Type S, Type log_P) {
  Type P = exp(log_P);
  Type sv = exp(Type(0.5) * Wv);
  Type su = exp(Type(0.5) * Wu);
  Type q = S * eps / sv; // (S*eps)^2 = eps^2 since S^2 = 1
  Type ratio = sv / su;
  Type mui = q + ratio;
  return Type(0.5) * (P - Type(1.0)) * Wv - half_log_2pi<Type>() -
         Type(0.5) * P * Wu + sfa_pcf_tmb::centered_logU(log_P, mui, q, -ratio);
}

// --- 10b: dynamic generalized Gauss-Laguerre ----------
// gl is the atomic output, nGL its order.
// No lgamma term: Gamma(P) cancels.
template <class Type>
Type ll_gamma_gl(Type Wu, Type Wv, Type eps, Type S,
                 const CppAD::vector<Type> &gl, int nGL) {
  Type su = exp(Type(0.5) * Wu);
  Type sv = exp(Type(0.5) * Wv);
  const int offset_x = 0;
  const int offset_logp = nGL;

  const double eps_d = asDouble(eps), S_d = asDouble(S);
  const double su_d = asDouble(su), sv_d = asDouble(sv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < nGL; ++q) {
    const double A = (eps_d + S_d * su_d * asDouble(gl[offset_x + q])) / sv_d;
    const double lt =
        asDouble(gl[offset_logp + q]) - 0.5 * A * A - half_log_2pi_d();
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type s = Type(0.0);
  for (int q = 0; q < nGL; ++q) {
    Type A = (eps + S * su * gl[offset_x + q]) / sv;
    s += exp(gl[offset_logp + q] + log_phi(A) - Type(m));
  }
  return -Wv / Type(2.0) + Type(m) + log(s);
}

// --- 10c: exp-sinh double exponential ----------
// node_kernel does not depend on the observation, so it is built once.
template <class Type>
void de_prepare(const vector<Type> &de_x, const vector<Type> &de_log_x,
                const vector<Type> &de_log_base_weight, Type P,
                vector<Type> &t_node, vector<Type> &node_kernel) {
  const int Q = de_x.size();
  t_node.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    t_node(q) = exp_cap(de_log_x(q)); // safe normal image;
  // original prior below
    node_kernel(q) = de_log_base_weight(q) + P * de_log_x(q) - de_x(q);
  }
}

template <class Type>
Type ll_gamma_de(Type Wu, Type Wv, Type eps, Type S, Type P,
                 const vector<Type> &t_node, const vector<Type> &node_kernel) {
  const int Q = t_node.size();
  Type su = exp(Type(0.5) * Wu);
  Type sv = exp(Type(0.5) * Wv);

  const double eps_d = asDouble(eps), S_d = asDouble(S);
  const double su_d = asDouble(su), sv_d = asDouble(sv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A = (eps_d + S_d * su_d * asDouble(t_node(q))) / sv_d;
    const double lt = asDouble(node_kernel(q)) - 0.5 * A * A - half_log_2pi_d();
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type s = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = (eps + S * su * t_node(q)) / sv;
    s += exp(node_kernel(q) + log_phi(A) - Type(m));
  }
  return -lgamma(P) - Wv / Type(2.0) + Type(m) + log(s);
}

// --- 10d: simulated likelihood, streaming ----------
// Completing the square gives Z ~ N(-alpha*sigma_v, sigma_v^2) truncated to
// (0, inf) and ll = ... + log Phi(-alpha) + log E[Z^(P-1)].
// The draws are
// deterministic, so they are constants to AD and the pathwise derivative of Z
// falls out of the tape.
// The proposal density is positive at zero.
// Its weight Z^(P-1) has a finite second moment only when P > 1/2.
// The Gamma prior remains proper for every P > 0.
// Prior-Gamma simulation is a different representation and is not used here.
template <class Type>
Type ll_gamma_sl(Type Wu, Type Wv, Type eps, Type S, Type P,
                 const sfar_qmc::DrawStream &draws, int i, int Nsim,
                 Type log_Nsim) {
  Type sigma_u = exp(Type(0.5) * Wu);
  Type sigma_v = exp(Type(0.5) * Wv);
  Type sigma_v_over_sigma_u = exp(Type(0.5) * (Wv - Wu));
  Type sigma2_v_over_sigma2_u = exp(Wv - Wu);
  Type alpha = S * eps / sigma_v + sigma_v_over_sigma_u;

  // log Phi(-alpha) on the log scale;
  // log(pnorm(-alpha)) is -Inf past
  // alpha = 37.
  // The draw below still needs the probability itself and TMB's
  // qnorm has no log.p, so alpha beyond about 37 is out of reach regardless.
  Type log_tail = log_pnorm(-alpha);
  Type tail_probability = exp(log_tail);

  // Streaming log-sum-exp with a double running maximum: every rescale is a
  // multiplication by a constant and the tape carries one exp per draw.
  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sum_scaled = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    Type one_minus_U = Type(1.0 - draws(i, r));
    Type upper_probability = tail_probability * one_minus_U;
    Type qnorm_draw = -qnorm(upper_probability); // upper-tail quantile
    Type Z = sigma_v * (qnorm_draw - alpha);
    Type log_term = (P - Type(1.0)) * log(Z);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d)) {
      continue;
    }
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        sum_scaled *= Type(std::exp(max_log_d - lt_d));
      }
      max_log_d = lt_d;
    }
    sum_scaled += exp(log_term - Type(max_log_d));
  }
  Type log_H = Type(max_log_d) + log(sum_scaled) - log_Nsim;

  return -P * Wu / Type(2.0) - lgamma(P) + sigma2_v_over_sigma2_u / Type(2.0) +
         S * eps / sigma_u + log_tail + log_H;
}

// Nakagami distribution ----------
// R convention: R/sfacross-nakagami.R.
// For w = u/sigma_u,
// f_U(u) = 2*m^m*w^(2*m - 1)*exp(-m*w^2)/[sigma_u*Gamma(m)].
// Parameters satisfy sigma_u > 0 and m > 0.
// The implementation permits m below one-half.
// sigma_u = sqrt(E[U^2]), rather than the standard deviation of U.
// The shape m is called mu in the local R code.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_mu.
// m = exp(log_mu).

// --- Model 11: nakagami ----------
// u ~ Nakagami(shape mu, spread Omega = sigma_u^2):
//   f(u) = 2 mu^mu / (Gamma(mu) sigma_u^(2mu)) u^(2mu-1) exp(-mu u^2/sigma_u^2)
// Convolving with the normal and completing the square in u gives
//   D = sigma_u^2 + 2 mu sigma_v^2
//   z = S epsilon sigma_u / (sigma_v sqrt(D))
// and the exact form below.
// The three others are the same integral written
// three ways.
// Note mu = 0.5 reduces to the half normal, where the SL
// exponent 2mu-1 is zero and H is identically 1 -- a useful structural check.
// Substituting x = mu u^2 / sigma_u^2 turns the integral into
// Integral x^(mu-1) e^(-x) phi(A(x)) dx with A(x) = (epsilon + S sigma_u
// sqrt(x/mu)) / sigma_v, which is why the Gauss-Laguerre rule is anchored at
// shape mu and Gamma(mu) cancels there exactly, as in the gamma case.

// Scalar part of the PCF likelihood: depends on mu alone, so the caller
// evaluates it once instead of three lgamma calls per observation.

template <class Type> Type nakagami_pcf_const(Type log_mu) {
  Type mu = exp(log_mu);
  return lgamma(Type(2.0) * mu) - lgamma(mu) +
         Type(0.5) * log(Type(2.0) / Type(M_PI)) + mu * log_mu;
}

// --- 11a: parabolic cylinder function representation (order 2*mu) ----------
template <class Type>
Type ll_nakagami_pcf(Type Wu, Type Wv, Type eps, Type S, Type log_mu,
                     Type pcf_const) {
  Type mu = exp(log_mu);
  Type log_q = log(Type(2.0)) + log_mu;      // order 2*mu
  Type log_D = logspace_add(Wu, log_q + Wv); // D = su^2 + 2 mu sv^2
  Type z = S * eps * exp(Type(0.5) * (Wu - Wv - log_D));
  Type esv = S * eps * exp(Type(-0.5) * Wv); // esv^2 = eps^2 exp(-Wv)
  return pcf_const + (mu - Type(0.5)) * Wv - mu * log_D +
         sfa_pcf_tmb::centered_logU(
             log_q, z, esv,
             esv * invlogit(log_q + Wv - Wu) /
                 (Type(1) + exp(Type(.5) * (Wu - log_D))));
}

// --- 11b: dynamic generalized Gauss-Laguerre, shape mu ----------
// root(q) = sqrt(x_q / mu) depends only on the rule and mu, so it is built
// once by nakagami_gl_prepare rather than N times inside the loop.
template <class Type>
void nakagami_gl_prepare(const CppAD::vector<Type> &gl, int nGL, Type log_mu,
                         vector<Type> &root) {
  root.resize(nGL);
  for (int q = 0; q < nGL; ++q)
    root(q) = exp(Type(0.5) * (log(gl[q]) - log_mu));
}

// No lgamma term: the atomic returns log pi_q = log(w_q / Gamma(mu)),
// which cancels the 1/Gamma(mu) of the Nakagami density exactly.
template <class Type>
Type ll_nakagami_gl(Type Wu, Type Wv, Type eps, Type S,
                    const CppAD::vector<Type> &gl, const vector<Type> &root,
                    int nGL) {
  Type esv = eps * exp(Type(-0.5) * Wv);
  Type susv = exp(Type(0.5) * (Wu - Wv));
  const int offset_logp = nGL;

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double susv_d = asDouble(susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < nGL; ++q) {
    const double A = esv_d + S_d * susv_d * asDouble(root(q));
    const double lt =
        asDouble(gl[offset_logp + q]) - 0.5 * A * A - half_log_2pi_d();
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type s = Type(0.0);
  for (int q = 0; q < nGL; ++q) {
    Type A = esv + S * susv * root(q);
    s += exp(gl[offset_logp + q] + log_phi(A) - Type(m));
  }
  return -Wv / Type(2.0) + Type(m) + log(s);
}

// --- 11c: exp-sinh double exponential ----------
// de_log_base_weight is the exp-sinh weight with its Jacobian factor x
// DIVIDED OUT (log_base_weight = logw - log_x), so the node term is
// mu*log(x) - x rather than (mu-1)*log(x) - x.
template <class Type>
void nakagami_de_prepare(const vector<Type> &de_x, const vector<Type> &de_log_x,
                         const vector<Type> &de_log_base_weight, Type log_mu,
                         vector<Type> &root, vector<Type> &node_kernel) {
  const int Q = de_x.size();
  Type mu = exp(log_mu);
  root.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    root(q) = exp(Type(0.5) * (de_log_x(q) - log_mu));
    node_kernel(q) = de_log_base_weight(q) + mu * de_log_x(q) - de_x(q);
  }
}

template <class Type>
Type ll_nakagami_de(Type Wu, Type Wv, Type eps, Type S, Type mu,
                    const vector<Type> &root, const vector<Type> &node_kernel) {
  const int Q = root.size();
  Type esv = eps * exp(Type(-0.5) * Wv);
  Type susv = exp(Type(0.5) * (Wu - Wv));

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double susv_d = asDouble(susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A = esv_d + S_d * susv_d * asDouble(root(q));
    const double lt = asDouble(node_kernel(q)) - 0.5 * A * A - half_log_2pi_d();
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type s = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = esv + S * susv * root(q);
    s += exp(node_kernel(q) + log_phi(A) - Type(m));
  }
  return -lgamma(mu) - Wv / Type(2.0) + Type(m) + log(s);
}

// --- 11d: simulated likelihood ----------
// Z ~ N(-alpha*sigma_star, sigma_star^2) truncated to (0, inf) and
// H = E[Z^(2mu-1)].
// Its proposal-weight second moment is finite only for mu > 0.25.
// The implemented Nakagami prior permits every mu > 0, including shapes
// where this importance-weight second moment is infinite.
template <class Type> Type nakagami_sl_const(Type log_mu) {
  Type mu = exp(log_mu);
  return log(Type(2.0)) + mu * log_mu - lgamma(mu);
}

template <class Type>
Type ll_nakagami_sl(Type Wu, Type Wv, Type eps, Type S, Type log_mu,
                    Type sl_const, const sfar_qmc::DrawStream &draws, int i,
                    int Nsim, Type log_Nsim) {
  Type mu = exp(log_mu);
  Type log_D = logspace_add(Wu, log(Type(2.0)) + log_mu + Wv);
  Type share_v = exp(log(Type(2.0)) + log_mu + Wv - log_D);
  Type log_sigma_star = Type(0.5) * (Wv + Wu - log_D);
  Type sigma_star = exp(log_sigma_star);
  Type alpha = S * eps * exp(Type(0.5) * (Wu - log_D - Wv));
  Type esv = eps * exp(Type(-0.5) * Wv);

  // log_pnorm, not log(pnorm(.)): the latter is -Inf past alpha = 37
  Type log_tail = log_pnorm(-alpha);
  Type tail_probability = exp(log_tail);
  Type exponent = Type(2.0) * mu - Type(1.0);

  // streaming log-sum-exp with a double running maximum: each rescale is a
  // multiplication by a constant and the tape carries one exp per draw
  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sum_scaled = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    Type upper_probability = tail_probability * Type(1.0 - draws(i, r));
    Type Z = sigma_star * (-qnorm(upper_probability) - alpha);
    Type log_term = exponent * log(Z);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d)) {
      continue;
    }
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d))
        sum_scaled *= Type(std::exp(max_log_d - lt_d));
      max_log_d = lt_d;
    }
    sum_scaled += exp(log_term - Type(max_log_d));
  }
  Type log_H = Type(max_log_d) + log(sum_scaled) - log_Nsim;

  return sl_const - mu * Wu - Wv / Type(2.0) + log_sigma_star -
         Type(0.5) * esv * esv * share_v + log_tail + log_H;
}

// Uniform distribution ----------
// R convention: R/sfacross-uniform.R.
// U ~ Uniform(0, theta), where theta = sqrt(12)*sigma_u and sigma_u > 0.
// f_U(u) = 1/theta for 0 < u < theta and is zero elsewhere.
// sigma_u is the standard deviation of U, rather than the upper endpoint.
// Parameter order in the likelihood wrapper: beta, delta, phi.

// --- Model 12: uniform, u ~ U(0, sqrt(12)*sigma_u) ----------
template <class Type> Type ll_uniform(Type Wu, Type Wv, Type eps, Type S) {
  Type sv = exp(Type(0.5) * Wv);
  Type theta = sqrt(Type(12.0)) * exp(Type(0.5) * Wu);
  Type lo = S * eps / sv;
  Type hi = lo + theta / sv;
  // Phi(hi) - Phi(lo) taken from whichever tail avoids subtracting two
  // probabilities that are both close to one.
  // Both arms are always valid (the first argument of logspace_sub is the
  // larger one in each), so no clamping is needed here.
  Type lp_lo = log_pnorm(lo), lp_hi = log_pnorm(hi);
  Type lp_nlo = log_pnorm(-lo), lp_nhi = log_pnorm(-hi);
  Type w = theta / sv; // hi - lo, exact
  Type from_lower = lp_hi + log1mexp_pos(log_pnorm_gap(lo, w, lp_lo, lp_hi));
  Type from_upper =
      lp_nlo + log1mexp_pos(log_pnorm_gap(-hi, w, lp_nhi, lp_nlo));
  Type logP = CppAD::CondExpLe(lo + hi, Type(0.0), from_lower, from_upper);
  return Type(-0.5) * Wu - Type(0.5) * log(Type(12.0)) + logP;
}

// Weighted exponential distribution ----------
// R convention: R/sfacross-weighted-exponential.R.
// For w = u/sigma_u,
// f_U(u) = (1 + alpha)*exp(-w)*(1 - exp(-alpha*w))/(alpha*sigma_u).
// Parameters satisfy sigma_u > 0 and alpha > 0.
// sigma_u is a scale parameter, rather than the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_alpha.
// alpha = exp(log_alpha).

// --- Model 13: weighted exponential ----------
template <class Type>
Type ll_wexponential(Type Wu, Type Wv, Type eps, Type S, Type log_alpha) {
  Type alpha = exp(log_alpha);
  Type isu = exp(Type(-0.5) * Wu);
  Type isv = exp(Type(-0.5) * Wv);
  Type vu = isu / isv;
  Type esv = S * eps * isv;
  Type a = -(vu + esv);
  Type delta = alpha * vu;
  Type eta = delta * edge_h1_mean(a);
  Type abs_a = CppAD::CondExpGe(a, Type(0), a, -a);
  // Keep the unselected difference arm away from a zero denominator.
  Type delta_reg = CppAD::CondExpLe(eta, Type(.25), Type(1) + abs_a, delta);
  Type delta_small = CppAD::CondExpLe(eta, Type(.25), delta, Type(0));
  Type b = a - delta_reg;
  Type lg_a = lg_pnorm(a), lg_b = lg_pnorm(b);
  Type core = tilt_core(a, vu, esv, lg_a);
  Type regular = logspace_add(Type(0), -log_alpha) - Wu / Type(2) + core +
                 log1mexp_pos(lg_pnorm_gap(a, delta_reg, lg_a, lg_b));
  edge_we_state<Type> small =
      edge_we_close(Wu, Wv, eps, S, log_alpha, delta_small);
  return CppAD::CondExpLe(eta, Type(.25), small.ll, regular);
}

// Lindley distribution ----------
// R convention: R/sfacross-lindley.R.
// f_U(u) = (1 + u)*exp(-u/sigma_u)/[sigma_u*(1 + sigma_u)].
// sigma_u > 0 is the inverse Lindley rate, theta = 1/sigma_u.
// It is neither the mean nor the standard deviation of U.
// Changing sigma_u also changes the mixture weights, so this is not a scale
// family in sigma_u.
// Parameter order in the likelihood wrapper: beta, delta, phi.

// --- Model 14: Lindley ----------
template <class Type> Type ll_lindley(Type Wu, Type Wv, Type eps, Type S) {
  Type su = exp(Type(0.5) * Wu);
  Type sv = exp(Type(0.5) * Wv);
  Type q = S * eps / sv;
  Type r = sv / su;
  Type z = -(r + q);
  Type lg = lg_pnorm(z);
  Type d = mills_residual(z, lg);
  Type core = tilt_core(z, r, q, lg);
  // log(1 + sigma_u) and log(1 + sigma_v*d) on the log scale: sigma_u
  // overflows for Wu above ~1418, and the product can be arbitrarily small
  Type log_1_su = logspace_add(Type(0.0), Type(0.5) * Wu);
  Type log_kernel = logspace_add(Type(0.0), log(sv * d));
  return core - Type(0.5) * Wu - log_1_su + log_kernel;
}

// Folded normal distribution ----------
// R convention: R/sfacross-foldednormal.R.
// phi0 and Phi0 denote the standard normal density and CDF.
// f_U(u) = [phi0((u - mu)/sigma_u) + phi0((u + mu)/sigma_u)]/sigma_u.
// U = abs(Z), where Z ~ N(mu, sigma_u^2).
// The parent location mu is real and the parent standard deviation is positive.
// mu is a parent location and sigma_u^2 is a parent variance.
// Parameter order in the likelihood wrapper: beta, omega, delta, phi.

// --- Model 15: folded normal ----------
template <class Type>
Type ll_foldednormal(Type mu, Type Wu, Type Wv, Type eps, Type S) {
  Type lss = logspace_add(Wu, Wv);
  Type inv_ss = exp(-lss);
  Type r_u = invlogit(Wu - Wv);
  Type r_v = invlogit(Wv - Wu);
  Type sst = exp(Type(0.5) * (Wu + Wv - lss));
  Type v1 = mu + S * eps;
  Type v2 = mu - S * eps;
  Type z1 = (mu * r_v - S * r_u * eps) / sst;
  Type z2 = (-mu * r_v - S * r_u * eps) / sst;
  // Both components are positive and both underflow for moderately large
  // |epsilon|, so they are combined with logspace_add rather than multiplied
  Type l1 =
      -half_log_2pi<Type>() - Type(0.5) * v1 * v1 * inv_ss + log_pnorm(z1);
  Type l2 =
      -half_log_2pi<Type>() - Type(0.5) * v2 * v2 * inv_ss + log_pnorm(z2);
  return Type(-0.5) * lss + logspace_add(l1, l2);
}

// Generalized gamma distribution ----------
// R convention: R/sfacross-gengamma.R.
// For w = u/sigma_u,
// f_U(u) = p*w^(d - 1)*exp(-w^p)/[sigma_u*Gamma(d/p)].
// Parameters satisfy sigma_u > 0, d > 0 and p > 0.
// sigma_u is a scale parameter, rather than the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_d, log_p.
// d = exp(log_d), p = exp(log_p).

// --- Model 16: generalized gamma ----------
//   ll_i = -Wv/2 + log E_T[ phi((eps_i + S sigma_u,i T^(1/p))/sigma_v,i) ]
// with T ~ Gamma(a,1), a = d/p.

// --- 16a: dynamic generalized Gauss-Laguerre, alpha = a - 1 ----------
// The atomic sfa_kernel::genlaguerre_rule(a, Q) returns x at offsets
// 0..Q-1 and the NORMALISED log probability log pi_q = log w_q - lgamma(a)
// at offsets Q..2Q-1 -- the same layout ll_gamma_gl and ucond_gamma_gl already
// consume.
// x_q > 0 strictly at every interior Gauss node, so the log is safe without a
// guard.
template <class Type>
void gengamma_gl_prepare(const CppAD::vector<Type> &gl, int Q, Type log_p,
                         vector<Type> &log_g, vector<Type> &node_kernel) {
  Type inv_p = exp(-log_p);
  log_g.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    log_g(q) = inv_p * log(gl[q]);
    node_kernel(q) = gl[Q + q]; // already carries -lgamma(a)
  }
}

// --- 16b: exp-sinh double exponential, the "x" layout ----------
// de_log_base_weight is the exp-sinh weight with its Jacobian factor x
// DIVIDED OUT (log_base_weight = logw - log_x), which is why the a
// dependence below reads a * log_x rather than (a-1) * log_x:
//   logw + (a-1) log x - x - lgamma(a)
//     = (log_base_weight + log_x) + (a-1) log x - x - lgamma(a)
//     = log_base_weight + a log x - x - lgamma(a).
// At a = 1 this is weibull_de_prepare's node_kernel exactly.
template <class Type>
void gengamma_de_prepare(const vector<Type> &de_x, const vector<Type> &de_log_x,
                         const vector<Type> &de_log_base_weight, Type log_a,
                         Type log_p, vector<Type> &log_g,
                         vector<Type> &node_kernel) {
  const int Q = de_x.size();
  Type a = exp(log_a);
  Type inv_p = exp(-log_p);
  Type lgam = lgamma(a);
  log_g.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    log_g(q) = inv_p * de_log_x(q);
    node_kernel(q) = de_log_base_weight(q) + a * de_log_x(q) - de_x(q) - lgam;
  }
}

// Generalized gamma simulated likelihood ----------
// For T ~ Gamma(a, 1), with a = d/p, set u/sigma_u = T^(1/p).
// Use the AD gamma quantile so derivatives include the dependence of T on a.
// A double-precision quantile would omit that shape path.
// Observation-specific draws require quantile evaluations within the
// observation loop.
template <class Type>
Type ll_gengamma_sl(Type Wu, Type Wv, Type eps, Type S, Type log_d, Type log_p,
                    const sfar_qmc::DrawStream &draws, int i, int Nsim,
                    Type log_Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type inv_p = exp(-log_p);
  Type a = exp(log_d - log_p); // a = d/p, ON THE TAPE

  const double ad = asDouble(a);
  if (!(ad > 0.0))
    return Type(-1e100);

  // Pass 1: the maximum of the log terms, in double, off the tape.
  // Nothing here reaches the result except as an additive constant, so the
  // double quantile is correct and cheap.
  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double lsusv_d = asDouble(log_susv), ip_d = asDouble(inv_p);
  double best = -std::numeric_limits<double>::infinity();
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    const double T = atomic::Rmath::Rf_qgamma(H, ad, 1.0, 1, 0);
    if (!(T > 0.0) || !std::isfinite(T))
      continue;
    const double lg = ip_d * std::log(T);
    const double A = esv_d + S_d * exp_cap_d(lsusv_d + lg);
    const double lt = -0.5 * A * A;
    if (lt > best)
      best = lt;
  }
  if (!std::isfinite(best))
    return Type(-1e100);
  Type shift = Type(best);

  // Pass 2: the sum, on the tape, with plain exp -- every exponent is <= 0.
  Type acc = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    // the atomic: one per draw per observation, with d/da on the tape
    Type T = qgamma(Type(H), a, Type(1.0));
    const double T_d = asDouble(T);
    if (!(T_d > 0.0) || !std::isfinite(T_d))
      continue;
    Type lg = inv_p * log(T);
    Type A = esv + S * exp_cap(log_susv + lg);
    acc += exp(Type(-0.5) * A * A - shift);
  }
  if (!(asDouble(acc) > 0.0))
    return Type(-1e100);

  return shift + log(acc) - log_Nsim - Type(0.5) * Wv -
         Type(0.5) * log(Type(2.0 * M_PI));
}

// Birnbaum-Saunders distribution ----------
// R convention: R/sfacross-birnsaun.R.
// phi0 denotes the standard normal density and w = u/sigma_u.
// f_U(u) = [sqrt(w) + 1/sqrt(w)]/(2*alpha*u) *
//          phi0((sqrt(w) - 1/sqrt(w))/alpha).
// Parameters satisfy sigma_u > 0 and alpha > 0.
// sigma_u is the Birnbaum-Saunders scale and the median of U.
// It is generally neither the mean nor the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_alpha.
// alpha = exp(log_alpha).

// --- Model 17: Birnbaum-Saunders ----------
// u = sigma_u W, W = exp(2 asinh(alpha Z / 2)) with Z ~ N(0,1).
// W is the
// UNIT-SCALE BS, so
//   ll_i = -Wv/2 + log Integral_0^inf f_W(w) phi(A_i(w)) dw
//   A_i(w) = (eps_i + S sigma_u,i w) / sigma_v,i
// ONE KERNEL SERVES BOTH QUADRATURE ROUTES, as in the Weibull and unlike the
// lognormal.
// That is worth stating, because it is not obvious: alpha is a SCALAR, so on
// either route every node-dependent quantity is a function of alpha alone and
// never of the observation.
// The node image is a plain length-Q vector and the node weight is another,
// with the whole per-observation dependence in the two scalars su_sv and
// eps_sv.
// The lognormal needed a matrix core only because ITS shape parameters were
// covariate blocks.
// The two routes differ in WHERE alpha sits:
//   GH in z   -- the weight is the standard normal itself, parameter free,
//                and alpha is in the node image h(z) = exp(2 asinh(alpha z/2))
//   DE in w   -- the nodes are fixed and alpha is in the weight, through
//                the unit BS density
// so the two have DIFFERENT log-alpha scores, and both are derived below.
// On the real line, h(z) grows quadratically for positive z and decays
// quadratically for negative z.
// As alpha -> 0 at fixed z, h(z) -> 1, which makes GH effective in that
// limiting regime.
// A finite GH rule is not exact for a general Gaussian likelihood factor;
// resolution still needs checking.
// exp_cap limits the final standardized image before squaring.
// This prevents overflow but is a numerical approximation, not an unrestricted
// tail bound.

// log of the unit BS(alpha, 1) density at w = exp(x).
//   log f_W = -log(2 alpha) - log sqrt(2 pi) - 3x/2 + log(1 + e^x)
//             - (cosh x - 1) / alpha^2
// cosh(x) - 1 is formed as 2 sinh(x/2)^2 to avoid cancellation near 0.
// The implementation clips this penalty argument to [-300, 300];
// that approximation is not uniformly valid over all shape/scale combinations.
template <class Type> Type bs_log_fW(const Type &x, const Type &log_alpha) {
  Type alpha = exp(log_alpha);
  Type safe_x = CppAD::CondExpGt(
      x, Type(300), Type(300), CppAD::CondExpLt(x, Type(-300), Type(-300), x));
  Type sh = sinh(Type(0.5) * safe_x);
  Type cosh_m1 = Type(2.0) * sh * sh;
  return -log(Type(2.0) * alpha) - half_log_2pi<Type>() - Type(1.5) * x +
         logspace_add(Type(0.0), x) - cosh_m1 / (alpha * alpha);
}

// --- 17a: Gauss-Hermite in z, fixed rule ----------
// log_g = 2 asinh(alpha z / 2).
// Node-only, so it is built once per
// objective evaluation rather than once per observation.
// The weight needs no preparation at all: gh_logw is the standard-normal
// probability of each node and does not depend on any parameter.
template <class Type>
void bs_gh_prepare(const vector<Type> &gh_z, Type log_alpha,
                   vector<Type> &log_g) {
  const int Q = gh_z.size();
  Type half_alpha = Type(0.5) * exp(log_alpha);
  log_g.resize(Q);
  for (int q = 0; q < Q; ++q)
    log_g(q) = Type(2.0) * sfa_asinh(half_alpha * gh_z(q));
}

// --- 17b: exp-sinh in w = u / sigma_u ----------
// de_log_base_weight is the exp-sinh weight with its Jacobian factor w DIVIDED
// OUT, so the full weight is log_base_weight + log_x.
// The unit BS density carries no compensating 1/w, so the Jacobian goes
// straight back in and the density is added on top.
template <class Type>
void bs_de_prepare(const vector<Type> &de_log_x,
                   const vector<Type> &de_log_base_weight, Type log_alpha,
                   vector<Type> &log_g, vector<Type> &node_kernel) {
  const int Q = de_log_x.size();
  log_g.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    log_g(q) = de_log_x(q);
    node_kernel(q) =
        de_log_base_weight(q) + de_log_x(q) + bs_log_fW(de_log_x(q), log_alpha);
  }
}

// --- shared quadrature kernel for 17a and 17b ----------
template <class Type>
Type ll_bs_quad(Type Wu, Type Wv, Type eps, Type S,
                const vector<Type> &node_kernel, const vector<Type> &log_g) {
  const int Q = node_kernel.size();
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double lsusv_d = asDouble(log_susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A = esv_d + S_d * exp_cap_d(lsusv_d + asDouble(log_g(q)));
    const double lt = asDouble(node_kernel(q)) - 0.5 * A * A - half_log_2pi_d();
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type s = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = esv + S * exp_cap(log_susv + log_g(q));
    s += exp(node_kernel(q) + log_phi(A) - Type(m));
  }
  return -Wv / Type(2.0) + Type(m) + log(s);
}

// Birnbaum-Saunders simulated likelihood ----------
// Draw z = Phi^{-1}(H) and set u/sigma_u = exp(2 * asinh(alpha*z/2)).
// The normal-kernel integrand is bounded.
// Compute the fixed normal quantile in double precision;
// only the parameter-dependent transformation requires AD.
// Check sensitivity to the draw count.
template <class Type>
Type ll_bs_sl(Type Wu, Type Wv, Type eps, Type S, Type log_alpha,
              const sfar_qmc::DrawStream &draws, int i, int Nsim,
              Type log_Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type half_alpha = Type(0.5) * exp(log_alpha);

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sum_scaled = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    // a double constant to AD: no tape node, no atomic
    const Type z_r = Type(atomic::Rmath::Rf_qnorm5(H, 0.0, 1.0, 1, 0));
    Type log_g = Type(2.0) * sfa_asinh(half_alpha * z_r);
    Type A = esv + S * exp_cap(log_susv + log_g);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    // unreachable while exp_cap is in place;
    // kept so that removing the cap fails loudly rather than silently returning
    // NaN
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d))
        sum_scaled *= Type(std::exp(max_log_d - lt_d));
      max_log_d = lt_d;
    }
    sum_scaled += exp(log_term - Type(max_log_d));
  }
  return -Wv / Type(2.0) + Type(max_log_d) + log(sum_scaled) - log_Nsim;
}

// Inverse Gaussian distribution ----------
// R convention: R/sfacross-invgauss.R.
// f_U(u) = sqrt(kappa*sigma_u/(2*pi*u^3)) *
//          exp(-kappa*(u - sigma_u)^2/(2*sigma_u*u)).
// Parameters satisfy sigma_u > 0 and kappa > 0.
// The conventional inverse Gaussian has mean mu_IG = sigma_u and
// shape lambda_IG = kappa*sigma_u.
// sigma_u is the mean of U, rather than its standard deviation.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_kappa.
// kappa = exp(log_kappa).

// Inverse Gaussian likelihood ----------
// For T ~ Gamma(1/2, 1), use the two-root representation
//   c = T/kappa, eta = acosh(1 + c),
//   u_minus = sigma_u*exp(-eta), pi_minus = logistic(eta),
//   u_plus = sigma_u*exp(eta), pi_plus = logistic(-eta).
// Integrate the Bernoulli branch analytically and accumulate both terms in one
// scaled sum.
// Prepare eta and h = sqrt(c/(c + 2)) once per objective evaluation.
// DE is the default because fixed Laguerre nodes can converge slowly near the
// square-root endpoint and can miss narrow peaks.

template <class Type>
void ig_prepare(const vector<Type> &t_node, Type log_kappa, vector<Type> &eta,
                vector<Type> &h, vector<Type> &log_pim, vector<Type> &log_pip) {
  const int Q = t_node.size();
  eta.resize(Q);
  h.resize(Q);
  log_pim.resize(Q);
  log_pip.resize(Q);
  for (int q = 0; q < Q; ++q) {
    // sfa_acosh1p TAKES c, not 1 + c -- it computes 2 asinh(sqrt(c/2)), which
    // IS acosh(1 + c).
    // Passing 1 + c computed acosh(2 + c), and the error is largest where the
    // weight is: as c -> 0 the correct eta -> 0, collapsing both roots onto
    // sigma_u, while acosh(2 + c) -> 1.316958.
    Type root_c = sqrt(t_node(q)) * exp(Type(-.5) * log_kappa);
    eta(q) = Type(2) * sfa_asinh(root_c / sqrt(Type(2)));
    // h = c/sinh(eta) = sqrt(c/(c+2));
    // the second form has no cancellation
    // at either end and is what the log-kappa score uses
    h(q) = root_c / sqrt(root_c * root_c + Type(2));
    // logistic(eta) and logistic(-eta), written so no exp(+eta) is formed
    Type l1p = logspace_add(Type(0.0), -eta(q)); // log(1 + e^-eta)
    log_pim(q) = -l1p;
    log_pip(q) = -eta(q) - l1p;
  }
}

// --- shared quadrature kernel for 18a and 18b ----------
template <class Type>
Type ll_ig_quad(Type Wu, Type Wv, Type eps, Type S,
                const vector<Type> &node_kernel, const vector<Type> &eta,
                const vector<Type> &log_pim, const vector<Type> &log_pip) {
  const int Q = node_kernel.size();
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double lsusv_d = asDouble(log_susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double nk = asDouble(node_kernel(q));
    const double e_d = asDouble(eta(q));
    const double Am = esv_d + S_d * exp_cap_d(lsusv_d - e_d);
    const double Ap = esv_d + S_d * exp_cap_d(lsusv_d + e_d);
    const double lm =
        nk + asDouble(log_pim(q)) - 0.5 * Am * Am - half_log_2pi_d();
    const double lp =
        nk + asDouble(log_pip(q)) - 0.5 * Ap * Ap - half_log_2pi_d();
    if (lm > m)
      m = lm;
    if (lp > m)
      m = lp;
  }
  if (!std::isfinite(m))
    m = 0.0;

  // the two branches are 2Q terms in ONE sum: no nested logspace_add
  Type s = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type Am = esv + S * exp_cap(log_susv - eta(q));
    Type Ap = esv + S * exp_cap(log_susv + eta(q));
    s += exp(node_kernel(q) + log_pim(q) + log_phi(Am) - Type(m));
    s += exp(node_kernel(q) + log_pip(q) + log_phi(Ap) - Type(m));
  }
  return -Wv / Type(2.0) + Type(m) + log(s);
}

// --- 18c: simulated likelihood, streaming ----------
// T is drawn from Gamma(1/2,1) by inverse CDF.
// Rf_qgamma on the double, not
// qgamma(Type(H), ...), which differentiated a constant per draw.
template <class Type>
Type ll_ig_sl(Type Wu, Type Wv, Type eps, Type S, Type log_kappa,
              const sfar_qmc::DrawStream &draws, int i, int Nsim,
              Type log_Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type inv_kappa = exp(-log_kappa);

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sum_scaled = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    // a double constant to AD: no tape node, no atomic
    const double t_d = atomic::Rmath::Rf_qgamma(H, 0.5, 1.0, 1, 0);
    if (!std::isfinite(t_d) || t_d < 0.0)
      continue;
    Type c = Type(t_d) * inv_kappa;
    Type eta = sfa_acosh1p(c); // c, not 1 + c: see ig_prepare
    Type l1p = logspace_add(Type(0.0), -eta);
    Type lpim = -l1p;
    Type lpip = -eta - l1p;
    Type Am = esv + S * exp_cap(log_susv - eta);
    Type Ap = esv + S * exp_cap(log_susv + eta);
    // both branches enter the same running maximum
    Type t1 = lpim + log_phi(Am);
    Type t2 = lpip + log_phi(Ap);
    const double d1 = asDouble(t1), d2 = asDouble(t2);
    const double hi = (d1 > d2) ? d1 : d2;
    if (!std::isfinite(hi))
      continue;
    if (hi > max_log_d) {
      if (std::isfinite(max_log_d))
        sum_scaled *= Type(std::exp(max_log_d - hi));
      max_log_d = hi;
    }
    sum_scaled += exp(t1 - Type(max_log_d)) + exp(t2 - Type(max_log_d));
  }
  return -Wv / Type(2.0) + Type(max_log_d) + log(sum_scaled) - log_Nsim;
}

// Beta-exponential distribution ----------
// R convention: R/sfacross-beta-exponential.R.
// For w = u/sigma_u,
// f_U(u) = exp(-b*w)*(1 - exp(-w))^(a - 1)/[sigma_u*B(a, b)].
// Here B is the beta function and sigma_u, a and b are positive.
// sigma_u is a scale parameter, rather than the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_a, log_b.
// a = exp(log_a), b = exp(log_b).
// T = exp(-U/sigma_u) follows Beta(shape1 = b, shape2 = a).
// The node image is U/sigma_u = -log(T).
// For the Jacobi weight (1 - x)^alpha_J*(1 + x)^beta_J,
// alpha_J = a - 1 and beta_J = b - 1.

// --- 19a: dynamic Gauss-Jacobi ----------
// The atomic returns x and log p. t = (1+x)/2, so
//   -log t = log 2 - log1p(x)   and   log_g = log(log 2 - log1p(x)).
template <class Type>
void betaexpo_gj_prepare(const CppAD::vector<Type> &gj, int Q,
                         vector<Type> &log_g, vector<Type> &node_kernel) {
  const Type log_two = log(Type(2.0));
  log_g.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    Type x = gj[q];
    // -log t > 0 for every interior Jacobi node, so the outer log is safe
    log_g(q) = log(log_two - log(Type(1.0) + x));
    node_kernel(q) = gj[Q + q]; // normalized log probability
  }
}

// --- 19b: tanh-sinh on (0,1) ----------
// de_logt < 0 throughout, so -de_logt > 0 and the outer log is safe.
// The Beta normalising constant is folded in here rather than added per
// observation.
template <class Type>
void betaexpo_de_prepare(const vector<Type> &de_logt,
                         const vector<Type> &de_log1mt,
                         const vector<Type> &de_logw, Type log_a, Type log_b,
                         vector<Type> &log_g, vector<Type> &node_kernel) {
  const int Q = de_logt.size();
  Type a = exp(log_a);
  Type b = exp(log_b);
  Type log_B = lgamma(a) + lgamma(b) - lgamma(a + b);
  log_g.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    log_g(q) = log(-de_logt(q));
    node_kernel(q) = de_logw(q) + (b - Type(1.0)) * de_logt(q) +
                     (a - Type(1.0)) * de_log1mt(q) - log_B;
  }
}

// --- 19c: beta-exponential, simulated likelihood, streaming ----------
// T ~ Beta(b, a) and u = -sigma_u log T.
// The local logit-quantile atomic retains shape derivatives and resolves draws
// whose levels round to 0/1.
// log(-log(T)) is evaluated directly from the logit, so those draws are not
// dropped from the simulated average.
// This kernel is single pass with a running rescale, so it already evaluates
// the quantile only once per draw per observation: nothing to save here.
// The rescale multiplies the accumulated sum by a double constant when the
// running maximum moves.
// That stays correct under AD: max_log_d is frozen on
// the tape, and M + log(sum exp(lt_r - M)) = log(sum exp(lt_r)) is an identity
// for any constant M, so the score is unaffected by the choice of M.
template <class Type>
Type ll_betaexpo_sl(Type Wu, Type Wv, Type eps, Type S, Type log_a, Type log_b,
                    const sfar_qmc::DrawStream &draws, int i, int Nsim,
                    Type log_Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type a = exp(log_a); // ON THE TAPE
  Type b = exp(log_b);

  if (!(asDouble(a) > 0.0) || !(asDouble(b) > 0.0))
    return Type(-1e100);

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sum_scaled = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    Type rt = sfar_beta_tmb::logit_quantile(Type(H), log_b, log_a);
    Type log_g = sfar_beta_tmb::log_softplus(-rt);
    Type A = esv + S * exp_cap(log_susv + log_g);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d))
        sum_scaled *= Type(std::exp(max_log_d - lt_d));
      max_log_d = lt_d;
    }
    sum_scaled += exp(log_term - Type(max_log_d));
  }
  if (!std::isfinite(max_log_d) || !(asDouble(sum_scaled) > 0.0))
    return Type(-1e100);

  return -Wv / Type(2.0) + Type(max_log_d) + log(sum_scaled) - log_Nsim;
}

// Generalized beta of the second kind (GB2) distribution ----------
// R convention: R/sfacross-gb2.R.
// For w = u/sigma_u,
// f_U(u) = a*w^(a*p - 1)/[sigma_u*B(p, q)*(1 + w^a)^(p + q)].
// Here B is the beta function and sigma_u, a, p and q are positive.
// sigma_u is a scale parameter, rather than the standard deviation of U.
// Parameter order in the likelihood wrapper: beta, delta, phi, log_a, log_p,
// log_q.
// a = exp(log_a), p = exp(log_p), q = exp(log_q).
// T = (U/sigma_u)^a/[1 + (U/sigma_u)^a] follows Beta(p, q).
// The node image is U/sigma_u = exp(logit(T)/a).
// For the Jacobi weight (1 - x)^alpha_J*(1 + x)^beta_J,
// alpha_J = q - 1 and beta_J = p - 1.
// The rule checks the latent Beta mean to detect reversed shape ordering.

// --- 20a: dynamic Gauss-Jacobi ----------
// The atomic returns x and log p for alpha = q-1, beta = p-1.
// With
// t = (1+x)/2,
//   logit(t) = log(1+x) - log(1-x)   and   log_g = logit(t)/a.
// Both logs are of strictly positive interior quantities, so neither needs
// guarding;
// x = +-1 is never a Gauss node.
template <class Type>
void gb2_gj_prepare(const CppAD::vector<Type> &gj, int Q, Type a,
                    vector<Type> &log_g, vector<Type> &node_kernel) {
  Type inv_a = Type(1.0) / a;
  log_g.resize(Q);
  node_kernel.resize(Q);
  for (int q = 0; q < Q; ++q) {
    Type x = gj[q];
    log_g(q) = (log(Type(1.0) + x) - log(Type(1.0) - x)) * inv_a;
    node_kernel(q) = gj[Q + q]; // normalized log probability
  }
}

// --- 20b: tanh-sinh on (0,1) ----------
// de_logt and de_log1mt come from the stable logistic identities rather than
// from log(t) and log1p(-t), which is what makes the endpoints usable: the raw
// t rounds to 0 or 1 long before either log stops being informative, and their
// DIFFERENCE is exactly the logit this family needs.
// The Beta normalising constant is folded in here rather than added per
// observation.
template <class Type>
void gb2_de_prepare(const vector<Type> &de_logt, const vector<Type> &de_log1mt,
                    const vector<Type> &de_logw, Type log_a, Type log_p,
                    Type log_q, vector<Type> &log_g,
                    vector<Type> &node_kernel) {
  const int Q = de_logt.size();
  Type a = exp(log_a);
  Type p = exp(log_p);
  Type q = exp(log_q);
  Type inv_a = Type(1.0) / a;
  Type log_B = lgamma(p) + lgamma(q) - lgamma(p + q);
  log_g.resize(Q);
  node_kernel.resize(Q);
  for (int k = 0; k < Q; ++k) {
    log_g(k) = (de_logt(k) - de_log1mt(k)) * inv_a;
    node_kernel(k) = de_logw(k) + (p - Type(1.0)) * de_logt(k) +
                     (q - Type(1.0)) * de_log1mt(k) - log_B;
  }
}

// --- 20c: GB2, simulated likelihood, streaming ----------
// T ~ Beta(p, q) and u/sigma_u = exp(logit(T)/a).
// The local atomic returns logit(T) directly, with log p and log q on the tape.
// This avoids both rounded endpoint levels and the installed TMB 1.9.21
// Beta-CDF derivative failures.
// The a parameter enters only through the exponent 1/a.
// See beta_quantile_tmb.hpp for the numerical root and implicit differentiation
// interfaces.
template <class Type>
Type ll_gb2_sl(Type Wu, Type Wv, Type eps, Type S, Type log_a, Type log_p,
               Type log_q, const sfar_qmc::DrawStream &draws, int i, int Nsim,
               Type log_Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type inv_a = Type(1.0) / exp(log_a);
  Type p = exp(log_p); // ON THE TAPE
  Type q = exp(log_q);

  const double pd = asDouble(p);
  const double qd = asDouble(q);
  if (!(pd > 0.0) || !(qd > 0.0))
    return Type(-1e100);

  // Pass 1: the maximum of the log terms, in double, off the tape.
  double best = -std::numeric_limits<double>::infinity();
  const double esv_d = asDouble(esv);
  const double lsv_d = asDouble(log_susv);
  const double Sd = asDouble(S);
  const double ia_d = asDouble(inv_a);
  for (int s = 0; s < Nsim; ++s) {
    double h = draws(i, s);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(h > 0.0))
      h = tiny;
    if (!(h < 1.0))
      h = 1.0 - tiny;
    double lg = sfar_beta_tmb::logit_quantile_value(h, asDouble(log_p),
                                                    asDouble(log_q)) *
                ia_d;
    double A = esv_d + Sd * exp_cap_d(lsv_d + lg);
    double term = -0.5 * A * A;
    if (term > best)
      best = term;
  }
  if (!std::isfinite(best))
    return Type(-1e100);
  Type shift = Type(best);

  // Pass 2: the sum, on the tape, with plain exp -- every exponent is <= 0
  Type acc = Type(0.0);
  for (int s = 0; s < Nsim; ++s) {
    double h = draws(i, s);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(h > 0.0))
      h = tiny;
    if (!(h < 1.0))
      h = 1.0 - tiny;
    Type lg = sfar_beta_tmb::logit_quantile(Type(h), log_p, log_q) * inv_a;
    Type A = esv + S * exp_cap(log_susv + lg);
    acc += exp(Type(-0.5) * A * A - shift);
  }
  if (!(asDouble(acc) > 0.0))
    return Type(-1e100);

  return shift + log(acc) - log_Nsim - Type(0.5) * Wv -
         Type(0.5) * log(Type(2.0 * M_PI));
}

} // namespace sfa_kernel

#endif
