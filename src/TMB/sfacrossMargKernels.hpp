////////////////////////////////////////////////////////////////////////////////
//
// Conditional inefficiency expectation kernels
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

// Posterior target ----------
// For one observation, ucond_* evaluates E[U | eps] under the density and links
// in sfacrossKernels.hpp and the corresponding R distribution file.
// For numerical routes this is the ratio of posterior-weighted first-moment and
// density sums using the same fitted quadrature or simulation representation.
// A conditional mean is distinct from a prior mean or E[exp(-U) | eps].
// Normal-tail identities simplify several analytic families.
// The complete set of conditional laws is not a family of truncated normals.
// Gamma and Nakagami SL use proposal weights Z^(P-1) and Z^(2*m-1).
// Their second moments require P > 1/2 and m > 1/4, respectively.
// The prior laws remain proper for every P > 0 and m > 0.
// The finite-bound uniform mean and auxiliary infinite-bound formula are
// separate.
// Covariate differentiation is assembled in sfacrossMargCondEu.hpp.

#ifndef sfacrossMargKernels_hpp
#define sfacrossMargKernels_hpp

#include "sfacrossKernels.hpp"

namespace sfa_marg {

// These live in sfa_kernel.
// sfa_marg is not nested inside it, and the arguments are AD types from the
// CppAD namespace, so unqualified lookup and ADL both miss them;
// without these declarations the header does not compile.
// Only the names actually called UNQUALIFIED from inside the ucond_* bodies
// belong here.
// The node builders (de_prepare, nakagami_*_prepare, weibull_*_prepare) are
// called from sfacrossMargCondEu.hpp with an explicit sfa_kernel:: qualifier,
// so they do not.
using sfa_kernel::exp_cap;
using sfa_kernel::exp_cap_d;
using sfa_kernel::lg_pnorm;
using sfa_kernel::lg_pnorm_gap;
using sfa_kernel::log1mexp_pos;
using sfa_kernel::log_phi;
using sfa_kernel::log_pnorm;
using sfa_kernel::log_pnorm_gap;
using sfa_kernel::mills_g;
using sfa_kernel::mills_residual;
// sfa_acosh1p TAKES c and returns acosh(1 + c);
// sfa_asinh is called unqualified from ucond_bs_sl.
// Imported rather than redefined: this file carried verbatim copies of both,
// and that duplication is how one wrong call (1 + c instead of c) was made
// three times across two headers.
using sfa_kernel::sfa_acosh1p;
using sfa_kernel::sfa_asinh;

// ---- shared set-up for the variance-sum families ----------
template <class Type> struct star {
  Type lss, r_u, r_v, sigmastar;
};

template <class Type> star<Type> make_star(Type Wu, Type Wv) {
  star<Type> s;
  s.lss = logspace_add(Wu, Wv);
  s.r_u = invlogit(Wu - Wv);
  s.r_v = invlogit(Wv - Wu);
  s.sigmastar = exp(Type(0.5) * (Wu + Wv - s.lss));
  return s;
}

// ---- two-component helper ----------
// E(u|e) = sigma_v * (d_a - rho * d_b) / (1 - rho) with rho = exp(-gap_lg).
// offset is log(weight_a / weight_b): 0 for the generalized exponential and the
// weighted exponential, log(2) for the truncated skewed Laplace.
template <class Type>
Type ucond_two(Type Wu, Type Wv, Type eps, Type S, Type mult, Type offset) {
  Type isu = exp(Type(-0.5) * Wu);
  Type isv = exp(Type(-0.5) * Wv);
  Type vu = isu / isv;
  Type esv = S * eps * isv;
  Type a = -(vu + esv);
  Type gap_ab = mult * vu; // b = a - gap_ab, supplied analytically
  Type b = a - gap_ab;
  Type lg_a = lg_pnorm(a);
  Type lg_b = lg_pnorm(b);
  Type gap = offset + lg_pnorm_gap(a, gap_ab, lg_a, lg_b);
  Type rho = exp(-gap);
  Type one_minus_rho = exp(log1mexp_pos(gap));
  Type d_a = mills_residual(a, lg_a);
  Type d_b = mills_residual(b, lg_b);
  return (d_a - rho * d_b) / (one_minus_rho * isv);
}

// ---- mean of a standard normal truncated to [lo, lo + gap] ----------
// Three regimes, because no single expression survives all of them:
//   narrow  the support is far tighter than the normal's scale, so the two
//           endpoints' CDFs agree to every digit;
//           expand in the width instead
//   mid<=0  the usual left-tail form
//   mid>0   its mirror image, since there Phi(lo) and Phi(hi) are both 1 to
//           machine precision and their difference carries no information
template <class Type> Type mills_of(Type x) {
  return exp(-sfa_kernel::half_log_2pi<Type>() - lg_pnorm(x));
}
template <class Type> Type trunc_norm_mean(Type lo, Type gap) {
  Type hi = lo + gap;
  Type mid = lo + Type(0.5) * gap;
  Type w2 = gap * gap;
  Type Es = w2 *
            (-mid / Type(12.0) +
             (Type(3.0) * mid - mid * mid * mid) * w2 / Type(480.0)) /
            (Type(1.0) + (mid * mid - Type(1.0)) * w2 / Type(24.0));
  Type narrow = mid + Es;
  Type gL = log_pnorm_gap(lo, gap, log_pnorm(lo), log_pnorm(hi));
  Type omtL = exp(log1mexp_pos(gL));
  omtL = CppAD::CondExpLt(omtL, Type(1e-300), Type(1e-300), omtL);
  Type left = -(mills_of(hi) - exp(-gL) * mills_of(lo)) / omtL;
  Type gR = log_pnorm_gap(-hi, gap, log_pnorm(-hi), log_pnorm(-lo));
  Type omtR = exp(log1mexp_pos(gR));
  omtR = CppAD::CondExpLt(omtR, Type(1e-300), Type(1e-300), omtR);
  Type right = (mills_of(-lo) - exp(-gR) * mills_of(-hi)) / omtR;
  Type wide = CppAD::CondExpLe(mid, Type(0.0), left, right);
  return CppAD::CondExpLt(w2 * (Type(1.0) + mid * mid), Type(1e-6), narrow,
                          wide);
}

// --- Model 1: half normal ----------
template <class Type> Type ucond_hnormal(Type Wu, Type Wv, Type eps, Type S) {
  star<Type> s = make_star(Wu, Wv);
  Type ratio = -s.r_u * S * eps / s.sigmastar;
  return s.sigmastar * mills_residual(ratio);
}

// --- Model 2: exponential ----------
template <class Type>
Type ucond_exponential(Type Wu, Type Wv, Type eps, Type S) {
  Type sv = exp(Type(0.5) * Wv);
  Type ratio = -S * eps / sv - sv / exp(Type(0.5) * Wu);
  return sv * mills_residual(ratio);
}

// --- Model 3: Rayleigh ----------
// E(u|e) = sigmastar * g(ratio) / d(ratio): the published numerator
// mustar*sigmastar*mills + mustar^2 + sigmastar^2 equals sigmastar^2*g and the
// denominator sigmastar*mills + mustar equals sigmastar*d.
template <class Type> Type ucond_rayleigh(Type Wu, Type Wv, Type eps, Type S) {
  star<Type> s = make_star(Wu, Wv);
  Type ratio = -s.r_u * S * eps / s.sigmastar;
  return s.sigmastar * sfa_kernel::edge_h1_mean(ratio);
}

// --- Model 4: truncated normal ----------
template <class Type>
Type ucond_tnormal(Type mu, Type Wu, Type Wv, Type eps, Type S) {
  star<Type> s = make_star(Wu, Wv);
  Type ratio = (mu * s.r_v - S * s.r_u * eps) / s.sigmastar;
  return s.sigmastar * mills_residual(ratio);
}

// --- Model 5: truncated normal with scaling ----------
template <class Type>
Type ucond_tnormalscaling(Type usca, Type tau, Type cu, Type Wv, Type eps,
                          Type S) {
  return ucond_tnormal(tau * exp(usca), cu + Type(2.0) * usca, Wv, eps, S);
}

template <class Type>
Type ucond_wexponential(Type Wu, Type Wv, Type eps, Type S, Type log_alpha);

// --- Model 6: generalized exponential, fixed GE shape 2 ----------
template <class Type> Type ucond_genexpo(Type Wu, Type Wv, Type eps, Type S) {
  return ucond_wexponential(Wu, Wv, eps, S, Type(0));
}

// --- Model 7: truncated skewed Laplace, positive posterior mixture ----------
template <class Type>
Type ucond_tsl(Type Wu, Type Wv, Type eps, Type S, Type log_lambda) {
  Type ld1 = logspace_add(Type(0), log_lambda);
  Type ld2 = logspace_add(Type(0), log(Type(2)) + log_lambda);
  Type le = ld1 - ld2 + sfa_kernel::ll_exponential(Wu, Wv, eps, S);
  Type lw = log_lambda - ld2 +
            sfa_kernel::ll_wexponential(Wu, Wv, eps, S, log_lambda);
  Type ll = logspace_add(le, lw);
  return exp(le - ll) * ucond_exponential(Wu, Wv, eps, S) +
         exp(lw - ll) * ucond_wexponential(Wu, Wv, eps, S, log_lambda);
}

// --- Model 8: Weibull ----------
// E(u|epsilon) is the posterior weighted mean of the node image mapped back
// to the u scale: u_q = sigma_u x_q^(1/k).
// log_g is that image on the LOG
// scale, exactly what weibull_gl_prepare and weibull_de_prepare already build
// for the likelihood, so the two share one node set and nothing is computed
// twice.
// One kernel for GL and DE, as in the likelihood: they differ only in which
// nodes and weights arrive.
// There is no PCF route -- the Weibull-normal convolution has no closed form
// for general k.
// The cap: 1/k multiplies log_x and the exp-sinh rule reaches log x = 473,
// so the image overflows for ordinary k.
// g_q is capped rather than clamped after the fact, and the numerator
// accumulates w_q * g_q, so a capped node
// contributes 0 * 1.9e130 = 0 instead of 0 * Inf = NaN.
// sigma_u multiplies
// the finished ratio, never an individual node.
template <class Type>
Type ucond_quad_logimage(Type Wu, Type Wv, Type eps, Type S,
                         const vector<Type> &node_kernel,
                         const vector<Type> &log_g) {
  const int Q = node_kernel.size();
  Type su = exp(Type(0.5) * Wu);
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double lsusv_d = asDouble(log_susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A = esv_d + S_d * exp_cap_d(lsusv_d + asDouble(log_g(q)));
    const double lt = asDouble(node_kernel(q)) - 0.5 * A * A;
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swg = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = esv + S * exp_cap(log_susv + log_g(q));
    Type w = exp(node_kernel(q) + log_phi(A) - Type(m));
    sw += w;
    swg += w * exp_cap(log_g(q));
  }
  return su * swg / sw;
}

// --- 8c: simulated likelihood ----------
// u is drawn from its own prior, u_r = sigma_u T_r^(1/k) with
// T_r = -log(1-H_r) ~ Exp(1), and the posterior weight is phi(A_r).
// So
// E(u|eps) = sum(w_r u_r)/sum(w_r) and both the 1/Nsim and the 1/sigma_v
// cancel.
// Unlike the gamma's SL kernel, which averages the unbounded weight
// Z^(P-1), the weight here is bounded by 1/sqrt(2 pi) and has finite
// variance for every k.
template <class Type>
Type ucond_weibull_sl(Type Wu, Type Wv, Type eps, Type S, Type log_k,
                      const sfar_qmc::DrawStream &draws, int i, int Nsim) {
  Type su = exp(Type(0.5) * Wu);
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type inv_k = exp(-log_k);

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swg = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    // log of an Exp(1) draw: a double constant, so it carries no tape
    const Type lg = inv_k * Type(std::log(-std::log1p(-H)));
    Type A = esv + S * exp_cap(log_susv + lg);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - lt_d));
        sw *= rescale;
        swg *= rescale;
      }
      max_log_d = lt_d;
    }
    Type w = exp(log_term - Type(max_log_d));
    sw += w;
    swg += w * exp_cap(lg);
  }
  return su * swg / sw;
}

// --- Model 9: lognormal ----------
// --- 9a: Gauss-Hermite ----------
template <class Type>
Type ucond_lognormal_gh(Type mu, Type Wu, Type Wv, Type eps, Type S,
                        const vector<Type> &gH_x, const vector<Type> &gH_logw) {
  const int Q = gH_x.size();
  Type sv = exp(Type(0.5) * Wv);
  Type esv = eps / exp(Type(0.5) * Wv);
  Type su = exp(Type(0.5) * Wu);
  const Type rt2 = Type(1.4142135623730950488016887242097);
  Type base = mu - Type(0.5) * Wv;

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double base_d = asDouble(base), su_d = asDouble(su);
  const double rt2_d = 1.4142135623730950488016887242097;
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A =
        esv_d + S_d * exp_cap_d(base_d + rt2_d * su_d * asDouble(gH_x(q)));
    const double lt = asDouble(gH_logw(q)) - 0.5 * A * A;
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swg = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type lg = base + rt2 * su * gH_x(q); // log(u/sigma_v)
    Type A = esv + S * exp_cap(lg);
    Type w = exp(gH_logw(q) + log_phi(A) - Type(m));
    sw += w;
    swg += w * exp_cap(lg);
  }
  return sv * swg / sw;
}

// --- 9b: exp-sinh double exponential ----------
template <class Type>
Type ucond_lognormal_de(Type mu, Type Wu, Type Wv, Type eps, Type S,
                        const vector<Type> &log_u,
                        const vector<Type> &de_log_base_weight) {
  const int Q = log_u.size();
  Type sv = exp(Type(0.5) * Wv);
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
    const double lt =
        asDouble(de_log_base_weight(q)) - 0.5 * z * z - 0.5 * A * A;
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swg = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type lg = log_u(q) + shift; // log(u/sigma_v)
    Type A = esv + S * exp_cap(lg);
    Type z = (log_u(q) - mu) * inv_su;
    Type w = exp(de_log_base_weight(q) + log_phi(z) + log_phi(A) - Type(m));
    sw += w;
    swg += w * exp_cap(lg);
  }
  return sv * swg / sw;
}

// --- 9c: simulated likelihood ----------
// Both the 1/Nsim and the 1/sigma_v cancel in the ratio.
template <class Type>
Type ucond_lognormal_sl(Type mu, Type Wu, Type Wv, Type eps, Type S,
                        const sfar_qmc::DrawStream &draws, int i, int Nsim) {
  Type sv = exp(Type(0.5) * Wv);
  Type esv = eps / exp(Type(0.5) * Wv);
  Type su = exp(Type(0.5) * Wu);
  Type base = mu - Type(0.5) * Wv;

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swg = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    const Type q_r = Type(atomic::Rmath::Rf_qnorm5(H, 0.0, 1.0, 1, 0));
    Type lg = base + su * q_r;
    Type A = esv + S * exp_cap(lg);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - lt_d));
        sw *= rescale;
        swg *= rescale;
      }
      max_log_d = lt_d;
    }
    Type w = exp(log_term - Type(max_log_d));
    sw += w;
    swg += w * exp_cap(lg);
  }
  return sv * swg / sw;
}

// --- Model 10: gamma ----------
// --- 10a: parabolic cylinder function ----------
// E[U | eps] = sigma_v*meanT(log_P, z).
// Here z = S*eps/sigma_v + sigma_v/sigma_u and meanT is the first moment
// of the positive-power integral at order P.
template <class Type>
Type ucond_gamma_pcf(Type Wu, Type Wv, Type eps, Type S, Type log_P) {
  Type inv_sv = exp(Type(-0.5) * Wv);
  Type z = S * eps * inv_sv + exp(Type(0.5) * (Wv - Wu));
  return exp(Type(.5) * Wv) * sfa_pcf_tmb::meanT(log_P, z);
}

// --- 10b: dynamic generalized Gauss-Laguerre ----------
// ONE rule, at shape P.
// The numerator integral is
// Integral x^P e^-x phi dx = Integral x^(P-1) e^-x (x phi) dx, so the shape-P
// rule serves both and E(u|eps) = sigma_u * sum(w_q x_q)/sum(w_q).
// A second
// rule at shape P+1 is not needed and was in fact slightly less accurate:
// at P = 2, eps = -2 the two-rule form gave 3.6e-02 against 2.6e-03 here.
// gl is the same atomic output the likelihood uses.
template <class Type>
Type ucond_gamma_gl(Type Wu, Type Wv, Type eps, Type S,
                    const CppAD::vector<Type> &gl, int nGL) {
  Type su = exp(Type(0.5) * Wu);
  Type sv = exp(Type(0.5) * Wv);
  const int offset_x = 0, offset_logp = nGL;

  const double eps_d = asDouble(eps), S_d = asDouble(S);
  const double su_d = asDouble(su), sv_d = asDouble(sv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < nGL; ++q) {
    const double A = (eps_d + S_d * su_d * asDouble(gl[offset_x + q])) / sv_d;
    const double lt = asDouble(gl[offset_logp + q]) - 0.5 * A * A;
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swx = Type(0.0);
  for (int q = 0; q < nGL; ++q) {
    Type xq = gl[offset_x + q];
    Type A = (eps + S * su * xq) / sv;
    Type w = exp(gl[offset_logp + q] + log_phi(A) - Type(m));
    sw += w;
    swx += w * xq;
  }
  return su * swx / sw;
}

// --- 10c: exp-sinh double exponential ----------
// Same shape, with the weights sfa_kernel::de_prepare already builds for the
// likelihood, so the two share one node set.
template <class Type>
Type ucond_gamma_de(Type Wu, Type Wv, Type eps, Type S,
                    const vector<Type> &t_node,
                    const vector<Type> &node_kernel) {
  const int Q = t_node.size();
  Type su = exp(Type(0.5) * Wu);
  Type sv = exp(Type(0.5) * Wv);

  const double eps_d = asDouble(eps), S_d = asDouble(S);
  const double su_d = asDouble(su), sv_d = asDouble(sv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A = (eps_d + S_d * su_d * asDouble(t_node(q))) / sv_d;
    const double lt = asDouble(node_kernel(q)) - 0.5 * A * A;
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swt = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = (eps + S * su * t_node(q)) / sv;
    Type w = exp(node_kernel(q) + log_phi(A) - Type(m));
    sw += w;
    swt += w * t_node(q);
  }
  return su * swt / sw;
}

// --- 10d: simulated likelihood ----------
// Z is already on the u scale, so E(u|eps) = sum(w_r Z_r)/sum(w_r) with
// w_r = Z_r^(P-1): no separate numerator accumulator, and the 1/Nsim cancels.
// METHOD LIMITATION: the truncated density is positive at the origin, so
// E[Z^(2P-2)] diverges for P <= 0.5 and the weights have infinite variance
// there.
// At P = 0.2 the likelihood version was still 1.6 log units off at
// 100000 draws;
// the same applies here, per observation.
template <class Type>
Type ucond_gamma_sl(Type Wu, Type Wv, Type eps, Type S, Type P,
                    const sfar_qmc::DrawStream &draws, int i, int Nsim) {
  Type sigma_v = exp(Type(0.5) * Wv);
  Type alpha = S * eps * exp(Type(-0.5) * Wv) + exp(Type(0.5) * (Wv - Wu));
  // log_pnorm, not log(pnorm(.)): the latter is -Inf past alpha = 37
  Type tail_probability = exp(log_pnorm(-alpha));

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swZ = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    Type upper_probability = tail_probability * Type(1.0 - draws(i, r));
    Type Z = sigma_v * (-qnorm(upper_probability) - alpha);
    Type log_term = (P - Type(1.0)) * log(Z);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d)) {
      continue;
    }
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - lt_d));
        sw *= rescale;
        swZ *= rescale;
      }
      max_log_d = lt_d;
    }
    Type w = exp(log_term - Type(max_log_d));
    sw += w;
    swZ += w * Z;
  }
  return swZ / sw;
}

// --- Model 11: Nakagami ----------
// Same statement as the gamma: E(u|epsilon) is the posterior weighted mean of
// the integration variable, mapped back to the u scale.
// For the two quadrature
// methods that map is u_q = sigma_u sqrt(x_q / mu), which is exactly the
// `root` vector sfa_kernel::nakagami_gl_prepare and nakagami_de_prepare already
// build for the likelihood, so the two share one node set.

// --- 11a: parabolic cylinder function ----------
// u = kappa t with kappa = sigma_u sigma_v / sqrt(D), D = sigma_u^2 +
// 2 mu sigma_v^2, and t carrying order q = 2 mu, so
// E[U | eps] = kappa*meanT(log(q), z), with z = S*eps*kappa/sigma_v^2.
template <class Type>
Type ucond_nakagami_pcf(Type Wu, Type Wv, Type eps, Type S, Type log_mu) {
  Type log_q = log(Type(2.0)) + log_mu;
  Type log_D = logspace_add(Wu, log_q + Wv);
  Type log_kappa = Type(0.5) * (Wu + Wv - log_D);
  Type z = S * eps * exp(log_kappa - Wv);
  return exp(log_kappa) * sfa_pcf_tmb::meanT(log_q, z);
}

// --- 11b: dynamic generalized Gauss-Laguerre ----------
// ONE rule, at shape mu.
// The numerator integral is
// Integral x^(mu-1/2) e^-x phi dx = Integral x^(mu-1) e^-x (sqrt(x) phi) dx,
// so the shape-mu rule serves both and the Gamma(mu+1/2)/Gamma(mu) ratio
// disappears: E(u|epsilon) = sum(w_q u_q)/sum(w_q) with u_q = sigma_u root_q.
// Accuracy against a two-rule form is comparable rather than uniformly
// better (3.3e-05 vs 3.3e-05 at mu = 0.5, eps = -1.5;
// 1.2e-06 vs 4.9e-07 at
// mu = 3, eps = 0.4), but it halves the atomic work.
// Both degrade for small
// mu, so GL is not the method to lean on there.
template <class Type>
Type ucond_nakagami_gl(Type Wu, Type Wv, Type eps, Type S,
                       const CppAD::vector<Type> &gl, const vector<Type> &root,
                       int nGL) {
  Type su = exp(Type(0.5) * Wu);
  Type esv = eps * exp(Type(-0.5) * Wv);
  Type susv = exp(Type(0.5) * (Wu - Wv));
  const int offset_logp = nGL;

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double susv_d = asDouble(susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < nGL; ++q) {
    const double A = esv_d + S_d * susv_d * asDouble(root(q));
    const double lt = asDouble(gl[offset_logp + q]) - 0.5 * A * A;
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swr = Type(0.0);
  for (int q = 0; q < nGL; ++q) {
    Type A = esv + S * susv * root(q);
    Type w = exp(gl[offset_logp + q] + log_phi(A) - Type(m));
    sw += w;
    swr += w * root(q);
  }
  return su * swr / sw;
}

// --- 11c: exp-sinh double exponential ----------
template <class Type>
Type ucond_nakagami_de(Type Wu, Type Wv, Type eps, Type S,
                       const vector<Type> &root,
                       const vector<Type> &node_kernel) {
  const int Q = root.size();
  Type su = exp(Type(0.5) * Wu);
  Type esv = eps * exp(Type(-0.5) * Wv);
  Type susv = exp(Type(0.5) * (Wu - Wv));

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double susv_d = asDouble(susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A = esv_d + S_d * susv_d * asDouble(root(q));
    const double lt = asDouble(node_kernel(q)) - 0.5 * A * A;
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swr = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = esv + S * susv * root(q);
    Type w = exp(node_kernel(q) + log_phi(A) - Type(m));
    sw += w;
    swr += w * root(q);
  }
  return su * swr / sw;
}

// --- 11d: simulated likelihood ----------
// Z is already on the u scale, so E(u|eps) = sum(w_r Z_r)/sum(w_r) with
// w_r = Z_r^(2mu-1).
// Its proposal-weight second moment requires mu > 0.25.
// The implemented prior permits all mu > 0, so that condition is not automatic.
template <class Type>
Type ucond_nakagami_sl(Type Wu, Type Wv, Type eps, Type S, Type log_mu,
                       const sfar_qmc::DrawStream &draws, int i, int Nsim) {
  Type mu = exp(log_mu);
  Type log_D = logspace_add(Wu, log(Type(2.0)) + log_mu + Wv);
  Type sigma_star = exp(Type(0.5) * (Wv + Wu - log_D));
  Type alpha = S * eps * exp(Type(0.5) * (Wu - log_D - Wv));
  // log_pnorm, not log(pnorm(.)): the latter is -Inf past alpha = 37
  Type tail_probability = exp(log_pnorm(-alpha));
  Type exponent = Type(2.0) * mu - Type(1.0);

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swZ = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    Type upper_probability = tail_probability * Type(1.0 - draws(i, r));
    Type Z = sigma_star * (-qnorm(upper_probability) - alpha);
    Type log_term = exponent * log(Z);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d)) {
      continue;
    }
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - lt_d));
        sw *= rescale;
        swZ *= rescale;
      }
      max_log_d = lt_d;
    }
    Type w = exp(log_term - Type(max_log_d));
    sw += w;
    swZ += w * Z;
  }
  return swZ / sw;
}

// --- Model 12a: uniform, score u1 (support [0, theta] respected) ----------
// u | eps is N(-S*eps, sigma_v^2) truncated to [0, theta];
// in standardised
// terms u = sigma_v * (z1 - Z) with Z on [z1 - w, z1].
template <class Type> Type ucond_uniform1(Type Wu, Type Wv, Type eps, Type S) {
  Type sv = exp(Type(0.5) * Wv);
  Type w = sqrt(Type(12.0)) * exp(Type(0.5) * (Wu - Wv)); // theta / sigma_v
  Type z1 = -S * eps / sv;
  return sv * (z1 - trunc_norm_mean(z1 - w, w));
}

// --- Model 12b: uniform, score u2 (theta -> Inf limit) ----------
template <class Type> Type ucond_uniform2(Type Wu, Type Wv, Type eps, Type S) {
  Type sv = exp(Type(0.5) * Wv);
  return sv * mills_residual(-S * eps / sv);
}

// --- Model 13: weighted exponential ----------
template <class Type>
Type ucond_wexponential(Type Wu, Type Wv, Type eps, Type S, Type log_alpha) {
  Type sv = exp(Wv / Type(2)), r = exp((Wv - Wu) / Type(2));
  Type q = S * eps / sv, a = -(q + r), delta = exp(log_alpha) * r;
  Type eta = delta * sfa_kernel::edge_h1_mean(a);
  Type abs_a = CppAD::CondExpGe(a, Type(0), a, -a);
  Type delta_reg = CppAD::CondExpLe(eta, Type(.25), Type(1) + abs_a, delta);
  Type delta_small = CppAD::CondExpLe(eta, Type(.25), delta, Type(0));
  Type b = a - delta_reg, la = lg_pnorm(a), lb = lg_pnorm(b);
  Type gap = lg_pnorm_gap(a, delta_reg, la, lb);
  Type rho = exp(-gap), denominator = exp(log1mexp_pos(gap));
  Type regular =
      sv * (mills_residual(a, la) - rho * mills_residual(b, lb)) / denominator;
  sfa_kernel::edge_we_state<Type> small =
      sfa_kernel::edge_we_close(Wu, Wv, eps, S, log_alpha, delta_small);
  return CppAD::CondExpLe(eta, Type(.25), small.mean, regular);
}

// --- Model 14: Lindley ----------
template <class Type> Type ucond_lindley(Type Wu, Type Wv, Type eps, Type S) {
  Type sv = exp(Type(0.5) * Wv);
  Type z = -S * eps / sv - sv / exp(Type(0.5) * Wu);
  Type lg = lg_pnorm(z);
  Type d = mills_residual(z, lg);
  Type g = mills_g(z, lg);
  // NOTE: the published numerator reads dnorm(ratio*(1+mustar));
  // it needs
  // dnorm(ratio)*(1+mustar).
  // In this regrouping the whole thing is d and g.
  return sv * (d + sv * g) / (Type(1.0) + sv * d);
}

// --- Model 15: folded normal ----------
template <class Type>
Type ucond_foldednormal(Type mu, Type Wu, Type Wv, Type eps, Type S) {
  star<Type> s = make_star(Wu, Wv);
  Type inv_ss = exp(-s.lss);
  Type z1 = (mu * s.r_v - S * s.r_u * eps) / s.sigmastar;
  Type z2 = (-mu * s.r_v - S * s.r_u * eps) / s.sigmastar;
  Type lp1 = log_pnorm(z1), lp2 = log_pnorm(z2);
  // (mu + S*eps)^2 - (mu - S*eps)^2 = 4*mu*S*eps, so the mixture weights need
  // no exponentials of the densities themselves
  Type log_odds = lp1 - lp2 - Type(2.0) * S * eps * mu * inv_ss;
  Type p1 = invlogit(log_odds);
  Type p2 = invlogit(-log_odds);
  return s.sigmastar * (p1 * mills_residual(z1, lg_pnorm(z1)) +
                        p2 * mills_residual(z2, lg_pnorm(z2)));
}

// 16: Generalized gamma
// E(u|eps) on the two quadrature routes is sfa_marg::ucond_quad_logimage on
// the same (node_kernel, log_g) pair the likelihood builds, so there is nothing
// to add for GL or DE.
// Only the SL variant is new.

template <class Type>
Type ucond_gengamma_sl(Type Wu, Type Wv, Type eps, Type S, Type log_d,
                       Type log_p, const sfar_qmc::DrawStream &draws, int i,
                       int Nsim) {
  Type su = exp(Type(0.5) * Wu);
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type inv_p = exp(-log_p);

  Type ad = exp(log_d - log_p);
  if (!(asDouble(ad) > 0.0))
    return Type(0.0);

  // Accumulate in one pass with running rescaling.
  // Evaluate each gamma quantile once and apply the same validity checks to the
  // shift and the weighted sum.
  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swg = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    Type T = qgamma(Type(H), ad, Type(1));
    // T underflows to EXACTLY zero for small a: qgamma(H, a) ~ H^(1/a), so at
    // a = 2.4e-04 that is H^4168 and happens for 84% of any stream.
    // Such a
    // draw carries no information and is skipped, not treated as fatal.
    if (!(asDouble(T) > 0.0) || !std::isfinite(asDouble(T)))
      continue;
    Type lg = inv_p * log(T);
    Type A = esv + S * exp_cap(log_susv + lg);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - lt_d));
        sw *= rescale;
        swg *= rescale;
      }
      max_log_d = lt_d;
    }
    Type w = exp(log_term - Type(max_log_d));
    sw += w;
    swg += w * exp_cap(lg);
  }
  if (!(asDouble(sw) > 0.0))
    return Type(0.0);

  return su * swg / sw;
}

// --- Model 17: Birnbaum-Saunders ----------
template <class Type>
Type ucond_bs_quad(Type Wu, Type Wv, Type eps, Type S,
                   const vector<Type> &node_kernel, const vector<Type> &log_g) {
  const int Q = node_kernel.size();
  Type su = exp(Type(0.5) * Wu);
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);

  const double esv_d = asDouble(esv), S_d = asDouble(S);
  const double lsusv_d = asDouble(log_susv);
  double m = -std::numeric_limits<double>::infinity();
  for (int q = 0; q < Q; ++q) {
    const double A = esv_d + S_d * exp_cap_d(lsusv_d + asDouble(log_g(q)));
    const double lt = asDouble(node_kernel(q)) - 0.5 * A * A;
    if (lt > m)
      m = lt;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swg = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type A = esv + S * exp_cap(log_susv + log_g(q));
    Type w = exp(node_kernel(q) + log_phi(A) - Type(m));
    sw += w;
    swg += w * exp_cap(log_g(q));
  }
  return su * swg / sw;
}

// --- 17c: simulated likelihood ----------
// Both the 1/Nsim and the 1/sigma_v cancel in the ratio.
template <class Type>
Type ucond_bs_sl(Type Wu, Type Wv, Type eps, Type S, Type log_alpha,
                 const sfar_qmc::DrawStream &draws, int i, int Nsim) {
  Type su = exp(Type(0.5) * Wu);
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type half_alpha = Type(0.5) * exp(log_alpha);

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swg = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    const Type z_r = Type(atomic::Rmath::Rf_qnorm5(H, 0.0, 1.0, 1, 0));
    Type lg = Type(2.0) * sfa_asinh(half_alpha * z_r);
    Type A = esv + S * exp_cap(log_susv + lg);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - lt_d));
        sw *= rescale;
        swg *= rescale;
      }
      max_log_d = lt_d;
    }
    Type w = exp(log_term - Type(max_log_d));
    sw += w;
    swg += w * exp_cap(lg);
  }
  return su * swg / sw;
}

// 18: Inverse Gaussian:

// E(u|eps) = sigma_u E[e^(pm eta) | eps], so sigma_u multiplies the finished
// ratio once.
// The capped image keeps a dropped node at 0 * 1.9e130 = 0
// rather than 0 * Inf = NaN.

template <class Type>
Type ucond_ig_quad(Type Wu, Type Wv, Type eps, Type S,
                   const vector<Type> &node_kernel, const vector<Type> &eta,
                   const vector<Type> &log_pim, const vector<Type> &log_pip) {
  const int Q = node_kernel.size();
  Type su = exp(Type(0.5) * Wu);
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
    const double lm = nk + asDouble(log_pim(q)) - 0.5 * Am * Am;
    const double lp = nk + asDouble(log_pip(q)) - 0.5 * Ap * Ap;
    if (lm > m)
      m = lm;
    if (lp > m)
      m = lp;
  }
  if (!std::isfinite(m))
    m = 0.0;

  Type sw = Type(0.0), swg = Type(0.0);
  for (int q = 0; q < Q; ++q) {
    Type Am = esv + S * exp_cap(log_susv - eta(q));
    Type Ap = esv + S * exp_cap(log_susv + eta(q));
    Type wm = exp(node_kernel(q) + log_pim(q) + log_phi(Am) - Type(m));
    Type wp = exp(node_kernel(q) + log_pip(q) + log_phi(Ap) - Type(m));
    sw += wm + wp;
    swg += wm * exp_cap(-eta(q)) + wp * exp_cap(eta(q));
  }
  return su * swg / sw;
}

template <class Type>
Type ucond_ig_sl(Type Wu, Type Wv, Type eps, Type S, Type log_kappa,
                 const sfar_qmc::DrawStream &draws, int i, int Nsim) {
  Type su = exp(Type(0.5) * Wu);
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type inv_kappa = exp(-log_kappa);

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swg = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    const double z_d =
        atomic::Rmath::Rf_qnorm5(0.5 * (1.0 + H), 0.0, 1.0, 1, 0);
    const double t_d = 0.5 * z_d * z_d;
    if (!std::isfinite(t_d) || t_d < 0.0)
      continue;
    Type c = Type(t_d) * inv_kappa;
    Type eta = sfa_acosh1p(c); // c, not 1 + c: the helper already does the 1 +
    Type l1p = logspace_add(Type(0.0), -eta);
    Type t1 = -l1p + log_phi(esv + S * exp_cap(log_susv - eta));
    Type t2 = -eta - l1p + log_phi(esv + S * exp_cap(log_susv + eta));
    const double d1 = asDouble(t1), d2 = asDouble(t2);
    const double hi = (d1 > d2) ? d1 : d2;
    if (!std::isfinite(hi))
      continue;
    if (hi > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - hi));
        sw *= rescale;
        swg *= rescale;
      }
      max_log_d = hi;
    }
    Type wm = exp(t1 - Type(max_log_d));
    Type wp = exp(t2 - Type(max_log_d));
    sw += wm + wp;
    swg += wm * exp_cap(-eta) + wp * exp_cap(eta);
  }
  return su * swg / sw;
}

// 19: beta exponential

// E(u|eps) = sigma_u E[-log T | eps], which is ucond_quad_logimage (the
// renamed ucond_weibull_quad) with the same log_g the likelihood used.
// The SL route needs one new kernel because the draw mechanics differ:

template <class Type>
Type ucond_betaexpo_sl(Type Wu, Type Wv, Type eps, Type S, Type log_a,
                       Type log_b, const sfar_qmc::DrawStream &draws, int i,
                       int Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);

  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swg = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    Type rt = sfar_beta_tmb::logit_quantile(Type(H), log_b, log_a);
    Type lg = sfar_beta_tmb::log_softplus(-rt);
    Type A = esv + S * exp_cap(log_susv + lg);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - lt_d));
        sw *= rescale;
        swg *= rescale;
      }
      max_log_d = lt_d;
    }
    Type w = exp(log_term - Type(max_log_d));
    sw += w;
    swg += w * exp_cap(Wu / Type(2) + lg);
  }
  return swg / sw;
}

// 20: GB2
template <class Type>
Type ucond_gb2_sl(Type Wu, Type Wv, Type eps, Type S, Type log_a, Type log_p,
                  Type log_q, const sfar_qmc::DrawStream &draws, int i,
                  int Nsim) {
  Type esv = eps / exp(Type(0.5) * Wv);
  Type log_susv = Type(0.5) * (Wu - Wv);
  Type inv_a = exp(-log_a);

  // One-pass rescaling;
  // draw images and numerator contributions stay on the combined observation
  // scale before any overflow cap.
  double max_log_d = -std::numeric_limits<double>::infinity();
  Type sw = Type(0.0), swg = Type(0.0);
  for (int r = 0; r < Nsim; ++r) {
    double H = draws(i, r);
    const double tiny = std::numeric_limits<double>::epsilon();
    if (!(H > 0.0))
      H = tiny;
    if (!(H < 1.0))
      H = 1.0 - tiny;
    Type lg = sfar_beta_tmb::logit_quantile(Type(H), log_p, log_q) * inv_a;
    Type A = esv + S * exp_cap(log_susv + lg);
    Type log_term = log_phi(A);
    const double lt_d = asDouble(log_term);
    if (!std::isfinite(lt_d))
      continue;
    if (lt_d > max_log_d) {
      if (std::isfinite(max_log_d)) {
        const Type rescale = Type(std::exp(max_log_d - lt_d));
        sw *= rescale;
        swg *= rescale;
      }
      max_log_d = lt_d;
    }
    Type w = exp(log_term - Type(max_log_d));
    sw += w;
    swg += w * exp_cap(Wu / Type(2) + lg);
  }
  if (!(asDouble(sw) > 0.0))
    return Type(0.0);

  return swg / sw;
}

} // namespace sfa_marg

#endif
