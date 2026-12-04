////////////////////////////////////////////////////////////////////////////////
//
// TMB covariate derivatives of conditional inefficiency
//
////////////////////////////////////////////////////////////////////////////////

// Fixed coefficients and varying inputs ----------
// parmML contains fitted coefficients in the R distribution's native order.
// parm is a row-wise matrix of covariate inputs or direct predictor states.
// The objective returns sum_i E[U_i | eps_i] and REPORT(uCond) returns its
// levels.
// A reverse sweep differentiates those inputs at fixed parmML.
// REPORT does not request an ADREPORT covariance.
// This objective is not the coefficient log-likelihood Hessian.

// Target conventions ----------
// target = 1 varies the frontier matrix Xvar.
// target = 2 varies uHvar, excluding the intercept in the scaling model.
// target = 3 varies the noise matrix vHvar.
// target = 4 varies muHvar for ordinary location families.
// target = 5 supplies direct states (eps, Wu, Wv, mu) when location is needed.
// Without location the direct state uses (eps, Wu, Wv).
// Scaling truncated normal instead uses (eps, usca, Wv), holding tau and cu
// fixed.
// The data target is fixed when the AD tape is built.
// Rows have separate inputs, so differentiating the total yields each row's
// conditional-mean derivatives.
// Higher-level R helpers apply the formula chain rule across equations.

#ifndef sfacrossMargCondEu_hpp
#define sfacrossMargCondEu_hpp

#include "sfacrossMargKernels.hpp"
#include "sfacrossValidation.hpp"

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

template <class Type>
inline Type rowdot(const matrix<Type> &M, int i, const vector<Type> &b, int n) {
  Type s = Type(0);
  for (int k = 0; k < n; k++)
    s += M(i, k) * b(k);
  return s;
}

// Build (epsilon_i, Wu_i, Wv_i) for models without a mu equation.
// Everything starts at the fitted-data state and exactly one component is
// replaced.
template <class Type>
inline void
marg_state(int i, int target, const matrix<Type> &parm,
           const vector<Type> &Yvar, const vector<Type> &beta,
           const vector<Type> &delta, const vector<Type> &phi,
           const vector<Type> &eps_fixed, const vector<Type> &Wu_fixed,
           const vector<Type> &Wv_fixed, Type &eps_i, Type &Wu_i, Type &Wv_i) {
  if (target == 5) {
    eps_i = parm(i, 0);
    Wu_i = parm(i, 1);
    Wv_i = parm(i, 2);
    return;
  }
  eps_i = eps_fixed(i);
  Wu_i = Wu_fixed(i);
  Wv_i = Wv_fixed(i);
  if (target == 1)
    eps_i = Yvar(i) - rowdot(parm, i, beta, beta.size());
  else if (target == 2)
    Wu_i = rowdot(parm, i, delta, delta.size());
  else
    Wv_i = rowdot(parm, i, phi, phi.size());
}

// Same, plus the mu equation (target = 4).
template <class Type>
inline void
marg_state_mu(int i, int target, const matrix<Type> &parm,
              const vector<Type> &Yvar, const vector<Type> &beta,
              const vector<Type> &omega, const vector<Type> &delta,
              const vector<Type> &phi, const vector<Type> &eps_fixed,
              const vector<Type> &mu_fixed, const vector<Type> &Wu_fixed,
              const vector<Type> &Wv_fixed, Type &eps_i, Type &mu_i, Type &Wu_i,
              Type &Wv_i) {
  if (target == 5) {
    eps_i = parm(i, 0);
    Wu_i = parm(i, 1);
    Wv_i = parm(i, 2);
    mu_i = parm(i, 3);
    return;
  }
  eps_i = eps_fixed(i);
  mu_i = mu_fixed(i);
  Wu_i = Wu_fixed(i);
  Wv_i = Wv_fixed(i);
  if (target == 1)
    eps_i = Yvar(i) - rowdot(parm, i, beta, beta.size());
  else if (target == 2)
    Wu_i = rowdot(parm, i, delta, delta.size());
  else if (target == 3)
    Wv_i = rowdot(parm, i, phi, phi.size());
  else
    mu_i = rowdot(parm, i, omega, omega.size());
}

inline void marg_check_target(int target, int max_target) {
  if (target != 5 && (target < 1 || target > max_target))
    Rf_error("target must be 1 (Xvar), 2 (uHvar), 3 (vHvar)%s.",
             max_target >= 4 ? " or 4 (muHvar)" : "");
}

// --- Model 1: Half Normal ----------
template <class Type>
Type sfacrossHnormalUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_hnormal(Wu_i, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 2: Exponential ----------
template <class Type>
Type sfacrossExponormUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_exponential(Wu_i, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 3: Rayleigh ----------
template <class Type>
Type sfacrossRayleighUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_rayleigh(Wu_i, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 4: Truncated Normal ----------
template <class Type>
Type sfacrossTruncnormUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(mu_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 4);

  sfar_validate::partial(
      nXvar, nuZUvar, nvZVvar, nmuZUvar, target, parm, Yvar.size(),
      parmML.size(), nXvar + nuZUvar + nvZVvar + nmuZUvar, epsilon_fixed.size(),
      Wu_fixed.size(), Wv_fixed.size(), S, false);
  if (mu_fixed.size() != Yvar.size())
    Rf_error("The stored location vector must have one value per observation.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> omega = parmML.segment(nXvar, nmuZUvar);
  vector<Type> delta = parmML.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, mu_i, Wu_i, Wv_i;
    marg_state_mu(i, target, parm, Yvar, beta, omega, delta, phi, epsilon_fixed,
                  mu_fixed, Wu_fixed, Wv_fixed, eps_i, mu_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_tnormal(mu_i, Wu_i, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 5: Truncated Normal + Scaling Property ----------
template <class Type>
Type sfacrossTruncnormScaleUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(usca_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), usca_fixed.size(),
                         Wv_fixed.size(), S, true);

  int nDelta = nuZUvar - 1;
  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nDelta);
  Type tau = parmML(nXvar + nDelta);
  Type cu = parmML(nXvar + nDelta + 1);
  vector<Type> phi = parmML.segment(nXvar + nDelta + 2, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i = epsilon_fixed(i);
    Type usca_i = usca_fixed(i);
    Type Wv_i = Wv_fixed(i);
    if (target == 5) {
      eps_i = parm(i, 0);
      usca_i = parm(i, 1);
      Wv_i = parm(i, 2);
    } else if (target == 1)
      eps_i = Yvar(i) - rowdot(parm, i, beta, nXvar);
    else if (target == 2)
      usca_i = rowdot(parm, i, delta, nDelta);
    else
      Wv_i = rowdot(parm, i, phi, nvZVvar);
    uCond(i) = sfa_marg::ucond_tnormalscaling(usca_i, tau, cu, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 6: Generalized Exponential ----------
template <class Type>
Type sfacrossGenexponormUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_genexpo(Wu_i, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 7: Truncated Skewed Laplace ----------
template <class Type>
Type sfacrossTslnormUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_lambda = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_tsl(Wu_i, Wv_i, eps_i, S, log_lambda);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 8: Weibull ----------
// Three routes, one kernel each, on the marg_state pattern: the three
// predictors arrive as fitted-data vectors and exactly one is replaced by the
// design matrix named in `target`.
// No PCF route exists for this family.

// --- 8a: plain Gauss-Laguerre, fixed alpha = 0 rule ----------
template <class Type>
Type sfacrossWeibullUcondGLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(gL_log_x);
  DATA_VECTOR(gL_logw);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(gL_log_x, gL_logw);

  if (gL_logw.size() != gL_log_x.size())
    Rf_error("Incompatible Gauss-Laguerre rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_k = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  // node-only, built once: the same image the likelihood uses
  vector<Type> log_g;
  sfa_kernel::weibull_gl_prepare(gL_log_x, log_k, log_g);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_quad_logimage(Wu_i, Wv_i, eps_i, S, gL_logw, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 8b: exp-sinh double exponential ----------
template <class Type>
Type sfacrossWeibullUcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(de_log_x, de_log_base_weight);

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size())
    Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_k = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  // node-only quantities, shared with the likelihood
  vector<Type> log_g, node_kernel;
  sfa_kernel::weibull_de_prepare(de_x, de_log_x, de_log_base_weight, log_k,
                                 log_g, node_kernel);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_quad_logimage(Wu_i, Wv_i, eps_i, S, node_kernel, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 8c: simulated likelihood ----------
// NOTE the name: .ucond_partial_model builds "...UcondSLPartial" from the rule
// string "sl", so this must not be called SL.
template <class Type>
Type sfacrossWeibullUcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_k = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(N, sim);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_weibull_sl(Wu_i, Wv_i, eps_i, S, log_k, draws, i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 9a: lognormal, Gauss-Hermite ----------
template <class Type>
Type sfacrossLognormalUcondGHPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(mu_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(gH_x);
  DATA_VECTOR(gH_logw);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 4);

  sfar_validate::partial(
      nXvar, nuZUvar, nvZVvar, nmuZUvar, target, parm, Yvar.size(),
      parmML.size(), nXvar + nuZUvar + nvZVvar + nmuZUvar, epsilon_fixed.size(),
      Wu_fixed.size(), Wv_fixed.size(), S, false);
  if (mu_fixed.size() != Yvar.size())
    Rf_error("The stored location vector must have one value per observation.");
  sfar_validate::rule(gH_x, gH_logw);

  if (gH_logw.size() != gH_x.size())
    Rf_error("Incompatible Gauss-Hermite rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> omega = parmML.segment(nXvar, nmuZUvar);
  vector<Type> delta = parmML.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, mu_i, Wu_i, Wv_i;
    marg_state_mu(i, target, parm, Yvar, beta, omega, delta, phi, epsilon_fixed,
                  mu_fixed, Wu_fixed, Wv_fixed, eps_i, mu_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_lognormal_gh(mu_i, Wu_i, Wv_i, eps_i, S, gH_x, gH_logw);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 9b: lognormal, exp-sinh double exponential ----------
template <class Type>
Type sfacrossLognormalUcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(mu_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 4);

  sfar_validate::partial(
      nXvar, nuZUvar, nvZVvar, nmuZUvar, target, parm, Yvar.size(),
      parmML.size(), nXvar + nuZUvar + nvZVvar + nmuZUvar, epsilon_fixed.size(),
      Wu_fixed.size(), Wv_fixed.size(), S, false);
  if (mu_fixed.size() != Yvar.size())
    Rf_error("The stored location vector must have one value per observation.");
  sfar_validate::rule(de_log_x, de_log_base_weight);

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size())
    Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> omega = parmML.segment(nXvar, nmuZUvar);
  vector<Type> delta = parmML.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  // node-only, shared with the likelihood
  vector<Type> log_u;
  sfa_kernel::lognormal_de_prepare(de_log_x, log_u);

  for (int i = 0; i < N; i++) {
    Type eps_i, mu_i, Wu_i, Wv_i;
    marg_state_mu(i, target, parm, Yvar, beta, omega, delta, phi, epsilon_fixed,
                  mu_fixed, Wu_fixed, Wv_fixed, eps_i, mu_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_lognormal_de(mu_i, Wu_i, Wv_i, eps_i, S, log_u,
                                            de_log_base_weight);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 9c: lognormal, simulated likelihood ----------
// The name must end in SLPartial: .ucond_partial_model builds
// "<stem>Ucond<toupper(rule)>Partial" from the rule string "sl".
template <class Type>
Type sfacrossLognormalUcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(mu_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 4);

  sfar_validate::partial(
      nXvar, nuZUvar, nvZVvar, nmuZUvar, target, parm, Yvar.size(),
      parmML.size(), nXvar + nuZUvar + nvZVvar + nmuZUvar, epsilon_fixed.size(),
      Wu_fixed.size(), Wv_fixed.size(), S, false);
  if (mu_fixed.size() != Yvar.size())
    Rf_error("The stored location vector must have one value per observation.");

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> omega = parmML.segment(nXvar, nmuZUvar);
  vector<Type> delta = parmML.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  int N = Yvar.size();

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(N, sim);

  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, mu_i, Wu_i, Wv_i;
    marg_state_mu(i, target, parm, Yvar, beta, omega, delta, phi, epsilon_fixed,
                  mu_fixed, Wu_fixed, Wv_fixed, eps_i, mu_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_lognormal_sl(mu_i, Wu_i, Wv_i, eps_i, S, draws,
                                            i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 10: Gamma ----------
// --- 10a: parabolic cylinder function ----------
template <class Type>
Type sfacrossGammaUcondPCFPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_P = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_gamma_pcf(Wu_i, Wv_i, eps_i, S, log_P);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 10b: dynamic generalized Gauss-Laguerre ----------
template <class Type>
Type sfacrossGammaUcondGLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(nGL);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_P = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  // one atomic call for the whole sample, at shape P only: the numerator
  // integral is the same rule with the node as an extra factor
  CppAD::vector<Type> gl = sfa_kernel::genlaguerre_rule(exp(log_P), nGL);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_gamma_gl(Wu_i, Wv_i, eps_i, S, gl, nGL);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 10c: exp-sinh double exponential ----------
template <class Type>
Type sfacrossGammaUcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(de_log_x, de_log_base_weight);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_P = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  // the node weights the likelihood already builds
  vector<Type> t_node, node_kernel;
  sfa_kernel::de_prepare(de_x, de_log_x, de_log_base_weight, exp(log_P), t_node,
                         node_kernel);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_gamma_de(Wu_i, Wv_i, eps_i, S, t_node, node_kernel);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 10d: simulated likelihood ----------
template <class Type>
Type sfacrossGammaUcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_P = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(N, sim);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_gamma_sl(Wu_i, Wv_i, eps_i, S, exp(log_P), draws,
                                        i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 11: Nakagami ----------
// four ways of doing the same integral As for the gamma, E(u|epsilon) is a
// posterior weighted mean in every case.
//  The two quadrature versions reuse the `root` vector
// (u_q = sigma_u sqrt(x_q/mu)) that the likelihood kernels already build,
// so nothing is computed twice.

// --- 11a: parabolic cylinder function ----------
template <class Type>
Type sfacrossNakagamiUcondPCFPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_mu = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_nakagami_pcf(Wu_i, Wv_i, eps_i, S, log_mu);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 11b: dynamic generalized Gauss-Laguerre ----------
template <class Type>
Type sfacrossNakagamiUcondGLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(nGL);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_mu = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  // one atomic call at shape mu only: the numerator integral is the same rule
  // with sqrt(x) as an extra factor
  CppAD::vector<Type> gl = sfa_kernel::genlaguerre_rule(exp(log_mu), nGL);
  vector<Type> root;
  sfa_kernel::nakagami_gl_prepare(gl, nGL, log_mu, root);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_nakagami_gl(Wu_i, Wv_i, eps_i, S, gl, root, nGL);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 11c: exp-sinh double exponential ----------
template <class Type>
Type sfacrossNakagamiUcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(de_log_x, de_log_base_weight);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_mu = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  // node-only quantities, shared with the likelihood
  vector<Type> root, node_kernel;
  sfa_kernel::nakagami_de_prepare(de_x, de_log_x, de_log_base_weight, log_mu,
                                  root, node_kernel);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_nakagami_de(Wu_i, Wv_i, eps_i, S, root, node_kernel);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 11e: simulated likelihood ----------
template <class Type>
Type sfacrossNakagamiUcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_mu = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(N, sim);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_nakagami_sl(Wu_i, Wv_i, eps_i, S, log_mu, draws,
                                           i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 12: Uniform ----------
// uniform (two scores: u1 respects [0, theta], u2 is its theta -> Inf
//     limit)
// `score` says which score the returned total sums, so the single reverse sweep
// gives that score's partial effects.
// Call the model once per score.
//   score = 1   u1, the score consistent with the fitted support [0, theta]
//   score = 2   u2, the theta -> Inf limit (the half-normal form)
// score is data, so the branch is resolved once while the tape is built and the
// other score never enters it at all.
// That matters asymmetrically: u1 carries trunc_norm_mean's three-regime
// CondExp and u2 does not, so the
// score = 2 tape is much the cheaper of the two.
// Note u2 does not involve Wu -- theta = sqrt(12)*sigma_u is the only place
// sigma_u enters the conditional law, and the limit removes it.
// The target
// = 2 gradient is therefore exactly zero for score = 2, by construction and
// not by cancellation.
template <class Type> Type sfacrossUninormUcond(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);
  DATA_INTEGER(score);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (score < 1 || score > 2)
    Rf_error("score must be 1 (u1, support [0, theta]) or 2 (u2, the "
             "theta -> Inf limit).");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    // the ternary evaluates one branch only, so only that score is taped
    uCond(i) = (score == 1) ? sfa_marg::ucond_uniform1(Wu_i, Wv_i, eps_i, S)
                            : sfa_marg::ucond_uniform2(Wu_i, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 13: Weighted exponential ----------
template <class Type>
Type sfacrossWexponormUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_alpha = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_wexponential(Wu_i, Wv_i, eps_i, S, log_alpha);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 14: Lindley ----------
template <class Type>
Type sfacrossLindleynormUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_lindley(Wu_i, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 15: Folded normal ----------
template <class Type>
Type sfacrossFoldnormUcondPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(mu_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 4);

  sfar_validate::partial(
      nXvar, nuZUvar, nvZVvar, nmuZUvar, target, parm, Yvar.size(),
      parmML.size(), nXvar + nuZUvar + nvZVvar + nmuZUvar, epsilon_fixed.size(),
      Wu_fixed.size(), Wv_fixed.size(), S, false);
  if (mu_fixed.size() != Yvar.size())
    Rf_error("The stored location vector must have one value per observation.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> omega = parmML.segment(nXvar, nmuZUvar);
  vector<Type> delta = parmML.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, mu_i, Wu_i, Wv_i;
    marg_state_mu(i, target, parm, Yvar, beta, omega, delta, phi, epsilon_fixed,
                  mu_fixed, Wu_fixed, Wv_fixed, eps_i, mu_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_foldednormal(mu_i, Wu_i, Wv_i, eps_i, S);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 16: Generalized Gamma ----------
template <class Type>
Type sfacrossGenGammaUcondGLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);
  DATA_INTEGER(nGL);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 2,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (parmML.size() != nXvar + nuZUvar + nvZVvar + 2)
    Rf_error("'parmML' has the wrong length for the generalized gamma model.");

  if (nGL < 2)
    Rf_error("'nGL' must be at least 2.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_d = parmML(nXvar + nuZUvar + nvZVvar);
  Type log_p = parmML(nXvar + nuZUvar + nvZVvar + 1);
  Type a = exp(log_d - log_p);

  const CppAD::vector<Type> gl = sfa_kernel::genlaguerre_rule(a, nGL);
  vector<Type> log_g, node_kernel;
  sfa_kernel::gengamma_gl_prepare(gl, nGL, log_p, log_g, node_kernel);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_quad_logimage(Wu_i, Wv_i, eps_i, S, node_kernel, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

template <class Type>
Type sfacrossGenGammaUcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 2,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(de_log_x, de_log_base_weight);

  if (parmML.size() != nXvar + nuZUvar + nvZVvar + 2)
    Rf_error("'parmML' has the wrong length for the generalized gamma model.");

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size())
    Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_d = parmML(nXvar + nuZUvar + nvZVvar);
  Type log_p = parmML(nXvar + nuZUvar + nvZVvar + 1);

  vector<Type> log_g, node_kernel;
  sfa_kernel::gengamma_de_prepare(de_x, de_log_x, de_log_base_weight,
                                  log_d - log_p, log_p, log_g, node_kernel);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_quad_logimage(Wu_i, Wv_i, eps_i, S, node_kernel, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

template <class Type>
Type sfacrossGenGammaUcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 2,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (parmML.size() != nXvar + nuZUvar + nvZVvar + 2)
    Rf_error("'parmML' has the wrong length for the generalized gamma model.");

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_d = parmML(nXvar + nuZUvar + nvZVvar);
  Type log_p = parmML(nXvar + nuZUvar + nvZVvar + 1);

  int N = Yvar.size();
  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  sfar_qmc::DrawStream draws(N, sim);

  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_gengamma_sl(Wu_i, Wv_i, eps_i, S, log_d, log_p,
                                           draws, i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// Model 17: Birnbaum-Saunders
// --- 17a: Gauss-Hermite ----------
template <class Type>
Type sfacrossBirnSaunUcondGHPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(gh_z);
  DATA_VECTOR(gh_logw);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(gh_z, gh_logw);

  if (gh_logw.size() != gh_z.size())
    Rf_error("Incompatible Gauss-Hermite rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_alpha = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  // node-only, built once: the same image the likelihood uses
  vector<Type> log_g;
  sfa_kernel::bs_gh_prepare(gh_z, log_alpha, log_g);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_bs_quad(Wu_i, Wv_i, eps_i, S, gh_logw, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 17b: exp-sinh double exponential ----------
template <class Type>
Type sfacrossBirnSaunUcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(de_log_x, de_log_base_weight);

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size())
    Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_alpha = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  vector<Type> log_g, node_kernel;
  sfa_kernel::bs_de_prepare(de_log_x, de_log_base_weight, log_alpha, log_g,
                            node_kernel);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_bs_quad(Wu_i, Wv_i, eps_i, S, node_kernel, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- 17c: simulated likelihood ----------
// The name must end in SLPartial: .ucond_partial_model builds
// "<stem>Ucond<toupper(rule)>Partial" from the rule string "sl".
template <class Type>
Type sfacrossBirnSaunUcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_alpha = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(N, sim);

  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_bs_sl(Wu_i, Wv_i, eps_i, S, log_alpha, draws, i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 18: Inverse Gaussian ----------
template <class Type>
Type sfacrossInvGaussUcondGGLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(gl_t);
  DATA_VECTOR(gl_logw);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(gl_t, gl_logw);

  if (gl_logw.size() != gl_t.size())
    Rf_error("Incompatible generalized Laguerre rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_kappa = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  vector<Type> eta, h, log_pim, log_pip;
  sfa_kernel::ig_prepare(gl_t, log_kappa, eta, h, log_pim, log_pip);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_ig_quad(Wu_i, Wv_i, eps_i, S, gl_logw, eta,
                                       log_pim, log_pip);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

template <class Type>
Type sfacrossInvGaussUcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(de_log_x, de_log_base_weight);

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size())
    Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_kappa = parmML(nXvar + nuZUvar + nvZVvar);

  // log_base_weight = logw - log_x, so the t^(-1/2) weight of the
  // Gamma(1/2,1) density reads +log_x/2 here rather than -log_x/2:
  //   logw - log_t/2  =  log_base_weight + log_x/2
  // Term for term what .invgauss_rule_from() builds on the R side.
  const int Q = de_x.size();
  vector<Type> t_node(Q), node_kernel(Q);
  const Type log_gamma_half = Type(0.5723649429247000870717136756765293);
  for (int q = 0; q < Q; ++q) {
    t_node(q) = de_x(q); // no exp()
    node_kernel(q) = de_log_base_weight(q) + Type(0.5) * de_log_x(q) - de_x(q) -
                     log_gamma_half;
  }

  vector<Type> eta, h, log_pim, log_pip;
  sfa_kernel::ig_prepare(t_node, log_kappa, eta, h, log_pim, log_pip);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_ig_quad(Wu_i, Wv_i, eps_i, S, node_kernel, eta,
                                       log_pim, log_pip);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

template <class Type>
Type sfacrossInvGaussUcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 1,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_kappa = parmML(nXvar + nuZUvar + nvZVvar);

  int N = Yvar.size();

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(N, sim);

  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_ig_sl(Wu_i, Wv_i, eps_i, S, log_kappa, draws, i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// --- Model 19: Beta exponential ----------
template <class Type>
Type sfacrossBetaExpoUcondGJPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);
  DATA_INTEGER(nGJ);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 2,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (nGJ < 2)
    Rf_error("'nGJ' must be at least 2.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type a = exp(parmML(nXvar + nuZUvar + nvZVvar));
  Type b = exp(parmML(nXvar + nuZUvar + nvZVvar + 1));

  const CppAD::vector<Type> gj = sfa_betaexpo_gj_rule(a, b, nGJ);
  vector<Type> log_g, node_kernel;
  sfa_kernel::betaexpo_gj_prepare(gj, nGJ, log_g, node_kernel);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_quad_logimage(Wu_i, Wv_i, eps_i, S, node_kernel, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

template <class Type>
Type sfacrossBetaExpoUcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de01_logt);
  DATA_VECTOR(de01_log1mt);
  DATA_VECTOR(de01_logw);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 2,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(de01_logt, de01_logw);

  if (de01_log1mt.size() != de01_logt.size() ||
      de01_logw.size() != de01_logt.size())
    Rf_error("Incompatible tanh-sinh rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_a = parmML(nXvar + nuZUvar + nvZVvar);
  Type log_b = parmML(nXvar + nuZUvar + nvZVvar + 1);

  vector<Type> log_g, node_kernel;
  sfa_kernel::betaexpo_de_prepare(de01_logt, de01_log1mt, de01_logw, log_a,
                                  log_b, log_g, node_kernel);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_quad_logimage(Wu_i, Wv_i, eps_i, S, node_kernel, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

template <class Type>
Type sfacrossBetaExpoUcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 2,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_a = parmML(nXvar + nuZUvar + nvZVvar);
  Type log_b = parmML(nXvar + nuZUvar + nvZVvar + 1);

  int N = Yvar.size();

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(N, sim);

  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_betaexpo_sl(Wu_i, Wv_i, eps_i, S, log_a, log_b,
                                           draws, i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

// 20: GB2
template <class Type>
Type sfacrossGB2UcondGJPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);
  DATA_INTEGER(nGJ);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 3,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (parmML.size() != nXvar + nuZUvar + nvZVvar + 3)
    Rf_error("'parmML' has the wrong length for the GB2-normal model.");

  if (nGJ < 2)
    Rf_error("'nGJ' must be at least 2.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type a = exp(parmML(nXvar + nuZUvar + nvZVvar));
  Type p = exp(parmML(nXvar + nuZUvar + nvZVvar + 1));
  Type q = exp(parmML(nXvar + nuZUvar + nvZVvar + 2));

  const CppAD::vector<Type> gj = sfa_gb2_gj_rule(p, q, nGJ);
  vector<Type> log_g, node_kernel;
  sfa_kernel::gb2_gj_prepare(gj, nGJ, a, log_g, node_kernel);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_quad_logimage(Wu_i, Wv_i, eps_i, S, node_kernel, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

template <class Type>
Type sfacrossGB2UcondDEPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_VECTOR(de01_logt);
  DATA_VECTOR(de01_log1mt);
  DATA_VECTOR(de01_logw);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 3,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);
  sfar_validate::rule(de01_logt, de01_logw);

  if (parmML.size() != nXvar + nuZUvar + nvZVvar + 3)
    Rf_error("'parmML' has the wrong length for the GB2-normal model.");

  if (de01_log1mt.size() != de01_logt.size() ||
      de01_logw.size() != de01_logt.size())
    Rf_error("Incompatible tanh-sinh rule dimensions.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_a = parmML(nXvar + nuZUvar + nvZVvar);
  Type log_p = parmML(nXvar + nuZUvar + nvZVvar + 1);
  Type log_q = parmML(nXvar + nuZUvar + nvZVvar + 2);

  vector<Type> log_g, node_kernel;
  sfa_kernel::gb2_de_prepare(de01_logt, de01_log1mt, de01_logw, log_a, log_p,
                             log_q, log_g, node_kernel);

  int N = Yvar.size();
  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) =
        sfa_marg::ucond_quad_logimage(Wu_i, Wv_i, eps_i, S, node_kernel, log_g);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

template <class Type>
Type sfacrossGB2UcondSLPartial(objective_function<Type> *obj) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_SCALAR(S);
  DATA_INTEGER(target);

  DATA_VECTOR(parmML);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(epsilon_fixed);
  DATA_VECTOR(Wu_fixed);
  DATA_VECTOR(Wv_fixed);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  // AD variables are the selected design matrix;
  // fitted coefficients are data.
  PARAMETER_MATRIX(parm);
  marg_check_target(target, 3);

  sfar_validate::partial(nXvar, nuZUvar, nvZVvar, 0, target, parm, Yvar.size(),
                         parmML.size(), nXvar + nuZUvar + nvZVvar + 3,
                         epsilon_fixed.size(), Wu_fixed.size(), Wv_fixed.size(),
                         S, false);

  if (parmML.size() != nXvar + nuZUvar + nvZVvar + 3)
    Rf_error("'parmML' has the wrong length for the GB2-normal model.");

  if (Nsim < 1)
    Rf_error("'Nsim' must be at least 1.");

  vector<Type> beta = parmML.segment(0, nXvar);
  vector<Type> delta = parmML.segment(nXvar, nuZUvar);
  vector<Type> phi = parmML.segment(nXvar + nuZUvar, nvZVvar);
  Type log_a = parmML(nXvar + nuZUvar + nvZVvar);
  Type log_p = parmML(nXvar + nuZUvar + nvZVvar + 1);
  Type log_q = parmML(nXvar + nuZUvar + nvZVvar + 2);

  int N = Yvar.size();
  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(N, sim);

  vector<Type> uCond(N);
  Type total = Type(0);

  for (int i = 0; i < N; i++) {
    Type eps_i, Wu_i, Wv_i;
    marg_state(i, target, parm, Yvar, beta, delta, phi, epsilon_fixed, Wu_fixed,
               Wv_fixed, eps_i, Wu_i, Wv_i);
    uCond(i) = sfa_marg::ucond_gb2_sl(Wu_i, Wv_i, eps_i, S, log_a, log_p, log_q,
                                      draws, i, Nsim);
    total += uCond(i);
  }

  REPORT(uCond);

  return total;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this

#endif
