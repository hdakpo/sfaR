////////////////////////////////////////////////////////////////////////////////
//
// TMB frontier likelihood assembly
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

// Likelihood contract ----------
// These functions split the native coefficient blocks, form predictors and call
// the per-observation densities in sfacrossKernels.hpp.
// The parameter-order notes identify the matching R distribution file.
// Weights are fixed, nonnegative likelihood weights.
// Zero-weight observations are skipped before evaluating their kernels.
// The return value is the positive weighted log likelihood.
// Optional class parameters, output densities and epsilon overrides reuse the
// same kernels for mixture and other composed-model callers.
// Their calling modes retain the ordinary single-frontier parameter convention.

#ifndef sfacrossLikelihoods_hpp
#define sfacrossLikelihoods_hpp

#include "sfacrossKernels.hpp"
#include "sfacrossValidation.hpp"

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

// Optional component hooks reuse the identical single-class kernels in a
// mixture.
// Standalone calls keep their original parameter/data interface.
template <class Type>
vector<Type> sfa_class_parameter(objective_function<Type> *obj,
                                 const vector<Type> *external) {
  if (external)
    return *external;
  PARAMETER_VECTOR(parm);
  return parm;
}
template <class Type>
void sfa_class_accumulate(Type &total, vector<Type> *density, int i,
                          const Type &contribution) {
  total += contribution;
  if (density)
    (*density)(i) = contribution;
}

// --- Model 1: Half Normal ----------
// R convention: R/sfacross-hnormal.R.
// Parameter order: beta, delta, phi.
template <class Type>
Type sfacrossHnormal(objective_function<Type> *obj,
                     const vector<Type> *class_parm = NULL,
                     vector<Type> *class_density = NULL,
                     const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(S);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_hnormal(Wu(i), Wv(i), epsilon(i), Type(S)) * wHvar(i));
  }

  return logLik;
}

// --- Model 2: Exponential ----------
// R convention: R/sfacross-exponential.R.
// Parameter order: beta, delta, phi.
template <class Type>
Type sfacrossExponential(objective_function<Type> *obj,
                         const vector<Type> *class_parm = NULL,
                         vector<Type> *class_density = NULL,
                         const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(S);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_exponential(Wu(i), Wv(i), epsilon(i), Type(S)) *
            wHvar(i));
  }

  return logLik;
}

// --- Model 3: Rayleigh ----------
// R convention: R/sfacross-rayleigh.R.
// Parameter order: beta, delta, phi.
template <class Type>
Type sfacrossRayleigh(objective_function<Type> *obj,
                      const vector<Type> *class_parm = NULL,
                      vector<Type> *class_density = NULL,
                      const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(S);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_rayleigh(Wu(i), Wv(i), epsilon(i), Type(S)) * wHvar(i));
  }

  return logLik;
}

// --- Model 4: Truncated Normal ----------
// R convention: R/sfacross-tnormal.R.
// Parameter order: beta, omega, delta, phi.
template <class Type>
Type sfacrossTnormal(objective_function<Type> *obj,
                     const vector<Type> *class_parm = NULL,
                     vector<Type> *class_density = NULL,
                     const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_MATRIX(muHvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_INTEGER(S);
  DATA_VECTOR(wHvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(),
                            nXvar + nuZUvar + nvZVvar + nmuZUvar, Type(S));
  sfar_validate::location(muHvar, Yvar.size(), nmuZUvar);

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> omega = parm.segment(nXvar, nmuZUvar);
  vector<Type> delta = parm.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  vector<Type> mu = muHvar * omega;
  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_tnormal(mu(i), Wu(i), Wv(i), epsilon(i), Type(S)) *
            wHvar(i));
  }

  return logLik;
}

// --- Model 5: Truncated Normal + Scaling Property ----------
// R convention: R/sfacross-tnormal-scaling.R.
// Parameter order: beta, delta, tau, cu, phi.
template <class Type>
Type sfacrossTnormalscaling(objective_function<Type> *obj,
                            const vector<Type> *class_parm = NULL,
                            vector<Type> *class_density = NULL,
                            const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(S);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  if (nuZUvar < 1)
    Rf_error("The scaling model requires an intercept column");
  matrix<Type> uHvar_no1 = uHvar.block(0, 1, uHvar.rows(), uHvar.cols() - 1);

  vector<Type> beta = parm.segment(0, nXvar);
  int len_delta = nuZUvar - 1;
  vector<Type> delta = parm.segment(nXvar, len_delta);
  Type tau = parm(nXvar + len_delta);
  Type cu = parm(nXvar + len_delta + 1);
  vector<Type> phi = parm.segment(nXvar + len_delta + 2, nvZVvar);

  vector<Type> usca = uHvar_no1 * delta;
  vector<Type> Wvsca = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // mu/sigma_u = tau*exp(-cu/2) is a SCALAR under the scaling property: the
  // exp(usca) factors cancel.
  Type log_pnorm_m0 = sfa_kernel::log_pnorm(tau * exp(Type(-0.5) * cu));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_tnormalscaling(usca(i), tau, cu,
                                                       Wvsca(i), epsilon(i),
                                                       Type(S), log_pnorm_m0) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 6: Generalized Exponential ----------
// R convention: R/sfacross-generalized-exponential.R.
// Parameter order: beta, delta, phi.
template <class Type>
Type sfacrossGenexpo(objective_function<Type> *obj,
                     const vector<Type> *class_parm = NULL,
                     vector<Type> *class_density = NULL,
                     const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(S);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_genexpo(Wu(i), Wv(i), epsilon(i), Type(S)) * wHvar(i));
  }

  return logLik;
}

// --- Model 7: Truncated Skewed Laplace ----------
// R convention: R/sfacross-truncated-skewed-laplace.R.
// Parameter order: beta, delta, phi, log_lambda.
// lambda = exp(log_lambda).
template <class Type>
Type sfacrossTsl(objective_function<Type> *obj,
                 const vector<Type> *class_parm = NULL,
                 vector<Type> *class_density = NULL,
                 const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(S);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_lambda = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_tsl(Wu(i), Wv(i), epsilon(i), Type(S), log_lambda) *
            wHvar(i));
  }

  return logLik;
}

// Model 8a: Weibull with fixed Gauss-Laguerre quadrature ----------
// R convention: R/sfacross-weibull.R.
// Parameter order: beta, delta, phi, log_k.
// k = exp(log_k).
template <class Type>
Type sfacrossWeibullGL(objective_function<Type> *obj,
                       const vector<Type> *class_parm = NULL,
                       vector<Type> *class_density = NULL,
                       const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  // plain Gauss-Laguerre, alpha = 0, so sum_q w_q = 1 and the rule does
  // not depend on k.
  // Supplied on the log scale.
  DATA_VECTOR(gL_log_x);
  DATA_VECTOR(gL_logw);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  sfar_validate::rule(gL_log_x, gL_logw);

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_k = parm(nXvar + nuZUvar + nvZVvar);

  if (gL_logw.size() != gL_log_x.size())
    Rf_error("Incompatible Gauss-Laguerre rule dimensions.");

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // node-only, built once rather than once per observation
  vector<Type> log_g;
  sfa_kernel::weibull_gl_prepare(gL_log_x, log_k, log_g);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_quad_logimage(Wu(i), Wv(i), epsilon(i),
                                                      S, gL_logw, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 8b: Weibull, exp-sinh double exponential ----------
template <class Type>
Type sfacrossWeibullDE(objective_function<Type> *obj,
                       const vector<Type> *class_parm = NULL,
                       vector<Type> *class_density = NULL,
                       const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  sfar_validate::rule(de_log_x, de_log_base_weight);

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_k = parm(nXvar + nuZUvar + nvZVvar);

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size()) {
    Rf_error("Incompatible DE rule dimensions.");
  }

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // node-only quantities, built once rather than once per observation
  vector<Type> log_g, node_kernel;
  sfa_kernel::weibull_de_prepare(de_x, de_log_x, de_log_base_weight, log_k,
                                 log_g, node_kernel);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_quad_logimage(Wu(i), Wv(i), epsilon(i),
                                                      S, node_kernel, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 8c: Weibull, simulated likelihood ----------
template <class Type>
Type sfacrossWeibullSL(objective_function<Type> *obj,
                       const vector<Type> *class_parm = NULL,
                       vector<Type> *class_density = NULL,
                       const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_k = parm(nXvar + nuZUvar + nvZVvar);

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  const int n = Yvar.size();
  sfar_qmc::DrawStream draws(n, sim);
  const Type log_Nsim = Type(std::log(static_cast<double>(Nsim)));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_weibull_sl(Wu(i), Wv(i), epsilon(i), S,
                                                   log_k, draws, i, Nsim,
                                                   log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 9a: lognormal-normal, Gauss-Hermite ----------
// R convention: R/sfacross-lognormal.R.
// Parameter order: beta, omega, delta, phi.
template <class Type>
Type sfacrossLognormalGH(objective_function<Type> *obj,
                         const vector<Type> *class_parm = NULL,
                         vector<Type> *class_density = NULL,
                         const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(muHvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  // weights integrating exp(-x^2): sum(w) = sqrt(pi)
  DATA_VECTOR(gH_x);
  DATA_VECTOR(gH_logw);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(),
                            nXvar + nuZUvar + nvZVvar + nmuZUvar, Type(S));
  sfar_validate::location(muHvar, Yvar.size(), nmuZUvar);
  sfar_validate::rule(gH_x, gH_logw);

  if (gH_logw.size() != gH_x.size())
    Rf_error("Incompatible Gauss-Hermite rule dimensions.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> omega = parm.segment(nXvar, nmuZUvar);
  vector<Type> delta = parm.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  vector<Type> mu = muHvar * omega;
  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_lognormal_gh(mu(i), Wu(i), Wv(i),
                                                     epsilon(i), S, gH_x,
                                                     gH_logw) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 9b: lognormal-normal, exp-sinh double exponential ----------
template <class Type>
Type sfacrossLognormalDE(objective_function<Type> *obj,
                         const vector<Type> *class_parm = NULL,
                         vector<Type> *class_density = NULL,
                         const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(muHvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  // the Nakagami/Weibull contract, not a de_logt layout.
  // de_x is declared for contract compatibility;
  // this family integrates in u, so only the log node and the base weight are
  // used.
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(),
                            nXvar + nuZUvar + nvZVvar + nmuZUvar, Type(S));
  sfar_validate::location(muHvar, Yvar.size(), nmuZUvar);
  sfar_validate::rule(de_log_x, de_log_base_weight);

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size())
    Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> omega = parm.segment(nXvar, nmuZUvar);
  vector<Type> delta = parm.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  vector<Type> mu = muHvar * omega;
  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // node-only, built once per objective evaluation
  vector<Type> log_u;
  sfa_kernel::lognormal_de_prepare(de_log_x, log_u);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_lognormal_de(mu(i), Wu(i), Wv(i),
                                                     epsilon(i), S, log_u,
                                                     de_log_base_weight) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 9c: lognormal-normal, simulated likelihood ----------
template <class Type>
Type sfacrossLognormalSL(objective_function<Type> *obj,
                         const vector<Type> *class_parm = NULL,
                         vector<Type> *class_density = NULL,
                         const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(muHvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(),
                            nXvar + nuZUvar + nvZVvar + nmuZUvar, Type(S));
  sfar_validate::location(muHvar, Yvar.size(), nmuZUvar);

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> omega = parm.segment(nXvar, nmuZUvar);
  vector<Type> delta = parm.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  vector<Type> mu = muHvar * omega;
  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  const int n = Yvar.size();
  sfar_qmc::DrawStream draws(n, sim);
  const Type log_Nsim = Type(std::log(static_cast<double>(Nsim)));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_lognormal_sl(mu(i), Wu(i), Wv(i),
                                                     epsilon(i), S, draws, i,
                                                     Nsim, log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 10a: gamma-normal, parabolic cylinder function ----------
// R convention: R/sfacross-gamma.R.
// Parameter order: beta, delta, phi, log_P.
// P = exp(log_P).
template <class Type>
Type sfacrossGammaPCF(objective_function<Type> *obj,
                      const vector<Type> *class_parm = NULL,
                      vector<Type> *class_density = NULL,
                      const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_P = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_gamma_pcf(Wu(i), Wv(i), epsilon(i), S, log_P) *
            wHvar(i));
  }

  return logLik;
}

// --- Model 10b: gamma-normal, dynamic generalized Gauss-Laguerre ----------
template <class Type>
Type sfacrossGammaGL(objective_function<Type> *obj,
                     const vector<Type> *class_parm = NULL,
                     vector<Type> *class_density = NULL,
                     const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(nGL);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type P = exp(parm(nXvar + nuZUvar + nvZVvar));

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // one atomic call for the whole sample
  CppAD::vector<Type> gl = sfa_kernel::genlaguerre_rule(P, nGL);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_gamma_gl(Wu(i), Wv(i), epsilon(i), S, gl, nGL) *
            wHvar(i));
  }

  return logLik;
}

// --- Model 10c: gamma-normal, exp-sinh double exponential ----------
template <class Type>
Type sfacrossGammaDE(objective_function<Type> *obj,
                     const vector<Type> *class_parm = NULL,
                     vector<Type> *class_density = NULL,
                     const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  sfar_validate::rule(de_log_x, de_log_base_weight);

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type P = exp(parm(nXvar + nuZUvar + nvZVvar));

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // node-only quantities, built once rather than per observation
  vector<Type> t_node, node_kernel;
  sfa_kernel::de_prepare(de_x, de_log_x, de_log_base_weight, P, t_node,
                         node_kernel);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_gamma_de(Wu(i), Wv(i), epsilon(i), S, P,
                                                 t_node, node_kernel) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 10d: gamma-normal, simulated likelihood ----------
template <class Type>
Type sfacrossGammaSL(objective_function<Type> *obj,
                     const vector<Type> *class_parm = NULL,
                     vector<Type> *class_density = NULL,
                     const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type P = exp(parm(nXvar + nuZUvar + nvZVvar));

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  const int n = Yvar.size();
  sfar_qmc::DrawStream draws(n, sim);
  const Type log_Nsim = Type(std::log(static_cast<double>(Nsim)));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_gamma_sl(Wu(i), Wv(i), epsilon(i), S, P,
                                                 draws, i, Nsim, log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 11a: Nakagami-normal, parabolic cylinder function ----------
// R convention: R/sfacross-nakagami.R.
// Parameter order: beta, delta, phi, log_mu.
// m = exp(log_mu).
template <class Type>
Type sfacrossNakagamiPCF(objective_function<Type> *obj,
                         const vector<Type> *class_parm = NULL,
                         vector<Type> *class_density = NULL,
                         const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_mu = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // depends on mu alone
  Type pcf_const = sfa_kernel::nakagami_pcf_const(log_mu);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_nakagami_pcf(Wu(i), Wv(i), epsilon(i),
                                                     S, log_mu, pcf_const) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 11b: Nakagami-normal, dynamic generalized Gauss-Laguerre ----------
template <class Type>
Type sfacrossNakagamiGL(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(nGL);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_mu = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // one atomic call for the whole sample, anchored at shape mu
  CppAD::vector<Type> gl = sfa_kernel::genlaguerre_rule(exp(log_mu), nGL);

  // sqrt(x_q / mu): node-only, built once
  vector<Type> root;
  sfa_kernel::nakagami_gl_prepare(gl, nGL, log_mu, root);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_nakagami_gl(Wu(i), Wv(i), epsilon(i), S, gl, root, nGL) *
            wHvar(i));
  }

  return logLik;
}

// --- Model 11c: Nakagami-normal, exp-sinh double exponential ----------
template <class Type>
Type sfacrossNakagamiDE(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  sfar_validate::rule(de_log_x, de_log_base_weight);

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_mu = parm(nXvar + nuZUvar + nvZVvar);
  Type mu = exp(log_mu);

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size()) {
    Rf_error("Incompatible DE rule dimensions.");
  }

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // node-only quantities, built once rather than per observation
  vector<Type> root, node_kernel;
  sfa_kernel::nakagami_de_prepare(de_x, de_log_x, de_log_base_weight, log_mu,
                                  root, node_kernel);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_nakagami_de(Wu(i), Wv(i), epsilon(i), S,
                                                    mu, root, node_kernel) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 11d: Nakagami-normal, simulated likelihood ----------
template <class Type>
Type sfacrossNakagamiSL(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_mu = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  const int n = Yvar.size();
  sfar_qmc::DrawStream draws(n, sim);
  const Type log_Nsim = Type(std::log(static_cast<double>(Nsim)));

  // depends on mu alone
  Type sl_const = sfa_kernel::nakagami_sl_const(log_mu);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_nakagami_sl(Wu(i), Wv(i), epsilon(i), S,
                                                    log_mu, sl_const, draws, i,
                                                    Nsim, log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 12: Uniform ----------
// R convention: R/sfacross-uniform.R.
// Parameter order: beta, delta, phi.
template <class Type>
Type sfacrossUniform(objective_function<Type> *obj,
                     const vector<Type> *class_parm = NULL,
                     vector<Type> *class_density = NULL,
                     const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_INTEGER(S);
  DATA_VECTOR(wHvar);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_uniform(Wu(i), Wv(i), epsilon(i), Type(S)) * wHvar(i));
  }

  return logLik;
}

// --- Model 13: Weighted exponential ----------
// R convention: R/sfacross-weighted-exponential.R.
// Parameter order: beta, delta, phi, log_alpha.
// alpha = exp(log_alpha).
template <class Type>
Type sfacrossWeightedexponential(objective_function<Type> *obj,
                                 const vector<Type> *class_parm = NULL,
                                 vector<Type> *class_density = NULL,
                                 const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(S);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_alpha = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_wexponential(Wu(i), Wv(i), epsilon(i),
                                                     Type(S), log_alpha) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 14: Lindley ----------
// R convention: R/sfacross-lindley.R.
// Parameter order: beta, delta, phi.
template <class Type>
Type sfacrossLindley(objective_function<Type> *obj,
                     const vector<Type> *class_parm = NULL,
                     vector<Type> *class_density = NULL,
                     const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(S);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar,
                            Type(S));

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_lindley(Wu(i), Wv(i), epsilon(i), Type(S)) * wHvar(i));
  }

  return logLik;
}

// --- Model 15: Folded normal ----------
// R convention: R/sfacross-foldednormal.R.
// Parameter order: beta, omega, delta, phi.
template <class Type>
Type sfacrossFoldednormal(objective_function<Type> *obj,
                          const vector<Type> *class_parm = NULL,
                          vector<Type> *class_density = NULL,
                          const vector<Type> *epsilon_override = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nmuZUvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_MATRIX(muHvar);
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(S);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(),
                            nXvar + nuZUvar + nvZVvar + nmuZUvar, Type(S));
  sfar_validate::location(muHvar, Yvar.size(), nmuZUvar);

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> omega = parm.segment(nXvar, nmuZUvar);
  vector<Type> delta = parm.segment(nXvar + nmuZUvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nmuZUvar + nuZUvar, nvZVvar);

  vector<Type> mu = muHvar * omega;
  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < Yvar.size(); i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_foldednormal(mu(i), Wu(i), Wv(i), epsilon(i), Type(S)) *
            wHvar(i));
  }

  return logLik;
}

// --- Model 16a: generalized gamma-normal, dynamic generalized Gauss-Laguerre
// R convention: R/sfacross-gengamma.R.
// Parameter order: beta, delta, phi, log_d, log_p.
// d = exp(log_d), p = exp(log_p).
template <class Type>
Type sfacrossGenGammaGL(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(nGL);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 2,
                            Type(S));

  if (parm.size() != nXvar + nuZUvar + nvZVvar + 2)
    Rf_error("'parm' has the wrong length for the generalized gamma model.");
  if (nGL < 2)
    Rf_error("'nGL' must be at least 2.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_d = parm(nXvar + nuZUvar + nvZVvar);
  Type log_p = parm(nXvar + nuZUvar + nvZVvar + 1);
  Type a = exp(log_d - log_p); // on the log scale, never d/p

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // ONE atomic call serves the whole sample;
  // the rule does not vary with i
  const CppAD::vector<Type> gl = sfa_kernel::genlaguerre_rule(a, nGL);
  vector<Type> log_g, node_kernel;
  sfa_kernel::gengamma_gl_prepare(gl, nGL, log_p, log_g, node_kernel);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_quad_logimage(Wu(i), Wv(i), epsilon(i),
                                                      S, node_kernel, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// Model 16b: generalized gamma with exp-sinh quadrature ----------
template <class Type>
Type sfacrossGenGammaDE(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 2,
                            Type(S));
  sfar_validate::rule(de_log_x, de_log_base_weight);

  if (parm.size() != nXvar + nuZUvar + nvZVvar + 2)
    Rf_error("'parm' has the wrong length for the generalized gamma model.");
  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size())
    Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_d = parm(nXvar + nuZUvar + nvZVvar);
  Type log_p = parm(nXvar + nuZUvar + nvZVvar + 1);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  vector<Type> log_g, node_kernel;
  sfa_kernel::gengamma_de_prepare(de_x, de_log_x, de_log_base_weight,
                                  log_d - log_p, log_p, log_g, node_kernel);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_quad_logimage(Wu(i), Wv(i), epsilon(i),
                                                      S, node_kernel, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 16c: generalized gamma-normal, simulated likelihood ----------
// See the note on ll_gengamma_sl: this model's AD score for log(d) is
// identically zero and its score for log(p) is the wrong one.
// It is for the objective value only.
// The R-side streaming SL carries the finite-difference pathwise score.
// This also replaces the DATA_INTEGER(simTypeCode) switch of the version being
// deleted with DATA_STRING(simType) and parse_draw_type, matching every other
// SL model in the package.
// The hand-written switch mapped 0..6
// to {random, antithetic, MLHS, Halton, GHalton, Sobol, SobolShift}, which
// omits "uniform" -- a type parse_draw_type accepts -- so every code above
// "random" was off by one against the R-side enumeration in
// .gengamma_msl_uniforms(), which lists types as
// c("random","antithetic","mlhs","halton","ghalton","sobol","sobol_shift")
// and would therefore disagree with any caller that included "uniform".
template <class Type>
Type sfacrossGenGammaSL(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 2,
                            Type(S));

  if (parm.size() != nXvar + nuZUvar + nvZVvar + 2)
    Rf_error("'parm' has the wrong length for the generalized gamma model.");
  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_d = parm(nXvar + nuZUvar + nvZVvar);
  Type log_p = parm(nXvar + nuZUvar + nvZVvar + 1);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  const int n = Yvar.size();
  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  sfar_qmc::DrawStream draws(n, sim);
  const Type log_Nsim = Type(std::log(static_cast<double>(Nsim)));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_gengamma_sl(Wu(i), Wv(i), epsilon(i), S,
                                                    log_d, log_p, draws, i,
                                                    Nsim, log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 17a: Birnbaum-Saunders-normal, Gauss-Hermite ----------
// R convention: R/sfacross-birnsaun.R.
// Parameter order: beta, delta, phi, log_alpha.
// alpha = exp(log_alpha).
template <class Type>
Type sfacrossBirnSaunGH(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  // gh_z: standard-normal nodes.
  // gh_logw: log of the NORMAL PROBABILITY of each node, so the weights sum to
  // 1 and no pi constant is carried here.
  DATA_VECTOR(gh_z);
  DATA_VECTOR(gh_logw);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  sfar_validate::rule(gh_z, gh_logw);

  if (gh_logw.size() != gh_z.size())
    Rf_error("Incompatible Gauss-Hermite rule dimensions.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_alpha = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // node-only, built once per objective evaluation
  vector<Type> log_g;
  sfa_kernel::bs_gh_prepare(gh_z, log_alpha, log_g);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(
        logLik, class_density, i,
        sfa_kernel::ll_bs_quad(Wu(i), Wv(i), epsilon(i), S, gh_logw, log_g) *
            wHvar(i));
  }

  return logLik;
}

// --- Model 17b: Birnbaum-Saunders-normal, exp-sinh in w = u/sigma_u ----------
template <class Type>
Type sfacrossBirnSaunDE(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  // the Nakagami/Weibull/lognormal contract.
  // de_x is declared for contract compatibility;
  // this kernel works on the log node and the base weight.
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  sfar_validate::rule(de_log_x, de_log_base_weight);

  if (de_log_x.size() != de_x.size() ||
      de_log_base_weight.size() != de_x.size())
    Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_alpha = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  vector<Type> log_g, node_kernel;
  sfa_kernel::bs_de_prepare(de_log_x, de_log_base_weight, log_alpha, log_g,
                            node_kernel);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_bs_quad(Wu(i), Wv(i), epsilon(i), S,
                                                node_kernel, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 17c: Birnbaum-Saunders-normal, simulated likelihood ----------
template <class Type>
Type sfacrossBirnSaunSL(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_alpha = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  const int n = Yvar.size();
  sfar_qmc::DrawStream draws(n, sim);
  const Type log_Nsim = Type(std::log(static_cast<double>(Nsim)));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_bs_sl(Wu(i), Wv(i), epsilon(i), S,
                                              log_alpha, draws, i, Nsim,
                                              log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

// Model 18a: inverse Gaussian with Gauss-Laguerre quadrature ----------
// gl_t are the nodes and gl_logw the log PROBABILITIES under Gamma(1/2,1), so
// they sum to one and no Gamma(1/2) constant is carried here.
// R convention: R/sfacross-invgauss.R.
// Parameter order: beta, delta, phi, log_kappa.
// kappa = exp(log_kappa).
template <class Type>
Type sfacrossInvGaussGL(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_VECTOR(gl_t);
  DATA_VECTOR(gl_logw);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  sfar_validate::rule(gl_t, gl_logw);

  if (gl_logw.size() != gl_t.size())
    Rf_error("Incompatible generalized Laguerre rule dimensions.");

  // gl_logw must be the NORMALISED Gamma(1/2, 1) log probabilities, as
  // .invgauss_rule_from and .make_shape_backend both ship them.
  // An
  // unnormalized alpha = -1/2 rule sums to Gamma(1/2) = sqrt(pi) instead,
  // which offsets every observation by log(sqrt(pi)) = 0.5723649 and still
  // converges -- 70.4 log units over 123 observations.
  // The R side refuses such a rule;
  // so does this.
  // Checked once at tape construction, on doubles, so it costs nothing per
  // evaluation.
  {
    double mass = 0.0;
    for (int q = 0; q < gl_logw.size(); ++q)
      mass += std::exp(asDouble(gl_logw(q)));
    if (!(std::fabs(mass - 1.0) < 1e-8))
      Rf_error("The generalized Laguerre weights integrate the Gamma(1/2, 1) "
               "density to %.10f rather than 1.",
               mass);
  }

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_kappa = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  vector<Type> eta, h, log_pim, log_pip;
  sfa_kernel::ig_prepare(gl_t, log_kappa, eta, h, log_pim, log_pip);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_ig_quad(Wu(i), Wv(i), epsilon(i), S,
                                                gl_logw, eta, log_pim,
                                                log_pip) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 18b: IG-normal, exp-sinh double exponential in t ----------
// The gamma's de_logt/de_logw contract.
// The Gamma(1/2,1) density is folded into the node kernel here rather than
// shipped from R, so the rule stays the canonical exp-sinh one.
template <class Type>
Type sfacrossInvGaussDE(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_VECTOR(de_x);
  DATA_VECTOR(de_log_x);
  DATA_VECTOR(de_log_base_weight);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));
  sfar_validate::rule(de_log_x, de_log_base_weight);

  // if (de_logw.size() != de_logt.size())
  //   Rf_error("Incompatible DE rule dimensions.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_kappa = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // node-only: t, the Gamma(1/2,1) log density, and the full node kernel
  const int Q = de_x.size();
  vector<Type> t_node(Q), node_kernel(Q);
  // log Gamma(1/2) = log sqrt(pi)
  const Type log_gamma_half = Type(0.5723649429247000870717136756765293);
  for (int q = 0; q < Q; ++q) {
    t_node(q) = de_x(q);
    node_kernel(q) = de_log_base_weight(q) + Type(0.5) * de_log_x(q) - de_x(q) -
                     log_gamma_half;
  }
  vector<Type> eta, h, log_pim, log_pip;
  sfa_kernel::ig_prepare(t_node, log_kappa, eta, h, log_pim, log_pip);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_ig_quad(Wu(i), Wv(i), epsilon(i), S,
                                                node_kernel, eta, log_pim,
                                                log_pip) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 18c: IG-normal, simulated likelihood ----------
template <class Type>
Type sfacrossInvGaussSL(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 1,
                            Type(S));

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_kappa = parm(nXvar + nuZUvar + nvZVvar);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  const int n = Yvar.size();
  sfar_qmc::DrawStream draws(n, sim);
  const Type log_Nsim = Type(std::log(static_cast<double>(Nsim)));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_ig_sl(Wu(i), Wv(i), epsilon(i), S,
                                              log_kappa, draws, i, Nsim,
                                              log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 19a: beta-exponential-normal, dynamic Gauss-Jacobi ----------
// R convention: R/sfacross-beta-exponential.R.
// Parameter order: beta, delta, phi, log_a, log_b.
// a = exp(log_a), b = exp(log_b).
template <class Type>
Type sfacrossBetaExpoGJ(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(nGJ);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 2,
                            Type(S));

  if (nGJ < 2)
    Rf_error("'nGJ' must be at least 2.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type a = exp(parm(nXvar + nuZUvar + nvZVvar));
  Type b = exp(parm(nXvar + nuZUvar + nvZVvar + 1));

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // ONE atomic call serves the whole sample;
  // the rule does not vary with i
  const CppAD::vector<Type> gj = sfa_betaexpo_gj_rule(a, b, nGJ);
  vector<Type> log_g, node_kernel;
  sfa_kernel::betaexpo_gj_prepare(gj, nGJ, log_g, node_kernel);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_quad_logimage(Wu(i), Wv(i), epsilon(i),
                                                      S, node_kernel, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 19b: beta-exponential-normal, tanh-sinh on (0,1) ----------
template <class Type>
Type sfacrossBetaExpoDE(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  // the (0,1) tanh-sinh contract, shared with the GB2
  DATA_VECTOR(de01_logt);
  DATA_VECTOR(de01_log1mt);
  DATA_VECTOR(de01_logw);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 2,
                            Type(S));
  sfar_validate::rule(de01_logt, de01_logw);

  if (de01_log1mt.size() != de01_logt.size() ||
      de01_logw.size() != de01_logt.size())
    Rf_error("Incompatible tanh-sinh rule dimensions.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_a = parm(nXvar + nuZUvar + nvZVvar);
  Type log_b = parm(nXvar + nuZUvar + nvZVvar + 1);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  vector<Type> log_g, node_kernel;
  sfa_kernel::betaexpo_de_prepare(de01_logt, de01_log1mt, de01_logw, log_a,
                                  log_b, log_g, node_kernel);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_quad_logimage(Wu(i), Wv(i), epsilon(i),
                                                      S, node_kernel, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 19c: beta-exponential-normal, simulated likelihood ----------
// See the note on ll_betaexpo_sl: this model's AD shape score is zero, so it is
// for the objective value only.
// The R-side SL likelihood carries the correct pathwise score.
template <class Type>
Type sfacrossBetaExpoSL(objective_function<Type> *obj,
                        const vector<Type> *class_parm = NULL,
                        vector<Type> *class_density = NULL,
                        const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 2,
                            Type(S));

  if (Nsim < 1)
    Rf_error("'Nsim' must be a positive integer.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_a = parm(nXvar + nuZUvar + nvZVvar);
  Type log_b = parm(nXvar + nuZUvar + nvZVvar + 1);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;

  const int n = Yvar.size();
  sfar_qmc::DrawStream draws(n, sim);
  const Type log_Nsim = Type(std::log(static_cast<double>(Nsim)));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_betaexpo_sl(Wu(i), Wv(i), epsilon(i), S,
                                                    log_a, log_b, draws, i,
                                                    Nsim, log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 20a: GB2-normal, dynamic Gauss-Jacobi ----------
// R convention: R/sfacross-gb2.R.
// Parameter order: beta, delta, phi, log_a, log_p, log_q.
// a = exp(log_a), p = exp(log_p), q = exp(log_q).
template <class Type>
Type sfacrossGB2GJ(objective_function<Type> *obj,
                   const vector<Type> *class_parm = NULL,
                   vector<Type> *class_density = NULL,
                   const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(nGJ);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 3,
                            Type(S));

  if (parm.size() != nXvar + nuZUvar + nvZVvar + 3)
    Rf_error("'parm' has the wrong length for the GB2-normal model.");
  if (nGJ < 2)
    Rf_error("'nGJ' must be at least 2.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type a = exp(parm(nXvar + nuZUvar + nvZVvar));
  Type p = exp(parm(nXvar + nuZUvar + nvZVvar + 1));
  Type q = exp(parm(nXvar + nuZUvar + nvZVvar + 2));

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  // ONE atomic call serves the whole sample;
  // the rule does not vary with i.
  // The atomic sets alpha = q-1, beta = p-1 internally -- see the header.
  const CppAD::vector<Type> gj = sfa_gb2_gj_rule(p, q, nGJ);
  vector<Type> log_g, node_kernel;
  sfa_kernel::gb2_gj_prepare(gj, nGJ, a, log_g, node_kernel);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_quad_logimage(Wu(i), Wv(i), epsilon(i),
                                                      S, node_kernel, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 20b: GB2-normal, tanh-sinh on (0,1) ----------
template <class Type>
Type sfacrossGB2DE(objective_function<Type> *obj,
                   const vector<Type> *class_parm = NULL,
                   vector<Type> *class_density = NULL,
                   const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);

  DATA_VECTOR(de01_logt);
  DATA_VECTOR(de01_log1mt);
  DATA_VECTOR(de01_logw);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 3,
                            Type(S));
  sfar_validate::rule(de01_logt, de01_logw);

  if (parm.size() != nXvar + nuZUvar + nvZVvar + 3)
    Rf_error("'parm' has the wrong length for the GB2-normal model.");
  if (de01_logt.size() < 2)
    Rf_error("The tanh-sinh rule must have at least two nodes.");
  if (de01_log1mt.size() != de01_logt.size() ||
      de01_logw.size() != de01_logt.size())
    Rf_error("Incompatible tanh-sinh rule dimensions.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_a = parm(nXvar + nuZUvar + nvZVvar);
  Type log_p = parm(nXvar + nuZUvar + nvZVvar + 1);
  Type log_q = parm(nXvar + nuZUvar + nvZVvar + 2);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  vector<Type> log_g, node_kernel;
  sfa_kernel::gb2_de_prepare(de01_logt, de01_log1mt, de01_logw, log_a, log_p,
                             log_q, log_g, node_kernel);

  const int n = Yvar.size();
  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_quad_logimage(Wu(i), Wv(i), epsilon(i),
                                                      S, node_kernel, log_g) *
                             wHvar(i));
  }

  return logLik;
}

// --- Model 20c: GB2-normal, simulated likelihood ----------
// As in the beta-exponential, this model's AD SHAPE SCORES ARE IDENTICALLY
// ZERO: Rf_qbeta is evaluated on doubles, so the draws are constants to the
// tape and d/d log_p, d/d log_q vanish.
// d/d log_a is nonzero (inv_a is a Type) but it is the WRONG derivative -- it
// holds the draws fixed while the true pathwise derivative moves them.
// Use this model for the objective value only;
// the R-side SL likelihood carries the correct score.
template <class Type>
Type sfacrossGB2SL(objective_function<Type> *obj,
                   const vector<Type> *class_parm = NULL,
                   vector<Type> *class_density = NULL,
                   const vector<Type> *epsilon_override = NULL) {
  DATA_MATRIX(uHvar);
  DATA_MATRIX(vHvar);
  DATA_MATRIX(Xvar);
  DATA_VECTOR(Yvar);
  DATA_SCALAR(S);
  DATA_VECTOR(wHvar);
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nuZUvar);
  DATA_INTEGER(nvZVvar);
  DATA_INTEGER(Nsim);
  DATA_STRING(simType);
  DATA_INTEGER(seed);
  DATA_INTEGER(prime);
  DATA_INTEGER(burn);
  DATA_INTEGER(leap);

  vector<Type> parm = sfa_class_parameter(obj, class_parm);
  sfar_validate::likelihood(nXvar, nuZUvar, nvZVvar, Xvar, uHvar, vHvar, Yvar,
                            wHvar, parm.size(), nXvar + nuZUvar + nvZVvar + 3,
                            Type(S));

  if (parm.size() != nXvar + nuZUvar + nvZVvar + 3)
    Rf_error("'parm' has the wrong length for the GB2-normal model.");
  if (Nsim < 1)
    Rf_error("'Nsim' must be at least 1.");

  vector<Type> beta = parm.segment(0, nXvar);
  vector<Type> delta = parm.segment(nXvar, nuZUvar);
  vector<Type> phi = parm.segment(nXvar + nuZUvar, nvZVvar);
  Type log_a = parm(nXvar + nuZUvar + nvZVvar);
  Type log_p = parm(nXvar + nuZUvar + nvZVvar + 1);
  Type log_q = parm(nXvar + nuZUvar + nvZVvar + 2);

  vector<Type> Wu = uHvar * delta;
  vector<Type> Wv = vHvar * phi;
  vector<Type> epsilon =
      epsilon_override ? *epsilon_override : vector<Type>(Yvar - Xvar * beta);

  const int n = Yvar.size();
  sfar_qmc::SimulationConfig sim;
  sim.n_draws = Nsim;
  sim.type = sfar_qmc::parse_draw_type(simType);
  sim.seed = static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed));
  sim.prime = prime;
  sim.burn = burn;
  sim.leap = leap;
  sfar_qmc::DrawStream draws(n, sim);
  Type log_Nsim = log(Type(Nsim));

  Type logLik = Type(0.0);
  if (class_density) {
    class_density->resize(Yvar.size());
    class_density->setZero();
  }
  for (int i = 0; i < n; i++) {
    if (asDouble(wHvar(i)) == 0.0)
      continue;
    sfa_class_accumulate(logLik, class_density, i,
                         sfa_kernel::ll_gb2_sl(Wu(i), Wv(i), epsilon(i), S,
                                               log_a, log_p, log_q, draws, i,
                                               Nsim, log_Nsim) *
                             wHvar(i));
  }

  return logLik;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this

#endif
