#ifndef SFAR_LCM_MIXED_HPP
#define SFAR_LCM_MIXED_HPP
#include "sfacrossLikelihoods.hpp"
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

// The containing data list owns all component lists during tape creation.
template <class Type> struct sfa_lcm_data {
  SEXP value;
  sfa_lcm_data(SEXP x) : value(x) {}
  int size() const { return Rf_length(value); }
  SEXP operator[](int k) const { return VECTOR_ELT(value, k); }
};

template <class Type> struct sfa_lcm_data_scope {
  objective_function<Type> *obj;
  SEXP previous;
  sfa_lcm_data_scope(objective_function<Type> *x, SEXP data)
      : obj(x), previous(x->data) {
    PROTECT(previous);
    obj->data = data;
  }
  ~sfa_lcm_data_scope() {
    obj->data = previous;
    UNPROTECT(1);
  }
};

template <class Type>
Type sfacrossNormal(objective_function<Type> *obj,
                    const vector<Type> *external = NULL,
                    vector<Type> *density = NULL) {
  DATA_INTEGER(nXvar);
  DATA_INTEGER(nvZVvar);
  DATA_MATRIX(Xvar);
  DATA_MATRIX(vHvar);
  DATA_VECTOR(Yvar);
  DATA_VECTOR(wHvar);
  vector<Type> p = sfa_class_parameter(obj, external);
  if (nXvar < 1 || nvZVvar < 1 || p.size() != nXvar + nvZVvar ||
      Xvar.cols() != nXvar || vHvar.cols() != nvZVvar ||
      Xvar.rows() != Yvar.size() || vHvar.rows() != Yvar.size() ||
      wHvar.size() != Yvar.size())
    Rf_error("Invalid zero-inefficiency component dimensions.");
  for (int i = 0; i < Yvar.size(); ++i)
    if (!std::isfinite(asDouble(wHvar(i))) || asDouble(wHvar(i)) < 0)
      Rf_error("Normal-component weights must be finite and nonnegative.");
  vector<Type> beta = p.head(nXvar), phi = p.tail(nvZVvar);
  vector<Type> e = Yvar - Xvar * beta, Wv = vHvar * phi;
  if (density) {
    density->resize(Yvar.size());
    density->setZero();
  }
  Type total = Type(0);
  for (int i = 0; i < Yvar.size(); ++i)
    if (asDouble(wHvar(i)) > 0) {
      Type a = e(i) * exp(-Wv(i) / Type(2));
      Type ll =
          wHvar(i) * (-Wv(i) / Type(2) + dnorm(a, Type(0), Type(1), true));
      total += ll;
      if (density)
        (*density)(i) = ll;
    }
  return total;
}

template <class Type>
vector<Type> sfa_lcm_density(objective_function<Type> *obj, SEXP data,
                             const vector<Type> &p,
                             const vector<Type> *epsilon_override = NULL) {
  sfa_lcm_data_scope<Type> scope(obj, data);
  std::string model = CHAR(STRING_ELT(getListElement(data, "model"), 0));
  vector<Type> density;
  if (model == "sfacrossNormal")
    sfacrossNormal(obj, &p, &density);
  else if (model == "sfacrossHnormal")
    sfacrossHnormal(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossExponential")
    sfacrossExponential(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossRayleigh")
    sfacrossRayleigh(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossTnormal")
    sfacrossTnormal(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossTnormalscaling")
    sfacrossTnormalscaling(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGenexpo")
    sfacrossGenexpo(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossTsl")
    sfacrossTsl(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossWeibullGL")
    sfacrossWeibullGL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossWeibullDE")
    sfacrossWeibullDE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossWeibullSL")
    sfacrossWeibullSL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossLognormalGH")
    sfacrossLognormalGH(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossLognormalDE")
    sfacrossLognormalDE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossLognormalSL")
    sfacrossLognormalSL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGammaPCF")
    sfacrossGammaPCF(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGammaGL")
    sfacrossGammaGL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGammaDE")
    sfacrossGammaDE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGammaSL")
    sfacrossGammaSL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossNakagamiPCF")
    sfacrossNakagamiPCF(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossNakagamiGL")
    sfacrossNakagamiGL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossNakagamiDE")
    sfacrossNakagamiDE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossNakagamiSL")
    sfacrossNakagamiSL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossUniform")
    sfacrossUniform(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossWeightedexponential")
    sfacrossWeightedexponential(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossLindley")
    sfacrossLindley(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossFoldednormal")
    sfacrossFoldednormal(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGenGammaGL")
    sfacrossGenGammaGL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGenGammaDE")
    sfacrossGenGammaDE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGenGammaSL")
    sfacrossGenGammaSL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossBirnSaunGH")
    sfacrossBirnSaunGH(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossBirnSaunDE")
    sfacrossBirnSaunDE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossBirnSaunSL")
    sfacrossBirnSaunSL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossInvGaussGL")
    sfacrossInvGaussGL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossInvGaussDE")
    sfacrossInvGaussDE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossInvGaussSL")
    sfacrossInvGaussSL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossBetaExpoGJ")
    sfacrossBetaExpoGJ(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossBetaExpoDE")
    sfacrossBetaExpoDE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossBetaExpoSL")
    sfacrossBetaExpoSL(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGB2GJ")
    sfacrossGB2GJ(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGB2DE")
    sfacrossGB2DE(obj, &p, &density, epsilon_override);
  else if (model == "sfacrossGB2SL")
    sfacrossGB2SL(obj, &p, &density, epsilon_override);
  else
    Rf_error("Unsupported component likelihood in the mixed LCM.");
  return density;
}

template <class Type> Type sfalcmcrossMixed(objective_function<Type> *obj) {
  DATA_STRUCT(classes, sfa_lcm_data);
  DATA_IVECTOR(offsets);
  DATA_MATRIX(Zvar);
  DATA_VECTOR(wHvar);
  PARAMETER_VECTOR(parm);
  int K = classes.size(), N = Zvar.rows(), nz = Zvar.cols();
  if (K < 2 || K > 10 || offsets.size() != K + 1 || wHvar.size() != N ||
      nz < 1 || offsets(0) != 0 || offsets(K) + nz * (K - 1) != parm.size())
    Rf_error("Invalid mixed LCM dimensions or class count.");
  matrix<Type> log_density(N, K), log_prior(N, K), posterior(N, K);
  for (int k = 0; k < K; ++k) {
    if (offsets(k + 1) <= offsets(k))
      Rf_error("Invalid LCM parameter offsets.");
    vector<Type> p = parm.segment(offsets(k), offsets(k + 1) - offsets(k));
    vector<Type> f = sfa_lcm_density(obj, classes[k], p);
    if (f.size() != N)
      Rf_error("LCM component row counts disagree.");
    log_density.col(k) = f;
  }
  matrix<Type> eta(N, K);
  eta.setZero();
  for (int k = 0; k < K - 1; ++k) {
    vector<Type> theta = parm.segment(offsets(K) + k * nz, nz);
    eta.col(k) = Zvar * theta;
  }
  Type total = Type(0);
  for (int i = 0; i < N; ++i) {
    if (asDouble(wHvar(i)) == 0) {
      for (int k = 0; k < K; ++k) {
        log_prior(i, k) = Type(0);
        posterior(i, k) = Type(0);
      }
      continue;
    }
    Type maximum = eta(i, 0);
    for (int k = 1; k < K; ++k)
      maximum = CppAD::CondExpGt(eta(i, k), maximum, eta(i, k), maximum);
    Type mass = Type(0);
    for (int k = 0; k < K; ++k)
      mass += exp(eta(i, k) - maximum);
    for (int k = 0; k < K; ++k)
      log_prior(i, k) = (eta(i, k) - maximum) - log(mass);
    Type density_max = log_density(i, 0);
    for (int k = 1; k < K; ++k)
      density_max = CppAD::CondExpGt(log_density(i, k), density_max,
                                     log_density(i, k), density_max);
    vector<Type> joint(K);
    for (int k = 0; k < K; ++k)
      joint(k) = (log_density(i, k) - density_max) + log_prior(i, k);
    Type joint_max = joint(0);
    for (int k = 1; k < K; ++k)
      joint_max = CppAD::CondExpGt(joint(k), joint_max, joint(k), joint_max);
    Type joint_mass = Type(0);
    for (int k = 0; k < K; ++k)
      joint_mass += exp(joint(k) - joint_max);
    Type marginal = density_max + joint_max + log(joint_mass);
    for (int k = 0; k < K; ++k)
      posterior(i, k) = exp(joint(k) - joint_max) / joint_mass;
    if (asDouble(wHvar(i)) != 0)
      total += wHvar(i) * marginal;
  }
  REPORT(log_density);
  REPORT(log_prior);
  REPORT(posterior);
  return total;
}

template <class Type>
Type sfalcmcrossResponseDerivative(objective_function<Type> *obj) {
  DATA_STRUCT(classes, sfa_lcm_data);
  DATA_VECTOR(parmML);
  vector<Type> density = sfa_lcm_density(obj, classes[0], parmML);
  return density.sum();
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this
#endif
