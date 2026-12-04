#ifndef SFAR_STRUCTURED_MIXTURE_HPP
#define SFAR_STRUCTURED_MIXTURE_HPP
#include "sfalcmcrossMixed.hpp"
#include <limits>
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

// Log probabilities with guarded inactive arms.
// The cloglog lower tail uses
// log(1-exp(-exp(x))) = x + O(exp(x));
// below -35 the correction is below 1 ulp.
template <class Type>
vector<Type> sfa_binary_logprior(Type x, const std::string &link) {
  vector<Type> lp(2);
  if (link == "logit") {
    lp(0) = -logspace_add(Type(0), -x);
    lp(1) = -logspace_add(Type(0), x);
  } else if (link == "probit") {
    lp(0) = sfa_kernel::log_pnorm(x);
    lp(1) = sfa_kernel::log_pnorm(-x);
  } else if (link == "cauchit") {
    Type ax = CppAD::CondExpGe(x, Type(0), x, -x);
    Type small = CppAD::CondExpLt(ax, Type(1), ax, Type(1));
    Type large = CppAD::CondExpGt(ax, Type(1), ax, Type(1));
    Type tail =
        CppAD::CondExpGt(ax, Type(1), atan(Type(1) / large) / Type(M_PI),
                         Type(.5) - atan(small) / Type(M_PI));
    Type lt = log(tail), lc = logspace_sub(Type(0), lt);
    lp(0) = CppAD::CondExpGe(x, Type(0), lc, lt);
    lp(1) = CppAD::CondExpGe(x, Type(0), lt, lc);
  } else if (link == "cloglog") {
    const Type limit = Type(std::log(std::numeric_limits<double>::max()));
    Type lower = CppAD::CondExpLt(x, Type(-35), Type(-35), x);
    Type bounded = CppAD::CondExpGt(lower, limit, limit, lower);
    Type e = exp(bounded);
    Type direct = logspace_sub(Type(0), -e);
    lp(0) = CppAD::CondExpLt(x, Type(-35), x, direct);
    Type upper = CppAD::CondExpGt(x, limit, limit, x);
    lp(1) = CppAD::CondExpGt(x, limit, Type(-INFINITY), -exp(upper));
  } else
    Rf_error("Unknown binary membership link.");
  return lp;
}

template <class Type> Type sfaMixtureCross(objective_function<Type> *obj) {
  DATA_STRUCT(classes, sfa_lcm_data);
  DATA_STRUCT(parameter_map, sfa_lcm_data);
  DATA_IMATRIX(membership);
  DATA_MATRIX(Zvar);
  DATA_VECTOR(wHvar);
  DATA_STRING(linkF);
  DATA_STRUCT(Qvar, sfa_lcm_data);
  DATA_STRUCT(behavior, sfa_lcm_data);
  PARAMETER_VECTOR(parm);
  int K = classes.size(), N = Zvar.rows(), nz = Zvar.cols();
  const bool nested = linkF == "nested";
  int G = nested ? K / 2 : K;
  if (K < 2 || K > (nested ? 20 : 10) || (nested && K % 2) ||
      parameter_map.size() != K || membership.rows() != nz ||
      membership.cols() != G - 1 || wHvar.size() != N || nz < 1 ||
      (nested && (Qvar.size() != G || behavior.size() != G)) ||
      (!nested && K > 2 && linkF != "logit"))
    Rf_error("Invalid structured mixture dimensions or membership link.");
  for (int i = 0; i < N; ++i)
    if (!std::isfinite(asDouble(wHvar(i))) || asDouble(wHvar(i)) < 0)
      Rf_error("Mixture weights must be finite and nonnegative.");
  matrix<Type> log_density(N, K), log_prior(N, K), posterior(N, K), eta(N, G);
  matrix<Type> branch_logprior(N, K);
  branch_logprior.setZero();
  eta.setZero();
  for (int k = 0; k < K; ++k) {
    SEXP map = parameter_map[k];
    int count = Rf_length(map);
    if (count < 1)
      Rf_error("Invalid component coefficient map.");
    vector<double> indices = asVector<double>(map);
    vector<Type> local(count);
    for (int j = 0; j < count; ++j) {
      double value = indices(j);
      if (!std::isfinite(value) || value < 0 || value >= parm.size() ||
          value != std::floor(value))
        Rf_error("Component coefficient index out of range.");
      int at = static_cast<int>(value);
      local(j) = parm(at);
    }
    vector<Type> f = sfa_lcm_density(obj, classes[k], local);
    if (f.size() != N)
      Rf_error("Mixture component row counts disagree.");
    log_density.col(k) = f;
  }
  for (int k = 0; k < G - 1; ++k) {
    vector<Type> theta(nz);
    for (int j = 0; j < nz; ++j) {
      int at = membership(j, k);
      if (at < 0 || at >= parm.size())
        Rf_error("Membership index out of range.");
      theta(j) = parm(at);
    }
    eta.col(k) = Zvar * theta;
  }
  if (nested) {
    for (int j = 0; j < G; ++j) {
      matrix<Type> Q = asMatrix<Type>(Qvar[j]);
      vector<double> ix = asVector<double>(behavior[j]);
      if (Q.rows() != N || Q.cols() != ix.size() || ix.size() < 1)
        Rf_error("Invalid nested status design or coefficient map.");
      vector<Type> gamma(ix.size());
      for (int h = 0; h < ix.size(); ++h) {
        double at = ix(h);
        if (!std::isfinite(at) || at < 0 || at >= parm.size() ||
            at != std::floor(at))
          Rf_error("Nested status coefficient index out of range.");
        gamma(h) = parm(static_cast<int>(at));
      }
      vector<Type> x = Q * gamma;
      for (int i = 0; i < N; ++i) {
        vector<Type> lp = sfa_binary_logprior(x(i), "logit");
        branch_logprior(i, 2 * j) = lp(0);
        branch_logprior(i, 2 * j + 1) = lp(1);
      }
    }
  }
  Type total = Type(0);
  vector<Type> loglik(N);
  loglik.setZero();
  for (int i = 0; i < N; ++i) {
    if (asDouble(wHvar(i)) == 0) {
      for (int k = 0; k < K; ++k) {
        log_prior(i, k) = Type(0);
        posterior(i, k) = Type(0);
      }
      continue;
    }
    if (nested) {
      Type maximum = eta(i, 0);
      for (int j = 1; j < G; ++j)
        maximum = CppAD::CondExpGt(eta(i, j), maximum, eta(i, j), maximum);
      Type sum = Type(0);
      for (int j = 0; j < G; ++j)
        sum += exp(eta(i, j) - maximum);
      for (int j = 0; j < G; ++j) {
        Type lp = eta(i, j) - maximum - log(sum);
        log_prior(i, 2 * j) = lp + branch_logprior(i, 2 * j);
        log_prior(i, 2 * j + 1) = lp + branch_logprior(i, 2 * j + 1);
      }
    } else if (K == 2) {
      vector<Type> lp = sfa_binary_logprior(eta(i, 0), linkF);
      log_prior(i, 0) = lp(0);
      log_prior(i, 1) = lp(1);
    } else {
      Type maximum = eta(i, 0);
      for (int k = 1; k < K; ++k)
        maximum = CppAD::CondExpGt(eta(i, k), maximum, eta(i, k), maximum);
      Type sum = Type(0);
      for (int k = 0; k < K; ++k)
        sum += exp(eta(i, k) - maximum);
      for (int k = 0; k < K; ++k)
        log_prior(i, k) = eta(i, k) - maximum - log(sum);
    }
    // Shift densities before combining probabilities to preserve small prior
    // differences even if every log density has a large common negative level.
    Type dm = log_density(i, 0);
    for (int k = 1; k < K; ++k)
      dm = CppAD::CondExpGt(log_density(i, k), dm, log_density(i, k), dm);
    vector<Type> joint(K);
    for (int k = 0; k < K; ++k)
      joint(k) = log_density(i, k) - dm + log_prior(i, k);
    Type jm = joint(0);
    for (int k = 1; k < K; ++k)
      jm = CppAD::CondExpGt(joint(k), jm, joint(k), jm);
    Type sum = Type(0);
    for (int k = 0; k < K; ++k)
      sum += exp(joint(k) - jm);
    for (int k = 0; k < K; ++k)
      posterior(i, k) = exp(joint(k) - jm) / sum;
    loglik(i) = wHvar(i) * (dm + jm + log(sum));
    total += loglik(i);
  }
  REPORT(log_density);
  REPORT(log_prior);
  REPORT(posterior);
  REPORT(loglik);
  return total;
}
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this
#endif
