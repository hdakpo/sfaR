#ifndef SFAR_SELECTION_CROSS_HPP
#define SFAR_SELECTION_CROSS_HPP
#include "sfacrossKernels.hpp"
// Shared local state: epsilon, location, Wu, Wv, probit index, Fisher rho, log
// shape 1, log shape 2, log shape 3.
// Family codes follow the R registry.
namespace sfar_selection {
template <class T> T ex(T x) {
  T bounded = CppAD::CondExpGt(x, T(250), T(250), x);
  return exp(bounded);
}
template <class T> T lrel(T x) {
  T z = exp(CppAD::CondExpLt(x, T(-3), x, T(-3))), z2 = z * z;
  T series =
      -z / T(2) + z2 / T(24) - z2 * z2 / T(2880) + z2 * z2 * z2 / T(181440);
  T mid = CppAD::CondExpLt(x, T(-3), T(-3), x);
  mid = CppAD::CondExpGt(mid, T(6), T(6), mid);
  T regular = log(T(1) - exp(-exp(mid))) - mid;
  return CppAD::CondExpLt(x, T(-3), series,
                          CppAD::CondExpGt(x, T(6), -x, regular));
}
template <class T> T softplus(T x) { return logspace_add(T(0), x); }
template <class T> T density(const vector<T> &s, T lu, int f) {
  T ls = s(2) / T(2), lr = lu - ls, r = ex(lr), a = exp(s(6));
  const T C = T(.5 * log(2 * M_PI));
  if (f == 0)
    return T(log(2)) - ls - C - r * r / T(2);
  if (f == 1) {
    T z = s(1) * exp(-ls);
    return -ls - C - r * r / T(2) + z * r -
           (z * z / T(2) + sfa_kernel::log_pnorm(z));
  }
  if (f == 2) {
    T z = s(1) * exp(-ls);
    return -ls - C +
           logspace_add(-(r - z) * (r - z) / T(2), -(r + z) * (r + z) / T(2));
  }
  if (f == 3)
    return -ls - r;
  if (f == 4)
    return -ls + lr - r * r / T(2);
  if (f == 5)
    return -ls - T(.5 * log(12));
  if (f == 6)
    return -ls + (a - T(1)) * lr - r - lgamma(a);
  if (f == 7) {
    T z = (lu - s(1)) * exp(-ls);
    return -lu - ls - C - z * z / T(2);
  }
  if (f == 8)
    return softplus(s(6)) - ls - r + lr + lrel(s(6) + lr);
  if (f == 9)
    return -ls - softplus(ls) + softplus(lu) - r;
  if (f == 10)
    return -log(T(2) - T(1) / (T(1) + a)) - ls - r + log(T(2) - exp(-a * r));
  if (f == 11)
    return T(log(2)) - ls - r + lr + lrel(lr);
  if (f == 12)
    return s(6) - ls + (a - T(1)) * lr - ex(a * lr);
  if (f == 13)
    return T(log(2)) + a * s(6) - lgamma(a) - ls + (T(2) * a - T(1)) * lr -
           a * r * r;
  if (f == 14) {
    T d = ex(lr / T(2)) - ex(-lr / T(2));
    return s(6) / T(2) + ls / T(2) - T(1.5) * lu - C - a * d * d / T(2);
  }
  if (f == 15) {
    T d = ex(lr / T(2)) - ex(-lr / T(2));
    return -T(log(2)) - s(6) - ls - T(1.5) * lr + softplus(lr) - C -
           d * d / (T(2) * a * a);
  }
  if (f == 16) {
    T p = exp(s(7));
    return s(7) - ls - lgamma(a / p) + (a - T(1)) * lr - ex(p * lr);
  }
  if (f == 17) {
    T b = exp(s(7));
    return -ls - lgamma(a) - lgamma(b) + lgamma(a + b) - b * r +
           (a - T(1)) * (lr + lrel(lr));
  }
  if (f == 18) {
    T p = exp(s(7)), q = exp(s(8));
    return s(6) - ls - lgamma(p) - lgamma(q) + lgamma(p + q) +
           (a * p - T(1)) * lr - (p + q) * softplus(a * lr);
  }
  Rf_error("Unknown selection inefficiency family.");
  return T(NAN);
}
// Prior quantile of a lower-zero truncated normal, evaluated using its upper
// tail.
template <class T> T truncdraw(T mu, T su, double h) {
  T lp = log(T(1 - h)) + sfa_kernel::log_pnorm(mu / su);
  return mu - su * qnorm(exp(lp));
}
template <class T>
void nodes(const vector<T> &s, int f, int rule, const vector<double> &x,
           const vector<double> &lw, const matrix<double> &draws, int i, int R,
           const CppAD::vector<T> &dynamic, std::vector<T> &u,
           std::vector<T> &w) {
  T su = exp(s(2) / T(2)), a = exp(s(6));
  int Q = x.size();
  if (rule == 4) {
    int mult = (f == 2 || f == 9 || f == 10 || f == 14) ? 2 : 1;
    u.resize(R * mult);
    w.resize(R * mult);
    for (int j = 0; j < R; ++j) {
      double h = draws(i, 2 * j), h2 = draws(i, 2 * j + 1);
      T e1 = -log(T(h)), e2 = -log(T(h2));
      T z = T(atomic::Rmath::Rf_qnorm5(h, 0, 1, 1, 0));
      T v = su * e1;
      if (f == 0)
        v = su * CppAD::CondExpGe(z, T(0), z, -z);
      else if (f == 1)
        v = truncdraw(s(1), su, h);
      else if (f == 2) {
        u[j] = truncdraw(s(1), su, h);
        u[j + R] = truncdraw(-s(1), su, h);
        w[j] = sfa_kernel::log_pnorm(s(1) / su) - T(log(R));
        w[j + R] = sfa_kernel::log_pnorm(-s(1) / su) - T(log(R));
        continue;
      } else if (f == 4)
        v = su * sqrt(T(2) * e1);
      else if (f == 5)
        v = T(sqrt(12)) * su * T(h);
      else if (f == 6)
        v = su * qgamma(T(h), a, T(1));
      else if (f == 7)
        v = exp(s(1) + su * z);
      else if (f == 8)
        v = su * (e1 + e2 / (T(1) + a));
      else if (f == 9) {
        u[j] = su * e1;
        u[j + R] = su * (e1 + e2);
        w[j] = -softplus(log(su)) - T(log(R));
        w[j + R] = log(su) - softplus(log(su)) - T(log(R));
        continue;
      } else if (f == 10) {
        T C = T(1) / (T(2) - T(1) / (T(1) + a));
        u[j] = su * e1;
        u[j + R] = su * (e1 + e2 / (T(1) + a));
        w[j] = log(C) - T(log(R));
        w[j + R] = log(C * a / (T(1) + a)) - T(log(R));
        continue;
      } else if (f == 11)
        v = su * (e1 + e2 / T(2));
      else if (f == 12)
        v = su * pow(e1, T(1) / a);
      else if (f == 13)
        v = su * sqrt(qgamma(T(h), a, T(1)) / a);
      else if (f == 14) {
        T t = z * z / a;
        T r = T(2) / (T(2) + t + sqrt(t * (T(4) + t)));
        T prob = T(1) / (T(1) + r);
        u[j] = su * r;
        u[j + R] = su / r;
        w[j] = log(prob) - T(log(R));
        w[j + R] = log(T(1) - prob) - T(log(R));
        continue;
      } else if (f == 15)
        v = su * exp(T(2) * sfa_kernel::sfa_asinh(a * z / T(2)));
      else if (f == 16)
        v = su * pow(qgamma(T(h), a / exp(s(7)), T(1)), exp(-s(7)));
      else if (f == 17) {
        T lt = sfar_beta_tmb::logit_quantile(T(h), s(7), s(6));
        v = su * softplus(-lt);
      } else if (f == 18) {
        T lt = sfar_beta_tmb::logit_quantile(T(h), s(7), s(8));
        v = su * exp(lt / a);
      }
      u[j] = v;
      w[j] = -T(log(R));
    }
    return;
  }
  u.resize(Q);
  w.resize(Q);
  for (int j = 0; j < Q; ++j) {
    T lu, lp;
    if (rule == 0) { // DE: physical log-u nodes, except finite-support uniform.
      if (f == 5) {
        lu = log(T(sqrt(12)) * su) + T(x(j));
        lp = T(lw(j));
      } else {
        lu = T(x(j));
        lp = T(lw(j)) + density(s, lu, f);
      }
    } else if (rule ==
               1) { // GL: Gamma probability weights after family transform.
      T node = dynamic.size() ? dynamic[j] : T(x(j));
      T base = dynamic.size() ? dynamic[Q + j] : T(lw(j));
      if (f == 6) {
        lu = log(su) + log(node);
        lp = base;
      } else if (f == 13) {
        lu = log(su) + (log(node) - s(6)) / T(2);
        lp = base;
      } else if (f == 16) {
        lu = log(su) + log(node) / exp(s(7));
        lp = base;
      } else if (f == 12) {
        lu = log(su) + log(node) / a;
        lp = base;
      } else if (f == 4) {
        lu = log(su) + (T(log(2)) + log(node)) / T(2);
        lp = base;
      } else if (f == 0 || f == 1 || f == 2) {
        lu = log(su) + (T(log(2)) + log(node)) / T(2);
        lp = base + density(s, lu, f) + log(su) - T(.5 * log(2)) + node +
             T(.5 * log(M_PI));
      } else {
        lu = log(su) + log(node);
        lp = base + density(s, lu, f) + log(su) + node;
      }
    } else if (rule ==
               2) { // GH: normal log-location/spread or BS transformation.
      T z = T(x(j));
      if (f == 7)
        lu = s(1) + su * z;
      else
        lu = log(su) + T(2) * sfa_kernel::sfa_asinh(a * z / T(2));
      lp = T(lw(j));
    } else { // GJ: dynamic Beta weights, or uniform on (0,1).
      T t = dynamic.size() ? (dynamic[j] + T(1)) / T(2) : T(x(j));
      lp = dynamic.size() ? dynamic[Q + j] : T(lw(j));
      if (f == 17)
        lu = log(su) + log(-log(t));
      else if (f == 18)
        lu = log(su) + (log(t) - log(T(1) - t)) / a;
      else
        lu = log(T(sqrt(12)) * su) + log(t);
    }
    u[j] = ex(lu);
    w[j] = lp;
  }
}
template <class T>
T row(const vector<T> &s, int f, int rule, const vector<double> &x,
      const vector<double> &lw, const matrix<double> &draws, int i, int R,
      const CppAD::vector<T> &dynamic, double S, vector<T> &moments) {
  std::vector<T> u, lp;
  nodes(s, f, rule, x, lw, draws, i, R, dynamic, u, lp);
  int Q = u.size();
  std::vector<T> post(Q);
  T rho = tanh(s(5)), sd = T(1) / cosh(s(5));
  T sv = exp(s(3) / T(2));
  for (int j = 0; j < Q; ++j) {
    T z = (s(0) + T(S) * u[j]) / sv;
    post[j] = lp[j] - log(sv) - T(.5 * log(2 * M_PI)) - z * z / T(2) +
              sfa_kernel::log_pnorm((s(4) + rho * z) / sd);
  }
  // Parameter-dependent shifts stay on the tape.
  // A frozen double maximum can overflow when a later parameter vector makes a
  // formerly tiny likelihood much larger;
  // REPORT and derivative tapes must agree there.
  T maximum = post[0], mp = lp[0];
  for (int j = 1; j < Q; ++j) {
    maximum = CppAD::CondExpGt(post[j], maximum, post[j], maximum);
    mp = CppAD::CondExpGt(lp[j], mp, lp[j], mp);
  }
  if (!std::isfinite(asDouble(maximum)) || !std::isfinite(asDouble(mp)))
    return T(NAN);
  T sum = 0, mass = 0, mean = 0, minus = 0, plus = 0;
  for (int j = 0; j < Q; ++j) {
    T p = exp(post[j] - maximum);
    sum += p;
    mean += p * u[j];
    minus += p * exp(-u[j]);
    mass += exp(lp[j] - mp);
  }
  // Exponential moments on the log scale avoid 0 * Inf in remote nodes.
  T mx = post[0] + u[0];
  for (int j = 1; j < Q; ++j) {
    T v = post[j] + u[j];
    mx = CppAD::CondExpGt(v, mx, v, mx);
  }
  for (int j = 0; j < Q; ++j)
    plus += exp(post[j] + u[j] - mx);
  moments(0) = mean / sum;
  moments(1) = minus / sum;
  moments(2) = mx + log(plus) - maximum - log(sum);
  moments(3) = mp + log(mass);
  return maximum + log(sum);
}
} // namespace sfar_selection
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj
template <class Type> Type sfaSelectionCross(objective_function<Type> *obj) {
  DATA_INTEGER(family);
  DATA_INTEGER(rule);
  DATA_INTEGER(nsim);
  DATA_INTEGER(nfront);
  DATA_IVECTOR(beta_index);
  DATA_IVECTOR(mu_index);
  DATA_IVECTOR(u_index);
  DATA_IVECTOR(v_index);
  DATA_IVECTOR(shape_index);
  DATA_MATRIX(X);
  DATA_MATRIX(M);
  DATA_MATRIX(U);
  DATA_MATRIX(V);
  DATA_MATRIX(Z);
  DATA_VECTOR(y);
  DATA_VECTOR(weights);
  DATA_VECTOR(node);
  DATA_VECTOR(logweight);
  DATA_MATRIX(draws);
  DATA_SCALAR(S);
  PARAMETER_VECTOR(parm);
  int N = y.size(), Q = node.size();
  vector<double> x(Q), lw(Q);
  for (int j = 0; j < Q; ++j) {
    x(j) = asDouble(node(j));
    lw(j) = asDouble(logweight(j));
  }
  matrix<double> dr(draws.rows(), draws.cols());
  for (int i = 0; i < draws.rows(); ++i)
    for (int j = 0; j < draws.cols(); ++j)
      dr(i, j) = asDouble(draws(i, j));
  CppAD::vector<Type> dynamic;
  Type a = shape_index.size() ? exp(parm(shape_index(0))) : Type(1);
  if (rule == 1 && (family == 6 || family == 13 || family == 16))
    dynamic = sfa_kernel::genlaguerre_rule(
        family == 16 ? a / exp(parm(shape_index(1))) : a, Q);
  if (rule == 3 && (family == 17 || family == 18)) {
    Type b = exp(parm(shape_index(1)));
    dynamic = family == 17 ? sfa_jacobi_rule(b, a, Q)
                           : sfa_jacobi_rule(b, exp(parm(shape_index(2))), Q);
  }
  vector<Type> loglik(N), mean_u(N), expu(N), log_exp_plus(N), log_mass(N);
  Type total = 0;
  for (int i = 0; i < N; ++i) {
    if (asDouble(weights(i)) == 0) {
      loglik(i) = mean_u(i) = expu(i) = log_exp_plus(i) = log_mass(i) = Type(0);
      continue;
    }
    vector<Type> state(9);
    state.setZero();
    state(0) = y(i);
    for (int j = 0; j < beta_index.size(); ++j)
      state(0) -= X(i, j) * parm(beta_index(j));
    for (int j = 0; j < mu_index.size(); ++j)
      state(1) += M(i, j) * parm(mu_index(j));
    for (int j = 0; j < u_index.size(); ++j)
      state(2) += U(i, j) * parm(u_index(j));
    for (int j = 0; j < v_index.size(); ++j)
      state(3) += V(i, j) * parm(v_index(j));
    for (int j = 0; j < Z.cols(); ++j)
      state(4) += Z(i, j) * parm(nfront + j);
    state(5) = parm(nfront - 1);
    for (int j = 0; j < shape_index.size(); ++j)
      state(6 + j) = parm(shape_index(j));
    vector<Type> moments(4);
    Type ll = sfar_selection::row(state, family, rule, x, lw, dr, i, nsim,
                                  dynamic, asDouble(S), moments);
    loglik(i) = weights(i) * ll;
    total += loglik(i);
    mean_u(i) = moments(0);
    expu(i) = moments(1);
    log_exp_plus(i) = moments(2);
    log_mass(i) = moments(3);
  }
  REPORT(loglik);
  REPORT(mean_u);
  REPORT(expu);
  REPORT(log_exp_plus);
  REPORT(log_mass);
  ADREPORT(loglik);
  return total;
}
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this
#endif
