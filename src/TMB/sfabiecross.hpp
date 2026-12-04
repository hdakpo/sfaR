#ifndef SFAR_BOUNDED_INEFFICIENCY_HPP
#define SFAR_BOUNDED_INEFFICIENCY_HPP

#include <list>
#include <vector>

// Local states: epsilon, mu, log(sigma_u^2), log(sigma_v^2), log(B), three log
// shapes. Transform u=B*t^(1/a), where a is the prior's algebraic order at
// zero. The u^(a-1) density factor and Jacobian cancel analytically. The
// remaining common factor also cancels between the likelihood numerator and
// denominator.
namespace sfar_bie {
template <class T> T softplus(T x) {
  using std::exp;
  using std::log;
  double v = atomic::tiny_ad::asDouble(x);
  return v > 0 ? x + log(T(1) + exp(-x)) : log(T(1) + exp(x));
}
template <class T> T ex(T x) {
  using std::exp;
  return exp(x);
}
template <class T> T logrel(T x) {
  using std::exp;
  using std::log;
  // log((1-exp(-z))/z), with x=log(z). The series retains differentiability.
  double v = atomic::tiny_ad::asDouble(x);
  if (v < -3.) {
    T z = exp(x), z2 = z * z;
    return -z / T(2) + z2 / T(24) - z2 * z2 / T(2880) +
           z2 * z2 * z2 / T(181440);
  }
  if (v > 6.)
    return -x; // exp(-exp(6)) is below double precision.
  T z = exp(x);
  return log(T(1) - exp(-z)) - x;
}
template <class T> T order(const T *x, int family) {
  using std::exp;
  if (family == 4 || family == 8 || family == 11)
    return T(2); // Rayleigh, WE, GE2
  if (family == 6 || family == 12 || family == 17)
    return exp(x[5]); // Gamma, Weibull, BE
  if (family == 13)
    return T(2) * exp(x[5]); // Nakagami
  if (family == 16)
    return exp(x[5]); // generalized Gamma d
  if (family == 18)
    return exp(x[5] + x[6]); // GB2 a*p
  return T(1);
}
template <class T> T remainder(const T *x, T lu, int f) {
  using std::exp;
  using std::log;
  using std::sqrt;
  T ls = x[2] / T(2), r = ex(lu - ls), u = ex(lu), a = exp(x[5]);
  if (f == 0)
    return -r * r / T(2); // half-normal
  if (f == 1)
    return x[1] * u * exp(-x[2]) - r * r / T(2); // TN, constants cancel
  if (f == 2)
    return softplus(T(2) * x[1] * u * exp(-x[2])) - x[1] * u * exp(-x[2]) -
           r * r / T(2); // folded normal cosh
  if (f == 3)
    return -r; // exponential
  if (f == 4)
    return -r * r / T(2); // Rayleigh
  if (f == 5)
    return T(0); // uniform
  if (f == 6)
    return -r; // Gamma
  if (f == 7)
    return -lu - T(.5) * (lu - x[1]) * (lu - x[1]) * exp(-x[2]); // lognormal
  if (f == 8)
    return -r + logrel(x[5] + lu - ls); // weighted exponential, order two
  if (f == 9)
    return -r + log(T(1) + u); // Lindley, sigma_u is inverse rate
  if (f == 10)
    return -r + log(T(2) - exp(-a * r)); // truncated skewed Laplace
  if (f == 11)
    return -r + logrel(lu - ls); // GE2 = WE(alpha=1)
  if (f == 12)
    return -ex(a * (lu - ls)); // Weibull
  if (f == 13)
    return -a * r * r; // Nakagami
  if (f == 14) {
    T d = ex((lu - ls) / T(2)) - ex((ls - lu) / T(2));
    return -T(1.5) * lu - T(.5) * a * d * d;
  } // IG(mu=su,lambda=kappa*su)
  if (f == 15) {
    T d = ex((lu - ls) / T(2)) - ex((ls - lu) / T(2));
    return -T(1.5) * (lu - ls) + softplus(lu - ls) - d * d / (T(2) * a * a);
  } // Birnbaum-Saunders
  if (f == 16)
    return -ex(exp(x[6]) * (lu - ls)); // generalized Gamma
  if (f == 17)
    return -exp(x[6]) * r + (a - T(1)) * logrel(lu - ls); // beta-exponential
  if (f == 18)
    return -(exp(x[6]) + exp(x[7])) * softplus(a * (lu - ls)); // GB2
  Rf_error("Unknown bounded inefficiency family.");
  return T(0);
}
template <class T>
T local(const T *x, const double *lt, const double *lw, int Q, int f, double S,
        int kind) {
  using std::exp;
  using std::log;
  using std::sqrt;
  T a = order(x, f), iv = exp(-x[3] / T(2));
  bool prior = kind == 2 || kind == 4 || kind == 7 || kind == 9 || kind == 10;
  std::vector<T> u(Q), lp(Q), post(Q);
  double mp = -INFINITY, mn = -INFINITY;
  for (int q = 0; q < Q; ++q) {
    T lu = x[4] + T(lt[q]) / a;
    u[q] = exp(lu);
    lp[q] = T(lw[q]) + remainder(x, lu, f);
    T z = (x[0] + T(S) * u[q]) * iv;
    post[q] = lp[q] - z * z / T(2);
    mp = std::max(mp, atomic::tiny_ad::asDouble(lp[q]));
    mn = std::max(mn, atomic::tiny_ad::asDouble(post[q]));
  }
  if (!std::isfinite(mp) || !std::isfinite(mn))
    return T(NAN);
  T zp = T(0), zn = T(0), sum = T(0), mean = T(0);
  for (int q = 0; q < Q; ++q) {
    if (std::exp(atomic::tiny_ad::asDouble(lp[q]) - mp) > 0)
      zp += exp(lp[q] - T(mp));
    if (std::exp(atomic::tiny_ad::asDouble(post[q]) - mn) > 0)
      zn += exp(post[q] - T(mn));
  }
  if (kind == 0)
    return T(mn - mp) + log(zn) - log(zp) - x[3] / T(2) -
           T(.91893853320467274178);
  if (kind == 6)
    return T(mn) + log(zn) + a * x[4] - log(a);
  if (kind == 7)
    return T(mp) + log(zp) + a * x[4] - log(a);
  T den = prior ? zp : zn;
  double shift = prior ? mp : mn;
  for (int q = 0; q < Q; ++q) {
    T l = prior ? lp[q] : post[q];
    if (std::exp(atomic::tiny_ad::asDouble(l) - shift) == 0.)
      continue;
    T w = exp(l - T(shift)) / den;
    if (kind == 3 || kind == 4)
      sum += w * exp(-u[q]);
    else if (kind == 5)
      sum += w * exp(u[q]);
    else
      mean += w * u[q];
  }
  if (kind == 3 || kind == 4 || kind == 5)
    return sum;
  if (kind == 1 || kind == 2)
    return mean;
  T variance = T(0), third = T(0);
  for (int q = 0; q < Q; ++q) {
    T l = prior ? lp[q] : post[q];
    if (std::exp(atomic::tiny_ad::asDouble(l) - shift) == 0.)
      continue;
    T w = exp(l - T(shift)) / den, d = u[q] - mean;
    variance += w * d * d;
    third += w * d * d * d;
  }
  if (kind == 10)
    return third / (variance * sqrt(variance));
  return variance;
}
inline int stride(int k) { return 1 << (3 * k); }
template <int K>
void row(const double *x, const double *lt, const double *lw, int Q, int f,
         double S, int kind, double *out) {
  typedef atomic::tiny_ad::variable<K, 8> Float;
  Float v[8];
  for (int j = 0; j < 8; ++j) {
    v[j] = x[j];
    v[j].setid(j);
  }
  Float result = local(v, lt, lw, Q, f, S, kind);
  atomic::tiny_vec_ref<double> target(out, stride(K));
  target = result.getDeriv();
}
template <class Double>
void evaluate(const CppAD::vector<Double> &tx, CppAD::vector<Double> &ty) {
  int N = CppAD::Integer(tx[0]), Q = CppAD::Integer(tx[1]),
      f = CppAD::Integer(tx[2]), kind = CppAD::Integer(tx[4]),
      k = CppAD::Integer(tx[5]);
  double S = asDouble(tx[3]);
  if (N < 1 || Q < 1 || f < 0 || f > 18 || kind < 0 || kind > 10 || k < 0 ||
      k > 2 || tx.size() != size_t(6 + 9 * N + 2 * Q) ||
      ty.size() != size_t(N * stride(k)))
    Rf_error("Invalid bounded atomic dimensions.");
  struct Entry {
    std::vector<double> key, value;
  };
  struct Store {
    std::list<Entry> entries;
    size_t bytes = 0;
  };
  static thread_local Store cache;
  for (auto it = cache.entries.begin(); it != cache.entries.end(); ++it) {
    if (it->key.size() != tx.size())
      continue;
    bool same = true;
    for (size_t j = 0; j < tx.size(); ++j)
      if (it->key[j] != asDouble(tx[j])) {
        same = false;
        break;
      }
    if (same) {
      for (size_t j = 0; j < ty.size(); ++j)
        ty[j] = it->value[j];
      cache.entries.splice(cache.entries.begin(), cache.entries, it);
      return;
    }
  }
  std::vector<double> lt(Q), lw(Q);
  int offset = 6 + 9 * N;
  for (int q = 0; q < Q; ++q) {
    lt[q] = asDouble(tx[offset + q]);
    lw[q] = asDouble(tx[offset + Q + q]);
  }
  for (int i = 0; i < N; ++i) {
    double x[8], out[64];
    for (int j = 0; j < 8; ++j)
      x[j] = asDouble(tx[6 + 8 * i + j]);
    if (asDouble(tx[6 + 8 * N + i]) == 0) {
      for (int j = 0; j < stride(k); ++j)
        out[j] = 0;
    } else if (k == 0)
      out[0] = local(x, lt.data(), lw.data(), Q, f, S, kind);
    else if (k == 1)
      row<1>(x, lt.data(), lw.data(), Q, f, S, kind, out);
    else
      row<2>(x, lt.data(), lw.data(), Q, f, S, kind, out);
    for (int j = 0; j < stride(k); ++j)
      ty[i * stride(k) + j] = out[j];
  }
  size_t bytes = (tx.size() + ty.size()) * sizeof(double),
         budget = size_t(64) * 1024 * 1024;
  if (bytes <= budget) {
    while (!cache.entries.empty() &&
           (cache.bytes + bytes > budget || cache.entries.size() >= 32)) {
      const Entry &e = cache.entries.back();
      cache.bytes -= (e.key.size() + e.value.size()) * sizeof(double);
      cache.entries.pop_back();
    }
    cache.entries.emplace_front();
    Entry &e = cache.entries.front();
    e.key.resize(tx.size());
    e.value.resize(ty.size());
    for (size_t j = 0; j < tx.size(); ++j)
      e.key[j] = asDouble(tx[j]);
    for (size_t j = 0; j < ty.size(); ++j)
      e.value[j] = asDouble(ty[j]);
    cache.bytes += bytes;
  }
}
} // namespace sfar_bie
TMB_ATOMIC_VECTOR_FUNCTION(
    sfar_bie_atomic,
    CppAD::Integer(tx[0]) * sfar_bie::stride(CppAD::Integer(tx[5])),
    sfar_bie::evaluate(tx, ty), int N = CppAD::Integer(tx[0]);
    int k = CppAD::Integer(tx[5]); if (k >= 2)
        Rf_error("Bounded local derivatives above order two are unavailable.");
    CppAD::vector<Type> next(tx); next[5] = Type(k + 1);
    CppAD::vector<Type> high = sfar_bie_atomic(next);
    for (size_t j = 0; j < px.size(); ++j) px[j] = Type(0);
    int d = sfar_bie::stride(k);
    for (int i = 0; i < N; ++i) for (int l = 0; l < 8; ++l) for (int j = 0;
                                                                 j < d; ++j)
        px[6 + 8 * i + l] += py[i * d + j] * high[i * 8 * d + 8 * j + l];)
namespace sfar_bie {
template <class T>
vector<T> batch(const matrix<T> &states, const vector<T> &lt,
                const vector<T> &lw, const vector<T> &active, int family, T S,
                int kind, int k = 0) {
  int N = states.rows(), Q = lt.size();
  if (states.cols() != 8 || active.size() != N || lw.size() != Q || k < 0 ||
      k > 2)
    Rf_error("Invalid bounded local states.");
  CppAD::vector<T> args(6 + 9 * N + 2 * Q);
  args[0] = T(N);
  args[1] = T(Q);
  args[2] = T(family);
  args[3] = S;
  args[4] = T(kind);
  args[5] = T(k);
  for (int i = 0; i < N; ++i) {
    for (int j = 0; j < 8; ++j)
      args[6 + 8 * i + j] = states(i, j);
    args[6 + 8 * N + i] = active(i);
  }
  for (int q = 0; q < Q; ++q) {
    args[6 + 9 * N + q] = lt(q);
    args[6 + 9 * N + Q + q] = lw(q);
  }
  CppAD::vector<T> out = sfar_bie_atomic(args);
  vector<T> value(out.size());
  for (size_t j = 0; j < out.size(); ++j)
    value(j) = out[j];
  return value;
}
} // namespace sfar_bie
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj
// The non-recorded entry returns local values/tensors without a large report
// Jacobian.
template <class Type> Type sfaBIELocal(objective_function<Type> *obj) {
  DATA_VECTOR(log_t);
  DATA_VECTOR(log_w);
  DATA_VECTOR(active);
  DATA_INTEGER(family);
  DATA_SCALAR(S);
  DATA_INTEGER(kind);
  DATA_INTEGER(derivativeOrder);
  PARAMETER_MATRIX(parm);
  vector<Type> local = sfar_bie::batch(parm, log_t, log_w, active, family, S,
                                       kind, derivativeOrder);
  REPORT(local);
  return local.sum();
}
// Full model derivatives retain all paths through transformations and the
// moving bound.
template <class Type> Type sfaBIECross(objective_function<Type> *obj) {
  DATA_MATRIX(X);
  DATA_MATRIX(U);
  DATA_MATRIX(V);
  DATA_MATRIX(A);
  DATA_MATRIX(B);
  DATA_VECTOR(y);
  DATA_VECTOR(weights);
  DATA_VECTOR(log_bound);
  DATA_IVECTOR(beta);
  DATA_IVECTOR(delta);
  DATA_IVECTOR(phi);
  DATA_IVECTOR(location);
  DATA_IVECTOR(shape);
  DATA_IVECTOR(bound_index);
  DATA_INTEGER(scaling);
  DATA_INTEGER(family);
  DATA_SCALAR(S);
  DATA_VECTOR(log_t);
  DATA_VECTOR(log_w);
  PARAMETER_VECTOR(parm);
  int N = y.size();
  matrix<Type> state(N, 8);
  state.setZero();
  vector<Type> bv(beta.size()), pv(phi.size());
  for (int j = 0; j < beta.size(); ++j)
    bv(j) = parm(beta(j));
  for (int j = 0; j < phi.size(); ++j)
    pv(j) = parm(phi(j));
  state.col(0) = y - X * bv;
  state.col(3) = V * pv;
  state.col(4) = log_bound;
  if (bound_index.size()) {
    vector<Type> v(bound_index.size());
    for (int j = 0; j < v.size(); ++j)
      v(j) = parm(bound_index(j));
    state.col(4) = B * v;
  }
  if (family != 5) {
    if (scaling) {
      vector<Type> v(delta.size());
      for (int j = 0; j < v.size(); ++j)
        v(j) = parm(delta(j));
      vector<Type> h = U * v;
      for (int i = 0; i < N; ++i) {
        state(i, 1) = parm(location(0)) * exp(h(i));
        state(i, 2) = parm(location(1)) + Type(2) * h(i);
      }
    } else {
      vector<Type> v(delta.size());
      for (int j = 0; j < v.size(); ++j)
        v(j) = parm(delta(j));
      state.col(2) = U * v;
      if (location.size()) {
        vector<Type> m(location.size());
        for (int j = 0; j < m.size(); ++j)
          m(j) = parm(location(j));
        state.col(1) = A * m;
      }
    }
    for (int j = 0; j < shape.size(); ++j)
      for (int i = 0; i < N; ++i)
        state(i, 5 + j) = parm(shape(j));
  }
  vector<Type> value =
      sfar_bie::batch(state, log_t, log_w, weights, family, S, 0);
  Type total = Type(0);
  for (int i = 0; i < N; ++i)
    if (asDouble(weights(i)) > 0)
      total += weights(i) * value(i);
  REPORT(state);
  REPORT(value);
  return total;
}
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this
#endif
