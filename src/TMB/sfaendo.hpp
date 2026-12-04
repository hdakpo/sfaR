#ifndef SFAR_ENDO_HPP
#define SFAR_ENDO_HPP
#include "sfalcmcrossMixed.hpp"
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

// Full joint/control-function derivatives reuse every ordinary-frontier kernel.
template <class Type> Type sfaendoLikelihood(objective_function<Type> *obj) {
  DATA_STRUCT(frontier_data, sfa_lcm_data);
  DATA_MATRIX(X);
  DATA_MATRIX(W);
  DATA_MATRIX(Q);
  DATA_MATRIX(D);
  DATA_VECTOR(y);
  DATA_VECTOR(weights);
  DATA_INTEGER(nFront);
  DATA_INTEGER(phiStart);
  DATA_INTEGER(noiseIntercept);
  DATA_INTEGER(component); // 0 joint, 1 conditional frontier, 2 reduced forms.
  PARAMETER_VECTOR(parm);
  const int n = y.size(), m = D.cols(), q = Q.cols(), nt = nFront + m,
            total = nt + q * m + m * (m + 1) / 2;
  if (frontier_data.size() != 1 || m < 1 || q < 1 || parm.size() != total ||
      X.rows() != n || W.rows() != n || Q.rows() != n || D.rows() != n ||
      weights.size() != n || phiStart < 0 || phiStart + W.cols() > nFront ||
      noiseIntercept < 0 || noiseIntercept >= W.cols() || component < 0 ||
      component > 2)
    Rf_error("Invalid endogeneity objective dimensions.");
  matrix<Type> Pi(q, m), L(m, m);
  L.setZero();
  int at = nt;
  for (int j = 0; j < m; j++)
    for (int k = 0; k < q; k++)
      Pi(k, j) = parm(at++);
  Type logdet = Type(0);
  for (int j = 0; j < m; j++)
    for (int k = 0; k <= j; k++) {
      L(j, k) = (j == k) ? exp(parm(at)) : parm(at);
      if (j == k)
        logdet += parm(at);
      at++;
    }
  vector<Type> beta = parm.segment(0, X.cols()),
               phi = parm.segment(phiStart, W.cols()),
               eta = parm.segment(nFront, m), p = parm.segment(0, nFront);
  vector<Type> frontier = X * beta, Ww = W * phi;
  matrix<Type> R = D - Q * Pi;
  vector<Type> correction(n), residual(n), llConditional(n), llReduced(n),
      logL_OBS(n);
  llConditional.setZero();
  llReduced.setZero();
  logL_OBS.setZero();
  for (int i = 0; i < n; i++) {
    if (asDouble(weights(i)) == 0.0) {
      correction(i) = Type(0);
      residual(i) = Type(0);
      continue;
    }
    Type c0 = Type(0);
    for (int j = 0; j < m; j++)
      c0 += eta(j) * R(i, j);
    correction(i) = exp((Ww(i) - phi(noiseIntercept)) / Type(2)) * c0;
    residual(i) = y(i) - frontier(i) - correction(i);
    if (component != 1) {
      vector<Type> z(m);
      Type quadratic = Type(0);
      for (int j = 0; j < m; j++) {
        Type value = R(i, j);
        for (int k = 0; k < j; k++)
          value -= L(j, k) * z(k);
        z(j) = value / L(j, j);
        quadratic += z(j) * z(j);
      }
      llReduced(i) = weights(i) * (-Type(m) * sfa_kernel::half_log_2pi<Type>() -
                                   logdet - Type(.5) * quadratic);
    }
  }
  if (component != 2)
    llConditional = sfa_lcm_density(obj, frontier_data[0], p, &residual);
  Type answer = Type(0);
  for (int i = 0; i < n; i++) {
    logL_OBS(i) = llConditional(i) + llReduced(i);
    answer += logL_OBS(i);
  }
  REPORT(llConditional);
  REPORT(llReduced);
  REPORT(correction);
  REPORT(residual);
  REPORT(frontier);
  REPORT(Ww);
  REPORT(R);
  REPORT(L);
  ADREPORT(logL_OBS);
  return answer;
}
#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this
#endif
