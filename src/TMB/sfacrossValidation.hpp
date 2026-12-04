////////////////////////////////////////////////////////////////////////////////
//
// Fixed-data checks for TMB frontier objectives
//
////////////////////////////////////////////////////////////////////////////////

// Validation contract ----------
// Check coefficient-block sizes, observation/design dimensions, nonnegative
// likelihood weights and S in {-1, 1} when constructing the objective.
// Partial-effect checks distinguish fitted coefficients from row-wise AD
// inputs.
// The scaling model includes a base-scale intercept but removes that column
// from
// its scaling-slope matrix.
// Parameter-dependent numerical checks remain in the distribution kernels.

#ifndef SFAR_SFACROSS_VALIDATION_HPP
#define SFAR_SFACROSS_VALIDATION_HPP
// Fixed-data and dimension checks run when a TMB objective is constructed.
// Parameter-dependent numerical branches belong in the kernels, not here.
namespace sfar_validate {
inline void blocks(int nx, int nu, int nv, int nm = 0) {
  if (nx < 0 || nu < 0 || nv < 0 || nm < 0)
    Rf_error("Coefficient block sizes must be nonnegative.");
}
template <class Type> void sign(const Type &S) {
  double v = asDouble(S);
  if (!std::isfinite(v) || (v != 1 && v != -1))
    Rf_error("S must equal +1 or -1.");
}
template <class Type>
void likelihood(int nx, int nu, int nv, const matrix<Type> &X,
                const matrix<Type> &U, const matrix<Type> &V,
                const vector<Type> &Y, const vector<Type> &W, int count,
                int expected, const Type &S) {
  blocks(nx, nu, nv);
  sign(S);
  int n = Y.size();
  if (n < 1 || X.rows() != n || U.rows() != n || V.rows() != n ||
      X.cols() != nx || U.cols() != nu || V.cols() != nv || W.size() != n)
    Rf_error("Likelihood data and design-matrix dimensions do not match the "
             "coefficient blocks.");
  if (count != expected)
    Rf_error("Parameter vector length does not match the model's coefficient "
             "and shape blocks.");
  for (int i = 0; i < n; ++i)
    if (!std::isfinite(asDouble(W(i))) || asDouble(W(i)) < 0)
      Rf_error("Likelihood weights must be finite and nonnegative.");
}
template <class Type> void location(const matrix<Type> &M, int n, int nm) {
  if (nm < 0 || M.rows() != n || M.cols() != nm)
    Rf_error("Location design dimensions do not match nmuZUvar and Yvar.");
}
template <class Type>
void partial(int nx, int nu, int nv, int nm, int target, const matrix<Type> &P,
             int n, int count, int expected, int nEps, int nU, int nV,
             const Type &S, bool scaling = false) {
  blocks(nx, nu, nv, nm);
  sign(S);
  int cols = target == 5
                 ? 4
                 : (target == 1 ? nx
                                : (target == 2 ? (scaling ? nu - 1 : nu)
                                               : (target == 3 ? nv : nm)));
  if (n < 1 || P.rows() != n || P.cols() != cols || count != expected ||
      nEps != n || nU != n || nV != n)
    Rf_error("Partial-effect design, fitted parameters, and fixed-state "
             "dimensions are inconsistent.");
  if (scaling && nu < 1)
    Rf_error("The scaling model requires an intercept column in uHvar.");
}
template <class Type> void rule(const vector<Type> &x, const vector<Type> &lw) {
  if (x.size() < 1 || x.size() != lw.size())
    Rf_error(
        "Quadrature nodes and weights must have the same positive length.");
  bool mass = false;
  for (int j = 0; j < x.size(); ++j) {
    double z = asDouble(x(j)), v = asDouble(lw(j));
    if (!std::isfinite(z) || std::isnan(v) || v == INFINITY)
      Rf_error("Invalid quadrature nodes or log weights.");
    if (std::isfinite(v))
      mass = true;
  }
  if (!mass)
    Rf_error("A quadrature rule must have some positive weight.");
}
} // namespace sfar_validate
#endif
