////////////////////////////////////////////////////////////////////////////////
//
// TMB atomic Gaussian quadrature rules
//
////////////////////////////////////////////////////////////////////////////////

// Rule and weight conventions ----------
// The Laguerre atomic is shared by gamma, Nakagami and generalized gamma.
// Its shape a gives exponent alpha = a - 1 in x^alpha*exp(-x).
// The Jacobi atomic is shared by beta-exponential and GB2.
// On [-1, 1] its weight is (1-x)^alpha_J*(1+x)^beta_J.
// Beta-exponential has alpha_J = a-1 and beta_J = b-1.
// GB2 has alpha_J = q-1 and beta_J = p-1.
// Returned log probabilities integrate the normalized Gamma or Beta measure.
// The reverse rules include parameter-dependent nodes and probabilities.
// Likelihood kernels must not insert the canceled prior normalizer a second
// time.
// These are rule providers, not model-specific likelihoods.

#ifndef gquad_tmb_hpp
#define gquad_tmb_hpp

#include "../numerics/gquad_internal.h"

// ===================================================================
// Dynamic quadrature rules as TMB atomics.
// These are general-purpose quadrature-rule providers rather than model
// kernels: they are the only things that pull in LAPACK, each is shared by
// several models, and TMB_ATOMIC_VECTOR_FUNCTION has to be declared outside any
// namespace.
//   sfa_genlaguerre_rule_tmb gamma, Nakagami, generalized gamma
//   sfa_jacobi_rule_tmb beta-exponential, GB2
// Both use the same output layout:
//   [0, Q)          nodes
//   [Q, 2Q)         log p_q, with p_q = V(0,q)^2 and sum_q p_q = 1
//   [2Q, 2Q + Q^2)  V, column-major
// V is an output because the reverse rule needs it and cannot redo an
// eigendecomposition in Type.
// Returning log p_q rather than log w_q is what makes each family's normalising
// constant cancel: the normalized weights integrate a probability density to 1,
// so Gamma(P) cancels against the 1/Gamma(P) of the gamma density and B(a,b)
// against the 1/B(a,b) of the Beta density.
// Nothing in the likelihoods ever has to add a normalisation back.
// ===================================================================

// ===================================================================
// Generalized Gauss-Laguerre, shape a > 0 (alpha = a - 1)
// Jacobi matrix: D_k = 2k + a, E_k = sqrt((k+1)(k+a)).
// The raw weight is w_q = Gamma(a) p_q with sum_q p_q = 1.
// Checked: sum(p_q) - 1 = 1e-16 across Q and P.
// ===================================================================

inline int sfa_genlaguerre_output_size(int Q) { return 2 * Q + Q * Q; }

inline void sfa_genlaguerre_double(const CppAD::vector<double> &tx,
                                   CppAD::vector<double> &ty) {
  const double shape = tx[0];
  const int Q = CppAD::Integer(tx[1]);
  if (Q < 1) {
    Rf_error("Generalized Gauss-Laguerre order Q must be >= 1.");
  }
  if (!(shape > 0.0) || !std::isfinite(shape)) {
    Rf_error("Generalized Gauss-Laguerre shape must be finite and > 0.");
  }

  std::vector<double> D(Q);
  std::vector<double> E(std::max(1, Q - 1), 0.0);
  for (int k = 0; k < Q; ++k) {
    D[k] = 2.0 * static_cast<double>(k) + shape;
  }
  for (int k = 0; k < Q - 1; ++k) {
    const double kp1 = static_cast<double>(k + 1);
    E[k] = std::sqrt(kp1 * (static_cast<double>(k) + shape));
  }

  std::vector<double> Z;
  gquad_internal::solve_tridiag_eig(Q, D, E, Z);

  // Fix the arbitrary eigenvector sign for a locally smooth convention.
  // Strict < 0 matters: a component that has underflowed to exactly 0.0 must
  // not be used to decide a sign.
  for (int q = 0; q < Q; ++q) {
    if (Z[q * Q] < 0.0) {
      for (int r = 0; r < Q; ++r) {
        Z[r + q * Q] *= -1.0;
      }
    }
  }

  const int offset_x = 0;
  const int offset_logp = Q;
  const int offset_V = 2 * Q;

  for (int q = 0; q < Q; ++q) {
    ty[offset_x + q] = D[q];
  }

  for (int q = 0; q < Q; ++q) {
    const double v1 = Z[q * Q];
    // A zero eigenvector component gives a negligible quadrature weight.
    // Represent it by a log weight of -Inf so the log-sum-exp omits that node.
    ty[offset_logp + q] =
        (v1 == 0.0) ? R_NegInf : 2.0 * std::log(std::fabs(v1));
  }

  for (int q = 0; q < Q; ++q) {
    for (int r = 0; r < Q; ++r) {
      ty[offset_V + r + q * Q] = Z[r + q * Q];
    }
  }
}

template <class Type>
void sfa_genlaguerre_reverse(const CppAD::vector<Type> &tx,
                             const CppAD::vector<Type> &ty,
                             CppAD::vector<Type> &px,
                             const CppAD::vector<Type> &py) {
  const Type shape = tx[0];
  const int Q = CppAD::Integer(tx[1]);
  const int offset_x = 0;
  const int offset_logp = Q;
  const int offset_V = 2 * Q;

  px[0] = Type(0.0);
  px[1] = Type(0.0); // Q is data

  auto V = [&](int r, int q) -> Type { return ty[offset_V + r + q * Q]; };

  // dE_k/dshape for E_k = sqrt((k+1)(k+shape))
  vector<Type> dE(std::max(1, Q - 1));
  dE.setZero();
  for (int k = 0; k < Q - 1; ++k) {
    dE(k) = Type(0.5) * sqrt(Type(k + 1) / (Type(k) + shape));
  }

  // Nodes, by Hellmann-Feynman.
  // dD_k/dshape = 1 and v_i'v_i = 1, hence the
  // leading 1.
  // Verified against finite differences to 1.5e-08.
  for (int i = 0; i < Q; ++i) {
    Type dx = Type(1.0);
    for (int k = 0; k < Q - 1; ++k) {
      dx += Type(2.0) * dE(k) * V(k, i) * V(k + 1, i);
    }
    px[0] += py[offset_x + i] * dx;
  }

  // The V outputs exist so this reverse rule can read them;
  // the likelihood never does, so their adjoints are zero and the O(Q^3) block
  // below is usually dead.
  // One O(Q^2) scan buys the right to skip it.
  bool need_V = false;
  for (int t = 0; t < Q * Q; ++t) {
    if (asDouble(py[offset_V + t]) != 0.0) {
      need_V = true;
      break;
    }
  }

  // One pass over (i, j): B_ji serves both the eigenvector adjoint and
  // d log p_i/dshape.
  // For j != i the identity part of J' drops out by
  // orthogonality, so only the off-diagonal part is summed.
  for (int i = 0; i < Q; ++i) {
    const Type v1i = V(0, i);
    // Underflowed weight: py[offset_logp + i] is zero and 2*dV1/v1i is Inf,
    // so the product would be 0 * Inf = NaN and one NaN ruins the sweep.
    const bool logp_ok = (asDouble(v1i) != 0.0);
    if (!need_V && !logp_ok) {
      continue;
    }
    const Type xi = ty[offset_x + i];
    Type dV1 = Type(0.0);
    for (int j = 0; j < Q; ++j) {
      if (j == i) {
        continue;
      }
      Type Bji = Type(0.0);
      for (int k = 0; k < Q - 1; ++k) {
        Bji += dE(k) * (V(k, j) * V(k + 1, i) + V(k + 1, j) * V(k, i));
      }
      const Type coef = Bji / (xi - ty[offset_x + j]);
      if (need_V) {
        Type adjoint_dot = Type(0.0);
        for (int r = 0; r < Q; ++r) {
          adjoint_dot += py[offset_V + r + i * Q] * V(r, j);
        }
        px[0] += coef * adjoint_dot;
      }
      if (logp_ok) {
        dV1 += V(0, j) * coef;
      }
    }
    if (logp_ok) {
      px[0] += py[offset_logp + i] * (Type(2.0) * dV1 / v1i);
    }
  }
}

TMB_ATOMIC_VECTOR_FUNCTION(sfa_genlaguerre_rule_tmb,
                           sfa_genlaguerre_output_size(CppAD::Integer(tx[1])),
                           sfa_genlaguerre_double(tx, ty),
                           sfa_genlaguerre_reverse(tx, ty, px, py))

// ===================================================================
// Gauss-Jacobi, parametrised by the two BETA shapes
// The rule is taken on (-1, 1) with weight (1-x)^alpha (1+x)^beta, but it is
// exposed in terms of the Beta shapes the models actually have, because the
// mapping between the two is transposed and getting it backwards is silent:
//   t = (1 + x)/2  =>  (1-x)^alpha (1+x)^beta = 2^(alpha+beta) t^beta
//   (1-t)^alpha
// so the normalized Jacobi probabilities at (alpha, beta) are the
// Beta(beta+1, alpha+1) probabilities.
// Hence
//   alpha = shape2 - 1,
//   beta  = shape1 - 1,
// and a caller that wants T ~ Beta(s1, s2) passes (s1, s2) in that order and
// never sees alpha or beta.
// The transposition lives here, once.
// Jacobi matrix (Golub-Welsch, same recurrences as
// gquad_internal::build_jacobi_tridiag):
//   ab   = alpha + beta
//   D_0  = (beta - alpha) / (ab + 2)
//   D_k  = (beta^2 - alpha^2) / [(2k+ab)(2k+ab+2)],              k >= 1
//   E_k^2 = 4(k+1)(k+1+alpha)(k+1+beta)(k+1+ab)
//           / [(2k+ab+1)(2k+ab+2)^2(2k+ab+3)],                   k >= 1
//   E_0^2 = 4(alpha+1)(beta+1) / [(ab+2)^2 (ab+3)]
// E_0 uses the simplified form unconditionally.
// In the general expression the
// k=0 factor (1+ab) cancels the denominator (ab+1), and shape1 + shape2 = 1
// drives that denominator to zero, so the simplification removes the only
// singular denominator in the whole recurrence rather than hiding it behind a
// tolerance test.
// With shape1, shape2 > 0 every remaining denominator is
// bounded away from zero: ab+2 = shape1+shape2 > 0, ab+3 > 1, and for k >= 1
// both 2k+ab+1 >= shape1+shape2+1 > 1 and k+1+ab >= shape1+shape2 > 0.
// The raw weight is w_q = 2^(alpha+beta+1) B(alpha+1,beta+1) p_q with
// sum_q p_q = 1, so B(a,b) cancels from every beta-type likelihood exactly as
// Gamma(P) does from the gamma one.
// ===================================================================

inline int sfa_jacobi_output_size(int Q) { return 2 * Q + Q * Q; }

inline void sfa_jacobi_double(const CppAD::vector<double> &tx,
                              CppAD::vector<double> &ty) {
  const double shape1 = tx[0];
  const double shape2 = tx[1];
  const int Q = CppAD::Integer(tx[2]);
  if (Q < 1) {
    Rf_error("Gauss-Jacobi order Q must be >= 1.");
  }
  if (!(shape1 > 0.0) || !std::isfinite(shape1)) {
    Rf_error("Gauss-Jacobi shape1 must be finite and > 0.");
  }
  if (!(shape2 > 0.0) || !std::isfinite(shape2)) {
    Rf_error("Gauss-Jacobi shape2 must be finite and > 0.");
  }

  const double alpha = shape2 - 1.0;
  const double beta = shape1 - 1.0;
  const double ab = alpha + beta;

  std::vector<double> D(Q);
  std::vector<double> E(std::max(1, Q - 1), 0.0);

  D[0] = (beta - alpha) / (ab + 2.0);
  for (int k = 1; k < Q; ++k) {
    const double c = 2.0 * static_cast<double>(k) + ab;
    // Kept as beta^2 - alpha^2 rather than (beta-alpha)(beta+alpha) to match
    // gquad_internal::build_jacobi_tridiag bit for bit, so the TMB and Rcpp
    // rules can be compared directly.
    D[k] = (beta * beta - alpha * alpha) / (c * (c + 2.0));
  }

  for (int k = 0; k < Q - 1; ++k) {
    double val;
    if (k == 0) {
      val = 4.0 * (alpha + 1.0) * (beta + 1.0) /
            ((ab + 2.0) * (ab + 2.0) * (ab + 3.0));
    } else {
      const double kk = static_cast<double>(k);
      const double den1 = 2.0 * kk + ab + 1.0;
      const double den2 = 2.0 * kk + ab + 2.0;
      const double den3 = 2.0 * kk + ab + 3.0;
      val = 4.0 * (kk + 1.0) * (kk + 1.0 + alpha) * (kk + 1.0 + beta) *
            (kk + 1.0 + ab) / (den1 * den2 * den2 * den3);
    }

    // B_k > 0 analytically;
    // only roundoff can push it below zero.
    if (val < 0.0 && val > -1e-13) {
      val = 0.0;
    }
    if (val < 0.0 || !std::isfinite(val)) {
      Rf_error("Gauss-Jacobi off-diagonal became invalid.");
    }

    E[k] = std::sqrt(val);
  }

  std::vector<double> Z;
  gquad_internal::solve_tridiag_eig(Q, D, E, Z);

  // Same sign convention as the Laguerre rule, and for the same reason: the
  // eigenvector sign is arbitrary, log p_q squares it away, but the V outputs
  // feed the reverse sweep and must vary smoothly with the shapes.
  for (int q = 0; q < Q; ++q) {
    if (Z[q * Q] < 0.0) {
      for (int r = 0; r < Q; ++r) {
        Z[r + q * Q] *= -1.0;
      }
    }
  }

  const int offset_x = 0;
  const int offset_logp = Q;
  const int offset_V = 2 * Q;

  for (int q = 0; q < Q; ++q) {
    ty[offset_x + q] = D[q];
  }

  for (int q = 0; q < Q; ++q) {
    const double v1 = Z[q * Q];
    // As in the Laguerre rule: an exactly zero first component is dstedc
    // declining to resolve a negligible weight, not an error.
    // -Inf is the right answer and the log-sum-exp drops the node.
    ty[offset_logp + q] =
        (v1 == 0.0) ? R_NegInf : 2.0 * std::log(std::fabs(v1));
  }

  for (int q = 0; q < Q; ++q) {
    for (int r = 0; r < Q; ++r) {
      ty[offset_V + r + q * Q] = Z[r + q * Q];
    }
  }
}

template <class Type>
void sfa_jacobi_reverse(const CppAD::vector<Type> &tx,
                        const CppAD::vector<Type> &ty, CppAD::vector<Type> &px,
                        const CppAD::vector<Type> &py) {
  const Type shape1 = tx[0];
  const Type shape2 = tx[1];
  const int Q = CppAD::Integer(tx[2]);
  const int offset_x = 0;
  const int offset_logp = Q;
  const int offset_V = 2 * Q;

  // px[0] accumulates d/dbeta and px[1] accumulates d/dalpha.
  // Since
  // beta = shape1 - 1 and alpha = shape2 - 1, both Jacobians are 1 and no
  // further chaining is needed -- only the slots are swapped.
  px[0] = Type(0.0);
  px[1] = Type(0.0);
  px[2] = Type(0.0); // Q is data

  const Type alpha = shape2 - Type(1.0);
  const Type beta = shape1 - Type(1.0);
  const Type ab = alpha + beta;

  auto V = [&](int r, int q) -> Type { return ty[offset_V + r + q * Q]; };

  // ---------------------------------------------------------------
  // dD_k and dE_k with respect to alpha and beta.
  // Unlike the Laguerre rule, dD/dalpha is NOT the identity here, so the
  // diagonal part of dJ survives everywhere below -- including in B_ji for
  // j != i, where orthogonality killed it in the Laguerre sweep.
  // E_k = sqrt(B_k), so dE_k = (E_k / 2) dlog B_k.
  // B_k has to be rebuilt in
  // Type because it is not an output of the atomic;
  // it is a closed-form rational function of the shapes, so this costs O(Q) and
  // stays on tape for second-order AD.
  // ---------------------------------------------------------------

  vector<Type> dD_da(Q), dD_db(Q);
  dD_da.setZero();
  dD_db.setZero();

  {
    const Type s = ab + Type(2.0);
    const Type s2 = s * s;
    dD_da(0) = -Type(2.0) * (beta + Type(1.0)) / s2;
    dD_db(0) = Type(2.0) * (alpha + Type(1.0)) / s2;
  }

  for (int k = 1; k < Q; ++k) {
    const Type c = Type(2.0) * Type(k) + ab;
    const Type den = c * (c + Type(2.0));
    const Type num = beta * beta - alpha * alpha;
    const Type dden = Type(2.0) * (c + Type(1.0));
    dD_da(k) = (-Type(2.0) * alpha * den - num * dden) / (den * den);
    dD_db(k) = (Type(2.0) * beta * den - num * dden) / (den * den);
  }

  vector<Type> dE_da(std::max(1, Q - 1)), dE_db(std::max(1, Q - 1));
  dE_da.setZero();
  dE_db.setZero();

  for (int k = 0; k < Q - 1; ++k) {
    Type Bk, dlogB_da, dlogB_db;

    if (k == 0) {
      const Type s = ab + Type(2.0);
      const Type t = ab + Type(3.0);
      Bk = Type(4.0) * (alpha + Type(1.0)) * (beta + Type(1.0)) / (s * s * t);
      dlogB_da =
          Type(1.0) / (alpha + Type(1.0)) - Type(2.0) / s - Type(1.0) / t;
      dlogB_db = Type(1.0) / (beta + Type(1.0)) - Type(2.0) / s - Type(1.0) / t;
    } else {
      const Type kk = Type(k);
      const Type kp1 = kk + Type(1.0);
      const Type den1 = Type(2.0) * kk + ab + Type(1.0);
      const Type den2 = Type(2.0) * kk + ab + Type(2.0);
      const Type den3 = Type(2.0) * kk + ab + Type(3.0);
      Bk = Type(4.0) * kp1 * (kp1 + alpha) * (kp1 + beta) * (kp1 + ab) /
           (den1 * den2 * den2 * den3);
      const Type common =
          Type(1.0) / den1 + Type(2.0) / den2 + Type(1.0) / den3;
      dlogB_da = Type(1.0) / (kp1 + alpha) + Type(1.0) / (kp1 + ab) - common;
      dlogB_db = Type(1.0) / (kp1 + beta) + Type(1.0) / (kp1 + ab) - common;
    }

    const Type Ek = sqrt(Bk);
    dE_da(k) = Type(0.5) * Ek * dlogB_da;
    dE_db(k) = Type(0.5) * Ek * dlogB_db;
  }

  // ---------------------------------------------------------------
  // Nodes, by Hellmann-Feynman:
  //   dx_i/dtheta = sum_r dD_r V(r,i)^2
  //                 + 2 sum_k dE_k V(k,i) V(k+1,i)
  // There is no leading 1 as in the Laguerre rule, because dD_k/dtheta is not
  // 1 here.
  // ---------------------------------------------------------------

  for (int i = 0; i < Q; ++i) {
    Type dxa = Type(0.0);
    Type dxb = Type(0.0);

    for (int r = 0; r < Q; ++r) {
      const Type vri2 = V(r, i) * V(r, i);
      dxa += dD_da(r) * vri2;
      dxb += dD_db(r) * vri2;
    }

    for (int k = 0; k < Q - 1; ++k) {
      const Type cross = Type(2.0) * V(k, i) * V(k + 1, i);
      dxa += dE_da(k) * cross;
      dxb += dE_db(k) * cross;
    }

    px[1] += py[offset_x + i] * dxa;
    px[0] += py[offset_x + i] * dxb;
  }

  // The V outputs exist so this reverse rule can read them;
  // the likelihood never does, so their adjoints are zero and the O(Q^3) block
  // below is usually dead.
  // One O(Q^2) scan buys the right to skip it.
  bool need_V = false;
  for (int t = 0; t < Q * Q; ++t) {
    if (asDouble(py[offset_V + t]) != 0.0) {
      need_V = true;
      break;
    }
  }

  // One pass over (i, j): B_ji serves both the eigenvector adjoint and d log
  // p_i/dtheta, for both shapes at once.
  for (int i = 0; i < Q; ++i) {
    const Type v1i = V(0, i);
    // Underflowed weight: py[offset_logp + i] is zero and 2*dV1/v1i is Inf,
    // so the product would be 0 * Inf = NaN and one NaN ruins the sweep.
    const bool logp_ok = (asDouble(v1i) != 0.0);
    if (!need_V && !logp_ok) {
      continue;
    }

    const Type xi = ty[offset_x + i];
    Type dV1a = Type(0.0);
    Type dV1b = Type(0.0);

    for (int j = 0; j < Q; ++j) {
      if (j == i) {
        continue;
      }

      Type Bja = Type(0.0);
      Type Bjb = Type(0.0);

      for (int r = 0; r < Q; ++r) {
        const Type vv = V(r, j) * V(r, i);
        Bja += dD_da(r) * vv;
        Bjb += dD_db(r) * vv;
      }

      for (int k = 0; k < Q - 1; ++k) {
        const Type cross = V(k, j) * V(k + 1, i) + V(k + 1, j) * V(k, i);
        Bja += dE_da(k) * cross;
        Bjb += dE_db(k) * cross;
      }

      const Type gap = xi - ty[offset_x + j];
      const Type coef_a = Bja / gap;
      const Type coef_b = Bjb / gap;

      if (need_V) {
        Type adjoint_dot = Type(0.0);
        for (int r = 0; r < Q; ++r) {
          adjoint_dot += py[offset_V + r + i * Q] * V(r, j);
        }
        px[1] += coef_a * adjoint_dot;
        px[0] += coef_b * adjoint_dot;
      }

      if (logp_ok) {
        dV1a += V(0, j) * coef_a;
        dV1b += V(0, j) * coef_b;
      }
    }

    if (logp_ok) {
      px[1] += py[offset_logp + i] * (Type(2.0) * dV1a / v1i);
      px[0] += py[offset_logp + i] * (Type(2.0) * dV1b / v1i);
    }
  }
}

TMB_ATOMIC_VECTOR_FUNCTION(sfa_jacobi_rule_tmb,
                           sfa_jacobi_output_size(CppAD::Integer(tx[2])),
                           sfa_jacobi_double(tx, ty),
                           sfa_jacobi_reverse(tx, ty, px, py))

// ===================================================================
// Thin wrappers
// Generic entry point plus one named wrapper per beta-type family.
// The families differ only in which of their two shapes is shape1, and that is
// the whole content of these three lines -- which is the point of fixing the
// alpha/beta transposition inside the atomic rather than at each call site.
// Both wrappers return the layout the *_gj_prepare kernels expect:
//   gj[q]     node x_q in (-1, 1) gj[Q + q] log p_q, normalized
// ===================================================================

template <class Type>
CppAD::vector<Type> sfa_jacobi_rule(Type shape1, Type shape2, int Q) {
  CppAD::vector<Type> tx(3);
  tx[0] = shape1;
  tx[1] = shape2;
  tx[2] = Type(Q);
  return sfa_jacobi_rule_tmb(tx);
}

// Beta-exponential: T = exp(-U/sigma_u) ~ Beta(b, a), so b is shape1.
template <class Type>
CppAD::vector<Type> sfa_betaexpo_gj_rule(Type a, Type b, int Q) {
  return sfa_jacobi_rule(b, a, Q);
}

// GB2: T = (U/sigma_u)^a / [1 + (U/sigma_u)^a] ~ Beta(p, q), so p is shape1.
template <class Type>
CppAD::vector<Type> sfa_gb2_gj_rule(Type p, Type q, int Q) {
  return sfa_jacobi_rule(p, q, Q);
}

#endif
