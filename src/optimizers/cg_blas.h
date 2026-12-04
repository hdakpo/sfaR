#ifndef FRONTIER_OPT_CG_BLAS_H
#define FRONTIER_OPT_CG_BLAS_H

/*
   BLAS adapter for CG_DESCENT 6.8 inside an R package.

   CG_DESCENT uses wrapper names such as CG_DDOT and CG_DAXPY. This header maps
   those names to R's BLAS interface. R handles the platform-specific BLAS
   linkage, so do not add external BLAS libraries to src/Makevars.

   Important implementation detail:
   - R_ext/BLAS.h may define BLAS_INT itself on some platforms.
   - Therefore this header intentionally does not typedef or define BLAS_INT.
   - The patched cg_descent.c uses plain int for local BLAS dimensions.
*/

#include <R_ext/BLAS.h>
#include <R_ext/RS.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef DDOT_START
#define DDOT_START 100
#endif

#ifndef DCOPY_START
#define DCOPY_START 100
#endif

#ifndef DAXPY_START
#define DAXPY_START 6000
#endif

#ifndef DSCAL_START
#define DSCAL_START 6000
#endif

#ifndef IDAMAX_START
#define IDAMAX_START 25
#endif

#ifndef MATVEC_START
#define MATVEC_START 8000
#endif

#ifndef FCONE
#define FCONE
#endif

static inline void CG_DGEMV(const char *trans, int *m, int *n, double *alpha,
                            double *A, int *lda, double *X, int *incx,
                            double *beta, double *Y, int *incy) {
  F77_CALL(dgemv)(trans, m, n, alpha, A, lda, X, incx, beta, Y, incy FCONE);
}

static inline void CG_DTRSV(const char *uplo, const char *trans,
                            const char *diag, int *n, double *A, int *lda,
                            double *X, int *incx) {
  F77_CALL(dtrsv)(uplo, trans, diag, n, A, lda, X, incx FCONE FCONE FCONE);
}

static inline void CG_DAXPY(int *n, double *DA, double *DX, int *incx,
                            double *DY, int *incy) {
  F77_CALL(daxpy)(n, DA, DX, incx, DY, incy);
}

static inline double CG_DDOT(int *n, double *DX, int *incx, double *DY,
                             int *incy) {
  return F77_CALL(ddot)(n, DX, incx, DY, incy);
}

static inline void CG_DSCAL(int *n, double *DA, double *DX, int *incx) {
  F77_CALL(dscal)(n, DA, DX, incx);
}

static inline void CG_DCOPY(int *n, double *DX, int *incx, double *DY,
                            int *incy) {
  F77_CALL(dcopy)(n, DX, incx, DY, incy);
}

static inline int CG_IDAMAX(int *n, double *DX, int *incx) {
  return F77_CALL(idamax)(n, DX, incx);
}

#ifdef __cplusplus
}
#endif

#endif /* FRONTIER_OPT_CG_BLAS_H */
