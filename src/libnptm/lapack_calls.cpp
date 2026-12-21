/* Copyright (C) 2025   INAF - Osservatorio Astronomico di Cagliari

   This program is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.
   
   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.
   
   A copy of the GNU General Public License is distributed along with
   this program in the COPYING file. If not, see: <https://www.gnu.org/licenses/>.
 */

/*! \file lapack_calls.cpp
 *
 * \brief Implementation of the interface with LAPACK libraries.
 * \ingroup linalg
 */


#ifdef USE_LAPACK

#include <cstring>
#include <string>

#ifndef INCLUDE_TYPES_H_
#include "../include/types.h"
#endif

#ifdef USE_MKL
#include <mkl_lapacke.h>
#else
#include <lapacke.h>
#endif


#ifndef INCLUDE_ERRORS_H_
#include "../include/errors.h"
#endif

#ifndef INCLUDE_LOGGING_H_
#include "../include/logging.h"
#endif

#ifndef INCLUDE_CONFIGURATION_H_
#include "../include/Configuration.h"
#endif

#ifndef INCLUDE_LAPACK_CALLS_H_
#include "../include/lapack_calls.h"
#endif

//! \cond
// Fortran BLAS prototypes; see the reference BLAS documentation.
extern "C" void zcopy_(np_int *n, lcomplex *arr1, np_int *inc1, lcomplex *arr2, np_int *inc2);
extern "C" void zgemm_(
  char *transa, char *transb, np_int *l, np_int *m, np_int *n, lcomplex *alpha, lcomplex *a,
  np_int *lda, lcomplex *b, np_int *ldb, lcomplex *beta, lcomplex *c, np_int *ldc
);
extern "C" void zaxpy_(
  np_int *n, lcomplex *alpha, lcomplex *arr1, np_int *inc1, lcomplex *arr2, np_int *inc2
);
extern "C" np_int izamax_(np_int *n, lcomplex *arr1, np_int *inc1);
//! \endcond

using namespace std;

void zinvert(dcomplex **mat, np_int n, int &jer, const RuntimeSettings& rs, short mode) {
  jer = 0;
  if (mode < 0) mode = rs.invert_mode;
  string message;
  lapack_int info, inc1 = 1;
  lcomplex *arr = (lcomplex *)mat[0];
  lcomplex *arr_orig;
#ifndef USE_MKL
  lcomplex lapack_one = 1.0 + I * 0.0;
#else
  lcomplex lapack_one = {1.0, 0.0};
#endif // USE_MKL
  np_int nn = n * n;
  if (rs.use_refinement && mode != RuntimeSettings::INV_MODE_RBT) {
    lapack_int inc1 = 1;
    arr_orig = new lcomplex[nn];
    zcopy_(&nn, arr, &inc1, arr_orig, &inc1);
  }
  if (mode == RuntimeSettings::INV_MODE_LU) {
    // >>> LU INVERSION SECTION <<<
    np_int* IPIV = new np_int[n];
    info = LAPACKE_zgetrf(LAPACK_ROW_MAJOR, n, n, arr, n, IPIV);
    if (info == LAPACK_SUCCESS) info = LAPACKE_zgetri(LAPACK_ROW_MAJOR, n, arr, n, IPIV);
    delete[] IPIV;
    if (info != LAPACK_SUCCESS) {
      // A positive code means that the matrix is singular.
      if (rs.logger != NULL) {
	rs.logger->log("LU inversion returned LAPACK code " + to_string(info) + ".\n", LOG_WARN);
      }
      jer = (int)info;
    }
    if (rs.use_refinement && jer == 0) {
      info = lapack_newton(rs, arr_orig, n, arr);
    }
    // >>> END OF LU INVERSION SECTION <<<
  } else if (mode == RuntimeSettings::INV_MODE_GESV) {
    // >>> GESV INVERSION SECTION <<<
    lcomplex *id = new lcomplex[nn]();
    lapack_int *piv = new lapack_int[n];
    for (lapack_int i = 0; i < n; i++) {
      id[i * (n + 1)] = lapack_one;
    }
    info = LAPACKE_zgesv(LAPACK_ROW_MAJOR, n, n, arr, n, piv, id, n);
    if (info != LAPACK_SUCCESS) {
      // A positive code means that the matrix is singular.
      if (rs.logger != NULL) {
	rs.logger->log("GESV inversion returned LAPACK code " + to_string(info) + ".\n", LOG_WARN);
      }
      jer = (int)info;
    }
    delete[] piv; // free host memory
    if (rs.use_refinement && jer == 0) {
      info = lapack_newton(rs, arr_orig, n, id);
    }
    zcopy_(&nn, id, &inc1, arr, &inc1);
    delete[] id;
    // >>> END OF GESV INVERSION SECTION <<<
  } else if (mode == RuntimeSettings::INV_MODE_RBT) {
    // >>> RBT INVERSION SECTION <<<
    // RBT inversion not implemented (check_inversion_mode() rejects it)
    throw NptmError("LAPACK RBT inversion is not implemented");
    // >>> END OF RBT INVERSION SECTION <<<
  } else if (mode == RuntimeSettings::INV_MODE_SVD) {
    // >>> SVD INVERSION SECTION <<<
    // SVD inversion not implemented (check_inversion_mode() rejects it)
    throw NptmError("LAPACK SVD inversion is not implemented");
    // >>> END OF SVD INVERSION SECTION <<<
  } // inversion mode switch
  if (rs.use_refinement && mode != RuntimeSettings::INV_MODE_RBT) {
    delete[] arr_orig;
  }
}

lapack_int lapack_newton(
  const RuntimeSettings& rs, lcomplex* a_orig, lapack_int m, lcomplex* a
) {
  lapack_int err = LAPACK_SUCCESS;
  string message;
  char buffer[128];
  char lapackNoTrans = 'N';
  const int max_ref_iters = rs.max_ref_iters;
#ifndef USE_MKL
  lcomplex lapack_zero = 0.0 + I * 0.0;
  lcomplex lapack_one = 1.0 + I * 0.0;
  lcomplex lapack_mone = -1.0 + I * 0.0;
#else
  lcomplex lapack_zero = {0.0, 0.0};
  lcomplex lapack_one = {1.0, 0.0};
  lcomplex lapack_mone {-1.0, 0.0};
#endif // USE_MKL
  lapack_int mm = m * m;
  lapack_int incx, incy;
  lcomplex *ax, *r, *unrefined;
  lcomplex *id_diag = new lcomplex[m];
  double oldmax = 2.0e+16, curmax = 1.0e+16;
  for (lapack_int hi = 0; hi < m; hi++)
    id_diag[hi] = lapack_one;
  ax = new lcomplex[mm];
  r = new lcomplex[mm];
  // Create a back-up copy of the unrefined matrix.
  unrefined = new lcomplex[mm];
  memcpy(unrefined, a, mm * sizeof(lcomplex));
  incx = 1;
  lapack_int maxindex = izamax_(&mm, a, &incx) - 1;
  lcomplex lapackmax = a[maxindex];
#ifndef USE_MKL
  curmax = cabs(lapackmax);
#else
  curmax = std::sqrt(lapackmax.real * lapackmax.real + lapackmax.imag * lapackmax.imag);
#endif // USE_MKL
  sprintf(buffer, "largest matrix value has modulus %.5le.\n", curmax);
  message = buffer;
  rs.logger->log(message);
  for (int ri = 0; ri < max_ref_iters; ri++) {
    oldmax = curmax;
    // Compute -A*X
    zgemm_(
      &lapackNoTrans, &lapackNoTrans, &m, &m, &m, &lapack_mone, a_orig, &m,
      a, &m, &lapack_zero, ax, &m
    );
    // Transform -A*X into (I - A*X)
    incx = 1;
    incy = m + 1;
    zaxpy_(&m, &lapack_one, id_diag, &incx, ax, &incy);
    maxindex = izamax_(&mm, ax, &incx) - 1;
    lapackmax = ax[maxindex];
#ifndef USE_MKL
    curmax = cabs(lapackmax);
#else
    curmax = std::sqrt(lapackmax.real * lapackmax.real + lapackmax.imag * lapackmax.imag);
#endif  // USE_MKL
    sprintf(buffer, "iteration %d has residue %.5le; target residue is %.5le.\n", ri, curmax, rs.accuracy_goal);
    message = buffer;
    rs.logger->log(message, LOG_DEBG);
    if (curmax < 0.5) { // Safe conditions for Newton-Schultz iteration.
      if (curmax < 0.95 * oldmax) { // Newton-Schultz iteration is improving and can proceed.
	// Compute R = (I - A*X)*X
	zgemm_(
          &lapackNoTrans, &lapackNoTrans, &m, &m, &m, &lapack_one, a, &m,
	  ax, &m, &lapack_zero, r, &m
        );
	// Set X = X + R
	zaxpy_(&mm, &lapack_one, r, &incx, a, &incx);
	if (curmax < rs.accuracy_goal) {
	  message = "good news - optimal convergence achieved. Stopping.\n";
	  rs.logger->log(message, LOG_DEBG);
	  err = LAPACK_SUCCESS;
	  break; // ri for
        }
      } else {
	if (curmax > 0.1) {
	  sprintf(buffer, "refinement iteration %d has the limiting residue %.5le, above the target: the inverse is not refined.\n", ri, curmax);
	  message = buffer;
	  rs.logger->log(message, LOG_WARN);
	  memcpy(a, unrefined, mm * sizeof(lcomplex));
	} else {
	  sprintf(buffer, "iteration %d achieved limiting residue %.5le. Stopping.\n", ri, curmax);
	  message = buffer;
	  rs.logger->log(message, LOG_WARN);
	}
	break; // ri for
      }
    } else { // curmax > 0.5. Newton-Schultz iteration is dangerous.
      if (curmax < oldmax) {
	sprintf(buffer, "iteration %d has residue %.5le. Iterating is dangerous. Stopping.\n", ri, curmax);
	message = buffer;
	rs.logger->log(message, LOG_WARN);
      } else {
	sprintf(buffer, "refinement iteration %d has residue %.5le, larger than before: the inverse is not refined.\n", ri, curmax);
	message = buffer;
	rs.logger->log(message, LOG_WARN);
	memcpy(a, unrefined, mm * sizeof(lcomplex));
      }
      break; // ri for
    }
  } // end of ri for
  delete[] id_diag;
  delete[] ax;
  delete[] r;
  delete[] unrefined;
  return err;
}

#endif
