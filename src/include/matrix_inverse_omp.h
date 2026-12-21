/* Copyright (C) 2026   INAF - Osservatorio Astronomico di Cagliari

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

/*! \file matrix_inverse_omp.h
 *
 * \brief Matrix inversion in double-double precision with OpenMP offload.
 *
 * The functions of this header exist in builds with OpenMP offload, where
 * `configure` defines `ENABLE_QUADS` (see `--disable-quad-precision`). They
 * are used by `invert_matrix()` when the input asks for `USE_QUADRUPLE=1`.
 * \ingroup linalg
 */

#ifndef INCLUDE_MATRIX_INVERSE_OMP_H_
#define INCLUDE_MATRIX_INVERSE_OMP_H_

#include "dd_complex_omp.h"

/*! \addtogroup linalg
 * @{
 */

/**
 * \brief Invert a complex matrix in double-double precision on a device.
 *
 * The n x n matrix `h_A`, stored by rows in host memory, is copied to the
 * device `device` and factorized by LU decomposition with partial pivoting;
 * the inverse is then computed column by column and copied to `h_Ainv`.
 * `h_Ainv` may be the same array as `h_A`: the matrix is copied to the
 * device before the inverse is copied back. Otherwise `h_A` is not changed.
 *
 * The device holds the matrix, the inverse and a workspace of n x n
 * values (`3 * n * n * sizeof(dd_complex)` bytes) and the pivots
 * (`n * sizeof(long long)` bytes); `get_device_inversion_size()` counts
 * them. Any device number of the OpenMP runtime is valid, including
 * `omp_get_initial_device()`, which runs the kernels on the host (used by
 * the tests).
 *
 * The return value follows the INFO convention of LAPACK (`ZGETRF`,
 * `ZGETRI`): 0 on success; -i if the i-th argument has an illegal value
 * (-1: `h_A` is null, -2: `h_Ainv` is null, -3: n < 0, -4: `device` is not
 * a device of the OpenMP runtime); i > 0 if U(i,i) (1-based) is exactly
 * zero: the matrix is singular and `h_Ainv` is not changed. n = 0 returns
 * 0 at once.
 *
 * \param h_A: `dd_complex *` The matrix, by rows (host memory). [IN]
 * \param h_Ainv: `dd_complex *` The inverse, by rows (host memory). [OUT]
 * \param n: `long long` Number of rows and columns.
 * \param device: `int` OpenMP device that inverts the matrix.
 * \param timings: `double *` If not null, receives the seconds spent in the
 * LU factorization (element 0) and in the inversion (element 1) (optional).
 * \return info: `long long` The INFO code described above.
 * \throws DeviceError If the device memory cannot be allocated or the
 * copies between host and device fail.
 */
long long invert_matrix_omp(
  dd_complex *h_A, dd_complex *h_Ainv, long long n, int device, double *timings = nullptr
);

/**
 * \brief Whether a device can run the double-double inversion.
 *
 * \param device: `int` OpenMP device number (a negative value means none).
 * \return usable: `bool` True if `device` is one of the non-host devices of
 * the OpenMP runtime.
 */
bool quad_device_available(int device);

//! @}
#endif // INCLUDE_MATRIX_INVERSE_OMP_H_
