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

/*! \file algebraic.cpp
 *
 * \brief Implementation of algebraic functions with different call-backs.
 * \ingroup linalg
 */

#include <string>
using namespace std;

#ifndef INCLUDE_TYPES_H_
#include "../include/types.h"
#endif

#ifndef INCLUDE_LOGGING_H_
#include "../include/logging.h"
#endif

#ifndef INCLUDE_CONFIGURATION_H_
#include "../include/Configuration.h"
#endif

#ifdef USE_LAPACK
#ifndef INCLUDE_LAPACK_CALLS_H_
#include "../include/lapack_calls.h"
#endif
#endif

#ifdef USE_MAGMA
#ifndef INCLUDE_COMMONS_H_
#include "../include/Commons.h"
#endif

#ifndef INCLUDE_MAGMA_CALLS_H_
#include "../include/magma_calls.h"
#endif
#endif

#ifdef USE_CUBLAS
#ifndef INCLUDE_CUBLAS_CALLS_H_
#include "../include/cublas_calls.h"
#endif
#endif

#ifndef INCLUDE_ERRORS_H_
#include "../include/errors.h"
#endif

#ifndef INCLUDE_RESOURCES_H_
#include "../include/resources.h"
#endif

#ifndef INCLUDE_ALGEBRAIC_H_
#include "../include/algebraic.h"
#endif

#ifdef ENABLE_QUADS
#include <vector>
#include "../include/matrix_inverse_omp.h"
#endif // ENABLE_QUADS

// >>> FALL-BACK FUNCTIONS DECLARATION <<< //
extern void lucin(dcomplex **am, const np_int nddmst, np_int n, int &ier);
// >>>   END OF FALL-BACK FUNCTIONS    <<< //

using namespace std;

void check_inversion_mode(short invert_mode) {
  const char *names[] = {"LU", "GESV", "RBT", "SVD"};
  string name = (invert_mode >= 0 && invert_mode <= 3) ? names[invert_mode] : to_string(invert_mode);
#ifdef USE_MAGMA
  bool available = (invert_mode >= RuntimeSettings::INV_MODE_LU && invert_mode <= RuntimeSettings::INV_MODE_SVD);
  string build = "MAGMA";
#elif defined USE_CUBLAS
  bool available = (invert_mode == RuntimeSettings::INV_MODE_LU);
  string build = "cuBLAS (LU only)";
#elif defined USE_LAPACK
  bool available = (invert_mode == RuntimeSettings::INV_MODE_LU || invert_mode == RuntimeSettings::INV_MODE_GESV);
  string build = "LAPACK (LU and GESV only)";
#else
  bool available = true; // lucin() inverts by LU decomposition in all modes.
  string build = "";
#endif
  if (!available) {
    throw ParseError("inversion mode " + name + " is not available in this build, which uses " + build);
  }
}

//! \cond
// Invert a matrix on the CPU: with LAPACK, if available (by LU decomposition
// for the modes that LAPACK does not implement), with lucin() otherwise.
static void cpu_invert(dcomplex **mat, np_int size, int &ier, const RuntimeSettings& rs) {
#ifdef USE_LAPACK
  short mode = rs.invert_mode;
  if (mode != RuntimeSettings::INV_MODE_LU && mode != RuntimeSettings::INV_MODE_GESV) {
    mode = RuntimeSettings::INV_MODE_LU;
  }
  zinvert(mat, size, ier, rs, mode);
#else
  lucin(mat, size, size, ier);
#endif
}

#ifdef ENABLE_QUADS
// Invert a matrix in double-double precision on an OpenMP device: the
// matrix is converted (exactly) to double-double, inverted by
// invert_matrix_omp(), and the inverse is rounded to double. A singular
// matrix is left unchanged and reported through ier, as by the other back
// ends.
static void quad_invert(dcomplex **mat, np_int size, int &ier, int device, int jxi488, const RuntimeSettings& rs) {
  const long long n = size;
  const long long nn = n * n;
  dcomplex *values = mat[0];
  std::vector<dd_complex> buffer;
  try {
    buffer.resize(nn);
  } catch (const std::bad_alloc &ex) {
    throw MemoryError(
      "could not allocate the " + to_string((sizeof(dd_complex) * nn) / 1048576)
      + " MiB of host memory of the double-double copy of the matrix"
    );
  }
  for (long long i = 0; i < nn; i++) buffer[i] = dd_complex(real(values[i]), imag(values[i]));
  double timings[2] = {0.0, 0.0};
  const long long info = invert_matrix_omp(buffer.data(), buffer.data(), n, device, timings);
  if (info < 0) {
    throw NptmError("invert_matrix_omp() was called with illegal argument " + to_string(-info));
  }
  if (info > 0) {
    if (rs.logger != NULL) {
      rs.logger->log(
	"double-double LU factorization of scale " + to_string(jxi488) + ": U(" + to_string(info)
	+ "," + to_string(info) + ") is zero (singular matrix).\n", LOG_WARN
      );
    }
    ier = (int)info;
    return;
  }
  for (long long i = 0; i < nn; i++) {
    __real__ values[i] = buffer[i].re.hi + buffer[i].re.lo;
    __imag__ values[i] = buffer[i].im.hi + buffer[i].im.lo;
  }
  if (rs.logger != NULL) {
    rs.logger->log(
      "double-double inversion of scale " + to_string(jxi488) + " on device " + to_string(device)
      + ": LU " + to_string(timings[0]) + " s, inverse " + to_string(timings[1]) + " s.\n", LOG_DEBG
    );
  }
}
#endif // ENABLE_QUADS
//! \endcond

void invert_matrix(
  dcomplex **mat, np_int size, int &ier, const string& output_path, int jxi488, np_int max_size,
  int target_device, const RuntimeSettings& rs
) {
  ier = 0;
#ifdef ENABLE_QUADS
  if (rs.use_quad_precision) {
    // USE_QUADRUPLE=1: invert in double-double precision on the GPU of the
    // process, whatever the inversion mode and the refinement setting.
    if (quad_device_available(target_device)) {
      try {
	quad_invert(mat, size, ier, target_device, jxi488, rs);
	return;
      } catch (const DeviceError &ex) {
	// The matrix is changed only after a successful inversion.
	if (rs.device_policy != DEVICE_POLICY_USE_CPU_FALLBACK) throw;
	if (rs.logger != NULL) {
	  rs.logger->log(
	    "GPU " + to_string(target_device) + " failed on scale " + to_string(jxi488) + " ("
	    + ex.what() + "): inverting the matrix on the CPU in double precision "
	    "(DEVICE_POLICY=USE_CPU_FALLBACK).\n", LOG_WARN
	  );
	}
	ier = 0;
      }
    } else if (rs.device_policy != DEVICE_POLICY_USE_CPU_FALLBACK) {
      throw DeviceError(
	"no GPU for the double-double matrix inversion of scale " + to_string(jxi488)
	+ " (USE_QUADRUPLE=1): set DEVICE_POLICY=USE_CPU_FALLBACK in the input to invert"
	" in double precision on the CPU"
      );
    }
    // Without a GPU, check_quad_precision() has already warned once.
    cpu_invert(mat, size, ier, rs);
    return;
  }
#endif // ENABLE_QUADS
#if defined(USE_MAGMA) || defined(USE_CUBLAS)
  if (target_device >= 0) {
    try {
#ifdef USE_MAGMA
      magma_zinvert(mat, size, ier, target_device, rs);
#else
      cublas_zinvert(mat, size, ier, target_device, rs);
#endif
      return;
    } catch (const DeviceError &ex) {
      // The GPU wrappers leave the matrix unchanged when they fail.
      if (rs.device_policy != DEVICE_POLICY_USE_CPU_FALLBACK) throw;
      if (rs.logger != NULL) {
	rs.logger->log(
	  "GPU " + to_string(target_device) + " failed on scale " + to_string(jxi488) + " ("
	  + ex.what() + "): inverting the matrix on the CPU (DEVICE_POLICY=USE_CPU_FALLBACK).\n",
	  LOG_WARN
	);
      }
      ier = 0;
    }
  }
#endif
  cpu_invert(mat, size, ier, rs);
}
