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

/*! \file matrix_inverse_omp.cpp
 *
 * \brief Matrix inversion in double-double precision with OpenMP offload.
 *
 * Compiled only in builds that define `ENABLE_QUADS` (OpenMP offload
 * enabled, see `configure --disable-quad-precision`).
 * \ingroup linalg
 */

#ifdef ENABLE_QUADS
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <omp.h>
#ifdef USE_NVTX
#include <nvtx3/nvToolsExt.h>
#endif // USE_NVTX
#include "../include/dd_complex_omp.h"
#include "../include/matrix_inverse_omp.h"
#ifndef INCLUDE_ERRORS_H_
#include "../include/errors.h"
#endif

//! \cond

const int BLOCK_SIZE = 256;
const int MAX_THREADS_PER_BLOCK = 1024;
const int PANEL = 32;

static_assert((PANEL % 32) == 0, "PANEL must be multiple of 32");
static_assert((MAX_THREADS_PER_BLOCK % 32) == 0, "MAX_THREADS_PER_BLOCK must be multiple of 32");
static_assert((BLOCK_SIZE % 32) == 0, "BLOCK_SIZE must be multiple of 32");
static_assert(PANEL <= BLOCK_SIZE, "PANEL must be smaller or equal to BLOCK_SIZE");
static_assert((BLOCK_SIZE & (BLOCK_SIZE - 1)) == 0, "BLOCK_SIZE must be a power of 2");
static_assert(MAX_THREADS_PER_BLOCK <= 1024, "MAX_THREADS_PER_BLOCK cannot be larger than 1024");

struct dim3 {
  int x;
  int y;
  int z = 1;
};

struct LaunchConfig {
  int threadsPivot;
  int block1D;
  dim3 block2D;
  int blockInversion;
};

// These constants must live on the device (declare target). Otherwise each
// target region that uses them maps them implicitly as tofrom and, on exit,
// copies them back to the host. With -O1+ the compiler places a const global
// in read-only memory (.rodata), so that copy-back segfaults.
#pragma omp begin declare target
const dd_complex dd_zero = { {0.0, 0.0}, {0.0, 0.0} };
const dd_complex dd_one  = { {1.0, 0.0}, {0.0, 0.0} };
#pragma omp end declare target

static void lu_pivot_kernel_parallel(
  dd_complex *A, long long *piv, long long k, long long n, int bX, int device
) {
  const int TH_PER_TEAM = bX;
  // The shared reduction arrays hold one slot per thread. The launch
  // configuration comes from the constants above (static_assert), so these
  // checks report a programming error, before any target region.
  if (TH_PER_TEAM < 1 || TH_PER_TEAM > BLOCK_SIZE) {
    throw NptmError(
      "lu_pivot_kernel_parallel: threads (" + std::to_string(TH_PER_TEAM) + ") must be in [1, "
      + std::to_string(BLOCK_SIZE) + "]"
    );
  }
  if (TH_PER_TEAM % 32 != 0) {
    throw NptmError(
      "lu_pivot_kernel_parallel: threads (" + std::to_string(TH_PER_TEAM) + ") must be multiple of 32"
    );
  }
#pragma omp target teams num_teams(1) thread_limit(TH_PER_TEAM) \
  is_device_ptr(A, piv) device(device)
  {
    // Shared memory for maximum reduction
    dd_real s_max_val[BLOCK_SIZE];
    long long s_max_idx[BLOCK_SIZE];
    long long final_max_idx;
    
#pragma omp parallel num_threads(TH_PER_TEAM) shared(s_max_val, s_max_idx, final_max_idx)
    {
      // Use the number of threads actually granted by the runtime, which may
      // be smaller than requested (it is never larger than thread_limit).
      const int nth = omp_get_num_threads();
      const int tid = omp_get_thread_num();
      dd_real local_max_val = { 0.0, 0.0 };
      long long local_max_idx = k;
      if (k < n) {
	local_max_val = dd_abs_squared(A[k * n + k]);
      }
      // Parallel search (threads divide the lines to be checked)
      for (long long i = k + tid; i < n; i += nth) {
	dd_real val = dd_abs_squared(A[i * n + k]);
	if (val > local_max_val) {
	  local_max_val = val;
	  local_max_idx = i;
	}
      }
      s_max_val[tid] = local_max_val;
      s_max_idx[tid] = local_max_idx;
#pragma omp barrier

      // Tree reduction within the block, valid for any nth (not only powers
      // of 2): start from the smallest power of 2 >= nth and skip partners
      // that do not exist.
      int pow2 = 1;
      while (pow2 < nth) pow2 <<= 1;
      for (int s = pow2 / 2; s > 0; s >>= 1) {
	if (tid < s && tid + s < nth) {
	  dd_real val_other = s_max_val[tid + s];
	  if (val_other > s_max_val[tid]) {
	    s_max_val[tid] = val_other;
	    s_max_idx[tid] = s_max_idx[tid + s];
	  }
	}
#pragma omp barrier
      }

      // Thread 0 saves the index of the absolute maximum
      if (tid == 0) {
	final_max_idx = s_max_idx[0];
	// Only thread 0 performs pivot vector swapping
	if (final_max_idx != k) {
	  long long tmp_p = piv[k];
	  piv[k] = piv[final_max_idx];
	  piv[final_max_idx] = tmp_p;
	}
      }
      // Ensure every thread knows about final_max_idx
#pragma omp barrier

      // Parallel row swap (threads split matrix columns)
      long long max_idx = final_max_idx;
      if (max_idx != k) {
	for (long long j = tid; j < n; j += nth) {
	  dd_complex tmp = A[k * n + j];
	  A[k * n + j] = A[max_idx * n + j];
	  A[max_idx * n + j] = tmp;
	}
      }
    } // end of parallel region
  } // end of target teams region
}

static void lu_scale_kernel(
  dd_complex *A, long long k, long long n, const int grid1D, const int block1D, int device
) {
  const int NTEAMS = grid1D;
  const int TH_PER_TEAM = block1D;
  // The loop is split among however many teams and threads the runtime
  // really provides, so every row is scaled even if it grants fewer than
  // requested. The pivot A[k][k] is never written here (i > k).
  // As in LAPACK ZGETF2, a zero pivot is not divided by: the whole column
  // below it is then zero too (the pivot is the largest), so it stays zero,
  // no Inf/NaN is produced, and the singularity is reported afterwards by
  // first_zero_diagonal().
#pragma omp target teams distribute parallel for num_teams(NTEAMS) \
  thread_limit(TH_PER_TEAM) is_device_ptr(A) device(device)
  for (long long i = k + 1; i < n; ++i) {
    const dd_complex pivot = A[k * n + k];
    if (!(pivot == dd_zero)) {
      A[i * n + k] /= pivot;
    }
  }
}

// Returns the 0-based index of the first exactly-zero diagonal entry of the
// LU factors stored in A (device pointer), or n if there is none.
// The test is exact, as in LAPACK: both real and imaginary parts (hi and lo)
// must be zero. Near-singular matrices are not detected here.
static long long first_zero_diagonal(dd_complex *A, long long n, int device) {
  long long first = n;
#pragma omp target teams distribute parallel for is_device_ptr(A) \
  map(tofrom: first) reduction(min: first) device(device)
  for (long long i = 0; i < n; ++i) {
    if (A[i * n + i] == dd_zero) {
      first = (i < first) ? i : first;
    }
  }
  return first;
}

static void lu_update_kernel(
  dd_complex *A, long long k, long long n, const dim3& grid2D, const dim3& block2D, int device
) {
  const int bX = block2D.x;
  const int bY = block2D.y;
  const int gX = grid2D.x;
  const int gY = grid2D.y;
  const int NUM_TEAMS = gX * gY;
  const int TH_PER_TEAM = bX * bY;
  if (bX > PANEL) {
    throw NptmError(
      "lu_update_kernel: block2D.x (" + std::to_string(bX) + ") > PANEL (" + std::to_string(PANEL) + ")"
    );
  }
#pragma omp target teams num_teams(NUM_TEAMS) thread_limit(TH_PER_TEAM) \
  is_device_ptr(A) device(device)
  {
    dd_complex sRow[PANEL]; // team-shared copy of the pivot row segment of a tile
#pragma omp parallel num_threads(TH_PER_TEAM) shared(sRow)
    {
      // Use the team and thread counts actually granted by the runtime,
      // which may be smaller than requested.
      const int nteams = omp_get_num_teams();
      const int nth = omp_get_num_threads();
      const int tid = omp_get_thread_num();

      // Each team processes tiles (bY rows x bX columns) round-robin.
      // The trip count depends only on the team, so all threads of the
      // team reach the same barriers.
      for (int tile = omp_get_team_num(); tile < NUM_TEAMS; tile += nteams) {
        const long long j0 = (long long)(tile % gX) * bX + (k + 1);
        const long long i0 = (long long)(tile / gX) * bY + (k + 1);

        // Load the pivot row segment: each entry is written by exactly one
        // thread (no race).
        for (int tx = tid; tx < bX; tx += nth) {
          const long long j = j0 + tx;
          if (j < n) sRow[tx] = A[k * n + j];
        }
#pragma omp barrier

        // Update the tile; threads stride over its bX*bY elements.
        for (int t = tid; t < bX * bY; t += nth) {
          const long long i = i0 + t / bX;
          const int tx = t % bX;
          const long long j = j0 + tx;
          if (i < n && j < n) {
            A[i * n + j] -= (A[i * n + k] * sRow[tx]);
          }
        }
        // sRow must not be overwritten by the next tile while still in use.
#pragma omp barrier
      } // tile loop
    } // omp parallel region
  } // omp target teams
}

static void solve_inverse_kernel_optimized(
  dd_complex *A, long long *piv, dd_complex *Ainv, dd_complex *workspace, long long n,
  const int gridInversion, int device
) {
  const int NTEAMS = gridInversion;
  const int TH_PER_TEAM = BLOCK_SIZE;
  
#pragma omp target teams num_teams(NTEAMS) thread_limit(TH_PER_TEAM) \
  is_device_ptr(A, piv, Ainv, workspace) device(device)
  {
    // Shared memory reduction (one slot per thread, nth <= BLOCK_SIZE)
    dd_complex s_reduce[BLOCK_SIZE];
    
#pragma omp parallel num_threads(TH_PER_TEAM) shared(s_reduce)
    {
      // Use the team and thread counts actually granted by the runtime,
      // which may be smaller than requested.
      const long long nteams = omp_get_num_teams();
      const long long bdim = omp_get_num_threads();
      const long long tid = omp_get_thread_num();
      // Smallest power of 2 >= bdim: the tree reduction below works for any
      // bdim (partners >= bdim are skipped).
      long long pow2 = 1;
      while (pow2 < bdim) pow2 <<= 1;
      
      // Each team solves columns col, col + nteams, ... so that every column
      // is computed even with fewer teams than columns. The trip count
      // depends only on the team, so all threads of a team reach the same
      // barriers.
      for (long long col = omp_get_team_num(); col < n; col += nteams) {
	// Each column has its own section of length n in the global workspace
	dd_complex *g_vec = workspace + col * n;
	
	// Parallel initialization in global memory: y = P * e_col
	for (long long i = tid; i < n; i += bdim) {
	  g_vec[i] = (piv[i] == col) ? dd_one : dd_zero;
	}
	// Wait for all threads to initialize memory
#pragma omp barrier
	
	// Parallel forward substitution (L * y = b)
	for (long long i = 0; i < n; ++i) {
	  dd_complex local_sum = dd_zero;
	  for (long long j = tid; j < i; j += bdim) {
	    local_sum += (A[i * n + j] * g_vec[j]);
	  } // j loop
	  s_reduce[tid] = local_sum;
	  // Wait for all threads to have completed their sum
#pragma omp barrier
	  
	  for (long long s = pow2 / 2; s > 0; s >>= 1) {
	    if (tid < s && tid + s < bdim) {
	      s_reduce[tid] += s_reduce[tid + s];
	    }
#pragma omp barrier
	  } // s loop
	  
	  if (tid == 0) {
	    g_vec[i] -= s_reduce[0];
	  }
	  // Wait until accumulated value is subtracted
#pragma omp barrier
	} // i loop
	
	// Parallel backward substitution (U * x = y)
	for (long long i = n - 1; i >= 0; --i) {
	  dd_complex local_sum = dd_zero;
	  for (long long j = i + 1 + tid; j < n; j += bdim) {
	    local_sum += (A[i * n + j] * g_vec[j]);
	  } // j loop
	  s_reduce[tid] = local_sum;
#pragma omp barrier
	  
	  for (long long s = pow2 / 2; s > 0; s >>= 1) {
	    if (tid < s && tid + s < bdim) {
	      s_reduce[tid] += s_reduce[tid + s];
	    }
#pragma omp barrier
	  } // s loop
	  
	  if (tid == 0) {
	    g_vec[i] = (g_vec[i] - s_reduce[0]) / A[i * n + i];
	  }
#pragma omp barrier
	} // i loop
	
	// Final save. The last barrier above guarantees g_vec is complete, and
	// s_reduce is not touched again until after the next column's first
	// barrier, so no extra barrier is needed here.
	for (long long i = tid; i < n; i += bdim) {
	  Ainv[i * n + col] = g_vec[i];
	}
      } // col loop
    } // omp parallel region
  } // omp target teams
}

// Device memory of one inversion, freed when the object goes out of scope
// (also when an exception is thrown).
struct DeviceBuffer {
  void *ptr;
  int device;
  DeviceBuffer(size_t bytes, int dev) : ptr(omp_target_alloc(bytes, dev)), device(dev) { }
  ~DeviceBuffer() { if (ptr != nullptr) omp_target_free(ptr, device); }
  DeviceBuffer(const DeviceBuffer&) = delete;
  DeviceBuffer& operator=(const DeviceBuffer&) = delete;
};

static std::string gib_text(double bytes) {
  char text[32];
  snprintf(text, sizeof(text), "%.3g GiB", bytes / 1024.0 / 1024.0 / 1024.0);
  return std::string(text);
}
//! \endcond

bool quad_device_available(int device) {
  return (device >= 0 && device < omp_get_num_devices());
}

long long invert_matrix_omp(
  dd_complex *h_A, dd_complex *h_Ainv, long long n, int device, double *timings
) {
  // Argument checks (LAPACK convention: -i for the i-th argument)
  if (h_A == nullptr) return -1;
  if (h_Ainv == nullptr) return -2;
  if (n < 0) return -3;
  const int host = omp_get_initial_device();
  if (device != host && !quad_device_available(device)) return -4;
  if (n == 0) return 0; // quick return

  long long info = 0;
  double t1, t2, t3;
  const long long nn = n * n;
  const size_t matrix_bytes = sizeof(dd_complex) * (size_t)nn;

#ifdef USE_NVTX
  nvtxRangePush("Double-double inversion");
#endif // USE_NVTX
  // The matrix, the inverse, the workspace of the triangular solves (one
  // column of n values for each team; the solve uses n teams) and the
  // pivots live on the device only.
  DeviceBuffer d_A_buf(matrix_bytes, device);
  DeviceBuffer d_Ainv_buf(matrix_bytes, device);
  DeviceBuffer d_work_buf(matrix_bytes, device);
  DeviceBuffer d_piv_buf(sizeof(long long) * (size_t)n, device);
  if (d_A_buf.ptr == nullptr || d_Ainv_buf.ptr == nullptr || d_work_buf.ptr == nullptr
      || d_piv_buf.ptr == nullptr) {
    throw DeviceError(
      "could not allocate " + gib_text(3.0 * matrix_bytes + sizeof(long long) * n)
      + " on device " + std::to_string(device) + " for the double-double matrix inversion"
    );
  }
  dd_complex *A = (dd_complex *)d_A_buf.ptr;
  dd_complex *Ainv = (dd_complex *)d_Ainv_buf.ptr;
  dd_complex *workspace = (dd_complex *)d_work_buf.ptr;
  long long *piv = (long long *)d_piv_buf.ptr;

  LaunchConfig config;
  config.threadsPivot = PANEL;
  config.block1D = MAX_THREADS_PER_BLOCK;
  config.blockInversion = MAX_THREADS_PER_BLOCK;
  config.block2D.x = PANEL;
  config.block2D.y = (MAX_THREADS_PER_BLOCK >= 1024) ? 16 : 8;

  t1 = omp_get_wtime();
  if (omp_target_memcpy(A, h_A, matrix_bytes, 0, 0, device, host) != 0) {
    throw DeviceError(
      "could not copy the matrix to device " + std::to_string(device)
      + " for the double-double matrix inversion"
    );
  }
#pragma omp target teams distribute parallel for is_device_ptr(piv) device(device)
  for (long long i = 0; i < n; ++i) piv[i] = i;

  for (long long kb = 0; kb < n - 1; kb += PANEL) {
    long long kend = std::min(kb + PANEL, n - 1);
    for (long long k = kb; k < kend; ++k) {
      lu_pivot_kernel_parallel(A, piv, k, n, config.threadsPivot, device);

      long long remaining_rows = n - ( k + 1);
      if (remaining_rows > 0) {
	int grid1D = (remaining_rows + config.block1D - 1) / config.block1D;
	dim3 grid2D = {
	  (int)((remaining_rows + config.block2D.x - 1) / config.block2D.x),
	  (int)((remaining_rows + config.block2D.y - 1) / config.block2D.y)
	};

	lu_scale_kernel(A, k, n, grid1D, config.block1D, device);
	lu_update_kernel(A, k, n, grid2D, config.block2D, device);
      }
    }
  }

  t2 = omp_get_wtime();
  // Singularity check on U (also covers U(n-1,n-1), which the pivot loop
  // above never visits). The inverse is computed only if U is regular.
  const long long zero_idx = first_zero_diagonal(A, n, device);
  if (zero_idx < n) {
    info = zero_idx + 1; // 1-based, as in LAPACK
  } else {
    int gridInversion = (int)n;
    solve_inverse_kernel_optimized(A, piv, Ainv, workspace, n, gridInversion, device);
    if (omp_target_memcpy(h_Ainv, Ainv, matrix_bytes, 0, 0, host, device) != 0) {
      throw DeviceError(
	"could not copy the inverse matrix from device " + std::to_string(device)
	+ " after the double-double matrix inversion"
      );
    }
  }
  t3 = omp_get_wtime();
#ifdef USE_NVTX
  nvtxRangePop();
#endif // USE_NVTX
  if (timings != nullptr) {
    timings[0] = t2 - t1;
    timings[1] = t3 - t2;
  }
  return info;
}
#endif // ENABLE_QUADS
