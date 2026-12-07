// CUDA C++ version of ATMOS_DIAGNOSTIC_get_phyd (scale_atmos_diagnostic.F90): hydrostatic pressure
// at the full and half levels by downward integration from the top, corrected by the column mean
// of the deviation from the pressure.
//
// One warp per column. The lanes copy the column (DENS, PRES, CZ, FZ) into shared memory with
// coalesced loads, lane 0 runs the recurrences in the order of the Fortran loops (the same
// operations, so the same results up to the contraction of multiply-adds by the compilers), and
// the lanes write the corrected columns. With one thread per column, as in the OpenACC loop, the
// neighbouring threads read memory KA elements apart.
//
// Arrays are device addresses of Fortran arrays; indices are Fortran (1-based). FZ and PHYDH have
// the lower bound 0. Launched on the given stream without waiting.

#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>

namespace {

constexpr int kWarps = 4;  // columns per block

__global__ void k_phyd(int KA, int KS, int KE, int IA, int IS, int IE, int JS, int JE, double GRAV,
                       double EPS, const double* __restrict__ DENS, const double* __restrict__ PRES,
                       const double* __restrict__ CZ, const double* __restrict__ FZ,
                       double* __restrict__ PHYD, double* __restrict__ PHYDH) {
  extern __shared__ double sh[];
  const int w = threadIdx.x / 32, lane = threadIdx.x % 32;
  const int ni = IE - IS + 1;
  const long long col = (long long)blockIdx.x * kWarps + w;
  if (col >= (long long)ni * (JE - JS + 1)) return;
  const int i = IS + int(col % ni), j = JS + int(col / ni);
  const long long c = (long long)KA * ((i - 1) + (long long)IA * (j - 1));            // (1,i,j) - 1
  const long long ch = (long long)(KA + 1) * ((i - 1) + (long long)IA * (j - 1));     // (0,i,j)
  // shared column buffers, 0-based by Fortran index k (FZ, PHYDH: k = 0..KA)
  double* d = sh + w * 6 * (KA + 1);
  double* p = d + (KA + 1);
  double* cz = p + (KA + 1);
  double* fz = cz + (KA + 1);
  double* ph = fz + (KA + 1);
  double* phh = ph + (KA + 1);
  for (int k = 1 + lane; k <= KA; k += 32) {
    d[k] = DENS[c + k - 1];
    p[k] = PRES[c + k - 1];
    cz[k] = CZ[c + k - 1];
  }
  for (int k = lane; k <= KA; k += 32) fz[k] = FZ[ch + k];
  __syncwarp();
  double diff = 0.0;
  if (lane == 0) {
    phh[KE] = p[KE] - d[KE] * GRAV * (fz[KE] - cz[KE]);
    for (int k = KE - 1; k >= KS - 1; --k) phh[k] = phh[k + 1] + d[k + 1] * GRAV * (fz[k + 1] - fz[k]);
    ph[KE] = p[KE];
    for (int k = KE - 1; k >= KS; --k) {
      ph[k] = ph[k + 1] + (d[k + 1] + d[k]) * GRAV * (cz[k + 1] - cz[k]) * 0.5;
      diff = diff + (p[k] - ph[k]) * (fz[k] - fz[k - 1]);
    }
    diff = diff / (fz[KE] - fz[KS - 1]);
    diff = fmax(diff, EPS - phh[KE]);
  }
  diff = __shfl_sync(0xffffffffu, diff, 0);
  __syncwarp();
  for (int k = KS - 1 + lane; k <= KE; k += 32) PHYDH[ch + k] = phh[k] + diff;
  for (int k = KS + lane; k <= KE; k += 32) PHYD[c + k - 1] = ph[k] + diff;
}

}  // namespace

extern "C" void atmos_diagnostic_get_phyd_cuda(int KA, int KS, int KE, int IA, int IS, int IE,
                                               int JS, int JE, double GRAV, double EPS,
                                               const double* DENS, const double* PRES,
                                               const double* CZ, const double* FZ, double* PHYD,
                                               double* PHYDH, intptr_t stream) {
  const long long ncol = (long long)(IE - IS + 1) * (JE - JS + 1);
  const size_t shmem = sizeof(double) * kWarps * 6 * (KA + 1);
  cudaStream_t s = reinterpret_cast<cudaStream_t>(stream);
  if (shmem > 48 * 1024) {
    static bool done = false;
    if (!done) {
      cudaFuncSetAttribute(k_phyd, cudaFuncAttributeMaxDynamicSharedMemorySize, int(shmem));
      done = true;
    }
  }
  k_phyd<<<unsigned((ncol + kWarps - 1) / kWarps), 32 * kWarps, shmem, s>>>(
      KA, KS, KE, IA, IS, IE, JS, JE, GRAV, EPS, DENS, PRES, CZ, FZ, PHYD, PHYDH);
  cudaError_t err = cudaGetLastError();
  if (err != cudaSuccess) {
    std::fprintf(stderr, "ATMOS_DIAGNOSTIC_get_phyd_cuda: %s\n", cudaGetErrorString(err));
    std::abort();
  }
}
