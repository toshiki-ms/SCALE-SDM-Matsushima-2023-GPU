// Checks of GPU-resident 3-D arrays in one kernel, for ATMOS_vars_check (mod_atmos_vars.F90) in the
// GPU build. OpenACC reductions make the host wait for their result even with async; here the
// results go to a pinned host buffer with an asynchronous copy on the given stream (the OpenACC
// queue); statistics_check_get waits for that copy only (a CUDA event after it), not for the
// work queued later, and returns them.
//
// - statistics: maximum and minimum over the inner domain with their location, as the loop of
//   STATISTICS_detail_3D (scale_statistics.F90): starting from (KS,IS,JS), a value replaces the
//   current one only when it is strictly larger (smaller), in the loop order j, i, k (k fastest).
//   Among equal values the first in that order wins, and a NaN at (KS,IS,JS) stays.
// - range: whether an array has a value that is not finite (x*0 /= 0) or outside [lo, hi] in the
//   inner domain, as VALCHECK.
// - maximum of one array over all its elements (Courant numbers).
// Two kernels: chunks of each array, then the chunks.

#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>

namespace {

#define STAT_CUDA_CHECK(call)                                                            \
  do {                                                                                   \
    cudaError_t err_ = (call);                                                           \
    if (err_ != cudaSuccess) {                                                           \
      std::fprintf(stderr, "STATISTICS_CUDA: %s (%s:%d)\n", cudaGetErrorString(err_),     \
                   __FILE__, __LINE__);                                                  \
      std::abort();                                                                      \
    }                                                                                    \
  } while (0)

constexpr int kMaxVars = 16;
constexpr int kThreads = 256;
constexpr int kOut = 4 * kMaxVars + kMaxVars + 1;

struct Args {
  int nstat, nrange, KA, IA, KS, IS, JS, nk, ni, nj;
  long long ncfl;
  const double* stat[kMaxVars];
  const double* range[kMaxVars];
  double lo[kMaxVars], hi[kMaxVars];
  const double* cfl;
  double* out;  // (4, nstat): max, its index, min, its index; (nrange): 1 if invalid; max of cfl
};

// a is better than b as the maximum (sign = 1) or the minimum (sign = -1)
__device__ __forceinline__ bool better(double av, long long al, double bv, long long bl, int sign) {
  const bool strict = sign > 0 ? (av > bv) : (av < bv);
  return strict || (av == bv && al < bl);
}

// element L (0-based, loop order) of the inner domain
__device__ __forceinline__ double inner(const Args& a, const double* x, long long L) {
  const int k = a.KS + int(L % a.nk);
  const long long r = L / a.nk;
  const int i = a.IS + int(r % a.ni), j = a.JS + int(r / a.ni);
  return x[(k - 1) + (long long)a.KA * ((i - 1) + (long long)a.IA * (j - 1))];
}

// Two stages: blocks (chunk, work) reduce a chunk of one array into part(4, chunk, work); then one
// block per work item reduces the chunks. Work items: the statistics arrays, the range arrays and
// the Courant-number array, in this order.
__global__ void k_check_part(const Args a, int nchunk, double* part) {
  __shared__ double sv[2][kThreads];
  __shared__ long long sl[2][kThreads];
  const int w = blockIdx.y, c = blockIdx.x, t = threadIdx.x;
  double* o = part + 4 * ((long long)w * nchunk + c);
  const long long ninner = (long long)a.nk * a.ni * a.nj;
  if (w < a.nstat + a.nrange) {
    const bool stat = w < a.nstat;
    const double* x = stat ? a.stat[w] : a.range[w - a.nstat];
    const long long chunk = (ninner + nchunk - 1) / nchunk;
    const long long L0 = c * chunk, L1 = min(ninner, L0 + chunk);
    if (stat) {
      const double x0 = inner(a, x, 0);  // the start of the Fortran loop
      double vmax = x0, vmin = x0;
      long long lmax = 0, lmin = 0;
      for (long long L = L0 + t; L < L1; L += blockDim.x) {  // increasing L: strict comparisons
        const double y = inner(a, x, L);
        if (y > vmax) { vmax = y; lmax = L; }
        if (y < vmin) { vmin = y; lmin = L; }
      }
      sv[0][t] = vmax; sl[0][t] = lmax; sv[1][t] = vmin; sl[1][t] = lmin;
      __syncthreads();
      for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (t < s) {
          const int u = t + s;
          if (better(sv[0][u], sl[0][u], sv[0][t], sl[0][t], 1)) { sv[0][t] = sv[0][u]; sl[0][t] = sl[0][u]; }
          if (better(sv[1][u], sl[1][u], sv[1][t], sl[1][t], -1)) { sv[1][t] = sv[1][u]; sl[1][t] = sl[1][u]; }
        }
        __syncthreads();
      }
      if (t == 0) { o[0] = sv[0][0]; o[1] = double(sl[0][0]); o[2] = sv[1][0]; o[3] = double(sl[1][0]); }
    } else {
      const int r = w - a.nstat;
      int bad = 0;
      for (long long L = L0 + t; L < L1; L += blockDim.x) {
        const double y = inner(a, x, L);
        if (y * 0.0 != 0.0 || y < a.lo[r] || y > a.hi[r]) bad = 1;
      }
      bad = __syncthreads_or(bad);
      if (t == 0) o[0] = bad ? 1.0 : 0.0;
    }
  } else {  // maximum of the Courant numbers (all elements)
    const long long chunk = (a.ncfl + nchunk - 1) / nchunk;
    const long long m0 = c * chunk, m1 = min(a.ncfl, m0 + chunk);
    double v = a.cfl[0];
    for (long long m = m0 + t; m < m1; m += blockDim.x) v = fmax(v, a.cfl[m]);
    sv[0][t] = v;
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
      if (t < s) sv[0][t] = fmax(sv[0][t], sv[0][t + s]);
      __syncthreads();
    }
    if (t == 0) o[0] = sv[0][0];
  }
}

__global__ void k_check_final(const Args a, int nchunk, const double* part) {
  const int w = blockIdx.x, t = threadIdx.x;
  const double* p = part + 4 * (long long)w * nchunk;
  if (t != 0) return;  // nchunk is small
  if (w < a.nstat) {
    double vmax = p[0], vmin = p[2];
    long long lmax = (long long)p[1], lmin = (long long)p[3];
    for (int c = 1; c < nchunk; ++c) {
      const double* q = p + 4 * c;
      if (better(q[0], (long long)q[1], vmax, lmax, 1)) { vmax = q[0]; lmax = (long long)q[1]; }
      if (better(q[2], (long long)q[3], vmin, lmin, -1)) { vmin = q[2]; lmin = (long long)q[3]; }
    }
    double* o = a.out + 4 * w;
    o[0] = vmax; o[1] = double(lmax); o[2] = vmin; o[3] = double(lmin);
  } else if (w < a.nstat + a.nrange) {
    double bad = 0.0;
    for (int c = 0; c < nchunk; ++c) bad = fmax(bad, p[4 * c]);
    a.out[4 * a.nstat + (w - a.nstat)] = bad;
  } else {
    double v = p[0];
    for (int c = 1; c < nchunk; ++c) v = fmax(v, p[4 * c]);
    a.out[4 * a.nstat + a.nrange] = v;
  }
}

double* g_dev = nullptr;
double* g_part = nullptr;  // partial results of k_check_part
constexpr int kMaxChunk = 64;
double* g_host = nullptr;  // pinned
int g_nout = 0;
cudaEvent_t g_done;        // recorded after the copy to g_host

}  // namespace

// stat_addr(nstat), range_addr(nrange): device addresses of (KA,IA,JA) arrays, with the bounds
// lo, hi of the range arrays; cfl_addr: device address of an array of ncfl elements (ncfl = 0: no
// maximum). Indices are Fortran (1-based). Queued on the stream without waiting.
extern "C" void statistics_check_cuda(int nstat, const intptr_t* stat_addr, int nrange,
                                      const intptr_t* range_addr, const double* lo,
                                      const double* hi, intptr_t cfl_addr, long long ncfl,
                                      int KA, int IA, int KS, int KE, int IS, int IE, int JS,
                                      int JE, intptr_t stream) {
  if (nstat > kMaxVars || nrange > kMaxVars) {
    std::fprintf(stderr, "STATISTICS_CUDA: %d / %d arrays exceed %d\n", nstat, nrange, kMaxVars);
    std::abort();
  }
  if (!g_dev) {
    STAT_CUDA_CHECK(cudaMalloc(&g_dev, sizeof(double) * kOut));
    STAT_CUDA_CHECK(cudaMalloc(&g_part, sizeof(double) * 4 * kMaxChunk * (2 * kMaxVars + 1)));
    STAT_CUDA_CHECK(cudaMallocHost(&g_host, sizeof(double) * kOut));
    STAT_CUDA_CHECK(cudaEventCreateWithFlags(&g_done, cudaEventDisableTiming));
  }
  Args a{};
  a.nstat = nstat; a.nrange = nrange;
  a.KA = KA; a.IA = IA; a.KS = KS; a.IS = IS; a.JS = JS;
  a.nk = KE - KS + 1; a.ni = IE - IS + 1; a.nj = JE - JS + 1;
  for (int m = 0; m < nstat; ++m) a.stat[m] = reinterpret_cast<const double*>(stat_addr[m]);
  for (int m = 0; m < nrange; ++m) {
    a.range[m] = reinterpret_cast<const double*>(range_addr[m]);
    a.lo[m] = lo[m];
    a.hi[m] = hi[m];
  }
  a.cfl = reinterpret_cast<const double*>(cfl_addr);
  a.ncfl = ncfl;
  a.out = g_dev;
  g_nout = 4 * nstat + nrange + 1;
  const int nwork = nstat + nrange + (ncfl > 0 ? 1 : 0);
  if (nwork == 0) return;
  const long long nmax = std::max((long long)a.nk * a.ni * a.nj, ncfl);
  const int nchunk = int(std::min<long long>(kMaxChunk, std::max<long long>(1, nmax / (4 * kThreads))));
  cudaStream_t s = reinterpret_cast<cudaStream_t>(stream);
  k_check_part<<<dim3(nchunk, nwork), kThreads, 0, s>>>(a, nchunk, g_part);
  k_check_final<<<nwork, 32, 0, s>>>(a, nchunk, g_part);
  STAT_CUDA_CHECK(cudaGetLastError());
  STAT_CUDA_CHECK(cudaMemcpyAsync(g_host, g_dev, sizeof(double) * g_nout, cudaMemcpyDeviceToHost, s));
  STAT_CUDA_CHECK(cudaEventRecord(g_done, s));
}

// out(4*nstat + nrange + 1) of the last statistics_check_cuda, in its layout. Waits until its
// result has arrived.
extern "C" void statistics_check_get(double* out) {
  STAT_CUDA_CHECK(cudaEventSynchronize(g_done));
  std::memcpy(out, g_host, sizeof(double) * g_nout);
}
