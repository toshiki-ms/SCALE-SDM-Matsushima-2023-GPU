// History data of arrays that live on the GPU, for FILE_HISTORY_Put and FILE_HISTORY_Write_OneVar
// (scale_file_history.F90) in the GPU build. A kernel takes the part of the array that the file
// holds, in the order of the file (i fastest, then j, then k), converts it to the stored type and
// writes it into pinned host memory; a CUDA event after the kernel on the given stream (the OpenACC
// queue) marks the data valid. The writer (the output worker of scale_file_netcdf.c, or the model
// for a file written at once) waits for the event (file_staged_t.ready) and returns the buffer to a
// pool (release), so that the model goes on without waiting for the GPU.
//
// The values are those of FILE_HISTORY_truncate_2D/3D without interpolation (and with the halo set
// to RMISS when fill is given), and for a time average the sum divided by the time as in
// FILE_HISTORY_Write_OneVar; the conversion to REAL4 rounds to nearest, as the file layers do.

#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <vector>

extern "C" {
#include "scale_file_staged.h"
}

namespace {

#define HIST_CUDA_CHECK(call)                                                            \
  do {                                                                                   \
    cudaError_t err_ = (call);                                                           \
    if (err_ != cudaSuccess) {                                                           \
      std::fprintf(stderr, "FILE_HISTORY_CUDA: %s (%s:%d)\n", cudaGetErrorString(err_),   \
                   __FILE__, __LINE__);                                                  \
      std::abort();                                                                      \
    }                                                                                    \
  } while (0)

constexpr int kTile = 32;

// file_staged_t first, so that the writer's pointer is the stage
struct Stage {
  file_staged_t pub;
  void* host = nullptr;  // pinned, mapped
  size_t cap = 0;
  cudaEvent_t ready_event = nullptr;
};

std::mutex pool_mutex;
std::vector<Stage*> pool;  // released stages

int stage_ready(file_staged_t* s) {
  const cudaError_t err = cudaEventSynchronize(reinterpret_cast<Stage*>(s)->ready_event);
  if (err != cudaSuccess) {
    std::fprintf(stderr, "FILE_HISTORY_CUDA: %s (history data)\n", cudaGetErrorString(err));
    return 1;
  }
  return 0;
}

void stage_release(file_staged_t* s) {
  std::lock_guard<std::mutex> lock(pool_mutex);
  pool.push_back(reinterpret_cast<Stage*>(s));
}

// a released stage of at least bytes (the smallest), or a new one
Stage* stage_acquire(size_t bytes) {
  {
    std::lock_guard<std::mutex> lock(pool_mutex);
    size_t best = pool.size();
    for (size_t n = 0; n < pool.size(); ++n)
      if (pool[n]->cap >= bytes && (best == pool.size() || pool[n]->cap < pool[best]->cap)) best = n;
    if (best < pool.size()) {
      Stage* s = pool[best];
      pool[best] = pool.back();
      pool.pop_back();
      return s;
    }
  }
  Stage* s = new Stage;
  s->cap = bytes > 0 ? bytes : 1;
  HIST_CUDA_CHECK(cudaHostAlloc(&s->host, s->cap, cudaHostAllocMapped));
  HIST_CUDA_CHECK(cudaEventCreateWithFlags(&s->ready_event, cudaEventDisableTiming));
  s->pub.data = s->host;
  s->pub.ready = stage_ready;
  s->pub.release = stage_release;
  return s;
}

struct Box {
  int ka, ia;          // leading dimensions of the source
  int k0, i0, j0;      // first element taken (0-based)
  int nk, ni, nj;      // elements taken
  int iw, ie0, ie1;    // set to rmiss: i < iw, ie0 <= i < ie1,
  int js, jn0, jn1;    //               j < js, jn0 <= j < jn1 (all 0 without fill)
};

// one (k, i) tile of row j through shared memory: read along k, write along i
template <typename T>
__global__ void k_stage(const double* __restrict__ src, Box b, double rmiss, double div, T* __restrict__ dst) {
  __shared__ double tile[kTile][kTile + 1];
  const int j = blockIdx.z;
  const int ib = blockIdx.x * kTile, kb = blockIdx.y * kTile;
  for (int r = threadIdx.y; r < kTile; r += blockDim.y) {
    const int i = ib + r, k = kb + threadIdx.x;
    if (i < b.ni && k < b.nk)
      tile[r][threadIdx.x] =
          src[int64_t(b.k0 + k) + int64_t(b.ka) * (int64_t(b.i0 + i) + int64_t(b.ia) * int64_t(b.j0 + j))];
  }
  __syncthreads();
  const bool fill_row = j < b.js || (j >= b.jn0 && j < b.jn1);
  for (int r = threadIdx.y; r < kTile; r += blockDim.y) {
    const int k = kb + r, i = ib + threadIdx.x;
    if (i < b.ni && k < b.nk) {
      double v = tile[threadIdx.x][r];
      if (div > 0.0 && v != rmiss) v = v / div;
      if (fill_row || i < b.iw || (i >= b.ie0 && i < b.ie1)) v = rmiss;
      dst[int64_t(i) + int64_t(b.ni) * (int64_t(j) + int64_t(b.nj) * int64_t(k))] = static_cast<T>(v);
    }
  }
}

}  // namespace

// The part of src (device address, ka x ia x ja) from (k0+1, i0+1, j0+1), nk x ni x nj elements, as
// the history file holds it, in precision prec (4: REAL4, 8: REAL8); fill: iw ie0 ie1 js jn0 jn1
// (0-based ranges of i and j set to rmiss, see Box); div > 0: the sums of a time average divided by
// div (rmiss kept). Returns the staged data, valid after the work queued on stream so far.
extern "C" file_staged_t* file_history_stage_c(const double* src, int ka, int ia, int k0, int nk, int i0,
                                               int ni, int j0, int nj, const int* fill, double rmiss,
                                               double div, int prec, intptr_t stream) {
  const cudaStream_t s = reinterpret_cast<cudaStream_t>(stream);
  const Box b{ka, ia, k0, i0, j0, nk, ni, nj, fill[0], fill[1], fill[2], fill[3], fill[4], fill[5]};
  const size_t n = size_t(nk) * size_t(ni) * size_t(nj);
  Stage* st = stage_acquire(n * size_t(prec));
  if (n > 0) {
    const dim3 grid((ni + kTile - 1) / kTile, (nk + kTile - 1) / kTile, nj), block(kTile, 8);
    void* dev = nullptr;
    HIST_CUDA_CHECK(cudaHostGetDevicePointer(&dev, st->host, 0));
    if (prec == 4)
      k_stage<float><<<grid, block, 0, s>>>(src, b, rmiss, div, static_cast<float*>(dev));
    else
      k_stage<double><<<grid, block, 0, s>>>(src, b, rmiss, div, static_cast<double*>(dev));
    HIST_CUDA_CHECK(cudaGetLastError());
  }
  HIST_CUDA_CHECK(cudaEventRecord(st->ready_event, s));
  return &st->pub;
}
