// Pack / unpack of the halo exchange of several GPU-resident 3-D variables of one grid in one
// kernel for up to kMaxVars variables (scale_comm_cartesC.F90, COMM_vars_multi and friends).
//
// The send and receive buffers are the device arrays dev_send/dev_recv(ld, slot) of the Fortran
// module: segment d (0-based direction W, E, S, N, SW, SE, NW, NE) of a buffer holds the strip of
// direction d ordered (k, i, j), from element off[d] to off[d+1]. reg[d] = (first i, first j of the
// sent strip, first i, first j of the halo, width in i), Fortran indices. A direction whose bit is
// set in sbits is exchanged with this process: the unpack reads it from the send buffer.
// The variables are full (KA, IA, JA) arrays (device addresses). The kernel is queued on the given
// stream (the OpenACC queue) without waiting; more than kMaxVars variables take one kernel for each
// group of kMaxVars (each variable has its own buffer column).

#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>

namespace {

constexpr int kMaxVars = 32;
constexpr int kNdir = 8;

struct MultiArgs {
  int nv, KA, IA, KS, nk, n, sbits;
  int off[kNdir + 1];
  int reg[kNdir][5];
  long long ld;
  double* send;
  const double* recv;
  double* v[kMaxVars];
  int slot[kMaxVars];  // 1-based buffer column
  int bits[kMaxVars];  // directions of the exchange of each variable
};

__device__ __forceinline__ bool locate(const MultiArgs& a, long long t, int& vv, int& p, int& d,
                                       int& k, int& r) {
  vv = int(t / a.n);
  p = int(t % a.n);
  d = 0;
#pragma unroll
  for (int dd = 1; dd < kNdir; ++dd)
    if (p >= a.off[dd]) d = dd;
  if (!((a.bits[vv] >> d) & 1)) return false;
  const int q = p - a.off[d];
  k = a.KS + q % a.nk;
  r = q / a.nk;
  return true;
}

__global__ void k_pack_multi(const MultiArgs a) {
  const long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x;
  if (t >= (long long)a.n * a.nv) return;
  int vv, p, d, k, r;
  if (!locate(a, t, vv, p, d, k, r)) return;
  const int ni = a.reg[d][4];
  const int i = a.reg[d][0] + r % ni, j = a.reg[d][1] + r / ni;
  a.send[(a.slot[vv] - 1) * a.ld + p] =
      a.v[vv][(k - 1) + (long long)a.KA * ((i - 1) + (long long)a.IA * (j - 1))];
}

__global__ void k_unpack_multi(const MultiArgs a) {
  const long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x;
  if (t >= (long long)a.n * a.nv) return;
  int vv, p, d, k, r;
  if (!locate(a, t, vv, p, d, k, r)) return;
  const int ni = a.reg[d][4];
  const int i = a.reg[d][2] + r % ni, j = a.reg[d][3] + r / ni;
  const long long b = (a.slot[vv] - 1) * a.ld + p;
  a.v[vv][(k - 1) + (long long)a.KA * ((i - 1) + (long long)a.IA * (j - 1))] =
      ((a.sbits >> d) & 1) ? a.send[b] : a.recv[b];
}

// Exchange only with this process: the sent strip straight into the halo (= pack, then unpack
// from the send buffer). The strips lie in the inner domain, so no thread overwrites a strip.
__global__ void k_copy_multi(const MultiArgs a) {
  const long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x;
  if (t >= (long long)a.n * a.nv) return;
  int vv, p, d, k, r;
  if (!locate(a, t, vv, p, d, k, r)) return;
  const int ni = a.reg[d][4];
  const int is = a.reg[d][0] + r % ni, js = a.reg[d][1] + r / ni;
  const int ih = a.reg[d][2] + r % ni, jh = a.reg[d][3] + r / ni;
  a.v[vv][(k - 1) + (long long)a.KA * ((ih - 1) + (long long)a.IA * (jh - 1))] =
      a.v[vv][(k - 1) + (long long)a.KA * ((is - 1) + (long long)a.IA * (js - 1))];
}

}  // namespace

// op 0: record an event on the stream after the pack kernel; 1: wait on the host until it has
// passed (COMM_post_multi: the work queued after the pack keeps running)
extern "C" void comm_dev_pack_event(int op, intptr_t stream) {
  static cudaEvent_t ev = nullptr;
  if (!ev && cudaEventCreateWithFlags(&ev, cudaEventDisableTiming) != cudaSuccess) {
    std::fprintf(stderr, "COMM_dev: cannot create the pack event\n");
    std::abort();
  }
  const cudaError_t err = op == 0 ? cudaEventRecord(ev, reinterpret_cast<cudaStream_t>(stream))
                                  : cudaEventSynchronize(ev);
  if (err != cudaSuccess) {
    std::fprintf(stderr, "COMM_dev: %s (%s:%d)\n", cudaGetErrorString(err), __FILE__, __LINE__);
    std::abort();
  }
}

// unpack = 0: pack, 1: unpack, 2: copy within the arrays (exchange only with this process). addr(nv): device addresses of the variables; slot, bits per
// variable; off(9) and reg(5,8) of the grid (Fortran order); send, recv: device buffers.
extern "C" void comm_dev_multi_cuda(int unpack, int nv, const intptr_t* addr, const int* slot,
                                    const int* bits, int KA, int IA, int KS, int nk, int n,
                                    int sbits, const int* off, const int* reg, double* send,
                                    double* recv, long long ld, intptr_t stream) {
  if (nv <= 0 || n <= 0) return;
  cudaStream_t s = reinterpret_cast<cudaStream_t>(stream);
  for (int m0 = 0; m0 < nv; m0 += kMaxVars) {  // variables m0 ... m0+a.nv-1
    MultiArgs a{};
    a.nv = nv - m0 < kMaxVars ? nv - m0 : kMaxVars;
    a.KA = KA; a.IA = IA; a.KS = KS; a.nk = nk; a.n = n; a.sbits = sbits;
    for (int d = 0; d <= kNdir; ++d) a.off[d] = off[d];
    for (int d = 0; d < kNdir; ++d)
      for (int c = 0; c < 5; ++c) a.reg[d][c] = reg[c + 5 * d];
    a.ld = ld; a.send = send; a.recv = recv;
    for (int m = 0; m < a.nv; ++m) {
      a.v[m] = reinterpret_cast<double*>(addr[m0 + m]);
      a.slot[m] = slot[m0 + m];
      a.bits[m] = bits[m0 + m];
    }
    const long long total = (long long)n * a.nv;
    const int th = 128;
    const unsigned blocks = unsigned((total + th - 1) / th);
    if (unpack == 2) {
      k_copy_multi<<<blocks, th, 0, s>>>(a);
    } else if (unpack) {
      k_unpack_multi<<<blocks, th, 0, s>>>(a);
    } else {
      k_pack_multi<<<blocks, th, 0, s>>>(a);
    }
  }
  cudaError_t err = cudaGetLastError();
  if (err != cudaSuccess) {
    std::fprintf(stderr, "COMM_dev: %s (%s:%d)\n", cudaGetErrorString(err), __FILE__, __LINE__);
    std::abort();
  }
}
