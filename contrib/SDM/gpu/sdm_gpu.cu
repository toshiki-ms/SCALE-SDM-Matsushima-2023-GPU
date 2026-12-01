// GPU (CUDA C) implementation of the super-droplet method in SCALE-RM.
// Data layout, step order and validation are described in DESIGN.md.
//
// Positions: every super-droplet (SD) stores the 0-based linear index of its cell in the
// full SDM grid array (k + KA*(i + IA*j), halo included) and its position relative to the
// lower corner of that cell in fixed-point units of 2^-21 cell, the same quantisation as
// QGRID in the CPU version. The cell is the one at the start of the step: motion changes
// only the relative position, which may then leave [0, 2^21); the cell is updated when the
// SDs are sorted at the end of the step (as in the CPU version, where idx is updated in
// sdm_boundary).
//
// Grid fields: the interface takes device addresses of full SDM-grid arrays (Fortran order,
// passed with OpenACC host_data use_device), except where a function says otherwise. The device
// work is queued on the stream of the OpenACC queue (sdm_gpu_set_stream) and the functions return
// without waiting, so the OpenACC code before and after is ordered with it on the device. Only the
// functions that hand values to the host (output, check mode, totals, the MPI exchange) wait.
//
// SD count: S.num is an upper bound kept on the host; the SDs that are alive are [0, *S.nlive)
// (device scalar, set by every sort). SDs that left the domain or merged stay behind as empty
// entries (n = 0) until the host next needs the count (output or MPI exchange).

#include <cub/device/device_partition.cuh>
#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_scan.cuh>
#include <cub/device/device_select.cuh>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/discard_iterator.h>
#include <cuda_runtime.h>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <thread>
#include <vector>

#include <sched.h>

namespace {

constexpr int kShiftBits = 21;
constexpr int64_t kQG = int64_t(1) << kShiftBits;  // fixed-point units per cell

// The position of an SD in its cell: the fractions in z, x, y (each in [0, 2^21)) in one 64-bit word
// (half the bytes of three 32-bit arrays in every sort).
constexpr uint64_t kFracMask = (uint64_t(1) << kShiftBits) - 1;
__host__ __device__ inline uint64_t pack_pos(int fz, int fx, int fy) {
  return uint64_t(fz) | uint64_t(fx) << kShiftBits | uint64_t(fy) << (2 * kShiftBits);
}
__host__ __device__ inline int pos_z(uint64_t p) { return int(p & kFracMask); }
__host__ __device__ inline int pos_x(uint64_t p) { return int((p >> kShiftBits) & kFracMask); }
__host__ __device__ inline int pos_y(uint64_t p) { return int(p >> (2 * kShiftBits)); }
constexpr float kInvalid = -2147483648.0f;          // empty slot marker of the CPU version

#define SDM_CUDA_CHECK(call)                                                        \
  do {                                                                              \
    cudaError_t err_ = (call);                                                      \
    if (err_ != cudaSuccess) {                                                      \
      std::fprintf(stderr, "SDM_GPU: %s (%s:%d)\n", cudaGetErrorString(err_),       \
                   __FILE__, __LINE__);                                             \
      std::abort();                                                                 \
    }                                                                               \
  } while (0)

// Index ranges of the SDM grid (Fortran, 1-based) and helpers for the full linear index.
struct Grid {
  int KA, KS, KE, IA, IS, IE, JA, JS, JE;
  __host__ __device__ int64_t size() const { return int64_t(KA) * IA * JA; }
  __host__ __device__ int64_t lin(int64_t k0, int64_t i0, int64_t j0) const {
    return k0 + KA * (i0 + IA * j0);
  }
};

// Grid fields needed by the motion step, scaled to fixed-point displacement per time step.
// Per face (at the index of the cell above, east, north of it) the velocity and its two derivatives
// in one 16-byte entry (the fourth float is 0): one load per face in the interpolation.
struct MotionFields {
  float4 *z;                     // w, dw/dx (times DX/DZ), dw/dy (times DY/DZ) at z faces
  float4 *x;                     // u, du/dy, du/dz at x faces
  float4 *y;                     // v, dv/dx, dv/dz at y faces
  float *vt;                     // terminal-velocity coefficients, kVtCoefs per cell
  const unsigned long long* kij; // per cell: k | i << 16 | j << 40 (k_motion: a load, not two divisions)
};
constexpr int kVtCoefs = 8;

struct State {
  bool ready = false;
  Grid g{};
  int cap = 0;    // SD capacity of the device arrays
  int slots = 0;  // SD slots of the CPU arrays (sdm_gpu_store_blocks clears the unused ones)
  bool check = false;  // keep the source of every SD (src)
  int num = 0;   // SDs held on the device (upper bound; the live ones are [0, *nlive))
  int32_t *nlive = nullptr;      // device scalar: number of live SDs (sorted to the front)
  cudaStream_t stream = 0;       // stream of the OpenACC queue (sdm_gpu_set_stream)
  // SD attributes
  int32_t *cell = nullptr;
  uint64_t *pos = nullptr;       // fractions in the cell (pack_pos)
  int64_t *n = nullptr;
  float *r = nullptr, *asl = nullptr;
  // tracking numbers (SDM_FLAG_tracking; nullptr when off): sdtrackid%id, %irank, %prank
  int32_t *tid = nullptr, *tir = nullptr, *tpr = nullptr;
  std::vector<int> store_slot;   // CPU slot (0-based) of every device SD in the last store_blocks
  float *r_old = nullptr;        // radius before the last condensation step (sdm_gpu_condensation swaps it with r)
  int32_t *cell_new = nullptr;   // cells after the motion of the step (valid while cells_moved)
  bool cells_moved = false;      // sdm_gpu_motion ran since the last boundary step
  bool motion_keys = false;      // key_in holds the sort keys written by k_motion (no sort since)
  bool motion_key_flags = false; // those keys carry kMovedBit (sort_moved)
  bool wrap_x = false, wrap_y = false;  // the wraps of the last sdm_gpu_motion
  int32_t *src = nullptr;        // check mode only (else nullptr, not moved): slot in src_index/src_block of each SD
  // sorting work
  int32_t *key_tmp = nullptr, *perm = nullptr, *perm_tmp = nullptr;
  int iota_n = 0;                // perm_tmp[0:iota_n) holds 0, 1, ... (sort values, not modified by cub)
  // sort from the previous order (sort_moved): valid while cell_start describes the current SD order
  bool order_known = false;
  int32_t *msum = nullptr;       // work (max(capacity, nkeys) + 1): flagged places before the key starts (sort_moved), upper-face list (exchange)
  int32_t *mstart = nullptr;     // start of every key in the sorted movers (nkeys + 1)
  int32_t *start_new = nullptr;  // counts per key, then the new cell_start (nkeys + 1)
  int32_t *stay = nullptr, *lower = nullptr;  // per key: SDs that keep it; movers from smaller indices
  int32_t *h_nm = nullptr;       // numbers read on the host (pinned, 2)
  // exchange with other processes (exchange): only the SDs of the cells next to the faces can leave
  int32_t *cand = nullptr;       // candidates to leave, in their order
  int32_t *edge_off = nullptr;   // SDs per edge cell, then their offsets in cand
  unsigned *far = nullptr;       // SDs that crossed a face from a cell not next to it (error)
  int32_t *cell_start = nullptr;  // per sort key (size+1)
  void *cub_tmp = nullptr;
  size_t cub_bytes = 0;
  void *alt[12] = {};            // second buffers of the attributes (permute_all)
  // condensation outputs per cell
  double *rhow_old = nullptr, *rhow_new = nullptr;
  double *ivolume = nullptr;     // inverse cell volume (copy, sdm_gpu_set_grid)
  // coalescence
  float *ecoll = nullptr;        // collision efficiency table ecoll_t(22,0:16), Fortran order
  int32_t *pair = nullptr;       // random permutation of the SDs within each cell (local index)
  unsigned long long *events = nullptr;  // number of pairs that coalesced (diagnostic)
  int32_t *coal_flag = nullptr;  // per cell: coalescence this step (k_coal_flags)
  int32_t *coal_cells = nullptr; // the flagged cells, in order
  int32_t *coal_n = nullptr;     // their number (device scalar)
  uint32_t seed = 0;             // Philox key
  uint32_t coal_step = 0;        // Philox key: coalescence call counter
  uint32_t rank = 0;             // Philox counter word: MPI rank
  bool sorted = false;           // SDs sorted by cell and cell_start valid
  // boundary exchange
  int32_t *key_in = nullptr;     // sort keys (work)
  int32_t *sel = nullptr;        // selected SD indices (work)
  int32_t *nsel = nullptr;       // number of selected SDs (device, 2: the two faces of the exchange)
  void *pack_send = nullptr, *pack_recv = nullptr;  // packed SDs (device)
  int send_cap = 0, recv_cap = 0;  // capacity of the pack buffers (SDs)
  bool key_flags = false;        // the keys of this boundary step carry kMovedBit (sort_moved)
  double *prec = nullptr;        // precipitation per column (device, IA*JA)
  double *iarea = nullptr;       // inverse column area (device, IA*JA)
  // grid work
  MotionFields mf{};
  // check mode: origin of every device SD in the CPU block layout
  std::vector<int> src_index;    // 0-based index in the CPU SD arrays
  std::vector<int> src_block;    // 0-based CPU block
  std::vector<int64_t> blk_z0, blk_x0, blk_y0;  // block-centre origin, fixed-point units
  // SD history (sdm_gpu_history_sds)
  int32_t *hist_blk = nullptr;   // ksba, isba, jsba of the CPU blocks (3 * hist_nb)
  int hist_nb = 0;
  void *hist_stage = nullptr;    // output chunk on the device (kHistChunk SDs)
};
State S;

// ---------------------------------------------------------------------------------------------
// Terminal velocity (Beard 1976), as sdm_getvz_fac in sdm_motion.f90.

constexpr float kT0 = 273.15f;
constexpr float kGrav = 9.80665E+2f;     // [cm/s^2]
constexpr float kRhow = 1.0f;            // [g/cm^3]
constexpr float kLb4l = 6.62E-6f;
constexpr float kPb4l = 1013.25f;
constexpr float kTb4l = 293.15f;
constexpr float kVisb4l = 1.818E-4f;
constexpr float kUm2cm = 1.E-4f;
constexpr float kCm2m = 1.E-2f;
constexpr float kPa2hpa = 1.E-2f;
constexpr float kKgm2gcm = 1.E-3f;

__device__ __constant__ float kVzB[7] = {-0.318657E+1f, 0.9926960f,    -0.153193E-2f,
                                         -0.987059E-3f, -0.578878e-3f, 0.855176E-4f,
                                         -0.327815E-5f};
__device__ __constant__ float kVzC[6] = {-0.500015E+1f, 0.523778E+1f, -0.204914E+1f,
                                         0.47529400f,   -0.542819E-1f, 0.238449E-2f};

// Per-cell coefficients: [0] c_small, [1] t1_small, [2] c_mid, [3] t1_mid, [4] t2_mid,
// [5] c_large, [6] npp_large, [7] t2_large.
__global__ void k_vterm_coefs(int64_t ncell, const double* __restrict__ dens,
                              const double* __restrict__ temp, const double* __restrict__ pres,
                              float* __restrict__ coef) {
  int64_t c = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (c >= ncell) return;
  const float two_um2cm = 2.0f * kUm2cm;
  float sd_rd = float(dens[c] * double(kKgm2gcm));
  float gxdrow = kGrav * (kRhow - sd_rd);
  float sd_p = float(pres[c] * double(kPa2hpa));
  float sd_t = float(temp[c]);
  float tdeg = sd_t - kT0;
  float visco = (tdeg >= 0) ? (1.7180f + 4.9E-3f * tdeg) * 1.E-4f
                            : (1.7180f + 4.9E-3f * tdeg - 1.2E-5f * tdeg * tdeg) * 1.E-4f;
  float mfp = kLb4l * (visco / kVisb4l) * (kPb4l / sd_p) * sqrtf(sd_t / kTb4l);
  float* o = coef + c * kVtCoefs;
  // small cloud droplets
  o[0] = gxdrow / (18.0f * visco) * (two_um2cm * two_um2cm) * kCm2m;
  o[1] = mfp / two_um2cm;
  // large cloud droplets and small raindrops
  o[2] = sd_rd * (4.0f * gxdrow) / (3.0f * visco * visco) * (two_um2cm * two_um2cm * two_um2cm);
  o[3] = mfp / two_um2cm;
  o[4] = visco / sd_rd / two_um2cm * kCm2m;
  // raindrops
  float tau = 1.0f - sd_t / 647.0960f;
  float sigma = 0.2358f * expf(1.2560f * logf(tau)) * (1.0f - 0.6250f * tau);
  if (sd_t < 267.5f) {
    tau = tanhf((sd_t - 243.9f) / 35.35f);
    sigma = sigma - 2.854E-3f * tau + 1.666E-3f;
  }
  sigma = sigma * 1.E+3f;
  float npp = (sd_rd * sd_rd) * (sigma * sigma * sigma) /
              (gxdrow * visco * visco * visco * visco);
  o[5] = (4.0f * gxdrow) / (3.0f * sigma) * (two_um2cm * two_um2cm);
  o[6] = expf(logf(npp) / 6.0f);
  o[7] = visco / sd_rd / two_um2cm * kCm2m;
}

__device__ inline float terminal_displacement(const float* __restrict__ o, float r, float fac) {
  // small cloud droplets: r is the radius in um, used directly as the scaled diameter
  float vz = o[0] * (r + 2.510f * o[1]) * r * fac;
  float dia_cm = 2.0f * r * kUm2cm;
  if (dia_cm > 1.07E-1f) {
    float dia = fminf(r, 0.7f / (2.0f * kUm2cm));
    float npp = o[6];
    float x = logf(o[5] * dia * dia * npp);
    float y = x * kVzC[5] + kVzC[4];
    y = x * y + kVzC[3];
    y = x * y + kVzC[2];
    y = x * y + kVzC[1];
    y = x * y + kVzC[0];
    vz = o[7] * (npp * expf(y)) / dia * fac;
  } else if (dia_cm > 1.9E-3f) {
    float idia = 1.0f / r;
    float csc = 1.0f + 2.510f * o[3] * idia;
    float x = logf(o[2] * r * r * r);
    float y = x * kVzB[6] + kVzB[5];
    y = x * y + kVzB[4];
    y = x * y + kVzB[3];
    y = x * y + kVzB[2];
    y = x * y + kVzB[1];
    y = x * y + kVzB[0];
    vz = o[4] * (csc * expf(y)) * idia * fac;
  }
  return vz;
}

// ---------------------------------------------------------------------------------------------
// Motion: second-order conservative velocity interpolation with RK2, as
// particle_advection_cgrid_dci2_rk2_rp_b1 in sdm_motion.f90.

// Face velocities and their derivatives (get_velocity, get_derivative_of_velocity).
struct MotionInputs {
  const double *vz, *vx, *vy, *vz_dx, *vz_dy, *vx_dy, *vx_dz, *vy_dx, *vy_dz;
};

__global__ void k_scale_fields(int64_t ncell, MotionInputs f, double dt, double dz, double dx,
                               double dy, MotionFields mf) {
  int64_t c = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (c >= ncell) return;
  const double qg = double(kQG);
  mf.z[c] = make_float4(float(f.vz[c] / dz * dt * qg), float(f.vz_dx[c] * dx / dz * dt * qg),
                        float(f.vz_dy[c] * dy / dz * dt * qg), 0.0f);
  mf.x[c] = make_float4(float(f.vx[c] / dx * dt * qg), float(f.vx_dy[c] * dy / dx * dt * qg),
                        float(f.vx_dz[c] * dz / dx * dt * qg), 0.0f);
  mf.y[c] = make_float4(float(f.vy[c] / dy * dt * qg), float(f.vy_dx[c] * dx / dy * dt * qg),
                        float(f.vy_dz[c] * dz / dy * dt * qg), 0.0f);
}

// Floor division by the cell size for fixed-point coordinates (arithmetic shift).
__device__ inline int64_t cell_of(int64_t q) { return q >> kShiftBits; }

// Sort key of an SD in cell c (KA-fastest full-array index) with multiplicity ns: the interior cell;
// ncell + column below the bottom (precipitation); ncell + IA*JA for removed SDs (above the top or
// merged).
// For sort_moved the key carries in its sign bit whether it differs from the key of the last sort
// (the keys are below 2^31); without sort_moved (a full sort) the bit is not set.
constexpr int32_t kMovedBit = INT32_MIN;
__device__ __forceinline__ int32_t key_moved(int32_t kk, bool moved) { return moved ? (kk | kMovedBit) : kk; }

__device__ __forceinline__ int32_t sort_key(const Grid& g, int64_t c, int64_t ns) {
  const int64_t nc = g.size(), ncol = int64_t(g.IA) * g.JA;
  const int64_t k = c % g.KA, t = c / g.KA;
  if (ns <= 0 || k > g.KE - 1) return int32_t(nc + ncol);
  if (k < g.KS - 1) return int32_t(nc + t);  // t = i + IA*j
  return int32_t(c);
}
__device__ inline float frac_of(int64_t q) {
  return float(q & (kQG - 1)) * (1.0f / float(kQG));
}

// Displacement (fixed-point units per step) at position (qz, qx, qy).
__device__ inline void interpolate(const Grid& g, const MotionFields& mf, int64_t qz, int64_t qx,
                                   int64_t qy, float& dz, float& dx, float& dy) {
  int64_t k = cell_of(qz), i = cell_of(qx), j = cell_of(qy);
  float sz = frac_of(qz), sx = frac_of(qx), sy = frac_of(qy);
  int64_t c = g.lin(k, i, j);
  int64_t cz = c - 1;              // lower z face of the cell
  int64_t cx = c - g.KA;           // west x face
  int64_t cy = c - int64_t(g.KA) * g.IA;  // south y face

  const float4 x0 = mf.x[cx], x1 = mf.x[c], y0 = mf.y[cy], y1 = mf.y[c], z0 = mf.z[cz], z1 = mf.z[c];
  float velx0 = x0.x, velx1 = x1.x, velx_dy0 = x0.y, velx_dy1 = x1.y, velx_dz0 = x0.z, velx_dz1 = x1.z;
  float vely0 = y0.x, vely1 = y1.x, vely_dx0 = y0.y, vely_dx1 = y1.y, vely_dz0 = y0.z, vely_dz1 = y1.z;
  float velz0 = z0.x, velz1 = z1.x, velz_dx0 = z0.y, velz_dx1 = z1.y, velz_dy0 = z0.z, velz_dy1 = z1.z;

  float c1 = ((vely_dx1 - vely_dx0) + (velz_dx1 - velz_dx0)) * 0.5f;
  float vxc0 = velx0 + velx_dy0 * (sy - 0.5f) + velx_dz0 * (sz - 0.5f);
  float vxc1 = velx1 + velx_dy1 * (sy - 0.5f) + velx_dz1 * (sz - 0.5f);
  dx = (1.0f - sx) * c1 * sx + (1.0f - sx) * vxc0 + sx * vxc1;

  float c2 = ((velx_dy1 - velx_dy0) + (velz_dy1 - velz_dy0)) * 0.5f;
  float vyc0 = vely0 + vely_dx0 * (sx - 0.5f) + vely_dz0 * (sz - 0.5f);
  float vyc1 = vely1 + vely_dx1 * (sx - 0.5f) + vely_dz1 * (sz - 0.5f);
  dy = (1.0f - sy) * c2 * sy + (1.0f - sy) * vyc0 + sy * vyc1;

  float c3 = ((velx_dz1 - velx_dz0) + (vely_dz1 - vely_dz0)) * 0.5f;
  float vzc0 = velz0 + velz_dx0 * (sx - 0.5f) + velz_dy0 * (sy - 0.5f);
  float vzc1 = velz1 + velz_dx1 * (sx - 0.5f) + velz_dy1 * (sy - 0.5f);
  dz = (1.0f - sz) * c3 * sz + (1.0f - sz) * vzc0 + sz * vzc1;
}

// vt_coef (k_vterm_coefs; nullptr: no terminal velocity), r and vt_fac give the terminal
// displacement of the SD. Ends with the boundary step of the positions: the new cell (cell_new;
// cell keeps the cell before the step for the condensation and coalescence) and the fraction in
// [0, 2^21), the periodic wrap in the directions in which the process is its own neighbour
// (wrap_x, wrap_y), and, with far, the count of the SDs that left the interior across a lateral face
// from a cell not next to it (the exchange looks for leaving SDs in the cells next to the faces
// only). The live SDs have n > 0. Behind them cell_new copies cell.
// Also writes the sort key of every SD as the boundary step would (k_boundary_local, k_normalize_keys):
// the key of the new cell with n > 0 (k_coalescence rewrites the keys of the SDs it removes), with
// flags kMovedBit where it differs from the cell of the last sort; behind the live SDs the key of the
// removed SDs, moved before old_removed (the precipitation columns of the last sort).
// Held to 40 registers (6 blocks of 256 threads per SM; a few spilled): 1.80 ms in the SCMS case, 1.92 ms
// with 48 registers.
__global__ void __launch_bounds__(256, 6)
k_motion(Grid g, MotionFields mf, int num, const int32_t* __restrict__ nlive,
                         const int32_t* __restrict__ cell, uint64_t* __restrict__ pos,
                         const float* __restrict__ r, const float* __restrict__ vt_coef,
                         float vt_fac, int32_t* __restrict__ cell_new, bool wrap_x, bool wrap_y,
                         unsigned* __restrict__ far, int32_t* __restrict__ key,
                         const int32_t* __restrict__ old_removed, bool flags) {
  int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s >= num) return;
  if (s >= *nlive) {
    cell_new[s] = cell[s];
    key[s] = key_moved(int32_t(g.size() + int64_t(g.IA) * g.JA), flags && s < *old_removed);
    return;
  }
  const int c = cell[s];
  const unsigned long long kij = mf.kij[c];
  const int k = int(kij & 0xffff), i = int((kij >> 16) & 0xffffff), j = int(kij >> 40);
  const uint64_t p0 = pos[s];
  int64_t qz = int64_t(k) * kQG + pos_z(p0), qx = int64_t(i) * kQG + pos_x(p0), qy = int64_t(j) * kQG + pos_y(p0);
  const float vt = vt_coef ? terminal_displacement(vt_coef + int64_t(c) * kVtCoefs, r[s], vt_fac) : 0.0f;

  float dz, dx, dy;
  interpolate(g, mf, qz, qx, qy, dz, dx, dy);
  // vt is rounded on its own, as when it was read from memory: the subtraction must not be merged
  // with its last multiplication into a multiply-add
  int64_t mz = qz + int64_t(roundf(__fsub_rn(dz, vt) * 0.5f));
  int64_t mx = qx + int64_t(roundf(dx * 0.5f));
  int64_t my = qy + int64_t(roundf(dy * 0.5f));
  interpolate(g, mf, mz, mx, my, dz, dx, dy);
  qz += int64_t(roundf(__fsub_rn(dz, vt)));
  qx += int64_t(roundf(dx));
  qy += int64_t(roundf(dy));

  // in 32 bits: the positions in the full array are below 2^28 (the shift and the mask keep their
  // meaning for negative values); the new cell from the old one and the change of the indices
  const int q32z = int(qz), q32x = int(qx), q32y = int(qy);
  const int kn = q32z >> kShiftBits, in = q32x >> kShiftBits, jn = q32y >> kShiftBits;
  pos[s] = pack_pos(q32z & int(kQG - 1), q32x & int(kQG - 1), q32y & int(kQG - 1));
  const bool outx = in < g.IS - 1 || in > g.IE - 1, outy = jn < g.JS - 1 || jn > g.JE - 1;
  if (far && ((outx && i != g.IS - 1 && i != g.IE - 1) || (outy && j != g.JS - 1 && j != g.JE - 1)))
    atomicAdd(far, 1u);
  int di = in - i, dj = jn - j;
  if (wrap_x && outx) di += in < g.IS - 1 ? g.IE - g.IS + 1 : -(g.IE - g.IS + 1);
  if (wrap_y && outy) dj += jn < g.JS - 1 ? g.JE - g.JS + 1 : -(g.JE - g.JS + 1);
  const int cn = c + (kn - k) + g.KA * (di + g.IA * dj);  // = lin(kn, i + di, j + dj)
  cell_new[s] = cn;
  // sort_key(g, cn, n > 0): kn is the vertical index of cn
  int32_t kk = cn;
  if (kn > g.KE - 1) kk = int32_t(g.size() + int64_t(g.IA) * g.JA);
  else if (kn < g.KS - 1) kk = int32_t(g.size() + cn / g.KA);
  key[s] = key_moved(kk, flags && kk != c);
}

// ---------------------------------------------------------------------------------------------
// Sorting by cell (stable radix sort of the cell index, then gather of every attribute).

__global__ void k_iota(int num, int32_t* __restrict__ v) {
  int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s < num) v[s] = s;
}

// All SD attributes permuted in one kernel: thread s reads perm[s] once and moves every attribute.
constexpr int kMaxAttr = 12;
struct PermArgs {
  int na;
  const void* in[kMaxAttr];
  void* out[kMaxAttr];
  int size[kMaxAttr];  // 4 or 8 bytes
};

__global__ void k_gather_all(int num, const int32_t* __restrict__ perm, const PermArgs t) {
  const int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s >= num) return;
  const int p = perm[s];
  for (int m = 0; m < t.na; ++m) {
    if (t.size[m] == 8) {
      static_cast<int64_t*>(t.out[m])[s] = static_cast<const int64_t*>(t.in[m])[p];
    } else {
      static_cast<int32_t*>(t.out[m])[s] = static_cast<const int32_t*>(t.in[m])[p];
    }
  }
}

// Start offsets of the keys 0..nkeys in the sorted keys: start[c] = first s with key[s] >= c (the
// exclusive sum of the key counts). Thread s writes the keys between key[s-1] and key[s].
__global__ void k_cell_start(int num, int64_t nkeys, const int32_t* __restrict__ key,
                             int32_t* __restrict__ start) {
  const int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s > num) return;
  const int64_t prev = s == 0 ? -1 : key[s - 1];
  const int64_t cur = s == num ? nkeys : (int64_t(key[s]) < nkeys ? int64_t(key[s]) : nkeys);
  for (int64_t c = prev + 1; c <= cur; ++c) start[c] = s;
}

// The same starts as k_cell_start, one thread per key by binary search: for a few sorted keys
// (the movers of sort_moved) the keys between two entries are many, and one thread of
// k_cell_start would write them all.
__global__ void k_key_starts(int num, int64_t nkeys, const int32_t* __restrict__ key,
                             int32_t* __restrict__ start) {
  const int64_t c = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (c > nkeys) return;
  int lo = 0, hi = num;  // the first s with min(key[s], nkeys) >= c
  while (lo < hi) {
    const int mid = (lo + hi) >> 1;
    if ((int64_t(key[mid]) < nkeys ? int64_t(key[mid]) : nkeys) < c) lo = mid + 1;
    else hi = mid;
  }
  start[c] = lo;
}

// Sort from the previous order (sort_moved). The SDs are sorted by their old keys, whose segments
// are os (cell_start of the last sort), and only a few change their key (movers, kMovedBit in the key). The
// stable sort by the new key puts, for every key c, first the movers into c from smaller indices
// (lower), then the SDs that keep c (stayers, in their order), then the movers from larger indices.
// The movers alone are sorted by key (stable); ms are the starts of the keys among them.

__global__ void k_mover_keys(int nm, const int32_t* __restrict__ idx, const int32_t* __restrict__ key,
                             int32_t* __restrict__ mkey) {
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j < nm) mkey[j] = key[idx[j]] & ~kMovedBit;
}

// The number of flagged places before place p, from the movers sel[0, nm) (the flagged places
// below num, in increasing order) and the places from num on (all flagged).
__device__ __forceinline__ int movers_before(const int32_t* __restrict__ sel, int nm, int num, int64_t p) {
  int lo = 0, hi = nm;
  while (lo < hi) {
    const int mid = (lo + hi) >> 1;
    if (sel[mid] < p) lo = mid + 1; else hi = mid;
  }
  return lo + int(p > num ? p - num : 0);
}

// mos[c] = flagged places before the old segment start os[c], c in [0, nkeys]
__global__ void k_movers_before_keys(int64_t nkeys, const int32_t* __restrict__ os,
                                     const int32_t* __restrict__ sel, int nm, int num,
                                     int32_t* __restrict__ mos) {
  const int64_t c = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (c <= nkeys) mos[c] = movers_before(sel, nm, num, os[c]);
}

// mw[w] = flagged places before place 32 w (the first place of warp w of k_place_stayers)
__global__ void k_movers_before_warps(int nwarp, const int32_t* __restrict__ sel, int nm, int num,
                                      int32_t* __restrict__ mw) {
  const int w = blockIdx.x * blockDim.x + threadIdx.x;
  if (w < nwarp) mw[w] = movers_before(sel, nm, num, int64_t(w) * 32);
}

// Per key c: stayers (old segment minus the movers out of it; mos from k_movers_before_keys),
// the new count, and lower = 0 (set by k_lower).
__global__ void k_key_counts(int64_t nkeys, const int32_t* __restrict__ os,
                             const int32_t* __restrict__ mos, const int32_t* __restrict__ ms,
                             int32_t* __restrict__ stay, int32_t* __restrict__ count,
                             int32_t* __restrict__ lower) {
  const int64_t c = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (c > nkeys) return;
  if (c == nkeys) { count[c] = 0; return; }
  const int keep = (os[c + 1] - os[c]) - (mos[c + 1] - mos[c]);
  stay[c] = keep;
  count[c] = keep + (ms[c + 1] - ms[c]);
  lower[c] = 0;
}

// lower[c]: movers into c with an index below its old segment (the last of them writes it).
__global__ void k_lower(int nm, const int32_t* __restrict__ mkey, const int32_t* __restrict__ midx,
                        const int32_t* __restrict__ os, const int32_t* __restrict__ ms,
                        int32_t* __restrict__ lower) {
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= nm) return;
  const int c = mkey[j];
  if (midx[j] < os[c] && (j + 1 == ms[c + 1] || midx[j + 1] >= os[c])) lower[c] = j + 1 - ms[c];
}

// Every attribute of the stayers to its new place: after the lower movers of its key, at its rank
// among the stayers of its old segment. The flagged places before s: those before its warp (mw)
// and those of the warp below it (blocks of whole warps). The first attribute is the cell, which is
// the key for an interior key (below nc): it is read only for the other keys.
__global__ void k_place_stayers(int num, int64_t nc, const int32_t* __restrict__ key, const int32_t* __restrict__ mw,
                                const int32_t* __restrict__ mos, const int32_t* __restrict__ os,
                                const int32_t* __restrict__ start, const int32_t* __restrict__ lower,
                                const PermArgs t) {
  const int s = blockIdx.x * blockDim.x + threadIdx.x;
  const int32_t v = s < num ? key[s] : 0;
  const bool mv = v < 0;  // kMovedBit
  const unsigned below = __ballot_sync(0xffffffffu, mv) & ((1u << (threadIdx.x & 31)) - 1u);
  if (s >= num || mv) return;
  const int c = v;
  const int before = mw[s >> 5] + __popc(below);
  const int pos = start[c] + lower[c] + (s - os[c]) - (before - mos[c]);
  static_cast<int32_t*>(t.out[0])[pos] = c < nc ? c : static_cast<const int32_t*>(t.in[0])[s];
  for (int m = 1; m < t.na; ++m) {
    if (t.size[m] == 8) {
      static_cast<int64_t*>(t.out[m])[pos] = static_cast<const int64_t*>(t.in[m])[s];
    } else {
      static_cast<int32_t*>(t.out[m])[pos] = static_cast<const int32_t*>(t.in[m])[s];
    }
  }
}

// Every attribute of the movers to its new place: lower ones before the stayers, the rest after.
__global__ void k_place_movers(int nm, const int32_t* __restrict__ mkey, const int32_t* __restrict__ midx,
                               const int32_t* __restrict__ ms, const int32_t* __restrict__ start,
                               const int32_t* __restrict__ stay, const int32_t* __restrict__ lower,
                               const PermArgs t) {
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= nm) return;
  const int c = mkey[j], s = midx[j];
  const int rank = j - ms[c];
  const int pos = start[c] + (rank < lower[c] ? rank : stay[c] + rank);
  for (int m = 0; m < t.na; ++m) {
    if (t.size[m] == 8) {
      static_cast<int64_t*>(t.out[m])[pos] = static_cast<const int64_t*>(t.in[m])[s];
    } else {
      static_cast<int32_t*>(t.out[m])[pos] = static_cast<const int32_t*>(t.in[m])[s];
    }
  }
}

// ---------------------------------------------------------------------------------------------
// Condensation / evaporation, as sdm_condevp_calc_evolution in sdm_condensation_water.f90
// (single precision). Every SD follows the branch the CPU version uses when some grid of the
// block is saturated; for an all-subsaturated block the CPU version takes a vectorised path
// that solves the same implicit Euler equation.

constexpr int kCondItr = 20;
constexpr float kCondError = 1.0E-2f;

struct CondParams {
  float aslion, aslmw, asl_ff_fac;
};

__device__ inline float newton_step(float& rdi, float& rd2, float crd, float dtiv, float eq_a,
                                    float eq_b, float eq_c, float limit) {
  float rd3 = rd2 * rdi;
  float dterm1 = 2.0f * dtiv * (rd3 * eq_c + (eq_b - eq_a * rd2));
  float dterm2 = rd3 * rd2 - dtiv * (-3.0f * eq_b + eq_a * rd2);
  float f = rd3 * (rd2 - crd * crd) - dterm1;
  float dr2 = f / dterm2;
  float res = fabsf(dr2);
  dr2 = fminf(dr2, limit);
  rd2 = rd2 - rd2 * dr2;
  rdi = sqrtf(rd2);
  return res;
}

__device__ float evolve_radius(float r0, float dtiv, float eq_a, float eq_b, float eq_c) {
  const float r2 = 2.0f;
  float Ri = sqrtf(eq_b / eq_a * 5.0f);
  // number of substeps that guarantees a unique solution of the Newton method
  // (stored as integer(2) in the CPU version)
  int substep = int16_t(int32_t(ceilf(1.1f / (12.5f / (dtiv)*eq_b / (eq_a * eq_a) * Ri))));

  if (substep == 1) {
    float crd = r0, rdi = r0, res = kCondError + 1.0f;
    for (int m = 0; res >= kCondError && m <= kCondItr; m += 2) {
      float rd2 = rdi * rdi;
      newton_step(rdi, rd2, crd, dtiv, eq_a, eq_b, eq_c, 0.8f);
      res = newton_step(rdi, rd2, crd, dtiv, eq_a, eq_b, eq_c, 0.8f);
    }
    return rdi;
  }

  float Rc = sqrtf(eq_b / eq_a * 3.0f);
  float dtiv_sub = dtiv / substep;
  // whether the supersaturation exceeds the critical supersaturation
  float a3 = 7.0f, b = 1.0f;
  if (eq_c > 0) {
    float a = eq_a / eq_c;
    b = eq_b / eq_c;
    a3 = a * a * a;
  }
  bool flag_ss = a3 < b * (27.0f / 4.0f);

  float ivtd_ri2 = 0.0f, sol = 0.0f;
  if (substep >= 4) {
    float rdi = Ri * r2, rd2 = rdi * rdi, rd3 = rd2 * rdi;
    float dterm1 = 2.0f * dtiv_sub * (rd3 * eq_c + (eq_b - eq_a * rd2));
    ivtd_ri2 = rd3 / dterm1;
    rdi = flag_ss ? Ri : Rc;
    rd2 = rdi * rdi;
    rd3 = rd2 * rdi;
    float rd5 = rd3 * rd2;
    dterm1 = 2.0f * dtiv * (rd3 * eq_c + (eq_b - eq_a * rd2));
    sol = (rd5 - rd3 * r0 * r0 - dterm1);
  }

  float rdi = r0, rd2 = rdi * rdi, tendency = 0.0f;
  int s = 0;
  for (;;) {
    float crd = rdi;
    if (!flag_ss) tendency = (rdi * rd2 * eq_c + (eq_b - eq_a * rd2));
    int steps = 1;
    float limit = 0.8f;
    if (substep - s <= 1) {
      steps = 1;
    } else if (!flag_ss && crd < Rc) {           // stable: at most one solution in R < Rc
      steps = substep - s;
    } else if ((!flag_ss && crd >= Ri * r2 && tendency >= 0) ||  // unstable
               (flag_ss && crd >= Ri * r2)) {                     // activated
      steps = substep - s;
      rdi = 20.0f; rd2 = 400.0f; limit = 0.99f;
    } else if (substep <= 3) {
      steps = 1;
    } else if (!flag_ss && crd >= Rc && tendency < 0 && sol > 0) {  // solution in R < Rc
      steps = substep - s;
      rdi = Rc * 0.5f; rd2 = rdi * rdi;
    } else if (flag_ss && sol < 0) {             // activated, solution beyond Ri, or R < Rc
      steps = substep - s;
      rdi = 20.0f; rd2 = 400.0f; limit = 0.99f;
    } else if (!flag_ss && crd >= Ri * r2 && tendency < 0) {  // fast evaporation
      steps = int(fabsf(((Ri * r2) * (Ri * r2) - crd * crd) * ivtd_ri2));
      steps = min(max(steps, 1), substep - s);
    }
    s += steps;
    float dtv = dtiv_sub * steps;
    for (int l = 0; l < kCondItr; ++l)
      if (newton_step(rdi, rd2, crd, dtv, eq_a, eq_b, eq_c, limit) < kCondError) break;
    if (s >= substep) break;
  }
  return rdi;
}

// The new radii go to r_new (the radii before the step stay in r for k_rhow); the entries behind
// the live SDs are copied. The kernel is bound by its instructions (divisions, square roots and
// the branches of evolve_radius): 32 registers (8 blocks of 256 threads per SM, 16 bytes of
// stack) hide more of the latency of the loads than 40 (6 blocks): 1.27 -> 1.14 ms with the copy
// of the old radii left out (SCMS case).
constexpr int kCondThreads = 256;
__global__ void __launch_bounds__(kCondThreads, 8)
k_condensation(int num, const int32_t* __restrict__ nlive, const int32_t* __restrict__ cell,
               const float* __restrict__ asl, const float* __restrict__ ss,
               const float* __restrict__ eq_a_grid, const float* __restrict__ dtiv_grid, CondParams p,
               const float* __restrict__ r, float* __restrict__ r_new) {
  int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s >= num) return;
  if (s >= *nlive) {
    r_new[s] = r[s];
    return;
  }
  int c = cell[s];
  float r0 = r[s];
  float eq_b = asl[s] * p.aslion / p.aslmw;
  eq_b = eq_b * p.asl_ff_fac;
  r_new[s] = evolve_radius(r0, dtiv_grid[c], eq_a_grid[c], eq_b, ss[c]);
}

// Liquid water density of every cell before and after condensation, as
// sdm_sd2rhow_reduction + sdm_sd2rhow_scaling. SDs must be sorted by cell.
// kRhowLanes lanes per cell (32 / kRhowLanes cells per warp): the lanes of a cell load
// kRhowLanes * kRhowLoads SDs at a time (kRhowLoads loads of one 32-byte sector of a float array
// each, issued together) and its first lane adds them in the SD order (the same sums as one
// thread per cell). A shuffle of the warp serves all its cells.
// 4 lanes and 2 loads: 0.81 ms in the SCMS case (8 and 4: 1.03 ms; 4 and 4: 0.83; 2 and 4: 0.86).
constexpr int kRhowLanes = 4;
constexpr int kRhowLoads = 2;

__global__ void k_rhow(int64_t ncell, const int32_t* __restrict__ start, const int64_t* __restrict__ n,
                       const float* __restrict__ r_old, const float* __restrict__ r_new,
                       const double* __restrict__ ivolume, double fac, double* __restrict__ rhow_old,
                       double* __restrict__ rhow_new) {
  constexpr int kBatch = kRhowLanes * kRhowLoads;
  const int64_t c = (blockIdx.x * int64_t(blockDim.x) + threadIdx.x) / kRhowLanes;
  const int lane = threadIdx.x % kRhowLanes;
  const bool live = c < ncell;  // the other lanes of the warp still take part in the shuffles
  const int s0 = live ? start[c] : 0, s1 = live ? start[c + 1] : 0;
  int batches = (s1 - s0 + kBatch - 1) / kBatch;  // the largest count of the warp
  for (int o = 16; o >= kRhowLanes; o >>= 1) batches = max(batches, __shfl_xor_sync(0xffffffffu, batches, o));
  double w_old = 0.0, w_new = 0.0;
  for (int q = 0; q < batches; ++q) {
    double mult_l[kRhowLoads];
    float ro_l[kRhowLoads], rn_l[kRhowLoads];
#pragma unroll
    for (int u = 0; u < kRhowLoads; ++u) {
      const int s = s0 + q * kBatch + u * kRhowLanes + lane;
      mult_l[u] = 0.0;
      ro_l[u] = rn_l[u] = 0.0f;
      if (s < s1) {
        mult_l[u] = double(n[s]) / 1.0e18;   // [um^3] -> [m^3]
        ro_l[u] = r_old[s];
        rn_l[u] = r_new[s];
      }
    }
#pragma unroll
    for (int u = 0; u < kRhowLoads; ++u) {
      const int m = s1 - (s0 + q * kBatch + u * kRhowLanes);
#pragma unroll
      for (int l = 0; l < kRhowLanes; ++l) {
        const double mult = __shfl_sync(0xffffffffu, mult_l[u], l, kRhowLanes);
        const double ro = __shfl_sync(0xffffffffu, ro_l[u], l, kRhowLanes);
        const double rn = __shfl_sync(0xffffffffu, rn_l[u], l, kRhowLanes);
        if (l < m) {
          w_old += mult * ro * ro * ro;
          w_new += mult * rn * rn * rn;
        }
      }
    }
  }
  if (live && lane == 0) {
    rhow_old[c] = w_old * fac * ivolume[c];
    rhow_new[c] = w_new * fac * ivolume[c];
  }
}

// Mass ratios of haze (not activated), cloud (activated) and rain (radius >= rqc2qr) droplets
// for the history, as sdm_is_activated + sdm_sd2qhqcqr: one thread per interior cell sums the SDs
// of the cell in their order, which is the order of the CPU block layout (store_blocks keeps it).
// The single-precision steps of the Fortran code (radius cubed, activation radius) are kept.
// SDs must be sorted by cell.
struct HydroParams {
  float aslion, aslmw, asl_ff_fac, curvef_fac, rqc2qr;
  double rho_water, one_pi;
};

__global__ void k_hydrometeors(Grid g, const int32_t* __restrict__ start,
                               const int64_t* __restrict__ n, const float* __restrict__ r,
                               const float* __restrict__ asl, const double* __restrict__ temp,
                               const double* __restrict__ dens, const double* __restrict__ ivolume,
                               HydroParams p, double* __restrict__ qh, double* __restrict__ qc,
                               double* __restrict__ qr) {
  const int nk = g.KE - g.KS + 1, ni = g.IE - g.IS + 1, nj = g.JE - g.JS + 1;
  const int64_t t = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (t >= int64_t(nk) * ni * nj) return;
  const int64_t c = g.lin(g.KS - 1 + t % nk, g.IS - 1 + (t / nk) % ni, g.JS - 1 + t / (int64_t(nk) * ni));
  const float eq_ia = float(temp[c] / double(p.curvef_fac));
  double wh = 0.0, wc = 0.0, wr = 0.0;
  for (int s = start[c]; s < start[c + 1]; ++s) {
    const float rs = r[s];
    const float r3 = rs * rs * rs;                        // sd_r**3 (single precision)
    // the product is rounded before the sum (no multiply-add), as w(n) in the Fortran code
    const double w = __dmul_rn(double(n[s]) / 1.0e18 * double(r3), p.rho_water);
    if (rs >= p.rqc2qr) {
      wr += w;
    } else {
      float eq_b = asl[s] * p.aslion / p.aslmw;
      eq_b = eq_b * p.asl_ff_fac;
      if (rs * rs > 3 * eq_b * eq_ia) {                   // activated
        wc += w;
      } else {
        wh += w;
      }
    }
  }
  qh[c] = wh * 4.0 / 3.0 * p.one_pi * ivolume[c] / dens[c];
  qc[c] = wc * 4.0 / 3.0 * p.one_pi * ivolume[c] / dens[c];
  qr[c] = wr * 4.0 / 3.0 * p.one_pi * ivolume[c] / dens[c];
}

// Number densities of haze, cloud and rain droplets and of the SDs for the history, as
// sdm_is_activated + sdm_sd2nhncnr and sdm_sd2nsd: one thread per interior cell sums the
// multiplicities (and counts the SDs) of the cell in their order, as k_hydrometeors.
__global__ void k_numbers(Grid g, const int32_t* __restrict__ start, const int64_t* __restrict__ n,
                          const float* __restrict__ r, const float* __restrict__ asl,
                          const double* __restrict__ temp, const double* __restrict__ dens,
                          const double* __restrict__ ivolume, HydroParams p, double* __restrict__ nh,
                          double* __restrict__ nc, double* __restrict__ nr, double* __restrict__ snd) {
  const int nk = g.KE - g.KS + 1, ni = g.IE - g.IS + 1, nj = g.JE - g.JS + 1;
  const int64_t t = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (t >= int64_t(nk) * ni * nj) return;
  const int64_t c = g.lin(g.KS - 1 + t % nk, g.IS - 1 + (t / nk) % ni, g.JS - 1 + t / (int64_t(nk) * ni));
  const float eq_ia = float(temp[c] / double(p.curvef_fac));
  double wh = 0.0, wc = 0.0, wr = 0.0, count = 0.0;
  for (int s = start[c]; s < start[c + 1]; ++s) {
    const float rs = r[s];
    const double w = double(n[s]);
    count += 1.0;
    if (rs >= p.rqc2qr) {
      wr += w;
    } else {
      float eq_b = asl[s] * p.aslion / p.aslmw;
      eq_b = eq_b * p.asl_ff_fac;
      if (rs * rs > 3 * eq_b * eq_ia) {                   // activated
        wc += w;
      } else {
        wh += w;
      }
    }
  }
  nh[c] = wh * ivolume[c] / dens[c];
  nc[c] = wc * ivolume[c] / dens[c];
  nr[c] = wr * ivolume[c] / dens[c];
  snd[c] = count * ivolume[c] / dens[c];
}

// ---------------------------------------------------------------------------------------------
// Stochastic coalescence, as sdm_coales_preparation + sdm_coales_main in sdm_coalescence.f90.
// One thread per cell: random permutation of the SDs of the cell (inside-out Fisher-Yates),
// then the pairs (perm[2n], perm[2n+1]). Random numbers: Philox4x32-10 with key (seed, call
// counter) and counter (cell, index/4, purpose, rank), so they do not depend on the launch
// configuration.

struct U4 { uint32_t x, y, z, w; };

__device__ inline U4 philox4x32_10(U4 c, uint32_t k0, uint32_t k1) {
  for (int r = 0; r < 10; ++r) {
    uint32_t hi0 = __umulhi(0xD2511F53u, c.x), lo0 = 0xD2511F53u * c.x;
    uint32_t hi1 = __umulhi(0xCD9E8D57u, c.z), lo1 = 0xCD9E8D57u * c.z;
    c = U4{hi1 ^ c.y ^ k0, lo1, hi0 ^ c.w ^ k1, lo0};
    k0 += 0x9E3779B9u;
    k1 += 0xBB67AE85u;
  }
  return c;
}

// Uniform random number in [0, 1) for element i of stream (cell, purpose).
__device__ inline float uniform01(uint32_t k0, uint32_t k1, uint32_t cell, uint32_t i,
                                  uint32_t purpose, uint32_t rank) {
  U4 v = philox4x32_10(U4{cell, i >> 2, purpose, rank}, k0, k1);
  uint32_t u = (i & 3) == 0 ? v.x : (i & 3) == 1 ? v.y : (i & 3) == 2 ? v.z : v.w;
  return float(u >> 8) * (1.0f / 16777216.0f);
}

struct CoalParams {
  float aslion, aslmw, asl_ff_fac, curvef_fac;
  double dt;
  int all_cells;                 // SDM_Do_coalescence_noncloudy_grids
  uint32_t k0, k1, rank;
};

// Cells that take part in the coalescence of this step: two SDs or more, and (unless all cells do)
// an activated droplet (sdm_is_activated). kFlagLanes lanes per cell read its SDs.
constexpr int kFlagLanes = 8;

__global__ void k_coal_flags(int64_t ncell, const int32_t* __restrict__ start,
                             const double* __restrict__ temp, const float* __restrict__ r,
                             const float* __restrict__ asl, CoalParams p, int32_t* __restrict__ flag) {
  const int64_t c = (blockIdx.x * int64_t(blockDim.x) + threadIdx.x) / kFlagLanes;
  const int lane = threadIdx.x % kFlagLanes;
  const bool live = c < ncell;  // the other lanes of the warp still take part in the ballot
  const int s0 = live ? start[c] : 0, s1 = live ? start[c + 1] : 0;
  bool cloudy = false;
  if (s1 - s0 > 1 && !p.all_cells) {
    const float eq_ia = float(temp[c] / double(p.curvef_fac));
    for (int s = s0 + lane; s < s1; s += kFlagLanes) {
      float eq_b = asl[s] * p.aslion / p.aslmw;
      eq_b = eq_b * p.asl_ff_fac;
      cloudy = cloudy || r[s] * r[s] > 3 * eq_b * eq_ia;
    }
  }
  const unsigned votes = __ballot_sync(0xffffffffu, cloudy) >> (threadIdx.x % 32 / kFlagLanes * kFlagLanes);
  if (live && lane == 0)
    flag[c] = s1 - s0 > 1 && (p.all_cells || (votes & ((1u << kFlagLanes) - 1)) != 0);
}

// One warp per listed cell (grid-stride over the list): the random permutation is built by lane 0
// in the same order (the random numbers are drawn by all lanes), and the pairs, which are
// disjoint, are shared by the lanes. The operations of every pair are those of one thread per cell.
__global__ void k_coalescence(const int32_t* __restrict__ cells, const int32_t* __restrict__ ncells,
                              const int32_t* __restrict__ start, const double* __restrict__ ivolume,
                              const float* __restrict__ vt_coef, const float* __restrict__ ecoll,
                              CoalParams p, int64_t* __restrict__ n, float* __restrict__ r,
                              float* __restrict__ asl, int32_t* __restrict__ perm,
                              unsigned long long* __restrict__ events, int32_t* __restrict__ key,
                              int32_t removed_key) {
  const int lane = threadIdx.x % 32;
  const int64_t nwarps = int64_t(gridDim.x) * blockDim.x / 32;
  const int count = *ncells;
  unsigned long long nev = 0;
  for (int64_t w = (blockIdx.x * int64_t(blockDim.x) + threadIdx.x) / 32; w < count; w += nwarps) {
    const int64_t c = cells[w];
    const int s0 = start[c];
    const int freq = start[c + 1] - s0;

    const uint32_t cu = uint32_t(c);
    int32_t* pm = perm + s0;
    for (int b = 0; b < freq; b += 32) {  // inside-out Fisher-Yates
      const int il = b + lane;
      const int jl = il < freq ? min(int(uniform01(p.k0, p.k1, cu, il, 0, p.rank) * float(il + 1)), il) : 0;
      const int m = min(32, freq - b);
      for (int l = 0; l < m; ++l) {
        const int j = __shfl_sync(0xffffffffu, jl, l);
        if (lane == 0) {
          const int i = b + l;
          if (j != i) pm[i] = pm[j];
          pm[j] = i;
        }
      }
    }
    __syncwarp();

    const float* vt = vt_coef + c * kVtCoefs;
    const float ivt = float(ivolume[c] * p.dt);
    const int ipremium = freq - 1 + freq % 2;
    for (int m = lane; m < freq / 2; m += 32) {
      int a = s0 + pm[2 * m], b = s0 + pm[2 * m + 1];
      float r1 = r[a], r2 = r[b];
      float sumr = r1 + r2;
      float r3 = fmaxf(r1, r2), r4 = fminf(r1, r2);
      float q = 20.0f * (r4 / r3) + 2.0f;
      int irr;
      float pp;
      if (r3 <= 6.0f) { irr = 1; pp = 0.0f; }
      else if (r3 <= 10.0f) { pp = 0.5f * r3 - 1.0f; irr = int(pp); pp -= irr; }
      else if (r3 <= 30.0f) { pp = 0.2f * r3 + 2.0f; irr = int(pp); pp -= irr; }
      else if (r3 <= 70.0f) { pp = 0.1f * r3 + 5.0f; irr = int(pp); pp -= irr; }
      else if (r3 <= 100.0f) { pp = (r3 - 70.0f) / 30.0f + 12.0f; irr = int(pp); pp -= irr; }
      else if (r3 <= 200.0f) { pp = 0.02f * r3 + 11.0f; irr = int(pp); pp -= irr; }
      else if (r3 <= 300.0f) { pp = 0.01f * r3 + 13.0f; irr = int(pp); pp -= irr; }
      else { irr = 16; pp = 0.0f; }
      int iqq = int(q);
      q -= iqq;
      auto e = [&](int i, int k) { return ecoll[(i - 1) + 22 * k]; };  // ecoll_t(i,k)
      float ea = (1.0f - q) * e(iqq - 1, irr - 1) + q * e(iqq, irr - 1);
      float eb = (1.0f - q) * e(iqq - 1, irr) + q * e(iqq, irr);
      float c_rate = sumr * sumr * ((1.0f - pp) * ea + pp * eb);
      float dvz = fabsf(terminal_displacement(vt, r1, 1.0f) - terminal_displacement(vt, r2, 1.0f));
      c_rate = c_rate * ivt * dvz;
      int64_t na = n[a], nb = n[b];
      c_rate = c_rate * float(max(na, nb)) * float(ipremium);

      int64_t ncol = int64_t(c_rate);
      if (uniform01(p.k0, p.k1, cu, m, 1, p.rank) < c_rate - float(ncol)) ++ncol;
      if (ncol == 0) continue;
      if (nb > na) {  // a: larger multiplicity
        int t = a; a = b; b = t;
        int64_t tn = na; na = nb; nb = tn;
      }
      ncol = min(ncol, na / nb);
      if (ncol == 0) continue;
      const bool same = na <= nb * ncol;  // coalescing SDs end with equal multiplicity
      ++nev;
      float m1 = r[a] * r[a] * r[a], m2 = r[b] * r[b] * r[b];
      float rn = expf(logf(m1 * float(ncol) + m2) / 3.0f);
      r[b] = rn;
      float asl2 = asl[b] + asl[a] * float(ncol);
      asl[b] = asl2;
      if (same) {
        r[a] = rn;
        asl[a] = asl2;
        int64_t n3 = nb / 2;  // 0: SD b is merged and removed at the next sort
        n[a] = na - n3;
        n[b] = n3;
        if (n3 == 0 && key) key[b] = removed_key;  // the sort key of k_motion (motion_keys)
      } else {
        n[a] = na - nb * ncol;
      }
    }
    __syncwarp();  // the next cell's permutation is written by lane 0
  }
  for (int o = 16; o > 0; o >>= 1) nev += __shfl_down_sync(0xffffffffu, nev, o);
  if (lane == 0 && nev) atomicAdd(events, nev);
}

// ---------------------------------------------------------------------------------------------
// End of step: lateral exchange (X then Y, as sdm_boundary), lower boundary (precipitation,
// sdm_sd2prec_rp), upper boundary, removal of merged SDs, and the sort by cell.

struct Packed {
  int32_t k, i, j, fz, fx, fy;   // cell (0-based full-array indices) and fixed-point fraction
  int64_t n;
  float r, asl;
  int32_t id, irank, prank;      // tracking numbers (zero without tracking)
};


// Sort keys of the live SDs after k_motion (cell_new: their new cells, with the wraps of the directions
// in which the process is its own neighbour; cell_old: the cells of the last sort) before the
// exchange with other processes, and the flags of sort_moved (1 where the key is not the cell of the
// last sort; with flags only, kMovedBit). An SD sent later gets the key of the removed SDs in k_pack.
// Only when the keys of k_motion are not valid (a sort since the motion, as in the first step).
__global__ void k_normalize_keys(Grid g, int num, const int32_t* __restrict__ nlive,
                                 const int64_t* __restrict__ n, const int32_t* __restrict__ cell_old,
                                 const int32_t* __restrict__ cell_new, int32_t* __restrict__ key,
                                 bool flags) {
  int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s >= num || s >= *nlive) return;
  const int32_t kk = sort_key(g, cell_new[s], n[s]);
  key[s] = key_moved(kk, flags && kk != cell_old[s]);
}

// Sort keys of the SDs received from other processes (from nlive_old to num), moved (with flags);
// the places beyond them (to P) count as moved in sort_moved.
__global__ void k_keys_received(Grid g, int nlive_old, int num, const int32_t* __restrict__ cell,
                                const int64_t* __restrict__ n, int32_t* __restrict__ key, bool flags) {
  const int s = nlive_old + blockIdx.x * blockDim.x + threadIdx.x;
  if (s < num) key[s] = key_moved(sort_key(g, cell[s], n[s]), flags);
}

// The interior cells next to the faces of direction dir (0: the columns IS-1 and IE-1 (0-based),
// 1: the rows JS-1 and JE-1), numbered in the order of their cell index.
struct EdgeCells {
  int dir, nk, ni, nj, nside;  // nside: 2, or 1 when the two faces share one column (row)
  __host__ __device__ int64_t count() const { return int64_t(nk) * nside * (dir == 0 ? nj : ni); }
  __device__ int64_t cell(const Grid& g, int64_t e) const {
    const int64_t k = g.KS - 1 + e % nk, r = e / nk;
    if (dir == 0) {  // j outer, then the two columns
      const int64_t side = r % nside, j = g.JS - 1 + r / nside;
      return g.lin(k, side == 0 ? g.IS - 1 : g.IE - 1, j);
    }
    const int64_t i = g.IS - 1 + r % ni, side = r / ni;  // the two rows, i inside
    return g.lin(k, i, side == 0 ? g.JS - 1 : g.JE - 1);
  }
};

__global__ void k_edge_counts(Grid g, EdgeCells ec, const int32_t* __restrict__ start,
                              int32_t* __restrict__ cnt) {
  const int64_t e = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (e >= ec.count()) return;
  const int64_t c = ec.cell(g, e);
  cnt[e] = start[c + 1] - start[c];
}

// cand[off[e]:...] = the SDs of edge cell e; cand[total + m] = extra0 + m (SDs received earlier)
__global__ void k_edge_list(Grid g, EdgeCells ec, const int32_t* __restrict__ start,
                            const int32_t* __restrict__ off, int nextra, int extra0,
                            int32_t* __restrict__ cand) {
  const int64_t e = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  const int64_t ne = ec.count();
  if (e < ne) {
    const int64_t c = ec.cell(g, e);
    const int s0 = start[c], s1 = start[c + 1];
    int32_t* o = cand + off[e];
    for (int s = s0; s < s1; ++s) o[s - s0] = s;
  } else if (e - ne < nextra) {
    cand[off[ne] + (e - ne)] = extra0 + int32_t(e - ne);
  }
}

// Whether the candidate SD s left the interior through the face side (-1: below, +1: above) of
// direction dir (0: x, 1: y)
struct LeftThroughFace {
  Grid g;
  const int32_t* cell;
  const int64_t* n;
  int dir, side;
  __device__ bool operator()(int32_t s) const {
    const int64_t t = cell[s] / g.KA;
    const int64_t v = dir == 0 ? t % g.IA : t / g.IA;
    const int64_t lo = (dir == 0 ? g.IS : g.JS) - 1, hi = (dir == 0 ? g.IE : g.JE) - 1;
    return n[s] > 0 && (side < 0 ? v < lo : v > hi);
  }
};

// Pack the SDs that left through the lower face (sel_lo, nsel[0] of them) and then those through the
// upper face (sel_hi, nsel[1]), shifted into the coordinates of the receiving rank (by +nlen and
// -nlen), and remove them (sort key of the removed SDs, flagged as moved). m < mmax (an upper
// bound of nsel[0] + nsel[1] known on the host).
__global__ void k_pack(Grid g, int mmax, const int32_t* __restrict__ nsel, const int32_t* __restrict__ sel_lo,
                       const int32_t* __restrict__ sel_hi, int dir, int nlen,
                       const int32_t* __restrict__ cell, const uint64_t* __restrict__ pos,
                       int64_t* __restrict__ n, const float* __restrict__ r,
                       const float* __restrict__ asl, const int32_t* __restrict__ tid,
                       const int32_t* __restrict__ tir, const int32_t* __restrict__ tpr,
                       Packed* __restrict__ out, int32_t* __restrict__ key, bool flags) {
  const int m = blockIdx.x * blockDim.x + threadIdx.x;
  const int nlo = nsel[0];
  if (m >= mmax || m >= nlo + nsel[1]) return;
  const int s = m < nlo ? sel_lo[m] : sel_hi[m - nlo];
  const int shift = m < nlo ? nlen : -nlen;
  int64_t c = cell[s];
  int64_t k = c % g.KA, t = c / g.KA, i = t % g.IA, j = t / g.IA;
  if (dir == 0) i += shift; else j += shift;
  const uint64_t p = pos[s];
  out[m] = Packed{int32_t(k), int32_t(i), int32_t(j), pos_z(p), pos_x(p), pos_y(p), n[s], r[s], asl[s],
                  tid ? tid[s] : 0, tid ? tir[s] : 0, tid ? tpr[s] : 0};
  n[s] = 0;
  key[s] = key_moved(int32_t(g.size() + int64_t(g.IA) * g.JA), flags);
}

__global__ void k_unpack(Grid g, int nrecv, const Packed* __restrict__ in, int base,
                         int32_t* __restrict__ cell, uint64_t* __restrict__ pos,
                         int64_t* __restrict__ n, float* __restrict__ r, float* __restrict__ asl,
                         int32_t* __restrict__ tid, int32_t* __restrict__ tir,
                         int32_t* __restrict__ tpr) {
  int m = blockIdx.x * blockDim.x + threadIdx.x;
  if (m >= nrecv) return;
  const Packed p = in[m];
  int s = base + m;
  cell[s] = int32_t(g.lin(p.k, p.i, p.j));
  pos[s] = pack_pos(p.fz, p.fx, p.fy);
  n[s] = p.n; r[s] = p.r; asl[s] = p.asl;
  if (tid) { tid[s] = p.id; tir[s] = p.irank; tpr[s] = p.prank; }
}

// Sort keys of the SDs after k_motion (cell_new: their new cells; cell_old: the cells of the last sort)
// for a process that is its own neighbour on both lateral sides (periodic, one process in x and y).
// With flags (for sort_moved) the key carries kMovedBit where it differs from the key of the last sort. That key
// is the cell for the live SDs; behind them, the entries before old_removed (start of the removed
// key in the last sort) were precipitation columns. Only when the keys of k_motion are not valid.
__global__ void k_boundary_local(Grid g, int num, const int32_t* __restrict__ nlive,
                                 const int64_t* __restrict__ n, const int32_t* __restrict__ cell_old,
                                 const int32_t* __restrict__ cell_new, int32_t* __restrict__ key,
                                 const int32_t* __restrict__ old_removed, bool flags) {
  const int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s >= num) return;
  const int64_t nc = g.size(), ncol = int64_t(g.IA) * g.JA;
  if (s >= *nlive) {
    key[s] = key_moved(int32_t(nc + ncol), flags && s < *old_removed);
    return;
  }
  const int32_t kk = sort_key(g, cell_new[s], n[s]);
  key[s] = key_moved(kk, flags && kk != cell_old[s]);
}

__global__ void k_precipitation(int64_t ncol, int64_t nc, const int32_t* __restrict__ start,
                                int64_t* __restrict__ n, const float* __restrict__ r,
                                const double* __restrict__ iarea, double fac,
                                double* __restrict__ prec) {
  int64_t col = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (col >= ncol) return;
  double w = 0.0;
  for (int s = start[nc + col]; s < start[nc + col + 1]; ++s) {
    double mult = double(n[s]) / 1.0e18;
    double rr = r[s];
    w += mult * rr * rr * rr;
    n[s] = 0;  // removed (beyond the live count after the sort)
  }
  prec[col] = w * fac * iarea[col];
}

// At least one block: a launch with no block is an error (e.g. a process left without SDs), and every
// kernel checks its index range.
int blocks_for(int64_t n, int threads) { return n > 0 ? int((n + threads - 1) / threads) : 1; }

// Host threads for the conversions to the CPU block layout: the CPUs of this process
// (SDM_IO_THREADS overrides), at most 64.
int host_threads() {
  static int n = 0;
  if (n > 0) return n;
  if (const char* e = std::getenv("SDM_IO_THREADS")) {
    n = std::atoi(e);
  } else {
    cpu_set_t set;
    n = sched_getaffinity(0, sizeof(set), &set) == 0 ? CPU_COUNT(&set) : 1;
  }
  n = std::max(1, std::min(n, 64));
  return n;
}

// f(t, begin, end) for nt consecutive ranges of [0, n), each on its own thread.
template <class F>
void parallel_ranges(int64_t n, int nt, F f) {
  std::vector<std::thread> th;
  for (int t = 1; t < nt; ++t) th.emplace_back(f, t, n * t / nt, n * (t + 1) / nt);
  f(0, int64_t(0), n / nt);
  for (auto& x : th) x.join();
}

void ensure_cub(size_t bytes) {
  if (bytes > S.cub_bytes) {
    cudaFree(S.cub_tmp);
    SDM_CUDA_CHECK(cudaMalloc(&S.cub_tmp, bytes));
    S.cub_bytes = bytes;
  }
}

// Stable sort of the SDs by key[0:num) with values in [0, nkeys); permutes every attribute
// and sets cell_start[0:nkeys] to the start offsets of the keys.
// Permute every SD attribute by perm (as permute for each of them): one kernel gathers all of
// them into second buffers, which then become the attribute arrays (the pointers are swapped).
// The SD attribute arrays (those in use) with their second buffers: a kernel writes the new order
// into the second buffers (out), which then become the attribute arrays (swap_attributes).
struct AttrMove {
  PermArgs t{};
  int slot[kMaxAttr];
};

void** attribute_ref(int m) {
  void** ref[kMaxAttr] = {reinterpret_cast<void**>(&S.cell), reinterpret_cast<void**>(&S.pos),
                          reinterpret_cast<void**>(&S.n),    reinterpret_cast<void**>(&S.r),
                          reinterpret_cast<void**>(&S.asl),  reinterpret_cast<void**>(&S.src),
                          reinterpret_cast<void**>(&S.tid),  reinterpret_cast<void**>(&S.tir),
                          reinterpret_cast<void**>(&S.tpr),  reinterpret_cast<void**>(&S.cell_new)};
  return ref[m];
}

// The attributes moved by a sort; the first is always the cell (k_place_stayers relies on it).
AttrMove attribute_move() {
  const int size[kMaxAttr] = {4, 8, 8, 4, 4, 4, 4, 4, 4, 4};
  constexpr int nref = 10;
  AttrMove a;
  for (int m = 0; m < nref; ++m) {
    void** ref = attribute_ref(m);
    if (!*ref) continue;
    if (m == 9 && !S.cells_moved) continue;  // cell_new between the motion and the boundary step only
    if (!S.alt[m]) SDM_CUDA_CHECK(cudaMalloc(&S.alt[m], size_t(size[m]) * S.cap));
    a.t.in[a.t.na] = *ref;
    a.t.out[a.t.na] = S.alt[m];
    a.t.size[a.t.na] = size[m];
    a.slot[a.t.na] = m;
    ++a.t.na;
  }
  return a;
}

void swap_attributes(const AttrMove& a) {
  for (int q = 0; q < a.t.na; ++q) {
    const int m = a.slot[q];
    void** ref = attribute_ref(m);
    void* cur = *ref;
    *ref = S.alt[m];
    S.alt[m] = cur;
  }
}

// Permute every SD attribute by perm (as permute for each of them) in one kernel.
void permute_all(const int32_t* perm, int num) {
  if (num <= 0) return;
  const AttrMove a = attribute_move();
  k_gather_all<<<blocks_for(num, 256), 256, 0, S.stream>>>(num, perm, a.t);
  swap_attributes(a);
}

void sort_by_key(int32_t* key, int64_t nkeys) {
  const int num = S.num, th = 256;
  int bits = 1;
  while ((int64_t(1) << bits) < nkeys) ++bits;
  if (num > S.iota_n) {
    k_iota<<<blocks_for(num, th), th, 0, S.stream>>>(num, S.perm_tmp);
    S.iota_n = num;
  }
  size_t bytes = 0;
  cub::DeviceRadixSort::SortPairs(nullptr, bytes, key, S.key_tmp, S.perm_tmp, S.perm, num, 0, bits, S.stream);
  ensure_cub(bytes);
  cub::DeviceRadixSort::SortPairs(S.cub_tmp, bytes, key, S.key_tmp, S.perm_tmp, S.perm, num, 0, bits, S.stream);
  permute_all(S.perm, num);
  S.motion_keys = false;  // the places changed
  k_cell_start<<<blocks_for(int64_t(num) + 1, th), th, 0, S.stream>>>(num, nkeys, S.key_tmp, S.cell_start);
  SDM_CUDA_CHECK(cudaMemcpyAsync(S.nlive, S.cell_start + S.g.size(), sizeof(int32_t),
                                 cudaMemcpyDeviceToDevice, S.stream));
  SDM_CUDA_CHECK(cudaGetLastError());
  S.order_known = true;
}

// Whether place i holds a moved SD (kMovedBit of its key)
struct KeyMoved {
  const int32_t* key;
  __device__ bool operator()(int32_t i) const { return key[i] < 0; }
};

// The same order as sort_by_key(key, nkeys), from the order of the last sort when only the SDs
// with kMovedBit in their key changed it (k_boundary_local). Reads the number of those SDs on the host:
// that wait (about 0.07 ms per step) costs more than it saves below kMovedSortMin SDs per process
// (measured: 9e7 SDs save 0.9 ms per step).
constexpr int kMovedSortMin = 8 << 20;

int moved_sort_min() {  // SDM_MOVED_SORT_MIN overrides kMovedSortMin (tests of small cases)
  static int v = -1;
  if (v < 0) {
    const char* e = std::getenv("SDM_MOVED_SORT_MIN");
    v = e ? std::atoi(e) : kMovedSortMin;
  }
  return v;
}

// P >= S.num: the flags cover [0, P), the places of the last sort (cell_start ends at P at most);
// places beyond the SDs (from S.num on) are flagged as moved.
void sort_moved(const int32_t* key, int64_t nkeys, int P) {
  const int num = S.num, th = 256;
  int bits = 1;
  while ((int64_t(1) << bits) < nkeys) ++bits;
  int32_t* os = S.cell_start;  // segments of the old keys
  size_t bytes = 0;
  // the movers in index order, their keys, and the stable sort of them by key (the places from num
  // to P are all flagged and not listed)
  thrust::counting_iterator<int32_t> it(0);
  const KeyMoved moved{key};
  cub::DeviceSelect::If(nullptr, bytes, it, S.sel, S.nsel, num, moved, S.stream);
  ensure_cub(bytes);
  cub::DeviceSelect::If(S.cub_tmp, bytes, it, S.sel, S.nsel, num, moved, S.stream);
  SDM_CUDA_CHECK(cudaMemcpyAsync(S.h_nm, S.nsel, sizeof(int32_t), cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  const int nm = *S.h_nm;
  int32_t *mkey = S.key_tmp, *mkey_sorted = S.pair, *midx_sorted = S.perm;  // work arrays of the full sort
  if (nm > 0) {
    k_mover_keys<<<blocks_for(nm, th), th, 0, S.stream>>>(nm, S.sel, key, mkey);
    cub::DeviceRadixSort::SortPairs(nullptr, bytes, mkey, mkey_sorted, S.sel, midx_sorted, nm, 0, bits, S.stream);
    ensure_cub(bytes);
    cub::DeviceRadixSort::SortPairs(S.cub_tmp, bytes, mkey, mkey_sorted, S.sel, midx_sorted, nm, 0, bits, S.stream);
  }
  k_key_starts<<<blocks_for(nkeys + 1, th), th, 0, S.stream>>>(nm, nkeys, mkey_sorted, S.mstart);
  // flagged places before the old segment starts (in msum) and before every warp of stayers (in the
  // key array of the movers, free after their sort); counts per key and the new starts
  int32_t* mos = S.msum;
  int32_t* mw = S.key_tmp;
  const int nwarp = (num + 31) / 32;
  k_movers_before_keys<<<blocks_for(nkeys + 1, th), th, 0, S.stream>>>(nkeys, os, S.sel, nm, num, mos);
  if (nwarp > 0) k_movers_before_warps<<<blocks_for(nwarp, th), th, 0, S.stream>>>(nwarp, S.sel, nm, num, mw);
  k_key_counts<<<blocks_for(nkeys + 1, th), th, 0, S.stream>>>(nkeys, os, mos, S.mstart, S.stay, S.start_new,
                                                              S.lower);
  if (nm > 0) k_lower<<<blocks_for(nm, th), th, 0, S.stream>>>(nm, mkey_sorted, midx_sorted, os, S.mstart, S.lower);
  cub::DeviceScan::ExclusiveSum(nullptr, bytes, S.start_new, S.start_new, int(nkeys + 1), S.stream);
  ensure_cub(bytes);
  cub::DeviceScan::ExclusiveSum(S.cub_tmp, bytes, S.start_new, S.start_new, int(nkeys + 1), S.stream);
  // every attribute to its new place
  const AttrMove a = attribute_move();
  k_place_stayers<<<blocks_for(num, th), th, 0, S.stream>>>(num, S.g.size(), key, mw, mos, os, S.start_new,
                                                             S.lower, a.t);
  if (nm > 0)
    k_place_movers<<<blocks_for(nm, th), th, 0, S.stream>>>(nm, mkey_sorted, midx_sorted, S.mstart, S.start_new,
                                                          S.stay, S.lower, a.t);
  swap_attributes(a);
  S.motion_keys = false;  // the places changed
  std::swap(S.cell_start, S.start_new);
  SDM_CUDA_CHECK(cudaMemcpyAsync(S.nlive, S.cell_start + S.g.size(), sizeof(int32_t),
                                 cudaMemcpyDeviceToDevice, S.stream));
  SDM_CUDA_CHECK(cudaGetLastError());
}

// Stable sort of the SDs by cell and the start offset of every cell.
void sort_by_cell() {
  SDM_CUDA_CHECK(cudaMemcpyAsync(S.key_in, S.cell, sizeof(int32_t) * S.num, cudaMemcpyDeviceToDevice, S.stream));
  // all keys (cells, precipitation columns, removed): cell_start then describes the order for
  // sort_moved; the SDs have cell keys only, so the later keys start at the end
  sort_by_key(S.key_in, S.g.size() + int64_t(S.g.IA) * S.g.JA + 1);
  S.sorted = true;
}

// Device memory in use (all of the process: SDM, OpenACC arrays, CUDA context), once per call site.
void report_memory(const char* where) {
  size_t free_b = 0, total_b = 0;
  SDM_CUDA_CHECK(cudaMemGetInfo(&free_b, &total_b));
  std::fprintf(stderr, "SDM_GPU: device memory %s: %.2f of %.2f GB used (%d SDs, capacity %d)\n", where,
               double(total_b - free_b) / 1e9, double(total_b) / 1e9, S.num, S.cap);
}

// Capacity (SDs) of a pack buffer; the send buffer grows before the pack, the receive buffer after the
// numbers have arrived.
void ensure_pack(void*& buf, int& cap, int n) {
  if (n <= cap) return;
  cudaFree(buf);
  cap = std::max(n, 2 * cap);
  SDM_CUDA_CHECK(cudaMalloc(&buf, sizeof(Packed) * cap));
}

// Exchange of the SDs that left the interior through one pair of faces (dir 0: x, 1: y) with the
// other processes of PRC_next_2Dtopology (periodic domain; a direction with one process is wrapped
// in k_normalize_keys instead), device buffers to device buffers. The SDs are sorted by their
// cell before the step (cell_start); SDs from extra0 on came from an earlier direction. Only SDs in the
// cells next to the faces, and those received, can leave (k_normalize_keys checks this).
void exchange(MPI_Comm comm, int dir, int lower_rank, int upper_rank, int extra0) {
  const Grid& g = S.g;
  const int th = 256;
  const int nlen = dir == 0 ? g.IE - g.IS + 1 : g.JE - g.JS + 1;
  // the candidates to leave: the SDs of the cells next to the faces, then those received earlier
  EdgeCells ec{dir, g.KE - g.KS + 1, g.IE - g.IS + 1, g.JE - g.JS + 1, 2};
  if ((dir == 0 ? ec.ni : ec.nj) == 1) ec.nside = 1;
  const int64_t ne = ec.count();
  const int nextra = S.num - extra0;
  k_edge_counts<<<blocks_for(ne, th), th, 0, S.stream>>>(g, ec, S.cell_start, S.edge_off);
  SDM_CUDA_CHECK(cudaMemsetAsync(S.edge_off + ne, 0, sizeof(int32_t), S.stream));
  size_t bytes = 0;
  cub::DeviceScan::ExclusiveSum(nullptr, bytes, S.edge_off, S.edge_off, int(ne + 1), S.stream);
  ensure_cub(bytes);
  cub::DeviceScan::ExclusiveSum(S.cub_tmp, bytes, S.edge_off, S.edge_off, int(ne + 1), S.stream);
  k_edge_list<<<blocks_for(ne + nextra, th), th, 0, S.stream>>>(g, ec, S.cell_start, S.edge_off, nextra, extra0,
                                                               S.cand);
  SDM_CUDA_CHECK(cudaMemcpyAsync(S.h_nm, S.edge_off + ne, sizeof(int32_t), cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  const int ncand = *S.h_nm + nextra;
  // the candidates that left through the lower face (sel) and through the upper face (msum), each in
  // the order of the candidates; packed in one kernel, lower face first
  int nsend[2] = {0, 0};
  if (ncand > 0) {
    const LeftThroughFace lower{g, S.cell, S.n, dir, -1}, upper{g, S.cell, S.n, dir, 1};
    thrust::discard_iterator<> stay;
    cub::DevicePartition::If(nullptr, bytes, S.cand, S.sel, S.msum, stay, S.nsel, ncand, lower, upper, S.stream);
    ensure_cub(bytes);
    cub::DevicePartition::If(S.cub_tmp, bytes, S.cand, S.sel, S.msum, stay, S.nsel, ncand, lower, upper, S.stream);
    ensure_pack(S.pack_send, S.send_cap, ncand);
    k_pack<<<blocks_for(ncand, th), th, 0, S.stream>>>(g, ncand, S.nsel, S.sel, S.msum, dir, nlen, S.cell,
                                                      S.pos, S.n, S.r, S.asl, S.tid, S.tir, S.tpr,
                                                      static_cast<Packed*>(S.pack_send), S.key_in, S.key_flags);
    SDM_CUDA_CHECK(cudaMemcpyAsync(S.h_nm, S.nsel, 2 * sizeof(int32_t), cudaMemcpyDeviceToHost, S.stream));
    // the numbers, and the packed SDs before MPI reads them
    SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
    nsend[0] = S.h_nm[0];
    nsend[1] = S.h_nm[1];
  }
  // both faces at once: the SDs below the interior go to the lower neighbour and arrive at its upper
  // side (received from the upper neighbour into the first part of the receive buffer)
  const int dest[2] = {lower_rank, upper_rank}, from[2] = {upper_rank, lower_rank};
  int nrecv[2] = {0, 0};
  MPI_Request rq[4];
  for (int f = 0; f < 2; ++f) {
    MPI_Irecv(&nrecv[f], 1, MPI_INT, from[f], 100 + 2 * dir + f, comm, &rq[f]);
    MPI_Isend(&nsend[f], 1, MPI_INT, dest[f], 100 + 2 * dir + f, comm, &rq[2 + f]);
  }
  MPI_Waitall(4, rq, MPI_STATUSES_IGNORE);
  const int nr = nrecv[0] + nrecv[1];
  if (S.num + nr > S.cap) {
    std::fprintf(stderr, "SDM_GPU: %d SDs exceed the capacity %d (raise sdm_extbuf)\n", S.num + nr, S.cap);
    std::abort();
  }
  ensure_pack(S.pack_recv, S.recv_cap, nr);
  // the packed SDs go from device memory to device memory (CUDA-aware MPI, as the halo exchange
  // of comm_cartesC)
  Packed* sendp = static_cast<Packed*>(S.pack_send);
  Packed* recvp = static_cast<Packed*>(S.pack_recv);
  for (int f = 0; f < 2; ++f) {
    MPI_Irecv(recvp + (f == 0 ? 0 : nrecv[0]), int(sizeof(Packed)) * nrecv[f], MPI_BYTE, from[f],
              200 + 2 * dir + f, comm, &rq[f]);
    MPI_Isend(sendp + (f == 0 ? 0 : nsend[0]), int(sizeof(Packed)) * nsend[f], MPI_BYTE, dest[f],
              200 + 2 * dir + f, comm, &rq[2 + f]);
  }
  MPI_Waitall(4, rq, MPI_STATUSES_IGNORE);
  if (nr > 0) {
    k_unpack<<<blocks_for(nr, th), th, 0, S.stream>>>(g, nr, recvp, S.num, S.cell, S.pos, S.n, S.r,
                                                     S.asl, S.tid, S.tir, S.tpr);
    S.num += nr;
  }
  SDM_CUDA_CHECK(cudaMemcpyAsync(S.nlive, &S.num, sizeof(int32_t), cudaMemcpyHostToDevice, S.stream));
  SDM_CUDA_CHECK(cudaGetLastError());
}

// The arrays with one entry per SD (capacity entries); the second buffers of the attributes
// (alt), the tracking numbers and the exchange candidates follow on their first use.
void alloc_sd_arrays(int capacity) {
  const int64_t nkeys = S.g.size() + int64_t(S.g.IA) * S.g.JA + 1;
  const size_t c = size_t(std::max(capacity, 1));
  S.cap = capacity;
  SDM_CUDA_CHECK(cudaMalloc(&S.cell, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.cell_new, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.pos, sizeof(uint64_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.n, sizeof(int64_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.r, sizeof(float) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.asl, sizeof(float) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.r_old, sizeof(float) * c));
  if (S.check) SDM_CUDA_CHECK(cudaMalloc(&S.src, sizeof(int32_t) * c));  // SD sources for the comparisons
  SDM_CUDA_CHECK(cudaMalloc(&S.key_tmp, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.perm, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.perm_tmp, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.key_in, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.msum, sizeof(int32_t) * (std::max<int64_t>(c, nkeys) + 1)));
  SDM_CUDA_CHECK(cudaMalloc(&S.sel, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.pair, sizeof(int32_t) * c));
}

void free_state() {
  cudaFree(S.cell); cudaFree(S.cell_new); cudaFree(S.pos);
  cudaFree(S.n); cudaFree(S.r); cudaFree(S.asl);
  cudaFree(S.r_old); cudaFree(S.src); cudaFree(S.key_tmp); cudaFree(S.perm); cudaFree(S.perm_tmp);
  cudaFree(S.cell_start); cudaFree(S.cub_tmp);
  for (void*& a : S.alt) { if (a) cudaFree(a); a = nullptr; }
  cudaFree(S.rhow_old); cudaFree(S.rhow_new); cudaFree(S.ivolume);
  cudaFree(S.ecoll); cudaFree(S.pair); cudaFree(S.events);
  cudaFree(S.coal_flag); cudaFree(S.coal_cells); cudaFree(S.coal_n);
  cudaFree(S.key_in); cudaFree(S.sel); cudaFree(S.nsel);
  cudaFree(S.msum); cudaFree(S.mstart); cudaFree(S.start_new); cudaFree(S.stay); cudaFree(S.lower);
  if (S.h_nm) cudaFreeHost(S.h_nm);
  cudaFree(S.cand); cudaFree(S.edge_off); cudaFree(S.far);
  cudaFree(S.pack_send); cudaFree(S.pack_recv); cudaFree(S.prec); cudaFree(S.iarea);
  cudaFree(S.tid); cudaFree(S.tir); cudaFree(S.tpr); cudaFree(S.nlive);
  S.tid = S.tir = S.tpr = nullptr;
  cudaFree(S.hist_blk); cudaFree(S.hist_stage);
  cudaFree(S.mf.z); cudaFree(S.mf.x); cudaFree(S.mf.y);
  cudaFree(const_cast<unsigned long long*>(S.mf.kij));
  cudaFree(S.mf.vt);
  S = State{};
}

}  // namespace

// =============================================================================================
// Interface called from Fortran (m_sdm_gpu in sdm_gpu.F90).

// ---------------------------------------------------------------------------------------------
// SD history (sdm_history_write) in the resident mode: the SDs to write are selected on the device,
// the live SDs (n > 0) and, unless all are written, only the activated ones (sdm_is_activated). They
// go to the host in the order of the CPU block layout of sdm_gpu_store_blocks (by block, in their
// order within a block) with the positions relative to the block centre, so the writer gets the
// same SDs in the same order as from the CPU block layout, without moving all SDs to the host.
struct HistoryPick {
  const int32_t* nlive;
  const int32_t* cell;
  const int64_t* n;
  const float *r, *asl;
  const double* temp;
  HydroParams p;
  bool all;
  __device__ bool operator()(int32_t s) const {
    if (s >= *nlive || n[s] <= 0) return false;
    return all || activated(s);
  }
  // sdm_is_activated, with the single-precision steps of k_numbers
  __device__ bool activated(int32_t s) const {
    const float eq_ia = float(temp[cell[s]] / double(p.curvef_fac));
    float eq_b = asl[s] * p.aslion / p.aslmw;
    eq_b = eq_b * p.asl_ff_fac;
    const float rs = r[s];
    return rs * rs > 3 * eq_b * eq_ia;
  }
};

// CPU blocks (sdm_gpu_store_blocks): the block of a cell and the starts of the blocks
struct BlockLayout {
  int nbx, nby, nzb, nxb, nyb;
  const int32_t *ksba, *isba, *jsba;  // Fortran starts of every block (device)
  __device__ int block(const Grid& g, int64_t c, int64_t& k, int64_t& i, int64_t& j) const {
    k = c % g.KA;
    const int64_t u = c / g.KA;
    i = u % g.IA;
    j = u / g.IA;
    const int bk = int((k - (g.KS - 1)) / nzb), bi = int((i - (g.IS - 1)) / nxb),
              bj = int((j - (g.JS - 1)) / nyb);
    return bi + bj * nbx + bk * nbx * nby;
  }
};

__global__ void k_history_keys(Grid g, BlockLayout L, int nsel, const int32_t* __restrict__ sel,
                               const int32_t* __restrict__ cell, int32_t* __restrict__ key) {
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= nsel) return;
  int64_t k, i, j;
  key[t] = L.block(g, cell[sel[t]], k, i, j);
}

// One chunk of the output; act and id/irank/prank are nullptr when not written
struct HistoryOut {
  int64_t* n;
  float *rk, *ri, *rj, *r, *asl;
  int32_t *id, *irank, *prank;
  int8_t* act;
};
constexpr int kHistChunk = 1 << 22;
constexpr size_t kHistBytes = 8 + 5 * 4 + 3 * 4 + 1;  // per SD of the chunk

__global__ void k_history_gather(Grid g, BlockLayout L, HistoryPick P, int m,
                                 const int32_t* __restrict__ idx, const uint64_t* __restrict__ pos,
                                 const int32_t* __restrict__ tid, const int32_t* __restrict__ tir,
                                 const int32_t* __restrict__ tpr, HistoryOut o) {
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= m) return;
  const int32_t s = idx[t];
  int64_t k, i, j;
  const int b = L.block(g, P.cell[s], k, i, j);
  const uint64_t q = pos[s];
  // as sdm_gpu_store_blocks
  o.rk[t] = float(k * kQG + pos_z(q) - (int64_t(L.ksba[b] - 1) + L.nzb / 2) * kQG);
  o.ri[t] = float(i * kQG + pos_x(q) - (int64_t(L.isba[b] - 1) + L.nxb / 2) * kQG);
  o.rj[t] = float(j * kQG + pos_y(q) - (int64_t(L.jsba[b] - 1) + L.nyb / 2) * kQG);
  o.n[t] = P.n[s];
  o.r[t] = P.r[s];
  o.asl[t] = P.asl[s];
  if (o.act) o.act[t] = P.activated(s) ? 1 : 0;
  if (o.id) {
    o.id[t] = tid[s];
    o.irank[t] = tir[s];
    o.prank[t] = tpr[s];
  }
}

__global__ void k_set_prank(int num, int32_t* __restrict__ tpr, int32_t rank) {
  const int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s < num) tpr[s] = rank;
}

extern "C" {

// capacity: SD slots of the CPU arrays. fit = 1 (a process without neighbours, so that no SDs
// arrive): the device arrays are sized by the SDs of the first sdm_gpu_load_blocks instead.
void sdm_gpu_init(int KA, int KS, int KE, int IA, int IS, int IE, int JA, int JS, int JE,
                  int capacity, int fit, int check) {
  if (S.ready) free_state();
  S.g = Grid{KA, KS, KE, IA, IS, IE, JA, JS, JE};
  S.slots = capacity;
  S.check = check != 0;
  const int64_t nc = S.g.size();
  S.iota_n = 0;
  if (!fit) alloc_sd_arrays(capacity);

  const int64_t nkeys = nc + int64_t(IA) * JA + 1;  // cells, precipitation columns, removed
  SDM_CUDA_CHECK(cudaMalloc(&S.cell_start, sizeof(int32_t) * (nkeys + 1)));
  SDM_CUDA_CHECK(cudaMalloc(&S.mstart, sizeof(int32_t) * (nkeys + 1)));
  SDM_CUDA_CHECK(cudaMalloc(&S.start_new, sizeof(int32_t) * (nkeys + 1)));
  SDM_CUDA_CHECK(cudaMalloc(&S.stay, sizeof(int32_t) * nkeys));
  SDM_CUDA_CHECK(cudaMalloc(&S.lower, sizeof(int32_t) * nkeys));
  SDM_CUDA_CHECK(cudaMallocHost(&S.h_nm, 2 * sizeof(int32_t)));
  S.order_known = false;
  SDM_CUDA_CHECK(cudaMalloc(&S.nsel, 2 * sizeof(int32_t)));
  SDM_CUDA_CHECK(cudaMalloc(&S.nlive, sizeof(int32_t)));
  SDM_CUDA_CHECK(cudaMalloc(&S.prec, sizeof(double) * IA * JA));
  SDM_CUDA_CHECK(cudaMalloc(&S.iarea, sizeof(double) * IA * JA));
  SDM_CUDA_CHECK(cudaMalloc(&S.rhow_old, sizeof(double) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.rhow_new, sizeof(double) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.ivolume, sizeof(double) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.ecoll, sizeof(float) * 22 * 17));
  SDM_CUDA_CHECK(cudaMalloc(&S.events, sizeof(unsigned long long)));
  SDM_CUDA_CHECK(cudaMalloc(&S.coal_flag, sizeof(int32_t) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.coal_cells, sizeof(int32_t) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.coal_n, sizeof(int32_t)));
  for (float4** p : {&S.mf.z, &S.mf.x, &S.mf.y}) SDM_CUDA_CHECK(cudaMalloc(p, sizeof(float4) * nc));
  {  // (k, i, j) of every cell for k_motion
    std::vector<unsigned long long> h(nc);
    for (int64_t c = 0; c < nc; ++c)
      h[c] = (unsigned long long)(c % KA) | (unsigned long long)((c / KA) % IA) << 16 |
             (unsigned long long)(c / (int64_t(KA) * IA)) << 40;
    unsigned long long* d = nullptr;
    SDM_CUDA_CHECK(cudaMalloc(&d, sizeof(unsigned long long) * nc));
    SDM_CUDA_CHECK(cudaMemcpy(d, h.data(), sizeof(unsigned long long) * nc, cudaMemcpyHostToDevice));
    S.mf.kij = d;
  }
  SDM_CUDA_CHECK(cudaMalloc(&S.mf.vt, sizeof(float) * nc * kVtCoefs));
  S.ready = true;
  report_memory("after the SDM setup");
}

// Stream of the OpenACC queue (acc_get_cuda_stream); all device work of SDM is queued on it.
void sdm_gpu_set_stream(intptr_t stream) { S.stream = reinterpret_cast<cudaStream_t>(stream); }

void sdm_gpu_finalize() {
  if (S.ready) free_state();
}

// Inverse cell volume (SDM grid) and inverse column area (IA*JA); host or device addresses.
void sdm_gpu_set_grid(const double* ivolume, const double* iarea) {
  SDM_CUDA_CHECK(cudaMemcpy(S.ivolume, ivolume, sizeof(double) * S.g.size(), cudaMemcpyDefault));
  SDM_CUDA_CHECK(cudaMemcpy(S.iarea, iarea, sizeof(double) * S.g.IA * S.g.JA, cudaMemcpyDefault));
}

// Copy the SDs from the CPU block layout to the device.
// Block b (0-based) holds CPU indices sst[b]..sen2[b] (1-based); its first cell has Fortran
// index (ksba, isba, jsba); positions are relative to the block centre (nzb/2, nxb/2, nyb/2)
// in fixed-point units stored as float. Empty slots carry kInvalid.
void sdm_gpu_load_blocks(int nb, const int* sst, const int* sen2, const int* ksba,
                         const int* isba, const int* jsba, int nzb, int nxb, int nyb,
                         const float* sdrk, const float* sdri, const float* sdrj,
                         const int64_t* sdn, const float* sdr, const float* sdasl) {
  std::vector<int32_t> cell;
  std::vector<uint64_t> pos;
  std::vector<int64_t> n;
  std::vector<float> r, asl;
  S.src_index.clear();
  S.src_block.clear();
  S.blk_z0.assign(nb, 0);
  S.blk_x0.assign(nb, 0);
  S.blk_y0.assign(nb, 0);
  const Grid& g = S.g;
  for (int b = 0; b < nb; ++b) {
    S.blk_z0[b] = (int64_t(ksba[b] - 1) + nzb / 2) * kQG;
    S.blk_x0[b] = (int64_t(isba[b] - 1) + nxb / 2) * kQG;
    S.blk_y0[b] = (int64_t(jsba[b] - 1) + nyb / 2) * kQG;
    for (int s = sst[b] - 1; s < sen2[b]; ++s) {
      if (sdrk[s] == kInvalid) continue;
      int64_t qz = S.blk_z0[b] + int64_t(sdrk[s]);
      int64_t qx = S.blk_x0[b] + int64_t(sdri[s]);
      int64_t qy = S.blk_y0[b] + int64_t(sdrj[s]);
      cell.push_back(int32_t(g.lin(qz >> kShiftBits, qx >> kShiftBits, qy >> kShiftBits)));
      pos.push_back(pack_pos(int(qz & (kQG - 1)), int(qx & (kQG - 1)), int(qy & (kQG - 1))));
      n.push_back(sdn[s]);
      r.push_back(sdr[s]);
      asl.push_back(sdasl[s]);
      S.src_index.push_back(s);
      S.src_block.push_back(b);
    }
  }
  S.num = int(cell.size());
  if (!S.cell) alloc_sd_arrays(S.num);  // sdm_gpu_init with fit = 1
  if (S.num > S.cap) {
    std::fprintf(stderr, "SDM_GPU: %d SDs exceed the capacity %d\n", S.num, S.cap);
    std::abort();
  }
  SDM_CUDA_CHECK(cudaMemcpy(S.cell, cell.data(), sizeof(int32_t) * S.num, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.pos, pos.data(), sizeof(uint64_t) * S.num, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.n, n.data(), sizeof(int64_t) * S.num, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.r, r.data(), sizeof(float) * S.num, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.asl, asl.data(), sizeof(float) * S.num, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.nlive, &S.num, sizeof(int32_t), cudaMemcpyHostToDevice));
  if (S.src) k_iota<<<blocks_for(S.num, 256), 256, 0, S.stream>>>(S.num, S.src);
  SDM_CUDA_CHECK(cudaGetLastError());
  S.sorted = false;
  S.cells_moved = false;
  S.motion_keys = false;
  S.order_known = false;
}

// Motion of all SDs for one microphysics step. The inputs are face velocities, their
// derivatives from get_derivative_of_velocity, and the air density, temperature and pressure
// used for the terminal velocity.
void sdm_gpu_motion(const double* velz, const double* velx, const double* vely,
                    const double* velz_dx, const double* velz_dy, const double* velx_dy,
                    const double* velx_dz, const double* vely_dx, const double* vely_dz,
                    const double* dens, const double* temp, const double* pres, double dt,
                    double dz, double dx, double dy, int do_precipitation, int wrap_x, int wrap_y) {
  const int64_t nc = S.g.size();
  const int th = 256;
  S.wrap_x = wrap_x != 0;
  S.wrap_y = wrap_y != 0;
  MotionInputs in{velz, velx, vely, velz_dx, velz_dy, velx_dy, velx_dz, vely_dx, vely_dz};
  k_scale_fields<<<blocks_for(nc, th), th, 0, S.stream>>>(nc, in, dt, dz, dx, dy, S.mf);
  if (S.num == 0) return;
  const float fac = float(1.0 / dz * dt * double(kQG));
  if (do_precipitation)
    k_vterm_coefs<<<blocks_for(nc, th), th, 0, S.stream>>>(nc, dens, temp, pres, S.mf.vt);
  // the count of the far movers for the exchange with other processes (sdm_gpu_boundary reads it)
  unsigned* far = nullptr;
  if (!(S.wrap_x && S.wrap_y)) {
    if (!S.far) SDM_CUDA_CHECK(cudaMalloc(&S.far, sizeof(unsigned)));
    SDM_CUDA_CHECK(cudaMemsetAsync(S.far, 0, sizeof(unsigned), S.stream));
    far = S.far;
  }
  // the sort keys of the boundary step (valid until the next sort), with the flags it will use
  const int64_t ncol = int64_t(S.g.IA) * S.g.JA;
  const bool flags = S.order_known && S.num >= moved_sort_min();
  k_motion<<<blocks_for(S.num, th), th, 0, S.stream>>>(S.g, S.mf, S.num, S.nlive, S.cell, S.pos,
                                                     S.r, do_precipitation ? S.mf.vt : nullptr, fac, S.cell_new,
                                                     S.wrap_x, S.wrap_y, far, S.key_in,
                                                     S.cell_start + nc + ncol, flags);
  SDM_CUDA_CHECK(cudaGetLastError());
  S.cells_moved = true;
  S.motion_keys = true;
  S.motion_key_flags = flags;
}

// Compare the device positions with the CPU positions after the same motion step.
// Returns the number of compared SDs, of SDs that differ, and the largest difference in
// fixed-point units (2^-21 cell).
void sdm_gpu_compare_positions(const float* sdrk, const float* sdri, const float* sdrj,
                               int* ncompared, int* ndiffer, int64_t* maxdiff) {
  if (!S.src) {
    std::fprintf(stderr, "SDM_GPU: comparisons need sdm_gpu_init with check = 1\n");
    std::abort();
  }
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  std::vector<int32_t> cell(S.num), src(S.num);
  std::vector<uint64_t> pos(S.num);
  SDM_CUDA_CHECK(cudaMemcpy(src.data(), S.src, sizeof(int32_t) * S.num, cudaMemcpyDeviceToHost));
  // after sdm_gpu_motion: the new cells, wrapped where the CPU version wraps only in its boundary step
  SDM_CUDA_CHECK(cudaMemcpy(cell.data(), S.cells_moved ? S.cell_new : S.cell, sizeof(int32_t) * S.num,
                            cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(pos.data(), S.pos, sizeof(uint64_t) * S.num, cudaMemcpyDeviceToHost));
  const Grid& g = S.g;
  int nd = 0;
  int64_t md = 0;
  for (int s = 0; s < S.num; ++s) {
    int64_t c = cell[s];
    int64_t k = c % g.KA, t = c / g.KA, i = t % g.IA, j = t / g.IA;
    int b = S.src_block[src[s]], q = S.src_index[src[s]];
    int64_t dz = (k * kQG + pos_z(pos[s]) - S.blk_z0[b]) - int64_t(sdrk[q]);
    int64_t dx = (i * kQG + pos_x(pos[s]) - S.blk_x0[b]) - int64_t(sdri[q]);
    int64_t dy = (j * kQG + pos_y(pos[s]) - S.blk_y0[b]) - int64_t(sdrj[q]);
    const int64_t lx = int64_t(g.IE - g.IS + 1) * kQG, ly = int64_t(g.JE - g.JS + 1) * kQG;
    if (S.cells_moved && S.wrap_x && std::llabs(dx) > lx / 2) dx -= dx > 0 ? lx : -lx;
    if (S.cells_moved && S.wrap_y && std::llabs(dy) > ly / 2) dy -= dy > 0 ? ly : -ly;
    int64_t d = std::max(std::llabs(dz), std::max(std::llabs(dx), std::llabs(dy)));
    if (d != 0) ++nd;
    if (d > md) md = d;
  }
  *ncompared = S.num;
  *ndiffer = nd;
  *maxdiff = md;
}

// Condensation / evaporation for one microphysics step. ss, eq_a and dtivfdk are the per-cell
// coefficients of sdm_condevp_calc_coef. Leaves the liquid water density before and after the
// step on the device (sdm_gpu_get_rhow).
void sdm_gpu_condensation(const float* ss, const float* eq_a, const float* dtivfdk, float aslion,
                          float aslmw, double one_pi, double rho_water) {
  const int64_t nc = S.g.size();
  const int th = 256;
  if (!S.sorted) sort_by_cell();
  CondParams p{};
  p.aslion = aslion;
  p.aslmw = aslmw;
  p.asl_ff_fac = (4.3E-6f * 1.0e18f) / 1.0e12f;  // ASL_FF [m3] -> [um3], [pg] -> [g]
  // the new radii go to the work array, which then becomes the radius array (r_old: the radii
  // before the step)
  k_condensation<<<blocks_for(S.num, kCondThreads), kCondThreads, 0, S.stream>>>(
      S.num, S.nlive, S.cell, S.asl, ss, eq_a, dtivfdk, p, S.r, S.r_old);
  std::swap(S.r, S.r_old);
  const double fac = 4.0 / 3.0 * one_pi * rho_water;
  k_rhow<<<blocks_for(nc * kRhowLanes, th), th, 0, S.stream>>>(nc, S.cell_start, S.n, S.r_old, S.r, S.ivolume, fac,
                                     S.rhow_old, S.rhow_new);
  SDM_CUDA_CHECK(cudaGetLastError());
}

// Compare the device radii and liquid water densities with the CPU results of the same step.
// rhow_old/rhow_new are full SDM-grid arrays; only the interior cells are compared.
void sdm_gpu_compare_condensation(const float* sdr, const double* rhow_old, const double* rhow_new,
                                  int* ncompared, int* ndiffer, float* max_rel_r,
                                  double* max_rel_rhow) {
  if (!S.src) {
    std::fprintf(stderr, "SDM_GPU: comparisons need sdm_gpu_init with check = 1\n");
    std::abort();
  }
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  std::vector<float> r(S.num);
  std::vector<int32_t> src(S.num);
  SDM_CUDA_CHECK(cudaMemcpy(r.data(), S.r, sizeof(float) * S.num, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(src.data(), S.src, sizeof(int32_t) * S.num, cudaMemcpyDeviceToHost));
  int nd = 0;
  float mr = 0.0f;
  for (int s = 0; s < S.num; ++s) {
    float rc = sdr[S.src_index[src[s]]];
    float d = std::fabs(r[s] - rc) / std::fabs(rc);
    if (r[s] != rc) ++nd;
    if (d > mr) mr = d;
  }
  const Grid& g = S.g;
  const int64_t nc = g.size();
  std::vector<double> wo(nc), wn(nc);
  SDM_CUDA_CHECK(cudaMemcpy(wo.data(), S.rhow_old, sizeof(double) * nc, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(wn.data(), S.rhow_new, sizeof(double) * nc, cudaMemcpyDeviceToHost));
  double dmax = 0.0, vmax = 0.0;
  for (int j = g.JS - 1; j < g.JE; ++j)
    for (int i = g.IS - 1; i < g.IE; ++i)
      for (int k = g.KS - 1; k < g.KE; ++k) {
        int64_t c = g.lin(k, i, j);
        dmax = std::max(dmax, std::max(std::fabs(wo[c] - rhow_old[c]), std::fabs(wn[c] - rhow_new[c])));
        vmax = std::max(vmax, std::max(std::fabs(rhow_old[c]), std::fabs(rhow_new[c])));
      }
  *ncompared = S.num;
  *ndiffer = nd;
  *max_rel_r = mr;
  *max_rel_rhow = vmax > 0.0 ? dmax / vmax : dmax;
}

// Collision efficiency table (ecoll_t(22,0:16) of sdm_coales_main), Philox seed, MPI rank and the counter of
// the first coalescence step of this run (0 from the initial time; after a restart, the steps already made, so
// that the random numbers of the run before are not used again).
void sdm_gpu_coalescence_setup(const float* ecoll_t, int seed, int rank, int64_t first_step) {
  SDM_CUDA_CHECK(cudaMemcpy(S.ecoll, ecoll_t, sizeof(float) * 22 * 17, cudaMemcpyHostToDevice));
  S.seed = uint32_t(seed);
  S.rank = uint32_t(rank);
  S.coal_step = uint32_t(first_step);
}

// Stochastic coalescence for one microphysics step. dens, temp and pres are the fields after
// the condensation update (for the terminal velocity and activation). SDs must still be
// sorted by cell (sdm_gpu_condensation). With with_totals, returns the totals of
// multiplicity and of multiplicity * r^3 before and after, and the number of coalescing pairs.
void sdm_gpu_coalescence(const double* dens, const double* temp, const double* pres, double dt,
                         float aslion, float aslmw, int all_cells, int with_totals,
                         double* n_before, double* n_after, double* m_before, double* m_after,
                         int64_t* events) {
  const int64_t nc = S.g.size();
  const int th = 256;
  auto totals = [&](double* tn, double* tm) {
    SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
    std::vector<int64_t> n(S.num);
    std::vector<float> r(S.num);
    SDM_CUDA_CHECK(cudaMemcpy(n.data(), S.n, sizeof(int64_t) * S.num, cudaMemcpyDeviceToHost));
    SDM_CUDA_CHECK(cudaMemcpy(r.data(), S.r, sizeof(float) * S.num, cudaMemcpyDeviceToHost));
    *tn = 0.0; *tm = 0.0;
    for (int s = 0; s < S.num; ++s) {
      *tn += double(n[s]);
      *tm += double(n[s]) * double(r[s]) * double(r[s]) * double(r[s]);
    }
  };
  // the cell index is built by the condensation; without it (MP_do_condensation = .false.) it is built here
  if (!S.sorted) sort_by_cell();
  if (with_totals) totals(n_before, m_before);
  k_vterm_coefs<<<blocks_for(nc, th), th, 0, S.stream>>>(nc, dens, temp, pres, S.mf.vt);
  SDM_CUDA_CHECK(cudaMemsetAsync(S.events, 0, sizeof(unsigned long long), S.stream));
  CoalParams p{};
  p.aslion = aslion;
  p.aslmw = aslmw;
  p.asl_ff_fac = (4.3E-6f * 1.0e18f) / 1.0e12f;
  p.curvef_fac = 3.3E-7f * 1.0e6f;  // CurveF [m K] -> [um K]
  p.dt = dt;
  p.all_cells = all_cells;
  p.k0 = S.seed;
  p.k1 = S.coal_step++;
  p.rank = S.rank;
  // the cells to coalesce, then one warp per listed cell (enough warps to fill the GPU once)
  k_coal_flags<<<blocks_for(nc * kFlagLanes, th), th, 0, S.stream>>>(nc, S.cell_start, temp, S.r, S.asl, p, S.coal_flag);
  thrust::counting_iterator<int32_t> it(0);
  size_t bytes = 0;
  cub::DeviceSelect::Flagged(nullptr, bytes, it, S.coal_flag, S.coal_cells, S.coal_n, int(nc), S.stream);
  ensure_cub(bytes);
  cub::DeviceSelect::Flagged(S.cub_tmp, bytes, it, S.coal_flag, S.coal_cells, S.coal_n, int(nc), S.stream);
  static int coal_blocks = 0;
  if (coal_blocks == 0) {
    int dev = 0, nsm = 0, per_sm = 0;
    SDM_CUDA_CHECK(cudaGetDevice(&dev));
    SDM_CUDA_CHECK(cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, dev));
    SDM_CUDA_CHECK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&per_sm, k_coalescence, 128, 0));
    coal_blocks = nsm * std::max(per_sm, 1);
  }
  // the removed key, moved with the flags of the keys of k_motion (no live SD had it in the last sort)
  const int32_t removed = int32_t(nc + int64_t(S.g.IA) * S.g.JA);
  k_coalescence<<<coal_blocks, 128, 0, S.stream>>>(S.coal_cells, S.coal_n, S.cell_start, S.ivolume, S.mf.vt,
                                                   S.ecoll, p, S.n, S.r, S.asl, S.pair, S.events,
                                                   S.motion_keys ? S.key_in : nullptr,
                                                   S.motion_key_flags ? (removed | kMovedBit) : removed);
  SDM_CUDA_CHECK(cudaGetLastError());
  if (with_totals) {
    SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
    unsigned long long ev = 0;
    SDM_CUDA_CHECK(cudaMemcpy(&ev, S.events, sizeof(ev), cudaMemcpyDeviceToHost));
    *events = int64_t(ev);
    totals(n_after, m_after);
  }
}

// Liquid water density before and after the last condensation step.
// Mass ratios of haze, cloud and rain droplets for the history (k_hydrometeors). dens, temp: SDM-grid
// fields; q: SDM-grid array (KA,IA,JA,3) that receives QH, QC, QR in its interior cells. Device
// addresses; launched on the stream without waiting.
// Number densities of haze, cloud and rain droplets and of the SDs for the history (k_numbers) into
// q(KA,IA,JA,4): NH, NC, NR, SND in the interior cells. Device addresses, launched without waiting.
void sdm_gpu_numbers(const double* dens, const double* temp, float rqc2qr, float aslion, float aslmw,
                     double* q) {
  if (!S.sorted) sort_by_cell();
  const Grid& g = S.g;
  const int64_t nc = g.size();
  const int64_t ncell = int64_t(g.KE - g.KS + 1) * (g.IE - g.IS + 1) * (g.JE - g.JS + 1);
  HydroParams p{};
  p.aslion = aslion;
  p.aslmw = aslmw;
  p.asl_ff_fac = (4.3E-6f * 1.0e18f) / 1.0e12f;  // as sdm_gpu_hydrometeors
  p.curvef_fac = 3.3E-7f * 1.0e6f;
  p.rqc2qr = rqc2qr;
  const int th = 128;
  k_numbers<<<blocks_for(ncell, th), th, 0, S.stream>>>(g, S.cell_start, S.n, S.r, S.asl, temp, dens, S.ivolume,
                                                       p, q, q + nc, q + 2 * nc, q + 3 * nc);
  SDM_CUDA_CHECK(cudaGetLastError());
}

void sdm_gpu_hydrometeors(const double* dens, const double* temp, float rqc2qr, float aslion,
                          float aslmw, double one_pi, double rho_water, double* q) {
  if (!S.sorted) sort_by_cell();
  const Grid& g = S.g;
  const int64_t nc = g.size();
  const int64_t ncell = int64_t(g.KE - g.KS + 1) * (g.IE - g.IS + 1) * (g.JE - g.JS + 1);
  HydroParams p{};
  p.aslion = aslion;
  p.aslmw = aslmw;
  p.asl_ff_fac = (4.3E-6f * 1.0e18f) / 1.0e12f;  // ASL_FF [m3] -> [um3], [pg] -> [g]
  p.curvef_fac = 3.3E-7f * 1.0e6f;              // CurveF [m K] -> [um K]
  p.rqc2qr = rqc2qr;
  p.rho_water = rho_water;
  p.one_pi = one_pi;
  const int th = 128;
  k_hydrometeors<<<blocks_for(ncell, th), th, 0, S.stream>>>(g, S.cell_start, S.n, S.r, S.asl, temp, dens,
                                                    S.ivolume, p, q, q + nc, q + 2 * nc);
  SDM_CUDA_CHECK(cudaGetLastError());
}

void sdm_gpu_get_rhow(double* rhow_old, double* rhow_new) {
  const int64_t nc = S.g.size();
  SDM_CUDA_CHECK(cudaMemcpyAsync(rhow_old, S.rhow_old, sizeof(double) * nc, cudaMemcpyDefault, S.stream));
  SDM_CUDA_CHECK(cudaMemcpyAsync(rhow_new, S.rhow_new, sizeof(double) * nc, cudaMemcpyDefault, S.stream));
}

// End of the microphysics step: lateral exchange with the neighbours of
// PRC_next_2Dtopology in the Fortran communicator comm_f, precipitation through the bottom
// (sflx_rain, IA*JA), removal above the top and of merged SDs, and the sort by cell.
void sdm_gpu_boundary(int comm_f, int west, int east, int south, int north, double dt,
                      double one_pi, double rho_water, double* sflx_rain) {
  const Grid& g = S.g;
  const int64_t nc = g.size(), ncol = int64_t(g.IA) * g.JA;
  const int th = 256;
  MPI_Comm comm = MPI_Comm_f2c(MPI_Fint(comm_f));
  int me = 0;
  MPI_Comm_rank(comm, &me);
  const bool local = west == me && east == me && south == me && north == me;
  const bool from_order = S.order_known && S.num >= moved_sort_min();
  const int P0 = S.num;  // places of the last sort (cell_start ends there)
  // the cells after the motion (sdm_gpu_motion; without it the cells are those of the last sort)
  const bool moved_now = S.cells_moved;
  const int32_t* cell_new = moved_now ? S.cell_new : S.cell;
  // the keys written by k_motion (and k_coalescence) when no sort moved the SDs since then
  auto keys_done = [&] { return moved_now && S.motion_keys && S.motion_key_flags == from_order; };
  if (local) {  // no other process: one pass
    if (S.num > 0 && !keys_done())
      k_boundary_local<<<blocks_for(S.num, th), th, 0, S.stream>>>(g, S.num, S.nlive, S.n, S.cell, cell_new,
                                                                  S.key_in, S.cell_start + nc + ncol, from_order);
    if (moved_now) std::swap(S.cell, S.cell_new);
    S.cells_moved = false;
    S.motion_keys = false;
  } else {
    if (!S.sorted) sort_by_cell();
    if (!S.cand) {
      SDM_CUDA_CHECK(cudaMalloc(&S.cand, sizeof(int32_t) * S.cap));
      const int64_t nk = g.KE - g.KS + 1, ni = g.IE - g.IS + 1, nj = g.JE - g.JS + 1;
      SDM_CUDA_CHECK(cudaMalloc(&S.edge_off, sizeof(int32_t) * (2 * nk * std::max(ni, nj) + 1)));
    }
    // periodic in a direction with one process: wrapped in k_motion, no exchange in that direction
    const bool wrap_x = west == me && east == me, wrap_y = south == me && north == me;
    if (moved_now && (wrap_x != S.wrap_x || wrap_y != S.wrap_y)) {
      std::fprintf(stderr, "SDM_GPU: the wraps of sdm_gpu_motion differ from the neighbours of the boundary step\n");
      std::abort();
    }
    if (S.num > 0 && !keys_done())
      k_normalize_keys<<<blocks_for(S.num, th), th, 0, S.stream>>>(g, S.num, S.nlive, S.n, S.cell, cell_new, S.key_in,
                                                                  from_order);
    if (moved_now) std::swap(S.cell, S.cell_new);
    S.cells_moved = false;
    S.motion_keys = false;
    // the live SDs only from here (the empty places behind them are refilled by received SDs)
    SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
    unsigned far = 0;  // counted by k_motion
    if (moved_now) SDM_CUDA_CHECK(cudaMemcpy(&far, S.far, sizeof(unsigned), cudaMemcpyDeviceToHost));
    if (far > 0) {
      std::fprintf(stderr, "SDM_GPU: %u SDs crossed a lateral face from a cell not next to it in one step "
                   "(a step must move an SD by less than one cell)\n", far);
      std::abort();
    }
    SDM_CUDA_CHECK(cudaMemcpy(&S.num, S.nlive, sizeof(int32_t), cudaMemcpyDeviceToHost));
    const int nlive_old = S.num;
    S.key_flags = from_order;  // for k_pack
    if (!wrap_x) exchange(comm, 0, west, east, S.num);
    if (!wrap_y) exchange(comm, 1, south, north, nlive_old);
    const int P = std::max(S.num, P0);
    if (S.num > nlive_old)
      k_keys_received<<<blocks_for(S.num - nlive_old, th), th, 0, S.stream>>>(g, nlive_old, S.num, S.cell, S.n,
                                                                             S.key_in, from_order);
    if (from_order) {
      sort_moved(S.key_in, nc + ncol + 1, P);
    } else {
      sort_by_key(S.key_in, nc + ncol + 1);
    }
    k_precipitation<<<blocks_for(ncol, th), th, 0, S.stream>>>(ncol, nc, S.cell_start, S.n, S.r, S.iarea,
                                                  4.0 / 3.0 * one_pi * rho_water / dt, S.prec);
    SDM_CUDA_CHECK(cudaMemcpyAsync(sflx_rain, S.prec, sizeof(double) * ncol, cudaMemcpyDefault, S.stream));
    SDM_CUDA_CHECK(cudaGetLastError());
    S.sorted = true;
    static bool reported = false;  // the work arrays of the sorts and the exchange are allocated by now
    if (!reported) { report_memory("after the first boundary step"); reported = true; }
    return;
  }
  if (from_order) sort_moved(S.key_in, nc + ncol + 1, S.num);
  else sort_by_key(S.key_in, nc + ncol + 1);
  k_precipitation<<<blocks_for(ncol, th), th, 0, S.stream>>>(ncol, nc, S.cell_start, S.n, S.r, S.iarea,
                                                4.0 / 3.0 * one_pi * rho_water / dt, S.prec);
  SDM_CUDA_CHECK(cudaMemcpyAsync(sflx_rain, S.prec, sizeof(double) * ncol, cudaMemcpyDefault, S.stream));
  SDM_CUDA_CHECK(cudaGetLastError());
  S.sorted = true;
  static bool reported = false;  // the work arrays of the sorts are allocated by now
  if (!reported) { report_memory("after the first boundary step"); reported = true; }
}

// Write the device SDs back into the CPU block layout (for history and restart output).
// Block b (0-based, b = bi + bj*nbx + bk*nbx*nby) uses CPU indices sst[b]..sen[b] (1-based).
// repack = 0 keeps the given ranges (the layout restart files are read with) and aborts if a
// block overflows; repack = 1 first sets contiguous ranges that fit the current numbers.
// Returns the last used index sen2[b] and the number of SDs sdvnum[b]; unused slots are empty.
void sdm_gpu_store_blocks(int nb, int nbz, int nbx, int nby, int repack, int* sst, int* sen,
                          const int* ksba, const int* isba, const int* jsba, int nzb, int nxb,
                          int nyb, float* sdrk, float* sdri, float* sdrj, int64_t* sdn, float* sdr,
                          float* sdasl, int* sen2, int* sdvnum) {
  const Grid& g = S.g;
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  SDM_CUDA_CHECK(cudaMemcpy(&S.num, S.nlive, sizeof(int32_t), cudaMemcpyDeviceToHost));
  const int num = S.num;  // live SDs only (the empty entries behind them are dropped)
  S.order_known = false;  // cell_start still counts the dropped entries
  // host copies (not initialised: every element is copied)
  std::unique_ptr<int32_t[]> cell(new int32_t[num]);
  std::unique_ptr<uint64_t[]> pos(new uint64_t[num]);
  std::unique_ptr<int64_t[]> n(new int64_t[num]);
  std::unique_ptr<float[]> r(new float[num]), asl(new float[num]);
  SDM_CUDA_CHECK(cudaMemcpy(cell.get(), S.cell, sizeof(int32_t) * num, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(pos.get(), S.pos, sizeof(uint64_t) * num, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(n.get(), S.n, sizeof(int64_t) * num, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(r.get(), S.r, sizeof(float) * num, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(asl.get(), S.asl, sizeof(float) * num, cudaMemcpyDeviceToHost));

  // The SDs go to the slots of their block in their order. Thread t takes the SDs of one range of
  // that order: it counts them per block, its slots in a block follow those of the threads before
  // it, and it fills them in its order, so the slots are those of one pass over all SDs.
  const int nt = int(std::max<int64_t>(1, std::min<int64_t>(host_threads(), num / 65536)));
  std::unique_ptr<int[]> blk(new int[num]);
  std::vector<int> cnt(size_t(nt) * nb, 0);
  parallel_ranges(num, nt, [&](int t, int64_t s0, int64_t s1) {
    int* ct = cnt.data() + size_t(t) * nb;
    for (int64_t s = s0; s < s1; ++s) {
      blk[s] = -1;
      if (n[s] <= 0) continue;
      const int64_t c = cell[s];
      const int64_t k = c % g.KA, u = c / g.KA, i = u % g.IA, j = u / g.IA;
      const int bk = int((k - (g.KS - 1)) / nzb), bi = int((i - (g.IS - 1)) / nxb),
                bj = int((j - (g.JS - 1)) / nyb);
      blk[s] = bi + bj * nbx + bk * nbx * nby;
      ++ct[blk[s]];
    }
  });
  std::vector<int> count(nb, 0), first(size_t(nt) * nb);
  for (int t = 0; t < nt; ++t)
    for (int b = 0; b < nb; ++b) count[b] += cnt[size_t(t) * nb + b];
  int used = 0;  // 0-based end of the repacked ranges
  if (repack) {
    for (int b = 0; b < nb; ++b) {
      sst[b] = used + 1;
      sen[b] = used + count[b];
      used += count[b];
    }
  }
  for (int b = 0; b < nb; ++b) {
    if (count[b] > sen[b] - (sst[b] - 1)) {
      std::fprintf(stderr, "SDM_GPU: block %d overflows its %d slots (raise sdm_extbuf)\n", b + 1,
                   sen[b] - sst[b] + 1);
      std::abort();
    }
    int q = sst[b] - 1;
    for (int t = 0; t < nt; ++t) {
      first[size_t(t) * nb + b] = q;
      q += cnt[size_t(t) * nb + b];
    }
  }
  if (S.store_slot.size() != size_t(num)) S.store_slot.resize(num);
  parallel_ranges(num, nt, [&](int t, int64_t s0, int64_t s1) {
    int* next = first.data() + size_t(t) * nb;
    for (int64_t s = s0; s < s1; ++s) {
      const int b = blk[s];
      if (b < 0) {
        S.store_slot[s] = -1;
        continue;
      }
      const int64_t c = cell[s];
      const int64_t k = c % g.KA, u = c / g.KA, i = u % g.IA, j = u / g.IA;
      const int q = next[b]++;
      sdrk[q] = float(k * kQG + pos_z(pos[s]) - (int64_t(ksba[b] - 1) + nzb / 2) * kQG);
      sdri[q] = float(i * kQG + pos_x(pos[s]) - (int64_t(isba[b] - 1) + nxb / 2) * kQG);
      sdrj[q] = float(j * kQG + pos_y(pos[s]) - (int64_t(jsba[b] - 1) + nyb / 2) * kQG);
      sdn[q] = n[s];
      sdr[q] = r[s];
      sdasl[q] = asl[s];
      S.store_slot[s] = q;
    }
  });
  // the unused slots of every block, and behind the repacked ranges
  parallel_ranges(nb, nt, [&](int, int64_t b0, int64_t b1) {
    for (int64_t b = b0; b < b1; ++b) {
      const int end = sst[b] - 1 + count[b];
      sen2[b] = end;
      sdvnum[b] = count[b];
      for (int q = end; q < sen[b]; ++q) {
        sdrk[q] = sdri[q] = sdrj[q] = kInvalid;
        sdn[q] = 0;
      }
    }
  });
  if (repack) {
    parallel_ranges(int64_t(S.slots) - used, nt, [&](int, int64_t q0, int64_t q1) {
      for (int64_t q = used + q0; q < used + q1; ++q) {
        sdrk[q] = sdri[q] = sdrj[q] = kInvalid;
        sdn[q] = 0;
      }
    });
  }
}

// Tracking numbers (SDM_FLAG_tracking). load_tracking takes them from the CPU block layout for
// the SDs of the last load_blocks; store_tracking writes them to the slots of the last store_blocks.
void sdm_gpu_load_tracking(const int* id, const int* irank, const int* prank) {
  if (!S.tid) {
    SDM_CUDA_CHECK(cudaMalloc(&S.tid, sizeof(int32_t) * S.cap));
    SDM_CUDA_CHECK(cudaMalloc(&S.tir, sizeof(int32_t) * S.cap));
    SDM_CUDA_CHECK(cudaMalloc(&S.tpr, sizeof(int32_t) * S.cap));
  }
  const int num = S.num;
  std::vector<int32_t> a(num), b(num), c(num);
  for (int s = 0; s < num; ++s) {
    const int q = S.src_index[s];
    a[s] = id[q]; b[s] = irank[q]; c[s] = prank[q];
  }
  SDM_CUDA_CHECK(cudaMemcpy(S.tid, a.data(), sizeof(int32_t) * num, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.tir, b.data(), sizeof(int32_t) * num, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.tpr, c.data(), sizeof(int32_t) * num, cudaMemcpyHostToDevice));
}

void sdm_gpu_store_tracking(int* id, int* irank, int* prank) {
  const int num = S.num;
  if (!S.tid || int(S.store_slot.size()) != num) {
    std::fprintf(stderr, "SDM_GPU: store_tracking needs load_tracking and a store_blocks before it\n");
    std::abort();
  }
  std::vector<int32_t> a(num), b(num), c(num);
  SDM_CUDA_CHECK(cudaMemcpy(a.data(), S.tid, sizeof(int32_t) * num, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(b.data(), S.tir, sizeof(int32_t) * num, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(c.data(), S.tpr, sizeof(int32_t) * num, cudaMemcpyDeviceToHost));
  for (int s = 0; s < num; ++s) {
    const int q = S.store_slot[s];
    if (q < 0) continue;
    id[q] = a[s]; irank[q] = b[s]; prank[q] = c[s];
  }
}

// The SDs of the SD history on the host (HistoryPick, all = 1: every live SD): the selected SDs of
// all blocks in the slots [0, nsel) of the CPU arrays (cap slots) in the order of the CPU block
// layout, counts[b] of them in block b. act (all = 1 only) gets the activation flags (1/0), and with
// track = 1 id, irank and prank the tracking numbers, after which the prank of every device SD
// becomes rank (as sdm_history_write does for the CPU arrays). temp: device address of the SDM-grid
// temperature. Returns nsel.
int sdm_gpu_history_sds(const double* temp, float aslion, float aslmw, int all, int nb, int nbx,
                        int nby, const int* ksba, const int* isba, const int* jsba, int nzb,
                        int nxb, int nyb, int cap, int* counts, float* sdrk, float* sdri,
                        float* sdrj, int64_t* sdn, float* sdr, float* sdasl, int8_t* act,
                        int* id, int* irank, int* prank, int track, int rank) {
  const Grid& g = S.g;
  const int num = S.num, th = 256;
  HydroParams hp{};
  hp.aslion = aslion;
  hp.aslmw = aslmw;
  hp.asl_ff_fac = (4.3E-6f * 1.0e18f) / 1.0e12f;  // as sdm_gpu_numbers
  hp.curvef_fac = 3.3E-7f * 1.0e6f;
  const HistoryPick pick{S.nlive, S.cell, S.n, S.r, S.asl, temp, hp, all != 0};
  // the selected SDs in their order
  size_t bytes = 0;
  thrust::counting_iterator<int32_t> it(0);
  cub::DeviceSelect::If(nullptr, bytes, it, S.sel, S.nsel, num, pick, S.stream);
  ensure_cub(bytes);
  cub::DeviceSelect::If(S.cub_tmp, bytes, it, S.sel, S.nsel, num, pick, S.stream);
  SDM_CUDA_CHECK(cudaMemcpyAsync(S.h_nm, S.nsel, sizeof(int32_t), cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  const int nsel = *S.h_nm;
  if (nsel > cap) {
    std::fprintf(stderr, "SDM_GPU: %d SDs for the SD history, the CPU arrays have %d slots\n", nsel, cap);
    std::abort();
  }
  if (S.hist_nb != nb) {
    cudaFree(S.hist_blk);
    SDM_CUDA_CHECK(cudaMalloc(&S.hist_blk, sizeof(int32_t) * 3 * nb));
    S.hist_nb = nb;
  }
  SDM_CUDA_CHECK(cudaMemcpy(S.hist_blk, ksba, sizeof(int32_t) * nb, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.hist_blk + nb, isba, sizeof(int32_t) * nb, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.hist_blk + 2 * nb, jsba, sizeof(int32_t) * nb, cudaMemcpyHostToDevice));
  const BlockLayout L{nbx, nby, nzb, nxb, nyb, S.hist_blk, S.hist_blk + nb, S.hist_blk + 2 * nb};
  // stable sort by block (the slots of sdm_gpu_store_blocks) and the start of every block
  int bits = 1;
  while ((1 << bits) < nb) ++bits;
  int32_t *key = S.key_tmp, *key_sorted = S.pair, *idx_sorted = S.perm;  // work arrays of the full sort
  if (nsel > 0) {
    k_history_keys<<<blocks_for(nsel, th), th, 0, S.stream>>>(g, L, nsel, S.sel, S.cell, key);
    cub::DeviceRadixSort::SortPairs(nullptr, bytes, key, key_sorted, S.sel, idx_sorted, nsel, 0, bits, S.stream);
    ensure_cub(bytes);
    cub::DeviceRadixSort::SortPairs(S.cub_tmp, bytes, key, key_sorted, S.sel, idx_sorted, nsel, 0, bits, S.stream);
  }
  k_key_starts<<<blocks_for(int64_t(nb) + 1, th), th, 0, S.stream>>>(nsel, nb, key_sorted, S.mstart);
  std::vector<int32_t> start(size_t(nb) + 1);
  SDM_CUDA_CHECK(cudaMemcpyAsync(start.data(), S.mstart, sizeof(int32_t) * (nb + 1), cudaMemcpyDeviceToHost, S.stream));
  // attributes and positions in chunks
  const bool with_ids = track != 0 && S.tid;
  if (nsel > 0 && !S.hist_stage) SDM_CUDA_CHECK(cudaMalloc(&S.hist_stage, kHistBytes * kHistChunk));
  char* w = static_cast<char*>(S.hist_stage);
  HistoryOut o{};
  o.n = reinterpret_cast<int64_t*>(w);
  float* f = reinterpret_cast<float*>(w + 8 * size_t(kHistChunk));
  o.rk = f; o.ri = f + kHistChunk; o.rj = f + 2 * kHistChunk; o.r = f + 3 * kHistChunk; o.asl = f + 4 * kHistChunk;
  int32_t* ids = reinterpret_cast<int32_t*>(f + 5 * kHistChunk);
  if (with_ids) { o.id = ids; o.irank = ids + kHistChunk; o.prank = ids + 2 * kHistChunk; }
  if (all) o.act = reinterpret_cast<int8_t*>(ids + 3 * kHistChunk);
  for (int off = 0; off < nsel; off += kHistChunk) {
    const int m = std::min(kHistChunk, nsel - off);
    k_history_gather<<<blocks_for(m, th), th, 0, S.stream>>>(g, L, pick, m, idx_sorted + off, S.pos,
                                                            S.tid, S.tir, S.tpr, o);
    SDM_CUDA_CHECK(cudaGetLastError());
    auto get = [&](void* dst, const void* src, size_t bytes1) {
      SDM_CUDA_CHECK(cudaMemcpyAsync(dst, src, bytes1 * m, cudaMemcpyDeviceToHost, S.stream));
    };
    get(sdn + off, o.n, 8);
    get(sdrk + off, o.rk, 4); get(sdri + off, o.ri, 4); get(sdrj + off, o.rj, 4);
    get(sdr + off, o.r, 4); get(sdasl + off, o.asl, 4);
    if (with_ids) { get(id + off, o.id, 4); get(irank + off, o.irank, 4); get(prank + off, o.prank, 4); }
    if (all) get(act + off, o.act, 1);
  }
  if (with_ids) k_set_prank<<<blocks_for(num, th), th, 0, S.stream>>>(num, S.tpr, rank);
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  SDM_CUDA_CHECK(cudaGetLastError());
  for (int b = 0; b < nb; ++b) counts[b] = start[b + 1] - start[b];
  return nsel;
}

}  // extern "C"
