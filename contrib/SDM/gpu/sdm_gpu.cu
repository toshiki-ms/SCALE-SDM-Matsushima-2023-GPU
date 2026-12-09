// GPU (CUDA C++) implementation of the super-droplet method in SCALE-RM.
//
// Positions: every super-droplet (SD) stores the 0-based linear index of its cell in the
// full SDM grid array (k + KA*(i + IA*j), halo included), the index of that cell in its block
// (lcell), and its position relative to the lower corner of the cell in fixed-point units of
// 2^-21 cell, the same quantisation as QGRID in the CPU version. The cell is the one at the start
// of the step: motion changes only the relative position, which may then leave [0, 2^21); the cell
// is updated in the boundary step at the end of the step (as in the CPU version, where idx is updated
// in sdm_boundary).
//
// Grid fields: the interface takes device addresses of full SDM-grid arrays (Fortran order,
// passed with OpenACC host_data use_device), except where a function says otherwise. The device
// work is queued on the stream of the OpenACC queue (sdm_gpu_set_stream) and the functions return
// without waiting, so the OpenACC code before and after is ordered with it on the device. Only the
// functions that hand values to the host (output, check mode, totals, the MPI exchange) wait.
//
// Layout (Matsushima et al. 2023, Sects. 3.3.1, 3.3.4 and 3.3.5): the interior cells are divided
// into blocks of bz x bx x by cells (4 x 4 x 4 by default), and the SDs of a block are kept in its own
// segment of slots [bseg[b], bseg[b] + bcap[b]), the live ones in [bseg[b], bseg[b] + bcnt[b]) and the
// other slots empty (n = 0). At the end of a step only the SDs that leave their block (to a
// neighbouring block, another process, the ground, or removed) are moved: they go to the free slots
// of their new block, and the last SDs of a block that lost more than it gained fill its holes. The SDs
// that stay are not moved, and the SDs of a block are not sorted by cell every step: the kernels per
// block keep the sums of its cells in shared memory (liquid water, cloud flags), and an index (ord)
// lists the slots of a block by cell where the SDs of a cell are needed together (coalescence, only
// in the blocks with coalescence, and output). Every kDefragSteps steps the SDs of every block are
// rewritten in cell order.

#include <cub/device/device_partition.cuh>
#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_scan.cuh>
#include <cub/device/device_select.cuh>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/discard_iterator.h>
#include <cuda_runtime.h>
#include <math_constants.h>
#include <mpi.h>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <thread>
#include <type_traits>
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

// An SD that leaves its block, between the motion and the boundary step (staged) and in the exchange with
// other processes: the cell (full-grid index after the motion), the position in it and the attributes.
struct Mover {
  int32_t cell, src;             // src: check mode only (origin in the CPU block layout)
  uint64_t pos;
  int64_t n;
  float r, asl;
  int32_t id, irank, prank, pad; // tracking numbers (zero without tracking)
};

struct State {
  bool ready = false;
  Grid g{};
  int cap = 0;    // SD slots on the device (all block segments)
  int slots = 0;  // SD slots of the CPU arrays (sdm_gpu_store_blocks clears the unused ones)
  bool check = false;  // keep the source of every SD (src)
  int num = 0;   // = cap: host loops over all slots (the empty ones have n = 0)
  cudaStream_t stream = 0;       // stream of the OpenACC queue (sdm_gpu_set_stream)
  // blocks: bz x bx x by cells (ncb <= kMaxBlockCells), nbz x nbx x nby of them, b = bk + nbz*(bi + nbx*bj)
  int bz = 0, bx = 0, by = 0, ncb = 0, nbz = 0, nbx = 0, nby = 0, nb = 0;
  int32_t *bseg = nullptr;       // first slot of every block (nb + 1)
  int32_t *bcap = nullptr;       // slots of every block
  int32_t *bcnt = nullptr;       // live SDs of every block
  int32_t *bnew = nullptr;       // their number after the boundary step (work)
  int32_t *lstart = nullptr;     // per block: the range of its movers in the mover list (2 nb, work)
  int max_bcap = 0;              // largest bcap at the load (launch sizes; the last chunk takes the rest)
  int cmax = 0;                  // most slots a block may get (relayout; shared memory of k_block_permute)
  int32_t *nseg = nullptr;       // the new segments of a relayout (nb + 1, work)
  int32_t *ncap = nullptr;       // their slots (nb, work)
  int32_t *rl = nullptr;         // [0]: a relayout in this step, [1]: the blocks k_block_order takes then (nb or 0)
  std::vector<int32_t> h_bbuf;   // the density-proportional buffer of every block (sdm_gpu_set_buffer)
  int32_t *bbuf = nullptr;       // its device copy (nb)
  int fixed = 0;                 // the fixed free slots of every block (block_slots), set at the load
  int32_t *cblk = nullptr;       // per cell of the full grid: its block, or -1 outside the interior
  int32_t *clocal = nullptr;     // per cell: its index in the block
  int32_t *bcell = nullptr;      // per block and index (nb * ncb): the full-grid cell, or -1
  // SD attributes (cap slots)
  int32_t *cell = nullptr;
  uint64_t *pos = nullptr;       // fractions in the cell (pack_pos)
  int64_t *n = nullptr;
  float *r = nullptr, *asl = nullptr;
  // tracking numbers (SDM_FLAG_tracking; nullptr when off): sdtrackid%id, %irank, %prank
  int32_t *tid = nullptr, *tir = nullptr, *tpr = nullptr;
  int32_t *src = nullptr;        // check mode only (else nullptr): index in src_index/src_block of each SD
  std::vector<int> store_slot;   // CPU slot (0-based) of every device slot in the last store_blocks
  std::vector<int> load_src;     // load index (src_index) of every device slot after sdm_gpu_load_blocks, -1: empty
  float *r_old = nullptr;        // radius before the last condensation step (sdm_gpu_condensation swaps it with r)
  int32_t *cell_new = nullptr;   // cells after the motion of the step (valid while cells_moved)
  // the cell of every SD as its index in the block (paper Sect. 3.3.2: the information of the block is not
  // kept per SD), before and after the motion; read by the kernels per block instead of cell
  uint8_t *lcell = nullptr, *lcell_new = nullptr;
  bool cells_moved = false;      // sdm_gpu_motion ran since the last boundary step
  bool wrap_x = false, wrap_y = false;  // the wraps of the last sdm_gpu_motion
  uint8_t *mflag = nullptr;      // per slot: the SD leaves its block (k_motion) or was removed (k_coalescence)
  // the slots of every block by cell (k_block_order): ord[cstart[c], cend[c]) are the slots of cell c
  int32_t *ord = nullptr;
  int32_t *cstart = nullptr, *cend = nullptr;  // per cell of the full grid (0, 0 outside the interior)
  bool ord_valid = false;        // ord describes the current cells of the SDs
  int64_t steps = 0;             // microphysics steps since the initial time (sdm_gpu_coalescence_setup, defrag_blocks)
  // movers of the boundary step: their slots (in slot order), staged copies with their keys
  int32_t *sel = nullptr;        // work (cap): mover slots, selected SDs of the SD history
  int32_t *nsel = nullptr;       // device counts: [0] movers (or selected SDs), [2], [3] the faces of the exchange
  int32_t *h_nm = nullptr;       // numbers read on the host (pinned, 2)
  Mover *stage = nullptr;        // staged movers, then the SDs received from other processes
  int32_t *skey = nullptr, *skey_sorted = nullptr, *sidx = nullptr, *sidx_sorted = nullptr;
  int32_t *slo = nullptr, *shi = nullptr;  // stage entries that leave through the lower/upper face
  int stage_cap = 0;
  int32_t *kstart = nullptr;     // starts of the keys in the sorted stage (nkeys + 1)
  int32_t *flags = nullptr;      // device: problems of this step (Flag)
  int32_t *h_flags = nullptr;    // pinned copies of the flags of two steps (2 * kNumFlags)
  cudaEvent_t flag_ev[2] = {};   // their copies done
  bool flag_pending[2] = {false, false};
  int flag_slot = 0;
  std::vector<int32_t> h_cblk, h_clocal;  // host copies of cblk and clocal (build_layout)
  unsigned *far = nullptr;       // SDs that crossed a face from a cell not next to it (error)
  void *cub_tmp = nullptr;
  size_t cub_bytes = 0;
  // condensation outputs per cell
  double *rhow_old = nullptr, *rhow_new = nullptr;
  double *ivolume = nullptr;     // inverse cell volume (copy, sdm_gpu_set_grid)
  // coalescence
  float *ecoll = nullptr;        // collision efficiency table ecoll_t(22,0:16), Fortran order
  int32_t *pair = nullptr;       // random permutation of the SDs within each cell (local index), by ord place
  unsigned long long *events = nullptr;  // number of pairs that coalesced (diagnostic)
  float *erow = nullptr;         // per column k of ecoll_t: its largest efficiency (bound of the substeps)
  double *coal_stats = nullptr;  // since the start of the run: pairs capped, collisions lost by the cap,
                                 // cells with substeps, substeps beyond the first (sdm_gpu_coalescence_stats)
  unsigned int *coal_maxsub = nullptr;  // largest number of substeps of a cell
  int32_t *coal_flag = nullptr;  // per cell: coalescence this step (k_block_flags, k_cell_flags)
  int32_t *cell_count = nullptr; // per cell: SDs, from k_block_rhow (for k_cell_flags)
  float *act_bound = nullptr;    // per cell: an SD of it is an activated droplet for eq_ia below this (k_block_rhow)
  bool cell_stats = false;       // cell_count and act_bound describe the SDs of this step
  int32_t *coal_cells = nullptr; // the flagged cells, in order
  int32_t *coal_n = nullptr;     // their number (device scalar)
  int32_t *bflag = nullptr;      // per block: a cell of it coalesces this step
  int32_t *blist = nullptr;      // those blocks (nb), their number in coal_n + 1
  uint32_t seed = 0;             // Philox key
  uint32_t coal_step = 0;        // Philox key: coalescence call counter
  uint32_t rank = 0;             // Philox counter word: MPI rank
  // boundary exchange
  void *pack_send = nullptr, *pack_recv = nullptr;  // packed SDs (device)
  int send_cap = 0, recv_cap = 0;  // capacity of the pack buffers (SDs)
  double *prec = nullptr;        // precipitation per column (device, IA*JA)
  double *iarea = nullptr;       // inverse column area (device, IA*JA)
  // grid work
  MotionFields mf{};
  // check mode: origin of every device SD in the CPU block layout
  std::vector<int> src_index;    // 0-based index in the CPU SD arrays
  std::vector<int> src_block;    // 0-based CPU block
  std::vector<int64_t> blk_z0, blk_x0, blk_y0;  // block-centre origin, fixed-point units
  // SD history (sdm_gpu_history_stage)
  int32_t *hist_blk = nullptr;   // ksba, isba, jsba of the CPU blocks (3 * hist_nb)
  int32_t *hist_key = nullptr, *hist_key_sorted = nullptr, *hist_idx = nullptr, *hist_start = nullptr;
  int hist_nb = 0, hist_cap = 0;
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

// Destination key of an SD that leaves its block, from its cell after the motion (KA-fastest full-array
// index c) and its multiplicity ns: its new block b in [0, nb); nb + column (i + IA*j) below the bottom
// (precipitation); nb + IA*JA removed (above the top or merged); nb + IA*JA + 1 out of the interior through
// a lateral face (exchange with another process). An SD that left through a lateral face and the bottom
// is exchanged too: the process that owns its column counts it as precipitation (as the CPU version, which
// exchanges in x and y before the bottom).
__device__ __forceinline__ int32_t dest_key(const Grid& g, const int32_t* __restrict__ cblk, int nb,
                                           int64_t c, int64_t ns) {
  const int64_t ncol = int64_t(g.IA) * g.JA;
  const int64_t k = c % g.KA, t = c / g.KA;
  if (ns <= 0 || k > g.KE - 1) return int32_t(nb + ncol);
  const int64_t i = t % g.IA, j = t / g.IA;
  if (i < g.IS - 1 || i > g.IE - 1 || j < g.JS - 1 || j > g.JE - 1) return int32_t(nb + ncol + 1);
  if (k < g.KS - 1) return int32_t(nb + t);
  const int b = cblk[c];
  return b >= 0 ? b : int32_t(nb + ncol + 1);
}

// Displacement (fixed-point units per step) in cell c (KA-fastest index of the full array) at the fractions
// sz, sx, sy of the cell.
__device__ __forceinline__ void interpolate_cell(const Grid& g, const MotionFields& mf, int c, float sz, float sx,
                                                 float sy, float& dz, float& dx, float& dy) {
  const int cz = c - 1;              // lower z face of the cell
  const int cx = c - g.KA;           // west x face
  const int cy = c - g.KA * g.IA;    // south y face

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
__device__ __forceinline__ float frac_units(int f) { return float(f) * (1.0f / float(kQG)); }
// ... at the fixed-point position (qz, qx, qy) of the full array (below 2^31 in every direction)
__device__ __forceinline__ void interpolate(const Grid& g, const MotionFields& mf, int qz, int qx, int qy,
                                            float& dz, float& dx, float& dy) {
  const int m = int(kQG - 1);
  const int c = (qz >> kShiftBits) + g.KA * ((qx >> kShiftBits) + g.IA * (qy >> kShiftBits));
  interpolate_cell(g, mf, c, frac_units(qz & m), frac_units(qx & m), frac_units(qy & m), dz, dx, dy);
}

// Problems found on the device, read by the host one step later (sdm_gpu_boundary): a block without
// free slots, nearly full (the device rebuilds the layout in the same step; the host only reports it),
// too many movers for the stage, an SD that moved beyond the neighbouring blocks, a relayout that did
// not fit (more slots than allocated, or a block beyond cmax).
enum Flag { kFlagFull = 0, kFlagNearlyFull = 1, kFlagStage = 2, kFlagFar = 3, kFlagLimit = 4, kNumFlags = 5 };

// Kernels over the SDs of every block: grid (nb, chunks); CUDA block (b, q) takes the live SDs
// [q * kChunk, (q + 1) * kChunk) of block b.
constexpr int kChunk = 1024;
struct BlockRange {
  int s0, s1;  // slots [s0, s1)
  __device__ BlockRange(const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt) {
    const int b = blockIdx.x;
    const int first = bseg[b], cnt = bcnt[b];
    s0 = first + int(blockIdx.y) * kChunk;
    // the last chunk takes the rest: a relayout may give a block more slots than the grid had at the load
    s1 = first + (blockIdx.y + 1 == gridDim.y ? cnt : min(cnt, int(blockIdx.y + 1) * kChunk));
  }
};

// vt_coef (k_vterm_coefs; nullptr: no terminal velocity), r and vt_fac give the terminal
// displacement of the SD. Ends with the boundary step of the positions: the new cell (cell_new;
// cell keeps the cell before the step for the condensation and coalescence) and the fraction in
// [0, 2^21), the periodic wrap in the directions in which the process is its own neighbour
// (wrap_x, wrap_y), and, with far, the count of the SDs that left the interior across a lateral face
// from a cell not next to it (the exchange takes the SDs that left from the cells next to the faces
// only). An SD whose new cell is not in its block is flagged (mflag) for the boundary step.
// Held to 40 registers (6 blocks of 256 threads per SM).
__global__ void __launch_bounds__(256, 6)
k_motion(Grid g, MotionFields mf, const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt,
         const int32_t* __restrict__ cblk, const int32_t* __restrict__ cell, uint64_t* __restrict__ pos,
         const float* __restrict__ r, const float* __restrict__ vt_coef, float vt_fac,
         int32_t* __restrict__ cell_new, bool wrap_x, bool wrap_y, unsigned* __restrict__ far,
         uint8_t* __restrict__ mflag, int nbz, int nbx, int nby, int32_t* __restrict__ flags,
         const int32_t* __restrict__ clocal, uint8_t* __restrict__ lcell_new) {
  const BlockRange br(bseg, bcnt);
  const int home = blockIdx.x;
  for (int s = br.s0 + threadIdx.x; s < br.s1; s += blockDim.x) {
    const int c = cell[s];
    const unsigned long long kij = mf.kij[c];
    const int k = int(kij & 0xffff), i = int((kij >> 16) & 0xffffff), j = int(kij >> 40);
    const uint64_t p0 = pos[s];
    const int fz = pos_z(p0), fx = pos_x(p0), fy = pos_y(p0);
    const float vt = vt_coef ? terminal_displacement(vt_coef + int64_t(c) * kVtCoefs, r[s], vt_fac) : 0.0f;

    // fixed-point positions in the full array in 32 bits (below 2^28; the shift and the mask keep their
    // meaning for negative values); the first stage is in the SD's own cell
    float dz, dx, dy;
    interpolate_cell(g, mf, c, frac_units(fz), frac_units(fx), frac_units(fy), dz, dx, dy);
    const int qz0 = k * int(kQG) + fz, qx0 = i * int(kQG) + fx, qy0 = j * int(kQG) + fy;
    // vt is rounded on its own, as when it was read from memory: the subtraction must not be merged
    // with its last multiplication into a multiply-add
    interpolate(g, mf, qz0 + int(roundf(__fsub_rn(dz, vt) * 0.5f)), qx0 + int(roundf(dx * 0.5f)),
                qy0 + int(roundf(dy * 0.5f)), dz, dx, dy);
    const int q32z = qz0 + int(roundf(__fsub_rn(dz, vt))), q32x = qx0 + int(roundf(dx)),
              q32y = qy0 + int(roundf(dy));
    // the new cell from the old one and the change of the indices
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
    lcell_new[s] = uint8_t(clocal[cn]);  // for an SD that leaves the block, set again in k_block_fill
    if (cn == c) continue;
    const int bd = cblk[cn];  // -1 outside the interior
    if (bd == home) continue;
    mflag[s] = 1;
    if (bd >= 0) {  // into a block: one of the neighbours (k_block_fill looks there only)
      const int dk = bd % nbz - home % nbz;
      int di = (bd / nbz) % nbx - (home / nbz) % nbx, dj = bd / (nbz * nbx) - home / (nbz * nbx);
      if (wrap_x && (di == nbx - 1 || di == 1 - nbx)) di = 1;
      if (wrap_y && (dj == nby - 1 || dj == 1 - nby)) dj = 1;
      if (dk < -1 || dk > 1 || di < -1 || di > 1 || dj < -1 || dj > 1) flags[kFlagFar] = 1;
    }
  }
}

__global__ void k_iota_from(int num, int first, int32_t* __restrict__ v) {
  const int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s < num) v[s] = first + s;
}

// Start offsets of the keys 0..nkeys in sorted keys, one thread per key by binary search:
// start[c] = the first s with min(key[s], nkeys) >= c.
__global__ void k_key_starts(int num, int64_t nkeys, const int32_t* __restrict__ key,
                             int32_t* __restrict__ start) {
  const int64_t c = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (c > nkeys) return;
  int lo = 0, hi = num;
  while (lo < hi) {
    const int mid = (lo + hi) >> 1;
    if ((int64_t(key[mid]) < nkeys ? int64_t(key[mid]) : nkeys) < c) lo = mid + 1;
    else hi = mid;
  }
  start[c] = lo;
}

// ---------------------------------------------------------------------------------------------
// The slots of a block by cell (paper Sect. 3.3.4: the attributes are not sorted, only the cell indices of
// a block, and only where needed: the blocks with coalescence in a step, all blocks for output, a relayout).
// One CUDA block per SDM block, or a smaller grid that loops over them (list: the blocks, nullptr for all;
// nlist their number on the device, nullptr: the grid size). The SDs are
// counted per cell, then ranked in tiles of 256 slots in slot order (the groups of equal cells of a warp by
// match_any; stable), so that ord[cstart[c], cend[c]) lists the slots of cell c in slot order.
constexpr int kMaxBlockCells = 256;
constexpr int kOrderThreads = 256;
constexpr int kOrderWarps = kOrderThreads / 32;

__global__ void __launch_bounds__(kOrderThreads)
k_block_order(const int32_t* __restrict__ list, const int32_t* __restrict__ nlist,
              const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt,
              const int32_t* __restrict__ bcell, int ncb, const uint8_t* __restrict__ lcell,
              int32_t* __restrict__ ord, int32_t* __restrict__ cstart, int32_t* __restrict__ cend) {
  __shared__ int cnt[kMaxBlockCells], base[kMaxBlockCells];
  __shared__ int wcnt[kOrderWarps][kMaxBlockCells];
  const int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
  const int nl = nlist ? *nlist : int(gridDim.x);
  for (int i = blockIdx.x; i < nl; i += gridDim.x) {  // a smaller grid takes several blocks each
    const int b = list ? list[i] : i;
    const int first = bseg[b], count = bcnt[b];
    for (int l = tid; l < kMaxBlockCells; l += kOrderThreads) {
      cnt[l] = 0;
      for (int w = 0; w < kOrderWarps; ++w) wcnt[w][l] = 0;
    }
    __syncthreads();
    for (int q0 = 0; q0 < count; q0 += kOrderThreads) {  // one atomic per group of equal cells of a warp
      const int q = q0 + tid;
      const int l = q < count ? int(lcell[first + q]) : -1;
      const unsigned peers = __match_any_sync(0xffffffffu, l);
      if (l >= 0 && (peers & ((1u << lane) - 1u)) == 0) atomicAdd(&cnt[l], __popc(peers));
    }
    __syncthreads();
    if (tid == 0) {
      int sum = 0;
      for (int l = 0; l < ncb; ++l) { base[l] = sum; sum += cnt[l]; }
    }
    __syncthreads();
    for (int l = tid; l < ncb; l += kOrderThreads) {
      const int c = bcell[int64_t(b) * ncb + l];
      if (c >= 0) { cstart[c] = first + base[l]; cend[c] = first + base[l] + cnt[l]; }
    }
    const unsigned lt = (1u << lane) - 1u;
    for (int t0 = 0; t0 < count; t0 += kOrderThreads) {
      const int q = t0 + tid;
      const bool live = q < count;
      const int s = first + q;
      const int l = live ? int(lcell[s]) : -1;
      const unsigned peers = __match_any_sync(0xffffffffu, l);
      const int rank = __popc(peers & lt);
      if (live && (peers & lt) == 0) wcnt[warp][l] = __popc(peers);
      __syncthreads();
      if (live) {
        int off = base[l] + rank;
        for (int w = 0; w < warp; ++w) off += wcnt[w][l];
        ord[first + off] = s;
      }
      __syncthreads();
      for (int m = tid; m < ncb; m += kOrderThreads) {
        int add = 0;
        for (int w = 0; w < kOrderWarps; ++w) { add += wcnt[w][m]; wcnt[w][m] = 0; }
        base[m] += add;
      }
      __syncthreads();
    }
    __syncthreads();  // the shared counts before the next block
  }
}

// The SDs of every block rewritten in the order of ord (by cell; paper Sect. 3.3.5: "the SD movement and
// sorting with blocks as a key may cause defragmenting"; here every kDefragSteps steps): the SDs that change
// their cell within a block stay in their slots, so the cells of a block mix in its slots over the steps,
// which slows the kernels per cell and per chunk of slots. One CUDA block per SDM block, the attributes of
// one size per launch through shared memory (count * size bytes, so that the 4- and 1-byte attributes run
// with more CUDA blocks per SM).
template <class T, int NA>
__global__ void k_block_permute(const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt,
                                const int32_t* __restrict__ ord, T* a0, T* a1, T* a2, T* a3, T* a4) {
  extern __shared__ uint64_t permute_smem[];
  T* sm = reinterpret_cast<T*>(permute_smem);
  const int b = blockIdx.x;
  const int first = bseg[b], count = bcnt[b];
  T* const arr[5] = {a0, a1, a2, a3, a4};
#pragma unroll
  for (int m = 0; m < NA; ++m) {
    T* a = arr[m];
    if (!a) continue;  // uniform over the block
    for (int q = threadIdx.x; q < count; q += blockDim.x) sm[q] = a[first + q];
    __syncthreads();
    for (int q = threadIdx.x; q < count; q += blockDim.x) a[first + q] = sm[ord[first + q] - first];
    __syncthreads();
  }
}

// Slots of a block with c SDs: the SDs, the buffer of the paper's CPU blocks for the block (bbuf: sdm_extbuf % of
// the SDs of the whole height, distributed proportional to the air density, sdm_gpu_set_buffer), and a fixed
// part for all blocks (S.fixed: an eighth of the mean SDs per block at the load), a multiple of 32. The fixed
// part covers what the density-proportional buffer does not: the SDs that updrafts lift into the empty blocks
// above the initial SDs, and the rain that gathers in the lowest blocks.
__host__ __device__ inline int64_t block_slots(int64_t c, int64_t bbuf, int64_t fixed) {
  return (c + bbuf + fixed + 31) / 32 * 32;
}

// Relayout on the device (paper Sect. 3.3.5: the block sizes adapted to the numbers of SDs). The kernels
// run in every boundary step and return at once unless the fill of the step found a nearly full block
// (k_relayout_plan sets rl[0]); the host neither waits nor decides, and the arrays keep their addresses.
// New segments as at the load (block_slots), at most cmax; one CUDA block, sums and scans in a fixed order.
__global__ void __launch_bounds__(1024)
k_relayout_plan(int32_t* __restrict__ flags, const int32_t* __restrict__ bcnt, const int32_t* __restrict__ bbuf,
                int fixed, int nb, int cap, int cmax, int32_t* __restrict__ nseg, int32_t* __restrict__ ncap,
                int32_t* __restrict__ rl) {
  __shared__ int buf[2][1024];
  __shared__ int carry, bad;
  const int tid = threadIdx.x;
  if (flags[kFlagNearlyFull] == 0) {
    if (tid == 0) { rl[0] = 0; rl[1] = 0; }
    return;
  }
  if (tid == 0) { carry = 0; bad = 0; }
  __syncthreads();
  for (int b0 = 0; b0 < nb; b0 += 1024) {
    const int b = b0 + tid;
    int t = 0;
    if (b < nb) {
      const int c = bcnt[b];
      const long long want = block_slots(c, bbuf[b], fixed);
      t = want < cmax ? int(want) : cmax;
      if (t - c < max(32, t / 16)) bad = 1;  // would be nearly full again
    }
    int cur = 0;
    buf[0][tid] = t;
    __syncthreads();
    for (int d = 1; d < 1024; d <<= 1) {  // inclusive scan (Hillis-Steele)
      buf[1 - cur][tid] = buf[cur][tid] + (tid >= d ? buf[cur][tid - d] : 0);
      cur = 1 - cur;
      __syncthreads();
    }
    if (b < nb) {
      nseg[b] = carry + buf[cur][tid] - t;
      ncap[b] = t;
    }
    __syncthreads();
    if (tid == 1023) carry += buf[cur][1023];
    __syncthreads();
  }
  if (tid == 0) {
    nseg[nb] = carry;
    const bool ok = !bad && carry <= cap;
    if (!ok) flags[kFlagLimit] = 1;
    rl[0] = ok ? 1 : 0;
    rl[1] = ok ? nb : 0;
  }
}

// Up to four 32-bit words per slot into the four work arrays (an 8-byte attribute takes two words, its
// halves), and one byte
struct WordMove {
  uint32_t* attr[4];
  int half[4];  // -1: a 4-byte attribute; 0, 1: the low and high word of an 8-byte one
  uint32_t* work[4];
  int nw = 0;
  uint8_t* battr = nullptr;
  uint8_t* bwork = nullptr;
  __device__ uint32_t get(int k, int s) const {
    return half[k] < 0 ? attr[k][s] : attr[k][2 * size_t(s) + half[k]];
  }
  __device__ void put(int k, int s, uint32_t v) const {
    if (half[k] < 0) attr[k][s] = v;
    else attr[k][2 * size_t(s) + half[k]] = v;
  }
};

// The SDs of every block into its new segment in the order of ord (by cell: the order of build_layout),
// zeros in the free slots and behind the last block
__global__ void k_relayout_move(const int32_t* __restrict__ rl, const int32_t* __restrict__ bseg,
                                const int32_t* __restrict__ nseg, const int32_t* __restrict__ bcnt,
                                const int32_t* __restrict__ ord, int nb, int cap, WordMove m) {
  if (rl[0] == 0) return;
  for (int b = blockIdx.x; b < nb; b += gridDim.x) {
    const int first = bseg[b], to = nseg[b], count = bcnt[b], n = nseg[b + 1] - to;
    for (int q = threadIdx.x; q < n; q += blockDim.x) {
      const bool live = q < count;
      const int s = live ? ord[first + q] : 0;
      for (int k = 0; k < m.nw; ++k) m.work[k][to + q] = live ? m.get(k, s) : 0u;
      if (m.battr) m.bwork[to + q] = live ? m.battr[s] : uint8_t(0);
    }
  }
  for (int s = nseg[nb] + blockIdx.x * blockDim.x + threadIdx.x; s < cap; s += gridDim.x * blockDim.x) {
    for (int k = 0; k < m.nw; ++k) m.work[k][s] = 0u;
    if (m.battr) m.bwork[s] = 0;
  }
}

__global__ void k_relayout_back(const int32_t* __restrict__ rl, int cap, WordMove m) {
  if (rl[0] == 0) return;
  for (int s = blockIdx.x * blockDim.x + threadIdx.x; s < cap; s += gridDim.x * blockDim.x) {
    for (int k = 0; k < m.nw; ++k) m.put(k, s, m.work[k][s]);
    if (m.battr) m.battr[s] = m.bwork[s];
  }
}

__global__ void k_relayout_finish(const int32_t* __restrict__ rl, int nb, const int32_t* __restrict__ nseg,
                                  const int32_t* __restrict__ ncap, int32_t* __restrict__ bseg,
                                  int32_t* __restrict__ bcap) {
  if (rl[0] == 0) return;
  for (int b = blockIdx.x * blockDim.x + threadIdx.x; b <= nb; b += gridDim.x * blockDim.x) {
    bseg[b] = nseg[b];
    if (b < nb) bcap[b] = ncap[b];
  }
}

__global__ void k_ord_identity(const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt,
                               int32_t* __restrict__ ord) {
  const int b = blockIdx.x, first = bseg[b], count = bcnt[b];
  for (int q = threadIdx.x; q < count; q += blockDim.x) ord[first + q] = first + q;
}

// The cells that take part in the coalescence of a step (two SDs or more, and, unless all cells do, an
// activated droplet, sdm_is_activated) and the blocks that have such a cell (bflag): one pass over the SDs
// of every block, counts and flags per cell in shared memory.
struct CoalParams;
template <class P>
__global__ void __launch_bounds__(1024)
k_block_flags(const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt, const int32_t* __restrict__ bcell,
              int ncb, const uint8_t* __restrict__ lcell,
              const double* __restrict__ temp, const float* __restrict__ r, const float* __restrict__ asl, P p,
              int32_t* __restrict__ flag, int32_t* __restrict__ bflag) {
  __shared__ int cnt[kMaxBlockCells], act[kMaxBlockCells], any;
  __shared__ float eqia[kMaxBlockCells];
  const int b = blockIdx.x, tid = threadIdx.x;
  const int first = bseg[b], count = bcnt[b];
  for (int l = tid; l < ncb; l += blockDim.x) {
    act[l] = 0;
    const int c = bcell[int64_t(b) * ncb + l];
    cnt[l] = 0;
    eqia[l] = c >= 0 ? float(temp[c] / double(p.curvef_fac)) : 0.0f;
  }
  if (tid == 0) any = 0;
  __syncthreads();
  const int lane = tid & 31;
  for (int q0 = 0; q0 < count; q0 += blockDim.x) {  // one atomic per group of equal cells of a warp
    const int q = q0 + tid;
    int l = -1;
    bool a = false;
    if (q < count) {
      const int s = first + q;
      l = lcell[s];
      if (!p.all_cells) {
        const float eq_ia = eqia[l];
        float eq_b = asl[s] * p.aslion / p.aslmw;
        eq_b = eq_b * p.asl_ff_fac;
        a = r[s] * r[s] > 3 * eq_b * eq_ia;
      }
    }
    const unsigned peers = __match_any_sync(0xffffffffu, l);
    const bool any_a = (__ballot_sync(0xffffffffu, a) & peers) != 0;
    if (l >= 0 && (peers & ((1u << lane) - 1u)) == 0) {
      atomicAdd(&cnt[l], __popc(peers));
      if (any_a) act[l] = 1;
    }
  }
  __syncthreads();
  for (int l = tid; l < ncb; l += blockDim.x) {
    const int c = bcell[int64_t(b) * ncb + l];
    if (c < 0) continue;
    const int f = cnt[l] > 1 && (p.all_cells || act[l]);
    flag[c] = f;
    if (f) any = 1;
  }
  __syncthreads();
  if (tid == 0) bflag[b] = any;
}

// An SD with r^2 = R and 3 eq_b = t counts as an activated droplet (sdm_is_activated) when R > t * eq_ia,
// that is, for eq_ia below R / t (0: never, infinity: always).
__device__ __forceinline__ float activation_ratio(float R, float t) {
  if (!(R > 0.0f)) return 0.0f;
  return t > 0.0f ? __fdividef(R, t) : CUDART_INF_F;
}

// The same flags as k_block_flags from the counts and activation bounds per cell that k_block_rhow left
// for the SDs of this step (the temperature after the condensation is known only now).
template <class P>
__global__ void k_cell_flags(const int32_t* __restrict__ bcell, int ncb, const double* __restrict__ temp,
                             const int32_t* __restrict__ cell_count, const float* __restrict__ act_bound, P p,
                             int32_t* __restrict__ flag, int32_t* __restrict__ bflag) {
  __shared__ int any;
  const int b = blockIdx.x;
  if (threadIdx.x == 0) any = 0;
  __syncthreads();
  for (int l = threadIdx.x; l < ncb; l += blockDim.x) {
    const int c = bcell[int64_t(b) * ncb + l];
    if (c < 0) continue;
    const float eq_ia = float(temp[c] / double(p.curvef_fac));
    const int f = cell_count[c] > 1 && (p.all_cells || eq_ia < act_bound[c]);
    flag[c] = f;
    if (f) any = 1;
  }
  __syncthreads();
  if (threadIdx.x == 0) bflag[b] = any;
}

// The movers of every block: lr[2b], lr[2b+1] = their range in the mover list
__global__ void k_mover_ranges(int nb, const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt,
                               const int32_t* __restrict__ msl, const int32_t* __restrict__ nsel, int stage_cap,
                               int32_t* __restrict__ lr);

// ---------------------------------------------------------------------------------------------
// Condensation / evaporation, as sdm_condevp_calc_evolution in sdm_condensation_water.f90
// (single precision). Every SD follows the branch the CPU version uses when some grid of the
// block is saturated; for an all-subsaturated block the CPU version takes a vectorised path
// that solves the same implicit Euler equation.

constexpr int kCondItr = 20;
constexpr float kCondError = 1.0E-2f;

// Ventilation factor of a falling droplet of radius r [um] (SDM_ventilation; Bayley et al., 2026, a fit to
// Kinzer and Gunn, 1951, and Pruppacher and Rasmussen, 1979): f = 1 + 1 / (1 / (c1 R^1.963) + 1 / (c2 R^0.702)) with
// R in m, c1 = 6.954e7, c2 = 1.069e3, at most 20 (R about 3.3 mm). It multiplies the growth rate.
__device__ __forceinline__ float ventilation_factor(float r) {
  const float lr = __logf(r * 1.0e-6f);
  const float a = __expf(-18.057413f - 1.963f * lr);  // 1 / (c1 R^1.963)
  const float b = __expf(-6.974479f - 0.702f * lr);   // 1 / (c2 R^0.702)
  return fminf(1.0f + 1.0f / (a + b), 20.0f);
}

struct CondParams {
  float aslion, aslmw, asl_ff_fac;
};

// Division and square root of the radius update without the correctly rounded sequences (an approximate
// reciprocal or square root instead of the iterated corrections and range checks): the update is bound by its
// instructions, and these were a third of them.
__device__ __forceinline__ float cdiv(float a, float b) { return __fdividef(a, b); }
__device__ __forceinline__ float csqrt(float x) {
  float y;
  asm("sqrt.approx.f32 %0, %1;" : "=f"(y) : "f"(x));
  return y;
}

__device__ inline float newton_step(float& rdi, float& rd2, float crd, float dtiv, float eq_a,
                                    float eq_b, float eq_c, float limit) {
  float rd3 = rd2 * rdi;
  float dterm1 = 2.0f * dtiv * (rd3 * eq_c + (eq_b - eq_a * rd2));
  float dterm2 = rd3 * rd2 - dtiv * (-3.0f * eq_b + eq_a * rd2);
  float f = rd3 * (rd2 - crd * crd) - dterm1;
  float dr2 = cdiv(f, dterm2);
  float res = fabsf(dr2);
  dr2 = fminf(dr2, limit);
  rd2 = rd2 - rd2 * dr2;
  rdi = csqrt(rd2);
  return res;
}

__device__ float evolve_radius(float r0, float dtiv, float eq_a, float eq_b, float eq_c) {
  const float r2 = 2.0f;
  float Ri = csqrt(cdiv(eq_b, eq_a) * 5.0f);
  // number of substeps that guarantees a unique solution of the Newton method
  int substep = int32_t(ceilf(cdiv(1.1f, cdiv(cdiv(12.5f, dtiv) * eq_b, eq_a * eq_a) * Ri)));

  if (substep == 1) {
    float crd = r0, rdi = r0, res = kCondError + 1.0f;
    for (int m = 0; res >= kCondError && m <= kCondItr; m += 2) {
      float rd2 = rdi * rdi;
      newton_step(rdi, rd2, crd, dtiv, eq_a, eq_b, eq_c, 0.8f);
      res = newton_step(rdi, rd2, crd, dtiv, eq_a, eq_b, eq_c, 0.8f);
    }
    return rdi;
  }

  float Rc = csqrt(cdiv(eq_b, eq_a) * 3.0f);
  float dtiv_sub = cdiv(dtiv, float(substep));
  // whether the supersaturation exceeds the critical supersaturation
  float a3 = 7.0f, b = 1.0f;
  if (eq_c > 0) {
    float a = cdiv(eq_a, eq_c);
    b = cdiv(eq_b, eq_c);
    a3 = a * a * a;
  }
  bool flag_ss = a3 < b * (27.0f / 4.0f);

  float ivtd_ri2 = 0.0f, sol = 0.0f;
  if (substep >= 4) {
    float rdi = Ri * r2, rd2 = rdi * rdi, rd3 = rd2 * rdi;
    float dterm1 = 2.0f * dtiv_sub * (rd3 * eq_c + (eq_b - eq_a * rd2));
    ivtd_ri2 = cdiv(rd3, dterm1);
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

// The new radii go to r_new (the radii before the step stay in r for the liquid water). The kernel is bound
// by its instructions (the arithmetic and the branches of evolve_radius): 32 registers (8 blocks of
// 256 threads per SM). One thread per SD, also for the rare SDs whose solution needs substeps. Vent: the
// growth coefficient of the cell times the ventilation factor at the radius before the step.
constexpr int kCondThreads = 256;
template <bool Vent>
__global__ void __launch_bounds__(kCondThreads, 8)
k_condensation(const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt,
               const int32_t* __restrict__ cell, const float* __restrict__ asl, const float* __restrict__ ss,
               const float* __restrict__ eq_a_grid, const float* __restrict__ dtiv_grid, CondParams p,
               const float* __restrict__ r, float* __restrict__ r_new) {
  const BlockRange br(bseg, bcnt);
  for (int s = br.s0 + threadIdx.x; s < br.s1; s += blockDim.x) {
    const int c = cell[s];
    const float eq_b = cdiv(asl[s] * p.aslion, p.aslmw) * p.asl_ff_fac;
    const float dtiv = Vent ? dtiv_grid[c] * ventilation_factor(r[s]) : dtiv_grid[c];
    r_new[s] = evolve_radius(r[s], dtiv, eq_a_grid[c], eq_b, ss[c]);
  }
}

// Liquid water density of every cell before and after the condensation (sdm_sd2rhow_reduction +
// sdm_sd2rhow_scaling), without an order by cell: one CUDA block per SDM block (the paper's cache blocking:
// the sums of the block's cells stay in shared memory). Warp w takes the w-th part of the block's slots in
// 32-slot chunks; in a chunk, the lanes of every cell that occurs more than once are added by a tree over
// the warp (the other lanes contribute 0), and the first lane of each cell adds the result to the warp's
// sum of that cell (no two lanes write one cell). The warps' sums are then added in warp order. The order
// of every sum follows from the slots, so the result does not depend on the scheduling.
__device__ __forceinline__ double warp_sum(double v) {
  for (int o = 16; o > 0; o >>= 1) v += __shfl_xor_sync(0xffffffffu, v, o);
  return v;
}
// With them, the SDs of every cell and the largest activation ratio of its SDs (activation_ratio) for
// k_cell_flags.
__global__ void __launch_bounds__(1024)
k_block_rhow(const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt, const int32_t* __restrict__ bcell,
             int ncb, const uint8_t* __restrict__ lcell,
             const int64_t* __restrict__ n, const float* __restrict__ r_old, const float* __restrict__ r_new,
             const float* __restrict__ asl, CondParams p,
             const double* __restrict__ ivolume, double fac, double* __restrict__ rhow_old,
             double* __restrict__ rhow_new, int32_t* __restrict__ cell_count, float* __restrict__ act_bound) {
  extern __shared__ double rhow_smem[];
  __shared__ int cnt[kMaxBlockCells];
  __shared__ unsigned xb[kMaxBlockCells];  // bits of non-negative floats: their order is the order of the floats
  const int nw = blockDim.x >> 5;             // warps (chosen by the launch for the number of blocks)
  double* wso = rhow_smem;                    // [nw][ncb]
  double* wsn = rhow_smem + nw * ncb;
  const int b = blockIdx.x, lane = threadIdx.x & 31, w = threadIdx.x >> 5;
  const int first = bseg[b], count = bcnt[b];
  for (int l = threadIdx.x; l < nw * ncb; l += blockDim.x) wso[l] = wsn[l] = 0.0;
  for (int l = threadIdx.x; l < ncb; l += blockDim.x) cnt[l] = 0, xb[l] = 0u;
  __syncthreads();
  const int nch = (count + 31) / 32;
  const int ch0 = int(int64_t(nch) * w / nw), ch1 = int(int64_t(nch) * (w + 1) / nw);
  const unsigned lt = (1u << lane) - 1u;
  for (int ch = ch0; ch < ch1; ++ch) {
    const int q = ch * 32 + lane;
    int l = -1;
    double co = 0.0, cn = 0.0;
    float xa = 0.0f;
    if (q < count) {
      const int s = first + q;
      l = lcell[s];
      const double mult = double(n[s]) * 1.0e-18;  // [um^3] -> [m^3]
      const float rf = r_new[s];
      const double ro = r_old[s], rn = rf;
      co = mult * ro * ro * ro;
      cn = mult * rn * rn * rn;
      const float eq_b = cdiv(asl[s] * p.aslion, p.aslmw) * p.asl_ff_fac;
      xa = activation_ratio(rf * rf, 3 * eq_b);
    }
    const unsigned peers = __match_any_sync(0xffffffffu, l);
    const bool leader = l >= 0 && (peers & lt) == 0;
    const unsigned xm = __reduce_max_sync(peers, __float_as_uint(xa));
    if (leader) {
      atomicAdd(&cnt[l], __popc(peers));
      atomicMax(&xb[l], xm);
    }
    double so = co, sn = cn;
    unsigned multi = __ballot_sync(0xffffffffu, leader && __popc(peers) > 1);
    while (multi) {  // the cells with two lanes or more, one at a time
      const int g = __ffs(multi) - 1;
      multi &= multi - 1;
      const int lg = __shfl_sync(0xffffffffu, l, g);  // every lane takes part in the shuffle
      const bool in = l >= 0 && l == lg;
      const double to = warp_sum(in ? co : 0.0), tn = warp_sum(in ? cn : 0.0);
      if (lane == g) { so = to; sn = tn; }
    }
    if (leader) { wso[w * ncb + l] += so; wsn[w * ncb + l] += sn; }
  }
  __syncthreads();
  for (int l = threadIdx.x; l < ncb; l += blockDim.x) {
    const int c = bcell[int64_t(b) * ncb + l];
    if (c < 0) continue;
    double so = 0.0, sn = 0.0;
    for (int u = 0; u < nw; ++u) { so += wso[u * ncb + l]; sn += wsn[u * ncb + l]; }
    rhow_old[c] = so * fac * ivolume[c];
    rhow_new[c] = sn * fac * ivolume[c];
    cell_count[c] = cnt[l];
    act_bound[c] = __uint_as_float(xb[l]);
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

__global__ void k_hydrometeors(Grid g, const int32_t* __restrict__ cstart, const int32_t* __restrict__ cend,
                               const int32_t* __restrict__ ord, const int64_t* __restrict__ n, const float* __restrict__ r,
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
  for (int q = cstart[c]; q < cend[c]; ++q) {
    const int s = ord[q];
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
__global__ void k_numbers(Grid g, const int32_t* __restrict__ cstart, const int32_t* __restrict__ cend,
                          const int32_t* __restrict__ ord, const int64_t* __restrict__ n,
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
  for (int q = cstart[c]; q < cend[c]; ++q) {
    const int s = ord[q];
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
  int substep;                   // SDM_coalescence_substep = "adaptive"
  uint32_t k0, k1, rank;
};

constexpr int kMaxSubsteps = 256;  // substeps of a cell in a step at most: the last one takes the time left
constexpr float kCrateMax = 4611686018427387904.0f;  // 2^62: largest expected events of a pair taken

// Columns of Hall's table for the larger radius r3 [um] of a pair: ecoll_t(:,irr-1) and ecoll_t(:,irr),
// with the weight pp of the second.
__device__ inline int hall_row(float r3, float& pp) {
  int irr;
  if (r3 <= 6.0f) { irr = 1; pp = 0.0f; }
  else if (r3 <= 10.0f) { pp = 0.5f * r3 - 1.0f; irr = int(pp); pp -= irr; }
  else if (r3 <= 30.0f) { pp = 0.2f * r3 + 2.0f; irr = int(pp); pp -= irr; }
  else if (r3 <= 70.0f) { pp = 0.1f * r3 + 5.0f; irr = int(pp); pp -= irr; }
  else if (r3 <= 100.0f) { pp = (r3 - 70.0f) / 30.0f + 12.0f; irr = int(pp); pp -= irr; }
  else if (r3 <= 200.0f) { pp = 0.02f * r3 + 11.0f; irr = int(pp); pp -= irr; }
  else if (r3 <= 300.0f) { pp = 0.01f * r3 + 13.0f; irr = int(pp); pp -= irr; }
  else { irr = 16; pp = 0.0f; }
  return irr;
}

// Expected collisions of one droplet pair of radii r1, r2 [um] in the step: (r1 + r2)^2 E |v1 - v2| ivt,
// ivt = step / cell volume (ecoll holds pi r^2 per um^2).
__device__ inline float hall_rate(float r1, float r2, const float* __restrict__ vt, const float* __restrict__ ecoll,
                                  float ivt) {
  float sumr = r1 + r2;
  float r3 = fmaxf(r1, r2), r4 = fminf(r1, r2);
  float q = 20.0f * (r4 / r3) + 2.0f;
  float pp;
  int irr = hall_row(r3, pp);
  int iqq = int(q);
  q -= iqq;
  auto e = [&](int i, int k) { return ecoll[(i - 1) + 22 * k]; };  // ecoll_t(i,k)
  float ea = (1.0f - q) * e(iqq - 1, irr - 1) + q * e(iqq, irr - 1);
  float eb = (1.0f - q) * e(iqq - 1, irr) + q * e(iqq, irr);
  float c_rate = sumr * sumr * ((1.0f - pp) * ea + pp * eb);
  float dvz = fabsf(terminal_displacement(vt, r1, 1.0f) - terminal_displacement(vt, r2, 1.0f));
  return c_rate * ivt * dvz;
}

// Substeps of a cell (the same on all lanes of the warp): the least M with p / floor(xi_max / xi_min) <= M for
// every pair of its SDs, p the expected events of the pair in the time of ivt (time / cell volume). An SD with
// B = 8 r^2 E v xi ivt premium <= 1 (E: the largest efficiency of its columns of the table, v its terminal
// velocity) bounds every pair in which it has the larger radius, since p / floor(xi_max / xi_min) <=
// 2 p xi_min / xi_max, (r1 + r2)^2 <= 4 r^2 and |v1 - v2| <= v; the pairs of the other SDs are evaluated.
__device__ int cell_substeps(const int32_t* __restrict__ sl, int freq, const float* __restrict__ r,
                             const int64_t* __restrict__ n, const float* __restrict__ vt,
                             const float* __restrict__ ecoll, const float* __restrict__ erow, float ivt,
                             int ipremium, int lane) {
  float pmax = 0.0f;  // largest p / floor(xi_max / xi_min) of the evaluated pairs
  for (int b = 0; b < freq; b += 32) {
    const int i = b + lane;
    float ri = 0.0f;
    int64_t ni = 0;
    bool check = false;
    if (i < freq) {
      const int s = sl[i];
      ri = r[s];
      ni = n[s];
      float pp;
      const int irr = hall_row(ri, pp);
      const float e = fmaxf(erow[irr - 1], erow[irr]);
      check = 8.0f * ri * ri * e * terminal_displacement(vt, ri, 1.0f) * float(ni) * ivt * float(ipremium) > 1.0f;
    }
    unsigned mask = __ballot_sync(0xffffffffu, check);
    while (mask) {
      const int l = __ffs(mask) - 1;
      mask &= mask - 1;
      const float rl = __shfl_sync(0xffffffffu, ri, l);
      const int64_t nl = __shfl_sync(0xffffffffu, ni, l);
      for (int j = lane; j < freq; j += 32) {
        if (j == b + l) continue;
        const int s = sl[j];
        const float rj = r[s];
        const int64_t nj = n[s];
        if (rj > rl || nj <= 0) continue;
        const int64_t nmax = max(nl, nj), nmin = min(nl, nj);
        const float p = hall_rate(rl, rj, vt, ecoll, ivt) * float(nmax) * float(ipremium);
        pmax = fmaxf(pmax, p / float(nmax / nmin));
      }
    }
  }
  for (int o = 16; o > 0; o >>= 1) pmax = fmaxf(pmax, __shfl_xor_sync(0xffffffffu, pmax, o));
  if (pmax <= 1.0f) return 1;
  return int(fminf(ceilf(pmax * 1.0001f), float(kMaxSubsteps)));  // margin for the rounding of p / M
}

// One warp per listed cell (grid-stride over the list): the random permutation is built by lane 0
// in the same order (the random numbers are drawn by all lanes), and the pairs, which are
// disjoint, are shared by the lanes. The operations of every pair are those of one thread per cell.
// With substeps (p.substep), every substep of a cell takes 1/M of the time left, M from cell_substeps for its SDs as
// they are then, and pairs the SDs still present by a new permutation; the expected events of every pair then fit
// the multiplicities.
__global__ void k_coalescence(const int32_t* __restrict__ cells, const int32_t* __restrict__ ncells,
                              const int32_t* __restrict__ cstart, const int32_t* __restrict__ cend,
                              const int32_t* __restrict__ ord, const double* __restrict__ ivolume,
                              const float* __restrict__ vt_coef, const float* __restrict__ ecoll,
                              const float* __restrict__ erow, CoalParams p, int64_t* __restrict__ n,
                              float* __restrict__ r, float* __restrict__ asl, int32_t* __restrict__ perm,
                              unsigned long long* __restrict__ events, uint8_t* __restrict__ mflag,
                              double* __restrict__ stats, unsigned int* __restrict__ maxsub) {
  const int lane = threadIdx.x % 32;
  const int64_t nwarps = int64_t(gridDim.x) * blockDim.x / 32;
  const int count = *ncells;
  unsigned long long nev = 0;
  for (int64_t w = (blockIdx.x * int64_t(blockDim.x) + threadIdx.x) / 32; w < count; w += nwarps) {
    const int64_t c = cells[w];
    const int s0 = cstart[c];
    const int freq = cend[c] - s0;
    const int32_t* sl = ord + s0;  // the slots of the cell
    const uint32_t cu = uint32_t(c);
    int32_t* pm = perm + s0;
    const float* vt = vt_coef + c * kVtCoefs;

    double tleft = p.dt;  // time of the step left for the cell
    int nsub = 0;         // substeps taken
    for (;;) {
      int live = freq;  // SDs of the cell in this substep
      if (nsub > 0) {
        // the SDs still present (an SD merged in an earlier substep has multiplicity 0)
        live = 0;
        for (int b = 0; b < freq; b += 32) {
          const int i = b + lane;
          const bool keep = i < freq && n[sl[i]] > 0;
          const unsigned mask = __ballot_sync(0xffffffffu, keep);
          if (keep) pm[live + __popc(mask & ((1u << lane) - 1u))] = i;
          live += __popc(mask);
        }
        __syncwarp();
      }

      // substeps for the time left, from the SDs as they are now; this one takes 1/M of it (all of it at the
      // last substep allowed)
      int msub = 1;
      if (p.substep && live > 1 && nsub < kMaxSubsteps - 1)
        msub = cell_substeps(sl, freq, r, n, vt, ecoll, erow, float(ivolume[c] * tleft), live - 1 + live % 2, lane);
      const double dts = msub == 1 ? tleft : tleft / msub;
      const float ivt = float(ivolume[c] * dts);

      if (nsub == 0) {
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
      } else {
        for (int b = 0; b < live; b += 32) {  // Fisher-Yates of the SDs present
          const int il = b + lane;
          const int jl =
              il < live ? min(int(uniform01(p.k0, p.k1, cu, il, 2 * nsub, p.rank) * float(il + 1)), il) : 0;
          const int m = min(32, live - b);
          for (int l = 0; l < m; ++l) {
            const int j = __shfl_sync(0xffffffffu, jl, l);
            if (lane == 0) {
              const int i = b + l;
              const int v = pm[i];
              pm[i] = pm[j];
              pm[j] = v;
            }
          }
        }
      }
      __syncwarp();

      const int ipremium = live - 1 + live % 2;
      const uint32_t purpose = nsub == 0 ? 1u : uint32_t(2 * nsub + 1);
      for (int m = lane; m < live / 2; m += 32) {
        int a = sl[pm[2 * m]], b = sl[pm[2 * m + 1]];
        float c_rate = hall_rate(r[a], r[b], vt, ecoll, ivt);
        int64_t na = n[a], nb = n[b];
        c_rate = c_rate * float(max(na, nb)) * float(ipremium);
        // a rate beyond the integers (radii far beyond any drop) would wrap the count around; the events beyond the
        // multiplicities are dropped below
        if (c_rate > kCrateMax) c_rate = kCrateMax;

        int64_t ncol = int64_t(c_rate);
        if (uniform01(p.k0, p.k1, cu, m, purpose, p.rank) < c_rate - float(ncol)) ++ncol;
        if (ncol == 0) continue;
        if (nb > na) {  // a: larger multiplicity
          int t = a; a = b; b = t;
          int64_t tn = na; na = nb; nb = tn;
        }
        const int64_t cap = na / nb;
        if (ncol > cap) {  // collision deficit: the events the multiplicities cannot realize are dropped
          atomicAdd(&stats[0], 1.0);
          atomicAdd(&stats[1], double(nb) * double(ncol - cap));
          ncol = cap;
        }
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
          // na = nb * ncol: all droplets of a are collected, and the nb droplets formed are shared by the two SDs
          // (Shima et al., 2009)
          int64_t n3 = nb / 2;  // 0: SD b is merged and removed in the boundary step
          n[a] = nb - n3;
          n[b] = n3;
          if (n3 == 0) mflag[b] = 1;
        } else {
          n[a] = na - nb * ncol;
        }
      }
      __syncwarp();  // the next permutation is written by lane 0
      ++nsub;
      if (msub == 1) break;
      tleft -= dts;
    }
    if (nsub > 1 && lane == 0) {
      atomicAdd(&stats[2], 1.0);
      atomicAdd(&stats[3], double(nsub - 1));
      atomicMax(maxsub, unsigned(nsub));
    }
  }
  for (int o = 16; o > 0; o >>= 1) nev += __shfl_down_sync(0xffffffffu, nev, o);
  if (lane == 0 && nev) atomicAdd(events, nev);
}

// ---------------------------------------------------------------------------------------------
// End of step (as sdm_boundary). The SDs flagged by k_motion and k_coalescence (mflag) leave their
// block: their slots (in slot order, so the movers of a block are consecutive) and copies of them
// (stage) with the key of their destination (dest_key). SDs that left the interior through a lateral
// face go to the neighbouring processes (X then Y; with one process in a direction they were wrapped
// in k_motion), and the received SDs join the stage. A block takes the movers into it from its
// neighbouring blocks (an SD moves by less than one cell, so to a neighbouring block at most), in a
// fixed order, then the received ones: they go to the slots its movers left (holes, in slot order),
// then behind its last SD; if it lost more than it gained, its last SDs fill its remaining holes
// (paper Fig. 3: copy in the SDs that move in, copy back those that stay). Precipitation through
// the bottom is added per column in the same fixed order, then the received SDs below the bottom (those
// that left their process through a lateral face and the bottom) in the order of the stage.

__global__ void k_stage(Grid g, const int32_t* __restrict__ cblk, int nb, const int32_t* __restrict__ nsel,
                        int stage_cap, const int32_t* __restrict__ msl, const int32_t* __restrict__ cell_new,
                        const uint64_t* __restrict__ pos, const int64_t* __restrict__ n, const float* __restrict__ r,
                        const float* __restrict__ asl, const int32_t* __restrict__ src,
                        const int32_t* __restrict__ tid, const int32_t* __restrict__ tir,
                        const int32_t* __restrict__ tpr, Mover* __restrict__ st, int32_t* __restrict__ skey,
                        int32_t* __restrict__ flags) {
  const int nm = *nsel;
  if (nm > stage_cap && blockIdx.x == 0 && threadIdx.x == 0) flags[kFlagStage] = 1;
  const int m = min(nm, stage_cap);
  for (int j = blockIdx.x * blockDim.x + threadIdx.x; j < m; j += gridDim.x * blockDim.x) {
    const int s = msl[j];
    const int c = cell_new[s];
    const int64_t ns = n[s];
    st[j] = Mover{c, src ? src[s] : 0, pos[s], ns, r[s], asl[s], tid ? tid[s] : 0, tid ? tir[s] : 0,
                  tid ? tpr[s] : 0, 0};
    skey[j] = dest_key(g, cblk, nb, c, ns);
  }
}

// Pack the stage entries that left through the lower face (slo, nlo of them) and then those through the
// upper face (shi), shifted into the cells of the receiving process (by +shift and -shift), and remove
// them from the stage.
__global__ void k_pack_stage(int nlo, int nhi, const int32_t* __restrict__ slo, const int32_t* __restrict__ shi,
                             int64_t shift, const Mover* __restrict__ st, int32_t* __restrict__ skey,
                             int32_t removed, Mover* __restrict__ out) {
  const int m = blockIdx.x * blockDim.x + threadIdx.x;
  if (m >= nlo + nhi) return;
  const int q = m < nlo ? slo[m] : shi[m - nlo];
  Mover x = st[q];
  x.cell = int32_t(x.cell + (m < nlo ? shift : -shift));
  out[m] = x;
  skey[q] = removed;
}

// Received SDs into the stage from base on, with their keys
__global__ void k_unpack_stage(Grid g, const int32_t* __restrict__ cblk, int nb, int nr, const Mover* __restrict__ in,
                               int base, Mover* __restrict__ st, int32_t* __restrict__ skey) {
  const int m = blockIdx.x * blockDim.x + threadIdx.x;
  if (m >= nr) return;
  const Mover x = in[m];
  st[base + m] = x;
  skey[base + m] = dest_key(g, cblk, nb, x.cell, x.n);
}

// First index in sorted v[0, n) with v >= x
__device__ __forceinline__ int lower_bound(const int32_t* __restrict__ v, int n, int32_t x) {
  int lo = 0, hi = n;
  while (lo < hi) {
    const int mid = (lo + hi) >> 1;
    if (v[mid] < x) lo = mid + 1; else hi = mid;
  }
  return lo;
}

// Block geometry for the neighbour lists
struct Blocks {
  int nb, nbz, nbx, nby;
  bool wrap_x, wrap_y;
  // the neighbours of block b (not b, no repetition), ascending: their number
  __device__ int neighbours(int b, int* out) const {
    const int bk = b % nbz, bi = (b / nbz) % nbx, bj = b / (nbz * nbx);
    int m = 0;
    for (int dj = -1; dj <= 1; ++dj)
      for (int di = -1; di <= 1; ++di)
        for (int dk = -1; dk <= 1; ++dk) {
          int k = bk + dk, i = bi + di, j = bj + dj;
          if (k < 0 || k >= nbz) continue;
          if (i < 0 || i >= nbx) { if (!wrap_x) continue; i = (i + nbx) % nbx; }
          if (j < 0 || j >= nby) { if (!wrap_y) continue; j = (j + nby) % nby; }
          const int q = k + nbz * (i + nbx * j);
          if (q == b) continue;
          int t = m;  // insertion, ascending, no repetition
          bool dup = false;
          for (int u = 0; u < m; ++u) if (out[u] == q) dup = true;
          if (dup) continue;
          while (t > 0 && out[t - 1] > q) { out[t] = out[t - 1]; --t; }
          out[t] = q;
          ++m;
        }
    return m;
  }
};

__global__ void k_mover_ranges(int nb, const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcnt,
                               const int32_t* __restrict__ msl, const int32_t* __restrict__ nsel, int stage_cap,
                               int32_t* __restrict__ lr) {
  const int b = blockIdx.x * blockDim.x + threadIdx.x;
  if (b >= nb) return;
  const int nm = min(*nsel, stage_cap);
  lr[2 * b] = lower_bound(msl, nm, bseg[b]);
  lr[2 * b + 1] = lower_bound(msl, nm, bseg[b] + bcnt[b]);
}

// Precipitation per column (sdm_sd2prec_rp): the SDs that left the bottom into the column, from the
// lowest blocks around it, in ascending block and slot order, then the received ones (nr SDs with their keys
// rkey, sorted stably, and stage indices ridx) in stage order.
__global__ void k_precipitation(Grid g, Blocks B, const int32_t* __restrict__ cblk, const int32_t* __restrict__ lr,
                                const int32_t* __restrict__ skey,
                                const Mover* __restrict__ st, int nr, const int32_t* __restrict__ rkey,
                                const int32_t* __restrict__ ridx, const double* __restrict__ iarea, double fac,
                                double* __restrict__ prec) {
  const int64_t ncol = int64_t(g.IA) * g.JA;
  const int64_t col = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (col >= ncol) return;
  const int i = int(col % g.IA), j = int(col / g.IA);
  const int ic = min(max(i, g.IS - 1), g.IE - 1), jc = min(max(j, g.JS - 1), g.JE - 1);
  const int b0 = cblk[g.lin(g.KS - 1, ic, jc)];  // a lowest block (bk = 0)
  int cand[27];
  int m = B.neighbours(b0, cand);
  cand[m++] = b0;
  for (int t = m - 1; t > 0 && cand[t - 1] > cand[t]; --t) { const int x = cand[t]; cand[t] = cand[t - 1]; cand[t - 1] = x; }
  const int32_t key = int32_t(B.nb + col);
  double w = 0.0;
  for (int u = 0; u < m; ++u) {
    if (cand[u] % B.nbz != 0) continue;  // the lowest blocks only
    const int lo = lr[2 * cand[u]], hi = lr[2 * cand[u] + 1];
    for (int q = lo; q < hi; ++q) {
      if (skey[q] != key) continue;
      const double mult = double(st[q].n) / 1.0e18;
      const double rr = st[q].r;
      w += mult * rr * rr * rr;
    }
  }
  if (nr > 0) {
    const int hi = lower_bound(rkey, nr, key + 1);
    for (int q = lower_bound(rkey, nr, key); q < hi; ++q) {
      const Mover& x = st[ridx[q]];
      const double mult = double(x.n) / 1.0e18;
      const double rr = x.r;
      w += mult * rr * rr * rr;
    }
  }
  prec[col] = w * fac * iarea[col];
}

// SD attributes written by k_block_fill
struct Attrs {
  int32_t* cell;
  uint64_t* pos;
  int64_t* n;
  float *r, *asl;
  int32_t *src, *tid, *tir, *tpr;  // nullptr when off
  uint8_t* mflag;
  uint8_t* lcell;
  const int32_t* clocal;
  __device__ void put(int d, const Mover& m) const {
    cell[d] = m.cell; pos[d] = m.pos; n[d] = m.n; r[d] = m.r; asl[d] = m.asl;
    lcell[d] = uint8_t(clocal[m.cell]);
    if (src) src[d] = m.src;
    if (tid) { tid[d] = m.id; tir[d] = m.irank; tpr[d] = m.prank; }
    mflag[d] = 0;
  }
  __device__ void move(int d, int s) const {
    cell[d] = cell[s]; pos[d] = pos[s]; n[d] = n[s]; r[d] = r[s]; asl[d] = asl[s]; lcell[d] = lcell[s];
    if (src) src[d] = src[s];
    if (tid) { tid[d] = tid[s]; tir[d] = tir[s]; tpr[d] = tpr[s]; }
    mflag[d] = 0;
  }
  __device__ void clear(int d) const { n[d] = 0; mflag[d] = 0; }
};

// One warp per block (see above); the new counts go to bnew. recv: the received SDs sorted by key (ridx: their stage entries,
// rstart: the starts of the block keys among them; nullptr without received SDs). A block nearly
// full (fewer free slots than soft) sets kFlagNearlyFull; the blocks get new capacities then (relayout_blocks).
constexpr int kFillWarps = 4;
__global__ void __launch_bounds__(32 * kFillWarps)
k_block_fill(Blocks B, const int32_t* __restrict__ bseg, const int32_t* __restrict__ bcap,
             const int32_t* __restrict__ bcnt, int32_t* __restrict__ bnew,
             const int32_t* __restrict__ msl, const int32_t* __restrict__ lr,
             const Mover* __restrict__ st, const int32_t* __restrict__ skey, const int32_t* __restrict__ rstart,
             const int32_t* __restrict__ ridx, Attrs a, int32_t* __restrict__ flags) {
  __shared__ int nbr[kFillWarps][27];
  const int lane = threadIdx.x & 31, wl = threadIdx.x >> 5;
  const int b = blockIdx.x * kFillWarps + wl;
  if (b >= B.nb) return;
  const int first = bseg[b], cnt = bcnt[b], cap = bcap[b];
  const int h0 = lr[2 * b], L = lr[2 * b + 1] - h0;
  int nn = 0;
  if (lane == 0) nn = B.neighbours(b, nbr[wl]);
  nn = __shfl_sync(0xffffffffu, nn, 0);
  __syncwarp();
  const unsigned lt = (1u << lane) - 1u;
  // the movers into b
  int A = 0;
  for (int u = 0; u < nn; ++u) {
    const int lo = lr[2 * nbr[wl][u]], hi = lr[2 * nbr[wl][u] + 1];
    for (int q0 = lo; q0 < hi; q0 += 32) {
      const bool hit = q0 + lane < hi && skey[q0 + lane] == b;
      A += __popc(__ballot_sync(0xffffffffu, hit));
    }
  }
  const int r0 = rstart ? rstart[b] : 0, nr = rstart ? rstart[b + 1] - r0 : 0;
  A += nr;
  const int old_end = first + cnt;
  int ncnt = cnt - L + A;
  if (ncnt > cap) {
    if (lane == 0) flags[kFlagFull] = 1;
    ncnt = cap;  // the SDs beyond are lost: the run stops (sdm_gpu_boundary)
  }
  if (lane == 0 && cap - ncnt < max(32, cap / 16)) flags[kFlagNearlyFull] = 1;
  const int room = cap - cnt + L;  // destinations: the L holes, then the free slots
  auto dest = [&](int idx) { return idx < L ? msl[h0 + idx] : old_end + (idx - L); };
  int idx = 0;
  for (int u = 0; u < nn; ++u) {
    const int lo = lr[2 * nbr[wl][u]], hi = lr[2 * nbr[wl][u] + 1];
    for (int q0 = lo; q0 < hi; q0 += 32) {
      const int q = q0 + lane;
      const bool hit = q < hi && skey[q] == b;
      const unsigned bal = __ballot_sync(0xffffffffu, hit);
      const int my = idx + __popc(bal & lt);
      if (hit && my < room) a.put(dest(my), st[q]);
      idx += __popc(bal);
    }
  }
  for (int q = lane; q < nr; q += 32) {
    const int my = idx + q;
    if (my < room) a.put(dest(my), st[ridx[r0 + q]]);
  }
  idx += nr;
  __syncwarp();
  const int new_end = first + ncnt;
  if (L > A) {
    // the SDs that stay behind the new end fill the holes A, A+1, ... (all below the new end)
    if (lane == 0) {
      int hi = A, hp = 0;
      for (int q = new_end; q < old_end; ++q) {
        while (hp < L && msl[h0 + hp] < q) ++hp;
        if (hp < L && msl[h0 + hp] == q) continue;  // a hole
        a.move(msl[h0 + hi], q);
        ++hi;
      }
    }
    __syncwarp();
    for (int q = new_end + lane; q < old_end; q += 32) a.clear(q);
  }
  if (lane == 0) bnew[b] = ncnt;  // bcnt is read by the neighbours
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

// ---------------------------------------------------------------------------------------------
// Host side of the layout

// Block size and the per-cell tables (sdm_gpu_init). Default 4 x 4 x 4 cells (at most the extent of the
// process), with the longest side halved while there are fewer than 4 blocks per SM; SDM_GPU_BLOCK=bz,bx,by
// overrides.
void setup_blocks() {
  const Grid& g = S.g;
  const int nk = g.KE - g.KS + 1, ni = g.IE - g.IS + 1, nj = g.JE - g.JS + 1;
  int bz = 4, bx = 4, by = 4;
  const char* env = std::getenv("SDM_GPU_BLOCK");
  if (env) std::sscanf(env, "%d,%d,%d", &bz, &bx, &by);
  bz = std::max(1, std::min(bz, nk));
  bx = std::max(1, std::min(bx, ni));
  by = std::max(1, std::min(by, nj));
  if (!env) {  // at least 4 blocks per SM: halve the longest side of the block while they are fewer
    int dev = 0, nsm = 1;
    SDM_CUDA_CHECK(cudaGetDevice(&dev));
    SDM_CUDA_CHECK(cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, dev));
    auto blocks_of = [&](int z, int x, int y) {
      return int64_t((nk + z - 1) / z) * ((ni + x - 1) / x) * ((nj + y - 1) / y);
    };
    while (blocks_of(bz, bx, by) < 4 * nsm) {
      int* d = &bz;
      if (bx > *d) d = &bx;
      if (by > *d) d = &by;
      if (*d < 2) break;
      *d /= 2;
    }
  }
  if (bz * bx * by > kMaxBlockCells) {
    std::fprintf(stderr, "SDM_GPU: blocks of %d x %d x %d cells exceed %d cells\n", bz, bx, by, kMaxBlockCells);
    std::abort();
  }
  S.bz = bz; S.bx = bx; S.by = by; S.ncb = bz * bx * by;
  S.nbz = (nk + bz - 1) / bz; S.nbx = (ni + bx - 1) / bx; S.nby = (nj + by - 1) / by;
  S.nb = S.nbz * S.nbx * S.nby;
  const int64_t nc = g.size();
  S.h_cblk.assign(nc, -1);
  S.h_clocal.assign(nc, 0);
  std::vector<int32_t> bcell(size_t(S.nb) * S.ncb, -1);
  for (int j = 0; j < nj; ++j)
    for (int i = 0; i < ni; ++i)
      for (int k = 0; k < nk; ++k) {
        const int b = k / bz + S.nbz * (i / bx + S.nbx * (j / by));
        const int l = k % bz + bz * (i % bx + bx * (j % by));
        const int64_t c = g.lin(g.KS - 1 + k, g.IS - 1 + i, g.JS - 1 + j);
        S.h_cblk[c] = b;
        S.h_clocal[c] = l;
        bcell[size_t(b) * S.ncb + l] = int32_t(c);
      }
  SDM_CUDA_CHECK(cudaMalloc(&S.cblk, sizeof(int32_t) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.clocal, sizeof(int32_t) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.bcell, sizeof(int32_t) * bcell.size()));
  SDM_CUDA_CHECK(cudaMemcpy(S.cblk, S.h_cblk.data(), sizeof(int32_t) * nc, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.clocal, S.h_clocal.data(), sizeof(int32_t) * nc, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.bcell, bcell.data(), sizeof(int32_t) * bcell.size(), cudaMemcpyHostToDevice));
  for (int32_t** q : {&S.bseg, &S.bcap, &S.bcnt, &S.bnew}) SDM_CUDA_CHECK(cudaMalloc(q, sizeof(int32_t) * (S.nb + 1)));
  SDM_CUDA_CHECK(cudaMalloc(&S.lstart, sizeof(int32_t) * 2 * S.nb));
  SDM_CUDA_CHECK(cudaMalloc(&S.nseg, sizeof(int32_t) * (S.nb + 1)));
  SDM_CUDA_CHECK(cudaMalloc(&S.ncap, sizeof(int32_t) * S.nb));
  SDM_CUDA_CHECK(cudaMalloc(&S.rl, sizeof(int32_t) * 2));
  SDM_CUDA_CHECK(cudaMemset(S.rl, 0, sizeof(int32_t) * 2));
  for (int32_t** q : {&S.cstart, &S.cend}) {
    SDM_CUDA_CHECK(cudaMalloc(q, sizeof(int32_t) * nc));
    SDM_CUDA_CHECK(cudaMemset(*q, 0, sizeof(int32_t) * nc));
  }
}

Blocks blocks() { return Blocks{S.nb, S.nbz, S.nbx, S.nby, S.wrap_x, S.wrap_y}; }

// Warps per CUDA block of the kernels with one CUDA block per SDM block: 8, more (up to 32) when the blocks
// are few, so that about 48 warps per SM run (e.g. the 2-D warm bubble: 260 blocks).
int block_warps() {
  static int nsm = 0;
  if (nsm == 0) {
    int dev = 0;
    SDM_CUDA_CHECK(cudaGetDevice(&dev));
    SDM_CUDA_CHECK(cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, dev));
  }
  const int want = (48 * nsm + S.nb - 1) / std::max(S.nb, 1);
  int w = 8;
  while (w < want && w < 32) w <<= 1;
  return w;
}

// Grid of the kernels over the SDs of every block (BlockRange)
dim3 block_grid() { return dim3(unsigned(S.nb), unsigned(std::max(1, (S.max_bcap + kChunk - 1) / kChunk))); }

void free_sd_arrays() {
  for (void* q : {(void*)S.cell, (void*)S.cell_new, (void*)S.pos, (void*)S.n, (void*)S.r, (void*)S.asl,
                  (void*)S.r_old, (void*)S.mflag, (void*)S.ord, (void*)S.pair, (void*)S.sel, (void*)S.src,
                  (void*)S.tid, (void*)S.tir, (void*)S.tpr, (void*)S.lcell, (void*)S.lcell_new})
    cudaFree(q);
  S.cell = S.cell_new = S.ord = S.pair = S.sel = S.src = S.tid = S.tir = S.tpr = nullptr;
  S.lcell = S.lcell_new = nullptr;
  S.pos = nullptr; S.n = nullptr; S.r = S.asl = S.r_old = nullptr; S.mflag = nullptr;
}

// The arrays with one entry per slot; the empty slots have n = 0 and mflag = 0.
void alloc_sd_arrays(int cap, bool track) {
  const size_t c = size_t(std::max(cap, 1));
  S.cap = cap;
  S.num = cap;
  SDM_CUDA_CHECK(cudaMalloc(&S.cell, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.cell_new, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.pos, sizeof(uint64_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.n, sizeof(int64_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.r, sizeof(float) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.asl, sizeof(float) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.r_old, sizeof(float) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.mflag, c));
  SDM_CUDA_CHECK(cudaMalloc(&S.lcell, c));
  SDM_CUDA_CHECK(cudaMalloc(&S.lcell_new, c));
  SDM_CUDA_CHECK(cudaMalloc(&S.ord, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.pair, sizeof(int32_t) * c));
  SDM_CUDA_CHECK(cudaMalloc(&S.sel, sizeof(int32_t) * c));
  if (S.check) SDM_CUDA_CHECK(cudaMalloc(&S.src, sizeof(int32_t) * c));
  if (track) {
    SDM_CUDA_CHECK(cudaMalloc(&S.tid, sizeof(int32_t) * c));
    SDM_CUDA_CHECK(cudaMalloc(&S.tir, sizeof(int32_t) * c));
    SDM_CUDA_CHECK(cudaMalloc(&S.tpr, sizeof(int32_t) * c));
  }
  SDM_CUDA_CHECK(cudaMemset(S.n, 0, sizeof(int64_t) * c));
  SDM_CUDA_CHECK(cudaMemset(S.mflag, 0, c));
}

// SDs on the host (input of build_layout); src: load index (check mode, tracking); tid etc. empty when off
struct HostSDs {
  std::vector<int32_t> cell, src, tid, tir, tpr;
  std::vector<uint64_t> pos;
  std::vector<int64_t> n;
  std::vector<float> r, asl;
};

// The segments of the blocks for their numbers of SDs (block_slots)
struct BlockCaps {
  std::vector<int32_t> bseg, bcap;
  int64_t total = 0;
  int max_cap = 0;
};
BlockCaps block_caps(const std::vector<int64_t>& count) {
  const int nb = int(count.size());
  int64_t N = 0;
  for (int64_t c : count) N += c;
  if (int(S.h_bbuf.size()) != nb) {
    std::fprintf(stderr, "SDM_GPU: the buffer of the blocks is not set (sdm_gpu_set_buffer before the load)\n");
    std::abort();
  }
  S.fixed = int(std::max<int64_t>(64, N / std::max(nb, 1) / 8));
  BlockCaps L;
  L.bseg.resize(size_t(nb) + 1);
  L.bcap.resize(nb);
  for (int b = 0; b < nb; ++b) {
    const int64_t c = block_slots(count[b], S.h_bbuf[b], S.fixed);
    L.bseg[b] = int32_t(std::min<int64_t>(L.total, INT32_MAX));
    L.bcap[b] = int32_t(c);
    L.max_cap = std::max(L.max_cap, int(c));
    L.total += c;
  }
  if (L.total > int64_t(INT32_MAX) - 1) {
    std::fprintf(stderr, "SDM_GPU: %lld slots exceed the 32-bit slot index\n", (long long)L.total);
    std::abort();
  }
  L.bseg[nb] = int32_t(L.total);
  return L;
}

// The stage of the boundary step: at least 1/16 of the slots
void ensure_stage(int64_t total) {
  const int want = std::max(1 << 20, int(total / 16));
  if (S.stage_cap >= want) return;
  for (void* q : {(void*)S.stage, (void*)S.skey, (void*)S.skey_sorted, (void*)S.sidx, (void*)S.sidx_sorted,
                  (void*)S.slo, (void*)S.shi})
    cudaFree(q);
  S.stage_cap = want;
  SDM_CUDA_CHECK(cudaMalloc(&S.stage, sizeof(Mover) * want));
  for (int32_t** q : {&S.skey, &S.skey_sorted, &S.sidx, &S.sidx_sorted, &S.slo, &S.shi})
    SDM_CUDA_CHECK(cudaMalloc(q, sizeof(int32_t) * want));
}

// The block segments for count[b] SDs of every block (block_caps), with room for the relayouts: the slot
// arrays (empty), the segments, capacities and counts of the blocks on the device. Returns the segments.
BlockCaps prepare_layout(const std::vector<int64_t>& count, int64_t N, bool track) {
  const int nb = S.nb;
  BlockCaps L = block_caps(count);
  // allocated slots: the layout, then room for the relayouts (relayout_blocks): their rounding to 32 slots
  // per block and 1/32 more SDs (a process may receive more SDs than it sends)
  const int64_t total = std::min<int64_t>(INT32_MAX - 1, (L.total + 32LL * nb + N / 32 + 31) / 32 * 32);
  {
    int dev = 0, optin = 0;
    SDM_CUDA_CHECK(cudaGetDevice(&dev));
    SDM_CUDA_CHECK(cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev));
    S.cmax = std::min((L.max_cap + L.max_cap / 4 + 31) / 32 * 32, optin / 8 / 32 * 32);
  }
  free_sd_arrays();
  alloc_sd_arrays(int(total), track);
  S.max_bcap = L.max_cap;
  if (S.max_bcap > S.cmax) {
    std::fprintf(stderr, "SDM_GPU: blocks of %d slots exceed the shared memory of the rewrite in cell order (%d slots); "
                 "use smaller blocks (SDM_GPU_BLOCK)\n", S.max_bcap, S.cmax);
    std::abort();
  }
  std::vector<int32_t> bcnt(nb);
  for (int b = 0; b < nb; ++b) bcnt[b] = int32_t(count[b]);
  SDM_CUDA_CHECK(cudaMemcpy(S.bseg, L.bseg.data(), sizeof(int32_t) * (nb + 1), cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.bcap, L.bcap.data(), sizeof(int32_t) * nb, cudaMemcpyHostToDevice));
  SDM_CUDA_CHECK(cudaMemcpy(S.bcnt, bcnt.data(), sizeof(int32_t) * nb, cudaMemcpyHostToDevice));
  S.ord_valid = false;
  S.cells_moved = false;
  ensure_stage(total);
  return L;
}

// Places the SDs into the block segments (paper Fig. 3): by block, by cell within a block, then in their
// order (block_caps). load_src: the index in h of every slot (-1: empty).
void build_layout(const HostSDs& h) {
  const int64_t N = int64_t(h.cell.size());
  const int nb = S.nb, ncb = S.ncb;
  const int nt = int(std::max<int64_t>(1, std::min<int64_t>(host_threads(), N / 65536)));
  std::vector<int32_t> blk(N);
  std::vector<uint8_t> loc(N);
  std::vector<int64_t> cnt(size_t(nt) * nb, 0);
  bool bad = false;
  parallel_ranges(N, nt, [&](int t, int64_t q0, int64_t q1) {
    int64_t* ct = cnt.data() + size_t(t) * nb;
    for (int64_t q = q0; q < q1; ++q) {
      const int32_t b = S.h_cblk[h.cell[q]];
      if (b < 0) { bad = true; blk[q] = 0; continue; }
      blk[q] = b;
      loc[q] = uint8_t(S.h_clocal[h.cell[q]]);
      ++ct[b];
    }
  });
  if (bad) {
    std::fprintf(stderr, "SDM_GPU: an SD outside the interior in the layout\n");
    std::abort();
  }
  std::vector<int64_t> count(nb, 0), gstart(size_t(nb) + 1, 0);
  for (int t = 0; t < nt; ++t)
    for (int b = 0; b < nb; ++b) count[b] += cnt[size_t(t) * nb + b];
  for (int b = 0; b < nb; ++b) gstart[b + 1] = gstart[b] + count[b];
  const BlockCaps L = prepare_layout(count, N, !h.tid.empty());
  const std::vector<int32_t>& bseg = L.bseg;
  const int64_t total = S.cap;
  // grouped by block in their order
  std::vector<int64_t> first(size_t(nt) * nb);
  for (int b = 0; b < nb; ++b) {
    int64_t q = gstart[b];
    for (int t = 0; t < nt; ++t) { first[size_t(t) * nb + b] = q; q += cnt[size_t(t) * nb + b]; }
  }
  std::vector<int64_t> grouped(N);
  parallel_ranges(N, nt, [&](int t, int64_t q0, int64_t q1) {
    int64_t* next = first.data() + size_t(t) * nb;
    for (int64_t q = q0; q < q1; ++q) grouped[next[blk[q]]++] = q;
  });
  // by cell within every block (stable)
  S.load_src.assign(size_t(total), -1);
  parallel_ranges(nb, nt, [&](int, int64_t b0, int64_t b1) {
    std::vector<int64_t> off(ncb + 1);
    for (int64_t b = b0; b < b1; ++b) {
      std::fill(off.begin(), off.end(), 0);
      for (int64_t g = gstart[b]; g < gstart[b + 1]; ++g) ++off[loc[grouped[g]] + 1];
      for (int l = 0; l < ncb; ++l) off[l + 1] += off[l];
      for (int64_t g = gstart[b]; g < gstart[b + 1]; ++g) {
        const int64_t q = grouped[g];
        S.load_src[size_t(bseg[b] + off[loc[q]]++)] = int(q);
      }
    }
  });
  // every attribute through one staging buffer
  std::vector<char> buf(size_t(total) * 8);
  auto up = [&](void* dev, size_t size, auto get) {
    parallel_ranges(total, nt, [&](int, int64_t s0, int64_t s1) {
      for (int64_t s = s0; s < s1; ++s) get(buf.data() + size_t(s) * size, S.load_src[size_t(s)]);
    });
    SDM_CUDA_CHECK(cudaMemcpy(dev, buf.data(), size * size_t(total), cudaMemcpyHostToDevice));
  };
  up(S.cell, 4, [&](char* d, int q) { const int32_t v = q < 0 ? 0 : h.cell[q]; std::memcpy(d, &v, 4); });
  up(S.lcell, 1, [&](char* d, int q) { *d = char(q < 0 ? 0 : loc[q]); });
  up(S.pos, 8, [&](char* d, int q) { const uint64_t v = q < 0 ? 0 : h.pos[q]; std::memcpy(d, &v, 8); });
  up(S.n, 8, [&](char* d, int q) { const int64_t v = q < 0 ? 0 : h.n[q]; std::memcpy(d, &v, 8); });
  up(S.r, 4, [&](char* d, int q) { const float v = q < 0 ? 0.0f : h.r[q]; std::memcpy(d, &v, 4); });
  up(S.asl, 4, [&](char* d, int q) { const float v = q < 0 ? 0.0f : h.asl[q]; std::memcpy(d, &v, 4); });
  if (S.src) up(S.src, 4, [&](char* d, int q) { const int32_t v = q < 0 ? 0 : h.src[q]; std::memcpy(d, &v, 4); });
  if (S.tid) {
    up(S.tid, 4, [&](char* d, int q) { const int32_t v = q < 0 ? 0 : h.tid[q]; std::memcpy(d, &v, 4); });
    up(S.tir, 4, [&](char* d, int q) { const int32_t v = q < 0 ? 0 : h.tir[q]; std::memcpy(d, &v, 4); });
    up(S.tpr, 4, [&](char* d, int q) { const int32_t v = q < 0 ? 0 : h.tpr[q]; std::memcpy(d, &v, 4); });
  }
}

// ord, cstart and cend for the current cells of the SDs
void ensure_ord() {
  if (S.ord_valid) return;
  k_block_order<<<S.nb, kOrderThreads, 0, S.stream>>>(nullptr, nullptr, S.bseg, S.bcnt, S.bcell, S.ncb, S.lcell,
                                                      S.ord, S.cstart, S.cend);
  SDM_CUDA_CHECK(cudaGetLastError());
  S.ord_valid = true;
}

// The relayout kernels of a boundary step (they do nothing unless the fill of the step found a nearly
// full block): the plan, the order by cell of every block, the attributes through the work arrays
// (cell_new, r_old, pair, sel, lcell_new: their contents are not kept between steps), the new segments.
void relayout_blocks() {
  static int grid = 0;
  if (grid == 0) {
    int dev = 0, nsm = 0;
    SDM_CUDA_CHECK(cudaGetDevice(&dev));
    SDM_CUDA_CHECK(cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, dev));
    grid = 4 * nsm;
  }
  const int nb = S.nb, cap = S.cap, th = 256;
  k_relayout_plan<<<1, 1024, 0, S.stream>>>(S.flags, S.bcnt, S.bbuf, S.fixed, nb, cap, S.cmax, S.nseg, S.ncap,
                                             S.rl);
  k_block_order<<<grid, kOrderThreads, 0, S.stream>>>(nullptr, S.rl + 1, S.bseg, S.bcnt, S.bcell, S.ncb, S.lcell,
                                                       S.ord, S.cstart, S.cend);
  uint32_t* const work[4] = {reinterpret_cast<uint32_t*>(S.cell_new), reinterpret_cast<uint32_t*>(S.r_old),
                             reinterpret_cast<uint32_t*>(S.pair), reinterpret_cast<uint32_t*>(S.sel)};
  std::vector<std::pair<uint32_t*, int>> words;  // (attribute, half) in passes of four
  auto add8 = [&](void* a) { words.push_back({static_cast<uint32_t*>(a), 0}); words.push_back({static_cast<uint32_t*>(a), 1}); };
  auto add4 = [&](void* a) { if (a) words.push_back({static_cast<uint32_t*>(a), -1}); };
  add8(S.pos); add8(S.n); add4(S.cell); add4(S.r); add4(S.asl); add4(S.src); add4(S.tid); add4(S.tir); add4(S.tpr);
  for (size_t w0 = 0; w0 < words.size(); w0 += 4) {
    WordMove m{};
    for (size_t k = w0; k < std::min(words.size(), w0 + 4); ++k) {
      m.attr[m.nw] = words[k].first;
      m.half[m.nw] = words[k].second;
      m.work[m.nw] = work[m.nw];
      ++m.nw;
    }
    if (w0 == 0) { m.battr = S.lcell; m.bwork = S.lcell_new; }
    k_relayout_move<<<grid, th, 0, S.stream>>>(S.rl, S.bseg, S.nseg, S.bcnt, S.ord, nb, cap, m);
    k_relayout_back<<<grid, th, 0, S.stream>>>(S.rl, cap, m);
  }
  k_relayout_finish<<<grid, th, 0, S.stream>>>(S.rl, nb, S.nseg, S.ncap, S.bseg, S.bcap);
  SDM_CUDA_CHECK(cudaGetLastError());
}

// Every block's SDs in cell order (k_block_permute) every kDefragSteps boundary steps; SDM_GPU_DEFRAG=n
// overrides (0: never). Shared memory: up to 8 bytes per slot of the largest block.
constexpr int kDefragSteps = 60;
template <class T, int NA>
void permute_attrs(T* a0, T* a1, T* a2, T* a3, T* a4) {
  const size_t smem = sizeof(T) * size_t(S.cmax);
  static size_t smem_set = 0;
  if (smem > smem_set) {
    int dev = 0, optin = 0;
    SDM_CUDA_CHECK(cudaGetDevice(&dev));
    SDM_CUDA_CHECK(cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev));
    if (smem > size_t(optin)) {
      std::fprintf(stderr, "SDM_GPU: blocks of %d slots exceed the shared memory of the rewrite in cell order "
                   "(%d bytes); set SDM_GPU_DEFRAG=0 or smaller blocks (SDM_GPU_BLOCK)\n", S.cmax, optin);
      std::abort();
    }
    SDM_CUDA_CHECK(cudaFuncSetAttribute(k_block_permute<T, NA>, cudaFuncAttributeMaxDynamicSharedMemorySize, int(smem)));
    smem_set = smem;
  }
  k_block_permute<T, NA><<<S.nb, 256, smem, S.stream>>>(S.bseg, S.bcnt, S.ord, a0, a1, a2, a3, a4);
}

void rewrite_blocks() {
  ensure_ord();
  permute_attrs<uint64_t, 2>(S.pos, reinterpret_cast<uint64_t*>(S.n), nullptr, nullptr, nullptr);
  permute_attrs<int32_t, 5>(S.cell, reinterpret_cast<int32_t*>(S.r), reinterpret_cast<int32_t*>(S.asl), S.src, nullptr);
  if (S.tid) permute_attrs<int32_t, 5>(S.tid, S.tir, S.tpr, nullptr, nullptr);
  permute_attrs<uint8_t, 1>(S.lcell, nullptr, nullptr, nullptr, nullptr);
  k_ord_identity<<<S.nb, 256, 0, S.stream>>>(S.bseg, S.bcnt, S.ord);
  SDM_CUDA_CHECK(cudaGetLastError());
}

// On the steps that are multiples of kDefragSteps since the initial time (S.steps continues after a
// restart, so that a restarted run rewrites on the same steps as one without a restart).
void defrag_blocks() {
  static int every = -1;
  if (every < 0) {
    const char* e = std::getenv("SDM_GPU_DEFRAG");
    every = e ? std::atoi(e) : kDefragSteps;
  }
  ++S.steps;
  if (every > 0 && S.steps % every == 0) rewrite_blocks();
}

// Device memory in use (all of the process: SDM, OpenACC arrays, CUDA context), once per call site.
void report_memory(const char* where) {
  size_t free_b = 0, total_b = 0;
  SDM_CUDA_CHECK(cudaMemGetInfo(&free_b, &total_b));
  std::fprintf(stderr, "SDM_GPU: device memory %s: %.2f of %.2f GB used (%d slots in %d blocks of %d x %d x %d cells)\n",
               where, double(total_b - free_b) / 1e9, double(total_b) / 1e9, S.cap, S.nb, S.bz, S.bx, S.by);
}

// Capacity (SDs) of a pack buffer; the send buffer grows before the pack, the receive buffer after the
// numbers have arrived.
void ensure_pack(void*& buf, int& cap, int n) {
  if (n <= cap) return;
  cudaFree(buf);
  cap = std::max(n, 2 * cap);
  SDM_CUDA_CHECK(cudaMalloc(&buf, sizeof(Mover) * cap));
}

// Whether stage entry m left the interior through the face side (-1: below, +1: above) of direction dir
struct LeftThroughFace {
  Grid g;
  const Mover* st;
  const int32_t* key;
  int32_t kout;
  int dir, side;
  __device__ bool operator()(int32_t m) const {
    if (key[m] != kout) return false;
    const int64_t t = st[m].cell / g.KA;
    const int64_t v = dir == 0 ? t % g.IA : t / g.IA;
    const int64_t lo = (dir == 0 ? g.IS : g.JS) - 1, hi = (dir == 0 ? g.IE : g.JE) - 1;
    return side < 0 ? v < lo : v > hi;
  }
};

// Exchange of the stage entries that left the interior through one pair of faces (dir 0: x, 1: y)
// with the processes of PRC_next_2Dtopology, device buffers to device buffers; the received SDs are
// appended to the stage [0, ns) with their keys.
void exchange(MPI_Comm comm, int dir, int lower_rank, int upper_rank, int& ns) {
  const Grid& g = S.g;
  const int th = 256;
  const int nlen = dir == 0 ? g.IE - g.IS + 1 : g.JE - g.JS + 1;
  const int64_t shift_unit = dir == 0 ? int64_t(g.KA) : int64_t(g.KA) * g.IA;
  const int32_t kout = int32_t(S.nb + int64_t(g.IA) * g.JA + 1), removed = kout - 1;
  int nsend[2] = {0, 0};
  if (ns > 0) {
    const LeftThroughFace lower{g, S.stage, S.skey, kout, dir, -1}, upper{g, S.stage, S.skey, kout, dir, 1};
    thrust::counting_iterator<int32_t> it(0);
    thrust::discard_iterator<> stay;
    size_t bytes = 0;
    // the two counts go behind the number of movers (nsel[0], read by the kernels of the boundary step)
    cub::DevicePartition::If(nullptr, bytes, it, S.slo, S.shi, stay, S.nsel + 2, ns, lower, upper, S.stream);
    ensure_cub(bytes);
    cub::DevicePartition::If(S.cub_tmp, bytes, it, S.slo, S.shi, stay, S.nsel + 2, ns, lower, upper, S.stream);
    SDM_CUDA_CHECK(cudaMemcpyAsync(S.h_nm, S.nsel + 2, 2 * sizeof(int32_t), cudaMemcpyDeviceToHost, S.stream));
    SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
    nsend[0] = S.h_nm[0];
    nsend[1] = S.h_nm[1];
    ensure_pack(S.pack_send, S.send_cap, nsend[0] + nsend[1]);
    if (nsend[0] + nsend[1] > 0)
      k_pack_stage<<<blocks_for(nsend[0] + nsend[1], th), th, 0, S.stream>>>(
          nsend[0], nsend[1], S.slo, S.shi, nlen * shift_unit, S.stage, S.skey, removed,
          static_cast<Mover*>(S.pack_send));
    SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));  // the packed SDs before MPI reads them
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
  if (ns + nr > S.stage_cap) {
    std::fprintf(stderr, "SDM_GPU: %d moving SDs exceed the stage of %d\n", ns + nr, S.stage_cap);
    std::abort();
  }
  ensure_pack(S.pack_recv, S.recv_cap, nr);
  Mover* sendp = static_cast<Mover*>(S.pack_send);
  Mover* recvp = static_cast<Mover*>(S.pack_recv);
  for (int f = 0; f < 2; ++f) {
    MPI_Irecv(recvp + (f == 0 ? 0 : nrecv[0]), int(sizeof(Mover)) * nrecv[f], MPI_BYTE, from[f],
              200 + 2 * dir + f, comm, &rq[f]);
    MPI_Isend(sendp + (f == 0 ? 0 : nsend[0]), int(sizeof(Mover)) * nsend[f], MPI_BYTE, dest[f],
              200 + 2 * dir + f, comm, &rq[2 + f]);
  }
  MPI_Waitall(4, rq, MPI_STATUSES_IGNORE);
  if (nr > 0) {
    k_unpack_stage<<<blocks_for(nr, th), th, 0, S.stream>>>(g, S.cblk, S.nb, nr, recvp, ns, S.stage, S.skey);
    ns += nr;
  }
  SDM_CUDA_CHECK(cudaGetLastError());
}

// The problems of the step before (its flags have usually arrived: the host queued a whole step since),
// then the copy of this step's flags. A nearly full block was handled on the device in its step
// (relayout_blocks); the host only reports it.
void check_flags() {
  const int cur = S.flag_slot, prev = 1 - cur;
  int32_t* hc = S.h_flags + cur * kNumFlags;
  int32_t* hp = S.h_flags + prev * kNumFlags;
  SDM_CUDA_CHECK(cudaMemcpyAsync(hc, S.flags, sizeof(int32_t) * kNumFlags, cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaMemsetAsync(S.flags, 0, sizeof(int32_t) * kNumFlags, S.stream));
  SDM_CUDA_CHECK(cudaEventRecord(S.flag_ev[cur], S.stream));
  S.flag_pending[cur] = true;
  S.flag_slot = prev;
  if (!S.flag_pending[prev]) return;
  SDM_CUDA_CHECK(cudaEventSynchronize(S.flag_ev[prev]));
  S.flag_pending[prev] = false;
  auto fatal = [](const int32_t* f) {
    if (f[kFlagFull]) std::fprintf(stderr, "SDM_GPU: a block had no free slot for its SDs (SDs were lost)\n");
    if (f[kFlagStage]) std::fprintf(stderr, "SDM_GPU: more moving SDs than the stage holds (SDs were lost)\n");
    if (f[kFlagFar]) std::fprintf(stderr, "SDM_GPU: an SD moved beyond the neighbouring blocks in one step\n");
    if (f[kFlagLimit])
      std::fprintf(stderr, "SDM_GPU: the block layout could not be rebuilt: more slots than allocated (%d) or a block "
                   "beyond %d slots\n", S.cap, S.cmax);
    if (f[kFlagFull] || f[kFlagStage] || f[kFlagFar] || f[kFlagLimit]) std::abort();
  };
  fatal(hp);
  if (hp[kFlagNearlyFull]) {
    static int nrel = 0;  // in the boundary step before this one (S.steps counts them)
    std::fprintf(stderr, "SDM_GPU: block layout rebuilt on the device in boundary step %d (%d times)\n", S.steps - 1,
                 ++nrel);
  }
}

void free_state() {
  free_sd_arrays();
  for (void* q : {(void*)S.bseg, (void*)S.bcap, (void*)S.bcnt, (void*)S.bnew, (void*)S.lstart, (void*)S.nseg,
                  (void*)S.ncap, (void*)S.rl, (void*)S.bbuf, (void*)S.cblk,
                  (void*)S.clocal, (void*)S.bcell, (void*)S.cstart, (void*)S.cend, (void*)S.nsel, (void*)S.stage,
                  (void*)S.skey, (void*)S.skey_sorted, (void*)S.sidx, (void*)S.sidx_sorted, (void*)S.slo,
                  (void*)S.shi, (void*)S.kstart, (void*)S.flags, (void*)S.far, S.cub_tmp, (void*)S.rhow_old,
                  (void*)S.rhow_new, (void*)S.ivolume, (void*)S.ecoll, (void*)S.events, (void*)S.erow,
                  (void*)S.coal_stats, (void*)S.coal_maxsub, (void*)S.coal_flag,
                  (void*)S.cell_count, (void*)S.act_bound,
                  (void*)S.coal_cells, (void*)S.coal_n, (void*)S.bflag, (void*)S.blist, S.pack_send,
                  S.pack_recv, (void*)S.prec, (void*)S.iarea, (void*)S.hist_blk, (void*)S.hist_key,
                  (void*)S.hist_key_sorted, (void*)S.hist_idx, (void*)S.hist_start, S.hist_stage,
                  (void*)S.mf.z, (void*)S.mf.x, (void*)S.mf.y, (void*)S.mf.kij, (void*)S.mf.vt})
    cudaFree(q);
  if (S.h_nm) cudaFreeHost(S.h_nm);
  if (S.h_flags) cudaFreeHost(S.h_flags);
  for (cudaEvent_t& e : S.flag_ev) if (e) cudaEventDestroy(e);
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
  const int32_t* cell;
  const int64_t* n;
  const float *r, *asl;
  const double* temp;
  HydroParams p;
  bool all;
  __device__ bool operator()(int32_t s) const {
    if (n[s] <= 0) return false;  // empty slot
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

// The SD history in pinned host memory, written by the output worker (MP_sdm_gpu_history_job): the
// buffers hold cap SDs (one allocation: n, rk ri rj r asl, id irank prank, act) and the starts of the
// CPU blocks; done follows the copies into them.
struct HistStage {
  cudaEvent_t done = nullptr;
  size_t cap = 0;
  int nb_cap = 0;
  char* mem = nullptr;
  int32_t* start = nullptr;
  int nsel = 0, nb = 0;
  double time = 0.0;
};
std::mutex hist_pool_mutex;
std::vector<HistStage*> hist_pool;  // released stages

// a released stage for need SDs and nb blocks, or a new one (a smaller released one is freed)
HistStage* hist_acquire(size_t need, int nb) {
  HistStage* h = nullptr;
  {
    std::lock_guard<std::mutex> lock(hist_pool_mutex);
    for (size_t q = 0; q < hist_pool.size(); ++q) {
      if (hist_pool[q]->cap >= need && hist_pool[q]->nb_cap >= nb + 1) {
        h = hist_pool[q];
        hist_pool[q] = hist_pool.back();
        hist_pool.pop_back();
        return h;
      }
    }
    if (!hist_pool.empty()) {
      h = hist_pool.back();
      hist_pool.pop_back();
    }
  }
  if (!h) {
    h = new HistStage;
    SDM_CUDA_CHECK(cudaEventCreateWithFlags(&h->done, cudaEventDisableTiming));
  }
  if (h->cap < need) {
    if (h->mem) SDM_CUDA_CHECK(cudaFreeHost(h->mem));
    h->cap = (need + need / 4 + 7) / 8 * 8;  // room for more SDs at the next outputs
    SDM_CUDA_CHECK(cudaMallocHost(reinterpret_cast<void**>(&h->mem), kHistBytes * h->cap));
  }
  if (h->nb_cap < nb + 1) {
    if (h->start) SDM_CUDA_CHECK(cudaFreeHost(h->start));
    h->nb_cap = nb + 1;
    SDM_CUDA_CHECK(cudaMallocHost(reinterpret_cast<void**>(&h->start), sizeof(int32_t) * h->nb_cap));
  }
  return h;
}

// ---------------------------------------------------------------------------------------------
// Initial SDs on the device (sdm_gpu_mkinit), as MP_sdm_mkinit_position_rp, MP_sdm_mkinit_id and
// MP_sdm_mkinit_attribute of the CPU version (real-number positions). SD k (0-based) of CPU block b takes, in each of the dimensions z, x, y and aerosol radius,
// point idx0 + b * advance + k of the Sobol sequence (the point that QRANDOM_uniform gives it in the
// CPU version with one thread), or Philox random numbers without SDM_Use_qmc; the stochastic rounding of
// the multiplicity takes Philox random numbers where the CPU version takes the Mersenne Twister. The
// operations follow the CPU version in order and precision, without fused multiply-adds (the CPU build
// has none there), so that the positions and the radii are the same up to the last bit of exp and log.
// The SDs go straight into the device layout: the first kernel makes every SD of a CPU block, iterates
// their equilibrium radii as long as one of the block has not converged (as sdm_condevp_mkinit), and
// gives each SD the key of its device block and cell; after a stable sort of the keys, the second
// kernel makes every SD again and writes it into its slot.

constexpr int kInitThreads = 256;
constexpr int kSobolBits = 62;              // log_max of sdm_qrandom.F90
constexpr uint32_t kInitPurpose = 0x53444D49u;  // Philox counter word of the initial SDs ('SDMI')

struct InitCfg {
  Grid g;
  int nbc, nzb, nxb, nyb;                 // CPU blocks and their cells
  const int32_t* sst;                     // first CPU slot (1-based) of every CPU block
  const int32_t* nvalid;                  // SDs made in every CPU block
  const int64_t* qstart;                  // first SD (0-based, all CPU blocks) of every CPU block (nbc + 1)
  const int32_t *ksba, *isba, *jsba;      // first cell (Fortran index) of every CPU block
  const double* cdfb;                     // nzb + 1 per CPU block: CDFB(KS2-1:KE2) (use_dens)
  int use_dens, use_qmc, stochastic, do_cond;
  const int64_t* vt;                      // Sobol direction numbers, kSobolBits per dimension 1..4
  double recipd;
  int64_t idx0, advance;
  // proposal distribution of the aerosol radius (alpha < 1): log r, its CDF and density at nmesh points
  int table, nmesh, iters, alpha0;
  const double *tx, *tcdf, *tdist;
  double n12;                             // n1 + n2 (alpha = 0: the density is n0 / n12)
  // aerosol (MP_sdm_mkinit_attribute): log(rmin), log(rmax)-log(rmin), 4/3*pi, rho_amsul, 10^12, log(rb1),
  // 2 log(sgm1)^2, log(rb2), 2 log(sgm2)^2, n1, sqrt(2 pi) log(sgm1), n2, sqrt(2 pi) log(sgm2),
  // inisdnc/sdnmlvol, sdnumasl, 1/(log(rmax)-log(rmin))
  double lmin, lrange, c43pi, rho, fac_aero, lrb1, den1, lrb2, den2, n1, s1, n2, s2, c_nc, nasl, delta2;
  const double* dens_ref;                 // reference density of every level (0-based: Fortran k - 1)
  double dens50, check;
  const float *ss, *eqa;                  // per cell: supersaturation, curvature term (sdm_condevp_mkinit)
  float aslion, aslmw, asl_ff_fac, error;
  uint32_t k0, rank;
};

// Point m of the Sobol sequence of one dimension (direction numbers v), as i8_sobol_selected_dim_array
__device__ inline double sobol_point(const int64_t* __restrict__ v, int64_t m, double recipd) {
  const uint64_t gray = uint64_t(m) ^ (uint64_t(m) >> 1);
  int64_t x = 0;
  for (int l = 0; l < kSobolBits; ++l)
    if ((gray >> l) & 1u) x ^= v[l];
  return __dmul_rn(double(x), recipd);
}

// Philox number in [0, 1) with 53 bits for SD k of CPU block b and purpose dim
__device__ inline double init_philox(const InitCfg& c, int b, int k, uint32_t dim) {
  const uint32_t slot = uint32_t(c.sst[b] - 1 + k);
  const U4 v = philox4x32_10(U4{slot, dim, kInitPurpose, c.rank}, c.k0, 0xFFFFFFFFu);
  return (double(v.x >> 5) * 67108864.0 + double(v.y >> 6)) * (1.0 / 9007199254740992.0);
}

// The number of dimension dim (1: z, 2: x, 3: y, 4: aerosol radius) of SD k of CPU block b
__device__ inline double init_uniform(const InitCfg& c, int b, int k, int dim) {
  if (c.use_qmc) return sobol_point(c.vt + kSobolBits * (dim - 1), c.idx0 + int64_t(b) * c.advance + k, c.recipd);
  return init_philox(c, b, k, uint32_t(dim));
}

// floor((cells * u - cells / 2) * QG) as a float: the position relative to the block centre
__device__ inline float init_coord(int cells, double u) {
  return float(int(floor(__dmul_rn(__dsub_rn(__dmul_rn(double(cells), u), double(cells / 2)), double(kQG)))));
}

// Position of SD k of CPU block b in fixed-point units of the SDM grid (MP_sdm_mkinit_position_rp and the
// conversion of sdm_gpu_load_blocks)
__device__ inline void init_position(const InitCfg& c, int b, int k, int64_t& qz, int64_t& qx, int64_t& qy) {
  double u = init_uniform(c, b, k, 1);
  if (c.use_dens) {
    // the level of the CDF of the block that holds u, linear inside it
    const double* cd = c.cdfb + size_t(b) * (c.nzb + 1);
    int l = 0;
    while (l < c.nzb - 1 && !(cd[l] <= u && cd[l + 1] > u)) ++l;
    const double alpha = __ddiv_rn(__dsub_rn(u, cd[l]), __dsub_rn(cd[l + 1], cd[l]));
    u = __ddiv_rn(__dadd_rn(__dmul_rn(__dsub_rn(1.0, alpha), double(l)), __dmul_rn(alpha, double(l + 1))),
                  double(c.nzb));
  }
  const float rk = init_coord(c.nzb, u);
  const float ri = init_coord(c.nxb, init_uniform(c, b, k, 2));
  const float rj = init_coord(c.nyb, init_uniform(c, b, k, 3));
  qz = (int64_t(c.ksba[b] - 1) + c.nzb / 2) * kQG + int64_t(rk);
  qx = (int64_t(c.isba[b] - 1) + c.nxb / 2) * kQG + int64_t(ri);
  qy = (int64_t(c.jsba[b] - 1) + c.nyb / 2) * kQG + int64_t(rj);
}

// Aerosol mass and multiplicity of SD k of CPU block b at level (0-based) lev (MP_sdm_mkinit_attribute);
// tmp: the multiplicity before rounding, over: it exceeds the integer range
__device__ inline void init_attribute(const InitCfg& c, int b, int k, int lev, float& asl, int64_t& n,
                                      double& tmp, bool& over) {
  const double u = init_uniform(c, b, k, 4);
  double val;  // log of the dry radius
  if (c.table) {
    // the inverse of the CDF of the proposal distribution: binary search in iters steps, linear inside
    int m1 = 0, m2 = c.nmesh - 1;
    for (int m = 0; m < c.iters; ++m) {
      const int l = m1 + (m2 - m1) / 2;
      if (u >= c.tcdf[l]) m1 = l;
      else m2 = l;
    }
    const int l = min(m1, c.nmesh - 2);
    const double a = __ddiv_rn(__dsub_rn(u, c.tcdf[l]), __dsub_rn(c.tcdf[l + 1], c.tcdf[l]));
    val = __dadd_rn(__dmul_rn(__dsub_rn(1.0, a), c.tx[l]), __dmul_rn(a, c.tx[l + 1]));
  } else {
    val = __dadd_rn(c.lmin, __dmul_rn(c.lrange, u));
  }
  const double dry_r = exp(val);
  asl = float(__dmul_rn(__dmul_rn(__dmul_rn(c.c43pi, __dmul_rn(__dmul_rn(dry_r, dry_r), dry_r)), c.rho), c.fac_aero));
  const double ld = log(dry_r);
  double d1 = __dsub_rn(ld, c.lrb1);
  d1 = __ddiv_rn(-__dmul_rn(d1, d1), c.den1);
  double d2 = __dsub_rn(ld, c.lrb2);
  d2 = __ddiv_rn(-__dmul_rn(d2, d2), c.den2);
  const double n0 = __dadd_rn(__ddiv_rn(__dmul_rn(c.n1, exp(d1)), c.s1), __ddiv_rn(__dmul_rn(c.n2, exp(d2)), c.s2));
  const double densb = c.use_dens ? c.dens_ref[lev] : c.dens50;
  const double e1 = __ddiv_rn(__ddiv_rn(__dmul_rn(c.c_nc, densb), c.dens50), c.nasl);
  double delta2 = c.delta2;  // the density of the proposal distribution at val
  if (c.table) {
    if (c.alpha0) {
      delta2 = __ddiv_rn(n0, c.n12);
    } else {
      const int l = min(int(__ddiv_rn(__dmul_rn(__dsub_rn(val, c.lmin), double(c.nmesh - 1)), c.lrange)), c.nmesh - 2);
      const double a = __ddiv_rn(__dsub_rn(val, c.tx[l]), __dsub_rn(c.tx[l + 1], c.tx[l]));
      delta2 = __dadd_rn(__dmul_rn(__dsub_rn(1.0, a), c.tdist[l]), __dmul_rn(a, c.tdist[l + 1]));
    }
  }
  tmp = __ddiv_rn(n0, __dmul_rn(e1, delta2));
  over = !(tmp < c.check - 1.0);
  n = 0;
  if (over) return;
  if (c.stochastic) {
    n = int64_t(tmp);
    if (__dsub_rn(tmp, double(n)) >= __dsub_rn(1.0, init_philox(c, b, k, 5))) ++n;  // up with the probability of the fraction
  } else {
    n = llround(tmp);
  }
}

// The terms of the equilibrium radius of an SD (sdm_condevp_mkinit): a = eq_a/eq_c, b = eq_b/eq_c, a3 = a^3;
// true when the radius is iterated
__device__ inline bool eq_iterated(float eq_a, float eq_b, float eq_c) {
  float a = 0.0f, b = 1.0f, a3 = 7.0f;
  if (eq_c > 0.0f) {
    a = __fdiv_rn(eq_a, eq_c);
    b = __fdiv_rn(eq_b, eq_c);
    a3 = __fmul_rn(__fmul_rn(a, a), a);
  }
  return !(a3 < __fmul_rn(b, 6.75f));
}

// Two Newton steps of the equilibrium radius; res: |df| of the second
__device__ inline float eq_newton2(float rdi, float eq_a, float eq_b, float eq_c, float& res) {
  float df = 0.0f;
  for (int s = 0; s < 2; ++s) {
    const float rd2 = __fmul_rn(rdi, rdi);
    const float d1 = __fadd_rn(__fmul_rn(__fmul_rn(rd2, rdi), eq_c), __fsub_rn(eq_b, __fmul_rn(eq_a, rd2)));
    const float d2 = __fmul_rn(rd2, __fsub_rn(__fmul_rn(__fmul_rn(3.0f, rdi), eq_c), __fmul_rn(2.0f, eq_a)));
    df = __fdiv_rn(d1, d2);
    rdi = __fsub_rn(rdi, __fmul_rn(rdi, df));
  }
  res = fabsf(df);
  return rdi;
}

__device__ inline float block_max(float v, float* sh) {
  sh[threadIdx.x] = v;
  __syncthreads();
  for (int s = blockDim.x / 2; s > 0; s >>= 1) {
    if (threadIdx.x < s) sh[threadIdx.x] = fmaxf(sh[threadIdx.x], sh[threadIdx.x + s]);
    __syncthreads();
  }
  const float r = sh[0];
  __syncthreads();
  return r;
}

// One CUDA block per CPU block: the SDs of the block (key: device block * ncb + cell in it, invalid: none),
// their equilibrium radii (sdr), and per CPU block the valid SDs and the range of the multiplicities
__global__ void __launch_bounds__(kInitThreads) k_init_make(InitCfg c, const int32_t* __restrict__ cblk,
                                                             const int32_t* __restrict__ clocal, int ncb,
                                                             uint32_t invalid, uint32_t* __restrict__ key,
                                                             int32_t* __restrict__ val, float* __restrict__ sdr,
                                                             int32_t* __restrict__ qcell, float* __restrict__ qeqb,
                                                             int32_t* __restrict__ sdvnum, double* __restrict__ nmax,
                                                             double* __restrict__ nmin, int* __restrict__ over) {
  __shared__ double sh_max[kInitThreads], sh_min[kInitThreads];
  __shared__ float sh_res[kInitThreads];
  __shared__ int sh_cnt[kInitThreads];
  const int b = blockIdx.x;
  const int nv = c.nvalid[b];
  const int64_t q0 = c.qstart[b];
  double tmax = -DBL_MAX, tmin = DBL_MAX;
  int cnt = 0;
  bool ov = false;
  for (int k = threadIdx.x; k < nv; k += blockDim.x) {
    int64_t qz, qx, qy;
    init_position(c, b, k, qz, qx, qy);
    const int64_t cell = c.g.lin(qz >> kShiftBits, qx >> kShiftBits, qy >> kShiftBits);
    float asl;
    int64_t n;
    double tmp;
    bool o;
    init_attribute(c, b, k, int(qz >> kShiftBits), asl, n, tmp, o);
    tmax = fmax(tmax, tmp);
    tmin = fmin(tmin, tmp);
    ov |= o;
    const int64_t q = q0 + k;
    key[q] = n != 0 ? uint32_t(cblk[cell]) * uint32_t(ncb) + uint32_t(clocal[cell]) : invalid;
    val[q] = int32_t(q);
    if (n != 0) ++cnt;
    if (c.do_cond) {
      const float eq_b = __fmul_rn(__fadd_rn(0.0f, __fdiv_rn(__fmul_rn(asl, c.aslion), c.aslmw)), c.asl_ff_fac);
      const float eq_a = c.eqa[cell], eq_c = c.ss[cell];
      const float rat = __fdiv_rn(eq_b, eq_a);
      sdr[q] = eq_iterated(eq_a, eq_b, eq_c) ? __fsqrt_rn(rat) : __fsqrt_rn(__fmul_rn(rat, 3.0f));
      qcell[q] = int32_t(cell);
      qeqb[q] = eq_b;
    } else {
      sdr[q] = 0.0f;
    }
  }
  // the iterations of the equilibrium radii, while one SD of the block has not converged
  if (c.do_cond) {
    __syncthreads();
    for (int m = 2; m <= 20; m += 2) {
      float tres = 0.0f;
      for (int k = threadIdx.x; k < nv; k += blockDim.x) {
        const int64_t q = q0 + k;
        const int32_t cell = qcell[q];
        const float eq_a = c.eqa[cell], eq_c = c.ss[cell], eq_b = qeqb[q];
        if (!eq_iterated(eq_a, eq_b, eq_c)) continue;
        float res;
        sdr[q] = eq_newton2(sdr[q], eq_a, eq_b, eq_c, res);
        tres = fmaxf(tres, res);
      }
      if (block_max(tres, sh_res) < c.error) break;
    }
  }
  sh_max[threadIdx.x] = tmax;
  sh_min[threadIdx.x] = tmin;
  sh_cnt[threadIdx.x] = cnt + (ov ? 1 << 30 : 0);
  __syncthreads();
  for (int s = blockDim.x / 2; s > 0; s >>= 1) {
    if (threadIdx.x < s) {
      sh_max[threadIdx.x] = fmax(sh_max[threadIdx.x], sh_max[threadIdx.x + s]);
      sh_min[threadIdx.x] = fmin(sh_min[threadIdx.x], sh_min[threadIdx.x + s]);
      sh_cnt[threadIdx.x] = (sh_cnt[threadIdx.x] & ((1 << 30) - 1)) + (sh_cnt[threadIdx.x + s] & ((1 << 30) - 1)) +
                            ((sh_cnt[threadIdx.x] | sh_cnt[threadIdx.x + s]) & (1 << 30));
    }
    __syncthreads();
  }
  if (threadIdx.x == 0) {
    sdvnum[b] = sh_cnt[0] & ((1 << 30) - 1);
    nmax[b] = sh_max[0];
    nmin[b] = sh_min[0];
    if (sh_cnt[0] & (1 << 30)) atomicExch(over, 1);
  }
}

// The first sorted SD of every device block (key / ncb; nb: after the last)
__global__ void k_init_starts(int64_t num, int nb, int ncb, const uint32_t* __restrict__ key,
                              int32_t* __restrict__ start) {
  const int64_t c = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (c > nb) return;
  int64_t lo = 0, hi = num;
  while (lo < hi) {
    const int64_t mid = (lo + hi) >> 1;
    if (int64_t(key[mid] / uint32_t(ncb)) < c) lo = mid + 1;
    else hi = mid;
  }
  start[c] = int32_t(lo);
}

// SD p of the sorted order (val: its SD) into its slot: made again as in k_init_make, with the radius of it
__global__ void k_init_place(InitCfg c, int64_t num, const int32_t* __restrict__ val, const float* __restrict__ sdr,
                             const int32_t* __restrict__ gstart, const int32_t* __restrict__ bseg,
                             const int32_t* __restrict__ cblk, const int32_t* __restrict__ clocal,
                             int32_t* __restrict__ cell_out, uint8_t* __restrict__ lcell_out,
                             uint64_t* __restrict__ pos_out, int64_t* __restrict__ n_out, float* __restrict__ r_out,
                             float* __restrict__ asl_out, int32_t* __restrict__ tid, int32_t* __restrict__ tir,
                             int32_t* __restrict__ tpr) {
  const int64_t p = blockIdx.x * int64_t(blockDim.x) + threadIdx.x;
  if (p >= num) return;
  const int64_t q = val[p];
  int lo = 0, hi = c.nbc;  // the CPU block of q: qstart[b] <= q < qstart[b + 1]
  while (hi - lo > 1) {
    const int mid = (lo + hi) >> 1;
    if (c.qstart[mid] <= q) lo = mid;
    else hi = mid;
  }
  const int b = lo, k = int(q - c.qstart[b]);
  int64_t qz, qx, qy;
  init_position(c, b, k, qz, qx, qy);
  const int64_t cell = c.g.lin(qz >> kShiftBits, qx >> kShiftBits, qy >> kShiftBits);
  float asl;
  int64_t n;
  double tmp;
  bool o;
  init_attribute(c, b, k, int(qz >> kShiftBits), asl, n, tmp, o);
  const int gb = cblk[cell];
  const int64_t slot = bseg[gb] + (p - gstart[gb]);
  cell_out[slot] = int32_t(cell);
  lcell_out[slot] = uint8_t(clocal[cell]);
  pos_out[slot] = pack_pos(int(qz & (kQG - 1)), int(qx & (kQG - 1)), int(qy & (kQG - 1)));
  n_out[slot] = n;
  r_out[slot] = sdr[q];
  asl_out[slot] = asl;
  if (tid) {
    tid[slot] = c.sst[b] + k;
    tir[slot] = int32_t(c.rank);
    tpr[slot] = int32_t(c.rank);
  }
}

extern "C" {

// capacity: SD slots of the CPU arrays (the device slots follow the block layout, build_layout).
// fit: not used (the device arrays are sized by the SDs of sdm_gpu_load_blocks).
void sdm_gpu_init(int KA, int KS, int KE, int IA, int IS, int IE, int JA, int JS, int JE,
                  int capacity, int fit, int check) {
  (void)fit;
  if (S.ready) free_state();
  S.g = Grid{KA, KS, KE, IA, IS, IE, JA, JS, JE};
  S.slots = capacity;
  S.check = check != 0;
  const int64_t nc = S.g.size();
  setup_blocks();
  SDM_CUDA_CHECK(cudaMallocHost(&S.h_nm, 2 * sizeof(int32_t)));
  SDM_CUDA_CHECK(cudaMallocHost(&S.h_flags, 2 * kNumFlags * sizeof(int32_t)));
  for (cudaEvent_t& e : S.flag_ev) SDM_CUDA_CHECK(cudaEventCreateWithFlags(&e, cudaEventDisableTiming));
  SDM_CUDA_CHECK(cudaMalloc(&S.flags, kNumFlags * sizeof(int32_t)));
  SDM_CUDA_CHECK(cudaMemset(S.flags, 0, kNumFlags * sizeof(int32_t)));
  SDM_CUDA_CHECK(cudaMalloc(&S.nsel, 4 * sizeof(int32_t)));
  SDM_CUDA_CHECK(cudaMalloc(&S.kstart, sizeof(int32_t) * (S.nb + 1)));
  SDM_CUDA_CHECK(cudaMalloc(&S.prec, sizeof(double) * IA * JA));
  SDM_CUDA_CHECK(cudaMalloc(&S.iarea, sizeof(double) * IA * JA));
  SDM_CUDA_CHECK(cudaMalloc(&S.rhow_old, sizeof(double) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.rhow_new, sizeof(double) * nc));
  SDM_CUDA_CHECK(cudaMemset(S.rhow_old, 0, sizeof(double) * nc));  // the cells outside the interior stay 0
  SDM_CUDA_CHECK(cudaMemset(S.rhow_new, 0, sizeof(double) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.ivolume, sizeof(double) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.ecoll, sizeof(float) * 22 * 17));
  SDM_CUDA_CHECK(cudaMalloc(&S.events, sizeof(unsigned long long)));
  SDM_CUDA_CHECK(cudaMalloc(&S.erow, sizeof(float) * 17));
  SDM_CUDA_CHECK(cudaMalloc(&S.coal_stats, sizeof(double) * 4));
  SDM_CUDA_CHECK(cudaMalloc(&S.coal_maxsub, sizeof(unsigned int)));
  SDM_CUDA_CHECK(cudaMemset(S.coal_stats, 0, sizeof(double) * 4));
  SDM_CUDA_CHECK(cudaMemset(S.coal_maxsub, 0, sizeof(unsigned int)));
  SDM_CUDA_CHECK(cudaMalloc(&S.coal_flag, sizeof(int32_t) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.cell_count, sizeof(int32_t) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.act_bound, sizeof(float) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.coal_cells, sizeof(int32_t) * nc));
  SDM_CUDA_CHECK(cudaMalloc(&S.coal_n, 2 * sizeof(int32_t)));
  SDM_CUDA_CHECK(cudaMalloc(&S.bflag, sizeof(int32_t) * S.nb));
  SDM_CUDA_CHECK(cudaMalloc(&S.blist, sizeof(int32_t) * S.nb));
  SDM_CUDA_CHECK(cudaMemset(S.coal_flag, 0, sizeof(int32_t) * nc));  // the cells outside the interior stay 0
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

// buf: the buffer of the paper's CPU blocks per cell of every level (Fortran k = 1..KA); the sums over the cells
// of every device block (block_slots)
void sdm_gpu_set_buffer(const double* buf, int KA) {
  if (KA != S.g.KA) {
    std::fprintf(stderr, "SDM_GPU: sdm_gpu_set_buffer with %d levels, the grid has %d\n", KA, S.g.KA);
    std::abort();
  }
  std::vector<double> sum(S.nb, 0.0);
  for (size_t c = 0; c < S.h_cblk.size(); ++c)
    if (S.h_cblk[c] >= 0) sum[S.h_cblk[c]] += buf[c % size_t(KA)];
  S.h_bbuf.resize(S.nb);
  for (int b = 0; b < S.nb; ++b) S.h_bbuf[b] = int32_t(std::llround(sum[b]));
  if (!S.bbuf) SDM_CUDA_CHECK(cudaMalloc(&S.bbuf, sizeof(int32_t) * S.nb));
  SDM_CUDA_CHECK(cudaMemcpy(S.bbuf, S.h_bbuf.data(), sizeof(int32_t) * S.nb, cudaMemcpyHostToDevice));
}

void sdm_gpu_finalize() {
  if (S.ready) free_state();
}

// Inverse cell volume (SDM grid) and inverse column area (IA*JA); host or device addresses.
void sdm_gpu_set_grid(const double* ivolume, const double* iarea) {
  SDM_CUDA_CHECK(cudaMemcpy(S.ivolume, ivolume, sizeof(double) * S.g.size(), cudaMemcpyDefault));
  SDM_CUDA_CHECK(cudaMemcpy(S.iarea, iarea, sizeof(double) * S.g.IA * S.g.JA, cudaMemcpyDefault));
}

// The initial SDs made on the device (see InitCfg) straight into the device layout. CPU block b (0-based) has
// its first slot sst[b] (1-based) and nvalid[b] SDs, its first cell (ksba, isba, jsba) and nzb x nxb x nyb
// cells; cdfb: CDFB(KS2-1:KE2) of every block (use_dens); vt: the Sobol direction numbers of dimensions 1..4,
// idx0 + b * advance the first point of block b; table = 1: the aerosol radius from the proposal distribution of
// tx, tcdf, tdist (nmesh points, binary search in iters steps; alpha0 = 1: the density n0 / n12); aer: the aerosol
// terms of InitCfg (lmin .. delta2);
// dens_ref: the reference density of the KA levels; ss, eq_a: host arrays of the SDM grid (do_cond).
// Returns per CPU block the SDs with a multiplicity (sdvnum) and the range of the multiplicities before the
// rounding; over = 1: a multiplicity exceeds the 64-bit integers.
void sdm_gpu_mkinit(int nbc, const int* sst, const int* nvalid, const int* ksba, const int* isba, const int* jsba,
                    int nzb, int nxb, int nyb, const double* cdfb, int use_dens, int use_qmc, const int64_t* vt,
                    double recipd, int64_t idx0, int64_t advance, int table, int nmesh, int iters,
                    const double* tx, const double* tcdf, const double* tdist, int alpha0, double n12,
                    const double* aer, const double* dens_ref,
                    double dens50, int stochastic, double check, int do_cond, const float* ss, const float* eq_a,
                    float aslion, float aslmw, float asl_ff_fac, float error, int track, int* sdvnum,
                    double* nmax, double* nmin, int* over) {
  S.cell_stats = false;
  const Grid& g = S.g;
  const int64_t nc = g.size();
  const int nb = S.nb, ncb = S.ncb;
  std::vector<int64_t> qstart(size_t(nbc) + 1, 0);
  for (int b = 0; b < nbc; ++b) qstart[b + 1] = qstart[b] + nvalid[b];
  const int64_t nq = qstart[nbc];
  if (nq >= INT32_MAX) {
    std::fprintf(stderr, "SDM_GPU: %lld initial SDs exceed the 32-bit index\n", (long long)nq);
    std::abort();
  }
  // inputs on the device
  std::vector<void*> tmp;
  auto up = [&](const void* h, size_t bytes) -> void* {
    void* d = nullptr;
    SDM_CUDA_CHECK(cudaMalloc(&d, std::max<size_t>(bytes, 8)));
    if (bytes > 0) SDM_CUDA_CHECK(cudaMemcpy(d, h, bytes, cudaMemcpyHostToDevice));
    tmp.push_back(d);
    return d;
  };
  InitCfg c{};
  c.g = g;
  c.nbc = nbc; c.nzb = nzb; c.nxb = nxb; c.nyb = nyb;
  c.sst = static_cast<const int32_t*>(up(sst, sizeof(int32_t) * nbc));
  c.nvalid = static_cast<const int32_t*>(up(nvalid, sizeof(int32_t) * nbc));
  c.qstart = static_cast<const int64_t*>(up(qstart.data(), sizeof(int64_t) * (nbc + 1)));
  c.ksba = static_cast<const int32_t*>(up(ksba, sizeof(int32_t) * nbc));
  c.isba = static_cast<const int32_t*>(up(isba, sizeof(int32_t) * nbc));
  c.jsba = static_cast<const int32_t*>(up(jsba, sizeof(int32_t) * nbc));
  c.cdfb = use_dens ? static_cast<const double*>(up(cdfb, sizeof(double) * nbc * (nzb + 1))) : nullptr;
  c.use_dens = use_dens; c.use_qmc = use_qmc; c.stochastic = stochastic; c.do_cond = do_cond;
  c.vt = static_cast<const int64_t*>(up(vt, sizeof(int64_t) * 4 * kSobolBits));
  c.recipd = recipd; c.idx0 = idx0; c.advance = advance;
  c.table = table; c.nmesh = nmesh; c.iters = iters; c.alpha0 = alpha0; c.n12 = n12;
  if (table) {
    c.tx = static_cast<const double*>(up(tx, sizeof(double) * nmesh));
    c.tcdf = static_cast<const double*>(up(tcdf, sizeof(double) * nmesh));
    c.tdist = static_cast<const double*>(up(tdist, sizeof(double) * nmesh));
  }
  c.lmin = aer[0]; c.lrange = aer[1]; c.c43pi = aer[2]; c.rho = aer[3]; c.fac_aero = aer[4];
  c.lrb1 = aer[5]; c.den1 = aer[6]; c.lrb2 = aer[7]; c.den2 = aer[8];
  c.n1 = aer[9]; c.s1 = aer[10]; c.n2 = aer[11]; c.s2 = aer[12]; c.c_nc = aer[13]; c.nasl = aer[14]; c.delta2 = aer[15];
  c.dens_ref = static_cast<const double*>(up(dens_ref, sizeof(double) * g.KA));
  c.dens50 = dens50; c.check = check;
  c.ss = do_cond ? static_cast<const float*>(up(ss, sizeof(float) * nc)) : nullptr;
  c.eqa = do_cond ? static_cast<const float*>(up(eq_a, sizeof(float) * nc)) : nullptr;
  c.aslion = aslion; c.aslmw = aslmw; c.asl_ff_fac = asl_ff_fac; c.error = error;
  c.k0 = S.seed; c.rank = S.rank;
  // the SDs, their keys and radii
  uint32_t *key = nullptr, *key_alt = nullptr;
  int32_t *val = nullptr, *val_alt = nullptr, *qcell = nullptr, *d_sdvnum = nullptr, *gstart = nullptr;
  int* d_over = nullptr;
  float *sdr = nullptr, *qeqb = nullptr;
  double *d_nmax = nullptr, *d_nmin = nullptr;
  const size_t q = size_t(std::max<int64_t>(nq, 1));
  SDM_CUDA_CHECK(cudaMalloc(&key, sizeof(uint32_t) * q));
  SDM_CUDA_CHECK(cudaMalloc(&key_alt, sizeof(uint32_t) * q));
  SDM_CUDA_CHECK(cudaMalloc(&val, sizeof(int32_t) * q));
  SDM_CUDA_CHECK(cudaMalloc(&val_alt, sizeof(int32_t) * q));
  SDM_CUDA_CHECK(cudaMalloc(&sdr, sizeof(float) * q));
  if (do_cond) {
    SDM_CUDA_CHECK(cudaMalloc(&qcell, sizeof(int32_t) * q));
    SDM_CUDA_CHECK(cudaMalloc(&qeqb, sizeof(float) * q));
  }
  SDM_CUDA_CHECK(cudaMalloc(&d_sdvnum, sizeof(int32_t) * nbc));
  SDM_CUDA_CHECK(cudaMalloc(&d_nmax, sizeof(double) * nbc));
  SDM_CUDA_CHECK(cudaMalloc(&d_nmin, sizeof(double) * nbc));
  SDM_CUDA_CHECK(cudaMalloc(&d_over, sizeof(int)));
  SDM_CUDA_CHECK(cudaMalloc(&gstart, sizeof(int32_t) * (nb + 1)));
  SDM_CUDA_CHECK(cudaMemsetAsync(d_over, 0, sizeof(int), S.stream));
  int bits = 1;
  while ((uint64_t(1) << bits) <= uint64_t(nb) * uint64_t(ncb)) ++bits;
  const uint32_t invalid = uint32_t(nb) * uint32_t(ncb);
  if (nbc > 0)
    k_init_make<<<nbc, kInitThreads, 0, S.stream>>>(c, S.cblk, S.clocal, ncb, invalid, key, val, sdr, qcell, qeqb,
                                                    d_sdvnum, d_nmax, d_nmin, d_over);
  SDM_CUDA_CHECK(cudaGetLastError());
  // stable sort by device block and cell: the SDs of a cell in the order of the CPU blocks
  cub::DoubleBuffer<uint32_t> dkey(key, key_alt);
  cub::DoubleBuffer<int32_t> dval(val, val_alt);
  size_t bytes = 0;
  if (nq > 0) {
    cub::DeviceRadixSort::SortPairs(nullptr, bytes, dkey, dval, int(nq), 0, bits, S.stream);
    ensure_cub(bytes);
    cub::DeviceRadixSort::SortPairs(S.cub_tmp, bytes, dkey, dval, int(nq), 0, bits, S.stream);
  }
  const int th = 256;
  k_init_starts<<<blocks_for(int64_t(nb) + 1, th), th, 0, S.stream>>>(nq, nb, ncb, dkey.Current(), gstart);
  SDM_CUDA_CHECK(cudaGetLastError());
  std::vector<int32_t> hstart(size_t(nb) + 1);
  SDM_CUDA_CHECK(cudaMemcpyAsync(hstart.data(), gstart, sizeof(int32_t) * (nb + 1), cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaMemcpyAsync(sdvnum, d_sdvnum, sizeof(int32_t) * nbc, cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaMemcpyAsync(nmax, d_nmax, sizeof(double) * nbc, cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaMemcpyAsync(nmin, d_nmin, sizeof(double) * nbc, cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaMemcpyAsync(over, d_over, sizeof(int), cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  // the slots of the device blocks, then every SD into its slot
  int32_t* sorted = dval.Current();
  int32_t* other = sorted == val ? val_alt : val;
  for (void* p : {(void*)key, (void*)key_alt, (void*)other, (void*)qcell, (void*)qeqb}) cudaFree(p);
  const int64_t nsd = hstart[nb];
  std::vector<int64_t> count(nb);
  for (int b = 0; b < nb; ++b) count[b] = hstart[b + 1] - hstart[b];
  S.src_index.clear();
  S.src_block.clear();
  S.load_src.clear();
  prepare_layout(count, nsd, track != 0);
  const size_t cap = size_t(S.cap);
  SDM_CUDA_CHECK(cudaMemsetAsync(S.cell, 0, sizeof(int32_t) * cap, S.stream));
  SDM_CUDA_CHECK(cudaMemsetAsync(S.lcell, 0, cap, S.stream));
  SDM_CUDA_CHECK(cudaMemsetAsync(S.pos, 0, sizeof(uint64_t) * cap, S.stream));
  SDM_CUDA_CHECK(cudaMemsetAsync(S.r, 0, sizeof(float) * cap, S.stream));
  SDM_CUDA_CHECK(cudaMemsetAsync(S.asl, 0, sizeof(float) * cap, S.stream));
  if (S.tid)
    for (int32_t* p : {S.tid, S.tir, S.tpr}) SDM_CUDA_CHECK(cudaMemsetAsync(p, 0, sizeof(int32_t) * cap, S.stream));
  if (nsd > 0)
    k_init_place<<<blocks_for(nsd, th), th, 0, S.stream>>>(c, nsd, sorted, sdr, gstart, S.bseg, S.cblk, S.clocal,
                                                           S.cell, S.lcell, S.pos, S.n, S.r, S.asl, S.tid, S.tir,
                                                           S.tpr);
  SDM_CUDA_CHECK(cudaGetLastError());
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  for (void* p : {(void*)sorted, (void*)sdr, (void*)d_sdvnum, (void*)d_nmax, (void*)d_nmin, (void*)d_over,
                  (void*)gstart})
    cudaFree(p);
  for (void* p : tmp) cudaFree(p);
}

// Copy the SDs from the CPU block layout to the device.
// Block b (0-based) holds CPU indices sst[b]..sen2[b] (1-based); its first cell has Fortran
// index (ksba, isba, jsba); positions are relative to the block centre (nzb/2, nxb/2, nyb/2)
// in fixed-point units stored as float. Empty slots carry kInvalid.
void sdm_gpu_load_blocks(int nb, const int* sst, const int* sen2, const int* ksba,
                         const int* isba, const int* jsba, int nzb, int nxb, int nyb,
                         const float* sdrk, const float* sdri, const float* sdrj,
                         const int64_t* sdn, const float* sdr, const float* sdasl) {
  S.cell_stats = false;
  HostSDs h;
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
      h.cell.push_back(int32_t(g.lin(qz >> kShiftBits, qx >> kShiftBits, qy >> kShiftBits)));
      h.pos.push_back(pack_pos(int(qz & (kQG - 1)), int(qx & (kQG - 1)), int(qy & (kQG - 1))));
      h.n.push_back(sdn[s]);
      h.r.push_back(sdr[s]);
      h.asl.push_back(sdasl[s]);
      if (S.check) h.src.push_back(int32_t(S.src_index.size()));
      S.src_index.push_back(s);
      S.src_block.push_back(b);
    }
  }
  build_layout(h);
  SDM_CUDA_CHECK(cudaGetLastError());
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
  S.cell_stats = false;
  MotionInputs in{velz, velx, vely, velz_dx, velz_dy, velx_dy, velx_dz, vely_dx, vely_dz};
  k_scale_fields<<<blocks_for(nc, th), th, 0, S.stream>>>(nc, in, dt, dz, dx, dy, S.mf);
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
  k_motion<<<block_grid(), th, 0, S.stream>>>(S.g, S.mf, S.bseg, S.bcnt, S.cblk, S.cell, S.pos, S.r,
                                              do_precipitation ? S.mf.vt : nullptr, fac, S.cell_new, S.wrap_x,
                                              S.wrap_y, far, S.mflag, S.nbz, S.nbx, S.nby, S.flags, S.clocal,
                                              S.lcell_new);
  SDM_CUDA_CHECK(cudaGetLastError());
  S.cells_moved = true;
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
  std::vector<int64_t> nn(S.num);
  SDM_CUDA_CHECK(cudaMemcpy(nn.data(), S.n, sizeof(int64_t) * S.num, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(src.data(), S.src, sizeof(int32_t) * S.num, cudaMemcpyDeviceToHost));
  // after sdm_gpu_motion: the new cells, wrapped where the CPU version wraps only in its boundary step
  SDM_CUDA_CHECK(cudaMemcpy(cell.data(), S.cells_moved ? S.cell_new : S.cell, sizeof(int32_t) * S.num,
                            cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(pos.data(), S.pos, sizeof(uint64_t) * S.num, cudaMemcpyDeviceToHost));
  const Grid& g = S.g;
  int nd = 0, nlive = 0;
  int64_t md = 0;
  for (int s = 0; s < S.num; ++s) {
    if (nn[s] <= 0) continue;  // empty slot
    ++nlive;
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
  *ncompared = nlive;
  *ndiffer = nd;
  *maxdiff = md;
}

// Condensation / evaporation for one microphysics step. ss, eq_a and dtivfdk are the per-cell
// coefficients of sdm_condevp_calc_coef. Leaves the liquid water density before and after the
// step on the device (sdm_gpu_get_rhow). ventilation: 1 for the ventilation factor of the SDs
// (SDM_ventilation).
void sdm_gpu_condensation(const float* ss, const float* eq_a, const float* dtivfdk, float aslion,
                          float aslmw, double one_pi, double rho_water, int ventilation) {
  CondParams p{};
  p.aslion = aslion;
  p.aslmw = aslmw;
  p.asl_ff_fac = (4.3E-6f * 1.0e18f) / 1.0e12f;  // ASL_FF [m3] -> [um3], [pg] -> [g]
  // the new radii go to the work array, which then becomes the radius array (r_old: the radii
  // before the step)
  if (ventilation)
    k_condensation<true><<<block_grid(), kCondThreads, 0, S.stream>>>(S.bseg, S.bcnt, S.cell, S.asl, ss, eq_a,
                                                                      dtivfdk, p, S.r, S.r_old);
  else
    k_condensation<false><<<block_grid(), kCondThreads, 0, S.stream>>>(S.bseg, S.bcnt, S.cell, S.asl, ss, eq_a,
                                                                       dtivfdk, p, S.r, S.r_old);
  std::swap(S.r, S.r_old);
  const double fac = 4.0 / 3.0 * one_pi * rho_water;
const int nw = block_warps();
  k_block_rhow<<<S.nb, 32 * nw, 2 * sizeof(double) * nw * S.ncb, S.stream>>>(
      S.bseg, S.bcnt, S.bcell, S.ncb, S.lcell, S.n, S.r_old, S.r, S.asl, p, S.ivolume, fac, S.rhow_old, S.rhow_new,
      S.cell_count, S.act_bound);
  S.cell_stats = true;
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
  std::vector<int64_t> nn(S.num);
  SDM_CUDA_CHECK(cudaMemcpy(nn.data(), S.n, sizeof(int64_t) * S.num, cudaMemcpyDeviceToHost));
  int nd = 0, nlive = 0;
  float mr = 0.0f;
  for (int s = 0; s < S.num; ++s) {
    if (nn[s] <= 0) continue;  // empty slot
    ++nlive;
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
  *ncompared = nlive;
  *ndiffer = nd;
  *max_rel_r = mr;
  *max_rel_rhow = vmax > 0.0 ? dmax / vmax : dmax;
}

// Collision efficiency table (ecoll_t(22,0:16) of sdm_coales_main), Philox seed, MPI rank and the counter of
// the first coalescence step of this run (0 from the initial time; after a restart, the steps already made, so
// that the random numbers of the run before are not used again).
void sdm_gpu_coalescence_setup(const float* ecoll_t, int seed, int rank, int64_t first_step) {
  SDM_CUDA_CHECK(cudaMemcpy(S.ecoll, ecoll_t, sizeof(float) * 22 * 17, cudaMemcpyHostToDevice));
  float erow[17];
  for (int k = 0; k < 17; ++k) {
    erow[k] = 0.0f;
    for (int i = 0; i < 22; ++i) erow[k] = std::max(erow[k], ecoll_t[i + 22 * k]);
  }
  SDM_CUDA_CHECK(cudaMemcpy(S.erow, erow, sizeof(erow), cudaMemcpyHostToDevice));
  S.seed = uint32_t(seed);
  S.rank = uint32_t(rank);
  S.coal_step = uint32_t(first_step);
  S.steps = first_step;
}

// Stochastic coalescence for one microphysics step. dens, temp and pres are the fields after
// the condensation update (for the terminal velocity and activation). SDs must still be
// sorted by cell (sdm_gpu_condensation). With with_totals, returns the totals of
// multiplicity and of multiplicity * r^3 before and after, and the number of coalescing pairs. substep: 1 for
// the substeps of SDM_coalescence_substep = "adaptive".
void sdm_gpu_coalescence(const double* dens, const double* temp, const double* pres, double dt,
                         float aslion, float aslmw, int all_cells, int substep, int with_totals,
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
  p.substep = substep;
  p.k0 = S.seed;
  p.k1 = S.coal_step++;
  p.rank = S.rank;
  // the cells to coalesce (from the cell values of the condensation step when it ran: no pass over the SDs),
  // then one warp per listed cell (enough warps to fill the GPU once)
  if (S.cell_stats)
    k_cell_flags<<<S.nb, 32 * ((S.ncb + 31) / 32), 0, S.stream>>>(S.bcell, S.ncb, temp, S.cell_count, S.act_bound,
                                                                   p, S.coal_flag, S.bflag);
  else
    k_block_flags<<<S.nb, 32 * block_warps(), 0, S.stream>>>(S.bseg, S.bcnt, S.bcell, S.ncb, S.lcell, temp, S.r,
                                                              S.asl, p, S.coal_flag, S.bflag);
  S.cell_stats = false;
  if (!S.ord_valid) {  // the cells of the blocks with coalescence by cell
    thrust::counting_iterator<int32_t> itb(0);
    size_t bb = 0;
    cub::DeviceSelect::Flagged(nullptr, bb, itb, S.bflag, S.blist, S.coal_n + 1, S.nb, S.stream);
    ensure_cub(bb);
    cub::DeviceSelect::Flagged(S.cub_tmp, bb, itb, S.bflag, S.blist, S.coal_n + 1, S.nb, S.stream);
    k_block_order<<<S.nb, kOrderThreads, 0, S.stream>>>(S.blist, S.coal_n + 1, S.bseg, S.bcnt, S.bcell, S.ncb,
                                                        S.lcell, S.ord, S.cstart, S.cend);
  }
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
  k_coalescence<<<coal_blocks, 128, 0, S.stream>>>(S.coal_cells, S.coal_n, S.cstart, S.cend, S.ord, S.ivolume,
                                                   S.mf.vt, S.ecoll, S.erow, p, S.n, S.r, S.asl, S.pair, S.events,
                                                   S.mflag, S.coal_stats, S.coal_maxsub);
  SDM_CUDA_CHECK(cudaGetLastError());
  if (with_totals) {
    SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
    unsigned long long ev = 0;
    SDM_CUDA_CHECK(cudaMemcpy(&ev, S.events, sizeof(ev), cudaMemcpyDeviceToHost));
    *events = int64_t(ev);
    totals(n_after, m_after);
  }
}

// Coalescence since the start of the run: pairs whose events were capped by the multiplicities, collisions
// lost by the cap (events beyond floor(xi_max / xi_min) times xi_min), cells that took substeps, substeps
// beyond the first, and the largest number of substeps of a cell.
void sdm_gpu_coalescence_stats(double* out) {
  unsigned int m = 0;
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  SDM_CUDA_CHECK(cudaMemcpy(out, S.coal_stats, sizeof(double) * 4, cudaMemcpyDeviceToHost));
  SDM_CUDA_CHECK(cudaMemcpy(&m, S.coal_maxsub, sizeof(m), cudaMemcpyDeviceToHost));
  out[4] = double(m);
}

// Liquid water density before and after the last condensation step.
// Mass ratios of haze, cloud and rain droplets for the history (k_hydrometeors). dens, temp: SDM-grid
// fields; q: SDM-grid array (KA,IA,JA,3) that receives QH, QC, QR in its interior cells. Device
// addresses; launched on the stream without waiting.
// Number densities of haze, cloud and rain droplets and of the SDs for the history (k_numbers) into
// q(KA,IA,JA,4): NH, NC, NR, SND in the interior cells. Device addresses, launched without waiting.
void sdm_gpu_numbers(const double* dens, const double* temp, float rqc2qr, float aslion, float aslmw,
                     double* q) {
  ensure_ord();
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
  k_numbers<<<blocks_for(ncell, th), th, 0, S.stream>>>(g, S.cstart, S.cend, S.ord, S.n, S.r, S.asl, temp, dens, S.ivolume,
                                                       p, q, q + nc, q + 2 * nc, q + 3 * nc);
  SDM_CUDA_CHECK(cudaGetLastError());
}

void sdm_gpu_hydrometeors(const double* dens, const double* temp, float rqc2qr, float aslion,
                          float aslmw, double one_pi, double rho_water, double* q) {
  ensure_ord();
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
  k_hydrometeors<<<blocks_for(ncell, th), th, 0, S.stream>>>(g, S.cstart, S.cend, S.ord, S.n, S.r, S.asl, temp, dens,
                                                    S.ivolume, p, q, q + nc, q + 2 * nc);
  SDM_CUDA_CHECK(cudaGetLastError());
}

void sdm_gpu_get_rhow(double* rhow_old, double* rhow_new) {
  const int64_t nc = S.g.size();
  SDM_CUDA_CHECK(cudaMemcpyAsync(rhow_old, S.rhow_old, sizeof(double) * nc, cudaMemcpyDefault, S.stream));
  SDM_CUDA_CHECK(cudaMemcpyAsync(rhow_new, S.rhow_new, sizeof(double) * nc, cudaMemcpyDefault, S.stream));
}

// End of the microphysics step: lateral exchange with the neighbours of PRC_next_2Dtopology in the Fortran
// communicator comm_f, precipitation through the bottom (sflx_rain, IA*JA), removal above the top and of
// merged SDs, and the movers into their new blocks. With one process (periodic in x and y) the host does
// not wait for the device.
void sdm_gpu_boundary(int comm_f, int west, int east, int south, int north, double dt,
                      double one_pi, double rho_water, double* sflx_rain) {
  const Grid& g = S.g;
  const int64_t ncol = int64_t(g.IA) * g.JA;
  const int th = 256;
  MPI_Comm comm = MPI_Comm_f2c(MPI_Fint(comm_f));
  int me = 0;
  MPI_Comm_rank(comm, &me);
  S.cell_stats = false;
  const bool wrap_x = west == me && east == me, wrap_y = south == me && north == me;
  const bool local = wrap_x && wrap_y;
  const bool moved_now = S.cells_moved;
  if (moved_now && (wrap_x != S.wrap_x || wrap_y != S.wrap_y)) {
    std::fprintf(stderr, "SDM_GPU: the wraps of sdm_gpu_motion differ from the neighbours of the boundary step\n");
    std::abort();
  }
  S.wrap_x = wrap_x;
  S.wrap_y = wrap_y;
  // the cells after the motion (without it the cells of the step; only merged SDs move then)
  const int32_t* cell_new = moved_now ? S.cell_new : S.cell;
  // the movers in slot order, and their copies with the keys of their destinations
  {
    thrust::counting_iterator<int32_t> it(0);
    size_t bytes = 0;
    cub::DeviceSelect::Flagged(nullptr, bytes, it, S.mflag, S.sel, S.nsel, S.cap, S.stream);
    ensure_cub(bytes);
    cub::DeviceSelect::Flagged(S.cub_tmp, bytes, it, S.mflag, S.sel, S.nsel, S.cap, S.stream);
  }
  static int stage_blocks = 0;
  if (stage_blocks == 0) {
    int dev = 0, nsm = 0;
    SDM_CUDA_CHECK(cudaGetDevice(&dev));
    SDM_CUDA_CHECK(cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, dev));
    stage_blocks = 8 * nsm;
  }
  k_stage<<<stage_blocks, th, 0, S.stream>>>(g, S.cblk, S.nb, S.nsel, S.stage_cap, S.sel, cell_new, S.pos, S.n, S.r,
                                             S.asl, S.src, S.tid, S.tir, S.tpr, S.stage, S.skey, S.flags);
  const int32_t* rstart = nullptr;
  const int32_t* ridx = nullptr;
  int nrecv = 0;
  if (!local) {
    SDM_CUDA_CHECK(cudaMemcpyAsync(S.h_nm, S.nsel, sizeof(int32_t), cudaMemcpyDeviceToHost, S.stream));
    SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
    const int nm = *S.h_nm;
    unsigned far = 0;  // counted by k_motion
    if (moved_now) SDM_CUDA_CHECK(cudaMemcpy(&far, S.far, sizeof(unsigned), cudaMemcpyDeviceToHost));
    if (far > 0) {
      std::fprintf(stderr, "SDM_GPU: %u SDs crossed a lateral face from a cell not next to it in one step "
                   "(a step must move an SD by less than one cell)\n", far);
      std::abort();
    }
    if (nm > S.stage_cap) {
      std::fprintf(stderr, "SDM_GPU: %d moving SDs exceed the stage of %d\n", nm, S.stage_cap);
      std::abort();
    }
    int ns = nm;
    if (!wrap_x) exchange(comm, 0, west, east, ns);
    if (!wrap_y) exchange(comm, 1, south, north, ns);
    const int nr = ns - nm;
    if (nr > 0) {  // the received SDs by key (stable): the movers into every block and the precipitation among them
      k_iota_from<<<blocks_for(nr, th), th, 0, S.stream>>>(nr, nm, S.sidx);
      int bits = 1;
      while ((int64_t(1) << bits) < int64_t(S.nb) + ncol + 2) ++bits;
      size_t bytes = 0;
      cub::DeviceRadixSort::SortPairs(nullptr, bytes, S.skey + nm, S.skey_sorted, S.sidx, S.sidx_sorted, nr, 0, bits,
                                      S.stream);
      ensure_cub(bytes);
      cub::DeviceRadixSort::SortPairs(S.cub_tmp, bytes, S.skey + nm, S.skey_sorted, S.sidx, S.sidx_sorted, nr, 0, bits,
                                      S.stream);
      k_key_starts<<<blocks_for(int64_t(S.nb) + 1, th), th, 0, S.stream>>>(nr, S.nb, S.skey_sorted, S.kstart);
      rstart = S.kstart;
      ridx = S.sidx_sorted;
      nrecv = nr;
    }
  }
  const Blocks B = blocks();
  k_mover_ranges<<<blocks_for(S.nb, th), th, 0, S.stream>>>(S.nb, S.bseg, S.bcnt, S.sel, S.nsel, S.stage_cap, S.lstart);
  k_precipitation<<<blocks_for(ncol, th), th, 0, S.stream>>>(g, B, S.cblk, S.lstart, S.skey, S.stage, nrecv,
                                                            S.skey_sorted, ridx, S.iarea,
                                                            4.0 / 3.0 * one_pi * rho_water / dt, S.prec);
  SDM_CUDA_CHECK(cudaMemcpyAsync(sflx_rain, S.prec, sizeof(double) * ncol, cudaMemcpyDefault, S.stream));
  if (moved_now) {  // the SDs that stay are in their new cells
    std::swap(S.cell, S.cell_new);
    std::swap(S.lcell, S.lcell_new);
  }
  const Attrs a{S.cell, S.pos, S.n, S.r, S.asl, S.src, S.tid, S.tir, S.tpr, S.mflag, S.lcell, S.clocal};
  k_block_fill<<<(S.nb + kFillWarps - 1) / kFillWarps, 32 * kFillWarps, 0, S.stream>>>(
      B, S.bseg, S.bcap, S.bcnt, S.bnew, S.sel, S.lstart, S.stage, S.skey, rstart, ridx, a, S.flags);
  SDM_CUDA_CHECK(cudaGetLastError());
  std::swap(S.bcnt, S.bnew);
  relayout_blocks();
  S.cells_moved = false;
  S.ord_valid = false;
  defrag_blocks();
  check_flags();
  static bool reported = false;  // the work arrays of the boundary step are allocated by now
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
  // for a restart file, every block's SDs in cell order first: a run restarted from the file loads them in
  // that order (build_layout), so that it continues as this run
  if (!repack) rewrite_blocks();
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  const int num = S.num;  // all slots (the empty ones have n = 0 and are skipped)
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
// the SDs of the last load_blocks (load_src: their slots); store_tracking writes them to the slots of the last store_blocks.
void sdm_gpu_load_tracking(const int* id, const int* irank, const int* prank) {
  if (!S.tid) {
    SDM_CUDA_CHECK(cudaMalloc(&S.tid, sizeof(int32_t) * S.cap));
    SDM_CUDA_CHECK(cudaMalloc(&S.tir, sizeof(int32_t) * S.cap));
    SDM_CUDA_CHECK(cudaMalloc(&S.tpr, sizeof(int32_t) * S.cap));
  }
  const int num = S.num;
  std::vector<int32_t> a(num, 0), b(num, 0), c(num, 0);
  for (int s = 0; s < num; ++s) {
    const int l = S.load_src[size_t(s)];  // the SD of the load in slot s (-1: empty)
    if (l < 0) continue;
    const int q = S.src_index[l];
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

// The SDs of the SD history (HistoryPick, all = 1: every live SD) for the output worker: the
// selected SDs of all blocks in the order of the CPU block layout, in pinned host memory with
// room for one SD more (sdm_gpu_history_buffers); act (all = 1 only) gets the activation flags
// (1/0), and with track = 1 id, irank and prank the tracking numbers, after which the prank of
// every device SD becomes rank (as sdm_history_write does for the CPU arrays). temp: device
// address of the SDM-grid temperature; time: the time of the output. The host waits only for the
// number of SDs (nsel); the copies end with the work queued on the SDM stream so far
// (sdm_gpu_history_wait).
void* sdm_gpu_history_stage(const double* temp, float aslion, float aslmw, int all, int nb, int nbx,
                            int nby, const int* ksba, const int* isba, const int* jsba, int nzb,
                            int nxb, int nyb, int track, int rank, double time, int* nsel_out) {
  const Grid& g = S.g;
  const int num = S.num, th = 256;
  HydroParams hp{};
  hp.aslion = aslion;
  hp.aslmw = aslmw;
  hp.asl_ff_fac = (4.3E-6f * 1.0e18f) / 1.0e12f;  // as sdm_gpu_numbers
  hp.curvef_fac = 3.3E-7f * 1.0e6f;
  const HistoryPick pick{S.cell, S.n, S.r, S.asl, temp, hp, all != 0};
  // the selected SDs in their order
  size_t bytes = 0;
  thrust::counting_iterator<int32_t> it(0);
  cub::DeviceSelect::If(nullptr, bytes, it, S.sel, S.nsel, num, pick, S.stream);
  ensure_cub(bytes);
  cub::DeviceSelect::If(S.cub_tmp, bytes, it, S.sel, S.nsel, num, pick, S.stream);
  SDM_CUDA_CHECK(cudaMemcpyAsync(S.h_nm, S.nsel, sizeof(int32_t), cudaMemcpyDeviceToHost, S.stream));
  SDM_CUDA_CHECK(cudaStreamSynchronize(S.stream));
  const int nsel = *S.h_nm;
  if (S.hist_nb != nb) {
    cudaFree(S.hist_blk);
    SDM_CUDA_CHECK(cudaMalloc(&S.hist_blk, sizeof(int32_t) * 3 * nb));
    SDM_CUDA_CHECK(cudaMemcpy(S.hist_blk, ksba, sizeof(int32_t) * nb, cudaMemcpyHostToDevice));
    SDM_CUDA_CHECK(cudaMemcpy(S.hist_blk + nb, isba, sizeof(int32_t) * nb, cudaMemcpyHostToDevice));
    SDM_CUDA_CHECK(cudaMemcpy(S.hist_blk + 2 * nb, jsba, sizeof(int32_t) * nb, cudaMemcpyHostToDevice));
    S.hist_nb = nb;
  }
  const BlockLayout L{nbx, nby, nzb, nxb, nyb, S.hist_blk, S.hist_blk + nb, S.hist_blk + 2 * nb};
  // stable sort by block (the slots of sdm_gpu_store_blocks) and the start of every block
  int bits = 1;
  while ((1 << bits) < nb) ++bits;
  if (nsel > S.hist_cap) {
    const int cap = nsel + nsel / 4;  // room for more SDs at the next outputs
    for (int32_t** q : {&S.hist_key, &S.hist_key_sorted, &S.hist_idx}) {
      cudaFree(*q);
      SDM_CUDA_CHECK(cudaMalloc(q, sizeof(int32_t) * cap));
    }
    S.hist_cap = cap;
  }
  if (!S.hist_start) SDM_CUDA_CHECK(cudaMalloc(&S.hist_start, sizeof(int32_t) * (nb + 1)));
  int32_t *key = S.hist_key, *key_sorted = S.hist_key_sorted, *idx_sorted = S.hist_idx;
  if (nsel > 0) {
    k_history_keys<<<blocks_for(nsel, th), th, 0, S.stream>>>(g, L, nsel, S.sel, S.cell, key);
    cub::DeviceRadixSort::SortPairs(nullptr, bytes, key, key_sorted, S.sel, idx_sorted, nsel, 0, bits, S.stream);
    ensure_cub(bytes);
    cub::DeviceRadixSort::SortPairs(S.cub_tmp, bytes, key, key_sorted, S.sel, idx_sorted, nsel, 0, bits, S.stream);
  }
  k_key_starts<<<blocks_for(int64_t(nb) + 1, th), th, 0, S.stream>>>(nsel, nb, key_sorted, S.hist_start);
  HistStage* h = hist_acquire(size_t(nsel) + 1, nb);
  h->nsel = nsel;
  h->nb = nb;
  h->time = time;
  SDM_CUDA_CHECK(cudaMemcpyAsync(h->start, S.hist_start, sizeof(int32_t) * (nb + 1), cudaMemcpyDeviceToHost, S.stream));
  // attributes and positions in chunks, copied into the stage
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
  HistoryOut d{};  // the stage
  d.n = reinterpret_cast<int64_t*>(h->mem);
  float* hf = reinterpret_cast<float*>(h->mem + 8 * h->cap);
  d.rk = hf; d.ri = hf + h->cap; d.rj = hf + 2 * h->cap; d.r = hf + 3 * h->cap; d.asl = hf + 4 * h->cap;
  int32_t* hi = reinterpret_cast<int32_t*>(hf + 5 * h->cap);
  d.id = hi; d.irank = hi + h->cap; d.prank = hi + 2 * h->cap;
  d.act = reinterpret_cast<int8_t*>(hi + 3 * h->cap);
  for (int off = 0; off < nsel; off += kHistChunk) {
    const int m = std::min(kHistChunk, nsel - off);
    k_history_gather<<<blocks_for(m, th), th, 0, S.stream>>>(g, L, pick, m, idx_sorted + off, S.pos,
                                                            S.tid, S.tir, S.tpr, o);
    SDM_CUDA_CHECK(cudaGetLastError());
    auto get = [&](void* dst, const void* src, size_t bytes1) {
      SDM_CUDA_CHECK(cudaMemcpyAsync(dst, src, bytes1 * m, cudaMemcpyDeviceToHost, S.stream));
    };
    get(d.n + off, o.n, 8);
    get(d.rk + off, o.rk, 4); get(d.ri + off, o.ri, 4); get(d.rj + off, o.rj, 4);
    get(d.r + off, o.r, 4); get(d.asl + off, o.asl, 4);
    if (with_ids) { get(d.id + off, o.id, 4); get(d.irank + off, o.irank, 4); get(d.prank + off, o.prank, 4); }
    if (all) get(d.act + off, o.act, 1);
  }
  if (with_ids) k_set_prank<<<blocks_for(num, th), th, 0, S.stream>>>(num, S.tpr, rank);
  SDM_CUDA_CHECK(cudaGetLastError());
  SDM_CUDA_CHECK(cudaEventRecord(h->done, S.stream));
  *nsel_out = nsel;
  return h;
}

// Wait for the copies of a stage of sdm_gpu_history_stage; 0: done
int sdm_gpu_history_wait(void* stage) {
  const cudaError_t err = cudaEventSynchronize(static_cast<HistStage*>(stage)->done);
  if (err != cudaSuccess) {
    std::fprintf(stderr, "SDM_GPU: %s (SD history)\n", cudaGetErrorString(err));
    return 1;
  }
  return 0;
}

// The data of a stage: the SDs (nsel), their arrays (room for nsel + 1), the starts of the CPU
// blocks (nb + 1, 0-based) and the time of the output
void sdm_gpu_history_buffers(void* stage, int* nsel, double* time, int32_t** start, int64_t** n,
                             float** rk, float** ri, float** rj, float** r, float** asl, int8_t** act,
                             int32_t** id, int32_t** irank, int32_t** prank) {
  HistStage* h = static_cast<HistStage*>(stage);
  *nsel = h->nsel;
  *time = h->time;
  *start = h->start;
  *n = reinterpret_cast<int64_t*>(h->mem);
  float* hf = reinterpret_cast<float*>(h->mem + 8 * h->cap);
  *rk = hf; *ri = hf + h->cap; *rj = hf + 2 * h->cap; *r = hf + 3 * h->cap; *asl = hf + 4 * h->cap;
  int32_t* hi = reinterpret_cast<int32_t*>(hf + 5 * h->cap);
  *id = hi; *irank = hi + h->cap; *prank = hi + 2 * h->cap;
  *act = reinterpret_cast<int8_t*>(hi + 3 * h->cap);
}

// Return a stage of sdm_gpu_history_stage after its write
void sdm_gpu_history_release(void* stage) {
  std::lock_guard<std::mutex> lock(hist_pool_mutex);
  hist_pool.push_back(static_cast<HistStage*>(stage));
}

}  // extern "C"
