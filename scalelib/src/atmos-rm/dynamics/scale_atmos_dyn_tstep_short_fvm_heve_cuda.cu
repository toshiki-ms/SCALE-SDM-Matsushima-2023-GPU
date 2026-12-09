// CUDA C++ version of one stage of the HEVE short time step
// (ATMOS_DYN_Tstep_short_fvm_heve_comp_comm with the UD5 fluxes of scale_atmos_dyn_fvm_flux_ud5.F90).
//
// One thread per grid point (k, i, j) of the inner domain and variable (blockIdx.y: DENS, MOMZ,
// MOMX, MOMY, RHOT): in the Fortran code every update reads only the values of the previous stage,
// so the five updates are independent. The fluxes are not stored: each thread evaluates the fluxes on the
// faces of its cell, so a face flux is computed by both cells that share it. The pressure deviation
// (DPRES) and the potential temperature (POTT = RHOT / DENS) are also evaluated where they are
// used. The formulas, the lower-order fluxes next to the bottom and top walls, and the order of the
// operations follow the Fortran code; the results agree with it to rounding (the compilers may
// contract multiply-adds differently).
//
// Arrays are device addresses of Fortran arrays (column major); the index arguments are the Fortran
// (1-based) indices. The kernel is launched on the given stream (the OpenACC queue) and the call
// returns without waiting.
//
// The Coriolis force and the divergence damping (lcd: either is in use, ldiv: the divergence damping is in
// use) are added after the other terms, as in the Fortran code.
//
// Supported: walls at the bottom and the top (BND_D, BND_U), no TwoD; the caller checks this.

#include <cuda_runtime.h>

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

namespace {

#define HEVE_CUDA_CHECK(call)                                                          \
  do {                                                                                 \
    cudaError_t err_ = (call);                                                         \
    if (err_ != cudaSuccess) {                                                         \
      std::fprintf(stderr, "HEVE_CUDA: %s (%s:%d)\n", cudaGetErrorString(err_),        \
                   __FILE__, __LINE__);                                                \
      std::abort();                                                                    \
    }                                                                                  \
  } while (0)

constexpr double F2 = 0.5;
constexpr double F51 = 1.0 / 60.0;
constexpr double F52 = -8.0 / 60.0;
constexpr double F53 = 37.0 / 60.0;
constexpr double F54 = -5.0 / 60.0;
constexpr double F55 = 10.0 / 60.0;

struct Grid {
  int KA, KS, KE, IA, IS, IE, JA, JS, JE, IEH, JEH;
  ptrdiff_t si, sj, n3;  // strides of i and j, size of one 3-D array
};

// Up to five boxes of columns (i0..i1, j0..j1, all k) that one launch of k_heve_stage updates; the
// points of a box in the order k, i, j as over the whole interior.
constexpr int kMaxBoxes = 5;
struct Boxes {
  int nb;
  int i0[kMaxBoxes], i1[kMaxBoxes], j0[kMaxBoxes], j1[kMaxBoxes];
  long start[kMaxBoxes + 1];  // first thread of every box
};

struct Fields {
  double *DENS_RK, *MOMZ_RK, *MOMX_RK, *MOMY_RK, *RHOT_RK, *tflx;
  const double *DENS0, *MOMZ0, *MOMX0, *MOMY0, *RHOT0;
  const double *DENS, *MOMZ, *MOMX, *MOMY, *RHOT;
  const double *DENS_t, *MOMZ_t, *MOMX_t, *MOMY_t, *RHOT_t;
  const double *DPRES0, *RT2P, *wdamp_coef;
  const double *CDZ, *RCDZ, *RCDX, *RCDY, *RFDZ, *RFDX, *RFDY;
  const double *REF_dens, *REF_rhot;
  const double *POTT;  // RHOT / DENS of the stage (k_pott)
  const double *F2H;   // (2, KA): F2H(k,1), F2H(k,2) from CDZ (k_pott)
  const double *CORIOLI, *DDIV;  // (IA, JA) Coriolis parameter, (KA, IA, JA) divergence (lcd, ldiv)
  const double *FDZ, *FDX, *FDY;
};

struct Damping {
  int lcd, ldiv;  // Coriolis force or divergence damping, divergence damping in use
  double divdmp_coef;
};

__device__ __forceinline__ ptrdiff_t at(const Grid& g, int k, int i, int j) {
  return ptrdiff_t(k - 1) + ptrdiff_t(i - 1) * g.si + ptrdiff_t(j - 1) * g.sj;
}

// value of the advected quantity: a[x], or a[x] / b[x] for the potential temperature
template <bool kRatio>
__device__ __forceinline__ double val(const double* a, const double* b, ptrdiff_t x) {
  if constexpr (kRatio) {
    return a[x] / b[x];
  } else {
    return a[x];
  }
}

// UD5 flux on the face between x and x+s
template <bool kRatio>
__device__ __forceinline__ double ud5(double fac, double vel, const double* a, const double* b,
                                      ptrdiff_t x, ptrdiff_t s) {
  const double vm2 = val<kRatio>(a, b, x - 2 * s);
  const double vm1 = val<kRatio>(a, b, x - s);
  const double v0 = val<kRatio>(a, b, x);
  const double vp1 = val<kRatio>(a, b, x + s);
  const double vp2 = val<kRatio>(a, b, x + 2 * s);
  const double vp3 = val<kRatio>(a, b, x + 3 * s);
  return fac * ((F51 * (vp3 + vm2) + F52 * (vp2 + vm1) + F53 * (vp1 + v0))
                - (F51 * (vp3 - vm2) + F54 * (vp2 - vm1) + F55 * (vp1 - v0)) * copysign(1.0, vel));
}

// vertical flux on the face above level m (x is the index of level m): UD5 inside, the
// lower-order fluxes of the Fortran code at KS, KS+1, KE-2 and KE-1 (the caller returns zero
// where the flux is zero)
template <bool kRatio>
__device__ __forceinline__ double zflux(const Grid& g, int m, double fac, double vel,
                                        const double* a, const double* b, ptrdiff_t x) {
  auto v = [&](int d) { return val<kRatio>(a, b, x + d); };
  const double sp = 0.5 + copysign(0.5, vel);
  const double sm = 0.5 - copysign(0.5, vel);
  if (m == g.KS) {
    return fac * (F2 * (v(1) + v(0)) * sp + (2.0 * v(0) + 5.0 * v(1) - v(2)) / 6.0 * sm);
  }
  if (m == g.KS + 1) {
    return fac * ((2.0 * v(1) + 5.0 * v(0) - v(-1)) / 6.0 * sp
                  + (-3.0 * v(-1) + 27.0 * v(0) + 47.0 * v(1) - 13.0 * v(2) + 2.0 * v(3)) / 60.0 * sm);
  }
  if (m == g.KE - 2) {
    return fac * ((-3.0 * v(2) + 27.0 * v(1) + 47.0 * v(0) - 13.0 * v(-1) + 2.0 * v(-2)) / 60.0 * sp
                  + (2.0 * v(0) + 5.0 * v(1) - v(2)) / 6.0 * sm);
  }
  if (m == g.KE - 1) {
    return fac * ((2.0 * v(1) + 5.0 * v(0) - v(-1)) / 6.0 * sp + F2 * (v(1) + v(0)) * sm);
  }
  return ud5<kRatio>(fac, vel, a, b, x, 1);
}

__device__ __forceinline__ double f2h1(const Fields& f, int k) {  // F2H(k,1)
  return f.F2H[2 * (k - 1)];
}
__device__ __forceinline__ double f2h2(const Fields& f, int k) {  // F2H(k,2)
  return f.F2H[2 * (k - 1) + 1];
}

//----- fluxes of MOMZ (fluxZ/X/Y_XYW) -----
// z: face between w-levels m and m+1 (stored at m); zero at KS-1, KE-1 and KE
__device__ __forceinline__ double fz_xyw(const Grid& g, const Fields& f, double J33G, int m,
                                         ptrdiff_t x) {
  if (m <= g.KS - 1 || m >= g.KE - 1) return 0.0;
  const double vel = (0.5 * (f.MOMZ[x] + f.MOMZ[x + 1])) / f.DENS[x + 1];
  return zflux<false>(g, m, J33G * vel, vel, f.MOMZ, nullptr, x);
}
// x: face between i and i+1 at w-level k (k <= KE-1)
__device__ __forceinline__ double fx_xyw(const Grid& g, const Fields& f, int k, ptrdiff_t x) {
  const double a1 = f2h1(f, k), a2 = f2h2(f, k);
  const double vel = (a1 * f.MOMX[x + 1] + a2 * f.MOMX[x])
                     / (a1 * 0.5 * (f.DENS[x + 1] + f.DENS[x + 1 + g.si])
                        + a2 * 0.5 * (f.DENS[x] + f.DENS[x + g.si]));
  return ud5<false>(vel, vel, f.MOMZ, nullptr, x, g.si);
}
__device__ __forceinline__ double fy_xyw(const Grid& g, const Fields& f, int k, ptrdiff_t x) {
  const double a1 = f2h1(f, k), a2 = f2h2(f, k);
  const double vel = (a1 * f.MOMY[x + 1] + a2 * f.MOMY[x])
                     / (a1 * 0.5 * (f.DENS[x + 1] + f.DENS[x + 1 + g.sj])
                        + a2 * 0.5 * (f.DENS[x] + f.DENS[x + g.sj]));
  return ud5<false>(vel, vel, f.MOMZ, nullptr, x, g.sj);
}

//----- fluxes of MOMX (fluxZ/X/Y_UYZ) -----
__device__ __forceinline__ double fz_uyz(const Grid& g, const Fields& f, double J33G, int m,
                                         ptrdiff_t x) {
  if (m <= g.KS - 1 || m >= g.KE) return 0.0;
  const double vel = (0.5 * (f.MOMZ[x] + f.MOMZ[x + g.si]))
                     / (f2h1(f, m) * 0.5 * (f.DENS[x + 1] + f.DENS[x + 1 + g.si])
                        + f2h2(f, m) * 0.5 * (f.DENS[x] + f.DENS[x + g.si]));
  return zflux<false>(g, m, J33G * vel, vel, f.MOMX, nullptr, x);
}
// x: face between u-points n and n+1 (at the cell center n+1; stored at n)
__device__ __forceinline__ double fx_uyz(const Grid& g, const Fields& f, ptrdiff_t x) {
  const double vel = (0.5 * (f.MOMX[x + g.si] + f.MOMX[x])) / (f.DENS[x + g.si]);
  return ud5<false>(vel, vel, f.MOMX, nullptr, x, g.si);
}
__device__ __forceinline__ double fy_uyz(const Grid& g, const Fields& f, ptrdiff_t x) {
  const double vel = (0.5 * (f.MOMY[x] + f.MOMY[x + g.si]))
                     / (0.25 * (f.DENS[x] + f.DENS[x + g.si] + f.DENS[x + g.sj] + f.DENS[x + g.si + g.sj]));
  return ud5<false>(vel, vel, f.MOMX, nullptr, x, g.sj);
}

//----- fluxes of MOMY (fluxZ/X/Y_XVZ) -----
__device__ __forceinline__ double fz_xvz(const Grid& g, const Fields& f, double J33G, int m,
                                         ptrdiff_t x) {
  if (m <= g.KS - 1 || m >= g.KE) return 0.0;
  const double vel = (0.5 * (f.MOMZ[x] + f.MOMZ[x + g.sj]))
                     / (f2h1(f, m) * 0.5 * (f.DENS[x + 1] + f.DENS[x + 1 + g.sj])
                        + f2h2(f, m) * 0.5 * (f.DENS[x] + f.DENS[x + g.sj]));
  return zflux<false>(g, m, J33G * vel, vel, f.MOMY, nullptr, x);
}
__device__ __forceinline__ double fx_xvz(const Grid& g, const Fields& f, ptrdiff_t x) {
  const double vel = (0.5 * (f.MOMX[x] + f.MOMX[x + g.sj]))
                     / (0.25 * (f.DENS[x] + f.DENS[x + g.si] + f.DENS[x + g.sj] + f.DENS[x + g.si + g.sj]));
  return ud5<false>(vel, vel, f.MOMY, nullptr, x, g.si);
}
// y: face between v-points n and n+1 (stored at n)
__device__ __forceinline__ double fy_xvz(const Grid& g, const Fields& f, ptrdiff_t x) {
  const double vel = (0.5 * (f.MOMY[x + g.sj] + f.MOMY[x])) / (f.DENS[x + g.sj]);
  return ud5<false>(vel, vel, f.MOMY, nullptr, x, g.sj);
}

//----- fluxes of RHOT (fluxZ/X/Y_XYZ, the advected value is POTT = RHOT / DENS, computed once per
// point by k_pott: the same quotients as dividing at every stencil point) -----
__device__ __forceinline__ double fz_xyz(const Grid& g, const Fields& f, int m, ptrdiff_t x) {
  if (m <= g.KS - 1 || m >= g.KE) return 0.0;
  const double vel = f.MOMZ[x];
  return zflux<false>(g, m, vel, vel, f.POTT, nullptr, x);
}
__device__ __forceinline__ double fx_xyz(const Grid& g, const Fields& f, ptrdiff_t x) {
  const double vel = f.MOMX[x];
  return ud5<false>(vel, vel, f.POTT, nullptr, x, g.si);
}
__device__ __forceinline__ double fy_xyz(const Grid& g, const Fields& f, ptrdiff_t x) {
  const double vel = f.MOMY[x];
  return ud5<false>(vel, vel, f.POTT, nullptr, x, g.sj);
}

// POTT = RHOT / DENS at every point of the arrays (the stencils reach into the halos; points that
// are never used may divide by zero, which is harmless)
// and the vertical interpolation factors F2H(k,1:2) = CDZ(k|k+1) / ( CDZ(k) + CDZ(k+1) ), k < KA
__global__ void k_pott(long long n3, int KA, const double* __restrict__ RHOT,
                       const double* __restrict__ DENS, const double* __restrict__ CDZ,
                       double* __restrict__ POTT, double* __restrict__ F2H) {
  const long long x = blockIdx.x * (long long)blockDim.x + threadIdx.x;
  if (x < n3) POTT[x] = RHOT[x] / DENS[x];
  if (x < KA - 1) {
    F2H[2 * x] = CDZ[x] / (CDZ[x] + CDZ[x + 1]);
    F2H[2 * x + 1] = CDZ[x + 1] / (CDZ[x] + CDZ[x + 1]);
  }
}

double* g_pott = nullptr;
double* g_f2h = nullptr;
long long g_pott_n = 0;

__device__ __forceinline__ double dpres(const Fields& f, ptrdiff_t x) {
  return f.DPRES0[x] + f.RT2P[x] * (f.RHOT[x] - f.REF_rhot[x]);
}

__global__ void __launch_bounds__(128, 8)
k_heve_stage(const Grid g, const Fields f, const Boxes bx, const Damping cd, double dtrk, double J33G,
             double GRAV) {
  const int nk = g.KE - g.KS + 1;
  long n = long(blockIdx.x) * blockDim.x + threadIdx.x;
  if (n >= bx.start[bx.nb]) return;
  int b = 0;
  while (n >= bx.start[b + 1]) ++b;
  n -= bx.start[b];
  const int ni = bx.i1[b] - bx.i0[b] + 1;
  const int k = g.KS + int(n % nk);
  const int i = bx.i0[b] + int((n / nk) % ni);
  const int j = bx.j0[b] + int(n / (long(nk) * ni));
  const ptrdiff_t x = at(g, k, i, j);
  const ptrdiff_t si = g.si, sj = g.sj;
  const int var = blockIdx.y;
  double advcv, advch, pgft;

  //----- density
  if (var == 0) {
  advcv = -(f.MOMZ[x] - f.MOMZ[x - 1]) * f.RCDZ[k - 1];
  advch = -(f.MOMX[x] - f.MOMX[x - si]) * f.RCDX[i - 1] - (f.MOMY[x] - f.MOMY[x - sj]) * f.RCDY[j - 1];
  f.DENS_RK[x] = f.DENS0[x] + dtrk * ((advcv + advch) + f.DENS_t[x]);
  return;
  }

  //----- momentum z (walls at KS-1 and KE)
  if (var == 1) {
  if (k <= g.KE - 1) {
    pgft = (dpres(f, x + 1) - dpres(f, x)) * f.RFDZ[k - 1];
    const double buoyt = GRAV * 0.5 * ((f.DENS[x + 1] - f.REF_dens[x + 1]) + (f.DENS[x] - f.REF_dens[x]));
    advcv = -(fz_xyw(g, f, J33G, k, x) - fz_xyw(g, f, J33G, k - 1, x - 1)) * f.RFDZ[k - 1];
    advch = -(fx_xyw(g, f, k, x) - fx_xyw(g, f, k, x - si)) * f.RCDX[i - 1]
            - (fy_xyw(g, f, k, x) - fy_xyw(g, f, k, x - sj)) * f.RCDY[j - 1];
    const double wdamp = -f.wdamp_coef[k - 1] * f.MOMZ0[x];
    double momz = f.MOMZ0[x] + dtrk * ((advcv + advch - pgft - buoyt) + wdamp + f.MOMZ_t[x]);
    if (cd.ldiv) {
      const double div = cd.divdmp_coef / dtrk * f.FDZ[k - 1] * (f.DDIV[x + 1] - f.DDIV[x]);
      momz = momz + dtrk * div;
    }
    f.MOMZ_RK[x] = momz;
  } else {
    f.MOMZ_RK[x] = 0.0;
  }
  if (k == g.KS) f.MOMZ_RK[x - 1] = 0.0;
  return;
  }

  //----- momentum x
  if (var == 2) {
  if (i <= g.IEH) {
    pgft = (dpres(f, x + si) - dpres(f, x)) * f.RFDX[i - 1];
    advcv = -(fz_uyz(g, f, J33G, k, x) - fz_uyz(g, f, J33G, k - 1, x - 1)) * f.RCDZ[k - 1];
    advch = -(fx_uyz(g, f, x) - fx_uyz(g, f, x - si)) * f.RFDX[i - 1]
            - (fy_uyz(g, f, x) - fy_uyz(g, f, x - sj)) * f.RCDY[j - 1];
    double momx = f.MOMX0[x] + dtrk * (advcv + advch - pgft + f.MOMX_t[x]);
    if (cd.lcd) {
      const ptrdiff_t c = ptrdiff_t(i - 1) + ptrdiff_t(j - 1) * g.IA;  // CORIOLI(i,j)
      const double cor = 0.125 * (f.CORIOLI[c + 1] + f.CORIOLI[c])
                         * (f.MOMY[x + si] + f.MOMY[x] + f.MOMY[x + si - sj] + f.MOMY[x - sj]);
      const double div = cd.divdmp_coef / dtrk * f.FDX[i - 1] * (f.DDIV[x + si] - f.DDIV[x]);
      momx = momx + dtrk * (cor + div);
    }
    f.MOMX_RK[x] = momx;
  }
  return;
  }

  //----- momentum y
  if (var == 3) {
  if (j <= g.JEH) {
    pgft = (dpres(f, x + sj) - dpres(f, x)) * f.RFDY[j - 1];
    advcv = -(fz_xvz(g, f, J33G, k, x) - fz_xvz(g, f, J33G, k - 1, x - 1)) * f.RCDZ[k - 1];
    advch = -(fx_xvz(g, f, x) - fx_xvz(g, f, x - si)) * f.RCDX[i - 1]
            - (fy_xvz(g, f, x) - fy_xvz(g, f, x - sj)) * f.RFDY[j - 1];
    double momy = f.MOMY0[x] + dtrk * (advcv + advch - pgft + f.MOMY_t[x]);
    if (cd.lcd) {
      const ptrdiff_t c = ptrdiff_t(i - 1) + ptrdiff_t(j - 1) * g.IA;  // CORIOLI(i,j)
      const double cor = -0.125 * (f.CORIOLI[c + g.IA] + f.CORIOLI[c])
                         * (f.MOMX[x + sj] + f.MOMX[x] + f.MOMX[x - si + sj] + f.MOMX[x - si]);
      const double div = cd.divdmp_coef / dtrk * f.FDY[j - 1] * (f.DDIV[x + sj] - f.DDIV[x]);
      momy = momy + dtrk * (cor + div);
    }
    f.MOMY_RK[x] = momy;
  }
  return;
  }

  //----- rho * theta (var == 4); the fluxes are also returned (tflx_hi)
  const double qz = fz_xyz(g, f, k, x), qz1 = fz_xyz(g, f, k - 1, x - 1);
  const double qx = fx_xyz(g, f, x), qx1 = fx_xyz(g, f, x - si);
  const double qy = fy_xyz(g, f, x), qy1 = fy_xyz(g, f, x - sj);
  advcv = -(qz - qz1) * f.RCDZ[k - 1];
  advch = -(qx - qx1) * f.RCDX[i - 1] - (qy - qy1) * f.RCDY[j - 1];
  f.RHOT_RK[x] = f.RHOT0[x] + dtrk * ((advcv + advch) + f.RHOT_t[x]);
  f.tflx[x] = qz;
  f.tflx[g.n3 + x] = qx;
  f.tflx[2 * g.n3 + x] = qy;
  if (k == g.KS) f.tflx[x - 1] = qz1;
  if (i == g.IS) f.tflx[g.n3 + x - si] = qx1;
  if (j == g.JS) f.tflx[2 * g.n3 + x - sj] = qy1;
}

}  // namespace

// part 0: all interior points; 1: the strips of width IS-1 (JS-1) along the lateral faces, which a
// halo exchange sends; 2: the points inside them (part 1 needs at least IS-1 points on either
// side of them). Parts 0 and 1 also compute the potential temperature that every part uses.
extern "C" void atmos_dyn_heve_stage_cuda(
    int KA, int KS, int KE, int IA, int IS, int IE, int JA, int JS, int JE, int IEH, int JEH,
    double dtrk, double J33G, double GRAV, intptr_t stream, int part,
    double* DENS_RK, double* MOMZ_RK, double* MOMX_RK, double* MOMY_RK, double* RHOT_RK, double* tflx,
    const double* DENS0, const double* MOMZ0, const double* MOMX0, const double* MOMY0,
    const double* RHOT0, const double* DENS, const double* MOMZ, const double* MOMX,
    const double* MOMY, const double* RHOT, const double* DENS_t, const double* MOMZ_t,
    const double* MOMX_t, const double* MOMY_t, const double* RHOT_t, const double* DPRES0,
    const double* RT2P, const double* wdamp_coef, const double* CDZ, const double* RCDZ,
    const double* RCDX, const double* RCDY, const double* RFDZ, const double* RFDX,
    const double* RFDY, const double* REF_dens, const double* REF_rhot,
    int lcd, int ldiv, double divdmp_coef, const double* CORIOLI, const double* DDIV, const double* FDZ,
    const double* FDX, const double* FDY) {
  Grid g{KA, KS, KE, IA, IS, IE, JA, JS, JE, IEH, JEH,
         ptrdiff_t(KA), ptrdiff_t(KA) * IA, ptrdiff_t(KA) * IA * JA};
  Fields f{DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx,
           DENS0, MOMZ0, MOMX0, MOMY0, RHOT0,
           DENS, MOMZ, MOMX, MOMY, RHOT,
           DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,
           DPRES0, RT2P, wdamp_coef,
           CDZ, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,
           REF_dens, REF_rhot, nullptr, nullptr,
           CORIOLI, DDIV, FDZ, FDX, FDY};
  const Damping cd{lcd, ldiv, divdmp_coef};
  const long long n3 = (long long)KA * IA * JA;
  if (g_pott_n != n3) {
    if (g_pott) HEVE_CUDA_CHECK(cudaFree(g_pott));
    if (g_f2h) HEVE_CUDA_CHECK(cudaFree(g_f2h));
    HEVE_CUDA_CHECK(cudaMalloc(&g_pott, sizeof(double) * n3));
    HEVE_CUDA_CHECK(cudaMalloc(&g_f2h, sizeof(double) * 2 * KA));
    g_pott_n = n3;
  }
  f.POTT = g_pott;
  f.F2H = g_f2h;
  if (part != 2)
    k_pott<<<unsigned((n3 + 255) / 256), 256, 0, reinterpret_cast<cudaStream_t>(stream)>>>(
        n3, KA, RHOT, DENS, CDZ, g_pott, g_f2h);
  const int hx = IS - 1, hy = JS - 1;  // halo widths
  Boxes bx{};
  auto add = [&](int i0, int i1, int j0, int j1) {
    if (i1 < i0 || j1 < j0) return;
    bx.i0[bx.nb] = i0; bx.i1[bx.nb] = i1; bx.j0[bx.nb] = j0; bx.j1[bx.nb] = j1;
    bx.start[bx.nb + 1] = bx.start[bx.nb] + long(KE - KS + 1) * (i1 - i0 + 1) * (j1 - j0 + 1);
    ++bx.nb;
  };
  if (part == 0) {
    add(IS, IE, JS, JE);
  } else if (part == 1) {
    add(IS, IS + hx - 1, JS, JE);                      // west
    add(IE - hx + 1, IE, JS, JE);                      // east
    add(IS + hx, IE - hx, JS, JS + hy - 1);            // south
    add(IS + hx, IE - hx, JE - hy + 1, JE);            // north
  } else {
    add(IS + hx, IE - hx, JS + hy, JE - hy);
  }
  const long n = bx.start[bx.nb];
  const int th = 128;
  if (n > 0)
    k_heve_stage<<<dim3(unsigned((n + th - 1) / th), 5), th, 0, reinterpret_cast<cudaStream_t>(stream)>>>(
        g, f, bx, cd, dtrk, J33G, GRAV);
  HEVE_CUDA_CHECK(cudaGetLastError());
}
