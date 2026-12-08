// CUDA C++ version of the Smagorinsky turbulence scheme (ATMOS_PHY_TB_smg with
// ATMOS_PHY_TB_calc_strain_tensor and ATMOS_PHY_TB_calc_flux_phi of scale_atmos_phy_tb_common.F90)
// and of the tendencies from the SGS fluxes (ATMOS_PHY_TB_calc_tend_MOMZ, _MOMX, _MOMY, _phi).
//
// Four kernels replace the about 80 OpenACC compute constructs of one call:
//   1. k_velocity: the six velocities at the cell centres and faces (from MOMZ, MOMX, MOMY, DENS);
//   2. k_strain_nu: the strain rate tensor, |S|^2, and from it Ri, nu, Pr, Kh and TKE at each point
//      (the off-diagonal components at the cell centre are needed only for |S|^2 and are not stored);
//   3. k_flux: the SGS fluxes of momentum, RHOT and the tracers, and the zero tendencies of the
//      scheme itself (no backscatter);
//   4. k_tend: the flux divergences added to the TB tendencies (driver).
// Each kernel writes the points that the Fortran loops write (the same ranges, the same special
// formulas next to the bottom and top walls) and follows the order of the operations of the
// Fortran code; the results agree with it to rounding (the compilers may contract multiply-adds
// differently). The terrain metrics do not enter: the Fortran routines do not use them either.
//
// Arrays are device addresses of Fortran arrays (column major) and the index arguments are Fortran
// (1-based) indices. Work arrays (velocities, the stored strain components, Kh) are kept on the
// device between calls. The kernels are launched on the given stream (the OpenACC queue) and the
// calls return without waiting.
//
// Supported: the default Smagorinsky options (no backscatter, explicit vertical diffusion, not
// horizontal-only), double precision; the caller checks this.

#include <cuda_runtime.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

#define TB_CUDA_CHECK(call)                                                              \
  do {                                                                                   \
    cudaError_t err_ = (call);                                                           \
    if (err_ != cudaSuccess) {                                                           \
      std::fprintf(stderr, "TB_SMG_CUDA: %s (%s:%d)\n", cudaGetErrorString(err_),        \
                   __FILE__, __LINE__);                                                  \
      std::abort();                                                                      \
    }                                                                                    \
  } while (0)

constexpr double OneOverThree = 1.0 / 3.0;
constexpr double TwoOverThree = 2.0 / 3.0;

// constants of the scheme (Fortran order of the array par of the wrapper)
struct Param {
  double FmC, FhB, PrN, RiC, RRiC, PrNovRiC, NU_MAX, EPS, C1o, tke_fact;
};

struct Grid {
  int KA, KS, KE, IA, IS, IE, JA, JS, JE;
  bool bnd_d, bnd_u;
  long long n3;  // KA*IA*JA
  __device__ __forceinline__ long long at(int k, int i, int j) const {
    return (k - 1) + (long long)KA * ((i - 1) + (long long)IA * (j - 1));
  }
};

// 1-D grid spacings (Fortran arrays; index with [k-1] etc.)
struct Metric {
  const double *RCDZ, *RFDZ, *FDZ, *RCDX, *RFDX, *FDX, *RCDY, *RFDY, *FDY;
};

struct Work {
  double *VELZ_C, *VELZ_XY, *VELX_C, *VELX_YZ, *VELY_C, *VELY_ZX;
  double *S11_C, *S22_C, *S33_C, *S31_Y, *S23_X, *S12_Z, *Kh;
};

struct SmgArgs {
  Grid g;
  Metric m;
  Param p;
  Work w;
  const double *MOMZ, *MOMX, *MOMY, *POTT, *DENS, *QTRC, *N2, *lambda;
  double *qflx_momz, *qflx_momx, *qflx_momy, *qflx_rhot, *qflx_rhoq;
  double *MOMZ_t, *MOMX_t, *MOMY_t, *RHOT_t, *RHOQ_t;
  double *nu, *Ri, *Pr, *TKE;
  int nq;
  const int* iq;  // advected tracers (Fortran indices, device array)
  // box of the launch (Fortran indices) and its extents
  int k0, i0, j0, nk, ni, nj;
};

struct TendArgs {
  Grid g;
  Metric m;
  const double *qflx_momz, *qflx_momx, *qflx_momy, *qflx_rhot, *qflx_rhoq;
  double *MOMZ_t, *MOMX_t, *MOMY_t, *RHOT_t, *RHOQ_t;
  int nq;
  const int* iq;
  int k0, i0, j0, nk, ni, nj;
};

template <class A>
__device__ __forceinline__ bool point(const A& a, int& k, int& i, int& j) {
  const long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x;
  if (t >= (long long)a.nk * a.ni * a.nj) return false;
  k = a.k0 + int(t % a.nk);
  const long long r = t / a.nk;
  i = a.i0 + int(r % a.ni);
  j = a.j0 + int(r / a.ni);
  return true;
}

__device__ __forceinline__ bool in(int x, int lo, int hi) { return x >= lo && x <= hi; }

// ---------------------------------------------------------------------------------------------
// 1. momentum -> velocity (calc_strain_tensor, first loops)
__global__ void k_velocity(const SmgArgs a) {
  int k, i, j;
  if (!point(a, k, i, j)) return;
  const Grid& g = a.g;
  const Work& w = a.w;
  const int KS = g.KS, KE = g.KE, IS = g.IS, IE = g.IE, JS = g.JS, JE = g.JE;
  const long long c = g.at(k, i, j);
  const double* D = a.DENS;

  if (in(j, JS - 1, JE + 1) && in(i, IS - 1, IE + 1) && in(k, KS - 2, KE + 1)) {
    w.VELZ_XY[c] = (g.bnd_u && k == KE) ? 0.0
                                        : 2.0 * a.MOMZ[c] / (D[g.at(k + 1, i, j)] + D[c]);
  }
  if (in(j, JS - 2, JE + 2) && in(i, IS - 2, IE + 2) && in(k, KS - 1, KE + 2)) {
    w.VELZ_C[c] = (g.bnd_d && k == KS) ? 0.5 * a.MOMZ[c] / D[c]  // MOMZ(KS-1) = 0
                                       : 0.5 * (a.MOMZ[c] + a.MOMZ[g.at(k - 1, i, j)]) / D[c];
  }
  if (in(j, JS - 1, JE + 1) && in(i, IS - 2, IE + 1) && in(k, KS - 2, KE + 2)) {
    w.VELX_YZ[c] = (g.bnd_u && k == KE + 1) ? 0.0
                                            : 2.0 * a.MOMX[c] / (D[g.at(k, i + 1, j)] + D[c]);
  }
  if (in(j, JS - 2, JE + 2) && in(i, IS - 1, IE + 2) && in(k, KS - 2, KE + 2)) {
    w.VELX_C[c] = 0.5 * (a.MOMX[c] + a.MOMX[g.at(k, i - 1, j)]) / D[c];
  }
  if (in(j, JS - 2, JE + 1) && in(i, IS - 1, IE + 1) && in(k, KS - 2, KE + 2)) {
    w.VELY_ZX[c] = (g.bnd_u && k == KE + 1) ? 0.0
                                            : 2.0 * a.MOMY[c] / (D[g.at(k, i, j + 1)] + D[c]);
  }
  if (in(j, JS - 1, JE + 2) && in(i, IS - 2, IE + 2) && in(k, KS - 2, KE + 2)) {
    w.VELY_C[c] = 0.5 * (a.MOMY[c] + a.MOMY[g.at(k, i, j - 1)]) / D[c];
  }
}

// ---------------------------------------------------------------------------------------------
// 2. strain rate tensor (rest of calc_strain_tensor) and the eddy viscosity (ATMOS_PHY_TB_smg)
__global__ void k_strain_nu(const SmgArgs a) {
  int k, i, j;
  if (!point(a, k, i, j)) return;
  const Grid& g = a.g;
  const Metric& m = a.m;
  const Work& w = a.w;
  const Param& p = a.p;
  const int KS = g.KS, KE = g.KE, IS = g.IS, IE = g.IE, JS = g.JS, JE = g.JE;
  const long long c = g.at(k, i, j);
  const double *VZC = w.VELZ_C, *VZ = w.VELZ_XY, *VXC = w.VELX_C, *VX = w.VELX_YZ;
  const double *VYC = w.VELY_C, *VY = w.VELY_ZX;
  const bool kd = g.bnd_d && k == KS, ku = g.bnd_u && k == KE;

  // edges (y edge u,y,w; x edge x,v,w; z edge u,v,z)
  const int ke_lo = g.bnd_d ? KS : KS - 1, ke_hi = g.bnd_u ? KE - 1 : KE;
  if (in(k, ke_lo, ke_hi)) {
    if (in(j, JS, JE) && in(i, IS - 1, IE)) {
      double s = 0.5 * ((VZ[g.at(k, i + 1, j)] - VZ[c]) * m.RFDX[i - 1]);
      w.S31_Y[c] = (s + 0.5 * (VX[g.at(k + 1, i, j)] - VX[c]) * m.RFDZ[k - 1]);
    }
    if (in(j, JS - 1, JE) && in(i, IS, IE)) {
      double s = 0.5 * ((VZ[g.at(k, i, j + 1)] - VZ[c]) * m.RFDY[j - 1]);
      w.S23_X[c] = (s + 0.5 * (VY[g.at(k + 1, i, j)] - VY[c]) * m.RFDZ[k - 1]);
    }
  }
  if (in(k, KS, KE) && in(j, JS - 1, JE) && in(i, IS - 1, IE)) {
    double s = 0.5 * ((VX[g.at(k, i, j + 1)] - VX[c]) * m.RFDY[j - 1]);
    w.S12_Z[c] = (s + 0.5 * (VY[g.at(k, i + 1, j)] - VY[c]) * m.RFDX[i - 1]);
  }

  // cell centre
  const int kc_lo = g.bnd_d ? KS : KS - 1, kc_hi = g.bnd_u ? KE : KE + 1;
  if (!in(k, kc_lo, kc_hi) || !in(j, JS - 1, JE + 1) || !in(i, IS - 1, IE + 1)) return;

  const double S33 = kd ? VZ[c] * m.RCDZ[KS - 1]  // VELZ_XY(KS-1) == 0
                        : (VZ[c] - VZ[g.at(k - 1, i, j)]) * m.RCDZ[k - 1];
  const double S11 = ((VX[c] - VX[g.at(k, i - 1, j)]) * m.RCDX[i - 1]);
  const double S22 = ((VY[c] - VY[g.at(k, i, j - 1)]) * m.RCDY[j - 1]);

  double S31 = 0.5 * ((VZC[g.at(k, i + 1, j)] - VZC[g.at(k, i - 1, j)]) /
                      (m.FDX[i - 1] + m.FDX[i - 2]));
  double S23 = 0.5 * ((VZC[g.at(k, i, j + 1)] - VZC[g.at(k, i, j - 1)]) /
                      (m.FDY[j - 1] + m.FDY[j - 2]));
  if (kd) {
    S31 = (S31 + 0.5 * (VXC[g.at(KS + 1, i, j)] - VXC[c]) * m.RFDZ[KS - 1]);
    S23 = (S23 + 0.5 * (VYC[g.at(KS + 1, i, j)] - VYC[c]) * m.RFDZ[KS - 1]);
  } else if (ku) {
    S31 = (S31 + 0.5 * (VXC[c] - VXC[g.at(KE - 1, i, j)]) * m.RFDZ[KE - 2]);
    S23 = (S23 + 0.5 * (VYC[c] - VYC[g.at(KE - 1, i, j)]) * m.RFDZ[KE - 2]);
  } else {
    S31 = (S31 + 0.5 * (VXC[g.at(k + 1, i, j)] - VXC[g.at(k - 1, i, j)]) /
                     (m.FDZ[k - 1] + m.FDZ[k - 2]));
    S23 = (S23 + 0.5 * (VYC[g.at(k + 1, i, j)] - VYC[g.at(k - 1, i, j)]) /
                     (m.FDZ[k - 1] + m.FDZ[k - 2]));
  }
  double S12 = 0.5 * ((VXC[g.at(k, i, j + 1)] - VXC[g.at(k, i, j - 1)]) /
                      (m.FDY[j - 1] + m.FDY[j - 2]));
  S12 = (S12 + 0.5 * (VYC[g.at(k, i + 1, j)] - VYC[g.at(k, i - 1, j)]) /
                   (m.FDX[i - 1] + m.FDX[i - 2]));

  w.S11_C[c] = S11;
  w.S22_C[c] = S22;
  w.S33_C[c] = S33;

  // |S|^2 = 2*Sij*Sij
  const double S2 = 2.0 * (S11 * S11 + S22 * S22 + S33 * S33) +
                    4.0 * (S31 * S31 + S12 * S12 + S23 * S23);

  // Ri = N^2 / |S|^2; nu; Pr = nu / Kh
  const double lam = a.lambda[c];
  const double Ri = a.N2[c] / fmax(S2, p.EPS);
  double fm, nu, Pr, Kh = 0.0, lr;
  if (Ri < 0.0) {  // unstable
    fm = sqrt(1.0 - p.FmC * Ri);
    nu = lam * lam * sqrt(S2) * fm;
    Pr = fm / sqrt(1.0 - p.FhB * Ri) * p.PrN;
  } else if (Ri < p.RiC) {  // weakly stable
    const double x = 1.0 - Ri * p.RRiC;
    const double x2 = x * x;
    fm = x2 * x2;
    nu = lam * lam * sqrt(S2) * fm;
    Pr = p.PrN / (1.0 - p.PrNovRiC * Ri);
  } else {  // strongly stable
    fm = 0.0;
    nu = 0.0;
    Kh = 0.0;
    Pr = 1.0;
  }
  if (Ri < p.RiC) {
    Kh = fmax(fmin(nu / Pr, p.NU_MAX), p.EPS);
    nu = fmax(fmin(nu, p.NU_MAX), p.EPS);
    Pr = nu / Kh;
    const double Rf = Ri / Pr;
    lr = lam * sqrt(fm / sqrt(1.0 - Rf));
  } else {
    lr = 0.0;
  }
  const double lr2 = lr * lr;
  const double e = nu * nu * nu / (lr2 * lr2 + p.EPS);
  a.Ri[c] = Ri;
  a.nu[c] = nu;
  a.Pr[c] = Pr;
  w.Kh[c] = Kh;
  a.TKE[c] = pow(e * lr / p.C1o, TwoOverThree);
}

// ---------------------------------------------------------------------------------------------
// 3. SGS fluxes (ATMOS_PHY_TB_smg and ATMOS_PHY_TB_calc_flux_phi) and the zero tendencies

// -0.125 * (sum of DENS) * (sum of nu) * S over the four points p0..p3
__device__ __forceinline__ double edge_flux(const double* D, const double* nu, long long p0,
                                            long long p1, long long p2, long long p3, double S) {
  return -0.125 * (D[p0] + D[p1] + D[p2] + D[p3]) * (nu[p0] + nu[p1] + nu[p2] + nu[p3]) * S;
}

// DENS * ( - 2 nu ( S_ii - tr(S)/3 ) + 2/3 TKE tke_fact )
__device__ __forceinline__ double diag_flux(const SmgArgs& a, long long c, double Sii) {
  const double tr = a.w.S11_C[c] + a.w.S22_C[c] + a.w.S33_C[c];
  return a.DENS[c] * (-2.0 * a.nu[c] * (Sii - tr * OneOverThree) +
                      TwoOverThree * a.TKE[c] * a.p.tke_fact);
}

__device__ __forceinline__ void phi_flux(const SmgArgs& a, const double* PHI, double* q, int k,
                                         int i, int j) {
  const Grid& g = a.g;
  const Metric& m = a.m;
  const double *D = a.DENS, *Kh = a.w.Kh;
  const int KS = g.KS, KE = g.KE, IS = g.IS, IE = g.IE, JS = g.JS, JE = g.JE;
  const long long c = g.at(k, i, j);
  const double FACT = 1.0;
  // (x-y plane; x,y,w)
  if (in(j, JS, JE) && in(i, IS, IE) && in(k, KS - 1, KE)) {
    if ((g.bnd_d && k == KS - 1) || (g.bnd_u && k == KE)) {
      q[c] = 0.0;
    } else {
      const long long u = g.at(k + 1, i, j);
      q[c] = -0.25 * (D[c] + D[u]) * (Kh[c] + Kh[u]) * FACT * (PHI[u] - PHI[c]) * m.RFDZ[k - 1];
    }
  }
  if (!in(k, KS, KE)) return;
  // (y-z plane; u,y,z)
  if (in(j, JS, JE) && in(i, IS - 1, IE)) {
    const long long e = g.at(k, i + 1, j);
    q[c + g.n3] = -0.25 * (D[c] + D[e]) * (Kh[c] + Kh[e]) * FACT *
                  ((PHI[e] - PHI[c]) * m.RFDX[i - 1]);
  }
  // (z-x plane; x,v,z)
  if (in(j, JS - 1, JE) && in(i, IS, IE)) {
    const long long n = g.at(k, i, j + 1);
    q[c + 2 * g.n3] = -0.25 * (D[c] + D[n]) * (Kh[c] + Kh[n]) * FACT *
                      ((PHI[n] - PHI[c]) * m.RFDY[j - 1]);
  }
}

__global__ void k_flux(const SmgArgs a) {
  int k, i, j;
  if (!point(a, k, i, j)) return;
  const Grid& g = a.g;
  const Work& w = a.w;
  const int KS = g.KS, KE = g.KE, IS = g.IS, IE = g.IE, JS = g.JS, JE = g.JE;
  const long long c = g.at(k, i, j), n3 = g.n3;
  const double *D = a.DENS, *nu = a.nu;
  const bool kd = g.bnd_d && k == KS, ku = g.bnd_u && k == KE;
  const long long kp = g.at(k + 1, i, j), ip = g.at(k, i + 1, j), jp = g.at(k, i, j + 1);
  const long long kip = g.at(k + 1, i + 1, j), kjp = g.at(k + 1, i, j + 1);
  const long long ijp = g.at(k, i + 1, j + 1);

  // momentum (z)
  if (in(j, JS, JE) && in(i, IS, IE) && in(k, KS, g.bnd_u ? KE : KE + 1)) {
    a.qflx_momz[c] = (kd || ku) ? D[c] * TwoOverThree * a.TKE[c] * a.p.tke_fact
                                : diag_flux(a, c, w.S33_C[c]);
  }
  const int kz_hi = g.bnd_u ? KE - 1 : KE;
  if (in(k, KS, kz_hi)) {
    if (in(j, JS, JE) && in(i, IS - 1, IE))  // (y edge)
      a.qflx_momz[c + n3] = edge_flux(D, nu, c, kp, ip, kip, w.S31_Y[c]);
    if (in(j, JS - 1, JE) && in(i, IS, IE))  // (x edge)
      a.qflx_momz[c + 2 * n3] = edge_flux(D, nu, c, kp, jp, kjp, w.S23_X[c]);
  }

  // momentum (x) and (y): vertical fluxes on the y and x edges, zero at the walls
  if (in(j, JS, JE) && in(i, IS, IE) && in(k, KS - 1, KE)) {
    const bool wall = (g.bnd_d && k == KS - 1) || (g.bnd_u && k == KE);
    a.qflx_momx[c] = wall ? 0.0 : edge_flux(D, nu, c, kp, ip, kip, w.S31_Y[c]);
    a.qflx_momy[c] = wall ? 0.0 : edge_flux(D, nu, c, kp, jp, kjp, w.S23_X[c]);
  }
  if (in(k, KS, KE)) {
    if (in(j, JS, JE) && in(i, IS, IE + 1))  // (cell center)
      a.qflx_momx[c + n3] = diag_flux(a, c, w.S11_C[c]);
    if (in(j, JS - 1, JE) && in(i, IS, IE))  // (z edge)
      a.qflx_momx[c + 2 * n3] = edge_flux(D, nu, c, ip, jp, ijp, w.S12_Z[c]);
    if (in(j, JS, JE) && in(i, IS - 1, IE))  // (z edge)
      a.qflx_momy[c + n3] = edge_flux(D, nu, c, ip, jp, ijp, w.S12_Z[c]);
    if (in(j, JS, JE + 1) && in(i, IS, IE))  // (z-x plane)
      a.qflx_momy[c + 2 * n3] = diag_flux(a, c, w.S22_C[c]);
  }

  // potential temperature and tracers
  phi_flux(a, a.POTT, a.qflx_rhot, k, i, j);
  for (int q = 0; q < a.nq; ++q) {
    const long long o = (long long)(a.iq[q] - 1);
    phi_flux(a, a.QTRC + o * n3, a.qflx_rhoq + o * 3 * n3, k, i, j);
  }

  // tendencies of the scheme itself (no backscatter)
  if (in(j, JS, JE) && in(i, IS, IE) && in(k, KS, KE)) {
    a.MOMZ_t[c] = 0.0;
    a.MOMX_t[c] = 0.0;
    a.MOMY_t[c] = 0.0;
    a.RHOT_t[c] = 0.0;
    for (int q = 0; q < a.nq; ++q) a.RHOQ_t[c + (long long)(a.iq[q] - 1) * n3] = 0.0;
  }
}

// ---------------------------------------------------------------------------------------------
// 4. tendencies from the fluxes (ATMOS_PHY_TB_calc_tend_*), added to the TB tendencies

__device__ __forceinline__ double tend_phi(const TendArgs& a, const double* q, int k, int i,
                                           int j) {
  const Grid& g = a.g;
  const Metric& m = a.m;
  const long long c = g.at(k, i, j), n3 = g.n3;
  double fzp = q[c];  // vertical fluxes at k and k-1 (zero at the walls KS-1 and KE)
  if (g.bnd_u && k == g.KE) fzp = 0.0;
  double fzm = q[g.at(k - 1, i, j)];
  if (g.bnd_d && k - 1 == g.KS - 1) fzm = 0.0;
  return -(((q[c + n3] - q[g.at(k, i - 1, j) + n3]) * m.RCDX[i - 1] +
            (q[c + 2 * n3] - q[g.at(k, i, j - 1) + 2 * n3]) * m.RCDY[j - 1]) +
           (fzp - fzm) * m.RCDZ[k - 1]);
}

__global__ void k_tend(const TendArgs a) {
  int k, i, j;
  if (!point(a, k, i, j)) return;
  const Grid& g = a.g;
  const Metric& m = a.m;
  const int KS = g.KS, KE = g.KE;
  const long long c = g.at(k, i, j), n3 = g.n3;

  // MOMZ
  {
    const double* q = a.qflx_momz;
    double t;
    if (g.bnd_u && k == KE) {
      t = 0.0;
    } else {
      double fzp = q[g.at(k + 1, i, j)];  // vertical fluxes at k+1 and k (zero at the walls)
      if (g.bnd_u && k + 1 == KE) fzp = 0.0;
      double fzm = q[c];
      if (g.bnd_d && k == KS) fzm = 0.0;
      t = -(((q[c + n3] - q[g.at(k, i - 1, j) + n3]) * m.RCDX[i - 1] +
             (q[c + 2 * n3] - q[g.at(k, i, j - 1) + 2 * n3]) * m.RCDY[j - 1]) +
            (fzp - fzm) * m.RFDZ[k - 1]);
    }
    a.MOMZ_t[c] = a.MOMZ_t[c] + t;
  }
  // MOMX
  {
    const double* q = a.qflx_momx;
    double fzp = q[c];
    if (g.bnd_u && k == KE) fzp = 0.0;
    double fzm = q[g.at(k - 1, i, j)];
    if (g.bnd_d && k - 1 == KS - 1) fzm = 0.0;
    const double t = -(((q[g.at(k, i + 1, j) + n3] - q[c + n3]) * m.RFDX[i - 1] +
                        (q[c + 2 * n3] - q[g.at(k, i, j - 1) + 2 * n3]) * m.RCDY[j - 1]) +
                       (fzp - fzm) * m.RCDZ[k - 1]);
    a.MOMX_t[c] = a.MOMX_t[c] + t;
  }
  // MOMY
  {
    const double* q = a.qflx_momy;
    double fzp = q[c];
    if (g.bnd_u && k == KE) fzp = 0.0;
    double fzm = q[g.at(k - 1, i, j)];
    if (g.bnd_d && k - 1 == KS - 1) fzm = 0.0;
    const double t = -(((q[c + n3] - q[g.at(k, i - 1, j) + n3]) * m.RCDX[i - 1] +
                        (q[g.at(k, i, j + 1) + 2 * n3] - q[c + 2 * n3]) * m.RFDY[j - 1]) +
                       (fzp - fzm) * m.RCDZ[k - 1]);
    a.MOMY_t[c] = a.MOMY_t[c] + t;
  }
  // RHOT and tracers
  a.RHOT_t[c] = a.RHOT_t[c] + tend_phi(a, a.qflx_rhot, k, i, j);
  for (int q = 0; q < a.nq; ++q) {
    const long long o = (long long)(a.iq[q] - 1);
    a.RHOQ_t[c + o * n3] = a.RHOQ_t[c + o * n3] + tend_phi(a, a.qflx_rhoq + o * 3 * n3, k, i, j);
  }
}

// ---------------------------------------------------------------------------------------------

Work g_work{};
long long g_work_n = 0;

void ensure_work(long long n3, cudaStream_t s) {
  if (g_work_n == n3) return;
  double** p[] = {&g_work.VELZ_C, &g_work.VELZ_XY, &g_work.VELX_C, &g_work.VELX_YZ,
                  &g_work.VELY_C, &g_work.VELY_ZX, &g_work.S11_C,  &g_work.S22_C,
                  &g_work.S33_C,  &g_work.S31_Y,  &g_work.S23_X,  &g_work.S12_Z, &g_work.Kh};
  for (double** q : p) {
    if (*q) TB_CUDA_CHECK(cudaFree(*q));
    TB_CUDA_CHECK(cudaMalloc(q, sizeof(double) * n3));
    TB_CUDA_CHECK(cudaMemsetAsync(*q, 0, sizeof(double) * n3, s));
  }
  g_work_n = n3;
}

Grid make_grid(int KA, int KS, int KE, int IA, int IS, int IE, int JA, int JS, int JE,
               int bnd_d, int bnd_u) {
  Grid g{KA, KS, KE, IA, IS, IE, JA, JS, JE, bnd_d != 0, bnd_u != 0, 0};
  g.n3 = (long long)KA * IA * JA;
  return g;
}

template <class A>
void set_box(A& a, int k0, int k1, int i0, int i1, int j0, int j1) {
  a.k0 = k0; a.i0 = i0; a.j0 = j0;
  a.nk = k1 - k0 + 1; a.ni = i1 - i0 + 1; a.nj = j1 - j0 + 1;
}

template <class A>
void launch(void (*kernel)(const A), const A& a, cudaStream_t s) {
  const long long n = (long long)a.nk * a.ni * a.nj;
  const int th = 128;
  kernel<<<unsigned((n + th - 1) / th), th, 0, s>>>(a);
  TB_CUDA_CHECK(cudaGetLastError());
}

// The list of tracers (Fortran indices) on the device; it is uploaded at the first call and
// again only if the list changes.
struct TracerList {
  std::vector<int> host;
  int* dev = nullptr;
  const int* get(int nq, const int* iq, cudaStream_t s) {
    if (int(host.size()) != nq || !std::equal(iq, iq + nq, host.begin())) {
      TB_CUDA_CHECK(cudaStreamSynchronize(s));  // kernels of earlier calls may read the old list
      if (dev) TB_CUDA_CHECK(cudaFree(dev));
      dev = nullptr;
      host.assign(iq, iq + nq);
      if (nq > 0) {
        TB_CUDA_CHECK(cudaMalloc(&dev, sizeof(int) * nq));
        TB_CUDA_CHECK(cudaMemcpy(dev, host.data(), sizeof(int) * nq, cudaMemcpyHostToDevice));
      }
    }
    return dev;
  }
};

TracerList g_iq_smg, g_iq_tend;

}  // namespace

// par(10): FmC, FhB, PrN, RiC, RRiC, PrNovRiC, NU_MAX, EPS, C1o, tke_fact.
// iq(nq): the advected tracers (host array). All other arrays are device addresses.
extern "C" void atmos_phy_tb_smg_cuda(
    int KA, int KS, int KE, int IA, int IS, int IE, int JA, int JS, int JE, int bnd_d,
    int bnd_u, int nq, const int* iq, const double* par, intptr_t stream, const double* MOMZ,
    const double* MOMX, const double* MOMY, const double* POTT, const double* DENS,
    const double* QTRC, const double* N2, const double* lambda, const double* RCDZ,
    const double* RFDZ, const double* FDZ, const double* RCDX, const double* RFDX,
    const double* FDX, const double* RCDY, const double* RFDY, const double* FDY,
    double* qflx_momz, double* qflx_momx, double* qflx_momy, double* qflx_rhot,
    double* qflx_rhoq, double* MOMZ_t, double* MOMX_t, double* MOMY_t, double* RHOT_t,
    double* RHOQ_t, double* nu, double* Ri, double* Pr, double* TKE) {
  cudaStream_t s = reinterpret_cast<cudaStream_t>(stream);
  SmgArgs a{};
  a.g = make_grid(KA, KS, KE, IA, IS, IE, JA, JS, JE, bnd_d, bnd_u);
  ensure_work(a.g.n3, s);
  a.m = Metric{RCDZ, RFDZ, FDZ, RCDX, RFDX, FDX, RCDY, RFDY, FDY};
  a.p = Param{par[0], par[1], par[2], par[3], par[4], par[5], par[6], par[7], par[8], par[9]};
  a.w = g_work;
  a.MOMZ = MOMZ; a.MOMX = MOMX; a.MOMY = MOMY; a.POTT = POTT; a.DENS = DENS;
  a.QTRC = QTRC; a.N2 = N2; a.lambda = lambda;
  a.qflx_momz = qflx_momz; a.qflx_momx = qflx_momx; a.qflx_momy = qflx_momy;
  a.qflx_rhot = qflx_rhot; a.qflx_rhoq = qflx_rhoq;
  a.MOMZ_t = MOMZ_t; a.MOMX_t = MOMX_t; a.MOMY_t = MOMY_t; a.RHOT_t = RHOT_t; a.RHOQ_t = RHOQ_t;
  a.nu = nu; a.Ri = Ri; a.Pr = Pr; a.TKE = TKE;
  a.nq = nq;
  a.iq = g_iq_smg.get(nq, iq, s);

  set_box(a, KS - 2, KE + 2, IS - 2, IE + 2, JS - 2, JE + 2);
  launch(k_velocity, a, s);
  set_box(a, KS - 1, KE + 1, IS - 1, IE + 1, JS - 1, JE + 1);
  launch(k_strain_nu, a, s);
  launch(k_flux, a, s);
}

// Adds the divergences of the SGS fluxes to the TB tendencies over the inner domain.
// iq(nq): the tracers whose tendencies are computed (host array).
extern "C" void atmos_phy_tb_tend_cuda(
    int KA, int KS, int KE, int IA, int IS, int IE, int JA, int JS, int JE, int bnd_d,
    int bnd_u, int nq, const int* iq, intptr_t stream, const double* RCDZ, const double* RFDZ,
    const double* RCDX, const double* RFDX, const double* RCDY, const double* RFDY,
    const double* qflx_momz, const double* qflx_momx, const double* qflx_momy,
    const double* qflx_rhot, const double* qflx_rhoq, double* MOMZ_t, double* MOMX_t,
    double* MOMY_t, double* RHOT_t, double* RHOQ_t) {
  cudaStream_t s = reinterpret_cast<cudaStream_t>(stream);
  TendArgs a{};
  a.g = make_grid(KA, KS, KE, IA, IS, IE, JA, JS, JE, bnd_d, bnd_u);
  a.m = Metric{RCDZ, RFDZ, nullptr, RCDX, RFDX, nullptr, RCDY, RFDY, nullptr};
  a.qflx_momz = qflx_momz; a.qflx_momx = qflx_momx; a.qflx_momy = qflx_momy;
  a.qflx_rhot = qflx_rhot; a.qflx_rhoq = qflx_rhoq;
  a.MOMZ_t = MOMZ_t; a.MOMX_t = MOMX_t; a.MOMY_t = MOMY_t; a.RHOT_t = RHOT_t; a.RHOQ_t = RHOQ_t;
  a.nq = nq;
  a.iq = g_iq_tend.get(nq, iq, s);
  set_box(a, KS, KE, IS, IE, JS, JE);
  launch(k_tend, a, s);
}
