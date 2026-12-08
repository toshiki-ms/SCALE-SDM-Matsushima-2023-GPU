// CUDA C++ version of the spectral bin microphysics SUZUKI10 (MP_suzuki10_tendency_acc of
// scale_atmos_phy_mp_suzuki10.F90: liquid water (nspc = 1) or mixed phase (nspc = 7), with nccn = 0 and
// without the lightning component).
//
// Phase 1 (nucleat_point, freezing_point, ice_nucleat_point, melting_point, liqphase_point, icephase_point,
// mixphase_point): one warp computes one grid point and the lanes take the bins. The sums over the bins are
// warp reductions; the other operations are those of the Fortran code in the same order, so the results agree
// with it to rounding. With the collision-coagulation, the size distributions are left in RHOQ_t and act marks
// the grid points, their species and their temperature range for phase 2.
// Phase 2 (collcoag_point, r_collcoag_point): one thread computes one grid point, sequentially over the pairs
// of species and of bins; the size distributions are kept in shared memory. The sets of the pairs of bins of
// the stochastic method (rnd) are drawn by the Fortran caller between the phases.
// Arrays are device addresses of Fortran arrays (column major) and indices in the comments are Fortran
// indices. The kernels are launched on the given stream (the OpenACC queue); the calls return without
// waiting. Double precision only.

#include <cuda_runtime.h>

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

namespace {

#define MP_CUDA_CHECK(call)                                                              \
  do {                                                                                   \
    cudaError_t err_ = (call);                                                           \
    if (err_ != cudaSuccess) {                                                           \
      std::fprintf(stderr, "MP_SUZUKI10_CUDA: %s (%s:%d)\n", cudaGetErrorString(err_),   \
                   __FILE__, __LINE__);                                                  \
      std::abort();                                                                      \
    }                                                                                    \
  } while (0)

constexpr unsigned kFull = 0xffffffffu;
constexpr int kWarps = 4;          // grid points (warps) per block of phase 1
constexpr int kMaxCollThreads = 64;  // threads (grid points) per block of phase 2, fewer if the shared memory is short
constexpr int kMaxBlocks = 65536;  // the kernels loop over the grid points beyond
constexpr int I_QV = 1;

// module parameters of scale_atmos_phy_mp_suzuki10.F90
constexpr double cldmin = 1.0E-10;
constexpr double tcrit = 271.15;
constexpr int il = 1, ic = 2, ip = 3, id = 4, ih = 7;  // species
// act (ACT_COLL, ACT_COLD of the Fortran code): 0 without the collision-coagulation; otherwise kActColl, plus
// kActCold below tcrit, plus the species that take part (bits 0 to nspc-1)
constexpr int kActColl = 512, kActCold = 256;
// liqphase, icephase, mixphase
constexpr double cflfct = 0.50, afmyu = 1.72E-05, bfmyu = 3.93E+2, cfmyu = 1.2E+02, fct = 1.4E+3;
// freezing
constexpr double coefa = 1.0E-01, coefb = 0.66;
// ice_nucleat
constexpr double acoef_in = -0.639, bcoef_in = 12.96;
constexpr double tcolmu = 269.0, tcolml = 265.0, tdendu = 257.0, tdendl = 255.0, tplatu = 250.6;
// collcoag, r_collcoag
constexpr double dmpmin = 1.E-01;

// module variables, namelist items and constants (see MP_suzuki10_tendency_cuda for the order)
struct Params {
  int KA, KS, KE, IA, IS, IE, JA, JS, JE;
  int nbin, nspc, coll, rndm, couple_aerosol, icenucl, nbound, mbin, mset, nsk;
  double dt, dxmic, c_ccn, kappa, wgtbin, n0_icenucl;
  double PI, EPS, PSAT0, Rvap, TMELT, TEM00, LHV0, LHS0, LHF0, EPSvap;
  double CP_VAPOR, CP_WATER, CP_ICE, CV_VAPOR, CV_WATER, CV_ICE, EMASK;
  double RTEM00, CPovR_liq, CPovR_ice, LovR_liq, LovR_ice;
};

// tables of the bins: cctr(nbin,nsk), cbnd(nbin+1,nsk), ck(nsk,nsk,nbin,nbin), ifrsl(2,nsk,nsk)
struct Tables {
  const double *xctr, *expxctr, *rexpxctr, *rexpxbnd, *cctr, *cbnd, *ck;
  const int *kindx, *blrg, *bsml, *ifrsl;
};

struct Fields {
  const double *DENS, *PRES, *TEMP, *QTRC, *QDRY, *CPtot, *CVtot, *CCN;
  double *RHOQ_t, *RHOE_t, *CPtot_t, *CVtot_t, *EVAPORATE;
  int* act;
  const int* rnd;
};

int coll_threads = kMaxCollThreads;  // threads per block of phase 2 (set by atmos_phy_mp_suzuki10_cuda_setup)

__device__ __forceinline__ double fsign(double a, double b) { return copysign(fabs(a), b); }

// scale_atmos_saturation and scale_atmos_hydrometeor
__device__ __forceinline__ double qsat_liq(const Params& p, double t, double pres, double qdry) {
  const double psat = p.PSAT0 * exp(log(t * p.RTEM00) * p.CPovR_liq + p.LovR_liq * (p.RTEM00 - 1.0 / t));
  return p.EPSvap * qdry * psat / (pres - psat);
}
__device__ __forceinline__ double qsat_ice(const Params& p, double t, double pres, double qdry) {
  const double psat = p.PSAT0 * exp(log(t * p.RTEM00) * p.CPovR_ice + p.LovR_ice * (p.RTEM00 - 1.0 / t));
  return p.EPSvap * qdry * psat / (pres - psat);
}
__device__ __forceinline__ double lhv(const Params& p, double t) {
  return p.LHV0 + (p.CP_VAPOR - p.CP_WATER) * (t - p.TEM00) * p.EMASK;
}
__device__ __forceinline__ double lhs(const Params& p, double t) {
  return p.LHS0 + (p.CP_VAPOR - p.CP_ICE) * (t - p.TEM00) * p.EMASK;
}
__device__ __forceinline__ double lhf(const Params& p, double t) {
  return p.LHF0 + (p.CP_WATER - p.CP_ICE) * (t - p.TEM00) * p.EMASK;
}

// G of eq. (A.17) of Suzuki (2004) for the latent heat ql
__device__ __forceinline__ double gtphase(const Params& p, double temp, double dens, double ql) {
  const double emu = afmyu * (bfmyu / (temp + cfmyu)) * pow(temp / p.TMELT, 1.50);
  const double cefd = emu / dens;
  const double cefk = fct * emu;
  const double fest = p.PSAT0 * exp(ql / p.Rvap * (1.0 / p.TEM00 - 1.0 / temp));
  const double f1 = p.Rvap * temp / fest / cefd;
  const double f2 = ql / cefk / temp * (ql / p.Rvap / temp - 1.0);
  return 4.0 * p.PI / (f1 + f2);
}

// sum over the lanes; every lane gets the same value
__device__ __forceinline__ double warp_sum(double v) {
  for (int o = 16; o > 0; o >>= 1) v += __shfl_xor_sync(kFull, v, o);
  return v;
}

// one-based view of an array (Fortran indices): v[n] is a[n-1]
template <class T>
struct OneBased {
  T* a;
  __device__ __forceinline__ T& operator[](int n) const { return a[n - 1]; }
};

// grid point pt (k fastest) -> Fortran indices and the offset of (k,i,j) in a 3-D array
__device__ __forceinline__ long long point(const Params& p, long long pt) {
  const long long nk = p.KE - p.KS + 1, ni = p.IE - p.IS + 1;
  const long long k = p.KS + pt % nk, i = p.IS + (pt / nk) % ni, j = p.JS + pt / (nk * ni);
  return (k - 1) + (long long)p.KA * ((i - 1) + (long long)p.IA * (j - 1));
}

// work arrays of a warp in shared memory: the size distributions gc(nbin,nspc), the number distributions
// gcn(-1:nbin+2,nspc) and crn (only with ice), aip, aim, ai, flq (-1:nbin+2)
__host__ __device__ __forceinline__ int work_rows(int nspc) { return nspc > 1 ? 5 : 4; }  // rows after gcn

struct Work {
  double* gc0;   // gc(n,m) = gc0[(n-1) + nbin*(m-1)]
  double* gcn0;  // gcn(n,m) = gcn0[(n+1) + (nbin+4)*(m-1)]
  double *crn, *aip, *aim, *ai, *flq;  // x(n) = x[n], n = -1..nbin+2
  int nb;
  __device__ __forceinline__ double& gc(int n, int m) const { return gc0[(n - 1) + nb * (m - 1)]; }
  __device__ __forceinline__ double* gcn(int m) const { return gcn0 + (nb + 4) * (m - 1) + 1; }  // gcn(m)[n]
};

__device__ __forceinline__ double cctr(const Params& p, const Tables& t, int n, int m) {
  return t.cctr[(n - 1) + p.nbin * (m - 1)];
}
__device__ __forceinline__ double cbnd(const Params& p, const Tables& t, int n, int m) {
  return t.cbnd[(n - 1) + (p.nbin + 1) * (m - 1)];
}

//--- nucleat_point
__device__ void nucleat(const Params& p, const Tables& t, const Work& w, int lane, double dens, double pres,
                        double qdry, double ccn, double& temp, double& qvap, double& cp, double& cv) {
  const int nb = p.nbin;
  const double dxmic = p.dxmic;
  const OneBased<const double> expxctr{t.expxctr}, rexpxctr{t.rexpxctr};
  const double qlevp = lhv(p, temp);
  if (p.couple_aerosol) {
    double dmp = ccn * expxctr[1];
    dmp = fmin(dmp, qvap * dens);
    if (lane == 0) w.gc(1, il) = w.gc(1, il) + dmp / dxmic;
    const double dqv = dmp / dens;
    qvap = qvap - dqv;
    temp = temp + dqv * qlevp / cv;
    cp = cp + (p.CP_WATER - p.CP_VAPOR) * dqv;
    cv = cv + (p.CV_WATER - p.CV_VAPOR) * dqv;
  } else {
    const double ssliq = qvap / qsat_liq(p, temp, pres, qdry) - 1.0;
    if (ssliq > 0.0) {
      double s = 0.0;
      for (int n = lane + 1; n <= nb; n += 32) s += w.gc(n, il) * rexpxctr[n] * dxmic;
      const double sumnum = warp_sum(s);
      const double n_c = p.c_ccn * pow(ssliq * 1.E+2, p.kappa);
      if (n_c > sumnum) {
        double dmp = (n_c - sumnum) * expxctr[1];
        dmp = fmin(dmp, qvap * dens);
        if (lane == 0) w.gc(1, il) = w.gc(1, il) + dmp / dxmic;
        const double dqv = dmp / dens;
        qvap = qvap - dqv;
        qvap = fmax(qvap, 0.0);
        temp = temp + dqv * qlevp / cv;
        cp = cp + (p.CP_WATER - p.CP_VAPOR) * dqv;
        cv = cv + (p.CV_WATER - p.CV_VAPOR) * dqv;
      }
    }
  }
  __syncwarp();
}

//--- freezing_point: drops below 200 um (bins up to nbound-1) freeze to plates, the larger ones to hail
__device__ void freezing(const Params& p, const Tables& t, const Work& w, int lane, double dens, double& temp,
                         double& cp, double& cv) {
  const int nb = p.nbin;
  const OneBased<const double> expxctr{t.expxctr};
  const double qlmlt = lhf(p, temp);
  const double tc = temp - p.TMELT;
  const double rate = coefa * exp(-coefb * tc);
  double s = 0.0;
  for (int n = lane + 1; n <= nb; n += 32) {
    const int m = (n < p.nbound) ? ip : ih;
    const double dmp = rate * expxctr[n];
    double frz = w.gc(n, il) * (1.0 - exp(-dmp * p.dt));
    frz = fmin(frz, w.gc(n, il));
    w.gc(n, il) = w.gc(n, il) - frz;
    w.gc(n, m) = w.gc(n, m) + frz;
    s += frz;
  }
  double sumfrz = warp_sum(s);
  sumfrz = sumfrz * p.dxmic;
  const double tdel = sumfrz / dens * qlmlt / cv;
  temp = temp + tdel;
  cp = cp + (p.CP_ICE - p.CP_WATER) * sumfrz / dens;
  cv = cv + (p.CV_ICE - p.CV_WATER) * sumfrz / dens;
  __syncwarp();
}

//--- ice_nucleat_point
__device__ void ice_nucleat(const Params& p, const Tables& t, const Work& w, int lane, double dens, double pres,
                            double qdry, double& temp, double& qvap, double& cp, double& cv) {
  const int nb = p.nbin;
  const OneBased<const double> expxctr{t.expxctr}, rexpxctr{t.rexpxctr};
  const double qsati = qsat_ice(p, temp, pres, qdry);
  const double qlsbl = lhs(p, temp);
  const double ssice = qvap / qsati - 1.0;
  if (ssice > 0.0) {
    double s = 0.0;
    for (int m = ic; m <= ih; ++m)
      for (int n = lane + 1; n <= nb; n += 32) s += w.gc(n, m) * rexpxctr[n] * p.dxmic;
    const double numice = warp_sum(s);
    double numin = p.n0_icenucl * exp(acoef_in + bcoef_in * ssice * 1.E+2);
    if (numin > numice) {
      int ispc;
      if (temp <= tplatu || (temp >= tcolml && temp < tcolmu)) {
        ispc = ic;  // column
      } else if (temp <= tdendu && temp >= tdendl) {
        ispc = id;  // dendrite
      } else {
        ispc = ip;  // plate
      }
      numin = (numin - numice) * expxctr[1];
      numin = fmin(numin, qvap * dens);
      if (lane == 0) w.gc(1, ispc) = w.gc(1, ispc) + numin / p.dxmic;
      const double tdel = numin / dens * qlsbl / cv;
      temp = temp + tdel;
      const double qdel = numin / dens;
      qvap = qvap - qdel;
      cp = cp + (p.CP_ICE - p.CP_VAPOR) * qdel;
      cv = cv + (p.CV_ICE - p.CV_VAPOR) * qdel;
    }
  }
  __syncwarp();
}

//--- melting_point: all the ice particles melt into the liquid bins at once
__device__ void melting(const Params& p, const Work& w, int lane, double dens, double& temp, double& cp,
                        double& cv) {
  const int nb = p.nbin;
  const double qlmlt = lhf(p, temp);
  double s = 0.0;
  for (int n = lane + 1; n <= nb; n += 32) {
    double sumice = 0.0;
    for (int m = ic; m <= ih; ++m) {
      sumice = sumice + w.gc(n, m);
      w.gc(n, m) = 0.0;
    }
    w.gc(n, il) = w.gc(n, il) + sumice;
    s += sumice;
  }
  double summlt = warp_sum(s);
  summlt = summlt * p.dxmic;
  const double tdel = -summlt / dens * qlmlt / cv;
  temp = temp + tdel;
  cp = cp + (p.CP_WATER - p.CP_ICE) * summlt / dens;
  cv = cv + (p.CV_WATER - p.CV_ICE) * summlt / dens;
  __syncwarp();
}

//--- liqphase_point
__device__ double liqphase(const Params& p, const Tables& t, const Work& w, int lane, double dens, double pres,
                           double qdry, double& temp, double& qvap, double& cp, double& cv) {
  const int nb = p.nbin;
  const double dt = p.dt, dxmic = p.dxmic;
  const OneBased<const double> expxctr{t.expxctr}, rexpxctr{t.rexpxctr}, rexpxbnd{t.rexpxbnd};
  double* gcn = w.gcn(il);
  double *aip = w.aip, *aim = w.aim, *ai = w.ai, *flq = w.flq;

  double regene = 0.0;
  double s = 0.0;
  for (int n = lane + 1; n <= nb; n += 32) s += w.gc(n, il) * dxmic;
  const double csum = warp_sum(s);
  const bool iflg = csum > cldmin;

  double qlevp = lhv(p, temp);
  double qsatl = qsat_liq(p, temp, pres, qdry);
  double gclold = csum;

  //------- mass -> number
  for (int n = lane + 1; n <= nb; n += 32) gcn[n] = w.gc(n, il) * rexpxctr[n];
  if (lane == 0) gcn[-1] = 0.0;
  if (lane == 1) gcn[0] = 0.0;
  if (lane == 2) gcn[nb + 1] = 0.0;
  if (lane == 3) gcn[nb + 2] = 0.0;

  //--- super saturation
  double ssliq = qvap / qsatl - 1.0;
  double gtliq = gtphase(p, temp, dens, qlevp);

  //------- CFL condition
  const double umax = cbnd(p, t, 1, il) * rexpxbnd[1] * gtliq * fabs(ssliq);
  double dtcnd = cflfct * dxmic / umax;
  int nloop = (int)(dt / dtcnd) + 1;
  dtcnd = dt / nloop;
  if (!iflg) nloop = 0;
  __syncwarp();

  for (int ncount = 1; ncount <= nloop; ++ncount) {
    qlevp = lhv(p, temp);
    gtliq = gtphase(p, temp, dens, qlevp);

    s = 0.0;
    for (int n = lane + 1; n <= nb; n += 32) s += gcn[n] * cctr(p, t, n, il) * dxmic;
    const double sumliq = warp_sum(s);

    //--- super saturation
    qsatl = qsat_liq(p, temp, pres, qdry);
    ssliq = qvap / qsatl - 1.0;
    //----- supersaturation tendency
    const double zerosw = 0.5 + fsign(0.5, qvap - p.EPS);
    const double qvtmp = qvap * zerosw + (qvap + p.EPS) * (1.0 - zerosw);
    const double cefliq = (ssliq + 1.0) * (1.0 / qvtmp + qlevp * qlevp / cv / p.Rvap / temp / temp);
    double a = -cefliq * sumliq * gtliq / dens;
    a = a + p.EPS * (1.0 - zerosw);
    const double sliqtnd = zerosw * (ssliq * (exp(a * dtcnd) - 1.0) / (a * dtcnd) *
                                         (0.5 + fsign(0.5, fabs(a * dtcnd - 0.1))) +
                                     ssliq * (0.5 - fsign(0.5, fabs(a * dtcnd - 0.1)))) +
                           ssliq * (1.0 - zerosw);

    //----- change of SDF
    for (int n = lane; n <= nb + 1; n += 32) {
      const double crnp =
          (n + 1 <= nb + 1) ? cbnd(p, t, n + 1, il) * rexpxbnd[n + 1] * gtliq * sliqtnd * dtcnd / dxmic : 0.0;
      const double crnm = (n >= 1) ? cbnd(p, t, n, il) * rexpxbnd[n] * gtliq * sliqtnd * dtcnd / dxmic : 0.0;

      const double acoef0 = -(gcn[n + 1] - 26.0 * gcn[n] + gcn[n - 1]) / 48.0;
      const double acoef1 = (gcn[n + 1] - gcn[n - 1]) / 16.0;
      const double acoef2 = (gcn[n + 1] - 2.0 * gcn[n] + gcn[n - 1]) / 48.0;

      const double cplus = 1.0 - (crnp + fabs(crnp));
      double v = acoef0 * (1.0 - cplus) + acoef1 * (1.0 - cplus * cplus) + acoef2 * (1.0 - cplus * cplus * cplus);
      const double vp = fmax(v, 0.0);
      aip[n] = vp;

      const double cmins = 1.0 - (fabs(crnm) - crnm);
      v = acoef0 * (1.0 - cmins) - acoef1 * (1.0 - cmins * cmins) + acoef2 * (1.0 - cmins * cmins * cmins);
      const double vm = fmax(v, 0.0);
      aim[n] = vm;

      v = acoef0 * 2.0 + acoef2 * 2.0;
      ai[n] = fmax(v, vp + vm + cldmin);
    }
    __syncwarp();

    for (int n = lane + 1; n <= nb + 1; n += 32)
      flq[n] = (aip[n - 1] / ai[n - 1] * gcn[n - 1] - aim[n] / ai[n] * gcn[n]) * dxmic / dtcnd;
    __syncwarp();

    const double uadv1 = cbnd(p, t, 1, il) * rexpxbnd[1] * gtliq * sliqtnd;
    regene = regene + (-flq[1] * dtcnd / dxmic) * fmin(uadv1, 0.0) / (uadv1 + p.EPS);

    for (int n = lane + 1; n <= nb; n += 32) gcn[n] = gcn[n] - (flq[n + 1] - flq[n]) * dtcnd / dxmic;
    __syncwarp();

    //----- new mass
    s = 0.0;
    for (int n = lane + 1; n <= nb; n += 32) s += gcn[n] * expxctr[n];
    double gclnew = warp_sum(s);
    gclnew = gclnew * dxmic;

    //----- change of humidity and temperature
    const double cndmss = gclnew - gclold;
    const double dqv = cndmss / dens;
    qvap = qvap - dqv;
    temp = temp + dqv * qlevp / cv;
    cp = cp + (p.CP_WATER - p.CP_VAPOR) * dqv;
    cv = cv + (p.CV_WATER - p.CV_VAPOR) * dqv;

    gclold = gclnew;
  }

  //------- number -> mass
  for (int n = lane + 1; n <= nb; n += 32) w.gc(n, il) = gcn[n] * expxctr[n];
  __syncwarp();

  qlevp = lhv(p, temp);
  for (int n = 1; n <= nb; ++n) {  // sequential, in the order of the Fortran code
    const double v = w.gc(n, il);
    if (v < 0.0) {
      __syncwarp();
      if (lane == 0) w.gc(n, il) = 0.0;
      const double dqv = -v / dens;
      qvap = qvap + dqv;
      temp = temp - dqv * qlevp / cv;
      cp = cp + (p.CP_VAPOR - p.CP_WATER) * dqv;
      cv = cv + (p.CV_VAPOR - p.CV_WATER) * dqv;
    }
  }
  __syncwarp();
  return regene;
}

//--- advect_bins: advection of the number distribution gcn(-1:nbin+2) over dtcnd with the Courant numbers crn
__device__ void advect_bins(const Params& p, const Work& w, int lane, double dtcnd, double* gcn) {
  const int nb = p.nbin;
  const double dxmic = p.dxmic;
  const double *crn = w.crn;
  double *aip = w.aip, *aim = w.aim, *ai = w.ai, *flq = w.flq;
  for (int n = lane; n <= nb + 1; n += 32) {
    const double acoef0 = -(gcn[n + 1] - 26.0 * gcn[n] + gcn[n - 1]) / 48.0;
    const double acoef1 = (gcn[n + 1] - gcn[n - 1]) / 16.0;
    const double acoef2 = (gcn[n + 1] - 2.0 * gcn[n] + gcn[n - 1]) / 48.0;

    const double cplus = 1.0 - (crn[n + 1] + fabs(crn[n + 1]));
    double v = acoef0 * (1.0 - cplus) + acoef1 * (1.0 - cplus * cplus) + acoef2 * (1.0 - cplus * cplus * cplus);
    const double vp = fmax(v, 0.0);
    aip[n] = vp;

    const double cmins = 1.0 - (fabs(crn[n]) - crn[n]);
    v = acoef0 * (1.0 - cmins) - acoef1 * (1.0 - cmins * cmins) + acoef2 * (1.0 - cmins * cmins * cmins);
    const double vm = fmax(v, 0.0);
    aim[n] = vm;

    v = acoef0 * 2.0 + acoef2 * 2.0;
    ai[n] = fmax(v, vp + vm + cldmin);
  }
  __syncwarp();

  for (int n = lane + 1; n <= nb + 1; n += 32)
    flq[n] = (aip[n - 1] / ai[n - 1] * gcn[n - 1] - aim[n] / ai[n] * gcn[n]) * dxmic / dtcnd;
  __syncwarp();

  for (int n = lane + 1; n <= nb; n += 32) gcn[n] = gcn[n] - (flq[n + 1] - flq[n]) * dtcnd / dxmic;
  __syncwarp();
}

// bit m-1 for the species m = m0..nspc whose total mass exceeds cldmin
__device__ unsigned species_present(const Params& p, const Work& w, int lane, int m0) {
  unsigned iflg = 0;
  for (int m = m0; m <= p.nspc; ++m) {
    double s = 0.0;
    for (int n = lane + 1; n <= p.nbin; n += 32) s += w.gc(n, m) * p.dxmic;
    if (warp_sum(s) > cldmin) iflg |= 1u << (m - 1);
  }
  return iflg;
}

// number distributions gcn( -1:nbin+2,m ) of the species m = m0..nspc
__device__ void mass_to_number(const Params& p, const Tables& t, const Work& w, int lane, int m0) {
  const int nb = p.nbin;
  const OneBased<const double> rexpxctr{t.rexpxctr};
  for (int m = m0; m <= p.nspc; ++m) {
    double* gcn = w.gcn(m);
    for (int n = lane + 1; n <= nb; n += 32) gcn[n] = w.gc(n, m) * rexpxctr[n];
    if (lane == 0) gcn[-1] = 0.0;
    if (lane == 1) gcn[0] = 0.0;
    if (lane == 2) gcn[nb + 1] = 0.0;
    if (lane == 3) gcn[nb + 2] = 0.0;
  }
  __syncwarp();
}

// size distributions of the species m = m0..nspc from gcn
__device__ void number_to_mass(const Params& p, const Tables& t, const Work& w, int lane, int m0) {
  const OneBased<const double> expxctr{t.expxctr};
  for (int m = m0; m <= p.nspc; ++m) {
    const double* gcn = w.gcn(m);
    for (int n = lane + 1; n <= p.nbin; n += 32) w.gc(n, m) = gcn[n] * expxctr[n];
  }
  __syncwarp();
}

// sum of gcn(n,m)*tab(n)*dxmic over the bins and the species m = m0..m1 (species outer)
__device__ double sum_species(const Params& p, const Work& w, int lane, int m0, int m1, const double* tab, int ldtab) {
  double s = 0.0;
  for (int m = m0; m <= m1; ++m) {
    const double* gcn = w.gcn(m);
    for (int n = lane + 1; n <= p.nbin; n += 32) s += gcn[n] * tab[(n - 1) + (long long)ldtab * (m - 1)] * p.dxmic;
  }
  return warp_sum(s);
}

//--- icephase_point
__device__ void icephase(const Params& p, const Tables& t, const Work& w, int lane, double dens, double pres,
                         double qdry, double& temp, double& qvap, double& cp, double& cv) {
  const int nb = p.nbin, ns = p.nspc;
  const double dt = p.dt, dxmic = p.dxmic;
  const OneBased<const double> rexpxbnd{t.rexpxbnd};

  const unsigned iflg = species_present(p, w, lane, 2);

  double qlsbl = lhs(p, temp);
  double qsati = qsat_ice(p, temp, pres, qdry);

  //----- old mass
  double s = 0.0;
  for (int m = 2; m <= ns; ++m)
    for (int n = lane + 1; n <= nb; n += 32) s += w.gc(n, m) * dxmic;
  double gciold = warp_sum(s);

  mass_to_number(p, t, w, lane, 2);

  //--- supersaturation
  double ssice = qvap / qsati - 1.0;
  double gtice = gtphase(p, temp, dens, qlsbl);

  //----- CFL condition
  double umax = 0.0;
  for (int m = 2; m <= ns; ++m) {
    const double uval = cbnd(p, t, 1, m) * rexpxbnd[1] * gtice * fabs(ssice);
    umax = fmax(umax, uval);
  }
  double dtcnd = cflfct * dxmic / umax;
  int nloop = (int)(dt / dtcnd) + 1;
  dtcnd = dt / nloop;
  if (iflg == 0) nloop = 0;

  for (int ncount = 1; ncount <= nloop; ++ncount) {
    qlsbl = lhs(p, temp);
    gtice = gtphase(p, temp, dens, qlsbl);
    const double sumice = sum_species(p, w, lane, 2, ns, t.cctr, nb);

    qsati = qsat_ice(p, temp, pres, qdry);
    ssice = qvap / qsati - 1.0;

    //----- supersaturation tendency
    const double zerosw = 0.5 + fsign(0.5, qvap - p.EPS);
    const double qvtmp = qvap * zerosw + (qvap + p.EPS) * (1.0 - zerosw);
    const double cefice = (ssice + 1.0) * (1.0 / qvtmp + qlsbl * qlsbl / cv / p.Rvap / temp / temp);
    double d = -cefice * sumice * gtice / dens;
    d = d + p.EPS * (1.0 - zerosw);
    const double sicetnd = zerosw * (ssice * (exp(d * dtcnd) - 1.0) / (d * dtcnd) *
                                         (0.5 + fsign(0.5, fabs(d * dtcnd - 0.1))) +
                                     ssice * (0.5 - fsign(0.5, fabs(d * dtcnd - 0.1)))) +
                           ssice * (1.0 - zerosw);

    //----- change of SDF
    for (int m = 2; m <= ns; ++m) {
      if (!((iflg >> (m - 1)) & 1u)) continue;
      for (int n = lane + 1; n <= nb + 1; n += 32)
        w.crn[n] = cbnd(p, t, n, m) * rexpxbnd[n] * gtice * sicetnd * dtcnd / dxmic;
      if (lane == 0) w.crn[0] = 0.0;
      if (lane == 1) w.crn[nb + 2] = 0.0;
      __syncwarp();
      advect_bins(p, w, lane, dtcnd, w.gcn(m));
    }

    //----- new mass (bins outer)
    s = 0.0;
    for (int n = lane + 1; n <= nb; n += 32)
      for (int m = 2; m <= ns; ++m) s += w.gcn(m)[n] * t.expxctr[n - 1] * dxmic;
    const double gcinew = warp_sum(s);

    //----- change of humidity and temperature
    const double sblmss = gcinew - gciold;
    const double dqv = sblmss / dens;
    qvap = qvap - dqv;
    temp = temp + dqv * qlsbl / cv;
    cp = cp + (p.CP_ICE - p.CP_VAPOR) * dqv;
    cv = cv + (p.CV_ICE - p.CV_VAPOR) * dqv;

    gciold = gcinew;
  }

  number_to_mass(p, t, w, lane, 2);
}

//--- mixphase_point
__device__ void mixphase(const Params& p, const Tables& t, const Work& w, int lane, double dens, double pres,
                         double qdry, double& temp, double& qvap, double& cp, double& cv) {
  const int nb = p.nbin, ns = p.nspc;
  const double dt = p.dt, dxmic = p.dxmic, EPS = p.EPS;
  const OneBased<const double> rexpxbnd{t.rexpxbnd};

  const unsigned iflg = species_present(p, w, lane, 1);

  double qlevp = lhv(p, temp);
  double qlsbl = lhs(p, temp);
  double qsatl = qsat_liq(p, temp, pres, qdry);
  double qsati = qsat_ice(p, temp, pres, qdry);

  //----- old mass
  double s = 0.0;
  for (int n = lane + 1; n <= nb; n += 32) s += w.gc(n, il) * dxmic;
  double gclold = warp_sum(s);
  s = 0.0;
  for (int m = 2; m <= ns; ++m)
    for (int n = lane + 1; n <= nb; n += 32) s += w.gc(n, m) * dxmic;
  double gciold = warp_sum(s);

  mass_to_number(p, t, w, lane, 1);

  //-- supersaturation
  double ssliq = qvap / qsatl - 1.0;
  double ssice = qvap / qsati - 1.0;
  double gtliq = gtphase(p, temp, dens, qlevp);
  double gtice = gtphase(p, temp, dens, qlsbl);

  //----- CFL condition
  double umax = cbnd(p, t, 1, il) * rexpxbnd[1] * gtliq * fabs(ssliq);
  for (int m = 2; m <= ns; ++m) {
    const double uval = cbnd(p, t, 1, m) * rexpxbnd[1] * gtice * fabs(ssice);
    umax = fmax(umax, uval);
  }
  double dtcnd = cflfct * dxmic / umax;
  int nloop = (int)(dt / dtcnd) + 1;
  dtcnd = dt / nloop;
  // liquid water and an ice species are needed
  if (!(iflg & 1u) || (iflg & ~1u) == 0) nloop = 0;

  for (int ncount = 1; ncount <= nloop; ++ncount) {
    qlevp = lhv(p, temp);
    qlsbl = lhs(p, temp);
    gtliq = gtphase(p, temp, dens, qlevp);
    gtice = gtphase(p, temp, dens, qlsbl);
    const double sumliq = sum_species(p, w, lane, il, il, t.cctr, nb);
    const double sumice = sum_species(p, w, lane, 2, ns, t.cctr, nb);

    qsatl = qsat_liq(p, temp, pres, qdry);
    qsati = qsat_ice(p, temp, pres, qdry);

    //-- supersaturation
    ssliq = qvap / qsatl - 1.0;
    ssice = qvap / qsati - 1.0;

    const double zerosw = 0.5 + fsign(0.5, qvap - EPS);
    const double qvtmp = qvap * zerosw + (qvap + EPS) * (1.0 - zerosw);

    const double cef1 = (ssliq + 1.0) * (1.0 / qvtmp + qlevp / p.Rvap / temp / temp * qlevp / cv);
    const double cef2 = (ssliq + 1.0) * (1.0 / qvtmp + qlevp / p.Rvap / temp / temp * qlsbl / cv);
    const double cef3 = (ssice + 1.0) * (1.0 / qvtmp + qlsbl / p.Rvap / temp / temp * qlevp / cv);
    const double cef4 = (ssice + 1.0) * (1.0 / qvtmp + qlsbl / p.Rvap / temp / temp * qlsbl / cv);

    const double a = -cef1 * sumliq * gtliq / dens;
    double b = -cef2 * sumice * gtice / dens;
    const double c = -cef3 * sumliq * gtliq / dens;
    const double d = -cef4 * sumice * gtice / dens;
    b = b + EPS * (1.0 - zerosw);

    //--- eigenvalues
    double rmdplus = ((a + d) + sqrt((a - d) * (a - d) + 4.0 * b * c)) * 0.50;
    double rmdmins = ((a + d) - sqrt((a - d) * (a - d) + 4.0 * b * c)) * 0.50;
    rmdplus = rmdplus + EPS * (1.0 - zerosw);
    rmdmins = rmdmins + EPS * (1.0 - zerosw);

    //--- supersaturation tendency
    const double ssplus = ((rmdmins - a) * ssliq - b * ssice) / b / (rmdmins - rmdplus + EPS * (1.0 - zerosw));
    const double ssmins = ((a - rmdplus) * ssliq + b * ssice) / b / (rmdmins - rmdplus + EPS * (1.0 - zerosw));

    const double tplus = (exp(rmdplus * dtcnd) - 1.0) / (rmdplus * dtcnd) *
                             (0.5 + fsign(0.5, fabs(rmdplus * dtcnd - 0.1))) +
                         1.0 * (0.5 - fsign(0.5, fabs(rmdplus * dtcnd - 0.1)));
    const double tmins = (exp(rmdmins * dtcnd) - 1.0) / (rmdmins * dtcnd) *
                             (0.5 + fsign(0.5, fabs(rmdmins * dtcnd - 0.1))) +
                         1.0 * (0.5 - fsign(0.5, fabs(rmdmins * dtcnd - 0.1)));

    const double sliqtnd = ssliq * (1.0 - zerosw) + zerosw * (b * tplus * ssplus + b * tmins * ssmins);
    const double sicetnd =
        ssice * (1.0 - zerosw) + zerosw * ((rmdplus - a) * tplus * ssplus + (rmdmins - a) * tmins * ssmins);

    //--- change of SDF
    for (int m = 1; m <= ns; ++m) {
      if (!((iflg >> (m - 1)) & 1u)) continue;
      // myu = 1 -> ssliq, myu > 1 -> ssice
      const double wl = 0.5 - fsign(0.5, (double)m - 1.5), wi = 0.5 + fsign(0.5, (double)m - 1.5);
      for (int n = lane + 1; n <= nb + 1; n += 32) {
        const double uadv =
            cbnd(p, t, n, m) * rexpxbnd[n] * gtliq * sliqtnd * wl + cbnd(p, t, n, m) * rexpxbnd[n] * gtice * sicetnd * wi;
        w.crn[n] = uadv * dtcnd / dxmic;
      }
      if (lane == 0) w.crn[0] = 0.0;
      if (lane == 1) w.crn[nb + 2] = 0.0;
      __syncwarp();
      advect_bins(p, w, lane, dtcnd, w.gcn(m));
    }

    //--- new mass
    const double gclnew = sum_species(p, w, lane, il, il, t.expxctr, 0);
    const double gcinew = sum_species(p, w, lane, 2, ns, t.expxctr, 0);

    //--- change of humidity and temperature
    const double cndmss = gclnew - gclold;
    const double sblmss = gcinew - gciold;
    qvap = qvap - (cndmss + sblmss) / dens;
    temp = temp + (cndmss * qlevp + sblmss * qlsbl) / dens / cv;
    cp = cp + ((p.CP_WATER - p.CP_VAPOR) * cndmss + (p.CP_ICE - p.CP_VAPOR) * sblmss) / dens;
    cv = cv + ((p.CV_WATER - p.CV_VAPOR) * cndmss + (p.CV_ICE - p.CV_VAPOR) * sblmss) / dens;

    gclold = gclnew;
    gciold = gcinew;
  }

  number_to_mass(p, t, w, lane, 1);
}

// one grid point per warp: work arrays (Work) in shared memory
__global__ void __launch_bounds__(32 * kWarps) k_s10_phase1(const Params p, const Tables t, const Fields f) {
  extern __shared__ double sh[];
  const int nb = p.nbin, ns = p.nspc, lw = nb + 4;
  const int lane = threadIdx.x & 31, warp = threadIdx.x >> 5;
  double* base = sh + (long long)warp * (nb * ns + lw * (ns + work_rows(ns)));
  Work w;
  w.nb = nb;
  w.gc0 = base;
  w.gcn0 = base + nb * ns;
  double* row = w.gcn0 + lw * ns + 1;
  w.crn = nullptr;  // used by icephase and mixphase only
  if (ns > 1) {
    w.crn = row;
    row += lw;
  }
  w.aip = row;
  w.aim = w.aip + lw;
  w.ai = w.aim + lw;
  w.flq = w.ai + lw;

  const long long n3 = (long long)p.KA * p.IA * p.JA;
  const long long npt = (long long)(p.KE - p.KS + 1) * (p.IE - p.IS + 1) * (p.JE - p.JS + 1);
  const long long nwarp = (long long)gridDim.x * kWarps;
  const int nq = nb * ns;  // bin tracers
  const double dt = p.dt, dxmic = p.dxmic;

  for (long long pt = (long long)blockIdx.x * kWarps + warp; pt < npt; pt += nwarp) {
    const long long c = point(p, pt);
    const double dens = f.DENS[c], pres = f.PRES[c], qdry = f.QDRY[c];
    const double* q = f.QTRC + c;  // q[n3*(iq-1)] = QTRC(k,i,j,iq)

    // calc total hydrometeors (in the order of the Fortran code)
    double cldsum = 0.0;
    if (lane == 0) {
      for (int n = 1; n <= nq; ++n) cldsum = cldsum + q[n3 * (I_QV + n - 1)] * dens / dxmic;
    }
    cldsum = __shfl_sync(kFull, cldsum, 0);
    const double ssl0 = q[0] / qsat_liq(p, f.TEMP[c], pres, qdry) - 1.0;
    const double ssi0 = (ns > 1) ? q[0] / qsat_ice(p, f.TEMP[c], pres, qdry) - 1.0 : 0.0;

    if (!(cldsum > cldmin || ssl0 > 0.0 || ssi0 > 0.0)) {
      // no hudrometeors and undersaturation (no microphysical process occcurs)
      for (int n = lane; n <= nq; n += 32) f.RHOQ_t[c + n3 * n] = 0.0;
      if (lane == 0) {
        f.RHOE_t[c] = 0.0;
        f.CPtot_t[c] = 0.0;
        f.CVtot_t[c] = 0.0;
        f.EVAPORATE[c] = 0.0;
        f.act[c] = 0;
      }
      continue;
    }

    for (int n = lane + 1; n <= nq; n += 32) w.gc0[n - 1] = q[n3 * (I_QV + n - 1)] * dens / dxmic;
    double temp = f.TEMP[c], qvap = q[0], cp = f.CPtot[c], cv = f.CVtot[c];
    __syncwarp();

    nucleat(p, t, w, lane, dens, pres, qdry, f.CCN[c], temp, qvap, cp, cv);

    if (ns > 1) {
      if (f.TEMP[c] < p.TEM00) {  // cold
        freezing(p, t, w, lane, dens, temp, cp, cv);
        if (p.icenucl) ice_nucleat(p, t, w, lane, dens, pres, qdry, temp, qvap, cp, cv);
      } else {  // warm
        melting(p, w, lane, dens, temp, cp, cv);
      }
    }

    const double regene = liqphase(p, t, w, lane, dens, pres, qdry, temp, qvap, cp, cv);

    if (ns > 1) {
      icephase(p, t, w, lane, dens, pres, qdry, temp, qvap, cp, cv);
      mixphase(p, t, w, lane, dens, pres, qdry, temp, qvap, cp, cv);
    }

    if (lane == 0) {
      f.RHOE_t[c] = (temp * cv - f.TEMP[c] * f.CVtot[c]) * dens / dt;
      f.CPtot_t[c] = (cp - f.CPtot[c]) / dt;
      f.CVtot_t[c] = (cv - f.CVtot[c]) / dt;
      f.EVAPORATE[c] = regene / dt;  // [#/m3/s]
      f.RHOQ_t[c] = (qvap - q[0]) * dens / dt;
    }
    if (p.coll) {
      // the size distributions go to the collision-coagulation
      for (int n = lane + 1; n <= nq; n += 32) f.RHOQ_t[c + n3 * (I_QV + n - 1)] = w.gc0[n - 1];
      if (lane == 0) {
        // coll_species: the species that take part (judgement of particle existence) and the temperature range
        int a = kActColl;
        for (int m = 1; m <= ns; ++m) {
          double csum = 0.0;
          for (int n = 1; n <= nb; ++n) csum = csum + w.gc(n, m) * dxmic;
          if (csum > cldmin) a += 1 << (m - 1);
        }
        if (temp < tcrit) a += kActCold;
        f.act[c] = a;
      }
    } else {
      for (int n = lane + 1; n <= nq; n += 32)
        f.RHOQ_t[c + n3 * (I_QV + n - 1)] = (w.gc0[n - 1] * dxmic - q[n3 * (I_QV + n - 1)] * dens) / dt;
      if (lane == 0) f.act[c] = 0;
    }
    __syncwarp();
  }
}

// a thread's size distribution g(n,m) = G[((n-1) + nbin*(m-1))*T] and existence flags EX (same layout)
struct Bins {
  double* G;
  unsigned char* EX;
  int T, nb;
  __device__ __forceinline__ double& g(int n, int m) const { return G[(long long)((n - 1) + nb * (m - 1)) * T]; }
  __device__ __forceinline__ unsigned char& ex(int n, int m) const {
    return EX[(long long)((n - 1) + nb * (m - 1)) * T];
  }
};

// collision-coagulation into the bins k and k+1 of species m (the flux method of Bott (1998), page 119 of
// Suzuki (2004))
__device__ __forceinline__ void bott_flux(const Tables& t, const Bins& b, int m, int k, double xnew, double gprime) {
  const OneBased<const double> xctr{t.xctr};
  const double gprimk = b.g(k, m) + gprime;
  const double wgt = gprime / gprimk;
  const double crn = (xnew - xctr[k]) / (xctr[k + 1] - xctr[k]);

  double acoef[3];
  acoef[0] = -(b.g(k + 1, m) - 26.0 * gprimk + b.g(k - 1, m)) / 24.0;
  acoef[1] = (b.g(k + 1, m) - b.g(k - 1, m)) * 0.50;
  acoef[2] = (b.g(k + 1, m) - 2.0 * gprimk + b.g(k - 1, m)) * 0.50;

  double sum = 0.0, pw = 1.0, p2 = 1.0;
  for (int l = 0; l <= 2; ++l) {
    pw *= (1.0 - 2.0 * crn);
    p2 *= 2.0;
    sum = sum + acoef[l] / (l + 1) / p2 * (1.0 - pw);
  }

  double flux = wgt * sum;
  flux = fmin(fmax(flux, 0.0), gprime);

  b.g(k, m) = gprimk - flux;
  b.g(k + 1, m) = b.g(k + 1, m) + flux;
}

__device__ __forceinline__ void set_exist(const Params& p, const Bins& b) {
  for (int m = 1; m <= p.nspc; ++m)
    for (int n = 1; n <= p.nbin; ++n) b.ex(n, m) = b.g(n, m) > cldmin;
}

__device__ __forceinline__ double ck(const Params& p, const Tables& t, int ms, int ml, int i, int j) {
  return t.ck[(ms - 1) + (long long)p.nsk * (ml - 1) +
              (long long)p.nsk * p.nsk * ((i - 1) + (long long)p.nbin * (j - 1))];
}

__device__ __forceinline__ int ifrsl(const Params& p, const Tables& t, int ibnd, int ms, int ml) {
  return t.ifrsl[(ibnd - 1) + 2 * (ms - 1) + 2 * p.nsk * (ml - 1)];
}

//--- collcoag_point
__device__ void collcoag(const Params& p, const Tables& t, int ibnd, unsigned iflg, const Bins& b) {
  const int nb = p.nbin, ns = p.nspc;
  const OneBased<const double> expxctr{t.expxctr};
  set_exist(p, b);

  for (int ms = 1; ms <= ns; ++ms) {
    if (!((iflg >> (ms - 1)) & 1u)) continue;
    for (int ml = 1; ml <= ns; ++ml) {
      if (!((iflg >> (ml - 1)) & 1u)) continue;
      const int mr = ifrsl(p, t, ibnd, ms, ml);
      for (int i = 1; i <= nb - 1; ++i) {  // small
        if (!b.ex(i, ms)) continue;
        for (int j = i + 1; j <= nb; ++j) {  // large
          if (!b.ex(j, ml)) continue;
          const int k = t.kindx[(i - 1) + nb * (j - 1)];
          const double xi = expxctr[i], xj = expxctr[j];
          const double xnew = log(xi + xj);
          const double dmpi = ck(p, t, ms, ml, i, j) * b.g(j, ml) / xj * p.dxmic * p.dt;
          const double dmpj = ck(p, t, ml, ms, i, j) * b.g(i, ms) / xi * p.dxmic * p.dt;
          double frci = (dmpi <= dmpmin) ? b.g(i, ms) * dmpi : b.g(i, ms) * (1.0 - exp(-dmpi));
          double frcj = (dmpj <= dmpmin) ? b.g(j, ml) * dmpj : b.g(j, ml) * (1.0 - exp(-dmpj));
          double gprime = frci + frcj;
          if (gprime > 0.0 && k < nb) {
            const double suri = b.g(i, ms), surj = b.g(j, ml);
            b.g(i, ms) = fmax(b.g(i, ms) - frci, 0.0);
            b.g(j, ml) = fmax(b.g(j, ml) - frcj, 0.0);
            frci = suri - b.g(i, ms);
            frcj = surj - b.g(j, ml);
            gprime = frci + frcj;
            bott_flux(t, b, mr, k, xnew, gprime);
          }
        }
      }
    }
  }
}

//--- r_collcoag_point: the set of the pairs of bins of the pair of species (small ms, large ml) is
// det(ml,ms) = det[(ml-1) + nspc*(ms-1)]
__device__ void r_collcoag(const Params& p, const Tables& t, int ibnd, unsigned iflg, const int* det, const Bins& b) {
  const int nb = p.nbin, ns = p.nspc;
  const OneBased<const double> expxctr{t.expxctr};
  set_exist(p, b);

  for (int ms = 1; ms <= ns; ++ms) {
    if (!((iflg >> (ms - 1)) & 1u)) continue;
    for (int ml = 1; ml <= ns; ++ml) {
      if (!((iflg >> (ml - 1)) & 1u)) continue;
      const int mr = ifrsl(p, t, ibnd, ms, ml);
      const int set = det[(ml - 1) + ns * (ms - 1)];
      for (int s = 1; s <= p.mbin; ++s) {
        const long long rs = (long long)(set - 1) + (long long)p.mset * (s - 1);
        const int i = t.bsml[rs], j = t.blrg[rs];
        if (!b.ex(i, ms) || !b.ex(j, ml)) continue;
        const int k = t.kindx[(i - 1) + nb * (j - 1)];
        const double xi = expxctr[i], xj = expxctr[j];
        const double xnew = log(xi + xj);
        const double dmpi = ck(p, t, ms, ml, i, j) * b.g(j, ml) / xj * p.dxmic * p.dt;
        const double dmpj = ck(p, t, ml, ms, i, j) * b.g(i, ms) / xi * p.dxmic * p.dt;
        double frci = (dmpi <= dmpmin) ? b.g(i, ms) * dmpi : b.g(i, ms) * (1.0 - exp(-dmpi));
        double frcj = (dmpj <= dmpmin) ? b.g(j, ml) * dmpj : b.g(j, ml) * (1.0 - exp(-dmpj));
        const double tmpi = b.g(i, ms), tmpj = b.g(j, ml);
        // the pair stands for wgtbin pairs: its losses are taken wgtbin times, or fewer times for both bins where
        // that would take more than the mass of one of them; pairs that would grow beyond the largest bin do not
        // collide
        double wpair = p.wgtbin;
        if (frci * p.wgtbin > b.g(i, ms)) wpair = b.g(i, ms) / frci;
        if (frcj * p.wgtbin > b.g(j, ml)) wpair = fmin(wpair, b.g(j, ml) / frcj);
        if (k < nb) {
          b.g(i, ms) = fmax(b.g(i, ms) - frci * wpair, 0.0);
          b.g(j, ml) = fmax(b.g(j, ml) - frcj * wpair, 0.0);
        }
        frci = tmpi - b.g(i, ms);
        frcj = tmpj - b.g(j, ml);
        const double gprime = frci + frcj;
        if (gprime > 0.0 && k < nb) bott_flux(t, b, mr, k, xnew, gprime);
      }
    }
  }
}

// one grid point per thread; bins in shared memory: g(n,m) of thread tid at [((n-1) + nbin*(m-1))*T + tid]
__global__ void __launch_bounds__(kMaxCollThreads) k_s10_phase2(const Params p, const Tables t, const Fields f) {
  extern __shared__ double sh[];
  const int nb = p.nbin, ns = p.nspc, nq = nb * ns, T = blockDim.x, tid = threadIdx.x;
  Bins b;
  b.G = sh + tid;
  b.EX = reinterpret_cast<unsigned char*>(sh + (long long)nq * T) + tid;
  b.T = T;
  b.nb = nb;

  const long long n3 = (long long)p.KA * p.IA * p.JA;
  const long long npt = (long long)(p.KE - p.KS + 1) * (p.IE - p.IS + 1) * (p.JE - p.JS + 1);
  for (long long pt = (long long)blockIdx.x * T + tid; pt < npt; pt += (long long)gridDim.x * T) {
    const long long c = point(p, pt);
    const int a = f.act[c];
    if (a == 0) continue;
    for (int n = 1; n <= nq; ++n) b.G[(long long)(n - 1) * T] = f.RHOQ_t[c + n3 * (I_QV + n - 1)];
    const unsigned iflg = (unsigned)(a & (kActCold - 1));
    const int ibnd = (a & kActCold) ? 1 : 2;

    if (p.rndm) {
      r_collcoag(p, t, ibnd, iflg, f.rnd + (long long)ns * ns * c, b);
    } else {
      collcoag(p, t, ibnd, iflg, b);
    }

    const double dens = f.DENS[c];
    for (int n = 1; n <= nq; ++n)
      f.RHOQ_t[c + n3 * (I_QV + n - 1)] =
          (b.G[(long long)(n - 1) * T] * p.dxmic - f.QTRC[c + n3 * (I_QV + n - 1)] * dens) / p.dt;
  }
}

// shared memory of the kernels for nbin bins of nspc species [byte]
size_t shmem_phase1(int nbin, int nspc) {
  return sizeof(double) * kWarps * (size_t)(nbin * nspc + (nbin + 4) * (nspc + work_rows(nspc)));
}
size_t shmem_phase2(int nbin, int nspc, int threads) { return (sizeof(double) + 1) * threads * (size_t)(nbin * nspc); }

}  // namespace

// phase 1 or 2 of MP_suzuki10_tendency_acc (see MP_suzuki10_tendency_cuda of scale_atmos_phy_mp_suzuki10.F90)
extern "C" void atmos_phy_mp_suzuki10_cuda(int phase, const int* ipar, int nipar, const double* rpar, int nrpar,
                                           intptr_t stream, const double* xctr, const double* expxctr,
                                           const double* rexpxctr, const double* rexpxbnd, const double* cctr,
                                           const double* cbnd, const double* ck, const int* kindx,
                                           const int* blrg, const int* bsml, const int* ifrsl, const double* DENS,
                                           const double* PRES, const double* TEMP, const double* QTRC,
                                           const double* QDRY, const double* CPtot, const double* CVtot,
                                           const double* CCN, double* RHOQ_t, double* RHOE_t, double* CPtot_t,
                                           double* CVtot_t, double* EVAPORATE, int* act, const int* rnd) {
  Params p{};
  const int* ip = ipar;
  for (int* a : {&p.KA, &p.KS, &p.KE, &p.IA, &p.IS, &p.IE, &p.JA, &p.JS, &p.JE, &p.nbin, &p.nspc, &p.coll, &p.rndm,
                 &p.couple_aerosol, &p.icenucl, &p.nbound, &p.mbin, &p.mset, &p.nsk})
    *a = *ip++;
  if (ip - ipar != nipar) {
    std::fprintf(stderr, "MP_SUZUKI10_CUDA: %d integer parameters given, %d expected\n", nipar, int(ip - ipar));
    std::abort();
  }
  const double* r = rpar;
  for (double* a : {&p.dt, &p.dxmic, &p.c_ccn, &p.kappa, &p.wgtbin, &p.n0_icenucl, &p.PI, &p.EPS, &p.PSAT0, &p.Rvap,
                    &p.TMELT, &p.TEM00, &p.LHV0, &p.LHS0, &p.LHF0, &p.EPSvap, &p.CP_VAPOR, &p.CP_WATER, &p.CP_ICE,
                    &p.CV_VAPOR, &p.CV_WATER, &p.CV_ICE, &p.EMASK, &p.RTEM00, &p.CPovR_liq, &p.CPovR_ice,
                    &p.LovR_liq, &p.LovR_ice})
    *a = *r++;
  if (r - rpar != nrpar) {
    std::fprintf(stderr, "MP_SUZUKI10_CUDA: %d real parameters given, %d expected\n", nrpar, int(r - rpar));
    std::abort();
  }

  Tables t{xctr, expxctr, rexpxctr, rexpxbnd, cctr, cbnd, ck, kindx, blrg, bsml, ifrsl};
  Fields f{DENS, PRES, TEMP, QTRC, QDRY, CPtot, CVtot, CCN, RHOQ_t, RHOE_t, CPtot_t, CVtot_t, EVAPORATE, act, rnd};
  const long long npt = (long long)(p.KE - p.KS + 1) * (p.IE - p.IS + 1) * (p.JE - p.JS + 1);
  if (npt <= 0) return;
  cudaStream_t st = reinterpret_cast<cudaStream_t>(stream);

  if (phase == 1) {
    const size_t shm = shmem_phase1(p.nbin, p.nspc);
    const long long nblk = (npt + kWarps - 1) / kWarps;
    k_s10_phase1<<<(unsigned)(nblk < kMaxBlocks ? nblk : kMaxBlocks), 32 * kWarps, shm, st>>>(p, t, f);
  } else {
    const int T = coll_threads;
    const size_t shm = shmem_phase2(p.nbin, p.nspc, T);
    const long long nblk = (npt + T - 1) / T;
    k_s10_phase2<<<(unsigned)(nblk < kMaxBlocks ? nblk : kMaxBlocks), T, shm, st>>>(p, t, f);
  }
  MP_CUDA_CHECK(cudaGetLastError());
}

// allows the kernels the shared memory they need for nbin bins of nspc species (the collision kernel only if
// coll /= 0; it takes fewer grid points per block where the memory is short); returns 1 if the device has not enough
extern "C" int atmos_phy_mp_suzuki10_cuda_setup(int nbin, int nspc, int coll) {
  int dev = 0, smax = 0;
  MP_CUDA_CHECK(cudaGetDevice(&dev));
  MP_CUDA_CHECK(cudaDeviceGetAttribute(&smax, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev));
  const size_t s1 = shmem_phase1(nbin, nspc);
  if (s1 > (size_t)smax) return 1;
  MP_CUDA_CHECK(cudaFuncSetAttribute(k_s10_phase1, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)s1));
  if (coll) {
    int T = kMaxCollThreads;
    while (T > 32 && shmem_phase2(nbin, nspc, T) > (size_t)smax) T /= 2;
    const size_t s2 = shmem_phase2(nbin, nspc, T);
    if (s2 > (size_t)smax) return 1;
    coll_threads = T;
    MP_CUDA_CHECK(cudaFuncSetAttribute(k_s10_phase2, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)s2));
  }
  return 0;
}
