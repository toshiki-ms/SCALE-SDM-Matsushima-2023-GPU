// CUDA C++ version of the spectral bin microphysics SUZUKI10 for liquid water (MP_suzuki10_tendency_acc of
// scale_atmos_phy_mp_suzuki10.F90: nucleation, condensation / evaporation and collision-coagulation with
// nspc = 1 and nccn = 0, without the lightning component).
//
// Phase 1 (nucleat_point, liqphase_point): one warp computes one grid point and the lanes take the bins.
// The sums over the bins are warp reductions; the other operations are those of the Fortran code in the
// same order, so the results agree with it to rounding. With the collision-coagulation, the size
// distribution is left in RHOQ_t and act marks the grid points for phase 2.
// Phase 2 (collcoag_point, r_collcoag_point): one thread computes one grid point, sequentially over the
// pairs of bins; the size distribution is kept in shared memory. The sets of the pairs of bins of the
// stochastic method (rnd) are drawn by the Fortran caller between the phases.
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
constexpr int kCollThreads = 64;   // threads (grid points) per block of phase 2
constexpr int kMaxBlocks = 65536;  // the kernels loop over the grid points beyond
constexpr int I_QV = 1;

// module parameters of scale_atmos_phy_mp_suzuki10.F90
constexpr double cldmin = 1.0E-10;
// liqphase
constexpr double cflfct = 0.50, afmyu = 1.72E-05, bfmyu = 3.93E+2, cfmyu = 1.2E+02, fct = 1.4E+3;
// collcoag, r_collcoag
constexpr double dmpmin = 1.E-01;

// module variables, namelist items and constants (see MP_suzuki10_tendency_cuda for the order)
struct Params {
  int KA, KS, KE, IA, IS, IE, JA, JS, JE;
  int nbin, coll, rndm, couple_aerosol, mbin, mset, ldck;
  double dt, dxmic, c_ccn, kappa, wgtbin;
  double PI, EPS, PSAT0, Rvap, TMELT, TEM00, LHV0, EPSvap;
  double CP_VAPOR, CP_WATER, CV_VAPOR, CV_WATER, EMASK;
  double RTEM00, CPovR_liq, LovR_liq;
};

// tables of the bins (liquid water: the first column of cctr and cbnd, ck(il,il,:,:))
struct Tables {
  const double *xctr, *expxctr, *rexpxctr, *rexpxbnd, *cctr, *cbnd, *ck;
  const int *kindx, *blrg, *bsml;
};

struct Fields {
  const double *DENS, *PRES, *TEMP, *QTRC, *QDRY, *CPtot, *CVtot, *CCN;
  double *RHOQ_t, *RHOE_t, *CPtot_t, *CVtot_t, *EVAPORATE;
  int* act;
  const int* rnd;
};

__device__ __forceinline__ double fsign(double a, double b) { return copysign(fabs(a), b); }

// scale_atmos_saturation and scale_atmos_hydrometeor
__device__ __forceinline__ double qsat_liq(const Params& p, double t, double pres, double qdry) {
  const double psat = p.PSAT0 * exp(log(t * p.RTEM00) * p.CPovR_liq + p.LovR_liq * (p.RTEM00 - 1.0 / t));
  return p.EPSvap * qdry * psat / (pres - psat);
}
__device__ __forceinline__ double lhv(const Params& p, double t) {
  return p.LHV0 + (p.CP_VAPOR - p.CP_WATER) * (t - p.TEM00) * p.EMASK;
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

// one grid point per warp: work arrays gc(1:nbin), gcn, aip, aim, ai, flq (-1:nbin+2) in shared memory
__global__ void __launch_bounds__(32 * kWarps) k_s10_phase1(const Params p, const Tables t, const Fields f) {
  extern __shared__ double sh[];
  const int nb = p.nbin, lw = nb + 4;
  const int lane = threadIdx.x & 31, warp = threadIdx.x >> 5;
  double* base = sh + (long long)warp * (nb + 5 * lw);
  const OneBased<double> gc{base};  // gc(n)   = gc[n],  n = 1..nbin
  double* gcn = base + nb + 1;      // gcn(n)  = gcn[n], n = -1..nbin+2
  double* aip = gcn + lw;
  double* aim = aip + lw;
  double* ai = aim + lw;
  double* flq = ai + lw;
  const OneBased<const double> expxctr{t.expxctr}, rexpxctr{t.rexpxctr}, rexpxbnd{t.rexpxbnd};
  const OneBased<const double> cctr{t.cctr}, cbnd{t.cbnd};

  const long long n3 = (long long)p.KA * p.IA * p.JA;
  const long long npt = (long long)(p.KE - p.KS + 1) * (p.IE - p.IS + 1) * (p.JE - p.JS + 1);
  const long long nwarp = (long long)gridDim.x * kWarps;
  const double dt = p.dt, dxmic = p.dxmic;

  for (long long pt = (long long)blockIdx.x * kWarps + warp; pt < npt; pt += nwarp) {
    const long long c = point(p, pt);
    const double dens = f.DENS[c], pres = f.PRES[c], qdry = f.QDRY[c];
    const double* q = f.QTRC + c;  // q[n3*(iq-1)] = QTRC(k,i,j,iq)

    // calc total hydrometeors (in the order of the Fortran code)
    double cldsum = 0.0;
    if (lane == 0) {
      for (int n = 1; n <= nb; ++n) cldsum = cldsum + q[n3 * (I_QV + n - 1)] * dens / dxmic;
    }
    cldsum = __shfl_sync(kFull, cldsum, 0);
    const double ss0 = q[0] / qsat_liq(p, f.TEMP[c], pres, qdry) - 1.0;

    if (!(cldsum > cldmin || ss0 > 0.0)) {
      // no hudrometeors and undersaturation (no microphysical process occcurs)
      for (int n = lane; n <= nb; n += 32) f.RHOQ_t[c + n3 * n] = 0.0;
      if (lane == 0) {
        f.RHOE_t[c] = 0.0;
        f.CPtot_t[c] = 0.0;
        f.CVtot_t[c] = 0.0;
        f.EVAPORATE[c] = 0.0;
        f.act[c] = 0;
      }
      continue;
    }

    for (int n = lane + 1; n <= nb; n += 32) gc[n] = q[n3 * (I_QV + n - 1)] * dens / dxmic;
    double temp = f.TEMP[c], qvap = q[0], cp = f.CPtot[c], cv = f.CVtot[c];
    __syncwarp();

    //--- nucleat_point
    {
      const double qlevp = lhv(p, temp);
      if (p.couple_aerosol) {
        double dmp = f.CCN[c] * expxctr[1];
        dmp = fmin(dmp, qvap * dens);
        if (lane == 0) gc[1] = gc[1] + dmp / dxmic;
        const double dqv = dmp / dens;
        qvap = qvap - dqv;
        temp = temp + dqv * qlevp / cv;
        cp = cp + (p.CP_WATER - p.CP_VAPOR) * dqv;
        cv = cv + (p.CV_WATER - p.CV_VAPOR) * dqv;
      } else {
        const double ssliq = qvap / qsat_liq(p, temp, pres, qdry) - 1.0;
        if (ssliq > 0.0) {
          double s = 0.0;
          for (int n = lane + 1; n <= nb; n += 32) s += gc[n] * rexpxctr[n] * dxmic;
          const double sumnum = warp_sum(s);
          const double n_c = p.c_ccn * pow(ssliq * 1.E+2, p.kappa);
          if (n_c > sumnum) {
            double dmp = (n_c - sumnum) * expxctr[1];
            dmp = fmin(dmp, qvap * dens);
            if (lane == 0) gc[1] = gc[1] + dmp / dxmic;
            const double dqv = dmp / dens;
            qvap = qvap - dqv;
            qvap = fmax(qvap, 0.0);
            temp = temp + dqv * qlevp / cv;
            cp = cp + (p.CP_WATER - p.CP_VAPOR) * dqv;
            cv = cv + (p.CV_WATER - p.CV_VAPOR) * dqv;
          }
        }
      }
    }
    __syncwarp();

    //--- liqphase_point
    double regene = 0.0;
    {
      double s = 0.0;
      for (int n = lane + 1; n <= nb; n += 32) s += gc[n] * dxmic;
      const double csum = warp_sum(s);
      const bool iflg = csum > cldmin;

      double qlevp = lhv(p, temp);
      double qsatl = qsat_liq(p, temp, pres, qdry);
      double gclold = csum;

      //------- mass -> number
      for (int n = lane + 1; n <= nb; n += 32) gcn[n] = gc[n] * rexpxctr[n];
      if (lane == 0) gcn[-1] = 0.0;
      if (lane == 1) gcn[0] = 0.0;
      if (lane == 2) gcn[nb + 1] = 0.0;
      if (lane == 3) gcn[nb + 2] = 0.0;

      //--- super saturation
      double ssliq = qvap / qsatl - 1.0;

      double emu = afmyu * (bfmyu / (temp + cfmyu)) * pow(temp / p.TMELT, 1.50);
      double cefd = emu / dens;
      double cefk = fct * emu;
      double festl = p.PSAT0 * exp(qlevp / p.Rvap * (1.0 / p.TEM00 - 1.0 / temp));
      double f1 = p.Rvap * temp / festl / cefd;
      double f2 = qlevp / cefk / temp * (qlevp / p.Rvap / temp - 1.0);
      double gtliq = 4.0 * p.PI / (f1 + f2);

      //------- CFL condition
      const double umax = cbnd[1] * rexpxbnd[1] * gtliq * fabs(ssliq);
      double dtcnd = cflfct * dxmic / umax;
      int nloop = (int)(dt / dtcnd) + 1;
      dtcnd = dt / nloop;
      if (!iflg) nloop = 0;
      __syncwarp();

      for (int ncount = 1; ncount <= nloop; ++ncount) {
        qlevp = lhv(p, temp);

        emu = afmyu * (bfmyu / (temp + cfmyu)) * pow(temp / p.TMELT, 1.50);
        cefd = emu / dens;
        cefk = fct * emu;
        festl = p.PSAT0 * exp(qlevp / p.Rvap * (1.0 / p.TEM00 - 1.0 / temp));
        f1 = p.Rvap * temp / festl / cefd;
        f2 = qlevp / cefk / temp * (qlevp / p.Rvap / temp - 1.0);
        gtliq = 4.0 * p.PI / (f1 + f2);

        s = 0.0;
        for (int n = lane + 1; n <= nb; n += 32) s += gcn[n] * cctr[n] * dxmic;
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
          const double crnp = (n + 1 <= nb + 1) ? cbnd[n + 1] * rexpxbnd[n + 1] * gtliq * sliqtnd * dtcnd / dxmic : 0.0;
          const double crnm = (n >= 1) ? cbnd[n] * rexpxbnd[n] * gtliq * sliqtnd * dtcnd / dxmic : 0.0;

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

        const double uadv1 = cbnd[1] * rexpxbnd[1] * gtliq * sliqtnd;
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
      for (int n = lane + 1; n <= nb; n += 32) gc[n] = gcn[n] * expxctr[n];
      __syncwarp();

      qlevp = lhv(p, temp);
      for (int n = 1; n <= nb; ++n) {  // sequential, in the order of the Fortran code
        const double v = gc[n];
        if (v < 0.0) {
          __syncwarp();
          if (lane == 0) gc[n] = 0.0;
          const double dqv = -v / dens;
          qvap = qvap + dqv;
          temp = temp - dqv * qlevp / cv;
          cp = cp + (p.CP_VAPOR - p.CP_WATER) * dqv;
          cv = cv + (p.CV_VAPOR - p.CV_WATER) * dqv;
        }
      }
      __syncwarp();
    }

    if (lane == 0) {
      f.RHOE_t[c] = (temp * cv - f.TEMP[c] * f.CVtot[c]) * dens / dt;
      f.CPtot_t[c] = (cp - f.CPtot[c]) / dt;
      f.CVtot_t[c] = (cv - f.CVtot[c]) / dt;
      f.EVAPORATE[c] = regene / dt;  // [#/m3/s]
      f.RHOQ_t[c] = (qvap - q[0]) * dens / dt;
    }
    if (p.coll) {
      // the size distribution goes to the collision-coagulation
      for (int n = lane + 1; n <= nb; n += 32) f.RHOQ_t[c + n3 * (I_QV + n - 1)] = gc[n];
      if (lane == 0) {
        int a = 1;
        if (p.rndm) {
          double csum = 0.0;  //--- judgement of particle existence
          for (int n = 1; n <= nb; ++n) csum = csum + gc[n] * dxmic;
          if (csum > cldmin) a = 2;
        }
        f.act[c] = a;
      }
    } else {
      for (int n = lane + 1; n <= nb; n += 32)
        f.RHOQ_t[c + n3 * (I_QV + n - 1)] = (gc[n] * dxmic - q[n3 * (I_QV + n - 1)] * dens) / dt;
      if (lane == 0) f.act[c] = 0;
    }
    __syncwarp();
  }
}

// collision-coagulation of a grid point: the bins g(n) = G[(n-1)*T], existence ex(n) = EX[(n-1)*T]
// (the flux method of Bott (1998), page 119 of Suzuki (2004))
__device__ __forceinline__ void bott_flux(const Params& p, const Tables& t, double* G, int T, int k, double xnew,
                                          double gprime) {
  const OneBased<const double> xctr{t.xctr};
  auto g = [G, T](int n) -> double& { return G[(long long)(n - 1) * T]; };
  const double gprimk = g(k) + gprime;
  const double wgt = gprime / gprimk;
  const double crn = (xnew - xctr[k]) / (xctr[k + 1] - xctr[k]);

  double acoef[3];
  acoef[0] = -(g(k + 1) - 26.0 * gprimk + g(k - 1)) / 24.0;
  acoef[1] = (g(k + 1) - g(k - 1)) * 0.50;
  acoef[2] = (g(k + 1) - 2.0 * gprimk + g(k - 1)) * 0.50;

  double sum = 0.0, pw = 1.0, p2 = 1.0;
  for (int l = 0; l <= 2; ++l) {
    pw *= (1.0 - 2.0 * crn);
    p2 *= 2.0;
    sum = sum + acoef[l] / (l + 1) / p2 * (1.0 - pw);
  }

  double flux = wgt * sum;
  flux = fmin(fmax(flux, 0.0), gprime);

  g(k) = gprimk - flux;
  g(k + 1) = g(k + 1) + flux;
}

__device__ void collcoag(const Params& p, const Tables& t, double* G, unsigned char* EX, int T) {
  const int nb = p.nbin;
  const OneBased<const double> expxctr{t.expxctr};
  auto g = [G, T](int n) -> double& { return G[(long long)(n - 1) * T]; };
  auto ex = [EX, T](int n) -> unsigned char& { return EX[(long long)(n - 1) * T]; };
  //--- judgement of particle existence
  double csum = 0.0;
  for (int n = 1; n <= nb; ++n) csum = csum + g(n) * p.dxmic;
  if (!(csum > cldmin)) return;
  for (int n = 1; n <= nb; ++n) ex(n) = g(n) > cldmin;

  for (int i = 1; i <= nb - 1; ++i) {  // small
    if (!ex(i)) continue;
    for (int j = i + 1; j <= nb; ++j) {  // large
      if (!ex(j)) continue;
      const int k = t.kindx[(i - 1) + nb * (j - 1)];
      const double xi = expxctr[i], xj = expxctr[j];
      const double xnew = log(xi + xj);
      const double ck = t.ck[(long long)p.ldck * ((i - 1) + (long long)nb * (j - 1))];
      const double dmpi = ck * g(j) / xj * p.dxmic * p.dt;
      const double dmpj = ck * g(i) / xi * p.dxmic * p.dt;
      double frci = (dmpi <= dmpmin) ? g(i) * dmpi : g(i) * (1.0 - exp(-dmpi));
      double frcj = (dmpj <= dmpmin) ? g(j) * dmpj : g(j) * (1.0 - exp(-dmpj));
      double gprime = frci + frcj;
      if (gprime > 0.0 && k < nb) {
        const double suri = g(i), surj = g(j);
        g(i) = fmax(g(i) - frci, 0.0);
        g(j) = fmax(g(j) - frcj, 0.0);
        frci = suri - g(i);
        frcj = surj - g(j);
        gprime = frci + frcj;
        bott_flux(p, t, G, T, k, xnew, gprime);
      }
    }
  }
}

__device__ void r_collcoag(const Params& p, const Tables& t, int det, double* G, unsigned char* EX, int T) {
  const int nb = p.nbin;
  const OneBased<const double> expxctr{t.expxctr};
  auto g = [G, T](int n) -> double& { return G[(long long)(n - 1) * T]; };
  auto ex = [EX, T](int n) -> unsigned char& { return EX[(long long)(n - 1) * T]; };

  for (int n = 1; n <= nb; ++n) ex(n) = g(n) > cldmin;

  for (int s = 1; s <= p.mbin; ++s) {
    const long long rs = (long long)(det - 1) + (long long)p.mset * (s - 1);
    const int i = t.bsml[rs], j = t.blrg[rs];
    if (!ex(i) || !ex(j)) continue;
    const int k = t.kindx[(i - 1) + nb * (j - 1)];
    const double xi = expxctr[i], xj = expxctr[j];
    const double xnew = log(xi + xj);
    const double ck = t.ck[(long long)p.ldck * ((i - 1) + (long long)nb * (j - 1))];
    const double dmpi = ck * g(j) / xj * p.dxmic * p.dt;
    const double dmpj = ck * g(i) / xi * p.dxmic * p.dt;
    double frci = (dmpi <= dmpmin) ? g(i) * dmpi : g(i) * (1.0 - exp(-dmpi));
    double frcj = (dmpj <= dmpmin) ? g(j) * dmpj : g(j) * (1.0 - exp(-dmpj));
    const double tmpi = g(i), tmpj = g(j);
    // the pair stands for wgtbin pairs: its losses are taken wgtbin times, or fewer times for both bins where that
    // would take more than the mass of one of them; pairs that would grow beyond the largest bin do not collide
    double wpair = p.wgtbin;
    if (frci * p.wgtbin > g(i)) wpair = g(i) / frci;
    if (frcj * p.wgtbin > g(j)) wpair = fmin(wpair, g(j) / frcj);
    if (k < nb) {
      g(i) = fmax(g(i) - frci * wpair, 0.0);
      g(j) = fmax(g(j) - frcj * wpair, 0.0);
    }
    frci = tmpi - g(i);
    frcj = tmpj - g(j);
    const double gprime = frci + frcj;
    if (gprime > 0.0 && k < nb) bott_flux(p, t, G, T, k, xnew, gprime);
  }
}

// one grid point per thread; bins in shared memory: g(n) of thread tid at [(n-1)*T + tid]
__global__ void __launch_bounds__(kCollThreads) k_s10_phase2(const Params p, const Tables t, const Fields f) {
  extern __shared__ double sh[];
  const int nb = p.nbin, T = blockDim.x, tid = threadIdx.x;
  double* G = sh + tid;
  unsigned char* EX = reinterpret_cast<unsigned char*>(sh + (long long)nb * T) + tid;

  const long long n3 = (long long)p.KA * p.IA * p.JA;
  const long long npt = (long long)(p.KE - p.KS + 1) * (p.IE - p.IS + 1) * (p.JE - p.JS + 1);
  for (long long pt = (long long)blockIdx.x * T + tid; pt < npt; pt += (long long)gridDim.x * T) {
    const long long c = point(p, pt);
    const int a = f.act[c];
    if (a == 0) continue;
    for (int n = 1; n <= nb; ++n) G[(long long)(n - 1) * T] = f.RHOQ_t[c + n3 * (I_QV + n - 1)];

    if (p.rndm) {
      if (a == 2) r_collcoag(p, t, f.rnd[c], G, EX, T);
    } else {
      collcoag(p, t, G, EX, T);
    }

    const double dens = f.DENS[c];
    for (int n = 1; n <= nb; ++n)
      f.RHOQ_t[c + n3 * (I_QV + n - 1)] =
          (G[(long long)(n - 1) * T] * p.dxmic - f.QTRC[c + n3 * (I_QV + n - 1)] * dens) / p.dt;
  }
}

// shared memory of the kernels for nbin bins [byte]
size_t shmem_phase1(int nbin) { return sizeof(double) * kWarps * (size_t)(nbin + 5 * (nbin + 4)); }
size_t shmem_phase2(int nbin) { return (sizeof(double) + 1) * kCollThreads * (size_t)nbin; }

}  // namespace

// phase 1 or 2 of MP_suzuki10_tendency_acc (see MP_suzuki10_tendency_cuda of scale_atmos_phy_mp_suzuki10.F90)
extern "C" void atmos_phy_mp_suzuki10_cuda(int phase, const int* ipar, int nipar, const double* rpar, int nrpar,
                                           intptr_t stream, const double* xctr, const double* expxctr,
                                           const double* rexpxctr, const double* rexpxbnd, const double* cctr,
                                           const double* cbnd, const double* ck, const int* kindx,
                                           const int* blrg, const int* bsml, const double* DENS,
                                           const double* PRES, const double* TEMP, const double* QTRC,
                                           const double* QDRY, const double* CPtot, const double* CVtot,
                                           const double* CCN, double* RHOQ_t, double* RHOE_t, double* CPtot_t,
                                           double* CVtot_t, double* EVAPORATE, int* act, const int* rnd) {
  Params p{};
  const int* ip = ipar;
  p.KA = *ip++; p.KS = *ip++; p.KE = *ip++;
  p.IA = *ip++; p.IS = *ip++; p.IE = *ip++;
  p.JA = *ip++; p.JS = *ip++; p.JE = *ip++;
  p.nbin = *ip++; p.coll = *ip++; p.rndm = *ip++; p.couple_aerosol = *ip++;
  p.mbin = *ip++; p.mset = *ip++; p.ldck = *ip++;
  if (ip - ipar != nipar) {
    std::fprintf(stderr, "MP_SUZUKI10_CUDA: %d integer parameters given, %d expected\n", nipar, int(ip - ipar));
    std::abort();
  }
  const double* r = rpar;
  for (double* a : {&p.dt, &p.dxmic, &p.c_ccn, &p.kappa, &p.wgtbin, &p.PI, &p.EPS, &p.PSAT0, &p.Rvap, &p.TMELT,
                    &p.TEM00, &p.LHV0, &p.EPSvap, &p.CP_VAPOR, &p.CP_WATER, &p.CV_VAPOR, &p.CV_WATER, &p.EMASK,
                    &p.RTEM00, &p.CPovR_liq, &p.LovR_liq})
    *a = *r++;
  if (r - rpar != nrpar) {
    std::fprintf(stderr, "MP_SUZUKI10_CUDA: %d real parameters given, %d expected\n", nrpar, int(r - rpar));
    std::abort();
  }

  Tables t{xctr, expxctr, rexpxctr, rexpxbnd, cctr, cbnd, ck, kindx, blrg, bsml};
  Fields f{DENS, PRES, TEMP, QTRC, QDRY, CPtot, CVtot, CCN, RHOQ_t, RHOE_t, CPtot_t, CVtot_t, EVAPORATE, act, rnd};
  const long long npt = (long long)(p.KE - p.KS + 1) * (p.IE - p.IS + 1) * (p.JE - p.JS + 1);
  if (npt <= 0) return;
  cudaStream_t st = reinterpret_cast<cudaStream_t>(stream);

  if (phase == 1) {
    const size_t shm = shmem_phase1(p.nbin);
    const long long nblk = (npt + kWarps - 1) / kWarps;
    k_s10_phase1<<<(unsigned)(nblk < kMaxBlocks ? nblk : kMaxBlocks), 32 * kWarps, shm, st>>>(p, t, f);
  } else {
    const size_t shm = shmem_phase2(p.nbin);
    const long long nblk = (npt + kCollThreads - 1) / kCollThreads;
    k_s10_phase2<<<(unsigned)(nblk < kMaxBlocks ? nblk : kMaxBlocks), kCollThreads, shm, st>>>(p, t, f);
  }
  MP_CUDA_CHECK(cudaGetLastError());
}

// allows the kernels the shared memory they need for nbin bins (the collision kernel only if coll /= 0);
// returns 1 if the device has not enough
extern "C" int atmos_phy_mp_suzuki10_cuda_setup(int nbin, int coll) {
  int dev = 0, smax = 0;
  MP_CUDA_CHECK(cudaGetDevice(&dev));
  MP_CUDA_CHECK(cudaDeviceGetAttribute(&smax, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev));
  const size_t s1 = shmem_phase1(nbin), s2 = shmem_phase2(nbin);
  if (s1 > (size_t)smax || (coll && s2 > (size_t)smax)) return 1;
  MP_CUDA_CHECK(cudaFuncSetAttribute(k_s10_phase1, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)s1));
  if (coll) MP_CUDA_CHECK(cudaFuncSetAttribute(k_s10_phase2, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)s2));
  return 0;
}
