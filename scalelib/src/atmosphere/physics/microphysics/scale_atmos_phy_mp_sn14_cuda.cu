// CUDA C++ version of the 2-moment bulk microphysics SN14 (ATMOS_PHY_MP_sn14_tendency of
// scale_atmos_phy_mp_sn14.F90: nucleation, freezing, deposition/evaporation and melting, warm rain,
// mixed-phase collection and ice multiplication).
//
// One thread computes one grid point. The processes act on each level separately; the only vertical
// reference, the supersaturation below for the nucleation with ATMOS_PHY_MP_SN14 inucl_w, is computed
// again from the input state of the level below. Each operation is that of the Fortran code in the same
// order, so the results agree with it to rounding. The kernel is instantiated for the options that add
// work (so22_het or opt_nucleation_ice_hom: the vapor deposition onto ice before the ice nucleation;
// opt_collection_bin: the collection integrated over the size distributions), so the default case runs
// the same code as without them. The lightning component has no CUDA version and is rejected by the
// Fortran caller.
// Arrays are device addresses of Fortran arrays (column major) and indices in the comments are Fortran
// indices. The kernel is launched on the given stream (the OpenACC queue); the call returns without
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
      std::fprintf(stderr, "MP_SN14_CUDA: %s (%s:%d)\n", cudaGetErrorString(err_),       \
                   __FILE__, __LINE__);                                                  \
      std::abort();                                                                      \
    }                                                                                    \
  } while (0)

constexpr int kThreads = 128;
constexpr int HM = 5;          // HYDRO_MAX
constexpr int kNHist = 85;     // w_nmax = PQ_MAX + Pac_MAX

// module parameters of scale_atmos_phy_mp_sn14.F90
constexpr double xc_min = 4.20E-15, xr_min = 2.60E-10, xi_min = 3.382E-13, xs_min = 1.847E-12, xg_min = 1.230E-10;
constexpr double xc_max = 2.6E-10, xr_max = 5.00E-6, xi_max = 1.377E-6, xs_max = 7.519E-6, xg_max = 4.900E-5;
constexpr double nc_min = 1.E+4, nr_min = 1.0, ni_min = 1.0, ns_min = 1.E-4, ng_min = 1.E-4;
constexpr double x_sep = 2.6E-10, tem_min = 100.0, rho_min = 1.E-5, rho_0 = 1.280;
constexpr double Ka0 = 2.428E-2, dKa_dT = 7.47E-5, mua0 = 1.718E-5, dmua_dT = 5.28E-8;
constexpr double pre0_vt = 300.E+2, tem0_vt = 233.0, a_pre0_vt = -0.1780, a_tem0_vt = -0.3940;
constexpr double dr_eq = 1.10E-3;

// tracer indices I_QV..I_NG, hydrometeor indices I_mp_QC..I_mp_QG
enum { QV = 1, QC, QR, QI, QS, QG, NC, NR, NI, NS, NG };
enum { mQC = 1, mQR, mQI, mQS, mQG };
// production terms PQ (I_LCccn..I_NSspl)
enum {
  LCccn = 1, NCccn, LIccn, NIccn, LChom, NChom, LChet, NChet, LRhet, NRhet, LImlt, NImlt, LSmlt, NSmlt,
  LGmlt, NGmlt, LRdep, NRdep, LIdep, NIdep, LSdep, NSdep, LGdep, NGdep, LCdep,
  LCaut = 26, NCaut, NRaut, LCacc, NCacc, NRslc, NRbrk, LIcon, NIcon, LScon, NScon, LIacm, NIacm,
  LIarm, NIarm, LSacm, NSacm, LSarm, NSarm, LGacm, NGacm, LGarm, NGarm, LGspl, LSspl, NIspl, LIhom,
  NIhom, NGspl, NSspl, PQ_MAX = NSspl
};
// collection terms Pac (I_LIacLC2LI..I_CGNGacNI2NG)
enum {
  LIacLC2LI = 1, NIacNC2NI, LSacLC2LS, NSacNC2NS, LGacLC2LG, NGacNC2NG, LRacLI2LG_I, NRacNI2NG_I,
  LRacLI2LG_R, NRacNI2NG_R, LRacLS2LG_S, NRacNS2NG_S, LRacLS2LG_R, NRacNS2NG_R, LRacLG2LG, NRacNG2NG,
  LIacLI2LS, NIacNI2NS, LIacLS2LS, NIacNS2NS, NSacNS2NS, NGacNG2NG, LGacLS2LG, NGacNS2NG,
  LRacLG2LR, NRacNG2NR, LIacLG2LG, NIacNG2NG,  // opt_collection_bin only
  Pac_MAX = 30
};

// module variables, namelist items and constants (see atmos_phy_mp_sn14_cuda for the order)
struct Params {
  int KA, KS, KE, IA, IS, IE, JA, JS, JE;
  int doaut, couple_aerosol, nucl_twomey, inucl_w, stick_KS96, stick_CO86, fix_taucnd_c, exp_limit;
  int i_iconv2g, i_sconv2g;
  int so22_het, ice_hom, coll_bin, stick_C12, stick_rhH57, stick_rhKS96;
  int hist[kNHist];  // HIST_idx of the history items to put, 0 for the others
  double dt;
  double a_m[HM], b_m[HM], coef_d[HM], gamma_v[HM], a_rea[HM], b_rea[HM], cap[HM], coef_m2[HM];
  double coef_lambda[HM], mu[HM], nu[HM], delta_b0[HM], delta_b1[HM], theta_b0[HM], theta_b1[HM];
  double coef_A[HM];
  double log_alpha_v[HM * 2], beta_v[HM * 2], ah_vent0[HM * 2], ah_vent1[HM * 2], bh_vent0[HM * 2];
  double bh_vent1[HM * 2];
  double delta_ab0[HM * HM], delta_ab1[HM * HM], theta_ab0[HM * HM], theta_ab1[HM * HM];
  double MP_ssw_lim, c_ccn, c_ccn_max, kappa, xc_ccn, xi_ccn, nm_M92, bm_M92, c_in, in_max, qke_min;
  double tem_ccn_low, coef_deplc, fac_cndc;
  double dc0, dc1, di0, ds0, dg0, sigma_c, sigma_r, sigma_i, sigma_s, sigma_g;
  double E_im, E_sm, E_gm, E_ir, E_sr, E_gr, E_ii, E_si, E_ss, E_gs, E_gg, E_gi;
  double rho_g, cfill_i, cfill_s, di_cri, xc_cr, alpha, lgm, tem_min_estick, temc_lim_diff;
  double GRAV, PI, Rdry, Rvap, CPvap, CVvap, CL, CI, LHV00, LHF00, LHV0, LHF0, LHS0, PSAT0, EMELT, DWATR;
  double T00, P00, SMALL, EPSvap, Pstd, LHS00;
  double CP_VAPOR, CP_WATER, CP_ICE, CV_VAPOR, CV_WATER, CV_ICE, EMASK;
  double RTEM00, CPovR_liq, CPovR_ice, LovR_liq, LovR_ice;
};

struct Fields {
  const double *DENS, *W, *QTRC, *PRES, *TEMP, *QDRY, *CPtot, *CVtot, *CCN, *CZ;
  double *RHOQ_t, *RHOE_t, *CPtot_t, *CVtot_t, *EVAPORATE, *w3d;
};

// elements (h,n) of the (HYDRO_MAX,2) and (a,b) of the (HYDRO_MAX,HYDRO_MAX) arrays
__device__ __forceinline__ int X2(int h, int n) { return (h - 1) + HM * (n - 1); }
__device__ __forceinline__ int XX(int a, int b) { return (a - 1) + HM * (b - 1); }

__device__ __forceinline__ double fsign(double a, double b) { return copysign(fabs(a), b); }

// scale_atmos_saturation and scale_atmos_hydrometeor
__device__ __forceinline__ double psat_liq(const Params& p, double t) {
  return p.PSAT0 * exp(log(t * p.RTEM00) * p.CPovR_liq + p.LovR_liq * (p.RTEM00 - 1.0 / t));
}
__device__ __forceinline__ double psat_ice(const Params& p, double t) {
  return p.PSAT0 * exp(log(t * p.RTEM00) * p.CPovR_ice + p.LovR_ice * (p.RTEM00 - 1.0 / t));
}
__device__ __forceinline__ double qsat_pres(const Params& p, double psat, double pres, double qdry) {
  return p.EPSvap * qdry * psat / (pres - psat);
}
__device__ __forceinline__ double lhv(const Params& p, double t) {
  return p.LHV0 + (p.CP_VAPOR - p.CP_WATER) * (t - p.T00) * p.EMASK;
}
__device__ __forceinline__ double lhs(const Params& p, double t) {
  return p.LHS0 + (p.CP_VAPOR - p.CP_ICE) * (t - p.T00) * p.EMASK;
}
// dqs_dtem_dens_liq/ice with the saturation pressure psat and latent heat L at t
__device__ __forceinline__ double dqs_dtem_dens(const Params& p, double psat, double L, double dens, double t) {
  return psat / (dens * p.Rvap * (t * t)) * (L / (p.Rvap * t) - 1.0);
}
// dqs_dtem_dpre_liq/ice
__device__ __forceinline__ void dqs_dtem_dpre(const Params& p, double psat, double L, double t, double pres,
                                              double& dT, double& dP) {
  const double a = pres - (1.0 - p.EPSvap) * psat;
  const double den1 = a * a;
  const double den2 = den1 * p.Rvap * (t * t);
  dP = -p.EPSvap * psat / den1;
  dT = p.EPSvap * psat / den2 * L * pres;
}

// get_terminal_velocity: mean mass xq, terminal velocities vt1, vt2 (vt_xa(:,:,1:2))
__device__ __forceinline__ void terminal_velocity(const Params& p, const double* rhoq, const double* lrfq,
                                                  double* xq, double* vt1, double* vt2) {
  double log_xq;
  xq[mQC] = fmin(xc_max, fmax(xc_min, rhoq[QC] / (rhoq[NC] + nc_min)));
  log_xq = log(xq[mQC]);
  vt1[mQC] = exp(p.log_alpha_v[X2(mQC, 1)] + log_xq * p.beta_v[X2(mQC, 1)] + lrfq[mQC]);
  vt2[mQC] = exp(p.log_alpha_v[X2(mQC, 2)] + log_xq * p.beta_v[X2(mQC, 2)] + lrfq[mQC]);
  xq[mQR] = fmin(xr_max, fmax(xr_min, rhoq[QR] / (rhoq[NR] + nr_min)));
  log_xq = log(xq[mQR]);
  vt1[mQR] = exp(p.log_alpha_v[X2(mQR, 1)] + log_xq * p.beta_v[X2(mQR, 1)] + lrfq[mQR]);
  vt2[mQR] = vt1[mQR];
  xq[mQI] = fmin(xi_max, fmax(xi_min, rhoq[QI] / (rhoq[NI] + ni_min)));
  log_xq = log(xq[mQI]);
  vt1[mQI] = exp(p.log_alpha_v[X2(mQI, 1)] + log_xq * p.beta_v[X2(mQI, 1)] + lrfq[mQI]);
  vt2[mQI] = exp(p.log_alpha_v[X2(mQI, 2)] + log_xq * p.beta_v[X2(mQI, 2)] + lrfq[mQI]);
  xq[mQS] = fmin(xs_max, fmax(xs_min, rhoq[QS] / (rhoq[NS] + ns_min)));
  log_xq = log(xq[mQS]);
  vt1[mQS] = exp(p.log_alpha_v[X2(mQS, 1)] + log_xq * p.beta_v[X2(mQS, 1)] + lrfq[mQS]);
  vt2[mQS] = exp(p.log_alpha_v[X2(mQS, 2)] + log_xq * p.beta_v[X2(mQS, 2)] + lrfq[mQS]);
  xq[mQG] = fmin(xg_max, fmax(xg_min, rhoq[QG] / (rhoq[NG] + ng_min)));
  log_xq = log(xq[mQG]);
  vt1[mQG] = exp(p.log_alpha_v[X2(mQG, 1)] + log_xq * p.beta_v[X2(mQG, 1)] + lrfq[mQG]);
  vt2[mQG] = exp(p.log_alpha_v[X2(mQG, 2)] + log_xq * p.beta_v[X2(mQG, 2)] + lrfq[mQG]);
}

// collection kernel of mixed_phase_collection:
// (db_a*dd_a + dab*dd_ab + db_b*dd_b) * sqrt(tb_a*vv_a - tab*vv_ab + tb_b*vv_b + s1 + s2)
__device__ __forceinline__ double coll(double db_a, double dab, double db_b, double dd_a, double dd_ab,
                                       double dd_b, double tb_a, double tab, double tb_b, double vv_a,
                                       double vv_ab, double vv_b, double s1, double s2) {
  return (db_a * dd_a + dab * dd_ab + db_b * dd_b) * sqrt(tb_a * vv_a - tab * vv_ab + tb_b * vv_b + s1 + s2);
}

// dep_vapor_ice_wrk: vapor deposition onto cloud ice, snow and graupel (PLIdep_total) for the ice
// nucleation of so22_het and opt_nucleation_ice_hom (vt1, vt2: terminal velocities, dq: diameters)
__device__ __forceinline__ double dep_vapor_ice_wrk(const Params& p, double rho, double tem, double qd, double esi,
                                                    double qsi, const double* rhoq, const double* vt1,
                                                    const double* vt2, const double* dq, double dt) {
  constexpr double r_14 = 1.0 / 1.4, r_15 = 1.0 / 1.5;
  constexpr double Re_max = 1.E+3, Re_min = 1.E-4;
  const double temc = tem - p.T00;
  const double temc_lim = fmax(temc, p.temc_lim_diff);
  const double rho_lim = fmax(rho, rho_min);
  const double qv = rhoq[QV] / rho_lim;
  const double pre_lim = rho_lim * (qd * p.Rdry + qv * p.Rvap) * (temc_lim + p.T00);
  const double Dw = 0.211E-4 * (pow((temc_lim + p.T00) / p.T00, 1.94)) * (p.Pstd / pre_lim);
  const double Kat = Ka0 + temc_lim * dKa_dT;
  const double mua = mua0 + temc_lim * dmua_dT;
  const double nua = mua / rho_lim;
  const double r_nua = 1.0 / nua;
  const double Gi = (p.LHS0 / Kat / tem) * (p.LHS0 / p.Rvap / tem - 1.0) + (p.Rvap * tem / Dw / esi);
  const double Gii = 4.0 * p.PI / p.cap[mQI - 1] / Gi;
  const double Gis = 4.0 * p.PI / p.cap[mQS - 1] / Gi;
  const double Gig = 4.0 * p.PI / p.cap[mQG - 1] / Gi;
  const double Nsc_r3 = pow(nua / Dw, 0.33333333);
  const double Nreis_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt1[mQI] * dq[mQI] * r_nua)));
  const double Nress_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt1[mQS] * dq[mQS] * r_nua)));
  const double Nregs_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt1[mQG] * dq[mQG] * r_nua)));
  const double Nreil_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt2[mQI] * dq[mQI] * r_nua)));
  const double Nresl_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt2[mQS] * dq[mQS] * r_nua)));
  const double Nregl_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt2[mQG] * dq[mQG] * r_nua)));
  const double NscNrei_s = Nsc_r3 * Nreis_r2;
  const double NscNrei_l = Nsc_r3 * Nreil_r2;
  const double NscNres_s = Nsc_r3 * Nress_r2;
  const double NscNres_l = Nsc_r3 * Nresl_r2;
  const double NscNreg_s = Nsc_r3 * Nregs_r2;
  const double NscNreg_l = Nsc_r3 * Nregl_r2;
  const double ventLI_s = p.ah_vent1[X2(mQI, 1)] + p.bh_vent1[X2(mQI, 1)] * NscNrei_s;
  const double ventLI_l = p.ah_vent1[X2(mQI, 2)] + p.bh_vent1[X2(mQI, 2)] * NscNrei_l;
  const double ventLS_s = p.ah_vent1[X2(mQS, 1)] + p.bh_vent1[X2(mQS, 1)] * NscNres_s;
  const double ventLS_l = p.ah_vent1[X2(mQS, 2)] + p.bh_vent1[X2(mQS, 2)] * NscNres_l;
  const double ventLG_s = p.ah_vent1[X2(mQG, 1)] + p.bh_vent1[X2(mQG, 1)] * NscNreg_s;
  const double ventLG_l = p.ah_vent1[X2(mQG, 2)] + p.bh_vent1[X2(mQG, 2)] * NscNreg_l;
  const double wti = (fmin(fmax(NscNrei_s, 0.5), 2.0) - 0.5) * r_15;
  const double wts = (fmin(fmax(NscNres_s * r_14, 0.5), 2.0) - 0.5) * r_15;
  const double wtg = (fmin(fmax(NscNreg_s * r_14, 0.5), 2.0) - 0.5) * r_15;
  const double ventLI = (1.0 - wti) * ventLI_s + wti * ventLI_l;
  const double ventLS = (1.0 - wts) * ventLS_s + wts * ventLS_l;
  const double ventLG = (1.0 - wtg) * ventLG_s + wtg * ventLG_l;
  const double ssi = qv / qsi - 1.0;
  const double PLIdep_wrk = Gii * ssi * fmax(rhoq[NI], 0.0) * dq[mQI] * ventLI;
  const double PLSdep_wrk = Gis * ssi * fmax(rhoq[NS], 0.0) * dq[mQS] * ventLS;
  const double PLGdep_wrk = Gig * ssi * fmax(rhoq[NG], 0.0) * dq[mQG] * ventLG;
  const double dep_limiter = rho * (qv - qsi) / dt;
  if (ssi < -1.E-30) {  // unsaturated
    return fmax(PLIdep_wrk + PLSdep_wrk + PLGdep_wrk, dep_limiter);
  } else if (ssi > 1.E-30) {  // saturated
    return fmin(PLIdep_wrk + PLSdep_wrk + PLGdep_wrk, dep_limiter);
  }
  return 0.0;
}

// nucleation_ice_hom: homogeneous ice nucleation (Ren and MacKenzie 2005) for opt_nucleation_ice_hom
__device__ __forceinline__ void nucleation_ice_hom(const Params& p, double tem, double pre, double rho, double qd,
                                                   double rhoq_qv, double cva, double cpa, double w,
                                                   double dTdt_rad, double dTdt_dep, double PLIdep, double dt,
                                                   double& PLIhom, double& PNIhom) {
  constexpr double rhoi = 916.0, rrhoi = 1.0 / rhoi;
  constexpr double r0 = 29.5E-9, c_gf = 1.01187, g_gf = -0.206449;
  constexpr double rho_min_hom = 1.E-5, tem_min_hom = 150.0, ni_max = 300.E+6;
  constexpr double eps = 1.E-30;
  const double PI = p.PI;
  const double r2pi = 0.5 / PI;
  const double coef_mi = 4.0 / 3.0 * PI * rhoi;
  const double rdt = 1.0 / dt;
  const double wtem = fmax(tem, tem_min_hom);
  const double esi = fmin(p.PSAT0 * pow(wtem / p.T00, (p.CPvap - p.CI) / p.Rvap) *
                              exp(p.LHS00 / p.Rvap * (1.0 / p.T00 - 1.0 / wtem)),
                          pre);
  const double esw =
      p.PSAT0 * pow(wtem / p.T00, (p.CPvap - p.CL) / p.Rvap) * exp(p.LHV00 / p.Rvap * (1.0 / p.T00 - 1.0 / wtem));
  double Scr = 2.349 - wtem / 259.0;
  const double qsi = p.EPSvap * esi / (pre - (1.0 - p.EPSvap) * esi);
  double si = rhoq_qv * p.Rvap * wtem / esi;
  double sw = fmin(rho * rhoq_qv * p.Rvap * wtem / esw, 0.999);
  double a1, wp, rtau;
  if (si < Scr) {  // no nucleation
    si = 0.0;
    sw = 0.0;
    Scr = 100.0;
    a1 = 0.0;
    wp = -1.0;
    rtau = -1.0;
  } else {
    const double lhs_w = p.LHS0 + (p.CPvap - p.CI) * (wtem - p.T00);
    const double dqsidtem = esi / (rho * p.Rvap * wtem * wtem) * (lhs_w / (p.Rvap * wtem) - 1.0);
    const double dsidt_mp = -1.0 / (rho * qsi) *
                            (1.0 + si * (p.LHV00 + p.LHF00 + (p.CVvap - p.CI) * wtem) / cva * dqsidtem) * PLIdep;
    const double dsidt_rd = -si / qsi * dqsidtem * dTdt_rad;
    a1 = p.LHS0 * p.GRAV / (cpa * p.Rvap * tem * tem) - p.GRAV / (p.Rdry * tem);
    wp = w + 1.0 / (a1 * si) * (dsidt_mp + dsidt_rd);
    const double dlogJdT = -0.004 * wtem * wtem + 2.0 * wtem - 304.4;
    const double dtemdt_dyn = -p.GRAV * w / cpa;
    rtau = dlogJdT * (dTdt_rad + dTdt_dep + dtemdt_dyn);
  }
  const double rw = r0 * c_gf * pow(1.0 - sw, g_gf);
  if (wp > eps && rtau > eps) {
    const double temc_lim = fmax(tem - p.T00, p.temc_lim_diff);
    const double rho_lim = fmax(rho, rho_min_hom);
    const double pre_lim = rho_lim * (qd * p.Rdry + rhoq_qv * p.Rvap) * (temc_lim + p.T00);
    const double Dw = 0.211E-4 * (pow((temc_lim + p.T00) / p.T00, 1.94)) * (p.Pstd / pre_lim);
    const double b2 = 0.5 / Dw * sqrt(p.Rvap * wtem * r2pi);
    const double b1 = (si - 1.0) * 0.5 * rrhoi * esi / sqrt(2.0 * PI * p.Rvap * wtem);
    const double delta = b2 * rw;
    const double kappa = 2.0 * b1 * b2 / (rtau * (1.0 + delta) * (1.0 + delta));
    const double Rim_w = fmax(1.E-20, 0.5 * (1.0 + delta) * (3.0 * kappa / (2.0 + sqrt(1.0 + 9.0 / PI * kappa))) +
                                          1.0 / (1.0 + delta) * (3.0 / (2.0 + sqrt(1.0 + 9.0 / PI * kappa))) +
                                          delta - 1.0);
    PNIhom = fmin(Scr / (Scr - 1.0) * a1 * wp / (Rim_w * 4.0 * PI * Dw / b2), ni_max) * rdt;
    const double ri_wrk = 1.0 + b2 * rw;
    const double ri = (sqrt(ri_wrk * ri_wrk + 2.0 * b1 * b2 * dt) - 1.0) / b2;
    PLIhom = coef_mi * ri * ri * ri * PNIhom;
  } else {
    PLIhom = 0.0;
    PNIhom = 0.0;
  }
}

// nucleation; kNucX: so22_het or opt_nucleation_ice_hom (they use the vapor deposition onto ice with the
// terminal velocities vt1, vt2 and the diameters dq of the input state)
template <bool kNucX>
__device__ __forceinline__ void nucleation(const Params& p, const Fields& f, long long at, long long n3, int k,
                                           double tem, double pre, double rho, double qdry, double w,
                                           double cpa, double cva, const double* rhoq, const double* vt1,
                                           const double* vt2, const double* dq, double nc_uplim, double dt,
                                           double* PQ) {
  constexpr double r_sqrt3 = 0.577350269;
  constexpr double eps = 1.E-30;
  const double qke = 0.0, dTdt_rad = 0.0;  // qke_d and dTdt_equiv_d of mp_sn14
  const double rdt = 1.0 / dt;
  const double r_gravity = 1.0 / p.GRAV;
  const double esw = psat_liq(p, tem);
  const double esi = psat_ice(p, tem);
  const double qsi = qsat_pres(p, psat_ice(p, tem), pre, qdry);
  // moist_dqsi_dtem_dens is ATMOS_SATURATION_dqs_dtem_dens_liq in the Fortran code
  const double dqsidtem_rho = dqs_dtem_dens(p, psat_liq(p, tem), lhv(p, tem), rho, tem);
  const double a_max = 1.E+6 * 0.1 * pow(1.E-6, 1.27);
  const double b_max = 1.27;
  const double ssi_max = 1.0;
  const double pv = rhoq[QV] * p.Rvap * tem;
  const double ssw = fmin(p.MP_ssw_lim, (pv / esw - 1.0)) * 100.0;
  const double ssi = (pv / esi - 1.00);
  const double coef_ccn = 1.E+6 * 0.88 * pow(p.c_ccn * 1.E-6, 2.0 / (p.kappa + 2.0)) *
                          pow(70.0, p.kappa / (p.kappa + 2.0));
  const double slope_ccn = 1.5 * p.kappa / (p.kappa + 2.0);
  const double sigma_w = r_sqrt3 * sqrt(fmax(qke, p.qke_min));
  const double weff = w - cpa * r_gravity * dTdt_rad;
  double nc_new;
  if (p.couple_aerosol) {
    nc_new = (ssw > 1.e-10 && pre > 300.E+2) ? fmax(f.CCN[at], p.c_ccn) : 0.0;
  } else if (p.nucl_twomey) {
    const double weff_max = weff + sigma_w;
    if ((weff > 1.E-8) && (ssw > 1.E-10) && pre > 300.E+2) {
      const double nc_new_max = coef_ccn * pow(weff_max, slope_ccn);
      nc_new = a_max * pow(nc_new_max, b_max);
    } else {
      nc_new = 0.0;
    }
  } else {
    nc_new = (ssw > 1.e-10 && pre > 300.E+2) ? fmin(p.c_ccn * pow(ssw, p.kappa), p.c_ccn_max) : 0.0;
  }
  const bool flag_nucleation = (nc_new > nc_uplim) ? false : (nc_new > eps);

  bool cond;
  double dnc_new;
  if (p.couple_aerosol) {
    cond = flag_nucleation && tem > p.tem_ccn_low;
    dnc_new = nc_new;
  } else if (p.nucl_twomey) {
    cond = flag_nucleation && tem > p.tem_ccn_low && nc_new > rhoq[NC];
    dnc_new = nc_new - rhoq[NC];
  } else {
    cond = tem > p.tem_ccn_low && nc_new > rhoq[NC];
    dnc_new = nc_new - rhoq[NC];
  }
  if (cond) {
    double dlcdt_max = (rhoq[QV] - esw / (p.Rvap * tem)) * rdt;
    dlcdt_max = fmax(dlcdt_max, 0.0);
    const double dncdt_max = dlcdt_max / xc_min;
    PQ[NCccn] = fmin(dncdt_max, dnc_new * rdt);
    PQ[LCccn] = fmin(dlcdt_max, xc_min * PQ[NCccn]);
  } else {
    PQ[NCccn] = 0.0;
    PQ[LCccn] = 0.0;
  }

  // ice nucleation; ssi_below(k) = ssi(k-1) (ssi(KS) at KS), z_below(k) = cz(k-1)
  double w_dssidz = 0.0;  // used only with inucl_w
  if (p.inucl_w) {
    double ssi_below = ssi;
    if (k != p.KS) {
      const double tem_b = fmax(f.TEMP[at - 1], tem_min);
      const double pv_b = (f.DENS[at - 1] * f.QTRC[at - 1 + n3 * (QV - 1)]) * p.Rvap * tem_b;
      ssi_below = (pv_b / psat_ice(p, tem_b) - 1.00);
    }
    const double dzh = f.CZ[at] - f.CZ[at - 1];
    w_dssidz = w * (ssi - ssi_below) / dzh;
  }
  const double dssidt_rad = -rhoq[QV] / (rho * qsi * qsi) * dqsidtem_rho * dTdt_rad;
  double dli_max = (rhoq[QV] - esi / (p.Rvap * tem)) * rdt;
  dli_max = fmax(dli_max, 0.0);
  const double dni_max = fmin(dli_max / p.xi_ccn, (p.in_max - rhoq[NI]) * rdt);
  const double wdssi = fmin(w_dssidz + dssidt_rad, 0.01);
  const double wssi = fmin(ssi, ssi_max);
  double PLIdep_total = 0.0, dTdt_dep = 0.0;  // vapor deposition onto ice and its heating
  double dssidt = 0.0;                         // rate of the ice supersaturation with so22_het
  if constexpr (kNucX) {
    PLIdep_total = dep_vapor_ice_wrk(p, rho, tem, qdry, esi, qsi, rhoq, vt1, vt2, dq, dt);
    dTdt_dep = (p.LHS0 + (p.CV_VAPOR - p.CV_ICE) * tem) * PLIdep_total / (rho * cva);
    if (p.so22_het) {  // Seiki and Ohno (2022)
      const double wtem = fmax(tem, tem_min);
      double dqsidtem_pre, dqsidpre_tem;
      dqs_dtem_dpre(p, psat_ice(p, wtem), lhs(p, wtem), wtem, pre, dqsidtem_pre, dqsidpre_tem);
      const double dssidt_mp = -PLIdep_total / (rho * qsi);
      const double dssidt_dyn =
          rhoq[QV] / (rho * qsi * qsi) * w * p.GRAV * (dqsidtem_pre / cpa + dqsidpre_tem * rho);
      dssidt = dssidt_mp + dssidt_rad + dssidt_dyn;
    }
  }
  if ((tem < 273.15) && (rhoq[NI] < p.in_max) && (wssi >= eps)) {
    double tmp = p.c_in * p.nm_M92 * exp(0.3 * p.bm_M92 * (wssi - 0.1));
    if (p.inucl_w && wdssi > eps) {
      tmp = p.bm_M92 * 0.3 * tmp * wdssi;
    } else if (kNucX && p.so22_het && dssidt > eps) {
      tmp = p.bm_M92 * 0.3 * tmp * dssidt;
    } else {
      tmp = fmax(tmp - rhoq[NI], 0.0) * rdt;
    }
    PQ[NIccn] = fmin(dni_max, tmp);
    PQ[LIccn] = fmin(dli_max, PQ[NIccn] * p.xi_ccn);
  } else {
    PQ[NIccn] = 0.0;
    PQ[LIccn] = 0.0;
  }
  if (kNucX && p.ice_hom) {
    nucleation_ice_hom(p, tem, pre, rho, qdry, rhoq[QV], cva, cpa, w, dTdt_rad, dTdt_dep, PLIdep_total, dt,
                       PQ[LIhom], PQ[NIhom]);
  } else {
    PQ[LIhom] = 0.0;
    PQ[NIhom] = 0.0;
  }
}

// freezing_water
__device__ __forceinline__ void freezing_water(const Params& p, double dt, const double* rhoq, const double* xq,
                                               double tem, double* PQ) {
  constexpr double temc_min = -65.0, a_het = 0.2, b_het = 0.65;
  const double rdt = 1.0 / dt;
  const double coef_m2_c = p.coef_m2[mQC - 1];
  const double coef_m2_r = p.coef_m2[mQR - 1];
  PQ[LChom] = 0.0;
  PQ[NChom] = 0.0;
  const double temc = fmax(tem - p.T00, temc_min);
  double Jhet = a_het * (exp(-b_het * temc) - 1.0);
  double Jhom;
  if (temc < -30.0) {
    const double temc2 = temc * temc;
    const double temc3 = temc * temc2;
    const double temc4 = temc2 * temc2;
    Jhom = pow(10.0, -243.40 - 14.75 * temc - 0.307 * temc2 - 0.00287 * temc3 - 0.0000102 * temc4) * 1.E+3;
  } else if (temc < 0.0) {
    Jhom = pow(10.0, -7.63 - 2.996 * (temc + 30.0)) * 1.E+3;
  } else {
    Jhom = 0.0;
    Jhet = 0.0;
  }
  const double Jh = (Jhet + Jhom) * dt;
  if (p.exp_limit) {
    double tmp = fmin(xq[mQC] * Jh, 1.E+3);
    PQ[LChet] = -rdt * rhoq[QC] * (1.0 - exp(-coef_m2_c * tmp));
    PQ[NChet] = -rdt * rhoq[NC] * (1.0 - exp(-tmp));
    tmp = fmin(xq[mQR] * Jh, 1.E+3);
    PQ[LRhet] = -rdt * rhoq[QR] * (1.0 - exp(-coef_m2_r * tmp));
    PQ[NRhet] = -rdt * rhoq[NR] * (1.0 - exp(-tmp));
  } else {
    PQ[LChet] = -rdt * rhoq[QC] * (1.0 - exp(-coef_m2_c * xq[mQC] * Jh));
    PQ[NChet] = -rdt * rhoq[NC] * (1.0 - exp(-xq[mQC] * Jh));
    PQ[LRhet] = -rdt * rhoq[QR] * (1.0 - exp(-coef_m2_r * xq[mQR] * Jh));
    PQ[NRhet] = -rdt * rhoq[NR] * (1.0 - exp(-xq[mQR] * Jh));
  }
}

// dep_vapor_melt_ice
__device__ __forceinline__ void dep_vapor_melt_ice(const Params& p, double rho, double tem, double qd,
                                                   const double* rhoq, double esw, double esi, const double* xq,
                                                   const double* vt1, const double* vt2, const double* dq,
                                                   double* PQ) {
  constexpr double r_14 = 1.0 / 1.4, r_15 = 1.0 / 1.5;
  constexpr double Re_max = 1.E+3, Re_min = 1.E-4;
  double temc = tem - p.T00;
  const double temc_lim = fmax(temc, -40.0);
  const double rho_lim = fmax(rho, rho_min);
  const double qv = rhoq[QV] / rho_lim;
  const double pre_lim = rho_lim * (qd * p.Rdry + qv * p.Rvap) * (temc_lim + p.T00);
  const double Dw = 0.211E-4 * (pow((temc_lim + p.T00) / p.T00, 1.94)) * (p.P00 / pre_lim);
  const double Kalfa = Ka0 + temc_lim * dKa_dT;
  const double mua = mua0 + temc_lim * dmua_dT;
  const double nua = mua / rho_lim;
  const double r_nua = 1.0 / nua;
  const double Gw = (p.LHV0 / Kalfa / tem) * (p.LHV0 / p.Rvap / tem - 1.0) + (p.Rvap * tem / Dw / esw);
  const double Gi = (p.LHS0 / Kalfa / tem) * (p.LHS0 / p.Rvap / tem - 1.0) + (p.Rvap * tem / Dw / esi);
  const double Gwr = 4.0 * p.PI / p.cap[mQR - 1] / Gw;
  const double Gii = 4.0 * p.PI / p.cap[mQI - 1] / Gi;
  const double Gis = 4.0 * p.PI / p.cap[mQS - 1] / Gi;
  const double Gig = 4.0 * p.PI / p.cap[mQG - 1] / Gi;
  const double Nsc_r3 = pow(nua / Dw, 0.33333333);
  const double Nrers_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt1[mQR] * dq[mQR] * r_nua)));
  const double Nreis_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt1[mQI] * dq[mQI] * r_nua)));
  const double Nress_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt1[mQS] * dq[mQS] * r_nua)));
  const double Nregs_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt1[mQG] * dq[mQG] * r_nua)));
  const double Nrerl_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt2[mQR] * dq[mQR] * r_nua)));
  const double Nreil_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt2[mQI] * dq[mQI] * r_nua)));
  const double Nresl_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt2[mQS] * dq[mQS] * r_nua)));
  const double Nregl_r2 = sqrt(fmax(Re_min, fmin(Re_max, vt2[mQG] * dq[mQG] * r_nua)));
  const double NscNrer_s = Nsc_r3 * Nrers_r2;
  const double NscNrer_l = Nsc_r3 * Nrerl_r2;
  const double NscNrei_s = Nsc_r3 * Nreis_r2;
  const double NscNrei_l = Nsc_r3 * Nreil_r2;
  const double NscNres_s = Nsc_r3 * Nress_r2;
  const double NscNres_l = Nsc_r3 * Nresl_r2;
  const double NscNreg_s = Nsc_r3 * Nregs_r2;
  const double NscNreg_l = Nsc_r3 * Nregl_r2;
  const double ventLR_s = p.ah_vent1[X2(mQR, 1)] + p.bh_vent1[X2(mQR, 1)] * NscNrer_s;
  const double ventLR_l = p.ah_vent1[X2(mQR, 2)] + p.bh_vent1[X2(mQR, 2)] * NscNrer_l;
  const double ventNI_s = p.ah_vent0[X2(mQI, 1)] + p.bh_vent0[X2(mQI, 1)] * NscNrei_s;
  const double ventNI_l = p.ah_vent0[X2(mQI, 2)] + p.bh_vent0[X2(mQI, 2)] * NscNrei_l;
  const double ventLI_s = p.ah_vent1[X2(mQI, 1)] + p.bh_vent1[X2(mQI, 1)] * NscNrei_s;
  const double ventLI_l = p.ah_vent1[X2(mQI, 2)] + p.bh_vent1[X2(mQI, 2)] * NscNrei_l;
  const double ventNS_s = p.ah_vent0[X2(mQS, 1)] + p.bh_vent0[X2(mQS, 1)] * NscNres_s;
  const double ventNS_l = p.ah_vent0[X2(mQS, 2)] + p.bh_vent0[X2(mQS, 2)] * NscNres_l;
  const double ventLS_s = p.ah_vent1[X2(mQS, 1)] + p.bh_vent1[X2(mQS, 1)] * NscNres_s;
  const double ventLS_l = p.ah_vent1[X2(mQS, 2)] + p.bh_vent1[X2(mQS, 2)] * NscNres_l;
  const double ventNG_s = p.ah_vent0[X2(mQG, 1)] + p.bh_vent0[X2(mQG, 1)] * NscNreg_s;
  const double ventNG_l = p.ah_vent0[X2(mQG, 2)] + p.bh_vent0[X2(mQG, 2)] * NscNreg_l;
  const double ventLG_s = p.ah_vent1[X2(mQG, 1)] + p.bh_vent1[X2(mQG, 1)] * NscNreg_s;
  const double ventLG_l = p.ah_vent1[X2(mQG, 2)] + p.bh_vent1[X2(mQG, 2)] * NscNreg_l;
  const double wtr = (fmin(fmax(NscNrer_s * r_14, 0.5), 2.0) - 0.5) * r_15;
  const double wti = (fmin(fmax(NscNrei_s, 0.5), 2.0) - 0.5) * r_15;
  const double wts = (fmin(fmax(NscNres_s * r_14, 0.5), 2.0) - 0.5) * r_15;
  const double wtg = (fmin(fmax(NscNreg_s * r_14, 0.5), 2.0) - 0.5) * r_15;
  const double ventNI = (1.0 - wti) * ventNI_s + wti * ventNI_l;
  const double ventNS = (1.0 - wts) * ventNS_s + wts * ventNS_l;
  const double ventNG = (1.0 - wtg) * ventNG_s + wtg * ventNG_l;
  const double ventLR = (1.0 - wtr) * ventLR_s + wtr * ventLR_l;
  const double ventLI = (1.0 - wti) * ventLI_s + wti * ventLI_l;
  const double ventLS = (1.0 - wts) * ventLS_s + wts * ventLS_l;
  const double ventLG = (1.0 - wtg) * ventLG_s + wtg * ventLG_l;
  PQ[LCdep] = Gwr * rhoq[NC] * dq[mQC] * p.coef_deplc;
  PQ[LRdep] = Gwr * rhoq[NR] * dq[mQR] * ventLR;
  PQ[LIdep] = Gii * rhoq[NI] * dq[mQI] * ventLI;
  PQ[LSdep] = Gis * rhoq[NS] * dq[mQS] * ventLS;
  PQ[LGdep] = Gig * rhoq[NG] * dq[mQG] * ventLG;
  PQ[NRdep] = PQ[LRdep] / xq[mQR];
  PQ[NIdep] = 0.0;
  PQ[NSdep] = PQ[LSdep] / xq[mQS];
  PQ[NGdep] = PQ[LGdep] / xq[mQG];

  temc = tem - p.T00;
  const double Dt = Kalfa / (p.CPvap * rho_0);
  const double Gm = 2.0 * p.PI / p.EMELT *
                    ((Kalfa * Dt / Dw) * (temc) + (Dw * p.LHS0 / p.Rvap) * (esi / tem - p.PSAT0 / p.T00));
  const double sw = (fsign(0.5, temc) + 0.5) * (fsign(0.5, Gm - p.SMALL) + 0.5);
  PQ[LImlt] = -Gm * rhoq[QI] * dq[mQI] * ventLI / xq[mQI] * sw;
  PQ[NImlt] = -Gm * rhoq[NI] * dq[mQI] * ventNI / xq[mQI] * sw;
  PQ[LSmlt] = -Gm * rhoq[QS] * dq[mQS] * ventLS / xq[mQS] * sw;
  PQ[NSmlt] = -Gm * rhoq[NS] * dq[mQS] * ventNS / xq[mQS] * sw;
  PQ[LGmlt] = -Gm * rhoq[QG] * dq[mQG] * ventLG / xq[mQG] * sw;
  PQ[NGmlt] = -Gm * rhoq[NG] * dq[mQG] * ventNG / xq[mQG] * sw;
}

// update_by_phase_change: tendencies rq_t (RHOQ_t), rhoe_t, cptot_t, cvtot_t and qc_evaporate
__device__ __forceinline__ void update_by_phase_change(const Params& p, double dt, double cz, double w,
                                                       double rho, double qdry, double esw, double esi,
                                                       const double* rhoq, double pre, double tem, double cpa,
                                                       double cva, double* PQ, double* rq_t, double& rhoe_t,
                                                       double& cptot_t, double& cvtot_t, double& qc_evaporate) {
  constexpr double r_tau100day = 1.E-7;
  constexpr double eps = 1.E-30;
  const double dTdt_rad = 0.0;  // dTdt_equiv_d of mp_sn14
  const double r_dt = 1.0 / dt;
  const double r_xc_ccn = 1.0 / p.xc_ccn;
  if (p.fix_taucnd_c) {
    const double fac_cndc_wrk = pow(p.fac_cndc, 1.0 - p.b_m[mQC - 1]);
    PQ[LCdep] = PQ[LCdep] * fac_cndc_wrk;
  }
  const double wtem = fmax(tem, tem_min);
  const double psw = psat_liq(p, wtem);
  const double psi = psat_ice(p, wtem);
  double qsw = qsat_pres(p, psw, pre, qdry);
  double qsi = qsat_pres(p, psi, pre, qdry);
  double dqswdtem_rho = dqs_dtem_dens(p, psw, lhv(p, wtem), rho, wtem);
  double dqsidtem_rho = dqs_dtem_dens(p, psi, lhs(p, wtem), rho, wtem);
  double dqswdtem_pre, dqswdpre_tem, dqsidtem_pre, dqsidpre_tem;
  dqs_dtem_dpre(p, psw, lhv(p, wtem), wtem, pre, dqswdtem_pre, dqswdpre_tem);
  dqs_dtem_dpre(p, psi, lhs(p, wtem), wtem, pre, dqsidtem_pre, dqsidpre_tem);
  const double w2 = (cz <= 25000.0) ? w : 0.0;
  if (pre < esw + 1.E-10) {
    qsw = 1.0;
    dqswdtem_rho = 0.0;
    dqswdtem_pre = 0.0;
    dqswdpre_tem = 0.0;
  }
  if (pre < esi + 1.E-10) {
    qsi = 1.0;
    dqsidtem_rho = 0.0;
    dqsidtem_pre = 0.0;
    dqsidpre_tem = 0.0;
  }

  const double r_rvaptem = 1.0 / (p.Rvap * wtem);
  double lvsw = esw * r_rvaptem;
  double lvsi = esi * r_rvaptem;
  {
    const double pv = rhoq[QV] * p.Rvap * tem;
    const double r_esw = 1.0 / esw;
    const double r_esi = 1.0 / esi;
    const double ssw = fmin(p.MP_ssw_lim, (pv * r_esw - 1.0));
    const double ssi = pv * r_esi - 1.0;
    const double r_lvsw = 1.0 / lvsw;
    const double r_lvsi = 1.0 / lvsi;
    const double r_taucnd_c = PQ[LCdep] * r_lvsw;
    const double r_taucnd_r = PQ[LRdep] * r_lvsw;
    const double r_taudep_i = PQ[LIdep] * r_lvsi;
    const double r_taudep_s = PQ[LSdep] * r_lvsi;
    const double r_taudep_g = PQ[LGdep] * r_lvsi;
    const double r_cva = 1.0 / cva;
    const double r_cpa = 1.0 / cpa;
    const double aliqliq = 1.0 + r_cva * (p.LHV00 + (p.CVvap - p.CL) * tem) * dqswdtem_rho;
    const double asolliq = 1.0 + r_cva * (p.LHV00 + p.LHF00 + (p.CVvap - p.CI) * tem) * dqswdtem_rho;
    const double aliqsol = 1.0 + r_cva * (p.LHV00 + (p.CVvap - p.CL) * tem) * dqsidtem_rho;
    const double asolsol = 1.0 + r_cva * (p.LHV00 + p.LHF00 + (p.CVvap - p.CI) * tem) * dqsidtem_rho;
    const double Pdynliq = w2 * p.GRAV * (r_cpa * dqswdtem_pre + rho * dqswdpre_tem);
    const double Pdynsol = w2 * p.GRAV * (r_cpa * dqsidtem_pre + rho * dqsidpre_tem);
    const double Pradliq = -dTdt_rad * dqswdtem_rho;
    const double Pradsol = -dTdt_rad * dqsidtem_rho;
    const double ssw_o = ssw;
    const double ssi_o = ssi;
    const double r_taucnd = +aliqliq * (r_taucnd_c + r_taucnd_r) + asolliq * (r_taudep_i + r_taudep_s + r_taudep_g);
    const double r_taudep = +aliqsol * (r_taucnd_c + r_taucnd_r) + asolsol * (r_taudep_i + r_taudep_s + r_taudep_g);
    if (r_taucnd < r_tau100day) {
      const double uplim_cnd = fmax(rho * ssw_o * qsw * r_dt, 0.0);
      const double lowlim_cnd = fmin(rho * ssw_o * qsw * r_dt, 0.0);
      PQ[LCdep] = fmax(lowlim_cnd, fmin(uplim_cnd, PQ[LCdep] * ssw_o));
      PQ[LRdep] = fmax(lowlim_cnd, fmin(uplim_cnd, PQ[LRdep] * ssw_o));
      PQ[NRdep] = fmin(0.0, PQ[NRdep] * ssw_o);
    } else {
      const double Acnd = Pdynliq + Pradliq - (r_taudep_i + r_taudep_s + r_taudep_g) * (qsw - qsi);
      const double taucnd = 1.0 / r_taucnd;
      const double coef_a_cnd = rho * Acnd * taucnd;
      const double coef_b_cnd = rho * taucnd * r_dt * (ssw_o * qsw - Acnd * taucnd) * (exp(-dt * r_taucnd) - 1.0);
      PQ[LCdep] = coef_a_cnd * r_taucnd_c - coef_b_cnd * r_taucnd_c;
      const double PLR2NR = PQ[NRdep] / (PQ[LRdep] + 1.E-30);
      PQ[LRdep] = coef_a_cnd * r_taucnd_r - coef_b_cnd * r_taucnd_r;
      PQ[NRdep] = fmin(0.0, PQ[LRdep] * PLR2NR);
    }
    if (r_taudep < r_tau100day) {
      const double uplim_dep = fmax(rho * ssi_o * qsi * r_dt, 0.0);
      const double lowlim_dep = fmin(rho * ssi_o * qsi * r_dt, 0.0);
      PQ[LIdep] = fmax(lowlim_dep, fmin(uplim_dep, PQ[LIdep] * ssi_o));
      PQ[LSdep] = fmax(lowlim_dep, fmin(uplim_dep, PQ[LSdep] * ssi_o));
      PQ[LGdep] = fmax(lowlim_dep, fmin(uplim_dep, PQ[LGdep] * ssi_o));
      PQ[NIdep] = fmin(0.0, PQ[NIdep] * ssi_o);
      PQ[NSdep] = fmin(0.0, PQ[NSdep] * ssi_o);
      PQ[NGdep] = fmin(0.0, PQ[NGdep] * ssi_o);
    } else {
      const double Adep = Pdynsol + Pradsol + (r_taucnd_c + r_taucnd_r) * (qsw - qsi);
      const double taudep = 1.0 / r_taudep;
      const double coef_a_dep = rho * Adep * taudep;
      const double coef_b_dep = rho * taudep * r_dt * (ssi_o * qsi - Adep * taudep) * (exp(-dt * r_taudep) - 1.0);
      const double PLI2NI = PQ[NIdep] / fmax(PQ[LIdep], 1.E-30);
      const double PLS2NS = PQ[NSdep] / fmax(PQ[LSdep], 1.E-30);
      const double PLG2NG = PQ[NGdep] / fmax(PQ[LGdep], 1.E-30);
      PQ[LIdep] = coef_a_dep * r_taudep_i - coef_b_dep * r_taudep_i;
      PQ[LSdep] = coef_a_dep * r_taudep_s - coef_b_dep * r_taudep_s;
      PQ[LGdep] = coef_a_dep * r_taudep_g - coef_b_dep * r_taudep_g;
      PQ[NIdep] = fmin(0.0, PQ[LIdep] * PLI2NI);
      PQ[NSdep] = fmin(0.0, PQ[LSdep] * PLS2NS);
      PQ[NGdep] = fmin(0.0, PQ[LGdep] * PLG2NG);
    }
  }

  // condensation/evaporation
  double sw = 0.5 - fsign(0.5, PQ[LCdep] + eps);
  const double PNCdep = fmin(0.0, ((rhoq[QC] + PQ[LCdep] * dt) * r_xc_ccn - rhoq[NC]) * r_dt) * sw;
  lvsw = esw * r_rvaptem;
  const double dlvsw = rhoq[QV] - lvsw;
  const double dcnd = dt * (PQ[LCdep] + PQ[LRdep]);
  sw = (fsign(0.5, dcnd) + fsign(0.5, dlvsw)) * (0.5 + fsign(0.5, fabs(dcnd) - eps));
  const double fac1 = fmin(dlvsw * sw, dcnd * sw) * sw / (fabs(sw) - 1.0 + dcnd) + 1.0 - fabs(sw);
  double dep_dqc = fmax(dt * PQ[LCdep] * fac1, -rhoq[QC] - 1e30 * (sw + 1.0)) * fabs(sw);
  double dep_dqr = fmax(dt * PQ[LRdep] * fac1, -rhoq[QR] - 1e30 * (sw + 1.0)) * fabs(sw);
  double dep_dnc = fmax(dt * PNCdep * fac1, -rhoq[NC]);
  double dep_dnr = fmax(dt * PQ[NRdep] * fac1, -rhoq[NR]);
  qc_evaporate = -dep_dnc;

  // deposition/sublimation
  lvsi = esi * r_rvaptem;
  const double ddep = dt * (PQ[LIdep] + PQ[LSdep] + PQ[LGdep]);
  const double dlvsi = rhoq[QV] - lvsi;
  sw = (fsign(0.5, ddep) + fsign(0.5, dlvsi)) * (0.5 + fsign(0.5, fabs(ddep) - eps));
  const double fac2 = fmin(dlvsi * sw, ddep * sw) * sw / (fabs(sw) - 1.0 + ddep) + 1.0 - fabs(sw);
  double dep_dqi = fmax(dt * PQ[LIdep] * (1.0 - fabs(sw) + fac2 * fabs(sw)), -rhoq[QI] - 1e30 * (sw + 1.0));
  double dep_dqs = fmax(dt * PQ[LSdep] * (1.0 - fabs(sw) + fac2 * fabs(sw)), -rhoq[QS] - 1e30 * (sw + 1.0));
  double dep_dqg = fmax(dt * PQ[LGdep] * (1.0 - fabs(sw) + fac2 * fabs(sw)), -rhoq[QG] - 1e30 * (sw + 1.0));
  double dep_dni = fmax(dt * PQ[NIdep] * fac2, -rhoq[NI]);
  double dep_dns = fmax(dt * PQ[NSdep] * fac2, -rhoq[NS]);
  double dep_dng = fmax(dt * PQ[NGdep] * fac2, -rhoq[NG]);

  // freezing of cloud water
  const double frz_dqc = fmax(dt * (PQ[LChom] + PQ[LChet]), -rhoq[QC] - dep_dqc);
  const double frz_dnc = fmax(dt * (PQ[NChom] + PQ[NChet]), -rhoq[NC] - dep_dnc);
  double drhoqc = frz_dqc;
  double drhonc = frz_dnc;
  double drhoqi = -frz_dqc;
  double drhoni = -frz_dnc;
  const double fac3 = (frz_dqc - eps) / (dt * (PQ[LChom] + PQ[LChet]) - eps);
  const double fac4 = (frz_dnc - eps) / (dt * (PQ[NChom] + PQ[NChet]) - eps);
  PQ[LChom] = fac3 * PQ[LChom];
  PQ[LChet] = fac3 * PQ[LChet];
  PQ[NChom] = fac4 * PQ[NChom];
  PQ[NChet] = fac4 * PQ[NChet];

  // melting
  const double mlt_dqi = fmax(dt * PQ[LImlt], -rhoq[QI] - dep_dqi);
  const double mlt_dni = fmax(dt * PQ[NImlt], -rhoq[NI] - dep_dni);
  const double mlt_dqs = fmax(dt * PQ[LSmlt], -rhoq[QS] - dep_dqs);
  const double mlt_dns = fmax(dt * PQ[NSmlt], -rhoq[NS] - dep_dns);
  const double mlt_dqg = fmax(dt * PQ[LGmlt], -rhoq[QG] - dep_dqg);
  const double mlt_dng = fmax(dt * PQ[NGmlt], -rhoq[NG] - dep_dng);
  const double xi = fmin(xi_max, fmax(xi_min, rhoq[QI] / (rhoq[NI] + ni_min)));
  sw = 0.5 + fsign(0.5, xi - x_sep);
  drhoqc = drhoqc - mlt_dqi * (1.0 - sw);
  drhonc = drhonc - mlt_dni * (1.0 - sw);
  double drhoqr = -mlt_dqi * sw - mlt_dqs - mlt_dqg;
  double drhonr = -mlt_dni * sw - mlt_dns - mlt_dng;
  drhoqi = drhoqi + mlt_dqi;
  drhoni = drhoni + mlt_dni;
  double drhoqs = mlt_dqs;
  double drhons = mlt_dns;
  double drhoqg = mlt_dqg;
  double drhong = mlt_dng;

  // freezing of rain
  const double frz_dqr = fmax(dt * (PQ[LRhet]), fmin(0.0, -rhoq[QR] - dep_dqr));
  const double frz_dnr = fmax(dt * (PQ[NRhet]), fmin(0.0, -rhoq[NR] - dep_dnr));
  drhoqr = drhoqr + frz_dqr;
  drhonr = drhonr + frz_dnr;
  drhoqg = drhoqg - frz_dqr;
  drhong = drhong - frz_dnr;
  const double fac5 = (frz_dqr - eps) / (dt * PQ[LRhet] - eps);
  PQ[LRhet] = fac5 * PQ[LRhet];
  const double fac6 = (frz_dnr - eps) / (dt * PQ[NRhet] - eps);
  PQ[NRhet] = fac6 * PQ[NRhet];

  // limiter of the vapor
  double dep_qv = -(dep_dqc + dep_dqr + dep_dqi + dep_dqs + dep_dqg);
  sw = 0.5 - fsign(0.5, fabs(dep_qv) - eps);
  double fact = (fmax(rhoq[QV] + dep_qv * dt, 0.0) - rhoq[QV]) / dt / (dep_qv + sw) * (1.0 - sw) + 1.0 * sw;
  fact = fmin(1.0, fmax(0.0, fact));
  dep_qv = dep_qv * fact;
  dep_dqc = dep_dqc * fact;
  dep_dnc = dep_dnc * fact;
  dep_dqr = dep_dqr * fact;
  dep_dnr = dep_dnr * fact;
  dep_dqi = dep_dqi * fact;
  dep_dni = dep_dni * fact;
  dep_dqs = dep_dqs * fact;
  dep_dns = dep_dns * fact;
  dep_dqg = dep_dqg * fact;
  dep_dng = dep_dng * fact;
  const double drhoqv = dep_qv;
  drhoqc = drhoqc + dep_dqc;
  drhonc = drhonc + dep_dnc;
  drhoqr = drhoqr + dep_dqr;
  drhonr = drhonr + dep_dnr;
  drhoqi = drhoqi + dep_dqi;
  drhoni = drhoni + dep_dni;
  drhoqs = drhoqs + dep_dqs;
  drhons = drhons + dep_dns;
  drhoqg = drhoqg + dep_dqg;
  drhong = drhong + dep_dng;

  rq_t[QV] = drhoqv / dt;
  rq_t[QC] = drhoqc / dt;
  rq_t[NC] = drhonc / dt;
  rq_t[QR] = drhoqr / dt;
  rq_t[NR] = drhonr / dt;
  rq_t[QI] = drhoqi / dt;
  rq_t[NI] = drhoni / dt;
  rq_t[QS] = drhoqs / dt;
  rq_t[NS] = drhons / dt;
  rq_t[QG] = drhoqg / dt;
  rq_t[NG] = drhong / dt;
  rhoe_t = (-p.LHV00 * drhoqv + p.LHF00 * (drhoqi + drhoqs + drhoqg)) / dt;
  const double rrho = 1.0 / rho;
  const double dqv = rrho * drhoqv;
  const double dql = rrho * (drhoqc + drhoqr);
  const double dqi = rrho * (drhoqi + drhoqs + drhoqg);
  const double dcv = p.CV_VAPOR * dqv + p.CV_WATER * dql + p.CV_ICE * dqi;
  const double dcp = p.CP_VAPOR * dqv + p.CP_WATER * dql + p.CP_ICE * dqi;
  cvtot_t = dcv / dt;
  cptot_t = dcp / dt;
}

// aut_acc_slc_brk
__device__ __forceinline__ void aut_acc_slc_brk(const Params& p, const double* rhoq, const double* xq,
                                                const double* dq, double rho, double* PQ) {
  constexpr double kcc = 4.44E+9, tau_min = 1.E-20, rx_sep = 1.0 / x_sep, kcr = 5.8, thr_acc = 5.E-5;
  constexpr double krr = 4.33, kbr = 1000., kapbr = 2.3E+3, dr_min = 0.35E-3;
  const double nuc = p.nu[mQC - 1];
  const double coef_nuc0 = (nuc + 2.0) / (nuc + 1.0);
  const double coef_nuc1 = (nuc + 2.0) * (nuc + 4.0) / (nuc + 1.0) / (nuc + 1.0);
  const double coef_aut0 = -kcc * coef_nuc0;
  const double coef_aut1 = -kcc / x_sep / 20. * coef_nuc1;
  const double lwc = rhoq[QR] + rhoq[QC];
  double tau;
  if (lwc > xc_min) {
    tau = fmax(tau_min, rhoq[QR] / lwc);
  } else {
    tau = tau_min;
  }
  const double rho_fac = sqrt(rho_0 / fmax(rho, rho_min));
  const double tau07 = pow(tau, 0.7);
  const double om = 1.0 - tau07;
  const double psi_aut = 400. * tau07 * (om * om * om);
  PQ[NCaut] = coef_aut0 * rhoq[QC] * rhoq[QC] * rho_fac * rho_fac;
  PQ[LCaut] = coef_aut1 * lwc * lwc * xq[mQC] * xq[mQC] * ((1.0 - tau) * (1.0 - tau) + psi_aut) * rho_fac * rho_fac;
  PQ[NRaut] = -rx_sep * PQ[LCaut];
  const double ra = tau / (tau + thr_acc);
  const double ra2 = ra * ra;
  const double psi_acc = ra2 * ra2;
  PQ[LCacc] = -kcr * rhoq[QC] * rhoq[QR] * rho_fac * psi_acc;
  PQ[NCacc] = -kcr * rhoq[NC] * rhoq[QR] * rho_fac * psi_acc;
  PQ[NRslc] = -krr * rhoq[NR] * rhoq[QR] * rho_fac;
  const double ddr = fmin(1.E-3, dq[mQR] - dr_eq);
  double psi_brk;
  if (dq[mQR] < dr_min) {
    psi_brk = -1.0;
  } else if (dq[mQR] <= dr_eq) {
    psi_brk = kbr * ddr;
  } else {
    psi_brk = exp(kapbr * ddr) - 1.0;
  }
  PQ[NRbrk] = -(psi_brk + 1.0) * PQ[NRslc];
}

// enhanced melting by the collection of liquid water (end of mixed_phase_collection and
// mixed_phase_collection_bin; tem: temperature limited below by tem_min)
__device__ __forceinline__ void enhanced_melting(const Params& p, double tem, const double* xq, const double* Pac,
                                                 double* PQ) {
  const double temc_p = fmax(tem - p.T00, 0.0);
  const double coef_emelt = p.CL / p.LHF0 * temc_p;
  PQ[LGacm] = coef_emelt * Pac[LGacLC2LG];
  PQ[NGacm] = PQ[LGacm] / xq[mQG];
  PQ[LGarm] = coef_emelt * Pac[LRacLG2LG];
  PQ[NGarm] = PQ[LGarm] / xq[mQG];
  PQ[LSacm] = coef_emelt * (Pac[LSacLC2LS]);
  PQ[NSacm] = PQ[LSacm] / xq[mQS];
  PQ[LSarm] = coef_emelt * (Pac[LRacLS2LG_R] + Pac[LRacLS2LG_S]);
  PQ[NSarm] = PQ[LSarm] / xq[mQG];
  PQ[LIacm] = coef_emelt * Pac[LIacLC2LI];
  PQ[NIacm] = PQ[LIacm] / xq[mQI];
  PQ[LIarm] = coef_emelt * (Pac[LRacLI2LG_R] + Pac[LRacLI2LG_I]);
  PQ[NIarm] = PQ[LIarm] / xq[mQG];
}

// mixed_phase_collection (wtem: temperature)
__device__ __forceinline__ void mixed_phase_collection(const Params& p, double wtem, const double* rhoq,
                                                       const double* xq, const double* dq, const double* vt2,
                                                       double* PQ, double* Pac) {
  constexpr double a_dec = 0.883, b_dec = 0.093, c_dec = 0.00348, d_dec = 4.5185E-5;
#define D0(a) p.delta_b0[(a) - 1]
#define D1(a) p.delta_b1[(a) - 1]
#define DA0(a, b) p.delta_ab0[XX(a, b)]
#define DA1(a, b) p.delta_ab1[XX(a, b)]
#define T0(a) p.theta_b0[(a) - 1]
#define T1(a) p.theta_b1[(a) - 1]
#define TA0(a, b) p.theta_ab0[XX(a, b)]
#define TA1(a, b) p.theta_ab1[XX(a, b)]
  const double PI = p.PI;
  const double tem = fmax(wtem, tem_min);
  const double esi = psat_ice(p, tem);
  double E_stick;
  if (p.stick_KS96) {
    const double temc = tem - p.T00;
    const double temc2 = temc * temc;
    const double temc3 = temc2 * temc;
    const double E_dec = fmax(0.0, a_dec + b_dec * temc + c_dec * temc2 + d_dec * temc3);
    const double esi_rat = rhoq[QV] * p.Rvap * tem / esi;
    E_stick = fmin(1.0, E_dec * esi_rat);
  } else if (p.stick_CO86) {
    const double temc = fmin(tem - p.T00, 0.0);
    const double w1 = 0.035 * temc - 0.7;
    E_stick = pow(10., w1);
  } else {
    const double temc_m = fmin(tem - p.T00, 0.0);
    E_stick = exp(0.09 * temc_m);
  }
  const double ave_dc = p.coef_d[mQC - 1] * pow(xq[mQC], p.b_m[mQC - 1]);
  const double E_c = fmax(0.0, fmin(1.0, (ave_dc - p.dc0) / (p.dc1 - p.dc0)));
  const double dcdc = dq[mQC] * dq[mQC];
  const double drdr = dq[mQR] * dq[mQR];
  const double didi = dq[mQI] * dq[mQI];
  const double dsds = dq[mQS] * dq[mQS];
  const double dgdg = dq[mQG] * dq[mQG];
  const double drdi = dq[mQR] * dq[mQI];
  const double drds = dq[mQR] * dq[mQS];
  const double vcvc = vt2[mQC] * vt2[mQC];
  const double vrvr = vt2[mQR] * vt2[mQR];
  const double vivi = vt2[mQI] * vt2[mQI];
  const double vsvs = vt2[mQS] * vt2[mQS];
  const double vgvg = vt2[mQG] * vt2[mQG];
  const double vrvi = vt2[mQR] * vt2[mQI];
  const double vrvs = vt2[mQR] * vt2[mQS];
  const double ave_di = p.coef_d[mQI - 1] * pow(xq[mQI], p.b_m[mQI - 1]);
  const double ave_ds = p.coef_d[mQS - 1] * pow(xq[mQS], p.b_m[mQS - 1]);
  double sw;
  {  // cloud ice - cloud water
    const double dcdi = dq[mQC] * dq[mQI];
    const double vcvi = vt2[mQC] * vt2[mQI];
    sw = 0.5 - fsign(0.5, p.di0 - ave_di);
    const double E_i = p.E_im * sw;
    const double E_ic = E_i * E_c;
    const double coef_acc_LCI = coll(D1(mQC), DA1(mQI, mQC), D0(mQI), dcdc, dcdi, didi, T1(mQC), TA1(mQI, mQC),
                                     T0(mQI), vcvc, vcvi, vivi, p.sigma_i, p.sigma_c);
    const double coef_acc_NCI = coll(D0(mQC), DA0(mQI, mQC), D0(mQI), dcdc, dcdi, didi, T0(mQC), TA0(mQI, mQC),
                                     T0(mQI), vcvc, vcvi, vivi, p.sigma_i, p.sigma_c);
    Pac[LIacLC2LI] = -0.25 * PI * E_ic * rhoq[NI] * rhoq[QC] * coef_acc_LCI;
    Pac[NIacNC2NI] = -0.25 * PI * E_ic * rhoq[NI] * rhoq[NC] * coef_acc_NCI;
  }
  {  // snow - cloud water
    const double dcds = dq[mQC] * dq[mQS];
    const double vcvs = vt2[mQC] * vt2[mQS];
    sw = 0.5 - fsign(0.5, p.ds0 - ave_ds);
    const double E_s = p.E_sm * sw;
    const double E_sc = E_s * E_c;
    const double coef_acc_LCS = coll(D1(mQC), DA1(mQS, mQC), D0(mQS), dcdc, dcds, dsds, T1(mQC), TA1(mQS, mQC),
                                     T0(mQS), vcvc, vcvs, vsvs, p.sigma_s, p.sigma_c);
    const double coef_acc_NCS = coll(D0(mQC), DA0(mQS, mQC), D0(mQS), dcdc, dcds, dsds, T0(mQC), TA0(mQS, mQC),
                                     T0(mQS), vcvc, vcvs, vsvs, p.sigma_s, p.sigma_c);
    Pac[LSacLC2LS] = -0.25 * PI * E_sc * rhoq[NS] * rhoq[QC] * coef_acc_LCS;
    Pac[NSacNC2NS] = -0.25 * PI * E_sc * rhoq[NS] * rhoq[NC] * coef_acc_NCS;
  }
  {  // graupel - cloud water
    const double dcdg = dq[mQC] * dq[mQG];
    const double vcvg = vt2[mQC] * vt2[mQG];
    const double ave_dg = p.coef_d[mQG - 1] * pow(xq[mQG], p.b_m[mQG - 1]);
    sw = 0.5 - fsign(0.5, p.dg0 - ave_dg);
    const double E_g = p.E_gm * sw;
    const double E_gc = E_g * E_c;
    const double coef_acc_LCG = coll(D1(mQC), DA1(mQG, mQC), D0(mQG), dcdc, dcdg, dgdg, T1(mQC), TA1(mQG, mQC),
                                     T0(mQG), vcvc, vcvg, vgvg, p.sigma_g, p.sigma_c);
    const double coef_acc_NCG = coll(D0(mQC), DA0(mQG, mQC), D0(mQG), dcdc, dcdg, dgdg, T0(mQC), TA0(mQG, mQC),
                                     T0(mQG), vcvc, vcvg, vgvg, p.sigma_g, p.sigma_c);
    Pac[LGacLC2LG] = -0.25 * PI * E_gc * rhoq[NG] * rhoq[QC] * coef_acc_LCG;
    Pac[NGacNC2NG] = -0.25 * PI * E_gc * rhoq[NG] * rhoq[NC] * coef_acc_NCG;
  }
  {  // snow - graupel
    const double dsdg = dq[mQS] * dq[mQG];
    const double vsvg = vt2[mQS] * vt2[mQG];
    const double coef_acc_LSG = coll(D1(mQS), DA1(mQG, mQS), D0(mQG), dsds, dsdg, dgdg, T1(mQS), TA1(mQG, mQS),
                                     T0(mQG), vsvs, vsvg, vgvg, p.sigma_g, p.sigma_s);
    const double coef_acc_NSG = coll(D0(mQS), DA0(mQG, mQS), D0(mQG), dsds, dsdg, dgdg, T0(mQS), TA0(mQG, mQS),
                                     T0(mQG), vsvs, vsvg, vgvg, p.sigma_g, p.sigma_s);
    Pac[LGacLS2LG] = -0.25 * PI * E_stick * p.E_gs * rhoq[NG] * rhoq[QS] * coef_acc_LSG;
    Pac[NGacNS2NG] = -0.25 * PI * E_stick * p.E_gs * rhoq[NG] * rhoq[NS] * coef_acc_NSG;
  }
  {  // cloud ice - snow
    const double dids = dq[mQI] * dq[mQS];
    const double vivs = vt2[mQI] * vt2[mQS];
    const double coef_acc_LIS = coll(D1(mQI), DA1(mQS, mQI), D0(mQS), didi, dids, dsds, T1(mQI), TA1(mQS, mQI),
                                     T0(mQS), vivi, vivs, vsvs, p.sigma_i, p.sigma_s);
    const double coef_acc_NIS = coll(D0(mQI), DA0(mQS, mQI), D0(mQS), didi, dids, dsds, T0(mQI), TA0(mQS, mQI),
                                     T0(mQS), vivi, vivs, vsvs, p.sigma_i, p.sigma_s);
    Pac[LIacLS2LS] = -0.25 * PI * E_stick * p.E_si * rhoq[NS] * rhoq[QI] * coef_acc_LIS;
    Pac[NIacNS2NS] = -0.25 * PI * E_stick * p.E_si * rhoq[NS] * rhoq[NI] * coef_acc_NIS;
  }
  {  // rain - graupel
    const double drdg = dq[mQR] * dq[mQG];
    const double vrvg = vt2[mQR] * vt2[mQG];
    sw = fsign(0.5, p.T00 - tem) + 0.5;
    const double coef_acc_LRG =
        ((D1(mQR) * drdr + DA1(mQG, mQR) * drdg + D0(mQG) * dgdg) * sw +
         (D1(mQG) * dgdg + DA1(mQR, mQG) * drdg + D0(mQR) * drdr) * (1.0 - sw)) *
        sqrt((T1(mQR) * vrvr - TA1(mQG, mQR) * vrvg + T0(mQG) * vgvg) * sw +
             (T1(mQG) * vgvg - TA1(mQR, mQG) * vrvg + T0(mQR) * vrvr) * (1.0 - sw) + p.sigma_r + p.sigma_g);
    Pac[LRacLG2LG] = -0.25 * PI * p.E_gr * coef_acc_LRG *
                     (rhoq[NG] * rhoq[QR] * sw + rhoq[NR] * rhoq[QG] * (1.0 - sw));
    const double coef_acc_NRG = coll(D0(mQR), DA0(mQG, mQR), D0(mQG), drdr, drdg, dgdg, T0(mQR), TA0(mQG, mQR),
                                     T0(mQG), vrvr, vrvg, vgvg, p.sigma_r, p.sigma_g);
    Pac[NRacNG2NG] = -0.25 * PI * p.E_gr * rhoq[NG] * rhoq[NR] * coef_acc_NRG;
  }
  {  // rain - cloud ice (to ice)
    const double coef_acc_LRI_I = coll(D1(mQI), DA1(mQR, mQI), D0(mQR), didi, drdi, drdr, T1(mQI),
                                       TA1(mQR, mQI), T0(mQR), vivi, vrvi, vrvr, p.sigma_r, p.sigma_i);
    const double coef_acc_NRI_I = coll(D0(mQI), DA0(mQR, mQI), D0(mQR), didi, drdi, drdr, T0(mQI),
                                       TA0(mQR, mQI), T0(mQR), vivi, vrvi, vrvr, p.sigma_r, p.sigma_i);
    Pac[LRacLI2LG_I] = -0.25 * PI * p.E_ir * rhoq[NR] * rhoq[QI] * coef_acc_LRI_I;
    Pac[NRacNI2NG_I] = -0.25 * PI * p.E_ir * rhoq[NR] * rhoq[NI] * coef_acc_NRI_I;
  }
  {  // rain - cloud ice (to rain)
    const double coef_acc_LRI_R = coll(D1(mQR), DA1(mQI, mQR), D0(mQI), drdr, drdi, didi, T1(mQR),
                                       TA1(mQI, mQR), T0(mQI), vrvr, vrvi, vivi, p.sigma_r, p.sigma_i);
    const double coef_acc_NRI_R = coll(D0(mQR), DA0(mQI, mQR), D0(mQI), drdr, drdi, didi, T0(mQR),
                                       TA0(mQI, mQR), T0(mQI), vrvr, vrvi, vivi, p.sigma_r, p.sigma_i);
    Pac[LRacLI2LG_R] = -0.25 * PI * p.E_ir * rhoq[NI] * rhoq[QR] * coef_acc_LRI_R;
    Pac[NRacNI2NG_R] = -0.25 * PI * p.E_ir * rhoq[NI] * rhoq[NR] * coef_acc_NRI_R;
  }
  {  // rain - snow (to snow)
    const double coef_acc_LRS_S = coll(D1(mQS), DA1(mQR, mQS), D0(mQR), dsds, drds, drdr, T1(mQS),
                                       TA1(mQR, mQS), T0(mQR), vsvs, vrvs, vrvr, p.sigma_r, p.sigma_s);
    const double coef_acc_NRS_S = coll(D0(mQS), DA0(mQR, mQS), D0(mQR), dsds, drds, drdr, T0(mQS),
                                       TA0(mQR, mQS), T0(mQR), vsvs, vrvs, vrvr, p.sigma_r, p.sigma_s);
    Pac[LRacLS2LG_S] = -0.25 * PI * p.E_sr * rhoq[NR] * rhoq[QS] * coef_acc_LRS_S;
    Pac[NRacNS2NG_S] = -0.25 * PI * p.E_sr * rhoq[NR] * rhoq[NS] * coef_acc_NRS_S;
  }
  {  // rain - snow (to rain)
    const double coef_acc_LRS_R = coll(D1(mQR), DA1(mQS, mQR), D0(mQS), drdr, drds, dsds, T1(mQR),
                                       TA1(mQS, mQR), T0(mQS), vrvr, vrvs, vsvs, p.sigma_r, p.sigma_s);
    const double coef_acc_NRS_R = coll(D0(mQR), DA0(mQS, mQR), D0(mQS), drdr, drds, dsds, T0(mQR),
                                       TA0(mQS, mQR), T0(mQS), vrvr, vrvs, vsvs, p.sigma_r, p.sigma_s);
    Pac[LRacLS2LG_R] = -0.25 * PI * p.E_sr * rhoq[NS] * rhoq[QR] * coef_acc_LRS_R;
    Pac[NRacNS2NG_R] = -0.25 * PI * p.E_sr * rhoq[NS] * rhoq[NR] * coef_acc_NRS_R;
  }
  {  // cloud ice - cloud ice
    const double coef_acc_LII = coll(D0(mQI), DA1(mQI, mQI), D1(mQI), didi, didi, didi, T0(mQI), TA1(mQI, mQI),
                                     T1(mQI), vivi, vivi, vivi, p.sigma_i, p.sigma_i);
    const double coef_acc_NII = coll(D0(mQI), DA0(mQI, mQI), D0(mQI), didi, didi, didi, T0(mQI), TA0(mQI, mQI),
                                     T0(mQI), vivi, vivi, vivi, p.sigma_i, p.sigma_i);
    Pac[LIacLI2LS] = -0.25 * PI * E_stick * p.E_ii * rhoq[NI] * rhoq[QI] * coef_acc_LII;
    Pac[NIacNI2NS] = -0.25 * PI * E_stick * p.E_ii * rhoq[NI] * rhoq[NI] * coef_acc_NII;
  }
  {  // snow - snow
    const double coef_acc_NSS = coll(D0(mQS), DA0(mQS, mQS), D0(mQS), dsds, dsds, dsds, T0(mQS), TA0(mQS, mQS),
                                     T0(mQS), vsvs, vsvs, vsvs, p.sigma_s, p.sigma_s);
    Pac[NSacNS2NS] = -0.125 * PI * E_stick * p.E_ss * rhoq[NS] * rhoq[NS] * coef_acc_NSS;
  }
  {  // graupel - graupel
    const double coef_acc_NGG = coll(D0(mQG), DA0(mQG, mQG), D0(mQG), dgdg, dgdg, dgdg, T0(mQG), TA0(mQG, mQG),
                                     T0(mQG), vgvg, vgvg, vgvg, p.sigma_g, p.sigma_g);
    Pac[NGacNG2NG] = -0.125 * PI * E_stick * p.E_gg * rhoq[NG] * rhoq[NG] * coef_acc_NGG;
  }
#undef D0
#undef D1
#undef DA0
#undef DA1
#undef T0
#undef T1
#undef TA0
#undef TA1
  // partial conversion to graupel
  {
    sw = 0.5 - fsign(0.5, p.di_cri - ave_di);
    const double wx_cri =
        p.cfill_i * p.DWATR / p.rho_g * (PI / 6.0 * p.rho_g * (ave_di * ave_di * ave_di) / xq[mQI] - 1.0) * sw;
    PQ[LIcon] = p.i_iconv2g * Pac[LIacLC2LI] / fmax(1.0, wx_cri) * sw;
    PQ[NIcon] = p.i_iconv2g * PQ[LIcon] / xq[mQI] * sw;
  }
  {
    const double wx_crs =
        p.cfill_s * p.DWATR / p.rho_g * (PI / 6.0 * p.rho_g * (ave_ds * ave_ds * ave_ds) / xq[mQS] - 1.0);
    PQ[LScon] = p.i_sconv2g * (Pac[LSacLC2LS]) / fmax(1.0, wx_crs);
    PQ[NScon] = p.i_sconv2g * PQ[LScon] / xq[mQS];
  }
  enhanced_melting(p, tem, xq, Pac, PQ);
}

// Gauss-Legendre quadrature of mixed_phase_collection_bin: weights and diameters relative to the
// diameter of the mean mass for cloud water (c), rain (r) and the ice categories
__constant__ double kWc_gl[4] = {0.2411146051511425E+00, 0.4520325754088027E+00, 0.4520325754088027E+00,
                                 0.2411146051511425E+00};
__constant__ double kCoefc_d_gl[4] = {0.5505187813766612E+00, 0.7900516927471093E+00, 0.1265739962562290E+01,
                                      0.1816468454535444E+01};
__constant__ double kWr_gl[4] = {0.723343815453428E+00, 1.35609772622641E+00, 1.35609772622641E+00,
                                 0.723343815453428E+00};
__constant__ double kCoefr_d_gl[4] = {0.166846238310235E+00, 0.493135790663523E+00, 2.02783902311062E+00,
                                      5.99354237846583E+00};
__constant__ double kW_gl[4] = {0.559850775788111E+00, 1.04958713664599E+00, 1.04958713664599E+00,
                                0.559850775788111E+00};
__constant__ double kCoef_d_gl[4] = {0.2500872485877803E+00, 0.5785800417604080E+00, 0.1728369331505741E+01,
                                     0.3998604509613778E+01};

// one quadrature point of the size distribution of category h (A_dsd, lambda) at the diameter d with the
// weight wgl: mass x and number dN (dN/dlogD times the weight)
__device__ __forceinline__ void bin_point(const Params& p, int h, double A_dsd, double lambda, double d, double wgl,
                                          double& x, double& dN) {
  x = pow((d / p.a_m[h - 1]), 1.0 / p.b_m[h - 1]);
  dN = A_dsd * (pow(x, p.nu[h - 1])) * exp(-lambda * pow(x, p.mu[h - 1])) * (x / (p.b_m[h - 1] * d)) * d * wgl;
}

// Reynolds number from the Best number (Bohm 1989)
__device__ __forceinline__ double bohm_reynolds(double best) {
  constexpr double c0 = 0.6, d0 = 5.83;
  const double t = sqrt(1.0 + 4.0 * sqrt(best) / (d0 * d0 * sqrt(c0))) - 1.0;
  return 0.25 * d0 * d0 * (t * t);
}

// geometry of hexagonal columns of cloud ice of diameter di (Mitchell 1996)
__device__ __forceinline__ void hexagonal_column(double di, double& ac, double& bc, double& gc, double& sc) {
  if (di <= 100.E-6) {
    ac = 0.1677 * 1.E-3 * (pow(100.0, 2.91));
    bc = 2.91;
    gc = (0.684 * 1.E-4) * pow(10.0, 2.0 * 2.0);
    sc = 2.0;
  } else {
    ac = 0.00166 * 1.E-3 * (pow(100.0, 1.91));
    bc = 1.91;
    gc = (0.0696 * 1.E-4) * pow(10.0, 2.0 * 1.5);
    sc = 1.5;
  }
}

// terminal velocity of a raindrop of diameter dr
__device__ __forceinline__ double vt_rain(double dr) {
  constexpr double coef_vtr_ar1 = 9.65, coef_vtr_br1 = 10.43, coef_vtr_cr1 = 600.0;
  constexpr double coef_vtr_ar2 = 4.E+3, coef_vtr_br2 = 12.E+3, d_vtr_branch = 0.745E-3;
  if (dr < d_vtr_branch) {
    return coef_vtr_ar2 * dr * (1.0 - exp(-coef_vtr_br2 * dr));
  } else {
    return coef_vtr_ar1 - coef_vtr_br1 * exp(-coef_vtr_cr1 * dr);
  }
}

// mixed_phase_collection_bin (opt_collection_bin): the collection kernels integrated over the pairs of
// size distributions (wtem: temperature, dq: diameters of the mean masses, rho: density)
__device__ __forceinline__ void mixed_phase_collection_bin(const Params& p, double wtem, const double* rhoq,
                                                           const double* xq, const double* dq, double rho,
                                                           double* PQ, double* Pac) {
  constexpr double a_dec = 0.883, b_dec = 0.093, c_dec = 0.00348, d_dec = 4.5185E-5;
  constexpr double E_C12_1 = 0.010, E_C12_2 = 0.080, E_C12_3 = 0.10, E_C12_4 = 0.60, E_C12_5 = 0.20,
                   E_C12_6 = 0.10;
  constexpr double RHOw = 1000.0;
  // snow and graupel of Mitchell (1996)
  constexpr double as = 0.59452551, bs = 2.4490, gs = 0.131488, ss = 1.880000;
  constexpr double ag = 19.5072514, bg = 2.8, gg = 0.5, sg = 2.0;
  constexpr double coef_vtr_ar2 = 4.E+3, coef_vtr_br2 = 12.E+3;
  constexpr int ngmax = 4;
  const double PI = p.PI;
  const double tem = fmax(wtem, tem_min);
  const double tem_e = fmax(wtem, p.tem_min_estick);
  const double esi = psat_ice(p, tem);

  // sticking efficiency
  double E_stick;
  if (p.stick_KS96) {  // Khain and Sednev (1996)
    const double temc = tem_e - p.T00;
    const double temc2 = temc * temc;
    const double temc3 = temc2 * temc;
    const double E_dec = fmax(0.0, a_dec + b_dec * temc + c_dec * temc2 + d_dec * temc3);
    const double esi_rat = rhoq[QV] * p.Rvap * tem / esi;
    E_stick = fmin(1.0, E_dec * esi_rat);
  } else if (p.stick_CO86) {  // Cotton et al. (1986)
    const double temc = fmin(tem_e - p.T00, 0.0);
    const double w1 = 0.035 * temc - 0.7;
    E_stick = pow(10.0, w1);
  } else if (p.stick_C12) {
    if (tem_e > 273.15) {
      E_stick = 1.0;
    } else if (tem_e < 243.15) {
      E_stick = E_C12_1;
    } else if (tem_e < 248.15) {
      E_stick = E_C12_1 + 0.2 * (E_C12_2 - E_C12_1) * (tem_e - 243.15);
    } else if (tem_e < 253.15) {
      E_stick = E_C12_2 + 0.2 * (E_C12_3 - E_C12_2) * (tem_e - 248.15);
    } else if (tem_e < 258.15) {
      E_stick = E_C12_3 + 0.2 * (E_C12_4 - E_C12_3) * (tem_e - 253.15);
    } else if (tem_e < 263.15) {
      E_stick = E_C12_4 + 0.2 * (E_C12_5 - E_C12_4) * (tem_e - 258.15);
    } else if (tem_e < 268.15) {
      E_stick = E_C12_5 + 0.2 * (E_C12_6 - E_C12_5) * (tem_e - 263.15);
    } else {
      E_stick = E_C12_6;
    }
  } else {  // Lin et al. (1983)
    double esi_rat;
    if (p.stick_rhH57) {
      esi_rat = (tem_e < 270.0 && rhoq[QV] * p.Rvap * tem < esi) ? 0.0 : 1.0;
    } else if (p.stick_rhKS96) {
      esi_rat = fmin(rhoq[QV] * p.Rvap * tem / esi, 1.0);
    } else {
      esi_rat = 1.0;
    }
    const double temc_m = fmin(tem_e - p.T00, 0.0);
    E_stick = exp(0.09 * temc_m) * esi_rat;
  }

  // size distributions f(x) = A x^nu exp(-lambda x^mu)
  const double mua = mua0 + dmua_dT * (tem - 273.15);
  const double nua = mua / rho;
  const double lambdac = pow(xq[mQC], -p.mu[mQC - 1]) * p.coef_lambda[mQC - 1];
  const double lambdar = pow(xq[mQR], -p.mu[mQR - 1]) * p.coef_lambda[mQR - 1];
  const double lambdai = pow(xq[mQI], -p.mu[mQI - 1]) * p.coef_lambda[mQI - 1];
  const double lambdas = pow(xq[mQS], -p.mu[mQS - 1]) * p.coef_lambda[mQS - 1];
  const double lambdag = pow(xq[mQG], -p.mu[mQG - 1]) * p.coef_lambda[mQG - 1];
  const double A_dsdc = rhoq[NC] * p.coef_A[mQC - 1] * pow(lambdac, (p.nu[mQC - 1] + 1.0) / p.mu[mQC - 1]);
  const double A_dsdr = rhoq[NR] * p.coef_A[mQR - 1] * pow(lambdar, (p.nu[mQR - 1] + 1.0) / p.mu[mQR - 1]);
  const double A_dsdi = rhoq[NI] * p.coef_A[mQI - 1] * pow(lambdai, (p.nu[mQI - 1] + 1.0) / p.mu[mQI - 1]);
  const double A_dsds = rhoq[NS] * p.coef_A[mQS - 1] * pow(lambdas, (p.nu[mQS - 1] + 1.0) / p.mu[mQS - 1]);
  const double A_dsdg = rhoq[NG] * p.coef_A[mQG - 1] * pow(lambdag, (p.nu[mQG - 1] + 1.0) / p.mu[mQG - 1]);

  // bulk collection efficiencies
  const double E_c = fmax(0.0, fmin(1.0, (dq[mQC] - p.dc0) / (p.dc1 - p.dc0)));
  const double E_i = (dq[mQI] > p.di0) ? p.E_im : 0.0;
  const double E_s = (dq[mQS] > p.ds0) ? p.E_sm : 0.0;
  const double E_g = (dq[mQG] > p.dg0) ? p.E_gm : 0.0;
  const double E_ic = E_i * E_c;
  const double E_sc = E_s * E_c;
  const double E_gc = E_g * E_c;

  for (int n = 1; n <= Pac_MAX; ++n) Pac[n] = 0.0;
  // every pair has cloud ice, snow or graupel, so all the rates of the loops are 0 when their numbers are 0: the loops
  // are skipped then
  const bool frozen = !(rhoq[NI] == 0.0 && rhoq[NS] == 0.0 && rhoq[NG] == 0.0);
  // particle X (ngx) collides with particle Y (ngy); the sums are in the order of the Fortran loops
  if (frozen) {
    for (int ngx = 0; ngx < ngmax; ++ngx) {
      double xc_x, dNc_x, xr_x, dNr_x, xi_x, dNi_x, xs_x, dNs_x, xg_x, dNg_x;
      const double dc_x = dq[mQC] * kCoefc_d_gl[ngx];
      bin_point(p, mQC, A_dsdc, lambdac, dc_x, kWc_gl[ngx], xc_x, dNc_x);
      const double dr_x = dq[mQR] * kCoefr_d_gl[ngx];
      bin_point(p, mQR, A_dsdr, lambdar, dr_x, kWr_gl[ngx], xr_x, dNr_x);
      const double di_x = dq[mQI] * kCoef_d_gl[ngx];
      bin_point(p, mQI, A_dsdi, lambdai, di_x, kW_gl[ngx], xi_x, dNi_x);
      const double ds_x = dq[mQS] * kCoef_d_gl[ngx];
      bin_point(p, mQS, A_dsds, lambdas, ds_x, kW_gl[ngx], xs_x, dNs_x);
      const double dg_x = dq[mQG] * kCoef_d_gl[ngx];
      bin_point(p, mQG, A_dsdg, lambdag, dg_x, kW_gl[ngx], xg_x, dNg_x);
      double acx, bcx, gcx, scx;
      hexagonal_column(di_x, acx, bcx, gcx, scx);
      const double Rei_x = bohm_reynolds(2.0 * acx * p.GRAV * rho * pow(di_x, bcx + 2.0 - scx) / (gcx * mua * mua));
      const double Res_x = bohm_reynolds(2.0 * as * p.GRAV * rho * pow(ds_x, bs + 2.0 - ss) / (gs * mua * mua));
      const double Reg_x = bohm_reynolds(2.0 * ag * p.GRAV * rho * pow(dg_x, bg + 2.0 - sg) / (gg * mua * mua));
      const double vtc_x = coef_vtr_ar2 * dc_x * (1.0 - exp(-coef_vtr_br2 * dc_x));
      const double vtr_x = vt_rain(dr_x);
      const double vti_x = Rei_x * nua / di_x;
      const double vts_x = Res_x * nua / ds_x;
      const double vtg_x = Reg_x * nua / dg_x;
      // area-equivalent diameters
      const double dac_x = dc_x;
      const double dar_x = dr_x;
      const double dai_x = 2.0 * sqrt((gcx * pow(di_x, scx)) / PI);
      const double das_x = 2.0 * sqrt((gs * pow(ds_x, ss)) / PI);
      const double dag_x = 2.0 * sqrt((gg * pow(dg_x, sg)) / PI);
      for (int ngy = 0; ngy < ngmax; ++ngy) {
        double xr_y, dNr_y, xi_y, dNi_y, xs_y, dNs_y, xg_y, dNg_y;
        const double dr_y = dq[mQR] * kCoefr_d_gl[ngy];
        bin_point(p, mQR, A_dsdr, lambdar, dr_y, kWr_gl[ngy], xr_y, dNr_y);
        const double di_y = dq[mQI] * kCoef_d_gl[ngy];
        bin_point(p, mQI, A_dsdi, lambdai, di_y, kW_gl[ngy], xi_y, dNi_y);
        const double ds_y = dq[mQS] * kCoef_d_gl[ngy];
        bin_point(p, mQS, A_dsds, lambdas, ds_y, kW_gl[ngy], xs_y, dNs_y);
        const double dg_y = dq[mQG] * kCoef_d_gl[ngy];
        bin_point(p, mQG, A_dsdg, lambdag, dg_y, kW_gl[ngy], xg_y, dNg_y);
        double acy, bcy, gcy, scy;
        hexagonal_column(di_y, acy, bcy, gcy, scy);
        const double Rei_y =
            bohm_reynolds(2.0 * acy * p.GRAV * rho * pow(di_y, bcy + 2.0 - scy) / (gcy * mua * mua));
        const double Res_y = bohm_reynolds(2.0 * as * p.GRAV * rho * pow(ds_y, bs + 2.0 - ss) / (gs * mua * mua));
        const double Reg_y = bohm_reynolds(2.0 * ag * p.GRAV * rho * pow(dg_y, bg + 2.0 - sg) / (gg * mua * mua));
        const double vtr_y = vt_rain(dr_y);
        const double vti_y = Rei_y * nua / di_y;
        const double vts_y = Res_y * nua / ds_y;
        const double vtg_y = Reg_y * nua / dg_y;
        const double dar_y = dr_y;
        const double dai_y = 2.0 * sqrt((gcy * pow(di_y, scy)) / PI);
        const double das_y = 2.0 * sqrt((gs * pow(ds_y, ss)) / PI);
        const double dag_y = 2.0 * sqrt((gg * pow(dg_y, sg)) / PI);
        // 1. cloud - graupel
        const double kernel_cg =
            0.25 * PI * (dag_y + dac_x) * (dag_y + dac_x) * sqrt((vtg_y - vtc_x) * (vtg_y - vtc_x)) * E_gc;
        Pac[NGacNC2NG] = Pac[NGacNC2NG] - kernel_cg * dNc_x * dNg_y;
        Pac[LGacLC2LG] = Pac[LGacLC2LG] - kernel_cg * xc_x * dNc_x * dNg_y;
        // 2. cloud - snow
        const double kernel_cs =
            0.25 * PI * (das_y + dac_x) * (das_y + dac_x) * sqrt((vts_y - vtc_x) * (vts_y - vtc_x)) * E_sc;
        Pac[NSacNC2NS] = Pac[NSacNC2NS] - kernel_cs * dNc_x * dNs_y;
        Pac[LSacLC2LS] = Pac[LSacLC2LS] - kernel_cs * xc_x * dNc_x * dNs_y;
        // 3. cloud - cloud ice
        const double kernel_ci =
            0.25 * PI * (dai_y + dac_x) * (dai_y + dac_x) * sqrt((vti_y - vtc_x) * (vti_y - vtc_x)) * E_ic;
        Pac[NIacNC2NI] = Pac[NIacNC2NI] - kernel_ci * dNc_x * dNi_y;
        Pac[LIacLC2LI] = Pac[LIacLC2LI] - kernel_ci * xc_x * dNc_x * dNi_y;
        // 4. rain - graupel (T < 273 K: X rain, Y graupel; T > 273 K: X graupel, Y rain)
        const double kernel_rg =
            0.25 * PI * (dag_y + dar_x) * (dag_y + dar_x) * sqrt((vtg_y - vtr_x) * (vtg_y - vtr_x)) * p.E_gr;
        Pac[NRacNG2NG] = Pac[NRacNG2NG] - kernel_rg * dNr_x * dNg_y;
        Pac[LRacLG2LG] = Pac[LRacLG2LG] - kernel_rg * xr_x * dNr_x * dNg_y;
        Pac[NRacNG2NR] = Pac[NRacNG2NR] - kernel_rg * dNg_x * dNr_y;
        Pac[LRacLG2LR] = Pac[LRacLG2LR] - kernel_rg * xg_x * dNg_x * dNr_y;
        // 5. rain - snow (X snow, Y rain)
        const double kernel_rs =
            0.25 * PI * (das_x + dar_y) * (das_x + dar_y) * sqrt((vts_x - vtr_y) * (vts_x - vtr_y)) * p.E_sr;
        Pac[NRacNS2NG_R] = Pac[NRacNS2NG_R] - kernel_rs * dNs_x * dNr_y;
        Pac[LRacLS2LG_R] = Pac[LRacLS2LG_R] - kernel_rs * xr_y * dNs_x * dNr_y;
        Pac[NRacNS2NG_S] = Pac[NRacNS2NG_S] - kernel_rs * dNs_x * dNr_y;
        Pac[LRacLS2LG_S] = Pac[LRacLS2LG_S] - kernel_rs * xs_x * dNs_x * dNr_y;
        // 6. rain - cloud ice (X cloud ice, Y rain)
        const double kernel_ri =
            0.25 * PI * (dai_x + dar_y) * (dai_x + dar_y) * sqrt((vti_x - vtr_y) * (vti_x - vtr_y)) * p.E_ir;
        Pac[NRacNI2NG_R] = Pac[NRacNI2NG_R] - kernel_ri * dNi_x * dNr_y;
        Pac[LRacLI2LG_R] = Pac[LRacLI2LG_R] - kernel_ri * xr_y * dNi_x * dNr_y;
        Pac[NRacNI2NG_I] = Pac[NRacNI2NG_I] - kernel_ri * dNi_x * dNr_y;
        Pac[LRacLI2LG_I] = Pac[LRacLI2LG_I] - kernel_ri * xi_x * dNi_x * dNr_y;
        // 7. cloud ice - graupel
        const double kernel_ig = 0.25 * PI * (dai_x + dag_y) * (dai_x + dag_y) *
                                 sqrt((vti_x - vtg_y) * (vti_x - vtg_y)) * E_stick * p.E_gi;
        Pac[NIacNG2NG] = Pac[NIacNG2NG] - kernel_ig * dNi_x * dNg_y;
        Pac[LIacLG2LG] = Pac[LIacLG2LG] - kernel_ig * xi_x * dNi_x * dNg_y;
        // 8. cloud ice - snow
        const double kernel_is = 0.25 * PI * (dai_x + das_y) * (dai_x + das_y) *
                                 sqrt((vti_x - vts_y) * (vti_x - vts_y)) * E_stick * p.E_si;
        Pac[NIacNS2NS] = Pac[NIacNS2NS] - kernel_is * dNi_x * dNs_y;
        Pac[LIacLS2LS] = Pac[LIacLS2LS] - kernel_is * xi_x * dNi_x * dNs_y;
        // 9. cloud ice - cloud ice
        const double kernel_ii = 0.25 * PI * (dai_x + dai_y) * (dai_x + dai_y) *
                                 sqrt((vti_x - vti_y) * (vti_x - vti_y)) * E_stick * p.E_ii;
        Pac[NIacNI2NS] = Pac[NIacNI2NS] - kernel_ii * dNi_x * dNi_y;
        Pac[LIacLI2LS] = Pac[LIacLI2LS] - kernel_ii * xi_x * dNi_x * dNi_y;
        // 10. snow - graupel
        const double kernel_sg = 0.25 * PI * (das_x + dag_y) * (das_x + dag_y) *
                                 sqrt((vts_x - vtg_y) * (vts_x - vtg_y)) * E_stick * p.E_gs;
        Pac[NGacNS2NG] = Pac[NGacNS2NG] - kernel_sg * dNs_x * dNg_y;
        Pac[LGacLS2LG] = Pac[LGacLS2LG] - kernel_sg * xs_x * dNs_x * dNg_y;
        // 11. snow - snow
        const double kernel_ss = 0.125 * PI * (das_x + das_y) * (das_x + das_y) *
                                 sqrt((vts_x - vts_y) * (vts_x - vts_y)) * E_stick * p.E_ss;
        Pac[NSacNS2NS] = Pac[NSacNS2NS] - kernel_ss * dNs_x * dNs_y;
        // 12. graupel - graupel
        const double kernel_gg = 0.125 * PI * (dag_x + dag_y) * (dag_x + dag_y) *
                                 sqrt((vtg_x - vtg_y) * (vtg_x - vtg_y)) * E_stick * p.E_gg;
        Pac[NGacNG2NG] = Pac[NGacNG2NG] - kernel_gg * dNg_x * dNg_y;
      }
    }
  }

  // partial conversion to graupel
  if (dq[mQI] > p.di_cri) {
    const double wx_cri =
        p.cfill_i * RHOw / p.rho_g * (PI / 6.0 * p.rho_g * dq[mQI] * dq[mQI] * dq[mQI] / xq[mQI] - 1.0);
    PQ[LIcon] = p.i_iconv2g * Pac[LIacLC2LI] / fmax(1.0, wx_cri);
    PQ[NIcon] = p.i_iconv2g * PQ[LIcon] / xq[mQI];
  } else {
    PQ[LIcon] = 0.0;
    PQ[NIcon] = 0.0;
  }
  const double wx_crs =
      p.cfill_s * RHOw / p.rho_g * (PI / 6.0 * p.rho_g * dq[mQS] * dq[mQS] * dq[mQS] / xq[mQS] - 1.0);
  PQ[LScon] = p.i_sconv2g * (Pac[LSacLC2LS]) / fmax(1.0, wx_crs);
  PQ[NScon] = p.i_sconv2g * PQ[LScon] / xq[mQS];
  enhanced_melting(p, tem, xq, Pac, PQ);
}

// ice_multiplication
__device__ __forceinline__ void ice_multiplication(const Params& p, const double* Pac, double tem,
                                                   const double* rhoq, const double* xq, double* PQ) {
  constexpr double pice = 350.0E+6, pnc = 250.0, eps = 1.0E-30;
  const double alpha = p.alpha, lgm = p.lgm;
  double fp;
  if (tem > 270.16) {
    fp = 0.0;
  } else if (tem >= 268.16) {
    fp = (270.16 - tem) * 0.5;
  } else if (tem >= 265.16) {
    fp = (tem - 265.16) * 0.333333333;
  } else {
    fp = 0.0;
  }
  const double x = p.coef_lambda[mQC - 1] * pow(p.xc_cr / xq[mQC], p.mu[mQC - 1]);
  double igm;
  if (x < 1.E-2 * alpha) {
    igm = 0.0;
  } else if (x < alpha + 1.0) {
    const double a0 = 1.0 / alpha;
    const double a1 = a0 * x / (alpha + 1.0);
    const double a2 = a1 * x / (alpha + 2.0);
    const double a3 = a2 * x / (alpha + 3.0);
    const double a4 = a3 * x / (alpha + 4.0);
    const double a5 = a4 * x / (alpha + 5.0);
    const double a6 = a5 * x / (alpha + 6.0);
    const double a7 = a6 * x / (alpha + 7.0);
    const double a8 = a7 * x / (alpha + 8.0);
    const double a9 = a8 * x / (alpha + 9.0);
    const double a10 = a9 * x / (alpha + 10.0);
    igm = (a0 + a1 + a2 + a3 + a4 + a5 + a6 + a7 + a8 + a9 + a10) * exp(-x + alpha * log(x) - lgm);
  } else if (x < alpha * 100.0) {
    const double b0 = x + 1.0 - alpha;
    const double c0 = 1.0 / eps;
    const double d0 = 1.0 / b0;
    const double h0 = d0;
    const double an1 = -(1.0 - alpha);
    const double b1 = b0 + 2.0;
    const double d1 = 1.0 / (an1 * d0 + b1);
    const double c1 = b1 + an1 / c0;
    const double e1 = d1 * c1;
    const double h1 = h0 * e1;
    const double an2 = -2.0 * (2.0 - alpha);
    const double b2 = b1 + 2.0;
    const double d2 = 1.0 / (an2 * d1 + b2);
    const double c2 = b2 + an2 / c1;
    const double e2 = d2 * c2;
    const double h2 = h1 * e2;
    igm = 1.0 - exp(-x + alpha * log(x) - lgm) * h2;
  } else {
    igm = 1.0;
  }
  const double n12 = rhoq[NC] * (1.0 - igm);
  const double wn = (pice + n12 / ((rhoq[QC] + xc_min) * pnc)) * fp;
  const double wni = wn * (-Pac[LIacLC2LI]);
  const double wns = wn * (-Pac[LSacLC2LS]);
  const double wng = wn * (-Pac[LGacLC2LG]);
  PQ[NIspl] = wni + wns + wng;
  PQ[LSspl] = -wns * xq[mQI];
  PQ[LGspl] = -wng * xq[mQI];
}

// mp_sn14: one thread per grid point (k,i,j); kNucX: so22_het or opt_nucleation_ice_hom, kBin:
// opt_collection_bin
template <bool kNucX, bool kBin>
__global__ void __launch_bounds__(kThreads) k_sn14(const Params p, const Fields f) {
  const int nk = p.KE - p.KS + 1;
  const int ni = p.IE - p.IS + 1;
  const long long npt = (long long)nk * ni * (p.JE - p.JS + 1);
  const long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x;
  if (t >= npt) return;
  const int k = p.KS + int(t % nk);
  const int i = p.IS + int((t / nk) % ni);
  const int j = p.JS + int(t / ((long long)nk * ni));
  const long long n3 = (long long)p.KA * p.IA * p.JA;
  const long long at = (k - 1) + (long long)p.KA * ((i - 1) + (long long)p.IA * (j - 1));
  constexpr double eps = 1.E-19;
  const double dt = p.dt;
  const double DENS = f.DENS[at];
  const double qdry = f.QDRY[at];

  double rhoq[NG + 1], rq_t[NG + 1], PQ[PQ_MAX + 1], Pac[Pac_MAX + 1];
  double xq[HM + 1], vt1[HM + 1], vt2[HM + 1], dq[HM + 1], lrfq[HM + 1];
  for (int n = 0; n <= PQ_MAX; ++n) PQ[n] = 0.0;
  for (int n = 0; n <= Pac_MAX; ++n) Pac[n] = 0.0;
  double rhoe_t = 0.0, cvtot_t = 0.0, cptot_t = 0.0;  // RHOE_t, CVtot_t, CPtot_t

  double cpa = f.CPtot[at];
  double cva = f.CVtot[at];
  double pres = f.PRES[at];
  double temp = f.TEMP[at];
  for (int iq = QV; iq <= NG; ++iq) rhoq[iq] = DENS * f.QTRC[at + n3 * (iq - 1)];
  {
    const double log_rho_fac = log(rho_0 / fmax(DENS, rho_min));
    lrfq[mQC] = log_rho_fac * p.gamma_v[mQC - 1];
    lrfq[mQR] = log_rho_fac * p.gamma_v[mQR - 1];
  }
  const double rrho = 1.0 / DENS;
  double rhoe = DENS * temp * cva;
  double wtemp = fmax(temp, tem_min);
  lrfq[mQI] = log(pres / pre0_vt) * a_pre0_vt + log(temp / tem0_vt) * a_tem0_vt;
  lrfq[mQS] = lrfq[mQI];
  lrfq[mQG] = lrfq[mQI];
  const double nc_uplim = p.c_ccn * 1.5;  // nc_uplim_d(1,i,j)

  // nucleation
  if constexpr (kNucX) {  // terminal velocities and diameters of the input state
    terminal_velocity(p, rhoq, lrfq, xq, vt1, vt2);
    for (int h = mQC; h <= mQG; ++h) dq[h] = p.a_m[h - 1] * pow(xq[h], p.b_m[h - 1]);
  }
  nucleation<kNucX>(p, f, at, n3, k, wtemp, pres, DENS, qdry, f.W[at], cpa, cva, rhoq, vt1, vt2, dq, nc_uplim, dt,
                    PQ);
  if (kNucX && p.ice_hom) {  // homogeneous ice nucleation
    const double tmp = -PQ[LIhom];
    const double drhoqvhom = fmax(-rhoq[QV] / dt, tmp);
    const double fac1 = drhoqvhom / fmin(tmp, -eps);
    const double drhoqihom = PQ[LIhom] * fac1;
    const double rhoe0_t = -p.LHV00 * drhoqvhom + p.LHF00 * drhoqihom;
    const double dqvhom = rrho * drhoqvhom;
    const double dqihom = rrho * drhoqihom;
    const double dcvhom = p.CV_VAPOR * dqvhom + p.CV_ICE * dqihom;
    const double dcphom = p.CP_VAPOR * dqvhom + p.CP_ICE * dqihom;
    const double drhonihom = PQ[NIhom] * fac1;
    rhoe_t = rhoe_t + rhoe0_t;
    cvtot_t = cvtot_t + dcvhom;
    cptot_t = cptot_t + dcphom;
    rhoq[QV] = rhoq[QV] + drhoqvhom * dt;
    rhoq[QI] = fmax(0.0, rhoq[QI] + drhoqihom * dt);
    rhoq[NI] = fmax(0.0, rhoq[NI] + drhonihom * dt);
    rhoe = rhoe + rhoe0_t * dt;
    cva = cva + dcvhom * dt;
    cpa = cpa + dcphom * dt;
    temp = rhoe / (DENS * cva);
    pres = DENS * (cpa - cva) * temp;
    wtemp = fmax(temp, tem_min);
  }
  {
    double drhoqc = PQ[LCccn];
    double drhoqi = PQ[LIccn];
    const double tmp = -drhoqc - drhoqi;
    const double drhoqv = fmax(-rhoq[QV] / dt, tmp);
    const double fac1 = drhoqv / fmin(tmp, -eps);
    drhoqc = drhoqc * fac1;
    drhoqi = drhoqi * fac1;
    const double rhoe0_t = -p.LHV00 * drhoqv + p.LHF00 * drhoqi;
    const double dqv = rrho * drhoqv;
    const double dql = rrho * drhoqc;
    const double dqi = rrho * drhoqi;
    const double dcv = p.CV_VAPOR * dqv + p.CV_WATER * dql + p.CV_ICE * dqi;
    const double dcp = p.CP_VAPOR * dqv + p.CP_WATER * dql + p.CP_ICE * dqi;
    const double drhonc = PQ[NCccn] * fac1;
    const double drhoni = PQ[NIccn] * fac1;
    rhoe_t = rhoe_t + rhoe0_t;
    cvtot_t = cvtot_t + dcv;
    cptot_t = cptot_t + dcp;
    rhoq[QV] = rhoq[QV] + drhoqv * dt;
    rhoq[QC] = fmax(0.0, rhoq[QC] + drhoqc * dt);
    rhoq[QI] = fmax(0.0, rhoq[QI] + drhoqi * dt);
    rhoq[NC] = fmax(0.0, rhoq[NC] + drhonc * dt);
    rhoq[NI] = fmax(0.0, rhoq[NI] + drhoni * dt);
    rhoq[NC] = fmin(rhoq[NC], nc_uplim);
    rhoe = rhoe + rhoe0_t * dt;
    cva = cva + dcv * dt;
    cpa = cpa + dcp * dt;
    temp = rhoe / (DENS * cva);
    pres = DENS * (cpa - cva) * temp;
    wtemp = fmax(temp, tem_min);
  }

  // phase change
  terminal_velocity(p, rhoq, lrfq, xq, vt1, vt2);
  for (int h = mQC; h <= mQG; ++h) dq[h] = p.a_m[h - 1] * pow(xq[h], p.b_m[h - 1]);
  {
    const double esw = psat_liq(p, wtemp);
    const double esi = psat_ice(p, wtemp);
    freezing_water(p, dt, rhoq, xq, temp, PQ);
    dep_vapor_melt_ice(p, DENS, wtemp, qdry, rhoq, esw, esi, xq, vt1, vt2, dq, PQ);
    double rhoe0_t, cptot0_t, cvtot0_t, qc_evaporate;
    update_by_phase_change(p, dt, f.CZ[at], f.W[at], DENS, qdry, esw, esi, rhoq, pres, temp, cpa, cva, PQ,
                           rq_t, rhoe0_t, cptot0_t, cvtot0_t, qc_evaporate);
    f.EVAPORATE[at] = qc_evaporate;
    rhoe_t = rhoe_t + rhoe0_t;
    cvtot_t = cvtot_t + cvtot0_t;
    cptot_t = cptot_t + cptot0_t;
    for (int iq = QV; iq <= NG; ++iq) rhoq[iq] = fmax(0.0, rhoq[iq] + rq_t[iq] * dt);
    rhoe = rhoe + rhoe0_t * dt;
    cva = cva + cvtot0_t * dt;
    cpa = cpa + cptot0_t * dt;
    temp = rhoe / (DENS * cva);
    pres = DENS * (cpa - cva) * temp;
  }

  // collection
  terminal_velocity(p, rhoq, lrfq, xq, vt1, vt2);
  for (int h = mQC; h <= mQG; ++h) dq[h] = 2.0 * p.a_rea[h - 1] * pow(xq[h], p.b_rea[h - 1]);
  if (p.doaut) {
    aut_acc_slc_brk(p, rhoq, xq, dq, DENS, PQ);
  } else {
    PQ[LCaut] = 0.0;
    PQ[NCaut] = 0.0;
    PQ[NRaut] = 0.0;
    PQ[LCacc] = 0.0;
    PQ[NCacc] = 0.0;
    PQ[NRslc] = 0.0;
    PQ[NRbrk] = 0.0;
  }
  if constexpr (kBin) {
    mixed_phase_collection_bin(p, temp, rhoq, xq, dq, DENS, PQ, Pac);
  } else {
    mixed_phase_collection(p, temp, rhoq, xq, dq, vt2, PQ, Pac);
  }
  ice_multiplication(p, Pac, temp, rhoq, xq, PQ);
  {
    const double wrm_dqc = fmax(dt * (PQ[LCaut] + PQ[LCacc]), -rhoq[QC]);
    const double wrm_dnc = fmax(dt * (PQ[NCaut] + PQ[NCacc]), -rhoq[NC]);
    const double wrm_dnr = fmax(dt * (PQ[NRaut] + PQ[NRslc] + PQ[NRbrk]), -rhoq[NR]);
    const double wrm_dqr = -wrm_dqc;
    const double gc_dqc = fmax(dt * Pac[LGacLC2LG], fmin(0.0, -rhoq[QC] - wrm_dqc));
    const double sc_dqc = fmax(dt * Pac[LSacLC2LS], fmin(0.0, -rhoq[QC] - wrm_dqc - gc_dqc));
    const double ic_dqc = fmax(dt * Pac[LIacLC2LI], fmin(0.0, -rhoq[QC] - wrm_dqc - gc_dqc - sc_dqc));
    const double gc_dnc = fmax(dt * Pac[NGacNC2NG], fmin(0.0, -rhoq[NC] - wrm_dnc));
    const double sc_dnc = fmax(dt * Pac[NSacNC2NS], fmin(0.0, -rhoq[NC] - wrm_dnc - gc_dnc));
    const double ic_dnc = fmax(dt * Pac[NIacNC2NI], fmin(0.0, -rhoq[NC] - wrm_dnc - gc_dnc - sc_dnc));
    const double sw = fsign(0.5, p.T00 - temp) + 0.5;
    const double rg_dqr = fmax(dt * Pac[LRacLG2LG], fmin(0.0, -rhoq[QR] - wrm_dqr)) * sw;
    const double rg_dqg = fmax(dt * Pac[LRacLG2LG], fmin(0.0, -rhoq[QG])) * (1.0 - sw);
    const double rs_dqr = fmax(dt * Pac[LRacLS2LG_R], fmin(0.0, -rhoq[QR] - wrm_dqr - rg_dqr)) * sw;
    const double ri_dqr = fmax(dt * Pac[LRacLI2LG_R], fmin(0.0, -rhoq[QR] - wrm_dqr - rg_dqr - rs_dqr)) * sw;
    const double rg_dnr = fmax(dt * Pac[NRacNG2NG], fmin(0.0, -rhoq[NR] - wrm_dnr)) * sw;
    const double rg_dng = fmax(dt * Pac[NRacNG2NG], fmin(0.0, -rhoq[NG])) * (1.0 - sw);
    const double rs_dnr = fmax(dt * Pac[NRacNS2NG_R], fmin(0.0, -rhoq[NR] - wrm_dnr - rg_dnr)) * sw;
    const double ri_dnr = fmax(dt * Pac[NRacNI2NG_R], fmin(0.0, -rhoq[NR] - wrm_dnr - rg_dnr - rs_dnr)) * sw;
    const double fac1 = (ri_dqr - eps) / (dt * Pac[LRacLI2LG_R] - eps);
    const double ri_dqi = fmax(dt * Pac[LRacLI2LG_I] * fac1, fmin(0.0, -rhoq[QI] + ic_dqc));
    const double ii_dqi = fmax(dt * Pac[LIacLI2LS], fmin(0.0, -rhoq[QI] + ic_dqc - ri_dqi));
    const double is_dqi = fmax(dt * Pac[LIacLS2LS], fmin(0.0, -rhoq[QI] + ic_dqc - ri_dqi - ii_dqi));
    const double fac4 = (ri_dnr - eps) / (dt * Pac[NRacNI2NG_R] - eps);
    const double ri_dni = fmax(dt * Pac[NRacNI2NG_I] * fac4, fmin(0.0, -rhoq[NI]));
    const double ii_dni = fmax(dt * Pac[NIacNI2NS], fmin(0.0, -rhoq[NI] - ri_dni));
    const double is_dni = fmax(dt * Pac[NIacNS2NS], fmin(0.0, -rhoq[NI] - ri_dni - ii_dni));
    const double fac3 = (rs_dqr - eps) / (dt * Pac[LRacLS2LG_R] - eps);
    const double rs_dqs = fmax(dt * Pac[LRacLS2LG_S] * fac3, fmin(0.0, -rhoq[QS] + sc_dqc + ii_dqi + is_dqi));
    const double gs_dqs = fmax(dt * Pac[LGacLS2LG], fmin(0.0, -rhoq[QS] + sc_dqc + ii_dqi + is_dqi - rs_dqs));
    const double fac6 = (rs_dnr - eps) / (dt * Pac[NRacNS2NG_R] - eps);
    const double rs_dns = fmax(dt * Pac[NRacNS2NG_S] * fac6, fmin(0.0, -rhoq[NS] + 0.50 * ii_dni + is_dni));
    const double gs_dns = fmax(dt * Pac[NGacNS2NG], fmin(0.0, -rhoq[NS] + 0.50 * ii_dni + is_dni - rs_dns));
    const double ss_dns =
        fmax(dt * Pac[NSacNS2NS], fmin(0.0, -rhoq[NS] + 0.50 * ii_dni + is_dni - rs_dns - gs_dns));
    const double gg_dng = fmax(dt * Pac[NGacNG2NG], fmin(0.0, -rhoq[NG]));
    const double clp_dqc = 0.0;
    const double clp_dqr = (-rg_dqg - rs_dqs - ri_dqi) * (1.0 - sw);
    const double clp_dqi = -ic_dqc;
    const double clp_dqs = -sc_dqc - ii_dqi - is_dqi;
    const double clp_dqg = -gc_dqc - gs_dqs + (-rg_dqr - rs_dqr - rs_dqs - ri_dqr - ri_dqi) * sw;
    const double clp_dnc = 0.0;
    const double clp_dnr = 0.0;
    const double clp_dni = 0.0;
    const double clp_dns = -ii_dni * 0.5;
    const double clp_dng = (-rs_dnr - ri_dnr) * sw;
    const double clm_dqc = gc_dqc + sc_dqc + ic_dqc;
    const double clm_dqr = (rg_dqr + rs_dqr + ri_dqr) * sw;
    const double clm_dqi = ri_dqi + ii_dqi + is_dqi;
    const double clm_dqs = rs_dqs + gs_dqs;
    const double clm_dqg = rg_dqg * (1.0 - sw);
    const double clm_dnc = gc_dnc + sc_dnc + ic_dnc;
    const double clm_dnr = (rg_dnr + rs_dnr + ri_dnr) * sw;
    const double clm_dni = ri_dni + ii_dni + is_dni;
    const double clm_dns = rs_dns + ss_dns + gs_dns;
    const double clm_dng = gg_dng + rg_dng * (1.0 - sw);
    const double pco_dqi = fmax(dt * PQ[LIcon], -clp_dqi);
    const double pco_dqs = fmax(dt * PQ[LScon], -clp_dqs);
    const double pco_dqg = -pco_dqi - pco_dqs;
    const double pco_dni = fmax(dt * PQ[NIcon], -clp_dni);
    const double pco_dns = fmax(dt * PQ[NScon], -clp_dns);
    const double pco_dng = -pco_dni - pco_dns;
    const double eml_dqi = fmax(dt * PQ[LIacm], fmin(0.0, -rhoq[QI] - (clp_dqi + clm_dqi) - pco_dqi));
    const double eml_dqs = fmax(dt * PQ[LSacm], fmin(0.0, -rhoq[QS] - (clp_dqs + clm_dqs) - pco_dqs));
    const double eml_dqg = fmax(dt * (PQ[LGacm] + PQ[LGarm] + PQ[LSarm] + PQ[LIarm]),
                                fmin(0.0, -rhoq[QG] - (clp_dqg + clm_dqg) - pco_dqg));
    const double eml_dqc = -eml_dqi;
    const double eml_dqr = -eml_dqs - eml_dqg;
    const double eml_dni = fmax(dt * PQ[NIacm], fmin(0.0, -rhoq[NI] - (clp_dni + clm_dni) - pco_dni));
    const double eml_dns = fmax(dt * PQ[NSacm], fmin(0.0, -rhoq[NS] - (clp_dns + clm_dns) - pco_dns));
    const double eml_dng = fmax(dt * (PQ[NGacm] + PQ[NGarm] + PQ[NSarm] + PQ[NIarm]),
                                fmin(0.0, -rhoq[NG] - (clp_dng + clm_dng) - pco_dng));
    const double eml_dnc = -eml_dni;
    const double eml_dnr = -eml_dns - eml_dng;
    const double spl_dqg = fmax(dt * PQ[LGspl], fmin(0.0, -rhoq[QG] - (clp_dqg + clm_dqg) - pco_dqg - eml_dqg));
    const double spl_dqs = fmax(dt * PQ[LSspl], fmin(0.0, -rhoq[QS] - (clp_dqs + clm_dqs) - pco_dqs - eml_dqs));
    const double spl_dqi = -spl_dqg - spl_dqs;
    const double fac9 = (spl_dqg - eps) / (dt * PQ[LGspl] - eps) * (spl_dqs - eps) / (dt * PQ[LSspl] - eps);
    const double spl_dni = dt * PQ[NIspl] * fac9;
    const double di2l = clp_dqc + clp_dqr + clm_dqc + clm_dqr + eml_dqc + eml_dqr;
    const double dtem = -di2l * p.LHF0 / (cva * DENS);
    double fact;
    if (fabs(dtem) < eps) {
      fact = 1.0;
    } else {
      fact = fmin(1.0, fmax(0.0, (p.T00 - temp) / dtem));
    }
    const double drhoqc = wrm_dqc + (clp_dqc + clm_dqc + eml_dqc) * fact;
    const double drhonc = wrm_dnc + (clp_dnc + clm_dnc + eml_dnc) * fact;
    const double drhoqr = wrm_dqr + (clp_dqr + clm_dqr + eml_dqr) * fact;
    const double drhonr = wrm_dnr + (clp_dnr + clm_dnr + eml_dnr) * fact;
    const double drhoqi = (clp_dqi + clm_dqi + eml_dqi) * fact + pco_dqi + spl_dqi;
    const double drhoni = (clp_dni + clm_dni + eml_dni) * fact + pco_dni + spl_dni;
    const double drhoqs = (clp_dqs + clm_dqs + eml_dqs) * fact + pco_dqs + spl_dqs;
    const double drhons = (clp_dns + clm_dns + eml_dns) * fact + pco_dns;
    const double drhoqg = (clp_dqg + clm_dqg + eml_dqg) * fact + pco_dqg + spl_dqg;
    const double drhong = (clp_dng + clm_dng + eml_dng) * fact + pco_dng;
    rq_t[QC] = drhoqc / dt;
    rq_t[NC] = drhonc / dt;
    rq_t[QR] = drhoqr / dt;
    rq_t[NR] = drhonr / dt;
    rq_t[QI] = drhoqi / dt;
    rq_t[NI] = drhoni / dt;
    rq_t[QS] = drhoqs / dt;
    rq_t[NS] = drhons / dt;
    rq_t[QG] = drhoqg / dt;
    rq_t[NG] = drhong / dt;
    const double rhoe0_t = p.LHF00 * (drhoqi + drhoqs + drhoqg) / dt;
    const double dql = rrho * (drhoqc + drhoqr);
    const double dqi = rrho * (drhoqi + drhoqs + drhoqg);
    const double dcv = p.CV_WATER * dql + p.CV_ICE * dqi;
    const double dcp = p.CP_WATER * dql + p.CP_ICE * dqi;
    rhoe_t = rhoe_t + rhoe0_t;
    cvtot_t = cvtot_t + dcv / dt;
    cptot_t = cptot_t + dcp / dt;
  }
  for (int iq = QC; iq <= NG; ++iq) rhoq[iq] = fmax(0.0, rhoq[iq] + rq_t[iq] * dt);
  for (int iq = QV; iq <= NG; ++iq) {
    f.RHOQ_t[at + n3 * (iq - 1)] = (rhoq[iq] - DENS * f.QTRC[at + n3 * (iq - 1)]) / dt;
  }
  f.RHOE_t[at] = rhoe_t;
  f.CPtot_t[at] = cptot_t;
  f.CVtot_t[at] = cvtot_t;

  // history of the individual terms (w3d(k,i,j,HIST_idx(ip)) = PQ(k,ip) or Pac(k,ip-PQ_MAX))
  for (int ip = 1; ip <= kNHist; ++ip) {
    const int idx = p.hist[ip - 1];
    if (idx > 0) f.w3d[at + n3 * (idx - 1)] = (ip <= PQ_MAX) ? PQ[ip] : Pac[ip - PQ_MAX];
  }
}

}  // namespace

// ATMOS_PHY_MP_sn14_tendency in CUDA C++.
//   ipar(25+85): KA, KS, KE, IA, IS, IE, JA, JS, JE,
//                MP_doautoconversion, MP_couple_aerosol, nucl_twomey, inucl_w, opt_stick_KS96,
//                opt_stick_CO86, opt_fix_taucnd_c, exp limiter, i_iconv2g, i_sconv2g,
//                so22_het, opt_nucleation_ice_hom, opt_collection_bin, opt_stick_C12, opt_stick_rhH57,
//                opt_stick_rhKS96,
//                hist(w_nmax) (HIST_idx of the history items to put, 0 for the others)
//   rpar(320):   dt,
//                a_m, b_m, coef_d, gamma_v, a_rea, b_rea, cap, coef_m2, coef_lambda, mu, nu,
//                delta_b0, delta_b1, theta_b0, theta_b1, coef_A                       (HYDRO_MAX each)
//                log_alpha_v, beta_v, ah_vent0, ah_vent1, bh_vent0, bh_vent1           (HYDRO_MAX*2 each)
//                delta_ab0, delta_ab1, theta_ab0, theta_ab1                            (HYDRO_MAX**2 each)
//                MP_ssw_lim, c_ccn, c_ccn_max, kappa, xc_ccn, xi_ccn, nm_M92, bm_M92, c_in, in_max, qke_min,
//                tem_ccn_low, coef_deplc, fac_cndc,
//                dc0, dc1, di0, ds0, dg0, sigma_c, sigma_r, sigma_i, sigma_s, sigma_g,
//                E_im, E_sm, E_gm, E_ir, E_sr, E_gr, E_ii, E_si, E_ss, E_gs, E_gg, E_gi,
//                rho_g, cfill_i, cfill_s, di_cri, xc_cr, alpha, lgm, tem_min_estick, temc_lim_diff,
//                GRAV, PI, Rdry, Rvap, CPvap, CVvap, CL, CI, LHV00, LHF00, LHV0, LHF0, LHS0, PSAT0, EMELT,
//                DWATR, TEM00, PRE00, EPS, EPSvap, Pstd, LHS00,
//                CP_VAPOR, CP_WATER, CP_ICE, CV_VAPOR, CV_WATER, CV_ICE, THERMODYN_EMASK,
//                1/TEM00, CPovR_liq, CPovR_ice, LovR_liq, LovR_ice
extern "C" void atmos_phy_mp_sn14_cuda(const int* ipar, int nipar, const double* rpar, int nrpar,
                                       intptr_t stream, const double* DENS, const double* W, const double* QTRC,
                                       const double* PRES, const double* TEMP, const double* QDRY,
                                       const double* CPtot, const double* CVtot, const double* CCN,
                                       const double* CZ, double* RHOQ_t, double* RHOE_t, double* CPtot_t,
                                       double* CVtot_t, double* EVAPORATE, double* w3d) {
  Params p{};
  const int* ip = ipar;
  p.KA = *ip++; p.KS = *ip++; p.KE = *ip++;
  p.IA = *ip++; p.IS = *ip++; p.IE = *ip++;
  p.JA = *ip++; p.JS = *ip++; p.JE = *ip++;
  p.doaut = *ip++; p.couple_aerosol = *ip++; p.nucl_twomey = *ip++; p.inucl_w = *ip++;
  p.stick_KS96 = *ip++; p.stick_CO86 = *ip++; p.fix_taucnd_c = *ip++; p.exp_limit = *ip++;
  p.i_iconv2g = *ip++; p.i_sconv2g = *ip++;
  p.so22_het = *ip++; p.ice_hom = *ip++; p.coll_bin = *ip++;
  p.stick_C12 = *ip++; p.stick_rhH57 = *ip++; p.stick_rhKS96 = *ip++;
  for (int n = 0; n < kNHist; ++n) p.hist[n] = *ip++;
  if (ip - ipar != nipar) {
    std::fprintf(stderr, "MP_SN14_CUDA: %d integer parameters given, %d expected\n", nipar, int(ip - ipar));
    std::abort();
  }

  const double* r = rpar;
  auto take = [&r](double* dst, int n) {
    for (int m = 0; m < n; ++m) dst[m] = *r++;
  };
  take(&p.dt, 1);
  for (double* a : {p.a_m, p.b_m, p.coef_d, p.gamma_v, p.a_rea, p.b_rea, p.cap, p.coef_m2, p.coef_lambda, p.mu,
                    p.nu, p.delta_b0, p.delta_b1, p.theta_b0, p.theta_b1, p.coef_A})
    take(a, HM);
  for (double* a : {p.log_alpha_v, p.beta_v, p.ah_vent0, p.ah_vent1, p.bh_vent0, p.bh_vent1}) take(a, HM * 2);
  for (double* a : {p.delta_ab0, p.delta_ab1, p.theta_ab0, p.theta_ab1}) take(a, HM * HM);
  for (double* a : {&p.MP_ssw_lim, &p.c_ccn, &p.c_ccn_max, &p.kappa, &p.xc_ccn, &p.xi_ccn, &p.nm_M92, &p.bm_M92,
                    &p.c_in, &p.in_max, &p.qke_min, &p.tem_ccn_low, &p.coef_deplc, &p.fac_cndc,
                    &p.dc0, &p.dc1, &p.di0, &p.ds0, &p.dg0, &p.sigma_c, &p.sigma_r, &p.sigma_i, &p.sigma_s,
                    &p.sigma_g,
                    &p.E_im, &p.E_sm, &p.E_gm, &p.E_ir, &p.E_sr, &p.E_gr, &p.E_ii, &p.E_si, &p.E_ss, &p.E_gs,
                    &p.E_gg, &p.E_gi,
                    &p.rho_g, &p.cfill_i, &p.cfill_s, &p.di_cri, &p.xc_cr, &p.alpha, &p.lgm, &p.tem_min_estick,
                    &p.temc_lim_diff,
                    &p.GRAV, &p.PI, &p.Rdry, &p.Rvap, &p.CPvap, &p.CVvap, &p.CL, &p.CI, &p.LHV00, &p.LHF00,
                    &p.LHV0, &p.LHF0, &p.LHS0, &p.PSAT0, &p.EMELT, &p.DWATR, &p.T00, &p.P00, &p.SMALL, &p.EPSvap,
                    &p.Pstd, &p.LHS00,
                    &p.CP_VAPOR, &p.CP_WATER, &p.CP_ICE, &p.CV_VAPOR, &p.CV_WATER, &p.CV_ICE, &p.EMASK,
                    &p.RTEM00, &p.CPovR_liq, &p.CPovR_ice, &p.LovR_liq, &p.LovR_ice})
    take(a, 1);
  if (r - rpar != nrpar) {
    std::fprintf(stderr, "MP_SN14_CUDA: %d real parameters given, %d expected\n", nrpar, int(r - rpar));
    std::abort();
  }

  Fields f{DENS, W, QTRC, PRES, TEMP, QDRY, CPtot, CVtot, CCN, CZ, RHOQ_t, RHOE_t, CPtot_t, CVtot_t, EVAPORATE, w3d};
  const long long npt = (long long)(p.KE - p.KS + 1) * (p.IE - p.IS + 1) * (p.JE - p.JS + 1);
  if (npt <= 0) return;
  cudaStream_t st = reinterpret_cast<cudaStream_t>(stream);
  const unsigned nblk = (unsigned)((npt + kThreads - 1) / kThreads);
  const bool nucx = p.so22_het || p.ice_hom;
  if (nucx && p.coll_bin) {
    k_sn14<true, true><<<nblk, kThreads, 0, st>>>(p, f);
  } else if (nucx) {
    k_sn14<true, false><<<nblk, kThreads, 0, st>>>(p, f);
  } else if (p.coll_bin) {
    k_sn14<false, true><<<nblk, kThreads, 0, st>>>(p, f);
  } else {
    k_sn14<false, false><<<nblk, kThreads, 0, st>>>(p, f);
  }
  MP_CUDA_CHECK(cudaGetLastError());
}
