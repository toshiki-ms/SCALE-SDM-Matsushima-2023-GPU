"""Fig. 9 (top row) of Matsushima et al. (2023): contoured frequency by altitude diagrams (CFADs) of the
cloud droplet number concentration (CDNC), the liquid water content (LWC) and the mean and standard
deviation of the radius in the SCMS case, from the super-droplet (SD) history of a run.

Definitions (Sect. 5.2 of the paper):
- the variables of a cell are statistics of the SDs in that cell only (the SD history holds the activated SDs);
  cells with at least one SD are counted;
- frequency = number of cells in a (z, value) bin / (number of counted cells * bin height * bin width);
- white lines: quartiles (25, 50, 75 %) of each variable at each height;
- black lines: adiabatic CDNC, CDNC_a = 1155 cm^-3 * rho(z) / rho(z_cb), and adiabatic LWC,
  LWC_a(z) = rho(z) * integral from z_cb to z of A1/A2 dz' (Eq. 6 of Eytan et al., 2021, ACP 21, 16203), with
  A1 = g / (R_d T) * (L R_d / (c_p R_v T) - 1) and A2 = 1 / q_v + L^2 / (c_p R_v T^2).
  rho, T and q_v at each height are averages over the cloudy cells with the 5 % largest updrafts (the most
  undiluted cells; Eytan et al., 2021). The cloud base z_cb is the lowest height above the first level with
  cloud at which the cloudy area reaches 90 % of its first local maximum (Eytan et al., 2021).
  The paper does not give these choices in detail, so the adiabatic lines may differ slightly from the paper.

The grid history holds DENS, RHOT and QV as differences from the reference state; the reference state
(ATMOS_REFSTATE_TYPE = "INIT") is read from refstate.pe*.nc (written with ATMOS_REFSTATE_OUT_BASENAME).

Usage:
  python plot_fig9.py RUN_DIR REFSTATE_DIR TIME OUTPUT.png [--npx 2 --npy 2] [--title TEXT]
RUN_DIR holds history.pe*.nc and history_sd.pe*.nc (SCMS/50m_sdm, history every 60 s).
"""
import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

# SCALE constants (scale_const.F90)
GRAV, RDRY, CPDRY, RVAP, CPVAP, CL, LHV0, P00, DWATR = 9.80665, 287.04, 1004.64, 461.50, 1846.0, 4218.0, 2.501e6, 1.0e5, 1000.0
CVDRY, CVVAP = CPDRY - RDRY, CPVAP - RVAP
DX = DY = DZ = 50.0
CDNC_CB = 1155.0  # adiabatic CDNC at the cloud base [cm^-3] (paper)


def read_sds(path, t):
    """positions [m], multiplicity and radius [um] of the SDs written at time t"""
    with netCDF4.Dataset(path) as d:
        d.set_auto_maskandscale(False)
        times = np.asarray(d["time"][:])
        it = int(np.argmin(abs(times - t)))
        s0, s1 = (int(v) for v in d["range"][it, :])
        out = {k: [] for k in ("x", "y", "z", "n", "r")}
        if s0 < 1:
            return times[it], {k: np.zeros(0) for k in out}
        offs = {c: np.asarray(d[f"Offset_{c}"][:], dtype=np.float64) for c in ("X", "Y", "Z")}
        for st in range(s0 - 1, s1):
            nsdb = np.asarray(d["NSDB"][st, :], dtype=np.int64)
            nsdb[nsdb < 0] = 0
            n = int(nsdb.sum())
            blk = np.repeat(np.arange(len(nsdb)), nsdb)
            for c in ("X", "Y", "Z"):
                v = d[c]
                raw = np.asarray(v[st, :n], dtype=np.float64)
                out[c.lower()].append(offs[c][blk] + raw * float(v.scale_factor) / float(v.QGRID))
            out["n"].append(np.asarray(d["ND"][st, :n], dtype=np.float64))
            out["r"].append(np.asarray(d["Rad"][st, :n], dtype=np.float64))
    return times[it], {k: np.concatenate(v) for k, v in out.items()}


def read_grid(files, names, t, npx, npy):
    """global (z, y, x) fields at time t from the per-process history files (rank = i + j * npx)"""
    out = {}
    for name in names:
        rows = []
        for j in range(npy):
            row = []
            for i in range(npx):
                with netCDF4.Dataset(files[i + j * npx]) as d:
                    times = np.asarray(d["time"][:])
                    it = int(np.argmin(abs(times - t)))
                    row.append(np.asarray(d[name][it], dtype=np.float64))
            rows.append(np.concatenate(row, axis=-1))
        out[name] = np.concatenate(rows, axis=-2)
    return out


def read_ref(files, names):
    """vertical profiles of the reference state (horizontally uniform; the same in every file)"""
    with netCDF4.Dataset(files[0]) as d:
        return {name: np.asarray(d[name][:], dtype=np.float64)[:, None, None] for name in names}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run"); ap.add_argument("refstate"); ap.add_argument("time", type=float); ap.add_argument("out")
    ap.add_argument("--npx", type=int, default=2); ap.add_argument("--npy", type=int, default=2)
    ap.add_argument("--title", default="")
    ap.add_argument("--layout", choices=["free", "paper"], default="free",
                    help="paper: the panel sizes and positions of the published figure (to put both together)")
    a = ap.parse_args()

    hist = sorted(glob.glob(os.path.join(a.run, "history.pe*.nc")))
    sdf = sorted(glob.glob(os.path.join(a.run, "history_sd.pe*.nc")))
    reff = sorted(glob.glob(os.path.join(a.refstate, "refstate.pe*.nc")))

    # grid fields (full values = difference + reference state)
    g = read_grid(hist, ["DENS", "RHOT", "QV", "QH_sd", "QC_sd", "QR_sd", "MOMZ"], a.time, a.npx, a.npy)
    ref = read_ref(reff, ["DENS_ref", "POTT_ref", "QV_ref"])
    nz, ny, nx = g["DENS"].shape
    if ref["DENS_ref"].shape[0] != nz:
        raise SystemExit(f"refstate levels {ref['DENS_ref'].shape[0]} != history levels {nz}")
    dens = g["DENS"] + ref["DENS_ref"]
    rhot = g["RHOT"] + ref["POTT_ref"] * ref["DENS_ref"]
    qv = g["QV"] + ref["QV_ref"]
    ql = g["QH_sd"] + g["QC_sd"] + g["QR_sd"]  # liquid water: haze, cloud and rain
    qd = 1.0 - qv - ql
    rtot = RDRY * qd + RVAP * qv
    cptot = CPDRY * qd + CPVAP * qv + CL * ql
    cvtot = CVDRY * qd + CVVAP * qv + CL * ql
    pres = P00 * (rhot * rtot / P00) ** (cptot / cvtot)
    temp = pres / (dens * rtot)
    w = g["MOMZ"][:nz] / dens  # MOMZ at the top face of each cell

    # cell statistics of the SDs
    tt = None
    ncell = nz * ny * nx
    N = np.zeros(ncell); M1 = np.zeros(ncell); M2 = np.zeros(ncell); M3 = np.zeros(ncell)
    for f in sdf:
        tt, s = read_sds(f, a.time)
        if len(s["n"]) == 0:
            continue
        i = np.clip(np.floor(s["x"] / DX).astype(np.int64), 0, nx - 1)
        j = np.clip(np.floor(s["y"] / DY).astype(np.int64), 0, ny - 1)
        k = np.clip(np.floor(s["z"] / DZ).astype(np.int64), 0, nz - 1)
        c = (k * ny + j) * nx + i
        r = s["r"] * 1e-6
        N += np.bincount(c, s["n"], ncell)
        M1 += np.bincount(c, s["n"] * r, ncell)
        M2 += np.bincount(c, s["n"] * r * r, ncell)
        M3 += np.bincount(c, s["n"] * r ** 3, ncell)
    vol = DX * DY * DZ
    cloudy = N > 0
    cdnc = N / vol * 1e-6                                     # cm^-3
    lwc = 4.0 / 3.0 * np.pi * DWATR * M3 / vol * 1e3          # g m^-3
    rmean = np.where(cloudy, M1 / np.maximum(N, 1), 0.0)
    rstd = np.sqrt(np.maximum(np.where(cloudy, M2 / np.maximum(N, 1), 0.0) - rmean ** 2, 0.0))
    rmean, rstd = rmean * 1e6, rstd * 1e6                     # um
    zc = (np.arange(nz) + 0.5) * DZ
    kz = np.repeat(np.arange(nz), ny * nx)
    print(f"t = {tt:.0f} s: {int(cloudy.sum())} cells with SDs")

    # adiabatic profiles from the most undiluted cells (5 % largest updrafts among the cloudy cells)
    cl3 = cloudy.reshape(nz, ny, nx) & (lwc.reshape(nz, ny, nx) >= 0.01)
    area = cl3.sum(axis=(1, 2))
    rho_u = np.full(nz, np.nan); t_u = np.full(nz, np.nan); qv_u = np.full(nz, np.nan)
    for k in range(nz):
        if area[k] == 0:
            continue
        wk = w[k][cl3[k]]
        sel = wk >= np.quantile(wk, 0.95)
        rho_u[k] = dens[k][cl3[k]][sel].mean(); t_u[k] = temp[k][cl3[k]][sel].mean(); qv_u[k] = qv[k][cl3[k]][sel].mean()
    k0 = int(np.argmax(area > 0))
    kmax = k0
    while kmax + 1 < nz and area[kmax + 1] >= area[kmax]:
        kmax += 1
    kcb = k0 + int(np.argmax(area[k0:kmax + 1] >= 0.9 * area[kmax]))
    a1 = GRAV / (RDRY * t_u) * (LHV0 * RDRY / (CPDRY * RVAP * t_u) - 1.0)
    a2 = 1.0 / qv_u + LHV0 ** 2 / (CPDRY * RVAP * t_u ** 2)
    rate = np.nan_to_num(a1 / a2)
    ql_ad = np.zeros(nz)
    for k in range(kcb + 1, nz):
        ql_ad[k] = ql_ad[k - 1] + 0.5 * (rate[k] + rate[k - 1]) * DZ
    ktop = np.where(area > 0)[0].max()
    kk = np.arange(kcb, ktop + 1)
    lwc_ad = rho_u[kk] * ql_ad[kk] * 1e3
    cdnc_ad = CDNC_CB * rho_u[kk] / rho_u[kcb]
    print(f"cloud base {zc[kcb]:.0f} m, cloud top {zc[ktop]:.0f} m")

    # CFADs
    zlo, zhi = 1000.0, 5500.0
    zedges = np.arange(zlo, zhi + DZ, DZ)
    panels = [("CDNC [cm$^{-3}$]", cdnc, 0, 1500, (1e-8, 1e-4), "frequency [m$^{-1}$ (cm$^{-3}$)$^{-1}$]", cdnc_ad),
              ("LWC [g m$^{-3}$]", lwc, 0, 10, (1e-6, 1e-2), "frequency [m$^{-1}$ (g m$^{-3}$)$^{-1}$]", lwc_ad),
              ("mean radius [$\\mu$m]", rmean, 0, 20, (1e-6, 1e-3), "frequency [m$^{-1}$ ($\\mu$m)$^{-1}$]", None),
              ("stdev of radius [$\\mu$m]", rstd, 0, 8, (1e-6, 1e-3), "frequency [m$^{-1}$ ($\\mu$m)$^{-1}$]", None)]
    if a.layout == "paper":
        # the layout of the published Fig. 9 at 300 dpi (top row and colour bars; measured in pixels):
        # 1824 x 539 px, axes (x0, y0, x1, y1), colour bars 21 px inside the axes and 7-25 px below the row
        W, H, row = 1824.0, 539.0, 406.0
        boxes = [(119, 3, 518, 375), (537, 3, 936, 375), (965, 3, 1364, 375), (1394, 3, 1792, 375)]
        plt.rcParams.update({"font.size": 4.6, "axes.linewidth": 0.3, "xtick.major.width": 0.3,
                             "ytick.major.width": 0.3, "xtick.major.size": 1.5, "ytick.major.size": 1.5,
                             "xtick.major.pad": 1.5, "ytick.major.pad": 1.5})
        fig = plt.figure(figsize=(W / 300.0, H / 300.0))
        axes = [fig.add_axes([x0 / W, 1 - y1 / H, (x1 - x0) / W, (y1 - y0) / H]) for x0, y0, x1, y1 in boxes]
        caxes = [fig.add_axes([(x0 + 21) / W, 1 - (row + 25) / H, (x1 - x0 - 42) / W, 18 / H]) for x0, y0, x1, y1 in boxes]
        lw_q, lw_a = 0.5, 0.6
    else:
        fig, axes = plt.subplots(1, 4, figsize=(13, 3.6), sharey=True, constrained_layout=True)
        caxes = [None] * 4
        lw_q, lw_a = 0.8, 1.0
    zcell = zc[kz]
    for ax, cax, (label, v, lo, hi, (fmin, fmax), flabel, adia) in zip(axes, caxes, panels):
        edges = np.linspace(lo, hi, 101)
        h, _, _ = np.histogram2d(v[cloudy], zcell[cloudy], bins=[edges, zedges])
        freq = h / (cloudy.sum() * DZ * (edges[1] - edges[0]))
        im = ax.pcolormesh(edges, zedges, np.ma.masked_less_equal(freq.T, 0.0), cmap="jet",
                           norm=matplotlib.colors.LogNorm(fmin, fmax), rasterized=True)
        for q in (25, 50, 75):
            prof = [np.percentile(v[cloudy & (kz == k)], q) if np.any(cloudy & (kz == k)) else np.nan for k in range(nz)]
            ax.plot(prof, zc, color="white", lw=lw_q)
        if adia is not None:
            ax.plot(adia, zc[kk], color="black", lw=lw_a)
        ax.set_xlim(lo, hi); ax.set_ylim(zlo, zhi)
        ax.set_xticks(np.linspace(lo, hi, {1500: 4, 10: 6, 20: 5, 8: 5}[hi]))  # the ticks of the published figure
        ax.set_yticks(np.arange(1000, 5001, 1000))
        if a.layout == "paper":  # keep the last label of a panel off the first one of the next
            ax.get_xticklabels()[-1].set_horizontalalignment("right")
        if a.layout == "paper":  # the variable names are given above the composed figure
            if ax is not axes[0]:
                ax.set_yticklabels([])
            cb = fig.colorbar(im, cax=cax, orientation="horizontal", label=flabel)
            cb.ax.minorticks_off(); cb.outline.set_linewidth(0.3)
        else:
            ax.set_xlabel(label)
            fig.colorbar(im, ax=ax, location="bottom", label=flabel, shrink=0.9)
    axes[0].set_ylabel("z [m]")
    if a.layout != "paper":
        fig.suptitle((a.title + " " if a.title else "") + f"t = {tt:.0f} s")
    fig.savefig(a.out, dpi=150 if a.layout != "paper" else 300)


if __name__ == "__main__":
    main()
