"""Fig. 6 of Matsushima et al. (2023, GMD 16, 6211): positions of the super-droplets in the y-z
plane of the warm-bubble case, coloured by their initial y coordinate (Y).

Usage:
  python plot_fig6.py --out PNG [--times 600 1200] [--yrange 0 5000] [--Yrange 1000 4000] RUN_DIR

RUN_DIR holds the SD history (history_sd.pe*.nc or history_sd.zarr) of a run with SDM_FLAG_tracking = .true.,
SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED = .false. and an output at t = 0 (HISTORY_ITEM name='SD').
An SD is identified by (IRank, ID); its Y is its y at the first output time. Positions are decoded
as in sdm_history_write: the SDs of block b are stored one after the other (NSDB(step, b)), and
coordinate = Offset(b) + value * scale_factor / QGRID.
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import history_io  # noqa: E402  (the NetCDF files of each process or the Zarr stores)


def read_step(src, step):
    with history_io.open_sd(src) as d:
        nsdb = np.asarray(d["NSDB"][step, :], dtype=np.int64)
        n = int(nsdb.sum())
        blk = np.repeat(np.arange(len(nsdb)), nsdb)
        out = {"time": float(d["time"][step])}
        for c, off in (("Y", "Offset_Y"), ("Z", "Offset_Z")):
            v = d[c]
            raw = np.asarray(v[step, :n], dtype=np.float64)
            out[c] = np.asarray(d[off][:], dtype=np.float64)[blk] + raw * float(v.scale_factor) / float(v.QGRID)
        out["key"] = (np.asarray(d["IRank"][step, :n], dtype=np.int64) << 32) | np.asarray(d["ID"][step, :n], dtype=np.int64)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--times", type=float, nargs="+", default=[600.0, 1200.0])
    ap.add_argument("--yrange", type=float, nargs=2, default=[0.0, 5000.0])
    ap.add_argument("--Yrange", type=float, nargs=2, default=[1000.0, 4000.0])
    ap.add_argument("--title", default="")
    ap.add_argument("--style", choices=["paper", "smooth"], default="paper",
                    help="paper: 12 bands of 250 m on black as in the published figure; smooth: continuous colours")
    ap.add_argument("--layout", choices=["free", "paper"], default="free",
                    help="paper: the panel sizes and positions of the published figure (to put both together)")
    ap.add_argument("run")
    a = ap.parse_args()

    files = history_io.sd_sources(a.run)
    with history_io.open_sd(files[0]) as d:
        times = np.asarray(d["time"][:])
    steps = [int(np.argmin(abs(times - t))) for t in a.times]

    # initial y of every SD (all processes)
    keys, Y0 = [], []
    for f in files:
        s = read_step(f, 0)
        keys.append(s["key"]); Y0.append(s["Y"])
    keys = np.concatenate(keys); Y0 = np.concatenate(Y0)
    order = np.argsort(keys); keys, Y0 = keys[order], Y0[order]
    print(f"t = {times[0]:.0f} s: {len(keys)} SDs, unique keys: {len(np.unique(keys)) == len(keys)}")

    if a.layout == "paper":
        # the layout of one row of the published Fig. 6 (label-Y.png of the supplement; measured in pixels):
        # 3795 x 1417 px, axes (x0, y0, x1, y1), colour bar (x0, y0, x1, y1), titles at y = 62-101 px
        W, H, dpi = 3795.0, 1417.0, 300.0
        boxes = [(455, 175, 1555, 1300), (2178, 175, 3278, 1300)]
        plt.rcParams.update({"font.size": 9.5, "axes.linewidth": 0.8})
        fig = plt.figure(figsize=(W / dpi, H / dpi))
        axes = np.array([[fig.add_axes([x0 / W, 1 - y1 / H, (x1 - x0) / W, (y1 - y0) / H]) for x0, y0, x1, y1 in boxes]])
        cax = fig.add_axes([3465 / W, 1 - 961 / H, 16 / W, (961 - 493) / H])
        msize = 0.45
    else:
        fig, axes = plt.subplots(1, len(steps), figsize=(5.0 * len(steps), 4.2), sharey=True,
                                 constrained_layout=True, squeeze=False)
        cax, msize, dpi = None, 0.15, 200
    if a.style == "paper":  # Lagrange label Y in 250 m bands, colours of label-Y.png (supplement)
        cmap = matplotlib.colors.ListedColormap(
            ["#ffffff", "#ff0000", "#00e000", "#0000ff", "#ffff00", "#ff00ff",
             "#00ffff", "#a8a8ff", "#b08050", "#ff80c0", "#8058b0", "#ffc080"])
        norm = matplotlib.colors.BoundaryNorm(np.linspace(a.Yrange[0], a.Yrange[1], 13), cmap.N)
        fig.patch.set_facecolor("black")
        for ax in axes[0]:
            ax.set_facecolor("black")
            ax.tick_params(colors="white"); ax.xaxis.label.set_color("white"); ax.yaxis.label.set_color("white")
            ax.title.set_color("white")
            for sp in ax.spines.values():
                sp.set_color("white")
    else:
        cmap, norm = "turbo", matplotlib.colors.Normalize(*a.Yrange)
    for ax, st in zip(axes[0], steps):
        y, z, k = [], [], []
        for f in files:
            s = read_step(f, st)
            y.append(s["Y"]); z.append(s["Z"]); k.append(s["key"])
        y, z, k = np.concatenate(y), np.concatenate(z), np.concatenate(k)
        pos = np.searchsorted(keys, k)
        found = (pos < len(keys)) & (keys[np.minimum(pos, len(keys) - 1)] == k)
        Y = np.where(found, Y0[np.minimum(pos, len(keys) - 1)], np.nan)
        sel = found & (Y >= a.Yrange[0]) & (Y <= a.Yrange[1]) & (y >= a.yrange[0]) & (y <= a.yrange[1])
        print(f"t = {times[st]:.0f} s: {len(k)} SDs, {int((~found).sum())} without an initial position, "
              f"{int(sel.sum())} shown")
        idx = np.argsort(Y[sel])  # draw high Y last
        sc = ax.scatter(y[sel][idx], z[sel][idx], c=Y[sel][idx], s=msize, lw=0, cmap=cmap, norm=norm,
                        rasterized=True)
        ax.set_xlim(*a.yrange); ax.set_ylim(0, 5000)
        if a.layout != "paper":  # the published figure has no axis titles
            ax.set_xlabel("y [m]")
        if a.layout == "paper":  # titles where the published figure has them
            x0 = ax.get_position().x0
            fig.text(x0 - (455 - 106) / W, 1 - 82 / H, f"time: {times[st]:.1f} s", color="white", fontsize=12, va="center")
            fig.text(ax.get_position().x0 + ax.get_position().width / 2, 1 - 82 / H, a.title, color="white",
                     fontsize=12, va="center", ha="center")
        else:
            ax.set_title(f"{a.title} t = {times[st]:.0f} s".strip(), color="white" if a.style == "paper" else None)
    if a.layout != "paper":
        axes[0, 0].set_ylabel("z [m]", color="white" if a.style == "paper" else None)
    if cax is not None:
        cb = fig.colorbar(sc, cax=cax, label="Lagrange label Y [m]")
    else:
        cb = fig.colorbar(sc, ax=axes, location="right", shrink=0.8, label="initial y, Y [m]")
    if a.style == "paper":
        cb.ax.yaxis.label.set_color("white"); cb.ax.tick_params(colors="white")
    fig.savefig(a.out, dpi=dpi, facecolor=fig.get_facecolor())


if __name__ == "__main__":
    main()
