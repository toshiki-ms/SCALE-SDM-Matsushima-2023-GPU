"""Fig. 7 of Matsushima et al. (2023): horizontally averaged time-height section of the liquid water
content (LWC) in the warm-bubble case, for the paper's SDM run (A64FX) and the GPU version.

The reading and the LWC are those of plot-qhyd.py in the supplement of the paper
(https://doi.org/10.5281/zenodo.8103378, Phys_performance/Warmbubble):
LWC = QHYD_sd * (DENS + DENS_ref), averaged over x and y, with DENS_ref from the refstate files.

Usage:
  python plot_fig7.py SUPPLEMENT_WARMBUBBLE_DIR GPU_RUN_DIR OUTPUT.png

SUPPLEMENT_WARMBUBBLE_DIR is Phys_performance/Warmbubble of the supplement (sdm/1883577/SD128/history.pe*.nc,
refstate/1885123/SD128/refstate.pe*.nc); GPU_RUN_DIR holds the history (history.pe*.nc or history.zarr) of the warm-bubble case
(scale-rm/test/case/matsu2023-sdm/warmbubble, run.miyabi-gpu.conf, 1 x 4 processes).
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import history_io  # noqa: E402  (the NetCDF files of each process or the Zarr stores)


def main():
    sup, gpu, out = sys.argv[1:4]
    npx, npy = 1, 4
    paper = history_io.grid_xarray(sup + "/sdm/1883577/SD128", npx, npy)
    run = history_io.grid_xarray(gpu, npx, npy)
    ref = history_io.grid_xarray(sup + "/refstate/1885123/SD128", npx, npy, name="refstate")

    runs = [("A64FX (paper, SDM-new128)", paper), ("GH200 (GPU version)", run)]
    lwc = [(ds["QHYD_sd"] * (ds["DENS"] + ref["DENS_ref"])).mean(axis=(2, 3)) for _, ds in runs]

    z = paper["z"]
    vmin, vmax = 0.0, 0.0008
    levels = np.linspace(vmin, vmax, 100 + 1) * 10**3
    cmap = matplotlib.colormaps["turbo"]

    fig = plt.figure(figsize=(10, 2.8), constrained_layout=True)
    axes = fig.subplots(1, 2, sharey=True, sharex=True)
    for ax, (title, ds), q in zip(axes, runs, lwc):
        time = ds["time"].values.astype("timedelta64[ns]").astype(np.float64) / 1e9
        img = ax.contourf(time, z, q.T * 10**3, cmap=cmap, levels=levels)
        ax.set_title(title)
        ax.set_xlim(0, 1800)
        ax.set_ylim(0, 5000)
        ax.set_xlabel("time [s]")
    axes[0].set_ylabel("z [m]")
    fig.colorbar(img, ax=axes, location="right", ticks=np.arange(11) * 0.1, shrink=0.9, label="LWC [g m$^{-3}$]")
    fig.savefig(out, dpi=150)


if __name__ == "__main__":
    main()
