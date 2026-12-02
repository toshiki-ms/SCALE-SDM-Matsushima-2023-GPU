"""Cloud-top height (highest level with a cell of LWC >= 0.01 g m^-3, LWC = (QC_sd + QR_sd) * DENS_full: cloud and
rain water, without the haze water QH_sd) of every output
of a run, to choose the CFAD time as in the paper: the time when the cloud top first almost reaches its
(local) maximum.

Usage:
  python cloud_top.py RUN_DIR REFSTATE_DIR

RUN_DIR holds the history (history.pe*.nc or history.zarr); REFSTATE_DIR holds refstate.zarr or refstate.pe*.nc.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import history_io  # noqa: E402  (the NetCDF files of each process or the Zarr stores)

DZ = 50.0


def main():
    run, refdir = sys.argv[1:3]
    dref = history_io.refstate_profiles(refdir, ["DENS_ref"])["DENS_ref"][:, None, None]
    times = history_io.grid_times(run)
    top = np.zeros(len(times))
    for it in range(len(times)):
        for b in history_io.grid_blocks(run, ("QC_sd", "QR_sd", "DENS"), it):
            lwc = (b["QC_sd"] + b["QR_sd"]) * (b["DENS"] + dref) * 1e3
            k = np.where((lwc >= 0.01).any(axis=(1, 2)))[0]
            if len(k):
                top[it] = max(top[it], (k.max() + 1) * DZ)
    for t, z in zip(times, top):
        print(f"{t:8.0f} {z:7.0f}")


if __name__ == "__main__":
    main()
