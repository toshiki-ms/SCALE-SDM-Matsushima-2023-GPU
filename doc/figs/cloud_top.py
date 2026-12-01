"""Cloud-top height (highest level with a cell of LWC >= 0.01 g m^-3, LWC = (QC_sd + QR_sd) * DENS_full: cloud and
rain water, without the haze water QH_sd) of every output
of a run, to choose the CFAD time as in the paper: the time when the cloud top first almost reaches its
(local) maximum.

Usage:
  python cloud_top.py RUN_DIR REFSTATE_DIR
"""
import glob
import os
import sys

import netCDF4
import numpy as np

DZ = 50.0


def main():
    run, refdir = sys.argv[1:3]
    hist = sorted(glob.glob(os.path.join(run, "history.pe*.nc")))
    with netCDF4.Dataset(sorted(glob.glob(os.path.join(refdir, "refstate.pe*.nc")))[0]) as d:
        dref = np.asarray(d["DENS_ref"][:], dtype=np.float64)[:, None, None]
    with netCDF4.Dataset(hist[0]) as d:
        times = np.asarray(d["time"][:])
    top = np.zeros(len(times))
    for f in hist:
        with netCDF4.Dataset(f) as d:
            for it in range(len(times)):
                ql = np.asarray(d["QC_sd"][it], dtype=np.float64) + np.asarray(d["QR_sd"][it], dtype=np.float64)
                lwc = ql * (np.asarray(d["DENS"][it], dtype=np.float64) + dref) * 1e3
                k = np.where((lwc >= 0.01).any(axis=(1, 2)))[0]
                if len(k):
                    top[it] = max(top[it], (k.max() + 1) * DZ)
    for t, z in zip(times, top):
        print(f"{t:8.0f} {z:7.0f}")


if __name__ == "__main__":
    main()
