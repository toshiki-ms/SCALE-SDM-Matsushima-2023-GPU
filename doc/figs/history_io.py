"""Reading the history of a run in either form: the NetCDF files of each process (history.pe*.nc,
history_sd.pe*.nc) or the Zarr stores of all processes (history.zarr, history_sd.zarr; FILE_HISTORY_FORMAT = 'ZARR').
A Zarr store is used when the run directory has it.

Grid history: grid_times, grid_global (fields of the whole domain), grid_blocks (the fields of each process, or of
the whole domain from a store) and grid_xarray (an xarray dataset of the whole domain).
SD history: sd_sources lists one source per process; open_sd(source) gives a netCDF4 dataset without masking and
scaling, or a view of the store that indexes like it (the store has the process as one more dimension).
Reference state: refstate_profiles reads the vertical profiles from refstate.zarr or refstate.pe*.nc.
"""
import contextlib
import glob
import os

import netCDF4
import numpy as np


def _store(run, name):
    path = os.path.join(run, name + ".zarr")
    return path if os.path.isdir(path) else None


def _files(run, name):
    files = sorted(glob.glob(os.path.join(run, name + ".pe*.nc")))
    if not files:
        raise SystemExit(f"no {name}.zarr or {name}.pe*.nc in {run}")
    return files


def _group(path):
    import zarr
    return zarr.open_group(path, mode="r")


# ------------------------------------------------------------------ grid history

def grid_times(run):
    store = _store(run, "history")
    if store:
        return np.asarray(_group(store)["time"][:])
    with netCDF4.Dataset(_files(run, "history")[0]) as d:
        return np.asarray(d["time"][:])


def grid_blocks(run, names, it):
    """the fields at record it: of each process from the NetCDF files, of the whole domain from a store"""
    store = _store(run, "history")
    if store:
        g = _group(store)
        yield {name: np.asarray(g[name][it], dtype=np.float64) for name in names}
        return
    for f in _files(run, "history"):
        with netCDF4.Dataset(f) as d:
            yield {name: np.asarray(d[name][it], dtype=np.float64) for name in names}


def grid_global(run, names, it, npx, npy):
    """fields of the whole domain at record it ((z, y, x) for 3-D); NetCDF ranks are i + j * npx"""
    store = _store(run, "history")
    if store:
        return next(grid_blocks(run, names, it))
    files = _files(run, "history")
    out = {}
    for name in names:
        rows = []
        for j in range(npy):
            row = []
            for i in range(npx):
                with netCDF4.Dataset(files[i + j * npx]) as d:
                    row.append(np.asarray(d[name][it], dtype=np.float64))
            rows.append(np.concatenate(row, axis=-1))
        out[name] = np.concatenate(rows, axis=-2)
    return out


def grid_xarray(run, npx, npy, name="history"):
    """an xarray dataset of the whole domain (a store, or the NetCDF files combined; ranks i + j * npx)"""
    import xarray as xr
    store = _store(run, name)
    if store:
        return xr.open_zarr(store, consolidated=False)
    files = _files(run, name)
    grid = [[xr.open_dataset(files[i + j * npx], chunks={"time": 1}) for j in range(npy)] for i in range(npx)]
    return xr.combine_nested(grid, concat_dim=["x", "y"])


# ------------------------------------------------------------------ reference state

def refstate_profiles(refdir, names):
    """vertical profiles of the reference state (horizontally uniform): from refstate.zarr, or from the first
    refstate.pe*.nc (the same in every file), in refdir"""
    store = _store(refdir, "refstate")
    if store:
        g = _group(store)
        return {name: np.asarray(g[name][:], dtype=np.float64) for name in names}
    with netCDF4.Dataset(_files(refdir, "refstate")[0]) as d:
        return {name: np.asarray(d[name][:], dtype=np.float64) for name in names}


# ------------------------------------------------------------------ SD history

class _ProcessVar:
    """a variable of the SD store seen as in the NetCDF file of process p (index without the process)"""

    def __init__(self, array, p):
        self._a = array
        self._p = p
        dims = tuple(array.metadata.dimension_names)
        self._pos = dims.index("process") if "process" in dims else None

    def __getitem__(self, key):
        if self._pos is None:
            return self._a[key]
        key = list(key) if isinstance(key, tuple) else [key]
        key += [slice(None)] * max(0, self._pos - len(key))
        return self._a[tuple(key[:self._pos] + [self._p] + key[self._pos:])]

    def __getattr__(self, name):
        attrs = self._a.attrs
        if name in attrs:
            return attrs[name]
        raise AttributeError(name)


class _ProcessView:
    def __init__(self, group, p):
        self._g = group
        self._p = p

    def __getitem__(self, name):
        return _ProcessVar(self._g[name], self._p)


def sd_sources(run):
    """one source per process: a NetCDF file, or (store, process)"""
    store = _store(run, "history_sd")
    if store:
        g = _group(store)
        return [(store, p) for p in range(g["Offset_X"].shape[0])]
    return _files(run, "history_sd")


@contextlib.contextmanager
def open_sd(source):
    if isinstance(source, tuple):
        yield _ProcessView(_group(source[0]), source[1])
        return
    with netCDF4.Dataset(source) as d:
        d.set_auto_maskandscale(False)
        yield d
