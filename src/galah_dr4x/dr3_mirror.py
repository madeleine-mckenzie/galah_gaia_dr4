"""Read rows by source_id from the KIPAC Gaia DR3 mirror (HDF5), for diagnostics only.

Layout (inspected 2026-12-03): $OAK/data/gaia/dr3/hdf5/GaiaSource/GaiaSource_<a>-<b>.hdf5, one dataset
per column. <a>-<b> is an inclusive range of HEALPix level-8 (nested) indices; a source's level-8 index
is source_id >> 43 (Gaia source_id convention: level-12 index = source_id >> 35). Read only.
"""
from __future__ import annotations
import collections, functools, os, pathlib
import numpy as np, pandas as pd
import h5py

DEFAULT_ROOT = "$OAK/data/gaia/dr3/hdf5/GaiaSource"


@functools.lru_cache(maxsize=None)
def files(root=DEFAULT_ROOT):
    out = []
    for p in sorted(pathlib.Path(os.path.expandvars(root)).glob("GaiaSource_*.hdf5")):
        a, b = p.stem.split("_")[1].split("-")
        out.append((int(a), int(b), p))
    if not out:
        raise FileNotFoundError(f"no DR3 HDF5 files under {root}")
    return tuple(out)


def file_of(ids, root=DEFAULT_ROOT):
    """Path of the DR3 file holding each source_id."""
    fs = files(root)
    starts = np.array([f[0] for f in fs])
    hp8 = np.asarray(ids, dtype=np.int64) >> 43
    k = np.searchsorted(starts, hp8, side="right") - 1
    ends = np.array([f[1] for f in fs])
    assert np.all((k >= 0) & (hp8 <= ends[k])), "source_id outside every DR3 file range"
    return [fs[i][2] for i in k]


def fetch(ids, columns, root=DEFAULT_ROOT):
    """DataFrame of DR3 gaia_source rows for ids (missing ids are simply absent)."""
    ids = np.asarray(ids, dtype=np.int64)
    by = collections.defaultdict(list)
    for i, f in zip(ids, file_of(ids, root)):
        by[f].append(int(i))
    cols = list(dict.fromkeys(["source_id", *columns]))
    parts = []
    for f, want in by.items():
        with h5py.File(f) as h:
            idx = np.nonzero(np.isin(h["source_id"][:], want))[0]  # sorted -> chunk-wise reads only
            if len(idx):
                parts.append(pd.DataFrame({c: h[c][idx] for c in cols}).assign(dr3_file=f.name))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=cols + ["dr3_file"])


def read_file_rows(args):
    """(file, sorted int64 ids, columns) -> DataFrame of those ids' rows in one DR3 file (None if none).
    Module-level so multiprocessing can pickle it (scripts/fetch_dr3_raw.py, scripts/galah_dr3_input.py)."""
    f, want, cols = args
    with h5py.File(f) as h:
        idx = np.nonzero(np.isin(h["source_id"][:], want))[0]
        return pd.DataFrame({c: h[c][idx] for c in cols}) if len(idx) else None
