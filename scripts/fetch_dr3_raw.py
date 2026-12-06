"""Raw Gaia DR3 gaia_source values for every GALAH DR3 id, from the KIPAC DR3 mirror.

Why: GALAH DR4 allstar's `parallax` is not the raw DR3 value (it is ~0.04 mas larger: consistent with the
Lindegren et al. 2021 zero-point correction), so DR3-vs-DR4 comparisons need the raw DR3 values.
Output: <galah interim>/dr3_raw.parquet (one row per distinct GALAH gaiadr3_source_id found in DR3).
Usage (compute node, Slurm): python scripts/fetch_dr3_raw.py --procs 8
"""
import argparse, collections
from multiprocessing import Pool
import numpy as np, pandas as pd, h5py
from galah_dr4x import dr3_mirror as D3
from galah_dr4x.common import load_config, path, read_parquet_pd, write_sidecar

COLS = ["source_id", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ruwe", "astrometric_params_solved"]


def one(args):
    f, want = args
    with h5py.File(f) as h:
        sid = h["source_id"][:]
        idx = np.nonzero(np.isin(sid, want))[0]
        return pd.DataFrame({c: h[c][idx] for c in COLS}) if len(idx) else None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=8); a = ap.parse_args()
    cfg = load_config(); gv = load_config("config/galah_validation.yaml")
    m = read_parquet_pd(path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_match.parquet", ["gaiadr3_source_id"])
    ids = np.unique(m.gaiadr3_source_id.dropna().to_numpy(np.int64))
    by = collections.defaultdict(list)
    for i, f in zip(ids, D3.file_of(ids)):
        by[f].append(i)
    jobs = [(f, np.array(v, dtype=np.int64)) for f, v in by.items()]
    print(f"{len(ids):,} ids in {len(jobs)} DR3 files", flush=True)
    with Pool(a.procs) as p:
        parts = [x for x in p.imap_unordered(one, jobs, chunksize=4) if x is not None]
    d = pd.concat(parts, ignore_index=True).rename(columns={"source_id": "gaiadr3_source_id"})
    d["gaiadr3_source_id"] = d.gaiadr3_source_id.astype(np.int64)
    out = path(gv["interim_dir"]) / "dr3_raw.parquet"
    d.to_parquet(out, index=False)
    write_sidecar(out, description=__doc__.split("Usage")[0].strip(), counts={"ids": len(ids), "found": len(d)})
    print(f"wrote {out}: {len(d):,} of {len(ids):,} ids found", flush=True)


if __name__ == "__main__":
    main()
