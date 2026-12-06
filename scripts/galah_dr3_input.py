"""Crossmatch input for GALAH DR3 (GALAH_DR3_main_allstar_v2.fits), in the same form as the GALAH DR4 input.

Columns: sobject_id; tmass_id (= star_id, the 2MASS designation); gaiadr3_source_id (= dr3_source_id, Gaia eDR3 ids,
identical to Gaia DR3 ids; null as -1 for the 107 rows without one); ra, dec (= ra_dr2, dec_dr2: Gaia DR2 positions,
epoch J2015.5) for rows with an id, 2MASS positions (J2000) for the 107 without: pos_epoch per row; phot_g_mean_mag, bp_rp: raw Gaia DR3 values of
the DR3 id from the KIPAC DR3 mirror (the DR3 catalogue has no G; GALAH DR4 quotes the same raw DR3 values).
Output: inputs/galah_dr3_allstar_ID_ONLY.fits (+ .json sidecar with the source file's sha256).
Usage (compute node): python scripts/galah_dr3_input.py --procs 8
"""
import argparse, collections, hashlib
from multiprocessing import Pool
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.table import Table
from galah_dr4x import dr3_mirror as D3
from galah_dr4x.common import REPO, path, write_sidecar


SRC = "data/raw/galah_dr3/GALAH_DR3_main_allstar_v2.fits"
OUT = "inputs/galah_dr3_allstar_ID_ONLY.fits"


def sha256(f):
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=8); a = ap.parse_args()
    src = path(SRC)
    with fits.open(src, memmap=True) as h:
        d = h[1].data
        t = pd.DataFrame({"sobject_id": np.asarray(d["sobject_id"]).astype(np.int64),
                          "tmass_id": np.char.strip(np.asarray(d["star_id"]).astype(str)),
                          "gaiadr3_source_id": np.asarray(d["dr3_source_id"]).astype(np.int64),
                          "ra": np.asarray(d["ra_dr2"]).astype(float), "dec": np.asarray(d["dec_dr2"]).astype(float)})
    t.loc[t.gaiadr3_source_id <= 0, "gaiadr3_source_id"] = -1
    # ra_dr2/dec_dr2 are Gaia DR2 positions (J2015.5) for rows with an id (median residual 0.000" against DR4 moved to
    # 2015.5 for 3,606 stars with pm > 100 mas/yr) but 2MASS positions (J2000) for the 107 rows without one
    t["pos_epoch"] = np.where(t.gaiadr3_source_id > 0, 2015.5, 2000.0)
    ids = np.unique(t.gaiadr3_source_id[t.gaiadr3_source_id > 0].to_numpy())
    by = collections.defaultdict(list)
    for i, f in zip(ids, D3.file_of(ids)):
        by[f].append(i)
    with Pool(a.procs) as p:
        parts = [x for x in p.imap_unordered(D3.read_file_rows, [(f, np.array(v, np.int64), ["source_id", "phot_g_mean_mag", "bp_rp"])
                                                  for f, v in by.items()], chunksize=4)
                 if x is not None]
    raw = pd.concat(parts, ignore_index=True)[["source_id", "phot_g_mean_mag", "bp_rp"]]
    raw["source_id"] = raw.source_id.astype(np.int64)
    t = t.merge(raw.rename(columns={"source_id": "gaiadr3_source_id"}), on="gaiadr3_source_id", how="left", validate="many_to_one")
    assert len(t) == 588571 and t.sobject_id.is_unique
    out = REPO / OUT; out.parent.mkdir(exist_ok=True)
    Table.from_pandas(t).write(out, overwrite=True)
    counts = {"rows": len(t), "with_dr3_id": int((t.gaiadr3_source_id > 0).sum()), "dr3_ids_found_in_mirror": len(raw),
              "with_g": int(t.phot_g_mean_mag.notna().sum()), "with_bp_rp": int(t.bp_rp.notna().sum()),
              "tmass_id_blank": int((t.tmass_id == "").sum())}
    write_sidecar(out, source=str(src), source_sha256=sha256(src), description=__doc__.split("Usage")[0].strip(), counts=counts)
    print(counts)


if __name__ == "__main__":
    main()
