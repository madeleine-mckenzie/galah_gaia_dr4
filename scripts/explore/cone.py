"""List DR4 all_source_astrometry rows (with photometry) around given positions. Diagnostic only.
Positions are moved from DR4's epoch (J2017.5) to --epoch with DR4 proper motions before measuring separations.
Usage (compute node): python scripts/explore/cone.py --epoch 2000 --radius 10 NAME:RA:DEC [NAME:RA:DEC ...]
"""
import argparse, importlib.util
import numpy as np, pandas as pd
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import REPO, load_config

spec = importlib.util.spec_from_file_location("xc", REPO / "scripts/xmatch_corrections.py")
xc = importlib.util.module_from_spec(spec); spec.loader.exec_module(xc)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("pos", nargs="+")
    ap.add_argument("--epoch", type=float, default=2000.0); ap.add_argument("--radius", type=float, default=10.0)
    a = ap.parse_args()
    cfg = load_config(); root = M.root(cfg["dr4_root"]); ep = cfg["position_match"]["dr4_epoch"]
    bit = cfg["position_match"]["duplicate_loser_bit"]
    pts = pd.DataFrame([dict(key=p.split(":")[0], ra=float(p.split(":")[1]), dec=float(p.split(":")[2])) for p in a.pos])
    near = xc.read_near(root, pts, (a.radius + 2) / 3600)
    ph, _ = M.fetch(root, "AllSourcePhotometry", near.source_id.unique(), ["source_id", "phot_g_mean_mag", "bp_rp"])
    ph = ph.to_pandas().drop_duplicates("source_id").set_index("source_id")
    near["g"] = ph.phot_g_mean_mag.reindex(near.source_id).values; near["bp_rp"] = ph.bp_rp.reindex(near.source_id).values
    near["loser"] = ((near.quality_flag.fillna(0).to_numpy(np.int64) >> bit) & 1).astype(bool)
    near = near.join(pts.set_index("key").rename(columns={"ra": "c_ra", "dec": "c_dec"}), on="key")
    r, d = xc.move(near.ra.values, near.dec.values, near.pmra.values, near.pmdec.values, a.epoch - ep)
    near["sep"] = xc.sep_arcsec(near.c_ra.values, near.c_dec.values, r, d)
    near = near[near.sep < a.radius].sort_values(["key", "sep"])
    pd.set_option("display.width", 250)
    print(near[["key", "source_id", "sep", "g", "bp_rp", "parallax", "pmra", "pmdec", "ruwe", "loser", "in_gaia_source",
                "astrometric_duplicate_source_id"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
