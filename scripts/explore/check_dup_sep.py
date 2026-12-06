"""g_from_duplicate_loser: separation, parallax, pm and G of the counterpart (preferred entry P) vs its duplicate (L)."""
import numpy as np, pandas as pd
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import load_config, path, read_parquet_pd
cfg = load_config(); root = M.root(cfg["dr4_root"]); out = path(cfg["output_dir"])
c = read_parquet_pd(out / "galah_dr4_gaia_dr4_match_corrections.parquet")
c = c[c.correction == "g_from_duplicate_loser"]
P = c.old_gaiadr4_source_id.astype(np.int64).to_numpy(); L = c.duplicate_loser_source_id.astype(np.int64).to_numpy()
cols = ["source_id", "ra", "dec", "parallax", "pmra", "pmdec", "quality_flag", "astrometric_duplicate_source_id", "astrometric_params"]
a, _ = M.fetch(root, "AllSourceAstrometry", np.r_[P, L], cols)
a = a.to_pandas().drop_duplicates("source_id").set_index("source_id")
p, l = a.reindex(P), a.reindex(L)
sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(p.dec.values)) * np.sin(np.radians(l.dec.values)) + np.cos(np.radians(p.dec.values)) * np.cos(np.radians(l.dec.values)) * np.cos(np.radians(p.ra.values - l.ra.values)), -1, 1))) * 3.6e6
print("P-L separation [mas] quantiles:", np.nanpercentile(sep, [0, 10, 50, 90, 100]).round(1))
print("L points to P (astrometric_duplicate_source_id == P):", int((l.astrometric_duplicate_source_id.astype("Int64").to_numpy() == P).sum()), "of", len(P))
print("L astrometric_params:", l.astrometric_params.value_counts().to_dict(), "| P:", p.astrometric_params.value_counts().to_dict())
print("G: P median", round(c.old_dr4_phot_g_mean_mag.median(), 2), "L median", round(c.duplicate_loser_g.median(), 2),
      "| L brighter for", int((c.duplicate_loser_g < c.old_dr4_phot_g_mean_mag).sum()))
