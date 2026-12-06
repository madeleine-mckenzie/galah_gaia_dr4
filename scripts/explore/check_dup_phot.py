"""Why does the preferred entry P have a faint G? Compare all_source_photometry of P and its duplicate L (transit counts)."""
import numpy as np, pandas as pd
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import load_config, path, read_parquet_pd
cfg = load_config(); root = M.root(cfg["dr4_root"]); out = path(cfg["output_dir"])
c = read_parquet_pd(out / "galah_dr4_gaia_dr4_match_corrections.parquet")
c = c[c.correction == "g_from_duplicate_loser"]
P = c.old_gaiadr4_source_id.astype(np.int64).to_numpy(); L = c.duplicate_loser_source_id.astype(np.int64).to_numpy()
t, _ = M.fetch(root, "AllSourcePhotometry", np.r_[P[:1], L[:1]], None)
cols = [x for x in t.column_names if x in ("source_id", "phot_g_mean_mag", "phot_g_n_obs", "phot_bp_n_obs", "phot_rp_n_obs",
        "phot_g_mean_flux_over_error", "phot_bp_rp_excess_factor", "ipd_frac_multi_peak", "phot_g_mean_flux")]
print("columns:", [x for x in t.column_names if "n_obs" in x or "excess" in x][:10])
t, _ = M.fetch(root, "AllSourcePhotometry", np.r_[P, L], cols)
t = t.to_pandas().drop_duplicates("source_id").set_index("source_id")
p, l = t.reindex(P), t.reindex(L)
for col in [x for x in cols if x != "source_id"]:
    print(f"{col:30s} P median {np.nanmedian(p[col].astype(float)):10.3f}   L median {np.nanmedian(l[col].astype(float)):10.3f}")
if "phot_g_n_obs" in cols:
    tot = p.phot_g_n_obs.values + l.phot_g_n_obs.values
    fP = p.phot_g_n_obs.values / tot
    print("fraction of G transits on P: quantiles", np.nanpercentile(fP, [10, 50, 90]).round(2))
    # if P and L were each a fraction of the same star's flux split by window, flux_P + flux_L ~ GALAH flux?
fsum = -2.5 * np.log10(10 ** (-0.4 * p.phot_g_mean_mag.values) + 10 ** (-0.4 * l.phot_g_mean_mag.values))
print("GALAH G - G(L):", np.nanmedian(c.galah_g.values - l.phot_g_mean_mag.values).round(3),
      "| GALAH G - G(P+L summed):", np.nanmedian(c.galah_g.values - fsum).round(3))
