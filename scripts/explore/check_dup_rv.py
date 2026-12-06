"""RVs of the g_from_duplicate_loser stars: counterpart's gaia_source RV vs GALAH, and the duplicate entry's RVs."""
import numpy as np, pandas as pd
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import load_config, path, read_parquet_pd
cfg = load_config(); out = path(cfg["output_dir"])
v = pd.read_parquet(out / "galah_dr4_gaia_dr4_galah_validation.parquet")
v = v[v.correction == "g_from_duplicate_loser"]
m = read_parquet_pd(out / "galah_dr4_gaia_dr4_match.parquet", ["sobject_id", "dr4_duplicate_loser_source_id"])
v = v.merge(m, on="sobject_id")
print("stars", len(v), "with counterpart RV", v.radial_velocity.notna().sum(), "| clean GALAH RV & counterpart RV: median |dRV|",
      round((v.galah_rv - v.radial_velocity)[v.galah_rv_clean].abs().median(), 2), "rv_bad", int(v.rv_bad.sum()))
ids = v.dr4_duplicate_loser_source_id.astype(np.int64).to_numpy()
r, _ = M.fetch(M.root(cfg["dr4_root"]), "AllSourceRvs", ids, None)
r = r.to_pandas().drop_duplicates("source_id").set_index("source_id").reindex(ids)
print("duplicate entries in all_source_rvs:", r.index.notna().sum(), [c for c in r.columns if "radial" in c][:12])
for c in ["radial_velocity", "radial_velocity_single"]:
    if c in r:
        x = r[c].to_numpy(float)
        ok = r.get("radial_velocity_single_is_valid", pd.Series(True, index=r.index)).fillna(False).to_numpy(bool) if c.endswith("single") else np.ones(len(r), bool)
        d = (v.galah_rv.to_numpy() - x)
        print(f"{c}: present {np.isfinite(x).sum()}, valid {int((np.isfinite(x) & ok).sum())}, "
              f"for stars without counterpart RV {int((np.isfinite(x) & ok & v.radial_velocity.isna().to_numpy()).sum())}; "
              f"median |GALAH - it| (valid) {np.nanmedian(np.abs(d[ok])):.2f}")
ok = r.radial_velocity_single_is_valid.fillna(False).to_numpy(bool) & np.isfinite(r.radial_velocity_single.to_numpy(float))
both = ok & v.radial_velocity.notna().to_numpy() & v.galah_rv_clean.to_numpy(bool)
g = v.galah_rv.to_numpy()
dc = np.abs(g - v.radial_velocity.to_numpy(float))[both]; dd = np.abs(g - r.radial_velocity_single.to_numpy(float))[both]
print(f"stars with both + clean GALAH: {both.sum()}; median |GALAH-counterpart| {np.median(dc):.2f}, |GALAH-duplicate| {np.median(dd):.2f}; duplicate closer for {(dd < dc).mean():.2f}")
print("counterpart RV == duplicate RV (|d|<0.01) for", int((np.abs(v.radial_velocity.to_numpy(float) - r.radial_velocity_single.to_numpy(float))[both] < 0.01).sum()))
