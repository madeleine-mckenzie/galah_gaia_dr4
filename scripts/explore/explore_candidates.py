"""Look at the GALAH-validation mismatch candidates in the DR4 mirror. Diagnostic only.

For each candidate (validation_<tag>.parquet mismatch_candidate): every all_source_astrometry row within --radius
arcsec of the DR3 position (moved to J2016 from the DR4 epoch with DR4 pm) with G, parallax, RUWE, duplicate-loser
flag, in_gaia_source; the DR3 astrometry of the GALAH star's DR3 id (parallax, RUWE, G).
For all g_from_duplicate_loser stars (not just candidates): the loser's parallax vs DR3 and vs the counterpart's,
to tell whether the counterpart or DR3 is the odd one out.
Writes <galah interim>/candidates_<tag>_neighbours.csv.
Usage (compute node): python scripts/explore/explore_candidates.py [--tag after]
"""
import argparse, importlib.util
import numpy as np, pandas as pd
from galah_dr4x import dr4_mirror as M, dr3_mirror as D3
from galah_dr4x.common import REPO, load_config, path, read_parquet_pd

spec = importlib.util.spec_from_file_location("xc", REPO / "scripts/xmatch_corrections.py")
xc = importlib.util.module_from_spec(spec); spec.loader.exec_module(xc)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", default="after"); ap.add_argument("--radius", type=float, default=5.0)
    a = ap.parse_args()
    cfg = load_config(); gv = load_config("config/galah_validation.yaml"); gdir = path(gv["interim_dir"])
    root = M.root(cfg["dr4_root"]); bit = cfg["position_match"]["duplicate_loser_bit"]; ep = cfg["position_match"]["dr4_epoch"]
    v = pd.read_parquet(gdir / f"validation_{a.tag}.parquet")
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)

    # ---------- duplicate-loser stars: whose parallax agrees with DR3? ----------
    dl = v[v.correction == "g_from_duplicate_loser"].copy()
    cor = read_parquet_pd(path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_match_corrections.parquet")
    dl = dl.merge(cor[["sobject_id", "duplicate_loser_source_id"]], on="sobject_id", how="left")
    L, _ = M.fetch(root, "AllSourceAstrometry", dl.duplicate_loser_source_id.dropna().astype(np.int64).unique(),
                   ["source_id", "parallax", "parallax_error", "ruwe", "ra", "dec"])
    L = L.to_pandas().drop_duplicates("source_id").set_index("source_id")
    k = dl.duplicate_loser_source_id.astype("Int64")
    dl["L_plx"] = L.parallax.reindex(k).values; dl["L_plx_err"] = L.parallax_error.reindex(k).values
    dl["L_ruwe"] = L.ruwe.reindex(k).values
    dl["P_vs_dr3"] = (dl.parallax - dl.galah_parallax).abs() / np.hypot(dl.parallax_error, dl.galah_parallax_error)
    dl["L_vs_dr3"] = (dl.L_plx - dl.galah_parallax).abs() / np.hypot(dl.L_plx_err, dl.galah_parallax_error)
    dl["P_vs_L"] = (dl.parallax - dl.L_plx).abs() / np.hypot(dl.parallax_error, dl.L_plx_err)
    print(f"g_from_duplicate_loser: {len(dl)}; plx_bad {int(dl.plx_bad.sum())}; loser parallax available {dl.L_plx.notna().sum()}")
    for nm, x in [("all", dl), ("plx_bad", dl[dl.plx_bad]), ("not plx_bad", dl[~dl.plx_bad])]:
        print(f"  {nm:12s} n={len(x):4d}  DR3 RUWE median {x.galah_ruwe.median():.2f} (>1.4: {(x.galah_ruwe > 1.4).mean():.2f})  "
              f"|P-DR3|/sig median {x.P_vs_dr3.median():.1f}  |L-DR3|/sig median {x.L_vs_dr3.median():.1f}  "
              f"|P-L|/sig median {x.P_vs_L.median():.1f}  L closer to DR3 than P: {(x.L_vs_dr3 < x.P_vs_dr3).mean():.2f}")
    print("control: all matched stars, DR3 RUWE > 1.4 fraction:", round((v.galah_ruwe > 1.4).mean(), 3),
          "; plx_bad rate among DR3 RUWE > 5:", round(v[v.galah_ruwe > 5].plx_bad.mean(), 3))
    print(dl[dl.plx_bad][["sobject_id", "galah_ruwe", "galah_parallax", "galah_parallax_error", "parallax", "parallax_error",
                           "L_plx", "L_plx_err", "L_ruwe", "galah_logg", "dr4_abs_g"]].round(3).to_string())

    # ---------- every candidate: neighbourhood in all_source_astrometry ----------
    c = v[v.mismatch_candidate].copy()
    d3 = D3.fetch(c.gaiadr3_source_id.astype(np.int64).values, ["ra", "dec", "parallax", "ruwe", "phot_g_mean_mag"]).drop_duplicates("source_id").set_index("source_id")
    kk = c.gaiadr3_source_id.astype(np.int64)
    c["dr3_ra"], c["dr3_dec"] = d3.ra.reindex(kk).values, d3.dec.reindex(kk).values
    pts = pd.DataFrame({"key": c.sobject_id.values, "ra": c.dr3_ra.values, "dec": c.dr3_dec.values}).dropna()
    near = xc.read_near(root, pts, (a.radius + 1) / 3600)
    ph, _ = M.fetch(root, "AllSourcePhotometry", near.source_id.unique(), ["source_id", "phot_g_mean_mag", "bp_rp"])
    ph = ph.to_pandas().drop_duplicates("source_id").set_index("source_id")
    near["g"] = ph.phot_g_mean_mag.reindex(near.source_id).values; near["bp_rp"] = ph.bp_rp.reindex(near.source_id).values
    near["loser"] = ((near.quality_flag.fillna(0).to_numpy(np.int64) >> bit) & 1).astype(bool)
    near = near.join(c.set_index("sobject_id")[["dr3_ra", "dr3_dec", "gaiadr4_source_id", "galah_phot_g_mean_mag"]], on="key")
    r16, d16 = xc.move(near.ra.values, near.dec.values, near.pmra.values, near.pmdec.values, 2016.0 - ep)
    near["sep_dr3"] = xc.sep_arcsec(near.dr3_ra.values, near.dr3_dec.values, r16, d16)
    near = near[near.sep_dr3 < a.radius]
    near["is_match"] = near.source_id == near.gaiadr4_source_id.astype("Int64")
    near["dG"] = near.galah_phot_g_mean_mag - near.g
    near = near.sort_values(["key", "sep_dr3"])
    near.to_csv(gdir / f"candidates_{a.tag}_neighbours.csv", index=False)
    cols = ["source_id", "is_match", "sep_dr3", "g", "dG", "bp_rp", "parallax", "ruwe", "loser", "in_gaia_source",
            "astrometric_duplicate_source_id"]
    for r in c[c.correction != "g_from_duplicate_loser"].sort_values("category").itertuples():
        s = d3.loc[int(r.gaiadr3_source_id)]
        print(f"\n== {r.sobject_id} {r.tmass_id} [{r.category}; {r.suspect_reasons}] GALAH G {r.galah_phot_g_mean_mag:.2f} "
              f"logg {r.galah_logg:.2f} | DR3 {int(r.gaiadr3_source_id)} plx {s.parallax:.2f} ruwe {s.ruwe:.1f} | "
              f"match {r.gaiadr4_source_id} G {r.dr4_g_any:.2f} plx {r.parallax:.2f} drv {r.drv:.1f}")
        print(near[near.key == r.sobject_id][cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
