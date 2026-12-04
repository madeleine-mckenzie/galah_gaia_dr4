"""Step 5b: per-star neighbour summary and possible_blend flag from the neighbours.py parts.

Output <output_dir>/galah_dr4_gaia_dr4_neighbours.parquet, one row per GALAH star (all 917,588; null
for unmatched stars and for targets not in all_source), columns:
  target_g                    G of the DR4 counterpart (its duplication loser's G if it has none)
  nb_n_r<r>                   DR4 neighbours within r arcsec (all_source + unmatched SEA components)
  nb_n_sea_r<max>             of which SEA-only components
  nb_n_nog_r<max>             neighbours without G (not in the flux sums)
  nb_flux_ratio_r<r>          sum over neighbours within r of 10^(-0.4 (G_nb - G_target))
  nb_nearest_sep_arcsec, nb_nearest_dg (G_nb - G_target), nb_nearest_source_id, nb_nearest_origin
  nb_brightest_dg, nb_brightest_sep_arcsec   brightest neighbour within max radius
  possible_blend              nb_flux_ratio_r<blend_radius> >= blend_min_flux_ratio (null if target_g is null)
Radii and thresholds: config/xmatch.yaml, neighbours.

Also <output_dir>/galah_dr4_gaia_dr4_blends.parquet, one row per (GALAH star, DR4 neighbour within
max_radius_arcsec): both stars' G, BP-RP, parallax and proper motion (with errors), separation, position
angle (east of north, neighbour seen from the target), dg = G_nb - G_target, flux_ratio, plx_diff_sigma
(|parallax difference| / combined error), pm_diff_mas_yr, within_blend_radius, and whether DR4 itself
lists the pair in nss_resolved_pair or optical_pair. Input for spectral disentangling of blended spectra.

Usage: python scripts/neighbours_assemble.py
"""
import argparse, json
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from galah_dr4x.common import load_config, path, read_parquet_pd, write_sidecar


def rtag(r):
    return f"r{r:g}".replace(".", "p")


def write_blends(cfg, nb, m):
    nc = cfg["neighbours"]; tdir = path(cfg["output_dir"]) / cfg["tables"]["output_subdir"]
    ast = ["parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe"]
    ta = read_parquet_pd(tdir / "all_source_astrometry.parquet", columns=["source_id", *ast]).drop_duplicates("source_id")
    tp = read_parquet_pd(tdir / "all_source_photometry.parquet", columns=["source_id", "bp_rp"]).drop_duplicates("source_id")
    tgt = ta.merge(tp, on="source_id", how="outer", validate="one_to_one")
    tgt = tgt.rename(columns={"source_id": "target_source_id", **{c: f"target_{c}" for c in [*ast, "bp_rp"]}})
    tgt["target_source_id"] = tgt.target_source_id.astype(np.int64)
    b = nb.drop(columns=["flux", "dg"]).merge(tgt, on="target_source_id", how="left", validate="many_to_one")
    assert len(b) == len(nb)
    b["dg"] = b.nb_g - b.target_g
    b["flux_ratio"] = 10 ** (-0.4 * b.dg)
    b["plx_diff_sigma"] = (b.nb_parallax - b.target_parallax).abs() / np.hypot(b.nb_parallax_error, b.target_parallax_error)
    b["pm_diff_mas_yr"] = np.hypot(b.nb_pmra - b.target_pmra, b.nb_pmdec - b.target_pmdec)
    b["within_blend_radius"] = b.sep_arcsec <= nc["blend_radius_arcsec"]
    # pairs DR4 itself published (either order)
    for t in ["nss_resolved_pair", "optical_pair"]:
        d = read_parquet_pd(tdir / f"{t}.parquet", columns=["source_id", "source_id_secondary"]).dropna()
        key = set(zip(d.source_id.astype(np.int64), d.source_id_secondary.astype(np.int64)))
        key |= {(y, x) for x, y in key}
        nbid = b.nb_source_id.astype("Int64").fillna(-1).astype(np.int64)
        b[f"in_dr4_{t}"] = [(x, y) in key for x, y in zip(b.target_source_id, nbid)]
    mm = m.dropna(subset=["gaiadr4_source_id"]).astype({"gaiadr4_source_id": np.int64})
    b = mm.merge(b, left_on="gaiadr4_source_id", right_on="target_source_id", how="inner", validate="many_to_many")
    b = b.drop(columns=["target_source_id"]).sort_values(["sobject_id", "sep_arcsec"])
    b["sobject_id"] = b.sobject_id.astype(np.int64)
    lead = ["sobject_id", "gaiadr4_source_id", "nb_source_id", "origin", "sep_arcsec", "pa_deg", "within_blend_radius",
            "target_g", "nb_g", "dg", "flux_ratio", "target_bp_rp", "nb_bp_rp", "plx_diff_sigma", "pm_diff_mas_yr",
            "in_dr4_nss_resolved_pair", "in_dr4_optical_pair"]
    b = b[lead + [c for c in b.columns if c not in lead]]
    f = path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_blends.parquet"
    pq.write_table(pa.Table.from_pandas(b, preserve_index=False), f, compression="zstd")
    write_sidecar(f, neighbours=nc, rows=len(b), stars=int(b.sobject_id.nunique()),
                  within_blend_radius_rows=int(b.within_blend_radius.sum()),
                  description="one row per (GALAH star, DR4 neighbour within max_radius_arcsec); see "
                              "scripts/neighbours_assemble.py")
    return len(b)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    a = ap.parse_args()
    cfg = load_config(a.config); nc = cfg["neighbours"]
    idir = path(cfg["interim_dir"]) / "neighbours"
    parts = sorted(idir.glob("part_*.parquet"))
    metas = [json.loads(open(str(f) + ".json").read()) for f in parts]
    n_tasks = {mm["n_tasks"] for mm in metas}
    assert len(n_tasks) == 1 and len(parts) == n_tasks.pop(), "missing or mixed neighbour parts"
    assert not any(mm.get("max_regions") for mm in metas), "test parts present"
    p = pd.concat([read_parquet_pd(f) for f in parts], ignore_index=True)
    R = nc["max_radius_arcsec"]
    tg = p.groupby("target_source_id").target_g.first()
    nb = p[p.origin != "none"].copy()
    nb["flux"] = 10 ** (-0.4 * (nb.nb_g - nb.target_g))
    nb["dg"] = nb.nb_g - nb.target_g
    res = pd.DataFrame({"target_g": tg})
    for r in nc["radii_arcsec"]:
        w = nb[nb.sep_arcsec <= r]
        res[f"nb_n_{rtag(r)}"] = w.groupby("target_source_id").size().reindex(res.index).fillna(0).astype("int16")
        fr = w.groupby("target_source_id").flux.sum(min_count=0).reindex(res.index).fillna(0.0)
        res[f"nb_flux_ratio_{rtag(r)}"] = fr.where(res.target_g.notna())
    res[f"nb_n_sea_{rtag(R)}"] = nb[nb.origin == "sea"].groupby("target_source_id").size().reindex(res.index).fillna(0).astype("int16")
    res[f"nb_n_nog_{rtag(R)}"] = nb[nb.nb_g.isna()].groupby("target_source_id").size().reindex(res.index).fillna(0).astype("int16")
    near = nb.sort_values("sep_arcsec").groupby("target_source_id").first()
    res["nb_nearest_sep_arcsec"] = near.sep_arcsec.reindex(res.index)
    res["nb_nearest_dg"] = near.dg.reindex(res.index)
    res["nb_nearest_source_id"] = near.nb_source_id.astype("Int64").reindex(res.index)
    res["nb_nearest_origin"] = near.origin.reindex(res.index)
    br = nb.dropna(subset=["nb_g"]).sort_values("nb_g").groupby("target_source_id").first()
    res["nb_brightest_dg"] = br.dg.reindex(res.index)
    res["nb_brightest_sep_arcsec"] = br.sep_arcsec.reindex(res.index)
    fcol = f"nb_flux_ratio_{rtag(nc['blend_radius_arcsec'])}"
    assert fcol in res, "blend_radius_arcsec must be one of radii_arcsec"
    res["possible_blend"] = (res[fcol] >= nc["blend_min_flux_ratio"]).astype("boolean").where(res[fcol].notna())

    m = read_parquet_pd(path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_match.parquet", columns=["sobject_id", "gaiadr4_source_id"])
    res.index = pd.Index(res.index.astype(np.int64), name="gaiadr4_source_id").astype("Int64")
    out = m.merge(res.reset_index(), on="gaiadr4_source_id", how="left", validate="many_to_one")
    assert len(out) == len(m) and out.sobject_id.is_unique
    out["sobject_id"] = out.sobject_id.astype(np.int64)
    blends = write_blends(cfg, nb, m)
    f = path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_neighbours.parquet"
    pq.write_table(pa.Table.from_pandas(out, preserve_index=False), f, compression="zstd")
    matched = out.gaiadr4_source_id.notna()
    counts = {"stars": len(out), "matched": int(matched.sum()), "with_target_g": int(out.target_g.notna().sum()),
              "possible_blend": int(out.possible_blend.fillna(False).sum()), "blend_pairs_rows": blends,
              **{f"with_neighbour_{rtag(r)}": int((out[f"nb_n_{rtag(r)}"] > 0).sum()) for r in nc["radii_arcsec"]}}
    write_sidecar(f, neighbours=nc, counts=counts, parts=len(parts),
                  description=__doc__.split("Usage")[0].strip())
    print(json.dumps(counts, indent=1))


if __name__ == "__main__":
    main()
