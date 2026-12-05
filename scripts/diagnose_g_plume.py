"""Diagnose the "G plume": id matches whose DR4 counterpart is much fainter than the GALAH (DR3) G.

For every matched star with g_diff_galah_minus_dr4 < -plume_dg (DR4 fainter) this records:
  group       sea       counterpart is a gaia_source_environment (SEA) component
              blend     possible_blend = True
              noblend   possible_blend = False
              null      possible_blend null, not SEA
  same_pos    Dr3Neighbourhood angular_distance < 100 mas (the faint source sits at the DR3 position)
  SEA parent  parent_source_id, its G (all_source_photometry), |G_parent - G_galah|, distance_to_parent_source
  bright      every all_source_astrometry source within search_arcsec of the counterpart (mirror read, no
              exclusions) with |G - G_galah| < g_tol: id, separation, quality_flag, duplicate loser?,
              spurious?, in_gaia_source, and whether it is a GALAH counterpart already. Separation from the
              DR3 position (J2016.0, DR3 mirror) after moving the DR4 position to J2016.0.
Writes data/interim/xmatch/plume_diagnosis.parquet (one row per (plume star, bright candidate), or one row
with null candidate) and prints a summary. Diagnostic only: changes nothing.

Usage (compute node): python scripts/diagnose_g_plume.py
"""
import argparse, collections, json
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds
import astropy.units as u
from astropy_healpix import HEALPix
from galah_dr4x import dr4_mirror as M, dr3_mirror as D3
from galah_dr4x.common import load_config, path, read_parquet_pd, write_sidecar

MAS_PER_DEG = 3.6e6


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def sep_arcsec(ra1, de1, ra2, de2):
    return np.degrees(2 * np.arcsin(np.linalg.norm(unit(ra1, de1) - unit(ra2, de2), axis=1) / 2)) * 3600


def box(ras, decs, half):
    expr = None
    for ra, de in zip(ras, decs):
        w = half / max(np.cos(np.radians(de)), 1e-3)
        e = (pc.field("dec") > de - half) & (pc.field("dec") < de + half)
        lo, hi = ra - w, ra + w
        if lo < 0:
            e = e & ((pc.field("ra") > lo + 360) | (pc.field("ra") < hi))
        elif hi > 360:
            e = e & ((pc.field("ra") > lo) | (pc.field("ra") < hi - 360))
        else:
            e = e & (pc.field("ra") > lo) & (pc.field("ra") < hi)
        expr = e if expr is None else expr | e
    return expr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plume-dg", type=float, default=0.3, help="DR4 fainter than GALAH G by more than this")
    ap.add_argument("--g-tol", type=float, default=0.3)
    ap.add_argument("--search-arcsec", type=float, default=3.0)
    a = ap.parse_args()
    cfg = load_config(); root = M.root(cfg["dr4_root"]); bit = cfg["position_match"]["duplicate_loser_bit"]
    out = path(cfg["output_dir"])
    m = read_parquet_pd(out / "galah_dr4_gaia_dr4_match.parquet")
    nb = read_parquet_pd(out / "galah_dr4_gaia_dr4_neighbours.parquet", ["sobject_id", "possible_blend", "target_g",
                                                                        "nb_brightest_dg", "nb_brightest_sep_arcsec"])
    m = m.merge(nb, on="sobject_id", how="left", validate="one_to_one")
    matched = m.gaiadr4_source_id.notna()
    for c in ["dr4_ra", "dr4_dec", "dr4_phot_g_mean_mag"]:
        m[c] = pd.to_numeric(m[c])
    p = m[matched & (m.g_diff_galah_minus_dr4 < -a.plume_dg)].copy()
    p["same_pos"] = p.match_angular_distance_mas < 100
    se_ids = read_parquet_pd(out / "tables/gaia_source_environment.parquet", ["sobject_id", "source_id"])
    sea = p.sobject_id.isin(se_ids.sobject_id) & ~p.dr4_in_gaia_source.astype("boolean").fillna(False)
    pb = p.possible_blend.astype("boolean")
    p["group"] = np.select([sea.to_numpy(bool), pb.eq(True).fillna(False).to_numpy(bool), pb.eq(False).fillna(False).to_numpy(bool)],
                           ["sea", "blend", "noblend"], "null")
    p["dg_bin"] = pd.cut(-p.g_diff_galah_minus_dr4, [a.plume_dg, 1, 3, 99], labels=[f"{a.plume_dg}-1", "1-3", ">3"])
    print(f"matched {matched.sum()}, DR4 fainter by > {a.plume_dg}: {len(p)}; low_confidence among them "
          f"{int(p.low_confidence.sum())} (of {int(m.low_confidence.sum())} in total)")
    print(pd.crosstab([p.match_method, p.group, p.same_pos], p.dg_bin, margins=True).to_string())
    print("DR4 brighter by > plume_dg:", int((matched & (m.g_diff_galah_minus_dr4 > a.plume_dg)).sum()))

    # ---- SEA parents ------------------------------------------------------------------------------
    se = read_parquet_pd(out / "tables/gaia_source_environment.parquet",
                         ["sobject_id", "source_id", "parent_source_id", "matched", "distance_to_parent_source",
                          "phot_g_mean_mag", "parent_env_flag", "matched_to_parent"])
    p = p.merge(se.rename(columns={"source_id": "sea_source_id", "phot_g_mean_mag": "sea_g", "matched": "sea_matched"}),
                on="sobject_id", how="left", validate="one_to_one")
    par = p.parent_source_id.dropna().astype(np.int64).unique()
    ph, _ = M.fetch(root, "AllSourcePhotometry", par, ["source_id", "phot_g_mean_mag", "bp_rp"])
    pa_, _ = M.fetch(root, "AllSourceAstrometry", par, ["source_id", "in_gaia_source", "quality_flag", "ruwe"])
    ph = ph.to_pandas().set_index("source_id"); pa_ = pa_.to_pandas().set_index("source_id")
    pid = p.parent_source_id.astype("Int64")
    p["parent_g"] = ph.phot_g_mean_mag.reindex(pid.fillna(-1).astype(np.int64)).values
    p["parent_in_gaia_source"] = pa_.in_gaia_source.reindex(pid.fillna(-1).astype(np.int64)).values
    p["parent_dg"] = p.parent_g - p.phot_g_mean_mag
    used = set(m.loc[matched, "gaiadr4_source_id"].astype(np.int64))
    p["parent_is_galah_counterpart"] = [bool(pd.notna(x) and int(x) in used) for x in pid]
    s = p[p.group == "sea"]
    print(f"\nSEA-only counterparts in plume: {len(s)}; all matches with a gaia_source_environment row: {int(m.sobject_id.isin(se_ids.sobject_id).sum())}")
    print(f"  parent G found {s.parent_g.notna().sum()}, |parent G - GALAH G| < {a.g_tol}: {(s.parent_dg.abs() < a.g_tol).sum()}, "
          f"parent already a GALAH counterpart: {s.parent_is_galah_counterpart.sum()}")
    print("  distance_to_parent_source [mas?] quantiles:", s.distance_to_parent_source.quantile([0, .5, .9, 1]).round(3).tolist())
    print("  parent_dg quantiles:", s.parent_dg.quantile([0, .05, .5, .95, 1]).round(3).tolist())

    # ---- bright sources near the counterpart (mirror, no exclusions) -------------------------------
    t = p[p.group != "sea"]
    asa = root / M.TABLES["AllSourceAstrometry"]; asp = root / M.TABLES["AllSourcePhotometry"]
    labels = M.regions(str(asa)); hp = HEALPix(nside=2**12, order="nested")
    by = collections.defaultdict(list)
    for r_ in t.itertuples():
        pix = int(hp.lonlat_to_healpix(r_.dr4_ra * u.deg, r_.dr4_dec * u.deg))
        for q in {pix, *[int(x) for x in np.ravel(hp.neighbours(pix)) if x >= 0]}:
            rr = M.region_of(q << 35, labels)
            if rr:
                by[rr].append(r_.Index)
    cols = ["source_id", "ra", "dec", "pmra", "pmdec", "quality_flag", "astrometric_duplicate_source_id",
            "spurious_class", "in_gaia_source", "ruwe"]
    half = a.search_arcsec / 3600
    got = []
    for k, (rr, idx) in enumerate(sorted(by.items())):
        idx = sorted(set(idx)); sub = t.loc[idx]
        for c0 in range(0, len(sub), 300):
            ss = sub.iloc[c0:c0 + 300]
            tab = ds.dataset(str(asa / "data" / f"region={rr}"), format="parquet").to_table(
                columns=cols, filter=box(ss.dr4_ra.values, ss.dr4_dec.values, half)).to_pandas(
                types_mapper={pa.int64(): pd.Int64Dtype()}.get)
            if not len(tab):
                continue
            for r_ in ss.itertuples():
                d = sep_arcsec(np.full(len(tab), r_.dr4_ra), np.full(len(tab), r_.dr4_dec), tab.ra.values, tab.dec.values)
                w = tab[(d <= a.search_arcsec) & (tab.source_id.astype(np.int64) != int(r_.gaiadr4_source_id)).values]
                if len(w):
                    got.append(w.assign(sobject_id=r_.sobject_id, sep_from_match=d[w.index]))
        if k % 50 == 0:
            print(f"  region {k + 1}/{len(by)}", flush=True)
    near = pd.concat(got, ignore_index=True).drop_duplicates(["sobject_id", "source_id"])
    g, _ = M.fetch(root, "AllSourcePhotometry", near.source_id.astype(np.int64).unique(), ["source_id", "phot_g_mean_mag", "bp_rp"])
    g = g.to_pandas().set_index("source_id")
    near["g"] = g.phot_g_mean_mag.reindex(near.source_id.astype(np.int64)).values
    near["bp_rp_nb"] = g.bp_rp.reindex(near.source_id.astype(np.int64)).values
    qf = near.quality_flag.fillna(0).to_numpy(dtype=np.int64)
    near["dup_loser"] = ((qf >> bit) & 1).astype(bool)
    near["spurious"] = (near.in_gaia_source == False) & (near.spurious_class.fillna(0) > 0)  # noqa: E712
    near = near.merge(p[["sobject_id", "phot_g_mean_mag", "gaiadr3_source_id"]], on="sobject_id")
    near["dg_galah"] = near.g - near.phot_g_mean_mag
    near["is_galah_counterpart"] = near.source_id.astype(np.int64).isin(list(used))
    br = near[near.dg_galah.abs() < a.g_tol].copy()
    # separation from the DR3 position (J2016.0)
    d3 = D3.fetch(br.gaiadr3_source_id.dropna().astype(np.int64).unique(), ["ra", "dec"]).set_index("source_id")
    dt = 2016.0 - cfg["position_match"]["dr4_epoch"]
    ra16 = br.ra + np.nan_to_num(br.pmra.astype(float)) * dt / MAS_PER_DEG / np.cos(np.radians(br.dec))
    de16 = br.dec + np.nan_to_num(br.pmdec.astype(float)) * dt / MAS_PER_DEG
    k3 = br.gaiadr3_source_id.astype("Int64").fillna(-1).astype(np.int64)
    br["sep_dr3_j2016"] = sep_arcsec(d3.ra.reindex(k3).values, d3.dec.reindex(k3).values, ra16.values, de16.values)
    nbr = br.groupby("sobject_id").size()
    t = t.assign(n_bright=nbr.reindex(t.sobject_id).fillna(0).astype(int).values)
    print(f"\nnon-SEA plume stars: {len(t)}; with >= 1 source within {a.search_arcsec}\" of the counterpart and "
          f"|G - G_galah| < {a.g_tol}:")
    print(pd.crosstab(t.group, t.n_bright.clip(upper=2), margins=True).to_string())
    print("\nthose bright sources, by group / loser / spurious / in_gaia_source / already a GALAH counterpart:")
    br = br.merge(t[["sobject_id", "group", "same_pos"]], on="sobject_id")
    print(br.groupby(["group", "dup_loser", "spurious", "in_gaia_source", "is_galah_counterpart"]).size().to_string())
    print("sep from DR3 position (J2016) quantiles by group:")
    print(br.groupby("group").sep_dr3_j2016.quantile([0, .5, .9, .99, 1]).unstack().round(3).to_string())
    print("sep from matched source quantiles by group:")
    print(br.groupby("group").sep_from_match.quantile([0, .5, .9, 1]).unstack().round(3).to_string())
    print("\nnoblend bright sources (first 30):")
    print(br[br.group == "noblend"].head(30)[["sobject_id", "source_id", "sep_from_match", "sep_dr3_j2016", "g", "dg_galah",
                                             "quality_flag", "dup_loser", "astrometric_duplicate_source_id", "spurious",
                                             "in_gaia_source"]].to_string())
    # does a duplicate loser's preferred entry equal the matched faint source?
    nl = br[br.dup_loser]
    print("\nduplicate losers among bright sources:", len(nl), "; preferred entry == matched faint source:",
          int((nl.astrometric_duplicate_source_id.astype("Int64").values ==
               p.set_index("sobject_id").gaiadr4_source_id.reindex(nl.sobject_id).values).sum()))
    print("\nplume stars with no bright source, by group/same_pos:")
    print(t[t.n_bright == 0].groupby(["group", "same_pos"]).size().to_string())

    f = path(cfg["interim_dir"]) / "plume_diagnosis.parquet"
    keep = ["sobject_id", "gaiadr3_source_id", "gaiadr4_source_id", "match_method", "phot_g_mean_mag", "dr4_phot_g_mean_mag",
            "g_diff_galah_minus_dr4", "match_angular_distance_mas", "low_confidence", "possible_blend", "group", "same_pos",
            "dr4_astrometry_origin", "sea_source_id", "parent_source_id", "distance_to_parent_source", "parent_g", "parent_dg",
            "parent_in_gaia_source", "parent_is_galah_counterpart", "nb_brightest_dg", "nb_brightest_sep_arcsec"]
    res = p[keep].merge(br.drop(columns=["phot_g_mean_mag", "gaiadr3_source_id", "group", "same_pos"]).rename(
        columns={"source_id": "bright_source_id"}), on="sobject_id", how="left")
    res.to_parquet(f, index=False)
    write_sidecar(f, args=vars(a), rows=len(res), stars=int(res.sobject_id.nunique()))
    print("wrote", f)


if __name__ == "__main__":
    main()
