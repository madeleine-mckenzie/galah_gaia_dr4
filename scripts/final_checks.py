"""Final consistency checks over all output products. Prints one line per check; exits 1 if any fails.

Checks: match table (rows, unique ids, int64 ids, method counts, clean provenance); every table file
(sidecar row count, stars are matched stars, each row's id equals that star's match, one-to-one tables
unique per star, pair roles consistent, int64 ids, embedded VOTable header matches the columns); counts table against the files; flags; coverage of
gaia_source and all_source against the match table; JSON sidecars present and from a clean commit.

Usage: python scripts/final_checks.py
"""
import json, pathlib, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from galah_dr4x.common import REPO, load_config, path, read_gaia_source_pd, read_parquet_pd, votable_header_ok

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""), flush=True)


def side(f):
    return json.loads(pathlib.Path(str(f) + ".json").read_text())


def main():
    cfg = load_config()
    out = path(cfg["output_dir"])
    tdir = out / cfg["tables"]["output_subdir"]
    mf = out / "galah_dr4_gaia_dr4_match.parquet"
    m = read_parquet_pd(mf)
    ms = side(mf)
    check("match: 917,588 rows, sobject_id unique", len(m) == 917588 and m.sobject_id.is_unique, f"{len(m):,}")
    check("match: id columns int64", pq.read_schema(mf).field("gaiadr4_source_id").type == pa.int64()
          and pq.read_schema(mf).field("gaiadr3_source_id").type == pa.int64())
    vc = m.match_method.value_counts().to_dict()
    matched = m.gaiadr4_source_id.notna()
    check("match: methods add up", vc.get("dr3_neighbourhood", 0) + vc.get("position", 0) + vc.get("manual", 0)
          + vc.get("dr4_duplicate_pair", 0) + vc.get("bright_source", 0) == matched.sum() and vc.get("none", 0) == (~matched).sum(), str(vc))
    cf = out / "galah_dr4_gaia_dr4_match_corrections.parquet"
    cor = read_parquet_pd(cf)
    rem = cor[cor.correction == "dr4_duplicate_pair_rematch"].set_index("sobject_id")
    mi = m.set_index("sobject_id")
    check("corrections: every rematch applied (new id, method, loser recorded, old id kept as id candidate)",
          len(rem) == vc.get("dr4_duplicate_pair", 0)
          and (mi.loc[rem.index, "gaiadr4_source_id"] == rem.new_gaiadr4_source_id).all()
          and (mi.loc[rem.index, "match_method"] == "dr4_duplicate_pair").all()
          and (mi.loc[rem.index, "dr4_duplicate_loser_source_id"] == rem.duplicate_loser_source_id).all()
          and (mi.loc[rem.index, "id_candidate_dr4_source_id"] == rem.old_gaiadr4_source_id).all(), f"{len(rem)} rematches")
    gl = cor[cor.correction == "g_from_duplicate_loser"].set_index("sobject_id")
    check("corrections: loser-G stars keep their counterpart",
          (mi.loc[gl.index, "gaiadr4_source_id"] == gl.old_gaiadr4_source_id).all()
          and (mi.loc[gl.index, "dr4_duplicate_loser_source_id"] == gl.duplicate_loser_source_id).all(), f"{len(gl)} stars")
    check("corrections: match table column 'correction' agrees with the corrections table",
          mi.correction.value_counts().to_dict() == {k: v for k, v in cor.correction.value_counts().to_dict().items()
                                                       if not k.startswith("unchanged")})
    dfile = out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet"
    dsch = pq.read_schema(dfile)
    flags = ["rv_assumed_sb2", "radial_velocity_single_is_valid", "has_systemic_rv", "nss_adopted_in_gaia_source", "possible_blend",
             "dr4_duplicate_pair"]
    check("dynamics: flag columns are boolean, not strings", all(dsch.field(c).type == pa.bool_() for c in flags),
          ", ".join(f"{c}:{dsch.field(c).type}" for c in flags))
    dv = read_parquet_pd(dfile, ["rv_source", "radial_velocity_single_is_valid"])
    check("dynamics: RVs filled from radial_velocity_single are all valid",
          dv.loc[dv.rv_source == "all_source_rvs.radial_velocity_single", "radial_velocity_single_is_valid"].fillna(False).all())
    check("corrections: written from the same commit as the match table", side(cf)["git"]["commit"] == ms["git"]["commit"])
    check("match: every unmatched star has a reason", (m.loc[~matched, "unmatched_reason"].fillna("") != "").all())
    check("match: written from a clean commit", ms["git"]["dirty"] is False, ms["git"]["commit"][:7])
    man = {int(d["sobject_id"]): int(d["gaiadr4_source_id"]) for d in cfg["position_match"].get("manual") or []}
    mm_ = m[m.match_method == "manual"].set_index("sobject_id").gaiadr4_source_id
    check("match: manual matches as configured", {k: int(v) for k, v in mm_.items()} == man, str(man))
    brs = {int(d["sobject_id"]): int(d["gaiadr4_source_id"]) for d in cfg["position_match"].get("bright_source") or []}
    bm_ = m[m.match_method == "bright_source"].set_index("sobject_id")
    check("match: bright_source matches as configured, position-only, not low_confidence",
          {k: int(v) for k, v in bm_.gaiadr4_source_id.items()} == brs and (bm_.dr4_astrometry_origin == "bright_source_astrometry").all()
          and not bm_.low_confidence.any() and bm_.dr4_ra.notna().all(), str(brs))
    vf = out / "galah_dr4_gaia_dr4_galah_validation.parquet"
    check("validation: published GALAH validation table, one row per spectrum, from this match table",
          vf.exists() and pq.read_metadata(vf).num_rows == len(m) and side(vf)["git"]["commit"] == ms["git"]["commit"])
    st = m.match_status.value_counts().to_dict()
    check("match: match_status on every row, consistent with match_method",
          m.match_status.isin(["matched", "matched_with_caveat", "unmatched"]).all()
          and ((m.match_status == "unmatched") == m.gaiadr4_source_id.isna()).all(), str(st))
    um = m[m.match_status == "unmatched"]
    notes = {int(d["sobject_id"]) for d in cfg["position_match"].get("star_notes") or []}
    check("match: every unmatched star has a vetted per-star reason (star_notes)",
          set(um.sobject_id) <= notes and um.star_note.notna().all() and (um.match_note != "").all(),
          "; ".join(f"{r.sobject_id}={r.match_note}" for r in um.itertuples()))
    check("match: caveat rows have a caveat code, matched rows none",
          m.loc[m.match_status == "matched_with_caveat", "match_note"].str.contains(
              "low_confidence|dr4_shared|close_pair|fainter_no_alternative|bright_source_position_only|manual|per_star_note").all()
          and not m.loc[m.match_status == "matched", "match_note"].str.contains(
              "low_confidence|dr4_shared|close_pair|fainter_no_alternative|bright_source_position_only|manual|per_star_note").any())
    nid = m.match_method != "dr3_neighbourhood"
    check("match: Dr3Neighbourhood columns null unless id-matched",
          m.loc[nid, ["best_is_probable_match", "match_angular_distance_mas", "match_magnitude_difference"]].isna().all().all())
    fits = out / "galah_dr4_gaia_dr4_match.fits"
    if fits.exists():
        from astropy.io import fits as F
        with F.open(fits, memmap=True) as h:
            n_fits = len(h[1].data)
        check("match FITS: same row count and commit as Parquet",
              n_fits == len(m) and side(fits)["git"]["commit"] == ms["git"]["commit"],
              f"FITS rows {n_fits:,}, commit {side(fits)['git']['commit'][:7]}")
    star_id = m.loc[matched].set_index("sobject_id").gaiadr4_source_id.astype(np.int64)

    files = sorted(tdir.glob("*.parquet"))
    # 46 tables with GALAH rows, plus bright_source_astrometry when bright_source matches exist (2026-12-05), minus the dropped ones
    n_exp = 46 + bool(cfg["position_match"].get("bright_source")) - len(cfg["tables"].get("dropped", {}))
    check(f"tables: {n_exp} files, none of the dropped ones", len(files) == n_exp
          and not {f.stem for f in files} & set(cfg["tables"].get("dropped", {})), str(len(files)))
    commits = set()
    per_table_rows = {}
    for f in files:
        t = f.name[:-len(".parquet")]
        s = side(f)
        commits.add(s["git"]["commit"])
        sch = pq.read_schema(f)
        cols = ["sobject_id", "gaiadr4_source_id", "galah_role", "source_id"] + (
            ["source_id_secondary"] if "source_id_secondary" in sch.names else [])
        d = read_parquet_pd(f, columns=cols + (["row_origin"] if "row_origin" in sch.names else []))
        n_file = len(d)
        bad = []
        if n_file != s["rows"]:
            bad.append(f"sidecar rows {s['rows']} != {n_file}")
        if "row_origin" in d:  # gaia_source filled to one row per GALAH spectrum: check ESA rows here
            d = d[d.row_origin == "gaia_source"].drop(columns="row_origin")
        per_table_rows[t] = d.sobject_id.value_counts()
        if not all(sch.field(c).type == pa.int64() for c in ["sobject_id", "gaiadr4_source_id"]):
            bad.append("id dtype")
        if not d.sobject_id.isin(star_id.index).all():
            bad.append("rows for unmatched/unknown stars")
        exp = d.sobject_id.map(star_id)
        if not (d.gaiadr4_source_id.astype(np.int64) == exp).all():
            bad.append("gaiadr4_source_id != match")
        src = d.galah_role == "source"
        if not (d.loc[src, "source_id"].astype("Int64") == d.loc[src, "gaiadr4_source_id"]).all():
            bad.append("source rows: source_id != gaiadr4_source_id")
        if (~src).any():
            sec = d.loc[~src]
            if "source_id_secondary" not in d or not (sec.galah_role == "secondary").all() or not (
                    sec.source_id_secondary.astype("Int64") == sec.gaiadr4_source_id).all():
                bad.append("secondary rows inconsistent")
        if s.get("max_rows_per_star", 1) == 1 and not d.sobject_id.is_unique:
            bad.append("one-to-one table has repeated stars")
        check(f"table {t}", not bad, "; ".join(bad) or f"{len(d):,} rows, {d.sobject_id.nunique():,} stars")
    check("tables: all from one commit", len(commits) == 1, ", ".join(c[:7] for c in commits))
    # TOPCAT/STILTS index the embedded VOTable header by column position: it must list every column
    bad_hdr = [f.stem for f in files if not votable_header_ok(pq.read_schema(f))]
    check("tables: VOTable header is valid XML and lists exactly the file's columns (TOPCAT)", not bad_hdr,
          ", ".join(bad_hdr))

    cf = out / "galah_dr4_gaia_dr4_table_counts.parquet"
    c = read_parquet_pd(cf).set_index("sobject_id")
    ok = len(c) == len(m) and set(c.columns) == {f"n_{t}" for t in per_table_rows}
    for t, vc_ in per_table_rows.items():
        ok &= (c[f"n_{t}"].reindex(vc_.index) == vc_).all() and c[f"n_{t}"].sum() == vc_.sum()
    check("counts table matches the table files", ok)

    g = read_gaia_source_pd(tdir / "gaia_source.parquet", columns=["sobject_id"])
    in_gs = m.loc[matched, "dr4_in_gaia_source"]
    gs_expected = set(m.loc[matched & (in_gs.reindex(m.index) != False), "sobject_id"])  # noqa: E712
    check("gaia_source has exactly the stars whose counterpart is in gaia_source",
          set(g.sobject_id) == gs_expected, f"{len(g):,} vs {len(gs_expected):,}")
    gfull = read_parquet_pd(tdir / "gaia_source.parquet", columns=["sobject_id", "gaiadr4_source_id", "row_origin",
                            "dr4_duplicate_source_id", "parallax", "phot_g_mean_mag"]).set_index("sobject_id")
    oc = gfull.row_origin.value_counts().to_dict()
    isb = (m.match_method == "bright_source")
    n_dup = int((matched & (in_gs.reindex(m.index) == False) & ~isb).sum())  # noqa: E712
    check("gaia_source: one row per GALAH spectrum; row_origin counts add up",
          len(gfull) == len(m) and gfull.index.is_unique and oc.get("gaia_source") == len(gs_expected)
          and oc.get("all_source: DR4 duplicate pair") == n_dup and oc.get("bright_source_astrometry", 0) == int(isb.sum()) and oc.get("no DR4 counterpart") == (~matched).sum(), str(oc))
    fa = gfull[gfull.row_origin == "all_source: DR4 duplicate pair"]
    asx = read_parquet_pd(tdir / "all_source_astrometry.parquet", columns=["sobject_id", "parallax"]).set_index("sobject_id")
    mi = m.set_index("sobject_id")
    hasdup = mi.loc[fa.index, "dr4_duplicate_loser_source_id"].notna()
    check("gaia_source filled rows: ids, astrometry from all_source, G from the duplicate entry",
          (fa.gaiadr4_source_id == mi.loc[fa.index, "gaiadr4_source_id"]).all()
          and np.array_equal(fa.parallax.to_numpy(float), asx.loc[fa.index, "parallax"].to_numpy(float), equal_nan=True)
          and (fa.dr4_duplicate_source_id[hasdup] == mi.loc[fa.index[hasdup], "dr4_duplicate_loser_source_id"]).all()
          and np.allclose(fa.phot_g_mean_mag[hasdup].to_numpy(float),
                          mi.loc[fa.index[hasdup], "dr4_duplicate_loser_phot_g_mean_mag"].to_numpy(float),
                          atol=1e-5, equal_nan=True), f"{len(fa)} rows, {int(hasdup.sum())} with a duplicate entry")
    a = set(read_parquet_pd(tdir / "all_source_astrometry.parquet", columns=["sobject_id"]).sobject_id)
    special = set()
    for t in ["gaia_source_environment", "crowded_field_source", "bright_source_astrometry"]:
        if (tdir / f"{t}.parquet").exists():
            special |= set(read_parquet_pd(tdir / f"{t}.parquet", columns=["sobject_id"]).sobject_id)
    allm = set(m.loc[matched, "sobject_id"])
    special |= set(cfg["tables"].get("dropped_only_in_cf_or_sea", [])) - a
    check("every matched star is in all_source or a SEA/crowded-field/bright-source table",
          (a | special) >= allm and not (a & special), f"all_source {len(a):,}, SEA/CF only {len(special):,}")

    v = read_parquet_pd(tdir / "vari_classifier_result.parquet", columns=["sobject_id", "is_primary"])
    check("vari_classifier_result: one is_primary per star", (v.groupby("sobject_id").is_primary.sum() == 1).all())
    n = read_parquet_pd(tdir / "nss_two_body_orbit.parquet", columns=["sobject_id", "adopted_in_gaia_source"])
    k = n.groupby("sobject_id").adopted_in_gaia_source.sum()
    gs = read_gaia_source_pd(tdir / "gaia_source.parquet", columns=["sobject_id", "astrometry_origin"]).set_index("sobject_id")
    want = set(gs.index[gs.astrometry_origin == "nss_two_body_orbit"])
    check("nss_two_body_orbit: one adopted row exactly for stars with astrometry_origin nss_two_body_orbit",
          k.max() <= 1 and set(k.index[k == 1]) == want, f"{(k == 1).sum():,} vs {len(want):,}")

    nf = out / "galah_dr4_gaia_dr4_neighbours.parquet"
    if nf.exists():
        nb = read_parquet_pd(nf)
        check("neighbours: one row per GALAH star", len(nb) == len(m) and nb.sobject_id.is_unique
              and set(nb.sobject_id) == set(m.sobject_id))
        same = nb.set_index("sobject_id").gaiadr4_source_id.astype("Int64").reindex(m.sobject_id).fillna(-1).to_numpy() \
            == m.gaiadr4_source_id.astype("Int64").fillna(-1).to_numpy()
        check("neighbours: counterpart ids equal the match table", same.all())
        check("neighbours: possible_blend null exactly where target_g is null",
              (nb.possible_blend.isna() == nb.target_g.isna()).all(),
              f"{int(nb.possible_blend.fillna(False).sum()):,} flagged")
        b = read_parquet_pd(out / "galah_dr4_gaia_dr4_blends.parquet")
        bm = b.merge(m[["sobject_id", "gaiadr4_source_id"]], on="sobject_id", how="left", suffixes=("", "_m"))
        check("blends: stars and counterpart ids match the match table",
              (bm.gaiadr4_source_id == bm.gaiadr4_source_id_m).all())
        check("blends: no self pairs, within max radius, unique pairs",
              (b.nb_source_id.astype("Int64") != b.gaiadr4_source_id).fillna(True).all()
              and (b.sep_arcsec <= cfg["neighbours"]["max_radius_arcsec"] + 1e-9).all()
              and not b.dropna(subset=["nb_source_id"]).duplicated(["sobject_id", "nb_source_id"]).any(), f"{len(b):,} rows")
        nbn = nb.set_index("sobject_id")
        r5 = f"nb_n_r{cfg['neighbours']['max_radius_arcsec']:g}".replace(".", "p")
        cnt = b.groupby("sobject_id").size()
        check("blends: row counts equal nb_n at max radius", (nbn[r5].reindex(cnt.index) == cnt).all()
              and int(nbn[r5].fillna(0).sum()) == len(b))
        # regression: the manually identified star and its 2.45" companion
        t = b[(b.sobject_id == 140117002101371) & (b.nb_source_id == 3125604592165173888)]
        check("blends: 06450285+0039450 flagged with its 2.45\" companion",
              len(t) == 1 and abs(float(t.sep_arcsec.iloc[0]) - 2.45) < 0.05
              and bool(nbn.loc[140117002101371, "possible_blend"]))
    # dynamics + binarity summary: values equal their source tables
    df = out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet"
    if df.exists():
        d = read_parquet_pd(df).set_index("sobject_id")
        check("dynamics: one row per GALAH spectrum, ids equal the match table",
              len(d) == len(m) and d.index.is_unique
              and (d.gaiadr4_source_id.dropna() == m.set_index("sobject_id").gaiadr4_source_id.dropna()).all()
              and d.gaiadr4_source_id.isna().sum() == (~matched).sum())
        check("dynamics: VOTable header valid (TOPCAT)", votable_header_ok(pq.read_schema(df)))
        gsd = read_gaia_source_pd(tdir / "gaia_source.parquet", columns=["sobject_id", "parallax", "pmra", "pmdec",
                              "radial_velocity", "pmra_pmdec_corr"]).set_index("sobject_id")
        x = d[d.astrometry_source == "gaia_source"]
        ok = all(np.array_equal(x[c].to_numpy(float), gsd.loc[x.index, c].to_numpy(float), equal_nan=True)
                 for c in ["parallax", "pmra", "pmdec", "pmra_pmdec_corr"])
        check("dynamics: gaia_source astrometry copied exactly", ok, f"{len(x):,} stars")
        nn = read_parquet_pd(tdir / "nss_two_body_orbit.parquet", columns=["sobject_id", "parallax", "pmra",
                             "adopted_in_gaia_source"])
        nn = nn[nn.adopted_in_gaia_source.fillna(False)].set_index("sobject_id")
        x = d[d.astrometry_source == "nss_two_body_orbit"]
        check("dynamics: known-issue stars take parallax/pm from the adopted orbit row",
              len(x) == 9855 and np.allclose(x.parallax.to_numpy(float), nn.loc[x.index, "parallax"].to_numpy(float))
              and gsd.loc[x.index, "parallax"].isna().all(), f"{len(x):,} stars")
        x = d[d.rv_source == "gaia_source"]
        check("dynamics: gaia_source RV copied exactly",
              np.array_equal(x.radial_velocity.to_numpy(float), gsd.loc[x.index, "radial_velocity"].to_numpy(float)))
        ok = True
        for t in ["nss_acceleration_astro", "nss_non_linear_spectro", "nss_multiple_orbits", "rvs_two_body_orbit",
                  "vari_eclipsing_binary"]:
            ok &= (d[f"in_{t}"] == (c.loc[d.index, f"n_{t}"] > 0)).all()
        ok &= (d.nss_n_solutions == c.loc[d.index, "n_nss_two_body_orbit"]).all()
        ok &= (d.nss_n_resolved_pairs == c.loc[d.index, "n_nss_resolved_pair"]).all()
        check("dynamics: membership flags equal the counts table", ok)
        check("dynamics: binary_evidence consistent with n_binary_evidence",
              (d.binary_evidence.fillna("").str.split(";").map(lambda v: len([e for e in v if e])) ==
               d.n_binary_evidence).all())
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
