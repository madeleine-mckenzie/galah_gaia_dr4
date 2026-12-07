"""Final consistency checks over all output products. Prints one line per check; exits 1 if any fails.

Checks: match table (rows, unique ids, int64 ids, method counts, clean provenance); every table file
(sidecar row count, stars are matched stars, each row's id equals that star's match, one-to-one tables
unique per star, pair roles consistent, int64 ids, embedded VOTable header matches the columns); counts table against the files; flags; coverage of
gaia_source and all_source against the match table; JSON sidecars present and from a clean commit.

Usage: python scripts/final_checks.py
"""
import json, pathlib, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from galah_dr4x.common import prod, REPO, load_config, path, read_gaia_source_pd, read_parquet_pd, votable_header_ok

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
    mf = out / prod("match.parquet")
    m = read_parquet_pd(mf)
    ms = side(mf)
    n_in = pq.read_metadata(path(cfg["interim_dir"]) / "galah_input.parquet").num_rows   # 917,588 for GALAH DR4
    check("match: one row per GALAH input row, sobject_id unique", len(m) == n_in and m.sobject_id.is_unique,
          f"{len(m):,} of {n_in:,}")
    check("match: id columns int64", pq.read_schema(mf).field("gaiadr4_source_id").type == pa.int64()
          and pq.read_schema(mf).field("gaiadr3_source_id").type == pa.int64())
    vc = m.match_method.value_counts().to_dict()
    matched = m.gaiadr4_source_id.notna()
    check("match: methods add up", vc.get("dr3_neighbourhood", 0) + vc.get("position", 0) + vc.get("manual", 0)
          + vc.get("dr4_duplicate_pair", 0) + vc.get("bright_source", 0) + vc.get("close_pair_brighter", 0) == matched.sum() and vc.get("none", 0) == (~matched).sum(), str(vc))
    cf = out / prod("match_corrections.parquet")
    cor = read_parquet_pd(cf)
    rem = cor[cor.correction == "dr4_duplicate_pair_rematch"].set_index("sobject_id")
    mi = m.set_index("sobject_id")
    check("corrections: every rematch applied (new id, method, loser recorded, old id kept as id candidate)",
          len(rem) == vc.get("dr4_duplicate_pair", 0)
          and (mi.loc[rem.index, "gaiadr4_source_id"] == rem.new_gaiadr4_source_id).all()
          and (mi.loc[rem.index, "match_method"] == "dr4_duplicate_pair").all()
          and (mi.loc[rem.index, "gaiadr4_duplicate_source_id"] == rem.duplicate_loser_source_id).all()
          and (mi.loc[rem.index, "id_candidate_dr4_source_id"] == rem.old_gaiadr4_source_id).all(), f"{len(rem)} rematches")
    gl = cor[cor.correction == "g_from_duplicate_loser"].set_index("sobject_id")
    check("corrections: loser-G stars keep their counterpart",
          (mi.loc[gl.index, "gaiadr4_source_id"] == gl.old_gaiadr4_source_id).all()
          and (mi.loc[gl.index, "gaiadr4_duplicate_source_id"] == gl.duplicate_loser_source_id).all(), f"{len(gl)} stars")
    cpb = cor[cor.correction == "close_pair_brighter"].set_index("sobject_id")
    cpe = cor[cor.correction == "unchanged_bright_neighbour"].set_index("sobject_id")
    lim = cfg["corrections"]["close_pair_min_dg"]
    check("corrections: close pairs switched to the brighter component (> close_pair_min_dg), the rest kept",
          len(cpb) == vc.get("close_pair_brighter", 0)
          and (mi.loc[cpb.index, "gaiadr4_source_id"] == cpb.new_gaiadr4_source_id).all()
          and (mi.loc[cpb.index, "gaiadr4_close_companion_source_id"] == cpb.old_gaiadr4_source_id).all()
          and (cpb.close_pair_dg > lim).all() and (cpe.close_pair_dg <= lim).all()
          and (mi.loc[cpe.index, "gaiadr4_source_id"] == cpe.old_gaiadr4_source_id).all()
          and (mi.loc[cpe.index, "gaiadr4_close_companion_source_id"] == cpe.bright_source_id).all()
          and (mi.loc[cpb.index, "close_pair_choice"] == "brighter").all()
          and (mi.loc[cpe.index, "close_pair_choice"] == "equal_within_noise").all()
          and mi.close_pair_choice.notna().sum() == len(cpb) + len(cpe), f"{len(cpb)} switched, {len(cpe)} kept")
    galah_g = mi["phot_g_mean_mag_gaia_dr3" if "phot_g_mean_mag_gaia_dr3" in mi else "phot_g_mean_mag"].astype(float)
    dgb = (galah_g - mi.g_gaia_dr4.astype(float))
    check("match: best G of the duplicate-entry and switched close-pair stars agrees with GALAH's (DR3) G within g_tol",
          (dgb.loc[gl.index].abs() < cfg["corrections"]["g_tol"]).all() and (dgb.loc[cpb.index].abs() < cfg["corrections"]["g_tol"]).all(),
          f"max |dG| {dgb.loc[gl.index.append(cpb.index)].abs().max():.3f}")
    ps = mi.photometry_source_gaia_dr4.astype(object)
    check("match: photometry_source_gaia_dr4 consistent (duplicate_entry only with a duplicate; gaia_source only in gaia_source)",
          mi.loc[ps == "duplicate_entry", "gaiadr4_duplicate_source_id"].notna().all()
          and mi.loc[ps == "gaia_source", "gaiadr4_in_gaia_source"].fillna(False).all()
          and (ps.loc[gl.index] == "duplicate_entry").all() and (mi.g_gaia_dr4.notna() == ps.notna()).all(),
          str(ps.value_counts(dropna=False).to_dict()))
    idm = mi.match_method.isin(["dr3_neighbourhood", "dr4_duplicate_pair", "close_pair_brighter"])
    far = idm & (mi.match_sep_arcsec.astype(float) > cfg["input_checks"]["matched_offset_arcsec"])
    check("match: every id match > matched_offset_arcsec from GALAH's ra/dec is position_bad",
          mi.loc[far, "position_bad"].fillna(False).all(), f"{int(far.sum())} rows, "
          f"{int((far & ~mi.position_bad.fillna(False)).sum())} not flagged")
    check("corrections: match table column 'correction' agrees with the corrections table",
          mi.correction.value_counts().to_dict() == {k: v for k, v in cor.correction.value_counts().to_dict().items()
                                                       if not k.startswith("unchanged")})
    dfile = out / prod("dynamics_binarity.parquet")
    dsch = pq.read_schema(dfile)
    flags = ["rv_assumed_sb2", "radial_velocity_single_is_valid", "has_systemic_rv", "nss_adopted_in_gaia_source", "possible_blend"]
    check("dynamics: flag columns are boolean, not strings", all(dsch.field(c).type == pa.bool_() for c in flags),
          ", ".join(f"{c}:{dsch.field(c).type}" for c in flags))
    dv = read_parquet_pd(dfile, ["sobject_id", "rv_source_gaia_dr4", "radial_velocity_single_is_valid", "radial_velocity_single",
                                 "radial_velocity_gaia_dr4", "raw_radial_velocity", "g_gaia_dr4", "bp_rp_gaia_dr4",
                                 "photometry_source_gaia_dr4"]).set_index("sobject_id")
    x = dv[dv.rv_source_gaia_dr4 == "all_source_rvs"]
    check("dynamics: RVs from the counterpart's radial_velocity_single are all valid and copied exactly",
          x.radial_velocity_single_is_valid.fillna(False).all()
          and np.array_equal(x.radial_velocity_gaia_dr4.to_numpy(float), x.radial_velocity_single.to_numpy(float)), f"{len(x):,}")
    x = dv[dv.rv_source_gaia_dr4 == "gaia_source"]
    check("dynamics: gaia_source RVs equal ESA's raw value", np.array_equal(x.radial_velocity_gaia_dr4.to_numpy(float),
                                                                           x.raw_radial_velocity.to_numpy(float)), f"{len(x):,}")
    dvp = read_parquet_pd(out / prod("match.parquet"), ["sobject_id", "g_gaia_dr4", "bp_rp_gaia_dr4",
                                                                      "photometry_source_gaia_dr4"]).set_index("sobject_id").loc[dv.index]
    check("dynamics: best photometry equals the match table's",
          np.array_equal(dv.g_gaia_dr4.to_numpy(float), dvp.g_gaia_dr4.to_numpy(float), equal_nan=True)
          and np.array_equal(dv.bp_rp_gaia_dr4.to_numpy(float), dvp.bp_rp_gaia_dr4.to_numpy(float), equal_nan=True)
          and (dv.photometry_source_gaia_dr4.fillna("-") == dvp.photometry_source_gaia_dr4.fillna("-")).all())
    check("corrections: written from the same commit as the match table", side(cf)["git"]["commit"] == ms["git"]["commit"])
    check("match: every unmatched star has a reason (match_note and star_note)",
          (m.loc[~matched, "match_note"].fillna("") != "").all() and m.loc[~matched, "star_note"].notna().all())
    from galah_dr4x.common import MATCH_DROP, MATCH_FLAG_BITS, MATCH_RENAME
    check("match: published columns renamed and dropped as configured (common.MATCH_RENAME / MATCH_DROP)",
          not (set(MATCH_DROP) | set(MATCH_RENAME)) & set(m.columns) and set(MATCH_RENAME.values()) <= set(m.columns))
    codes = m.match_note.fillna("").str.split(";")
    ok = True
    for b_, c in MATCH_FLAG_BITS.items():
        has = codes.apply(lambda v, c=c: c in v) if c != "unmatched" else (m.match_status == "unmatched")
        bitset = pd.Series(((m.match_flags.to_numpy(np.int64) >> b_) & 1).astype(bool), index=m.index)
        ok &= (bitset == (has & (matched if c != "unmatched" else True))).all()
    ok &= ms.get("match_flags_bits") == {str(k): v for k, v in MATCH_FLAG_BITS.items()}
    check("match: match_flags bits equal the match_note codes (fixed bit numbers, common.MATCH_FLAG_BITS)", ok,
          f"bits {sorted(MATCH_FLAG_BITS)}; sidecar {ms.get('match_flags_bits') == {str(k): v for k, v in MATCH_FLAG_BITS.items()}}")
    check("match: every star with a wrong GALAH position or DR3 id has a star_note saying so",
          m.loc[(m.position_bad.fillna(False) | m.id_bad.fillna(False)).to_numpy(bool), "star_note"].fillna("")
          .str.contains("galah_position_wrong|galah_dr3_id_wrong").all())
    check("match: written from a clean commit", ms["git"]["dirty"] is False, ms["git"]["commit"][:7])
    man = {int(d["sobject_id"]): int(d["gaiadr4_source_id"]) for d in cfg["position_match"].get("manual") or []}
    mm_ = m[m.match_method == "manual"].set_index("sobject_id").gaiadr4_source_id
    check("match: manual matches as configured", {k: int(v) for k, v in mm_.items()} == man, str(man))
    brs = {int(d["sobject_id"]): int(d["gaiadr4_source_id"]) for d in cfg["position_match"].get("bright_source") or []}
    bm_ = m[m.match_method == "bright_source"].set_index("sobject_id")
    check("match: bright_source matches as configured, position-only, not low_confidence",
          {k: int(v) for k, v in bm_.gaiadr4_source_id.items()} == brs and not bm_.gaiadr4_in_gaia_source.fillna(True).any()
          and not bm_.low_confidence.any() and bm_.ra_gaia_dr4.notna().all() and bm_.g_gaia_dr4.isna().all()
          and bm_.star_note.str.contains("bright_source").all(), str(brs))
    vf = out / prod("galah_validation.parquet")
    if cfg["galah_release"] == "GALAH DR4":   # GALAH-based validation exists for DR4 only (allstar/allspec 240705)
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
              "|".join(ms["match_status_caveat_codes"])).all()
          and not m.loc[m.match_status == "matched", "match_note"].str.contains("|".join(ms["match_status_caveat_codes"])).any())
    nid = m.match_method != "dr3_neighbourhood"
    check("match: Dr3Neighbourhood columns null unless id-matched",
          m.loc[nid, ["best_is_probable_match", "match_angular_distance_mas", "match_magnitude_difference"]].isna().all().all())
    fits = out / prod("match.fits")
    if fits.exists():
        from astropy.io import fits as F
        with F.open(fits, memmap=True) as h:
            n_fits = len(h[1].data)
        check("match FITS: same row count and commit as Parquet",
              n_fits == len(m) and side(fits)["git"]["commit"] == ms["git"]["commit"],
              f"FITS rows {n_fits:,}, commit {side(fits)['git']['commit'][:7]}")
    lk = cfg.get("galah_dr4_link")
    if lk:   # GALAH DR3 run: link columns exact (ids compared as int64, never through float64)
        from astropy.io import fits as F
        with F.open(path(lk["allstar"]), memmap=True) as h:
            d4 = pd.DataFrame({"galah_dr4_sobject_id": np.asarray(h[1].data["sobject_id"]).astype(np.int64),
                               "t4": np.char.strip(np.asarray(h[1].data["tmass_id"]).astype(str)),
                               "g4": np.asarray(h[1].data["gaiadr3_source_id"]).astype(np.int64)})
        m4 = read_parquet_pd(path(lk["match"]), ["sobject_id", "gaiadr4_source_id"]).rename(
            columns={"sobject_id": "galah_dr4_sobject_id", "gaiadr4_source_id": "x4"})
        L = m[m.in_galah_dr4][["tmass_id", "gaiadr3_source_id", "galah_dr4_sobject_id", "gaiadr4_source_id_galah_dr4"]].copy()
        L["galah_dr4_sobject_id"] = L.galah_dr4_sobject_id.astype(np.int64)
        m4["galah_dr4_sobject_id"] = m4.galah_dr4_sobject_id.astype(np.int64)
        L = L.merge(d4, on="galah_dr4_sobject_id", how="left").merge(m4, on="galah_dr4_sobject_id", how="left")
        g3 = L.gaiadr3_source_id.astype("Int64").fillna(-1).to_numpy(np.int64)
        key_ok = (L.tmass_id.to_numpy() == L.t4.to_numpy()) | (g3 == L.g4.to_numpy(np.int64))
        x_ok = (L.gaiadr4_source_id_galah_dr4.astype("Int64").fillna(-1).to_numpy(np.int64)
                == L.x4.astype("Int64").fillna(-1).to_numpy(np.int64))
        notin = m[~m.in_galah_dr4]
        t_set = set(d4.t4) - {"", "Checked_No_2MASS", "VESTA"}; g_set = set(d4.g4[d4.g4 > 0].tolist())
        leak = int(notin.tmass_id.isin(t_set).sum() + notin.gaiadr3_source_id.dropna().astype(np.int64).isin(g_set).sum())
        sc = m.same_counterpart_as_galah_dr4
        both = m.gaiadr4_source_id.notna() & m.gaiadr4_source_id_galah_dr4.notna()
        sc_ok = (sc.isna() == ~both).all() and (sc[both].to_numpy(bool) == (m.gaiadr4_source_id[both].to_numpy(np.int64)
                                                                           == m.gaiadr4_source_id_galah_dr4[both].to_numpy(np.int64))).all()
        check("GALAH DR4 link: every linked row shares the 2MASS or DR3 id exactly, DR4 counterpart copied exactly, "
              "unlinked rows have no key in GALAH DR4, same_counterpart consistent",
              key_ok.all() and x_ok.all() and leak == 0 and sc_ok,
              f"key mismatches {int((~key_ok).sum())}, counterpart mismatches {int((~x_ok).sum())}, unlinked with a key {leak}")
    star_id = m.loc[matched].set_index("sobject_id").gaiadr4_source_id.astype(np.int64)

    files = sorted(tdir.glob("*.parquet"))
    # expected: every extracted table with rows for GALAH stars (tables_assemble's summary), minus the dropped ones
    # (config tables.dropped). Tables with no GALAH row are not written (DR4: vari_agn, vari_microlensing; GALAH DR3
    # also gaia_source_environment). 42 files for GALAH DR4, 41 for GALAH DR3.
    summ = json.loads((REPO / cfg.get("reports_dir", "reports") / "tables/summary.json").read_text())
    exp_t = {r["table"] for r in summ if r["rows"] > 0} - set(cfg["tables"].get("dropped", {}))
    n_exp = len(exp_t)
    check(f"tables: {n_exp} files (every table with GALAH rows), none of the dropped ones",
          {f.stem for f in files} == exp_t, str(len(files)))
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

    cf = out / prod("table_counts.parquet")
    c = read_parquet_pd(cf).set_index("sobject_id")
    ok = len(c) == len(m) and set(c.columns) == {f"n_{t}" for t in per_table_rows}
    for t, vc_ in per_table_rows.items():
        ok &= (c[f"n_{t}"].reindex(vc_.index) == vc_).all() and c[f"n_{t}"].sum() == vc_.sum()
    check("counts table matches the table files", ok)

    g = read_gaia_source_pd(tdir / "gaia_source.parquet", columns=["sobject_id"])
    in_gs = m.loc[matched, "gaiadr4_in_gaia_source"]
    gs_expected = set(m.loc[matched & (in_gs.reindex(m.index) != False), "sobject_id"])  # noqa: E712
    check("gaia_source has exactly the stars whose counterpart is in gaia_source",
          set(g.sobject_id) == gs_expected, f"{len(g):,} vs {len(gs_expected):,}")
    gfull = read_parquet_pd(tdir / "gaia_source.parquet", columns=["sobject_id", "gaiadr4_source_id", "row_origin",
                            "gaiadr4_duplicate_source_id", "parallax", "phot_g_mean_mag"]).set_index("sobject_id")
    oc = gfull.row_origin.value_counts().to_dict()
    isb = (m.match_method == "bright_source")
    n_dup = int((matched & (in_gs.reindex(m.index) == False) & ~isb).sum())  # noqa: E712
    check("gaia_source: one row per GALAH spectrum; row_origin counts add up",
          len(gfull) == len(m) and gfull.index.is_unique and oc.get("gaia_source") == len(gs_expected)
          and oc.get("all_source: DR4 duplicate pair") == n_dup and oc.get("bright_source_astrometry", 0) == int(isb.sum()) and oc.get("no DR4 counterpart") == (~matched).sum(), str(oc))
    fa = gfull[gfull.row_origin == "all_source: DR4 duplicate pair"]
    asx = read_parquet_pd(tdir / "all_source_astrometry.parquet", columns=["sobject_id", "parallax"]).set_index("sobject_id")
    mi = m.set_index("sobject_id")
    hasdup = mi.loc[fa.index, "gaiadr4_duplicate_source_id"].notna()
    check("gaia_source filled rows: ids, astrometry from all_source, G from the duplicate entry (= best G)",
          (fa.gaiadr4_source_id == mi.loc[fa.index, "gaiadr4_source_id"]).all()
          and np.array_equal(fa.parallax.to_numpy(float), asx.loc[fa.index, "parallax"].to_numpy(float), equal_nan=True)
          and (fa.gaiadr4_duplicate_source_id[hasdup] == mi.loc[fa.index[hasdup], "gaiadr4_duplicate_source_id"]).all()
          and np.allclose(fa.phot_g_mean_mag[hasdup].to_numpy(float),
                          mi.loc[fa.index[hasdup], "g_gaia_dr4"].to_numpy(float),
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

    nf = out / prod("neighbours.parquet")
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
        b = read_parquet_pd(out / prod("blends.parquet"))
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
        if 140117002101371 in nbn.index:   # GALAH DR4 star (not in GALAH DR3)
          check("blends: 06450285+0039450 flagged with its 2.45\" companion",
              len(t) == 1 and abs(float(t.sep_arcsec.iloc[0]) - 2.45) < 0.05
              and bool(nbn.loc[140117002101371, "possible_blend"]))
    # dynamics + binarity summary: values equal their source tables
    df = out / prod("dynamics_binarity.parquet")
    if df.exists():
        d = read_parquet_pd(df).set_index("sobject_id")
        check("dynamics: one row per GALAH spectrum, ids equal the match table",
              len(d) == len(m) and d.index.is_unique
              and (d.gaiadr4_source_id.dropna() == m.set_index("sobject_id").gaiadr4_source_id.dropna()).all()
              and d.gaiadr4_source_id.isna().sum() == (~matched).sum())
        check("dynamics: VOTable header valid (TOPCAT)", votable_header_ok(pq.read_schema(df)))
        gsd = read_gaia_source_pd(tdir / "gaia_source.parquet", columns=["sobject_id", "parallax", "pmra", "pmdec",
                              "radial_velocity", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "astrometry_origin",
                              "tentative_parallax_bias"]).set_index("sobject_id")
        x = d[d.astrometry_source == "gaia_source"]
        ok = all(np.array_equal(x[c].to_numpy(float), gsd.loc[x.index, c].to_numpy(float), equal_nan=True)
                 for c in ["parallax", "pmra", "pmdec", "pmra_pmdec_corr"])
        check("dynamics: gaia_source astrometry copied exactly", ok, f"{len(x):,} stars")
        nn = read_parquet_pd(tdir / "nss_two_body_orbit.parquet", columns=["sobject_id", "parallax", "pmra",
                             "adopted_in_gaia_source"])
        nn = nn[nn.adopted_in_gaia_source.fillna(False)].set_index("sobject_id")
        x = d[d.astrometry_source == "nss_two_body_orbit"]
        check("dynamics: known-issue stars take parallax/pm from the adopted orbit row",
              len(x) == len(nn.index.intersection(gsd.index[gsd.parallax.isna()]))   # 9,855 for GALAH DR4
              and len(x) > 0 and np.allclose(x.parallax.to_numpy(float), nn.loc[x.index, "parallax"].to_numpy(float))
              and gsd.loc[x.index, "parallax"].isna().all(), f"{len(x):,} stars")
        ac = read_parquet_pd(tdir / "nss_acceleration_astro.parquet", columns=["sobject_id", "source_id", "solution_type",
                             "parallax", "pmra", "pmdec"])
        ac = ac[(ac.solution_type == "JerkColour")].merge(d[["gaiadr4_source_id"]].reset_index(), on="sobject_id")
        ac = ac[ac.source_id.astype(np.int64) == ac.gaiadr4_source_id.astype(np.int64)].set_index("sobject_id")
        x = d[d.astrometry_source == "nss_acceleration_astro"]
        exp_a = gsd.index[gsd.parallax.isna() & (gsd.astrometry_origin == "nss_acceleration_astro")].intersection(ac.index)
        check("dynamics: known-issue JerkColour stars take parallax/pm from their nss_acceleration_astro row",
              x.index.sort_values().equals(exp_a.sort_values()) and len(x) > 0
              and all(np.array_equal(x[c].to_numpy(float), ac.loc[x.index, c].to_numpy(float)) for c in ["parallax", "pmra", "pmdec"]),
              f"{len(x):,} stars")
        gap = d.index[d.gaiadr4_source_id.notna() & d.parallax.isna()]
        nss_gap = gap.intersection(gsd.index[gsd.astrometry_origin.fillna("").str.startswith("nss_")])
        check("dynamics: no matched star with an NSS astrometry origin is left without a parallax (DR4 known issue fully handled)",
              len(nss_gap) == 0, f"{len(nss_gap)} left; matched without parallax: {len(gap)}")
        ab = read_parquet_pd(tdir / "all_source_astrometry.parquet", columns=["sobject_id", "source_id", "tentative_parallax_bias"])
        ab = ab.merge(d[["gaiadr4_source_id"]].reset_index(), on="sobject_id")
        ab = ab[ab.source_id.astype(np.int64) == ab.gaiadr4_source_id.astype(np.int64)].drop_duplicates("sobject_id").set_index("sobject_id")
        eb = gsd.tentative_parallax_bias.reindex(d.index).astype(float)
        eb = eb.where(eb.notna(), ab.tentative_parallax_bias.reindex(d.index).astype(float)).where(d.parallax.notna())
        check("dynamics: tentative_parallax_bias from gaia_source else all_source_astrometry; parallax_corrected = parallax - bias",
              np.array_equal(d.tentative_parallax_bias.to_numpy(float), eb.to_numpy(float), equal_nan=True)
              and np.allclose(d.parallax_corrected.to_numpy(float), (d.parallax - d.tentative_parallax_bias).to_numpy(float),
                              rtol=0, atol=1e-12, equal_nan=True),
              f"bias for {int(d.tentative_parallax_bias.notna().sum()):,} of {int(d.parallax.notna().sum()):,} parallaxes")
        esa = d.index.isin(gsd.index)
        ok = all(np.array_equal(d.loc[esa, f"raw_{c}"].to_numpy(float), gsd.loc[d.index[esa], c].to_numpy(float), equal_nan=True)
                 for c in ["phot_g_mean_mag", "bp_rp", "radial_velocity"]) \
            and d.loc[~esa, ["raw_phot_g_mean_mag", "raw_bp_rp", "raw_radial_velocity"]].isna().all().all()
        check("dynamics: raw_* equal ESA gaia_source exactly (null where ESA has no row)", ok, f"{int(esa.sum()):,} ESA rows")
        x = d[d.photometry_source_gaia_dr4 == "gaia_source"]
        check("dynamics: best photometry from gaia_source equals ESA's",
              np.array_equal(x.g_gaia_dr4.to_numpy(float), x.raw_phot_g_mean_mag.to_numpy(float), equal_nan=True), f"{len(x):,}")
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
    # publication catalogue: GALAH columns untouched, swapped columns hold the dynamics table's DR4 values
    pf = out / "galah_dr4_allstar_gaiadr4.parquet"
    if pf.exists():
        check_publication(cfg, pf, out / prod("dynamics_binarity.parquet"))
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if all(results) else 1)


SWAPPED = {"phot_g_mean_mag": "g_gaia_dr4", "bp_rp": "bp_rp_gaia_dr4", "parallax": "parallax_corrected",
           "parallax_error": "parallax_error", "ruwe": "ruwe", "rv_gaia_dr4": "radial_velocity_gaia_dr4",
           "e_rv_gaia_dr4": "radial_velocity_error_gaia_dr4"}
GALAH_DR3_NAME = {"rv_gaia_dr4": "rv_gaia_dr3", "e_rv_gaia_dr4": "e_rv_gaia_dr3"}


def check_publication(cfg, pf, dynf, fits_path=None):
    """Publication catalogue against GALAH allstar and the dynamics table (also used on the FITS copy)."""
    from astropy.io import fits as F
    gv = load_config("config/galah_validation.yaml")
    t = pq.read_table(pf)
    with F.open(path(gv["allstar"]), memmap=True) as h:
        d = h[1].data
        check("publication: one row per allstar row, same order",
              t.num_rows == len(d) and np.array_equal(t["sobject_id"].to_numpy(), np.asarray(d["sobject_id"])))
        swapped_dr3 = {GALAH_DR3_NAME.get(n, n) for n in SWAPPED}
        bad = []
        for n in d.columns.names:
            if n in swapped_dr3:
                continue
            a = np.asarray(d[n]); b = t[n].to_numpy(zero_copy_only=False)
            if a.dtype.kind in "SU":
                ok = (np.char.rstrip(a.astype(str)) == b.astype(str)).all()
            elif a.dtype.kind == "f":
                ok = np.array_equal(a.astype(a.dtype.newbyteorder("=")), b, equal_nan=True)
            else:
                ok = (a == b).all()
            if not ok:
                bad.append(n)
        check("publication: every unswapped GALAH column bit-identical to allstar", not bad,
              f"{len(d.columns.names) - len(swapped_dr3)} columns" + (f", differ: {bad}" if bad else ""))
        dyn = read_parquet_pd(dynf, ["sobject_id", "gaiadr4_source_id"] + sorted(set(SWAPPED.values()))).set_index("sobject_id")
        dyn = dyn.loc[t["sobject_id"].to_numpy()]
        ok_dyn, same_dr3 = [], []
        for n, dn in SWAPPED.items():
            x = t[n].to_numpy(zero_copy_only=False).astype(float)
            if not np.array_equal(x, dyn[dn].to_numpy(float), equal_nan=True):
                ok_dyn.append(n)
            if np.array_equal(x, np.asarray(d[GALAH_DR3_NAME.get(n, n)], float), equal_nan=True):
                same_dr3.append(n)
        pid = pd.Series(t["gaiadr4_source_id"].to_pylist(), dtype="Int64")      # to_pylist keeps int64 exact
        idok = pid.fillna(-1).to_numpy().tolist() == dyn.gaiadr4_source_id.fillna(-1).to_numpy().tolist()
        check("publication: gaiadr4_source_id and swapped columns equal the dynamics table's DR4 values",
              idok and not ok_dyn, f"differ: {ok_dyn}" if ok_dyn else ", ".join(SWAPPED))
        check("publication: swapped columns do not hold GALAH's Gaia DR3 values", not same_dr3, str(same_dr3))
        rp = read_parquet_pd(dynf, ["sobject_id", "parallax", "tentative_parallax_bias"]).set_index("sobject_id").loc[t["sobject_id"].to_numpy()]
        check("publication: parallax_raw_gaia_dr4 is ESA's raw parallax and tentative_parallax_bias is carried",
              np.array_equal(t["parallax_raw_gaia_dr4"].to_numpy(zero_copy_only=False).astype(float), rp.parallax.to_numpy(float), equal_nan=True)
              and np.array_equal(t["tentative_parallax_bias"].to_numpy(zero_copy_only=False).astype(float),
                                 rp.tentative_parallax_bias.to_numpy(float), equal_nan=True))
        if fits_path is not None and pathlib.Path(fits_path).exists():
            with F.open(fits_path, memmap=True) as fh:
                fd = fh[1].data
                bad = [n for n in SWAPPED if not np.array_equal(np.asarray(fd[n], float),
                       t[n].to_numpy(zero_copy_only=False).astype(np.asarray(fd[n]).dtype).astype(float), equal_nan=True)
                       or np.array_equal(np.asarray(fd[n], float), np.asarray(d[GALAH_DR3_NAME.get(n, n)], float), equal_nan=True)]
                check("publication FITS: swapped columns equal the Parquet (DR4), not GALAH's DR3 values", not bad, str(bad))


if __name__ == "__main__":
    main()
