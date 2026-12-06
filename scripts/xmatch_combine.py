"""Step 3c: build the GALAH DR4 -> Gaia DR4 match table from the region-scan parts.

Inputs:  <interim_dir>/galah_input.parquet (xmatch_prep.py), <interim_dir>/regions/part_*.parquet
Outputs: <interim_dir>/candidates.parquet  every (GALAH star, DR4 candidate) pair, ranked
         <interim_dir>/position_candidates.parquet  sources near the position-matched stars
         <interim_dir>/match_combined.parquet  one row per GALAH star, with a JSON sidecar (rules, per-method
         counts); scripts/xmatch_corrections.py turns it into the published galah_dr4_gaia_dr4_match.parquet/.fits

Rules (config/xmatch.yaml):
  id match        stars with use_id: candidates are Dr3Neighbourhood rows with dr3_source_id equal to
                  the GALAH DR3 id. Best = probable_match first, then smallest angular_distance, then
                  smallest |magnitude_difference|. All candidates kept in candidates.parquet.
  position match  stars with use_position and (no usable id, or no neighbourhood candidate): nearest
                  all_source_astrometry source within radius_arcsec after moving DR4 positions from
                  dr4_epoch back to galah_epoch with DR4 proper motions. GALAH ra/dec are ~2MASS
                  positions (epoch ~2000), not Gaia DR3 J2016.0. Flagged low_confidence if
                  |G(GALAH file) - G(DR4)| > max_abs_g_diff.
                  Stars whose GALAH position is unusable (position_bad) but whose DR3 id is valid and has no
                  neighbourhood candidate are position-matched at their DR3 position instead (DR3 mirror,
                  epoch dr3_epoch), if dr3_position_when_position_bad. Column pos_centre says which was used.
  manual          position_match.manual: stars identified by hand (with the evidence in reason). The position
                  search uses that entry's radius and must find the given DR4 id inside it; match_method
                  'manual', reason in manual_reason. Used for 06450285+0039450 (docs/unmatched_stars.md).
  bright_source   position_match.bright_source: stars too bright for the regular DR4 processing (Aldebaran,
                  Arcturus) whose only DR4 entry is in Bright_stars/BrightSourceAstrometry (position only, no
                  parallax / pm / photometry). gaiadr4_source_id = that entry's source_id, match_method
                  'bright_source', dr4_astrometry_origin 'bright_source_astrometry', reason in bright_source_reason.
                  The entry must lie within that star's max_sep_arcsec of the 2MASS designation position.
  Dr3Neighbourhood columns (best_is_probable_match, match_angular_distance_mas, match_magnitude_difference,
                  match_pm_propagation, best_differs_from_nearest) describe the chosen counterpart, so they are
                  null unless match_method is dr3_neighbourhood (the unused id candidate is id_candidate_dr4_source_id).
  low_confidence  id match whose chosen candidate is not probable_match and has |dmag| or distance
                  above the low_confidence thresholds (or no dmag). Flag only.
  shared          a DR4 source that is the best match of more than one GALAH star is flagged on every
                  one of those stars (dr4_n_galah > 1); nothing is dropped.
Run on a compute node (reads ~20 mirror regions for the position match).
"""
import argparse, collections
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds, pyarrow.parquet as pq
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import load_config, path, read_parquet_pd, tmass_name_pos, write_sidecar

MAS_PER_DEG = 3.6e6


def propagate(ra, dec, pmra, pmdec, dt_yr):
    """Linear propagation (fine over 1.5 yr for matching). pm in mas/yr; NaN pm -> not moved."""
    pmra = np.nan_to_num(pmra); pmdec = np.nan_to_num(pmdec)
    dec2 = dec + pmdec * dt_yr / MAS_PER_DEG
    ra2 = ra + pmra * dt_yr / MAS_PER_DEG / np.cos(np.radians(dec))
    return ra2 % 360.0, dec2


def rank_candidates(c):
    """Add rank (1 = best) per sobject_id following the configured order."""
    c = c.assign(_np=~c["probable_match"].astype(bool),
                 _ad=c["angular_distance"].astype(float).fillna(np.inf),
                 _md=c["magnitude_difference"].astype(float).abs().fillna(np.inf))
    c = c.sort_values(["sobject_id", "_np", "_ad", "_md", "dr4_source_id"], kind="mergesort")
    c["rank"] = c.groupby("sobject_id").cumcount() + 1
    # rank by distance alone, to report where the probable_match flag changed the choice
    c["rank_by_distance"] = c.groupby("sobject_id")["_ad"].rank(method="first").astype(int)
    return c.drop(columns=["_np", "_ad", "_md"])


def position_match(stars, root, cfg):
    """Nearest DR4 source (all_source_astrometry) to each star within radius, after epoch propagation."""
    pmc = cfg["position_match"]
    rad = float(stars["radius"].max())  # per-star radius (manual entries may be larger)
    # stars carry their own epoch (GALAH/2MASS position or DR3 position)
    hp = HEALPix(nside=2**12, order="nested")
    asa_dir = root / M.TABLES["AllSourceAstrometry"]
    asp_dir = root / M.TABLES["AllSourcePhotometry"]
    labels = M.regions(str(asa_dir))
    # search box half-width [deg] before the exact separation cut: 3 radii, plus the distance a star with proper motion
    # up to max_pm_mas_yr travels between its position's epoch and DR4's (high-pm stars without a DR3 id moved 7-39"
    # between 2MASS and DR4; found in the GALAH DR3 run 2026-12-06)
    pm_max = float(pmc.get("max_pm_mas_yr", 0.0))
    box_of = lambda s: (3 * rad + pm_max / 1000.0 * abs(s.epoch - pmc["dr4_epoch"])) / 3600.0  # noqa: E731
    # regions to read per star: its level-12 cell and the 8 neighbours (stars near a cell edge)
    star_regs, by_region = {}, collections.defaultdict(list)
    for s in stars.itertuples():
        pix = int(hp.lonlat_to_healpix(s.ra * u.deg, s.dec * u.deg))
        pixs = [pix] + [int(p) for p in np.ravel(hp.neighbours(pix)) if p >= 0]
        regs = sorted({M.region_of(p << 35, labels) for p in pixs} - {None})
        star_regs[s.sobject_id] = regs
        for r in regs:
            by_region[r].append(s)
    print(f"position match: {len(stars)} stars, {len(by_region)} regions to read", flush=True)
    def star_box(s):
        box = box_of(s)
        cosd = max(np.cos(np.radians(s.dec)), 1e-3)
        w = box / cosd
        dec_ok = (pc.field("dec") > s.dec - box) & (pc.field("dec") < s.dec + box)
        lo, hi = s.ra - w, s.ra + w
        if lo < 0:      # box crosses RA = 0
            ra_ok = (pc.field("ra") > lo + 360.0) | (pc.field("ra") < hi)
        elif hi > 360:
            ra_ok = (pc.field("ra") > lo) | (pc.field("ra") < hi - 360.0)
        else:
            ra_ok = (pc.field("ra") > lo) & (pc.field("ra") < hi)
        return dec_ok & ra_ok

    # read each region once, keeping only rows inside any of its stars' boxes (low memory: the
    # filter is applied batch by batch, so whole regions are never held in memory)
    got = []
    for k, (r, ss) in enumerate(sorted(by_region.items())):
        boxes = [star_box(s) for s in ss]
        expr = boxes[0]
        for b in boxes[1:]:
            expr = expr | b
        t = ds.dataset(str(asa_dir / "data" / f"region={r}"), format="parquet").to_table(
            columns=cfg["all_source_astrometry_columns"], filter=expr).to_pandas(
            types_mapper={pa.int64(): pd.Int64Dtype()}.get)  # astrometric_duplicate_source_id has nulls
        for s, b in zip(ss, boxes):
            dra = (t.ra.values - s.ra + 180.0) % 360.0 - 180.0
            box = box_of(s)
            sel = (np.abs(t.dec.values - s.dec) < box) & (np.abs(dra) < box / max(np.cos(np.radians(s.dec)), 1e-3))
            if sel.any():
                got.append(t[sel].assign(sobject_id=s.sobject_id))
        if k % 25 == 0:
            print(f"  region {k + 1}/{len(by_region)} ({r})", flush=True)
    near = pd.concat(got, ignore_index=True).drop_duplicates(["sobject_id", "source_id"]) if got else pd.DataFrame()
    if len(near):
        near["source_id"] = near["source_id"].astype(np.int64)  # never null
        near["sobject_id"] = near["sobject_id"].astype(np.int64)
        bit = pmc["duplicate_loser_bit"]
        qf = near["quality_flag"].astype("Int64").fillna(0).to_numpy(dtype=np.int64)
        near["dup_loser"] = ((qf >> bit) & 1).astype(bool)

    rows = []
    for s in stars.itertuples():
        rec = {"sobject_id": s.sobject_id, "pos_regions_read": ",".join(star_regs[s.sobject_id]), "pos_n_within_radius": 0}
        t = near[near.sobject_id == s.sobject_id] if len(near) else near
        if len(t):
            ra2, de2 = propagate(t.ra.values, t.dec.values, t.pmra.values, t.pmdec.values,
                                 s.epoch - pmc["dr4_epoch"])
            sep = SkyCoord(s.ra * u.deg, s.dec * u.deg).separation(SkyCoord(ra2 * u.deg, de2 * u.deg)).arcsec
            near.loc[t.index, "sep_arcsec"] = sep
            o = np.argsort(sep)
            inside = sep <= s.radius
            rec["pos_n_within_radius"] = int(inside.sum())
            rec["pos_nearest_arcsec"] = float(sep[o[0]])
            rec["pos_second_arcsec"] = float(sep[o[1]]) if len(o) > 1 else np.nan
            loser = t.dup_loser.values
            if inside.any():
                # nearest non-loser inside the radius; a duplication loser only if no preferred entry is
                ok = inside & ~loser
                pick = np.flatnonzero(ok)[np.argmin(sep[ok])] if ok.any() else o[0]
                if pd.notna(s.force_id):  # manual identification: must be inside the radius
                    hit = np.flatnonzero(inside & (t.source_id.values == int(s.force_id)))
                    assert len(hit) == 1, f"manual id {s.force_id} not within {s.radius}\" of {s.sobject_id}"
                    pick = hit[0]
                    rec["pos_forced"] = True
                chosen = int(t.source_id.iloc[pick])
                rec["pos_source_id"] = chosen
                rec["pos_chosen_is_duplicate_loser"] = bool(loser[pick])
                # losers whose preferred entry is the chosen source (record the nearest one)
                dup = inside & loser & (t.astrometric_duplicate_source_id.astype("Int64") == chosen).fillna(False).values
                if dup.any():
                    j = np.flatnonzero(dup)[np.argmin(sep[dup])]
                    rec["pos_duplicate_loser_source_id"] = int(t.source_id.iloc[j])
                rec["pos_n_duplicate_losers"] = int(dup.sum())
        rows.append(rec)
    # build id columns from Python ints as nullable Int64: letting pandas infer them from a list of
    # dicts with gaps makes them float64 and rounds the ids
    idcols = ["pos_source_id", "pos_duplicate_loser_source_id"]
    ids_ = {c: pd.array([r.pop(c, pd.NA) for r in rows], dtype="Int64") for c in idcols}
    res = pd.DataFrame(rows)
    for c in idcols:
        res[c] = ids_[c]
    if len(near):
        ids = pa.array(near.source_id.unique(), pa.int64())
        ph = []
        for r in sorted({x for v in res.pos_regions_read for x in v.split(",") if x}):
            ph.append(ds.dataset(str(asp_dir / "data" / f"region={r}"), format="parquet").to_table(
                columns=cfg["all_source_photometry_columns"], filter=pc.field("source_id").isin(ids)))
        ph = pa.concat_tables(ph).to_pandas().drop_duplicates("source_id")
        n0 = len(near)
        near = near.merge(ph, on="source_id", how="left")
        assert len(near) == n0
    return res, near


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    a = ap.parse_args()
    cfg = load_config(a.config)
    root = M.root(cfg["dr4_root"])
    idir = path(cfg["interim_dir"]); odir = path(cfg["output_dir"]); odir.mkdir(parents=True, exist_ok=True)

    galah = read_parquet_pd(idir / "galah_input.parquet")  # ids stay exact Int64 (nulls present)
    assert str(galah["gaiadr3_source_id"].dtype) == "Int64"
    galah["sobject_id"] = galah["sobject_id"].astype(np.int64)
    n_galah = len(galah)
    parts = sorted((idir / "regions").glob("part_*.parquet"))
    cand = pa.concat_tables([pq.read_table(p) for p in parts], promote_options="permissive").to_pandas()
    print(f"{len(parts)} parts, {len(cand)} neighbourhood rows")
    # no nulls in these id columns, so plain to_pandas keeps them exact int64
    assert cand["dr4_source_id"].dtype == np.int64 and cand["dr3_source_id"].dtype == np.int64

    # ---- id match ---------------------------------------------------------------------------
    key = galah.loc[galah.has_dr3_id, ["sobject_id", "gaiadr3_source_id", "use_id", "ra", "dec", "pos_epoch",
                                        "phot_g_mean_mag", "bp_rp"]].rename(
        columns={"ra": "galah_ra", "dec": "galah_dec", "phot_g_mean_mag": "galah_g", "bp_rp": "galah_bp_rp"})
    key["gaiadr3_source_id"] = key["gaiadr3_source_id"].astype(np.int64)
    c = key.merge(cand, left_on="gaiadr3_source_id", right_on="dr3_source_id", how="inner")
    exp = key.merge(cand.groupby("dr3_source_id").size().rename("k"), left_on="gaiadr3_source_id",
                    right_index=True, how="inner")["k"].sum()
    assert len(c) == exp, (len(c), exp)
    # guard against silent id corruption (e.g. float round-off): nearly every usable id must find candidates
    found = key.loc[key.use_id, "gaiadr3_source_id"].isin(cand["dr3_source_id"]).mean()
    print(f"usable DR3 ids with at least one candidate: {found:.5f}", flush=True)
    assert found > 0.99, f"only {found:.3f} of usable ids found in the neighbourhood scan: id corruption?"
    c = rank_candidates(c)
    # geometric check of the neighbourhood distance: DR4 position moved to J2016.0 vs GALAH (DR3) position
    ra16, de16 = propagate(c.dr4_ra.values, c.dr4_dec.values, c.dr4_pmra.values, c.dr4_pmdec.values,
                           c.pos_epoch.to_numpy(float) - cfg["position_match"]["dr4_epoch"])
    c["sep_galah_pos_arcsec"] = SkyCoord(c.galah_ra.values * u.deg, c.galah_dec.values * u.deg).separation(
        SkyCoord(ra16 * u.deg, de16 * u.deg)).arcsec
    c["n_candidates"] = c.groupby("sobject_id")["rank"].transform("size")
    c["n_probable"] = c.groupby("sobject_id")["probable_match"].transform("sum")
    c.to_parquet(idir / "candidates.parquet", index=False)
    write_sidecar(idir / "candidates.parquet", rows=len(c), stars=int(c.sobject_id.nunique()),
                  rule=cfg["best_candidate_order"])

    best = c[c["rank"] == 1].set_index("sobject_id")
    best_dist = c[c["rank_by_distance"] == 1].set_index("sobject_id")["dr4_source_id"]

    # ---- assemble per-star table ------------------------------------------------------------
    out = galah.set_index("sobject_id")
    out["n_candidates"] = best["n_candidates"].reindex(out.index).fillna(0).astype(int)
    out["n_probable_candidates"] = best["n_probable"].reindex(out.index).fillna(0).astype(int)
    idok = out.use_id & (out.n_candidates > 0)
    out["gaiadr4_source_id"] = pd.array([pd.NA] * n_galah, dtype="Int64")
    out.loc[idok, "gaiadr4_source_id"] = best.loc[out.index[idok], "dr4_source_id"].astype("Int64").values
    out["match_method"] = np.where(idok, "dr3_neighbourhood", "none")
    out["best_is_probable_match"] = best["probable_match"].reindex(out.index).astype("boolean")
    out["match_angular_distance_mas"] = best["angular_distance"].reindex(out.index)
    out["match_magnitude_difference"] = best["magnitude_difference"].reindex(out.index)
    out["match_pm_propagation"] = best["proper_motion_propagation"].reindex(out.index).astype("boolean")
    out["best_differs_from_nearest"] = (best["dr4_source_id"] != best_dist.reindex(best.index)).reindex(out.index).astype("boolean")
    lc = cfg["low_confidence"]
    out["low_confidence"] = (idok & (out.best_is_probable_match == False)  # noqa: E712
                             & ((out.match_magnitude_difference.abs() > lc["max_abs_magnitude_difference"])
                                | out.match_magnitude_difference.isna()
                                | (out.match_angular_distance_mas > lc["max_angular_distance_mas"]))).fillna(False).astype(bool)
    # for id_bad rows the id result is kept for the report but not used
    # convert to Int64 BEFORE reindexing: reindex inserts NaN, which would make int64 -> float64
    out["id_candidate_dr4_source_id"] = best["dr4_source_id"].astype("Int64").reindex(out.index)

    # ---- position fallback ------------------------------------------------------------------
    # stars vetted as absent from DR4 (star_notes code not_in_gaia_dr4, e.g. alpha Cen) are never position-matched:
    # with no G to compare, the nearest faint source would be accepted
    notin = [e["sobject_id"] for e in cfg["position_match"].get("star_notes", []) if e["code"] == "not_in_gaia_dr4"]
    need = out.use_position & ~idok & ~out.index.isin(notin)
    stars = out.loc[need, ["ra", "dec", "pos_epoch"]].rename(columns={"pos_epoch": "epoch"}).reset_index().assign(
        pos_centre="galah")
    # valid DR3 id without a neighbourhood candidate, but unusable GALAH position: use the DR3 position
    need_d3 = out.use_id & ~idok & ~out.use_position & (out.n_candidates == 0)
    if cfg["position_match"].get("dr3_position_when_position_bad") and need_d3.any():
        from galah_dr4x import dr3_mirror as D3
        ids = out.loc[need_d3, "gaiadr3_source_id"].astype(np.int64)
        d3 = D3.fetch(ids.values, ["ra", "dec"])
        d3["source_id"] = d3["source_id"].astype(np.int64)
        d3s = pd.DataFrame({"sobject_id": ids.index, "source_id": ids.values}).merge(
            d3, on="source_id", how="inner", validate="many_to_one")
        print(f"position match at DR3 position for {len(d3s)} of {need_d3.sum()} position_bad stars", flush=True)
        stars = pd.concat([stars, d3s[["sobject_id", "ra", "dec"]].assign(
            epoch=cfg["position_match"]["dr3_epoch"], pos_centre="dr3")], ignore_index=True)
    assert stars.sobject_id.is_unique
    stars["radius"] = float(cfg["position_match"]["radius_arcsec"])
    stars["force_id"] = pd.array([pd.NA] * len(stars), dtype="Int64")
    manual = {int(d["sobject_id"]): d for d in cfg["position_match"].get("manual") or []}
    out["manual_reason"] = pd.Series(pd.NA, index=out.index, dtype=object)
    for sid, d in manual.items():
        k = stars.index[stars.sobject_id == sid]
        assert len(k) == 1, f"manual match {sid} is not a position-fallback star"
        stars.loc[k, "radius"] = float(d["radius_arcsec"])
        stars.loc[k, "force_id"] = int(d["gaiadr4_source_id"])
        out.loc[sid, "manual_reason"] = d["reason"]
    out["pos_centre"] = stars.set_index("sobject_id")["pos_centre"].reindex(out.index)
    print(f"position match for {len(stars)} stars", flush=True)
    assert len(stars) < 5000, "unexpectedly many stars need a position match"
    pres, near = position_match(stars, root, cfg)
    pres = pres.set_index("sobject_id")
    for col in ["pos_n_within_radius", "pos_nearest_arcsec", "pos_second_arcsec", "pos_regions_read",
                "pos_chosen_is_duplicate_loser", "pos_n_duplicate_losers", "pos_duplicate_loser_source_id"]:
        if col in pres:
            out[col] = pres[col].reindex(out.index)
    if "pos_chosen_is_duplicate_loser" in out:
        out["pos_chosen_is_duplicate_loser"] = out["pos_chosen_is_duplicate_loser"].astype("boolean")
    if "pos_source_id" in pres:
        assert str(pres["pos_source_id"].dtype) == "Int64"
        got = pres["pos_source_id"].dropna().astype(np.int64)
        out.loc[got.index, "gaiadr4_source_id"] = got.astype("Int64").values
        out.loc[got.index, "match_method"] = "position"
        if "pos_forced" in pres:
            forced = pres.index[pres["pos_forced"].fillna(False).astype(bool)]
            assert set(forced) == set(manual), "a manual match was not applied"
            out.loc[forced, "match_method"] = "manual"
    if len(near):
        near.to_parquet(idir / "position_candidates.parquet", index=False)
        write_sidecar(idir / "position_candidates.parquet", rows=len(near), position_match=cfg["position_match"])

    # ---- very bright stars: bright_source_astrometry (position only) ----------------------------
    bright = {int(d["sobject_id"]): d for d in cfg["position_match"].get("bright_source") or []}
    out["bright_source_reason"] = pd.Series(pd.NA, index=out.index, dtype=object)
    bright_sep = {}
    if bright:
        bt = ds.dataset(str(root / M.TABLES["BrightSourceAstrometry"] / "data"), format="parquet").to_table(
            columns=["source_id", "ra", "dec", "ref_epoch", "matched_source_id"]).to_pandas().set_index("source_id")
        for sid, d in bright.items():
            b = bt.loc[int(d["gaiadr4_source_id"])]
            assert out.loc[sid, "match_method"] == "none", f"bright_source {sid} already matched"
            nra, ndec = tmass_name_pos([out.loc[sid, "tmass_id"]])
            sep = SkyCoord(nra[0] * u.deg, ndec[0] * u.deg).separation(SkyCoord(b.ra * u.deg, b.dec * u.deg)).arcsec
            assert sep < float(d["max_sep_arcsec"]), f"bright_source {sid}: entry {sep:.1f}\" from the 2MASS position"
            out.loc[sid, "gaiadr4_source_id"] = int(d["gaiadr4_source_id"])
            out.loc[sid, "match_method"] = "bright_source"
            out.loc[sid, "bright_source_reason"] = d["reason"]
            bright_sep[sid] = (sep, b.ra, b.dec)
        print(f"bright_source matches: {len(bright_sep)}", flush=True)

    # ---- why unmatched ----------------------------------------------------------------------
    reason = pd.Series("", index=out.index, dtype=object)
    um = out.match_method == "none"
    reason[um & ~out.has_dr3_id & out.use_position] = "no_dr3_id;no_source_within_radius"
    reason[um & out.id_bad] = "dr3_id_inconsistent;no_source_within_radius"
    reason[um & out.use_id & (out.n_candidates == 0) & out.use_position] = "no_neighbourhood_candidate;no_source_within_radius"
    reason[um & out.use_id & (out.n_candidates == 0) & ~out.use_position] = "no_neighbourhood_candidate;position_unusable"
    reason[um & (out.pos_centre == "dr3")] = "no_neighbourhood_candidate;no_source_within_radius_of_dr3_position"
    reason[um & out.index.isin(notin)] = "vetted_not_in_gaia_dr4;position_match_skipped"
    out["unmatched_reason"] = reason

    # ---- DR4 properties of the chosen source --------------------------------------------------
    dr4cols = ["dr4_ra", "dr4_dec", "dr4_pmra", "dr4_pmdec", "dr4_parallax", "dr4_phot_g_mean_mag",
               "dr4_bp_rp", "dr4_ruwe", "dr4_astrometry_origin", "dr4_in_gaia_source"]
    viaid = out.match_method == "dr3_neighbourhood"
    for col in dr4cols:
        out[col] = best[col].reindex(out.index).where(viaid)
    out["match_sep_arcsec"] = best["sep_galah_pos_arcsec"].reindex(out.index).where(viaid)
    posm = out.match_method.isin(["position", "manual"])
    if posm.any():
        want = pd.DataFrame({"sobject_id": out.index[posm],
                             "source_id": out.loc[posm, "gaiadr4_source_id"].astype(np.int64).values})
        got = want.merge(near, on=["sobject_id", "source_id"], how="left", validate="one_to_one")
        assert len(got) == posm.sum() and got.ra.notna().all(), "position match rows missing from near table"
        got = got.set_index("sobject_id")
        for col in dr4cols:
            if col[4:] in got:
                if out[col].dtype != object and got[col[4:]].dtype == object:
                    out[col] = out[col].astype(object)
                out.loc[got.index, col] = got[col[4:]].values
        out.loc[got.index, "match_sep_arcsec"] = got["sep_arcsec"].values
    for sid, (sep, bra, bdec) in bright_sep.items():
        out.loc[sid, ["dr4_ra", "dr4_dec", "match_sep_arcsec"]] = [bra, bdec, sep]
        out.loc[sid, "dr4_astrometry_origin"] = "bright_source_astrometry"
        out.loc[sid, "dr4_in_gaia_source"] = False
    # Dr3Neighbourhood columns describe the chosen counterpart only (were the unused id candidate's values before)
    for col in ["best_is_probable_match", "match_angular_distance_mas", "match_magnitude_difference",
                "match_pm_propagation", "best_differs_from_nearest"]:
        out[col] = out[col].where(viaid)
    out["dr4_in_gaia_source"] = out["dr4_in_gaia_source"].astype("boolean")
    out["g_diff_galah_minus_dr4"] = out.phot_g_mean_mag - out.dr4_phot_g_mean_mag.astype(float)
    out["same_id_as_dr3"] = (out.gaiadr4_source_id == out.gaiadr3_source_id).astype("boolean")
    # position matches: flag when the DR4 G does not agree with the GALAH-file G
    posm = out.match_method.isin(["position", "manual"])
    # DR4 duplicates: the preferred entry may lack photometry while its duplication loser has it
    out["dr4_duplicate_loser_source_id"] = out["pos_duplicate_loser_source_id"].astype("Int64") if "pos_duplicate_loser_source_id" in out else pd.array([pd.NA] * len(out), dtype="Int64")
    out["dr4_duplicate_loser_phot_g_mean_mag"] = np.nan
    if len(near) and out.dr4_duplicate_loser_source_id.notna().any():
        gmap = near.drop_duplicates("source_id").set_index("source_id")["phot_g_mean_mag"]
        has = out.dr4_duplicate_loser_source_id.notna()
        out.loc[has, "dr4_duplicate_loser_phot_g_mean_mag"] = gmap.reindex(out.loc[has, "dr4_duplicate_loser_source_id"].astype(np.int64)).values
    g_best = out.dr4_phot_g_mean_mag.astype(float).fillna(out.dr4_duplicate_loser_phot_g_mean_mag)
    out["g_diff_galah_minus_dr4_any"] = out.phot_g_mean_mag - g_best  # uses the loser's G if the match has none
    gbad = (out.g_diff_galah_minus_dr4_any.abs() > cfg["position_match"]["max_abs_g_diff"]) | out.g_diff_galah_minus_dr4_any.isna()
    out.loc[posm & gbad, "low_confidence"] = True

    # ---- shared DR4 sources -------------------------------------------------------------------
    m = out.gaiadr4_source_id.notna()
    cnt = out.loc[m, "gaiadr4_source_id"].value_counts()
    out["dr4_n_galah"] = out.gaiadr4_source_id.map(cnt).fillna(0).astype(int)
    out["dr4_shared"] = out.dr4_n_galah > 1

    out = out.reset_index()
    assert len(out) == n_galah and out.sobject_id.is_unique
    assert out.gaiadr4_source_id.dtype == "Int64" and out.id_candidate_dr4_source_id.dtype == "Int64"
    # every id-matched DR4 id must be one of the scanned candidate ids (catches any rounding)
    assert out.loc[out.match_method == "dr3_neighbourhood", "gaiadr4_source_id"].isin(cand["dr4_source_id"]).all()
    assert out.id_candidate_dr4_source_id.dropna().isin(cand["dr4_source_id"]).all()

    counts = {
        "galah_rows": n_galah,
        "matched": int(m.sum()),
        "matched_dr3_neighbourhood": int((out.match_method == "dr3_neighbourhood").sum()),
        "matched_position": int((out.match_method == "position").sum()),
        "matched_manual": int((out.match_method == "manual").sum()),
        "matched_bright_source": int((out.match_method == "bright_source").sum()),
        "unmatched": int((out.match_method == "none").sum()),
        "unmatched_by_reason": out.loc[out.match_method == "none", "unmatched_reason"].value_counts().to_dict(),
        "same_id_as_dr3": int(out.same_id_as_dr3.fillna(False).sum()),
        "n_candidates_hist": out.n_candidates.value_counts().sort_index().to_dict(),
        "best_not_probable_match": int((out.best_is_probable_match == False).sum()),  # noqa: E712
        "best_differs_from_nearest": int(out.best_differs_from_nearest.fillna(False).sum()),
        "low_confidence": int(out.low_confidence.sum()),
        "dr4_not_in_gaia_source": int((out.dr4_in_gaia_source == False).sum()),  # noqa: E712
        "dr4_shared_stars": int(out.dr4_shared.sum()),
        "dr4_shared_sources": int((cnt > 1).sum()),
        "position_with_duplicate_loser": int(out.dr4_duplicate_loser_source_id.notna().sum()),
        "position_chosen_is_duplicate_loser": int(out.get("pos_chosen_is_duplicate_loser", pd.Series(dtype=bool)).fillna(False).astype(bool).sum()),
        "position_low_confidence": int((posm & out.low_confidence).sum()),
    }
    # the published table is written by xmatch_corrections.py (step 3d) from this one
    f = idir / "match_combined.parquet"
    meta = dict(rules={"best_candidate_order": cfg["best_candidate_order"], "low_confidence": cfg["low_confidence"], "position_match": cfg["position_match"],
                       "input_checks": cfg["input_checks"]},
                tables=["Cross_match/Dr3Neighbourhood", "GaiaSource", "All-source/AllSourceAstrometry",
                        "All-source/AllSourcePhotometry"],
                dr4_root=cfg["dr4_root"], galah_input=cfg["galah_input"], counts=counts,
                units={"match_angular_distance_mas": "Dr3Neighbourhood.angular_distance (mas, check report)",
                       "match_sep_arcsec": "GALAH ra/dec vs DR4 position moved to the epoch of GALAH's ra/dec (pos_epoch)"})
    out.to_parquet(f, index=False)
    write_sidecar(f, **meta)
    for k, v in counts.items():
        print(f"{k:28s} {v}")


if __name__ == "__main__":
    main()
