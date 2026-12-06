"""Step 3d: correct id matches whose DR4 counterpart is much fainter than the GALAH (DR3) G, and publish the
match table.

Input:  <interim_dir>/match_combined.parquet (xmatch_combine.py)
Output: <output_dir>/galah_dr4_gaia_dr4_match.parquet and .fits (one row per GALAH star; new column `correction`)
        <output_dir>/galah_dr4_gaia_dr4_match_corrections.parquet (one row per examined star, changed or not)
        each with a JSON sidecar.

Examined: match_method = dr3_neighbourhood and G(GALAH) - G(DR4) < -corrections.examine_min_dg. For each, every
all_source_astrometry source within a box around the DR3 position (J2016.0, DR3 mirror) and around the
counterpart is read from the DR4 mirror (no exclusions), with G from all_source_photometry. Categories (config
`corrections`, which documents the reasoning):
  g_from_duplicate_loser       counterpart kept; its own duplication loser carries the GALAH-like G
  dr4_duplicate_pair_rematch   counterpart replaced by the preferred entry of a duplication loser at the DR3
                               position whose G agrees with GALAH; match_method = 'dr4_duplicate_pair'
  unchanged_bright_neighbour   a source with GALAH-like G is near, but the rules above do not apply
  unchanged_no_alternative     nothing with GALAH-like G within max_sep_dr3_arcsec
Only the first two change the match table. Old values are kept in the corrections table (old_*) and the old
Dr3Neighbourhood candidate stays in id_candidate_dr4_source_id. Nothing is dropped.

Usage (compute node, reads the DR4 and DR3 mirrors): python scripts/xmatch_corrections.py
"""
import collections, json
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds
import astropy.units as u
from astropy_healpix import HEALPix
from galah_dr4x import dr4_mirror as M, dr3_mirror as D3
from galah_dr4x.common import load_config, path, read_parquet_pd, write_match_table, write_sidecar

MAS_PER_DEG = 3.6e6
ASA = ["source_id", "ra", "dec", "pmra", "pmdec", "parallax", "ruwe", "quality_flag", "astrometric_duplicate_source_id",
       "in_gaia_source", "spurious_class"]


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def sep_arcsec(ra1, de1, ra2, de2):
    return np.degrees(2 * np.arcsin(np.linalg.norm(unit(ra1, de1) - unit(ra2, de2), axis=1) / 2)) * 3600


def move(ra, dec, pmra, pmdec, dt):
    pmra = np.nan_to_num(np.asarray(pmra, float)); pmdec = np.nan_to_num(np.asarray(pmdec, float))
    return (ra + pmra * dt / MAS_PER_DEG / np.cos(np.radians(dec))) % 360, dec + pmdec * dt / MAS_PER_DEG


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


def read_near(root, pts, half_deg):
    """all_source_astrometry rows in boxes around pts (DataFrame with key, ra, dec); returns rows with key."""
    asa = root / M.TABLES["AllSourceAstrometry"]
    labels = M.regions(str(asa)); hp = HEALPix(nside=2**12, order="nested")
    by = collections.defaultdict(list)
    for i, r in enumerate(pts.itertuples()):
        pix = int(hp.lonlat_to_healpix(r.ra * u.deg, r.dec * u.deg))
        for q in {pix, *[int(x) for x in np.ravel(hp.neighbours(pix)) if x >= 0]}:
            rr = M.region_of(q << 35, labels)
            if rr:
                by[rr].append(i)
    got = []
    for k, (rr, idx) in enumerate(sorted(by.items())):
        sub = pts.iloc[sorted(set(idx))]
        for c0 in range(0, len(sub), 300):
            ss = sub.iloc[c0:c0 + 300]
            t = ds.dataset(str(asa / "data" / f"region={rr}"), format="parquet").to_table(
                columns=ASA, filter=box(ss.ra.values, ss.dec.values, half_deg)).to_pandas(
                types_mapper={pa.int64(): pd.Int64Dtype()}.get)
            for r in ss.itertuples():
                w = (np.abs(t.dec.values - r.dec) < half_deg) & \
                    (np.abs((t.ra.values - r.ra + 180) % 360 - 180) < half_deg / max(np.cos(np.radians(r.dec)), 1e-3))
                if w.any():
                    got.append(t[w].assign(key=r.key))
        if k % 50 == 0:
            print(f"  region {k + 1}/{len(by)}", flush=True)
    near = pd.concat(got, ignore_index=True).drop_duplicates(["key", "source_id"])
    near["source_id"] = near.source_id.astype(np.int64)
    return near


# match_note codes (semicolon-separated, sorted as listed). CAVEAT codes make match_status 'matched_with_caveat'.
NOTE_CODES = {
    # caveats: the counterpart is our best identification but has a documented uncertainty
    "low_confidence": "G or Dr3Neighbourhood distance disagrees (low_confidence; thresholds in the sidecar rules)",
    "dr4_shared": "the DR4 source is the counterpart of more than one GALAH spectrum",
    "close_pair": "a second DR4 source within ~0.4\" (dr4_close_companion_source_id), brighter in DR4, unresolved in DR3 and in "
                  "the GALAH fibre: the spectrum is the light of both; counterpart = the component at the DR3 position",
    "fainter_no_alternative": "DR4 G fainter than GALAH (DR3) G by > 0.3 mag and no DR4 source near the DR3 position has GALAH's G",
    "bright_source_position_only": "counterpart is in bright_source_astrometry (position only; no parallax, pm or photometry)",
    "manual": "identified by hand (manual_reason)",
    "per_star_note": "vetted by hand, see star_note (config position_match.star_notes)",
    # information: how the match was made, no doubt about the identification
    "dr4_duplicate_pair": "counterpart is the preferred entry of a DR4 duplicate pair; photometry is on the duplicate entry "
                          "(dr4_duplicate_loser_source_id)",
    "photometry_on_duplicate_entry": "counterpart kept; its DR4 duplication loser carries the GALAH-like G (correction g_from_duplicate_loser)",
    "not_in_gaia_source": "counterpart is only in all_source / bright_source (dr4_in_gaia_source false)",
    "position_match": "no usable DR3 id or no Dr3Neighbourhood candidate: matched by position",
    "galah_position_wrong": "GALAH ra/dec judged wrong (field-wide, or by the 2MASS designation); DR3 id used",
    "galah_dr3_id_wrong": "GALAH DR3 id judged wrong (far from the GALAH and 2MASS positions); position used",
}
CAVEATS = ["low_confidence", "dr4_shared", "close_pair", "fainter_no_alternative", "bright_source_position_only", "manual",
           "per_star_note"]


def match_status(out, cfg, category):
    """match_status (matched / matched_with_caveat / unmatched) and match_note codes per row (index sobject_id).
    Unmatched rows carry unmatched_reason, or their per-star note code when configured. category: the corrections-table
    category of each row (NA if not examined)."""
    b = lambda c: out[c].fillna(False).astype(bool).to_numpy() if c in out else np.zeros(len(out), bool)  # noqa: E731
    mm = out.match_method.astype(str).to_numpy(); corr = category.astype(object).to_numpy()
    flags = {"low_confidence": b("low_confidence"), "dr4_shared": b("dr4_shared"),
             "close_pair": corr == "unchanged_bright_neighbour", "fainter_no_alternative": corr == "unchanged_no_alternative",
             "bright_source_position_only": mm == "bright_source", "manual": mm == "manual",
             "per_star_note": np.zeros(len(out), bool),
             "dr4_duplicate_pair": mm == "dr4_duplicate_pair", "photometry_on_duplicate_entry": corr == "g_from_duplicate_loser",
             "not_in_gaia_source": (out.dr4_in_gaia_source == False).fillna(False).to_numpy(bool),  # noqa: E712
             "position_match": mm == "position",
             "galah_position_wrong": b("position_bad") & (mm != "none"), "galah_dr3_id_wrong": b("id_bad") & (mm != "none")}
    notes = {int(d["sobject_id"]): d for d in cfg["position_match"].get("star_notes") or []}
    out["star_note"] = pd.Series(pd.NA, index=out.index, dtype=object)
    for sid, d in notes.items():
        out.loc[sid, "star_note"] = f"{d['code']}: {d['note']}"
    has_note = out.index.isin(list(notes))
    flags["per_star_note"] = has_note & (mm != "none")
    assert set(flags) == set(NOTE_CODES)
    matched = mm != "none"
    note = [";".join(k for k in NOTE_CODES if flags[k][i]) for i in range(len(out))]
    um_code = {sid: d["code"] for sid, d in notes.items()}
    for i, sid in enumerate(out.index):
        if not matched[i]:
            note[i] = um_code.get(int(sid)) or str(out.unmatched_reason.iloc[i] or "unmatched")
    cav = np.column_stack([flags[k] for k in CAVEATS]).any(axis=1)
    status = np.where(~matched, "unmatched", np.where(cav, "matched_with_caveat", "matched"))
    assert (pd.Series(note)[~matched] != "").all(), "an unmatched star has no reason"
    return status, note


def main():
    cfg = load_config(); cc = cfg["corrections"]; root = M.root(cfg["dr4_root"])
    bit = cfg["position_match"]["duplicate_loser_bit"]; dr4_epoch = cfg["position_match"]["dr4_epoch"]
    idir = path(cfg["interim_dir"]); odir = path(cfg["output_dir"])
    src = idir / "match_combined.parquet"
    m = read_parquet_pd(src)
    combined_meta = json.loads(open(str(src) + ".json").read())
    n0 = len(m)
    for c in ["dr4_ra", "dr4_dec", "dr4_pmra", "dr4_pmdec", "dr4_parallax", "dr4_phot_g_mean_mag", "dr4_bp_rp", "dr4_ruwe"]:
        m[c] = pd.to_numeric(m[c])
    ex = m[(m.match_method == "dr3_neighbourhood") & (m.g_diff_galah_minus_dr4 < -cc["examine_min_dg"])].copy()
    print(f"examined: {len(ex)} id matches with DR4 G fainter than GALAH G by > {cc['examine_min_dg']}", flush=True)

    # DR3 positions (J2016.0) of the examined stars
    d3 = D3.fetch(ex.gaiadr3_source_id.astype(np.int64).values, ["ra", "dec"]).set_index("source_id")
    ex["dr3_ra"] = d3.ra.reindex(ex.gaiadr3_source_id.astype(np.int64)).values
    ex["dr3_dec"] = d3.dec.reindex(ex.gaiadr3_source_id.astype(np.int64)).values
    assert ex.dr3_ra.notna().all(), "DR3 position missing"
    # boxes around the DR3 position and the counterpart (own losers sit at the counterpart)
    half = (cc["max_sep_dr3_arcsec"] + 1.0) / 3600  # +1": DR4 positions are at J2017.5
    pts = pd.concat([pd.DataFrame({"key": ex.sobject_id.values, "ra": ex.dr3_ra.values, "dec": ex.dr3_dec.values}),
                     pd.DataFrame({"key": ex.sobject_id.values, "ra": ex.dr4_ra.values, "dec": ex.dr4_dec.values})],
                    ignore_index=True)
    near = read_near(root, pts, half)
    ph, _ = M.fetch(root, "AllSourcePhotometry", near.source_id.unique(), ["source_id", "phot_g_mean_mag", "bp_rp"])
    ph = ph.to_pandas().drop_duplicates("source_id").set_index("source_id")
    near["g"] = ph.phot_g_mean_mag.reindex(near.source_id).values
    qf = near.quality_flag.fillna(0).to_numpy(dtype=np.int64)
    near["loser"] = ((qf >> bit) & 1).astype(bool)
    near["spurious"] = ((near.in_gaia_source == False) & (near.spurious_class.fillna(0) > 0)).to_numpy(bool)  # noqa: E712
    e = ex.set_index("sobject_id")
    near = near.join(e[["gaiadr4_source_id", "phot_g_mean_mag", "dr3_ra", "dr3_dec"]], on="key")
    r16, d16 = move(near.ra.values, near.dec.values, near.pmra.values, near.pmdec.values, 2016.0 - dr4_epoch)
    near["sep_dr3"] = sep_arcsec(near.dr3_ra.values, near.dr3_dec.values, r16, d16)
    near["g_ok"] = (near.g - near.phot_g_mean_mag).abs() < cc["g_tol"]
    near["is_match"] = near.source_id == near.gaiadr4_source_id.astype(np.int64)
    near["own_loser"] = near.loser & (near.astrometric_duplicate_source_id == near.gaiadr4_source_id).fillna(False).to_numpy(bool)

    rows = []
    for sid, s in e.iterrows():
        nn = near[near.key == sid]
        dg = -s.g_diff_galah_minus_dr4
        rec = dict(sobject_id=sid, old_gaiadr4_source_id=int(s.gaiadr4_source_id), old_dr4_phot_g_mean_mag=s.dr4_phot_g_mean_mag,
                   old_match_angular_distance_mas=s.match_angular_distance_mas, old_low_confidence=bool(s.low_confidence))
        own = nn[nn.own_loser & nn.g_ok]
        pair = nn[nn.loser & ~nn.own_loser & nn.g_ok & (nn.sep_dr3 <= cc["max_sep_dr3_arcsec"])
                  & nn.astrometric_duplicate_source_id.notna().to_numpy(bool)]
        other = nn[~nn.loser & ~nn.spurious & ~nn.is_match & nn.g_ok & (nn.sep_dr3 <= cc["max_sep_dr3_arcsec"])]
        if len(own):
            L = own.iloc[np.argmin((own.g - own.phot_g_mean_mag).abs().values)]
            rec.update(correction="g_from_duplicate_loser", new_gaiadr4_source_id=int(s.gaiadr4_source_id),
                       duplicate_loser_source_id=int(L.source_id), duplicate_loser_g=L.g, loser_sep_dr3_arcsec=L.sep_dr3)
        elif len(pair) and dg > cc["rematch_min_dg"]:
            L = pair.iloc[np.argmin(pair.sep_dr3.values)]
            rec.update(correction="dr4_duplicate_pair_rematch", new_gaiadr4_source_id=int(L.astrometric_duplicate_source_id),
                       duplicate_loser_source_id=int(L.source_id), duplicate_loser_g=L.g, loser_sep_dr3_arcsec=L.sep_dr3,
                       n_pair_candidates=len(pair))
        else:
            alt = pd.concat([pair, other])
            if len(alt):
                b = alt.iloc[np.argmin(alt.sep_dr3.values)]
                rec.update(correction="unchanged_bright_neighbour", bright_source_id=int(b.source_id), bright_g=b.g,
                           bright_sep_dr3_arcsec=b.sep_dr3, bright_is_duplicate_loser=bool(b.loser),
                           bright_in_gaia_source=bool(b.in_gaia_source))
            else:
                rec.update(correction="unchanged_no_alternative")
        mrow = nn[nn.is_match]
        rec["old_sep_dr3_arcsec"] = float(mrow.sep_dr3.iloc[0]) if len(mrow) else np.nan
        rows.append(rec)
    idcols = ["old_gaiadr4_source_id", "new_gaiadr4_source_id", "duplicate_loser_source_id", "bright_source_id"]
    ids = {c: pd.array([r.pop(c, pd.NA) for r in rows], dtype="Int64") for c in idcols}
    cor = pd.DataFrame(rows)
    for c in idcols:
        cor[c] = ids[c]
    print(cor.correction.value_counts().to_string(), flush=True)

    # preferred entries of the rematches: astrometry, photometry, gaia_source membership
    rm = cor[cor.correction == "dr4_duplicate_pair_rematch"]
    P = rm.new_gaiadr4_source_id.astype(np.int64).unique()
    pa_, _ = M.fetch(root, "AllSourceAstrometry", P, ASA)
    pa_ = pa_.to_pandas(types_mapper={pa.int64(): pd.Int64Dtype()}.get).drop_duplicates("source_id")
    pa_["source_id"] = pa_.source_id.astype(np.int64); pa_ = pa_.set_index("source_id")
    assert len(pa_) == len(P), "preferred entry missing from all_source_astrometry"
    pph, _ = M.fetch(root, "AllSourcePhotometry", P, ["source_id", "phot_g_mean_mag", "bp_rp"])
    pph = pph.to_pandas().drop_duplicates("source_id").set_index("source_id") if pph is not None else pd.DataFrame(columns=["phot_g_mean_mag", "bp_rp"])
    pgs, _ = M.fetch(root, "gc_2rh", P, ["source_id", "astrometry_origin", "phot_g_mean_mag", "bp_rp", "ruwe"])
    pgs = pgs.to_pandas().drop_duplicates("source_id").set_index("source_id") if pgs is not None else pd.DataFrame(columns=["astrometry_origin", "phot_g_mean_mag", "bp_rp", "ruwe"])
    assert not ((pa_.quality_flag.fillna(0).to_numpy(dtype=np.int64) >> bit) & 1).any(), "a preferred entry is itself a loser"

    # ---- apply ---------------------------------------------------------------------------------------
    out = m.set_index("sobject_id")
    out["correction"] = pd.Series(pd.NA, index=out.index, dtype="string")
    lc = cfg["low_confidence"]; tol = cc["g_tol"]
    for c in ["dr4_astrometry_origin"]:
        out[c] = out[c].astype(object)
    for r in rm.itertuples():
        p = int(r.new_gaiadr4_source_id); a = pa_.loc[p]
        ings = p in pgs.index
        out.loc[r.sobject_id, ["gaiadr4_source_id", "dr4_duplicate_loser_source_id"]] = [p, int(r.duplicate_loser_source_id)]
        out.loc[r.sobject_id, "match_method"] = "dr4_duplicate_pair"
        out.loc[r.sobject_id, ["dr4_ra", "dr4_dec", "dr4_pmra", "dr4_pmdec", "dr4_parallax"]] = \
            [a.ra, a.dec, a.pmra, a.pmdec, a.parallax]
        out.loc[r.sobject_id, "dr4_ruwe"] = pgs.ruwe.get(p, np.nan) if ings else a.ruwe
        out.loc[r.sobject_id, "dr4_phot_g_mean_mag"] = (pgs.phot_g_mean_mag.get(p, np.nan) if ings else pph.phot_g_mean_mag.get(p, np.nan))
        out.loc[r.sobject_id, "dr4_bp_rp"] = (pgs.bp_rp.get(p, np.nan) if ings else pph.bp_rp.get(p, np.nan))
        out.loc[r.sobject_id, "dr4_astrometry_origin"] = pgs.astrometry_origin.get(p) if ings else "all_source_astrometry"
        out.loc[r.sobject_id, "dr4_in_gaia_source"] = bool(ings)
        out.loc[r.sobject_id, "dr4_duplicate_loser_phot_g_mean_mag"] = r.duplicate_loser_g
        # not a Dr3Neighbourhood pair: the neighbourhood columns describe nothing for the new counterpart
        for c in ["best_is_probable_match", "match_angular_distance_mas", "match_magnitude_difference", "match_pm_propagation",
                  "best_differs_from_nearest"]:
            out.loc[r.sobject_id, c] = pd.NA if str(out[c].dtype) == "boolean" else np.nan
        ra0, de0 = move(np.array([a.ra]), np.array([a.dec]), [a.pmra], [a.pmdec], cfg["position_match"]["galah_epoch"] - dr4_epoch)
        out.loc[r.sobject_id, "match_sep_arcsec"] = sep_arcsec(np.array([out.loc[r.sobject_id, "ra"]]), np.array([out.loc[r.sobject_id, "dec"]]), ra0, de0)[0]
    gl = cor[cor.correction == "g_from_duplicate_loser"]
    out.loc[gl.sobject_id, "dr4_duplicate_loser_source_id"] = gl.duplicate_loser_source_id.values
    out.loc[gl.sobject_id, "dr4_duplicate_loser_phot_g_mean_mag"] = gl.duplicate_loser_g.values
    changed = pd.Index(pd.concat([rm.sobject_id, gl.sobject_id]))
    out.loc[rm.sobject_id, "correction"] = "dr4_duplicate_pair_rematch"
    out.loc[gl.sobject_id, "correction"] = "g_from_duplicate_loser"
    o = out.loc[changed]
    out.loc[changed, "g_diff_galah_minus_dr4"] = o.phot_g_mean_mag - o.dr4_phot_g_mean_mag
    # _any: the loser's G when the counterpart has none (rematches) or when the loser carries the star's G
    g_any = o.dr4_phot_g_mean_mag.fillna(o.dr4_duplicate_loser_phot_g_mean_mag).where(
        o.correction != "g_from_duplicate_loser", o.dr4_duplicate_loser_phot_g_mean_mag)
    out.loc[changed, "g_diff_galah_minus_dr4_any"] = o.phot_g_mean_mag - g_any
    # low_confidence for corrected rows: G (with the loser's G) disagrees, or the star is far from the DR3 position
    sep_dr3 = cor.set_index("sobject_id").loser_sep_dr3_arcsec.reindex(changed)
    far = np.where(out.loc[changed, "correction"] == "g_from_duplicate_loser",
                   out.loc[changed, "match_angular_distance_mas"].astype(float) > lc["max_angular_distance_mas"],
                   sep_dr3.values * 1000 > lc["max_angular_distance_mas"])
    gd = out.loc[changed, "g_diff_galah_minus_dr4_any"]
    out.loc[changed, "low_confidence"] = ((gd.abs() > tol) | gd.isna()).to_numpy(bool) | far
    out["same_id_as_dr3"] = (out.gaiadr4_source_id == out.gaiadr3_source_id).astype("boolean")
    mt = out.gaiadr4_source_id.notna()
    cnt = out.loc[mt, "gaiadr4_source_id"].value_counts()
    out["dr4_n_galah"] = out.gaiadr4_source_id.map(cnt).fillna(0).astype(int)
    out["dr4_shared"] = out.dr4_n_galah > 1
    # close pair (unchanged_bright_neighbour): the other component, brighter in DR4, within ~0.2-0.4"
    bn = cor[cor.correction == "unchanged_bright_neighbour"]
    out["dr4_close_companion_source_id"] = pd.array([pd.NA] * len(out), dtype="Int64")
    out.loc[bn.sobject_id, "dr4_close_companion_source_id"] = bn.bright_source_id.values
    status, note = match_status(out, cfg, cor.set_index("sobject_id").correction.reindex(out.index))
    out["match_status"] = status
    out["match_note"] = note
    out = out.reset_index()
    assert len(out) == n0 and out.sobject_id.is_unique and out.gaiadr4_source_id.dtype == "Int64"
    assert out.dr4_duplicate_loser_source_id.dtype == "Int64"

    # corrections table: new state next to the old one
    o2 = out.set_index("sobject_id").loc[cor.sobject_id]
    cor["tmass_id"] = o2.tmass_id.values; cor["gaiadr3_source_id"] = o2.gaiadr3_source_id.values
    cor["galah_g"] = o2.phot_g_mean_mag.values
    cor["new_dr4_phot_g_mean_mag"] = o2.dr4_phot_g_mean_mag.values
    cor["old_g_diff_galah_minus_dr4"] = cor.galah_g - cor.old_dr4_phot_g_mean_mag
    cor["new_g_diff_galah_minus_dr4_any"] = o2.g_diff_galah_minus_dr4_any.values
    cor["new_low_confidence"] = o2.low_confidence.values
    cor["new_in_gaia_source"] = o2.dr4_in_gaia_source.values
    cor["new_dr4_shared"] = o2.dr4_shared.values
    rule = {"g_from_duplicate_loser": "counterpart kept; its duplication loser (quality_flag bit 3) has |G - G_GALAH| < g_tol",
            "dr4_duplicate_pair_rematch": "counterpart -> preferred entry of a duplication loser with |G - G_GALAH| < g_tol "
                                          "within max_sep_dr3_arcsec of the DR3 position; old counterpart fainter by > rematch_min_dg",
            "unchanged_bright_neighbour": "source with GALAH-like G near the DR3 position, but no rule applies (e.g. dG < rematch_min_dg: "
                                          "a DR3 blend resolved by DR4)",
            "unchanged_no_alternative": "no source with GALAH-like G within max_sep_dr3_arcsec"}
    cor["rule"] = cor.correction.map(rule)
    lead = ["sobject_id", "tmass_id", "gaiadr3_source_id", "correction", "old_gaiadr4_source_id", "new_gaiadr4_source_id",
            "duplicate_loser_source_id", "galah_g", "old_dr4_phot_g_mean_mag", "new_dr4_phot_g_mean_mag", "duplicate_loser_g",
            "old_g_diff_galah_minus_dr4", "new_g_diff_galah_minus_dr4_any", "old_match_angular_distance_mas", "old_sep_dr3_arcsec",
            "loser_sep_dr3_arcsec", "old_low_confidence", "new_low_confidence", "new_in_gaia_source", "new_dr4_shared"]
    cor = cor[lead + [c for c in cor.columns if c not in lead]].sort_values(["correction", "sobject_id"])
    counts = {"examined": len(cor), **{k: int(v) for k, v in cor.correction.value_counts().items()},
              "low_confidence_before": int(m.low_confidence.sum()), "low_confidence_after": int(out.low_confidence.sum()),
              "dr4_shared_stars_after": int(out.dr4_shared.sum()),
              "rematch_new_counterpart_shared": int(cor.loc[cor.correction == "dr4_duplicate_pair_rematch", "new_dr4_shared"].sum())}
    cf = odir / "galah_dr4_gaia_dr4_match_corrections.parquet"
    cor.to_parquet(cf, index=False)
    write_sidecar(cf, corrections=cc, counts=counts, rules=rule, source=str(src),
                  description="One row per id match examined by scripts/xmatch_corrections.py (DR4 G fainter than GALAH G "
                              "by > examine_min_dg), with the category, the old and new counterpart and the evidence.")

    mc = combined_meta["counts"]
    mc["match_status"] = out.match_status.value_counts().to_dict()
    mc["match_note_codes"] = {k: int(out.match_note.str.split(";").apply(lambda x: k in x).sum()) for k in NOTE_CODES}
    mc["unmatched_notes"] = out.loc[out.match_status == "unmatched", "match_note"].value_counts().to_dict()
    mc.update({"matched_dr3_neighbourhood": int((out.match_method == "dr3_neighbourhood").sum()),
               "matched_dr4_duplicate_pair": int((out.match_method == "dr4_duplicate_pair").sum()),
               "same_id_as_dr3": int(out.same_id_as_dr3.fillna(False).sum()), "low_confidence": int(out.low_confidence.sum()),
               "dr4_not_in_gaia_source": int((out.dr4_in_gaia_source == False).sum()),  # noqa: E712
               "dr4_shared_stars": int(out.dr4_shared.sum()), "dr4_shared_sources": int((cnt > 1).sum()),
               "corrections": counts})
    meta = {k: v for k, v in combined_meta.items() if k in ("rules", "tables", "dr4_root", "galah_input", "units")}
    meta["rules"]["corrections"] = cc
    meta["match_note_codes"] = NOTE_CODES; meta["match_status_caveat_codes"] = CAVEATS
    write_match_table(out, odir / "galah_dr4_gaia_dr4_match.parquet", **meta, counts=mc,
                      combined_from=str(src), combined_git=combined_meta["git"])
    print(json.dumps(counts, indent=1))


if __name__ == "__main__":
    main()
