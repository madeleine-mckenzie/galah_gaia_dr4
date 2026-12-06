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
  close_pair_brighter          a second source with GALAH-like G within max_sep_dr3_arcsec (a 0.2-0.4" pair DR3 did not
                               resolve) that is brighter than the counterpart by > close_pair_min_dg: counterpart
                               replaced by it (the component that dominates the light); match_method = 'close_pair_brighter';
                               the old counterpart becomes dr4_close_companion_source_id
  unchanged_bright_neighbour   as above but within close_pair_min_dg (equal within the noise): counterpart kept
  unchanged_no_alternative     nothing with GALAH-like G within max_sep_dr3_arcsec
Only g_from_duplicate_loser, dr4_duplicate_pair_rematch and close_pair_brighter change the match table. Old values are kept in the corrections table (old_*) and the old
Dr3Neighbourhood candidate stays in id_candidate_dr4_source_id. Nothing is dropped.

Usage (compute node, reads the DR4 and DR3 mirrors): python scripts/xmatch_corrections.py
"""
import collections, json
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds
import astropy.units as u
from astropy_healpix import HEALPix
from galah_dr4x import dr4_mirror as M, dr3_mirror as D3
from galah_dr4x.common import (prod, MATCH_DROP, MATCH_FLAG_BITS, MATCH_RENAME, load_config, match_full_path, path,
                               read_parquet_pd, write_match_table, write_sidecar)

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
    "gaiadr4_shared": "the Gaia DR4 source is the counterpart of more than one GALAH spectrum (gaiadr4_n_galah > 1)",
    "close_pair_brighter": "0.2-0.4\" pair unresolved by DR3 and by the GALAH fibre (the spectrum holds the light of both): "
                           "counterpart = the component brighter in DR4 G by > close_pair_min_dg; the other is "
                           "gaiadr4_close_companion_source_id",
    "close_pair_equal": "0.2-0.4\" pair unresolved by DR3 and by the GALAH fibre (the spectrum holds the light of both), "
                        "components equal within close_pair_min_dg: counterpart = the component at the DR3 position; the other "
                        "is gaiadr4_close_companion_source_id",
    "fainter_no_alternative": "DR4 G fainter than GALAH (DR3) G by > 0.3 mag and no DR4 source near the DR3 position has GALAH's G",
    "bright_source_position_only": "counterpart is in bright_source_astrometry (position only; no parallax, pm or photometry)",
    "manual": "identified by hand (reason in star_note)",
    "per_star_note": "vetted by hand: star_note holds the evidence (config position_match.star_notes)",
    # information: how the match was made, no doubt about the identification
    "gaiadr4_duplicate_pair": "counterpart is the preferred entry of a DR4 duplicate pair at the DR3 position (match_method "
                              "dr4_duplicate_pair); its photometry is on the duplicate entry (gaiadr4_duplicate_source_id)",
    "photometry_on_duplicate_entry": "DR4 published the star twice; the counterpart (ESA's preferred entry) is kept but its "
                                     "photometry is faint: g_gaia_dr4 / bp_rp_gaia_dr4 come from the duplicate entry "
                                     "(correction g_from_duplicate_loser)",
    "not_in_gaia_source": "counterpart is only in all_source / bright_source (gaiadr4_in_gaia_source false)",
    "position_match": "no usable DR3 id or no Dr3Neighbourhood candidate: matched by position",
    "galah_position_wrong": "GALAH ra/dec judged wrong (field-wide, or by the 2MASS designation); DR3 id used",
    "galah_dr3_id_wrong": "GALAH DR3 id judged wrong (far from the GALAH and 2MASS positions); position used",
}
CAVEATS = ["low_confidence", "gaiadr4_shared", "close_pair_brighter", "close_pair_equal", "fainter_no_alternative", "bright_source_position_only", "manual",
           "per_star_note"]


def match_status(out, cfg, category):
    """match_status (matched / matched_with_caveat / unmatched) and match_note codes per row (index sobject_id).
    Unmatched rows carry unmatched_reason, or their per-star note code when configured. category: the corrections-table
    category of each row (NA if not examined)."""
    b = lambda c: out[c].fillna(False).astype(bool).to_numpy() if c in out else np.zeros(len(out), bool)  # noqa: E731
    mm = out.match_method.astype(str).to_numpy(); corr = category.astype(object).to_numpy()
    flags = {"low_confidence": b("low_confidence"), "gaiadr4_shared": b("dr4_shared"),
             "close_pair_brighter": corr == "close_pair_brighter", "close_pair_equal": corr == "unchanged_bright_neighbour",
             "fainter_no_alternative": corr == "unchanged_no_alternative",
             "bright_source_position_only": mm == "bright_source", "manual": mm == "manual",
             "per_star_note": np.zeros(len(out), bool),
             "gaiadr4_duplicate_pair": mm == "dr4_duplicate_pair", "photometry_on_duplicate_entry": corr == "g_from_duplicate_loser",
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
    code_bit = {c: b_ for b_, c in MATCH_FLAG_BITS.items()}
    assert set(code_bit) == set(NOTE_CODES) | {"unmatched"}, "MATCH_FLAG_BITS out of step with NOTE_CODES"
    mf = np.zeros(len(out), np.int32)
    for k, v in flags.items():
        mf |= np.where(v & matched, np.int32(1 << code_bit[k]), np.int32(0))
    mf |= np.where(~matched, np.int32(1 << code_bit["unmatched"]), np.int32(0))
    return status, note, mf


def add_star_notes(out, cfg):
    """star_note: hand-vetted notes (config) first, then the per-star reasons that were separate columns
    (manual_reason, bright_source_reason, unmatched_reason) and the wrong-GALAH-input notes, each as
    '<code>: <text> (<where the evidence is>)', joined with ' | '."""
    extra = collections.defaultdict(list)
    for sid, r in out[out.manual_reason.notna() & (out.manual_reason.astype(str) != "")].iterrows():
        extra[sid].append(f"manual: {r.manual_reason}")
    for sid, r in out[out.bright_source_reason.notna() & (out.bright_source_reason.astype(str) != "")].iterrows():
        extra[sid].append(f"bright_source: {r.bright_source_reason}")
    um = out.match_method == "none"
    for sid, r in out[um & (out.unmatched_reason.astype(str) != "")].iterrows():
        extra[sid].append(f"unmatched_reason: {r.unmatched_reason} (pipeline; docs/unmatched_stars.md)")
    mm = out.match_method != "none"
    pbf = out.position_bad.fillna(False).astype(bool) & ~out.position_bad_tmass.fillna(False).astype(bool) & mm
    for sid, r in out[pbf].iterrows():
        extra[sid].append(f"galah_position_wrong: GALAH ra/dec {r.match_sep_arcsec / 60:.1f} arcmin from the star, like every "
                          f"spectrum of field {sid // 1000} (2021-04-20/21 fields: equinox J1984.0 precession); use "
                          f"ra_gaia_dr4/dec_gaia_dr4 (docs/galah_position_issue.md)")
    pbt = out.position_bad_tmass.fillna(False).astype(bool) & mm
    for sid, r in out[pbt].iterrows():
        extra[sid].append(f"galah_position_wrong: GALAH ra/dec {r.match_sep_arcsec:.1f} arcsec from the star, which sits on "
                          f"the 2MASS designation {r.tmass_id}; use ra_gaia_dr4/dec_gaia_dr4 (docs/galah_position_issue.md)")
    for sid, r in out[out.id_bad.fillna(False).astype(bool)].iterrows():
        extra[sid].append(f"galah_dr3_id_wrong: GALAH's Gaia DR3 id {r.gaiadr3_source_id} lies "
                          f"{r.id_pos_sep_arcmin:.0f} arcmin from the GALAH and 2MASS positions; "
                          + ("matched by position" if mm.loc[sid] else "not matched") + " (docs/galah_input_checks.md)")
    for sid, parts in extra.items():
        cur = out.at[sid, "star_note"]
        out.at[sid, "star_note"] = " | ".join(([cur] if isinstance(cur, str) and cur else []) + parts)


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
                           bright_in_gaia_source=bool(b.in_gaia_source),
                           bright_preferred_source_id=(int(b.astrometric_duplicate_source_id) if b.loser else int(b.source_id)),
                           bright_sep_counterpart_arcsec=float(sep_arcsec(np.array([s.dr4_ra]), np.array([s.dr4_dec]),
                                                                          np.array([b.ra]), np.array([b.dec]))[0]))
            else:
                rec.update(correction="unchanged_no_alternative")
        mrow = nn[nn.is_match]
        rec["old_sep_dr3_arcsec"] = float(mrow.sep_dr3.iloc[0]) if len(mrow) else np.nan
        rows.append(rec)
    idcols = ["old_gaiadr4_source_id", "new_gaiadr4_source_id", "duplicate_loser_source_id", "bright_source_id",
              "bright_preferred_source_id"]
    ids = {c: pd.array([r.pop(c, pd.NA) for r in rows], dtype="Int64") for c in idcols}
    cor = pd.DataFrame(rows)
    for c in idcols:
        cor[c] = ids[c]
    # close pairs: link the spectrum to the component that dominates the light, unless equal within close_pair_min_dg
    cor["close_pair_dg"] = cor.old_dr4_phot_g_mean_mag - cor.bright_g     # > 0: the other component is brighter
    sw = ((cor.correction == "unchanged_bright_neighbour") & (cor.close_pair_dg > cc["close_pair_min_dg"])).to_numpy(bool)
    cor.loc[sw, "correction"] = "close_pair_brighter"
    cor.loc[sw, "new_gaiadr4_source_id"] = cor.loc[sw, "bright_preferred_source_id"]
    bl = sw & cor.bright_is_duplicate_loser.fillna(False).to_numpy(bool)   # brighter component is a duplication loser
    cor.loc[bl, "duplicate_loser_source_id"] = cor.loc[bl, "bright_source_id"]
    cor.loc[bl, "duplicate_loser_g"] = cor.loc[bl, "bright_g"]
    print(cor.correction.value_counts().to_string(), flush=True)

    # new counterparts (rematches, close-pair switches): astrometry, photometry, gaia_source membership
    rm = cor[cor.correction == "dr4_duplicate_pair_rematch"]
    cp = cor[cor.correction == "close_pair_brighter"]
    P = pd.concat([rm.new_gaiadr4_source_id, cp.new_gaiadr4_source_id]).astype(np.int64).unique()
    pa_, _ = M.fetch(root, "AllSourceAstrometry", P, ASA)
    pa_ = pa_.to_pandas(types_mapper={pa.int64(): pd.Int64Dtype()}.get).drop_duplicates("source_id")
    pa_["source_id"] = pa_.source_id.astype(np.int64); pa_ = pa_.set_index("source_id")
    assert len(pa_) == len(P), "preferred entry missing from all_source_astrometry"
    pph, _ = M.fetch(root, "AllSourcePhotometry", P, ["source_id", "phot_g_mean_mag", "bp_rp"])
    pph = pph.to_pandas().drop_duplicates("source_id").set_index("source_id") if pph is not None else pd.DataFrame(columns=["phot_g_mean_mag", "bp_rp"])
    pgs, _ = M.fetch(root, "gc_2rh", P, ["source_id", "astrometry_origin", "phot_g_mean_mag", "bp_rp", "ruwe"])
    pgs = pgs.to_pandas().drop_duplicates("source_id").set_index("source_id") if pgs is not None else pd.DataFrame(columns=["astrometry_origin", "phot_g_mean_mag", "bp_rp", "ruwe"])
    assert not ((pa_.quality_flag.fillna(0).to_numpy(dtype=np.int64) >> bit) & 1).any(), "a new counterpart is a duplication loser"

    # ---- apply ---------------------------------------------------------------------------------------
    out = m.set_index("sobject_id")
    out["correction"] = pd.Series(pd.NA, index=out.index, dtype="string")
    lc = cfg["low_confidence"]; tol = cc["g_tol"]
    for c in ["dr4_astrometry_origin"]:
        out[c] = out[c].astype(object)
    for r in pd.concat([rm, cp]).itertuples():
        p = int(r.new_gaiadr4_source_id); a = pa_.loc[p]
        ings = p in pgs.index
        out.loc[r.sobject_id, "gaiadr4_source_id"] = p
        out.loc[r.sobject_id, "dr4_duplicate_loser_source_id"] = (int(r.duplicate_loser_source_id)
                                                                  if pd.notna(r.duplicate_loser_source_id) else pd.NA)
        out.loc[r.sobject_id, "match_method"] = "dr4_duplicate_pair" if r.correction == "dr4_duplicate_pair_rematch" \
            else "close_pair_brighter"
        out.loc[r.sobject_id, ["dr4_ra", "dr4_dec", "dr4_pmra", "dr4_pmdec", "dr4_parallax"]] = \
            [a.ra, a.dec, a.pmra, a.pmdec, a.parallax]
        out.loc[r.sobject_id, "dr4_ruwe"] = pgs.ruwe.get(p, np.nan) if ings else a.ruwe
        out.loc[r.sobject_id, "dr4_phot_g_mean_mag"] = (pgs.phot_g_mean_mag.get(p, np.nan) if ings else pph.phot_g_mean_mag.get(p, np.nan))
        out.loc[r.sobject_id, "dr4_bp_rp"] = (pgs.bp_rp.get(p, np.nan) if ings else pph.bp_rp.get(p, np.nan))
        out.loc[r.sobject_id, "dr4_astrometry_origin"] = pgs.astrometry_origin.get(p) if ings else "all_source_astrometry"
        out.loc[r.sobject_id, "dr4_in_gaia_source"] = bool(ings)
        out.loc[r.sobject_id, "dr4_duplicate_loser_phot_g_mean_mag"] = r.duplicate_loser_g if pd.notna(r.duplicate_loser_source_id) \
            else np.nan
        # not a Dr3Neighbourhood pair: the neighbourhood columns describe nothing for the new counterpart
        for c in ["best_is_probable_match", "match_angular_distance_mas", "match_magnitude_difference", "match_pm_propagation",
                  "best_differs_from_nearest"]:
            out.loc[r.sobject_id, c] = pd.NA if str(out[c].dtype) == "boolean" else np.nan
        ra0, de0 = move(np.array([a.ra]), np.array([a.dec]), [a.pmra], [a.pmdec], float(out.loc[r.sobject_id, "pos_epoch"]) - dr4_epoch)
        out.loc[r.sobject_id, "match_sep_arcsec"] = sep_arcsec(np.array([out.loc[r.sobject_id, "ra"]]), np.array([out.loc[r.sobject_id, "dec"]]), ra0, de0)[0]
    gl = cor[cor.correction == "g_from_duplicate_loser"]
    out.loc[gl.sobject_id, "dr4_duplicate_loser_source_id"] = gl.duplicate_loser_source_id.values
    out.loc[gl.sobject_id, "dr4_duplicate_loser_phot_g_mean_mag"] = gl.duplicate_loser_g.values
    changed = pd.Index(pd.concat([rm.sobject_id, gl.sobject_id, cp.sobject_id]))
    out.loc[rm.sobject_id, "correction"] = "dr4_duplicate_pair_rematch"
    out.loc[cp.sobject_id, "correction"] = "close_pair_brighter"
    out.loc[gl.sobject_id, "correction"] = "g_from_duplicate_loser"
    o = out.loc[changed]
    out.loc[changed, "g_diff_galah_minus_dr4"] = o.phot_g_mean_mag - o.dr4_phot_g_mean_mag
    # _any: the loser's G when the counterpart has none (rematches) or when the loser carries the star's G
    g_any = o.dr4_phot_g_mean_mag.fillna(o.dr4_duplicate_loser_phot_g_mean_mag).where(
        o.correction != "g_from_duplicate_loser", o.dr4_duplicate_loser_phot_g_mean_mag)
    out.loc[changed, "g_diff_galah_minus_dr4_any"] = o.phot_g_mean_mag - g_any
    # low_confidence for corrected rows: G (with the loser's G) disagrees, or the star is far from the DR3 position.
    # Close-pair switches: G only. The DR3 position sits on the other component (0.2-0.4" away) by construction, and
    # the close_pair_brighter caveat already says so.
    sep_dr3 = cor.set_index("sobject_id").loser_sep_dr3_arcsec.reindex(changed)
    kind = out.loc[changed, "correction"].astype(str).to_numpy()
    far = np.where(kind == "g_from_duplicate_loser",
                   out.loc[changed, "match_angular_distance_mas"].astype(float) > lc["max_angular_distance_mas"],
                   np.where(kind == "close_pair_brighter", False, sep_dr3.values * 1000 > lc["max_angular_distance_mas"]))
    gd = out.loc[changed, "g_diff_galah_minus_dr4_any"]
    out.loc[changed, "low_confidence"] = ((gd.abs() > tol) | gd.isna()).to_numpy(bool) | far
    out["same_id_as_dr3"] = (out.gaiadr4_source_id == out.gaiadr3_source_id).astype("boolean")
    mt = out.gaiadr4_source_id.notna()
    cnt = out.loc[mt, "gaiadr4_source_id"].value_counts()
    out["dr4_n_galah"] = out.gaiadr4_source_id.map(cnt).fillna(0).astype(int)
    out["dr4_shared"] = out.dr4_n_galah > 1
    # close pairs: the other component, its G difference and separation
    bn = cor[cor.correction == "unchanged_bright_neighbour"]
    out["dr4_close_companion_source_id"] = pd.array([pd.NA] * len(out), dtype="Int64")
    out.loc[bn.sobject_id, "dr4_close_companion_source_id"] = bn.bright_source_id.values
    out.loc[cp.sobject_id, "dr4_close_companion_source_id"] = cp.old_gaiadr4_source_id.values
    out["close_pair_choice"] = pd.Series(pd.NA, index=out.index, dtype="string")
    out.loc[cp.sobject_id, "close_pair_choice"] = "brighter"
    out.loc[bn.sobject_id, "close_pair_choice"] = "equal_within_noise"
    out["close_pair_dg"] = np.nan        # G(companion) - G(counterpart), DR4
    out.loc[cp.sobject_id, "close_pair_dg"] = cp.close_pair_dg.values
    out.loc[bn.sobject_id, "close_pair_dg"] = -bn.close_pair_dg.values
    out["close_pair_sep_arcsec"] = np.nan
    both = pd.concat([cp, bn])
    out.loc[both.sobject_id, "close_pair_sep_arcsec"] = both.bright_sep_counterpart_arcsec.values

    # wrong GALAH positions found after matching: the id match is far from GALAH's ra/dec but on the 2MASS designation
    ic = cfg["input_checks"]
    r0, d0 = move(out.dr4_ra.to_numpy(float), out.dr4_dec.to_numpy(float), out.dr4_pmra.to_numpy(float),
                  out.dr4_pmdec.to_numpy(float), out.pos_epoch.to_numpy(float) - dr4_epoch)
    name_sep = sep_arcsec(out.name_ra.to_numpy(float), out.name_dec.to_numpy(float), r0, d0)
    idm = out.match_method.isin(["dr3_neighbourhood", "dr4_duplicate_pair", "close_pair_brighter"]).to_numpy(bool)
    newbad = idm & ~out.position_bad.fillna(False).to_numpy(bool) & \
        (out.match_sep_arcsec.to_numpy(float) > ic["matched_offset_arcsec"]) & (name_sep < ic["tmass_agree_arcsec"])
    print(f"position_bad added after matching (GALAH ra/dec > {ic['matched_offset_arcsec']}\" off, 2MASS designation on the "
          f"counterpart): {int(newbad.sum())}", list(out.index[newbad]), flush=True)
    out.loc[newbad, "position_bad"] = True
    out.loc[newbad, "position_bad_tmass"] = True

    # ---- best DR4 photometry of the star: g_gaia_dr4, bp_rp_gaia_dr4, photometry_source_gaia_dr4 -------------------
    # Default: the counterpart's own (ESA gaia_source; all_source_photometry if it is not in gaia_source). When DR4
    # published the star twice (dr4_duplicate_loser_source_id: the same star within 0.12"), G and BP-RP both come
    # from the brighter entry: an entry can lose the star's flux (observations split between the two entries, windows
    # not centred on the star) but not gain it. 2026-12-05: of 977 stars with a duplicate entry, 592 have photometry
    # only on the duplicate entry; in the other 385 the duplicate entry is brighter (by 0.26-3.8 mag) and agrees with
    # GALAH's DR3 G in every case (median 0.02 mag), the gaia_source entry in none. A "more G transits" rule failed for
    # 63 of them (scripts/explore/check_followups.py). The duplicate entry's RV goes to dynamics_binarity via the
    # interim file.
    lo = out.dr4_duplicate_loser_source_id.notna().to_numpy(bool)
    Lid = out.loc[lo, "dr4_duplicate_loser_source_id"].astype(np.int64).to_numpy()
    Pid = out.loc[lo, "gaiadr4_source_id"].astype(np.int64).to_numpy()
    ph2, _ = M.fetch(root, "AllSourcePhotometry", np.unique(np.r_[Lid, Pid]), ["source_id", "phot_g_mean_mag", "bp_rp", "phot_g_n_obs"])
    # (phot_g_n_obs is recorded in the interim file for the record; the rule uses G only)
    ph2 = ph2.to_pandas().drop_duplicates("source_id").set_index("source_id")
    rv2, _ = M.fetch(root, "AllSourceRvs", np.unique(Lid), ["source_id", "radial_velocity_single", "radial_velocity_single_error",
                                                            "radial_velocity_single_is_valid"])
    rv2 = rv2.to_pandas().drop_duplicates("source_id").set_index("source_id") if rv2 is not None else \
        pd.DataFrame(columns=["radial_velocity_single", "radial_velocity_single_error", "radial_velocity_single_is_valid"])
    pL, pP = ph2.reindex(Lid), ph2.reindex(Pid)
    use_L = pL.phot_g_mean_mag.notna().to_numpy() & ~(pP.phot_g_mean_mag.to_numpy(float) <= pL.phot_g_mean_mag.to_numpy(float))
    has_g = out.dr4_phot_g_mean_mag.notna().to_numpy()
    ings = out.dr4_in_gaia_source.fillna(False).to_numpy(bool)
    out["g_gaia_dr4"] = out.dr4_phot_g_mean_mag.astype(float)
    out["bp_rp_gaia_dr4"] = out.dr4_bp_rp.astype(float)
    src_ph = np.where(has_g, np.where(ings, "gaia_source", "all_source"), None).astype(object)
    idx = np.flatnonzero(lo)[use_L]
    out.iloc[idx, out.columns.get_loc("g_gaia_dr4")] = pL.phot_g_mean_mag.to_numpy(float)[use_L]
    out.iloc[idx, out.columns.get_loc("bp_rp_gaia_dr4")] = pL.bp_rp.to_numpy(float)[use_L]
    src_ph[idx] = "duplicate_entry"
    # counterparts in ESA's gaia_source take gaia_source's G / BP-RP, whichever path found them: position, manual and
    # rematched counterparts carry all_source_photometry values, which can differ from gaia_source by ~1 mmag
    # (GALAH DR3 run 2026-12-06: 170615002801229, 10.4936 vs 10.4922)
    fix = ings & (src_ph == "gaia_source") & (out.match_method != "dr3_neighbourhood").to_numpy()
    if fix.any():
        gsx, _ = M.fetch(root, "gc_2rh", out.loc[fix, "gaiadr4_source_id"].astype(np.int64).unique(),
                         ["source_id", "phot_g_mean_mag", "bp_rp"])
        gsx = gsx.to_pandas().drop_duplicates("source_id").set_index("source_id")
        k = out.loc[fix, "gaiadr4_source_id"].astype(np.int64).to_numpy()
        assert pd.Index(k).isin(gsx.index).all(), "gaia_source counterpart missing from GaiaSource"
        out.loc[fix, "g_gaia_dr4"] = gsx.phot_g_mean_mag.reindex(k).to_numpy(float)
        out.loc[fix, "bp_rp_gaia_dr4"] = gsx.bp_rp.reindex(k).to_numpy(float)
        print(f"best photometry taken from gaia_source for {int(fix.sum())} non-Dr3Neighbourhood counterparts", flush=True)
    out["photometry_source_gaia_dr4"] = pd.array(src_ph, dtype="string")
    dupv = pd.DataFrame({"sobject_id": out.index[lo], "gaiadr4_source_id": Pid, "dr4_duplicate_loser_source_id": Lid,
                         "photometry_from_duplicate_entry": use_L,
                         "counterpart_phot_g_mean_mag": pP.phot_g_mean_mag.to_numpy(float),
                         "counterpart_phot_g_n_obs": pP.phot_g_n_obs.to_numpy(float),
                         "duplicate_phot_g_n_obs": pL.phot_g_n_obs.to_numpy(float),
                         "duplicate_phot_g_mean_mag": pL.phot_g_mean_mag.to_numpy(float), "duplicate_bp_rp": pL.bp_rp.to_numpy(float),
                         **{f"duplicate_{c}": rv2[c].reindex(Lid).to_numpy() for c in
                            ["radial_velocity_single", "radial_velocity_single_error", "radial_velocity_single_is_valid"]}})
    dupv["duplicate_radial_velocity_single_is_valid"] = dupv.duplicate_radial_velocity_single_is_valid.astype("boolean")
    dfile = idir / "duplicate_entries.parquet"
    dupv.to_parquet(dfile, index=False)
    write_sidecar(dfile, description="Per GALAH star with a DR4 duplicate entry (dr4_duplicate_loser_source_id): both "
                  "entries' all_source G and G transit counts, the duplicate entry's photometry and all_source_rvs single RV, "
                  "and whether the photometry is taken from the duplicate entry (the brighter entry) "
                  "(read by dynamics_binarity.py).", counts={"rows": len(dupv), "photometry_from_duplicate_entry": int(use_L.sum())})
    print("photometry_source_gaia_dr4:", out.photometry_source_gaia_dr4.value_counts(dropna=False).to_dict(),
          "| duplicate entries:", int(lo.sum()), "used:", int(use_L.sum()), flush=True)

    status, note, mflags = match_status(out, cfg, cor.set_index("sobject_id").correction.reindex(out.index))
    out["match_status"] = status
    out["match_note"] = note
    out["match_flags"] = mflags
    add_star_notes(out, cfg)
    out["star_note"] = out.star_note.astype("string")
    out = out.reset_index()
    assert len(out) == n0 and out.sobject_id.is_unique and out.gaiadr4_source_id.dtype == "Int64"
    assert out.dr4_duplicate_loser_source_id.dtype == "Int64"

    # corrections table: new state next to the old one
    o2 = out.set_index("sobject_id").loc[cor.sobject_id]
    cor["tmass_id"] = o2.tmass_id.values; cor["gaiadr3_source_id"] = o2.gaiadr3_source_id.values
    cor["galah_g"] = o2.phot_g_mean_mag.values
    cor["new_dr4_phot_g_mean_mag"] = o2.dr4_phot_g_mean_mag.values
    cor["old_g_diff_galah_minus_dr4"] = cor.galah_g - cor.old_dr4_phot_g_mean_mag
    cor["new_g_gaia_dr4"] = o2.g_gaia_dr4.values                 # best G of the star after the corrections
    cor["new_g_diff_galah_minus_dr4"] = cor.galah_g - cor.new_g_gaia_dr4
    cor["new_low_confidence"] = o2.low_confidence.values
    cor["new_in_gaia_source"] = o2.dr4_in_gaia_source.values
    cor["new_dr4_shared"] = o2.dr4_shared.values
    rule = {"g_from_duplicate_loser": "counterpart kept; its duplication loser (quality_flag bit 3) has |G - G_GALAH| < g_tol",
            "dr4_duplicate_pair_rematch": "counterpart -> preferred entry of a duplication loser with |G - G_GALAH| < g_tol "
                                          "within max_sep_dr3_arcsec of the DR3 position; old counterpart fainter by > rematch_min_dg",
            "close_pair_brighter": "a non-duplicate source with GALAH-like G within max_sep_dr3_arcsec, brighter than the counterpart by "
                                   "> close_pair_min_dg (a pair DR3 did not resolve): counterpart -> that component (its preferred "
                                   "entry if it is a duplication loser); the old counterpart -> dr4_close_companion_source_id",
            "unchanged_bright_neighbour": "as close_pair_brighter but brighter by <= close_pair_min_dg (equal within the noise): "
                                          "counterpart kept",
            "unchanged_no_alternative": "no source with GALAH-like G within max_sep_dr3_arcsec"}
    cor["rule"] = cor.correction.map(rule)
    lead = ["sobject_id", "tmass_id", "gaiadr3_source_id", "correction", "old_gaiadr4_source_id", "new_gaiadr4_source_id",
            "duplicate_loser_source_id", "galah_g", "old_dr4_phot_g_mean_mag", "new_dr4_phot_g_mean_mag", "duplicate_loser_g",
            "new_g_gaia_dr4", "old_g_diff_galah_minus_dr4", "new_g_diff_galah_minus_dr4", "old_match_angular_distance_mas",
            "old_sep_dr3_arcsec",
            "loser_sep_dr3_arcsec", "old_low_confidence", "new_low_confidence", "new_in_gaia_source", "new_dr4_shared"]
    cor = cor[lead + [c for c in cor.columns if c not in lead]].sort_values(["correction", "sobject_id"])
    counts = {"examined": len(cor), **{k: int(v) for k, v in cor.correction.value_counts().items()},
              "low_confidence_before": int(m.low_confidence.sum()), "low_confidence_after": int(out.low_confidence.sum()),
              "dr4_shared_stars_after": int(out.dr4_shared.sum()), "position_bad_added_after_match": int(newbad.sum()),
              "rematch_new_counterpart_shared": int(cor.loc[cor.correction == "dr4_duplicate_pair_rematch", "new_dr4_shared"].sum())}
    cf = odir / prod("match_corrections.parquet")
    cor.to_parquet(cf, index=False)
    write_sidecar(cf, corrections=cc, counts=counts, rules=rule, source=str(src),
                  description="One row per id match examined by scripts/xmatch_corrections.py (DR4 G fainter than GALAH G "
                              "by > examine_min_dg), with the category, the old and new counterpart and the evidence.")

    mc = combined_meta["counts"]
    mc["match_status"] = out.match_status.value_counts().to_dict()
    mc["match_note_codes"] = {k: int(out.match_note.str.split(";").apply(lambda x: k in x).sum()) for k in NOTE_CODES}
    mc["match_flags_bits"] = {f"{b_} {c}": int(((out.match_flags.to_numpy(np.int64) >> b_) & 1).sum()) for b_, c in MATCH_FLAG_BITS.items()}
    mc["star_note"] = int(out.star_note.notna().sum())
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
    meta["match_flags_bits"] = {str(b_): c for b_, c in MATCH_FLAG_BITS.items()}
    # every column under its internal name, for diagnostics (not shipped)
    ff = match_full_path(cfg)
    out.to_parquet(ff, index=False)
    write_sidecar(ff, **meta, counts=mc, description="Match table with every column under its internal name (diagnostic "
                  "scripts); the published table renames (common.MATCH_RENAME) and drops (common.MATCH_DROP) columns")
    pub = out.drop(columns=MATCH_DROP).rename(columns=MATCH_RENAME)
    lead = ["sobject_id", "tmass_id", "gaiadr3_source_id", "gaiadr4_source_id", "match_status", "match_note", "match_flags",
            "star_note", "match_method", "correction", "low_confidence"]
    pub = pub[lead + [c for c in pub.columns if c not in lead]]
    meta["renamed_from_internal"] = MATCH_RENAME; meta["dropped_internal_columns"] = MATCH_DROP
    # GALAH DR3 run: link every row to GALAH DR4 (config galah_dr4_link) and compare the two crossmatches
    lk = cfg.get("galah_dr4_link")
    if lk:
        from astropy.io import fits as F
        with F.open(path(lk["allstar"]), memmap=True) as h:
            d4 = pd.DataFrame({"s4": np.asarray(h[1].data["sobject_id"]).astype(np.int64),
                               "t4": np.char.strip(np.asarray(h[1].data["tmass_id"]).astype(str)),
                               "g4": np.asarray(h[1].data["gaiadr3_source_id"]).astype(np.int64)})
        bad = {"", "Checked_No_2MASS", "VESTA"}
        # exact joins only: Series.map on nullable ids goes through float64 and links ids 128 apart (19-digit Gaia ids)
        by_t = d4[~d4.t4.isin(bad)].drop_duplicates("t4").rename(columns={"t4": "tmass_id", "s4": "s4_t"})[["tmass_id", "s4_t"]]
        by_g = d4[d4.g4 > 0].drop_duplicates("g4")[["g4", "s4"]]
        lnk = pub[["tmass_id", "gaiadr3_source_id"]].copy()
        lnk["g"] = lnk.gaiadr3_source_id.astype("Int64").fillna(-1).to_numpy(np.int64)
        lnk = lnk.merge(by_t, on="tmass_id", how="left", validate="many_to_one")
        lnk = lnk.merge(by_g.rename(columns={"g4": "g", "s4": "s4_g"}), on="g", how="left", validate="many_to_one")
        assert len(lnk) == len(pub)
        # never .to_numpy() a nullable Int64 column: with nulls it returns float64 (rounds Gaia ids); align the index instead
        s4 = lnk.s4_t.astype("Int64").fillna(lnk.s4_g.astype("Int64"))
        pub["galah_dr4_sobject_id"] = s4.set_axis(pub.index)
        pub["in_galah_dr4"] = pub.galah_dr4_sobject_id.notna()
        m4 = read_parquet_pd(path(lk["match"]), ["sobject_id", "gaiadr4_source_id"]).rename(
            columns={"sobject_id": "galah_dr4_sobject_id", "gaiadr4_source_id": "gaiadr4_source_id_galah_dr4"})
        m4["galah_dr4_sobject_id"] = m4.galah_dr4_sobject_id.astype("Int64")
        pub["gaiadr4_source_id_galah_dr4"] = pub[["galah_dr4_sobject_id"]].merge(
            m4, on="galah_dr4_sobject_id", how="left", validate="many_to_one").gaiadr4_source_id_galah_dr4.astype("Int64").set_axis(pub.index)
        for c4 in ["galah_dr4_sobject_id", "gaiadr4_source_id_galah_dr4"]:
            pub[c4] = pub[c4].astype("Int64")
        both = pub.gaiadr4_source_id.notna() & pub.gaiadr4_source_id_galah_dr4.notna()
        pub["same_counterpart_as_galah_dr4"] = pd.array(np.where(both, pub.gaiadr4_source_id == pub.gaiadr4_source_id_galah_dr4,
                                                                  None), dtype="boolean")
        mc["galah_dr4_link"] = {"in_galah_dr4": int(pub.in_galah_dr4.sum()), "linked_by_gaia_id_only": int((lnk.s4_t.isna().to_numpy() & pub.in_galah_dr4.to_numpy()).sum()), "both_matched": int(both.sum()),
                                "same_counterpart": int(pub.same_counterpart_as_galah_dr4.sum())}
        print("GALAH DR4 link:", mc["galah_dr4_link"], flush=True)
    write_match_table(pub, odir / prod("match.parquet"), **meta, counts=mc,
                      combined_from=str(src), combined_git=combined_meta["git"])
    print(json.dumps(counts, indent=1))


if __name__ == "__main__":
    main()
