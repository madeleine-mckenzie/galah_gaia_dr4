"""Publication catalogue: the GALAH DR4 allstar catalogue with its Gaia DR3 values swapped for Gaia DR4.

Output <output_dir>/galah_dr4_allstar_gaiadr4.parquet (one row per allstar row, same order; FITS copy by
slurm/fits_copies.sh). Units and descriptions are embedded (VOTable header), so TOPCAT and the FITS copy show them.

Columns, in order:
  1. every GALAH DR4 allstar column, unchanged and in GALAH's order, except:
       gaiadr4_source_id               inserted after gaiadr3_source_id (null for the 3 unmatched spectra)
       phot_g_mean_mag, bp_rp, ruwe,   Gaia DR4 values of the counterpart, replacing GALAH's Gaia DR3 values
                                       (G and BP-RP from the DR4 duplicate entry for the 384 stars whose light it
                                       carries; photometry_source_id_gaia_dr4, inserted after bp_rp, says which)
       parallax, parallax_error        (same names; parallax / pm as in the dynamics table, i.e. from the adopted
                                       binary orbit for the 9,855 DR4 known-issue stars, astrometry_source says which)
       rv_gaia_dr3, e_rv_gaia_dr3  ->  rv_gaia_dr4, e_rv_gaia_dr4 (dynamics radial_velocity; for those 384 stars without
                                       one, the duplicate entry's valid radial_velocity_single; rv_source says which)
     GALAH quantities that GALAH computed from Gaia DR3 inputs are NOT recomputed (see GALAH_DR3_DERIVED: their
     descriptions say so).
  2. the Gaia DR4 block of galah_dr4_gaia_dr4_dynamics_binarity: ra_gaia_dr4 / dec_gaia_dr4 (J2017.5, renamed from
     ra / dec, which stay GALAH's), astrometry errors and correlations, proper motions, RV statistics, the
     one-row non-single-star summary, binary-product membership, blend flag, binary_evidence.
No match diagnostics (match_method, match_status, ...): those are in galah_dr4_gaia_dr4_match (join on sobject_id).
Precision: as in the sources (GALAH float32, Gaia DR4 float64). The full Gaia tables stay separate (tables/).

Usage: python scripts/publication_catalogue.py
"""
import xml.etree.ElementTree as ET
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq
from astropy.io import fits
from galah_dr4x.common import VOT_KEY, load_config, path, write_sidecar

NAME = "galah_dr4_allstar_gaiadr4"
SWAP = {  # allstar column -> (dynamics column, new name, unit, description)
    "phot_g_mean_mag": ("phot_g_mean_mag", "phot_g_mean_mag", "mag", "Gaia DR4 G mean magnitude of the counterpart (replaces GALAH's Gaia DR3 value)"),
    "bp_rp": ("bp_rp", "bp_rp", "mag", "Gaia DR4 BP-RP colour of the counterpart (replaces GALAH's Gaia DR3 value)"),
    "ruwe": ("ruwe", "ruwe", None, "Gaia DR4 RUWE of the counterpart (null when the astrometry comes from a non-single-star or source-environment solution; replaces DR3)"),
    "parallax": ("parallax", "parallax", "mas", "Gaia DR4 parallax of the counterpart (adopted orbit for DR4 known-issue stars, see astrometry_source; replaces DR3)"),
    "parallax_error": ("parallax_error", "parallax_error", "mas", "Gaia DR4 parallax error (replaces DR3)"),
    "rv_gaia_dr3": ("radial_velocity", "rv_gaia_dr4", "km/s", "Gaia DR4 radial velocity of the counterpart (rv_source says which DR4 table; replaces rv_gaia_dr3)"),
    "e_rv_gaia_dr3": ("radial_velocity_error", "e_rv_gaia_dr4", "km/s", "Gaia DR4 radial velocity error (replaces e_rv_gaia_dr3)"),
}
# GALAH outputs computed with Gaia DR3 parallax-based distances (Buder et al. 2024): kept as published
GALAH_DR3_DERIVED = ["logg", "e_logg", "mass", "age", "lbol", "r_med", "r_lo", "r_hi"]
DYN_SKIP = {"sobject_id", "tmass_id", "gaiadr3_source_id", "gaiadr4_source_id", "match_method",
            *[v[0] for v in SWAP.values()]}
DYN_RENAME = {"ra": "ra_gaia_dr4", "dec": "dec_gaia_dr4", "ra_error": "ra_error_gaia_dr4", "dec_error": "dec_error_gaia_dr4"}


def vot_meta(schema):
    """name -> (unit, description) from an embedded VOTable header."""
    out = {}
    md = schema.metadata or {}
    if VOT_KEY not in md:
        return out
    for el in ET.fromstring(md[VOT_KEY]).iter():
        if el.tag.split("}")[-1] == "FIELD":
            d = next((c for c in el if c.tag.split("}")[-1] == "DESCRIPTION"), None)
            out[el.get("name")] = (el.get("unit"), " ".join((d.text or "").split()) if d is not None else "")
    return out


def main():
    import importlib.util
    from galah_dr4x.common import REPO
    spec = importlib.util.spec_from_file_location("db", REPO / "scripts/dynamics_binarity.py")
    db = importlib.util.module_from_spec(spec); spec.loader.exec_module(db)
    cfg = load_config(); gv = load_config("config/galah_validation.yaml"); out = path(cfg["output_dir"])
    src = path(gv["allstar"])
    with fits.open(src, memmap=True) as h:
        hdr = h[1].header; data = h[1].data
        names = list(data.columns.names)
        galah_desc = {hdr[f"TTYPE{i}"]: hdr.get(f"TCOMM{i}", "") for i in range(1, len(names) + 1)}
        galah_unit = {hdr[f"TTYPE{i}"]: hdr.get(f"TUNIT{i}") for i in range(1, len(names) + 1)}
        cols = {}
        for n in names:
            a = np.asarray(data[n])
            if a.dtype.kind in "SU":
                cols[n] = pa.array(np.char.strip(a.astype(str)))
            else:
                a = a.astype(a.dtype.newbyteorder("="))
                cols[n] = pa.array(a)
    n_rows = len(cols["sobject_id"])
    dyn = pq.read_table(out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet")
    dmeta = vot_meta(dyn.schema)
    # align dynamics rows to allstar order
    sid = cols["sobject_id"].to_numpy()
    dsid = dyn["sobject_id"].to_numpy()
    assert len(dsid) == n_rows and len(np.unique(dsid)) == n_rows
    order = pc.index_in(pa.array(sid), pa.array(dsid)).to_numpy(zero_copy_only=False)
    assert not np.isnan(order.astype(float)).any(), "allstar sobject_id missing from dynamics"
    dyn = dyn.take(pa.array(order))
    assert (dyn["sobject_id"].to_numpy() == sid).all()

    # photometry of the GALAH star: for corrections g_from_duplicate_loser the counterpart's own G is faint and its
    # DR4 duplicate entry carries the star's light (galah_dr4_gaia_dr4_match_corrections): take G and BP-RP from there
    from galah_dr4x import dr4_mirror as M
    from galah_dr4x.common import read_parquet_pd
    mt = read_parquet_pd(out / "galah_dr4_gaia_dr4_match.parquet",
                         ["sobject_id", "gaiadr4_source_id", "correction", "dr4_duplicate_loser_source_id"]).set_index("sobject_id").loc[sid]
    use_dup = (mt.correction == "g_from_duplicate_loser").fillna(False).to_numpy(bool)
    dup_ids = mt.dr4_duplicate_loser_source_id[use_dup].astype(np.int64).to_numpy()
    ph, _ = M.fetch(M.root(cfg["dr4_root"]), "AllSourcePhotometry", dup_ids, ["source_id", "phot_g_mean_mag", "bp_rp"])
    ph = ph.to_pandas().drop_duplicates("source_id").set_index("source_id").reindex(dup_ids)
    assert ph.phot_g_mean_mag.notna().all(), "duplicate entry without G"
    phot = {"phot_g_mean_mag": dyn["phot_g_mean_mag"].to_numpy(zero_copy_only=False).astype(float).copy(),
            "bp_rp": dyn["bp_rp"].to_numpy(zero_copy_only=False).astype(float).copy()}
    phot["phot_g_mean_mag"][use_dup] = ph.phot_g_mean_mag.to_numpy(float)
    phot["bp_rp"][use_dup] = ph.bp_rp.to_numpy(float)
    phot_src = mt.gaiadr4_source_id.copy()
    phot_src[use_dup] = dup_ids
    print(f"photometry from the DR4 duplicate entry for {int(use_dup.sum())} stars")
    # RV: ESA's counterpart RV if it has one, else the duplicate entry's radial_velocity_single when is_valid (the rule
    # gaia_source_fill.py uses for duplicate pairs)
    rv, _ = M.fetch(M.root(cfg["dr4_root"]), "AllSourceRvs", dup_ids,
                    ["source_id", "radial_velocity_single", "radial_velocity_single_error", "radial_velocity_single_is_valid"])
    rv = rv.to_pandas().drop_duplicates("source_id").set_index("source_id").reindex(dup_ids)
    rvv = {"rv_gaia_dr3": dyn["radial_velocity"].to_numpy(zero_copy_only=False).astype(float).copy(),
           "e_rv_gaia_dr3": dyn["radial_velocity_error"].to_numpy(zero_copy_only=False).astype(float).copy()}
    rv_src = np.array(dyn["rv_source"].to_pylist(), dtype=object)
    idx = np.flatnonzero(use_dup)
    take = (rv.radial_velocity_single_is_valid.astype("boolean").fillna(False).to_numpy(bool)
            & rv.radial_velocity_single.notna().to_numpy() & np.isnan(rvv["rv_gaia_dr3"][idx]))
    rvv["rv_gaia_dr3"][idx[take]] = rv.radial_velocity_single.to_numpy(float)[take]
    rvv["e_rv_gaia_dr3"][idx[take]] = rv.radial_velocity_single_error.to_numpy(float)[take]
    rv_src[idx[take]] = "all_source_rvs (duplicate entry)"
    print(f"RV from the DR4 duplicate entry (valid radial_velocity_single) for {int(take.sum())} stars")

    fields, arrays, meta = [], [], {}
    for n in names:
        if n in SWAP:
            dcol, new, unit, desc = SWAP[n]
            if n in rvv:
                arr = pa.array(rvv[n], pa.float64(), mask=np.isnan(rvv[n]))
            elif n in phot:
                arr = pa.array(phot[n], pa.float64(), mask=np.isnan(phot[n]))
                desc += "; for stars whose DR4 duplicate entry carries their light, that entry's value (photometry_source_id_gaia_dr4)"
            else:
                arr = dyn[dcol].combine_chunks()
            arrays.append(arr); fields.append(new); meta[new] = (unit, desc)
            if n == "bp_rp":
                arrays.append(pa.array([None if x is pd.NA else int(x) for x in phot_src], pa.int64()))
                fields.append("photometry_source_id_gaia_dr4")
                meta["photometry_source_id_gaia_dr4"] = (None, "Gaia DR4 source_id whose photometry gives phot_g_mean_mag and bp_rp: "
                                                         "gaiadr4_source_id, or its DR4 duplicate entry when that carries the star's light")
        else:
            arrays.append(cols[n]); fields.append(n)
            d = galah_desc.get(n) or ""
            if n in ("ra", "dec"):
                d += " (GALAH allstar value; agrees with the 2MASS designation, epoch ~2000, not Gaia DR3 J2016.0)"
            if n in GALAH_DR3_DERIVED:
                d += " (GALAH DR4 value, computed with Gaia DR3 inputs; not recomputed with DR4)"
            meta[n] = (galah_unit.get(n), "GALAH DR4: " + d)
        if n == "gaiadr3_source_id":
            arrays.append(dyn["gaiadr4_source_id"].combine_chunks()); fields.append("gaiadr4_source_id")
            meta["gaiadr4_source_id"] = (None, "Gaia DR4 source_id of the counterpart (galah_dr4_gaia_dr4_match; null if none)")
    for c in dyn.column_names:
        if c in DYN_SKIP:
            continue
        new = DYN_RENAME.get(c, c)
        assert new not in fields, f"name clash: {new}"
        arrays.append(pa.array(list(rv_src), pa.string()) if c == "rv_source" else dyn[c].combine_chunks()); fields.append(new)
        u, d = dmeta.get(c, (None, ""))
        meta[new] = (u, "Gaia DR4 (dynamics table): " + d)
    t = pa.Table.from_arrays(arrays, names=fields)
    desc = ("GALAH DR4 allstar (240705) with Gaia DR4: Gaia DR3 values (G, BP-RP, RUWE, parallax, RV) replaced by those of "
            "the Gaia DR4 counterpart, plus Gaia DR4 astrometry, RV statistics and non-single-star information. "
            "Match details: galah_dr4_gaia_dr4_match. Full Gaia DR4 tables: tables/.")
    t = t.replace_schema_metadata({VOT_KEY: db.votable_header(t, meta, NAME, desc)})
    f = out / f"{NAME}.parquet"
    pq.write_table(t, f, compression="zstd")
    write_sidecar(f, rows=t.num_rows, columns=t.num_columns, galah_allstar=str(src), description=desc,
                  swapped={k: v[1] for k, v in SWAP.items()}, galah_dr3_derived_kept=GALAH_DR3_DERIVED,
                  dynamics_renamed=DYN_RENAME)
    print(f"wrote {f}: {t.num_rows:,} rows x {t.num_columns} columns")


if __name__ == "__main__":
    main()
