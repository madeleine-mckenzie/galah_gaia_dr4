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
SWAP = {  # allstar column -> (dynamics column, new name, unit, description <= 68 chars: one FITS TCOMM card)
    "phot_g_mean_mag": ("phot_g_mean_mag", "phot_g_mean_mag", "mag", "Gaia DR4 G magnitude (see photometry_source_id_gaia_dr4)"),
    "bp_rp": ("bp_rp", "bp_rp", "mag", "Gaia DR4 BP-RP colour (see photometry_source_id_gaia_dr4)"),
    "ruwe": ("ruwe", "ruwe", None, "Gaia DR4 renormalised unit weight error"),
    "parallax": ("parallax", "parallax", "mas", "Gaia DR4 parallax (see astrometry_source)"),
    "parallax_error": ("parallax_error", "parallax_error", "mas", "Gaia DR4 parallax error"),
    "rv_gaia_dr3": ("radial_velocity", "rv_gaia_dr4", "km/s", "Gaia DR4 radial velocity (see rv_source)"),
    "e_rv_gaia_dr3": ("radial_velocity_error", "e_rv_gaia_dr4", "km/s", "Gaia DR4 radial velocity error"),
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
                cols[n] = pa.array(np.char.rstrip(a.astype(str)))  # FITS pads with trailing blanks; leading ones are GALAH's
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
            # same type as GALAH's column (float32 'E' is also Gaia's native precision for these)
            gt = pa.float32() if np.dtype(cols[n].type.to_pandas_dtype()) == np.float32 else pa.float64()
            v = rvv[n] if n in rvv else phot[n] if n in phot else dyn[dcol].to_numpy(zero_copy_only=False).astype(float)
            arr = pa.array(v.astype(gt.to_pandas_dtype()), gt, mask=np.isnan(v))
            arrays.append(arr); fields.append(new); meta[new] = (unit, desc)
            if n == "bp_rp":
                arrays.append(pa.array([None if x is pd.NA else int(x) for x in phot_src], pa.int64()))
                fields.append("photometry_source_id_gaia_dr4")
                meta["photometry_source_id_gaia_dr4"] = (None, "Gaia DR4 source_id of the photometry (duplicate entry if it has the light)")
        else:
            arrays.append(cols[n]); fields.append(n)
            meta[n] = (galah_unit.get(n), galah_desc.get(n) or "")  # GALAH's own text, unchanged
        if n == "gaiadr3_source_id":
            arrays.append(dyn["gaiadr4_source_id"].combine_chunks()); fields.append("gaiadr4_source_id")
            meta["gaiadr4_source_id"] = (None, "Gaia DR4 source_id of the counterpart (null if none)")
    for c in dyn.column_names:
        if c in DYN_SKIP:
            continue
        new = DYN_RENAME.get(c, c)
        assert new not in fields, f"name clash: {new}"
        arrays.append(pa.array(list(rv_src), pa.string()) if c == "rv_source" else dyn[c].combine_chunks()); fields.append(new)
        u, d = dmeta.get(c, (None, ""))
        meta[new] = (u, d)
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
    ff = path(cfg["output_dir"]).parent / "output_fits" / f"{NAME}.fits"
    write_fits(t, meta, src, ff)
    write_sidecar(ff, rows=t.num_rows, columns=t.num_columns, galah_allstar=str(src), description=desc,
                  note="GALAH columns copied with GALAH's own FITS column definitions and data (format, TNULL, TUCD, TCOMM); "
                       "other columns: TNULL only where the column has nulls; long descriptions as CONTINUE cards, as in GALAH's file")


def write_fits(t, meta, galah_file, ff):
    """FITS copy that keeps GALAH's column definitions for GALAH's columns (and their raw data, for unchanged ones);
    other columns get TNULL only when they contain nulls; nullable booleans become int16 with TNULL -1.
    Reads the file back and compares every column with the Arrow table."""
    swapped_new = {v[1]: k for k, v in SWAP.items()}
    with fits.open(galah_file, memmap=True) as h:
        gh = h[1].header; gd = h[1].data
        gcols = {c.name: c for c in h[1].columns}
        gnum = {gh[f"TTYPE{i}"]: i for i in range(1, gh["TFIELDS"] + 1)}
        out_cols, cards = [], []
        for name in t.column_names:
            a = t[name].combine_chunks()
            unit, desc = meta.get(name, (None, ""))
            ucd = None
            if name in swapped_new:  # DR4 value in GALAH's column definition (checked first: some keep GALAH's name)
                c = gcols[swapped_new[name]]
                v = a.to_numpy(zero_copy_only=False).astype(float)
                col = fits.Column(name=name, format=c.format, unit=unit, array=v.astype(np.float32 if c.format == "E" else np.float64))
                ucd = gh.get(f"TUCD{gnum[swapped_new[name]]}")
            elif name in gcols:  # unchanged GALAH column: GALAH's definition and data
                c = gcols[name]
                col = fits.Column(name=name, format=c.format, null=c.null, unit=c.unit, disp=c.disp, array=np.asarray(gd[name]))
                desc = gh.get(f"TCOMM{gnum[name]}"); ucd = gh.get(f"TUCD{gnum[name]}")
            else:
                ty, nn = a.type, a.null_count
                if pa.types.is_floating(ty):
                    v = a.to_numpy(zero_copy_only=False).astype(np.float32 if ty == pa.float32() else np.float64)
                    col = fits.Column(name=name, format="E" if ty == pa.float32() else "D", unit=unit, array=v)
                elif pa.types.is_integer(ty):
                    dt = {8: np.int16, 16: np.int16, 32: np.int32, 64: np.int64}[ty.bit_width]
                    fmt = {np.int16: "I", np.int32: "J", np.int64: "K"}[dt]
                    nullv = int(np.iinfo(dt).min) if nn else None
                    v = pc.fill_null(a, nullv).to_numpy(zero_copy_only=False).astype(dt) if nn else a.to_numpy(zero_copy_only=False).astype(dt)
                    col = fits.Column(name=name, format=fmt, null=nullv, unit=unit, array=v)
                elif pa.types.is_boolean(ty):
                    if nn:
                        v = np.where(a.is_null().to_numpy(zero_copy_only=False), -1,
                                     pc.fill_null(a, False).to_numpy(zero_copy_only=False).astype(np.int16)).astype(np.int16)
                        col = fits.Column(name=name, format="I", null=-1, array=v)
                    else:
                        col = fits.Column(name=name, format="L", array=a.to_numpy(zero_copy_only=False).astype(bool))
                elif pa.types.is_string(ty) or pa.types.is_large_string(ty):
                    v = np.array([x if x is not None else "" for x in a.to_pylist()], dtype=str)
                    w = max(1, int(np.char.str_len(v).max()) if len(v) else 1)
                    col = fits.Column(name=name, format=f"{w}A", array=v)
                else:
                    raise TypeError(f"{name}: {ty}")
            out_cols.append(col)
            cards.append((desc or "", ucd))
        hdu = fits.BinTableHDU.from_columns(out_cols, name=gh.get("EXTNAME") or "GALAH_DR4_GAIADR4")
        for i, (desc, ucd) in enumerate(cards, start=1):
            if desc:
                hdu.header[f"TCOMM{i}"] = desc.encode("ascii", "replace").decode()  # long text -> CONTINUE cards, as GALAH's file
            if ucd:
                hdu.header[f"TUCD{i}"] = ucd
        ff.parent.mkdir(parents=True, exist_ok=True)
        hdu.writeto(ff, overwrite=True)
    # read-back check
    with fits.open(ff, memmap=True) as h:
        d = h[1].data; hd = h[1].header
        g = fits.open(galah_file, memmap=True)[1].data
        for i, name in enumerate(t.column_names, start=1):
            a = t[name].combine_chunks(); x = np.asarray(d[name])
            nullv = hd.get(f"TNULL{i}")
            if name in swapped_new:  # DR4 values: equal to the table, and not GALAH's DR3 values
                ref = a.to_numpy(zero_copy_only=False).astype(x.dtype)
                old = np.asarray(g[swapped_new[name]]).astype(x.dtype)
                ok = np.array_equal(ref, x, equal_nan=True) and not np.array_equal(old, x, equal_nan=True)
                assert hd.get(f"TCOMM{i}", "").startswith("Gaia DR4"), f"{name}: description is not DR4"
            elif name in gcols:  # unchanged GALAH column: must equal GALAH's file exactly
                ok = np.array_equal(x, np.asarray(g[name]), equal_nan=x.dtype.kind == "f")
            elif pa.types.is_floating(a.type):
                ref = a.to_numpy(zero_copy_only=False).astype(x.dtype)
                ok = np.array_equal(ref, x, equal_nan=True)
            elif pa.types.is_string(a.type):
                ok = (np.char.rstrip(x.astype(str)) == np.array([v or "" for v in a.to_pylist()], dtype=str)).all()
            elif pa.types.is_boolean(a.type) and a.null_count:
                ref = np.where(a.is_null().to_numpy(zero_copy_only=False), -1, pc.fill_null(a, False).to_numpy(zero_copy_only=False))
                ok = (ref == x).all()
            else:
                isn = a.is_null().to_numpy(zero_copy_only=False)
                ok = (x[~isn] == a.to_numpy(zero_copy_only=False)[~isn] if a.null_count == 0 else
                      pc.drop_null(a).to_numpy(zero_copy_only=False) == x[~isn]).all() and (not isn.any() or (x[isn] == nullv).all())
            assert ok, f"FITS read-back differs: {name}"
    print(f"wrote {ff} (read back: every column equal)")


if __name__ == "__main__":
    main()
