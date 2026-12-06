"""Give tables/gaia_source one row per GALAH spectrum, so a TOPCAT join on sobject_id matches every star.

ESA's gaia_source has rows for 917,192 of the 917,583 matched GALAH stars. The other 391 counterparts are DR4
duplicate pairs (a preferred entry plus a "loser" flagged by quality_flag bit 3; probable DR3 binaries / close
pairs, reports/xmatch/no_candidate.md) that are only in all_source. For them this script adds a row:
  - astrometry, RUWE, IPD and other all_source_astrometry columns of the preferred entry (= gaiadr4_source_id);
  - all_source_photometry and all_source_rvs columns of the duplicate entry, which carries them (the preferred
    entry has none), read from the DR4 mirror; the preferred entry's values if it has no duplicate;
    radial_velocity / radial_velocity_error <- radial_velocity_single / _error when radial_velocity_single_is_valid;
  - all_source_flags columns of the preferred entry;
  only columns with the same name in gaia_source are filled; the rest stay null.
Counterparts in Bright_stars/BrightSourceAstrometry (match_method bright_source: Aldebaran, Arcturus) get a row
with the bright_source_astrometry columns of the same name (position, ref_epoch; that table has no photometry).
The GALAH spectra without a DR4 counterpart get a row with only sobject_id.
Added columns: row_origin, gaiadr4_duplicate_source_id, photometry_source_id (descriptions in common.ADDED_COLUMNS).
Idempotent: earlier filled rows are removed first.

Usage: python scripts/gaia_source_fill.py
"""
from __future__ import annotations
import datetime, json, os, pathlib, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from galah_dr4x.common import fix_votable_meta, git_state, load_config, path, read_parquet_pd  # noqa: E402
from galah_dr4x import dr4_mirror  # noqa: E402

NEW = ["row_origin", "gaiadr4_duplicate_source_id", "photometry_source_id"]
ORIGIN_GS, ORIGIN_AS, ORIGIN_NONE = "gaia_source", "all_source: DR4 duplicate pair", "no DR4 counterpart"
ORIGIN_BRIGHT = "bright_source_astrometry"


def main():
    cfg = load_config()
    out = path(cfg["output_dir"])
    T = out / cfg["tables"]["output_subdir"]
    f = T / "gaia_source.parquet"
    gs = pq.read_table(f)
    if "row_origin" in gs.column_names:  # idempotent: back to ESA's rows
        keep = pc.equal(gs["row_origin"], ORIGIN_GS)
        gs = gs.filter(keep).drop(NEW)
    esa_md = gs.schema.metadata
    n_esa = gs.num_rows
    m = read_parquet_pd(out / "galah_dr4_gaia_dr4_match.parquet",
                        columns=["sobject_id", "gaiadr4_source_id", "match_method", "gaiadr4_in_gaia_source",
                                 "gaiadr4_duplicate_source_id", "g_gaia_dr4", "photometry_source_gaia_dr4"]
                        ).rename(columns={"gaiadr4_in_gaia_source": "dr4_in_gaia_source",
                                          "gaiadr4_duplicate_source_id": "dr4_duplicate_loser_source_id"})
    in_gs = set(gs["sobject_id"].to_pylist())
    isb = (m.match_method == "bright_source").to_numpy(bool)
    add = m[m.gaiadr4_source_id.notna() & ~m.sobject_id.isin(in_gs) & ~isb].copy()
    brt = m[isb].copy()
    none = m[m.gaiadr4_source_id.isna()].copy()
    assert len(add) + len(brt) == (m.dr4_in_gaia_source == False).sum(), "matched-but-not-in-gaia_source count mismatch"  # noqa: E712
    print(f"ESA rows {n_esa:,}; adding {len(add)} duplicate-pair rows, {len(brt)} bright-source rows and {len(none)} blank rows")

    cols = gs.column_names
    rows = pd.DataFrame({c: pd.Series([None] * len(add), dtype=object) for c in cols})
    rows["sobject_id"] = add.sobject_id.to_numpy()
    rows["gaiadr4_source_id"] = add.gaiadr4_source_id.to_numpy()
    rows["galah_role"] = "source"
    rows["source_id"] = add.gaiadr4_source_id.to_numpy()
    rows = rows.set_index("sobject_id", drop=False)
    filled_from = {}

    def fill(df, label):
        df = df.set_index("sobject_id")
        for c in df.columns:
            if c in cols and c not in ("sobject_id", "gaiadr4_source_id", "galah_role", "source_id"):
                v = df[c].reindex(rows.index)
                take = rows[c].isna() & v.notna()
                rows.loc[take, c] = v[take]
                if take.any():
                    filled_from.setdefault(c, label)

    # preferred entry: astrometry, flags (from our extracted tables)
    ast = read_parquet_pd(T / "all_source_astrometry.parquet")
    fill(ast[ast.sobject_id.isin(add.sobject_id)].drop(columns=["gaiadr4_source_id", "galah_role", "source_id"]),
         "all_source_astrometry (preferred entry)")
    flg = read_parquet_pd(T / "all_source_flags.parquet")
    fill(flg[flg.sobject_id.isin(add.sobject_id)].drop(columns=["gaiadr4_source_id", "galah_role", "source_id"]),
         "all_source_flags (preferred entry)")
    # photometry / RV: duplicate entry from the mirror, else the preferred entry
    phot_id = add.dr4_duplicate_loser_source_id.fillna(add.gaiadr4_source_id).astype(np.int64)
    rows["photometry_source_id"] = pd.Series([int(x) for x in phot_id], index=rows.index, dtype=object)
    root = dr4_mirror.root(cfg["dr4_root"])
    regions_read = {}
    for tname, ext in [("all_source_photometry", "AllSourcePhotometry"), ("all_source_rvs", "AllSourceRvs")]:
        t, read = dr4_mirror.fetch(root, ext, phot_id.unique())
        regions_read[tname] = len(read)
        if t is None:
            continue
        d = t.to_pandas(types_mapper={pa.int64(): pd.Int64Dtype(), pa.int32(): pd.Int32Dtype(),
                                      pa.int16(): pd.Int16Dtype(), pa.int8(): pd.Int8Dtype()}.get)
        d = d.drop_duplicates("source_id").set_index("source_id")
        d = d.reindex(phot_id.to_numpy())
        d["sobject_id"] = add.sobject_id.to_numpy()
        if tname == "all_source_rvs":
            # only valid single RVs (radial_velocity_single_is_valid); invalid ones reach +-1000 km/s
            ok = d["radial_velocity_single_is_valid"].astype("boolean").fillna(False).to_numpy(bool)
            d["radial_velocity"] = d["radial_velocity_single"].where(ok)
            d["radial_velocity_error"] = d["radial_velocity_single_error"].where(ok)
            print(f"all_source_rvs: {int((~ok & d.radial_velocity_single.notna().to_numpy()).sum())} invalid "
                  "radial_velocity_single not copied to radial_velocity")
        fill(d.drop(columns=[c for c in ["solution_id", "designation"] if c in d.columns]).reset_index(drop=True),
             f"{tname} (duplicate entry, mirror)")
        print(f"{tname}: {d.index.notna().sum()} of {len(add)} duplicate/preferred entries found")
    # check: G of the filled row equals the match table's best G (duplicate entry) where there is a duplicate
    has_dup = add.dr4_duplicate_loser_source_id.notna().to_numpy()
    g = pd.to_numeric(rows["phot_g_mean_mag"], errors="coerce").to_numpy()
    # the match table's best G (g_gaia_dr4) is the duplicate entry's for these: the preferred entry has no photometry
    gd = add.g_gaia_dr4.to_numpy(float)
    assert (add.photometry_source_gaia_dr4[has_dup] == "duplicate_entry").all(), "best photometry not from the duplicate entry"
    assert np.allclose(g[has_dup], gd[has_dup], equal_nan=True, atol=1e-5), "duplicate G mismatch"
    rows["row_origin"] = ORIGIN_AS
    rows["gaiadr4_duplicate_source_id"] = pd.Series([None if x is pd.NA else int(x) for x in add.dr4_duplicate_loser_source_id],
                                                index=rows.index, dtype=object)

    blank = pd.DataFrame({c: pd.Series([None] * len(none), dtype=object) for c in cols + NEW})
    blank["sobject_id"] = none.sobject_id.to_numpy()
    blank["row_origin"] = ORIGIN_NONE
    if len(brt):
        import pyarrow.dataset as pds
        bt = pds.dataset(str(root / dr4_mirror.TABLES["BrightSourceAstrometry"] / "data"), format="parquet").to_table() \
            .to_pandas(types_mapper={pa.int64(): pd.Int64Dtype()}.get).drop_duplicates("source_id").set_index("source_id")
        bt = bt.reindex(brt.gaiadr4_source_id.astype(np.int64).to_numpy())
        assert bt.ra.notna().all(), "bright_source counterpart missing from bright_source_astrometry"
        b = pd.DataFrame({c: pd.Series([None] * len(brt), dtype=object) for c in cols + NEW})
        for c in bt.columns:
            if c in cols and c not in ("source_id", "solution_id", "designation"):
                b[c] = pd.Series(list(bt[c]), dtype=object).where(bt[c].notna().to_numpy(), None).to_numpy()
                filled_from.setdefault(c, "bright_source_astrometry (mirror)")
        b["sobject_id"] = brt.sobject_id.to_numpy()
        b["gaiadr4_source_id"] = [int(x) for x in brt.gaiadr4_source_id]
        b["source_id"] = [int(x) for x in brt.gaiadr4_source_id]
        b["galah_role"] = "source"
        b["row_origin"] = ORIGIN_BRIGHT
        blank = pd.concat([b, blank], ignore_index=True)

    # assemble: ESA rows + new rows, schema = gaia_source + NEW after galah_role
    lead = ["sobject_id", "gaiadr4_source_id", "galah_role"]
    order = lead + NEW + [c for c in cols if c not in lead]
    esa = gs.append_column("row_origin", pa.array([ORIGIN_GS] * n_esa, pa.string())) \
            .append_column("gaiadr4_duplicate_source_id", pa.nulls(n_esa, pa.int64())) \
            .append_column("photometry_source_id", pa.nulls(n_esa, pa.int64())).select(order)
    schema = pa.schema([esa.schema.field(c).remove_metadata() for c in order])
    # build each column from Python objects (no pandas concat: it would turn int64 id columns into float64
    # and round Gaia ids)
    arrays = []
    for fld in schema:
        conv = int if pa.types.is_integer(fld.type) else float if pa.types.is_floating(fld.type) else \
            bool if pa.types.is_boolean(fld.type) else (lambda x: x)
        for x in list(rows[fld.name]) + list(blank[fld.name]):
            if pa.types.is_integer(fld.type) and isinstance(x, (float, np.floating)) and not np.isnan(x):
                # int64 (ids) must never pass through float; small counts must at least be integral
                assert fld.type != pa.int64() and float(x).is_integer(), (fld.name, x)
        v = [None if (x is None or x is pd.NA or (isinstance(x, (float, np.floating)) and np.isnan(x))) else conv(x)
             for x in list(rows[fld.name]) + list(blank[fld.name])]
        arrays.append(pa.array(v, type=fld.type))
    extra_t = pa.Table.from_arrays(arrays, schema=schema)
    res = pa.concat_tables([esa.replace_schema_metadata(None).cast(schema), extra_t]).sort_by("sobject_id")
    res = fix_votable_meta(res.replace_schema_metadata(esa_md))
    assert res.num_rows == len(m) and len(set(res["sobject_id"].to_pylist())) == len(m)
    tmp = f.with_suffix(".tmp.parquet")
    pq.write_table(res, tmp, compression="zstd")
    os.replace(tmp, f)

    side_f = pathlib.Path(str(f) + ".json")
    side = json.loads(side_f.read_text())
    side["rows"] = res.num_rows
    side["esa_rows"] = n_esa
    side["filled_rows"] = {
        "what": "one row per GALAH spectrum: ESA rows plus rows for counterparts only in all_source (DR4 duplicate "
                "pairs), position-only rows for bright_source counterparts and blank rows for unmatched spectra; row_origin says which",
        "counts": {ORIGIN_GS: n_esa, ORIGIN_AS: len(add), ORIGIN_BRIGHT: len(brt), ORIGIN_NONE: len(none)},
        "columns_filled_from": filled_from, "mirror_regions_read": regions_read,
        "rule": __doc__.split("For them this script adds a row:")[1].split("Added columns")[0].strip(),
        "script": sys.argv[0], "git": git_state(), "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")}
    side_f.write_text(json.dumps(side, indent=1, default=str))
    print(f"wrote {f}: {res.num_rows:,} rows ({n_esa:,} ESA, {len(add)} all_source, {len(brt)} bright_source, {len(none)} blank); "
          f"{len(filled_from)} columns filled for the all_source rows")


if __name__ == "__main__":
    main()
