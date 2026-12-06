"""Step 4c: row-selection flags for one-to-many tables, and per-star row counts for every table.

Flags (added as a last column, the table file is rewritten; rules in config/xmatch.yaml, tables.flags):
  vari_classifier_result.is_primary
      True for the row of the configured classifier (default 'Ovr', which every star in the table has).
  nss_two_body_orbit.adopted_in_gaia_source
      True for the solution whose astrometry gaia_source adopted. Derived from the data, not from a
      documented ranking (none found in the DR4 docs): for a star whose gaia_source.astrometry_origin is
      'nss_two_body_orbit', the row whose parallax, pmra and pmdec equal gaia_source's.
      - Ties: the configured tie order (Orbital and OrbitalAlternative rows can be identical) picks one.
      - No equal row, and gaia_source parallax is null: DR4 known issue (gaia_source lacks parallax/pm for
        OrbitalPoorlyConstrained and AstroSpectroSB2 solutions,
        https://www.cosmos.esa.int/web/gaia/dr4-known-issues): the row of one of those types.
      Stars whose astrometry comes from elsewhere have no adopted row (all False).
Other one-to-many tables (nss_masses, nss_multiple_orbits, all_source_match, nss_resolved_pair,
optical_pair) get no flag: there is no single natural row. Use the counts below.

Counts: <output_dir>/galah_dr4_gaia_dr4_table_counts.parquet, one row per GALAH input star (all of
them, unmatched included), columns sobject_id and n_<table> = number of rows for that star in each
extracted table (any galah_role). in_<table> is n_<table> > 0.

Usage: python scripts/tables_flags.py
"""
import argparse, datetime, json, os, pathlib, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from galah_dr4x.common import prod, fix_votable_meta, read_gaia_source_pd, REPO, git_state, load_config, path, read_parquet_pd, write_sidecar


def rewrite_with_column(f, name, values, info):
    """Append a bool column to a table file (atomic replace) and record it in the sidecar."""
    t = pq.read_table(f)
    if name in t.column_names:
        t = t.drop([name])
    assert len(values) == t.num_rows
    t = t.append_column(name, pa.array(values, type=pa.bool_()))
    t = fix_votable_meta(t)  # header must list the new column too (TOPCAT)
    tmp = f.with_suffix(".tmp.parquet")
    pq.write_table(t, tmp, compression="zstd")
    os.replace(tmp, f)
    side_f = pathlib.Path(str(f) + ".json")
    side = json.loads(side_f.read_text())
    side.setdefault("added_columns", {})[name] = info
    side["flag_written"] = {"script": sys.argv[0], "git": git_state(), "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
                            "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")}
    side_f.write_text(json.dumps(side, indent=1, default=str))


def classifier_flag(tdir, rule):
    f = tdir / "vari_classifier_result.parquet"
    d = read_parquet_pd(f, columns=["sobject_id", "classifier_name"])
    flag = (d.classifier_name == rule["classifier_name"]).to_numpy()
    per = pd.Series(flag).groupby(d.sobject_id.to_numpy()).sum()
    assert (per == 1).all(), f"stars without exactly one {rule['classifier_name']} row: {(per != 1).sum()}"
    rewrite_with_column(f, "is_primary", flag, f"classifier_name == '{rule['classifier_name']}' (one per star)")
    return {"table": "vari_classifier_result", "column": "is_primary", "true_rows": int(flag.sum()),
            "stars": int(len(per))}


def nss_adopted_flag(tdir, rule):
    f = tdir / "nss_two_body_orbit.parquet"
    ast = ["parallax", "pmra", "pmdec"]
    n = read_parquet_pd(f, columns=["sobject_id", "solution_type"] + ast)
    n["row"] = np.arange(len(n))
    g = read_gaia_source_pd(tdir / "gaia_source.parquet", columns=["sobject_id", "astrometry_origin"] + ast)
    x = n.merge(g, on="sobject_id", how="left", suffixes=("", "_gs"), validate="many_to_one")
    assert len(x) == len(n)
    x = x[x.astrometry_origin == "nss_two_body_orbit"].copy()
    eq = np.ones(len(x), bool)
    for c in ast:  # exact equality: the adopted values are copied, not recomputed
        eq &= (x[c] == x[c + "_gs"]).fillna(False).to_numpy(bool)
    x["same_ast"] = eq
    tie_rank = {s: i for i, s in enumerate(rule["tie_order"])}
    x["rank"] = x.solution_type.map(tie_rank).fillna(len(tie_rank))
    chosen, how = [], {"equal_astrometry": 0, "equal_astrometry_tie_broken": 0, "known_issue_no_gs_parallax": 0,
                       "none": 0}
    for sid, s in x.groupby("sobject_id", sort=False):
        e = s[s.same_ast]
        if len(e) >= 1:
            if len(e) > 1:
                # ties must be the same solution published twice
                for c in ast:
                    assert e[c].nunique() == 1
                how["equal_astrometry_tie_broken"] += 1
            else:
                how["equal_astrometry"] += 1
            chosen.append(int(e.sort_values("rank").row.iloc[0]))
            continue
        k = s[s.solution_type.isin(rule["known_issue_types"])]
        if s.parallax_gs.isna().all() and len(k) == 1:
            how["known_issue_no_gs_parallax"] += 1
            chosen.append(int(k.row.iloc[0]))
        else:
            how["none"] += 1
    flag = np.zeros(len(n), bool); flag[chosen] = True
    per = pd.Series(flag).groupby(n.sobject_id.to_numpy()).sum()
    assert per.max() <= 1
    info = ("row whose parallax/pmra/pmdec equal gaia_source's, for stars with astrometry_origin "
            "'nss_two_body_orbit'; ties by tie_order; if none equal and gaia_source parallax is null (DR4 known "
            "issue), the single OrbitalPoorlyConstrained/AstroSpectroSB2 row; see scripts/tables_flags.py")
    rewrite_with_column(f, "adopted_in_gaia_source", flag, info)
    return {"table": "nss_two_body_orbit", "column": "adopted_in_gaia_source", "true_rows": int(flag.sum()),
            "stars_in_table": int(len(per)), "stars_with_origin_nss_two_body_orbit": int(x.sobject_id.nunique()),
            "by_rule": how}


def counts(cfg, tdir, out):
    m = read_parquet_pd(path(cfg["output_dir"]) / prod("match.parquet"), columns=["sobject_id"])
    res = pd.DataFrame({"sobject_id": m.sobject_id.to_numpy()})
    assert res.sobject_id.is_unique
    for f in sorted(tdir.glob("*.parquet")):
        t = f.name[:-len(".parquet")]
        s = (read_gaia_source_pd(f, columns=["sobject_id"]) if t == "gaia_source"  # ESA rows only
             else read_parquet_pd(f, columns=["sobject_id"])).sobject_id.value_counts()
        assert s.index.isin(res.sobject_id).all()
        res[f"n_{t}"] = res.sobject_id.map(s).fillna(0).astype("int16")
    res["sobject_id"] = res.sobject_id.astype("int64")
    pq.write_table(pa.Table.from_pandas(res, preserve_index=False), out, compression="zstd")
    write_sidecar(out, description="rows per GALAH star in each table file of the tables/ folder; "
                  "in_<table> = n_<table> > 0; tables with no GALAH rows have no file and no column",
                  rows=len(res), tables=[c[2:] for c in res.columns if c.startswith("n_")])
    return len(res), res.shape[1] - 1


def write_summary_section(rep, counts_file, cfg):
    """Append (or replace) the flags section of reports/tables/summary.md, which tables_assemble.py rewrites."""
    f = REPO / cfg.get("reports_dir", "reports") / "tables/summary.md"
    head = "## Row-selection flags (scripts/tables_flags.py)"
    text = f.read_text().split("\n" + head)[0].rstrip("\n")
    v, n = rep
    br = n["by_rule"]
    sec = f"""
{head}

- `vari_classifier_result.is_primary`: the `Ovr` classifier row, one per star ({v['stars']:,} stars).
- `nss_two_body_orbit.adopted_in_gaia_source`: the solution gaia_source's astrometry comes from
  ({n['true_rows']:,} stars, = all stars with astrometry_origin nss_two_body_orbit): {br['equal_astrometry']:,} by exact
  equality of parallax/pmra/pmdec, {br['known_issue_no_gs_parallax']:,} by the DR4 known issue (gaia_source has no
  parallax/pm for OrbitalPoorlyConstrained/AstroSpectroSB2: the single row of that type), {br['none']} without one.
- nss_masses, nss_multiple_orbits, all_source_match, nss_resolved_pair, optical_pair: no flag (no single natural row).
- Rows per star for every table: `{counts_file.name}` (`n_<table>`).
"""
    f.write_text(text + "\n" + sec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    a = ap.parse_args()
    cfg = load_config(a.config)
    tc = cfg["tables"]
    tdir = path(cfg["output_dir"]) / tc["output_subdir"]
    fl = tc["flags"]
    rep = [classifier_flag(tdir, fl["vari_classifier_result"]), nss_adopted_flag(tdir, fl["nss_two_body_orbit"])]
    out = path(cfg["output_dir"]) / prod("table_counts.parquet")
    nrow, ncol = counts(cfg, tdir, out)
    write_summary_section(rep, out, cfg)
    print(json.dumps(rep, indent=1))
    print(f"wrote {out}: {nrow} stars x {ncol} tables")


if __name__ == "__main__":
    main()
