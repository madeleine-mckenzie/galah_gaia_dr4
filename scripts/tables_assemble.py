"""Step 4b: assemble one Parquet file per Gaia DR4 table from the extraction parts, and summarise.

For each table: concatenate <interim_dir>/tables/<table>/part_*.parquet, attach the GALAH star(s) through
the match table, and write <output_dir>/tables/<table>.parquet (+ sidecar). Added leading columns:
  sobject_id         GALAH star
  gaiadr4_source_id  that star's DR4 counterpart (from the match table)
  galah_role         'source' if the star is the row's source_id, 'secondary' if it is the row's
                     source_id_secondary (pair tables only); a row matching both appears twice
All original columns follow unchanged (list columns kept). A DR4 source matched to two GALAH stars
gives one row per star. Nothing is filtered or chosen: one-to-many tables keep every row.
Then writes reports/tables/summary.md and summary.json: rows, GALAH stars covered, one-to-one or
one-to-many (max rows per star), file size, column count, list columns.

Usage: python scripts/tables_assemble.py [--tables a,b]
"""
import argparse, json, os, pathlib
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq
from galah_dr4x.common import prod, fix_votable_meta, REPO, load_config, path, write_sidecar


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    ap.add_argument("--tables", default=None)
    ap.add_argument("--run", default="full", help="extraction subfolder under <interim_dir>/tables/")
    a = ap.parse_args()
    cfg = load_config(a.config)
    tc = cfg["tables"]
    inv = json.loads((REPO / tc["inventory"]).read_text())["tables"]
    names = [n for n, t in inv.items() if t.get("present") and n != "dr3_neighbourhood"]
    if a.tables:
        names = [n for n in names if n in a.tables.split(",")]
    idir = path(cfg["interim_dir"]) / "tables" / a.run
    odir = path(cfg["output_dir"]) / tc["output_subdir"]; odir.mkdir(parents=True, exist_ok=True)

    # extraction completeness: every task must have written its sidecar
    tasks = sorted(idir.glob("_task_*.json"))
    task_meta = [json.loads(p.read_text()) for p in tasks]
    n_expected = {m["n_tasks"] for m in task_meta}
    assert len(n_expected) == 1, f"mixed extraction runs: n_tasks {n_expected}"
    n_tasks = n_expected.pop()
    got = {m["task"] for m in task_meta if not m.get("max_regions")}
    missing = sorted(set(range(n_tasks)) - got)
    assert not missing, f"extraction tasks without a sidecar: {missing}"

    mt = pq.read_table(path(cfg["output_dir"]) / prod("match.parquet"),
                       columns=["sobject_id", "gaiadr4_source_id"])
    mt = mt.filter(pc.is_valid(mt["gaiadr4_source_id"]))
    assert mt["gaiadr4_source_id"].type == pa.int64()
    n_galah_matched = mt.num_rows

    summary = []
    for n in names:
        # only the parts this run's tasks wrote (task sidecar "written"): a table that has no rows in a task this time
        # keeps an older part_<task> from an earlier run on disk, which must not be read (2026-12-05: 49 stale
        # gaia_source_environment parts after the match corrections)
        parts = [idir / n / f"part_{m['task']:03d}.parquet" for m in task_meta if not m.get("max_regions") and n in m.get("written", {})]
        assert all(p.exists() for p in parts), f"{n}: a part listed in a task sidecar is missing"
        on_disk = set((idir / n).glob("part_*.parquet")) if (idir / n).is_dir() else set()
        if on_disk - set(parts):
            print(f"{n}: ignoring {len(on_disk - set(parts))} part file(s) not written by this run", flush=True)
        cols = [c for c, _ in inv[n]["columns"]]
        listcols = [c for c, ty in inv[n]["columns"] if ty.startswith(("list", "large_list", "struct"))]
        if not parts:
            summary.append(dict(table=n, rows=0, galah_stars=0, max_rows_per_star=0, stars_multi=0, size_mb=0.0,
                                n_columns=len(cols), list_columns=len(listcols)))
            print(f"{n:28s} no rows", flush=True)
            continue
        t = pa.concat_tables([pq.read_table(p) for p in parts], promote_options="permissive")
        n_raw = t.num_rows
        # attach GALAH stars by row index (pyarrow joins cannot carry list columns)
        m_df = mt.to_pandas()  # both int64, no nulls
        out = []
        for role, key in [("source", "source_id"), ("secondary", "source_id_secondary")]:
            if key not in t.column_names:
                continue
            k = pc.fill_null(t[key], -1).to_numpy()
            hit = pd.DataFrame({"_k": k, "_row": np.arange(len(k))}).merge(
                m_df, left_on="_k", right_on="gaiadr4_source_id", how="inner")
            if len(hit):
                sub = t.take(pa.array(hit["_row"].to_numpy()))
                sub = sub.add_column(0, "galah_role", pa.array([role] * len(hit)))
                sub = sub.add_column(0, "gaiadr4_source_id", pa.array(hit["gaiadr4_source_id"].to_numpy(), pa.int64()))
                sub = sub.add_column(0, "sobject_id", pa.array(hit["sobject_id"].to_numpy(), pa.int64()))
                out.append(sub)
        res = pa.concat_tables(out, promote_options="permissive")
        # every extracted row must belong to at least one GALAH star
        used = set(pc.unique(res["gaiadr4_source_id"]).to_pylist())
        src_ok = pc.is_in(t["source_id"], value_set=pa.array(sorted(used), pa.int64()))
        if "source_id_secondary" in t.column_names:
            src_ok = pc.or_kleene(src_ok, pc.fill_null(pc.is_in(t["source_id_secondary"], value_set=pa.array(sorted(used), pa.int64())), False))
        assert pc.all(src_ok).as_py(), f"{n}: extracted rows not linked to any GALAH star"
        lead = ["sobject_id", "gaiadr4_source_id", "galah_role"]
        res = res.select(lead + [c for c in t.column_names])
        assert res["sobject_id"].type == pa.int64() and res["gaiadr4_source_id"].type == pa.int64()
        # sort for readability (by star, then the table's own solution order)
        res = res.sort_by([("sobject_id", "ascending")])
        f = odir / f"{n}.parquet"
        res = fix_votable_meta(res)  # header must list our added columns too (TOPCAT)
        pq.write_table(res, f, compression="zstd")
        per_star = pc.value_counts(res["sobject_id"]).field("counts").to_numpy()
        row = dict(table=n, rows=res.num_rows, extracted_rows=n_raw, galah_stars=int(len(per_star)),
                   max_rows_per_star=int(per_star.max()), stars_multi=int((per_star > 1).sum()),
                   secondary_rows=int(pc.sum(pc.equal(res["galah_role"], "secondary")).as_py() or 0),
                   size_mb=round(f.stat().st_size / 1e6, 2), n_columns=len(cols), list_columns=len(listcols))
        summary.append(row)
        write_sidecar(f, table=n, mirror_dir=inv[n]["dir"], dr4_root=cfg["dr4_root"],
                      selection="rows whose source_id (or source_id_secondary) is a GALAH star's gaiadr4_source_id",
                      added_columns={"sobject_id": "GALAH star", "gaiadr4_source_id": "its DR4 counterpart",
                                     "galah_role": "source / secondary (pair tables)"},
                      extraction_tasks=n_tasks, **{k: v for k, v in row.items() if k != "table"})
        print(f"{n:28s} rows={res.num_rows:8d} stars={len(per_star):7d} max/star={per_star.max():3d} "
              f"{f.stat().st_size / 1e6:8.1f} MB", flush=True)
        if n in tc.get("dropped", {}):  # built and recorded, but not shipped (config tables.dropped)
            ddir = path(cfg["interim_dir"]) / "dropped_tables"; ddir.mkdir(parents=True, exist_ok=True)
            for g in (f, pathlib.Path(str(f) + ".json")):
                os.replace(g, ddir / g.name)
            row["dropped"] = True
            print(f"{'':28s} dropped: {tc['dropped'][n]} -> {ddir}", flush=True)

    s = pd.DataFrame(summary).sort_values("size_mb", ascending=False)
    s["kind"] = np.where(s.rows == 0, "no GALAH rows", np.where(s.max_rows_per_star > 1, "one-to-many", "one-to-one"))
    if "dropped" in s:
        s.loc[s.dropped.fillna(False).astype(bool), "kind"] = "dropped"
    s["frac_galah"] = (s.galah_stars / n_galah_matched).round(4)
    rd = REPO / cfg.get("reports_dir", "reports") / "tables"; rd.mkdir(parents=True, exist_ok=True)
    (rd / "summary.json").write_text(s.to_json(orient="records", indent=1))
    md = f"""# Gaia DR4 tables for {cfg['galah_release']}: extraction summary

Generated by `scripts/tables_assemble.py`. {len(s)} tables, {n_galah_matched:,} matched GALAH stars,
total size {s.size_mb.sum() / 1000:.2f} GB (Parquet, zstd). Files: `{cfg['output_dir']}/{tc['output_subdir']}/<table>.parquet`.
Each file: `sobject_id`, `gaiadr4_source_id`, `galah_role`, then the table's own columns, unchanged.

- one-to-one: {(s.kind == 'one-to-one').sum()} tables; one-to-many: {(s.kind == 'one-to-many').sum()}; no GALAH rows: {(s.kind == 'no GALAH rows').sum()}; dropped (built, not shipped; docs/dropped_tables.md): {(s.kind == 'dropped').sum()}
- one-to-many tables keep **all** rows; row-selection flags: see the section written by `scripts/tables_flags.py` below.

{s[['table', 'kind', 'rows', 'galah_stars', 'frac_galah', 'stars_multi', 'max_rows_per_star', 'secondary_rows', 'n_columns', 'list_columns', 'size_mb']].to_markdown(index=False)}
"""
    (rd / "summary.md").write_text(md)
    print(f"total {s.size_mb.sum():.0f} MB in {len(s)} tables; summary in reports/tables/summary.md")


if __name__ == "__main__":
    main()
