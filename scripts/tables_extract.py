"""Step 4a (Slurm array task): pull rows of every Gaia DR4 table for the matched GALAH stars.

For each mirror region assigned to this task (union of all tables' region labels, sorted, task i
takes labels[i::n_tasks]) and each table in docs/mirror_inventory.json (except Dr3Neighbourhood):
read rows whose source_id is a matched DR4 id; for tables with source_id_secondary (pairs), also rows
whose secondary is one. All columns are kept as they are (list columns included).
Writes <interim_dir>/tables/<run>/<table>/part_<task>.parquet (only if rows) and one sidecar per task.
Unpartitioned tables (single files in data/, e.g. BrightSourceAstrometry) are read by task 0.

Usage: python scripts/tables_extract.py --task $SLURM_ARRAY_TASK_ID [--n-tasks N] [--max-regions K]
       [--tables a,b]
"""
import argparse, json, pathlib, time
import pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds, pyarrow.parquet as pq
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import REPO, load_config, path, write_sidecar


def tables(inventory, only=None):
    inv = json.loads((REPO / inventory).read_text())["tables"]
    out = {n: t["dir"] for n, t in inv.items() if t.get("present") and n != "dr3_neighbourhood"}
    if only:
        out = {n: d for n, d in out.items() if n in only}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--n-tasks", type=int, default=None)
    ap.add_argument("--max-regions", type=int, default=None, help="test: only the first K regions of this task")
    ap.add_argument("--regions", default=None, help="test: comma-separated region labels instead of the task slice")
    ap.add_argument("--tables", default=None, help="comma-separated subset of table names (test)")
    ap.add_argument("--run", default="full", help="output subfolder under <interim_dir>/tables/ (use 'test' for tests)")
    a = ap.parse_args()
    cfg = load_config(a.config)
    tc = cfg["tables"]
    n_tasks = a.n_tasks or tc["n_tasks"]
    root = M.root(cfg["dr4_root"])
    tabs = tables(tc["inventory"], a.tables.split(",") if a.tables else None)
    inv = json.loads((REPO / tc["inventory"]).read_text())["tables"]

    m = pq.read_table(path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_match.parquet", columns=["gaiadr4_source_id"])
    ids = pc.unique(pc.drop_null(m["gaiadr4_source_id"]))
    assert ids.type == pa.int64()
    print(f"{len(ids)} distinct matched DR4 ids, {len(tabs)} tables", flush=True)

    labels = {}
    for n, d in tabs.items():
        dd = root / d / "data"
        labels[n] = frozenset(p.name.split("=", 1)[1] for p in dd.iterdir() if p.name.startswith("region="))
    union = sorted(set().union(*labels.values()))
    mine = union[a.task::n_tasks]
    if a.regions:
        mine = a.regions.split(",")
    if a.max_regions:
        mine = mine[:a.max_regions]

    outdir = path(cfg["interim_dir"]) / "tables" / a.run
    stats = {n: {"rows": 0, "regions_read": 0, "seconds": 0.0} for n in tabs}
    t0 = time.time()
    parts = {n: [] for n in tabs}

    def read(n, target):
        cols = [c for c, _ in inv[n]["columns"]]
        f = pc.field("source_id").isin(ids)
        if "source_id_secondary" in cols:
            f = f | pc.field("source_id_secondary").isin(ids)
        t1 = time.time()
        t = ds.dataset(str(target), format="parquet").to_table(filter=f)
        stats[n]["regions_read"] += 1
        stats[n]["seconds"] += time.time() - t1
        if t.num_rows:
            parts[n].append(t)
            stats[n]["rows"] += t.num_rows

    for k, r in enumerate(mine):
        for n, d in tabs.items():
            if r in labels[n]:
                read(n, root / d / "data" / f"region={r}")
        print(f"region {k + 1}/{len(mine)} ({r}) done, {time.time() - t0:.0f} s", flush=True)
    if a.task == 0:
        for n, d in tabs.items():
            flat = sorted((root / d / "data").glob("*.parquet"))
            if flat:
                for fp in flat:
                    read(n, fp)
                print(f"unpartitioned table {n}: {len(flat)} file(s)", flush=True)

    written = {}
    for n, ps in parts.items():
        if not ps:
            continue
        od = outdir / n; od.mkdir(parents=True, exist_ok=True)
        t = pa.concat_tables(ps, promote_options="permissive")
        f = od / f"part_{a.task:03d}.parquet"
        pq.write_table(t, f)
        written[n] = t.num_rows
    outdir.mkdir(parents=True, exist_ok=True)
    # sidecar path: _task_NNN -> _task_NNN.json
    write_sidecar(outdir / f"_task_{a.task:03d}", task=a.task, n_tasks=n_tasks, n_regions=len(mine), max_regions=a.max_regions,
                  dr4_root=cfg["dr4_root"], selection="source_id (or source_id_secondary) in matched gaiadr4_source_id",
                  written=written, per_table=stats, seconds=round(time.time() - t0, 1))
    print(f"task {a.task}: {len(mine)} regions, {sum(written.values())} rows in {len(written)} tables, "
          f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
