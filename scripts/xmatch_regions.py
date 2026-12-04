"""Step 3b (Slurm array task): scan Dr3Neighbourhood for GALAH DR3 ids, fetch DR4 candidate rows.

For each mirror region assigned to this task (regions sorted, task i takes regions[i::n_tasks]):
  1. read Dr3Neighbourhood rows whose dr3_source_id is one of the GALAH DR3 ids (every id, including
     the ones flagged id_bad, so the report can show what they would have matched)
  2. check every row's DR4 source_id belongs to this region (the mirror partitions by DR4 id)
  3. fetch gaia_source columns for those DR4 ids from the same region; ids not in gaia_source are
     fetched from all_source_astrometry + all_source_photometry instead
Writes <interim_dir>/regions/part_<task>.parquet (one row per neighbourhood pair + DR4 columns) and a
sidecar. Scanning the whole table (26 GB) avoids assuming which region a DR4 source falls in.

Usage: python scripts/xmatch_regions.py --task $SLURM_ARRAY_TASK_ID [--n-tasks N] [--max-regions K]
"""
import argparse, pathlib, time
import numpy as np, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds, pyarrow.parquet as pq
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import load_config, path, write_sidecar


def read_region(tdir, region, columns, ids):
    d = tdir / "data" / f"region={region}"
    if not d.is_dir():
        return None
    t = ds.dataset(str(d), format="parquet").to_table(
        columns=columns, filter=pc.field("source_id").isin(ids))
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--n-tasks", type=int, default=None)
    ap.add_argument("--max-regions", type=int, default=None, help="test: only the first K regions of this task")
    a = ap.parse_args()
    cfg = load_config(a.config)
    n_tasks = a.n_tasks or cfg["n_tasks"]
    root = M.root(cfg["dr4_root"])
    nb_dir = root / M.TABLES["Dr3Neighbourhood"]
    gs_dir = root / M.TABLES["gc_2rh"]
    asa_dir = root / M.TABLES["AllSourceAstrometry"]
    asp_dir = root / M.TABLES["AllSourcePhotometry"]

    galah = pq.read_table(path(cfg["interim_dir"]) / "galah_input.parquet", columns=["gaiadr3_source_id"])
    dr3_ids = pc.unique(pc.drop_null(galah["gaiadr3_source_id"]))

    regions = sorted(M.regions(str(nb_dir)))
    mine = regions[a.task::n_tasks]
    if a.max_regions:
        mine = mine[:a.max_regions]
    gcols = cfg["gaia_source_columns"]
    acols = cfg["all_source_astrometry_columns"]
    pcols = cfg["all_source_photometry_columns"]

    parts, stats, t0 = [], [], time.time()
    for r in mine:
        t1 = time.time()
        nb = ds.dataset(str(nb_dir / "data" / f"region={r}"), format="parquet").to_table(
            filter=pc.field("dr3_source_id").isin(dr3_ids))
        st = {"region": r, "nb_rows": nb.num_rows}
        if nb.num_rows:
            ids4 = pc.unique(nb["source_id"])
            wrong = [i for i in ids4.to_pylist() if M.region_of(i, {r}) != r]
            assert not wrong, f"region {r}: {len(wrong)} DR4 ids not in this region, e.g. {wrong[:3]}"
            gs = read_region(gs_dir, r, gcols, ids4)
            gs = gs.append_column("in_gaia_source", pa.array(np.ones(gs.num_rows, bool)))
            missing = pc.filter(ids4, pc.invert(pc.is_in(ids4, gs["source_id"])))
            st.update(dr4_ids=len(ids4), in_gaia_source=gs.num_rows, not_in_gaia_source=len(missing))
            extra = None
            if len(missing):
                asa = read_region(asa_dir, r, acols, missing)
                asp = read_region(asp_dir, r, pcols, missing)
                extra = asa.join(asp, "source_id", join_type="left outer") if asa is not None else None
                st["found_in_all_source"] = 0 if extra is None else extra.num_rows
            nbp = nb.rename_columns(["dr4_source_id" if c == "source_id" else c for c in nb.column_names])
            cand = gs.rename_columns(["dr4_source_id" if c == "source_id" else f"dr4_{c}" for c in gs.column_names])
            if extra is not None and extra.num_rows:
                ex = extra.rename_columns(["dr4_source_id" if c == "source_id" else f"dr4_{c}" for c in extra.column_names])
                cand = pa.concat_tables([cand, ex], promote_options="permissive")
            j = nbp.join(cand, "dr4_source_id", join_type="left outer")
            assert j.num_rows == nb.num_rows, (r, j.num_rows, nb.num_rows)
            j = j.append_column("region", pa.array([r] * j.num_rows))
            parts.append(j)
        st["seconds"] = round(time.time() - t1, 1)
        stats.append(st)
        print(st, flush=True)

    od = path(cfg["interim_dir"]) / "regions"; od.mkdir(parents=True, exist_ok=True)
    f = od / f"part_{a.task:03d}.parquet"
    out = pa.concat_tables(parts, promote_options="permissive") if parts else pa.table({})
    pq.write_table(out, f)
    write_sidecar(f, task=a.task, n_tasks=n_tasks, n_regions=len(mine), max_regions=a.max_regions,
                  tables=[M.TABLES[k] for k in ("Dr3Neighbourhood", "gc_2rh", "AllSourceAstrometry", "AllSourcePhotometry")],
                  selection="Dr3Neighbourhood.dr3_source_id in GALAH gaiadr3_source_id; DR4 rows by source_id",
                  rows=out.num_rows, seconds=round(time.time() - t0, 1), per_region=stats)
    print(f"wrote {f}: {out.num_rows} rows from {len(mine)} regions in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
