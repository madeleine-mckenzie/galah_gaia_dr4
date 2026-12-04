"""Repair the embedded VOTable header of already-written table files (one-off; reruns of
tables_assemble.py / tables_flags.py now write a correct header themselves).

Before: the header copied from the mirror listed only the Gaia columns, but our files start with
sobject_id, gaiadr4_source_id, galah_role (plus flag columns), so TOPCAT failed with
ArrayIndexOutOfBoundsException in VOStarTable.getColumnInfo. Data are not touched: each file is
rewritten with the same columns and values and the check below proves it.

Usage: python scripts/fix_table_metadata.py <tables_dir>
"""
from __future__ import annotations
import datetime, json, os, pathlib, sys
import pyarrow.parquet as pq

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from galah_dr4x.common import fix_votable_meta, git_state, votable_header_ok  # noqa: E402


def _same_col(a, b):
    """Arrow equals() treats NaN != NaN; compare validity, list lengths and values NaN-aware instead."""
    import numpy as np
    import pyarrow as pa
    import pyarrow.compute as pc
    a, b = a.combine_chunks(), b.combine_chunks()
    if a.type != b.type:
        return False
    if a.equals(b):
        return True
    if not np.array_equal(a.is_null().to_numpy(zero_copy_only=False), b.is_null().to_numpy(zero_copy_only=False)):
        return False
    while pa.types.is_list(a.type) or pa.types.is_large_list(a.type):
        la = pc.fill_null(pc.list_value_length(a), 0).to_numpy(zero_copy_only=False)
        lb = pc.fill_null(pc.list_value_length(b), 0).to_numpy(zero_copy_only=False)
        if not np.array_equal(la, lb):
            return False
        a, b = pc.list_flatten(a), pc.list_flatten(b)
    if not pa.types.is_floating(a.type):
        return a.equals(b)
    return np.array_equal(a.to_numpy(zero_copy_only=False), b.to_numpy(zero_copy_only=False), equal_nan=True)


def assert_same_data(t, back, name):
    assert t.column_names == back.column_names and t.num_rows == back.num_rows, f"{name}: shape changed"
    for c in t.column_names:
        assert _same_col(t[c], back[c]), f"{name}: column {c} changed"


def main():
    d = pathlib.Path(sys.argv[1])
    for f in sorted(p for p in d.glob("*.parquet") if not p.name.endswith(".tmp.parquet")):
        t = pq.read_table(f)
        if votable_header_ok(t.schema) and b"parquet.avro.schema" not in (t.schema.metadata or {}):
            print(f"{f.name:40s} already fine")
            continue
        t2 = fix_votable_meta(t)
        tmp = f.with_suffix(".tmp.parquet")
        pq.write_table(t2, tmp, compression="zstd")
        back = pq.read_table(tmp)
        assert_same_data(t, back, f.name)
        assert votable_header_ok(back.schema), f"{f.name}: header still wrong"
        os.replace(tmp, f)
        side_f = pathlib.Path(str(f) + ".json")
        side = json.loads(side_f.read_text())
        side["votable_header_fixed"] = {
            "what": "embedded IVOA.VOTable-Parquet header now lists every column (added FIELDs for our columns) and is "
                    "valid XML (description text escaped); stale parquet.avro.schema removed; data unchanged (checked)",
            "script": sys.argv[0], "git": git_state(), "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")}
        side_f.write_text(json.dumps(side, indent=1, default=str))
        print(f"{f.name:40s} fixed ({t.num_rows} rows, {t.num_columns} columns)", flush=True)


if __name__ == "__main__":
    main()
