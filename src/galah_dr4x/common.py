"""Shared helpers: config loading, paths, JSON sidecars."""
from __future__ import annotations
import datetime, json, os, pathlib, platform, subprocess, sys
import yaml

REPO = pathlib.Path(__file__).resolve().parents[2]


def load_config(path="config/xmatch.yaml"):
    p = pathlib.Path(path)
    if not p.is_absolute():
        p = REPO / p
    cfg = yaml.safe_load(p.read_text())
    cfg["_config_path"] = str(p)
    return cfg


def path(cfg_value):
    """Expand env vars; relative paths are relative to the repo root."""
    p = pathlib.Path(os.path.expandvars(str(cfg_value)))
    return p if p.is_absolute() else REPO / p


def git_state():
    def run(*a):
        # Sherlock's git is 1.8.3: no "git -C", so pass --git-dir/--work-tree
        return subprocess.run(["git", f"--git-dir={REPO / '.git'}", f"--work-tree={REPO}", *a],
                              capture_output=True, text=True).stdout.strip()
    return {"commit": run("rev-parse", "HEAD"), "dirty": bool(run("status", "--porcelain", "--untracked-files=no"))}


def write_sidecar(data_file, **info):
    """Write <data_file>.json with provenance (call after the data file is written)."""
    data_file = pathlib.Path(data_file)
    meta = {
        "file": data_file.name,
        "written_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "git": git_state(),
        "script": sys.argv[0], "argv": sys.argv[1:],
        "host": platform.node(), "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "slurm_array_task_id": os.environ.get("SLURM_ARRAY_TASK_ID"),
        "python": sys.version.split()[0],
        **info,
    }
    pathlib.Path(str(data_file) + ".json").write_text(json.dumps(meta, indent=1, default=str))
    return meta


def read_parquet_pd(path_, columns=None):
    """Parquet -> pandas keeping int64 columns as exact (nullable) Int64.

    Plain .to_pandas() turns an int64 column containing nulls into float64, which silently rounds
    Gaia source_ids (~6e18 > 2**53). Always read tables with id columns through this.
    """
    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq
    t = pq.read_table(path_, columns=columns)
    return t.to_pandas(types_mapper={pa.int64(): pd.Int64Dtype()}.get)
