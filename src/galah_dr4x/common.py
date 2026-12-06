"""Shared helpers: config loading, paths, JSON sidecars."""
from __future__ import annotations
import datetime, json, os, pathlib, platform, subprocess, sys
import yaml

REPO = pathlib.Path(__file__).resolve().parents[2]


DEFAULT_CONFIG = "config/xmatch.yaml"


def load_config(path=DEFAULT_CONFIG):
    # XMATCH_CONFIG selects the crossmatch config (e.g. config/xmatch_dr3.yaml for GALAH DR3); other configs
    # (galah_validation.yaml, ...) are loaded by explicit path and are unaffected
    if str(path) == DEFAULT_CONFIG and os.environ.get("XMATCH_CONFIG"):
        path = os.environ["XMATCH_CONFIG"]
    p = pathlib.Path(path)
    if not p.is_absolute():
        p = REPO / p
    cfg = yaml.safe_load(p.read_text())
    cfg["_config_path"] = str(p)
    # test runs: write products elsewhere without touching data/output (inputs are still read from interim_dir)
    if os.environ.get("XMATCH_OUTPUT_DIR"):
        cfg["output_dir"] = os.environ["XMATCH_OUTPUT_DIR"]
    cfg.setdefault("product_prefix", "galah_dr4_gaia_dr4")
    cfg.setdefault("galah_release", "GALAH DR4")
    return cfg


def prod(name, cfg=None):
    """File name of a product: '<product_prefix>_<name>' (e.g. prod('match.parquet') -> galah_dr4_gaia_dr4_match.parquet)."""
    return f"{(cfg or load_config())['product_prefix']}_{name}"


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


# Descriptions for the columns this project adds to the Gaia tables (used in the VOTable header).
ADDED_COLUMNS = {
    "sobject_id": ("long", "meta.id", "GALAH DR4 spectrum identifier (join key to the GALAH catalogue)"),
    "gaiadr4_source_id": ("long", "meta.id.cross",
                          "Gaia DR4 source_id matched to this GALAH spectrum (galah_dr4_gaia_dr4_match)"),
    "galah_role": ("unicodeChar", "meta.code",
                   "Which id of this row is the GALAH counterpart: source (source_id) or secondary (source_id_secondary)"),
    "adopted_in_gaia_source": ("boolean", "meta.code",
                               "This solution's parallax/pmra/pmdec are the ones in gaia_source (galah_gaia_dr4 tables_flags.py)"),
    "row_origin": ("unicodeChar", "meta.code",
                   "Where this row comes from: gaia_source (ESA's row); all_source: DR4 duplicate pair (counterpart not "
                   "in gaia_source; values from all_source_* tables, see photometry_source_id); no DR4 counterpart (blank)"),
    "gaiadr4_duplicate_source_id": ("long", "meta.id.cross",
                                "Other entry of the DR4 duplicate pair (quality_flag bit 3 'loser'), for row_origin all_source"),
    "photometry_source_id": ("long", "meta.id.cross",
                             "source_id whose all_source_photometry / all_source_rvs values fill this row (the duplicate "
                             "entry carries them), for row_origin all_source"),
    "is_primary": ("boolean", "meta.code",
                   "Row from the Ovr (overall) classifier, one per source (galah_gaia_dr4 tables_flags.py)"),
}
VOT_KEY = b"IVOA.VOTable-Parquet.content"


def fix_votable_meta(table):
    """Make the embedded VOTable-Parquet header of a Gaia table match its columns.

    The mirror's Parquet files carry a VOTable header (units, UCDs, descriptions) that TOPCAT/STILTS use
    and index by column position; columns we add must get a FIELD there too, or TOPCAT fails with
    ArrayIndexOutOfBoundsException. The Avro schema copied from the mirror is dropped (it is stale).
    Tables without a VOTable header are returned unchanged.
    """
    import re
    from xml.sax.saxutils import escape
    md = dict(table.schema.metadata or {})
    if VOT_KEY not in md:
        return table
    vot = md[VOT_KEY].decode()
    blocks = list(re.finditer(r"[ \t]*<FIELD\b.*?</FIELD>\s*\n|[ \t]*<FIELD\b[^>]*/>\s*\n", vot, re.S))
    names = [re.search(r'\bname="([^"]+)"', b.group(0)).group(1) for b in blocks]
    by_name = {n: b.group(0) for n, b in zip(names, blocks)}
    assert len(by_name) == len(names), "duplicate FIELD names in header"
    extra = [c for c in table.column_names if c not in by_name]
    gone = [n for n in names if n not in table.column_names]
    assert not gone, f"header FIELDs without a column: {gone}"
    new = []
    for c in table.column_names:
        if c in by_name:
            new.append(by_name[c])
            continue
        assert c in ADDED_COLUMNS, f"no description for added column {c}"
        dt, ucd, desc = ADDED_COLUMNS[c]
        size = ' arraysize="*"' if dt == "unicodeChar" else ""
        new.append(f'      <FIELD name="{c}" datatype="{dt}"{size} ucd="{ucd}">\n'
                   f'        <DESCRIPTION>\n          {escape(desc)}\n        </DESCRIPTION>\n      </FIELD>\n')
    start, end = (blocks[0].start(), blocks[-1].end()) if blocks else (vot.index("</TABLE>"),) * 2
    vot = vot[:start] + "".join(new) + vot[end:]
    # some mirror headers have unescaped markup in descriptions (nss_acceleration_astro: "Fcms / <Fg>"),
    # which makes the whole header invalid XML; escape description text (idempotent)
    from xml.sax.saxutils import unescape
    vot = re.sub(r"(<DESCRIPTION>)(.*?)(</DESCRIPTION>)",
                 lambda mm: mm.group(1) + escape(unescape(mm.group(2))) + mm.group(3), vot, flags=re.S)
    import xml.etree.ElementTree as ET
    ET.fromstring(vot.encode())  # must be well-formed XML
    md[VOT_KEY] = vot.encode()
    for k in (b"parquet.avro.schema", b"writer.model.name"):
        md.pop(k, None)
    out = table.replace_schema_metadata(md)
    assert votable_field_names(out) == out.column_names
    return out


def votable_field_names(table_or_schema):
    import re
    schema = getattr(table_or_schema, "schema", table_or_schema)
    vot = (schema.metadata or {}).get(VOT_KEY)
    if vot is None:
        return None
    return re.findall(r'<FIELD\b[^>]*?\bname="([^"]+)"', vot.decode(), re.S)


def votable_header_ok(schema):
    """True if the embedded VOTable header (if any) is well-formed XML and lists exactly the columns."""
    import xml.etree.ElementTree as ET
    vot = (schema.metadata or {}).get(VOT_KEY)
    if vot is None:
        return True
    try:
        ET.fromstring(vot)
    except ET.ParseError:
        return False
    return votable_field_names(schema) == schema.names


def read_gaia_source_pd(path_, columns=None, esa_only=True):
    """tables/gaia_source as pandas. The file also holds filled rows for GALAH stars whose counterpart is not in
    ESA's gaia_source (column row_origin, scripts/gaia_source_fill.py); esa_only keeps ESA's rows only."""
    import pyarrow.parquet as pq
    has = "row_origin" in pq.read_schema(path_).names
    cols = None if columns is None else list(dict.fromkeys(list(columns) + (["row_origin"] if has else [])))
    d = read_parquet_pd(path_, columns=cols)
    if has and esa_only:
        d = d[d.row_origin == "gaia_source"]
        if columns is not None and "row_origin" not in columns:
            d = d.drop(columns="row_origin")
    return d


def write_match_table(out, parquet_file, **meta):
    """Write the per-star match table as Parquet and a FITS copy, each with a sidecar.

    FITS: nullable ints -> int64 with -1 for null (masked for *source_id columns), null booleans -> False,
    object columns -> str (empty for null).
    """
    import numpy as np
    from astropy.table import Table
    parquet_file = pathlib.Path(parquet_file)
    out.to_parquet(parquet_file, index=False)
    write_sidecar(parquet_file, **meta)
    ft = out.copy()
    for col in ft.columns:
        if str(ft[col].dtype) == "Int64":
            ft[col] = ft[col].fillna(-1).astype(np.int64)
        elif str(ft[col].dtype) == "boolean":
            ft[col] = ft[col].fillna(False).astype(bool)
        elif ft[col].dtype == object or str(ft[col].dtype) == "string":
            ft[col] = ft[col].fillna("").astype(str)
    tab = Table.from_pandas(ft)
    for col in [c for c in tab.colnames if c.endswith("source_id")]:
        if tab[col].dtype.kind == "i":
            tab[col] = np.ma.masked_equal(tab[col], -1)
    ff = parquet_file.with_suffix(".fits")
    tab.write(ff, overwrite=True)
    write_sidecar(ff, **meta, note="FITS copy of the .parquet; masked/-1 for null ids; null booleans -> False")


_TMASS_NAME = None


def tmass_name_pos(names):
    """(ra, dec) in degrees encoded in 2MASS designations hhmmssss+ddmmsss (J2000, truncated to 0.01 s / 0.1";
    the data show it: the name positions agree with the GALAH ra/dec to median 0.13", see
    scripts/check_tmass_positions.py). NaN for anything that is not a designation (e.g. 'Checked_No_2MASS')."""
    import re
    import numpy as np
    global _TMASS_NAME
    if _TMASS_NAME is None:
        _TMASS_NAME = re.compile(r"^(\d\d)(\d\d)(\d\d)(\d\d)([+-])(\d\d)(\d\d)(\d\d)(\d)$")
    out = np.full((len(names), 2), np.nan)
    for i, t in enumerate(names):
        m = _TMASS_NAME.match(str(t).strip())
        if m:
            h, mi, s, cs, sg, d, dm, ds, dds = m.groups()
            dec = int(d) + int(dm) / 60 + (int(ds) + int(dds) / 10) / 3600
            out[i] = 15 * (int(h) + int(mi) / 60 + (int(s) + int(cs) / 100) / 3600), (-dec if sg == "-" else dec)
    return out[:, 0], out[:, 1]


# 2026-12-05 renames (best-value columns). Products written before then use the old names; scripts that read both
# (before/after comparisons) call upgrade_columns on what they read.
OLD_TO_NEW = {"radial_velocity": "radial_velocity_gaia_dr4", "radial_velocity_error": "radial_velocity_error_gaia_dr4",
              "rv_source": "rv_source_gaia_dr4", "dr4_g_any": "g_gaia_dr4"}
OLD_RV_SOURCE = {"all_source_rvs.radial_velocity_single": "all_source_rvs", "all_source_rvs (duplicate entry)": "duplicate_entry"}


def upgrade_columns(df):
    """Rename pre-2026-12-05 dynamics/validation column names and rv_source values to the current ones (in place)."""
    ren = {o: n for o, n in OLD_TO_NEW.items() if o in df.columns and n not in df.columns}
    df.rename(columns=ren, inplace=True)
    if "rv_source_gaia_dr4" in df.columns and ren.get("rv_source"):
        df["rv_source_gaia_dr4"] = df["rv_source_gaia_dr4"].astype(object).replace(OLD_RV_SOURCE)
    return df


# ---- published match table (2026-12-05 column clean-up, user decision) --------------------------------------------
# Naming: ids and flags about the Gaia DR4 source take a gaiadr4_ prefix (like gaiadr4_source_id); measured Gaia
# quantities a _gaia_dr4 / _gaia_dr3 suffix (like GALAH's rv_gaia_dr3). xmatch_corrections.py works with the internal
# names, writes every column to <interim_dir>/match_full.parquet (diagnostic scripts read that) and publishes the
# renamed table without MATCH_DROP.
MATCH_RENAME = {"phot_g_mean_mag": "phot_g_mean_mag_gaia_dr3", "bp_rp": "bp_rp_gaia_dr3",
                "dr4_ra": "ra_gaia_dr4", "dr4_dec": "dec_gaia_dr4", "dr4_in_gaia_source": "gaiadr4_in_gaia_source",
                "dr4_duplicate_loser_source_id": "gaiadr4_duplicate_source_id",
                "dr4_close_companion_source_id": "gaiadr4_close_companion_source_id", "dr4_n_galah": "gaiadr4_n_galah"}
MATCH_DROP = ["pos_epoch",   # derivable or constant (checked on all 917,588 rows, 2026-12-05) ...
              "has_dr3_id", "id_far", "use_id", "use_position", "dr4_shared", "pos_chosen_is_duplicate_loser",
              "pos_duplicate_loser_source_id", "pos_regions_read", "name_ra", "name_dec", "g_diff_galah_minus_dr4",
              "g_diff_galah_minus_dr4_any", "dr4_duplicate_loser_phot_g_mean_mag",
              # ... merged into star_note ...
              "manual_reason", "bright_source_reason", "unmatched_reason",
              # ... or in the dynamics table (astrometry; ESA's raw photometry as raw_phot_g_mean_mag / raw_bp_rp)
              "dr4_pmra", "dr4_pmdec", "dr4_parallax", "dr4_ruwe", "dr4_astrometry_origin", "dr4_phot_g_mean_mag", "dr4_bp_rp"]
# match_flags: bit -> match_note code. Fixed: never renumber, only add.
MATCH_FLAG_BITS = {0: "low_confidence", 1: "gaiadr4_shared", 2: "close_pair_brighter", 3: "close_pair_equal",
                   4: "fainter_no_alternative", 5: "bright_source_position_only", 6: "manual", 7: "per_star_note",
                   8: "gaiadr4_duplicate_pair", 9: "photometry_on_duplicate_entry", 10: "not_in_gaia_source",
                   11: "position_match", 12: "galah_position_wrong", 13: "galah_dr3_id_wrong", 15: "unmatched"}


def match_full_path(cfg):
    """Every column of the match table under its internal name (interim; for diagnostics, not shipped)."""
    return path(cfg["interim_dir"]) / "match_full.parquet"
