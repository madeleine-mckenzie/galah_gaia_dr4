"""Document the tables we extract but do not ship (config tables.dropped), check nothing is lost, and remove
them from the delivered copies.

Run after tables_assemble.py (which moves dropped tables to <interim_dir>/dropped_tables/):
  1. checks: gaia_source_with_rv equals the gaia_source rows with a radial velocity (every column, NaN-aware);
     the crowded_field_source star has the same astrometry and G in gaia_source;
  2. writes docs/dropped_tables.md (what each table is, why dropped, what to use instead, every row of the
     small tables);
  3. moves their FITS copies (data/output_fits/tables) next to the dropped Parquet files and deletes them from
     $HOME/galah_gaia_dr4_output/tables (deliver.sbatch copies but never deletes).

Usage: python scripts/drop_tables.py
"""
from __future__ import annotations
import os, pathlib, sys
import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from galah_dr4x.common import REPO, git_state, load_config, path, read_gaia_source_pd, read_parquet_pd  # noqa: E402
from fix_table_metadata import _same_col  # noqa: E402  (same folder)

SHOW = {  # columns listed in the doc for the small tables (besides sobject_id, source_id)
    "crowded_field_source": ["region_name", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec",
                             "phot_g_mean_mag"],
    "vari_pms_oscillator": ["num_frequencies", "pms_frequencies_g", "sn_freq_g", "membership_pms_osc"],
    "vari_compact_companion": ["period", "model_mean_g", "mod_min_mass_ratio", "mod_min_mass_ratio_three_sigma"],
    "vari_planetary_transit": ["transit_period", "transit_depth", "transit_duration", "transit_reference_time",
                               "num_in_transit"],
}
WHAT = {
    "gaia_source_with_rv": "Distributed with the mirror: the `gaia_source` rows that have a radial velocity, "
                           "with the same columns.",
    "crowded_field_source": "Sources from the crowded-field pipeline (dense regions such as globular clusters), "
                            "a separate source list from `all_source`.",
    "vari_pms_oscillator": "Pre-main-sequence oscillators: frequencies, amplitudes and phases in G.",
    "vari_compact_companion": "Candidates for a compact companion (white dwarf, neutron star or black hole) "
                              "from ellipsoidal variability; `mod_min_mass_ratio` is the minimum mass ratio.",
    "vari_planetary_transit": "Planetary-transit candidates: period, depth, duration and reference time.",
}
INSTEAD = {
    "gaia_source_with_rv": "`gaia_source` (filter on `radial_velocity` not null).",
    "crowded_field_source": "`gaia_source`: the star is there with `astrometry_origin` = crowded field and the same "
                            "position, parallax, proper motion and G (checked).",
}


def fmt(v):
    if v is None:
        return ""
    if isinstance(v, (list, np.ndarray)):
        return "[" + ", ".join(fmt(x) for x in v) + "]"
    if isinstance(v, (float, np.floating)):
        return "" if np.isnan(v) else f"{float(v):.6g}"
    return str(v)


def table_description(f):
    import re
    vot = (pq.read_schema(f).metadata or {}).get(b"IVOA.VOTable-Parquet.content", b"").decode()
    m = re.search(r"<TABLE[^>]*>\s*<DESCRIPTION>(.*?)</DESCRIPTION>", vot, re.S)
    return " ".join(m.group(1).split()) if m else ""


def main():
    cfg = load_config()
    dropped = cfg["tables"]["dropped"]
    ddir = path(cfg["interim_dir"]) / "dropped_tables"
    out = path(cfg["output_dir"]) / cfg["tables"]["output_subdir"]
    match = read_parquet_pd(path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_match.parquet",
                            columns=["sobject_id", "tmass_id", "phot_g_mean_mag"]).set_index("sobject_id")

    # 1. checks
    if "gaia_source_with_rv" in dropped:
        w = pq.read_table(ddir / "gaia_source_with_rv.parquet").sort_by("sobject_id")
        g = pq.read_table(out / "gaia_source.parquet")
        if "row_origin" in g.column_names:  # ESA rows only (gaia_source_fill.py adds others)
            g = g.filter(pc.equal(g["row_origin"], "gaia_source"))
            g = g.drop([c for c in ["row_origin", "dr4_duplicate_source_id", "gaiadr4_duplicate_source_id",
                                    "photometry_source_id"] if c in g.column_names])
        g = g.filter(pc.is_valid(g["radial_velocity"])).sort_by("sobject_id")
        assert w.column_names == g.column_names and w.num_rows == g.num_rows, "gaia_source_with_rv: shape differs"
        bad = [c for c in w.column_names if not _same_col(w[c], g[c])]
        assert not bad, f"gaia_source_with_rv differs from gaia_source in {bad}"
        print(f"gaia_source_with_rv: {w.num_rows:,} rows identical to gaia_source rows with radial_velocity")
    if "crowded_field_source" in dropped:
        c = read_parquet_pd(ddir / "crowded_field_source.parquet")
        g = read_gaia_source_pd(out / "gaia_source.parquet",
                            columns=["sobject_id", "source_id", "ra", "dec", "parallax", "pmra", "pmdec",
                                     "phot_g_mean_mag", "astrometry_origin"]).set_index("sobject_id")
        for _, r in c.iterrows():
            gr = g.loc[r.sobject_id]
            assert gr.source_id == r.source_id
            for k in ["ra", "dec", "parallax", "pmra", "pmdec", "phot_g_mean_mag"]:
                assert np.isclose(gr[k], r[k], rtol=0, atol=1e-6 * max(1, abs(r[k]))), (k, gr[k], r[k])
            print(f"crowded_field_source: star {r.sobject_id} identical in gaia_source "
                  f"(astrometry_origin {gr.astrometry_origin})")
    assert set(cfg["tables"]["dropped_only_in_cf_or_sea"]) <= set(
        read_parquet_pd(ddir / "crowded_field_source.parquet", columns=["sobject_id"]).sobject_id)

    # 2. doc
    lines = ["# Dropped tables", "",
             "These Gaia DR4 tables were extracted for the GALAH stars but are **not shipped** in `data/output/tables/`:",
             "they are redundant or hold only a handful of GALAH stars. Every row of the small ones is listed below, so",
             "nothing is lost. The list and the reasons are in `config/xmatch.yaml` (`tables.dropped`);",
             "`scripts/tables_assemble.py` still builds them and moves them to `data/interim/xmatch/dropped_tables/` on",
             "$SCRATCH (purged after 90 days). To ship one again, remove it from `tables.dropped` and rerun",
             "`tables_assemble.py` and `tables_flags.py`. Written by `scripts/drop_tables.py`.",
             "", "| table | GALAH rows | why dropped | use instead |", "|---|---:|---|---|"]
    info = {}
    for t, why in dropped.items():
        f = ddir / f"{t}.parquet"
        info[t] = pq.read_metadata(f).num_rows
        lines.append(f"| `{t}` | {info[t]:,} | {why} | {INSTEAD.get(t, 'the rows below')} |")
    for t in dropped:
        f = ddir / f"{t}.parquet"
        lines += ["", f"## `{t}`", "", WHAT.get(t, ""), ""]
        desc = table_description(f)
        if desc:
            lines += [f"ESA description: {desc}", ""]
        if t not in SHOW:
            lines.append(f"{info[t]:,} rows; not listed (see 'use instead').")
            continue
        d = read_parquet_pd(f, columns=["sobject_id", "source_id"] + SHOW[t]).sort_values("sobject_id")
        cols = ["sobject_id", "2MASS", "GALAH G", "source_id"] + SHOW[t]
        lines += ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
        for _, r in d.iterrows():
            mr = match.loc[r.sobject_id]
            vals = [str(r.sobject_id), fmt(mr.tmass_id), fmt(float(mr.phot_g_mean_mag)), str(r.source_id)] + \
                   [fmt(r[k]) for k in SHOW[t]]
            lines.append("| " + " | ".join(vals) + " |")
    lines += ["", f"_Generated at commit {git_state()['commit'][:7]}._", ""]
    (REPO / "docs/dropped_tables.md").write_text("\n".join(lines))
    print("wrote docs/dropped_tables.md")

    # 3. delivered copies
    fits_dir = pathlib.Path(str(path(cfg["output_dir"])) + "_fits") / "tables"
    (ddir / "fits").mkdir(exist_ok=True)
    home = pathlib.Path(os.environ["HOME"]) / "galah_gaia_dr4_output" / "tables"
    for t in dropped:
        for g in (fits_dir / f"{t}.fits", fits_dir / f"{t}.fits.json"):
            if g.exists():
                os.replace(g, ddir / "fits" / g.name)
                print(f"moved {g} -> {ddir / 'fits'}")
        for g in (home / f"{t}.parquet", home / f"{t}.parquet.json"):
            if g.exists():
                g.unlink()
                print(f"deleted delivered copy {g}")


if __name__ == "__main__":
    main()
