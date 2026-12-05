"""Read rows by source_id from the KIPAC Gaia DR4 mirror on Oak ($OAK/data/gaia/dr4).

Layout (inspected 2026-12-03): <category>/<Table>/data/region=<label>/sector_NNN/<Table>_<label>_NNN_MMM.parquet
(GaiaSource and SpuriousSignal sit at the top level: GaiaSource/data/region=...). The region label is
an adaptive HEALPix quadtree cell: the level-0 base pixel in hex (0-9, A, B) followed by the nested
child digits (0-3), with depth varying by source density (e.g. 000, 0010, B332). Every table uses the
same cells (sparse tables have fewer). A source's cell follows from its source_id: the level-12
nested HEALPix index is source_id // 2^35 (Gaia source_id convention), whose base pixel is
hp12 >> 24 and whose child digits are its successive 2-bit pairs. Checked on region=0010 (all
sources of GaiaSource_0010_001_001.parquet map to 0010).
Read only, in place (KIPAC_PARTITION.md: never write into the shared tree, do not copy it).
"""
from __future__ import annotations
import functools, os, pathlib
import numpy as np, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds

# extract table (gc_2rh_<name>) -> mirror directory relative to the DR4 root
TABLES = {
    "gc_2rh": "GaiaSource", "SpuriousSignal": "SpuriousSignal",
    **{t: f"All-source/{t}" for t in ["AllSourceAstrometry", "AllSourceFlags", "AllSourceMatch",
                                      "AllSourcePhotometry", "AllSourceRvs"]},
    **{t: f"Astrophysical_parameters/{t}" for t in ["ApChem", "ApClass", "ApClassIr", "ApEmission", "ApHot",
                                                    "ApRvs", "ApXp", "ApXpSupp"]},
    "BrightSourceAstrometry": "Bright_stars/BrightSourceAstrometry",  # one file, not region-partitioned
    "CrowdedFieldSource": "Crowded_fields/CrowdedFieldSource",
    "Dr3Neighbourhood": "Cross_match/Dr3Neighbourhood",
    "GaiaSourceEnvironment": "Source_environment/GaiaSourceEnvironment",
    "GalaxyCandidates": "Extra-galactic/GalaxyCandidates", "QsoCandidates": "Extra-galactic/QsoCandidates",
    **{t: f"Non-single_stars/{t}" for t in ["NssAccelerationAstro", "NssMasses", "NssMultiplicity",
                                            "NssResolvedPair", "NssTwoBodyOrbit", "OpticalPair"]},
    "RvsTwoBodyOrbit": "Spectroscopy/RvsTwoBodyOrbit",
    "XpContinuousMeanSpectrum": "Spectroscopy/XpContinuousMeanSpectrum", "XpSummary": "Spectroscopy/XpSummary",
    "SyntheticPhotometryGspc": "Photometry/SyntheticPhotometryGspc",
    **{t: f"Variability/{t}" for t in ["VariAgn", "VariCepheid", "VariClassifierFeature", "VariClassifierResult",
                                       "VariEclipsingBinary", "VariFlaringStar", "VariGvdClassifierFeature",
                                       "VariLongPeriodVariable", "VariRadVelStatistics", "VariRotationModulation",
                                       "VariRrlyrae", "VariShortTimescale", "VariSummary", "VariUnsupervised"]},
}


def root(cfg_value):
    r = pathlib.Path(os.path.expandvars(cfg_value))
    if not (r / "GaiaSource" / "data").is_dir():
        raise FileNotFoundError(f"DR4 mirror not readable at {r} (is $OAK set / Oak group active?)")
    return r


@functools.lru_cache(maxsize=None)
def regions(table_dir):
    """Set of region labels present for one table."""
    d = pathlib.Path(table_dir) / "data"
    return frozenset(p.name.split("=", 1)[1] for p in d.iterdir() if p.name.startswith("region="))


def cell_path(source_id):
    """Base-pixel hex + 11 child digits of the level-12 HEALPix cell of a source_id."""
    hp12 = int(source_id) >> 35
    base, sub = hp12 >> 24, hp12 & ((1 << 24) - 1)
    return "%X" % base + "".join(str((sub >> (2 * (11 - k))) & 3) for k in range(12))


def region_of(source_id, labels):
    """Longest region label that prefixes the source's cell path, or None (table has no such cell)."""
    p = cell_path(source_id)
    for n in range(len(p), 0, -1):
        if p[:n] in labels:
            return p[:n]
    return None


def fetch(dr4_root, table, ids, columns=None):
    """Rows of `table` (extract name, see TABLES) whose source_id is in ids. Returns (pa.Table or
    None, list of region directories read)."""
    tdir = pathlib.Path(dr4_root) / TABLES[table]
    labels = regions(str(tdir))
    by_region = {}
    for i in np.asarray(ids, dtype=np.int64):
        r = region_of(i, labels)
        if r is not None:
            by_region.setdefault(r, []).append(int(i))
    parts, read = [], []
    for r, rid in sorted(by_region.items()):
        d = tdir / "data" / f"region={r}"
        t = ds.dataset(str(d), format="parquet").to_table(
            columns=columns, filter=pc.field("source_id").isin(pa.array(rid, pa.int64())))
        read.append(str(d.relative_to(dr4_root)))
        if t.num_rows:
            parts.append(t)
    if not parts:
        return None, read
    return pa.concat_tables(parts, promote_options="default"), read


def cone(dr4_root, near_ids, columns=("source_id", "ra", "dec", "phot_g_mean_mag")):
    """All GaiaSource rows in the regions of the given source_ids (for position matching near stars
    whose id changed: a star moves far less than one cell, so its old id's cell holds its new row
    unless it sits within ~1 arcsec of a cell edge)."""
    tdir = pathlib.Path(dr4_root) / TABLES["gc_2rh"]
    labels = regions(str(tdir))
    regs = sorted({r for r in (region_of(i, labels) for i in near_ids) if r is not None})
    t = pa.concat_tables([ds.dataset(str(tdir / "data" / f"region={r}"), format="parquet").to_table(columns=list(columns))
                          for r in regs], promote_options="default")
    return t, [str((tdir / "data" / f"region={r}").relative_to(dr4_root)) for r in regs]
