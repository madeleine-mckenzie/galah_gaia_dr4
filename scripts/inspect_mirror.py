"""Step 1: inspect the Gaia DR4 mirror for the tables wanted in the GALAH crossmatch.

Reads only Parquet footers (schema + row-group metadata) of the first file of each table, and
lists region directories. Read-only on the mirror. Usage:
    python scripts/inspect_mirror.py [--out docs/mirror_inventory.json]
"""
import argparse, json, os, pathlib
import pyarrow.parquet as pq

ROOT = pathlib.Path(os.path.expandvars("$OAK/data/gaia/dr4"))

# requested name (ESA lower_snake) -> mirror dir
WANTED = {
    "dr3_neighbourhood": "Cross_match/Dr3Neighbourhood",
    "gaia_source": "GaiaSource",
    "all_source_astrometry": "All-source/AllSourceAstrometry",
    "all_source_photometry": "All-source/AllSourcePhotometry",
    "all_source_rvs": "All-source/AllSourceRvs",
    "all_source_flags": "All-source/AllSourceFlags",
    "all_source_match": "All-source/AllSourceMatch",
    "nss_two_body_orbit": "Non-single_stars/NssTwoBodyOrbit",
    "nss_acceleration_astro": "Non-single_stars/NssAccelerationAstro",
    "nss_non_linear_spectro": "Non-single_stars/NssNonLinearSpectro",
    "nss_multiplicity": "Non-single_stars/NssMultiplicity",
    "nss_masses": "Non-single_stars/NssMasses",
    "nss_resolved_pair": "Non-single_stars/NssResolvedPair",
    "nss_multiple_orbits": "Non-single_stars/NssMultipleOrbits",
    "nss_vim_fl": "Non-single_stars/NssVimFl",
    "rvs_two_body_orbit": "Spectroscopy/RvsTwoBodyOrbit",
    "vari_rad_vel_statistics": "Variability/VariRadVelStatistics",
    "optical_pair": "Non-single_stars/OpticalPair",
    "gaia_source_environment": "Source_environment/GaiaSourceEnvironment",
    "ap_chem": "Astrophysical_parameters/ApChem",
    "ap_rvs": "Astrophysical_parameters/ApRvs",
    "ap_xp": "Astrophysical_parameters/ApXp",
    "ap_class": "Astrophysical_parameters/ApClass",
    "ap_hot": "Astrophysical_parameters/ApHot",
    "ap_emission": "Astrophysical_parameters/ApEmission",
    "synthetic_photometry_gspc": "Photometry/SyntheticPhotometryGspc",
    "xp_summary": "Spectroscopy/XpSummary",
    "vari_summary": "Variability/VariSummary",
    "vari_classifier_result": "Variability/VariClassifierResult",
    "vari_eclipsing_binary": "Variability/VariEclipsingBinary",
    "vari_long_period_variable": "Variability/VariLongPeriodVariable",
    "vari_rotation_modulation": "Variability/VariRotationModulation",
    "vari_rrlyrae": "Variability/VariRrlyrae",
    "vari_cepheid": "Variability/VariCepheid",
    "vari_compact_companion": "Variability/VariCompactCompanion",
    # added 2026-12-03 at the user's request (not in the original list)
    "bright_source_astrometry": "Bright_stars/BrightSourceAstrometry",
    "ap_xp_supp": "Astrophysical_parameters/ApXpSupp",
    "ap_class_ir": "Astrophysical_parameters/ApClassIr",
    "vari_classifier_feature": "Variability/VariClassifierFeature",
    "vari_short_timescale": "Variability/VariShortTimescale",
    "vari_flaring_star": "Variability/VariFlaringStar",
    "vari_yso": "Variability/VariYso",
    "vari_pms_oscillator": "Variability/VariPmsOscillator",
    "vari_planetary_transit": "Variability/VariPlanetaryTransit",
    "vari_microlensing": "Variability/VariMicrolensing",
    "vari_agn": "Variability/VariAgn",
    "vari_unsupervised": "Variability/VariUnsupervised",
    "crowded_field_source": "Crowded_fields/CrowdedFieldSource",
    "spurious_signal": "SpuriousSignal",
    "gaia_source_with_rv": "GaiaSourceWithRv",
    # external best-neighbour tables: not in the mirror, dropped by the user 2026-12-03
}


def inspect(rel):
    tdir = ROOT / rel / "data"
    regions = sorted(p.name for p in tdir.iterdir() if p.name.startswith("region="))
    # some small tables (e.g. BrightSourceAstrometry) are single unpartitioned files in data/
    flat = sorted(tdir.glob("*.parquet"))
    first = flat[0] if flat else None
    for r in ([] if first else regions):
        for s in sorted((tdir / r).iterdir()):
            files = sorted(s.glob("*.parquet"))
            if files:
                first = files[0]
                break
        if first:
            break
    md = pq.ParquetFile(first).metadata
    schema = pq.read_schema(first)
    return {
        "dir": rel, "n_regions": len(regions), "n_flat_files": len(flat), "example_file": str(first.relative_to(ROOT)),
        "example_rows": md.num_rows,
        "columns": [[f.name, str(f.type)] for f in schema],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="docs/mirror_inventory.json")
    a = ap.parse_args()
    inv = {}
    for name, rel in WANTED.items():
        if rel is None or not (ROOT / rel / "data").is_dir():
            inv[name] = {"dir": rel, "present": False}
            print(f"{name:32s} MISSING")
            continue
        info = inspect(rel)
        info["present"] = True
        inv[name] = info
        cols = [c for c, _ in info["columns"]]
        print(f"{name:32s} regions={info['n_regions']:5d} ncol={len(cols):4d} "
              f"source_id={'source_id' in cols}  first10={cols[:10]}")
    pathlib.Path(a.out).write_text(json.dumps({"root": "$OAK/data/gaia/dr4", "tables": inv}, indent=1))


if __name__ == "__main__":
    main()
