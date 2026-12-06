"""Diagnose the RVs that dynamics_binarity.py filled from all_source_rvs.radial_velocity_single.

Breaks the filled stars down by radial_velocity_single_is_valid, rv_invalid_reason, rv_assumed_sb2 and
fraction_double_lined, and shows how |RV| is distributed in each group (the "stripe" near +-1000 km/s).
Diagnostic only. Usage (compute node): python scripts/diagnose_rv_fill.py
"""
import numpy as np, pandas as pd
from galah_dr4x.common import load_config, path, read_parquet_pd


def main():
    cfg = load_config(); out = path(cfg["output_dir"])
    d = read_parquet_pd(out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet",
                        ["sobject_id", "rv_source_gaia_dr4", "radial_velocity_gaia_dr4", "radial_velocity_error_gaia_dr4", "rv_assumed_sb2",
                         "fraction_double_lined"])
    r = read_parquet_pd(out / "tables/all_source_rvs.parquet",
                        ["sobject_id", "radial_velocity_single_is_valid", "rv_invalid_reason", "rv_nb_transits"]).drop_duplicates("sobject_id")
    d = d.merge(r, on="sobject_id", how="left", validate="one_to_one")
    print(d.rv_source_gaia_dr4.value_counts(dropna=False).to_string())
    f = d[d.rv_source_gaia_dr4 == "all_source_rvs"].copy()
    f["absrv"] = f.radial_velocity_gaia_dr4.abs()
    f["rv_bin"] = pd.cut(f.absrv, [0, 100, 300, 800, 2000], include_lowest=True)
    f["fdl_bin"] = pd.cut(f.fraction_double_lined.astype(float), [-0.01, 0, 0.2, 0.5, 1.0])
    print(f"\nfilled: {len(f)}")
    print(pd.crosstab([f.radial_velocity_single_is_valid.astype(str), f.rv_assumed_sb2.astype(str)], f.rv_bin, margins=True).to_string())
    print("\nrv_invalid_reason (filled stars):")
    print(f.rv_invalid_reason.astype(str).value_counts().head(20).to_string())
    print("\nfraction_double_lined bins x is_valid:")
    print(pd.crosstab(f.fdl_bin, f.radial_velocity_single_is_valid.astype(str), dropna=False).to_string())
    for v in [True, False]:
        s = f[f.radial_velocity_single_is_valid == v]
        print(f"\nis_valid={v}: n={len(s)}, |RV| quantiles", s.absrv.quantile([.5, .9, .99, 1]).round(1).tolist(),
              ", |RV|>800:", int((s.absrv > 800).sum()), ", error median", round(float(s.radial_velocity_error_gaia_dr4.median()), 2))
    # gaia_source RVs: is the validity flag ever false there? (gaia_source should only carry valid ones)
    g = d[d.rv_source_gaia_dr4 == "gaia_source"]
    print("\ngaia_source RVs by all_source_rvs.is_valid:", g.radial_velocity_single_is_valid.astype(str).value_counts().to_dict())
    print("all_source_rvs rows with radial_velocity_single but invalid (whole sample):",
          int(((d.radial_velocity_single_is_valid == False)).sum()))  # noqa: E712


if __name__ == "__main__":
    main()
