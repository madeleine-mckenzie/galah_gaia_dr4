"""Why do some GALAH stars with a usable DR3 id have no Dr3Neighbourhood candidate?

For every such star (use_id and n_candidates == 0 in the match table):
  1. DR4: is the DR3 id itself a DR4 source_id (gaia_source or all_source_astrometry)?
  2. DR4: what the position fallback found (from the match table) and every DR4 source within 3"
  3. DR3: the star's own DR3 gaia_source row (KIPAC DR3 HDF5 mirror), compared with matched GALAH stars
     that sit in the same DR3 files (same sky, so a like-for-like control)
Writes <interim_dir>/no_candidate_stars.parquet, reports/xmatch/no_candidate.md, figs/09_no_candidate.png.
Diagnostic only: DR3 values are not carried into the output product.
"""
import argparse, collections, os, pathlib
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as ds
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from galah_dr4x import dr3_mirror as D3, dr4_mirror as M
from galah_dr4x.common import match_full_path, REPO, load_config, path, git_state

DR3_COLS = ["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax", "pmra", "pmdec", "ruwe",
            "astrometric_params_solved", "duplicated_source", "ipd_frac_multi_peak", "non_single_star",
            "visibility_periods_used", "phot_bp_rp_excess_factor", "astrometric_excess_noise"]
C1, C2, GREY = "#257de0", "#f47230", "#b0b0b0"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    ap.add_argument("--dr3-root", default="$OAK/data/gaia/dr3/hdf5/GaiaSource")
    ap.add_argument("--n-control", type=int, default=30000, help="random control stars from the same DR3 files")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    cfg = load_config(a.config)
    root = M.root(cfg["dr4_root"])
    m = pd.read_parquet(match_full_path(cfg))
    assert str(m.gaiadr3_source_id.dtype) == "Int64"  # exact ids (pandas metadata)
    miss = m[m.use_id & (m.n_candidates == 0)].copy()
    ids = miss.gaiadr3_source_id.astype(np.int64).values
    print(f"{len(miss)} stars with a usable DR3 id and no neighbourhood candidate")

    # 1. is the DR3 id itself in DR4?
    found = {}
    for key in ["gc_2rh", "AllSourceAstrometry"]:
        t, _ = M.fetch(root, key, ids, columns=["source_id"])
        found[key] = set() if t is None else set(t["source_id"].to_pylist())
    miss["dr3_id_in_dr4_gaia_source"] = [i in found["gc_2rh"] for i in ids]
    miss["dr3_id_in_dr4_all_source"] = [i in found["AllSourceAstrometry"] for i in ids]

    # 2. nearby DR4 sources (from the combine step's position search)
    pf = path(cfg["interim_dir"]) / "position_candidates.parquet"
    near = pd.read_parquet(pf) if pf.exists() else pd.DataFrame(columns=["sobject_id", "sep_arcsec"])
    near = near[near.sobject_id.isin(miss.sobject_id)]
    n3 = near[near.sep_arcsec <= 3].groupby("sobject_id").size()
    miss["dr4_n_within_3arcsec"] = miss.sobject_id.map(n3).fillna(0).astype(int)

    # 3. DR3 rows for the missing stars and for matched GALAH stars in the same DR3 files
    d3 = D3.fetch(ids, DR3_COLS, root=a.dr3_root)
    assert d3.source_id.dtype == np.int64
    miss = miss.merge(d3.add_prefix("dr3_").rename(columns={"dr3_source_id": "gaiadr3_source_id"}),
                      on="gaiadr3_source_id", how="left", validate="one_to_one")
    (REPO / cfg.get("reports_dir", "reports") / "xmatch/figs").mkdir(parents=True, exist_ok=True)
    miss_files = set(D3.file_of(ids, a.dr3_root))
    ctrl_ids = m[(m.match_method == "dr3_neighbourhood")].gaiadr3_source_id.astype(np.int64).values
    pool = ctrl_ids[np.isin(D3.file_of(ctrl_ids, a.dr3_root), list(miss_files))]
    rng = np.random.default_rng(a.seed)
    pick = rng.choice(pool, size=min(a.n_control, len(pool)), replace=False)
    ctrl = D3.fetch(pick, DR3_COLS, root=a.dr3_root)
    print(f"control: random {len(ctrl)} of {len(pool)} matched GALAH stars in the same {len(miss_files)} DR3 files", flush=True)

    od = path(cfg["interim_dir"]); miss.to_parquet(od / "no_candidate_stars.parquet", index=False)

    # ---- summary ---------------------------------------------------------------------------------
    def frac(s): return f"{np.mean(s):.3f}"
    aps = lambda d: d.value_counts(normalize=True).round(3).to_dict()  # noqa: E731
    rows = [
        ("in DR3 mirror (row found)", f"{miss.dr3_ra.notna().sum()} / {len(miss)}", "-"),
        ("DR3 id present in DR4 gaia_source", f"{miss.dr3_id_in_dr4_gaia_source.sum()}", "-"),
        ("DR3 id present in DR4 all_source", f"{miss.dr3_id_in_dr4_all_source.sum()}", "-"),
        (f"matched by position in DR4 ({cfg['position_match']['radius_arcsec']}\")", f"{(miss.match_method == 'position').sum()}", "-"),
        ("any DR4 source within 3\"", f"{(miss.dr4_n_within_3arcsec > 0).sum()}", "-"),
        ("DR3 astrometric_params_solved", str(aps(miss.dr3_astrometric_params_solved)), str(aps(ctrl.astrometric_params_solved))),
        ("DR3 duplicated_source", frac(miss.dr3_duplicated_source.fillna(0) > 0), frac(ctrl.duplicated_source > 0)),
        ("DR3 ruwe > 1.4", frac(miss.dr3_ruwe > 1.4), frac(ctrl.ruwe > 1.4)),
        ("DR3 ipd_frac_multi_peak > 2", frac(miss.dr3_ipd_frac_multi_peak > 2), frac(ctrl.ipd_frac_multi_peak > 2)),
        ("DR3 non_single_star > 0", frac(miss.dr3_non_single_star > 0), frac(ctrl.non_single_star > 0)),
        ("DR3 G median", f"{np.nanmedian(miss.dr3_phot_g_mean_mag):.2f}", f"{np.nanmedian(ctrl.phot_g_mean_mag):.2f}"),
        ("DR3 total pm median [mas/yr]", f"{np.nanmedian(np.hypot(miss.dr3_pmra, miss.dr3_pmdec)):.1f}", f"{np.nanmedian(np.hypot(ctrl.pmra, ctrl.pmdec)):.1f}"),
        ("DR3 pm > 100 mas/yr", frac(np.hypot(miss.dr3_pmra, miss.dr3_pmdec) > 100), frac(np.hypot(ctrl.pmra, ctrl.pmdec) > 100)),
    ]
    tab = pd.DataFrame(rows, columns=["property", f"no-candidate stars (n={len(miss)})", f"control (n={len(ctrl)})"])

    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
    b = np.arange(4, 18.01, 0.5)
    axs[0].hist(ctrl.phot_g_mean_mag, bins=b, density=True, histtype="step", color=GREY, lw=1.6, label="control")
    axs[0].hist(miss.dr3_phot_g_mean_mag, bins=b, density=True, histtype="step", color=C2, lw=1.6, label="no candidate")
    axs[0].set_xlabel("DR3 G [mag]"); axs[0].set_ylabel("density"); axs[0].set_title("Magnitude"); axs[0].legend()
    b = np.logspace(-1, 3.5, 40)
    axs[1].hist(np.hypot(ctrl.pmra, ctrl.pmdec), bins=b, density=True, histtype="step", color=GREY, lw=1.6, label="control")
    axs[1].hist(np.hypot(miss.dr3_pmra, miss.dr3_pmdec), bins=b, density=True, histtype="step", color=C2, lw=1.6, label="no candidate")
    axs[1].set_xscale("log"); axs[1].set_xlabel("DR3 total proper motion [mas/yr]"); axs[1].set_title("Proper motion"); axs[1].legend()
    lon = -np.radians(((miss.ra + 180) % 360) - 180)
    axs[2].remove(); ax = fig.add_subplot(1, 3, 3, projection="mollweide")
    lon_m = -np.radians(((m.ra.sample(60000, random_state=1) + 180) % 360) - 180)
    ax.scatter(lon_m, np.radians(m.dec.loc[lon_m.index]), s=0.3, color=GREY, alpha=0.3, rasterized=True)
    ax.scatter(lon, np.radians(miss.dec), s=10, color=C2, edgecolors="white", linewidths=0.3)
    ax.set_xticklabels([]); ax.set_title("Sky (no-candidate stars in orange)", pad=10)
    fig.tight_layout(); fig.savefig(REPO / cfg.get("reports_dir", "reports") / "xmatch/figs/09_no_candidate.png", dpi=130, bbox_inches="tight")

    yr = (miss.sobject_id // 10**13).value_counts().sort_index()
    fields = (miss.sobject_id // 1000).value_counts()
    rep = f"""# GALAH stars with a usable DR3 id but no Dr3Neighbourhood candidate

Generated by `scripts/investigate_no_candidate.py` (git {git_state()['commit'][:7]}). {len(miss)} stars.
Control: a random sample of matched GALAH stars in the same DR3 HEALPix files (seed {a.seed}).

{tab.to_markdown(index=False)}

![](figs/09_no_candidate.png)

Observation year (20yy from sobject_id): {yr.to_dict()}.
Largest groups by field (sobject_id // 1000): {fields.head(8).to_dict()}.

## The stars
{miss[['sobject_id', 'gaiadr3_source_id', 'phot_g_mean_mag', 'dr3_astrometric_params_solved', 'dr3_duplicated_source', 'dr3_ruwe', 'dr3_id_in_dr4_gaia_source', 'dr3_id_in_dr4_all_source', 'match_method', 'match_sep_arcsec', 'dr4_n_within_3arcsec']].to_markdown(index=False, floatfmt='.3f')}
"""
    (REPO / cfg.get("reports_dir", "reports") / "xmatch/no_candidate.md").write_text(rep)
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()
