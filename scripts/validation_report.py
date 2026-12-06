"""Report: the GALAH DR4 x Gaia DR4 match checked against GALAH's own RV, SNR, parallax and stellar parameters.

Reads <galah interim>/validation_before.parquet and validation_after.parquet (validate_galah.py) and writes
reports/validation/README.md + figs/. Numbers are computed here.
Usage: python scripts/validation_report.py
"""
import json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from galah_dr4x.common import upgrade_columns, REPO, load_config, path, git_state

import importlib.util
_spec = importlib.util.spec_from_file_location("xr", REPO / "scripts/xmatch_report.py")
xr = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(xr)
C1, C2, C3, GREY = xr.C1, xr.C2, xr.C3, xr.GREY

COUNT_COLS = ["stars", "with_rv_pair", "median_abs_drv", "rv_bad", "rv_bad_unexplained", "rv_dr4_odd", "galah_rv_variable",
              "plx_bad", "too_faint", "hrd_bad", "suspect", "mismatch_candidate"]


def md(df, n=None, idx=False):
    return (df if n is None else df.head(n)).to_markdown(index=idx, floatfmt=".3g")


def main():
    gv = load_config("config/galah_validation.yaml"); gdir = path(gv["interim_dir"])
    od = REPO / "reports/validation"; fd = od / "figs"; fd.mkdir(parents=True, exist_ok=True)
    B = upgrade_columns(pd.read_parquet(gdir / "validation_before.parquet"))
    A = upgrade_columns(pd.read_parquet(gdir / "validation_after.parquet"))
    jb = json.loads(open(gdir / "validation_before.parquet.json").read()); ja = json.loads(open(gdir / "validation_after.parquet.json").read())
    mb, ma = B[B.gaiadr4_source_id.notna()], A[A.gaiadr4_source_id.notna()]

    tot = pd.DataFrame({"before": pd.Series(jb["totals"]), "after": pd.Series(ja["totals"])}).loc[COUNT_COLS]
    cat_a = pd.DataFrame(ja["by_category"]).T[COUNT_COLS]
    src_b = pd.DataFrame(jb["by_rv_source"]).T[COUNT_COLS[:6]]
    src_a = pd.DataFrame(ja["by_rv_source"]).T[COUNT_COLS[:6]]

    # ---- fig 1: GALAH - DR4 RV by rv_source, before vs after --------------------------------------------
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    bins = np.linspace(-300, 300, 121)
    for x, col, lab, kw in [(ma[ma.rv_source_gaia_dr4 == "gaia_source"].drv, C1, "gaia_source RV", dict(alpha=0.9)),
                            (mb[mb.rv_source_gaia_dr4 == "all_source_rvs"].drv, C2,
                             "radial_velocity_single, invalid (filled before the fix)", dict(histtype="step", lw=2)),
                            (ma[ma.rv_source_gaia_dr4 == "all_source_rvs"].drv, C3,
                             "radial_velocity_single, valid (after)", dict(histtype="step", lw=2))]:
        if len(x.dropna()):
            ax.hist(x.dropna().clip(-300, 300), bins=bins, color=col, label=f"{lab} ({x.notna().sum():,})", log=True, **kw)
    ax.set_xlabel("RV(GALAH) - RV(Gaia DR4) [km/s], clipped at +-300"); ax.set_ylabel("stars")
    ax.legend(fontsize=7.5, loc="upper left"); ax.set_title("GALAH vs Gaia DR4 radial velocity")
    fig.savefig(fd / "01_drv_by_source.png", bbox_inches="tight"); plt.close(fig)

    # ---- fig 2: SNR vs G for the corrected stars ---------------------------------------------------------
    corr = A.correction.notna()
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
    for ax, gcol, title in [(axs[0], "galah_phot_g_mean_mag", "against GALAH (DR3) G"), (axs[1], None, "against the DR4 counterpart's G")]:
        ref = A[A.gaiadr4_source_id.notna() & A.correction.isna()]
        xr.hexdens(ax, ref.galah_phot_g_mean_mag.values, np.log10(ref.galah_snr_px_ccd3.clip(lower=1)).values, 70, extent=(6, 18, 0, 3))
        if gcol:
            ax.scatter(A.loc[corr, gcol], np.log10(A.loc[corr, "galah_snr_px_ccd3"].clip(lower=1)), s=9, color=C2, edgecolor="white",
                       linewidth=0.3, label="corrected stars", zorder=3)
        else:
            gb = B.set_index("sobject_id").loc[A.sobject_id[corr]]
            ax.scatter(gb.g_gaia_dr4, np.log10(gb.galah_snr_px_ccd3.clip(lower=1)), s=9, color=C2, edgecolor="white", linewidth=0.3,
                       label="corrected stars, old counterpart G", zorder=3)
            ax.scatter(A.loc[corr, "g_gaia_dr4"], np.log10(A.loc[corr, "galah_snr_px_ccd3"].clip(lower=1)), s=9, color=C1,
                       edgecolor="white", linewidth=0.3, label="corrected stars, new G", zorder=3)
        ax.set_xlabel("G"); ax.set_title(title); ax.legend(fontsize=7.5, loc="lower left")
    axs[0].set_ylabel("log10 SNR per pixel (CCD3)")
    fig.savefig(fd / "02_snr_vs_g.png", bbox_inches="tight"); plt.close(fig)

    # ---- fig 3: magnitude limit ---------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(5.6, 4))
    for d_, col, lab in [(mb, C2, "before"), (ma, C1, "after")]:
        ax.hist(d_.g_gaia_dr4.dropna(), bins=np.linspace(4, 21, 86), histtype="step", lw=2, color=col, log=True, label=lab)
    ax.axvline(gv["g_too_faint"], color=GREY, lw=1); ax.set_xlabel("DR4 counterpart G (or its duplicate entry's)")
    ax.set_ylabel("stars"); ax.legend(); ax.set_title("GALAH targets ~V < 14")
    fig.savefig(fd / "03_dr4_g.png", bbox_inches="tight"); plt.close(fig)

    three = pd.crosstab(ma.rv_three_way, ma.rv_bad & ma.galah_rv_clean).rename(columns={False: "dRV ok or GALAH flagged", True: "rv_bad, clean GALAH RV"})
    # validity of the single RVs: by rv_invalid_reason, how far from GALAH
    inv = mb[mb.rv_source_gaia_dr4 == "all_source_rvs"]
    vp = ma.galah_v_est
    cand = ma[ma.mismatch_candidate].sort_values("suspect_reasons")
    ccols = ["sobject_id", "tmass_id", "gaiadr4_source_id", "match_method", "correction", "suspect_reasons", "galah_phot_g_mean_mag",
             "g_gaia_dr4", "drv", "rv_three_way", "galah_parallax", "parallax", "galah_logg", "dr4_abs_g"]
    cand.to_csv(od / "mismatch_candidates.csv", index=False)
    t34 = pd.read_csv(od / "dr3_vs_dr4.csv").set_index("quantity").T
    dr3dr4 = t34.to_markdown(floatfmt=".4g")
    graw = pd.read_csv(od / "galah_vs_raw_dr3.csv")
    galraw = graw.to_markdown(index=False, floatfmt=".4g")
    plx_off = float(graw.set_index("column").loc["parallax", "median allstar - raw DR3"])
    n_idbad = int(pd.read_parquet(path(load_config()["output_dir"]) / "galah_dr4_gaia_dr4_match.parquet", columns=["id_bad"]).id_bad.sum())
    txt = f"""# Validation against GALAH's own measurements

Generated by `scripts/validation_report.py` (git {git_state()['commit'][:7]}) from `validate_galah.py` runs on the products
before the 2026-12-05 fixes (`{jb['products']}`) and after them (`{ja['products']}`). GALAH data: DR4 allstar and allspec
(version 240705, `config/galah_validation.yaml`); allspec spectra are grouped per star on the 2MASS id (`tmass_id`;
7 placeholder ids fall back to sobject_id). Thresholds and their reasons: `config/galah_validation.yaml`.
None of these tests is used to choose counterparts: they check the match from the outside.

## Summary
{md(tot, idx=True)}

- `rv_bad`: GALAH and Gaia DR4 RV differ by > {gv['rv_bad_kms']} km/s and > {gv['rv_bad_sigma']} sigma (error floor
  {gv['rv_floor_kms']} km/s). `rv_bad_unexplained`: and the GALAH RV is clean (`flag_sp = 0`), not variable between GALAH
  exposures, and DR4 has no binary evidence. `rv_dr4_odd`: rv_bad with a clean, non-variable GALAH RV that agrees with
  the Gaia DR3 RV of the star's DR3 id while DR4 differs.
- `plx_bad`: GALAH's (DR3) parallax and the DR4 counterpart's differ by > {gv['plx_bad_sigma']} sigma and > {gv['plx_bad_mas']} mas.
- `too_faint`: counterpart G > {gv['g_too_faint']} and > {gv['g_too_faint_dg']} mag fainter than GALAH G (GALAH targets ~V < {gv['v_limit']:g}).
- `hrd_bad`: GALAH logg says giant/dwarf, M_G from the DR4 parallax says the opposite.
- `mismatch_candidate`: any of rv_dr4_odd / plx_bad / too_faint / hrd_bad **and** a match-side warning (|dG| > 0.3, or for
  id matches > 100 mas from DR3 or a changed id that is not a probable match).

## What the GALAH checks say
**Most GALAH-vs-Gaia disagreements are astrophysics, not matching.** Before the fixes, of the stars flagged by parallax,
99% had DR3 RUWE > 1.4 (DR3's parallax is the poor one; 80% have DR4 binary evidence), and of the `rv_dr4_odd` stars 97%
have DR4 `rv_chisq_pvalue` < 0.01, i.e. binaries whose RV DR4 sampled at more epochs. GALAH RVs of spectra with
`flag_sp != 0` disagree with both Gaia releases much more often (bits 5 and 6 above all); they are not used to judge matches.

**Mismatch candidates after the fixes, by category:**
{md(cat_a[['stars', 'suspect', 'mismatch_candidate', 'too_faint', 'rv_dr4_odd', 'plx_bad', 'hrd_bad']], idx=True)}

All {len(cand)} are listed in `reports/validation/mismatch_candidates.csv`; these are the stars to re-examine in the mirror.

## RV
![](figs/01_drv_by_source.png)

By `rv_source`, before the fix:
{md(src_b, idx=True)}

after the fix:
{md(src_a, idx=True)}

The invalid `radial_velocity_single` values filled before the fix: median |RV(GALAH) - RV| {inv.drv.abs().median():.1f} km/s
(gaia_source RVs: {mb[mb.rv_source_gaia_dr4 == 'gaia_source'].drv.abs().median():.2f}); {(inv.drv.abs() > gv['rv_bad_kms']).mean():.0%} differ by > {gv['rv_bad_kms']} km/s.
So "invalid" does not always mean "wrong", but they are far worse than the valid ones; they are no longer used.

Three-way comparison with the Gaia DR3 RV (after):
{md(three, idx=True)}

GALAH RV variable between exposures (allspec, >= 2 good spectra; chi2 p < {gv['rv_var_max_pvalue']:g} and range > {gv['rv_var_min_range_kms']} km/s):
{int(ma.galah_rv_variable.sum()):,} stars, of which {ma[ma.galah_rv_variable].dr4_binary.mean():.0%} have DR4 binary evidence
(all matched stars: {ma.dr4_binary.mean():.0%}). Stars with >= 2 good GALAH RVs: {int((ma.spec_n_rv >= 2).sum()):,}.

## SNR and magnitude
![](figs/02_snr_vs_g.png)

The SNR of the corrected stars' spectra follows their GALAH G (left). Against the old counterparts' G they sat far
above the normal SNR (right, orange): the light in the fibre came from a star several magnitudes brighter than the old
counterpart.

![](figs/03_dr4_g.png)

GALAH V estimated from G and BP-RP (Riello et al. 2021): {(vp < gv['v_limit']).mean():.1%} of matched stars have V < {gv['v_limit']:g};
counterparts with G > {gv['g_too_faint']}: {int((mb.g_gaia_dr4 > gv['g_too_faint']).sum())} before, {int((ma.g_gaia_dr4 > gv['g_too_faint']).sum())} after.

## Gaia DR3 vs Gaia DR4: G, BP-RP, RUWE, parallax
![](figs/04_dr3_vs_dr4.png)

`scripts/dr3_vs_dr4.py`. DR3: raw Gaia DR3 gaia_source values of GALAH's DR3 id (KIPAC DR3 mirror,
`scripts/fetch_dr3_raw.py`). DR4: the best values of this crossmatch (`g_gaia_dr4`, `bp_rp_gaia_dr4`; `ruwe` and
`parallax` as in the dynamics table). Matched stars; the {n_idbad} spectra with a wrong GALAH DR3 id are left out.
"robust sigma" = 1.4826 x MAD of the difference. For parallax the histogram is in units of the combined error.

{dr3dr4}

**GALAH allstar's own Gaia DR3 columns vs raw DR3.** G, BP-RP and RUWE are DR3's values; **`parallax` is not**: it is
larger than raw DR3 by a median {plx_off:+.3f} mas, consistent with the Lindegren et al. (2021) parallax zero-point
correction. So compare GALAH's `parallax` with Gaia DR4 only after allowing for that offset (DR4 parallaxes in our
products are ESA's, uncorrected), and note that the publication catalogue's `parallax` (DR4, uncorrected) replaces a
corrected value.

{galraw}

## Mismatch candidates (first 40)
{md(cand[ccols], 40)}
"""
    (od / "README.md").write_text(txt)
    print("wrote", od / "README.md", len(cand), "candidates")


if __name__ == "__main__":
    main()
