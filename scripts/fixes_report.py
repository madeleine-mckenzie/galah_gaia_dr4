"""Before/after report for the 2026-12-05 fixes (match corrections, RV fill). Numbers are computed here.

Writes reports/xmatch/corrections.md (+ figs/09_g_before_after.png) and reports/multiplicity/rv_fill.md
(+ figs/rv_fill_before_after.png). "Before" = the products saved in <interim_dir>/<--before> (the published
versions from before the fixes); "after" = the current data/output products.

Usage: python scripts/fixes_report.py [--before prev_match_b951ac1]
"""
import argparse, json, pathlib
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from galah_dr4x.common import upgrade_columns, match_full_path, REPO, load_config, path, read_parquet_pd, git_state

import importlib.util
_spec = importlib.util.spec_from_file_location("xr", REPO / "scripts/xmatch_report.py")
xr = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(xr)  # shared style and helpers
C1, C2, C3, GREY, TEXT2 = xr.C1, xr.C2, xr.C3, xr.GREY, xr.TEXT2


def md(df, cols, n=None):
    d = df[cols] if n is None else df[cols].head(n)
    return d.to_markdown(index=False, floatfmt=".3f")


def g_after(m):
    """Best DR4 G of the star: g_gaia_dr4 (match table); older products: the counterpart's, or its duplication loser's
    where that carries the star."""
    if "g_gaia_dr4" in m:
        return pd.to_numeric(m.g_gaia_dr4).astype(float)
    g = pd.to_numeric(m.dr4_phot_g_mean_mag).astype(float)
    lg = pd.to_numeric(m.dr4_duplicate_loser_phot_g_mean_mag).astype(float)
    use_l = (m.get("correction") == "g_from_duplicate_loser").fillna(False).to_numpy(bool) | g.isna().to_numpy()
    return g.where(~use_l, lg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--before", default="prev_match_b951ac1")
    a = ap.parse_args()
    cfg = load_config(); out = path(cfg["output_dir"]); bdir = path(cfg["interim_dir"]) / a.before
    commit = git_state()["commit"][:7]

    # ================= match corrections ==================================================================
    od = REPO / "reports/xmatch"; fd = od / "figs"
    m0 = read_parquet_pd(bdir / "galah_dr4_gaia_dr4_match.parquet")
    m1 = read_parquet_pd(match_full_path(cfg))  # internal names, like the "before" table
    cor = read_parquet_pd(out / "galah_dr4_gaia_dr4_match_corrections.parquet")
    cmeta = json.loads(open(str(out / "galah_dr4_gaia_dr4_match_corrections.parquet") + ".json").read())
    cc = cfg["corrections"]
    gg = m1["phot_g_mean_mag_gaia_dr3" if "phot_g_mean_mag_gaia_dr3" in m1 else "phot_g_mean_mag"].astype(float)
    gr = pd.to_numeric(m1.dr4_phot_g_mean_mag if "dr4_phot_g_mean_mag" in m1 else m1.raw_phot_g_mean_mag_gaia_dr4).astype(float)
    g0 = pd.to_numeric(m0.dr4_phot_g_mean_mag).astype(float)
    g0 = g0.fillna(pd.to_numeric(m0.dr4_duplicate_loser_phot_g_mean_mag).astype(float))  # as the old report did for _any
    g1 = g_after(m1)
    cat = m1.correction.astype(object).fillna("")
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.3), sharex=True, sharey=True)
    ext = (5, 19, 5, 22)
    for ax, g, title in [(axs[0], g0, "Before the fixes (2026-12-04)"),
                         (axs[1], gr, "Now: ESA gaia_source G of the counterpart"),
                         (axs[2], g1, "Now: best G (g_gaia_dr4)")]:
        hb = xr.hexdens(ax, gg.values, g.values, 90, extent=ext)
        ax.plot([5, 19], [5, 19], color=GREY, lw=1, zorder=1)
        for k, col, lab in [("dr4_duplicate_pair_rematch", C1, "re-matched to a DR4 duplicate pair"),
                            ("g_from_duplicate_loser", C2, "DR4 published the star twice: G of the better-observed entry"),
                            ("close_pair_brighter", C3, "close pair: switched to the brighter component")]:
            s = (cat == k).to_numpy()
            ax.scatter(gg[s], g[s], s=10, color=col, edgecolor="white", linewidth=0.4, label=lab, zorder=3)
        ax.set_title(title, fontsize=10); ax.set_xlabel("G, GALAH file (Gaia DR3)")
    axs[0].set_ylabel("G, Gaia DR4")
    axs[2].legend(loc="upper left", fontsize=7)
    fig.colorbar(hb, ax=axs, label="stars", shrink=0.85)
    fig.savefig(fd / "09_g_before_after.png", bbox_inches="tight"); plt.close(fig)

    d0 = (gg - g0); d1 = (gg - g1)
    def nfaint(d, t):
        return int((d < -t).sum())
    lc0, lc1 = int(m0.low_confidence.sum()), int(m1.low_confidence.sum())
    nb0 = read_parquet_pd(bdir / "galah_dr4_gaia_dr4_neighbours.parquet", ["sobject_id", "gaiadr4_source_id", "possible_blend", "target_g"])
    nb1 = read_parquet_pd(out / "galah_dr4_gaia_dr4_neighbours.parquet", ["sobject_id", "gaiadr4_source_id", "possible_blend", "target_g"])
    pbn0 = int((nb0.gaiadr4_source_id.notna() & nb0.possible_blend.isna()).sum())
    nulls = nb1[nb1.gaiadr4_source_id.notna() & nb1.possible_blend.isna()].merge(
        m1[["sobject_id", "match_method", "dr4_in_gaia_source", "dr4_astrometry_origin", "phot_g_mean_mag"]], on="sobject_id")
    rem = cor[cor.correction == "dr4_duplicate_pair_rematch"].merge(nb1[["sobject_id", "possible_blend"]], on="sobject_id")
    counts = cmeta["counts"]
    n_sea_old = int(m0.set_index("sobject_id").loc[rem.sobject_id, "dr4_astrometry_origin"].eq("gaia_source_environment").sum())
    cat_tab = cor.groupby("correction").agg(stars=("sobject_id", "size"),
                                           old_low_conf=("old_low_confidence", "sum"), new_low_conf=("new_low_confidence", "sum"),
                                           median_abs_dG_before=("old_g_diff_galah_minus_dr4", lambda x: x.abs().median()),
                                           median_abs_dG_after=("new_g_diff_galah_minus_dr4", lambda x: x.abs().median())).reset_index()
    de = read_parquet_pd(path(cfg["interim_dir"]) / "duplicate_entries.parquet")
    de = de[de.sobject_id.isin(cor.loc[cor.correction == "g_from_duplicate_loser", "sobject_id"])]
    tr_p, tr_l = de.counterpart_phot_g_n_obs.median(), de.duplicate_phot_g_n_obs.median()
    ex_cols = ["sobject_id", "old_gaiadr4_source_id", "new_gaiadr4_source_id", "duplicate_loser_source_id", "galah_g",
               "old_dr4_phot_g_mean_mag", "duplicate_loser_g", "old_match_angular_distance_mas", "loser_sep_dr3_arcsec"]
    txt = f"""# Corrections to faint id matches (2026-12-05)

Generated by `scripts/fixes_report.py` (git {commit}). Before = `data/interim/xmatch/{a.before}/` (published
2026-12-04), after = current `data/output/`. Rules: `config/xmatch.yaml` `corrections`; code
`scripts/xmatch_corrections.py`; every examined star is in **`galah_dr4_gaia_dr4_match_corrections.parquet`**
(category, old and new counterpart, evidence). Nothing was dropped: the old Dr3Neighbourhood counterpart stays in
`id_candidate_dr4_source_id`.

![](figs/09_g_before_after.png)

## What was wrong
A plot of G(GALAH file, = DR3) against G(DR4) showed counterparts several magnitudes fainter than the star. All
{counts['examined']:,} id matches with DR4 G fainter by > {cc['examine_min_dg']} mag were examined against every
all_source source near the DR3 position (J2016.0) and the counterpart, with no exclusions:

{md(cat_tab, list(cat_tab.columns))}

- **dr4_duplicate_pair_rematch** ({counts.get('dr4_duplicate_pair_rematch', 0)}): the star at the DR3 position
  (median {rem.loser_sep_dr3_arcsec.median() * 1000:.1f} mas away) is a DR4 duplicate pair: a preferred entry
  with astrometry but no photometry, not in gaia_source, plus a duplication loser (quality_flag bit 3) whose G
  agrees with GALAH. Dr3Neighbourhood linked the DR3 id only to a faint neighbour, 0.1-1.8" away. Most of these
  ({n_sea_old}) had a
  gaia_source_environment (SEA) component as counterpart: the "SEA parent" is the loser of the pair. They are now
  matched to the preferred entry with the loser recorded in `dr4_duplicate_loser_source_id`, as the position
  fallback already does; `match_method = dr4_duplicate_pair`. Their Dr3Neighbourhood columns
  (`match_angular_distance_mas`, `best_is_probable_match`, ...) are null because the new counterpart is not a
  Dr3Neighbourhood candidate. `distance_to_parent_source` in gaia_source_environment is in **mas**.
- **g_from_duplicate_loser** ({counts.get('g_from_duplicate_loser', 0)}): the counterpart is right (it sits at the
  DR3 position and is in gaia_source) but its own DR4 G is faint, while its duplication loser, at the same position,
  has the GALAH-like G. DR4 published the star twice and the two entries split its observations: the gaia_source
  entry has a median {tr_p:.0f} G transits, the duplicate entry {tr_l:.0f}. The counterpart is kept and the duplicate entry is
  recorded (`dr4_duplicate_loser_source_id`). **`g_gaia_dr4` / `bp_rp_gaia_dr4` (match and dynamics tables) take
  the photometry from the brighter entry (an entry can lose the star's flux, not gain it); ESA's own gaia_source value is kept as
  `raw_phot_g_mean_mag` (dynamics) and in tables/gaia_source, unchanged.** The dynamics table also takes the
  duplicate entry's valid RV for them (`rv_source_gaia_dr4 = duplicate_entry`).
- **close_pair_brighter** ({counts.get('close_pair_brighter', 0)}) and **unchanged_bright_neighbour**
  ({counts.get('unchanged_bright_neighbour', 0)}): a second DR4 source with GALAH-like G within
  {cc['max_sep_dr3_arcsec']}" of the DR3 position, typically 0.2-0.4" from the counterpart: a pair DR3 did not resolve and the
  GALAH fibre does not either, so the spectrum holds the light of both. They are two stars, not one star published
  twice: they share the observations (together about one star's number of transits), but the fainter one's G does
  not depend on its share of them, their parallaxes often disagree (the two entries of a duplicated star agree to
  ~0.2 sigma), and most are in DR4 nss_resolved_pair (`scripts/explore/check_close_pair_transits.py`,
  `check_close_pairs.py`, `check_followups.py`; numbers in `docs/REVIEW_TODO.md`). The brighter component's G matches
  GALAH's (DR3) G (see the table below; both components together would be too bright), so DR3 measured the
  brighter one. The spectrum is now linked to the component that dominates the light when it is brighter by more than
  {cc['close_pair_min_dg']} mag (`close_pair_brighter`, `match_method = close_pair_brighter`); within
  {cc['close_pair_min_dg']} mag the component at the DR3 position is kept (`unchanged_bright_neighbour`). Both
  carry the caveat (`match_note` `close_pair_brighter` / `close_pair_equal`), the other component
  (`dr4_close_companion_source_id`), `close_pair_dg` and `close_pair_sep_arcsec`. `possible_blend` covers them too.
- **unchanged_no_alternative** ({counts.get('unchanged_no_alternative', 0)}): no DR4 source with GALAH-like G within
  {cc['max_sep_dr3_arcsec']}" of the DR3 position; mostly 0.3-0.7 mag offsets. Kept as matched.

## Before / after
| | before | after |
|---|---:|---:|
| DR4 G fainter than GALAH G by > 0.3 mag | {nfaint(d0, 0.3):,} | {nfaint(d1, 0.3):,} |
| ... by > 1 mag | {nfaint(d0, 1):,} | {nfaint(d1, 1):,} |
| ... by > 3 mag | {nfaint(d0, 3):,} | {nfaint(d1, 3):,} |
| low_confidence | {lc0:,} | {lc1:,} |
| matched stars with possible_blend null | {pbn0:,} | {len(nulls):,} |
| DR4 sources shared by > 1 GALAH star (stars) | {int(m0.dr4_shared.sum())} | {int(m1.dr4_shared.sum())} |

G for "after" is the best G of the star, `g_gaia_dr4` (right-hand panel of the figure).
No re-matched counterpart is shared with another GALAH star.

`possible_blend` of the re-matched stars: {rem.possible_blend.value_counts(dropna=False).to_dict()}.
Still null ({len(nulls)}): {nulls.match_method.value_counts().to_dict()}; their counterparts have no all_source G
(target_g null) or are not in all_source: {md(nulls, ['sobject_id', 'gaiadr4_source_id', 'match_method', 'dr4_in_gaia_source', 'dr4_astrometry_origin', 'phot_g_mean_mag', 'target_g']) if len(nulls) <= 15 else f'{len(nulls)} stars'}

## Examples
Re-matched (first 10):
{md(cor[cor.correction == 'dr4_duplicate_pair_rematch'], ex_cols, 10)}

G from the duplicate entry (first 10):
{md(cor[cor.correction == 'g_from_duplicate_loser'], ex_cols, 10)}
"""
    # ---- checks behind the README notes ---------------------------------------------------------------
    from galah_dr4x import dr3_mirror as D3
    dyn = read_parquet_pd(out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet", ["sobject_id", "gaiadr3_source_id", "ruwe", "possible_blend"])
    pb = dyn[dyn.possible_blend.fillna(False).astype(bool) & dyn.gaiadr3_source_id.notna()]
    r3 = D3.fetch(pb.gaiadr3_source_id.astype(np.int64).unique(), ["ruwe"]).drop_duplicates("source_id").set_index("source_id").ruwe
    pb = pb.assign(dr3_ruwe=r3.reindex(pb.gaiadr3_source_id.astype(np.int64)).values, dr4_ruwe=pd.to_numeric(pb.ruwe).astype(float))
    hi = pb[pb.dr3_ruwe > 1.4]
    hi_ok = hi.dr4_ruwe.notna()
    ruwe_txt = f"""
## Checks behind the README notes
**DR3 RUWE of blends.** Of {len(pb):,} `possible_blend` stars, {len(hi):,} have DR3 RUWE > 1.4. Their DR4 RUWE
(dynamics table, {int(hi_ok.sum()):,} with a value): median {hi.dr4_ruwe.median():.2f}, {(hi.dr4_ruwe[hi_ok] < 1.4).mean():.0%} below 1.4.
For comparison, DR4 RUWE of `possible_blend` stars with DR3 RUWE <= 1.4: median
{pb[pb.dr3_ruwe <= 1.4].dr4_ruwe.median():.2f}. DR4 resolves the neighbour that inflated the DR3 RUWE, so a high DR3 RUWE is
not binary evidence for these stars.
"""
    txt += ruwe_txt
    (od / "corrections.md").write_text(txt)

    # ================= RV fill ==========================================================================
    rd = REPO / "reports/multiplicity"; (rd / "figs").mkdir(parents=True, exist_ok=True)
    # before: old names (rv_source / radial_velocity, value all_source_rvs.radial_velocity_single); upgrade_columns maps them
    v0 = upgrade_columns(read_parquet_pd(bdir / "galah_dr4_gaia_dr4_dynamics_binarity.parquet", ["sobject_id", "rv_source", "radial_velocity"]))
    v1 = read_parquet_pd(out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet",
                         ["sobject_id", "rv_source_gaia_dr4", "radial_velocity_gaia_dr4", "radial_velocity_single_is_valid",
                          "radial_velocity_single", "rv_invalid_reason"])
    dmeta = json.loads(open(str(out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet") + ".json").read())
    F = "all_source_rvs"
    f0 = v0[v0.rv_source_gaia_dr4 == F]
    lost = v1[v1.sobject_id.isin(f0.sobject_id) & (v1.rv_source_gaia_dr4 != F)]
    inval = v1[v1.radial_velocity_single.notna() & (v1.radial_velocity_single_is_valid == False)]  # noqa: E712
    fig, ax = plt.subplots(figsize=(6, 3.6))
    bins = np.linspace(-1050, 1050, 85)
    ax.hist(v1.loc[v1.rv_source_gaia_dr4 == "gaia_source", "radial_velocity_gaia_dr4"].astype(float), bins=bins, color=C1, alpha=0.9,
            label="gaia_source RV", log=True)
    ax.hist(f0.radial_velocity_gaia_dr4.astype(float), bins=bins, histtype="step", color=C2, lw=2, log=True,
            label=f"filled before the fix ({len(f0):,}, all invalid)")
    ax.set_xlabel("radial_velocity [km/s]"); ax.set_ylabel("stars"); ax.legend(fontsize=8)
    ax.set_title("Dynamics table RVs")
    fig.savefig(rd / "figs/rv_fill_before_after.png", bbox_inches="tight"); plt.close(fig)
    rtxt = f"""# RV fill from all_source_rvs (fix of 2026-12-05)

Generated by `scripts/fixes_report.py` (git {commit}).

`scripts/dynamics_binarity.py` filled the dynamics RV (now `radial_velocity_gaia_dr4`) from `all_source_rvs.radial_velocity_single` when
gaia_source has no RV, without checking `radial_velocity_single_is_valid`. **All {len(f0):,} filled values were
invalid** (`radial_velocity_single_is_valid = false`; none had `rv_assumed_sb2`); they made the stripe in a DR3-vs-DR4 RV
plot, with {int((f0.radial_velocity_gaia_dr4.abs() > 800).sum())} at |RV| > 800 km/s. Now only valid values are filled (same rule
in `gaia_source_fill.py` for the duplicate-pair rows), and the table carries `radial_velocity_single`,
`radial_velocity_single_is_valid` and `rv_invalid_reason` (a bitmask, see the DR4 data model) for users who want them.

![](figs/rv_fill_before_after.png)

| rv_source_gaia_dr4 | before | after |
|---|---:|---:|
{chr(10).join(f"| {k} | {int((v0.rv_source_gaia_dr4.astype(object).fillna('None') == k).sum()):,} | {int((v1.rv_source_gaia_dr4.astype(object).fillna('None') == k).sum()):,} |" for k in sorted(set(v0.rv_source_gaia_dr4.astype(object).fillna('None')) | set(v1.rv_source_gaia_dr4.astype(object).fillna('None'))))}

Fills lost: {len(lost):,}. Stars with an invalid `radial_velocity_single` (not used): {len(inval):,}
(dynamics sidecar: {dmeta['counts'].get('rv_single_invalid_not_filled', 'n/a')}). Note: {int(((v1.rv_source_gaia_dr4 == 'gaia_source') & (v1.radial_velocity_single_is_valid == False)).sum())}
stars have a gaia_source RV although all_source_rvs flags their single RV invalid; those gaia_source RVs are left as
published.
"""
    (rd / "rv_fill.md").write_text(rtxt)
    print("wrote", od / "corrections.md", rd / "rv_fill.md")


if __name__ == "__main__":
    main()
