"""Step 3d: validation plots and a markdown report for the GALAH DR4 -> Gaia DR4 crossmatch.

Reads the match table, the candidate table and the input flags; writes reports/xmatch/README.md and
reports/xmatch/figs/*.png (small, committed). Numbers in the report are computed here, not typed.
Usage: python scripts/xmatch_report.py
"""
import argparse, json, pathlib
import numpy as np, pandas as pd, pyarrow.parquet as pq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, LogNorm
from galah_dr4x import dr3_mirror as D3
from galah_dr4x.common import match_full_path, REPO, load_config, path, git_state

# reference palette (dataviz skill): categorical slots 1-3 (validated all-pairs), blue sequential ramp
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
GREY, TEXT, TEXT2, GRID = "#b0b0b0", "#191919", "#666666", "#e6e6e6"
SEQ = ListedColormap(["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
                      "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"])
plt.rcParams.update({
    "figure.dpi": 130, "savefig.dpi": 130, "font.size": 9, "axes.edgecolor": "#c8c8c8",
    "axes.linewidth": 0.6, "axes.labelcolor": TEXT, "xtick.color": TEXT2, "ytick.color": TEXT2,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": TEXT, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True, "lines.linewidth": 2,
    "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
})


def running(x, y, bins):
    idx = np.digitize(x, bins)
    c = 0.5 * (bins[1:] + bins[:-1])
    q = np.full((3, len(c)), np.nan); n = np.zeros(len(c), int)
    for i in range(1, len(bins)):
        v = y[idx == i]; v = v[np.isfinite(v)]; n[i - 1] = len(v)
        if len(v) >= 20:
            q[:, i - 1] = np.percentile(v, [16, 50, 84])
    return c, q, n


def save(fig, figdir, name):
    fig.tight_layout()
    fig.savefig(figdir / name, bbox_inches="tight")
    plt.close(fig)
    return f"figs/{name}"


def hexdens(ax, x, y, gridsize, extent=None, xscale="linear", yscale="linear"):
    m = np.isfinite(x) & np.isfinite(y)
    hb = ax.hexbin(x[m], y[m], gridsize=gridsize, cmap=SEQ, norm=LogNorm(), mincnt=1, extent=extent,
                   xscale=xscale, yscale=yscale, linewidths=0)
    return hb


def sky(ax, ra, dec, **kw):
    lon = -np.radians(((np.asarray(ra) + 180) % 360) - 180)  # RA increases to the left
    ax.scatter(lon, np.radians(dec), **kw)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    ap.add_argument("--outdir", default=None, help="default <reports_dir>/xmatch")
    a = ap.parse_args()
    cfg = load_config(a.config)
    od = REPO / (a.outdir or f"{cfg.get('reports_dir', 'reports')}/xmatch"); figdir = od / "figs"; figdir.mkdir(parents=True, exist_ok=True)
    mf = match_full_path(cfg)  # every column, internal names (the published table renames/drops some)
    m = pd.read_parquet(mf)  # written from pandas: Int64 ids restored from pandas metadata
    assert str(m.gaiadr4_source_id.dtype) == "Int64" and str(m.gaiadr3_source_id.dtype) == "Int64"
    meta = json.loads(pathlib.Path(str(mf) + ".json").read_text())
    c = pd.read_parquet(path(cfg["interim_dir"]) / "candidates.parquet")
    prep = json.loads((path(cfg["interim_dir"]) / "galah_input.parquet.json").read_text())
    pos_c_f = path(cfg["interim_dir"]) / "position_candidates.parquet"
    posc = pd.read_parquet(pos_c_f) if pos_c_f.exists() else pd.DataFrame()

    N = len(m)
    viaid = m.match_method == "dr3_neighbourhood"
    best = c[c["rank"] == 1]
    best_used = best[best.use_id]
    figs = {}

    # 1. units of angular_distance: compare with our own DR3-DR4 separation for a random sample, using
    #    true DR3 positions (J2016.0, DR3 mirror) and DR4 positions moved to J2016.0 with DR4 pm.
    #    (The GALAH-file ra/dec cannot be used: they are ~2MASS positions, epoch ~2000.)
    # all id matches in 40 random DR3 files (random sky patches): same randomness, far fewer file reads
    rng = np.random.default_rng(1)
    fof = np.array([f.name for f in D3.file_of(best_used.dr3_source_id.values)])
    pick_files = rng.choice(np.unique(fof), size=min(40, len(np.unique(fof))), replace=False)
    samp = best_used[np.isin(fof, pick_files)]
    d3 = D3.fetch(samp.dr3_source_id.values, ["ra", "dec"]).rename(columns={"source_id": "dr3_source_id", "ra": "dr3_ra", "dec": "dr3_dec"})
    samp = samp.merge(d3, on="dr3_source_id", how="inner", validate="many_to_one")
    dt = 2016.0 - cfg["position_match"]["dr4_epoch"]
    pmra = np.nan_to_num(samp.dr4_pmra.values); pmde = np.nan_to_num(samp.dr4_pmdec.values)
    de16 = samp.dr4_dec.values + pmde * dt / 3.6e6
    ra16 = samp.dr4_ra.values + pmra * dt / 3.6e6 / np.cos(np.radians(samp.dr4_dec.values))
    dra = ((samp.dr3_ra.values - ra16 + 180) % 360 - 180) * np.cos(np.radians(de16)) * 3.6e6
    y = np.hypot(dra, (samp.dr3_dec.values - de16) * 3.6e6)
    x = samp.angular_distance.astype(float).values
    fig, ax = plt.subplots(figsize=(5, 4.3))
    ok = (x > 0) & (y > 0)
    hb = hexdens(ax, x[ok], y[ok], 60, xscale="log", yscale="log")
    lo, hi = np.percentile(np.r_[x[ok], y[ok]], [0.1, 99.9])
    ax.plot([lo, hi], [lo, hi], color=C2, lw=1.2, label="1:1")
    ax.set_xlabel("Dr3Neighbourhood angular_distance (raw value)")
    ax.set_ylabel("DR3 (J2016.0) vs DR4 moved to J2016.0 [mas]")
    ax.set_title(f"Units check ({ok.sum():,} id matches in 40 random DR3 files)")
    ax.legend(loc="upper left"); fig.colorbar(hb, ax=ax, label="stars")
    figs["units"] = save(fig, figdir, "01_units_check.png")
    ratio = np.median(y[ok] / x[ok])
    ratio_pct = np.percentile(y[ok] / x[ok], [16, 84])

    # 2. best-match distance distribution --------------------------------------------------------
    fig, ax = plt.subplots(figsize=(6, 3.6))
    bins = np.logspace(-3, np.log10(3000), 90)
    for sel, col, lab in [(best_used.probable_match, C1, "best is probable_match"),
                          (~best_used.probable_match, C2, "best is not probable_match")]:
        v = best_used.angular_distance[sel].astype(float)
        ax.hist(v.clip(1e-3), bins=bins, histtype="step", color=col, lw=1.6, label=f"{lab} (n={sel.sum():,})")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("angular_distance of chosen DR4 counterpart [mas]"); ax.set_ylabel("stars")
    ax.set_title("Distance between DR3 source and chosen DR4 counterpart"); ax.legend()
    figs["dist"] = save(fig, figdir, "02_match_distance.png")

    # 3. distance and magnitude difference against G -----------------------------------------------
    g = m.loc[viaid, "phot_g_mean_mag"].values
    gb = np.arange(2, 20.01, 0.5)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharex=True)
    d = m.loc[viaid, "match_angular_distance_mas"].astype(float).values
    hb0 = hexdens(axs[0], g, np.log10(np.clip(d, 1e-3, None)), (70, 50))
    fig.colorbar(hb0, ax=axs[0], label="stars")
    cc, q, _ = running(g, np.log10(np.clip(d, 1e-3, None)), gb)
    axs[0].plot(cc, q[1], color=C2, label="median"); axs[0].plot(cc, q[0], color=C2, lw=1, alpha=.6, label="16th / 84th pct")
    axs[0].plot(cc, q[2], color=C2, lw=1, alpha=.6)
    axs[0].set_ylabel("log10 angular_distance [mas]"); axs[0].set_xlabel("GALAH-supplied G (DR3) [mag]")
    axs[0].set_title("Match distance vs G"); axs[0].legend(loc="upper left")
    dg = m.loc[viaid, "g_diff_galah_minus_dr4"].values
    hb = hexdens(axs[1], g, np.clip(dg, -1, 1), (70, 60))
    cc, q, _ = running(g, dg, gb)
    axs[1].plot(cc, q[1], color=C2); axs[1].plot(cc, q[0], color=C2, lw=1, alpha=.6); axs[1].plot(cc, q[2], color=C2, lw=1, alpha=.6)
    axs[1].axhline(0, color=TEXT2, lw=0.6)
    axs[1].set_ylabel("G(DR3, from GALAH file) - G(DR4) [mag], clipped to ±1")
    axs[1].set_xlabel("GALAH-supplied G (DR3) [mag]"); axs[1].set_title("Magnitude difference vs G")
    fig.colorbar(hb, ax=axs[1], label="stars")  # one colour bar per panel: the two log scales differ
    figs["vsg"] = save(fig, figdir, "03_distance_and_dg_vs_G.png")

    # 4. magnitude difference vs colour -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(5.5, 4))
    col = m.loc[viaid, "bp_rp"].values
    hb = hexdens(ax, col, np.clip(dg, -0.5, 0.5), (70, 60), extent=(-0.5, 4, -0.5, 0.5))
    cc, q, _ = running(col, dg, np.arange(-0.5, 4.01, 0.2))
    ax.plot(cc, q[1], color=C2, label="median"); ax.plot(cc, q[0], color=C2, lw=1, alpha=.6, label="16th / 84th pct"); ax.plot(cc, q[2], color=C2, lw=1, alpha=.6)
    ax.axhline(0, color=TEXT2, lw=0.6)
    ax.set_xlabel("BP-RP (DR3, from GALAH file) [mag]"); ax.set_ylabel("G(DR3) - G(DR4) [mag], clipped to ±0.5")
    ax.set_title("Magnitude difference vs colour"); ax.legend(loc="upper left"); fig.colorbar(hb, ax=ax, label="stars")
    figs["vscol"] = save(fig, figdir, "04_dg_vs_colour.png")

    # 5. number of candidates, and how separated the runner-up is ----------------------------------
    nc = m.loc[m.use_id, "n_candidates"].value_counts().sort_index()
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    axs[0].bar(nc.index.astype(str), nc.values, color=C1, width=0.6)
    axs[0].set_yscale("log"); axs[0].set_xlabel("DR4 candidates per GALAH star (Dr3Neighbourhood)"); axs[0].set_ylabel("stars")
    axs[0].set_title("Candidates per star")
    for xi, v in zip(range(len(nc)), nc.values):
        axs[0].annotate(f"{v:,}", (xi, v), ha="center", va="bottom", fontsize=7, color=TEXT2)
    multi = c[(c.n_candidates > 1) & c.use_id]
    r1 = multi[multi["rank"] == 1].set_index("sobject_id")
    r2 = multi[multi["rank"] == 2].set_index("sobject_id")
    r2 = r2[["angular_distance", "magnitude_difference", "probable_match"]].add_suffix("_2")
    j = r1[["angular_distance", "magnitude_difference"]].join(r2, how="inner")
    for sel, colr, lab in [(~j.probable_match_2, C1, "runner-up not probable_match"),
                           (j.probable_match_2, C2, "runner-up also probable_match")]:
        axs[1].scatter(j.angular_distance[sel].clip(1e-3), j.angular_distance_2[sel], s=9, color=colr,
                       edgecolors="white", linewidths=0.4, label=f"{lab} (n={sel.sum():,})")
    axs[1].set_xscale("log"); axs[1].set_yscale("log")
    axs[1].set_xlabel("distance of chosen candidate [mas]"); axs[1].set_ylabel("distance of runner-up [mas]")
    axs[1].set_title("Stars with more than one candidate"); axs[1].legend(loc="lower right")
    figs["ncand"] = save(fig, figdir, "05_candidates.png")

    # 6. same-id and probable fractions vs G ----------------------------------------------------------
    fig, ax = plt.subplots(figsize=(6, 3.6))
    gg = m.loc[viaid, "phot_g_mean_mag"].values
    same = m.loc[viaid, "same_id_as_dr3"].fillna(False).values.astype(float)
    nmc = (m.loc[viaid, "n_candidates"] > 1).values.astype(float)
    for yv, colr, lab in [(same, C1, "DR4 id = DR3 id"), (nmc, C2, "more than one candidate")]:
        cc, q, n = running(gg, yv, gb)
        mean = np.array([yv[(np.digitize(gg, gb) == i)].mean() if n[i - 1] >= 20 else np.nan for i in range(1, len(gb))])
        ax.plot(cc, mean, color=colr, label=lab, marker="o", ms=3)
    ax.set_ylim(0, 1); ax.set_xlabel("GALAH-supplied G (DR3) [mag]"); ax.set_ylabel("fraction of id-matched stars")
    ax.set_title("Id continuity and ambiguity vs G"); ax.legend(loc="center left")
    figs["frac"] = save(fig, figdir, "06_fractions_vs_G.png")

    # 7. sky maps: everything in grey, special groups in colour (<=3 colours per panel) -------------
    rng = np.random.default_rng(1)
    bg = rng.choice(N, size=min(N, 150_000), replace=False)
    fig = plt.figure(figsize=(11, 4.2))
    groups = [
        ("Input problems", [(m.position_bad, C1, "position unusable (ids used)"),
                            (m.id_bad, C2, "DR3 id unusable"),
                            (~m.has_dr3_id, C3, "no DR3 id")]),
        ("Outcomes needing a look", [(m.match_method == "none", C2, "unmatched"),
                                     (m.match_method == "position", C3, "matched by position"),
                                     (m.dr4_shared, C1, "DR4 source shared by >1 GALAH star")]),
    ]
    for k, (title, gs) in enumerate(groups):
        ax = fig.add_subplot(1, 2, k + 1, projection="mollweide")
        sky(ax, m.ra.values[bg], m.dec.values[bg], s=0.3, color=GREY, alpha=0.25, rasterized=True, label="all GALAH (sample)")
        for sel, colr, lab in gs:
            sel = sel.fillna(False).values if hasattr(sel, "fillna") else sel
            sky(ax, m.ra.values[sel], m.dec.values[sel], s=10, color=colr, edgecolors="white", linewidths=0.3,
                label=f"{lab} ({int(sel.sum()):,})")
        ax.set_xticklabels([]); ax.set_title(title, pad=10)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.32), ncol=2, fontsize=7, markerscale=1.5)
    figs["sky"] = save(fig, figdir, "07_sky.png")

    # 8. RUWE availability by astrometry origin ------------------------------------------------------
    ao = m.loc[m.gaiadr4_source_id.notna()].groupby(m.dr4_astrometry_origin.fillna("(none)"))
    tab = pd.DataFrame({"stars": ao.size(), "with_ruwe": ao.dr4_ruwe.apply(lambda s: np.isfinite(s.astype(float)).sum())}).sort_values("stars")
    fig, ax = plt.subplots(figsize=(6.5, 0.45 * len(tab) + 1.2))
    yy = np.arange(len(tab))
    ax.barh(yy, tab.stars, color=GREY, height=0.6, label="matched stars")
    ax.barh(yy, tab.with_ruwe, color=C1, height=0.6, label="... with a RUWE value")
    ax.set_yticks(yy, tab.index); ax.set_xscale("log"); ax.set_xlabel("stars")
    ax.set_title("DR4 astrometry origin of matched stars"); ax.legend(loc="lower right")
    for yi, (s_, r_) in enumerate(zip(tab.stars, tab.with_ruwe)):
        ax.annotate(f"{s_:,} ({r_:,} with RUWE)", (s_, yi), xytext=(4, 0), textcoords="offset points", va="center", fontsize=7, color=TEXT2)
    figs["origin"] = save(fig, figdir, "08_astrometry_origin.png")

    # ---- tables ------------------------------------------------------------------------------------
    def md(df, cols, n=None, fmt=None):
        d = df[cols] if n is None else df[cols].head(n)
        return d.to_markdown(index=False, floatfmt=fmt or ".3f")

    shared = m[m.dr4_shared].sort_values(["gaiadr4_source_id", "sobject_id"])
    posm = m[m.match_method == "position"]
    unm = m[m.match_method == "none"]
    worst = m[viaid].assign(adg=lambda d: d.g_diff_galah_minus_dr4.abs()).sort_values("adg", ascending=False)
    k = meta["counts"]
    q = lambda v: np.nanpercentile(v, [50, 90, 99, 99.9])  # noqa: E731
    dq = q(m.loc[viaid, "match_angular_distance_mas"].astype(float))
    gq = q(m.loc[viaid, "g_diff_galah_minus_dr4"].abs())

    rep = f"""# GALAH DR4 x Gaia DR4 crossmatch report

Generated by `scripts/xmatch_report.py` from `{mf.name}` (written {meta['written_utc']}, git
{meta['git']['commit'][:7] or 'unknown'}{' + uncommitted changes' if meta['git']['dirty'] else ''}). Report git: {git_state()['commit'][:7]}.
All numbers below are computed by the script.

## Summary

| | stars | fraction |
|---|---:|---:|
| GALAH input rows | {N:,} | |
| matched | {k['matched']:,} | {k['matched']/N:.5f} |
| ... through Dr3Neighbourhood (DR3 id) | {k['matched_dr3_neighbourhood']:,} | {k['matched_dr3_neighbourhood']/N:.5f} |
| ... by position (fallback) | {k['matched_position']:,} | {k['matched_position']/N:.6f} |
| unmatched | {k['unmatched']:,} | {k['unmatched']/N:.6f} |
| DR4 id equal to DR3 id | {k['same_id_as_dr3']:,} | {k['same_id_as_dr3']/N:.4f} |
| chosen counterpart not flagged probable_match by ESA | {k['best_not_probable_match']:,} | |
| low_confidence (not probable_match, large ΔG or distance) | {k.get('low_confidence', 'n/a'):,} | |
| chosen counterpart is not the nearest candidate | {k['best_differs_from_nearest']:,} | |
| DR4 counterpart not in gaia_source (all-source only) | {k['dr4_not_in_gaia_source']:,} | |
| stars whose DR4 counterpart is shared with another GALAH star | {k['dr4_shared_stars']:,} ({k['dr4_shared_sources']:,} DR4 sources) | |

Unmatched by reason: {', '.join(f'`{r}`: {n}' for r, n in k['unmatched_by_reason'].items()) or 'none'}.

Id-matched stars: match distance median {dq[0]:.3g} mas, 90th pct {dq[1]:.3g}, 99th {dq[2]:.3g}, 99.9th {dq[3]:.3g}.
|G(DR3) - G(DR4)|: median {gq[0]:.3f} mag, 90th pct {gq[1]:.3f}, 99th {gq[2]:.3f}, 99.9th {gq[3]:.3f}.

## Method

1. **Input checks** (`scripts/xmatch_prep.py`, `docs/galah_input_checks.md`). Counts: {json.dumps(prep['counts'])}.
2. **Id match.** Every Dr3Neighbourhood row whose `dr3_source_id` is a GALAH DR3 id was read (full scan of the
   table, all {len(list((path(cfg['interim_dir']) / 'regions').glob('part_*.parquet')))} slices), and each DR4 candidate's
   gaia_source row fetched (all_source_* for candidates not in gaia_source). Best candidate, in order:
   {', '.join(cfg['best_candidate_order'])}. All candidates are kept in `candidates.parquet`.
3. **Position fallback** for stars with a usable position but no usable id or no candidate: nearest
   all_source_astrometry source within {cfg['position_match']['radius_arcsec']}" after moving DR4 positions from
   J{cfg['position_match']['dr4_epoch']} to J{cfg['position_match']['galah_epoch']} with DR4 proper motions.
4. **Shared counterparts** are flagged (`dr4_shared`, `dr4_n_galah`), never dropped.

## Validation

### Units of `angular_distance`
![]({figs['units']})

Our separation uses the true DR3 positions (J2016.0, from the DR3 mirror) for all id matches in 40
randomly chosen DR3 HEALPix files and the DR4 positions moved to J2016.0 with DR4 proper motions. Median ratio (ours in mas /
raw value): **{ratio:.3f}** (16th-84th pct {ratio_pct[0]:.2f}-{ratio_pct[1]:.2f}). A ratio near 1 confirms the
column is in milliarcseconds. Some scatter is expected: Dr3Neighbourhood may propagate with DR3 rather
than DR4 proper motions.

### Match distance
![]({figs['dist']})

### Distance and magnitude difference against G
![]({figs['vsg']})

The magnitude difference compares G from the GALAH file (DR3) with DR4 G; a shift or trend with G would
indicate a calibration change between releases rather than mismatches. Isolated large differences are the
mismatch candidates listed below.

![]({figs['vscol']})

### Candidates per star
![]({figs['ncand']})

### Id continuity and ambiguity against G
![]({figs['frac']})

### Sky distribution
![]({figs['sky']})

### DR4 astrometry origin and RUWE
![]({figs['origin']})

Stars whose DR4 astrometry comes from a non-single-star solution have no RUWE in gaia_source: do not use
`ruwe` alone as a binarity or quality cut for this sample.

## Lists

### Matched by position ({len(posm)})
Counts: {k.get('position_with_duplicate_loser', 'n/a')} have a DR4 duplication loser at the same position
(quality_flag bit 3), {k.get('position_chosen_is_duplicate_loser', 'n/a')} matched a loser because no preferred entry was
within the radius, {k.get('position_low_confidence', 'n/a')} are low_confidence (|ΔG| > {cfg['position_match']['max_abs_g_diff']} using the
match's G, or its duplicate's G when the match has none).

{md(posm, ['sobject_id', 'gaiadr3_source_id', 'id_bad', 'gaiadr4_source_id', 'dr4_in_gaia_source', 'dr4_duplicate_loser_source_id', 'match_sep_arcsec', 'pos_n_within_radius', 'phot_g_mean_mag', 'dr4_phot_g_mean_mag', 'dr4_duplicate_loser_phot_g_mean_mag', 'low_confidence']) if len(posm) else 'none'}

### Unmatched ({len(unm)})
{md(unm, ['sobject_id', 'tmass_id', 'gaiadr3_source_id', 'unmatched_reason', 'pos_nearest_arcsec', 'phot_g_mean_mag']) if len(unm) else 'none'}

### DR4 sources shared by more than one GALAH star ({k['dr4_shared_sources']} sources, {len(shared)} stars; first 40 rows)
{md(shared, ['gaiadr4_source_id', 'sobject_id', 'tmass_id', 'match_method', 'match_angular_distance_mas', 'phot_g_mean_mag', 'g_diff_galah_minus_dr4'], 40) if len(shared) else 'none'}

### Largest |G(DR3) - G(DR4)| among id matches (top 25)
{md(worst, ['sobject_id', 'gaiadr3_source_id', 'gaiadr4_source_id', 'n_candidates', 'match_angular_distance_mas', 'phot_g_mean_mag', 'dr4_phot_g_mean_mag', 'g_diff_galah_minus_dr4', 'dr4_astrometry_origin'], 25)}

## Files
- `{cfg['output_dir']}/{cfg['product_prefix']}_match.parquet` / `.fits`: one row per GALAH star (+ `.json` sidecars).
- `{cfg['interim_dir']}/candidates.parquet`: every (star, candidate) pair with ranks.
- `{cfg['interim_dir']}/position_candidates.parquet`: sources near the position-matched stars.
"""
    (od / "README.md").write_text(rep)
    (od / "counts.json").write_text(json.dumps({"counts": k, "angular_distance_ratio": float(ratio),
                                                "distance_pct_mas": dq.tolist(), "abs_dg_pct": gq.tolist()}, indent=1, default=str))
    print(f"wrote {od/'README.md'} and {len(figs)} figures")


if __name__ == "__main__":
    main()
