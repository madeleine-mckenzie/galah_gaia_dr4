"""Diagnostic plots of the GALAH DR4 x Gaia DR4 match against GALAH's own measurements.

Reads <galah interim>/validation_<tag>.parquet (validate_galah.py) and the match table of the same products, and writes
reports/validation/figs/<tag>_*.png. --g-only-from MATCH: only the G figure, from a match table (no dynamics needed).

  g        G(GALAH allstar, = Gaia DR3) vs G(DR4 counterpart, or its duplicate entry's); dG histogram
  rv       GALAH RV vs Gaia DR4 RV vs Gaia DR3 RV (allstar rv_gaia_dr3), and the residual-vs-residual diagram
  rvfill   RV(GALAH) - RV(DR4) by rv_source_gaia_dr4
  plx      DR3 (GALAH) vs DR4 parallax; |dplx|/sigma vs DR3 RUWE
  hrd      GALAH logg vs M_G from the DR4 parallax
  teff     GALAH Teff vs DR4 BP-RP
  fields   per-field median dG and fraction of |dG| > 0.3 (sobject_id // 1000)
  snr      SNR residual (vs field mates) vs dG
Usage (compute node): python scripts/validation_plots.py --tag before
"""
import argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from galah_dr4x.common import upgrade_columns, match_full_path, REPO, load_config, path, read_parquet_pd

import importlib.util
_spec = importlib.util.spec_from_file_location("xr", REPO / "scripts/xmatch_report.py")
xr = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(xr)
C1, C2, C3, GREY, TEXT2 = xr.C1, xr.C2, xr.C3, xr.GREY, xr.TEXT2


def one2one(ax, lo, hi):
    ax.plot([lo, hi], [lo, hi], color=GREY, lw=1, zorder=1)


def hl(ax, x, y, mask, color, label, s=7):
    ax.scatter(np.asarray(x)[mask], np.asarray(y)[mask], s=s, color=color, edgecolor="white", linewidth=0.3, label=f"{label} ({int(mask.sum()):,})", zorder=3)


def g_fig(fd, tag, d, d_before=None):
    """d needs galah_g, g_gaia_dr4, cat (str: '', 'rematch', 'loser')."""
    n = 3 if d_before is not None else 2
    fig, axs = plt.subplots(1, n, figsize=(4.3 * n, 4.1))
    ext = (4, 19, 4, 22)
    panels = ([(axs[0], d_before, "Before the fixes"), (axs[1], d, "After")] if d_before is not None else [(axs[0], d, tag)])
    for ax, x, title in panels:
        hb = xr.hexdens(ax, x.galah_g.values, x.g_gaia_dr4.values, 90, extent=ext)
        one2one(ax, 4, 19)
        too = (x.g_gaia_dr4 > 16) & (x.g_gaia_dr4 - x.galah_g > 1)
        hl(ax, x.galah_g, x.g_gaia_dr4, too.to_numpy(bool), C2, "DR4 G > 16 and > 1 mag fainter")
        ax.set_xlabel("G, GALAH DR4 allstar (Gaia DR3)"); ax.set_ylabel("G, Gaia DR4 counterpart"); ax.set_title(title)
        ax.legend(loc="upper left", fontsize=7.5)
    ax = axs[-1]
    bins = np.linspace(-6, 3, 181)
    for x, col, lab in ([(d_before, C2, "before"), (d, C1, "after")] if d_before is not None else [(d, C1, tag)]):
        ax.hist((x.galah_g - x.g_gaia_dr4).dropna().clip(-6, 3), bins=bins, histtype="step", lw=2, color=col, log=True, label=lab)
    ax.set_xlabel("G(GALAH) - G(DR4)"); ax.set_ylabel("stars"); ax.legend(); ax.set_title("Magnitude difference")
    fig.colorbar(hb, ax=axs[:n - 1], label="stars", shrink=0.85)
    fig.savefig(fd / f"{tag}_g.png", bbox_inches="tight"); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--products", default=None, help="for the match table (default: the validation sidecar's products)")
    ap.add_argument("--g-only-from", default=None, help="match table to plot G from (no validation file needed)")
    ap.add_argument("--g-before", default="data/interim/xmatch/prev_match_b951ac1/galah_dr4_gaia_dr4_match.parquet")
    a = ap.parse_args()
    gv = load_config("config/galah_validation.yaml"); gdir = path(gv["interim_dir"])
    fd = REPO / "reports/validation/figs"; fd.mkdir(parents=True, exist_ok=True)
    st = pd.read_parquet(gdir / "allstar.parquet", columns=["sobject_id", "phot_g_mean_mag"]).rename(columns={"phot_g_mean_mag": "galah_g"})

    def g_from_match(f):
        import pyarrow.parquet as pq
        if "g_gaia_dr4" in pq.read_schema(path(f)).names:
            m = read_parquet_pd(path(f), ["sobject_id", "g_gaia_dr4"])
        else:   # match tables from before 2026-12-05
            m = read_parquet_pd(path(f), ["sobject_id", "g_diff_galah_minus_dr4_any", "phot_g_mean_mag"])
            m["g_gaia_dr4"] = m.phot_g_mean_mag - pd.to_numeric(m.g_diff_galah_minus_dr4_any).astype(float)
        return m[["sobject_id", "g_gaia_dr4"]].merge(st, on="sobject_id")
    gb = g_from_match(a.g_before)
    if a.g_only_from:
        g_fig(fd, a.tag, g_from_match(a.g_only_from), gb)
        print("wrote", fd / f"{a.tag}_g.png"); return

    d = upgrade_columns(pd.read_parquet(gdir / f"validation_{a.tag}.parquet"))
    mt = read_parquet_pd(match_full_path(load_config()), ["sobject_id", "dr4_bp_rp"]) if a.products else None
    if mt is not None:
        d = d.merge(mt, on="sobject_id", how="left")
    d = d[d.gaiadr4_source_id.notna()].copy()
    d["galah_g"] = d.galah_phot_g_mean_mag
    if a.tag != "before":
        g_fig(fd, a.tag, d, gb)
    else:
        g_fig(fd, a.tag, d)

    # ---- RV: three-way --------------------------------------------------------------------------------------
    c = d[d.galah_rv_clean]
    lim = (-250, 250)
    fig, axs = plt.subplots(1, 4, figsize=(17, 4.2))
    for ax, x, y, xl, yl in [(axs[0], c.galah_rv, c.radial_velocity_gaia_dr4, "RV GALAH", "RV Gaia DR4"),
                             (axs[1], c.galah_rv, c.galah_rv_gaia_dr3, "RV GALAH", "RV Gaia DR3"),
                             (axs[2], c.galah_rv_gaia_dr3, c.radial_velocity_gaia_dr4, "RV Gaia DR3", "RV Gaia DR4")]:
        hb = xr.hexdens(ax, x.values.astype(float), y.values.astype(float), 100, extent=lim + lim)
        one2one(ax, *lim); ax.set_xlabel(f"{xl} [km/s]"); ax.set_ylabel(f"{yl} [km/s]")
    axs[0].set_title(f"GALAH (clean RV) vs DR4 ({c.drv.notna().sum():,})")
    axs[1].set_title("GALAH vs DR3"); axs[2].set_title("DR3 vs DR4")
    ax = axs[3]
    r4 = (c.galah_rv - c.radial_velocity_gaia_dr4).astype(float); r3 = (c.galah_rv - c.galah_rv_gaia_dr3).astype(float)
    sl = lambda v: np.sign(v) * np.log10(1 + np.abs(v))  # noqa: E731  symmetric log, km/s
    xr.hexdens(ax, sl(r3).values, sl(r4).values, 90, extent=(-3, 3, -3, 3))
    hl(ax, sl(r3), sl(r4), c.rv_dr4_odd.to_numpy(bool), C2, "GALAH = DR3, DR4 differs (not variable, no SB2)")
    hl(ax, sl(r3), sl(r4), (c.rv_three_way == "galah_differs").to_numpy(bool) & c.rv_bad.to_numpy(bool), C3, "DR3 = DR4, GALAH differs", s=4)
    ticks = [-300, -30, -3, 0, 3, 30, 300]
    ax.set_xticks(sl(np.array(ticks, float))); ax.set_xticklabels(ticks); ax.set_yticks(sl(np.array(ticks, float))); ax.set_yticklabels(ticks)
    ax.set_xlabel("RV GALAH - RV DR3 [km/s]"); ax.set_ylabel("RV GALAH - RV DR4 [km/s]"); ax.set_title("Which one is the odd one out?")
    ax.legend(fontsize=7, loc="upper left")
    fig.colorbar(hb, ax=axs[:3], label="stars", shrink=0.85)
    fig.savefig(fd / f"{a.tag}_rv.png", bbox_inches="tight"); plt.close(fig)

    # ---- RV fill ------------------------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    bins = np.linspace(-300, 300, 121)
    for src, col, kw in [("gaia_source", C1, dict(alpha=0.9)), ("all_source_rvs", C2, dict(histtype="step", lw=2)),
                         ("duplicate_entry", C3, dict(histtype="step", lw=2))]:
        x = d.loc[d.rv_source_gaia_dr4 == src, "drv"].dropna().astype(float)
        if len(x):
            ax.hist(x.clip(-300, 300), bins=bins, color=col, log=True, label=f"{src} ({len(x):,})", **kw)
    ax.set_xlabel("RV(GALAH) - RV(Gaia DR4) [km/s], clipped at +-300"); ax.set_ylabel("stars"); ax.legend(fontsize=7.5)
    ax.set_title(f"RV by source ({a.tag})")
    fig.savefig(fd / f"{a.tag}_rvfill.png", bbox_inches="tight"); plt.close(fig)

    # ---- parallax -----------------------------------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(9.6, 4.1))
    xr.hexdens(axs[0], d.galah_parallax.values.astype(float), d.parallax.values.astype(float), 100, extent=(-1, 10, -1, 10))
    one2one(axs[0], -1, 10); hl(axs[0], d.galah_parallax, d.parallax, d.plx_bad.to_numpy(bool), C2, "plx_bad")
    axs[0].set_xlabel("parallax, Gaia DR3 (GALAH allstar) [mas]"); axs[0].set_ylabel("parallax, Gaia DR4 [mas]"); axs[0].legend(fontsize=7.5)
    hb = xr.hexdens(axs[1], np.log10(d.galah_ruwe.astype(float).clip(0.7, 50)).values, np.log10(d.dplx_sigma.astype(float).clip(1e-2, 1e3)).values,
                    80, extent=(np.log10(0.7), np.log10(50), -2, 3))
    axs[1].axvline(np.log10(1.4), color=GREY, lw=1); axs[1].axhline(np.log10(gv["plx_bad_sigma"]), color=GREY, lw=1)
    axs[1].set_xlabel("log10 RUWE, Gaia DR3"); axs[1].set_ylabel("log10 |plx DR3 - plx DR4| / sigma")
    axs[1].set_title("Parallax disagreements follow DR3 RUWE")
    fig.colorbar(hb, ax=axs, label="stars", shrink=0.85)
    fig.savefig(fd / f"{a.tag}_plx.png", bbox_inches="tight"); plt.close(fig)

    # ---- logg vs M_G; Teff vs BP-RP ------------------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(9.6, 4.2))
    hb = xr.hexdens(axs[0], d.dr4_abs_g.values.astype(float), d.galah_logg.values.astype(float), 90, extent=(-4, 10, -0.5, 5.5))
    hl(axs[0], d.dr4_abs_g, d.galah_logg, d.hrd_bad.to_numpy(bool), C2, "giant/dwarf mismatch")
    hl(axs[0], d.dr4_abs_g, d.galah_logg, d.mismatch_candidate.to_numpy(bool), C3, "mismatch candidate", s=9)
    axs[0].invert_yaxis(); axs[0].set_xlabel("M_G from DR4 G and parallax (no extinction)"); axs[0].set_ylabel("log g, GALAH")
    axs[0].legend(fontsize=7, loc="lower left")
    if "dr4_bp_rp" in d:
        bp = pd.to_numeric(d.dr4_bp_rp).astype(float)
        xr.hexdens(axs[1], bp.values, d.galah_teff.values.astype(float), 90, extent=(-0.5, 4, 3000, 9000))
        hl(axs[1], bp, d.galah_teff, d.mismatch_candidate.to_numpy(bool), C3, "mismatch candidate", s=9)
        axs[1].set_xlabel("BP-RP, Gaia DR4 counterpart (no extinction; blends contaminate)"); axs[1].set_ylabel("Teff, GALAH [K]")
        axs[1].legend(fontsize=7)
    fig.colorbar(hb, ax=axs, label="stars", shrink=0.85)
    fig.savefig(fd / f"{a.tag}_hrd_teff.png", bbox_inches="tight"); plt.close(fig)

    # ---- per field --------------------------------------------------------------------------------------------
    dd = d.assign(field=d.sobject_id // 1000, dg=d.galah_g - d.g_gaia_dr4)
    f = dd.groupby("field").agg(n=("dg", "size"), med=("dg", "median"), out=("dg", lambda x: (x.abs() > 0.3).mean()))
    f = f[f.n >= 20]
    fig, ax = plt.subplots(figsize=(6.4, 4))
    ax.scatter(f.med, f.out, s=6, color=C1, alpha=0.6)
    odd = (f.med.abs() > 0.1) | (f.out > 0.05)
    ax.scatter(f.med[odd], f.out[odd], s=14, color=C2, label=f"odd fields ({int(odd.sum())} of {len(f):,})")
    ax.set_xlabel("field median G(GALAH) - G(DR4)"); ax.set_ylabel("fraction with |dG| > 0.3"); ax.set_yscale("symlog", linthresh=0.01)
    ax.legend(fontsize=8); ax.set_title("Fields (>= 20 matched stars)")
    fig.savefig(fd / f"{a.tag}_fields.png", bbox_inches="tight"); plt.close(fig)
    f[odd].sort_values("out", ascending=False).to_csv(REPO / f"reports/validation/{a.tag}_odd_fields.csv")

    # ---- SNR residual vs dG ----------------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(5.6, 4.1))
    hb = xr.hexdens(ax, dd.dg.values.astype(float), d.galah_snr_resid.values.astype(float), 90, extent=(-6, 2, -2.5, 1))
    ax.axhline(0, color=GREY, lw=1)
    hl(ax, dd.dg, d.galah_snr_resid, d.too_faint.to_numpy(bool), C2, "too faint for GALAH")
    ax.set_xlabel("G(GALAH) - G(DR4)"); ax.set_ylabel("SNR residual vs field mates [dex]")
    ax.set_title("Normal SNR + much fainter counterpart = wrong star"); ax.legend(fontsize=7.5, loc="lower left")
    fig.colorbar(hb, ax=ax, label="stars")
    fig.savefig(fd / f"{a.tag}_snr_dg.png", bbox_inches="tight"); plt.close(fig)
    print("wrote", sorted(p.name for p in fd.glob(f"{a.tag}_*.png")), "; odd fields:", int(odd.sum()))


if __name__ == "__main__":
    main()
