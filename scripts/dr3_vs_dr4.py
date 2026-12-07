"""Gaia DR3 vs Gaia DR4 (this crossmatch) for the GALAH stars: G, BP-RP, RUWE, parallax.

DR3 values: raw Gaia DR3 gaia_source of GALAH's DR3 id, from the KIPAC DR3 mirror (scripts/fetch_dr3_raw.py ->
<galah interim>/dr3_raw.parquet), not GALAH allstar: allstar's `parallax` is DR3 + ~0.04 mas (consistent with the
Lindegren et al. 2021 zero-point correction). The allstar-minus-raw-DR3 differences are reported too
(reports/validation/galah_vs_raw_dr3.csv). Spectra with id_bad (wrong GALAH DR3 id) are left out.
DR4 values: the dynamics table's best values `g_gaia_dr4`, `bp_rp_gaia_dr4` (brighter entry of a DR4 duplicate pair),
`ruwe`, `parallax`(`_error`) (ESA raw; from the NSS solution for the known-issue stars, see `astrometry_source`). Also
reported: corrected DR4 (`parallax_corrected`) minus GALAH allstar's corrected DR3 parallax.
One row per GALAH spectrum, matched stars only. Writes reports/validation/figs/04_dr3_vs_dr4.png and
reports/validation/dr3_vs_dr4.csv (the numbers quoted in reports/validation/README.md).
Usage (compute node): python scripts/dr3_vs_dr4.py [--products data/output]
"""
import argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from galah_dr4x.common import prod, REPO, load_config, path, read_parquet_pd

import importlib.util
_spec = importlib.util.spec_from_file_location("xr", REPO / "scripts/xmatch_report.py")
xr = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(xr)
C1, C2, GREY, TEXT2 = xr.C1, xr.C2, xr.GREY, xr.TEXT2

# quantity: (DR3 column in allstar, DR4 column in dynamics, axis label, plot range, difference range, "far" threshold)
Q = {"G": ("phot_g_mean_mag", "g_gaia_dr4", "G [mag]", (3, 19), (-1, 1), 0.1),
     "BP-RP": ("bp_rp", "bp_rp_gaia_dr4", "BP-RP [mag]", (-0.5, 3.5), (-0.5, 0.5), 0.1),
     "RUWE": ("ruwe", "ruwe", "RUWE", (0.6, 50), None, None),
     "parallax": ("parallax", "parallax", "parallax [mas]", (-1, 12), (-2, 2), None)}


def robust_sigma(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--products", default="data/output"); a = ap.parse_args()
    gv = load_config("config/galah_validation.yaml"); P = path(a.products)
    gi = path(gv["interim_dir"])
    raw = read_parquet_pd(gi / "dr3_raw.parquet").drop(columns=["astrometric_params_solved"])
    raw = raw.rename(columns={c: f"dr3_{c}" for c in raw.columns if c != "gaiadr3_source_id"})
    st = pd.read_parquet(gi / "allstar.parquet", columns=["sobject_id", "phot_g_mean_mag", "bp_rp", "ruwe", "parallax"])
    st = st.rename(columns={c: f"galah_{c}" for c in st.columns if c != "sobject_id"})
    mt = read_parquet_pd(P / prod("match.parquet"), ["sobject_id", "gaiadr3_source_id", "id_bad"])
    dy = read_parquet_pd(P / prod("dynamics_binarity.parquet"),
                         ["sobject_id", "gaiadr4_source_id", "g_gaia_dr4", "bp_rp_gaia_dr4", "ruwe", "parallax", "parallax_error",
                          "photometry_source_gaia_dr4", "astrometry_source", "parallax_corrected"])
    d = dy[dy.gaiadr4_source_id.notna()].merge(mt, on="sobject_id", validate="one_to_one")
    d = d[~d.id_bad.fillna(False).astype(bool)].merge(st, on="sobject_id", validate="one_to_one")
    d = d.merge(raw, on="gaiadr3_source_id", how="left", validate="many_to_one")
    f = lambda c: d[c].to_numpy(float)
    # GALAH allstar vs raw DR3 (what GALAH quotes as its Gaia DR3 values)
    gr = []
    for c in ["phot_g_mean_mag", "bp_rp", "ruwe", "parallax"]:
        dd = f(f"galah_{c}") - f(f"dr3_{c}"); ok = np.isfinite(dd)
        gr.append({"column": c, "stars": int(ok.sum()), "identical": int((np.abs(dd[ok]) < 1e-4).sum()),
                   "median allstar - raw DR3": np.median(dd[ok]), "5th pct": np.percentile(dd[ok], 5),
                   "95th pct": np.percentile(dd[ok], 95)})
    pd.DataFrame(gr).to_csv(REPO / "reports/validation/galah_vs_raw_dr3.csv", index=False)
    print(pd.DataFrame(gr).to_string())
    clean3 = f("dr3_ruwe") < 1.4

    rows = []
    for q, (c3, c4, *_r, far) in Q.items():
        x3, x4 = f(f"dr3_{c3}"), f(c4)
        both = np.isfinite(x3) & np.isfinite(x4)
        diff = (x4 - x3)[both]
        r = {"quantity": q, "matched stars (id_bad excluded)": len(d), "with DR3 value": int(np.isfinite(x3).sum()),
             "with DR4 value": int(np.isfinite(x4).sum()), "with both": int(both.sum()),
             "median DR4-DR3": np.median(diff), "robust sigma": robust_sigma(diff),
             "median DR4-DR3 (DR3 RUWE<1.4)": np.median((x4 - x3)[both & clean3]),
             "robust sigma (DR3 RUWE<1.4)": robust_sigma((x4 - x3)[both & clean3])}
        if far is not None:
            r[f"|DR4-DR3| > {far}"] = int((np.abs(diff) > far).sum())
        if q == "RUWE":
            r["DR3 RUWE > 1.4"] = int((x3 > 1.4).sum()); r["DR4 RUWE > 1.4"] = int((x4 > 1.4).sum())
            r["DR4 RUWE null"] = int(np.isnan(x4).sum())
            r["median DR4/DR3"] = np.median((x4 / x3)[both])
        if q == "parallax":
            s = np.hypot(f("dr3_parallax_error"), f("parallax_error"))
            z = np.abs(x4 - x3) / s
            ok = both & np.isfinite(z)
            r["|d|/sigma > 5"] = int((z[ok] > 5).sum())
            r["|d|/sigma > 5 (DR3 RUWE<1.4)"] = int((z[ok & clean3] > 5).sum())
            r["median sigma DR4/DR3"] = np.median((f("parallax_error") / f("dr3_parallax_error"))[both])
            cc = f("parallax_corrected") - f("galah_parallax"); okc = np.isfinite(cc)
            r["median corrected DR4 - corrected DR3 (GALAH allstar)"] = np.median(cc[okc])
            r["same, DR3 RUWE<1.4"] = np.median(cc[okc & clean3])
        rows.append(r)
    tab = pd.DataFrame(rows)
    out = REPO / "reports/validation"; tab.to_csv(out / "dr3_vs_dr4.csv", index=False)

    fig, axs = plt.subplots(2, 4, figsize=(17, 8.2), gridspec_kw=dict(height_ratios=[1.25, 1]))
    for j, (q, (c3, c4, lab, rng, drng, far)) in enumerate(Q.items()):
        x3, x4 = f(f"dr3_{c3}"), f(c4)
        ax = axs[0, j]
        if q == "RUWE":
            hb = xr.hexdens(ax, x3, x4, 80, extent=(np.log10(rng[0]), np.log10(rng[1]), np.log10(rng[0]), np.log10(rng[1])),
                            xscale="log", yscale="log")
            ax.axvline(1.4, color=GREY, lw=1, ls="--"); ax.axhline(1.4, color=GREY, lw=1, ls="--")
        else:
            hb = xr.hexdens(ax, x3, x4, 90, extent=(*rng, *rng))
        ax.plot(rng, rng, color=GREY, lw=1, zorder=1)
        ax.set_xlim(rng); ax.set_ylim(rng)
        ax.set_xlabel(f"{lab}, Gaia DR3 (raw gaia_source)"); ax.set_ylabel(f"{lab}, Gaia DR4 (this match)")
        r = tab.set_index("quantity").loc[q]
        ax.set_title(f"{q}: {int(r['with both']):,} stars with both", fontsize=10)
        fig.colorbar(hb, ax=ax, shrink=0.8, label="stars" if j == 3 else None)
        ax = axs[1, j]
        both = np.isfinite(x3) & np.isfinite(x4)
        if q == "RUWE":
            v = np.log10((x4 / x3)[both]); bins = np.linspace(-1, 1.5, 151); xl = "log10 RUWE(DR4) / RUWE(DR3)"
        elif q == "parallax":
            s = np.hypot(f("dr3_parallax_error"), f("parallax_error"))
            v = ((x4 - x3) / s)[both]; bins = np.linspace(-15, 15, 151); xl = "(parallax DR4 - DR3) / combined sigma"
        else:
            v = (x4 - x3)[both]; bins = np.linspace(*drng, 161); xl = f"{q}(DR4) - {q}(DR3) [mag]"
        lo, hi = bins[0], bins[-1]
        ax.hist(np.clip(v, lo, hi), bins=bins, histtype="step", lw=1.6, color=C1, log=True, label="all")
        cb = both & clean3
        vc = v[cb[both]]
        ax.hist(np.clip(vc, lo, hi), bins=bins, histtype="step", lw=1.6, color=C2, log=True, label="DR3 RUWE < 1.4")
        ax.axvline(0, color=GREY, lw=1)
        ax.set_xlabel(xl); ax.set_ylabel("stars"); ax.legend(fontsize=8, loc="upper right")
        ax.text(0.02, 0.97, f"median {np.median(v):+.3g}\nrobust sigma {robust_sigma(v):.3g}", transform=ax.transAxes,
                va="top", fontsize=8, color=TEXT2)
    fig.suptitle("Gaia DR3 (raw gaia_source of GALAH's DR3 id) vs Gaia DR4 (this crossmatch). Bottom: differences outside the axis range are piled in the edge bins",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "figs/04_dr3_vs_dr4.png", dpi=110, bbox_inches="tight"); plt.close(fig)
    print(tab.T.to_string())


if __name__ == "__main__":
    main()
