"""Why does the GALAH RV disagree with both Gaia DR3 and DR4 (which agree) for ~1% of clean GALAH RVs?
Hypotheses: (a) GALAH's DR3 id is a different star (both Gaia RVs then belong to it); (b) single-epoch binaries;
(c) GALAH-side RV problems. Compared with a random control of stars where all three RVs agree.
Also: per-visit SNR of the stars whose old counterpart was too faint (is the SNR normal on every visit?).

Tests for (a): DR3 position moved to J2000 (DR3 pm) vs the position in the 2MASS designation; 2MASS Ks (GALAH's star) vs
Gaia G / BP-RP (the DR3 id's star): residual of G - Ks from the median relation in BP-RP bins.
Usage (compute node): python scripts/explore/explore_galah_rv_differs.py [--tag before]
"""
import argparse, re
import numpy as np, pandas as pd
from galah_dr4x import dr3_mirror as D3
from galah_dr4x.common import load_config, path, read_parquet_pd

NAME = re.compile(r"^(\d\d)(\d\d)(\d\d)(\d\d)([+-])(\d\d)(\d\d)(\d\d)(\d)$")


def name_pos(t):
    m = NAME.match(str(t))
    if not m:
        return np.nan, np.nan
    h, mi, s, cs, sg, d, dm, ds, dds = m.groups()
    ra = 15 * (int(h) + int(mi) / 60 + (int(s) + int(cs) / 100) / 3600)
    dec = int(d) + int(dm) / 60 + (int(ds) + int(dds) / 10) / 3600
    return ra, (-dec if sg == "-" else dec)


def sep_arcsec(r1, d1, r2, d2):
    r1, d1, r2, d2 = map(np.radians, (r1, d1, r2, d2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", default="before"); a = ap.parse_args()
    gv = load_config("config/galah_validation.yaml"); gdir = path(gv["interim_dir"])
    v = pd.read_parquet(gdir / f"validation_{a.tag}.parquet")
    st = pd.read_parquet(gdir / "allstar.parquet", columns=["sobject_id", "ks_m", "vsini", "teff"])
    v = v.merge(st.rename(columns={"teff": "t2"}), on="sobject_id", how="left")
    v = v[v.gaiadr4_source_id.notna() & v.galah_rv_clean & (v.rv_three_way != "no_dr3_rv")]
    green = v[(v.rv_three_way == "galah_differs") & v.rv_bad]
    ctrl = v[v.rv_three_way == "all_agree"].sample(len(green) * 2, random_state=1)
    print(f"clean GALAH RV with DR3 RV: {len(v):,}; GALAH differs from both (green): {len(green):,}; control {len(ctrl):,}")

    def prof(x, name):
        fsp = x.spec_flag_sp_or.fillna(0).to_numpy(np.int64)
        return pd.Series({"stars": len(x), "GALAH SB2 (any spectrum)": ((fsp >> 3) & 1).astype(bool).mean(),
                          ">=2 GALAH RVs": (x.spec_n_rv >= 2).mean(),
                          "GALAH RV variable | >=2 RVs": x[x.spec_n_rv >= 2].galah_rv_variable.mean(),
                          "DR4 binary product": x.dr4_binary.mean(),
                          "DR4 rv_chisq_pvalue < 0.01": (pd.to_numeric(x.rv_chisq_pvalue) < 0.01).mean(),
                          "DR4 renorm gof > 4": (pd.to_numeric(x.rv_renormalised_gof) > 4).mean(),
                          "possible_blend": x.possible_blend.fillna(False).astype(bool).mean(),
                          "Teff >= 7000": (x.galah_teff >= 7000).mean(), "vsini > 20": (x.vsini > 20).mean(),
                          "median |dRV| GALAH-DR4": (x.galah_rv - x.radial_velocity).abs().median(),
                          "median G": x.galah_phot_g_mean_mag.median()}, name=name)
    print(pd.concat([prof(green, "GALAH differs"), prof(ctrl, "control (all agree)")], axis=1).round(3).to_string())

    # (a1) position: DR3 (J2016, moved to J2000 with DR3 pm) vs 2MASS name
    both = pd.concat([green.assign(grp="green"), ctrl.assign(grp="control")])
    d3 = D3.fetch(both.gaiadr3_source_id.astype(np.int64).unique(), ["ra", "dec", "pmra", "pmdec"]).drop_duplicates("source_id").set_index("source_id")
    k = both.gaiadr3_source_id.astype(np.int64)
    ra, de = d3.ra.reindex(k).values, d3.dec.reindex(k).values
    pmra, pmde = np.nan_to_num(d3.pmra.reindex(k).values), np.nan_to_num(d3.pmdec.reindex(k).values)
    dt = 2000.0 - 2016.0
    de0 = de + pmde * dt / 3.6e6; ra0 = ra + pmra * dt / 3.6e6 / np.cos(np.radians(de))
    npos = np.array([name_pos(t) for t in both.tmass_id])
    both["sep_dr3_2mass"] = sep_arcsec(ra0, de0, npos[:, 0], npos[:, 1])
    q = both.groupby("grp").sep_dr3_2mass.quantile([.5, .9, .99]).unstack().round(3)
    print("\nDR3 position (J2000) vs 2MASS name [arcsec] quantiles:\n", q.to_string())
    for t in [0.5, 1.0, 2.0]:
        print(f"  > {t}\": " + ", ".join(f"{g} {(x.sep_dr3_2mass > t).mean():.4f}" for g, x in both.groupby("grp")))

    # (a2) colour: G - Ks against BP-RP (both Gaia DR3 from GALAH allstar; Ks = 2MASS of GALAH's star)
    allv = v.assign(gk=v.galah_phot_g_mean_mag - v.ks_m)
    bins = np.arange(-0.5, 5, 0.1)
    allv["bb"] = pd.cut(allv.galah_bp_rp, bins)
    med = allv[allv.rv_three_way == "all_agree"].groupby("bb", observed=True).gk.median()
    both["gk_resid"] = (both.galah_phot_g_mean_mag - both.ks_m) - med.reindex(pd.cut(both.galah_bp_rp, bins)).values
    print("\n|G - Ks residual| > 0.3 mag: " + ", ".join(f"{g} {(x.gk_resid.abs() > 0.3).mean():.4f}" for g, x in both.groupby("grp")))
    print("|G - Ks residual| > 1.0 mag: " + ", ".join(f"{g} {(x.gk_resid.abs() > 1.0).mean():.4f}" for g, x in both.groupby("grp")))
    g = both[both.grp == "green"]
    wrong = (g.sep_dr3_2mass > 1.0) | (g.gk_resid.abs() > 1.0)
    print(f"\ngreen stars with a wrong-id signature (DR3 >1\" from the 2MASS position or |G-Ks resid| > 1): {int(wrong.sum())} "
          f"(control rate {( (both[both.grp=='control'].sep_dr3_2mass > 1.0) | (both[both.grp=='control'].gk_resid.abs() > 1.0)).mean():.4f})")
    fsp = g.spec_flag_sp_or.fillna(0).to_numpy(np.int64)
    expl = pd.Series(np.select([((fsp >> 3) & 1).astype(bool), g.galah_rv_variable.to_numpy(bool), g.dr4_binary.to_numpy(bool),
                                (pd.to_numeric(g.rv_chisq_pvalue) < 0.01).to_numpy(bool), wrong.to_numpy(bool)],
                               ["GALAH SB2", "GALAH RV variable", "DR4 binary product", "DR4 RV variable", "wrong-id signature"],
                               "unexplained"))
    print("first explanation per green star:\n", expl.value_counts().to_string())
    g.assign(explanation=expl.values).to_parquet(gdir / f"galah_rv_differs_{a.tag}.parquet", index=False)

    # ---- per-visit SNR of the too-faint (plume) stars ---------------------------------------------------------
    sp = pd.read_parquet(gdir / "allspec.parquet", columns=["sobject_id", "star_key", "snr_px_ccd3", "phot_g_mean_mag", "mjd"])
    snr = sp.snr_px_ccd3.astype(float)
    sp["x"] = np.log10(snr.where(snr > 0)) + 0.2 * sp.phot_g_mean_mag
    sp["resid"] = sp.x - sp.groupby(sp.sobject_id // 1000).x.transform("median")
    tf = pd.read_parquet(gdir / "validation_before.parquet", columns=["sobject_id", "star_key", "too_faint", "dr4_g_any", "galah_phot_g_mean_mag"])
    tf = tf[tf.too_faint]
    s = sp[sp.star_key.isin(tf.star_key)]
    per = s.groupby("star_key").agg(n_visits=("resid", "size"), worst=("resid", "min"), best=("resid", "max"), median=("resid", "median"))
    print(f"\ntoo-faint (plume) stars: {len(tf)}; their spectra (visits): {len(s)}; stars with >1 visit: {(per.n_visits > 1).sum()}")
    print("per-visit SNR residual quantiles (dex):", s.resid.quantile([.01, .05, .5, .95]).round(2).tolist(),
          "| all spectra:", sp.resid.quantile([.01, .05, .5, .95]).round(2).tolist())
    print("plume stars whose EVERY visit is within 0.5 dex of field mates:", int((per.worst > -0.5).sum()), "of", len(per))
    # what SNR would the OLD faint counterpart have given? expected resid = -0.2 * (G_dr4_old - G_galah)
    tf["expected_resid_if_faint_star"] = -0.2 * (tf.dr4_g_any - tf.galah_phot_g_mean_mag)
    print("expected SNR residual if the light had come from the old faint counterpart (dex), quantiles:",
          tf.expected_resid_if_faint_star.quantile([.05, .5, .95]).round(2).tolist())
    per.to_csv(gdir / "plume_per_visit_snr.csv")


if __name__ == "__main__":
    main()
