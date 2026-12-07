"""Validate the GALAH DR4 x Gaia DR4 match against GALAH's own measurements (independent of how we matched).

For every GALAH star (allstar, joined on sobject_id; allspec per-star statistics joined on tmass_id, see
galah_catalogues.py) and its DR4 counterpart in a products directory (match + dynamics tables):
  rv     GALAH RV (inverse-variance mean of the good allspec spectra, else allstar rv_comp_1) vs the DR4 RV of the
         dynamics table (radial_velocity_gaia_dr4; rv_source_gaia_dr4 says where it came from). rv_bad: disagrees beyond rv_bad_kms and rv_bad_sigma.
         rv_galah_variable: the GALAH RVs vary between exposures. dr4_binary: dynamics n_binary_evidence > 0.
  signal galah_snr_resid: log10 SNR + 0.2 G of the allstar spectrum relative to its field's median (descriptive);
         galah_possibly_no_light: GALAH 'no analysis results' AND SNR >= 10x below field mates.
  plx    GALAH allstar parallax (Gaia DR3, zero-point corrected) vs the DR4 counterpart's corrected parallax
         (dynamics parallax_corrected). plx_bad.
  mag    V estimated from GALAH G and BP-RP (Riello et al. 2021); too_faint: the best DR4 G (g_gaia_dr4 of the match
         table) fainter than g_too_faint and than GALAH G by g_too_faint_dg.
  hrd    GALAH logg vs M_G from the DR4 parallax: hrd_bad (giant/dwarf mismatch).
         galah_rv_clean: none of flag_sp rv_unreliable_bits set; galah_binary: GALAH SB1/SB2/triple bit (explains dRV).
         rv_three_way: GALAH RV, DR4 RV and the DR3 RV of the GALAH star's DR3 id (allstar rv_gaia_dr3) compared.
         rv_dr4_odd: rv_bad, clean GALAH RV, not variable, and GALAH agrees with DR3 while DR4 differs.
  suspect = rv_dr4_odd, or plx_bad, or too_faint, or hrd_bad (each recorded in suspect_reasons).
  mismatch_candidate = suspect and a match-side warning (|dG| > 0.3 with the _any G, Dr3Neighbourhood distance
         > 100 mas, or a changed id that is not a probable match): the list to re-examine in the mirror.
Thresholds: config/galah_validation.yaml. Writes <galah interim>/validation_<tag>.parquet (one row per star) and
a JSON sidecar with counts by match category.

Usage (compute node): python scripts/validate_galah.py --products data/output --tag after
                      python scripts/validate_galah.py --products data/interim/xmatch/prev_match_b951ac1 --tag before
"""
import argparse, json
import numpy as np, pandas as pd
import pyarrow.parquet as pq
from galah_dr4x.common import prod, load_config, path, read_parquet_pd, upgrade_columns, write_sidecar


def v_from_g(g, c):
    """Johnson V from Gaia G and BP-RP, Riello et al. 2021 Table C.2 (valid -0.5 < c < 5)."""
    gv = -0.02704 + 0.01424 * c - 0.2156 * c ** 2 + 0.01426 * c ** 3
    return np.where((c > -0.5) & (c < 5), g - gv, np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--products", default="data/output")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--publish", action="store_true",
                    help="also write <products>/galah_dr4_gaia_dr4_galah_validation.parquet (the published per-star table)")
    a = ap.parse_args()
    gv = load_config("config/galah_validation.yaml")
    P = path(a.products); gdir = path(gv["interim_dir"])
    m = read_parquet_pd(P / prod("match.parquet"))
    if "correction" not in m:
        m["correction"] = pd.Series(pd.NA, index=m.index, dtype="string")
    dfile = P / prod("dynamics_binarity.parquet")
    rvc = ["radial_velocity_gaia_dr4", "radial_velocity_error_gaia_dr4", "rv_source_gaia_dr4"]
    if rvc[0] not in pq.read_schema(dfile).names:   # products from before the 2026-12-05 renames
        rvc = ["radial_velocity", "radial_velocity_error", "rv_source"]
    # parallax: zero-point corrected (parallax - tentative_parallax_bias), like GALAH's DR3 parallax it is compared with
    pcol = "parallax_corrected" if "parallax_corrected" in pq.read_schema(dfile).names else "parallax"
    dyn = upgrade_columns(read_parquet_pd(dfile, ["sobject_id"] + rvc + [pcol, "parallax_error", "n_binary_evidence",
                                                                        "binary_evidence", "possible_blend", "rv_chisq_pvalue",
                                                                        "rv_renormalised_gof"]).rename(columns={pcol: "parallax"}))
    if "g_gaia_dr4" not in m:   # old products: the best G was G(GALAH) - g_diff_galah_minus_dr4_any
        m["g_gaia_dr4"] = m.phot_g_mean_mag - pd.to_numeric(m.g_diff_galah_minus_dr4_any).astype(float)
    if "phot_g_mean_mag_gaia_dr3" in m:
        m = m.rename(columns={"phot_g_mean_mag_gaia_dr3": "phot_g_mean_mag", "bp_rp_gaia_dr3": "bp_rp"})
    st = pd.read_parquet(gdir / "allstar.parquet", columns=["sobject_id", "star_key", "tmass_id", "rv_comp_1", "e_rv_comp_1",
                                                           "flag_sp", "snr_px_ccd3", "teff", "logg", "fe_h", "phot_g_mean_mag",
                                                           "bp_rp", "parallax", "parallax_error", "ruwe", "sb2_rv_50", "rv_gaia_dr3",
                                                           "e_rv_gaia_dr3"])
    ps = pd.read_parquet(gdir / "allspec_per_star.parquet")
    st = st.rename(columns={c: f"galah_{c}" for c in st.columns if c not in ("sobject_id", "star_key", "tmass_id")})
    d = m[["sobject_id", "tmass_id", "gaiadr3_source_id", "gaiadr4_source_id", "match_method", "correction", "low_confidence",
           "g_gaia_dr4", "same_id_as_dr3", "best_is_probable_match", "match_angular_distance_mas"]
          + [c for c in ["photometry_source_gaia_dr4", "match_status", "match_note"] if c in m]].merge(
        st.drop(columns="tmass_id"), on="sobject_id", how="left", validate="one_to_one")
    assert d.star_key.notna().all(), "GALAH star missing from allstar"
    d = d.merge(ps.add_prefix("spec_").rename(columns={"spec_star_key": "star_key"}), on="star_key", how="left", validate="many_to_one")
    d = d.merge(dyn, on="sobject_id", how="left", validate="one_to_one")
    assert len(d) == len(m)
    for c in ["g_gaia_dr4", "radial_velocity_gaia_dr4", "radial_velocity_error_gaia_dr4", "parallax", "parallax_error"]:
        d[c] = pd.to_numeric(d[c]).astype(float)
    matched = d.gaiadr4_source_id.notna()

    # ---- RV ---------------------------------------------------------------------------------------------
    multi = d.spec_n_rv >= 1
    d["galah_rv"] = np.where(multi, d.spec_rv_wmean, d.galah_rv_comp_1)
    d["galah_rv_err"] = np.where(multi, d.spec_e_rv_median / np.sqrt(d.spec_n_rv.clip(lower=1)), d.galah_e_rv_comp_1)
    d["galah_rv_variable"] = ((d.spec_n_rv >= 2) & (d.spec_rv_chi2_pvalue < gv["rv_var_max_pvalue"])
                              & ((d.spec_rv_max - d.spec_rv_min) > gv["rv_var_min_range_kms"]))
    d["drv"] = d.galah_rv - d.radial_velocity_gaia_dr4
    d["drv_sigma"] = d.drv.abs() / np.sqrt(d.galah_rv_err ** 2 + d.radial_velocity_error_gaia_dr4 ** 2 + gv["rv_floor_kms"] ** 2)
    has_rv = d.drv.notna()
    d["rv_bad"] = has_rv & (d.drv.abs() > gv["rv_bad_kms"]) & (d.drv_sigma > gv["rv_bad_sigma"])
    d["dr4_binary"] = d.n_binary_evidence.fillna(0) > 0
    # GALAH RVs of flagged spectra disagree with Gaia far more often (2026-12-05: of the stars where DR3 and DR4 agree
    # but GALAH does not, 83% have flag_sp != 0, mostly bits 5 and 6): judge matches only with flag_sp = 0 stars
    fsp = d.galah_flag_sp.fillna(-1).astype(np.int64).to_numpy()
    def anybit(bits):
        return (fsp >= 0) & ((fsp & sum(1 << b for b in bits)) != 0)
    d["galah_rv_clean"] = (fsp >= 0) & ~anybit(gv["rv_unreliable_bits"])
    d["galah_binary"] = anybit(gv["galah_binary_bits"])
    d["rv_bad_unexplained"] = d.rv_bad & d.galah_rv_clean & ~d.galah_rv_variable & ~d.dr4_binary & ~d.galah_binary
    # third witness: the Gaia DR3 RV of the GALAH star's DR3 id (allstar rv_gaia_dr3)
    tol = gv["rv_bad_kms"]
    g3 = (d.galah_rv - d.galah_rv_gaia_dr3).abs() <= tol
    d34 = (d.radial_velocity_gaia_dr4 - d.galah_rv_gaia_dr3).abs() <= tol
    have3 = d.galah_rv_gaia_dr3.notna() & has_rv
    d["rv_three_way"] = np.select([~have3, g3 & d34, g3 & ~d34, ~g3 & d34], ["no_dr3_rv", "all_agree", "dr4_differs",
                                                                           "galah_differs"], "all_differ")
    # a DR4 counterpart whose RV disagrees with both GALAH and DR3 (which agree): independent evidence against it
    d["rv_dr4_odd"] = d.rv_bad & d.galah_rv_clean & (d.rv_three_way == "dr4_differs") & ~d.galah_rv_variable & ~d.galah_binary

    # ---- spectrum signal (descriptive; changes no status by itself) --------------------------------------------
    snr = d.galah_snr_px_ccd3.astype(float)
    x = np.log10(snr.where(snr > 0)) + 0.2 * d.galah_phot_g_mean_mag
    field = d.sobject_id // 1000
    d["galah_snr_resid"] = x - x.groupby(field).transform("median")
    d["galah_no_results"] = anybit([gv["no_light_bit"]])
    d["galah_possibly_no_light"] = d.galah_no_results & ((d.galah_snr_resid < gv["no_light_max_snr_resid"]) | ~(snr > 0))

    # ---- parallax -------------------------------------------------------------------------------------------
    dpl = d.galah_parallax - d.parallax
    d["dplx_sigma"] = dpl.abs() / np.hypot(d.galah_parallax_error, d.parallax_error)
    d["plx_bad"] = (d.dplx_sigma > gv["plx_bad_sigma"]) & (dpl.abs() > gv["plx_bad_mas"])

    # ---- magnitude ------------------------------------------------------------------------------------------
    d["galah_v_est"] = v_from_g(d.galah_phot_g_mean_mag, d.galah_bp_rp)
    g_any = d.g_gaia_dr4
    dg = d.galah_phot_g_mean_mag - g_any
    d["too_faint"] = (g_any > gv["g_too_faint"]) & (dg < -gv["g_too_faint_dg"])

    # ---- logg vs M_G ----------------------------------------------------------------------------------------
    ok = d.parallax / d.parallax_error > gv["min_plx_snr"]
    d["dr4_abs_g"] = np.where(ok, g_any + 5 * np.log10(d.parallax.where(ok) / 100.0), np.nan)
    d["hrd_bad"] = (((d.galah_logg < gv["giant_logg"]) & (d.dr4_abs_g > gv["giant_max_mg"]))
                    | ((d.galah_logg > gv["dwarf_logg"]) & (d.dr4_abs_g < gv["dwarf_min_mg"])))
    d["suspect"] = matched & (d.rv_dr4_odd | d.plx_bad | d.too_faint | d.hrd_bad)
    d["suspect_reasons"] = [";".join(k for k, v in zip(["rv_dr4_odd", "plx", "too_faint", "hrd"], r) if v)
                            for r in d[["rv_dr4_odd", "plx_bad", "too_faint", "hrd_bad"]].to_numpy(bool)]

    # GALAH-based suspicion AND a warning sign on the match side: worth going back to the mirror for. Most GALAH
    # disagreements alone are DR3 astrometry / binaries (2026-12-05: 99% of plx_bad have DR3 RUWE > 1.4, 97% of
    # rv_dr4_odd have DR4 rv_chisq_pvalue < 0.01)
    # (position / duplicate-pair / manual matches have no Dr3Neighbourhood distance or probable flag: G only)
    viaid = (d.match_method == "dr3_neighbourhood").to_numpy(bool)   # close_pair_brighter: no Dr3Neighbourhood values either
    warn = ((dg.abs() > 0.3)
            | (viaid & ((pd.to_numeric(d.match_angular_distance_mas) > 100)
                        | (~d.same_id_as_dr3.fillna(False).astype(bool) & ~d.best_is_probable_match.fillna(False).astype(bool)))))
    d["match_warning"] = matched & warn.to_numpy(bool)
    d["mismatch_candidate"] = d.suspect & d.match_warning

    # ---- counts ---------------------------------------------------------------------------------------------
    d["category"] = np.where(d.correction.notna(), d.correction.astype(object),
                             np.where(d.low_confidence.fillna(False).astype(bool), d.match_method.astype(str) + " low_confidence",
                                      d.match_method.astype(str)))
    def summ(g):
        r = g.drv.abs()
        return pd.Series({"stars": len(g), "with_rv_pair": int(g.drv.notna().sum()),
                          "median_abs_drv": float(r.median()) if r.notna().any() else np.nan,
                          "rv_bad": int(g.rv_bad.sum()), "rv_bad_unexplained": int(g.rv_bad_unexplained.sum()),
                          "rv_dr4_odd": int(g.rv_dr4_odd.sum()),
                          "galah_rv_variable": int(g.galah_rv_variable.sum()), "galah_binary": int(g.galah_binary.sum()),
                          "galah_possibly_no_light": int(g.galah_possibly_no_light.sum()), "plx_bad": int(g.plx_bad.sum()),
                          "too_faint": int(g.too_faint.sum()), "hrd_bad": int(g.hrd_bad.sum()), "suspect": int(g.suspect.sum()),
                          "mismatch_candidate": int(g.mismatch_candidate.sum())})
    by_cat = d[matched].groupby("category").apply(summ)
    by_src = d[matched & has_rv].groupby(d.rv_source_gaia_dr4.astype(object).fillna("none")).apply(summ)
    tot = summ(d[matched])
    print(by_cat.to_string()); print(by_src.to_string()); print(tot.to_string())
    f = gdir / f"validation_{a.tag}.parquet"
    d.to_parquet(f, index=False)
    write_sidecar(f, products=str(P), thresholds=gv, totals=tot.to_dict(), by_category=by_cat.to_dict(orient="index"),
                  by_rv_source=by_src.to_dict(orient="index"), description=__doc__.split("Usage")[0].strip())
    if a.publish:
        pf = P / prod("galah_validation.parquet")
        d.to_parquet(pf, index=False)
        write_sidecar(pf, products=str(P), thresholds=gv, totals=tot.to_dict(), by_category=by_cat.to_dict(orient="index"),
                      galah_catalogues={"allstar": gv.get("allstar"), "allspec": gv.get("allspec")},
                      description=__doc__.split("Usage")[0].strip())
        print("published", pf)


if __name__ == "__main__":
    main()
