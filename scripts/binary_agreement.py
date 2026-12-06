"""How well do GALAH's binary flags agree with Gaia DR4's binary products?

GALAH (per star, OR over all its allspec spectra; flag_sp bits from config/galah_validation.yaml):
  galah_sb1, galah_sb2, galah_triple    flag_sp bits 2, 3, 7
  galah_rv_var                          RV varies between GALAH exposures (validate_galah.py galah_rv_variable)
  galah_two_comp                        any spectrum with rv_comp_nr >= 2
Gaia DR4 (dynamics table of --products):
  gaia_any        any of nss_orbit, nss_acceleration, nss_nonlinear_rv, nss_multiple_orbits, rvs_orbit,
                  eclipsing_binary, rv_assumed_sb2, dr4_duplicate_pair (not resolved_pair / possible_blend: those are
                  visual neighbours, not evidence of a bound pair seen in GALAH's fibre... reported separately)
  gaia_spectro    a spectroscopic solution: nss_two_body_orbit type containing 'SB' or 'Spectro', rvs_orbit, nss_nonlinear_rv
  gaia_sb2        rv_assumed_sb2, or an nss solution type containing 'SB2'
  gaia_rv_var     rv_chisq_pvalue <= 0.01 and rv_renormalised_gof > 4 and rv_nb_transits >= 10 (the Gaia DR3 criterion,
                  Katz et al. 2023; DR4 may define its own)
Prints contingency tables and agreement rates, overall and by GALAH G; writes reports/validation/binaries.md.

Usage (compute node): python scripts/binary_agreement.py [--products data/output] [--validation after]
"""
import argparse
import numpy as np, pandas as pd
from galah_dr4x.common import REPO, load_config, path, read_parquet_pd, git_state


def rates(a, b, name_a, name_b):
    n = len(a); both = int((a & b).sum()); na = int(a.sum()); nb = int(b.sum())
    union = int((a | b).sum())
    return {"GALAH flag": name_a, "Gaia flag": name_b, "stars": n, "GALAH yes": na, "Gaia yes": nb, "both": both,
            "Gaia yes | GALAH yes": both / na if na else np.nan, "GALAH yes | Gaia yes": both / nb if nb else np.nan,
            "Jaccard": both / union if union else np.nan,
            "Gaia yes | GALAH no": (int((b & ~a).sum()) / (n - na)) if n > na else np.nan}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--products", default="data/output")
    ap.add_argument("--validation", default="after", help="validation_<tag>.parquet to take galah_rv_variable from")
    a = ap.parse_args()
    gv = load_config("config/galah_validation.yaml"); gdir = path(gv["interim_dir"]); P = path(a.products)
    v = pd.read_parquet(gdir / f"validation_{a.validation}.parquet",
                        columns=["sobject_id", "star_key", "gaiadr4_source_id", "galah_phot_g_mean_mag", "galah_rv_variable",
                                 "spec_n_rv", "spec_flag_sp_or", "spec_n_spec_rv_comp_nr_ge2", "galah_snr_px_ccd3"])
    v = v[v.gaiadr4_source_id.notna()]
    dyn = read_parquet_pd(P / "galah_dr4_gaia_dr4_dynamics_binarity.parquet",
                          ["sobject_id", "binary_evidence", "nss_solution_types", "rv_assumed_sb2", "fraction_double_lined",
                           "rv_chisq_pvalue", "rv_renormalised_gof", "rv_nb_transits", "in_rvs_two_body_orbit",
                           "in_nss_non_linear_spectro", "possible_blend", "nss_n_resolved_pairs"])
    d = v.merge(dyn, on="sobject_id", how="left", validate="one_to_one")
    f = d.spec_flag_sp_or.fillna(0).astype(np.int64).to_numpy()
    bit = lambda b: (f >> b) & 1 == 1  # noqa: E731
    d["galah_sb1"], d["galah_sb2"], d["galah_triple"] = bit(2), bit(3), bit(7)
    d["galah_any"] = d.galah_sb1 | d.galah_sb2 | d.galah_triple
    d["galah_two_comp"] = d.spec_n_spec_rv_comp_nr_ge2.fillna(0) > 0
    ev = d.binary_evidence.fillna("")
    gaia_terms = ["nss_orbit", "nss_acceleration", "nss_nonlinear_rv", "nss_multiple_orbits", "rvs_orbit", "eclipsing_binary",
                  "rv_assumed_sb2", "duplicate_pair"]   # dr4_duplicate_pair (before 2026-12-05) / gaiadr4_duplicate_pair
    d["gaia_any"] = np.column_stack([ev.str.contains(t, regex=False) for t in gaia_terms]).any(axis=1)
    st = d.nss_solution_types.fillna("")
    d["gaia_spectro"] = (st.str.contains("SB") | st.str.contains("Spectro") | d.in_rvs_two_body_orbit.fillna(False).astype(bool)
                         | d.in_nss_non_linear_spectro.fillna(False).astype(bool))
    # the pre-2026-12-05 dynamics table stored rv_assumed_sb2 as the strings "True"/"False": parse, never astype(bool)
    sb2 = d.rv_assumed_sb2.map({True: True, False: False, "True": True, "False": False}).fillna(False).astype(bool)
    d["gaia_sb2"] = sb2 | st.str.contains("SB2")
    pv = pd.to_numeric(d.rv_chisq_pvalue); gof = pd.to_numeric(d.rv_renormalised_gof); nt = pd.to_numeric(d.rv_nb_transits)
    d["gaia_has_rv_stats"] = pv.notna() & gof.notna() & (nt >= 10)
    d["gaia_rv_var"] = d.gaia_has_rv_stats & (pv <= 0.01) & (gof > 4)
    d["galah_multi"] = d.spec_n_rv >= 2

    rows = [rates(d.galah_any, d.gaia_any, "SB1/SB2/triple", "any DR4 binary product"),
            rates(d.galah_any, d.gaia_spectro, "SB1/SB2/triple", "DR4 spectroscopic solution"),
            rates(d.galah_sb2, d.gaia_sb2, "SB2", "DR4 SB2 (rv_assumed_sb2 or SB2 solution)"),
            rates(d.galah_two_comp, d.gaia_sb2, "rv_comp_nr >= 2 in any spectrum", "DR4 SB2")]
    s = d[d.galah_multi & d.gaia_has_rv_stats]
    rows.append(rates(s.galah_rv_variable.astype(bool), s.gaia_rv_var, "RV variable between exposures (>= 2 good RVs)", "DR4 RV variable (DR3 criterion)"))
    rows.append(rates(s.galah_any, s.gaia_rv_var, "SB1/SB2/triple (stars with >= 2 GALAH RVs)", "DR4 RV variable (DR3 criterion)"))
    tab = pd.DataFrame(rows)
    gb = pd.cut(d.galah_phot_g_mean_mag, [0, 10, 11, 12, 13, 14, 25], labels=["<10", "10-11", "11-12", "12-13", "13-14", ">14"])
    bym = d.groupby(gb, observed=True).apply(lambda x: pd.Series({
        "stars": len(x), "GALAH SB1/SB2/triple": x.galah_any.mean(), "GALAH SB2": x.galah_sb2.mean(),
        "DR4 any": x.gaia_any.mean(), "DR4 SB2": x.gaia_sb2.mean(),
        "DR4 any | GALAH any": x[x.galah_any].gaia_any.mean(), "GALAH any | DR4 spectro": x[x.gaia_spectro].galah_any.mean(),
        "DR4 SB2 | GALAH SB2": x[x.galah_sb2].gaia_sb2.mean(), "GALAH SB2 | DR4 SB2": x[x.gaia_sb2].galah_sb2.mean()}))
    pd.set_option("display.width", 250)
    print(tab.to_string(float_format=lambda x: f"{x:.3f}")); print(bym.to_string(float_format=lambda x: f"{x:.3f}"))
    # where they disagree most: GALAH SB2 that DR4 calls single, by DR4 evidence present
    g2 = d[d.galah_sb2]
    print("\nGALAH SB2 stars:", len(g2), "; DR4 any:", g2.gaia_any.mean().round(3), "; DR4 RV variable:",
          g2[g2.gaia_has_rv_stats].gaia_rv_var.mean().round(3), "; DR4 fraction_double_lined > 0:",
          (pd.to_numeric(g2.fraction_double_lined) > 0).mean().round(3), "; possible_blend:", g2.possible_blend.fillna(False).mean().round(3))
    od = REPO / "reports/validation"; od.mkdir(parents=True, exist_ok=True)
    (od / "binaries.md").write_text(f"""# GALAH vs Gaia DR4 binary flags

Generated by `scripts/binary_agreement.py` (git {git_state()['commit'][:7]}), products `{a.products}`, GALAH flags OR'ed over each
star's allspec spectra (flag_sp bits: GALAH DR4 flags page / Buder et al.). Definitions in the script docstring.
Rates are fractions. "Gaia yes | GALAH yes" = of the stars GALAH flags, the fraction DR4 also flags.

{tab.to_markdown(index=False, floatfmt='.3f')}

By GALAH (DR3) G:

{bym.to_markdown(floatfmt='.3f')}

GALAH SB2 stars: {len(g2):,}; with any DR4 binary product {g2.gaia_any.mean():.1%}; DR4 RV variable (of those with RV statistics)
{g2[g2.gaia_has_rv_stats].gaia_rv_var.mean():.1%}; DR4 `fraction_double_lined` > 0 {(pd.to_numeric(g2.fraction_double_lined) > 0).mean():.1%};
`possible_blend` {g2.possible_blend.fillna(False).mean():.1%}.
""")


if __name__ == "__main__":
    main()
