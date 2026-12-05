"""Find GALAH spectra whose SNR is far below what their target's brightness gives: empty sky, mispointed or broken
fibres, or a wrong target/photometry. Diagnostic only.

Per spectrum (allspec): x = log10 SNR(ccd3) + 0.2 G (G = the GALAH file's Gaia G). Photon noise makes x constant for
stars observed together, so each field (sobject_id // 1000: one plate configuration on one night) gets its own
offset = median x of its spectra; resid = x - offset (dex). A spectrum with resid < --max-resid (default -1: 10x below
its field mates of the same G) or SNR <= --min-snr is listed, with the star's match and GALAH flags.
Writes <galah interim>/low_snr_spectra.parquet.

Usage (compute node): python scripts/check_low_snr.py
"""
import argparse
import numpy as np, pandas as pd
from galah_dr4x.common import load_config, path, read_parquet_pd, write_sidecar


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-resid", type=float, default=-1.0)
    ap.add_argument("--min-snr", type=float, default=3.0)
    ap.add_argument("--min-field", type=int, default=20)
    a = ap.parse_args()
    cfg = load_config(); gv = load_config("config/galah_validation.yaml"); gdir = path(gv["interim_dir"])
    sp = pd.read_parquet(gdir / "allspec.parquet", columns=["sobject_id", "star_key", "tmass_id", "snr_px_ccd2", "snr_px_ccd3",
                                                           "phot_g_mean_mag", "rv_comp_1", "teff", "logg", "flag_sp", "mjd"])
    sp["field"] = sp.sobject_id // 1000
    snr = sp.snr_px_ccd3.astype(float)
    sp["x"] = np.log10(snr.where(snr > 0)) + 0.2 * sp.phot_g_mean_mag
    good = sp.x.notna()
    off = sp[good].groupby("field").x.agg(["median", "size"])
    sp = sp.join(off.rename(columns={"median": "field_offset", "size": "field_n"}), on="field")
    sp["resid"] = sp.x - sp.field_offset
    ok = sp.field_n >= a.min_field
    print(f"spectra {len(sp):,}; with SNR > 0 and G: {good.sum():,}; in fields with >= {a.min_field} such spectra: {(good & ok).sum():,}")
    print("SNR <= 0 or missing:", int((~(snr > 0)).sum()), "; G missing:", int(sp.phot_g_mean_mag.isna().sum()))
    # is a slope of -0.2 right? residual trend with G (should be flat if photon-limited)
    gb = pd.cut(sp.phot_g_mean_mag, np.arange(4, 20, 1))
    print("median resid by G (photon-limited -> ~0):")
    print(sp[ok].groupby(gb, observed=True).resid.agg(["median", "size"]).round(3).T.to_string())
    low = sp[(ok & (sp.resid < a.max_resid)) | (snr <= a.min_snr) | ~(snr > 0)].copy()
    print(f"\nlow-SNR spectra: {len(low):,} (resid < {a.max_resid}: {int((ok & (sp.resid < a.max_resid)).sum()):,}; "
          f"SNR <= {a.min_snr}: {int((snr <= a.min_snr).sum()):,})")
    # how many are a star's only spectrum, and what does GALAH say about them
    nspec = sp.groupby("star_key").size()
    low["n_spec_star"] = nspec.reindex(low.star_key).values
    low["no_rv"] = low.rv_comp_1.isna(); low["no_teff"] = low.teff.isna()
    print("of them: only spectrum of the star", int((low.n_spec_star == 1).sum()), "; no RV", int(low.no_rv.sum()),
          "; no Teff", int(low.no_teff.sum()), "; flag_sp == 0:", int((low.flag_sp == 0).sum()))
    print("flag_sp values among low-SNR (top 12):", low.flag_sp.value_counts().head(12).to_dict())
    print("flag_sp values overall (top 8):", sp.flag_sp.value_counts().head(8).to_dict())
    # the matched counterpart (match table is per allstar sobject_id)
    m = read_parquet_pd(path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_match.parquet",
                        ["sobject_id", "tmass_id", "match_method", "gaiadr4_source_id", "dr4_phot_g_mean_mag", "low_confidence"])
    low = low.merge(m.drop(columns="sobject_id").rename(columns={"tmass_id": "tmass_id_m"}), left_on="tmass_id", right_on="tmass_id_m",
                    how="left").drop(columns="tmass_id_m")
    low["in_allstar"] = low.sobject_id.isin(m.sobject_id)
    print("low-SNR spectra that are the allstar (published) spectrum of their star:", int(low.in_allstar.sum()))
    print("resid bins:", pd.cut(low.resid, [-9, -3, -2, -1.5, -1, 0, 9]).value_counts(sort=False).to_dict())
    cols = ["sobject_id", "tmass_id", "phot_g_mean_mag", "snr_px_ccd3", "resid", "field_n", "n_spec_star", "in_allstar", "flag_sp",
            "rv_comp_1", "teff", "match_method", "dr4_phot_g_mean_mag", "low_confidence"]
    print(low.sort_values("resid")[cols].head(60).to_string())
    f = gdir / "low_snr_spectra.parquet"
    low.to_parquet(f, index=False)
    write_sidecar(f, rows=len(low), args=vars(a))


if __name__ == "__main__":
    main()
