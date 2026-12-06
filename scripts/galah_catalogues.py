"""Compact copies of the GALAH DR4 allstar / allspec catalogues for validating the Gaia DR4 match.

Inputs (config/galah_validation.yaml): data/raw/galah/galah_dr4_allstar_240705.fits (one row per star, same 917,588
sobject_ids as the match input) and galah_dr4_allspec_240705.fits (one row per spectrum).
Outputs in <interim_dir>/../galah/ (each with a JSON sidecar):
  allstar.parquet            selected allstar columns
  allspec.parquet            selected allspec columns, plus star_key
  allspec_per_star.parquet   one row per star_key: number of spectra / nights, time span, RV statistics of
                             rv_comp_1 over the spectra with SNR(ccd3) >= rv_spec_min_snr_ccd3 and
                             0 < e_rv_comp_1 <= rv_spec_max_e_rv_kms (inverse-variance mean, std, min/max, chi2 about the mean,
                             p-value, max pairwise |dRV| / combined error), spectra with rv_comp_nr >= 2, SNR
star_key = tmass_id when it is a 2MASS designation (16 characters, ddddddd[+-]ddddddd), else "sobject_id:<id>"
(placeholders such as Checked_No_2MASS cannot group spectra of one star).

Usage (compute node, reads ~1.6 GB of FITS): python scripts/galah_catalogues.py
"""
import re
import numpy as np, pandas as pd
from astropy.io import fits
from scipy import stats
from galah_dr4x.common import load_config, path, write_sidecar

COMMON = ["sobject_id", "tmass_id", "gaiadr3_source_id", "mjd", "ra", "dec", "flag_sp", "flag_red", "snr_px_ccd1",
          "snr_px_ccd2", "snr_px_ccd3", "snr_px_ccd4", "rv_comp_1", "e_rv_comp_1", "rv_comp_2", "rv_gaia_dr3",
          "e_rv_gaia_dr3", "teff", "e_teff", "logg", "e_logg", "fe_h", "vsini", "sb2_rv_16", "sb2_rv_50", "sb2_rv_84",
          "phot_g_mean_mag", "bp_rp", "ks_m", "parallax", "ruwe", "a_ks", "r_med", "ebv"]
STAR_ONLY = ["fit_global_rv", "e_rv_comp_2", "parallax_error"]
SPEC_ONLY = ["rv_comp_nr", "rv_comp_1_p", "rv_comp_2_h", "rv_comp_2_p", "e_parallax", "logg_spec"]
TMASS = re.compile(r"^\d{8}[+-]\d{7}$")


def read(f, cols):
    with fits.open(f, memmap=True) as h:
        d = h[1].data
        names = set(d.columns.names)
        miss = [c for c in cols if c not in names]
        assert not miss, f"{f.name}: missing {miss}"
        out = {}
        for c in cols:
            v = np.asarray(d[c])
            if v.dtype.kind in "SU":
                out[c] = pd.Series(v.astype(str)).str.strip().values
            else:
                out[c] = v.astype(v.dtype.newbyteorder("="))
    return pd.DataFrame(out)


def star_key(df):
    t = df.tmass_id.astype(str)
    ok = t.str.match(TMASS)
    return np.where(ok, t, "sobject_id:" + df.sobject_id.astype(str)), ok


def per_star(sp, gv):
    g = sp[np.isfinite(sp.rv_comp_1) & np.isfinite(sp.e_rv_comp_1) & (sp.e_rv_comp_1 > 0)
           & (sp.e_rv_comp_1 <= gv["rv_spec_max_e_rv_kms"]) & (sp.snr_px_ccd3 >= gv["rv_spec_min_snr_ccd3"])].copy()
    g["w"] = 1 / g.e_rv_comp_1 ** 2
    g["wr"] = g.w * g.rv_comp_1
    k = g.groupby("star_key")
    r = pd.DataFrame({"n_rv": k.size(), "rv_wmean": k.wr.sum() / k.w.sum(), "rv_std": k.rv_comp_1.std(ddof=1),
                      "rv_min": k.rv_comp_1.min(), "rv_max": k.rv_comp_1.max(), "e_rv_median": k.e_rv_comp_1.median()})
    g = g.join(r.rv_wmean, on="star_key")
    g["chi"] = (g.rv_comp_1 - g.rv_wmean) ** 2 * g.w
    r["rv_chi2"] = g.groupby("star_key").chi.sum()
    r["rv_dof"] = r.n_rv - 1
    r["rv_chi2_pvalue"] = np.where(r.rv_dof > 0, stats.chi2.sf(r.rv_chi2, r.rv_dof.clip(lower=1)), np.nan)
    # max pairwise |dRV| / combined error (computed on the extremes and on every pair for small groups)
    def maxsig(x):
        v, e = x.rv_comp_1.to_numpy(), x.e_rv_comp_1.to_numpy()
        if len(v) < 2:
            return np.nan
        d = np.abs(v[:, None] - v[None, :]) / np.hypot(e[:, None], e[None, :])
        return float(d.max())
    multi = g[g.star_key.isin(r.index[r.n_rv > 1])]
    r["rv_max_dsig"] = multi.groupby("star_key")[["rv_comp_1", "e_rv_comp_1"]].apply(maxsig).reindex(r.index)
    a = sp.groupby("star_key")
    r = r.reindex(a.size().index)
    r["n_spec"] = a.size()
    r["n_nights"] = sp.assign(night=np.floor(sp.mjd)).groupby("star_key").night.nunique()
    r["time_span_d"] = a.mjd.max() - a.mjd.min()
    r["n_spec_rv_comp_nr_ge2"] = (sp.rv_comp_nr >= 2).groupby(sp.star_key).sum().astype(int)
    r["flag_sp_or"] = sp.flag_sp.astype(np.int64).groupby(sp.star_key).agg(np.bitwise_or.reduce)
    r["snr_ccd3_max"] = a.snr_px_ccd3.max()
    r["snr_ccd3_median"] = a.snr_px_ccd3.median()
    r["sobject_ids"] = sp.sort_values("sobject_id").sobject_id.astype(str).groupby(sp.star_key).agg(";".join)
    r["n_rv"] = r.n_rv.fillna(0).astype(int)
    return r.reset_index()


def main():
    gv = load_config("config/galah_validation.yaml")
    od = path(gv["interim_dir"]); od.mkdir(parents=True, exist_ok=True)
    fs, fp = path(gv["allstar"]), path(gv["allspec"])
    st = read(fs, ["sobject_id", "tmass_id", "gaiadr3_source_id", "mjd", "ra", "dec", "flag_sp", "flag_red", "snr_px_ccd1",
                   "snr_px_ccd2", "snr_px_ccd3", "snr_px_ccd4", "rv_comp_1", "e_rv_comp_1", "rv_comp_2", "rv_gaia_dr3",
                   "e_rv_gaia_dr3", "teff", "e_teff", "logg", "e_logg", "fe_h", "vsini", "sb2_rv_16", "sb2_rv_50",
                   "sb2_rv_84", "phot_g_mean_mag", "bp_rp", "ks_m", "parallax", "ruwe", "a_ks", "r_med", "ebv"] + STAR_ONLY)
    sp = read(fp, COMMON + SPEC_ONLY)
    for d in (st, sp):
        d["sobject_id"] = d.sobject_id.astype(np.int64)
        v = d.gaiadr3_source_id.to_numpy(np.int64)  # null ids are <= 0 in the FITS files
        d["gaiadr3_source_id"] = pd.array([int(x) if x > 0 else pd.NA for x in v], dtype="Int64")
    st["star_key"], ok_s = star_key(st); sp["star_key"], ok_p = star_key(sp)
    info = {"allstar_rows": len(st), "allspec_rows": len(sp),
            "allstar_sobject_unique": bool(st.sobject_id.is_unique),
            "allstar_tmass_valid": int(ok_s.sum()), "allstar_tmass_placeholder": {k: int(v) for k, v in st.tmass_id[~ok_s].value_counts().head(10).items()},
            "allstar_valid_tmass_unique": bool(st.star_key[ok_s].is_unique),
            "allspec_tmass_valid": int(ok_p.sum()),
            "allstar_sobject_in_allspec": int(st.sobject_id.isin(sp.sobject_id).sum()),
            "allstar_key_in_allspec": int(st.star_key.isin(sp.star_key).sum()),
            "allspec_keys": int(sp.star_key.nunique()),
            "allspec_keys_not_in_allstar": int((~pd.Series(sp.star_key.unique()).isin(st.star_key)).sum())}
    # does a star's spectra share one DR3 id? (a 2MASS id split between DR3 ids is a GALAH-side ambiguity)
    nd = sp.dropna(subset=["gaiadr3_source_id"]).groupby("star_key").gaiadr3_source_id.nunique()
    info["allspec_keys_with_several_dr3_ids"] = int((nd > 1).sum())
    print(info, flush=True)
    ps = per_star(sp, gv)
    ps["n_dr3_ids"] = nd.reindex(ps.star_key).fillna(0).astype(int).values
    for name, d in [("allstar", st), ("allspec", sp), ("allspec_per_star", ps)]:
        f = od / f"{name}.parquet"
        d.to_parquet(f, index=False)
        write_sidecar(f, rows=len(d), source=str(fs if name == "allstar" else fp), info=info,
                      description=__doc__.split("Usage")[0].strip())
    print(ps.describe().T.to_string())


if __name__ == "__main__":
    main()
