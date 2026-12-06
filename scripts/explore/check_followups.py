"""Diagnostics for the post-PR#1 follow-ups (changes nothing; writes interim/galah/followups_*.csv).

1a. The 384 g_from_duplicate_loser stars: astrometry of the counterpart P (DR4 gaia_source / all_source_astrometry)
    against Gaia DR3 for GALAH's DR3 id, and against the duplication loser L (all_source_astrometry).
1b. Does L carry BP/RP and RV? P vs L bp_rp against GALAH's BP-RP (the file, Gaia DR3); P vs L RV against GALAH RV.
3.  Wrong GALAH positions: rows with match_sep_arcsec > 10" without position_bad; per-field offset of GALAH ra/dec
    from the DR4 position (and from the 2MASS-designation position).
"""
import numpy as np, pandas as pd
from galah_dr4x import dr4_mirror as M, dr3_mirror as D3
from galah_dr4x.common import load_config, path, read_parquet_pd

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 200)
cfg = load_config(); out = path(cfg["output_dir"]); root = M.root(cfg["dr4_root"])
wdir = path(cfg.get("interim_dir", "data/interim")) / "galah"; wdir.mkdir(parents=True, exist_ok=True)


def nsig(a, ea, b, eb):
    return np.abs(a - b) / np.sqrt(ea ** 2 + eb ** 2)


# ---------------------------------------------------------------- 1a
m = read_parquet_pd(out / "galah_dr4_gaia_dr4_match.parquet")
s = m[m.correction == "g_from_duplicate_loser"].copy()
print("g_from_duplicate_loser stars:", len(s))
P = s.gaiadr4_source_id.astype(np.int64).to_numpy(); L = s.dr4_duplicate_loser_source_id.astype(np.int64).to_numpy()
D = s.gaiadr3_source_id.astype(np.int64).to_numpy()
AST = ["parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe", "astrometric_params_solved"]
t, _ = M.fetch(root, "AllSourceAstrometry", P[:1], None)
acols = ["source_id"] + [c for c in AST if c in t.column_names]
print("all_source_astrometry columns used:", acols)
a, _ = M.fetch(root, "AllSourceAstrometry", np.r_[P, L], acols)
a = a.to_pandas().drop_duplicates("source_id").set_index("source_id")
ap, al = a.reindex(P), a.reindex(L)
dyn = read_parquet_pd(out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet",
                      ["sobject_id", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe",
                       "astrometry_source", "bp_rp", "phot_g_mean_mag", "radial_velocity", "radial_velocity_error",
                       "rv_source", "radial_velocity_single", "radial_velocity_single_is_valid"]).set_index("sobject_id")
dp = dyn.reindex(s.sobject_id)
d3 = D3.fetch(D, ["parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe", "phot_g_mean_mag",
                  "bp_rp", "radial_velocity", "radial_velocity_error"]).drop_duplicates("source_id").set_index("source_id").reindex(D)
print("DR3 rows found:", d3.parallax_error.notna().sum(), "| P with 5/6-p astrometry in all_source:",
      ap.parallax.notna().sum(), "| L with parallax:", al.parallax.notna().sum(),
      "| P astrometry in dynamics (published):", dp.parallax.notna().sum(), dp.astrometry_source.value_counts(dropna=False).to_dict())

r = pd.DataFrame({"sobject_id": s.sobject_id.to_numpy(), "gaiadr3_source_id": D, "P": P, "L": L})
for q in ["parallax", "pmra", "pmdec"]:
    e = q + "_error"
    r[f"{q}_P_vs_DR3"] = nsig(dp[q].to_numpy(float), dp[e].to_numpy(float), d3[q].to_numpy(float), d3[e].to_numpy(float))
    r[f"{q}_P_vs_L"] = nsig(dp[q].to_numpy(float), dp[e].to_numpy(float), al[q].to_numpy(float), al[e].to_numpy(float))
    r[f"{q}_L_vs_DR3"] = nsig(al[q].to_numpy(float), al[e].to_numpy(float), d3[q].to_numpy(float), d3[e].to_numpy(float))
    r[f"{q}_P"] = dp[q].to_numpy(float); r[f"{q}_L"] = al[q].to_numpy(float); r[f"{q}_DR3"] = d3[q].to_numpy(float)
r["ruwe_P"] = dp.ruwe.to_numpy(float); r["ruwe_L"] = al.ruwe.to_numpy(float); r["ruwe_DR3"] = d3.ruwe.to_numpy(float)
r["astrometry_source_P"] = dp.astrometry_source.to_numpy()
cc = read_parquet_pd(out / "galah_dr4_gaia_dr4_match_corrections.parquet")
cc = cc[cc.correction == "g_from_duplicate_loser"].set_index("sobject_id").reindex(s.sobject_id)
r["sep_P_dr3_arcsec"] = cc.old_sep_dr3_arcsec.to_numpy(); r["galah_g"] = cc.galah_g.to_numpy(); r["g_L"] = cc.duplicate_loser_g.to_numpy()
print("DR3 2-parameter solutions (no parallax/pm):", int(d3.parallax.isna().sum()),
      "| P-DR3 position separation (arcsec) 50/90/100%:", np.nanpercentile(r.sep_P_dr3_arcsec, [50, 90, 100]).round(3))
for cmp in ["P_vs_DR3", "P_vs_L", "L_vs_DR3"]:
    cols = [f"{q}_{cmp}" for q in ["parallax", "pmra", "pmdec"]]
    x = r[cols].to_numpy()
    have = np.isfinite(x).all(1)
    r[f"agree3_{cmp}"] = np.where(have, (x <= 3).all(1), np.nan)
    print(f"\n{cmp}: comparable {have.sum()}, all three within 3 sigma {int((x[have] <= 3).all(1).sum())}; "
          f"per quantity within 3 sigma: " + ", ".join(f"{q} {int((r[f'{q}_{cmp}'] <= 3).sum())}/{r[f'{q}_{cmp}'].notna().sum()}"
                                                       for q in ["parallax", "pmra", "pmdec"]))
    print("   median n_sigma:", {q: round(float(np.nanmedian(r[f'{q}_{cmp}'])), 2) for q in ["parallax", "pmra", "pmdec"]})
bad = r[r.agree3_P_vs_DR3 == 0]
print(f"\nP vs DR3 disagree (> 3 sigma in any of plx/pmra/pmdec): {len(bad)}")
print("  of these, L agrees with P (all within 3 sigma):", int((bad.agree3_P_vs_L == 1).sum()),
      "| L agrees with DR3:", int((bad.agree3_L_vs_DR3 == 1).sum()),
      "| DR3 RUWE > 1.4:", int((bad.ruwe_DR3 > 1.4).sum()), "| median DR3 RUWE", round(float(bad.ruwe_DR3.median()), 2),
      "| median P RUWE", round(float(bad.ruwe_P.median()), 2))
r.to_csv(wdir / "followups_dup384_astrometry.csv", index=False)
b = bad.rename(columns={"P": "gaiadr4_source_id", "L": "dr4_duplicate_loser_source_id"})
b[["sobject_id", "gaiadr3_source_id", "gaiadr4_source_id", "dr4_duplicate_loser_source_id", "sep_P_dr3_arcsec",
   "parallax_P", "parallax_L", "parallax_DR3", "pmra_P", "pmra_L", "pmra_DR3", "pmdec_P", "pmdec_L", "pmdec_DR3",
   "parallax_P_vs_DR3", "pmra_P_vs_DR3", "pmdec_P_vs_DR3", "agree3_P_vs_L", "agree3_L_vs_DR3", "ruwe_P", "ruwe_L",
   "ruwe_DR3", "galah_g", "g_L"]].sort_values("parallax_P_vs_DR3", ascending=False).round(4).to_csv(
    path("reports/xmatch") / "dup384_astrometry_disagree_dr3.csv", index=False)
show = ["sobject_id", "gaiadr3_source_id", "P", "parallax_P", "parallax_L", "parallax_DR3", "parallax_P_vs_DR3",
        "pmra_P_vs_DR3", "pmdec_P_vs_DR3", "agree3_P_vs_L", "agree3_L_vs_DR3", "ruwe_P", "ruwe_L", "ruwe_DR3", "astrometry_source_P"]
print(bad[show].round(2).to_string(index=False))

# ---------------------------------------------------------------- 1b
ph, _ = M.fetch(root, "AllSourcePhotometry", np.r_[P, L], None)
pcols = [c for c in ph.column_names if c in ("source_id", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
                                             "phot_g_n_obs", "phot_bp_n_obs", "phot_rp_n_obs")]
ph = ph.select(pcols).to_pandas().drop_duplicates("source_id").set_index("source_id")
pp, pl = ph.reindex(P), ph.reindex(L)
bprp = lambda x: x["bp_rp"].to_numpy(float) if "bp_rp" in x else (x.phot_bp_mean_mag - x.phot_rp_mean_mag).to_numpy(float)
gal_bprp = s.bp_rp.to_numpy(float); gal_g = s.phot_g_mean_mag.to_numpy(float)
bP, bL = dp.bp_rp.to_numpy(float), bprp(pl)
print("\n1b photometry. L in all_source_photometry:", pl.index.notna().sum(), "| L with G", np.isfinite(pl.phot_g_mean_mag.to_numpy(float)).sum(),
      "| L with BP-RP", np.isfinite(bL).sum(), "| P with BP-RP (gaia_source)", np.isfinite(bP).sum(), "| GALAH BP-RP", np.isfinite(gal_bprp).sum())
for nm, x in [("P (counterpart, gaia_source)", bP), ("L (duplication loser)", bL)]:
    d = gal_bprp - x; ok = np.isfinite(d)
    print(f"  GALAH BP-RP - {nm}: n {ok.sum()}, median {np.median(d[ok]):+.3f}, robust sd {1.4826*np.median(np.abs(d[ok]-np.median(d[ok]))):.3f}, "
          f"|d|<0.1 for {int((np.abs(d[ok])<0.1).sum())}, |d|>0.3 for {int((np.abs(d[ok])>0.3).sum())}")
for nm, x in [("P", dp.phot_g_mean_mag.to_numpy(float)), ("L", pl.phot_g_mean_mag.to_numpy(float))]:
    d = gal_g - x; ok = np.isfinite(d)
    print(f"  GALAH G - G({nm}): n {ok.sum()}, median {np.median(d[ok]):+.3f}, robust sd {1.4826*np.median(np.abs(d[ok]-np.median(d[ok]))):.3f}, |d|>0.3 for {int((np.abs(d[ok])>0.3).sum())}")
for b in ["bp", "rp"]:
    c = f"phot_{b}_n_obs"
    if c in pp:
        print(f"  {c}: median P {np.nanmedian(pp[c].astype(float)):.0f}, L {np.nanmedian(pl[c].astype(float)):.0f}")

v = read_parquet_pd(out / "galah_dr4_gaia_dr4_galah_validation.parquet",
                    ["sobject_id", "galah_rv", "galah_rv_err", "galah_rv_clean", "galah_rv_variable", "galah_binary"]).set_index("sobject_id").reindex(s.sobject_id)
rv, _ = M.fetch(root, "AllSourceRvs", np.r_[P, L], None)
rcols = [c for c in rv.column_names if c in ("source_id", "radial_velocity", "radial_velocity_error", "radial_velocity_single",
                                             "radial_velocity_single_error", "radial_velocity_single_is_valid", "rv_nb_transits")]
rv = rv.select(rcols).to_pandas().drop_duplicates("source_id").set_index("source_id")
rP, rL = rv.reindex(P), rv.reindex(L)
g = v.galah_rv.to_numpy(float); clean = v.galah_rv_clean.fillna(False).to_numpy(bool)
Prv = dp.radial_velocity.to_numpy(float)
Lval = rL.radial_velocity_single_is_valid.fillna(False).to_numpy(bool) if "radial_velocity_single_is_valid" in rL else np.zeros(len(rL), bool)
Lrv = np.where(Lval, rL.radial_velocity_single.to_numpy(float), np.nan)
LrvAny = rL["radial_velocity"].to_numpy(float) if "radial_velocity" in rL else np.full(len(rL), np.nan)
print(f"\n1b RV. GALAH RV {np.isfinite(g).sum()} (clean {clean.sum()}); published P RV {np.isfinite(Prv).sum()} "
      f"(rv_source {dp.rv_source.value_counts(dropna=False).to_dict()});")
print(f"  L in all_source_rvs {rL.index.notna().sum()}, L radial_velocity {np.isfinite(LrvAny).sum()}, "
      f"L radial_velocity_single valid {np.isfinite(Lrv).sum()}, transits median P {np.nanmedian(rP.get('rv_nb_transits', pd.Series([np.nan])).astype(float)):.0f} L {np.nanmedian(rL.get('rv_nb_transits', pd.Series([np.nan])).astype(float)):.0f}")
for nm, x in [("P published", Prv), ("L single valid", Lrv), ("L radial_velocity", LrvAny)]:
    for lab, sel in [("all", np.ones(len(g), bool)), ("clean", clean)]:
        d = g - x; ok = np.isfinite(d) & sel
        if ok.sum():
            print(f"  GALAH - {nm:18s} [{lab:5s}] n {ok.sum():4d}, median |d| {np.median(np.abs(d[ok])):.2f} km/s, |d|<3: {int((np.abs(d[ok])<3).sum())}")
both = np.isfinite(Prv) & np.isfinite(Lrv)
print(f"  P and L both have RV: {both.sum()}; |P-L| median {np.nanmedian(np.abs(Prv-Lrv)[both]):.2f}; "
      f"GALAH closer to L for {int((np.abs(g-Lrv) < np.abs(g-Prv))[both & np.isfinite(g)].sum())}/{int((both & np.isfinite(g)).sum())}")
print(f"  stars with no P RV that L would fill: {int((~np.isfinite(Prv) & np.isfinite(Lrv)).sum())}")
pd.DataFrame({"sobject_id": s.sobject_id.to_numpy(), "P": P, "L": L, "galah_g": gal_g, "g_P": dp.phot_g_mean_mag.to_numpy(float),
              "g_L": pl.phot_g_mean_mag.to_numpy(float), "galah_bp_rp": gal_bprp, "bp_rp_P": bP, "bp_rp_L": bL,
              "galah_rv": g, "galah_rv_clean": clean, "rv_P": Prv, "rv_L_single_valid": Lrv, "rv_L": LrvAny}
             ).to_csv(wdir / "followups_dup384_phot_rv.csv", index=False)

# ---------------------------------------------------------------- 3
print("\n3. match_sep_arcsec > 10\":", int((m.match_sep_arcsec > 10).sum()), "| of these position_bad:",
      int(((m.match_sep_arcsec > 10) & m.position_bad.fillna(False)).sum()))
nb = m[(m.match_sep_arcsec > 10) & ~m.position_bad.fillna(False)]
print("  > 10\" without position_bad:", len(nb))
if len(nb):
    print(nb[["sobject_id", "tmass_id", "gaiadr3_source_id", "gaiadr4_source_id", "match_method", "match_sep_arcsec",
              "name_vs_pos_arcsec", "match_status", "match_note", "star_note"]].to_string(index=False))
for lo, hi in [(2, 10), (10, 60), (60, 450), (450, 900), (900, 1e9)]:
    print(f"  match_sep in [{lo}, {hi}): {int(((m.match_sep_arcsec >= lo) & (m.match_sep_arcsec < hi)).sum())}")
pb = m[m.position_bad.fillna(False)].copy()
pb["field"] = pb.sobject_id // 1000
cd = np.cos(np.deg2rad(pb.dr4_dec))
pb["dra_arcmin"] = ((pb.ra - pb.dr4_ra + 180) % 360 - 180) * cd * 60
pb["ddec_arcmin"] = (pb.dec - pb.dr4_dec) * 60
pb["off_arcmin"] = np.hypot(pb.dra_arcmin, pb.ddec_arcmin)
pb["dra_name"] = ((pb.ra - pb.name_ra + 180) % 360 - 180) * np.cos(np.deg2rad(pb.name_dec)) * 60
pb["ddec_name"] = (pb.dec - pb.name_dec) * 60
pb["off_name_arcmin"] = np.hypot(pb.dra_name, pb.ddec_name)
mad = lambda x: 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))
f = pb.groupby("field").agg(n=("sobject_id", "size"), n_matched=("dr4_ra", lambda x: int(x.notna().sum())),
                            ra_deg=("dr4_ra", "median"), dec_deg=("dr4_dec", "median"),
                            dra_arcmin=("dra_arcmin", "median"), ddec_arcmin=("ddec_arcmin", "median"),
                            off_median_arcmin=("off_arcmin", "median"), off_scatter_arcmin=("off_arcmin", mad),
                            off_min_arcmin=("off_arcmin", "min"), off_max_arcmin=("off_arcmin", "max"),
                            off_vs_2mass_name_arcmin=("off_name_arcmin", "median"))
f["off_vector_arcmin"] = np.hypot(f.dra_arcmin, f.ddec_arcmin)
print("\nper field (GALAH ra/dec minus DR4 position; arcmin; scatter = 1.4826 MAD):")
print(f.round(3).to_string())
print("\nall position_bad: offset median %.2f', range %.2f-%.2f'; vs 2MASS name median %.2f'" % (
      pb.off_arcmin.median(), pb.off_arcmin.min(), pb.off_arcmin.max(), pb.off_name_arcmin.median()))
print("position_bad_tmass rows:", pb[pb.position_bad_tmass.fillna(False)][["sobject_id", "tmass_id", "off_arcmin", "off_name_arcmin"]].to_string(index=False))
# does the offset depend on position within the field (rotation/scale rather than a shift)?
for fld, g_ in pb.groupby("field"):
    if len(g_) > 20:
        x = (g_.dr4_ra - g_.dr4_ra.median()) * np.cos(np.deg2rad(g_.dr4_dec)) * 60; y = (g_.dr4_dec - g_.dr4_dec.median()) * 60
        A = np.c_[np.ones(len(g_)), x, y]; ok = np.isfinite(A).all(1) & np.isfinite(g_.dra_arcmin) & np.isfinite(g_.ddec_arcmin)
        cx = np.linalg.lstsq(A[ok], g_.dra_arcmin[ok], rcond=None)[0]; cy = np.linalg.lstsq(A[ok], g_.ddec_arcmin[ok], rcond=None)[0]
        res = np.hypot(g_.dra_arcmin[ok] - A[ok] @ cx, g_.ddec_arcmin[ok] - A[ok] @ cy)
        f.loc[fld, "affine_rms_arcsec"] = float(np.sqrt(np.mean(res ** 2)) * 60)
        f.loc[fld, "affine_terms"] = f"dx/dx {cx[1]:+.4f} dx/dy {cx[2]:+.4f} dy/dx {cy[1]:+.4f} dy/dy {cy[2]:+.4f}"
print(f[["n", "off_median_arcmin", "off_scatter_arcmin", "affine_rms_arcsec", "affine_terms"]].round(3).to_string())
f.to_csv(wdir / "followups_position_bad_fields.csv")
pb[["sobject_id", "tmass_id", "field", "ra", "dec", "dr4_ra", "dr4_dec", "name_ra", "name_dec", "dra_arcmin", "ddec_arcmin",
    "off_arcmin", "off_name_arcmin", "match_sep_arcsec", "match_method"]].to_csv(wdir / "followups_position_bad_rows.csv", index=False)

# ---------------------------------------------------------------- 3b: is the offset a precession (equinox) error?
from astropy.coordinates import SkyCoord, FK5
from astropy.time import Time
import astropy.units as u
q = pb[pb.field.astype(str).str.startswith("2104") & pb.dr4_ra.notna()].copy()
true = SkyCoord(q.dr4_ra.values * u.deg, q.dr4_dec.values * u.deg, frame=FK5(equinox="J2000"))
gal = SkyCoord(q.ra.values * u.deg, q.dec.values * u.deg, frame=FK5(equinox="J2000"))


def resid(yr):
    p = true.transform_to(FK5(equinox=Time(yr, format="jyear")))
    return SkyCoord(p.ra, p.dec, frame=FK5(equinox="J2000")).separation(gal).arcsec


grid = np.arange(1975.0, 2045.0, 0.25)
yr0 = grid[np.argmin([np.median(resid(y)) for y in grid])]
fine = np.arange(yr0 - 0.5, yr0 + 0.5, 0.01)
yr = fine[np.argmin([np.median(resid(y)) for y in fine])]
q["res_arcsec"] = resid(yr)
print(f"\n3b. GALAH ra/dec (April-2021 fields) vs DR4 J2000 position precessed to equinox J{yr:.2f}: "
      f"median residual {q.res_arcsec.median():.2f}\", 90% {q.res_arcsec.quantile(.9):.2f}\", max {q.res_arcsec.max():.2f}\" "
      f"(without the precession: median {q.off_arcmin.median():.2f}')")
f["precession_residual_arcsec"] = q.groupby("field").res_arcsec.median()
f.to_csv(wdir / "followups_position_bad_fields.csv")

# ---------------------------------------------------------------- 1a control: how often do ordinary matches agree with DR3?
c0 = m[(m.match_method == "dr3_neighbourhood") & m.correction.isna()][["sobject_id", "gaiadr3_source_id"]].merge(
    dyn.reset_index(), on="sobject_id")
c0 = c0[(c0.astrometry_source == "gaia_source") & c0.parallax.notna()]
ids0 = c0.gaiadr3_source_id.astype(np.int64).to_numpy()
fs0 = np.array([str(x) for x in D3.file_of(ids0)])
c0 = c0[np.isin(fs0, np.random.default_rng(3).choice(np.unique(fs0), 40, replace=False))]
k3 = D3.fetch(c0.gaiadr3_source_id.astype(np.int64), ["parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe"]
              ).drop_duplicates("source_id").set_index("source_id").reindex(c0.gaiadr3_source_id.astype(np.int64))
ns0 = {q: nsig(c0[q].to_numpy(float), c0[q + "_error"].to_numpy(float), k3[q].to_numpy(float), k3[q + "_error"].to_numpy(float))
       for q in ["parallax", "pmra", "pmdec"]}
ag0 = (ns0["parallax"] <= 3) & (ns0["pmra"] <= 3) & (ns0["pmdec"] <= 3); ok0 = k3.parallax.notna().to_numpy(); ru0 = k3.ruwe.to_numpy(float)
rr = r[r.agree3_P_vs_DR3.notna()]
print("\n1a control (same-id GALAH matches in 40 random DR3 files, uncorrected, 5/6-p in DR3) vs the 384-set,"
      " fraction with parallax, pmra, pmdec all within 3 sigma:")
for lo, hi in [(0, 1.4), (1.4, 3), (3, 6), (6, 12), (12, 1e9)]:
    s0 = ok0 & (ru0 >= lo) & (ru0 < hi); s1 = (rr.ruwe_DR3 >= lo) & (rr.ruwe_DR3 < hi)
    print(f"  DR3 RUWE [{lo}, {hi}): control n {s0.sum():5d} all-three {ag0[s0].mean():.2f} parallax {(ns0['parallax'][s0] <= 3).mean():.2f}"
          f" | 384-set n {s1.sum():3d} all-three {rr.agree3_P_vs_DR3[s1].mean():.2f} parallax {(rr.parallax_P_vs_DR3[s1] <= 3).mean():.2f}")
