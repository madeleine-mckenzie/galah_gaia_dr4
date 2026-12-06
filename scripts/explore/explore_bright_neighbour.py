"""Corrections category unchanged_bright_neighbour (counterpart fainter than GALAH G by 0.3-0.75 mag, a source with
GALAH-like G near the DR3 position): which DR4 component is GALAH's star? Diagnostic only.

Witnesses, per star, for the current counterpart C and the bright neighbour B:
  G      |G_GALAH(=DR3) - G_DR4|; a DR3 blend total would be brighter than both components (dG > 0 vs both)
  RV     |GALAH RV - DR4 radial_velocity| of each (gaia_source; GALAH flags as in validate_galah: clean RVs only)
  plx    |DR3 parallax - DR4 parallax| / sigma of each (DR3 often bad for these: high RUWE)
  pos    separation from the DR3 position (J2016) and from the 2MASS designation position (J2000, with DR4 pm)
Usage (compute node): python scripts/explore/explore_bright_neighbour.py
"""
import numpy as np, pandas as pd
from galah_dr4x import dr4_mirror as M, dr3_mirror as D3
from galah_dr4x.common import load_config, path, read_parquet_pd, tmass_name_pos


def sep(r1, d1, r2, d2):
    r1, d1, r2, d2 = map(np.radians, (r1, d1, r2, d2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def move(ra, dec, pmra, pmdec, dt):
    return ra + np.nan_to_num(pmra) * dt / 3.6e6 / np.cos(np.radians(dec)), dec + np.nan_to_num(pmdec) * dt / 3.6e6


def main():
    cfg = load_config(); gv = load_config("config/galah_validation.yaml"); root = M.root(cfg["dr4_root"])
    cor = read_parquet_pd(path(cfg["output_dir"]) / "galah_dr4_gaia_dr4_match_corrections.parquet")
    b = cor[cor.correction == "unchanged_bright_neighbour"].copy()
    v = pd.read_parquet(path(gv["interim_dir"]) / "validation_after.parquet",
                        columns=["sobject_id", "galah_rv", "galah_rv_err", "galah_rv_clean", "galah_rv_variable", "galah_parallax",
                                 "galah_parallax_error", "galah_ruwe", "galah_snr_px_ccd3", "galah_binary"])
    b = b.merge(v, on="sobject_id", how="left")
    ids = np.unique(np.r_[b.old_gaiadr4_source_id.astype(np.int64), b.bright_source_id.astype(np.int64)])
    cols = ["source_id", "ra", "dec", "pmra", "pmdec", "parallax", "parallax_error", "ruwe", "phot_g_mean_mag", "radial_velocity",
            "radial_velocity_error", "ipd_frac_multi_peak"]
    gs, _ = M.fetch(root, "gc_2rh", ids, cols)
    gs = gs.to_pandas().drop_duplicates("source_id").set_index("source_id")
    asa, _ = M.fetch(root, "AllSourceAstrometry", ids, ["source_id", "ra", "dec", "pmra", "pmdec", "parallax", "parallax_error", "ruwe"])
    asa = asa.to_pandas().drop_duplicates("source_id").set_index("source_id")
    d3 = D3.fetch(b.gaiadr3_source_id.astype(np.int64).values, ["ra", "dec"]).drop_duplicates("source_id").set_index("source_id")
    nra, ndec = tmass_name_pos(b.tmass_id.astype(str).tolist())
    for tag, col in [("C", "old_gaiadr4_source_id"), ("B", "bright_source_id")]:
        k = b[col].astype(np.int64)
        for c in ["ra", "dec", "pmra", "pmdec", "parallax", "parallax_error", "ruwe"]:
            b[f"{tag}_{c}"] = gs[c].reindex(k).values
            b[f"{tag}_{c}"] = b[f"{tag}_{c}"].fillna(pd.Series(asa[c].reindex(k).values, index=b.index))
        for c in ["phot_g_mean_mag", "radial_velocity", "radial_velocity_error", "ipd_frac_multi_peak"]:
            b[f"{tag}_{c}"] = gs[c].reindex(k).values
        b[f"{tag}_in_gs"] = k.isin(gs.index).values
        r16, d16 = move(b[f"{tag}_ra"], b[f"{tag}_dec"], b[f"{tag}_pmra"], b[f"{tag}_pmdec"], 2016.0 - 2017.5)
        b[f"{tag}_sep_dr3"] = sep(d3.ra.reindex(b.gaiadr3_source_id.astype(np.int64)).values,
                                  d3.dec.reindex(b.gaiadr3_source_id.astype(np.int64)).values, r16, d16)
        r0, d0 = move(b[f"{tag}_ra"], b[f"{tag}_dec"], b[f"{tag}_pmra"], b[f"{tag}_pmdec"], 2000.0 - 2017.5)
        b[f"{tag}_sep_2mass"] = sep(nra, ndec, r0, d0)
        b[f"{tag}_dG"] = b.galah_g - b[f"{tag}_phot_g_mean_mag"]
        rvok = b.galah_rv_clean.fillna(False).astype(bool)
        b[f"{tag}_drv"] = (b.galah_rv - b[f"{tag}_radial_velocity"]).where(rvok).abs()
        b[f"{tag}_dplx_sig"] = (b.galah_parallax - b[f"{tag}_parallax"]).abs() / np.hypot(b.galah_parallax_error, b[f"{tag}_parallax_error"])
    b["B_minus_C_sep"] = sep(b.C_ra, b.C_dec, b.B_ra, b.B_dec)
    b["blend_total_G"] = -2.5 * np.log10(10 ** (-0.4 * b.C_phot_g_mean_mag) + 10 ** (-0.4 * b.B_phot_g_mean_mag))
    b["dG_blend"] = b.galah_g - b.blend_total_G
    pd.set_option("display.width", 250)
    print(f"unchanged_bright_neighbour: {len(b)}; B in gaia_source {b.B_in_gs.mean():.2f}; B is a duplicate loser {b.bright_is_duplicate_loser.mean():.2f}")
    print("C-B separation (arcsec) quantiles:", b.B_minus_C_sep.quantile([.1, .5, .9]).round(3).tolist())
    print("\n|dG| (GALAH - DR4) quantiles     C:", b.C_dG.abs().quantile([.1, .5, .9]).round(3).tolist(),
          " B:", b.B_dG.abs().quantile([.1, .5, .9]).round(3).tolist(), " C+B blend:", b.dG_blend.quantile([.1, .5, .9]).round(3).tolist())
    gb = (b.B_dG.abs() < 0.1); print("B within 0.1 mag of GALAH G:", int(gb.sum()), "of", len(b))
    for w in ["sep_dr3", "sep_2mass"]:
        print(f"{w}: C closer for {(b[f'C_{w}'] < b[f'B_{w}']).mean():.2f}; median C {b[f'C_{w}'].median():.3f} B {b[f'B_{w}'].median():.3f}")
    r = b[b.C_drv.notna() & b.B_drv.notna()]
    print(f"\nRV witness (clean GALAH RV, both components have a DR4 RV): {len(r)} stars; |dRV| median C {r.C_drv.median():.2f} "
          f"B {r.B_drv.median():.2f}; B closer in RV for {(r.B_drv < r.C_drv).mean():.2f}; "
          f"one within 3 km/s and the other > 10: C wins {int(((r.C_drv < 3) & (r.B_drv > 10)).sum())}, B wins {int(((r.B_drv < 3) & (r.C_drv > 10)).sum())}")
    print("RV available: C only", int((b.C_drv.notna() & b.B_drv.isna()).sum()), "B only", int((b.B_drv.notna() & b.C_drv.isna()).sum()))
    p = b[b.C_dplx_sig.notna() & b.B_dplx_sig.notna()]
    print(f"parallax witness: {len(p)} stars; B closer to DR3 parallax for {(p.B_dplx_sig < p.C_dplx_sig).mean():.2f}; "
          f"DR3 RUWE median {p.galah_ruwe.median():.1f}; |C-B| plx / sig median "
          f"{((p.C_parallax - p.B_parallax).abs() / np.hypot(p.C_parallax_error, p.B_parallax_error)).median():.1f}")
    # by how bright B is relative to C
    b["dm_CB"] = b.C_phot_g_mean_mag - b.B_phot_g_mean_mag
    print("\nby C-B magnitude difference:")
    print(b.groupby(pd.cut(b.dm_CB, [-9, 0, 0.3, 0.5, 0.753, 9]), observed=True).apply(lambda x: pd.Series({
        "n": len(x), "B |dG|<0.1": (x.B_dG.abs() < 0.1).mean(), "C closer to DR3": (x.C_sep_dr3 < x.B_sep_dr3).mean(),
        "C closer to 2MASS": (x.C_sep_2mass < x.B_sep_2mass).mean(),
        "RV n": (x.C_drv.notna() & x.B_drv.notna()).sum(),
        "B closer RV": ((x.B_drv < x.C_drv)[x.C_drv.notna() & x.B_drv.notna()]).mean()})).round(2).to_string())
    out = path(gv["interim_dir"]) / "bright_neighbour_witnesses.parquet"
    b.to_parquet(out, index=False); print("wrote", out)


if __name__ == "__main__":
    main()
