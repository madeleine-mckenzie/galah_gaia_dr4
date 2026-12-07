"""One row per GALAH spectrum: 6D phase-space inputs and binarity indicators from the Gaia DR4 tables.

Output: <output_dir>/galah_dr4_gaia_dr4_dynamics_binarity.parquet (+ .json sidecar). Every column has a unit
and description in the embedded VOTable header (Gaia's own text for copied columns), so TOPCAT shows them and
tables_to_fits.py carries them into the FITS copy.

Rules (config `dynamics`):
  astrometry  gaia_source; if its parallax is null and the star has an nss_two_body_orbit row with
              adopted_in_gaia_source (DR4 known issue for OrbitalPoorlyConstrained / AstroSpectroSB2), that
              row's ra/dec/parallax/pm and errors (correlations null); if the counterpart is not in gaia_source
              (DR4 duplicate pairs), all_source_astrometry; if still null and astrometry_origin is
              nss_acceleration_astro (DR4 known issue for JerkColour), the counterpart's JerkColour row.
              `astrometry_source` says which. parallax_corrected = parallax - tentative_parallax_bias (ESA's bias
              from gaia_source, else all_source_astrometry).
  photometry  g_gaia_dr4 / bp_rp_gaia_dr4 / photometry_source_gaia_dr4 from the match table (one definition: the
              counterpart's gaia_source values, or for a star DR4 published twice, the brighter of its two entries).
  RV          radial_velocity_gaia_dr4, in this order: the duplicate entry's valid radial_velocity_single when the
              duplicate entry carries the photometry (it measured the whole star); ESA gaia_source
              radial_velocity; the counterpart's own all_source_rvs radial_velocity_single if
              radial_velocity_single_is_valid; the duplicate entry's valid radial_velocity_single.
              `rv_source_gaia_dr4` says which.
  raw_*       ESA's gaia_source value of the counterpart, unchanged (null if the counterpart is not in ESA's gaia_source).
  NSS orbit   one row per star from nss_two_body_orbit: the adopted_in_gaia_source row, else the first
              solution type in config dynamics.nss_preference. Spectroscopic K1/K2/gamma from the first row (same
              order) that has semi_amplitude_primary.
  nss_masses  the row with a two-sided m2 interval, else the first.
  binary_evidence  ';'-joined list of Gaia binary products the star is in (no thresholds on raw values):
              nss_orbit (two-body solution other than Pulsation*), nss_acceleration, nss_nonlinear_rv,
              nss_multiple_orbits, rvs_orbit, eclipsing_binary, rv_assumed_sb2, resolved_pair,
              gaiadr4_duplicate_pair (DR4 published the star twice),
              possible_blend.

Usage: python scripts/dynamics_binarity.py
"""
from __future__ import annotations
import pathlib, re, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from galah_dr4x.common import prod, VOT_KEY, load_config, path, read_gaia_source_pd, read_parquet_pd, write_sidecar  # noqa: E402

CORR = ["ra_dec_corr", "ra_parallax_corr", "ra_pmra_corr", "ra_pmdec_corr", "dec_parallax_corr", "dec_pmra_corr",
        "dec_pmdec_corr", "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr"]
AST = ["ra", "ra_error", "dec", "dec_error", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec",
       "pmdec_error"]


def gaia_fields(f):
    """name -> (unit, description) from a table's embedded VOTable header."""
    import xml.etree.ElementTree as ET
    vot = (pq.read_schema(f).metadata or {}).get(VOT_KEY)
    out = {}
    if vot:
        for el in ET.fromstring(vot).iter():
            if el.tag.split("}")[-1] == "FIELD":
                d = next((c for c in el if c.tag.split("}")[-1] == "DESCRIPTION"), None)
                out[el.get("name")] = (el.get("unit"), " ".join((d.text or "").split()) if d is not None else "")
    return out


def votable_header(table: pa.Table, meta: dict, title: str, description: str) -> bytes:
    from xml.sax.saxutils import escape, quoteattr
    vt = {pa.int64(): "long", pa.int32(): "int", pa.int16(): "short", pa.float32(): "float",
          pa.float64(): "double", pa.bool_(): "boolean", pa.string(): "unicodeChar", pa.large_string(): "unicodeChar"}
    fields = []
    for fld in table.schema:
        unit, desc = meta.get(fld.name, (None, ""))
        dt = vt[fld.type]
        attrs = f'name="{fld.name}" datatype="{dt}"' + (' arraysize="*"' if dt == "unicodeChar" else "") + \
                (f" unit={quoteattr(unit)}" if unit else "")
        fields.append(f"      <FIELD {attrs}>\n        <DESCRIPTION>{escape(desc or '')}</DESCRIPTION>\n      </FIELD>")
    return ('<?xml version="1.0" encoding="UTF-8"?>\n<VOTABLE version="1.5" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">\n'
            f'  <RESOURCE type="results">\n    <TABLE name="{title}">\n      <DESCRIPTION>{escape(description)}</DESCRIPTION>\n'
            + "\n".join(fields) + "\n      <!-- Metadata-only TABLE - no DATA element -->\n    </TABLE>\n  </RESOURCE>\n</VOTABLE>\n").encode()


def main():
    cfg = load_config()
    dc = cfg["dynamics"]
    out_dir = path(cfg["output_dir"])
    T = out_dir / cfg["tables"]["output_subdir"]
    rd = lambda t, cols: read_parquet_pd(T / f"{t}.parquet", columns=cols)  # noqa: E731
    meta = {}  # column -> (unit, description)

    m = read_parquet_pd(out_dir / prod("match.parquet"),
                        columns=["sobject_id", "tmass_id", "gaiadr3_source_id", "gaiadr4_source_id", "match_method"])
    n_all = len(m)
    res = m.set_index("sobject_id")
    for c, d in {"sobject_id": f"{cfg['galah_release']} spectrum identifier", "tmass_id": "2MASS identifier (GALAH input)",
                 "gaiadr3_source_id": "Gaia DR3 source_id (GALAH input)",
                 "gaiadr4_source_id": f"Gaia DR4 counterpart ({cfg['product_prefix']}_match)",
                 "match_method": f"How the DR4 counterpart was found ({cfg['product_prefix']}_match)"}.items():
        meta[c] = (None, d)

    # --- astrometry -----------------------------------------------------------------------------------
    gcols = AST + CORR + ["astrometry_origin", "astrometric_params", "ruwe", "astrometric_excess_noise",
                          "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "phot_g_mean_mag", "bp_rp",
                          "distance_gspphot", "l", "b", "radial_velocity", "radial_velocity_error",
                          "radial_velocity_origin", "rv_nb_transits", "has_systemic_rv", "vbroad", "vbroad_error"]
    gs = read_gaia_source_pd(T / "gaia_source.parquet", ["sobject_id"] + gcols + ["row_origin"],
                             esa_only=False).set_index("sobject_id")  # includes filled duplicate-pair rows
    gmeta = gaia_fields(T / "gaia_source.parquet")
    res = res.join(gs, how="left")
    for c in gcols:
        u, d = gmeta.get(c, (None, "")) if c in gmeta else (None, "")
        meta[c] = (u, f"gaia_source: {d}")
    dup = (res.row_origin == "all_source: DR4 duplicate pair").fillna(False).to_numpy(bool)
    esa = (res.row_origin == "gaia_source").fillna(False).to_numpy(bool)
    res["astrometry_source"] = np.where(res.row_origin == "gaia_source", "gaia_source",
                                        np.where(dup, "all_source_astrometry", None))
    res = res.drop(columns="row_origin")
    lid = read_parquet_pd(out_dir / prod("match.parquet"), columns=["sobject_id", "gaiadr4_duplicate_source_id"])
    res["gaiadr4_duplicate_source_id"] = lid.set_index("sobject_id").gaiadr4_duplicate_source_id.reindex(res.index).astype("Int64")
    meta["gaiadr4_duplicate_source_id"] = (None, "DR4 published this star twice: the other ('duplicate', quality_flag bit 3) "
                                           "entry, whose astrometric_duplicate_source_id is gaiadr4_source_id (as in "
                                           f"{cfg['product_prefix']}_match). For counterparts not in ESA's gaia_source "
                                           "(astrometry_source all_source_astrometry) the photometry and RV are on it")

    nss = rd("nss_two_body_orbit", None)
    adopted = nss[nss.adopted_in_gaia_source.fillna(False).astype(bool)].set_index("sobject_id")
    fix = res.index[res.parallax.isna() & res.index.isin(adopted.index)]
    for c in AST:
        res.loc[fix, c] = adopted.loc[fix, c].to_numpy()
    res.loc[fix, CORR] = np.nan
    res.loc[fix, "astrometry_source"] = "nss_two_body_orbit"
    # DR4 known issue: gaia_source has no parallax/pm for every JerkColour (nss_acceleration_astro) solution either;
    # take them from the counterpart's own JerkColour row (correlations null, as for the orbit stars)
    acc = rd("nss_acceleration_astro", ["sobject_id", "source_id", "solution_type"] + AST)
    acc = acc[acc.solution_type == "JerkColour"].merge(
        res[["gaiadr4_source_id"]].reset_index(), on="sobject_id", how="inner")
    acc = acc[acc.source_id.astype(np.int64) == acc.gaiadr4_source_id.astype(np.int64)].set_index("sobject_id")
    assert acc.index.is_unique
    fixa = res.index[res.parallax.isna() & (res.astrometry_origin == "nss_acceleration_astro").fillna(False)
                     & res.index.isin(acc.index)]
    for c in AST:
        res.loc[fixa, c] = acc.loc[fixa, c].to_numpy()
    res.loc[fixa, CORR] = np.nan
    res.loc[fixa, "astrometry_source"] = "nss_acceleration_astro"
    asa = rd("all_source_astrometry", ["sobject_id"] + AST + CORR + ["ruwe", "astrometric_excess_noise",
                                                                      "ipd_frac_multi_peak",
                                                                      "ipd_gof_harmonic_amplitude"]).set_index("sobject_id")
    miss = res.index[res.astrometry_source.isna() & res.index.isin(asa.index)]
    for c in asa.columns:
        res.loc[miss, c] = asa.loc[miss, c].to_numpy()
    res.loc[miss, "astrometry_source"] = "all_source_astrometry"
    meta["astrometry_source"] = (None, "Where ra..pmdec_error and the correlations come from: gaia_source; "
                                       "nss_two_body_orbit (adopted row; DR4 known issue, correlations null); "
                                       "nss_acceleration_astro (the counterpart's JerkColour row; DR4 known issue, "
                                       "correlations null); "
                                       "all_source_astrometry (counterpart not in gaia_source)")
    for c in AST + CORR:
        meta[c] = (meta[c][0], meta[c][1].replace("gaia_source: ", "") + " (source: astrometry_source)")
    # parallax bias (Lindegren et al. 2026): ESA's tentative_parallax_bias of the counterpart, from gaia_source, else from
    # all_source_astrometry (same function of G, colour, position; gaia_source has none for SEAPipe solutions and the DR4
    # validation paper recommends the AGIS value for them). Applies to NSS parallaxes too (DR4 binary processing paper).
    tb = read_gaia_source_pd(T / "gaia_source.parquet", ["sobject_id", "tentative_parallax_bias"], esa_only=False
                             ).set_index("sobject_id").tentative_parallax_bias
    ab = rd("all_source_astrometry", ["sobject_id", "source_id", "tentative_parallax_bias"])
    ab = ab.merge(res[["gaiadr4_source_id"]].reset_index(), on="sobject_id")
    ab = ab[ab.source_id.astype(np.int64) == ab.gaiadr4_source_id.astype(np.int64)].drop_duplicates("sobject_id").set_index("sobject_id")
    bias = tb.reindex(res.index).astype(float)
    bias = bias.where(bias.notna(), ab.tentative_parallax_bias.reindex(res.index).astype(float))
    res["tentative_parallax_bias"] = bias.where(res.parallax.notna())
    res["parallax_corrected"] = res.parallax - res.tentative_parallax_bias
    meta["tentative_parallax_bias"] = ("mas", "ESA's tentative parallax bias (measured minus true; Lindegren et al. 2026) of the "
                                       "counterpart: gaia_source, else all_source_astrometry (SEAPipe and DR4 duplicate-pair "
                                       "counterparts); null where parallax is null")
    meta["parallax_corrected"] = ("mas", "parallax - tentative_parallax_bias: zero-point-corrected Gaia DR4 parallax (use for "
                                  "distances; parallax is ESA's raw value). ESA calls the bias tentative: less reliable for "
                                  "very red stars")

    # --- RV -------------------------------------------------------------------------------------------
    rcols = ["radial_velocity_single", "radial_velocity_single_error", "radial_velocity_single_is_valid",
             "rv_invalid_reason", "radial_velocity_sys",
             "radial_velocity_sys_error", "rv_assumed_sb2", "fraction_double_lined", "rv_chisq_pvalue",
             "rv_renormalised_gof", "rv_uwe", "rv_amplitude_robust", "rv_std_dev", "rv_time_duration"]
    rv = rd("all_source_rvs", ["sobject_id"] + rcols).set_index("sobject_id")
    rmeta = gaia_fields(T / "all_source_rvs.parquet")
    res = res.join(rv, how="left")
    for c in rcols:
        u, d = rmeta.get(c, (None, ""))
        meta[c] = (u, f"all_source_rvs: {d}")
    # raw: ESA's gaia_source values of the counterpart (null where ESA has no row: those rows were filled by
    # gaia_source_fill.py and are not ESA's)
    for c in ["phot_g_mean_mag", "bp_rp", "radial_velocity", "radial_velocity_error"]:
        u, d = gmeta.get(c, (None, ""))
        res[f"raw_{c}"] = res[c].where(esa)
        meta[f"raw_{c}"] = (u, f"ESA gaia_source value for gaiadr4_source_id, unchanged (null if not in ESA gaia_source): {d}")
    # best photometry: one definition, from the match table
    mp = read_parquet_pd(out_dir / prod("match.parquet"),
                         columns=["sobject_id", "g_gaia_dr4", "bp_rp_gaia_dr4", "photometry_source_gaia_dr4"]).set_index("sobject_id")
    for c in mp.columns:
        res[c] = mp[c].reindex(res.index)
    meta["g_gaia_dr4"] = ("mag", "Best Gaia DR4 G of the star (source: photometry_source_gaia_dr4)")
    meta["bp_rp_gaia_dr4"] = ("mag", "Best Gaia DR4 BP-RP of the star (source: photometry_source_gaia_dr4)")
    meta["photometry_source_gaia_dr4"] = (None, "Where g_gaia_dr4 and bp_rp_gaia_dr4 come from: gaia_source (the "
                                          "counterpart's ESA row); duplicate_entry (DR4 published the star twice and the "
                                          "duplicate entry, gaiadr4_duplicate_source_id, is the brighter: the same star, and an entry can lose but not gain its flux); all_source "
                                          "(counterpart not in gaia_source: all_source_photometry)")
    # best RV
    dv = read_parquet_pd(path(cfg["interim_dir"]) / "duplicate_entries.parquet").set_index("sobject_id").reindex(res.index)
    d_ok = dv.duplicate_radial_velocity_single_is_valid.astype("boolean").fillna(False).to_numpy(bool) & \
        dv.duplicate_radial_velocity_single.notna().to_numpy()
    d_ph = dv.photometry_from_duplicate_entry.astype("boolean").fillna(False).to_numpy(bool)
    valid = res.radial_velocity_single_is_valid.astype("boolean").fillna(False).to_numpy(bool) & res.radial_velocity_single.notna().to_numpy()
    esa_rv = res.raw_radial_velocity.notna().to_numpy()
    # only valid single-epoch-combined RVs (all_source_rvs.radial_velocity_single_is_valid): the invalid ones pile up
    # near +-1000 km/s (2026-12-05: all 19,289 earlier fills were invalid; reports/xmatch/README.md)
    n_invalid_not_filled = int((~esa_rv & res.radial_velocity_single.notna().to_numpy() & ~valid & ~d_ok).sum())
    choice = np.select([d_ph & d_ok, esa_rv, valid, d_ok], ["duplicate_entry", "gaia_source", "all_source_rvs", "duplicate_entry"], None)
    rvb = np.select([choice == "duplicate_entry", choice == "gaia_source", choice == "all_source_rvs"],
                    [dv.duplicate_radial_velocity_single.to_numpy(float), res.raw_radial_velocity.to_numpy(float),
                     res.radial_velocity_single.to_numpy(float)], np.nan)
    rve = np.select([choice == "duplicate_entry", choice == "gaia_source", choice == "all_source_rvs"],
                    [dv.duplicate_radial_velocity_single_error.to_numpy(float), res.raw_radial_velocity_error.to_numpy(float),
                     res.radial_velocity_single_error.to_numpy(float)], np.nan)
    res["radial_velocity_gaia_dr4"] = rvb; res["radial_velocity_error_gaia_dr4"] = rve
    res["rv_source_gaia_dr4"] = pd.array(choice, dtype="string")
    u = gmeta.get("radial_velocity", ("km.s**-1", ""))[0]
    meta["radial_velocity_gaia_dr4"] = (u, "Best Gaia DR4 radial velocity of the star (source: rv_source_gaia_dr4). For "
                                        "orbit-fitted binaries ESA's value may be the systemic velocity: see radial_velocity_origin")
    meta["radial_velocity_error_gaia_dr4"] = (u, "Error of radial_velocity_gaia_dr4")
    meta["rv_source_gaia_dr4"] = (None, "Where radial_velocity_gaia_dr4 comes from: duplicate_entry (valid "
                                  "radial_velocity_single of the duplicate entry, gaiadr4_duplicate_source_id; preferred when "
                                  "that entry carries the photometry); gaia_source (ESA radial_velocity of the counterpart); "
                                  "all_source_rvs (the counterpart's valid radial_velocity_single)")
    res = res.drop(columns=["phot_g_mean_mag", "bp_rp", "radial_velocity", "radial_velocity_error"])
    rvs_stats = rd("vari_rad_vel_statistics", ["sobject_id", "std_dev_over_rms_err_rv"]).set_index("sobject_id")
    res = res.join(rvs_stats, how="left")
    meta["std_dev_over_rms_err_rv"] = (None, "vari_rad_vel_statistics: " +
                                       gaia_fields(T / "vari_rad_vel_statistics.parquet").get("std_dev_over_rms_err_rv", (None, ""))[1])
    fl = rd("all_source_flags", ["sobject_id", "non_single_star"]).set_index("sobject_id")
    res = res.join(fl, how="left")
    meta["non_single_star"] = (None, "all_source_flags: " + gaia_fields(T / "all_source_flags.parquet")["non_single_star"][1]
                               + " (bitmask; see DR4 data model)")

    # --- NSS two-body orbit ---------------------------------------------------------------------------
    pref = {t: i for i, t in enumerate(dc["nss_preference"])}
    nss["_adopt"] = nss.adopted_in_gaia_source.fillna(False).astype(bool)
    nss["_rank"] = nss.solution_type.map(pref).fillna(len(pref))
    best = nss.sort_values(["sobject_id", "_adopt", "_rank"], ascending=[True, False, True]).drop_duplicates("sobject_id")
    best = best.set_index("sobject_id")
    grp = nss.groupby("sobject_id")
    res["nss_n_solutions"] = grp.size().reindex(res.index).fillna(0).astype("int16")
    res["nss_solution_types"] = grp.solution_type.apply(lambda s: ";".join(s)).reindex(res.index)
    nmeta = gaia_fields(T / "nss_two_body_orbit.parquet")
    for src, dst in [("solution_type", "nss_solution_type"), ("adopted_in_gaia_source", "nss_adopted_in_gaia_source"),
                     ("period", "nss_period"), ("period_error", "nss_period_error"),
                     ("eccentricity", "nss_eccentricity"), ("eccentricity_error", "nss_eccentricity_error"),
                     ("inclination", "nss_inclination"), ("semi_major_axis", "nss_semi_major_axis"),
                     ("significance", "nss_significance")]:
        res[dst] = best[src].reindex(res.index)
        u, d = nmeta.get(src, (None, "flag added by tables_flags.py"))
        meta[dst] = (u, f"nss_two_body_orbit (row chosen per star, see nss_solution_type): {d}")
    meta["nss_n_solutions"] = (None, "Number of nss_two_body_orbit rows (solutions) for this star")
    meta["nss_solution_types"] = (None, "All nss_two_body_orbit solution types for this star, ';'-joined")
    sb = nss[nss.semi_amplitude_primary.notna()].sort_values(["sobject_id", "_rank"]).drop_duplicates("sobject_id")
    sb = sb.set_index("sobject_id")
    for src, dst in [("solution_type", "nss_sb_solution_type"), ("semi_amplitude_primary", "nss_k1"),
                     ("semi_amplitude_primary_error", "nss_k1_error"), ("semi_amplitude_secondary", "nss_k2"),
                     ("semi_amplitude_secondary_error", "nss_k2_error"), ("center_of_mass_velocity", "nss_gamma"),
                     ("center_of_mass_velocity_error", "nss_gamma_error"), ("period", "nss_sb_period")]:
        res[dst] = sb[src].reindex(res.index)
        u, d = nmeta.get(src, (None, ""))
        meta[dst] = (u, f"nss_two_body_orbit, spectroscopic row (nss_sb_solution_type): {d}")

    # --- other binary tables --------------------------------------------------------------------------
    def member(t, cols, rename, label):
        d = rd(t, ["sobject_id"] + cols).drop_duplicates("sobject_id").set_index("sobject_id")
        tm = gaia_fields(T / f"{t}.parquet")
        res[f"in_{t}"] = res.index.isin(d.index)
        meta[f"in_{t}"] = (None, f"Star has a row in {t}")
        for c in cols:
            res[rename.get(c, c)] = d[c].reindex(res.index)
            u, desc = tm.get(c, (None, ""))
            meta[rename.get(c, c)] = (u, f"{t}: {desc}")
    member("nss_acceleration_astro", ["solution_type"], {"solution_type": "nss_accel_solution_type"}, "")
    member("nss_non_linear_spectro", ["solution_type"], {"solution_type": "nss_nonlinear_solution_type"}, "")
    member("nss_multiple_orbits", [], {}, "")
    member("rvs_two_body_orbit", ["period", "period_error", "eccentricity", "semi_amplitude_primary",
                                  "center_of_mass_velocity"],
           {"period": "rvs_orbit_period", "period_error": "rvs_orbit_period_error",
            "eccentricity": "rvs_orbit_eccentricity", "semi_amplitude_primary": "rvs_orbit_k1",
            "center_of_mass_velocity": "rvs_orbit_gamma"}, "")
    eb = rd("vari_eclipsing_binary", ["sobject_id", "frequency"]).set_index("sobject_id")
    res["in_vari_eclipsing_binary"] = res.index.isin(eb.index)
    res["eb_period"] = (1.0 / eb.frequency).reindex(res.index)
    meta["in_vari_eclipsing_binary"] = (None, "Star has a row in vari_eclipsing_binary")
    meta["eb_period"] = ("d", "vari_eclipsing_binary: 1 / frequency (orbital period of the light-curve model)")
    ms = rd("nss_masses", ["sobject_id", "m1", "m2", "m2_lower", "m2_upper", "fluxratio", "combination_method"])
    ms["_two"] = ms.m2_lower.notna() & ms.m2_upper.notna()
    ms = ms.sort_values(["sobject_id", "_two"], ascending=[True, False], kind="stable").drop_duplicates("sobject_id")
    ms = ms.set_index("sobject_id")
    mm = gaia_fields(T / "nss_masses.parquet")
    for c in ["m1", "m2", "m2_lower", "m2_upper", "fluxratio", "combination_method"]:
        res[f"nss_{c}"] = ms[c].reindex(res.index)
        u, d = mm.get(c, (None, ""))
        meta[f"nss_{c}"] = (u, f"nss_masses (row with a two-sided m2 interval if any): {d}")
    for t, col in [("nss_resolved_pair", "nss_n_resolved_pairs"), ("optical_pair", "n_optical_pairs")]:
        n = rd(t, ["sobject_id"]).sobject_id.value_counts()
        res[col] = n.reindex(res.index).fillna(0).astype("int16")
        meta[col] = (None, f"Rows in {t} that involve this star (either role)")
    nb = read_parquet_pd(out_dir / prod("neighbours.parquet"),
                         columns=["sobject_id", "possible_blend", "nb_n_r2", "nb_n_r3", "nb_flux_ratio_r3",
                                  "nb_nearest_sep_arcsec", "nb_nearest_dg"]).set_index("sobject_id")
    res = res.join(nb, how="left")
    for c, (u, d) in {"possible_blend": (None, "DR4 neighbours within 3 arcsec add >= 10% of the star's G flux "
                                         f"({cfg['product_prefix']}_neighbours)"),
                      "nb_n_r2": (None, "DR4 neighbours within 2 arcsec"), "nb_n_r3": (None, "DR4 neighbours within 3 arcsec"),
                      "nb_flux_ratio_r3": (None, "Summed G flux of neighbours within 3 arcsec / star's G flux"),
                      "nb_nearest_sep_arcsec": ("arcsec", "Separation of the nearest DR4 neighbour (within 5 arcsec)"),
                      "nb_nearest_dg": ("mag", "G(nearest neighbour) - G(star)")}.items():
        meta[c] = (u, d)

    # --- evidence summary -----------------------------------------------------------------------------
    orbit = nss[~nss.solution_type.str.startswith("Pulsation")].sobject_id.unique()
    ev = {"nss_orbit": res.index.isin(orbit), "nss_acceleration": res.in_nss_acceleration_astro,
          "nss_nonlinear_rv": res.in_nss_non_linear_spectro, "nss_multiple_orbits": res.in_nss_multiple_orbits,
          "rvs_orbit": res.in_rvs_two_body_orbit, "eclipsing_binary": res.in_vari_eclipsing_binary,
          "rv_assumed_sb2": res.rv_assumed_sb2.fillna(False).astype(bool),
          "resolved_pair": res.nss_n_resolved_pairs > 0, "gaiadr4_duplicate_pair": res.gaiadr4_duplicate_source_id.notna().to_numpy(bool), "possible_blend": res.possible_blend.fillna(False).astype(bool)}
    evm = pd.DataFrame({k: np.asarray(v, bool) for k, v in ev.items()}, index=res.index)
    res["n_binary_evidence"] = evm.sum(axis=1).astype("int16")
    names = np.array(list(ev))
    res["binary_evidence"] = [";".join(names[r]) for r in evm.to_numpy()]
    meta["n_binary_evidence"] = (None, "Number of entries in binary_evidence")
    meta["binary_evidence"] = (None, "Gaia binary products this star is in: nss_orbit (non-Pulsation two-body "
                               "solution), nss_acceleration, nss_nonlinear_rv, nss_multiple_orbits, rvs_orbit, "
                               "eclipsing_binary, rv_assumed_sb2, resolved_pair, gaiadr4_duplicate_pair (DR4 published the star twice: "
                               "gaiadr4_duplicate_source_id), possible_blend. No thresholds on raw values")

    # --- write ----------------------------------------------------------------------------------------
    res = res.reset_index()
    for c in res.columns:  # tidy dtypes: object columns holding only booleans/None -> nullable boolean, others -> string
        if res[c].dtype == object and c not in ("binary_evidence",):
            vals = res[c].dropna()
            if len(vals) and vals.map(lambda x: isinstance(x, (bool, np.bool_))).all():
                res[c] = res[c].astype("boolean")  # 2026-12-05: rv_assumed_sb2 etc. were published as "True"/"False" strings
            else:
                res[c] = res[c].astype("string")
    for c in ["sobject_id", "gaiadr3_source_id", "gaiadr4_source_id"]:
        res[c] = res[c].astype("Int64")
    assert len(res) == n_all and res.sobject_id.is_unique
    for c in ["rv_assumed_sb2", "radial_velocity_single_is_valid", "has_systemic_rv", "nss_adopted_in_gaia_source", "possible_blend"]:
        assert str(res[c].dtype) in ("boolean", "bool"), f"{c} is {res[c].dtype}, not boolean"
    assert (res.set_index("sobject_id").gaiadr4_source_id.dropna() ==
            m.set_index("sobject_id").gaiadr4_source_id.dropna()).all()
    t = pa.Table.from_pandas(res, preserve_index=False)
    t = t.cast(pa.schema([pa.field(f.name, pa.int16() if f.type == pa.int8() else
                                   (pa.string() if f.type == pa.large_string() else f.type)) for f in t.schema]))
    missing = [c for c in t.column_names if c not in meta]
    assert not missing, f"no description: {missing}"
    desc = (f"{cfg['galah_release']} x Gaia DR4: one row per GALAH spectrum with 6D phase-space inputs and binarity indicators "
            "(galah_gaia_dr4 scripts/dynamics_binarity.py). Epoch J2017.5.")
    md = {VOT_KEY: votable_header(t, meta, prod("dynamics_binarity", cfg), desc),
          b"IVOA.VOTable-Parquet.version": b"1.0"}
    t = t.replace_schema_metadata(md)
    f = out_dir / prod("dynamics_binarity.parquet")
    pq.write_table(t, f, compression="zstd")
    counts = {"rows": len(res), "astrometry_source": {str(k): int(v) for k, v in res.astrometry_source.value_counts(dropna=False).items()},
              "rv_source_gaia_dr4": {str(k): int(v) for k, v in res.rv_source_gaia_dr4.value_counts(dropna=False).items()},
              "photometry_source_gaia_dr4": {str(k): int(v) for k, v in res.photometry_source_gaia_dr4.value_counts(dropna=False).items()},
              "rv_single_invalid_not_filled": n_invalid_not_filled,
              "n_binary_evidence": {str(k): int(v) for k, v in res.n_binary_evidence.value_counts().sort_index().items()},
              "evidence": {k: int(v.sum()) for k, v in evm.items()}}
    write_sidecar(f, description=desc, rules=__doc__.split("Rules")[1].split("Usage")[0].strip(),
                  nss_preference=dc["nss_preference"], counts=counts, ref_epoch=2017.5,
                  columns={c: {"unit": meta[c][0], "description": meta[c][1]} for c in t.column_names})
    print(f"wrote {f}: {t.num_rows:,} rows x {t.num_columns} columns, {f.stat().st_size / 1e6:.0f} MB")
    import json
    print(json.dumps(counts, indent=1, default=str))


if __name__ == "__main__":
    main()
