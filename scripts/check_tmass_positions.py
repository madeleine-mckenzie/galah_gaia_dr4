"""Input check: the position encoded in each 2MASS designation vs the GALAH ra/dec vs the GALAH DR3 id.

A 2MASS designation hhmmssss+ddmmsss is the J2000 position truncated (not rounded) to 0.01 s in RA and 0.1" in Dec
(2MASS designation convention; TODO cite the exact Explanatory Supplement section - not verified here. The data
themselves show it: see the name_vs_pos quantiles printed below),
so it is an independent, third witness of where the star is:
  name_vs_pos   arcsec between the designation position and GALAH ra/dec
  name_vs_id    arcmin between the designation position and the DR3 id's level-12 HEALPix cell centre
                (same proxy as xmatch_prep.py id_pos_sep_arcmin; cells are ~0.86' across)
Writes <galah interim>/tmass_position_check.parquet and prints the disagreements. Diagnostic: changes nothing.

Usage: python scripts/check_tmass_positions.py
"""
import re
import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix
from galah_dr4x.common import load_config, path, read_parquet_pd, write_sidecar

NAME = re.compile(r"^(\d\d)(\d\d)(\d\d)(\d\d)([+-])(\d\d)(\d\d)(\d\d)(\d)$")


def name_pos(t):
    m = NAME.match(t)
    if not m:
        return np.nan, np.nan
    h, mi, s, cs, sg, d, dm, ds, dds = m.groups()
    ra = 15 * (int(h) + int(mi) / 60 + (int(s) + int(cs) / 100) / 3600)
    dec = int(d) + int(dm) / 60 + (int(ds) + int(dds) / 10) / 3600
    return ra, (-dec if sg == "-" else dec)


def main():
    cfg = load_config(); gv = load_config("config/galah_validation.yaml")
    g = read_parquet_pd(path(cfg["interim_dir"]) / "galah_input.parquet")
    p = np.array([name_pos(t) for t in g.tmass_id.astype(str)])
    g["name_ra"], g["name_dec"] = p[:, 0], p[:, 1]
    ok = np.isfinite(g.name_ra.values)
    g["name_vs_pos_arcsec"] = np.nan
    pos_ok = ok & np.isfinite(g.ra.values) & ~((g.ra == 0) & (g.dec == 0)).to_numpy()
    g.loc[pos_ok, "name_vs_pos_arcsec"] = SkyCoord(g.name_ra.values[pos_ok] * u.deg, g.name_dec.values[pos_ok] * u.deg).separation(
        SkyCoord(g.ra.values[pos_ok] * u.deg, g.dec.values[pos_ok] * u.deg)).arcsec
    hp = HEALPix(nside=2**12, order="nested")
    has = g.gaiadr3_source_id.notna().to_numpy() & ok
    ids = g.loc[has, "gaiadr3_source_id"].astype(np.int64).to_numpy()
    lon, lat = hp.healpix_to_lonlat(ids >> 35)
    g["name_vs_id_arcmin"] = np.nan
    g.loc[has, "name_vs_id_arcmin"] = SkyCoord(g.name_ra.values[has] * u.deg, g.name_dec.values[has] * u.deg).separation(
        SkyCoord(lon, lat)).arcmin
    far_pos = g.name_vs_pos_arcsec > 5          # GALAH position not at the 2MASS star
    far_id = g.name_vs_id_arcmin > 5            # DR3 id not near the 2MASS star (same threshold as id_far)
    print("rows", len(g), "valid 2MASS names", int(ok.sum()))
    print("name_vs_pos arcsec quantiles", g.name_vs_pos_arcsec.quantile([.5, .9, .99, .999, 1]).round(3).tolist())
    print(pd.crosstab(far_pos.rename("name far from GALAH position"), far_id.rename("name far from DR3 id")).to_string())
    print("\nagainst the input-check verdicts (position_bad / id_bad):")
    print(pd.crosstab([g.position_bad, g.id_bad], [far_pos.rename("name far from pos"), far_id.rename("name far from id")]).to_string())
    odd = g[(g.id_bad & ~far_id & far_pos) | (g.position_bad & far_id) | (~g.position_bad & far_pos & ok) | (~g.id_bad & g.has_dr3_id & far_id)]
    cols = ["sobject_id", "tmass_id", "gaiadr3_source_id", "ra", "dec", "name_ra", "name_dec", "name_vs_pos_arcsec", "name_vs_id_arcmin",
            "id_pos_sep_arcmin", "position_bad", "id_bad", "phot_g_mean_mag"]
    print(f"\nrows where the 2MASS name contradicts the input-check verdict: {len(odd)}")
    print(odd[cols].to_string(max_rows=80))
    f = path(gv["interim_dir"]) / "tmass_position_check.parquet"
    g[["sobject_id", "tmass_id", "name_ra", "name_dec", "name_vs_pos_arcsec", "name_vs_id_arcmin", "position_bad", "id_bad"]].to_parquet(f, index=False)
    write_sidecar(f, rows=len(g), contradicting=len(odd))


if __name__ == "__main__":
    main()
