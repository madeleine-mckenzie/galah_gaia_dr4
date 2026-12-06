"""Step 3a: read the GALAH input, flag untrustworthy DR3 ids / positions, write a Parquet copy.

Light (917k rows); runs in a minute. Output: <interim_dir>/galah_input.parquet (+ .json sidecar).
Flags (see docs/galah_input_checks.md):
  has_dr3_id      gaiadr3_source_id > 0
  id_pos_sep_arcmin  distance from (ra, dec) to the centre of the id's level-12 HEALPix cell
  id_far          id_pos_sep_arcmin > input_checks.id_position_far_arcmin
  position_bad    row is in a field (>= min_field_rows rows) where >= bad_position_field_fraction
                  of rows are id_far (ids kept, positions not used), or position_bad_tmass
  name_vs_pos_arcsec / name_vs_id_arcmin   the position in the 2MASS designation (J2000) vs GALAH ra/dec and vs
                  the id's HEALPix cell centre: a third witness when id and position disagree
  position_bad_tmass  id_far, the 2MASS name is near the id (<= id_position_far_arcmin) and far from the GALAH
                  position (> tmass_position_wrong_arcsec): the position is wrong, not the id
  id_bad          id_far and not position_bad (id not used)
  use_id          has_dr3_id and not id_bad
  use_position    not position_bad
"""
import argparse
import numpy as np, pyarrow as pa, pyarrow.parquet as pq
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy_healpix import HEALPix
from galah_dr4x.common import load_config, path, tmass_name_pos, write_sidecar


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/xmatch.yaml")
    a = ap.parse_args()
    cfg = load_config(a.config)
    chk = cfg["input_checks"]
    src = path(cfg["galah_input"])
    t = Table.read(src, hdu=1)
    n = len(t)

    sobject_id = np.asarray(t["sobject_id"], dtype=np.int64)
    dr3 = np.asarray(t["gaiadr3_source_id"], dtype=np.int64)
    ra = np.asarray(t["ra"], dtype=float)
    dec = np.asarray(t["dec"], dtype=float)
    g = np.ma.filled(t["phot_g_mean_mag"].astype(float), np.nan)
    bprp = np.ma.filled(t["bp_rp"].astype(float), np.nan)
    tmass = np.char.strip(np.asarray(t["tmass_id"]).astype(str))
    # epoch of ra/dec: per row if the input has pos_epoch (GALAH DR3: Gaia DR2 J2015.5, 2MASS J2000 without an id),
    # else position_match.galah_epoch for every row
    pos_epoch = (np.asarray(t["pos_epoch"], dtype=float) if "pos_epoch" in t.colnames
                 else np.full(n, float(cfg["position_match"]["galah_epoch"])))
    assert len(np.unique(sobject_id)) == n, "sobject_id not unique"

    has_id = dr3 > 0
    hp = HEALPix(nside=2**12, order="nested")
    lon, lat = hp.healpix_to_lonlat(np.where(has_id, dr3, 0) >> 35)
    sep = SkyCoord(ra * u.deg, dec * u.deg).separation(SkyCoord(lon, lat)).arcmin
    sep = np.where(has_id, sep, np.nan)
    far = has_id & (sep > chk["id_position_far_arcmin"])

    field = sobject_id // 1000
    fu, inv, cnt = np.unique(field, return_inverse=True, return_counts=True)
    far_frac = np.bincount(inv, weights=far.astype(float)) / cnt
    field_bad = (far_frac >= chk["bad_position_field_fraction"]) & (cnt >= chk["min_field_rows"])
    # 2MASS designation as arbiter for single far rows (2026-12-05: two G~6-7 stars in field 140807 whose GALAH
    # position is 65-78 deg from their 2MASS name while the name sits on the DR3 id)
    nra, ndec = tmass_name_pos(tmass)
    has_name = np.isfinite(nra)
    nn = np.where(has_name, nra, 0.0), np.where(has_name, ndec, 0.0)
    name_vs_pos = np.where(has_name, SkyCoord(nn[0] * u.deg, nn[1] * u.deg).separation(SkyCoord(ra * u.deg, dec * u.deg)).arcsec, np.nan)
    name_vs_id = np.where(has_name & has_id, SkyCoord(nn[0] * u.deg, nn[1] * u.deg).separation(SkyCoord(lon, lat)).arcmin, np.nan)
    position_bad_tmass = far & ~field_bad[inv] & (name_vs_id <= chk["id_position_far_arcmin"]) \
        & (name_vs_pos > chk["tmass_position_wrong_arcsec"])
    position_bad = field_bad[inv] | position_bad_tmass
    id_bad = far & ~position_bad
    use_id = has_id & ~id_bad
    use_position = ~position_bad

    out = pa.table({
        "sobject_id": pa.array(sobject_id, pa.int64()),
        "tmass_id": tmass,
        # nullable int64: rows without an id get null rather than 0/-1
        "gaiadr3_source_id": pa.array(np.where(has_id, dr3, 0), pa.int64(), mask=~has_id),
        "ra": ra, "dec": dec, "pos_epoch": pos_epoch, "phot_g_mean_mag": g, "bp_rp": bprp,
        "has_dr3_id": has_id, "id_pos_sep_arcmin": sep, "id_far": far,
        "name_ra": nra, "name_dec": ndec, "name_vs_pos_arcsec": name_vs_pos, "name_vs_id_arcmin": name_vs_id,
        "position_bad_tmass": position_bad_tmass, "position_bad": position_bad, "id_bad": id_bad, "use_id": use_id, "use_position": use_position,
    })
    od = path(cfg["interim_dir"]); od.mkdir(parents=True, exist_ok=True)
    f = od / "galah_input.parquet"
    pq.write_table(out, f)
    counts = {
        "rows": n, "has_dr3_id": int(has_id.sum()), "id_far": int(far.sum()),
        "position_bad": int(position_bad.sum()), "position_bad_fields": int(field_bad.sum()),
        "position_bad_tmass": int(position_bad_tmass.sum()), "id_bad": int(id_bad.sum()), "use_id": int(use_id.sum()),
        "need_position_match": int((~use_id & use_position).sum()),
        "unusable_no_id_no_position": int((~use_id & ~use_position).sum()),
    }
    write_sidecar(f, input=str(src), config=cfg["_config_path"], input_checks=chk, counts=counts)
    for k, v in counts.items():
        print(f"{k:28s} {v}")


if __name__ == "__main__":
    main()
