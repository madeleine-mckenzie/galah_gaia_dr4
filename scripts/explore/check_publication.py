"""Verify galah_dr4_allstar_gaiadr4 against the allstar FITS and the dynamics table (diagnostic)."""
import numpy as np, pyarrow.parquet as pq, pyarrow as pa
from astropy.io import fits
from galah_dr4x.common import load_config, path, read_parquet_pd
from galah_dr4x.common import VOT_KEY
cfg = load_config(); gv = load_config("config/galah_validation.yaml"); out = path(cfg["output_dir"])
t = pq.read_table(out / "galah_dr4_allstar_gaiadr4.parquet")
print("schema ids:", t.schema.field("gaiadr3_source_id").type, t.schema.field("gaiadr4_source_id").type, "VOTable" , VOT_KEY in t.schema.metadata)
d = fits.open(path(gv["allstar"]), memmap=True)[1].data
swapped = {"phot_g_mean_mag", "bp_rp", "ruwe", "parallax", "parallax_error", "rv_gaia_dr3", "e_rv_gaia_dr3"}
bad = []
for n in d.columns.names:
    if n in swapped: continue
    a = np.asarray(d[n]); b = t[n].to_numpy(zero_copy_only=False)
    if a.dtype.kind in "SU":
        ok = (np.char.rstrip(a.astype(str)) == b.astype(str)).all()
    elif a.dtype.kind == "f":
        ok = np.array_equal(a.astype(a.dtype.newbyteorder("=")), b, equal_nan=True)
    else:
        ok = (a == b).all()
    if not ok: bad.append(n)
print("GALAH columns identical to allstar:", len(d.columns.names) - len(swapped) - len(bad), "differ:", bad)
dyn = read_parquet_pd(out / "galah_dr4_gaia_dr4_dynamics_binarity.parquet").set_index("sobject_id")
p = read_parquet_pd(out / "galah_dr4_allstar_gaiadr4.parquet", ["sobject_id", "gaiadr4_source_id", "phot_g_mean_mag", "parallax", "rv_gaia_dr4", "ra_gaia_dr4", "nss_period"]).set_index("sobject_id")
dd = dyn.loc[p.index]
for a, b in [("gaiadr4_source_id", "gaiadr4_source_id"), ("phot_g_mean_mag", "phot_g_mean_mag"), ("parallax", "parallax"), ("rv_gaia_dr4", "radial_velocity"), ("ra_gaia_dr4", "ra"), ("nss_period", "nss_period")]:
    x, y = p[a], dd[b]
    print(f"{a} == dynamics {b}:", bool(((x == y) | (x.isna() & y.isna())).all()))
g3 = np.asarray(d["phot_g_mean_mag"], float); print("median G(DR3) - G(DR4):", np.nanmedian(g3 - p.phot_g_mean_mag.values.astype(float)))
print(p.loc[[141102003801353, 150210005801171, 210115002201239]].to_string())
# the FITS copy: swapped columns must hold DR4 values (same as the Parquet), not GALAH's DR3 values
from astropy.io import fits as F
fd = F.open(path(cfg["output_dir"]).parent / "output_fits" / "galah_dr4_allstar_gaiadr4.fits", memmap=True)[1]
for n in ["phot_g_mean_mag", "bp_rp", "ruwe", "parallax", "parallax_error", "rv_gaia_dr4", "e_rv_gaia_dr4"]:
    x = np.asarray(fd.data[n], float); y = t[n].to_numpy(zero_copy_only=False).astype(np.asarray(fd.data[n]).dtype).astype(float)
    old = {"rv_gaia_dr4": "rv_gaia_dr3", "e_rv_gaia_dr4": "e_rv_gaia_dr3"}.get(n, n)
    print(f"FITS {n}: equals Parquet (DR4) {np.array_equal(x, y, equal_nan=True)}; equals GALAH DR3 {np.array_equal(x, np.asarray(d[old], float), equal_nan=True)}")
