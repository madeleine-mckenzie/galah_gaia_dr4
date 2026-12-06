"""301 close pairs (unchanged_bright_neighbour): bound or projected? Parallax / pm consistency of the two components,
DR4 nss_resolved_pair membership, and the chance of a projected neighbour that close (local source density)."""
import numpy as np, pandas as pd
from galah_dr4x.common import load_config, path, read_parquet_pd
gv = load_config("config/galah_validation.yaml"); cfg = load_config(); out = path(cfg["output_dir"])
b = pd.read_parquet(path(gv["interim_dir"]) / "bright_neighbour_witnesses.parquet")
both = b.C_parallax.notna() & b.B_parallax.notna()
dpl = (b.C_parallax - b.B_parallax).abs() / np.hypot(b.C_parallax_error, b.B_parallax_error)
dpm = np.hypot(b.C_pmra - b.B_pmra, b.C_pmdec - b.B_pmdec)
pm = np.hypot(b.C_pmra, b.C_pmdec)
print(f"pairs {len(b)}; both components have a parallax: {both.sum()} (5/6-param astrometry)")
print(f"  parallaxes agree within 3 sigma: {(dpl[both] < 3).mean():.2f}; within 5 sigma: {(dpl[both] < 5).mean():.2f}")
print(f"  pm difference < 2 mas/yr: {(dpm[both] < 2).mean():.2f}; median pm difference {dpm[both].median():.2f} mas/yr; median total pm {pm[both].median():.1f}")
print(f"  common parallax & pm (3 sigma, < 2 mas/yr): {((dpl < 3) & (dpm < 2))[both].mean():.2f}")
print("  separation quantiles [arcsec]:", b.B_minus_C_sep.quantile([.1, .5, .9]).round(3).tolist())
bl = read_parquet_pd(out / "galah_dr4_gaia_dr4_blends.parquet", ["sobject_id", "nb_source_id", "in_dr4_nss_resolved_pair", "in_dr4_optical_pair"])
x = b[["sobject_id", "bright_source_id"]].merge(bl, left_on=["sobject_id", "bright_source_id"], right_on=["sobject_id", "nb_source_id"], how="left")
print("  in DR4 nss_resolved_pair:", int(x.in_dr4_nss_resolved_pair.fillna(False).sum()), "| in DR4 optical_pair:", int(x.in_dr4_optical_pair.fillna(False).sum()),
      "| found in blends table:", int(x.nb_source_id.notna().sum()))
nb = read_parquet_pd(out / "galah_dr4_gaia_dr4_neighbours.parquet", ["sobject_id", "nb_n_r5"]).set_index("sobject_id")
n5 = nb.nb_n_r5.reindex(b.sobject_id).fillna(0).values
# expected number of chance neighbours within the pair separation, from the 5" neighbour count (uniform density)
exp = (n5 / (np.pi * 5 ** 2)) * np.pi * b.B_minus_C_sep.values ** 2
print(f"  expected chance neighbours within the pair separation: total over 301 pairs {exp.sum():.2f} (median per star {np.median(exp):.4f})")
