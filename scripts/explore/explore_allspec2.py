import pandas as pd, numpy as np
sp = pd.read_parquet("data/interim/galah/allspec.parquet", columns=["flag_sp","rv_comp_1","rv_gaia_dr3","e_rv_comp_1","snr_px_ccd3"])
sp = sp[sp.rv_gaia_dr3.notna() & (sp.snr_px_ccd3 >= 10) & (sp.e_rv_comp_1 <= 5)]
f = sp.flag_sp.to_numpy(np.int64); o = (sp.rv_comp_1 - sp.rv_gaia_dr3).abs().to_numpy() > 10
print("n", len(sp), "outlier rate", o.mean().round(4))
for b in range(31):
    s = ((f >> b) & 1) == 1
    if s.mean() > 0.001: print(f"bit {b:2d}: set in {s.mean():.4f} of spectra; outlier rate if set {o[s].mean():.3f}, if not {o[~s].mean():.3f}")
