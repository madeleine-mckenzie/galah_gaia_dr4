import pandas as pd, numpy as np
d = pd.read_parquet("data/interim/galah/validation_before.parquet")
st = pd.read_parquet("data/interim/galah/allstar.parquet", columns=["sobject_id","rv_gaia_dr3","e_rv_gaia_dr3"])
d = d.merge(st, on="sobject_id")
g = d[(d.rv_source=="gaia_source")]
u = g[g.rv_bad_unexplained]
print("gaia_source pairs", len(g), "unexplained", len(u))
# GALAH vs DR3 RV and DR4 vs DR3 RV for the unexplained
for name, x in [("all", g), ("unexplained", u)]:
    a = (x.galah_rv - x.rv_gaia_dr3).abs(); b = (x.radial_velocity - x.rv_gaia_dr3).abs()
    print(name, "has DR3 RV", x.rv_gaia_dr3.notna().mean().round(3),
          "| GALAH-DR3 >10:", (a>10).mean().round(3), "| DR4-DR3 >10:", (b>10).mean().round(3))
ua = u[u.rv_gaia_dr3.notna()]
cls = np.select([((ua.galah_rv-ua.rv_gaia_dr3).abs()<=10)&((ua.radial_velocity-ua.rv_gaia_dr3).abs()>10),
                 ((ua.galah_rv-ua.rv_gaia_dr3).abs()>10)&((ua.radial_velocity-ua.rv_gaia_dr3).abs()<=10)],
                ["GALAH=DR3, DR4 differs","DR3=DR4, GALAH differs"],"all three differ / other")
print(pd.Series(cls).value_counts().to_string())
f = u.galah_flag_sp.fillna(0).astype(np.int64).to_numpy(); fa = g.galah_flag_sp.fillna(0).astype(np.int64).to_numpy()
print("flag_sp==0: all", (fa==0).mean().round(3), "unexplained", (f==0).mean().round(3))
for b in [0,1,3,5,6,11,12,13]:
    print(f" bit {b}: all {((fa>>b)&1).mean():.3f} unexplained {((f>>b)&1).mean():.3f}")
print("single GALAH spectrum among unexplained:", (u.spec_n_rv<=1).mean().round(3), " all:", (g.spec_n_rv<=1).mean().round(3))
print("teff quantiles unexpl", u.galah_teff.quantile([.1,.5,.9]).round(0).tolist(), "all", g.galah_teff.quantile([.1,.5,.9]).round(0).tolist())
print("snr3 median unexpl", u.galah_snr_px_ccd3.median(), "all", g.galah_snr_px_ccd3.median())
print("|drv| quantiles unexpl", u.drv.abs().quantile([.1,.5,.9]).round(1).tolist())
print("possible_blend among unexpl", u.possible_blend.fillna(False).mean().round(3), "all", g.possible_blend.fillna(False).mean().round(3))
