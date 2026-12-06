import pandas as pd, numpy as np
from galah_dr4x.common import read_parquet_pd
d = pd.read_parquet("data/interim/galah/validation_before.parquet")
m = read_parquet_pd("data/interim/xmatch/prev_match_b951ac1/galah_dr4_gaia_dr4_match.parquet",
    ["sobject_id","same_id_as_dr3","best_is_probable_match","match_angular_distance_mas","dr4_ruwe","dr4_astrometry_origin","n_candidates"])
d = d.merge(m, on="sobject_id")
d["absdg"] = d.g_diff_galah_minus_dr4_any.abs()
def prof(x, name):
    print(f"{name:28s} n={len(x):7d} same_id={x.same_id_as_dr3.fillna(False).mean():.3f} probable={x.best_is_probable_match.fillna(False).mean():.3f} "
          f"dist>100mas={(x.match_angular_distance_mas>100).mean():.3f} |dG|>0.3={(x.absdg>0.3).mean():.3f} "
          f"DR3ruwe>1.4={(x.galah_ruwe>1.4).mean():.3f} DR4binary={x.dr4_binary.mean():.3f} blend={x.possible_blend.fillna(False).mean():.3f} "
          f"galahRVvar={x.galah_rv_variable.mean():.3f} medG={x.galah_phot_g_mean_mag.median():.2f}")
mt = d[d.gaiadr4_source_id.notna()]
prof(mt, "all matched")
prof(mt[mt.plx_bad], "plx_bad")
prof(mt[mt.rv_dr4_odd], "rv_dr4_odd")
prof(mt[mt.hrd_bad], "hrd_bad")
prof(mt[mt.too_faint], "too_faint")
p = mt[mt.plx_bad]
print("plx_bad: |dplx| mas quantiles", (p.galah_parallax-p.parallax).abs().quantile([.1,.5,.9]).round(2).tolist(),
      "; plx_bad & |dG|>0.3 & not same id:", int(((p.absdg>0.3)&~p.same_id_as_dr3.fillna(False)).sum()))
r = mt[mt.rv_dr4_odd]
print("rv_dr4_odd: rv_source", r.rv_source.value_counts().to_dict(), "; |drv| q", r.drv.abs().quantile([.1,.5,.9]).round(1).tolist())
print("rv_dr4_odd & (|dG|>0.3 or not same id or dist>100):", int(((r.absdg>0.3)|~r.same_id_as_dr3.fillna(False)|(r.match_angular_distance_mas>100)).sum()))
print("DR4 rv_chisq_pvalue<0.01 among rv_dr4_odd:", (r.rv_chisq_pvalue<0.01).mean().round(3), " among all with RV:", (mt.rv_chisq_pvalue<0.01).mean().round(3))
