"""Close pairs (corrections unchanged_bright_neighbour / close_pair_brighter): are the two DR4 components two stars, or
one star published twice? Compares their G/BP/RP transit counts with ordinary matches (2026-12-05: they share the
observations, C + B ~ one star, but the fainter one is not faint because of fewer transits). Diagnostic only."""
import numpy as np, pandas as pd
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import load_config, path, read_parquet_pd
cfg=load_config(); out=path(cfg["output_dir"]); root=M.root(cfg["dr4_root"])
c=read_parquet_pd(out/"galah_dr4_gaia_dr4_match_corrections.parquet")
b=c[c.correction.isin(["unchanged_bright_neighbour","close_pair_brighter"])]
C=b.old_gaiadr4_source_id.astype(np.int64).to_numpy(); B=b.bright_source_id.astype(np.int64).to_numpy()
cols=["source_id","phot_g_mean_mag","phot_g_n_obs","phot_bp_n_obs","phot_rp_n_obs","phot_g_mean_flux_over_error"]
t,_=M.fetch(root,"AllSourcePhotometry",np.r_[C,B],None); cols=[x for x in cols if x in t.column_names]
t=t.select(cols).to_pandas().drop_duplicates("source_id").set_index("source_id")
tc,tb=t.reindex(C),t.reindex(B)
# control: ordinary same-id matches, random 2000
m=read_parquet_pd(out/"galah_dr4_gaia_dr4_match.parquet",["gaiadr4_source_id","correction","same_id_as_dr3"])
ctl=m[m.correction.isna()&m.same_id_as_dr3.fillna(False)].gaiadr4_source_id.dropna().astype(np.int64).sample(2000,random_state=1).to_numpy()
k,_=M.fetch(root,"AllSourcePhotometry",ctl,cols); k=k.to_pandas()
for q in ["phot_g_n_obs","phot_bp_n_obs","phot_rp_n_obs"]:
    print(f"{q}: C median {tc[q].median():.0f}, B median {tb[q].median():.0f}, C+B {np.nanmedian(tc[q].values+tb[q].values):.0f}, control {k[q].median():.0f}")
f=tc.phot_g_n_obs.values/(tc.phot_g_n_obs.values+tb.phot_g_n_obs.values)
print("fraction of G transits on C: 10/50/90%", np.nanpercentile(f,[10,50,90]).round(2))
dm=tc.phot_g_mean_mag.values-tb.phot_g_mean_mag.values
print("corr(dm, transit fraction on C):", np.corrcoef(dm[np.isfinite(f)], f[np.isfinite(f)])[0,1].round(2))
for lo,hi in [(0,0.1),(0.1,0.3),(0.3,0.5),(0.5,1)]:
    s=(dm>lo)&(dm<=hi); print(f"dm ({lo},{hi}]: n {s.sum()}, median G transits C {np.nanmedian(tc.phot_g_n_obs.values[s]):.0f} B {np.nanmedian(tb.phot_g_n_obs.values[s]):.0f}")
