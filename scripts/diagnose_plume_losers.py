"""Diagnostic for the G plume: preferred entries (astrometric_duplicate_source_id) of the bright DR4 duplication
losers found near plume stars by diagnose_g_plume.py. Writes data/interim/xmatch/plume_loser_preferred.parquet."""
import pandas as pd, numpy as np
from galah_dr4x import dr4_mirror as M
from galah_dr4x.common import load_config, read_parquet_pd
cfg=load_config(); root=M.root(cfg["dr4_root"])
d=read_parquet_pd("data/interim/xmatch/plume_diagnosis.parquet")
L=d[d.dup_loser.fillna(False).astype(bool) & (d.astrometric_duplicate_source_id!=d.gaiadr4_source_id).fillna(True)].copy()
print("loser bright sources not the match's own loser:", len(L), L.group.value_counts().to_dict())
P=L.astrometric_duplicate_source_id.astype(np.int64).unique()
a,_=M.fetch(root,"AllSourceAstrometry",P,["source_id","ra","dec","in_gaia_source","quality_flag","ruwe","astrometric_params","pmra","pmdec","parallax"])
p,_=M.fetch(root,"AllSourcePhotometry",P,["source_id","phot_g_mean_mag","bp_rp"])
g,_=M.fetch(root,"gc_2rh",P,["source_id","phot_g_mean_mag","bp_rp","astrometry_origin","ruwe"])
a=a.to_pandas().set_index("source_id"); p=p.to_pandas().set_index("source_id"); g=g.to_pandas().set_index("source_id") if g is not None else pd.DataFrame()
L=L.join(a.add_prefix("P_"),on="astrometric_duplicate_source_id").join(p.add_prefix("Pph_"),on="astrometric_duplicate_source_id").join(g.add_prefix("Pgs_"),on="astrometric_duplicate_source_id")
def sep(r1,d1,r2,d2):
    return np.degrees(np.arccos(np.clip(np.sin(np.radians(d1))*np.sin(np.radians(d2))+np.cos(np.radians(d1))*np.cos(np.radians(d2))*np.cos(np.radians(r1-r2)),-1,1)))*3600
L["P_sep_L"]=sep(L.ra,L.dec,L.P_ra,L.P_dec)
L["P_dg_galah"]=L.Pph_phot_g_mean_mag-L.phot_g_mean_mag
L["P_gs_dg_galah"]=L.Pgs_phot_g_mean_mag-L.phot_g_mean_mag
used=set(read_parquet_pd("data/output/galah_dr4_gaia_dr4_match.parquet",["gaiadr4_source_id"]).gaiadr4_source_id.dropna().astype(np.int64))
L["P_is_galah_counterpart"]=L.astrometric_duplicate_source_id.astype(np.int64).isin(used)
print(L.groupby("group").agg(n=("sobject_id","size"),P_in_gs=("P_in_gaia_source","mean"),P_has_g=("Pph_phot_g_mean_mag",lambda x:x.notna().mean()),
  P_gs_has_g=("Pgs_phot_g_mean_mag",lambda x:x.notna().mean()),P_galah=("P_is_galah_counterpart","sum")).to_string())
print("P_sep_L quantiles", L.P_sep_L.quantile([0,.5,.9,1]).round(4).tolist())
print("|P G - galah G| < 0.3 (all_source phot):", (L.P_dg_galah.abs()<0.3).sum(), " (gaia_source phot):", (L.P_gs_dg_galah.abs()<0.3).sum(), " P no G anywhere:", (L.Pph_phot_g_mean_mag.isna()&L.Pgs_phot_g_mean_mag.isna()).sum())
print("P astrometric_params:", L.P_astrometric_params.value_counts().to_dict(), " P quality_flag:", L.P_quality_flag.value_counts().to_dict())
print(L[["sobject_id","group","gaiadr4_source_id","bright_source_id","astrometric_duplicate_source_id","P_sep_L","sep_dr3_j2016","phot_g_mean_mag","g","Pph_phot_g_mean_mag","Pgs_phot_g_mean_mag","P_in_gaia_source","P_ruwe","P_is_galah_counterpart"]].head(12).to_string())
L.to_parquet("data/interim/xmatch/plume_loser_preferred.parquet")
