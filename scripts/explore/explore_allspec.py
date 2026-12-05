import pandas as pd, numpy as np
sp = pd.read_parquet("data/interim/galah/allspec.parquet", columns=["sobject_id","flag_sp","snr_px_ccd3","rv_comp_1","e_rv_comp_1","rv_comp_nr","rv_gaia_dr3","phot_g_mean_mag"])
print("e_rv quantiles", sp.e_rv_comp_1.quantile([.01,.5,.9,.99,.999]).round(3).tolist())
print("snr3 quantiles", sp.snr_px_ccd3.quantile([.01,.05,.5]).round(1).tolist())
print("flag_sp==0 frac", (sp.flag_sp==0).mean().round(3), "top flag_sp values", sp.flag_sp.value_counts().head(8).to_dict())
sp["snrb"]=pd.cut(sp.snr_px_ccd3,[-1e9,5,10,20,40,1e9])
d = sp.rv_comp_1 - sp.rv_gaia_dr3
sp["out"] = d.abs() > 10
print(sp.groupby("snrb").agg(n=("out","size"), out10=("out","mean"), erv=("e_rv_comp_1","median")).to_string())
sp["f0"]=sp.flag_sp==0
print(sp[sp.rv_gaia_dr3.notna()].groupby(["f0"]).agg(n=("out","size"), out10=("out","mean")).to_string())
# bits of flag_sp among outliers vs all
bits = {b: (((sp.flag_sp.astype(np.int64)>>b)&1)==1) for b in range(0,31)}
o = sp.out & sp.rv_gaia_dr3.notna()
print("bit: frac set among all / among |dRV|>10 outliers")
for b,v in bits.items():
    if v.mean()>0.001: print(b, round(v.mean(),4), round(v[o].mean(),4))
print("rv_comp_nr", sp.rv_comp_nr.value_counts().to_dict())
