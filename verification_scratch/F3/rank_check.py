import pandas as pd, yaml
R='/home/user/150-TWh-yr/'
W=yaml.safe_load(open(R+'params.yaml'))['scoring']['weights']
hr=pd.read_csv(R+'outputs/hub_ranking.csv')
col={'gravity_fraction':('gravity_fraction_share',1),'net_kwh_per_af':('net_kwh_per_af',0),'usd_per_af_p01':('usd_per_af_p01',0),
     'usd_per_af_p03':('usd_per_af_p03',0),'storage_gwh':('storage_gwh',1),'tunnel_km':('tunnel_km',0),
     'max_dam_height_ft':('max_new_dam_height_ft',0),'seismic':('seismic_qfault_km',0)}
s=0
for k,w in W.items():
    c,hb=col[k]; x=hr[c].astype(float); lo,hi=x.min(),x.max()
    n=(x-lo)/(hi-lo) if hb else (hi-x)/(hi-lo)
    s=s+w*n
s=s/sum(W.values())
hr['my_score']=s; hr['my_rank']=s.rank(ascending=False,method='min').astype(int)
print(hr[['scenario','score','my_score','rank','my_rank']].to_string())
print('max abs diff', (hr.score-hr.my_score).abs().max(), 'weights sum', sum(W.values()))
# hubs only
h=hr[hr.has_hub]
s2=0
for k,w in W.items():
    c,hb=col[k]; x=h[c].astype(float); lo,hi=x.min(),x.max()
    s2=s2+w*((x-lo)/(hi-lo) if hb else (hi-x)/(hi-lo))
print('hubs-only renormalised ranking:', list(h.assign(s=s2/sum(W.values())).sort_values('s',ascending=False)[['scenario']].scenario), (s2/sum(W.values())).round(3).tolist())
# cheapest hub at p03
print('cheapest hub p03', h.sort_values('usd_per_af_p03').scenario.iloc[0])
