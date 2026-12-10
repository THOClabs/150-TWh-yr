import json, yaml, csv
P=yaml.safe_load(open('params.yaml'))
def v(x):
    return x['mid'] if isinstance(x,dict) and 'mid' in x else (x['value'] if isinstance(x,dict) and 'value' in x else x)
r=v(P['costs']['discount_rate']); n=v(P['costs']['life_years'])
crf=r/(1-(1+r)**-n)
om_d=v(P['desal']['om_usd_per_af']); om_c=v(P['costs']['om_fraction_capex_conveyance'])
prices=P['power']['price_usd_per_kwh']
rank={row['scenario']:row for row in csv.DictReader(open('outputs/hub_ranking.csv'))}
def lc(d,p):
    e,c=d['energy'],d['capex']
    tot=c['total_usd']*crf+om_d*e['desal_af']+om_c*c['conveyance_total_usd']+p*(e['desal_kwh']+e['pump_kwh']-e['turbine_kwh'])
    return tot/e['delivered_af']
print('crf',crf,om_d,om_c,prices)
nopt=0; worst=[]
for s in ['H1','H2','B1','B2','D1','D2','D3','D4','D5']:
    j=json.load(open(f'outputs/scenarios/{s}.json'))
    keys=['design_p01','design_p03','design_p06']
    out=[]
    for p,kself in zip(prices,keys):
        vals={k:lc(j[k],p) for k in keys}
        best=min(vals,key=vals.get)
        ok = vals[kself]<=vals[best]*(1+1e-9)
        pk='p%02d'%round(p*100)
        rep=float(rank[s][f'usd_per_af_{pk}']); du=rank[s][f'design_used_{pk}']
        out.append(f"{pk}: self={vals[kself]:.1f} best={best}:{vals[best]:.1f} gap={100*(vals[kself]/vals[best]-1):.2f}% rep={rep:.1f}/{du} repOK={abs(rep-vals[best])<0.01 and du=='design_'+pk or abs(rep-vals[best])<0.01}")
        if p==0.03: nopt+=ok
    # capex/twh consistency with p03 used design
    du=rank[s]['design_used_p03']; d=j['design_'+du]
    cx=float(rank[s]['capex_total_busd']); tw=float(rank[s]['net_twh_yr'])
    out.append(f"capex {cx:.3f} vs {d['capex']['total_usd']/1e9:.3f}; twh {tw:.3f} vs {d['energy']['net_twh']:.3f}")
    print(s,' | '.join(out))
print('p03 self-optimal:',nopt,'/9')
