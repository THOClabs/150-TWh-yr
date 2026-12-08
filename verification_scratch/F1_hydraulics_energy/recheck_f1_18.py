import json,glob,csv,math
rank={r['scenario']:r for r in csv.DictReader(open('outputs/hub_ranking.csv'))}
for f in sorted(glob.glob('outputs/scenarios/*.json')):
    d=json.load(open(f)); m=d['metrics']; sid=d['id']
    mg=m.get('gravity_fraction'); mpg=m.get('pure_gravity_fraction'); du=m.get('design_used') or [k for k in m if k.startswith('design_used')]
    row=[sid,'metrics',mg,mpg,'rank',rank.get(sid,{}).get('gravity_fraction_share'),rank.get(sid,{}).get('pure_gravity_fraction_share'),'du',du]
    print(*row)
    for k in ('design_p01','design_p03','design_p06'):
        e=d[k].get('energy',{})
        # independent recompute from design deliveries if present
        sc=d[k]; dels=sc.get('deliveries'); hub=sc.get('hub')
        ig=ipg=None
        if dels is not None:
            tot=sum(x.get('maf_yr') or 0 for x in dels)
            if hub and tot>0:
                mol=hub.get('mol_ft', hub.get('elev_ft'))
                g=pg=0
                for x in dels:
                    if x.get('direct'): continue
                    r=x.get('route') or {}
                    p=r.get('pump_kwh_per_af') or 0; t=r.get('turbine_kwh_per_af') or 0
                    if t>=p and (r.get('end_ft') if r.get('end_ft') is not None else 1e9)<mol and r.get('design')!='none': g+=x['maf_yr']
                    if p<=0: pg+=x['maf_yr']
                ig,ipg=g/tot,pg/tot
            else: ig=ipg=0.0
        print('  ',k,'E.g=',e.get('gravity_fraction'),'E.pg=',e.get('pure_gravity_fraction'),'indep=',ig,ipg)
