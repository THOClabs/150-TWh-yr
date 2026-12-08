import json,glob,csv
rank={r['scenario']:r for r in csv.DictReader(open('outputs/hub_ranking.csv'))}
bad=0;n=0
for f in sorted(glob.glob('outputs/scenarios/*.json')):
    d=json.load(open(f)); m=d['metrics']; sid=d['id']
    for k in ('design_p01','design_p03','design_p06'):
        s=d[k]; hub=s.get('hub'); legs=s.get('delivery_legs') or []
        tot=sum(l['maf_yr'] for l in legs)
        g=pg=0.0
        if hub and tot>0:
            mol=hub.get('mol_ft') if hub.get('mol_ft') is not None else hub['elev_ft']
            for l in legs:
                if l.get('direct'): continue
                p=l.get('pump_kwh_per_af') or 0; t=l.get('turbine_kwh_per_af') or 0
                e=l.get('end_ft'); e=1e9 if e is None else e
                if t>=p and e<mol and l.get('design')!='none': g+=l['maf_yr']
                if p<=0: pg+=l['maf_yr']
            g/=tot; pg/=tot
        E=s['energy']; n+=1
        ok=abs(E['gravity_fraction']-g)<1e-9 and abs(E['pure_gravity_fraction']-pg)<1e-9
        bad+= not ok
        if not ok: print('MISMATCH',sid,k,E['gravity_fraction'],g,E['pure_gravity_fraction'],pg)
    u=d['design_'+m['design_used_p03']]['energy']
    ok2=abs(u['gravity_fraction']-m['gravity_fraction'])<1e-9 and abs(u['pure_gravity_fraction']-m['pure_gravity_fraction'])<1e-9 and abs(float(rank[sid]['gravity_fraction_share'])-m['gravity_fraction'])<1e-5
    print(sid,'used',m['design_used_p03'],'metrics g/pg',round(m['gravity_fraction'],4),round(m['pure_gravity_fraction'],4),'design_used energy',round(u['gravity_fraction'],4),round(u['pure_gravity_fraction'],4),'OK' if ok2 else 'FAIL')
print('design blocks checked',n,'mismatches',bad)
