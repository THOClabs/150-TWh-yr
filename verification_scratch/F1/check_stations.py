import json, glob, sys
import numpy as np, pandas as pd
sys.path.insert(0, '/home/user/150-TWh-yr/verification_scratch/F1'); sys.path.insert(0, '/home/user/150-TWh-yr')
from march import *
from src import hydraulics as hyd
seen = {}; out = []
for f in sorted(glob.glob(ROOT + 'outputs/scenarios/*.json')):
    d = json.load(open(f)); sid = d['id']
    for dk in ['design_p01', 'design_p03', 'design_p06']:
        for leg in d[dk]['source_legs'] + d[dk]['delivery_legs']:
            if not leg.get('route_file') or leg.get('design') in ('river', 'none'): continue
            key = (leg['route_file'], round(leg['maf_yr_sized'], 6), leg['start_ft'], leg['end_ft'], leg['power_usd_kwh'])
            if key in seen: continue
            r = leg_check(leg)
            res = hyd.place_stations(r['x'], r['g'], r['qc'], leg['d_in'], r['npc'], leg['start_ft'], leg['end_ft'], tunnel=r['t'])
            # independent constraint check on THEIR solution using MY conduit profile
            X, Z, S = prep(r['x'], r['g'], np.asarray(r['t'], bool))
            assert len(X) == len(res['chainage_mi']) and np.allclose(X, res['chainage_mi'])
            hgl = np.asarray(res['hgl_ft']); hpre = np.asarray(res['hgl_pre_ft'])
            p_post = hgl - Z; p_pre = hpre - Z
            pmax = max(p_post[1:-1].max(), p_pre[1:-1].max())
            pmin = min(p_post[1:-1].min(), p_pre[1:-1].min())
            lifts = [s['lift_ft'] for s in res['stations']]
            lift = sum(lifts)
            pump_kwh = K * lift / EP
            rec = sum(t['drop_ft'] for t in res['turbines'] if t['drop_ft'] >= MINDROP)
            turb_kwh = K * ET * rec
            ns = len(res['stations']) * int(leg['n_corridors'] or 1)
            seen[key] = 1
            out.append(dict(scen=sid, des=dk[-3:], frm=leg['from'], to=leg['to'], v=r['v_fps'],
                max_station_lift=max(lifts, default=0), n_st=ns, n_st_json=leg['n_stations'],
                pmax=pmax, pmin=pmin, feasible=res['feasible'],
                pump_kwh_recalc=pump_kwh, pump_kwh_json=leg['pump_kwh_per_af'],
                turb_kwh_recalc=turb_kwh, turb_kwh_json=leg['turbine_kwh_per_af'],
                bal=res['balance_error_ft'], start_sub=leg['start_ft'] - Z[0], end_p=leg['end_ft'] - Z[-1]))
df = pd.DataFrame(out)
df['dpump'] = df.pump_kwh_json - df.pump_kwh_recalc; df['dturb'] = df.turb_kwh_json - df.turb_kwh_recalc
df.to_csv(ROOT + 'verification_scratch/F1/stations_check.csv', index=False)
pd.set_option('display.width', 250)
print(len(df)); print(df[['v','max_station_lift','pmax','pmin','dpump','dturb','bal','start_sub','end_p']].describe().round(3))
print('infeasible', (~df.feasible).sum()); print('n_st mismatch', (df.n_st != df.n_st_json).sum())
print(df[(df.n_st != df.n_st_json) | (df.dpump.abs() > 1) | (df.dturb.abs() > 1)].round(1).to_string())
