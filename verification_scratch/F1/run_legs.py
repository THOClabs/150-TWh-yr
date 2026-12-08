import json, glob, sys, math
import numpy as np, pandas as pd
sys.path.insert(0, '/home/user/150-TWh-yr/verification_scratch/F1'); sys.path.insert(0, '/home/user/150-TWh-yr')
from march import *
rows = []
seen = {}
for f in sorted(glob.glob(ROOT + 'outputs/scenarios/*.json')):
    d = json.load(open(f)); sid = d['id']
    for dk in ['design_p01', 'design_p03', 'design_p06']:
        D = d[dk]
        for kind, legs in (('src', D['source_legs']), ('del', D['delivery_legs'])):
            for leg in legs:
                if not leg.get('route_file') or leg.get('design') in ('river', 'none'):
                    continue
                key = (leg['route_file'], round(leg['maf_yr_sized'], 6), leg['start_ft'], leg['end_ft'], leg['power_usd_kwh'])
                if key not in seen:
                    seen[key] = leg_check(leg)
                r = seen[key]
                lift_their = leg['pump_kwh_per_af'] * EP / K
                rec_their = leg['turbine_kwh_per_af'] / (K * ET)
                static = leg['end_ft'] - leg['start_ft']
                rows.append(dict(scen=sid, design=dk[-3:], kind=kind, frm=leg['from'], to=leg['to'],
                    maf=leg['maf_yr_sized'], d_in=leg['d_in'], n_pipes=leg['n_pipes'], k=leg['n_corridors'],
                    v_fps=r['v_fps'], s_ftmi=r['s_pipe'], start=leg['start_ft'], end=leg['end_ft'], static=static,
                    tun_mi_their=leg['tunnel_mi'], tun_mi_mine=r['tunnel_mi'],
                    fric_mine=r['fric'], lift_mine=r['lift'], lift_their=lift_their,
                    dlift=lift_their - r['lift'], drop_mine=r['drop'], rec_mine_lazy=r['rec_lazy'], rec_mine_grp=r['rec_group'],
                    rec_their=rec_their, pump_kwh_their=leg['pump_kwh_per_af'], turb_kwh_their=leg['turbine_kwh_per_af'],
                    pump_kwh_mine=K * r['lift'] / EP, turb_kwh_mine_ub=K * ET * r['drop'],
                    n_st_their=leg['n_stations'], max_single_lift_mine=r['max_single_lift'],
                    infeas_mine=len(r['infeasible_at']), cum_climb=r['cum_climb_conduit'], gmax=r['ground_max'],
                    bal_mine=r['balance']))
df = pd.DataFrame(rows)
df.to_csv(ROOT + 'verification_scratch/F1/legs_check.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
u = df.drop_duplicates(['frm', 'to', 'maf', 'start', 'end', 'design'])
print(u[['scen','design','frm','to','maf','d_in','n_pipes','v_fps','static','fric_mine','lift_mine','lift_their','dlift','drop_mine','rec_mine_grp','rec_their','tun_mi_their','tun_mi_mine','infeas_mine','max_single_lift_mine','cum_climb']].round(1).to_string())
