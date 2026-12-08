import json, glob, sys, math
import numpy as np, pandas as pd
sys.path.insert(0, '/home/user/150-TWh-yr/verification_scratch/F1'); sys.path.insert(0, '/home/user/150-TWh-yr')
from march import *
legs = pd.read_csv(ROOT + 'verification_scratch/F1/legs_check.csv')
rank = pd.read_csv(ROOT + 'outputs/hub_ranking.csv').set_index('scenario')
DESAL = 3000.0
def mine_leg(leg):
    m = legs[(legs.d_in == leg['d_in']) & (legs.n_pipes == leg['n_pipes']) & (legs.frm == leg['from']) & (legs.to == leg['to']) & (np.isclose(legs.maf, leg['maf_yr_sized'])) &
             (legs.start == leg['start_ft']) & (legs.end == leg['end_ft'])]
    r = m.iloc[0]
    return r.lift_mine, r.rec_mine_grp, r.fric_mine, r.drop_mine
out = []
for f in sorted(glob.glob(ROOT + 'outputs/scenarios/*.json')):
    d = json.load(open(f)); sid = d['id']
    for dk in ['design_p01', 'design_p03', 'design_p06']:
        D = d[dk]; hub = D['hub']
        deliv = sum(l['maf_yr'] for l in D['delivery_legs']) * 1e6
        rel = {}
        pump_k = turb_k = 0.0; pump_k_th = turb_k_th = 0.0
        ftAF = dict(lift=0., rec=0., fric=0., delev=0., unrec=0.)
        evap = hub['area_acres'] * hub['net_evap_ft'] if hub else 0.0
        hub_rel = 0.0
        for l in D['delivery_legs']:
            lf = l.get('loss_fraction') or 0.0
            af = l['maf_yr'] * 1e6 / (1 - lf)
            if not l.get('direct'): hub_rel += af
            if l['design'] in ('river', 'none') or not l.get('route_file'):
                p, t = l['pump_kwh_per_af'] or 0.0, l['turbine_kwh_per_af'] or 0.0
                lift = p * EP / K; rec = t / (K * ET); fric = 0.0
                drop = (l['start_ft'] - l['end_ft']) + lift if l['design'] == 'river' else 0.0
                if l['design'] == 'river':
                    assert rec <= l['start_ft'] - l['end_ft'] + 1e-6
                    if rec > 0: assert rec >= MINDROP - 1e-6
            else:
                lift, rec, fric, drop = mine_leg(l)
            pk, tk = K * lift / EP, K * ET * rec
            pump_k += af * pk; turb_k += af * tk
            pump_k_th += af * (l['pump_kwh_per_af'] or 0); turb_k_th += af * (l['turbine_kwh_per_af'] or 0)
            ftAF['lift'] += af * lift; ftAF['rec'] += af * rec; ftAF['fric'] += af * fric
            ftAF['delev'] += af * (l['end_ft'] - l['start_ft']); ftAF['unrec'] += af * (drop - rec)
        src_af = hub_rel + evap if D['source_legs'] else 0.0
        for l in D['source_legs']:
            af = src_af * l['share']
            lift, rec, fric, drop = mine_leg(l)
            pump_k += af * K * lift / EP; turb_k += af * K * ET * rec
            pump_k_th += af * l['pump_kwh_per_af']; turb_k_th += af * l['turbine_kwh_per_af']
            ftAF['lift'] += af * lift; ftAF['rec'] += af * rec; ftAF['fric'] += af * fric
            ftAF['delev'] += af * (l['end_ft'] - l['start_ft']); ftAF['unrec'] += af * (drop - rec)
        desal_af = sum((l['maf_yr'] * 1e6 / (1 - (l.get('loss_fraction') or 0.0))) for l in D['delivery_legs']) + evap
        net = desal_af * DESAL + pump_k - turb_k
        net_th = desal_af * DESAL + pump_k_th - turb_k_th
        e = D['energy']
        clos = (ftAF['lift'] - ftAF['rec'] - ftAF['unrec'] - ftAF['fric'] - ftAF['delev']) / deliv
        out.append(dict(scen=sid, des=dk[-3:], deliv_maf=deliv / 1e6, desal_maf=desal_af / 1e6, desal_maf_json=e['desal_af'] / 1e6,
                        src_maf=src_af / 1e6, net_kwhaf_mine=net / deliv, net_kwhaf_legs=net_th / deliv,
                        net_kwhaf_json=e['net_kwh_per_af'], pump_twh_mine=pump_k / 1e9, pump_twh_json=e['pump_twh'],
                        turb_twh_mine=turb_k / 1e9, turb_twh_json=e['turbine_twh'], net_twh_mine=net / 1e9, net_twh_json=e['net_twh'],
                        net_gw_json=e['net_gw'], gw_check=e['net_twh'] / 8.766,
                        lift_ft_avg=ftAF['lift'] / deliv, rec_ft_avg=ftAF['rec'] / deliv, fric_ft_avg=ftAF['fric'] / deliv,
                        unrec_ft_avg=ftAF['unrec'] / deliv, delev_ft_avg=ftAF['delev'] / deliv, closure_ft=clos,
                        storage_gwh=hub['storage_gwh'] if hub else 0, storage_maf=hub['storage_maf'] if hub else 0,
                        hub_elev=hub['elev_ft'] if hub else None, mol=hub['mol_ft'] if hub else None))
df = pd.DataFrame(out)
df['d_net_pct'] = 100 * (df.net_kwhaf_json - df.net_kwhaf_mine) / df.net_kwhaf_mine
df.to_csv(ROOT + 'verification_scratch/F1/scen_check.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print(df.round(3).to_string())
# metrics vs design_p03 and vs hub_ranking
for f in sorted(glob.glob(ROOT + 'outputs/scenarios/*.json')):
    d = json.load(open(f)); m = d['metrics']; e = d['design_p03']['energy']; r = rank.loc[d['id']]
    print(d['id'], 'metrics-p03 net_twh', m['net_twh_yr'] - e['net_twh'], 'rank-metrics', r.net_twh_yr - m['net_twh_yr'],
          'net_gw/8.766', m['net_gw'] - m['net_twh_yr'] / 8.766, 'tot', m['total_net_gw'] - m['total_net_twh_yr'] / 8.766,
          'kwh', r.net_kwh_per_af - m['net_kwh_per_af'])
