"""F4: re-run place_stations on H2 p03 drawn legs; compare to stored leg kWh/AF; independent friction check."""
import sys, json, inspect, math, pandas as pd
sys.path.insert(0,'/home/user/150-TWh-yr')
from src import hydraulics as hyd
from src.config import CFS_PER_MAFYR
j=json.load(open('/home/user/150-TWh-yr/outputs/scenarios/H2.json'))['design_p03']
print(inspect.signature(hyd.place_stations))
legs=j['source_legs']+j['delivery_legs']
for L in legs:
    if not L.get('route_file'): continue
    r=pd.read_csv('/home/user/150-TWh-yr/'+L['route_file'])
    q=L['maf_yr_sized']*CFS_PER_MAFYR
    nc=L.get('n_corridors',1) or 1
    q=q/nc
    res=hyd.place_stations(r.chainage_mi.values, r.ground_ft.values, q, L['d_in'], L['n_pipes'], L['start_ft'], L['end_ft'], caps={'method':'dp','dh_ft':1.0}, tunnel=r.tunnel.values)
    # independent friction: Darcy with Swamee-Jain written here
    nu=1.004e-6; D=L['d_in']*0.0254; Qm=q/L['n_pipes']*0.0283168; V=Qm/(math.pi*D*D/4); Re=V*D/nu; e=0.3e-3
    f=0.25/math.log10(e/(3.7*D)+5.74/Re**0.9)**2; hf=f*1609.344/D*V*V/(2*9.80665)/0.3048
    print(L.get('to'),L.get('from'),'q/pipe cfs %.0f'%(q/L['n_pipes']),'V fps %.2f'%(V/0.3048),'hf ft/mi indep %.2f'%hf,
          'pump stored %.1f got %.1f'%(L['pump_kwh_per_af'],res['pump_kwh_per_af']),'turb stored %.1f got %.1f'%(L['turbine_kwh_per_af'],res['turbine_kwh_per_af']), 'maxP %.0f'%res['max_pressure_head_ft'], res['feasible'])
