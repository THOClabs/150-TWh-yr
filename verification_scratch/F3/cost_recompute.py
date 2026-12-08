# Independent $/AF recomputation from scenario JSON legs + params.yaml unit costs (no src imports).
import json, math, yaml, pandas as pd
R='/home/user/150-TWh-yr/'
P=yaml.safe_load(open(R+'params.yaml'))
v=lambda d,k='value': float(d[k] if isinstance(d,dict) else d)
r=P['costs']['discount_rate']['value']; n=P['costs']['life_years']['value']
crf=r*(1+r)**n/((1+r)**n-1); print('CRF',crf)
H=365.25*24; FT_MI=5280.0; MI_KM=1.609344
soft=v(P['costs']['soft_cost_adder']); pipe=P['costs']['pipe_usd_per_in_lf']['mid']
pu=v(P['costs']['pump_station_usd_per_mw']); tu=v(P['costs']['turbine_usd_per_mw']); pk=v(P['costs']['peaking_factor'])
tun=v(P['hydraulics']['tunnel']['cost_per_mi_usd_mid']); bore=v(P['hydraulics']['tunnel']['bore_diameter_ft']); vmax=v(P['hydraulics']['tunnel']['max_velocity_fps'])
dcap=v(P['desal']['capex_usd_per_af_yr']); dio=v(P['desal']['intake_outfall_usd_per_af_yr']); dom=v(P['desal']['om_usd_per_af']); dkwh=v(P['desal']['kwh_per_af'])
omc=v(P['costs']['om_fraction_capex_conveyance']); dam=v(P['costs']['dam_usd_per_cy'])
CFS_MAF=1e6*43560/(H*3600)  # cfs per MAF/yr
def nb(q): return max(1, math.ceil(q/(math.pi*bore**2/4*vmax)-1e-9))
def num(x):
    try: f=float(x); return 0.0 if math.isnan(f) else f
    except: return 0.0
def leg(l, af):
    c={}
    mwp=af*num(l['pump_kwh_per_af'])/H/1000*pk; mwt=af*num(l['turbine_kwh_per_af'])/H/1000*pk
    c['pump']=pu*mwp; c['turb']=tu*mwt
    if l.get('d_in') not in (None,) and not (isinstance(l.get('d_in'),float) and math.isnan(l['d_in'])) and l.get('length_mi') is not None and l.get('n_pipes') not in (None,):
        L=num(l['length_mi']); t=num(l['tunnel_mi'])
        c['pipe']=pipe*num(l['d_in'])*num(l['n_pipes'])*max(L-t,0)*FT_MI
        c['tunnel']=tun*t*nb(af/1e6*CFS_MAF) if t>0 else 0
    else:
        c['lump']=num(l.get('capex_usd'))/(1+soft)
    return c, mwp, mwt
def scen(js, design, price):
    x=js[design]; hub=x['hub']
    srcs=x['source_legs']; dels=x['delivery_legs']
    rel=[(l, l['maf_yr']*1e6/(1-num(l.get('loss_fraction')))) for l in dels]
    deliv=sum(l['maf_yr'] for l in dels)*1e6
    evap=hub['area_acres']*hub['net_evap_ft'] if hub else 0
    via=sum(a for l,a in rel if not l.get('direct'))+evap
    desal=sum(a for _,a in rel)+evap
    legs=[(s, via*s.get('share',1.0)) for s in srcs]+rel
    cap={'desal':dcap*desal,'io':dio*desal,'pump':0,'turb':0,'pipe':0,'tunnel':0,'lump':0,'dam':0,'htun':0}
    pumpk=turbk=0
    for l,a in legs:
        c,_,_=leg(l,a)
        for k,vv in c.items(): cap[k]+=vv
        pumpk+=a*num(l['pump_kwh_per_af']); turbk+=a*num(l['turbine_kwh_per_af'])
    if hub:
        cap['dam']=num(hub.get('dam_fill_cy'))*dam
        if num(hub.get('tunnel_km'))>0:
            cap['htun']=tun*hub['tunnel_km']/MI_KM*nb(num(hub.get('tunnel_q_cfs')))
    base=sum(cap.values()); tot=base*(1+soft)
    desal_tot=(cap['desal']+cap['io'])*(1+soft); conv=tot-desal_tot
    ann=tot*crf + dom*desal + omc*conv + (desal*dkwh + pumpk - turbk)*price
    return dict(capex_busd=tot/1e9, usd_per_af=ann/deliv, deliv_maf=deliv/1e6, desal_maf=desal/1e6,
                net_twh=(desal*dkwh+pumpk-turbk)/1e9, pump_twh=pumpk/1e9, turb_twh=turbk/1e9, cap=cap)
hr=pd.read_csv(R+'outputs/hub_ranking.csv').set_index('scenario')
rows=[]
for sid in hr.index:
    js=json.load(open(R+f'outputs/scenarios/{sid}.json'))
    for p,key in [(0.01,'p01'),(0.03,'p03'),(0.06,'p06')]:
        vals={d:scen(js,'design_'+d,p)['usd_per_af'] for d in ['p01','p03','p06']}
        best=min(vals,key=vals.get)
        rows.append((sid,key,round(vals[best],1),best,hr.loc[sid,'usd_per_af_'+key],hr.loc[sid,'design_used_'+key], round(100*(vals[best]/hr.loc[sid,'usd_per_af_'+key]-1),3)))
    b=scen(js,'design_p03',0.03)
    rows.append((sid,'capex_p03',round(b['capex_busd'],2),'',hr.loc[sid,'capex_total_busd'],'',round(100*(b['capex_busd']/hr.loc[sid,'capex_total_busd']-1),3)))
    rows.append((sid,'net_twh',round(b['net_twh'],3),'',hr.loc[sid,'net_twh_yr'],'',round(100*(b['net_twh']/hr.loc[sid,'net_twh_yr']-1),3)))
    rows.append((sid,'desal_maf',round(b['desal_maf'],4),'',hr.loc[sid,'desal_maf_yr'],'',round(100*(b['desal_maf']/hr.loc[sid,'desal_maf_yr']-1),3)))
df=pd.DataFrame(rows,columns=['sid','item','mine','mine_design','csv','csv_design','pct_diff'])
pd.set_option('display.width',200); print(df.to_string())
# detail for D5, B2 at p03
for sid in ['D5','B2']:
    js=json.load(open(R+f'outputs/scenarios/{sid}.json'))
    for d,p in [('design_p01',0.01),('design_p03',0.03)]:
        s=scen(js,d,p); print(sid,d,p,{k:round(v/1e9,3) for k,v in s['cap'].items()}, 'total',round(s['capex_busd'],2),'usd/af',round(s['usd_per_af'],1))
        print('   json capex', {k:round(v/1e9,3) for k,v in js[d]['capex'].items() if not k.endswith('mw')})
# pump MW from flow x head check, D5 source leg p03
js=json.load(open(R+'outputs/scenarios/D5.json')); s=js['design_p03']['source_legs'][0]
q_af=js['design_p03']['energy']['desal_af']; q_m3s=q_af*1233.48184/(H*3600)
head_ft=s['pump_kwh_per_af']*0.82/1.0236
mw_rho=1000*9.80665*q_m3s*head_ft*0.3048/0.82/1e6
print('D5 src Q m3/s',q_m3s,'equiv total lift ft',head_ft,'MW avg rho g Q H/eta',mw_rho,'MW avg code-style',q_af*s['pump_kwh_per_af']/H/1000, 'x1.1',q_af*s['pump_kwh_per_af']/H/1000*1.1)
print('pipe capex D5 src',pipe*s['d_in']*s['n_pipes']*(s['length_mi']-s['tunnel_mi'])*5280/1e9,'B$')
print('--- design x price matrix (my recompute, USD/AF)')
for sid in hr.index:
    js=json.load(open(R+f'outputs/scenarios/{sid}.json'))
    print(sid, {p:{d:round(scen(js,'design_'+d,p)['usd_per_af'],1) for d in ['p01','p03','p06']} for p in (0.01,0.03,0.06)})
