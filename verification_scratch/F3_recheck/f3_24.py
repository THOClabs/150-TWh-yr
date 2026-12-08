import math, pandas as pd, yaml
P=yaml.safe_load(open('params.yaml'))
FT_PER_MI=5280; HR=8760
pipe=P['costs']['pipe_usd_per_in_lf']['mid']; soft=P['costs']['soft_cost_adder']['value']
r=P['costs']['discount_rate']['value']; n=P['costs']['life_years']['value']; om=P['costs']['om_fraction_capex_conveyance']['value']
crf=r/(1-(1+r)**-n)
cv_pipe=pipe*168*2*150*FT_PER_MI; sc_pipe=pipe*120*1*25*FT_PER_MI
print('CV pipe base B$',cv_pipe/1e9,'SoCal',sc_pipe/1e9,'sum',(cv_pipe+sc_pipe)/1e9)
# pump
eff_kwh_per_af_ft=1248.2926829268295/1000
print('implied kWh/AF/ft',eff_kwh_per_af_ft,'ideal 1.0237 -> eta',1.0237/eff_kwh_per_af_ft)
mw=(1.9e6*1248.29+0.5e6*374.49)/HR/1000*1.1
desal=P['desal']['capex_usd_per_af_yr']; io=P['desal']['intake_outfall_usd_per_af_yr']
for k in (desal,io): pass
dv=desal['value'] if isinstance(desal,dict) else desal; iv=io['value'] if isinstance(io,dict) else io
base=dv*2.4e6+iv*2.4e6+cv_pipe+sc_pipe+mw*2.5e6
print('pump MW',mw,'coastal capex total B$',base*(1+soft)/1e9)
dpipe=(cv_pipe+sc_pipe)*(1+soft)*(crf+om)/2.4e6
print('crf',crf,'pipe $/AF over 2.4 MAF',dpipe,'CV-only per CV AF',cv_pipe*(1+soft)*(crf+om)/1.9e6)
# hydraulics: Hazen-Williams C=130
for C in (120,130,140):
  Q=1.9*1e6*43560/(365.25*86400)/2; D=14.0
  S=4.73*Q**1.852/(C**1.852*D**4.87); print('C',C,'Qpipe cfs',Q,'v ft/s',Q/(math.pi*D*D/4),'friction ft over 150 mi',S*150*FT_PER_MI)
# Darcy f=0.012
Q=1.9e6*43560/(365.25*86400)/2; v=Q/(math.pi*49); print('Darcy f=.012 hf ft',0.012*150*5280/14*v*v/64.4)
d=pd.read_csv('outputs/hub_ranking.csv')
for p in ('p01','p03','p06'):
  t=(d[f'usd_per_af_{p}']*d.hub_served_maf_yr+d[f'coastal_usd_per_af_{p}']*d.coastal_maf_yr)/(d.hub_served_maf_yr+d.coastal_maf_yr)
  print(p,'max |total recompute - csv|',(t-d[f'total_usd_per_af_{p}']).abs().max())
