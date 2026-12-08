import pandas as pd, json
c=pd.read_csv('data/processed/candidates_summary.csv').set_index('id')
d=pd.read_csv('data/processed/destinations.csv').set_index('id')
r=pd.read_csv('data/processed/routes_summary.csv')
print('B1 water_level_ft',c.loc['B1','water_level_ft'],'Powell dest',d.loc['LAKE_POWELL','elev_ft'])
src=r[(r.hub_id=='B1')&(r.leg=='source_hub')]
print('source->B1 end_ft unique',src.end_ft.unique())
hd=r[(r.hub_id=='B1')&(r.leg=='hub_dest')]
print(hd[['to','start_ft','end_ft','design','pump_kwh_per_af','maf_yr']])
print('hub_dest start_ft unique',hd.start_ft.unique())
# MOLs in [3600,3700) that DESTS 3700 in terrain.py could misclassify
print(c[['water_level_ft','mol_ft']])
# energy of 100 ft on 1 MAF, ideal and /0.8
AF=1233.48; rho=1000; g=9.80665
E=rho*g*30.48*1e6*AF/3.6e15
print('100ft x 1MAF ideal TWh',E,'at eta .8',E/.8)
m=json.load(open('outputs/scenarios/B1.json'))['metrics']; print('scenario hub level',m['hub_water_level_ft'])
