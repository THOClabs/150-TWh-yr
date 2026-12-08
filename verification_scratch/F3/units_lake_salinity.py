# Independent recomputation (F3): units, lake inflow, salinity, brine. No imports from src/.
import math, pandas as pd
R='/home/user/150-TWh-yr/'
FT=0.3048; AF=43560*FT**3; SQMI=(5280*FT)**2; CFS=FT**3; YR=365.25*86400
print('AF m3',AF,'cfs->MGD',CFS*86400/3.785411784e-3/1e6*1e3/1e3, CFS*86400/ (3.785411784e-3*1e6))
print('MAF/yr->cfs',1e6*AF/YR/CFS, ' (365d:',1e6*AF/(365*86400)/CFS,')')
print('kWh/AF-ft rho1000',1000*9.80665*AF*FT/3.6e6,' rho998.2',998.2*9.80665*AF*FT/3.6e6)
print('TWh/yr per GW', 8.766)
# lake inflow
acres=lambda s: s*SQMI/(43560*FT**2)
print('acres/sqmi',acres(1))
print('1000 sqmi x4ft MAF/yr',acres(1000)*4/1e6)
L=pd.read_csv(R+'data/processed/lake_scenarios.csv')
bad=[]
for _,r in L.iterrows():
    q=acres(r.area_sqmi)*r.net_evap_ft_yr/1e6; f=acres(r.area_sqmi)*50/1e6
    if abs(q-r.steady_inflow_maf_yr)>0.002 or abs(f-r.fill_maf_at_50ft)>0.01: bad.append((r.basin_key,r.area_sqmi,q,r.steady_inflow_maf_yr))
    if pd.notna(r.avg_depth_ft):
        ad=r.dem_volume_maf*1e6/acres(r.dem_area_sqmi)
        flag = r.avg_depth_ft>r.max_depth_ft
        print(r.basin_key,r.area_sqmi,'avg recomputed',round(ad,1),'csv',r.avg_depth_ft,'max',r.max_depth_ft,'AVG>MAX' if flag else '', 'standalone',r.standalone, 'fill_yrs', round(r.dem_volume_maf/r.steady_inflow_maf_yr,1), r.fill_yrs_if_surplus_eq_steady)
print('lake bad',bad)
# salinity
SW=35000; DS=300
def yrs(tgt,c0,V,Q,cin): return (tgt-c0)*V/(Q*cin)
for A,D,E in [(2000,50,4.0),(1000,40.1,4.16)]:
    V=acres(A)*D/1e6; Q=acres(A)*E/1e6
    for name,cin in [('sw',SW),('desal',DS),('b10',.1*SW+.9*DS),('b25',.25*SW+.75*DS),('b50',.5*SW+.5*DS)]:
        print(A,D,name,'V',round(V,2),'Q',round(Q,3),'2x',round(yrs(2*cin,cin,V,Q,cin),2),'70g',round(yrs(70000,cin,V,Q,cin),1),'260',round(yrs(260000,cin,V,Q,cin)),'salt Mt/yr',round(Q*1e6*AF*cin/1e9/1e3,2))
# GSL
V=8.50; C0=140000
for lab,cin in [('sw',SW),('brine',None),('prod',DS)]:
    if cin is None:
        feed=1/0.45; cin=(feed*SW-DS)/(feed-1)
    for x in (0.25,0.5,0.8,1.0):
        print('GSL',lab,round(cin),x,'10%',round(yrs(1.1*C0,C0,V,x,cin),1),'25%',round(yrs(1.25*C0,C0,V,x,cin),1),'salt Mt/yr',round(x*1e6*AF*cin/1e9/1e3,2))
print('GSL salt mass Mt', V*1e6*AF*C0/1e9/1e3)
feed=1/0.45; print('brine AF',feed-1,'TDS exact',(feed*SW-DS)/(feed-1),'TDS no-product-salt',feed*SW/(feed-1))
# salt conservation: feed salt = product salt + brine salt
print('salt balance t/AF', feed*SW*AF/1e6, DS*AF/1e6 + (feed-1)*AF*(feed*SW-DS)/(feed-1)/1e6)
# fill with paraboloid area, 2x steady
tau=50/4; print('fill yrs analytic', tau*2*(-1+2*math.log(2)), 'C at full', 2*2*(-1+2*math.log(2))*SW)
