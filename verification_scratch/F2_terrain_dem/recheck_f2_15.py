import pandas as pd, numpy as np, yaml, sys
sys.path.insert(0,".")
s=pd.read_csv('data/raw/gsl/south_arm.csv'); t=pd.read_csv('data/raw/gsl/total.csv')
off=(s.elev_ft_NAVD88-s.elev_ft_NGVD29).median(); print('south offset',off)
exp=4198+off; print('expected NAVD88',exp)
d=pd.read_csv('data/processed/destinations.csv').set_index('id'); print('dest csv',d.loc['GREAT_SALT_LAKE','elev_ft'])
from src import terrain; print("terrain",[x[4] for x in terrain.DESTS if x[0]=="GREAT_SALT_LAKE"])

print('lakes.csv total@4198 NAVD88 area_acres from raw', float(np.interp(4198,t.elev_ft_NAVD88,t.area_mi2))*640)
