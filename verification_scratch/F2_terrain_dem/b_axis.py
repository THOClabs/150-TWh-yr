"""F2(b2): max dam section height along own minimal axis vs reported dam_height_ft; uses model's own impound too."""
import sys, json, numpy as np
sys.path.insert(0,'/home/user/150-TWh-yr/verification_scratch/F2_terrain_dem')
from b_fill import win, axis, R
from skimage.draw import line
g=json.load(open(R+'data/processed/candidates.geojson'))
for f in g['features']:
    p=f['properties']; cid=p['id']
    if cid in ('B1','H1','D3'): continue
    lon,lat=f['geometry']['coordinates']; base=p['spill_elev_ft']; H=p['dam_height_ft']; crest=base+H
    z,rc,res=win(R+'data/processed/dem_region_90m.tif',lon,lat)
    ax=axis(z,rc,crest,res); L,(e1,e2)=ax
    rr,cc=line(e1[0],e1[1],e2[0],e2[1]); prof=z[rr,cc]
    print(cid,'base',round(base,1),'H',H,'crest',round(crest,1),'z@pt',round(z[rc],1),'min on axis',round(np.nanmin(prof),1),
          'max section ft',round(crest-np.nanmin(prof),1),'axis ft',round(L*res/FT if False else L*res/0.3048))
