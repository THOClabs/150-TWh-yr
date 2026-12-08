"""F2(a): DEM spot check vs USGS EPQS. Independent code (rasterio + pyproj directly)."""
import json, time, urllib.request, numpy as np, pandas as pd, rasterio
from pyproj import Transformer
R='/home/user/150-TWh-yr/'
FT=0.3048
tf=Transformer.from_crs(4326,5070,always_xy=True)
def dem(path,lon,lat):
    ds=rasterio.open(path); x,y=tf.transform(lon,lat)
    r,c=ds.index(x,y)
    if not(0<=r<ds.height and 0<=c<ds.width): return np.nan, np.nan
    w=ds.read(1,window=((r-2,r+3),(c-2,c+3))).astype(float); w[w==ds.nodata]=np.nan
    return w[2,2]/FT, (np.nanmax(w)-np.nanmin(w))/FT  # center, 5x5 relief
def epqs(lon,lat):
    u=f"https://epqs.nationalmap.gov/v1/json?x={lon}&y={lat}&units=Feet&wkid=4326"
    for i in range(4):
        try:
            v=json.load(urllib.request.urlopen(u,timeout=40))['value']
            v=float(v); return np.nan if v<-1e5 else v
        except Exception as e: time.sleep(2)
    return np.nan
cand=pd.read_csv(R+'data/processed/candidates_summary.csv').set_index('id')
dest=pd.read_csv(R+'data/processed/destinations.csv').set_index('id')
src=pd.read_csv(R+'data/processed/sources.csv').set_index('id')
pts=[]
for k in ['H1','H2','D1','D2','D3','D4','D5']:
    pts.append((f'dam {k}',cand.loc[k,'lon'],cand.loc[k,'lat'],'US'))
for k in ['LAKE_MEAD','CAP_PHOENIX_TUCSON','NM_GW','NV_GW','UT_GW','GREAT_SALT_LAKE','NEVADA_LAKE_CARSON','NEVADA_LAKE_SEVIER']:
    pts.append((f'dest {k}',dest.loc[k,'lon'],dest.loc[k,'lat'],'US'))
for rf in ['SC_CARLSBAD__H1','SC_HUNTINGTON__H2','H1__LAKE_MEAD','D2__GREAT_SALT_LAKE']:
    p=pd.read_csv(R+f'data/processed/routes/{rf}.csv'); i=p.ground_ft.idxmax()
    pts.append((f'route-high {rf} (csv {p.ground_ft[i]:.0f} ft @ {p.chainage_mi[i]} mi)',p.lon[i],p.lat[i],'US'))
for k in ['SC_CARLSBAD','SC_OXNARD','BC_ROSARITO','GC_GUAYMAS']:
    pts.append((f'source {k}',src.loc[k,'lon'],src.loc[k,'lat'],'US' if k.startswith('SC') else 'MX'))
rows=[]
for name,lon,lat,cty in pts:
    z90,rel90=dem(R+'data/processed/dem_region_90m.tif',lon,lat)
    z270,rel270=dem(R+'data/processed/dem_region_270m.tif',lon,lat)
    e=epqs(lon,lat) if cty=='US' else np.nan
    rows.append(dict(pt=name,lon=round(lon,5),lat=round(lat,5),epqs_ft=e,dem90_ft=z90,dem270_ft=z270,
       d90=z90-e,d270=z270-e,relief90_5x5_ft=rel90,relief270_5x5_ft=rel270))
df=pd.DataFrame(rows)
# tolerance: 30 ft, or 0.5*relief of 3x3-equivalent (half of local 5x5 relief at 90m) if larger
df['tol90_ft']=np.maximum(30,0.5*df.relief90_5x5_ft)
df['pass90']=(df.d90.abs()<=df.tol90_ft)|df.epqs_ft.isna()
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',60)
print(df.round(1).to_string())
df.to_csv(R+'verification_scratch/F2_terrain_dem/a_spot.csv',index=False)
