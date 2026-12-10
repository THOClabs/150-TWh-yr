# Shortest DEM path (90 m) between route mi A and B restricted to ground <= Zmax ft; compare to route chainage.
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from skimage.graph import MCP_Geometric
R='/home/user/150-TWh-yr/'
p=pd.read_csv(R+'data/processed/routes/B1__CAP_PHOENIX_TUCSON.csv'); x=p.chainage_mi.values
src=rasterio.open(R+'data/processed/dem_region_90m.tif'); tr=Transformer.from_crs(4326,src.crs,always_xy=True)
print('dem crs',src.crs,'res',src.res)
def go(A,B,zmax,pad=30000):
    i0=int(np.argmin(abs(x-A))); i1=int(np.argmin(abs(x-B)))
    (x0,y0)=tr.transform(p.lon[i0],p.lat[i0]); (x1,y1)=tr.transform(p.lon[i1],p.lat[i1])
    w=from_bounds(min(x0,x1)-pad,min(y0,y1)-pad,max(x0,x1)+pad,max(y0,y1)+pad,src.transform)
    z=src.read(1,window=w).astype(float)*3.28084; T=src.window_transform(w)
    cost=np.where(z<=zmax,1.0,np.inf); a=rasterio.transform.rowcol(T,x0,y0); b=rasterio.transform.rowcol(T,x1,y1)
    cost[a]=1; cost[b]=1
    m=MCP_Geometric(cost); c,_=m.find_costs([a],[b]); d=c[b]*abs(src.res[0])/1609.344
    print(f"mi {A}-{B}: route {x[i1]-x[i0]:.1f} mi; shortest path with ground<={zmax} ft: {d:.1f} mi; straight {np.hypot(x1-x0,y1-y0)/1609.344:.1f} mi")
for zmax in [1240,1320,1500,2000,2600]:
    go(262,352,zmax)
