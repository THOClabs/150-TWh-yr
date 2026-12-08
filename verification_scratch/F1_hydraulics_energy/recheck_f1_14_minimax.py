# Minimax pass elevation on the 90 m DEM between two route points (lowest T s.t. connected in {z<=T}).
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy import ndimage
R='/home/user/150-TWh-yr/'
p=pd.read_csv(R+'data/processed/routes/B1__CAP_PHOENIX_TUCSON.csv')
src=rasterio.open(R+'data/processed/dem_region_90m.tif')
tr=Transformer.from_crs(4326,src.crs,always_xy=True)
print('dem units sample nodata',src.nodata, src.dtypes, src.units if hasattr(src,'units') else '')
def pt(mi):
    i=int(np.argmin(abs(p.chainage_mi-mi))); return p.lon[i],p.lat[i],p.ground_ft[i],p.chainage_mi[i]
def minimax(a,b,pad=15000):
    (x0,y0)=tr.transform(a[0],a[1]); (x1,y1)=tr.transform(b[0],b[1])
    w=from_bounds(min(x0,x1)-pad,min(y0,y1)-pad,max(x0,x1)+pad,max(y0,y1)+pad,src.transform)
    z=src.read(1,window=w).astype(float); T=src.window_transform(w)
    z[z==src.nodata]=np.nan
    r0,c0=rasterio.transform.rowcol(T,x0,y0); r1,c1=rasterio.transform.rowcol(T,x1,y1)
    # snap to local min within 3 cells
    def snap(r,c):
        sub=z[r-3:r+4,c-3:c+4]; k=np.unravel_index(np.nanargmin(sub),sub.shape); return r-3+k[0],c-3+k[1]
    r0,c0=snap(r0,c0); r1,c1=snap(r1,c1)
    lo=max(z[r0,c0],z[r1,c1]); hi=np.nanmax(z)
    for _ in range(40):
        m=(lo+hi)/2; lab,_=ndimage.label(np.nan_to_num(z,nan=1e9)<=m, structure=np.ones((3,3)))
        if lab[r0,c0]==lab[r1,c1]!=0: hi=m
        else: lo=m
    return hi, z[r0,c0], z[r1,c1]
for a,b in [(276,287),(303,330),(452,468)]:
    A=pt(a);B=pt(b)
    sub=p[(p.chainage_mi>=a)&(p.chainage_mi<=b)]
    T,za,zb=minimax(A,B)
    print(f"mi {a}-{b}: route max ground {sub.ground_ft.max():.0f} ft; 90m DEM minimax pass {T*3.28084:.0f} ft (if DEM in m) / {T:.0f} raw; ends {za:.0f},{zb:.0f} raw")
print('--- wider window')
for a,b,pad in [(303,330,40000),(276,330,40000)]:
    T,za,zb=minimax(pt(a),pt(b),pad); print(a,b,pad,'minimax ft',round(T*3.28084))
# Hoover/Black Canyon sample
(hx,hy)=tr.transform(-114.737,36.016); w=from_bounds(hx-3000,hy-3000,hx+3000,hy+3000,src.transform)
z=src.read(1,window=w); print('Hoover window min/max m',z.min(),z.max())
