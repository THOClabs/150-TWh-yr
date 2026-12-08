"""F2(e): routes vs ocean; profile reproduction at random points; summit bias vs corridor minimax."""
import glob, os, numpy as np, pandas as pd, rasterio
from pyproj import Transformer
from scipy import ndimage as ndi
from scipy.ndimage import map_coordinates
R='/home/user/150-TWh-yr/'; FT=0.3048
tf=Transformer.from_crs(4326,5070,always_xy=True)
ds=rasterio.open(R+'data/processed/dem_region_270m.tif'); Z=ds.read(1).astype(float); nod=Z==ds.nodata
Zf=np.where(nod,0.0,Z); T=ds.transform; inv=~T
# ocean: elev<0 connected to raster edge (independent of model code but same definition)
lab,_=ndi.label(Zf<0); edge=np.unique(np.r_[lab[0],lab[-1],lab[:,0],lab[:,-1]]); edge=edge[edge>0]
ocean=np.isin(lab,edge)
def rcf(lon,lat):
    x,y=tf.transform(np.asarray(lon),np.asarray(lat)); c,r=inv*(x,y); return np.asarray(r),np.asarray(c)
Zmin=ndi.minimum_filter(Zf,size=3)
# ---- ocean check all routes
rows=[]
for f in sorted(glob.glob(R+'data/processed/routes/*.csv')):
    p=pd.read_csv(f); r,c=rcf(p.lon.values,p.lat.values); ri,ci=np.floor(r).astype(int),np.floor(c).astype(int)
    oc=ocean[ri,ci]; nd=nod[ri,ci]
    # distance from endpoints (km)
    x,y=tf.transform(p.lon.values,p.lat.values)
    d0=np.hypot(x-x[0],y-y[0])/1e3; d1=np.hypot(x-x[-1],y-y[-1])/1e3
    far=(d0>10)&(d1>10)
    rows.append(dict(route=os.path.basename(f)[:-4],n=len(p),ocean_pts=int(oc.sum()),ocean_far=int((oc&far).sum()),
                     nodata_pts=int(nd.sum()),max_ocean_far_km=float(np.max(np.where(oc,np.minimum(d0,d1),0)))))
O=pd.DataFrame(rows); print('routes',len(O),'with ocean pts beyond 10 km of endpoints:',(O.ocean_far>0).sum(),'nodata pts total',O.nodata_pts.sum())
print(O[O.ocean_far>0].to_string())
print('routes touching ocean near endpoints:',(O.ocean_pts>0).sum(),'max dist of an ocean pt from endpoint km',O.max_ocean_far_km.max().round(2))
# ---- profile reproduction 5 random pts x 3 routes
rng=np.random.default_rng(42)
for name in ['SC_CARLSBAD__H1','BC_ROSARITO__D5','H2__LAKE_MEAD','GC_GUAYMAS__H2']:
    p=pd.read_csv(R+f'data/processed/routes/{name}.csv'); idx=np.sort(rng.choice(len(p),5,replace=False))
    r,c=rcf(p.lon.values[idx],p.lat.values[idx])
    g_min=map_coordinates(Zmin,[r-0.5,c-0.5],order=1,mode='nearest')/FT
    g_raw=map_coordinates(Zf,[r-0.5,c-0.5],order=1,mode='nearest')/FT
    for k,i in enumerate(idx):
        print(f'{name} mi={p.chainage_mi[i]:8.2f} csv={p.ground_ft[i]:8.1f} mine_minfilt={g_min[k]:8.1f} d={p.ground_ft[i]-g_min[k]:6.1f} raw270={g_raw[k]:8.1f} csv-raw={p.ground_ft[i]-g_raw[k]:7.1f}')
# ---- summit: csv max vs raw-DEM max along same polyline and corridor minimax (cells within 1 cell of polyline)
print('summit check')
for name in ['SC_CARLSBAD__H1','SC_HUNTINGTON__H2','SC_OXNARD__D5','BC_ROSARITO__D5','H1__LAKE_MEAD','D2__GREAT_SALT_LAKE','SC_CARLSBAD__D2']:
    p=pd.read_csv(R+f'data/processed/routes/{name}.csv')
    # densify to 50 m
    x,y=tf.transform(p.lon.values,p.lat.values); s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]
    ss=np.arange(0,s[-1],50.0); xx=np.interp(ss,s,x); yy=np.interp(ss,s,y)
    c,r=inv*(xx,yy); ri,ci=np.floor(r).astype(int),np.floor(c).astype(int)
    rawmax=Zf[ri,ci].max()/FT
    cor=np.zeros(Zf.shape,bool); cor[ri,ci]=True; cor=ndi.binary_dilation(cor,iterations=1,structure=np.ones((3,3)))
    a,b=(ri[0],ci[0]),(ri[-1],ci[-1])
    lo,hi=-500.0,4500.0
    while hi-lo>0.5:
        m=(lo+hi)/2; L,_=ndi.label(cor&(Zf<=m),structure=np.ones((3,3)))
        (hi:=m) if (L[a]>0 and L[a]==L[b]) else (lo:=m)
    print(f'{name}: csv max {p.ground_ft.max():.0f} ft; raw 270m max along polyline {rawmax:.0f}; corridor(+/-1 cell) minimax crossing {hi/FT:.0f} ft; understatement {hi/FT-p.ground_ft.max():.0f} ft')
