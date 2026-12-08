"""Recheck F2-18 (round 1): CSV max non-tunnel ground vs corridor minimax (+/-270 m, disk) on raw 3DEP 90 m DEM.
Independent: own windowed read, own corridor, own binary-search minimax; tunnel cells passable."""
import numpy as np, pandas as pd, rasterio, sys
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy import ndimage as ndi
import os; RR=float(os.environ["RR"]); R='/home/user/150-TWh-yr/'; FT=0.3048
tf=Transformer.from_crs(4326,5070,always_xy=True)
ds=rasterio.open(R+'data/processed/dem_region_90m.tif')
names=sys.argv[1:] or ['SC_CARLSBAD__H1','SC_HUNTINGTON__H2','SC_OXNARD__D5','BC_ROSARITO__D5','H1__LAKE_MEAD','D2__GREAT_SALT_LAKE','SC_CARLSBAD__D2','SC_OXNARD__H1','SC_OXNARD__D1','SC_OXNARD__D3','SC_OXNARD__D4','SC_OXNARD__H2']
yy0,xx0=np.mgrid[-3:4,-3:4]; disk=(xx0**2+yy0**2)<=RR   # radius 3 cells = 270 m
out=[]
for name in names:
    p=pd.read_csv(R+f'data/processed/routes/{name}.csv')
    x,y=tf.transform(p.lon.values,p.lat.values); s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]
    ss=np.arange(0,s[-1],20.0); xx=np.interp(ss,s,x); yy=np.interp(ss,s,y)
    tun=np.interp(ss,s,p.tunnel.values.astype(float))>0.5
    w=from_bounds(xx.min()-2000,yy.min()-2000,xx.max()+2000,yy.max()+2000,ds.transform).round_offsets().round_lengths()
    Z=ds.read(1,window=w,boundless=True,fill_value=ds.nodata).astype(float); tr=ds.window_transform(w)
    nod=(Z==ds.nodata)|np.isnan(Z)
    c,r=(~tr)*(xx,yy); ri,ci=np.floor(r).astype(int),np.floor(c).astype(int)
    path=np.zeros(Z.shape,bool); path[ri,ci]=True
    cor=ndi.binary_dilation(path,structure=disk)
    tc=np.zeros(Z.shape,bool); tc[ri[tun],ci[tun]]=True
    Zf=np.where(nod,-1e4,Z)  # ocean/nodata passable (below sea level)
    a,b=(ri[0],ci[0]),(ri[-1],ci[-1])
    # start/end: allow reaching endpoint region (first/last 1 km)
    lo,hi=-500.0,4500.0
    while hi-lo>0.3:
        m=(lo+hi)/2; L,_=ndi.label(cor&((Zf<=m)|tc),structure=np.ones((3,3)))
        ok=L[a]>0 and L[a]==L[b]
        if ok: hi=m
        else: lo=m
    nt=p[p.tunnel==0]
    onpath=Zf[ri[~tun],ci[~tun]].max()/FT
    out.append(dict(route=name,csv_max_nontunnel_ft=round(nt.ground_ft.max()),corridor_minimax_ft=round(hi/FT),
        under_ft=round(hi/FT-nt.ground_ft.max()),onpath_max_ft=round(onpath),tunnel_mi=round(p.tunnel.sum()*0.5,1),
        endpoints_nodata=bool(nod[a] or nod[b])))
df=pd.DataFrame(out); print(df.to_string())
df.to_csv(R+'verification_scratch/F2_terrain_dem/recheck_f2_18_r'+os.environ['RR']+'.csv',index=False)
