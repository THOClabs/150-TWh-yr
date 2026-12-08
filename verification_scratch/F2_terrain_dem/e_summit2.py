"""F2(e2): summit understatement excluding tunnelled reaches (tunnel cells made passable)."""
import numpy as np, pandas as pd, rasterio
from pyproj import Transformer
from scipy import ndimage as ndi
R='/home/user/150-TWh-yr/'; FT=0.3048
tf=Transformer.from_crs(4326,5070,always_xy=True)
ds=rasterio.open(R+'data/processed/dem_region_270m.tif'); Z=ds.read(1).astype(float); Zf=np.where(Z==ds.nodata,0.0,Z); inv=~ds.transform
S=pd.read_csv(R+'data/processed/routes_summary.csv')
out=[]
names=['SC_CARLSBAD__H1','SC_HUNTINGTON__H2','SC_OXNARD__D5','BC_ROSARITO__D5','H1__LAKE_MEAD','D2__GREAT_SALT_LAKE','SC_CARLSBAD__D2','SC_OXNARD__H1','SC_OXNARD__D1','SC_OXNARD__D3','SC_OXNARD__D4','SC_OXNARD__H2']
for name in names:
    p=pd.read_csv(R+f'data/processed/routes/{name}.csv')
    x,y=tf.transform(p.lon.values,p.lat.values); s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]
    ss=np.arange(0,s[-1],50.0); xx=np.interp(ss,s,x); yy=np.interp(ss,s,y)
    tun=np.interp(ss,s,p.tunnel.values.astype(float))>0.5
    c,r=inv*(xx,yy); ri,ci=np.floor(r).astype(int),np.floor(c).astype(int)
    cor=np.zeros(Zf.shape,bool); cor[ri,ci]=True; cor=ndi.binary_dilation(cor,structure=np.ones((3,3)))
    tc=np.zeros(Zf.shape,bool); tc[ri[tun],ci[tun]]=True
    a,b=(ri[0],ci[0]),(ri[-1],ci[-1])
    lo,hi=-500.0,4500.0
    while hi-lo>0.5:
        m=(lo+hi)/2; L,_=ndi.label(cor&((Zf<=m)|tc),structure=np.ones((3,3)))
        (hi:=m) if (L[a]>0 and L[a]==L[b]) else (lo:=m)
    nt=p[p.tunnel==0]
    out.append(dict(route=name,csv_max_nontunnel_ft=round(nt.ground_ft.max()),corridor_minimax_ft=round(hi/FT),under_ft=round(hi/FT-nt.ground_ft.max()),
        tunnel_mi=round(p.tunnel.sum()*0.5,1)))
print(pd.DataFrame(out).to_string())
