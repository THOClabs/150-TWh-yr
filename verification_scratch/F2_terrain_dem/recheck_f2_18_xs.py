"""Independent cross-section lower bound near SC_OXNARD__D5 summit: max over along-track of min over perpendicular
+/-270 m line, nearest-cell vs own bilinear, raw 90 m DEM."""
import numpy as np, pandas as pd, rasterio
from pyproj import Transformer
R='/home/user/150-TWh-yr/'; FT=0.3048
tf=Transformer.from_crs(4326,5070,always_xy=True); ds=rasterio.open(R+'data/processed/dem_region_90m.tif')
p=pd.read_csv(R+'data/processed/routes/SC_OXNARD__D5.csv'); p=p[(p.chainage_mi>447)&(p.chainage_mi<454)]
x,y=tf.transform(p.lon.values,p.lat.values); s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]
ss=np.arange(0,s[-1],10.0); xx=np.interp(ss,s,x); yy=np.interp(ss,s,y)
w=rasterio.windows.from_bounds(xx.min()-1000,yy.min()-1000,xx.max()+1000,yy.max()+1000,ds.transform).round_offsets().round_lengths()
Z=ds.read(1,window=w).astype(float); tr=ds.window_transform(w); inv=~tr
dx=np.gradient(xx); dy=np.gradient(yy); L=np.hypot(dx,dy); nx,ny=-dy/L,dx/L
offs=np.linspace(-270,270,61)
def nn(X,Y):
    c,r=inv*(X,Y); return Z[np.floor(r).astype(int),np.floor(c).astype(int)]
def bil(X,Y):
    c,r=inv*(X,Y); c-=0.5; r-=0.5; c0=np.floor(c).astype(int); r0=np.floor(r).astype(int); fc=c-c0; fr=r-r0
    return Z[r0,c0]*(1-fc)*(1-fr)+Z[r0,c0+1]*fc*(1-fr)+Z[r0+1,c0]*(1-fc)*fr+Z[r0+1,c0+1]*fc*fr
for f in (nn,bil):
    m=np.min([f(xx+o*nx,yy+o*ny) for o in offs],axis=0)
    print(f.__name__,'max cross-track min ft',round(m.max()/FT,1))
