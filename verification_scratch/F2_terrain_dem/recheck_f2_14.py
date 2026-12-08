# Independent hypsometry: connected component (4-conn) of cells <= L containing the basin low point.
import sys, numpy as np, rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy import ndimage
FT=0.3048; SQMI=2589988.110336; ACRE_FT_PER_MAF=1e6; M3_PER_AF=1233.48183754752
def hyp(dem, lon, lat, wkm, levels):
    with rasterio.open(dem) as r:
        x,y=Transformer.from_crs(4326,r.crs,always_xy=True).transform(lon,lat)
        h=wkm*1000; win=from_bounds(x-h,y-h,x+h,y+h,r.transform).round_offsets().round_lengths()
        z=r.read(1,window=win).astype(float); tr=r.window_transform(win); ca=abs(r.res[0]*r.res[1]); nod=r.nodata
    z[(z==nod)|~np.isfinite(z)]=np.nan; z/=FT
    row,col=rasterio.transform.rowcol(tr,x,y); n=int(round(20*270/abs(tr.a)))
    sub=z[row-n:row+n+1,col-n:col+n+1]; k=np.nanargmin(sub); sr,sc=row-n+k//sub.shape[1],col-n+k%sub.shape[1]
    out=[]
    for L in levels:
        m=np.nan_to_num(z,nan=1e9)<=L; lab,_=ndimage.label(m); c=lab==lab[sr,sc]
        a=c.sum()*ca/SQMI; v=((L-z[c])*FT*ca).sum()/M3_PER_AF/1e6
        edge=c[0].any()|c[-1].any()|c[:,0].any()|c[:,-1].any()
        out.append((L,a,v,edge))
    return z[sr,sc],out
dem=sys.argv[1]
for name,lon,lat,w,lv in [("carson",-118.4,39.8,180,list(range(3880,3960,10))+[3935,3936,3937,3938,3939,3940,3941,4100,4150,4155,4158,4159,4160,4161,4162,4165,4170]),
                          ("sevier",-113.15,38.9,220,[4550,4580,4600,4601,4602,4603,4604,4610])]:
    zmin,o=hyp(dem,lon,lat,w,lv); print(name,"min",round(zmin,1))
    for L,a,v,e in o: print(f"  {L} ft: {a:8.1f} sqmi {v:8.2f} MAF edge={e}")
