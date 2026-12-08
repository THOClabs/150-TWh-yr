"""F2(d): independent lake hypsometry: Carson Sink area/vol at 3,940 ft; Sevier spill level; (90 m DEM)."""
import numpy as np, rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy import ndimage as ndi
R='/home/user/150-TWh-yr/'; FT=0.3048; AF=1233.48183754752; SQMI=2589988.110336
tf=Transformer.from_crs(4326,5070,always_xy=True)
ds=rasterio.open(R+'data/processed/dem_region_90m.tif')
def load(lon0,lat0,lon1,lat1):
    xs,ys=tf.transform([lon0,lon1,lon0,lon1],[lat0,lat0,lat1,lat1])
    w=from_bounds(min(xs),min(ys),max(xs),max(ys),ds.transform).round_offsets().round_lengths()
    z=ds.read(1,window=w).astype(float); z[z==ds.nodata]=np.nan
    return z/FT, ds.window_transform(w)
def rc(T,lon,lat):
    x,y=tf.transform(lon,lat); c,r=~T*(x,y); return int(r),int(c)
def comp(z,seed,L):
    lab,_=ndi.label(np.nan_to_num(z,nan=1e9)<L); return lab==lab[seed]
cell=90*90
# Carson
z,T=load(-119.6,38.9,-117.3,40.9); s=rc(T,-118.4,39.8)
# seed: lowest cell within 5 km
r0,c0=s; sub=z[r0-55:r0+56,c0-55:c0+56]; k=np.unravel_index(np.nanargmin(sub),sub.shape); s=(r0-55+k[0],c0-55+k[1])
print('Carson seed bed ft',round(z[s],1))
for L in [3900,3920,3930,3935,3940,3950]:
    m=comp(z,s,L); a=m.sum()*cell/SQMI; v=np.nansum(L-z[m])*FT*cell/AF/1e6
    edge=m[0].any()|m[-1].any()|m[:,0].any()|m[:,-1].any()
    print(f'Carson L={L} ft area={a:.0f} sqmi vol={v:.2f} MAF avg_depth={v*1e6*AF/(a*SQMI)/FT:.1f} ft edge={edge}')
# Sevier spill
z,T=load(-114.6,37.6,-111.6,41.4); s=rc(T,-113.15,38.9)
r0,c0=s; sub=z[r0-55:r0+56,c0-55:c0+56]; k=np.unravel_index(np.nanargmin(sub),sub.shape); s=(r0-55+k[0],c0-55+k[1])
g=rc(T,-113.55,40.8)
print('Sevier seed bed ft',round(z[s],1),'GSL desert test pt ft',round(z[g],1))
lo,hi=float(z[s]),4800.0
def merged(L):
    m=comp(z,s,L); return m[g] or m[0].any()|m[-1].any()|m[:,0].any()|m[:,-1].any()
assert merged(hi)
while hi-lo>0.5:
    mid=(lo+hi)/2
    (hi:=mid) if merged(mid) else (lo:=mid)
m=comp(z,s,lo); a=m.sum()*cell/SQMI; v=np.nansum(lo-z[m])*FT*cell/AF/1e6
print(f'Sevier spill ~{lo:.1f}-{hi:.1f} ft; standalone at {lo:.1f}: {a:.0f} sqmi {v:.1f} MAF; merges with GSL-desert pt: {comp(z,s,hi)[g]}')
# locate spill cell: cells in hi comp not in lo comp, lowest-z near the boundary
mh=comp(z,s,hi); new=mh&~m
d=ndi.binary_dilation(m)&new
if d.any():
    k=np.argwhere(d)[0]; x,y=T*(k[1]+.5,k[0]+.5); lon,lat=Transformer.from_crs(5070,4326,always_xy=True).transform(x,y); print('spill near',round(lon,3),round(lat,3))
