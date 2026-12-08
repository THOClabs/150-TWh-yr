import numpy as np, rasterio
from rasterio.warp import transform
from scipy import ndimage
p="/home/user/150-TWh-yr/data/processed/dem_region_270m.tif"
with rasterio.open(p) as d:
    print(d.crs, d.res, d.nodata)
    x,y=transform("EPSG:4326",d.crs,[-113.15],[38.9])
    r,c=d.index(x[0],y[0])
    win=int(220e3/abs(d.res[0])) if d.crs.is_projected else int(2.0/abs(d.res[0]))
    r0,c0=max(r-win,0),max(c-win,0)
    z=d.read(1,window=((r0,r+win),(c0,c+win))).astype(float)
    if d.nodata is not None: z[z==d.nodata]=np.nan
    rr,cc=r-r0,c-c0
    if d.crs.is_projected: pa=abs(d.res[0]*d.res[1])
    else:
        lat=38.9; pa=abs(d.res[0]*d.res[1])*(111320**2)*np.cos(np.radians(lat))
zf=z*3.28084  # assume meters
# seed = local min near the point
sub=zf[rr-20:rr+21,cc-20:cc+21]; i,j=np.unravel_index(np.nanargmin(sub),sub.shape); rr,cc=rr-20+i,cc-20+j
print("bed ft",zf[rr,cc])
prev=0
for h in np.arange(4598,4604,0.25):
    lab,_=ndimage.label(np.nan_to_num(zf,nan=1e9)<=h)
    reg=lab==lab[rr,cc]; a=reg.sum()*pa/2.58999e6
    edge=reg[0].any() or reg[-1].any() or reg[:,0].any() or reg[:,-1].any()
    print(int(h),round(a,1),edge)
    if a>prev*1.5 and prev>100: print("JUMP at",h,"from",round(prev,1),"to",round(a,1)); break
    prev=a
