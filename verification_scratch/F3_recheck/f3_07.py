# Independent check of F3-07: connected component (scipy.ndimage.label) of DEM <= WSE containing the seed's low point;
# max depth = WSE - min ground in component; avg depth = volume/area. Compare to lake_scenarios.csv.
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy import ndimage
FT=0.3048; SQMI=2589988.110336; AF=1233.48183754752
D='/home/user/150-TWh-yr/data/processed/'
seeds={'carson_sink':((-118.4,39.8),180),'sevier':((-113.15,38.9),220),'gsl_desert':((-113.55,40.8),180)}
L=pd.read_csv(D+'lake_scenarios.csv')
with rasterio.open(D+'dem_region_270m.tif') as r:
    for b,(s,wk) in seeds.items():
        x,y=Transformer.from_crs('EPSG:4326',r.crs,always_xy=True).transform(*s); h=wk*1000
        win=from_bounds(x-h,y-h,x+h,y+h,r.transform).round_offsets().round_lengths()
        z=r.read(1,window=win).astype(float); tr=r.window_transform(win); c=abs(r.res[0]*r.res[1])
        z[(z==r.nodata)|~np.isfinite(z)]=np.nan; z/=FT
        row,col=rasterio.transform.rowcol(tr,x,y)
        sub=z[row-20:row+21,col-20:col+21]; k=np.nanargmin(sub); sr,sc=row-20+k//sub.shape[1],col-20+k%sub.shape[1]
        for _,q in L[L.basin_key==b].iterrows():
            E=q.wse_ft; lab,_=ndimage.label(np.nan_to_num(z,nan=1e9)<=E); m=lab==lab[sr,sc]
            A=m.sum()*c/SQMI; V=((E-z[m]).sum()*FT*c)/AF/1e6; mx=E-z[m].min(); av=V*1e6/(A*640)
            lo=np.unravel_index(np.argmin(np.where(m,z,1e9)),z.shape); lon,lat=Transformer.from_crs(r.crs,'EPSG:4326',always_xy=True).transform(*(tr*(lo[1]+.5,lo[0]+.5)))
            print(f"{b:12s} a={q.area_sqmi:5.0f} wse={E:6.0f} A={A:7.0f}/{q.dem_area_sqmi:7.0f} max={mx:6.1f}/{q.max_depth_ft:6.1f} avg={av:6.1f}/{q.avg_depth_ft:6.1f} ok={av<=mx} csv_ok={q.avg_depth_ft<=q.max_depth_ft} minpt=({lon:.2f},{lat:.2f}) zmin={z[m].min():.0f}")
