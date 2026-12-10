# Recheck round 2 of F3-07: component (scipy.ndimage.label) of DEM<=WSE holding seed low point;
# robust floor = n1-th lowest cell, n1=ceil(1 sq mi / cell area); also 7x7 median floor as a 2nd robust estimator.
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy import ndimage
FT=0.3048; SQMI=2589988.110336; AF=1233.48183754752
D='/home/user/150-TWh-yr/data/processed/'
seeds={'carson_sink':((-118.4,39.8),180),'sevier':((-113.15,38.9),220),'gsl_desert':((-113.55,40.8),180)}
L=pd.read_csv(D+'lake_scenarios.csv'); worst=0
with rasterio.open(D+'dem_region_270m.tif') as r:
    for b,(s,wk) in seeds.items():
        x,y=Transformer.from_crs('EPSG:4326',r.crs,always_xy=True).transform(*s); h=wk*1000
        win=from_bounds(x-h,y-h,x+h,y+h,r.transform).round_offsets().round_lengths()
        z=r.read(1,window=win).astype(float); tr=r.window_transform(win); c=abs(r.res[0]*r.res[1])
        z[(z==r.nodata)|~np.isfinite(z)]=np.nan; z/=FT
        n1=int(np.ceil(SQMI/c)); med=ndimage.median_filter(np.nan_to_num(z,nan=1e9),size=7)
        row,col=rasterio.transform.rowcol(tr,x,y)
        sub=z[row-20:row+21,col-20:col+21]; k=np.nanargmin(sub); sr,sc=row-20+k//sub.shape[1],col-20+k%sub.shape[1]
        for _,q in L[L.basin_key==b].iterrows():
            E=q.wse_ft; lab,_=ndimage.label(np.nan_to_num(z,nan=1e9)<=E); m=lab==lab[sr,sc]
            zs=np.sort(z[m]); A=m.sum()*c/SQMI; V=((E-zs).sum()*FT*c)/AF/1e6; av=V*1e6/(A*640)
            mx_raw=E-zs[0]; mx_n1=E-zs[n1-1]; mx_med=E-med[m].min()
            exp = mx_n1 if not q.standalone else E-q.bed_elev_ft
            d=abs(exp-q.max_depth_ft); worst=max(worst,d)
            print(f"{b:11s} a={q.area_sqmi:5.0f} st={q.standalone!s:5} n1={n1} A={A:6.0f}/{q.dem_area_sqmi:6.0f} raw={mx_raw:6.1f} n1floor={mx_n1:6.1f} med7={mx_med:6.1f} csv={q.max_depth_ft:6.1f} diff={d:5.1f} avg={av:6.1f}/{q.avg_depth_ft:6.1f} avg<=max={q.avg_depth_ft<=q.max_depth_ft} floor={E-q.max_depth_ft:.0f}ft")
print('worst |expected-csv| ft =',round(worst,2))
