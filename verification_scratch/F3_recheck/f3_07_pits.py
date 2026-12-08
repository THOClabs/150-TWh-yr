# Pit-robust floor of the merged component: lowest elevation at which >=1 sq mi of the component is at/below it
# (same rule src/demand.py basin_lake uses for the seed-basin bed). Compare to csv max_depth_ft.
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy import ndimage
FT=0.3048; SQMI=2589988.110336
D='/home/user/150-TWh-yr/data/processed/'
seeds={'carson_sink':((-118.4,39.8),180),'sevier':((-113.15,38.9),220),'gsl_desert':((-113.55,40.8),180)}
L=pd.read_csv(D+'lake_scenarios.csv'); L=L[L.standalone==False]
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
            zs=np.sort(z[m]); n1=int(np.ceil(SQMI/c)); floor=zs[n1-1]
            print(f"{b:12s} a={q.area_sqmi:5.0f} wse={E:.0f} raw_min={zs[0]:.0f} floor_1sqmi={floor:.0f} "
                  f"max_depth_robust={E-floor:.1f} csv={q.max_depth_ft} avg={q.avg_depth_ft} cells_below_robust_floor={n1-1}")
