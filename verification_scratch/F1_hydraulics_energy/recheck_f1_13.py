import rasterio, numpy as np, geopandas as gpd
from pyproj import Transformer
g=gpd.read_file('data/processed/candidates.geojson')
src=rasterio.open('data/processed/dem_region_90m.tif'); z=src.read(1).astype(float); z[z==src.nodata]=np.nan
print(src.crs, src.res)
tf=Transformer.from_crs(4326,src.crs,always_xy=True)
FT=3.28084
def win(r,c,k): return z[max(r-k,0):r+k+1, max(c-k,0):c+k+1]
for _,h in g.iterrows():
    x,y=tf.transform(h.lon,h.lat); r,c=src.index(x,y)
    lvl=h.water_level_ft
    # cells below pool level within radius, min ground
    out=[]
    for k in (3,6,11):
        w=win(r,c,k)*FT; out.append(np.nanmin(w))
    # steepest-descent walk from dam point for 3 km
    rr,cc=r,c; path=[z[rr,cc]*FT]
    for _ in range(40):
        w=win(rr,cc,1); i=np.nanargmin(w); dr,dc=divmod(i,w.shape[1]); dr-=1 if rr>0 else 0; dc-=1 if cc>0 else 0
        if w.flat[i]>=z[rr,cc]: break
        rr,cc=rr+dr,cc+dc; path.append(z[rr,cc]*FT)
    print(h.id, f"lvl {lvl:.1f} tw_rep {h.tailwater_ft:.1f} found {h.spill_elev_ft:.1f} | DEM@pt {z[r,c]*FT:.1f} min270 {out[0]:.1f} min540 {out[1]:.1f} min1km {out[2]:.1f} descent-end {path[-1]:.1f} ({len(path)} steps)")
# Lees Ferry / below GCD
for nm,lo,la in [('GCD_dam',-111.4844,36.9375),('below_GCD_1km',-111.488,36.945),('LeesFerry',-111.588,36.865)]:
    x,y=tf.transform(lo,la); r,c=src.index(x,y); print(nm, f"{z[r,c]*FT:.1f}", f"min270 {np.nanmin(win(r,c,3))*FT:.1f}")
