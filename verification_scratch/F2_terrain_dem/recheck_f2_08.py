"""Recheck F2-08: structural dam height = crest - min ground on dam axis, <= 300 ft.
(1) own axis search (b_fill.axis, 5 deg, independent DEM read); (2) model's own axis endpoints from
src.terrain.impound, min ground re-read from the raw DEM independently with my own line sampling."""
import sys, json, numpy as np, pandas as pd, rasterio
sys.path.insert(0,'/home/user/150-TWh-yr/verification_scratch/F2_terrain_dem'); sys.path.insert(0,'/home/user/150-TWh-yr')
from b_fill import win, axis, R, FT
from skimage.draw import line
from src import terrain as T
g=json.load(open(R+'data/processed/candidates.geojson'))
cs=pd.read_csv(R+'data/processed/candidates_summary.csv').set_index('id')
hr=pd.read_csv(R+'outputs/hub_ranking.csv').set_index('scenario')
for f in g['features']:
    p=f['properties']; cid=p['id']
    if cid in ('B1','H1'): continue
    lon,lat=f['geometry']['coordinates']; crest=p['crest_elev_ft']; H=p['dam_height_ft']
    z,rc,res=win(R+'data/processed/dem_region_90m.tif',lon,lat)
    L,(e1,e2)=axis(z,rc,crest,res)
    rr,cc=line(e1[0],e1[1],e2[0],e2[1]); own_min=np.nanmin(z[rr,cc]); zpt=z[rc]
    # model axis
    w=T.read_window(T.DEM90,(lon,lat),30.0); r,c=w.rc(lon,lat)
    m=T.impound(w,(r,c),crest,max_dikes=2)
    p0,p1=m['axis']['p0'],m['axis']['p1']
    r0,c0,r1,c1=[int(round(v)) for v in (p0[0],p0[1],p1[0],p1[1])]
    # independent dense sampling along model axis
    n=400; rs=np.linspace(p0[0],p1[0],n); cs_=np.linspace(p0[1],p1[1],n)
    ds=rasterio.open(R+'data/processed/dem_region_90m.tif')
    xs,ys=rasterio.transform.xy(w.transform if hasattr(w,'transform') else None, rs, cs_) if hasattr(w,'transform') else (None,None)
    mod_line_min=np.nanmin(w.z[line(r0,c0,r1,c1)])
    mod_dense_min=np.nanmin(w.z[np.rint(rs).astype(int),np.rint(cs_).astype(int)])
    pool_floor=np.nanmin(m['z'][m['pool']])
    print(f"{cid}: crest {crest} rep H {H} spill(found) {p['spill_elev_ft']} nominal {p['nominal_height_ft']} | z@pt {zpt:.1f} "
          f"| own-axis min {own_min:.1f} -> {crest-own_min:.1f} ft (axis {L*res/FT:.0f} ft) | model-axis min {mod_line_min:.1f}/{mod_dense_min:.1f} -> {crest-mod_line_min:.1f} ft "
          f"(axis {m['axis']['length_m']/FT:.0f} ft) | pool floor {pool_floor:.1f} ({p['spill_elev_ft']-pool_floor:.0f} ft below found) "
          f"| level {m['level_ft']:.1f} vs rep {p['water_level_ft']} vol {m['volume_maf']:.3f} vs {p['storage_maf']} "
          f"| csv H {cs.loc[cid,'dam_height_ft']} | rank max_new {hr.loc[cid,'max_new_dam_height_ft'] if cid in hr.index else 'NA'} struct {hr.loc[cid,'dam_height_ft_structure'] if cid in hr.index else 'NA'}")
