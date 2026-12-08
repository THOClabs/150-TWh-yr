"""F2(b3): reuse model impound() only to extract its own dam axis profile; report max section height & pool floor."""
import sys, json, numpy as np
sys.path.insert(0,'/home/user/150-TWh-yr')
from src import terrain as T
g=json.load(open('/home/user/150-TWh-yr/data/processed/candidates.geojson'))
for f in g['features']:
    p=f['properties']; cid=p['id']
    if cid in ('B1','H1'): continue
    lon,lat=f['geometry']['coordinates']; base=p['spill_elev_ft']; H=p['dam_height_ft']; crest=base+H
    win=T.read_window(T.DEM90,(lon,lat),30.0); r,c=win.rc(lon,lat)
    res=T.impound(win,(r,c),crest)
    if res is None: print(cid,'None'); continue
    prof=res['axis']['profile_ft']; zp=res["z"][res["pool"]] if res["pool"].any() else np.array([np.nan])
    print(f"{cid}: base {base:.1f} reported H {H} crest {crest:.1f} level {res['level_ft']:.1f} vol {res['volume_maf']:.3f} "
          f"axis {res['axis']['length_m']/0.3048:.0f} ft; min ground on axis {np.nanmin(prof):.1f} -> max section {crest-np.nanmin(prof):.0f} ft; "
          f"pool floor min {zp.min():.1f} ({base-zp.min():.0f} ft below 'base'); dikes {[(round(d['height_ft']),round(d['length_m'])) for d in res['dikes']]}; fill {res['dam_fill_yd3']/1e6:.2f} Myd3")
