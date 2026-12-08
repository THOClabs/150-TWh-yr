"""F2(f): recompute Qfault counts/km within 10 km (distance-based) from faults.geojson."""
import json, geopandas as gpd, pandas as pd
from shapely.geometry import Point, LineString
from shapely.ops import unary_union
R='/home/user/150-TWh-yr/'
F=gpd.read_file(R+'data/processed/faults.geojson'); print('features',len(F),F.crs, list(F.columns)[:8])
F5=F.to_crs(5070)
C=pd.read_csv(R+'data/processed/candidates_summary.csv').set_index('id')
H=pd.read_csv(R+'outputs/hub_ranking.csv').set_index('scenario')
for cid in ['H1','H2','B1','D1','D2','D3','D4','D5']:
    c=C.loc[cid]
    pt=gpd.GeoSeries([Point(c.lon,c.lat)],crs=4326).to_crs(5070).iloc[0]
    n_pt=int((F5.distance(pt)<=10000).sum())
    geoms=[pt]
    if H.loc[cid,'hub_tunnel_km']>0 and pd.notna(c.tunnel_exit_lon):
        geoms.append(gpd.GeoSeries([LineString([(c.lon,c.lat),(c.tunnel_exit_lon,c.tunnel_exit_lat)])],crs=4326).to_crs(5070).iloc[0])
    g=unary_union(geoms)
    d=F5.distance(g); hit=F5[d<=10000]
    zone=g.buffer(10000,quad_segs=64)
    km=hit.intersection(zone).length.sum()/1000
    print(f"{cid}: dam-pt count mine {n_pt} vs candidates {c.qfaults_within_buffer} | ranking (pt+tunnel) count mine {len(hit)} vs {H.loc[cid,'qfault_count_n']}, km mine {km:.2f} vs {H.loc[cid,'seismic_qfault_km']:.2f} | names {list(hit.get('name',pd.Series()).astype(str))[:4]}")
