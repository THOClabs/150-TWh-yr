"""F2(c): basin membership of dam points & outlets from local WBD HUC2/4 + live WBD HUC8 query."""
import json, urllib.request, urllib.parse, geopandas as gpd
from shapely.geometry import Point
R='/home/user/150-TWh-yr/'
h2=gpd.read_file(R+'data/processed/basins_huc2.geojson'); h4=gpd.read_file(R+'data/processed/basins_huc4.geojson')
def huc8(lon,lat):
    q=dict(geometry=f'{lon},{lat}',geometryType='esriGeometryPoint',inSR=4326,spatialRel='esriSpatialRelIntersects',
           outFields='huc8,name',returnGeometry='false',f='json')
    u='https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer/4/query?'+urllib.parse.urlencode(q)
    try:
        d=json.load(urllib.request.urlopen(u,timeout=60)); return [(f['attributes']['huc8'],f['attributes']['name']) for f in d['features']]
    except Exception as e: return str(e)[:60]
g=json.load(open(R+'data/processed/candidates.geojson'))
for f in g['features']:
    p=f['properties']
    pts=[('dam',*f['geometry']['coordinates'])]
    if p.get('tunnel_exit_lon'): pts.append(('tunnel_exit',p['tunnel_exit_lon'],p['tunnel_exit_lat']))
    for k,lon,lat in pts:
        P=Point(lon,lat)
        a=h4[h4.contains(P)][['huc4','name']].values.tolist(); b=h2[h2.contains(P)]['huc2'].tolist()
        print(p['id'],k,round(lon,4),round(lat,4),'HUC2',b,'HUC4',a,'HUC8',huc8(lon,lat),'| claimed',p['basins_reached'])
