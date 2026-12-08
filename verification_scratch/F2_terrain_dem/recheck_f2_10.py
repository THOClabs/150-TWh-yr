# Recheck F2-10: tunnel exit of old D5 (now D4) must not reach LAKE_POWELL by river.
import geopandas as gpd, pandas as pd
from shapely.geometry import Point
g = gpd.read_file("data/processed/basins_huc8_1407.geojson")
p = Point(-112.0524, 37.7316)
print(g[g.contains(p)][["huc8", "name", "below_glen_canyon"]])
c = pd.read_csv("data/processed/candidates_summary.csv").set_index("id")
print(c.loc["D4", ["basins_reached", "to_LAKE_POWELL", "to_LAKE_MEAD", "prescore"]])
r = pd.read_csv("data/processed/routes_summary.csv")
print(r[(r["from"] == "D4") & (r["to"] == "LAKE_POWELL")][["design", "gravity"]])
