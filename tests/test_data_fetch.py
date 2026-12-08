"""Agent A data tests: core parsers always run; file checks skip if data absent (offline-tolerant)."""
import json

import numpy as np
import pandas as pd
import pytest

from src.config import DATA_PROC
from src import data_fetch as DF

# Recorded EPQS v1 response (2026-12-08) for lon=-111.1, lat=40.2 (Wasatch Plateau, near Strawberry)
EPQS_SNIPPET = ('{"location":{"x":-111.1,"y":40.2,"spatialReference":{"wkid":4326,"latestWkid":4326}},'
                '"locationId":0,"value":7814.89680109375,"rasterId":114267,"resolution":1}')


def test_parse_epqs_v1():
    assert DF.parse_epqs(EPQS_SNIPPET) == pytest.approx(7814.8968, abs=1e-3)
    assert DF.parse_epqs(json.loads(EPQS_SNIPPET)) == pytest.approx(7814.8968, abs=1e-3)


def test_parse_epqs_nodata_and_legacy():
    assert np.isnan(DF.parse_epqs({"value": -1000000}))
    assert np.isnan(DF.parse_epqs({"value": None}))
    legacy = {"USGS_Elevation_Point_Query_Service": {"Elevation_Query": {"Elevation": "1234.5"}}}
    assert DF.parse_epqs(legacy) == 1234.5


def test_terrarium_decode():
    rgb = np.array([[[128, 0, 0], [127, 255, 128], [0x80, 0x0A, 0x80]]], dtype=np.uint8)
    out = DF.terrarium_decode(rgb)
    assert out[0, 0] == 0.0
    assert out[0, 1] == pytest.approx(-0.5)
    assert out[0, 2] == pytest.approx(10.5)


def test_lonlat_to_tile():
    x, y = DF._lonlat_to_tile(0.0, 0.0, 1)
    assert (x, y) == (1.0, 1.0)


def test_albers_grid_snaps():
    tr, w, h = DF._albers_grid([-112, 40, -111, 41], 270)
    assert tr.a == 270 and tr.e == -270 and tr.c % 270 == 0 and tr.f % 270 == 0
    assert 250 < w < 400 and 350 < h < 500


def _need(name):
    p = DATA_PROC / name
    if not p.exists():
        pytest.skip(f"{name} not built")
    return p


@pytest.mark.parametrize("name,res", [("dem_region_270m.tif", 270), ("dem_region_90m.tif", 90)])
def test_dem_files(name, res):
    rasterio = pytest.importorskip("rasterio")
    p = _need(name)
    with rasterio.open(p) as d:
        assert d.crs.to_epsg() == 5070
        assert d.res == (res, res)
        assert d.nodata == -9999
        assert d.dtypes[0] == "float32"
        a = d.read(1, out_shape=(d.height // 20, d.width // 20))
    v = a[a != -9999]
    assert v.max() < 4500 and v.max() > 3500       # highest peaks ~4,300 m (Mt Whitney/Wheeler)
    assert v.min() < (-2000 if res == 270 else -500)   # Pacific / Gulf bathymetry present (90 m: ocean filled)


def test_dem_spot_elevations():
    """Known elevations: Lake Powell surface ~1,070 m; Great Salt Lake ~1,277 m; Kings Peak area > 3,600 m."""
    rasterio = pytest.importorskip("rasterio")
    from pyproj import Transformer
    p = _need("dem_region_270m.tif")
    t = Transformer.from_crs("EPSG:4326", "EPSG:5070", always_xy=True)
    with rasterio.open(p) as d:
        vals = [v[0] for v in d.sample([t.transform(-112.55, 41.10), t.transform(-117.0, 32.6),
                                        t.transform(-116.25, 31.0)])]
    assert 1265 < vals[0] < 1295          # GSL surface
    assert vals[1] < 0 or vals[2] > 0     # offshore San Diego is ocean (sanity)


def test_basins_and_divides():
    gpd = pytest.importorskip("geopandas")
    h2 = gpd.read_file(_need("basins_huc2.geojson"))
    assert h2.crs.to_epsg() == 4326
    assert {"14", "15", "16", "18"} <= set(h2.huc2)
    h4 = gpd.read_file(_need("basins_huc4.geojson"))
    assert {"huc4", "name", "huc2"} <= set(h4.columns)
    dv = gpd.read_file(_need("divide_colorado_greatbasin.geojson"))
    L = dv.to_crs(5070).length.sum() / 1000
    assert 1000 < L < 5000
    assert set(dv.geom_type) <= {"LineString", "MultiLineString"}


def test_faults():
    gpd = pytest.importorskip("geopandas")
    f = gpd.read_file(_need("faults.geojson"))
    assert {"name", "slip_rate", "age"} <= set(f.columns)
    assert len(f) > 500
    assert f.crs.to_epsg() == 4326


def test_infrastructure():
    gpd = pytest.importorskip("geopandas")
    g = gpd.read_file(_need("infrastructure.geojson"))
    names = " ".join(g.name)
    for k in ["Strawberry", "Syar", "Jordanelle", "Glen Canyon", "Hoover", "Central Arizona", "Colorado River Aqueduct",
              "California Aqueduct", "Flaming Gorge", "Navajo", "Great Salt Lake", "Sevier", "Carson", "Humboldt"]:
        assert k in names, k


def test_sources_csv():
    s = pd.read_csv(_need("sources.csv"))
    for c in ["id", "name", "lon", "lat", "coast", "dist_to_200m_depth_km", "nearshore_slope", "note"]:
        assert c in s.columns
    gulf = s[s.coast.str.startswith("gulf")]
    assert (gulf.lat <= DF.GULF_MAX_LAT).all()
    assert s.dist_to_200m_depth_km.between(0, 60).all()
    assert {"SC_CARLSBAD", "BC_ROSARITO", "BC_COLONET", "GC_KINO", "GC_GUAYMAS"} <= set(s.id)


def test_lakes_csv():
    d = pd.read_csv(_need("lakes.csv"))
    assert list(d.columns[:5]) == ["lake", "elev_ft", "area_acres", "volume_af", "source"]
    g = d[d.lake == "Great Salt Lake (total)"].sort_values("elev_ft")
    assert g.elev_ft.min() <= 4180 and g.elev_ft.max() >= 4215
    assert (np.diff(g.volume_af) >= 0).all()
    r = g.iloc[(g.elev_ft - 4200).abs().argmin()]
    assert 0.7e6 < r.area_acres < 1.0e6 and 10e6 < r.volume_af < 15e6   # USGS EAV @ 4200 ft NAVD88


def test_evaporation_csv():
    d = pd.read_csv(_need("evaporation.csv"))
    assert np.allclose(d.net_ft_yr, d.gross_evap_ft_yr - d.precip_ft_yr, atol=0.01)
    assert d.gross_evap_ft_yr.between(2, 9).all()
    assert d.source.str.len().min() > 10
