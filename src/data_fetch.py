"""data_fetch — Agent A data acquisition. All downloads idempotent + cached under data/raw.

Run everything:  python -m src.data_fetch all
Individual steps: python -m src.data_fetch dem270 | dem90 | basins | faults | sources | infra | lakes | evap

Sources are listed in data/SOURCES.md. Elevations in rasters are metres; EPQS helper returns ft.
"""
from __future__ import annotations

import io
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from src.config import DATA_PROC, DATA_RAW, FT, load_params

UA = {"User-Agent": "western-water-hub-study/0.1 (research script)"}
TDEP_EXPORT = "https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage"
EPQS = "https://epqs.nationalmap.gov/v1/json"
TERRARIUM = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"
WBD = "https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer"
QFAULTS = "https://earthquake.usgs.gov/arcgis/rest/services/haz/Qfaults/MapServer"
NODATA = -9999.0
DST_CRS = "EPSG:5070"


# ----------------------------------------------------------------------------- http
def _session():
    import requests
    s = requests.Session()
    s.headers.update(UA)
    return s


def _get(url, params=None, retries=4, timeout=180, sess=None):
    sess = sess or _session()
    last = None
    for i in range(retries):
        try:
            r = sess.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r
            last = RuntimeError(f"HTTP {r.status_code} for {r.url}")
            if r.status_code == 404:
                break
        except Exception as e:  # network hiccup
            last = e
        time.sleep(2 * (i + 1))
    raise last


# ----------------------------------------------------------------------------- EPQS
def parse_epqs(payload: dict | str) -> float:
    """Parse an EPQS v1 JSON response -> elevation in ft (NaN if no data)."""
    if isinstance(payload, str):
        payload = json.loads(payload)
    v = payload.get("value")
    if v is None and "USGS_Elevation_Point_Query_Service" in payload:  # legacy schema
        v = payload["USGS_Elevation_Point_Query_Service"]["Elevation_Query"]["Elevation"]
    try:
        v = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return float("nan") if v <= -1e5 else v


def sample_epqs(lon: float, lat: float) -> float:
    """USGS EPQS point elevation, ft NAVD88 (3DEP best available)."""
    r = _get(EPQS, params={"x": lon, "y": lat, "units": "Feet", "wkid": 4326}, timeout=60)
    return parse_epqs(r.json())


# ----------------------------------------------------------------------------- terrarium
def terrarium_decode(rgb: np.ndarray) -> np.ndarray:
    """Mapzen/AWS Terrarium PNG -> metres: R*256 + G + B/256 - 32768."""
    rgb = rgb.astype(np.float64)
    return (rgb[..., 0] * 256.0 + rgb[..., 1] + rgb[..., 2] / 256.0 - 32768.0).astype(np.float32)


def _lonlat_to_tile(lon, lat, z):
    n = 2 ** z
    x = (lon + 180.0) / 360.0 * n
    y = (1.0 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2.0 * n
    return x, y


def _fetch_terrarium_tile(z, x, y, sess):
    cache = DATA_RAW / "cache" / "terrarium" / str(z) / str(x) / f"{y}.png"
    if not cache.exists():
        cache.parent.mkdir(parents=True, exist_ok=True)
        r = _get(TERRARIUM.format(z=z, x=x, y=y), sess=sess, timeout=60)
        cache.write_bytes(r.content)
    from PIL import Image
    return terrarium_decode(np.asarray(Image.open(cache).convert("RGB")))


def fetch_terrarium_mosaic(bbox_lonlat, z: int, out_path: Path) -> Path:
    """Mosaic AWS Terrarium tiles (EPSG:3857) covering bbox to a GeoTIFF (native 3857)."""
    import rasterio
    from rasterio.transform import from_origin
    out_path = Path(out_path)
    if out_path.exists():
        return out_path
    w, s, e, n = bbox_lonlat
    x0, y0 = _lonlat_to_tile(w, n, z)
    x1, y1 = _lonlat_to_tile(e, s, z)
    xs = range(int(x0), int(x1) + 1)
    ys = range(int(y0), int(y1) + 1)
    sess = _session()
    arr = np.full((len(ys) * 256, len(xs) * 256), NODATA, np.float32)
    jobs = [(i, j, x, y) for j, y in enumerate(ys) for i, x in enumerate(xs)]
    with ThreadPoolExecutor(16) as ex:
        tiles = list(ex.map(lambda t: (t, _fetch_terrarium_tile(z, t[2], t[3], sess)), jobs))
    for (i, j, _, _), t in tiles:
        arr[j * 256:(j + 1) * 256, i * 256:(i + 1) * 256] = t
    world = 2 * math.pi * 6378137.0
    res = world / (256 * 2 ** z)
    left = -world / 2 + xs[0] * 256 * res
    top = world / 2 - ys[0] * 256 * res
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(out_path, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1], count=1,
                       dtype="float32", crs="EPSG:3857", transform=from_origin(left, top, res, res),
                       nodata=NODATA, compress="deflate", predictor=3, tiled=True) as dst:
        dst.write(arr, 1)
    return out_path


def _albers_grid(bbox_lonlat, res_m):
    """Snap-to-res EPSG:5070 grid covering lon/lat bbox (densified edges)."""
    from pyproj import Transformer
    from rasterio.transform import from_origin
    w, s, e, n = bbox_lonlat
    t = Transformer.from_crs("EPSG:4326", DST_CRS, always_xy=True)
    lons = np.concatenate([np.linspace(w, e, 200), np.full(200, e), np.linspace(e, w, 200), np.full(200, w)])
    lats = np.concatenate([np.full(200, s), np.linspace(s, n, 200), np.full(200, n), np.linspace(n, s, 200)])
    X, Y = t.transform(lons, lats)
    xmin = math.floor(min(X) / res_m) * res_m
    xmax = math.ceil(max(X) / res_m) * res_m
    ymin = math.floor(min(Y) / res_m) * res_m
    ymax = math.ceil(max(Y) / res_m) * res_m
    width = int(round((xmax - xmin) / res_m))
    height = int(round((ymax - ymin) / res_m))
    return from_origin(xmin, ymax, res_m, res_m), width, height


def _grid_lonlat_bounds(transform, width, height, pad_deg=0.0):
    from pyproj import Transformer
    t = Transformer.from_crs(DST_CRS, "EPSG:4326", always_xy=True)
    xs = transform.c + np.linspace(0, width, 300) * transform.a
    ys = transform.f + np.linspace(0, height, 300) * transform.e
    X = np.concatenate([xs, np.full(300, xs[-1]), xs, np.full(300, xs[0])])
    Y = np.concatenate([np.full(300, ys[0]), ys, np.full(300, ys[-1]), ys])
    lon, lat = t.transform(X, Y)
    return [min(lon) - pad_deg, min(lat) - pad_deg, max(lon) + pad_deg, max(lat) + pad_deg]


def _write_tif(path, arr, transform, crs=DST_CRS):
    import rasterio
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1], count=1,
                       dtype="float32", crs=crs, transform=transform, nodata=NODATA, compress="deflate",
                       predictor=3, tiled=True, blockxsize=512, blockysize=512, BIGTIFF="IF_SAFER") as dst:
        dst.write(arr.astype(np.float32), 1)
        dst.update_tags(units="metres", vertical_datum="NAVD88 (3DEP) / EGM96-ish (Terrarium global)")
    return path


def _reproject_into(src_path, transform, width, height, resampling="bilinear"):
    import rasterio
    from rasterio.warp import Resampling, reproject
    dst = np.full((height, width), NODATA, np.float32)
    with rasterio.open(src_path) as src:
        reproject(rasterio.band(src, 1), dst, dst_transform=transform, dst_crs=DST_CRS,
                  src_nodata=src.nodata, dst_nodata=NODATA, resampling=getattr(Resampling, resampling),
                  num_threads=4)
    return dst


def build_dem_region_270m(out_path: Path | None = None, z: int = 9) -> Path:
    """Regional DEM (land US+MX + bathymetry) from AWS Terrarium z9 (~230-280 m) -> EPSG:5070 270 m."""
    P = load_params()
    bbox = P["regions"]["search_bbox_lonlat"]
    res = float(P["regions"].get("routing_dem_res_m", 270))
    out_path = Path(out_path or DATA_PROC / "dem_region_270m.tif")
    if out_path.exists():
        return out_path
    tr, w, h = _albers_grid(bbox, res)
    pad = _grid_lonlat_bounds(tr, w, h, pad_deg=0.25)  # whole Albers rectangle, no empty corners
    mos = fetch_terrarium_mosaic(pad, z, DATA_RAW / "dem" / (f"terrarium_z{z}_" + "_".join(f"{v:.2f}" for v in pad) + ".tif"))
    arr = _reproject_into(mos, tr, w, h)
    return _write_tif(out_path, arr, tr)


# ----------------------------------------------------------------------------- 3DEP
def _export_3dep_tile(xmin, ymin, xmax, ymax, nx, ny, out, sess):
    if out.exists() and out.stat().st_size > 1000:
        return out
    p = {"bbox": f"{xmin},{ymin},{xmax},{ymax}", "bboxSR": 5070, "imageSR": 5070, "size": f"{nx},{ny}",
         "format": "tiff", "pixelType": "F32", "noDataInterpretation": "esriNoDataMatchAny",
         "interpolation": "RSP_BilinearInterpolation", "f": "image"}
    r = _get(TDEP_EXPORT, params=p, sess=sess, timeout=600)
    if not r.content[:2] in (b"II", b"MM"):
        raise RuntimeError(f"3DEP export returned non-TIFF: {r.content[:200]!r}")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part")
    tmp.write_bytes(r.content)
    tmp.rename(out)
    return out


def fetch_3dep(bbox_lonlat, res_m: float, out_path, tile_px: int = 2000, workers: int = 4,
               fill_from: Path | None = None) -> Path:
    """3DEP ImageServer exportImage in EPSG:5070 tiles at res_m -> single GeoTIFF (metres, nodata=-9999).

    Outside 3DEP coverage (ocean, Mexico) cells are nodata unless `fill_from` (any DEM) is given,
    in which case they are filled by bilinear resampling of that DEM.
    """
    import rasterio
    out_path = Path(out_path)
    if out_path.exists():
        return out_path
    tr, W, H = _albers_grid(bbox_lonlat, res_m)
    xmin, ymax = tr.c, tr.f
    tag = f"3dep_{int(res_m)}m_{'_'.join(str(v) for v in bbox_lonlat)}".replace("-", "m")
    tdir = DATA_RAW / "dem" / tag
    jobs = []
    for r0 in range(0, H, tile_px):
        for c0 in range(0, W, tile_px):
            nx, ny = min(tile_px, W - c0), min(tile_px, H - r0)
            bx0 = xmin + c0 * res_m
            by1 = ymax - r0 * res_m
            jobs.append((r0, c0, nx, ny, bx0, by1 - ny * res_m, bx0 + nx * res_m, by1))
    sess = _session()

    def run(j):
        r0, c0, nx, ny, a, b, c, d = j
        return j, _export_3dep_tile(a, b, c, d, nx, ny, tdir / f"r{r0}_c{c0}.tif", sess)

    arr = np.full((H, W), NODATA, np.float32)
    with ThreadPoolExecutor(workers) as ex:
        for k, (j, f) in enumerate(ex.map(run, jobs)):
            print(f"  3dep tile {k + 1}/{len(jobs)}", flush=True)
            r0, c0, nx, ny = j[:4]
            with rasterio.open(f) as src:
                a = src.read(1).astype(np.float32)
                nd = src.nodata
            bad = ~np.isfinite(a) | (a < -1000) | (a > 9000)
            if nd is not None:
                bad |= a == nd
            a[bad] = NODATA
            arr[r0:r0 + ny, c0:c0 + nx] = a[:ny, :nx]
    if fill_from is not None and Path(fill_from).exists():
        fill = _reproject_into(fill_from, tr, W, H)
        # 3DEP returns exactly 0.0 over open ocean; replace those (and nodata) where the fill DEM is sea floor
        m = (arr == NODATA) | ((arr == 0.0) & (fill < -1.0))
        arr[m] = fill[m]
    return _write_tif(out_path, arr, tr)


def build_dem_90m() -> Path:
    P = load_params()
    bbox = P["regions"]["hub_search_bbox_lonlat"]
    region = build_dem_region_270m()
    return fetch_3dep(bbox, float(P["regions"].get("regional_dem_res_m", 90)),
                      DATA_PROC / "dem_region_90m.tif", fill_from=region)


# ----------------------------------------------------------------------------- CLI
def build_dem_270m_valleymin(out_path: Path | None = None) -> Path:
    """Valley-preserving routing DEM: on the dem_region_270m.tif grid, each cell = MIN of the 3DEP 90 m cells
    inside it (rasterio Resampling.min); cells without 90 m data keep the 270 m value. The 270 m Terrarium DEM
    (bilinear, ~250 m native) fills narrow gorges (Grand Canyon inner gorge, Marble Canyon), which pushed least-
    cost routes out of canyons onto plateaus (fix round 1, F1-14). Used by src/routing.py for the corridor
    search; route profiles are sampled on the 90 m DEM where available."""
    import rasterio
    from rasterio.warp import Resampling, reproject
    out_path = Path(out_path or DATA_PROC / "dem_region_270m_valleymin.tif")
    with rasterio.open(DATA_PROC / "dem_region_270m.tif") as d270:
        z270 = d270.read(1).astype("float32")
        prof = d270.profile.copy()
        nd270 = d270.nodata
    with rasterio.open(DATA_PROC / "dem_region_90m.tif") as d90:
        z90 = d90.read(1).astype("float32")
        nd90 = d90.nodata
        if nd90 is not None:
            z90[z90 == nd90] = np.nan
        dst = np.full(z270.shape, np.nan, "float32")
        reproject(z90, dst, src_transform=d90.transform, src_crs=d90.crs, src_nodata=np.nan,
                  dst_transform=prof["transform"], dst_crs=prof["crs"], dst_nodata=np.nan,
                  resampling=Resampling.min)
    out = np.where(np.isfinite(dst), dst, z270)
    if nd270 is not None:
        out[z270 == nd270] = nd270
    prof.update(dtype="float32", compress="deflate")
    with rasterio.open(out_path, "w", **prof) as o:
        o.write(out.astype("float32"), 1)
    return out_path


STEPS = {"dem270": "build_dem_region_270m", "dem270valley": "build_dem_270m_valleymin", "huc8": "build_huc8_1407", "dem90": "build_dem_90m", "basins": "build_basins",
         "faults": "build_faults", "infra": "build_infrastructure", "sources": "build_sources",
         "lakes": "build_lakes", "evap": "build_evaporation"}

def main(argv=None):
    argv = argv or sys.argv[1:] or ["all"]
    g = globals()
    steps = {k: g[f] for k, f in STEPS.items() if f in g}
    names = list(steps) if argv == ["all"] else argv
    for n in names:
        t = time.time()
        print(f"[data_fetch] {n} ...", flush=True)
        print(f"[data_fetch] {n} -> {steps[n]()} ({time.time() - t:.0f}s)", flush=True)



# ============================================================================= vectors
def _arcgis_query_geojson(layer_url, where, out_fields="*", offset_deg=None, geometry=None, sess=None,
                          page=1000, cache: Path | None = None):
    """Page through an ArcGIS REST layer query -> GeoJSON FeatureCollection dict (EPSG:4326)."""
    if cache is not None and Path(cache).exists():
        return json.loads(Path(cache).read_text())
    sess = sess or _session()
    feats, off = [], 0
    while True:
        p = {"where": where, "outFields": out_fields, "outSR": 4326, "f": "geojson", "returnGeometry": "true",
             "resultOffset": off, "resultRecordCount": page}
        if offset_deg:
            p["maxAllowableOffset"] = offset_deg
        if geometry is not None:
            p.update({"geometry": ",".join(str(v) for v in geometry), "geometryType": "esriGeometryEnvelope",
                      "inSR": 4326, "spatialRel": "esriSpatialRelIntersects"})
        r = sess.post(f"{layer_url}/query", data=p, timeout=600)
        r.raise_for_status()
        d = r.json()
        if "error" in d:
            raise RuntimeError(d["error"])
        f = d.get("features", [])
        feats += f
        if len(f) < page and not d.get("exceededTransferLimit") and not d.get("properties", {}).get("exceededTransferLimit"):
            break
        if not f:
            break
        off += len(f)
    fc = {"type": "FeatureCollection", "features": feats}
    if cache is not None:
        Path(cache).parent.mkdir(parents=True, exist_ok=True)
        Path(cache).write_text(json.dumps(fc))
    return fc


HUC8_BELOW_GLEN_CANYON = ["14070007"]   # Paria: joins the Colorado at Lees Ferry, ~15 mi below Glen Canyon Dam


def build_huc8_1407():
    """WBD HUC8 polygons of subregion 1407 -> data/processed/basins_huc8_1407.geojson (props huc8, name,
    below_glen_canyon). Used by terrain.river_reach: outlets in a HUC8 that drains below Glen Canyon Dam
    cannot reach Lake Powell by river (fix round 1, F2-10)."""
    import geopandas as gpd
    fc = _arcgis_query_geojson(f"{WBD}/4", "huc8 LIKE '1407%'", out_fields="huc8,name,areasqkm",
                               offset_deg=0.001, page=50, cache=DATA_RAW / "wbd" / "wbd_huc8_1407_simpl0.001.geojson")
    g = gpd.GeoDataFrame.from_features(fc["features"], crs="EPSG:4326")
    g["geometry"] = g.geometry.make_valid()
    g["below_glen_canyon"] = g["huc8"].isin(HUC8_BELOW_GLEN_CANYON)
    out = DATA_PROC / "basins_huc8_1407.geojson"
    g.to_file(out, driver="GeoJSON")
    return out


HUC2_KEEP = ["13", "14", "15", "16", "17", "18"]   # 14/15/16/18 required; 13 Rio Grande, 17 PNW for context


def _shared_boundary(a, b, tol_deg=0.003):
    """Part of polygon a's boundary lying within tol of polygon b (robust to independent simplification)."""
    from shapely.ops import linemerge
    g = a.boundary.intersection(b.buffer(tol_deg))
    try:
        g = linemerge(g)
    except Exception:
        pass
    return g


def build_basins():
    import geopandas as gpd
    raw = DATA_RAW / "wbd"
    w = " OR ".join(f"huc2='{h}'" for h in HUC2_KEEP)
    out = {}
    for lyr, key in [(1, "huc2"), (2, "huc4")]:
        where = w if key == "huc2" else " OR ".join(f"huc4 LIKE '{h}%'" for h in HUC2_KEEP)
        fc = _arcgis_query_geojson(f"{WBD}/{lyr}", where, out_fields=f"{key},name,areasqkm,states",
                                   offset_deg=0.001, page=50, cache=raw / f"wbd_{key}_simpl0.001.geojson")
        g = gpd.GeoDataFrame.from_features(fc["features"], crs="EPSG:4326")
        g["geometry"] = g.geometry.make_valid()
        if key == "huc4":
            g["huc2"] = g["huc4"].str[:2]
        g.to_file(DATA_PROC / f"basins_{key}.geojson", driver="GeoJSON")
        out[key] = g
    h2 = out["huc2"].set_index("huc2").geometry
    cg = h2["14"].union(h2["15"])
    rows = [{"pair": "14+15/16", "name": "Colorado (14/15) - Great Basin (16) divide",
             "geometry": _shared_boundary(cg, h2["16"])}]
    gpd.GeoDataFrame(rows, crs="EPSG:4326").explode(index_parts=False).to_file(
        DATA_PROC / "divide_colorado_greatbasin.geojson", driver="GeoJSON")
    other = [{"pair": "15/18", "name": "Lower Colorado (15) - California (18) divide",
              "geometry": _shared_boundary(h2["15"], h2["18"])},
             {"pair": "16/18", "name": "Great Basin (16) - California (18) divide",
              "geometry": _shared_boundary(h2["16"], h2["18"])},
             {"pair": "14/15", "name": "Upper (14) - Lower (15) Colorado boundary",
              "geometry": _shared_boundary(h2["14"], h2["15"])}]
    gpd.GeoDataFrame(other, crs="EPSG:4326").explode(index_parts=False).to_file(
        DATA_PROC / "divide_other.geojson", driver="GeoJSON")
    return DATA_PROC / "basins_huc2.geojson"


def build_faults():
    """USGS Quaternary Fault & Fold DB (national layer) within regions.search_bbox_lonlat (US part only)."""
    import geopandas as gpd
    P = load_params()
    bbox = P["regions"]["search_bbox_lonlat"]
    fc = _arcgis_query_geojson(f"{QFAULTS}/21", "1=1",
                               out_fields="fault_name,section_name,fault_id,age,slip_rate,slip_sense,class,"
                                          "linetype,mapped_certainty,fault_url",
                               offset_deg=0.0005, geometry=bbox, page=1000,
                               cache=DATA_RAW / "qfaults" / "qfaults_search_bbox.geojson")
    g = gpd.GeoDataFrame.from_features(fc["features"], crs="EPSG:4326")
    g = g.rename(columns={"fault_name": "name"})
    g["name"] = g["name"].fillna("unnamed")
    g = g[g.geometry.notna() & ~g.geometry.is_empty]
    # keep the committed file small: merge mapped segments per fault section/attribute set, ~20 m simplify
    keys = ["name", "section_name", "fault_id", "age", "slip_rate", "slip_sense", "class"]
    g[keys] = g[keys].fillna("")
    g = g.dissolve(by=keys, as_index=False)
    g["geometry"] = g.geometry.simplify(0.0002)
    g = g[["name", "section_name", "fault_id", "slip_rate", "age", "slip_sense", "class", "geometry"]]
    g.to_file(DATA_PROC / "faults.geojson", driver="GeoJSON", COORDINATE_PRECISION=4)
    return DATA_PROC / "faults.geojson"


# ============================================================================= coastal intakes
# Hand-picked shoreline points (lon, lat) for open-ocean SWRO intakes. Coordinates hand-digitized from
# public maps (OpenStreetMap / existing plant locations); see data/SOURCES.md.
# Rule: Gulf of California sites north of 29.5 N are EXCLUDED (upper-gulf / Colorado-delta influence:
# high salinity, tidal flats, Vaquita refuge) -> Puerto Penasco (31.3N), Puerto Libertad (29.9N) not listed.
GULF_MAX_LAT = float(((load_params().get("sources") or {}).get("gulf_max_lat_deg") or {"value": 29.5})["value"])
INTAKES = [
    ("SC_OXNARD", "Oxnard / Ormond Beach, CA", -119.205, 34.130, "pacific_socal", "power-plant outfall site; Hueneme Canyon nearby"),
    ("SC_HUNTINGTON", "Huntington Beach, CA", -117.993, 33.643, "pacific_socal", "proposed Poseidon HB site (AES)"),
    ("SC_PENDLETON", "Camp Pendleton / San Onofre, CA", -117.565, 33.360, "pacific_socal", "SDCWA studied site"),
    ("SC_CARLSBAD", "Carlsbad (Encina), CA", -117.338, 33.138, "pacific_socal", "existing Claude Bud Lewis SWRO (~56 kAF/yr)"),
    ("BC_ROSARITO", "Playas de Rosarito, BC", -117.070, 32.355, "pacific_baja", "proposed Rosarito SWRO (CFE plant site)"),
    ("BC_ENSENADA", "El Sauzal / Ensenada, BC", -116.690, 31.890, "pacific_baja", "existing Ensenada SWRO (~250 L/s)"),
    ("BC_COLONET", "Punta Colonet, BC", -116.300, 30.950, "pacific_baja", "undeveloped bay; former megaport proposal"),
    ("BC_ELROSARIO", "El Rosario coast, BC", -115.830, 30.040, "pacific_baja", "far south; long overland route"),
    ("GC_KINO", "Bahia Kino, SON", -111.960, 28.820, "gulf_central", "south of 29.5N rule; near Tiburon basin"),
    ("GC_GUAYMAS", "Guaymas / Empalme, SON", -110.880, 27.900, "gulf_central", "existing small SWRO; deep Guaymas Basin offshore"),
    ("GC_TOPOLOBAMPO", "Topolobampo, SIN", -109.060, 25.580, "gulf_south", "southern gulf; long route; within search bbox"),
]


def dist_to_isobath_km(dem_path, lonlat_pts, depth_m=200.0):
    """Straight-line distance (km) from each point to nearest DEM cell deeper than depth_m.

    Also returns the depth contour point lon/lat. Uses EDT on the EPSG:5070 grid.
    """
    import rasterio
    from pyproj import Transformer
    from scipy.ndimage import distance_transform_edt
    with rasterio.open(dem_path) as d:
        a = d.read(1)
        tr = d.transform
    deep = (a != NODATA) & (a < -depth_m)
    dist, (ii, jj) = distance_transform_edt(~deep, sampling=(abs(tr.e), tr.a), return_indices=True)
    t = Transformer.from_crs("EPSG:4326", DST_CRS, always_xy=True)
    ti = Transformer.from_crs(DST_CRS, "EPSG:4326", always_xy=True)
    out = []
    for lon, lat in lonlat_pts:
        x, y = t.transform(lon, lat)
        c, r = ~tr * (x, y)
        r, c = int(r), int(c)
        rr, cc = ii[r, c], jj[r, c]
        xx, yy = tr * (cc + 0.5, rr + 0.5)
        dlon, dlat = ti.transform(xx, yy)
        out.append((math.hypot(xx - x, yy - y) / 1000.0, dlon, dlat, float(a[r, c])))
    return out


def build_sources():
    import pandas as pd
    dem = build_dem_region_270m()
    pts = [(r[2], r[3]) for r in INTAKES]
    d200 = dist_to_isobath_km(dem, pts, 200.0)
    d50 = dist_to_isobath_km(dem, pts, 50.0)
    rows = []
    for r, a, b in zip(INTAKES, d200, d50):
        if r[4].startswith("gulf") and r[3] > GULF_MAX_LAT:
            continue
        slope = 200.0 / (a[0] * 1000.0) if a[0] > 0 else float("nan")
        rows.append({"id": r[0], "name": r[1], "lon": r[2], "lat": r[3], "coast": r[4],
                     "dist_to_200m_depth_km": round(a[0], 2), "dist_to_50m_depth_km": round(b[0], 2),
                     "nearshore_slope": round(slope, 4),
                     "note": f"{r[5]}; nearest -200 m cell at ({a[1]:.3f},{a[2]:.3f}); slope = 200 m / dist (m/m); "
                             f"DEM=dem_region_270m (Terrarium z9 bathy, coarse)"})
    df = pd.DataFrame(rows)
    df.to_csv(DATA_PROC / "sources.csv", index=False)
    return DATA_PROC / "sources.csv"


# ============================================================================= infrastructure
# Hand-digitized (approximate). Points ~±1 km (from GNIS/Reclamation/OSM coordinates); lines are
# coarse vertex traces ~±5 km, for mapping/context only, NOT for hydraulic profiles.
_HD_PT = "hand-digitized point (GNIS/Reclamation/OSM coords), approx +-1 km"
_HD_LN = "hand-digitized approximate alignment, +-5 km, context only"
INFRA_POINTS = [
    ("Soldier Creek Dam (Strawberry Reservoir)", "dam", -111.052, 40.155),
    ("Strawberry Reservoir", "reservoir", -111.150, 40.170),
    ("Jordanelle Dam", "dam", -111.423, 40.601),
    ("Jordanelle Reservoir", "reservoir", -111.410, 40.620),
    ("Glen Canyon Dam", "dam", -111.4844, 36.9375),
    ("Lake Powell", "reservoir", -110.900, 37.200),
    ("Hoover Dam", "dam", -114.7377, 36.0160),
    ("Lake Mead", "reservoir", -114.400, 36.150),
    ("Navajo Dam", "dam", -107.613, 36.807),
    ("Navajo Reservoir", "reservoir", -107.450, 36.900),
    ("Flaming Gorge Dam", "dam", -109.4216, 40.9146),
    ("Flaming Gorge Reservoir", "reservoir", -109.600, 41.200),
    ("Parker Dam / Lake Havasu", "dam", -114.140, 34.296),
    ("Mark Wilmer Pumping Plant (CAP intake)", "pumping_plant", -114.130, 34.305),
    ("Whitsett Pumping Plant (CRA intake)", "pumping_plant", -114.155, 34.316),
    ("Edmonston Pumping Plant (SWP)", "pumping_plant", -118.822, 34.943),
    ("Utah Lake", "lake", -111.800, 40.220),
    ("Great Salt Lake", "terminal_lake", -112.550, 41.100),
    ("Sevier Lake", "terminal_lake", -113.150, 38.900),
    ("Carson Sink", "terminal_lake", -118.400, 39.800),
    ("Humboldt Sink", "terminal_lake", -118.620, 39.980),
    ("Pyramid Lake", "terminal_lake", -119.570, 40.000),
    ("Walker Lake", "terminal_lake", -118.710, 38.700),
    ("Salton Sea", "terminal_lake", -115.830, 33.300),
]
INFRA_LINES = [
    ("Strawberry Tunnel (1912, Strawberry Valley Project)", "tunnel",
     [(-111.170, 40.110), (-111.230, 40.087)]),
    ("Syar Tunnel (CUP Bonneville Unit, 1996)", "tunnel",
     [(-111.170, 40.140), (-111.240, 40.110)]),
    ("Diamond Fork System (CUP)", "pipeline",
     [(-111.240, 40.110), (-111.300, 40.090), (-111.355, 40.084), (-111.500, 40.080)]),
    ("Central Arizona Project canal (approx)", "canal",
     [(-114.130, 34.305), (-113.900, 34.000), (-113.600, 33.900), (-113.200, 33.800), (-112.700, 33.780),
      (-112.300, 33.750), (-111.950, 33.680), (-111.700, 33.400), (-111.550, 33.050), (-111.500, 32.700),
      (-111.300, 32.400), (-111.100, 32.200), (-111.060, 32.030)]),
    ("Colorado River Aqueduct (approx)", "aqueduct",
     [(-114.155, 34.316), (-114.600, 34.200), (-115.130, 34.130), (-115.480, 33.850), (-115.700, 33.750),
      (-116.000, 33.800), (-116.500, 33.900), (-116.950, 33.850), (-117.200, 33.880), (-117.450, 33.850)]),
    ("California Aqueduct (SWP, approx)", "aqueduct",
     [(-121.560, 37.800), (-121.300, 37.500), (-121.070, 37.060), (-120.600, 36.600), (-119.950, 36.000),
      (-119.500, 35.500), (-118.822, 34.943), (-118.650, 34.830), (-118.200, 34.600), (-117.600, 34.450),
      (-117.320, 34.290), (-117.170, 33.860)]),
    ("California Aqueduct West Branch (approx)", "aqueduct",
     [(-118.650, 34.830), (-118.700, 34.700), (-118.600, 34.530)]),
]


def build_infrastructure():
    import geopandas as gpd
    from shapely.geometry import LineString, Point
    rows = [{"name": n, "kind": k, "source": _HD_PT, "geometry": Point(x, y)} for n, k, x, y in INFRA_POINTS]
    rows += [{"name": n, "kind": k, "source": _HD_LN, "geometry": LineString(c)} for n, k, c in INFRA_LINES]
    g = gpd.GeoDataFrame(rows, crs="EPSG:4326")
    g.to_file(DATA_PROC / "infrastructure.geojson", driver="GeoJSON")
    return DATA_PROC / "infrastructure.geojson"


# ============================================================================= lakes
GSL_EAV = {  # USGS ScienceBase 6467b42fd34ec11ae4a8afb1 (doi:10.5066/P9DGG75W), 2023 release, NAVD88
    "total": "__disk__29%2Fb3%2F3f%2F29b33f2ff7754049236086f3074735e37ff7b38c",
    "south_arm": "__disk__c3%2F9c%2Fad%2Fc39cadd0462677d0dc1bb86785abae1784815b93",
    "north_arm": "__disk__93%2F42%2Ff5%2F9342f575c38f3f2d1d7c6fbdbc8263132d8b2ecd",
}
SB_FILE = "https://www.sciencebase.gov/catalog/file/get/6467b42fd34ec11ae4a8afb1?f={}"
OGC_DAILY = "https://api.waterdata.usgs.gov/ogcapi/v0/collections/daily/items"
NGVD29_TO_NAVD88_FT_GSL = 3.48  # from the GSL EAV table itself (elev_ft_NAVD88 - elev_ft_NGVD29)

# Playa sinks: area/volume from DEM hypsometry (no published curve found). seed = lowest playa point (approx).
DEM_SINKS = {
    "Sevier Lake (DEM)": (-113.15, 38.90),
    "Carson Sink (DEM)": (-118.40, 39.80),
    "Humboldt Sink (DEM)": (-118.62, 39.98),
}


def fetch_gsl_eav(part="total"):
    import pandas as pd
    p = DATA_RAW / "gsl" / f"{part}.csv"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_get(SB_FILE.format(GSL_EAV[part])).content)
    return pd.read_csv(p)


def fetch_usgs_daily_latest(site="10010000", param="62614"):
    """Latest daily value from USGS Water Data OGC API. Returns (date, value) or (None, nan)."""
    try:
        r = _get(OGC_DAILY, params={"monitoring_location_id": f"USGS-{site}", "parameter_code": param,
                                    "limit": 1, "f": "json", "sortby": "-time"}, timeout=60, retries=2)
        p = r.json()["features"][0]["properties"]
        return p["time"], float(p["value"])
    except Exception:
        return None, float("nan")


def dem_sink_curve(dem_path, seed_lonlat, rise_ft=np.arange(0, 62, 2), window_km=120):
    """Area (acres) / volume (AF) vs water-surface elev for the depression connected to seed.

    Flood-fills from the min cell within 3 km of seed at each level. Returns list of (elev_ft, acres, af).
    """
    import rasterio
    from pyproj import Transformer
    from rasterio.windows import from_bounds
    from scipy import ndimage
    from src.config import ACRE_M2, AF_M3
    x, y = Transformer.from_crs("EPSG:4326", DST_CRS, always_xy=True).transform(*seed_lonlat)
    h = window_km * 1000
    with rasterio.open(dem_path) as d:
        win = from_bounds(x - h, y - h, x + h, y + h, d.transform)
        a = d.read(1, window=win, boundless=True, fill_value=NODATA).astype(np.float64)
        tr = d.window_transform(win)
    a[a == NODATA] = np.nan
    cell = abs(tr.a * tr.e)
    c, r = ~tr * (x, y)
    r, c = int(r), int(c)
    k = int(3000 / abs(tr.a))
    sub = a[r - k:r + k + 1, c - k:c + k + 1]
    rr, cc = np.unravel_index(np.nanargmin(sub), sub.shape)
    r0, c0 = r - k + rr, c - k + cc
    z0 = a[r0, c0]
    out = []
    for dz in rise_ft:
        wse = z0 + dz * FT
        lab, _ = ndimage.label(np.nan_to_num(a, nan=1e9) <= wse)
        m = lab == lab[r0, c0]
        depth = np.where(m, wse - a, 0.0)
        out.append((wse / FT, m.sum() * cell / ACRE_M2, np.nansum(depth) * cell / AF_M3))
    return out


def build_lakes():
    import pandas as pd
    rows = []
    src_gsl = ("USGS ScienceBase doi:10.5066/P9DGG75W GSL Elevation-Area-Volume Tables (2023), {part}; "
               "elev_ft NAVD88 (gage NGVD29 = NAVD88 - 3.48 ft)")
    for part, name in [("total", "Great Salt Lake (total)"), ("south_arm", "Great Salt Lake south arm"),
                       ("north_arm", "Great Salt Lake north arm")]:
        d = fetch_gsl_eav(part)
        d = d[(d.elev_ft_NAVD88 >= 4175) & (d.elev_ft_NAVD88 <= 4215)]
        d = d[np.isclose((d.elev_ft_NAVD88 * 2) % 1, 0, atol=1e-6) | np.isclose((d.elev_ft_NAVD88 * 2) % 1, 1, atol=1e-6)]
        for _, r in d.iterrows():
            rows.append({"lake": name, "elev_ft": round(r.elev_ft_NAVD88, 2), "area_acres": round(r.area_acre),
                         "volume_af": round(r.volume_acreft), "source": src_gsl.format(part=part)})
    dem = DATA_PROC / "dem_region_90m.tif"
    if not dem.exists():
        dem = build_dem_region_270m()
    for name, seed in DEM_SINKS.items():
        for e, a, v in dem_sink_curve(dem, seed):
            rows.append({"lake": name, "elev_ft": round(e, 1), "area_acres": round(a), "volume_af": round(v),
                         "source": f"computed from {dem.name} hypsometry (flood fill from playa low point); "
                                   f"playa surface, no bathymetry; vertical accuracy ~+-3 ft"})
    pd.DataFrame(rows).to_csv(DATA_PROC / "lakes.csv", index=False)
    # current status
    st = []
    for site, arm in [("10010000", "south"), ("10010100", "north")]:
        t, v = fetch_usgs_daily_latest(site)
        st.append({"item": f"gsl_{arm}_arm_elev_ft_ngvd29", "value": v, "units": "ft NGVD29", "date": t,
                   "source": f"USGS {site} daily mean (param 62614), api.waterdata.usgs.gov, provisional"})
        st.append({"item": f"gsl_{arm}_arm_elev_ft_navd88", "value": round(v + NGVD29_TO_NAVD88_FT_GSL, 2),
                   "units": "ft NAVD88", "date": t, "source": "above + 3.48 ft (USGS EAV table datum offset)"})
    st += [
        {"item": "gsl_south_arm_salinity_g_l", "value": 140, "units": "g/L", "date": "2025-2026",
         "source": "~12.5 wt% (Univ. of Utah / Utah DNR GSL Salinity Advisory reports 2025-26) x brine density "
                   "~1.10 kg/L -> ~140 g/L; APPROX"},
        {"item": "gsl_north_arm_salinity_g_l", "value": 330, "units": "g/L", "date": "2025-2026",
         "source": "north arm at/near halite saturation ~26-27 wt%, ~330 g/L (UGS; Univ. of Utah); APPROX"},
        {"item": "seawater_salinity_g_l", "value": 35, "units": "g/L", "date": "", "source": "params.yaml lakes.seawater_tds_mg_l"},
    ]
    pd.DataFrame(st).to_csv(DATA_PROC / "gsl_status.csv", index=False)
    return DATA_PROC / "lakes.csv"


# ============================================================================= evaporation
# gross = free-water / open-water evaporation (ft/yr); precip = local normal (ft/yr). net = gross - precip.
# Values marked APPROX are read from published maps/tables from memory of the cited work and must be verified.
EVAP_SITES = [
    ("Lake Mead", -114.40, 36.15, 6.22, 0.35,
     "USGS OFR 2021-1022 (Moreo/Swancar et al.) EC 2010-2019 mean 1,896 mm/yr; precip Las Vegas NOAA 1991-2020 normal ~4.2 in"),
    ("Lake Powell", -110.90, 37.20, 3.9, 0.53,
     "~1.2 m/yr per Clayton 2004 as cited in NOAA repository paper 26545; Reclamation ENV-2023-007 (2018-21 EC) "
     "NOT retrieved (download failed) - LOW CONFIDENCE; precip Page AZ ~6.3 in"),
    ("Great Salt Lake", -112.55, 41.10, 3.5, 0.9,
     "~40-42 in/yr brine evaporation (UGS/Utah DNR range 36-50 in; ~70% of fresh at <=4196 ft per Utah DNR); "
     "fresh-water equivalent ~4.2 ft; precip on lake ~11 in APPROX"),
    ("Great Salt Lake (fresh-water equivalent)", -112.55, 41.10, 4.2, 0.9,
     "NWS TR-33 (Farnsworth et al. 1982) map 3 FWS ~50 in, APPROX; use for a fresh/brackish hub lake in GSL basin"),
    ("Walker Lake", -118.71, 38.70, 4.1, 0.42,
     "USGS FS 115-95 water budget 4.1 ft/yr (SIR 2009-5079 EC 2005-07 measured higher, ~161 kAF/yr); precip Hawthorne ~5 in"),
    ("Pyramid Lake", -119.57, 40.00, 4.1, 0.6,
     "NWS TR-33 map ~49 in, APPROX; precip ~7 in APPROX"),
    ("Carson Sink", -118.40, 39.80, 4.6, 0.44,
     "NWS TR-33 map ~55 in FWS, APPROX; precip Fallon NOAA normal ~5.3 in"),
    ("Humboldt Sink", -118.62, 39.98, 4.5, 0.47,
     "NWS TR-33 map ~54 in FWS, APPROX; precip Lovelock ~5.6 in"),
    ("Sevier Lake", -113.15, 38.90, 4.5, 0.7,
     "NWS TR-33 map ~54 in FWS, APPROX; precip Delta UT ~8.5 in"),
    ("Salton Sea", -115.83, 33.30, 5.8, 0.22,
     "Reclamation/IID Salton Sea water budget ~5.8 ft/yr, APPROX; precip Brawley ~2.7 in"),
    ("Central Nevada playa (generic)", -116.50, 39.50, 4.5, 0.6,
     "NWS TR-33 map 50-60 in band across central NV, APPROX"),
]


def build_evaporation():
    import pandas as pd
    df = pd.DataFrame(EVAP_SITES, columns=["site", "lon", "lat", "gross_evap_ft_yr", "precip_ft_yr", "source"])
    df["net_ft_yr"] = (df.gross_evap_ft_yr - df.precip_ft_yr).round(2)
    df = df[["site", "lon", "lat", "gross_evap_ft_yr", "precip_ft_yr", "net_ft_yr", "source"]]
    df.to_csv(DATA_PROC / "evaporation.csv", index=False)
    return DATA_PROC / "evaporation.csv"


if __name__ == "__main__":
    main()
