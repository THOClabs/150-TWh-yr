"""routing — least-cost conveyance corridors (Agent C, part 2).

Contract: INTERFACES.md.
  cost_surface(dem_path, ...)               -> (cost ndarray, affine transform)
  least_cost_route(start_lonlat, end_lonlat, dem_path, ...) -> DataFrame
        columns chainage_mi, lon, lat, ground_ft, tunnel (0/1), sampled every ~0.5 mi
  route_all(sources, hubs, destinations)    -> DataFrame (routes_summary schema + extras)

Method (coefficients: notes/C_NOTES.md "Proposed params.yaml changes"; read from
params.yaml `routing:` if present, else the defaults in ROUTING_DEFAULTS):
  * Grid: dem_region_270m.tif block-MIN-pooled by `coarsen` (default 4 -> 1,080 m) for the MCP
    search; the route profile is then re-sampled bilinearly on the full 270 m DEM.
  * Cell cost  = cell_m * (1 + a_slope * slope[m/m] + b_elev_per_ft * max(0, z - z_ref_ft)),
    z_ref_ft = max(start, end) water surface of the leg (the hub level for hub legs): ground
    above the leg's highest water surface forces wasted lift or a tunnel.
  * Ocean (elev < 0 m and connected to the raster edge) is impassable except within
    `intake_radius_km` of an endpoint.  Inland below-sea-level basins (Salton, Death Valley)
    are land.
  * skimage.graph.MCP_Geometric (8-connected); one search per hub / destination serves all
    legs that share it (the geometric cost is symmetric).
  * Tunnel post-processing on the profile: smooth envelope = grey-scale opening of ground with a
    window of `tunnel_window_mi`; runs where ground - envelope > `tunnel_min_hump_ft` are
    candidate tunnels; flagged tunnel=1 when the annualised tunnel cost is lower than the
    annualised cost of pumping over the hump (pump energy - turbine recovery on the far side +
    pump/turbine $/MW), at the design flow and power price.
"""
from __future__ import annotations

import math
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from src import hydraulics as hyd
from src.config import CFS_PER_MAFYR, DATA_PROC, FT, MI, load_params, val

DEM270 = DATA_PROC / "dem_region_270m.tif"
DEM270_VALLEY = DATA_PROC / "dem_region_270m_valleymin.tif"   # 270 m grid, min of 90 m cells (data_fetch)
DEM90 = DATA_PROC / "dem_region_90m.tif"
ROUTES_DIR = DATA_PROC / "routes"
SUMMARY_CSV = DATA_PROC / "routes_summary.csv"

ROUTING_DEFAULTS = {
    "coarsen": 4,                 # 270 m -> 1,080 m search grid (speed; algorithm knob)
    "a_slope": 20.0,              # cost multiplier per unit slope (m/m): 5 % grade doubles cost
    "b_elev_per_ft": 0.003,       # cost multiplier per ft of ground above z_ref (1,000 ft -> x4)
    "intake_radius_km": 10.0,     # ocean cells passable this close to an endpoint
    "step_mi": 0.5,               # profile sampling
    "profile_min_filter_cells": 3,  # profile ground = cross-track min over +/-(k//2) 270 m cells
    "refine_buffer_km": 4.0,      # corridor half-width for the 270 m path refinement
    "descend_relief_window_km": 10.0,  # descending legs: ground above the local floor in this window is penalised
    "tunnel_window_mi": 20.0,     # max width of a ridge treated as a tunnel candidate
    "tunnel_min_hump_ft": 100.0,  # min ridge height above envelope to consider a tunnel
    "river_loss_fraction": 0.0,   # PLACEHOLDER natural-channel loss (not modelled)
    "power_usd_kwh": 0.03,        # mid case for sizing
}


def _rp(key):
    r = (load_params().get("routing") or {})
    return float(val(r[key])) if key in r else ROUTING_DEFAULTS[key]


# --------------------------------------------------------------------------------------
# DEM / grid helpers
# --------------------------------------------------------------------------------------
@lru_cache(maxsize=4)
def _dem_full(dem_path: str):
    import rasterio
    with rasterio.open(dem_path) as ds:
        z = ds.read(1).astype(np.float32)
        nd = ds.nodata
        tr = ds.transform
    if nd is not None:
        z[z == nd] = np.nan
    return z, tr


@lru_cache(maxsize=8)
def _dem_coarse(dem_path: str, coarsen: int):
    """Block-MIN DEM (m; keeps narrow valley floors visible), transform, ocean mask (elev<0 connected to raster edge)."""
    from affine import Affine
    from scipy import ndimage as ndi
    z, tr = _dem_full(dem_path)
    f = int(coarsen)
    if f > 1:
        H, W = z.shape[0] // f * f, z.shape[1] // f * f
        zc = np.nanmin(z[:H, :W].reshape(H // f, f, W // f, f), axis=(1, 3))   # min-pool keeps canyon floors
        trc = tr * Affine.scale(f)
    else:
        zc, trc = z.astype(np.float64), tr
    lab, _ = ndi.label(np.nan_to_num(zc, nan=-1.0) < 0.0)
    edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    edge = edge[edge > 0]
    ocean = np.isin(lab, edge)
    return zc.astype(np.float64), trc, ocean


@lru_cache(maxsize=2)
def _ocean_full(dem_path: str):
    """Ocean mask on the full 270 m grid (elev < 0 m connected to the raster edge)."""
    from scipy import ndimage as ndi
    z, _ = _dem_full(dem_path)
    lab, _ = ndi.label(np.nan_to_num(z, nan=-1.0) < 0.0)
    edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    return np.isin(lab, edge[edge > 0])


def _search_dem(dem_path) -> str:
    """DEM for the least-cost search: the valley-preserving 270 m grid (min of 3DEP 90 m cells; keeps
    narrow gorges open, F1-14) when routing on the default 270 m DEM and it has been built."""
    if Path(dem_path) == DEM270 and DEM270_VALLEY.exists():
        return str(DEM270_VALLEY)
    return str(dem_path)


@lru_cache(maxsize=1)
def _dem90_full():
    if not DEM90.exists():
        return None
    return _dem_full(str(DEM90))


def ground_m_profile(x, y, dem_path=DEM270):
    """Ground [m] for route profiles: bilinear 3DEP 90 m where available, else the 270 m DEM."""
    z, tr = _dem_filled(str(dem_path))
    g = _bilinear(z, tr, x, y)
    if Path(dem_path) == DEM270 and _dem90_full() is not None:
        z9, t9 = _dem90_full()
        c, r = (~t9) @ (np.atleast_1d(np.asarray(x, float)), np.atleast_1d(np.asarray(y, float)))
        inside = (r >= 1) & (r < z9.shape[0] - 1) & (c >= 1) & (c < z9.shape[1] - 1)
        if inside.any():
            g9 = _bilinear(z9, t9, np.asarray(x, float)[inside] if np.ndim(x) else x,
                           np.asarray(y, float)[inside] if np.ndim(y) else y)
            ok = np.isfinite(g9)
            gi = g[inside]
            gi[ok] = g9[ok]
            g[inside] = gi
    return g


_TF = {}


def _tf(src, dst):
    from pyproj import Transformer
    k = (src, dst)
    if k not in _TF:
        _TF[k] = Transformer.from_crs(src, dst, always_xy=True)
    return _TF[k]


def to_xy(lon, lat):
    return _tf("EPSG:4326", "EPSG:5070").transform(lon, lat)


def to_lonlat(x, y):
    return _tf("EPSG:5070", "EPSG:4326").transform(x, y)


def _rc(tr, x, y):
    c, r = ~tr @ (x, y)
    return int(math.floor(r)), int(math.floor(c))


def _bilinear(z, tr, x, y):
    from scipy.ndimage import map_coordinates
    inv = ~tr
    c, r = inv @ (np.atleast_1d(np.asarray(x, float)), np.atleast_1d(np.asarray(y, float)))
    return map_coordinates(z, [r - 0.5, c - 0.5], order=1, mode="nearest")


@lru_cache(maxsize=4)
def _dem_filled(dem_path: str):
    z, tr = _dem_full(dem_path)
    return np.nan_to_num(z, nan=0.0), tr


@lru_cache(maxsize=4)
def _dem_profile(dem_path: str, k: int):
    """DEM used for route profiles: k x k minimum filter of the 270 m DEM, i.e. the lowest
    ground within +/- (k//2) cells of the path (alignment may shift ~+/-270 m to the valley
    floor / saddle). k = routing.profile_min_filter_cells."""
    from scipy.ndimage import minimum_filter
    z, tr = _dem_filled(dem_path)
    return (minimum_filter(z, size=k) if k > 1 else z), tr


def ground_ft_at(x, y, dem_path=DEM270):
    """Bilinear ground elevation [ft] at EPSG:5070 x, y (array; scalars -> 1-element array)."""
    z, tr = _dem_filled(str(dem_path))
    return _bilinear(z, tr, x, y) / FT


# --------------------------------------------------------------------------------------
# cost surface
# --------------------------------------------------------------------------------------
def cost_surface_from_array(z_m, cell_m, z_ref_ft=None, ocean=None, a_slope=None, b_elev=None,
                            passable_rc=None, passable_radius_cells=0, grade_ft=None):
    """Cost per cell [m-equivalent per cell step] from an elevation array (metres).

    grade_ft = (T, tol_up, band[, relief_cells]): T = target hydraulic grade per cell [ft]; ground above
    T + tol_up or below T - band is penalised by b per ft (replaces the z_ref term). relief_cells > 1
    (descending legs): ground above the lowest ground within a relief_cells x relief_cells window is also
    penalised by b per ft. A conduit that has descended into a valley and climbs back over a ridge must pump
    that climb (the pressure was turbined away on the way down), so a descending alignment should keep to
    the valley floors (fix round 2, F1-14: Lake Mead canyon reach and Black Canyon vs the Black Mountains).
    """
    a = _rp("a_slope") if a_slope is None else a_slope
    b = _rp("b_elev_per_ft") if b_elev is None else b_elev
    z = np.asarray(z_m, float)
    # slope on the 3x3 local-minimum surface: a conduit follows the floor of a narrow canyon, whose
    # cells otherwise inherit the wall gradient and look steeper than the plateau (fix round 1, F1-14)
    from scipy.ndimage import minimum_filter
    zs = minimum_filter(np.nan_to_num(z, nan=np.nanmax(z) if np.isfinite(z).any() else 0.0), size=3) \
        if z.ndim == 2 and min(z.shape) >= 3 else z
    gy, gx = np.gradient(zs, cell_m)
    slope = np.hypot(gx, gy)
    mult = 1.0 + a * slope
    if grade_ft is not None:
        T, tol_up, band = grade_ft[:3]
        zf = z / FT
        mult += b * (np.maximum(0.0, zf - (T + tol_up)) + np.maximum(0.0, (T - band) - zf))
        rc = int(grade_ft[3]) if len(grade_ft) > 3 and grade_ft[3] else 0
        if rc > 1 and z.ndim == 2:
            zr = np.nan_to_num(z, nan=np.nanmax(z) if np.isfinite(z).any() else 0.0)
            mult += b * np.maximum(0.0, (zr - minimum_filter(zr, size=rc)) / FT)
    elif z_ref_ft is not None:
        mult += b * np.maximum(0.0, z / FT - z_ref_ft)
    cost = cell_m * mult
    if ocean is not None:
        cost = np.where(ocean, np.inf, cost)
        for (r, c) in passable_rc or []:
            R = int(passable_radius_cells)
            r0, r1 = max(r - R, 0), min(r + R + 1, z.shape[0])
            c0, c1 = max(c - R, 0), min(c + R + 1, z.shape[1])
            yy, xx = np.ogrid[r0:r1, c0:c1]
            m = (yy - r) ** 2 + (xx - c) ** 2 <= R * R
            blk = cost[r0:r1, c0:c1]
            blk[m & ~np.isfinite(blk)] = cell_m
    cost[~np.isfinite(z)] = np.inf
    return cost


def _relief_cells(cell_m: float) -> int:
    """Window [cells, odd] for the descending-leg relief penalty: routing.descend_relief_window_km / cell."""
    n = int(round(_rp("descend_relief_window_km") * 1000.0 / float(cell_m)))
    return n + 1 - n % 2 if n > 1 else 0


def grade_target(shape, tr, start_xy, start_head_ft, end_xy, end_head_ft):
    """Target hydraulic grade [ft] per cell: linear in d_start / (d_start + d_end)."""
    H, W = shape
    cx = tr.c + tr.a * (np.arange(W) + 0.5)
    cy = tr.f + tr.e * (np.arange(H) + 0.5)
    ds = np.hypot(cx[None, :] - start_xy[0], cy[:, None] - start_xy[1])
    de = np.hypot(cx[None, :] - end_xy[0], cy[:, None] - end_xy[1])
    w = ds / np.maximum(ds + de, 1.0)
    return start_head_ft + (end_head_ft - start_head_ft) * w


def cost_surface(dem_path=DEM270, z_ref_ft=None, coarsen=None, passable_lonlat=(), a_slope=None,
                 b_elev=None, start_lonlat=None, start_head_ft=None, end_lonlat=None,
                 end_head_ft=None, relief=True):
    """(cost ndarray, transform) on the coarse search grid. See module doc for the formula.

    If start/end lon-lat and heads are all given, the elevation term uses the grade corridor
    (see module doc) instead of the flat z_ref_ft.
    """
    f = int(_rp("coarsen") if coarsen is None else coarsen)
    zc, trc, ocean = _dem_coarse(_search_dem(dem_path), f)
    cell = float(trc.a)
    prc = [_rc(trc, *to_xy(lo, la)) for lo, la in passable_lonlat]
    R = int(round(_rp("intake_radius_km") * 1000.0 / cell))
    grade = None
    if None not in (start_lonlat, start_head_ft, end_lonlat, end_head_ft):
        T = grade_target(zc.shape, trc, to_xy(*start_lonlat), start_head_ft, to_xy(*end_lonlat),
                         end_head_ft)
        asc = end_head_ft > start_head_ft
        hp = load_params().get("hydraulics", {})
        tol_up = float(val(hp.get("station_max_lift_ft", 650))) if asc else 0.0
        # descending legs: ground far below the grade line is handled by turbines / pressure breaks, so only
        # ground ABOVE the falling grade line is penalised (fix round 1, F1-14); ascending legs keep the band
        band = float(val(hp.get("max_working_pressure_head_ft", 760))) if asc else 1.0e6
        grade = (T, tol_up, band, 0 if (asc or not relief) else _relief_cells(cell))
    return cost_surface_from_array(zc, cell, z_ref_ft, ocean, a_slope, b_elev, prc, R, grade), trc


# --------------------------------------------------------------------------------------
# paths and profiles
# --------------------------------------------------------------------------------------
def _mcp_paths(cost, start_rc, ends_rc):
    from skimage.graph import MCP_Geometric
    m = MCP_Geometric(cost, fully_connected=True)
    acc, _ = m.find_costs([start_rc], ends=list(ends_rc), find_all_ends=True)
    out = []
    for e in ends_rc:
        out.append(None if not np.isfinite(acc[e]) else np.array(m.traceback(e)))
    return out


def _polyline(path_rc, tr, start_xy, end_xy):
    """Cell path -> xy vertices (cell centres) with exact endpoints."""
    rc = np.asarray(path_rc, float)
    xs, ys = tr @ (rc[:, 1] + 0.5, rc[:, 0] + 0.5)
    pts = np.column_stack([xs, ys])
    if len(pts) > 2:
        return np.vstack([start_xy, pts[1:-1], end_xy])
    return np.vstack([start_xy, end_xy])


def refine_path(coarse_rc, tr_coarse, start_xy, end_xy, dem_path=DEM270, z_ref_ft=None, grade=None,
                buffer_km=None, passable_xy=(), relief=True):
    """Re-run the least-cost search on the full 270 m DEM inside a corridor of +/-buffer_km around the
    coarse (1,080 m) path, so the alignment follows narrow canyon floors / real saddles that the coarse
    polyline cuts across (fix round 1, F1-14). Same cost function as the coarse search.

    grade: None or (start_head_ft, end_head_ft) for the grade-corridor penalty. Returns xy vertices
    (exact endpoints) or None if the corridor search fails."""
    from affine import Affine
    from scipy import ndimage as ndi
    from skimage.draw import line as draw_line
    z, tr = _dem_full(_search_dem(dem_path))
    ocean = _ocean_full(_search_dem(dem_path))
    B = (_rp("refine_buffer_km") if buffer_km is None else buffer_km) * 1000.0
    cell = float(tr.a)
    pl = _polyline(coarse_rc, tr_coarse, start_xy, end_xy)
    inv = ~tr
    cc, rr = inv @ (pl[:, 0], pl[:, 1])
    rr, cc = np.floor(rr).astype(int), np.floor(cc).astype(int)
    m = int(math.ceil(B / cell)) + 2
    r0, r1 = max(rr.min() - m, 0), min(rr.max() + m + 1, z.shape[0])
    c0, c1 = max(cc.min() - m, 0), min(cc.max() + m + 1, z.shape[1])
    zc = z[r0:r1, c0:c1].astype(np.float64)
    trc = tr @ Affine.translation(c0, r0)
    track = np.zeros(zc.shape, bool)
    for i in range(len(rr) - 1):
        a, b = draw_line(rr[i] - r0, cc[i] - c0, rr[i + 1] - r0, cc[i + 1] - c0)
        ok = (a >= 0) & (a < zc.shape[0]) & (b >= 0) & (b < zc.shape[1])
        track[a[ok], b[ok]] = True
    near = ndi.distance_transform_edt(~track) * cell <= B
    s_rc = (int(rr[0] - r0), int(cc[0] - c0))
    e_rc = (int(rr[-1] - r0), int(cc[-1] - c0))
    prc = [s_rc, e_rc] + [(int(r - r0), int(c - c0)) for r, c in
                          (_rc(tr, x, y) for x, y in passable_xy)]
    R = int(round(_rp("intake_radius_km") * 1000.0 / cell))
    g = None
    if grade is not None:
        T = grade_target(zc.shape, trc, start_xy, grade[0], end_xy, grade[1])
        hp = load_params().get("hydraulics", {})
        asc = grade[1] > grade[0]
        tol_up = float(val(hp.get("station_max_lift_ft", 650))) if asc else 0.0
        g = (T, tol_up, float(val(hp.get("max_working_pressure_head_ft", 760))) if asc else 1.0e6,
             0 if (asc or not relief) else _relief_cells(cell))
    cost = cost_surface_from_array(zc, cell, None if g is not None else z_ref_ft, ocean[r0:r1, c0:c1],
                                   None, None, prc, R, g)
    cost = np.where(near, cost, np.inf)
    for p in (s_rc, e_rc):
        if not (0 <= p[0] < zc.shape[0] and 0 <= p[1] < zc.shape[1]):
            return None
        cost[p] = cell if not np.isfinite(cost[p]) else cost[p]
    path = _mcp_paths(cost, s_rc, [e_rc])[0]
    if path is None:
        return None
    from shapely.geometry import LineString
    pl = _polyline(path, trc, start_xy, end_xy)
    return np.asarray(LineString(pl).simplify(0.5 * cell, preserve_topology=False).coords)


def cross_track_min(pts, sampler, cell_m, half_cells, smooth=2):
    """Ground [m] at each vertex = min of the bilinear DEM over offsets of +/-half_cells cells
    PERPENDICULAR to the local path direction (alignment may shift sideways, e.g. to a saddle on a
    ridge or to a canyon floor, but not along the path; F2-18). half_cells = 0 -> ground on the path."""
    pts = np.asarray(pts, float)
    g0 = sampler(pts[:, 0], pts[:, 1])
    if half_cells <= 0 or len(pts) < 2:
        return g0
    n = len(pts)
    i = np.arange(n)
    d = pts[np.minimum(i + smooth, n - 1)] - pts[np.maximum(i - smooth, 0)]
    L = np.hypot(d[:, 0], d[:, 1])
    L[L == 0] = 1.0
    nx, ny = -d[:, 1] / L, d[:, 0] / L
    out = g0.copy()
    for o in np.arange(-half_cells, half_cells + 1e-9, 1.0 / 6.0):   # 45 m steps for 270 m cells
        if abs(o) < 1e-9:
            continue
        out = np.minimum(out, sampler(pts[:, 0] + o * cell_m * nx, pts[:, 1] + o * cell_m * ny))
    return out


def _profile_pts(pts, step_mi, sampler, cell_m, half_cells, dens_m=45.0):
    """Vertices -> samples every step_mi. The path is densified to dens_m; ground there = cross-track min
    (+/- half_cells x cell_m, perpendicular only). Ground at a sample = MAX of that over the path within
    +/- step/2 (no summit is skipped between samples; F2-18). Returns chain_mi, x, y, ground_ft."""
    from shapely.geometry import LineString
    pts = np.asarray(pts, float)
    seg = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
    pts = pts[np.concatenate([[True], seg > 0])]
    if len(pts) < 2:
        return np.zeros(1), pts[:, 0], pts[:, 1], sampler(pts[:, 0], pts[:, 1]) / FT
    line = LineString(pts)
    L = line.length
    nd = max(2, int(math.ceil(L / dens_m)) + 1)
    dd = np.linspace(0.0, L, nd)
    dp = np.array([line.interpolate(v).coords[0] for v in dd])
    sm = max(1, int(round(2 * cell_m / (L / (nd - 1)))))     # direction from +/- 2 cells along the path
    gd = cross_track_min(dp, sampler, cell_m, half_cells, smooth=sm)
    n = max(1, int(math.ceil(L / (step_mi * MI))))
    d = np.linspace(0.0, L, n + 1)
    p = np.array([line.interpolate(v).coords[0] for v in d])
    h = 0.5 * (d[1] - d[0])
    lo = np.searchsorted(dd, d - h, side="left")
    hi = np.searchsorted(dd, d + h, side="right")
    g = np.array([gd[a:max(b, a + 1)].max() if a < len(gd) else gd[-1] for a, b in zip(lo, hi)])
    return d / MI, p[:, 0], p[:, 1], g / FT


def _profile(path_rc, tr, start_xy, end_xy, step_mi, z_full, tr_full, half_cells=None):
    """Cell path (on grid tr) -> samples every step_mi on (z_full, tr_full) (see _profile_pts)."""
    hc = int(_rp("profile_min_filter_cells")) // 2 if half_cells is None else half_cells
    return _profile_pts(_polyline(path_rc, tr, start_xy, end_xy), step_mi,
                        lambda x, y: _bilinear(z_full, tr_full, x, y), abs(float(tr_full.a)), hc)


def _route_df(chain, x, y, g, tunnel=None):
    lon, lat = to_lonlat(x, y)
    return pd.DataFrame({"chainage_mi": np.round(chain, 4), "lon": np.round(lon, 6),
                         "lat": np.round(lat, 6), "ground_ft": np.round(g, 1),
                         "tunnel": (np.zeros(len(chain), int) if tunnel is None
                                    else np.asarray(tunnel).astype(int))})


# --------------------------------------------------------------------------------------
# tunnel flagging
# --------------------------------------------------------------------------------------
def _econ():
    P = load_params()
    c, hp = P.get("costs", {}), P.get("hydraulics", {})
    soft = float(val(c.get("soft_cost_adder", 0.4)))
    crf = hyd._crf(float(val(c.get("discount_rate", 0.05))), float(val(c.get("life_years", 50))))
    om = float(val(c.get("om_fraction_capex_conveyance", 0.01)))
    return {"ann": (1 + soft) * (crf + om), "soft": soft,
            "pump_mw": float(val(c.get("pump_station_usd_per_mw", 2.5e6))),
            "turb_mw": float(val(c.get("turbine_usd_per_mw", 2.0e6))),
            "tun_mi": float(val(hp.get("tunnel", {}).get("cost_per_mi_usd_mid", 250e6))),
            "peak": float(val(c.get("peaking_factor", 1.1))),
            "eff_p": float(val(hp.get("pump_wire_to_water_eff", 0.82))),
            "eff_t": float(val(hp.get("turbine_eff", 0.85)))}


def tunnel_candidates(chainage_mi, ground_ft, window_mi=None, min_hump_ft=None):
    """Runs (i0, i1 inclusive) where ground rises > min_hump_ft above a grey-opening envelope."""
    from scipy.ndimage import grey_opening
    x = np.asarray(chainage_mi, float)
    g = np.asarray(ground_ft, float)
    if len(x) < 3:
        return [], np.zeros_like(g), g.copy()
    W = _rp("tunnel_window_mi") if window_mi is None else window_mi
    thr = _rp("tunnel_min_hump_ft") if min_hump_ft is None else min_hump_ft
    dx = float(np.median(np.diff(x)))
    size = max(3, int(round(W / dx)) | 1)
    # pad with linear extrapolation of the end grades so monotone ramps are not clipped
    pad = size
    k = min(len(g) - 1, max(1, int(round(1.0 / dx))))
    s0 = (g[k] - g[0]) / k
    s1 = (g[-1] - g[-1 - k]) / k
    gp = np.concatenate([g[0] - s0 * np.arange(pad, 0, -1), g, g[-1] + s1 * np.arange(1, pad + 1)])
    env = grey_opening(gp, size=size, mode="nearest")[pad:-pad]
    e = g - env
    m = e > thr
    m[0] = m[-1] = False          # portals must exist at both ends
    runs, i = [], 0
    while i < len(m):
        if m[i]:
            j = i
            while j + 1 < len(m) and m[j + 1]:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    return runs, e, env


def flag_tunnels(chainage_mi, ground_ft, q_cfs=CFS_PER_MAFYR, power_usd_kwh=None, **kw):
    """tunnel 0/1 per node + list of decisions (dicts) for each candidate ridge."""
    price = _rp("power_usd_kwh") if power_usd_kwh is None else power_usd_kwh
    x = np.asarray(chainage_mi, float)
    g = np.asarray(ground_ft, float)
    runs, e, _ = tunnel_candidates(x, g, **kw)
    E = _econ()
    afy = hyd.af_per_yr(q_cfs)
    _, n_bores = hyd._tunnel_hyd(q_cfs)
    t = np.zeros(len(x), int)
    dec = []
    for i0, i1 in runs:
        p0, p1 = i0 - 1, i1 + 1
        h = float(np.max(g[i0:i1 + 1]) - max(g[p0], g[p1]))
        h = max(h, float(np.max(e[i0:i1 + 1])))
        L = float(x[p1] - x[p0])
        kwh = hyd.pump_kwh_per_af(h) - hyd.turbine_kwh_per_af(h)
        surf = (afy * kwh * price
                + (E["pump_mw"] * hyd.mw_at(q_cfs, h) / E["eff_p"]
                   + E["turb_mw"] * hyd.mw_at(q_cfs, h) * E["eff_t"]) * E["peak"] * E["ann"])
        tun = E["tun_mi"] * L * n_bores * E["ann"]
        use = tun < surf
        if use:
            t[i0:i1 + 1] = 1
        dec.append({"i0": i0, "i1": i1, "start_mi": float(x[p0]), "end_mi": float(x[p1]),
                    "hump_ft": h, "tunnel_mi": L, "surface_usd_yr": surf, "tunnel_usd_yr": tun,
                    "tunnel": bool(use)})
    return t, dec


def least_cost_route(start_lonlat, end_lonlat, dem_path=DEM270, z_ref_ft=None, q_cfs=None,
                     power_usd_kwh=None, step_mi=None, coarsen=None, start_head_ft=None,
                     end_head_ft=None) -> pd.DataFrame:
    """Route CSV schema: chainage_mi, lon, lat, ground_ft, tunnel (0/1).

    start_head_ft/end_head_ft: water surfaces at the ends; if both given the elevation penalty
              follows the grade corridor between them (preferred).
    z_ref_ft: otherwise, flat elevation above which ground is penalised (default: higher
              endpoint ground).
    q_cfs:    flow used in the tunnel/pump trade-off (default 1 MAF/yr = 1,380 cfs).
    """
    return _routes_from(start_lonlat, [end_lonlat], dem_path, z_ref_ft, q_cfs, power_usd_kwh,
                        step_mi, coarsen, start_head_ft, end_head_ft)[0]


def _routes_from(start_lonlat, ends_lonlat, dem_path=DEM270, z_ref_ft=None, q_cfs=None,
                 power_usd_kwh=None, step_mi=None, coarsen=None, start_head_ft=None,
                 end_head_ft=None, relief=True):
    step = _rp("step_mi") if step_mi is None else step_mi
    f = int(_rp("coarsen") if coarsen is None else coarsen)
    zf, trf = _dem_filled(str(dem_path))
    hc = int(_rp("profile_min_filter_cells")) // 2
    sxy = np.array(to_xy(*start_lonlat))
    exy = [np.array(to_xy(*e)) for e in ends_lonlat]
    if z_ref_ft is None:
        zs = ground_ft_at([sxy[0]] + [p[0] for p in exy], [sxy[1]] + [p[1] for p in exy], dem_path)
        z_ref_ft = float(np.max(zs))
    grade = None
    if start_head_ft is not None and end_head_ft is not None and len(ends_lonlat) == 1:
        grade = (start_head_ft, end_head_ft)
        cost, tr = cost_surface(dem_path, None, f, [start_lonlat] + list(ends_lonlat),
                                start_lonlat=tuple(start_lonlat), start_head_ft=start_head_ft,
                                end_lonlat=tuple(ends_lonlat[0]), end_head_ft=end_head_ft, relief=relief)
    else:
        cost, tr = cost_surface(dem_path, z_ref_ft, f, [start_lonlat] + list(ends_lonlat))
    s_rc = _rc(tr, *sxy)
    e_rc = [_rc(tr, *p) for p in exy]
    H, W = cost.shape
    for r, c in [s_rc] + e_rc:
        if not (0 <= r < H and 0 <= c < W):
            raise ValueError("endpoint outside DEM")
    paths = _mcp_paths(cost, s_rc, e_rc)
    out = []
    q = CFS_PER_MAFYR if q_cfs is None else q_cfs
    for p, e in zip(paths, exy):
        if p is None:
            out.append(None)
            continue
        fine = refine_path(p, tr, sxy, e, dem_path, z_ref_ft=z_ref_ft, grade=grade, relief=relief)
        pts = fine if fine is not None else _polyline(p, tr, sxy, e)
        ch, x, y, g = _profile_pts(pts, step, lambda xx, yy: ground_m_profile(xx, yy, dem_path),
                                   abs(float(trf.a)), hc)
        t, _ = flag_tunnels(ch, g, q, power_usd_kwh)
        out.append(_route_df(ch, x, y, g, t))
    return out


def best_hub_dest_route(start_lonlat, end_lonlat, dem_path, q_cfs, price, start_head_ft, end_head_ft):
    """Hub->destination alignment. Descending legs get two candidate alignments from the grade-corridor
    search, with and without the valley-floor (relief) penalty (routing.descend_relief_window_km), and the
    one that size_route prices lower (feasible first, then usd_per_af at `price`) is kept. The relief term
    stops a falling conduit from climbing ridges it must pump over (fix round 2, F1-14) but can lengthen a
    leg; the hydraulic sizing, not the cost-surface proxy, decides."""
    kw = dict(q_cfs=q_cfs, power_usd_kwh=price, start_head_ft=start_head_ft, end_head_ft=end_head_ft)
    cands = [_routes_from(start_lonlat, [end_lonlat], dem_path, relief=True, **kw)[0]]
    if end_head_ft < start_head_ft:
        cands.append(_routes_from(start_lonlat, [end_lonlat], dem_path, relief=False, **kw)[0])
    cands = [c for c in cands if c is not None]
    if len(cands) <= 1:
        return cands[0] if cands else None

    def key(r):
        if len(r) < 2 or r["chainage_mi"].iloc[-1] < 2.0:
            return (0, 0.0)
        row = size_route(r, q_cfs, start_head_ft, end_head_ft, price)["row"]
        u = row["usd_per_af"]
        return (0 if row["feasible"] else 1, float(u) if np.isfinite(u) else np.inf)
    return min(cands, key=key)


def reverse_route(df: pd.DataFrame) -> pd.DataFrame:
    r = df.iloc[::-1].reset_index(drop=True).copy()
    r["chainage_mi"] = np.round(r["chainage_mi"].iloc[0] - r["chainage_mi"], 4)
    return r


# --------------------------------------------------------------------------------------
# summary rows
# --------------------------------------------------------------------------------------
SUMMARY_COLS = ["from", "to", "length_mi", "tunnel_mi", "max_ground_ft", "start_ft", "end_ft",
                "static_lift_ft", "friction_ft", "n_stations", "pump_kwh_per_af",
                "turbine_kwh_per_af", "d_in", "n_pipes", "capex_usd",
                "q_cfs", "design", "gravity", "source_id", "hub_id", "dest_id",
                "leg", "maf_yr", "n_corridors", "n_turbines", "total_lift_ft", "turbine_drop_ft",
                "feasible", "usd_per_af", "power_usd_kwh", "route_file", "note"]


def size_route(route: pd.DataFrame, q_cfs: float, start_head_ft: float, end_head_ft: float,
               power_usd_kwh=None) -> dict:
    """Size a profiled route; re-flags tunnels at the design flow; splits into parallel
    corridors if one corridor would need > max_pipes_per_corridor of the largest pipe."""
    price = _rp("power_usd_kwh") if power_usd_kwh is None else power_usd_kwh
    hp = load_params().get("hydraulics", {})
    dmax = max(hp.get("candidate_diameters_in", [216]))
    max_p = int(val(hp.get("max_pipes_per_corridor", 12)))
    vmax = float(val(hp.get("design_velocity_fps_max", 10.0)))
    q_one = (math.pi * (dmax / 12.0) ** 2 / 4) * vmax * max_p
    k = max(1, int(math.ceil(q_cfs / q_one - 1e-9)))
    qc = q_cfs / k
    x = route["chainage_mi"].to_numpy(float)
    g = route["ground_ft"].to_numpy(float)
    t, dec = flag_tunnels(x, g, qc, price)
    r = hyd.size_conduit(x, g, qc, price, start_head_ft=start_head_ft, end_head_ft=end_head_ft,
                         tunnel=t)
    # prune: drop each ridge-heuristic tunnel that the full sizing (same annual-cost model as the LCOW)
    # does not pay for at this price, so the design sized at p is the cheapest at p (fix round 1, F3-23)
    pruned = False
    for dd in sorted((d for d in dec if d["tunnel"]), key=lambda d: d["tunnel_usd_yr"], reverse=True):
        b0 = r["best"]
        if b0 is None or b0.get("kind") == "canal":
            break
        t2 = t.copy()
        t2[dd["i0"]:dd["i1"] + 1] = 0
        # quick test at the current pipe size; full re-size once at the end if anything was dropped
        r2 = hyd.size_conduit(x, g, qc, price, start_head_ft=start_head_ft, end_head_ft=end_head_ft, tunnel=t2,
                              diameters=[b0["d_in"]], n_pipes_options=[int(b0["n_pipes"])], refine_top=1,
                              include_canal=False)
        b2 = r2["best"]
        if b2 is not None and (bool(b2["feasible"]) >= bool(b0["feasible"])) and \
                b2["annual_cost_usd"] < b0["annual_cost_usd"]:
            t, r, pruned = t2, r2, True
            dd["tunnel"] = False
            dd["pruned"] = True
    if pruned:
        r = hyd.size_conduit(x, g, qc, price, start_head_ft=start_head_ft, end_head_ft=end_head_ft, tunnel=t)
    route = route.copy()
    route["tunnel"] = t
    b = r["best"]
    tunnel_mi = float(b.get("tunnel_mi", 0.0) or 0.0) if b else 0.0
    kind = b["kind"] if b else "none"
    design = "canal" if kind == "canal" else ("mixed" if tunnel_mi > 0 else "pipe")
    row = {
        "length_mi": float(x[-1]), "tunnel_mi": tunnel_mi, "max_ground_ft": float(np.max(g)),
        "start_ft": float(start_head_ft), "end_ft": float(end_head_ft),
        "static_lift_ft": float(end_head_ft - start_head_ft),
        "friction_ft": b["friction_ft"] if b else np.nan,
        "n_stations": int(b["n_stations"]) * k if b else 0,
        "pump_kwh_per_af": b["pump_kwh_per_af"] if b else np.nan,
        "turbine_kwh_per_af": b["turbine_kwh_per_af"] if b else np.nan,
        "d_in": b["d_in"] if b else np.nan,
        "n_pipes": int(b["n_pipes"]) * k if b else 0,
        "capex_usd": b["capex_usd"] * k if b else np.nan,
        "q_cfs": q_cfs, "design": design, "n_corridors": k,
        "n_turbines": int(b["n_turbines"]) * k if b else 0,
        "total_lift_ft": b["total_lift_ft"] if b else np.nan,
        "turbine_drop_ft": b["turbine_drop_ft"] if b else np.nan,
        "feasible": bool(b["feasible"]) if b else False,
        "usd_per_af": b["usd_per_af"] if b else np.nan, "power_usd_kwh": price,
    }
    row["gravity"] = bool(b is not None and row["total_lift_ft"] < 1e-6)
    return {"row": row, "route": route, "tunnels": dec}


def river_row(hub: dict, dest_id: str, dest_elev_ft: float, mode: str, maf_yr: float,
              dem_path=DEM270) -> dict:
    """Natural-channel delivery: zero conveyance capex; turbine at the hub outlet only.

    Head = hub water level - tailwater for 'main dam outlet' (river level just below the dam, B
    tailwater_ft; F1-13), or ground at the tunnel exit for 'tunnel exit' / 'pool spans divide'. Downstream existing powerplants not credited.
    capex_usd = outlet powerhouse only (turbine $/MW x MW x (1+soft)).
    """
    E = _econ()
    use_exit = ("tunnel" in mode or "spans" in mode) and pd.notna(hub.get("tunnel_exit_lon"))
    lo, la = ((hub["tunnel_exit_lon"], hub["tunnel_exit_lat"]) if use_exit
              else (hub["lon"], hub["lat"]))
    level = float(hub["water_level_ft"])
    if not use_exit and pd.notna(hub.get("tailwater_ft")):
        outlet, how = float(hub["tailwater_ft"]), "tailwater below dam (B tailwater_ft, 90 m DEM)"
    elif not use_exit and pd.notna(hub.get("spill_elev_ft")):
        outlet, how = float(hub["spill_elev_ft"]), "dam base (B spill_elev_ft)"
    else:
        outlet, how = np.nan, ""
        try:   # 90 m DEM (Agent B's sampler) where available
            from src.terrain import sample_elev_ft
            outlet, how = float(sample_elev_ft(float(lo), float(la))), "90 m DEM"
        except Exception:
            pass
        if not np.isfinite(outlet):
            outlet, how = float(ground_ft_at(*to_xy(lo, la), dem_path=dem_path)[0]), "270 m DEM"
    head = max(0.0, level - outlet)
    q = maf_yr * CFS_PER_MAFYR
    kwh = hyd.turbine_kwh_per_af(head) if head >= hyd.default_caps()["min_turbine_drop_ft"] else 0.0
    mw = hyd.mw_at(q, head) * E["eff_t"] if kwh > 0 else 0.0
    loss = _rp("river_loss_fraction")
    return {"from": hub["id"], "to": dest_id, "length_mi": np.nan, "tunnel_mi": 0.0,
            "max_ground_ft": level, "start_ft": level, "end_ft": dest_elev_ft,
            "static_lift_ft": dest_elev_ft - level, "friction_ft": 0.0, "n_stations": 0,
            "pump_kwh_per_af": 0.0, "turbine_kwh_per_af": kwh, "d_in": np.nan, "n_pipes": 0,
            "capex_usd": E["turb_mw"] * mw * (1 + E["soft"]), "q_cfs": q, "design": "river",
            "gravity": True, "source_id": None, "hub_id": hub["id"], "dest_id": dest_id,
            "leg": "hub_dest", "maf_yr": maf_yr, "n_corridors": 0, "n_turbines": int(kwh > 0),
            "total_lift_ft": 0.0, "turbine_drop_ft": head, "feasible": True, "usd_per_af": np.nan,
            "power_usd_kwh": _rp("power_usd_kwh"), "route_file": "",
            "note": (f"natural channel ({mode}); outlet turbine head {head:.0f} ft = level "
                     f"{level:.0f} - outlet ground {outlet:.0f} ft ({how}) at ({lo:.3f},{la:.3f}); "
                     f"channel loss {loss:.0%} PLACEHOLDER; hub tunnel (if any) costed in hub.tunnel_km; "
                     "downstream existing powerplants not credited")}


# --------------------------------------------------------------------------------------
# route_all
# --------------------------------------------------------------------------------------
RIVER_MAP = {"to_LAKE_POWELL": "LAKE_POWELL", "to_LAKE_MEAD": "LAKE_MEAD",
             "to_GREAT_SALT_LAKE": "GREAT_SALT_LAKE", "to_UTAH_LAKE": "UTAH_LAKE",
             "to_SEVIER_LAKE": "NEVADA_LAKE_SEVIER", "to_CARSON_SINK": "NEVADA_LAKE_CARSON"}
UTAH_LAKE_ELEV_FT = float(val((load_params().get("destinations_extra") or {}).get(
    "utah_lake_elev_ft", 4489.0)))   # Utah Lake compromise elevation (ft, Utah DWR); not a D destination


def load_inputs():
    import geopandas as gpd
    src = pd.read_csv(DATA_PROC / "sources.csv")
    dst = pd.read_csv(DATA_PROC / "destinations.csv")
    hubs = pd.DataFrame(gpd.read_file(DATA_PROC / "candidates.geojson").drop(columns="geometry"))
    summ = DATA_PROC / "candidates_summary.csv"
    if summ.exists():
        s = pd.read_csv(summ)
        cols = ["id"] + [c for c in s.columns if c.startswith("to_")]
        hubs = hubs.merge(s[cols], on="id", how="left")
    return src, hubs, dst


def _write_route(route, name):
    ROUTES_DIR.mkdir(parents=True, exist_ok=True)
    p = ROUTES_DIR / f"{name}.csv"
    route[["chainage_mi", "lon", "lat", "ground_ft", "tunnel"]].to_csv(p, index=False)
    return str(p.relative_to(DATA_PROC.parents[1]))


def _leg(route, q, s_head, e_head, ids, leg, maf, name, write, price, note=""):
    if route is None:
        return {**ids, "leg": leg, "maf_yr": maf, "q_cfs": q, "design": "none", "feasible": False,
                "note": "no path on cost surface"}
    if len(route) < 2 or route["chainage_mi"].iloc[-1] < 2.0:
        return {**ids, "leg": leg, "maf_yr": maf, "q_cfs": q, "design": "none", "length_mi": 0.0,
                "tunnel_mi": 0.0, "pump_kwh_per_af": 0.0, "turbine_kwh_per_af": 0.0,
                "capex_usd": 0.0, "n_stations": 0, "n_pipes": 0, "gravity": True, "feasible": True,
                "start_ft": s_head, "end_ft": e_head, "static_lift_ft": e_head - s_head,
                "note": "co-located (hub is the destination)"}
    s = size_route(route, q, s_head, e_head, price)
    row = {**ids, **s["row"], "leg": leg, "maf_yr": maf, "note": note}
    ntun = sum(d["tunnel"] for d in s["tunnels"])
    row["note"] = (note + f" ridges considered {len(s['tunnels'])}, tunnelled {ntun}").strip()
    row["route_file"] = _write_route(s["route"], name) if write else ""
    return row


def route_all(sources=None, hubs=None, destinations=None, power_usd_kwh=None, write=True,
              include_no_hub=True, dem_path=DEM270, verbose=True) -> pd.DataFrame:
    """All legs: source->hub, hub->hub-served destination (pipe + river), source->destination
    (B2 no-hub). Writes data/processed/routes/<from>__<to>.csv and routes_summary.csv."""
    import time
    if sources is None or hubs is None or destinations is None:
        s0, h0, d0 = load_inputs()
        sources = s0 if sources is None else sources
        hubs = h0 if hubs is None else hubs
        destinations = d0 if destinations is None else destinations
    price = _rp("power_usd_kwh") if power_usd_kwh is None else power_usd_kwh
    dest = destinations[destinations["served_by"].isin(["hub", "either"])].reset_index(drop=True)
    core = dest[dest["kind"] != "terminal_lake_option"]
    q_hub = float(core["maf_yr"].sum()) * CFS_PER_MAFYR
    src_ll = list(zip(sources["lon"], sources["lat"]))
    dst_ll = list(zip(dest["lon"], dest["lat"]))
    rows = []
    t0 = time.time()
    for _, h in hubs.iterrows():
        hd = h.to_dict()
        level = float(h.get("water_level_ft", np.nan))
        if not np.isfinite(level):
            level = float(h["crest_elev_ft"])
        # source legs: one multi-end search (flat z_ref = hub level); hub->destination legs: one search per
        # leg with the grade corridor hub level -> destination level (fix round 1, F1-14)
        rts = _routes_from((h["lon"], h["lat"]), src_ll, dem_path, z_ref_ft=level, q_cfs=q_hub,
                           power_usd_kwh=price)
        for _, d in dest.iterrows():
            rts.append(best_hub_dest_route((h["lon"], h["lat"]), (d["lon"], d["lat"]), dem_path,
                                           float(d["maf_yr"]) * CFS_PER_MAFYR, price, level, float(d["elev_ft"])))
        for k, s in sources.iterrows():
            r = rts[k]
            r = reverse_route(r) if r is not None else None
            rows.append(_leg(r, q_hub, 0.0, level,
                             {"from": s["id"], "to": h["id"], "source_id": s["id"],
                              "hub_id": h["id"], "dest_id": None},
                             "source_hub", q_hub / CFS_PER_MAFYR, f"{s['id']}__{h['id']}", write,
                             price, "design flow = sum of hub-served central demand;"))
        for k, d in dest.iterrows():
            r = rts[len(src_ll) + k]
            q = float(d["maf_yr"]) * CFS_PER_MAFYR
            rows.append(_leg(r, q, level, float(d["elev_ft"]),
                             {"from": h["id"], "to": d["id"], "source_id": None,
                              "hub_id": h["id"], "dest_id": d["id"]},
                             "hub_dest", float(d["maf_yr"]), f"{h['id']}__{d['id']}", write, price))
        # natural channel options
        for col, did in RIVER_MAP.items():
            mode = str(hd.get(col, ""))
            if not mode.startswith("river"):
                continue
            if did == "UTAH_LAKE":
                elev, maf = UTAH_LAKE_ELEV_FT, float(core["maf_yr"].sum())
            else:
                m = dest[dest["id"] == did]
                if not len(m):
                    continue
                elev, maf = float(m["elev_ft"].iloc[0]), float(m["maf_yr"].iloc[0])
            rr = river_row(hd, did, elev, mode, maf, dem_path)
            if did == "UTAH_LAKE":
                rr["note"] += "; UTAH_LAKE not in destinations.csv (conduit to GSL via Jordan R.); maf = all hub-served"
            rows.append(rr)
        if verbose:
            print(f"hub {h['id']} done {time.time() - t0:.0f}s", flush=True)
    if include_no_hub:
        for k, d in dest.iterrows():
            z_ref = max(float(d["elev_ft"]), 0.0)
            rts = _routes_from((d["lon"], d["lat"]), src_ll, dem_path, z_ref_ft=z_ref,
                               q_cfs=float(d["maf_yr"]) * CFS_PER_MAFYR, power_usd_kwh=price)
            q = float(d["maf_yr"]) * CFS_PER_MAFYR
            for j, s in sources.iterrows():
                r = rts[j]
                r = reverse_route(r) if r is not None else None
                rows.append(_leg(r, q, 0.0, float(d["elev_ft"]),
                                 {"from": s["id"], "to": d["id"], "source_id": s["id"],
                                  "hub_id": "B2", "dest_id": d["id"]},
                                 "source_dest", float(d["maf_yr"]), f"{s['id']}__{d['id']}",
                                 write, price, "B2 no-hub;"))
            if verbose:
                print(f"B2 {d['id']} done {time.time() - t0:.0f}s", flush=True)
    df = pd.DataFrame(rows)
    for c in SUMMARY_COLS:
        if c not in df.columns:
            df[c] = np.nan
    df = df[SUMMARY_COLS]
    if write:
        df.to_csv(SUMMARY_CSV, index=False, float_format="%.6g")
    return df


def _resize_one(args):
    from src.config import ROOT
    route_file, q, s_ft, e_ft, price = args
    prof = pd.read_csv(ROOT / route_file)
    s = size_route(prof, q, s_ft, e_ft, price)
    s["route"][["chainage_mi", "lon", "lat", "ground_ft", "tunnel"]].to_csv(ROOT / route_file, index=False)
    return s["row"], len(s["tunnels"]), sum(d["tunnel"] for d in s["tunnels"])


def resize_summary(power_usd_kwh=None, verbose=True, workers=4) -> pd.DataFrame:
    """Re-size every pipe/canal row of routes_summary.csv from its saved route profile with the current
    size_route (no re-routing). Rewrites routes_summary.csv and the route files' tunnel flags."""
    from concurrent.futures import ProcessPoolExecutor
    df = pd.read_csv(SUMMARY_CSV)
    price = _rp("power_usd_kwh") if power_usd_kwh is None else power_usd_kwh
    idx = [i for i, r in df.iterrows() if r["design"] in ("pipe", "mixed", "canal") and isinstance(r["route_file"], str)]
    jobs = [(df.at[i, "route_file"], float(df.at[i, "q_cfs"]), float(df.at[i, "start_ft"]), float(df.at[i, "end_ft"]),
             price) for i in idx]
    with ProcessPoolExecutor(workers) as ex:
        for n, (i, (row, nc, nt)) in enumerate(zip(idx, ex.map(_resize_one, jobs))):
            for k, v in row.items():
                df.at[i, k] = v
            note = str(df.at[i, "note"]).split(" ridges considered")[0]
            df.at[i, "note"] = (note + f" ridges considered {nc}, tunnelled {nt}").strip()
            if verbose and n % 25 == 0:
                print(f"resized {n}/{len(idx)}", flush=True)
    df = df[SUMMARY_COLS]
    df.to_csv(SUMMARY_CSV, index=False, float_format="%.6g")
    return df


if __name__ == "__main__":
    import sys
    resize_summary() if "--resize-only" in sys.argv else route_all()
