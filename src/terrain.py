"""terrain — Agent B: DEM sampling, reservoir stage curves, divide saddles, hub-site discovery.

Contract: INTERFACES.md (fetch_dem, sample_elev_ft, reservoir_curve, find_saddles).
Run everything:  python -m src.terrain            (writes data/processed/candidates*)

Method summary (see notes/B_NOTES.md):
- Dam axis = shortest straight line through the dam point whose two ends reach ground >= crest
  (36 directions). Dam cells become an impermeable barrier in the DEM.
- Pool at level L = 4-connected cells with ground < L reachable from an upstream seed (barrier excluded).
- Leak/spill elevation = min over all paths from the seed to the window edge of the max ground
  along the path (morphological reconstruction by erosion = priority-flood fill). If it is below the
  crest the pool leaks; the leak saddle is located and (optionally) closed with a saddle dike, up to
  `max_dikes`; otherwise the water level is capped at the leak elevation.
- Dam fill: trapezoid section, crest width 40 ft, 2.5H:1V upstream + 2H:1V downstream, integrated
  along the axis ground profile.
- Storage energy: GWh = volume_MAF * 1e6 AF * head_ft * kWh/(AF*ft) / 1e6  (1 MAF x 1000 ft ~ 1,024 GWh).
"""
from __future__ import annotations

import json
import math
import os
import sys
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

from .config import ACRE_M2, AF_M3, DATA_PROC, FT, load_params, val

DEM90 = DATA_PROC / "dem_region_90m.tif"
DEM270 = DATA_PROC / "dem_region_270m.tif"
OUT_DIR = DATA_PROC / "candidates"
CROSS = ndi.generate_binary_structure(2, 1)  # 4-connectivity
BIG = 1.0e6

# ---------------------------------------------------------------- params with fallbacks
_DEFAULTS = {  # proposed params (see notes/B_NOTES.md "Proposed params.yaml changes")
    "dam_crest_width_ft": 40.0,
    "dam_us_slope_h_per_v": 2.5,
    "dam_ds_slope_h_per_v": 2.0,
    "min_storage_maf": 1.0,
    "mol_fraction_remaining": 0.20,
    "tunnel_cover_ft": 50.0,
    "max_dikes": 3,
    "max_dike_height_ft": 150.0,
    "head_ref_colorado_ft": 3700.0,
    "head_ref_greatbasin_ft": 4200.0,
    "search_radius_km": 10.0,
    "max_tunnel_km": 30.0,
    "max_dam_axis_km": 8.0,
    "max_dam_fill_myd3": 150.0,
    "max_dam_height_ft": 300.0,
    "named_exclusion_km": 25.0,
}


def hub_param(key):
    P = load_params()
    h = P.get("hub", {}) or {}
    return float(val(h[key])) if key in h else _DEFAULTS[key]


def kwh_per_af_ft() -> float:
    return float(val(load_params()["physics"]["kwh_per_af_ft_ideal"]))


def turbine_eff() -> float:
    return float(val(load_params()["hydraulics"]["turbine_eff"]))


def dam_heights() -> list[float]:
    return [float(h) for h in load_params()["hub"]["dam_heights_ft"]]


# ---------------------------------------------------------------- energy
def storage_gwh(volume_maf, head_ft, eff: float | None = None):
    """Gravitational energy of a stored volume over a head. Ideal unless eff given.

    GWh = MAF * 1e6 AF * ft * kWh/(AF*ft) * eff / 1e6 ;  1 MAF x 1000 ft = 1,023.6 GWh ideal.
    """
    e = 1.0 if eff is None else eff
    return np.asarray(volume_maf) * np.maximum(np.asarray(head_ft), 0.0) * kwh_per_af_ft() * e


def active_storage(z, pool, level_ft, mol_ft, ref_ft, cell_m2):
    """Usable (active) storage of a gridded pool: water between max(ground, MOL) and the full level.

    Returns (active_maf, gwh_ideal) where gwh_ideal = kWh/(AF*ft) * sum_cells AF/ft * integral_a^L (y - ref) dy,
    a = max(ground, MOL, ref): each layer is credited with its own head above `ref`, not the full-pool head
    (fix round 1, F1-11). Cells flattened to an existing lake surface contribute only above it.
    """
    g = np.nan_to_num(np.asarray(z, float)[pool], nan=level_ft)
    a = np.maximum(g, mol_ft)
    dep = np.clip(level_ft - a, 0, None)
    af_per_ft = cell_m2 * FT / AF_M3
    vol_af = dep.sum() * af_per_ft
    lo = np.minimum(np.maximum(a, ref_ft), level_ft)
    hi = max(level_ft, ref_ft)
    e = (0.5 * ((hi - ref_ft) ** 2 - (lo - ref_ft) ** 2)).sum() * af_per_ft * kwh_per_af_ft()  # kWh
    return float(vol_af / 1e6), float(e / 1e6)


def powerlaw_band(volume_maf, area_acres, depth_ft, base_ft, lo_ft, hi_ft, ref_ft, n_pts=400):
    """Volume (MAF) and ideal energy (GWh, head above ref_ft) of the band lo_ft..hi_ft of a reservoir known
    only by full-pool volume V0, area A0 and max depth D (no bathymetry in the DEM): power-law hypsometry
    V(h) = V0 (h/D)^n with n = A0*D/V0 (so dV/dh = A0 at full pool). Used for existing pools (H1 below
    the DEM water surface, B1 Lake Powell). Fix round 1 (F1-11)."""
    n = area_acres * depth_ft / (volume_maf * 1e6)
    h = np.linspace(max(lo_ft - base_ft, 0.0), max(hi_ft - base_ft, 0.0), n_pts)
    V = volume_maf * (h / depth_ft) ** n
    y = base_ft + h
    dv = np.diff(V)
    head = np.maximum(0.5 * (y[1:] + y[:-1]) - ref_ft, 0.0)
    return float(V[-1] - V[0]), float((dv * 1e6 * head).sum() * kwh_per_af_ft() / 1e6)


def tailwater_ft(z, rc, pool=None, radius_cells=3):
    """River level just below a dam: min DEM within radius_cells (90 m -> +-270 m) of the dam's lowest axis
    point, excluding pool cells. Turbine head on a river outlet = pool level - tailwater (F1-13)."""
    r, c = rc
    H, W = z.shape
    r0, r1, c0, c1 = max(r - radius_cells, 0), min(r + radius_cells + 1, H), max(c - radius_cells, 0), \
        min(c + radius_cells + 1, W)
    sub = np.array(z[r0:r1, c0:c1], float)
    if pool is not None:
        sub[pool[r0:r1, c0:c1]] = np.nan
    return float(np.nanmin(sub)) if np.isfinite(sub).any() else float("nan")


# ---------------------------------------------------------------- CRS helpers
@lru_cache(maxsize=4)
def _tf(src, dst):
    from pyproj import Transformer
    return Transformer.from_crs(src, dst, always_xy=True)


def to_xy(lon, lat):
    return _tf(4326, 5070).transform(lon, lat)


def to_lonlat(x, y):
    return _tf(5070, 4326).transform(x, y)


# ---------------------------------------------------------------- DEM access
def fetch_dem(bbox_lonlat, res_m, out_path) -> Path:
    """Thin wrapper on Agent A's 3DEP exporter (EPSG:5070, metres, nodata -9999)."""
    from .data_fetch import fetch_3dep
    return Path(fetch_3dep(list(bbox_lonlat), float(res_m), Path(out_path)))


@lru_cache(maxsize=4)
def _open(path):
    import rasterio
    return rasterio.open(str(path))


def sample_elev_ft(lon, lat, dem_path=None):
    """Nearest-cell DEM elevation (ft) at lon/lat (scalars or arrays). NaN outside / nodata."""
    ds = _open(str(dem_path or DEM90))
    lon_a, lat_a = np.atleast_1d(lon).astype(float), np.atleast_1d(lat).astype(float)
    x, y = to_xy(lon_a, lat_a)
    out = np.array([v[0] for v in ds.sample(list(zip(np.atleast_1d(x), np.atleast_1d(y))))], float)
    if ds.nodata is not None:
        out[out == ds.nodata] = np.nan
    out = out / FT
    return float(out[0]) if np.isscalar(lon) else out


@dataclass
class Win:
    """DEM window in ft (float64, NaN = nodata) + affine transform (EPSG:5070)."""
    z: np.ndarray
    transform: object

    @property
    def res(self):
        return float(self.transform.a)

    @property
    def cell_m2(self):
        return float(self.transform.a * -self.transform.e)

    def rc(self, lon, lat):
        import rasterio
        x, y = to_xy(lon, lat)
        r, c = rasterio.transform.rowcol(self.transform, x, y)
        return int(r), int(c)

    def lonlat(self, r, c):
        import rasterio
        x, y = rasterio.transform.xy(self.transform, r, c)
        return to_lonlat(x, y)


def read_window(dem_path, lonlat, radius_km) -> Win:
    import rasterio
    from rasterio.windows import Window
    ds = _open(str(dem_path))
    x, y = to_xy(*lonlat)
    r, c = ds.index(x, y)
    n = int(math.ceil(radius_km * 1000 / ds.res[0]))
    w = Window(c - n, r - n, 2 * n + 1, 2 * n + 1)
    a = ds.read(1, window=w, boundless=True, fill_value=ds.nodata if ds.nodata is not None else -9999)
    a = a.astype(np.float64)
    a[(a <= -9000) | ~np.isfinite(a)] = np.nan
    return Win(a / FT, ds.window_transform(w))


# ---------------------------------------------------------------- core reservoir math
def cross_valley_axis(z, r, c, crest_ft, res_m, max_half_m=None, n_angles=36):
    """Shortest straight line through (r,c) whose both ends reach ground >= crest.

    Returns dict(length_m, p0, p1 (float row/col), profile_ft (ground along axis), step_m) or None.
    """
    if max_half_m is None:
        max_half_m = 0.5 * hub_param("max_dam_axis_km") * 1000.0
    nstep = int(max_half_m / (res_m * 0.5))
    t = np.arange(1, nstep + 1) * 0.5  # cells
    best = None
    H, W = z.shape
    for k in range(n_angles):
        th = math.pi * k / n_angles
        dr, dc = -math.sin(th), math.cos(th)
        ends = []
        for s in (1, -1):
            rr = np.rint(r + s * t * dr).astype(int)
            cc = np.rint(c + s * t * dc).astype(int)
            ok = (rr >= 0) & (rr < H) & (cc >= 0) & (cc < W)
            zz = np.full(t.size, np.nan)
            zz[ok] = z[rr[ok], cc[ok]]
            hit = np.nonzero(zz >= crest_ft)[0]
            ends.append(t[hit[0]] if hit.size else None)
        if ends[0] is None or ends[1] is None:
            continue
        L = (ends[0] + ends[1]) * res_m
        if best is None or L < best[0]:
            best = (L, th, ends[0], ends[1])
    if best is None:
        return None
    L, th, e0, e1 = best
    dr, dc = -math.sin(th), math.cos(th)
    p0 = (r + e0 * dr, c + e0 * dc)
    p1 = (r - e1 * dr, c - e1 * dc)
    ts = np.arange(-e1, e0 + 1e-9, 0.5)
    rr = np.clip(np.rint(r + ts * dr).astype(int), 0, H - 1)
    cc = np.clip(np.rint(c + ts * dc).astype(int), 0, W - 1)
    prof = z[rr, cc]
    k = int(np.nanargmin(prof)) if np.isfinite(prof).any() else len(prof) // 2
    return dict(length_m=L, theta=th, p0=p0, p1=p1, profile_ft=prof, step_m=0.5 * res_m,
                min_ft=float(prof[k]), low_rc=(int(rr[k]), int(cc[k])))


def dam_fill_yd3(profile_ft, step_m, crest_ft, crest_w_ft=None, us=None, ds=None) -> float:
    """Embankment volume (yd3) from ground profile along the axis.

    Section area A(h) = crest_w*h + 0.5*(us+ds)*h^2 (h = crest - ground, ft), integrated along axis.
    """
    cw = hub_param("dam_crest_width_ft") if crest_w_ft is None else crest_w_ft
    us = hub_param("dam_us_slope_h_per_v") if us is None else us
    ds = hub_param("dam_ds_slope_h_per_v") if ds is None else ds
    h = np.clip(crest_ft - np.nan_to_num(np.asarray(profile_ft, float), nan=crest_ft), 0, None)
    A = cw * h + 0.5 * (us + ds) * h ** 2  # ft2
    return float(A.sum() * (step_m / FT) / 27.0)


def axis_cells(shape, p0, p1):
    from skimage.draw import line
    H, W = shape
    r0, c0 = int(round(p0[0])), int(round(p0[1]))
    r1, c1 = int(round(p1[0])), int(round(p1[1]))
    rr, cc = line(r0, c0, r1, c1)  # 8-connected line blocks a 4-connected flood
    ok = (rr >= 0) & (rr < H) & (cc >= 0) & (cc < W)
    m = np.zeros(shape, bool)
    m[rr[ok], cc[ok]] = True
    return m


def pool_mask(z, seed, level_ft, barrier=None):
    """Cells with ground < level 4-connected to seed (barrier cells excluded)."""
    wet = np.nan_to_num(z, nan=-BIG) < level_ft
    if barrier is not None:
        wet &= ~barrier
    if not wet[seed]:
        return np.zeros_like(wet)
    lab, _ = ndi.label(wet, structure=CROSS)
    return lab == lab[seed]


def escapes(pool, z=None):
    """True if a pool mask touches the window edge or a nodata cell (= water leaves the domain)."""
    if pool[0].any() or pool[-1].any() or pool[:, 0].any() or pool[:, -1].any():
        return True
    return bool(z is not None and (pool & ~np.isfinite(z)).any())


def spill_elevation(z, seed, barrier=None, hi=None, tol_ft=0.5, exact=False):
    """Lowest level at which water from `seed` escapes to the window edge (or nodata).

    Returns (spill_ft, saddle_rc). If `hi` is given and the pool at `hi` is closed, returns
    (inf, None) quickly. Default: bisection on the level with connected-component labelling
    (tolerance tol_ft); exact=True: priority-flood via morphological reconstruction by erosion.
    """
    if not exact:
        top = float(np.nanmax(z)) + 1.0 if hi is None else float(hi)
        if hi is not None and not escapes(pool_mask(z, seed, top, barrier), z):
            return float("inf"), None
        lo = float(z[seed]) if np.isfinite(z[seed]) else -1.0e4
        while top - lo > tol_ft:
            mid = 0.5 * (lo + top)
            if escapes(pool_mask(z, seed, mid, barrier), z):
                top = mid
            else:
                lo = mid
        spill = lo
        below = pool_mask(z, seed, spill, barrier)
        if not below.any():
            return spill, seed
        ring = ndi.binary_dilation(below, CROSS) & ~below
        if barrier is not None:
            ring &= ~barrier
        zz = np.where(ring, np.nan_to_num(z, nan=-1.0e4), np.inf)
        k = np.unravel_index(np.argmin(zz), zz.shape)
        return float(max(spill, min(zz[k], top))), (int(k[0]), int(k[1]))
    from skimage.morphology import reconstruction
    m = np.nan_to_num(z, nan=-1.0e4).copy()
    if barrier is not None:
        m[barrier] = BIG
    s = np.full_like(m, BIG)
    s[0, :], s[-1, :], s[:, 0], s[:, -1] = m[0, :], m[-1, :], m[:, 0], m[:, -1]
    s[m <= -1.0e4 + 1] = -1.0e4
    filled = reconstruction(s, m, method="erosion", footprint=CROSS)
    spill = float(filled[seed])
    below = pool_mask(z, seed, spill, barrier)
    if not below.any():
        return spill, seed
    ring = ndi.binary_dilation(below, CROSS) & ~below
    if barrier is not None:
        ring &= ~barrier
    zz = np.where(ring, np.nan_to_num(z, nan=-1.0e4), np.inf)
    k = np.unravel_index(np.argmin(zz), zz.shape)
    return spill, (int(k[0]), int(k[1]))


def mol_level(z, pool, full_level, frac_remaining):
    """Water level at which `frac_remaining` of the full volume is left (bisection on full-pool cells)."""
    g = z[pool]
    vfull = np.clip(full_level - g, 0, None).sum()
    if vfull <= 0:
        return full_level
    lo, hi = float(g.min()), float(full_level)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if np.clip(mid - g, 0, None).sum() < frac_remaining * vfull:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def upstream_seed(z, r, c, axis, crest_ft):
    """Pick the upstream side of a dam axis: the side whose valley floor (min ground in a band
    0.3-1.5 km perpendicular to the axis) is higher. Returns lowest cell (< crest) in that band."""
    th = axis["theta"]
    pr, pc = -math.cos(th), -math.sin(th)  # perpendicular (rotated 90 deg)
    H, W = z.shape
    best = []
    for s in (1, -1):
        cells = []
        for d in np.arange(3, 17):
            for off in np.arange(-6, 7):
                rr = int(round(r + s * d * pr + off * (-math.sin(th))))
                cc = int(round(c + s * d * pc + off * math.cos(th)))
                if 0 <= rr < H and 0 <= cc < W and np.isfinite(z[rr, cc]):
                    cells.append((z[rr, cc], rr, cc))
        cells.sort()
        best.append(cells[0] if cells else (np.inf, r, c))
    # upstream = higher valley floor
    up = best[0] if best[0][0] >= best[1][0] else best[1]
    if not up[0] < crest_ft:
        return None
    return (up[1], up[2])


def impound(win: Win, dam_rc, crest_ft, seed=None, axis=None, max_dikes=None, max_dike_ft=None,
            existing_pool_ft=None, existing_tol_ft=None):
    """Impound behind a dam at dam_rc to crest_ft. Returns dict with pool + diagnostics, or None.

    existing_pool_ft: DEM shows an existing water surface (no bathymetry); cells of that surface
    (connected to seed, ground < existing + tol; tol 2 ft at 90 m, 0.5 ft at 30 m where the
    dam crest itself is resolved) are flattened to just below existing_pool_ft so
    the computed volume is the increment above the existing pool.
    """
    z = win.z
    if existing_pool_ft is not None and seed is not None:
        tol = (2.0 if win.res > 50 else 0.5) if existing_tol_ft is None else existing_tol_ft
        water = pool_mask(z, seed, existing_pool_ft + tol)
        z = z.copy()
        z[water] = existing_pool_ft - 0.01
    max_dikes = int(hub_param("max_dikes")) if max_dikes is None else max_dikes
    max_dike_ft = hub_param("max_dike_height_ft") if max_dike_ft is None else max_dike_ft
    if axis is None:
        axis = cross_valley_axis(z, *dam_rc, crest_ft, win.res)
    if axis is None:
        return None
    barrier = axis_cells(z.shape, axis["p0"], axis["p1"])
    if seed is None:
        seed = upstream_seed(z, *dam_rc, axis, crest_ft)
    if seed is None or barrier[seed]:
        return None
    dikes, level, leak, edge = [], crest_ft, None, False
    for _ in range(max_dikes + 1):
        spill, sad = spill_elevation(z, seed, barrier, hi=crest_ft)
        if spill >= crest_ft:
            break
        H, W = z.shape
        on_edge = sad[0] in (0, H - 1) or sad[1] in (0, W - 1) or not np.isfinite(z[sad])
        leak = dict(elev_ft=spill, rc=sad)
        dh = crest_ft - float(z[sad]) if np.isfinite(z[sad]) else np.inf
        if on_edge:
            edge = True
            level = spill
            break
        if len(dikes) >= max_dikes or dh > max_dike_ft:
            level = spill
            break
        dax = cross_valley_axis(z, *sad, crest_ft, win.res, max_half_m=4000.0)
        if dax is None:
            level = spill
            break
        barrier |= axis_cells(z.shape, dax["p0"], dax["p1"])
        dikes.append(dict(rc=sad, height_ft=dh, length_m=dax["length_m"],
                          fill_yd3=dam_fill_yd3(dax["profile_ft"], dax["step_m"], crest_ft)))
        leak = None
    pool = pool_mask(z, seed, level, barrier)
    depth = np.where(pool, level - np.nan_to_num(z, nan=level), 0.0)
    if existing_pool_ft is not None:
        depth = np.where(pool, np.clip(level - np.maximum(np.nan_to_num(z, nan=level), existing_pool_ft), 0, None), 0)
    vol_af = depth.sum() * FT * win.cell_m2 / AF_M3
    # structural (max-section) height on the model's own axis: crest - lowest ground crossed (F2-08)
    ax_m = axis_cells(z.shape, axis["p0"], axis["p1"])
    found_ft = float(min(np.nanmin(win.z[ax_m]), crest_ft))  # original DEM (not the flattened lake surface)
    low = np.argwhere(ax_m & (win.z == np.nanmin(win.z[ax_m])))
    low_rc = (int(low[0][0]), int(low[0][1])) if len(low) else axis["low_rc"]
    return dict(level_ft=level, pool=pool, barrier=barrier, z=z, seed=seed, axis=axis, dikes=dikes,
                leak=leak, edge_leak=edge, volume_maf=vol_af / 1e6,
                foundation_ft=found_ft, structural_height_ft=crest_ft - found_ft,
                tailwater_ft=tailwater_ft(win.z, low_rc, pool),
                area_acres=pool.sum() * win.cell_m2 / ACRE_M2,
                dam_fill_yd3=dam_fill_yd3(axis["profile_ft"], axis["step_m"], crest_ft),
                dike_fill_yd3=sum(d["fill_yd3"] for d in dikes))


def _curve_row(win, dam_rc, base_ft, H, crest, res, existing_pool_ft=None, existing_volume_maf=0.0,
               side="colorado", mol_ft_override=None):
    """One stage-curve row. dam_height_ft = structural height on the dam axis (crest - lowest axis ground,
    F2-08); nominal_height_ft = crest - ground at the dam point (the search step). storage_gwh* = ideal energy
    of the ACTIVE volume only (between MOL and the full level), each layer at its own head (F1-11)."""
    row = dict(dam_height_ft=H, nominal_height_ft=H, crest_elev_ft=crest)
    if res is None:
        row.update(area_acres=np.nan, volume_maf=np.nan, water_level_ft=np.nan, notes="no closed axis")
        return row
    vol = res["volume_maf"] + (existing_volume_maf if existing_pool_ft is not None else 0.0)
    lev = res["level_ft"]
    leak = res["leak"]
    found = min(float(res.get("foundation_ft", crest - H)), float(base_ft))  # dam point lies on the axis
    row.update(dam_height_ft=crest - found, foundation_ft=found,
               tailwater_ft=float(res.get("tailwater_ft", np.nan)),
               area_acres=res["area_acres"], volume_maf=vol, water_level_ft=lev,
               dam_axis_ft=res["axis"]["length_m"] / FT, dam_fill_yd3=res["dam_fill_yd3"],
               n_dikes=len(res["dikes"]), dike_fill_yd3=res["dike_fill_yd3"],
               max_dike_ft=max([d["height_ft"] for d in res["dikes"]], default=0.0),
               leak_elev_ft=leak["elev_ft"] if leak else np.nan,
               leak_lon=win.lonlat(*leak["rc"])[0] if leak else np.nan,
               leak_lat=win.lonlat(*leak["rc"])[1] if leak else np.nan,
               edge_leak=res["edge_leak"])
    row["mol_ft"] = mol_level(res["z"], res["pool"], lev, hub_param("mol_fraction_remaining")) \
        if res["pool"].any() else np.nan
    if existing_pool_ft is not None and mol_ft_override is not None:
        row["mol_ft"] = mol_ft_override
    mol = row["mol_ft"]
    out = {}
    for key, ref in (("powell", hub_param("head_ref_colorado_ft")), ("gsl", hub_param("head_ref_greatbasin_ft"))):
        if not np.isfinite(mol):
            out[key] = (np.nan, np.nan)
            continue
        v, e = active_storage(res["z"], res["pool"], lev, mol, ref, win.cell_m2)
        if existing_pool_ft is not None and existing_volume_maf > 0 and mol < existing_pool_ft:
            # existing pool below the DEM water surface: power-law hypsometry (no bathymetry)
            a0 = float((res["pool"] & (res["z"] < existing_pool_ft)).sum()) * win.cell_m2 / ACRE_M2
            dv, de = powerlaw_band(existing_volume_maf, a0, existing_pool_ft - base_ft, base_ft, mol,
                                   existing_pool_ft, ref)
            v, e = v + dv, e + de
        out[key] = (v, e)
    row.update(active_maf=out["powell"][0], storage_gwh_powell=out["powell"][1], storage_gwh_gsl=out["gsl"][1])
    row["storage_gwh"] = float(row["storage_gwh_powell"] if side == "colorado" else row["storage_gwh_gsl"])
    row["storage_gwh_net"] = row["storage_gwh"] * turbine_eff()
    return row


def reservoir_curve(dem_path, dam_lonlat, spill_elev_ft=None, heights_ft=None, upstream_lonlat=None,
                    radius_km=30.0, existing_pool_ft=None, existing_volume_maf=0.0, side=None,
                    return_results=False):
    """Stage curve for a dam at dam_lonlat.

    spill_elev_ft: dam base (streambed) elevation; None -> min DEM within 2 cells of the dam point.
    heights_ft: dam heights above base (default params hub.dam_heights_ft); crest = base + H.
    existing_pool_ft / existing_volume_maf: for an existing reservoir whose DEM shows the water surface
      flat at existing_pool_ft: volume = existing_volume_maf + DEM volume above the surface.
    side: 'colorado' or 'greatbasin' (head reference for storage_gwh); None -> from HUC2 at dam.
    Columns: dam_height_ft, crest_elev_ft, area_acres, volume_maf, storage_gwh (+ diagnostics).
    The pool is capped at the leak elevation if a leak cannot be closed by <= max_dikes dikes.
    """
    heights_ft = dam_heights() if heights_ft is None else list(heights_ft)
    win = read_window(dem_path, dam_lonlat, radius_km)
    r, c = win.rc(*dam_lonlat)
    if spill_elev_ft is None:
        spill_elev_ft = float(np.nanmin(win.z[r - 2:r + 3, c - 2:c + 3]))
        rr, cc = np.unravel_index(np.nanargmin(win.z[r - 2:r + 3, c - 2:c + 3]), (5, 5))
        r, c = r - 2 + rr, c - 2 + cc
    seed = win.rc(*upstream_lonlat) if upstream_lonlat is not None else None
    if side is None:
        side = "colorado" if str(basin_at(*dam_lonlat).get("huc2", "")) in ("14", "15") else "greatbasin"
    rows, results = [], []
    for H in heights_ft:
        crest = spill_elev_ft + H
        res = impound(win, (r, c), crest, seed=seed, existing_pool_ft=existing_pool_ft)
        rows.append(_curve_row(win, (r, c), spill_elev_ft, H, crest, res, existing_pool_ft,
                               existing_volume_maf, side))
        results.append(res)
    df = pd.DataFrame(rows)
    df.attrs.update(base_elev_ft=spill_elev_ft, dem=str(dem_path), side=side)
    return (df, win, results) if return_results else df


# ---------------------------------------------------------------- basins / faults
@lru_cache(maxsize=1)
def _basins():
    import geopandas as gpd
    h2 = gpd.read_file(DATA_PROC / "basins_huc2.geojson")
    h4 = gpd.read_file(DATA_PROC / "basins_huc4.geojson")
    return h2, h4


def basin_at(lon, lat) -> dict:
    from shapely.geometry import Point
    try:
        h2, h4 = _basins()
    except Exception:
        return {}
    p = Point(lon, lat)
    out = {}
    m = h4[h4.contains(p)]
    if len(m):
        out.update(huc4=str(m.iloc[0]["huc4"]), huc4_name=m.iloc[0]["name"], huc2=str(m.iloc[0]["huc2"]))
    else:
        m2 = h2[h2.contains(p)]
        if len(m2):
            out.update(huc2=str(m2.iloc[0]["huc2"]))
    return out


def huc2_raster(win: Win) -> np.ndarray:
    """Window raster: 1 = Colorado (HUC2 14/15), 2 = Great Basin (16), 0 = other/none."""
    from rasterio.features import rasterize
    h2, _ = _basins()
    g = h2.to_crs(5070)
    shapes = [(geom, 1 if str(k) in ("14", "15") else 2 if str(k) == "16" else 0)
              for geom, k in zip(g.geometry, g["huc2"])]
    return rasterize(shapes, out_shape=win.z.shape, transform=win.transform, fill=0, dtype="uint8")


@lru_cache(maxsize=1)
def _faults_5070():
    import geopandas as gpd
    f = gpd.read_file(DATA_PROC / "faults.geojson").to_crs(5070)
    return f


def fault_count(lon, lat, buffer_km=None) -> int:
    buffer_km = float(val(load_params()["seismic"]["fault_buffer_km"])) if buffer_km is None else buffer_km
    try:
        f = _faults_5070()
    except Exception:
        return -1
    from shapely.geometry import Point
    p = Point(*to_xy(lon, lat))
    idx = f.sindex.query(p.buffer(buffer_km * 1000), predicate="intersects")
    return int(len(idx))


# ---------------------------------------------------------------- gravity topology
# Destinations named in the task (elev ft). Coordinates: data/processed/destinations.csv /
# infrastructure.geojson (Agent A/D). Reach rule = HUC4 drainage topology (approx; Agent C routes).
DESTS = [
    # id, name, lon, lat, elev_ft, huc2 group, HUC4s that drain to it by river
    ("LAKE_POWELL", "Lake Powell", -111.49, 36.94, 3700.0, "colorado",
     ("1401", "1402", "1403", "1404", "1405", "1406", "1407", "1408")),
    ("LAKE_MEAD", "Lake Mead", -114.74, 36.02, 1220.0, "colorado",
     ("1401", "1402", "1403", "1404", "1405", "1406", "1407", "1408", "1501", "1502")),
    ("GREAT_SALT_LAKE", "Great Salt Lake", -112.55, 41.10, 4201.5, "greatbasin", ("1601", "1602")),
    ("UTAH_LAKE", "Utah Lake", -111.80, 40.22, 4489.0, "greatbasin", ("1602*",)),
    ("SEVIER_LAKE", "Sevier Lake (dry bed)", -113.15, 38.90, 4520.0, "greatbasin", ("1603",)),
    ("CARSON_SINK", "Carson Sink", -118.40, 39.80, 3870.0, "greatbasin", ("1605",)),
    ("HUMBOLDT_SINK", "Humboldt Sink", -118.62, 39.98, 3900.0, "greatbasin", ("1604",)),
]


def _utah_lake_drainage(lon, lat):
    """Crude box for Utah Lake tributaries (Provo/Spanish Fork/Hobble Creek) within HUC4 1602."""
    return -111.95 <= lon <= -110.9 and 39.6 <= lat <= 40.75


@lru_cache(maxsize=1)
def _below_glen_canyon_geom():
    """Union of HUC8s in 1407 that drain to the Colorado below Glen Canyon Dam (Paria), EPSG:4326."""
    p = DATA_PROC / "basins_huc8_1407.geojson"
    if not p.exists():
        from .data_fetch import build_huc8_1407
        build_huc8_1407()
    import geopandas as gpd
    g = gpd.read_file(p)
    return g[g["below_glen_canyon"].astype(bool)].geometry.union_all()


def below_glen_canyon(lon, lat) -> bool:
    from shapely.geometry import Point
    return bool(_below_glen_canyon_geom().contains(Point(float(lon), float(lat))))


def river_reach(huc4, lon, lat):
    """Destinations downstream by river of an outlet in `huc4` at lon/lat. LAKE_POWELL excludes HUC8s of
    1407 that enter the Colorado below Glen Canyon Dam (Paria, 14070007; fix round 1, F2-10)."""
    out = set()
    for did, _, _, _, _, _, hucs in DESTS:
        if huc4 in hucs or ("1602*" in hucs and huc4 == "1602" and _utah_lake_drainage(lon, lat)):
            if did == "LAKE_POWELL" and huc4 == "1407" and below_glen_canyon(lon, lat):
                continue
            out.add(did)
    return out


def gravity_table(outlets, mol_ft, tunnel_km, hub_group):
    """outlets: list of dicts(lon, lat, huc4, group, kind) through which water can leave the pool by
    gravity (main dam outlet; divide saddle dike outlet; tunnel exit). Returns list of dict per dest.

    modes: 'river' = dest is downstream of an outlet by river (HUC4 rule) and below MOL;
           'pipeline' = below MOL but in another sub-basin than every outlet (gravity pipeline over or
           through a further divide; Agent C routes); 'none' = dest above MOL.
    """
    rows = []
    for did, name, lon, lat, elev, grp, _ in DESTS:
        below = elev < mol_ft
        mode, via = "none", ""
        if below:
            hit = [o for o in outlets if did in river_reach(o["huc4"], o["lon"], o["lat"])]
            if hit:
                mode, via = "river", hit[0]["kind"]
            else:
                mode = "pipeline"
                via = ("tunnel to other side not found in window" if grp != hub_group and
                       not any(o["group"] == grp for o in outlets) else "cross sub-basin divide")
        rows.append(dict(dest_id=did, dest=name, dest_elev_ft=elev, below_mol=bool(below), mode=mode, via=via))
    return rows


def tunnel_estimate(win: Win, res, mol_ft, groups=None, hub_group=1):
    """Shortest straight distance (km) from the pool at MOL to ground <= MOL - cover on the OTHER
    side of the Colorado/Great Basin divide, within the window. 0 if the full pool already spans
    both. NaN if no such cell in the window. Returns (km, exit_rc or None)."""
    groups = huc2_raster(win) if groups is None else groups
    other = 2 if hub_group == 1 else 1
    span = res["pool"] & (groups == other)
    if span.any():
        k = np.argwhere(span)[0]
        return 0.0, (int(k[0]), int(k[1]))
    z = res.get("z", win.z)
    pool_mol = res["pool"] & (np.nan_to_num(z, nan=BIG) < mol_ft)
    if not pool_mol.any():
        pool_mol = res["pool"]
    tgt = (groups == other) & (np.nan_to_num(win.z, nan=BIG) <= mol_ft - hub_param("tunnel_cover_ft"))
    if not tgt.any():
        return float("nan"), None
    d = ndi.distance_transform_edt(~pool_mol)
    dd = np.where(tgt, d, np.inf)
    k = np.unravel_index(np.argmin(dd), dd.shape)
    return float(dd[k] * win.res / 1000.0), (int(k[0]), int(k[1]))


def _grp_name(g):
    return "colorado" if g == 1 else "greatbasin"


def describe_site(win: Win, res, dam_rc, groups=None, mol_ft=None, max_tunnel_km=None):
    """Basins, outlets (main dam, divide-saddle dikes, tunnel exit), MOL, tunnel, gravity table.

    basins_reached = destinations reachable by river (below MOL) from any outlet, the tunnel exit
    counting only if tunnel_km <= max_tunnel_km (default 30 km, proposed param hub.max_tunnel_km).
    """
    groups = huc2_raster(win) if groups is None else groups
    max_tunnel_km = hub_param("max_tunnel_km") if max_tunnel_km is None else max_tunnel_km
    lon, lat = win.lonlat(*dam_rc)
    b = basin_at(lon, lat)
    g_dam = int(groups[dam_rc]) or (1 if b.get("huc2") in ("14", "15") else 2)
    mol = mol_level(res["z"], res["pool"], res["level_ft"], hub_param("mol_fraction_remaining")) \
        if mol_ft is None else mol_ft
    outlets = [dict(lon=lon, lat=lat, huc4=b.get("huc4", ""), group=_grp_name(g_dam), kind="main dam outlet")]
    divide_outlet_ft = np.nan
    for d in res["dikes"]:
        if groups[d["rc"]] not in (0, g_dam):
            dlon, dlat = win.lonlat(*d["rc"])
            outlets.append(dict(lon=dlon, lat=dlat, huc4=basin_at(dlon, dlat).get("huc4", ""),
                                group=_grp_name(groups[d["rc"]]), kind="divide saddle dike outlet"))
            divide_outlet_ft = np.nanmin([divide_outlet_ft, res["level_ft"] - d["height_ft"]])
    tk, exit_rc = tunnel_estimate(win, res, mol, groups, g_dam)
    exit_ll = (np.nan, np.nan)
    if exit_rc is not None and tk <= max_tunnel_km:
        exit_ll = win.lonlat(*exit_rc)
        outlets.append(dict(lon=exit_ll[0], lat=exit_ll[1], huc4=basin_at(*exit_ll).get("huc4", ""),
                            group=_grp_name(groups[exit_rc]),
                            kind=f"tunnel exit ({tk:.1f} km)" if tk > 0 else "pool spans divide"))
    gt = gravity_table(outlets, mol, tk, _grp_name(g_dam))
    reached = sorted({r["dest_id"] for r in gt if r["mode"] == "river"})
    return dict(huc2=b.get("huc2"), huc4=b.get("huc4"), huc4_name=b.get("huc4_name"), mol_ft=mol,
                tunnel_km=tk, tunnel_exit_lon=exit_ll[0], tunnel_exit_lat=exit_ll[1],
                divide_outlet_ft=divide_outlet_ft, gravity=gt, basins_reached=reached,
                side=_grp_name(g_dam), outlets=outlets)


# ---------------------------------------------------------------- saddles
def _divide_lines(divide_geom):
    import geopandas as gpd
    from shapely.geometry import LineString, MultiLineString
    if isinstance(divide_geom, (str, Path)):
        g = gpd.read_file(divide_geom).to_crs(5070)
        geoms = list(g.geometry)
    elif hasattr(divide_geom, "geometry"):
        geoms = list(divide_geom.to_crs(5070).geometry)
    else:
        geoms = [divide_geom]
    out = []
    for g in geoms:
        if isinstance(g, MultiLineString):
            out += list(g.geoms)
        elif isinstance(g, LineString):
            out.append(g)
    return out


def find_saddles(dem_path, divide_geom, step_m=90.0, crest_halfwin=2, min_prominence_ft=200.0,
                 wlen_km=40.0, elev_range_ft=(4500.0, 10500.0), bbox_lonlat=None):
    """Saddles (local minima of crest elevation along a divide line, with topographic prominence).

    Divide geometry (EPSG:5070 metres internally) is sampled every step_m; crest elevation at each
    sample = max DEM in a (2*crest_halfwin+1)^2 neighbourhood (tolerates ~200 m line offset).
    Saddle = scipy find_peaks on -elevation with prominence >= min_prominence_ft within wlen_km.
    Returns GeoDataFrame (EPSG:4326): saddle_id, lon, lat, elev_ft, prominence_ft, chainage_km.
    """
    import geopandas as gpd
    from scipy.signal import find_peaks
    ds = _open(str(dem_path))
    rows = []
    for li, line in enumerate(_divide_lines(divide_geom)):
        n = max(int(line.length / step_m), 2)
        s = np.linspace(0, line.length, n)
        pts = [line.interpolate(v) for v in s]
        x = np.array([p.x for p in pts]); y = np.array([p.y for p in pts])
        inv = ~ds.transform
        cols, rws = inv * (x, y)
        rws, cols = np.floor(rws).astype(int), np.floor(cols).astype(int)
        r0, r1 = rws.min() - crest_halfwin, rws.max() + crest_halfwin + 1
        c0, c1 = cols.min() - crest_halfwin, cols.max() + crest_halfwin + 1
        from rasterio.windows import Window
        a = ds.read(1, window=Window(c0, r0, c1 - c0, r1 - r0), boundless=True, fill_value=-9999).astype(float)
        a[a <= -9000] = np.nan
        a = a / FT
        k = 2 * crest_halfwin + 1
        mx = ndi.maximum_filter(np.nan_to_num(a, nan=-1e9), size=k)
        z = mx[rws - r0, cols - c0]
        z[z < -1e8] = np.nan
        zf = np.where(np.isfinite(z), z, np.nanmax(z))
        wlen = int(wlen_km * 1000 / step_m)
        idx, pr = find_peaks(-zf, prominence=min_prominence_ft, wlen=wlen)
        lon, lat = to_lonlat(x[idx], y[idx])
        for j, i in enumerate(idx):
            rows.append(dict(line=li, lon=lon[j], lat=lat[j], elev_ft=float(zf[i]),
                             prominence_ft=float(pr["prominences"][j]), chainage_km=float(s[i] / 1000)))
    df = pd.DataFrame(rows)
    if len(df):
        df = df[(df.elev_ft >= elev_range_ft[0]) & (df.elev_ft <= elev_range_ft[1])]
        if bbox_lonlat is not None:
            a, b, c, d = bbox_lonlat
            df = df[(df.lon >= a) & (df.lon <= c) & (df.lat >= b) & (df.lat <= d)]
        df = df.sort_values("chainage_km").reset_index(drop=True)
        df.insert(0, "saddle_id", [f"S{i:03d}" for i in range(len(df))])
    return gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.get("lon", []), df.get("lat", [])),
                            crs="EPSG:4326")


# ---------------------------------------------------------------- site search
def _stream_candidates(win: Win, center_rc, radius_km, min_up_km2=3.0, max_up_km2=1500.0, block_km=1.0):
    """Stream cells (pyflwdir D8 upstream area) within radius of center, thinned to one per block."""
    import pyflwdir
    z = np.nan_to_num(win.z * FT, nan=-9999).astype(np.float32)
    fl = pyflwdir.from_dem(z, nodata=-9999, transform=win.transform, latlon=False, outlets="edge")
    up = fl.upstream_area(unit="km2").reshape(z.shape)
    H, W = z.shape
    rr, cc = np.mgrid[0:H, 0:W]
    near = np.hypot(rr - center_rc[0], cc - center_rc[1]) * win.res <= radius_km * 1000
    m = near & (up >= min_up_km2) & (up <= max_up_km2)
    b = max(int(block_km * 1000 / win.res), 1)
    out = {}
    for r, c in zip(*np.nonzero(m)):
        key = (r // b, c // b)
        if key not in out or up[r, c] > up[out[key]]:
            out[key] = (r, c)
    # upstream neighbour (seed) = the inflowing cell with largest upstream area
    idx_ds = fl.idxs_ds.reshape(-1)
    seeds = {}
    cand = list(out.values())
    flat = {r * W + c for r, c in cand}
    ups = np.nonzero(np.isin(idx_ds, list(flat)))[0]
    for u in ups:
        d = int(idx_ds[u])
        if d == u:
            continue
        ur, uc = divmod(int(u), W)
        if d not in seeds or up[ur, uc] > up[seeds[d]]:
            seeds[d] = (ur, uc)
    return [(rc, seeds.get(rc[0] * W + rc[1]), float(up[rc])) for rc in cand]


def evaluate_site(win, dam_rc, seed, heights, groups, min_maf):
    """Impound at all heights (descending, stops when < min storage). Returns dict or None."""
    base = float(win.z[dam_rc])
    if not np.isfinite(base):
        return None
    out = {}
    # cheap upper bound at max height: unconstrained flood volume behind the dam (ignores leaks)
    Hmax = max(heights)
    ax = cross_valley_axis(win.z, *dam_rc, base + Hmax, win.res)
    if ax is None:
        return None
    sd = seed if seed is not None else upstream_seed(win.z, *dam_rc, ax, base + Hmax)
    if sd is None:
        return None
    pm = pool_mask(win.z, sd, base + Hmax, axis_cells(win.z.shape, ax["p0"], ax["p1"]))
    if not escapes(pm, win.z):
        ub = (np.where(pm, base + Hmax - win.z, 0).sum() * FT * win.cell_m2 / AF_M3) / 1e6
        if ub < min_maf:
            return None
    maxfill = hub_param("max_dam_fill_myd3") * 1e6
    maxh = hub_param("max_dam_height_ft")
    for H in sorted(heights, reverse=True):
        res = impound(win, dam_rc, base + H, seed=seed, max_dikes=2)
        if res is None or res["volume_maf"] < min_maf or res["edge_leak"]:
            break
        if res["dam_fill_yd3"] + res["dike_fill_yd3"] > maxfill:
            continue  # larger than any embankment built (Tarbela ~160 Myd3); try lower heights
        if res["structural_height_ft"] > maxh + 0.5:
            continue  # axis crosses ground below the dam point: true max section > hub.max_dam_height_ft (F2-08)
        out[H] = res
    if not out:
        return None
    Hd = min(out)  # design: lowest dam height reaching min storage
    return dict(base_ft=base, results=out, design_H=Hd)


def prescore(crest_ft, n_basins, tunnel_km, dam_h_ft, faults, storage_maf, fill_myd3=0.0):
    """Simple pre-score in [0,1]. Weights/forms are Agent-B assumptions (notes/B_NOTES.md).

    0.25 elevation (linear 4,500->8,000 ft, mild penalty above) + 0.25 river-reachable targets (/4)
    + 0.15 tunnel 1/(1+km/10) + 0.15 dam (half height, half fill 1/(1+Myd3/30)) + 0.10 seismic
    1/(1+n/3) + 0.10 storage log10(MAF) (1->0, 10->1).
    """
    e = np.clip((crest_ft - 4500.0) / 3500.0, 0, 1) - np.clip((crest_ft - 8000.0) / 4000.0, 0, 0.5)
    nb = min(n_basins, 4) / 4.0
    tk = 1.0 / (1.0 + (0 if not np.isfinite(tunnel_km) else tunnel_km) / 10.0) if np.isfinite(tunnel_km) else 0.0
    dh = 0.5 * (1.0 - dam_h_ft / 300.0 * 0.8) + 0.5 / (1.0 + max(fill_myd3, 0.0) / 30.0)
    sz = 1.0 / (1.0 + max(faults, 0) / 3.0)
    st = np.clip(np.log10(max(storage_maf, 1e-3)) / 1.0, 0, 1)  # 1 MAF -> 0, 10 MAF -> 1
    return float(0.25 * e + 0.25 * nb + 0.15 * tk + 0.15 * dh + 0.10 * sz + 0.10 * st)


def search_sites(dem_path, center_lonlat, search_radius_km=None, window_km=35.0, heights=None,
                 min_maf=None, max_keep=3, label=""):
    """Discover dam sites on streams within search_radius_km of center. Returns list of site dicts."""
    heights = dam_heights() if heights is None else heights
    min_maf = hub_param("min_storage_maf") if min_maf is None else min_maf
    search_radius_km = hub_param("search_radius_km") if search_radius_km is None else search_radius_km
    win = read_window(dem_path, center_lonlat, window_km)
    groups = huc2_raster(win)
    crc = win.rc(*center_lonlat)
    cands = _stream_candidates(win, crc, search_radius_km)
    sites = []
    for rc, seed, upa in cands:
        ev = evaluate_site(win, rc, seed, heights, groups, min_maf)
        if ev is None:
            continue
        lon, lat = win.lonlat(*rc)
        fc = fault_count(lon, lat)
        best = None
        for H, res in ev["results"].items():  # design height = best pre-score among heights >= min storage
            d = describe_site(win, res, rc, groups)
            sc = prescore(res["level_ft"], len(d["basins_reached"]), d["tunnel_km"], res["structural_height_ft"], fc,
                          res["volume_maf"], (res["dam_fill_yd3"] + res["dike_fill_yd3"]) / 1e6)
            if best is None or sc > best[0]:
                best = (sc, H, res, d)
        sc, H, res, d = best
        sites.append(dict(lon=lon, lat=lat, rc=rc, seed=seed, upstream_km2=upa, base_ft=ev["base_ft"],
                          design_H=H, crest_ft=ev["base_ft"] + H, res=res, desc=d, faults=fc,
                          prescore=sc, curve=ev["results"], win=win, label=label))
    # dedupe: pools overlapping > 30% -> keep higher score
    sites.sort(key=lambda s: -s["prescore"])
    kept = []
    for s in sites:
        if any((s["res"]["pool"] & k["res"]["pool"]).sum() > 0.3 * min(s["res"]["pool"].sum(),
               k["res"]["pool"].sum()) for k in kept):
            continue
        kept.append(s)
        if len(kept) >= max_keep:
            break
    return kept


# ---------------------------------------------------------------- outputs
def _site_curve_df(site, heights):
    win, rows = site["win"], []
    side = site["desc"]["side"]
    for H in heights:
        crest = site["base_ft"] + H
        res = site["curve"].get(H)
        if res is None:
            res = impound(win, site["rc"], crest, seed=site["seed"], max_dikes=2)
        rows.append(_curve_row(win, site["rc"], site["base_ft"], H, crest, res, side=side))
    return pd.DataFrame(rows)


def _feature(cid, name, kind, lon, lat, spill, H, crest, curve_row, desc, faults, notes, extra=None):
    nominal_h = H
    if pd.notna(curve_row.get("foundation_ft", np.nan)):  # structural height / foundation on the axis (F2-08)
        spill, H = float(curve_row["foundation_ft"]), round(float(curve_row["dam_height_ft"]), 1)
    props = dict(id=cid, name=name, kind=kind, lon=round(lon, 5), lat=round(lat, 5),
                 spill_elev_ft=round(spill, 1), dam_height_ft=H, crest_elev_ft=round(crest, 1),
                 storage_maf=round(float(curve_row["volume_maf"]), 3),
                 area_acres=round(float(curve_row["area_acres"]), 0),
                 storage_gwh=round(float(curve_row["storage_gwh"]), 1),
                 basins_reached=";".join(desc["basins_reached"]),
                 tunnel_km_est=None if not np.isfinite(desc["tunnel_km"]) else round(desc["tunnel_km"], 2),
                 notes=notes,
                 water_level_ft=round(float(curve_row["water_level_ft"]), 1),
                 mol_ft=round(float(desc["mol_ft"]), 1),
                 storage_gwh_powell=round(float(curve_row.get("storage_gwh_powell", np.nan)), 1),
                 storage_gwh_gsl=round(float(curve_row.get("storage_gwh_gsl", np.nan)), 1),
                 storage_gwh_net=round(float(curve_row.get("storage_gwh_net", np.nan)), 1),
                 dam_fill_myd3=round(float(curve_row.get("dam_fill_yd3", np.nan)) / 1e6, 2),
                 dike_fill_myd3=round(float(curve_row.get("dike_fill_yd3", 0) or 0) / 1e6, 2),
                 n_dikes=int(curve_row.get("n_dikes", 0) or 0),
                 huc2=desc.get("huc2"), huc4=desc.get("huc4"), side=desc.get("side"),
                 divide_outlet_ft=None if not np.isfinite(desc.get("divide_outlet_ft", np.nan))
                 else round(float(desc["divide_outlet_ft"]), 1),
                 qfaults_within_buffer=faults,
                 gravity=json.dumps({g["dest_id"]: g["mode"] for g in desc["gravity"]}),
                 tunnel_exit_lon=desc.get("tunnel_exit_lon"), tunnel_exit_lat=desc.get("tunnel_exit_lat"),
                 dem="dem_region_90m.tif (3DEP, 90 m)",
                 nominal_height_ft=nominal_h,
                 active_storage_maf=None if pd.isna(curve_row.get("active_maf", np.nan))
                 else round(float(curve_row["active_maf"]), 3),
                 tailwater_ft=None if pd.isna(curve_row.get("tailwater_ft", np.nan))
                 else round(float(curve_row["tailwater_ft"]), 1))
    if extra:
        props.update(extra)
    return {"type": "Feature", "geometry": {"type": "Point", "coordinates": [lon, lat]}, "properties": props}


B1_DAM = (-111.4844, 36.9375)
B1_POOL_FT, B1_MOL_FT, B1_MAF, B1_ACRES, B1_REF_FT = 3700.0, 3490.0, 25.16, 161390.0, 1220.0


def b1_storage(dem_path=DEM90):
    """Lake Powell active storage (3,490 -> 3,700 ft) and its ideal energy over the head to Lake Mead
    (1,220 ft). No bathymetry: power-law hypsometry from V = 25.16 MAF, A = 161,390 ac and depth to the
    DEM tailwater (F1-11). Tailwater = 90 m DEM min within 270 m of the dam (F1-13)."""
    win = read_window(dem_path, B1_DAM, 3)
    tw = tailwater_ft(win.z, win.rc(*B1_DAM))
    v, e = powerlaw_band(B1_MAF, B1_ACRES, B1_POOL_FT - tw, tw, B1_MOL_FT, B1_POOL_FT, B1_REF_FT)
    return dict(active_maf=v, storage_gwh=e, tailwater_ft=tw)


def build_named_H1(dem_path=DEM90):
    """H1 Strawberry Reservoir / Soldier Creek Dam (existing; raise scenarios).

    Dam location located from DEM: outflow of the flat 7,600 ft water surface into Strawberry River
    canyon ~(-111.028, 40.135). Base (streambed below dam) from DEM. Existing capacity 1,106,500 AF at
    7,602.4 ft (USBR). Heights = total dam height above streambed; the DEM volume above the existing
    water surface is added to the existing capacity.
    """
    dam = (-111.0277, 40.1352)
    upstream = (-111.045, 40.146)  # water cell on DEM flat surface
    existing_pool, existing_maf = 7602.4, 1.1065
    existing_mol = 7525.0  # USBR top of inactive conservation pool
    win = read_window(dem_path, dam, 30)
    r, c = win.rc(*dam)
    # streambed just below dam: min within 1 km downstream band
    base = float(np.nanmin(win.z[r - 8:r + 9, c - 8:c + 9]))
    heights = [existing_pool - base] + [existing_pool - base + d for d in (20, 50, 100, 150)]
    rows, ress = [], []
    seed = win.rc(*upstream)
    groups = huc2_raster(win)
    for H in heights:
        crest = base + H
        res = impound(win, (r, c), crest, seed=seed, existing_pool_ft=existing_pool)
        rows.append(_curve_row(win, (r, c), base, round(H, 1), crest, res, existing_pool, existing_maf,
                               side="colorado", mol_ft_override=existing_mol))
        ress.append(res)
    df = pd.DataFrame(rows)
    # existing-pool row: DEM water surface is ~7,600 ft so DEM increment ~0
    return dict(win=win, rc=(r, c), base=base, curve=df, results=ress, groups=groups, dam=dam)


def run_all(dem_path=DEM90, n_saddles=400, workers=4, verbose=True, saddle_ids=None):
    """Build H1, H2, B1 and discover D1..D5. saddle_ids: restrict discovery to these saddles."""
    import geopandas as gpd
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    P = load_params()
    heights = dam_heights()
    feats, summ = [], []

    def log(*a):
        if verbose:
            print(*a, flush=True)

    # ---------- H1 Strawberry
    h1 = build_named_H1(dem_path)
    df = h1["curve"]
    df[["dam_height_ft", "crest_elev_ft", "area_acres", "volume_maf", "storage_gwh"] +
       [c for c in df.columns if c not in ("dam_height_ft", "crest_elev_ft", "area_acres", "volume_maf",
                                           "storage_gwh")]].to_csv(OUT_DIR / "H1_curve.csv", index=False)
    i_ex = 0
    d1 = describe_site(h1["win"], h1["results"][i_ex], h1["rc"], h1["groups"], mol_ft=7525.0)
    lon, lat = h1["dam"]
    fc = fault_count(lon, lat)
    row = df.iloc[i_ex]
    feats.append(_feature("H1", "Strawberry Reservoir (Soldier Creek Dam), UT", "named", lon, lat, h1["base"],
                          round(float(row.dam_height_ft), 1), float(row.crest_elev_ft), row, d1, fc,
                          "existing pool 7,602.4 ft, 1,106,500 AF (USBR); dam located from DEM at reservoir "
                          "outflow (task coord 40.18N,-111.13W is mid-reservoir). Raises in H1_curve.csv. "
                          "Strawberry & Syar tunnels already cross to Great Basin (Diamond Fork).",
                          extra=dict(prescore=prescore(float(row.water_level_ft), len(d1["basins_reached"]),
                                                       d1["tunnel_km"], 0.0, fc, float(row.volume_maf)))))
    summ.append(_summary_row(feats[-1], d1))
    log("H1", feats[-1]["properties"])

    # ---------- H2 Long Valley Junction neighbourhood
    lvj = (-112.53, 37.47)
    h2s = search_sites(dem_path, lvj, search_radius_km=20.0, window_km=40.0, heights=heights, max_keep=3,
                       label="H2")
    if h2s:
        s = h2s[0]
        feats.append(_site_feature("H2", "Virgin/Kanab–Sevier divide near Long Valley Junction, UT", "named",
                                   s, heights, f"best of {len(h2s)} sites within 20 km of LVJ; LVJ DEM "
                                   f"{sample_elev_ft(*lvj, dem_path):.0f} ft"))
        summ.append(_summary_row(feats[-1], s["desc"]))
        for k, alt in enumerate(h2s[1:], 1):
            feats.append(_site_feature(f"H2alt{k}", f"H2 alternative {k}", "named", alt, heights,
                                       "alternative near LVJ"))
            summ.append(_summary_row(feats[-1], alt["desc"]))
        log("H2", feats[-len(h2s)]["properties"])
    else:
        log("H2: no site >= min storage found")

    # ---------- B1 Lake Powell baseline
    b1 = b1_storage(dem_path)
    pd.DataFrame([dict(dam_height_ft=710, crest_elev_ft=3700.0, area_acres=161390, volume_maf=25.16,
                       storage_gwh=b1["storage_gwh"], active_maf=b1["active_maf"], mol_ft=3490.0,
                       tailwater_ft=b1["tailwater_ft"],
                       note="USGS SIR 2022-5017: 25.16 MAF at 3,702.91 ft NAVD88 (2018); dam height 710 ft "
                            "(USBR); area ~161,390 ac at full pool (USBR, approx); storage_gwh = active pool "
                            "3,490-3,700 ft (power-law hypsometry from V, A, depth to tailwater) x head to Lake "
                            "Mead 1,220 ft; tailwater = 90 m DEM min within 270 m of the dam")]
                 ).to_csv(OUT_DIR / "B1_curve.csv", index=False)
    b1desc = dict(basins_reached=["LAKE_MEAD"], tunnel_km=float("nan"), mol_ft=3490.0, huc2="14", huc4="1407",
                  side="colorado", divide_outlet_ft=np.nan,
                  gravity=gravity_table([dict(lon=-111.4844, lat=36.9375, huc4="1501", group="colorado",
                                              kind="Glen Canyon Dam")], 3490.0, float("nan"), "colorado"))
    b1_level = float(val(P.get("demand", {}).get("lake_powell_operating_elev_ft", 3600.0)))  # = LAKE_POWELL dest (F1-12)
    b1row = dict(volume_maf=25.16, area_acres=161390, storage_gwh=b1["storage_gwh"], water_level_ft=b1_level,
                 storage_gwh_powell=0.0, storage_gwh_gsl=0.0, storage_gwh_net=b1["storage_gwh"] * turbine_eff(),
                 dam_fill_yd3=np.nan, n_dikes=0, active_maf=b1["active_maf"], tailwater_ft=b1["tailwater_ft"])
    feats.append(_feature("B1", "Lake Powell (Glen Canyon Dam) baseline", "baseline", -111.4844, 36.9375,
                          2990.0, 710, 3700.0, b1row, b1desc, fault_count(-111.4844, 36.9375),
                          "existing; storage USGS SIR 2022-5017; MOL = min power pool 3,490 ft; storage_gwh = active "
                          "pool 3,490-3,700 ft x head to Lake Mead 1,220 ft; water_level_ft = operating pool (params "
                          "demand.lake_powell_operating_elev_ft, same as the LAKE_POWELL destination); Great Basin "
                          "targets unreachable by gravity (all above)."))
    summ.append(_summary_row(feats[-1], b1desc))

    # ---------- discovery along divide
    div = DATA_PROC / "divide_colorado_greatbasin.geojson"
    sad = find_saddles(dem_path, div, bbox_lonlat=P["regions"]["hub_search_bbox_lonlat"],
                       elev_range_ft=(5000.0, 10500.0))
    sad.drop(columns="geometry").to_csv(OUT_DIR / "saddles_colorado_greatbasin.csv", index=False)
    log(f"{len(sad)} saddles on Colorado/GB divide")
    try:
        oth = find_saddles(dem_path, DATA_PROC / "divide_other.geojson",
                           bbox_lonlat=P["regions"]["hub_search_bbox_lonlat"], elev_range_ft=(3000.0, 12000.0))
        oth.drop(columns="geometry").to_csv(OUT_DIR / "saddles_other_divides.csv", index=False)
    except Exception as e:  # report only
        log("other divides failed:", e)
    # choose saddles: prominence-ranked, favour 6,000-9,000 ft
    sad = sad.assign(rank_key=sad.prominence_ft * np.where(sad.elev_ft.between(6000, 9000), 1.0, 0.5))
    pick = sad.sort_values("rank_key", ascending=False).head(n_saddles)
    import pickle
    from .config import DATA_RAW
    cache = DATA_RAW / "cache" / "B_found.pkl"
    if saddle_ids == "cache" and cache.exists():  # re-rank previous discovery run without recomputing
        found = pickle.load(open(cache, "rb"))
        pick = pick.iloc[0:0]
    elif saddle_ids is not None:
        pick = pick[pick.saddle_id.isin(set(saddle_ids))]
    if saddle_ids != "cache":
        found = []
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(workers) as ex:
        futs = {ex.submit(_search_worker, str(dem_path), (r.lon, r.lat), r.saddle_id): r.saddle_id
                for r in pick.itertuples()}
        for f in futs:
            try:
                res = f.result()
            except Exception as e:
                log("saddle", futs[f], "failed", e)
                continue
            found += res
            log(futs[f], len(res), "sites")
    (DATA_RAW / "cache").mkdir(parents=True, exist_ok=True)
    with open(DATA_RAW / "cache" / "B_found.pkl", "wb") as fh:
        pickle.dump(found, fh)
    pd.DataFrame([{k: v for k, v in s.items() if k not in ("curve_df", "feature", "summary")} for s in found]
                 ).sort_values("prescore", ascending=False).to_csv(OUT_DIR / "discovered_all.csv", index=False)
    # rank, exclude near H1/H2 and duplicates (15 km)
    taken = [(f["properties"]["lon"], f["properties"]["lat"]) for f in feats]
    n_named = len(taken)
    found.sort(key=lambda s: -s["prescore"])
    k = 0
    for s in found:
        lim = [hub_param("named_exclusion_km")] * n_named + [15.0] * (len(taken) - n_named)
        if any(_km(s["lon"], s["lat"], a, b) < L for (a, b), L in zip(taken, lim)):
            continue
        k += 1
        cid = f"D{k}"
        s["curve_df"].to_csv(OUT_DIR / f"{cid}_curve.csv", index=False)
        feats.append(s["feature"] | {"properties": s["feature"]["properties"] | {"id": cid}})
        summ.append(s["summary"] | {"id": cid})
        taken.append((s["lon"], s["lat"]))
        if k >= 5:
            break
    # H2 curves
    for f in feats:
        pass
    gj = {"type": "FeatureCollection", "name": "candidates", "crs": {"type": "name", "properties": {
        "name": "urn:ogc:def:crs:OGC:1.3:CRS84"}}, "features": feats}
    (DATA_PROC / "candidates.geojson").write_text(json.dumps(gj, indent=1, default=_json_default))
    pd.DataFrame(summ).to_csv(DATA_PROC / "candidates_summary.csv", index=False)
    return feats


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return str(o)


def _km(lon1, lat1, lon2, lat2):
    x1, y1 = to_xy(lon1, lat1)
    x2, y2 = to_xy(lon2, lat2)
    return math.hypot(x1 - x2, y1 - y2) / 1000


def _site_feature(cid, name, kind, s, heights, notes):
    cdf = _site_curve_df(s, heights)
    cdf.to_csv(OUT_DIR / f"{cid}_curve.csv", index=False)
    row = cdf[cdf.nominal_height_ft == s["design_H"]].iloc[0]
    dikes = s["res"]["dikes"]
    nt = (f"{notes}; design H = best pre-score among {heights} ft with >= {hub_param('min_storage_maf')} MAF; "
          f"{len(dikes)} saddle dike(s) max {max([d['height_ft'] for d in dikes], default=0):.0f} ft; "
          f"basin {s['desc'].get('huc4')} {s['desc'].get('huc4_name')}")
    return _feature(cid, name, kind, s["lon"], s["lat"], s["base_ft"], s["design_H"], s["crest_ft"], row,
                    s["desc"], s["faults"], nt, extra=dict(prescore=round(s["prescore"], 3)))


def _summary_row(feat, desc):
    p = dict(feat["properties"])
    for g in desc["gravity"]:
        p[f"to_{g['dest_id']}"] = g["mode"] + (f" ({g['via']})" if g["via"] else "")
    p.pop("gravity", None)
    return p


def _existing_lake_flag(z, pool, min_acres=200.0):
    """Acres of the largest perfectly flat (+-0.5 ft) patch in the pool: likely an existing lake surface."""
    zz = np.where(pool, np.round(np.nan_to_num(z, nan=0) * 2) / 2, np.nan)
    vals, cnt = np.unique(zz[pool], return_counts=True)
    if not cnt.size:
        return 0
    lab, _ = ndi.label(pool & (zz == vals[np.argmax(cnt)]), CROSS)
    big = np.bincount(lab.ravel())[1:].max(initial=0) * 90.0 * 90.0 / ACRE_M2
    return int(big) if big >= min_acres else 0


def _search_worker(dem_path, lonlat, sid):
    """Process-pool worker: returns picklable site summaries (feature, summary, curve df)."""
    sites = search_sites(dem_path, lonlat, window_km=35.0, max_keep=2, label=sid)
    out = []
    heights = dam_heights()
    for j, s in enumerate(sites):
        tmp_id = f"{sid}_{j}"
        cdf = _site_curve_df(s, heights)
        row = cdf[cdf.nominal_height_ft == s["design_H"]].iloc[0]
        dikes = s["res"]["dikes"]
        flat = _existing_lake_flag(s["win"].z, s["res"]["pool"])
        nt = (f"{'EXISTING LAKE SURFACE IN POOL (' + str(flat) + ' ac flat; DEM has no bathymetry, volume below it excluded); ' if flat else ''}"
              f"discovered near divide saddle {sid}; design H = best pre-score dam height with >= "
              f"{hub_param('min_storage_maf')} MAF; {len(dikes)} saddle dike(s) max "
              f"{max([d['height_ft'] for d in dikes], default=0):.0f} ft; basin {s['desc'].get('huc4')} "
              f"{s['desc'].get('huc4_name')}")
        feat = _feature(tmp_id, f"Discovered site near {sid} ({s['desc'].get('huc4_name')})", "discovered",
                        s["lon"], s["lat"], s["base_ft"], s["design_H"], s["crest_ft"], row, s["desc"],
                        s["faults"], nt, extra=dict(prescore=round(s["prescore"], 3), saddle=sid))
        out.append(dict(lon=s["lon"], lat=s["lat"], prescore=s["prescore"], saddle=sid, design_H=s["design_H"],
                        crest_ft=s["crest_ft"], storage_maf=float(row.volume_maf), tunnel_km=s["desc"]["tunnel_km"],
                        basins=";".join(s["desc"]["basins_reached"]), faults=s["faults"],
                        feature=feat, summary=_summary_row(feat, s["desc"]), curve_df=cdf))
    return out




# ---------------------------------------------------------------- 30 m refinement
SITE_DEMS = {"H1": ((-111.40, 39.95, -110.75, 40.40), "site_H1_30m.tif"),
             "H2": ((-112.80, 37.35, -112.15, 37.85), "site_H2_30m.tif")}


def refine_30m(cid, dam_lonlat, base_ft=None, heights=None, upstream_lonlat=None, existing_pool_ft=None,
               existing_volume_maf=0.0, side=None, fetch=True):
    """Recompute a stage curve on a 3DEP 30 m DEM (fetched to data/raw/dem/) -> <id>_curve_30m.csv."""
    from .config import DATA_RAW
    bbox, name = SITE_DEMS[cid]
    p = DATA_RAW / "dem" / name
    if not p.exists():
        if not fetch:
            return None
        fetch_dem(bbox, 30, p)
    win = read_window(p, dam_lonlat, 25)
    r, c = win.rc(*dam_lonlat)
    if base_ft is None:
        k = 8  # +-240 m
        sub = win.z[r - k:r + k + 1, c - k:c + k + 1]
        base_ft = float(np.nanmin(sub))
    df = reservoir_curve(p, dam_lonlat, base_ft, heights, upstream_lonlat=upstream_lonlat, radius_km=25,
                         existing_pool_ft=existing_pool_ft, existing_volume_maf=existing_volume_maf, side=side)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df.assign(dem="3DEP 30 m").to_csv(OUT_DIR / f"{cid}_curve_30m.csv", index=False)
    return df


def refine_named(fetch=True):
    """30 m (3DEP) stage curves for H1 and H2 -> candidates/H1_curve_30m.csv, H2_curve_30m.csv."""
    gj = json.loads((DATA_PROC / "candidates.geojson").read_text())
    P = {f["properties"]["id"]: f["properties"] for f in gj["features"]}
    out = {}
    if "H1" in P:
        h = pd.read_csv(OUT_DIR / "H1_curve.csv")
        out["H1"] = refine_30m("H1", (P["H1"]["lon"], P["H1"]["lat"]), base_ft=P["H1"]["spill_elev_ft"],
                               heights=list(h.dam_height_ft), upstream_lonlat=(-111.045, 40.146),
                               existing_pool_ft=7602.4, existing_volume_maf=1.1065, side="colorado", fetch=fetch)
        if out["H1"] is not None:  # MOL = USBR top of inactive pool (no bathymetry in DEM)
            out["H1"]["mol_ft"] = 7525.0
            out["H1"].assign(dem="3DEP 30 m").to_csv(OUT_DIR / "H1_curve_30m.csv", index=False)
    if "H2" in P:
        out["H2"] = refine_30m("H2", (P["H2"]["lon"], P["H2"]["lat"]), base_ft=P["H2"]["spill_elev_ft"],
                               heights=dam_heights(), side=P["H2"].get("side", "greatbasin"), fetch=fetch)
    return out


if __name__ == "__main__":
    run_all()
    refine_named()
