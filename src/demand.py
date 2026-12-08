"""demand — destinations, terminal-lake sizing, salinity mass balance (Agent D).

API (INTERFACES.md):
    load_destinations() -> pd.DataFrame
    lake_steady_inflow_maf(area_sqmi, net_evap_ft) -> float
    lake_fill_maf(area_sqmi, avg_depth_ft) -> float
    salinity_trajectory(area_sqmi, depth_ft, inflow_maf, inflow_tds_mg_l, years, ...) -> pd.DataFrame
    years_to_double(...) -> float
Extras: years_to_reach, brine_per_af, gsl_salinity_headroom, basin_hypsometry, build_all().
Run `python -m src.demand` to regenerate data/processed/{destinations,lake_scenarios,salinity_scenarios}.csv.
Sources: data/SOURCES.md "## Agent D sources"; notes/D_NOTES.md.
"""
from __future__ import annotations

import heapq
from pathlib import Path

import numpy as np
import pandas as pd

from src.config import ACRE_M2, AF_M3, DATA_PROC, DATA_RAW, FT, SQMI_M2, load_params, val

ACRES_PER_SQMI = SQMI_M2 / ACRE_M2          # 640
DEM_PATH = DATA_PROC / "dem_region_270m.tif"
GSL_DIR = DATA_RAW / "gsl"


def _p(path: list[str], default):
    """Read params.yaml entry with fallback default (for params proposed but not yet added)."""
    try:
        d = load_params()
        for k in path:
            d = d[k]
        return val(d)
    except (KeyError, TypeError, FileNotFoundError):
        return default


SEAWATER_TDS = _p(["lakes", "seawater_tds_mg_l"], 35000.0)          # mg/L
DESAL_TDS = _p(["lakes", "desal_product_tds_mg_l"], 300.0)          # mg/L
RECOVERY = _p(["desal", "recovery_ratio"], 0.45)                    # -
HALITE_SAT_MG_L = (float(_p(["lakes", "halite_saturation_mg_l", "low"], 317_000.0)),
                   float(_p(["lakes", "halite_saturation_mg_l", "high"], 330_000.0)))
# mg/L of SOLUTION: NaCl saturation 26.4 wt% x brine density ~1.20 kg/L = 317 g/L; GSL north arm at saturation
# ~330 g/L (gsl_status.csv). Fix round 1 (F3-14): was 260-300 "mg/L" (a g/kg-type value).
HALITE_COLS = tuple(f"yrs_to_halite_{int(round(v / 1000))}g_l" for v in HALITE_SAT_MG_L)

# ---------------------------------------------------------------- demands
# low / central / high in MAF/yr. src = key in data/SOURCES.md (Agent D section).
DEMANDS = {
    "colorado_gap": dict(low=1.2, central=2.5, high=4.1, src="D1,D2,D3",
                         note="low = LB structural deficit ~1.2; high = 16.5 (7.5 UB + 7.5 LB + 1.5 MX) - 12.4 post-2000 natural flow; "
                              "central = recent basin depletions incl. reservoir evap (~14.5-15) minus ~12.4-12.5"),
    "az_gw": dict(low=0.5, central=1.0, high=1.5, src="D4,D5",
                  note="Phoenix AMA running-avg overdraft 0.114 MAF/yr (WRRC); AMAs+non-AMA (Willcox, Harquahala, Ranegras...) "
                       "est. statewide; 1968 peak 2.5 MAF/yr. Overlaps CAP shortage (part of Colorado gap)."),
    "nm_gw": dict(low=0.1, central=0.3, high=0.5, src="D6", note="Rio Grande/Middle+Lower RG/Estancia; excludes Ogallala (E NM). ESTIMATE"),
    "nv_gw": dict(low=0.1, central=0.2, high=0.3, src="D7", note="pumping > perennial yield: Diamond Valley, Pahrump, Amargosa, Humboldt. ESTIMATE"),
    "ut_gw": dict(low=0.05, central=0.1, high=0.2, src="D8", note="Beryl-Enterprise, Cedar Valley, Pahvant, Milford. ESTIMATE"),
    "gsl": dict(low=0.25, central=0.8, high=1.0, src="D9,D10",
                note="Strike Team: 0.471 (30-yr, 2023), 0.77-0.80 (to hold 4,198 ft by ~2054-55, 2024-26); 0.25 stops decline"),
    "central_valley": dict(low=1.4, central=1.9, high=2.0, src="D11,D12", note="CVHM ~1.4 (1962-2003); DWR/PPIC ~1.8-2.0"),
    "socal_coast": dict(low=0.3, central=0.5, high=1.0, src="D13",
                        note="PLACEHOLDER: SWP/Delta-import reliability shortfall for MWD/SDCWA; coastal desal"),
}


def _sample_dem_ft(lon: float, lat: float, path: Path = DEM_PATH) -> float | None:
    """Elevation (ft) at lon/lat from regional DEM (EPSG:5070, metres). None if DEM absent/nodata."""
    if not Path(path).exists():
        return None
    try:
        import rasterio
        from pyproj import Transformer
        with rasterio.open(path) as r:
            x, y = Transformer.from_crs("EPSG:4326", r.crs, always_xy=True).transform(lon, lat)
            v = float(next(r.sample([(x, y)]))[0])
            if r.nodata is not None and v == r.nodata:
                return None
            return v / FT
    except Exception:
        return None


# id, name, lon, lat, known_elev_ft, elev_mode, demand_key/share or explicit maf, kind, basin, served_by, note
# elev_mode: "pool" = operating water surface (destination head) used as elev_ft; "dem" = ground at delivery point.
_DEST = [
    ("LAKE_POWELL", "Lake Powell (Wahweap / Glen Canyon Dam)", -111.49, 36.94, "powell_op", "pool", ("colorado_gap", 0.4),
     "reservoir", "colorado", "hub", "operating pool 3,600 ft (params demand.lake_powell_operating_elev_ft; min power "
     "pool 3,490; full 3,700); same level as hub B1 (F1-12); 40% of Colorado gap"),
    ("LAKE_MEAD", "Lake Mead (Boulder Basin / Hoover)", -114.74, 36.02, 1150, "pool", ("colorado_gap", 0.6),
     "reservoir", "colorado", "hub", "operating 1,150 ft chosen (range 1,100-1,220; full 1,229); 60% of Colorado gap (LB deficit)"),
    ("CAP_PHOENIX_TUCSON", "CAP / Phoenix AMA (delivery at Phoenix)", -112.07, 33.45, 1100, "dem", ("az_gw", 1.0),
     "groundwater", "colorado", "hub", "delivered direct to Phoenix (~1,100 ft) not Havasu (450 ft): keeps head; Tucson share via CAP pumps"),
    ("NM_GW", "Middle Rio Grande / Albuquerque", -106.65, 35.08, 5000, "dem", ("nm_gw", 1.0),
     "groundwater", "rio_grande", "hub", "single delivery point for central NM aquifers"),
    ("NV_GW", "Central NV (Diamond Valley / Eureka)", -115.95, 39.75, 5800, "dem", ("nv_gw", 1.0),
     "groundwater", "great_basin", "hub", "representative point; Las Vegas valley GW now near balance (artificial recharge)"),
    ("UT_GW", "Escalante Valley (Beryl-Enterprise) / Cedar Valley", -113.35, 37.85, 5150, "dem", ("ut_gw", 1.0),
     "groundwater", "great_basin", "hub", "Wasatch Front alternative ~4,300-4,500 ft"),
    ("GREAT_SALT_LAKE", "Great Salt Lake (south arm)", -112.50, 41.00, "gsl_navd88", "pool", ("gsl", 1.0),
     "terminal_lake", "great_basin", "hub", "target 4,198 ft NGVD29 (bottom of healthy range 4,198-4,205) = "
     "4,201.48 ft NAVD88 (+ lakes.gsl_datum_offset_navd88_minus_ngvd29_ft 3.48; USGS EAV tables)"),
    ("NEVADA_LAKE_CARSON", "New lake: Carson Sink (Lahontan) OPTION", -118.40, 39.80, 3870, "pool", "lake:carson_sink",
     "terminal_lake_option", "great_basin", "hub", "alternative to NEVADA_LAKE_SEVIER; maf = steady evap at params nevada_lake_area_sqmi"),
    ("NEVADA_LAKE_SEVIER", "New lake: Sevier Lake (Bonneville) OPTION", -113.15, 38.90, 4520, "pool", "lake:sevier",
     "terminal_lake_option", "great_basin", "hub", "alternative to NEVADA_LAKE_CARSON; maf = steady evap at params nevada_lake_area_sqmi"),
    ("CENTRAL_VALLEY", "San Joaquin / Tulare (Central Valley)", -119.80, 36.60, 200, "dem", ("central_valley", 1.0),
     "groundwater", "california", "coastal", "Pacific desal is ~100-250 mi and <1,000 ft lift; hub would add >3,000 ft lift"),
    ("SOCAL_COAST", "Coastal Southern California (MWD/SDCWA)", -118.00, 33.90, 100, "dem", ("socal_coast", 1.0),
     "municipal", "california", "coastal", "served directly by coastal desal; hub detour pointless"),
]

# basin-specific net evaporation (ft/yr) = gross free-water-surface evap - precip
NET_EVAP = {
    "carson_sink": dict(gross=4.75, precip=0.42, src="D14,D15",
                        note="NOAA TR-33 map ~55-60 in FWS evap W Nevada; Fallon precip ~5 in"),
    "sevier": dict(gross=4.50, precip=0.70, src="D14,D16", note="NOAA TR-33 ~52-56 in W-central UT; Delta UT precip ~8.5 in"),
    "gsl_desert": dict(gross=4.25, precip=0.45, src="D14,D17", note="GSL net ~3.3-3.8 (Mohammed & Tarboton 2012); Wendover precip ~5 in"),
}
LAKE_BASINS = {   # seed (lon, lat) at basin low point; alias destination
    "carson_sink": dict(seed=(-118.40, 39.80), basin="Lahontan", window_km=180),
    "sevier": dict(seed=(-113.15, 38.90), basin="Bonneville", window_km=220),
    "gsl_desert": dict(seed=(-113.55, 40.80), basin="Bonneville", window_km=180),
}


EVAP_SITE = {"carson_sink": "Carson Sink", "sevier": "Sevier Lake", "gsl_desert": "Great Salt Lake (fresh-water equivalent)"}


def evap_components(basin: str) -> dict:
    """gross, precip, net (ft/yr) + source. Prefers data/processed/evaporation.csv (Agent A) row EVAP_SITE[basin];
    falls back to NET_EVAP (TR-33 map reads)."""
    f = DATA_PROC / "evaporation.csv"
    if f.exists():
        try:
            df = pd.read_csv(f)
            row = df[df["site"].str.lower() == EVAP_SITE.get(basin, basin).lower()]
            if len(row):
                r = row.iloc[0]
                return dict(gross=float(r.gross_evap_ft_yr), precip=float(r.precip_ft_yr), net=float(r.net_ft_yr),
                            src=f"evaporation.csv[{r.site}]: {r.source}")
        except Exception:
            pass
    e = NET_EVAP[basin]
    net = float(_p(["lakes", "net_evap_ft_per_yr_by_basin", basin], e["gross"] - e["precip"]))
    return dict(gross=e["gross"], precip=e["precip"], net=net, src=e["src"] + " " + e["note"])


def net_evap_ft(basin: str) -> float:
    """Net evaporation (gross - precip), ft/yr for a LAKE_BASINS key."""
    return evap_components(basin)["net"]


# ---------------------------------------------------------------- core lake math
def lake_steady_inflow_maf(area_sqmi: float, net_evap_ft: float) -> float:
    """Inflow (MAF/yr) to hold a terminal lake of given area: area x net evaporation."""
    return area_sqmi * ACRES_PER_SQMI * net_evap_ft / 1e6


def lake_fill_maf(area_sqmi: float, avg_depth_ft: float) -> float:
    """Volume (MAF) to fill a lake of given area to given average depth."""
    return area_sqmi * ACRES_PER_SQMI * avg_depth_ft / 1e6


def years_to_reach(target_mg_l: float, c0_mg_l: float, volume_maf: float, inflow_maf: float,
                   inflow_tds_mg_l: float) -> float:
    """Steady-volume terminal lake (inflow = evap, no outflow): C(t) = C0 + Q*Cin*t/V -> t at C=target (yr)."""
    if inflow_maf <= 0 or inflow_tds_mg_l <= 0:
        return float("inf")
    return max(0.0, (target_mg_l - c0_mg_l) * volume_maf / (inflow_maf * inflow_tds_mg_l))


def years_to_double(area_sqmi: float = None, depth_ft: float = None, inflow_tds_mg_l: float = SEAWATER_TDS,
                    net_evap_ft: float = None, c0_mg_l: float | None = None, *, volume_maf: float | None = None,
                    inflow_maf: float | None = None) -> float:
    """Years for steady-state terminal-lake salinity to double from C0 (default C0 = inflow TDS, i.e. lake
    initially filled with inflow water). For C0 = Cin this reduces to V/Q = depth/net_evap."""
    if net_evap_ft is None:
        net_evap_ft = _p(["lakes", "net_evap_ft_per_yr"], 4.0)
    V = volume_maf if volume_maf is not None else lake_fill_maf(area_sqmi, depth_ft)
    Q = inflow_maf if inflow_maf is not None else lake_steady_inflow_maf(area_sqmi, net_evap_ft)
    c0 = inflow_tds_mg_l if c0_mg_l is None else c0_mg_l
    return years_to_reach(2 * c0, c0, V, Q, inflow_tds_mg_l)


def salinity_trajectory(area_sqmi: float, depth_ft: float, inflow_maf: float | None, inflow_tds_mg_l: float,
                        years: float, net_evap_ft: float | None = None, c0_mg_l: float | None = None,
                        fill: bool = False, fill_inflow_maf: float | None = None, area_exp: float = 0.5,
                        dt: float = 0.05) -> pd.DataFrame:
    """Terminal-lake water and salt balance (no outflow, salt conservative).

    fill=False: lake starts full (V = area*depth) at C0 (default = inflow TDS); inflow = evap (steady volume).
    fill=True : lake starts ~empty; inflow = fill_inflow_maf (default 2x steady) until V reaches V_full, then
                inflow drops to steady evap. Area during fill A = A_full*(V/V_full)**area_exp (0.5 = paraboloid basin).
    Returns columns: year, volume_maf, area_sqmi, inflow_maf_yr, evap_maf_yr, salt_mass (mg/L*MAF), tds_mg_l,
                     cum_inflow_maf.
    Salt mass units: mg/L x MAF (1 mg/L*MAF = 1.2335 kt).
    """
    if net_evap_ft is None:
        net_evap_ft = _p(["lakes", "net_evap_ft_per_yr"], 4.0)
    Vf = lake_fill_maf(area_sqmi, depth_ft)
    Qss = lake_steady_inflow_maf(area_sqmi, net_evap_ft)
    if inflow_maf is None:
        inflow_maf = Qss
    n = int(round(years / dt))
    t = np.arange(n + 1) * dt
    V = np.empty(n + 1); M = np.empty(n + 1); A = np.empty(n + 1); Qi = np.empty(n + 1); E = np.empty(n + 1)
    cum = np.zeros(n + 1)
    if fill:
        qfill = fill_inflow_maf if fill_inflow_maf is not None else 2.0 * Qss
        V[0] = 1e-6 * Vf
        M[0] = V[0] * inflow_tds_mg_l
    else:
        V[0] = Vf
        M[0] = Vf * (inflow_tds_mg_l if c0_mg_l is None else c0_mg_l)
    for i in range(n + 1):
        frac = min(V[i] / Vf, 1.0)
        A[i] = area_sqmi * frac ** area_exp if fill else area_sqmi
        E[i] = lake_steady_inflow_maf(A[i], net_evap_ft)
        if fill:
            Qi[i] = qfill if V[i] < Vf * (1 - 1e-9) else E[i]
        else:
            Qi[i] = inflow_maf
        if i == n:
            break
        dV = (Qi[i] - E[i]) * dt
        Vn = V[i] + dV
        q_eff = Qi[i]
        if fill and Vn > Vf:  # only take what is needed to top up
            q_eff = Qi[i] - (Vn - Vf) / dt
            Vn = Vf
        V[i + 1] = max(Vn, 1e-9 * Vf)
        M[i + 1] = M[i] + q_eff * inflow_tds_mg_l * dt
        cum[i + 1] = cum[i] + q_eff * dt
    return pd.DataFrame(dict(year=t, volume_maf=V, area_sqmi=A, inflow_maf_yr=Qi, evap_maf_yr=E,
                             salt_mass=M, tds_mg_l=M / V, cum_inflow_maf=cum))


def _first_year(df: pd.DataFrame, target: float) -> float:
    hit = df.index[df["tds_mg_l"] >= target]
    return float(df.loc[hit[0], "year"]) if len(hit) else float("nan")


# ---------------------------------------------------------------- desal brine
def brine_per_af(recovery: float = RECOVERY, feed_tds: float = SEAWATER_TDS, product_tds: float = DESAL_TDS) -> dict:
    """Per 1 AF of product water: feed AF, brine AF, brine TDS (mg/L), salt in brine (metric t)."""
    feed = 1.0 / recovery
    brine = feed - 1.0
    salt_kg = (feed * feed_tds - product_tds) * AF_M3 / 1000.0   # mg/L = g/m3 -> kg
    return dict(feed_af=feed, brine_af=brine, brine_tds_mg_l=(feed * feed_tds - product_tds) / brine,
                salt_t_per_af_product=salt_kg / 1000.0)


# ---------------------------------------------------------------- Great Salt Lake
def _gsl_status(item: str, default: float) -> float:
    f = DATA_PROC / "gsl_status.csv"
    try:
        d = pd.read_csv(f)
        return float(d.loc[d["item"] == item, "value"].iloc[0])
    except Exception:
        return default


GSL_SOUTH_TDS_MG_L = _gsl_status("gsl_south_arm_salinity_g_l",
                                 _p(["lakes", "gsl_south_arm_tds_mg_l"], 140000.0) / 1000.0) * 1000.0   # mg/L; south arm 2024-25 ~ 120-160 g/L, near healthy 120-150 (UGS/Strike Team)
GSL_TARGET_ELEV_FT = _p(["demand", "great_salt_lake_target_elev_ft"], 4198)


def gsl_stage(elev_ft_ngvd29: float = GSL_TARGET_ELEV_FT, part: str = "south_arm") -> dict:
    """Area (sq mi) and volume (MAF) of GSL part at elevation (ft NGVD29) from USGS 2023 tables (data/raw/gsl);
    fallback: south arm 4,198 ft -> 762 sq mi, 8.50 MAF (same tables)."""
    f = GSL_DIR / f"{part}.csv"
    if f.exists():
        d = pd.read_csv(f, usecols=["elev_ft_NGVD29", "area_mi2", "volume_acreft"])
        d = d.sort_values("elev_ft_NGVD29")
        return dict(area_sqmi=float(np.interp(elev_ft_ngvd29, d.elev_ft_NGVD29, d.area_mi2)),
                    volume_maf=float(np.interp(elev_ft_ngvd29, d.elev_ft_NGVD29, d.volume_acreft)) / 1e6,
                    source="USGS 2023 GSL elevation-area-volume tables (D18)")
    fb = {"south_arm": (761.8, 8.50), "north_arm": (534.0, 4.94), "total": (1422.5, 13.77)}[part]
    return dict(area_sqmi=fb[0], volume_maf=fb[1], source="fallback values from USGS 2023 tables (D18)")


def gsl_salinity_headroom(add_maf_yr: float, add_tds_mg_l: float, rise_frac: float,
                          c0_mg_l: float = GSL_SOUTH_TDS_MG_L, volume_maf: float | None = None) -> float:
    """Years until south-arm TDS rises by rise_frac when add_maf_yr of water at add_tds is added and the lake
    held at constant level (added water evaporates). Salt export to north arm / mineral extraction ignored."""
    V = volume_maf if volume_maf is not None else gsl_stage()["volume_maf"]
    return years_to_reach(c0_mg_l * (1 + rise_frac), c0_mg_l, V, add_maf_yr, add_tds_mg_l)


# ---------------------------------------------------------------- DEM hypsometry
def basin_hypsometry(seed_lonlat, dem_path: Path = DEM_PATH, window_km: float = 200, max_rise_ft: float = 700,
                     step_ft: float = 2.0) -> pd.DataFrame | None:
    """Flood-fill (priority-flood from the basin low point) area/volume vs water-surface elevation.
    Returns DataFrame elev_ft, area_sqmi, volume_maf, touches_edge (spilled to window edge). None if no DEM."""
    if not Path(dem_path).exists():
        return None
    import rasterio
    from pyproj import Transformer
    from rasterio.windows import from_bounds
    with rasterio.open(dem_path) as r:
        x, y = Transformer.from_crs("EPSG:4326", r.crs, always_xy=True).transform(*seed_lonlat)
        h = window_km * 1000
        win = from_bounds(x - h, y - h, x + h, y + h, r.transform).round_offsets().round_lengths()
        z = r.read(1, window=win).astype("float64")
        tr = r.window_transform(win)
        cell_m2 = abs(r.res[0] * r.res[1])
        nod = r.nodata
    z[(z == nod) | ~np.isfinite(z)] = np.nan
    z = z / FT
    row, col = rasterio.transform.rowcol(tr, x, y)
    r0, r1 = max(row - 20, 0), min(row + 21, z.shape[0])
    c0, c1 = max(col - 20, 0), min(col + 21, z.shape[1])
    sub = z[r0:r1, c0:c1]
    k = np.nanargmin(sub)
    sr, sc = r0 + k // sub.shape[1], c0 + k % sub.shape[1]
    zmin = z[sr, sc]
    cap = zmin + max_rise_ft
    ny, nx = z.shape
    level = np.full(z.shape, np.nan)
    seen = np.zeros(z.shape, bool)
    pq = [(zmin, sr, sc)]
    seen[sr, sc] = True
    edge_level = np.inf
    while pq:
        lv, i, j = heapq.heappop(pq)
        if lv > cap:
            break
        level[i, j] = lv
        if (i == 0 or j == 0 or i == ny - 1 or j == nx - 1) and edge_level == np.inf:
            edge_level = lv
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            a, b = i + di, j + dj
            if 0 <= a < ny and 0 <= b < nx and not seen[a, b] and np.isfinite(z[a, b]):
                seen[a, b] = True
                heapq.heappush(pq, (max(lv, z[a, b]), a, b))
    m = np.isfinite(level)
    lv, zz = level[m], z[m]
    elevs = np.arange(np.ceil(zmin), cap + step_ft, step_ft)
    order = np.argsort(lv)
    lv_s, zz_s = lv[order], zz[order]
    cz = np.cumsum(zz_s)
    n = np.searchsorted(lv_s, elevs, side="right")
    area_m2 = n * cell_m2
    vol_m3 = np.where(n > 0, (elevs * n - np.where(n > 0, cz[np.maximum(n - 1, 0)], 0)) * FT * cell_m2, 0.0)
    # floor of the flooded body with the same >=1 sq mi pit rule basin_lake uses for the bed (F3-07 round 2):
    # the ground elevation below which >=1 sq mi of the flooded cells lie (n1-th lowest flooded cell).
    n1 = max(int(np.ceil(SQMI_M2 / cell_m2)), 1)
    floor_at = np.full(len(lv_s), np.nan)            # floor after the first k+1 cells (in flood order) are flooded
    hp: list[float] = []                             # max-heap (negated) of the n1 lowest ground values so far
    for idx, g in enumerate(zz_s):
        if len(hp) < n1:
            heapq.heappush(hp, -g)
        elif g < -hp[0]:
            heapq.heapreplace(hp, -g)
        if len(hp) >= n1:
            floor_at[idx] = -hp[0]
    min_ground = np.where(n >= n1, floor_at[np.maximum(n - 1, 0)], zmin)
    return pd.DataFrame(dict(elev_ft=elevs, area_sqmi=area_m2 / SQMI_M2, volume_maf=vol_m3 / AF_M3 / 1e6,
                             touches_edge=elevs >= edge_level, bed_elev_ft=zmin, min_ground_ft=min_ground))


# ---------------------------------------------------------------- builders
_HYP = {}


def basin_lake(b: str) -> dict:
    """Cached DEM hypsometry of a LAKE_BASINS key: hyp DataFrame, effective bed, spill (first 1-ft step where
    the area jumps > 500 sq mi = merge with a neighbouring basin) or None."""
    if b not in _HYP:
        cfg = LAKE_BASINS[b]
        hyp = basin_hypsometry(cfg["seed"], window_km=cfg["window_km"], max_rise_ft=900 if b == "sevier" else 600,
                               step_ft=1.0)
        bed, spill = np.nan, None
        if hyp is not None:
            bed = float(hyp.elev_ft[hyp.area_sqmi >= 1.0].iloc[0])   # ignores single-cell DEM pits
            j = np.nonzero(np.diff(hyp.area_sqmi.values) > 500)[0]
            if len(j):
                spill = dict(elev=float(hyp.elev_ft.iloc[j[0]]), area=float(hyp.area_sqmi.iloc[j[0]]),
                             vol=float(hyp.volume_maf.iloc[j[0]]))
        _HYP[b] = dict(hyp=hyp, bed=bed, spill=spill)
    return _HYP[b]


def lake_level(b: str, area_sqmi: float) -> dict:
    """Water surface (ft NAVD88) of a standalone terminal lake of `area_sqmi` in basin b, from the DEM
    hypsometry. The area is capped at the basin's max standalone (pre-spill) area. Keys: wse_ft, area_sqmi
    (used), requested_sqmi, capped (bool), max_standalone_sqmi. Fix round 1 (F2-14, F3-08)."""
    L = basin_lake(b)
    hyp, spill = L["hyp"], L["spill"]
    cap = spill["area"] if spill else np.inf
    a = float(min(area_sqmi, cap))
    out = dict(requested_sqmi=float(area_sqmi), area_sqmi=a, capped=bool(area_sqmi > cap + 1e-9),
               max_standalone_sqmi=float(cap), wse_ft=np.nan)
    if hyp is not None and hyp.area_sqmi.max() >= a:
        k = int(np.argmax(hyp.area_sqmi.values >= a - 1e-9))
        if spill and a >= spill["area"] - 1e-9:
            k = int(np.nonzero(hyp.elev_ft.values == spill["elev"])[0][0])
        out["wse_ft"] = float(hyp.elev_ft.iloc[k])
    return out


def _dest_rows(area_sqmi: float) -> list[dict]:
    rows = []
    for (i, name, lon, lat, known, mode, dem_key, kind, basin, served, note) in _DEST:
        dem = _sample_dem_ft(lon, lat)
        lake = None
        if known == "gsl_navd88":
            known = float(GSL_TARGET_ELEV_FT) + float(_p(["lakes", "gsl_datum_offset_navd88_minus_ngvd29_ft"], 3.48))
        elif known == "powell_op":
            known = float(_p(["demand", "lake_powell_operating_elev_ft"], 3600.0))
        if isinstance(dem_key, str):
            lake = lake_level(dem_key.split(":")[1], area_sqmi)
            if np.isfinite(lake["wse_ft"]):
                known = round(lake["wse_ft"], 1)
        if mode == "pool":
            elev, esrc = known, f"operating/target pool (D-notes); DEM={dem:.0f} ft" if dem is not None else "operating/target pool"
        elif dem is not None:
            elev, esrc = round(dem), "DEM dem_region_270m sample"
        else:
            elev, esrc = known, "known value (DEM absent)"
        if isinstance(dem_key, str):
            b = dem_key.split(":")[1]
            a = lake["area_sqmi"]
            maf = lake_steady_inflow_maf(a, net_evap_ft(b))
            src = (f"area {a:.0f} sqmi" + (f" (requested {area_sqmi:.0f}, capped at max standalone "
                                            f"{lake['max_standalone_sqmi']:.0f})" if lake["capped"] else "")
                   + f" x net evap {net_evap_ft(b):.2f} ft/yr ({evap_components(b)['src'][:60]}); elev = DEM "
                   f"hypsometry water surface at that area (src/demand.py lake_level)")
        else:
            key, share = dem_key
            maf = DEMANDS[key]["central"] * share
            d = DEMANDS[key]
            src = f"{key} central {d['central']} (range {d['low']}-{d['high']}) x {share}; {d['src']}"
        rows.append(dict(id=i, name=name, lon=lon, lat=lat, elev_ft=float(elev), maf_yr=round(maf, 3), kind=kind,
                         basin=basin, served_by=served, source=f"{src}; elev: {esrc}; {note}"))
    return rows


def build_destinations(write: bool = True) -> pd.DataFrame:
    area = _p(["demand", "nevada_lake_area_sqmi"], 2000)
    df = pd.DataFrame(_dest_rows(area))
    if write:
        df.to_csv(DATA_PROC / "destinations.csv", index=False)
    return df


def load_destinations() -> pd.DataFrame:
    f = DATA_PROC / "destinations.csv"
    return pd.read_csv(f) if f.exists() else build_destinations(write=False)


def demand_totals(df: pd.DataFrame | None = None) -> dict:
    df = load_destinations() if df is None else df
    base = df[df.kind != "terminal_lake_option"]
    hub = float(base.loc[base.served_by.isin(["hub", "either"]), "maf_yr"].sum())
    coastal = float(base.loc[base.served_by == "coastal", "maf_yr"].sum())
    opt = df[df.kind == "terminal_lake_option"].set_index("id")["maf_yr"].to_dict()
    return dict(hub_maf_yr=hub, coastal_maf_yr=coastal, lake_options_maf_yr=opt)


AREAS = [500, 1000, 2000, 5000]


def build_lake_scenarios(write: bool = True) -> pd.DataFrame:
    gsl_pt = (-112.50, 41.00)
    rows = []
    for b, cfg in LAKE_BASINS.items():
        ec = evap_components(b)
        e = ec["net"]
        L0 = basin_lake(b)
        hyp, bed, spill = L0["hyp"], L0["bed"], L0["spill"]
        for a in AREAS:
            r = dict(basin_key=b, paleo_basin=cfg["basin"], seed_lon=cfg["seed"][0], seed_lat=cfg["seed"][1],
                     area_sqmi=a, gross_evap_ft_yr=ec["gross"], precip_ft_yr=ec["precip"],
                     net_evap_ft_yr=round(e, 2), steady_inflow_maf_yr=round(lake_steady_inflow_maf(a, e), 3),
                     fill_maf_at_50ft=round(lake_fill_maf(a, 50), 2))
            if hyp is not None and hyp.area_sqmi.max() >= a:
                k = int(np.argmax(hyp.area_sqmi.values >= a))
                standalone = spill is None or a <= spill["area"]
                if not standalone and a <= 1.05 * spill["area"]:   # within 5%: report the brim-full pre-spill lake
                    k = int(np.nonzero(hyp.elev_ft.values == spill["elev"])[0][0])
                    standalone = True
                h = hyp.iloc[k]
                r.update(bed_elev_ft=round(bed), wse_ft=float(h.elev_ft),
                         # deepest point of the water body actually modelled (merged body if not standalone; F3-07)
                         max_depth_ft=round(float(h.elev_ft - (bed if standalone else h.min_ground_ft)), 1),
                         avg_depth_ft=round(float(h.volume_maf * 1e6 / (h.area_sqmi * ACRES_PER_SQMI)), 1),
                         dem_volume_maf=round(float(h.volume_maf), 2), dem_area_sqmi=round(float(h.area_sqmi), 0),
                         standalone=bool(standalone), spills_window_edge=bool(h.touches_edge),
                         spill_elev_ft=spill["elev"] if spill else np.nan,
                         max_standalone_area_sqmi=round(spill["area"]) if spill else np.nan,
                         max_standalone_volume_maf=round(spill["vol"], 1) if spill else np.nan)
                # crude fill time if surplus over evaporation = 1x steady inflow (i.e. supply 2x steady)
                r["fill_yrs_if_surplus_eq_steady"] = round(r["dem_volume_maf"] / r["steady_inflow_maf_yr"], 1)
                r["dem_note"] = ("DEM 270 m priority-flood hypsometry" if standalone else
                                 f"NOT STANDALONE: basin spills/merges at ~{spill['elev']:.0f} ft "
                                 f"(max {spill['area']:.0f} sq mi); values are for merged water body")
            else:
                r.update(dem_note="DEM absent or area not reached within window -> no hypsometry")
            rows.append(r)
    df = pd.DataFrame(rows)
    df["source"] = "net evap: " + df.basin_key.map(lambda b: evap_components(b)["src"]) + \
                   "; math: src/demand.py lake_steady_inflow_maf/lake_fill_maf/basin_hypsometry"
    if write:
        df.to_csv(DATA_PROC / "lake_scenarios.csv", index=False)
    return df


def build_salinity_scenarios(write: bool = True, lakes: pd.DataFrame | None = None) -> pd.DataFrame:
    E0 = _p(["lakes", "net_evap_ft_per_yr"], 4.0)
    cases = {"desal_300": DESAL_TDS, "raw_seawater": SEAWATER_TDS}
    for f in (0.10, 0.25, 0.50):
        cases[f"blend_{int(f*100)}pct_sw"] = f * SEAWATER_TDS + (1 - f) * DESAL_TDS
    geoms = [("brief_generic", a, 50.0, E0) for a in AREAS]
    if lakes is not None and "avg_depth_ft" in lakes:
        for _, L in lakes.dropna(subset=["avg_depth_ft"]).query("standalone == True").iterrows():
            geoms.append((L.basin_key, L.area_sqmi, float(L.avg_depth_ft), float(L.net_evap_ft_yr)))
    rows = []
    for (gname, a, d, e) in geoms:
        V = lake_fill_maf(a, d); Q = lake_steady_inflow_maf(a, e)
        for cname, cin in cases.items():
            yrs = lambda tgt: years_to_reach(tgt, cin, V, Q, cin)
            # fill dynamics: fill at 2x steady inflow, then steady; evaluate time from start of fill
            horizon = min(3 * d / e + 1.2 * yrs(70_000) + 20, 20_000)
            tr = salinity_trajectory(a, d, None, cin, years=horizon, net_evap_ft=e, fill=True,
                                     dt=max(0.05, horizon / 4000))
            full_i = tr.index[tr.volume_maf >= 0.999 * V]
            t_full = float(tr.loc[full_i[0], "year"]) if len(full_i) else float("nan")
            c_full = float(tr.loc[full_i[0], "tds_mg_l"]) if len(full_i) else float("nan")
            rows.append(dict(geometry=gname, area_sqmi=a, avg_depth_ft=d, net_evap_ft_yr=e, volume_maf=round(V, 2),
                             inflow_maf_yr=round(Q, 3), case=cname, inflow_tds_mg_l=round(cin, 0),
                             yrs_to_double=round(yrs(2 * cin), 1), yrs_to_70g_l=round(yrs(70_000), 1),
                             **{HALITE_COLS[0]: round(yrs(HALITE_SAT_MG_L[0]), 0),
                                HALITE_COLS[1]: round(yrs(HALITE_SAT_MG_L[1]), 0)},
                             salt_t_per_yr=round(Q * 1e6 * AF_M3 * cin / 1e6, 0),
                             fill_yrs_at_2x_steady=round(t_full, 1), tds_at_full_mg_l=round(c_full, 0),
                             yrs_to_70g_l_from_fill_start=round(_first_year(tr, 70_000), 1) if cin < 70_000 else 0.0,
                             source="src/demand.py salinity_trajectory / years_to_reach (C=C0+Q*Cin*t/V)"))
    # GSL rows
    g = gsl_stage()
    br = brine_per_af()
    for label, tds in (("gsl_raw_seawater", SEAWATER_TDS), ("gsl_desal_brine", br["brine_tds_mg_l"]),
                       ("gsl_desal_product", DESAL_TDS)):
        for x in (0.25, 0.5, 0.8, 1.0):
            rows.append(dict(geometry="GSL_south_arm_4198", area_sqmi=round(g["area_sqmi"], 1),
                             avg_depth_ft=round(g["volume_maf"] * 1e6 / (g["area_sqmi"] * ACRES_PER_SQMI), 1),
                             volume_maf=round(g["volume_maf"], 2), inflow_maf_yr=x, case=label,
                             inflow_tds_mg_l=round(tds, 0),
                             yrs_to_rise_10pct=round(gsl_salinity_headroom(x, tds, 0.10, volume_maf=g["volume_maf"]), 1),
                             yrs_to_rise_25pct=round(gsl_salinity_headroom(x, tds, 0.25, volume_maf=g["volume_maf"]), 1),
                             gsl_c0_mg_l=GSL_SOUTH_TDS_MG_L, salt_t_per_yr=round(x * 1e6 * AF_M3 * tds / 1e6, 0),
                             source=f"C0 south arm {GSL_SOUTH_TDS_MG_L:.0f} mg/L (D19); V {g['source']}; "
                                    "assumes added water evaporates (level held), no salt export"))
    df = pd.DataFrame(rows)
    if write:
        df.to_csv(DATA_PROC / "salinity_scenarios.csv", index=False)
    return df


def build_all() -> dict:
    lakes = build_lake_scenarios()
    dest = build_destinations()
    sal = build_salinity_scenarios(lakes=lakes)
    return dict(destinations=dest, lakes=lakes, salinity=sal, totals=demand_totals(dest), brine=brine_per_af())


if __name__ == "__main__":
    out = build_all()
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print(out["destinations"].drop(columns="source"))
    print(out["lakes"].drop(columns=["source"]))
    print(out["totals"], out["brine"])
