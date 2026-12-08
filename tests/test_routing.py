"""Tests for src/routing.py. Core math tests are synthetic (always run); real-data tests skip."""
import numpy as np
import pandas as pd
import pytest

from src import routing as R
from src.config import CFS_PER_MAFYR, DATA_PROC

ROUTE_COLS = ["chainage_mi", "lon", "lat", "ground_ft", "tunnel"]


def _mountain(n=81, cell=1000.0, h=2000.0):
    """Flat plain at 100 m with a Gaussian mountain in the middle (metres)."""
    yy, xx = np.mgrid[0:n, 0:n]
    c = n // 2
    return 100.0 + h * np.exp(-(((xx - c) ** 2 + (yy - c) ** 2) / (2 * (n / 8) ** 2))), cell


def test_path_goes_around_mountain():
    z, cell = _mountain()
    n = z.shape[0]
    cost = R.cost_surface_from_array(z, cell, z_ref_ft=100.0 / 0.3048 + 10)
    start, end = (n // 2, 2), (n // 2, n - 3)
    path = R._mcp_paths(cost, start, [end])[0]
    elev = z[path[:, 0], path[:, 1]]
    assert elev.max() < 100.0 + 0.25 * 2000.0          # never climbs the mountain
    assert np.abs(path[:, 0] - n // 2).max() > n / 8    # detours north or south
    # without penalties the straight line is optimal
    flat = R.cost_surface_from_array(z, cell, a_slope=0.0, b_elev=0.0)
    p2 = R._mcp_paths(flat, start, [end])[0]
    assert np.all(p2[:, 0] == n // 2)


def test_ocean_impassable_except_near_endpoint():
    z = np.full((30, 30), 50.0)
    z[:, :10] = -100.0                      # ocean on the west
    ocean = z < 0
    cost = R.cost_surface_from_array(z, 1000.0, ocean=ocean, passable_rc=[(15, 5)],
                                     passable_radius_cells=6)
    assert np.isinf(cost[0, 0]) and np.isfinite(cost[15, 5])
    p = R._mcp_paths(cost, (15, 5), [(15, 25)])[0]
    assert p is not None and np.all(np.isfinite(cost[p[:, 0], p[:, 1]]))
    blocked = R.cost_surface_from_array(z, 1000.0, ocean=ocean)
    assert R._mcp_paths(blocked, (15, 20), [(15, 2)])[0] is None


def test_tunnel_flagging_synthetic_ridge():
    x = np.arange(0, 100.01, 0.5)
    g = 1000.0 + 20.0 * x                                   # steady climb 1,000 -> 3,000 ft
    ridge = (x > 48.5) & (x < 51.5)
    g_r = g + np.where(ridge, 3000.0 * (1 - np.abs(x - 50) / 1.5), 0.0)   # 3,000 ft x 3 mi ridge
    q = 1.0 * CFS_PER_MAFYR
    t, dec = R.flag_tunnels(x, g_r, q, 0.03)
    assert t[(x > 49.5) & (x < 50.5)].all()
    assert t.sum() * 0.5 < 6.0                               # only the ridge
    assert not t[x < 45].any() and not t[x > 55].any()
    assert len(dec) == 1 and dec[0]["tunnel"] and dec[0]["hump_ft"] > 2000
    # no ridge -> no candidates
    t0, d0 = R.flag_tunnels(x, g, q, 0.03)
    assert t0.sum() == 0 and d0 == []
    # a small, wide hill is not worth a tunnel at 1 MAF/yr
    hill = (x > 40) & (x < 56)
    g_h = g + np.where(hill, 150.0 * (1 - np.abs(x - 48) / 8.0), 0.0)
    t1, d1 = R.flag_tunnels(x, g_h, q, 0.03)
    assert t1.sum() == 0


def test_route_df_schema_and_reverse():
    ch = np.array([0.0, 0.5, 1.0])
    x, y = R.to_xy(np.array([-112.0, -112.005, -112.01]), np.array([38.0, 38.0, 38.0]))
    df = R._route_df(ch, np.asarray(x), np.asarray(y), np.array([5000.0, 5100.0, 5200.0]), [0, 1, 0])
    assert list(df.columns) == ROUTE_COLS
    assert df["tunnel"].dtype.kind == "i"
    rv = R.reverse_route(df)
    assert rv["chainage_mi"].iloc[0] == 0 and rv["ground_ft"].iloc[0] == 5200.0
    assert np.all(np.diff(rv["chainage_mi"]) > 0)


def test_size_route_descending_gravity():
    x = np.arange(0, 100.01, 0.5)
    g = 7000.0 - 40.0 * x                                   # 7,000 -> 3,000 ft
    route = pd.DataFrame({"chainage_mi": x, "lon": 0.0, "lat": 0.0, "ground_ft": g, "tunnel": 0})
    s = R.size_route(route, 1380.0, 7100.0, 3000.0, 0.03)
    row = s["row"]
    assert row["gravity"] and row["pump_kwh_per_af"] == 0
    assert row["turbine_kwh_per_af"] > 2500                 # ~3,500 ft recovered at 0.85
    assert row["design"] in ("pipe", "mixed", "canal")


@pytest.mark.skipif(not (DATA_PROC / "dem_region_270m.tif").exists(), reason="DEM absent")
def test_real_route_schema():
    df = R.least_cost_route((-111.0277, 40.1352), (-112.5, 41.0), z_ref_ft=7602.0)
    assert list(df.columns) == ROUTE_COLS
    assert 80 < df["chainage_mi"].iloc[-1] < 200
    assert np.all(np.diff(df["chainage_mi"]) > 0)
    assert np.median(np.diff(df["chainage_mi"])) <= 0.51


@pytest.mark.skipif(not (DATA_PROC / "routes_summary.csv").exists(), reason="routes_summary absent")
def test_summary_schema():
    df = pd.read_csv(DATA_PROC / "routes_summary.csv")
    req = ["from", "to", "length_mi", "tunnel_mi", "max_ground_ft", "start_ft", "end_ft",
           "static_lift_ft", "friction_ft", "n_stations", "pump_kwh_per_af",
           "turbine_kwh_per_af", "d_in", "n_pipes", "capex_usd", "q_cfs", "design", "gravity",
           "source_id", "hub_id", "dest_id"]
    assert all(c in df.columns for c in req)
    assert set(df["design"].dropna()) <= {"pipe", "canal", "mixed", "river", "none"}
    piped = df[df["design"].isin(["pipe", "mixed", "canal"])]
    for f in piped["route_file"].dropna().head(5):
        r = pd.read_csv(DATA_PROC.parents[1] / f)
        assert list(r.columns) == ROUTE_COLS
