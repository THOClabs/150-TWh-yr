"""Tests for src/terrain.py. Core math runs offline on synthetic DEMs; data tests skip if files absent."""
import math

import numpy as np
import pytest
from affine import Affine

from src import terrain as T
from src.config import ACRE_M2, AF_M3, DATA_PROC, FT


def _win(z_ft, res=30.0):
    return T.Win(np.asarray(z_ft, float), Affine(res, 0, 0, 0, -res, 0))


def test_storage_gwh_formula():
    # 1 MAF x 1000 ft -> 1,023.6 GWh ideal
    assert abs(T.storage_gwh(1.0, 1000.0) - 1024.0) <= 1.0
    assert abs(T.storage_gwh(1.0, 1000.0, eff=0.85) - 0.85 * 1023.6) < 1.0
    assert T.storage_gwh(1.0, -5.0) == 0.0


def test_bowl_volume_analytic():
    """Paraboloid bowl z = a r^2: volume below level h = pi h^2 / (2 a)."""
    res = 30.0  # m
    n = 801
    a_ft_per_m2 = 200.0 / (8000.0 ** 2)  # 200 ft rise at 8 km
    ax = (np.arange(n) - n // 2) * res
    X, Y = np.meshgrid(ax, ax)
    z = 5000.0 + a_ft_per_m2 * (X ** 2 + Y ** 2)
    seed = (n // 2, n // 2)
    h = 150.0
    pool = T.pool_mask(z, seed, 5000.0 + h)
    assert not T.escapes(pool)
    vol_m3 = ((5000.0 + h - z)[pool] * FT).sum() * res * res
    analytic_m3 = math.pi * h ** 2 / (2 * a_ft_per_m2) * FT
    assert abs(vol_m3 / analytic_m3 - 1) < 0.02
    area = pool.sum() * res * res
    assert abs(area / (math.pi * h / a_ft_per_m2) - 1) < 0.02


def _valley(n=301, res=30.0):
    """V valley draining east (x+), floor slope 0.01, side slope 0.1; returns z ft."""
    x = np.arange(n) * res
    y = (np.arange(n) - n // 2) * res
    X, Y = np.meshgrid(x, y)
    return 6000.0 - 0.01 * X / FT + 0.1 * np.abs(Y) / FT


def test_dam_axis_and_fill():
    z = _valley()
    win = _win(z)
    r, c = 150, 200
    crest = z[r, c] + 100.0
    ax = T.cross_valley_axis(z, r, c, crest, win.res)
    assert ax is not None
    # axis is cross-valley (N-S): half-width = 100 ft / 0.1 = 1000 ft each side -> ~610 m total
    assert abs(ax["length_m"] - 2 * 100 * FT / 0.1) < 3 * win.res
    # fill of a V section: integral of A(h) over x with h = 100 - 0.1|y| ft
    vol = T.dam_fill_yd3(ax["profile_ft"], ax["step_m"], crest)
    L = 1000.0  # ft half-length
    hh = lambda yy: 100 - 0.1 * abs(yy)
    yy = np.linspace(-L, L, 20001)
    A = 40 * hh(yy) + 0.5 * (2.5 + 2.0) * hh(yy) ** 2
    analytic = np.trapezoid(A, yy) / 27
    assert abs(vol / analytic - 1) < 0.10


def test_impound_valley_volume():
    """Dam across the V valley: pool is a tetrahedron-like wedge, V = h^3/(3 s_floor s_side) (ft)."""
    z = _valley(n=401)
    win = _win(z)
    r, c = 200, 300
    H = 60.0
    res = T.impound(win, (r, c), z[r, c] + H)
    assert res is not None and res["leak"] is None
    # wedge: depth h(x)=H - 0.01*d, width 2*(h/0.1) -> V = integral (h^2/0.1) dd = H^3/(3*0.01*0.1)
    analytic_ft3 = H ** 3 / (3 * 0.01 * 0.1)
    got_ft3 = res["volume_maf"] * 1e6 * AF_M3 / FT ** 3
    assert abs(got_ft3 / analytic_ft3 - 1) < 0.10
    assert res["seed"][1] < c  # upstream is west (higher)


def test_leak_detection_synthetic_saddle():
    """Closed bowl with a notch (saddle) at 5100 ft on the rim; rim elsewhere 5300 ft."""
    n, res = 201, 30.0
    yy, xx = np.mgrid[0:n, 0:n]
    rr = np.hypot(yy - 100, xx - 100)
    z = np.where(rr < 60, 5000.0 + rr, 5300.0)
    z[rr >= 80] = 4000.0  # outside lowland
    # notch: channel from bowl to outside at 5100 ft
    z[98:103, 100:] = np.where(z[98:103, 100:] > 5100, 5100.0, z[98:103, 100:])
    seed = (100, 100)
    spill, sad = T.spill_elevation(z, seed)
    assert abs(spill - 5100.0) <= 0.5
    spill_x, _ = T.spill_elevation(z, seed, exact=True)
    assert abs(spill_x - 5100.0) < 1e-6
    assert sad is not None and abs(sad[0] - 100) <= 2 and sad[1] >= 155
    # closed at a level below the notch
    s2, none = T.spill_elevation(z, seed, hi=5090.0)
    assert math.isinf(s2) and none is None
    # impound with no dikes -> level capped at leak; with dikes -> closed at crest
    win = _win(z, res)
    # dam axis irrelevant here: put a tiny "dam" on the far-west rim
    ax = dict(length_m=30.0, theta=0.0, p0=(100, 15), p1=(100, 16), profile_ft=np.array([5300.0]), step_m=15.0)
    r0 = T.impound(win, (100, 15), 5200.0, seed=seed, axis=ax, max_dikes=0)
    assert abs(r0["level_ft"] - 5100.0) <= 0.5 and r0["leak"] is not None
    r1 = T.impound(win, (100, 15), 5200.0, seed=seed, axis=ax, max_dikes=2, max_dike_ft=150)
    assert r1["level_ft"] == 5200.0 and len(r1["dikes"]) == 1
    assert abs(r1["dikes"][0]["height_ft"] - 100.0) < 1.0
    assert r1["volume_maf"] > r0["volume_maf"]


def test_mol_level():
    z = np.array([[0.0, 0.0], [0.0, 0.0]])
    pool = np.ones_like(z, bool)
    assert abs(T.mol_level(z, pool, 100.0, 0.2) - 20.0) < 0.01


def test_prescore_monotone():
    a = T.prescore(7500, 4, 2.0, 100, 1, 2.0)
    assert T.prescore(7500, 4, 10.0, 100, 1, 2.0) < a
    assert T.prescore(7500, 4, 2.0, 250, 1, 2.0) < a
    assert T.prescore(7500, 2, 2.0, 100, 1, 2.0) < a
    assert T.prescore(7500, 4, 2.0, 100, 10, 2.0) < a


@pytest.mark.skipif(not T.DEM90.exists(), reason="90 m DEM absent")
def test_sample_elev_strawberry():
    z = T.sample_elev_ft(-111.13, 40.18)
    assert 7550 < z < 7650  # Strawberry Reservoir water surface ~7,600 ft


@pytest.mark.skipif(not (DATA_PROC / "candidates_summary.csv").exists(), reason="outputs not built")
def test_outputs_schema():
    import json
    gj = json.loads((DATA_PROC / "candidates.geojson").read_text())
    req = {"id", "name", "kind", "lon", "lat", "spill_elev_ft", "dam_height_ft", "crest_elev_ft", "storage_maf",
           "area_acres", "storage_gwh", "basins_reached", "tunnel_km_est", "notes"}
    ids = set()
    for f in gj["features"]:
        assert req <= set(f["properties"])
        ids.add(f["properties"]["id"])
    assert {"H1", "B1"} <= ids
    import pandas as pd
    c = pd.read_csv(DATA_PROC / "candidates" / "H1_curve.csv")
    assert {"dam_height_ft", "crest_elev_ft", "area_acres", "volume_maf", "storage_gwh"} <= set(c.columns)
