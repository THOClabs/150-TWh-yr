"""Tests for src/hydraulics.py — core math runs offline; route-file test skips if absent."""
from __future__ import annotations

import glob

import numpy as np
import pandas as pd
import pytest

from src import hydraulics as hyd
from src.config import DATA_PROC, load_params, val

P = load_params()
CAP = val(P["hydraulics"]["station_max_lift_ft"])
HMAX = val(P["hydraulics"]["max_working_pressure_head_ft"])
HMIN = val(P["hydraulics"]["min_pressure_head_ft"])


def test_reference_case_303():
    rc = P["hydraulics"]["reference_case"]
    q, n, d = val(rc["q_cfs_total"]), rc["n_pipes"], rc["diameter_in"]
    assert abs(hyd.velocity_fps(q, d, n) - rc["expected_velocity_fps"]) < 0.05
    assert abs(hyd.headloss_ft_per_mi(q, d, n) - rc["expected_headloss_ft_per_mi"]) < 0.01
    assert abs(hyd.headloss_ft_per_mi(1380, 144, 2) - 3.032) < 0.005


def test_friction_factor_limits():
    assert hyd.friction_factor(1000, 1e-4) == pytest.approx(0.064)
    # Colebrook check at Re=1e6, e/D=1e-4: f ~ 0.0134
    assert hyd.friction_factor(1e6, 1e-4) == pytest.approx(0.0134, rel=0.02)


def test_energy_constants():
    assert hyd.pump_kwh_per_af(1.0) == pytest.approx(1.0236 / 0.82)
    assert hyd.pump_kwh_per_af(1.0) == pytest.approx(1.25, abs=0.005)
    assert hyd.turbine_kwh_per_af(100) == pytest.approx(1.0236 * 100 * 0.85)
    # 1 cfs for a year through 1 ft (ideal) == kWh/AF-ft * AF/yr
    assert hyd.mw_at(1.0, 1.0) * 1000 * 8766 == pytest.approx(1.0236 * hyd.af_per_yr(1.0), rel=1e-3)


def test_trailing_min_matches_bruteforce():
    rng = np.random.default_rng(0)
    a = rng.random(80)
    for w in (1, 2, 3, 8, 13, 100):
        m = hyd._trailing_min(a, w)
        b = np.array([a[max(0, k - w):k].min() if k > 0 else np.inf for k in range(len(a))])
        assert np.allclose(m, b)


def _check_caps(r, check_min=True):
    assert r["feasible"]
    assert all(s["lift_ft"] <= CAP + 1e-6 for s in r["stations"])
    p = np.maximum(r["hgl_ft"], r["hgl_pre_ft"]) - r["conduit_ft"]
    assert p[1:-1].max() <= HMAX + 1e-6
    if check_min:
        pm = np.minimum(r["hgl_ft"], r["hgl_pre_ft"]) - r["conduit_ft"]
        assert pm[1:-1].min() >= HMIN - 1e-6
    assert abs(r["balance_error_ft"]) < 0.01
    # explicit balance: sum(lift) - sum(drops) - friction = end HGL - start HGL
    lift = sum(s["lift_ft"] for s in r["stations"])
    drop = sum(t["drop_ft"] for t in r["turbines"])
    assert abs(lift - drop - r["friction_ft"] - (r["end_head_ft"] - r["start_head_ft"])) < 0.01


def test_monotone_climb_5000ft_200mi():
    x = np.linspace(0, 200, 401)
    g = x / 200 * 5000
    r = hyd.place_stations(x, g, 1380, 144, 2, 0.0)
    _check_caps(r)
    fr = r["friction_ft"]
    assert fr == pytest.approx(200 * 3.032, rel=1e-3)
    # minimum possible lift = static + friction (+ <= hmin residual at delivery)
    assert 5000 + fr - 1 <= r["total_lift_ft"] <= 5000 + fr + HMIN + 2
    assert len(r["stations"]) == int(np.ceil(r["total_lift_ft"] / CAP))
    assert r["total_lift_ft"] <= r["greedy"]["total_lift_ft"] + 1.0 * len(r["stations"])


def test_sawtooth():
    x = np.linspace(0, 150, 601)
    g = 1500 * np.abs(((x / 25 + 1) % 2) - 1) + 10 * x
    r = hyd.place_stations(x, g, 1380, 144, 2, 0.0)
    _check_caps(r)
    assert len(r["turbines"]) >= 1 and len(r["stations"]) >= 1


def test_big_descent_turbines_keep_pressure_under_cap():
    x = np.linspace(0, 100, 201)
    g = 4000 - 40 * x          # 4,000 ft descent
    r = hyd.place_stations(x, g, 1380, 144, 2, 4000.0)
    _check_caps(r)
    assert r["max_pressure_head_ft"] <= HMAX + 1e-6
    rec = [t for t in r["turbines"] if t["recovered"]]
    assert len(rec) >= 5
    assert r["turbine_kwh_per_af"] > 0.8 * hyd.turbine_kwh_per_af(4000 - r["friction_ft"])


def test_big_descent_with_delivery_head_and_terminal_turbine():
    x = np.linspace(0, 50, 101)
    g = 6000 - 20 * x
    r = hyd.place_stations(x, g, 1380, 144, 2, 6000.0, end_head_ft=5000.0)
    _check_caps(r)
    assert r["hgl_ft"][-1] - sum(t["drop_ft"] for t in r["turbines"] if t["terminal"]) == pytest.approx(5000.0)


def test_pressurised_tunnel_under_ridge():
    x = np.linspace(0, 40, 81)
    g = 3000 + 3000 * np.exp(-((x - 20) / 4) ** 2)   # 3,000 ft ridge
    tun = ((x > 12) & (x < 28)).astype(int)
    r = hyd.place_stations(x, g, 1380, 144, 2, 3200.0, tunnel=tun)
    _check_caps(r)
    assert len(r["stations"]) == 0                    # tunnel avoids pumping over the ridge
    assert r["friction_slope_tunnel_ft_per_mi"] < r["friction_slope_pipe_ft_per_mi"]


def test_greedy_method_runs():
    x = np.linspace(0, 200, 401)
    g = x / 200 * 5000
    r = hyd.place_stations(x, g, 1380, 144, 2, 0.0, caps={"method": "greedy"})
    _check_caps(r)
    assert r["method_used"] == "greedy"


def test_size_conduit_larger_d_at_higher_power_price():
    x = np.linspace(0, 200, 401)
    g = x / 200 * 5000
    lo = hyd.size_conduit(x, g, 1380, 0.01, start_head_ft=0.0, n_pipes_options=[2])["best"]
    hi = hyd.size_conduit(x, g, 1380, 0.15, start_head_ft=0.0, n_pipes_options=[2])["best"]
    assert hi["d_in"] > lo["d_in"]
    assert hi["friction_ft"] < lo["friction_ft"]
    for b in (lo, hi):
        assert b["velocity_fps"] <= val(P["hydraulics"]["design_velocity_fps_max"]) + 1e-9
        assert b["capex_usd"] == pytest.approx(b["capex_base_usd"] * (1 + val(P["costs"]["soft_cost_adder"])))


def test_canal_option_eligibility():
    x = np.linspace(0, 100, 101)
    r = hyd.size_conduit(x, 5000 - 0.8 * x, 1380, 0.03)
    assert r["canal"]["eligible"] and "canal" in set(r["options"]["kind"])
    r2 = hyd.size_conduit(x, 5000 + 0.8 * x, 1380, 0.03, start_head_ft=5100)
    assert not r2["canal"]["eligible"]


def test_surge_check():
    s = hyd.surge_check(1380, 144, 2, length_mi=20, wave_speed=3200)
    assert s["joukowsky_dh_ft"] == pytest.approx(3200 * 6.1009 / (9.80665 / 0.3048), rel=1e-3)
    assert s["exceeds"]                               # 760 + ~607 > 1.5*760
    assert s["recommended_closure_s"] >= s["critical_time_s"]
    s2 = hyd.surge_check(1380, 144, 2, length_mi=20, closure_time_s=s["recommended_closure_s"] * 1.01)
    assert not s2["exceeds"]
    assert 2500 < hyd.wave_speed_fps(144, 1.5) < 3500


@pytest.mark.skipif(not glob.glob(str(DATA_PROC / "routes" / "*.csv")), reason="no route profiles yet")
def test_real_route_profile_balances():
    f = sorted(glob.glob(str(DATA_PROC / "routes" / "*.csv")))[0]
    df = pd.read_csv(f)
    r = hyd.place_stations(df.chainage_mi.values, df.ground_ft.values, 1380, 144, 2,
                           float(df.ground_ft.iloc[0]), tunnel=df.get("tunnel"))
    assert abs(r["balance_error_ft"]) < 0.01
