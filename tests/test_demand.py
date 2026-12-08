import numpy as np
import pandas as pd
import pytest

from src import demand as D
from src.config import DATA_PROC


# ---- brief checks (always run)
def test_steady_inflow_brief():
    assert D.lake_steady_inflow_maf(1000, 4.0) == pytest.approx(2.56, rel=1e-3)
    assert D.lake_steady_inflow_maf(2000, 4.0) == pytest.approx(5.12, rel=1e-3)


def test_fill_brief():
    assert D.lake_fill_maf(2000, 50) == pytest.approx(64.0, rel=1e-3)


def test_years_to_double_is_depth_over_evap():
    assert D.years_to_double(2000, 50, 35000, 4.0) == pytest.approx(12.5, rel=1e-6)
    assert D.years_to_double(500, 30, 300, 3.0) == pytest.approx(10.0, rel=1e-6)


def test_raw_seawater_to_2x_seawater_about_13yr():
    V, Q = D.lake_fill_maf(2000, 50), D.lake_steady_inflow_maf(2000, 4.0)
    t = D.years_to_reach(70_000, 35_000, V, Q, 35_000)
    assert 12 <= t <= 13.5


def test_trajectory_matches_analytic_steady():
    tr = D.salinity_trajectory(2000, 50, None, 35000, years=40, net_evap_ft=4.0, dt=0.1)
    # C(t) = C0 + Q Cin t / V
    expect = 35000 + 5.12 * 35000 * tr.year / 64.0
    assert np.allclose(tr.tds_mg_l, expect, rtol=1e-3)
    assert np.allclose(tr.volume_maf, 64.0)


def test_mass_conservation_fill():
    cin = 8975.0
    tr = D.salinity_trajectory(1000, 40, None, cin, years=60, net_evap_ft=4.33, fill=True, dt=0.05)
    salt_in = tr.salt_mass.iloc[0] + tr.cum_inflow_maf.iloc[-1] * cin
    assert tr.salt_mass.iloc[-1] == pytest.approx(salt_in, rel=1e-9)
    assert tr.volume_maf.max() <= D.lake_fill_maf(1000, 40) * (1 + 1e-9)
    # water balance: V_end = V0 + cum_in - cum_evap  (evap integrated with same Euler steps)
    evap = (tr.evap_maf_yr.iloc[:-1] * 0.05).sum()
    assert tr.volume_maf.iloc[-1] == pytest.approx(tr.volume_maf.iloc[0] + tr.cum_inflow_maf.iloc[-1] - evap, rel=1e-6)
    assert tr.tds_mg_l.iloc[-1] > cin   # concentrates


def test_brine_mass_balance():
    b = D.brine_per_af(0.45, 35000, 300)
    assert b["brine_af"] == pytest.approx(1 / 0.45 - 1)
    # salt: feed = product + brine
    assert b["feed_af"] * 35000 == pytest.approx(300 + b["brine_af"] * b["brine_tds_mg_l"])
    assert 90 < b["salt_t_per_af_product"] < 100


def test_gsl_headroom_analytic():
    t = D.gsl_salinity_headroom(1.0, 35000, 0.10, c0_mg_l=140000, volume_maf=8.5)
    assert t == pytest.approx(0.1 * 140000 * 8.5 / 35000)


def test_totals_split():
    df = pd.DataFrame(dict(id=list("abcd"), maf_yr=[1, 2, 3, 9], served_by=["hub", "either", "coastal", "hub"],
                           kind=["x", "x", "x", "terminal_lake_option"]))
    t = D.demand_totals(df)
    assert t["hub_maf_yr"] == 3 and t["coastal_maf_yr"] == 3


# ---- data-dependent (skip if absent)
def test_destinations_csv_schema():
    f = DATA_PROC / "destinations.csv"
    if not f.exists():
        pytest.skip("destinations.csv absent")
    df = pd.read_csv(f)
    assert list(df.columns) == ["id", "name", "lon", "lat", "elev_ft", "maf_yr", "kind", "basin", "served_by", "source"]
    assert set(df.served_by) <= {"hub", "coastal", "either"}
    for i in ["LAKE_POWELL", "LAKE_MEAD", "CAP_PHOENIX_TUCSON", "NM_GW", "NV_GW", "UT_GW", "GREAT_SALT_LAKE",
              "CENTRAL_VALLEY", "SOCAL_COAST"]:
        assert i in set(df.id)
    assert (df.loc[df.id.isin(["CENTRAL_VALLEY", "SOCAL_COAST"]), "served_by"] == "coastal").all()


def test_gsl_stage_tables():
    g = D.gsl_stage(4198)
    assert 7.5 < g["volume_maf"] < 9.5 and 650 < g["area_sqmi"] < 850


def test_hypsometry_monotone():
    if not D.DEM_PATH.exists():
        pytest.skip("DEM absent")
    h = D.basin_hypsometry((-118.40, 39.80), window_km=60, max_rise_ft=60, step_ft=2)
    assert (np.diff(h.area_sqmi) >= 0).all() and (np.diff(h.volume_maf) >= 0).all()
