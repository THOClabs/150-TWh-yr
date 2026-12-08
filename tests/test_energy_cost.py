import math

import pandas as pd
import pytest

from src import energy_cost as ec
from src.config import load_params, val


def _route(length=300, tunnel=0, d=144, n=2, pump=0.0, turb=0.0):
    return {"length_mi": length, "tunnel_mi": tunnel, "d_in": d, "n_pipes": n,
            "pump_kwh_per_af": pump, "turbine_kwh_per_af": turb}


def hub_scn(area=20000, pump=7000, turb=3500, tunnel_mi=0):
    return {"id": "H", "hub": {"elev_ft": 6000, "storage_maf": 2.0, "storage_head_ft": 4000,
                               "dam_height_ft": 200, "tunnel_km": 0, "area_acres": area, "seismic": 2},
            "source_route": _route(400, tunnel_mi, pump=pump),
            "deliveries": [{"dest_id": "A", "maf_yr": 1.0, "gravity": True, "route": _route(200, turb=turb)}],
            "coastal_deliveries": [{"dest_id": "C", "maf_yr": 0.5, "lift_ft": 100}]}


def test_annuity_factor():
    assert ec.annuity_factor(0.05, 50) == pytest.approx(0.05478, abs=5e-6)
    assert ec.annuity_factor(0.0, 50) == pytest.approx(0.02)


def test_pumped_storage_1024():
    assert ec.pumped_storage_gwh(1.0, 1000) == pytest.approx(1023.6, rel=1e-4)
    P = load_params()
    s = ec.pumped_storage_summary(1.0, 1000)
    assert s["generated_gwh"] == pytest.approx(1023.6 * val(P["hydraulics"]["turbine_eff"]), rel=1e-4)
    assert s["round_trip_eff"] == pytest.approx(0.85 * 0.82, rel=1e-6)
    assert ec.pumped_storage_gwh(1.0, 1000, eff=0.5) == pytest.approx(511.8, rel=1e-4)


def test_twh_gw_units():
    assert ec.twh_to_gw(8.766) == pytest.approx(1.0, rel=1e-9)
    assert ec.gw_to_twh(ec.twh_to_gw(123.4)) == pytest.approx(123.4)
    # 1 MAF/yr at 1000 kWh/AF = 1 TWh/yr = 114 MW avg
    assert ec.mw_avg(1e6, 1000) == pytest.approx(1e3 / 8.766, rel=1e-9)


def test_scenario_energy_bookkeeping():
    s = hub_scn()
    e = ec.scenario_energy(s)
    P = load_params()
    evap_af = 20000 * val(P["lakes"]["net_evap_ft_per_yr"])
    desal_af = 1e6 + evap_af + 0.5e6
    assert e["desal_af"] == pytest.approx(desal_af)
    assert e["intake_af"] == pytest.approx(desal_af / val(P["desal"]["recovery_ratio"]))
    assert e["desal_kwh"] == pytest.approx(desal_af * val(P["desal"]["kwh_per_af"]))
    assert e["source_pump_kwh"] == pytest.approx((1e6 + evap_af) * 7000)
    assert e["delivery_turbine_kwh"] == pytest.approx(1e6 * 3500)
    lift = 0.5e6 * 1.0236 * 100 / 0.82
    assert e["coastal_lift_kwh"] == pytest.approx(lift, rel=1e-4)
    net = e["desal_kwh"] + e["source_pump_kwh"] + lift - 3.5e9
    assert e["net_twh"] == pytest.approx(net / 1e9, rel=1e-6)
    assert e["net_gw"] == pytest.approx(e["net_twh"] / 8.766, rel=1e-9)
    assert e["net_kwh_per_af"] == pytest.approx(net / 1.5e6, rel=1e-6)
    # hub-served shares (coastal excluded); leg has no end_ft -> not counted as below-MOL gravity (F1-18)
    assert e["pure_gravity_fraction"] == pytest.approx(1.0)
    assert e["gravity_fraction"] == pytest.approx(0.0)
    assert e["gas_usd_per_kwh"] == pytest.approx(7800e-6 * 2.5)


def test_capex_components():
    s = hub_scn(tunnel_mi=10)
    c = ec.scenario_capex(s)
    P = load_params()
    pipe = 15 * 144 * 2 * (390 + 200) * 5280
    assert c["pipeline"] == pytest.approx(pipe, rel=1e-6)
    assert c["tunnel"] == pytest.approx(10 * 250e6 * 1)   # 1.0x MAF/yr ~1,400 cfs -> 1 bore
    assert c["pump_mw"] > 0 and c["turbine_mw"] > 0
    assert c["total_usd"] == pytest.approx(c["base_usd"] * (1 + val(P["costs"]["soft_cost_adder"])))
    assert c["hub_dam"] > 0


def test_capex_lump_fallback():
    s = {"id": "X", "hub": None, "source_route": None,
         "deliveries": [{"dest_id": "A", "maf_yr": 1.0, "gravity": False,
                         "route": {"capex_usd": 1.4e9, "pump_kwh_per_af": 1000, "turbine_kwh_per_af": 0}}],
         "coastal_deliveries": []}
    c = ec.scenario_capex(s)
    assert c["route_lump"] == pytest.approx(1.0e9)


def test_usd_per_af_monotone_in_power_and_table():
    s = hub_scn()
    a, b = ec.usd_per_af(s, 0.01), ec.usd_per_af(s, 0.06)
    e = ec.scenario_energy(s)
    assert b - a == pytest.approx(0.05 * e["net_kwh_per_af"], rel=1e-6)
    t = ec.usd_per_af_table(s)
    assert len(t) == 4 and "gas_fuel" in set(t.price_case)


def test_storage_value_capped():
    s = hub_scn()
    v = ec.storage_value(s)
    assert v["storage_gwh"] == pytest.approx(ec.pumped_storage_gwh(2.0, 4000))
    assert v["storage_usd_yr"] <= v["storage_usd_yr_uncapped"] + 1e-6
    assert ec.storage_value({"hub": None})["storage_usd_yr"] == 0


def test_overrides_and_sensitivity():
    s = hub_scn(tunnel_mi=10)
    s["deliveries"].append({"dest_id": "LAKE", "lake": True, "lake_area_sqmi": 1000, "net_evap_ft": 4.0,
                            "gravity": True, "route": _route(100, turb=1000)})
    base = ec.scenario_volumes(s)
    big = ec.scenario_volumes(s, {"demand.nevada_lake_area_sqmi": 4000})
    assert big["inland_delivered_af"] - base["inland_delivered_af"] == pytest.approx(1000 * 640 * 4 * 1.0)
    df = ec.sensitivity(s)
    assert {"param", "low_value", "high_value", "metric_low", "metric_high"} <= set(df.columns)
    row = df.set_index("param").loc["hydraulics.tunnel.cost_per_mi_usd_mid"]
    assert row.metric_high > row.metric_low
    row = df.set_index("param").loc["power"]
    assert row.metric_high > row.metric_low


def test_metrics_row():
    m = ec.scenario_metrics(hub_scn())
    for k in ["gravity_fraction", "net_kwh_per_af", "usd_per_af_p01", "usd_per_af_p03", "storage_gwh",
              "tunnel_km", "max_dam_height_ft", "seismic", "net_twh_yr", "net_gw"]:
        assert k in m and not (isinstance(m[k], float) and math.isnan(m[k]))
