"""Scenario-builder invariants for src/run_all.py (fast mode: no conduit re-sizing)."""
import math

import pandas as pd
import pytest

from src import energy_cost as ec
from src import run_all as ra
from src.config import DATA_PROC

pytestmark = pytest.mark.skipif(not (DATA_PROC / "routes_summary.csv").exists(), reason="no routes_summary.csv")


@pytest.fixture(scope="module")
def built():
    sizer = ra.Sizer(resize=False)
    return ra.build_all(resize=False, verbose=False, sizer=sizer)


def test_demand_conservation(built):
    I, designs, lake_designs, hybrid, coastal, lake = built
    hub_total = sum(I.maf(d) for d in I.hub_dest_ids)
    assert hub_total == pytest.approx(4.9, abs=0.05)
    assert not any(d.startswith("NEVADA_LAKE") for d in I.hub_dest_ids)
    for sid, ds in designs.items():
        for k, s in ds.items():
            assert sum(d["maf_yr"] for d in s["deliveries"]) == pytest.approx(hub_total, rel=1e-9), (sid, k)
            v = ec.scenario_volumes(s)
            # desal = delivered + transit losses + hub evaporation (no coastal in hub-served scenarios)
            assert v["desal_af"] == pytest.approx(v["inland_delivered_af"] + v["transit_loss_af"] + v["hub_evap_af"])
            if s.get("hub"):
                assert v["source_route_af"] == pytest.approx(v["desal_af"])
                assert sum(l["share"] for l in s["source_routes"]) == pytest.approx(1.0)
            else:
                assert v["hub_evap_af"] == 0 and v["source_route_af"] == 0
    for sid, ds in lake_designs.items():
        s = ds["p03"]
        assert sum(d["maf_yr"] for d in s["deliveries"]) == pytest.approx(hub_total + lake["maf_yr"])
    # coastal block identical for all scenarios and separate from hub-served
    assert {c["dest_id"] for c in coastal["coastal_deliveries"]} == set(I.coastal_ids)


def test_energy_balance(built):
    I, designs, *_ = built
    for sid, ds in designs.items():
        e = ec.scenario_energy(ds["p03"])
        assert e["net_kwh"] == pytest.approx(e["desal_kwh"] + e["pump_kwh"] - e["turbine_kwh"])
        assert e["pump_kwh"] == pytest.approx(e["source_pump_kwh"] + e["delivery_pump_kwh"] + e["coastal_lift_kwh"])
        assert e["net_twh"] == pytest.approx(e["net_kwh"] / 1e9)
        assert e["net_gw"] == pytest.approx(e["net_twh"] / 8.766, rel=1e-3)
        assert e["desal_kwh"] == pytest.approx(e["desal_af"] * 3000.0)


def test_gravity_fraction_bounds(built):
    I, designs, *_ = built
    for sid, ds in designs.items():
        g = ra.gravity_fractions(ds["p03"])
        assert 0.0 <= g["gravity_fraction"] <= 1.0 and 0.0 <= g["pure_gravity_fraction"] <= 1.0
        if sid == "B2":
            assert g["gravity_fraction"] == 0 and g["pure_gravity_fraction"] == 0


def test_usd_per_af_monotone_in_power_price(built):
    I, designs, *_ = built
    ps = ra.prices()
    for sid, ds in designs.items():
        u = [ra.usd_env(ds, p)[0] for p in ps]
        assert all(b >= a - 1e-9 for a, b in zip(u, u[1:])), (sid, u)


def test_ranking_has_all_scenarios(tmp_path):
    sc = ra.main(out_dir=tmp_path, resize=False, verbose=False, notes_path=tmp_path / "notes.md")
    assert sorted(sc["scenario"]) == sorted(ra.SCEN_ORDER)
    assert len(sc) == 9
    assert set(sc["rank"]) <= set(range(1, 10)) and sc["rank"].min() == 1
    df = pd.read_csv(tmp_path / "hub_ranking.csv")
    assert len(df) == 9
    for c in ["gravity_fraction_share", "pure_gravity_fraction_share", "net_kwh_per_af", "usd_per_af_p01",
              "usd_per_af_p03", "usd_per_af_p06", "storage_gwh", "tunnel_km", "max_new_dam_height_ft",
              "seismic_qfault_km", "score", "rank"]:
        assert c in df.columns, c
    assert (df["usd_per_af_p01"] <= df["usd_per_af_p03"]).all() and (df["usd_per_af_p03"] <= df["usd_per_af_p06"]).all()
    for f in ["sensitivity.csv", "breakeven.csv", "prior_conclusions.csv"]:
        assert (tmp_path / f).exists()
    pc = pd.read_csv(tmp_path / "prior_conclusions.csv")
    assert len(pc) == 5 and set(pc["verdict"]) <= {"SUPPORTED", "REFUTED", "PARTIAL"}
    assert len(list((tmp_path / "scenarios").glob("*.json"))) == 9
