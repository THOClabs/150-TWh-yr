import numpy as np
import pandas as pd
import pytest

from src import scoring as sc
from tests.test_energy_cost import hub_scn, _route


def test_two_scenario_ranking():
    df = pd.DataFrame({"id": ["good", "bad"], "gravity_fraction": [0.9, 0.1], "net_kwh_per_af": [3000, 9000],
                       "usd_per_af_p01": [2000, 3000], "usd_per_af_p03": [2100, 3200], "storage_gwh": [5000, 0],
                       "tunnel_km": [0, 50], "max_dam_height_ft": [100, 300], "seismic": [1, 5]})
    out = sc.score(df)
    assert list(out["id"]) == ["good", "bad"]
    assert out.loc[0, "score"] == pytest.approx(1.0) and out.loc[1, "score"] == pytest.approx(0.0)
    assert list(out["rank"]) == [1, 2]


def test_direction_single_criterion():
    df = pd.DataFrame({"id": list("abc"), "net_kwh_per_af": [5, 1, 3]})
    out = sc.score(df, {"net_kwh_per_af": 1.0})
    assert list(out["id"]) == ["b", "c", "a"]


def test_constant_and_nan_and_missing():
    df = pd.DataFrame({"id": list("abc"), "tunnel_km": [10, 10, 10], "storage_gwh": [1.0, np.nan, 3.0]})
    out = sc.score(df, {"tunnel_km": 0.5, "storage_gwh": 0.5, "seismic": 0.2}).set_index("id")
    assert (out["n_tunnel_km"] == 1.0).all()
    assert out.loc["b", "n_storage_gwh"] == 0.0
    assert out.loc["c", "rank"] == 1
    assert "seismic" in out.attrs["criteria_dropped"]


def test_breakeven_linear_toy():
    # hub: 100 + 2000 x ; nohub: 150 + 1000 x -> cross at x = 0.05
    x = sc.breakeven(lambda p: 100 + 2000 * p, lambda p: 150 + 1000 * p, 0.0, 0.2)
    assert x == pytest.approx(0.05, rel=1e-6)
    assert sc.breakeven(lambda p: 100 + p, lambda p: 200 + p, 0, 1) is None


def test_what_would_have_to_be_true():
    hub = hub_scn(tunnel_mi=20)
    nohub = {"id": "N", "hub": None, "source_route": None,
             "deliveries": [{"dest_id": "A", "maf_yr": 1.0, "gravity": False, "route": _route(500, pump=4000)}],
             "coastal_deliveries": [{"dest_id": "C", "maf_yr": 0.5, "lift_ft": 100}]}
    w = sc.what_would_have_to_be_true(hub, nohub)
    assert set(w) == {"power_usd_kwh", "desal.kwh_per_af", "hydraulics.tunnel.cost_per_mi_usd_mid"}
    from src import energy_cost as ec
    for k, d in w.items():
        if d["value"] is not None and k != "power_usd_kwh":
            assert ec.usd_per_af(hub, 0.03, {k: d["value"]}) == pytest.approx(
                ec.usd_per_af(nohub, 0.03, {k: d["value"]}), rel=1e-6)
    # tunnel cost: hub has 20 tunnel mi, nohub none -> crossing exists if hub dearer only by tunnel enough
    t = w["hydraulics.tunnel.cost_per_mi_usd_mid"]["value"]
    assert t is None or 0 <= t <= 2e9


def test_rank_scenarios_end_to_end():
    out = sc.rank_scenarios([hub_scn(), hub_scn(pump=12000)])
    assert out.iloc[0]["net_kwh_per_af"] < out.iloc[1]["net_kwh_per_af"]
