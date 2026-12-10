"""Regression tests for verifier fix round 2 (outputs/verification/fixes.md "## Fix round 2").

Synthetic tests always run; data/output tests skip when the files are absent.
"""
import json

import numpy as np
import pandas as pd
import pytest

from src import routing as R
from src.config import DATA_PROC, OUTPUTS, ROOT

HAS_ROUTES = (DATA_PROC / "routes_summary.csv").exists()
HAS_LAKES = (DATA_PROC / "lake_scenarios.csv").exists()
HAS_OUT = (OUTPUTS / "hub_ranking.csv").exists()


# ---------------------------------------------------------------- F1-14 descending legs keep to valley floors
def _mcp_path(cost, s, e):
    return R._mcp_paths(cost, s, [e])[0]


def test_F1_14_descending_leg_follows_valley_not_ridge():
    # 41 x 41 km grid at 1 km. A ridge (2,400 ft) blocks the straight line from (20, 2) to (20, 38); a valley
    # floor (1,000 ft) bends around it through column 35. Grade line falls 3,600 -> 600 ft, so the ridge is
    # BELOW the grade line: before the fix only slope was charged and the path climbed the ridge.
    ft = 0.3048
    z = np.full((41, 41), 2400.0 * ft)  # plateau / ridge
    z[18:23, 0:15] = 1000.0 * ft        # valley from the start ...
    z[18:23, 26:41] = 1000.0 * ft       # ... and to the end, cut by a 11 km ridge (cols 15-25)
    z[5:23, 10:15] = 1000.0 * ft        # detour valley around the ridge's north end
    z[5:10, 10:31] = 1000.0 * ft
    z[5:23, 26:31] = 1000.0 * ft
    T = np.linspace(3600, 600, 41)[None, :] * np.ones((41, 1))
    s, e = (20, 2), (20, 38)
    old = R.cost_surface_from_array(z, 1000.0, grade_ft=(T, 0.0, 1.0e6))
    new = R.cost_surface_from_array(z, 1000.0, grade_ft=(T, 0.0, 1.0e6, R._relief_cells(1000.0)))
    zf = z / ft
    p_old, p_new = _mcp_path(old, s, e), _mcp_path(new, s, e)
    assert zf[p_old[:, 0], p_old[:, 1]].max() > 2000          # documents the old failure mode
    assert zf[p_new[:, 0], p_new[:, 1]].max() <= 1000 + 1e-6  # new path stays on the valley floor


def test_F1_14_relief_window_param():
    assert R._relief_cells(270.0) % 2 == 1 and R._relief_cells(270.0) >= 31   # 10 km / 270 m -> 37 cells


@pytest.mark.skipif(not HAS_ROUTES, reason="no routes")
def test_F1_14_b1_cap_lake_mead_reach_no_ridge_jumps():
    s = pd.read_csv(DATA_PROC / "routes_summary.csv")
    r = s[(s["from"] == "B1") & (s["to"] == "CAP_PHOENIX_TUCSON")].iloc[0]
    # verifier's 90 m minimax march on the old alignment: 1,218 ft; new (longer, along the lake) alignment
    # 1,355 ft at the routing price. Was 2,804 ft (round 1) and 11,784 ft (round 0).
    assert r.total_lift_ft < 1500, r.total_lift_ft
    p = pd.read_csv(ROOT / r.route_file)
    # Lake Mead / Black Canyon reach: never above Hoover Dam crest (1,232 ft) + 100 ft (was 2,505 ft at mi 281
    # and 2,430 ft over the Black Mountains; now 1,308 ft beside the dam at mi 346)
    m = (p.lon < -113.95) & (p.lon > -114.76) & (p.lat > 35.95)
    assert p.loc[m, "ground_ft"].max() < 1332, p.loc[m, "ground_ft"].max()


# ---------------------------------------------------------------- F3-07 pit-robust floor of merged lakes
@pytest.mark.skipif(not HAS_LAKES, reason="no lake_scenarios")
def test_F3_07_max_depth_uses_pit_rule_for_merged_bodies():
    L = pd.read_csv(DATA_PROC / "lake_scenarios.csv").set_index(["basin_key", "area_sqmi"])
    robust = {("gsl_desert", 500): 146.4, ("gsl_desert", 2000): 146.4, ("gsl_desert", 5000): 174.9,
              ("sevier", 1000): 459.8, ("sevier", 2000): 459.8, ("sevier", 5000): 529.8,
              ("carson_sink", 5000): 440.6}
    for k, v in robust.items():
        assert L.loc[k, "max_depth_ft"] == pytest.approx(v, abs=10), (k, L.loc[k, "max_depth_ft"])
    ok = L.dropna(subset=["max_depth_ft"])
    assert (ok.avg_depth_ft <= ok.max_depth_ft).all()


# ---------------------------------------------------------------- F3-14 halite label
@pytest.mark.skipif(not (OUTPUTS / "prior_conclusions.csv").exists(), reason="no outputs")
def test_F3_14_halite_label_in_g_per_l():
    pc = pd.read_csv(OUTPUTS / "prior_conclusions.csv")
    ev = pc[pc.claim.str.startswith("(3)")].evidence.iloc[0]
    assert "(317-330 g/L)" in ev, ev


# ---------------------------------------------------------------- F3-23 design sized at p is cheapest at p
@pytest.mark.skipif(not HAS_OUT, reason="no outputs")
def test_F3_23_design_sized_at_p_is_cheapest_at_p_exactly():
    from src import run_all as ra
    om_d, om_c = float(ra._pv("desal.om_usd_per_af")), float(ra._pv("costs.om_fraction_capex_conveyance"))
    n = 0
    for p in sorted((OUTPUTS / "scenarios").glob("*.json")):
        js = json.loads(p.read_text())
        ks = ("p01", "p03", "p06")
        for k, price in zip(ks, (0.01, 0.03, 0.06)):
            own = js[f"design_{k}"]
            # verifier's recompute from the JSON energy and capex blocks
            def lc(d):
                e, c = d["energy"], d["capex"]
                crf = own["lcow_at_design_price"]["crf"]
                tot = (c["total_usd"] * crf + om_d * e["desal_af"] + om_c * c["conveyance_total_usd"]
                       + price * (e["desal_kwh"] + e["pump_kwh"] - e["turbine_kwh"]))
                return tot / e["delivered_af"]
            for k2 in ks:
                assert lc(own) <= lc(js[f"design_{k2}"]) * (1 + 1e-9), (p.name, k, k2, lc(own), lc(js[f"design_{k2}"]))
            assert js["metrics"][f"design_used_{k}"] == k or \
                lc(js[f"design_{js['metrics'][f'design_used_{k}']}"]) == pytest.approx(lc(own), rel=1e-9)
        n += 1
    assert n >= 9
