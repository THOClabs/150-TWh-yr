"""Regression tests for verifier fix round 1 (outputs/verification/fixes.md "## Fix round 1").

Synthetic tests always run; data/output tests skip when the files are absent.
"""
import json
import math

import numpy as np
import pandas as pd
import pytest
from affine import Affine

from src import demand as D
from src import energy_cost as ec
from src import routing as R
from src import terrain as T
from src.config import ACRE_M2, AF_M3, DATA_PROC, FT, OUTPUTS

HAS_CAND = (DATA_PROC / "candidates_summary.csv").exists()
HAS_DEST = (DATA_PROC / "destinations.csv").exists()
HAS_ROUTES = (DATA_PROC / "routes_summary.csv").exists()
HAS_OUT = (OUTPUTS / "hub_ranking.csv").exists()


def _win(z_ft, res=30.0):
    return T.Win(np.asarray(z_ft, float), Affine(res, 0, 0, 0, -res, 0))


# ---------------------------------------------------------------- F1-11 active storage energy
def test_F1_11_active_storage_only_above_mol():
    # flat-bottom box 10 x 10 cells, ground 0, full level 100 ft, MOL 20 ft, ref 0
    z = np.zeros((10, 10))
    pool = np.ones_like(z, bool)
    cell = 100.0
    v, e = T.active_storage(z, pool, 100.0, 20.0, 0.0, cell)
    af_per_ft = 100 * cell * FT / AF_M3
    assert v * 1e6 == pytest.approx(80 * af_per_ft, rel=1e-9)            # only 80 of 100 ft
    # energy = sum over layers 20..100 of (y - ref) dV = AF/ft * (100^2 - 20^2)/2 * kWh/(AF ft)
    assert e * 1e6 == pytest.approx(af_per_ft * (100 ** 2 - 20 ** 2) / 2 * T.kwh_per_af_ft(), rel=1e-9)
    # strictly less than gross volume x full-pool head
    assert e < T.storage_gwh(100 * af_per_ft / 1e6, 100.0)


def test_F1_11_powerlaw_band_consistent():
    # V(h) = V0 (h/D)^n with n = A0 D / V0: full band from 0 recovers V0
    v, _ = T.powerlaw_band(1.0, 10000.0, 300.0, 1000.0, 1000.0, 1300.0, 0.0)
    assert v == pytest.approx(1.0, rel=1e-6)
    v2, _ = T.powerlaw_band(1.0, 10000.0, 300.0, 1000.0, 1100.0, 1300.0, 0.0)
    assert 0 < v2 < 1.0


@pytest.mark.skipif(not HAS_CAND, reason="no candidates")
def test_F1_11_candidates_storage_is_active():
    c = pd.read_csv(DATA_PROC / "candidates_summary.csv").set_index("id")
    frac = T.hub_param("mol_fraction_remaining")
    for i, r in c.iterrows():
        assert r.active_storage_maf <= (1 - frac) * r.storage_maf + 1e-3 or i in ("H1", "B1"), i
        assert r.active_storage_maf < r.storage_maf, i
        head = r.water_level_ft - (T.hub_param("head_ref_colorado_ft") if r.side == "colorado"
                                   else T.hub_param("head_ref_greatbasin_ft"))
        if i != "B1":
            assert r.storage_gwh < T.storage_gwh(r.active_storage_maf, head) + 1.0, i


# ---------------------------------------------------------------- F2-08 structural dam height
def test_F2_08_structural_height_uses_axis_minimum():
    # V valley along rows; dam point placed on the east valley side 40 ft above the floor
    n = 121
    yy, xx = np.mgrid[0:n, 0:n]
    z = 1000.0 + 4.0 * np.abs(xx - 60) + 0.5 * yy      # floor 1000 at col 60, rising downstream rows
    win = _win(z, res=30.0)
    dam = (60, 70)                                       # 40 ft above the floor at row 60
    base = float(z[dam])
    res = T.impound(win, dam, base + 100.0, seed=(30, 60))
    assert res is not None
    assert res["structural_height_ft"] == pytest.approx(base + 100.0 - res["foundation_ft"])
    assert res["structural_height_ft"] >= 100.0 + 39.0     # crosses the floor, not the dam-point ground
    row = T._curve_row(win, dam, base, 100.0, base + 100.0, res)
    assert row["dam_height_ft"] == pytest.approx(res["structural_height_ft"])
    assert row["nominal_height_ft"] == 100.0


@pytest.mark.skipif(not HAS_CAND, reason="no candidates")
def test_F2_08_candidates_within_max_dam_height():
    c = pd.read_csv(DATA_PROC / "candidates_summary.csv").set_index("id")
    hmax = T.hub_param("max_dam_height_ft")
    for i, r in c.iterrows():
        if r.kind == "discovered" or i == "H2":
            assert r.dam_height_ft <= hmax + 0.5, i
            assert r.crest_elev_ft - r.spill_elev_ft == pytest.approx(r.dam_height_ft, abs=0.2), i


# ---------------------------------------------------------------- F2-10 Paria drains below Glen Canyon Dam
def test_F2_10_paria_not_upstream_of_powell():
    assert "LAKE_POWELL" not in T.river_reach("1407", -112.0524, 37.7316)    # old D5 tunnel exit (Paria)
    assert "LAKE_MEAD" in T.river_reach("1407", -112.0524, 37.7316)
    assert "LAKE_POWELL" in T.river_reach("1407", -110.9, 37.6)              # Escalante / lake proper


@pytest.mark.skipif(not HAS_CAND, reason="no candidates")
def test_F2_10_candidates_powell_reach():
    c = pd.read_csv(DATA_PROC / "candidates_summary.csv")
    for _, r in c.iterrows():
        if isinstance(r.basins_reached, str) and "LAKE_POWELL" in r.basins_reached and \
                str(r.to_LAKE_POWELL).startswith("river (tunnel"):
            assert not T.below_glen_canyon(r.tunnel_exit_lon, r.tunnel_exit_lat), r.id


# ---------------------------------------------------------------- F1-12 / F1-13 Powell level, tailwater head
@pytest.mark.skipif(not (HAS_CAND and HAS_DEST), reason="no data")
def test_F1_12_b1_level_equals_powell_destination():
    c = pd.read_csv(DATA_PROC / "candidates_summary.csv").set_index("id")
    d = pd.read_csv(DATA_PROC / "destinations.csv").set_index("id")
    assert c.loc["B1", "water_level_ft"] == pytest.approx(d.loc["LAKE_POWELL", "elev_ft"])


def test_F1_13_river_head_uses_tailwater():
    hub = {"id": "X", "lon": -111.4844, "lat": 36.9375, "water_level_ft": 3600.0, "spill_elev_ft": 2990.0,
           "tailwater_ft": 3141.0}
    r = R.river_row(hub, "LAKE_MEAD", 1150.0, "river (Glen Canyon Dam)", 1.5)
    assert r["turbine_drop_ft"] == pytest.approx(459.0)
    assert "tailwater" in r["note"]


# ---------------------------------------------------------------- F2-18 summit not understated
def test_F2_18_ridge_crossing_profile_keeps_summit():
    # ridge along y (constant x = 50) at 1,500 m, a saddle of 1,200 m at row 50; plain 100 m. A path crossing
    # the ridge perpendicularly at the saddle must see ~1,200 m, not a down-slope value.
    n = 101
    yy, xx = np.mgrid[0:n, 0:n].astype(float)
    ridge = np.clip(1.0 - np.abs(xx - 50) / 6.0, 0, None)
    crest = 1500.0 - 300.0 * np.exp(-((yy - 50) / 4.0) ** 2)
    z = 100.0 + (crest - 100.0) * ridge
    tr = Affine(270.0, 0, 0, 0, -270.0, n * 270.0)
    path = np.array([[50, c] for c in range(5, 96)])
    ch, x, y, g = R._profile(path, tr, tr @ (5.5, 50.5), tr @ (95.5, 50.5), 0.5, z, tr, half_cells=1)
    assert g.max() * FT >= 0.97 * 1200.0                 # saddle height kept (cross-track min only)
    # the old 2-D 3x3 minimum filter would have lowered it
    from scipy.ndimage import minimum_filter
    assert minimum_filter(z, size=3)[50, 50] < 0.9 * z[50, 50]


# ---------------------------------------------------------------- F1-14 canyon routes
@pytest.mark.skipif(not HAS_ROUTES, reason="no routes")
def test_F1_14_b1_to_cap_lift_plausible():
    s = pd.read_csv(DATA_PROC / "routes_summary.csv")
    r = s[(s["from"] == "B1") & (s["to"] == "CAP_PHOENIX_TUCSON")].iloc[0]
    # was 11,784 ft over ridges beside the canyon; must now be a small multiple of friction
    assert r.total_lift_ft < 6000, r.total_lift_ft


def test_F1_14_slope_ignores_canyon_walls():
    # 1-cell canyon 300 m deep in a plateau: floor cells must not be charged the wall gradient
    z = np.full((21, 21), 1000.0)
    z[:, 10] = 700.0
    cost = R.cost_surface_from_array(z, 1000.0, a_slope=20.0, b_elev=0.0)
    assert cost[10, 10] == pytest.approx(1000.0, rel=1e-6)


# ---------------------------------------------------------------- F1-18 gravity_fraction one meaning
def test_F1_18_energy_and_metrics_gravity_fraction_agree():
    hub = {"elev_ft": 7000, "mol_ft": 6900, "area_acres": 0}
    s = {"id": "X", "hub": hub, "source_route": {"pump_kwh_per_af": 1.0},
         "deliveries": [
             {"dest_id": "A", "maf_yr": 1.0, "gravity": True,
              "route": {"design": "river", "pump_kwh_per_af": 0, "turbine_kwh_per_af": 500, "end_ft": 1000}},
             {"dest_id": "B", "maf_yr": 1.0, "gravity": False,
              "route": {"design": "pipe", "pump_kwh_per_af": 100, "turbine_kwh_per_af": 900, "end_ft": 2000}},
             {"dest_id": "C", "maf_yr": 2.0, "gravity": False,
              "route": {"design": "pipe", "pump_kwh_per_af": 900, "turbine_kwh_per_af": 100, "end_ft": 2000}}],
         "coastal_deliveries": []}
    from src import run_all as ra
    e = ec.scenario_energy(s)
    g = ra.gravity_fractions(s)
    assert e["gravity_fraction"] == g["gravity_fraction"] == pytest.approx(0.5)
    assert e["pure_gravity_fraction"] == g["pure_gravity_fraction"] == pytest.approx(0.25)


@pytest.mark.skipif(not HAS_OUT, reason="no outputs")
def test_F1_18_F3_23_scenario_json_consistent():
    for p in sorted((OUTPUTS / "scenarios").glob("*.json")):
        js = json.loads(p.read_text())
        m = js["metrics"]
        used = js[f"design_{m['design_used_p03']}"]
        assert used["energy"]["gravity_fraction"] == pytest.approx(m["gravity_fraction"], abs=1e-9), p.name
        # capex/TWh columns come from the design used for usd_per_af_p03 (F3-23)
        assert used["capex"]["total_usd"] / 1e9 == pytest.approx(m["capex_total_busd"], rel=1e-9), p.name
        assert used["energy"]["net_twh"] == pytest.approx(m["net_twh_yr"], rel=1e-9), p.name


# ---------------------------------------------------------------- F2-14 / F3-08 / F2-15 / F3-18 destinations
@pytest.mark.skipif(not HAS_DEST, reason="no destinations")
def test_F2_14_F3_08_terminal_lake_rows_match_hypsometry():
    d = pd.read_csv(DATA_PROC / "destinations.csv").set_index("id")
    area = D._p(["demand", "nevada_lake_area_sqmi"], 2000)
    for did, b in (("NEVADA_LAKE_CARSON", "carson_sink"), ("NEVADA_LAKE_SEVIER", "sevier")):
        L = D.lake_level(b, area)
        assert L["area_sqmi"] <= L["max_standalone_sqmi"] + 1e-6, did
        assert d.loc[did, "elev_ft"] == pytest.approx(L["wse_ft"], abs=0.5), did
        assert d.loc[did, "maf_yr"] == pytest.approx(D.lake_steady_inflow_maf(L["area_sqmi"], D.net_evap_ft(b)),
                                                     abs=2e-3), did
    assert D.lake_level("sevier", area)["area_sqmi"] < 900          # max standalone ~803 sq mi
    assert d.loc["NEVADA_LAKE_SEVIER", "maf_yr"] < 3.1


@pytest.mark.skipif(not HAS_DEST, reason="no destinations")
def test_F2_15_gsl_navd88():
    d = pd.read_csv(DATA_PROC / "destinations.csv").set_index("id")
    assert d.loc["GREAT_SALT_LAKE", "elev_ft"] == pytest.approx(4198 + 3.48)


# ---------------------------------------------------------------- F3-07 lake scenario depths
@pytest.mark.skipif(not (DATA_PROC / "lake_scenarios.csv").exists(), reason="no lake_scenarios")
def test_F3_07_avg_depth_le_max_depth():
    L = pd.read_csv(DATA_PROC / "lake_scenarios.csv").dropna(subset=["avg_depth_ft"])
    assert (L.avg_depth_ft <= L.max_depth_ft + 1e-6).all()


# ---------------------------------------------------------------- F3-14 halite saturation
def test_F3_14_halite_saturation_units():
    # NaCl saturation 26.4 wt% x ~1.20 kg/L = ~317 g/L of solution
    assert D.HALITE_SAT_MG_L[0] == pytest.approx(0.264 * 1.20e6, rel=0.01)
    assert D.HALITE_SAT_MG_L[1] >= D.HALITE_SAT_MG_L[0]
    # 2,000 sq mi x 50 ft raw seawater: verifier's ~100.7 yr at 317 g/L
    V, Q = D.lake_fill_maf(2000, 50), D.lake_steady_inflow_maf(2000, 4.0)
    assert D.years_to_reach(D.HALITE_SAT_MG_L[0], 35000, V, Q, 35000) == pytest.approx(100.7, abs=0.5)


# ---------------------------------------------------------------- F3-24 coastal conveyance
@pytest.mark.skipif(not (HAS_DEST and HAS_ROUTES), reason="no data")
def test_F3_24_coastal_includes_pipeline():
    from src import run_all as ra
    c = ra.build_coastal(ra.Inputs())
    cx = ec.scenario_capex(c)
    assert cx["pipeline"] > 1e9
    cv = next(x for x in c["coastal_deliveries"] if x["dest_id"] == "CENTRAL_VALLEY")
    assert cv["route"]["length_mi"] >= 100


# ---------------------------------------------------------------- F3-23 design sized at p is optimal at p
@pytest.mark.skipif(not HAS_OUT, reason="no outputs")
def test_F3_23_design_sized_at_p_is_cheapest_at_p():
    """The design sized at price p is within 1 % of the lower envelope at p (LCOW model); residual is the
    discrete tunnel/diameter search (H2 p03 +0.64 %, documented in fixes.md). Before fix: up to 0.6 % and
    0/9 scenarios optimal at p03; after: 7/9 exact."""
    exact = 0
    for p in sorted((OUTPUTS / "scenarios").glob("*.json")):
        js = json.loads(p.read_text())
        m = js["metrics"]
        for k in ("p01", "p03", "p06"):
            own = js[f"design_{k}"]["lcow_at_design_price"]["usd_per_af"]
            assert own <= m[f"usd_per_af_{k}"] * 1.01, (p.name, k, own, m[f"usd_per_af_{k}"])
        exact += js["design_p03"]["lcow_at_design_price"]["usd_per_af"] <= m["usd_per_af_p03"] * 1.001
    assert exact >= 5


def test_F3_23_single_base_point_in_sensitivity_and_breakeven():
    sens = pd.read_csv(OUTPUTS / "sensitivity.csv")
    hr = pd.read_csv(OUTPUTS / "hub_ranking.csv").set_index("scenario")
    base = sens[(sens["case"] == "base") & (sens["power_usd_kwh"] == 0.03) & (sens["param"] != "plus_lake_area_sqmi")]
    for sid, g in base.groupby("scenario"):
        assert g["usd_per_af"].max() - g["usd_per_af"].min() < 0.01, sid
        assert g["usd_per_af"].iloc[0] == pytest.approx(hr.loc[sid, "usd_per_af_p03"], abs=0.01), sid
    be = pd.read_csv(OUTPUTS / "breakeven.csv")
    for comp, g in be.groupby("comparison"):
        assert g["hub_usd_per_af_at_base"].nunique() == 1, comp
        sid = comp.split(" vs ")[0]
        assert g["hub_usd_per_af_at_base"].iloc[0] == pytest.approx(hr.loc[sid, "usd_per_af_p03"], abs=0.01)
