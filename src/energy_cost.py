"""energy_cost — energy, capex, levelized $/AF, storage value, sensitivity (Agent E).

Contract: INTERFACES.md. Scenario dict:
    {'id', 'hub': {'lon','lat','elev_ft','storage_maf','dam_height_ft','tunnel_km', [optional:
            'area_acres','storage_gwh','storage_head_ft','dam_fill_cy','dam_crest_length_ft','seismic']} | None,
     'source_id', 'source_route': <routes_summary row> | None,
     'deliveries': [{'dest_id','maf_yr','route': <routes_summary row>,'gravity': bool,
                     [optional 'lake': True, 'lake_area_sqmi': float]}],
     'coastal_deliveries': [{'dest_id','maf_yr', [optional 'lift_ft' | 'route']}]}

Volume bookkeeping (all AF/yr of desal PRODUCT):
    via_hub   = sum(deliveries.maf_yr) + hub net evaporation (area_acres * net_evap_ft)
    source route carries via_hub (if source_route present); each delivery route carries its maf_yr.
    desal     = via_hub + sum(coastal.maf_yr);  seawater intake = desal / recovery_ratio.
Energy spec desal.kwh_per_af is per AF of product. Turbine output is netted against pumping at the
same price (no time-of-day shaping).

Every function takes `overrides` = {'dotted.param.path': value} applied over params.yaml (used by
sensitivity / breakeven). Route geometry (d_in, n_pipes, length_mi, tunnel_mi) is held fixed under
overrides; pump/turbine kWh/AF come from the route rows (not re-run through hydraulics).
"""
from __future__ import annotations

import copy
import math
from typing import Any, Callable, Iterable

import numpy as np
import pandas as pd

from .config import AF_M3, CFS_PER_MAFYR, MI, SEC_PER_YR, load_params, val

HOURS_PER_YR = SEC_PER_YR / 3600.0          # 8766 h/yr -> 1 GW avg = 8.766 TWh/yr
FT_PER_MI = MI / 0.3048                      # 5280
CF_PER_CY = 27.0                             # ft3 per yd3 (exact)
ACRES_PER_SQMI = 640.0                       # exact

def _pp(section: str, key: str, default, sub: str = "value"):
    """params.yaml value with fallback (keys proposed in notes/E_NOTES.md, merged in Phase 2)."""
    try:
        d = load_params()[section][key]
        x = val(d, sub) if isinstance(d, dict) else d
        return default if isinstance(x, dict) or x is None else float(x)
    except (KeyError, TypeError):
        return default


MMBTU_PER_BCF = _pp("power", "gas_heat_content_btu_per_cf", 1037.0) * 1e3   # EIA 2023 1,037 Btu/cf -> MMBtu/Bcf
PEAKING_FACTOR = _pp("costs", "peaking_factor", 1.1)                        # installed MW / average MW (task brief)
STORAGE_CF = _pp("power", "storage_capacity_factor", 0.25)                  # PLACEHOLDER arbitrage capacity factor

# defaults used only if a key is missing from params.yaml
_DEFAULTS = {
    "dam_crest_to_height": _pp("costs", "dam_crest_to_height", 10.0),   # PLACEHOLDER crest length = 10 x H
    "dam_us_slope": _pp("costs", "dam_slopes_h_per_v", 2.5, "us"),
    "dam_ds_slope": _pp("costs", "dam_slopes_h_per_v", 2.0, "ds"),
    "dam_crest_width_ft": _pp("costs", "dam_slopes_h_per_v", 30.0, "crest_width_ft"),
    "dam_valley_shape_factor": _pp("costs", "dam_valley_shape_factor", 0.4),  # PLACEHOLDER V-valley factor
}


# --------------------------------------------------------------------------------------
# params with overrides
# --------------------------------------------------------------------------------------
def params_with(overrides: dict | None = None) -> dict:
    """Deep copy of params.yaml with dotted-path overrides applied.

    A scalar override replaces a {'value':..} dict's 'value' (and 'mid' if present) so `val()` sees it.
    """
    P = load_params()
    if not overrides:
        return P
    P = copy.deepcopy(P)
    for key, v in overrides.items():
        parts = key.split(".")
        d = P
        for k in parts[:-1]:
            d = d.setdefault(k, {})
        last = parts[-1]
        cur = d.get(last)
        if isinstance(cur, dict) and not isinstance(v, dict):
            cur = dict(cur)
            cur["value"] = v
            if "mid" in cur:
                cur["mid"] = v
            d[last] = cur
        else:
            d[last] = v
    return P


def _g(P: dict, path: str, default=None, which: str = "value"):
    d: Any = P
    for k in path.split("."):
        if not isinstance(d, dict) or k not in d:
            return default
        d = d[k]
    out = val(d, which)
    return default if out is None or isinstance(out, dict) else out


def _num(x, default=0.0) -> float:
    try:
        f = float(x)
    except (TypeError, ValueError):
        return default
    return default if math.isnan(f) else f


def _row(r) -> dict:
    if r is None:
        return {}
    if isinstance(r, pd.Series):
        return r.to_dict()
    return dict(r)


# --------------------------------------------------------------------------------------
# basic finance / physics
# --------------------------------------------------------------------------------------
def annuity_factor(rate: float, years: float) -> float:
    """Capital recovery factor r(1+r)^n/((1+r)^n-1) [1/yr]. 5%, 50 yr -> 0.05478."""
    if rate == 0:
        return 1.0 / years
    a = (1.0 + rate) ** years
    return rate * a / (a - 1.0)


def kwh_per_af_ft(overrides: dict | None = None) -> float:
    return float(_g(params_with(overrides), "physics.kwh_per_af_ft_ideal", 1.0236))


def pumped_storage_gwh(volume_maf: float, head_ft: float, eff: float | None = None,
                       overrides: dict | None = None) -> float:
    """Gravitational energy of volume_maf over head_ft [GWh]. eff=None -> ideal (1 MAF x 1000 ft = 1,024 GWh);
    pass eff (e.g. turbine_eff) for generation net of losses. See pumped_storage_summary for both effs."""
    ideal = volume_maf * 1e6 * kwh_per_af_ft(overrides) * head_ft / 1e6
    return ideal if eff is None else ideal * eff


def pumped_storage_summary(volume_maf: float, head_ft: float, overrides: dict | None = None) -> dict:
    """ideal GWh, generated GWh (x turbine eff), pump-in GWh (/ pump eff), round-trip efficiency."""
    P = params_with(overrides)
    et = float(_g(P, "hydraulics.turbine_eff", 0.85))
    ep = float(_g(P, "hydraulics.pump_wire_to_water_eff", 0.82))
    ideal = pumped_storage_gwh(volume_maf, head_ft, overrides=overrides)
    return {"ideal_gwh": ideal, "generated_gwh": ideal * et, "pump_in_gwh": ideal / ep,
            "round_trip_eff": et * ep}


def twh_to_gw(twh_per_yr: float) -> float:
    """Average power [GW] of an annual energy [TWh/yr] (/8.766)."""
    return twh_per_yr * 1000.0 / HOURS_PER_YR


def gw_to_twh(gw: float) -> float:
    return gw * HOURS_PER_YR / 1000.0


def mw_avg(af_per_yr: float, kwh_per_af: float) -> float:
    """Average electrical power [MW] of a flow (AF/yr) at a specific energy (kWh/AF)."""
    return af_per_yr * kwh_per_af / HOURS_PER_YR / 1000.0


# --------------------------------------------------------------------------------------
# volumes
# --------------------------------------------------------------------------------------
def _delivery_maf(d: dict, P: dict) -> float:
    """Delivery volume [MAF/yr]. Terminal-lake deliveries ('lake': True) are recomputed as steady
    inflow = area x net evap. Delivery-specific 'lake_area_sqmi' / 'net_evap_ft' are scaled by the ratio
    of the (possibly overridden) param to the params.yaml base, so lake-size / evap overrides propagate."""
    if d.get("lake"):
        B = load_params()
        a_p, a_b = float(_g(P, "demand.nevada_lake_area_sqmi", 2000)), float(_g(B, "demand.nevada_lake_area_sqmi", 2000))
        e_p, e_b = float(_g(P, "lakes.net_evap_ft_per_yr", 4.0)), float(_g(B, "lakes.net_evap_ft_per_yr", 4.0))
        area = _num(d.get("lake_area_sqmi"), a_b) * a_p / a_b
        evap = _num(d.get("net_evap_ft"), e_b) * e_p / e_b
        return area * ACRES_PER_SQMI * evap / 1e6
    return _num(d.get("maf_yr"))


def scenario_volumes(scenario: dict, overrides: dict | None = None) -> dict:
    """AF/yr bookkeeping (see module doc)."""
    P = params_with(overrides)
    dels = [(d, _delivery_maf(d, P) * 1e6) for d in scenario.get("deliveries", []) or []]
    coast = [(c, _num(c.get("maf_yr")) * 1e6) for c in scenario.get("coastal_deliveries", []) or []]
    hub = scenario.get("hub") or None
    evap_af = 0.0
    if hub:
        area = _num(hub.get("area_acres"))
        e_p = float(_g(P, "lakes.net_evap_ft_per_yr", 4.0))
        # hub-specific net evap (e.g. elevation-adjusted, run_all) scales with the params evap override
        e_hub = _num(hub.get("net_evap_ft"), float("nan"))
        if not math.isnan(e_hub):
            e_p = e_hub * e_p / float(_g(load_params(), "lakes.net_evap_ft_per_yr", 4.0))
        evap_af = area * e_p
    # river/channel transit losses: delivery d['loss_fraction'] -> release = delivered / (1 - loss)
    rels = [(d, a / (1.0 - min(max(_num(d.get("loss_fraction")), 0.0), 0.99))) for d, a in dels]
    deliv_af = sum(a for _, a in dels)
    release_af = sum(a for _, a in rels)
    coastal_af = sum(a for _, a in coast)
    has_src = scenario.get("source_route") is not None or bool(scenario.get("source_routes"))
    # deliveries flagged 'direct' (own source->destination leg, e.g. hybrid) bypass the source->hub leg
    hub_release_af = sum(a for d, a in rels if not d.get("direct"))
    via_source_route = hub_release_af + evap_af if has_src else 0.0
    desal_af = release_af + evap_af + coastal_af
    rec = float(_g(P, "desal.recovery_ratio", 0.45))
    gravity_af = sum(a for d, a in dels if d.get("gravity"))
    return {"deliveries": dels, "releases": rels, "coastal": coast, "transit_loss_af": release_af - deliv_af,
            "hub_evap_af": evap_af,
            "inland_delivered_af": deliv_af, "coastal_delivered_af": coastal_af,
            "delivered_af": deliv_af + coastal_af, "source_route_af": via_source_route,
            "desal_af": desal_af, "intake_af": desal_af / rec, "brine_af": desal_af / rec - desal_af,
            "gravity_af": gravity_af}


# --------------------------------------------------------------------------------------
# energy
# --------------------------------------------------------------------------------------
def source_legs(scenario: dict, source_route_af: float) -> list[tuple]:
    """[(route row, AF/yr)] for the source->hub leg(s). 'source_routes' = [{'route', 'share'}] (flow split
    across sources/corridors, shares sum to 1) takes precedence over the single 'source_route'."""
    srs = scenario.get("source_routes")
    if srs:
        return [(s["route"], source_route_af * float(s.get("share", 1.0))) for s in srs]
    if scenario.get("source_route") is not None:
        return [(scenario["source_route"], source_route_af)]
    return []


def _route_kwh(route, P) -> tuple[float, float]:
    r = _row(route)
    return _num(r.get("pump_kwh_per_af")), _num(r.get("turbine_kwh_per_af"))


def _coastal_pump_kwh(c: dict, P: dict) -> float:
    if c.get("route") is not None:
        p, t = _route_kwh(c["route"], P)
        return p - t
    lift = _num(c.get("lift_ft"))
    eff = float(_g(P, "hydraulics.pump_wire_to_water_eff", 0.82))
    return float(_g(P, "physics.kwh_per_af_ft_ideal", 1.0236)) * lift / eff


def gravity_fractions(scenario: dict) -> dict:
    """Shares of HUB-SERVED demand (coastal and 'direct' deliveries excluded from the numerator, coastal from the
    denominator). One definition for every output (fix round 1, F1-18):
    gravity_fraction: hub->destination leg is net energy-positive (turbine kWh/AF >= pump kWh/AF) AND the
        destination is below the hub minimum operating level (hub 'mol_ft', else 'elev_ft'); legs with design
        'none' (co-located) excluded.
    pure_gravity_fraction: zero pumping on the hub->destination leg (river, co-located, or no stations).
    No hub -> 0 for both."""
    hub = scenario.get("hub")
    dels = scenario.get("deliveries") or []
    tot = sum(_num(d.get("maf_yr")) for d in dels)
    if not hub or tot <= 0:
        return {"gravity_fraction": 0.0, "pure_gravity_fraction": 0.0}
    mol = _num(hub.get("mol_ft"), _num(hub.get("elev_ft"), float("nan")))
    g = pg = 0.0
    for d in dels:
        if d.get("direct"):
            continue
        r = d.get("route") or {}
        p, t = _num(r.get("pump_kwh_per_af")), _num(r.get("turbine_kwh_per_af"))
        if t >= p and _num(r.get("end_ft"), 1e9) < mol and r.get("design") != "none":
            g += _num(d.get("maf_yr"))
        if p <= 0:
            pg += _num(d.get("maf_yr"))
    return {"gravity_fraction": g / tot, "pure_gravity_fraction": pg / tot}


def scenario_energy(scenario: dict, overrides: dict | None = None) -> dict:
    """Annual energy by component [kWh/yr], totals [TWh/yr], average net GW, net kWh/AF delivered,
    gas-fired equivalent (MMBtu/yr, Bcf/yr, USD/yr)."""
    P = params_with(overrides)
    v = scenario_volumes(scenario, overrides)
    desal_spec = float(_g(P, "desal.kwh_per_af", 3000))
    e = {"desal_kwh": v["desal_af"] * desal_spec}
    e["source_pump_kwh"] = e["source_turbine_kwh"] = 0.0
    for route, af in source_legs(scenario, v["source_route_af"]):
        sp, st = _route_kwh(route, P)
        e["source_pump_kwh"] += af * sp
        e["source_turbine_kwh"] += af * st
    dp = dt = 0.0
    for d, af in v["releases"]:
        p, t = _route_kwh(d.get("route"), P)
        dp += af * p
        dt += af * t
    e["delivery_pump_kwh"] = dp
    e["delivery_turbine_kwh"] = dt
    e["coastal_lift_kwh"] = sum(af * _coastal_pump_kwh(c, P) for c, af in v["coastal"])
    pump = e["source_pump_kwh"] + e["delivery_pump_kwh"] + e["coastal_lift_kwh"]
    turb = e["source_turbine_kwh"] + e["delivery_turbine_kwh"]
    net = e["desal_kwh"] + pump - turb
    out = dict(e)
    out.update(
        pump_kwh=pump, turbine_kwh=turb, gross_kwh=e["desal_kwh"] + pump, net_kwh=net,
        desal_twh=e["desal_kwh"] / 1e9, pump_twh=pump / 1e9, turbine_twh=turb / 1e9,
        gross_twh=(e["desal_kwh"] + pump) / 1e9, net_twh=net / 1e9,
        net_gw=twh_to_gw(net / 1e9), gross_gw=twh_to_gw((e["desal_kwh"] + pump) / 1e9),
        delivered_af=v["delivered_af"], desal_af=v["desal_af"], intake_af=v["intake_af"],
        brine_af=v["brine_af"], hub_evap_af=v["hub_evap_af"], transit_loss_af=v["transit_loss_af"],
        net_kwh_per_af=net / v["delivered_af"] if v["delivered_af"] > 0 else float("nan"),
        conveyance_net_kwh_per_af=(pump - turb) / v["delivered_af"] if v["delivered_af"] > 0 else float("nan"),
        **gravity_fractions(scenario),
        energy_recovery_ratio=turb / pump if pump > 0 else float("nan"),
    )
    hr = float(_g(P, "power.gas_heat_rate_btu_per_kwh_hhv", 7800))
    gp = float(_g(P, "power.gas_price_usd_per_mmbtu", 2.5))
    mmbtu = max(net, 0.0) * hr / 1e6
    out.update(gas_mmbtu=mmbtu, gas_bcf=mmbtu / MMBTU_PER_BCF, gas_fuel_usd=mmbtu * gp,
               gas_usd_per_kwh=hr / 1e6 * gp)
    return out


# --------------------------------------------------------------------------------------
# capex
# --------------------------------------------------------------------------------------
def _n_bores(q_cfs: float, P: dict) -> int:
    d = float(_g(P, "hydraulics.tunnel.bore_diameter_ft", 25))
    vmax = float(_g(P, "hydraulics.tunnel.max_velocity_fps", 12))
    return max(1, int(math.ceil(q_cfs / (math.pi * d * d / 4.0 * vmax) - 1e-9)))


def route_capex(route, af_per_yr: float, overrides: dict | None = None) -> dict:
    """Base capex (no soft cost) of one route by component [USD].

    Geometry path (preferred, override-aware): pipe = $/in-LF * d_in * n_pipes * (length - tunnel) LF;
    tunnel = $/mi * tunnel_mi * n_bores (bore count from 25 ft @ 12 ft/s unless 'n_bores' given);
    pumps/turbines = $/MW * avg MW * 1.1 peaking.  If geometry is absent but 'capex_usd' is present,
    capex_usd is taken as Agent C's all-in figure (incl. soft cost) and divided by (1+soft) -> 'route_lump'.
    """
    P = params_with(overrides)
    r = _row(route)
    if not r:
        return {}
    p_kwh, t_kwh = _num(r.get("pump_kwh_per_af")), _num(r.get("turbine_kwh_per_af"))
    out = {"pump_station": float(_g(P, "costs.pump_station_usd_per_mw", 2.5e6)) * mw_avg(af_per_yr, p_kwh) * PEAKING_FACTOR,
           "turbine": float(_g(P, "costs.turbine_usd_per_mw", 2.0e6)) * mw_avg(af_per_yr, t_kwh) * PEAKING_FACTOR,
           "pump_mw": mw_avg(af_per_yr, p_kwh) * PEAKING_FACTOR, "turbine_mw": mw_avg(af_per_yr, t_kwh) * PEAKING_FACTOR}
    length = _num(r.get("length_mi"), float("nan"))
    d_in, n = _num(r.get("d_in"), float("nan")), _num(r.get("n_pipes"), float("nan"))
    tun_mi = _num(r.get("tunnel_mi"))
    if not math.isnan(length) and not math.isnan(d_in) and not math.isnan(n):
        pipe_unit = float(_g(P, "costs.pipe_usd_per_in_lf", 15, "mid"))
        out["pipeline"] = pipe_unit * d_in * n * max(length - tun_mi, 0.0) * FT_PER_MI
        nb = int(_num(r.get("n_bores"), _n_bores(af_per_yr / 1e6 * CFS_PER_MAFYR, P)))
        out["tunnel"] = float(_g(P, "hydraulics.tunnel.cost_per_mi_usd_mid", 250e6)) * tun_mi * nb if tun_mi > 0 else 0.0
    elif not math.isnan(_num(r.get("capex_usd"), float("nan"))):
        soft = float(_g(P, "costs.soft_cost_adder", 0.4))
        out = {"route_lump": _num(r.get("capex_usd")) / (1 + soft), "pump_mw": out["pump_mw"],
               "turbine_mw": out["turbine_mw"]}
    return out


def dam_fill_cy(hub: dict) -> float:
    """Embankment fill [yd3]: hub['dam_fill_cy'] if given, else trapezoid max section
    H*(crest_w + (s_us+s_ds)*H/2) x crest length x valley shape factor (PLACEHOLDER geometry)."""
    if hub.get("dam_fill_cy") is not None and not math.isnan(_num(hub.get("dam_fill_cy"), float("nan"))):
        return float(hub["dam_fill_cy"])
    H = _num(hub.get("dam_height_ft"))
    if H <= 0:
        return 0.0
    L = _num(hub.get("dam_crest_length_ft"), _DEFAULTS["dam_crest_to_height"] * H)
    s = _DEFAULTS["dam_us_slope"] + _DEFAULTS["dam_ds_slope"]
    area = H * (_DEFAULTS["dam_crest_width_ft"] + s * H / 2.0)
    return area * L * _DEFAULTS["dam_valley_shape_factor"] / CF_PER_CY


def scenario_capex(scenario: dict, overrides: dict | None = None) -> dict:
    """Capex by component [USD]: base components, soft cost, total, plus installed MW."""
    P = params_with(overrides)
    v = scenario_volumes(scenario, overrides)
    c = {k: 0.0 for k in ["desal_plant", "intake_outfall", "pipeline", "tunnel", "pump_station",
                          "turbine", "route_lump", "hub_dam", "hub_tunnel"]}
    mw = {"pump_mw": 0.0, "turbine_mw": 0.0}
    c["desal_plant"] = float(_g(P, "desal.capex_usd_per_af_yr", 20000)) * v["desal_af"]
    c["intake_outfall"] = float(_g(P, "desal.intake_outfall_usd_per_af_yr", 2000)) * v["desal_af"]

    legs = list(source_legs(scenario, v["source_route_af"]))
    legs += [(d.get("route"), af) for d, af in v["releases"]]
    legs += [(cd["route"], af) for cd, af in v["coastal"] if cd.get("route") is not None]
    for route, af in legs:
        rc = route_capex(route, af, overrides)
        for k, x in rc.items():
            if k in mw:
                mw[k] += x
            else:
                c[k] += x
    # coastal local lift without a route row: pump station only
    pu = float(_g(P, "costs.pump_station_usd_per_mw", 2.5e6))
    for cd, af in v["coastal"]:
        if cd.get("route") is None:
            m = mw_avg(af, _coastal_pump_kwh(cd, P)) * PEAKING_FACTOR
            c["pump_station"] += pu * m
            mw["pump_mw"] += m
    hub = scenario.get("hub") or None
    if hub:
        c["hub_dam"] = dam_fill_cy(hub) * float(_g(P, "costs.dam_usd_per_cy", 30))
        tkm = _num(hub.get("tunnel_km"))
        if tkm > 0:  # hub-specific tunnel (e.g. divide crossing) not already in a route row
            q = _num(hub.get("tunnel_q_cfs"), v["inland_delivered_af"] / 1e6 * CFS_PER_MAFYR)
            c["hub_tunnel"] = float(_g(P, "hydraulics.tunnel.cost_per_mi_usd_mid", 250e6)) * tkm * 1000.0 / MI * _n_bores(q, P)
    base = sum(c.values())
    soft = float(_g(P, "costs.soft_cost_adder", 0.4))
    out = dict(c)
    out.update(mw)
    out.update(base_usd=base, soft_cost_usd=base * soft, total_usd=base * (1 + soft),
               desal_total_usd=(c["desal_plant"] + c["intake_outfall"]) * (1 + soft),
               conveyance_total_usd=(base - c["desal_plant"] - c["intake_outfall"]) * (1 + soft))
    return out


# --------------------------------------------------------------------------------------
# storage value
# --------------------------------------------------------------------------------------
def storage_value(scenario: dict, overrides: dict | None = None) -> dict:
    """Hub as pumped-storage upper reservoir.

    storage_gwh: hub['storage_gwh'] if given, else storage_maf x storage_head_ft (ideal).
    Energy-limited arbitrage = net GWh (x turbine eff) x cycles/yr; power-limited = storage_mw x
    capacity factor x 8766 h, storage_mw = hub['storage_mw'] or the scenario's installed turbine MW,
    CF = STORAGE_CF (PLACEHOLDER 0.25). Value = min(energy, power limit) x spread [USD/yr].
    Excludes any added generator/pump cost. Reported as a separate credit, never inside usd_per_af by default."""
    P = params_with(overrides)
    hub = scenario.get("hub") or None
    zero = {"storage_gwh": 0.0, "storage_net_gwh": 0.0, "storage_mw": 0.0, "storage_shift_gwh_yr": 0.0,
            "storage_usd_yr_uncapped": 0.0, "storage_usd_yr": 0.0}
    if not hub:
        return zero
    gwh = _num(hub.get("storage_gwh"), float("nan"))
    if math.isnan(gwh):
        gwh = pumped_storage_gwh(_num(hub.get("storage_maf")), _num(hub.get("storage_head_ft")), overrides=overrides)
    et = float(_g(P, "hydraulics.turbine_eff", 0.85))
    cyc = float(_g(P, "power.storage_cycles_per_yr", 50))
    spread = float(_g(P, "power.storage_arbitrage_spread_usd_per_mwh", 30))
    mw = _num(hub.get("storage_mw"), float("nan"))
    if math.isnan(mw):
        mw = scenario_capex(scenario, overrides)["turbine_mw"]
    net = gwh * et
    e_lim = net * cyc
    p_lim = mw * STORAGE_CF * HOURS_PER_YR / 1000.0
    shift = min(e_lim, p_lim)
    return {"storage_gwh": gwh, "storage_net_gwh": net, "storage_mw": mw, "storage_shift_gwh_yr": shift,
            "storage_usd_yr_uncapped": e_lim * 1000.0 * spread, "storage_usd_yr": shift * 1000.0 * spread}


# --------------------------------------------------------------------------------------
# levelized cost
# --------------------------------------------------------------------------------------
def lcow(scenario: dict, power_usd_kwh: float, overrides: dict | None = None,
         include_storage_credit: bool = False) -> dict:
    """Annual cost components [USD/yr] and [USD/AF delivered]."""
    P = params_with(overrides)
    en = scenario_energy(scenario, overrides)
    cx = scenario_capex(scenario, overrides)
    crf = annuity_factor(float(_g(P, "costs.discount_rate", 0.05)), float(_g(P, "costs.life_years", 50)))
    af = en["delivered_af"]
    ann = {
        "capital_desal_usd": cx["desal_total_usd"] * crf,
        "capital_conveyance_usd": cx["conveyance_total_usd"] * crf,
        "om_desal_usd": float(_g(P, "desal.om_usd_per_af", 250)) * en["desal_af"],
        "om_conveyance_usd": float(_g(P, "costs.om_fraction_capex_conveyance", 0.01)) * cx["conveyance_total_usd"],
        "energy_desal_usd": en["desal_kwh"] * power_usd_kwh,
        "energy_conveyance_usd": (en["pump_kwh"] - en["turbine_kwh"]) * power_usd_kwh,
    }
    sv = storage_value(scenario, overrides)
    ann["storage_credit_usd"] = -sv["storage_usd_yr"] if include_storage_credit else 0.0
    total = sum(ann.values())
    out = {k: x for k, x in ann.items()}
    out.update({k.replace("_usd", "_usd_per_af"): (x / af if af > 0 else float("nan")) for k, x in ann.items()})
    out.update(annual_total_usd=total, usd_per_af=total / af if af > 0 else float("nan"), crf=crf,
               power_usd_kwh=power_usd_kwh, storage_usd_yr=sv["storage_usd_yr"],
               storage_credit_usd_per_af=sv["storage_usd_yr"] / af if af > 0 else float("nan"),
               gas_power_usd_per_kwh=en["gas_usd_per_kwh"])
    return out


def usd_per_af(scenario: dict, power_usd_kwh: float, overrides: dict | None = None,
               include_storage_credit: bool = False) -> float:
    """Levelized (annualized capex + O&M + energy) / AF delivered [USD/AF] at one power price."""
    return lcow(scenario, power_usd_kwh, overrides, include_storage_credit)["usd_per_af"]


def usd_per_af_table(scenario: dict, overrides: dict | None = None) -> pd.DataFrame:
    """One row per power price in params power.price_usd_per_kwh plus the gas-fired fuel-cost line."""
    P = params_with(overrides)
    prices = list(P.get("power", {}).get("price_usd_per_kwh", [0.01, 0.03, 0.06]))
    gas = scenario_energy(scenario, overrides)["gas_usd_per_kwh"]
    rows = []
    for label, p in [(f"p{p:.2f}", p) for p in prices] + [("gas_fuel", gas)]:
        d = lcow(scenario, p, overrides)
        d["price_case"] = label
        rows.append(d)
    return pd.DataFrame(rows)


def scenario_metrics(scenario: dict, overrides: dict | None = None) -> dict:
    """One flat row of headline numbers + scoring criteria for outputs/hub_ranking.csv."""
    P = params_with(overrides)
    en = scenario_energy(scenario, overrides)
    cx = scenario_capex(scenario, overrides)
    sv = storage_value(scenario, overrides)
    hub = scenario.get("hub") or {}
    tun_mi = sum(_num(_row(r).get("tunnel_mi")) for r in
                 [scenario.get("source_route")] + [s["route"] for s in scenario.get("source_routes") or []]
                 + [d.get("route") for d in scenario.get("deliveries", []) or []])
    row = {"id": scenario.get("id"), "has_hub": bool(scenario.get("hub")),
           "delivered_maf_yr": en["delivered_af"] / 1e6, "desal_maf_yr": en["desal_af"] / 1e6,
           "hub_evap_maf_yr": en["hub_evap_af"] / 1e6,
           "net_twh_yr": en["net_twh"], "gross_twh_yr": en["gross_twh"], "net_gw": en["net_gw"],
           "desal_twh_yr": en["desal_twh"], "pump_twh_yr": en["pump_twh"], "turbine_twh_yr": en["turbine_twh"],
           "net_kwh_per_af": en["net_kwh_per_af"], "gravity_fraction": en["gravity_fraction"],
           "gas_bcf_yr": en["gas_bcf"], "capex_busd": cx["total_usd"] / 1e9,
           "pump_mw": cx["pump_mw"], "turbine_mw": cx["turbine_mw"],
           "storage_gwh": sv["storage_gwh"], "storage_musd_yr": sv["storage_usd_yr"] / 1e6,
           "tunnel_km": tun_mi * MI / 1000.0 + _num(hub.get("tunnel_km")),
           "max_dam_height_ft": _num(hub.get("dam_height_ft")),
           "seismic": _num(hub.get("seismic"), float("nan")) if hub else 0.0}
    for p in P.get("power", {}).get("price_usd_per_kwh", [0.01, 0.03, 0.06]):
        row[f"usd_per_af_p{int(round(p * 100)):02d}"] = usd_per_af(scenario, p, overrides)
    row["usd_per_af_gas"] = usd_per_af(scenario, en["gas_usd_per_kwh"], overrides)
    return row


# --------------------------------------------------------------------------------------
# sensitivity
# --------------------------------------------------------------------------------------
def default_sensitivity_ranges(P: dict | None = None) -> dict:
    """param key -> (low, high). 'power' is the power price passed to usd_per_af, not a params key."""
    P = P or load_params()
    lake_opts = P.get("demand", {}).get("nevada_lake_area_sqmi", {}).get("options", [500, 5000])
    prices = P.get("power", {}).get("price_usd_per_kwh", [0.01, 0.03, 0.06])
    return {
        "power": (min(prices), max(prices)),
        "desal.kwh_per_af": (_g(P, "desal.kwh_per_af", 2000, "low"), _g(P, "desal.kwh_per_af", 4000, "high")),
        "desal.capex_usd_per_af_yr": (_g(P, "desal.capex_usd_per_af_yr", 12000, "low"),
                                      _g(P, "desal.capex_usd_per_af_yr", 30000, "high")),
        "costs.pipe_usd_per_in_lf": (_g(P, "costs.pipe_usd_per_in_lf", 10, "low"),
                                     _g(P, "costs.pipe_usd_per_in_lf", 20, "high")),
        "lakes.net_evap_ft_per_yr": (_g(P, "lakes.net_evap_ft_per_yr", 3, "low"),
                                     _g(P, "lakes.net_evap_ft_per_yr", 5, "high")),
        "demand.nevada_lake_area_sqmi": (min(lake_opts), max(lake_opts)),
        "hydraulics.tunnel.cost_per_mi_usd_mid": (150e6, 500e6),   # params note: sensitivity 150-500 M$/mi
        "costs.soft_cost_adder": (_g(P, "costs.soft_cost_adder", 0.3, "low"), _g(P, "costs.soft_cost_adder", 0.5, "high")),
    }


def sensitivity(scenario: dict, param_overrides: dict | None = None, metric: str = "usd_per_af",
                power_usd_kwh: float | None = None, base_overrides: dict | None = None) -> pd.DataFrame:
    """Tornado table: one row per param with (param, base_value, low_value, high_value, metric_base,
    metric_low, metric_high, swing). param_overrides: {key: (low, high)} (default: default_sensitivity_ranges).
    metric: 'usd_per_af' (at power_usd_kwh, default the middle params price) or any scenario_energy key
    (e.g. 'net_kwh_per_af', 'net_twh')."""
    P = params_with(base_overrides)
    prices = P.get("power", {}).get("price_usd_per_kwh", [0.01, 0.03, 0.06])
    p0 = float(power_usd_kwh if power_usd_kwh is not None else sorted(prices)[len(prices) // 2])
    ranges = param_overrides or default_sensitivity_ranges(P)

    def m(over: dict, price: float) -> float:
        o = dict(base_overrides or {})
        o.update(over)
        if metric == "usd_per_af":
            return usd_per_af(scenario, price, o)
        if metric in ("capex_usd", "total_usd"):
            return scenario_capex(scenario, o)["total_usd"]
        return scenario_energy(scenario, o)[metric]

    base = m({}, p0)
    rows = []
    for key, (lo, hi) in ranges.items():
        if key == "power":
            ml, mh, bv = m({}, lo), m({}, hi), p0
        else:
            ml, mh, bv = m({key: lo}, p0), m({key: hi}, p0), _g(P, key, None, "mid" if key == "costs.pipe_usd_per_in_lf" else "value")
        rows.append({"param": key, "base_value": bv, "low_value": lo, "high_value": hi, "metric": metric,
                     "metric_base": base, "metric_low": ml, "metric_high": mh, "swing": abs(mh - ml)})
    return pd.DataFrame(rows).sort_values("swing", ascending=False).reset_index(drop=True)


if __name__ == "__main__":  # quick demo on a synthetic 1 MAF/yr hub scenario
    demo = {"id": "DEMO", "hub": {"elev_ft": 6000, "storage_maf": 5, "dam_height_ft": 200, "tunnel_km": 0,
                                   "area_acres": 30000, "storage_head_ft": 4000},
            "source_route": {"length_mi": 400, "tunnel_mi": 0, "d_in": 144, "n_pipes": 2,
                             "pump_kwh_per_af": 7500, "turbine_kwh_per_af": 0},
            "deliveries": [{"dest_id": "LAKE_MEAD", "maf_yr": 1.0, "gravity": True,
                            "route": {"length_mi": 250, "tunnel_mi": 0, "d_in": 144, "n_pipes": 2,
                                      "pump_kwh_per_af": 0, "turbine_kwh_per_af": 3800}}],
            "coastal_deliveries": []}
    print(pd.Series(scenario_metrics(demo)).to_string())
    print(sensitivity(demo).to_string())
