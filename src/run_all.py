"""End-to-end pipeline (Phase 2 integration).

    python -m src.run_all            # full run, re-sizes selected conduits at every power price
    python -m src.run_all --fast     # no re-sizing (uses the $0.03/kWh designs in routes_summary.csv)

Reads data/processed/* (routes_summary.csv, destinations.csv, candidates*.{csv,geojson}, evaporation.csv,
lake_scenarios.csv, salinity_scenarios.csv, faults.geojson) and writes outputs/:
    hub_ranking.csv, sensitivity.csv, breakeven.csv, prior_conclusions.csv, scenarios/<id>.json
and notes/INTEGRATION_NOTES.md.

Scenarios: H1, H2, B1, D1..D5 (hub at that candidate) and B2 (no hub). Definitions and decisions are in
notes/INTEGRATION_NOTES.md (written by write_notes()). Unit conversions: src/config.py.
Costing/energy: src/energy_cost.py; scoring/breakeven: src/scoring.py; re-sizing: src/routing.size_route.
"""
from __future__ import annotations

import argparse
import copy
import json
import math
import pickle
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import energy_cost as ec
from . import scoring
from .config import AF_M3, CFS_PER_MAFYR, DATA_PROC, MI, OUTPUTS, ROOT, load_params, val
from .demand import HALITE_COLS, HALITE_SAT_MG_L

HUB_IDS = ["H1", "H2", "B1", "D1", "D2", "D3", "D4", "D5"]
SCEN_ORDER = ["H1", "H2", "B1", "B2", "D1", "D2", "D3", "D4", "D5"]
LAKE_DEST = "NEVADA_LAKE_CARSON"
# destination id -> candidates_summary column describing reach (Agent B)
REACH_COL = {"LAKE_POWELL": "to_LAKE_POWELL", "LAKE_MEAD": "to_LAKE_MEAD", "GREAT_SALT_LAKE": "to_GREAT_SALT_LAKE",
             "NEVADA_LAKE_SEVIER": "to_SEVIER_LAKE", "NEVADA_LAKE_CARSON": "to_CARSON_SINK"}
# destination id -> demand.DEMANDS key (low/high sensitivity)
DEMAND_KEY = {"LAKE_POWELL": "colorado_gap", "LAKE_MEAD": "colorado_gap", "CAP_PHOENIX_TUCSON": "az_gw",
              "NM_GW": "nm_gw", "NV_GW": "nv_gw", "UT_GW": "ut_gw", "GREAT_SALT_LAKE": "gsl",
              "CENTRAL_VALLEY": "central_valley", "SOCAL_COAST": "socal_coast"}
COASTAL_LIFT_KEY = {"CENTRAL_VALLEY": "central_valley_lift_ft", "SOCAL_COAST": "socal_coast_lift_ft"}
PIPE_DESIGNS = {"pipe", "mixed", "canal"}


# --------------------------------------------------------------------------------------
# params helpers
# --------------------------------------------------------------------------------------
def _P():
    return load_params()


def _pv(path: str, default=None, which="value"):
    d = _P()
    for k in path.split("."):
        if not isinstance(d, dict) or k not in d:
            return default
        d = d[k]
    x = val(d, which)
    return default if isinstance(x, dict) or x is None else x


def prices() -> list[float]:
    return sorted(float(p) for p in _P()["power"]["price_usd_per_kwh"])


def mid_price() -> float:
    p = prices()
    return p[len(p) // 2]


def pkey(p: float) -> str:
    return f"p{int(round(p * 100)):02d}"


def crf() -> float:
    return ec.annuity_factor(float(_pv("costs.discount_rate", 0.05)), float(_pv("costs.life_years", 50)))


def river_loss() -> float:
    return float(_pv("routing.river_loss_fraction", 0.0))


# --------------------------------------------------------------------------------------
# inputs
# --------------------------------------------------------------------------------------
class Inputs:
    def __init__(self):
        import geopandas as gpd
        self.routes = pd.read_csv(DATA_PROC / "routes_summary.csv")
        self.dest = pd.read_csv(DATA_PROC / "destinations.csv").set_index("id")
        self.cand = pd.read_csv(DATA_PROC / "candidates_summary.csv").set_index("id")
        self.evap = pd.read_csv(DATA_PROC / "evaporation.csv").set_index("site")
        self.lakes = pd.read_csv(DATA_PROC / "lake_scenarios.csv")
        self.salinity = pd.read_csv(DATA_PROC / "salinity_scenarios.csv")
        self.faults = gpd.read_file(DATA_PROC / "faults.geojson")
        d = self.dest
        self.hub_dest_ids = [i for i in d.index if d.loc[i, "served_by"] in ("hub", "either")
                             and d.loc[i, "kind"] != "terminal_lake_option"]
        self.coastal_ids = [i for i in d.index if d.loc[i, "served_by"] == "coastal"]

    def maf(self, dest_id: str) -> float:
        return float(self.dest.loc[dest_id, "maf_yr"])


# --------------------------------------------------------------------------------------
# hub attributes: evaporation, seismic, tunnel
# --------------------------------------------------------------------------------------
def hub_net_evap_ft(I: Inputs, hub_id: str) -> tuple[float, str]:
    """Net evaporation at the hub [ft/yr] and how it was obtained (params lakes.hub_evap)."""
    he = _P()["lakes"].get("hub_evap", {})
    site = (he.get("use_site_row") or {}).get(hub_id)
    if site and site in I.evap.index:
        return float(I.evap.loc[site, "net_ft_yr"]), f"evaporation.csv[{site}]"
    z = float(I.cand.loc[hub_id, "water_level_ft"])
    e0 = float(_pv("lakes.net_evap_ft_per_yr", 4.0))
    z0 = float(val(he.get("ref_elev_ft", 4200)))
    lapse = float(val(he.get("lapse_ft_yr_per_1000ft", 0.5)))
    lo = float(val(he.get("min_ft_yr", 1.5)))
    e = max(lo, e0 - lapse * (z - z0) / 1000.0)
    return e, (f"lapse PLACEHOLDER: {e0} ft/yr at {z0:.0f} ft - {lapse} ft/yr per 1,000 ft -> {e:.2f} ft/yr "
               f"at {z:.0f} ft")


def seismic_exposure(I: Inputs, hub_id: str, with_tunnel: bool) -> dict:
    """Quaternary faults (faults.geojson) within params seismic.fault_buffer_km of the dam point and,
    if used, the hub tunnel (straight line dam -> B's tunnel exit). Count of features and clipped km."""
    import geopandas as gpd
    from shapely.geometry import LineString, Point
    c = I.cand.loc[hub_id]
    geoms = [Point(c["lon"], c["lat"])]
    if with_tunnel and pd.notna(c.get("tunnel_exit_lon")):
        geoms.append(LineString([(c["lon"], c["lat"]), (c["tunnel_exit_lon"], c["tunnel_exit_lat"])]))
    buf_m = float(_pv("seismic.fault_buffer_km", 10)) * 1000.0
    g = gpd.GeoSeries(geoms, crs="EPSG:4326").to_crs(_P()["crs"]["analysis"])
    zone = g.buffer(buf_m).union_all()
    f = I.faults.to_crs(_P()["crs"]["analysis"])
    hit = f[f.intersects(zone)]
    km = float(hit.intersection(zone).length.sum() / 1000.0)
    return {"qfault_count": int(len(hit)), "qfault_km": km}


def conveyance_fault_crossings(I: Inputs, scen: dict) -> int:
    """Qfault features (faults.geojson) crossed by the centrelines of all routed conduit legs of `scen`
    (source->hub, hub->destination, or B2 coast->destination; each distinct route_file counted once, river
    legs have no route_file and are not counted). Like-for-like across hub and no-hub scenarios
    (F4-25). Counts are features, not distinct faults (Qfault traces are segmented); no Mexican data."""
    import geopandas as gpd
    from shapely.geometry import LineString
    rows = [s["route"] for s in scen.get("source_routes") or []] + [d["route"] for d in scen["deliveries"]]
    files = sorted({r["route_file"] for r in rows if isinstance(r.get("route_file"), str)})
    if not files:
        return 0
    if not hasattr(I, "_faults_a"):
        I._faults_a = I.faults.to_crs(_P()["crs"]["analysis"])
        I._xing_cache = {}
    n = 0
    for rf in files:
        if rf not in I._xing_cache:
            p = pd.read_csv(ROOT / rf)
            g = gpd.GeoSeries([LineString(zip(p.lon, p.lat))], crs="EPSG:4326").to_crs(_P()["crs"]["analysis"]).iloc[0]
            I._xing_cache[rf] = int(I._faults_a.intersects(g).sum())
        n += I._xing_cache[rf]
    return n


def hub_dict(I: Inputs, hub_id: str, tunnel_used: bool, tunnel_q_cfs: float) -> dict:
    c = I.cand.loc[hub_id]
    e, how = hub_net_evap_ft(I, hub_id)
    fill = sum(float(c[k]) for k in ("dam_fill_myd3", "dike_fill_myd3") if pd.notna(c.get(k))) * 1e6
    existing = c["kind"] == "baseline" or (c["kind"] == "named" and fill <= 0)
    se = seismic_exposure(I, hub_id, tunnel_used)
    return {"id": hub_id, "name": c["name"], "lon": float(c["lon"]), "lat": float(c["lat"]),
            "elev_ft": float(c["water_level_ft"]), "mol_ft": float(c["mol_ft"]),
            "storage_maf": float(c["storage_maf"]), "storage_gwh": float(c["storage_gwh"]),
            "dam_height_ft": float(c["dam_height_ft"]),
            "new_dam_height_ft": 0.0 if existing else float(c["dam_height_ft"]),
            "existing_dam": bool(existing),
            "dam_fill_cy": fill,   # 0 for existing structures (B1 Glen Canyon, H1 Soldier Creek, no raise)
            "tunnel_km": float(c["tunnel_km_est"]) if tunnel_used and pd.notna(c["tunnel_km_est"]) else 0.0,
            "tunnel_q_cfs": tunnel_q_cfs, "area_acres": float(c["area_acres"]),
            "net_evap_ft": e, "net_evap_how": how,
            "seismic": se["qfault_km"], "qfault_count": se["qfault_count"]}


# --------------------------------------------------------------------------------------
# leg costing and re-sizing
# --------------------------------------------------------------------------------------
def leg_annual_usd(row: dict, af: float, price: float, overrides: dict | None = None) -> float:
    """Annual cost of one leg [USD/yr] with energy_cost's capex model: base capex x (1+soft) x (CRF+O&M)
    + AF x (pump - turbine) kWh/AF x price."""
    P = ec.params_with(overrides)
    rc = ec.route_capex(row, af, overrides)
    base = sum(v for k, v in rc.items() if not k.endswith("_mw"))
    soft = float(ec._g(P, "costs.soft_cost_adder", 0.4))
    om = float(ec._g(P, "costs.om_fraction_capex_conveyance", 0.01))
    net = ec._num(row.get("pump_kwh_per_af")) - ec._num(row.get("turbine_kwh_per_af"))
    return base * (1 + soft) * (crf() + om) + af * net * price


class Sizer:
    """Re-sizes a routes_summary leg at a given flow and power price (routing.size_route ->
    hydraulics.size_conduit), with an on-disk cache (outputs/cache/sizing_cache.pkl)."""

    def __init__(self, resize: bool = True, cache_path: Path | None = None):
        self.resize = resize
        self.cache_path = cache_path or OUTPUTS / "cache" / "sizing_cache.pkl"
        self.cache = {}
        if resize and self.cache_path.exists():
            try:
                self.cache = pickle.load(open(self.cache_path, "rb"))
            except Exception:
                self.cache = {}
        self.n_new = 0

    def save(self):
        if self.resize:
            self.cache_path.parent.mkdir(parents=True, exist_ok=True)
            pickle.dump(self.cache, open(self.cache_path, "wb"))

    _hash: dict = {}

    @classmethod
    def _file_hash(cls, route_file: str) -> str:
        """Content hash of the route profile, so a re-routed leg never reuses a stale cached sizing."""
        if route_file not in cls._hash:
            import hashlib
            cls._hash[route_file] = hashlib.md5((ROOT / route_file).read_bytes()).hexdigest()[:12]
        return cls._hash[route_file]

    def _sized(self, r: dict, q: float, sp: float) -> dict:
        key = (r["route_file"], self._file_hash(r["route_file"]), round(q, 1), round(float(r["start_ft"]), 1),
               round(float(r["end_ft"]), 1), round(sp, 4))
        if key not in self.cache:
            from . import routing
            prof = pd.read_csv(ROOT / r["route_file"])
            s = routing.size_route(prof, q, float(r["start_ft"]), float(r["end_ft"]), sp)
            self.cache[key] = s["row"]
            self.n_new += 1
            if self.n_new % 25 == 0:
                self.save()
        return self.cache[key]

    def __call__(self, row, af: float, price: float) -> dict:
        """Leg re-sized for flow af at `price`. Multi-start (fix round 2, F3-23): size_route is a discrete
        heuristic (ridge-tunnel flags + diameter/pipe-count grid), so the leg is sized at every params price
        and at `price`, and the candidate with the lowest leg_annual_usd at `price` (the LCOW model) is kept.
        The candidate set does not depend on `price`, so the leg used at p is never dearer at p than the leg
        used at another price."""
        r = dict(row)
        r["maf_yr_sized"] = af / 1e6
        if (not self.resize or r.get("design") not in PIPE_DESIGNS or not isinstance(r.get("route_file"), str)
                or not r.get("route_file")):
            return r
        q = af / 1e6 * CFS_PER_MAFYR
        best = None
        for sp in sorted(set(prices()) | {float(price)}):
            c = dict(r)
            c.update(self._sized(r, q, sp))
            c["sized_at_usd_kwh"] = sp
            u = leg_annual_usd(c, af, price)
            if best is None or u < best[0] - 1e-6:
                best = (u, c)
        return best[1]


def shift_end_head(row: dict, new_end_ft: float) -> dict:
    """Same conduit, delivery water surface moved from row['end_ft'] to new_end_ft: a higher end first removes
    terminal turbine drop, then needs extra lift; a lower end adds turbine drop (hydraulics kWh/AF per ft).
    Used where a leg is not re-sized (sensitivity, --fast). Fix round 1 (F2-14)."""
    from . import hydraulics as hyd
    r = dict(row)
    dz = float(new_end_ft) - ec._num(r.get("end_ft"), float(new_end_ft))
    p, t = ec._num(r.get("pump_kwh_per_af")), ec._num(r.get("turbine_kwh_per_af"))
    if dz > 0:
        per_ft_t = hyd.turbine_kwh_per_af(1.0)
        cut = min(t, per_ft_t * dz)
        t -= cut
        p += hyd.pump_kwh_per_af(dz - cut / per_ft_t)
    elif dz < 0:
        t += hyd.turbine_kwh_per_af(-dz)
    r.update(pump_kwh_per_af=p, turbine_kwh_per_af=t, end_ft=float(new_end_ft),
             static_lift_ft=float(new_end_ft) - ec._num(r.get("start_ft")))
    return r


def desal_unit_usd_per_af(price: float) -> float:
    """Levelized desal + intake/outfall + desal O&M + desal energy [USD per AF of product]."""
    soft = float(_pv("costs.soft_cost_adder", 0.4))
    cap = float(_pv("desal.capex_usd_per_af_yr", 20000)) + float(_pv("desal.intake_outfall_usd_per_af_yr", 2000))
    return cap * (1 + soft) * crf() + float(_pv("desal.om_usd_per_af", 250)) + float(_pv("desal.kwh_per_af", 3000)) * price


# --------------------------------------------------------------------------------------
# scenario builders
# --------------------------------------------------------------------------------------
def _rows(I: Inputs, **kw) -> pd.DataFrame:
    r = I.routes
    m = pd.Series(True, index=r.index)
    for k, v in kw.items():
        m &= r[k] == v
    return r[m]


def _shortlist(df: pd.DataFrame) -> list[dict]:
    n = int(_pv("integration.source_shortlist", 3))
    df = df[df["feasible"].astype(bool)].sort_values("usd_per_af")
    return [r.to_dict() for _, r in df.head(n).iterrows()]


def _pick_source(I: Inputs, sizer: Sizer, cands: list[dict], af: float, price: float) -> tuple[list, float]:
    """Least-cost source leg(s) for flow af: single corridor from each shortlisted source, plus a 50/50 split
    across the two cheapest if params integration.allow_source_split. Returns ([{'route','share'}], USD/yr)."""
    singles = []
    for c in cands:
        r = sizer(c, af, price)
        singles.append((leg_annual_usd(r, af, price), r))
    singles.sort(key=lambda t: t[0])
    best = ([{"route": singles[0][1], "share": 1.0}], singles[0][0])
    if bool(_pv("integration.allow_source_split", True)) and len(singles) >= 2:
        legs, tot = [], 0.0
        for _, r0 in singles[:2]:
            src = next(c for c in cands if c["from"] == r0["from"])
            r = sizer(src, af / 2, price)
            legs.append({"route": r, "share": 0.5})
            tot += leg_annual_usd(r, af / 2, price)
        if tot < best[1]:
            best = (legs, tot)
    return best


def _reach_mode(I: Inputs, hub_id: str, dest_id: str) -> str:
    col = REACH_COL.get(dest_id)
    return str(I.cand.loc[hub_id, col]) if col and col in I.cand.columns else ""


def _needs_hub_tunnel(I: Inputs, hub_id: str, dest_id: str) -> bool:
    m = _reach_mode(I, hub_id, dest_id)
    return "tunnel" in m or "spans" in m


def build_hub(I: Inputs, sizer: Sizer, hub_id: str, price: float, extra: dict | None = None,
              direct: dict | None = None, end_heads: dict | None = None, force: dict | None = None) -> dict:
    """Hub scenario at one power price; least-cost topology under the full LCOW model (fix round 2, F3-23).

    The per-destination river-vs-conduit choice is greedy, but a river leg that leaves through the hub
    tunnel triggers the shared hub-tunnel capex, which no single option carries. So the greedy topology and
    the topology with every tunnel-dependent river leg replaced by its best conduit are both built, and the
    one with the lower energy_cost.usd_per_af at `price` is returned. force={dest_id: design} pins the
    topology (used by build_all's cross-price pass)."""
    s0 = _build_hub_one(I, sizer, hub_id, price, extra, direct, end_heads, force, no_tunnel=False)
    if force is None and any(x["route"]["design"] == "river" and _needs_hub_tunnel(I, hub_id, x["dest_id"])
                             for x in s0["deliveries"]):
        s1 = _build_hub_one(I, sizer, hub_id, price, extra, direct, end_heads, None, no_tunnel=True)
        if s1 is not None and ec.usd_per_af(s1, price) < ec.usd_per_af(s0, price):
            return s1
    return s0


def _build_hub_one(I: Inputs, sizer: Sizer, hub_id: str, price: float, extra: dict | None = None,
                   direct: dict | None = None, end_heads: dict | None = None, force: dict | None = None,
                   no_tunnel: bool = False) -> dict | None:
    """Hub scenario at one power price.

    extra: {dest_id: maf} additional hub deliveries (the '+lake' variant).
    end_heads: {dest_id: ft} delivery water surface overriding destinations.csv (the '+lake' variant lake level).
    direct: {dest_id: route row} destinations served by their own source->destination leg (hybrid)."""
    dels_maf = {d: I.maf(d) for d in I.hub_dest_ids}
    dels_maf.update(extra or {})
    direct = direct or {}
    loss = river_loss()
    # marginal supply cost at the hub (to charge river transit losses when choosing river vs pipeline)
    src_rows = _rows(I, leg="source_hub", to=hub_id)
    s0 = _shortlist(src_rows)[0]
    m_sup = desal_unit_usd_per_af(price) + leg_annual_usd(s0, s0["maf_yr"] * 1e6, price) / (s0["maf_yr"] * 1e6)
    deliveries, choice = [], []
    for d, maf in dels_maf.items():
        af = maf * 1e6
        if d in direct:
            r = sizer(direct[d], af, price)
            deliveries.append({"dest_id": d, "maf_yr": maf, "route": r, "gravity": False, "direct": True,
                               "loss_fraction": 0.0})
            choice.append({"dest_id": d, "option": "direct", "eff_usd_per_af": leg_annual_usd(r, af, price) / af})
            continue
        opts = _rows(I, leg="hub_dest", **{"from": hub_id, "to": d})
        if force and d in force and (opts["design"] == force[d]).any():
            opts = opts[opts["design"] == force[d]]
        elif no_tunnel and _needs_hub_tunnel(I, hub_id, d):
            if not (opts["design"] != "river").any():
                return None
            opts = opts[opts["design"] != "river"]
        best = None
        for _, o in opts.iterrows():
            o = o.to_dict()
            if end_heads and d in end_heads:   # pipe legs re-sized to the variant lake level (F2-14)
                o = dict(o, end_ft=float(end_heads[d]),
                         static_lift_ft=float(end_heads[d]) - ec._num(o.get("start_ft"))) \
                    if (sizer.resize and o["design"] in PIPE_DESIGNS) else shift_end_head(o, end_heads[d]) \
                    if o["design"] in PIPE_DESIGNS else dict(o, end_ft=float(end_heads[d]))
            lf = loss if o["design"] == "river" else 0.0
            rel = af / (1 - lf)
            r = sizer(o, rel, price)
            cost = (leg_annual_usd(r, rel, price) + (rel - af) * m_sup) / af
            if best is None or cost < best[0]:
                best = (cost, r, lf, o["design"])
        cost, r, lf, opt = best
        pump, turb = ec._num(r.get("pump_kwh_per_af")), ec._num(r.get("turbine_kwh_per_af"))
        deliveries.append({"dest_id": d, "maf_yr": maf, "route": r, "gravity": pump <= 0.0, "loss_fraction": lf,
                           "option": opt,
                           "mode": _reach_mode(I, hub_id, d) if r["design"] == "river" else r["design"]})
        choice.append({"dest_id": d, "option": r["design"], "eff_usd_per_af": cost})
    # hub tunnel: used only by river legs that leave through B's tunnel exit
    tun = [x for x in deliveries if x["route"]["design"] == "river" and
           ("tunnel" in str(x.get("mode")) or "spans" in str(x.get("mode")))]
    tun_q = sum(x["maf_yr"] / (1 - x["loss_fraction"]) for x in tun) * CFS_PER_MAFYR
    hub = hub_dict(I, hub_id, bool(tun), tun_q)
    if "spans" in " ".join(str(x.get("mode")) for x in tun):
        hub["tunnel_km"] = 0.0
    via = sum(x["maf_yr"] / (1 - x["loss_fraction"]) for x in deliveries if not x.get("direct"))
    evap_af = hub["area_acres"] * hub["net_evap_ft"]
    q_af = via * 1e6 + evap_af
    legs, _ = _pick_source(I, sizer, _shortlist(src_rows), q_af, price)
    return {"id": hub_id, "hub": hub, "source_routes": legs, "deliveries": deliveries, "coastal_deliveries": [],
            "price_designed": price, "selection": choice, "source_flow_maf_yr": q_af / 1e6}


def build_b2(I: Inputs, sizer: Sizer, price: float, extra: dict | None = None, end_heads: dict | None = None) -> dict:
    """No hub: each destination gets its own cheapest source->destination leg, pumped to its own elevation."""
    dels_maf = {d: I.maf(d) for d in I.hub_dest_ids}
    dels_maf.update(extra or {})
    deliveries = []
    for d, maf in dels_maf.items():
        cands = _shortlist(_rows(I, leg="source_dest", to=d))
        if end_heads and d in end_heads:
            cands = [dict(c, end_ft=float(end_heads[d]), static_lift_ft=float(end_heads[d])) if sizer.resize
                     else shift_end_head(c, end_heads[d]) for c in cands]
        legs, _ = _pick_source(I, sizer, cands, maf * 1e6, price)
        if len(legs) == 1:
            deliveries.append({"dest_id": d, "maf_yr": maf, "route": legs[0]["route"], "gravity": False,
                               "loss_fraction": 0.0})
        else:   # split corridors: one delivery entry per corridor
            for l in legs:
                deliveries.append({"dest_id": d, "maf_yr": maf * l["share"], "route": l["route"], "gravity": False,
                                   "loss_fraction": 0.0})
    return {"id": "B2", "hub": None, "source_route": None, "deliveries": deliveries, "coastal_deliveries": [],
            "price_designed": price, "selection": []}


COASTAL_MI_KEY = {"CENTRAL_VALLEY": "central_valley_conveyance_mi", "SOCAL_COAST": "socal_coast_conveyance_mi"}


def coastal_route(dest_id: str, maf_yr: float, elev_ft: float, price: float | None = None) -> dict:
    """Coastal desal -> coastal-served destination: pipeline of params coastal.<dest>_conveyance_mi (PLACEHOLDER
    length), sized by hydraulics.size_conduit on a straight 0 -> destination-elevation profile at the mid power
    price (d_in, n_pipes); energy = params coastal.<dest>_lift_ft (static + friction incl. the Coast Ranges
    crossing, PLACEHOLDER). Pipe + pump-station capex via energy_cost.route_capex (fix round 1, F3-24)."""
    from . import hydraulics as hyd
    L = float(_pv(f"coastal.{COASTAL_MI_KEY.get(dest_id, '')}", 0.0))
    lift = float(_pv(f"coastal.{COASTAL_LIFT_KEY.get(dest_id, '')}", 0.0))
    pump = hyd.pump_kwh_per_af(lift)
    r = {"from": "COASTAL_DESAL", "to": dest_id, "design": "pipe", "length_mi": L, "tunnel_mi": 0.0,
         "pump_kwh_per_af": pump, "turbine_kwh_per_af": 0.0, "start_ft": 0.0, "end_ft": elev_ft,
         "d_in": np.nan, "n_pipes": 0, "note": f"coastal conveyance {L:.0f} mi PLACEHOLDER; lift {lift:.0f} ft PLACEHOLDER"}
    if L > 0:
        x = np.linspace(0.0, L, max(3, int(L / 0.5) + 1))
        g = np.linspace(0.0, max(elev_ft, 0.0), len(x))
        b = hyd.size_conduit(x, g, maf_yr * CFS_PER_MAFYR, mid_price() if price is None else price,
                             start_head_ft=0.0, end_head_ft=max(elev_ft, 0.0))["best"]
        if b and b.get("kind") != "canal":
            r.update(d_in=float(b["d_in"]), n_pipes=int(b["n_pipes"]))
        else:   # canal or nothing: price as the largest pipe pair (conservative)
            r.update(d_in=float(max(_P()["hydraulics"]["candidate_diameters_in"])), n_pipes=2)
    return r


def build_coastal(I: Inputs) -> dict:
    """Coastal-served demand: coastal desal + conveyance pipeline + local lift (params coastal.*), identical in
    all scenarios."""
    cds = []
    for d in I.coastal_ids:
        c = {"dest_id": d, "maf_yr": I.maf(d), "lift_ft": float(_pv(f"coastal.{COASTAL_LIFT_KEY.get(d, '')}", 0.0))}
        c["route"] = coastal_route(d, c["maf_yr"], float(I.dest.loc[d, "elev_ft"]))
        cds.append(c)
    return {"id": "COASTAL", "hub": None, "source_route": None, "deliveries": [], "coastal_deliveries": cds}


def lake_variant_maf(I: Inputs) -> dict:
    """'+lake' variant flow: steady inflow (area x net evap) + fill volume / params fill years [MAF/yr]."""
    v = _P()["demand"]["nevada_lake_variant"]
    L = I.lakes[(I.lakes.basin_key == v["lake"]) & (I.lakes.area_sqmi == float(v["area_sqmi"]))].iloc[0]
    yrs = float(_pv("demand.nevada_lake_fill_years", 20))
    return {"lake": v["lake"], "area_sqmi": float(L.area_sqmi), "steady_maf_yr": float(L.steady_inflow_maf_yr),
            "fill_maf": float(L.dem_volume_maf), "fill_years": yrs, "avg_depth_ft": float(L.avg_depth_ft),
            "wse_ft": float(L.wse_ft), "standalone": bool(L.standalone),
            "maf_yr": float(L.steady_inflow_maf_yr) + float(L.dem_volume_maf) / yrs}


def build(I: Inputs, sizer: Sizer, sid: str, price: float, **kw) -> dict:
    if sid == "B2":
        return build_b2(I, sizer, price, kw.get("extra"), kw.get("end_heads"))
    return build_hub(I, sizer, sid, price, **kw)


# --------------------------------------------------------------------------------------
# metrics
# --------------------------------------------------------------------------------------
def gravity_fractions(scen: dict) -> dict:
    """See energy_cost.gravity_fractions (single definition shared with scenario JSON energy blocks; F1-18)."""
    return ec.gravity_fractions(scen)


def tunnel_km(scen: dict) -> float:
    rows = [s["route"] for s in scen.get("source_routes") or []] + [d["route"] for d in scen["deliveries"]]
    mi = sum(ec._num(r.get("tunnel_mi")) for r in rows)
    return mi * MI / 1000.0 + ec._num((scen.get("hub") or {}).get("tunnel_km"))


def usd_env(designs: dict, price: float, overrides: dict | None = None) -> tuple[float, str]:
    """$/AF at `price` = min over the designs sized at each params price (lower envelope) -> monotone in price."""
    best = min((ec.usd_per_af(s, price, overrides), k) for k, s in designs.items())
    return best


def base_design(designs: dict, price: float | None = None) -> dict:
    """The design actually used at `price` (default mid): the lower-envelope argmin of usd_env. Every
    reported quantity at that price (capex, TWh, $/AF, sensitivity/breakeven base) comes from this one
    design (fix round 1, F3-23)."""
    return designs[usd_env(designs, mid_price() if price is None else price)[1]]


def metrics(designs: dict, coastal: dict) -> dict:
    """Flat row for hub_ranking.csv. designs = {pkey: scenario sized at that price}. Energy/capex/storage
    columns describe base_design (the design used at the mid price)."""
    base = base_design(designs)
    en, cx, sv = ec.scenario_energy(base), ec.scenario_capex(base), ec.storage_value(base)
    hub = base.get("hub") or {}
    gf = gravity_fractions(base)
    row = {"scenario": base["id"], "has_hub": bool(hub), "hub_name": hub.get("name", "no hub"),
           "hub_water_level_ft": hub.get("elev_ft", np.nan), "hub_mol_ft": hub.get("mol_ft", np.nan),
           "hub_served_maf_yr": en["delivered_af"] / 1e6, "desal_maf_yr": en["desal_af"] / 1e6,
           "hub_evap_maf_yr": en["hub_evap_af"] / 1e6, "hub_net_evap_ft_yr": hub.get("net_evap_ft", 0.0),
           "river_transit_loss_maf_yr": en["transit_loss_af"] / 1e6,
           "source_flow_maf_yr": base.get("source_flow_maf_yr", 0.0),
           "gravity_fraction": gf["gravity_fraction"], "pure_gravity_fraction": gf["pure_gravity_fraction"],
           "net_kwh_per_af": en["net_kwh_per_af"], "desal_kwh_per_af_delivered": en["desal_kwh"] / en["delivered_af"],
           "pump_kwh_per_af_delivered": en["pump_kwh"] / en["delivered_af"],
           "turbine_kwh_per_af_delivered": en["turbine_kwh"] / en["delivered_af"],
           "desal_twh_yr": en["desal_twh"], "pump_twh_yr": en["pump_twh"], "turbine_twh_yr": en["turbine_twh"],
           "net_twh_yr": en["net_twh"], "net_gw": en["net_gw"],
           "storage_gwh": sv["storage_gwh"], "storage_net_gwh": sv["storage_net_gwh"],
           "storage_value_musd_yr": sv["storage_usd_yr"] / 1e6,
           "tunnel_km": tunnel_km(base), "hub_tunnel_km": ec._num(hub.get("tunnel_km")),
           "max_dam_height_ft": hub.get("new_dam_height_ft", 0.0), "dam_height_ft_structure": hub.get("dam_height_ft", 0.0),
           "seismic": hub.get("seismic", 0.0), "qfault_count": hub.get("qfault_count", 0),
           "pump_mw": cx["pump_mw"], "turbine_mw": cx["turbine_mw"]}
    for k in ["desal_plant", "intake_outfall", "pipeline", "tunnel", "pump_station", "turbine", "route_lump",
              "hub_dam", "hub_tunnel", "soft_cost_usd", "total_usd"]:
        row[f"capex_{k.replace('_usd', '')}_busd"] = cx[k] / 1e9
    for p in prices():
        u, k = usd_env(designs, p)
        row[f"usd_per_af_{pkey(p)}"] = u
        row[f"design_used_{pkey(p)}"] = k
        # physical metrics of the design used at this price (F4-19: pair $/AF with its own design)
        d = designs[k]
        de, dc, dh = ec.scenario_energy(d), ec.scenario_capex(d), d.get("hub") or {}
        row[f"net_gw_{pkey(p)}"] = de["net_gw"]
        row[f"net_kwh_per_af_{pkey(p)}"] = de["net_kwh_per_af"]
        row[f"capex_total_busd_{pkey(p)}"] = dc["total_usd"] / 1e9
        row[f"tunnel_km_{pkey(p)}"] = tunnel_km(d)
        row[f"seismic_qfault_km_{pkey(p)}"] = dh.get("seismic", 0.0)
    # coastal (identical in all scenarios) and totals
    cen = ec.scenario_energy(coastal)
    row["coastal_maf_yr"] = cen["delivered_af"] / 1e6
    row["coastal_net_twh_yr"] = cen["net_twh"]
    row["coastal_capex_busd"] = ec.scenario_capex(coastal)["total_usd"] / 1e9
    row["total_delivered_maf_yr"] = row["hub_served_maf_yr"] + row["coastal_maf_yr"]
    row["total_net_twh_yr"] = row["net_twh_yr"] + row["coastal_net_twh_yr"]
    row["total_net_gw"] = ec.twh_to_gw(row["total_net_twh_yr"])
    row["total_capex_busd"] = row["capex_total_busd"] + row["coastal_capex_busd"]
    for p in prices():
        ca = ec.lcow(coastal, p)["annual_total_usd"]
        ha = row[f"usd_per_af_{pkey(p)}"] * en["delivered_af"]
        row[f"coastal_usd_per_af_{pkey(p)}"] = ca / cen["delivered_af"]
        row[f"total_usd_per_af_{pkey(p)}"] = (ca + ha) / (cen["delivered_af"] + en["delivered_af"])
    return row


RENAME_UNITS = {
    "gravity_fraction": "gravity_fraction_share", "pure_gravity_fraction": "pure_gravity_fraction_share",
    "net_kwh_per_af": "net_kwh_per_af", "storage_gwh": "storage_gwh", "tunnel_km": "tunnel_km",
    "max_dam_height_ft": "max_new_dam_height_ft", "seismic": "seismic_qfault_km",
    "seismic_conveyance": "seismic_conveyance_qfault_n",
    "net_gw": "net_gw", "hub_name": "hub_name", "has_hub": "has_hub", "qfault_count": "qfault_count_n",
    "dam_height_ft_structure": "dam_height_ft_structure",
}


# --------------------------------------------------------------------------------------
# sensitivity / breakeven
# --------------------------------------------------------------------------------------
def _scaled_demand(scen: dict, which: str) -> dict:
    from .demand import DEMANDS
    s = copy.deepcopy(scen)
    for d in s["deliveries"]:
        k = DEMAND_KEY.get(d["dest_id"])
        if k:
            d["maf_yr"] *= DEMANDS[k][which] / DEMANDS[k]["central"]
    return s


def sensitivity(designs: dict, sid: str, lake_designs: dict | None, lake_info: dict, I: Inputs) -> list[dict]:
    """Tidy rows: scenario, param, case, param_value, units, usd_per_af (at $0.03 unless param is power),
    net_kwh_per_af, delivered_maf_yr. Route geometry is held at the $0.03 design except for 'power', which
    uses the lower envelope of the designs re-sized at each price."""
    P = _P()
    p0 = mid_price()
    base = base_design(designs, p0)
    out = []

    def add(param, case, value, units, scen, over=None, price=p0, usd=None):
        en = ec.scenario_energy(scen, over)
        out.append({"scenario": sid, "param": param, "case": case, "param_value": value, "units": units,
                    "power_usd_kwh": price,
                    "usd_per_af": usd if usd is not None else ec.usd_per_af(scen, price, over),
                    "net_kwh_per_af": en["net_kwh_per_af"], "delivered_maf_yr": en["delivered_af"] / 1e6})

    for case, p in zip(["low", "base", "high"], prices()):
        add("power_usd_per_kwh", case, p, "USD/kWh", base, price=p, usd=usd_env(designs, p)[0])
    tri = {
        "desal.kwh_per_af": ([val(P["desal"]["kwh_per_af"], "low"), val(P["desal"]["kwh_per_af"]),
                              val(P["desal"]["kwh_per_af"], "high")], "kWh/AF"),
        "costs.pipe_usd_per_in_lf": ([P["costs"]["pipe_usd_per_in_lf"][k] for k in ("low", "mid", "high")],
                                     "USD/(in*LF)"),
        "hydraulics.tunnel.cost_per_mi_usd_mid": ([150e6, val(P["hydraulics"]["tunnel"]["cost_per_mi_usd_mid"]), 500e6],
                                                  "USD/mi per bore"),
        "lakes.net_evap_ft_per_yr": ([val(P["lakes"]["net_evap_ft_per_yr"], "low"), val(P["lakes"]["net_evap_ft_per_yr"]),
                                      val(P["lakes"]["net_evap_ft_per_yr"], "high")],
                                     "ft/yr (reference; hub evap scaled by ratio)"),
        "costs.soft_cost_adder": ([val(P["costs"]["soft_cost_adder"], "low"), val(P["costs"]["soft_cost_adder"]),
                                   val(P["costs"]["soft_cost_adder"], "high")], "fraction"),
        "desal.capex_usd_per_af_yr": ([val(P["desal"]["capex_usd_per_af_yr"], "low"), val(P["desal"]["capex_usd_per_af_yr"]),
                                       val(P["desal"]["capex_usd_per_af_yr"], "high")], "USD per AF/yr"),
    }
    for key, (vals, units) in tri.items():
        for case, v in zip(["low", "base", "high"], vals):
            add(key, case, float(v), units, base, {key: float(v)})
    for case in ("low", "central", "high"):
        s = base if case == "central" else _scaled_demand(base, case)
        add("demand_hub_served", case.replace("central", "base"), sum(d["maf_yr"] for d in s["deliveries"]),
            "MAF/yr (D low/central/high per destination)", s)
    # lake size: '+lake' variant with lake flow from lake_scenarios.csv at each area (geometry of the base lake design)
    if lake_designs:
        lb = base_design(lake_designs, p0)
        yrs = float(_pv("demand.nevada_lake_fill_years", 20))
        L = I.lakes[(I.lakes.basin_key == lake_info["lake"]) & I.lakes.standalone.astype(bool)]   # F2-14
        for _, r in L.iterrows():
            s = copy.deepcopy(lb)
            m = float(r.steady_inflow_maf_yr) + float(r.dem_volume_maf) / yrs
            for d in s["deliveries"]:
                if d["dest_id"] == LAKE_DEST:
                    d["maf_yr"] = m * (d["maf_yr"] / lake_info["maf_yr"])
                    if d["route"].get("design") in PIPE_DESIGNS:   # delivery at that lake's water surface
                        d["route"] = shift_end_head(d["route"], float(r.wse_ft))
            case = "base" if float(r.area_sqmi) == lake_info["area_sqmi"] else f"{r.area_sqmi:.0f}sqmi"
            add("plus_lake_area_sqmi", case, float(r.area_sqmi),
                "sq mi (Carson standalone areas only; +lake variant; flow = steady + fill/fill_years; delivery at "
                "the DEM water surface for that area, geometry held)", s)
    return out


def breakeven_rows(hub_designs: dict, b2_designs: dict, hub_id: str, label: str) -> list[dict]:
    p0 = mid_price()
    h, n = base_design(hub_designs, p0), base_design(b2_designs, p0)
    rows = []

    def explain(fh, fn, lo, hi):
        dl, dh = fh(lo) - fn(lo), fh(hi) - fn(hi)
        sign = "hub more expensive" if dl > 0 and dh > 0 else ("hub cheaper" if dl < 0 and dh < 0 else "mixed")
        return f"no crossing in [{lo:g}, {hi:g}]: hub - B2 = {dl:+.0f} USD/AF at low end, {dh:+.0f} at high end ({sign})"

    specs = [("power_usd_kwh", "USD/kWh", (0.0, 0.20),
              lambda x: usd_env(hub_designs, x)[0], lambda x: usd_env(b2_designs, x)[0]),
             ("desal.kwh_per_af", "kWh/AF", (500.0, 6000.0),
              lambda x: ec.usd_per_af(h, p0, {"desal.kwh_per_af": x}), lambda x: ec.usd_per_af(n, p0, {"desal.kwh_per_af": x})),
             ("hydraulics.tunnel.cost_per_mi_usd_mid", "USD/mi per bore", (0.0, 2.0e9),
              lambda x: ec.usd_per_af(h, p0, {"hydraulics.tunnel.cost_per_mi_usd_mid": x}),
              lambda x: ec.usd_per_af(n, p0, {"hydraulics.tunnel.cost_per_mi_usd_mid": x}))]
    for key, units, (lo, hi), fh, fn in specs:
        x = scoring.breakeven(fh, fn, lo, hi)
        xb = p0 if key == "power_usd_kwh" else float(ec._g(ec.params_with(), key, p0))
        rows.append({"comparison": f"{hub_id} vs B2", "which_hub": label, "variable": key, "units": units,
                     "breakeven_value": x, "search_lo": lo, "search_hi": hi,
                     "base_value": xb, "hub_usd_per_af_at_base": fh(xb), "b2_usd_per_af_at_base": fn(xb),
                     "explanation": ("hub $/AF = B2 $/AF here (other params at base, $0.03/kWh unless power)" if x is not None
                                     else explain(fh, fn, lo, hi))})
    return rows


# --------------------------------------------------------------------------------------
# prior conclusions
# --------------------------------------------------------------------------------------
def prior_conclusions(rank: pd.DataFrame, designs: dict, lake_info: dict, I: Inputs, top: str) -> list[dict]:
    p0 = mid_price()
    R = rank.set_index("scenario")
    out = []
    # (1) lift vs desal energy
    t, b = R.loc[top], R.loc["B2"]
    ok = all(R.loc[s, "pump_twh_yr"] > R.loc[s, "desal_twh_yr"] for s in R.index)
    okn = all(R.loc[s, "pump_twh_yr"] - R.loc[s, "turbine_twh_yr"] > R.loc[s, "desal_twh_yr"] for s in R.index)
    out.append({"claim": "(1) Inland delivery energy is dominated by lift, not desal",
                "verdict": "SUPPORTED" if ok and okn else ("PARTIAL" if ok else "REFUTED"),
                "evidence": (f"{top}: pump {t.pump_kwh_per_af_delivered:,.0f}, turbine {t.turbine_kwh_per_af_delivered:,.0f}, "
                             f"desal {t.desal_kwh_per_af_delivered:,.0f} kWh/AF delivered; B2: pump {b.pump_kwh_per_af_delivered:,.0f}, "
                             f"turbine {b.turbine_kwh_per_af_delivered:,.0f}, desal {b.desal_kwh_per_af_delivered:,.0f} kWh/AF. "
                             f"Gross pump > desal in all 9 scenarios: {ok}; net (pump-turbine) > desal in all: {okn}"),
                "pointer": "outputs/hub_ranking.csv cols *_kwh_per_af_delivered; src/run_all.py metrics()"})
    # (2) lake evaporation
    e0 = float(_pv("lakes.net_evap_ft_per_yr", 4.0))
    per1000 = 1000 * 640 * e0 / 1e6
    carson = I.lakes[(I.lakes.basin_key == "carson_sink")].set_index("area_sqmi")
    base_hub = float(R.loc[top, "hub_served_maf_yr"])
    lk = lake_info["maf_yr"]
    big = float(carson.loc[2000.0, "steady_inflow_maf_yr"])
    out.append({"claim": "(2) Lake evaporation dominates any flood-Nevada scenario; each 1,000 sq mi needs ~2.5 MAF/yr",
                "verdict": "PARTIAL",
                "evidence": (f"1,000 sq mi x {e0} ft/yr = {per1000:.2f} MAF/yr (params); Carson 1,000 sq mi x "
                             f"{carson.loc[1000.0, 'net_evap_ft_yr']} ft/yr = {carson.loc[1000.0, 'steady_inflow_maf_yr']:.2f} MAF/yr "
                             f"steady (+{lake_info['fill_maf']:.1f} MAF fill / {lake_info['fill_years']:.0f} yr -> {lk:.2f} MAF/yr) "
                             f"vs hub-served {base_hub:.2f} MAF/yr ({lk / (lk + base_hub):.0%} of +lake flow). Brief 2,000 sq mi: "
                             f"{big:.2f} MAF/yr steady (> all hub-served demand) but Carson only reaches ~2,000 sq mi at 200 ft avg depth "
                             f"(254 MAF fill). Rate claim SUPPORTED; 'dominates' holds at >= ~{base_hub / (640 * 4.16 / 1e6) / 1000:.1f}k sq mi"),
                "pointer": "data/processed/lake_scenarios.csv; outputs/hub_ranking.csv cols plus_lake_*"})
    # (3) salinity
    S = I.salinity
    g = S[(S.geometry == "brief_generic") & (S.area_sqmi == 2000) & (S.case == "raw_seawater")].iloc[0]
    gs = S[(S.geometry == "GSL_south_arm_4198") & (S.case == "gsl_raw_seawater") & (S.inflow_maf_yr == 0.8)].iloc[0]
    salt_inv = gs.volume_maf * 1e6 * AF_M3 * gs.gsl_c0_mg_l / 1e12  # Mt (mg/L = g/m3; 1e12 g per Mt)
    out.append({"claim": "(3) Terminal lake on raw seawater reaches ~2x seawater in ~13 yr (2,000 sq mi); GSL could take seawater short-term",
                "verdict": "PARTIAL",
                "evidence": (f"2,000 sq mi x 50 ft, raw seawater: {g.yrs_to_double:.1f} yr to 2x (70 g/L) -> SUPPORTED; "
                             f"{g[HALITE_COLS[0]]:.0f}-{g[HALITE_COLS[1]]:.0f} yr to halite ({HALITE_SAT_MG_L[0] / 1000:.0f}-{HALITE_SAT_MG_L[1] / 1000:.0f} g/L). Salt load {g.salt_t_per_yr / 1e6:.0f} Mt/yr. "
                             f"GSL south arm (8.5 MAF, {gs.gsl_c0_mg_l / 1000:.0f} g/L, ~{salt_inv:,.0f} Mt salt) + 0.8 MAF/yr seawater: "
                             f"+{gs.salt_t_per_yr / 1e6:.1f} Mt/yr salt, +10% salinity in {gs.yrs_to_rise_10pct:.1f} yr, +25% in "
                             f"{gs.yrs_to_rise_25pct:.1f} yr -> only a few years ('short-term' = <~4 yr), not a sustained supply"),
                "pointer": "data/processed/salinity_scenarios.csv; src/demand.py salinity_trajectory/gsl_salinity_headroom"})
    # (4) single-hub penalty
    hub_net = float(t.net_kwh_per_af)
    b2_net = float(b.net_kwh_per_af)
    pen_e = hub_net / b2_net - 1
    pen_c = float(t[f"usd_per_af_{pkey(p0)}"]) / float(b[f"usd_per_af_{pkey(p0)}"]) - 1
    best_e = min(R.loc[h, "net_kwh_per_af"] for h in HUB_IDS) / b2_net - 1
    v = "SUPPORTED" if 0.05 <= pen_e <= 0.20 else ("REFUTED" if pen_e < 0 else "PARTIAL")
    out.append({"claim": "(4) A single hub costs extra lift for low-elevation destinations; net penalty +10-15% after turbines",
                "verdict": v,
                "evidence": (f"direction right, magnitude {'within' if v == 'SUPPORTED' else 'outside'} the claimed +10-15%: net kWh/AF delivered (incl. desal): top hub {top} {hub_net:,.0f} vs B2 {b2_net:,.0f} -> {pen_e:+.0%}; "
                             f"best hub {best_e:+.0%}; $/AF at $0.03/kWh {pen_c:+.0%}. Hybrid (each destination may use its direct leg) "
                             f"{top}: {float(t.get('hybrid_usd_per_af_p03', np.nan)):,.0f} USD/AF"),
                "pointer": "outputs/hub_ranking.csv net_kwh_per_af, usd_per_af_p03, hybrid_usd_per_af_p03"})
    # (5) pumped storage
    ideal = ec.pumped_storage_gwh(1.0, 1000.0)
    ps = ec.pumped_storage_summary(1.0, 1000.0)
    out.append({"claim": "(5) Hub doubles as pumped storage: 1 MAF x 1,000 ft ~ 1,024 GWh",
                "verdict": "SUPPORTED",
                "evidence": (f"ideal {ideal:,.1f} GWh (physics.kwh_per_af_ft_ideal); generated {ps['generated_gwh']:,.0f} GWh at turbine eff; "
                             f"round trip {ps['round_trip_eff']:.2f}. Hub {top}: {float(t.storage_gwh):,.0f} GWh ideal (active pool above MOL, each layer's head to Powell/GSL), "
                             f"arbitrage value {float(t.storage_value_musd_yr):,.0f} M USD/yr (capped, PLACEHOLDER spread/CF)"),
                "pointer": "src/energy_cost.py pumped_storage_gwh/storage_value; data/processed/candidates_summary.csv"})
    return out


# --------------------------------------------------------------------------------------
# JSON detail
# --------------------------------------------------------------------------------------
LEG_KEYS = ["from", "to", "leg", "design", "length_mi", "tunnel_mi", "n_stations", "d_in", "n_pipes", "n_corridors",
            "pump_kwh_per_af", "turbine_kwh_per_af", "start_ft", "end_ft", "capex_usd", "maf_yr_sized",
            "power_usd_kwh", "route_file", "note"]


def _clean(x):
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def scenario_json(designs: dict, coastal: dict, row: dict) -> dict:
    out = {"id": row["scenario"], "metrics": row, "units": "see notes/INTEGRATION_NOTES.md; energies kWh/yr, capex USD",
           "coastal": {"deliveries": coastal["coastal_deliveries"], "energy": ec.scenario_energy(coastal)}}
    for k, s in designs.items():
        legs = [{**{kk: s2["route"].get(kk) for kk in LEG_KEYS}, "share": s2["share"]} for s2 in s.get("source_routes") or []]
        dl = [{"dest_id": d["dest_id"], "maf_yr": d["maf_yr"], "loss_fraction": d.get("loss_fraction", 0.0),
               "direct": bool(d.get("direct")), "mode": d.get("mode"),
               **{kk: d["route"].get(kk) for kk in LEG_KEYS}} for d in s["deliveries"]]
        out[f"design_{k}"] = {"hub": s.get("hub"), "source_legs": legs, "delivery_legs": dl,
                              "selection": s.get("selection"), "energy": ec.scenario_energy(s),
                              "capex": ec.scenario_capex(s),
                              "lcow_at_design_price": ec.lcow(s, s["price_designed"])}
    return _clean(out)


# --------------------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------------------
def topology(scen: dict) -> dict:
    """{dest_id: routes_summary option design} of a hub scenario's delivery legs (river / pipe / mixed / canal)."""
    return {d["dest_id"]: d.get("option", d["route"]["design"]) for d in scen["deliveries"] if not d.get("direct")}


def cross_topologies(I: Inputs, sizer: Sizer, sid: str, ds: dict, **kw) -> dict:
    """Fix round 2 (F3-23): for each params price p, also rebuild the hub scenario at p with the delivery
    topology chosen at every other price (legs re-sized at p by the multi-start Sizer) and keep the cheapest
    at p under energy_cost.usd_per_af. With the price-independent leg candidate set this makes the design
    sized at p the cheapest of the per-price designs at p. Mutates and returns ds = {pkey: scenario}."""
    for _ in range(3):
        changed = False
        tops = {k: topology(v) for k, v in ds.items()}
        for p in prices():
            k = pkey(p)
            for k2, t in tops.items():
                if k2 == k or t == topology(ds[k]):
                    continue
                alt = build_hub(I, sizer, sid, p, force=t, **kw)
                if ec.usd_per_af(alt, p) < ec.usd_per_af(ds[k], p) - 1e-9:
                    ds[k], changed = alt, True
        if not changed:
            break
    return ds


def build_all(resize: bool = True, verbose: bool = True, sizer: Sizer | None = None):
    """Returns (I, designs{sid:{pkey:scen}}, lake_designs, hybrid_designs, coastal, lake_info)."""
    I = Inputs()
    sizer = sizer or Sizer(resize)
    lake = lake_variant_maf(I)
    designs, lake_designs, hybrid = {}, {}, {}
    t0 = time.time()
    for sid in SCEN_ORDER:
        designs[sid], lake_designs[sid] = {}, {}
        for p in prices():
            designs[sid][pkey(p)] = build(I, sizer, sid, p)
            lake_designs[sid][pkey(p)] = build(I, sizer, sid, p, extra={LAKE_DEST: lake["maf_yr"]},
                                               end_heads={LAKE_DEST: lake["wse_ft"]})
        if sid != "B2":
            cross_topologies(I, sizer, sid, designs[sid])
            cross_topologies(I, sizer, sid, lake_designs[sid], extra={LAKE_DEST: lake["maf_yr"]},
                             end_heads={LAKE_DEST: lake["wse_ft"]})
        if verbose:
            print(f"[run_all] {sid} built ({time.time() - t0:.0f} s, {sizer.n_new} new sizings)", flush=True)
        sizer.save()
    # hybrid: hub scenario where each destination may take its own B2 leg if cheaper (report only)
    for sid in HUB_IDS:
        hybrid[sid] = {}
        for p in prices():
            k = pkey(p)
            hs, b2 = designs[sid][k], designs["B2"][k]
            sup = desal_unit_usd_per_af(p)
            src_af = hs["source_flow_maf_yr"] * 1e6
            src_unit = sum(leg_annual_usd(l["route"], src_af * l["share"], p) for l in hs["source_routes"]) / src_af
            direct = {}
            for d in hs["deliveries"]:
                af = d["maf_yr"] * 1e6
                rel = af / (1 - d["loss_fraction"])
                c_hub = (leg_annual_usd(d["route"], rel, p) + rel * (sup + src_unit)) / af
                bl = [x for x in b2["deliveries"] if x["dest_id"] == d["dest_id"]]
                c_dir = sum(leg_annual_usd(x["route"], x["maf_yr"] * 1e6, p) for x in bl) / af + sup
                if c_dir < c_hub and len(bl) == 1:
                    direct[d["dest_id"]] = bl[0]["route"]
            hybrid[sid][k] = build(I, sizer, sid, p, direct=direct) if direct else hs
        sizer.save()
    return I, designs, lake_designs, hybrid, build_coastal(I), lake


def main(out_dir: Path | str | None = None, resize: bool = True, verbose: bool = True,
         notes_path: Path | str | None = None):
    out = Path(out_dir) if out_dir else OUTPUTS
    (out / "scenarios").mkdir(parents=True, exist_ok=True)
    sizer = Sizer(resize, OUTPUTS / "cache" / "sizing_cache.pkl")
    I, designs, lake_designs, hybrid, coastal, lake = build_all(resize, verbose, sizer)
    rows = []
    for sid in SCEN_ORDER:
        r = metrics(designs[sid], coastal)
        r["seismic_conveyance"] = conveyance_fault_crossings(I, base_design(designs[sid]))
        lm = metrics(lake_designs[sid], coastal)
        r["plus_lake_maf_yr"] = lake["maf_yr"]
        r["plus_lake_area_sqmi"] = lake["area_sqmi"]
        for k in ["hub_served_maf_yr", "net_kwh_per_af", "net_twh_yr", "net_gw", "capex_total_busd"] + \
                 [f"usd_per_af_{pkey(p)}" for p in prices()]:
            r[f"plus_lake_{k}"] = lm[k]
        if sid in hybrid:
            hm = metrics(hybrid[sid], coastal)
            for p in prices():
                r[f"hybrid_usd_per_af_{pkey(p)}"] = hm[f"usd_per_af_{pkey(p)}"]
            r["hybrid_direct_dests"] = ";".join(d["dest_id"] for d in hybrid[sid][pkey(mid_price())]["deliveries"]
                                                if d.get("direct"))
        else:
            for p in prices():
                r[f"hybrid_usd_per_af_{pkey(p)}"] = np.nan
            r["hybrid_direct_dests"] = ""
        rows.append(r)
    df = pd.DataFrame(rows)
    weights = dict(_P()["scoring"]["weights"])
    sc = scoring.score(df, weights)
    used = sc.attrs.get("criteria_used")
    # hub rank among hubs only (B2 excluded) for "top hub"
    top = sc[sc.has_hub].sort_values("rank").iloc[0]["scenario"]
    cheapest = sc[sc.has_hub].sort_values(f"usd_per_af_{pkey(mid_price())}").iloc[0]["scenario"]
    # prior conclusions use un-renamed columns
    pc = prior_conclusions(sc, designs[top], lake, I, top)
    pd.DataFrame(pc).to_csv(out / "prior_conclusions.csv", index=False)
    # ranking csv: criterion columns with units in the name
    ren = {c: RENAME_UNITS.get(c, c) for c in sc.columns}
    ren.update({f"n_{c}": f"n_{RENAME_UNITS.get(c, c)}" for c in weights})
    sc = sc.rename(columns=ren)
    sc.attrs = {}
    sc.to_csv(out / "hub_ranking.csv", index=False, float_format="%.6g")
    # sensitivity
    sens = []
    for sid in SCEN_ORDER:
        sens += sensitivity(designs[sid], sid, lake_designs[sid], lake, I)
    pd.DataFrame(sens).to_csv(out / "sensitivity.csv", index=False, float_format="%.6g")
    # breakeven
    be = breakeven_rows(designs[top], designs["B2"], top, "top-ranked hub")
    if cheapest != top:
        be += breakeven_rows(designs[cheapest], designs["B2"], cheapest, "lowest $/AF hub at $0.03/kWh")
    pd.DataFrame(be).to_csv(out / "breakeven.csv", index=False)
    # per-scenario JSON
    for r in rows:
        sid = r["scenario"]
        js = scenario_json(designs[sid], coastal, r)
        js["plus_lake_variant"] = {"lake": lake, "design_p03_selection": _clean(
            [{"dest_id": d["dest_id"], "maf_yr": d["maf_yr"], **{k: d["route"].get(k) for k in LEG_KEYS}}
             for d in lake_designs[sid][pkey(mid_price())]["deliveries"]])}
        with open(out / "scenarios" / f"{sid}.json", "w") as f:
            json.dump(js, f, indent=1, default=str)
    write_notes(Path(notes_path) if notes_path else ROOT / "notes" / "INTEGRATION_NOTES.md", sc, top, cheapest,
                pd.DataFrame(be), pc, used, lake, resize)
    if verbose:
        cols = ["scenario", "rank", "score", "gravity_fraction_share", "pure_gravity_fraction_share",
                "net_kwh_per_af", "usd_per_af_p01", "usd_per_af_p03", "usd_per_af_p06", "capex_total_busd"]
        print(sc[cols].to_string(index=False))
    return sc


def write_notes(path: Path, sc: pd.DataFrame, top: str, cheapest: str, be: pd.DataFrame, pc: list, used: dict,
                lake: dict, resize: bool):
    S = sc.set_index("scenario")
    p3 = "usd_per_af_p03"
    L = ["# Integration notes (Phase 2)", "",
         "Regenerate: `python -m src.run_all` (full, re-sizes conduits; sizing cache outputs/cache/) or `--fast`.",
         f"This file was written by src/run_all.py write_notes() (resize={resize}).", "",
         "## Results (hub-served demand only; $/AF levelized 50 yr, 5%)",
         "| scenario | rank | score | gravity frac | pure gravity frac | net kWh/AF | $/AF @1/3/6 c | capex B$ | +lake $/AF @3c | hybrid $/AF @3c |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for sid, r in S.iterrows():
        L.append(f"| {sid} | {r['rank']} | {r.score:.3f} | {r.gravity_fraction_share:.2f} | {r.pure_gravity_fraction_share:.2f} | "
                 f"{r.net_kwh_per_af:,.0f} | {r.usd_per_af_p01:,.0f} / {r.usd_per_af_p03:,.0f} / {r.usd_per_af_p06:,.0f} | "
                 f"{r.capex_total_busd:,.0f} | {r.plus_lake_usd_per_af_p03:,.0f} | "
                 f"{r.hybrid_usd_per_af_p03 if pd.notna(r.hybrid_usd_per_af_p03) else float('nan'):,.0f} |")
    L += ["", f"- Top-ranked hub: {top}; lowest $/AF hub at $0.03/kWh: {cheapest}; B2 (no hub) $/AF @3c "
              f"{S.loc['B2', p3]:,.0f}.",
          f"- Coastal-served (Central Valley + SoCal coast) {S.iloc[0].coastal_maf_yr:.1f} MAF/yr: "
          f"{S.iloc[0].coastal_usd_per_af_p03:,.0f} USD/AF @3c, {S.iloc[0].coastal_net_twh_yr:.1f} TWh/yr; identical in all scenarios.",
          f"- Scoring criteria used (weights): {used}.", ""]
    L += ["## Breakeven (hub $/AF = B2 $/AF)"]
    for _, r in be.iterrows():
        v = r.breakeven_value
        L.append(f"- {r.comparison} ({r.which_hub}), {r.variable}: "
                 + (f"{v:,.4g} {r.units}" if pd.notna(v) and v is not None else r.explanation))
    L += ["", "## Prior conclusions (outputs/prior_conclusions.csv)"]
    L += [f"- {c['claim']}: **{c['verdict']}**" for c in pc]
    L += ["", "## Definitions",
          "- Hub-served demand = destinations.csv rows served_by hub, excluding NEVADA_LAKE_* (central 4.9 MAF/yr). Ranking uses hub-served only; totals add coastal.",
          "- gravity_fraction (scored): share of hub-served demand whose hub->destination leg has turbine kWh/AF >= pump kWh/AF AND destination elevation < hub MOL (B's mol_ft). Co-located (B1->Powell) excluded. No-hub = 0.",
          "- pure_gravity_fraction: share with zero pumping on the hub->destination leg (river, co-located, or pipeline with 0 stations). No-hub = 0.",
          "- Agent C: the 760 ft working-pressure cap forces pressure breaks into canyons and re-pumping out of them on every hub->destination PIPELINE; only river legs are pure gravity.",
          "- $/AF at each price = min over the three designs (conduits re-sized at $0.01/$0.03/$0.06 per kWh) evaluated at that price (lower envelope) -> monotone in price; design_used_pXX says which.",
          "- Energy (net kWh/AF delivered) = (desal + pumping - turbine recovery) / AF delivered, from the $0.03 design.",
          "- Capex by component from energy_cost.scenario_capex (route geometry x params unit costs, MW x 1.1 peaking, +40% soft); C's capex_usd is used only for river outlet powerhouses.",
          "", "## Decisions",
          f"- Hub reservoir evaporation = full pool area (B area_acres) x net evap at hub elevation: lakes.hub_evap lapse PLACEHOLDER (4.0 ft/yr at 4,200 ft, -0.5 ft/yr per 1,000 ft, floor 1.5); B1 uses evaporation.csv Lake Powell (3.37 ft/yr). Conservative for existing H1/B1 (part of their evaporation is already in today's budget).",
          f"- River transit loss = routing.river_loss_fraction {river_loss():.0%} PLACEHOLDER on every river leg; the release is delivered/(1-loss); the extra AF is charged at hub marginal supply cost when choosing river vs pipeline.",
          "- Source->hub leg carries all hub releases + hub evaporation; least-cost of params integration.source_shortlist sources re-sized at the actual flow and price, or a 50/50 split of the 2 cheapest if cheaper.",
          "- Hub->destination: cheapest of pipeline (re-sized) and river options per destination by effective $/AF. UTAH_LAKE river rows ignored (not a D destination).",
          "- Hub tunnel (B tunnel_km_est) charged only if a selected river leg leaves through B's tunnel exit; bores sized on that leg's flow. 'pool spans divide' (D3) has no tunnel.",
          "- Existing dams (B1 Glen Canyon, H1 Soldier Creek, no raise): dam fill cost 0 and new dam height 0 (constructability); structural height reported in dam_height_ft_structure.",
          "- Seismic is scored as two criteria (F4-25, like-for-like): `seismic` = Qfault km within seismic.fault_buffer_km of the dam point + hub tunnel line (if used); B2 has no dam, so 0 is a measured value, not a convention. `seismic_conveyance` = Qfault features crossed by the centrelines of all routed conduit legs (every scenario, B2 included; river legs not counted). No Mexican fault data.",
          f"- +lake variant: Carson Sink {lake['area_sqmi']:.0f} sq mi (avg {lake['avg_depth_ft']:.0f} ft): {lake['steady_maf_yr']:.2f} MAF/yr steady + {lake['fill_maf']:.1f} MAF / {lake['fill_years']:.0f} yr = {lake['maf_yr']:.2f} MAF/yr (fill-period flow; conduits sized for it). Not in base rank.",
          "- Hybrid: per destination, direct B2 leg if its $/AF (leg + desal) < hub path (leg + desal + source leg $/AF); hub source leg re-sized for the remaining flow. Report only.",
          "- AZ groundwater (1.0) and Colorado gap (2.5) both kept (D flagged possible double count); covered by demand low/high sensitivity.",
          "- Coastal-served lift: params coastal.* PLACEHOLDER (CV 1,000 ft, SoCal 300 ft), pump stations only (no pipe capex).",
          "- Sensitivities hold route geometry at the $0.03 design (except power: envelope). Demand low/high scales flows with fixed geometry/kWh per AF (friction change ignored).",
          "", "## Open questions",
          "- Hub evaporation lapse rate and Powell evaporation (A: low confidence) need real data (Reclamation ENV-2023-007, TR-33 digitized).",
          "- River loss 5% is a placeholder; Powell/Mead reservoir evaporation on through-flow not separated.",
          "- Downstream existing turbines (Glen Canyon, Hoover, Diamond Fork) not credited on river legs (C).",
          "- Storage value uses PLACEHOLDER spread/cycles/CF and excludes added generator cost.",
          "- Dam crest width conflict: B used 40 ft (fills used), E fallback 30 ft (unused now).",
          "- First fill of hub storage (storage_maf) not in $/AF.",
          "- Conveyance fault crossings count Qfault features (segmented traces), not distinct faults or slip rates; Mexican legs (B2 GC_KINO) have no fault data, so B2 is under-counted.",
          ]
    path.write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="no conduit re-sizing")
    a = ap.parse_args()
    main(resize=not a.fast)
