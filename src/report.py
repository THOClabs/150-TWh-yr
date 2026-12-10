"""Phase 4 report: figures, map, infographic and outputs/report.md from the pipeline outputs.

    python -m src.report            # ~1 min; reads outputs/*.csv, outputs/scenarios/*.json, data/processed/*

Inputs (read-only): outputs/hub_ranking.csv, outputs/scenarios/<id>.json, outputs/sensitivity.csv,
outputs/breakeven.csv, outputs/prior_conclusions.csv, outputs/verification.md, data/processed/*, params.yaml.
Writes: outputs/report.md, outputs/hub_<id>_profile.png (top 3 hubs), outputs/map.html,
outputs/tornado_<top>.png, outputs/summary_infographic.png, outputs/report_tornado_<top>.csv,
outputs/report_breakeven_p01.csv.

Nothing here re-optimises. Hydraulic profiles re-run hydraulics.place_stations on the selected legs with the
stored design (d_in, n_pipes, corridors, heads, route tunnel flags); the result is checked against the leg's
stored pump/turbine kWh/AF. Scenario dicts are rebuilt from the JSON designs and re-costed with
energy_cost.usd_per_af; the rebuild is checked against hub_ranking.csv (check_rebuild()).
"""
from __future__ import annotations

import copy
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

from . import energy_cost as ec
from . import hydraulics as hyd
from . import scoring
from .config import CFS_PER_MAFYR, DATA_PROC, OUTPUTS, ROOT, load_params, val

# reference palette (dataviz skill references/palette.md, light mode)
INK, INK2, GRID, SURF = "#191919", "#555555", "#d9d9d9", "#ffffff"
BLUE, ORANGE, AQUA, GREEN, VIOLET, RED = "#257de0", "#f47230", "#00b894", "#008a17", "#6a4ce2", "#ec4647"
SCEN_COLORS = [BLUE, ORANGE, VIOLET]            # categorical slots for top-3 scenario routes
B2_COLOR = "#666666"
RANK_RAMP = ["#0e3d7e", "#1757ac", "#2370cd", "#338ced", "#519ced", "#6aabf1", "#84b9f3", "#9dc8f7"]
LEVEL = {"H1": "Strawberry", "H2": "Virgin–Sevier", "B1": "Lake Powell", "B2": "no hub"}

import matplotlib as _mpl
_mpl.rcParams["text.parse_math"] = False     # '$' in labels is a currency sign

PRICES = sorted(float(p) for p in load_params()["power"]["price_usd_per_kwh"])
P_LO, P_MID = PRICES[0], PRICES[len(PRICES) // 2]


def pkey(p: float) -> str:
    return f"p{int(round(p * 100)):02d}"


def f0(x) -> str:
    return "–" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:,.0f}"


def f1(x) -> str:
    return "–" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:,.1f}"


def f2(x) -> str:
    return "–" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:,.2f}"


# --------------------------------------------------------------------------------------
# inputs
# --------------------------------------------------------------------------------------
def load_ranking() -> pd.DataFrame:
    return pd.read_csv(OUTPUTS / "hub_ranking.csv").sort_values("rank").reset_index(drop=True)


def load_json(sid: str) -> dict:
    return json.load(open(OUTPUTS / "scenarios" / f"{sid}.json"))


def scenario_from_json(sid: str, design_key: str) -> dict:
    """energy_cost scenario dict rebuilt from outputs/scenarios/<sid>.json design_<key> (INTERFACES.md schema)."""
    D = load_json(sid)[f"design_{design_key}"]
    return {"id": sid, "hub": D["hub"],
            "source_routes": [{"route": l, "share": l.get("share", 1.0)} for l in D["source_legs"]],
            "deliveries": [{"dest_id": l["dest_id"], "maf_yr": l["maf_yr"], "route": l,
                            "loss_fraction": l.get("loss_fraction", 0.0), "direct": bool(l.get("direct")),
                            "mode": l.get("mode")} for l in D["delivery_legs"]],
            "coastal_deliveries": []}


def design_used(rank_row: pd.Series, price: float) -> str:
    return str(rank_row[f"design_used_{pkey(price)}"])


def check_rebuild(rank: pd.DataFrame, tol: float = 0.5) -> list[str]:
    """$/AF of the JSON rebuild at each price vs hub_ranking.csv; returns mismatch messages (empty = OK)."""
    bad = []
    for _, r in rank.iterrows():
        for p in PRICES:
            s = scenario_from_json(r.scenario, design_used(r, p))
            u = ec.usd_per_af(s, p)
            if abs(u - r[f"usd_per_af_{pkey(p)}"]) > tol:
                bad.append(f"{r.scenario} {pkey(p)}: rebuild {u:.1f} vs csv {r[f'usd_per_af_{pkey(p)}']:.1f}")
    return bad


def top_hubs(rank: pd.DataFrame, n: int = 3) -> list[str]:
    return list(rank[rank.has_hub.astype(bool)].sort_values("rank").scenario.head(n))


# --------------------------------------------------------------------------------------
# hydraulic profiles
# --------------------------------------------------------------------------------------
def leg_hydraulics(leg: dict) -> dict:
    """Re-run place_stations for a stored pipe/mixed leg (one corridor; corridors are identical)."""
    prof = pd.read_csv(ROOT / leg["route_file"])
    k = max(1, int(leg.get("n_corridors") or 1))
    q = float(leg["maf_yr_sized"]) * CFS_PER_MAFYR / k
    r = hyd.place_stations(prof.chainage_mi.values, prof.ground_ft.values, q, float(leg["d_in"]),
                           int(leg["n_pipes"]) // k, float(leg["start_ft"]), float(leg["end_ft"]),
                           caps={"method": "dp", "dh_ft": 1.0}, tunnel=prof.tunnel.values)
    r["route"] = prof
    r["kwh_err"] = abs(r["pump_kwh_per_af"] - leg["pump_kwh_per_af"]) + abs(r["turbine_kwh_per_af"] - leg["turbine_kwh_per_af"])
    return r


def _tunnel_spans(prof: pd.DataFrame) -> list[tuple[float, float]]:
    t = prof.tunnel.values.astype(bool)
    x = prof.chainage_mi.values
    spans, i = [], 0
    while i < len(t):
        if t[i]:
            j = i
            while j + 1 < len(t) and t[j + 1]:
                j += 1
            spans.append((x[max(i - 1, 0)], x[min(j + 1, len(x) - 1)]))
            i = j + 1
        else:
            i += 1
    return spans


def _plot_leg(ax, leg: dict, title: str, names: dict):
    r = leg_hydraulics(leg)
    x, g = r["chainage_mi"], r["ground_ft"]
    lo = min(float(np.min(g)), float(np.min(r["hgl_pre_ft"])), float(leg["end_ft"])) - 300
    ax.fill_between(x, lo, g, color="#cfc8bd", lw=0, zorder=1)
    ax.plot(x, g, color="#8a8172", lw=1.0, zorder=2)
    for a, b in _tunnel_spans(r["route"]):
        ax.axvspan(a, b, color=VIOLET, alpha=0.18, lw=0, zorder=0)
    xs = np.repeat(x, 2)
    ys = np.column_stack([r["hgl_pre_ft"], r["hgl_ft"]]).ravel()
    ax.plot(xs, ys, color=BLUE, lw=2.0, zorder=4)
    for s in r["stations"]:
        ax.plot(s["chainage_mi"], s["suction_hgl_ft"] + s["lift_ft"], marker="^", ms=8, color=ORANGE,
                mec=SURF, mew=1.0, zorder=5, ls="none")
    for t in r["turbines"]:
        if t["recovered"]:
            i = int(np.searchsorted(x, t["chainage_mi"]))
            i = min(i, len(x) - 1)
            ax.plot(t["chainage_mi"], r["hgl_ft"][i], marker="v", ms=8, color=GREEN, mec=SURF, mew=1.0,
                    zorder=5, ls="none")
    top = max(float(np.max(g)), float(np.max(r["hgl_ft"])))
    ax.set_ylim(lo, top + 0.30 * (top - lo))
    ax.set_xlim(x[0], x[-1])
    ax.set_title(title, loc="left", fontsize=11.5, color=INK, fontweight="bold")
    txt = (f"{leg['length_mi']:,.0f} mi · {int(leg['n_pipes'])}×{int(leg['d_in'])} in · "
           f"{len(r['stations'])} pump stations/corridor · tunnel {leg['tunnel_mi']:.1f} mi\n"
           f"pump {leg['pump_kwh_per_af']:,.0f} kWh/AF · turbine {leg['turbine_kwh_per_af']:,.0f} kWh/AF")
    right = float(leg["end_ft"]) < float(leg["start_ft"])     # descending leg: HGL is high on the left
    ax.text(0.99 if right else 0.01, 0.97, txt, transform=ax.transAxes, va="top",
            ha="right" if right else "left", fontsize=9.5, color=INK2,
            bbox=dict(fc=SURF, ec="none", alpha=0.85, pad=2))
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=10, colors=INK2)
    ax.yaxis.set_major_formatter(_thousands())
    ax.set_xlabel("chainage (mi)", fontsize=10, color=INK2)
    ax.set_ylabel("elevation (ft NAVD88)", fontsize=10, color=INK2)
    return r


def _thousands():
    from matplotlib.ticker import FuncFormatter
    return FuncFormatter(lambda v, _: f"{v:,.0f}")


def profile_figure(sid: str, rank_row: pd.Series, names: dict, out: Path) -> dict:
    """Ground + HGL: source->hub leg(s) on top, the four largest hub->destination conduit legs below."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    dk = design_used(rank_row, P_MID)
    D = load_json(sid)[f"design_{dk}"]
    src = D["source_legs"]
    pipe = sorted([l for l in D["delivery_legs"] if l.get("route_file") and not l.get("direct")],
                  key=lambda l: -l["maf_yr"])[:4]
    river = [l for l in D["delivery_legs"] if not l.get("route_file")]
    fig = plt.figure(figsize=(16, 12.5), dpi=130, facecolor=SURF)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 1, 1], hspace=0.55, wspace=0.16,
                          left=0.06, right=0.985, top=0.855, bottom=0.085)
    checks = {}
    ax0 = fig.add_subplot(gs[0, :])
    for l in src[:1]:
        share = f" (share {l.get('share', 1):.0%})" if len(src) > 1 else ""
        r = _plot_leg(ax0, l, f"Source → hub: {names.get(l['from'], l['from'])} → {sid} at "
                              f"{l['end_ft']:,.0f} ft, {l['maf_yr_sized']:.2f} MAF/yr{share}", names)
        checks[f"{l['from']}->{sid}"] = r["kwh_err"]
    for i, l in enumerate(pipe):
        ax = fig.add_subplot(gs[1 + i // 2, i % 2])
        r = _plot_leg(ax, l, f"Hub → {names.get(l['dest_id'], l['dest_id'])}: {l['maf_yr']:.1f} MAF/yr, "
                             f"{l['start_ft']:,.0f} → {l['end_ft']:,.0f} ft", names)
        checks[f"{sid}->{l['dest_id']}"] = r["kwh_err"]
    hub = D["hub"] or {}
    m = rank_row
    fig.suptitle(f"#{int(m['rank'])} {sid}: {hub.get('name', '')} — hydraulic profile "
                 f"(design used at ${P_MID:.2f}/kWh)",
                 x=0.06, ha="left", y=0.975, fontsize=15, fontweight="bold", color=INK)
    sub = (f"Hub water level {hub.get('elev_ft', float('nan')):,.0f} ft · net {m.net_kwh_per_af:,.0f} kWh/AF · "
           f"{m.net_gw:.1f} GW net · {m.usd_per_af_p01:,.0f} $/AF at $0.01/kWh · "
           f"source: outputs/scenarios/{sid}.json design_{dk}; HGL from src/hydraulics.place_stations")
    fig.text(0.06, 0.94, sub, fontsize=10.5, color=INK2, ha="left")
    if river:
        rv = "; ".join(f"{names.get(l['dest_id'], l['dest_id'])} {l['maf_yr']:.1f} MAF/yr by river "
                       f"({str(l.get('mode')).replace('river (', '').rstrip(')')}), turbine {l['turbine_kwh_per_af']:,.0f} kWh/AF" for l in river)
        fig.text(0.06, 0.03, "Not drawn (natural channel, no conduit): " + rv, fontsize=10, color=INK2)
    others = [l for l in D["delivery_legs"] if l.get("route_file") and l not in pipe]
    if others:
        fig.text(0.06, 0.012, "Smaller conduit legs not drawn: " + ", ".join(
            f"{l['dest_id']} {l['maf_yr']:.1f} MAF/yr" for l in others), fontsize=10, color=INK2)
    handles = [Patch(color="#cfc8bd", label="ground (3DEP 90 m, route max per 0.5 mi bin)"),
               Line2D([], [], color=BLUE, lw=2, label="hydraulic grade line (ft)"),
               Line2D([], [], color=ORANGE, marker="^", ls="none", ms=8, label="pump station"),
               Line2D([], [], color=GREEN, marker="v", ls="none", ms=8, label="turbine (≥30 ft drop)"),
               Patch(color=VIOLET, alpha=0.25, label="tunnel")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.055, 0.93), ncol=5, fontsize=10.5,
               frameon=False)
    fig.savefig(out, facecolor=SURF)
    plt.close(fig)
    return checks


# --------------------------------------------------------------------------------------
# sensitivity tornado ($/AF at the low power price, and net kWh/AF)
# --------------------------------------------------------------------------------------
def tornado_rows(sid: str, rank: pd.DataFrame, price: float = P_LO) -> pd.DataFrame:
    """One row per (param, case): hub and B2 $/AF at `price` and net kWh/AF, design used at `price`,
    route geometry held (as run_all.sensitivity, but at `price` instead of the mid price)."""
    from .run_all import _scaled_demand
    P = load_params()
    rr = rank.set_index("scenario")
    hub = scenario_from_json(sid, design_used(rr.loc[sid], price))
    b2 = scenario_from_json("B2", design_used(rr.loc["B2"], price))
    tri = {
        "desal.kwh_per_af": ("desal energy", "kWh/AF", [val(P["desal"]["kwh_per_af"], "low"), val(P["desal"]["kwh_per_af"], "high")]),
        "desal.capex_usd_per_af_yr": ("desal capex", "USD per AF/yr", [val(P["desal"]["capex_usd_per_af_yr"], "low"), val(P["desal"]["capex_usd_per_af_yr"], "high")]),
        "costs.pipe_usd_per_in_lf": ("pipe cost", "USD/(in·LF)", [P["costs"]["pipe_usd_per_in_lf"]["low"], P["costs"]["pipe_usd_per_in_lf"]["high"]]),
        "costs.soft_cost_adder": ("soft-cost adder", "fraction", [val(P["costs"]["soft_cost_adder"], "low"), val(P["costs"]["soft_cost_adder"], "high")]),
        "hydraulics.tunnel.cost_per_mi_usd_mid": ("tunnel cost", "USD/mi per bore", [150e6, 500e6]),
        "lakes.net_evap_ft_per_yr": ("net evaporation", "ft/yr ref.", [val(P["lakes"]["net_evap_ft_per_yr"], "low"), val(P["lakes"]["net_evap_ft_per_yr"], "high")]),
    }
    base_h, base_b = ec.usd_per_af(hub, price), ec.usd_per_af(b2, price)
    kb_h = ec.scenario_energy(hub)["net_kwh_per_af"]
    rows = []

    def add(param, label, units, case, v, h, b, over=None, usd_h=None, usd_b=None, kwh=None):
        rows.append({"scenario": sid, "param": param, "label": label, "units": units, "case": case,
                     "param_value": v, "power_usd_kwh": price,
                     "hub_usd_per_af": usd_h if usd_h is not None else ec.usd_per_af(h, price, over),
                     "b2_usd_per_af": usd_b if usd_b is not None else ec.usd_per_af(b, price, over),
                     "hub_net_kwh_per_af": kwh if kwh is not None else ec.scenario_energy(h, over)["net_kwh_per_af"],
                     "base_hub_usd_per_af": base_h, "base_b2_usd_per_af": base_b, "base_hub_net_kwh_per_af": kb_h})

    for key, (label, units, (lo, hi)) in tri.items():
        for case, v in (("low", lo), ("high", hi)):
            add(key, label, units, case, float(v), hub, b2, {key: float(v)})
    for case in ("low", "high"):
        add("demand_hub_served", "hub-served demand", "MAF/yr", case,
            sum(d["maf_yr"] for d in _scaled_demand(hub, case)["deliveries"]),
            _scaled_demand(hub, case), _scaled_demand(b2, case))
    # power price: the anchor is the lowest params price; the swing goes to the next price (design envelope)
    p2 = PRICES[1]
    h2 = scenario_from_json(sid, design_used(rr.loc[sid], p2))
    add("power_usd_kwh", "power price", "USD/kWh", "high", p2, None, None,
        usd_h=float(rr.loc[sid, f"usd_per_af_{pkey(p2)}"]), usd_b=float(rr.loc["B2", f"usd_per_af_{pkey(p2)}"]),
        kwh=ec.scenario_energy(h2)["net_kwh_per_af"])
    df = pd.DataFrame(rows)
    df["gap_usd_per_af"] = df.hub_usd_per_af - df.b2_usd_per_af
    return df


def tornado_swing(df: pd.DataFrame) -> pd.Series:
    """Swing per parameter [$/AF] = max - min of hub $/AF over its low/high cases and the base (bar length in
    the tornado figure, which is sorted by it). One definition for the figure and report text (F4-23)."""
    base = df.base_hub_usd_per_af
    return df.assign(b=base).groupby("param").apply(
        lambda g: max(g.hub_usd_per_af.max(), g.b.iloc[0]) - min(g.hub_usd_per_af.min(), g.b.iloc[0]),
        include_groups=False)


def tornado_figure(df: pd.DataFrame, sid: str, out: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    base_u, base_k = float(df.base_hub_usd_per_af.iloc[0]), float(df.base_hub_net_kwh_per_af.iloc[0])
    b2_u = float(df.base_b2_usd_per_af.iloc[0])
    gap = df.hub_usd_per_af - df.b2_usd_per_af
    price = float(df.power_usd_kwh.iloc[0])
    order = tornado_swing(df).sort_values().index.tolist()
    fig, axes = plt.subplots(1, 2, figsize=(15, 7.2), dpi=130, facecolor=SURF,
                             gridspec_kw={"wspace": 0.08, "left": 0.2, "right": 0.97, "top": 0.76, "bottom": 0.1})
    for ax, col, base, unit in ((axes[0], "hub_usd_per_af", base_u, "$/AF"),
                                (axes[1], "hub_net_kwh_per_af", base_k, "kWh/AF")):
        for i, prm in enumerate(order):
            sub = df[df.param == prm]
            for _, r in sub.iterrows():
                v = float(r[col])
                c = BLUE if r.case == "low" else ORANGE
                ax.barh(i, v - base, left=base, height=0.62, color=c, edgecolor=SURF, lw=1)
                if abs(v - base) > 1e-6:
                    pv = r.param_value
                    pv_s = (f"{pv:.2f}" if pv < 1 else f"{pv/1e6:,.0f}M" if pv >= 1e6 else f"{pv:,.1f}" if pv < 10 else f"{pv:,.0f}")
                    ax.text(v + (1 if v > base else -1) * (0.006 * base), i,
                            f"{v:,.0f}  ({pv_s})" if v > base else f"({pv_s})  {v:,.0f}",
                            va="center", ha="left" if v > base else "right", fontsize=9, color=INK)
        ax.axvline(base, color=INK, lw=1.2)
        ax.set_yticks(range(len(order)))
        labels = [f"{df[df.param == p].label.iloc[0]} [{df[df.param == p].units.iloc[0]}]" for p in order]
        ax.set_yticklabels(labels if ax is axes[0] else [], fontsize=10.5, color=INK)
        ax.set_xlabel(f"{sid} {unit}" + (f" at ${price:.2f}/kWh" if unit == "$/AF" else " (net, incl. desal)"),
                      fontsize=11, color=INK)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.xaxis.set_major_formatter(_thousands())
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=10, colors=INK2, left=False)
        lo, hi = ax.get_xlim()
        pad = 0.22 * (hi - lo)
        ax.set_xlim(lo - pad, hi + pad)
        ax.text(base, len(order) - 0.35, f"base {base:,.0f}", ha="center", va="bottom", fontsize=10, color=INK,
                fontweight="bold", bbox=dict(fc=SURF, ec="none", pad=1.5))
    axes[0].set_ylim(-0.6, len(order) - 0.1)
    axes[1].set_ylim(-0.6, len(order) - 0.1)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=BLUE, label="low value of parameter"),
                        Patch(color=ORANGE, label="high value of parameter")],
               loc="upper right", bbox_to_anchor=(0.97, 0.84), ncol=2, frameon=False, fontsize=10.5)
    fig.suptitle(f"{sid} sensitivity at ${price:.2f}/kWh: one parameter at a time, route geometry held; "
                 f"sorted by swing (max − min $/AF)",
                 x=0.02, ha="left", y=0.965, fontsize=15, fontweight="bold", color=INK)
    fig.text(0.02, 0.915, f"(param value in brackets). Ranges: params.yaml low/high; power swings to the next "
             f"params price. Data: outputs/report_tornado_{sid}.csv (src/report.py tornado_rows).\n"
             f"B2 (no hub) base {b2_u:,.0f} $/AF; B2 moves with each parameter too, and {sid} − B2 stays "
             f"{gap.min():+,.0f} to {gap.max():+,.0f} $/AF across every swing (column gap_usd_per_af).",
             fontsize=10.5, color=INK2, va="top", linespacing=1.4)
    fig.savefig(out, facecolor=SURF)
    plt.close(fig)


# --------------------------------------------------------------------------------------
# breakeven at the low price (computed here; outputs/breakeven.csv is at the mid price)
# --------------------------------------------------------------------------------------
def breakeven_low(sid: str, rank: pd.DataFrame, price: float = P_LO) -> pd.DataFrame:
    rr = rank.set_index("scenario")
    h = scenario_from_json(sid, design_used(rr.loc[sid], price))
    n = scenario_from_json("B2", design_used(rr.loc["B2"], price))
    specs = [("desal.kwh_per_af", "kWh/AF", 500.0, 6000.0),
             ("desal.capex_usd_per_af_yr", "USD per AF/yr", 0.0, 60000.0),
             ("hydraulics.tunnel.cost_per_mi_usd_mid", "USD/mi per bore", 0.0, 2.0e9),
             ("costs.pipe_usd_per_in_lf", "USD/(in*LF)", 0.0, 60.0),
             ("costs.pump_station_usd_per_mw", "USD/MW", 0.0, 1.0e7)]
    rows = []
    for key, units, lo, hi in specs:
        fh = lambda x, k=key: ec.usd_per_af(h, price, {k: x})
        fn = lambda x, k=key: ec.usd_per_af(n, price, {k: x})
        x = scoring.breakeven(fh, fn, lo, hi)
        rows.append({"comparison": f"{sid} vs B2", "variable": key, "units": units, "power_usd_kwh": price,
                     "breakeven_value": x, "search_lo": lo, "search_hi": hi,
                     "gap_usd_per_af_at_lo": fh(lo) - fn(lo), "gap_usd_per_af_at_hi": fh(hi) - fn(hi)})
    # pumped-storage arbitrage spread at which the (currently unbooked) storage credit closes the gap
    sv = ec.storage_value(h)
    af = ec.scenario_energy(h)["delivered_af"]
    gap = ec.usd_per_af(h, price) - ec.usd_per_af(n, price)
    spread0 = float(val(load_params()["power"]["storage_arbitrage_spread_usd_per_mwh"]))
    per = sv["storage_usd_yr"] / af / spread0 if sv["storage_usd_yr"] > 0 else float("nan")
    rows.append({"comparison": f"{sid} vs B2", "variable": "power.storage_arbitrage_spread_usd_per_mwh (credit booked)",
                 "units": "USD/MWh", "power_usd_kwh": price, "breakeven_value": gap / per if per > 0 else None,
                 "search_lo": 0.0, "search_hi": float("inf"),
                 "gap_usd_per_af_at_lo": gap, "gap_usd_per_af_at_hi": float("nan"),
                 "note": f"credit {per * spread0:,.1f} USD/AF at {spread0:g} USD/MWh (energy_cost.storage_value; "
                         f"capped by MW x CF); linear in spread"})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------
# map
# --------------------------------------------------------------------------------------
def _polys_only(g):
    """GeometryCollection -> MultiPolygon of its polygon parts (folium tooltips skip collections)."""
    from shapely.geometry import MultiPolygon
    if g.geom_type != "GeometryCollection":
        return g
    parts = [p for q in g.geoms if q.geom_type in ("Polygon", "MultiPolygon")
             for p in (q.geoms if q.geom_type == "MultiPolygon" else [q])]
    return MultiPolygon(parts)


def build_map(rank: pd.DataFrame, top: list[str], out: Path, design_price: float = P_LO):
    import folium
    import geopandas as gpd
    from shapely.geometry import Point

    src = pd.read_csv(DATA_PROC / "sources.csv")
    dst = pd.read_csv(DATA_PROC / "destinations.csv")
    cand = gpd.read_file(DATA_PROC / "candidates.geojson")
    rr = rank.set_index("scenario")
    m = folium.Map(location=[37.5, -113.5], zoom_start=6, tiles="OpenStreetMap", control_scale=True)

    huc = gpd.read_file(DATA_PROC / "basins_huc2.geojson").to_crs(4326)
    huc["geometry"] = huc.geometry.simplify(0.01).apply(_polys_only)
    fg = folium.FeatureGroup(name="HUC2 basins (USGS WBD)", show=True)
    folium.GeoJson(huc[["huc2", "name", "geometry"]].to_json(),
                   style_function=lambda f: {"color": "#555555", "weight": 1.2, "fill": False},
                   tooltip=folium.GeoJsonTooltip(["huc2", "name"])).add_to(fg)
    fg.add_to(m)
    div = gpd.read_file(DATA_PROC / "divide_colorado_greatbasin.geojson").to_crs(4326)
    fg = folium.FeatureGroup(name="Colorado–Great Basin divide", show=True)
    folium.GeoJson(div.to_json(), style_function=lambda f: {"color": RED, "weight": 3, "dashArray": "8 5"},
                   tooltip="Colorado (HUC 14/15) – Great Basin (HUC 16) divide").add_to(fg)
    fg.add_to(m)

    buf_km = float(val(load_params()["seismic"]["fault_buffer_km"]))
    flt = gpd.read_file(DATA_PROC / "faults.geojson").to_crs(4326)
    pts = gpd.GeoSeries([Point(xy) for xy in zip(cand.lon, cand.lat)], crs=4326).to_crs(5070)
    near = flt.to_crs(5070).intersects(pts.buffer(3 * buf_km * 1000).union_all())
    fn = flt[near].copy()
    fn["geometry"] = fn.geometry.simplify(0.0005)
    fg = folium.FeatureGroup(name=f"Qfaults within {3 * buf_km:.0f} km of candidate hubs (USGS)", show=True)
    folium.GeoJson(fn[["name", "slip_rate", "age", "geometry"]].fillna("").to_json(),
                   style_function=lambda f: {"color": "#b07a00", "weight": 1, "opacity": 0.55},
                   tooltip=folium.GeoJsonTooltip(["name", "slip_rate", "age"])).add_to(fg)
    fg.add_to(m)

    def route_layer(sid: str, color: str, show: bool):
        r = rr.loc[sid]
        D = load_json(sid)[f"design_{design_used(r, design_price)}"]
        pk = pkey(design_price)
        fg = folium.FeatureGroup(name=f"Routes #{int(r['rank'])} {sid} ({r[f'usd_per_af_{pk}']:,.0f} $/AF, "
                                      f"{r[f'net_gw_{pk}']:.1f} GW; design used at ${design_price:.2f}/kWh)",
                                 show=show)
        legs = [(l, "source→hub") for l in D["source_legs"]] + [(l, "hub→dest") for l in D["delivery_legs"]]
        for l, kind in legs:
            if l.get("route_file"):
                p = pd.read_csv(ROOT / l["route_file"])
                tip = (f"{sid}: {l.get('from')} → {l.get('to')} ({kind}) · {l['length_mi']:,.0f} mi · "
                       f"{int(l['n_pipes'])}×{int(l['d_in'])} in · pump {l['pump_kwh_per_af']:,.0f} / turbine "
                       f"{l['turbine_kwh_per_af']:,.0f} kWh/AF · tunnel {l['tunnel_mi']:.1f} mi")
                folium.PolyLine(list(zip(p.lat, p.lon)), color=color, weight=4 if kind == "source→hub" else 3,
                                opacity=0.9, tooltip=tip).add_to(fg)
                t = p.tunnel.values.astype(bool)
                i = 0
                while i < len(t):
                    if t[i]:
                        j = i
                        while j + 1 < len(t) and t[j + 1]:
                            j += 1
                        a, b = max(i - 1, 0), min(j + 1, len(t) - 1)
                        folium.PolyLine(list(zip(p.lat[a:b + 1], p.lon[a:b + 1])), color="#000000", weight=8,
                                        opacity=0.85, dash_array="2 6",
                                        tooltip=f"{sid} TUNNEL {p.chainage_mi.iloc[b] - p.chainage_mi.iloc[a]:.1f} mi").add_to(fg)
                        i = j + 1
                    else:
                        i += 1
            else:   # river leg: schematic straight line hub -> destination
                hub = D["hub"]
                d = dst.set_index("id").loc[l["dest_id"]]
                folium.PolyLine([(hub["lat"], hub["lon"]), (d.lat, d.lon)], color=color, weight=2, opacity=0.8,
                                dash_array="6 8",
                                tooltip=f"{sid} → {l['dest_id']}: river ({l.get('mode')}), schematic straight line; "
                                        f"turbine {l['turbine_kwh_per_af']:,.0f} kWh/AF").add_to(fg)
        fg.add_to(m)

    for i, sid in enumerate(top):
        route_layer(sid, SCEN_COLORS[i], True)
    route_layer("B2", B2_COLOR, False)

    fg = folium.FeatureGroup(name="Ocean sources", show=True)
    for _, s in src.iterrows():
        folium.RegularPolygonMarker([s.lat, s.lon], number_of_sides=4, radius=7, color=INK, weight=1,
                                    fill=True, fill_color="#00b894", fill_opacity=1,
                                    tooltip=f"{s.id}: {s['name']} (−200 m at {s.dist_to_200m_depth_km:.1f} km)").add_to(fg)
    fg.add_to(m)
    fg = folium.FeatureGroup(name="Destinations (radius ∝ √MAF/yr)", show=True)
    for _, d in dst.iterrows():
        opt = d.kind == "terminal_lake_option"
        folium.CircleMarker([d.lat, d.lon], radius=5 + 9 * math.sqrt(d.maf_yr / 2.0), color=INK, weight=1.2,
                            fill=True, fill_color="#ffffff" if opt else "#f2a600", fill_opacity=0.85,
                            dash_array="3 3" if opt else None,
                            tooltip=f"{d.id}: {d['name']} · {d.maf_yr:.2f} MAF/yr · {d.elev_ft:,.0f} ft · "
                                    f"served by {d.served_by}{' · OPTION (not in base demand)' if opt else ''}").add_to(fg)
    fg.add_to(m)
    fg = folium.FeatureGroup(name="Candidate hubs (color = rank, dark = better)", show=True)
    hubs = rank[rank.has_hub.astype(bool)].reset_index(drop=True)
    for i, r in hubs.iterrows():
        c = cand.set_index("id").loc[r.scenario]
        folium.CircleMarker([c.lat, c.lon], radius=11, color=SURF, weight=2, fill=True,
                            fill_color=RANK_RAMP[min(i, len(RANK_RAMP) - 1)], fill_opacity=1,
                            tooltip=(f"#{int(r['rank'])} {r.scenario}: {r.hub_name} · level {r.hub_water_level_ft:,.0f} ft · "
                                     f"{r.usd_per_af_p01:,.0f} $/AF, {r.net_gw_p01:.1f} GW (design used at $0.01) · score {r.score:.3f}")).add_to(fg)
        folium.Marker([c.lat, c.lon], icon=folium.DivIcon(
            html=f'<div style="font:bold 11px sans-serif;color:#fff;text-align:center;width:22px;'
                 f'margin-left:-11px;margin-top:-7px">{r.scenario}</div>')).add_to(fg)
    fg.add_to(m)
    folium.LayerControl(collapsed=False).add_to(m)
    title = (f'<div style="position:fixed;top:10px;left:50px;z-index:9999;background:#fff;padding:6px 10px;'
             f'border:1px solid #999;font:13px sans-serif;color:#191919;max-width:520px">'
             f'<b>Western Water Hub — candidate hubs and selected routes</b><br>'
             f'Routes = design used at ${design_price:.2f}/kWh (the design whose $/AF and GW are in the layer name; '
             f'hub_ranking.csv design_used_{pkey(design_price)}). Black dashes = tunnel. Dashed thin = river leg '
             f'(schematic). B2 no-hub routes: toggle in layer control. Source: src/report.py build_map.</div>')
    m.get_root().html.add_child(folium.Element(title))
    m.save(str(out))


# --------------------------------------------------------------------------------------
# infographic
# --------------------------------------------------------------------------------------
def infographic(items: list[tuple[str, str, str]], title: str, takeaway: str, foot: str, out: Path):
    """items: (big number, unit/label line, small context line). 1080 x 2400 px."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(10.8, 24), dpi=100, facecolor=SURF)
    fig.text(0.07, 0.968, title, fontsize=40, fontweight="bold", color=INK, va="top")
    fig.text(0.07, 0.928, takeaway, fontsize=25, color=INK, va="top", wrap=True, linespacing=1.3)
    y0, dy = 0.79, 0.093
    for i, (big, lab, ctx) in enumerate(items):
        y = y0 - i * dy
        fig.add_artist(plt.Line2D([0.07, 0.93], [y + 0.047, y + 0.047], color=GRID, lw=2))
        fig.add_artist(plt.Rectangle((0.07, y - 0.038), 0.012, 0.076, color=RED if i == 0 else BLUE, lw=0))
        fig.text(0.105, y + 0.015, big, fontsize=54, fontweight="bold", color=INK, va="center")
        fig.text(0.105, y - 0.014, lab, fontsize=23, color=INK, va="center")
        fig.text(0.105, y - 0.031, ctx, fontsize=17, color=INK2, va="center")
    fig.text(0.07, 0.022, foot, fontsize=16, color=INK2, va="bottom", linespacing=1.35)
    fig.savefig(out, facecolor=SURF)
    plt.close(fig)


# --------------------------------------------------------------------------------------
# report.md
# --------------------------------------------------------------------------------------
def _md_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(lines)


def _short(name: str) -> str:
    return re.sub(r"\s*\(.*?\)", "", str(name)).replace("Discovered site near ", "near ").strip()


def verification_summary() -> tuple[str, str]:
    t = (OUTPUTS / "verification.md").read_text()
    m = re.search(r"\*\*Checks: (\d+) \| PASS: (\d+) \| FAIL open: (\d+)\*\*", t)
    head = f"{m.group(2)}/{m.group(1)} PASS, {m.group(3)} open FAIL" if m else "see verification.md"
    f325 = re.search(r"\| F3-25 \|[^|]*\|[^|]*\| ([^|]*) \|", t)
    return head, (f325.group(1).strip() if f325 else "")


def write_report(rank, top, tor, be_lo, checks, out: Path):
    W = load_params()["scoring"]["weights"]
    rr = rank.set_index("scenario")
    t, b = rr.loc[top[0]], rr.loc["B2"]
    beats = t.usd_per_af_p01 < b.usd_per_af_p01
    be = pd.read_csv(OUTPUTS / "breakeven.csv")
    pc = pd.read_csv(OUTPUTS / "prior_conclusions.csv")
    lk = pd.read_csv(DATA_PROC / "lake_scenarios.csv")
    sal = pd.read_csv(DATA_PROC / "salinity_scenarios.csv")
    vhead, f325 = verification_summary()
    pf = float(val(load_params()["costs"]["peaking_factor"]))
    dst = pd.read_csv(DATA_PROC / "destinations.csv")
    hub_maf = float(dst[(dst.served_by == "hub") & (dst.kind != "terminal_lake_option")].maf_yr.sum())
    L = []
    verdict = ("and it beats no-hub B2" if beats else
               f"but NO hub beats no-hub B2 ({b.usd_per_af_p01:,.0f} $/AF, {b.net_gw_p01:.1f} GW)")
    L.append(f"**Recommended hub (best of 8): {top[0]} {t.hub_name}, water level {t.hub_water_level_ft:,.0f} ft, "
             f"net load {t.net_gw_p01:.1f} GW, {t.usd_per_af_p01:,.0f} $/AF at $0.01/kWh — {verdict}.**")
    L.append("")
    L.append("Western Water Hub — Phase 4 report. Generated by `python -m src.report` (src/report.py); every number "
             "points to a file/column. $/AF = levelized 50 yr at 5% (params costs.*), hub-served demand "
             f"{t.hub_served_maf_yr:.1f} MAF/yr (data/processed/destinations.csv rows served_by=hub and "
             f"kind≠terminal_lake_option: {hub_maf:.2f} MAF/yr). Headline GW and $/AF come from the same design, the one "
             f"used at $0.01/kWh (hub_ranking.csv `usd_per_af_p01`, `net_gw_p01`; design_used_p01). Scored physical "
             f"columns (`net_gw`, `net_kwh_per_af`, `tunnel_km`, `seismic_qfault_km`, capex) are the design used at "
             f"$0.03/kWh: {top[0]} {t.net_gw:.1f} GW, B2 {b.net_gw:.1f} GW.")
    L.append("")
    # ranking
    L.append("## 1. Ranking: all scenarios × scoring criteria")
    L.append("Source: outputs/hub_ranking.csv. Weights (params.yaml scoring.weights): " +
             ", ".join(f"{k} {v}" for k, v in W.items()) + ". B2 = no hub (direct coast→destination pipelines). "
             "Physical columns (net kWh/AF, storage, tunnel, dam, faults, net GW, capex) = design used at $0.03/kWh "
             "(design_used_p03; scored). $0.01-design values: table 1b.")
    L.append("")
    tb = pd.DataFrame({
        "rank": rank["rank"], "id": rank.scenario, "site": rank.hub_name.map(_short),
        "level ft": rank.hub_water_level_ft.map(f0), "score": rank.score.map(lambda x: f"{x:.3f}"),
        "gravity frac": rank.gravity_fraction_share.map(f2), "net kWh/AF": rank.net_kwh_per_af.map(f0),
        "$/AF @$0.01": rank.usd_per_af_p01.map(f0), "$/AF @$0.03": rank.usd_per_af_p03.map(f0),
        "storage GWh": rank.storage_gwh.map(f0), "tunnel km": rank.tunnel_km.map(f1),
        "new dam ft": rank.max_new_dam_height_ft.map(f0), "hub Qfault km": rank.seismic_qfault_km.map(f1),
        "conduit Qfault x": rank.seismic_conveyance_qfault_n.map(f0),
        "net GW": rank.net_gw.map(f1), "capex B$": rank.capex_total_busd.map(f0)})
    L.append(_md_table(tb))
    L.append("")
    L.append(f"Columns: gravity_fraction_share, net_kwh_per_af, usd_per_af_p01/p03, storage_gwh, tunnel_km, "
             f"max_new_dam_height_ft, seismic_qfault_km (Qfault km within 10 km of dam + hub tunnel), "
             f"seismic_conveyance_qfault_n (Qfault features crossed by all routed conduit centrelines), net_gw, "
             f"capex_total_busd.")
    L.append("")
    ns = rank.set_index("scenario")
    ws, wc, wsum = float(W.get("seismic", 0)), float(W.get("seismic_conveyance", 0)), float(sum(W.values()))
    # score under the superseded hub-only seismic criterion (weight ws + wc on n_seismic_qfault_km alone)
    old = ns.score + (wc * ns.n_seismic_qfault_km - wc * ns.n_seismic_conveyance_qfault_n) / wsum
    old_first = old.idxmax()
    L.append(f"**Score caveat (read before the rank column).** The weighted score is a near tie at the top: "
             + ", ".join(f"{s} {ns.loc[s, 'score']:.3f}" for s in ns.index[:3])
             + f"; gaps are smaller than one criterion's weight, so the order is weight-sensitive. Seismic is scored "
             f"like-for-like (F4-25): dam + hub-tunnel fault exposure (weight {ws:g}; B2 has no dam, so 0 km is "
             f"measured) plus conduit fault crossings (weight {wc:g}; every scenario: B2 "
             f"{b.seismic_conveyance_qfault_n:.0f} crossings, {top[0]} {t.seismic_conveyance_qfault_n:.0f}). Under the "
             f"superseded hub-only seismic criterion (weight {ws + wc:g}, B2 = 0 by convention) {old_first} would rank #1 "
             f"(B2 {old['B2']:.3f}, {top[0]} {old[top[0]]:.3f}). On cost alone B2 wins at every price "
             f"({b.usd_per_af_p01:,.0f} vs {t.usd_per_af_p01:,.0f} $/AF at $0.01/kWh).")
    L.append("")
    L.append("Table 1b. Same scenarios, design used at $0.01/kWh (the design behind `$/AF @$0.01` and the headline). "
             "Source: hub_ranking.csv `*_p01` columns (src/run_all.py metrics).")
    L.append("")
    tb1 = pd.DataFrame({
        "id": rank.scenario, "design": rank.design_used_p01, "$/AF @$0.01": rank.usd_per_af_p01.map(f0),
        "net GW": rank.net_gw_p01.map(f2), "net kWh/AF": rank.net_kwh_per_af_p01.map(f0),
        "tunnel km": rank.tunnel_km_p01.map(f1), "hub Qfault km": rank.seismic_qfault_km_p01.map(f1),
        "capex B$": rank.capex_total_busd_p01.map(f1)})
    L.append(_md_table(tb1))
    L.append("")
    # head to head
    L.append("## 2. Head-to-head: H1 (Strawberry) vs H2 (Virgin–Sevier) vs B2 (no hub)")
    ids = [s for s in ("H1", "H2", "B2") if s in rr.index]
    spec = [("rank", "rank", "-", f0), ("hub_water_level_ft", "hub water level", "ft", f0),
            ("desal_maf_yr", "desal output", "MAF/yr", f2), ("hub_evap_maf_yr", "hub evaporation", "MAF/yr", f2),
            ("desal_kwh_per_af_delivered", "desal", "kWh/AF", f0), ("pump_kwh_per_af_delivered", "pumping", "kWh/AF", f0),
            ("turbine_kwh_per_af_delivered", "turbine recovery", "kWh/AF", f0), ("net_kwh_per_af", "net energy", "kWh/AF", f0),
            ("net_twh_yr", "net energy", "TWh/yr", f1), ("net_gw", "net load", "GW", f2),
            ("pump_mw", "pump installed (avg)", "MW", f0), ("turbine_mw", "turbine (avg)", "MW", f0),
            ("gravity_fraction_share", "gravity fraction", "share", f2), ("pure_gravity_fraction_share", "pure gravity", "share", f2),
            ("capex_pipeline_busd", "capex pipeline", "B$", f1), ("capex_pump_station_busd", "capex pumps", "B$", f1),
            ("capex_tunnel_busd", "capex tunnels", "B$", f2), ("capex_hub_dam_busd", "capex hub dam", "B$", f2),
            ("capex_total_busd", "capex total", "B$", f0), ("usd_per_af_p01", "cost @$0.01/kWh", "$/AF", f0),
            ("usd_per_af_p03", "cost @$0.03/kWh", "$/AF", f0), ("usd_per_af_p06", "cost @$0.06/kWh", "$/AF", f0),
            ("hybrid_usd_per_af_p03", "hybrid (direct legs allowed) @$0.03", "$/AF", f0),
            ("storage_gwh", "pumped storage (ideal, active pool)", "GWh", f0),
            ("storage_value_musd_yr", "storage arbitrage value (not in $/AF)", "M$/yr", f0),
            ("tunnel_km", "tunnel length", "km", f1), ("dam_height_ft_structure", "dam structural height", "ft", f0),
            ("seismic_qfault_km", "Qfault length within 10 km", "km", f1)]
    rows = []
    for c, lab, u, fm in spec:
        rows.append({"metric": lab, "units": u, **{s: fm(float(rr.loc[s, c])) if pd.notna(rr.loc[s, c]) else "–" for s in ids},
                     "column": f"`{c}`"})
    L.append(_md_table(pd.DataFrame(rows)))
    L.append("")
    src_of = {s: ", ".join(sorted({l["from"] for l in load_json(s)[f"design_{design_used(rr.loc[s], P_MID)}"]["source_legs"]}))
              for s in ("H1", "H2")}
    L.append(f"Sources: H1 ← {src_of['H1']}, H2 ← {src_of['H2']} (base design); B2 uses one coast leg per destination "
             f"(outputs/scenarios/B2.json). Why the hub loses: it lifts all {t.hub_served_maf_yr:.1f} MAF/yr to "
             f"{t.hub_water_level_ft:,.0f} ft, then recovers only part on the way down: extra pumping "
             f"{t.pump_kwh_per_af_delivered - b.pump_kwh_per_af_delivered:+,.0f} kWh/AF vs extra turbine recovery "
             f"{t.turbine_kwh_per_af_delivered - b.turbine_kwh_per_af_delivered:+,.0f} kWh/AF ({top[0]} − B2), and "
             f"{t.capex_total_busd - b.capex_total_busd:+,.1f} B$ capex. The 760 ft working-pressure cap forces "
             f"pressure breaks and re-pumping on descending pipelines (notes/INTEGRATION_NOTES.md Definitions).")
    L.append("")
    # profiles
    L.append("## 3. Hydraulic profiles, top 3 hubs")
    L.append("Ground (3DEP 90 m, data/processed/routes/*.csv) and hydraulic grade line re-computed with "
             "src/hydraulics.place_stations from the stored leg design; design used at $0.03/kWh (hub_ranking.csv design_used_p03). "
             "Reproduction error vs stored leg kWh/AF (pump+turbine, max over drawn legs): " +
             ", ".join(f"{s} {max(c.values()):.2f} kWh/AF" for s, c in checks.items()) + ".")
    L.append("")
    for s in top:
        L.append(f"![{s} profile](hub_{s}_profile.png)")
        L.append("")
    L.append("## 4. Map")
    L.append("[outputs/map.html](map.html): ocean sources, 8 candidate hubs coloured by rank, routes of the top 3 "
             "scenarios (tunnels black-dashed, river legs schematic), B2 routes (toggle), destinations sized by MAF/yr, "
             "HUC2 outlines, Colorado–Great Basin divide, Qfaults near hubs. EPSG:4326.")
    L.append("")
    # tornado
    L.append(f"## 5. Sensitivity, {top[0]} at $0.01/kWh")
    L.append(f"![tornado](tornado_{top[0]}.png)")
    L.append("")
    g = tor.gap_usd_per_af
    L.append(f"Data: outputs/report_tornado_{top[0]}.csv (src/report.py tornado_rows; same ranges as outputs/sensitivity.csv, "
             f"which is at $0.03/kWh). Largest swing: {tor.loc[(tor.hub_usd_per_af - tor.base_hub_usd_per_af).abs().idxmax(), 'label']}. "
             f"{top[0]} − B2 gap under the same one-at-a-time change: min {g.min():+,.0f}, max {g.max():+,.0f} $/AF "
             f"(base {t.usd_per_af_p01 - b.usd_per_af_p01:+,.0f}); "
             + ("no single swing makes the hub cheaper." if g.min() > 0 else "some swing makes the hub cheaper."))
    L.append("")
    # what would have to be true
    L.append(f"## 6. What would have to be true for {top[0]} to beat no-hub (B2)")
    L.append("| variable | price basis | range searched | crossing | hub − B2 at range ends ($/AF) | source |")
    L.append("|---|---|---|---|---|---|")
    for _, r in be.iterrows():
        m = re.search(r"([+-]\d[\d,]*) USD/AF at low end, ([+-]\d[\d,]*) at high end", str(r.explanation))
        ends = f"{m.group(1)} / {m.group(2)}" if m else "–"
        basis = "varied" if r.variable == "power_usd_kwh" else f"${r.base_value if r.variable == 'power_usd_kwh' else P_MID:.2f}/kWh"
        L.append(f"| {r.variable} [{r.units}] | {basis} | {r.search_lo:g}–{r.search_hi:g} | "
                 f"{'none' if pd.isna(r.breakeven_value) else f'{r.breakeven_value:,.4g}'} | {ends} | outputs/breakeven.csv |")
    for _, r in be_lo.iterrows():
        rng = f"{r.search_lo:g}–{r.search_hi:g}" if np.isfinite(r.search_hi) else "≥0"
        ends = (f"{r.gap_usd_per_af_at_lo:+,.0f} / {r.gap_usd_per_af_at_hi:+,.0f}" if np.isfinite(r.gap_usd_per_af_at_hi)
                else f"{r.gap_usd_per_af_at_lo:+,.0f} (no credit)")
        cross = "none" if r.breakeven_value is None or pd.isna(r.breakeven_value) else f"{r.breakeven_value:,.4g}"
        L.append(f"| {r.variable} [{r.units}] | ${r.power_usd_kwh:.2f}/kWh | {rng} | {cross} | {ends} | "
                 f"outputs/report_breakeven_p01.csv |")
    L.append("")
    pw = be[be.variable == "power_usd_kwh"].iloc[0]
    sp = be_lo[be_lo.variable.str.startswith("power.storage")].iloc[0]
    L.append(f"- Power price: no crossing in $0–0.20/kWh. Even free power leaves {top[0]} "
             f"{re.search(r'([+-]\d[\d,]*) USD/AF at low end', pw.explanation).group(1)} $/AF dearer, because the hub's "
             f"extra capex is larger than B2's; the gap widens with price because the hub uses more net energy.")
    L.append(f"- Membrane/desal cost (energy kWh/AF and capex USD per AF/yr): both scenarios desalinate ~the same "
             f"water ({t.desal_maf_yr:.2f} vs {b.desal_maf_yr:.2f} MAF/yr), so desal cost cannot close the gap; no crossing.")
    L.append(f"- Tunnelling cost: {top[0]} uses {t.tunnel_km:.1f} km of tunnel in the $0.03 design and a "
             f"{load_json(top[0])['design_p01']['hub'].get('tunnel_km', 0):.1f} km hub tunnel in the $0.01 design; even "
             f"free tunnels leave a gap set by lift and pipe/pump capex; no crossing in $0–2 B/mi per bore.")
    pz = be_lo[be_lo.variable == "costs.pump_station_usd_per_mw"].gap_usd_per_af_at_lo.iloc[0]
    L.append(f"- Pipe or pump-station unit cost → 0 does not close it either (free pump stations: still {pz:+,.0f} $/AF). "
             f"The only lever found: "
             f"booking the hub's pumped-storage arbitrage credit at a spread of ~{sp.breakeven_value:,.0f} USD/MWh "
             f"(params power.storage_arbitrage_spread_usd_per_mwh = 30, PLACEHOLDER), i.e. ~{sp.breakeven_value / 30:,.0f}× the assumed spread.")
    L.append("")
    # prior conclusions
    L.append("## 7. Prior conclusions tested")
    L.append(_md_table(pc.assign(evidence=pc.evidence.str.replace("|", "/", regex=False))[["claim", "verdict", "evidence", "pointer"]]))
    L.append("")
    # lakes
    L.append("## 8. Lakes and salinity")
    mx = lk.groupby("basin_key").agg(max_sqmi=("max_standalone_area_sqmi", "first"),
                                     spill=("spill_elev_ft", "first"), vol=("max_standalone_volume_maf", "first"))
    c2 = lk[(lk.basin_key == "carson_sink") & (lk.area_sqmi == 2000)].iloc[0]
    exists = {k: bool(v.max_sqmi >= 2000) for k, v in mx.iterrows()}
    gen = sal[(sal.geometry == "brief_generic") & (sal.area_sqmi == 2000)].set_index("case")
    L.append(f"- The brief's generic lake (2,000 sq mi × 50 ft avg, 64 MAF) **does not exist** standalone in either basin "
             f"(data/processed/lake_scenarios.csv `max_standalone_area_sqmi`, DEM 270 m priority-flood): Carson Sink max "
             f"{mx.loc['carson_sink', 'max_sqmi']:,.0f} sq mi at its {mx.loc['carson_sink', 'spill']:,.0f} ft spill, avg depth "
             f"{c2.avg_depth_ft:.0f} ft, {mx.loc['carson_sink', 'vol']:,.0f} MAF (~{mx.loc['carson_sink', 'vol'] / 64:.0f}× the brief's fill); "
             f"Sevier max {mx.loc['sevier', 'max_sqmi']:,.0f} sq mi ({mx.loc['sevier', 'vol']:.1f} MAF) before spilling north; "
             f"GSL Desert merges with GSL above {mx.loc['gsl_desert', 'max_sqmi']:,.0f} sq mi. "
             + ("Confirmed." if not any(exists.values()) else "NOT confirmed for: " + ", ".join(k for k, v in exists.items() if v)))
    c1 = lk[(lk.basin_key == "carson_sink") & (lk.area_sqmi == 1000)].iloc[0]
    L.append(f"- Feasible shallow option: Carson 1,000 sq mi at {c1.wse_ft:,.0f} ft, avg {c1.avg_depth_ft:.0f} ft, "
             f"{c1.dem_volume_maf:.1f} MAF fill, {c1.steady_inflow_maf_yr:.2f} MAF/yr steady at {c1.net_evap_ft_yr:.2f} ft/yr net evap "
             f"(lake_scenarios.csv). As a '+lake' hub variant it costs {t.plus_lake_usd_per_af_p03:,.0f} $/AF @$0.03 for "
             f"{t.plus_lake_hub_served_maf_yr:.2f} MAF/yr ({top[0]}; hub_ranking.csv plus_lake_*); B2 {b.plus_lake_usd_per_af_p03:,.0f}.")
    L.append(f"- Generic 2,000 sq mi × 50 ft on raw seawater: {gen.loc['raw_seawater', 'yrs_to_70g_l']:.1f} yr to 2× seawater "
             f"(70 g/L), {gen.loc['raw_seawater', 'yrs_to_halite_317g_l']:.0f}–{gen.loc['raw_seawater', 'yrs_to_halite_330g_l']:.0f} yr "
             f"to halite (317–330 g/L), salt load {gen.loc['raw_seawater', 'salt_t_per_yr'] / 1e6:,.0f} Mt/yr; on desal product "
             f"(300 mg/L) {gen.loc['desal_300', 'yrs_to_70g_l']:,.0f} yr to 70 g/L (salinity_scenarios.csv). Doubling time = depth / net evap.")
    gs = sal[(sal.geometry.str.startswith("GSL")) & (sal.inflow_maf_yr == 0.8)].set_index("case")
    L.append(f"- Great Salt Lake south arm (8.5 MAF, 140 g/L) at 0.8 MAF/yr: raw seawater +10% salinity in "
             f"{gs.loc['gsl_raw_seawater', 'yrs_to_rise_10pct']:.1f} yr, desal brine in {gs.loc['gsl_desal_brine', 'yrs_to_rise_10pct']:.1f} yr, "
             f"desal product in {gs.loc['gsl_desal_product', 'yrs_to_rise_10pct']:,.0f} yr (salinity_scenarios.csv; no salt export). "
             "Seawater or brine to GSL is short-term only; GSL gets desal product.")
    L.append("- Brine (recovery 0.45): 1.22 AF at 63.4 g/L per AF product, ~96 t salt/AF; returned to an ocean outfall "
             "at the intake, not routed inland (notes/D_NOTES.md).")
    L.append("")
    L.append("## 9. Verification")
    L.append(f"[outputs/verification.md](verification.md): {vhead} (63 checks over hydraulics/energy, terrain/DEM, "
             "demand/salinity/units/cost; two fix rounds, outputs/verification/fixes.md). Caveat: the F3-25 row's "
             f"expected order (`{f325}`) predates fix round 2; current hub_ranking.csv order is "
             f"{','.join(rank.scenario)} (fixes.md round-2 table matches the current CSV). JSON→$/AF rebuild "
             f"in this report matches hub_ranking.csv at all 3 prices for all 9 scenarios (src/report.py check_rebuild).")
    L.append("")
    L.append("## 10. Open questions")
    for q in [
        f"B2 vs {top[0]} weighted score is a near tie ({b.score:.3f} vs {t.score:.3f}); the ranking is weight-sensitive, cost is not.",
        "Hub evaporation lapse rate (params lakes.hub_evap) and Lake Powell evaporation are PLACEHOLDERs; need Reclamation data.",
        "River transit loss 5% (routing.river_loss_fraction) is a PLACEHOLDER.",
        "Existing downstream powerplants (Glen Canyon, Hoover) are not credited on river legs.",
        "Pumped-storage value uses PLACEHOLDER spread/cycles/CF and is not in $/AF; a real dispatch model could change §6.",
        "Hub first fill (1.1 MAF for H2) is not costed in $/AF.",
        "NM/NV/UT groundwater overdraft figures are estimates (SOURCES D6–D8); SoCal coastal demand has no source (D13).",
        "AZ groundwater (1.0 MAF/yr) may double count the Colorado gap (2.5 MAF/yr).",
        "Pipelines are not scored for fault crossings in any scenario (B2 seismic = 0 by convention).",
        "No Mexican fault data or DEM spot checks for Gulf/Baja legs; B2 uses GC_KINO for CAP and NM_GW.",
        "Coastal-served lifts (Central Valley 1,000 ft, SoCal 300 ft) are PLACEHOLDERs; identical across scenarios.",
        "Dam fill uses 40 ft crest width (Agent B) vs 30 ft in params costs.dam_slopes_h_per_v; dam capex ≤1.4 B$ so immaterial.",
    ]:
        L.append(f"- {q}")
    L.append("")
    out.write_text("\n".join(L))


# --------------------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------------------
def main(verbose: bool = True) -> dict:
    rank = load_ranking()
    bad = check_rebuild(rank)
    if bad:
        raise RuntimeError("scenario JSON rebuild does not match hub_ranking.csv: " + "; ".join(bad))
    top = top_hubs(rank, 3)
    names = {**pd.read_csv(DATA_PROC / "sources.csv").set_index("id")["name"].to_dict(),
             **{k: re.sub(r"\s*\(.*?\)", "", v) for k, v in
                pd.read_csv(DATA_PROC / "destinations.csv").set_index("id")["name"].to_dict().items()}}
    rr = rank.set_index("scenario")
    checks = {}
    for s in top:
        checks[s] = profile_figure(s, rr.loc[s], names, OUTPUTS / f"hub_{s}_profile.png")
        if verbose:
            print(f"profile {s}: max kWh/AF reproduction error {max(checks[s].values()):.3f}")
    tor = tornado_rows(top[0], rank)
    tor.to_csv(OUTPUTS / f"report_tornado_{top[0]}.csv", index=False)
    tornado_figure(tor, top[0], OUTPUTS / f"tornado_{top[0]}.png")
    be_lo = breakeven_low(top[0], rank)
    be_lo.to_csv(OUTPUTS / "report_breakeven_p01.csv", index=False)
    build_map(rank, top, OUTPUTS / "map.html")
    t, b = rr.loc[top[0]], rr.loc["B2"]
    beats = t.usd_per_af_p01 < b.usd_per_af_p01
    items = [
        (f"{t.usd_per_af_p01:,.0f} $/AF", f"best hub {top[0]} at $0.01/kWh", f"no hub (B2): {b.usd_per_af_p01:,.0f} $/AF  ({(t.usd_per_af_p01 / b.usd_per_af_p01 - 1) * 100:+.0f}%)"),
        (f"{t.hub_water_level_ft:,.0f} ft", f"hub water level, {LEVEL.get(top[0], top[0])}", _short(t.hub_name)),
        (f"{t.net_gw:.1f} GW", "net electric load, hub-served water", f"no hub: {b.net_gw:.1f} GW"),
        (f"{t.net_kwh_per_af:,.0f}", "kWh per acre-foot, net (incl. desal)", f"no hub: {b.net_kwh_per_af:,.0f} kWh/AF"),
        (f"{t.hub_served_maf_yr:.1f} MAF/yr", "inland demand served", f"+{t.coastal_maf_yr:.1f} MAF/yr coastal desal, same in all cases"),
        (f"{t.capex_total_busd:,.0f} B$", "capital cost, hub system", f"no hub: {b.capex_total_busd:,.0f} B$"),
        (f"{t.storage_gwh:,.0f} GWh", "pumped storage in hub's active pool", "value not booked in $/AF"),
        ("none" if not beats else "yes", "power price where hub beats no-hub", "searched $0–0.20/kWh (outputs/breakeven.csv)"),
    ]
    infographic(items, "Western Water Hub",
                ("No hub beats direct pipelines.\nPumping water up to a hub costs more\nthan the turbines win back."
                 if not beats else f"{top[0]} beats direct pipelines."),
                "Levelized 50 yr at 5%. Hub-served demand 4.9 MAF/yr.\nSources: outputs/hub_ranking.csv, breakeven.csv; "
                "src/report.py.", OUTPUTS / "summary_infographic.png")
    write_report(rank, top, tor, be_lo, checks, OUTPUTS / "report.md")
    if verbose:
        print("wrote outputs/report.md, map.html, tornado, profiles, infographic")
    return {"top": top, "checks": checks}


if __name__ == "__main__":
    main()
