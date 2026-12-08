"""hydraulics — pipe friction, pump/turbine energy, station placement, conduit sizing, surge.

Contract: INTERFACES.md (US customary at the API boundary: ft, cfs, in, mi, kWh/AF).
All assumptions come from params.yaml; unit conversions from src/config.py.

Station placement works in a "friction-adjusted head" coordinate
    u(x) = HGL(x) + F(x),   F(x) = cumulative friction loss from chainage 0 [ft]
in which u is constant along the pipe and only jumps at pump stations (up) and turbines /
pressure-breaks (down).  The pressure caps become a corridor
    z(x) + h_min + F(x) <= u(x) <= z(x) + h_max + F(x)
(z = conduit elevation).  Total lift is minimised by DP over a discretised u grid
(exact on the grid, dh_ft), with a small per-station / per-turbine penalty to break ties
toward fewer units.  A greedy forward pass is also run (upper bound + fallback).

Tunnel choice (see notes/C_NOTES.md): tunnels are PRESSURISED, lined bores. Inside a flagged
tunnel run the conduit elevation is the straight portal-to-portal grade line (not the ground
surface), so deep cover is allowed; the working-pressure cap and min-pressure rule still apply
to the conduit.  Tunnel friction uses the params tunnel bore diameter.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from scipy.ndimage import minimum_filter1d

from src.config import AF_M3, CFS_M3S, FT, MI, SEC_PER_YR, load_params, val

# --------------------------------------------------------------------------------------
# parameters
# --------------------------------------------------------------------------------------
_FT_PER_MI = MI / FT  # 5280


def _P() -> dict:
    return load_params()


def _hyd(key, default=None, which="value"):
    h = _P().get("hydraulics", {})
    return val(h[key], which) if key in h else default


def _phys(key, default=None):
    p = _P().get("physics", {})
    return val(p[key]) if key in p else default


def _cost(key, which="value", default=None):
    c = _P().get("costs", {})
    return val(c[key], which) if key in c else default


def _kwh_per_af_ft() -> float:
    return float(_phys("kwh_per_af_ft_ideal", 1.0236))


def _g_ft() -> float:
    return float(_phys("g_m_s2", 9.80665)) / FT


def default_caps() -> dict:
    """Default placement caps/knobs. Values from params.yaml where they exist."""
    return {
        "station_max_lift_ft": float(_hyd("station_max_lift_ft", 650.0)),
        "max_working_pressure_head_ft": float(_hyd("max_working_pressure_head_ft", 760.0)),
        "min_pressure_head_ft": float(_hyd("min_pressure_head_ft", 20.0)),
        # algorithm knobs (not physical params):
        "dx_max_mi": 0.1,          # profile densification
        "dh_ft": 1.0,              # DP head grid
        "station_penalty_ft": 5.0,  # lift-equivalent tie-breaker per station
        "turbine_penalty_ft": 5.0,  # tie-breaker per in-line turbine
        "min_turbine_drop_ft": float(_hyd("min_recoverable_turbine_drop_ft", 30.0)),  # smaller drops = pressure-break valve, no recovery
        "terminal_turbine": True,
        "method": "dp",            # 'dp' | 'greedy'
    }


# --------------------------------------------------------------------------------------
# pipe friction
# --------------------------------------------------------------------------------------
def friction_factor(re: float, rel_rough: float) -> float:
    """Darcy friction factor, Swamee–Jain (1976). Laminar (Re<2000): 64/Re."""
    re = float(re)
    if re <= 0:
        return 0.0
    if re < 2000.0:
        return 64.0 / re
    return 0.25 / math.log10(rel_rough / 3.7 + 5.74 / re**0.9) ** 2


def _area_ft2(d_in: float) -> float:
    d_ft = d_in / 12.0
    return math.pi * d_ft**2 / 4.0


def velocity_fps(q_cfs: float, d_in: float, n_pipes: int = 1) -> float:
    """Mean velocity [ft/s] in each of n_pipes parallel pipes of diameter d_in carrying q_cfs total."""
    return (q_cfs / n_pipes) / _area_ft2(d_in)


def headloss_ft_per_mi(q_cfs: float, d_in: float, n_pipes: int = 1, rough_mm=None, temp_c=None) -> float:
    """Darcy–Weisbach friction slope [ft/mi] for q_cfs split evenly over n_pipes.

    rough_mm default params hydraulics.pipe_roughness_mm (0.3 mm); viscosity from
    params physics.kinematic_viscosity_m2s (20 C). temp_c other than 20 C uses a
    Vogel-type fit for nu(T) (only if explicitly given).
    """
    if q_cfs <= 0:
        return 0.0
    rough_mm = float(_hyd("pipe_roughness_mm", 0.3)) if rough_mm is None else float(rough_mm)
    nu = float(_phys("kinematic_viscosity_m2s", 1.004e-6))
    t0 = float(_phys("water_temp_c", 20.0))
    if temp_c is not None and abs(temp_c - t0) > 1e-9:
        # dynamic viscosity Vogel eq. (mPa s), density ~1000 -> nu in m2/s
        mu = lambda t: 0.02939 * math.exp(507.88 / (t + 273.15 - 149.3))  # noqa: E731
        nu = nu * mu(temp_c) / mu(t0)
    d_m = d_in / 12.0 * FT
    v_ms = velocity_fps(q_cfs, d_in, n_pipes) * FT
    re = v_ms * d_m / nu
    f = friction_factor(re, rough_mm / 1000.0 / d_m)
    g = float(_phys("g_m_s2", 9.80665))
    s = f * v_ms**2 / (2 * g * d_m)  # m/m == ft/ft
    return s * _FT_PER_MI


# --------------------------------------------------------------------------------------
# energy
# --------------------------------------------------------------------------------------
def pump_kwh_per_af(lift_ft: float, eff: float | None = None) -> float:
    """Wire-to-water pumping energy [kWh/AF] = 1.0236 * lift / eff (eff default 0.82)."""
    eff = float(_hyd("pump_wire_to_water_eff", 0.82)) if eff is None else eff
    return _kwh_per_af_ft() * lift_ft / eff


def turbine_kwh_per_af(drop_ft: float, eff: float | None = None) -> float:
    """Recovered energy [kWh/AF] = 1.0236 * drop * eff (eff default 0.85)."""
    eff = float(_hyd("turbine_eff", 0.85)) if eff is None else eff
    return _kwh_per_af_ft() * drop_ft * eff


def af_per_yr(q_cfs: float) -> float:
    return q_cfs * CFS_M3S * SEC_PER_YR / AF_M3


def mw_at(q_cfs: float, head_ft: float) -> float:
    """Hydraulic power [MW] of q_cfs through head_ft (no efficiency)."""
    af_per_h = q_cfs * CFS_M3S * 3600.0 / AF_M3
    return _kwh_per_af_ft() * head_ft * af_per_h / 1000.0


# --------------------------------------------------------------------------------------
# profile preparation
# --------------------------------------------------------------------------------------
def _prepare_profile(chainage_mi, ground_ft, tunnel, dx_max_mi):
    x = np.asarray(chainage_mi, float)
    g = np.asarray(ground_ft, float)
    if x.ndim != 1 or x.shape != g.shape or len(x) < 2:
        raise ValueError("chainage_mi and ground_ft must be 1-D arrays of equal length >= 2")
    if np.any(np.diff(x) <= 0):
        raise ValueError("chainage_mi must be strictly increasing")
    t = np.zeros(len(x), bool) if tunnel is None else np.asarray(tunnel).astype(bool)
    z = g.copy()
    seg_tun = np.zeros(len(x) - 1, bool)
    # maximal runs of flagged nodes -> straight portal-to-portal conduit grade
    i, n = 0, len(x)
    while i < n:
        if t[i]:
            j = i
            while j + 1 < n and t[j + 1]:
                j += 1
            p0, p1 = max(i - 1, 0), min(j + 1, n - 1)
            if p1 > p0:
                z[p0:p1 + 1] = np.interp(x[p0:p1 + 1], [x[p0], x[p1]], [g[p0], g[p1]])
                seg_tun[p0:p1] = True
            i = j + 1
        else:
            i += 1
    # densify
    xs, zs, gs, st = [x[0]], [z[0]], [g[0]], []
    for k in range(len(x) - 1):
        m = max(1, int(math.ceil((x[k + 1] - x[k]) / dx_max_mi - 1e-9)))
        for s in range(1, m + 1):
            f = s / m
            xs.append(x[k] + f * (x[k + 1] - x[k]))
            zs.append(z[k] + f * (z[k + 1] - z[k]))
            gs.append(g[k] + f * (g[k + 1] - g[k]))
            st.append(seg_tun[k])
    return np.array(xs), np.array(zs), np.array(gs), np.array(st, bool)


def _tunnel_hyd(q_cfs):
    tp = _P().get("hydraulics", {}).get("tunnel", {})
    bore_ft = float(val(tp.get("bore_diameter_ft", 25)))
    vmax = float(val(tp.get("max_velocity_fps", 12)))
    n_t = max(1, int(math.ceil(q_cfs / (math.pi * bore_ft**2 / 4 * vmax))))
    return bore_ft * 12.0, n_t


# --------------------------------------------------------------------------------------
# station placement
# --------------------------------------------------------------------------------------
def _trailing_min(a: np.ndarray, w: int) -> np.ndarray:
    """m[k] = min(a[max(0,k-w):k]) (excludes k); inf where empty."""
    n = len(a)
    if w <= 0 or n == 0:
        return np.full(n, np.inf)
    ap = np.concatenate([np.full(w, np.inf), a])
    f = minimum_filter1d(ap, size=w, mode="constant", cval=np.inf)
    return f[np.arange(n) + w // 2]


def _suffix_min_excl(a: np.ndarray) -> np.ndarray:
    """m[k] = min(a[k+1:]); inf for last."""
    s = np.minimum.accumulate(a[::-1])[::-1]
    return np.concatenate([s[1:], [np.inf]])


def _windows(z, F, u0, target_u, hmin, hmax):
    L = z + hmin + F
    U = z + hmax + F
    L[0] = min(L[0], u0)
    U[0] = max(U[0], u0)
    L[-1] = target_u                      # delivery: end HGL = end_head exactly (after terminal turbine)
    U[-1] = max(U[-1], target_u)
    return L, U


def _greedy(L, U, u0, cap):
    """Greedy forward pass in u-space. Returns list of post-action u per node, feasible flag."""
    n = len(L)
    u = u0
    post = np.empty(n)
    acted = np.zeros(n, bool)
    feasible = True
    i = 0
    tol = 1e-9
    while i < n:
        if L[i] - tol <= u <= U[i] + tol:
            post[i] = u
            i += 1
            continue
        a = i - 1 if i > 0 and not acted[i - 1] else i
        pump = u < L[i]
        lo, hi = L[a], U[a]
        k = a
        while k + 1 < n:
            lo2, hi2 = max(lo, L[k + 1]), min(hi, U[k + 1])
            if lo2 > hi2 + tol or (pump and lo2 > u + cap + tol):
                break
            lo, hi, k = lo2, hi2, k + 1
        if pump:
            new = lo
            if new - u > cap + tol or k == a and a < i:
                feasible = False
                new = min(u + cap, hi)
        else:
            new = hi
            if k == a and a < i:
                feasible = False
        u = new
        acted[a] = True
        post[a] = u
        i = a + 1
    return post, feasible


def _dp(L, U, u0, cap, dh, pen_s, pen_t):
    n = len(L)
    kL = np.ceil((L - u0) / dh - 1e-9).astype(np.int64)
    kU = np.floor((U - u0) / dh + 1e-9).astype(np.int64)
    capk = int(math.floor(cap / dh + 1e-9))
    pres, acts = [], []
    cpost_prev, kL_prev = None, None
    for i in range(n):
        W = int(kU[i] - kL[i] + 1)
        if W <= 0:
            return None, i
        if i == 0:
            cpre = np.full(W, np.inf)
            cpre[0 - kL[0]] = 0.0
        else:
            cpre = np.full(W, np.inf)
            lo = max(kL[i], kL_prev)
            hi = min(kU[i], kL_prev + len(cpost_prev) - 1)
            if hi >= lo:
                cpre[lo - kL[i]:hi - kL[i] + 1] = cpost_prev[lo - kL_prev:hi - kL_prev + 1]
        if not np.isfinite(cpre).any():
            return None, i
        kk = (np.arange(W) + kL[i]) * dh
        pump = _trailing_min(cpre - kk, capk) + kk + pen_s
        turb = _suffix_min_excl(cpre) + pen_t
        stack = np.vstack([cpre, pump, turb])
        act = np.argmin(stack, axis=0).astype(np.int8)
        cpost = stack[act, np.arange(W)]
        pres.append(cpre)
        acts.append(act)
        cpost_prev, kL_prev = cpost, kL[i]
    if not np.isfinite(cpost_prev).any():
        return None, n - 1
    # backtrack
    post = np.empty(n)
    k = int(np.argmin(cpost_prev)) + int(kL[-1])
    for i in range(n - 1, -1, -1):
        post[i] = u0 + k * dh
        a = acts[i][k - kL[i]]
        cpre = pres[i]
        if a == 1:
            j0 = max(0, k - capk - kL[i])
            j1 = k - kL[i]
            seg = cpre[j0:j1] - (np.arange(j0, j1) + kL[i]) * dh
            k = int(j0 + np.argmin(seg)) + int(kL[i])
        elif a == 2:
            j0 = k - kL[i] + 1
            k = int(j0 + np.argmin(cpre[j0:])) + int(kL[i])
    if k != 0:  # start state must be u0
        raise RuntimeError("DP backtrack did not reach start state")
    return post, None


def place_stations(chainage_mi, ground_ft, q_cfs, d_in, n_pipes, start_head_ft,
                   end_head_ft=None, caps=None, tunnel=None) -> dict:
    """Place pump stations / turbines along a profile so pressure caps hold everywhere.

    start_head_ft: HGL at chainage 0 (e.g. 0 at a sea intake, water surface of a reservoir).
    end_head_ft:   delivery water-surface elevation; final HGL is brought to exactly this
                   (residual head -> terminal turbine). Default = conduit elevation at end.
    tunnel:        optional 0/1 per profile node (pressurised tunnel; see module doc).
    caps:          overrides of default_caps().
    Returns dict per INTERFACES.md plus 'chainage_mi','conduit_ft','hgl_pre_ft','pressure_head_ft',
    'greedy' (summary of the greedy pass), 'balance_error_ft'.
    """
    c = default_caps()
    if caps:
        c.update(caps)
    cap, hmax, hmin = c["station_max_lift_ft"], c["max_working_pressure_head_ft"], c["min_pressure_head_ft"]
    x, z, gnd, seg_tun = _prepare_profile(chainage_mi, ground_ft, tunnel, c["dx_max_mi"])
    s_pipe = headloss_ft_per_mi(q_cfs, d_in, n_pipes)
    if seg_tun.any():
        bore_in, n_t = _tunnel_hyd(q_cfs)
        s_tun = headloss_ft_per_mi(q_cfs, bore_in, n_t)
    else:
        s_tun = s_pipe
    dx = np.diff(x)
    F = np.concatenate([[0.0], np.cumsum(np.where(seg_tun, s_tun, s_pipe) * dx)])
    u0 = float(start_head_ft)
    end_head = float(z[-1]) if end_head_ft is None else float(end_head_ft)
    target_u = end_head + F[-1]
    L, U = _windows(z, F, u0, target_u, hmin, hmax)

    g_post, g_feas = _greedy(L, U, u0, cap)
    post, bad = None, None
    if c["method"] == "dp":
        post, bad = _dp(L, U, u0, cap, float(c["dh_ft"]), c["station_penalty_ft"], c["turbine_penalty_ft"])
    used = "dp"
    feasible = True
    if post is None:
        post, used, feasible = g_post, "greedy", g_feas
    res = _summarise(x, z, gnd, F, post, u0, target_u, q_cfs, c, hmin, hmax, cap)
    res["feasible"] = bool(res["feasible"] and feasible)
    gs = _summarise(x, z, gnd, F, g_post, u0, target_u, q_cfs, c, hmin, hmax, cap)
    res["greedy"] = {k: gs[k] for k in ("total_lift_ft", "total_turbine_drop_ft", "feasible")}
    res["greedy"]["n_stations"] = len(gs["stations"])
    res["greedy"]["feasible"] = bool(gs["feasible"] and g_feas)
    res["method_used"] = used
    if bad is not None and c["method"] == "dp":
        res["dp_infeasible_at_mi"] = float(x[bad])
    res.update(friction_slope_pipe_ft_per_mi=s_pipe, friction_slope_tunnel_ft_per_mi=s_tun,
               d_in=d_in, n_pipes=n_pipes, q_cfs=q_cfs,
               start_head_ft=u0, end_head_ft=end_head)
    return res


def _summarise(x, z, gnd, F, post, u0, target_u, q_cfs, c, hmin, hmax, cap):
    n = len(x)
    pre = np.empty(n)
    pre[0] = u0
    pre[1:] = post[:-1]
    stations, turbines = [], []
    tol = 1e-6
    for i in range(n):
        d = post[i] - pre[i]
        if d > tol:
            stations.append({"chainage_mi": float(x[i]), "lift_ft": float(d),
                             "suction_hgl_ft": float(pre[i] - F[i]), "ground_ft": float(z[i])})
        elif d < -tol:
            turbines.append({"chainage_mi": float(x[i]), "drop_ft": float(-d), "terminal": False})
    term = post[-1] - target_u
    if term > tol:
        turbines.append({"chainage_mi": float(x[-1]), "drop_ft": float(term), "terminal": True})
    for t in turbines:
        t["recovered"] = bool(t["drop_ft"] >= c["min_turbine_drop_ft"] and (c["terminal_turbine"] or not t["terminal"]))
    hgl = post - F
    hgl_pre = pre - F
    hgl_end = target_u - F[-1]
    p_pre, p_post = hgl_pre - z, hgl - z
    pmax = np.maximum(p_pre, p_post)
    pmin = np.minimum(p_pre, p_post)
    # exemptions: intake pre-state at node 0, delivery node
    chk_min = pmin.copy()
    chk_min[0] = np.inf   # node 0 is the intake / reservoir outlet (submergence = start_head - z0)
    chk_min[-1] = np.inf
    lift = sum(s["lift_ft"] for s in stations)
    drop = sum(t["drop_ft"] for t in turbines)
    rec = sum(t["drop_ft"] for t in turbines if t["recovered"])
    fr = float(F[-1])
    feas = (all(s["lift_ft"] <= cap + 1e-6 for s in stations)
            and float(np.max(pmax[1:-1], initial=-np.inf)) <= hmax + 1e-6
            and float(np.min(chk_min)) >= hmin - 1e-6)
    return {
        "stations": stations, "turbines": turbines,
        "hgl_ft": hgl, "hgl_pre_ft": hgl_pre, "chainage_mi": x, "conduit_ft": z, "ground_ft": gnd,
        "pressure_head_ft": p_post,
        "total_lift_ft": float(lift), "total_turbine_drop_ft": float(drop),
        "recovered_drop_ft": float(rec), "friction_ft": fr,
        "pump_kwh_per_af": pump_kwh_per_af(lift), "turbine_kwh_per_af": turbine_kwh_per_af(rec),
        "max_pressure_head_ft": float(np.max(pmax)),
        "min_pressure_head_ft": float(np.min(chk_min[:-1])) if n > 1 else float("nan"),
        "balance_error_ft": float(lift - drop - fr - (hgl_end - u0)),
        "pump_mw": mw_at(q_cfs, lift) / float(_hyd("pump_wire_to_water_eff", 0.82)),
        "turbine_mw": mw_at(q_cfs, rec) * float(_hyd("turbine_eff", 0.85)),
        "feasible": bool(feas),
    }


# --------------------------------------------------------------------------------------
# sizing
# --------------------------------------------------------------------------------------
def _crf(rate: float, years: float) -> float:
    return rate / (1 - (1 + rate) ** -years) if rate > 0 else 1.0 / years


def _manning_depth_ft(q_cfs, slope_ft_ft, n, z_side=1.5, b_over_y=2.0):
    """Normal depth [ft] of a trapezoid (bottom = b_over_y * y, side slope z:1), US Manning 1.486."""
    def q_of(y):
        b = b_over_y * y
        a = (b + z_side * y) * y
        p = b + 2 * y * math.sqrt(1 + z_side**2)
        return 1.486 / n * a * (a / p) ** (2 / 3) * math.sqrt(slope_ft_ft)
    lo, hi = 0.01, 200.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if q_of(mid) < q_cfs else (lo, mid)
    return 0.5 * (lo + hi)


def _canal_option(x, g, q_cfs, start_head, end_head, tol_ft):
    cp = _P().get("hydraulics", {}).get("canal", {})
    smax = float(val(cp.get("max_slope_ft_per_mi", 1.0)))
    n_man = float(val(cp.get("manning_n", 0.014)))
    unit = float(val(cp.get("cost_per_cfs_mi_usd", 30000)))
    length = x[-1] - x[0]
    slope = (start_head - end_head) / length
    grade = start_head - slope * (x - x[0])
    reason = None
    if slope <= 0:
        reason = "adverse or flat overall grade"
    elif slope > smax:
        reason = f"overall slope {slope:.2f} ft/mi > canal max {smax}"
    elif np.max(np.abs(g - grade)) > tol_ft:
        reason = f"ground departs >{tol_ft} ft from canal grade line"
    depth = _manning_depth_ft(q_cfs, max(slope, 1e-6) / _FT_PER_MI, n_man) if slope > 0 else float("nan")
    return {"eligible": reason is None, "reason": reason, "slope_ft_per_mi": slope,
            "normal_depth_ft": depth, "capex_base_usd": unit * q_cfs * length}


def size_conduit(chainage_mi, ground_ft, q_cfs, power_usd_kwh, start_head_ft=None, end_head_ft=None,
                 tunnel=None, cost_level="mid", diameters=None, n_pipes_options=None, caps=None,
                 refine_top=3, include_canal=True, canal_tol_ft=None) -> dict:
    """Choose conduit (pipe d_in x n_pipes, or canal) minimising annual cost.

    annual = (capex_base * (1 + soft)) * (CRF(r, life) + O&M fraction) + AF/yr * net kWh/AF * price
    capex_base = pipe ($/in-LF * d * LF * n, non-tunnel length) + tunnel ($/mi * tunnel_mi * n_bores)
               + pumps ($/MW * installed pump MW) + turbines ($/MW * recovered MW).
    Screening uses the greedy placement on a 2 ft grid; the best `refine_top` are re-run with DP.
    Returns {'best': dict, 'options': DataFrame, 'canal': dict}.
    """
    x = np.asarray(chainage_mi, float)
    g = np.asarray(ground_ft, float)
    start = float(g[0]) if start_head_ft is None else float(start_head_ft)
    t = np.zeros(len(x), bool) if tunnel is None else np.asarray(tunnel).astype(bool)
    hp = _P().get("hydraulics", {})
    diameters = list(diameters or hp.get("candidate_diameters_in", [72, 96, 120, 144, 168, 192, 216]))
    max_p = int(val(hp.get("max_pipes_per_corridor", 12)))
    vmax = float(_hyd("design_velocity_fps_max", 10.0))
    pipe_unit = float(_cost("pipe_usd_per_in_lf", cost_level, 15))
    pump_unit = float(_cost("pump_station_usd_per_mw", "value", 2.5e6))
    turb_unit = float(_cost("turbine_usd_per_mw", "value", 2.0e6))
    soft = float(_cost("soft_cost_adder", "value", 0.4))
    crf = _crf(float(_cost("discount_rate", "value", 0.05)), float(_cost("life_years", "value", 50)))
    om = float(_cost("om_fraction_capex_conveyance", "value", 0.01))
    peak = float(_cost("peaking_factor", "value", 1.1))
    tp = hp.get("tunnel", {})
    tun_unit = float(val(tp.get("cost_per_mi_usd_mid", 250e6)))
    afy = af_per_yr(q_cfs)
    if canal_tol_ft is None:
        canal_tol_ft = float(val((hp.get("canal") or {}).get("grade_tolerance_ft", 50.0)))

    # tunnel length (segments inside flagged runs, same rule as _prepare_profile)
    _, _, _, seg_tun = _prepare_profile(x, g, t, 1e9)
    seg_len = np.diff(x)
    tunnel_mi = float(np.sum(seg_len[seg_tun]))
    pipe_mi = float(x[-1] - x[0]) - tunnel_mi
    _, n_bores = _tunnel_hyd(q_cfs)

    def evaluate(d, n, method, dh):
        cc = {"method": method, "dh_ft": dh}
        if caps:
            cc.update(caps)
        r = place_stations(x, g, q_cfs, d, n, start, end_head_ft, caps=cc, tunnel=t)
        cap_pipe = pipe_unit * d * pipe_mi * _FT_PER_MI * n
        cap_tun = tun_unit * tunnel_mi * n_bores
        cap_pump = pump_unit * r["pump_mw"] * peak    # installed = avg x peaking factor, as energy_cost (F3-23)
        cap_turb = turb_unit * r["turbine_mw"] * peak
        base = cap_pipe + cap_tun + cap_pump + cap_turb
        total = base * (1 + soft)
        net_kwh = r["pump_kwh_per_af"] - r["turbine_kwh_per_af"]
        energy = afy * net_kwh * power_usd_kwh
        annual = total * (crf + om) + energy
        return {"kind": "pipe", "d_in": d, "n_pipes": n, "velocity_fps": velocity_fps(q_cfs, d, n),
                "method": r["method_used"], "feasible": r["feasible"], "n_stations": len(r["stations"]),
                "n_turbines": sum(tt["recovered"] for tt in r["turbines"]),
                "total_lift_ft": r["total_lift_ft"], "friction_ft": r["friction_ft"],
                "turbine_drop_ft": r["total_turbine_drop_ft"],
                "pump_kwh_per_af": r["pump_kwh_per_af"], "turbine_kwh_per_af": r["turbine_kwh_per_af"],
                "pump_mw": r["pump_mw"], "turbine_mw": r["turbine_mw"],
                "capex_pipe_usd": cap_pipe, "capex_tunnel_usd": cap_tun, "capex_pump_usd": cap_pump,
                "capex_turbine_usd": cap_turb, "capex_base_usd": base, "capex_usd": total,
                "annual_capital_usd": total * crf, "annual_om_usd": total * om,
                "annual_energy_usd": energy, "annual_cost_usd": annual,
                "usd_per_af": annual / afy, "pipe_mi": pipe_mi, "tunnel_mi": tunnel_mi}

    rows = []
    for d in diameters:
        n_min = int(math.ceil(q_cfs / (_area_ft2(d) * vmax)))
        if n_min > max_p:
            continue
        ns = n_pipes_options or range(n_min, min(n_min + 3, max_p) + 1)
        for n in ns:
            if n < 1 or n > max_p or velocity_fps(q_cfs, d, n) > vmax + 1e-9:
                continue
            rows.append(evaluate(d, n, "greedy", 2.0))
    opts = pd.DataFrame(rows)
    if len(opts):
        opts = opts.sort_values(["feasible", "annual_cost_usd"], ascending=[False, True]).reset_index(drop=True)
        refined = [evaluate(int(r.d_in), int(r.n_pipes), "dp", 1.0) for r in opts.head(refine_top).itertuples()]
        opts = pd.concat([pd.DataFrame(refined), opts.iloc[refine_top:]], ignore_index=True)

    canal = None
    if include_canal and not t.any():
        end = float(g[-1]) if end_head_ft is None else float(end_head_ft)
        canal = _canal_option(x, g, q_cfs, start, end, canal_tol_ft)
        if canal["eligible"]:
            total = canal["capex_base_usd"] * (1 + soft)
            opts = pd.concat([opts, pd.DataFrame([{
                "kind": "canal", "d_in": np.nan, "n_pipes": 0, "method": "manning", "feasible": True,
                "n_stations": 0, "n_turbines": 0, "total_lift_ft": 0.0,
                "friction_ft": start - end, "turbine_drop_ft": 0.0, "pump_kwh_per_af": 0.0,
                "turbine_kwh_per_af": 0.0, "pump_mw": 0.0, "turbine_mw": 0.0,
                "capex_base_usd": canal["capex_base_usd"], "capex_usd": total,
                "annual_capital_usd": total * crf, "annual_om_usd": total * om, "annual_energy_usd": 0.0,
                "annual_cost_usd": total * (crf + om), "usd_per_af": total * (crf + om) / afy,
                "pipe_mi": 0.0, "tunnel_mi": 0.0}])], ignore_index=True)
    if not len(opts):
        return {"best": None, "options": opts, "canal": canal}
    opts = opts.sort_values(["feasible", "annual_cost_usd"], ascending=[False, True]).reset_index(drop=True)
    best = opts.iloc[0].to_dict()
    best.update(power_usd_kwh=power_usd_kwh, q_cfs=q_cfs, af_per_yr=afy, crf=crf, soft_cost_adder=soft)
    return {"best": best, "options": opts, "canal": canal}


# --------------------------------------------------------------------------------------
# surge
# --------------------------------------------------------------------------------------
def wave_speed_fps(d_in: float, wall_in: float, e_pipe_pa: float = 207e9, k_water_pa: float = 2.19e9,
                   rho: float = 998.2, c1: float = 1.0) -> float:
    """Korteweg pressure-wave speed [ft/s] for a thin-walled elastic pipe."""
    a = math.sqrt(k_water_pa / rho / (1 + c1 * k_water_pa * d_in / (e_pipe_pa * wall_in)))
    return a / FT


def surge_check(q_cfs: float, d_in: float, n_pipes: int = 1, length_mi: float = 10.0,
                working_head_ft: float | None = None, wave_speed: float | None = None,
                closure_time_s: float | None = None, limit_factor: float | None = None) -> dict:
    """Joukowsky surge for full flow stoppage in one reach.

    wave_speed [ft/s]: default 3,200 ft/s, mid of the 3,000–3,500 ft/s range for thick-walled /
    mortar-lined steel (thin-walled Korteweg gives less; see wave_speed_fps).
    working_head_ft default = params max_working_pressure_head_ft. Limit = limit_factor * working cap.
    Closure slower than 2L/a: Michaud ΔH = 2 L V / (g Tc).
    """
    sp = _P().get("hydraulics", {}).get("surge", {}) or {}
    if wave_speed is None:
        wave_speed = float(val(sp.get("wave_speed_fps", 3200.0)))
    if limit_factor is None:
        limit_factor = float(val(sp.get("limit_factor", 1.5)))
    g = _g_ft()
    hcap = float(_hyd("max_working_pressure_head_ft", 760.0))
    work = hcap if working_head_ft is None else float(working_head_ft)
    limit = limit_factor * hcap
    v = velocity_fps(q_cfs, d_in, n_pipes)
    L = length_mi * _FT_PER_MI
    tcrit = 2 * L / wave_speed
    dh_jou = wave_speed * v / g
    if closure_time_s is None or closure_time_s <= tcrit:
        dh = dh_jou
    else:
        dh = min(dh_jou, 2 * L * v / (g * closure_time_s))
    allow = limit - work
    if allow <= 0:
        t_req = float("inf")
    elif dh_jou <= allow:
        t_req = 0.0
    else:
        t_req = max(tcrit, 2 * L * v / (g * allow))
    return {"velocity_fps": v, "wave_speed_fps": wave_speed, "joukowsky_dh_ft": dh_jou,
            "surge_dh_ft": dh, "working_head_ft": work, "peak_head_ft": work + dh, "limit_head_ft": limit,
            "exceeds": bool(work + dh > limit), "critical_time_s": tcrit,
            "recommended_closure_s": t_req, "length_mi": length_mi}
