"""scoring — multi-criteria ranking + 'what would have to be true' breakevens (Agent E).

score(df, weights): min–max normalise each criterion to [0, 1] with 1 = best, weighted mean, rank 1 = best.
NaN / constant handling:
  - criterion column missing from df -> dropped, remaining weights renormalised (reported in df.attrs).
  - column constant (max == min, ignoring NaN) -> all non-NaN rows get 1.0 (criterion does not discriminate).
  - NaN cell -> 0.0 (treated as worst; conservative: missing data cannot help a site).
"""
from __future__ import annotations

import math
from typing import Callable

import numpy as np
import pandas as pd

from .config import load_params

HIGHER_BETTER = {"gravity_fraction", "storage_gwh"}
LOWER_BETTER = {"net_kwh_per_af", "usd_per_af_p01", "usd_per_af_p03", "usd_per_af_p06", "tunnel_km",
                "max_dam_height_ft", "seismic", "seismic_conveyance"}


def default_weights() -> dict:
    return dict(load_params().get("scoring", {}).get("weights", {}))


def normalize(s: pd.Series, higher_better: bool) -> pd.Series:
    x = pd.to_numeric(s, errors="coerce").astype(float)
    lo, hi = x.min(skipna=True), x.max(skipna=True)
    if not np.isfinite(lo) or not np.isfinite(hi):
        return pd.Series(0.0, index=s.index)
    if hi - lo <= 1e-12 * max(1.0, abs(hi)):
        n = pd.Series(1.0, index=s.index)
    else:
        n = (x - lo) / (hi - lo) if higher_better else (hi - x) / (hi - lo)
    return n.where(x.notna(), 0.0)


def score(df: pd.DataFrame, weights: dict | None = None) -> pd.DataFrame:
    """Return a copy with n_<criterion> columns, 'score' (0–1, weighted mean) and 'rank' (1 = best)."""
    weights = dict(weights if weights is not None else default_weights())
    out = df.copy()
    used, dropped = {}, []
    for c, w in weights.items():
        if c not in out.columns:
            dropped.append(c)
            continue
        if c in HIGHER_BETTER:
            hb = True
        elif c in LOWER_BETTER:
            hb = False
        else:
            raise ValueError(f"unknown scoring criterion direction: {c}")
        out[f"n_{c}"] = normalize(out[c], hb)
        used[c] = float(w)
    wsum = sum(used.values())
    if wsum <= 0:
        out["score"] = np.nan
    else:
        out["score"] = sum(out[f"n_{c}"] * w for c, w in used.items()) / wsum
    out["rank"] = out["score"].rank(ascending=False, method="min").astype("Int64")
    out.attrs["criteria_used"] = used
    out.attrs["criteria_dropped"] = dropped
    return out.sort_values("rank").reset_index(drop=True) if len(out) else out


# --------------------------------------------------------------------------------------
# breakeven
# --------------------------------------------------------------------------------------
def find_crossing(f: Callable[[float], float], lo: float, hi: float, n: int = 41, tol: float = 1e-9):
    """Smallest x in [lo, hi] with f(x) = 0 (grid scan for sign change then bisection/brentq).
    Returns None if f has no sign change on the grid."""
    xs = np.linspace(lo, hi, n)
    ys = [f(float(x)) for x in xs]
    for i in range(len(xs)):
        if ys[i] == 0:
            return float(xs[i])
        if i and np.isfinite(ys[i - 1]) and np.isfinite(ys[i]) and ys[i - 1] * ys[i] < 0:
            try:
                from scipy.optimize import brentq
                return float(brentq(f, xs[i - 1], xs[i], xtol=tol * max(1.0, abs(xs[i]))))
            except Exception:
                a, b, fa = xs[i - 1], xs[i], ys[i - 1]
                for _ in range(200):
                    m = 0.5 * (a + b)
                    fm = f(m)
                    if fa * fm <= 0:
                        b = m
                    else:
                        a, fa = m, fm
                return float(0.5 * (a + b))
    return None


def breakeven(hub_cost: Callable[[float], float], nohub_cost: Callable[[float], float],
              lo: float, hi: float, n: int = 41):
    """x in [lo, hi] where hub_cost(x) == nohub_cost(x); None if no crossing."""
    return find_crossing(lambda x: hub_cost(x) - nohub_cost(x), lo, hi, n)


def what_would_have_to_be_true(hub: dict, nohub: dict, power_usd_kwh: float | None = None,
                               ranges: dict | None = None) -> dict:
    """Breakeven values at which hub $/AF == no-hub $/AF (levelized, energy_cost.usd_per_af).

    power price [USD/kWh] over [0, 0.20]; desal kWh/AF (membrane proxy) over [500, 6000];
    tunnel USD/mi over [0, 2e9]. Other variables held at params (power at middle params price).
    Each entry: {'value', 'range', 'hub_usd_per_af_base', 'nohub_usd_per_af_base'}; value None if no crossing.
    """
    from . import energy_cost as ec
    P = load_params()
    prices = P.get("power", {}).get("price_usd_per_kwh", [0.01, 0.03, 0.06])
    p0 = float(power_usd_kwh if power_usd_kwh is not None else sorted(prices)[len(prices) // 2])
    rg = {"power_usd_kwh": (0.0, 0.20), "desal.kwh_per_af": (500.0, 6000.0),
          "hydraulics.tunnel.cost_per_mi_usd_mid": (0.0, 2.0e9)}
    rg.update(ranges or {})
    out = {}
    base_h, base_n = ec.usd_per_af(hub, p0), ec.usd_per_af(nohub, p0)
    for key, (lo, hi) in rg.items():
        if key == "power_usd_kwh":
            fh = lambda x: ec.usd_per_af(hub, x)
            fn = lambda x: ec.usd_per_af(nohub, x)
        else:
            fh = lambda x, k=key: ec.usd_per_af(hub, p0, {k: x})
            fn = lambda x, k=key: ec.usd_per_af(nohub, p0, {k: x})
        out[key] = {"value": breakeven(fh, fn, lo, hi), "range": (lo, hi),
                    "hub_usd_per_af_base": base_h, "nohub_usd_per_af_base": base_n}
    return out


def rank_scenarios(scenarios: list[dict], weights: dict | None = None) -> pd.DataFrame:
    """Convenience: energy_cost.scenario_metrics for each scenario, then score()."""
    from . import energy_cost as ec
    return score(pd.DataFrame([ec.scenario_metrics(s) for s in scenarios]), weights)
