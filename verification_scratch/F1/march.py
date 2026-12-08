"""Independent HGL march (Agent F1). Own Swamee-Jain, own profile prep, own lazy (play-operator)
minimum-lift solver on a u = HGL + F corridor. Only uses src.routing.flag_tunnels to obtain the
tunnel flags at the design flow (geometry input), and src.hydraulics.place_stations ONLY for the
cross-check of their station list against the constraints."""
import json, math, glob, sys
import numpy as np, pandas as pd
sys.path.insert(0, '/home/user/150-TWh-yr')
ROOT = '/home/user/150-TWh-yr/'
FT = 0.3048; G = 9.80665; NU = 1.004e-6; EPS = 0.3e-3
K = 1.0236; EP = 0.82; ET = 0.85
CAP, HMAX, HMIN, MINDROP = 650.0, 760.0, 20.0, 30.0
CFS_PER_MAF = 1e6 * 1233.48183754752 / (365.25 * 86400) / 0.028316846592

def sj_ftmi(q_cfs, d_in, n):
    D = d_in * 0.0254; A = math.pi * D * D / 4
    V = q_cfs / n * 0.028316846592 / A
    Re = V * D / NU
    f = 0.25 / math.log10(EPS / D / 3.7 + 5.74 / Re ** 0.9) ** 2
    return f * V * V / (2 * G * D) * 5280.0, V / FT

def prep(x, g, t, dx=0.1):
    z = g.copy(); n = len(x); segt = np.zeros(n - 1, bool)
    i = 0
    while i < n:
        if t[i]:
            j = i
            while j + 1 < n and t[j + 1]: j += 1
            p0, p1 = max(i - 1, 0), min(j + 1, n - 1)
            z[p0:p1 + 1] = np.interp(x[p0:p1 + 1], [x[p0], x[p1]], [g[p0], g[p1]])
            segt[p0:p1] = True
            i = j + 1
        else:
            i += 1
    X = [x[0]]; Z = [z[0]]; S = []
    for k in range(n - 1):
        m = max(1, int(math.ceil((x[k + 1] - x[k]) / dx - 1e-9)))
        for s in range(1, m + 1):
            X.append(x[k] + s / m * (x[k + 1] - x[k])); Z.append(z[k] + s / m * (z[k + 1] - z[k])); S.append(segt[k])
    return np.array(X), np.array(Z), np.array(S, bool)

def march(x, z, segt, s_pipe, s_tun, h0, h1):
    """lazy play operator: minimal total lift; returns dict."""
    F = np.concatenate([[0.], np.cumsum(np.where(segt, s_tun, s_pipe) * np.diff(x))])
    L = z + HMIN + F; U = z + HMAX + F
    L[0] = min(L[0], h0); U[0] = max(U[0], h0)
    tgt = h1 + F[-1]
    L[-1] = tgt; U[-1] = max(U[-1], tgt)
    n = len(x)
    u = h0; lifts = []; drops = []; infeas = []
    # u must be inside window at node i before AND after action; segment i..i+1 constant
    # node 0 action, then for each node i, choose post value for segment i (to i+1): in [max(L_i,L_i+1), min(U_i,U_i+1)]
    pre_ok = []
    for i in range(n):
        if i < n - 1:
            lo, hi = max(L[i], L[i + 1]), min(U[i], U[i + 1])
        else:
            lo, hi = L[i], U[i]
        if lo > hi + 1e-9:
            infeas.append(float(x[i])); lo = hi = 0.5 * (lo + hi)
        if u < lo - 1e-9:
            lifts.append((float(x[i]), lo - u)); u = lo
        elif u > hi + 1e-9:
            drops.append((float(x[i]), u - hi)); u = hi
    term = u - tgt
    if term > 1e-9:
        drops.append((float(x[-1]) + 1e-6, term)); u = tgt
    lift = sum(l for _, l in lifts); drop = sum(d for _, d in drops)
    # recoverable drops: group contiguous drop nodes (no lift in between, adjacent nodes) into one turbine
    groups = []; cur = None; last_x = None
    ev = sorted([(xx, 'L', v) for xx, v in lifts] + [(xx, 'D', v) for xx, v in drops])
    for xx, k, v in ev:
        if k == 'D':
            if cur is None: cur = v
            else: cur += v
        else:
            if cur is not None: groups.append(cur); cur = None
    if cur is not None: groups.append(cur)
    rec_lazy = sum(d for _, d in drops if d >= MINDROP)
    rec_group = sum(gv for gv in groups if gv >= MINDROP)
    maxlift = max([l for _, l in lifts], default=0.0)
    return dict(lift=lift, drop=drop, fric=float(F[-1]), rec_lazy=rec_lazy, rec_group=rec_group,
                max_single_lift=maxlift, n_lifts=len(lifts), infeasible_at=infeas,
                balance=lift - drop - F[-1] - (h1 - h0))

def tunnel_bores(q):
    return max(1, int(math.ceil(q / (math.pi * 25 ** 2 / 4 * 12) - 1e-9)))

def leg_check(leg, use_their_tunnels=True):
    from src import routing
    prof = pd.read_csv(ROOT + leg['route_file'])
    x = prof.chainage_mi.to_numpy(float); g = prof.ground_ft.to_numpy(float)
    q = leg['maf_yr_sized'] * CFS_PER_MAF
    k = int(leg['n_corridors'] or 1); qc = q / k
    npc = int(leg['n_pipes']) // k
    t, _ = routing.flag_tunnels(x, g, qc, leg['power_usd_kwh'])
    X, Z, S = prep(x, g, np.asarray(t, bool))
    sp, v = sj_ftmi(qc, leg['d_in'], npc)
    st, _ = sj_ftmi(qc, 300.0, tunnel_bores(qc))
    r = march(X, Z, S, sp, st, leg['start_ft'], leg['end_ft'])
    r.update(q_cfs=q, v_fps=v, s_pipe=sp, tunnel_mi=float(np.sum(np.diff(X)[S])), x=x, g=g, t=t, qc=qc, npc=npc,
             ground_max=float(g.max()), ground_min=float(g.min()))
    # cumulative positive climb of the ground (pure terrain indicator)
    dz = np.diff(Z); r['cum_climb_conduit'] = float(dz[dz > 0].sum())
    return r
