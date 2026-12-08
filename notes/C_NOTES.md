# Agent C — hydraulics notes (part 1)

## Assumptions
- Friction: Darcy–Weisbach + Swamee–Jain, eps 0.3 mm, nu 1.004e-6 m2/s (params). Reference: twin 144-in @ 1,380 cfs -> 6.101 ft/s, 3.0322 ft/mi (matches 3.03).
- Placement works in u = HGL + cumulative friction; caps become a corridor [z+h_min+F, z+h_max+F]; DP on 1 ft head grid (dh_ft) minimises total lift + 5 ft-equivalent tie-break per station/turbine (algorithm knob, not a physical param).
- Greedy forward pass ("go as far as possible with minimal lift/drop") is also run; it is the fallback if DP finds no state, and reported under result['greedy'].
- One action (station or turbine) per profile node; profile densified to <= 0.1 mi.
- Node 0 (intake / reservoir outlet) exempt from min pressure; delivery node exempt (HGL brought to end_head exactly; excess -> terminal turbine).
- end_head_ft default = conduit elevation at the end (free discharge at grade).
- Turbine drops < 30 ft are treated as pressure-break valves (no recovery); all others recovered at turbine_eff 0.85.
- Near-delivery min pressure (20 ft) means ~20 ft residual is dissipated at the end of a pumped climb (not recovered, < 30 ft).
- Tunnels: PRESSURISED lined bores. Within a flagged run the conduit follows a straight portal-to-portal line (deep cover allowed); 760 ft working cap and 20 ft min still apply to that line. Friction uses params tunnel bore (25 ft), n_bores = ceil(Q / (A_bore * 12 ft/s)).
- A station's lift <= 650 ft; with 740 ft corridor width a node cannot host stacked stations; an intake whose ground at chainage 0 is > ~630 ft above start_head is infeasible (flagged).
- size_conduit: annual = capex*(1+0.40 soft)*(CRF(5%,50yr)=0.0548 + 1% O&M) + AF/yr*(pump-turbine kWh/AF)*price. Pump capex $2.5M/MW installed (wire), turbine $2.0M/MW (PLACEHOLDER param). Pipe $15/in-LF mid. Tunnel $250M/mi per bore (params cost_per_mi_usd_mid; the cost_per_ft_by_diam_usd multiplier is unused).
- Screening uses greedy on a 2 ft grid for each (d, n); top 3 re-run with DP on 1 ft grid.
- n_pipes options default n_min..n_min+3 (n_min from 10 ft/s cap). Because pipe cost is linear in d while capacity ~d^2, free-n sizing prefers few large pipes (e.g. 1x168-216 in for 1,380 cfs).
- Canal option: no tunnels, overall grade (start_head-end_head)/L in (0, 1.0 ft/mi], ground within +/-50 ft of the canal grade line (canal_tol_ft); cost $30k/(cfs*mi) PLACEHOLDER; normal depth from Manning n 0.014, trapezoid b=2y, 1.5:1 sides.
- Surge: Joukowsky dH = a*dV/g, full stop; a default 3,200 ft/s (mid of 3,000–3,500 ft/s for thick-walled/lined steel; textbook range, e.g. Wylie & Streeter "Fluid Transients"). Thin-wall Korteweg helper wave_speed_fps() gives ~3,000 ft/s for 144 in x 1.5 in wall. Limit 1.5x760 = 1,140 ft. Slow closure: Michaud dH = 2LV/(gTc); recommended Tc = max(2L/a, 2LV/(g*(limit-working))).

## Key numbers (synthetic checks, 1,380 cfs, twin 144 in)
- 5,000 ft climb / 200 mi: friction 606 ft, lift 5,624 ft, 9 stations, 7,020 kWh/AF pump.
- 4,000 ft descent / 100 mi from HGL 4,000: 5 in-line turbines + terminal, drop 3,714 ft, recovered ~3,207 kWh/AF.
- Surge, 20 mi reach @ 6.1 ft/s: dH 607 ft -> 1,367 ft peak > 1,140 limit; closure >= 105 s needed.
- size_conduit (5,000 ft climb, n fixed = 2): D = 120 in @ $0.01–0.03/kWh, 144 in @ $0.06, 168 in @ $0.15.

## Data gaps / open questions
- No route profiles exist yet (data/processed/routes/ empty); real-route test skips.
- Station fixed-cost per station not in params (only $/MW); station count tie-break is a pure algorithm knob.
- Surge assumes worst case at working cap; real transient analysis (surge tanks, air valves) out of scope.
- Turbine/pressure-break cut-off 30 ft is an assumption.

## Proposed params.yaml changes
```yaml
hydraulics:
  min_recoverable_turbine_drop_ft: {value: 30, units: "ft", note: "below this a pressure-break valve, no recovery; assumption (Agent C)"}
  surge:
    wave_speed_fps: {value: 3200, units: "ft/s", note: "lined steel 3,000-3,500 ft/s; textbook (Wylie & Streeter)"}
    limit_factor: {value: 1.5, units: "x working pressure cap", note: "orchestrator brief"}
  canal:
    grade_tolerance_ft: {value: 50, units: "ft", note: "max ground departure from canal grade line for canal eligibility; assumption"}
```
