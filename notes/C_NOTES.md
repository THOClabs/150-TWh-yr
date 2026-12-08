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

# Agent C — routing notes (part 2)

Code: `src/routing.py`; run `python -m src.routing` (~6 min, 4 cores) -> `data/processed/routes/<from>__<to>.csv` (258 files, ~13 MB) + `data/processed/routes_summary.csv` (283 rows). Tests: `tests/test_routing.py` (7 pass).

## Method / assumptions
- Search grid: dem_region_270m.tif MIN-pooled 4x4 -> 1,080 m (MCP at 270 m not needed; min-pool keeps narrow canyon floors visible; mean-pool hid them). 1 MCP_Geometric (8-conn) per hub / per destination serves all its legs (cost is symmetric); ~1.5 s each.
- Cell cost = cell_m x (1 + 20*slope[m/m] + 0.003/ft * max(0, z - z_ref)); z_ref = hub water level (hub legs) or destination elevation (B2 legs). Tested b in {0.003, 0.01, 0.03}, a in {5, 20}: 0.003/20 gave lowest $/AF on 3 of 4 test legs.
- A linear "grade corridor" penalty (target HGL between end heads; `cost_surface(..., start_head_ft, end_head_ft)`) is implemented but NOT used: it gave worse routes (more pumping) on all test legs.
- Ocean = elev < 0 m connected to raster edge -> impassable, except within 10 km of an endpoint. Salton trough / Death Valley stay land (checked).
- Profile: path simplified (tol 540 m), resampled every 0.5 mi, ground = bilinear on a 3x3 MIN filter of the 270 m DEM (alignment may shift +/-270 m to the valley floor / saddle).
- Tunnels: envelope = grey opening of ground (window 20 mi, ends padded by linear extrapolation); ridges > 100 ft above envelope are candidates; tunnel if annualised tunnel cost ($250M/mi x n_bores x 1.4 x (CRF+O&M)) < annualised surface cost (pump - turbine energy on the hump height at the design Q at $0.03/kWh, plus pump $2.5M/MW and turbine $2.0M/MW). Pipe cost credit over the tunnel length is ignored (slightly favours surface).
- Design flows: source->hub = 4.9 MAF/yr = 6,764 cfs (sum of central hub-served demand, terminal-lake options excluded); hub->dest and B2 source->dest = that destination's maf_yr. Corridors split if Q > 12 x 216-in at 10 ft/s (30,500 cfs); never triggered.
- Heads: source legs start at 0 ft (sea level); hub legs start at hub water_level_ft (B); deliveries end at destination elev_ft (D). static_lift_ft = end_ft - start_ft, SIGNED (negative = net drop).
- Sizing: hydraulics.size_conduit at $0.03/kWh mid pipe cost; capex_usd includes 40 % soft cost, pumps and turbines; usd_per_af = conveyance-only annual cost / AF. design: pipe | mixed (pipe + tunnel) | canal (never chosen) | river | none (B1->LAKE_POWELL co-located).
- gravity = True only if total pump lift = 0. No hub->dest PIPELINE is pure gravity: the 760 ft working-pressure cap forces pressure breaks into canyons and re-pumping out of them. Gravity delivery exists only as design='river'.
- River rows (from B's candidates_summary to_* = "river ..."): zero conveyance capex; capex_usd = outlet powerhouse only; turbine head = water level - dam base (B spill_elev_ft) for "main dam outlet", or - 90 m DEM ground at B's tunnel exit for "tunnel exit"/"pool spans divide". Downstream existing plants (Glen Canyon, Hoover, Diamond Fork/Spanish Fork drops) not credited. Channel losses NOT modelled (river_loss_fraction 0, PLACEHOLDER). Hub tunnel is NOT in route tunnel_mi (E costs hub.tunnel_km).
- UTAH_LAKE river rows (H1, D1, D4) use 4,489 ft (Utah Lake compromise elevation, Utah DWR, not fetched) and maf = all hub-served demand; UTAH_LAKE is not in destinations.csv.

## Key numbers (mid case, $0.03/kWh)
- Best source->hub (all via SC_OXNARD): B1 546 mi, 13,127 pump / 4,089 turbine kWh/AF, $78 B; H2 509 mi 16,511/3,314, $76 B; D5 17,238/3,550; H1 692 mi 18,335/3,808, $93 B; 3 x 216 in, 19-30 stations. Pumping ~1.5-2x ideal static (7,600 ft -> 9,490 kWh/AF) because of friction (~2,400 ft at 8.9 ft/s) and basin-and-range undulation.
- Cheapest hub->dest pipelines: D5->LAKE_POWELL 74 mi 149/3,252 kWh/AF; H2->LAKE_POWELL 86 mi 111/2,985; D1->GSL 124 mi 31/2,400; H2->SEVIER 113 mi 992/2,822; H1->GSL 115 mi 1,396/3,144.
- River outlet heads: B1 (Glen Canyon) 710 ft = 618 kWh/AF; D4->GSL tunnel exit 411 ft; H1 main outlet 244 ft; D3->GSL 32 ft.
- B2 (no hub) best per destination: GC_KINO->CAP 380 mi 2,683 kWh/AF; SC_CARLSBAD->LAKE_MEAD 357 mi 5,783/2,005; SC_HUNTINGTON->LAKE_POWELL 15,872/5,560; SC_CARLSBAD->GSL 17,434/3,886.

## Data gaps / open questions
- Ground profiles are 270 m (Terrarium); canyon crossings and ridge heights are +/- a few hundred ft. 90 m DEM not used for routing (no Mexico coverage, 622 MB).
- Monotone-grade preference is not in the MCP (isotropic cost cannot see direction); routes may dip into basins they must re-climb. Hydraulics then charges the pump/turbine loss honestly.
- H1 tunnel-exit head (136 ft) understates Diamond Fork: real Syar/Sixth Water drop is larger but is along a river, outside "outlet only" rule.
- If B regenerates candidates.geojson / candidates_summary.csv, re-run `python -m src.routing`.
- No right-of-way, crossing, or urban avoidance (out of scope). No Mexican fault/geology info.

## Proposed params.yaml changes
```yaml
routing:
  coarsen: {value: 4, units: "x 270 m cells", note: "MCP search grid 1,080 m (min-pool); algorithm knob (Agent C)"}
  a_slope: {value: 20.0, units: "cost multiplier per m/m slope", note: "5% grade doubles cell cost; tuned on 4 legs (Agent C)"}
  b_elev_per_ft: {value: 0.003, units: "cost multiplier per ft above z_ref", note: "1,000 ft above leg's top water surface -> x4; tuned (Agent C)"}
  intake_radius_km: {value: 10, units: "km", note: "ocean cells passable near an endpoint"}
  step_mi: {value: 0.5, units: "mi", note: "profile sampling"}
  profile_min_filter_cells: {value: 3, units: "270 m cells", note: "profile ground = local min (alignment flexibility +/-270 m); assumption"}
  tunnel_window_mi: {value: 20, units: "mi", note: "max ridge width treated as tunnel candidate"}
  tunnel_min_hump_ft: {value: 100, units: "ft", note: "min ridge height above envelope to consider a tunnel"}
  river_loss_fraction: {value: 0.0, units: "-", note: "PLACEHOLDER natural-channel conveyance loss (evap/seepage) not modelled"}
  power_usd_kwh: {value: 0.03, units: "USD/kWh", note: "sizing price = power.price_usd_per_kwh mid"}
destinations_extra:
  utah_lake_elev_ft: {value: 4489, units: "ft", note: "Utah Lake compromise elevation (Utah DWR); not fetched"}
```
