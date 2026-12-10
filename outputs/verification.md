# Verification report (Agent F)

**Checks: 63 | PASS: 63 | FAIL open: 0**

Three lenses: F1 hydraulics/energy (18), F2 terrain/DEM (19), F3 demand/salinity/units/cost (26). Per-lens detail: [F1](verification/F1_hydraulics_energy.md), [F2](verification/F2_terrain_dem.md), [F3](verification/F3_demand_salinity_units_cost.md). Scratch scripts: `verification_scratch/`.

## F1 Hydraulics and energy

| id | check | status | expected | got | where |
|---|---|---|---|---|---|
| F1-01 | Reference velocity, twin 144 in at 1,380 cfs | PASS | 6.1 fps (tol 0.05) | 6.1009 fps | src/hydraulics.py velocity_fps |
| F1-02 | Reference friction slope, Swamee-Jain, 0.3 mm, 20 C | PASS | 3.03 ft/mi (tol 0.02) | 3.0322 ft/mi (f 0.011914, Re 6.77e6); Colebrook 3.017 | src/hydraulics.py headloss_ft_per_mi |
| F1-03 | Energy per AF-ft, pump /0.82, turbine x0.85 | PASS | 1.0236; 1.24829; 0.87006 kWh/(AF·ft) | Identical; physical 1.0242 (rho 1000) / 1.0223 (rho 998.2), diff <= 0.13% | params physics.kwh_per_af_ft_ideal; hydraulics |
| F1-04 | Leg pumped lift vs independent min-lift HGL march (163 legs) | PASS | Their lift >= mine, within ~1 ft grid + 5 ft/station | +0.2 to +10.7 ft (median 3.8), never negative; pump <= 13.4 kWh/AF diff; tunnel mi identical | verification_scratch/F1/march.py, legs_check.csv |
| F1-05 | Recovered turbine head per leg | PASS | ≈ grouped recoverable drops (>= 30 ft) | -27.6 to +20.2 ft (median +3.6), grouping only | scenarios/*.json turbine_kwh_per_af |
| F1-06 | Station constraints (lift, pressure, velocity) | PASS | lift <= 650 ft; head <= 760 ft; >= 20 ft; V <= 10 fps | 650.0 / 759.999 / 20.000 ft; 9.986 fps; 0/163 infeasible | verification_scratch/F1/check_stations.py |
| F1-07 | Scenario net kWh/AF rebuilt | PASS | within 0.5% | -0.052% to +0.052% over 27 designs (H1 18,904 vs 18,904) | verification_scratch/F1/scen.py |
| F1-08 | Energy balance closure | PASS | 0 ft per AF | 0.000 ft in 26/27; B1 20.4 ft (explained by F1-12) | verification_scratch/F1/scen.py |
| F1-09 | GW = TWh/8.766; installed MW | PASS | exact | max err 1.8e-15 GW; H1 pump 13,809 MW | src/energy_cost.py twh_to_gw |
| F1-10 | Pumped-storage GWh = MAF·ft·1.0236 | PASS | 1 MAF x 1,000 ft = 1,023.6 GWh | 1,023.6 GWh; 8 hubs within 2 GWh | terrain.storage_gwh; energy_cost.pumped_storage_gwh |
| F1-11 | Storage energy only above MOL | PASS | active <= 0.80 x storage; layer-by-layer head | H1 0.824 MAF, 3,265.0 GWh (indep 3,266); B1 20.515 MAF, 50,299 GWh (indep 50,327, 0.06%) | src/terrain.py active_storage, b1_storage; candidates_summary.csv |
| F1-12 | B1 hub level vs Lake Powell destination level | PASS | 0 ft difference | 3,600 vs 3,600 ft; B1->LAKE_POWELL 0 kWh/AF | destinations.csv; candidates_summary.csv; src/terrain.py:1090 |
| F1-13 | River-outlet turbine head basis | PASS | head = pool - DEM tailwater; B1 ~450-462 ft, ~392-402 kWh/AF | 458.6 ft (3,600 - 3,141.4), 399.01 kWh/AF (indep 399.23) | src/routing.py river_row; src/terrain.py tailwater_ft |
| F1-14 | B1->CAP_PHOENIX_TUCSON lift plausibility (round 2) | PASS | lift 1,354 ft (tol 100), net 1,404 kWh/AF | 1,355 ft, 1,405 kWh/AF; 653.8 mi (extra length forced by terrain) | data/processed/routes/B1__CAP_PHOENIX_TUCSON.csv; src/routing.py best_hub_dest_route |
| F1-15 | Legs with lift > 2x static (41) | PASS | excess from terrain under 740 ft window | all reproduced within 11 ft | verification_scratch/F1/legs_check.csv |
| F1-16 | Surge check plausibility | PASS | Joukowsky aV/g; Michaud 2LV/(gTc) | 606.8 ft ref; closure >= 52.7 s per 10 mi | src/hydraulics.py surge_check |
| F1-17 | gravity_fraction recompute | PASS | equals hub_ranking | identical to 4 dp, 9/9 | src/run_all.py gravity_fractions |
| F1-18 | gravity_fraction key consistent across outputs | PASS | one definition for energy block and metrics | 27/27 match (tol 1e-9); D1 p03 0.8980/0.5102 | src/energy_cost.py gravity_fractions |

## F2 Terrain and DEM

| id | check | status | expected | got | where |
|---|---|---|---|---|---|
| F2-01 | DEM vs USGS EPQS at 7 hub dam sites | PASS | <= 30 ft or <= 0.5 x relief | 90 m within 11.3 ft | data/processed/dem_region_90m.tif; a_spot.py |
| F2-02 | DEM vs EPQS at 8 destinations | PASS | <= 30 ft or relief-justified | <= 0.7 ft except Lake Mead +37.2 ft (relief 591 ft) | destinations.csv; a_spot.py |
| F2-03 | DEM vs EPQS at 4 route high points | PASS | <= max(30, 0.5 x relief) | -6.1 to +55.1 ft (tol 113) | data/processed/routes/*.csv |
| F2-04 | Source coast cells vs EPQS | PASS | <= 30 ft (US) | Carlsbad 19.1 vs 19.4 ft; Oxnard offshore N/A | sources.csv |
| F2-05 | H1 Strawberry vs USBR | PASS | 1,106,500 AF; streambed 7,361.0 ft; height 242 ft | 1.1065 MAF (injected); base Δ -3.1 ft; height Δ +2.5 ft; 135 m | src/terrain.py build_named_H1 |
| F2-06 | H1 +20 ft raise increment | PASS | 1.4547 MAF | 1.4531 MAF (Δ 0.1%) | candidates/H1_curve.csv |
| F2-07 | Independent flood-fill elevation-volume | PASS | within 10% | -6.3% (D5 50 ft) to <0.1% | verification_scratch/F2_terrain_dem/b_fill.py |
| F2-08 | Dam height on model axis; max 300 ft | PASS | crest - min axis ground (tol 0.5 ft), <= 300 ft | H2/D1/D2/D3 300.0, D4 198.2, D5 150.0 ft | src/terrain.py cross_valley_axis/impound |
| F2-09 | Basin membership via WBD HUC | PASS | consistent with drainage | all consistent | c_basins.py; candidates.geojson |
| F2-10 | D4 (old D5) LAKE_POWELL by river via tunnel exit | PASS | exit in Paria, n_basins 2, prescore 0.6177 | LAKE_MEAD;SEVIER_LAKE; prescore 0.618 | src/terrain.py below_glen_canyon, river_reach |
| F2-11 | GSL 4,200 ft NAVD88 vs USGS EAV | PASS | 12,480,879.57 AF; 827,634.41 ac | 12,480,880 AF; 827,634 ac | data/processed/lakes.csv |
| F2-12 | Carson Sink ~1,000 sq mi at ~3,940 ft | PASS | area within ±10 ft; vol within 10% | 1,001 sq mi / 25.67 MAF @ 3,940 (90 m: 3,930) | lake_scenarios.csv |
| F2-13 | Sevier spill ~4,602 ft | PASS | within 10 ft, 5% | 4,596 ft; 802 vs 803 sq mi | lake_scenarios.csv |
| F2-14 | Terminal-lake destination elev/area | PASS | Carson 4,160 ft, 5.271 MAF/yr; Sevier 4,602 ft, 1.954 MAF/yr; +lake 3.9455 MAF/yr | identical; 0 ft delta | destinations.csv; src/demand.py lake_level |
| F2-15 | GSL destination datum NAVD88 | PASS | 4,201.48 ft (tol 0.1) | 4,201.48 (csv); 4,201.5 (terrain.DESTS) | destinations.csv; src/terrain.py:605 |
| F2-16 | Routes do not cross ocean | PASS | 0 vertices > 10 km from endpoint | 0 of 258 routes; max 8.61 km | e_routes.py |
| F2-17 | Route ground_ft reproduces method | PASS | <= 1 ft | max 0.1 ft over 20 pts | src/routing.py _dem_profile |
| F2-18 | Route summit vs ±270 m minimax crossing | PASS | within 30 ft | -16 to +24 ft (was +80 to +317) | src/routing.py cross_track_min; recheck_f2_18.py |
| F2-19 | Seismic Qfault counts/km | PASS | counts exact, km within 1% | counts match 8/8; km within 0.4% | src/run_all.py seismic_exposure |

## F3 Demand, salinity, units, cost

| id | check | status | expected | got | where |
|---|---|---|---|---|---|
| F3-01 | Unit constants | PASS | 1 AF = 1,233.4818 m3; 1 cfs = 0.64632 MGD; 1 MAF/yr = 1,380.33 cfs | identical (1,380.3) | src/config.py |
| F3-02 | Hard-coded conversions outside config.py | PASS | none | a few literals equal to config values (contract-style only) | src/energy_cost.py:34,36; src/run_all.py:572,584 |
| F3-03 | kWh per AF-ft | PASS | 1.02416 / 1.02231 | 1.0236 (within 0.06%) | params physics.kwh_per_af_ft_ideal |
| F3-04 | TWh/yr->GW, MW | PASS | 9.069 GW; 12,256 MW | 9.069 GW; 12,256 MW | hub_ranking net_gw, pump_mw |
| F3-05 | Lake steady inflow 1,000 sq mi x 4 ft | PASS | 2.560 MAF/yr | 2.560 MAF/yr | demand.lake_steady_inflow_maf |
| F3-06 | lake_scenarios inflow/fill (12 rows) | PASS | area·640·evap, area·640·50, V/Q | within 0.002 MAF/yr, 0.01 MAF | lake_scenarios.csv |
| F3-07 | avg_depth <= max_depth, merged-body floor | PASS | gsl 146.4/174.9, sevier 459.8/529.8, carson 5000 440.6 ft (tol 10) | worst diff 0.05 ft; 12/12 | src/demand.py basin_hypsometry |
| F3-08 | NEVADA_LAKE_SEVIER vs hypsometry | PASS | 803 sq mi, 4,602 ft, 1.953 MAF/yr | 803 sq mi, 4,602 ft, 1.954 MAF/yr | destinations.csv |
| F3-09 | Salinity 2,000 sq mi x 50 ft at 4 ft/yr | PASS | 2x in 12.50 yr; salt 221.0 Mt/yr | identical | salinity_scenarios.csv |
| F3-10 | Salinity Carson 1,000 sq mi | PASS | 2x 9.64 yr; 2,239.6 yr; 114.9 Mt/yr | identical | salinity_scenarios.csv |
| F3-11 | Fill at 2x inflow, paraboloid | PASS | 9.66 yr, 54,081 mg/L | 9.7 yr, 54,011 mg/L (0.13%) | demand.salinity_trajectory |
| F3-12 | GSL south arm loading | PASS | +10% 4.25 yr, +25% 10.6 yr; 34.5 Mt/yr | 4.3/10.6 yr; 34.5 Mt/yr | salinity_scenarios.csv |
| F3-13 | Brine per AF and salt balance | PASS | 1.222 AF at 63,391 mg/L; 95.94 t/AF | identical; exact | demand.brine_per_af |
| F3-14 | Halite threshold units (round 2) | PASS | 317-330 g/L; 100.7-105.4 yr (tol 0.5) | '101-105 yr to halite (317-330 g/L)' | src/run_all.py:709; prior_conclusions.csv |
| F3-15 | Demand totals | PASS | hub 4.9, coastal 2.4, total 7.3 MAF/yr | identical | destinations.csv, hub_ranking |
| F3-16 | AZ GW vs Colorado gap double count | PASS | handled as stated | overlap stated; up to 1.0 of 4.9 MAF/yr | params demand.az_groundwater_overdraft_maf |
| F3-17 | Demand source keys exist | PASS | keys in SOURCES.md | D1-D13 present (D13 placeholder) | destinations.csv source |
| F3-18 | GSL destination datum | PASS | 4,201.48 ft NAVD88 (tol 0.05) | 4,201.48 ft | destinations.csv; src/demand.py _dest_rows |
| F3-19 | Annuity factor 5%/50 yr | PASS | 0.0547767 | 0.054776735 | energy_cost.annuity_factor |
| F3-20 | $/AF rebuild, 9 x 3 prices | PASS | within 2% | max 0.11% | hub_ranking.csv usd_per_af_* |
| F3-21 | Capex components | PASS | formula match | D5 p01 exact, 269.78 B$ | energy_cost.route_capex |
| F3-22 | Pump MW from flow x head | PASS | 9,907 MW | 9,902 MW (0.05%) | route_capex pump_mw |
| F3-23 | Design sized at p is optimal at p | PASS | p03 design cheapest at $0.03/kWh, 9/9 | 9/9 and 27/27, 0.00% gap; H2 p03 3,984.91 $/AF | src/run_all.py Sizer, build_hub |
| F3-24 | Coastal cost completeness | PASS | 80.966 B$; 2,168 $/AF p01 | 80.965 B$; 2,167.93 $/AF | src/run_all.py build_coastal |
| F3-25 | Ranking re-run from csv + weights | PASS | B2,D5,H2,H1,B1,D1,D3,D4,D2 | identical, diff <= 1.1e-6 | scoring.score; hub_ranking.csv |
| F3-26 | Breakeven and prior_conclusions | PASS | listed values | all within $2/AF or rounding | breakeven.csv, prior_conclusions.csv |

## Fix history

Details: [fixes.md](verification/fixes.md); rechecks: [recheck_round1.md](verification/recheck_round1.md), [recheck_round2.md](verification/recheck_round2.md) (also F1_13, F1_18, F2_14, F3_07 recheck files in `outputs/verification/`).

| round | checks | FAILs | notes |
|---|---|---|---|
| 0 | 63 | 16: F1-11, F1-12, F1-13, F1-14, F1-18, F2-08, F2-10, F2-14, F2-15, F2-18, F3-07, F3-08, F3-14, F3-18, F3-23, F3-24 | initial verification |
| 1 | 63 | 4: F1-14, F3-07, F3-14, F3-23 | all 16 fixed at root cause (none a verifier error); hub sites re-run (old D5 -> D4); pytest 100 passed |
| 2 | 63 | 0 | F1-14 routing relief penalty, F3-07 merged-body floor, F3-14 halite label, F3-23 topology comparison; B2 #1 (0.642) vs H2 #2 (0.637); pytest 106 passed |

## Open FAILs

None.

## F4 report audit — OPEN (not fixed; session closed 2026-12-10)

The model-level checks above are all PASS (63/63). The final report audit (outputs/verification/F4_report_audit.md) found 7 report-consistency FAILs. The fix step did not run because the subagent spend limit was reached. None of them changes the ranking direction (no hub beats B2), but each must be fixed before the report is quoted:

| id | issue |
|---|---|
| F4-19 | Headline pairs $/AF at $0.01 (design_p01) with GW from design_p03 (H2 8.1 GW vs 9.0 GW at p01); B2 GW inconsistent (5.9 vs 6.36) |
| F4-20 | map.html H2 route layer draws the p03 design (204 mi pipe to Mead) under a p01 label (river via 12.4 km tunnel) |
| F4-21 | §2 pump/turbine MW labelled "avg" but are installed (avg × 1.10 peaking) |
| F4-22 | Several PASS rows in this file quote pre-fix values (e.g. F1-07 18,904 vs current 18,664 kWh/AF; F3-21 269.78 vs 281.91 B$) |
| F4-23 | Report text names demand as the largest tornado swing; the figure shows desal capex (1,410 vs 1,326 $/AF) |
| F4-24 | Pointer for hub-served 4.9 MAF/yr resolves to 12.125 (includes terminal_lake_option rows) |
| F4-25 | B2 seismic = 0 by convention decides weighted rank 1 by 0.005 pts; B2 also wins on every $/AF metric, but the score margin depends on the convention |
