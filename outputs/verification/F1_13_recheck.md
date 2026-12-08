# F1-13 recheck (round 1): river-outlet turbine head basis. Status: PASS

Script: verification_scratch/F1_hydraulics_energy/recheck_f1_13.py (independent; uses data/processed/dem_region_90m.tif).
- Code (src/routing.py river_row) now uses head = water_level_ft - tailwater_ft for main-dam-outlet legs. tailwater_ft comes from src/terrain.py tailwater_ft: the 90 m DEM minimum within ±270 m, with pool cells excluded.
- B1 (Glen Canyon) to LAKE_MEAD: head 3,600.0 - 3,141.4 = 458.6 ft. 399.01 kWh/AF in routes_summary.csv and outputs/scenarios/B1.json (p01/p03/p06 and +lake). Before: 710 ft, 617.7 kWh/AF.
- Independent check: 90 m DEM min within 270 m of the dam = 3,141.4 ft (matches exactly). Min within 1 km = 3,139.5 ft. Steepest descent from the dam lands at 3,138.5 ft. Lees Ferry = 3,104.9 ft. So head is 458.6 ft, against an independent 458.6–461.5 ft (<1%). That is below my earlier upper bound of 550–595 ft.
- kWh/AF: 458.6 ft × 1.0241 kWh/AF/ft × 0.85 (params turbine_eff) = 399.23, vs 399.01 reported (diff 0.05%, within 0.5%).
- Other main-dam-outlet legs: reported tailwater vs independent DEM min within 270 m of the dam point.
  - H1: 7,366.5 vs 7,366.5
  - H2: 6,919.6 vs 6,919.6
  - D1: 7,582.0 vs 7,582.0
  - D2: 7,116.7 vs 7,116.7
  - D3: 6,868.7 vs 6,868.0
  - D5: 6,358.6 vs 6,358.6
  - D4: 7,419.9, centered on the axis minimum rather than the dam point. The descent walk gives 7,414.2 (diff 5.7 ft, about 3% of the 200 ft head).
  - Tailwater − foundation differences are now -28 to +9 ft for the small dams, so this basis was never material there.
- Residual (not a FAIL): the tailwater is a DEM minimum within 270 m, not a modelled tailwater stage. That error is a few feet, about 1% of head.
- Pytest: 100 passed.
