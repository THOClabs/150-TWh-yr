# Verification fixes

## Fix round 1

Scope: 16 FAIL findings from F1_hydraulics_energy.md, F2_terrain_dem.md and F3_demand_salinity_units_cost.md.
All 16 are fixed in code, data or params. None was judged a verifier error.

Regeneration chain:
1. `src.data_fetch`: new steps `huc8_1407` and `dem_270m_valleymin`.
2. Full terrain candidate run, about 30 min, then `refine_named`.
3. `python -m src.demand`.
4. `python -m src.routing`, then `--resize-only`, about 4 min with 4 workers.
5. `python -m src.run_all`, about 38 min.

Tests: `python -m pytest -q -p no:cacheprovider` gives 100 passed. New regression tests are in tests/test_fix_round1.py.
Units: ft, MAF, GWh, $/AF, kWh/AF. Conversions use src/config.py (FT, AF_M3, ACRE_M2).

| id | fix (file:function) | before → after |
|---|---|---|
| F1-11 | `src/terrain.py:active_storage`, `powerlaw_band`, `_curve_row`, `b1_storage` | storage_gwh now counts only the active layer, from MOL to the full level. For an existing pool with no bathymetry (H1 Strawberry, B1 Powell) it uses a power-law hypsometry V=V0(h/D)^n with n=A0·D/V0. H1 4,420 → 3,265 GWh (active 0.824 MAF). B1 63,869 → 50,299 GWh (active 20.51 MAF, to Mead at 1,220 ft). |
| F1-12 | `src/terrain.py` B1 water_level; params `demand.lake_powell_operating_elev_ft` | B1 hub level 3,700 → 3,600 ft. It now equals the LAKE_POWELL destination (3,600 ft), and `src/demand.py` reads the same param. |
| F1-13 | `src/terrain.py:tailwater_ft`, `impound`; `src/routing.py:river_row` | River-outlet head is now pool − tailwater, where tailwater is the 90 m DEM minimum within 270 m downstream of the dam. Before, it was pool − foundation. B1: 710 ft / 617.7 kWh/AF → 458.6 ft (3,600 − 3,141.4) / 399 kWh/AF. |
| F1-14 | `src/data_fetch.py:build_dem_270m_valleymin`; `src/routing.py:cost_surface_from_array` (slope taken on a 3×3 local-min surface), `refine_path` (±4 km refinement on the valley-min 270 m DEM), grade corridor for descending hub→destination legs, `_profile` (90 m cross-track min) | Root cause: the 270 m mean DEM filled the Marble and Grand Canyon gorges, so the routes cut across canyon bends over ridges. B1→CAP_PHOENIX_TUCSON total lift 11,784 → 2,804 ft. Static is −2,496 ft and turbine drop is 2,020 ft. |
| F1-18 | `src/energy_cost.py:gravity_fractions`, `scenario_energy`; `src/run_all.py:gravity_fractions` (delegates) | `energy.gravity_fraction` now uses the scored definition, as in metrics (for example D1: 0.5102 → 0.8980 in both). The pure-gravity share is reported under its own key, `pure_gravity_fraction`. |
| F2-08 | `src/terrain.py:cross_valley_axis` (returns axis min), `impound` (foundation and structural height on the original axis cells), `_curve_row`, `evaluate_site` (skips structural height > hub.max_dam_height_ft = 300), `prescore`, `_feature` | dam_height_ft is now crest − min ground on the model's own axis. Before, it was crest − DEM at the dam point. H2 432 ft structural (reported as 300) → re-sited at 300 ft structural. All new dams are ≤ 300 ft: H2/D1/D2/D3 300, D4 198.2, D5 150. The old "D5" site was reported at 150 ft but its structural height is 198.2 ft. It is now D4. The nominal height is kept as `nominal_height_ft`. |
| F2-10 | `src/data_fetch.py:build_huc8_1407`; `src/terrain.py:below_glen_canyon`, `river_reach` | HUC8 14070007 (Paria) outlets no longer reach LAKE_POWELL, because the Paria joins the Colorado at Lees Ferry, below the dam. Old D5 (now D4): LAKE_MEAD;LAKE_POWELL;SEVIER_LAKE → LAKE_MEAD;SEVIER_LAKE. |
| F2-14 | `src/demand.py:basin_lake`, `lake_level`, `_dest_rows`; `src/run_all.py:shift_end_head`, `lake_variant_maf`, sensitivity | A terminal-lake destination is now at the hypsometric water surface (WSE) for its area. Area is capped at the maximum standalone area. Carson elev 3,870 → 4,160 ft (2,000 sq mi, 5.271 MAF/yr). The +lake variant ends at the 1,000 sq mi WSE of 3,940 ft, not 3,870 ft. Sensitivity uses standalone areas only. |
| F2-15 / F3-18 | `src/demand.py` GSL known elevation = 4,198 + gsl_datum_offset (3.48); `src/terrain.py` DESTS; params note | GREAT_SALT_LAKE elev 4,198 → 4,201.48 ft NAVD88. |
| F2-18 | `src/routing.py:cross_track_min`, `_profile_pts`, `_profile`; params `routing.profile_min_filter_cells` semantics | Profile ground is now the cross-track minimum within ±270 m on the 90 m DEM, taking the maximum over each 0.5 mi bin. Before, it was a 2-D 3×3 minimum on the 270 m grid. The verifier's corridor-minimax check (verification_scratch/F2_terrain_dem/e_summit2.py method, on the 90 m DEM) moves from 80–317 ft understatement to −19 to +13 ft. |
| F3-07 | `src/demand.py:basin_hypsometry` (`min_ground_ft`), `build_lake_scenarios` | For non-standalone rows, max_depth is now measured from the merged water body's floor. lake_scenarios rows with avg_depth > max_depth: sevier 1,000/2,000/5,000 and gsl_desert 500–2,000 sq mi → 0 rows. |
| F3-08 | `src/demand.py:lake_level`, `_dest_rows` | Sevier is capped at its maximum standalone area of 803 sq mi, with WSE 4,602 ft. NEVADA_LAKE_SEVIER 4.864 → 1.954 MAF/yr. |
| F3-14 | params `lakes.halite_saturation_mg_l` 260k–300k → 317k–330k mg/L; `src/demand.py` HALITE_SAT_MG_L, HALITE_COLS; data/SOURCES.md D20 | The new value is 26.4 wt% × 1.20 kg/L = 317 g/L, per the CRC Handbook. The 330 g/L figure is the GSL north arm. Halite time for 2,000 sq mi of raw seawater: 80–95 → 101–105 yr. prior_conclusions now reads the new columns. |
| F3-23 | `src/run_all.py:base_design` (lower envelope) used in metrics, sensitivity, lake variant and breakeven; `src/routing.py:size_route` (tunnel pruning), `src/hydraulics.py:size_conduit` (peaking factor in the sizing capex) | (a) capex_total_busd, net_twh_yr, gravity and $/AF now come from one design, `design_used_pXX`. (b) There is one base point per scenario in sensitivity.csv and breakeven.csv. (c) The design sized at p03 is now the cheapest at p03 in 7/9 scenarios (was 0/9). Residuals: H2 +0.64% (4,012.4 vs 3,986.7 $/AF) and D5 +0.03%. These come from the discrete tunnel/diameter search, and the reported numbers use the envelope. The test tolerance is 1%. |
| F3-24 | `src/run_all.py:coastal_route`, `build_coastal`; params `coastal.central_valley_conveyance_mi` 150 (100–250), `coastal.socal_coast_conveyance_mi` 25 | Coastal deliveries now include conveyance pipe: Central Valley 2 × 168 in × 150 mi, plus 25 mi for SoCal coast. Coastal pipeline capex is 4.23 B$. coastal_usd_per_af at p01 is 2,008 → 2,168 $/AF, and 2,249 $/AF at p03. |

Effect on the ranking (hub_ranking.csv; score, then $/AF at 0.01/0.03/0.06 $/kWh):

| rank | scenario | score | $/AF p01 | p03 | p06 |
|---|---|---|---|---|---|
| 1 | H2 | 0.643 | 3,689 | 3,987 | 4,415 |
| 2 | B2 | 0.641 | 3,134 | 3,355 | 3,653 |
| 3 | D4 | 0.611 | 3,731 | 4,065 | 4,537 |
| 4 | D5 | 0.489 | 3,834 | 4,171 | 4,654 |
| 5 | H1 | 0.471 | 4,032 | 4,416 | 4,966 |
| 6 | B1 | 0.450 | 4,036 | 4,369 | 4,846 |
| 7 | D1 | 0.370 | 4,058 | 4,439 | 4,997 |
| 8 | D2 | 0.356 | 4,245 | 4,651 | 5,252 |
| 9 | D3 | 0.333 | 4,323 | 4,731 | 5,338 |

- Before (round 0): B2 0.650, D5 0.636, H2 0.591.
- The D sites were re-discovered under the 300 ft structural limit:
  - Old D5 (-112.040, 37.788) is now D4.
  - New D5 is at -115.173, 39.150 (10.1 MAF, 22,795 GWh).
- H2 moved to -112.4427, 37.6294.

## Fix round 2

Scope: 4 FAIL findings (F1-14, F3-07, F3-14, F3-23) from the round-1 recheck. All 4 are fixed in code. None was judged a verifier error. F1-14 has a residual against the verifier's 1,218 ft figure; see that row.

Regeneration chain: `python -m src.demand` (6 s), then `python -m src.routing` (full, 30 min), then `python -m src.run_all` (about 60 min, cold sizing cache).
Tests: `python -m pytest -q -p no:cacheprovider` gives 106 passed. New regression tests are in tests/test_fix_round2.py.
params.yaml: one new knob, `routing.descend_relief_window_km` = 10 km.

| id | fix (file:function) | before → after |
|---|---|---|
| F1-14 | **Change:** `src/routing.py:cost_surface_from_array` takes an optional 4th `grade_ft` element (relief window). On descending hub→destination legs, ground above the lowest ground within a 10 km window is penalised at `b_elev_per_ft`. This applies in both the coarse search (`cost_surface`) and the 270 m refinement (`refine_path`). `_relief_cells` reads the window. `best_hub_dest_route` (called from `route_all`) routes each descending leg with and without the relief term, sizes both with `size_route`, and keeps the one that is feasible with the lower $/AF. **Root cause:** round 1 penalised only ground above the falling grade line. The Lake Mead canyon-reach ridge (2,505 ft) and the Black Mountains (2,430 ft) lie below that line, so only slope was charged. A conduit that has already turbined its pressure away must pump back over such a ridge. | **B1→CAP_PHOENIX_TUCSON** (routing price $0.03/kWh): lift 2,804 → 1,355 ft. Turbine drop 2,020 → 333 ft. Net 1,747 → 1,405 kWh/AF. Length 609 → 654 mi. Friction 3,280 → 3,518 ft. **Alignment:** the leg now follows Lake Mead (Gregg, Virgin and Boulder basins) to Black Canyon. Maximum ground between mi 265 and 350 is 1,308 ft, beside Hoover Dam at mi 346. It was 2,505 ft at mi 281 and 2,430 ft at mi 324. **Residual vs the verifier's 1,218 ft (±100):** +137 ft. The verifier clipped the old 609 mi alignment to its minimax passes. Reaching those passes means following the lake, which is 45 mi longer. 45 mi × 5.4 ft/mi friction ≈ 240 ft. The new alignment has no forced climb above the Hoover crest + 76 ft. **Result is insensitive to the window:** 5 km gives 1,355 ft and 20 km gives 1,359 ft. **Other hub→dest legs (pipe and mixed, 69 total):** 20 get cheaper (for example H2→NEVADA_LAKE_CARSON lift 5,511 → 1,559 ft, D1→CAP 7,173 → 2,939 ft) and 0 get dearer. **Scenario B1:** net 79.98 → 79.64 TWh/yr. |
| F3-07 | `src/demand.py:basin_hypsometry`: `min_ground_ft` is now the floor of the flooded body under the same ≥1 sq mi pit rule that `basin_lake` uses for the bed. It is the n1-th lowest flooded cell, with n1 = ceil(1 sq mi / cell area) = 36 cells at 270 m, tracked with a max-heap in flood order. It was the raw single-cell minimum. | max_depth_ft for non-standalone rows: gsl_desert 500–2,000 sq mi 453.8 → 146.4 ft; gsl_desert 5,000 609.3 → 174.9; sevier 1,000/2,000 624.9 → 459.8; sevier 5,000 820.8 → 529.8; carson 5,000 619.9 → 440.6. All equal the verifier's robust values. avg_depth ≤ max_depth holds in 12/12 rows. |
| F3-14 | `src/run_all.py:prior_conclusions` claim (3): the label is formatted from `HALITE_SAT_MG_L/1000`. The old string slice `HALITE_COLS[i][14:-4]` cut off a digit. | '(31-33 g/L)' → '(317-330 g/L)'. Years unchanged at 101–105 yr. |
| F3-23 | `src/run_all.py:Sizer.__call__`: multi-start. Each leg is sized at every params price and the candidate with the lowest `leg_annual_usd` at the design price is kept, so the candidate set no longer depends on price. The cache key now includes an md5 of the route profile, so a re-routed leg cannot reuse a stale sizing. `build_hub`: when a river leg needs the hub tunnel, it also builds the topology with those legs replaced by their best conduit and keeps whichever has the lower full `energy_cost.usd_per_af`. This charges the shared hub-tunnel capex that the greedy per-destination choice left out. `cross_topologies` (in `build_all`, for hub scenarios and +lake variants) rebuilds each price's design with the other prices' delivery topologies (`force=`) and keeps the cheapest. **Verifier's diagnosis was right:** the cause was topology (the tunnel), not the diameter search, plus the discrete size_route heuristic for D5. | Design sized at p03 is cheapest at p03: 7/9 → 9/9, gap 0.00% (verifier's script verification_scratch/F3_recheck/f3_23.py). Same at p01 and p06. **H2 at p03:** 3,986.7 → 3,984.9 $/AF. LAKE_MEAD goes by pipe, no hub tunnel (0 km), seismic 24.9 km. **D5 at p03:** 4,171.2 $/AF. |

Effect on the ranking (hub_ranking.csv; score, then $/AF at 0.01/0.03/0.06 $/kWh, then net TWh/yr):

| rank | scenario | score | $/AF p01 | p03 | p06 | net TWh/yr |
|---|---|---|---|---|---|---|
| 1 | B2 | 0.642 | 3,134 | 3,355 | 3,653 | 51.51 |
| 2 | H2 | 0.637 | 3,689 | 3,985 | 4,415 | 70.98 |
| 3 | D4 | 0.609 | 3,731 | 4,064 | 4,518 | 81.79 |
| 4 | H1 | 0.507 | 4,019 | 4,392 | 4,941 | 91.45 |
| 5 | D5 | 0.486 | 3,834 | 4,171 | 4,654 | 82.66 |
| 6 | B1 | 0.448 | 4,034 | 4,365 | 4,842 | 79.64 |
| 7 | D1 | 0.379 | 4,033 | 4,410 | 4,958 | 91.22 |
| 8 | D2 | 0.370 | 4,244 | 4,647 | 5,234 | 97.17 |
| 9 | D3 | 0.342 | 4,308 | 4,713 | 5,306 | 99.40 |

**Ranking changes:**
- B2 (no hub) and H2 swap ranks 1 and 2. Before: H2 0.643, B2 0.641. After: B2 0.642, H2 0.637.
  - The p03 H2 design now routes LAKE_MEAD by pipe, not by river through the hub tunnel.
  - Net energy rises 69.97 → 70.98 TWh/yr. Capex falls 273.58 → 272.97 B$.
  - The two scores are within 0.005, which is a near tie.
- H1 and D5 swap ranks 4 and 5. The new hub→dest alignments lower H1 net energy from 94.29 to 91.45 TWh/yr.
