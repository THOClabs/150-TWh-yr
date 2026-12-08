# F2 — Terrain & DEM verification (Agent F, independent red team)

Inputs read: `src/`, `tests/`, `params.yaml`, `INTERFACES.md`, `data/SOURCES.md`, `data/processed/*`, `outputs/*`. No `notes/` read.
Independent scripts: `verification_scratch/F2_terrain_dem/` (`a_spot.py`, `b_fill.py`, `b_axis.py`, `b_model_axis.py`, `c_basins.py`, `d_lakes.py`, `e_routes.py`, `e_summit2.py`, `f_seismic.py`).
External checks run 2026-12-08: USGS EPQS (point elevations), USGS WBD MapServer layer 4 (HUC8 point query), ScienceBase item 6467b42fd34ec11ae4a8afb1 (GSL EAV table, downloaded myself), USBR project page id=190 (Soldier Creek Dam).
pytest: `python -m pytest -q -p no:cacheprovider` → 79 passed.

Summary: 19 checks, **14 PASS, 5 FAIL** (F2-08 and F2-10 matter most).

| id | check | status |
|---|---|---|
| F2-01 | DEM vs EPQS, 7 hub dam sites | PASS |
| F2-02 | DEM vs EPQS, 8 destination points | PASS |
| F2-03 | DEM vs EPQS, 4 route high points | PASS |
| F2-04 | DEM vs EPQS, 4 source coast cells | PASS (2 N/A) |
| F2-05 | H1 Strawberry vs USBR | PASS |
| F2-06 | H1 raise curve increment | PASS |
| F2-07 | Independent flood-fill volume (D5, H2, D1, D4) | PASS |
| F2-08 | Reported dam height vs dam section on the model's own axis | **FAIL** |
| F2-09 | Basin membership H1, H2, D1–D4, B1 | PASS |
| F2-10 | D5 basins_reached includes LAKE_POWELL | **FAIL** |
| F2-11 | GSL 4,200 ft NAVD88 ≈ 12.48 MAF vs USGS table | PASS |
| F2-12 | Carson Sink ~1,000 sq mi at ~3,940 ft | PASS |
| F2-13 | Sevier spill ~4,602 ft | PASS |
| F2-14 | Terminal-lake destination elevation/area vs own hypsometry | **FAIL** (minor) |
| F2-15 | GSL destination datum | **FAIL** (minor) |
| F2-16 | Routes do not cross ocean | PASS |
| F2-17 | Route profile ground reproduces the stated method | PASS |
| F2-18 | Route summit ground vs DEM within the stated ±270 m flexibility | **FAIL** |
| F2-19 | Seismic Qfault counts/km reproducible | PASS |

---

### (a) DEM spot checks: 23 points, 20 US vs EPQS (`a_spot.py`, `a_spot.csv`)
Method: nearest cell of `dem_region_90m.tif` / `dem_region_270m.tif` (EPSG:5070, m→ft with config FT) vs EPQS (ft). Tolerance = max(30 ft, 0.5 × the 5×5-cell relief at 90 m), i.e. half the local relief across ±180 m for steep cells.

**F2-01 PASS — hub dam sites.** Δ = DEM90 − EPQS (ft): H1 +11.3 (relief 454 ft), H2 +2.3, D1 −9.3, D2 −4.3, D3 −1.3, D4 −3.4, D5 +1.2. All |Δ| ≤ 11.3 ft, so within the flat-terrain 30 ft tolerance. At 270 m, |Δ| goes up to 127 ft (H1, relief 370 ft) and −100 ft (D4, relief 1,284 ft). That is expected at 270 m, and all hub site work uses the 90 m DEM.

**F2-02 PASS — destinations.** Δ90 (ft): CAP_PHOENIX +0.7, NM_GW +0.3, NV_GW +0.1, UT_GW −0.4, GREAT_SALT_LAKE 0.0, NEVADA_LAKE_CARSON +0.1, NEVADA_LAKE_SEVIER +0.1. LAKE_MEAD point is +37.2 ft, against a relief of 591 ft (tolerance 296 ft); the model uses the operating pool of 1,150 ft, not the DEM. The destinations.csv DEM-sampled elevations are also within 13 ft of EPQS: 1,104 vs 1,090.5; 4,951 vs 4,953.2; 5,874 vs 5,862.1; 5,211 vs 5,205.4.

**F2-03 PASS — route high points** (located at the CSV max ground). DEM90 − EPQS: SC_CARLSBAD__H1 −3.6 ft, SC_HUNTINGTON__H2 −6.1, H1__LAKE_MEAD +55.1 (relief 225 ft, tolerance 113), D2__GREAT_SALT_LAKE −0.7. The DEM is fine here. The route CSV ground_ft at these points is 78 to 132 ft below EPQS; see F2-18.

**F2-04 PASS (with N/A) — source coast cells.**
- SC_CARLSBAD: DEM90 19.1 vs EPQS 19.4 ft (Δ −0.3).
- SC_OXNARD: N/A. EPQS returns 0.0 (water) and the DEM gives −60.9 ft bathymetry, so the intake point is about 1.4 km offshore. That is consistent with an intake.
- BC_ROSARITO and GC_GUAYMAS: N/A (Mexico). Rosarito has 90 m = 270 m = −18.4 ft (the 90 m DEM was filled from the 270 m DEM, as SOURCES.md says). Guaymas is outside the 90 m box; the 270 m DEM gives 20.7 ft.

### (b) Reservoir volumes
**F2-05 PASS — H1 vs USBR (project page id=190).**
- Volume: 1.1065 MAF at 7,602.4 ft. The model matches USBR exactly, but **only by construction**: `build_named_H1` injects `existing_maf=1.1065`. The DEM has no bathymetry, so this is not an independent DEM check.
- Base: model 7,357.9 ft vs USBR "streambed at dam axis" 7,361.0 ft (Δ −3.1 ft).
- Height: model dam_height 244.5 ft vs USBR hydraulic height 242.0 ft (Δ +2.5 ft). USBR structural height is 272 ft.
- Dam point: (−111.0277, 40.1352) vs USBR (−111.02629, 40.13580), about 135 m apart.

**F2-06 PASS — H1 +20 ft raise.**
- H1_curve.csv volume at 7,622.4 ft is 1.4531 MAF.
- My trapezoid estimate: 1.1065 + (16,237 + 18,578)/2 ac × 20 ft = 1.4547 MAF (Δ 0.1 %).
- The 30 m curve gives 1.4532.

**F2-07 PASS — independent flood fill** (`b_fill.py`). My method: my own 5°-step minimal dam axis, an 8-connected barrier, a 4-connected `ndi.label` of z < crest, and the closed component as the pool. 90 m DEM, base = `spill_elev_ft`. Tolerance 10 %.

| site | H ft | model MAF | mine MAF | Δ | model ac | mine ac |
|---|---|---|---|---|---|---|
| D5 | 50 | 0.1953 | 0.1830 | −6.3 % | 4,698 | 4,544 |
| D5 | 150 | 1.2069 | 1.2068 | 0.0 % | 15,614 | 15,614 |
| H2 | 200 | 1.2333 | 1.2328 | 0.0 % | 10,218 | 10,216 |
| H2 | 300 | 2.5871 | 2.5863 | 0.0 % | 16,167 | 16,157 |
| D1 | 300 | 1.922 | 1.9214 | 0.0 % | 11,675 | 11,673 |
| D4 | 250 | 1.075 | 1.0746 | 0.0 % | 3,417 | 3,417 |

**F2-08 FAIL — dam heights understated; the max_dam_height constraint is violated.**
`dam_height_ft` is defined as crest − DEM at the dam point (`spill_elev_ft`). The dam axis the model itself chooses (`cross_valley_axis`, which `impound` uses for the pool and the fill) crosses ground far below that point. Max embankment section = crest − min ground on the axis, from the model's own axis profile (`b_model_axis.py`) and confirmed with my own axis (`b_axis.py`):

| site | reported H ft | min ground on axis ft | true max section ft | axis length ft | pool floor below "base" |
|---|---|---|---|---|---|
| H2 | 300 | 6,973 | **432** | 19,341 | my fill floor 6,976 ft = 129 ft |
| D2 | 300 | 7,127 | **464** | 18,602 | 164 ft |
| D3 | 300 | 6,871 | **335** | 25,689 | 39 ft |
| D4 | 250 | 7,145 | **740** | 3,839 | 484 ft |
| D5 | 150 | 7,422 | 198 | 20,374 | 48 ft |
| D1 | 300 | 7,610 | 300 | 1,772 | 4 ft (ok) |

- Four of the six new-dam hubs (H2, D2, D3, D4) exceed `hub.max_dam_height_ft` = 300 ft.
- The D4 dam point sits on a valley side about 490 ft above the 7,145 ft valley floor. Its axis profile runs 7,986 → 7,145 → 7,984 ft, so a 740 ft dam is taller than Glen Canyon's 710 ft.
- Volumes and fill (Myd3) integrate the true profile, so they are internally consistent with the taller dams. Only the reported height and the constraint are wrong.
- Propagation: `candidates*.dam_height_ft` → `run_all.hub_dict` → `outputs/hub_ranking.csv` max_new_dam_height_ft (H2 300, D5 150, …) → scoring criterion `max_dam_height_ft` (weight 0.05). The height also feeds the discovery `prescore`.
- Root cause: `src/terrain.py` `evaluate_site` and `reservoir_curve` take base = DEM at the dam point and never check min(axis profile).

### (c) Basin membership (`c_basins.py`: local WBD HUC2/HUC4, plus a live WBD HUC8 query)
**F2-09 PASS.** Each line gives the dam's HUC4/HUC8 → the tunnel exit's HUC4/HUC8, then the drainage path.
- H1: 1406 / 14060004 Strawberry → 1602 / 16020202 Spanish Fork. Strawberry → Duchesne → Green → Powell → Mead; Spanish Fork → Utah Lake → Jordan → GSL. Claim GSL;MEAD;POWELL;UTAH_LAKE is correct.
- H2: 1603 / 16030001 Upper Sevier → 1501 / 15010008 Upper Virgin. Claim MEAD;SEVIER is correct. Not POWELL, which is also correct, since Kanab and Virgin enter below Glen Canyon.
- D1: 14060007 Price → 16020202 Spanish Fork. Correct.
- D2: 14040107 Blacks Fork (includes Hams Fork) → 1601 / 16010101 Upper Bear. Hams Fork → Blacks Fork → Green; Bear → GSL. Claim GSL;MEAD;POWELL is correct.
- D3: 14040108 Muddy (WY) → 16010101 Upper Bear ("pool spans divide"). Correct.
- D4: 14060003 Duchesne → 16020203 Provo. Provo → Utah Lake → GSL. Correct.
- B1: 14070006 Lower Lake Powell; MEAD by river. Correct.

**F2-10 FAIL — D5 claims LAKE_POWELL by river; physically impossible.**
- The D5 tunnel exit (−112.0524, 37.7316) is in HUC8 **14070007 Paria**.
- The Paria joins the Colorado at Lees Ferry, about 15 mi **below** Glen Canyon Dam, so water released there cannot reach Lake Powell by gravity. LAKE_MEAD by river remains valid.
- Root cause: `src/terrain.py` DESTS gives LAKE_POWELL every HUC4 1401–1408, but 1407 contains the Paria, which drains below the dam.
- Effects:
  - `basins_reached` and `to_LAKE_POWELL` = "river (tunnel exit)" in candidates_summary.csv are wrong.
  - routes_summary.csv row `D5,LAKE_POWELL,…,river,True` is an infeasible gravity option. It was not selected at any price (pipe chosen at p01, p03, p06 in outputs/scenarios/D5.json), so the energy and cost results are unaffected.
  - D5's discovery `prescore` uses n_basins = 3 instead of 2.
- D5 is the top-ranked hub.

### (d) Lake hypsometry
**F2-11 PASS — GSL.**
- I downloaded `Great_Salt_Lake_2023_ElevAreaVolume_total.csv` from ScienceBase myself. It is byte-identical to `data/raw/gsl/total.csv`.
- At 4,200.00 ft NAVD88 (4,196.52 NGVD29) the table gives 12,480,879.57 AF and 827,634.41 ac. lakes.csv gives 12,480,880 AF (= 12.48 MAF).
- All 81 lakes.csv GSL-total rows are within 0.5 AF / 0.5 ac of the table.
- The datum offset of 3.48 ft is confirmed (table columns).
- D18 check: south arm at 4,198 NGVD29 (4,201.48 NAVD88) = 761.76 sq mi and 8,500,570 AF; SOURCES.md says 761.8 sq mi and 8.50 MAF. PASS.

**F2-12 PASS — Carson Sink** (`d_lakes.py`; my own 90 m connected-component fill from the playa low point at 3,872.1 ft).

| level ft | area sq mi | volume MAF |
|---|---|---|
| 3,930 | 995 | 24.2 |
| 3,935 | 1,034 | 27.5 |
| 3,940 | 1,076 | 30.9 |

- Model (lake_scenarios.csv, 270 m): 1,001 sq mi at 3,940 ft, 25.67 MAF. Model lakes.csv (90 m): 1,022 sq mi at 3,933.3 ft, 26.4 MAF.
- The claim "~1,000 sq mi at ~3,940 ft" holds to within 10 ft of water surface (tolerance ±10 ft at 270 m on a playa).
- At equal area, volume differs by −6 % (24.2 vs 25.67 MAF); tolerance 10 %.

**F2-13 PASS — Sevier spill.**
- Method: bisection on level until the Sevier playa component merges with the GSL-desert point (−113.55, 40.8); 90 m DEM.
- Spill: mine 4,596.0–4,596.3 ft vs model 4,602 ft (Δ −6 ft).
- Max standalone lake: 802 sq mi and 18.6 MAF (mine) vs 803 sq mi and 17.9 MAF (model, +4 %).

**F2-14 FAIL (minor) — terminal-lake destinations conflict with the project's own hypsometry.**
- destinations.csv NEVADA_LAKE_CARSON: elev_ft 3,870 is the playa bed, but maf_yr 5.325 is computed for 2,000 sq mi. lake_scenarios.csv puts that lake's water surface at 4,160 ft, which is **290 ft** higher.
- The integration "+lake" variant (1,000 sq mi, water surface 3,940 ft) still ends its routes at 3,870 ft (routes_summary end_ft for */NEVADA_LAKE_CARSON). That credits 70 ft too much turbine drop, or 70 ft too little lift for B1 (static lift 170 ft instead of about 240 ft).
- The sensitivity runs at 2,000 and 5,000 sq mi reuse the same 3,870 ft end (wrong by 290 ft; the 5,000 sq mi lake is not standalone).
- NEVADA_LAKE_SEVIER: maf_yr 4.864 is for 2,000 sq mi, but the maximum standalone Sevier lake is 803 sq mi (it spills at about 4,600 ft). This row is not used in the ranking.

**F2-15 FAIL (minor) — datum.**
- destinations.csv GREAT_SALT_LAKE elev_ft = 4,198 is labelled NGVD29. INTERFACES.md requires ft NAVD88, so the value should be 4,201.48 (USGS table offset 3.48 ft).
- `terrain.DESTS` uses 4,200 for the same lake.
- Head error is about 3.5 ft, so the impact is negligible, but the datum is mixed in a contract field.

### (e) Routes
**F2-16 PASS — no ocean crossings** (`e_routes.py`).
- Ocean is defined as 270 m cells with elevation < 0 that connect to the raster edge.
- All 258 route CSVs have zero vertices in ocean farther than 10 km from an endpoint. The furthest ocean vertex is 8.61 km from an endpoint, inside `routing.intake_radius_km` = 10 km. No vertex falls on nodata.

**F2-17 PASS — profiles reproduce the stated method.**
- Sample: 20 random points (seed 42) on SC_CARLSBAD__H1, BC_ROSARITO__D5, H2__LAKE_MEAD and GC_GUAYMAS__H2.
- Method: my own 3×3 minimum filter of the 270 m DEM, sampled bilinearly. |csv − mine| ≤ 0.1 ft at all 20 points.
- Against the raw 270 m DEM the CSV is lower by 0.1 to 117 ft; that is the intended min filter.

**F2-18 FAIL — route summits are understated by 80–317 ft.**
- params says `profile_min_filter_cells` = 3 represents "alignment flexibility ±270 m". A 2-D 3×3 minimum also picks cells *down-slope on either side* of a ridge, so the profile can pass "over" a ridge lower than any alignment within ±270 m can.
- Test (`e_summit2.py`): the minimax crossing elevation inside a ±1-cell (±270 m) corridor around each route, with tunnel reaches made passable, compared with the CSV max non-tunnel ground:

| route | csv max ft | achievable min crossing ft | understatement ft |
|---|---|---|---|
| SC_OXNARD__D5 | 7,700 | 8,016 | **317** |
| BC_ROSARITO__D5 | 7,700 | 8,016 | **316** |
| SC_OXNARD__D4 | 8,159 | 8,366 | 207 |
| SC_OXNARD__D1 | 8,990 | 9,140 | 150 |
| SC_OXNARD__D3 | 7,485 | 7,615 | 130 |
| D2__GREAT_SALT_LAKE | 7,915 | 8,024 | 110 |
| SC_CARLSBAD__H1 | 8,189 | 8,297 | 108 |
| SC_OXNARD__H1 / H1__LAKE_MEAD | 8,190 | 8,297 | 107 |
| SC_OXNARD__H2 | 7,475 | 7,560 | 85 |
| SC_CARLSBAD__D2 | 7,488 | 7,572 | 84 |
| SC_HUNTINGTON__H2 | 7,480 | 7,560 | 80 |

- The understatement appears on 12 of 12 routes tested. EPQS confirms it at two summits: SC_CARLSBAD__H1 EPQS 8,267 vs CSV 8,189 ft, and SC_HUNTINGTON__H2 EPQS 7,612 vs CSV 7,480 ft.
- Where the summit is above the hub level, the HGL must clear it. Pump energy on source→hub legs is therefore understated by about 0.5–2 %; for SC→D5, 317 ft × 1.0236 / 0.82 ≈ 396 kWh/AF against about 17,300 kWh/AF pumping, about 2.3 %.
- The bias is largest for D5, the top-ranked hub.
- Fix options: a 1-D along-ridge min (the saddle), or a k = 1 profile with explicit saddle search.

### (f) Seismic
**F2-19 PASS** (`f_seismic.py`). Method: my own distance-based count, distance ≤ 10 km, in EPSG:5070 from faults.geojson (2,230 features).
- Dam-point counts match candidates_summary for all 8 sites: H1 2, H2 1, B1 0, D1 4, D2 0, D3 0, D4 0, D5 1.
- Dam point plus tunnel line matches the hub_ranking qfault_count for all 8 sites (D2 1).
- km within the buffer: mine vs model, within 0.4 %. H1 27.45 vs 27.45, H2 34.80 vs 34.78, D1 86.68 vs 86.60, D2 17.02 vs 16.96, D5 2.16 vs 2.16.
- Caveat already documented in SOURCES.md: there are no Mexican faults in the dataset.

## Recheck round 1
- F2-15 PASS (recheck round 1): GSL destination datum. Expected 4,198 ft NGVD29 + 3.48 ft (south_arm.csv NAVD88-NGVD29, recomputed 3.480) = 4,201.48 ft NAVD88; got destinations.csv 4,201.48 (diff 0.00 ft), terrain.DESTS 4,201.5 (diff 0.02 ft, within 0.1 ft tol). gsl_stage still indexed in NGVD29 (consistent with its arg). Script: verification_scratch/F2_terrain_dem/recheck_f2_15.py. pytest 100 passed.
