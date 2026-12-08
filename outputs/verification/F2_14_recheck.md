# F2-14 recheck (fix round 1) - F2_terrain_dem lens

Status: PASS

Independent method: a connected component (4-connectivity) of DEM cells <= L that contains the basin low point. Script: verification_scratch/F2_terrain_dem/recheck_f2_14.py (r2.py for the 90 m DEM). EPSG:5070 is an equal-area projection, so cell area = 270 x 270 m.

| check | expected (independent) | got (outputs) | delta |
|---|---|---|---|
| Carson WSE at 1,000 sq mi (270 m DEM) | 3,940 ft (1,001.3 sq mi, 25.67 MAF) | lake_scenarios wse 3,940, vol 25.67; +lake end_ft 3,940 in all 9 scenarios/*.json | 0 ft |
| Carson WSE at 1,000 sq mi (90 m DEM) | ~3,930 ft (994.6 sq mi at 3,930) | 3,940 | 10 ft (0.2-0.3 % of drop; DEM resolution) |
| Carson max standalone (270 m) | 1,979.7 sq mi at 4,160 ft; 4,161 ft jumps to 4,468 sq mi (merge) | cap 1,980 sq mi, elev 4,160 ft | 0 |
| Carson spill (90 m) | between 4,155 and 4,158 ft | 4,160 | <= 5 ft |
| NEVADA_LAKE_CARSON maf | 1,980 x 640 x 4.16 / 1e6 = 5.271 MAF/yr | 5.271 | 0 |
| routes_summary end_ft */NEVADA_LAKE_CARSON | 4,160 ft | 4,160 (all 20 rows) | 0 |
| Sevier max standalone (270 m) | 803.3 sq mi at 4,602 ft; 4,603 ft gives 4,368 sq mi | 803 sq mi, 4,602 ft, 1.954 MAF/yr (803.3 x 640 x 3.80) | 0 |
| Sevier spill (90 m) | between 4,595 and 4,600 ft (791 sq mi at 4,595) | 4,602 | <= 7 ft |
| +lake flow | 2.662 + 25.67/20 = 3.9455 MAF/yr | 3.9455 | 0 |
| sensitivity plus_lake_area_sqmi | standalone areas only | 500 / 1,000 / 2,000 cases (no 5,000) for 9/9 scenarios | ok |

Residual (nit, not a FAIL): the lake_scenarios carson 2,000 row is labelled area 2,000 sq mi. Its standalone=True, but its DEM area is 1,980 sq mi and steady inflow is 5.325 MAF/yr, at the nominal 2,000 rather than 1,980. The sensitivity "2000sqmi" case therefore carries 18.03 MAF/yr against 17.98 (+0.3 %). The destinations.csv row uses 1,980 correctly.

pytest: 100 passed.
