# F3-07 recheck (round 1), Agent F, independent

**F3-07: lake_scenarios avg_depth <= max_depth. Status: FAIL** (the inequality now holds, but max_depth_ft is still wrong in the rows that were fixed)

- **Inequality.** It now holds in 12/12 rows of data/processed/lake_scenarios.csv. Before the fix it failed in 7 rows. My own scipy.ndimage connected component (DEM <= WSE) on dem_region_270m.tif reproduces dem_area_sqmi, avg_depth_ft and max_depth_ft for all 8 non-standalone rows to within 0.1 ft. So the code does what the fix note says.
- **New error: max_depth_ft is now set by single-cell DEM pits.** `basin_hypsometry` min_ground_ft is the raw minimum over every flooded cell. `basin_lake` sets the seed-basin bed with the rule `area >= 1 sq mi` ("ignores single-cell DEM pits"), but min_ground_ft does not use that rule. Below, "robust" means the same >= 1 sq mi rule applied to the merged body (WSE minus the level of the 36th-lowest cell). Each raw minimum is an isolated cell: in the 7x7-cell window around it, the minimum is far below the median.

| row | csv max_depth (ft) | raw min cell (ft) | 7x7 median (ft) | robust max_depth (ft) | inflation (ft) |
|---|---|---|---|---|---|
| gsl_desert 500/1000/2000 (WSE 4,224) | 453.8 | 3,770 @ (-113.28, 41.19) | 4,215 | 146.4 | +307 |
| gsl_desert 5000 (WSE 4,241) | 609.3 | 3,632 | n/a | 174.9 | +434 |
| sevier 1000/2000 (WSE 4,603) | 624.9 | 3,978 @ (-113.81, 40.73) | 4,216 | 459.8 | +165 |
| sevier 5000 (WSE 4,646) | 820.8 | 3,825 @ (-111.76, 40.29), Utah Lake area | 4,516 | 529.8 | +291 |
| carson 5000 (WSE 4,209) | 619.9 | 3,589 @ (-119.64, 40.19) | 3,822 | 440.6 | +179 |

- **Contradiction with sourced data.** gsl_desert 500-2,000 sq mi implies a floor at 3,770 ft NAVD88, which puts the GSL floor ~390 ft below the low end of the USGS GSL E-A-V table in data/processed/lakes.csv. That table starts at 4,175 ft with 186,057 acres and 422,242 AF already stored, so the real floor is only tens of ft below 4,175.
- **Also inconsistent:** standalone rows still use the pit-filtered bed, so the column mixes two definitions. Carson 500: csv 20.0 ft vs raw-min 41.7 ft. Sevier 500: 59.0 vs 160.3 ft.
- **Impact:** low. The rows are flagged NOT STANDALONE and are not used downstream. But the column is wrong by 165-434 ft (tolerance 10 ft).
- **Fix suggestion:** apply the same >= 1 sq mi pit rule to min_ground_ft, or drop max_depth_ft for non-standalone rows.
- **Script:** verification_scratch/F3_recheck/f3_07.py, f3_07_pits.py.
- **pytest:** 100 passed.
