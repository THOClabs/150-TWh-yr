# F3-07 recheck, round 2 (Agent F, lens F3_demand_salinity_units_cost)

**Status: PASS**

Check: lake_scenarios avg_depth_ft <= max_depth_ft, with max_depth_ft = WSE minus the floor of the modelled (merged) body under the >=1 sq mi pit rule (tolerance 10 ft).

Method (independent): scipy.ndimage.label connected component of dem_region_270m.tif (ft) <= wse_ft that contains the seed low point. Robust floor = n1-th lowest cell, n1 = ceil(1 sq mi / 270 m cell) = 36. Also a 7x7 median-filter floor as a second estimator. Script: verification_scratch/F3_recheck2/f3_07_r2.py.

| row | raw-min depth ft | n1 floor depth ft (expected) | csv max_depth_ft | diff ft |
|---|---|---|---|---|
| gsl_desert 500/1000/2000 | 453.8 | 146.4 | 146.4 | 0.0 |
| gsl_desert 5000 | 609.3 | 174.9 | 174.9 | 0.0 |
| sevier 1000/2000 | 624.9 | 459.8 | 459.8 | 0.0 |
| sevier 5000 | 820.8 | 529.8 | 529.8 | 0.0 |
| carson 5000 | 619.9 | 440.6 | 440.6 | 0.0 |

- Worst |expected - csv| over 12 rows: 0.05 ft (tolerance 10 ft).
- Area, avg depth recomputed: match csv in 12/12 rows to 0.1 ft / 1 sq mi.
- avg_depth_ft <= max_depth_ft holds in 12/12 rows.
- GSL merged floor is now 4,078 ft (5000 sq mi row: 4,066 ft) NAVD88, consistent with the ~4,175 ft base of the USGS GSL table, versus 3,770 ft before.
- min_ground_ft is used only at src/demand.py:488 (max_depth_ft). Not used downstream.
- Residual (not a FAIL): standalone rows use the basin_lake bed (the first 1-ft water level whose flooded area is >= 1 sq mi). Non-standalone rows use the 36th-lowest ground cell. Both rules use the same 1 sq mi threshold but are not identical. On standalone rows the ground-cell rule would give depths 13 ft greater (carson 500/1000/2000: 33.0/74.1/294.1 vs csv 20.0/61.0/281.0) and 5 ft greater (sevier 500: 64.2 vs 59.0). This 5-13 ft gap is a definitional difference, not an error. Both definitions are pit-filtered. The fixes.md wording "same pit rule" is therefore approximate.
- pytest: 106 passed (verification_scratch/F3_recheck2/pytest.log).
