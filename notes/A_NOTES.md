# Agent A — data acquisition notes

Regenerate: `python -m src.data_fetch all` (or steps: dem270 dem90 basins faults infra sources lakes evap). Cached in data/raw/.

## Assumptions
- dem_region_270m: AWS Terrarium z9 (US land = 3DEP-derived, MX land = SRTM, ocean = ETOPO1/GEBCO-class); bilinear to EPSG:5070 270 m; grid = Albers rectangle enclosing search bbox (corners beyond bbox are filled, not nodata).
- Vertical datum mixed: NAVD88 (US 3DEP) vs EGM96 (global); differences < ~1 m, ignored.
- dem_region_90m: 3DEP ImageServer resampled server-side to 90 m (bilinear), 2000-px tiles; ocean/MX cells filled from 270 m DEM.
- 270 m DEM vs EPQS spot check: Strawberry 7,807 vs 7,815 ft; W NV 5,147 vs 5,141; Glen Canyon gorge 3,730 vs 3,582 (smoothing in narrow canyons).
- Divides = boundary of HUC2 A lying within 0.003° (~300 m) of HUC2 B (tolerates independent simplification); Colorado–Great Basin divide ≈ 2,800 km.
- Faults: whole search bbox (US only), not only hub box, so routes across CA are covered; dissolved by name/section/age/slip_rate.
- Intakes: Gulf rule — exclude Gulf sites north of 29.5° N (Puerto Peñasco 31.3° N, Puerto Libertad 29.9° N dropped). Topolobampo (25.6° N) added as a southern Gulf option.
- dist_to_200m_depth_km = straight-line (EDT) to nearest DEM cell < −200 m; nearshore_slope = 200 m / that distance (m/m). Extra column dist_to_50m_depth_km.
- GSL stage curves: USGS 2023 EAV tables, NAVD88, 0.5 ft steps 4,175–4,215 ft. Gage stage and Utah's 4,198 ft target are NGVD29; NAVD88 = NGVD29 + 3.48 ft at GSL.
- GSL current (2026-12-06, provisional): south arm 4,190.5 ft NGVD29 (4,193.98 NAVD88), north arm 4,190.1 ft NGVD29 → data/processed/gsl_status.csv (extra file).
- GSL salinity: south ~140 g/L (12.5 wt% × ~1.10 kg/L; our conversion), north ~330 g/L (saturation). APPROX.
- Sevier/Carson/Humboldt curves are DEM hypsometry of the dry playa (flood fill from low point, +0…60 ft); not bathymetry of any former lake.
- Infrastructure is hand-digitized; points ±1 km, lines ±5 km — map context only.

## Data gaps
- Lake Powell evaporation: Reclamation ENV-2023-007 PDF download failed (proxy closed connection); used ~1.2 m/yr (3.9 ft) — LOW CONFIDENCE (older Reclamation method implies ~5–6 ft).
- NWS TR-33 maps not digitized; Pyramid, Carson, Humboldt, Sevier, central-NV evaporation and all precip normals are APPROX from prior knowledge.
- No Mexican Quaternary-fault data (USGS Qfaults is US only).
- Bathymetry is ETOPO1-class (~1.8 km), so the coastal 200 m isobath distances are ±several km.
- Mistake: Agent D's "## Agent D sources" section of data/SOURCES.md was overwritten when A wrote the file. A left a placeholder heading that lists D's source keys; D must re-add the entries.

## Open questions
- Is the GSL target 4,198 ft meant as NGVD29 (gage)? Assumed yes (agrees with D).

## Proposed params.yaml changes
```yaml
lakes:
  gsl_datum_offset_navd88_minus_ngvd29_ft: {value: 3.48, units: "ft", source: "USGS GSL EAV tables doi:10.5066/P9DGG75W"}
  gsl_south_arm_salinity_g_l: {value: 140, low: 120, high: 160, units: "g/L", source: "data/processed/gsl_status.csv (APPROX)"}
  gsl_north_arm_salinity_g_l: {value: 330, units: "g/L", source: "saturation; data/processed/gsl_status.csv"}
sources:
  gulf_max_lat_deg: {value: 29.5, units: "deg N", source: "study rule: exclude upper Gulf / Colorado delta influence"}
```
