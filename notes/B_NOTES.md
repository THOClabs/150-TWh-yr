# Agent B — terrain and hub-site discovery

Regenerate: `python -m src.terrain` (full discovery on all 312 divide saddles takes ~75 min on 4 cores; `run_all(saddle_ids="cache")` re-ranks the cached run in `data/raw/cache/B_found.pkl`; `refine_named()` redoes the 30 m H1/H2 curves).

## Results (90 m DEM unless noted; volumes MAF; energy GWh ideal, head from water level to Powell 3,700 ft for Colorado-side dams / GSL 4,200 ft for Great Basin-side dams)
| id | site | dam H ft | water lvl ft | MAF | GWh | tunnel km | reached by river | Qfaults ≤10 km |
|---|---|---|---|---|---|---|---|---|
| H1 | Strawberry (existing, no raise) | 244.5 (DEM; USBR 272) | 7,602 | 1.11 | 4,420 | 5.2 | Powell, Mead, GSL, Utah L. | 2 |
| H1 +100 ft raise | Strawberry | 344.5 | 7,702 | 3.36 | 13,778 | — | same | 2 |
| H2 | Upper Sevier R. near Hatch (−112.450, 37.599), 20 km N of LVJ | 300 | 7,405 | 2.59 | 8,488 | 6.9 (to E Fk Virgin side) | Sevier L., Mead | 1 |
| B1 | Lake Powell | 710 | 3,700 | 25.16 | 63,869 (head to Mead) | — | Mead | 0 |
| D1 | Scofield area, Price R. head (−111.120, 39.787) | 300 | 7,910 | 1.92 | 8,282 | 2.6 | Powell, Mead, GSL, Utah L. | 4 |
| D2 | Hams Fork / Viva Naughton, WY (−110.671, 41.934) | 300 | 7,591 | 6.45 | 25,704 | 2.3 | Powell, Mead, GSL (Bear R.) | 0 |
| D3 | Hams Fork lower, WY (−110.571, 41.770) | 300 | 7,181 | 2.64 | 9,417 | 0 (pool spans divide) | Powell, Mead, GSL | 0 |
| D4 | Upper Duchesne (−110.841, 40.501) | 250 | 7,885 | 1.08 | 4,604 | 17.1 | Powell, Mead, GSL, Utah L. | 0 |
| D5 | E Fk Sevier / Paria head (−112.040, 37.788) | 150 | 7,620 | 1.21 | 4,225 | 2.3 | Sevier L., Powell, Mead | 1 |
- Net-of-turbine (×0.85) energy in `storage_gwh_net`. 1 MAF × 1,000 ft = 1,023.6 GWh ideal (params physics.kwh_per_af_ft_ideal).
- Dam fill (Myd3): H2 84, D1 7.6, D2 116, D3 116 (+26 dikes), D4 99, D5 45. H2/D2/D3/D4 are Tarbela-class embankments (wide valleys).
- 30 m 3DEP check: H1 volumes match 90 m within 0.3% up to +100 ft raise; H2 within 0.5%. At +150 ft raise H1 30 m finds a 3rd saddle leak (3.77 vs 4.10 MAF).
- Carson Sink, Humboldt Sink are below MOL for every hub but are always "pipeline (cross sub-basin divide)": no hub drains to them by river.
- Strawberry-raise via a new dam further up (saddle S271, 4.25 MAF at 7,900 ft) was found but excluded from D list (within 25 km of H1); see discovered_all.csv.

## Method / assumptions
- DEM: dem_region_90m.tif (3DEP, A). 30 m 3DEP only for H1/H2 (`*_curve_30m.csv`).
- Dam axis: shortest straight line through dam cell whose both ends reach crest ground (36 directions, max 8 km).
- Pool: 4-connected cells < level from an upstream seed, dam line as barrier. Leak level by bisection on level with edge-escape test (exact priority-flood available, test cross-checked).
- Leaks: up to 3 saddle dikes (2 in discovery), each ≤150 ft; else level capped at leak elevation (reported leak_elev_ft/lon/lat).
- Fill: crest 40 ft, 2.5H:1V US + 2H:1V DS, integrated on DEM ground along axis; includes any existing embankment in the DEM, so for H1 it is the incremental fill.
- Existing lakes: DEM has water surface not bathymetry. H1 adds USBR 1,106,500 AF below 7,602.4 ft. Discovered pools with a flat patch ≥200 ac are flagged "EXISTING LAKE SURFACE" (D1 Scofield, D2 Viva Naughton); their volume below that surface is excluded (conservative).
- Saddles: divide line sampled every 90 m; crest = max in 5×5 cells; scipy find_peaks on −z, prominence ≥200 ft, wlen 40 km, 5,000–10,500 ft, inside hub bbox → 312 saddles (`saddles_colorado_greatbasin.csv`). Great Basin/California and other divides reported only (`saddles_other_divides.csv`, 315).
- Site search: D8 streams (pyflwdir) with 3–1,500 km² upstream area within 10 km of each saddle (20 km for H2 around LVJ), one per 1 km block; heights 50–300 ft; keep designs ≥1 MAF, no edge leak, fill ≤150 Myd3; design height = best pre-score among those heights.
- Pre-score in [0,1]: 0.25 elevation (4,500→8,000 ft, mild penalty above) + 0.25 river-reachable targets/4 + 0.15 tunnel 1/(1+km/10) + 0.15 dam (height + fill 1/(1+Myd3/30)) + 0.10 Qfaults 1/(1+n/3) + 0.10 log10 storage. Agent-B assumption; Agent E does the real scoring.
- MOL = level leaving 20% of full volume (H1: USBR inactive pool 7,525 ft; B1: min power pool 3,490 ft).
- Tunnel = straight distance from pool at MOL to the nearest cell across the Colorado/Great Basin HUC2 boundary with ground ≤ MOL − 50 ft (35 km window). Tunnel exit counts as an outlet if ≤30 km.
- Gravity reach = HUC4 river topology: 14xx → Powell + Mead; 1501/1502 → Mead; 1601/1602 → GSL; Utah Lake = 1602 inside a lon/lat box (Provo/Spanish Fork); 1603 → Sevier L.; 1604 → Humboldt; 1605 → Carson. Dest must be below MOL. Others below MOL = "pipeline (cross sub-basin divide)" for Agent C to route.
- Destination elevations used: Powell 3,700, Mead 1,220, GSL 4,200, Utah L. 4,489, Sevier L. 4,520, Carson 3,870, Humboldt 3,900 ft (task brief; D's destinations.csv uses operating levels).

## Data gaps / caveats
- Task coord for Soldier Creek Dam (40.18N, −111.13W) is mid-reservoir; DEM puts the dam outflow at −111.028, 40.135. Infrastructure point (−111.052, 40.155) is also ~2.5 km off.
- H1 dam height 244.5 ft is DEM water depth at the 90 m streambed (USBR structural height 272 ft, crest 7,612 ft).
- H2: no site ≥1 MAF right at Long Valley Junction (7,328 ft DEM); best is the upper Sevier valley near Hatch, 300 ft dam, 5.8 km axis, 84 Myd3. The E Fk Virgin side site (250 ft, 1.4 MAF) was dropped because its axis was >8 km.
- Utah Lake reach uses a crude box, not HUC8. Sevier rule ignores the closed Escalante Desert inside HUC4 1603.
- Scores ignore geology (rock quality, karst, salt) — not in the data. Dam axis is straight; real dams curve.
- skimage reconstruction emits a NumPy 2.5 DeprecationWarning (harmless).

## Open questions
- Should hub storage count only active storage (crest→MOL)? Currently full pool × head to reference (as specified).
- Is a ≥1 MAF hub requirement right? It drives the 300 ft dams in broad valleys; 0.5 MAF would open many cheaper sites.

## Proposed params.yaml changes
```yaml
hub:
  dam_crest_width_ft: {value: 40, units: "ft", source: "task brief (Agent B)"}
  dam_us_slope_h_per_v: {value: 2.5, units: "H:V", source: "task brief"}
  dam_ds_slope_h_per_v: {value: 2.0, units: "H:V", source: "task brief"}
  min_storage_maf: {value: 1.0, units: "MAF", source: "task brief"}
  mol_fraction_remaining: {value: 0.20, units: "-", source: "assumption: dead+inactive pool"}
  tunnel_cover_ft: {value: 50, units: "ft", source: "task brief (tunnel exit at ground <= pool - 50 ft)"}
  max_dikes: {value: 3, units: "-", source: "assumption"}
  max_dike_height_ft: {value: 150, units: "ft", source: "assumption"}
  max_dam_axis_km: {value: 8.0, units: "km", source: "assumption"}
  max_dam_fill_myd3: {value: 150, units: "Myd3", source: "assumption; Tarbela ~160 Myd3 is the largest embankment built"}
  max_tunnel_km: {value: 30, units: "km", source: "assumption"}
  search_radius_km: {value: 10, units: "km", source: "task brief (~10 km of divide)"}
  named_exclusion_km: {value: 25, units: "km", source: "assumption: D sites must be distinct from H1/H2"}
  head_ref_colorado_ft: {value: 3700, units: "ft", source: "Lake Powell full pool"}
  head_ref_greatbasin_ft: {value: 4200, units: "ft", source: "Great Salt Lake"}
```
