# Shared interfaces (Phase 0 contract)

All agents code against these. Change a signature only with a note in `NOTES.md` and the commit message.

## Conventions
- Analysis CRS **EPSG:5070** (metres). Map/exchange CRS **EPSG:4326** (lon, lat).
- Internal hydraulics in **US customary** at the API boundary: ft, cfs, in, mi, MAF/yr, kWh/AF. Convert with constants in `src/config.py` (`FT, MI, AF_M3, CFS_M3S, SQMI_M2, CFS_PER_MAFYR`). Never hard-code conversions elsewhere.
- Elevations are **ft NAVD88**. Distances along routes are **chainage in miles**.
- Every parameter comes from `params.yaml` via `load_params()` / `val()`.

## Files (exchange formats)
| File | Producer | Schema |
|---|---|---|
| `data/SOURCES.md` | A | URL, date accessed, resolution, notes per dataset |
| `data/raw/dem/*.tif` | A | 3DEP GeoTIFF, native CRS, float32 metres |
| `data/processed/dem_region_90m.tif` | A | regional DEM in EPSG:5070, 90 m, elevation **metres** |
| `data/processed/basins_huc2.geojson`, `huc4.geojson` | A | WBD polygons, EPSG:4326, props `huc2`/`huc4`, `name` |
| `data/processed/divide_colorado_greatbasin.geojson` | A | LineString(s), EPSG:4326 |
| `data/processed/faults.geojson` | A | USGS Qfaults lines, props `name`, `slip_rate`, `age` |
| `data/processed/infrastructure.geojson` | A | points/lines, props `name`, `kind` |
| `data/processed/lakes.csv` | A/D | `lake, elev_ft, area_acres, volume_af, source` stage curves |
| `data/processed/evaporation.csv` | A/D | `site, lon, lat, gross_evap_ft_yr, precip_ft_yr, net_ft_yr, source` |
| `data/processed/sources.csv` | A/C | ocean intakes: `id, name, lon, lat, coast, dist_to_200m_depth_km, note` |
| `data/processed/destinations.csv` | D | `id, name, lon, lat, elev_ft, maf_yr, kind, basin, served_by (hub|coastal|either), source` |
| `data/processed/candidates.geojson` | B | Points EPSG:4326: `id, name, kind (named|discovered|baseline), lon, lat, spill_elev_ft, dam_height_ft, crest_elev_ft, storage_maf, area_acres, storage_gwh, basins_reached, tunnel_km_est, notes` |
| (fix round 1) candidates fields | B | `dam_height_ft` = STRUCTURAL height = crest − lowest ground on the dam axis (≤ hub.max_dam_height_ft for new dams); `spill_elev_ft` = that foundation; `nominal_height_ft` = crest − ground at the dam point; `storage_gwh` = ideal energy of the ACTIVE pool only (MOL → full level, each layer at its own head); `active_storage_maf`; `tailwater_ft` (river just below the dam, used for river-outlet turbine head) |
| `data/processed/candidates/<id>_curve.csv` | B | `dam_height_ft, crest_elev_ft, area_acres, volume_maf, storage_gwh` |
| `data/processed/routes/<from>__<to>.csv` | C | `chainage_mi, lon, lat, ground_ft, tunnel (0/1)` profile along least-cost path (fix round 1: path refined on `dem_region_270m_valleymin.tif`; ground = 3DEP 90 m, cross-track min ±270 m, max over each 0.5 mi bin) |
| `data/processed/routes_summary.csv` | C | `from, to, length_mi, tunnel_mi, max_ground_ft, start_ft, end_ft, static_lift_ft, friction_ft, n_stations, pump_kwh_per_af, turbine_kwh_per_af, d_in, n_pipes, capex_usd` |
| `outputs/hub_ranking.csv` | E | one row per scenario, columns = scoring criteria + score + rank |

## Python API
```python
# src/hydraulics.py
friction_factor(re: float, rel_rough: float) -> float                           # Swamee–Jain
velocity_fps(q_cfs: float, d_in: float, n_pipes: int = 1) -> float
headloss_ft_per_mi(q_cfs: float, d_in: float, n_pipes: int = 1, rough_mm=None, temp_c=None) -> float
pump_kwh_per_af(lift_ft: float, eff: float | None = None) -> float
turbine_kwh_per_af(drop_ft: float, eff: float | None = None) -> float
place_stations(chainage_mi, ground_ft, q_cfs, d_in, n_pipes, start_head_ft, end_head_ft=None, caps=None) -> dict
    # returns {'stations': [{'chainage_mi','lift_ft'}], 'turbines': [{'chainage_mi','drop_ft'}],
    #          'hgl_ft': np.ndarray, 'total_lift_ft', 'total_turbine_drop_ft', 'friction_ft',
    #          'pump_kwh_per_af', 'turbine_kwh_per_af', 'max_pressure_head_ft', 'feasible': bool}
size_conduit(chainage_mi, ground_ft, q_cfs, power_usd_kwh, ...) -> dict     # optimize d_in, n_pipes vs energy price; canal option
surge_check(...) -> dict                                                    # Joukowsky upsurge vs pressure cap

# src/terrain.py
fetch_dem(bbox_lonlat, res_m, out_path) -> Path
sample_elev_ft(lon, lat) -> float | np.ndarray       # from local DEM
reservoir_curve(dem_path, dam_lonlat, spill_elev_ft, heights_ft) -> pd.DataFrame
find_saddles(dem_path, divide_geom, ...) -> gpd.GeoDataFrame

# src/routing.py
cost_surface(dem_path, ...) -> (np.ndarray, transform)
least_cost_route(start_lonlat, end_lonlat, dem_path, ...) -> pd.DataFrame   # route CSV schema above
route_all(sources, hubs, destinations) -> pd.DataFrame                    # routes_summary schema

# src/demand.py
load_destinations() -> pd.DataFrame
lake_steady_inflow_maf(area_sqmi, net_evap_ft) -> float
lake_fill_maf(area_sqmi, avg_depth_ft) -> float
salinity_trajectory(area_sqmi, depth_ft, inflow_maf, inflow_tds_mg_l, years, ...) -> pd.DataFrame
years_to_double(...) -> float

# src/energy_cost.py
annuity_factor(rate, years) -> float
scenario_energy(scenario: dict) -> dict      # desal/pump/turbine kWh, net GW, TWh/yr
scenario_capex(scenario: dict) -> dict       # by component, USD
usd_per_af(scenario: dict, power_usd_kwh) -> float
pumped_storage_gwh(volume_maf, head_ft) -> float   # 1 MAF x 1000 ft ~ 1024 GWh (ideal); also report net-of-eff

# src/scoring.py
score(df: pd.DataFrame, weights: dict) -> pd.DataFrame     # adds normalized cols, score, rank

# src/run_all.py
main(out_dir=None, resize=True, verbose=True, notes_path=None)   # end-to-end: builds H1,H2,B1,B2,D1..D5, writes outputs/ + notes/INTEGRATION_NOTES.md (Phase 2: optional args added)
```

## Scenario definition (dict passed between C/D/E)
```python
{ 'id': 'H1', 'hub': {'lon','lat','elev_ft','storage_maf','dam_height_ft','tunnel_km'} | None,
  'source_id': 'GOC_S', 'source_route': <routes_summary row>,
  'deliveries': [{'dest_id','maf_yr','route': <routes_summary row>, 'gravity': bool}],
  'coastal_deliveries': [{'dest_id','maf_yr'}] }
```
Phase 2 optional extensions (src/energy_cost.py; absent = old behaviour):
- `'source_routes': [{'route': <row>, 'share': f}]` replaces `source_route` (flow split across sources/corridors).
- delivery `'loss_fraction'` (river transit loss; release = maf_yr/(1-loss)); delivery `'direct': True` bypasses the source->hub leg (hybrid).
- hub `'net_evap_ft'` (hub-specific net evap, scaled by lakes.net_evap_ft_per_yr overrides), `'tunnel_q_cfs'` (flow through hub tunnel for bore count).
