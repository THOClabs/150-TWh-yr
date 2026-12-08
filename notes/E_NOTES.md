# Agent E — energy, cost, scoring

Code: `src/energy_cost.py`, `src/scoring.py`. Demo: `python -m src.energy_cost`. Tests: `tests/test_energy_cost.py`, `tests/test_scoring.py`.

## Assumptions
- Volumes are in AF/yr of desal product. Flow through the hub = sum(deliveries) + hub net evaporation (hub.area_acres x lakes.net_evap_ft_per_yr). Desal = that + coastal. Seawater intake = desal / recovery (0.45). Desal kWh/AF applies to product.
- The source route carries the hub flow when `source_route` is not None. Each delivery route carries its own maf_yr. A no-hub scenario puts source→destination pumping in the delivery route rows.
- Energy uses pump_kwh_per_af and turbine_kwh_per_af from the route rows. hydraulics is not re-run, so route kWh/AF stays fixed under volume overrides (friction change ignored).
- Turbine output is netted against pumping at the same $/kWh, with no time-of-day shaping.
- 1 GW average = 8.766 TWh/yr (8,766 h, `config.SEC_PER_YR`).
- Gas alternate: 7,800 Btu/kWh x $2.50/MMBtu = $0.0195/kWh fuel only, used as a 4th price case. Bcf conversion uses 1,037 Btu/cf (EIA, https://www.eia.gov/tools/faqs/faq.php?id=45&t=8; not yet in data/SOURCES.md, which is owned by A).
- Capex, route geometry path: pipe = $/in-LF x d_in x n_pipes x (length − tunnel) x 5280. Tunnel = $/mi x tunnel_mi x n_bores (25 ft bore @ 12 ft/s → 1 bore per ~5,890 cfs).
- Pump and turbine $/MW apply to installed MW = average MW x 1.1 peaking. C's size_conduit uses its own place_stations MW with no peaking, so route totals will differ slightly from C's capex_usd.
- If a route row has capex_usd but no geometry, it is treated as C's all-in figure (incl. 40% soft) and enters as `route_lump` = capex_usd/1.4.
- Hub dam fill: hub.dam_fill_cy if given. Otherwise a PLACEHOLDER: max section H(30 + 4.5H/2) ft² (2.5:1 / 2:1 slopes, 30 ft crest) x crest length (hub.dam_crest_length_ft, default 10H) x 0.4 valley factor. Cost is $30/yd³.
- hub.tunnel_km is costed separately, as a hub tunnel not in a route row, at $/mi x n_bores. Don't also put it in a route row's tunnel_mi.
- LCOW = (capex x (1+soft) x CRF(5%, 50 yr) = 0.05478) + conveyance O&M (1% of conveyance capex incl. soft) + desal O&M $250/AF + energy, all divided by AF delivered. The storage credit is excluded by default (`include_storage_credit=True` subtracts it).
- Storage value = min(net GWh x 50 cycles, storage_mw x CF 0.25 x 8,766 h) x $30/MWh. storage_mw defaults to the scenario's installed turbine MW. CF 0.25 is a PLACEHOLDER. Without the power cap, the 50 full cycles in params give absurd values (5 MAF x 4,000 ft → $26 B/yr).
- Terminal-lake deliveries (`'lake': True`) are recomputed as area x net evap, scaled by the overridden/base param ratio, so lake-size and evap sensitivities propagate. Route geometry stays fixed.
- Scoring: min–max normalisation to [0, 1] with 1 = best. A constant column scores 1.0. A NaN cell scores 0 (worst). A missing criterion column is dropped and the weights renormalised (`df.attrs['criteria_dropped']`). A no-hub scenario gets seismic = 0 and dam height = 0.
- Breakeven: grid scan (41 pts) plus brentq. Ranges: power 0–0.20 $/kWh, desal 500–6,000 kWh/AF, tunnel $0–2 B/mi. Returns None if there is no crossing.

## Key numbers (synthetic demo, 1 MAF/yr via a 6,000 ft hub, 400 mi up / 250 mi down)
- Net 7.96 TWh/yr = 0.91 GW avg. 7,960 kWh/AF delivered (desal 3.36, pump 8.4, turbine −3.8 TWh/yr).
- Capex $60 B. $3,927 / 4,086 / 4,325 per AF at 1/3/6 ¢/kWh.
- Tornado at 3 ¢: desal capex has the largest swing (±$770/AF), then pipe $/in-LF (±$450/AF). Power price swing is ~$400/AF.

## Data gaps / open questions
- No routes_summary.csv or candidates yet, so all results are synthetic.
- Does routes_summary capex_usd include soft cost and stations? I assumed yes (matches C's size_conduit).
- Hub evaporation needs hub.area_acres from B's candidate curve (area at the chosen dam height).
- One-time first fill of the hub storage (storage_maf of desal + pumping) is not included in $/AF. Report it separately if needed.
- Storage arbitrage capacity cost (added generators) is not modelled. The credit is an upper bound.
- Desal kWh/AF breakeven rarely crosses: desal energy scales hub and no-hub almost equally (they differ only by hub evap volume).

## Proposed params.yaml changes
```yaml
costs:
  peaking_factor: {value: 1.1, units: "installed MW / avg MW", note: "task brief (Agent E)"}
  dam_crest_to_height: {value: 10, units: "ft/ft", note: "PLACEHOLDER when crest length unknown"}
  dam_valley_shape_factor: {value: 0.4, units: "-", note: "PLACEHOLDER V-valley fill / (max section x crest)"}
  dam_slopes_h_per_v: {us: 2.5, ds: 2.0, crest_width_ft: 30, note: "rockfill typical; assumption"}
power:
  storage_capacity_factor: {value: 0.25, units: "-", note: "PLACEHOLDER cap on arbitrage energy = MW x CF x 8766 h"}
  gas_heat_content_btu_per_cf: {value: 1037, units: "Btu/cf", note: "EIA FAQ id=45 (2023)"}
```
