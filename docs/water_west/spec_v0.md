# Water West — Design Spec (v0, from design conversation 2026-12-08)

Status: vision/design spec, supplied by the project owner. Engineering numbers marked (model) come from the
Western Water Hub study (outputs/hub_ranking.csv, preliminary, pre-verification).
Numbers marked (est) are conversational extrapolations, not model runs.

## 1. System plan
- Hub-served: 20 MAF/yr. Coastal-served: 10 MAF/yr. Total 30 MAF/yr.
- Original demand list kept in full (no trimming):
  | Use | MAF/yr |
  |---|---|
  | Colorado River gap (Powell + Mead) | 4.0 |
  | Other western groundwater (AZ, NM, NV, UT) | 2.0 |
  | Great Salt Lake | 0.8 |
  | Nevada lake (Carson, ~2,000 sq mi) steady state | ~5.1 |
  | Nevada lake fill (~254 MAF real volume, ~30 yr) | ~8.1 |
  | Hub total | 20 |
  | Central Valley groundwater | 1.9 (coastal) |
  | SoCal coast + new coastal growth (CA, Baja, Gulf) | ~8.1 (coastal) |
- Lost lakes add-ons (est):
  - Colorado delta estuary ~1 MAF/yr (from day one: hub total becomes ~21)
  - Tulare Lake ~2–3 MAF/yr steady (coastal side)
  - Sevier Lake ~1.8 MAF/yr (max standalone ~750 sq mi)
  - Walker Lake ~0.2–0.5 MAF/yr
  - Post-fill (~yr 30): ~8 MAF/yr freed → delta, Sevier, Walker, valley chain
- Multiple hubs (2–3, e.g. H1/H2/D4) and multiple coastal sources.

## 2. Scale (est)
- Hub flow ~27,600 cfs (~1.6× Colorado avg); ~4 corridors of 3×216-in pipe.
- Coastal flow ~13,800 cfs. Seawater intake ~92,000 cfs (67 MAF/yr @45% recovery).
- Brine ~37 MAF/yr (~3 Gt salt/yr) to open-ocean outfalls (none in upper Gulf).
- Power ~380 TWh/yr ≈ 43 GW avg (hub ~17,000 kWh/AF; coastal ~4,000 kWh/AF).
- Capex ~$1.3–1.5T; ~$100B/yr all-in at $0.01/kWh.
- Pumped storage: tens of thousands of GWh across hubs.

## 3. Candidate hub sites (model, preliminary)
| ID | Site | Lat | Lon |
|---|---|---|---|
| H1 | Strawberry Reservoir / Soldier Creek Dam, UT | 40.13520 | -111.02770 |
| H2 | Virgin–Sevier divide near Hatch, UT | 37.59910 | -112.44951 |
| B1 | Lake Powell / Glen Canyon | 36.93750 | -111.48440 |
| D1 | Price River head / Scofield, UT | 39.78652 | -111.11967 |
| D2 | Hams Fork / Viva Naughton, WY | 41.93395 | -110.67074 |
| D3 | Lower Hams Fork, WY | 41.76952 | -110.57096 |
| D4 | Upper Duchesne, UT | 40.50074 | -110.84081 |
| D5 | East Fork Sevier / Paria head, UT | 37.78788 | -112.03960 |
Flags under verification: D4/H2 max dam section > 300 ft; D5 can't reach Powell by river.

## 4. Lake physics rules (design inputs)
- Closed basin: fill phase, then maintenance flow = net evap × area (~2.6 MAF/yr per 1,000 sq mi at ~4 ft/yr). Never fully stop.
- Lake size self-sets where evaporation = inflow; spills at basin rim (Carson ~4,160 ft) → chained basins (Lahontan reborn).
- If pour stops: drops ~4 ft/yr; deep Carson lake lasts ~50+ yr.
- Salt: feed desal water; flow-through chain ending at a designated terminal salt sink.
- Prefer deep/narrow ("fjord") lakes and covered canals to cut evaporation.

## 5. Salt loop ("desalt the West at every level")
Intake/desal → Colorado River → farm soils (leaching) → groundwater → terminal lakes
→ lakebed dust → salt sinks + caverns. Goal: salt meter falls every decade.
- Utah: Delta salt dome caverns (brine, hydrogen).
- Gulf Coast: empty SPR cavern space (~300M bbl, est) for hydrogen/CAES/brine/oil refill.
- Rule: never store fresh water in salt caverns (dissolves walls).

## 6. Energy self-sufficiency
- ~1,000–1,500 sq mi solar on alluvial fans (est) for ~43 GW avg.
- Hubs = daily battery; caverns (H2, compressed air) = seasonal battery.
- Revenue: minerals (Mg, Li, potash, salt), grid storage, farming, settlements.

## 7. Settlement vision (far future)
- Valley floors: canals in broad valleys; deep fjord lakes in narrow ones.
- Rock-cut, high-ceiling, passively cooled dwellings on range fronts near water.
- Terrace transit tubes along old Bonneville/Lahontan shorelines.
- Faults (USGS Qfaults) define no-build zones.

## 8. Arctic extension (Act 4)
- No pipe north. Local wind/solar ice-thickening pumps (winter), surface brightening (spring).
- AI fleet deploys and maintains millions of units.

## 9. Ecosystem layer
- Retention health per region: degraded → recovering → thriving (tipping points).
- Real feedbacks: dust-on-snow, GSL lake-effect snow, wetlands/aquifer recharge.
- CO₂ fertilization + water = growth boom; managed for fire fuel and invasives.
- Succession: pioneers (yrs) → builders/N-fixers (decades) → climax (centuries);
  soil crusts and peat recover over centuries; estuaries slowest.
- Inspirations: Klamath marshes, Williamson delta, Klamath dam removal.

## 10. Game: "Headwaters"
### Quick Mode (Pick, Spend, Pour)
1. Pick one of 8 real hub sites (no "no hub" option; direct-delivery may show only as an end-card benchmark).
2. Get a dealt budget ($150B / $250B / $400B).
3. 3–4 big choices: power era ($0.06/$0.03/$0.01), priority (rivers/GSL/aquifers), AI fleet size, wildcard (Nevada lake).
4. Pour: 25 years in ~3 min, hands-off; events (drought, quake, power spike).
5. End card: water delivered, places recovered, GW, $/AF, grade, share.
- ~1,300 permutations, all precomputed from the engineering model.
### Deep Mode (to design)
- Time zoom years → decades → centuries; legacy scoring at 100/300 yr.
- Acts: 1 Pour (0–30 yr), 2 Spread (30–100), 3 Mature (centuries), 4 Arctic.
- Unlocks: valley chain, salt sinks, salt caverns, Gulf Reserve, Arctic.
### AI fleet units
Dust Hunters, Salt Shepherds, Pipe Medics, Bloom Patrol, Quake Watch, Grid Brains
(+ restoration, recharge, snowpack, ice-pump roles). Budgeted like infrastructure.
### Map style
Earthy shaded relief from real DEM; no cities/roads/borders/labels; ecosystem layer
(rivers, riparian, lakebeds, aquifer glow); ghost shorelines of Bonneville/Lahontan;
player structures as fine bright lines; seasons and sound shift over time.

## 11. Next steps
- Add WATER_WEST scenario to params.yaml (20 hub + 10 coastal, allocations above,
  multi-hub/multi-source, real lake fill volume) and run through src/run_all.py.
- Export model results as game data JSON (hub_ranking, route profiles, curves, lake/salinity tables).
