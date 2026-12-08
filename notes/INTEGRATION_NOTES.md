# Integration notes (Phase 2)

Regenerate: `python -m src.run_all` (full, re-sizes conduits; sizing cache outputs/cache/) or `--fast`.
This file was written by src/run_all.py write_notes() (resize=True).

## Results (hub-served demand only; $/AF levelized 50 yr, 5%)
| scenario | rank | score | gravity frac | pure gravity frac | net kWh/AF | $/AF @1/3/6 c | capex B$ | +lake $/AF @3c | hybrid $/AF @3c |
|---|---|---|---|---|---|---|---|---|---|
| B2 | 1 | 0.650 | 0.00 | 0.00 | 11,341 | 3,141 / 3,367 / 3,677 | 233 | 3,404 | nan |
| D4 | 2 | 0.600 | 0.90 | 0.47 | 16,784 | 3,809 / 4,144 / 4,648 | 280 | 4,275 | 3,441 |
| H2 | 3 | 0.549 | 0.90 | 0.47 | 16,254 | 3,770 / 4,095 / 4,533 | 277 | 4,244 | 3,405 |
| H1 | 4 | 0.520 | 0.90 | 0.67 | 19,242 | 4,032 / 4,416 / 4,994 | 295 | 4,484 | 3,457 |
| D5 | 5 | 0.494 | 0.51 | 0.31 | 16,813 | 3,864 / 4,200 / 4,700 | 284 | 3,997 | 3,435 |
| B1 | 6 | 0.445 | 0.31 | 0.51 | 16,287 | 4,165 / 4,490 / 4,979 | 308 | 4,782 | 3,691 |
| D1 | 7 | 0.420 | 0.90 | 0.51 | 18,828 | 4,078 / 4,455 / 5,020 | 299 | 4,565 | 3,446 |
| D2 | 8 | 0.350 | 0.67 | 0.67 | 20,348 | 4,318 / 4,725 / 5,329 | 316 | 4,747 | 3,486 |
| D3 | 9 | 0.306 | 0.67 | 0.67 | 20,241 | 4,397 / 4,802 / 5,409 | 322 | 4,817 | 3,491 |

- Top-ranked hub: D4; lowest $/AF hub at $0.03/kWh: H2; B2 (no hub) $/AF @3c 3,367.
- Coastal-served (Central Valley + SoCal coast) 2.4 MAF/yr: 2,249 USD/AF @3c, 9.8 TWh/yr; identical in all scenarios.
- Scoring criteria used (weights): {'gravity_fraction': 0.25, 'net_kwh_per_af': 0.2, 'usd_per_af_p01': 0.15, 'usd_per_af_p03': 0.1, 'storage_gwh': 0.1, 'tunnel_km': 0.08, 'max_dam_height_ft': 0.05, 'seismic': 0.07}.

## Breakeven (hub $/AF = B2 $/AF)
- D4 vs B2 (top-ranked hub), power_usd_kwh: no crossing in [0, 0.2]: hub - B2 = +614 USD/AF at low end, +1713 at high end (hub more expensive)
- D4 vs B2 (top-ranked hub), desal.kwh_per_af: no crossing in [500, 6000]: hub - B2 = +775 USD/AF at low end, +779 at high end (hub more expensive)
- D4 vs B2 (top-ranked hub), hydraulics.tunnel.cost_per_mi_usd_mid: no crossing in [0, 2e+09]: hub - B2 = +715 USD/AF at low end, +1213 at high end (hub more expensive)
- H2 vs B2 (lowest $/AF hub at $0.03/kWh), power_usd_kwh: no crossing in [0, 0.2]: hub - B2 = +580 USD/AF at low end, +1520 at high end (hub more expensive)
- H2 vs B2 (lowest $/AF hub at $0.03/kWh), desal.kwh_per_af: no crossing in [500, 6000]: hub - B2 = +726 USD/AF at low end, +730 at high end (hub more expensive)
- H2 vs B2 (lowest $/AF hub at $0.03/kWh), hydraulics.tunnel.cost_per_mi_usd_mid: no crossing in [0, 2e+09]: hub - B2 = +632 USD/AF at low end, +1398 at high end (hub more expensive)

## Prior conclusions (outputs/prior_conclusions.csv)
- (1) Inland delivery energy is dominated by lift, not desal: **SUPPORTED**
- (2) Lake evaporation dominates any flood-Nevada scenario; each 1,000 sq mi needs ~2.5 MAF/yr: **PARTIAL**
- (3) Terminal lake on raw seawater reaches ~2x seawater in ~13 yr (2,000 sq mi); GSL could take seawater short-term: **PARTIAL**
- (4) A single hub costs extra lift for low-elevation destinations; net penalty +10-15% after turbines: **PARTIAL**
- (5) Hub doubles as pumped storage: 1 MAF x 1,000 ft ~ 1,024 GWh: **SUPPORTED**

## Definitions
- Hub-served demand = destinations.csv rows served_by hub, excluding NEVADA_LAKE_* (central 4.9 MAF/yr). Ranking uses hub-served only; totals add coastal.
- gravity_fraction (scored): share of hub-served demand whose hub->destination leg has turbine kWh/AF >= pump kWh/AF AND destination elevation < hub MOL (B's mol_ft). Co-located (B1->Powell) excluded. No-hub = 0.
- pure_gravity_fraction: share with zero pumping on the hub->destination leg (river, co-located, or pipeline with 0 stations). No-hub = 0.
- Agent C: the 760 ft working-pressure cap forces pressure breaks into canyons and re-pumping out of them on every hub->destination PIPELINE; only river legs are pure gravity.
- $/AF at each price = min over the three designs (conduits re-sized at $0.01/$0.03/$0.06 per kWh) evaluated at that price (lower envelope) -> monotone in price; design_used_pXX says which.
- Energy (net kWh/AF delivered) = (desal + pumping - turbine recovery) / AF delivered, from the $0.03 design.
- Capex by component from energy_cost.scenario_capex (route geometry x params unit costs, MW x 1.1 peaking, +40% soft); C's capex_usd is used only for river outlet powerhouses.

## Decisions
- Hub reservoir evaporation = full pool area (B area_acres) x net evap at hub elevation: lakes.hub_evap lapse PLACEHOLDER (4.0 ft/yr at 4,200 ft, -0.5 ft/yr per 1,000 ft, floor 1.5); B1 uses evaporation.csv Lake Powell (3.37 ft/yr). Conservative for existing H1/B1 (part of their evaporation is already in today's budget).
- River transit loss = routing.river_loss_fraction 5% PLACEHOLDER on every river leg; the release is delivered/(1-loss); the extra AF is charged at hub marginal supply cost when choosing river vs pipeline.
- Source->hub leg carries all hub releases + hub evaporation; least-cost of params integration.source_shortlist sources re-sized at the actual flow and price, or a 50/50 split of the 2 cheapest if cheaper.
- Hub->destination: cheapest of pipeline (re-sized) and river options per destination by effective $/AF. UTAH_LAKE river rows ignored (not a D destination).
- Hub tunnel (B tunnel_km_est) charged only if a selected river leg leaves through B's tunnel exit; bores sized on that leg's flow. 'pool spans divide' (D3) has no tunnel.
- Existing dams (B1 Glen Canyon, H1 Soldier Creek, no raise): dam fill cost 0 and new dam height 0 (constructability); structural height reported in dam_height_ft_structure.
- Seismic = Qfault km (and count) within seismic.fault_buffer_km of the dam point + hub tunnel line (if used). B2 = 0 (no dam; E convention). No Mexican fault data.
- +lake variant: Carson Sink 1000 sq mi (avg 40 ft): 2.66 MAF/yr steady + 25.7 MAF / 20 yr = 3.95 MAF/yr (fill-period flow; conduits sized for it). Not in base rank.
- Hybrid: per destination, direct B2 leg if its $/AF (leg + desal) < hub path (leg + desal + source leg $/AF); hub source leg re-sized for the remaining flow. Report only.
- AZ groundwater (1.0) and Colorado gap (2.5) both kept (D flagged possible double count); covered by demand low/high sensitivity.
- Coastal-served lift: params coastal.* PLACEHOLDER (CV 1,000 ft, SoCal 300 ft), pump stations only (no pipe capex).
- Sensitivities hold route geometry at the $0.03 design (except power: envelope). Demand low/high scales flows with fixed geometry/kWh per AF (friction change ignored).

## Open questions
- Hub evaporation lapse rate and Powell evaporation (A: low confidence) need real data (Reclamation ENV-2023-007, TR-33 digitized).
- River loss 5% is a placeholder; Powell/Mead reservoir evaporation on through-flow not separated.
- Downstream existing turbines (Glen Canyon, Hoover, Diamond Fork) not credited on river legs (C).
- Storage value uses PLACEHOLDER spread/cycles/CF and excludes added generator cost.
- Dam crest width conflict: B used 40 ft (fills used), E fallback 30 ft (unused now).
- First fill of hub storage (storage_maf) not in $/AF.
- No-hub seismic = 0 although B2 pipelines cross faults (pipelines not scored for seismic in any scenario).
