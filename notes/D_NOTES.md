# Agent D — demand, lakes, salinity

Regenerate: `python -m src.demand` (writes destinations.csv, lake_scenarios.csv, salinity_scenarios.csv; ~6 s). Sources D1..D19 in data/SOURCES.md.

## Demand (MAF/yr; low / central / high)
- Colorado gap 1.2 / 2.5 / 4.1: low = LB structural deficit; high = 16.5 (7.5+7.5+1.5) − 12.4; central = basin depletions incl. reservoir evap (~14.5–15) − ~12.4. Split 40% Powell (1.0), 60% Mead (1.5) (assumption).
- AZ GW 0.5 / 1.0 / 1.5 (Phoenix AMA alone 0.114; statewide incl. non-AMA basins is an estimate). Overlaps the Colorado gap (CAP cuts drive pumping): risk of double count.
- NM 0.1/0.3/0.5, NV 0.1/0.2/0.3, UT 0.05/0.1/0.2: ESTIMATES, agency figures not fetched.
- GSL 0.25 / 0.8 / 1.0 (0.471 in 2023 30-yr version; 0.77–0.80 in 2024–26 versions).
- Central Valley 1.4 / 1.9 / 2.0 → coastal. SoCal coast 0.5 PLACEHOLDER → coastal.
- Totals (central, excl. new-lake options): hub-served 4.9 MAF/yr; coastal-served 2.4 MAF/yr. New-lake options (one of): Carson 5.33, Sevier 4.86 MAF/yr at 2,000 sq mi (Sevier cannot actually reach 2,000 standalone, see Lakes).

## Destinations choices
- CAP delivered at Phoenix (DEM 1,104 ft), not Havasu (450 ft): preserves ~650 ft of head; Tucson via existing CAP pumps.
- Pools used as elev_ft for reservoirs/lakes (Powell 3,600, Mead 1,150, GSL 4,198 NGVD29, Carson 3,870, Sevier 4,520); groundwater points use 270 m DEM samples.
- NV_GW point = Diamond Valley (5,874 ft DEM); one point stands in for many basins.
- NEVADA_LAKE_* rows are kind=terminal_lake_option, excluded from base totals.

## Lakes (DEM 270 m priority-flood hypsometry)
- Brief check: 1,000 sq mi × 4 ft = 2.56 MAF/yr; 2,000 sq mi × 50 ft = 64 MAF. OK.
- Net evap (gross − precip, ft/yr), taken from A's evaporation.csv (TR-33 map reads, ±10%): Carson Sink 4.60−0.44 = 4.16; Sevier Lake 4.50−0.70 = 3.80; GSL desert uses the GSL fresh-water-equivalent row, 4.2−0.9 = 3.3. If the file is absent the code falls back to its own values (Carson 4.33, Sevier 3.80, GSL desert 3.80).
- Carson Sink: 500 sq mi @ 3,899 ft (avg 14 ft, 4.6 MAF); 1,000 @ 3,940 (avg 40 ft, 25.7 MAF); ~2,000 sq mi only at the brim, 4,160 ft (avg 200 ft, 254 MAF), then it spills into the neighbouring basin. A 2,000 sq mi Carson lake needs ~4× the brief's 64 MAF fill.
- Sevier: standalone up to ~800 sq mi (spill ~4,602 ft, 17.9 MAF, avg ~35 ft). Above that it spills north (Old River Bed) into the GSL Desert, so 1,000+ sq mi is not possible standalone.
- GSL Desert: merges with GSL at ~4,223 ft (max 276 sq mi standalone), so it is only an extension of GSL.
- Implication: the brief's "2,000 sq mi × 50 ft" generic lake does not exist in either basin; Carson 1,000 sq mi (2.8 MAF/yr) or Sevier ~750 sq mi (~1.8 MAF/yr) are the shallow options.
- The 270 m DEM over Nevada/Utah is a Terrarium/3DEP mix, so spill elevations are ±10–20 ft; a single-cell pit (GSL desert 4,005 ft) is ignored by using the first level with ≥1 sq mi as the bed.

## Salinity (terminal, no outflow; C = C0 + Q·Cin·t/V)
- Doubling time from inflow-equivalent start = depth/net evap (independent of TDS): 12.5 yr for 50 ft @ 4 ft/yr.
- 2,000 sq mi × 50 ft, raw seawater: 12.5 yr to 70 g/L (brief ~13 OK); 80–95 yr to halite (260–300 g/L). Desal 300 mg/L: 2,900 yr to 70 g/L. Blends 10/25/50% seawater: 220 / 85 / 37 yr to 70 g/L.
- Fill dynamics (fill at 2× steady inflow, paraboloid A∝V^0.5): about 9.7 yr to fill, and evaporation during the fill leaves the lake at about 1.55× inflow TDS (seawater fill gives about 54 g/L when full).
- Carson 1,000 sq mi (avg 40 ft, 4.16 ft/yr): seawater about 9.6 yr to 70 g/L; desal about 2,200 yr.
- GSL south arm @4,198 ft (8.50 MAF, C0 140 g/L, level held, no salt export): raw seawater at 0.8 MAF/yr gives +10% in 4.3 yr and +25% in 10.6 yr. Desal brine (63.4 g/L) at 0.8 MAF/yr gives +10% in 2.3 yr. Desal product at 0.8 MAF/yr: +10% in about 500 yr. Seawater or brine to GSL is not viable beyond token volumes.
- Brine at recovery 0.45: 1 AF product needs 2.22 AF feed and makes 1.22 AF brine at 63.4 g/L, carrying 95.6 t salt per AF of product (95.6 Mt/yr per MAF/yr). It must go to an ocean outfall at the intake. It is not routed inland except as the explicit GSL rows above.

## Open questions / gaps
- NM/NV/UT overdraft figures not verified against agency reports (D6–D8).
- AZ GW vs Colorado gap double count: decision deferred to E (scenario builder).
- Salt-dependent evaporation reduction (~10–30% at >200 g/L) ignored, which is conservative for time-to-saturation.
- GSL south arm C0 is read from A's gsl_status.csv (140 g/L). A's file puts the north arm at 330 g/L, while this module uses halite saturation 260–300 g/L as the brief specified; weight-percent ≈ 26.5% × density 1.2 ≈ 318 g/L, so these are conventions, not a conflict.
- GSL rows ignore south↔north arm exchange through the causeway breach and mineral-extraction salt export. Including them would lengthen the times.
- Assumed the GSL target of 4,198 ft is on the NGVD29 datum (gage convention); the NAVD88 value is about 3 ft higher.

## Proposed params.yaml changes
```yaml
demand:
  colorado_gap_maf: {value: 2.5, low: 1.2, high: 4.1, units: "MAF/yr", note: "D1-D3; see notes/D_NOTES.md"}
  az_groundwater_overdraft_maf: {value: 1.0, low: 0.5, high: 1.5, units: "MAF/yr", note: "D4,D5 estimate"}
  nm_groundwater_overdraft_maf: {value: 0.3, low: 0.1, high: 0.5, units: "MAF/yr", note: "D6 ESTIMATE"}
  nv_groundwater_overdraft_maf: {value: 0.2, low: 0.1, high: 0.3, units: "MAF/yr", note: "D7 ESTIMATE"}
  ut_groundwater_overdraft_maf: {value: 0.1, low: 0.05, high: 0.2, units: "MAF/yr", note: "D8 ESTIMATE"}
  socal_coastal_maf: {value: 0.5, low: 0.3, high: 1.0, units: "MAF/yr", note: "D13 PLACEHOLDER"}
  great_salt_lake_maf: {value: 0.8, low: 0.25, high: 1.0, units: "MAF/yr", note: "D9,D10"}
lakes:
  gsl_south_arm_tds_mg_l: {value: 140000, low: 120000, high: 160000, units: "mg/L", note: "D19"}
  halite_saturation_mg_l: {low: 260000, high: 300000, units: "mg/L"}
  net_evap_ft_per_yr_by_basin: {carson_sink: 4.33, sevier: 3.80, gsl_desert: 3.80, units: "ft/yr", note: "D14-D17"}
```
