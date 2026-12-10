# F4 Report audit + completeness critic (Agent F, independent)

Scope: outputs/report.md, README.md results, outputs/summary_infographic.png (read), profiles, tornado, map.html, verification.md, data/SOURCES.md, tests.
Scratch: `verification_scratch/F4/check_tables.py` (report tables vs csv), `verification_scratch/F4/profile_repro.py` (leg re-run + independent Swamee-Jain).
pytest (`python -m pytest -q -p no:cacheprovider`): **109 passed**, 0 failed (47 s).

**Checks: 25 | PASS: 18 | FAIL: 7**

| id | check | status | expected | got | where |
|---|---|---|---|---|---|
| F4-01 | Report line 1 names hub, level ft, net GW, $/AF at $0.01 | PASS | all four present | "H2 …, 7,221 ft, 8.1 GW, 3,689 $/AF at $0.01/kWh" (but see F4-18) | outputs/report.md:1 |
| F4-02 | Report §1 ranking table (9 rows × 13 numeric cols) and §2 H1/H2/B2 table vs hub_ranking.csv | PASS | equal within display rounding (±0.5 last digit) | 198/198 cells match, 0 mismatches | check_tables.py |
| F4-03 | §6 breakeven table vs breakeven.csv, report_breakeven_p01.csv | PASS | gaps +507/+1429, +630/+630, +637/+581, +554/+556, +522/+620, +526/+755, +502/+714, +295/+1,334 $/AF | identical | outputs/breakeven.csv; report_breakeven_p01.csv |
| F4-04 | Storage-spread breakeven recompute | PASS | 30 × 554.92 / 57.33 = 290.4 USD/MWh (credit linear in spread) | 290.4 | H2.json design_p01 lcow storage_credit_usd_per_af 57.33 |
| F4-05 | Tornado text: H2−B2 gap range, base | PASS | min/max of gap_usd_per_af | +519 / +732, base +555 $/AF | report_tornado_H2.csv |
| F4-06 | H2 $/AF @$0.01 rebuilt from JSON lcow components | PASS | Σ annual / 4.9 MAF | 18,075.96 M$/yr / 4.9e6 AF = 3,689.0 $/AF | H2.json design_p01 |
| F4-07 | §7 prior-conclusion arithmetic (own calc) | PASS | 1,000 sq mi×4.0 ft = 2.56 MAF/yr; ×4.16 = 2.66; +25.7/20 → 3.95; 3.95/8.85 = 45%; 2,000×4.16 = 5.32–5.33; 1 MAF×1,000 ft = 1,024.2 GWh (ρ=1000) vs 1,023.6 used (0.06%); ×0.85 = 870; 0.85×0.82 = 0.70; 14,486/10,513 = +38%; 3,985/3,355 = +19% | all match within rounding | prior_conclusions.csv |
| F4-08 | §8 salinity / GSL numbers (own calc) | PASS | 50/4.0 = 12.5 yr; 5.12 MAF×1,233.48 m³×35 kg = 221 Mt/yr; GSL 8.5 MAF×140 g/L = 1,468 Mt; 0.8 MAF×35 g/L = 34.5 Mt/yr → 4.25 yr (+10%), 10.6 yr (+25%); product 0.296 Mt/yr → 496 yr; brine 1.222 AF @ 63.4 g/L, 95.6 t/AF; brine-to-GSL 62.6 Mt/yr → 2.35 yr | report 12.5, 221, 1,468, 34.5, 4.3, 10.6, 496, 1.22/63.4/~96, 2.3 | salinity_scenarios.csv |
| F4-09 | §8 / README lake numbers vs lake_scenarios.csv | PASS | Carson 1,980 sq mi, 4,160 ft, 200.6 ft avg, 254.1 MAF; 1,000 sq mi @3,940 ft, 40.1 ft, 25.67 MAF, 2.662 MAF/yr; Sevier 803 / 17.9 MAF; GSL desert 276 | identical | data/processed/lake_scenarios.csv |
| F4-10 | README results bullets vs csv | PASS | 3,689; 7,221; 8.1; 3,134; 5.9; 0.642/0.637; Δpump 19,816−10,154 = 9,662; Δturbine 8,346−2,641 = 5,705 kWh/AF; Δcapex 272.97−234.31 = 38.7 B$; order B2,H2,D4,H1,D5,B1,D1,D2,D3 | identical (see F4-18 for design mixing) | hub_ranking.csv |
| F4-11 | Profile reproduction claim (0.00 kWh/AF) | PASS | re-run place_stations on stored H2 design_p03 legs | 8/8 legs pump & turbine kWh/AF identical; max pressure head ≤ 760 ft; independent Swamee-Jain V 4.9–9.8 fps (≤10) | profile_repro.py |
| F4-12 | Infographic: ≤ ~8 headline numbers, values match csv | PASS | ≤ ~8 | 8 headline figures (3,689; 7,221; 8.1; 14,486; 4.9; 273; 2,680; "none"); subs 3,134, +18% (3,689/3,134 = 1.177), 5.9, 10,513, 2.4, 234 all match | summary_infographic.png |
| F4-13 | Deliverables exist and non-trivial | PASS | README, params.yaml, src/{hydraulics,terrain,routing,demand,energy_cost,scoring}.py, tests, ranking csv, 3 profiles, map, report, infographic, verification.md, SOURCES.md | all present; profiles 450–514 kB, map 949 kB, infographic 296 kB | repo |
| F4-14 | hub_ranking.csv rows | PASS | H1,H2,B1,B2 + 5 discovered | B2,H2,D4,H1,D5,B1,D1,D2,D3 (D1–D5 discovered) | outputs/hub_ranking.csv |
| F4-15 | Profiles for top 3 hubs | PASS | top-3 hubs by rank = H2, D4, H1 | hub_H2/D4/H1_profile.png | outputs/ |
| F4-16 | map.html layers | PASS | sources, hubs, routes top 3, destinations, basins, divide, faults | 11 layers: OSM, HUC2, Colorado–Great Basin divide, Qfaults, routes H2/D4/H1/B2, ocean sources, destinations, 8 candidate hubs | outputs/map.html |
| F4-17 | Report required sections | PASS | ranked table, top-3 profiles, map, H1 vs H2 vs B2, tornado, what-would-have-to-be-true, open questions one line each | §1, §3, §4, §2, §5, §6, §10 (12 one-line bullets) | outputs/report.md |
| F4-18 | Tests incl. 3.03 ft/mi; SOURCES keys | PASS | test present; every D-key referenced defined | tests/test_hydraulics.py:24 (3.032±0.005); D1–D20 defined, no undefined source key referenced | tests/, data/SOURCES.md |
| F4-19 | Headline/README/infographic pair $/AF and GW from different designs | **FAIL** | GW of the design that is priced at $0.01/kWh: H2 9.04 GW, B2 6.36 GW (or explicit label) | H2 "8.1 GW" and B2 "5.9 GW" are design_p03 values, next to 3,689 / 3,134 $/AF from design_p01. Report body discloses H2 only; B2 6.36 GW undisclosed anywhere; README & infographic undisclosed. Same in §1 table: net kWh/AF, tunnel km, Qfault km, capex are p03-design (H2 p01: 16,169 kWh/AF, 12.4 km tunnel, 47.4 Qfault km, 271.3 B$) | outputs/scenarios/{H2,B2}.json design_p01.energy.net_gw; README; infographic |
| F4-20 | Map H2 routes vs label | **FAIL** | layer cost label matches drawn design | layer "Routes #2 H2 (3,689 $/AF @ $0.01)" draws design_p03 (pipe to Lake Mead, 204 mi, 0 tunnel); 3,689 is design_p01 (river to Mead via 12.4 km hub tunnel) | outputs/map.html; src/report.py |
| F4-21 | §2 "pump installed (avg)" / "turbine (avg)" MW labels | **FAIL** | avg = TWh/8.766: pump 11,076 MW, turbine 4,665 MW | 12,184 / 5,131 MW = avg × 1.10 (costs.peaking_factor), i.e. installed incl. peaking, not avg | outputs/report.md §2; hub_ranking pump_mw, turbine_mw |
| F4-22 | verification.md numbers reflect current outputs | **FAIL** | "got" values equal current csv/json | stale, all marked PASS: F1-07 H1 18,904 vs 18,664 kWh/AF; F1-09 H1 pump 13,809 vs 13,776 MW; F3-04 9.069 GW / 12,256 MW matches no current scenario; F3-21 D5 p01 269.78 vs 281.91 B$; F3-22 9,907 MW matches none; F3-25 order B2,D5,H2,H1,… vs current B2,H2,D4,H1,…. "63/63 PASS, 0 open FAIL" (README, report §9) is not shown for the current outputs | outputs/verification.md |
| F4-23 | §5 "Largest swing: hub-served demand" vs tornado figure | **FAIL** | consistent definition | figure sorts by range: desal capex 3,062–4,472 = 1,410 $/AF > demand 3,395–4,720 = 1,326; text uses max one-sided (demand +1,031 vs desal +783). Text and figure disagree; definition unstated | src/report.py:661 vs :302 |
| F4-24 | Pointer for hub-served 4.9 MAF/yr | **FAIL** | destinations.csv served_by=hub sums to 4.9 | sums to 12.125 MAF/yr; 4.9 needs kind ≠ terminal_lake_option too | report.md line 3; destinations.csv |
| F4-25 | B2 seismic = 0 and pipelines not scored for fault crossings, while hubs scored | **FAIL** | like-for-like criterion or excluded from score | B2 n_seismic = 1.0 by convention (weight 0.07 = 0.07 score pts); B2 wins the weighted score by only 0.005 (0.642 vs 0.637), so this convention decides rank 1 on score. Disclosed in §10 but report §1 still presents B2 #1 on score without that caveat | hub_ranking.csv n_seismic_qfault_km; params scoring.weights |

## Missing or unverified
- Map was parsed (layer names, element counts), not rendered in a browser.
- Capex/LCOW were rebuilt only from stored JSON components (F4-06), not from unit costs. That is F3's lens.
- Ranking scores mix p03-design physical metrics with p01-design $/AF (F4-19). No single-design ranking is reported.
- Hub first fill (1.1 MAF for H2) and storage credit are not in $/AF. Both are disclosed.
- Desal capex is 1,687 $/AF of B2's 3,134 $/AF and is a PLACEHOLDER (params desal.capex_usd_per_af_yr). It is the same in every scenario, so it moves the levels but not the ranking.
- 23 params are tagged PLACEHOLDER. The report lists the material ones in §10.
- Mexican (Gulf/Baja) legs have no DEM spot checks and no fault data (disclosed).
- verification.md needs a rerun against the round-2 outputs (F4-22).
