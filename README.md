> **ARCHIVED 2026-12-10.** Study complete through report; 7 report-consistency FAILs left open (see Status below). Archive branch: `claude/eloquent-dirac-nzal5p`.

# Western Water Hub

Reproducible model that finds and ranks sites for one high-elevation hub reservoir in the interior western US. The hub is fed by desalinated seawater pumped from an open-ocean intake. It delivers to western water needs by gravity, with turbines on the way down. Physical constraints only. Permits, water law, compacts and politics are out of scope.

Contract: `INTERFACES.md` (schemas, API), `params.yaml` (every assumption), `src/config.py` (unit constants), `data/SOURCES.md` (data provenance).

## Results (outputs/report.md)
- Best hub: **H2, the Virgin/Kanab–Sevier divide near Long Valley Junction, UT**. Water level 7,221 ft. Net load 8.1 GW. Cost 3,689 $/AF at $0.01/kWh.
- **No hub beats B2 (no hub, direct coast-to-destination pipelines).** B2 costs 3,134 $/AF at $0.01/kWh and draws 5.9 GW. B2 also ranks #1 on the weighted score (0.642 vs 0.637).
- There is no breakeven for power price ($0–0.20/kWh), desal energy or capex, tunnel, pipe or pump-station cost (`outputs/breakeven.csv`, `outputs/report_breakeven_p01.csv`). The hub would need a pumped-storage spread of about 290 $/MWh booked as a credit.
- Why the hub loses: it lifts 4.9 MAF/yr to 7,221 ft. Compared with B2, that is +9,662 kWh/AF of pumping against only +5,705 kWh/AF of extra turbine recovery, and +39 B$ capex. The 760 ft pressure cap forces re-pumping on descending pipelines.
- Ranking: B2, H2, D4, H1 (Strawberry), D5, B1 (Powell), D1, D2, D3 (`outputs/hub_ranking.csv`).
- The brief's 2,000 sq mi × 50 ft terminal lake does not exist standalone in the Carson or Sevier basins. Carson tops out at 1,980 sq mi with a 201 ft average depth (254 MAF). Sevier tops out at 803 sq mi.
- Verification: 63/63 checks pass (`outputs/verification.md`).

## How to run
```bash
pip install -r requirements.txt
python -m src.data_fetch all     # DEMs, WBD, Qfaults, GSL tables -> data/raw, data/processed (network; cached)
python -m src.terrain            # candidate hubs, stage curves -> data/processed/candidates*
python -m src.demand             # destinations, lake & salinity scenarios (~6 s)
python -m src.routing            # least-cost routes + sizing -> data/processed/routes, routes_summary.csv (~30 min)
python -m src.run_all            # scenarios, ranking, sensitivity, breakeven (~60 min cold; --fast skips re-sizing)
python -m src.report             # figures, map, infographic, outputs/report.md (~10 s)
python -m pytest -q -p no:cacheprovider   # ~1 min
```
Runtime notes:
- `run_all` caches leg sizings in `outputs/cache/sizing_cache.pkl`, keyed by route-profile hash, so re-runs are much faster.
- `src.report` only reads outputs. It stops with an error if the scenario JSON no longer reproduces `hub_ranking.csv`.

## File map
| path | what |
|---|---|
| `src/data_fetch.py` | downloads and processing of public data (A) |
| `src/terrain.py` | DEM sampling, hub discovery, reservoir curves, dams, tunnels (B) |
| `src/hydraulics.py`, `src/routing.py` | pipe hydraulics, pump/turbine placement, least-cost routing and sizing (C) |
| `src/demand.py` | destinations, terminal lakes, salinity (D) |
| `src/energy_cost.py`, `src/scoring.py` | energy, capex, levelized $/AF, scoring, breakeven (E) |
| `src/run_all.py` | builds the scenarios (H1, H2, B1, B2, D1–D5) and writes `outputs/` |
| `src/report.py` | report, profiles, tornado, map, infographic |
| `data/processed/` | exchange files (schemas in INTERFACES.md) |
| `outputs/report.md` | **main report** |
| `outputs/hub_ranking.csv`, `outputs/scenarios/*.json` | ranking and full scenario designs |
| `outputs/sensitivity.csv`, `outputs/breakeven.csv`, `outputs/prior_conclusions.csv` | analysis tables |
| `outputs/hub_<id>_profile.png`, `outputs/tornado_<id>.png`, `outputs/map.html`, `outputs/summary_infographic.png` | figures |
| `outputs/report_tornado_<id>.csv`, `outputs/report_breakeven_p01.csv` | data behind the report's $0.01/kWh sensitivity and breakeven |
| `outputs/verification.md`, `outputs/verification/` | independent checks and fix history |
| `notes/*.md` | per-agent notes and integration decisions |
| `docs/` | Water West concept spec |

## Status (2026-12-10)
- Model checks: 63/63 PASS (outputs/verification.md).
- **7 report-consistency FAILs open** (F4-19..F4-25, listed at the end of outputs/verification.md): fix before quoting report.md headline numbers.
- Water West concept stored, not modelled: docs/water_west/.
