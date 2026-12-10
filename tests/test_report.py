"""Phase 4 report helpers: JSON rebuild and profile reproduction match the pipeline outputs."""
import re

import pytest

from src import report
from src.config import OUTPUTS

pytestmark = pytest.mark.skipif(not (OUTPUTS / "hub_ranking.csv").exists(), reason="pipeline outputs absent")


def test_json_rebuild_matches_ranking():
    assert report.check_rebuild(report.load_ranking()) == []


def test_profile_reproduces_stored_leg_energy():
    rank = report.load_ranking()
    sid = report.top_hubs(rank, 1)[0]
    r = rank.set_index("scenario").loc[sid]
    D = report.load_json(sid)[f"design_{report.design_used(r, report.P_MID)}"]
    leg = D["source_legs"][0]
    h = report.leg_hydraulics(leg)
    assert h["kwh_err"] < 1.0                     # kWh/AF, pump + turbine


def test_report_first_line():
    p = OUTPUTS / "report.md"
    if not p.exists():
        pytest.skip("run python -m src.report first")
    first = p.read_text().splitlines()[0]
    assert re.search(r"[\d,]+ ft", first) and re.search(r"[\d.]+ GW", first) and "$/AF at $0.01/kWh" in first
