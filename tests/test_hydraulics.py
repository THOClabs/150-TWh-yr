import pytest
hyd = pytest.importorskip("src.hydraulics")

@pytest.mark.skipif(not hasattr(hyd, "headloss_ft_per_mi"), reason="Phase 0 stub")
def test_reference_case_303():
    assert abs(hyd.velocity_fps(1380, 144, 2) - 6.1) < 0.05
    assert abs(hyd.headloss_ft_per_mi(1380, 144, 2) - 3.03) < 0.02
