from src.config import load_params, val, CFS_PER_MAFYR

def test_params_load():
    P = load_params()
    assert val(P["hydraulics"]["turbine_eff"]) == 0.85
    assert val(P["costs"]["pipe_usd_per_in_lf"], "mid") == 15

def test_cfs_per_maf():
    assert abs(CFS_PER_MAFYR - 1380.3) < 1.0
