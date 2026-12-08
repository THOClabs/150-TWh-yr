"""Load params.yaml. Use `P = load_params()` then `val(P['hydraulics']['turbine_eff'])`."""
from __future__ import annotations
from functools import lru_cache
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]
DATA_RAW = ROOT / "data" / "raw"
DATA_PROC = ROOT / "data" / "processed"
OUTPUTS = ROOT / "outputs"

# Unit constants (exact or standard)
FT = 0.3048                 # m per ft
MI = 1609.344               # m per mile
AF_M3 = 1233.48183754752    # m3 per acre-foot
CFS_M3S = 0.028316846592    # m3/s per cfs
SQMI_M2 = 2_589_988.110336  # m2 per sq mi
ACRE_M2 = 4046.8564224
SEC_PER_YR = 365.25 * 86400
CFS_PER_MAFYR = 1e6 * AF_M3 / SEC_PER_YR / CFS_M3S   # ~1380.3 cfs per MAF/yr


@lru_cache(maxsize=1)
def load_params(path: str | None = None) -> dict:
    p = Path(path) if path else ROOT / "params.yaml"
    with open(p) as f:
        return yaml.safe_load(f)


def val(x, which: str = "value"):
    """Return x['value'] (or 'low'/'mid'/'high') if x is a dict, else x."""
    if isinstance(x, dict):
        if which in x:
            return x[which]
        if "value" in x:
            return x["value"]
        if "mid" in x:
            return x["mid"]
    return x
