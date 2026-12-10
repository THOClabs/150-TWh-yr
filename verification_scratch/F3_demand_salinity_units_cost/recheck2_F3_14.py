import csv
from src.demand import HALITE_SAT_MG_L, HALITE_COLS, SEAWATER_TDS
A=2000*640; D=50; E=4.0  # acres, ft, ft/yr
V=A*D; Q=A*E
for c in HALITE_SAT_MG_L: print("indep yrs", c, V/Q*(c/SEAWATER_TDS-1))
print("label", f"({HALITE_SAT_MG_L[0]/1000:.0f}-{HALITE_SAT_MG_L[1]/1000:.0f} g/L)", HALITE_COLS)
for r in csv.DictReader(open("data/processed/salinity_scenarios.csv")):
    if r["case"]=="raw_seawater" and r["area_sqmi"] in("2000.0","500.0"): print(r["geometry"],r["area_sqmi"],r[HALITE_COLS[0]],r[HALITE_COLS[1]])
row=list(csv.reader(open("outputs/prior_conclusions.csv")))[3]; import re
print(re.findall(r"[\d\-.]+ yr to halite \([^)]*\)", row[2]))
