# Independent recheck of F3-14 (fix round 1)
import pandas as pd
sat = [0.264*1.20e6, 330000.0]           # mg/L of solution (CRC 26.4 wt% x 1.20 kg/L; GSL north arm)
V, Q, C0 = 2000*640*50/1e6, 2000*640*4.0/1e6, 35000.0   # MAF, MAF/yr, mg/L
print([ (s-C0)*V/(Q*C0) for s in sat])
S = pd.read_csv("data/processed/salinity_scenarios.csv")
print(S[(S.geometry=="brief_generic")&(S.area_sqmi==2000)&(S.case=="raw_seawater")][["yrs_to_halite_317g_l","yrs_to_halite_330g_l"]])
pc = pd.read_csv("outputs/prior_conclusions.csv"); print(pc.evidence[2][:160])
print(repr("yrs_to_halite_317g_l"[14:-4]))
