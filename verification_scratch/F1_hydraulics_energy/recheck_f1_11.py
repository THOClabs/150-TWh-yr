# Independent closed-form recheck of F1-11 (active storage above MOL).
K = 0.0
import math
rho, g = 1000.0, 9.80665
K = rho*g*1233.48183754752*0.3048/3.6e6   # kWh per AF per ft
print("kWh/AF/ft", K)
def pl(V0, A0, D, base, lo, hi, ref):
    n = A0*D/(V0*1e6)
    hl, hh = lo-base, hi-base
    V = lambda h: V0*(h/D)**n
    # E = int (base+h-ref) dV, dV = V0 n h^(n-1)/D^n dh
    E = lambda h: V0*1e6/D**n*((base-ref)*h**n + n/(n+1)*h**(n+1))*K/1e6
    return n, V(hh)-V(hl), E(hh)-E(hl)
# H1: V0 1.1065 MAF at 7602.4, MOL 7525 (USBR), base 7357.9 (=7602.4-244.5), A0 ~16237 ac, ref 3700
for A0 in (16237, 15000, 17500):
    n,v,e = pl(1.1065, A0, 244.5, 7357.9, 7525, 7602.4, 3700); print("H1 A0",A0,"n=%.3f active=%.3f MAF frac=%.3f gwh=%.0f"%(n,v,v/1.1065,e))
print("H1 gross full-pool-head (old method) GWh:", 1.1065*1e6*(7602.4-3700)*K/1e6)
# B1: 25.16 MAF @3700, A 161390, tailwater 3141.4, MOL 3490, ref Mead 1220
n,v,e = pl(25.16,161390,3700-3141.4,3141.4,3490,3700,1220); print("B1 n=%.3f active=%.3f frac=%.3f gwh=%.0f"%(n,v,v/25.16,e))
n,v,e = pl(25.16,161390,3700-3141.4,3141.4,3490,3600,1220); print("B1 to 3600 op level: active=%.3f gwh=%.0f"%(v,e))
# gridded sites: implied mean head of active layer must sit between MOL and level (minus ref)
import pandas as pd
d = pd.read_csv("../../data/processed/candidates_summary.csv")
for _,r in d.iterrows():
    ref = 3700 if r.side=="colorado" else 4200
    if r.id=="B1": ref=1220
    mh = r.storage_gwh/(r.active_storage_maf*1e6*K/1e6)
    y = mh+ref
    print(r.id, "active/gross=%.4f"%(r.active_storage_maf/r.storage_maf), "implied mean elev %.1f in [%.1f, %.1f]"%(y, r.mol_ft, r.water_level_ft if r.id!="B1" else 3700),
          "upper-half-weighted" if y>(r.mol_ft+(r.water_level_ft if r.id!='B1' else 3700))/2 else "LOWER?",
          "old gross@fullhead=%.0f"%(r.storage_maf*1e6*(r.water_level_ft-ref)*K/1e6), "net/ideal=%.3f"%(r.storage_gwh_net/r.storage_gwh))
