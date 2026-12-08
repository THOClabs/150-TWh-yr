# synthetic inverted cone: check active_storage + mol_level vs analytic
import numpy as np, sys; sys.path.insert(0,'.')
from src.terrain import active_storage, mol_level, kwh_per_af_ft
from src.config import FT, AF_M3
N=801; x=np.linspace(-1,1,N); X,Y=np.meshgrid(x,x); R=np.hypot(X,Y)
z=1000+200*R; L=1200.0; pool=z<L; cell=(4000.0/N)**2*1e4
mol=mol_level(z,pool,L,0.2); v,e=active_storage(z,pool,L,mol,0.0,cell)
# cone: V(h) ~ h^3 -> 20% left at h=D*0.2^(1/3)
print("MOL", mol, "analytic", 1000+200*0.2**(1/3))
vfull=np.clip(L-z[pool],0,None).sum()*cell*FT/AF_M3/1e6
print("active frac", v/vfull, "expected 0.80")
# analytic energy (ref 0): int_m^L y * 3 V0 h^2/D^3 dh
D=200; m=mol-1000; hs=np.linspace(m,D,200001); dV=3*vfull*hs**2/D**3
print("E", e, "analytic", np.trapezoid((1000+hs)*dV,hs)*1e6*kwh_per_af_ft()/1e6)
