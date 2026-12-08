import sys, numpy as np, pandas as pd
sys.path.insert(0,'/home/user/150-TWh-yr/verification_scratch/F1')
from march import prep, march, sj_ftmi, tunnel_bores, CFS_PER_MAF, K, EP, ET
R='/home/user/150-TWh-yr/'
p=pd.read_csv(R+'data/processed/routes/B1__CAP_PHOENIX_TUCSON.csv')
x=p.chainage_mi.values.astype(float); g=p.ground_ft.values.astype(float); t=p.tunnel.values.astype(bool)
q=1.0*CFS_PER_MAF
sp,v=sj_ftmi(q,168,1); st,_=sj_ftmi(q,300.0,tunnel_bores(q))
def run(g,label):
    X,Z,S=prep(x,g,t); r=march(X,Z,S,sp,st,3600.,1104.)
    pump=r['lift']*K/EP; turb=r['rec_group']*K*ET
    print(f"{label}: fric {r['fric']:.0f} ft lift {r['lift']:.0f} ft drop {r['drop']:.0f} rec {r['rec_group']:.0f} pump {pump:.0f} turb {turb:.0f} net {pump-turb:.0f} kWh/AF  infeas {r['infeasible_at'][:3]} bal {r['balance']:.1e}")
    return r
print('q cfs',q,'s_pipe ft/mi',sp,'v fps',v)
r0=run(g,'route profile')
# ridges: local maxima exceeding running min of downstream
for a,b in [(260,340),(440,480)]:
    m=(x>=a)&(x<=b); i=np.argmax(np.where(m,g,-1)); print('peak',a,b,x[i],g[i],p.lon[i],p.lat[i])
# counterfactual: monotone river grade to Havasu (mi<=445): cumulative min of ground
g2=g.copy(); m=x<=445; g2[m]=np.minimum.accumulate(g[m])
run(g2,'river-grade to Havasu, own CAP segment')
# pure unavoidable: river-grade to Havasu, then ground after
seg=(x>445)
print('max ground after Havasu',g[seg].max(),'at',x[seg][np.argmax(g[seg])])
print('--- clip only the two Lake Mead excursions to 90 m DEM minimax pass (recheck_f1_14_minimax.py)')
g3=g.copy()
m1=(x>=276)&(x<=287); g3[m1]=np.minimum(g[m1],1134.)
m2=(x>=303)&(x<=330); g3[m2]=np.minimum(g[m2],1081.)
r3=run(g3,'clipped Mead excursions')
gt=r0['lift']*K/EP-r0['rec_group']*K*ET; gc=r3['lift']*K/EP-r3['rec_group']*K*ET
print('excess lift ft',r0['lift']-r3['lift'],'excess net kWh/AF',gt-gc,'-> TWh/yr at 1 MAF/yr',(gt-gc)*1e6/1e9)
g4=g3.copy(); g4[m2]=np.minimum(g[m2],1232.)  # Hoover crest 1,232 ft as conservative pass
run(g4,'clipped, Black Canyon pass at Hoover crest 1232 ft')
