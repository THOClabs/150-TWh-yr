# Round-2 recheck of F1-14: march on the new B1->CAP profile, then clip every 10-mi window
# to the 90 m DEM minimax pass between its end points and re-march (lower bound on forced lift).
import sys, numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy import ndimage
sys.path.insert(0,'/home/user/150-TWh-yr/verification_scratch/F1')
from march import prep, march, sj_ftmi, tunnel_bores, CFS_PER_MAF, K, EP, ET
R='/home/user/150-TWh-yr/'
p=pd.read_csv(R+'data/processed/routes/B1__CAP_PHOENIX_TUCSON.csv')
x=p.chainage_mi.values.astype(float); g=p.ground_ft.values.astype(float); t=p.tunnel.values.astype(bool)
q=CFS_PER_MAF; sp,v=sj_ftmi(q,168,1); st,_=sj_ftmi(q,300.0,tunnel_bores(q))
def run(gg,lab):
    X,Z,S=prep(x,gg,t); r=march(X,Z,S,sp,st,3600.,1104.)
    pu=r['lift']*K/EP; tu=r['rec_group']*K*ET
    print(f"{lab}: L {x[-1]:.1f} mi fric {r['fric']:.0f} lift {r['lift']:.0f} turb-drop {r['rec_group']:.0f} ft pump {pu:.0f} turb {tu:.0f} net {pu-tu:.0f} kWh/AF lifts {[(round(a),round(b)) for a,b in []]}")
    return r,pu-tu
r0,n0=run(g,'route as output')
src=rasterio.open(R+'data/processed/dem_region_90m.tif'); tr=Transformer.from_crs(4326,src.crs,always_xy=True)
def minimax(i0,i1,pad=8000):
    (x0,y0)=tr.transform(p.lon[i0],p.lat[i0]); (x1,y1)=tr.transform(p.lon[i1],p.lat[i1])
    w=from_bounds(min(x0,x1)-pad,min(y0,y1)-pad,max(x0,x1)+pad,max(y0,y1)+pad,src.transform)
    z=src.read(1,window=w).astype(float)*3.28084; T=src.window_transform(w)
    if src.nodata is not None: z[src.read(1,window=w)==src.nodata]=np.nan
    a=rasterio.transform.rowcol(T,x0,y0); b=rasterio.transform.rowcol(T,x1,y1)
    zz=np.nan_to_num(z,nan=1e9); lo=max(zz[a],zz[b]); hi=np.nanmax(z)
    if lo>=hi: return lo
    for _ in range(30):
        m=(lo+hi)/2; lab,_=ndimage.label(zz<=m,structure=np.ones((3,3)))
        if lab[a]==lab[b]!=0: hi=m
        else: lo=m
    return hi
g2=g.copy(); step=10.0; edges=np.arange(0,x[-1]+step,step)
idx=[int(np.argmin(abs(x-e))) for e in edges]; idx=sorted(set(idx))
rows=[]
for i0,i1 in zip(idx[:-1],idx[1:]):
    T=minimax(i0,i1); seg=slice(i0,i1+1); mx=g[seg].max()
    g2[seg]=np.minimum(g[seg],max(T,g[i0],g[i1]) if False else np.maximum(T,np.minimum(g[seg],T)))
    if mx-T>50: rows.append((round(x[i0]),round(x[i1]),round(mx),round(T)))
print('windows where route max exceeds 90m minimax pass by >50 ft (mi0,mi1,route max ft,pass ft):'); [print(' ',r) for r in rows]
r2,n2=run(g2,'all 10-mi windows clipped to minimax pass')
print('excess lift ft',round(r0['lift']-r2['lift']),'excess net kWh/AF',round(n0-n2),'TWh/yr @1 MAF/yr',round((n0-n2)*1e-3,3))
