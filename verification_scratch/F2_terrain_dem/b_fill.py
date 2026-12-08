"""F2(b): independent elevation-volume from DEM with own dam-axis + flood fill (scipy.ndimage.label)."""
import json, numpy as np, rasterio, rasterio.windows as rw
from pyproj import Transformer
from scipy import ndimage as ndi
from skimage.draw import line
R='/home/user/150-TWh-yr/'; FT=0.3048; AF=1233.48183754752; ACRE=4046.8564224
tf=Transformer.from_crs(4326,5070,always_xy=True)
def win(path,lon,lat,rad_km=35):
    ds=rasterio.open(path); x,y=tf.transform(lon,lat)
    r,c=ds.index(x,y); n=int(rad_km*1000/ds.res[0])
    z=ds.read(1,window=((r-n,r+n+1),(c-n,c+n+1))).astype(float)
    z[z==ds.nodata]=np.nan
    return z/FT, (n,n), ds.res[0]
def axis(z,rc,crest,res,maxkm=8):
    best=None; r0,c0=rc; nmax=int(maxkm*1000/res/2)
    for th in np.deg2rad(np.arange(0,180,5)):
        ends=[]
        for s in (1,-1):
            ok=None
            for k in range(1,nmax):
                r=int(round(r0+s*k*np.sin(th))); c=int(round(c0+s*k*np.cos(th)))
                if z[r,c]>=crest: ok=(r,c,k); break
            ends.append(ok)
        if None in ends: continue
        L=ends[0][2]+ends[1][2]
        if best is None or L<best[0]: best=(L,ends)
    return best
def fill(path,lon,lat,base,H):
    z,rc,res=win(path,lon,lat); crest=base+H
    ax=axis(z,rc,crest,res)
    if ax is None: return dict(H=H,err='no axis')
    (L,(e1,e2))=ax
    bar=np.zeros(z.shape,bool); rr,cc=line(e1[0],e1[1],e2[0],e2[1]); bar[rr,cc]=True
    wet=(np.nan_to_num(z,nan=1e9)<crest)&~bar
    lab,n=ndi.label(wet)  # 4-connectivity default
    # components adjacent to the axis
    adj=ndi.binary_dilation(bar)&wet
    comps=[l for l in np.unique(lab[adj]) if l>0]
    out=[]
    for l in comps:
        m=lab==l
        edge=m[0].any()|m[-1].any()|m[:,0].any()|m[:,-1].any()
        out.append(dict(lab=l,minz=np.nanmin(z[m]),cells=int(m.sum()),edge=bool(edge),
            vol_maf=float(np.nansum((crest-z[m]))*FT*res*res/AF/1e6),
            area_ac=float(m.sum()*res*res/ACRE)))
    # upstream = closed (non-edge) component with largest volume
    closed=[o for o in out if not o['edge']]
    up=max(closed,key=lambda o:o['vol_maf']) if closed else None
    return dict(H=H,crest=crest,axis_ft=L*res/FT,up=up,comps=sorted(out,key=lambda o:-o['cells'])[:4])
if __name__=='__main__':
    g=json.load(open(R+'data/processed/candidates.geojson'))
    C={f['properties']['id']:f['properties'] for f in g['features']}
    for cid,Hs in [('D5',[50,150]),('H2',[200,300]),('D1',[300])]:
        p=C[cid]; lon,lat=g['features'][[f['properties']['id'] for f in g['features']].index(cid)]['geometry']['coordinates']
        for H in Hs:
            r=fill(R+'data/processed/dem_region_90m.tif',lon,lat,p['spill_elev_ft'],H)
            print(cid,H,{k:v for k,v in r.items() if k!='comps'}); print('   comps',r.get('comps'))
