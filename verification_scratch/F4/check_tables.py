"""F4: compare report.md tables 1 and 2 to outputs/hub_ranking.csv."""
import re, pandas as pd, sys
R='/home/user/150-TWh-yr/'
rep=open(R+'outputs/report.md').read()
d=pd.read_csv(R+'outputs/hub_ranking.csv').set_index('scenario')
def num(s):
    s=s.strip().replace(',','')
    if s in ('–','-',''): return None
    try: return float(s)
    except: return s
def decs(s):
    s=s.strip().replace(',','')
    return len(s.split('.')[1]) if '.' in s else 0
fails=0; n=0
# table 1
sec1=rep.split('## 1.')[1].split('## 2.')[0]
cols=['rank',None,None,'hub_water_level_ft','score','gravity_fraction_share','net_kwh_per_af','usd_per_af_p01','usd_per_af_p03','storage_gwh','tunnel_km','max_new_dam_height_ft','seismic_qfault_km','net_gw','capex_total_busd']
for line in sec1.splitlines():
    if not re.match(r'\| \d+ \|',line): continue
    cells=[c for c in line.strip().strip('|').split('|')]
    sid=cells[1].strip()
    for i,c in enumerate(cols):
        if c is None: continue
        v=num(cells[i]); 
        if v is None: 
            exp=d.loc[sid,c]
            if not (pd.isna(exp)): print('MISSING',sid,c,exp); fails+=1
            continue
        exp=float(d.loc[sid,c]); tol=0.5*10**(-decs(cells[i]))+1e-9
        n+=1
        if abs(v-exp)>tol: print('T1 FAIL',sid,c,'report',v,'csv',exp); fails+=1
# table 2
sec2=rep.split('## 2.')[1].split('## 3.')[0]
for line in sec2.splitlines():
    m=re.search(r'`([a-z0-9_]+)`',line)
    if not m or not line.startswith('|'): continue
    c=m.group(1); cells=line.strip().strip('|').split('|')
    for sid,cell in zip(['H1','H2','B2'],cells[2:5]):
        v=num(cell)
        if v is None:
            exp=d.loc[sid,c] if c in d else None
            if exp is not None and not pd.isna(exp) and exp!=0: print('MISSING2',sid,c,exp); fails+=1
            continue
        if c not in d.columns: print('NOCOL',c); fails+=1; continue
        exp=float(d.loc[sid,c]); tol=0.5*10**(-decs(cell))+1e-9; n+=1
        if abs(v-exp)>tol: print('T2 FAIL',sid,c,'report',v,'csv',exp); fails+=1
print('checked',n,'fails',fails)
