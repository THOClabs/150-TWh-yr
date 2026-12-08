import json, importlib.util, sys
R='/home/user/150-TWh-yr/'
spec=importlib.util.spec_from_file_location('cr',R+'verification_scratch/F3/cost_recompute.py')
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    cr=importlib.util.module_from_spec(spec); spec.loader.exec_module(cr)
def env(sid,p):
    js=json.load(open(R+f'outputs/scenarios/{sid}.json'))
    return min(cr.scen(js,'design_'+d,p)['usd_per_af'] for d in ['p01','p03','p06'])
def d3(sid,p,**over):
    js=json.load(open(R+f'outputs/scenarios/{sid}.json'))
    old={k:getattr(cr,k) for k in over}
    for k,v in over.items(): setattr(cr,k,v)
    try: return cr.scen(js,'design_p03',p)['usd_per_af']
    finally:
        for k,v in old.items(): setattr(cr,k,v)
for h in ['D5','H2']:
    print(h,'power env diff @0',round(env(h,0)-env('B2',0)),'@0.2',round(env(h,0.2)-env('B2',0.2)))
    import numpy as np
    print('  min diff over p in [0,0.2]', min(env(h,p)-env('B2',p) for p in np.linspace(0,0.2,21)))
    print('  desal 500/6000', round(d3(h,0.03,dkwh=500)-d3('B2',0.03,dkwh=500)), round(d3(h,0.03,dkwh=6000)-d3('B2',0.03,dkwh=6000)))
    print('  tunnel 0/2e9', round(d3(h,0.03,tun=0)-d3('B2',0.03,tun=0)), round(d3(h,0.03,tun=2e9)-d3('B2',0.03,tun=2e9)))
    print('  base p03 design', round(d3(h,0.03),1), 'B2', round(d3('B2',0.03),1), ' envelope', round(env(h,0.03),1), round(env('B2',0.03),1))
