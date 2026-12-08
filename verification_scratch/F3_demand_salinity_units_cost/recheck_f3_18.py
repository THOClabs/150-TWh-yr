import pandas as pd, glob, yaml
for f in sorted(glob.glob('/home/user/150-TWh-yr/data/raw/gsl/*.csv')):
    d=pd.read_csv(f); cols=[c for c in d.columns if 'ft' in c.lower() or 'elev' in c.lower()]
    print(f, list(d.columns)[:6])
    nav=[c for c in d.columns if 'navd' in c.lower()]; ng=[c for c in d.columns if 'ngvd' in c.lower()]
    if nav and ng:
        off=(d[nav[0]]-d[ng[0]]); print(' offset min/max', off.min(), off.max())
dest=pd.read_csv('/home/user/150-TWh-yr/data/processed/destinations.csv').set_index('id')
p=yaml.safe_load(open('/home/user/150-TWh-yr/params.yaml'))
print('dest elev', dest.loc['GREAT_SALT_LAKE','elev_ft'], 'expected', p['demand']['great_salt_lake_target_elev_ft']['value']+p['lakes']['gsl_datum_offset_navd88_minus_ngvd29_ft']['value'])
