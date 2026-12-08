import sys; sys.argv=['x','/home/user/150-TWh-yr/data/processed/dem_region_90m.tif']
exec(open('recheck_f2_14.py').read().split('dem=sys.argv[1]')[0])
dem=sys.argv[1]
for name,lon,lat,w,lv in [("carson",-118.4,39.8,180,[3925,3928,3930,3932,3934,4156,4157]),("sevier",-113.15,38.9,220,[4560,4570,4575,4580,4585,4590,4595])]:
    zmin,o=hyp(dem,lon,lat,w,lv); print(name)
    for L,a,v,e in o: print(f"  {L} ft: {a:8.1f} sqmi {v:8.2f} MAF edge={e}")
