import math
# independent constants
ft=0.3048; mi=1609.344; af=1233.48183754752; cfs=0.028316846592
g=9.80665; nu=1.004e-6
# (a) twin 144-in at 1380 cfs total
D=144*0.0254; A=math.pi*D**2/4; Q=1380*cfs/2
V=Q/A; print('V fps',V/ft)
Re=V*D/nu; eps=0.3e-3
f_sj=0.25/math.log10(eps/D/3.7+5.74/Re**0.9)**2
# Colebrook for comparison
f=0.02
for _ in range(50): f=(-2*math.log10(eps/D/3.7+2.51/(Re*math.sqrt(f))))**-2
for ff,name in ((f_sj,'SJ'),(f,'Colebrook')):
    S=ff*V**2/(2*g*D); print(name,'f',ff,'Re',Re,'ft/mi',S*mi/ft*1)  # m/m -> ft/mi: S*5280
    print(' ft/mi', S*5280)
# (b) kWh/AF/ft
rho=998.2
for r in (1000,998.2):
    e=r*g*af*ft/3.6e6; print('rho',r,'kWh/AF/ft',e, 'pump',e/0.82,'turb',e*0.85)
# (e) hours/yr
print('h/yr',365.25*24, '8.766 ->', 1/8.766)
# (f) 1 MAF x 1000 ft
print('GWh',1e6*1.0236*1000/1e6)
# CFS_PER_MAFYR
print('cfs per MAF/yr',1e6*af/(365.25*86400)/cfs)
