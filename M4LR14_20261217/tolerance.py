from joint12 import *
from math import hypot
r=[]
for t in (0,.002,.005,.01):
 for ecc in (0,.001,.002):
  for strain in (0,.0002,.0005):
   for tilt in (0,.0005,.001):
    dm=.005-t-ecc-5.15*strain-1.40*tilt
    # aligned chamfer-free tooling, eccentricity & tilt referred to midpoint t=3.60
    r.append(dict(size=t,e=ecc,differential=strain,tilt=tilt,remaining=dm,
     nearWeb=.08-2*t-t/2,tipToHole=.38-2*t-t/2,extToHole=.585-2*t-t/2,
     threadSpan=1.7-2*t,fullAfterLeads=1.7-2*t-.2))
write('fit14',r)
# arm preload overtravel and pin axis mismatch challenge at the cap extreme for initial assembly centered.
z=[]
for batch in ['coupled','settled','trade']:
 for a in table(batch):
  if a['gap']!='0.005':continue
  p,load,dt,phi,kt,nt=[float(a[j])for j in ('P0','P','zThr','phi','kt','N')]
  small=11-5*np.sqrt(3)/16
  zinit=p/(kt*nt*np.pi/4*(11**2-small**2))
  d=abs(dt-zinit)+abs(load-p)*1.66/(210000*np.pi/4*(10.3**2-7**2))
  # settle treated as extra possible relative travel, fully additive for screening
  R=7.60
  drift=d+float(a['settle'])+R*(phi/1000+abs(float(a['cap']))*1.5/(210000*np.pi/64*(10.3**4-7**4)))
  z.append({j:a[j]for j in ('P0','tag','key','settle','extraC','N')}|dict(group=batch,d=d,drift=drift,remNom=.020-drift,remTight=.005-drift))
write('phase14',z)
for group in ['coupled','settled','trade']:
 u=[t for t in z if t['group']==group]
 print(group,len(u),max(i['drift'] for i in u),sum(i['remTight']<0 for i in u))

