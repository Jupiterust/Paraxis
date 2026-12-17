from joint12 import table,write
from math import *
D=11; pitch=.5;H=sqrt(3)*pitch/2
dm=D-3*H/4;d1=D-5*H/4;dr=D-17*H/12
r=dm/2; A=pi/4*(10.30**2-8**2);W=pi*(10.3**4-8**4)/(32*10.3)
at=pi*(D*D-d1*d1)/4
print(dm,d1,dr,r,A,W,at)
print('neck pilot radial clearance to crest and final land', (d1-10.3)/2,.05)
data=[];summary=[]
for case in ('j13','j13_rot','j13_retract'):
 z=table('hub/'+case)
 for t in z:
  p,m=map(float,(t['cap_P'],t['cap_C']))
  e=m/p if p>1e-5 else 0
  # axial projected pressure distributed over N full pitch circles at r.
  # most favorable solution with bounded nonnegative local pressure fills nearest arc.
  if e<r:
   lo,hi=0,pi
   for _ in range(65):
    x=(lo+hi)/2
    if sin(x)>x*e/r:lo=x
    else:hi=x
   width=2*hi
  else:width=None
  st=p/A+m/W
  data.append(dict(case=case,key=t['key'],tag=t['tag'],ix=t['ix'],P0=t['P0'],P=p,M=m,e=e,
   openRoot=float(t['root_open'])>1e-9,openCap=float(t['cap_open'])>1e-9,
   noMajor=e>D/2,noPitch=e>=r,opposedMin=max(0,(m/(D/2)-p)/2),neck=st,
   mean=p/(3*at),idealMin=(p-2*m/r)/(3*at),idealMax=(p+2*m/r)/(3*at),
   arc_deg=degrees(width)if width else '',bestPeak=p*2*pi/(width*3*at)if width else '',
   twoTurn=p*2*pi/(width*2*at)if width else '',
   stripAvg=p/(pi*dr*3*pitch*.5)))
 for preload in ['0','250','500','1000','2000','4000']:
  s=[a for a in data if a['case']==case and a['P0']==preload]
  assert len(s)==24
  w=max(s,key=lambda t:t['neck'])
  summary.append(dict(case=case,P0=preload,**{k:sum(int(q[k])for q in s)for k in ('openRoot','openCap','noMajor','noPitch')},
  full=sum(a['idealMin']>=0 for a in s),worst=w['tag']+w['key'],**{k:max((a[k] for a in s if a[k]!=''),default='') for k in ('P','M','e','neck','opposedMin','mean','bestPeak','stripAvg')}))
write('thread',data);write('end',summary)
for a in data:
 if a['case']=='j13'and a['tag']=='RS'and a['key']=='LC':print(*(round(a[k],3)if a[k]!=''else '-'for k in ['P','M','e','neck','mean','arc_deg','bestPeak','twoTurn']))


