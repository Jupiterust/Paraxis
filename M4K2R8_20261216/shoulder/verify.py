import csv,math
import numpy as np
def rd(k):return list(csv.DictReader(open(k+'.csv')))
s=rd('summary')
a=[r for r in s if r['n']=='3'];b=[r for r in s if r['n']=='6']
for k in ['edge','edgeMax','bolt','contact','S']:
 print('mesh',k,max(abs(float(u[k])-float(v[k])) for u,v in zip(a,b)))
v=rd('partial')
assert len(v)==1200 and len(s)==200
from pilots8 import *
high=0
for h in range(0,len(v),6):
 part=v[h:h+6];r=part[0];i=int(r['idx']);d=int(r['sign'])
 force=np.zeros(3);mom=np.zeros(3)
 for row in part:
  k=lambda t:float(row[t])
  phi=k('j')*math.pi/3
  R=np.array([k('Fx'),k('net'),k('Fz')])
  force+=R;mom+=np.cross([53*math.cos(phi),-32.5,53*math.sin(phi)],R)+[-k('m2'),0,k('m1')]
  assert abs(k('net')-k('normal')+k('bolt'))<1e-7
  z=np.array([k('zx'),k('zz')]);g=.02 if row['tag'].startswith('tight') else .04
  pred=2e4*z*max(0,1-g/np.linalg.norm(z));assert max(abs(pred-R[[0,2]]))<1e-6
 high=max(high,max(abs(force-d*F[i])),max(abs(mom-d*M[i])))
print('balance error',high);assert high<2e-6
a=rd('full');assert len(a)==14080
for tag in [('nom',),('single','opposite'),('tight','tightrev')]:
 q=[r for r in a if r['tag'] in tag]
 for group in ['foot','challenge']:
  y=[r for r in q if r['group']==group]
  p=max(float(r['P'])for r in y)
  high=max(float(r['high'])for r in y)
  print(tag,group,p,p/.8075,(p/.8075*1.05+high)/(math.pi*(16-3.44**2)),max(float(r['tie'])for r in y))

