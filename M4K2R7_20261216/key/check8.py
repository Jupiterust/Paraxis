from math import *
from itertools import product
import csv
def read(n):
 with open(n+'.csv', encoding='utf-8-sig')as f:return list(csv.DictReader(f))
A=read('cases');B=read('witness');assert len(B)==len(A)*6
err=0
for z in B:
 w=next(a for a in A if a['name']==z['name'])
 K,C,h,g,R,b,t,e,d,ox,oz=[float(w[q]) for q in "K C h g R width slope dev tilt ex ez".split()]
 n=int(w['m']);dx,dz,r=[float(z[q]) for q in ('dx','dz','theta')]
 E=list(product([-e/1000,e/1000],repeat=3))[int(z['corner'])]
 u,v=dx-ox,dz-oz
 j=hypot(u,v)
 f=C*max(0,j-h)/j if j else 0
 x=u*f;y=v*f;T=0;edge=0;peak=0
 for i,P in enumerate([90,210,330]):
  ux=sin(radians(P));uy=-cos(radians(P));k=0
  for p in [b*((l+.5)/n-.5)for l in range(n)]+[-b/2,b/2]:
   s=dx*ux+dz*uy+r*(R+p)-E[i]-p*d
   q=copysign(max(0,abs(s)-g-t*p),s)*K
   if abs(p)==b/2:
    edge=max(edge,abs(q)/(b*2.4));continue
   k+=q/n;T+=q/n*(R+p);x+=q/n*ux;y+=q/n*uy
  assert abs(k-float(z['F'+str(i+1)]))<1e-6
  peak=max(peak,abs(k))
 err=max(err,abs(x-float(z['Fx'])),abs(y-float(z['Fz'])),abs(T-float(z['T'])))
 calc={'force':peak,'edge':edge,'span':degrees(abs(r-float(z['other']))),'guide':f*j}[z['metric'].replace('rev_','')]
 assert abs(calc-float(z['value']))<1e-6
assert err<2e-6
print(len(A),len(B),err)
